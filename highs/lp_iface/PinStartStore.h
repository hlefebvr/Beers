// Private to PinlpBackend: the store of node-engine start states.
// MIT License.
//
// Two collections of PinNodeState handles, both bounded by the honest
// bytes they retain (pinlp::PinMemoryTally: each engine, checkpoint,
// factor epoch and LP table once):
//
// Checkpoint cache (pin_node_lp.md, section 5.1).  The entries are in
// LRU order (front = least recently used).  Tiers: 0 recent (LRU,
// kRecent entries, HBS_PIN_CACHE_ENTRIES); 1 frequent: a checkpoint the
// tree requested twice, kFrequent entries; 2 root: the first checkpoint of
// a workspace generation, kRoot entries; 3 plunge: the first record after
// a far restore (a cold start, or a hit on a checkpoint more than kFar
// records old), kPlunge entries.  An over-full protected tier demotes its
// least recent entry to tier 0.  DFS backtracks re-request at short LRU
// distance; the misses a pure LRU order makes are plunge starts (the
// nodestack bottom openNodesToQueue reinstalls) re-requested after a long
// dive, which the plunge and root tiers keep.  The tree's LpBasis lifetimes
// are not observable here (plain struct), so these tiers stand in for
// "basis still held".  All tiers share the byte bound, evicting recent,
// frequent, plunge, then root entries.
//
// Kept states (keep / release / prefer: LpSolverInterface::keepStart and
// friends).  A node the search sets aside is taken up hundreds to
// thousands of cache records later, long after the cache dropped its
// parent's checkpoint.  Kept states sit outside the cache (whose scans
// stay short), keyed by serial with the holders of the nodes naming them; at
// most budget / PinEngine::startBytes() of them and at most the budget in
// honest bytes.  The budget (keptBudget) starts at kKeptFloorBytes and
// grows with the parent triggers, the only solves a kept state can serve,
// to kKeptClosedBytes, and to kKeptBytes once a live kept state has been
// evicted (a tree that loses no parent at the closed cap holds no more).
// Over the byte bound the oldest keeps first release
// their factor epochs and export buffers (releaseKept), then the oldest
// keep is evicted.  Liveness is the holders alone: keep() sets the tag's
// holder (every copy of the tag holds it), and an entry whose holders are
// all gone (no open node or stack node names it: pruned in the queue,
// subtree closed, taken up) is dead.  The search's own signals are hints
// to look now instead of at the next sweep: release (the stack node's tag
// is about to go), takeParent (the named node was taken up) and prefer
// (the previous named node was not); each drops its entry only if it is
// dead.  The sweep releases the other dead entries before any live entry
// is evicted.
//
// The store reads the route's live and saved states and its workspace
// (constructor references) for the memory check.  Const backend queries
// may record into the store (getBasis remembers the live state): it is the
// backend's cache, not part of its logical state.
#ifndef LP_IFACE_PIN_START_STORE_H_
#define LP_IFACE_PIN_START_STORE_H_

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <memory>
#include <unordered_map>
#include <utility>
#include <vector>

#include "lp_iface/PinNodeState.h"

class PinStartStore {
 public:
  using State = std::shared_ptr<PinNodeState>;
  // Counters of the store (PIN_NODE_SPARSE_CACHE): kept states released
  // because no node names them any more (dead) / evicted live by the byte
  // bound / released for a start (releaseForStart); cache entries evicted
  // by the byte bound; parents still held when named; honest bytes retained
  // by the cache and the kept states (last recount and peak, with the
  // epochs and tables of the peak), resident bytes (sleeping epochs at what
  // they hold; the figures above count them awake, as the bounds do): peak
  // of all and of the cache; epoch sleeps, the bytes they stopped holding
  // and their giga-cycles (HBS_PIN_TIMERS=1 only); honest tallies and their
  // wall time; the kept byte budget reached (keptBudget; the trigger count
  // and so the budget outlive clear(), a dropped workspace).
  struct Stats {
    int64_t kept_peak = 0, parent_held = 0;
    int64_t kept_dead = 0, kept_evicted = 0, kept_released = 0,
            cache_byte_evictions = 0;
    size_t resident_peak = 0, cache_resident_peak = 0;
    int64_t epoch_sleeps = 0;
    double sleep_released_mb = 0, sleep_gcycles = 0;
    size_t retained_bytes = 0, retained_peak = 0, cache_bytes_peak = 0,
           kept_bytes_peak = 0, kept_budget = 0;
    int64_t retained_epochs = 0, retained_tables = 0;
    int64_t mem_recounts = 0;
    double mem_seconds = 0;
    // Full walks of the kept states (verification or the order rule) and
    // verifications that found the incremental tally wrong (must be 0).
    int64_t tally_walks = 0, tally_verify_mismatch = 0;
    // Most kept states a recount counted from the sealed sums.
    int64_t tally_sealed_peak = 0;
  };

  PinStartStore(const State& live, const State& saved,
                const std::shared_ptr<pinlp::PinWorkspace>& ws)
      : live_(live), saved_(saved), ws_(ws) {
    refreshKeptBudget();
  }
  PinStartStore(const PinStartStore&) = delete;
  PinStartStore& operator=(const PinStartStore&) = delete;

  const Stats& stats() const { return stats_; }
  // HBS_PIN_CACHE_ENTRIES (tier-0 count bound) and HBS_PIN_CACHE_MB (a
  // fixed byte bound instead of the scaled one; 0 = scaled).
  void configure(size_t recent, size_t fixed_bytes) {
    recent_ = recent;
    bytes_fixed_ = fixed_bytes;
  }

  // ---- Cache ----
  // Drops every cache entry and kept state.
  void clear() {
    cache_.clear();
    clearKept();
  }
  // The live state (route's) as the most recent entry: moved to the most
  // recent end if it is in the cache, else inserted (factored states only).
  void remember();
  // The next record starts a plunge (a far restore or a cold start).
  void setPlungeNext(bool on) { plunge_next_ = on; }
  // setBasis lookups: the cache entry with this serial / with this status
  // hash and basis.  On a hit the entry is served (hit order, plunge rule)
  // and `out` is its state.
  bool restoreBySerial(uint64_t serial, State& out);
  bool restoreByBasis(uint64_t hash, const LpBasis& basis, State& out);

  // ---- Kept states ----
  // Kept states belong to one workspace generation: a new one clears them.
  void syncGeneration(uint64_t generation) {
    if (kept_generation_ != generation) {
      clearKept();
      kept_generation_ = generation;
    }
  }
  void keep(uint64_t serial, LpStartTag& tag);
  // A hint: the tag copy holding `going` (LpStartTag::holder.get()) is
  // about to go; the entry ends now if no other copy holds it.
  void release(uint64_t serial, const void* going);
  // A parent trigger (PinRoute::parentStart: a node solve whose start would
  // leave wrong-signed unfixes); the kept budget grows with them.
  void noteTrigger() {
    ++triggers_;
    refreshKeptBudget();
  }
  // The kept byte budget after `triggers` parent triggers: kKeptFloorBytes,
  // doubled each time the trigger count doubles (at 1, 2, 4, ... triggers),
  // at most kKeptClosedBytes before the first live eviction (`evicted`
  // false) and at most kKeptBytes after it.  Kept states serve nothing but
  // parent starts, so a tree without triggers holds no more than the floor.
  static size_t keptBudget(int64_t triggers, bool evicted);
  // The parent state the next pair-tree node solve may start from; a
  // previous one not taken up ends if dead (a hint, as release).
  void prefer(uint64_t serial);
  // The named parent (0: none) and its state if still held (kept or
  // cached); the node is taken up, so its entry ends if dead.
  State takeParent(uint64_t& serial);
  // The live state becomes `state`: as a tag hit of setBasis, the next
  // record starts a plunge when the state is far back (or held outside the
  // cache).
  void switchTo(const State& state);

  // ---- Memory ----
  // Bytes retained at the last recount (any thread may read it).
  size_t retainedBytes() const {
    return retained_published_.load(std::memory_order_relaxed);
  }
  // Recounts now and checks the figures against a full walk (tests; a
  // disagreement also counts in Stats::tally_verify_mismatch).
  bool checkTally();
  // The workspace was dropped: nothing is retained.
  void resetRetained() {
    stats_.retained_bytes = 0;
    retained_published_.store(0, std::memory_order_relaxed);
  }

 private:
  struct Entry {
    State state;
    uint8_t tier;
    int32_t hits;
    int64_t record;  // insertion count when stored (age = records since)
    // The engine serial (the basis tag): a stored state is never solved
    // again (a solve derives a unique copy first), so it stays.
    uint64_t serial() const { return state->engine()->serial(); }
  };
  // Sealed kept states (the incremental tally).  A group is the kept
  // snapshots sharing one checkpoint, sealed once every engine holding the
  // checkpoint is one of them and each state is held by its entry alone:
  // then nothing but the store reaches them, and a snapshot changes only
  // through calls on it, so their tally figures stay as read when sealed
  // (pinlp::PinSnapshotPart).  The store counts sealed groups from running
  // sums and walks only the unsealed states.  A group is unsealed when a
  // member is handed out (takeParent) or released for a start (its
  // checkpoint changes); its members are walked again and reseal at a
  // later recount.  An entry's figures (Seal): its group's checkpoint
  // (null: unsealed), its engine's own bytes, the checkpoint's bytes, the
  // epoch it pins (null: lean, released for a start) and its row-set
  // table; `shared`: a group of several, whose members are in groups_.
  struct Seal {
    const pinlp::Checkpoint* cp;
    size_t ownBytes, checkpointBytes;
    pinlp::FactorEpoch* epoch;
    const void* table;
    bool shared;
  };
  struct Kept {
    State state;
    uint64_t stamp;
    std::vector<std::weak_ptr<void>> holders;
    Seal seal;
  };
  using Member = std::pair<uint64_t, Kept*>;  // (serial, entry)
  struct SealedSums {
    int64_t entries = 0, groups = 0;
    size_t ownBytes = 0, checkpointBytes = 0;
  };
  // A row-set table reached by sealed groups (a copy of the handle) and
  // the number of lean and heavy groups reaching it.
  struct SealedTable {
    pinlp::LpData lp;
    int32_t lean, heavy;
  };
  static const size_t kRecent = 128, kFrequent = 16, kRoot = 2;
  static const size_t kPlunge = 4;
  static const int64_t kFar =
      64;  // restore of a checkpoint this many records old
  // Byte bound: max(kCacheBytes, min(kCacheMaxBytes, kCacheScale x the
  // largest entry's bytes)); HBS_PIN_CACHE_MB fixes it.  The bound applies
  // to the honest bytes of the entries, recounted every kMemRecount
  // records (amortized: the count bound alone acts between recounts).
  static const size_t kCacheBytes = size_t(64) << 20;
  static const size_t kCacheMaxBytes = size_t(1) << 30;
  static const size_t kCacheScale = 256;
  // Memory check (memCheck): one honest tally (recount) of the cache
  // entries, then of the kept states beyond them (the unsealed ones walked,
  // the sealed ones from their sums: Seal), then of the live states and the
  // workspace pool, every max(kMemRecount, entries / 4) records + keeps
  // (O(1) amortized); the count bounds act alone between checks, so the
  // byte bounds may be exceeded by the entries added since.
  static const int64_t kMemRecount = 64;
  // Every kVerifyEvery-th recount checks the incremental tally against a
  // full walk (every recount in debug builds, with an assert); a mismatch
  // takes the walk's figures and unseals every group.
#ifdef NDEBUG
  static const int64_t kVerifyEvery = 64;
#else
  static const int64_t kVerifyEvery = 1;
#endif
  // Kept budget cap, 1024 MiB of honest bytes, reached after 16 triggers:
  // at 512 MiB OR5x100 and h80x6320d still evict live parent states
  // (B&B 0.93 / 0.97, gap better on 5 of 5 seeds at 1024, 2026-11-14), at
  // 256 MiB the OR cells lose 4-10 % B&B (pin_node_lp.md, section 5.3).
  // The closed cap, 512 MiB until a live kept state is evicted: the trees
  // that lose no parent at 512 MiB (OR30x100-0.50, sento1, pb6) filled the
  // 1024 cap for nothing (2026-11-14 and 2026-11-15).
  // The floor, before the first parent trigger: trees without triggers
  // (nw04, mod010, air05) filled the cap for nothing (2026-11-12), and the
  // trigger cells reach 512 MiB after 8 triggers (2026-11-14).
  static const size_t kKeptBytes = size_t(1024) << 20;
  static const size_t kKeptClosedBytes = size_t(512) << 20;
  static const size_t kKeptFloorBytes = size_t(32) << 20;

  // kept_budget_ = keptBudget(triggers_, a live kept state was evicted).
  void refreshKeptBudget() {
    kept_budget_ = keptBudget(triggers_, stats_.kept_evicted > 0);
    stats_.kept_budget = std::max(stats_.kept_budget, kept_budget_);
  }

  void insert();       // the live state as the most recent entry
  void hit(size_t i);  // entry i served a request
  void trim();
  size_t cacheByteLimit(size_t largest) const;
  void recount(size_t& cache_bytes, size_t& kept_bytes, size_t& largest);
  // The lean bytes with the heavy kept states counted first (the lower end
  // of the order range; recount counts the lean ones first).
  size_t leanBytesHeavyFirst();
  // A plain tally (no sleep) in the base order: cache, kept states in map
  // order, live states, pool.  Fills the figures recount derives.
  struct Walk {
    size_t cacheBytes = 0, keptBytes = 0, bytes = 0, resident = 0;
    size_t leanBytes = 0, leanCount = 0, heavyCount = 0;
    int64_t epochs = 0, tables = 0;
  };
  void walkAll(Walk& w);
  // The last recount's figures (Walk's, but the lean split).
  struct Figures {
    size_t cacheBytes, keptBytes, bytes, resident;
    int64_t epochs, tables;
  };
  Figures last_{0, 0, 0, 0, 0, 0};
  // The last recount agrees with a full walk now (the lean bytes only
  // under kept pressure, where they are read); false: the walk's figures
  // replace the last recount's and every group is unsealed.
  bool verifyTally();
  // Seals the groups of the walked states that qualify (see Seal); the
  // first `walked` unsealed records are the walked ones.
  void sealWalked(size_t walked);
  // Adds (sign 1) or removes (-1) an entry's own figures / its group's
  // (checkpoint, epoch, table: once per group) in the running sums.
  void chargeEntry(const Seal& seal, int sign);
  void chargeGroup(const Seal& seal, int sign);
  void sealEntry(const Member& m, const pinlp::PinSnapshotPart& part, bool shared);
  // k's group is unsealed: its members are walked from the next recount.
  void unsealGroup(const Member& m);
  void unsealAll();
  // A kept entry is about to be erased: it leaves its sealed group.
  void dropSealed(Kept& k);
  std::unordered_map<uint64_t, Kept>::iterator eraseKept(std::unordered_map<uint64_t, Kept>::iterator it) {
    dropSealed(it->second);
    return kept_.erase(it);
  }
  void memCheck(bool force);
  bool evictOldestKept();
  size_t releaseKept();
  void sweepKept();
  void trimKept();
  // No holder of k is alive, except the one at `going` (nullptr: none)
  // held only by the copy about to go.
  bool keptDead(const Kept& k, const void* going) const;
  void clearKept();

  const State& live_;
  const State& saved_;
  const std::shared_ptr<pinlp::PinWorkspace>& ws_;
  Stats stats_;
  std::vector<Entry> cache_;
  int64_t records_ = 0;            // insertions so far
  bool plunge_next_ = false;       // the next record starts a plunge
  uint64_t cache_generation_ = 0;  // generation of the last root entry
  size_t recent_ = kRecent;
  size_t bytes_fixed_ = 0;
  int64_t mem_next_ = 0, keeps_ = 0;
  pinlp::PinMemoryTally tally_;
  std::atomic<size_t> retained_published_{0};
  // The last recount's split of the kept bytes into released states
  // (count and bytes) and the rest, and the stamp below which every kept
  // order record was released or gone (releaseKept's scan start).
  size_t kept_lean_bytes_ = 0, kept_lean_count_ = 0, kept_heavy_count_ = 0;
  uint64_t kept_release_stamp_ = 0;
  std::unordered_map<uint64_t, Kept> kept_;
  // Incremental tally (Seal): the shared groups by checkpoint, their sums
  // (lean: released for a start, heavy: pinning an epoch), the epochs and
  // tables they reach, the unsealed entries (serial, stamp; stale records
  // are skipped) and the walk's lean / heavy unsealed states.
  std::unordered_map<const pinlp::Checkpoint*, std::vector<Member>> groups_;
  SealedSums sealedLean_, sealedHeavy_;
  std::unordered_map<pinlp::FactorEpoch*, int32_t> sealedEpochs_;
  std::unordered_map<const void*, SealedTable> sealedTables_;
  std::vector<std::pair<uint64_t, uint64_t>> unsealed_, unsealedNext_;
  std::vector<Member> walkLean_, walkHeavy_;
  // Walked states whose checkpoint other engines hold too (sealWalked).
  std::vector<std::pair<Member, pinlp::PinSnapshotPart>> candidates_;
  std::deque<std::pair<uint64_t, uint64_t>>
      kept_order_;  // (serial, stamp), oldest first
  uint64_t kept_generation_ = 0, kept_stamp_ = 0;
  uint64_t parent_serial_ = 0;
  int64_t triggers_ = 0;  // parent triggers so far (noteTrigger)
  size_t kept_budget_ = 0;  // refreshKeptBudget
};

#endif
