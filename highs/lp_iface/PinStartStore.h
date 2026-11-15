// Adapter-private (HighsLpBackend): the store of node-engine start states.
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
  struct Kept {
    State state;
    uint64_t stamp;
    std::vector<std::weak_ptr<void>> holders;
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
  // entries, then of the kept states beyond them, then of the live states
  // and the workspace pool, every max(kMemRecount, entries / 4) records +
  // keeps (O(1) amortized: a pass per record is too dear with thousands of
  // kept states); the count bounds act alone between checks, so the byte
  // bounds may be exceeded by the entries added since.
  static const int64_t kMemRecount = 64;
  // Kept budget cap, 1024 MiB of honest bytes, reached after 16 triggers:
  // at 512 MiB OR5x100 and h80x6320d still evict live parent states
  // (B&B 0.93 / 0.97, gap better on 5 of 5 seeds at 1024, R123), at
  // 256 MiB the OR cells lose 4-10 % B&B (pin_node_lp.md, section 5.3).
  // The closed cap, 512 MiB until a live kept state is evicted: the trees
  // that lose no parent at 512 MiB (OR30x100-0.50, sento1, pb6) filled the
  // 1024 cap for nothing (R123, R124).
  // The floor, before the first parent trigger: trees without triggers
  // (nw04, mod010, air05) filled the cap for nothing (R101), and the
  // trigger cells reach 512 MiB after 8 triggers (R114).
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
  std::deque<std::pair<uint64_t, uint64_t>>
      kept_order_;  // (serial, stamp), oldest first
  uint64_t kept_generation_ = 0, kept_stamp_ = 0;
  uint64_t parent_serial_ = 0;
  int64_t triggers_ = 0;  // parent triggers so far (noteTrigger)
  size_t kept_budget_ = 0;  // refreshKeptBudget
};

#endif
