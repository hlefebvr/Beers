// Engine objects of Beers LP over one resident workspace.
// Available under the MIT License; see LICENSE.
//
// One resident DualSimplex (the workspace) serves many engine objects.  An
// engine is one of
//  - pending:  a basis to install with a cold start at its first solve
//              (refactor, recompute, exact DSE weights);
//  - live:     its state IS the workspace's state (it owns the workspace);
//  - snapshot: its state is a private checkpoint copy.
// Engines are shared by the caller's checkpoint cache.  Before an engine
// overwrites the workspace state (solve, activation), a live owner that is
// still referenced turns itself into a snapshot (copy-before-overwrite), so
// copies are made only for states that are still reachable, and only when
// the workspace is actually reused.  A live engine derived from a snapshot
// activates it (state copy + eta truncation, or refactor if the factor mark
// is no longer valid).
//
// serial() identifies a state: it changes at every solve and is what the
// caller stores in a basis tag, together with generation() (bumped when the
// workspace reloads the model).
//
// Shared checkpoints: checkpoints are immutable and shared.  A live
// engine remembers the checkpoint it was derived from (its base) for as long
// as its state is that checkpoint's state up to bounds: exactly (no solve
// since the derivation) or after zero-pivot solves only (bound edits moved
// nonbasic values; basis, duals, weights and costs unchanged).  When such an
// engine is turned into a snapshot it shares its base instead of copying;
// after zero-pivot solves its bounds are the base's again and boundsMark()
// moves, so a caller's edit-log epoch for it lapses and the next solve
// from it diffs the requested bounds against the checkpoint's (full diff),
// which re-applies exactly the bound edits the zero-pivot solves applied.
// Statuses read from such a snapshot are the base's (the caller's tag is
// what identifies it); its solution exports are those of its last solve
// while they were fresh.
#ifndef BEERS_LP_ENGINE_H_
#define BEERS_LP_ENGINE_H_

#include <cstdint>
#include <memory>
#include <unordered_set>
#include <vector>

#include "beers/lp/DualSimplex.h"

namespace beers { namespace lp {

class Engine;
struct Workspace;

// Memory held by a set of engines: every engine, checkpoint,
// factor epoch and LP table is counted once however many engines share it
// (engines of one cache, kept states, the live state).  A checkpoint keeps
// its factor epoch (L/U, eta file, maps, A21 copies) and its LP version
// alive through shared pointers; per-engine bytes() charged neither.
// Each counted object of the workspace carries the id of the last tally
// that counted it (tallyMark), so a tally is O(objects) without a hash
// set.  A tally runs on the thread that owns the engines.  Of the counted
// objects only an LP table can be shared across workspaces, which may
// tally on other threads: a mark on the table would be overwritten by
// their tallies in between and the table counted again, so a tally keeps
// the few tables it met itself (tableIds).
// Epochs are counted at FactorEpoch::bytes(), the figure before epoch
// sleep existed (a sleeping epoch at its awake bytes), which the cache and
// kept bounds read; epochResidentBytes holds what the epochs hold
// (FactorEpoch::residentBytes), resident() the total.
// The pass before a tally puts every retired epoch the counted
// engines pin to sleep where that is worth it (FactorEpoch::trySleep); the
// tally itself only counts.  Sleeps, the bytes they stopped holding and
// their cycles.
struct SleepStats {
  int64_t sleeps = 0;
  size_t sleptBytes = 0;
  uint64_t sleepCycles = 0;
  void sleepCheckpoint(Checkpoint& cp);
  void sleepEpoch(FactorEpoch& e);
  void sleepPool(Workspace& ws);
};

struct MemoryTally {
  size_t bytes = 0;
  size_t epochBytes = 0, tableBytes = 0, checkpointBytes = 0;
  size_t epochResidentBytes = 0;
  size_t resident() const { return bytes - epochBytes + epochResidentBytes; }
  int64_t engines = 0, checkpoints = 0, epochs = 0, tables = 0;
  uint64_t id = 0;
  // The LP tables counted (LpData::tableId).
  std::unordered_set<const void*> tableIds;
  // Zero the counts and start a new tally id.
  void clear();
  // True the first time this tally meets the object with this mark.
  bool first(uint64_t& mark) const {
    if (mark == id) return false;
    mark = id;
    return true;
  }
  void add(const Engine& engine);
  void addCheckpoint(const Checkpoint& cp);
  void addTable(const LpData& lp);
  // A factor epoch and its LP version, each if not counted yet.
  void addEpoch(const FactorEpoch& e);
  // Engines and checkpoints known to be new to this tally: objects no other
  // counted object reaches (an incremental tally's sealed snapshots, see
  // SnapshotPart), given as counts and bytes.
  void addUnique(int64_t engineCount, int64_t checkpointCount, size_t ownBytes, size_t cpBytes) {
    engines += engineCount;
    checkpoints += checkpointCount;
    checkpointBytes += cpBytes;
    bytes += ownBytes + cpBytes;
  }
  // The workspace's recycled checkpoint storage (pool): a pooled
  // checkpoint keeps its arrays and its factor mark.
  void addPool(const Workspace& ws);
};

// Edit-log history.  The caller's edit log collects the
// indices of the bounds it changes during an epoch (between two engine
// solves) and starts a new epoch after each solve; the caller records with
// each state the epoch whose start its bounds match (valid while the
// engine's boundsMark() stays).  A state restored from the caller's
// checkpoint cache usually has an older epoch, and was then solved with
// a full O(n + m) bound diff.  The history keeps the index sets of the last
// epochs, so the bounds changed since any covered epoch are their union:
// applied in ascending order (columns, then rows) these are exactly the
// non-trivial calls of the full diff, in the same order.
class EditHistory {
 public:
  // No epoch before `epoch` is covered (new workspace, bounds changed
  // outside the log).
  void reset(uint64_t epoch);
  // Records the index sets of the closing epoch `epoch` (overflow: the set
  // is incomplete; nothing up to it stays covered).  Keeps at most
  // kMaxEpochs epochs and cap indices in total.
  void push(uint64_t epoch, const std::vector<LpIndex>& cols, const std::vector<LpIndex>& rows, bool overflow,
            size_t cap);
  // Union of the epochs since `since` and the current sets (epoch
  // `current`), ascending, into cols / rows.  false when `since` is not
  // covered or the union exceeds cap.
  bool collect(uint64_t since, uint64_t current, const std::vector<LpIndex>& curCols,
               const std::vector<LpIndex>& curRows, int numCol, int numRow, size_t cap, std::vector<LpIndex>& cols,
               std::vector<LpIndex>& rows);
  int64_t replays = 0;   // successful collects
  int64_t declines = 0;  // collects refused (not covered / too large)

 private:
  static constexpr size_t kMaxEpochs = 256;
  struct Epoch {
    uint64_t epoch = 0;
    std::vector<LpIndex> cols, rows;
  };
  std::vector<Epoch> ring_;  // epochs [first_, next_) at ring_[e % kMaxEpochs]
  uint64_t first_ = 0, next_ = 0;
  size_t entries_ = 0;
  std::vector<uint8_t> markCol_, markRow_;
};

struct Workspace {
  DualSimplex ds;
  EditHistory editHistory;
  Engine* owner = nullptr;  // engine whose state ds currently holds
  uint64_t nextSerial = 0;
  std::vector<Checkpoint> pool;  // recycled checkpoint storage (at most kCheckpointPool)
  static constexpr size_t kCheckpointPool = 8;
  // Expansion of the last lean snapshot whose costs/bounds were read
  // (exports of a snapshot), by checkpoint stamp.
  DualState exportState;
  uint64_t exportStamp = 0;
  // Accounting.
  int64_t snapshots = 0;        // checkpoint copies made
  int64_t sharedSnapshots = 0;  // snapshots that shared their base (no copy)
  // A base the state differs from by zero-pivot solves is shared too
  // (restored by a full bound diff).
  size_t sharedBytes = 0;  // bytes those shares did not copy
  int64_t activations = 0;
  int64_t activationFailures = 0;
  double snapshotSeconds = 0;
  double activationSeconds = 0;
  size_t snapshotBytes = 0;
  // Export buffers of destroyed engines, handed to new engines whose
  // buffer of the same capacity is still empty (no allocation and zero
  // fill per node; every export overwrites the whole buffer).
  // Only buffers whose capacity is the live column or row count are
  // pooled (exportFits): after a row event the row-sized ones of the
  // earlier row set never match again, and kept in the pool they turned
  // away every later buffer (2026-11-15).
  static constexpr size_t kExportPool = 32;
  std::vector<std::vector<double>> exportPool;
  bool exportFits(size_t capacity) const;
  // Scratch of Engine::wrongSignedUnfixes (fixed-variable bits of the
  // live state), on the workspace's thread.
  std::vector<uint64_t> fixScratch;
};

// What a snapshot holds for the memory tally, read without a tally: its
// own bytes (Engine::ownBytes), its checkpoint with the number of
// engines holding it and its bytes as the tally counts them, the factor
// epoch it pins (null once released for a start) and its row set.  An
// incremental tally keeps these for snapshots nothing else reaches and
// counts them with MemoryTally::addUnique / addEpoch / addTable
// (BeersLpStartStore's sealed kept states); a snapshot is not changed by
// anything but calls on it, so the figures hold until it is used.
struct SnapshotPart {
  size_t ownBytes = 0, checkpointBytes = 0;
  const Checkpoint* checkpoint = nullptr;
  long holders = 0;  // engines holding the checkpoint
  FactorEpoch* epoch = nullptr;
  const LpData* lp = nullptr;
};

class Engine {
 public:
  enum Kind : uint8_t { kPending = 0, kLive, kSnapshot };

  // A pending engine for `basis`.
  Engine(std::shared_ptr<Workspace> ws, const LpBasis& basis);
  // A live engine with the state of `source` (copy before mutate).  If
  // source owns the workspace it keeps it as a snapshot; a snapshot source
  // is activated.  A pending source gives a pending engine.
  Engine(std::shared_ptr<Workspace> ws, Engine& source);
  ~Engine();
  Engine(const Engine&) = delete;
  Engine& operator=(const Engine&) = delete;

  Kind kind() const { return kind_; }
  uint64_t serial() const { return serial_; }
  uint64_t generation() const { return ws_->ds.generation(); }
  const std::shared_ptr<Workspace>& workspace() const { return ws_; }
  int numCol() const { return ws_->ds.numCol(); }
  // Rows of THIS engine's state: a snapshot keeps the row set it was taken
  // on (row events reconcile it at activation).
  int numRow() const {
    if (kind_ == kSnapshot && cp_) return cp_->state.m;
    if (kind_ == kPending && pending_.valid) return int(pending_.row_status.size());
    return ws_->ds.numRow();
  }

  // Solve of a live or pending engine.  edits.colLower.. must always point
  // at the current bounds (used for a pending engine's cold start and for
  // edits.full).  A pending engine becomes live.
  Result solve(const Edits& edits, const Request& request);

  // State.  nullptr for a pending engine.
  const DualState* state() const;
  bool hasState() const {
    const DualState* s = state();
    return s && s->valid;
  }
  const LpBasis& pendingBasis() const { return pending_; }
  // Makes the workspace hold this engine's state (activation of a
  // snapshot).  false: the checkpoint can no longer be installed.
  bool claim();

  // Exports of this engine's state, original units (buffers filled on
  // first access after a solve; the mutable ones detach an overlay that
  // lives until the next solve or invalidateExports()).
  const std::vector<double>& colValues() const;
  const std::vector<double>& rowValues() const;
  const std::vector<double>& colDuals() const;
  const std::vector<double>& rowDuals() const;
  std::vector<double>& mutableColValues();
  std::vector<double>& mutableColDuals();
  void invalidateExports() { primalFresh_ = dualFresh_ = dualPlain_ = dualOwed_ = false; }
  // The caller read this solve's primal export and not the dual one
  // (the node LP's resolve reads x only).
  // The dual export is then owed: filled at its first access,
  // and in any case before this engine stops being live (detach), so it
  // is always the export of the live state the eager fill would have read
  // (a snapshot sharing an inexact base, or one exported after a row event,
  // would export other bits).  Only a live engine without a fresh dual
  // export owes one.
  void deferDualExport() {
    if (kind_ == kLive && !dualFresh_) dualOwed_ = true;
  }
  bool dualExportOwed() const { return dualOwed_ && !dualFresh_ && kind_ == kLive; }
  // The dual buffers when they hold the plain exports of the live
  // state (colDuals() / rowDuals() of a live engine, not handed out
  // mutably, not the verified bound duals of a cutoff), else nullptr.
  // colDual(j) / rowDual(i) of a live engine equal these entries bit for
  // bit (the same export of the same state), so status readers can use
  // them instead of recomputing a fixed column's reduced cost.
  const double* plainColDuals() const { return dualPlainLive() ? colDual_.data() : nullptr; }
  const double* plainRowDuals() const { return dualPlainLive() ? rowDual_.data() : nullptr; }
  // The live owner's state just went through a row event in place (the
  // workspace appended / deleted rows): it no longer equals its base
  // checkpoint, its statuses (statusMark) and exports are stale.
  void noteRowEvent() {
    base_.reset();
    baseExact_ = false;
    ++statusMark_;
    hasRay_ = false;
    invalidateExports();
  }
  double colDual(int j) const;
  double rowDual(int i) const;

  // a snapshot kept only as a later start gives up what such a start
  // does not use: the factor epoch its checkpoint pins (L/U, eta file and
  // maps: on LPs of a few hundred rows 2-18 times the lean checkpoint)
  // and its export buffers (a start re-solves, its exports are refilled).
  // A later claim refactors from the checkpoint's basis (DualSimplex::
  // activate's invalid-mark path) and keeps the checkpoint's values, so the
  // start is still this state's vertex.  false: nothing to release (not a
  // snapshot, or released already).
  bool releaseForStart();
  bool releasedForStart() const { return kind_ == kSnapshot && cp_ && !cp_->mark.epoch; }
  // A snapshot's tally figures (SnapshotPart); false: not a snapshot.
  bool snapshotPart(SnapshotPart& part) const;

  // Last solve of this state.
  Status lastStatus() const { return lastStatus_; }
  double objective() const { return objective_; }
  // The objective is a valid dual bound of the node (Result contract).
  bool objectiveIsBound() const { return objectiveIsBound_; }
  double maxPrimalInfeasibility() const { return primalInf_; }
  double maxDualInfeasibility() const { return dualInf_; }
  bool farkasRay(LpSparseVector& ray) const;

  // Marks for what a caller derives from this engine and caches (each
  // engine's own count; equal marks: nothing changed).  statusMark moves
  // whenever the basis statuses or the row set may have changed (a solve,
  // a row event).  boundsMark moves when the bounds stop being those this
  // engine was solved or derived at: a snapshot that shares its base after
  // zero-pivot solves has the base's bounds (detach).  A pending engine has
  // no state, so neither applies to it.
  uint32_t statusMark() const { return statusMark_; }
  uint32_t boundsMark() const { return boundsMark_; }

  // Puts the retired epochs of this engine's checkpoints to sleep (the
  // pass before a MemoryTally).
  void sleepRetiredEpochs(SleepStats& stats);
  // Bytes a tally added for one engine besides factor epochs and LP tables
  // (its own arrays and its checkpoints counted for the first time): the
  // per-entry figure of the cache bound.  bytes0 etc.: the tally's figures
  // before add().
  static size_t entryBytes(const MemoryTally& t, size_t bytes0, size_t epochBytes0, size_t tableBytes0);
  // Bytes of this engine's own buffers (no checkpoint), see MemoryTally.
  size_t ownBytes() const;
  // The bytes of a snapshot released for a start (releaseForStart) on
  // the workspace's LP, its difference lists left out: no budget of honest
  // bytes holds more than budget / startBytes(ws) such states.
  static size_t startBytes(const Workspace& ws) {
    return sizeof(Engine) + sizeof(Checkpoint) + Checkpoint::leanBytes(ws.ds.numCol(), ws.ds.numRow());
  }

  // The wrong-signed unfixes a solve of this engine starts with at a
  // node's bounds (original units): the variables fixed in this state and
  // not in the node, with at most one finite bound there, whose reduced
  // cost (recomputed from this state's duals) points at an infinite side by
  // more than phase1ShiftLimit tolD: the edit leaves each to the dual phase
  // 1.  false: no state (pending), another generation or row set.
  bool wrongSignedUnfixes(const double* colLower, const double* colUpper, const double* rowLower,
                          const double* rowUpper, int64_t& wrongUnfix) const;
  // The variables whose bounds in this state differ from a node's bounds
  // (original units): the bound edits a solve from this state applies at
  // the node.  On boxed columns (the binary and integer branchings of an
  // integer tree) an edit leaves no dual infeasibility, so this count, not
  // wrongSignedUnfixes, tells two starts of a node apart.  false: no state
  // (pending), another generation or row set.
  bool boundDifferences(const double* colLower, const double* colUpper, const double* rowLower,
                        const double* rowUpper, int64_t& differences) const;

 private:
  friend struct MemoryTally;
  void detach();  // live owner -> snapshot (keeps ownership)
  // The checkpoint storage for a new copy (recycled from the pool).
  std::shared_ptr<Checkpoint> newCheckpoint();
  void evictOwner();  // the current owner (if live) detaches; no owner
  // An empty export buffer takes a pooled one of capacity `size`.
  void reuseBuffer(std::vector<double>& v, size_t size) const;
  // An export buffer given up goes to the workspace pool if it fits the
  // live row set (v may then hold a stale buffer the caller frees).
  void returnBuffer(std::vector<double>& v) const;
  // state() with costs and bounds (a lean snapshot is expanded into the
  // workspace's export buffer).
  const DualState* fullState() const;
  // Row set of a snapshot taken before a row event (exports), else null.
  const LpData* rowSet() const {
    return kind_ == kSnapshot && cp_ && cp_->lp.version() != ws_->ds.layoutVersion() ? &cp_->lp : nullptr;
  }

  std::shared_ptr<Workspace> ws_;
  mutable uint64_t tallyMark_ = 0;  // MemoryTally
  Kind kind_ = kPending;
  std::shared_ptr<Checkpoint> cp_;    // snapshot: its (shared) checkpoint
  std::shared_ptr<Checkpoint> base_;  // live: see "Shared checkpoints"
  bool baseExact_ = false;            // live state == *base_ exactly
  uint32_t statusMark_ = 0;           // see statusMark
  LpBasis pending_;
  uint64_t serial_ = 0;
  Status lastStatus_ = Status::kNotSolved;
  double objective_ = kLpInf;
  bool objectiveIsBound_ = false;
  uint32_t boundsMark_ = 0;  // see boundsMark
  double primalInf_ = kLpInf;
  double dualInf_ = kLpInf;
  std::vector<int32_t> rayIndex_;
  std::vector<double> rayValue_;
  bool hasRay_ = false;
  // Fixedness bits of the snapshot's checkpoint (wrongSignedUnfixes), with the
  // checkpoint they were taken from.
  mutable std::vector<uint64_t> fixBits_;
  mutable const Checkpoint* fixBitsCp_ = nullptr;
  mutable uint64_t fixBitsStamp_ = 0;
  mutable std::vector<double> colValue_, rowValue_, colDual_, rowDual_;
  mutable bool primalFresh_ = false, dualFresh_ = false;
  // The dual buffers are the plain export of the state they were filled
  // from (see plainColDuals).
  mutable bool dualPlain_ = false;
  // See deferDualExport.
  mutable bool dualOwed_ = false;
  bool dualPlainLive() const { return dualFresh_ && dualPlain_ && kind_ == kLive; }
};

}}  // namespace beers::lp

#endif
