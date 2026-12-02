// Basis factorization of Beers LP: structural minor LU + analytic logicals +
// update epochs, with checkpoint marks (beers_lp_design.md, sections 3-5).
// Available under the MIT License; see LICENSE.
//
// Basis header head[r], r = 0..m-1: variable j < n is structural, n + i is
// the logical of row i (column -e_i, value = row activity).  A refactor
// freezes head0 = head in a new FactorEpoch and splits rows into R1 (logical
// nonbasic, factored with the structural basics S as the k x k minor A11)
// and R2 (logical basic).  FTRAN: A11 x_S = b1, x_L = A21 x_S - b2; BTRAN:
// y2 = -c_L, A11^T y1 = c_S + A21^T c_L.  A21 is copied compactly per
// epoch (below).  Then the eta file (EtaFile.h) carries the updates of the
// epoch.
//
// Deferred rows: at refactor, an R2 row whose current bounds are
// both infinite is tagged deferred (row tags: minor / slack / deferred, one
// int8 per row).  FTRAN results omit deferred positions (their components
// are never read: they cannot be pivots and BTRAN rhs vectors are zero
// there), so every non-deferred component stays exact.  The deferred set is
// frozen per epoch; a deferred row gaining a finite bound must be reported
// with flagDeferredActivation(), which requests a refactor.  Without row
// bounds at refactor the deferred set is empty.
//
// Marks: mark() = (epoch, t, serial of slot t).
// restore(mark) truncates the eta file of the mark's epoch to t when the
// serial still matches, making that epoch current if it is an older one
// kept alive by the mark (pointer swap).  Old epochs are recycled only when
// nothing but this object references them.
//
// Implementation choices:
//  - A21 is copied compactly at refactor (reading it through row masks
//    wastes several times the used entries on many LPs); the copy is
//    produced in the minor's input pass, so it costs no extra scan of
//    A[:, S].  FTRAN's x_L update and BTRAN's A21^T c_L gather are then
//    tight loops without masks.
//  - The epoch maps are stored fused for the kernels:
//    pivotOfRow[i] (global row -> pivot or -1), slackPos[i] (position of a
//    basic, non-deferred logical or -1), pivotOfVar[j] (structural -> pivot
//    or -1), posOfPivot / varOfPivot / rowOfPivot per pivot.  pivotOfVar is
//    an n-array per epoch, cleared through varOfPivot on recycling, so a
//    refactor stays O(m + nnz(A[:,S]) + factor work).
//  - Rank deficiency: dependent minor columns are replaced by the logicals
//    of the dependent minor rows (paired in order) in the caller's head and
//    the minor is rebuilt once; the replacements are reported.
//  - The row index of the eta file is always maintained (when enabled at
//    setup); per BTRAN the row-index path is taken when E > 4m or t > 16 and
//    the rhs density is below 5%.
//  - Path choice: one PathState per (solve class, triangle pass).
//  - FTRAN expansion (x_S and A21 x_S into positions) maintains the output
//    index only when a bound of the result size (touched x_S plus their
//    A21 lengths, O(count)) fits the indexed fill; otherwise it accumulates
//    raw values and leaves the result non-indexed (dense path).
//
// Compact etas (EtaMode::kCompact, chosen per epoch at refactor):
// the epoch keeps a CompactEtaFile instead of the position-indexed file, and
// this object tracks the current header headT_ / positions posT_ of the
// compact epoch (rebuilt on restore).  Solves with t = 0 use the B0 kernels
// above unchanged.  With t > 0, FTRAN = minor solve -> v (structural part by
// variable) -> compact eta pass -> expansion of the logical components
// x_{L,i} = a_i^T v - b_i for the current logical rows: the compact A21
// copy for S_0 columns (positions still holding their epoch logical; the
// others, "dirty" positions, are zeroed after that pass), full CSC columns
// for structurals that entered in this epoch, enter patterns for logicals
// that entered.  BTRAN is the exact transpose.  update() needs the entering
// variable in compact mode (update(position, q, alpha)).
#ifndef BEERS_LP_BASIS_FACTOR_H_
#define BEERS_LP_BASIS_FACTOR_H_

#include <cstdint>
#include <memory>
#include <mutex>
#include <vector>

#include "beers/lp/EtaFile.h"
#include "beers/lp/IndexedVector.h"
#include "beers/lp/LpData.h"
#include "beers/lp/MinorFactor.h"
#include "beers/lp/MinorUpdate.h"
#include "beers/lp/Tolerances.h"

namespace beers { namespace lp {

enum class SolveClass : int { kColumn = 0, kTau, kFlip, kRow, kOther };
constexpr int kSolveClassCount = 5;

// kAuto: compact for epochs whose dependent block dominates the basic
// columns (a21Nnz >= compactShare * nnz(A[:, S])), where full etas are
// mostly logical entries.  The engine requests kAuto only without the
// exact-DSE tau FTRAN: with one per iteration the dearer compact FTRAN
// makes full epochs cheaper.
enum class EtaMode : int { kFull = 0, kCompact, kAuto };

// Forrest-Tomlin update of the minor, per epoch: kOff never,
// kOn every epoch (that has no deferred rows), kAuto chosen at each
// refactor from the ending epoch's counters.  The engine runs kAuto;
// kOn / kOff are test setters (DualSimplex::ftMode, setFtMode).
enum class FtMode : int { kOff = 0, kOn, kAuto };

enum RowTag : int8_t { kRowMinor = 0, kRowSlack = 1, kRowDeferred = 2 };

enum class RefactorReason {
  kNone = 0,
  kUpdateCount,
  kEtaWork,
  kRowIndexPool,
  kAccuracy,
  kUpdateRejected,
  kDeferredActivation,
  kCost,     // cost rule: an epoch extended past the cap ends
  kFtLimit,  // Forrest-Tomlin epoch: bordering growth, dead entries, stability
  kCount
};
constexpr int kRefactorReasonCount = int(RefactorReason::kCount);

struct FactorEpoch {
  int numCol = 0;
  int numRow = 0;
  int k = 0;
  std::vector<int32_t> head0;                               // m
  std::vector<int32_t> pivotOfRow;                          // m: R1 row -> pivot, R2 -> -1
  std::vector<int32_t> logicalPos;                          // m: R2 row -> position of its logical
  std::vector<int32_t> slackPos;                            // m: as logicalPos for slack rows, else -1
  std::vector<int8_t> rowTag;                               // m
  std::vector<int32_t> pivotOfVar;                          // n: structural in S -> pivot, else -1
  std::vector<int32_t> posOfPivot, varOfPivot, rowOfPivot;  // k
  std::vector<int32_t> pivotOfPos;                          // m: structural position -> pivot, else -1
  // Compact A21 (entries of S columns on slack rows), built in the minor's
  // input pass: column-wise by local minor column with target = logical
  // position (FTRAN), and row-wise by logical position with the pivot
  // index (BTRAN).  Deferred rows are excluded.
  MinorFactor::Spill a21Col;
  // Base pivots whose minor column has A21 entries, ascending (the
  // fused dense FTRAN expansion visits only these for the logical
  // positions).
  std::vector<int32_t> a21Pivots;
  std::vector<int32_t> a21RowStart, a21RowPivot;  // m + 1, nnz
  DoubleArray a21RowValue;
  MinorFactor minor;
  bool compact = false;  // eta representation of this epoch
  // Compact epochs: deferred rows activated without refactor, each
  // with its row restricted to S_0 (pattern [actStart[a], actStart[a+1])).
  std::vector<int32_t> actRows, actStart, actVar;
  DoubleArray actVal;
  std::vector<int32_t> actOfRow;  // m: index into actRows or -1
  EtaFile etas;                   // full mode
  CompactEtaFile cetas;           // compact mode (also the slot bookkeeping of ft epochs)
  // Forrest-Tomlin epochs: compact = true (logical components
  // regenerated from A21 rows; cetas holds the slots' serials, positions and
  // enter patterns, no etas) and ftu carries the minor update.  While the
  // auto mode samples (ftShadow) ftu also follows full/compact epochs
  // without being used by the solves.
  bool ft = false;
  bool ftShadow = false;
  bool ftAltCompact = false;  // ft epoch: PFI alternative would be compact (mode ratio)
  // The epoch is no factor's current one (retired since its build or
  // restore): it may sleep when checkpoints still pin it.
  bool retiredFlag = false;
  MinorUpdate ftu;
  int64_t structuralNnz = 0;  // nnz(A[:, S])
  int64_t a21Nnz = 0;         // entries of A[:, S] on R2 rows
  int numDeferred = 0;
  // The LP version the epoch was built on (rows and their
  // numbering of every structure above), and per accepted update slot j
  // (1-based) its position and entering variable in this epoch's numbering
  // (-1: unknown, the two-argument update), so the epoch's current header
  // can be rebuilt after a truncation.
  LpData lpv;
  std::vector<int32_t> slotPos, slotEnter;
  // Build cost R of this epoch in eta-entry units: the minor
  // build, epoch maps, and the recompute + full verification that follow a
  // rule refactor (closed-form entry counts).
  double buildWork = 0;
  double buildCost = 0;            // the build part of buildWork (no recompute)
  mutable uint64_t tallyMark = 0;  // MemoryTally
  // Bytes held by the epoch itself; its LP version (lpv) is a shared
  // table, counted once per table by its holders' tally.  The figure
  // the cache and kept bounds read is the one before sleep existed --
  // sleeping files at their awake bytes, the object without its sleep
  // fields -- so that sleeping changes no decision; residentBytes() is
  // what the epoch holds.
  static constexpr size_t kSleepFieldBytes = EtaFile::kSleepFieldBytes + CompactEtaFile::kSleepFieldBytes;
  size_t bytes() const {
    return sizeof(*this) - kSleepFieldBytes + heapBytes(head0) + heapBytes(pivotOfRow) + heapBytes(logicalPos) +
           heapBytes(slackPos) + heapBytes(rowTag) + heapBytes(pivotOfVar) + heapBytes(posOfPivot) +
           heapBytes(varOfPivot) + heapBytes(rowOfPivot) + heapBytes(pivotOfPos) + a21Col.bytes() +
           heapBytes(a21Pivots) + heapBytes(a21RowStart) + heapBytes(a21RowPivot) + heapBytes(a21RowValue) +
           minor.bytes() + heapBytes(actRows) + heapBytes(actStart) + heapBytes(actVar) + heapBytes(actVal) +
           heapBytes(actOfRow) + etas.bytes() + cetas.bytes() + ftu.bytes() + heapBytes(slotPos) + heapBytes(slotEnter);
  }
  // An epoch that is no factor's current one (retired since its build
  // or restore) and still pinned by checkpoints sleeps when the adapter's
  // memory check meets it (its sleep pass, SleepStats; EtaFile sleep);
  // its factor wakes it for a restore or a reuse.  trySleep() sleeps a
  // retired epoch whose eta pools hold more than twice their live entries
  // and at least 16 KB more, returning the bytes it stopped holding (0:
  // stays awake).
  bool asleep() const { return etas.asleep(); }
  bool retired() const { return retiredFlag; }
  size_t trySleep();
  size_t residentBytes() const {
    return bytes() + kSleepFieldBytes - etas.bytes() - cetas.bytes() + etas.residentBytes() + cetas.residentBytes();
  }
};

// Checkpoint handle: {eta count t, serial of slot t, epoch
// id}; the shared_ptr keeps the epoch alive while the handle exists.
struct FactorMark {
  std::shared_ptr<FactorEpoch> epoch;
  int t = -1;
  uint64_t serial = 0;
  uint64_t epochId = 0;  // serial of the epoch (slot 0)
};

class BasisFactor {
 public:
  struct Replacement {
    int position;
    int32_t removed;   // structural taken out
    int32_t inserted;  // logical n + i put in
  };

  void setup(const LpData& lp, const Tolerances& tol, bool rowIndex = true);

  // Factors head (m entries).  rowLower/rowUpper (current row bounds, may
  // be null) classify deferred rows.  On rank deficiency head is repaired in
  // place and the replacements appended to *repaired (if given).  Returns
  // false if head is not a basis (duplicates, wrong count) or the repaired
  // minor is still singular.
  bool refactor(int32_t* head, const double* rowLower, const double* rowUpper,
                std::vector<Replacement>* repaired = nullptr);
  // Markowitz threshold for the following builds (u or the raised value).
  void setRaisedThreshold(bool raised) { raised_ = raised; }
  // Column floors for the following builds (MinorFactor::build).
  void setColumnPivotFloor(bool on) { columnFloor_ = on; }

  // ---- Row events ----
  // The live LP (the object passed to setup) may hold a newer table than
  // the current epoch was built on: rows appended since (the BLOCK: their
  // slacks are basic and are eliminated outside the factor) and rows
  // deleted since (GHOSTS: their slacks are basic in the epoch's basis and
  // are dropped from every result).  All solves, updates and exchanges
  // take and return LIVE rows and positions; live positions are the
  // epoch's positions in order without the ghost slacks' positions,
  // followed by the block rows' slacks in live row order (the caller keeps
  // its header in exactly this order: deletions remove positions, appends
  // add them at the end).  The translation costs O(nnz of the rhs and the
  // result) plus the block rows' entries per solve and is off (bitwise the
  // untranslated kernels) while the live LP is the epoch's.  A refactor
  // builds on the live LP (compaction).  Call noteLayoutChange() after the
  // live LP's table changed.
  void noteLayoutChange();
  // Translation in effect for the current epoch and live LP.
  // false: the layout cannot be served (a deleted row's slack is not basic
  // in the epoch's header); the caller refactors.
  bool layoutOk() {
    ensureLayout();
    return !layoutError_;
  }
  // Live position p holds the slack of a block row (cannot leave: the
  // caller refactors first in full mode; update() refuses).
  bool isBlockPosition(int p) { return ensureLayout() && layout_.facPosOfCur[size_t(p)] < 0; }
  int blockRows() { return ensureLayout() ? layout_.nb : 0; }
  int ghostRows() { return ensureLayout() ? layout_.ghosts : 0; }
  struct LayoutStats {
    int64_t builds = 0;        // layouts computed with translation
    int64_t columnSolves = 0;  // translated FTRANs
    int64_t rowSolves = 0;     // translated BTRANs
    int64_t blockEntries = 0;  // block-row entries visited
    int64_t updates = 0;       // translated updates
    int64_t blockRejects = 0;  // updates refused: a block slack leaving
    int64_t errors = 0;        // layouts that could not be served
  };
  const LayoutStats& layoutStats() const { return lstats_; }

  // FTRAN: out (by position) = B^{-1} rhs (by row).  rhs is not modified.
  void solveColumn(const IndexedVector& rhs, IndexedVector& out, SolveClass cls = SolveClass::kColumn);
  // FTRAN of the column of variable j (structural a_j or logical -e_i).
  void solveVariable(int j, IndexedVector& out, SolveClass cls = SolveClass::kColumn);
  // BTRAN: y (by row) = B^{-T} c (c by position).  c is consumed (cleared).
  void solveRow(IndexedVector& c, IndexedVector& y, SolveClass cls = SolveClass::kRow);

  // Appends the eta of an exchange at position (alphaCol = B^{-1} a_q by
  // position).  false: |alphaCol[position]| < updatePivot; nothing stored,
  // refactorReason() reports kUpdateRejected.
  bool update(int position, const IndexedVector& alphaCol);
  // Same with the entering variable q (required in compact mode).
  bool update(int position, int q, const IndexedVector& alphaCol);
  // Eta representation of the epochs built by later refactors.
  void setEtaMode(EtaMode mode) { etaMode_ = mode; }
  void setFtMode(FtMode mode) { ftMode_ = mode; }
  FtMode ftMode() const { return ftMode_; }
  // Shadow Forrest-Tomlin counter: follow full/compact epochs with
  // an FT structure that the solves do not use.
  // Forrest-Tomlin statistics (shadow or ft epochs).  Per accepted update:
  // stored spike entries, row-eta entries (rho), row links (= spike),
  // dead base entries added; rejections; the PFI comparison (full mode:
  // entries appended to the eta file; compact: etas + patterns; alpha
  // nonzeros).
  struct FtStats {
    int64_t updates = 0, spike = 0, rho = 0, links = 0, dead = 0;
    int64_t borders = 0, kinds[4] = {0, 0, 0, 0};  // S->S, L(R2) leaves/S, S/L(R1), L(R2)/L
    int64_t rejectAccuracy = 0, rejectSmall = 0, shadowStops = 0;
    int64_t pfiStored = 0, alphaNnz = 0;
    double maxRelErr = 0;  // |delta - alpha u_old| / (1 + |delta|)
    // Running max |mult| of the epoch after each accepted update: < 1e2,
    // < 1e4, < 1e6, >= 1e6; and |delta| / |u_old| < 1e-6 counts.
    int64_t multHist[4] = {0, 0, 0, 0}, smallRatio = 0;
    int64_t epochs = 0, ftEpochs = 0, spikeSaved = 0, spikeRecomputed = 0;
    // Mode decisions: count, switches into / out of FT, sums of ratio and
    // share at the decisions (by the ending epoch's mode: 0 PFI, 1 FT).
    int64_t decisions[2] = {0, 0}, switchOn = 0, switchOff = 0;
    double ratioSum[2] = {0, 0}, shareSum[2] = {0, 0};
    // rdtsc: 0 update (row eta + append), 1 FTRAN minor part, 2 BTRAN minor
    // part, 3 spike recompute; FTRAN 4 L, 5 forward, 6 U, 7 pivot->var map,
    // 8 expansion; BTRAN 9 gather, 10 U^T, 11 backward + L^T + rows.
    uint64_t cycles[12] = {};
    // FTRAN expansion (cycles[8]) split: 0 sparse-bound pre-pass, 1
    // pivots and A21 into positions, 2 minus b, 3 work clear, 4 pack; with
    // the solves that ran the dense U pass, their U outputs and positions.
    uint64_t expand[5] = {};
    int64_t denseU = 0, denseUOut = 0, outCount = 0, solves = 0, uWork = 0;
  };
  const FtStats& ftStats() const { return ftStats_; }
  // Work outside the factor of the current iteration (PRICE entries), the
  // denominator part of the mode rule's eta share that the factor does not see.
  void noteIterationWork(int64_t w) {
    if (!workPaused_) epc_.outerWork += double(w);
  }
  double compactShare = 0.6;  // kAuto threshold
  // Compact-mode statistics.
  struct CompactStats {
    int64_t appends = 0;         // compact slots appended
    int64_t etaEntries = 0;      // structural eta entries stored
    int64_t patternEntries = 0;  // leave + enter pattern entries stored
    int64_t compactColumns = 0;  // FTRANs through compact etas (t > 0)
    int64_t compactRows = 0;     // BTRANs through compact etas (t > 0)
    // rdtsc cycles: 0 minor FTRAN, 1 eta forward, 2 expansion, 3 BTRAN
    // gather, 4 eta backward, 5 minor BTRAN, 6 append.
    uint64_t cycles[7] = {};
    int64_t vDense = 0;
    int64_t termB = 0, vCount = 0, outDense = 0;
    uint64_t exp[6] = {};  // FTRANs whose v left indexed mode
  };
  const CompactStats& compactStats() const { return cstats_; }
  // Refactor profile: rdtsc cycles of 0 classification and epoch
  // maps before the minor build, 1 minor build, 2 pivot maps and the
  // row-wise A21 copy, 3 eta file reset and compact state; calls.
  struct RefactorProfile {
    uint64_t cycles[4] = {};
    int64_t calls = 0;
    // Cost-rule calibration: summed raw counts of R's components:
    // 0 Schur entries, 1 Markowitz pivots, 2 singletons, 3 dense pivots,
    // 4 input entries, 5 rows, 6 recompute + verify entries, 7 weighted
    // build part (without the recompute).
    double parts[8] = {};
  };
  const RefactorProfile& refactorProfile() const { return rprof_; }
  // Eta-pass profile (calibration of the cost rule's unit): rdtsc
  // cycles of the full-mode eta passes and the eta entries they touched
  // (all solve classes, also paused ones).
  struct EtaProfile {
    uint64_t cycles = 0;
    int64_t work = 0;
    int64_t calls = 0;
    // rdtsc of the B0 minor passes (full-mode solves): FTRAN L, U and
    // expansion (+ eta pass), BTRAN U^T, L^T.
    uint64_t minorCycles[5] = {};
  };
  const EtaProfile& etaProfile() const { return eprof_; }
  // Deterministic work of the solves, per solve class: calls, result
  // entries (indexed count, else the dimension), minor pivots reached
  // (indexed count of the pivot-space vector, else k), the same weighted by
  // the epoch's mean factor line length fill / rank, the eta count t and
  // the live eta entries at the solve.  O(1) per solve; never reset.
  struct SolveWork {
    int64_t calls = 0, result = 0, pivots = 0, etas = 0;
    double lines = 0, etaEntries = 0;
  };
  const SolveWork& solveWork(SolveClass cls) const { return work_stats_[int(cls)]; }
  // Work units of solve work w, in native synthetic-tick units.
  // Fitted on replay traces against the native solver's cumulative ticks
  // over the same records (one global set): 2.5 per factor line entry
  // reached, 7.5 per eta in the file, 1.25 per live eta entry, 3.75 per
  // result entry.  The native count charges only update (eta) work and
  // hyper-sparse reach, not base-factor passes, so no linear model of real
  // work matches it closely across solve classes.
  static double workUnits(const SolveWork& w) {
    return 2.5 * w.lines + 7.5 * double(w.etas) + 1.25 * w.etaEntries + 3.75 * double(w.result);
  }
  // Work units of the per-iteration solves (column, tau, row) so far.
  double iterationWork() const {
    return workUnits(work_stats_[int(SolveClass::kColumn)]) + workUnits(work_stats_[int(SolveClass::kTau)]) +
           workUnits(work_stats_[int(SolveClass::kRow)]);
  }
  // Solves inside a pause are not counted (basis installation: weight
  // seeding and exchange restores, which a refactor-based solver does as
  // part of its basis install, not as iteration work).
  class WorkPause {
   public:
    explicit WorkPause(BasisFactor& f) : f_(f), was_(f.workPaused_) { f.workPaused_ = true; }
    ~WorkPause() { f_.workPaused_ = was_; }

   private:
    BasisFactor& f_;
    bool was_;
  };
  // Successful refactors and their summed fill (nnz(L) + nnz(U) + rank).
  int64_t refactorBuilds() const { return builds_; }
  // Epochs allocated new (not a spare, not from the pool of released ones).
  int64_t epochAllocations() const { return epochAllocs_; }
  // Sleeping epochs woken for a reuse or a restore, and the wakes'
  // cycles (timers on).
  struct SleepStats {
    int64_t wakes = 0;
    uint64_t wakeCycles = 0;
  };
  const SleepStats& sleepStats() const { return sleepStats_; }
  int64_t refactorFill() const { return buildFill_; }
  // The fill of the last successful refactor.
  int64_t lastRefactorFill() const { return lastFill_; }
  const MinorWorkspace::BuildProfile& minorProfile() const { return ws_.profile; }

  // Cold-restore exchange primitive: replaces the basic
  // variable at position by variable q through an appended eta.  alpha
  // receives B^{-1} a_q (by position).  Refuses (false, nothing stored)
  // when |alpha[position]| < minRelPivot * ||alpha||_inf or below
  // updatePivot.  The caller updates its header (head[position] = q).
  bool exchange(int position, int q, IndexedVector& alpha, double minRelPivot = 0.01);

  // Squared norms of all rows of B^{-1} (exact DSE weights) by position,
  // kSeedBlock rows per pass over the minor's factor (dense block).  Only
  // on a fresh factor (no etas): false otherwise.
  bool rowNormsSquared(double* w);

  FactorMark mark() const;
  uint64_t epochId() const { return current_ ? etaSerial(*current_, 0) : 0; }
  bool restore(const FactorMark& mark);

  RefactorReason refactorReason() const;
  // The update cap does not end the current epoch at t updates
  // (iterations) yet: nohalve FT epoch, cost rule not due, below
  // extendMaxUpdates.
  bool extendPastCap(int t) const;
  // Cost rule: kappa (t S_t - P_t) >= R with
  // t >= refactorMinUpdates.  Deterministic, a function of the eta file
  // state (restored exactly by truncation), the epoch's R and kappa.
  bool costDue() const;
  double costLhs() const;  // kappa (t S_t - P_t)
  double costR() const { return current_ ? current_->buildWork * tol_.refactorCostScale : 0.0; }
  double kappa() const { return tol_.refactorKappaOverride >= 0 ? tol_.refactorKappaOverride : kappa_; }
  int64_t storedS() const;
  int64_t prefixP() const;
  void flagAccuracyFailure() { accuracyFailure_ = true; }
  void flagDeferredActivation() { deferredActivation_ = true; }
  // Compact epochs: row i, deferred at the refactor, becomes an
  // ordinary slack row of the epoch without a refactor (its components are
  // exact in every later solve, also after restoring older marks of the
  // epoch).  false: not a compact epoch or row i is not deferred (the
  // caller then uses flagDeferredActivation()).
  bool activateDeferredRow(int i);

  void setSolvePath(SolvePath mode) { pathMode_ = mode; }
  const PathState& pathState(SolveClass cls, int pass) const { return paths_[int(cls)][pass]; }
  bool hasFactor() const { return current_ != nullptr; }
  const FactorEpoch& epoch() const { return *current_; }
  int numUpdates() const { return current_ ? etaCount(*current_) : 0; }
  // Live eta entries of the current epoch (either representation).

 private:
  static int etaCount(const FactorEpoch& e) { return e.compact ? e.cetas.count() : e.etas.count(); }
  static uint64_t etaSerial(const FactorEpoch& e, int t) { return e.compact ? e.cetas.serial(t) : e.etas.serial(t); }
  static int64_t etaLive(const FactorEpoch& e) {
    if (e.ft) return e.ftu.storedS() + e.cetas.liveEntries();
    return e.compact ? e.cetas.liveEntries() : e.etas.liveEntries();
  }
  // Forrest-Tomlin pieces.
  void ftShadowUpdate(FactorEpoch& e, int position, int q, const IndexedVector& alphaCol);
  // Steps 1-2 of FTRAN for variable q's column into ftSpike_ (dim k0 + t).
  void ftComputeSpike(const FactorEpoch& e, int q);
  // Row eta input (U_t^{-T} e_p or U_t^{-T} A[i, S_t]) into ftEta_; then
  // append.  Returns the append status.
  FtAppend ftAppend(FactorEpoch& e, int position, int q, double alpha, bool shadow);
  bool updateFt(int position, int q, const IndexedVector& alphaCol);
  // FT epochs with t > 0: FTRAN (rhs by row -> out by position; the
  // spike of variable spikeVar is kept for its update) and BTRAN (c by
  // position, consumed -> y by row).  Positions map straight to pivots;
  // the R2 logicals' components follow from the A21 rows over the current
  // structurals), the logical minor columns' from the minor.
  void solveColumnFt(const IndexedVector& rhs, IndexedVector& out, SolveClass cls, int spikeVar);
  void solveRowFt(IndexedVector& c, IndexedVector& y, SolveClass cls);
  bool updateCompact(int position, int q, const IndexedVector& alphaCol);
  bool updateCompactOrFull(int position, int q, const IndexedVector& alphaCol);
  // Full-mode eta append in epoch positions (the public two-argument
  // update without the layout check).
  bool updateFullE(int position, const IndexedVector& alphaCol);
  // kAuto: mode of the next epoch, decided at the end of each epoch.
  bool ftAutoNext_ = false;
  double ftRatioAvg_[2] = {0, 0}, ftShareAvg_[2] = {0, 0};  // by mode (0 PFI, 1 FT)
  bool ftAvgInit_[2] = {false, false};
  bool lastEndedFt_ = false;

 public:
  bool lastEndedFt() const { return lastEndedFt_; }

 private:
  bool ftSpikeValid(const FactorEpoch& e, int q) const;
  FtMode ftMode_ = FtMode::kOff;
  FtStats ftStats_;
  IndexedVector ftWork_, ftSpike_, ftEta_;
  int ftSpikeVar_ = -1;
  uint64_t ftSpikeEpoch_ = 0, ftSpikeSerial_ = 0;
  int ftSpikeT_ = -1;
  FtScratch ftScratch_;
  PathState ftPath_[2];  // update-time U^T solves (dead pivot row / bordered row)
  // Compact mode: current header/positions of the current epoch.
  void clearCompactState();
  void rebuildCompactState();  // head0 + slots 1..t of the current epoch
  void ensureDirty();
  void solveColumnCompact(const IndexedVector& rhs, IndexedVector& out, SolveClass cls);
  void solveRowCompact(IndexedVector& c, IndexedVector& y, SolveClass cls);
  std::shared_ptr<FactorEpoch> obtainEpoch();
  // The current epoch leaves for spare_ (marked retired); an epoch
  // becoming current is woken (and unmarked): with its entries for a
  // restore, without for a reuse (the build resets its files).
  void retireEpoch(std::shared_ptr<FactorEpoch>&& e);
  void wakeEpoch(FactorEpoch& e, bool content);
  SleepStats sleepStats_;
  void scatterRhs(int i, double v, IndexedVector& out);
  void finishColumn(IndexedVector& out, SolveClass cls);

  // Untranslated kernels (epoch rows and positions).
  void solveColumnE(const IndexedVector& rhs, IndexedVector& out, SolveClass cls);
  void solveVariableE(int j, IndexedVector& out, SolveClass cls);
  void solveRowE(IndexedVector& c, IndexedVector& y, SolveClass cls);
  bool updateE(int position, int q, const IndexedVector& alphaCol);
  // Row-event layout translation (see noteLayoutChange).
  struct RowLayout {
    bool valid = false;
    bool active = false;
    const FactorEpoch* epoch = nullptr;
    uint64_t liveVersion = 0;
    int mE = 0, m = 0, nb = 0, ghosts = 0;
    std::vector<int32_t> facRowOfCur;         // live row -> epoch row, or -1 - block
    std::vector<int32_t> curRowOfFac;         // epoch row -> live row or -1 (ghost)
    std::vector<int32_t> facPosOfCur;         // live position -> epoch position, or -1 - block
    std::vector<int32_t> curPosOfFac;         // epoch position -> live position or -1 (ghost slack)
    std::vector<int32_t> blockRow, blockPos;  // per block row: live row, live position
  };
  bool ensureLayout() {
    if (layout_.valid && layout_.epoch == current_.get() && layout_.liveVersion == cur_->version())
      return layout_.active;
    return buildLayout();
  }
  bool buildLayout();
  void growRows(int m);
  // Current header of the current epoch in its own numbering (headF_ by
  // epoch position, posF_ by epoch variable), keyed by (epoch, t, serial).
  struct HeadKey {
    const FactorEpoch* epoch = nullptr;
    int t = -1;
    uint64_t serial = 0;
  };
  bool headFCurrent() const {
    return current_ && headFKey_.epoch == current_.get() && headFKey_.t == etaCount(*current_) &&
           headFKey_.serial == etaSerial(*current_, headFKey_.t);
  }
  void setHeadF(const int32_t* head, int m);
  bool ensureHeadF();
  void recordSlot(int position, int q);
  void solveColumnT(const IndexedVector& rhs, IndexedVector& out, SolveClass cls, int var);
  void solveRowT(IndexedVector& c, IndexedVector& y, SolveClass cls);
  const LpData* cur_ = nullptr;  // the live LP (setup's object)
  int maxRows_ = 0;              // scratch covers this many rows
  RowLayout layout_;
  bool layoutError_ = false;
  HeadKey headFKey_;
  std::vector<int32_t> headF_, posF_;
  IndexedVector rhsF_, outF_, cF_, yF_, alphaF_;
  std::vector<double> blockVal_;
  LayoutStats lstats_;
  const LpData* lp_ = nullptr;  // the current epoch's LP (cur_ while none)
  Tolerances tol_;
  bool rowIndex_ = true;
  bool raised_ = false;
  bool columnFloor_ = false;
  bool accuracyFailure_ = false;
  // Hit factor kappa: eta entries touched by the iteration solves
  // (column, tau, flip, row classes; not paused) since the last update,
  // per S_t, as an EWMA sampled at each update.  Workspace state.
  int64_t etaWork_ = 0;
  double kappa_ = 0;
  bool kappaInit_ = false;
  void noteEtaWork(int64_t w, SolveClass cls) {
    eprof_.work += w;
    ++eprof_.calls;
    if (!workPaused_ && cls != SolveClass::kOther) {
      etaWork_ += w;
      epc_.etaWork += double(w);
    }
  }
  // Per-epoch counters of the Forrest-Tomlin mode selection (workspace; deterministic
  // work counts, accumulated until an epoch ends with >= ftAutoMinUpdates
  // updates seen).
  // The storage ratio comes from sampled updates: in PFI epochs the shadow
  // FT structure follows the first ftAutoMinUpdates updates (exact spike +
  // rho + links against the PFI entries stored), in FT epochs every update
  // (FT entries against what the PFI alternative would store).  After a
  // decision to stay PFI the shadow pauses for 1, 2, 4, ... 64 epochs.
  struct EpochCounters {
    int64_t updates = 0, samples = 0;
    double rNum = 0, rDen = 0;  // PFI entries / FT entries over the samples
    double etaWork = 0, baseWork = 0, outerWork = 0;
  } epc_;
  int ftShadowSkip_ = 0, ftShadowBackoff_ = 0;
  void ftDecide(const FactorEpoch& e);
  void sampleKappa();
  bool deferredActivation_ = false;
  bool updateRejected_ = false;
  SolvePath pathMode_ = SolvePath::kAuto;
  std::shared_ptr<FactorEpoch> current_;
  std::vector<std::shared_ptr<FactorEpoch>> spare_;
  // Epochs released by their last holder (typically a checkpoint's mark)
  // come back here instead of being freed, so a refactor rarely allocates
  // a new epoch (and its maps, factor views and eta file) from scratch.
  // Pure memory reuse: a build overwrites every field it reads.
  struct EpochPool {
    std::mutex mu;
    std::vector<FactorEpoch*> free;
    ~EpochPool() {
      for (FactorEpoch* e : free) delete e;
    }
  };
  struct EpochRecycler {
    std::weak_ptr<EpochPool> pool;
    void operator()(FactorEpoch* e) const;
  };
  std::shared_ptr<EpochPool> pool_;
  MinorWorkspace ws_;
  std::vector<double> seedBlock_;                         // rank x kSeedBlock (rowNormsSquared)
  std::vector<int32_t> seedKey_, seedOrder_, seedCount_;  // rowNormsSquared order
  IndexedVector work_;                                    // pivot space, dim k of the current epoch
  // Refactor scratch.
  std::vector<int32_t> minorRowOfRow_, rowOfMinorRow_, posOfMinorCol_;
  std::vector<int32_t> mStart_, mEnd_;
  PathState paths_[kSolveClassCount][4];
  // Compact mode.
  EtaMode etaMode_ = EtaMode::kFull;
  bool stateValid_ = false;     // headT_/posT_ describe current_ at its t
  std::vector<int32_t> headT_;  // m
  std::vector<int32_t> posT_;   // n + m, -1 nonbasic
  IndexedVector cv_;            // dim n: v (FTRAN) / t_v (BTRAN)
  IndexedVector bRow_;          // dim m: rhs of solveVariable
  // Positions whose variable differs from head0 (latest slot each).
  bool dirtyValid_ = false;
  std::vector<int32_t> dirtyPos_, dirtySlot_;
  StampSet posStamp_;
  CompactStats cstats_;
  RefactorProfile rprof_;
  EtaProfile eprof_;
  static int64_t nonzeros(const IndexedVector& v);
  SolveWork work_stats_[kSolveClassCount];
  int64_t builds_ = 0, buildFill_ = 0, epochAllocs_ = 0;
  int64_t lastFill_ = 0;
  int64_t lastPivots_ = 0;  // minor pivots reached by the current solve
  void noteMinor() { lastPivots_ = work_.indexed() ? work_.count() : current_->k; }
  bool workPaused_ = false;
  void noteSolve(const IndexedVector& out, SolveClass cls) {
    if (workPaused_) {
      lastPivots_ = 0;
      return;
    }
    const FactorEpoch& e = *current_;
    SolveWork& w = work_stats_[int(cls)];
    ++w.calls;
    w.result += out.indexed() ? out.count() : out.dim();
    w.pivots += lastPivots_;
    if (e.k) w.lines += double(lastPivots_) * double(e.minor.fill()) / double(e.k);
    w.etas += etaCount(e);
    w.etaEntries += double(etaLive(e));
    if (cls != SolveClass::kOther)
      epc_.baseWork += double(out.indexed() ? out.count() : out.dim()) +
                       (e.k ? double(lastPivots_) * double(e.minor.fill()) / double(e.k) : 0.0);
    lastPivots_ = 0;
  }
};

}}  // namespace beers::lp

#endif
