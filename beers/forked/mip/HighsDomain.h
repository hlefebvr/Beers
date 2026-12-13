/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/HighsDomain.h; modified for Beers.
#ifndef HIGHS_DOMAIN_H_
#define HIGHS_DOMAIN_H_

#include <algorithm>
#include <cstdint>
#include <deque>
#include <functional>
#include <memory>
#include <set>
#include <vector>

#include "HighsPseudocost.h"
#include "mip/HighsDomainChange.h"
#include "mip/HighsMipSolver.h"
#include "util/HighsCDouble.h"
#include "util/HighsRbTree.h"

class HighsCutPool;
class HighsConflictPool;
class HighsObjectiveFunction;

class HighsDomain {
 public:
  struct Reason {
    HighsInt type;
    HighsInt index;

    enum {
      kBranching = -1,
      kUnknown = -2,
      kModelRowUpper = -3,
      kModelRowLower = -4,
      kCliqueTable = -5,
      kConflictingBounds = -6,
      kObjective = -7,
    };
    static Reason branching() { return Reason{kBranching, 0}; }
    static Reason unspecified() { return Reason{kUnknown, 0}; }
    static Reason cliqueTable(HighsInt col, HighsInt val) {
      return Reason{kCliqueTable, 2 * col + val};
    }
    static Reason modelRowUpper(HighsInt row) {
      return Reason{kModelRowUpper, row};
    }
    static Reason modelRowLower(HighsInt row) {
      return Reason{kModelRowLower, row};
    }
    static Reason cut(HighsInt cutpool, HighsInt cut) {
      return Reason{cutpool, cut};
    }
    static Reason conflictingBounds(HighsInt pos) {
      return Reason{kConflictingBounds, pos};
    }
    static Reason objective() { return Reason{kObjective, 0}; }
  };

  class ConflictSet {
    friend class HighsDomain;
    HighsDomain& localdom;
    const HighsDomain& globaldom;

   public:
    struct LocalDomChg {
      HighsInt pos;
      mutable HighsDomainChange domchg;

      bool operator<(const LocalDomChg& other) const { return pos < other.pos; }
    };

    ConflictSet(HighsDomain& localdom, const HighsDomain& globaldom);

    void conflictAnalysis(HighsConflictPool& conflictPool,
                          HighsPseudocost& pseudocost);
    void conflictAnalysis(const HighsInt* proofinds, const double* proofvals,
                          HighsInt prooflen, double proofrhs,
                          HighsConflictPool& conflictPool,
                          HighsPseudocost& pseudocost);

   private:
    std::set<LocalDomChg> reasonSideFrontier;
    std::set<LocalDomChg> reconvergenceFrontier;
    std::vector<std::set<LocalDomChg>::iterator> resolveQueue;
    std::vector<LocalDomChg> resolvedDomainChanges;

    struct ResolveCandidate {
      double delta;
      double baseBound;
      double prio;
      HighsInt boundPos;
      HighsInt valuePos;

      bool operator<(const ResolveCandidate& other) const {
        if (prio > other.prio) return true;
        if (other.prio > prio) return false;

        return boundPos < other.boundPos;
      }
    };

    std::vector<ResolveCandidate> resolveBuffer;

    void pushQueue(std::set<LocalDomChg>::iterator domchgPos);
    std::set<LocalDomChg>::iterator popQueue();
    void clearQueue();
    HighsInt queueSize() const;
    bool resolvable(HighsInt domChgPos) const;

    static std::pair<std::set<LocalDomChg>::iterator, bool> insertIntoFrontier(
        std::set<LocalDomChg>& frontier, const LocalDomChg& locdomchg);

    HighsInt resolveDepth(std::set<LocalDomChg>& frontier, HighsInt depthLevel,
                          HighsInt stopSize, HighsPseudocost& pseudocost,
                          HighsInt minResolve = 0,
                          bool increaseConflictScore = false);

    HighsInt computeCuts(HighsInt depthLevel, HighsConflictPool& conflictPool,
                         HighsPseudocost& pseudocost);

    bool explainInfeasibility();

    bool explainInfeasibilityConflict(const HighsDomainChange* conflict,
                                      HighsInt len);

    bool explainInfeasibilityLeq(const HighsInt* inds, const double* vals,
                                 HighsInt len, double rhs, double minActivity);

    bool explainInfeasibilityGeq(const HighsInt* inds, const double* vals,
                                 HighsInt len, double rhs, double maxActivity);

    bool explainBoundChange(const std::set<LocalDomChg>& currentFrontier,
                            LocalDomChg domchg);

    // bool explainBoundChange(HighsInt pos) {
    //   return explainBoundChange(LocalDomChg{pos,
    //   localdom.domchgstack_[pos]});
    // }

    bool explainBoundChangeConflict(const LocalDomChg& domchg,
                                    const HighsDomainChange* conflict,
                                    HighsInt len);

    bool explainBoundChangeLeq(const std::set<LocalDomChg>& currentFrontier,
                               const LocalDomChg& domChg, const HighsInt* inds,
                               const double* vals, HighsInt len, double rhs,
                               double minActivity);

    bool explainBoundChangeGeq(const std::set<LocalDomChg>& currentFrontier,
                               const LocalDomChg& domChg, const HighsInt* inds,
                               const double* vals, HighsInt len, double rhs,
                               double maxActivity);

    bool resolveLinearLeq(HighsCDouble M, double Mlower, const double* vals);

    bool resolveLinearGeq(HighsCDouble M, double Mupper, const double* vals);
  };

  struct CutpoolPropagation {
    HighsInt cutpoolindex;
    HighsDomain* domain;
    HighsCutPool* cutpool;
    std::vector<HighsCDouble> activitycuts_;
    std::vector<HighsInt> activitycutsinf_;
    std::vector<uint8_t> propagatecutflags_;
    std::vector<HighsInt> propagatecutinds_;
    std::vector<double> capacityThreshold_;

    CutpoolPropagation(HighsInt cutpoolindex, HighsDomain* domain,
                       HighsCutPool& cutpool);

    CutpoolPropagation(const CutpoolPropagation& other);

    CutpoolPropagation& operator=(const CutpoolPropagation& other);

    ~CutpoolPropagation();

    void recomputeCapacityThreshold(HighsInt cut);

    void cutAdded(HighsInt cut, bool propagate);

    void cutDeleted(HighsInt cut, bool deletedOnlyForPropagation = false);

    void markPropagateCut(HighsInt cut);

    void updateActivityLbChange(HighsInt col, double oldbound, double newbound,
                                bool threshold, bool activity,
                                bool infeasdomain);

    void updateActivityUbChange(HighsInt col, double oldbound, double newbound,
                                bool threshold, bool activity,
                                bool infeasdomain);
  };

  struct ConflictPoolPropagation {
    HighsInt conflictpoolindex;
    HighsDomain* domain;
    HighsConflictPool* conflictpool_;
    std::vector<HighsInt> colLowerWatched_;
    std::vector<HighsInt> colUpperWatched_;
    std::vector<uint8_t> conflictFlag_;
    std::vector<HighsInt> propagateConflictInds_;

    struct WatchedLiteral {
      HighsDomainChange domchg = {0.0, -1, HighsBoundType::kLower};
      HighsInt prev = -1;
      HighsInt next = -1;
    };

    std::vector<WatchedLiteral> watchedLiterals_;

    ConflictPoolPropagation(HighsInt conflictpoolindex, HighsDomain* domain,
                            HighsConflictPool& cutpool);

    ConflictPoolPropagation(const ConflictPoolPropagation& other);

    ConflictPoolPropagation& operator=(const ConflictPoolPropagation& other);

    ~ConflictPoolPropagation();

    void linkWatchedLiteral(HighsInt linkPos);

    void unlinkWatchedLiteral(HighsInt linkPos);

    void conflictAdded(HighsInt conflict);

    void conflictDeleted(HighsInt conflict);

    void markPropagateConflict(HighsInt conflict);

    void updateActivityLbChange(HighsInt col, double oldbound, double newbound);

    void updateActivityUbChange(HighsInt col, double oldbound, double newbound);

    void propagateConflict(HighsInt conflict);
  };

 private:
  struct ObjectivePropagation {
    HighsDomain* domain = nullptr;
    const HighsObjectiveFunction* objFunc;
    const double* cost;
    HighsCDouble objectiveLower;
    HighsInt numInfObjLower;
    double capacityThreshold;
    bool isPropagated;

    struct ObjectiveContribution {
      double contribution;
      HighsInt col;
      HighsInt partition;
      highs::RbTreeLinks<HighsInt> links;
    };

    class ObjectiveContributionTree;

    std::vector<ObjectiveContribution> objectiveLowerContributions;
    std::vector<std::pair<HighsInt, HighsInt>> contributionPartitionSets;
    std::vector<double> propagationConsBuffer;
    struct PartitionCliqueData {
      double multiplier;
      HighsInt rhs;
      bool changed;
    };

    std::vector<PartitionCliqueData> partitionCliqueData;

    ObjectivePropagation() {
      objFunc = nullptr;
      cost = nullptr;
      objectiveLower = 0.0;
      numInfObjLower = 0;
      capacityThreshold = 0.0;
      isPropagated = false;
    }
    ObjectivePropagation(HighsDomain* domain);

    bool isActive() const { return domain != nullptr; }

    // Both activity updates below are no-ops for a column without objective
    // coefficient; the domain's updates skip the call for those.
    bool hasCost(HighsInt col) const { return cost[col] != 0.0; }

    void updateActivityLbChange(HighsInt col, double oldbound, double newbound);

    void updateActivityUbChange(HighsInt col, double oldbound, double newbound);

    bool shouldBePropagated() const;

    void propagate();

    void debugCheckObjectiveLower() const;

    // construct the proot constraint at the time when the domain change stack
    // had the given size
    void getPropagationConstraint(HighsInt domchgStackSize, const double*& vals,
                                  const HighsInt*& inds, HighsInt& len,
                                  double& rhs, HighsInt domchgCol = -1);

   private:
    void recomputeCapacityThreshold();
  };

  std::vector<uint8_t> changedcolsflags_;
  std::vector<HighsInt> changedcols_;

  // Rows whose node-local bounds were tightened by row-active complementarity
  // branching, pending flush to the LP relaxation.  Mirrors changedcols_.
  std::vector<uint8_t> changedrowsflags_;
  std::vector<HighsInt> changedrows_;

  std::vector<std::pair<HighsInt, HighsInt>> propRowNumChangedBounds_;
  // Reusable scratch for propagate()'s deduced bound changes; grows only.
  // Per-object so each concurrent private domain copy has its own.
  std::vector<HighsDomainChange> changedboundbuf_;
  // see setPropagateRoundLimit; never copied (a copy propagates fully)
  HighsInt propagateRoundLimit_ = -1;

  std::vector<HighsDomainChange> domchgstack_;
  std::vector<Reason> domchgreason_;
  std::vector<std::pair<double, HighsInt>> prevboundval_;
  // Per stack entry: kDomchgSuperseded once a later entry changes the same
  // column (row) side, i.e. the entry is no longer its side's current
  // position; kDomchgBranchChain when the entry or an earlier change of its
  // side on the stack is a branching.  Set on push, the superseded bit
  // cleared again when the later entry is backtracked; they answer
  // getReducedDomainChangeStack's two questions per entry without the
  // per-side positions and the walks along prevboundval_.
  static constexpr uint8_t kDomchgSuperseded = 1;
  static constexpr uint8_t kDomchgBranchChain = 2;
  std::vector<uint8_t> domchgflags_;
  // The smallest stack length since the last takeStackFloor (never copied):
  // the entries below it are the ones present then.
  HighsInt stackFloor_ = 0;
  void pushDomchgFlags(HighsInt prevPos, bool branching) {
    uint8_t flags = branching ? kDomchgBranchChain : 0;
    if (prevPos != -1) {
      flags |= domchgflags_[prevPos] & kDomchgBranchChain;
      domchgflags_[prevPos] |= kDomchgSuperseded;
    }
    domchgflags_.push_back(flags);
  }

  std::vector<HighsCDouble> activitymin_;
  std::vector<HighsCDouble> activitymax_;
  std::vector<HighsInt> activitymininf_;
  std::vector<HighsInt> activitymaxinf_;
  std::vector<double> capacityThreshold_;
  std::vector<uint8_t> propagateflags_;
  std::vector<HighsInt> propagateinds_;
  int64_t prop_work_ = 0;
  // entries of the model rows and cuts propagate() has scanned, and the
  // complementarity pairs it has examined (see getScanWork)
  int64_t prop_row_entries_ = 0;
  int64_t prop_pair_work_ = 0;
  ObjectivePropagation objProp_;

  HighsMipSolver* mipsolver;

 private:
  std::deque<CutpoolPropagation> cutpoolpropagation;
  std::deque<ConflictPoolPropagation> conflictPoolPropagation;

  bool infeasible_ = false;
  Reason infeasible_reason;
  HighsInt infeasible_pos;

  // markPropagate for a row whose queue flag is known to be clear; defined
  // (forced inline) in HighsDomain.cpp for the activity updates' loops.
  template <bool kMinActivityMoved>
  void markPropagateUnqueued(HighsInt row);

  void updateActivityLbChange(HighsInt col, double oldbound, double newbound);

  void updateActivityUbChange(HighsInt col, double oldbound, double newbound);

  void updateThresholdLbChange(HighsInt col, double newbound, double val,
                               double& threshold) const;

  void updateThresholdUbChange(HighsInt col, double newbound, double val,
                               double& threshold) const;

  void recomputeCapacityThreshold(HighsInt row);

  void updateRedundantRows(HighsInt row);

  // complmarks = false skips the complementarity dirty marks (backtrack()
  // for an entry whose marks are known to be set, see complMarksLivePos_)
  double doChangeBound(const HighsDomainChange& boundchg,
                       bool complmarks = true);
  // Row-active branching helpers (mirror the column path for row bounds).
  double doChangeRowBound(const HighsDomainChange& boundchg,
                          bool complmarks = true);
  void changeRowBound(HighsDomainChange boundchg, Reason reason);
  // Current node-local bound / stack position for a domain change that may
  // target a row (isRow) or a column.
  double curLower(const HighsDomainChange& c) const {
    return c.isRow ? row_lower_[c.column] : col_lower_[c.column];
  }
  double curUpper(const HighsDomainChange& c) const {
    return c.isRow ? row_upper_[c.column] : col_upper_[c.column];
  }
  HighsInt& lowerPosRef(const HighsDomainChange& c) {
    return c.isRow ? rowLowerPos_[c.column] : colLowerPos_[c.column];
  }
  HighsInt& upperPosRef(const HighsDomainChange& c) {
    return c.isRow ? rowUpperPos_[c.column] : colUpperPos_[c.column];
  }
  // The stack-position slot recording where this change's bound currently
  // comes from.  The ONE place the (isRow x boundtype) dispatch for stack
  // bookkeeping lives -- the setDomainChangeStack/backtrack loops must not
  // re-open-code it (they used to, four times).  Bound APPLICATION
  // dispatches separately, via changeBound -> changeRowBound.
  HighsInt& posSlot(const HighsDomainChange& c) {
    return c.boundtype == HighsBoundType::kLower ? lowerPosRef(c)
                                                 : upperPosRef(c);
  }

 public:
  // The stack position of the change's side's current bound (-1: global).
  HighsInt currentPosition(const HighsDomainChange& c) const {
    if (c.boundtype == HighsBoundType::kLower)
      return c.isRow ? rowLowerPos_[c.column] : colLowerPos_[c.column];
    return c.isRow ? rowUpperPos_[c.column] : colUpperPos_[c.column];
  }

 private:
  // True if any row-active branching change is on the domain-change stack.
  // Row literals cannot be represented in the column-literal conflict
  // machinery, so conflict analysis is skipped when one is present.
  bool stackHasRowChange() const {
    // Row changes only arise from row-pair branching; without registered
    // row pairs the answer is always false -- skip the O(stack) walk that
    // would otherwise run on every conflict-analysis call on plain MIPs.
    if (mipsolver->model_->bilevel_.row_pairs.empty()) return false;
    for (const HighsDomainChange& c : domchgstack_)
      if (c.isRow) return true;
    return false;
  }

  std::vector<HighsInt> colLowerPos_;
  std::vector<HighsInt> colUpperPos_;
  std::vector<HighsInt> rowLowerPos_;
  std::vector<HighsInt> rowUpperPos_;
  std::vector<HighsInt> branchPos_;
  HighsHashTable<HighsInt> redundantRows_;
  bool recordRedundantRows_ = false;

  // --- Dirty-set filtering for propagateComplementarity (column pairs) ---
  //
  // A column pair's rules read ONLY the four member bounds (plus per-pair
  // constants), and both rules are idempotent: after a pair is visited its
  // trigger condition is false, or re-firing it is a changeBound no-op.
  // Hence a pair whose members' bounds did not change since its last visit
  // cannot fire, and the per-round scan over ALL pairs (Theta(#pairs), 1.4M
  // on supportcase19_0_100) can be filtered to the pairs incident to bound
  // changes with bit-identical propagation behaviour.  doChangeBound is the
  // single writer of col_lower_/col_upper_ after construction (applies,
  // implications, backtracks, setDomainChangeStack all funnel through it),
  // so marking there covers tightenings AND backtrack restorations.
  //
  // Visitation-order equivalence with the unfiltered pass (required: the
  // domchgstack_ must come out bit-identical, or trees change): the dirty
  // pairs are processed in ascending pair index; a pair marked while the
  // sweep is at cursor k joins the SAME sweep if its index is > k (the full
  // pass would still reach it) and waits for the next call otherwise (the
  // full pass had already passed it).  Row pairs are NOT filtered: their
  // rules read incrementally-maintained row activities (any member column
  // of the row can re-arm them), and their count is orders of magnitude
  // smaller (132 vs 1.43M on supportcase19), so the full loop stays.
  //
  // All state is per-instance (worker-local domains propagate concurrently);
  // the immutable adjacency is shared across copies via shared_ptr.
  struct ComplPairAdjacency {
    // Signature of the pair data this adjacency was built from; checked on
    // every propagateComplementarity entry, rebuilt (+ full rescan) on any
    // mismatch (pairs remap / restart / presolve round).
    const void* pairs_data = nullptr;
    size_t num_pairs = 0;
    HighsInt num_col = 0;
    // col -> incident column-pair indices, CSR (a col is `first` of a few
    // pairs and `second` of at most one).
    std::vector<HighsInt> colStart;
    std::vector<HighsInt> colEntry;
    // Row pairs (2026-09-15): same scheme.  A row pair (row, lam) reads the
    // row's activity bounds (any member column of the row can move them),
    // lam's bounds and the row's own bounds, so it is marked from every
    // bound change of a member column, of lam, and of the row.
    const void* rp_data = nullptr;
    size_t num_row_pairs = 0;
    HighsInt num_row = 0;
    std::vector<HighsInt> rowStart, rowEntry;  // model row -> row-pair indices
    std::vector<HighsInt> lamStart, lamEntry;  // col -> row pairs where it is lam
    std::vector<uint8_t> colTouchesRowPair;    // col appears in a row with a pair
    // col -> the row pairs complMarkRowPairsForCol marks, in its order: the
    // pairs where col is lam, then the pairs of each row of col's column
    // (matrix order).  Built from the same matrix as colTouchesRowPair; a
    // row pair has one row, so the list has no repeats (the walk over
    // the column's rows was up to 16 % of the probe's apply + undo).
    std::vector<HighsInt> markStart, markEntry;
  };
  std::shared_ptr<const ComplPairAdjacency> complAdj_;
  std::vector<uint8_t> complPairDirty_;
  // Pairs to (re)examine on the next propagateComplementarity call.  May
  // contain entries whose flag was already consumed (harmless duplicates).
  std::vector<HighsInt> complDirtyPairs_;
  // Min-heap of pairs marked during the current sweep with index > cursor;
  // empty outside propagateComplementarity.
  std::vector<HighsInt> complInpassHeap_;
  // Sweep cursor: -1 outside the incremental sweep (all marks defer to the
  // next call), otherwise the pair index currently being processed.
  HighsInt complCursor_ = -1;
  // Examine every pair on the next call (construction, adjacency rebuild,
  // or an infeasibility-aborted full scan).
  bool complFullScan_ = true;
  // Row-pair mirror of the state above.
  std::vector<uint8_t> complRowPairDirty_;
  std::vector<HighsInt> complDirtyRowPairs_;
  std::vector<HighsInt> complRowInpassHeap_;
  HighsInt complRowCursor_ = -1;
  bool complRowFullScan_ = true;
  HighsInt stackWatchPos_ = -1;
  // Every stack entry at a position >= this was pushed after the last call
  // that could clear dirty flags (propagateComplementarity, an adjacency
  // rebuild): the marks its bound change made are all still set, so undoing
  // it would mark nothing new and backtrack() skips its marks.  Set to
  // the stack size when such a call returns; lowered with the stack when it
  // shrinks (whatever is pushed above the new top comes after that call).
  HighsInt complMarksLivePos_ = 0;

  // Anchored scans of long model rows.  A model row of at least
  // kAnchoredRowMinLen entries whose scanned sides each have exactly one
  // infinite contribution deduces only on those entries, yet propagate()
  // walked the whole row for them and for its capacity threshold (on
  // sp98ic_0_100 one 11405-entry row took 96 % of the lambda-probe's scanned
  // entries and never deduced anything).  For such a row the domain keeps,
  // per anchor state (stack size q, taken just below the last branching),
  // the row's capacity threshold, a witness column (an unfixed entry
  // attaining it), and its infinite contributions per side.  A later scan
  // at stack size T, with the stack never below q in between, differs from
  // the anchor state only in the columns of stack[q, T): the threshold is
  // the anchor's maximum extended by those entries (a maximum, so exact and
  // order-free, while the witness is not among them), and the single
  // infinite entry of each scanned side is found among the anchor's and
  // those entries and handed to propagateRowUpper / propagateRowLower as a
  // one-entry row, which runs that entry's code of the full scan.  Anything
  // else (no valid anchor, the witness changed, more than two infinite
  // entries at the anchor, a candidate count other than one, a delta walk
  // over a quarter of the row) scans the row in full and re-anchors it.
  struct AnchoredRow {
    HighsInt q = -1;        // anchor stack size; -1: no valid anchor
    double cap = 0.0;       // capacity threshold at the anchor state
    HighsInt witness = -1;  // column keeping cap exact; -1: no unfixed entry
    HighsInt ninfmin = 0;   // infinite contributions at q (3: more than 2)
    HighsInt ninfmax = 0;
    HighsInt infmincol[2] = {-1, -1};
    HighsInt infmaxcol[2] = {-1, -1};
    double infminval[2] = {0.0, 0.0};
    double infmaxval[2] = {0.0, 0.0};
  };
  static constexpr HighsInt kAnchoredRowMinLen = 1024;
  // per model row: index into anchoredRows_ or -1; built lazily, never
  // copied (a copy re-anchors)
  std::vector<HighsInt> anchoredRowId_;
  std::vector<AnchoredRow> anchoredRows_;
  // largest anchor among the valid ones (-1: none), for backtrack()
  HighsInt anchoredMaxQ_ = -1;
  // re-anchoring scratch: column -> slot in anchoredOv_ (or -1)
  std::vector<HighsInt> anchoredColSlot_;
  struct AnchoredOverride {
    HighsInt col;
    double lb, ub;
    bool lbset, ubset;
  };
  std::vector<AnchoredOverride> anchoredOv_;
  void anchoredRowsClear() {
    anchoredRowId_.clear();
    anchoredRows_.clear();
    anchoredMaxQ_ = -1;
  }
  // the stack was rewritten without restoring bounds: every anchor is void
  void anchoredRowsInvalidate() {
    for (AnchoredRow& a : anchoredRows_) a.q = -1;
    anchoredMaxQ_ = -1;
  }
  // the stack shrank to newsize: anchors above it are void
  void anchoredRowsBacktracked(HighsInt newsize) {
    if (anchoredMaxQ_ <= newsize) return;
    anchoredMaxQ_ = -1;
    for (AnchoredRow& a : anchoredRows_) {
      if (a.q > newsize) a.q = -1;
      anchoredMaxQ_ = std::max(anchoredMaxQ_, a.q);
    }
  }
  bool anchoredRowScan(HighsInt row, bool propRowBoth,
                       HighsDomainChange* boundchgs, HighsInt& nup,
                       HighsInt& nlo);
  // BEERS_PROP_ROW_ANCHOR_SHADOW: the lookup against a full scan of the row
  void anchoredRowShadowCheck(HighsInt row, bool upscan, bool loscan,
                              double cap, HighsInt ucol, HighsInt lcol) const;
  bool anchoredRowLookup(HighsInt row, const AnchoredRow& a, bool upscan,
                         bool loscan, double& cap, HighsInt& ucol,
                         double& uval, HighsInt& lcol, double& lval) const;
  void anchoredRowRebuild(HighsInt row, AnchoredRow& a);

  void complMarkRowPair(HighsInt p) {
    if (complRowPairDirty_[p]) return;
    complRowPairDirty_[p] = 1;
    if (complRowCursor_ >= 0 && p > complRowCursor_) {
      complRowInpassHeap_.push_back(p);
      std::push_heap(complRowInpassHeap_.begin(), complRowInpassHeap_.end(),
                     std::greater<HighsInt>());
    } else {
      complDirtyRowPairs_.push_back(p);
    }
  }
  // Mark the row pairs a column-bound change can re-arm (lam pairs of the
  // column + pairs of every row the column appears in) / a row-bound change
  // can re-arm (pairs of that row).  Defined in the .cpp (need the matrix).
  void complMarkRowPairsForCol(HighsInt col);
  void complMarkRowPairsForRow(HighsInt row);

  // Mark all column pairs incident to col; called from doChangeBound on any
  // actual column-bound mutation.
  void complMarkColDirty(HighsInt col) {
    if (!complAdj_) return;
    const ComplPairAdjacency& adj = *complAdj_;
    if (col < 0 || col >= adj.num_col) return;
    const HighsInt start = adj.colStart[col];
    const HighsInt end = adj.colStart[col + 1];
    for (HighsInt i = start; i < end; ++i) {
      const HighsInt p = adj.colEntry[i];
      if (complPairDirty_[p]) continue;
      complPairDirty_[p] = 1;
      if (complCursor_ >= 0 && p > complCursor_) {
        complInpassHeap_.push_back(p);
        std::push_heap(complInpassHeap_.begin(), complInpassHeap_.end(),
                       std::greater<HighsInt>());
      } else {
        complDirtyPairs_.push_back(p);
      }
    }
  }

  // Validate/rebuild the adjacency + dirty state against the model's current
  // pair vector.  Returns with complFullScan_ = true after any rebuild.
  void complEnsureAdjacency();

 public:
  std::vector<double> col_lower_;
  std::vector<double> col_upper_;
  // Node-local row bounds: start as the model's row bounds and are tightened by
  // row-active complementarity branching (one child forces a <= row to
  // equality).  Flushed to the LP relaxation alongside column bounds.
  std::vector<double> row_lower_;
  std::vector<double> row_upper_;

  HighsDomain(HighsMipSolver& mipsolver);

  HighsDomain(const HighsDomain& other)
      : changedcolsflags_(other.changedcolsflags_),
        changedcols_(other.changedcols_),
        changedrowsflags_(other.changedrowsflags_),
        changedrows_(other.changedrows_),
        domchgstack_(other.domchgstack_),
        domchgreason_(other.domchgreason_),
        prevboundval_(other.prevboundval_),
        domchgflags_(other.domchgflags_),
        activitymin_(other.activitymin_),
        activitymax_(other.activitymax_),
        activitymininf_(other.activitymininf_),
        activitymaxinf_(other.activitymaxinf_),
        capacityThreshold_(other.capacityThreshold_),
        propagateflags_(other.propagateflags_),
        propagateinds_(other.propagateinds_),
        objProp_(other.objProp_),
        mipsolver(other.mipsolver),
        cutpoolpropagation(other.cutpoolpropagation),
        conflictPoolPropagation(other.conflictPoolPropagation),
        infeasible_(other.infeasible_),
        infeasible_reason(other.infeasible_reason),
        infeasible_pos(other.infeasible_pos),
        colLowerPos_(other.colLowerPos_),
        colUpperPos_(other.colUpperPos_),
        rowLowerPos_(other.rowLowerPos_),
        rowUpperPos_(other.rowUpperPos_),
        branchPos_(other.branchPos_),
        complAdj_(other.complAdj_),
        complPairDirty_(other.complPairDirty_),
        complDirtyPairs_(other.complDirtyPairs_),
        complInpassHeap_(other.complInpassHeap_),
        complCursor_(other.complCursor_),
        complFullScan_(other.complFullScan_),
        complRowPairDirty_(other.complRowPairDirty_),
        complDirtyRowPairs_(other.complDirtyRowPairs_),
        complRowInpassHeap_(other.complRowInpassHeap_),
        complRowCursor_(other.complRowCursor_),
        complRowFullScan_(other.complRowFullScan_),
        complMarksLivePos_(other.complMarksLivePos_),
        col_lower_(other.col_lower_),
        col_upper_(other.col_upper_),
        row_lower_(other.row_lower_),
        row_upper_(other.row_upper_) {
    for (CutpoolPropagation& cutpoolprop : cutpoolpropagation)
      cutpoolprop.domain = this;
    for (ConflictPoolPropagation& conflictprop : conflictPoolPropagation)
      conflictprop.domain = this;
    if (objProp_.domain) objProp_.domain = this;
  }

  HighsDomain& operator=(const HighsDomain& other) {
    // a copied stack is a new one for the floor (takeStackFloor)
    stackFloor_ = 0;
    changedcolsflags_ = other.changedcolsflags_;
    changedcols_ = other.changedcols_;
    changedrowsflags_ = other.changedrowsflags_;
    changedrows_ = other.changedrows_;
    domchgstack_ = other.domchgstack_;
    domchgreason_ = other.domchgreason_;
    prevboundval_ = other.prevboundval_;
    domchgflags_ = other.domchgflags_;
    activitymin_ = other.activitymin_;
    activitymax_ = other.activitymax_;
    activitymininf_ = other.activitymininf_;
    activitymaxinf_ = other.activitymaxinf_;
    capacityThreshold_ = other.capacityThreshold_;
    propagateflags_ = other.propagateflags_;
    propagateinds_ = other.propagateinds_;
    objProp_ = other.objProp_;
    mipsolver = other.mipsolver;
    cutpoolpropagation = other.cutpoolpropagation;
    conflictPoolPropagation = other.conflictPoolPropagation;
    infeasible_ = other.infeasible_;
    infeasible_reason = other.infeasible_reason;
    colLowerPos_ = other.colLowerPos_;
    colUpperPos_ = other.colUpperPos_;
    rowLowerPos_ = other.rowLowerPos_;
    rowUpperPos_ = other.rowUpperPos_;
    branchPos_ = other.branchPos_;
    complAdj_ = other.complAdj_;
    complPairDirty_ = other.complPairDirty_;
    complDirtyPairs_ = other.complDirtyPairs_;
    complInpassHeap_ = other.complInpassHeap_;
    complCursor_ = other.complCursor_;
    complFullScan_ = other.complFullScan_;
    complRowPairDirty_ = other.complRowPairDirty_;
    complDirtyRowPairs_ = other.complDirtyRowPairs_;
    complRowInpassHeap_ = other.complRowInpassHeap_;
    complRowCursor_ = other.complRowCursor_;
    complRowFullScan_ = other.complRowFullScan_;
    stackWatchPos_ = -1;
    complMarksLivePos_ = other.complMarksLivePos_;
    anchoredRowsClear();
    col_lower_ = other.col_lower_;
    col_upper_ = other.col_upper_;
    row_lower_ = other.row_lower_;
    row_upper_ = other.row_upper_;
    for (CutpoolPropagation& cutpoolprop : cutpoolpropagation)
      cutpoolprop.domain = this;
    for (ConflictPoolPropagation& conflictprop : conflictPoolPropagation)
      conflictprop.domain = this;
    if (objProp_.domain) objProp_.domain = this;
    return *this;
  }

  void computeMinActivity(HighsInt start, HighsInt end, const HighsInt* ARindex,
                          const double* ARvalue, HighsInt& ninfmin,
                          HighsCDouble& activitymin) const;

  void computeMaxActivity(HighsInt start, HighsInt end, const HighsInt* ARindex,
                          const double* ARvalue, HighsInt& ninfmax,
                          HighsCDouble& activitymax) const;

  double adjustedUb(HighsInt col, HighsCDouble boundVal, bool& accept) const;

  double adjustedLb(HighsInt col, HighsCDouble boundVal, bool& accept) const;

  HighsInt propagateRowUpper(const HighsInt* Rindex, const double* Rvalue,
                             HighsInt Rlen, double Rupper,
                             const HighsCDouble& minactivity, HighsInt ninfmin,
                             HighsDomainChange* boundchgs,
                             double* capacity = nullptr) const;

  HighsInt propagateRowLower(const HighsInt* Rindex, const double* Rvalue,
                             HighsInt Rlen, double Rlower,
                             const HighsCDouble& maxactivity, HighsInt ninfmax,
                             HighsDomainChange* boundchgs,
                             double* capacity = nullptr) const;

  // propagateRowUpper and propagateRowLower of one row in
  // a single pass over its entries (ninfmin <= 1, ninfmax <= 1).  Writes the
  // upper side's deductions to boundchgs[0, nup) and the lower side's to
  // boundchgs[nup, nup + nlo), exactly what the two calls write; boundchgs
  // must hold 2 * Rlen entries.  capacity as for propagateRowUpper.
  void propagateRowBoth(const HighsInt* Rindex, const double* Rvalue,
                        HighsInt Rlen, double Rupper,
                        const HighsCDouble& minactivity, HighsInt ninfmin,
                        double Rlower, const HighsCDouble& maxactivity,
                        HighsInt ninfmax, HighsDomainChange* boundchgs,
                        HighsInt& nup, HighsInt& nlo, double* capacity) const;

  const std::vector<HighsInt>& getChangedCols() const { return changedcols_; }

  // Watch the current stack size: stackWatchIntact() stays true while
  // the stack never shrinks below it and is not rewritten, i.e. while the
  // domain is the watched state plus later stack entries, each of which
  // only tightens a bound.  One watch per domain (the lambda probe's).
  void watchStack() { stackWatchPos_ = domchgstack_.size(); }
  bool stackWatchIntact() const { return stackWatchPos_ >= 0; }

  // Rows whose node-local bounds changed since the last flush to the LP.
  const std::vector<HighsInt>& getChangedRows() const { return changedrows_; }

  void clearChangedRows() {
    for (HighsInt i : changedrows_) changedrowsflags_[i] = 0;
    changedrows_.clear();
  }

  // Puts every column and every row on the changed lists, so that the next
  // flush hands the whole domain over, not only its recent changes.
  void markAllChanged() {
    for (HighsInt i = 0; i != (HighsInt)changedcolsflags_.size(); ++i) {
      if (changedcolsflags_[i]) continue;
      changedcolsflags_[i] = 1;
      changedcols_.push_back(i);
    }
    const HighsInt num_row = (HighsInt)std::min(changedrowsflags_.size(),
                                                row_lower_.size());
    for (HighsInt i = 0; i != num_row; ++i) {
      if (changedrowsflags_[i]) continue;
      changedrowsflags_[i] = 1;
      changedrows_.push_back(i);
    }
  }

  // True if any row-active branching change is on the domain-change stack.
  // Callers that build conflicts/cuts from the domain must skip them: the
  // column-literal conflict machinery and dual proofs cannot represent a
  // node-local row-bound tightening, so the derived cut would be invalid.
  bool hasRowChangeOnStack() const { return stackHasRowChange(); }

  void addCutpool(HighsCutPool& cutpool);

  void addConflictPool(HighsConflictPool& conflictPool);

  // Sever this domain from every cut/conflict pool it propagates. Copying a
  // domain re-registers the copy with the SAME shared pools (see the
  // CutpoolPropagation/ConflictPoolPropagation copy constructors), so a copy
  // handed to another thread gets mutated by main-thread pool callbacks
  // (addCut/deleteCutNow/performAging iterate propagationDomains) -- a data
  // race. Call this on the copy, on the owning (main) thread, BEFORE handing
  // it over: the element destructors unregister here, and the detached domain
  // simply loses cut/conflict-row propagation (weaker bounds, never wrong
  // ones). Any stored domchg reasons referring to pool propagators must no
  // longer be reachable (probePass never backtracks past its own branching
  // marks, so the copied stack prefix is never popped).
  void detachFromPools() {
    cutpoolpropagation.clear();
    conflictPoolPropagation.clear();
  }

  void clearChangedCols() {
    for (HighsInt i : changedcols_) changedcolsflags_[i] = 0;
    changedcols_.clear();
  }

  void removeContinuousChangedCols() {
    // Mark each changed column: 1 = integral (keep), 2 = continuous (tentative remove).
    for (HighsInt i : changedcols_)
      changedcolsflags_[i] = mipsolver->isColIntegral(i) ? 1 : 2;

    // Protect complementarity pair columns: their branching bounds (fixing s_i or
    // λ_i to 0) are decisions on continuous variables that must reach the LP
    // solver.  Membership is read from the signature-checked pair adjacency
    // (O(#changedcols) instead of O(#pairs) per flush -- 1.43M pairs on
    // supportcase19); complEnsureAdjacency rebuilds it on any pair remap.
    if (!mipsolver->model_->bilevel_.pairs.empty()) {
      complEnsureAdjacency();
      const ComplPairAdjacency& adj = *complAdj_;
      for (HighsInt i : changedcols_)
        if (changedcolsflags_[i] == 2 && i < adj.num_col &&
            adj.colStart[i + 1] > adj.colStart[i])
          changedcolsflags_[i] = 1;
    }
    // Likewise protect the dual column of each row-based complementarity pair
    // (their count is tiny, so the direct loop stays).
    // The range check is defence in depth, in the same spirit as every other
    // row_pairs consumer (propagateComplementarity's `lam >= numCol` skip, the
    // probe's and the remap's index guards) -- but note it bounds by
    // changedcolsflags_.size(), NOT by numCol.  That is deliberate: this is a
    // heap-safety guard on THIS vector, and the domain's own size is the only
    // quantity that makes it safe if the two ever diverge.  It is also
    // partial by design -- changedcolsflags_[i] is still indexed unguarded
    // for i drawn from changedcols_ elsewhere in this function, where i comes
    // from the domain itself rather than from model_->bilevel_.
    // The presolve remap only ever emits
    // presolved-space columns and changedcolsflags_ is sized to numCol, so an
    // out-of-range dual column is not reachable today (instrumented over the
    // 434-instance curated set: 217 runs reach this loop, zero out-of-range
    // dual columns, zero flags/numCol size mismatches) -- but this is an
    // unguarded heap index in Release if that invariant ever slips.
    const HighsInt num_flags = (HighsInt)changedcolsflags_.size();
    for (const auto& pair : mipsolver->model_->bilevel_.row_pairs) {
      if (pair.second < 0 || pair.second >= num_flags) continue;
      if (changedcolsflags_[pair.second] == 2) changedcolsflags_[pair.second] = 1;
    }

    // Erase continuous non-protected cols and reset their flag to 0.
    changedcols_.erase(
        std::remove_if(changedcols_.begin(), changedcols_.end(),
                       [this](HighsInt i) {
                         if (changedcolsflags_[i] == 2) {
                           changedcolsflags_[i] = 0;
                           return true;
                         }
                         return false;
                       }),
        changedcols_.end());
  }

  void clearChangedCols(size_t start) {
    for (size_t i = start; i != changedcols_.size(); ++i)
      changedcolsflags_[changedcols_[i]] = 0;

    changedcols_.resize(start);
  }

  bool isChangedCol(HighsInt col) const { return changedcolsflags_[col] != 0; }

  void markPropagate(HighsInt row);

  bool isActive(const HighsDomainChange& domchg) const {
    return domchg.boundtype == HighsBoundType::kLower
               ? domchg.boundval <= col_lower_[domchg.column]
               : domchg.boundval >= col_upper_[domchg.column];
  }

  void markPropagateCut(Reason reason);

  void setupObjectivePropagation() { objProp_ = ObjectivePropagation(this); }

  void computeRowActivities();

  void markInfeasible(Reason reason = Reason::unspecified()) {
    infeasible_ = true;
    infeasible_pos = domchgstack_.size();
    infeasible_reason = reason;
  }

  bool infeasible() const { return infeasible_; }

  // Introspection of the infeasibility certificate: the Reason (its type
  // encodes the propagator, see Reason::kModelRow*/kCliqueTable/...) and
  // the domchg stack position it fired at.
  Reason infeasibleReason() const { return infeasible_reason; }
  HighsInt infeasiblePos() const { return infeasible_pos; }
  Reason domchgReason(HighsInt pos) const { return domchgreason_[pos]; }

  void changeBound(HighsDomainChange boundchg,
                   Reason reason = Reason::branching());

  void changeBound(HighsBoundType boundtype, HighsInt col, double boundval,
                   Reason reason = Reason::branching()) {
    changeBound({boundval, col, boundtype}, reason);
  }

  bool checkChangeBound(HighsBoundType boundtype, HighsInt col,
                        HighsCDouble boundval, Reason reason);

  void fixCol(HighsInt col, double val, Reason reason = Reason::unspecified()) {
    if (kAllowDeveloperAssert) {
      assert(infeasible_ == 0);
    }
    if (col_lower_[col] < val) {
      changeBound({val, col, HighsBoundType::kLower}, reason);
      if (infeasible_ == 0) propagate();
    }

    if (infeasible_ == 0 && col_upper_[col] > val)
      changeBound({val, col, HighsBoundType::kUpper}, reason);
  }

  void backtrackToGlobal();

  HighsDomainChange backtrack();

  const std::vector<HighsInt>& getBranchingPositions() const {
    return branchPos_;
  }

  const std::vector<std::pair<double, HighsInt>>& getPreviousBounds() const {
    return prevboundval_;
  }

  // whether stack entry pos or an earlier change of its side on the stack
  // is a branching (getReducedDomainChangeStack's branching positions)
  bool onBranchChain(HighsInt pos) const {
    return domchgflags_[pos] & kDomchgBranchChain;
  }
  // The smallest stack length since the previous call (0 the first time
  // and after the stack was replaced or copied): the stack below it is
  // unchanged since then.  Restarts the count at the current length.
  HighsInt takeStackFloor() {
    const HighsInt size = domchgstack_.size();
    const HighsInt floor = std::min(stackFloor_, size);
    stackFloor_ = size;
    return floor;
  }

  const std::vector<HighsDomainChange>& getDomainChangeStack() const {
    return domchgstack_;
  }

  const std::vector<Reason>& getDomainChangeReason() const {
    return domchgreason_;
  }

  double getObjectiveLowerBound() const {
    if (objProp_.isActive() && objProp_.numInfObjLower == 0)
      return double(objProp_.objectiveLower);

    return -kHighsInf;
  }

  void getCutoffConstraint(const double*& vals, const HighsInt*& inds,
                           HighsInt& len, double& rhs) {
    objProp_.getPropagationConstraint(domchgstack_.size(), vals, inds, len,
                                      rhs);
  }

  HighsInt getNumDomainChanges() const { return domchgstack_.size(); }
  // Deterministic propagation work meter over the domain's lifetime: rows
  // processed by propagate() plus matrix entries touched by the activity
  // updates of every bound change.  The probe's propagation-only sweep
  // budgets itself against it (wall clock would make its decision set
  // load-dependent; rows alone missed the per-change activity work that
  // dominates on wide models).
  int64_t getPropWork() const { return prop_work_; }
  // Propagation work in row entries: getPropWork plus the entries of every
  // model row and cut propagate() has scanned (getPropWork books a scanned
  // row as one unit whatever its length), with every complementarity pair
  // examined weighted as kScanWorkPerPair entries (a pair examination costs
  // ~7 entry scans: a fit of the probe's phase wall on 12 cells, 2026-11-15,
  // 53 vs 7.9 ns).  The lambda-probe's gates count it.
  static constexpr int64_t kScanWorkPerPair = 7;
  int64_t getScanWork() const {
    return prop_work_ + prop_row_entries_ +
           (kScanWorkPerPair - 1) * prop_pair_work_;
  }

  HighsInt getBranchDepth() const { return branchPos_.size(); }

  std::vector<HighsDomainChange> getReducedDomainChangeStack(
      std::vector<HighsInt>& branchingPositions) const {
    // sized exactly up front (the stack can be hundreds of times longer
    // than its reduction on wide models)
    const HighsInt stacksize = domchgstack_.size();
    HighsInt numkept = 0;
    for (HighsInt i = 0; i < stacksize; ++i)
      numkept += !(domchgflags_[i] & kDomchgSuperseded);
    std::vector<HighsDomainChange> reducedstack;
    reducedstack.reserve(numkept);
    branchingPositions.reserve(branchPos_.size());
    for (HighsInt i = 0; i < stacksize; ++i) {
      // keep only the tightest bound change for each variable/row: the entry
      // that is still its column (row) side's current position (rows are
      // tracked in rowLowerPos_/rowUpperPos_, columns in
      // colLowerPos_/colUpperPos_; see domchgflags_)
      const uint8_t flags = domchgflags_[i];
      if (flags & kDomchgSuperseded) continue;

      // a branching on this side anywhere down the entry's chain of earlier
      // changes makes it a branching position
      if (flags & kDomchgBranchChain)
        branchingPositions.push_back(reducedstack.size());

      reducedstack.push_back(domchgstack_[i]);
    }

    return reducedstack;
  }

  void setDomainChangeStack(const std::vector<HighsDomainChange>& domchgstack);

  void setDomainChangeStack(const std::vector<HighsDomainChange>& domchgstack,
                            const std::vector<HighsInt>& branchingPositions);

  bool propagate();

  // Complementarity propagation over the registered pairs, from the current
  // domain bounds: a side provably positive fixes the partner to zero; a
  // row-pair residual provably positive fixes the dual to zero; a dual
  // provably positive pins the row active.  Returns true if any bound
  // changed (the changes re-seed the propagation queues).  Called by
  // propagate() whenever the generic queues drain.
  bool propagateComplementarity();


  double getColLowerPos(HighsInt col, HighsInt stackpos, HighsInt& pos) const;

  double getColUpperPos(HighsInt col, HighsInt stackpos, HighsInt& pos) const;

  void conflictAnalysis(HighsConflictPool& conflictPool, HighsDomain& globaldom,
                        HighsPseudocost& pseudocost);

  void conflictAnalysis(const HighsInt* proofinds, const double* proofvals,
                        HighsInt prooflen, double proofrhs,
                        HighsConflictPool& conflictPool, HighsDomain& globaldom,
                        HighsPseudocost& pseudocost);

  void conflictAnalyzeReconvergence(const HighsDomainChange& domchg,
                                    const HighsInt* proofinds,
                                    const double* proofvals, HighsInt prooflen,
                                    double proofrhs,
                                    HighsConflictPool& conflictPool,
                                    HighsDomain& globaldom,
                                    HighsPseudocost& pseudocost);

  void tightenCoefficients(HighsInt* inds, double* vals, HighsInt len,
                           double& rhs) const;

  double getMinActivity(HighsInt row) const {
    return activitymininf_[row] == 0 ? double(activitymin_[row]) : -kHighsInf;
  }

  double getMaxActivity(HighsInt row) const {
    return activitymaxinf_[row] == 0 ? double(activitymax_[row]) : kHighsInf;
  }

  // Read-only: true when lowering col's upper bound to newub would make a
  // model row's activity bounds cross its bounds -- the test
  // updateActivityUbChange applies on the change itself, without making it.
  // Cut and conflict pool rows and the objective are not consulted.
  bool upperBoundChangeInfeasible(HighsInt col, double newub) const;

  // Probing: stop propagate() after this many rounds of its queue loop
  // (< 0, the default: run to the fixpoint).  The pending queues are kept, so
  // a later propagate() without the limit continues to the same fixpoint;
  // a probe that stops early drops them with clearPropagationQueues before
  // it backtracks, else every later call re-propagates their rows.
  void setPropagateRoundLimit(HighsInt rounds) {
    propagateRoundLimit_ = rounds;
  }
  // Drop the pending propagation queues (model rows, cut and conflict
  // pools) without propagating them.
  void clearPropagationQueues();

  double getMinCutActivity(const HighsCutPool& cutpool, HighsInt cut) const;

  bool isBinary(HighsInt col) const {
    return mipsolver->isColIntegral(col) && col_lower_[col] == 0.0 &&
           col_upper_[col] == 1.0;
  }

  bool isGlobalBinary(HighsInt col) const {
    return mipsolver->isColIntegral(col) &&
           mipsolver->model_->col_lower_[col] == 0.0 &&
           mipsolver->model_->col_upper_[col] == 1.0;
  }

  HighsVarType variableType(HighsInt col) const {
    return mipsolver->variableType(col);
  }

  bool isFixed(HighsInt col) const {
    return col_lower_[col] == col_upper_[col];
  }

  HighsDomainChange flip(const HighsDomainChange& domchg) const;

  double feastol() const;

  // A column's bound range for the capacity thresholds of propagation
  // (HighsDomain.cpp): infinite for a column with an infinite bound, else
  // the range less a margin (the tolerance for an integer column; for a
  // continuous one the larger of 30 % of the range and 1000 tolerances).
  double boundRange(double upper_bound, double lower_bound, double tolerance,
                    HighsVarType var_type) const;

  // Walk the prevboundval_ chain from pos to the first position whose
  // previous bound value is strictly past the target in the given direction
  // (+1: walk while the previous lower bound is >= target, -1: walk while the
  // previous upper bound is <= target). Returns false if the chain ends.
  bool walkBoundChain(HighsInt& pos, double target, HighsInt direction) const {
    while (pos != -1 &&
           direction * prevboundval_[pos].first >= direction * target)
      pos = prevboundval_[pos].second;
    return pos != -1;
  }

  // Forwarder so HighsConflictPool can validate a clause as stored; the pool
  // has no route to the debug solution of its own.  Compiles away entirely
  // outside HIGHS_DEBUGSOL builds.
  void debugCheckStoredConflict(const HighsDomainChange* entries, HighsInt len,
                                HighsInt numUnweakenedLeading = 0) const;

  HighsInt numModelNonzeros() const { return mipsolver->numNonzero(); }

  void clearRedundantRows() { redundantRows_.clear(); };

  const HighsHashTable<HighsInt>& getRedundantRows() const {
    return redundantRows_;
  };

  double getRedundantRowValue(HighsInt row) const;

  void setRecordRedundantRows(bool val) { recordRedundantRows_ = val; };

  bool isRedundantRow(HighsInt row) const;
};

// Helpers of the per-entry propagation loops, inline here because
// HighsDomain.cpp and the Beers propagation members of
// beers/mip/DomainMembers.cpp both run them.

// The product of a coefficient and a bound is formed in double-double
// precision, like the bound-change deltas of computeDelta. A product rounded
// to double loses up to half an ulp of its magnitude, which on huge bounds is
// far above the feasibility tolerance: a recomputed activity then disagrees
// with the incrementally updated one, and the error survives once the bound
// is tightened, so propagation can declare a feasible node infeasible.
inline HighsCDouble activityContributionMin(double coef, const double& lb,
                                            const double& ub) {
  if (coef < 0) {
    if (ub == kHighsInf) return -kHighsInf;

    return coef * static_cast<HighsCDouble>(ub);
  } else {
    if (lb == -kHighsInf) return -kHighsInf;

    return coef * static_cast<HighsCDouble>(lb);
  }
}

inline HighsCDouble activityContributionMax(double coef, const double& lb,
                                            const double& ub) {
  if (coef < 0) {
    if (lb == -kHighsInf) return kHighsInf;

    return coef * static_cast<HighsCDouble>(lb);
  } else {
    if (ub == kHighsInf) return kHighsInf;

    return coef * static_cast<HighsCDouble>(ub);
  }
}

// The range of a column for the capacity thresholds of propagation.
inline double HighsDomain::boundRange(double upper_bound,
                                      double lower_bound, double tolerance,
                                      HighsVarType var_type) const {
  // The range is infinite if one of the bounds is infinite.
  if (lower_bound <= -kHighsInf || upper_bound >= kHighsInf) return kHighsInf;
  double range = upper_bound - lower_bound;
  return range - (var_type == HighsVarType::kContinuous
                      ? std::max(0.3 * range, 1000.0 * tolerance)
                      : tolerance);
}

// Defined in HighsDomain.cpp; HighsDomain::upperBoundChangeInfeasible of
// beers/mip/DomainMembers.cpp uses it as well.
HighsCDouble computeDelta(double val, double oldbound, double newbound,
                          double inf, HighsInt& numinfs);

#endif
