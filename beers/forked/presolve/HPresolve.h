/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/presolve/HPresolve.h; modified for Beers.
/**@file presolve/HPresolve.h
 * @brief
 */
#ifndef PRESOLVE_HIGHS_PRESOLVE_H_
#define PRESOLVE_HIGHS_PRESOLVE_H_
#include <cassert>
#include <cmath>
#include <cstdint>
#include <list>
#include <map>
#include <queue>
#include <set>
#include <unordered_map>
#include <vector>

#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsLp.h"
#include "lp_data/HighsOptions.h"
#include "mip/HighsMipSolver.h"
#include "presolve/HPresolveAnalysis.h"
#include "util/HighsCDouble.h"
#include "util/HighsHash.h"
#include "util/HighsHashTree.h"
#include "util/HighsLinearSumBounds.h"
#include "util/HighsMatrixSlice.h"

namespace presolve {

// Process-cumulative counts for the complementarity tighten's scratch FBBT
// pass (HPresolve::complScratchFbbt): tighten calls, passes skipped because
// the model exceeds the work budget (kComplFbbtBudget), passes
// skipped by the dry-out latch, and the finite member upper bounds the pass
// committed as hard bounds.  Reporting only (the Compl. presolve row).
void complScratchFbbtCounts(int64_t& calls, int64_t& budget_skips,
                            int64_t& dried_skips, int64_t& member_ub_commits,
                            int64_t& member_ub_suppressed);

// Process-cumulative counts for HPresolve::complFreeDualUbPass: free-dual
// upper bounds committed, passes skipped over budget, and its wall time.
// Reporting only (the Compl. presolve row).
void complFreeDualCounts(int64_t& ub_commits, int64_t& budget_skips,
                         double& secs);

class HighsPostsolveStack;

class HPresolve {
  // pointer to model and options that where presolved
  HighsLp* model;
  const HighsOptions* options;
  HighsTimer* timer;
  HighsMipSolver* mipsolver = nullptr;
  // The postsolve stack of the running presolve (set in run()), used to map
  // a row to its ORIGINAL index when its scaling is recorded for the MIP
  // (HighsMipSolverData::notePresolveRowScale).
  const HighsPostsolveStack* runPostsolveStack = nullptr;
  double primal_feastol;

  // triplet storage
  std::vector<double> Avalue;
  std::vector<HighsInt> Arow;
  std::vector<HighsInt> Acol;

  // linked list links for column based links for each nonzero
  std::vector<HighsInt> colhead;
  std::vector<HighsInt> Anext;
  std::vector<HighsInt> Aprev;

  // splay tree links for row based iteration and nonzero lookup
  std::vector<HighsInt> rowroot;
  std::vector<HighsInt> ARleft;
  std::vector<HighsInt> ARright;

  // length of rows and columns
  std::vector<HighsInt> rowsize;
  std::vector<HighsInt> rowsizeInteger;
  std::vector<HighsInt> rowsizeImplInt;
  std::vector<HighsInt> colsize;

  // vector to store the nonzero positions of a row
  std::vector<HighsInt> rowpositions;

  // stack to reuse free slots
  std::vector<HighsInt> freeslots;

  // vectors holding implied bounds on primal and dual variables as well as
  // their origins
  std::vector<double> implColLower;
  std::vector<double> implColUpper;
  std::vector<HighsInt> colLowerSource;
  std::vector<HighsInt> colUpperSource;
  std::vector<double> rowDualLower;
  std::vector<double> rowDualUpper;
  std::vector<double> implRowDualLower;
  std::vector<double> implRowDualUpper;
  std::vector<HighsInt> rowDualLowerSource;
  std::vector<HighsInt> rowDualUpperSource;
  std::vector<std::set<HighsInt>> colImplSourceByRow;
  std::vector<std::set<HighsInt>> implRowDualSourceByCol;

  // implied bounds on values of primal and dual rows computed from the bounds
  // of primal and dual variables
  HighsLinearSumBounds impliedRowBounds;
  HighsLinearSumBounds impliedDualRowBounds;

  std::vector<HighsInt> changedRowIndices;
  std::vector<uint8_t> changedRowFlag;
  std::vector<HighsInt> changedColIndices;
  std::vector<uint8_t> changedColFlag;

  std::vector<std::pair<HighsInt, HighsInt>> substitutionOpportunities;

  std::unordered_map<HighsInt,
                     HighsHashTree<std::pair<HighsInt, HighsInt>, double>>
      liftingOpportunities;

  // set with the sizes and indices of equation rows sorted by the size and a
  // vector to access there iterator positions in the set by index for quick
  // removal
  std::set<std::pair<HighsInt, HighsInt>> equations;
  std::vector<std::set<std::pair<HighsInt, HighsInt>>::iterator> eqiters;

  // Deferred re-keying of `equations`.  Its key is (row size, row), so every
  // single nonzero removed from an equation row invalidates that row's key
  // and, eagerly, costs a red-black erase + insert.  On a KKT model where
  // presolve removes millions of nonzeros from a handful of dense equation
  // rows this dominates: square47_0_100 does 18.8M re-keys of ~2.3k rows,
  // 12% of the presolve.  Instead the row is queued here and re-keyed once,
  // in flushEquationReinserts().  Only three places ever READ the set
  // (removeDoubletonEquations, removeDependentEquations, sparsify); each is
  // wrapped in an EquationReadScope that flushes on entry and switches
  // reinsertEquation back to the eager path for its duration, so no reader
  // can ever observe a set that differs from the eagerly maintained one --
  // in particular the order in which the readers walk the set, and hence
  // which reductions fire, is unchanged.
  //
  // LOAD-BEARING: the queue defers only an erase+emplace PAIR for one row, so
  // it never changes the set's CARDINALITY.  That is what makes the two
  // unscoped `equations.empty()` tests in okFromCSC/okFromCSR safe.  Deferring
  // a pure insert or a pure erase would break them silently.
  // The key is captured at DEFERRAL time, not recomputed at flush time.  The
  // eager path writes the key at the moment of the size change, while
  // isEquation(row) still holds; recomputing it later would diverge if the
  // row stopped being an equation in between (eager would hold the new key,
  // deferred the old one) -- a differently ordered set, hence a different set
  // of reductions.  No current code path relaxes one side of an equation, but
  // capturing the key costs nothing and removes the dependency on that.
  std::vector<HighsInt> pendingEqReinsert;
  std::vector<uint8_t> eqReinsertPending;
  std::vector<HighsInt> pendingEqKey;
  bool eqDeferActive = true;

  bool shrinkProblemEnabled;
  size_t reductionLimit;

  // Cache of HighsHashHelpers::sparse_index_pow(i) for i = 0, 1, ...: the
  // index factor the row/column hashing in detectParallelRowsAndCols would
  // otherwise re-derive with a modular exponentiation for every nonzero, twice.
  // The entries depend on nothing but the index (row and column indices share
  // the same table), so this is grow-only and never invalidated -- not even by
  // shrinkProblem, which only renumbers indices downwards.
  std::vector<std::uint64_t> sparseIndexPow;

  // vectors storing singleton rows and columns
  std::vector<HighsInt> singletonRows;
  std::vector<HighsInt> singletonColumns;

  // flags to mark rows/columns as deleted
  std::vector<uint8_t> rowDeleted;
  std::vector<uint8_t> colDeleted;

  // flag marking columns that participate in a complementarity pair.  These
  // must not be substituted out or fixed by presolve, otherwise the pair would
  // be lost (or its branchable column eliminated).  Bound tightening on them is
  // still allowed.
  std::vector<uint8_t> colComplMember;
  // Primal members of BOUND-AWARE pairs (at_upper or nonzero bound_val):
  // their pair's reference bound is a snapshot in the column's original
  // units, so pure column scalings -- which origColZeroSetChanged ignores
  // by design -- must not touch them (see okSetInput and scaleMIP).
  std::vector<uint8_t> colBoundPairPrimal;
  // The pairs each column is a member of, for emptyCol: the positions in
  // model->bilevel_.pairs whose first or second is the column, ascending
  // (compressed: the column's entries are [colPairStart[col],
  // colPairStart[col + 1])), and the number of row pairs whose dual is the
  // column.  Built on first use; okSetInput, shrinkProblem and
  // dropResolvedComplementarityPairs drop it, since they renumber, reorder
  // or shorten the pair lists.
  std::vector<HighsInt> colPairStart;
  std::vector<HighsInt> colPairIndex;
  std::vector<HighsInt> colRowPairCount;
  bool colPairIndexValid = false;
  void buildColPairIndex();

  // flag marking rows that are the primal side of a row-based complementarity
  // pair (row_i, lambda_i).  These rows are branched on (forced active), so
  // presolve must not remove them or use them to substitute a variable;
  // bound tightening on them is still allowed.
  std::vector<uint8_t> rowComplMember;
  // Fix values of complementarity-member columns that presolve removed
  // (recorded by removeFixedCol).  A member column can only leave the problem
  // at a fixed value (it is protected from substitution), and this value
  // decides whether its pair is resolved (fixed at zero) or forces the
  // partner to zero (fixed strictly positive).  Cleared on shrinkProblem,
  // where all remaining entries refer to pairs that were dropped anyway.
  std::unordered_map<HighsInt, double> complColFixValue;
  // Dual upper bounds committed with the outward margin: column -> the
  // margined bound and the unmargined scratch bound it came from (never
  // below the column's lower bound at the commit).  Every path that fixes a
  // column or removes it as fixed takes its value through complFixValue.
  std::unordered_map<HighsInt, std::pair<double, double>> complMarginedUb_;
  void recordMarginedUb(HighsInt col, double margined, double scratch);
  double complFixValue(HighsInt col, double value) const;
  // Set in removeRow when a complementarity row is deleted in a state that
  // already satisfies its pair: dual pinned at zero, or residual identically
  // zero (equality).  dropResolvedComplementarityPairs consults this instead
  // of re-deriving the reason later, which does not work -- by release time a
  // batch of reductions has run and the row's bounds no longer describe its
  // state at deletion.
  std::vector<uint8_t> complRowDeletedResolved;

  // For a complementarity row, its dual column (-1 otherwise).  A complementarity
  // row may be removed as redundant only once this dual is fixed to zero.
  std::vector<HighsInt> rowComplDual;

  // Template-aware DuplicateColumn merge veto (aggregate_root SD templates,
  // column-list mode).  remapSdTemplate can rescue a merged pair only when
  // it appears PROPORTIONALLY (by the merge scale) in every template form
  // and, for multiplier columns, when the two links' expr forms close the
  // link-merge algebra; and the pairwise rewrite cannot rescue CHAINED
  // merges (the merged slot re-merging leaves the captured z expression
  // poisoned).  Those exact merges are vetoed here -- skipping a reduction
  // is always sound, and everything else about the merge is untouched.
  // State is built lazily on the first candidate; no template => zero cost.
  bool sdTplVetoBuilt = false;
  bool sdTplVetoActive = false;
  // original col -> aggregated per-form coefficients (form ids enumerate
  // base and every link's expr/expr2 in order)
  std::unordered_map<HighsInt, std::map<HighsInt, double>> sdTplCoef;
  // original multiplier col -> row-link ordinal in the ORIGINAL link list
  std::unordered_map<HighsInt, HighsInt> sdTplUcolLink;
  // original cols that survived an allowed template-support merge; a second
  // merge on them would form an unrescuable chain
  std::set<HighsInt> sdTplMergedSurvivor;
  // original template-support cols that a transformColumn (scale/shift)
  // touched: a LATER merge on them composes the transform under the pair
  // rewrite's original-space substitution, which no pairwise identity
  // rescues (review finding C1) -- veto, mirroring the map builder's
  // pre-merge-transform guard.
  std::set<HighsInt> sdTplTransformedCol;
  // Build the veto index once (idempotent); shared by the merge veto and
  // the transformColumn tracking above.
  void ensureSdTplVetoIndex();
  // true iff the candidate pair must not merge (call only from the
  // kMergeParallelCols application site)
  bool sdTemplateVetoesMerge(
      const presolve::HighsPostsolveStack& postsolve_stack, HighsInt col,
      HighsInt duplicateCol, double colScale);

  // flags to skip repeated single-equation handling (dual fixing) on unchanged
  // rows
  std::vector<uint8_t> singleEquationChecked;

  std::vector<uint16_t> numProbes;

  int64_t probingContingent;
  HighsInt probingNumDelCol;

  // progress made by the last complementarityBoundTighten call (bound
  // commits + released pairs); keeps fastPresolveLoop iterating so the
  // generic reductions and the complementarity reductions feed each other
  // even when the per-round deletion percentage is small
  HighsInt complTightenProgress = 0;

  // Dry-out latch for the scratch FBBT pass of complementarityBoundTighten
  // (spec component C2): set once a scratch-equipped call fires no rule that
  // needed a scratch certificate, so the remaining tighten calls of this
  // presolve run skip the (potentially expensive, e.g. dense xu KKT) pass.
  // The certificates it would produce are monotone in the committed bounds,
  // so a pass that contributed nothing rarely pays on a re-run; a fresh
  // HPresolve run (e.g. after a MIP restart) starts re-armed.
  bool complFbbtDried = false;
  HighsInt numProbed;

  // counters for number of deleted rows and columns
  HighsInt numDeletedRows;
  HighsInt numDeletedCols;

  // store old problem sizes to compute percentage reductions in
  // presolve loop
  HighsInt oldNumCol;
  HighsInt oldNumRow;
  bool probingEarlyAbort;

  enum class Result {
    kOk,
    kPrimalInfeasible,
    kDualInfeasible,
    kStopped,
  };

  struct StatusResult {
   private:
    bool my_flag;
    Result my_result;

   public:
    // clang-format off
    StatusResult(bool flag) : my_flag(flag), my_result(Result::kOk) {};
    // clang-format on
    StatusResult(Result result) : my_result(result) {
      my_flag = (result == Result::kOk);
    };
    explicit operator bool() const { return my_flag; };
    explicit operator Result() const { return my_result; };
  };

  HighsPresolveStatus presolve_status_;
  HPresolveAnalysis analysis_;

  // private functions for different shared functionality and matrix
  // modification

  void link(HighsInt pos);

  void unlink(HighsInt pos);

  void markChangedRow(HighsInt row);

  void markChangedCol(HighsInt col);

  double getMaxAbsColVal(HighsInt col) const;

  double getMaxAbsRowVal(HighsInt row) const;

  bool checkUpdateColImpliedBounds(HighsInt row, double* rowLower = nullptr,
                                   double* rowUpper = nullptr) const;

  Result updateColImpliedBounds(HighsInt row, HighsInt col, double val);

  Result updateColImpliedBounds(HighsInt row);

  bool checkUpdateRowDualImpliedBounds(HighsInt col,
                                       double* dualRowLower = nullptr,
                                       double* dualRowUpper = nullptr) const;

  void updateRowDualImpliedBounds(HighsInt row, HighsInt col, double val);

  void updateRowDualImpliedBounds(HighsInt col);

  void resetColImpliedBounds(HighsInt col, HighsInt row = -1);

  void resetRowDualImpliedBounds(HighsInt row, HighsInt col = -1);

  void resetColImpliedBoundsDerivedFromRow(HighsInt row);

  void resetRowDualImpliedBoundsDerivedFromCol(HighsInt col);

  void resetRowDualImpliedBoundsIfDualSideLost(HighsInt col, bool isLowerBound);

  bool rowCoefficientsIntegral(HighsInt row, double scale) const;

  bool isImpliedFree(HighsInt col) const;

  bool isDualImpliedFree(HighsInt row) const;

  void dualImpliedFreeGetRhsAndRowType(HighsInt row, double& rhs,
                                       HighsPostsolveStack::RowType& rowType,
                                       bool relaxRowDualBounds = false);

  bool isEquation(HighsInt row) const;

  bool isRanged(HighsInt row) const;

  bool isRedundant(HighsInt row) const;

  bool yieldsImpliedLowerBound(HighsInt row, double val) const;

  bool yieldsImpliedUpperBound(HighsInt row, double val) const;

  bool isImpliedEquationAtLower(HighsInt row) const;

  bool isImpliedEquationAtUpper(HighsInt row) const;

  void resetRowDualImpliedBoundsDerivedFromRowCols(HighsInt row);

  StatusResult isImpliedIntegral(HighsInt col);

  StatusResult isImpliedInteger(HighsInt col) const;

  StatusResult convertImpliedInteger(HighsInt col, HighsInt row = -1,
                                     bool skipInputChecks = false);

  bool isLowerImplied(HighsInt col) const;

  bool isLowerStrictlyImplied(HighsInt col, double* tolerance = nullptr) const;

  bool isUpperImplied(HighsInt col) const;

  bool isUpperStrictlyImplied(HighsInt col, double* tolerance = nullptr) const;

  bool isStrictlyImpliedForDual(HighsInt col, bool isLowerBound) const;

  // Bound-redundancy answers for DUAL consumers (modifyImpliedRowDualBound):
  // identical to isLower/isUpperImplied except that a complementarity member
  // is never redundant on the strength of an implied bound.  Do not collapse
  // these back into the plain predicates -- see the comment in HPresolve.cpp.
  bool isLowerImpliedForDual(HighsInt col) const;

  bool isUpperImpliedForDual(HighsInt col) const;

  HighsInt countFillin(HighsInt row);

  void reinsertEquation(HighsInt row);

  // Apply every queued re-key (see pendingEqReinsert).
  void flushEquationReinserts();

  // RAII guard for the three functions that iterate `equations`: flushes the
  // queue and forces eager re-keying while the reader is running.
  struct EquationReadScope {
    HPresolve& hp;
    bool prev;
    explicit EquationReadScope(HPresolve& hp) : hp(hp), prev(hp.eqDeferActive) {
      hp.flushEquationReinserts();
      hp.eqDeferActive = false;
    }
    ~EquationReadScope() { hp.eqDeferActive = prev; }
  };

  void clearLiftingOpportunities(HighsInt row) {
    auto search = liftingOpportunities.find(row);
    if (search != liftingOpportunities.end()) search->second.clear();
  };

#ifndef NDEBUG
  void debugPrintRow(HighsPostsolveStack& postsolve_stack, HighsInt row);
#endif

  HighsInt findNonzero(HighsInt row, HighsInt col);

  bool okFromCSC(const std::vector<double>& Aval,
                 const std::vector<HighsInt>& Aindex,
                 const std::vector<HighsInt>& Astart);

  bool okFromCSR(const std::vector<double>& ARval,
                 const std::vector<HighsInt>& ARindex,
                 const std::vector<HighsInt>& ARstart);

  void toCSC(std::vector<double>& Aval, std::vector<HighsInt>& Aindex,
             std::vector<HighsInt>& Astart);

  void getRowPositions(HighsInt row,
                       std::vector<HighsInt>& myrowpositions) const;

  void storeRow(HighsInt row);

  HighsTripletPositionSlice getStoredRow() const;

  HighsTripletListSlice getColumnVector(HighsInt col) const;

  HighsTripletTreeSlicePreOrder getRowVector(HighsInt row) const;

  HighsTripletTreeSliceInOrder getSortedRowVector(HighsInt row) const;

  void markRowDeleted(HighsInt row);

  void markColDeleted(HighsInt col);

  Result fixColToLower(HighsPostsolveStack& postsolve_stack, HighsInt col);

  Result fixColToUpper(HighsPostsolveStack& postsolve_stack, HighsInt col);

  void fixColToZero(HighsPostsolveStack& postsolve_stack, HighsInt col);

  Result transformColumn(HighsPostsolveStack& postsolve_stack, HighsInt col,
                         double scale, double constant);

  void scaleRow(HighsInt row, double scale, bool integral = false);

  void scaleStoredRow(HighsInt row, double scale, bool integral = false);

  void substitute(HighsInt row, HighsInt col, double rhs);

  Result changeColUpper(HighsInt col, double newUpper);

  Result changeColLower(HighsInt col, double newLower);

  Result changeColBounds(HighsInt col, double newLower, double newUpper);

  Result checkColBounds(HighsInt col, bool* isFixed = nullptr);

  void changeRowDualUpper(HighsInt row, double newUpper);

  void changeRowDualLower(HighsInt row, double newLower);

  void changeImplColUpper(HighsInt col, double newUpper, HighsInt originRow);

  void changeImplColLower(HighsInt col, double newLower, HighsInt originRow);

  void changeImplRowDualUpper(HighsInt row, double newUpper,
                              HighsInt originCol);

  void changeImplRowDualLower(HighsInt row, double newLower,
                              HighsInt originCol);

  Result scaleMIP(HighsPostsolveStack& postsolve_stack);

  Result applyConflictGraphSubstitutions(HighsPostsolveStack& postsolve_stack,
                                         HighsInt& numDelCol);

  Result fastPresolveLoop(HighsPostsolveStack& postsolve_stack);

  // Complementarity bound tightening: for each pair (s, λ), if lb(s) > 0
  // can be proved from row activity bounds, fix ub(λ) = 0.  Written via
  // changeColUpper so affected rows are automatically queued for the next
  // presolveChangedRows pass.
  // The option bilevel_presolve_compl_tightening=off skips the tightening
  // (the C2 scratch pass, the C3 member upper bounds and the pair-rule
  // fixpoint) and runs only the tail below.
  Result complementarityBoundTighten(HighsPostsolveStack& postsolve_stack);
  // Its tail: the C5 redundancy release, then the release of the resolved
  // pairs (bookkeeping, always run; see releaseResolvedComplementarityPairs).
  Result complementarityReleaseTail(HighsPostsolveStack& postsolve_stack);

  // Up-front complementarity infeasibility prescan (bilevel_presolve_compl_prescan,
  // default ON).  Read-only: it commits nothing and returns either kOk or
  // kPrimalInfeasible, so the reduction order of a feasible run is
  // bit-identical to a run without it.  See the definition for the proof.
  Result complInfeasiblePrescan();

  // Scratch (never committed) bound state of complementarityBoundTighten's
  // C2 scratch fixpoint FBBT pass: filled by complScratchFbbt, read only by
  // the certificate tests of the same tighten call.  `valid` stays false
  // when the pass did not run (K == 0, dry-out latch set, or over budget).
  struct ComplScratchBounds {
    bool valid = false;
    // scratch column bounds over ALL non-deleted columns, members included
    std::vector<double> lb, ub;
    // Finite-part activity sums per row and the number of infinite
    // contributors per side (standard n_inf trick, so a column whose own
    // contribution is the only infinite one still gets a finite residual
    // and a single infinite bound does not poison the whole row).
    std::vector<double> actLo, actHi;
    std::vector<HighsInt> nInfLo, nInfHi;
  };

  // The C2 scratch fixpoint FBBT pass of complementarityBoundTighten (see
  // the soundness contract at the definition).
  void complScratchFbbt(ComplScratchBounds& scratch);
  // Its interval rounds over `rows` (nullptr = all rows); shared with
  // complFreeDualUbPass.
  void complScratchFbbtRounds(ComplScratchBounds& scratch, HighsInt rounds,
                              const std::vector<HighsInt>* rows);

  // Early free-dual upper-bound pass, before initialRowAndColPresolve (see
  // the definition): commits finite scratch ubs on the follower's free
  // duals so complInfeasiblePrescan can read them.
  Result complFreeDualUbPass(HighsPostsolveStack& postsolve_stack);
  // ORIGINAL-space mask of BilevelAnnotations::follower_free_duals,
  // built in okSetInput(mipsolver) from orig_model_; empty = pass off.
  std::vector<uint8_t> complFreeDualOrig_;

  // Reused per-call scratch of complementarityBoundTighten (rebuilt/cleared
  // at every call -- identical semantics to the former function-local
  // instances, promoted to members to avoid the per-call allocations).
  ComplScratchBounds complScratch_;
  std::unordered_map<HighsInt, double> complRowScaleCache_;

  // --- C5 (complRedundancyRelease) dirty-set memo -------------------------
  // The redundancy certificate of a pair reads ONLY: lambda's own column
  // state and pair role ("level 1"), plus, for each row lambda appears in,
  // that row's bounds/size/member flag and the state of the other columns in
  // it ("level 2").  Nothing else can change a DECLINE into a release.  The
  // memo below records a decline together with a hash of its level-1 inputs
  // and the pass it was taken at; on the next pass the certificate is
  // re-derived only when that hash moved or one of lambda's rows was touched
  // since.  Only DECLINES are memoized, so a (2^-64) hash collision can at
  // worst cost a release, never invent one.
  //
  // Level-2 dirt is carried by complC5RowTouch_ (stamped from markChangedRow
  // and the raw matrix edits) plus a deferred column channel: a column whose
  // own state changed marks every row it appears in at the next pass start
  // (a colsize/cost/integrality change is not otherwise announced to the
  // rows that read it).  Declines that reached the HELPER arm read rows
  // outside this neighbourhood and are deliberately not memoized.
  std::vector<uint64_t> complC5Hash_;
  std::vector<int64_t> complC5Pass_;
  std::vector<int64_t> complC5RowTouch_;
  std::vector<uint8_t> complC5ColDirty_;
  std::vector<HighsInt> complC5DirtyCols_;
  int64_t complC5PassCounter_ = 0;
  // dense per-column pair-role counts (replace the per-call hash containers)
  std::vector<HighsInt> complC5SecondCount_;
  std::vector<uint8_t> complC5IsFirst_;

  void complC5TouchRow(HighsInt row) {
    if (static_cast<size_t>(row) < complC5RowTouch_.size())
      complC5RowTouch_[row] = complC5PassCounter_;
  }
  void complC5TouchCol(HighsInt col) {
    if (static_cast<size_t>(col) < complC5ColDirty_.size() &&
        !complC5ColDirty_[col]) {
      complC5ColDirty_[col] = 1;
      complC5DirtyCols_.push_back(col);
    }
  }
  // Drop every memo: index remaps (shrinkProblem) and membership rebuilds
  // invalidate the per-index state wholesale.  The arrays are re-sized and
  // re-seeded by the next complRedundancyRelease pass.
  void complC5InvalidateMemo() {
    complC5Hash_.clear();
    complC5Pass_.clear();
    complC5RowTouch_.clear();
    complC5ColDirty_.clear();
    complC5DirtyCols_.clear();
  }

  // Pin `row` active at a complementarity pair's reference side (bound_val on
  // the at_upper side), making it an equality: drop the inequality's dual
  // sign claim (freeing both sides is always sound; the claim would be
  // invalid when the pin comes from the complementarity certificate) and
  // enter the newly created equation into the equation set (reinsertEquation
  // only handles rows that are already in it).
  void pinRowActive(HighsInt row, double bound_val, bool at_upper);

  // Scale-aware certificate margin of a row for the complementarity
  // certificates, eps * max(1, 10 * live row scale); rowScaleCache is the
  // caller-owned per-tighten-call cache (see the definition for why per-call
  // caching is safe).
  double complCertMargin(
      HighsInt row, std::unordered_map<HighsInt, double>& rowScaleCache) const;

  // Fresh implied bounds of a column from the rows it appears in, for the
  // complementarity certificates (see the soundness contract at the
  // definition): lb/ub are additionally seeded from the scratch bounds when
  // the scratch pass ran; lbHard/ubHard carry the scratch-free (pre-C2)
  // certificate alongside.
  void complFreshImpliedBounds(HighsInt col, const ComplScratchBounds& scratch,
                               std::unordered_map<HighsInt, double>& rowScaleCache,
                               double& lb, double& ub, double& lbHard,
                               double& ubHard);

  // bilevel_presolve_compl_redundancy (default on): "vacuous-dual"
  // pair-redundancy release.  A pair (s, lambda) -- column- or row-based --
  // is released by fixing lambda := 0 when a per-column mapping certificate
  // shows that EVERY feasible point of the current pair-constrained model
  // can be replaced by one with identical (x, y) (hence identical
  // objective), lambda = 0, and all pairs still satisfied.  See the
  // definition for the full certificate and docs/ll_presolve_spec.md for the
  // soundness spec.  Called at the end of complementarityBoundTighten's
  // fixpoint; fixes are committed through the standard changeColUpper path
  // so the release sweep drops the pairs.  numFixed is incremented per
  // released lambda.
  Result complRedundancyRelease(HighsPostsolveStack& postsolve_stack,
                                size_t& numFixed);

  // Release complementarity pairs that presolve has resolved: force the
  // partner of a side that is bounded away from zero, then drop every pair
  // with a side pinned at zero (releasing the surviving side to the generic
  // reductions).  Runs at the end of complementarityBoundTighten.
  Result releaseResolvedComplementarityPairs();

  // The flags-only part of the release: erase resolved pairs from the model's
  // pair vectors and clear colComplMember/rowComplMember/rowComplDual for the
  // members that no longer participate in any live pair.  No bound changes.
  // Safe to call from shrinkProblem.
  void dropResolvedComplementarityPairs();

  // True if this side of a complementarity pair is pinned at zero (fixed by
  // bounds, or removed at fix value zero), i.e. the pair is resolved.
  // Valid for the DUAL side of any pair; for the PRIMAL (s) side use the
  // pair-aware twins below, which measure against the pair's reference
  // bound instead of zero.
  bool complSideFixedAtZero(HighsInt col) const;

  // True if this side of a complementarity pair is bounded away from zero by
  // a committed hard bound (or was removed at a strictly positive fix value),
  // i.e. the partner side must be zero.  Implied/soft bounds do not count.
  // Dual-side only, as above.
  bool complSidePositive(HighsInt col) const;

  // Residual-based twins for the PRIMAL side of a (possibly bound-aware)
  // pair: the residual is `first`'s distance from the pair's reference
  // bound (see HighsLp::ComplementarityPair), and these test that
  // residual where the col-based twins test the value.  For a historic
  // lower-side pair with bound_val == 0 they reduce to the twins exactly.
  bool complPrimalSideResolved(
      const HighsLp::ComplementarityPair& pair) const;
  bool complPrimalSidePositive(
      const HighsLp::ComplementarityPair& pair) const;

  // Probing on complementarity pairs: tentatively impose each side of a
  // pair's disjunction (dual = 0 / slack = 0 or row active), propagate with a
  // temporary bound overlay, and commit what holds regardless: a side whose
  // assumption is infeasible forces the other side; bounds tightened under
  // BOTH assumptions are valid for the complementarity-feasible set and are
  // committed (this can derive finite bounds on otherwise unbounded duals).
  // numCommits reports how many bounds/fixings were committed.
  Result complementarityProbing(HighsInt& numCommits);

  // True if column is a member of a complementarity pair and so must be kept
  // (not substituted out or fixed) by presolve.
  bool isComplMember(HighsInt col) const {
    return !colComplMember.empty() && colComplMember[col];
  }

  // True if row is the primal side of a row-based complementarity pair and so
  // must be kept (not removed or used as a substitution row) by presolve.
  bool isComplRow(HighsInt row) const {
    return !rowComplMember.empty() && rowComplMember[row];
  }

  // dualFixing may fix `col` by locks even under complementarity
  // (bilevel_presolve_compl_dual_fixing): no pair member, in no pair row.
  bool complDualFixExempt(HighsInt col) const;

  // True when DELETING `row` would relax the model: it is the primal side of
  // a row pair whose dual is not already pinned at zero.  Every row-deleting
  // path must refuse in that case -- the row carries the slack the
  // complementarity condition is stated over, so removing it drops the pair
  // in remapComplementarityPairs and the solver may then report a relaxed
  // optimum as "Optimal".
  //
  // Named because the plain `isComplRow(row)` skip is NOT the same test and
  // is not interchangeable with it: this one still permits deletion once the
  // dual is fixed at 0, which is what keeps ordinary redundant-row removal
  // working on solved pairs.  Getting that distinction wrong is not
  // hypothetical -- backlog 1.3 was a row-deleting path that had NEITHER
  // test, was wrongly refuted on a single-mode measurement, and turned out to
  // remove 31 model relaxations under -r mip-lp once guarded.  Use this
  // predicate at any new site that removes a row, so "which deleting paths
  // are guarded?" is one grep rather than an audit.
  bool complDeletionRelaxesModel(HighsInt row) const {
    return isComplRow(row) &&
           !(rowComplDual[row] >= 0 &&
             model->col_upper_[rowComplDual[row]] <= primal_feastol);
  }

  // True if the model carries complementarity pairs.  In that case the LP
  // relaxation omits complementarity (enforced later by branching), so the
  // LP optimum is not the problem being solved and *dual* presolve reductions
  // (dual fixing, dominated/forcing columns, dual-implied bound tightening)
  // are unsound: they may fix variables off the value the true optimum needs.
  // Only primal reductions (bound tightening, redundant rows) remain valid.
  bool hasComplementarity() const {
    return model != nullptr && (!model->bilevel_.pairs.empty() ||
                                !model->bilevel_.row_pairs.empty());
  }

  // Capacity-cut guard (issue #182): true on the main MIP of a model whose
  // capacity-cut links are published; there is no switch.
  // The lazy capacity cuts are valid only at one representative optimal
  // follower dual, so a reduction that keeps only SOME optimal points by an
  // objective or dual argument could keep none at which the cuts hold.  The
  // guard switches off the reductions of HPresolve whose composition with
  // the cuts is not shown safe (the dual reductions that dualReductionsBanned()
  // gates, the dominance cases of the parallel columns, the dual detection
  // of implied integers, and the objective-based fixing of any column but
  // an untransformed primal one).  The reductions valid for every feasible
  // point and the lock-based fixing of untransformed primal columns stay.
  // Lifting for probing (mip_lifting_for_probing >= 0, off by default) is
  // neither switched off nor covered.  Proof, under the assumptions stated
  // there: docs/sd_capacity_bound.md, "The capacity cut composed with HiGHS
  // reductions".
  bool capacityGuard() const;

  // The blanket ban of dual (existence-based) reductions: under
  // complementarity (see hasComplementarity()) and under the capacity guard.
  bool dualReductionsBanned() const {
    return hasComplementarity() || capacityGuard();
  }

  // Under the capacity guard: the objective-based fixing (lock-based dual
  // fixing, empty column) of `col`, a column of the current model, is
  // refused unless it is an untransformed primal column.
  bool capacityGuardKeepsCol(const HighsPostsolveStack& postsolve_stack,
                             HighsInt col) const;

  Result presolve(HighsPostsolveStack& postsolve_stack);

  Result removeSlacks(HighsPostsolveStack& postsolve_stack);

  // Stops at the time limit, and in a sub-MIP that the asynchronous tree
  // runs inline once the tree's stop flag is set (treeStopped).
  Result checkTimeLimit();

  // The presolve of a MIP that watches the tree's stop flag
  // (HighsMipSolver::tree_stop, a guessed-cutoff sub-MIP call) and the flag
  // is set.
  bool treeStopped() const;

  // The time-limit check of a loop whose iterations can be long without a
  // reduction, for which checkLimits (once per 1024 reductions) reads the
  // clock too rarely (issue #131).  Reads it when iteration & (interval - 1)
  // is 0 (interval a power of two); at the limit, logs the loop at dev level
  // and returns kStopped.  Call it only where a stop leaves no reduction
  // half applied.
  Result checkLoopTimeLimit(size_t iteration, size_t interval,
                            const char* loop);

  // The column loops that call colPresolve check once per this many columns:
  // a singleton column in a long row can cost a scan of that row.
  static constexpr size_t kColLoopTimeCheckInterval = 64;
  // enumerateSolutions checks once per this many branch or backtrack steps
  // of a row's enumeration: a leaf propagates the domain.
  static constexpr size_t kEnumerationTimeCheckInterval = 16;
  // removeDependentEquations stops its factorization once it has visited
  // this many matrix entries, which bounds the search to a few seconds.
  static constexpr double kDependentEquationsWorkLimit = 3.2e9;

  Result checkLimits(HighsPostsolveStack& postsolve_stack);

  void storeCurrentProblemSize();

  double problemSizeReduction() const;

  void computeColBounds(HighsInt col, HighsInt boundCol = -1,
                        double boundColValue = -kHighsInf,
                        HighsInt boundColCoeffPattern = 0,
                        double* lowerBound = nullptr,
                        double* upperBound = nullptr,
                        double* worstCaseLowerBound = nullptr,
                        double* worstCaseUpperBound = nullptr);

  template <typename storageFormat>
  HighsCDouble computeDynamism(const HighsMatrixSlice<storageFormat>& vector);

  bool silentLog() const;

  // Deterministic work counter: matrix entries inserted into or removed
  // from the row and column structures (link / unlink), the loading
  // included.  Only ever added to; no reduction reads it.  A finite
  // matrix_edit_limit_ stops the run (Result::kStopped, as the reduction
  // limit does) at the next limit check past it.
  double matrix_edits_ = 0.0;
  double matrix_edit_limit_ = kHighsInf;
  // Set when checkTimeLimit stopped the run (time limit or tree stop).
  bool time_limit_stopped_ = false;
  // Set while finaliseProbing applies what the enumeration found before a
  // time-limit stop (issue #153).  checkLimits then does not read the clock,
  // which is past the limit, so every fixing and substitution of the
  // finished rows reaches the model; the reduction and work limits still
  // apply.
  bool finishing_after_time_stop_ = false;

 public:
  double matrixEdits() const { return matrix_edits_; }
  void setMatrixEditLimit(double limit) { matrix_edit_limit_ = limit; }

  // for LP presolve
  bool okSetInput(HighsLp& model_, const HighsOptions& options_,
                  const HighsInt presolve_reduction_limit,
                  HighsTimer* timer = nullptr);

  // for MIP presolve
  bool okSetInput(HighsMipSolver& mipsolver,
                  const HighsInt presolve_reduction_limit);

  HighsInt numNonzeros() const { return int(Avalue.size() - freeslots.size()); }

  Result shrinkProblem(HighsPostsolveStack& postsolve_stack);

  void addToMatrix(const HighsInt row, const HighsInt col, const double val);

  Result prepareProbing(HighsPostsolveStack& postsolve_stack, bool& firstCall);

  Result finaliseProbing(HighsPostsolveStack& postsolve_stack, bool firstCall,
                         HighsInt& numVarsFixed, HighsInt& numBndsTightened,
                         HighsInt& numVarsSubstituted,
                         HighsInt& liftedNonZeros);

  std::pair<int64_t, HighsInt> computeProbingScore(HighsInt col) const;

  Result runProbing(HighsPostsolveStack& postsolve_stack);

  Result liftingForProbing(HighsPostsolveStack& postsolve_stack);

  Result dominatedColumns(HighsPostsolveStack& postsolve_stack);

  Result doubletonEq(HighsPostsolveStack& postsolve_stack, HighsInt row,
                     HighsPostsolveStack::RowType rowType);

  Result singletonRow(HighsPostsolveStack& postsolve_stack, HighsInt row);

  Result emptyCol(HighsPostsolveStack& postsolve_stack, HighsInt col);

  Result singletonCol(HighsPostsolveStack& postsolve_stack, HighsInt col);

  void substituteFreeCol(HighsPostsolveStack& postsolve_stack, HighsInt row,
                         HighsInt col, bool relaxRowDualBounds = false);

  Result rowPresolve(HighsPostsolveStack& postsolve_stack, HighsInt row);

  Result colPresolve(HighsPostsolveStack& postsolve_stack, HighsInt col);

  Result detectDominatedCol(HighsPostsolveStack& postsolve_stack, HighsInt col,
                            bool handleSingletonRows = true);

  void computeLocks(
      HighsInt col, bool considerObjective,
      std::function<bool(HighsInt, bool, bool)> lockCallback) const;

  Result dualFixing(HighsPostsolveStack& postsolve_stack, HighsInt col);

  Result singletonColStuffing(HighsPostsolveStack& postsolve_stack,
                              HighsInt col);

  Result enumerateSolutions(HighsPostsolveStack& postsolve_stack);

  double computeImpliedLowerBound(HighsInt col, HighsInt boundCol = -1,
                                  double boundColValue = kHighsInf,
                                  HighsInt boundColCoeffPattern = 0);

  double computeImpliedUpperBound(HighsInt col, HighsInt boundCol = -1,
                                  double boundColValue = kHighsInf,
                                  HighsInt boundColCoeffPattern = 0);

  double computeWorstCaseLowerBound(HighsInt col, HighsInt boundCol = -1,
                                    double boundColValue = kHighsInf,
                                    HighsInt boundColCoeffPattern = 0);

  double computeWorstCaseUpperBound(HighsInt col, HighsInt boundCol = -1,
                                    double boundColValue = kHighsInf,
                                    HighsInt boundColCoeffPattern = 0);

  Result checkOriginalModelBounds();

  Result initialRowAndColPresolve(HighsPostsolveStack& postsolve_stack);

  HighsModelStatus run(HighsPostsolveStack& postsolve_stack);

  void substitute(HighsInt substcol, HighsInt staycol, double offset,
                  double scale);

  void removeFixedCol(HighsInt col);

  void removeFixedCol(HighsInt col, double fixval);

  void removeRow(HighsInt row);

  Result removeDependentEquations(HighsPostsolveStack& postsolve_stack);

  Result removeDependentFreeCols(HighsPostsolveStack& postsolve_stack);

  Result aggregator(HighsPostsolveStack& postsolve_stack);

  Result removeRowSingletons(HighsPostsolveStack& postsolve_stack);

  Result presolveColSingletons(HighsPostsolveStack& postsolve_stack);

  Result presolveChangedRows(HighsPostsolveStack& postsolve_stack);

  Result presolveChangedCols(HighsPostsolveStack& postsolve_stack);

  Result removeDoubletonEquations(HighsPostsolveStack& postsolve_stack);

  Result strengthenInequalities(HighsPostsolveStack& postsolve_stack,
                                HighsInt& num_strenghtened);

  Result detectImpliedIntegers();

  Result detectParallelRowsAndCols(HighsPostsolveStack& postsolve_stack);

  template <typename RowStorageFormat>
  Result equalityRowAddition(HighsPostsolveStack& postsolve_stack,
                             HighsInt stayrow, HighsInt removerow, double scale,
                             const HighsMatrixSlice<RowStorageFormat>& vector);

  void extractVarBounds(HighsInt row);

  Result sparsify(HighsPostsolveStack& postsolve_stack);

  void setRelaxedImpliedBounds();

  const HighsPresolveLog& getPresolveLog() const {
    return analysis_.presolve_log_;
  }

  HighsPresolveStatus getPresolveStatus() const { return presolve_status_; }

  bool zeroRowActivityFeasible() const;

  HighsInt debugGetCheckCol() const;
  HighsInt debugGetCheckRow() const;

  Result presolveRuleTest(HighsPostsolveStack& postsolve_stack);
  Result presolveRuleTestColStuffing(HighsPostsolveStack& postsolve_stack);
};

}  // namespace presolve
#endif
