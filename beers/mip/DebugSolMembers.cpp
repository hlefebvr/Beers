/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsDebugSol written for Beers: the row activities of the
// debug solution and the check of a stored conflict against it.  The
// forked beers/forked/mip/HighsDebugSol.cpp keeps the upstream members.
#include "mip/HighsDebugSol.h"

#ifdef HIGHS_DEBUGSOL

#include <algorithm>
#include <cstdlib>

#include "lp_data/HighsLpUtils.h"
#include "mip/HighsDomain.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

void HighsDebugSol::ensureRowActivities() {
  const HighsLp& lp = *mipsolver->model_;
  if ((HighsInt)debugSolution.size() != lp.num_col_) {
    // Solution and model are out of step (mid-presolve, or before the
    // reduced-space remap in runSetup).  Refuse to evaluate rather than
    // read the wrong columns.
    debugSolRowActivity.clear();
    return;
  }
  if ((HighsInt)debugSolRowActivity.size() == lp.num_row_) return;

  HighsSolution dbgSol;
  dbgSol.dual_valid = false;
  dbgSol.value_valid = true;
  dbgSol.col_value = debugSolution;
  calculateRowValuesQuad(lp, dbgSol);
  debugSolRowActivity = std::move(dbgSol.row_value);
}

bool HighsDebugSol::rowActivity(HighsInt row, double& activity) {
  ensureRowActivities();
  if (row < 0 || row >= (HighsInt)debugSolRowActivity.size()) return false;
  activity = debugSolRowActivity[row];
  return true;
}

// MEASURED COVERAGE BOUNDARY -- do not assume this check is stronger than it
// is.  It catches ENTRY-level corruption (an entry relaxed, or pointed at a
// column it does not belong to), verified by deliberately widening stored
// entries to +-inf after the frontier check has already passed: the assert
// fires.  It does NOT catch TOLERANCE-level corruption, because the +-feastol
// comparison slack below exactly cancels the -+feastol weakening it is
// inspecting: an entry stored exactly at 0 counts as satisfied iff x <=
// feastol, and the weakened form at -feastol iff x <= 0, so the two differ
// only for x in (0, feastol] and reference solutions do not land there.
// Measured on a fork feature that varied precisely that weakening: the stored
// clauses changed while the margin histogram over 534 live checks was
// byte-identical.
//
// Validated non-vacuous and false-positive-free before landing: it provably
// fires on widened entries, and over stock non-pair MIPs solved through the
// library it stays silent (flugpl alone: 771 live checks).
void HighsDebugSol::checkStoredConflict(const HighsDomainChange* entries,
                                        HighsInt len,
                                        HighsInt numUnweakenedLeading) const {
  // len == 0 is NOT skipped.  An empty clause is the most dangerous thing the
  // pool can hold: propagateConflict scans an empty entry range, leaves
  // numInactive at 0, and takes `case 0:` -- which sets domain->infeasible_
  // unconditionally, pruning everything.  It also excludes the reference
  // solution by construction, so `numSatisfied < len` firing on it is right.
  //
  // It is UNREACHABLE from today's call sites, and the reason is worth
  // recording so nobody "simplifies" this back: the `currDepth == lastDepth`
  // tail call in ConflictSet::conflictAnalysis does have a preceding
  // checkConflictReasonFrontier on the same reasonSideFrontier, and that set
  // is provably unmutated in between (resolveDepth returns -1 before touching
  // the frontier, and mutates only after ++numResolved, which forces
  // numConflicts > 0 and so breaks the currDepth == lastDepth condition).  An
  // empty frontier would therefore already have tripped that earlier assert.
  // The guard here is `len < 0` rather than `len <= 0` so that a NEW call site
  // without a frontier check is caught rather than silently waved through.
  if (!debugSolActive || len < 0) return;

  const double feastol = mipsolver->mipdata_->feastol;
  HighsInt numSatisfied = 0;
  for (HighsInt i = 0; i < len; ++i) {
    // Entries we cannot evaluate must NOT be counted as satisfied.  The
    // assert fires when EVERY entry is satisfied, so inflating numSatisfied
    // pushes it toward a spurious abort; skipping without counting is the
    // conservative direction, and it matches checkConflictReasonFrontier.
    // A row-typed entry carries a ROW index in .column and is not comparable
    // against the column-indexed debug solution.
    //
    // BOTH skips are UNREACHABLE, and were re-checked 2026-09-09 because
    // "skipping makes numSatisfied < len unfalsifiable, so the check silently
    // passes" is a fair reading that would otherwise get acted on:
    //   * isRow -- statically impossible at both (only) call sites.
    //     HighsConflictPool::addConflictCut returns before writing anything
    //     when conflictHasRowEntry(reasonSideFrontier), and
    //     addReconvergenceCut when that OR reconvergenceDomchg.isRow; the
    //     entries written are exactly those frontier members, and entry 0 of
    //     a reconvergence clause is flip(head), whose 3-member aggregate init
    //     leaves isRow false.  Measured: isRow == 0 over 444 live checks
    //     (flugpl 266, bell5 144, dcmulti 28, lseu 4, gt2 1, egout 1).
    //   * col range -- 0 out of those same 444 live checks, with
    //     debugSolution.size() == numCol() at every one of them.
    // Turning either into an assert would put an assert on a path no call
    // site can reach.  The bilevel binary reaches this function ZERO times in
    // both -r lp-lp and -r mip-lp (conflict analysis bails out on pair
    // models), so stock MIPs through `highs` are the whole live population.
    if (entries[i].isRow) continue;
    const HighsInt col = entries[i].column;
    if (col < 0 || col >= (HighsInt)debugSolution.size()) continue;

    // The pool weakens continuous entries by -+feastol, so the comparison
    // takes a matching +-feastol of slack.  The leading entries of a
    // reconvergence cut are the flipped head, written BEFORE that loop and
    // therefore never weakened -- flip() already moved them by feastol
    // itself.  Giving those slack too would cancel the flip and make a
    // reference solution sitting exactly at the bound count as satisfied,
    // which is the dominant geometry here (slack and lambda columns rest at
    // 0).  checkConflictReconvergenceFrontier evaluates that same head with
    // no slack; match it.
    const double slack = i < numUnweakenedLeading ? 0.0 : feastol;
    if (entries[i].boundtype == HighsBoundType::kLower) {
      if (debugSolution[col] >= entries[i].boundval - slack) ++numSatisfied;
    } else {
      if (debugSolution[col] <= entries[i].boundval + slack) ++numSatisfied;
    }
  }

  // Every entry satisfied means the reference solution lies inside the region
  // the clause declares infeasible.
  assert(numSatisfied < len);
}

#endif
