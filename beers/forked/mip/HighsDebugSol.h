/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/HighsDebugSol.h; modified for Beers.
/**@file mip/HighsDebugSol.h
 * @brief Debug solution for MIP solver
 */

#ifndef HIGHS_DEBUG_SOL_H_
#define HIGHS_DEBUG_SOL_H_

class HighsDomain;
class HighsMipSolver;
class HighsLp;
class HighsLpRelaxation;

#include <set>
#include <vector>

#include "mip/HighsCliqueTable.h"
#include "mip/HighsDomain.h"

#ifdef HIGHS_DEBUGSOL

#include <unordered_map>

struct HighsDebugSol {
  const HighsMipSolver* mipsolver;
  double debugSolObjective;
  std::vector<double> debugOrigSolution;
  std::vector<double> debugSolution;
  // Activity of the debug solution on every row of the CURRENT model, so that
  // row-typed domain changes (the row-active complementarity branchings) can
  // be judged exactly like column ones.  Without it those changes could not be
  // evaluated at all, which is why they used to be skipped wholesale -- and
  // that in turn forced the hasRowChangeOnStack() amnesties that disabled this
  // whole instrument for every node below the first row branch.
  std::vector<double> debugSolRowActivity;
  bool debugSolActive;
  std::unordered_map<const HighsDomain*, std::multiset<HighsDomainChange>>
      conflictingBounds;

  HighsDebugSol(HighsMipSolver& mipsolver);

  // Rebuild debugSolRowActivity when the model's row count no longer matches
  // it (presolve, a restart, or appended SD root rows).  Cheap no-op otherwise.
  void ensureRowActivities();

  // Debug-solution activity on `row`, false when it cannot be evaluated in the
  // current space (mismatched dimensions, or a row index past the model).
  bool rowActivity(HighsInt row, double& activity);

  void newIncumbentFound();

  void activate();

  void shrink(const std::vector<HighsInt>& newColIndex);

  void registerDomain(const HighsDomain& domain);

  void boundChangeAdded(const HighsDomain& domain,
                        const HighsDomainChange& domchg,
                        bool branching = false);

  void boundChangeRemoved(const HighsDomain& domain,
                          const HighsDomainChange& domchg);

  void resetDomain(const HighsDomain& domain);

  void nodePruned(const HighsDomain& localdomain);

  void checkCut(const HighsInt* Rindex, const double* Rvalue, HighsInt Rlen,
                double rhs);

  void checkRow(const HighsInt* Rindex, const double* Rvalue, HighsInt Rlen,
                double Rlower, double Rupper);

  void checkRowAggregation(const HighsLpRelaxation& lp, const HighsInt* Rindex,
                           const double* Rvalue, HighsInt Rlen);

  void checkClique(const HighsCliqueTable::CliqueVar* clq, HighsInt clqlen);

  void checkVub(HighsInt col, HighsInt vubcol, double vubcoef,
                double vubconstant) const;

  void checkVlb(HighsInt col, HighsInt vlbcol, double vlbcoef,
                double vlbconstant) const;

  void checkConflictReasonFrontier(
      const std::set<HighsDomain::ConflictSet::LocalDomChg>& reasonSideFrontier,
      const std::vector<HighsDomainChange>& domchgstack) const;

  void checkConflictReconvergenceFrontier(
      const std::set<HighsDomain::ConflictSet::LocalDomChg>&
          reconvergenceFrontier,
      const HighsDomain::ConflictSet::LocalDomChg& reconvDomchgPos,
      const std::vector<HighsDomainChange>& domchgstack) const;

  // Checks the conflict as it is actually STORED, which the frontier checks
  // above cannot: they run in computeCuts BEFORE HighsConflictPool rewrites
  // the bound values (the +-feastol weakening for continuous columns).  A
  // clause is valid only if the reference solution violates at least one of
  // its entries; if every entry is satisfied, the clause excludes the
  // optimum.  Without this nothing in the codebase ever inspected a stored
  // clause -- `grep debugSolution HighsConflictPool.cpp` had no hits.
  // numUnweakenedLeading: how many LEADING entries must be compared EXACTLY,
  // because flip() has already moved them by feastol (1 for a reconvergence
  // cut's flipped head, 0 otherwise).  Deliberately not phrased as "entries
  // the pool did not weaken": integral entries are not weakened either, yet
  // they still want the feastol slack, which matches
  // checkConflictReasonFrontier and absorbs rounding in a solution file.
  void checkStoredConflict(const HighsDomainChange* entries, HighsInt len,
                           HighsInt numUnweakenedLeading = 0) const;
};

#else
struct HighsDebugSol {
  HighsDebugSol(HighsMipSolver&) {}

  void ensureRowActivities() const {}

  bool rowActivity(HighsInt, double&) const { return false; }

  void newIncumbentFound() const {}

  void activate() const {}

  void shrink(const std::vector<HighsInt>&) const {}

  void registerDomain(const HighsDomain&) const {}

  void boundChangeAdded(const HighsDomain&, const HighsDomainChange&,
                        bool = false) const {}

  void boundChangeRemoved(const HighsDomain&, const HighsDomainChange&) const {}

  void resetDomain(const HighsDomain&) const {}

  void nodePruned(const HighsDomain&) const {}

  void checkCut(const HighsInt*, const double*, HighsInt, double) const {}

  void checkRow(const HighsInt*, const double*, HighsInt, double,
                double) const {}

  void checkRowAggregation(const HighsLpRelaxation&, const HighsInt*,
                           const double*, HighsInt) const {}

  void checkClique(const HighsCliqueTable::CliqueVar*, HighsInt) const {}

  void checkVub(HighsInt, HighsInt, double, double) const {}

  void checkVlb(HighsInt, HighsInt, double, double) const {}

  void checkConflictReasonFrontier(
      const std::set<HighsDomain::ConflictSet::LocalDomChg>&,
      const std::vector<HighsDomainChange>&) const {}

  void checkConflictReconvergenceFrontier(
      const std::set<HighsDomain::ConflictSet::LocalDomChg>&,
      const HighsDomain::ConflictSet::LocalDomChg&,
      const std::vector<HighsDomainChange>&) const {}

  void checkStoredConflict(const HighsDomainChange*, HighsInt,
                           HighsInt = 0) const {}
};
#endif

#endif
