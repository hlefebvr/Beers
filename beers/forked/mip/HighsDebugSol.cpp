/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/HighsDebugSol.cpp; modified for Beers.
#include "mip/HighsDebugSol.h"

#ifdef HIGHS_DEBUGSOL

#include <algorithm>
#include <cstdlib>
#include <fstream>

#include "io/FilereaderMps.h"
#include "lp_data/HighsLpUtils.h"
#include "mip/HighsDomain.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

HighsDebugSol::HighsDebugSol(HighsMipSolver& mipsolver)
    : debugSolActive(false) {
  this->mipsolver = &mipsolver;
  debugSolObjective = -kHighsInf;
  debugSolActive = false;
}

void HighsDebugSol::activate() {
  // `mip_debug_solution_file` is a HiGHS option, and the fork's own
  // `beers` driver has no plumbing to set one, so the instrument was
  // unreachable from the binary this fork is actually developed against.
  // BEERS_DEBUGSOL_FILE is that plumbing; it exists only in HIGHS_DEBUGSOL
  // builds (this whole file is inside the #ifdef) and never overrides an
  // explicitly set option.
  std::string solution_file = mipsolver->options_mip_->mip_debug_solution_file;
  if (solution_file.empty()) {
    if (const char* env = std::getenv("BEERS_DEBUGSOL_FILE"))
      solution_file = env;
  }
  if (!mipsolver->submip &&
      debugSolObjective <= mipsolver->mipdata_->upper_limit &&
      !solution_file.empty()) {
    highsLogDev(mipsolver->options_mip_->log_options, HighsLogType::kInfo,
                "reading debug solution file %s\n", solution_file.c_str());
    std::ifstream file(solution_file);
    if (file) {
      std::string varname;
      double varval;
      std::string line;
      bool incolsection = false;
      std::map<std::string, int> nametoidx;
      const HighsLp& orig = *mipsolver->orig_model_;

      // Refusing to activate must leave NOTHING behind: `shrink()` remaps on
      // a non-empty debugSolution whether or not the instrument is active,
      // and debugSolObjective feeds newIncumbentFound.  A half-loaded
      // solution is the state this whole function exists to avoid.
      auto refuse = [&]() {
        debugOrigSolution.clear();
        debugSolution.clear();
        debugSolRowActivity.clear();
        debugSolObjective = -kHighsInf;
        debugSolActive = false;
      };

      // The name table is the ONLY way this loader can line a file up with
      // the model, and a model built through the API carries no names at all
      // (`passModel` does not invent them).
      // Indexing col_names_ by column then reads past the end -- measured
      // reachable: a 3-column API-built MIP reports col_names_ = 0 here.
      // Neither shipped binary hits it (the MPS reader names every column,
      // and the bilevel model builder calls passColName), but the library
      // API does, and the read is undefined behaviour rather than a miss.
      if ((HighsInt)orig.col_names_.size() != orig.num_col_) {
        highsLogUser(mipsolver->options_mip_->log_options,
                     HighsLogType::kWarning,
                     "debug solution: model has %d columns but %d column "
                     "names, so '%s' cannot be matched by name; debug "
                     "solution NOT activated\n",
                     (int)orig.num_col_, (int)orig.col_names_.size(),
                     solution_file.c_str());
        refuse();
        return;
      }

      for (HighsInt i = 0; i != orig.num_col_; ++i)
        nametoidx[orig.col_names_[i]] = i;

      // Header count: >= 0 is a dense file (every column listed), < 0 is the
      // sparse style (`# Columns -k`, only k nonzeros, "name value index"),
      // where columns absent from the file are legitimately zero.
      HighsInt header_num_col = 0;
      bool have_header_count = false;
      HighsInt num_value_lines = 0;
      HighsInt num_unmatched_names = 0;
      std::vector<bool> assigned(orig.num_col_, false);
      HighsInt num_assigned = 0;

      debugOrigSolution.assign(orig.num_col_, 0.0);
      while (std::getline(file, line)) {
        // Check for start and stop markers
        if (line.find("# Columns") != std::string::npos) {
          incolsection = true;
          std::istringstream header(line.substr(line.find("# Columns") + 9));
          have_header_count = static_cast<bool>(header >> header_num_col);
          continue;
        }
        if (line.find("# Rows") != std::string::npos) {
          break;
        }
        if (!incolsection) continue;

        std::istringstream linestream(line);
        // Reset per line: a blank line leaves `varname` holding the PREVIOUS
        // line's name, which would be counted (and matched) twice.
        varname.clear();
        if (!(linestream >> varname)) continue;
        ++num_value_lines;
        auto it = nametoidx.find(varname);
        if (it == nametoidx.end()) {
          ++num_unmatched_names;
          continue;
        }
        linestream >> varval;
        debugOrigSolution[it->second] = varval;
        if (!assigned[it->second]) {
          assigned[it->second] = true;
          ++num_assigned;
        }
        highsLogDev(mipsolver->options_mip_->log_options, HighsLogType::kInfo,
                    "%s = %g\n", varname.c_str(), varval);
      }

      // The failure this guards is not hypothetical: a file written for a
      // different model (or for the same model before it was renamed) misses
      // on every lookup, leaves debugOrigSolution ALL-ZERO, and the zero
      // vector satisfies complementarity identically -- so it sails through
      // the gate below and the whole facility then runs against a point that
      // is not a solution.  Measured on 2AP05-13 (-r lp-lp): 0 of 145 names
      // matched, "debug sol active" printed, and the first registerDomain
      // row-bound assert fired -- a soundness abort with no soundness bug.
      if (num_unmatched_names > 0) {
        highsLogUser(mipsolver->options_mip_->log_options,
                     HighsLogType::kWarning,
                     "debug solution: %d of %d value lines in '%s' name no "
                     "column of this model; debug solution NOT activated\n",
                     (int)num_unmatched_names, (int)num_value_lines,
                     solution_file.c_str());
        refuse();
        return;
      }
      // Dense files must cover every column; an unlisted column would be
      // silently fabricated as 0.  Sparse files (negative header count) list
      // only the nonzeros, so absence there IS the value.
      const bool sparse_file = have_header_count && header_num_col < 0;
      // Both branches count DISTINCT columns assigned, not lines: a sparse
      // file naming the same column twice has the right line count while
      // leaving another column fabricated as 0 -- the half-loaded state this
      // gate exists to catch.
      if (sparse_file ? num_assigned != -header_num_col
                      : num_assigned != orig.num_col_) {
        highsLogUser(mipsolver->options_mip_->log_options,
                     HighsLogType::kWarning,
                     "debug solution: '%s' assigns %d of %d columns (%d value "
                     "lines, header count %d); debug solution NOT activated\n",
                     solution_file.c_str(), (int)num_assigned,
                     (int)orig.num_col_, (int)num_value_lines,
                     have_header_count ? (int)header_num_col : 0);
        refuse();
        return;
      }

      debugSolution = debugOrigSolution;

      HighsCDouble debugsolobj = 0.0;
      for (HighsInt i = 0; i != mipsolver->orig_model_->num_col_; ++i)
        debugsolobj += mipsolver->orig_model_->col_cost_[i] *
                       HighsCDouble(debugOrigSolution[i]);

      debugSolObjective = double(debugsolobj + mipsolver->orig_model_->offset_);

      // A debug solution violating complementarity would make every check in
      // this facility unreliable in both directions: cuts and prunings that
      // legitimately exclude it would fire spurious asserts, and wrong ones
      // would be indistinguishable.  Refuse activation loudly instead of
      // degenerating silently.
      double dbg_bound_violation, dbg_row_violation, dbg_integrality_violation,
          dbg_complementarity_violation;
      HighsCDouble dbg_obj;
      mipsolver->solutionFeasible(
          mipsolver->orig_model_, debugOrigSolution, nullptr,
          dbg_bound_violation, dbg_row_violation, dbg_integrality_violation,
          dbg_complementarity_violation, dbg_obj);
      // All FOUR violations, not just complementarity.  solutionFeasible
      // hands back bound/row/integrality as well, and accepting a point that
      // violates any of them is precisely the failure this function exists to
      // prevent: the facility would then run against something that is not a
      // solution, and every exclusion of it -- by a correct cut or a correct
      // prune -- would be reported as a soundness abort.  Checking only the
      // complementarity term made the guard a PROXY for feasibility rather
      // than a test of it; measured reachable with the repo's own
      // check/instances/flugpl_integer.sol, which is infeasible for
      // flugpl.mps (7 row violations) and used to activate.
      const double dbg_tol = mipsolver->options_mip_->mip_feasibility_tolerance;
      const char* dbg_worst = nullptr;
      double dbg_worst_val = 0.0;
      auto dbg_check = [&](const char* what, double v) {
        if (v > dbg_tol && v > dbg_worst_val) { dbg_worst = what; dbg_worst_val = v; }
      };
      dbg_check("bound", dbg_bound_violation);
      dbg_check("row", dbg_row_violation);
      dbg_check("integrality", dbg_integrality_violation);
      dbg_check("complementarity", dbg_complementarity_violation);
      if (dbg_worst) {
        highsLogUser(
            mipsolver->options_mip_->log_options, HighsLogType::kWarning,
            "debug solution: '%s' is not feasible for this model -- %s "
            "violation %g exceeds tolerance %g (bound %g, row %g, "
            "integrality %g, complementarity %g); debug solution NOT "
            "activated\n",
            solution_file.c_str(), dbg_worst, dbg_worst_val, dbg_tol,
            dbg_bound_violation, dbg_row_violation, dbg_integrality_violation,
            dbg_complementarity_violation);
        refuse();
        return;
      }

      debugSolActive = true;
      printf("debug sol active\n");
      registerDomain(mipsolver->mipdata_->getDomain());
    } else {
      highsLogUser(mipsolver->options_mip_->log_options, HighsLogType::kWarning,
                   "debug solution: could not open file '%s'\n",
                   solution_file.c_str());
      HighsModel model;
      model.lp_ = *mipsolver->model_;
      model.lp_.col_names_.clear();
      model.lp_.row_names_.clear();
      model.lp_.col_lower_ = mipsolver->mipdata_->getDomain().col_lower_;
      model.lp_.col_upper_ = mipsolver->mipdata_->getDomain().col_upper_;
      FilereaderMps().writeModelToFile(*mipsolver->options_mip_,
                                       "debug_mip.mps", model);
    }
  }
}

void HighsDebugSol::shrink(const std::vector<HighsInt>& newColIndex) {
  // Remap whenever a debug solution has been LOADED, not merely while it is
  // active: performRestart deactivates the instrument for the whole restart
  // presolve, and a shrink inside that window (model column removed by the
  // restart presolve round) must still keep debugSolution in the current
  // column space -- otherwise every check after the restart reads the wrong
  // entries and both directions of the instrument become unreliable.
  if (debugSolution.empty()) return;

  HighsInt oldNumCol = debugSolution.size();
  for (HighsInt i = 0; i != oldNumCol; ++i)
    if (newColIndex[i] != -1) debugSolution[newColIndex[i]] = debugSolution[i];

  debugSolution.resize(mipsolver->model_->num_col_);
  HighsCDouble debugsolobj = 0.0;
  for (HighsInt i = 0; i != mipsolver->model_->num_col_; ++i)
    debugsolobj += mipsolver->model_->col_cost_[i] * debugSolution[i];

  debugSolObjective = double(debugsolobj);

  conflictingBounds.clear();
  // The column space just changed, so every cached row activity is stale even
  // if the row count happens to match.  ensureRowActivities rebuilds on the
  // next query.
  debugSolRowActivity.clear();
}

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

void HighsDebugSol::registerDomain(const HighsDomain& domain) {
  conflictingBounds.emplace(&domain, std::multiset<HighsDomainChange>());

  if (!debugSolActive) return;

  for (HighsInt i = 0; i != mipsolver->numCol(); ++i) {
    assert(domain.col_lower_[i] <=
           debugSolution[i] + mipsolver->mipdata_->feastol);
    assert(domain.col_upper_[i] >=
           debugSolution[i] - mipsolver->mipdata_->feastol);
  }

  // The fork's domains also carry ROW bounds, which a row-active
  // complementarity pin tightens.  A domain registered with a row bound that
  // already excludes the debug solution is exactly as wrong as one with a
  // column bound that does, and used to go unchecked.
  ensureRowActivities();
  const HighsInt num_row =
      std::min((HighsInt)debugSolRowActivity.size(),
               (HighsInt)std::min(domain.row_lower_.size(),
                                  domain.row_upper_.size()));
  for (HighsInt i = 0; i != num_row; ++i) {
    assert(domain.row_lower_[i] <=
           debugSolRowActivity[i] + mipsolver->mipdata_->feastol);
    assert(domain.row_upper_[i] >=
           debugSolRowActivity[i] - mipsolver->mipdata_->feastol);
  }
}

void HighsDebugSol::newIncumbentFound() {
  if (debugSolActive && debugSolObjective > mipsolver->mipdata_->upper_limit) {
    printf("debug sol inactive\n");
    debugSolActive = false;
  }
}

void HighsDebugSol::boundChangeAdded(const HighsDomain& domain,
                                     const HighsDomainChange& domchg,
                                     bool branching) {
  if (!debugSolActive) return;

  if (conflictingBounds.count(&domain) == 0) return;

  // Row-bound changes (row-active complementarity branchings) carry a ROW
  // index in domchg.column, so they are judged against the debug solution's
  // ACTIVITY on that row rather than against a column value.  Tracking them
  // here is what lets the hasRowChangeOnStack() amnesties below and in
  // nodePruned go away: those turned "we cannot evaluate this change" into
  // "no change anywhere in this subtree can be wrong", which switched the
  // instrument off for most of the tree on any model with row pairs.
  double refval;
  if (domchg.isRow) {
    // Genuinely inevaluable (dimensions out of step, or a row index past the
    // current model): stay silent rather than assert on missing information.
    if (!rowActivity(domchg.column, refval)) return;
  } else {
    refval = debugSolution[domchg.column];
  }

  if (domchg.boundtype == HighsBoundType::kLower) {
    if (domchg.boundval <= refval + mipsolver->mipdata_->feastol) return;
  } else {
    if (domchg.boundval >= refval - mipsolver->mipdata_->feastol) return;
  }

  if (branching || !conflictingBounds[&domain].empty()) {
    conflictingBounds[&domain].insert(domchg);
    return;
  }

  // Say WHICH bound change excluded the debug solution before dying: the bare
  // assert leaves no trace, and reconstructing the culprit column from a core
  // dump is the slowest part of every soundness investigation in this fork.
  if (domchg.isRow) {
    const bool have_bounds =
        domchg.column < (HighsInt)domain.row_lower_.size() &&
        domchg.column < (HighsInt)domain.row_upper_.size();
    fprintf(stderr,
            "[debugsol] EXCLUDED by non-branching ROW bound change: row=%d %s "
            ":= %g (debug sol activity %g, domain row bounds [%g, %g], stack "
            "depth %zu)\n",
            (int)domchg.column,
            domchg.boundtype == HighsBoundType::kLower ? "lb" : "ub",
            domchg.boundval, refval,
            have_bounds ? domain.row_lower_[domchg.column] : -kHighsInf,
            have_bounds ? domain.row_upper_[domchg.column] : kHighsInf,
            domain.getDomainChangeStack().size());
  } else {
    fprintf(stderr,
            "[debugsol] EXCLUDED by non-branching bound change: col=%d %s := "
            "%g (debug sol value %g, domain bounds [%g, %g], stack depth %zu)\n",
            (int)domchg.column,
            domchg.boundtype == HighsBoundType::kLower ? "lb" : "ub",
            domchg.boundval, refval, domain.col_lower_[domchg.column],
            domain.col_upper_[domchg.column],
            domain.getDomainChangeStack().size());
  }
  assert(false);
}

void HighsDebugSol::boundChangeRemoved(const HighsDomain& domain,
                                       const HighsDomainChange& domchg) {
  if (!debugSolActive) return;

  if (conflictingBounds.count(&domain) == 0) return;

  // Row changes are tracked now (see boundChangeAdded), so they must also be
  // untracked on backtrack -- HighsDomainChange::operator< orders on isRow
  // first, so a row entry can never be confused with a column entry that
  // happens to share its index.
  auto i = conflictingBounds[&domain].find(domchg);
  if (i != conflictingBounds[&domain].end())
    conflictingBounds[&domain].erase(i);
}

void HighsDebugSol::checkCut(const HighsInt* Rindex, const double* Rvalue,
                             HighsInt Rlen, double rhs) {
  if (!debugSolActive) return;

  HighsCDouble violation = -rhs;

  for (HighsInt i = 0; i != Rlen; ++i)
    violation += debugSolution[Rindex[i]] * Rvalue[i];

  assert(violation <= mipsolver->mipdata_->feastol);
}

void HighsDebugSol::checkRowAggregation(const HighsLpRelaxation& lprelax,
                                        const HighsInt* Rindex,
                                        const double* Rvalue, HighsInt Rlen) {
  if (!debugSolActive) return;
  HighsCDouble violation = 0.0;
  // Row activities of the debug solution over the LP's rows (cuts
  // included), from the zero-copy matrix view, column by column as
  // calculateRowValuesQuad accumulates them.
  const HighsInt num_col = lprelax.numCols();
  const HighsLpRelaxation::MatrixView a = lprelax.getMatrixView();
  std::vector<HighsCDouble> row_value(lprelax.numRows(), 0.0);
  for (HighsInt col = 0; col < num_col; ++col)
    for (HighsInt k = a.start[col]; k < a.start[col + 1]; ++k)
      row_value[a.index[k]] += debugSolution[col] * a.value[k];
  for (HighsInt i = 0; i < Rlen; ++i) {
    if (Rindex[i] < num_col)
      violation += debugSolution[Rindex[i]] * Rvalue[i];
    else
      violation += double(row_value[Rindex[i] - num_col]) * Rvalue[i];
  }

  double viol = fabs(double(violation));

  assert(viol <= mipsolver->mipdata_->feastol);
}

void HighsDebugSol::checkRow(const HighsInt* Rindex, const double* Rvalue,
                             HighsInt Rlen, double Rlower, double Rupper) {
  if (!debugSolActive) return;

  HighsCDouble activity = 0;

  for (HighsInt i = 0; i != Rlen; ++i)
    activity += debugSolution[Rindex[i]] * Rvalue[i];

  assert(activity - mipsolver->mipdata_->feastol <= Rupper);
  assert(activity + mipsolver->mipdata_->feastol >= Rlower);
}

void HighsDebugSol::resetDomain(const HighsDomain& domain) {
  if (conflictingBounds.count(&domain) == 0) return;

  conflictingBounds[&domain].clear();
}

void HighsDebugSol::nodePruned(const HighsDomain& localdomain) {
  if (!debugSolActive) return;

  if (conflictingBounds.count(&localdomain) == 0) return;

  // Row-active complementarity branchings ARE registered in conflictingBounds
  // now (see boundChangeAdded), so an empty set is once again real evidence
  // that this node still contained the debug solution and was pruned anyway.
  // The former hasRowChangeOnStack() early return made this check vacuous for
  // every node below the first row branch.
  assert(!conflictingBounds[&localdomain].empty());
}

void HighsDebugSol::checkClique(const HighsCliqueTable::CliqueVar* clq,
                                HighsInt clqlen) {
  if (!debugSolActive) return;

  HighsInt violation = -1;

  for (HighsInt i = 0; i != clqlen; ++i)
    violation += (HighsInt)(clq[i].weight(debugSolution) + 0.5);

  assert(violation <= 0);
}

void HighsDebugSol::checkVub(HighsInt col, HighsInt vubcol, double vubcoef,
                             double vubconstant) const {
  if (!debugSolActive || std::abs(vubcoef) == kHighsInf) return;

  assert(debugSolution[col] <= debugSolution[vubcol] * vubcoef + vubconstant +
                                   mipsolver->mipdata_->feastol);
}

void HighsDebugSol::checkVlb(HighsInt col, HighsInt vlbcol, double vlbcoef,
                             double vlbconstant) const {
  if (!debugSolActive || std::abs(vlbcoef) == kHighsInf) return;

  assert(debugSolution[col] >= debugSolution[vlbcol] * vlbcoef + vlbconstant -
                                   mipsolver->mipdata_->feastol);
}

void HighsDebugSol::checkConflictReasonFrontier(
    const std::set<HighsDomain::ConflictSet::LocalDomChg>& reasonSideFrontier,
    const std::vector<HighsDomainChange>& domchgstack) const {
  if (!debugSolActive) return;

  HighsInt numActiveBoundChgs = 0;
  for (const HighsDomain::ConflictSet::LocalDomChg& domchg :
       reasonSideFrontier) {
    // defensive: a row-bound entry carries a row index in .column
    if (domchg.domchg.isRow) continue;
    HighsInt col = domchg.domchg.column;

    if (domchg.domchg.boundtype == HighsBoundType::kLower) {
      if (debugSolution[col] >=
          domchg.domchg.boundval - mipsolver->mipdata_->feastol)
        ++numActiveBoundChgs;
    } else {
      if (debugSolution[col] <=
          domchg.domchg.boundval + mipsolver->mipdata_->feastol)
        ++numActiveBoundChgs;
    }
  }

  assert(numActiveBoundChgs < (HighsInt)reasonSideFrontier.size());
}

void HighsDebugSol::checkConflictReconvergenceFrontier(
    const std::set<HighsDomain::ConflictSet::LocalDomChg>&
        reconvergenceFrontier,
    const HighsDomain::ConflictSet::LocalDomChg& reconvDomchg,
    const std::vector<HighsDomainChange>& domchgstack) const {
  if (!debugSolActive) return;

  HighsInt numActiveBoundChgs = 0;
  for (const HighsDomain::ConflictSet::LocalDomChg& domchg :
       reconvergenceFrontier) {
    // defensive: a row-bound entry carries a row index in .column
    if (domchg.domchg.isRow) continue;
    HighsInt col = domchg.domchg.column;

    if (domchg.domchg.boundtype == HighsBoundType::kLower) {
      if (debugSolution[col] >= domchg.domchg.boundval) ++numActiveBoundChgs;
    } else {
      if (debugSolution[col] <= domchg.domchg.boundval) ++numActiveBoundChgs;
    }
  }

  // defensive: a row-bound entry carries a row index in .column (conflict
  // analysis is skipped when row entries are present, but keep the same
  // guard as the loop above)
  if (!reconvDomchg.domchg.isRow) {
    auto reconvChg =
        mipsolver->mipdata_->getDomain().flip(reconvDomchg.domchg);

    if (reconvChg.boundtype == HighsBoundType::kLower) {
      if (debugSolution[reconvChg.column] >= reconvChg.boundval)
        ++numActiveBoundChgs;
    } else {
      if (debugSolution[reconvChg.column] <= reconvChg.boundval)
        ++numActiveBoundChgs;
    }
  }

  assert(numActiveBoundChgs <= (HighsInt)reconvergenceFrontier.size());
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
