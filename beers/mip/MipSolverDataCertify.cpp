/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: the user-solution
// certifier, and the certification repair LP (beers/mip/RepairLp.h).  The
// forked beers/forked/mip/HighsMipSolverData.cpp keeps the upstream members.
#include <algorithm>
#include <memory>
#include <vector>

#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/mip/HeuristicCandidate.h"
#include "beers/mip/RepairLp.h"
#include "lp_data/HighsLpUtils.h"
#include "mip/HighsMipSolverData.h"

using namespace beers::mip;

bool HighsMipSolverData::userSolutionCertifierCallback(
    void* mipdata, const std::vector<double>& sol) {
  HighsMipSolverData& md = *static_cast<HighsMipSolverData*>(mipdata);
  // The certification's deterministic cost -- the dual-repair LP's simplex
  // ticks -- reported back to the caller (HighsCallbackInput::
  // user_solution_cert_ticks), so it can budget certifications in work
  // rather than wall time.
  const double ticks0 = md.user_solutions_.user_solution_cleanup_worker_.ticks();
  const bool ok = md.certifyUserSolution(sol);
  if (md.mipsolver.callback_)
    md.mipsolver.callback_->data_in.user_solution_cert_ticks +=
        md.user_solutions_.user_solution_cleanup_worker_.ticks() - ticks0;
  return ok;
}

// The acceptance gate for a candidate user solution, as a question that can be
// asked before the injection is spent.  Everything that decides whether a
// point can become an incumbent lives here -- the original-space feasibility
// check and, for a point whose DUAL block is the only thing wrong with it, the
// re-derivation that rescues it -- so a caller with several candidates can put
// each one to the real gate and move on to the next when the answer is no.
// The incumbent gate (addIncumbent) is deliberately NOT part of it: it mutates
// the search, and a certified point that it declines for not improving cannot
// be beaten by anything behind it anyway.
bool HighsMipSolverData::certifyUserSolution(
    const std::vector<double>& user_solution) {
  // A point is certified column by column against the original model, so
  // one of another width cannot be read at all: decline it.  (A point
  // written for a model without some of this model's columns is the
  // typical case.)
  if (user_solution.size() !=
      static_cast<size_t>(mipsolver.orig_model_->num_col_)) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                 "User solution has %d entries, the model has %d columns: "
                 "ignored\n",
                 int(user_solution.size()),
                 int(mipsolver.orig_model_->num_col_));
    return false;
  }
  // Same point as last time: reuse the verdict rather than re-solving the
  // repair LP (see UserSolutionCertification).
  if (user_solutions_.user_solution_cert_.valid && user_solutions_.user_solution_cert_.point == user_solution)
    return user_solutions_.user_solution_cert_.accepted;
  user_solutions_.user_solution_cert_.valid = true;
  user_solutions_.user_solution_cert_.point = user_solution;
  user_solutions_.user_solution_cert_.accepted = false;
  user_solutions_.user_solution_cert_.repaired = false;
  user_solutions_.user_solution_cert_.repair_residual = kHighsInf;
  user_solutions_.user_solution_cert_.reduced.clear();
  user_solutions_.user_solution_cert_.objective = 0;

  // Objective is assumed to be original_offset +
  // (original_c)^T(original_x), but MIP solver bounds are based on the
  // reduced objective (reduced_c)^T(reduced_x)
  //
  // Now, original_sense*[reduced_offset + (reduced_c)^T(reduced_x)] is an
  // objective in the original space, so
  //
  // f0 + c0^Tx0 = s*(f1 + c1^Tx1)
  //
  // where 0 => original; 1 => reduced
  //
  // This allows the reduced objective value to be deduced as
  //
  // c1^Tx1 = s*(f0 + c0^Tx0) - f1
  //
  // (reduced_c)^T(reduced_x) = original_sense*[original_offset +
  // (original_c)^T(original_x) - reduced_offset]
  double bound_violation_ = 0;
  double row_violation_ = 0;
  double integrality_violation_ = 0;
  double complementarity_violation_ = 0;
  HighsCDouble user_solution_quad_objective_value = 0;
  const bool feasible = mipsolver.solutionFeasible(
      mipsolver.orig_model_, user_solution, nullptr, bound_violation_,
      row_violation_, integrality_violation_, complementarity_violation_,
      user_solution_quad_objective_value);
  double user_solution_objective_value =
      double(user_solution_quad_objective_value);
  std::vector<double> reduced_user_solution =
      postSolveStack.getReducedPrimalSolution(user_solution);
  // Set when the dual re-derivation below produced a candidate that
  // passes the SAME gate that rejected the original, so the outcome can
  // be reported once, after addIncumbent has had its say.
  bool repaired = false;
  double repair_residual = kHighsInf;
  // Why the repair did not save the candidate, for the discard report.
  const char* repair_note = "";
  if (!feasible) {
    // The candidate's DUALS came from a model that is not this one: a
    // heuristic that solves the follower independently returns whichever
    // optimal dual basis its own LP landed on, which need not respect the
    // KKT model's dual-side presolve pins (dead rows, released bounds,
    // duality-fixed sides, elastic lambda pins, dominated bounds).  Its
    // PRIMAL part is usually fine -- often the optimum.  So do not throw
    // the candidate away: re-derive the duals at this fixed (x, y) and
    // re-certify.  See LambdaCleanup::repairAtFixedPrimal.
    // Re-deriving duals can only fix violations in the DUAL block -- bound
    // violations on pinned duals, stationarity rows, complementarity.  An
    // INTEGRALITY violation is on an integer, hence primal, column and is
    // out of reach, so do not pay for the LP there.
    //
    // The tolerance is read from mipsolver.options_mip_ rather than
    // mipdata's feastol mirror, because it is the CERTIFICATION gate's
    // tolerance that has to govern here -- the same one
    // repairAtFixedPrimal builds its fixings and its residual test
    // against (see the contract in LambdaCleanup.h).
    const double certtol = mipsolver.options_mip_->mip_feasibility_tolerance;
    // Provisional: the reasons it could not even be attempted.  If it does
    // run, the note is replaced by what the LP actually said, so an
    // iteration-limit-out is never reported as a proof about the point.
    const bool repair_on =
        mipsolver.options_mip_->bilevel_user_solution_dual_repair;
    repair_note = !repair_on ? "disabled"
                  : !lambda_cleanup_.built
                      ? lambda_cleanup_.notBuiltReason()
                  : integrality_violation_ > certtol
                      ? "integrality violation is out of its reach"
                      : "not attempted";
    if (repair_on && lambda_cleanup_.built &&
        integrality_violation_ <= certtol) {
      // A separate vector: repairAtFixedPrimal reads `sol` while it
      // builds the LP and writes the result at the end, so the two must
      // not alias, and a failed repair must leave the candidate's own
      // values intact for the report below.
      std::vector<double> repaired_reduced = reduced_user_solution;
      const bool lp_ok = lambda_cleanup_.repairAtFixedPrimal(
          *this, reduced_user_solution, user_solutions_.user_solution_cleanup_worker_,
          repaired_reduced, repair_residual);
      // Report what the LP ACTUALLY said.  An infinite residual covers
      // three different outcomes -- the iteration limit (no verdict), a
      // proven-infeasible column system (this point has no KKT completion at
      // all) and a setup failure -- and calling all three "no verdict" both
      // hides a real proof and lets an iteration-limit-out read as one.
      repair_note = lambda_cleanup_.repairNote();
      if (lp_ok) {
        // Re-certify in the ORIGINAL space, with the same function and
        // the same tolerance that rejected the candidate a few lines up.
        // The auxiliary LP measures the closure rows in the REDUCED
        // space; postsolve reconstructs eliminated rows and columns from
        // them, so a reduced-space residual is a proxy, not the verdict.
        // Running the real gate costs one postsolve on a path that only
        // fires for an already-rejected candidate, and it makes the
        // contract exact: the repair is accepted only if the repaired
        // point passes the identical test the original failed.
        HighsSolution repaired_solution;
        repaired_solution.col_value = repaired_reduced;
        repaired_solution.value_valid = true;
        postSolveStack.undoPrimal(*mipsolver.options_mip_, repaired_solution);
        calculateRowValuesQuad(*mipsolver.orig_model_, repaired_solution);
        double repaired_bound_violation = 0;
        double repaired_row_violation = 0;
        double repaired_integrality_violation = 0;
        double repaired_complementarity_violation = 0;
        HighsCDouble repaired_quad_objective_value = 0;
        if (mipsolver.solutionFeasible(
                mipsolver.orig_model_, repaired_solution.col_value,
                &repaired_solution.row_value, repaired_bound_violation,
                repaired_row_violation, repaired_integrality_violation,
                repaired_complementarity_violation,
                repaired_quad_objective_value)) {
          repaired = true;
          reduced_user_solution = std::move(repaired_reduced);
          // The re-derived duals are a different point, so its objective
          // is re-read rather than inherited (dual columns are cost-free
          // in the presolved model, but postsolve can reconstruct
          // eliminated columns -- with their original cost -- from them).
          user_solution_objective_value = double(repaired_quad_objective_value);
        } else {
          // Reported below with the ORIGINAL violations; the repaired
          // point is dropped rather than handed on, so a still-infeasible
          // repair can never be stored as the reported solution.
          if (reportCandidate(mipsolver)) {
            highsLogUser(mipsolver.options_mip_->log_options,
                         HighsLogType::kWarning,
                         "%s: re-derived duals (stationarity "
                         "residual %.4g) still violate the original model: bound "
                         "= %.4g; row = %.4g; complementarity = %.4g\n",
                         internalHeuristicCandidate(mipsolver)
                             ? "Heuristic candidate" : "User-supplied solution",
                         repair_residual, repaired_bound_violation,
                         repaired_row_violation,
                         repaired_complementarity_violation);
          }
        }
      }
    }
    if (!repaired) {
      if (reportCandidate(mipsolver)) {
        highsLogUser(mipsolver.options_mip_->log_options,
                     HighsLogType::kWarning,
                     "%s with objective %g has "
                     "violations: bound = %.4g; integrality = %.4g; row = "
                     "%.4g; complementarity = %.4g (dual re-derivation: "
                     "%s)\n",
                     internalHeuristicCandidate(mipsolver)
                         ? "Heuristic candidate" : "User-supplied solution",
                     user_solution_objective_value, bound_violation_,
                     integrality_violation_, row_violation_,
                     complementarity_violation_, repair_note);
      }
      return false;
    }
  }
  user_solutions_.user_solution_cert_.accepted = true;
  user_solutions_.user_solution_cert_.reduced = std::move(reduced_user_solution);
  user_solutions_.user_solution_cert_.objective = user_solution_objective_value;
  user_solutions_.user_solution_cert_.repaired = repaired;
  user_solutions_.user_solution_cert_.repair_residual = repair_residual;
  return true;
}

namespace beers {
namespace mip {

// The repair LP's settings.  Every setting has a neutral meaning; the
// limits (wall time, work cap) are per solve (transformNewIntegerFeasible-
// Solution).
static LpSettings repairLpSettings(const HighsMipSolver& mipsolver) {
  LpSettings settings;
  settings.output = LpToggle::kOff;
  // Set primal feasibility tolerance for LP solves according to
  // mip_feasibility_tolerance. Interestingly, dual feasibility
  // tolerance not set to smaller tolerance as in
  // HighsLpRelaxationconstructor.
  double mip_primal_feasibility_tolerance =
      mipsolver.options_mip_->mip_feasibility_tolerance;
  if (!mipsolver.orig_model_->bilevel_.row_pairs.empty())
    // A row forced active for a complementarity pair has no single
    // column to snap to an exact value afterward, unlike a fixed column --
    // its residual is whatever slack the LP's own tolerance allows. Give
    // it headroom under mip_feasibility_tolerance by keeping HiGHS's own
    // (tighter) default here instead of loosening to match, so the
    // residual lands well clear of the edge instead of right on it.
    mip_primal_feasibility_tolerance =
        std::min(mip_primal_feasibility_tolerance, 1e-7);
  settings.primal_feasibility_tolerance = mip_primal_feasibility_tolerance;
  // Presolve is the LP's choice (HiGHS: "choose") unless only root
  // presolve is allowed.
  if (mipsolver.options_mip_->mip_root_presolve_only)
    settings.presolve = LpToggle::kOff;
  // Until a good decision can be made on whether to use simplex or
  // IPX to solve an LP without a basis, use simplex
  settings.method = LpMethod::kDualSimplex;
  // Serial, on whichever thread publishes the solution.
  settings.threads = LpThreads::kSerial;
  return settings;
}

// A new repair LP: orig_model_ with integrality and the complementarity
// pairs cleared (the repair enforces complementarity through its pinned
// bounds, and solutionFeasible re-checks it on the result) and the given
// bounds.  nullptr when no LP could be set up (the repair then fails).
std::unique_ptr<BeersObjectLp> newRepairLp(
    const HighsMipSolver& mipsolver, const std::vector<double>& col_lower,
    const std::vector<double>& col_upper, const std::vector<double>& row_lower,
    const std::vector<double>& row_upper) {
  // The repair LP is a routed LP: its cold solve carries the cold hint
  // (with bilevel_node_lp_cold_solves), its re-solves the auxiliary hint
  // (solve_repair), tallied in the repair row.
  const HighsOptions& options = *mipsolver.options_mip_;
  std::unique_ptr<BeersObjectLp> lp(new BeersObjectLp());
  lp->setUpRouted(options);
  // The node route alone: the repair LP carries no cleanup hint.
  lp->setAuxiliaryRoutes(LpRouteClass::kRepair);
  // The MIP's minimal solve entry (optimizeLp) and the profiling target it
  // dereferences.
  lp->setRunEntry(false);
  lp->highs().setProfiling(mipsolver.profiling_);
  if (lp->configure(repairLpSettings(mipsolver)) == LpReturn::kError)
    return nullptr;
  HighsLp model = *mipsolver.orig_model_;
  model.integrality_.clear();
  model.bilevel_.pairs.clear();
  model.bilevel_.row_pairs.clear();
  model.col_lower_ = col_lower;
  model.col_upper_ = col_upper;
  model.row_lower_ = row_lower;
  model.row_upper_ = row_upper;
  if (lp->loadLp(std::move(model)) == LpReturn::kError) return nullptr;
  return lp;
}

}  // namespace mip
}  // namespace beers
