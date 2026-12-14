/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsLpRelaxation written for Beers: the views and settings of
// the LP on its solver object, the solve request and its dispatch, the probe
// checkpoints of the Beers LP, the free sides kept from the model, column
// bound edits, row-bound modification tests and the coupling statistics.
// The face-canonical point is in LpRelaxationFace.cpp, the root LP race in
// LpRelaxationRootRace.cpp; the forked beers/forked/mip/HighsLpRelaxation.cpp
// keeps the upstream members.
#include "mip/HighsLpRelaxation.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <thread>

#include "beers/util/det_effort.hpp"
#include "beers/util/feature_controls.h"
#include "beers/util/env_flag.hpp"
#include "beers/lp_iface/LpRequestDump.h"
#include "lp_data/HighsSolve.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsDomain.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"
#include "mip/HighsPseudocost.h"
#include "mip/MipTimer.h"
#include "parallel/HighsParallel.h"
#include "simplex/SimplexConst.h"
#include "util/HighsCDouble.h"
#include "beers/util/CondVarWait.h"
#include "util/HighsHash.h"

void HighsLpRelaxation::setSingleThreadedProfiling(HighsProfiling* profiling) {
  lpsolver.initializeSingleThreadedProfiling(profiling);
}

void HighsLpRelaxation::sharedProfilingSolveCall(const char* model) {
  if (side_thread_mode_) return;
  probeSideThreadNote("shared profiler (solveCall)");
  mipsolver.profiling_->solveCall(model, mipsolver.submip);
}

HighsLpRelaxation::ModelView HighsLpRelaxation::getModelView() const {
  const HighsLp& lp = lpsolver.getLp();
  return ModelView{lp.num_col_,          lp.num_row_,
                   lp.col_cost_.data(),  lp.col_lower_.data(),
                   lp.col_upper_.data(), lp.row_lower_.data(),
                   lp.row_upper_.data()};
}

HighsLpRelaxation::MatrixView HighsLpRelaxation::getMatrixView() const {
  // The object keeps its incumbent matrix column-wise (passModel and the
  // edits preserve the format).
  const HighsSparseMatrix& a = lpsolver.getLp().a_matrix_;
  if (a.isColwise())
    return MatrixView{a.start_.data(), a.index_.data(), a.value_.data()};
  // Should it not be, serve a column-wise copy rather than fail.
  matrix_scratch_ = a;
  matrix_scratch_.ensureColwise();
  return MatrixView{matrix_scratch_.start_.data(),
                    matrix_scratch_.index_.data(),
                    matrix_scratch_.value_.data()};
}

void HighsLpRelaxation::exportLp(HighsLp& lp) const {
  LpModel model;
  BeersObjectLp::fromHighsLp(lpsolver.getLp(), model);
  BeersObjectLp::toHighsLp(std::move(model), lp);
  // What loadModel passed besides the structure: the source model's names
  // (cut rows got blank names from addRows), its model and objective names,
  // and the bilevel_ annotations after loadModel's clear().
  const HighsLp& source = *mipsolver.model_;
  lp.model_name_ = source.model_name_;
  lp.objective_name_ = source.objective_name_;
  if (!source.col_names_.empty()) lp.col_names_ = source.col_names_;
  if (!source.row_names_.empty()) {
    const HighsInt num_model_row = mipsolver.numRow();
    lp.row_names_.assign(source.row_names_.begin(),
                         source.row_names_.begin() + num_model_row);
    lp.row_names_.resize(lp.num_row_);
  }
  lp.bilevel_ = source.bilevel_;
  lp.bilevel_.clear();
  lp.origin_name_ = "Original";
}

LpReturn HighsLpRelaxation::setBasis(const HighsBasis& basis) {
  LpBasis lp_basis;
  toLpBasis(basis, lp_basis);
  return setBasis(lp_basis);
}

void HighsLpRelaxation::toLpBasis(const HighsBasis& from, LpBasis& to) {
  BeersObjectLp::fromHighsBasis(from, to);
}

bool HighsLpRelaxation::basisConsistent(const LpBasis& basis) const {
  const HighsInt num_col = lpsolver.getNumCol();
  const HighsInt num_row = lpsolver.getNumRow();
  if ((HighsInt)basis.col_status.size() != num_col ||
      (HighsInt)basis.row_status.size() != num_row)
    return false;
  HighsInt num_basic = 0;
  for (HighsInt col = 0; col < num_col; col++)
    if (basis.col_status[col] == LpBasisStatus::kBasic) num_basic++;
  for (HighsInt row = 0; row < num_row; row++)
    if (basis.row_status[row] == LpBasisStatus::kBasic) num_basic++;
  return num_basic == num_row;
}

void HighsLpRelaxation::applySettings() { lp_object_.configure(lp_settings_); }

void HighsLpRelaxation::setOutput(bool on) {
  lp_settings_.output = on ? LpToggle::kOn : LpToggle::kOff;
  applySettings();
}

void HighsLpRelaxation::setPrimalFeasibilityTolerance(double tol) {
  lp_settings_.primal_feasibility_tolerance = tol;
  applySettings();
}

void HighsLpRelaxation::setSimplexMethod(LpMethod method) {
  assert(method == LpMethod::kDualSimplex ||
         method == LpMethod::kPrimalSimplex);
  simplex_method_ = method;
  lp_settings_.method = method;
  applySettings();
}

void HighsLpRelaxation::setDefaultMethod(LpMethod method) {
  lp_settings_.method = method;
  applySettings();
}

// Path and performance only: primal simplex bound perturbation changes the
// iterates, not what an optimal answer means.
void HighsLpRelaxation::disablePrimalBoundPerturbation() {
  lp_object_.setOption("primal_simplex_bound_perturbation_multiplier", 0.0);
}

void HighsLpRelaxation::setSerialNodeLps() {
  lp_settings_.parallel = LpToggle::kOff;
  applySettings();
}

// The probe route: the complementarity probe's warm re-solves on the
// engine (off with bilevel_simplex_solver=highs).  Restore policy: every probe side
// starts from the engine checkpoint of the pass base, which is re-solved
// and re-taken before the next probe once sides were decided (rebase).  The measured-worse alternatives are in
// solver_options.md, Removed options.
bool HighsLpRelaxation::beersLpProbeEnabled() const {
  // Only an LP that routes probe solves carries the route: on any
  // other one (bilevel_simplex_solver=highs) the route's
  // mechanics -- the pre-sniff copy's extra warm solve, the probe hints --
  // must not change the native probe pass.  The probe's other LP copies
  // -- the pre-sniff copy (after its native warm solve) and the parallel
  // pass's side workers (each on its own thread, own LP, own engine)
  // -- route their probe solves like compl_probe_.lp; the Beers LP engines
  // share no mutable state.
  return lpsolver.simplexTakesHints(kLpHintComplProbe);
}

// Rebase mode only: on LPs with at least kProbeChainCappedRows rows, a
// forced side after an engine side that hit its iteration cap starts from
// that capped end state (as native's warm chain does) instead of the base
// checkpoint, when the base point violates one of the side's new bounds on
// a row or on a column nonbasic at the base.  From the base, such a side
// shifts the basic values by a dense B^-1 a_j and its pivots leave on rows
// through the dense part of B^-1 (dense rho, PRICE over the whole matrix);
// each capped side restored there pays that again, while from the capped
// state the leaving rows are sparse logicals (as on native's chained
// sides).  The base stays the start of the no-op sides: a base point that
// satisfies the new bounds is optimal at once, and a basic forced column
// leaves in about one pivot.  Pure chaining loses where the sides converge
// from the base.
constexpr int kProbeChainCappedRows = 10000;

bool HighsLpRelaxation::beersLpProbeCheckpoint() {
  probe_ckpt_ = false;
  if (!beers_lp_probe_context_ || !beersLpProbeEnabled()) return false;
  // A checkpoint held by the solver that answers the probe's hinted
  // re-solves (Highs::putRetainedIterate); a simplex solver without such a
  // route saves nothing and the probe chains warm as natively.
  const bool pair_model = mipsolver.mipdata_->integral_cols.empty() &&
                          mipsolver.mipdata_->numComplementarityPairs() > 0;
  probe_ckpt_ =
      lpsolver.putRetainedIterate(
          kLpHintComplProbe | (pair_model ? kLpHintBilevelPairTree : 0)) ==
      HighsStatus::kOk;
  if (!probe_ckpt_) return false;
  const bool base_optimal = currentLpStatus() == LpStatus::kOptimal &&
                            lpsolver.primalValuesValid();
  probe_last_capped_ = false;
  probe_base_x_ = false;
  if (probe_ckpt_ && base_optimal &&
      lpsolver.getNumRow() >= kProbeChainCappedRows) {
    LpBasis basis;
    getBasis(basis);
    if (basis.valid &&
        basis.col_status.size() == size_t(lpsolver.getNumCol())) {
      probe_base_col_ = colValues();
      probe_base_row_ = rowValues();
      probe_base_basic_.resize(basis.col_status.size());
      for (size_t j = 0; j < basis.col_status.size(); ++j)
        probe_base_basic_[j] = basis.col_status[j] == LpBasisStatus::kBasic;
      probe_base_x_ = true;
    }
  }
  return probe_ckpt_;
}

void HighsLpRelaxation::beersLpProbeAfterSolve(Status /*st*/) {
  if (!beers_lp_probe_context_) return;
  probe_last_capped_ = probe_base_x_ && last_probe_engine_ == 1 &&
                       currentLpStatus() == LpStatus::kIterationLimit;
}

void HighsLpRelaxation::beersLpProbeRestore(const HighsDomain* dom) {
  probe_last_chained_ = false;
  if (!probe_ckpt_) return;
  if (dom && probe_last_capped_ && probe_base_x_ &&
      probe_base_col_.size() == size_t(lpsolver.getNumCol()) &&
      probe_base_row_.size() == size_t(lpsolver.getNumRow())) {
    const double tol = mipsolver.mipdata_->feastol;
    bool chain = false;
    for (HighsInt c : dom->getChangedCols()) {
      if (c < 0 || size_t(c) >= probe_base_col_.size() ||
          probe_base_basic_[size_t(c)])
        continue;
      const double x = probe_base_col_[size_t(c)];
      if (x < dom->col_lower_[c] - tol || x > dom->col_upper_[c] + tol) {
        chain = true;
        break;
      }
    }
    if (!chain)
      for (HighsInt r : dom->getChangedRows()) {
        if (r < 0 || size_t(r) >= probe_base_row_.size()) continue;
        const double x = probe_base_row_[size_t(r)];
        if (x < dom->row_lower_[r] - tol || x > dom->row_upper_[r] + tol) {
          chain = true;
          break;
        }
      }
    if (chain) {
      probe_last_chained_ = true;
      return;
    }
  }
  if (!lpsolver.retainedIterateSaved()) {
    probe_ckpt_ = false;
    return;
  }
  lpsolver.getIterate();
}

LpSolveRequest HighsLpRelaxation::makeRequest(LpMethod method) const {
  LpSolveRequest request;
  request.method = method;
  // Per solve: the time the MIP has left (HiGHS adds its run clock, as the
  // cumulative time_limit this replaced did).
  // Clamped at 0 (stop at once), as the absolute limit it replaced was.
  request.time_limit = std::max(
      mipsolver.options_mip_->time_limit - mipsolver.timer_.read(), 0.0);
  request.objective_cutoff = objective_cutoff_;
  // A budgeted MIP (submip_lp_iteration_limit: a sub-MIP, or a PADM MIP
  // block) caps each simplex solve at the iterations it has left, so its
  // root LP and separation rounds stop at the budget too, not only at its
  // next limit check.
  if (mipsolver.submip_lp_iteration_limit !=
      std::numeric_limits<int64_t>::max()) {
    const int64_t left = std::max(
        int64_t{0}, mipsolver.submip_lp_iteration_limit -
                        int64_t(mipsolver.mipdata_->total_lp_iterations));
    request.iteration_limit =
        std::min<LpCount>(lp_settings_.iteration_limit, LpCount(left));
  }
  // The work deadline bounds simplex work only (an interior point solve
  // counts none).
  if (method == LpMethod::kDualSimplex || method == LpMethod::kPrimalSimplex)
    request.work_deadline = work_deadline_;
  return request;
}

const LpSolveResult& HighsLpRelaxation::solveLpWith(
    LpMethod method, uint32_t hints, bool trace,
    const std::atomic<bool>* interrupt) {
  LpSolveRequest request = makeRequest(method);
  request.hints = hints;
  if (interrupt) request.interrupt = interrupt;
  // Only solves of the actual pure-pair tree carry the engine's tree
  // hint; roots, probes and auxiliary solves do not.
  const bool pair_model = mipsolver.mipdata_->integral_cols.empty() &&
                          mipsolver.mipdata_->numComplementarityPairs() > 0;
  // The main MIP's root LP without a basis (its first solve after a model
  // load): the cold route (bilevel_node_lp_cold_solves), with the hint of
  // the model's tree nodes for the engine's settings.
  // A primal heuristic's own LP (setBeersLpHeuristicLp): the auxiliary
  // routes, cold or warm by whether the LP holds a basis.
  const bool heuristic_lp = beers_lp_heuristic_lp_ && !side_thread_mode_ &&
                            lpsolver.simplexTakesHints(kLpHintAuxiliary);
  const bool cold_solve =
      !heuristic_lp && (hints & kLpHintColdStart) != 0 &&
      mipsolver.options_mip_->bilevel_node_lp_cold_solves &&
      !side_thread_mode_ && !mipsolver.submip && !lpsolver.basisValid() &&
      lpsolver.simplexTakesHints(kLpHintColdStart);
  request.hints &= ~uint32_t(kLpHintColdStart);
  if (cold_solve)
    request.hints |= kLpHintColdStart | (pair_model ? kLpHintBilevelPairTree
                                                    : kLpHintMipTree);
  // The tree solves the pair-tree route does not cover: the nodes of a
  // tree with integer columns or without pairs and of every sub-MIP tree,
  // their separation, aging and conflict re-solves, and their
  // strong-branching trials: the integer-tree route.
  const bool mip_tree_solve =
      !side_thread_mode_ && !(pair_model && !mipsolver.submip) &&
      (tree_lp_trace_context_ || beers_lp_mip_tree_context_ ||
       beers_lp_sepa_context_ || beers_lp_trial_context_);
  // The node LPs of a heuristic search on its LP copy (the dive route):
  // the hint of the model's tree nodes with the dive marker.  The request keeps the search's work deadline; the
  // LP answers it within that budget.
  if (heuristic_lp) {
    request.hints |= kLpHintAuxiliary;
  } else if (cold_solve) {
    // (no other route hint)
  } else if (beers_lp_dive_context_ && !side_thread_mode_ &&
             lpsolver.simplexTakesHints(kLpHintDive)) {
    request.hints |= kLpHintDive | (pair_model && !mipsolver.submip
                                        ? kLpHintBilevelPairTree
                                        : kLpHintMipTree);
  } else if (mip_tree_solve && lpsolver.simplexTakesHints(kLpHintMipTree)) {
    request.hints |= kLpHintMipTree;
    if (beers_lp_trial_context_) request.hints |= kLpHintTrial;
  } else if (tree_lp_trace_context_ && !side_thread_mode_ && pair_model)
    request.hints |= kLpHintBilevelPairTree;
  // Node separation and aging re-solves of the tree search (the node's LP
  // with cut rows appended / deleted) run under the tree route.
  else if (beers_lp_sepa_context_ && !side_thread_mode_) {
    if (pair_model && !mipsolver.submip)
      request.hints |= kLpHintBilevelPairTree;
  }
  // A root LP that holds a basis: the cut loop's re-solves (rows appended
  // / deleted in place), the aging re-solves, the re-solves after root
  // bound tightening, and the first solve after a model load that starts
  // from a basis (a restarted root's, a sub-MIP root's from the parent
  // LP's basis); the engine starts from that basis.  The main
  // MIP's root of a pure-pair model carries the pair-tree hint with the
  // root hint; the root of a model with integer columns or without pairs
  // and every sub-MIP's root carry the integer-tree hint with it (the
  // workspace settings of those trees).
  else if (beers_lp_root_context_ && !side_thread_mode_ &&
           (pair_model && !mipsolver.submip
                ? true
                : lpsolver.simplexTakesHints(kLpHintMipTree)) &&
           lpsolver.basisValid() &&
           lpsolver.simplexTakesHints(kLpHintBilevelRoot)) {
    request.hints |= kLpHintBilevelRoot |
                     (pair_model && !mipsolver.submip ? kLpHintBilevelPairTree
                                                      : kLpHintMipTree);
  }
  // The complementarity probe's private LP copy: its first solve (the
  // pass base, from the basis the copy inherited) and each forced side,
  // bound edits since the previous solve (the release of the last side,
  // decided sides, the new force) under the probe's cutoff and iteration
  // cap.  Also the pre-sniff copy and the parallel pass's side workers
  // (setSideThreadMode copies, own LP and engine per thread), which
  // get the probe context too.
  else if (beers_lp_probe_context_ && beersLpProbeEnabled() &&
           lpsolver.basisValid()) {
    request.hints |= kLpHintComplProbe;
    if (pair_model) request.hints |= kLpHintBilevelPairTree;
  }
  LpSolveResult result;
  const bool probe_hinted = (request.hints & kLpHintComplProbe) != 0;
  if (trace)
    solveTraced(request, result);
  else
    lp_object_.solve(request, result);
  last_probe_engine_ = 0;
  if (probe_hinted) {
    switch (lp_object_.lastResult().route) {
      case LpSolveRoute::kSpecialised: last_probe_engine_ = 1; break;
      case LpSolveRoute::kUnanswered: last_probe_engine_ = -1; break;
      default: last_probe_engine_ = 2;  // routed, not engine-shaped (native)
    }
  }
  return lp_object_.lastResult();
}

// The MIP's simplex options every relaxation instance gets (and the SD root
// block's first LP); see the header.  The settings that have a
// neutral meaning (log output, seed, feasibility tolerances) are not written
// here: they reach every LP through LpSettings (relaxationSettings).
void HighsLpRelaxation::applyRelaxationTuning(Highs& lp,
                                              const HighsOptions& mo) {
  // Each option set from outside drops the simplex solver's retained
  // states first (BeersObjectLp::setOption).
  lp.dropSimplexRetainedStates();
  lp.setOptionValue("simplex_dual_edge_weight_strategy",
                    mo.simplex_dual_edge_weight_strategy);
  lp.dropSimplexRetainedStates();
  lp.setOptionValue("dual_simplex_cost_perturbation_multiplier",
                    mo.dual_simplex_cost_perturbation_multiplier);
  lp.dropSimplexRetainedStates();
  lp.setOptionValue("simplex_price_strategy", mo.simplex_price_strategy);
  lp.dropSimplexRetainedStates();
  lp.setOptionValue("simplex_update_limit", mo.simplex_update_limit);
  lp.dropSimplexRetainedStates();
  lp.setOptionValue("simplex_scale_strategy", mo.simplex_scale_strategy);
}

LpSettings HighsLpRelaxation::relaxationSettings(const HighsOptions& mo) {
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.random_seed = mo.random_seed;
  // Set primal feasibility tolerance for LP solves according to
  // mip_feasibility_tolerance, and smaller tolerance for dual
  // feasibility
  settings.primal_feasibility_tolerance = mo.mip_feasibility_tolerance;
  settings.dual_feasibility_tolerance = mo.mip_feasibility_tolerance * 0.1;
  return settings;
}

void HighsLpRelaxation::setUpSolver() {
  const HighsOptions& mo = *mipsolver.options_mip_;
  // Silent, the MIP's infinite bound, the engine's routes and the MIP's
  // simplex solver.
  lp_object_.setUpRouted(mo);
  // The barrier solver a basis-less root solve asks for (mip_lp_solver),
  // and the simplex tuning block.
  lp_object_.setBarrierSolver(kIpxString);
  applyRelaxationTuning(lpsolver, mo);
  if (lpsolver.simplexClass().lanes != kBeersSimplexLaneNone) {
    BeersSimplexClass cls = lpsolver.simplexClass();
    cls.nesting_level = int(mipsolver.submip_level);
    lpsolver.setSimplexClass(cls);
  }
}

void HighsLpRelaxation::setBeersLpHeuristicLp() {
  beers_lp_heuristic_lp_ = true;
  if (lpsolver.simplexClass().lanes != kBeersSimplexLaneNone) {
    BeersSimplexClass cls = lpsolver.simplexClass();
    cls.class_id = int32_t(LpRouteClass::kRounding);
    lpsolver.setSimplexClass(cls);
  }
}

void HighsLpRelaxation::keepModelFreeSides(HighsInt num, const HighsInt* cols,
                                           HighsInt from, double* lower,
                                           double* upper) {
  const HighsLp& model = *mipsolver.model_;
  const auto& pairs = model.bilevel_.pairs;
  const auto& row_pairs = model.bilevel_.row_pairs;
  if (domainBoundsExact_ || (pairs.empty() && row_pairs.empty())) return;
  // The rule holds until the first restart.  A restart's presolve starts
  // from the global domain's bounds, so its model has the derived bounds as
  // model bounds, and it may rely on any of them (remove a row as redundant
  // given a bound, tighten a neighbour).  From the first restart on, the LP
  // therefore uses the domain's bounds as they are.
  if (mipsolver.mipdata_->numRestarts > 0) return;
  if (pairRoleNumCol_ != model.num_col_ ||
      pairRoleNumPairs_ != pairs.size() ||
      pairRoleNumRowPairs_ != row_pairs.size()) {
    pairRoleNumCol_ = model.num_col_;
    pairRoleNumPairs_ = pairs.size();
    pairRoleNumRowPairs_ = row_pairs.size();
    pairRole_.assign(model.num_col_, kNotInPair);
    for (const auto& p : pairs)
      if (p.first >= 0 && p.first < model.num_col_)
        pairRole_[p.first] = kPairPrimal;
    // a dual role wins over a primal one
    for (const auto& p : pairs)
      if (p.second >= 0 && p.second < model.num_col_)
        pairRole_[p.second] = kPairDual;
    for (const auto& p : row_pairs)
      if (p.second >= 0 && p.second < model.num_col_)
        pairRole_[p.second] = kPairDual;
  }
  for (HighsInt k = 0; k < num; ++k) {
    const HighsInt col = cols ? cols[k] : from + k;
    if (col < 0 || col >= model.num_col_) continue;
    if (pairRole_[col] == kPairPrimal) continue;
    if (!(lower[k] < upper[k]) || !mipsolver.isColContinuous(col)) continue;
    const bool infU = model.col_upper_[col] >= kHighsInf;
    const bool infL = model.col_lower_[col] <= -kHighsInf;
    if (pairRole_[col] == kPairDual) {
      // every model-infinite side stays infinite
      if (infU) upper[k] = kHighsInf;
      if (infL) lower[k] = -kHighsInf;
    } else if (infU && infL) {
      // free in the model: with both sides derived, the upper one only
      // (see the header for why the upper side)
      if (upper[k] < kHighsInf && lower[k] > -kHighsInf) lower[k] = -kHighsInf;
    } else if (infU) {
      upper[k] = kHighsInf;
    } else if (infL) {
      lower[k] = -kHighsInf;
    }
  }
}

bool HighsLpRelaxation::passDomainBoundsExactly(const HighsDomain& domain) {
  const HighsInt n = mipsolver.numCol();
  const ModelView lp = getModelView();
  bool looser = false;
  for (HighsInt j = 0; j < n && !looser; ++j)
    looser = lp.col_lower[j] < domain.col_lower_[j] ||
             lp.col_upper[j] > domain.col_upper_[j];
  domainBoundsExact_ = true;
  if (looser)
    lpsolver.changeColsBounds(0, n - 1, domain.col_lower_.data(),
                              domain.col_upper_.data());
  return looser;
}

void HighsLpRelaxation::changeColBounds(HighsInt num, const HighsInt* cols,
                                        const double* lower,
                                        const double* upper) {
  boundEditLower_.assign(lower, lower + num);
  boundEditUpper_.assign(upper, upper + num);
  keepModelFreeSides(num, cols, 0, boundEditLower_.data(),
                        boundEditUpper_.data());
  lpsolver.changeColsBounds(num, cols, boundEditLower_.data(),
                            boundEditUpper_.data());
}

void HighsLpRelaxation::changeColBoundsRange(HighsInt from, HighsInt to,
                                             const double* lower,
                                             const double* upper) {
  if (to < from) return;
  const HighsInt num = to - from + 1;
  boundEditLower_.assign(lower, lower + num);
  boundEditUpper_.assign(upper, upper + num);
  keepModelFreeSides(num, nullptr, from, boundEditLower_.data(),
                        boundEditUpper_.data());
  lpsolver.changeColsBounds(from, to, boundEditLower_.data(),
                            boundEditUpper_.data());
}

bool HighsLpRelaxation::rowBoundsLocallyModified() const {
  // CONTRACT: row-active complementarity branching pins a model row's bounds
  // node-locally; a dual proof (Farkas / objective-bound) built from those
  // bounds is valid only inside that subtree -- using it globally silently
  // removes feasible regions.  Only the complementarity row pairs can be
  // pinned, so checking those rows suffices.  The baseline is the GLOBAL
  // DOMAIN's row bounds, not the model's: pair probing pins rows globally
  // (cutoff-conditional, like reduced-cost fixing), and proofs derived under
  // those pins are valid for the remaining search.
  // (rationale + observed regressions: docs/internal/misc.md)
  return rowBoundsLocallyModified(mipsolver.mipdata_->getDomain());
}

// Baseline-parameter variant: side-thread copies (parallel root-probe
// workers) compare
// against their thread-private pristine snapshot instead of the live global
// domain (whose row bounds the main thread mutates concurrently).
bool HighsLpRelaxation::rowBoundsLocallyModified(
    const HighsDomain& gdom) const {
  if (mipsolver.model_->bilevel_.row_pairs.empty()) return false;
  const ModelView lp = getModelView();
  for (const auto& pair : mipsolver.model_->bilevel_.row_pairs) {
    const HighsInt row = pair.first;
    if (row < 0 || row >= mipsolver.numRow() || row >= lp.num_row) continue;
    if (row >= (HighsInt)gdom.row_lower_.size()) continue;
    if (lp.row_lower[row] != gdom.row_lower_[row] ||
        lp.row_upper[row] != gdom.row_upper_[row])
      return true;
  }
  return false;
}

namespace {
// Per-process aggregation for BEERS_COUPLING_STATS.  Dumped by the destructor
// (one solver process == one instance), so we get a single summary line block
// per run without flooding stderr over millions of node LPs.
struct CouplingStatsAgg {
  std::mutex mu;
  std::vector<char> is_lambda;  // over LP structural columns
  bool lambda_built = false;
  bool active = false;
  int64_t total = 0;         // node LP solves counted
  int64_t with_coupling = 0; // solves with >=1 coupling cut row (k>=1)
  int64_t total_cut_rows = 0;
  int64_t coupling_pool = 0;   // coupling rows that are global pool cuts
  std::map<int, int64_t> khist;  // k_present -> #solves
  int max_k = 0;
  // ACTIVE (binding) coupling = the cut's slack is NONBASIC at the vertex, so
  // it puts a structural in the border pivot row (real Schur border).  A
  // present-but-slack coupling cut keeps the basis block-triangular (trivial
  // unit pivot) and does NOT count.  k_active is the true border width.
  int64_t with_coupling_active = 0;
  std::map<int, int64_t> khist_active;  // k_active -> #solves
  int max_k_active = 0;
  int64_t coupling_active_pool = 0;
  int64_t no_basis = 0;  // solves where basis was unavailable (k_active skipped)
  ~CouplingStatsAgg() {
    if (!active || total == 0) return;
    const double p0 = 100.0 * (double)(total - with_coupling) / (double)total;
    const double p1 = 100.0 * (double)with_coupling / (double)total;
    const double pa0 =
        100.0 * (double)(total - with_coupling_active) / (double)total;
    const double pa1 = 100.0 * (double)with_coupling_active / (double)total;
    std::fprintf(stderr, "\n[coupling-stats] node LP solves counted: %lld\n",
                 (long long)total);
    std::fprintf(stderr, "[coupling-stats] --- PRESENT (cut in LP) ---\n");
    std::fprintf(stderr,
                 "[coupling-stats]   k==0 (decoupled): %lld (%.2f%%)\n",
                 (long long)(total - with_coupling), p0);
    std::fprintf(stderr,
                 "[coupling-stats]   k>=1: %lld (%.2f%%)\n",
                 (long long)with_coupling, p1);
    std::fprintf(stderr,
                 "[coupling-stats]   coupling cut rows: pool=%lld;"
                 " total cut rows scanned=%lld\n",
                 (long long)coupling_pool, (long long)total_cut_rows);
    std::fprintf(stderr, "[coupling-stats]   k_present histogram (k:count):");
    for (const auto& kv : khist)
      std::fprintf(stderr, " %d:%lld", kv.first, (long long)kv.second);
    std::fprintf(stderr, "  (max k=%d)\n", max_k);
    std::fprintf(stderr,
                 "[coupling-stats] --- ACTIVE (binding, nonbasic slack ="
                 " true Schur border) ---\n");
    std::fprintf(stderr,
                 "[coupling-stats]   k_active==0 (basis decoupled): %lld"
                 " (%.2f%%)\n",
                 (long long)(total - with_coupling_active), pa0);
    std::fprintf(stderr,
                 "[coupling-stats]   k_active>=1: %lld (%.2f%%)\n",
                 (long long)with_coupling_active, pa1);
    std::fprintf(stderr,
                 "[coupling-stats]   active coupling rows: pool=%lld\n",
                 (long long)coupling_active_pool);
    std::fprintf(stderr, "[coupling-stats]   k_active histogram (k:count):");
    for (const auto& kv : khist_active)
      std::fprintf(stderr, " %d:%lld", kv.first, (long long)kv.second);
    std::fprintf(stderr, "  (max k_active=%d)\n", max_k_active);
    if (no_basis)
      std::fprintf(stderr,
                   "[coupling-stats]   (%lld solves had no valid basis;"
                   " k_active skipped there)\n",
                   (long long)no_basis);
  }
};
CouplingStatsAgg g_coupling_stats;
}  // namespace

void HighsLpRelaxation::recordCouplingStats() const {
  static const bool enabled = std::getenv("BEERS_COUPLING_STATS") != nullptr;
  if (!enabled) return;
  // Side-thread copies solve probe LPs, not real node bounds.
  if (side_thread_mode_) return;

  CouplingStatsAgg& S = g_coupling_stats;
  std::lock_guard<std::mutex> guard(S.mu);
  S.active = true;
  const HighsInt ncol = lpsolver.getNumCol();
  if (!S.lambda_built) {
    S.lambda_built = true;
    S.is_lambda.assign((size_t)ncol, 0);
    // .second is the lambda (dual) column for BOTH pair kinds; row pairs'
    // .first is a row, not a column, so only .second is taken.  These indices
    // live in the LP-relaxation column space (see rowBoundsLocallyModified).
    for (const auto& p : mipsolver.model_->bilevel_.pairs)
      if (p.second >= 0 && p.second < ncol) S.is_lambda[p.second] = 1;
    for (const auto& p : mipsolver.model_->bilevel_.row_pairs)
      if (p.second >= 0 && p.second < ncol) S.is_lambda[p.second] = 1;
  }

  // Basis row status distinguishes a binding cut (nonbasic slack -> real Schur
  // border) from a present-but-slack one (basic slack -> basis stays
  // block-triangular).  row_status[r] aligns 1:1 with lprows[r].
  const bool have_basis =
      lpsolver.basisValid() && lpsolver.getNumRow() == (HighsInt)lprows.size();
  if (!have_basis) ++S.no_basis;

  int k = 0;         // present coupling cut rows
  int k_active = 0;  // binding coupling cut rows (nonbasic slack)
  const HighsInt nrows = (HighsInt)lprows.size();
  for (HighsInt r = 0; r < nrows; ++r) {
    const LpRow::Origin origin = lprows[r].origin;
    // Base KKT model rows are within-block by construction (primal rows touch
    // only x/y/slacks, stationarity rows only lambda); default lazy-SD (mapped
    // template) adds no carrier model rows.  Only cut rows can couple.
    if (origin == LpRow::Origin::kModel) continue;
    ++S.total_cut_rows;
    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    getRow(r, len, inds, vals);
    bool hasL = false, hasP = false;
    for (HighsInt t = 0; t < len; ++t) {
      const HighsInt c = inds[t];
      if (c >= 0 && c < ncol && S.is_lambda[c])
        hasL = true;
      else
        hasP = true;
      if (hasL && hasP) break;
    }
    if (hasL && hasP) {
      ++k;
      ++S.coupling_pool;
      // Binding iff the row's slack is nonbasic at the vertex.
      const bool binding =
          have_basis && rowBasisStatus(r) != LpBasisStatus::kBasic;
      if (binding) {
        ++k_active;
        ++S.coupling_active_pool;
      }
    }
  }
  ++S.total;
  if (k > 0) ++S.with_coupling;
  ++S.khist[k];
  if (k > S.max_k) S.max_k = k;
  if (have_basis) {
    if (k_active > 0) ++S.with_coupling_active;
    ++S.khist_active[k_active];
    if (k_active > S.max_k_active) S.max_k_active = k_active;
  }
}

LpReturn HighsLpRelaxation::solveTraced(const LpSolveRequest& request,
                                        LpSolveResult& result) {
  return lp_object_.solve(request, result);
}

// sum_i x_i c_i as resolveLp always took it (a HighsCDouble from 0 over
// the columns in order), over the nonzero-cost columns only (on the
// KKT models most columns are dual columns without cost, and the sum is
// a serial dependency chain).  Skipping a term x_i * 0 = +-0 (x_i finite)
// leaves the sum unchanged bit for bit while its high part is finite:
// two_sum(+-0, hi) returns hi (never -0: it starts at +0, and +0 + -0 is
// +0) with error +0, and lo + (+0) == lo (lo is never -0 either).  A non-
// finite value, or a non-finite result (an overflow is absorbing), takes
// the full sum instead.
HighsCDouble HighsLpRelaxation::lpObjectiveSum(
    const std::vector<double>& col_value) {
  const HighsInt num_col = mipsolver.numCol();
  const double* cost = mipsolver.colCost();
  if (objCostCopy_.size() != size_t(num_col) ||
      (num_col > 0 && std::memcmp(objCostCopy_.data(), cost,
                                  sizeof(double) * size_t(num_col)) != 0)) {
    objCostCopy_.assign(cost, cost + num_col);
    objNonzeroCols_.clear();
    for (HighsInt i = 0; i != num_col; ++i)
      if (!(cost[i] == 0.0)) objNonzeroCols_.push_back(i);
  }
  const double* x = col_value.data();
  bool finite = true;
  for (HighsInt i = 0; i != num_col; ++i) finite &= (x[i] - x[i] == 0.0);
  HighsCDouble sum = 0;
  if (finite) {
    for (HighsInt i : objNonzeroCols_) sum += static_cast<HighsCDouble>(x[i]) * cost[i];
    if (std::isfinite(double(sum))) return sum;
    sum = 0;
  }
  for (HighsInt i = 0; i != num_col; ++i) sum += static_cast<HighsCDouble>(x[i]) * cost[i];
  return sum;
}

void HighsLpRelaxation::setPresolve(bool on) {
  lp_settings_.presolve = on ? LpToggle::kOn : LpToggle::kOff;
  applySettings();
}
