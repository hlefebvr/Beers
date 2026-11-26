/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsLpRelaxation.h"
#include "beers/core/det_effort.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <functional>
#include <memory>
#include <thread>

#include "beers/data/env_flag.hpp"
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <set>

#include "lp_data/HighsSolve.h"  // For useIpm()
#include "simplex/SimplexConst.h"
#include "beers/lp_iface/HighsLpBackend.h"
#include "beers/lp_iface/LpRequestDump.h"
#include "parallel/HighsParallel.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsDomain.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"
#include "mip/HighsPseudocost.h"
#include "mip/MipTimer.h"
#include "util/HighsCDouble.h"
#include "util/HighsHash.h"

// The MIP layer indexes the LP with HighsInt and hands its index arrays to
// the interface unconverted.
static_assert(std::is_same<LpIndex, HighsInt>::value,
              "HighsLpRelaxation passes HighsInt index arrays as LpIndex");

void HighsLpRelaxation::setProfiling(HighsProfiling* profiling) {
  assert(profiling);
  // Highs::optimizeLp needs a profiling target.
  lpsolver.setProfiling(profiling);
}

void HighsLpRelaxation::setSingleThreadedProfiling(HighsProfiling* profiling) {
  lpsolver.initializeSingleThreadedProfiling(profiling);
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
  HighsLpBackend::fromHighsLp(lpsolver.getLp(), model);
  HighsLpBackend::toHighsLp(std::move(model), lp);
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

void HighsLpRelaxation::getBasisStatuses(
    std::vector<LpBasisStatus>& col_status,
    std::vector<LpBasisStatus>& row_status) const {
  // The statuses the simplex solver's retained state holds, in the
  // tree's form (BeersSimplexSolver::ownBasisForm)
  if (lpsolver.getSimplexOwnBasis(&status_scratch_, false)) {
    col_status = status_scratch_.col_status;
    row_status = status_scratch_.row_status;
    return;
  }
  const HighsInt num_col = lpsolver.getNumCol();
  const HighsInt num_row = lpsolver.getNumRow();
  const HighsBasis& basis = lpsolver.getBasis();
  col_status.resize(num_col);
  row_status.resize(num_row);
  for (HighsInt col = 0; col < num_col; col++)
    col_status[col] = static_cast<LpBasisStatus>(basis.col_status[col]);
  for (HighsInt row = 0; row < num_row; row++)
    row_status[row] = static_cast<LpBasisStatus>(basis.row_status[row]);
}

namespace {
// The LpBasis payload of a simplex solver's basis tag, and back.
void setPayload(const BeersSimplexStartTag& tag, LpBasis& basis) {
  basis.payload_backend = LpBackendKind(tag.kind);
  basis.payload_tags[0] = tag.tags[0];
  basis.payload_tags[1] = tag.tags[1];
}
BeersSimplexStartTag payloadTag(const LpBasis& basis) {
  BeersSimplexStartTag tag;
  if (basis.payload_backend != LpBackendKind::kNone) {
    tag.kind = int32_t(basis.payload_backend);
    tag.tags[0] = basis.payload_tags[0];
    tag.tags[1] = basis.payload_tags[1];
  }
  return tag;
}
// A start tag with the caller's holder slot (moved in and back by the
// simplex solver, never copied).
BeersSimplexStartTag startTag(const LpStartTag& tag) {
  BeersSimplexStartTag out;
  out.kind = int32_t(tag.backend);
  out.tags[0] = tag.tags[0];
  out.tags[1] = tag.tags[1];
  out.holder = const_cast<std::shared_ptr<void>*>(&tag.holder);
  return out;
}
LpReturn lpReturn(const HighsStatus status) {
  if (status == HighsStatus::kOk) return LpReturn::kOk;
  if (status == HighsStatus::kWarning) return LpReturn::kWarning;
  return LpReturn::kError;
}
// The dense row of a sparse query, with no nonzeros listed.
void prepareDense(const HighsInt dim, LpSparseVector& v) {
  if (v.dim != dim || static_cast<HighsInt>(v.array.size()) != dim)
    v.setup(dim);
  else
    v.clear();
}
// An HVector's listed nonzeros, in their order.
void copySparse(const HVector& from, const HighsInt dim, const double sign,
                LpSparseVector& to) {
  prepareDense(dim, to);
  for (HighsInt k = 0; k < from.count; k++) {
    const HighsInt i = from.index[k];
    to.index[k] = i;
    to.array[i] = sign * from.array[i];
  }
  to.count = from.count;
}
}  // namespace

void HighsLpRelaxation::getBasis(LpBasis& basis) const {
  // While the simplex solver's retained state holds the basis, in the
  // form the tree keeps (BeersSimplexSolver::ownBasisForm): no HighsBasis
  if (lpsolver.getSimplexOwnBasis(&basis)) return;
  const HighsBasis& from = lpsolver.getBasis();
  basis.valid = from.valid;
  basis.exact = !from.alien;
  basis.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); j++)
    basis.col_status[j] = static_cast<LpBasisStatus>(from.col_status[j]);
  basis.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); i++)
    basis.row_status[i] = static_cast<LpBasisStatus>(from.row_status[i]);
  basis.payload_backend = LpBackendKind::kNone;
  basis.payload_values.clear();
  basis.payload_tags[0] = basis.payload_tags[1] = -1;
  // The tag the simplex solver knows the basis by (its retained state):
  // the payload a later setBasis hands back
  BeersSimplexStartTag tag;
  bool held = false;
  if (const_cast<Highs&>(lpsolver).getBasisTag(tag, held) && tag.kind != 0)
    setPayload(tag, basis);
}

void HighsLpRelaxation::getBasis(HighsBasis& basis) const {
  const HighsBasis& from = lpsolver.getBasis();
  basis.valid = from.valid;
  basis.alien = from.alien;
  basis.was_alien = from.alien;
  basis.col_status = from.col_status;
  basis.row_status = from.row_status;
  // A valid HiGHS basis is always "useful" (Highs::setBasis and the solves
  // set both).
  basis.useful = basis.valid;
  // (read as the basis is handed out: the simplex solver may remember the
  // state it came from)
  BeersSimplexStartTag tag;
  bool held = false;
  const_cast<Highs&>(lpsolver).getBasisTag(tag, held);
}

LpReturn HighsLpRelaxation::setBasis(const LpBasis& basis) {
  // The tree's basis as it is, to a simplex solver whose own form it is
  bool done = false;
  const HighsStatus own = lpsolver.setSimplexOwnBasis(&basis, done);
  if (done) return lpReturn(own);
  // A member scratch keeps its capacity, so installing a stored basis (once
  // per backtrack) allocates nothing; Highs::setBasis copies it in.
  HighsBasis& to = basis_scratch_;
  to.valid = basis.valid;
  to.alien = !basis.exact;
  // was_alien only feeds a debug assertion in HEkk::setBasis; an exact
  // basis from getBasis() after a solve has was_alien = false.
  to.was_alien = !basis.exact;
  to.col_status.resize(basis.col_status.size());
  for (size_t j = 0; j < basis.col_status.size(); j++)
    to.col_status[j] = static_cast<HighsBasisStatus>(basis.col_status[j]);
  to.row_status.resize(basis.row_status.size());
  for (size_t i = 0; i < basis.row_status.size(); i++)
    to.row_status[i] = static_cast<HighsBasisStatus>(basis.row_status[i]);
  return lpReturn(lpsolver.setBasis(to, payloadTag(basis)));
}

LpReturn HighsLpRelaxation::setBasis(const HighsBasis& basis) {
  LpBasis lp_basis;
  toLpBasis(basis, lp_basis);
  return setBasis(lp_basis);
}

void HighsLpRelaxation::keepStart(LpStartTag& tag) {
  BeersSimplexStartTag start = startTag(tag);
  lpsolver.keepSimplexStart(start);
}

void HighsLpRelaxation::releaseStart(const LpStartTag& tag) {
  lpsolver.releaseSimplexStart(startTag(tag));
}

void HighsLpRelaxation::preferStart(const LpStartTag& tag) {
  lpsolver.preferSimplexStart(startTag(tag));
}

double HighsLpRelaxation::lastLpObjective() const {
  // The simplex solver's own report of its answer, when it holds one
  double value = 0;
  if (lpsolver.simplexAnswerObjective(value)) return value;
  // An LP without columns (kModelEmpty): the offset, as fillResult reports.
  if (lpsolver.getModelStatus() == HighsModelStatus::kModelEmpty)
    return lpsolver.getLp().offset_;
  return lpsolver.getInfo().objective_function_value;
}

LpReturn HighsLpRelaxation::basisInverseRow(HighsInt position,
                                            LpSparseVector& row) {
  const HighsInt num_row = lpsolver.getNumRow();
  if (!lpsolver.hasInvert() || position < 0 || position >= num_row) {
    prepareDense(num_row, row);
    return LpReturn::kError;
  }
  if (hvector_scratch_.size != num_row) hvector_scratch_.setup(num_row);
  const HighsStatus status =
      lpsolver.getBasisInverseRowSparse(position, hvector_scratch_);
  copySparse(hvector_scratch_, num_row, 1.0, row);
  return lpReturn(status);
}

LpReturn HighsLpRelaxation::basisInverseRowDense(HighsInt position,
                                                 double* row) {
  if (row == nullptr) return LpReturn::kError;
  return lpReturn(lpsolver.getBasisInverseRow(position, row, nullptr, nullptr));
}

LpReturn HighsLpRelaxation::tableauRow(HighsInt position, LpSparseVector& row,
                                       const LpSparseVector* binv_row) {
  const HighsInt num_col = lpsolver.getNumCol();
  // Cleared first, so an error leaves an empty vector.  On success
  // getReducedRow overwrites every entry of the dense row and lists the
  // nonzeros in column order.
  prepareDense(num_col, row);
  // getReducedRow reads binv_row densely over num_row entries.
  const HighsInt num_row = lpsolver.getNumRow();
  if (binv_row != nullptr &&
      (binv_row->dim != num_row ||
       static_cast<HighsInt>(binv_row->array.size()) != num_row))
    return LpReturn::kError;
  const double* binv = binv_row ? binv_row->array.data() : nullptr;
  HighsInt count = 0;
  const HighsStatus status = lpsolver.getReducedRow(
      position, row.array.data(), &count, row.index.data(), binv);
  row.count = count;
  return lpReturn(status);
}

LpReturn HighsLpRelaxation::tableauRowDense(HighsInt position, double* row,
                                            const double* binv_row) {
  if (row == nullptr) return LpReturn::kError;
  return lpReturn(
      lpsolver.getReducedRow(position, row, nullptr, nullptr, binv_row));
}

void HighsLpRelaxation::toLpBasis(const HighsBasis& from, LpBasis& to) {
  HighsLpBackend::fromHighsBasis(from, to);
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

void HighsLpRelaxation::applySettings() {
  // The sticky settings as options of the solver object (the request's
  // per-solve fields go in around each solve: applyRequest).
  const LpSettings& settings = lp_settings_;
  auto toggle = [](LpToggle t) {
    return t == LpToggle::kOn ? kHighsOnString : kHighsOffString;
  };
  if (settings.primal_feasibility_tolerance >= 0)
    lpsolver.setOptionValue("primal_feasibility_tolerance",
                            settings.primal_feasibility_tolerance);
  if (settings.dual_feasibility_tolerance >= 0)
    lpsolver.setOptionValue("dual_feasibility_tolerance",
                            settings.dual_feasibility_tolerance);
  if (settings.random_seed >= 0)
    lpsolver.setOptionValue("random_seed", HighsInt{settings.random_seed});
  if (settings.output != LpToggle::kDefault)
    lpsolver.setOptionValue("output_flag", settings.output == LpToggle::kOn);
  if (settings.presolve != LpToggle::kDefault)
    lpsolver.setOptionValue("presolve", toggle(settings.presolve));
  if (settings.parallel != LpToggle::kDefault)
    lpsolver.setOptionValue("parallel", toggle(settings.parallel));
  if (settings.iteration_limit >= 0)
    lpsolver.setOptionValue(
        "simplex_iteration_limit",
        settings.iteration_limit >= kLpCountInf
            ? kHighsIInf
            : static_cast<HighsInt>(std::min<LpCount>(settings.iteration_limit,
                                                      kHighsIInf)));
  switch (settings.method) {
    case LpMethod::kDefault:
      break;
    case LpMethod::kDualSimplex:
      lpsolver.setOptionValue("solver", kSimplexString);
      lpsolver.setOptionValue("simplex_strategy",
                              HighsInt{kSimplexStrategyDual});
      break;
    case LpMethod::kPrimalSimplex:
      lpsolver.setOptionValue("solver", kSimplexString);
      lpsolver.setOptionValue("simplex_strategy",
                              HighsInt{kSimplexStrategyPrimal});
      break;
    case LpMethod::kBarrier:
      lpsolver.setOptionValue("solver", barrier_solver_);
      break;
    case LpMethod::kFirstOrder:
      lpsolver.setOptionValue("solver", kPdlpString);
      break;
  }
}

void HighsLpRelaxation::setPresolve(bool on) {
  lp_settings_.presolve = on ? LpToggle::kOn : LpToggle::kOff;
  applySettings();
}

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
  // (an option set from outside: the simplex solver's retained states go)
  lpsolver.dropSimplexRetainedStates();
  lpsolver.setOptionValue("primal_simplex_bound_perturbation_multiplier", 0.0);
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
  // Only a backend that routes probe solves carries the route: on any
  // other one (bilevel_simplex_solver=highs) the route's
  // mechanics -- the pre-sniff copy's extra warm solve, the probe hints --
  // must not change the native probe pass.  The probe's other LP copies
  // -- the pre-sniff copy (after its native warm solve) and the parallel
  // pass's side workers (each on its own thread, own backend, own engine)
  // -- route their probe solves like complprobelp; the Beers LP engines share
  // no mutable state.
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
  // re-solves (LpSolverInterface::saveIterateForHints); a backend without
  // such a route saves nothing and the probe chains warm as natively.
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
  // Only solves of the actual pure-pair tree carry the node engine's tree
  // hint; roots, probes and auxiliary solves do not.
  const bool pair_model = mipsolver.mipdata_->integral_cols.empty() &&
                          mipsolver.mipdata_->numComplementarityPairs() > 0;
  // The main MIP's root LP without a basis (its first solve after a model
  // load): the cold route (bilevel_node_lp_cold_solves), with the hint of
  // the model's tree nodes for the engine's settings.
  // A primal heuristic's own LP (setBeersLpHeuristicLp): the auxiliary
  // routes, cold or warm by whether the LP holds a basis.
  const bool heuristic_lp =
      beers_lp_heuristic_lp_ && !side_thread_mode_ &&
      mipsolver.options_mip_->bilevel_node_lp_heuristic_lps &&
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
  // strong-branching trials (bilevel_node_lp_mip_trees).
  const bool mip_tree_solve =
      !side_thread_mode_ && !(pair_model && !mipsolver.submip) &&
      (tree_lp_trace_context_ || beers_lp_mip_tree_context_ ||
       beers_lp_sepa_context_ || beers_lp_trial_context_);
  // The node LPs of a heuristic search on its LP copy
  // (bilevel_node_lp_dives): the hint of the model's tree nodes with the
  // dive marker.  The request keeps the search's work deadline; the
  // backend answers it within that budget.
  if (heuristic_lp) {
    request.hints |= kLpHintAuxiliary;
  } else if (cold_solve) {
    // (no other route hint)
  } else if (beers_lp_dive_context_ && !side_thread_mode_ &&
      mipsolver.options_mip_->bilevel_node_lp_dives &&
      lpsolver.simplexTakesHints(kLpHintDive)) {
    request.hints |= kLpHintDive | (pair_model && !mipsolver.submip
                                        ? kLpHintBilevelPairTree
                                        : kLpHintMipTree);
  } else if (mip_tree_solve &&
             mipsolver.options_mip_->bilevel_node_lp_mip_trees &&
             lpsolver.simplexTakesHints(kLpHintMipTree)) {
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
  // workspace settings of those trees), where the integer-tree route is on.
  else if (beers_lp_root_context_ && !side_thread_mode_ &&
           mipsolver.options_mip_->bilevel_node_lp_root_resolves &&
           (pair_model && !mipsolver.submip
                ? true
                : mipsolver.options_mip_->bilevel_node_lp_mip_trees &&
                      lpsolver.simplexTakesHints(kLpHintMipTree)) &&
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
  // (setSideThreadMode copies, own backend and engine per thread), which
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
    solveRequest(request, result);
  last_probe_engine_ = 0;
  if (probe_hinted) {
    switch (last_result_.route) {
      case LpSolveRoute::kSpecialised: last_probe_engine_ = 1; break;
      case LpSolveRoute::kDeclined: last_probe_engine_ = -1; break;
      default: last_probe_engine_ = 2;  // routed, not engine-shaped (native)
    }
  }
  return last_result_;
}

bool HighsLpRelaxation::faceCanonicalPoint(const std::vector<double>& cost,
                                           double dtol,
                                           std::vector<double>& out,
                                           FaceCanonStats& stats,
                                           HighsInt depth) {
  ++stats.calls;
  const LpSolveResult& r = last_result_;
  if (r.status != LpStatus::kOptimal || !lpsolver.primalValuesValid() ||
      !lpsolver.dualValuesValid() || !lpsolver.basisValid()) {
    ++stats.fail_status;
    return false;
  }
  const auto t0 = std::chrono::steady_clock::now();
  const HighsInt ncol = lpsolver.getNumCol(), nrow = lpsolver.getNumRow();
  if ((HighsInt)cost.size() != ncol) return false;
  const std::vector<double>& x = colValues();
  const std::vector<double>& cd = colDuals();
  const std::vector<double>& rv = rowValues();
  const std::vector<double>& rd = rowDuals();
  const HighsInt nmodelcol = mipsolver.numCol();
  const ModelView m = getModelView();

  // Face bounds: the node LP's bounds, with every column of nonzero reduced
  // cost (and every integer column) fixed at its value and every row of
  // nonzero dual fixed at its activity.
  std::vector<double>& cl = face_col_lower_;
  std::vector<double>& cu = face_col_upper_;
  std::vector<double>& rl = face_row_lower_;
  std::vector<double>& ru = face_row_upper_;
  cl.assign(m.col_lower, m.col_lower + ncol);
  cu.assign(m.col_upper, m.col_upper + ncol);
  rl.assign(m.row_lower, m.row_lower + nrow);
  ru.assign(m.row_upper, m.row_upper + nrow);
  double obj0 = 0.0;
  // dd_nonbasic is printed by BEERS_FACE_CANON_STATS only: the per-column
  // basis-status query runs only then.
  const bool count_dd = faceLaneEnv().stats;
  for (HighsInt j = 0; j < ncol; ++j) {
    obj0 += m.col_cost[j] * x[j];
    const bool fix = std::fabs(cd[j]) > dtol ||
                     (j < nmodelcol && mipsolver.isColIntegral(j));
    if (fix && cl[j] < cu[j]) {
      const double v = std::max(cl[j], std::min(cu[j], x[j]));
      cl[j] = v;
      cu[j] = v;
    } else if (count_dd && !fix && cl[j] < cu[j] &&
               colBasisStatus(j) != LpBasisStatus::kBasic) {
      ++stats.dd_nonbasic;  // dual-degenerate nonbasic: the face extends here
    }
  }
  for (HighsInt i = 0; i < nrow; ++i) {
    if (!(std::fabs(rd[i]) > dtol)) continue;
    const double v = std::max(rl[i], std::min(ru[i], rv[i]));
    rl[i] = v;
    ru[i] = v;
  }
  const bool lane_stats = faceLaneEnv().stats;
  if (lane_stats) {
    // Lane anatomy: path delta (node bounds that moved since the previous
    // call) and fix-status flips of columns / rows.
    const bool have = face_prev_lo_.size() == (size_t)ncol &&
                      face_prev_rfix_.size() == (size_t)nrow;
    face_prev_lo_.resize(ncol);
    face_prev_up_.resize(ncol);
    face_prev_fix_.resize(ncol);
    face_prev_rfix_.resize(nrow);
    for (HighsInt j = 0; j < ncol; ++j) {
      const uint8_t f = cl[j] == cu[j] && m.col_lower[j] < m.col_upper[j];
      if (have) {
        stats.path_cols += m.col_lower[j] != face_prev_lo_[j] ||
                           m.col_upper[j] != face_prev_up_[j];
        stats.fix_flips += f != face_prev_fix_[j];
      }
      face_prev_lo_[j] = m.col_lower[j];
      face_prev_up_[j] = m.col_upper[j];
      face_prev_fix_[j] = f;
    }
    for (HighsInt i = 0; i < nrow; ++i) {
      const uint8_t f = std::fabs(rd[i]) > dtol;
      if (have) stats.row_fix_flips += f != face_prev_rfix_[i];
      face_prev_rfix_[i] = f;
    }
    stats.t_bounds += std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - t0)
                          .count();
  }

  // Persistent face LP on the interface (the node engine the options
  // select, createRoutedLpSolver): rebuilt from the node LP (with the node
  // basis as its start) only when the LP's rows change or its previous solve was not Optimal; otherwise only the
  // bounds that moved are sent and the previous face optimum's basis --
  // dual feasible for the unchanged cost on every column it kept fixed --
  // starts the solve.
  if (!face_lp_) {
    std::unique_ptr<LpSolverInterface> lane =
        createRoutedLpSolver(*mipsolver.options_mip_);
    if (!lane) {
      ++stats.fail_status;
      return false;
    }
    LpSettings settings;
    settings.output = LpToggle::kOff;
    settings.presolve = LpToggle::kOff;
    settings.threads = LpThreads::kSerial;
    settings.iteration_limit = 20000;
    settings.random_seed = 0;
    if (lane->configure(settings) == LpReturn::kError) {
      ++stats.fail_status;
      return false;
    }
    face_lp_ = std::move(lane);
  }
  return faceCanonicalLane(cost, obj0, m.col_cost, out, stats, t0, depth);
}

const HighsLpRelaxation::FaceLaneEnv& HighsLpRelaxation::faceLaneEnv() {
  static const FaceLaneEnv env = [] {
    FaceLaneEnv f;
    f.stats = std::getenv("BEERS_FACE_CANON_STATS") != nullptr;
    f.iteration_limit = (LpCount)std::max(
        0, ::beers::util::beers_env_integer(
               "BEERS_FACE_CANON_ITERS", (int)f.iteration_limit));
    return f;
  }();
  return env;
}

// A face solve whose node is not one level below the previous face solve's
// node: a backtrack or a queue pop.
bool HighsLpRelaxation::faceJump(HighsInt depth) const {
  return depth >= 0 && face_prev_depth_ >= 0 && depth != face_prev_depth_ + 1;
}

// A dive whose face moved as much as after a jump: bound edits on more than
// a quarter of the columns and rows, the cleanup lane's own full-edit
// threshold.
bool HighsLpRelaxation::faceMoved(HighsInt num_edits, HighsInt ncol,
                                  HighsInt nrow) {
  return 4 * (int64_t)num_edits > (int64_t)ncol + nrow;
}

// The face LP solve of faceCanonicalPoint: the face bounds already sit in
// face_col_lower_ / ... ; the lane LP receives only the entries that changed
// since its previous solve, or the whole LP on a rebuild with the node basis
// as its start.  Every solve carries the MIP's remaining time and, when this
// relaxation has one, its remaining work deadline; kLpHintBilevelCleanup
// lets a backend with a resident cleanup solver answer it (the HiGHS
// backend's Beers LP lane: sparse beers::lp::Edits, native fallback inside the
// adapter); bilevel_node_lp_face_lane=off drops the hint.
bool HighsLpRelaxation::faceCanonicalLane(
    const std::vector<double>& cost, double obj0, const double* model_cost,
    std::vector<double>& out, FaceCanonStats& stats,
    std::chrono::steady_clock::time_point t0, HighsInt depth) {
  LpSolverInterface& L = *face_lp_;
  const HighsInt ncol = lpsolver.getNumCol(), nrow = lpsolver.getNumRow();
  const std::vector<double>& cl = face_col_lower_;
  const std::vector<double>& cu = face_col_upper_;
  const std::vector<double>& rl = face_row_lower_;
  const std::vector<double>& ru = face_row_upper_;
  // A cut row is identified by its pool slot and the slot's occupancy
  // generation (a recycled slot holds another cut); model rows change only
  // at a restart.
  auto slotGeneration = [&](const LpRow& lr) -> uint32_t {
    return lr.origin == LpRow::Origin::kCutPool
               ? mipsolver.mipdata_->cutpools[lr.cutpoolindex]
                     .getSlotGeneration(lr.index)
               : 0;
  };
  bool rebuild = L.numCols() != ncol || L.numRows() != nrow ||
                 face_sig_rows_.size() != (size_t)nrow ||
                 face_sig_gen_.size() != (size_t)nrow ||
                 face_sig_restarts_ != mipsolver.mipdata_->numRestarts ||
                 face_sig_nnz_ != (int64_t)lpsolver.getNumNz() ||
                 L.lastResult().status != LpStatus::kOptimal;
  if (!rebuild)
    for (HighsInt i = 0; i < nrow; ++i) {
      const LpRow& lr = lprows[i];
      const auto& sg = face_sig_rows_[i];
      if (sg.first != (lr.origin == LpRow::Origin::kModel ? lr.index
                                                          : -1 - lr.index) ||
          sg.second != lr.cutpoolindex ||
          face_sig_gen_[i] != slotGeneration(lr)) {
        rebuild = true;
        break;
      }
    }
  const bool lane_stats = faceLaneEnv().stats;
  const auto te0 = lane_stats ? std::chrono::steady_clock::now() : t0;
  bool ready = false;
  HighsInt num_edits = 0;  // bound edits sent on a warm call
  // The relaxation's first face solve (the auto selector's) runs cold, from
  // the slack basis: from the node basis, dual simplex faces every
  // dual-degenerate nonbasic of the optimal face with the face objective's
  // wrong signs, which a cold start avoids.  Later rebuilds keep the node
  // basis.
  const bool first_face_solve = face_prev_depth_ < 0 && rebuild;
  face_prev_basis_.valid = false;
  if (rebuild) {
    ++stats.rebuilds;
    HighsLp hlp;
    exportLp(hlp);
    hlp.col_cost_ = cost;
    hlp.offset_ = 0.0;
    hlp.col_lower_ = cl;
    hlp.col_upper_ = cu;
    hlp.row_lower_ = rl;
    hlp.row_upper_ = ru;
    face_sig_rows_.resize(nrow);
    face_sig_gen_.resize(nrow);
    for (HighsInt i = 0; i < nrow; ++i) {
      face_sig_rows_[i] = {lprows[i].origin == LpRow::Origin::kModel
                               ? lprows[i].index
                               : -1 - lprows[i].index,
                           lprows[i].cutpoolindex};
      face_sig_gen_[i] = slotGeneration(lprows[i]);
    }
    face_sig_restarts_ = mipsolver.mipdata_->numRestarts;
    face_sig_nnz_ = (int64_t)lpsolver.getNumNz();
    if (HighsLpBackend::loadHighsLpInto(L, std::move(hlp)) != LpReturn::kError) {
      if (first_face_solve) {
        ready = L.clearSolverState() != LpReturn::kError;  // cold, see below
      } else {
        LpBasis lb;
        getBasis(lb);
        ready = L.setBasis(lb) != LpReturn::kError;
      }
    }
  } else {
    // Sparse diff against the lane LP's current bounds: both passes first,
    // so the start rule below knows the edit count before anything is sent.
    ready = true;
    for (int pass = 0; pass < 2; ++pass) {
      const HighsInt dim = pass == 0 ? ncol : nrow;
      const double* lo0 = pass == 0 ? L.colLowerData() : L.rowLowerData();
      const double* up0 = pass == 0 ? L.colUpperData() : L.rowUpperData();
      const std::vector<double>& lo = pass == 0 ? cl : rl;
      const std::vector<double>& up = pass == 0 ? cu : ru;
      std::vector<LpIndex>& ix = pass == 0 ? face_edit_index_ : face_redit_index_;
      std::vector<double>& el = pass == 0 ? face_edit_lower_ : face_redit_lower_;
      std::vector<double>& eu = pass == 0 ? face_edit_upper_ : face_redit_upper_;
      ix.clear();
      el.clear();
      eu.clear();
      for (HighsInt k = 0; k < dim; ++k)
        if (lo[k] != lo0[k] || up[k] != up0[k]) {
          ix.push_back((LpIndex)k);
          el.push_back(lo[k]);
          eu.push_back(up[k]);
        }
    }
    num_edits = (HighsInt)(face_edit_index_.size() + face_redit_index_.size());
    stats.edit_cols += (long long)face_edit_index_.size();
    stats.edit_rows += (long long)face_redit_index_.size();
    // The previous face optimum's basis, read before the edits make the
    // lane's state stale, when this call may start from the node basis
    // (restored if that start fails).
    if (!face_start_off_ && lpsolver.basisValid() &&
        (faceJump(depth) || faceMoved(num_edits, ncol, nrow)))
      L.getBasis(face_prev_basis_);
    if (!face_edit_index_.empty())
      ready = L.changeColBounds((LpIndex)face_edit_index_.size(),
                                face_edit_index_.data(), face_edit_lower_.data(),
                                face_edit_upper_.data()) != LpReturn::kError;
    if (ready && !face_redit_index_.empty())
      ready = L.changeRowBounds((LpIndex)face_redit_index_.size(),
                                face_redit_index_.data(), face_redit_lower_.data(),
                                face_redit_upper_.data()) != LpReturn::kError;
    // The caller's cost changes when its cache re-keys (restart, pair or
    // row counts): the warm LP must solve the current objective.
    if (ready && ncol > 0 &&
        !std::equal(cost.begin(), cost.end(), L.colCostData()))
      ready = L.changeColCostsRange(0, (LpIndex)ncol - 1, cost.data()) !=
              LpReturn::kError;
  }
  bool ok = false;
  if (ready) {
    stats.setup_seconds += std::chrono::duration<double>(
                               std::chrono::steady_clock::now() - t0)
                               .count();
    const bool lane_hint = mipsolver.options_mip_->bilevel_node_lp_face_lane;
    const LpCount iteration_limit = faceLaneEnv().iteration_limit;
    LpSolveRequest request;
    request.start = LpStart::kWarm;
    request.method = LpMethod::kDualSimplex;
    request.iteration_limit = iteration_limit;
    request.time_limit = std::max(
        mipsolver.options_mip_->time_limit - mipsolver.timer_.read(), 0.0);
    // The relaxation's work deadline is an absolute stop on ITS effort;
    // the face LP gets what is left of it on its own counter.
    if (work_deadline_ < kHighsInf)
      request.work_deadline =
          L.effort() + std::max(0.0, work_deadline_ - effort());
    request.hints = lane_hint ? kLpHintBilevelCleanup | kLpHintFaceLp
                              : kLpHintNone;
    // The face code reads statuses, the objective and column values only.
    request.hints |= kLpHintNoQualityMeasures;
    // The first solve keeps the lane hint: the lane's cold solve from the
    // slack basis (exact weights) answers it.
    if (first_face_solve) request.start = LpStart::kCold;
    // Start rule: a warm solve starts from the previous face optimum (dual
    // simplex; the cost does not change between rebuilds, so that basis
    // stays dual feasible), except that a solve whose node
    // is not a child of the previous face solve's node (a backtrack or a
    // queue pop: depth != previous depth + 1) starts from the NODE's
    // optimal basis with primal simplex instead -- that vertex lies on the
    // face, so it is primal feasible for the face LP, and after a jump it
    // is far closer to the face optimum than the previous face optimum.
    // Dives keep the warm dual start.  On the HiGHS backend's cleanup lane
    // this is the engine's cold primal start; elsewhere a native primal
    // solve.
    const bool jump = faceJump(depth);
    face_prev_depth_ = depth;
    // A dive whose face moved as much as after a jump (bound edits on more
    // than a quarter of the columns and rows -- the cleanup lane's own
    // full-edit threshold) starts from the node basis as well (such dives
    // took several times the iterations of a node start).
    const bool face_moved = faceMoved(num_edits, ncol, nrow);
    // A node start that does not finish Optimal within kNodeStartIters
    // turns the rule off for this relaxation (sticky): on LPs whose optimal
    // face is huge (many thousands of dual-degenerate nonbasics) primal
    // simplex over the face crawls.
    constexpr LpCount kNodeStartIters = 1000;
    const bool node_start = !face_start_off_ &&
                            (jump || face_moved) && !rebuild &&
                            lpsolver.basisValid();
    const LpCount warm_iteration_limit = request.iteration_limit;
    // The previous face optimum (read before the edits above), restored if
    // the node start fails: a failed solve would otherwise leave the
    // lane non-Optimal and the next call rebuilds it with a dual solve from
    // the node basis.
    const bool restore_prev = face_prev_basis_.valid;
    if (node_start) {
      LpBasis& nb = face_node_basis_;
      nb.clear();
      nb.valid = true;
      // The node LP's optimal statuses: m basics, consistent (no alien
      // repair, which would refactor in the backend's setBasis).
      nb.exact = true;
      nb.col_status.resize(ncol);
      nb.row_status.resize(nrow);
      for (HighsInt j = 0; j < ncol; ++j)
        nb.col_status[j] = colBasisStatus(j);
      for (HighsInt i = 0; i < nrow; ++i)
        nb.row_status[i] = rowBasisStatus(i);
      if (L.setBasis(nb) != LpReturn::kError) {
        request.method = LpMethod::kPrimalSimplex;
        request.iteration_limit =
            std::min<LpCount>(request.iteration_limit, kNodeStartIters);
        ++stats.node_starts;
      }
    }
    const double effort0 = L.effort();
    LpSolveResult res;
    const auto ts0 = lane_stats ? std::chrono::steady_clock::now() : t0;
    LpReturn rs = L.solve(request, res);
    stats.iters += std::max<LpCount>(0, res.simplex_iterations);
    if (request.method == LpMethod::kPrimalSimplex) {
      stats.node_start_iters += std::max<LpCount>(0, res.simplex_iterations);
      if (rs == LpReturn::kError || res.status != LpStatus::kOptimal) {
        face_start_off_ = true;
        ++stats.node_start_offs;
        // Finish this call as the warm rule would have: dual simplex from
        // the previous face optimum (dual feasible: the cost never changes).
        if (restore_prev && L.setBasis(face_prev_basis_) != LpReturn::kError) {
          request.method = LpMethod::kDualSimplex;
          request.iteration_limit = warm_iteration_limit;
          rs = L.solve(request, res);
          stats.iters += std::max<LpCount>(0, res.simplex_iterations);
        }
      }
    }
    const auto ts1 = lane_stats ? std::chrono::steady_clock::now() : t0;
    stats.ticks += L.effort() - effort0;
    if (lane_stats) {
      stats.t_edits += std::chrono::duration<double>(ts0 - te0).count();
      stats.t_solve += std::chrono::duration<double>(ts1 - ts0).count();
      stats.warm_solves += !rebuild;
      const LpCount it = std::max<LpCount>(0, res.simplex_iterations);
      stats.hist[it == 0 ? 0 : it == 1 ? 1 : it == 2 ? 2 : it <= 5 ? 3
                 : it <= 10 ? 4 : it <= 20 ? 5 : it <= 50 ? 6 : 7]++;
    }
    if (rs != LpReturn::kError && res.status == LpStatus::kOptimal &&
        L.primalValuesValid()) {
      const std::vector<double>& z = L.colValues();
      double obj1 = 0.0;
      for (HighsInt j = 0; j < ncol; ++j) obj1 += model_cost[j] * z[j];
      if (obj1 <= obj0 + 1e-6 * (1.0 + std::fabs(obj0))) {
        out = z;
        ok = true;
        ++stats.ok;
        if (lane_stats) {
          const std::vector<double>& xn = colValues();
          double md = 0.0;
          for (HighsInt j = 0; j < ncol; ++j)
            md = std::max(md, std::fabs(z[j] - xn[j]));
          stats.same_point += md <= 1e-9;
          stats.t_extract += std::chrono::duration<double>(
                                 std::chrono::steady_clock::now() - ts1)
                                 .count();
        }
      } else {
        ++stats.fail_obj;
      }
    } else {
      ++stats.fail_status;
    }
  }
  stats.seconds += std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - t0)
                       .count();
  return ok;
}

void HighsLpRelaxation::getCutPool(HighsInt& num_col, HighsInt& num_cut,
                                   std::vector<double>& cut_lower,
                                   std::vector<double>& cut_upper,
                                   HighsSparseMatrix& cut_matrix) const {
  const ModelView lp = getModelView();
  num_col = lp.num_col;
  HighsInt num_lp_row = lp.num_row;
  HighsInt num_model_row = mipsolver.numRow();
  num_cut = num_lp_row - num_model_row;
  cut_lower.resize(num_cut);
  cut_upper.resize(num_cut);
  // Get a map from row index to cut row index
  std::vector<HighsInt> cut_row_index;
  cut_row_index.assign(num_lp_row, -1);
  HighsInt cut_num = 0;
  for (HighsInt iRow = 0; iRow < lp.num_row; iRow++) {
    if (lprows[iRow].origin != LpRow::Origin::kCutPool) continue;
    cut_row_index[iRow] = cut_num;
    cut_lower[cut_num] = lp.row_lower[iRow];
    cut_upper[cut_num] = lp.row_upper[iRow];
    cut_num++;
  }
  num_cut = cut_num;

  cut_matrix.num_col_ = lp.num_col;
  cut_matrix.num_row_ = num_cut;
  cut_matrix.format_ = MatrixFormat::kRowwise;

  std::vector<HighsInt> cut_matrix_length;
  cut_matrix_length.assign(num_cut, 0);
  const MatrixView a = getMatrixView();
  for (HighsInt iCol = 0; iCol < lp.num_col; iCol++) {
    for (HighsInt iEl = a.start[iCol]; iEl < a.start[iCol + 1]; iEl++) {
      HighsInt iCut = cut_row_index[a.index[iEl]];
      if (iCut >= 0) cut_matrix_length[iCut]++;
    }
  }
  cut_matrix.start_.resize(num_cut + 1);
  cut_matrix.start_[0] = 0;
  HighsInt num_cut_nz = 0;
  for (HighsInt iCut = 0; iCut < num_cut; iCut++) {
    HighsInt length = cut_matrix_length[iCut];
    cut_matrix_length[iCut] = cut_matrix.start_[iCut];
    num_cut_nz += length;
    cut_matrix.start_[iCut + 1] = num_cut_nz;
  }
  cut_matrix.index_.resize(num_cut_nz);
  cut_matrix.value_.resize(num_cut_nz);
  for (HighsInt iCol = 0; iCol < lp.num_col; iCol++) {
    for (HighsInt iEl = a.start[iCol]; iEl < a.start[iCol + 1]; iEl++) {
      HighsInt iCut = cut_row_index[a.index[iEl]];
      if (iCut >= 0) {
        cut_matrix.index_[cut_matrix_length[iCut]] = iCol;
        cut_matrix.value_[cut_matrix_length[iCut]] = a.value[iEl];
        cut_matrix_length[iCut]++;
      }
    }
  }
}

void HighsLpRelaxation::LpRow::get(const HighsMipSolver& mipsolver,
                                   HighsInt& len, const HighsInt*& inds,
                                   const double*& vals) const {
  switch (origin) {
    case kCutPool:
      mipsolver.mipdata_->cutpools[cutpoolindex].getCut(index, len, inds, vals);
      break;
    case kModel:
      mipsolver.mipdata_->getRow(index, len, inds, vals);
      break;
  };
}

HighsInt HighsLpRelaxation::LpRow::getRowLen(
    const HighsMipSolver& mipsolver) const {
  switch (origin) {
    case kCutPool:
      return mipsolver.mipdata_->cutpools[cutpoolindex].getRowLength(index);
    case kModel:
      return mipsolver.mipdata_->ARstart_[index + 1] -
             mipsolver.mipdata_->ARstart_[index];
  };

  assert(false);
  return -1;
}

bool HighsLpRelaxation::LpRow::isIntegral(
    const HighsMipSolver& mipsolver) const {
  switch (origin) {
    case kCutPool:
      return mipsolver.mipdata_->cutpools[cutpoolindex].cutIsIntegral(index);
    case kModel:
      return (mipsolver.mipdata_->rowintegral[index] != 0);
  };

  assert(false);
  return false;
}

double HighsLpRelaxation::LpRow::getMaxAbsVal(
    const HighsMipSolver& mipsolver) const {
  switch (origin) {
    case kCutPool:
      return mipsolver.mipdata_->cutpools[cutpoolindex].getMaxAbsCutCoef(index);
    case kModel:
      return mipsolver.mipdata_->maxAbsRowCoef[index];
  };

  assert(false);
  return 0.0;
}

// CONTRACT for the two slack-bound readers below: they feed
// HighsTransformedLp, whose transformed rows become GLOBALLY pooled cuts, so
// every bound they return must be globally valid.  For a kModel row that
// rules out the LP's own row bounds: row-active complementarity branching
// pins a model row NODE-LOCALLY and flushDomain pushes that pin into
// lpsolver's row_lower_/row_upper_ (see flushDomain and
// rowBoundsLocallyModified), so lprelaxation.rowLower/rowUpper are a
// subtree-local reading.  Read the GLOBAL domain's row bounds instead --
// the same baseline rowBoundsLocallyModified() uses, and the same source
// HighsTransformedLp already uses for column bounds (globaldom_.col_lower_).
// Cut rows are global by construction and keep reading the LP.
//
// Inert today (measured 2026-09-09): in complementarity mode HighsSeparation
// registers only HighsComplementarityCuts and HighsSdCapBoundCuts, both of
// which ignore their transLp argument, and the transformed LP is built
// nowhere else -- so no pinned row currently reaches a pooled cut.  Correct
// by construction here rather than by that distant registration decision.
double HighsLpRelaxation::slackLower(HighsInt row,
                                     const HighsDomain& globaldom) const {
  switch (lprows[row].origin) {
    case LpRow::kCutPool:
      return globaldom.getMinCutActivity(
          mipsolver.mipdata_->cutpools[lprows[row].cutpoolindex],
          lprows[row].index);
    case LpRow::kModel: {
      const HighsInt index = lprows[row].index;
      double rowlower = index < (HighsInt)globaldom.row_lower_.size()
                            ? globaldom.row_lower_[index]
                            : mipsolver.rowLower(index);
      if (rowlower != -kHighsInf) return rowlower;
      return globaldom.getMinActivity(index);
    }
  };

  assert(false);
  return -kHighsInf;
}

double HighsLpRelaxation::slackUpper(HighsInt row,
                                     const HighsDomain& globaldom) const {
  switch (lprows[row].origin) {
    case LpRow::kCutPool:
      return rowUpper(row);
    case LpRow::kModel: {
      const HighsInt index = lprows[row].index;
      double rowupper = index < (HighsInt)globaldom.row_upper_.size()
                            ? globaldom.row_upper_[index]
                            : mipsolver.rowUpper(index);
      if (rowupper != kHighsInf) return rowupper;
      return globaldom.getMaxActivity(index);
    }
  };

  assert(false);
  return kHighsInf;
}

// The MIP's simplex options every relaxation instance gets (and the SD root
// aggregate's plain probe); see the header.  The settings that have a
// neutral meaning (log output, seed, feasibility tolerances) are not written
// here: they reach every backend through LpSettings (relaxationSettings).
void HighsLpRelaxation::applyRelaxationTuning(Highs& lp,
                                              const HighsOptions& mo) {
  // As the HighsLpBackend overload below: each option set from outside
  // drops the simplex solver's retained states first.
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

void HighsLpRelaxation::applyRelaxationTuning(HighsLpBackend& lpsolver,
                                              const HighsOptions& mo) {
  // Forward the simplex options to the node LP solver: they are set on the
  // MIP-level Highs instance, which otherwise only passes logging, seed and
  // tolerances through.
  lpsolver.setHighsOptionValue("simplex_dual_edge_weight_strategy",
                               mo.simplex_dual_edge_weight_strategy);
  lpsolver.setHighsOptionValue("dual_simplex_cost_perturbation_multiplier",
                               mo.dual_simplex_cost_perturbation_multiplier);
  lpsolver.setHighsOptionValue("simplex_price_strategy", mo.simplex_price_strategy);
  lpsolver.setHighsOptionValue("simplex_update_limit", mo.simplex_update_limit);
  lpsolver.setHighsOptionValue("simplex_scale_strategy", mo.simplex_scale_strategy);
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
  // Silent, and bounds of magnitude 1e20 and above are infinite
  // (kLpInfiniteBound, the MIP's convention).
  lpsolver.setOptionValue("output_flag", false);
  if (lpsolver.getOptions().infinite_bound != kLpInfiniteBound)
    lpsolver.setOptionValue("infinite_bound", kLpInfiniteBound);
  // With the engine, the LP's class takes the engine's routes: the node
  // route's states and, unless bilevel_node_lp_cleanup_lane is off, the
  // cleanup lane.
  if (beers::core::beers_lp_selected(mo)) {
    BeersSimplexClass cls;
    cls.lanes = kBeersSimplexLaneStates | kBeersSimplexLaneCleanup;
    lpsolver.setSimplexClass(cls);
    if (!mo.bilevel_node_lp_cleanup_lane) {
      cls.lanes &= ~uint32_t(kBeersSimplexLaneCleanup);
      lpsolver.setSimplexClass(cls);
    }
  }
  // The MIP's simplex solver: under "highs" no object of the run builds the
  // engine, under "beers-lp" none the built-in.
  if (lpsolver.getOptions().bilevel_simplex_solver != mo.bilevel_simplex_solver) {
    lpsolver.dropSimplexRetainedStates();
    lpsolver.setOptionValue("bilevel_simplex_solver", mo.bilevel_simplex_solver);
  }
  // The barrier solver a basis-less root solve asks for (mip_lp_solver),
  // and the simplex tuning block.
  barrier_solver_ = mo.mip_lp_solver == kHipoString ? kHipoString : kIpxString;
  applyRelaxationTuning(lpsolver, mo);
  if (lpsolver.simplexClass().lanes != kBeersSimplexLaneNone) {
    BeersSimplexClass cls = lpsolver.simplexClass();
    cls.nesting_level = int(mipsolver.submip_level);
    lpsolver.setSimplexClass(cls);
  }
}

HighsLpRelaxation::HighsLpRelaxation(const HighsMipSolver& mipsolver)
    : mipsolver(mipsolver), worker_(nullptr) {
  // HVector's default constructor leaves `size` uninitialised, and the
  // queries compare it with num_row before calling setup().
  hvector_scratch_.setup(0);
  setUpSolver();
  // Log output off, the MIP's seed, and the feasibility tolerances the MIP
  // derives from mip_feasibility_tolerance.
  lp_settings_ = relaxationSettings(*mipsolver.options_mip_);
  applySettings();
  status = Status::kNotSet;
  numlpiters = 0;
  avgSolveIters = 0;
  numSolved = 0;
  epochs = 0;
  maxNumFractional = 0;
  lastAgeCall = 0;
  objective = -kHighsInf;
  currentbasisstored = false;
  adjustSymBranchingCol = true;
  solved_first_lp = true;
}

// Used in LP-based primal heuristics (RINS, RENS, tryRoundedPoint,
// randomizedRounding, shifting, feasibilityPump) to create a local LP
// relaxation using the MIP solver's LP relaxation
HighsLpRelaxation::HighsLpRelaxation(const HighsLpRelaxation& other)
    : mipsolver(other.mipsolver),
      lprows(other.lprows),
      fractionalints(other.fractionalints),
      objective(other.objective),
      basischeckpoint(other.basischeckpoint),
      currentbasisstored(other.currentbasisstored),
      adjustSymBranchingCol(other.adjustSymBranchingCol),
      worker_(nullptr) {
  // The copy recipe: same options (output_flag off, passOptions), model
  // and basis; no callback, no profiling target.
  hvector_scratch_.setup(0);
  Highs& source = const_cast<Highs&>(other.lpsolver);
  lpsolver.setOptionValue("output_flag", false);
  if (lpsolver.getOptions().infinite_bound != kLpInfiniteBound)
    lpsolver.setOptionValue("infinite_bound", kLpInfiniteBound);
  lpsolver.setOptionValue("output_flag", false);
  lpsolver.passOptions(source.getOptions());
  lpsolver.passModel(source.getLp());
  // The LP's class and the simplex solver's immutable LP data; the copy's
  // basis is this one's current basis, with its tag while it is the
  // simplex solver's own state (the copy then knows it as handed over)
  lpsolver.shareSimplexDataFrom(source);
  {
    LpBasis cloned;
    other.getBasis(cloned);
    BeersSimplexStartTag tag;
    bool held = false;
    source.getBasisTag(tag, held);
    HighsBasis& to = basis_scratch_;
    to.valid = cloned.valid;
    to.alien = !cloned.exact;
    to.was_alien = !cloned.exact;
    to.col_status.resize(cloned.col_status.size());
    for (size_t j = 0; j < cloned.col_status.size(); j++)
      to.col_status[j] = static_cast<HighsBasisStatus>(cloned.col_status[j]);
    to.row_status.resize(cloned.row_status.size());
    for (size_t i = 0; i < cloned.row_status.size(); i++)
      to.row_status[i] = static_cast<HighsBasisStatus>(cloned.row_status[i]);
    lpsolver.setBasis(to, held ? tag : BeersSimplexStartTag());
  }
  barrier_solver_ = other.barrier_solver_;
  // The sticky state run() turns into requests: the options a copied Highs
  // inherited.
  lp_settings_ = other.lp_settings_;
  simplex_method_ = other.simplex_method_;
  objective_cutoff_ = other.objective_cutoff_;
  colLbBuffer.resize(mipsolver.numCol());
  colUbBuffer.resize(mipsolver.numCol());
  status = Status::kNotSet;
  numlpiters = 0;
  avgSolveIters = 0;
  numSolved = 0;
  epochs = 0;
  maxNumFractional = 0;
  lastAgeCall = 0;
  objective = -kHighsInf;
  solved_first_lp = true;
}

void HighsLpRelaxation::setBeersLpHeuristicLp() {
  beers_lp_heuristic_lp_ = true;
  if (lpsolver.simplexClass().lanes != kBeersSimplexLaneNone) {
    BeersSimplexClass cls = lpsolver.simplexClass();
    cls.class_id = int32_t(LpRouteClass::kRounding);
    lpsolver.setSimplexClass(cls);
  }
}

void HighsLpRelaxation::loadModel() {
  // A reload (a restart's presolved model) starts the face lane afresh: its
  // first face solve is cold again and its sticky start / lane decisions
  // are re-learned on the new model.
  face_prev_depth_ = -1;
  face_start_off_ = false;
  HighsLp lpmodel = *mipsolver.model_;
  lpmodel.col_lower_ = worker_ ? worker_->getGlobalDomain().col_lower_
                               : mipsolver.mipdata_->getDomain().col_lower_;
  lpmodel.col_upper_ = worker_ ? worker_->getGlobalDomain().col_upper_
                               : mipsolver.mipdata_->getDomain().col_upper_;
  lpmodel.offset_ = 0;
  lprows.clear();
  lprows.reserve(lpmodel.num_row_);
  for (HighsInt i = 0; i != lpmodel.num_row_; ++i)
    lprows.push_back(LpRow::model(i));
  lpmodel.integrality_.clear();
  // CONTRACT: bilevel annotations are indexed against the model that
  // published them. This copy feeds sub-MIPs and the restart presolve, whose
  // column spaces differ, so carrying them over would let a consumer address
  // unrelated columns. Drop them (incl. the SD template); the root solve
  // re-derives presolved-space copies from orig_model_ in runMipPresolve, and
  // a sub-MIP must not use them at all (its incumbent is only a LOCAL bound).
  // Clearing is the safe direction: a sub-MIP that does not separate SD cuts
  // is weaker, never wrong; submip_calls/submip_cuts counters detect the case.
  // (rationale + measurements: docs/presolve_raw_index_contract.md)
  lpmodel.bilevel_.clear();
  HighsInt num_col = lpmodel.num_col_;
  lpsolver.clearSolver();
  // HiGHS keeps the HighsLp as it is (names, the bilevel_ residue); passModel
  // clears the incumbent model first, as clearModel did.
  lpsolver.passModel(std::move(lpmodel));
  colLbBuffer.resize(num_col);
  colUbBuffer.resize(num_col);
}

void HighsLpRelaxation::resetToGlobalDomain(const HighsDomain& globaldom) {
  lpsolver.changeColsBounds(0, mipsolver.numCol() - 1,
                                 globaldom.col_lower_.data(),
                                 globaldom.col_upper_.data());
  // Rows get the same hard resync as columns.  Without it, LP row bounds
  // rely entirely on the incremental changedrows_ flush discipline
  // (row-active pins, their backtracks, and pending markers carried by
  // domain copies); a single missed marker would leave stale row bounds
  // in the LP with no periodic correction.  Only the model rows are
  // touched -- cut rows are appended behind them.
  if (mipsolver.numRow() > 0 &&
      (HighsInt)globaldom.row_lower_.size() >= mipsolver.numRow())
    lpsolver.changeRowsBounds(0, mipsolver.numRow() - 1,
                                   globaldom.row_lower_.data(),
                                   globaldom.row_upper_.data());
}

void HighsLpRelaxation::computeBasicDegenerateDuals(
    double threshold, HighsDomain& localdom, HighsDomain& globaldom,
    HighsConflictPool& conflictpool, HighsPseudocost& pseudocost,
    bool getdualproof) {
  if (!lpsolver.hasInvert()) {
    return;
  }

  HighsInt k = 0;
  const ModelView lp = getModelView();
  // The degenerate duals are written into the solution in place (callers
  // read them back through getSolution()).  The candidates are found first:
  // mutable access to a shared engine's solution copies the engine, which
  // most calls (no degenerate basic integral column) do not need.
  const std::vector<double>& col_value = colValues();
  degenerateCands_.clear();
  // The column statuses read once (in the tree's form while the simplex
  // solver's retained state holds the basis)
  if (!mipsolver.mipdata_->integral_cols.empty())
    getBasisStatuses(degenerate_cstat_, degenerate_rstat_);
  for (HighsInt col : mipsolver.mipdata_->integral_cols) {
    if (degenerate_cstat_[col] != LpBasisStatus::kBasic) continue;
    const double lb = lp.col_lower[col];
    const double ub = lp.col_upper[col];
    if (ub - lb < mipsolver.mipdata_->feastol) continue;

    if (col_value[col] - lb < ub - col_value[col]) {
      if (col_value[col] > lb + mipsolver.mipdata_->feastol) continue;

      degenerateCands_.push_back(col);
      ++k;
    } else {
      if (col_value[col] < ub - mipsolver.mipdata_->feastol) continue;

      degenerateCands_.push_back(~col);
      ++k;
    }
  }

  if (k == 0) return;

  std::vector<double>& col_dual = mutableColDuals();
  const std::vector<double>& row_value = rowValues();
  const std::vector<double>& row_dual = rowDuals();
  for (HighsInt c : degenerateCands_) col_dual[c >= 0 ? c : ~c] = c >= 0 ? 1.0 : -1.0;

  const HighsInt num_row = lp.num_row;
  const HighsInt num_col = lp.num_col;

  if (row_ep.dim < num_row) {
    row_ep.setup(num_row);

    if ((HighsInt)row_ap.values.size() < num_col) {
      row_ap.setDimension(num_col);
      dualproofvals.reserve(num_col);
      dualproofinds.reserve(num_col);
    }
  }

  const HighsInt* basicIndex = basicHeader();

  for (HighsInt row = 0; k > 0; row++) {
    HighsInt var = basicIndex[row];
    if (var >= num_col) continue;
    if (std::fabs(col_dual[var]) != 1.0) continue;

    --k;
    basisInverseRow(row, row_ep);

    double sign = col_dual[var];
    col_dual[var] = 0.0;
    double degenerateColDual = kHighsInf;
    for (HighsInt i = 0; i < row_ep.count; ++i) {
      HighsInt iRow = row_ep.index[i];
      const double lb = lp.row_lower[iRow];
      const double ub = lp.row_upper[iRow];
      if (lb == ub) continue;
      const double dual = row_dual[iRow];

      double val = -sign * row_ep.array[iRow];
      if (val > 0) {
        if (row_value[iRow] - lb > mipsolver.mipdata_->feastol) {
          degenerateColDual = std::min(degenerateColDual, -dual / val);
          if (degenerateColDual < threshold) break;
        }
      } else {
        if (ub - row_value[iRow] > mipsolver.mipdata_->feastol) {
          degenerateColDual = std::min(degenerateColDual, -dual / val);
          if (degenerateColDual < threshold) break;
        }
      }
    }

    if (degenerateColDual < threshold) continue;

    row_ap.clear();
    for (HighsInt i = 0; i < row_ep.count; ++i) {
      HighsInt iRow = row_ep.index[i];

      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      getRow(iRow, len, inds, vals);

      for (HighsInt j = 0; j < len; ++j)
        row_ap.add(inds[j], row_ep.array[iRow] * vals[j]);
    }

    double eps = mipsolver.mipdata_->epsilon;
    row_ap.cleanup(
        [eps](HighsInt, double val) { return std::fabs(val) <= eps; });

    for (HighsInt iCol : row_ap.nonzeroinds) {
      if (iCol == var) continue;

      const double lb = lp.col_lower[iCol];
      const double ub = lp.col_upper[iCol];
      if (lb == ub) continue;
      const double dual = col_dual[iCol];

      double val = sign * row_ap.getValue(iCol);
      if (val > mipsolver.mipdata_->epsilon) {
        if (col_value[iCol] - lb > mipsolver.mipdata_->feastol) {
          degenerateColDual = std::min(degenerateColDual, -dual / val);
          if (degenerateColDual < threshold) break;
        }
      } else if (val < -mipsolver.mipdata_->epsilon) {
        if (ub - col_value[iCol] > mipsolver.mipdata_->feastol) {
          degenerateColDual = std::min(degenerateColDual, -dual / val);
          if (degenerateColDual < threshold) break;
        }
      }
    }

    if (degenerateColDual < threshold) continue;

    if (degenerateColDual == kHighsInf && getdualproof) {
      HighsCDouble rhs = 0;
      for (HighsInt i = 0; i < row_ep.count; ++i) {
        HighsInt iRow = row_ep.index[i];
        const double lb = lp.row_lower[iRow];
        const double ub = lp.row_upper[iRow];

        double val = sign * row_ep.array[iRow];
        if (ub == lb || val > mipsolver.mipdata_->epsilon) {
          rhs += val * ub;
        } else if (val < -mipsolver.mipdata_->epsilon) {
          rhs += val * lb;
        } else {
          rhs += val * row_value[iRow];
        }
      }

      dualproofvals.resize(row_ap.nonzeroinds.size());
      for (HighsInt i = 0; i < (HighsInt)row_ap.nonzeroinds.size(); ++i)
        dualproofvals[i] = sign * row_ap.getValue(row_ap.nonzeroinds[i]);

      HighsDomainChange domchg;
      domchg.column = var;
      if (sign == 1.0) {
        domchg.boundtype = HighsBoundType::kUpper;
        domchg.boundval = lp.col_lower[var];
      } else {
        domchg.boundtype = HighsBoundType::kLower;
        domchg.boundval = lp.col_upper[var];
      }

      localdom.conflictAnalyzeReconvergence(
          domchg, row_ap.nonzeroinds.data(), dualproofvals.data(),
          static_cast<HighsInt>(row_ap.nonzeroinds.size()),
          static_cast<double>(rhs), conflictpool, globaldom, pseudocost);

      continue;
    }

    col_dual[var] = sign * double(degenerateColDual);
  }
}

double HighsLpRelaxation::computeBestEstimate(const HighsPseudocost& ps) const {
  return bestEstimate(mipsolver, ps, objective, fractionalints);
}

double HighsLpRelaxation::bestEstimate(
    const HighsMipSolver& mipsolver, const HighsPseudocost& ps,
    double objective,
    const std::vector<std::pair<HighsInt, double>>& fractionalints) {
  HighsCDouble estimate = objective;

  if (!fractionalints.empty()) {
    // because the pseudocost may be zero, we add an offset to the pseudocost so
    // that we always have some part of the estimate depending on the
    // fractionality.

    HighsCDouble increase = 0.0;
    double offset =
        mipsolver.mipdata_->feastol * std::max(std::abs(objective), 1.0) /
        static_cast<double>(mipsolver.mipdata_->integral_cols.size());

    for (const std::pair<HighsInt, double>& f : fractionalints) {
      increase += std::min(ps.getPseudocostUp(f.first, f.second, offset),
                           ps.getPseudocostDown(f.first, f.second, offset));
    }

    estimate += double(increase);
  }

  return double(estimate);
}

double HighsLpRelaxation::computeLPDegneracy(
    const HighsDomain& localdomain) const {
  if (!lpsolver.dualValuesValid() || !lpsolver.basisValid()) {
    return 1.0;
  }

  LpSolveResult state;
  solveState(state);
  double dualFeasTol = state.max_dual_infeasibility;

  const std::vector<double>& row_dual = rowDuals();
  const std::vector<double>& col_dual = colDuals();
  const ModelView lp = getModelView();

  HighsInt numFixedRows = 0;
  HighsInt numInequalities = 0;
  HighsInt numBasicEqualities = 0;
  // Every status is read: once, in bulk
  std::vector<LpBasisStatus>& cstat = degeneracy_cstat_;
  std::vector<LpBasisStatus>& rstat = degeneracy_rstat_;
  getBasisStatuses(cstat, rstat);

  for (HighsInt i = 0; i < numRows(); ++i) {
    if (lp.row_lower[i] != lp.row_upper[i]) {
      ++numInequalities;

      if (rstat[i] != LpBasisStatus::kBasic) {
        if (std::abs(row_dual[i]) > dualFeasTol) ++numFixedRows;
      }
    } else
      numBasicEqualities += rstat[i] == LpBasisStatus::kBasic;
  }

  HighsInt numAlreadyFixedCols = 0;
  HighsInt numFixedCols = 0;
  for (HighsInt i = 0; i < numCols(); ++i) {
    if (cstat[i] != LpBasisStatus::kBasic) {
      if (std::abs(col_dual[i]) > dualFeasTol)
        ++numFixedCols;
      else if (localdomain.col_lower_[i] == localdomain.col_upper_[i])
        ++numAlreadyFixedCols;
    }
  }

  HighsInt base = numCols() - numAlreadyFixedCols + numInequalities +
                  numBasicEqualities - numRows();

  double degenerateColumnShare =
      base > 0 ? 1.0 - double(numFixedCols + numFixedRows) / base : 0.0;

  double varConsRatio =
      numRows() > 0
          ? double(numCols() + numInequalities + numBasicEqualities -
                   numFixedCols - numFixedRows - numAlreadyFixedCols) /
                numRows()
          : 1.0;
  double fac1 = degenerateColumnShare < 0.8
                    ? 1.0
                    : std::pow(10.0, 10 * (degenerateColumnShare - 0.7));
  double fac2 = varConsRatio < 2.0 ? 1.0 : 10.0 * varConsRatio;

  return fac1 * fac2;
}

void HighsLpRelaxation::addCuts(HighsCutSet& cutset) {
  HighsInt numcuts = cutset.numCuts();
  assert(lpsolver.getNumRow() == (HighsInt)lprows.size());
  if (numcuts > 0) {
    status = Status::kNotSet;
    currentbasisstored = false;
    basischeckpoint.reset();

    lprows.reserve(lprows.size() + numcuts);
    for (HighsInt i = 0; i != numcuts; ++i)
      lprows.push_back(LpRow::cut(cutset.cutindices[i], cutset.cutpools[i]));

    bool success =
        lpsolver.addRows(numcuts, cutset.lower_.data(), cutset.upper_.data(),
                          cutset.ARvalue_.size(), cutset.ARstart_.data(),
                          cutset.ARindex_.data(),
                          cutset.ARvalue_.data()) == HighsStatus::kOk;
    assert(success);
    (void)success;
    cutset.clear();
  }
}

void HighsLpRelaxation::removeObsoleteRows(bool notifyPool) {
  HighsInt nlprows = numRows();
  HighsInt nummodelrows = getNumModelRows();
  std::vector<HighsInt> deletemask;

  HighsInt ndelcuts = 0;
  for (HighsInt i = nummodelrows; i != nlprows; ++i) {
    assert(lprows[i].origin == LpRow::Origin::kCutPool);
    if (rowBasisStatus(i) == LpBasisStatus::kBasic) {
      if (ndelcuts == 0) deletemask.resize(nlprows);
      ++ndelcuts;
      deletemask[i] = 1;
      if (notifyPool) {
        mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].lpCutRemoved(
            lprows[i].index, mipsolver.mipdata_->parallelLockActive());
      }
    }
  }

  removeCuts(ndelcuts, deletemask);
}

HighsInt HighsLpRelaxation::removePoolCuts(
    const HighsCutPool& pool, const std::vector<HighsInt>& poolIdx) {
  if (poolIdx.empty()) return 0;
  const std::set<HighsInt> wanted(poolIdx.begin(), poolIdx.end());
  HighsInt nlprows = numRows();
  HighsInt nummodelrows = getNumModelRows();
  std::vector<HighsInt> deletemask;

  HighsInt ndelcuts = 0;
  for (HighsInt i = nummodelrows; i != nlprows; ++i) {
    if (lprows[i].origin != LpRow::Origin::kCutPool) continue;
    if (lprows[i].cutpoolindex != pool.index_) continue;
    if (!wanted.count(lprows[i].index)) continue;
    if (ndelcuts == 0) deletemask.resize(nlprows);
    ++ndelcuts;
    deletemask[i] = 1;
    mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].lpCutRemoved(
        lprows[i].index, mipsolver.mipdata_->parallelLockActive());
  }

  removeCuts(ndelcuts, deletemask);
  return ndelcuts;
}

void HighsLpRelaxation::removeWorkerSpecificRows() {
  HighsInt nlprows = numRows();
  HighsInt nummodelrows = getNumModelRows();
  std::vector<HighsInt> deletemask;

  HighsInt ndelcuts = 0;
  for (HighsInt i = nummodelrows; i != nlprows; ++i) {
    assert(lprows[i].origin == LpRow::Origin::kCutPool);
    if (lprows[i].cutpoolindex > 0) {
      if (ndelcuts == 0) deletemask.resize(nlprows);
      ++ndelcuts;
      deletemask[i] = 1;
    }
  }

  if (ndelcuts > 0) {
    HighsBasis root_basis = mipsolver.mipdata_->firstrootbasis;
    root_basis.row_status.resize(numRows(), HighsBasisStatus::kBasic);
    setBasis(root_basis);
  }

  removeCuts(ndelcuts, deletemask);
}

void HighsLpRelaxation::removeCuts(HighsInt ndelcuts,
                                   std::vector<HighsInt>& deletemask) {
  if (ndelcuts > 0) {
    LpBasis basis;
    getBasis(basis);
    HighsInt nlprows = lpsolver.getNumRow();
    // Deleting a BASIC row keeps the compacted basis consistent (one fewer
    // row, one fewer basic).  Deleting a NONBASIC (tight) row -- the common
    // case for a retracted provisional SD cut, whose face the re-solved LP
    // sits on -- leaves one basic variable too many; repairing that needs a
    // pivot, so don't hand the broken basis to setBasis (it would reject it
    // with an error and possibly assert in debug).  Let optimizeLp start
    // from the solver's own post-deleteRows state instead.
    // (Before deleteRows the mask is 1 = delete / 0 = keep; deleteRows
    // rewrites it to new-index / -1.)
    bool allDeletedBasic = true;
    if (basis.valid) {
      for (HighsInt i = mipsolver.numRow(); i != nlprows; ++i)
        if (deletemask[i] != 0 &&
            basis.row_status[i] != LpBasisStatus::kBasic) {
          allDeletedBasic = false;
          break;
        }
    }
    lpsolver.deleteRows(deletemask.data());
    for (HighsInt i = mipsolver.numRow(); i != nlprows; ++i) {
      if (deletemask[i] >= 0) {
        lprows[deletemask[i]] = lprows[i];
        basis.row_status[deletemask[i]] = basis.row_status[i];
      }
    }

    basis.row_status.resize(basis.row_status.size() - ndelcuts);
    lprows.resize(lprows.size() - ndelcuts);

    assert(lpsolver.getNumRow() == (HighsInt)lprows.size());
    if (allDeletedBasic) setBasis(basis);
    mipsolver.profiling_->solveCall("LP0", mipsolver.submip);
    solveLpWith(simplex_method_);
  }
}

void HighsLpRelaxation::removeCuts() {
  HighsInt nlprows = lpsolver.getNumRow();
  HighsInt modelrows = mipsolver.numRow();

  lpsolver.deleteRows(modelrows, nlprows - 1);
  for (HighsInt i = modelrows; i != nlprows; ++i) {
    if (lprows[i].origin == LpRow::Origin::kCutPool) {
      mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].lpCutRemoved(
          lprows[i].index, mipsolver.mipdata_->parallelLockActive());
    }
  }
  lprows.resize(modelrows);
}

void HighsLpRelaxation::performAging(bool deleteRows) {
  HighsInt agelimit;

  {
    LpSolveResult state;
    solveState(state);
    if (!state.basis_valid ||
        state.max_dual_infeasibility > mipsolver.mipdata_->feastol ||
        !lpsolver.dualValuesValid())
      return;
  }

  if (deleteRows) {
    agelimit = mipsolver.options_mip_->mip_lp_age_limit;

    ++epochs;
    if (epochs % std::max(agelimit >> 1, HighsInt{2}) != 0)
      agelimit = kHighsIInf;
    else if ((HighsInt)epochs < agelimit)
      agelimit = epochs;
  } else {
    if (lastAgeCall == numlpiters) return;
    agelimit = kHighsIInf;
  }

  lastAgeCall = numlpiters;

  HighsInt nlprows = numRows();
  HighsInt nummodelrows = getNumModelRows();
  std::vector<HighsInt> deletemask;
  const double dual_feasibility_tolerance = dualFeasibilityTolerance();

  HighsInt ndelcuts = 0;
  // (read at the first nonbasic cut row: once per call)
  const std::vector<double>* row_dual = nullptr;
  for (HighsInt i = nummodelrows; i != nlprows; ++i) {
    assert(lprows[i].origin == LpRow::Origin::kCutPool);
    if (rowBasisStatus(i) == LpBasisStatus::kBasic) {
      lprows[i].age += (deleteRows || lprows[i].age != 0);
      if (lprows[i].age > agelimit) {
        if (ndelcuts == 0) deletemask.resize(nlprows);
        ++ndelcuts;
        deletemask[i] = 1;
        mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].lpCutRemoved(
            lprows[i].index, mipsolver.mipdata_->parallelLockActive());
      }
    } else if (std::abs((row_dual ? *row_dual : *(row_dual = &rowDuals()))[i]) >
               dual_feasibility_tolerance) {
      lprows[i].age = 0;
    }
  }

  removeCuts(ndelcuts, deletemask);
}

void HighsLpRelaxation::resetAges() {
  {
    LpSolveResult state;
    solveState(state);
    if (!state.basis_valid ||
        state.max_dual_infeasibility > mipsolver.mipdata_->feastol ||
        !lpsolver.dualValuesValid())
      return;
  }

  HighsInt nlprows = numRows();
  HighsInt nummodelrows = getNumModelRows();
  const double dual_feasibility_tolerance = dualFeasibilityTolerance();

  for (HighsInt i = nummodelrows; i != nlprows; ++i) {
    assert(lprows[i].origin == LpRow::Origin::kCutPool);
    if (rowBasisStatus(i) != LpBasisStatus::kBasic &&
        std::abs(rowDuals()[i]) > dual_feasibility_tolerance)
      lprows[i].age = 0;
  }
}

void HighsLpRelaxation::notifyCutPoolsLpCopied(HighsInt n) {
  HighsInt nlprows = numRows();
  HighsInt modelrows = mipsolver.numRow();
  for (HighsInt i = modelrows; i != nlprows; ++i) {
    if (lprows[i].origin == LpRow::Origin::kCutPool) {
      mipsolver.mipdata_->cutpools[lprows[i].cutpoolindex].increaseNumLps(
          lprows[i].index, n);
    }
  }
}

void HighsLpRelaxation::flushDomain(HighsDomain& domain, bool continuous) {
  if (!domain.getChangedCols().empty()) {
    if (&domain == &mipsolver.mipdata_->getDomain()) continuous = true;
    currentbasisstored = false;
    if (!continuous) domain.removeContinuousChangedCols();
    HighsInt numChgCols = domain.getChangedCols().size();
    if (numChgCols != 0) {
      const HighsInt* chgCols = domain.getChangedCols().data();
      for (HighsInt i = 0; i < numChgCols; ++i) {
        HighsInt col = chgCols[i];
        colLbBuffer[i] = domain.col_lower_[col];
        colUbBuffer[i] = domain.col_upper_[col];
      }

      lpsolver.changeColsBounds(numChgCols, chgCols, colLbBuffer.data(),
                                colUbBuffer.data());
    }
    domain.clearChangedCols();
  }

  // Row-active complementarity branching tightens node-local row bounds; push
  // them to the LP relaxation so the node LP enforces the forced equality.
  if (!domain.getChangedRows().empty()) {
    currentbasisstored = false;
    HighsInt numChgRows = domain.getChangedRows().size();
    const HighsInt* chgRows = domain.getChangedRows().data();
    std::vector<double> rowLbBuffer(numChgRows), rowUbBuffer(numChgRows);
    for (HighsInt i = 0; i < numChgRows; ++i) {
      HighsInt row = chgRows[i];
      rowLbBuffer[i] = domain.row_lower_[row];
      rowUbBuffer[i] = domain.row_upper_[row];
    }
    lpsolver.changeRowsBounds(numChgRows, chgRows, rowLbBuffer.data(),
                              rowUbBuffer.data());
    domain.clearChangedRows();
  }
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
  // (rationale + observed regressions: docs/misc.md)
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

bool HighsLpRelaxation::computeDualProof(const HighsDomain& globaldomain,
                                         double upperbound,
                                         std::vector<HighsInt>& inds,
                                         std::vector<double>& vals, double& rhs,
                                         bool extractCliques) const {
#if 0
  const HighsBasis& basis = lpsolver.getBasis();
  const HighsSolution& sol = lpsolver.getSolution();
  HighsCDouble proofRhs = upperbound;
  assert(lpsolver.getInfo().max_dual_infeasibility <=
         mipsolver.mipdata_->feastol);

  proofRhs -= lpsolver.getInfo().objective_function_value;
  inds.clear();
  vals.clear();
  double maxVal = 0.0;
  double maxValGlb = 0.0;
  double sumLocal = 0.0;
  HighsInt numLocalCols = 0;
  const HighsInt numCol = lpsolver.getNumCol();
  for (HighsInt i : mipsolver.mipdata_->integral_cols) {
    if (basis.col_status[i] == HighsBasisStatus::kBasic) continue;

    if (sol.col_dual[i] > kHighsTiny) {
      if (sol.col_value[i] != globaldomain.col_lower_[i]) {
        maxVal = std::max(sol.col_dual[i], maxVal);
        sumLocal += sol.col_dual[i];
        ++numLocalCols;
      }
    } else if (sol.col_dual[i] < -kHighsTiny) {
      if (sol.col_value[i] != globaldomain.col_upper_[i]) {
        maxVal = std::max(-sol.col_dual[i], maxVal);
        sumLocal += -sol.col_dual[i];
        ++numLocalCols;
      }
    } else
      continue;

    proofRhs += sol.col_value[i] * sol.col_dual[i];

    vals.push_back(sol.col_dual[i]);
    inds.push_back(i);
  }

  int expShift;
  std::frexp(maxVal - mipsolver.mipdata_->epsilon, &expShift);
  expShift = -expShift;

  HighsInt len = vals.size();

  double minGlbVal = numLocalCols == 0
                         ? 0.0
                         : std::ldexp(sumLocal / numLocalCols, expShift) -
                               mipsolver.mipdata_->feastol;

  for (HighsInt i = len - 1; i >= 0; --i) {
    HighsInt iCol = inds[i];
    double val = std::ldexp(vals[i], expShift);

    bool remove = false;

    double absVal = std::fabs(val);
    if (absVal <= mipsolver.mipdata_->feastol || globaldomain.isFixed(iCol)) {
      if (vals[i] > 0) {
        if (globaldomain.col_lower_[iCol] == -kHighsInf) return false;
        proofRhs -= vals[i] * globaldomain.col_lower_[iCol];
      } else {
        if (globaldomain.col_upper_[iCol] == kHighsInf) return false;
        proofRhs -= vals[i] * globaldomain.col_upper_[iCol];
      }

      remove = true;
    } else if (absVal < minGlbVal) {
      if (vals[i] > 0)
        remove = sol.col_value[iCol] == globaldomain.col_lower_[iCol];
      else
        remove = sol.col_value[iCol] == globaldomain.col_upper_[iCol];

      if (remove) proofRhs -= vals[i] * sol.col_value[iCol];
    }

    if (remove) {
      --len;
      vals[i] = vals[len];
      inds[i] = inds[len];
    } else {
      vals[i] = val;
    }
  }

  vals.resize(len);
  inds.resize(len);

  rhs = std::ldexp(double(proofRhs), expShift);

  globaldomain.tightenCoefficients(inds.data(), vals.data(), inds.size(), rhs);

  mipsolver.mipdata_->debugSolution.checkCut(inds.data(), vals.data(),
                                             inds.size(), rhs);
  if (extractCliques)
    mipsolver.mipdata_->cliquetable.extractCliquesFromCut(
        mipsolver, inds.data(), vals.data(), inds.size(), rhs);

  return true;
#else
  // The baseline the caller folds against is also the row-pin reference
  // (side-thread copies pass their pristine private snapshot).
  if (rowBoundsLocallyModified(globaldomain)) return false;

  std::vector<double> row_dual = rowDuals();
  const std::vector<double>& col_value = colValues();

  const ModelView lp = getModelView();

  assert(std::isfinite(upperbound));
  HighsCDouble upper = upperbound;

  for (HighsInt i = 0; i != lp.num_row; ++i) {
    // @FlipRowDual row_dual[i] < 0 became row_dual[i] > 0
    if (row_dual[i] > 0) {
      if (lp.row_lower[i] != -kHighsInf)
        // @FlipRowDual += became -=
        upper -= row_dual[i] * lp.row_lower[i];
      else
        row_dual[i] = 0;
      // @FlipRowDual row_dual[i] > 0 became row_dual[i] < 0
    } else if (row_dual[i] < 0) {
      if (lp.row_upper[i] != kHighsInf)
        // @FlipRowDual += became -=
        upper -= row_dual[i] * lp.row_upper[i];
      else
        row_dual[i] = 0;
    }
  }

  inds.clear();
  vals.clear();
  inds.reserve(lp.num_col);
  vals.reserve(lp.num_col);
  const MatrixView a = getMatrixView();
  for (HighsInt i = 0; i != lp.num_col; ++i) {
    HighsInt start = a.start[i];
    HighsInt end = a.start[i + 1];

    HighsCDouble sum = lp.col_cost[i];

    for (HighsInt j = start; j != end; ++j) {
      if (row_dual[a.index[j]] == 0) continue;
      // @FlipRowDual += became -=
      sum -= a.value[j] * row_dual[a.index[j]];
    }

    double val = double(sum);

    if (std::fabs(val) <= mipsolver.options_mip_->small_matrix_value) continue;

    bool removeValue = std::fabs(val) <= mipsolver.mipdata_->feastol;

    if (!removeValue &&
        (globaldomain.col_lower_[i] == globaldomain.col_upper_[i] ||
         mipsolver.isColContinuous(i))) {
      if (val > 0)
        removeValue = col_value[i] - globaldomain.col_lower_[i] <=
                      mipsolver.mipdata_->feastol;
      else
        removeValue = globaldomain.col_upper_[i] - col_value[i] <=
                      mipsolver.mipdata_->feastol;
    }

    if (removeValue) {
      if (val < 0) {
        if (globaldomain.col_upper_[i] == kHighsInf) return false;
        upper -= val * globaldomain.col_upper_[i];
      } else {
        if (globaldomain.col_lower_[i] == -kHighsInf) return false;

        upper -= val * globaldomain.col_lower_[i];
      }

      continue;
    }

    vals.push_back(val);
    inds.push_back(i);
  }

  rhs = double(upper);
  assert(std::isfinite(rhs));
  globaldomain.tightenCoefficients(inds.data(), vals.data(), inds.size(), rhs);

  mipsolver.mipdata_->debugSolution.checkCut(inds.data(), vals.data(),
                                             inds.size(), rhs);
  if (extractCliques && !mipsolver.mipdata_->parallelLockActive())
    mipsolver.mipdata_->cliquetable.extractCliquesFromCut(
        mipsolver, inds.data(), vals.data(), inds.size(), rhs);

  return true;
#endif
}

void HighsLpRelaxation::storeDualInfProof() {
  assert(last_result_.status == LpStatus::kInfeasible);
  hasdualproof = false;
  // Side-thread copies build proofs only against their pristine private
  // baseline (race-free); without a context, no proofs at all.
  if (side_thread_mode_ && !side_thread_proof_domain_) return;
  const HighsDomain& proof_baseline =
      side_thread_proof_domain_
          ? *side_thread_proof_domain_
          : ((worker_ && mipsolver.mipdata_->parallelLockActive())
                 ? worker_->getGlobalDomain()
                 : mipsolver.mipdata_->getDomain());
  if (rowBoundsLocallyModified(proof_baseline)) return;
  if (!last_result_.basis_valid) return;
  HighsInt num_row = lpsolver.getNumRow();
  HighsInt num_col = lpsolver.getNumCol();

  if (row_ep.dim < num_row) {
    row_ep.setup(num_row);

    if ((HighsInt)row_ap.values.size() < num_col) {
      row_ap.setDimension(num_col);
      dualproofvals.reserve(num_col);
      dualproofinds.reserve(num_col);
    }
  }

  // The multipliers of a Farkas proof: the negated HiGHS dual ray.
  {
    if (hvector_scratch_.size != num_row) hvector_scratch_.setup(num_row);
    hasdualproof = false;
    const HighsStatus ray_status =
        lpsolver.getDualRaySparse(hasdualproof, hvector_scratch_);
    if (ray_status == HighsStatus::kError || !hasdualproof) {
      hasdualproof = false;
      prepareDense(num_row, row_ep);
    } else {
      copySparse(hvector_scratch_, num_row, -1.0, row_ep);
    }
  }

  if (!hasdualproof) {
    highsLogDev(mipsolver.options_mip_->log_options, HighsLogType::kVerbose,
                "no dual ray stored\n");
    return;
  }

  dualproofinds.clear();
  dualproofvals.clear();
  dualproofrhs = kHighsInf;
  const ModelView lp = getModelView();

  assert(hasdualproof);

  HighsCDouble upper = 0.0;
  row_ap.clear();

  for (HighsInt i = 0; i < row_ep.count; ++i) {
    HighsInt iRow = row_ep.index[i];
    const double weight = row_ep.array[iRow];
    if (std::fabs(weight) * getMaxAbsRowVal(iRow) <=
        mipsolver.mipdata_->epsilon)
      continue;
    if (weight > 0) {
      if (lp.row_upper[iRow] == kHighsInf) continue;
      upper += weight * lp.row_upper[iRow];
    } else {
      if (lp.row_lower[iRow] == -kHighsInf) continue;
      upper += weight * lp.row_lower[iRow];
    }

    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    getRow(iRow, len, inds, vals);

    for (HighsInt j = 0; j < len; ++j) row_ap.add(inds[j], weight * vals[j]);
  }

  // Fold against the same baseline the row-pin check used above.
  const HighsDomain& globaldomain = proof_baseline;

  for (HighsInt i : row_ap.getNonzeros()) {
    double val = row_ap.getValue(i);

    if (std::fabs(val) <= mipsolver.mipdata_->epsilon) continue;

    bool removeValue = std::abs(val) <= mipsolver.mipdata_->feastol;

    if (!removeValue &&
        (globaldomain.col_lower_[i] == globaldomain.col_upper_[i] ||
         mipsolver.isColContinuous(i))) {
      // remove continuous entries and globally fixed entries whenever the
      // local LP's bound is not tighter than the global bound
      if (val > 0)
        removeValue = lp.col_lower[i] - globaldomain.col_lower_[i] <=
                      mipsolver.mipdata_->feastol;
      else
        removeValue = globaldomain.col_upper_[i] - lp.col_upper[i] <=
                      mipsolver.mipdata_->feastol;
    }

    if (removeValue) {
      if (val < 0) {
        if (globaldomain.col_upper_[i] == kHighsInf) {
          hasdualproof = false;
          return;
        }
        upper -= val * globaldomain.col_upper_[i];
      } else {
        if (globaldomain.col_lower_[i] == -kHighsInf) {
          hasdualproof = false;
          return;
        }
        upper -= val * globaldomain.col_lower_[i];
      }

      continue;
    }

    dualproofvals.push_back(val);
    dualproofinds.push_back(i);
  }

  dualproofrhs = double(upper);
  globaldomain.tightenCoefficients(dualproofinds.data(), dualproofvals.data(),
                                   dualproofinds.size(), dualproofrhs);

  mipsolver.mipdata_->debugSolution.checkCut(
      dualproofinds.data(), dualproofvals.data(), dualproofinds.size(),
      dualproofrhs);

  if (!mipsolver.mipdata_->parallelLockActive()) {
    mipsolver.mipdata_->cliquetable.extractCliquesFromCut(
        mipsolver, dualproofinds.data(), dualproofvals.data(),
        dualproofinds.size(), dualproofrhs);
  }
}

void HighsLpRelaxation::storeDualUBProof() {
  assert(last_result_.status == LpStatus::kObjectiveCutoff);

  dualproofinds.clear();
  dualproofvals.clear();

  // Side-thread copies: proofs only against the pristine private baseline
  // and the cutoff the solve actually used (race-free); no context, no
  // proofs.
  if (side_thread_mode_ && !side_thread_proof_domain_) {
    hasdualproof = false;
    dualproofrhs = kHighsInf;
    return;
  }
  if (lpsolver.dualValuesValid()) {
    if (side_thread_proof_domain_) {
      hasdualproof =
          computeDualProof(*side_thread_proof_domain_,
                           side_thread_proof_cutoff_, dualproofinds,
                           dualproofvals, dualproofrhs);
    } else {
      bool use_worker_info =
          worker_ && mipsolver.mipdata_->parallelLockActive();
      hasdualproof =
          computeDualProof(use_worker_info ? worker_->getGlobalDomain()
                                           : mipsolver.mipdata_->getDomain(),
                           use_worker_info ? worker_->upper_limit
                                           : mipsolver.mipdata_->upper_limit,
                           dualproofinds, dualproofvals, dualproofrhs);
    }
  } else {
    hasdualproof = false;
  }

  if (!hasdualproof) dualproofrhs = kHighsInf;
}

bool HighsLpRelaxation::checkDualProof() const {
  if (!hasdualproof) return true;
  if (dualproofrhs == kHighsInf) return false;

  HighsInt len = dualproofinds.size();

  HighsCDouble viol = -dualproofrhs;

  const ModelView lp = getModelView();

  for (HighsInt i = 0; i != len; ++i) {
    HighsInt col = dualproofinds[i];
    if (dualproofvals[i] > 0) {
      if (lp.col_lower[col] == -kHighsInf) return false;
      viol += dualproofvals[i] * lp.col_lower[col];
    } else {
      assert(dualproofvals[i] < 0);
      if (lp.col_upper[col] == kHighsInf) return false;
      viol += dualproofvals[i] * lp.col_upper[col];
    }
  }

  return viol > mipsolver.mipdata_->feastol;
}

bool HighsLpRelaxation::computeDualInfProof(const HighsDomain& globaldomain,
                                            std::vector<HighsInt>& inds,
                                            std::vector<double>& vals,
                                            double& rhs) const {
  if (!hasdualproof) return false;

  assert(std::isfinite(dualproofrhs));

  inds = dualproofinds;
  vals = dualproofvals;
  rhs = dualproofrhs;
  return true;
}

void HighsLpRelaxation::recoverBasis() {
  if (basischeckpoint) {
    setBasis(*basischeckpoint);
    currentbasisstored = true;
  }
}

void HighsLpRelaxation::setObjectiveLimit(double objlim) {
  double offset;
  if (mipsolver.mipdata_->objectiveFunction.isIntegral())
    offset = 0.5 / mipsolver.mipdata_->objectiveFunction.integralScale();
  else
    offset = std::max(1000.0 * mipsolver.mipdata_->feastol,
                      std::abs(objlim) * kHighsTiny);

  // Sticky: every solve carries it as its cutoff (makeRequest; the HiGHS
  // backend writes it to objective_bound for that solve).
  objective_cutoff_ = objlim + offset;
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

bool HighsLpRelaxation::hasCouplingCut(
    const std::vector<char>& isLambda) const {
  const HighsInt ncol = lpsolver.getNumCol();
  const HighsInt nrows = (HighsInt)lprows.size();
  for (HighsInt r = 0; r < nrows; ++r) {
    // Scan ALL rows, not only cuts: some instances (e.g. neos-1109824) carry a
    // MODEL row that already ties lambda to an objective-bearing variable, so a
    // lambda=0 force moves the objective with no cut and no domain change.  The
    // gate must see those, else it wrongly declares the objective frozen.
    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    getRow(r, len, inds, vals);
    bool hasL = false, hasP = false;
    for (HighsInt t = 0; t < len; ++t) {
      const HighsInt c = inds[t];
      if (c >= 0 && c < ncol && c < (HighsInt)isLambda.size() && isLambda[c])
        hasL = true;
      else
        hasP = true;
      if (hasL && hasP) return true;
    }
  }
  return false;
}

HighsLpRelaxation::~HighsLpRelaxation() = default;


// ---- One solve on the solver object ------------------------------------------

namespace {
// Whether a solve with this method and these options runs the simplex,
// which goes through the object's per-solve entry (Highs::resolve);
// interior point, first order, centring and iCrash solves keep
// optimizeLp().  iCrash overrides any method.
bool solvesBySimplex(const LpMethod method, const HighsOptions& options) {
  if (options.run_centring || options.icrash) return false;
  if (method == LpMethod::kDualSimplex || method == LpMethod::kPrimalSimplex)
    return true;
  if (method != LpMethod::kDefault) return false;
  return options.solver == kSimplexString ||
         options.solver == kHighsChooseString;
}

LpSolutionStatus solutionStatusOf(const HighsInt status) {
  if (status == kSolutionStatusFeasible) return LpSolutionStatus::kFeasible;
  if (status == kSolutionStatusInfeasible) return LpSolutionStatus::kInfeasible;
  return LpSolutionStatus::kNone;
}
}  // namespace

LpReturn HighsLpRelaxation::applyRequest(const LpSolveRequest& request,
                                         SavedOptions& saved) {
  const HighsOptions& options = lpsolver.getOptions();
  HighsStatus status = HighsStatus::kOk;
  saved = SavedOptions();
  if (request.time_limit < kLpInf) {
    saved.time_limit = options.time_limit;
    saved.time_limit_set = true;
    // Never negative: IPX and HiPO read a negative limit as "none".
    status = worseStatus(
        status, lpsolver.setOptionValue(
                    "time_limit",
                    std::max(lpsolver.getRunTime() + request.time_limit, 0.0)));
  }
  if (request.objective_cutoff < kLpInf) {
    saved.objective_bound = options.objective_bound;
    saved.objective_bound_set = true;
    status = worseStatus(status, lpsolver.setOptionValue(
                                     "objective_bound", request.objective_cutoff));
  }
  if (request.method != LpMethod::kDefault) {
    saved.solver = options.solver;
    saved.solver_set = true;
    switch (request.method) {
      case LpMethod::kDefault:
        break;
      case LpMethod::kDualSimplex:
      case LpMethod::kPrimalSimplex: {
        status = worseStatus(status,
                             lpsolver.setOptionValue("solver", kSimplexString));
        const HighsInt strategy = request.method == LpMethod::kDualSimplex
                                      ? kSimplexStrategyDual
                                      : kSimplexStrategyPrimal;
        // Only an actual change is written (and restored): setOptionValue
        // is a linear option-name scan, and a node LP passes its method on
        // every re-solve.
        if (options.simplex_strategy != strategy) {
          saved.simplex_strategy = options.simplex_strategy;
          saved.simplex_strategy_set = true;
          status = worseStatus(
              status, lpsolver.setOptionValue("simplex_strategy", strategy));
        }
        break;
      }
      case LpMethod::kBarrier:
        status = worseStatus(status,
                             lpsolver.setOptionValue("solver", barrier_solver_));
        break;
      case LpMethod::kFirstOrder:
        status = worseStatus(status,
                             lpsolver.setOptionValue("solver", kPdlpString));
        break;
    }
  }
  return lpReturn(status);
}

void HighsLpRelaxation::restoreRequest(const SavedOptions& saved) {
  if (saved.time_limit_set)
    lpsolver.setOptionValue("time_limit", saved.time_limit);
  if (saved.objective_bound_set)
    lpsolver.setOptionValue("objective_bound", saved.objective_bound);
  if (saved.simplex_strategy_set)
    lpsolver.setOptionValue("simplex_strategy", saved.simplex_strategy);
  if (saved.solver_set) lpsolver.setOptionValue("solver", saved.solver);
}

void HighsLpRelaxation::armCallback(const LpSolveRequest& request,
                                    const double work_stop) {
  stop_work_ = work_stop;
  stop_flag_ = request.interrupt;
  stop_work_fired_ = false;
  stop_flag_fired_ = false;
  if (!(work_stop < kLpInf) && stop_flag_ == nullptr) {
    disarmCallback();
    return;
  }
  if (!callback_installed_) {
    HighsLpRelaxation* self = this;
    lpsolver.setCallback(
        [self](int callback_type, const std::string&,
               const HighsCallbackOutput*, HighsCallbackInput* data_in,
               void*) {
          const bool fired =
              callback_type == kCallbackSimplexInterrupt &&
              self->lpsolver.cumulativeSyntheticTick() > self->stop_work_;
          const bool flag = self->stop_flag_ != nullptr &&
                            self->stop_flag_->load(std::memory_order_relaxed);
          if (flag) {
            self->stop_flag_fired_ = true;
          } else if (fired && !self->stop_flag_fired_) {
            self->stop_work_fired_ = true;
          }
          data_in->user_interrupt = fired || flag;
        },
        nullptr);
    callback_installed_ = true;
  }
  lpsolver.startCallback(kCallbackSimplexInterrupt);
  // The interrupt point of the interior point serves the flag; the work
  // stop is simplex-only (the interior point counts no ticks).
  if (stop_flag_ != nullptr)
    lpsolver.startCallback(kCallbackIpmInterrupt);
  else
    lpsolver.stopCallback(kCallbackIpmInterrupt);
  callback_started_ = true;
}

void HighsLpRelaxation::disarmCallback() {
  if (!callback_started_) return;
  lpsolver.stopCallback(kCallbackSimplexInterrupt);
  lpsolver.stopCallback(kCallbackIpmInterrupt);
  callback_started_ = false;
}

bool HighsLpRelaxation::setUpOf(void* data, const bool begin) {
  HighsLpRelaxation& self = *static_cast<HighsLpRelaxation*>(data);
  SolveSetUp& set_up = self.set_up_;
  if (set_up.request == nullptr || set_up.applied == begin) return true;
  if (begin) {
    set_up.applied = true;
    // The time spent since the call began (the engine's routes) comes off
    // the request's time limit
    LpSolveRequest request = *set_up.request;
    if (request.time_limit < kLpInf)
      request.time_limit = std::max(
          0.0, request.time_limit -
                   std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - set_up.since)
                       .count());
    if (self.applyRequest(request, set_up.saved) == LpReturn::kError)
      return false;
    self.armCallback(*set_up.request, set_up.work_stop);
  } else {
    set_up.applied = false;
    self.disarmCallback();
    self.restoreRequest(set_up.saved);
    set_up.saved = SavedOptions();
  }
  return true;
}

double HighsLpRelaxation::workClockOf(const void* data) {
  return static_cast<const HighsLpRelaxation*>(data)
      ->lpsolver.cumulativeSyntheticTick();
}

void HighsLpRelaxation::fillResult(const HighsStatus call_status,
                                   LpSolveResult& result) const {
  const BeersSimplexAnswerNote& note = lpsolver.simplexAnswerNote();
  if (note.path == BeersSimplexAnswerNote::kUnanswered) {
    // The simplex solver's own path left the request unanswered: no
    // status, no solution, the trivial bound of the model's sense, and the
    // iterations it spent (until the next solve)
    result = LpSolveResult();
    result.status = LpStatus::kUnknown;
    result.call_status = LpReturn::kError;
    result.native_status = static_cast<int>(HighsModelStatus::kSolveError);
    result.objective =
        lpsolver.getLp().sense_ == ObjSense::kMaximize ? kLpInf : -kLpInf;
    result.basis_valid = lpsolver.basisValid();
    result.simplex_iterations =
        std::max<LpCount>(0, lpsolver.getInfo().simplex_iteration_count);
    result.ipm_iterations = 0;
    result.crossover_iterations = 0;
    result.primal_status = LpSolutionStatus::kNone;
    result.dual_status = LpSolutionStatus::kNone;
    result.max_primal_infeasibility = kLpInf;
    result.max_dual_infeasibility = kLpInf;
    result.route = LpSolveRoute::kDeclined;
    return;
  }
  const HighsModelStatus model_status = lpsolver.getModelStatus();
  const HighsInfo& info = lpsolver.getInfo();
  result.call_status = lpReturn(call_status);
  result.native_status = static_cast<int>(model_status);
  result.status = HighsLpBackend::statusFromHighs(model_status);
  if (model_status == HighsModelStatus::kModelEmpty) {
    // No columns, so every row activity is 0: infeasible iff some row's
    // bounds exclude 0 (beyond the primal feasibility tolerance).
    const HighsLp& lp = lpsolver.getLp();
    const double tol = solved_primal_tolerance_ >= 0
                           ? solved_primal_tolerance_
                           : lpsolver.getOptions().primal_feasibility_tolerance;
    result.status = LpStatus::kOptimal;
    for (HighsInt i = 0; i < lp.num_row_; i++)
      if (lp.row_lower_[i] > tol || lp.row_upper_[i] < -tol) {
        result.status = LpStatus::kInfeasible;
        break;
      }
  }
  if (model_status == HighsModelStatus::kInterrupt && stop_work_fired_ &&
      !stop_flag_fired_)
    result.status = LpStatus::kWorkLimit;
  result.objective = info.objective_function_value;
  // An LP without columns: its objective is the offset (HiGHS invalidates
  // its info and reports 0).
  if (model_status == HighsModelStatus::kModelEmpty)
    result.objective = lpsolver.getLp().offset_;
  result.primal_status = solutionStatusOf(info.primal_solution_status);
  result.dual_status = solutionStatusOf(info.dual_solution_status);
  result.basis_valid = info.basis_validity == kBasisValidityValid;
  // HiGHS reports an unknown measure as kHighsIllegalInfeasibilityMeasure,
  // which is +infinity: the neutral kLpInf.
  result.max_primal_infeasibility = info.max_primal_infeasibility;
  result.max_dual_infeasibility = info.max_dual_infeasibility;
  result.simplex_iterations = info.simplex_iteration_count;
  result.ipm_iterations = info.ipm_iteration_count;
  result.crossover_iterations = info.crossover_iteration_count;
  if (call_status == HighsStatus::kError) {
    // The call can fail before solving, leaving the previous solve's model
    // status and info in place: report none of it.  native_status keeps
    // the raw model status for diagnostics.
    result.status = LpStatus::kError;
    result.objective = kLpInf;
    result.primal_status = LpSolutionStatus::kNone;
    result.dual_status = LpSolutionStatus::kNone;
    result.max_primal_infeasibility = kLpInf;
    result.max_dual_infeasibility = kLpInf;
    result.simplex_iterations = -1;
    result.ipm_iterations = -1;
    result.crossover_iterations = -1;
  }
  if (note.path == BeersSimplexAnswerNote::kOwn) {
    // Answered by the simplex solver's own path: a stop at the request's
    // work stop is the work limit
    if (note.work_stop && model_status == HighsModelStatus::kInterrupt)
      result.status = LpStatus::kWorkLimit;
    result.max_step_work = note.max_step_work;
    result.route = LpSolveRoute::kSpecialised;
  }
}

LpStatus HighsLpRelaxation::resultStatus() const {
  const BeersSimplexAnswerNote& note = lpsolver.simplexAnswerNote();
  if (note.path == BeersSimplexAnswerNote::kUnanswered) return LpStatus::kUnknown;
  const HighsModelStatus model_status = lpsolver.getModelStatus();
  LpStatus status = HighsLpBackend::statusFromHighs(model_status);
  if (model_status == HighsModelStatus::kModelEmpty) {
    const HighsLp& lp = lpsolver.getLp();
    const double tol = solved_primal_tolerance_ >= 0
                           ? solved_primal_tolerance_
                           : lpsolver.getOptions().primal_feasibility_tolerance;
    status = LpStatus::kOptimal;
    for (HighsInt i = 0; i < lp.num_row_; i++)
      if (lp.row_lower_[i] > tol || lp.row_upper_[i] < -tol) {
        status = LpStatus::kInfeasible;
        break;
      }
  }
  if (model_status == HighsModelStatus::kInterrupt &&
      ((stop_work_fired_ && !stop_flag_fired_) ||
       (note.path == BeersSimplexAnswerNote::kOwn && note.work_stop)))
    status = LpStatus::kWorkLimit;
  return status;
}

LpStatus HighsLpRelaxation::currentLpStatus() const {
  if (lpsolver.simplexAnswerNote().path != BeersSimplexAnswerNote::kUnanswered &&
      lpsolver.getModelStatus() == HighsModelStatus::kNotset)
    return LpStatus::kNotSolved;
  return resultStatus();
}

bool HighsLpRelaxation::solveInfoCurrent() const {
  if (lpsolver.simplexAnswerNote().path == BeersSimplexAnswerNote::kUnanswered)
    return true;
  if (lpsolver.getModelStatus() == HighsModelStatus::kNotset) return false;
  return lpsolver.getInfo().valid;
}

LpReturn HighsLpRelaxation::solveState(LpSolveResult& state) const {
  state = LpSolveResult();
  // An unanswered request reads so until the next solve
  if (lpsolver.simplexAnswerNote().path ==
      BeersSimplexAnswerNote::kUnanswered) {
    fillResult(HighsStatus::kOk, state);
    return LpReturn::kOk;
  }
  // No solve outcome (nothing loaded, never solved, or invalidated by an
  // edit): report nothing.  This also avoids HighsInfo::valid, which HiGHS
  // leaves uninitialised until the first model load.
  if (lpsolver.getModelStatus() == HighsModelStatus::kNotset) {
    state.native_status = static_cast<int>(HighsModelStatus::kNotset);
    state.status = LpStatus::kNotSolved;
    return LpReturn::kWarning;
  }
  fillResult(HighsStatus::kOk, state);
  return lpsolver.getInfo().valid ? LpReturn::kOk : LpReturn::kWarning;
}

LpReturn HighsLpRelaxation::solveRequest(const LpSolveRequest& request,
                                         LpSolveResult& result) {
  // The work stop on the synthetic tick clock (the relaxation's effort):
  // the request's deadline (a work limit counts from this solve's start).
  const double effort_now = lpsolver.cumulativeSyntheticTick();
  const double work_stop =
      std::min(request.work_limit < kLpInf ? effort_now + request.work_limit
                                           : kLpInf,
               request.work_deadline < kLpInf ? request.work_deadline : kLpInf);
  // Diagnostic (BEERS_LP_DUMP): the selected requests of this LP.
  LpRequestDumpTicket dump;
  if (lpRequestDumpActive()) lpRequestDumpBefore(lpsolver, request, dump);
  result = LpSolveResult();
  // A cutoff in the maximisation sense is refused before any work (the
  // LP relaxation minimises).
  if (request.objective_cutoff < kLpInf &&
      lpsolver.getLp().sense_ == ObjSense::kMaximize) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    last_result_ = result;
    if (dump.selected) lpRequestDumpAfter(lpsolver, result, dump);
    return LpReturn::kError;
  }
  // One clock read per solve: the set-up of a solve that reads the
  // options takes the time since off the request's time limit.
  const auto whole_start = std::chrono::steady_clock::now();
  // Restores the request's option overrides and stops the callback on
  // every exit.
  struct Scope {
    HighsLpRelaxation& self;
    ~Scope() {
      self.disarmCallback();
      self.restoreRequest(self.set_up_.saved);
      self.set_up_ = SolveSetUp();
      self.stop_flag_ = nullptr;
      self.stop_work_ = kLpInf;
    }
  } scope{*this};
  const LpSolveRequest& native_request = request;
  // An LP whose simplex solver takes hinted requests by its own routes:
  // every request goes to them first.  A simplex request leaves the
  // options and the callback to the object's set-up call (setUpOf), made
  // only for a solve that reads them; any other request is set up here.
  const bool routed =
      lpsolver.simplexTakesHints(kLpHintBilevelPairTree) ||
      lpsolver.simplexTakesHints(kLpHintBilevelCleanup);
  const bool by_simplex =
      solvesBySimplex(request.method, lpsolver.getOptions());
  const bool deferred_set_up = routed && by_simplex;
  set_up_.request = &native_request;
  set_up_.since = whole_start;
  set_up_.work_stop = work_stop;
  set_up_.applied = false;
  if (!deferred_set_up && !setUpOf(this, true)) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    last_result_ = result;
    if (dump.selected) lpRequestDumpAfter(lpsolver, result, dump);
    return LpReturn::kError;
  }
  stop_work_fired_ = false;
  stop_flag_fired_ = false;
  HighsStatus call_status;
  if (routed || by_simplex) {
    BeersSimplexRequest simplex_request;
    simplex_request.entry = BeersSimplexEntry::kOptimizeLp;
    simplex_request.hints = native_request.hints;
    simplex_request.start = native_request.start == LpStart::kCold
                                ? BeersSimplexStart::kCold
                                : BeersSimplexStart::kWarm;
    simplex_request.method =
        native_request.method == LpMethod::kDualSimplex
            ? BeersSimplexMethod::kDual
        : native_request.method == LpMethod::kPrimalSimplex
            ? BeersSimplexMethod::kPrimal
            : BeersSimplexMethod::kDefault;
    simplex_request.time_limit = native_request.time_limit;
    simplex_request.objective_cutoff = native_request.objective_cutoff;
    simplex_request.interrupt = native_request.interrupt;
    if (deferred_set_up) {
      simplex_request.set_up = &HighsLpRelaxation::setUpOf;
      simplex_request.set_up_data = this;
    }
    // Every routed request carries its work stop, and the clock (the
    // routes report their work on it)
    if (routed) {
      if (work_stop < kLpInf) simplex_request.work_stop = work_stop;
      simplex_request.work_clock = &HighsLpRelaxation::workClockOf;
      simplex_request.work_clock_data = this;
    }
    call_status = lpsolver.resolve(simplex_request);
  } else {
    call_status = lpsolver.optimizeLp();
  }
  solved_primal_tolerance_ = lpsolver.getOptions().primal_feasibility_tolerance;
  fillResult(call_status, result);
  result.work = lpsolver.cumulativeSyntheticTick() - effort_now;
  // The wall time only for the diagnostics that read it
  static const bool slow_log = lpSlowLogActive();
  if (dump.selected || slow_log)
    result.seconds = std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - whole_start)
                         .count();
  last_result_ = result;
  if (dump.selected) lpRequestDumpAfter(lpsolver, result, dump);
  if (slow_log) lpSlowLogNote(request, result, result.seconds);
  return result.call_status;
}

LpReturn HighsLpRelaxation::solveTraced(const LpSolveRequest& request,
                                        LpSolveResult& result) {
  return solveRequest(request, result);
}

HighsLpRelaxation::Status HighsLpRelaxation::run(bool resolve_on_error) {
  // Every solve below carries makeRequest()'s per-solve fields: the time the
  // MIP has left (HiGHS adds its run clock, as the cumulative time_limit
  // this replaced did), the objective cutoff and the work deadline.
  const bool valid_basis = lpsolver.basisValid();
  // Diagnostic (BEERS_LP_DUMP): the first solve of the main MIP's root LP
  // is the request class "root".
  LpRequestDumpScope dump_scope(
      !this->solved_first_lp && !mipsolver.submip && !side_thread_mode_ &&
              !mipsolver.mipdata_->lps.empty() &&
              this == &mipsolver.mipdata_->lps[0]
          ? LpRequestClass::kRoot
          : LpRequestClass::kNone);

  if (mipsolver.profiling_->mip_ && !mipsolver.submip &&
      !this->solved_first_lp) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - start first LP solve (with%s basis)\n",
                 mipsolver.timer_.read(), valid_basis ? "" : "out");
  }
  // Determine the solver
  //
  // Currently use simplex by default, unless IPM is requested
  // explicitly and there is no basis. Later pass mip_lp_solver and
  // take action on failure in SolveLp.  Every solve names its method, so
  // the configured default never decides (setDefaultMethod).
  const bool use_ipm =
      !valid_basis && useIpm(mipsolver.options_mip_->mip_lp_solver);
  bool use_simplex = !use_ipm;
  // The call status of the solve whose outcome run() maps.
  LpReturn callstatus = LpReturn::kOk;
  if (use_ipm) {
    assert(!valid_basis);
    mipsolver.profiling_->solveCall("LP1", mipsolver.submip);
    // The barrier solver (IPX or HiPO, from mip_lp_solver) was chosen at
    // set-up.
    callstatus =
        solveLpWith(LpMethod::kBarrier, kLpHintNone, /*trace=*/true)
            .call_status;
    if (callstatus == LpReturn::kError) {
      highsLogDev(
          mipsolver.options_mip_->log_options, HighsLogType::kInfo,
          "HighsLpRelaxation::run HiPO has failed : status = %s Try IPX\n",
          lpStatusToString(currentLpStatus()));
      use_simplex = true;
      // The simplex fallback (possibly a race) solves this root, not the IPM.
      if (!this->solved_first_lp) root_lp_method_ = "dual simplex";
    } else if (!this->solved_first_lp) {
      // The Relaxation row's count for an IPM root: its own iterations (the
      // simplex count below stays -1 on this path).
      LpSolveResult state;
      solveState(state);
      root_lp_method_iters_ = (HighsInt)state.ipm_iterations;
    }
  }
  // Solve a COLD main-MIP LP that has NO OBJECTIVE with the PRIMAL simplex.
  //
  // WHY.  Presolve absorbs every nonzero cost into the objective offset on some
  // KKT models (neos-873061: HiGHS itself reports "Initially have 0 nonzero
  // costs ( 0%) but perturb as if max cost was 1", and the whole bound
  // 258644.419889 IS the offset).  With c == 0 the LP is a pure FEASIBILITY
  // problem and every primal-feasible basis is optimal.
  //
  //   * Primal simplex spends its work in phase 1, whose merit function -- the
  //     sum of primal infeasibilities -- is real and decreases monotonically.
  //     Phase 2 then finds all reduced costs zero and stops at once.
  //   * Dual simplex maintains dual feasibility and drives toward primal
  //     feasibility using THE DUAL OBJECTIVE as its merit function.  With
  //     c == 0 every basis is trivially dual feasible, the dual objective is
  //     identically CONSTANT, and the dual ratio test -- reduced cost over
  //     pivot element -- ties at 0 for every candidate.  The algorithm has no
  //     descent measure left, so only HiGHS's artificial cost perturbation
  //     breaks the ties: it invents a random objective and chases it.  On
  //     neos-873061 that is 49k degenerate pivots creeping -6.4e-3 -> -5.3e-3
  //     before "Perturbation cleanup" resets it to exactly 0.
  //
  // Dual simplex's advantage is warm-starting a basis that stays dual feasible
  // after a bound change, which is why node re-solves keep it.  At a COLD root
  // with c == 0 that advantage is vacuous.  Hence the two guards: !valid_basis
  // (cold only) and the c == 0 scan.
  //
  // Measured: neos-873061_50_50 132156 -> 8488 iters, root LP 33.24 -> 1.94s;
  // over the 9 of 434 curated instances with c == 0, geomean 0.774 (shift 1),
  // 91.93 -> 31.73s total, 0 objective mismatches, 9/9 solved both arms.
  //
  // REFUTED, do not retry: applying primal to EVERY cold LP (131 instances,
  // geomean 1.124, 90 -> 86 solved, 4 new timeouts), and any STATIC STRUCTURAL
  // gate -- ex9_0_100, the worst regression there, has the same root-LP
  // fingerprint (all |a_ij| = 1, unit costs) as cvs16r128-89_0_100, a win.
  // c == 0 is the only signal causally tied to the pathology.
  // The simplex variant of this solve: the configured one, or primal for a
  // cold zero-cost root (per solve; the configured variant is untouched).
  LpMethod simplex_method = simplex_method_;
  if (use_simplex && !valid_basis && !mipsolver.submip &&
      !side_thread_mode_) {
    const ModelView l = getModelView();
    bool fire = true;
    for (HighsInt c = 0; c < l.num_col; c++)
      if (l.col_cost[c] != 0.0) {
        fire = false;
        break;
      }
    if (fire && simplex_method_ != LpMethod::kPrimalSimplex) {
      simplex_method = LpMethod::kPrimalSimplex;
      if (!this->solved_first_lp) root_lp_method_ = "primal simplex";
    }
  }
  if (use_simplex) {
    // Side-thread copies (parallel root-probe workers) must not mutate the
    // shared profiling object (setSubMip flips shared state).
    if (!side_thread_mode_) {
      const bool profiling_submip = mipsolver.profiling_->isSubMip();
      mipsolver.profiling_->setSubMip(mipsolver.submip);
      if (mipsolver.profiling_->running(kSubSolverSubMip))
        printf(
            "HighsLpRelaxation::run Sub-MIP sub-solver clock running on "
            "thread "
            "%2d and this is %sMIP\n",
            int(mipsolver.profiling_->myThread()),
            mipsolver.submip ? "sub-" : "");
      mipsolver.profiling_->setSubMip(profiling_submip);
      mipsolver.profiling_->solveCall("LP2", mipsolver.submip);
    }
    static const bool _slvprof = std::getenv("BEERS_NODE_PROFILE") != nullptr;
    const double _ts = (_slvprof && node_resolve_active_) ? mipsolver.timer_.read() : 0.0;
    if (rootRaceEligible(valid_basis, use_simplex))
      callstatus = runRootRace(makeRequest(simplex_method)).call_status;
    else
      callstatus = solveLpWith(simplex_method,
                               valid_basis ? kLpHintNone : kLpHintColdStart,
                               /*trace=*/true)
                       .call_status;
    // Before any status warning below can print into a live Root row.
    if (root_lp_done_hook_) {
      root_lp_done_hook_();
      root_lp_done_hook_ = nullptr;
    }
    if (_slvprof && node_resolve_active_)
      mipsolver.mipdata_->node_lp_solve_time_ += mipsolver.timer_.read() - _ts;
  }
  if (mipsolver.profiling_->mip_ && !mipsolver.submip &&
      !this->solved_first_lp) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "MIP-Timing: %11.2g - finish first LP solve\n",
                 mipsolver.timer_.read());
  }
  this->solved_first_lp = true;
  // The outcome as the LP reports it (raw counts and maxima, also after a
  // failed call).
  LpSolveResult info;
  // The solve's result is the state the object reports after it, except
  // after a failed call (the state then reports the object's own status)
  if (callstatus != LpReturn::kError)
    info = last_result_;
  else
    solveState(info);
  HighsInt itercount = -1;
  if (use_simplex) {
    itercount = std::max(HighsInt{0}, (HighsInt)info.simplex_iterations) +
                root_work_credit_iters_;
    root_work_credit_iters_ = 0;
    numlpiters += itercount;

  }

  if (callstatus == LpReturn::kError) {
    lpsolver.clearSolver();

    if (resolve_on_error && allow_recovery_resolve_) {
      // still an error: now try to solve with presolve from scratch
      setSimplexMethod(LpMethod::kDualSimplex);
      setPresolve(true);
      auto retval = run(false);
      setPresolve(false);

      return retval;
    }

    recoverBasis();

    return Status::kError;
  }

  // An LP without columns (HiGHS: kModelEmpty after any solve) took the
  // unexpected-status branch, whatever its rows say; keep that.  HiGHS's
  // kObjectiveTarget (merged into kUnknown) needs objective_target, which
  // no relaxation sets.
  const bool model_empty = lpsolver.getNumCol() == 0;
  switch (model_empty ? LpStatus::kError : info.status) {
    case LpStatus::kObjectiveCutoff:
      ++numSolved;
      if (itercount >= 0)
        avgSolveIters +=
            (itercount - avgSolveIters) / static_cast<double>(numSolved);

      // Side-thread proof handling lives inside storeDualUBProof: with a
      // proof context it builds against the thread-private baseline,
      // without one it declines (never the LIVE global domain -- that read
      // was a TSAN-confirmed race).
      storeDualUBProof();
      return Status::kInfeasible;
    case LpStatus::kInfeasible: {
      ++numSolved;
      if (itercount >= 0)
        avgSolveIters +=
            (itercount - avgSolveIters) / static_cast<double>(numSolved);

      // See kObjectiveBound: side-thread proof handling inside the store.
      storeDualInfProof();
      if (true || checkDualProof()) return Status::kInfeasible;
      // /printf("infeasibility proof not valid\n");
      hasdualproof = false;
      return Status::kError;
    }
    case LpStatus::kUnbounded:
      // If unboundedness is detected in the presolved LP, then
      // postsolve cannot be run, so there is no basis. Returning
      // Status::kError as a result yielded #1962, where the root node
      // is unbounded.
      if (!info.basis_valid)
        highsLogUser(mipsolver.options_mip_->log_options,
                     HighsLogType::kWarning,
                     "HighsLpRelaxation::run LP is unbounded with no basis, "
                     "but not returning Status::kError\n");
      if (info.primal_status == LpSolutionStatus::kFeasible &&
          !side_thread_mode_) {
        if (!mipsolver.mipdata_->parallelLockActive() || !worker_) {
          mipsolver.mipdata_->trySolution(colValues(),
                                          kSolutionSourceUnbounded);
        } else {
          worker_->trySolution(colValues(), kSolutionSourceUnbounded);
        }
      }

      return Status::kUnbounded;
    case LpStatus::kUnknown:
      if (!info.basis_valid) return Status::kError;
      // fall through
    case LpStatus::kOptimal:
      assert(info.max_primal_infeasibility >= 0);
      assert(info.max_dual_infeasibility >= 0);
      ++numSolved;
      recordCouplingStats();
      if (itercount >= 0)
        avgSolveIters +=
            (itercount - avgSolveIters) / static_cast<double>(numSolved);
      if (info.max_primal_infeasibility <= mipsolver.mipdata_->feastol &&
          info.max_dual_infeasibility <= mipsolver.mipdata_->feastol)
        return Status::kOptimal;

      if (info.max_primal_infeasibility <= mipsolver.mipdata_->feastol)
        return Status::kUnscaledPrimalFeasible;

      if (info.max_dual_infeasibility <= mipsolver.mipdata_->feastol)
        return Status::kUnscaledDualFeasible;

      if (info.status == LpStatus::kOptimal)
        return Status::kUnscaledInfeasible;

      return Status::kError;
    case LpStatus::kIterationLimit: {
      if (!mipsolver.submip && resolve_on_error && allow_recovery_resolve_) {
        // M7: recover from the iteration limit with an interior point solve
        // of the same LP on a second instance of the same backend, then
        // re-solve from its basis.
        std::unique_ptr<LpSolverInterface> ipm =
            createLpSolver(LpNodeEngine::kNone);
        assert(ipm);
        selectHostSimplexSolver(*ipm, *mipsolver.options_mip_);
        // check if only root presolve is allowed
        const bool use_presolve =
            !mipsolver.options_mip_->mip_root_presolve_only;
        // Determine the solver
        const std::string mip_ipm_solver =
            mipsolver.options_mip_->mip_ipm_solver;
        // Currently use HiPO by default and take action on failure
        // here. Later pass mip_ipm_solver and take action on failure in
        // solveLp
        bool use_hipo =
            /*
      #ifdef HIPO
            // Later use HiPO by default
            mip_ipm_solver == kHighsChooseString ||
      #endif
            */
            mip_ipm_solver == kHipoString;
        // HiGHS-only set-up: profiling target, the MIP's solve entry, and
        // which barrier solver (Later still, pass mip_ipm_solver and take
        // action on failure in solveLp).
        HighsLpBackend* ipm_backend = HighsLpBackend::from(ipm.get());
        if (ipm_backend) {
          ipm_backend->setProfiling(mipsolver.profiling_);
          ipm_backend->setEntry(HighsLpEntry::kOptimizeLp);
          ipm_backend->setBarrierSolver(use_hipo ? kHipoString : kIpxString);
        }
        LpSettings ipm_settings;
        // Silent on every backend, not only by the HiGHS backend's default.
        ipm_settings.output = LpToggle::kOff;
        // Without root-only presolve the backend's own choice (HiGHS:
        // "choose", its default).
        if (!use_presolve) ipm_settings.presolve = LpToggle::kOff;
        ipm_settings.method = LpMethod::kBarrier;
        // todo @ Julian : If you remove this you can see the looping on
        // istanbul-no-cutoff
        ipm_settings.iteration_limit = info.simplex_iterations;
        ipm->configure(ipm_settings);
        {
          LpModel model;
          HighsLpBackend::fromHighsLp(lpsolver.getLp(), model);
          ipm->loadModel(std::move(model));
        }
        LpSolveRequest ipm_request;
        ipm_request.ipm_iteration_limit = 200;
        // With the node-LP engine the re-solve below (run(false)) is the
        // engine's, so it finishes the solve from the crossover basis: the
        // interior point instance runs no simplex clean-up of its own.
        if (lpNodeEngineFromOptions(*mipsolver.options_mip_) ==
            LpNodeEngine::kBeersLp)
          ipm_request.crossover_cleanup = LpToggle::kOff;
        // Each recovery solve gets the time the MIP has left, as every other
        // solve of the relaxation (makeRequest); false when none is left.
        // Without it, an iteration limit hit late in the run started an
        // unlimited IPX + crossover: supportcase6 (m 65.8k) ran 44-79 s per
        // recovery and finished at 372 s against -t 300.
        auto setRecoveryTimeLimit = [&]() {
          ipm_request.time_limit = makeRequest(LpMethod::kBarrier).time_limit;
          return ipm_request.time_limit > 0;
        };
        if (!setRecoveryTimeLimit()) return Status::kError;
        LpSolveResult ipm_result;
        mipsolver.profiling_->solveCall("LP3", mipsolver.submip);
        ipm->solve(ipm_request, ipm_result);
        if (use_hipo && !ipm->basisValid()) {
          // HiPO has failed to get a solution, so try IPX
          highsLogDev(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                      "HighsLpRelaxation::run HiPO has failed to get a valid "
                      "basis: status = %s Try IPX\n",
                      lpStatusToString(ipm_result.status));
          if (ipm_backend) ipm_backend->setBarrierSolver(kIpxString);
          ipm->configure(ipm_settings);
          mipsolver.profiling_->solveCall("LP4", mipsolver.submip);
          if (!setRecoveryTimeLimit()) return Status::kError;
          ipm->solve(ipm_request, ipm_result);
        }
        // Stopped by the time limit: no recovery (the re-solve would start
        // from whatever basis IPX left, with no time to run).
        if (ipm_result.status == LpStatus::kTimeLimit) return Status::kError;
        LpBasis ipm_basis;
        ipm->getBasis(ipm_basis);
        // (without its clean-up, an interior point solve that ended without
        // a basis leaves the relaxation's own basis to start from)
        if (ipm_basis.valid || ipm_request.crossover_cleanup != LpToggle::kOff)
          setBasis(ipm_basis);
        return run(false);
      }

      // printf("error: lpsolver reached iteration limit\n");
      return Status::kError;
    }
    case LpStatus::kTimeLimit:
      return Status::kError;
    case LpStatus::kWorkLimit:
    case LpStatus::kInterrupted:
      // a heuristic's work deadline (complementarityLns) stopped the solve
      // on purpose: an error for the search, but not an unexpected status
      return Status::kError;
    default:
      // printf("error: lpsolver stopped with unexpected status %"
      // HIGHSINT_FORMAT "\n",
      //        (HighsInt)model_status);
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kWarning,
                   "LP solved to unexpected status: %s\n",
                   model_empty ? "Empty" : lpStatusToString(info.status));
      return Status::kError;
  }
}

// ---------------------------------------------------------------------------
// Root LP racing (docs/root_lp_racing.md)
//
// Measured 2026-09-23 on the ten heaviest-root curated instances: no single
// algorithm wins even half of them (dual simplex 4, IPX 5 incl. two that
// nothing else finishes, HiPO 2), with 2-10x margins.  The race picks the
// winner per instance without a rule.  Only the main MIP's FIRST basis-less
// root solve races (node LPs and re-solves are warm dual simplex); the
// bilevel gate keeps the plain-MIP path byte-identical; j = 1 never enters
// this code, so -j 1 behaviour is today's.
//
// Static grace period (user decision 2026-09-23): the extra lanes start only
// after dual simplex has run kRootRaceGraceSecs (1.0) without finishing.  On the curated set ~400 of 434 root LPs finish inside
// it and pay nothing; the heavy ones lose at most the grace.  Wall-clock
// based, hence nondeterministic; to be moved to ticks later.
namespace {
struct RootRaceShared {
  // Stops the dual simplex on the relaxation (a lane has won).
  std::atomic<bool> dual_stop{false};
  // Stops the lanes (the race is decided, or the MIP's deadline passed).
  std::atomic<bool> lane_stop{false};
  std::atomic<int> winner{-1};  // 0 = dual simplex on lpsolver, k = lane k
};
// When a HiGHS lane's IPM phase ended.  IPX and HiPO pass the iteration
// number to the IPM interrupt callback only from IPM iterations; crossover
// (IPX's, which HiPO also runs) and IPX's inner linear solves call it with
// -1.  So the last callback with a count >= 0 marks the end of IPM.  Another
// backend has no such hook: its lane reports its whole wall as IPM.
struct RootRaceLaneClock {
  std::atomic<double> ipm_end{-1.0};
};
// A lane is an LpSolverInterface of the relaxation's backend, created
// through the factory and configured like the relaxation (its LpSettings,
// plus the HiGHS relaxation tuning on the HiGHS backend), that solves a copy
// of the LP by its own method.
struct RootRaceLane {
  std::string name;
  LpMethod method = LpMethod::kBarrier;
  HighsInt threads = 1;
  std::unique_ptr<LpSolverInterface> lp;
  // The engine instance that finished a barrier lane's crossover basis
  // (nullptr: the lane's own answer), and its simplex iterations.
  std::unique_ptr<LpSolverInterface> finish;
  LpCount finish_iterations = 0;
  std::shared_ptr<RootRaceLaneClock> clock =
      std::make_shared<RootRaceLaneClock>();
  std::unique_ptr<HighsProfiling> profiling;
  LpSolveResult result;
  bool ran = false;
  double ipm_wall = 0.0;
  double crossover_wall = 0.0;
  double wall = 0.0;
  std::thread thread;
};
constexpr double kRootRaceGraceSecs = 1.0;
// Largest LP that is raced (memory gate: every lane holds a copy).
constexpr double kRootRaceMaxNnz = 50e6;
// The per-lane trace is -V output; the default log carries the method list
// (Configuration), the "Start ... root relaxation" line and the winner in
// the Relaxation row.
bool rootRaceLog() {
  static const bool v = ::beers::util::beers_verbose();
  return v;
}
std::string raceSecs(double t) {
  char b[32];
  std::snprintf(b, sizeof(b), "%.2fs", t);
  return b;
}
// Display name of a lane / method, as the log prints it mid-sentence.
std::string rootLpMethodLabel(const std::string& name) {
  if (name == "ipx") return "IPX";
  if (name == "hipo") return "HiPO";
  if (name == "barrier") return "barrier";
  if (name == "primal") return "primal simplex";
  return "dual simplex";
}
// Lane set beside the dual simplex, which is implicit and always runs on
// lpsolver: IPX and HiPO (a primal-simplex lane was measured out, and more
// lanes are not better, docs/root_lp_racing.md).  A name the backend does
// not offer is skipped.
const std::vector<std::string>& rootRaceLaneNames() {
  static const std::vector<std::string> names{"ipx", "hipo"};
  return names;
}
// Whether lane `name` can run: ipx always, hipo when the HiPO solver is
// built in.
bool rootRaceLaneAvailable(const std::string& name) {
  if (name == "ipx") return true;
  if (name == "hipo") {
    static const bool ok = HighsLpBackend::barrierSolverAvailable(kHipoString);
    return ok;
  }
  return false;
}
// The lane that takes the spare threads left after the single-thread ones.
bool rootRaceLaneMultithreaded(const std::string& name) {
  return name == "hipo";
}
}  // namespace

bool HighsLpRelaxation::rootRaceEligible(bool valid_basis, bool use_simplex,
                                          bool log_reason) const {
  const bool race_on = mipsolver.options_mip_->bilevel_root_lp_race;
  const char* why = nullptr;
  const auto& bl = mipsolver.model_->bilevel_;
  const HighsInt nthreads = mipsolver.options_mip_->threads > 0
                                ? mipsolver.options_mip_->threads
                                : (HighsInt)highs::parallel::num_threads();
  if (!race_on) why = "bilevel_root_lp_race=off";
  else if (!use_simplex) why = "IPM requested via mip_lp_solver";
  else if (valid_basis) why = "warm solve (basis present)";
  else if (mipsolver.submip) why = "sub-MIP";
  else if (side_thread_mode_) why = "side thread";
  else if (this->solved_first_lp) why = "not the first root solve";
  else if (bl.pairs.empty() && bl.row_pairs.empty()) why = "no pairs (plain MIP)";
  else if (nthreads < 2) why = "threads < 2";
  else if ((double)lpsolver.getNumNz() > kRootRaceMaxNnz)
    why = "LP above the race size limit";
  if (why && log_reason && rootRaceLog() && !mipsolver.submip &&
      !side_thread_mode_ &&
      !this->solved_first_lp)
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "[root-race] not racing: %s (solved_first_lp=%d threads=%d)\n",
                 why, (int)this->solved_first_lp, (int)nthreads);
  return why == nullptr;
}

bool HighsLpRelaxation::rootRaceWillArm() const {
  return rootRaceEligible(lpsolver.basisValid(),
                          !useIpm(mipsolver.options_mip_->mip_lp_solver),
                          /*log_reason=*/false);
}

std::vector<std::string> HighsLpRelaxation::rootLpMethods(
    const HighsOptions& options, HighsInt threads) {
  std::vector<std::string> out{"Dual simplex"};
  if (threads <= 0) threads = (HighsInt)std::thread::hardware_concurrency();
  if (!options.bilevel_root_lp_race || threads < 2) return out;
  // Mirrors runRootRace's lane loop: one lane per spare thread, in order,
  // an unavailable lane dropped.
  HighsInt used = 0;
  for (const std::string& name : rootRaceLaneNames()) {
    if (used >= threads - 1) break;
    if (!rootRaceLaneAvailable(name)) continue;
    out.push_back(rootLpMethodLabel(name));
    ++used;
  }
  return out;
}

void HighsLpRelaxation::resetRootLpMethod() {
  const std::string& s = mipsolver.options_mip_->mip_lp_solver;
  root_lp_method_ = !lpsolver.basisValid() && useIpm(s)
                        ? (s == kHipoString ? "HiPO" : "IPX")
                        : "dual simplex";
  root_lp_method_iters_ = -1;
  root_lp_ipm_time_ = root_lp_crossover_time_ = 0.0;
  root_lp_crossover_iters_ = -1;
}

const LpSolveResult& HighsLpRelaxation::runRootRace(
    const LpSolveRequest& request) {
  const HighsOptions& mo = *mipsolver.options_mip_;
  const HighsInt nthreads =
      mo.threads > 0 ? mo.threads : (HighsInt)highs::parallel::num_threads();
  const double race_t0 = mipsolver.timer_.read();
  const double grace = kRootRaceGraceSecs;
  // Every lane is an LpSolverInterface of the relaxation's backend: no raw
  // solver access.  Dual simplex runs ONCE, start to finish, on this
  // thread; the lanes join it after the grace period if it is still going.
  // Stopping it at the grace point and re-entering the solve looked free
  // but is not: on supportcase19_50_50 the re-entered dual ran ~93
  // iterations/s against ~5,400/s uninterrupted and never finished (time
  // limit against 73 s) -- with no lanes at all, so the restart alone.
  // The LP is copied here, before the dual starts: during a simplex solve
  // the backend may hold the model inside its solver (HiGHS moves it), so
  // it cannot be read from another thread later.  Each lane loads the copy
  // on its own thread once the grace has passed.
  auto shared = std::make_shared<RootRaceShared>();
  // With the node-LP engine a barrier lane runs no simplex clean-up of its
  // own: its crossover basis, when the backend cannot confirm it optimal,
  // is finished on the lane's thread by an engine instance under the
  // hints of the root LP's re-solves (those of the winner's re-solve
  // below), so a lane still wins only with an optimal basis.
  const bool lane_basis_only =
      lpNodeEngineFromOptions(mo) == LpNodeEngine::kBeersLp;
  uint32_t finish_hints = kLpHintNone;
  {
    const bool pair_model = mipsolver.mipdata_->integral_cols.empty() &&
                            mipsolver.mipdata_->numComplementarityPairs() > 0;
    if (lane_basis_only && mo.bilevel_node_lp_root_resolves &&
        (pair_model || mo.bilevel_node_lp_mip_trees))
      finish_hints = kLpHintBilevelRoot | (pair_model ? kLpHintBilevelPairTree
                                                      : kLpHintMipTree);
  }
  const LpSettings finish_settings = lp_settings_;
  // The lanes stop when another has won AND when the MIP's own deadline
  // has passed: on netdiversion_0_100 at j = 2 both HiGHS lanes reported
  // their own "time limit reached" only after 477 s of a 300 s limit -- each
  // sub-solver's internal accounting disagreed with the MIP clock -- so the
  // race, and with it the run, overran by 60 %.  The launcher thread watches
  // the MIP clock and raises the lanes' interrupt flag at the deadline.
  const double race_deadline = mo.time_limit;
  LpModel lp_copy;
  std::vector<RootRaceLane> lanes;
  {
    const std::vector<std::string> names = rootRaceLaneNames();
    const HighsInt spare = nthreads - 1;  // dual keeps its thread
    HighsInt singles = 0;
    for (const std::string& n : names)
      if (!rootRaceLaneMultithreaded(n) && rootRaceLaneAvailable(n))
        ++singles;
    HighsInt used = 0;
    for (const std::string& name : names) {
      if (used >= spare) break;
      if (!rootRaceLaneAvailable(name)) {
        if (rootRaceLog())
          highsLogUser(mo.log_options, HighsLogType::kInfo,
                       "[root-race] lane %s unavailable, skipped\n",
                       name.c_str());
        continue;
      }
      RootRaceLane lane;
      lane.name = name;
      lane.method = LpMethod::kBarrier;
      // The multithreaded lane takes the spare threads left after the
      // single-thread lanes; every lane gets at least one.
      if (rootRaceLaneMultithreaded(name))
        lane.threads = std::max<HighsInt>(1, spare - std::min(singles, spare - 1));
      lane.lp = createLpSolver(LpNodeEngine::kNone);
      if (!lane.lp) continue;
      selectHostSimplexSolver(*lane.lp, *mipsolver.options_mip_);
      // The lane solves in the relaxation's environment: its LpSettings
      // (tolerances, seed, LP presolve: the relaxation's first root solve
      // runs with presolve as configured, and on ex10_0_100 IPX costs
      // 28.5 s with presolve and 137 s without), and on HiGHS the same
      // relaxation tuning.  Only what makes it a lane is overridden.
      LpSettings settings = lp_settings_;
      settings.output = LpToggle::kOff;
      settings.threads = LpThreads::kFixed;
      settings.num_threads = (int)lane.threads;
      if (name == "hipo") settings.parallel = LpToggle::kOn;
      if (HighsLpBackend* hb = HighsLpBackend::from(lane.lp.get())) {
        hb->setEntry(HighsLpEntry::kRun);
        hb->setBarrierSolver(name == "hipo" ? kHipoString : kIpxString);
        applyRelaxationTuning(*hb, mo);
        std::shared_ptr<RootRaceLaneClock> clock = lane.clock;
        const HighsTimer* timer = &mipsolver.timer_;
        hb->setCallbackChain(
            [clock, timer](int type, const std::string&,
                           const HighsCallbackOutput* out,
                           HighsCallbackInput*, void*) {
              if (type == kCallbackIpmInterrupt && out &&
                  out->ipm_iteration_count >= 0)
                clock->ipm_end.store(timer->read(), std::memory_order_relaxed);
            },
            nullptr);
      }
      if (lane.lp->configure(settings) == LpReturn::kError) {
        if (rootRaceLog())
          highsLogUser(mo.log_options, HighsLogType::kInfo,
                       "[root-race] lane %s refused its settings, skipped\n",
                       name.c_str());
        continue;
      }
      lanes.push_back(std::move(lane));
      used += 1;
    }
    if (!lanes.empty() && HighsLpBackend::fromHighsLp(lpsolver.getLp(), lp_copy) != LpReturn::kOk)
      lanes.clear();
  }
  // The dual simplex solve is the root's first solve without a basis, as
  // without a race: it carries the cold hint (the node-LP engine's cold
  // route where bilevel_node_lp_cold_solves is on), and the winner's warm
  // re-solve below the hints of the root LP's re-solves.
  if (lanes.empty())  // nothing to race
    return solveLpWith(request.method, kLpHintColdStart, /*trace=*/true);
  // The launcher starts the lanes once the grace period has passed with the
  // dual still running (a dual that finishes first cancels it, and the root
  // pays only the copy above), then watches the MIP deadline until every
  // lane has returned.
  struct {
    std::mutex m;
    std::condition_variable cv;
    bool dual_done = false;
    bool lanes_started = false;
  } launch;
  std::atomic<int> lanes_running{0};
  // Every lane result and the launcher's own work are guarded: an
  // exception on a lane or launcher thread (bad_alloc while loading a large
  // LP copy, a thread that cannot start) must end that lane with an error
  // result, never in std::terminate.
  auto failLane = [](RootRaceLane& lane) {
    lane.result = LpSolveResult();
    lane.result.status = LpStatus::kError;
    lane.result.call_status = LpReturn::kError;
  };
  std::thread launcher([&]() {
    try {
      {
        std::unique_lock<std::mutex> lk(launch.m);
        if (launch.cv.wait_for(lk, std::chrono::duration<double>(grace),
                               [&] { return launch.dual_done; }))
          return;
        launch.lanes_started = true;
      }
      const double remaining_wall =
          std::max(0.0, mo.time_limit - mipsolver.timer_.read());
      lanes_running.store((int)lanes.size());
      for (size_t k = 0; k < lanes.size(); ++k) {
        RootRaceLane& lane = lanes[k];
        const int id = (int)k + 1;
        try {
          lane.thread = std::thread([&lane, &lp_copy, &failLane, shared, id,
                                     remaining_wall, &request, &lanes_running,
                                     lane_basis_only, finish_hints,
                                     &finish_settings, &mo, this]() {
            struct Done {
              std::atomic<int>& n;
              ~Done() { n.fetch_sub(1); }
            } done{lanes_running};
            try {
              // A HiGHS solve needs the calling thread in a task scheduler of
              // the lane's size, and a profiling target of its own.
              highs::parallel::initialize_scheduler(lane.threads);
              lane.profiling.reset(new HighsProfiling());
              if (HighsLpBackend* hb = HighsLpBackend::from(lane.lp.get()))
                hb->initializeSingleThreadedProfiling(lane.profiling.get());
              // LP presolve and HiPO's analyse/factorise do not poll the
              // interrupt, so a lane that has entered them keeps the joining
              // thread waiting until they finish.  Do not enter them at all
              // once the race is decided (a dual that finishes just after the
              // grace).
              auto decided = [&] {
                return shared->lane_stop.load(std::memory_order_acquire);
              };
              if (decided()) return;
              if (lane.lp->loadModel(lp_copy) != LpReturn::kOk) return;
              if (decided()) return;
              LpSolveRequest lane_request;
              lane_request.start = LpStart::kCold;
              lane_request.method = lane.method;
              if (lane.method == LpMethod::kBarrier) {
                lane_request.crossover = LpToggle::kOn;
                if (lane_basis_only)
                  lane_request.crossover_cleanup = LpToggle::kOff;
              }
              lane_request.objective_cutoff = request.objective_cutoff;
              if (remaining_wall > 0) lane_request.time_limit = remaining_wall;
              lane_request.interrupt = &shared->lane_stop;
              const double t0 = mipsolver.timer_.read();
              lane.ran = true;
              lane.lp->solve(lane_request, lane.result);
              lane.wall = mipsolver.timer_.read() - t0;
              const double ipm_end = lane.clock->ipm_end.load();
              lane.ipm_wall = lane.method != LpMethod::kBarrier ? 0.0
                              : ipm_end >= 0.0                  ? ipm_end - t0
                                                                : lane.wall;
              lane.crossover_wall =
                  lane.method != LpMethod::kBarrier
                      ? 0.0
                      : std::max(0.0, lane.wall - lane.ipm_wall);
              if (lane_basis_only && !decided() &&
                  lane.result.call_status != LpReturn::kError &&
                  lane.result.status == LpStatus::kUnknown &&
                  lane.result.basis_valid && lane.lp->basisValid()) {
                // The engine finishes the crossover basis.
                LpBasis crossover_basis;
                lane.lp->getBasis(crossover_basis);
                lane.finish = createRoutedLpSolver(mo);
                if (HighsLpBackend* hb =
                        HighsLpBackend::from(lane.finish.get())) {
                  hb->setEntry(HighsLpEntry::kRun);
                  applyRelaxationTuning(*hb, mo);
                  hb->initializeSingleThreadedProfiling(lane.profiling.get());
                }
                LpSettings settings = finish_settings;
                settings.output = LpToggle::kOff;
                settings.threads = LpThreads::kFixed;
                settings.num_threads = (int)lane.threads;
                LpSolveRequest finish_request;
                finish_request.method = LpMethod::kDualSimplex;
                finish_request.presolve = LpToggle::kOff;
                finish_request.objective_cutoff = request.objective_cutoff;
                if (remaining_wall > 0)
                  finish_request.time_limit =
                      std::max(0.0, remaining_wall - lane.wall);
                finish_request.interrupt = &shared->lane_stop;
                finish_request.hints = finish_hints;
                LpSolveResult finished;
                if (lane.finish->configure(settings) != LpReturn::kError &&
                    lane.finish->loadModel(lp_copy) == LpReturn::kOk &&
                    lane.finish->setBasis(crossover_basis) !=
                        LpReturn::kError &&
                    lane.finish->solve(finish_request, finished) !=
                        LpReturn::kError) {
                  lane.finish_iterations =
                      std::max<LpCount>(0, finished.simplex_iterations);
                  lane.result.status = finished.status;
                  lane.result.objective = finished.objective;
                  lane.result.basis_valid = finished.basis_valid;
                  lane.result.simplex_iterations = finished.simplex_iterations;
                } else {
                  lane.finish.reset();
                }
                lane.wall = mipsolver.timer_.read() - t0;
              }
              LpSolverInterface* answer =
                  lane.finish ? lane.finish.get() : lane.lp.get();
              if (lane.result.call_status != LpReturn::kError &&
                  lane.result.status == LpStatus::kOptimal &&
                  lane.result.basis_valid && answer->basisValid()) {
                int expected = -1;
                if (shared->winner.compare_exchange_strong(expected, id)) {
                  shared->lane_stop.store(true, std::memory_order_release);
                  shared->dual_stop.store(true, std::memory_order_release);
                }
              }
            } catch (...) {
              failLane(lane);
            }
          });
        } catch (...) {
          // The thread did not start: this lane and the ones after it do not
          // run.
          for (size_t r = k; r < lanes.size(); ++r) failLane(lanes[r]);
          lanes_running.fetch_sub((int)(lanes.size() - k));
          break;
        }
      }
      // The MIP deadline bounds the lanes whatever their own clocks say.
      while (lanes_running.load() > 0) {
        if (race_deadline < kHighsInf &&
            mipsolver.timer_.read() >= race_deadline)
          shared->lane_stop.store(true, std::memory_order_release);
        std::unique_lock<std::mutex> lk(launch.m);
        launch.cv.wait_for(lk, std::chrono::milliseconds(20));
      }
    } catch (...) {
      // The launcher failed (its lanes, if any, are joined by the caller):
      // stop the lanes, whose deadline it no longer watches.
      shared->lane_stop.store(true, std::memory_order_release);
    }
  });
  // The dual stops early only when a lane has won; the MIP's deadline is its
  // own time limit, so a root that runs out reports kTimeLimit as usual.
  // Joins the launcher and every lane on every exit from here, an exception
  // in the dual solve included (the lanes are stopped first); idempotent.
  struct RaceJoiner {
    std::function<void()> join;
    ~RaceJoiner() {
      if (join) join();
    }
  } joiner;
  joiner.join = [&]() {
    if (!launcher.joinable()) return;
    {
      std::lock_guard<std::mutex> lk(launch.m);
      launch.dual_done = true;
    }
    launch.cv.notify_all();
    launcher.join();
    for (RootRaceLane& lane : lanes)
      if (lane.thread.joinable()) lane.thread.join();
    shared->lane_stop.store(true, std::memory_order_release);
  };
  // On an exception from the dual solve the lanes are stopped before the
  // joiner waits for them (destroyed first: declared last).
  struct StopOnUnwind {
    explicit StopOnUnwind(RootRaceShared& s) : shared(s) {}
    RootRaceShared& shared;
    bool armed = true;
    ~StopOnUnwind() {
      if (armed) shared.lane_stop.store(true, std::memory_order_release);
    }
  } stop_on_unwind(*shared);
  const LpSolveResult dual_result = solveLpWith(
      request.method, kLpHintColdStart, /*trace=*/true, &shared->dual_stop);
  stop_on_unwind.armed = false;
  const double dual_wall = mipsolver.timer_.read() - race_t0;
  const LpStatus dual_status = dual_result.status;
  const LpCount dual_iters = std::max<LpCount>(0, dual_result.simplex_iterations);
  // The dual wins only with a verdict.  One that FAILED -- a solver error,
  // kUnknown, an iteration limit, an interrupt by a lane's win -- must not
  // stop lanes that may still deliver an optimal basis: they run on to their
  // own finish, a lane win (which stops the rest) or the MIP deadline.  A
  // time limit is the deadline itself, so it stops them as well.
  const bool dual_conclusive =
      dual_result.call_status != LpReturn::kError &&
      (dual_status == LpStatus::kOptimal ||
       dual_status == LpStatus::kInfeasible ||
       dual_status == LpStatus::kUnbounded ||
       dual_status == LpStatus::kUnboundedOrInfeasible ||
       dual_status == LpStatus::kObjectiveCutoff ||
       dual_status == LpStatus::kTimeLimit);
  if (dual_conclusive) {
    int expected = -1;
    shared->winner.compare_exchange_strong(expected, 0);
    shared->lane_stop.store(true, std::memory_order_release);
  }
  joiner.join();
  if (!launch.lanes_started) {
    if (rootRaceLog())
      highsLogUser(mo.log_options, HighsLogType::kInfo,
                   "[root-race] %s finished inside the %.2fs grace "
                   "(%s, %d iterations, %.2fs); no race\n",
                   root_lp_method_.c_str(), grace, lpStatusToString(dual_status),
                   (int)dual_iters, dual_wall);
    return last_result_;
  }
  const int winner = shared->winner.load();
  if (rootRaceLog()) {
    highsLogUser(mo.log_options, HighsLogType::kInfo,
                 "[root-race] lane %s: %s, %d iterations, %.2fs (lanes "
                 "from %.2fs)%s\n",
                 root_lp_method_ == "primal simplex" ? "primal" : "dual",
                 lpStatusToString(dual_status), (int)dual_iters, dual_wall,
                 grace, winner == 0 ? "  <- winner" : "");
    for (size_t k = 0; k < lanes.size(); ++k) {
      const RootRaceLane& lane = lanes[k];
      const std::string work =
          lane.method == LpMethod::kBarrier
              ? std::to_string((long long)std::max<LpCount>(
                    0, lane.result.ipm_iterations)) +
                    " IPM (" + raceSecs(lane.ipm_wall) + ") + " +
                    std::to_string((long long)std::max<LpCount>(
                        0, lane.result.crossover_iterations)) +
                    " crossover iterations (" + raceSecs(lane.crossover_wall) +
                    ")" +
                    (lane.finish ? " + " +
                                       std::to_string(
                                           (long long)lane.finish_iterations) +
                                       " engine iterations"
                                 : std::string())
              : std::to_string((long long)std::max<LpCount>(
                    0, lane.result.simplex_iterations)) +
                    " iterations";
      highsLogUser(mo.log_options, HighsLogType::kInfo,
                   "[root-race] lane %s (%d thread%s): %s, %s, %.2fs%s\n",
                   lane.name.c_str(), (int)lane.threads,
                   lane.threads == 1 ? "" : "s",
                   lane.ran || lane.result.status == LpStatus::kError
                       ? lpStatusToString(lane.result.status)
                       : "not started",
                   work.c_str(), lane.wall,
                   winner == (int)k + 1 ? "  <- winner" : "");
    }
  }
  if (winner > 0) {
    // A lane won: install its basis and re-solve warm so lpsolver's internal
    // state is consistent (the iteration-limit IPM fallback below does the
    // same).
    const RootRaceLane& lane = lanes[winner - 1];
    // The Relaxation row reports the winner's own work: the warm re-solve
    // below is 0 iterations and dual's interrupted run is not the answer.
    root_lp_method_ = rootLpMethodLabel(lane.name);
    if (lane.method == LpMethod::kBarrier) {
      root_lp_method_iters_ = (HighsInt)lane.result.ipm_iterations;
      root_lp_ipm_time_ = lane.ipm_wall;
      root_lp_crossover_time_ = lane.crossover_wall;
      root_lp_crossover_iters_ = (HighsInt)lane.result.crossover_iterations;
    } else {
      root_lp_method_iters_ = (HighsInt)lane.result.simplex_iterations;
    }
    // The dual's discarded iterations and the winner's own pivots are the
    // simplex work behind this root; the warm re-solve below is ~0.
    const LpCount lane_pivots =
        lane.method == LpMethod::kBarrier
            ? lane.result.crossover_iterations + lane.finish_iterations
            : lane.result.simplex_iterations;
    creditRootWork((HighsInt)dual_iters +
                   (HighsInt)std::max<LpCount>(0, lane_pivots));
    LpBasis basis;
    (lane.finish ? lane.finish : lane.lp)->getBasis(basis);
    // Statuses only: a payload of the lane's own engine instance means
    // nothing to the relaxation's.
    basis.payload_backend = LpBackendKind::kNone;
    basis.payload_values.clear();
    basis.payload_tags[0] = basis.payload_tags[1] = -1;
    setBasis(basis);
    const LpSolveResult warm_result =
        solveLpWith(request.method, kLpHintNone, /*trace=*/true);
    if (rootRaceLog())
      highsLogUser(mo.log_options, HighsLogType::kInfo,
                   "[root-race] winner %s installed: warm re-solve %s, %d "
                   "iterations; race total %.2fs\n",
                   lane.name.c_str(), lpStatusToString(warm_result.status),
                   (int)std::max<LpCount>(0, warm_result.simplex_iterations),
                   mipsolver.timer_.read() - race_t0);
  }
  // winner == 0: dual's verdict stands.  winner == -1: the dual failed and no
  // lane produced an optimal basis either; run() maps the dual's status and
  // takes its usual error path.
  return last_result_;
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
    for (HighsInt i : objNonzeroCols_) sum += x[i] * cost[i];
    if (std::isfinite(double(sum))) return sum;
    sum = 0;
  }
  for (HighsInt i = 0; i != num_col; ++i) sum += x[i] * cost[i];
  return sum;
}

HighsLpRelaxation::Status HighsLpRelaxation::resolveLp(HighsDomain* domain) {
  fractionalints.clear();

  static const bool _lpsubprof = std::getenv("BEERS_NODE_PROFILE") != nullptr;
  bool solveagain;
  do {
    solveagain = false;
    if (domain) {
      const double _tf = _lpsubprof ? mipsolver.timer_.read() : 0.0;
      flushDomain(*domain);
      if (_lpsubprof)
        mipsolver.mipdata_->node_lp_flush_time_ += mipsolver.timer_.read() - _tf;
    }
    // Mark this as a genuine node re-solve for the duration of run() (only
    // the BEERS_NODE_PROFILE timers read it).  RAII-scoped so a throw out of
    // run() cannot leave the flag set and poison the next resolveLp() call.
    {
      struct NodeResolveScope {
        bool& flag;
        explicit NodeResolveScope(bool& f) : flag(f) { flag = true; }
        ~NodeResolveScope() { flag = false; }
      } _node_resolve_scope(node_resolve_active_);
      status = run();
    }

    switch (status) {
      case Status::kUnscaledInfeasible:
      case Status::kUnscaledDualFeasible:
      case Status::kUnscaledPrimalFeasible:
      case Status::kOptimal: {
        // Built at the first fractional column (a continuous model
        // never needs it); the same capacity, so the same iteration order.
        std::unique_ptr<HighsHashTable<HighsInt, std::pair<double, int>>>
            fracints_table;
        auto fracints = [&]() -> HighsHashTable<HighsInt, std::pair<double, int>>& {
          if (!fracints_table)
            fracints_table.reset(
                new HighsHashTable<HighsInt, std::pair<double, int>>(
                    maxNumFractional));
          return *fracints_table;
        };
        // The scan below reads the primal values only.  The duals
        // are exported when a consumer reads them (getSolution() here
        // exported all four vectors at every node; the column duals cost
        // a reduced cost per fixed column).
        lpsolver.deferSimplexDualExport();
        const std::vector<double>& sol_col_value = colValues();
        const std::vector<double>& sol_row_value = rowValues();
        ModelView lp = getModelView();
        const MatrixView matrix = getMatrixView();

        HighsCDouble objsum = 0;
        bool roundable = true;
        const HighsDomain& globaldom =
            (worker_ && mipsolver.mipdata_->parallelLockActive())
                ? worker_->getGlobalDomain()
                : mipsolver.mipdata_->getDomain();

        // Side-thread copies skip the fractionality scan entirely: it reads
        // the shared cliquetable and the live global domain, and its
        // roundable branch adds incumbents -- all main-thread state. The
        // probe consumes only objective/status, and an empty fractionalints
        // also keeps the incumbent branch below dead.
        static const std::vector<HighsInt> kNoScanCols;
        const std::vector<HighsInt>& scan_cols =
            side_thread_mode_ ? kNoScanCols : mipsolver.mipdata_->integral_cols;
        const bool lp_has_cuts = lp.num_row > mipsolver.numRow();
        for (HighsInt i : scan_cols) {
          // for the fractionality we assume that LP bounds are not violated
          // bounds that are violated by the unscaled LP are indicated by the
          // return status already
          double val = std::max(std::min(sol_col_value[i], lp.col_upper[i]),
                                lp.col_lower[i]);

          if (fractionality(val) > mipsolver.mipdata_->feastol) {
            HighsInt col = i;
            roundable = roundable && (mipsolver.mipdata_->uplocks[col] == 0 ||
                                      mipsolver.mipdata_->downlocks[col] == 0);

            const HighsCliqueTable::Substitution* subst =
                mipsolver.mipdata_->cliquetable.getSubstitution(col);
            while (subst != nullptr) {
              if (lp.col_lower[subst->replace.col] ==
                  lp.col_upper[subst->replace.col]) {
                if (domain) {
                  // CliqueVar::weight over the LP's lower bounds
                  const double lb = lp.col_lower[subst->replace.col];
                  domain->fixCol(col, subst->replace.val ? lb : 1.0 - lb);
                  if (domain->infeasible()) {
                    objective = kHighsInf;
                    status = Status::kInfeasible;
                    return status;
                  }
                } else
                  break;
              }

              // Spot cases where a global domain change during the search has
              // led to a clique and the local domain has branched into a state
              // where the clique subst. would be invalid for the local domain.
              // TODO: Turn into assert when search becomes parallel
              if (domain) {
                double replace_val = subst->replace.val == 0 ? 1.0 - val : val;
                double replace_lb = domain->col_lower_[subst->replace.col];
                double replace_ub = domain->col_upper_[subst->replace.col];
                double feastol = mipsolver.mipdata_->feastol;
                if ((replace_val < replace_lb - feastol) ||
                    (replace_val > replace_ub + feastol)) {
                  break;
                }
              }

              col = subst->replace.col;
              if (subst->replace.val == 0) val = 1.0 - val;

              subst = mipsolver.mipdata_->cliquetable.getSubstitution(col);
            }

            if (adjustSymBranchingCol)
              col = mipsolver.mipdata_->symmetries.getBranchingColumn(
                  lp.col_lower, lp.col_upper, col);

            auto& pair = fracints()[col];
            pair.first += val;
            pair.second += 1;
          } else {
            // Resets the age of tight cut rows only: nothing to do on an
            // LP without cuts.  The three skip tests below have no side
            // effect, so the cheap ones go first (the basis status
            // is a call into the backend per integral column per node).
            if (!lp_has_cuts) continue;

            const double glb = globaldom.col_lower_[i];
            const double gub = globaldom.col_upper_[i];

            if (std::min(gub - sol_col_value[i], sol_col_value[i] - glb) <=
                mipsolver.mipdata_->feastol)
              continue;

            if (colBasisStatus(i) == LpBasisStatus::kBasic)
              continue;

            const HighsInt colStart = matrix.start[i];
            const HighsInt colEnd = matrix.start[i + 1];
            const HighsInt numModelEntries =
                mipsolver.model_->a_matrix_.start_[i + 1] -
                mipsolver.model_->a_matrix_.start_[i];

            // skip further checks if the column has no entry in any cut
            if (colEnd - colStart == numModelEntries) continue;

            // Only the cut rows' entries; where in the column they sit is
            // the backend's business.
            for (HighsInt j = colStart; j < colEnd; ++j) {
              HighsInt row = matrix.index[j];
              if (row < mipsolver.numRow()) continue;

              // age is already zero, so irrelevant whether we reset it
              if (lprows[row].age == 0) continue;

              // check that row has no slack in the current solution
              if (sol_row_value[row] <
                  lp.row_upper[row] - mipsolver.mipdata_->feastol)
                continue;

              lprows[row].age = 0;
            }
          }
        }

        maxNumFractional = std::max(
            fracints_table ? (HighsInt)fracints_table->size() : HighsInt{0},
            maxNumFractional);

        if (domain && !domain->getChangedCols().empty()) {
          // printf("resolving due to fixings of substituted columns\n");
          solveagain = true;
          continue;
        }

        if (fracints_table)
          for (const auto& it : *fracints_table) {
            fractionalints.emplace_back(
                it.key(), it.value().first / (double)it.value().second);
          }

        if (roundable && !fractionalints.empty() && !side_thread_mode_) {
          std::vector<double> roundsol = sol_col_value;

          for (const std::pair<HighsInt, double>& fracint : fractionalints) {
            // get column index
            HighsInt col = fracint.first;
            // round based on locks and sign of objective coefficient
            if (mipsolver.mipdata_->uplocks[col] == 0 &&
                (mipsolver.colCost(col) < 0 ||
                 mipsolver.mipdata_->downlocks[col] != 0)) {
              // round up
              roundsol[col] = std::min(
                  std::ceil(fracint.second - mipsolver.mipdata_->feastol),
                  lp.col_upper[col] == kHighsInf
                      ? kHighsInf
                      : std::floor(lp.col_upper[col] +
                                   mipsolver.mipdata_->feastol));
            } else {
              // round down
              roundsol[col] = std::max(
                  std::floor(fracint.second + mipsolver.mipdata_->feastol),
                  lp.col_lower[col] == -kHighsInf
                      ? -kHighsInf
                      : std::ceil(lp.col_lower[col] -
                                  mipsolver.mipdata_->feastol));
            }
          }

          const auto& cliquesubst =
              mipsolver.mipdata_->cliquetable.getSubstitutions();
          for (HighsInt k = cliquesubst.size() - 1; k >= 0; --k) {
            if (cliquesubst[k].replace.val == 0)
              roundsol[cliquesubst[k].substcol] =
                  1 - roundsol[cliquesubst[k].replace.col];
            else
              roundsol[cliquesubst[k].substcol] =
                  roundsol[cliquesubst[k].replace.col];
          }

          for (HighsInt i = 0; i != mipsolver.numCol(); ++i)
            objsum += roundsol[i] * mipsolver.colCost(i);

          if (!mipsolver.mipdata_->parallelLockActive() || !worker_) {
            mipsolver.mipdata_->addIncumbent(
                roundsol, static_cast<double>(objsum), kSolutionSourceSolveLp);
          } else {
            worker_->addIncumbent(roundsol, static_cast<double>(objsum),
                                  kSolutionSourceSolveLp);
          }
          objsum = 0;
        }

        objsum = lpObjectiveSum(sol_col_value);

        // Repair: the unscaled point misses primal feasibility, but nothing is
        // left to branch on, so try clamping it back inside the bounds and
        // claiming the stronger status.
        //
        // `fractionalints.empty()` is the "nothing left to branch on" test for
        // the INTEGER mechanism only, and it is vacuous in a model whose lower
        // level is continuous -- zero integer columns means it holds at every
        // node.  The complementarity disjunction needs its own test, and it
        // has to be applied to the REPAIRED point, since clamping moves it.
        if (fractionalints.empty() && !unscaledPrimalFeasible(status)) {
          lp = getModelView();  // re-read after the incumbent call above
          std::vector<double> fixSol = sol_col_value;
          for (HighsInt i = 0; i < mipsolver.numCol(); ++i) {
            if (fixSol[i] < lp.col_lower[i])
              fixSol[i] = lp.col_lower[i];
            else if (fixSol[i] > lp.col_upper[i])
              fixSol[i] = lp.col_upper[i];
            else if (mipsolver.isColIntegral(i))
              fixSol[i] = std::round(fixSol[i]);
          }

          // checkSolution validates column bounds, integrality and rows --
          // never complementarity.  Without the second test a clamped,
          // NON-complementary point can be substituted for the LP solution and
          // have the status promoted to kOptimal, which then opens the
          // incumbent path in evaluateNode and, worse, satisfies the
          // all-columns-fixed prune in branch() (`getStatus() == kOptimal` ->
          // opensubtrees = 0), discarding a subtree on the strength of a point
          // that is not bilevel-feasible.  Note this gates the PROMOTION, not
          // the block: testing the raw LP point when ARMING instead would
          // disable the repair everywhere, since a node whose disjunction is
          // still open is the normal case -- that is what branching is for.
          if (mipsolver.mipdata_->checkSolution(fixSol) &&
              mipsolver.mipdata_->complementarityFeasible(fixSol)) {
            mutableColValues() = std::move(fixSol);
            if (unscaledDualFeasible(status))
              status = Status::kOptimal;
            else
              status = Status::kUnscaledPrimalFeasible;
          }
        }

        objective = double(objsum);
        break;
      }
      case Status::kInfeasible:
        objective = kHighsInf;
        break;
      default:
        break;
    }
  } while (solveagain);

  return status;
}
