/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsLambdaCleanup.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>

#include "bilevel/data/env_flag.hpp"
#include "lp_iface/HighsLpBackend.h"
#include "lp_iface/LpSolverInterface.h"
#include "mip/HighsDomain.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

// Simplex iterations of the solve that just returned: a failed solve reports
// -1, which must not be summed into the counters.
static int64_t lastRunIters(const LpSolveResult& result) {
  return std::max<int64_t>(0, result.simplex_iterations);
}

// One cleanup solve: the remaining wall time and, under the worker's clamp,
// its work deadline.  Both are per solve; the backend converts them for its
// own clocks and restores its configuration afterwards.
//
// Wall time: worker.lp is a separate persistent LP with no deadline of its
// own; a node whose branch() runs after -t would otherwise grind a full
// (often large) LP -- and run() fires several (warm, cold retry, mixed-row
// probe) -- for 100+ s past the limit, the tree driver only re-checking the
// clock at the next node (the cause of the -j>=2 wall-limit overruns on the
// pair models).  Once the wall is spent the solve returns at once with
// kTimeLimit, which every caller treats as a sound fallback -- never a prune
// or a repair.  An infinite outer limit leaves the limit alone.
static LpSolveRequest cleanupRequest(const HighsMipSolverData& mipdata,
                                     const HighsLambdaCleanupWorker& worker,
                                     LpStart start) {
  LpSolveRequest request;
  request.start = start;
  request.time_limit =
      std::max(0.0, mipdata.mipsolver.options_mip_->time_limit -
                        mipdata.mipsolver.timer_.read());
  if (worker.clamp) request.work_deadline = worker.stop_tick;
  return request;
}

// DEFAULT ON.  HBS_LAMBDA_CLEANUP=0 restores the un-cleaned pair scoring.
// Flipped after a 434-instance measurement: +8 solved, zero lost, search
// tree cut by 63%.  (full numbers: docs/lambda_cleanup.md)
bool lambdaCleanupEnabled() {
  static const bool on = [] {
    const char* e = std::getenv("HBS_LAMBDA_CLEANUP");
    return !e || std::atoi(e) != 0;
  }();
  return on;
}

bool lambdaCleanupFastLane() {
  static const bool on = highs::bilevel::util::hbs_env_on(
      "HBS_LAMBDA_CLEANUP_FASTLANE", true);
  return on;
}

// Preserve signed zeros too: sparse updates must not silently retain a
// different zero representation than the full-vector update would install.
// NaNs compare unequal and are sent through the normal API validation.
static bool sameCleanupValue(const double a, const double b) {
  return a == b && (a != 0.0 || std::signbit(a) == std::signbit(b));
}

// DEFAULT ON.  HBS_USERSOL_DUAL_REPAIR=0 restores the plain discard of a
// user solution whose duals do not certify (see the header).
bool userSolutionDualRepairEnabled() {
  static const bool on = [] {
    const char* e = std::getenv("HBS_USERSOL_DUAL_REPAIR");
    return !e || std::atoi(e) != 0;
  }();
  return on;
}

// Per-call scratch of HighsLambdaCleanup::run (see the header comment).
// Every buffer is assigned/resized at the start of the code that uses it;
// no state is carried between calls, only capacity.
struct HighsLambdaCleanupWorker::Scratch {
  std::vector<HighsMipSolverData::ComplementarityPairValue> pv;
  std::vector<double> lb, ub;
  std::vector<double> zeros, w, vals;
  std::vector<LpIndex> idx;
  std::vector<double> v1, v2;
};

HighsLambdaCleanupWorker::HighsLambdaCleanupWorker() : scratch(new Scratch()) {}
HighsLambdaCleanupWorker::~HighsLambdaCleanupWorker() = default;

void HighsLambdaCleanup::build(const HighsMipSolverData& mipdata) {
  built = false;
  build_status = BuildStatus::kNeverBuilt;
  ++generation;
  float_cols.clear();
  cleanup_col_of.clear();
  pair_dual_col.clear();
  rows.clear();

  const HighsMipSolver& mipsolver = mipdata.mipsolver;
  const HighsLp& model = *mipsolver.model_;
  const auto& pairs = model.bilevel_.pairs;
  const auto& row_pairs = model.bilevel_.row_pairs;
  if (pairs.empty() && row_pairs.empty()) {
    // Not a refusal: an SD-EXACT model (kkt_reformulation::enable_sd_exact_mode
    // drops every complementarity) legitimately lands here, and so does any
    // plain MIP.  Recorded so the user-solution report does not blame the
    // closure guard, which never ran.
    build_status = BuildStatus::kNoPairs;
    return;
  }
  const HighsInt num_col = model.num_col_;
  const HighsInt num_row = model.num_row_;

  // Columns that must never float: the primal side of a column pair (its
  // value IS the pair's partner value), and any column in the support of a
  // row_pairs row (moving it would move a branched row's activity, i.e. the
  // primal side of a row pair).  The same test is applied to the seeds: a
  // dual column that fails it stays fixed and its pair keeps the raw dual --
  // graceful per-pair degradation instead of refusing the whole structure.
  // Zero cost is part of the test for a second reason: the incumbent overlay
  // reuses the node LP objective, which is only exact when every overlaid
  // column has zero cost.
  std::vector<uint8_t> excluded(num_col, 0);
  for (const auto& p : pairs)
    if (p.first >= 0 && p.first < num_col) excluded[p.first] = 1;
  std::vector<uint8_t> is_rowpair_row(num_row, 0);
  for (const auto& rp : row_pairs) {
    if (rp.first < 0 || rp.first >= num_row) continue;
    is_rowpair_row[rp.first] = 1;
    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    mipdata.getRow(rp.first, len, inds, vals);
    for (HighsInt k = 0; k < len; ++k) excluded[inds[k]] = 1;
  }

  auto eligible = [&](HighsInt col) {
    return !excluded[col] && model.col_cost_[col] == 0.0 &&
           mipsolver.variableType(col) == HighsVarType::kContinuous;
  };

  cleanup_col_of.assign(num_col, -1);
  bool overflow = false;
  std::vector<HighsInt> worklist;
  // Grows during seeding, then frozen as the closure guard below.
  HighsInt max_float = num_col;
  auto addFloat = [&](HighsInt col) {
    if (cleanup_col_of[col] >= 0 || overflow) return;
    if ((HighsInt)float_cols.size() >= max_float) {
      overflow = true;
      return;
    }
    cleanup_col_of[col] = (HighsInt)float_cols.size();
    float_cols.push_back(col);
    worklist.push_back(col);
  };

  const HighsInt numpairs = mipdata.numComplementarityPairs();
  for (HighsInt i = 0; i < numpairs; ++i) {
    const HighsInt dual = i < (HighsInt)pairs.size()
                              ? pairs[i].second
                              : row_pairs[i - pairs.size()].second;
    // lb >= 0 keeps the gap semantics honest: a paired dual that may go
    // negative would be driven below zero for "free" gap while |dual| still
    // reads as a violation.  Such a pair keeps its raw dual instead.
    if (dual >= 0 && dual < num_col && eligible(dual) &&
        model.col_lower_[dual] >= 0.0)
      addFloat(dual);
  }
  // Size guard: the SEEDS (the dual block) are exempt -- on KKT models they
  // are legitimately a large share of all columns.  What must not happen is
  // the CLOSURE escaping the dual block through mixed rows and pulling in a
  // large share of the rest of the model, which would make the cleanup LP a
  // second node LP.  Refuse and stay inert instead.
  const HighsInt num_seed = (HighsInt)float_cols.size();
  max_float = std::max(2 * num_seed, num_col / 2);

  // Closure to fixpoint: every model row touching a float column joins R;
  // every eligible column in an R row joins F.  Linear in nnz (each column
  // enters the worklist once, each row is expanded once).
  std::vector<uint8_t> row_in_R(num_row, 0);
  std::vector<HighsInt> R;
  while (!worklist.empty() && !overflow) {
    const HighsInt col = worklist.back();
    worklist.pop_back();
    const HighsInt start = model.a_matrix_.start_[col];
    const HighsInt end = model.a_matrix_.start_[col + 1];
    for (HighsInt k = start; k < end; ++k) {
      const HighsInt row = model.a_matrix_.index_[k];
      if (row_in_R[row]) continue;
      row_in_R[row] = 1;
      R.push_back(row);
      HighsInt len;
      const HighsInt* inds;
      const double* vals;
      mipdata.getRow(row, len, inds, vals);
      for (HighsInt j = 0; j < len; ++j)
        if (cleanup_col_of[inds[j]] < 0 && eligible(inds[j]))
          addFloat(inds[j]);
    }
  }

  if (overflow || float_cols.empty()) {
    build_status = BuildStatus::kClosureRefused;
    ++refused_;
    float_cols.clear();
    cleanup_col_of.clear();
    return;
  }

  rows_self_contained = true;
  has_narrowed_rows = false;
  rows.reserve(R.size());
  for (HighsInt row : R) {
    Row r;
    r.model_row = row;
    r.lower = model.row_lower_[row];
    r.upper = model.row_upper_[row];
    r.is_row_pair = is_rowpair_row[row] != 0;
    r.widen = std::min(1.0, mipdata.presolvedRowScale(row));
    if (r.widen < 1.0) has_narrowed_rows = true;
    // Unreachable today: every column in a row_pairs row's support is
    // excluded from the float set, so no float column has a nonzero in such
    // a row and R can only acquire it through a float support.  Kept as a
    // guarded lane (localdom row bounds per call) in case a future float
    // rule changes that; the assert documents the invariant the
    // self-containment argument additionally relies on.
    assert(!r.is_row_pair);
    HighsInt len;
    const HighsInt* inds;
    const double* vals;
    mipdata.getRow(row, len, inds, vals);
    for (HighsInt k = 0; k < len; ++k) {
      const HighsInt c = cleanup_col_of[inds[k]];
      if (c >= 0)
        r.float_entries.emplace_back(c, vals[k]);
      else
        r.fixed_entries.emplace_back(inds[k], vals[k]);
    }
    if (!r.fixed_entries.empty()) rows_self_contained = false;
    rows.push_back(std::move(r));
  }

  pair_dual_col.resize(numpairs);
  HighsInt unmapped_pairs = 0;
  for (HighsInt i = 0; i < numpairs; ++i) {
    const HighsInt dual = i < (HighsInt)pairs.size()
                              ? pairs[i].second
                              : row_pairs[i - pairs.size()].second;
    // Keep the SEEDING invariant (see the lb >= 0 test above) through the
    // closure: a dual whose lower bound may go negative was deliberately not
    // seeded, but eligible() does not carry that test, so the closure can
    // re-admit the same column via any R row.  Mapping it here would let the
    // LP buy "free" objective by driving that lambda negative while |lambda|
    // still reads as a violation -- and with no lower bound and a positive
    // cost the cleanup LP can be outright UNBOUNDED, which never reaches
    // kOptimal and so pays a warm solve plus a forced cold retry at every
    // such node before falling back anyway.  Leave it unmapped; the pair then
    // keeps its raw dual, exactly as the seeding comment promises.
    pair_dual_col[i] = (dual >= 0 && dual < num_col &&
                        model.col_lower_[dual] >= 0.0)
                           ? cleanup_col_of[dual]
                           : -1;
    if (pair_dual_col[i] < 0) ++unmapped_pairs;
  }

  built = true;
  build_status = BuildStatus::kOk;
  if (std::getenv("HBS_LAMBDA_CLEANUP_DIAG")) {
    size_t fixed_rows = 0, fixed_nnz = 0;
    for (const auto& r : rows) {
      if (!r.fixed_entries.empty()) ++fixed_rows;
      fixed_nnz += r.fixed_entries.size();
    }
    std::cout << "[lambda-cleanup-build] cols=" << float_cols.size()
              << " (seeds=" << num_seed << ") rows=" << rows.size()
              << " fixed-rows=" << fixed_rows << " fixed-nnz=" << fixed_nnz
              << " unmapped-pairs=" << unmapped_pairs << " of " << numpairs
              << "\n";
  }
}

double HighsLambdaCleanupWorker::lpEffort() const {
  return lp ? lp->effort() : 0.0;
}

double HighsLambdaCleanupWorker::ticks() const {
  return ticks_retired + lpEffort();
}

// (Re)build the worker's LP: a fresh instance from the default backend,
// configured for warm re-solves under cost/bound changes, holding the
// closure system.  `iteration_limit` is the simplex iteration limit of every
// solve (kLpCountInf: none).  False when no LP could be set up (the worker
// is then left without one, and its caller falls back).
//
// `elastic` builds the min-violation variant repairAtFixedPrimal needs:
// closure rows keep their EXACT bounds and each finite side gets a
// unit-priced slack column, so the LP measures the smallest achievable row
// violation instead of being handed feastol of it for free.  run() passes
// false and gets the feastol-widened pure-feasibility LP it has always had.
static bool buildWorkerLp(const HighsLambdaCleanup& lc,
                          const HighsMipSolverData& mipdata,
                          HighsLambdaCleanupWorker& worker, bool elastic,
                          LpCount iteration_limit) {
  if (worker.lp) worker.ticks_retired += worker.lp->effort();
  worker.lp =
      createLpSolver(lpBackendFromOptions(*mipdata.mipsolver.options_mip_));
  worker.generation = -1;
  if (!worker.lp) return false;
  // the fresh LP's counter starts at 0, so the clamp's stop is the budget
  if (worker.clamp && worker.tick_budget > 0.0)
    worker.stop_tick = worker.tick_budget;
  worker.elastic = elastic;
  worker.cost_cols.clear();
  worker.elastic_lo.clear();
  worker.elastic_hi.clear();
  worker.applied_lb.clear();
  worker.applied_ub.clear();
  worker.applied_cost.clear();
  worker.applied_rl.clear();
  worker.applied_ru.clear();
  LpSolverInterface& lp = *worker.lp;
  LpSettings settings;
  settings.output = LpToggle::kOff;
  // Presolve off keeps the warm basis meaningful across cost/bound changes.
  settings.presolve = LpToggle::kOff;
  // Serial, on whichever thread solves: an instance may be built on one
  // thread and solved on another, so the backend fits it at solve time.
  settings.threads = LpThreads::kSerial;
  settings.iteration_limit = iteration_limit;
  if (lp.configure(settings) == LpReturn::kError) {
    worker.lp.reset();
    return false;
  }
  if (HighsLpBackend* highs_lp = HighsLpBackend::from(&lp)) {
    // Fresh Highs instances need the profiling pointer re-attached (solveLp
    // dereferences it unconditionally; see complementarityProbeSeedLp).
    highs_lp->setProfiling(mipdata.mipsolver.profiling_);
    // Repeated warm re-solves of ONE LP with only cost/bound changes: the
    // same pattern as the node LP, so carry the density estimates rather
    // than re-learning them from zero on each call (see
    // HEkk::initialiseControl).  Performance only.
    highs_lp->setHighsOptionValue("simplex_carry_densities", true);
    highs_lp->setHighsOptionValue("simplex_carry_dse_weights", true);
    // Diagnostic knob (R13, HBS_LAMBDA_CLEANUP_NATIVE_PERTURB=<multiplier>):
    // the native cleanup solver's dual cost perturbation multiplier
    // (0 = unperturbed); changes the returned vertex, not for production.
    if (const char* e = std::getenv("HBS_LAMBDA_CLEANUP_NATIVE_PERTURB"))
      highs_lp->setHighsOptionValue("dual_simplex_cost_perturbation_multiplier",
                                    std::atof(e));
    // Diagnostic knob (R13, HBS_LAMBDA_CLEANUP_NATIVE_SEED=<k>): the native
    // cleanup solver's random seed (its perturbation's random vector).
    if (const char* e = std::getenv("HBS_LAMBDA_CLEANUP_NATIVE_SEED"))
      highs_lp->setHighsOptionValue("random_seed", HighsInt(std::atoi(e)));
  }

  const HighsLp& full = *mipdata.mipsolver.model_;
  LpModel model;
  const HighsInt n = (HighsInt)lc.float_cols.size();
  const HighsInt m = (HighsInt)lc.rows.size();
  model.num_row = m;
  // Constant rows (no fixed support, not row pairs) keep these bounds for the
  // whole solve; the others are overwritten per call.  In the NON-elastic
  // (branching) build every row is relaxed by feastol on both sides: the node
  // solution satisfies these rows only to the node LP's tolerance, and once
  // propagation has pinned many duals the EXACT system (in particular the
  // stationarity equalities) can be empty while tolerance-feasible points
  // exist -- observed as kInfeasible fallbacks on enigma.  The raw dual
  // vertex is no better a witness than a feastol-relaxed cleaned point.
  // The elastic build must NOT do that: there the same slack would be handed
  // straight to the certification gate as a row violation, which is exactly
  // the defect the elastic columns exist to measure instead.
  const double feastol = elastic ? 0.0 : mipdata.feastol;
  model.row_lower.resize(m);
  model.row_upper.resize(m);
  // The closure is row-wise; it is assembled row-wise here and transposed
  // below into the model's column-wise matrix.
  std::vector<LpIndex> row_start(1, 0), row_index;
  std::vector<double> row_value;
  if (elastic) {
    worker.elastic_lo.assign(m, -1);
    worker.elastic_hi.assign(m, -1);
  }
  HighsInt num_col = n;
  for (HighsInt r = 0; r < m; ++r) {
    const auto& row = lc.rows[r];
    model.row_lower[r] =
        row.lower == -kHighsInf ? row.lower : row.lower - feastol * row.widen;
    model.row_upper[r] =
        row.upper == kHighsInf ? row.upper : row.upper + feastol * row.widen;
    for (const auto& e : row.float_entries) {
      row_index.push_back(e.first);
      row_value.push_back(e.second);
    }
    if (elastic) {
      // +1 on the lower side, -1 on the upper: activity + s_lo - s_hi in
      // [lower, upper] is activity in [lower - s_lo, upper + s_hi], so each
      // slack's VALUE is that side's violation, in the same absolute units
      // solutionFeasible measures row infeasibility in.  A side with no
      // finite bound has nothing to relax and gets no column.
      if (row.lower != -kHighsInf) {
        worker.elastic_lo[r] = num_col++;
        row_index.push_back(worker.elastic_lo[r]);
        row_value.push_back(1.0);
      }
      if (row.upper != kHighsInf) {
        worker.elastic_hi[r] = num_col++;
        row_index.push_back(worker.elastic_hi[r]);
        row_value.push_back(-1.0);
      }
    }
    row_start.push_back((LpIndex)row_index.size());
  }
  model.num_col = num_col;
  // Transpose: each column lists its rows in increasing order.
  const LpIndex num_nz = (LpIndex)row_index.size();
  model.a_start.assign(num_col + 1, 0);
  for (LpIndex k = 0; k < num_nz; ++k) ++model.a_start[row_index[k] + 1];
  for (HighsInt c = 0; c < num_col; ++c)
    model.a_start[c + 1] += model.a_start[c];
  model.a_index.resize(num_nz);
  model.a_value.resize(num_nz);
  {
    std::vector<LpIndex> fill(model.a_start.begin(), model.a_start.end() - 1);
    for (HighsInt r = 0; r < m; ++r)
      for (LpIndex k = row_start[r]; k < row_start[r + 1]; ++k) {
        const LpIndex pos = fill[row_index[k]]++;
        model.a_index[pos] = r;
        model.a_value[pos] = row_value[k];
      }
  }
  // Float columns: zero cost (their values are not what is being minimised)
  // and the MODEL's own bounds.  Elastic columns: [0, inf) at cost 1, so the
  // optimal objective is the minimum total row violation.  Unit weights, not
  // row-scaled ones, because the gate's row test is absolute too.
  model.col_cost.assign(n, 0.0);
  model.col_cost.resize(num_col, 1.0);
  model.col_lower.assign(num_col, 0.0);
  model.col_upper.assign(num_col, kHighsInf);
  for (HighsInt c = 0; c < n; ++c) {
    model.col_lower[c] = full.col_lower_[lc.float_cols[c]];
    model.col_upper[c] = full.col_upper_[lc.float_cols[c]];
  }
  if (!elastic) {
    worker.applied_lb = model.col_lower;
    worker.applied_ub = model.col_upper;
    worker.applied_cost = model.col_cost;
    worker.applied_rl = model.row_lower;
    worker.applied_ru = model.row_upper;
  }
  if (lp.loadModel(std::move(model)) == LpReturn::kError) {
    worker.lp.reset();
    return false;
  }
  worker.generation = lc.generation;
  return true;
}

static bool cleanupBackoff() {
  static const bool on = [] {
    const char* e = std::getenv("HBS_LAMBDA_CLEANUP_BACKOFF");
    return !e || std::atoi(e) != 0;
  }();
  return on;
}

HighsLambdaCleanup::Result HighsLambdaCleanup::run(
    const HighsMipSolverData& mipdata, const HighsDomain& localdom,
    const std::vector<double>& sol, HighsLambdaCleanupWorker& worker,
    std::vector<double>& cleaned_dual, std::vector<double>& cleaned_float) {
  if (!built) return Result::kFallback;
  const double feastol = mipdata.feastol;
  const HighsInt numpairs = mipdata.numComplementarityPairs();
  const double t0 = mipdata.mipsolver.timer_.read();

  // Pair values with the same local-domain clamp the branching loop uses, so
  // the weights describe what is still open in THIS node.
  std::vector<HighsMipSolverData::ComplementarityPairValue>& pv =
      worker.scratch->pv;
  pv.assign(numpairs, HighsMipSolverData::ComplementarityPairValue());
  HighsInt num_violated = 0;
  for (HighsInt i = 0; i < numpairs; ++i) {
    pv[i] = mipdata.complementarityPairValue(i, sol, &localdom);
    if (pv[i].valid && pv[i].violation > feastol) ++num_violated;
  }
  if (num_violated == 0) return Result::kFallback;
  if (cleanupBackoff() && worker.skip_left > 0) {
    --worker.skip_left;
    return Result::kFallback;
  }

  ++calls_;
  pairs_violated_ += num_violated;

  // `worker.elastic` in the test because an elastic LP is a different program
  // (extra columns, exact row bounds); run() must never inherit one.
  // Every solve below is bounded by the remaining wall time
  // (cleanupRequest).  The 10000-iteration limit is the LP's configured one.
  if (!worker.lp || worker.generation != generation || worker.elastic) {
    if (!buildWorkerLp(*this, mipdata, worker, /*elastic=*/false, 10000)) {
      ++fallbacks_;
      ++fallback_error_;
      time_ += mipdata.mipsolver.timer_.read() - t0;
      return Result::kFallback;
    }
  }
  LpSolverInterface& lp = *worker.lp;
  const HighsInt n = (HighsInt)float_cols.size();
  // HBS_LAMBDA_CLEANUP_FASTLANE: send only the entries that changed since
  // the last call, through the interface's set-form edits (every backend).
  const bool fast = lambdaCleanupFastLane();
  static const bool profile = std::getenv("HBS_LAMBDA_CLEANUP_STATS") != nullptr;
  HighsLambdaCleanupWorker::Scratch& sc = *worker.scratch;
  if (profile && fast) ++sparse_calls_;
  // Every solve is the backend's full solve with its final status checks
  // (Highs::run() on the HiGHS backend); only the edits before it differ.
  auto solve = [&](LpStart start, LpSolveResult& out) -> LpReturn {
    const double start_time = profile ? mipdata.mipsolver.timer_.read() : 0.0;
    if (profile) ++solve_calls_;
    const LpReturn status =
        lp.solve(cleanupRequest(mipdata, worker, start), out);
    if (profile) solve_time_ += mipdata.mipsolver.timer_.read() - start_time;
    return status;
  };
  const double t_update = profile ? mipdata.mipsolver.timer_.read() : 0.0;

  // Float column bounds = the node's local domain (branching fixings + FBBT
  // tightenings); anything else would score a different subproblem.
  // Track the LP-update statuses: a failed bounds/cost update leaves the LP
  // describing a DIFFERENT subproblem than the node, and the infeasible-
  // prune verdict below must never be derived from that.
  bool lp_desc_ok = true;
  {
    std::vector<double>& lb = worker.scratch->lb;
    std::vector<double>& ub = worker.scratch->ub;
    lb.resize(n);
    ub.resize(n);
    for (HighsInt c = 0; c < n; ++c) {
      lb[c] = localdom.col_lower_[float_cols[c]];
      ub[c] = localdom.col_upper_[float_cols[c]];
    }
    if (fast) {
      sc.idx.clear();
      sc.v1.clear();
      sc.v2.clear();
      for (HighsInt c = 0; c < n; ++c) {
        if (sameCleanupValue(lb[c], worker.applied_lb[c]) &&
            sameCleanupValue(ub[c], worker.applied_ub[c]))
          continue;
        sc.idx.push_back((LpIndex)c);
        sc.v1.push_back(lb[c]);
        sc.v2.push_back(ub[c]);
        worker.applied_lb[c] = lb[c];
        worker.applied_ub[c] = ub[c];
      }
      if (profile) {
        bounds_changed_ += (int64_t)sc.idx.size();
        bounds_skipped_ += n - (int64_t)sc.idx.size();
      }
      if (!sc.idx.empty())
        lp_desc_ok &= lp.changeColBounds((LpIndex)sc.idx.size(), sc.idx.data(),
                                         sc.v1.data(), sc.v2.data()) !=
                      LpReturn::kError;
    } else {
      lp_desc_ok &= lp.changeColBoundsRange(0, n - 1, lb.data(), ub.data()) !=
                    LpReturn::kError;
    }
  }

  // Sparse objective swap: zero last call's support, then install this node's
  // weights.
  //
  // DEFAULT uniform: 1.0 per violated-partner pair.  HBS_LAMBDA_CLEANUP_W=gap
  // restores w_i = |partner value|, the true complementarity gap.  Uniform
  // gives up the exact-gap reading, but an optimum of 0 still means every
  // violated pair's dual can be driven to zero -- the property the incumbent
  // overlay and the load-bearing test actually use, so the contract survives.
  // (why uniform measures better: docs/lambda_cleanup.md)
  if (!fast && !worker.cost_cols.empty()) {
    std::vector<double>& zeros = worker.scratch->zeros;
    zeros.assign(worker.cost_cols.size(), 0.0);
    lp_desc_ok &= lp.changeColCosts((LpIndex)worker.cost_cols.size(),
                                    worker.cost_cols.data(), zeros.data()) !=
                  LpReturn::kError;
    worker.cost_cols.clear();
  }
  static const bool uniform_w = [] {
    const char* p = std::getenv("HBS_LAMBDA_CLEANUP_W");
    return p == nullptr || std::strcmp(p, "gap") != 0;
  }();
  {
    std::vector<double>& w = worker.scratch->w;
    w.assign(n, 0.0);
    for (HighsInt i = 0; i < numpairs; ++i) {
      if (!pv[i].valid || pair_dual_col[i] < 0) continue;
      const double s = std::fabs(pv[i].primal);
      // Pairs with a ~zero partner get weight 0: they are free to absorb
      // dual mass, which is exactly what lets the gap reach 0 when possible.
      if (s <= feastol) continue;
      // Pairs the node solution does NOT violate (raw dual <= feastol, so
      // not branching candidates) weigh HBS_LAMBDA_CLEANUP_NONCAND_W
      // (default 1.1; 1 = the old uniform objective).  The min-gap face is
      // usually not a point, and with equal weights its residual gap could
      // sit on candidates or on these satisfied pairs at no cost difference
      // -- the solver's pivot history decided.  Where all of it lands on
      // satisfied pairs, every candidate's cleaned dual is zero and the
      // product rank falls back to the raw pick (R13: the warm pinlp lane did that on 42-50%
      // of air04 calls vs 28-34% native, ic97 19% vs 1.5%; air04 nodes
      // 1065 vs 391).  The tie-break keeps the residual on candidates; gap
      // zero still means every weighted dual is zero, so the overlay and
      // prune contracts are unchanged.  The weight is more than a tie-break:
      // a cleaned point with up to (w - 1) more total gap can win if that
      // moves dual mass onto candidates.  At 1.1 that costs pg5_34_50_50
      // ~1.10x gap at 300 s on every seed, and buys ic97 (0.58 vs base),
      // sprint02 (0.87) and the air04/air05-0.1 gains; 1.01 keeps the air
      // gains but gives back ic97 and sprint02.  1.1 kept, pg5 accepted
      // (R89 / R92, owner decision 2026-11-10, docs/lambda_cleanup.md).
      static const double noncand_w = [] {
        const char* e = std::getenv("HBS_LAMBDA_CLEANUP_NONCAND_W");
        return e ? std::atof(e) : 1.1;
      }();
      const double f = pv[i].violation > feastol ? 1.0 : noncand_w;
      w[pair_dual_col[i]] += (uniform_w ? 1.0 : s) * f;
    }
    if (fast) {
      sc.idx.clear();
      sc.v1.clear();
      for (HighsInt c = 0; c < n; ++c) {
        if (sameCleanupValue(w[c], worker.applied_cost[c])) continue;
        sc.idx.push_back((LpIndex)c);
        sc.v1.push_back(w[c]);
        worker.applied_cost[c] = w[c];
      }
      if (profile) {
        costs_changed_ += (int64_t)sc.idx.size();
        costs_skipped_ += n - (int64_t)sc.idx.size();
      }
      if (!sc.idx.empty())
        lp_desc_ok &= lp.changeColCosts((LpIndex)sc.idx.size(), sc.idx.data(),
                                        sc.v1.data()) != LpReturn::kError;
    } else {
      std::vector<double>& vals = worker.scratch->vals;
      vals.clear();
      for (HighsInt c = 0; c < n; ++c) {
        if (w[c] == 0.0) continue;
        worker.cost_cols.push_back(c);
        vals.push_back(w[c]);
      }
      if (!worker.cost_cols.empty())
        lp_desc_ok &= lp.changeColCosts((LpIndex)worker.cost_cols.size(),
                                        worker.cost_cols.data(), vals.data()) !=
                      LpReturn::kError;
    }
  }

  // Rows with fixed support get the node solution folded into the RHS; rows
  // that are row_pairs rows additionally read their bounds from the local
  // domain (row-active branching tightens row bounds node-locally).  The
  // folded RHS inherits the node solution's tolerance: sol satisfies these
  // rows only to the node LP's unscaled feasibility tolerance, so demanding
  // the cleanup LP's tighter default on the shifted (in particular equality)
  // rows manufactures infeasible-by-epsilon systems.  Relax shifted rows by
  // feastol -- the raw dual vertex also satisfies stationarity only to
  // tolerance, so a feastol-relaxed cleaned point is no worse a witness.
  // Row widening is feastol * row.widen (feastol in ORIGINAL units, see
  // Row::widen).  `full_widen` instead widens every row by feastol in
  // presolved units, as before issue #36, and also rewrites the constant
  // rows; `all_rows` rewrites the constant rows at their own widening (to
  // restore them after a full-widen solve).  Only the per-call update
  // (neither flag) uses the fast lane's skip-unchanged path; the re-check
  // writes every row it touches and keeps the applied caches in step.
  auto setRowBounds = [&](bool full_widen, bool all_rows) {
    const bool sparse = fast && !full_widen && !all_rows;
    if (sparse) {
      sc.idx.clear();
      sc.v1.clear();
      sc.v2.clear();
    }
    bool desc_ok = true;
    int64_t mutable_rows = 0;
    for (size_t r = 0; r < rows.size(); ++r) {
      const Row& row = rows[r];
      const bool constant_row = !row.is_row_pair && row.fixed_entries.empty();
      if (constant_row && !full_widen && !all_rows) continue;
      if (!constant_row) ++mutable_rows;
      double shift = 0.0;
      // Guarded for the same reason complementarityPairValue guards: the
      // codebase treats a short node solution as reachable, and this indexes
      // it by MODEL column.  Practically unreachable (the relaxation carries
      // numCol columns), but it is a read off the end if it ever is.
      for (const auto& e : row.fixed_entries)
        if (e.first >= 0 && e.first < (HighsInt)sol.size())
          shift += e.second * sol[e.first];
      const double tol = feastol * (full_widen ? 1.0 : row.widen);
      double rl =
          row.is_row_pair ? localdom.row_lower_[row.model_row] : row.lower;
      double ru =
          row.is_row_pair ? localdom.row_upper_[row.model_row] : row.upper;
      if (rl != -kHighsInf) rl -= shift + tol;
      if (ru != kHighsInf) ru -= shift - tol;
      const LpIndex ri = (LpIndex)r;
      if (sparse) {
        if (sameCleanupValue(rl, worker.applied_rl[r]) &&
            sameCleanupValue(ru, worker.applied_ru[r]))
          continue;
        sc.idx.push_back(ri);
        sc.v1.push_back(rl);
        sc.v2.push_back(ru);
      } else {
        desc_ok &= lp.changeRowBounds(1, &ri, &rl, &ru) != LpReturn::kError;
      }
      if (fast) {
        worker.applied_rl[r] = rl;
        worker.applied_ru[r] = ru;
      }
    }
    if (sparse) {
      if (profile) {
        rows_changed_ += (int64_t)sc.idx.size();
        rows_skipped_ += mutable_rows - (int64_t)sc.idx.size();
      }
      if (!sc.idx.empty())
        desc_ok &= lp.changeRowBounds((LpIndex)sc.idx.size(), sc.idx.data(),
                                      sc.v1.data(), sc.v2.data()) !=
                   LpReturn::kError;
    }
    return desc_ok;
  };
  lp_desc_ok &= setRowBounds(false, false);
  if (profile) update_time_ += mipdata.mipsolver.timer_.read() - t_update;
  if (!lp_desc_ok) {
    // The LP no longer matches the node; rebuild next call and fall back.
    worker.generation = -1;
    ++fallbacks_;
    time_ += mipdata.mipsolver.timer_.read() - t0;
    return Result::kFallback;
  }

  // Warm start from the retained basis is automatic (persistent instance,
  // presolve off, only costs and bounds changed).
  LpSolveResult result;
  solve(LpStart::kWarm, result);
  lp_iters_ += lastRunIters(result);
  LpReturn run_status = LpReturn::kOk;
  if (cleanupBackoff() && !worker.clamp &&
      (result.status == LpStatus::kIterationLimit ||
       result.status == LpStatus::kTimeLimit)) {
    worker.futile_streak = std::min(worker.futile_streak + 1, 10);
    worker.skip_left = ((int64_t)1 << worker.futile_streak) - 1;
    ++fallbacks_;
    ++fallback_iterlimit_;
    time_ += mipdata.mipsolver.timer_.read() - t0;
    return Result::kFallback;
  }
  if (result.status == LpStatus::kOptimal) worker.futile_streak = 0;
  if (result.status != LpStatus::kOptimal) {
    // The persistent warm basis degrades under the stream of exact ub=0
    // fixings (observed as kUnknown verdicts on a 106-column LP that is
    // plainly feasible).  These LPs are tiny; a cold re-solve costs
    // microseconds and converts nearly all of them.
    ++retries_cold_;
    run_status = solve(LpStart::kCold, result);
    lp_iters_ += lastRunIters(result);
  }
  // A failed solve must not feed the prune below: its status is not a
  // proof of anything.
  if (run_status == LpReturn::kError) {
    ++fallbacks_;
    ++fallback_error_;
    time_ += mipdata.mipsolver.timer_.read() - t0;
    return Result::kFallback;
  }
  const bool ok = result.status == LpStatus::kOptimal;
  // Status of the REAL system, before the mixed-row probe below can overwrite
  // it; the fallback counters classify against this.
  const LpStatus st_real = result.status;
  // The mixed-row probe below errored: this fallback is a failed solve, not
  // an infeasible system, and is counted as one.
  bool probe_errored = false;
  // A prune must not rest on the narrowed widening (issue #36): rows scaled
  // by presolve are widened by far less than feastol in presolved units, so
  // an LP that is infeasible only for lack of that slack proves nothing the
  // pre-#36 system would not have refuted.  Before declaring a prune,
  // re-solve with every row widened by feastol as before, and prune only if
  // that is infeasible too.  The constant rows are restored afterwards.
  auto infeasibleAtFullWidening = [&]() {
    if (!has_narrowed_rows) return true;
    ++prune_rechecks_;
    if (!setRowBounds(true, true)) {
      // Rows partly rewritten: no confirmation, and the LP no longer
      // matches the node -- rebuild on the next call.
      worker.generation = -1;
      return false;
    }
    LpSolveResult recheck;
    const LpReturn st = solve(LpStart::kCold, recheck);
    lp_iters_ += lastRunIters(recheck);
    const bool infeasible =
        st != LpReturn::kError && recheck.status == LpStatus::kInfeasible;
    if (!setRowBounds(false, true)) worker.generation = -1;
    return infeasible;
  };
  if (!ok) {
    // A proven-infeasible COLD solve of the self-contained system is a
    // subtree prune: stationarity has no primal columns, so "no dual point
    // within the local domain satisfies it (even feastol-relaxed)" holds for
    // every (x, y) the subtree could ever visit.  The typical source is
    // cutoff-conditional dual-bound tightening (redcost/propagation) applied
    // after the node LP solved -- the node LP never saw these bounds, FBBT
    // cannot refute the row system, and only this LP notices.  kUnknown or
    // an iteration-limit out prove nothing and fall back to raw values.
    if (rows_self_contained && st_real == LpStatus::kInfeasible &&
        infeasibleAtFullWidening()) {
      ++infeas_prunes_;
      time_ += mipdata.mipsolver.timer_.read() - t0;
      return Result::kInfeasiblePrune;
    }
    if (!rows_self_contained && st_real == LpStatus::kInfeasible) {
      // Mixed rows (e.g. the now-default -R lin_sd row) carry node-valued
      // fixed entries, so infeasibility of the FULL system proves nothing
      // about the subtree.  But the pure-dual row subset alone still does:
      // dropping rows only weakens the system, so if the subsystem without
      // the mixed rows is infeasible under the local bounds, so is every
      // completion at every (x, y) of the subtree.  Probe it by freeing the
      // mixed rows and re-solving cold; the freed bounds are rewritten by
      // the per-call update on the next call, so nothing needs restoring.
      bool has_pure_dual_row = false;
      bool probe_desc_ok = true;
      const double t_probe_update =
          profile ? mipdata.mipsolver.timer_.read() : 0.0;
      for (size_t r = 0; r < rows.size(); ++r) {
        const Row& row = rows[r];
        if (row.is_row_pair || !row.fixed_entries.empty()) {
          const LpIndex ri = (LpIndex)r;
          const double free_lo = -kLpInf, free_up = kLpInf;
          probe_desc_ok &= lp.changeRowBounds(1, &ri, &free_lo, &free_up) !=
                           LpReturn::kError;
          // Force the next sparse call to restore every row freed here.
          worker.applied_rl[r] = -kLpInf;
          worker.applied_ru[r] = kLpInf;
        } else {
          has_pure_dual_row = true;
        }
      }
      if (profile)
        update_time_ += mipdata.mipsolver.timer_.read() - t_probe_update;
      if (!probe_desc_ok) {
        worker.generation = -1;
        probe_errored = true;
      } else if (has_pure_dual_row) {
        const LpReturn probe_status = solve(LpStart::kCold, result);
        probe_errored = probe_status == LpReturn::kError;
        lp_iters_ += lastRunIters(result);
        if (probe_status != LpReturn::kError &&
            result.status == LpStatus::kInfeasible) {
          // Re-check the pure-dual subsystem at the full widening: free the
          // mixed rows again after setRowBounds rewrites them.
          bool recheck_infeasible = true;
          if (has_narrowed_rows) {
            ++prune_rechecks_;
            bool desc_ok = setRowBounds(true, true);
            for (size_t r = 0; r < rows.size(); ++r)
              if (rows[r].is_row_pair || !rows[r].fixed_entries.empty()) {
                const LpIndex ri = (LpIndex)r;
                const double free_lo = -kLpInf, free_up = kLpInf;
                desc_ok &= lp.changeRowBounds(1, &ri, &free_lo, &free_up) !=
                           LpReturn::kError;
                worker.applied_rl[r] = -kLpInf;
                worker.applied_ru[r] = kLpInf;
              }
            recheck_infeasible = false;
            if (desc_ok) {
              LpSolveResult recheck;
              const LpReturn st = solve(LpStart::kCold, recheck);
              lp_iters_ += lastRunIters(recheck);
              recheck_infeasible = st != LpReturn::kError &&
                                   recheck.status == LpStatus::kInfeasible;
            }
            if (!desc_ok || !setRowBounds(false, true)) worker.generation = -1;
          }
          if (!recheck_infeasible) {
            ++fallbacks_;
            ++fallback_infeasible_;
            time_ += mipdata.mipsolver.timer_.read() - t0;
            return Result::kFallback;
          }
          ++infeas_prunes_;
          time_ += mipdata.mipsolver.timer_.read() - t0;
          return Result::kInfeasiblePrune;
        }
      }
    }
    ++fallbacks_;
    // Classify against the status of the REAL solve, captured before the
    // mixed-row probe above ran: `result` here would be the PROBE's status,
    // which misattributes exactly the cases these counters exist to explain.
    if (probe_errored)
      ++fallback_error_;
    else if (st_real == LpStatus::kInfeasible)
      ++fallback_infeasible_;
    else if (st_real == LpStatus::kIterationLimit)
      ++fallback_iterlimit_;
    time_ += mipdata.mipsolver.timer_.read() - t0;
    return Result::kFallback;
  }

  cleaned_float = lp.colValues();
  cleaned_dual.resize(numpairs);
  for (HighsInt i = 0; i < numpairs; ++i) {
    cleaned_dual[i] = pair_dual_col[i] >= 0 ? cleaned_float[pair_dual_col[i]]
                                            : pv[i].dual;
    if (pv[i].valid && pv[i].violation > feastol &&
        std::fabs(cleaned_dual[i]) <= feastol)
      ++pairs_zeroed_;
  }
  time_ += mipdata.mipsolver.timer_.read() - t0;
  return Result::kCleaned;
}

bool HighsLambdaCleanup::repairAtFixedPrimal(
    const HighsMipSolverData& mipdata, const std::vector<double>& sol,
    HighsLambdaCleanupWorker& worker, std::vector<double>& repaired,
    double& residual) {
  residual = kHighsInf;
  last_repair_verdict = RepairVerdict::kNotAttempted;
  if (!built) return false;
  // ONE tolerance, read from the gate that will judge the repaired candidate
  // (HighsMipSolver::solutionFeasible).  mipdata.feastol is assigned from the
  // same option and never re-scaled, so the two agree today; the assert keeps
  // that an invariant rather than a coincidence, because BOTH uses below
  // depend on it:
  //   * the complementarity fixings: pinning the dual to 0 whenever
  //     |primal| > certtol is what makes min(|primal|, |dual|) = 0 under the
  //     gate's own measure, and leaving it free when |primal| <= certtol
  //     passes that measure whatever the dual is.  Read against a LOOSER
  //     tolerance than the gate's, a pair could be left free while the gate
  //     still calls its primal side slack.  (The original-space gate judges
  //     the primal side in the bound-test form, complPairViolation, which
  //     accepts at least what |primal| <= certtol accepts, so pinning by the
  //     residual form here is at worst stricter -- never looser.);
  //   * the residual acceptance test, which is the same absolute row
  //     infeasibility the gate computes.
  // Nothing here may be loosened to make a candidate pass.
  const double certtol =
      mipdata.mipsolver.options_mip_->mip_feasibility_tolerance;
  assert(certtol == mipdata.feastol);
  const HighsInt numpairs = mipdata.numComplementarityPairs();
  const double t0 = mipdata.mipsolver.timer_.read();

  const HighsInt n = (HighsInt)float_cols.size();
  if (n == 0) return false;
  // An LP built by run() is a different program (feastol-widened rows, no
  // slack columns), so it is rebuilt rather than reused.  In practice this
  // worker is only ever used from here, so the rebuild fires once.
  // run()'s 10000-iteration cap is sized for per-NODE cleanup where the LP
  // is WARM-STARTED and only costs and bounds move between calls.  This
  // caller's FIRST solve is COLD, on an LP whose float set is seeded from
  // every complementarity pair -- ~90k columns on the larger KKT models, plus
  // the elastic slacks -- where 10000 iterations returns kUnknown ("no
  // verdict") instead of a verdict we can act on.  That is what made the
  // repair unavailable on sing44_0_100 (89373 pairs) while succeeding on
  // atlanta-ip_0_100 (60439).  Scale the cap with the LP, floored at the
  // original value.  HBS_USERSOL_REPAIR_ITERS overrides; 0 = unlimited.
  // n is fixed per structure generation, so the cap is set when the LP is
  // built for it.
  //
  // The attempt is counted before the build, so a build failure (counted in
  // repair_lp_failed_) never shows more failures than attempts.
  ++repair_attempts_;
  if (!worker.lp || worker.generation != generation || !worker.elastic) {
    static const HighsInt cap_env = [] {
      const char* e = std::getenv("HBS_USERSOL_REPAIR_ITERS");
      return e ? (HighsInt)std::atoi(e) : (HighsInt)-1;
    }();
    HighsInt cap = cap_env;
    if (cap < 0) cap = std::max((HighsInt)10000, (HighsInt)(20 * n));
    if (!buildWorkerLp(*this, mipdata, worker, /*elastic=*/true,
                       cap == 0 ? kLpCountInf : LpCount(cap))) {
      ++repair_lp_failed_;
      repair_time_ += mipdata.mipsolver.timer_.read() - t0;
      return false;
    }
  }
  LpSolverInterface& lp = *worker.lp;
  // Same wall-time bound as run() (cleanupRequest): this caller's cold
  // solves can be very large (float set seeded from every pair), so an
  // uncapped or high iteration cap must not let one solve run past -t.  A
  // time-limited LP returns non-optimal, which the status handling below
  // maps to kNoVerdict (never a prune/repair).

  // Float bounds come from the MODEL, which already carries every dual-side
  // presolve pin (a pinned column arrives as [0, 0]).  Deliberately NOT from
  // a HighsDomain: worker domains carry node-local and cutoff-conditional
  // redcost tightenings, and certifying a candidate against those could
  // exclude a valid optimum.
  const HighsLp& full = *mipdata.mipsolver.model_;
  std::vector<double>& lb = worker.scratch->lb;
  std::vector<double>& ub = worker.scratch->ub;
  lb.resize(n);
  ub.resize(n);
  for (HighsInt c = 0; c < n; ++c) {
    lb[c] = full.col_lower_[float_cols[c]];
    ub[c] = full.col_upper_[float_cols[c]];
  }

  // Complementarity, with (x, y) fixed, is no longer a disjunction: a pair
  // whose PRIMAL side is slack at `sol` forces its dual to zero; a tight one
  // leaves the dual free.  Both are bound fixings, which is exactly what
  // turns the dual-completion problem into an LP.  The test is |primal| >
  // certtol -- the gate's own tolerance, see the contract above.  Pairs whose
  // dual did not make the float set keep the candidate's own value and are
  // re-certified downstream.
  for (HighsInt i = 0; i < numpairs; ++i) {
    const HighsMipSolverData::ComplementarityPairValue pv =
        mipdata.complementarityPairValue(i, sol, nullptr);
    if (!pv.valid || pv.dual_col < 0 ||
        pv.dual_col >= (HighsInt)cleanup_col_of.size())
      continue;
    const HighsInt c = cleanup_col_of[pv.dual_col];
    if (c < 0) continue;
    if (std::fabs(pv.primal) > certtol) {
      // Pin to the value CLOSEST TO ZERO the model allows, not to a literal
      // zero.  Duals normally arrive with lower bound 0 and the two coincide,
      // but the closure can admit a dual column whose model bounds exclude 0
      // (see the pair_dual_col comment in build()), and overwriting the bound
      // there would hand back a point violating a bound the gate checks --
      // while intersecting would leave lower > upper, which is not a bound
      // change any LP will accept.  The clamped pin minimises |dual| and so
      // minimises min(|primal|, |dual|), the gate's own complementarity
      // measure; if even that minimum is too big, the gate rejects, which is
      // the correct outcome and not this function's call to make.
      const double pin = std::max(lb[c], std::min(0.0, ub[c]));
      lb[c] = pin;
      ub[c] = pin;
    }
  }
  bool ok_desc =
      lp.changeColBoundsRange(0, n - 1, lb.data(), ub.data()) !=
      LpReturn::kError;

  // The objective is the elastic columns' unit costs, installed at build time
  // and never changed.  Only float columns a previous call gave a cost need
  // clearing; on this worker that list is always empty (run() never touches
  // it), but clearing it keeps the invariant local instead of assumed.
  if (!worker.cost_cols.empty()) {
    std::vector<double>& vals = worker.scratch->vals;
    vals.assign(worker.cost_cols.size(), 0.0);
    ok_desc &= lp.changeColCosts((LpIndex)worker.cost_cols.size(),
                                 worker.cost_cols.data(),
                                 vals.data()) != LpReturn::kError;
    worker.cost_cols.clear();
  }

  // Fold the FIXED primal entries at this candidate into the row bounds --
  // the step that makes this "the KKT system at this (x, y)".  No feastol
  // widening, unlike run(): the whole point is to MEASURE the miss (through
  // the elastic columns) rather than to be handed feastol of it and hand that
  // straight on to the gate.  Row-pair rows take their bounds from the model,
  // not a node-local tightening: we are certifying against the model.
  for (size_t r = 0; r < rows.size(); ++r) {
    const Row& row = rows[r];
    if (!row.is_row_pair && row.fixed_entries.empty()) continue;
    double shift = 0.0;
    for (const auto& e : row.fixed_entries)
      if (e.first >= 0 && e.first < (HighsInt)sol.size())
        shift += e.second * sol[e.first];
    double rl = row.lower;
    double ru = row.upper;
    if (rl != -kHighsInf) rl -= shift;
    if (ru != kHighsInf) ru -= shift;
    const LpIndex ri = (LpIndex)r;
    ok_desc &= lp.changeRowBounds(1, &ri, &rl, &ru) != LpReturn::kError;
  }
  if (!ok_desc) {
    worker.generation = -1;  // LP no longer describes the system; rebuild
    last_repair_verdict = RepairVerdict::kNotAttempted;
    ++repair_lp_failed_;
    repair_time_ += mipdata.mipsolver.timer_.read() - t0;
    return false;
  }

  LpSolveResult result;
  lp.solve(cleanupRequest(mipdata, worker, LpStart::kWarm), result);
  repair_lp_iters_ += lastRunIters(result);
  if (result.status != LpStatus::kOptimal) {
    // Same warm-basis degradation run() documents under streams of exact
    // ub=0 fixings; these LPs are tiny, so a cold re-solve is cheap.
    ++repair_retries_cold_;
    if (lp.solve(cleanupRequest(mipdata, worker, LpStart::kCold), result) ==
        LpReturn::kError) {
      last_repair_verdict = RepairVerdict::kNoVerdict;
      ++repair_lp_failed_;
      repair_time_ += mipdata.mipsolver.timer_.read() - t0;
      return false;
    }
    repair_lp_iters_ += lastRunIters(result);
  }
  if (result.status != LpStatus::kOptimal) {
    // With the elastic columns the row system alone can no longer be
    // infeasible, so this is an LP failure (iteration limit, kUnknown), not
    // a verdict about the candidate.  Infeasible is still reachable through
    // the COLUMN bounds -- a pair whose dual must be 0 for complementarity
    // and nonzero to respect its model bound -- and that IS information: this
    // (x, y) admits no KKT completion -- reported as such through
    // last_repair_verdict, so the discard message does not call a proof about
    // the point an LP failure or vice versa.  Neither is a subtree prune,
    // because the rows carry this candidate's fixed primal entries (the same
    // reason run() refuses to prune on mixed rows).
    last_repair_verdict = result.status == LpStatus::kInfeasible
                              ? RepairVerdict::kNoCompletion
                              : RepairVerdict::kNoVerdict;
    ++repair_lp_failed_;
    repair_time_ += mipdata.mipsolver.timer_.read() - t0;
    return false;
  }

  const std::vector<double>& v = lp.colValues();
  if ((LpIndex)v.size() < lp.numCols()) {
    last_repair_verdict = RepairVerdict::kNoVerdict;
    ++repair_lp_failed_;
    repair_time_ += mipdata.mipsolver.timer_.read() - t0;
    return false;
  }

  // The residual reported is the LARGEST single-row violation, because that
  // is what the gate tests (max row infeasibility <= certtol); the LP
  // minimises their SUM, which bounds the max and is an LP rather than the
  // min-max program.  A sum optimum of 0 gives max 0, so an exactly
  // completable candidate is still recognised as exact.
  double max_viol = 0.0;
  for (size_t r = 0; r < rows.size(); ++r) {
    if (worker.elastic_lo[r] >= 0)
      max_viol = std::max(max_viol, v[worker.elastic_lo[r]]);
    if (worker.elastic_hi[r] >= 0)
      max_viol = std::max(max_viol, v[worker.elastic_hi[r]]);
  }
  residual = max_viol;
  repair_max_residual_ = std::max(repair_max_residual_, max_viol);
  if (max_viol > certtol) {
    // A dual completion exists only with more slack than the gate allows.
    // Leave `repaired` untouched so the caller reports the candidate's own
    // violations, and let it be discarded -- that is the gate doing its job,
    // not a case to widen the tolerance for.
    last_repair_verdict = RepairVerdict::kOverTolerance;
    ++repair_over_tol_;
    repair_time_ += mipdata.mipsolver.timer_.read() - t0;
    return false;
  }

  last_repair_verdict = RepairVerdict::kWithinTolerance;
  ++repair_within_tol_;
  for (HighsInt c = 0; c < n; ++c) {
    const HighsInt col = float_cols[c];
    if (col < 0 || col >= (HighsInt)repaired.size()) continue;
    repaired[col] = v[c];
  }
  repair_time_ += mipdata.mipsolver.timer_.read() - t0;
  return true;
}
