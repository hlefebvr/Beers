// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for PadmReformulation (see padm_reformulation.h):
///         the two-block penalty-ADM reformulation used by the PADM heuristic
///         (build/update of the 1st and 2nd block models, strong-duality error
///         evaluation, objective cut, penalty weights).  Trivial accessors stay
///         inline in the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <beers/padm/padm_reformulation.h>
#include <beers/lp_iface/LpRouteTally.h>

#include <limits>

namespace beers
{
  namespace padm_heuristic
  {
namespace
{
// HFactor build ticks per policy tick.  HEkk's synthetic ticks count only
// FTRAN/BTRAN/DSE updates, so a solve that refactorizes every few
// iterations does its work unseen: neos-1337307_0_100's node-PADM 1st
// block (primal simplex, PossiblySingularBasis reinversions every ~3.4
// iterations) ran 86 s for 4e8 ticks, 2 s of policy work, and its run
// reached the global deadline.  One second of INVERT measured 0.7-2.0e10
// build ticks over eight node-PADM instances (Apple M-series), against the
// 2.1e8 policy ticks per second of det_ticks_per_sec(); 64 charges that
// solve 57 s and adds ~1.5% to ordinary runs, whose build and update ticks
// are about equal.  (measurement: docs/determinism.md)
constexpr double kBuildTicksPerPolicyTick = 64.0;

// Policy ticks per PRICE/CHUZC/CHUZR entry visited (HEkk::cumulativeScanWork).
// The factor ticks leave PRICE and CHUZC free, which on a short, wide block
// is nearly all the work: nw04-0.100000's 1st block (37 x 87482, 724k
// nonzeros) charged 1.4e6 factor ticks per second of wall, so a node-PADM
// solve ran 109618 iterations (165 s) on a 14.5 s budget.  Charging the
// entries the kernels visit measures that work instead of guessing it per
// iteration: timing every PADM block solve on seven instances
// (metalgearray, -t 120, 2026-11), the purely scan-bound nw04 block costs
// 1.23 ns per entry, i.e. 0.26 policy ticks at det_ticks_per_sec() = 2.1e8, and
// 0.25 puts that block at 2.05e8 work per wall second, the policy rate.
// Over all blocks the work/wall spread is flat for 0.25-0.5 (log-sd 0.91
// against 1.71 without the term).  Ordinary blocks get +2-50 % (scan/factor
// 0.1-1.9 x 0.25); the sprint02 root 1st block is charged 2.3e8 per wall
// second, about its measured Mac wall equivalent, below its probe clamp.
// (measurement: docs/determinism.md)
constexpr double kPolicyTicksPerScanEntry = 0.25;

// Policy ticks per LP presolve / postsolve unit (Highs::cumulativePresolveWork,
// cumulativePostsolveWork; the units the auxiliary-LP clock defined).  A
// block's cold first solve presolves, and the factor and scan terms book none
// of it: nw04-0.100000's 1st block (37 x 87482) spends 0.46 s of its 0.96 s in
// presolve, square47_0_100's 2nd block 3.3 s of 7.3 s.  Timing the 68
// presolving PADM block solves of the 2026-11-16 census (metalgearray, seed 0,
// 32 cells): 126 ns per presolve unit (p10 85, p90 226), 3.5 ns per postsolve
// unit (48 solves; p10 2.6, p90 5.4), i.e. 26 and 0.73 policy ticks at
// det_ticks_per_sec() = 2.1e8, the rate the scan term is priced at.  The
// auxiliary-LP clock prices the same units separately, in synthetic ticks
// (HighsLpBackend::kAuxTicksPerPresolveWork 39, kAuxTicksPerPostsolveWork
// 0.85).  (measurement: docs/determinism.md)
constexpr double kPolicyTicksPerPresolveWork = 26.0;
constexpr double kPolicyTicksPerPostsolveWork = 0.73;

double
padm_work(const Highs& m)
{
  return m.cumulativeSyntheticTick()
    + m.cumulativeBuildSyntheticTick() / kBuildTicksPerPolicyTick
    + m.cumulativeScanWork() * kPolicyTicksPerScanEntry
    + m.cumulativePresolveWork() * kPolicyTicksPerPresolveWork
    + m.cumulativePostsolveWork() * kPolicyTicksPerPostsolveWork;
}

// One finished block solve in the route tally: a MIP block's LPs pass the
// routes of its own solver, a continuous block is solved outside them.
void
tally_block_solve(const Highs& m,
		  std::chrono::steady_clock::time_point wall0)
{
  lpRouteTallyBlockSolve(
    m.getLp().isMip(),
    std::max<HighsInt>(0, m.getInfo().simplex_iteration_count),
    std::chrono::duration<double>(
      std::chrono::steady_clock::now() - wall0).count());
}
} // namespace

PadmReformulation::PadmReformulation(const InstanceData& instance_data,
		      RelaxationMode relaxation_mode)
	:	  data_(),
	  map_Gl_index_to_Gl_unique_pos_(),
	  relaxation_mode_(relaxation_mode),
	  has_objective_cut_(false),
	  objective_cut_row_(0),
	  strong_duality_error_(4.2e6),
	  ul_objective_value_(0),
	  ul_p_objective_value_(0),
	  ll_objective_value_(0)
      {
	::beers::util::hgs_init(model_1st_);
	::beers::util::hgs_init(model_2nd_);
	data_ = instance_data;
      }

void
PadmReformulation::build_models()
      {
	// idempotent: a persistent instance (in-tree node heuristic) is
	// solved repeatedly through PadmHeuristic::solve, which calls
	// build_models each time
	if (models_built_) return;
	models_built_ = true;

	// map each Gl index to its position among Gl.unique_indices()
	// (holes for indices not present)
	map_Gl_index_to_Gl_unique_pos_.resize(data_.num_primal_vars);
	Count Gl_unique_pos = 0;
	for (Index global_var_idx : data_.Gl.unique_indices())
	  {
	    map_Gl_index_to_Gl_unique_pos_[global_var_idx] = Gl_unique_pos;
	    ++Gl_unique_pos;
	  }

	build_1st();

	build_2nd();

	// diagnostics: enable solver logging via environment variable --
	// never on a quiet instance (set_quiet), whose output stays off
	if (quiet_)
	  {
	    ::beers::util::hgs_param(model_1st_, util::SolverIntParam::OUTPUT_FLAG, IntValue(0), false);
	    ::beers::util::hgs_param(model_2nd_, util::SolverIntParam::OUTPUT_FLAG, IntValue(0), false);
	  }
	else if (::beers::util::beers_env_on("BEERS_PADM_SOLVER_LOG", false))
	  {
	    ::beers::util::hgs_param(model_1st_, util::SolverIntParam::OUTPUT_FLAG, IntValue(1), false);
	    ::beers::util::hgs_param(model_2nd_, util::SolverIntParam::OUTPUT_FLAG, IntValue(1), false);
	    auto unique_pairs = [](const SparseMatrix& m) {
	      std::set<std::pair<Index, Index>> s;
	      for (Count pos = 0; pos < m.num_nonzeros(); ++pos)
		s.insert({m.row(pos), m.col(pos)});
	      return s.size();
	    };
	    std::cout << "[padm-debug] split: ul_constrs " << data_.ul_num_primal_constraints
		      << ", ll_constrs " << data_.ll_num_primal_constraints
		      << ", ul_vars " << data_.ul_num_primal_vars
		      << ", ll_vars " << data_.ll_num_primal_vars << std::endl;
	    std::cout << "[padm-debug] instance matrices (nnz/unique): "
		      << "A " << data_.A.num_nonzeros() << "/" << unique_pairs(data_.A)
		      << ", B " << data_.B.num_nonzeros() << "/" << unique_pairs(data_.B)
		      << ", C " << data_.C.num_nonzeros() << "/" << unique_pairs(data_.C)
		      << ", D " << data_.D.num_nonzeros() << "/" << unique_pairs(data_.D)
		      << ", dl " << data_.dl.num_nonzeros()
		      << ", ll_lb " << data_.ll_num_var_with_lb
		      << ", ll_ub " << data_.ll_num_var_with_ub
		      << " | model1 " << ::beers::util::hgs_num_vars(model_1st_) << "x" << ::beers::util::hgs_num_constrs(model_1st_)
		      << ", model2 " << ::beers::util::hgs_num_vars(model_2nd_) << "x" << ::beers::util::hgs_num_constrs(model_2nd_)
		      << std::endl;
	  }
      }

// BEERS_PADM_SUBSOLVE_TRACE, read once per process.
static bool
padm_subsolve_trace()
      {
	static const bool on = std::getenv("BEERS_PADM_SUBSOLVE_TRACE") != nullptr;
	return on;
      }

void
PadmReformulation::begin_trace(const Highs& m, double time_limit)
      {
	if (!padm_subsolve_trace()) return;
	trace_start_.update = m.cumulativeSyntheticTick();
	trace_start_.build = m.cumulativeBuildSyntheticTick();
	trace_start_.scan = m.cumulativeScanWork();
	trace_start_.presolve = m.cumulativePresolveWork();
	trace_start_.postsolve = m.cumulativePostsolveWork();
	trace_start_.run_time = m.getRunTime();
	trace_start_.time_limit = time_limit;
      }

void
PadmReformulation::arm_tick_clamp(Highs& m, double tick_clamp)
      {
	// tick_clamp <= 0: no tick cap, only the stop flag (set_stop_flag).
	// THIS solve's work is its factor and scan work since the arm
	// (padm_work), as trace_solve reports it.
	const double ticks0 = padm_work(m);
	const double stop_tick = tick_clamp > 0.0
	  ? ticks0 + tick_clamp
	  : std::numeric_limits<double>::infinity();
	Highs* mp = &m;
	const std::atomic<bool>* flag = stop_flag_;
	// the last callback's iterations and work, for the trace line only
	ClampObservation* seen = padm_subsolve_trace() ? &clamp_seen_ : nullptr;
	clamp_seen_ = ClampObservation();
	// The presolve is counted work, so the clamp bounds it too (it runs
	// before the first callback): the whole clamp, in presolve units.
	if (tick_clamp > 0.0)
	  m.setPresolveWorkLimit(tick_clamp / kPolicyTicksPerPresolveWork);
	m.setCallback(
	  [mp, stop_tick, ticks0, flag, seen](int, const std::string&,
				const HighsCallbackOutput* data_out,
				HighsCallbackInput* data_in, void*)
	  {
	    const double work = padm_work(*mp);
	    if (seen)
	      {
		seen->iterations = data_out
		  ? double(std::max<HighsInt>(0, data_out->simplex_iteration_count))
		  : 0.0;
		// largest increment between two readings (the first from 0)
		const double w = work - ticks0;
		seen->max_step = std::max(seen->max_step,
					  w - std::max(seen->work, 0.0));
		seen->work = w;
	      }
	    if (work > stop_tick
		|| (flag && flag->load(std::memory_order_relaxed)))
	      data_in->user_interrupt = true;
	  },
	  nullptr);
	m.startCallback(kCallbackSimplexInterrupt);
      }

void
PadmReformulation::trace_solve(const Highs& m, double ticks0,
                               const char* block, double wall_secs,
                               bool clamped, double tick_clamp) const
      {
	// BEERS_PADM_SUBSOLVE_TRACE: one line per LP block solve.  A solve's
	// work is update ticks + build ticks / 64 + scan entries x 0.25 +
	// presolve units x 26 + postsolve units x 0.73 (padm_work), the
	// measure synthetic_ticks() and the clamp both use; update, build
	// (already / 64), scan, presolve and postsolve (raw units) are printed
	// apart.  (A per-iteration pricing floor in place of the scan term
	// was measured and dropped: docs/measured_negatives.md.)
	if (!padm_subsolve_trace()) return;
	const double it = double(std::max<HighsInt>(0, m.getInfo().simplex_iteration_count));
	std::fprintf(stderr,
	    "[padm-sub] %s m=%d n=%d nz=%lld status=%d it=%.17g "
	    "update=%.17g build=%.17g scan=%.17g presolve=%.17g "
	    "postsolve=%.17g work=%.17g clamp=%.17g "
	    "cb_it=%.17g cb_work=%.17g cb_max_step=%.17g time_limit=%.17g "
	    "run_time0=%.17g "
	    "wall=%.17g inst=%p total=%.17g\n", block,
	    int(m.getLp().num_row_), int(m.getLp().num_col_),
	    (long long)m.getLp().a_matrix_.numNz(), int(m.getModelStatus()), it,
	    m.cumulativeSyntheticTick() - trace_start_.update,
	    (m.cumulativeBuildSyntheticTick() - trace_start_.build) / kBuildTicksPerPolicyTick,
	    m.cumulativeScanWork() - trace_start_.scan,
	    m.cumulativePresolveWork() - trace_start_.presolve,
	    m.cumulativePostsolveWork() - trace_start_.postsolve,
	    padm_work(m) - ticks0, clamped ? tick_clamp : 0.0,
	    clamped ? clamp_seen_.iterations : -1.0,
	    clamped ? clamp_seen_.work : -1.0,
	    clamped ? clamp_seen_.max_step : -1.0, trace_start_.time_limit, trace_start_.run_time,
	    wall_secs, static_cast<const void*>(this), synthetic_ticks());
      }

void
PadmReformulation::disarm_tick_clamp(Highs& m)
      {
	// stop only; the (inert) callback stays installed so repeated
	// arm/disarm cycles are cheap and never leave a dangling activation
	m.stopCallback(kCallbackSimplexInterrupt);
	m.setPresolveWorkLimit(kHighsInf);
      }

MIPSolverExitCode
PadmReformulation::solve_1st(Real time_limit, double tick_clamp)
      {
	// Budget already spent: report the deadline instead of asking HiGHS to
	// solve in ~0 seconds (a limit <= kMinSolveSecs aborts the simplex at
	// iteration 0 -> kNotset -> kError -> throw).  Load-bearing: the
	// terminator checks the wall deadline only at the TOP of the ADM loop.
	// A pre-check on the INPUT, never a reclassification of the output --
	// mapping a real kError to TIME_LIMIT would silently swallow genuine
	// faults.  (bug history: docs/determinism.md)
	if (time_limit <= kMinSolveSecs) return MIPSolverExitCode::TIME_LIMIT;
	// a real solve supersedes an externally seeded 1st-block solution
	seeded_1st_.clear();
	// Highs reads time_limit against the model's CUMULATIVE run clock
	// (determinism.md, #27), and this model persists across solves and
	// node-PADM runs: a bare per-solve limit refuses every solve once
	// the solves so far add up to it.  Offset it to mean this solve.
	::beers::util::hgs_param(model_1st_, util::SolverRealParam::TIME_LIMIT,
					  Real(model_1st_.getRunTime()) + Real(time_limit), false);
	// tick clamp: LP solves only -- a MIP 1st block solves its node LPs
	// on internal Highs instances whose ticks the outer counter never
	// sees, so the clamp could not fire there anyway
	const bool clamp_1st = (tick_clamp > 0.0 || stop_flag_) && !mip_1st_;
	if (clamp_1st) arm_tick_clamp(model_1st_, tick_clamp);
	// MIP 1st block (imposed certified integrality): no basis/tree to
	// re-solve warm from, so seed the previous iterate as a MIP start --
	// see impose_integrality.  An infeasible seed (e.g. cut off by a new
	// objective cut) is silently discarded by HiGHS, never accepted.
	begin_trace(model_1st_, time_limit);
	const double ticks0 = padm_work(model_1st_);
	const auto wall0 = std::chrono::steady_clock::now();
	try
	  {
	    // the route tally's block rows (diagnostics)
	    LpRouteBlockScope tally_scope;
	    ::beers::util::hgs_optimize(model_1st_,
						 mip_1st_ ? mip_start_1st_
							  : RealVector());
	  }
	catch (...)
	  {
	    if (clamp_1st) disarm_tick_clamp(model_1st_);
	    throw;
	  }
	tally_block_solve(model_1st_, wall0);
	if (clamp_1st) disarm_tick_clamp(model_1st_);
	if (clamp_1st && tick_clamp > 0.0 && !stop_requested()
	    && model_1st_.getModelStatus() == HighsModelStatus::kInterrupt)
	  ++clamp_hits_;
	// LP only: a MIP block's work is invisible here (see clamp_1st)
	if (!mip_1st_)
	  trace_solve(model_1st_, ticks0, "1st",
		       std::chrono::duration<double>(
			 std::chrono::steady_clock::now() - wall0).count(),
		       clamp_1st, tick_clamp);
	if (mip_1st_
	    && ::beers::util::hgs_status_or(model_1st_, MIPSolverExitCode::NUMERIC)
		 == MIPSolverExitCode::OPTIMAL)
	  mip_start_1st_ = model_1st_.getSolution().col_value;

	// NUMERIC, not a throw: an unmappable sub-solve status must not
	// unwind past padm_root_giveup and take a standing incumbent with
	// it.  NUMERIC both stops the ADM loop (DefaultTerminator) and
	// keeps the incumbent-restoring tail, which backlog 3.6 put there.
	// See backlog 3.11.
	return ::beers::util::hgs_status_or(
	  model_1st_, MIPSolverExitCode::NUMERIC);
      }

MIPSolverExitCode
PadmReformulation::solve_2nd(Real time_limit, double tick_clamp)
      {
	// see solve_1st: an exhausted budget is a deadline, not an error
	if (time_limit <= kMinSolveSecs) return MIPSolverExitCode::TIME_LIMIT;
	// a real solve supersedes an externally seeded 2nd-block solution
	seeded_2nd_.clear();
	// see solve_1st: the limit is offset by the cumulative run clock
	::beers::util::hgs_param(model_2nd_, util::SolverRealParam::TIME_LIMIT,
					  Real(model_2nd_.getRunTime()) + Real(time_limit), false);
	const bool clamp_2nd = tick_clamp > 0.0 || stop_flag_;
	if (clamp_2nd) arm_tick_clamp(model_2nd_, tick_clamp);
	begin_trace(model_2nd_, time_limit);
	const double ticks0 = padm_work(model_2nd_);
	const auto wall0 = std::chrono::steady_clock::now();
	try
	  {
	    LpRouteBlockScope tally_scope;
	    ::beers::util::hgs_optimize(model_2nd_);
	  }
	catch (...)
	  {
	    if (clamp_2nd) disarm_tick_clamp(model_2nd_);
	    throw;
	  }
	tally_block_solve(model_2nd_, wall0);
	if (clamp_2nd) disarm_tick_clamp(model_2nd_);
	if (tick_clamp > 0.0 && !stop_requested()
	    && model_2nd_.getModelStatus() == HighsModelStatus::kInterrupt)
	  ++clamp_hits_;
	trace_solve(model_2nd_, ticks0, "2nd",
		     std::chrono::duration<double>(
		       std::chrono::steady_clock::now() - wall0).count(),
		     clamp_2nd, tick_clamp);

	// NUMERIC, not a throw: an unmappable sub-solve status must not
	// unwind past padm_root_giveup and take a standing incumbent with
	// it.  NUMERIC both stops the ADM loop (DefaultTerminator) and
	// keeps the incumbent-restoring tail, which backlog 3.6 put there.
	// See backlog 3.11.
	return ::beers::util::hgs_status_or(
	  model_2nd_, MIPSolverExitCode::NUMERIC);
      }

void
PadmReformulation::seed_2nd_solution(const RealVector& duals)
      {
	require(Dimension(duals.size()) == ::beers::util::hgs_num_vars(model_2nd_));
	seeded_2nd_ = duals;
      }

PadmReformulation::Count
PadmReformulation::restrict_dual_columns(const RealVector& lb, const RealVector& ub)
      {
	require(models_built_);
	require(lb.size() == ub.size());
	const Index n_cols = ::beers::util::hgs_num_vars(model_2nd_);
	const Index n = std::min(Index(lb.size()), n_cols);
	Count n_tightened = Count(0);
	for (Index k = Index(0); k < n; ++k)
	  {
	    bool changed = false;
	    if (lb[k] > ::beers::util::hgs_lb(model_2nd_, k))
	      {
		::beers::util::hgs_lb(model_2nd_, k, lb[k]);
		changed = true;
	      }
	    if (ub[k] < ::beers::util::hgs_ub(model_2nd_, k))
	      {
		::beers::util::hgs_ub(model_2nd_, k, ub[k]);
		changed = true;
	      }
	    if (changed) ++n_tightened;
	  }
	return n_tightened;
      }

PadmReformulation::Count
PadmReformulation::restrict_primal_columns(const RealVector& lb, const RealVector& ub)
      {
	require(models_built_);
	require(lb.size() == ub.size());
	const Index n_cols = ::beers::util::hgs_num_vars(model_1st_);
	const Index n = std::min(Index(lb.size()), n_cols);
	Count n_tightened = Count(0);
	for (Index k = Index(0); k < n; ++k)
	  {
	    const Real cl = ::beers::util::hgs_lb(model_1st_, k);
	    const Real cu = ::beers::util::hgs_ub(model_1st_, k);
	    const Real nl = std::max(cl, lb[k]);
	    const Real nu = std::min(cu, ub[k]);
	    if (nl > nu) continue;   // never cross a box (numerical dust)
	    if (nl > cl || nu < cu)
	      {
		::beers::util::hgs_check(model_1st_.changeColBounds(HighsInt(k), nl, nu),
			  "restrict_primal_columns");
		++n_tightened;
	      }
	  }
	return n_tightened;
      }

void
PadmReformulation::seed_1st_solution(const RealVector& primals)
      {
	require(Dimension(primals.size()) == ::beers::util::hgs_num_vars(model_1st_));
	seeded_1st_ = primals;
      }

void
PadmReformulation::configure_models(IntValue threads, bool output)
      {
	::beers::util::hgs_param(model_1st_, util::SolverIntParam::NUM_THREADS, threads, false);
	::beers::util::hgs_param(model_1st_, util::SolverIntParam::OUTPUT_FLAG,
			  IntValue(output ? 1 : 0), false);
	::beers::util::hgs_param(model_2nd_, util::SolverIntParam::NUM_THREADS, threads, false);
	::beers::util::hgs_param(model_2nd_, util::SolverIntParam::OUTPUT_FLAG,
			  IntValue(output ? 1 : 0), false);
      }

void
PadmReformulation::set_solver_controls(
  const std::vector<std::pair<std::string, bool>>& controls)
      {
	for (const auto& control : controls)
	  for (Highs* m : {&model_1st_, &model_2nd_})
	    if (m->setOptionValue(control.first, control.second)
		!= HighsStatus::kOk)
	      throw ::beers::util::DefaultException(
		"PadmReformulation::set_solver_controls",
		"no on/off solver option '" + control.first + "'");
      }

void
PadmReformulation::update_1st(Real penalty_param)
      {
	// 1. update the linear coeffs, starting from the invariant part
	// cu^T x + du^T y (cached on first call)
	if (base_coeffs_1st_.empty())
	  {
	    base_coeffs_1st_.assign(::beers::util::hgs_num_vars(model_1st_), 0);

	    /// c_u ^T x
	    for (Count pos=0; pos<data_.cu.num_nonzeros(); ++pos)
	      {
		Index var_idx = data_.cu.index(pos);
		Real val = data_.cu.value(pos);
		base_coeffs_1st_[var_idx] += val;
	      }

	    /// du^T y
	    for (Count pos=0; pos<data_.du.num_nonzeros(); ++pos)
	      {
		Index idx = data_.du.index(pos);
		Real val = data_.du.value(pos);
		base_coeffs_1st_[idx] += val;
	      }
	  }
	// member scratch: copies the cached base INTO the existing buffer
	// instead of allocating a fresh dense vector per ADM iteration
	coeffs_scratch_1st_ = base_coeffs_1st_;
	RealVector& coeffs = coeffs_scratch_1st_;

	/// - (mu*C^T lambda)^T x
	/// fetch the 2nd solution once instead of one X() call per nonzero
	const RealVector& lambda = solution_2nd();
	for(Count pos=0; pos<data_.C.num_nonzeros(); ++pos)
	  {
	    Index col_idx = data_.C.col(pos); // this equals the variable index
	    Index row_idx = data_.C.row(pos);
	    Real C_val = data_.C.value(pos);
	    Index lambda_idx = row_idx - data_.ul_num_primal_constraints; // row idx due to C^T
	    coeffs[col_idx] -= penalty_param * C_val * lambda[lambda_idx];
	  }

	/// -mu*dl^T y
	for (Count pos=0; pos<data_.dl.num_nonzeros(); ++pos)
	  {
	    Index idx = data_.dl.index(pos);
	    Real val = data_.dl.value(pos);
	    coeffs[idx] -= penalty_param*val;
	  }

	// set linear objective coefficents
	::beers::util::hgs_obj_coeffs(model_1st_, coeffs);

	// 2. update the quadratic coeffs
	///   this depends whether or not the lower level is quadratic!
	///   if the lower level is linear, then all quadratric terms remain unchanged
	if (data_.Gl.num_nonzeros() > 0)
	  {
	    // the full quadratic objective is 0.5 x Hu x + 0.5 y Gu y - 0.5 mu y Gl y
	    //
	    // The 0.5 Hu + 0.5 Gu part is model-constant (data_ never
	    // changes), so its triangular map is built ONCE; only the
	    // penalty-scaled Gl merge varies per iteration.  This replaces
	    // the remove_qobj + 3x hgs_add_qobj_coeffs sequence, each of
	    // which re-READ the model hessian into a fresh std::map every
	    // ADM iteration.  hgs_pass_hessian_from_map replaces the model
	    // hessian wholesale, so the end state is identical.
	    if (!hess_1st_base_built_)
	      {
		auto add = [this](const SparseMatrix& mat, Real scale)
		{
		  for (Count pos = 0; pos < mat.num_nonzeros(); ++pos)
		    {
		      HighsInt r = (HighsInt)mat.row(pos);
		      HighsInt c = (HighsInt)mat.col(pos);
		      if (r > c) std::swap(r, c);
		      hess_1st_base_[{r, c}] +=
			((r == c) ? 2.0 : 1.0) * scale * mat.value(pos);
		    }
		};
		add(data_.Hu, Real(0.5));
		add(data_.Gu, Real(0.5));
		hess_1st_base_built_ = true;
	      }
	    auto hess = hess_1st_base_;
	    for (Count pos = 0; pos < data_.Gl.num_nonzeros(); ++pos)
	      {
		HighsInt r = (HighsInt)data_.Gl.row(pos);
		HighsInt c = (HighsInt)data_.Gl.col(pos);
		if (r > c) std::swap(r, c);
		hess[{r, c}] += ((r == c) ? 2.0 : 1.0)
		  * (-0.5 * penalty_param) * data_.Gl.value(pos);
	      }
	    ::beers::util::hgs_pass_hessian_from_map(model_1st_, hess);
	  }

	::beers::util::hgs_update(model_1st_);
      }

void
PadmReformulation::update_2nd()
      {
	// 1. update the linear coeffs, starting from the invariant part
	// b^T lambda - y.lb^T lambda_lower + y.ub^T lambda_upper (cached on
	// first call; the model bounds never change during the iteration)
	if (base_coeffs_2nd_.empty())
	  {
	    base_coeffs_2nd_.assign(::beers::util::hgs_num_vars(model_2nd_), 0);

	    /// b^T * \lambda
	    for (Count pos = 0; pos < data_.b.num_nonzeros(); ++pos)
	      {
		const Real b_entry =  data_.b.value(pos); // b
		const Index lambda_idx = data_.b.index(pos) - data_.ul_num_primal_constraints;
		base_coeffs_2nd_[lambda_idx] += b_entry;
	      }

	    /// - y.lb^T * lambda_lower + y.ub^T * lambda_upper
	    for (Index pos = 0; pos < data_.ll_num_var_with_lb; ++pos)
	      {
		const Index primal_var_idx = data_.ll_var_with_lb_idxs[pos];
		const Real coeff = ::beers::util::hgs_lb(model_1st_, primal_var_idx);
		const Index dual_var_idx = data_.lb_dual_pos(pos);
		base_coeffs_2nd_[dual_var_idx] -= coeff;
	      }
	    for (Index pos = 0; pos < data_.ll_num_var_with_ub; ++pos)
	      {
		const Index primal_var_idx = data_.ll_var_with_ub_idxs[pos];
		const Real coeff = ::beers::util::hgs_ub(model_1st_, primal_var_idx);
		const Index dual_var_idx = data_.ub_dual_pos(pos);
		base_coeffs_2nd_[dual_var_idx] += coeff;
	      }
	  }
	// member scratch, same rationale as coeffs_scratch_1st_ in update_1st
	RealVector& coeffs = coeffs_scratch_2nd_;
	/// fetch the 1st solution once instead of one X() call per nonzero
	const RealVector& x = solution_1st();
	coeffs = base_coeffs_2nd_;

	/// - x^T * C^T * lambda == - (Cx)^T * lambda
	for (Count pos = 0; pos < data_.C.num_nonzeros(); ++pos)
	  {
	    const Index col_idx = data_.C.col(pos);
	    const Index row_idx = data_.C.row(pos);
	    const Real c_ij = data_.C.value(pos);
	    const Index lambda_idx = row_idx - data_.ul_num_primal_constraints;
	    coeffs[lambda_idx] -= c_ij * x[col_idx];
	  }

	/// set linear objective of the 2nd padm problem
	::beers::util::hgs_obj_coeffs(model_2nd_, coeffs);

	// 2. update/set the quadratic objective.  NOTE: must happen after the
	// initial feasible point for the 2nd PADM exists, else the model with
	// quadratic terms set may be unbounded.
	if (data_.Gl.num_nonzeros() > 0)
	  {
	    // -0.5 mu Gl mu at the shifted dual indices.  The map is
	    // MODEL-CONSTANT (no penalty factor here), so it is built once
	    // and re-passed wholesale each iteration -- the old
	    // remove_qobj + hgs_add_qobj_coeffs pair re-read the model
	    // hessian into a fresh std::map every call for the same result.
	    if (!hess_2nd_built_)
	      {
		// index shift to arrive at the dual variables mu for the
		// primal variables
		const Index idx_shift = data_.num_ll_duals();
		const Index n2 = ::beers::util::hgs_num_vars(model_2nd_);
		for (Count pos = 0; pos < data_.Gl.num_nonzeros(); ++pos)
		  {
		    const Index col =
		      map_Gl_index_to_Gl_unique_pos_[data_.Gl.col(pos)] + idx_shift;
		    ensure(col >= 0);
		    ensure(col < n2);
		    const Index row =
		      map_Gl_index_to_Gl_unique_pos_[data_.Gl.row(pos)] + idx_shift;
		    ensure(row >= 0);
		    ensure(row < n2);
		    HighsInt r = (HighsInt)row, c = (HighsInt)col;
		    if (r > c) std::swap(r, c);
		    hess_2nd_[{r, c}] +=
		      ((r == c) ? 2.0 : 1.0) * (-0.5) * data_.Gl.value(pos);
		  }
		hess_2nd_built_ = true;
	      }
	    ::beers::util::hgs_pass_hessian_from_map(model_2nd_, hess_2nd_);
	  }
	::beers::util::hgs_update(model_2nd_);
      }

void
PadmReformulation::save_warm_state()
      {
	warm_state_.set = true;
	warm_state_.basis_1st = model_1st_.getBasis();
	warm_state_.basis_2nd = model_2nd_.getBasis();
	warm_state_.mip_start_1st = mip_start_1st_;
      }

bool
PadmReformulation::restore_warm_state()
      {
	if (!warm_state_.set) return false;
	// a block that had no basis at the record keeps its own: recorded
	// after a full ADM iteration, both blocks have one
	const auto install = [](Highs& m, HighsBasis b) {
	  const HighsInt nrow = m.getNumRow();
	  if (!b.valid || HighsInt(b.col_status.size()) != m.getNumCol()
	      || HighsInt(b.row_status.size()) > nrow)
	    return false;
	  b.row_status.resize(nrow, HighsBasisStatus::kBasic);
	  return m.setBasis(b) == HighsStatus::kOk;
	};
	bool ok = install(model_1st_, warm_state_.basis_1st);
	ok = install(model_2nd_, warm_state_.basis_2nd) && ok;
	if (mip_1st_) mip_start_1st_ = warm_state_.mip_start_1st;
	return ok;
      }

void
PadmReformulation::use_primal_simplex()
      {
	::beers::util::hgs_param(model_1st_, util::SolverIntParam::LP_METHOD, IntValue(1), false);
	::beers::util::hgs_param(model_2nd_, util::SolverIntParam::LP_METHOD, IntValue(1), false);
      }

bool
PadmReformulation::ul_objective_is_linear() const
      {
	return (data_.Hu.num_nonzeros() == 0) && (data_.Gu.num_nonzeros() == 0);
      }

void
PadmReformulation::add_or_update_objective_cut(Real rhs)
      {
	if (!has_objective_cut_)
	  {
	    // accumulate cu^T x + du^T y into dense coefficients
	    RealVector dense_coeffs(::beers::util::hgs_num_vars(model_1st_), 0);
	    for (Count pos = 0; pos < data_.cu.num_nonzeros(); ++pos)
	      {
		dense_coeffs[data_.cu.index(pos)] += data_.cu.value(pos);
	      }
	    for (Count pos = 0; pos < data_.du.num_nonzeros(); ++pos)
	      {
		dense_coeffs[data_.du.index(pos)] += data_.du.value(pos);
	      }
	    // compress to sparse representation
	    IndexVector cut_idxs;
	    RealVector cut_coeffs;
	    for (Index var_idx = 0; var_idx < Index(dense_coeffs.size()); ++var_idx)
	      {
		if (dense_coeffs[var_idx] != Real(0))
		  {
		    cut_idxs.push_back(var_idx);
		    cut_coeffs.push_back(dense_coeffs[var_idx]);
		  }
	      }
	    objective_cut_row_ = ::beers::util::hgs_num_constrs(model_1st_);
	    ::beers::util::hgs_add_constr(model_1st_, cut_coeffs.size(), cut_idxs, cut_coeffs,
				  ::beers::util::hgs_less_equal(), rhs, "ul_objective_cut");
	    has_objective_cut_ = true;
	  }
	else
	  {
	    ::beers::util::hgs_rhs(model_1st_, objective_cut_row_, rhs);
	  }
	::beers::util::hgs_update(model_1st_);
      }

PadmReformulation::Real
PadmReformulation::eval_strong_duality_error()
      {
	strong_duality_error_ = 0;
	// -0.5 mu * Gl * mu + (b-Cx)^T \lambda + bounds_stuff
	strong_duality_error_ += ::beers::util::hgs_obj_val(model_2nd_);

	/// fetch the 1st solution once instead of one X() call per nonzero
	const RealVector& xy = solution_1st();
	// -dl^T y
      	for(Count pos=0; pos < data_.dl.num_nonzeros(); ++pos)
      	{
      	  strong_duality_error_ -= data_.dl.value(pos) * xy[data_.dl.index(pos)];
      	}

	// additional stuff if lower level is quadratic
	// if lower level is linear the respective matrices are empty...
	// -0.5 y^T Gl y
	for (Count pos = 0; pos < data_.Gl.num_nonzeros(); ++pos)
	  {
	    const Real y_l = xy[data_.Gl.row(pos)];
	    const Real y_r = xy[data_.Gl.col(pos)];
	    strong_duality_error_ -= y_l * 0.5 * data_.Gl.value(pos) * y_r;
	  }
	return strong_duality_error_;
      }

void
PadmReformulation::eval_lower_level_objective_value()
      {
	ll_objective_value_ = 0;
	/// fetch the 1st solution once instead of one X() call per nonzero
	const RealVector& xy = solution_1st();
	// dl^T y
      	for(Count pos=0; pos < data_.dl.num_nonzeros(); ++pos)
      	{
      	  ll_objective_value_ += data_.dl.value(pos) * xy[data_.dl.index(pos)];
      	}
	// 0.5 y^T Gl y
	for (Count pos = 0; pos < data_.Gl.num_nonzeros(); ++pos)
	  {
	    const Real y_l = xy[data_.Gl.row(pos)];
	    const Real y_r = xy[data_.Gl.col(pos)];
	    ll_objective_value_ += y_l * data_.Gl.value(pos) * y_r;
	  }
      }

void
PadmReformulation::eval_upper_level_objective_value()
      {
	// Null upper level value
	ul_objective_value_ = 0;
	/// fetch the 1st solution once instead of one X() call per nonzero
	const RealVector& xy = solution_1st();
	// cu^T x
	for (Count pos=0; pos<data_.cu.num_nonzeros(); ++pos)
	  {
	    ul_objective_value_ += data_.cu.value(pos) * xy[data_.cu.index(pos)];
	  }
	// du^T y
	for (Count pos=0; pos<data_.du.num_nonzeros(); ++pos)
	  {
	    ul_objective_value_ += data_.du.value(pos) * xy[data_.du.index(pos)];
	  }
	// 0.5 * x Hu x
	for (Count pos=0; pos<data_.Hu.num_nonzeros(); ++pos)
	  {
	    const Real x_l = xy[data_.Hu.row(pos)];
	    const Real x_r = xy[data_.Hu.col(pos)];
	    ul_objective_value_ += 0.5 * x_l * data_.Hu.value(pos) * x_r;
	  }
	// 0.5 * y Gu y
	for (Count pos=0; pos<data_.Gu.num_nonzeros(); ++pos)
	  {
	    const Real y_l = xy[data_.Gu.row(pos)];
	    const Real y_r = xy[data_.Gu.col(pos)];
	    ul_objective_value_ += 0.5 * y_l * data_.Gu.value(pos) * y_r;
	  }
      }

void
PadmReformulation::eval_upper_level_p_objective_value(Real penalty_param)
      {
	ul_p_objective_value_ = ul_objective_value_
	  + penalty_param * strong_duality_error_;
      }

const PadmReformulation::RealVector&
PadmReformulation::solution_1st()
      {
	if (!seeded_1st_.empty())
	  {
	    return seeded_1st_;
	  }
	// The old per-entry hgs_x copy THREW on an unseeded pre-solve access;
	// a ref to a short col_value would instead hand callers silent OOB.
	// Keep the loud failure mode.
	require((Index)model_1st_.getSolution().col_value.size() >=
		::beers::util::hgs_num_vars(model_1st_));
	return model_1st_.getSolution().col_value;
      }

const PadmReformulation::RealVector&
PadmReformulation::solution_2nd()
      {
	if (!seeded_2nd_.empty())
	  {
	    return seeded_2nd_;
	  }
	require((Index)model_2nd_.getSolution().col_value.size() >=
		::beers::util::hgs_num_vars(model_2nd_));
	return model_2nd_.getSolution().col_value;
      }

void
PadmReformulation::impose_integrality(const std::vector<Index>& cols)
      {
	// batched: the per-column setter is O(num_col) inside HiGHS, and this
	// runs right after the (batched) relax_integer_vars above -- leaving
	// it per-column would put the O(num_col^2) build back on the default
	// PADM path, once per portfolio member.
	::beers::util::hgs_vtype_set(
	    model_1st_, cols, ::beers::util::hgs_integer());
	mip_1st_ = mip_1st_ || !cols.empty();
      }

double
PadmReformulation::synthetic_ticks() const
      {
        return padm_work(model_1st_) + padm_work(model_2nd_);
      }

void
PadmReformulation::build_1st()
      {
	// build the first PADM models.  INVARIANT: ModelBuilder::hpr adds the
	// primal columns in data_.primal_vars order, exactly as it does for the
	// KKT model, so model_1st_ column k IS KKT column k for every
	// k < num_primal_vars (restrict_primal_columns relies on it).
	ModelBuilder::hpr(model_1st_, data_);
	/// relax integer/binary to continuous if requested
	relax_integer_vars();
	/// require that model matches needed properties for the theory to work
	require(ModelSanityChecker::sizes_are_sane(model_1st_,
						     data_));
	require(ModelSanityChecker::constraints_all_linear(model_1st_));
	require(ModelSanityChecker::inequalities_have_correct_sense(model_1st_,
								      data_.ul_num_primal_constraints,
								      data_.ll_num_primal_constraints));
	require(ModelSanityChecker::ll_vars_all_continuous(model_1st_,
							     data_.ul_num_primal_vars,
							     data_.ll_num_primal_vars));
      }

void
PadmReformulation::relax_integer_vars()
      {
	if (relaxation_mode_ == RelaxationMode::NONE)
	  return;
	const Index ul = data_.ul_num_primal_vars;
	const Index ll = data_.ll_num_primal_vars;
	Index start = (relaxation_mode_ == RelaxationMode::LP_LP) ? Index(0) : ul;
	const Index end = ul + ll;
	// batched: the per-column setter is O(num_col) inside HiGHS
	::beers::util::hgs_vtype_range(
	    model_1st_, start, end - 1, ::beers::util::hgs_continuous());
      }

void
PadmReformulation::build_2nd()
      {
	ModelBuilder::dual_lower_level_native(model_2nd_, data_, Index(0));
	/// delete objective of the 2nd padm problem
	RealVector coeffs(::beers::util::hgs_num_vars(model_2nd_), 0);
	::beers::util::hgs_obj_coeffs(model_2nd_, coeffs);
	if (data_.Gl.num_nonzeros() > 0)
	  {
	    ::beers::util::hgs_remove_qobj(model_2nd_);
	  }
	// The linearity check must run AFTER this model exists (build_1st runs
	// first and would only see an empty model).  NB currently vacuous:
	// hgs_is_qcp is hardcoded false because HiGHS has no quadratic
	// constraints at all -- kept as the correct place for the check should
	// that ever change.
	ensure(ModelSanityChecker::constraints_all_linear(model_2nd_));
      }

  } // namespace padm_heuristic
} // namespace beers
