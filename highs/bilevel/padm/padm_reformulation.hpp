// -----------------------------------------------------------------------------
/// @file
/// @brief  PADM penalty-split reformulation: builds the two alternating models
///         from the shared bilevel instance for the PADM heuristic solver.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_PADM_REFORMULATION_CCT
#define PADM_HEURISTIC_PADM_REFORMULATION_CCT 1


// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <map>
#include <string>
#include <set>
#include <vector>
#include <iostream>
#include <functional> // for bind, which replaces bind1st
#include <algorithm>
#include <utility>

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/data/pbc.hpp>
#include <bilevel/data/model_builder.hpp>
#include <bilevel/data/model_sanity_checker.hpp>
#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/hgs_options.hpp>
#include <bilevel/data/solver_parameters.hpp>

#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/sparse_matrix.hpp>
#include <bilevel/data/sparse_vector.hpp>
#include <bilevel/data/variable_vector.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace padm_heuristic
  {
    /**
     *  @brief  Relaxation mode for integer/binary variables.
     *          - NONE: no relaxation (default).
     *          - MIP_LP: relax lower-level integer/binary to continuous (mip-lp).
     *          - LP_LP: relax both levels' integer/binary to continuous (lp-lp).
     */
    enum class RelaxationMode { NONE, MIP_LP, LP_LP };

    class PadmReformulation
    {

    public:

      /** @name  Type definitions. */
      //@{
      using Real      = double;
      using IntValue  = int;
      using Dimension = int;
      using Count     = int;
      using Index     = int;

      /// Smallest time limit worth handing a sub-solve.  At or below this the
      /// solve is skipped and reported as TIME_LIMIT: HiGHS aborts a ~0-second
      /// solve at iteration 0 with model status kNotset, which becomes
      /// HighsStatus::kError and throws out of hgs_check.  See solve_1st.
      static constexpr Real kMinSolveSecs = 1e-4;

      using SolverOptions = highs::bilevel::util::HGSOptions;

      using RealVector   = std::vector<Real>;
      using IndexVector  = std::vector<Index>;

      using SparseMatrix   = highs::bilevel::util::SparseMatrix<Real, Dimension, Count>;

      using InstanceData        = highs::bilevel::util::InstanceData<Real, Dimension, Count>;
      using ModelBuilder        = highs::bilevel::util::ModelBuilder;
      using ModelSanityChecker = highs::bilevel::util::ModelSanityChecker;
      //@}

      /**
       *  @brief  Constructor.  Takes the shared, already-parsed instance data
       *          (parsed once by the host KktReformulation) rather than a file
       *          pair, so the bilevel problem is never parsed twice.
       *
       *  @param  instance_data: the shared parsed bilevel instance
       *  @param  relaxation_mode: relax integer/binary to continuous (NONE, MIP_LP, LP_LP)
       */
      PadmReformulation(const InstanceData& instance_data,
		      RelaxationMode relaxation_mode = RelaxationMode::NONE)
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
	::highs::bilevel::util::hgs_init(model_1st_);
	::highs::bilevel::util::hgs_init(model_2nd_);
	data_ = instance_data;
      }

      /**
       *  @brief  Build the two PADM models.
       */
      void
      build_models()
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

	// experiment: barrier for the cold initial solves (PADM_IPM_INIT=1);
	// use_primal_simplex() switches back to simplex for the warm re-solves.
	//
	// IPM-init knob semantics (single-sourced here and in use_ipm_init):
	// PADM_IPM_INIT is the PERMANENT build-time switch (both models start
	// on barrier); options.ipm_init()/HBS_PADM_IPM instead routes through
	// use_ipm_init(), whose first-solve-only ipm_pending flags WIN from
	// the first solve onward (solve_1st/solve_2nd force LP_METHOD back to
	// primal simplex after that first barrier solve).  Both env gates are
	// parsed by hbs_env_on, so "=0"/"off" DISABLES them (a bare presence
	// test used to treat "=0" as enabled).
	if (::highs::bilevel::util::hbs_env_on("PADM_IPM_INIT", false))
	  {
	    ::highs::bilevel::util::hgs_param(model_1st_, util::SolverIntParam::LP_METHOD, IntValue(3), false);
	    ::highs::bilevel::util::hgs_param(model_2nd_, util::SolverIntParam::LP_METHOD, IntValue(3), false);
	  }

	// diagnostics: enable solver logging via environment variable
	if (::highs::bilevel::util::hbs_env_on("PADM_SOLVER_LOG", false))
	  {
	    ::highs::bilevel::util::hgs_param(model_1st_, util::SolverIntParam::OUTPUT_FLAG, IntValue(1), false);
	    ::highs::bilevel::util::hgs_param(model_2nd_, util::SolverIntParam::OUTPUT_FLAG, IntValue(1), false);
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
		      << " | model1 " << ::highs::bilevel::util::hgs_num_vars(model_1st_) << "x" << ::highs::bilevel::util::hgs_num_constrs(model_1st_)
		      << ", model2 " << ::highs::bilevel::util::hgs_num_vars(model_2nd_) << "x" << ::highs::bilevel::util::hgs_num_constrs(model_2nd_)
		      << std::endl;
	  }
      }

      /**
       *  @brief  Deterministic sub-solve clamp: interrupt the given (LP)
       *          model once THIS solve has spent more than @p tick_clamp
       *          synthetic ticks.
       *
       *  The progress probe used to clamp early sub-solves by WALL seconds
       *  (probe ticks converted at the reference rate), which made the
       *  truncate-or-finish verdict on a cold sub-solve a race against
       *  machine speed: on a machine slower than the reference rate the
       *  clamp under-allocates and the whole PADM run lives or dies on
       *  scheduler noise (measured: xuLarge1000-1 flips 119 <-> 557 B&B
       *  nodes under load / MALLOC_PERTURB_ / binary relink).  Ticks are
       *  accumulated per simplex iteration and the interrupt is evaluated
       *  in HEkk::bailout() once per iteration, so this stop is exactly
       *  reproducible.  The resulting kInterrupt maps to TIME_LIMIT in
       *  hgs_status.
       */
      void
      arm_tick_clamp(Highs& m, double tick_clamp)
      {
	const double stop_tick = m.cumulativeSyntheticTick() + tick_clamp;
	Highs* mp = &m;
	m.setCallback(
	  [mp, stop_tick](int, const std::string&,
			  const HighsCallbackOutput*,
			  HighsCallbackInput* data_in, void*)
	  {
	    if (mp->cumulativeSyntheticTick() > stop_tick)
	      data_in->user_interrupt = true;
	  },
	  nullptr);
	m.startCallback(kCallbackSimplexInterrupt);
      }

      void
      disarm_tick_clamp(Highs& m)
      {
	// stop only; the (inert) callback stays installed so repeated
	// arm/disarm cycles are cheap and never leave a dangling activation
	m.stopCallback(kCallbackSimplexInterrupt);
      }

      /**
       *  @brief  Solve the 1st model.
       *
       *  @param  time_limit  wall-clock cap handed to the sub-solver
       *  @param  tick_clamp  if > 0, deterministic synthetic-tick cap for
       *                      THIS solve (LP only; see arm_tick_clamp)
       */
      MIPSolverExitCode
      solve_1st(Real time_limit, double tick_clamp = 0.0)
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
	if (ipm_pending_1st_)
	  {
	    // cold first solve by barrier (crossover yields the basis the
	    // primal-simplex re-solves warm-start from)
	    ::highs::bilevel::util::hgs_param(model_1st_, util::SolverIntParam::LP_METHOD, IntValue(3), false);
	  }
	::highs::bilevel::util::hgs_param(model_1st_, util::SolverRealParam::TIME_LIMIT, Real(time_limit), false);
	// tick clamp: LP solves only -- a MIP 1st block solves its node LPs
	// on internal Highs instances whose ticks the outer counter never
	// sees, so the clamp could not fire there anyway
	const bool clamp_1st = tick_clamp > 0.0 && !mip_1st_;
	if (clamp_1st) arm_tick_clamp(model_1st_, tick_clamp);
	// MIP 1st block (imposed certified integrality): no basis/tree to
	// re-solve warm from, so seed the previous iterate as a MIP start --
	// see impose_integrality.  An infeasible seed (e.g. cut off by a new
	// objective cut) is silently discarded by HiGHS, never accepted.
	try
	  {
	    ::highs::bilevel::util::hgs_optimize(model_1st_,
						 mip_1st_ ? mip_start_1st_
							  : RealVector());
	  }
	catch (...)
	  {
	    if (clamp_1st) disarm_tick_clamp(model_1st_);
	    throw;
	  }
	if (clamp_1st) disarm_tick_clamp(model_1st_);
	if (mip_1st_
	    && ::highs::bilevel::util::hgs_status_or(model_1st_, MIPSolverExitCode::NUMERIC)
		 == MIPSolverExitCode::OPTIMAL)
	  mip_start_1st_ = model_1st_.getSolution().col_value;
	if (ipm_pending_1st_)
	  {
	    ::highs::bilevel::util::hgs_param(model_1st_, util::SolverIntParam::LP_METHOD, IntValue(1), false);
	    ipm_pending_1st_ = false;
	  }

	// NUMERIC, not a throw: an unmappable sub-solve status must not
	// unwind past padm_root_giveup and take a standing incumbent with
	// it.  NUMERIC both stops the ADM loop (DefaultTerminator) and
	// keeps the incumbent-restoring tail, which backlog 3.6 put there.
	// See backlog 3.11.
	return ::highs::bilevel::util::hgs_status_or(
	  model_1st_, MIPSolverExitCode::NUMERIC);
      }

      /**
       *  @brief  Solve the 2nd model.
       *
       *  @param  time_limit  wall-clock cap handed to the sub-solver
       *  @param  tick_clamp  if > 0, deterministic synthetic-tick cap for
       *                      THIS solve (see arm_tick_clamp)
       */
      MIPSolverExitCode
      solve_2nd(Real time_limit, double tick_clamp = 0.0)
      {
	// see solve_1st: an exhausted budget is a deadline, not an error
	if (time_limit <= kMinSolveSecs) return MIPSolverExitCode::TIME_LIMIT;
	// a real solve supersedes an externally seeded 2nd-block solution
	seeded_2nd_.clear();
	if (ipm_pending_2nd_)
	  {
	    ::highs::bilevel::util::hgs_param(model_2nd_, util::SolverIntParam::LP_METHOD, IntValue(3), false);
	  }
	::highs::bilevel::util::hgs_param(model_2nd_, util::SolverRealParam::TIME_LIMIT, Real(time_limit), false);
	const bool clamp_2nd = tick_clamp > 0.0;
	if (clamp_2nd) arm_tick_clamp(model_2nd_, tick_clamp);
	try
	  {
	    ::highs::bilevel::util::hgs_optimize(model_2nd_);
	  }
	catch (...)
	  {
	    if (clamp_2nd) disarm_tick_clamp(model_2nd_);
	    throw;
	  }
	if (clamp_2nd) disarm_tick_clamp(model_2nd_);
	if (ipm_pending_2nd_)
	  {
	    ::highs::bilevel::util::hgs_param(model_2nd_, util::SolverIntParam::LP_METHOD, IntValue(1), false);
	    ipm_pending_2nd_ = false;
	  }

	// NUMERIC, not a throw: an unmappable sub-solve status must not
	// unwind past padm_root_giveup and take a standing incumbent with
	// it.  NUMERIC both stops the ADM loop (DefaultTerminator) and
	// keeps the incumbent-restoring tail, which backlog 3.6 put there.
	// See backlog 3.11.
	return ::highs::bilevel::util::hgs_status_or(
	  model_2nd_, MIPSolverExitCode::NUMERIC);
      }

      /**
       *  @brief  Solve each model's FIRST solve by barrier, later ones by
       *          the method set elsewhere (primal simplex for the ADM loop).
       *          Must be called before the first solve_1st()/solve_2nd().
       */
      void
      use_ipm_init()
      {
	ipm_pending_1st_ = true;
	ipm_pending_2nd_ = true;
      }

      /**
       *  @brief  Seed the 2nd-block (dual) solution for a warm start.
       *
       *  solution_2nd() returns these values until the first real
       *  solve_2nd() overwrites them, so the ADM loop can start with
       *  update_1st() from an externally provided dual point (e.g. the
       *  root LP relaxation of a KKT reformulation). Must be called after
       *  build_models().
       */
      void
      seed_2nd_solution(const RealVector& duals)
      {
	require(Dimension(duals.size()) == ::highs::bilevel::util::hgs_num_vars(model_2nd_));
	seeded_2nd_ = duals;
      }

      /**
       *  @brief  Adopt the host KKT model's DUAL COLUMN BOUNDS.
       *
       *  `lb`/`ub` are the host's bounds for its dual block, in this model's
       *  own column order: build_2nd() calls dual_lower_level_native at
       *  offset 0 and the KKT model's dual block is built by the SAME
       *  builder from the SAME InstanceData, so entry k describes this
       *  model's column k over [0, lb.size()).  Extra 2nd-model columns
       *  beyond that (the Gl mus) are left alone.
       *
       *  WHY.  The host commits a whole family of dual-column facts that
       *  this model, built free-ranged, knows nothing about:
       *    * LL presolve's dual-side ZERO PINS -- dead rows, released
       *      bounds, duality-fixed opposite sides, elastic lambda 0-pins,
       *      C1.d dominated ubs (LLPresolve::apply_dual_side/apply_dominated);
       *    * FINITE upper bounds -- the C3 stationarity FBBT commit
       *      (lambda_fbbt_commit), the closed-form singleton bounds
       *      (derive_and_apply_lambda_bounds), the SD-exact/capacity-bound
       *      M_v column bounds, the optional Slater bounds.
       *  Each of them says the host keeps ONE dual representative and drops
       *  the others.  Left free, the alternation converges to whichever
       *  representative its own LP lands on, and a candidate carrying a
       *  discarded one is thrown out wholesale at the user-solution gate on
       *  a dual bound violation -- or has to be rebuilt by an auxiliary
       *  repair LP, which is not always even available.  Adopting the host's
       *  bounds makes the unreachable multipliers structurally unreachable
       *  HERE, so PADM reproduces the host's representative directly.
       *
       *  TIGHTEN-ONLY, deliberately.  Both blocks start from identical
       *  builder bounds and the host only ever tightens, so intersecting is
       *  the same thing as copying -- but stated as an intersection it can
       *  never LOOSEN a bound, in particular it can never clamp a free
       *  ('='-row) lambda whose lb the host leaves at -inf.
       *
       *  SOUNDNESS SCOPE -- read before reusing this anywhere else.  Not all
       *  of the adopted bounds are globally valid: the capacity/SD-exact M_v
       *  is derived from an incumbent, so it RETAINS AN OPTIMUM rather than
       *  every KKT point.  That is fine here and only here, because PADM's
       *  output is never trusted: it is a CANDIDATE that addIncumbent
       *  re-certifies against the real model.  Do not reuse this copy for
       *  anything that needs the duals to be valid at every KKT point.
       *
       *  Must be called after build_models(); returns the number of columns
       *  actually tightened.
       */
      Count
      restrict_dual_columns(const RealVector& lb, const RealVector& ub)
      {
	require(models_built_);
	require(lb.size() == ub.size());
	const Index n_cols = ::highs::bilevel::util::hgs_num_vars(model_2nd_);
	const Index n = std::min(Index(lb.size()), n_cols);
	Count n_tightened = Count(0);
	for (Index k = Index(0); k < n; ++k)
	  {
	    bool changed = false;
	    if (lb[k] > ::highs::bilevel::util::hgs_lb(model_2nd_, k))
	      {
		::highs::bilevel::util::hgs_lb(model_2nd_, k, lb[k]);
		changed = true;
	      }
	    if (ub[k] < ::highs::bilevel::util::hgs_ub(model_2nd_, k))
	      {
		::highs::bilevel::util::hgs_ub(model_2nd_, k, ub[k]);
		changed = true;
	      }
	    if (changed) ++n_tightened;
	  }
	return n_tightened;
      }

      /**
       *  @brief  Seed the 1st-block (primal) solution for a warm start.
       *
       *  Mirror of seed_2nd_solution(): solution_1st() returns these values
       *  until the first real solve_1st(), so update_2nd() can start the
       *  alternation from an externally provided primal point.
       */
      void
      seed_1st_solution(const RealVector& primals)
      {
	require(Dimension(primals.size()) == ::highs::bilevel::util::hgs_num_vars(model_1st_));
	seeded_1st_ = primals;
      }

      /**
       *  @brief  Configure both PADM models' solver (threads, output).
       *
       *  When PADM runs embedded in another HiGHS-based solver, its LP
       *  solves must use the same thread count as the host: HiGHS has one
       *  global thread scheduler and a mismatching solve breaks later ones.
       *  Options are set on the solver instances, so this may be called
       *  before build_models().
       */
      void
      configure_models(IntValue threads, bool output)
      {
	::highs::bilevel::util::hgs_param(model_1st_, util::SolverIntParam::NUM_THREADS, threads, false);
	::highs::bilevel::util::hgs_param(model_1st_, util::SolverIntParam::OUTPUT_FLAG,
			  IntValue(output ? 1 : 0), false);
	::highs::bilevel::util::hgs_param(model_2nd_, util::SolverIntParam::NUM_THREADS, threads, false);
	::highs::bilevel::util::hgs_param(model_2nd_, util::SolverIntParam::OUTPUT_FLAG,
			  IntValue(output ? 1 : 0), false);
      }

      /**
       *  @brief  Per-pair penalty weights (option B+).
       *
       *  Per-pair weights expand the strong-duality gap into its
       *  complementarity products,
       *
       *    gap = sum_i w_i lambda_i (b - Cx - Dy)_i
       *        + sum_j w_lb,j lambda_lb,j (y_j - lb_j)
       *        + sum_j w_ub,j lambda_ub,j (ub_j - y_j),
       *
       *  which stays linear per block, so both models remain LPs.  The
       *  weight vector is indexed like the 2nd model's variables:
       *  lower-level rows, then lb duals, then ub duals.
       *
       *  Bilevel feasibility keeps being decided by the TRUE (unweighted)
       *  gap, so weights only steer the alternation, never soundness; all
       *  weights 1 is mathematically equivalent to the uniform path.
       *  Linear lower level only (no Gl terms); returns false and stays
       *  uniform otherwise.  Must be called after build_models(), with the
       *  models unrestricted (the cached bounds must be the real ones).
       *  (derivation vs the uniform identity: docs/heuristics.md)
       */
      bool
      set_penalty_weights(const RealVector& weights)
      {
	if (data_.Gl.num_nonzeros() > 0) return false;
	require(models_built_);
	require(Dimension(weights.size())
		== ::highs::bilevel::util::hgs_num_vars(model_2nd_));
	if (pw_b_.empty())
	  {
	    // dense lower-level rhs, original bounds of the bound-paired
	    // variables, and the equality-row mask (equality rows carry no
	    // complementarity pair: their gap term is identically zero on
	    // the 1st model's feasible set, and their free duals must get a
	    // zero 2nd-model objective coefficient, or epsilon-sized primal
	    // residuals would open unbounded rays)
	    pw_b_.assign(data_.ll_num_primal_constraints, Real(0));
	    for (Count p = 0; p < data_.b.num_nonzeros(); ++p)
	      pw_b_[data_.b.index(p) - data_.ul_num_primal_constraints]
		= data_.b.value(p);
	    pw_eq_row_.assign(data_.ll_num_primal_constraints, 0);
	    for (Index pos = 0; pos < data_.ll_num_primal_constraints; ++pos)
	      pw_eq_row_[pos] =
		(data_.constraint_sense[data_.ul_num_primal_constraints + pos]
		 == ::highs::bilevel::util::hgs_equal()) ? 1 : 0;
	    pw_lb_.resize(data_.ll_num_var_with_lb);
	    for (Index pos = 0; pos < data_.ll_num_var_with_lb; ++pos)
	      pw_lb_[pos] = ::highs::bilevel::util::hgs_lb(
		model_1st_, data_.ll_var_with_lb_idxs[pos]);
	    pw_ub_.resize(data_.ll_num_var_with_ub);
	    for (Index pos = 0; pos < data_.ll_num_var_with_ub; ++pos)
	      pw_ub_[pos] = ::highs::bilevel::util::hgs_ub(
		model_1st_, data_.ll_var_with_ub_idxs[pos]);
	  }
	pw_ = weights;
	pw_active_ = true;
	return true;
      }

      void clear_penalty_weights() { pw_active_ = false; }

      /**
       *  @brief  Update the objective of the 1st padm model.
       */
      void
      update_1st(Real penalty_param)
      {
	// 1. update the linear coeffs, starting from the invariant part
	// cu^T x + du^T y (cached on first call)
	if (base_coeffs_1st_.empty())
	  {
	    base_coeffs_1st_.assign(::highs::bilevel::util::hgs_num_vars(model_1st_), 0);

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
	if (pw_active_)
	  {
	    // weighted gap, (x, y)-dependent parts with lambda fixed:
	    //   - rho sum_i w_i lambda_i (Cx + Dy)_i
	    //   + rho sum_j w_lb,j lambda_lb,j y_j - rho sum_j w_ub,j lambda_ub,j y_j
	    // (at w == 1 this collapses to the identity branch below via
	    // dual feasibility D^T lambda - lambda_lb + lambda_ub = dl)
	    for (Count pos = 0; pos < data_.C.num_nonzeros(); ++pos)
	      {
		const Index lambda_idx =
		  data_.C.row(pos) - data_.ul_num_primal_constraints;
		coeffs[data_.C.col(pos)] -= penalty_param * pw_[lambda_idx]
		  * data_.C.value(pos) * lambda[lambda_idx];
	      }
	    for (Count pos = 0; pos < data_.D.num_nonzeros(); ++pos)
	      {
		const Index lambda_idx =
		  data_.D.row(pos) - data_.ul_num_primal_constraints;
		coeffs[data_.D.col(pos)] -= penalty_param * pw_[lambda_idx]
		  * data_.D.value(pos) * lambda[lambda_idx];
	      }
	    for (Index pos = 0; pos < data_.ll_num_var_with_lb; ++pos)
	      {
		const Index dual_idx = data_.ll_num_primal_constraints + pos;
		coeffs[data_.ll_var_with_lb_idxs[pos]] +=
		  penalty_param * pw_[dual_idx] * lambda[dual_idx];
	      }
	    for (Index pos = 0; pos < data_.ll_num_var_with_ub; ++pos)
	      {
		const Index dual_idx = data_.ll_num_primal_constraints
		  + data_.ll_num_var_with_lb + pos;
		coeffs[data_.ll_var_with_ub_idxs[pos]] -=
		  penalty_param * pw_[dual_idx] * lambda[dual_idx];
	      }
	  }
	else
	  {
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
	  }

	// set linear objective coefficents
	::highs::bilevel::util::hgs_obj_coeffs(model_1st_, coeffs);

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
	    ::highs::bilevel::util::hgs_pass_hessian_from_map(model_1st_, hess);
	  }

	::highs::bilevel::util::hgs_update(model_1st_);
      }

      /**
       *  @brief  Fix variables in the objective in 2nd model.
       */
      void
      update_2nd()
      {
	// 1. update the linear coeffs, starting from the invariant part
	// b^T lambda - y.lb^T lambda_lower + y.ub^T lambda_upper (cached on
	// first call; the model bounds never change during the iteration)
	if (base_coeffs_2nd_.empty())
	  {
	    base_coeffs_2nd_.assign(::highs::bilevel::util::hgs_num_vars(model_2nd_), 0);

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
		const Real coeff = ::highs::bilevel::util::hgs_lb(model_1st_, primal_var_idx);
		const Index dual_var_idx = data_.ll_num_primal_constraints + pos;
		base_coeffs_2nd_[dual_var_idx] -= coeff;
	      }
	    for (Index pos = 0; pos < data_.ll_num_var_with_ub; ++pos)
	      {
		const Index primal_var_idx = data_.ll_var_with_ub_idxs[pos];
		const Real coeff = ::highs::bilevel::util::hgs_ub(model_1st_, primal_var_idx);
		const Index dual_var_idx = data_.ll_num_primal_constraints +
		  data_.ll_num_var_with_lb + pos;
		base_coeffs_2nd_[dual_var_idx] += coeff;
	      }
	  }
	// member scratch, same rationale as coeffs_scratch_1st_ in update_1st
	RealVector& coeffs = coeffs_scratch_2nd_;
	/// fetch the 1st solution once instead of one X() call per nonzero
	const RealVector& x = solution_1st();
	if (pw_active_)
	  {
	    // weighted gap, linear in lambda with (x, y) fixed:
	    //   coeff[lambda_i]    = w_i * (b - Cx - Dy)_i     (0 on eq rows)
	    //   coeff[lambda_lb,j] = w_lb,j * (y_j - lb_j)
	    //   coeff[lambda_ub,j] = w_ub,j * (ub_j - y_j)
	    // Slacks are clamped at 0: solver-tolerance residuals would put
	    // epsilon-negative costs on nonnegative duals (and any cost on
	    // the free equality duals), opening unbounded rays the identity
	    // form never has. At exact primal feasibility the clamp is a
	    // no-op, and boundedness follows term by term.
	    coeffs.assign(base_coeffs_2nd_.size(), Real(0));
	    pw_act_.assign(data_.ll_num_primal_constraints, Real(0));
	    for (Count pos = 0; pos < data_.C.num_nonzeros(); ++pos)
	      pw_act_[data_.C.row(pos) - data_.ul_num_primal_constraints]
		+= data_.C.value(pos) * x[data_.C.col(pos)];
	    for (Count pos = 0; pos < data_.D.num_nonzeros(); ++pos)
	      pw_act_[data_.D.row(pos) - data_.ul_num_primal_constraints]
		+= data_.D.value(pos) * x[data_.D.col(pos)];
	    for (Index pos = 0; pos < data_.ll_num_primal_constraints; ++pos)
	      coeffs[pos] = pw_eq_row_[pos] ? Real(0)
		: pw_[pos] * std::max(Real(0), pw_b_[pos] - pw_act_[pos]);
	    for (Index pos = 0; pos < data_.ll_num_var_with_lb; ++pos)
	      {
		const Index dual_idx = data_.ll_num_primal_constraints + pos;
		coeffs[dual_idx] = pw_[dual_idx] * std::max(Real(0),
		  x[data_.ll_var_with_lb_idxs[pos]] - pw_lb_[pos]);
	      }
	    for (Index pos = 0; pos < data_.ll_num_var_with_ub; ++pos)
	      {
		const Index dual_idx = data_.ll_num_primal_constraints
		  + data_.ll_num_var_with_lb + pos;
		coeffs[dual_idx] = pw_[dual_idx] * std::max(Real(0),
		  pw_ub_[pos] - x[data_.ll_var_with_ub_idxs[pos]]);
	      }
	  }
	else
	  {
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
	  }

	/// set linear objective of the 2nd padm problem
	::highs::bilevel::util::hgs_obj_coeffs(model_2nd_, coeffs);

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
		const Index idx_shift = data_.ll_num_primal_constraints +
		  data_.ll_num_var_with_lb + data_.ll_num_var_with_ub;
		const Index n2 = ::highs::bilevel::util::hgs_num_vars(model_2nd_);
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
	    ::highs::bilevel::util::hgs_pass_hessian_from_map(model_2nd_, hess_2nd_);
	  }
	::highs::bilevel::util::hgs_update(model_2nd_);
      }


      /**
       *  @brief  Use the primal simplex for the alternating re-solves.
       *
       *  Between consecutive PADM solves only objective coefficients change,
       *  so the previous basis stays primal feasible. The (default) dual
       *  simplex would have to run a dual phase 1 to restore dual feasibility
       *  first; the primal simplex re-optimizes directly.
       */
      void
      use_primal_simplex()
      {
	::highs::bilevel::util::hgs_param(model_1st_, util::SolverIntParam::LP_METHOD, IntValue(1), false);
	::highs::bilevel::util::hgs_param(model_2nd_, util::SolverIntParam::LP_METHOD, IntValue(1), false);
      }

      /**
       *  @brief  True iff the upper-level objective is linear (no Hu/Gu terms).
       */
      bool
      ul_objective_is_linear() const
      {
	return (data_.Hu.num_nonzeros() == 0) && (data_.Gu.num_nonzeros() == 0);
      }

      /**
       *  @brief  Add (or tighten) the upper-level objective cut
       *          cu^T x + du^T y <= rhs in the 1st PADM problem.
       *
       *  The cut only involves primal variables (x, y) and thus leaves the
       *  2nd PADM problem (the lower-level dual) untouched. On the first call
       *  the cut row is appended to the 1st model; subsequent calls only
       *  tighten its right-hand side.
       */
      void
      add_or_update_objective_cut(Real rhs)
      {
	if (!has_objective_cut_)
	  {
	    // accumulate cu^T x + du^T y into dense coefficients
	    RealVector dense_coeffs(::highs::bilevel::util::hgs_num_vars(model_1st_), 0);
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
	    objective_cut_row_ = ::highs::bilevel::util::hgs_num_constrs(model_1st_);
	    ::highs::bilevel::util::hgs_add_constr(model_1st_, cut_coeffs.size(), cut_idxs, cut_coeffs,
				  ::highs::bilevel::util::hgs_less_equal(), rhs, "ul_objective_cut");
	    has_objective_cut_ = true;
	  }
	else
	  {
	    ::highs::bilevel::util::hgs_rhs(model_1st_, objective_cut_row_, rhs);
	  }
	::highs::bilevel::util::hgs_update(model_1st_);
      }

      /**
       *  @brief  Evaluate the current strong duality error.
       */
      Real
      eval_strong_duality_error()
      {
	if (pw_active_)
	  {
	    // the 2nd model's objective is the WEIGHTED gap here (kept for
	    // the penalized objective); feasibility must be decided by the
	    // true unweighted gap, computed explicitly pair by pair
	    weighted_gap_ = ::highs::bilevel::util::hgs_obj_val(model_2nd_);
	    const RealVector& xy = solution_1st();
	    const RealVector& lambda = solution_2nd();
	    pw_act_.assign(data_.ll_num_primal_constraints, Real(0));
	    for (Count pos = 0; pos < data_.C.num_nonzeros(); ++pos)
	      pw_act_[data_.C.row(pos) - data_.ul_num_primal_constraints]
		+= data_.C.value(pos) * xy[data_.C.col(pos)];
	    for (Count pos = 0; pos < data_.D.num_nonzeros(); ++pos)
	      pw_act_[data_.D.row(pos) - data_.ul_num_primal_constraints]
		+= data_.D.value(pos) * xy[data_.D.col(pos)];
	    strong_duality_error_ = 0;
	    for (Index pos = 0; pos < data_.ll_num_primal_constraints; ++pos)
	      strong_duality_error_ += lambda[pos] * (pw_b_[pos] - pw_act_[pos]);
	    for (Index pos = 0; pos < data_.ll_num_var_with_lb; ++pos)
	      strong_duality_error_ +=
		lambda[data_.ll_num_primal_constraints + pos]
		* (xy[data_.ll_var_with_lb_idxs[pos]] - pw_lb_[pos]);
	    for (Index pos = 0; pos < data_.ll_num_var_with_ub; ++pos)
	      strong_duality_error_ +=
		lambda[data_.ll_num_primal_constraints
		       + data_.ll_num_var_with_lb + pos]
		* (pw_ub_[pos] - xy[data_.ll_var_with_ub_idxs[pos]]);
	    return strong_duality_error_;
	  }

	strong_duality_error_ = 0;
	// -0.5 mu * Gl * mu + (b-Cx)^T \lambda + bounds_stuff
	strong_duality_error_ += ::highs::bilevel::util::hgs_obj_val(model_2nd_);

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
      eval_lower_level_objective_value()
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
      eval_upper_level_objective_value()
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
      eval_upper_level_p_objective_value(Real penalty_param)
      {
	// the penalized objective the alternation actually minimizes: with
	// per-pair weights active that is the weighted gap, not the true one
	ul_p_objective_value_ = ul_objective_value_
	  + penalty_param * (pw_active_ ? weighted_gap_ : strong_duality_error_);
      }


      /** @name  Accessor for scalar data. */
      //@{
      const InstanceData& instance_data() const { return data_; }
      Real ul_objective_value()            const { return ul_objective_value_; }
      Real ul_p_objective_value()          const { return ul_p_objective_value_; }
      Real ll_objective_value()            const { return ll_objective_value_; }
      std::string solver_name()            const { return ::highs::bilevel::util::hgs_version(model_1st_); }
      //@}


      /**
       *  @brief  Getter for solution variables.
       *
       */
      // Returned by const reference: the ADM loop fetches these every
      // iteration, and the old by-value form materialized a fresh
      // num_vars-sized vector (one hgs_x call per entry) per fetch.  The
      // model's own col_value vector has identical content after a solve;
      // callers that must survive the next solve keep their own copy.
      const RealVector&
      solution_1st()
      {
	if (!seeded_1st_.empty())
	  {
	    return seeded_1st_;
	  }
	// The old per-entry hgs_x copy THREW on an unseeded pre-solve access;
	// a ref to a short col_value would instead hand callers silent OOB.
	// Keep the loud failure mode.
	require((Index)model_1st_.getSolution().col_value.size() >=
		::highs::bilevel::util::hgs_num_vars(model_1st_));
	return model_1st_.getSolution().col_value;
      }

      const RealVector&
      solution_2nd()
      {
	if (!seeded_2nd_.empty())
	  {
	    return seeded_2nd_;
	  }
	require((Index)model_2nd_.getSolution().col_value.size() >=
		::highs::bilevel::util::hgs_num_vars(model_2nd_));
	return model_2nd_.getSolution().col_value;
      }

      /**
       *  @brief  Impose integrality on an explicit set of 1st-block columns
       *          (primal-space indices, shared with the KKT model's primal
       *          block -- both HPRs come from ModelBuilder::hpr(data_)).
       *
       *          The caller passes the STRUCTURALLY CERTIFIED set -- e.g.
       *          only the linking leader columns the KKT model re-binarized
       *          (enable_sd_exact_mode), which can be strictly smaller than
       *          the source file's integer columns.  This deliberately
       *          overrides relaxation_mode_ for exactly these columns and no
       *          others: blanket source integrality would over-constrain the
       *          alternation on instances where nothing certifies.  Call
       *          after build_models(); 1st-block solves become MIPs.
       *
       *          Warm-starting changes shape: a MIP solve cannot reuse a
       *          basis or a tree, so solve_1st seeds the PREVIOUS 1st-block
       *          point as a MIP start.  CONTRACT: that seed stays feasible
       *          only because the edits between solves never shrink the
       *          feasible set under it (objective rewrites; a cut rhs the
       *          point already satisfied) -- an edit that does shrink it
       *          would invalidate the MIP start.
       */
      void
      impose_integrality(const std::vector<Index>& cols)
      {
	// batched: the per-column setter is O(num_col) inside HiGHS, and this
	// runs right after the (batched) relax_integer_vars above -- leaving
	// it per-column would put the O(num_col^2) build back on the default
	// PADM path, once per portfolio member.
	::highs::bilevel::util::hgs_vtype_set(
	    model_1st_, cols, ::highs::bilevel::util::hgs_integer());
	mip_1st_ = mip_1st_ || !cols.empty();
      }

      /**
       *  @brief  Cumulative deterministic simplex work across both ADM
       *          subproblem solvers.
       *
       *  Used instead of the wall clock to bound a PADM run when
       *  HBS_DETERMINISTIC is set: stopping on elapsed time makes the number
       *  of ADM alternations depend on machine speed, which changes the point
       *  PADM returns and hence the whole B&B tree.
       */
      double
      synthetic_ticks() const
      {
        return model_1st_.cumulativeSyntheticTick()
             + model_2nd_.cumulativeSyntheticTick();
      }

      /**
       *  @brief  Whether the 1st model is still the plain HPR.
       *
       *  False once anything has RESTRICTED its feasible set relative to the
       *  high-point relaxation: an upper-level objective cut
       *  (add_or_update_objective_cut) or imposed integrality
       *  (impose_integrality).  Only then is the optimal value of the 1st
       *  model at penalty 0 a valid lower bound on the bilevel value --
       *  see PadmHeuristic::compute_hpr_bound_.
       */
      bool
      first_model_is_plain_hpr() const
      { return !has_objective_cut_ && !mip_1st_; }

      /**
       *  @brief  Largest primal-row/bound violation of the 1st model's
       *          current solution.
       *
       *  The strong-duality gap is only a feasibility certificate BECAUSE
       *  model_1st_ is the high-point relaxation with every upper- and
       *  lower-level primal row hard: that is what makes each
       *  lambda_i * slack_i term non-negative, so a gap of zero forces every
       *  term to zero instead of letting them cancel.  A sub-solve that came
       *  back SUBOPTIMAL (HiGHS kUnknown) is exactly the case where that
       *  premise is not guaranteed, so PadmHeuristic checks it rather than
       *  assuming it.  (backlog 3.4)
       */
      Real
      first_model_primal_infeasibility() const
      { return Real(model_1st_.getInfo().max_primal_infeasibility); }

    private:

      /**
       *  @brief  Build the 1st model.
       */
      void
      build_1st()
      {
	// build the first PADM models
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

      /**
       *  @brief  Relax integer/binary primal variables to continuous according to relaxation_mode_.
       *          MIP_LP: lower level only; LP_LP: both levels.
       */
      void
      relax_integer_vars()
      {
	if (relaxation_mode_ == RelaxationMode::NONE)
	  return;
	const Index ul = data_.ul_num_primal_vars;
	const Index ll = data_.ll_num_primal_vars;
	Index start = (relaxation_mode_ == RelaxationMode::LP_LP) ? Index(0) : ul;
	const Index end = ul + ll;
	// batched: the per-column setter is O(num_col) inside HiGHS
	::highs::bilevel::util::hgs_vtype_range(
	    model_1st_, start, end - 1, ::highs::bilevel::util::hgs_continuous());
      }
	/**
       *  @brief  Build the 2nd model without objective.
       */
      void
      build_2nd()
      {
	ModelBuilder::dual_lower_level_native(model_2nd_, data_, Index(0));
	/// delete objective of the 2nd padm problem
	RealVector coeffs(::highs::bilevel::util::hgs_num_vars(model_2nd_), 0);
	::highs::bilevel::util::hgs_obj_coeffs(model_2nd_, coeffs);
	if (data_.Gl.num_nonzeros() > 0)
	  {
	    ::highs::bilevel::util::hgs_remove_qobj(model_2nd_);
	  }
	// The linearity check must run AFTER this model exists (build_1st runs
	// first and would only see an empty model).  NB currently vacuous:
	// hgs_is_qcp is hardcoded false because HiGHS has no quadratic
	// constraints at all -- kept as the correct place for the check should
	// that ever change.
	ensure(ModelSanityChecker::constraints_all_linear(model_2nd_));
      } // build_2nd


      /** @name  PADM models init. */
      //@{
      Highs model_1st_;
      Highs model_2nd_;
      // Certified integrality imposed on the 1st block (impose_integrality):
      // solves are MIPs; the previous iterate seeds each one as a MIP start.
      bool mip_1st_ = false;
      RealVector mip_start_1st_;
      // A working copy of the shared parsed instance.  NOT a re-parse: it is
      // copied once (in memory) from the single InstanceData the host
      // KktReformulation parsed.  A copy (not a shared ref) is required because
      // model building mutates the instance (ModelBuilder::dual_lower_level_native
      // takes a non-const InstanceData&, and SparseMatrix caches unique
      // indices lazily), and portfolio workers build concurrently.
      InstanceData data_;
      IndexVector map_Gl_index_to_Gl_unique_pos_;
      RelaxationMode relaxation_mode_;
      bool has_objective_cut_;  //< Whether the objective cut row exists in the 1st model
      Index objective_cut_row_; //< Row index of the objective cut in the 1st model
      RealVector base_coeffs_1st_; //< Invariant objective part of the 1st model (cu, du)
      RealVector base_coeffs_2nd_; //< Invariant objective part of the 2nd model (b, bounds)
      // per-iteration dense objective scratch buffers (see update_1st/2nd)
      RealVector coeffs_scratch_1st_;
      RealVector coeffs_scratch_2nd_;
      // cached triangular hessian maps (see update_1st/2nd): the 0.5 Hu +
      // 0.5 Gu part of the 1st model and the whole -0.5 Gl map of the 2nd
      // model are model-constant
      std::map<std::pair<HighsInt, HighsInt>, double> hess_1st_base_;
      std::map<std::pair<HighsInt, HighsInt>, double> hess_2nd_;
      bool hess_1st_base_built_ = false;
      bool hess_2nd_built_ = false;
      RealVector seeded_2nd_;      //< Warm-start 2nd-block solution (until first solve_2nd)
      RealVector seeded_1st_;      //< Warm-start 1st-block solution (until first solve_1st)
      bool models_built_ = false;    //< build_models() already ran (persistent reuse)
      bool ipm_pending_1st_ = false; //< Solve the 1st model's first solve by barrier
      bool ipm_pending_2nd_ = false; //< Solve the 2nd model's first solve by barrier
      bool pw_active_ = false;  //< Per-pair penalty weights in effect (option B+)
      RealVector pw_;          //< The weights, indexed like the 2nd model's vars
      RealVector pw_b_;        //< Dense lower-level rhs (built on first set)
      std::vector<char> pw_eq_row_; //< 1 for equality lower-level rows
      RealVector pw_lb_;       //< Original bounds of the bound-paired variables
      RealVector pw_ub_;
      RealVector pw_act_;      //< Scratch: dense lower-level row activities
      Real weighted_gap_ = Real(0); //< Weighted gap of the last 2nd solve
      //@}

      /** @name  Scalar algorithmic data. */
      //@{
      Real strong_duality_error_; //< Dual - primal objecitve of the lower level
      Real ul_objective_value_;   //< Objective function value of the upper level
      Real ul_p_objective_value_; //< Penalty objective function (of the 1st PADM)
      Real ll_objective_value_;   //< Objective function value of the lower level
      //@}

    }; // class MPSAUXPADMProblem
  } // namespace padm_heuristics
} // namespace highs::bilevel

#endif // PADM_HEURISTIC_PADM_REFORMULATION_CCT

// Local Variables:
// mode:C++
// End:
