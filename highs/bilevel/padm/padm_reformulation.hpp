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

#include <string>
#include <set>
#include <vector>
#include <iostream>
#include <functional> // for bind, which replaces bind1st
#include <algorithm>
#include <cmath>
#include <utility>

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
      using Self = PadmReformulation;

      using Real      = double;
      using IntValue  = int;
      using Dimension = int;
      using Count     = int;
      using Index     = int;

      // @TK so far it looks like PADM's MIP Solver is never configured,
      // but I but it in here anyways, just in case
      using SolverOptions = highs::bilevel::util::HGSOptions;

      using RealVector   = std::vector<Real>;
      using IndexVector  = std::vector<Index>;
      using CountVector  = std::vector<Count>;
      using CharVector   = std::vector<char>;
      using StringVector = std::vector<std::string>;

      using SparseMatrix   = highs::bilevel::util::SparseMatrix<Real, Dimension, Count>;
      using SparseVector   = highs::bilevel::util::SparseVector<Real, Dimension, Count>;
      using VariableVector = highs::bilevel::util::VariableVector<Real, Dimension, Count>;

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

	/** some additional mapping that I can't get rid of...
	 *  Here, I map the position of unique indices in Gl.
	 *  @todo: think about if you can do that better
	 *  The problem is that I don't know which variables are in G_unique_indices and
	 *  in particular I do not know, which are not.
	 *  I need to track these 'holes' somehow.
	 */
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
	// use_primal_simplex() switches back to simplex for the warm re-solves
	if (std::getenv("PADM_IPM_INIT"))
	  {
	    ::highs::bilevel::util::hgs_param(model_1st_, util::SolverIntParam::LP_METHOD, IntValue(3), false);
	    ::highs::bilevel::util::hgs_param(model_2nd_, util::SolverIntParam::LP_METHOD, IntValue(3), false);
	  }

	// diagnostics: enable solver logging via environment variable
	if (std::getenv("PADM_SOLVER_LOG"))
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
       *  @brief  Solve the 1st model.
       */
      MIPSolverExitCode
      solve_1st(Real time_limit)
      {
	// a real solve supersedes an externally seeded 1st-block solution
	seeded_1st_.clear();
	if (ipm_pending_1st_)
	  {
	    // cold first solve by barrier (crossover yields the basis the
	    // primal-simplex re-solves warm-start from)
	    ::highs::bilevel::util::hgs_param(model_1st_, util::SolverIntParam::LP_METHOD, IntValue(3), false);
	  }
	::highs::bilevel::util::hgs_param(model_1st_, util::SolverRealParam::TIME_LIMIT, Real(time_limit), false);
	// MIP 1st block (imposed certified integrality): no basis/tree to
	// re-solve warm from, so seed the previous iterate as a MIP start --
	// see impose_integrality.  An infeasible seed (e.g. cut off by a new
	// objective cut) is silently discarded by HiGHS, never accepted.
	::highs::bilevel::util::hgs_optimize(model_1st_,
					     mip_1st_ ? mip_start_1st_
						      : RealVector());
	if (mip_1st_
	    && ::highs::bilevel::util::hgs_status(model_1st_)
		 == MIPSolverExitCode::OPTIMAL)
	  mip_start_1st_ = model_1st_.getSolution().col_value;
	if (ipm_pending_1st_)
	  {
	    ::highs::bilevel::util::hgs_param(model_1st_, util::SolverIntParam::LP_METHOD, IntValue(1), false);
	    ipm_pending_1st_ = false;
	  }

	return ::highs::bilevel::util::hgs_status(model_1st_);
      }

      /**
       *  @brief  Solve the 2nd model.
       */
      MIPSolverExitCode
      solve_2nd(Real time_limit)
      {
	// a real solve supersedes an externally seeded 2nd-block solution
	seeded_2nd_.clear();
	if (ipm_pending_2nd_)
	  {
	    ::highs::bilevel::util::hgs_param(model_2nd_, util::SolverIntParam::LP_METHOD, IntValue(3), false);
	  }
	::highs::bilevel::util::hgs_param(model_2nd_, util::SolverRealParam::TIME_LIMIT, Real(time_limit), false);
	::highs::bilevel::util::hgs_optimize(model_2nd_);
	if (ipm_pending_2nd_)
	  {
	    ::highs::bilevel::util::hgs_param(model_2nd_, util::SolverIntParam::LP_METHOD, IntValue(1), false);
	    ipm_pending_2nd_ = false;
	  }

	return ::highs::bilevel::util::hgs_status(model_2nd_);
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
       *  @brief  Box trust region around a 1st-block point, restricted to
       *          the UPPER-LEVEL variables x.
       *
       *  Only x may be boxed: the lower-level variable bounds define the
       *  dual (2nd) problem and the bilevel-feasibility check, so touching
       *  them would break the KKT correspondence. Bounds become
       *  center +- r_rel * max(1, |center|), intersected with the original
       *  bounds; clear_trust_region() restores them.
       */
      void
      set_trust_region(const RealVector& center, Real r_rel)
      {
	if (tr_orig_lb_.empty())
	  {
	    tr_orig_lb_.resize(data_.ul_num_primal_vars);
	    tr_orig_ub_.resize(data_.ul_num_primal_vars);
	    for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
	      {
		tr_orig_lb_[v] = ::highs::bilevel::util::hgs_lb(model_1st_, v);
		tr_orig_ub_[v] = ::highs::bilevel::util::hgs_ub(model_1st_, v);
	      }
	  }
	for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
	  {
	    const Real r = r_rel * std::max(Real(1), std::fabs(center[v]));
	    ::highs::bilevel::util::hgs_lb(model_1st_, v, std::max(tr_orig_lb_[v], center[v] - r));
	    ::highs::bilevel::util::hgs_ub(model_1st_, v, std::min(tr_orig_ub_[v], center[v] + r));
	  }
	::highs::bilevel::util::hgs_update(model_1st_);
	tr_active_ = true;
      }

      void
      clear_trust_region()
      {
	if (!tr_active_) return;
	for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
	  {
	    ::highs::bilevel::util::hgs_lb(model_1st_, v, tr_orig_lb_[v]);
	    ::highs::bilevel::util::hgs_ub(model_1st_, v, tr_orig_ub_[v]);
	  }
	::highs::bilevel::util::hgs_update(model_1st_);
	tr_active_ = false;
      }

      bool trust_region_active() const { return tr_active_; }

      /**
       *  @brief  Fix the complementarity pattern of an incumbent
       *          (primal, dual) pair into the two PADM models.
       *
       *  For every pair with one side decisively active in the incumbent,
       *  fix the OTHER side to zero: a clearly slack row / interior
       *  variable fixes its dual to zero in the 2nd model; a clearly
       *  positive dual activates its row (sense '=') or pins its variable
       *  to the bound in the 1st model. Near-degenerate pairs stay free,
       *  so the alternation only has to resolve those. Sound restriction:
       *  the dual objective under fixed lambdas is a restricted minimum,
       *  so a point declared feasible carries a true certificate.
       *
       *  Must only be applied after the first update_2nd() call: its
       *  cached base coefficients must reflect the ORIGINAL lower-level
       *  bounds (the improvement rounds satisfy this by construction).
       *  clear_pattern() restores senses and bounds.
       */
      void
      apply_incumbent_pattern(const RealVector& xy, const RealVector& duals)
      {
	clear_pattern();
	const Real tol_zero   = Real(1e-6);
	const Real tol_active = Real(1e-4);
	const Index ul_rows = data_.ul_num_primal_constraints;

	// merged C+D rows and dense b of the lower-level block (built once)
	if (pat_rows_.empty() && data_.ll_num_primal_constraints > 0)
	  {
	    pat_rows_.resize(data_.ll_num_primal_constraints);
	    pat_b_.assign(data_.ll_num_primal_constraints, Real(0));
	    for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
	      pat_rows_[data_.C.row(p) - ul_rows]
		.add_entry(data_.C.col(p), data_.C.value(p));
	    for (Count p = 0; p < data_.D.num_nonzeros(); ++p)
	      pat_rows_[data_.D.row(p) - ul_rows]
		.add_entry(data_.D.col(p), data_.D.value(p));
	    for (Count p = 0; p < data_.b.num_nonzeros(); ++p)
	      pat_b_[data_.b.index(p) - ul_rows] = data_.b.value(p);
	  }

	// constraint pairs (inequality rows only)
	for (Index pos = 0; pos < data_.ll_num_primal_constraints; ++pos)
	  {
	    const Index row_idx = ul_rows + pos;
	    const char sense = ::highs::bilevel::util::hgs_constr_sense(model_1st_, row_idx);
	    if (sense == ::highs::bilevel::util::hgs_equal()) continue;
	    Real act = Real(0);
	    for (Count q = 0; q < pat_rows_[pos].num_nonzeros(); ++q)
	      act += pat_rows_[pos].value(q) * xy[pat_rows_[pos].index(q)];
	    const Real slack = (sense == ::highs::bilevel::util::hgs_greater_equal())
	      ? act - pat_b_[pos] : pat_b_[pos] - act;
	    const Real lam = duals[pos];
	    if (lam <= tol_zero && slack >= tol_active)
	      {
		// row clearly slack: its dual is zero
		pat_col2_ub_.push_back({pos, ::highs::bilevel::util::hgs_ub(model_2nd_, pos)});
		::highs::bilevel::util::hgs_ub(model_2nd_, pos, Real(0));
	      }
	    else if (slack <= tol_zero && lam >= tol_active)
	      {
		// dual clearly positive: the row is active
		pat_row_sense_.push_back({row_idx, sense});
		::highs::bilevel::util::hgs_constr_sense(model_1st_, row_idx, ::highs::bilevel::util::hgs_equal());
	      }
	  }

	// variable-bound pairs: lb duals, then ub duals
	Index dual_idx = data_.ll_num_primal_constraints;
	for (Index pos = 0; pos < data_.ll_num_var_with_lb; ++pos, ++dual_idx)
	  {
	    const Index var_idx = data_.ll_var_with_lb_idxs[pos];
	    const Real lb = ::highs::bilevel::util::hgs_lb(model_1st_, var_idx);
	    const Real s = xy[var_idx] - lb;
	    const Real lam = duals[dual_idx];
	    if (lam <= tol_zero && s >= tol_active)
	      {
		pat_col2_ub_.push_back({dual_idx, ::highs::bilevel::util::hgs_ub(model_2nd_, dual_idx)});
		::highs::bilevel::util::hgs_ub(model_2nd_, dual_idx, Real(0));
	      }
	    else if (s <= tol_zero && lam >= tol_active)
	      {
		pat_col1_ub_.push_back({var_idx, ::highs::bilevel::util::hgs_ub(model_1st_, var_idx)});
		::highs::bilevel::util::hgs_ub(model_1st_, var_idx, lb);
	      }
	  }
	for (Index pos = 0; pos < data_.ll_num_var_with_ub; ++pos, ++dual_idx)
	  {
	    const Index var_idx = data_.ll_var_with_ub_idxs[pos];
	    const Real ub = ::highs::bilevel::util::hgs_ub(model_1st_, var_idx);
	    const Real s = ub - xy[var_idx];
	    const Real lam = duals[dual_idx];
	    if (lam <= tol_zero && s >= tol_active)
	      {
		pat_col2_ub_.push_back({dual_idx, ::highs::bilevel::util::hgs_ub(model_2nd_, dual_idx)});
		::highs::bilevel::util::hgs_ub(model_2nd_, dual_idx, Real(0));
	      }
	    else if (s <= tol_zero && lam >= tol_active)
	      {
		pat_col1_lb_.push_back({var_idx, ::highs::bilevel::util::hgs_lb(model_1st_, var_idx)});
		::highs::bilevel::util::hgs_lb(model_1st_, var_idx, ub);
	      }
	  }

	::highs::bilevel::util::hgs_update(model_1st_);
	::highs::bilevel::util::hgs_update(model_2nd_);
	pat_active_ = !(pat_row_sense_.empty() && pat_col1_lb_.empty()
			 && pat_col1_ub_.empty() && pat_col2_ub_.empty());
      }

      void
      clear_pattern()
      {
	if (!pat_active_) return;
	for (const auto& rs : pat_row_sense_)
	  ::highs::bilevel::util::hgs_constr_sense(model_1st_, rs.first, rs.second);
	for (const auto& cb : pat_col1_lb_)
	  ::highs::bilevel::util::hgs_lb(model_1st_, cb.first, cb.second);
	for (const auto& cb : pat_col1_ub_)
	  ::highs::bilevel::util::hgs_ub(model_1st_, cb.first, cb.second);
	for (const auto& cb : pat_col2_ub_)
	  ::highs::bilevel::util::hgs_ub(model_2nd_, cb.first, cb.second);
	pat_row_sense_.clear();
	pat_col1_lb_.clear();
	pat_col1_ub_.clear();
	pat_col2_ub_.clear();
	::highs::bilevel::util::hgs_update(model_1st_);
	::highs::bilevel::util::hgs_update(model_2nd_);
	pat_active_ = false;
      }

      bool pattern_active() const { return pat_active_; }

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
       *  The uniform penalty enters update_1st through the dual-feasibility
       *  identity gap = -[(C^T lambda)^T x + dl^T y] + const, which only
       *  exists for a single scalar weight. Per-pair weights instead expand
       *  the strong-duality gap into its complementarity products,
       *
       *    gap = sum_i w_i lambda_i (b - Cx - Dy)_i
       *        + sum_j w_lb,j lambda_lb,j (y_j - lb_j)
       *        + sum_j w_ub,j lambda_ub,j (ub_j - y_j),
       *
       *  which stays linear per block (the other block fixed), so both
       *  models remain LPs and the warm primal-simplex economics survive.
       *  The weight vector is indexed like the 2nd model's variables:
       *  lower-level rows, then lb duals, then ub duals.
       *
       *  Bilevel feasibility keeps being decided by the TRUE (unweighted)
       *  gap -- eval_strong_duality_error computes it explicitly in this
       *  mode -- so weights only steer the alternation, never soundness.
       *  With all weights 1 the mode is mathematically equivalent to the
       *  uniform path (same argmins at dual-feasible lambda); the uniform
       *  code path itself is untouched when no weights are set.
       *
       *  Linear lower level only (the expansion above has no Gl terms);
       *  returns false and stays uniform otherwise. Must be called after
       *  build_models() with no incumbent pattern applied (the cached
       *  original bounds must be the real ones).
       */
      bool
      set_penalty_weights(const RealVector& weights)
      {
	if (data_.Gl.num_nonzeros() > 0) return false;
	require(models_built_);
	require(!pat_active_);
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
      bool penalty_weights_active() const { return pw_active_; }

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
	RealVector coeffs = base_coeffs_1st_;

	/// - (mu*C^T lambda)^T x
	/// fetch the 2nd solution once instead of one X() call per nonzero
	const RealVector lambda = solution_2nd();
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
	    /// first, delete quadratic objective
	    ::highs::bilevel::util::hgs_remove_qobj(model_1st_);
	    // set the parts belonging to the upper level objective
	    // build 0.5 * Matrix
	    RealVector Hu_values = data_.Hu.values();
	    std::transform(Hu_values.begin(), Hu_values.end(), Hu_values.begin(),
			   std::bind(std::multiplies<Real>(),
				     std::placeholders::_1,
				     0.5));
	    RealVector Gu_values = data_.Gu.values();
	    std::transform(Gu_values.begin(), Gu_values.end(), Gu_values.begin(),
			   std::bind(std::multiplies<Real>(),
				     std::placeholders::_1,
				     0.5));
	    // add terms
	    ::highs::bilevel::util::hgs_add_qobj_coeffs(model_1st_, data_.Hu.rows(), data_.Hu.cols(), Hu_values);
	    ::highs::bilevel::util::hgs_add_qobj_coeffs(model_1st_, data_.Gu.rows(), data_.Gu.cols(), Gu_values);
	    // then add the parts belonging to the penalty term
	    RealVector Gl_values = data_.Gl.values();
	    std::transform(Gl_values.begin(), Gl_values.end(), Gl_values.begin(),
			   std::bind(std::multiplies<Real>(),
					std::placeholders::_1,
					- 0.5 * penalty_param));
	    ::highs::bilevel::util::hgs_add_qobj_coeffs(model_1st_, data_.Gl.rows(), data_.Gl.cols(), Gl_values);
	    // @todo: this can be improved by adding only the difference -(mu-mu_last) 0.5 y Gl y
	    //        however, up to now, we don't observe any performance issues...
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
	RealVector coeffs;
	/// fetch the 1st solution once instead of one X() call per nonzero
	const RealVector x = solution_1st();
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

	// 2. update/set the quadratic objective
	// @todo: this only needs to be done once and can be thus moved to somewhere outside
	// however, it should be done after the initial feasible point for the 2nd PADM is computed
	// otherwise optimizing the 2nd PADM with the quadratic terms already set might
	// result in an unbounded model?!
	if (data_.Gl.num_nonzeros() > 0)
	  {
	    /// first, remove all quadratic terms
	    ::highs::bilevel::util::hgs_remove_qobj(model_2nd_);
	    // second, add -0.5 * mu Gl mu
	    // this does nothing for linear lower levels (with empty Gl)
	    /// construct -0.5 * coefficients
	    RealVector Gl_values = data_.Gl.values();
	    std::transform(Gl_values.begin(), Gl_values.end(), Gl_values.begin(),
			   std::bind(std::multiplies<double>(),
				     std::placeholders::_1,
				     -0.5));
	    /// transform the columns and rows to have dual variable indices
	    IndexVector Gl_cols(data_.Gl.num_nonzeros());
	    IndexVector Gl_rows(data_.Gl.num_nonzeros());
	    // collect coefficients and vars of G_l*mu
	    // store the idx shift, i.e., to arrive at the idx of dual variables for primal variables.
	    Index idx_shift = data_.ll_num_primal_constraints + data_.ll_num_var_with_lb +
	      data_.ll_num_var_with_ub;
	    for (Count pos=0; pos < data_.Gl.num_nonzeros(); ++pos)
	      {
		Gl_cols[pos] = map_Gl_index_to_Gl_unique_pos_[data_.Gl.col(pos)] + idx_shift;
		ensure(Gl_cols[pos] >= 0);
		ensure(Gl_cols[pos] < ::highs::bilevel::util::hgs_num_vars(model_2nd_));
		Gl_rows[pos] = map_Gl_index_to_Gl_unique_pos_[data_.Gl.row(pos)] + idx_shift;
		ensure(Gl_rows[pos] >= 0);
		ensure(Gl_rows[pos] < ::highs::bilevel::util::hgs_num_vars(model_2nd_));
	      }
	    ::highs::bilevel::util::hgs_add_qobj_coeffs(model_2nd_, Gl_rows, Gl_cols, Gl_values);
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
	    const RealVector xy = solution_1st();
	    const RealVector lambda = solution_2nd();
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

	// -dl^T y
      	for(Count pos=0; pos < data_.dl.num_nonzeros(); ++pos)
      	{
      	  strong_duality_error_ -= data_.dl.value(pos) * ::highs::bilevel::util::hgs_x(model_1st_, data_.dl.index(pos));
      	}

	// additional stuff if lower level is quadratic
	// if lower level is linear the respective matrices are empty...
	// -0.5 y^T Gl y
	for (Count pos = 0; pos < data_.Gl.num_nonzeros(); ++pos)
	  {
	    const Real y_l = ::highs::bilevel::util::hgs_x(model_1st_, data_.Gl.row(pos));
	    const Real y_r = ::highs::bilevel::util::hgs_x(model_1st_, data_.Gl.col(pos));
	    strong_duality_error_ -= y_l * 0.5 * data_.Gl.value(pos) * y_r;
	  }
	return strong_duality_error_;
      }

      void
      eval_lower_level_objective_value()
      {
	ll_objective_value_ = 0;
	// dl^T y
      	for(Count pos=0; pos < data_.dl.num_nonzeros(); ++pos)
      	{
      	  ll_objective_value_ += data_.dl.value(pos) * ::highs::bilevel::util::hgs_x(model_1st_, data_.dl.index(pos));
      	}
	// 0.5 y^T Gl y
	for (Count pos = 0; pos < data_.Gl.num_nonzeros(); ++pos)
	  {
	    const Real y_l = ::highs::bilevel::util::hgs_x(model_1st_, data_.Gl.row(pos));
	    const Real y_r = ::highs::bilevel::util::hgs_x(model_1st_, data_.Gl.col(pos));
	    ll_objective_value_ += y_l * data_.Gl.value(pos) * y_r;
	  }
      }

      void
      eval_upper_level_objective_value()
      {
	// Null upper level value
	ul_objective_value_ = 0;
	// cu^T x
	for (Count pos=0; pos<data_.cu.num_nonzeros(); ++pos)
	  {
	    Index var_idx   = data_.cu.index(pos);
	    Real  coeff     = data_.cu.value(pos);
	    Real  var_value = ::highs::bilevel::util::hgs_x(model_1st_, var_idx);
	    ul_objective_value_ += coeff*var_value;
	  }
	// du^T y
	for (Count pos=0; pos<data_.du.num_nonzeros(); ++pos)
	  {
	    Index var_idx   = data_.du.index(pos);
	    Real coeff     = data_.du.value(pos);
	    Real var_value = ::highs::bilevel::util::hgs_x(model_1st_, var_idx);
	    ul_objective_value_ += coeff*var_value;
	  }
	// 0.5 * x Hu x
	for (Count pos=0; pos<data_.Hu.num_nonzeros(); ++pos)
	  {
	    const Real x_l = ::highs::bilevel::util::hgs_x(model_1st_, data_.Hu.row(pos));
	    const Real x_r = ::highs::bilevel::util::hgs_x(model_1st_, data_.Hu.col(pos));
	    ul_objective_value_ += 0.5 * x_l * data_.Hu.value(pos) * x_r;
	  }
	// 0.5 * y Gu y
	for (Count pos=0; pos<data_.Gu.num_nonzeros(); ++pos)
	  {
	    const Real y_l = ::highs::bilevel::util::hgs_x(model_1st_, data_.Gu.row(pos));
	    const Real y_r = ::highs::bilevel::util::hgs_x(model_1st_, data_.Gu.col(pos));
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
      Count num_qnzs()                     const { return ::highs::bilevel::util::hgs_num_qnzs(model_1st_); }
      Real ul_objective_value()            const { return ul_objective_value_; }
      Real ul_p_objective_value()          const { return ul_p_objective_value_; }
      Real ll_objective_value()            const { return ll_objective_value_; }
      std::string solver_name()            const { return ::highs::bilevel::util::hgs_version(model_1st_); }
      //@}


      /**
       *  @brief  Getter for solution variables.
       *
       */
      RealVector
      solution_1st()
      {
	if (!seeded_1st_.empty())
	  {
	    return seeded_1st_;
	  }
	RealVector solution_1st(::highs::bilevel::util::hgs_num_vars(model_1st_));
	for(Index i = 0; i < ::highs::bilevel::util::hgs_num_vars(model_1st_); ++i)
	{
	  solution_1st[i] = ::highs::bilevel::util::hgs_x(model_1st_, i);
	}
	return solution_1st;
      }

      RealVector
      solution_2nd()
      {
	if (!seeded_2nd_.empty())
	  {
	    return seeded_2nd_;
	  }
	RealVector solution_2nd(::highs::bilevel::util::hgs_num_vars(model_2nd_));
	for(Index i = 0; i < ::highs::bilevel::util::hgs_num_vars(model_2nd_); ++i)
	{
	  solution_2nd[i] = ::highs::bilevel::util::hgs_x(model_2nd_, i);
	}
	return solution_2nd;
      }

      RealVector
      solution_1st_and_2nd()
      {
	RealVector solution(::highs::bilevel::util::hgs_num_vars(model_1st_) + ::highs::bilevel::util::hgs_num_vars(model_2nd_));
	for(Index i = 0; i < ::highs::bilevel::util::hgs_num_vars(model_1st_); ++i)
	{
	  solution[i] = ::highs::bilevel::util::hgs_x(model_1st_, i);
	}
	for(Index i = 0; i < ::highs::bilevel::util::hgs_num_vars(model_2nd_); ++i)
	{
	  Dimension shift = ::highs::bilevel::util::hgs_num_vars(model_1st_);
	  solution[shift + i] = ::highs::bilevel::util::hgs_x(model_2nd_, i);
	}
	return solution;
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
       *          Warm-starting changes shape: the LP alternation re-solves
       *          warm off the basis the Highs instance retains between
       *          calls, but a MIP solve cannot reuse a basis or a tree --
       *          each iteration is a fresh branch-and-bound.  solve_1st
       *          compensates by seeding the PREVIOUS 1st-block point as a
       *          MIP start (it stays feasible: objective edits do not touch
       *          feasibility and the trust region is centered on it), so
       *          every re-solve opens with an incumbent for pruning.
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
	require(ModelSanityChecker::constraints_all_linear(model_2nd_));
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
      RealVector seeded_2nd_;      //< Warm-start 2nd-block solution (until first solve_2nd)
      RealVector seeded_1st_;      //< Warm-start 1st-block solution (until first solve_1st)
      bool models_built_ = false;    //< build_models() already ran (persistent reuse)
      bool ipm_pending_1st_ = false; //< Solve the 1st model's first solve by barrier
      bool ipm_pending_2nd_ = false; //< Solve the 2nd model's first solve by barrier
      bool tr_active_ = false;       //< Trust region currently applied to the 1st model
      RealVector tr_orig_lb_;       //< Original x bounds (saved on first set_trust_region)
      RealVector tr_orig_ub_;
      bool pat_active_ = false;      //< Incumbent pattern currently fixed into the models
      std::vector<SparseVector> pat_rows_; //< Merged C+D lower-level rows (built once)
      RealVector pat_b_;            //< Dense lower-level rhs (built once)
      std::vector<std::pair<Index, char>> pat_row_sense_; //< Rows set to '=' (orig sense)
      std::vector<std::pair<Index, Real>> pat_col1_lb_;   //< 1st-model lb fixes (orig lb)
      std::vector<std::pair<Index, Real>> pat_col1_ub_;   //< 1st-model ub fixes (orig ub)
      std::vector<std::pair<Index, Real>> pat_col2_ub_;   //< 2nd-model dual ub fixes (orig ub)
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
      //@todo: move this to the padm_heuristic.cct! This is algorithmic data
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
