// -----------------------------------------------------------------------------
/// @file
/// @brief  An mps_aux bilevel interface for the PADM heuristic solver.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_MPS_AUX_PROBLEM_CCT
#define PADM_HEURISTIC_MPS_AUX_PROBLEM_CCT 1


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
#include <bilevel/data/mps_aux_data_factory.hpp>
#include <bilevel/data/model_builder.hpp>
#include <bilevel/data/model_sanity_checker.hpp>
#include <bilevel/data/solver_parameters.hpp>

#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/sparse_matrix.hpp>
#include <bilevel/data/sparse_vector.hpp>
#include <bilevel/data/variable_vector.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace bilevel_solver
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

    template<typename T_Model_Interface>
    class MPS_AUX_Problem
    {

    public:

      /** @name  Type definitions. */
      //@{
      using Self = MPS_AUX_Problem;
      using Model_Interface = T_Model_Interface;

      using Real      = typename Model_Interface::Real;
      using IntValue  = typename Model_Interface::IntValue;
      using Dimension = typename Model_Interface::Dimension;
      using Count     = typename Model_Interface::Count;
      using Index     = typename Model_Interface::Index;

      // @TK so far it looks like PADM's MIP Solver is never configured,
      // but I but it in here anyways, just in case
      using Solver_Options = typename Model_Interface::Solver_Options;

      using Real_Vector   = std::vector<Real>;
      using Index_Vector  = std::vector<Index>;
      using Count_Vector  = std::vector<Count>;
      using Char_Vector   = std::vector<char>;
      using String_Vector = std::vector<std::string>;

      using Sparse_Matrix   = bilevel_solver::util::Sparse_Matrix<Real, Dimension, Count>;
      using Sparse_Vector   = bilevel_solver::util::Sparse_Vector<Real, Dimension, Count>;
      using Variable_Vector = bilevel_solver::util::Variable_Vector<Real, Dimension, Count>;

      using Instance_Data        = bilevel_solver::util::Instance_Data<Real, Dimension, Count>;
      using Data_Factory         = bilevel_solver::util::MPS_AUX_Data_Factory<Self>;
      using Model_Builder        = bilevel_solver::util::Model_Builder<Self>;
      using Model_Sanity_Checker = bilevel_solver::util::Model_Sanity_Checker<Self>;
      //@}

      /**
       *  @brief  Constructor.
       *
       *  @param  mps_filename: specifies the mps-file
       *  @param  aux_filename: specifies the aux-file
       *  @param  relaxation_mode: relax integer/binary to continuous (NONE, MIP_LP, LP_LP)
       */
      MPS_AUX_Problem(const std::string& mps_filename, const std::string& aux_filename,
		      RelaxationMode relaxation_mode = RelaxationMode::NONE)
	: M_model_1st(0),
	  M_model_2nd(0),
	  M_data(),
	  M_map_Gl_index_to_Gl_unique_pos(),
	  M_relaxation_mode(relaxation_mode),
	  M_has_objective_cut(false),
	  M_objective_cut_row(0),
	  M_strong_duality_error(4.2e6),
	  M_ul_objective_value(0),
	  M_ul_p_objective_value(0),
	  M_ll_objective_value(0)
      {
	Data_Factory factory = Data_Factory(mps_filename, aux_filename);
	M_data = factory.get_instance_data();
      }

      /**
       *  @brief  Overloaded constructor that takes the instance data.
       *
       *  @param  instance_data: specifies the instance data
       *  @param  relaxation_mode: relax integer/binary to continuous (NONE, MIP_LP, LP_LP)
       */
      MPS_AUX_Problem(const Instance_Data& instance_data,
		      RelaxationMode relaxation_mode = RelaxationMode::NONE)
	: M_model_1st(0),
	  M_model_2nd(0),
	  M_data(),
	  M_map_Gl_index_to_Gl_unique_pos(),
	  M_relaxation_mode(relaxation_mode),
	  M_has_objective_cut(false),
	  M_objective_cut_row(0),
	  M_strong_duality_error(4.2e6),
	  M_ul_objective_value(0),
	  M_ul_p_objective_value(0),
	  M_ll_objective_value(0)
      {
	M_data = instance_data;
      }

      /**
       *  @brief  Build the two PADM models.
       */
      void
      build_models()
      {
	// idempotent: a persistent instance (in-tree node heuristic) is
	// solved repeatedly through PADM_Heuristic::solve, which calls
	// build_models each time
	if (M_models_built) return;
	M_models_built = true;

	/** some additional mapping that I can't get rid of...
	 *  Here, I map the position of unique indices in Gl.
	 *  @todo: think about if you can do that better
	 *  The problem is that I don't know which variables are in G_unique_indices and
	 *  in particular I do not know, which are not.
	 *  I need to track these 'holes' somehow.
	 */
	M_map_Gl_index_to_Gl_unique_pos.resize(M_data.num_primal_vars);
	Count Gl_unique_pos = 0;
	for (Index global_var_idx : M_data.Gl.unique_indices())
	  {
	    M_map_Gl_index_to_Gl_unique_pos[global_var_idx] = Gl_unique_pos;
	    ++Gl_unique_pos;
	  }

	M_build_1st();

	M_build_2nd();

	// experiment: barrier for the cold initial solves (PADM_IPM_INIT=1);
	// use_primal_simplex() switches back to simplex for the warm re-solves
	if (std::getenv("PADM_IPM_INIT"))
	  {
	    M_model_1st.Param(util::Solver_Int_Param::LP_METHOD, IntValue(3), false);
	    M_model_2nd.Param(util::Solver_Int_Param::LP_METHOD, IntValue(3), false);
	  }

	// diagnostics: enable solver logging via environment variable
	if (std::getenv("PADM_SOLVER_LOG"))
	  {
	    M_model_1st.Param(util::Solver_Int_Param::OUTPUT_FLAG, IntValue(1), false);
	    M_model_2nd.Param(util::Solver_Int_Param::OUTPUT_FLAG, IntValue(1), false);
	    auto unique_pairs = [](const Sparse_Matrix& m) {
	      std::set<std::pair<Index, Index>> s;
	      for (Count pos = 0; pos < m.num_nonzeros(); ++pos)
		s.insert({m.row(pos), m.col(pos)});
	      return s.size();
	    };
	    std::cout << "[padm-debug] split: ul_constrs " << M_data.ul_num_primal_constraints
		      << ", ll_constrs " << M_data.ll_num_primal_constraints
		      << ", ul_vars " << M_data.ul_num_primal_vars
		      << ", ll_vars " << M_data.ll_num_primal_vars << std::endl;
	    std::cout << "[padm-debug] instance matrices (nnz/unique): "
		      << "A " << M_data.A.num_nonzeros() << "/" << unique_pairs(M_data.A)
		      << ", B " << M_data.B.num_nonzeros() << "/" << unique_pairs(M_data.B)
		      << ", C " << M_data.C.num_nonzeros() << "/" << unique_pairs(M_data.C)
		      << ", D " << M_data.D.num_nonzeros() << "/" << unique_pairs(M_data.D)
		      << ", dl " << M_data.dl.num_nonzeros()
		      << ", ll_lb " << M_data.ll_num_var_with_lb
		      << ", ll_ub " << M_data.ll_num_var_with_ub
		      << " | model1 " << M_model_1st.NumVars() << "x" << M_model_1st.NumConstrs()
		      << ", model2 " << M_model_2nd.NumVars() << "x" << M_model_2nd.NumConstrs()
		      << std::endl;
	  }
      }

      /**
       *  @brief  Solve the 1st model.
       */
      MIP_Solver_Exit_Code
      solve_1st(Real time_limit)
      {
	// a real solve supersedes an externally seeded 1st-block solution
	M_seeded_1st.clear();
	if (M_ipm_pending_1st)
	  {
	    // cold first solve by barrier (crossover yields the basis the
	    // primal-simplex re-solves warm-start from)
	    M_model_1st.Param(util::Solver_Int_Param::LP_METHOD, IntValue(3), false);
	  }
	M_model_1st.Param(util::Solver_Real_Param::TIME_LIMIT, Real(time_limit), false);
	M_model_1st.optimize();
	if (M_ipm_pending_1st)
	  {
	    M_model_1st.Param(util::Solver_Int_Param::LP_METHOD, IntValue(1), false);
	    M_ipm_pending_1st = false;
	  }

	return M_model_1st.Status();
      }

      /**
       *  @brief  Solve the 2nd model.
       */
      MIP_Solver_Exit_Code
      solve_2nd(Real time_limit)
      {
	// a real solve supersedes an externally seeded 2nd-block solution
	M_seeded_2nd.clear();
	if (M_ipm_pending_2nd)
	  {
	    M_model_2nd.Param(util::Solver_Int_Param::LP_METHOD, IntValue(3), false);
	  }
	M_model_2nd.Param(util::Solver_Real_Param::TIME_LIMIT, Real(time_limit), false);
	M_model_2nd.optimize();
	if (M_ipm_pending_2nd)
	  {
	    M_model_2nd.Param(util::Solver_Int_Param::LP_METHOD, IntValue(1), false);
	    M_ipm_pending_2nd = false;
	  }

	return M_model_2nd.Status();
      }

      /**
       *  @brief  Solve each model's FIRST solve by barrier, later ones by
       *          the method set elsewhere (primal simplex for the ADM loop).
       *          Must be called before the first solve_1st()/solve_2nd().
       */
      void
      use_ipm_init()
      {
	M_ipm_pending_1st = true;
	M_ipm_pending_2nd = true;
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
      seed_2nd_solution(const Real_Vector& duals)
      {
	require(Dimension(duals.size()) == M_model_2nd.NumVars());
	M_seeded_2nd = duals;
      }

      /**
       *  @brief  Seed the 1st-block (primal) solution for a warm start.
       *
       *  Mirror of seed_2nd_solution(): solution_1st() returns these values
       *  until the first real solve_1st(), so update_2nd() can start the
       *  alternation from an externally provided primal point.
       */
      void
      seed_1st_solution(const Real_Vector& primals)
      {
	require(Dimension(primals.size()) == M_model_1st.NumVars());
	M_seeded_1st = primals;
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
      set_trust_region(const Real_Vector& center, Real r_rel)
      {
	if (M_tr_orig_lb.empty())
	  {
	    M_tr_orig_lb.resize(M_data.ul_num_primal_vars);
	    M_tr_orig_ub.resize(M_data.ul_num_primal_vars);
	    for (Index v = 0; v < M_data.ul_num_primal_vars; ++v)
	      {
		M_tr_orig_lb[v] = M_model_1st.LB(v);
		M_tr_orig_ub[v] = M_model_1st.UB(v);
	      }
	  }
	for (Index v = 0; v < M_data.ul_num_primal_vars; ++v)
	  {
	    const Real r = r_rel * std::max(Real(1), std::fabs(center[v]));
	    M_model_1st.LB(v, std::max(M_tr_orig_lb[v], center[v] - r));
	    M_model_1st.UB(v, std::min(M_tr_orig_ub[v], center[v] + r));
	  }
	M_model_1st.update();
	M_tr_active = true;
      }

      void
      clear_trust_region()
      {
	if (!M_tr_active) return;
	for (Index v = 0; v < M_data.ul_num_primal_vars; ++v)
	  {
	    M_model_1st.LB(v, M_tr_orig_lb[v]);
	    M_model_1st.UB(v, M_tr_orig_ub[v]);
	  }
	M_model_1st.update();
	M_tr_active = false;
      }

      bool trust_region_active() const { return M_tr_active; }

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
      apply_incumbent_pattern(const Real_Vector& xy, const Real_Vector& duals)
      {
	clear_pattern();
	const Real tol_zero   = Real(1e-6);
	const Real tol_active = Real(1e-4);
	const Index ul_rows = M_data.ul_num_primal_constraints;

	// merged C+D rows and dense b of the lower-level block (built once)
	if (M_pat_rows.empty() && M_data.ll_num_primal_constraints > 0)
	  {
	    M_pat_rows.resize(M_data.ll_num_primal_constraints);
	    M_pat_b.assign(M_data.ll_num_primal_constraints, Real(0));
	    for (Count p = 0; p < M_data.C.num_nonzeros(); ++p)
	      M_pat_rows[M_data.C.row(p) - ul_rows]
		.add_entry(M_data.C.col(p), M_data.C.value(p));
	    for (Count p = 0; p < M_data.D.num_nonzeros(); ++p)
	      M_pat_rows[M_data.D.row(p) - ul_rows]
		.add_entry(M_data.D.col(p), M_data.D.value(p));
	    for (Count p = 0; p < M_data.b.num_nonzeros(); ++p)
	      M_pat_b[M_data.b.index(p) - ul_rows] = M_data.b.value(p);
	  }

	// constraint pairs (inequality rows only)
	for (Index pos = 0; pos < M_data.ll_num_primal_constraints; ++pos)
	  {
	    const Index row_idx = ul_rows + pos;
	    const char sense = M_model_1st.ConstrSense(row_idx);
	    if (sense == M_model_1st.equal()) continue;
	    Real act = Real(0);
	    for (Count q = 0; q < M_pat_rows[pos].num_nonzeros(); ++q)
	      act += M_pat_rows[pos].value(q) * xy[M_pat_rows[pos].index(q)];
	    const Real slack = (sense == M_model_1st.greater_equal())
	      ? act - M_pat_b[pos] : M_pat_b[pos] - act;
	    const Real lam = duals[pos];
	    if (lam <= tol_zero && slack >= tol_active)
	      {
		// row clearly slack: its dual is zero
		M_pat_col2_ub.push_back({pos, M_model_2nd.UB(pos)});
		M_model_2nd.UB(pos, Real(0));
	      }
	    else if (slack <= tol_zero && lam >= tol_active)
	      {
		// dual clearly positive: the row is active
		M_pat_row_sense.push_back({row_idx, sense});
		M_model_1st.ConstrSense(row_idx, M_model_1st.equal());
	      }
	  }

	// variable-bound pairs: lb duals, then ub duals
	Index dual_idx = M_data.ll_num_primal_constraints;
	for (Index pos = 0; pos < M_data.ll_num_var_with_lb; ++pos, ++dual_idx)
	  {
	    const Index var_idx = M_data.ll_var_with_lb_idxs[pos];
	    const Real lb = M_model_1st.LB(var_idx);
	    const Real s = xy[var_idx] - lb;
	    const Real lam = duals[dual_idx];
	    if (lam <= tol_zero && s >= tol_active)
	      {
		M_pat_col2_ub.push_back({dual_idx, M_model_2nd.UB(dual_idx)});
		M_model_2nd.UB(dual_idx, Real(0));
	      }
	    else if (s <= tol_zero && lam >= tol_active)
	      {
		M_pat_col1_ub.push_back({var_idx, M_model_1st.UB(var_idx)});
		M_model_1st.UB(var_idx, lb);
	      }
	  }
	for (Index pos = 0; pos < M_data.ll_num_var_with_ub; ++pos, ++dual_idx)
	  {
	    const Index var_idx = M_data.ll_var_with_ub_idxs[pos];
	    const Real ub = M_model_1st.UB(var_idx);
	    const Real s = ub - xy[var_idx];
	    const Real lam = duals[dual_idx];
	    if (lam <= tol_zero && s >= tol_active)
	      {
		M_pat_col2_ub.push_back({dual_idx, M_model_2nd.UB(dual_idx)});
		M_model_2nd.UB(dual_idx, Real(0));
	      }
	    else if (s <= tol_zero && lam >= tol_active)
	      {
		M_pat_col1_lb.push_back({var_idx, M_model_1st.LB(var_idx)});
		M_model_1st.LB(var_idx, ub);
	      }
	  }

	M_model_1st.update();
	M_model_2nd.update();
	M_pat_active = !(M_pat_row_sense.empty() && M_pat_col1_lb.empty()
			 && M_pat_col1_ub.empty() && M_pat_col2_ub.empty());
      }

      void
      clear_pattern()
      {
	if (!M_pat_active) return;
	for (const auto& rs : M_pat_row_sense)
	  M_model_1st.ConstrSense(rs.first, rs.second);
	for (const auto& cb : M_pat_col1_lb)
	  M_model_1st.LB(cb.first, cb.second);
	for (const auto& cb : M_pat_col1_ub)
	  M_model_1st.UB(cb.first, cb.second);
	for (const auto& cb : M_pat_col2_ub)
	  M_model_2nd.UB(cb.first, cb.second);
	M_pat_row_sense.clear();
	M_pat_col1_lb.clear();
	M_pat_col1_ub.clear();
	M_pat_col2_ub.clear();
	M_model_1st.update();
	M_model_2nd.update();
	M_pat_active = false;
      }

      bool pattern_active() const { return M_pat_active; }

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
	M_model_1st.Param(util::Solver_Int_Param::NUM_THREADS, threads, false);
	M_model_1st.Param(util::Solver_Int_Param::OUTPUT_FLAG,
			  IntValue(output ? 1 : 0), false);
	M_model_2nd.Param(util::Solver_Int_Param::NUM_THREADS, threads, false);
	M_model_2nd.Param(util::Solver_Int_Param::OUTPUT_FLAG,
			  IntValue(output ? 1 : 0), false);
      }

      /**
       *  @brief  Update the objective of the 1st padm model.
       */
      void
      update_1st(Real penalty_param)
      {
	// 1. update the linear coeffs, starting from the invariant part
	// cu^T x + du^T y (cached on first call)
	if (M_base_coeffs_1st.empty())
	  {
	    M_base_coeffs_1st.assign(M_model_1st.NumVars(), 0);

	    /// c_u ^T x
	    for (Count pos=0; pos<M_data.cu.num_nonzeros(); ++pos)
	      {
		Index var_idx = M_data.cu.index(pos);
		Real val = M_data.cu.value(pos);
		M_base_coeffs_1st[var_idx] += val;
	      }

	    /// du^T y
	    for (Count pos=0; pos<M_data.du.num_nonzeros(); ++pos)
	      {
		Index idx = M_data.du.index(pos);
		Real val = M_data.du.value(pos);
		M_base_coeffs_1st[idx] += val;
	      }
	  }
	Real_Vector coeffs = M_base_coeffs_1st;

	/// - (mu*C^T lambda)^T x
	/// fetch the 2nd solution once instead of one X() call per nonzero
	const Real_Vector lambda = solution_2nd();
	for(Count pos=0; pos<M_data.C.num_nonzeros(); ++pos)
	  {
	    Index col_idx = M_data.C.col(pos); // this equals the variable index
	    Index row_idx = M_data.C.row(pos);
	    Real C_val = M_data.C.value(pos);
	    Index lambda_idx = row_idx - M_data.ul_num_primal_constraints; // row idx due to C^T
	    coeffs[col_idx] -= penalty_param * C_val * lambda[lambda_idx];
	  }

	/// -mu*dl^T y
	for (Count pos=0; pos<M_data.dl.num_nonzeros(); ++pos)
	  {
	    Index idx = M_data.dl.index(pos);
	    Real val = M_data.dl.value(pos);
	    coeffs[idx] -= penalty_param*val;
	  }

	// set linear objective coefficents
	M_model_1st.ObjCoeffs(coeffs);

	// 2. update the quadratic coeffs
	///   this depends whether or not the lower level is quadratic!
	///   if the lower level is linear, then all quadratric terms remain unchanged
	if (M_data.Gl.num_nonzeros() > 0)
	  {
	    // the full quadratic objective is 0.5 x Hu x + 0.5 y Gu y - 0.5 mu y Gl y
	    /// first, delete quadratic objective
	    M_model_1st.removeQObj();
	    // set the parts belonging to the upper level objective
	    // build 0.5 * Matrix
	    Real_Vector Hu_values = M_data.Hu.values();
	    std::transform(Hu_values.begin(), Hu_values.end(), Hu_values.begin(),
			   std::bind(std::multiplies<Real>(),
				     std::placeholders::_1,
				     0.5));
	    Real_Vector Gu_values = M_data.Gu.values();
	    std::transform(Gu_values.begin(), Gu_values.end(), Gu_values.begin(),
			   std::bind(std::multiplies<Real>(),
				     std::placeholders::_1,
				     0.5));
	    // add terms
	    M_model_1st.addQObjCoeffs(M_data.Hu.rows(), M_data.Hu.cols(), Hu_values);
	    M_model_1st.addQObjCoeffs(M_data.Gu.rows(), M_data.Gu.cols(), Gu_values);
	    // then add the parts belonging to the penalty term
	    Real_Vector Gl_values = M_data.Gl.values();
	    std::transform(Gl_values.begin(), Gl_values.end(), Gl_values.begin(),
			   std::bind(std::multiplies<Real>(),
					std::placeholders::_1,
					- 0.5 * penalty_param));
	    M_model_1st.addQObjCoeffs(M_data.Gl.rows(), M_data.Gl.cols(), Gl_values);
	    // @todo: this can be improved by adding only the difference -(mu-mu_last) 0.5 y Gl y
	    //        however, up to now, we don't observe any performance issues...
	  }

	M_model_1st.update();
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
	if (M_base_coeffs_2nd.empty())
	  {
	    M_base_coeffs_2nd.assign(M_model_2nd.NumVars(), 0);

	    /// b^T * \lambda
	    for (Count pos = 0; pos < M_data.b.num_nonzeros(); ++pos)
	      {
		const Real b_entry =  M_data.b.value(pos); // b
		const Index lambda_idx = M_data.b.index(pos) - M_data.ul_num_primal_constraints;
		M_base_coeffs_2nd[lambda_idx] += b_entry;
	      }

	    /// - y.lb^T * lambda_lower + y.ub^T * lambda_upper
	    for (Index pos = 0; pos < M_data.ll_num_var_with_lb; ++pos)
	      {
		const Index primal_var_idx = M_data.ll_var_with_lb_idxs[pos];
		const Real coeff = M_model_1st.LB(primal_var_idx);
		const Index dual_var_idx = M_data.ll_num_primal_constraints + pos;
		M_base_coeffs_2nd[dual_var_idx] -= coeff;
	      }
	    for (Index pos = 0; pos < M_data.ll_num_var_with_ub; ++pos)
	      {
		const Index primal_var_idx = M_data.ll_var_with_ub_idxs[pos];
		const Real coeff = M_model_1st.UB(primal_var_idx);
		const Index dual_var_idx = M_data.ll_num_primal_constraints +
		  M_data.ll_num_var_with_lb + pos;
		M_base_coeffs_2nd[dual_var_idx] += coeff;
	      }
	  }
	Real_Vector coeffs = M_base_coeffs_2nd;

	/// - x^T * C^T * lambda == - (Cx)^T * lambda
	/// fetch the 1st solution once instead of one X() call per nonzero
	const Real_Vector x = solution_1st();
	for (Count pos = 0; pos < M_data.C.num_nonzeros(); ++pos)
	  {
	    const Index col_idx = M_data.C.col(pos);
	    const Index row_idx = M_data.C.row(pos);
	    const Real c_ij = M_data.C.value(pos);
	    const Index lambda_idx = row_idx - M_data.ul_num_primal_constraints;
	    coeffs[lambda_idx] -= c_ij * x[col_idx];
	  }

	/// set linear objective of the 2nd padm problem
	M_model_2nd.ObjCoeffs(coeffs);

	// 2. update/set the quadratic objective
	// @todo: this only needs to be done once and can be thus moved to somewhere outside
	// however, it should be done after the initial feasible point for the 2nd PADM is computed
	// otherwise optimizing the 2nd PADM with the quadratic terms already set might
	// result in an unbounded model?!
	if (M_data.Gl.num_nonzeros() > 0)
	  {
	    /// first, remove all quadratic terms
	    M_model_2nd.removeQObj();
	    // second, add -0.5 * mu Gl mu
	    // this does nothing for linear lower levels (with empty Gl)
	    /// construct -0.5 * coefficients
	    Real_Vector Gl_values = M_data.Gl.values();
	    std::transform(Gl_values.begin(), Gl_values.end(), Gl_values.begin(),
			   std::bind(std::multiplies<double>(),
				     std::placeholders::_1,
				     -0.5));
	    /// transform the columns and rows to have dual variable indices
	    Index_Vector Gl_cols(M_data.Gl.num_nonzeros());
	    Index_Vector Gl_rows(M_data.Gl.num_nonzeros());
	    // collect coefficients and vars of G_l*mu
	    // store the idx shift, i.e., to arrive at the idx of dual variables for primal variables.
	    Index idx_shift = M_data.ll_num_primal_constraints + M_data.ll_num_var_with_lb +
	      M_data.ll_num_var_with_ub;
	    for (Count pos=0; pos < M_data.Gl.num_nonzeros(); ++pos)
	      {
		Gl_cols[pos] = M_map_Gl_index_to_Gl_unique_pos[M_data.Gl.col(pos)] + idx_shift;
		ensure(Gl_cols[pos] >= 0);
		ensure(Gl_cols[pos] < M_model_2nd.NumVars());
		Gl_rows[pos] = M_map_Gl_index_to_Gl_unique_pos[M_data.Gl.row(pos)] + idx_shift;
		ensure(Gl_rows[pos] >= 0);
		ensure(Gl_rows[pos] < M_model_2nd.NumVars());
	      }
	    M_model_2nd.addQObjCoeffs(Gl_rows, Gl_cols, Gl_values);
	  }
	M_model_2nd.update();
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
	M_model_1st.Param(util::Solver_Int_Param::LP_METHOD, IntValue(1), false);
	M_model_2nd.Param(util::Solver_Int_Param::LP_METHOD, IntValue(1), false);
      }

      /**
       *  @brief  True iff the upper-level objective is linear (no Hu/Gu terms).
       */
      bool
      ul_objective_is_linear() const
      {
	return (M_data.Hu.num_nonzeros() == 0) && (M_data.Gu.num_nonzeros() == 0);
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
	if (!M_has_objective_cut)
	  {
	    // accumulate cu^T x + du^T y into dense coefficients
	    Real_Vector dense_coeffs(M_model_1st.NumVars(), 0);
	    for (Count pos = 0; pos < M_data.cu.num_nonzeros(); ++pos)
	      {
		dense_coeffs[M_data.cu.index(pos)] += M_data.cu.value(pos);
	      }
	    for (Count pos = 0; pos < M_data.du.num_nonzeros(); ++pos)
	      {
		dense_coeffs[M_data.du.index(pos)] += M_data.du.value(pos);
	      }
	    // compress to sparse representation
	    Index_Vector cut_idxs;
	    Real_Vector cut_coeffs;
	    for (Index var_idx = 0; var_idx < Index(dense_coeffs.size()); ++var_idx)
	      {
		if (dense_coeffs[var_idx] != Real(0))
		  {
		    cut_idxs.push_back(var_idx);
		    cut_coeffs.push_back(dense_coeffs[var_idx]);
		  }
	      }
	    M_objective_cut_row = M_model_1st.NumConstrs();
	    M_model_1st.addConstr(cut_coeffs.size(), cut_idxs, cut_coeffs,
				  M_model_1st.less_equal(), rhs, "ul_objective_cut");
	    M_has_objective_cut = true;
	  }
	else
	  {
	    M_model_1st.RHS(M_objective_cut_row, rhs);
	  }
	M_model_1st.update();
      }

      /**
       *  @brief  Evaluate the current strong duality error.
       */
      Real
      eval_strong_duality_error()
      {
	M_strong_duality_error = 0;
	// -0.5 mu * Gl * mu + (b-Cx)^T \lambda + bounds_stuff
	M_strong_duality_error += M_model_2nd.ObjVal();

	// -dl^T y
      	for(Count pos=0; pos < M_data.dl.num_nonzeros(); ++pos)
      	{
      	  M_strong_duality_error -= M_data.dl.value(pos) * M_model_1st.X(M_data.dl.index(pos));
      	}

	// additional stuff if lower level is quadratic
	// if lower level is linear the respective matrices are empty...
	// -0.5 y^T Gl y
	for (Count pos = 0; pos < M_data.Gl.num_nonzeros(); ++pos)
	  {
	    const Real y_l = M_model_1st.X(M_data.Gl.row(pos));
	    const Real y_r = M_model_1st.X(M_data.Gl.col(pos));
	    M_strong_duality_error -= y_l * 0.5 * M_data.Gl.value(pos) * y_r;
	  }
	return M_strong_duality_error;
      }

      void
      eval_lower_level_objective_value()
      {
	M_ll_objective_value = 0;
	// dl^T y
      	for(Count pos=0; pos < M_data.dl.num_nonzeros(); ++pos)
      	{
      	  M_ll_objective_value += M_data.dl.value(pos) * M_model_1st.X(M_data.dl.index(pos));
      	}
	// 0.5 y^T Gl y
	for (Count pos = 0; pos < M_data.Gl.num_nonzeros(); ++pos)
	  {
	    const Real y_l = M_model_1st.X(M_data.Gl.row(pos));
	    const Real y_r = M_model_1st.X(M_data.Gl.col(pos));
	    M_ll_objective_value += y_l * M_data.Gl.value(pos) * y_r;
	  }
      }

      void
      eval_upper_level_objective_value()
      {
	// Null upper level value
	M_ul_objective_value = 0;
	// cu^T x
	for (Count pos=0; pos<M_data.cu.num_nonzeros(); ++pos)
	  {
	    Index var_idx   = M_data.cu.index(pos);
	    Real  coeff     = M_data.cu.value(pos);
	    Real  var_value = M_model_1st.X(var_idx);
	    M_ul_objective_value += coeff*var_value;
	  }
	// du^T y
	for (Count pos=0; pos<M_data.du.num_nonzeros(); ++pos)
	  {
	    Index var_idx   = M_data.du.index(pos);
	    Real coeff     = M_data.du.value(pos);
	    Real var_value = M_model_1st.X(var_idx);
	    M_ul_objective_value += coeff*var_value;
	  }
	// 0.5 * x Hu x
	for (Count pos=0; pos<M_data.Hu.num_nonzeros(); ++pos)
	  {
	    const Real x_l = M_model_1st.X(M_data.Hu.row(pos));
	    const Real x_r = M_model_1st.X(M_data.Hu.col(pos));
	    M_ul_objective_value += 0.5 * x_l * M_data.Hu.value(pos) * x_r;
	  }
	// 0.5 * y Gu y
	for (Count pos=0; pos<M_data.Gu.num_nonzeros(); ++pos)
	  {
	    const Real y_l = M_model_1st.X(M_data.Gu.row(pos));
	    const Real y_r = M_model_1st.X(M_data.Gu.col(pos));
	    M_ul_objective_value += 0.5 * y_l * M_data.Gu.value(pos) * y_r;
	  }
      }

      void
      eval_upper_level_p_objective_value(Real penalty_param)
      {
	M_ul_p_objective_value = M_ul_objective_value + penalty_param * M_strong_duality_error;
      }


      /** @name  Accessor for scalar data. */
      //@{
      const Instance_Data& instance_data() const { return M_data; }
      Count num_qnzs()                     const { return M_model_1st.NumQNZs(); }
      Real ul_objective_value()            const { return M_ul_objective_value; }
      Real ul_p_objective_value()          const { return M_ul_p_objective_value; }
      Real ll_objective_value()            const { return M_ll_objective_value; }
      std::string solver_name()            const { return M_model_1st.version(); }
      //@}


      /**
       *  @brief  Getter for solution variables.
       *
       */
      Real_Vector
      solution_1st()
      {
	if (!M_seeded_1st.empty())
	  {
	    return M_seeded_1st;
	  }
	Real_Vector solution_1st(M_model_1st.NumVars());
	for(Index i = 0; i < M_model_1st.NumVars(); ++i)
	{
	  solution_1st[i] = M_model_1st.X(i);
	}
	return solution_1st;
      }

      Real_Vector
      solution_2nd()
      {
	if (!M_seeded_2nd.empty())
	  {
	    return M_seeded_2nd;
	  }
	Real_Vector solution_2nd(M_model_2nd.NumVars());
	for(Index i = 0; i < M_model_2nd.NumVars(); ++i)
	{
	  solution_2nd[i] = M_model_2nd.X(i);
	}
	return solution_2nd;
      }

      Real_Vector
      solution_1st_and_2nd()
      {
	Real_Vector solution(M_model_1st.NumVars() + M_model_2nd.NumVars());
	for(Index i = 0; i < M_model_1st.NumVars(); ++i)
	{
	  solution[i] = M_model_1st.X(i);
	}
	for(Index i = 0; i < M_model_2nd.NumVars(); ++i)
	{
	  Dimension shift = M_model_1st.NumVars();
	  solution[shift + i] = M_model_2nd.X(i);
	}
	return solution;
      }

    private:

      /**
       *  @brief  Build the 1st model.
       */
      void
      M_build_1st()
      {
	// build the first PADM models
	Model_Builder::hpr(M_model_1st, M_data);
	/// relax integer/binary to continuous if requested
	M_relax_integer_vars();
	/// require that model matches needed properties for the theory to work
	require(Model_Sanity_Checker::sizes_are_sane(M_model_1st,
						     M_data));
	require(Model_Sanity_Checker::constraints_all_linear(M_model_1st));
	require(Model_Sanity_Checker::constraints_all_linear(M_model_2nd));
	require(Model_Sanity_Checker::inequalities_have_correct_sense(M_model_1st,
								      M_data.ul_num_primal_constraints,
								      M_data.ll_num_primal_constraints));
	require(Model_Sanity_Checker::ll_vars_all_continuous(M_model_1st,
							     M_data.ul_num_primal_vars,
							     M_data.ll_num_primal_vars));
      }

      /**
       *  @brief  Relax integer/binary primal variables to continuous according to M_relaxation_mode.
       *          MIP_LP: lower level only; LP_LP: both levels.
       */
      void
      M_relax_integer_vars()
      {
	if (M_relaxation_mode == RelaxationMode::NONE)
	  return;
	const Index ul = M_data.ul_num_primal_vars;
	const Index ll = M_data.ll_num_primal_vars;
	Index start = (M_relaxation_mode == RelaxationMode::LP_LP) ? Index(0) : ul;
	const Index end = ul + ll;
	for (Index var_idx = start; var_idx < end; ++var_idx)
	  {
	    const char vtype = M_model_1st.VType(var_idx);
	    if (vtype == M_model_1st.integer() || vtype == M_model_1st.binary())
	      M_model_1st.VType(var_idx, M_model_1st.continuous());
	  }
      }
	/**
       *  @brief  Build the 2nd model without objective.
       */
      void
      M_build_2nd()
      {
	Model_Builder::dual_lower_level_native(M_model_2nd, M_data, Index(0));
	/// delete objective of the 2nd padm problem
	Real_Vector coeffs(M_model_2nd.NumVars(), 0);
	M_model_2nd.ObjCoeffs(coeffs);
	if (M_data.Gl.num_nonzeros() > 0)
	  {
	    M_model_2nd.removeQObj();
	  }

      } // M_build_2nd


      /** @name  Filenames and Gurobi models init. */
      //@{
      Model_Interface M_model_1st;
      Model_Interface M_model_2nd;
      Instance_Data M_data;
      Index_Vector M_map_Gl_index_to_Gl_unique_pos;
      RelaxationMode M_relaxation_mode;
      bool M_has_objective_cut;  //< Whether the objective cut row exists in the 1st model
      Index M_objective_cut_row; //< Row index of the objective cut in the 1st model
      Real_Vector M_base_coeffs_1st; //< Invariant objective part of the 1st model (cu, du)
      Real_Vector M_base_coeffs_2nd; //< Invariant objective part of the 2nd model (b, bounds)
      Real_Vector M_seeded_2nd;      //< Warm-start 2nd-block solution (until first solve_2nd)
      Real_Vector M_seeded_1st;      //< Warm-start 1st-block solution (until first solve_1st)
      bool M_models_built = false;    //< build_models() already ran (persistent reuse)
      bool M_ipm_pending_1st = false; //< Solve the 1st model's first solve by barrier
      bool M_ipm_pending_2nd = false; //< Solve the 2nd model's first solve by barrier
      bool M_tr_active = false;       //< Trust region currently applied to the 1st model
      Real_Vector M_tr_orig_lb;       //< Original x bounds (saved on first set_trust_region)
      Real_Vector M_tr_orig_ub;
      bool M_pat_active = false;      //< Incumbent pattern currently fixed into the models
      std::vector<Sparse_Vector> M_pat_rows; //< Merged C+D lower-level rows (built once)
      Real_Vector M_pat_b;            //< Dense lower-level rhs (built once)
      std::vector<std::pair<Index, char>> M_pat_row_sense; //< Rows set to '=' (orig sense)
      std::vector<std::pair<Index, Real>> M_pat_col1_lb;   //< 1st-model lb fixes (orig lb)
      std::vector<std::pair<Index, Real>> M_pat_col1_ub;   //< 1st-model ub fixes (orig ub)
      std::vector<std::pair<Index, Real>> M_pat_col2_ub;   //< 2nd-model dual ub fixes (orig ub)
      //@}

      /** @name  Scalar algorithmic data. */
      //@{
      //@todo: move this to the padm_heuristic.cct! This is algorithmic data
      Real M_strong_duality_error; //< Dual - primal objecitve of the lower level
      Real M_ul_objective_value;   //< Objective function value of the upper level
      Real M_ul_p_objective_value; //< Penalty objective function (of the 1st PADM)
      Real M_ll_objective_value;   //< Objective function value of the lower level
      //@}

    }; // class MPS_AUX_PADM_Problem
  } // namespace padm_heuristics
} // namespace bilevel_solver

#endif // PADM_HEURISTIC_MPS_AUX_PROBLEM_CCT

// Local Variables:
// mode:C++
// End:
