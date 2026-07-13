// -----------------------------------------------------------------------------
/// @file
/// @brief  Model Builder Methods for MIQP-QP bilevel problem.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
/// @author  Fränk Plein
// -----------------------------------------------------------------------------

#ifndef UTIL_MODEL_BUILDER_CCT
#define UTIL_MODEL_BUILDER_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <algorithm>  // std::min;
#include <functional>
#include <map>
#include <cmath> // log2; floor; pow
#include <string>
#include <set>
#include <vector>

#include <bilevel/data/pbc.hpp>
#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/sparse_matrix.hpp>
#include <bilevel/data/sparse_vector.hpp>
#include <bilevel/data/variable_vector.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace util
  {

    /**
     * @brief  Static model builder class.
     */
    class Model_Builder
    {

    public:

      /** @name  Type definitions. */
      //@{
      using Self  = Model_Builder;
      using Real      = double;
      using IntValue  = int;
      using Dimension = int;
      using Count     = int;
      using Index     = int;

      using Real_Vector   = std::vector<double>;
      using Index_Vector  = std::vector<int>;
      using Count_Vector  = std::vector<int>;
      using Char_Vector   = std::vector<char>;
      using String_Vector = std::vector<std::string>;

      using Instance_Data   = highs::bilevel::util::Instance_Data<double, int, int>;
      using Variable_Vector = highs::bilevel::util::Variable_Vector<double, int, int>;
      using Sparse_Matrix   = highs::bilevel::util::Sparse_Matrix<double, int, int>;
      using Sparse_Vector   = highs::bilevel::util::Sparse_Vector<double, int, int>;
      //@}

      /**
       *  @brief Delete empty constructor.
       */
      Model_Builder() = delete;

      /**
       *  @brief Build HPR.
       *  @param  model   The Gurobi object to which the model is added.
       *  @param  data    The instance data.
       */
      void
      static
      hpr(Highs& model, const Instance_Data& data)
      {
        // add all primal variables x, y; they are already ordered: first upper, then lower
        M_variables(model, data.primal_vars);

        // add all primal constraints; they are already ordered: first upper, then lower
        /// Ax + By >= a
        M_constraints(model, data.A, data.B, data.a, data.constraint_sense, "upper_");

        // some sanity checks
        ::highs::bilevel::util::hgs_update(model);
        require(::highs::bilevel::util::hgs_num_vars(model) == data.num_primal_vars);
        require(::highs::bilevel::util::hgs_num_constrs(model) == data.ul_num_primal_constraints);

        /// Cx_I + Dy <= b
        M_constraints(model, data.C, data.D, data.b, data.constraint_sense, "lower_");

        // add upper level objective
        /// c_u^T x + d_u^T y
        M_linear_objective(model, data.cu, data.du);

        /// 0.5 * x^T H_u x + 0.5 * y^T G_u y
	if (data.Hu.num_nonzeros()>0 || data.Gu.num_nonzeros()>0)
	  {
	    M_quadratic_objective(model, data.Hu, data.Gu);
	  }

	::highs::bilevel::util::hgs_update(model);

        // some more sanity checks
        require(::highs::bilevel::util::hgs_num_constrs(model) - data.ul_num_primal_constraints == data.ll_num_primal_constraints);
        require(::highs::bilevel::util::hgs_num_constrs(model) == data.num_primal_constraints);

      }


      /**
       *  @brief Build primal upper level.
       *  @param  model   The Gurobi object to which the model is added.
       *  @param  data    The instance data.
       */
      void
      static
      upper_level(Highs& upper_level_model, const Instance_Data& data)
      {
        // add all primal variables x, y; they are already ordered: first upper, then lower
        M_variables(upper_level_model, data.primal_vars);

        // add all primal upper level constraints
        /// Ax + By >= a
        M_constraints(upper_level_model, data.A, data.B, data.a,
                      data.constraint_sense,
                      "upper_");

        // add upper level objective
        /// c_u^T x + d_u^T y
        M_linear_objective(upper_level_model, data.cu, data.du);
        /// 0.5 * x^T H_u x + 0.5 * y^T G_u y
        M_quadratic_objective(upper_level_model, data.Hu, data.Gu);

        ::highs::bilevel::util::hgs_update(upper_level_model);
        require(::highs::bilevel::util::hgs_num_constrs(upper_level_model) == data.ul_num_primal_constraints);

      } // upper_level


      /**
       *  @brief Build primal lower level.
       *  @param  model   The Gurobi object to which the model is added.
       *  @param  data    The instance data.
       */
      void
      static
      lower_level(Highs& lower_level_model, const Instance_Data& data)
      {
        // add all primal variables x, y; they are already ordered: first upper, then lower
        M_variables(lower_level_model, data.primal_vars);

        // add all primal lower level constraints
        /// Cx_I + Dy <= b
        M_constraints(lower_level_model, data.C, data.D, data.b,
                      data.constraint_sense,
                      "lower_");

        // add lower level objective
        /// d_l^T y
        Sparse_Vector empty_cl;
        M_linear_objective(lower_level_model, empty_cl, data.dl);

	if( data.Hl.num_nonzeros()>0 || data.Gl.num_nonzeros()>0)
	  {
	    /// 0.5 * x^T H_l x + 0.5 * y^T G_l y
	    M_quadratic_objective(lower_level_model, data.Hl, data.Gl);
	  }

        // set lower level to maximization
        ::highs::bilevel::util::hgs_model_sense(lower_level_model, ::highs::bilevel::util::hgs_maximize());

        ::highs::bilevel::util::hgs_update(lower_level_model);
        require(::highs::bilevel::util::hgs_num_constrs(lower_level_model) == data.ll_num_primal_constraints);

      } // lower_level


      /**
       *  @brief Build dual lower level.
       *  @param  model               The Gurobi object to which the model is added.
       *  @param  data                The instance data.
       *  @param  first_dual_var_idx  The first dual variable index.
       */
      void
      static
      dual_lower_level(Highs& model,
                       const Instance_Data& data,
                       Index first_dual_var_idx)
      {
        // add dual variables for all lower level constraints
        M_ll_dual_variables_for_primal_constraints(model, data);

        // add dual variables for primal variable bounds
        M_ll_dual_variables_for_primal_var_bounds(model, data);

        // By interpreting mu = -y the dual lower level constraints are
        // exactly the stationarity constraints of the lower level
        // this avoids using additional dual variables mu
        M_ll_stationarity_constraints(model, data, first_dual_var_idx);

        ::highs::bilevel::util::hgs_update(model);

      }


      /**
       *  @brief Build dual lower level without assuming y = -mu.
       *  @param  model               The Gurobi object to which the model is added.
       *  @param  data                The instance data.
       *  @param  first_dual_var_idx  The first dual variable index.
       */
      void
      static
      dual_lower_level_native(Highs& model,
                              Instance_Data& data,
                              Index first_dual_var_idx)
      {
        // add dual variables for all lower level constraints
        M_ll_dual_variables_for_primal_constraints(model, data);

        // add dual variables for primal variable bounds
        M_ll_dual_variables_for_primal_var_bounds(model, data);

        // add dual variables for quadratic terms
        M_ll_dual_variables_for_quadratic_terms(model, data);

	// add all lower-level dual constraints to the second model:
	// Gl mu + D^T lambda = dl
	M_ll_dual_constraints(model, data, first_dual_var_idx);

        ::highs::bilevel::util::hgs_update(model);

      }


      /**
       *  @brief Adds KKT complementarity conditions for the lower level.
       *  @param  model                    The gurobi model that is edited.
       *  @param  data                     The instance data.
       *  @param  first_dual_var_idx       The index of the first dual variable.
       *  @param  first_compl_bin_var_idx  The index of the first compl. binary indicator variable.
       *  @param  big_m                    The bigM value that is used for the linearization.
       */
      static
      void
      lower_level_kkt_complementarity(Highs& model,
                                      const Instance_Data& data,
                                      Index first_dual_var_idx,
                                      Index first_compl_bin_var_idx,
                                      Real big_m)
      {
        // add the indicator binaries
        M_ll_kkt_complementarity_binaries(model, data);

        // add all constraints
        M_ll_kkt_complementarity_constraints(model,
                                             data,
                                             first_dual_var_idx,
                                             first_compl_bin_var_idx,
                                             big_m);
	::highs::bilevel::util::hgs_update(model);
      }

      /**
       *  @brief  Add the nonconvex strong duality inequality of the lower level.
       *  @param  model     The gurobi model that is edited.
       *  @param  data      The instance data.
       */
      static
      void
      lower_level_strong_duality_inequality_nonconvex(Highs& model,
						      Instance_Data& data,
						      Index first_dual_var_idx,
						      Real rhs_epsilon=0.0)
      {
	// fill vectors for gurobi input
	Sparse_Vector linear_cut_coeffs;

	// d^T y
	for (Count pos = 0; pos < data.dl.num_nonzeros(); ++pos)
	  {
	    Index var_idx = data.dl.index(pos);
	    Real value    = data.dl.value(pos);
	    linear_cut_coeffs.add_entry(var_idx, value);
	  }

	// -b^T * \lambda
	for (Count pos = 0; pos < data.b.num_nonzeros(); pos++)
	  {
	    Index idx = first_dual_var_idx + data.b.index(pos) - data.ul_num_primal_constraints;
	    Real coeff = -data.b.value(pos); // -b
	    linear_cut_coeffs.add_entry(idx, coeff);
	  }

	// y.lb^T * lambda_lower
	for (Index ll_var_with_lb_count = 0;
	     ll_var_with_lb_count < data.ll_num_var_with_lb;
	     ++ll_var_with_lb_count)
	  {
	    Index primal_var_idx = data.ll_var_with_lb_idxs[ll_var_with_lb_count];
	    Index dual_var_idx = first_dual_var_idx + data.ll_num_primal_constraints +
	      ll_var_with_lb_count;
	    Real coeff = ::highs::bilevel::util::hgs_lb(model, primal_var_idx);
	    if (coeff != 0.0)
	      {
		linear_cut_coeffs.add_entry(dual_var_idx, coeff);
	      }
	  }
	// - y.ub^T * lambda_upper
	for (Index ll_var_with_ub_count = 0;
	     ll_var_with_ub_count < data.ll_num_var_with_ub;
	     ++ll_var_with_ub_count)
	  {
	    Index primal_var_idx = data.ll_var_with_ub_idxs[ll_var_with_ub_count];
	    Index dual_var_idx = first_dual_var_idx + data.ll_num_primal_constraints +
	      data.ll_num_var_with_lb + ll_var_with_ub_count;
	    Real coeff = -::highs::bilevel::util::hgs_ub(model, primal_var_idx);
	    if (coeff != 0.0)
	      {
		linear_cut_coeffs.add_entry(dual_var_idx, coeff);
	      }
	  }

	// quadratic terms for y
	Count num_qnz = data.Gl.num_nonzeros();
	Index_Vector q_row_var_idxs = data.Gl.rows();
	Index_Vector q_col_var_idxs = data.Gl.cols();
	Real_Vector q_coeffs = data.Gl.values();


      	// also add quadratic terms for x_L^T * C^T * lambda
      	for (Count pos = 0; pos < data.C.num_nonzeros(); ++pos)
      	  {
      	    // C^T -> change column and row
      	    const Index col_idx = data.C.row(pos);
      	    const Real c_ij = data.C.value(pos);
      	    const Index x_idx = data.C.col(pos);
      	    const Index lambda_idx = first_dual_var_idx + col_idx - data.ul_num_primal_constraints;
	    num_qnz += 1;
	    q_row_var_idxs.push_back(x_idx);
	    q_col_var_idxs.push_back(lambda_idx);
	    q_coeffs.push_back(c_ij);
      	  }

	// add quadratic terms
	::highs::bilevel::util::hgs_add_qconstr(model, linear_cut_coeffs.num_nonzeros(),
			 linear_cut_coeffs.indices(),
			 linear_cut_coeffs.values(),
			 num_qnz, q_row_var_idxs, q_col_var_idxs, q_coeffs,
			 ::highs::bilevel::util::hgs_greater_equal(), Real(0) - rhs_epsilon, "strong_duality_inequality");

	::highs::bilevel::util::hgs_update(model);
      }  // lower_level_strong_duality_inequality_nonconvex


      /**
       *  @brief  Add the strong duality inequality of the lower level in primal form.
       *  @param  model     The gurobi model that is edited.
       *  @param  data      The instance data.
       */
      static
      void
      lower_level_strong_duality_inequality(Highs& model,
                                            const Instance_Data& data,
                                            Index first_dual_var_idx,
                                            Index first_aux_cont_var_idx,
                                            Real rhs_epsilon=0.0)
      {
	// fill vectors for gurobi input
	Sparse_Vector linear_cut_coeffs;

	// d^T y
	for (Count pos = 0; pos < data.dl.num_nonzeros(); ++pos)
	  {
	    Index var_idx = data.dl.index(pos);
	    Real value    = data.dl.value(pos);
	    linear_cut_coeffs.add_entry(var_idx, value);
	  }

	// -b^T * \lambda
	for (Count pos = 0; pos < data.b.num_nonzeros(); pos++)
	  {
	    Index idx = first_dual_var_idx + data.b.index(pos) - data.ul_num_primal_constraints;
	    Real coeff = -data.b.value(pos); // -b
	    linear_cut_coeffs.add_entry(idx, coeff);
	  }

	// linearization term: 2^(r-1) * w_jr
	Count aux_cont_var_count = 0;
	for (Index linking_var_idx : data.linking_vars_idxs)
	  {
	    for (Count r = 1;
		 r <= num_required_binaries(model, linking_var_idx);
		 ++r)
	      {
		Real coeff = pow(2, r-1);
		Index aux_cont_var_idx = first_aux_cont_var_idx + aux_cont_var_count;
		linear_cut_coeffs.add_entry(aux_cont_var_idx, coeff);
		++aux_cont_var_count;
	      }
	  }

	// y.lb^T * lambda_lower
	for (Index ll_var_with_lb_count = 0;
	     ll_var_with_lb_count < data.ll_num_var_with_lb;
	     ++ll_var_with_lb_count)
	  {
	    Index primal_var_idx = data.ll_var_with_lb_idxs[ll_var_with_lb_count];
	    Index dual_var_idx = first_dual_var_idx + data.ll_num_primal_constraints +
	      ll_var_with_lb_count;
	    Real coeff = ::highs::bilevel::util::hgs_lb(model, primal_var_idx);
	    if (coeff != 0.0)
	      {
		linear_cut_coeffs.add_entry(dual_var_idx, coeff);
	      }
	  }
	// - y.ub^T * lambda_upper
	for (Index ll_var_with_ub_count = 0;
	     ll_var_with_ub_count < data.ll_num_var_with_ub;
	     ++ll_var_with_ub_count)
	  {
	    Index primal_var_idx = data.ll_var_with_ub_idxs[ll_var_with_ub_count];
	    Index dual_var_idx = first_dual_var_idx + data.ll_num_primal_constraints +
	      data.ll_num_var_with_lb + ll_var_with_ub_count;
	    Real coeff = -::highs::bilevel::util::hgs_ub(model, primal_var_idx);
	    if (coeff != 0.0)
	      {
		linear_cut_coeffs.add_entry(dual_var_idx, coeff);
	      }
	  }

	// quadratic term
	Count num_qnz = data.Gl.num_nonzeros();
	Index_Vector q_row_var_idxs = data.Gl.rows();
	Index_Vector q_col_var_idxs = data.Gl.cols();
	Real_Vector q_coeffs = data.Gl.values();

	::highs::bilevel::util::hgs_add_qconstr(model, linear_cut_coeffs.num_nonzeros(),
			 linear_cut_coeffs.indices(),
			 linear_cut_coeffs.values(),
			 num_qnz, q_row_var_idxs, q_col_var_idxs, q_coeffs,
			 ::highs::bilevel::util::hgs_greater_equal(), Real(0) - rhs_epsilon, "strong_duality_inequality");

	::highs::bilevel::util::hgs_update(model);
      }  // lower_level_strong_duality_inequality


      /**
       *  @brief  Build linearization of integer linking variables and dual lower level variables.
       *  @param  model                         The Gurobi object to which the model is added.
       *  @param  data                          The instance data.
       *  @param  first_dual_var_idx            The first dual variable index.
       *  @param  first_binary_linking_var_idx  The first binary linking variable index.
       *  @param  first_aux_cont_var_idx        The first auxiliary continuous variable index.
       *  @param  big_m                         The bigM value used for the linearization.
       */
      static
      void
      int_link_dual_lower_level_var_linearization(Highs& model,
                                                  Instance_Data& data,
                                                  Index first_dual_var_idx,
                                                  Index first_binary_linking_var_idx,
                                                  Index& first_aux_cont_var_idx,
                                                  Real big_m)
      {
        M_binary_linking_variables_and_constraints(model, data.linking_vars_idxs);
        ::highs::bilevel::util::hgs_update(model);

        first_aux_cont_var_idx = ::highs::bilevel::util::hgs_num_vars(model);
        M_linearization_binary_cont_products(model,
                                             data,
                                             first_dual_var_idx,
                                             first_binary_linking_var_idx,
                                             big_m);
        ::highs::bilevel::util::hgs_update(model);
      }  // int_link_dual_lower_level_var_linearization


      /**
       *  @brief  Adds linear parts of sd cut as constraint.
       *  @param  model                   The gurobi C model.
       *  @param  data                    The primal instance data.
       *  @param  first_dual_var_idx      Index of the first dual variable.
       *  @param  first_aux_cont_var_idx  Index of the first aux cont. variable.
       *  @param  lin_sd_var_idx          Index of the variable repres. the linear part of the sd.
       *
       */
      static
      void
      linear_sd_cut_constraint(Highs& model,
                               const Instance_Data& data,
                               Index first_dual_var_idx,
                               Index first_aux_cont_var_idx,
                               Index& lin_sd_var_idx)
      {
        // add auxiliary variable z
        lin_sd_var_idx = ::highs::bilevel::util::hgs_num_vars(model);
        ::highs::bilevel::util::hgs_add_var(model, -::highs::bilevel::util::hgs_infinity(), ::highs::bilevel::util::hgs_infinity(), 0.0, ::highs::bilevel::util::hgs_continuous(), std::string("lin_sd"));

        // set up indices and values vectors
        Index_Vector indices;
        Real_Vector coeffs;

        // d^T y
        for (Count pos = 0; pos < data.dl.num_nonzeros(); ++pos)
          {
            indices.push_back(data.dl.index(pos));
            coeffs.push_back(data.dl.value(pos));
          }

        // -b^T * \lambda
        for (Count pos = 0; pos < data.b.num_nonzeros(); pos++)
          {
            Index idx = first_dual_var_idx + data.b.index(pos) - data.ul_num_primal_constraints;
            indices.push_back(idx);
            Real coeff = -data.b.value(pos); // -b
            coeffs.push_back(coeff);
          }

        // linearization term: 2^(r-1) * w_jr
        Count aux_cont_var_count = 0;
        for (Index linking_var_idx : data.linking_vars_idxs)
          {
            for (Count r = 1;
                 r <= num_required_binaries(model, linking_var_idx);
                 ++r)
              {
                Real coeff = pow(2, r-1);
                Index aux_cont_var_idx = first_aux_cont_var_idx + aux_cont_var_count;
                coeffs.push_back(coeff);
                indices.push_back(aux_cont_var_idx);
                ++aux_cont_var_count;
              }
          }

        // y.lb^T * lambda_lower - y.ub^T * lambda_upper
        for (Index ll_var_with_lb_count = 0;
             ll_var_with_lb_count < data.ll_num_var_with_lb;
             ++ll_var_with_lb_count)
          {
            Index primal_var_idx = data.ll_var_with_lb_idxs[ll_var_with_lb_count];
            Real coeff = ::highs::bilevel::util::hgs_lb(model, primal_var_idx);
            Index dual_var_idx = first_dual_var_idx + data.ll_num_primal_constraints +
              ll_var_with_lb_count;
            if (coeff != 0.0)
              {
                coeffs.push_back(coeff);
                indices.push_back(dual_var_idx);
              }
          }
        for (Index ll_var_with_ub_count = 0;
             ll_var_with_ub_count < data.ll_num_var_with_ub;
             ++ll_var_with_ub_count)
          {
            Index primal_var_idx = data.ll_var_with_ub_idxs[ll_var_with_ub_count];
            Real coeff = -::highs::bilevel::util::hgs_ub(model, primal_var_idx);
            Index dual_var_idx = first_dual_var_idx + data.ll_num_primal_constraints +
              data.ll_num_var_with_lb + ll_var_with_ub_count;
            if (coeff != 0.0)
              {
                coeffs.push_back(coeff);
                indices.push_back(dual_var_idx);
              }
          }

        // add sd_lin_var
        coeffs.push_back(Real(-1.0));
        indices.push_back(lin_sd_var_idx);

        // add constraint
        ::highs::bilevel::util::hgs_add_constr(model, coeffs.size(), indices, coeffs, ::highs::bilevel::util::hgs_equal(), 0, "lin_sd_constraint");

        // update the model
        ::highs::bilevel::util::hgs_update(model);
      } // linear_sd_cut_constraint


      /**
       *  @brief  Helper function that computes the number of required binary variables.
       *          Needed for the linearization of binary and continuous products.
       *  @param  model   The underlying gurobi model.
       *  @param  var_idx The variable index for which the amount needs to be computed.
       *
       */
      static
      Count
      num_required_binaries(const Highs& model,
                            const Index var_idx)
      {
        Real lb = ::highs::bilevel::util::hgs_lb(model, var_idx);
        Real ub = ::highs::bilevel::util::hgs_ub(model, var_idx);
        // only works for lb >= 0 and ub >= 0
        ensure(lb >= 0);
        ensure(ub >= lb);
        Count num_required_binaries = 1;
        if (ub >= 1)
          {
            num_required_binaries = int(log2(ub)) + 1;
          }

        return num_required_binaries;
      }

    private:
      /**
       *  @brief  Add variables.
       *
       *  @param  model    The Gurobi model to which the constrains should be added
       *  @param  vars     The variable vector that contains lbs, ubs, types, and names
       */
      static
      void
      M_variables(Highs& model,
                  const Variable_Vector& vars)
      {
        ::highs::bilevel::util::hgs_add_vars(model, vars.size(), vars.lbs(), vars.ubs(), vars.types(), vars.names());
        ::highs::bilevel::util::hgs_update(model);
      } // variables(...)


      /**
       *  @brief  Add constraint of the form Ax + By <>= b.
       *
       *  @param  model             The Gurobi model to which the constrains should be added
       *  @param  x_mat             Sparse Matrix A belonging to the upper level variables
       *  @param  y_mat             Sparse Matrix B belonging to the lower level variables
       *  @param  rhs               Sparse Vector of right-hand side
       *  @param  global_constr_idx Global counter for internal bookkeeping
       *  @param  constraint_sense  Char Vector indicating constraint sense
       *  @param  name_pre          String that specifies the constraint name prefix
       */
      static
      void
      M_constraints(Highs& model,
		    const Sparse_Matrix& x_mat,
		    const Sparse_Matrix& y_mat,
		    const Sparse_Vector& rhs,
		    const Char_Vector& constraint_sense,
		    std::string name_pre="")
      {
	Count total_size =  x_mat.num_nonzeros() + y_mat.num_nonzeros();

	// init the global constraint index here once and
	// then count it manually since I do not update
	// the model after every added constraint
	Index global_constr_idx = ::highs::bilevel::util::hgs_num_constrs(model);

	// get all unique row idxs
	// @todo: this can be improved maybe?!
	Index_Vector x_mat_rows = x_mat.rows();
	Index_Vector y_mat_rows = y_mat.rows();
	std::set<Index> row_idxs(x_mat_rows.begin(), x_mat_rows.end());
	std::copy(y_mat_rows.begin(), y_mat_rows.end(),
		  std::inserter( row_idxs, row_idxs.end()));

	// gurobi needs compressed row format
	Index_Vector xy_cols(total_size);
	Real_Vector xy_coeffs(total_size);
	Count_Vector xy_row_begin;
	Real_Vector xy_rhs;
	Char_Vector xy_senses;

	// sizes to track position of all vectors
	Count x_pos = 0;
	Count y_pos = 0;
	Count xy_pos = 0;
	Count rhs_pos = 0;

	// init the name vector
	String_Vector names;

	// loop through all entries of x_mat and y_mat
	for (Index current_row_idx : row_idxs)
	  {

	    // row begin vector
	    xy_row_begin.push_back(xy_pos);

	    // rhs
	    // @todo: this if-else can be avoided when using full vectors
	    // instead of sparse_vectors for rhs
	    // think about it!
	    if (rhs_pos < rhs.num_nonzeros() && rhs.index(rhs_pos) == current_row_idx)
	      {
		xy_rhs.push_back(rhs.value(rhs_pos));
		// rhs.set_row(rhs_pos, global_constr_idx);
		rhs_pos++;
	      }
	    else
	      {
		xy_rhs.push_back(0);
	      }

	    // sense
	    xy_senses.push_back(constraint_sense[current_row_idx]);

	    // vars and coeffs
	    while (x_pos < x_mat.num_nonzeros() && x_mat.row(x_pos) == current_row_idx)
	      {
		// x_mat.set_row(x_pos, global_constr_idx);
		xy_cols[xy_pos] = x_mat.col(x_pos);
		xy_coeffs[xy_pos] = x_mat.value(x_pos);
		xy_pos++;
		x_pos++;
	      }

	    while (y_pos < y_mat.num_nonzeros() && y_mat.row(y_pos) == current_row_idx)
	      {
		// y_mat.set_row(y_pos, global_constr_idx);
		xy_cols[xy_pos] = y_mat.col(y_pos);
		xy_coeffs[xy_pos] = y_mat.value(y_pos);
		xy_pos++;
		y_pos++;
	      }

	    // add name
	    std::string name = name_pre + std::to_string(global_constr_idx);
	    names.push_back(name);

	    // this row is finished
	    ++global_constr_idx;
	  }
	ensure(xy_senses.size() == xy_rhs.size());
	ensure(xy_senses.size() == xy_row_begin.size());
	::highs::bilevel::util::hgs_add_constrs(model, xy_senses.size(), total_size, xy_row_begin, xy_cols,
			 xy_coeffs, xy_senses, xy_rhs, names);

      } // constraints(...)

      /**
       *  @brief  Build linear objective terms for two vectors.
       *          This sets all unset variables to zero.
       *  @param  model      The gurobi model that is edited.
       *  @param  x_coeffs   Sparse Vector of indices and coeffs.
       *  @param  y_coeffs   Sparse Vector of indices and coeffs.
       */
      static
      Real_Vector
      M_linear_objective(Highs& model,
                         const Sparse_Vector& x_coeffs,
                         const Sparse_Vector& y_coeffs)
      {
        Dimension num_vars = ::highs::bilevel::util::hgs_num_vars(model);
        Real_Vector coeffs(num_vars, 0);
        for (Count pos = 0; pos < x_coeffs.num_nonzeros(); pos++)
          {
            Index var_idx = x_coeffs.index(pos);
            Real coeff    = x_coeffs.value(pos);
            coeffs[var_idx] = coeff;
          }
        for (Count pos = 0; pos < y_coeffs.num_nonzeros(); pos++)
          {
            Index var_idx = y_coeffs.index(pos);
            Real coeff    = y_coeffs.value(pos);
            coeffs[var_idx] = coeff;
          }
        ::highs::bilevel::util::hgs_obj_coeffs(model, coeffs);
        return coeffs;
      } // linear_objective

      /**
       *  @brief  Build linear objective terms for given sparse vector.
       *          This sets all unset indices to zero.
       *  @param  model      The gurobi model that is edited.
       *  @param  x_coeffs   Sparse Vector of indices and coeffs.
       */
      static
      Real_Vector
      M_linear_objective(Highs& model,
                         const Sparse_Vector& x_coeffs)
      {
        const Dimension num_vars = ::highs::bilevel::util::hgs_num_vars(model);
        Real_Vector coeffs(num_vars, 0);
        for (Count pos = 0; pos < x_coeffs.num_nonzeros(); ++pos)
          {
            Index var_idx = x_coeffs.index(pos);
            Real coeff = x_coeffs.value(pos);
            coeffs[var_idx] = coeff;
          }
        ::highs::bilevel::util::hgs_obj_coeffs(model, coeffs);
        return coeffs;
      } // linear_objective


      /**
       *  @brief  (Re-)Set quadratic objective.
       *  @param  model  The model that is edited.
       *  @param  x_mat  First sparse matrix that is added: 0.5 x * x_mat * x.
       *  @param  y_mat  Second sparse matrix that is added: 0.5 y * y_mat * y.
       */
      static
      void
      M_quadratic_objective(Highs& model,
                            const Sparse_Matrix& x_mat,
                            const Sparse_Matrix& y_mat)
      {
	// @TK here you create the 1/2 quadratic objective,
	// somehow CPLEX claims to do this internally
	// see, e.g. CPXXcopyquad documentation

        // first, delete quadratic objective
        ::highs::bilevel::util::hgs_remove_qobj(model);
        // build 0.5 * Matrix
        Real_Vector x_values = x_mat.values();
        std::transform(x_values.begin(), x_values.end(), x_values.begin(),
                       std::bind(std::multiplies<Real>(),std::placeholders::_1, 0.5));
        Real_Vector y_values = y_mat.values();
        std::transform(y_values.begin(), y_values.end(), y_values.begin(),
                       std::bind(std::multiplies<Real>(),std::placeholders::_1, 0.5));

        // add terms
        ::highs::bilevel::util::hgs_add_qobj_coeffs(model, x_mat.rows(), x_mat.cols(), x_values);
        ::highs::bilevel::util::hgs_add_qobj_coeffs(model, y_mat.rows(), y_mat.cols(), y_values);
      }


      /**
       *  @brief  Build all lower level dual variables for primal lower level constraints
       *  @param  model  The model to which the variables are added to.
       *  @param  data   The primal model data
       */
      static
      void
      M_ll_dual_variables_for_primal_constraints(Highs& model,
                                                 const Instance_Data& data)
      {
        for (Dimension row_idx = data.ul_num_primal_constraints;
             row_idx < data.ul_num_primal_constraints + data.ll_num_primal_constraints;
             ++row_idx)
          {
            char constr_sense = data.constraint_sense[row_idx];
            std::string var_name = std::string("lambda_") + std::to_string(row_idx);
            if (constr_sense == ::highs::bilevel::util::hgs_less_equal())
              {
                ::highs::bilevel::util::hgs_add_var(model, 0.0, ::highs::bilevel::util::hgs_infinity(), 0.0, ::highs::bilevel::util::hgs_continuous(), var_name);
              }
            else
              {
                ensure(constr_sense == ::highs::bilevel::util::hgs_equal());
                ::highs::bilevel::util::hgs_add_var(model, -::highs::bilevel::util::hgs_infinity(), ::highs::bilevel::util::hgs_infinity(), 0.0, ::highs::bilevel::util::hgs_continuous(), var_name);
              }
          }
      } // ll_dual_variables_for_primal_constraints


      /**
       *  @brief  Build the lower level dual variables corresponding to primal variable bounds.
       *
       *  @param  model   The model to which the variables are added to.
       *  @param  data    The primal model data.
       */
      static
      void
      M_ll_dual_variables_for_primal_var_bounds(Highs& model,
                                                const Instance_Data& data)
      {
        for (Index var_idx : data.ll_var_with_lb_idxs)
          {
            std::string primal_var_name = data.primal_vars.name(var_idx);
            std::string var_name = std::string("lambda_lb_") + primal_var_name;
            ::highs::bilevel::util::hgs_add_var(model, 0.0, ::highs::bilevel::util::hgs_infinity(), 0.0, ::highs::bilevel::util::hgs_continuous(), var_name);
          }
        for (Index var_idx : data.ll_var_with_ub_idxs)
          {
            std::string primal_var_name = data.primal_vars.name(var_idx);
            std::string var_name = std::string("lambda_ub_") + primal_var_name;
            ::highs::bilevel::util::hgs_add_var(model, 0.0, ::highs::bilevel::util::hgs_infinity(), 0.0, ::highs::bilevel::util::hgs_continuous(), var_name);
          }
      } // ll_dual_variables_for_primal_var_bounds


      /**
       *  @brief Add dual variables mu needed in case the lower level is quadratic.
       *         Usually, the interpretation mu = -y holds.
       *         Mu variables occur in the dual constraint Gl*mu + D^T lambda = dl.
       *  @param model  The gurobi c model to add the vars to.
       *  @param data   The primal instance data.
       */
      static
      void
      M_ll_dual_variables_for_quadratic_terms(Highs& model,
                                              Instance_Data& data)
      {
        for (Index ll_primal_var_idx : data.Gl.unique_indices())
          {
            std::string var_name = std::string("mu_for_") + std::to_string(ll_primal_var_idx);
            Real lb = -data.primal_vars.ub(ll_primal_var_idx);
            Real ub = -data.primal_vars.lb(ll_primal_var_idx);
            ::highs::bilevel::util::hgs_add_var(model, lb, ub, 0.0, ::highs::bilevel::util::hgs_continuous(), var_name);
          }
      }


      /**
       *  @brief  Build dual constraints Gl*mu + D^T lambda = dl
       *          This assumes that we first added mu, then lambda, then lambda_bounds
       *  @param  model               The gurobi C model.
       *  @param  data                The primal instance data.
       *  @param  first_dual_var_idx  The first dual variable index.
       */
      static
      void
      M_ll_dual_constraints(Highs& model,
                            Instance_Data& data,
                            Index first_dual_var_idx)
      {
	// init helper maps to get row format
	std::map<Index, Index_Vector> row_to_vars_map;
	std::map<Index, Real_Vector> row_to_coeffs_map;

	// collect coefficients and vars of G_l*mu
	// first do some mapping...@todo: think about if you can do that better
	// the problem is that you don't know which variables are in G_unique_indices and
	// in particular you do not know, which are not...
	Index_Vector map_Gl_index_to_Gl_unique_pos(data.num_primal_vars);
	Count Gl_unique_pos = 0;
	for (Index global_var_idx : data.Gl.unique_indices())
	  {
	    map_Gl_index_to_Gl_unique_pos[global_var_idx] = Gl_unique_pos;
	    ++Gl_unique_pos;
	  }
	for (Count pos = 0; pos < data.Gl.num_nonzeros(); ++pos)
	  {
	    // get the correct index of the dual variable mu
	    Index dual_var_idx = first_dual_var_idx // starting point
	      + data.ll_num_primal_constraints // plus dual vars for ll constraints
	      + data.ll_num_var_with_lb
	      + data.ll_num_var_with_ub // dual_vars for bounds
	      + map_Gl_index_to_Gl_unique_pos[data.Gl.col(pos)];
	    row_to_vars_map[data.Gl.row(pos)].push_back(dual_var_idx);
	    row_to_coeffs_map[data.Gl.row(pos)].push_back(data.Gl.value(pos));
	  }

	// collect coefficients and vars of D^T * lambda
	for (Count pos = 0; pos < data.D.num_nonzeros(); ++pos)
	  {
	    Index lambda_idx = first_dual_var_idx + data.D.row(pos) - data.ul_num_primal_constraints;
	    row_to_vars_map[data.D.col(pos)].push_back(lambda_idx);
	    row_to_coeffs_map[data.D.col(pos)].push_back(data.D.value(pos));
	  }

	// add dual vars for primal variable bounds
	for (Index var_count = 0;
	     var_count < data.ll_num_var_with_lb;
	     ++var_count)
	  {
	    Index primal_var_idx = data.ll_var_with_lb_idxs[var_count];
	    Index dual_var_idx = first_dual_var_idx + data.ll_num_primal_constraints + var_count;
	    row_to_coeffs_map[primal_var_idx].push_back(-1);
	    row_to_vars_map[primal_var_idx].push_back(dual_var_idx);
	  }
	for (Index var_count = 0;
	     var_count < data.ll_num_var_with_ub;
	     ++var_count)
	  {
	    Index primal_var_idx = data.ll_var_with_ub_idxs[var_count];
	    Index dual_var_idx = first_dual_var_idx + data.ll_num_primal_constraints +
	      data.ll_num_var_with_lb + var_count;
	    row_to_coeffs_map[primal_var_idx].push_back(1);
	    row_to_vars_map[primal_var_idx].push_back(dual_var_idx);
	  }

	// build rhs vector
	Real_Vector rhs_vector(data.ll_num_primal_vars, 0);
	for (Count pos = 0; pos < data.dl.num_nonzeros(); ++pos)
	  {
	    Index var_idx = data.dl.index(pos);
	    rhs_vector[var_idx - data.ul_num_primal_vars] += data.dl.value(pos);
	  }

	// add a dual constraint for every primal var
	for (Index ll_primal_var_idx = data.ul_num_primal_vars;
	     ll_primal_var_idx < data.num_primal_vars;
	     ++ll_primal_var_idx)
	  {
	    // extract specific constraint
	    Real_Vector coeffs = row_to_coeffs_map[ll_primal_var_idx];
	    Index_Vector vars = row_to_vars_map[ll_primal_var_idx];
	    Count numnz = coeffs.size();
	    Real rhs = rhs_vector[ll_primal_var_idx - data.ul_num_primal_vars];
	    std::string name = "stationarity_constr_for_var_" + std::to_string(ll_primal_var_idx);
	    ::highs::bilevel::util::hgs_add_constr(model, numnz, vars, coeffs, ::highs::bilevel::util::hgs_equal(), rhs, name);
	  }

      } // ll_dual_constraints


      /**
       *  @brief  Build the lower level stationarity constraints Gl * y - D^T lambda = -dl.
       *  @param  model               The gurobi C model.
       *  @param  data                The primal instance data.
       *  @param  first_dual_var_idx  The first dual variable index.
       */
      static
      void
      M_ll_stationarity_constraints(Highs& model,
                                    const Instance_Data& data,
                                    Index first_dual_var_idx)
      {
	// init helper maps to get row format
	std::map<Index, Index_Vector> row_to_vars_map;
	std::map<Index, Real_Vector> row_to_coeffs_map;

	// collect coefficients and vars of G_l*y
	for (Count pos = 0; pos < data.Gl.num_nonzeros(); ++pos)
	  {
	    row_to_vars_map[data.Gl.row(pos)].push_back(data.Gl.col(pos));
	    row_to_coeffs_map[data.Gl.row(pos)].push_back(data.Gl.value(pos));
	  }

	// collect coefficients and vars of D^T * lambda
	for (Count pos = 0; pos < data.D.num_nonzeros(); ++pos)
	  {
	    Index lambda_idx = first_dual_var_idx + data.D.row(pos) -
	      data.ul_num_primal_constraints;
	    row_to_vars_map[data.D.col(pos)].push_back(lambda_idx);
	    row_to_coeffs_map[data.D.col(pos)].push_back(-data.D.value(pos));
	  }

	// add dual vars for primal variable bounds
	for (Index ll_var_with_lb_count = 0;
	     ll_var_with_lb_count < data.ll_num_var_with_lb;
	     ++ll_var_with_lb_count)
	  {
	    Index primal_var_idx = data.ll_var_with_lb_idxs[ll_var_with_lb_count];
	    Index dual_var_idx = first_dual_var_idx + data.ll_num_primal_constraints +
	      ll_var_with_lb_count;
	    row_to_vars_map[primal_var_idx].push_back(dual_var_idx);
	    row_to_coeffs_map[primal_var_idx].push_back(1);
	  }
	for (Index ll_var_with_ub_count = 0;
	     ll_var_with_ub_count < data.ll_num_var_with_ub;
	     ++ll_var_with_ub_count)
	  {
	    Index primal_var_idx = data.ll_var_with_ub_idxs[ll_var_with_ub_count];
	    Index dual_var_idx = first_dual_var_idx + data.ll_num_primal_constraints +
	      data.ll_num_var_with_lb + ll_var_with_ub_count;
	    row_to_vars_map[primal_var_idx].push_back(dual_var_idx);
	    row_to_coeffs_map[primal_var_idx].push_back(-1);
	  }

	// build rhs vector
	Real_Vector rhs_vector(data.ll_num_primal_vars, 0);
	for (Count pos = 0; pos < data.dl.num_nonzeros(); ++pos)
	  {
	    Index var_idx = data.dl.index(pos);
	    rhs_vector[var_idx - data.ul_num_primal_vars] -= data.dl.value(pos);
	  }

	// add a dual constraint for every primal var
	for (Index ll_primal_var_idx = data.ul_num_primal_vars;
	     ll_primal_var_idx < data.num_primal_vars;
	     ++ll_primal_var_idx)
	  {
	    // extract specific constraint
	    Real_Vector coeffs = row_to_coeffs_map[ll_primal_var_idx];
	    Index_Vector vars = row_to_vars_map[ll_primal_var_idx];
	    Count numnz = coeffs.size();
	    Real rhs = rhs_vector[ll_primal_var_idx - data.ul_num_primal_vars];
	    std::string name = "stationarity_constr_for_var_" + std::to_string(ll_primal_var_idx);
	    ::highs::bilevel::util::hgs_add_constr(model, numnz, vars, coeffs, ::highs::bilevel::util::hgs_equal(), rhs, name);
	  }

      } // stationarity_constraints

      /**
       *  @brief  Build binary variables for integer linking variables.
       *          ATTENTION: requires that lb = 0 for all linking variables.
       *  @param  model              The gurobi model that is edited.
       *  @param  linking_vars_idxs  The indices of the linking variables.
       */
      static
      void
      M_binary_linking_variables_and_constraints(Highs& model,
                                                 const Index_Vector& linking_vars_idxs)
      {
        // init the global var index here once and update it manually
        // because constraints are added on the fly without updating the model
        Index global_var_idx = ::highs::bilevel::util::hgs_num_vars(model);

      	for (Index linking_var_idx : linking_vars_idxs)
      	  {
            require(::highs::bilevel::util::hgs_lb(model, linking_var_idx) == 0.0);
            // stuff for the constraint
            Real_Vector constraint_coeffs;
            Index_Vector constraint_idxs;

            // add variables and store constraint coefficients on the fly
            for (Count r = 1; r <= num_required_binaries(model, linking_var_idx); ++r)
              {
                // add variable
                std::string var_name;
                std::string primal_var_name = ::highs::bilevel::util::hgs_var_name(model, linking_var_idx);
                var_name += "binary_for_integer_linking_var_" +\
                  primal_var_name + "_" + std::to_string(r);
                ::highs::bilevel::util::hgs_add_var(model, 0.0, 1.0, 0.0, ::highs::bilevel::util::hgs_binary(), var_name);

                // handle constraint on the fly
                Real coeff = pow(2,r-1);
                constraint_coeffs.push_back(coeff);
                constraint_idxs.push_back(global_var_idx);
                ++global_var_idx;
              }

            // add constraint
            constraint_coeffs.push_back(-1);
            constraint_idxs.push_back(linking_var_idx);
            std::string constr_name = "Link_int_to_bin_for_" + std::to_string(linking_var_idx);
            ::highs::bilevel::util::hgs_add_constr(model, constraint_coeffs.size(), constraint_idxs, constraint_coeffs,
                            ::highs::bilevel::util::hgs_equal(), 0.0, constr_name);
      	  }
      } // binary_linking_variables_and_constraints


      /**
       *  @brief  Build linearization of primal binary and dual continuous products.
       *  @param  model    			The gurobi model that is edited.
       *  @param  data				The primal instance data.
       *  @param  first_dual_var_idx            The index of the first dual variable.
       *  @param  first_binary_linking_var_idx  The index of the first binary linking variable.
       */
      static
      void
      M_linearization_binary_cont_products(Highs& model,
                                           Instance_Data& data,
                                           Index first_dual_var_idx,
                                           Index first_binary_linking_var_idx,
                                           Real big_m)

      {
        // I need to track them since I do not update the model after each added variable
        Index global_var_idx = ::highs::bilevel::util::hgs_num_vars(model);

        Index_Vector linking_vars_idxs = data.C.unique_cols();
        // get all columns of C
        // @todo: this should be a Sparse Matrix option!
        std::vector<Index_Vector> pos_to_cols_of_C(data.ul_num_primal_vars);
        for (Count pos = 0; pos < data.C.num_nonzeros(); ++pos)
          {
            Index col = data.C.col(pos);
            pos_to_cols_of_C[col].push_back(pos);
          }

        // loop over linking variables
        Count binary_linking_vars_count = 0;
        for (Index linking_var_idx : data.linking_vars_idxs)
          {
            for (Count r = 1; r <= num_required_binaries(model, linking_var_idx); ++r)
              {

                /// add an aux. continuous variable
                std::string var_name = "aux_cont_var_for_" + std::to_string(linking_var_idx) +\
                  "_" + std::to_string(r);
                ::highs::bilevel::util::hgs_add_var(model, -::highs::bilevel::util::hgs_infinity(), ::highs::bilevel::util::hgs_infinity(), 0.0, ::highs::bilevel::util::hgs_continuous(), var_name);
                const Index aux_var_idx = global_var_idx;

                /// add four constraints for each variable
                const Index bin_link_var_idx = first_binary_linking_var_idx +
                  binary_linking_vars_count;

                //// 1. constraint: w_jr <= ub * binary
                Index_Vector idxs_st_constraint = {aux_var_idx, bin_link_var_idx};
                Real_Vector coeffs_st_constraint = {Real(1.0), -big_m};
                ::highs::bilevel::util::hgs_add_constr(model, 2, idxs_st_constraint, coeffs_st_constraint, ::highs::bilevel::util::hgs_less_equal(), 0.0);

                //// 2. constraint: w_jr <= sum_over_i (Cij * lambda_i) + lb * (binary - 1)
                ///// w_jr
                Index_Vector idxs_nd_constraint = {aux_var_idx};
                Real_Vector coeffs_nd_constraint = {Real(1.0)};
                ///// - sum_over_i (Cij * lambda_i)
                for (Count pos : pos_to_cols_of_C[linking_var_idx])
                  {
                    const Index row = data.C.row(pos);
                    const Index dual_var_idx = first_dual_var_idx + row -
                      data.ul_num_primal_constraints;
                    idxs_nd_constraint.push_back(dual_var_idx);
                    coeffs_nd_constraint.push_back(-data.C.value(pos));
                  }
                ///// lb = - bigM => - lb * binary = + bigM * binary
                idxs_nd_constraint.push_back(bin_link_var_idx);
                coeffs_nd_constraint.push_back(big_m);
                ///// rhs = -lb = bigM
                //// add constraint
                ::highs::bilevel::util::hgs_add_constr(model, coeffs_nd_constraint.size(),
                                idxs_nd_constraint,
                                coeffs_nd_constraint,
                                ::highs::bilevel::util::hgs_less_equal(), big_m);

                //// 3. constraint: w_jr >= lb * binary
                Index_Vector idxs_rd_constraint = {aux_var_idx, bin_link_var_idx};
                Real_Vector  coeffs_rd_constraint = {Real(1.0), big_m};
                ::highs::bilevel::util::hgs_add_constr(model, 2, idxs_rd_constraint, coeffs_rd_constraint, ::highs::bilevel::util::hgs_greater_equal(), 0.0);

                //// 4. constraint: w_jr >= sum_over_i (Cij * lambda_i) + ub * (binary - 1)
                ///// w_jr
                Index_Vector idxs_th_constraint = {aux_var_idx};
                Real_Vector  coeffs_th_constraint = {Real(1.0)};
                ///// - sum_over_i (Cij * lambda_i)
                for (Count pos : pos_to_cols_of_C[linking_var_idx])
                  {
                    const Index row = data.C.row(pos);
                    const Index dual_var_idx = first_dual_var_idx + row -
                      data.ul_num_primal_constraints;
                    idxs_th_constraint.push_back(dual_var_idx);
                    coeffs_th_constraint.push_back(-data.C.value(pos));
                  }
                ///// - ub * binary
                idxs_th_constraint.push_back(bin_link_var_idx);
                coeffs_th_constraint.push_back(-big_m);
                ///// rhs = -ub
                //// add constraint
                ::highs::bilevel::util::hgs_add_constr(model, coeffs_th_constraint.size(),
                                idxs_th_constraint,
                                coeffs_th_constraint,
                                ::highs::bilevel::util::hgs_greater_equal(), -big_m);

                ++binary_linking_vars_count;
                ++global_var_idx;
              }
          }
      } // linearization_binary_cont_products


      /**
       *  @brief  Add a cut given as coefficients and rhs.
       *  @param  model       The gurobi model.
       *  @param  cut_coeffs  Sparse_Vector that denotes coefficients and variable indices.
       *  @param  sign        Char that specifies the sign of the inequality.
       *  @param  name        std::string name for the inequality.
       */
      static
      void
      add_cut(Highs& model,
              const Sparse_Vector& cut_coeffs,
              char sign,
              const Real rhs,
              std::string name = "user_cut")
      {
        ::highs::bilevel::util::hgs_add_constr(model, cut_coeffs.num_nonzeros(), cut_coeffs.indices(),
                        cut_coeffs.values(), sign, rhs, name);
      }


      /**
       *  @brief  Add binary complementarity indicator variables for every lower level constraint.
       *  @param  model  The gurobi model
       *  @param  data   The instance data
       */
      static
      void
      M_ll_kkt_complementarity_binaries(Highs& model,
                                        const Instance_Data& data)
      {
       for (Index row_idx = data.ul_num_primal_constraints;
            row_idx < data.num_primal_constraints;
            ++row_idx)
         {
          std::string var_name = "kkt_bin_for_constr_" + std::to_string(row_idx);
          // Note: I add a binary var for all constraints, although they are only required
          // for inequalities. But this makes it easier to track the indices.
          // The preprocessing will get rid of the additional variables (that do not
          // appear in any constraint...)
          ::highs::bilevel::util::hgs_add_var(model, 0.0, 1.0, 0.0, ::highs::bilevel::util::hgs_binary(), var_name);
         }
       for (Index pos = 0; pos < data.ll_num_var_with_lb; ++pos)
         {
          Index var_idx = data.ll_var_with_lb_idxs[pos];
          std::string var_name = "kkt_bin_for_lb_for_var_" + std::to_string(var_idx);
          ::highs::bilevel::util::hgs_add_var(model, 0.0, 1.0, 0.0, ::highs::bilevel::util::hgs_binary(), var_name);
         }
       for (Index pos = 0; pos < data.ll_num_var_with_ub; ++pos)
         {
          Index var_idx = data.ll_var_with_ub_idxs[pos];
          std::string var_name = "kkt_bin_for_ub_for_var_" + std::to_string(var_idx);
          ::highs::bilevel::util::hgs_add_var(model, 0.0, 1.0, 0.0, ::highs::bilevel::util::hgs_binary(), var_name);
         }
      } // ll_kkt_complementarity_binaries


      /**
       *  @brief  Add KKT complementarity constraints for the lower level.
       *  @param  model                    The Gurobi model.
       *  @param  data                     The instance data.
       *  @param  first_dual_var_idx       The model index of the first dual variable.
       *  @param  first_compl_bin_var_idx  The model index of the first binary compl. variable.
       *  @param  big_m                    The bigM value used for the linearization.
       */
      static
      void
      M_ll_kkt_complementarity_constraints(Highs& model,
                                           const Instance_Data& data,
                                           Index first_dual_var_idx,
                                           Index first_compl_bin_var_idx,
                                           Real big_m)
      {
       // add first constraint type:
       // constraint_i + Mz >= rhs
       for (Index row_idx = data.ul_num_primal_constraints;
            row_idx < data.num_primal_constraints;
            ++row_idx)
         {
          char constr_sense = ::highs::bilevel::util::hgs_constr_sense(model, row_idx);
          if (constr_sense != ::highs::bilevel::util::hgs_equal())
            {
              ensure(::highs::bilevel::util::hgs_constr_sense(model, row_idx) == ::highs::bilevel::util::hgs_less_equal());
              // get gurobi constraint
              const Count numnz = ::highs::bilevel::util::hgs_constr_num_nz(model, row_idx);
              Index_Vector var_idxs(numnz+1);
              Real_Vector coeffs(numnz+1);
              ::highs::bilevel::util::hgs_lhs(model, row_idx, numnz, var_idxs, coeffs);
              Real rhs = ::highs::bilevel::util::hgs_rhs(model, row_idx);
              // get correct binary variable
              var_idxs[numnz] = first_compl_bin_var_idx + row_idx - data.ul_num_primal_constraints;
              coeffs[numnz] = big_m;
              std::string name = "kkt_compl_" + std::to_string(row_idx) + "_1";
              ::highs::bilevel::util::hgs_add_constr(model, numnz+1, var_idxs, coeffs, ::highs::bilevel::util::hgs_greater_equal(), rhs, name);
            }
         }
       for (Index pos = 0; pos < data.ll_num_var_with_lb; ++pos)
         {
          Index primal_var_idx = data.ll_var_with_lb_idxs[pos];
          Index bin_var_idx = first_compl_bin_var_idx + data.ll_num_primal_constraints + pos;
          Real lb = ::highs::bilevel::util::hgs_lb(model, primal_var_idx);
          Index_Vector var_idxs {primal_var_idx, bin_var_idx};
          Real_Vector coeffs {-1, big_m};
          std::string name = "kkt_compl_for_lb_" + std::to_string(primal_var_idx) + "_1";
          ::highs::bilevel::util::hgs_add_constr(model, 2, var_idxs, coeffs, ::highs::bilevel::util::hgs_greater_equal(), -lb, name);
         }
       for (Index pos = 0; pos < data.ll_num_var_with_ub; ++pos)
         {
          Index primal_var_idx = data.ll_var_with_ub_idxs[pos];
          Index bin_var_idx = first_compl_bin_var_idx + data.ll_num_primal_constraints +
          data.ll_num_var_with_lb + pos;
          Real ub = ::highs::bilevel::util::hgs_ub(model, primal_var_idx);
          Index_Vector var_idxs {primal_var_idx, bin_var_idx};
          Real_Vector coeffs {1, big_m};
          std::string name = "kkt_compl_for_ub_" + std::to_string(primal_var_idx) + "_1";
          ::highs::bilevel::util::hgs_add_constr(model, 2, var_idxs, coeffs, ::highs::bilevel::util::hgs_greater_equal(), ub, name);
         }

       // add second constraint type
       // lambda_i <= M(1 - z_i) <=> lambda_i + M z_i <= M
       for (Index row_idx = data.ul_num_primal_constraints;
            row_idx < data.num_primal_constraints;
            ++row_idx)
         {
          char constr_sense = ::highs::bilevel::util::hgs_constr_sense(model, row_idx);
          if (constr_sense != ::highs::bilevel::util::hgs_equal())
            {
              Index_Vector var_idxs(2);
              Real_Vector coeffs(2);
              Index dual_var_idx = first_dual_var_idx + row_idx - data.ul_num_primal_constraints;
              var_idxs[0] = dual_var_idx;
              var_idxs[1] = first_compl_bin_var_idx + row_idx - data.ul_num_primal_constraints;
              coeffs[0] = 1;
              coeffs[1] = big_m;
              Real dual_bound = ::highs::bilevel::util::hgs_ub(model, dual_var_idx);
              if ( dual_bound <= big_m)
                {
                  coeffs[1] = dual_bound;
                }
              std::string name = "kkt_compl_" + std::to_string(row_idx) + "_2";
              ::highs::bilevel::util::hgs_add_constr(model, 2, var_idxs, coeffs, ::highs::bilevel::util::hgs_less_equal(), coeffs[1], name);
            }
         }

       for (Index pos = 0; pos < data.ll_num_var_with_lb; ++pos)
         {
          Index primal_var_idx = data.ll_var_with_lb_idxs[pos];
          Index idx_shift = data.ll_num_primal_constraints + pos;
          Index dual_var_idx = first_dual_var_idx + idx_shift;
          Index compl_bin_var_idx = first_compl_bin_var_idx + idx_shift;
          Index_Vector var_idxs {dual_var_idx, compl_bin_var_idx};
          Real_Vector coeffs(2);
          coeffs[0] = 1;
          coeffs[1] = big_m;
          Real dual_bound = ::highs::bilevel::util::hgs_ub(model, dual_var_idx);
          if ( dual_bound <= big_m)
            {
              coeffs[1] = dual_bound;
            }
          std::string name = "kkt_compl_for_lb_" + std::to_string(primal_var_idx) + "_2";
          ::highs::bilevel::util::hgs_add_constr(model, 2, var_idxs, coeffs, ::highs::bilevel::util::hgs_less_equal(), coeffs[1], name);
         }

       for (Index pos = 0; pos < data.ll_num_var_with_ub; ++pos)
         {
          Index primal_var_idx = data.ll_var_with_ub_idxs[pos];
          Index idx_shift = data.ll_num_primal_constraints + data.ll_num_var_with_lb + pos;
          Index dual_var_idx = first_dual_var_idx + idx_shift;
          Index compl_bin_var_idx = first_compl_bin_var_idx + idx_shift;
          Index_Vector var_idxs {dual_var_idx, compl_bin_var_idx};
          Real_Vector coeffs(2);
          coeffs[0] = 1;
          coeffs[1] = big_m;
          Real dual_bound = ::highs::bilevel::util::hgs_ub(model, dual_var_idx);
          if ( dual_bound <= big_m)
            {
              coeffs[1] = dual_bound;
            }
          std::string name = "kkt_compl_for_ub_" + std::to_string(primal_var_idx) + "_2";
          ::highs::bilevel::util::hgs_add_constr(model, 2, var_idxs, coeffs, ::highs::bilevel::util::hgs_less_equal(), coeffs[1], name);
         }
      } // ll_kkt_complementarity_constraints

    }; // class Model_Builder

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_MODEL_BUILDER_CCT

// Local Variables:
// mode:C++
// End:
