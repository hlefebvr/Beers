// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for ModelBuilder (see model_builder.h): assembly
///         of the HPR relaxation, the lower-level primal/dual blocks, the dual
///         constraints and the stationarity rows into a Highs model.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/data/model_builder.h>

namespace highs::bilevel
{
  namespace util
  {
void
ModelBuilder::hpr(Highs& model, const InstanceData& data)
      {
        // add all primal variables x, y; they are already ordered: first upper, then lower
        variables(model, data.primal_vars);

        // add all primal constraints; they are already ordered: first upper, then lower
        /// Ax + By >= a
        constraints(model, data.A, data.B, data.a, data.constraint_sense, "upper_");

        // some sanity checks
        ::highs::bilevel::util::hgs_update(model);
        require(::highs::bilevel::util::hgs_num_vars(model) == data.num_primal_vars);
        require(::highs::bilevel::util::hgs_num_constrs(model) == data.ul_num_primal_constraints);

        /// Cx_I + Dy <= b
        constraints(model, data.C, data.D, data.b, data.constraint_sense, "lower_");

        // add upper level objective
        /// c_u^T x + d_u^T y
        linear_objective(model, data.cu, data.du);
        // Carry the leader objective constant onto the built model so the
        // reported optimum matches the original .mps.
        if (data.ul_obj_const != Real(0))
          ::highs::bilevel::util::hgs_obj_offset(model, data.ul_obj_const);

        /// 0.5 * x^T H_u x + 0.5 * y^T G_u y
	if (data.Hu.num_nonzeros()>0 || data.Gu.num_nonzeros()>0)
	  {
	    quadratic_objective(model, data.Hu, data.Gu);
	  }

	::highs::bilevel::util::hgs_update(model);

        // some more sanity checks
        require(::highs::bilevel::util::hgs_num_constrs(model) - data.ul_num_primal_constraints == data.ll_num_primal_constraints);
        require(::highs::bilevel::util::hgs_num_constrs(model) == data.num_primal_constraints);

      }

void
ModelBuilder::lower_level(Highs& lower_level_model, const InstanceData& data)
      {
        // add all primal variables x, y; they are already ordered: first upper, then lower
        variables(lower_level_model, data.primal_vars);

        // add all primal lower level constraints
        /// Cx_I + Dy <= b
        constraints(lower_level_model, data.C, data.D, data.b,
                      data.constraint_sense,
                      "lower_");

        // add lower level objective
        /// d_l^T y
        SparseVector empty_cl;
        linear_objective(lower_level_model, empty_cl, data.dl);

	if( data.Hl.num_nonzeros()>0 || data.Gl.num_nonzeros()>0)
	  {
	    /// 0.5 * x^T H_l x + 0.5 * y^T G_l y
	    quadratic_objective(lower_level_model, data.Hl, data.Gl);
	  }

        // set lower level to maximization
        ::highs::bilevel::util::hgs_model_sense(lower_level_model, ::highs::bilevel::util::hgs_maximize());

        ::highs::bilevel::util::hgs_update(lower_level_model);
        require(::highs::bilevel::util::hgs_num_constrs(lower_level_model) == data.ll_num_primal_constraints);

      }

void
ModelBuilder::dual_lower_level(Highs& model,
                       const InstanceData& data,
                       Index first_dual_var_idx)
      {
        dual_lower_level(model, data, first_dual_var_idx,
                         DualColumnFacts::sign_constraints(data));
      }

void
ModelBuilder::dual_lower_level(Highs& model,
                       const InstanceData& data,
                       Index first_dual_var_idx,
                       const DualColumnFacts& facts)
      {
        require(facts.size() == (Index) data.num_ll_duals());

        // add dual variables for all lower level constraints
        ll_dual_variables_for_primal_constraints(model, data, facts);

        // add dual variables for primal variable bounds
        ll_dual_variables_for_primal_var_bounds(model, data, facts);

        // By interpreting mu = -y the dual lower level constraints are
        // exactly the stationarity constraints of the lower level
        // this avoids using additional dual variables mu
        ll_stationarity_constraints(model, data, first_dual_var_idx);

        ::highs::bilevel::util::hgs_update(model);

      }

void
ModelBuilder::dual_lower_level_native(Highs& model,
                              InstanceData& data,
                              Index first_dual_var_idx)
      {
        // add dual variables for all lower level constraints and primal
        // variable bounds: the plain sign constraints.  This block's
        // presolve facts come from a wholesale copy of the KKT model's dual
        // boxes (PadmReformulation::restrict_dual_columns), not from here.
        const DualColumnFacts signs = DualColumnFacts::sign_constraints(data);
        ll_dual_variables_for_primal_constraints(model, data, signs);
        ll_dual_variables_for_primal_var_bounds(model, data, signs);

        // add dual variables for quadratic terms
        ll_dual_variables_for_quadratic_terms(model, data);

	// add all lower-level dual constraints to the second model:
	// Gl mu + D^T lambda = dl
	ll_dual_constraints(model, data, first_dual_var_idx);

        ::highs::bilevel::util::hgs_update(model);

      }

void
ModelBuilder::variables(Highs& model,
                  const VariableVector& vars)
      {
        ::highs::bilevel::util::hgs_add_vars(model, vars.size(), vars.lbs(), vars.ubs(), vars.types(), vars.names());
        ::highs::bilevel::util::hgs_update(model);
      }

void
ModelBuilder::constraints(Highs& model,
		    const SparseMatrix& x_mat,
		    const SparseMatrix& y_mat,
		    const SparseVector& rhs,
		    const CharVector& constraint_sense,
		    std::string name_pre)
      {
	Count total_size =  x_mat.num_nonzeros() + y_mat.num_nonzeros();

	// init the global constraint index here once and
	// then count it manually since I do not update
	// the model after every added constraint
	Index global_constr_idx = ::highs::bilevel::util::hgs_num_constrs(model);

	// get all unique row idxs
	IndexVector x_mat_rows = x_mat.rows();
	IndexVector y_mat_rows = y_mat.rows();
	std::set<Index> row_idxs(x_mat_rows.begin(), x_mat_rows.end());
	std::copy(y_mat_rows.begin(), y_mat_rows.end(),
		  std::inserter( row_idxs, row_idxs.end()));

	// Highs needs compressed row format
	IndexVector xy_cols(total_size);
	RealVector xy_coeffs(total_size);
	CountVector xy_row_begin;
	RealVector xy_rhs;
	CharVector xy_senses;

	// sizes to track position of all vectors
	Count x_pos = 0;
	Count y_pos = 0;
	Count xy_pos = 0;
	Count rhs_pos = 0;

	// init the name vector
	StringVector names;

	// loop through all entries of x_mat and y_mat
	for (Index current_row_idx : row_idxs)
	  {

	    // row begin vector
	    xy_row_begin.push_back(xy_pos);

	    // rhs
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

      }

void
ModelBuilder::linear_objective(Highs& model,
                         const SparseVector& x_coeffs,
                         const SparseVector& y_coeffs)
      {
        Dimension num_vars = ::highs::bilevel::util::hgs_num_vars(model);
        RealVector coeffs(num_vars, 0);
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
      }

void
ModelBuilder::quadratic_objective(Highs& model,
                            const SparseMatrix& x_mat,
                            const SparseMatrix& y_mat)
      {
	// @TK here you create the 1/2 quadratic objective,
	// somehow CPLEX claims to do this internally
	// see, e.g. CPXXcopyquad documentation

        // first, delete quadratic objective
        ::highs::bilevel::util::hgs_remove_qobj(model);
        // build 0.5 * Matrix
        RealVector x_values = x_mat.values();
        std::transform(x_values.begin(), x_values.end(), x_values.begin(),
                       std::bind(std::multiplies<Real>(),std::placeholders::_1, 0.5));
        RealVector y_values = y_mat.values();
        std::transform(y_values.begin(), y_values.end(), y_values.begin(),
                       std::bind(std::multiplies<Real>(),std::placeholders::_1, 0.5));

        // add terms
        ::highs::bilevel::util::hgs_add_qobj_coeffs(model, x_mat.rows(), x_mat.cols(), x_values);
        ::highs::bilevel::util::hgs_add_qobj_coeffs(model, y_mat.rows(), y_mat.cols(), y_values);
      }

// The dual SIGN (lambda >= 0 for '<=', free for '=') is no longer decided
// here: it is the default of the facts table
// (DualColumnFacts::sign_constraints), which every caller starts from.
void
ModelBuilder::ll_dual_variables_for_primal_constraints(Highs& model,
                                                 const InstanceData& data,
                                                 const DualColumnFacts& facts)
      {
        for (Dimension r = 0; r < data.ll_num_primal_constraints; ++r)
          {
            const Dimension row_idx = data.ul_num_primal_constraints + r;
            std::string var_name = std::string("lambda_") + std::to_string(row_idx);
            ::highs::bilevel::util::hgs_add_var(model, facts.lb[r], facts.ub[r], 0.0, ::highs::bilevel::util::hgs_continuous(), var_name);
          }
      }

void
ModelBuilder::ll_dual_variables_for_primal_var_bounds(Highs& model,
                                                const InstanceData& data,
                                                const DualColumnFacts& facts)
      {
        Count pos = 0;
        for (Index var_idx : data.ll_var_with_lb_idxs)
          {
            const Index k = (Index) data.lb_dual_pos(pos++);
            std::string primal_var_name = data.primal_vars.name(var_idx);
            std::string var_name = std::string("lambda_lb_") + primal_var_name;
            ::highs::bilevel::util::hgs_add_var(model, facts.lb[k], facts.ub[k], 0.0, ::highs::bilevel::util::hgs_continuous(), var_name);
          }
        pos = 0;
        for (Index var_idx : data.ll_var_with_ub_idxs)
          {
            const Index k = (Index) data.ub_dual_pos(pos++);
            std::string primal_var_name = data.primal_vars.name(var_idx);
            std::string var_name = std::string("lambda_ub_") + primal_var_name;
            ::highs::bilevel::util::hgs_add_var(model, facts.lb[k], facts.ub[k], 0.0, ::highs::bilevel::util::hgs_continuous(), var_name);
          }
      }

void
ModelBuilder::ll_dual_variables_for_quadratic_terms(Highs& model,
                                              InstanceData& data)
      {
        for (Index ll_primal_var_idx : data.Gl.unique_indices())
          {
            std::string var_name = std::string("mu_for_") + std::to_string(ll_primal_var_idx);
            Real lb = -data.primal_vars.ub(ll_primal_var_idx);
            Real ub = -data.primal_vars.lb(ll_primal_var_idx);
            ::highs::bilevel::util::hgs_add_var(model, lb, ub, 0.0, ::highs::bilevel::util::hgs_continuous(), var_name);
          }
      }

void
ModelBuilder::ll_dual_constraints(Highs& model,
                            InstanceData& data,
                            Index first_dual_var_idx)
      {
	// init helper maps to get row format
	std::map<Index, IndexVector> row_to_vars_map;
	std::map<Index, RealVector> row_to_coeffs_map;

	// collect coefficients and vars of G_l*mu: map each Gl index to its
	// position among Gl.unique_indices()
	IndexVector map_Gl_index_to_Gl_unique_pos(data.num_primal_vars);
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
	    Index dual_var_idx = first_dual_var_idx + data.lb_dual_pos(var_count);
	    row_to_coeffs_map[primal_var_idx].push_back(-1);
	    row_to_vars_map[primal_var_idx].push_back(dual_var_idx);
	  }
	for (Index var_count = 0;
	     var_count < data.ll_num_var_with_ub;
	     ++var_count)
	  {
	    Index primal_var_idx = data.ll_var_with_ub_idxs[var_count];
	    Index dual_var_idx = first_dual_var_idx + data.ub_dual_pos(var_count);
	    row_to_coeffs_map[primal_var_idx].push_back(1);
	    row_to_vars_map[primal_var_idx].push_back(dual_var_idx);
	  }

	// build rhs vector
	RealVector rhs_vector(data.ll_num_primal_vars, 0);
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
	    RealVector coeffs = row_to_coeffs_map[ll_primal_var_idx];
	    IndexVector vars = row_to_vars_map[ll_primal_var_idx];
	    Count numnz = coeffs.size();
	    Real rhs = rhs_vector[ll_primal_var_idx - data.ul_num_primal_vars];
	    std::string name = "stationarity_constr_for_var_" + std::to_string(ll_primal_var_idx);
	    ::highs::bilevel::util::hgs_add_constr(model, numnz, vars, coeffs, ::highs::bilevel::util::hgs_equal(), rhs, name);
	  }

      }

void
ModelBuilder::ll_stationarity_constraints(Highs& model,
                                    const InstanceData& data,
                                    Index first_dual_var_idx)
      {
	// init helper maps to get row format
	std::map<Index, IndexVector> row_to_vars_map;
	std::map<Index, RealVector> row_to_coeffs_map;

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
	    Index dual_var_idx =
	      first_dual_var_idx + data.lb_dual_pos(ll_var_with_lb_count);
	    row_to_vars_map[primal_var_idx].push_back(dual_var_idx);
	    row_to_coeffs_map[primal_var_idx].push_back(1);
	  }
	for (Index ll_var_with_ub_count = 0;
	     ll_var_with_ub_count < data.ll_num_var_with_ub;
	     ++ll_var_with_ub_count)
	  {
	    Index primal_var_idx = data.ll_var_with_ub_idxs[ll_var_with_ub_count];
	    Index dual_var_idx =
	      first_dual_var_idx + data.ub_dual_pos(ll_var_with_ub_count);
	    row_to_vars_map[primal_var_idx].push_back(dual_var_idx);
	    row_to_coeffs_map[primal_var_idx].push_back(-1);
	  }

	// build rhs vector
	RealVector rhs_vector(data.ll_num_primal_vars, 0);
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
	    RealVector coeffs = row_to_coeffs_map[ll_primal_var_idx];
	    IndexVector vars = row_to_vars_map[ll_primal_var_idx];
	    Count numnz = coeffs.size();
	    Real rhs = rhs_vector[ll_primal_var_idx - data.ul_num_primal_vars];
	    std::string name = "stationarity_constr_for_var_" + std::to_string(ll_primal_var_idx);
	    ::highs::bilevel::util::hgs_add_constr(model, numnz, vars, coeffs, ::highs::bilevel::util::hgs_equal(), rhs, name);
	  }

      }

  } // namespace util
} // namespace highs::bilevel
