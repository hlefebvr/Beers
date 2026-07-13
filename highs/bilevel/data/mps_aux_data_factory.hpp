// -----------------------------------------------------------------------------
/// @file
/// @brief  Factory class for bilevel data given in MPS-AUX format.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
/// @author  Fränk Plein
// -----------------------------------------------------------------------------

#ifndef UTIL_MPS_AUX_FACTORY_CCT
#define UTIL_MPS_AUX_FACTORY_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <map>
#include <set>
#include <vector>
#include <iostream>
#include <algorithm> // for std::find

#include <bilevel/data/aux_file_parser.hpp>
#include <bilevel/data/aux_data.hpp>
#include <bilevel/data/default_exception.hpp>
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
     * @brief Provides all model data of a bilevel problem given in MPS-AUX format.
     */
    class MPS_AUX_Data_Factory
    {
    public:

      /** @name  Type definitions. */
      //@{

      using Real      = double;
      using IntValue  = int;
      using Index     = int;
      using Dimension = int;
      using Count     = int;

      using Real_Vector   = std::vector<double>;
      using Index_Vector  = std::vector<int>;
      using Char_Vector   = std::vector<char>;
      using String_Vector = std::vector<std::string>;

      using Sparse_Vector   = highs::bilevel::util::Sparse_Vector<double, int, int>;
      using Sparse_Matrix   = highs::bilevel::util::Sparse_Matrix<double, int, int>;
      using Variable_Vector = highs::bilevel::util::Variable_Vector<double, int, int>;

      using Aux_Data = typename highs::bilevel::util::AUX_Data<Real, IntValue, Dimension, Count>;
      using Instance_Data = highs::bilevel::util::Instance_Data<double, int, int>;
      //@}

      MPS_AUX_Data_Factory() {};

      MPS_AUX_Data_Factory(const std::string& mps_filename,
			   const std::string& aux_filename)
	: M_mps_model(),
	  M_num_vars(0),
	  M_ul_num_vars(0),
	  M_ll_num_vars(0),
	  M_num_constrs(0),
	  M_ul_num_constrs(0),
	  M_ll_num_constrs(0),
	  M_ll_num_complementarities(0),
	  M_ll_orig_vars_idxs(),
	  M_ll_var_names(),
	  M_ll_constr_names(),
	  M_orig_var_idx_to_ordered_var_idx(),
	  M_ll_orig_constrs_idxs(),
	  M_orig_constraint_idx_to_ordered_constraint_idx(),
	  M_ll_obj_coeffs(),
	  M_ll_obj_sense(0),
	  M_ul_var_with_lb_idxs(),
	  M_ul_var_with_ub_idxs(),
	  M_ll_var_with_lb_idxs(),
	  M_ll_var_with_ub_idxs(),
	  M_Hu(),
	  M_Gu(),
	  M_Hl(),
	  M_Gl(),
	  M_cu(),
	  M_du(),
	  M_cl(),
	  M_dl(),
	  M_A(),
	  M_B(),
	  M_a(),
	  M_C(),
	  M_D(),
	  M_b(),
	  M_var_vector(),
	  M_constraint_sense(),
	  M_ul_num_integer_vars(0),
	  M_ul_num_binary_vars(0),
	  M_ll_num_integer_vars(0),
	  M_ll_num_binary_vars(0),
	  M_link_num_integer_vars(0),
	  M_link_num_binary_vars(0),
	  M_min_lb_linking_vars(),
	  M_max_ub_linking_vars()
      {
	::highs::bilevel::util::hgs_init(M_mps_model);
	M_aux_filename = aux_filename;
	M_mps_filename = mps_filename;
      }


      /**
       *  @brief This method casts all relevant data into a struct and returns it.
       */
      Instance_Data
      get_instance_data()
      {
	M_get_aux_data();

	M_get_mps_data();

	Instance_Data d;

	// store matrices and vectors
	d.Hu = M_Hu;
	d.Gu = M_Gu;
	d.cu = M_cu;
	d.du = M_du;
	d.A  = M_A;
	d.B  = M_B;
	d.a  = M_a;
	d.Hl = M_Hl;
	d.Gl = M_Gl;
	d.cl = M_cl;
	d.dl = M_dl;
	d.C  = M_C;
	d.D  = M_D;
	d.b  = M_b;

	// constraint sense
	d.constraint_sense = M_constraint_sense;

	// variables
	d.primal_vars = M_var_vector;

	// store some sizes
	d.num_primal_vars = M_ul_num_vars + M_ll_num_vars;
	d.ul_num_primal_vars = M_ul_num_vars;
	d.ll_num_primal_vars = M_ll_num_vars;
	d.num_primal_constraints = M_ul_num_constrs + M_ll_num_constrs;
	d.ul_num_primal_constraints = M_ul_num_constrs;
	d.ll_num_primal_constraints = M_ll_num_constrs;
	d.ll_num_complementarities = M_ll_num_complementarities;

	// store some convenience vectors
	d.ul_var_with_lb_idxs = M_ul_var_with_lb_idxs;
	d.ul_var_with_ub_idxs = M_ul_var_with_ub_idxs;
	d.ll_var_with_lb_idxs = M_ll_var_with_lb_idxs;
	d.ll_var_with_ub_idxs = M_ll_var_with_ub_idxs;
	d.linking_vars_idxs   = M_C.unique_cols();

	// store some values for stats
	d.min_lb_linking_vars   = M_min_lb_linking_vars;
	d.max_ub_linking_vars   = M_max_ub_linking_vars;
	d.ul_num_integer_vars   = M_ul_num_integer_vars;
	d.ul_num_binary_vars	= M_ul_num_binary_vars;
	d.ll_num_integer_vars	= M_ll_num_integer_vars;
	d.ll_num_binary_vars	= M_ll_num_binary_vars;
	d.link_num_integer_vars = M_link_num_integer_vars;
	d.link_num_binary_vars	= M_link_num_binary_vars;

	// store some more sizes for convenient access
	d.ul_num_var_with_lb = M_ul_var_with_lb_idxs.size();
	d.ul_num_var_with_ub = M_ul_var_with_ub_idxs.size();
	d.ll_num_var_with_lb = M_ll_var_with_lb_idxs.size();
	d.ll_num_var_with_ub = M_ll_var_with_ub_idxs.size();
	d.num_linking_variables = d.linking_vars_idxs.size();

	return d;
      }
      //@}


    private:

      /**
       *  @brief Get the data from the aux file.
       */
      void
      M_get_aux_data()
      {
	Aux_Data aux_data = util::AUX_File_Parser<Real, IntValue, Dimension, Count>::parse_aux_file(M_aux_filename);
	M_ll_num_vars = aux_data.N();
	M_ll_num_constrs = aux_data.M();
	M_ll_var_names = aux_data.LL_var_names();
	M_ll_constr_names = aux_data.LL_constr_names();
	M_ll_obj_coeffs = aux_data.LO();
	M_ll_obj_sense = aux_data.OS();
      }

      /**
       *  @brief  Resolve lower-level variable and constraint names to MPS model indices.
       *          Must be called after ::highs::bilevel::util::hgs_read(M_mps_model, ). Fills M_ll_orig_vars_idxs and
       *          M_ll_orig_constrs_idxs (sorted) and reorders M_ll_obj_coeffs to match.
       */
      void
      M_resolve_aux_names_to_indices()
      {
	std::map<std::string, Index> var_name_to_idx;
	for (Index j = 0; j < ::highs::bilevel::util::hgs_num_vars(M_mps_model); ++j)
	  var_name_to_idx[::highs::bilevel::util::hgs_var_name(M_mps_model, j)] = j;
	std::map<std::string, Index> constr_name_to_idx;
	for (Index i = 0; i < ::highs::bilevel::util::hgs_num_constrs(M_mps_model); ++i)
	  constr_name_to_idx[::highs::bilevel::util::hgs_constr_name(M_mps_model, i)] = i;

	std::vector<std::pair<Index, Real>> var_idx_coeff;
	var_idx_coeff.reserve(M_ll_var_names.size());
	for (Dimension pos = 0; pos < M_ll_num_vars; ++pos)
	  {
	    const std::string& name = M_ll_var_names[pos];
	    auto it = var_name_to_idx.find(name);
	    if (it == var_name_to_idx.end())
	      {
		std::string e_where("MPS_AUX_Data_Factory");
		std::string e_msg = std::string("Lower-level variable name not found in instance: ") + name;
		throw highs::bilevel::util::Default_Exception(e_where, e_msg);
	      }
	    var_idx_coeff.push_back(std::make_pair(it->second, M_ll_obj_coeffs[pos]));
	  }
	std::sort(var_idx_coeff.begin(), var_idx_coeff.end(),
		  [](const std::pair<Index, Real>& a, const std::pair<Index, Real>& b)
		  { return a.first < b.first; });
	M_ll_orig_vars_idxs.clear();
	M_ll_orig_vars_idxs.reserve(M_ll_num_vars);
	M_ll_obj_coeffs.clear();
	M_ll_obj_coeffs.reserve(M_ll_num_vars);
	for (const auto& p : var_idx_coeff)
	  {
	    M_ll_orig_vars_idxs.push_back(p.first);
	    M_ll_obj_coeffs.push_back(p.second);
	  }

	M_ll_orig_constrs_idxs.clear();
	M_ll_orig_constrs_idxs.reserve(M_ll_num_constrs);
	for (Dimension pos = 0; pos < M_ll_num_constrs; ++pos)
	  {
	    const std::string& name = M_ll_constr_names[pos];
	    auto it = constr_name_to_idx.find(name);
	    if (it == constr_name_to_idx.end())
	      {
		std::string e_where("MPS_AUX_Data_Factory");
		std::string e_msg = std::string("Lower-level constraint name not found in instance: ") + name;
		throw highs::bilevel::util::Default_Exception(e_where, e_msg);
	      }
	    M_ll_orig_constrs_idxs.push_back(it->second);
	  }
	std::sort(M_ll_orig_constrs_idxs.begin(), M_ll_orig_constrs_idxs.end());
      }

      /**
       *  @brief Get all data from the mps file.
       */
      void
      M_get_mps_data()
      {
	// 1. read mps-file
	::highs::bilevel::util::hgs_read(M_mps_model, M_mps_filename);

	// 2. resolve aux variable/constraint names to model indices (sorted)
	M_resolve_aux_names_to_indices();

	// 3. get missing basic model sizes
	M_num_vars = ::highs::bilevel::util::hgs_num_vars(M_mps_model);
	M_ul_num_vars = M_num_vars - M_ll_num_vars;
	M_num_constrs = ::highs::bilevel::util::hgs_num_constrs(M_mps_model);
	M_ul_num_constrs = M_num_constrs - M_ll_num_constrs;

	// 4. init some more stuff
	/// some resizing
	M_constraint_sense.resize(M_num_constrs, ::highs::bilevel::util::hgs_equal());
	/// get map to convert original variable indicies to ordered variable indices
	M_orig_var_idx_to_ordered_var_idx = M_get_variable_index_conversion_map();
	/// generate maps to reorder constraints
	M_orig_constraint_idx_to_ordered_constraint_idx = M_get_constraint_index_conversion_map();

	// 5. extract data from the (unordered) solver model
	M_objectives();
	M_constraints();
	M_vars();

	// 6. extract some additional info that can not be done on the fly...
	M_get_linking_vars_information();

      }

      /**
       *  @brief Getter for the variable vector containing lbs, ubs, types, names plus additional data.
       */
      void
      M_vars()
      {
	M_var_vector.resize(M_num_vars);
	for (Index orig_var_idx = 0; orig_var_idx < M_num_vars; ++orig_var_idx)
	  {
	    // 0. get some variable data
	    Real lb = ::highs::bilevel::util::hgs_lb(M_mps_model, orig_var_idx);
	    Real ub = ::highs::bilevel::util::hgs_ub(M_mps_model, orig_var_idx);
	    char type = ::highs::bilevel::util::hgs_vtype(M_mps_model, orig_var_idx);
	    std::string name = ::highs::bilevel::util::hgs_var_name(M_mps_model, orig_var_idx);
	    // 1. Integer to Binary conversion
	    if (type == ::highs::bilevel::util::hgs_integer() && lb == 0 && ub == 1) type = ::highs::bilevel::util::hgs_binary();
	    if (type == ::highs::bilevel::util::hgs_integer() && lb == 0 && ub == 0) type = ::highs::bilevel::util::hgs_binary();
	    if (type == ::highs::bilevel::util::hgs_integer() && lb == 1 && ub == 1) type = ::highs::bilevel::util::hgs_binary();

	    // 2. store variables in variable vector
	    Index ordered_var_idx = M_orig_var_idx_to_ordered_var_idx[orig_var_idx];
	    M_var_vector.add_entry(ordered_var_idx, lb, ub, type, name);

	    // 3. also store variables with bounds separately
	    const Real soft_bound = 1e6;
	    if (lb > -::highs::bilevel::util::hgs_infinity())
	      {
		// ensure that we have a reasonably scaled bound
		if (lb < -soft_bound)
		  {
		    std::cout << "Warning: model is scaled poorly! "
			      << "Lower bound of variable " << orig_var_idx
			      << " is " << lb << std::endl;
		  }
		if (ordered_var_idx >= M_ul_num_vars)
		  {
		    M_ll_var_with_lb_idxs.push_back(ordered_var_idx);
		    ++M_ll_num_complementarities;
		  }
		else M_ul_var_with_lb_idxs.push_back(ordered_var_idx);
	      }
	    if (ub < ::highs::bilevel::util::hgs_infinity())
	      {
		// ensure that we have a reasonably scaled bound
		if (ub > soft_bound)
		  {
		    std::cout << "Warning: model is scaled poorly! "
			      << "Upper bound of variable " << orig_var_idx
			      << " is " << ub << std::endl;
		  }
		if (ordered_var_idx >= M_ul_num_vars)
		  {
		    M_ll_var_with_ub_idxs.push_back(ordered_var_idx);
		    ++M_ll_num_complementarities;
		  }
		else M_ul_var_with_ub_idxs.push_back(ordered_var_idx);
	      }

	    // 4. count variable types
	    if (type == ::highs::bilevel::util::hgs_integer() && ordered_var_idx < M_ul_num_vars) M_ul_num_integer_vars  += 1;
	    if (type == ::highs::bilevel::util::hgs_integer() && ordered_var_idx >= M_ul_num_vars) M_ll_num_integer_vars  += 1;
	    if (type == ::highs::bilevel::util::hgs_binary() && ordered_var_idx < M_ul_num_vars) M_ul_num_binary_vars  += 1;
	    if (type == ::highs::bilevel::util::hgs_binary() && ordered_var_idx >= M_ul_num_vars) M_ll_num_binary_vars  += 1;
	  }
      }

      /**
       *  @brief Construct and return a map that orders variables (first upper, then lower level)
       */
      Index_Vector
      M_get_variable_index_conversion_map()
      {
	Index_Vector orig_var_idxs_to_ordered_var_idxs(M_num_vars);

	Index ul_ordered_var_idx = 0; // initial ul_ordered_idx
	Index ll_ordered_var_idx = M_ul_num_vars; // initial ll_ordered_idx
	Index last_ll_orig_var_idx = -1;
	for (Index ll_orig_var_idx : M_ll_orig_vars_idxs)
	  {
	    // I ensure, that the ll_idx in M_ll_orig_vars_idxs are ordered
	    ensure(ll_orig_var_idx >= last_ll_orig_var_idx + 1);

	    // 1. set upper level index
	    // if ll_orig_idx and last_ll_orig_idx are consecutive, then nothing happens...
	    // otherwise every index in between is an upper level index
	    for (Index ul_orig_var_idx = last_ll_orig_var_idx + 1;
		 ul_orig_var_idx < ll_orig_var_idx;
		 ++ul_orig_var_idx)
	      {
		orig_var_idxs_to_ordered_var_idxs[ul_orig_var_idx] = ul_ordered_var_idx;
		++ul_ordered_var_idx;
	      }
	    // 2. set lower level index
	    orig_var_idxs_to_ordered_var_idxs[ll_orig_var_idx] = ll_ordered_var_idx;
	    ++ll_ordered_var_idx;
	    last_ll_orig_var_idx = ll_orig_var_idx;
	  }

	// get the rest, i.e., the indeces that are all greater then the ll var idxs
	for (Index ul_orig_var_idx = last_ll_orig_var_idx + 1;
	     ul_orig_var_idx < M_num_vars; ++ul_orig_var_idx)
	  {
	    orig_var_idxs_to_ordered_var_idxs[ul_orig_var_idx] = ul_ordered_var_idx;
	    ++ul_ordered_var_idx;
	  }

	return orig_var_idxs_to_ordered_var_idxs;

      } // get variable index conversion map


      /**
       *  @brief Construct and return a map that orders constraint (first upper, then lower level)
       */
      Index_Vector
      M_get_constraint_index_conversion_map()
      {
	Index_Vector orig_constraint_idxs_to_ordered_constraint_idxs(M_num_constrs);

	Index ul_ordered_constraint_idx = 0; // initial ul_ordered_idx
	Index ll_ordered_constraint_idx = M_ul_num_constrs; // initial ll_ordered_idx
	Index last_ll_orig_constraint_idx = -1;
	for (Index ll_orig_constraint_idx : M_ll_orig_constrs_idxs)
	  {
	    // I ensure, that the ll_idx in M_ll_orig_constrs_idxs are ordered
	    ensure(ll_orig_constraint_idx >= last_ll_orig_constraint_idx + 1);

	    // 1. set upper level index
	    // if ll_orig_idx and last_ll_orig_idx are consecutive, then nothing happens...
	    // otherwise every index in between is an upper level index
	    for (Index ul_orig_constraint_idx = last_ll_orig_constraint_idx + 1;
		 ul_orig_constraint_idx < ll_orig_constraint_idx;
		 ++ul_orig_constraint_idx)
	      {
		// get rid of constraint if it is empty
		const Count num_nz = ::highs::bilevel::util::hgs_constr_num_nz(M_mps_model, ul_orig_constraint_idx);
		if (num_nz == 0.0)
		  {
		    ::highs::bilevel::util::hgs_remove_constr(M_mps_model, ul_orig_constraint_idx);
		    M_ul_num_constrs -= 1;
		    M_num_constrs -= 1;
		  }
		else
		  {
		    orig_constraint_idxs_to_ordered_constraint_idxs[ul_orig_constraint_idx] = ul_ordered_constraint_idx;
		    ++ul_ordered_constraint_idx;
		  }
	      }
	    // 2. set lower level index
	    // get rid of constraint if it is empty
	    const Count num_nz = ::highs::bilevel::util::hgs_constr_num_nz(M_mps_model, ll_orig_constraint_idx);
	    if (num_nz == 0.0)
	      {
		::highs::bilevel::util::hgs_remove_constr(M_mps_model, ll_orig_constraint_idx);
		M_ll_num_constrs -= 1;
		M_num_constrs -= 1;
	      }
	    else
	      {
		orig_constraint_idxs_to_ordered_constraint_idxs[ll_orig_constraint_idx] = ll_ordered_constraint_idx;
		++ll_ordered_constraint_idx;
	      }
	    // update the last ll orig constraint index
	    last_ll_orig_constraint_idx = ll_orig_constraint_idx;
	  }

	// get the rest, i.e. the indeces that are all greater then the ll var idxs
	for (Index ul_orig_constraint_idx = last_ll_orig_constraint_idx + 1;
	     ul_orig_constraint_idx < M_num_constrs; ++ul_orig_constraint_idx)
	  {
	    // get rid of constraint if it is empty
	    const Count num_nz = ::highs::bilevel::util::hgs_constr_num_nz(M_mps_model, ul_orig_constraint_idx);
	    if (num_nz == 0.0)
	      {
		::highs::bilevel::util::hgs_remove_constr(M_mps_model, ul_orig_constraint_idx);
		M_ul_num_constrs -= 1;
		M_num_constrs -= 1;
	      }
	    else
	      {
		orig_constraint_idxs_to_ordered_constraint_idxs[ul_orig_constraint_idx] = ul_ordered_constraint_idx;
		++ul_ordered_constraint_idx;
	      }
	  }

	return orig_constraint_idxs_to_ordered_constraint_idxs;

      } // get constraint index conversion map


      /**
       *  @brief  This method collects all matrices and vectors for both objectives.
       */
      void
      M_objectives()
      {
	M_HuGu();
	M_HlGl();
	ensure(M_Hl.num_nonzeros() == 0); // Hl should be empty!
	M_cu_du();
	M_cl_dl();
	ensure(M_cl.num_nonzeros() == 0); // cl should be empty!
      }

      /**
       *  @brief Store all matrices and right hand sides.
       */
      void
      M_constraints()
      {
	// @todo: I could also use getConstrs here to get *all* constraints at once?!
	for (Index orig_constraint_idx = 0;
	     orig_constraint_idx < M_num_constrs;
	       ++ orig_constraint_idx)
	  {
	    // get constraint sense
	    const char sense = ::highs::bilevel::util::hgs_constr_sense(M_mps_model, orig_constraint_idx);

	    // get number of non-zeros to know array sizes
	    const Count num_nz = ::highs::bilevel::util::hgs_constr_num_nz(M_mps_model, orig_constraint_idx);

	    // if constraint is empty print warning!
	    // think about deleting these constraints
	    if (num_nz == 0)
	      {
		std::cout << "Warning: original constraint " << orig_constraint_idx
			  << " is empty."
			  << std::endl;
		break;
	      }

	    // get ordered constraint idx
	    const Index ordered_constraint_idx = M_orig_constraint_idx_to_ordered_constraint_idx[orig_constraint_idx];

	    /// read out the constraint
	    /// set up variable vectors and coefficient vectors
	    Index_Vector orig_var_idxs(num_nz);
	    Real_Vector coeffs(num_nz);
	    /// get constraint, i.e., fill arrays
	    ::highs::bilevel::util::hgs_lhs(M_mps_model, orig_constraint_idx, num_nz, orig_var_idxs, coeffs);

	    /// write the constraint to my data structure
	    for (Count pos = 0; pos < num_nz; ++pos)
	      {
		// get orig var idx
		Index orig_var_idx = orig_var_idxs[pos];
		// convert orig var idx to orderd var idx
		const Index ordered_var_idx = M_orig_var_idx_to_ordered_var_idx[orig_var_idx];
		// get coefficient
		const Real coeff = coeffs[pos];

		// sort it to correct matrix
		// upper level constraint...
		if (ordered_constraint_idx < M_ul_num_constrs)
		  {
		    const int sign = (sense == ::highs::bilevel::util::hgs_less_equal()) ? -1 : 1;
		    const Real signed_coeff = sign * coeff;
		    //  ...and upper level var: A
		    if (ordered_var_idx < M_ul_num_vars)
		      {
			M_A.add_entry(ordered_var_idx, ordered_constraint_idx, signed_coeff);
		      }
		    // ...and lower level var: B
		    else
		      {
			M_B.add_entry(ordered_var_idx, ordered_constraint_idx, signed_coeff);
		      }
		  }
		// lower level constraint...
		else
		  {
		    const int sign = (sense == ::highs::bilevel::util::hgs_greater_equal()) ? -1 : 1;
		    const Real signed_coeff = sign * coeff;
		    // ...and upper level var: C
		    if (ordered_var_idx < M_ul_num_vars)
		      {
			M_C.add_entry(ordered_var_idx, ordered_constraint_idx, signed_coeff);
		      }
		    // ...and lower level var: D
		    else
		      {
			M_D.add_entry(ordered_var_idx, ordered_constraint_idx, signed_coeff);
		      }
		  }
	      } // run through specific constraint

	    // store RHS vectors
	    const Real rhs = ::highs::bilevel::util::hgs_rhs(M_mps_model, orig_constraint_idx);
	    // upper level constraint: a
	    if ((rhs != 0) && (ordered_constraint_idx < M_ul_num_constrs))
	      {
		const int sign = (sense == ::highs::bilevel::util::hgs_less_equal()) ? -1 : 1;
		M_a.add_entry(ordered_constraint_idx, sign * rhs);
	      }
	    // lower level constraint: b
	    else if ((rhs != 0) && (ordered_constraint_idx >= M_ul_num_constrs))
	      {
		const int sign = (sense == ::highs::bilevel::util::hgs_greater_equal()) ? -1 : 1;
		M_b.add_entry(ordered_constraint_idx, sign * rhs);
	      }

	    // store constraint senses
	    // upper level
	    if (ordered_constraint_idx < M_ul_num_constrs)
	      {
		M_constraint_sense[ordered_constraint_idx] = (sense != ::highs::bilevel::util::hgs_equal()) ? ::highs::bilevel::util::hgs_greater_equal() : ::highs::bilevel::util::hgs_equal();
	      }
	    // lower level
	    else
	      {
		ensure(ordered_constraint_idx >= M_ul_num_constrs);
		M_constraint_sense[ordered_constraint_idx] = (sense != ::highs::bilevel::util::hgs_equal()) ? ::highs::bilevel::util::hgs_less_equal() : ::highs::bilevel::util::hgs_equal();
		if (sense != ::highs::bilevel::util::hgs_equal()) M_ll_num_complementarities++;
	      }

	  } // run through all constraints

      } // get all constraints

      /**
       *  @brief  Get some info on the linking vars like the bound range and variable type numbers.
       */
      void
      M_get_linking_vars_information()
      {
	M_min_lb_linking_vars = ::highs::bilevel::util::hgs_infinity();
	M_max_ub_linking_vars = -::highs::bilevel::util::hgs_infinity();
	for (Index ordered_var_idx : M_C.unique_cols())
	  {
	    Real lb = M_var_vector.lb(ordered_var_idx);
	    if (lb < M_min_lb_linking_vars) M_min_lb_linking_vars = lb;

	    Real ub = M_var_vector.ub(ordered_var_idx);
	    if (ub > M_max_ub_linking_vars) M_max_ub_linking_vars = ub;

	    char type = M_var_vector.type(ordered_var_idx);
	    if (type == ::highs::bilevel::util::hgs_integer()) M_link_num_integer_vars += 1;
	    if (type == ::highs::bilevel::util::hgs_binary()) M_link_num_binary_vars += 1;
	  }
      }

      void
      M_HuGu()
      {
	// get number of quadratic non-zeros in objective
	Count num_qnzs = ::highs::bilevel::util::hgs_num_qnzs(M_mps_model);

	// build vectors of appropriate size
	Index_Vector col_var_idxs(num_qnzs);
	Index_Vector row_var_idxs(num_qnzs);

	// fill vectors, i.e., get coeffs
	Real_Vector coeffs = ::highs::bilevel::util::hgs_qobj_coeffs(M_mps_model, num_qnzs, col_var_idxs, row_var_idxs);

	// get optimization sense
	int model_sense = ::highs::bilevel::util::hgs_model_sense(M_mps_model);

	// convert original variable indices to ordered variable indices
	Count col_pos = 0;
	for (Index idx : col_var_idxs)
	  {
	    col_var_idxs[col_pos] = M_orig_var_idx_to_ordered_var_idx[idx];
	    ++col_pos;
	  }
	Count row_pos = 0;
	for (Index idx : row_var_idxs)
	  {
	    row_var_idxs[row_pos] = M_orig_var_idx_to_ordered_var_idx[idx];
	    ++row_pos;
	  }

	M_quadratic_expression_to_matrices(M_Hu, M_Gu, col_var_idxs, row_var_idxs,
					   coeffs, model_sense);
      }

      void
      M_HlGl()
      {
	// HlGl is stored as a quadratic constraint
	// there is at most one quadratic constraint
	const Dimension num_q_constrs = ::highs::bilevel::util::hgs_num_qconstrs(M_mps_model);
	if (num_q_constrs == 1)
	  {
	    const Index q_const_idx = 0; // the only one qc has index 0

	    // get number of linear and quadratic non-zeros to specify array sizes
	    Count num_lnz(0), num_qnz(0);
	    ::highs::bilevel::util::hgs_qconstr_num_nz(M_mps_model, q_const_idx, num_lnz, num_qnz);
	    // ensure that QC holds no linear terms
	    ensure(num_lnz == 0);
	    Index_Vector l_var_idxs(num_lnz);
	    Real_Vector l_coeffs(num_lnz);
	    Index_Vector q_row_var_idxs(num_qnz);
	    Index_Vector q_col_var_idxs(num_qnz);
	    Real_Vector q_coeffs(num_qnz);

	    // according to the input format, the sense of the qc is always ">"
	    ensure(::highs::bilevel::util::hgs_qcsense(M_mps_model, q_const_idx) == ::highs::bilevel::util::hgs_greater_equal());

	    // optimization sense
	    // we want the lower level to be a maximization problem
	    // since M_ll_obj_sense == 1 means minimization, we have to turn this around
	    int sense = -M_ll_obj_sense;

	    // get coefficients
	    ::highs::bilevel::util::hgs_qlhs(M_mps_model, q_const_idx, num_lnz, l_var_idxs, l_coeffs,
			     num_qnz, q_row_var_idxs, q_col_var_idxs, q_coeffs);

	    // convert original variable indices to ordered variable indices
	    Count col_pos = 0;
	    for (Index idx : q_col_var_idxs)
	      {
		q_col_var_idxs[col_pos] = M_orig_var_idx_to_ordered_var_idx[idx];
		++col_pos;
	      }
	    Count row_pos = 0;
	    for (Index idx : q_row_var_idxs)
	      {
		q_row_var_idxs[row_pos] = M_orig_var_idx_to_ordered_var_idx[idx];
		++row_pos;
	      }

	    // build matrices
	    M_quadratic_expression_to_matrices(M_Hl, M_Gl, q_col_var_idxs, q_row_var_idxs,
					       q_coeffs, sense);
	  }

	else ensure(num_q_constrs == 0);
      }

      void
      M_cu_du()
      {
	IntValue ul_obj_sense = ::highs::bilevel::util::hgs_model_sense(M_mps_model);
	Real_Vector coeffs = ::highs::bilevel::util::hgs_obj_coeffs(M_mps_model, M_num_vars);
	for (Index orig_var_idx = 0; orig_var_idx < M_num_vars; ++orig_var_idx)
	  {
	    Index ordered_var_idx = M_orig_var_idx_to_ordered_var_idx[orig_var_idx];

	    Real coeff = ul_obj_sense * coeffs[orig_var_idx];
	    if (coeff != Real(0))
	      {
		// belongs to du
		if (ordered_var_idx >= M_ul_num_vars)
		  {
		    M_du.add_entry(ordered_var_idx, coeff);
		  }
		// belongs to cu
		else
		  {
		    ensure(ordered_var_idx < M_ul_num_vars);
		    M_cu.add_entry(ordered_var_idx, coeff);
		  }
	      }
	  }
      }

      void
      M_cl_dl()
      {

	for (Dimension pos = 0; pos < M_ll_num_vars; ++pos)
	  {
	    Index orig_var_idx = M_ll_orig_vars_idxs[pos];
	    Index ordered_var_idx = M_orig_var_idx_to_ordered_var_idx[orig_var_idx];
	    Real coeff = -1 * M_ll_obj_sense * M_ll_obj_coeffs[pos];
	    if (coeff != Real(0))
	      {
		M_dl.add_entry(ordered_var_idx, coeff);
	      }
	  }
      }


      /**
       *  @brief  Helper function to factorize quadratic gurobi expression to matrix conversion
       */
      void
      M_quadratic_expression_to_matrices(Sparse_Matrix& x_mat,
					 Sparse_Matrix& y_mat,
					 Index_Vector& col_var_idxs,
					 Index_Vector& row_var_idxs,
					 Real_Vector& coeffs,
					 IntValue sense)
      {

	for (Count i = 0; i < Count(coeffs.size()); i++)
	  {
	    Index row_var_idx = row_var_idxs[i];
	    Index col_var_idx = col_var_idxs[i];
	    if (row_var_idx >= M_ul_num_vars)
	      {
		// only y*y products are allowed
		ensure(col_var_idx >= M_ul_num_vars);

		// add entries
		// diagonal entry?
		if (col_var_idx == row_var_idx)
		  {
		    y_mat.add_entry(col_var_idx, row_var_idx, 2 * sense *coeffs[i]);
		  }
		else
		  {
		    // @todo: think about this!
		    // it doesn't really make sense to store only the (symmetric)
		    // upper triangle of this matrix because the user wants to
		    // iterate over all non-zero values without paying attention
		    // if the matrix is symmetric or not
		    y_mat.add_entry(col_var_idx, row_var_idx, sense * coeffs[i]);
		    y_mat.add_entry(row_var_idx, col_var_idx, sense * coeffs[i]);
		  }
	      }
	    // belongs to x_mat?
	    else
	      {
		// only x*x products are allowed
		ensure(row_var_idx < M_ul_num_vars);
		ensure(col_var_idx < M_ul_num_vars);
		if (col_var_idx == row_var_idx)
		  {
		    x_mat.add_entry(col_var_idx, row_var_idx, 2 * sense * coeffs[i]);
		  }
		else
		  {
		    x_mat.add_entry(col_var_idx, row_var_idx, sense * coeffs[i]);
		    x_mat.add_entry(row_var_idx, col_var_idx, sense * coeffs[i]);
		  }
	      }
	  }
      }


      // private members
      //@{
      std::string M_mps_filename;
      std::string M_aux_filename;
      Highs M_mps_model;

      // some general model sizes
      Dimension M_num_vars;
      Dimension M_ul_num_vars;
      Dimension M_ll_num_vars;
      Dimension M_num_constrs;
      Dimension M_ul_num_constrs;
      Dimension M_ll_num_constrs;
      Dimension M_ll_num_complementarities;

      // stuff for index conversion
      Index_Vector M_ll_orig_vars_idxs;   //< ll var indices (sorted, resolved from aux names)
      String_Vector M_ll_var_names;      //< ll var names from aux (used until resolved)
      String_Vector M_ll_constr_names;   //< ll constraint names from aux (used until resolved)
      Index_Vector M_orig_var_idx_to_ordered_var_idx;
      Index_Vector M_ll_orig_constrs_idxs; //< ll constraint indices (sorted, resolved from aux names)
      Index_Vector M_orig_constraint_idx_to_ordered_constraint_idx;

      // lower level objective things
      Real_Vector M_ll_obj_coeffs;
      IntValue M_ll_obj_sense;

      // vectors for ll variable bounds
      Index_Vector M_ul_var_with_lb_idxs;
      Index_Vector M_ul_var_with_ub_idxs;
      Index_Vector M_ll_var_with_lb_idxs;
      Index_Vector M_ll_var_with_ub_idxs;

      // all matrices and vectors
      Sparse_Matrix M_Hu;
      Sparse_Matrix M_Gu;
      Sparse_Matrix M_Hl;
      Sparse_Matrix M_Gl;
      Sparse_Vector M_cu;
      Sparse_Vector M_du;
      Sparse_Vector M_cl;
      Sparse_Vector M_dl;
      Sparse_Matrix M_A;
      Sparse_Matrix M_B;
      Sparse_Vector M_a;
      Sparse_Matrix M_C;
      Sparse_Matrix M_D;
      Sparse_Vector M_b;

      // aditional stuff for variables and constraints
      Variable_Vector M_var_vector;
      Char_Vector M_constraint_sense;

      // some more statistics
      Dimension M_ul_num_integer_vars;
      Dimension M_ul_num_binary_vars;
      Dimension M_ll_num_integer_vars;
      Dimension M_ll_num_binary_vars;
      Dimension M_link_num_integer_vars;
      Dimension M_link_num_binary_vars;
      Real M_min_lb_linking_vars;
      Real M_max_ub_linking_vars;
      //@}

    }; // class MPS_AUX_Factory<Problem>

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_MPS_AUX_FACTORY_CCT

// Local Variables:
// mode:C++
// End:
