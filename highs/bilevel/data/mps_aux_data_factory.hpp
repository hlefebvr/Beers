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
	: mps_model_(),
	  num_vars_(0),
	  ul_num_vars_(0),
	  ll_num_vars_(0),
	  num_constrs_(0),
	  ul_num_constrs_(0),
	  ll_num_constrs_(0),
	  ll_num_complementarities_(0),
	  ll_orig_vars_idxs_(),
	  ll_var_names_(),
	  ll_constr_names_(),
	  orig_var_idx_to_ordered_var_idx_(),
	  ll_orig_constrs_idxs_(),
	  orig_constraint_idx_to_ordered_constraint_idx_(),
	  ll_obj_coeffs_(),
	  ll_obj_sense_(0),
	  ul_var_with_lb_idxs_(),
	  ul_var_with_ub_idxs_(),
	  ll_var_with_lb_idxs_(),
	  ll_var_with_ub_idxs_(),
	  Hu_(),
	  Gu_(),
	  Hl_(),
	  Gl_(),
	  cu_(),
	  du_(),
	  cl_(),
	  dl_(),
	  A_(),
	  B_(),
	  a_(),
	  C_(),
	  D_(),
	  b_(),
	  var_vector_(),
	  constraint_sense_(),
	  ul_num_integer_vars_(0),
	  ul_num_binary_vars_(0),
	  ll_num_integer_vars_(0),
	  ll_num_binary_vars_(0),
	  link_num_integer_vars_(0),
	  link_num_binary_vars_(0),
	  min_lb_linking_vars_(),
	  max_ub_linking_vars_()
      {
	::highs::bilevel::util::hgs_init(mps_model_);
	aux_filename_ = aux_filename;
	mps_filename_ = mps_filename;
      }


      /**
       *  @brief This method casts all relevant data into a struct and returns it.
       */
      Instance_Data
      get_instance_data()
      {
	get_aux_data();

	get_mps_data();

	Instance_Data d;

	// store matrices and vectors
	d.Hu = Hu_;
	d.Gu = Gu_;
	d.cu = cu_;
	d.du = du_;
	d.A  = A_;
	d.B  = B_;
	d.a  = a_;
	d.Hl = Hl_;
	d.Gl = Gl_;
	d.cl = cl_;
	d.dl = dl_;
	d.C  = C_;
	d.D  = D_;
	d.b  = b_;

	// constraint sense
	d.constraint_sense = constraint_sense_;

	// variables
	d.primal_vars = var_vector_;

	// store some sizes
	d.num_primal_vars = ul_num_vars_ + ll_num_vars_;
	d.ul_num_primal_vars = ul_num_vars_;
	d.ll_num_primal_vars = ll_num_vars_;
	d.num_primal_constraints = ul_num_constrs_ + ll_num_constrs_;
	d.ul_num_primal_constraints = ul_num_constrs_;
	d.ll_num_primal_constraints = ll_num_constrs_;
	d.ll_num_complementarities = ll_num_complementarities_;

	// store some convenience vectors
	d.ul_var_with_lb_idxs = ul_var_with_lb_idxs_;
	d.ul_var_with_ub_idxs = ul_var_with_ub_idxs_;
	d.ll_var_with_lb_idxs = ll_var_with_lb_idxs_;
	d.ll_var_with_ub_idxs = ll_var_with_ub_idxs_;
	d.linking_vars_idxs   = C_.unique_cols();

	// store some values for stats
	d.min_lb_linking_vars   = min_lb_linking_vars_;
	d.max_ub_linking_vars   = max_ub_linking_vars_;
	d.ul_num_integer_vars   = ul_num_integer_vars_;
	d.ul_num_binary_vars	= ul_num_binary_vars_;
	d.ll_num_integer_vars	= ll_num_integer_vars_;
	d.ll_num_binary_vars	= ll_num_binary_vars_;
	d.link_num_integer_vars = link_num_integer_vars_;
	d.link_num_binary_vars	= link_num_binary_vars_;

	// store some more sizes for convenient access
	d.ul_num_var_with_lb = ul_var_with_lb_idxs_.size();
	d.ul_num_var_with_ub = ul_var_with_ub_idxs_.size();
	d.ll_num_var_with_lb = ll_var_with_lb_idxs_.size();
	d.ll_num_var_with_ub = ll_var_with_ub_idxs_.size();
	d.num_linking_variables = d.linking_vars_idxs.size();

	return d;
      }
      //@}


    private:

      /**
       *  @brief Get the data from the aux file.
       */
      void
      get_aux_data()
      {
	Aux_Data aux_data = util::AUX_File_Parser<Real, IntValue, Dimension, Count>::parse_aux_file(aux_filename_);
	ll_num_vars_ = aux_data.N();
	ll_num_constrs_ = aux_data.M();
	ll_var_names_ = aux_data.LL_var_names();
	ll_constr_names_ = aux_data.LL_constr_names();
	ll_obj_coeffs_ = aux_data.LO();
	ll_obj_sense_ = aux_data.OS();
      }

      /**
       *  @brief  Resolve lower-level variable and constraint names to MPS model indices.
       *          Must be called after ::highs::bilevel::util::hgs_read(mps_model_, ). Fills ll_orig_vars_idxs_ and
       *          ll_orig_constrs_idxs_ (sorted) and reorders ll_obj_coeffs_ to match.
       */
      void
      resolve_aux_names_to_indices()
      {
	std::map<std::string, Index> var_name_to_idx;
	for (Index j = 0; j < ::highs::bilevel::util::hgs_num_vars(mps_model_); ++j)
	  var_name_to_idx[::highs::bilevel::util::hgs_var_name(mps_model_, j)] = j;
	std::map<std::string, Index> constr_name_to_idx;
	for (Index i = 0; i < ::highs::bilevel::util::hgs_num_constrs(mps_model_); ++i)
	  constr_name_to_idx[::highs::bilevel::util::hgs_constr_name(mps_model_, i)] = i;

	std::vector<std::pair<Index, Real>> var_idx_coeff;
	var_idx_coeff.reserve(ll_var_names_.size());
	for (Dimension pos = 0; pos < ll_num_vars_; ++pos)
	  {
	    const std::string& name = ll_var_names_[pos];
	    auto it = var_name_to_idx.find(name);
	    if (it == var_name_to_idx.end())
	      {
		std::string e_where("MPS_AUX_Data_Factory");
		std::string e_msg = std::string("Lower-level variable name not found in instance: ") + name;
		throw highs::bilevel::util::Default_Exception(e_where, e_msg);
	      }
	    var_idx_coeff.push_back(std::make_pair(it->second, ll_obj_coeffs_[pos]));
	  }
	std::sort(var_idx_coeff.begin(), var_idx_coeff.end(),
		  [](const std::pair<Index, Real>& a, const std::pair<Index, Real>& b)
		  { return a.first < b.first; });
	ll_orig_vars_idxs_.clear();
	ll_orig_vars_idxs_.reserve(ll_num_vars_);
	ll_obj_coeffs_.clear();
	ll_obj_coeffs_.reserve(ll_num_vars_);
	for (const auto& p : var_idx_coeff)
	  {
	    ll_orig_vars_idxs_.push_back(p.first);
	    ll_obj_coeffs_.push_back(p.second);
	  }

	ll_orig_constrs_idxs_.clear();
	ll_orig_constrs_idxs_.reserve(ll_num_constrs_);
	for (Dimension pos = 0; pos < ll_num_constrs_; ++pos)
	  {
	    const std::string& name = ll_constr_names_[pos];
	    auto it = constr_name_to_idx.find(name);
	    if (it == constr_name_to_idx.end())
	      {
		std::string e_where("MPS_AUX_Data_Factory");
		std::string e_msg = std::string("Lower-level constraint name not found in instance: ") + name;
		throw highs::bilevel::util::Default_Exception(e_where, e_msg);
	      }
	    ll_orig_constrs_idxs_.push_back(it->second);
	  }
	std::sort(ll_orig_constrs_idxs_.begin(), ll_orig_constrs_idxs_.end());
      }

      /**
       *  @brief Get all data from the mps file.
       */
      void
      get_mps_data()
      {
	// 1. read mps-file
	::highs::bilevel::util::hgs_read(mps_model_, mps_filename_);

	// 2. resolve aux variable/constraint names to model indices (sorted)
	resolve_aux_names_to_indices();

	// 3. get missing basic model sizes
	num_vars_ = ::highs::bilevel::util::hgs_num_vars(mps_model_);
	ul_num_vars_ = num_vars_ - ll_num_vars_;
	num_constrs_ = ::highs::bilevel::util::hgs_num_constrs(mps_model_);
	ul_num_constrs_ = num_constrs_ - ll_num_constrs_;

	// 4. init some more stuff
	/// some resizing
	constraint_sense_.resize(num_constrs_, ::highs::bilevel::util::hgs_equal());
	/// get map to convert original variable indicies to ordered variable indices
	orig_var_idx_to_ordered_var_idx_ = get_variable_index_conversion_map();
	/// generate maps to reorder constraints
	orig_constraint_idx_to_ordered_constraint_idx_ = get_constraint_index_conversion_map();

	// 5. extract data from the (unordered) solver model
	objectives();
	constraints();
	vars();

	// 6. extract some additional info that can not be done on the fly...
	get_linking_vars_information();

      }

      /**
       *  @brief Getter for the variable vector containing lbs, ubs, types, names plus additional data.
       */
      void
      vars()
      {
	var_vector_.resize(num_vars_);
	for (Index orig_var_idx = 0; orig_var_idx < num_vars_; ++orig_var_idx)
	  {
	    // 0. get some variable data
	    Real lb = ::highs::bilevel::util::hgs_lb(mps_model_, orig_var_idx);
	    Real ub = ::highs::bilevel::util::hgs_ub(mps_model_, orig_var_idx);
	    char type = ::highs::bilevel::util::hgs_vtype(mps_model_, orig_var_idx);
	    std::string name = ::highs::bilevel::util::hgs_var_name(mps_model_, orig_var_idx);
	    // 1. Integer to Binary conversion
	    if (type == ::highs::bilevel::util::hgs_integer() && lb == 0 && ub == 1) type = ::highs::bilevel::util::hgs_binary();
	    if (type == ::highs::bilevel::util::hgs_integer() && lb == 0 && ub == 0) type = ::highs::bilevel::util::hgs_binary();
	    if (type == ::highs::bilevel::util::hgs_integer() && lb == 1 && ub == 1) type = ::highs::bilevel::util::hgs_binary();

	    // 2. store variables in variable vector
	    Index ordered_var_idx = orig_var_idx_to_ordered_var_idx_[orig_var_idx];
	    var_vector_.add_entry(ordered_var_idx, lb, ub, type, name);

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
		if (ordered_var_idx >= ul_num_vars_)
		  {
		    ll_var_with_lb_idxs_.push_back(ordered_var_idx);
		    ++ll_num_complementarities_;
		  }
		else ul_var_with_lb_idxs_.push_back(ordered_var_idx);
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
		if (ordered_var_idx >= ul_num_vars_)
		  {
		    ll_var_with_ub_idxs_.push_back(ordered_var_idx);
		    ++ll_num_complementarities_;
		  }
		else ul_var_with_ub_idxs_.push_back(ordered_var_idx);
	      }

	    // 4. count variable types
	    if (type == ::highs::bilevel::util::hgs_integer() && ordered_var_idx < ul_num_vars_) ul_num_integer_vars_  += 1;
	    if (type == ::highs::bilevel::util::hgs_integer() && ordered_var_idx >= ul_num_vars_) ll_num_integer_vars_  += 1;
	    if (type == ::highs::bilevel::util::hgs_binary() && ordered_var_idx < ul_num_vars_) ul_num_binary_vars_  += 1;
	    if (type == ::highs::bilevel::util::hgs_binary() && ordered_var_idx >= ul_num_vars_) ll_num_binary_vars_  += 1;
	  }
      }

      /**
       *  @brief Construct and return a map that orders variables (first upper, then lower level)
       */
      Index_Vector
      get_variable_index_conversion_map()
      {
	Index_Vector orig_var_idxs_to_ordered_var_idxs(num_vars_);

	Index ul_ordered_var_idx = 0; // initial ul_ordered_idx
	Index ll_ordered_var_idx = ul_num_vars_; // initial ll_ordered_idx
	Index last_ll_orig_var_idx = -1;
	for (Index ll_orig_var_idx : ll_orig_vars_idxs_)
	  {
	    // I ensure, that the ll_idx in ll_orig_vars_idxs_ are ordered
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
	     ul_orig_var_idx < num_vars_; ++ul_orig_var_idx)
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
      get_constraint_index_conversion_map()
      {
	Index_Vector orig_constraint_idxs_to_ordered_constraint_idxs(num_constrs_);

	Index ul_ordered_constraint_idx = 0; // initial ul_ordered_idx
	Index ll_ordered_constraint_idx = ul_num_constrs_; // initial ll_ordered_idx
	Index last_ll_orig_constraint_idx = -1;
	for (Index ll_orig_constraint_idx : ll_orig_constrs_idxs_)
	  {
	    // I ensure, that the ll_idx in ll_orig_constrs_idxs_ are ordered
	    ensure(ll_orig_constraint_idx >= last_ll_orig_constraint_idx + 1);

	    // 1. set upper level index
	    // if ll_orig_idx and last_ll_orig_idx are consecutive, then nothing happens...
	    // otherwise every index in between is an upper level index
	    for (Index ul_orig_constraint_idx = last_ll_orig_constraint_idx + 1;
		 ul_orig_constraint_idx < ll_orig_constraint_idx;
		 ++ul_orig_constraint_idx)
	      {
		// get rid of constraint if it is empty
		const Count num_nz = ::highs::bilevel::util::hgs_constr_num_nz(mps_model_, ul_orig_constraint_idx);
		if (num_nz == 0.0)
		  {
		    ::highs::bilevel::util::hgs_remove_constr(mps_model_, ul_orig_constraint_idx);
		    ul_num_constrs_ -= 1;
		    num_constrs_ -= 1;
		  }
		else
		  {
		    orig_constraint_idxs_to_ordered_constraint_idxs[ul_orig_constraint_idx] = ul_ordered_constraint_idx;
		    ++ul_ordered_constraint_idx;
		  }
	      }
	    // 2. set lower level index
	    // get rid of constraint if it is empty
	    const Count num_nz = ::highs::bilevel::util::hgs_constr_num_nz(mps_model_, ll_orig_constraint_idx);
	    if (num_nz == 0.0)
	      {
		::highs::bilevel::util::hgs_remove_constr(mps_model_, ll_orig_constraint_idx);
		ll_num_constrs_ -= 1;
		num_constrs_ -= 1;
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
	     ul_orig_constraint_idx < num_constrs_; ++ul_orig_constraint_idx)
	  {
	    // get rid of constraint if it is empty
	    const Count num_nz = ::highs::bilevel::util::hgs_constr_num_nz(mps_model_, ul_orig_constraint_idx);
	    if (num_nz == 0.0)
	      {
		::highs::bilevel::util::hgs_remove_constr(mps_model_, ul_orig_constraint_idx);
		ul_num_constrs_ -= 1;
		num_constrs_ -= 1;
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
      objectives()
      {
	HuGu();
	HlGl();
	ensure(Hl_.num_nonzeros() == 0); // Hl should be empty!
	cu_du();
	cl_dl();
	ensure(cl_.num_nonzeros() == 0); // cl should be empty!
      }

      /**
       *  @brief Store all matrices and right hand sides.
       */
      void
      constraints()
      {
	// @todo: I could also use getConstrs here to get *all* constraints at once?!
	for (Index orig_constraint_idx = 0;
	     orig_constraint_idx < num_constrs_;
	       ++ orig_constraint_idx)
	  {
	    // get constraint sense
	    const char sense = ::highs::bilevel::util::hgs_constr_sense(mps_model_, orig_constraint_idx);

	    // get number of non-zeros to know array sizes
	    const Count num_nz = ::highs::bilevel::util::hgs_constr_num_nz(mps_model_, orig_constraint_idx);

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
	    const Index ordered_constraint_idx = orig_constraint_idx_to_ordered_constraint_idx_[orig_constraint_idx];

	    /// read out the constraint
	    /// set up variable vectors and coefficient vectors
	    Index_Vector orig_var_idxs(num_nz);
	    Real_Vector coeffs(num_nz);
	    /// get constraint, i.e., fill arrays
	    ::highs::bilevel::util::hgs_lhs(mps_model_, orig_constraint_idx, num_nz, orig_var_idxs, coeffs);

	    /// write the constraint to my data structure
	    for (Count pos = 0; pos < num_nz; ++pos)
	      {
		// get orig var idx
		Index orig_var_idx = orig_var_idxs[pos];
		// convert orig var idx to orderd var idx
		const Index ordered_var_idx = orig_var_idx_to_ordered_var_idx_[orig_var_idx];
		// get coefficient
		const Real coeff = coeffs[pos];

		// sort it to correct matrix
		// upper level constraint...
		if (ordered_constraint_idx < ul_num_constrs_)
		  {
		    const int sign = (sense == ::highs::bilevel::util::hgs_less_equal()) ? -1 : 1;
		    const Real signed_coeff = sign * coeff;
		    //  ...and upper level var: A
		    if (ordered_var_idx < ul_num_vars_)
		      {
			A_.add_entry(ordered_var_idx, ordered_constraint_idx, signed_coeff);
		      }
		    // ...and lower level var: B
		    else
		      {
			B_.add_entry(ordered_var_idx, ordered_constraint_idx, signed_coeff);
		      }
		  }
		// lower level constraint...
		else
		  {
		    const int sign = (sense == ::highs::bilevel::util::hgs_greater_equal()) ? -1 : 1;
		    const Real signed_coeff = sign * coeff;
		    // ...and upper level var: C
		    if (ordered_var_idx < ul_num_vars_)
		      {
			C_.add_entry(ordered_var_idx, ordered_constraint_idx, signed_coeff);
		      }
		    // ...and lower level var: D
		    else
		      {
			D_.add_entry(ordered_var_idx, ordered_constraint_idx, signed_coeff);
		      }
		  }
	      } // run through specific constraint

	    // store RHS vectors
	    const Real rhs = ::highs::bilevel::util::hgs_rhs(mps_model_, orig_constraint_idx);
	    // upper level constraint: a
	    if ((rhs != 0) && (ordered_constraint_idx < ul_num_constrs_))
	      {
		const int sign = (sense == ::highs::bilevel::util::hgs_less_equal()) ? -1 : 1;
		a_.add_entry(ordered_constraint_idx, sign * rhs);
	      }
	    // lower level constraint: b
	    else if ((rhs != 0) && (ordered_constraint_idx >= ul_num_constrs_))
	      {
		const int sign = (sense == ::highs::bilevel::util::hgs_greater_equal()) ? -1 : 1;
		b_.add_entry(ordered_constraint_idx, sign * rhs);
	      }

	    // store constraint senses
	    // upper level
	    if (ordered_constraint_idx < ul_num_constrs_)
	      {
		constraint_sense_[ordered_constraint_idx] = (sense != ::highs::bilevel::util::hgs_equal()) ? ::highs::bilevel::util::hgs_greater_equal() : ::highs::bilevel::util::hgs_equal();
	      }
	    // lower level
	    else
	      {
		ensure(ordered_constraint_idx >= ul_num_constrs_);
		constraint_sense_[ordered_constraint_idx] = (sense != ::highs::bilevel::util::hgs_equal()) ? ::highs::bilevel::util::hgs_less_equal() : ::highs::bilevel::util::hgs_equal();
		if (sense != ::highs::bilevel::util::hgs_equal()) ll_num_complementarities_++;
	      }

	  } // run through all constraints

      } // get all constraints

      /**
       *  @brief  Get some info on the linking vars like the bound range and variable type numbers.
       */
      void
      get_linking_vars_information()
      {
	min_lb_linking_vars_ = ::highs::bilevel::util::hgs_infinity();
	max_ub_linking_vars_ = -::highs::bilevel::util::hgs_infinity();
	for (Index ordered_var_idx : C_.unique_cols())
	  {
	    Real lb = var_vector_.lb(ordered_var_idx);
	    if (lb < min_lb_linking_vars_) min_lb_linking_vars_ = lb;

	    Real ub = var_vector_.ub(ordered_var_idx);
	    if (ub > max_ub_linking_vars_) max_ub_linking_vars_ = ub;

	    char type = var_vector_.type(ordered_var_idx);
	    if (type == ::highs::bilevel::util::hgs_integer()) link_num_integer_vars_ += 1;
	    if (type == ::highs::bilevel::util::hgs_binary()) link_num_binary_vars_ += 1;
	  }
      }

      void
      HuGu()
      {
	// get number of quadratic non-zeros in objective
	Count num_qnzs = ::highs::bilevel::util::hgs_num_qnzs(mps_model_);

	// build vectors of appropriate size
	Index_Vector col_var_idxs(num_qnzs);
	Index_Vector row_var_idxs(num_qnzs);

	// fill vectors, i.e., get coeffs
	Real_Vector coeffs = ::highs::bilevel::util::hgs_qobj_coeffs(mps_model_, num_qnzs, col_var_idxs, row_var_idxs);

	// get optimization sense
	int model_sense = ::highs::bilevel::util::hgs_model_sense(mps_model_);

	// convert original variable indices to ordered variable indices
	Count col_pos = 0;
	for (Index idx : col_var_idxs)
	  {
	    col_var_idxs[col_pos] = orig_var_idx_to_ordered_var_idx_[idx];
	    ++col_pos;
	  }
	Count row_pos = 0;
	for (Index idx : row_var_idxs)
	  {
	    row_var_idxs[row_pos] = orig_var_idx_to_ordered_var_idx_[idx];
	    ++row_pos;
	  }

	quadratic_expression_to_matrices(Hu_, Gu_, col_var_idxs, row_var_idxs,
					   coeffs, model_sense);
      }

      void
      HlGl()
      {
	// HlGl is stored as a quadratic constraint
	// there is at most one quadratic constraint
	const Dimension num_q_constrs = ::highs::bilevel::util::hgs_num_qconstrs(mps_model_);
	if (num_q_constrs == 1)
	  {
	    const Index q_const_idx = 0; // the only one qc has index 0

	    // get number of linear and quadratic non-zeros to specify array sizes
	    Count num_lnz(0), num_qnz(0);
	    ::highs::bilevel::util::hgs_qconstr_num_nz(mps_model_, q_const_idx, num_lnz, num_qnz);
	    // ensure that QC holds no linear terms
	    ensure(num_lnz == 0);
	    Index_Vector l_var_idxs(num_lnz);
	    Real_Vector l_coeffs(num_lnz);
	    Index_Vector q_row_var_idxs(num_qnz);
	    Index_Vector q_col_var_idxs(num_qnz);
	    Real_Vector q_coeffs(num_qnz);

	    // according to the input format, the sense of the qc is always ">"
	    ensure(::highs::bilevel::util::hgs_qcsense(mps_model_, q_const_idx) == ::highs::bilevel::util::hgs_greater_equal());

	    // optimization sense
	    // we want the lower level to be a maximization problem
	    // since ll_obj_sense_ == 1 means minimization, we have to turn this around
	    int sense = -ll_obj_sense_;

	    // get coefficients
	    ::highs::bilevel::util::hgs_qlhs(mps_model_, q_const_idx, num_lnz, l_var_idxs, l_coeffs,
			     num_qnz, q_row_var_idxs, q_col_var_idxs, q_coeffs);

	    // convert original variable indices to ordered variable indices
	    Count col_pos = 0;
	    for (Index idx : q_col_var_idxs)
	      {
		q_col_var_idxs[col_pos] = orig_var_idx_to_ordered_var_idx_[idx];
		++col_pos;
	      }
	    Count row_pos = 0;
	    for (Index idx : q_row_var_idxs)
	      {
		q_row_var_idxs[row_pos] = orig_var_idx_to_ordered_var_idx_[idx];
		++row_pos;
	      }

	    // build matrices
	    quadratic_expression_to_matrices(Hl_, Gl_, q_col_var_idxs, q_row_var_idxs,
					       q_coeffs, sense);
	  }

	else ensure(num_q_constrs == 0);
      }

      void
      cu_du()
      {
	IntValue ul_obj_sense = ::highs::bilevel::util::hgs_model_sense(mps_model_);
	Real_Vector coeffs = ::highs::bilevel::util::hgs_obj_coeffs(mps_model_, num_vars_);
	for (Index orig_var_idx = 0; orig_var_idx < num_vars_; ++orig_var_idx)
	  {
	    Index ordered_var_idx = orig_var_idx_to_ordered_var_idx_[orig_var_idx];

	    Real coeff = ul_obj_sense * coeffs[orig_var_idx];
	    if (coeff != Real(0))
	      {
		// belongs to du
		if (ordered_var_idx >= ul_num_vars_)
		  {
		    du_.add_entry(ordered_var_idx, coeff);
		  }
		// belongs to cu
		else
		  {
		    ensure(ordered_var_idx < ul_num_vars_);
		    cu_.add_entry(ordered_var_idx, coeff);
		  }
	      }
	  }
      }

      void
      cl_dl()
      {

	for (Dimension pos = 0; pos < ll_num_vars_; ++pos)
	  {
	    Index orig_var_idx = ll_orig_vars_idxs_[pos];
	    Index ordered_var_idx = orig_var_idx_to_ordered_var_idx_[orig_var_idx];
	    Real coeff = -1 * ll_obj_sense_ * ll_obj_coeffs_[pos];
	    if (coeff != Real(0))
	      {
		dl_.add_entry(ordered_var_idx, coeff);
	      }
	  }
      }


      /**
       *  @brief  Helper function to factorize quadratic gurobi expression to matrix conversion
       */
      void
      quadratic_expression_to_matrices(Sparse_Matrix& x_mat,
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
	    if (row_var_idx >= ul_num_vars_)
	      {
		// only y*y products are allowed
		ensure(col_var_idx >= ul_num_vars_);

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
		ensure(row_var_idx < ul_num_vars_);
		ensure(col_var_idx < ul_num_vars_);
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
      std::string mps_filename_;
      std::string aux_filename_;
      Highs mps_model_;

      // some general model sizes
      Dimension num_vars_;
      Dimension ul_num_vars_;
      Dimension ll_num_vars_;
      Dimension num_constrs_;
      Dimension ul_num_constrs_;
      Dimension ll_num_constrs_;
      Dimension ll_num_complementarities_;

      // stuff for index conversion
      Index_Vector ll_orig_vars_idxs_;   //< ll var indices (sorted, resolved from aux names)
      String_Vector ll_var_names_;      //< ll var names from aux (used until resolved)
      String_Vector ll_constr_names_;   //< ll constraint names from aux (used until resolved)
      Index_Vector orig_var_idx_to_ordered_var_idx_;
      Index_Vector ll_orig_constrs_idxs_; //< ll constraint indices (sorted, resolved from aux names)
      Index_Vector orig_constraint_idx_to_ordered_constraint_idx_;

      // lower level objective things
      Real_Vector ll_obj_coeffs_;
      IntValue ll_obj_sense_;

      // vectors for ll variable bounds
      Index_Vector ul_var_with_lb_idxs_;
      Index_Vector ul_var_with_ub_idxs_;
      Index_Vector ll_var_with_lb_idxs_;
      Index_Vector ll_var_with_ub_idxs_;

      // all matrices and vectors
      Sparse_Matrix Hu_;
      Sparse_Matrix Gu_;
      Sparse_Matrix Hl_;
      Sparse_Matrix Gl_;
      Sparse_Vector cu_;
      Sparse_Vector du_;
      Sparse_Vector cl_;
      Sparse_Vector dl_;
      Sparse_Matrix A_;
      Sparse_Matrix B_;
      Sparse_Vector a_;
      Sparse_Matrix C_;
      Sparse_Matrix D_;
      Sparse_Vector b_;

      // aditional stuff for variables and constraints
      Variable_Vector var_vector_;
      Char_Vector constraint_sense_;

      // some more statistics
      Dimension ul_num_integer_vars_;
      Dimension ul_num_binary_vars_;
      Dimension ll_num_integer_vars_;
      Dimension ll_num_binary_vars_;
      Dimension link_num_integer_vars_;
      Dimension link_num_binary_vars_;
      Real min_lb_linking_vars_;
      Real max_ub_linking_vars_;
      //@}

    }; // class MPS_AUX_Factory<Problem>

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_MPS_AUX_FACTORY_CCT

// Local Variables:
// mode:C++
// End:
