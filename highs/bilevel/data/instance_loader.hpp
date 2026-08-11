// -----------------------------------------------------------------------------
/// @file
/// @brief  Loads a bilevel instance in MPS+AUX format directly into an
///         InstanceData (parse aux + read MPS + resolve names to indices).
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
/// @author  Fränk Plein
// -----------------------------------------------------------------------------

#ifndef UTIL_INSTANCE_LOADER_CCT
#define UTIL_INSTANCE_LOADER_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <map>
#include <set>
#include <vector>
#include <iostream>
#include <iomanip>
#include <chrono>
#include <cstdlib>
#include <algorithm> // for std::find

#include <bilevel/data/aux_file_parser.hpp>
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
    class InstanceLoader
    {
    public:

      /** @name  Type definitions. */
      //@{

      using Real      = double;
      using IntValue  = int;
      using Index     = int;
      using Dimension = int;
      using Count     = int;

      using RealVector   = std::vector<double>;
      using IndexVector  = std::vector<int>;
      using CharVector   = std::vector<char>;
      using StringVector = std::vector<std::string>;

      using SparseVector   = highs::bilevel::util::SparseVector<double, int, int>;
      using SparseMatrix   = highs::bilevel::util::SparseMatrix<double, int, int>;
      using VariableVector = highs::bilevel::util::VariableVector<double, int, int>;

      using InstanceData = highs::bilevel::util::InstanceData<double, int, int>;
      //@}

      InstanceLoader() {};

      InstanceLoader(const std::string& mps_filename,
			   const std::string& aux_filename)
	: mps_model_(),
	  num_vars_(0),
	  ul_num_vars_(0),
	  ll_num_vars_(0),
	  num_constrs_(0),
	  ul_num_constrs_(0),
	  ll_num_constrs_(0),
	  orig_num_constrs_(0),
	  ll_orig_vars_idxs_(),
	  ll_var_names_(),
	  ll_constr_names_(),
	  orig_var_idx_to_ordered_var_idx_(),
	  ll_orig_constrs_idxs_(),
	  orig_constraint_idx_to_ordered_constraint_idx_(),
	  ll_obj_coeffs_(),
	  ll_obj_sense_(0)
      {
	::highs::bilevel::util::hgs_init(mps_model_);
	aux_filename_ = aux_filename;
	mps_filename_ = mps_filename;
      }


      /**
       *  @brief This method casts all relevant data into a struct and returns it.
       */
      InstanceData
      get_instance_data()
      {
	// Per-step wall times of the load phase (HBS_LOAD_TIMING=1), same
	// idiom as HBS_VI_TIMING: the headline "instance load" figure hides
	// whether a slow load is the MPS parse, the aux parse or our own
	// post-processing.
	load_timing_ = std::getenv("HBS_LOAD_TIMING") != nullptr;

	const auto t0 = std::chrono::steady_clock::now();
	get_aux_data();
	stamp_load(t0, "aux parse");

	get_mps_data();

	// The matrices, vectors, index lists and stats have already been written
	// straight into result_ (the members above are references into it).  Only
	// the derived sizes remain to be filled in.
	result_.num_primal_vars           = ul_num_vars_ + ll_num_vars_;
	result_.ul_num_primal_vars        = ul_num_vars_;
	result_.ll_num_primal_vars        = ll_num_vars_;
	result_.num_primal_constraints    = ul_num_constrs_ + ll_num_constrs_;
	result_.ul_num_primal_constraints = ul_num_constrs_;
	result_.ll_num_primal_constraints = ll_num_constrs_;

	result_.linking_vars_idxs   = result_.C.unique_cols();

	result_.ul_num_var_with_lb  = ul_var_with_lb_idxs_.size();
	result_.ul_num_var_with_ub  = ul_var_with_ub_idxs_.size();
	result_.ll_num_var_with_lb  = ll_var_with_lb_idxs_.size();
	result_.ll_num_var_with_ub  = ll_var_with_ub_idxs_.size();
	result_.num_linking_variables = result_.linking_vars_idxs.size();

	return std::move(result_);
      }
      //@}


    private:

      /**
       *  @brief Get the data from the aux file.
       */
      void
      get_aux_data()
      {
	util::AUXFileParser<Real, IntValue, Dimension, Count>::parse_aux_file(
	  aux_filename_, ll_num_vars_, ll_num_constrs_, ll_var_names_,
	  ll_constr_names_, ll_obj_coeffs_, ll_obj_sense_);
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
		std::string e_where("InstanceLoader");
		std::string e_msg = std::string("Lower-level variable name not found in instance: ") + name;
		throw highs::bilevel::util::DefaultException(e_where, e_msg);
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
		std::string e_where("InstanceLoader");
		std::string e_msg = std::string("Lower-level constraint name not found in instance: ") + name;
		throw highs::bilevel::util::DefaultException(e_where, e_msg);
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
	auto t = std::chrono::steady_clock::now();

	// 1. read mps-file
	::highs::bilevel::util::hgs_read(mps_model_, mps_filename_);
	t = stamp_load(t, "MPS read");

	// 2. resolve aux variable/constraint names to model indices (sorted)
	resolve_aux_names_to_indices();
	t = stamp_load(t, "name resolution");

	// 3. get missing basic model sizes
	num_vars_ = ::highs::bilevel::util::hgs_num_vars(mps_model_);
	ul_num_vars_ = num_vars_ - ll_num_vars_;
	num_constrs_ = ::highs::bilevel::util::hgs_num_constrs(mps_model_);
	orig_num_constrs_ = num_constrs_;
	ul_num_constrs_ = num_constrs_ - ll_num_constrs_;

	// 4. init some more stuff
	/// some resizing
	constraint_sense_.resize(num_constrs_, ::highs::bilevel::util::hgs_equal());
	/// get map to convert original variable indicies to ordered variable indices
	orig_var_idx_to_ordered_var_idx_ = get_variable_index_conversion_map();
	/// Fetch every row's sparsity pattern in one bulk call (not one
	/// Highs::getRows call per row -- see hgs_all_constrs_lhs). mps_model_
	/// is never mutated after this point (get_constraint_index_conversion_map
	/// no longer removes rows), so a single fetch here is valid for both
	/// that function and constraints() below.
	const ::highs::bilevel::util::HgsAllConstrsLhs all_constrs_lhs =
	  ::highs::bilevel::util::hgs_all_constrs_lhs(mps_model_);
	/// generate maps to reorder constraints
	orig_constraint_idx_to_ordered_constraint_idx_ = get_constraint_index_conversion_map(all_constrs_lhs);
	t = stamp_load(t, "index maps + row fetch");

	// 5. extract data from the (unordered) solver model
	objectives();
	constraints(all_constrs_lhs);
	vars();
	t = stamp_load(t, "extract obj/rows/vars");

	// 6. extract some additional info that can not be done on the fly...
	get_linking_vars_information();
	stamp_load(t, "linking vars");
      }

      // Print one "  [load] <label> <secs>" line under HBS_LOAD_TIMING and
      // return the new reference point; a no-op returning `from` otherwise.
      std::chrono::steady_clock::time_point
      stamp_load(std::chrono::steady_clock::time_point from, const char* label)
      {
	if (!load_timing_) return from;
	const auto now = std::chrono::steady_clock::now();
	// Restore cout's flags/precision afterwards: left/fixed/precision are
	// sticky, and this writes to the same stream the solver reports use.
	const std::ios_base::fmtflags flags = std::cout.flags();
	const std::streamsize prec = std::cout.precision();
	std::cout << "  [load] " << std::left << std::setw(24) << label
		  << std::fixed << std::setprecision(3)
		  << std::chrono::duration<double>(now - from).count() << " s\n";
	std::cout.flags(flags);
	std::cout.precision(prec);
	return now;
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
      IndexVector
      get_variable_index_conversion_map()
      {
	IndexVector orig_var_idxs_to_ordered_var_idxs(num_vars_);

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
      IndexVector
      get_constraint_index_conversion_map(const ::highs::bilevel::util::HgsAllConstrsLhs& all_constrs_lhs)
      {
	// NOTE: this only READS mps_model_ (via all_constrs_lhs) and never
	// removes rows from it. hgs_remove_constr physically deletes a row
	// and shifts every subsequent row's index down by one; empty rows
	// used to be removed here as they were found, which (a) desynced
	// every later hgs_constr_num_nz call in THIS function from the row
	// it intended to touch once any earlier row had been removed, and
	// (b) left mps_model_'s physical row layout permanently misaligned
	// with orig_constraint_idx_to_ordered_constraint_idx_'s ORIGINAL-
	// index keys for every function running after this one (constraints()
	// below iterates original indices against mps_model_ and looks up
	// this same map -- both assume original, unshifted indices). Both
	// manifested downstream as HiGHS "Interval [...] out of range" and
	// duplicate-column-index errors on addConstrs. Skipping empty rows
	// (rather than deleting them) is sufficient: constraints() already
	// independently re-checks num_nz==0 and skips such rows, so they
	// simply never reach the sparse A_/B_/C_/D_ matrices or model_builder.
	const Index original_num_constrs = num_constrs_;
	IndexVector orig_constraint_idxs_to_ordered_constraint_idxs(original_num_constrs);

	// Visits every original constraint index exactly once, in "upper-level
	// gap, then this lower-level index, ... , trailing upper-level gap"
	// order -- classifying each as lower-level (true) or upper-level
	// (false) via ll_orig_constrs_idxs_ membership. Shared by both passes
	// below so their traversal order can never drift apart.
	auto for_each_original_index = [&](auto&& visit)
	  {
	    Index last_ll_orig_constraint_idx = -1;
	    for (Index ll_orig_constraint_idx : ll_orig_constrs_idxs_)
	      {
		// I ensure, that the ll_idx in ll_orig_constrs_idxs_ are ordered
		ensure(ll_orig_constraint_idx >= last_ll_orig_constraint_idx + 1);
		for (Index ul_orig_constraint_idx = last_ll_orig_constraint_idx + 1;
		     ul_orig_constraint_idx < ll_orig_constraint_idx;
		     ++ul_orig_constraint_idx)
		  visit(ul_orig_constraint_idx, false);
		visit(ll_orig_constraint_idx, true);
		last_ll_orig_constraint_idx = ll_orig_constraint_idx;
	      }
	    // the rest, i.e. the indeces that are all greater than the ll idxs
	    for (Index ul_orig_constraint_idx = last_ll_orig_constraint_idx + 1;
		 ul_orig_constraint_idx < original_num_constrs; ++ul_orig_constraint_idx)
	      visit(ul_orig_constraint_idx, false);
	  };

	// Pass 1 (counting only, no ordered-index assignment yet): determine
	// the FINAL ul_num_constrs_/ll_num_constrs_/num_constrs_, i.e. how many
	// of each survive after skipping empty rows. This has to happen before
	// any lower-level ordered index is assigned: lower-level indices are
	// supposed to start immediately after ALL valid upper-level ones, but
	// upper-level rows can appear both before AND after a given lower-
	// level row in original-index order (interleaved gaps, plus the
	// trailing block) -- so the final upper-level count isn't known until
	// the whole original range has been scanned once. Assigning lower-
	// level indices from the STARTING (pre-reduction) ul_num_constrs_, as
	// this used to, leaves a gap the size of however many empty upper-
	// level rows exist -- every lower-level ordered index (and everything
	// computed from it downstream, e.g. add_linearized_sd_to's lambda-dual
	// indices) then lands that many positions too high, eventually
	// colliding with the lambda-lb-dual block.
	for_each_original_index([&](Index orig_idx, bool is_ll)
	  {
	    if (all_constrs_lhs.num_nz(orig_idx) == 0)
	      {
		if (is_ll) ll_num_constrs_ -= 1;
		else       ul_num_constrs_ -= 1;
		num_constrs_ -= 1;
	      }
	  });

	// Pass 2 (assignment): ul_num_constrs_ now holds its FINAL value, so
	// the lower-level block can correctly start right after it.
	Index ul_ordered_constraint_idx = 0;
	Index ll_ordered_constraint_idx = ul_num_constrs_;
	for_each_original_index([&](Index orig_idx, bool is_ll)
	  {
	    if (all_constrs_lhs.num_nz(orig_idx) == 0) return; // skip empty (see note above)
	    if (is_ll)
	      orig_constraint_idxs_to_ordered_constraint_idxs[orig_idx] = ll_ordered_constraint_idx++;
	    else
	      orig_constraint_idxs_to_ordered_constraint_idxs[orig_idx] = ul_ordered_constraint_idx++;
	  });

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
      constraints(const ::highs::bilevel::util::HgsAllConstrsLhs& all_constrs_lhs)
      {
	// NOTE: iterates orig_num_constrs_ (the ORIGINAL row count), not
	// num_constrs_ (already reduced by get_constraint_index_conversion_map)
	// -- mps_model_ is never physically shrunk, so its rows are still at
	// their original indices; see get_constraint_index_conversion_map().
	// Row data comes from the single bulk fetch in get_mps_data() rather
	// than a per-row Highs::getRows call (see hgs_all_constrs_lhs).
	// RANGED rows (both bounds finite, lb != ub) cannot be represented in
	// the single-sense normalization below: hgs_constr_sense/hgs_rhs map
	// them to '<' with rhs = row_upper, dropping the LOWER side of the
	// original model.  Count them and warn loudly once per model so no
	// one solves a silently relaxed model.
	Count num_ranged_rows = 0;
	std::string first_ranged_row_name;
	for (Index orig_constraint_idx = 0;
	     orig_constraint_idx < orig_num_constrs_;
	       ++ orig_constraint_idx)
	  {
	    if (::highs::bilevel::util::hgs_constr_is_ranged(mps_model_, orig_constraint_idx))
	      {
		if (num_ranged_rows == 0)
		  first_ranged_row_name = ::highs::bilevel::util::hgs_constr_name(mps_model_, orig_constraint_idx);
		++num_ranged_rows;
	      }

	    // get constraint sense
	    const char sense = ::highs::bilevel::util::hgs_constr_sense(mps_model_, orig_constraint_idx);

	    // get number of non-zeros to know array sizes
	    const Count num_nz = all_constrs_lhs.num_nz(orig_constraint_idx);

	    // if constraint is empty print warning!
	    // think about deleting these constraints
	    if (num_nz == 0)
	      {
		std::cout << "Warning: original constraint " << orig_constraint_idx
			  << " is empty."
			  << std::endl;
		continue;
	      }

	    // get ordered constraint idx
	    const Index ordered_constraint_idx = orig_constraint_idx_to_ordered_constraint_idx_[orig_constraint_idx];

	    /// read out the constraint: slice directly into the bulk-fetched
	    /// arrays instead of an extra per-row getRows call
	    const int row_begin = all_constrs_lhs.row_start[orig_constraint_idx];
	    IndexVector orig_var_idxs(all_constrs_lhs.var_idxs.begin() + row_begin,
				      all_constrs_lhs.var_idxs.begin() + row_begin + num_nz);
	    RealVector coeffs(all_constrs_lhs.coeffs.begin() + row_begin,
			      all_constrs_lhs.coeffs.begin() + row_begin + num_nz);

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

	if (num_ranged_rows > 0)
	  {
	    std::cerr << "WARNING: " << num_ranged_rows
		      << " RANGED row(s) in the original model (e.g. row '"
		      << first_ranged_row_name
		      << "'): the loader normalizes every row to a single "
		      << "sense and keeps only the UPPER side (<= row_upper); "
		      << "the lower sides of these rows are DROPPED.  The "
		      << "model being solved is a RELAXATION of the original."
		      << std::endl;
	  }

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
	IndexVector col_var_idxs(num_qnzs);
	IndexVector row_var_idxs(num_qnzs);

	// fill vectors, i.e., get coeffs
	RealVector coeffs = ::highs::bilevel::util::hgs_qobj_coeffs(mps_model_, num_qnzs, col_var_idxs, row_var_idxs);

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
	    IndexVector l_var_idxs(num_lnz);
	    RealVector l_coeffs(num_lnz);
	    IndexVector q_row_var_idxs(num_qnz);
	    IndexVector q_col_var_idxs(num_qnz);
	    RealVector q_coeffs(num_qnz);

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
	RealVector coeffs = ::highs::bilevel::util::hgs_obj_coeffs(mps_model_, num_vars_);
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
       *  @brief  Helper function to factorize quadratic Highs expression to matrix conversion
       */
      void
      quadratic_expression_to_matrices(SparseMatrix& x_mat,
					 SparseMatrix& y_mat,
					 IndexVector& col_var_idxs,
					 IndexVector& row_var_idxs,
					 RealVector& coeffs,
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
      // The product is built directly into result_; the fields below are
      // references INTO it, so the parse steps write straight into the
      // InstanceData -- no separate mirror storage, no wholesale copy.
      InstanceData result_;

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
      // num_constrs_ before get_constraint_index_conversion_map() reduces it
      // by however many empty rows it finds; constraints() must iterate the
      // ORIGINAL row range against mps_model_ (which is never physically
      // shrunk -- see get_constraint_index_conversion_map()), so it cannot
      // reuse the by-then-reduced num_constrs_ as its loop bound.
      Dimension orig_num_constrs_;
      Dimension& ll_num_complementarities_ = result_.ll_num_complementarities;

      // stuff for index conversion
      IndexVector ll_orig_vars_idxs_;   //< ll var indices (sorted, resolved from aux names)
      StringVector ll_var_names_;      //< ll var names from aux (used until resolved)
      StringVector ll_constr_names_;   //< ll constraint names from aux (used until resolved)
      IndexVector orig_var_idx_to_ordered_var_idx_;
      IndexVector ll_orig_constrs_idxs_; //< ll constraint indices (sorted, resolved from aux names)
      IndexVector orig_constraint_idx_to_ordered_constraint_idx_;

      // lower level objective things
      RealVector ll_obj_coeffs_;
      IntValue ll_obj_sense_;

      // HBS_LOAD_TIMING: per-step wall times of the load phase
      bool load_timing_ = false;

      // vectors for ll variable bounds
      IndexVector& ul_var_with_lb_idxs_ = result_.ul_var_with_lb_idxs;
      IndexVector& ul_var_with_ub_idxs_ = result_.ul_var_with_ub_idxs;
      IndexVector& ll_var_with_lb_idxs_ = result_.ll_var_with_lb_idxs;
      IndexVector& ll_var_with_ub_idxs_ = result_.ll_var_with_ub_idxs;

      // all matrices and vectors
      SparseMatrix& Hu_ = result_.Hu;
      SparseMatrix& Gu_ = result_.Gu;
      SparseMatrix& Hl_ = result_.Hl;
      SparseMatrix& Gl_ = result_.Gl;
      SparseVector& cu_ = result_.cu;
      SparseVector& du_ = result_.du;
      SparseVector& cl_ = result_.cl;
      SparseVector& dl_ = result_.dl;
      SparseMatrix& A_ = result_.A;
      SparseMatrix& B_ = result_.B;
      SparseVector& a_ = result_.a;
      SparseMatrix& C_ = result_.C;
      SparseMatrix& D_ = result_.D;
      SparseVector& b_ = result_.b;

      // aditional stuff for variables and constraints
      VariableVector& var_vector_ = result_.primal_vars;
      CharVector& constraint_sense_ = result_.constraint_sense;

      // some more statistics
      Dimension& ul_num_integer_vars_ = result_.ul_num_integer_vars;
      Dimension& ul_num_binary_vars_ = result_.ul_num_binary_vars;
      Dimension& ll_num_integer_vars_ = result_.ll_num_integer_vars;
      Dimension& ll_num_binary_vars_ = result_.ll_num_binary_vars;
      Dimension& link_num_integer_vars_ = result_.link_num_integer_vars;
      Dimension& link_num_binary_vars_ = result_.link_num_binary_vars;
      Real& min_lb_linking_vars_ = result_.min_lb_linking_vars;
      Real& max_ub_linking_vars_ = result_.max_ub_linking_vars;
      //@}

    }; // class InstanceLoader

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_INSTANCE_LOADER_CCT

// Local Variables:
// mode:C++
// End:
