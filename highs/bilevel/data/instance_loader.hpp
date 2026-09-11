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
#include <bilevel/data/env_flag.hpp>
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
	// idiom as the deleted HBS_VI_TIMING: the "instance load" figure hides
	// whether a slow load is the MPS parse, the aux parse or our own
	// post-processing.
	load_timing_ = ::highs::bilevel::util::hbs_env_on("HBS_LOAD_TIMING", false);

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
	stamp_load(t, "extract obj/rows/vars");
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
		  ll_var_with_lb_idxs_.push_back(ordered_var_idx);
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
		  ll_var_with_ub_idxs_.push_back(ordered_var_idx);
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
	// NOTE: this only READS mps_model_ and never removes rows from it --
	// deleting rows desyncs both this function's later num_nz lookups and
	// every ORIGINAL-index consumer downstream.  Skipping empty rows is
	// sufficient: constraints() independently re-checks num_nz==0.
	// (bug history: docs/misc.md)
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

	// Pass 1 (counting only): determine the FINAL ul/ll constraint counts
	// BEFORE assigning any lower-level ordered index -- LL indices must
	// start after ALL valid UL rows, and UL rows can appear both before
	// and after a given LL row in original order, so the final UL count
	// is unknown until the whole range is scanned once.
	// (bug history: docs/misc.md)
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
	// The lower-level quadratic objective (Hl/Gl) used to be read from a
	// quadratic constraint, but HiGHS does not support quadratic
	// constraints (hgs_num_qconstrs is hardcoded 0), so Hl_/Gl_ always
	// stay empty.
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
	// original model.  Counted per LEVEL below, once the ordered index is
	// known: an upper-level drop enlarges the leader's feasible set (warn),
	// a LOWER-level drop enlarges the FOLLOWER's, which changes phi(x)
	// itself -- every KKT row, the SD row and every lambda bound then
	// describe a different bilevel problem, so that one is refused.
	Count num_ranged_rows = 0;
	Count num_ranged_ll_rows = 0;
	std::string first_ranged_row_name;
	std::string first_ranged_ll_row_name;
	for (Index orig_constraint_idx = 0;
	     orig_constraint_idx < orig_num_constrs_;
	       ++ orig_constraint_idx)
	  {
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

	    // Ranged-row bookkeeping, split by level (see the note above).
	    if (::highs::bilevel::util::hgs_constr_is_ranged(mps_model_, orig_constraint_idx))
	      {
		if (num_ranged_rows == 0)
		  first_ranged_row_name = ::highs::bilevel::util::hgs_constr_name(mps_model_, orig_constraint_idx);
		++num_ranged_rows;
		if (ordered_constraint_idx >= ul_num_constrs_)
		  {
		    if (num_ranged_ll_rows == 0)
		      first_ranged_ll_row_name = ::highs::bilevel::util::hgs_constr_name(mps_model_, orig_constraint_idx);
		    ++num_ranged_ll_rows;
		  }
	      }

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
	      }

	  } // run through all constraints

	// A ranged LOWER-LEVEL row is not a relaxation we may solve and report:
	// dropping its lower side enlarges the FOLLOWER's feasible set, so the
	// optimal-value function phi(x) changes and the KKT reformulation, the
	// strong-duality row and every lambda bound characterize a DIFFERENT
	// bilevel problem.  The reported optimum can then be wrong in either
	// direction, with nothing downstream able to detect it.  Refuse the
	// instance instead of solving the wrong one.
	if (num_ranged_ll_rows > 0)
	  throw ::highs::bilevel::util::DefaultException(
	    "INSTANCE_LOADER::constraints",
	    std::to_string(num_ranged_ll_rows)
	    + " RANGED lower-level row(s) (e.g. row '" + first_ranged_ll_row_name
	    + "'). The loader normalizes every row to a single sense and keeps"
	      " only the upper side, which would change the follower's feasible"
	      " set and therefore the bilevel problem itself. Split these rows"
	      " into two one-sided rows in the input model.");

	if (num_ranged_rows > 0)
	  {
	    std::cerr << "WARNING: " << num_ranged_rows
		      << " RANGED upper-level row(s) in the original model "
		      << "(e.g. row '" << first_ranged_row_name
		      << "'): the loader normalizes every row to a single "
		      << "sense and keeps only the UPPER side (<= row_upper); "
		      << "the lower sides of these rows are DROPPED.  The "
		      << "leader's feasible set is ENLARGED, so the reported "
		      << "solution may be infeasible for the original model."
		      << std::endl;
	  }

      } // get all constraints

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
      cu_du()
      {
	IntValue ul_obj_sense = ::highs::bilevel::util::hgs_model_sense(mps_model_);
	RealVector coeffs = ::highs::bilevel::util::hgs_obj_coeffs(mps_model_, num_vars_);
	// The objective CONSTANT gets the same sense treatment as the
	// coefficients below.  It was previously never read, so any instance
	// whose .mps puts an RHS entry on the objective row had its optimum
	// reported off by exactly this amount.
	ul_obj_const_ = ul_obj_sense
	  * ::highs::bilevel::util::hgs_obj_offset(mps_model_);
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
		    // both triangles stored so consumers can iterate all nonzeros
		    // without symmetry-awareness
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
      IndexVector& ll_var_with_lb_idxs_ = result_.ll_var_with_lb_idxs;
      IndexVector& ll_var_with_ub_idxs_ = result_.ll_var_with_ub_idxs;

      // all matrices and vectors
      SparseMatrix& Hu_ = result_.Hu;
      SparseMatrix& Gu_ = result_.Gu;
      SparseMatrix& Hl_ = result_.Hl;
      SparseMatrix& Gl_ = result_.Gl;
      SparseVector& cu_ = result_.cu;
      SparseVector& du_ = result_.du;
      Real& ul_obj_const_ = result_.ul_obj_const;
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
      //@}

    }; // class InstanceLoader

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_INSTANCE_LOADER_CCT

// Local Variables:
// mode:C++
// End:
