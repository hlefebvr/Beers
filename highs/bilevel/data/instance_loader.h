// -----------------------------------------------------------------------------
/// @file
/// @brief  Loads a bilevel instance in MPS+AUX format directly into an
///         InstanceData (parse aux + read MPS + resolve names to indices).
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
/// @author  Fränk Plein
// -----------------------------------------------------------------------------

#ifndef UTIL_INSTANCE_LOADER_H
#define UTIL_INSTANCE_LOADER_H 1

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
#include <bilevel/data/highs_model_ops.h>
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

      using SparseVector   = highs::bilevel::util::SparseVector;
      using SparseMatrix   = highs::bilevel::util::SparseMatrix;
      using VariableVector = highs::bilevel::util::VariableVector;

      using InstanceData = highs::bilevel::util::InstanceData;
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
      get_instance_data();
      //@}


    private:

      /**
       *  @brief Get the data from the aux file.
       */
      void
      get_aux_data();

      /**
       *  @brief  Resolve lower-level variable and constraint names to MPS model indices.
       *          Must be called after ::highs::bilevel::util::hgs_read(mps_model_, ). Fills ll_orig_vars_idxs_ and
       *          ll_orig_constrs_idxs_ (sorted) and reorders ll_obj_coeffs_ to match.
       */
      void
      resolve_aux_names_to_indices();

      /**
       *  @brief Get all data from the mps file.
       */
      void
      get_mps_data();

      // Print one "  [load] <label> <secs>" line under HBS_LOAD_TIMING and
      // return the new reference point; a no-op returning `from` otherwise.
      std::chrono::steady_clock::time_point
      stamp_load(std::chrono::steady_clock::time_point from, const char* label);

      /**
       *  @brief Getter for the variable vector containing lbs, ubs, types, names plus additional data.
       */
      void
      vars();

      /**
       *  @brief Construct and return a map that orders variables (first upper, then lower level)
       */
      IndexVector
      get_variable_index_conversion_map(); // get variable index conversion map


      /**
       *  @brief Construct and return a map that orders constraint (first upper, then lower level)
       */
      IndexVector
      get_constraint_index_conversion_map(const ::highs::bilevel::util::HgsAllConstrsLhs& all_constrs_lhs); // get constraint index conversion map


      /**
       *  @brief  This method collects all matrices and vectors for both objectives.
       */
      void
      objectives();

      /**
       *  @brief Store all matrices and right hand sides.
       */
      void
      constraints(const ::highs::bilevel::util::HgsAllConstrsLhs& all_constrs_lhs); // get all constraints

      void
      HuGu();

      void
      cu_du();

      void
      cl_dl();


      /**
       *  @brief  Helper function to factorize quadratic Highs expression to matrix conversion
       */
      void
      quadratic_expression_to_matrices(SparseMatrix& x_mat,
					 SparseMatrix& y_mat,
					 IndexVector& col_var_idxs,
					 IndexVector& row_var_idxs,
					 RealVector& coeffs,
					 IntValue sense);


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
#endif // UTIL_INSTANCE_LOADER_H

// Local Variables:
// mode:C++
// End:
