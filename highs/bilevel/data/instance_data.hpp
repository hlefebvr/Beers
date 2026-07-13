// -----------------------------------------------------------------------------
/// @file
/// @brief  General instance data struct for a MIQP-QP bilevel problem.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_INSTANCE_DATA_CCT
#define UTIL_INSTANCE_DATA_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <vector>

#include <bilevel/data/sparse_matrix.hpp>
#include <bilevel/data/sparse_vector.hpp>
#include <bilevel/data/variable_vector.hpp>
#include "bilevel/data/default_exception.hpp"

#include <string>
#include <sstream>
#include <fstream>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace bilevel_solver
{
  namespace util
  {

    /**
     * @brief  Instance data struct for MIQP-QP bilevel problems.
     *         It holds all data for problems of the form:
     *         min  0.5 x^T H_u x + c_u^T x + 0.5 y^T G_u y + d_u^T y
     *         s.t. Ax + By >= a
     *              min  0.5 x^T H_l x + c_l^T x + 0.5 y^T G_l y + d_l^T y
     *              s.t. Cx + Dy <= b
     *
     */
    template<typename T_Real, typename T_Dimension, typename T_Count>
    class Instance_Data
    {
      /** @name  Type definitions. */
      //@{
      using Real      = T_Real;
      using Dimension = T_Dimension;
      using Count     = T_Count;
      using Index     = Dimension;

      using Index_Vector = std::vector<Index>;
      using Real_Vector  = std::vector<Real>;
      using Char_Vector  = std::vector<char>;

      using Sparse_Matrix   = bilevel_solver::util::Sparse_Matrix<Real, Dimension, Count>;
      using Sparse_Vector   = bilevel_solver::util::Sparse_Vector<Real, Dimension, Count>;
      using Variable_Vector = bilevel_solver::util::Variable_Vector<Real, Dimension, Count>;

      using Str_Real_Pair = std::pair<std::string, Real>;
      //@}

    public:

      /** @name:  Matrices, vectors and sizes, that are needed in any case. */
      //@{
      /// upper level objective
      Sparse_Matrix Hu;
      Sparse_Vector cu;
      Sparse_Matrix Gu;
      Sparse_Vector du;
      /// upper level constraints
      Sparse_Matrix A;
      Sparse_Matrix B;
      Sparse_Vector a;
      /// lower level objective
      Sparse_Matrix Hl;
      Sparse_Vector cl;
      Sparse_Matrix Gl;
      Sparse_Vector dl;
      /// lower level constraints
      Sparse_Matrix C;
      Sparse_Matrix D;
      Sparse_Vector b;
      /// other stuff regarding constraints and variables
      Char_Vector constraint_sense; //< this holds all constraint senses
      Variable_Vector primal_vars;  //< this holds variable bounds etc.
      /// some problem sizes
      Dimension num_primal_vars;
      Dimension ul_num_primal_vars;
      Dimension ll_num_primal_vars;
      Dimension num_primal_constraints;
      Dimension ul_num_primal_constraints;
      Dimension ll_num_primal_constraints;
      /// some vectors for convenience to track bounds
      Index_Vector linking_vars_idxs;
      Index_Vector ul_var_with_lb_idxs;
      Index_Vector ul_var_with_ub_idxs;
      Index_Vector ll_var_with_lb_idxs;
      Index_Vector ll_var_with_ub_idxs;
      /// some more characteristic values;
      Dimension ul_num_integer_vars;
      Dimension ul_num_binary_vars;
      Dimension ll_num_integer_vars;
      Dimension ll_num_binary_vars;
      Dimension link_num_integer_vars;
      Dimension link_num_binary_vars;
      Real min_lb_linking_vars;
      Real max_ub_linking_vars;
      //@}


      /** @name: Accessor functions for optional convenience sizes, vectors etc. */
      //@{
      Dimension ul_num_var_with_lb;
      Dimension ul_num_var_with_ub;
      Dimension ll_num_var_with_lb;
      Dimension ll_num_var_with_ub;
      Dimension num_linking_variables;
      Dimension ll_num_complementarities;
      //@}


      /**
       *  @brief  This method dumps relevant instance characteristics to a given json file.
       */
      void
      dump_characteristics(std::string json_path)
      {

	// set up vector with key-value tuples to write
	std::vector<Str_Real_Pair> to_write{
	  std::make_pair("ulNumVariables", ul_num_primal_vars),
	    std::make_pair("ulNumIntVariables", ul_num_integer_vars),
	    std::make_pair("ulNumBinVariables", ul_num_binary_vars),
	    std::make_pair("llNumVariables", ll_num_primal_vars),
	    std::make_pair("llNumIntVariables", ll_num_integer_vars),
	    std::make_pair("llNumBinVariables", ll_num_binary_vars),
	    std::make_pair("llNumVariablesWithLB", ll_num_var_with_lb),
	    std::make_pair("llNumVariablesWithUB", ll_num_var_with_ub),
	    std::make_pair("linkNumVariables", num_linking_variables),
	    std::make_pair("linkNumIntVariables", link_num_integer_vars),
	    std::make_pair("linkNumBinVariables", link_num_binary_vars),
	    std::make_pair("linkVariablesMinLB", min_lb_linking_vars),
	    std::make_pair("linkVariablesMaxUB", max_ub_linking_vars),
	    std::make_pair("ulNumConstraints", ul_num_primal_constraints),
	    std::make_pair("llNumConstraints", ll_num_primal_constraints)
	    };

	// format tuples to json dict-like string and dump it
	std::string json_string = M_dump_data_to_json_dict(to_write);
	std::ofstream json_file(json_path.c_str());
	if (json_file.is_open())
	  {
	    json_file << json_string;
	  }
      }

      /**
       *  @brief  This method dumps relevant instance characteristics to a given json file.
       */
      void
      dump_matrices(std::string file_path)
      {
	Hu.write(file_path + "_hu.mat", 0);
	Gu.write(file_path + "_gu.mat", ul_num_primal_vars);
	Gl.write(file_path + "_gl.mat", ul_num_primal_vars);
      }

    private:

      /**
       *  @brief Dump vector of Str_Real_Pairs to a JSON-dict like string
       */
      std::string
      M_dump_data_to_json_dict(std::vector<Str_Real_Pair>& data_vector)
      {
	std::ostringstream json_string;
	std::string one_indent = "  ";
	std::string separator  = ": ";

	typename std::vector<Str_Real_Pair>::const_iterator it = data_vector.begin();

	json_string << "{\n" << one_indent
		    << M_dump_tuple(*it); // dump the first tuple

	// iterate over the rest
	for (++it; it != data_vector.end(); ++it)
	  {
	    json_string << ",\n" << one_indent
			<< M_dump_tuple(*it);
	  }
	// close json dict
	json_string << "\n}";

	return json_string.str();
      }


      /**
       *  @brief Dump tuples.
       */
      std::string
      M_dump_tuple(Str_Real_Pair tuple)
      {
	std::ostringstream tuple_string;
	tuple_string << "\"" << tuple.first << "\"" << ": " << tuple.second;
	return tuple_string.str();
      }


    }; // class Instance_Data

  } // namespace util
} // namespace bilevel_solver
#endif // UTIL_INSTANCE_DATA_CCT

// Local Variables:
// mode:C++
// End:
