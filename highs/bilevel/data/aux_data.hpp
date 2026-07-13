// -----------------------------------------------------------------------------
/// @file
/// @brief  Gurobi factory class for MIQP-QP bilevel matrices and vectors
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_AUX_DATA_CCT
#define UTIL_AUX_DATA_CCT

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <string>
#include <vector>

#include <bilevel/data/pbc.hpp>
#include <bilevel/data/default_exception.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace bilevel_solver
{
  namespace util
  {

    /**
     * @brief  Class that stores data of the .aux file.
     *
     */
    template<typename T_Real, typename T_IntValue, typename T_Dimension, typename T_Count>
    class AUX_Data
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Real      = T_Real;
      using IntValue  = T_IntValue;
      using Dimension = T_Dimension;
      using Count     = T_Count;
      using Index     = Dimension;

      using Real_Vector   = std::vector<Real>;
      using Index_Vector  = std::vector<Index>;
      using String_Vector = std::vector<std::string>;
      //@}

      /**
       *  @brief Empty constructor.
       */
      AUX_Data () { }

      /**
       *  @brief Constructor for the @-keyword aux format.
       *
       *  @param  N   number of lower-level variables
       *  @param  M   number of lower-level constraints
       *  @param  ll_var_names   lower-level variable names (order matches instance)
       *  @param  ll_constr_names  lower-level constraint names
       *  @param  LO  lower-level objective coefficients (one per variable, same order as ll_var_names)
       *  @param  OS  objective sense (e.g. 1 min, -1 max)
       */
      AUX_Data(Dimension N,
	       Dimension M,
	       const String_Vector& ll_var_names,
	       const String_Vector& ll_constr_names,
	       const Real_Vector& LO,
	       IntValue OS)
	: M_N(N),
	  M_M(M),
	  M_ll_var_names(ll_var_names),
	  M_ll_constr_names(ll_constr_names),
	  M_LO(LO),
	  M_OS(OS)
      {
	M_check_input();
      }

      /** @name  Getter methods. */
      //@{
      Dimension N()  const { return M_N; }
      Dimension M()  const { return M_M; }
      IntValue  OS() const { return M_OS; }
      const String_Vector& LL_var_names()    const { return M_ll_var_names; }
      const String_Vector& LL_constr_names() const { return M_ll_constr_names; }
      const Real_Vector& LO()  const { return M_LO; }
      //@}

    private:

      bool
      M_check_input()
      {
	if (Dimension(M_ll_var_names.size()) != M_N)
	  {
	    std::string e_where("AUX_DATA");
	    std::string e_msg("Number of ll variables does not match variable names.");

	    throw bilevel_solver::util::Default_Exception(e_where, e_msg);
	  }
	if (Dimension(M_ll_constr_names.size()) != M_M)
	  {
	    std::string e_where("AUX_DATA");
	    std::string e_msg("Number of ll constraints does not match constraint names.");

	    throw bilevel_solver::util::Default_Exception(e_where, e_msg);
	  }
	if (Dimension(M_LO.size()) != M_N)
	  {
	    std::string e_where("AUX_DATA");
	    std::string e_msg("Number of ll variables does not match objective coefficients.");

	    throw bilevel_solver::util::Default_Exception(e_where, e_msg);
	  }
	return true;
      }

      Dimension M_N;
      Dimension M_M;
      String_Vector M_ll_var_names;
      String_Vector M_ll_constr_names;
      Real_Vector M_LO;
      IntValue M_OS;

    }; // class AUX_Data

  } // namespace util
} // namespace bilevel_solver
#endif // UTIL_AUX_DATA_CCT

// Local Variables:
// mode:C++
// End:
