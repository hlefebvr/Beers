// -----------------------------------------------------------------------------
/// @file
/// @brief  Parsed .aux-file contents (lower-level variables, constraints,
///         objective, and sense) for a bilevel problem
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

namespace highs::bilevel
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
	: N_(N),
	  M_(M),
	  ll_var_names_(ll_var_names),
	  ll_constr_names_(ll_constr_names),
	  LO_(LO),
	  OS_(OS)
      {
	check_input();
      }

      /** @name  Getter methods. */
      //@{
      Dimension N()  const { return N_; }
      Dimension M()  const { return M_; }
      IntValue  OS() const { return OS_; }
      const String_Vector& LL_var_names()    const { return ll_var_names_; }
      const String_Vector& LL_constr_names() const { return ll_constr_names_; }
      const Real_Vector& LO()  const { return LO_; }
      //@}

    private:

      bool
      check_input()
      {
	if (Dimension(ll_var_names_.size()) != N_)
	  {
	    std::string e_where("AUX_DATA");
	    std::string e_msg("Number of ll variables does not match variable names.");

	    throw highs::bilevel::util::Default_Exception(e_where, e_msg);
	  }
	if (Dimension(ll_constr_names_.size()) != M_)
	  {
	    std::string e_where("AUX_DATA");
	    std::string e_msg("Number of ll constraints does not match constraint names.");

	    throw highs::bilevel::util::Default_Exception(e_where, e_msg);
	  }
	if (Dimension(LO_.size()) != N_)
	  {
	    std::string e_where("AUX_DATA");
	    std::string e_msg("Number of ll variables does not match objective coefficients.");

	    throw highs::bilevel::util::Default_Exception(e_where, e_msg);
	  }
	return true;
      }

      Dimension N_;
      Dimension M_;
      String_Vector ll_var_names_;
      String_Vector ll_constr_names_;
      Real_Vector LO_;
      IntValue OS_;

    }; // class AUX_Data

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_AUX_DATA_CCT

// Local Variables:
// mode:C++
// End:
