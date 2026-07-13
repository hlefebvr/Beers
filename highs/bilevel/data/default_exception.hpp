// -----------------------------------------------------------------------------
/// @file
/// @brief  C++ exception class for Gurobi
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_DEFAULT_EXCEPTION_CCT
#define UTIL_DEFAULT_EXCEPTION_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <iostream>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace bilevel_solver
{
  namespace util
  {

    /**
     * @brief  A default exception class
     *
     */
    class Default_Exception
    {
    public:

      /**
       *  @brief  Constructor.
       */
      Default_Exception(std::string where, std::string error_msg)
	: M_where(where),
	  M_error_msg(error_msg)
      {}

      /** @name  Accessor. */
      //@{
      std::string where()   const { return M_where; }
      std::string message() const { return M_error_msg; }
      //@}

    private:

      std::string M_where;
      std::string M_error_msg;

    };
  } // namespace util
} // namespace bilevel_solver

#endif // UTIL_DEFAULT_EXCEPTION_CCT


// Local Variables:
// mode:C++
// End:
