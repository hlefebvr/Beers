// -----------------------------------------------------------------------------
/// @file
/// @brief  C++ exception class for the bilevel solver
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

namespace highs::bilevel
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
	: where_(where),
	  error_msg_(error_msg)
      {}

      /** @name  Accessor. */
      //@{
      std::string where()   const { return where_; }
      std::string message() const { return error_msg_; }
      //@}

    private:

      std::string where_;
      std::string error_msg_;

    };
  } // namespace util
} // namespace highs::bilevel

#endif // UTIL_DEFAULT_EXCEPTION_CCT


// Local Variables:
// mode:C++
// End:
