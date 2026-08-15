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
#include <exception>
#include <string>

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
     *         Derives from std::exception ON PURPOSE, so defensive
     *         `catch (const std::exception&)` guards actually match; the
     *         concrete type still matches first, so this is additive.
     *         (bug history: docs/misc.md)
     */
    class DefaultException : public std::exception
    {
    public:

      /**
       *  @brief  Constructor.
       */
      DefaultException(std::string where, std::string error_msg)
	: where_(where),
	  error_msg_(error_msg),
	  what_(where_ + ": " + error_msg_)
      {}

      /** @name  Accessor. */
      //@{
      std::string where()   const { return where_; }
      std::string message() const { return error_msg_; }
      //@}

      /// "<where>: <message>"; stored so the pointer outlives the call.
      const char* what() const noexcept override { return what_.c_str(); }

    private:

      std::string where_;
      std::string error_msg_;
      std::string what_;

    };
  } // namespace util
} // namespace highs::bilevel

#endif // UTIL_DEFAULT_EXCEPTION_CCT


// Local Variables:
// mode:C++
// End:
