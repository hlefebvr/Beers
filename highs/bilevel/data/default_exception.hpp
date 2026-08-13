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
     *         Derives from std::exception ON PURPOSE.  It did not originally,
     *         and every defensive `catch (const std::exception&)` guarding a
     *         bilevel call was therefore dead code -- 17 of them in
     *         core/kkt_reformulation.hpp alone.  The visible cost: a PADM node
     *         heuristic whose sub-solve failed threw straight out through the
     *         HiGHS MIP callback and aborted the whole solve
     *         (neos-3754480-nidda_0_100, "EXCEPTION IN HGS_MODEL_OPS::optimize"
     *         at 2.4s), even though padm_run_node wraps the call in exactly
     *         such a catch.  Anything that catches the concrete type still
     *         matches first, so this is additive.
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
