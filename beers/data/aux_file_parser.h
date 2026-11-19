// -----------------------------------------------------------------------------
/// @file
/// @brief  Parser for .aux files (bilevel instance auxiliary data).
///         Format: @NUMVARS / @NUMCONSTRS, @VARSBEGIN..@VARSEND (name coeff),
///         @CONSTRSBEGIN..@CONSTRSEND (name per line), @MPS or @LP, optional @NAME.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_AUX_FILE_PARSER_H
#define UTIL_AUX_FILE_PARSER_H 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>
#include <cctype>
#include <limits>
#include <cstddef>

#include "bilevel/data/default_exception.hpp"

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace highs::bilevel
{
  namespace util
  {

    /**
     * @brief  Static parser class for .aux files (keyword format with @).
     */
        struct AUXFileParser
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Real        = double;
      using IntValue    = int;
      using Dimension   = int;
      using Count       = int;
      using Index       = Dimension;

      using RealVector   = std::vector<Real>;
      using IndexVector  = std::vector<Index>;
      using StringVector = std::vector<std::string>;
      //@}

      AUXFileParser() = delete;

      // Strict scalar parsers.
      //
      // std::stoll / std::stod stop at the first character they cannot use and
      // report success, so "12abc" parsed to 12 and "1.5e" to 1.5 with no
      // diagnostic at all -- a malformed .aux file silently became a DIFFERENT
      // instance.  The dimension case had a second hole: the result was
      // narrowed with static_cast<Dimension> (int), so any value above INT_MAX
      // wrapped.  Both parsers below demand that the ENTIRE token is consumed
      // and, for dimensions, that the value fits and is non-negative.
      //
      // The counts are cross-checked against the actual @VARSBEGIN /
      // @CONSTRSBEGIN name counts at the end of parse_aux_file, so a mangled
      // dimension was usually (not always) caught downstream.  A mangled
      // OBJECTIVE COEFFICIENT was not checked by anything -- that is the case
      // that reached the solver as a wrong problem.
      static
      Dimension
      parse_dimension(const std::string& text, const char* what);

      static
      Real
      parse_real(const std::string& text, const char* what);

      // Parse the .aux file directly into the caller's storage (the factory's
      // lower-level fields).  No intermediate object: the aux file gives the
      // lower level by name; the factory later resolves those names to MPS
      // indices when building the InstanceData.
      static
      void
      parse_aux_file(const std::string& filename,
		     Dimension& N, Dimension& M,
		     StringVector& ll_var_names, StringVector& ll_constr_names,
		     RealVector& LO, IntValue& OS);
    };

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_AUX_FILE_PARSER_H

// Local Variables:
// mode:C++
// End:
