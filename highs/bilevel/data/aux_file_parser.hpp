// -----------------------------------------------------------------------------
/// @file
/// @brief  Parser for .aux files (bilevel instance auxiliary data).
///         Format: @NUMVARS / @NUMCONSTRS, @VARSBEGIN..@VARSEND (name coeff),
///         @CONSTRSBEGIN..@CONSTRSEND (name per line), @MPS or @LP, optional @NAME.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef UTIL_AUX_FILE_PARSER_CCT
#define UTIL_AUX_FILE_PARSER_CCT 1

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
    template<typename T_Real, typename T_IntValue, typename T_Dimension, typename T_Count>
    struct AUXFileParser
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Real        = T_Real;
      using IntValue    = T_IntValue;
      using Dimension   = T_Dimension;
      using Count       = T_Count;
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
      parse_dimension(const std::string& text, const char* what)
      {
	std::string e_where("AUX_FILE_PARSER");
	long long value = 0;
	std::size_t consumed = 0;
	try
	  {
	    value = std::stoll(text, &consumed);
	  }
	catch (...)
	  {
	    throw highs::bilevel::util::DefaultException(
	      e_where, std::string("Invalid number after ") + what + ": '"
	                 + text + "'.");
	  }
	if (consumed != text.size())
	  throw highs::bilevel::util::DefaultException(
	    e_where, std::string("Trailing characters after the ") + what
	               + " value: '" + text + "'.");
	if (value < 0)
	  throw highs::bilevel::util::DefaultException(
	    e_where, std::string("Negative ") + what + " value: '" + text
	               + "'.");
	if (value > static_cast<long long>(std::numeric_limits<Dimension>::max()))
	  throw highs::bilevel::util::DefaultException(
	    e_where, std::string("Value after ") + what
	               + " does not fit the index type: '" + text + "'.");
	return static_cast<Dimension>(value);
      }

      static
      Real
      parse_real(const std::string& text, const char* what)
      {
	std::string e_where("AUX_FILE_PARSER");
	double value = 0.0;
	std::size_t consumed = 0;
	try
	  {
	    value = std::stod(text, &consumed);
	  }
	catch (...)
	  {
	    throw highs::bilevel::util::DefaultException(
	      e_where, std::string("Invalid ") + what + ": '" + text + "'.");
	  }
	if (consumed != text.size())
	  throw highs::bilevel::util::DefaultException(
	    e_where, std::string("Trailing characters in ") + what + ": '"
	               + text + "'.");
	return static_cast<Real>(value);
      }

      // Parse the .aux file directly into the caller's storage (the factory's
      // lower-level fields).  No intermediate object: the aux file gives the
      // lower level by name; the factory later resolves those names to MPS
      // indices when building the InstanceData.
      static
      void
      parse_aux_file(const std::string& filename,
		     Dimension& N, Dimension& M,
		     StringVector& ll_var_names, StringVector& ll_constr_names,
		     RealVector& LO, IntValue& OS)
      {
	N = Dimension(-1);
	M = Dimension(-1);
	ll_var_names.clear();
	ll_constr_names.clear();
	LO.clear();
	OS = IntValue(1);  // default: minimize

	bool N_seen = false;
	bool seen_ = false;
	bool in_vars = false;
	bool in_constr = false;

	std::ifstream file(filename);
	if (!file.is_open())
	  {
	    std::string e_where("AUX_FILE_PARSER");
	    std::string e_msg("Couldn't open .aux file.");
	    throw highs::bilevel::util::DefaultException(e_where, e_msg);
	  }

	std::string line;
	while (std::getline(file, line))
	  {
	    // trim trailing whitespace
	    while (!line.empty() && std::isspace(static_cast<unsigned char>(line.back())))
	      line.pop_back();
	    // strip UTF-8 BOM at start of line (so "\xEF\xBB\xBF@NUMVARS" matches)
	    if (line.size() >= 3u
		&& static_cast<unsigned char>(line[0]) == 0xEF
		&& static_cast<unsigned char>(line[1]) == 0xBB
		&& static_cast<unsigned char>(line[2]) == 0xBF)
	      line = line.substr(3);
	    // trim leading whitespace (so "  @NUMVARS" matches)
	    size_t start = 0;
	    while (start < line.size() && std::isspace(static_cast<unsigned char>(line[start])))
	      ++start;
	    if (start > 0)
	      line = line.substr(start);
	    // skip empty lines
	    if (line.empty())
	      continue;

	    if (in_vars)
	      {
		if (line == "@VARSEND")
		  {
		    in_vars = false;
		    continue;
		  }
		// line is "var_name coeff" (name may contain spaces; coeff is last token)
		std::istringstream iss(line);
		std::string token;
		std::vector<std::string> tokens;
		while (iss >> token)
		  tokens.push_back(token);
		if (tokens.size() < 2)
		  {
		    std::string e_where("AUX_FILE_PARSER");
		    std::string e_msg("Variable line must contain name and objective coefficient.");
		    throw highs::bilevel::util::DefaultException(e_where, e_msg);
		  }
		const Real coeff =
		  parse_real(tokens.back(), "objective coefficient in variable line");
		tokens.pop_back();
		std::string var_name;
		for (size_t i = 0; i < tokens.size(); ++i)
		  {
		    if (i > 0) var_name += ' ';
		    var_name += tokens[i];
		  }
		ll_var_names.push_back(var_name);
		LO.push_back(coeff);
		continue;
	      }

	    if (in_constr)
	      {
		if (line == "@CONSTRSEND")
		  {
		    in_constr = false;
		    continue;
		  }
		ll_constr_names.push_back(line);
		continue;
	      }

	    if (line.compare(0, 8, "@NUMVARS") == 0 && (line.size() == 8 || std::isspace(static_cast<unsigned char>(line[8]))))
	      {
		std::string value_part = (line.size() > 8) ? line.substr(8) : std::string("");
		// trim value_part
		start = 0;
		while (start < value_part.size() && std::isspace(static_cast<unsigned char>(value_part[start]))) ++start;
		value_part = value_part.substr(start);
		while (!value_part.empty() && std::isspace(static_cast<unsigned char>(value_part.back()))) value_part.pop_back();
		while (value_part.empty())
		  {
		    if (!std::getline(file, line))
		      {
			std::string e_where("AUX_FILE_PARSER");
			std::string e_msg("Missing value after @NUMVARS.");
			throw highs::bilevel::util::DefaultException(e_where, e_msg);
		      }
		    while (!line.empty() && std::isspace(static_cast<unsigned char>(line.back()))) line.pop_back();
		    start = 0;
		    while (start < line.size() && std::isspace(static_cast<unsigned char>(line[start]))) ++start;
		    value_part = line.substr(start);
		  }
		N = parse_dimension(value_part, "@NUMVARS");
		if (N_seen)
		  {
		    std::string e_where("AUX_FILE_PARSER");
		    std::string e_msg("Duplicate @NUMVARS.");
		    throw highs::bilevel::util::DefaultException(e_where, e_msg);
		  }
		N_seen = true;
		continue;
	      }

	    // @NUMCONSTRS (number of lower-level constraints)
	    if (size_t kw_len = (line.compare(0, 11, "@NUMCONSTRS") == 0 && (line.size() == 11u || std::isspace(static_cast<unsigned char>(line[11])))) ? 11u : 0u)
	      {
		std::string value_part = (line.size() > kw_len) ? line.substr(kw_len) : std::string("");
		start = 0;
		while (start < value_part.size() && std::isspace(static_cast<unsigned char>(value_part[start]))) ++start;
		value_part = value_part.substr(start);
		while (!value_part.empty() && std::isspace(static_cast<unsigned char>(value_part.back()))) value_part.pop_back();
		while (value_part.empty())
		  {
		    if (!std::getline(file, line))
		      {
			std::string e_where("AUX_FILE_PARSER");
			std::string e_msg("Missing value after @NUMCONSTRS.");
			throw highs::bilevel::util::DefaultException(e_where, e_msg);
		      }
		    while (!line.empty() && std::isspace(static_cast<unsigned char>(line.back()))) line.pop_back();
		    start = 0;
		    while (start < line.size() && std::isspace(static_cast<unsigned char>(line[start]))) ++start;
		    value_part = line.substr(start);
		  }
		M = parse_dimension(value_part, "@NUMCONSTRS");
		if (seen_)
		  {
		    std::string e_where("AUX_FILE_PARSER");
		    std::string e_msg("Duplicate @NUMCONSTRS.");
		    throw highs::bilevel::util::DefaultException(e_where, e_msg);
		  }
		seen_ = true;
		continue;
	      }

	    if (line == "@VARSBEGIN")
	      {
		if (!N_seen || !seen_)
		  {
		    std::string e_where("AUX_FILE_PARSER");
		    std::string e_msg = std::string("@NUMVARS and @NUMCONSTRS must appear before @VARSBEGIN. Missing: ");
		    if (!N_seen) e_msg += "@NUMVARS ";
		    if (!seen_) e_msg += "@NUMCONSTRS";
		    throw highs::bilevel::util::DefaultException(e_where, e_msg);
		  }
		in_vars = true;
		continue;
	      }
	    if (line == "@CONSTRSBEGIN")
	      {
		if (!N_seen || !seen_)
		  {
		    std::string e_where("AUX_FILE_PARSER");
		    std::string e_msg = std::string("@NUMVARS and @NUMCONSTRS must appear before @CONSTRSBEGIN. Missing: ");
		    if (!N_seen) e_msg += "@NUMVARS ";
		    if (!seen_) e_msg += "@NUMCONSTRS";
		    throw highs::bilevel::util::DefaultException(e_where, e_msg);
		  }
		in_constr = true;
		continue;
	      }
	    // @MPS, @LP, @NAME: ignore (optional)
	    if (line == "@MPS" || line == "@LP" || line.compare(0, 5, "@NAME") == 0)
	      continue;
	    // lower-level objective sense (default minimize, set at the top)
	    if (line == "@MAXIMIZE" || line == "@MAX")
	      {
		OS = IntValue(-1);
		continue;
	      }
	    if (line == "@MINIMIZE" || line == "@MIN")
	      {
		OS = IntValue(1);
		continue;
	      }
	    // Unknown @ keyword: the spec says "typically" / "keywords
	    // summarized in Table 2", so tolerate it -- but WARN, since a
	    // silently ignored keyword (e.g. a typo'd section marker) can
	    // change the model without any diagnostic.
	    if (line[0] == '@')
	      {
		std::cerr << "[aux-parser] warning: ignoring unknown keyword '"
			  << line << "'\n";
		continue;
	      }
	  }

	file.close();

	if (!N_seen || !seen_)
	  {
	    std::string e_where("AUX_FILE_PARSER");
	    std::string e_msg("Aux file must specify @NUMVARS and @NUMCONSTRS before variable and constraint sections.");
	    throw highs::bilevel::util::DefaultException(e_where, e_msg);
	  }
	if (Dimension(ll_var_names.size()) != N)
	  {
	    std::string e_where("AUX_FILE_PARSER");
	    std::string e_msg("Number of variable names in @VARSBEGIN..@VARSEND does not match @NUMVARS.");
	    throw highs::bilevel::util::DefaultException(e_where, e_msg);
	  }
	if (Dimension(ll_constr_names.size()) != M)
	  {
	    std::string e_where("AUX_FILE_PARSER");
	    std::string e_msg("Number of constraint names in @CONSTRSBEGIN..@CONSTRSEND does not match @NUMCONSTRS.");
	    throw highs::bilevel::util::DefaultException(e_where, e_msg);
	  }

      }
    };

  } // namespace util
} // namespace highs::bilevel
#endif // UTIL_AUX_FILE_PARSER_CCT

// Local Variables:
// mode:C++
// End:
