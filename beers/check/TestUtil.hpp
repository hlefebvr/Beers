// -----------------------------------------------------------------------------
/// @file
/// @brief  Shared micro-harness for the beers-test-* binaries: the pass/fail
///         counter, the tolerance compare and the popen capture.  Every test
///         binary used to carry byte-identical private copies of these.
///         Test-side only -- never include from the library.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_CHECK_BILEVEL_TEST_UTIL_HPP
#define BEERS_CHECK_BILEVEL_TEST_UTIL_HPP 1

#include <cmath>
#include <cstdio>
#include <string>

namespace beers_test
{
  inline int failures = 0;

  // The bilevel primal heuristics that run under -r mip-lp with integer
  // leader columns since issue #104 (the completion with its polish, root
  // and node PADM, the three dual vertex search lanes), as option pairs
  // that switch them off.  A test of a tree mechanism under -r mip-lp sets
  // them: their early incumbents close the trees such a test needs.  With
  // them off the solve is the one these tests had before issue #104.  The
  // CMake cases pass the same set (BEERS_MIPLP_TREE_HEUR_OFF).
  inline const char* const kMipLpTreeHeuristicsOff[][2] = {
    {"bilevel_greedy", "off"},      {"bilevel_padm_root", "off"},
    {"bilevel_padm_node", "off"},   {"bilevel_dvs_seeded", "off"},
    {"bilevel_dvs_root_lp", "off"}, {"bilevel_dvs_no_point", "off"}};

  inline void check(bool ok, const std::string& what)
  {
    if (!ok)
      {
        std::fprintf(stderr, "FAIL: %s\n", what.c_str());
        ++failures;
      }
    else
      {
        std::printf("ok:   %s\n", what.c_str());
      }
  }

  inline bool near(double a, double b, double tol = 1e-6)
  {
    return std::fabs(a - b) <= tol;
  }

  // Does the report carry `label` with `value`?  Whitespace-insensitive by
  // construction: the label column's width is a layout decision
  // (beers/util/log_layout.hpp) that has changed and may change again, and
  // a test asserting the SOLVER's verdict must not fail over a column width.
  inline bool report_says(const std::string& out, const std::string& label,
                          const std::string& value)
  {
    for (std::size_t pos = out.find(label); pos != std::string::npos;
         pos = out.find(label, pos + 1))
      {
        std::size_t k = pos + label.size();
        while (k < out.size() && (out[k] == ' ' || out[k] == '\t')) ++k;
        if (out.compare(k, value.size(), value) == 0) return true;
      }
    return false;
  }

  // Run a command through the shell, capture stdout (callers append their
  // own "2>&1" when stderr matters), return it as a string.
  inline std::string run_capture(const std::string& cmd)
  {
    std::string out;
    FILE* p = popen(cmd.c_str(), "r");
    if (!p) return out;
    char buf[4096];
    while (fgets(buf, sizeof(buf), p)) out += buf;
    pclose(p);
    return out;
  }

}  // namespace beers_test

#endif  // BEERS_CHECK_BILEVEL_TEST_UTIL_HPP
