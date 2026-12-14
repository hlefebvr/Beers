// -----------------------------------------------------------------------------
/// @file
/// @brief  Shared micro-harness for the beers-test-* binaries: the pass/fail
///         counter with its three check styles, the tolerance compares, the
///         checked model hand-over and the popen capture.  Test-side
///         only -- never include from the library.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_CHECK_BILEVEL_TEST_UTIL_HPP
#define BEERS_CHECK_BILEVEL_TEST_UTIL_HPP 1

#include <cmath>
#include <cstdio>
#include <algorithm>
#include <stdexcept>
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

  // |a - b| within `tol` relative to max(1, |b|).
  inline bool near_relative(double a, double b, double tol)
  {
    return std::fabs(a - b) <= tol * std::max(1.0, std::fabs(b));
  }

  // The check of a program that prints every verdict on stdout as one
  // "ok: ..." or "FAIL: ..." line and counts the failures in `failures`.
  // A program takes it with `using beers_test::verdict_line::check;`.
  namespace verdict_line
  {
    inline void check(bool ok, const std::string& what)
    {
      std::printf("%s: %s\n", ok ? "ok" : "FAIL", what.c_str());
      if (!ok) ++failures;
    }
  }  // namespace verdict_line

  // The check of a program that stops at the first failure: it throws
  // std::runtime_error with the message, and the program's main (or the
  // runtime) turns that into its failing exit.  A program takes it with
  // `using beers_test::throwing::check;`.
  namespace throwing
  {
    inline void check(bool ok, const std::string& message)
    {
      if (!ok) throw std::runtime_error(message);
    }
  }  // namespace throwing

  // Hands `lp` to `highs` (a Highs and a HighsLp); a refused model is a
  // failed check.  A template, so that this header needs no solver header:
  // programs built without the library include it too.
  template <class Solver, class Model>
  inline void pass_lp(Solver& highs, const Model& lp)
  {
    if (highs.passModel(lp) != decltype(highs.passModel(lp))::kOk)
      check(false, "pass model " + lp.model_name_);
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
