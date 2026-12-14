// -----------------------------------------------------------------------------
/// @file
/// @brief  Shared support of the test programs that drive HiGHS models or
///         the bilevel solver in-process: the global scheduler attached
///         with a thread count, the solver options of a pair-tree test
///         under -r mip-lp, and the solve's output captured with -V in a
///         temporary file.  Test-side only -- never include from the
///         library.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_CHECK_SOLVE_TEST_SUPPORT_HPP
#define BEERS_CHECK_SOLVE_TEST_SUPPORT_HPP 1

#include <beers/core/options.hpp>

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <unistd.h>

#include "Highs.h"
#include "TestUtil.hpp"

namespace beers_test
{
  // min x + y  s.t.  x + y >= 1: attaches the scheduler with `threads`
  // threads.
  inline void attach_scheduler(int threads)
  {
    HighsLp lp;
    lp.num_col_ = 2;
    lp.num_row_ = 1;
    lp.col_cost_ = {1.0, 1.0};
    lp.col_lower_ = {0.0, 0.0};
    lp.col_upper_ = {10.0, 10.0};
    lp.row_lower_ = {1.0};
    lp.row_upper_ = {kHighsInf};
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_ = {0, 1, 2};
    lp.a_matrix_.index_ = {0, 0};
    lp.a_matrix_.value_ = {1.0, 1.0};
    Highs h;
    h.resetGlobalScheduler(true);
    h.setOptionValue("output_flag", false);
    h.setOptionValue("threads", threads);
    h.passModel(lp);
    h.run();
  }

  // The options of kMipLpTreeHeuristicsOff, in their order.
  inline void add_mip_lp_tree_heuristics_off(beers::core::Options& options)
  {
    for (const auto& kv : kMipLpTreeHeuristicsOff)
      options.add_highs_option(kv[0], kv[1]);
  }

  // The pair tree under -r mip-lp: no exact strong-duality formulation
  // (bilevel_sd_exact_row=off), then kMipLpTreeHeuristicsOff.
  inline void add_pair_tree_options(beers::core::Options& options)
  {
    options.add_highs_option("bilevel_sd_exact_row", "off");
    add_mip_lp_tree_heuristics_off(options);
  }

  // A solve's stdout (and, when asked, its stderr) with BEERS_VERBOSE=1,
  // captured in a temporary file made from a mkstemp template:
  //   VerboseCapture capture("/tmp/name-XXXXXX");   // fd() < 0: no file
  //   capture.begin(with_stderr);  ... the solve ...  capture.end();
  //   const std::string out = capture.text();       // the file is removed
  class VerboseCapture
  {
  public:
    explicit VerboseCapture(const char* path_template) : path_(path_template)
    {
      fd_ = mkstemp(&path_[0]);
    }

    int fd() const { return fd_; }

    // Points stdout (and stderr with `with_stderr`) at the file and sets
    // BEERS_VERBOSE.
    void begin(bool with_stderr)
    {
      with_stderr_ = with_stderr;
      std::fflush(stdout);
      if (with_stderr_) std::fflush(stderr);
      saved_ = dup(1);
      if (with_stderr_) saved_err_ = dup(2);
      dup2(fd_, 1);
      if (with_stderr_) dup2(fd_, 2);
      setenv("BEERS_VERBOSE", "1", 1);
    }

    // Unsets BEERS_VERBOSE, restores the streams and closes the file.
    void end()
    {
      unsetenv("BEERS_VERBOSE");
      std::fflush(stdout);
      if (with_stderr_) std::fflush(stderr);
      dup2(saved_, 1);
      if (with_stderr_) dup2(saved_err_, 2);
      close(saved_);
      if (with_stderr_) close(saved_err_);
      close(fd_);
    }

    // The captured output; removes the file.
    std::string text()
    {
      std::ifstream in(path_);
      std::stringstream buf;
      buf << in.rdbuf();
      std::remove(path_.c_str());
      return buf.str();
    }

  private:
    std::string path_;
    int fd_ = -1;
    int saved_ = -1;
    int saved_err_ = -1;
    bool with_stderr_ = false;
  };

}  // namespace beers_test

#endif  // BEERS_CHECK_SOLVE_TEST_SUPPORT_HPP
