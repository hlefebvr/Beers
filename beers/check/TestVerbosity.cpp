// The verbosity of a run: VerboseScope sets what beers_verbose() returns,
// Solver::solve sets it from Options::verbose, and the readers that gate a
// log on it give each solve of a process its own value.
// Available under the MIT License; see LICENSE.
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#if defined(_WIN32)
#include <io.h>
#else
#include <unistd.h>
#endif

#include "beers/core/kkt_reformulation.h"
#include "beers/core/solver.h"
#include "beers/data/file_handling.hpp"
#include "beers/mip/root_primal.hpp"
#include "beers/util/env_flag.hpp"
#include "beers/util/log_layout.hpp"
#include "catch.hpp"

namespace {
#if defined(_WIN32)
void setEnv(const char* name, const char* value) { _putenv_s(name, value); }
void unsetEnv(const char* name) { _putenv_s(name, ""); }
int dupFd(int fd) { return _dup(fd); }
int dup2Fd(int from, int to) { return _dup2(from, to); }
int closeFd(int fd) { return _close(fd); }
int filenoOf(FILE* f) { return _fileno(f); }
#else
void setEnv(const char* name, const char* value) { setenv(name, value, 1); }
void unsetEnv(const char* name) { unsetenv(name); }
int dupFd(int fd) { return dup(fd); }
int dup2Fd(int from, int to) { return dup2(from, to); }
int closeFd(int fd) { return close(fd); }
int filenoOf(FILE* f) { return fileno(f); }
#endif

// BEERS_VERBOSE unset for the case, and restored.
struct NoVerboseEnvironment {
  std::string saved;
  bool had = false;
  NoVerboseEnvironment() {
    const char* v = std::getenv("BEERS_VERBOSE");
    had = v != nullptr;
    if (v) saved = v;
    unsetEnv("BEERS_VERBOSE");
  }
  ~NoVerboseEnvironment() {
    if (had)
      setEnv("BEERS_VERBOSE", saved.c_str());
    else
      unsetEnv("BEERS_VERBOSE");
  }
};

// Redirects stdout (std::cout and the C stream) to a file for its
// lifetime; flushes, restores the descriptor, closes and removes the file
// on every exit path.
class StdoutToFile {
 public:
  explicit StdoutToFile(const std::string& path) : path_(path) {
    std::cout.flush();
    std::fflush(stdout);
    file_ = std::fopen(path_.c_str(), "w");
    if (!file_) return;
    saved_ = dupFd(filenoOf(stdout));
    if (saved_ < 0) return;
    active_ = dup2Fd(filenoOf(file_), filenoOf(stdout)) >= 0;
  }
  ~StdoutToFile() {
    restore();
    std::remove(path_.c_str());
  }
  StdoutToFile(const StdoutToFile&) = delete;
  StdoutToFile& operator=(const StdoutToFile&) = delete;
  bool active() const { return active_; }
  // Restores stdout and returns what was written.
  std::string text() {
    restore();
    std::ifstream in(path_);
    std::stringstream out;
    out << in.rdbuf();
    return out.str();
  }

 private:
  void restore() {
    std::cout.flush();
    std::fflush(stdout);
    if (active_) dup2Fd(saved_, filenoOf(stdout));
    active_ = false;
    if (saved_ >= 0) closeFd(saved_);
    saved_ = -1;
    if (file_) std::fclose(file_);
    file_ = nullptr;
  }
  std::string path_;
  FILE* file_ = nullptr;
  int saved_ = -1;
  bool active_ = false;
};

// Everything one solve writes to stdout.
std::string solveOutput(bool verbose) {
  const std::string instance =
      std::string(BEERS_INSTANCE_ROOT) +
      "/benchmark-interdiction/general20-20-10-20-20-4";
  beers::core::KktReformulation problem(
      beers::util::FileHandling::get_mps_filename(instance),
      beers::util::FileHandling::get_aux_filename(instance),
      beers::core::RelaxationMode::LP_LP);
  beers::core::Solver solver(problem);
  beers::core::Options options;
  options.time_limit(60).threads(1).verbose(verbose);
  StdoutToFile capture("verbosity-solve-output.txt");
  REQUIRE(capture.active());
  solver.solve(options);
  const std::string text = capture.text();
  REQUIRE(solver.status() == beers::core::StatusCode::OPTIMAL);
  return text;
}

// -V lines of a solve: the instance diagnostics (beers/core) and the root
// race's reason line (beers/mip, read through a per-process cache before).
bool hasVerboseLines(const std::string& out) {
  return out.find("[structure]") != std::string::npos &&
         out.find("[root-race]") != std::string::npos;
}
bool hasNoVerboseLines(const std::string& out) {
  return out.find("[structure]") == std::string::npos &&
         out.find("[root-race]") == std::string::npos;
}
}  // namespace

TEST_CASE("verbose-scope-value", "[verbosity]") {
  using beers::util::beers_verbose;
  using beers::util::VerboseScope;
  NoVerboseEnvironment env;
  REQUIRE_FALSE(beers_verbose());
  {
    const VerboseScope outer(true);
    REQUIRE(beers_verbose());
    {
      // the outermost scope decides
      const VerboseScope inner(false, /*or_environment=*/true);
      REQUIRE(beers_verbose());
    }
    REQUIRE(beers_verbose());
  }
  REQUIRE_FALSE(beers_verbose());
  setEnv("BEERS_VERBOSE", "1");
  // outside a scope: the environment, read on each call
  REQUIRE(beers_verbose());
  {
    // the executable's form: the flag alone
    const VerboseScope scope(false);
    REQUIRE_FALSE(beers_verbose());
  }
  {
    // the library's form: the option, or the environment
    const VerboseScope scope(false, /*or_environment=*/true);
    REQUIRE(beers_verbose());
    unsetEnv("BEERS_VERBOSE");
    REQUIRE(beers_verbose());
  }
  REQUIRE_FALSE(beers_verbose());
}

// Scopes after one another: each reader gives each scope's value.  The
// BEERS_ROOT_PRIMAL_LOG part of root_primal_log() is fixed for the process,
// so its value off -V is taken as found.
TEST_CASE("verbose-readers-per-scope", "[verbosity]") {
  NoVerboseEnvironment env;
  bool root_primal_off = false;
  {
    const beers::util::VerboseScope scope(false);
    root_primal_off = beers::core::root_primal_log();
  }
  for (const bool verbose : {true, false, true}) {
    const beers::util::VerboseScope scope(verbose);
    REQUIRE(beers::util::beers_verbose() == verbose);
    REQUIRE(beers::util::log_tree_view() == !verbose);
    REQUIRE(beers::core::root_primal_log() ==
            (verbose ? true : root_primal_off));
  }
}

// A library caller: Options::verbose(true), BEERS_VERBOSE unset, gives the
// verbose log.
TEST_CASE("verbose-option-library-solve", "[verbosity]") {
  NoVerboseEnvironment env;
  REQUIRE(hasVerboseLines(solveOutput(true)));
}

// Three solves in one process, verbose, quiet, verbose: each has its own
// log.
TEST_CASE("verbose-repeated-solves", "[verbosity]") {
  NoVerboseEnvironment env;
  REQUIRE(hasVerboseLines(solveOutput(true)));
  REQUIRE(hasNoVerboseLines(solveOutput(false)));
  REQUIRE(hasVerboseLines(solveOutput(true)));
}
