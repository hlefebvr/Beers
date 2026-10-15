#ifndef UTIL_HIGHSNODELPTRACE_H_
#define UTIL_HIGHSNODELPTRACE_H_

#include <fstream>
#include <memory>
#include <string>

#include "Highs.h"
#include "util/HighsNodeLpTiming.h"

// Diagnostic workload capture, deliberately independent of HBS_NODE_PROFILE.
// Only the original serial MIP relaxation owns a trace; copies never inherit it.
class HighsNodeLpTrace {
 public:
  HighsNodeLpTrace(const std::string& filename, const HighsLp& tree_model);
  ~HighsNodeLpTrace();
  void setTreeModel(const HighsLp& model) { tree_model_ = &model; }
  bool begin(Highs& solver, bool tree, bool fast);
  void end(Highs& solver, HighsStatus call_status);
  HighsNodeLpTiming& timing() { return timing_; }
  bool good() const { return out_.is_open(); }

 private:
  void disable(const std::string& error);
  std::ofstream out_;
  HighsLp previous_;
  const HighsLp* tree_model_;
  HighsNodeLpTiming timing_;
  uint64_t basis_revision_ = 0;
  uint64_t reset_revision_ = 0;
  uint64_t count_ = 0;
  bool pending_ = false;
};

struct HighsNodeLpReplayGroup {
  uint64_t solves = 0;
  uint64_t zero_pivot = 0;
  uint64_t few_pivot = 0;  // 1..3 simplex iterations
  uint64_t iterations = 0;
  double solve_seconds = 0;
  HighsNodeLpTiming timing;
};

struct HighsNodeLpReplayResult {
  uint64_t epochs = 0;
  uint64_t structure_epochs = 0;
  uint64_t reset_epochs = 0;
  uint64_t basis_reinstalls = 0;
  uint64_t bound_changes = 0;
  uint64_t row_pins = 0;
  uint64_t bound_releases = 0;
  uint64_t mismatches = 0;
  uint64_t iteration_deviations = 0;
  HighsNodeLpReplayGroup tree_warm;
  HighsNodeLpReplayGroup tree_anchor;
  HighsNodeLpReplayGroup tree_restore;
  HighsNodeLpReplayGroup captured_tree_warm;
  HighsNodeLpReplayGroup captured_tree_anchor;
  HighsNodeLpReplayGroup captured_tree_restore;
  HighsNodeLpReplayGroup captured_auxiliary;
  HighsNodeLpReplayGroup auxiliary;
};

// Returns false for malformed/incomplete streams and status/objective mismatches.
// Parsing, updates, and basis installation are outside solve_seconds.
bool replayNodeLpTrace(const std::string& filename,
                       HighsNodeLpReplayResult& result, std::ostream& report,
                       bool allow_cutoff_row_price_change = false,
                       bool allow_cutoff_price_reuse_change = false,
                       bool allow_infeas_rowmax_change = false);

#endif
