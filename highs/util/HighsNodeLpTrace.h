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
  // Replay only: thread CPU time of the solve calls, which is far less
  // sensitive than wall time to other load on the machine.
  double solve_cpu_seconds = 0;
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
  // Records whose capture had the frozen random-vector latch off, and the
  // first such record (-1 if the latch never tripped).
  uint64_t randvec_latched_records = 0;
  // Non-epoch basis reinstalls whose statuses equal the resident basis.
  uint64_t identical_reinstalls = 0;
  // FNV-1a over every record's replay status, iteration count and objective
  // bits: equal digests summarize equal recorded outcomes (not every pivot).
  uint64_t outcome_digest = 1469598103934665603ull;
  int64_t randvec_latch_first_record = -1;
  HighsNodeLpReplayGroup tree_warm;
  HighsNodeLpReplayGroup tree_anchor;
  HighsNodeLpReplayGroup tree_restore;
  HighsNodeLpReplayGroup captured_tree_warm;
  HighsNodeLpReplayGroup captured_tree_anchor;
  HighsNodeLpReplayGroup captured_tree_restore;
  HighsNodeLpReplayGroup captured_auxiliary;
  HighsNodeLpReplayGroup auxiliary;
};

// Optional diagnostic hooks into the replay loop (e.g. app/PinTraceBases.cpp).
// They run outside the timed solve; the default null observer changes nothing.
struct HighsNodeLpReplayBoundEdit {
  HighsInt index;
  double lower, upper;
};
struct HighsNodeLpReplayRecord {
  uint64_t serial = 0;
  bool tree = false, fast = false, epoch = false, reinstall = false;
  const HighsBasis* reinstalled_basis = nullptr;  // trace basis, if reinstall
  // Outcome recorded at capture (the replay may legitimately differ).
  int expected_call = 0, expected_status = 0;
  double expected_objective = 0;
  int64_t expected_iterations = 0;
  std::vector<HighsNodeLpReplayBoundEdit> col_edits, row_edits;
};
class HighsNodeLpReplayObserver {
 public:
  virtual ~HighsNodeLpReplayObserver() {}
  // Epoch model as read from the trace (before it is passed to the solver).
  virtual void onEpochModel(const HighsLp& model) { (void)model; }
  // Called immediately before the native solve; solver holds the incoming basis.
  virtual void beforeSolve(const HighsNodeLpReplayRecord& record, Highs& solver) {
    (void)record; (void)solver;
  }
  virtual void afterSolve(const HighsNodeLpReplayRecord& record, Highs& solver,
                          HighsStatus call, double wall_seconds) {
    (void)record; (void)solver; (void)call; (void)wall_seconds;
  }
};

// Returns false for malformed/incomplete streams and status/objective mismatches.
// Parsing, updates, and basis installation are outside solve_seconds.
bool replayNodeLpTrace(const std::string& filename,
                       HighsNodeLpReplayResult& result, std::ostream& report,
                       bool ignore_time_limit = false,
                       HighsNodeLpReplayObserver* observer = nullptr);

#endif
