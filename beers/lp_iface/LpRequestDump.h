/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/LpRequestDump.h
 * @brief LP request dumps: the BEERS_LP_DUMP diagnostic and its file format.
 *
 * With BEERS_LP_DUMP set, LpSolverInterface::solve() of a backend writes
 * selected solve requests to
 * self-contained files: the model as the backend holds it, the start
 * basis, the request and the solve defaults, the standard backend's own
 * option deviations, and, after the solve, its outcome.  beers-lp-replay
 * (beers/check) reads them back.  Syntax, classes and the format:
 * beers/docs/lp_request_dump.md.
 *
 * Unset, the hook costs one load and branch per solve and changes nothing.
 * This header depends on the interface types and the standard library only.
 */
#ifndef LP_IFACE_LP_REQUEST_DUMP_H_
#define LP_IFACE_LP_REQUEST_DUMP_H_

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "beers/lp_iface/LpSolverTypes.h"

class LpSolverInterface;

// Class of a solve request.  The hook derives it from the request's hints;
// kRoot is set by the caller through LpRequestDumpScope (no hint names it).
//  kRoot     first solve of a MIP's main LP relaxation (outside sub-MIPs and
//            side threads), once per root (re)start
//  kTree     pair-tree node LP, its separation re-solves (kLpHintBilevelPairTree)
//  kProbe    complementarity probe re-solve (kLpHintComplProbe)
//  kCleanup  lambda-cleanup LP (kLpHintBilevelCleanup without kLpHintFaceLp)
//  kFace     face LP of the face-canonical branching point (kLpHintFaceLp)
//  kOther    every other request
enum class LpRequestClass : uint8_t {
  kNone = 0,
  kRoot,
  kTree,
  kProbe,
  kCleanup,
  kFace,
  kOther,
};
constexpr int kLpRequestClassCount = 7;
const char* lpRequestClassName(LpRequestClass cls);

// Names the class of the requests solved on this thread while it lives
// (kNone: no override; the hints decide).  Nests; a no-op while the
// diagnostic is off.
class LpRequestDumpScope {
 public:
  explicit LpRequestDumpScope(LpRequestClass cls);
  ~LpRequestDumpScope();
  LpRequestDumpScope(const LpRequestDumpScope&) = delete;
  LpRequestDumpScope& operator=(const LpRequestDumpScope&) = delete;

 private:
  bool active_;
  LpRequestClass saved_;
};

// The diagnostic is set and valid (parsed once per process).
bool lpRequestDumpActive();
// The message for a malformed BEERS_LP_DUMP value; empty when it is unset
// or valid.  The solver binary checks it at startup (usage error); any
// other process that solves with a malformed value stops at its first
// solve with this message (exit status 1).
std::string lpRequestDumpConfigError();

// Hook state carried across one solve (plain data, no allocation).
struct LpRequestDumpTicket {
  bool selected = false;
  LpRequestClass cls = LpRequestClass::kNone;
  int64_t occurrence = 0;
  int64_t serial = 0;
  bool by_any = false;  // selected by the class-less "any" counter only
  // Engine counters before the solve (LPs with the engine's routes only).
  int64_t node_accepted = 0, node_cold = 0, node_loads = 0;
  int64_t lane_answered = 0, lane_cold = 0;
  bool lane_fresh = false;  // the lane's engine had not solved yet
  bool composite = false;
};
// Called by LpSolverInterface::solve() for the outermost backend: counts
// the request and, when the selection names it, writes the request part of
// its dump.
void lpRequestDumpBefore(const LpSolverInterface& lp,
                         const LpSolveRequest& request,
                         LpRequestDumpTicket& ticket);
// Appends the outcome to the dump the ticket names (and ends the process
// when the selection asked for it).
void lpRequestDumpAfter(const LpSolverInterface& lp,
                        const LpSolveResult& result,
                        const LpRequestDumpTicket& ticket);
// The same for an LP that is a solver object itself, without the interface
// (declared with the HiGHS adapter, HighsLpBackend.h).

// BEERS_LP_SLOW_LOG (diagnostic): whether it is set, and one stderr line for
// a solve of the request that took longer than its threshold.
bool lpSlowLogActive();
void lpSlowLogNote(const LpSolveRequest& request, const LpSolveResult& result,
                   double seconds);

// ---- File format (version 1) ------------------------------------------------

constexpr uint32_t kLpRequestDumpVersion = 1;

// Outcome engine flags (LpRequestDumpOutcome::engine_flags).
enum LpRequestDumpEngineFlag : uint32_t {
  kLpDumpComposite = 1u << 0,        // the LP has the engine's routes
  kLpDumpNodeAnswered = 1u << 1,     // the node route answered
  kLpDumpNodeCold = 1u << 2,         // ... from a cold engine start (basis install)
  kLpDumpNodeLoaded = 1u << 3,       // the node workspace was built in this solve
  kLpDumpLaneAnswered = 1u << 4,     // the cleanup / face lane answered
  kLpDumpLaneCold = 1u << 5,         // ... from a cold start
  kLpDumpLaneFresh = 1u << 6,  // the lane's engine had not solved before
};

// One option of the standard backend that differs from its default.
struct LpRequestDumpOption {
  std::string name;
  uint8_t type = 0;  // 0 bool, 1 int, 2 double, 3 string
  int64_t i = 0;
  double d = 0.0;
  std::string s;
};

struct LpRequestDumpOutcome {
  LpStatus status = LpStatus::kNotSolved;
  LpReturn call_status = LpReturn::kOk;
  int32_t native_status = -1;
  double objective = kLpInf;
  LpSolutionStatus primal_status = LpSolutionStatus::kNone;
  LpSolutionStatus dual_status = LpSolutionStatus::kNone;
  bool basis_valid = false;
  double max_primal_infeasibility = kLpInf;
  double max_dual_infeasibility = kLpInf;
  LpCount simplex_iterations = -1;
  LpCount ipm_iterations = -1;
  LpCount crossover_iterations = -1;
  double work = 0.0;
  double seconds = 0.0;
  LpSolveRoute route = LpSolveRoute::kStandard;
  uint32_t engine_flags = 0;
};

// A dump as read back.  `request.interrupt` is always null; interrupt_set
// says whether the original request carried a flag.
struct LpRequestDumpFile {
  uint32_t version = 0;
  // Request block.
  std::string class_name;
  int64_t occurrence = 0;
  int64_t serial = 0;
  LpBackendKind backend = LpBackendKind::kNone;
  LpSolveRequest request;
  bool interrupt_set = false;
  LpMethod resolved_method = LpMethod::kDefault;
  double effort_at_start = 0.0;
  LpSolveDefaults defaults;
  uint32_t capabilities = 0;
  std::string provenance;
  // Model block.
  LpModel model;
  // Basis block (statuses only; a backend payload is not dumped).
  LpBasis basis;
  // Native options block: present when the standard backend reports its
  // option deviations.  entry: the standard backend's solve entry point
  // (0 the full run, 1 the minimal LP solve).
  bool has_native_options = false;
  uint8_t native_entry = 0;
  std::vector<LpRequestDumpOption> native_options;
  // Outcome block (missing when the process stopped before the solve ended).
  bool has_outcome = false;
  LpRequestDumpOutcome outcome;
  // The end block was read.
  bool complete = false;
};

// Writes `dump` to `path` (all blocks it holds, then the end block when
// dump.complete).  false with `error` set on failure.
bool lpRequestDumpWrite(const std::string& path, const LpRequestDumpFile& dump,
                        std::string* error);
// Reads `path`.  Unknown block tags are skipped.  false with `error` set on
// a bad magic, a newer version or a truncated block.
bool lpRequestDumpRead(const std::string& path, LpRequestDumpFile& dump,
                       std::string* error);

#endif  // LP_IFACE_LP_REQUEST_DUMP_H_
