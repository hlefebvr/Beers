// beers-lp-replay: solves LP request dumps (BEERS_LP_DUMP, format in
// beers/docs/lp_request_dump.md) with the native solver and with Beers LP.
//
//   beers-lp-replay DUMP... [--arms A,B,...] [--time-limit S] [--agree]
//                   [--tolerance T] [--beers-config auto|cold|node|lane]
//                   [--beers-perturb on|off] [--request-limits on|off]
//                   [--method dual|dumped] [--start dumped|slack]
//                   [--cold-entry route|on|off] [--sequence] [--roundtrip]
//                   [--expect-captured]
//
// Arms (one solve each, one thread):
//   native             the native solver (the LP interface's standard
//                      backend), dual simplex, LP presolve off, from the
//                      dumped basis or from slack
//   native-presolve    the same with its LP presolve on (cold)
//   beers-lp           Beers LP (beers::lp::DualSimplex) loaded with the
//                      dumped model, solveFromBasis from the dumped basis or
//                      from slack
//   presolve-beers-lp  the native LP presolve, Beers LP from slack on the
//                      reduced LP, postsolve, then the native clean-up
//                      simplex from the postsolved basis
//
// One line per solve, key=value:
//   LPREPLAY dump= class= occurrence= arm= status= objective= iterations=
//            cleanup_iterations= work= refactors= decline= recovery= proof=
//            refused= wall=
//            load_s= presolve_s= reduced_rows= reduced_cols= rows= cols= nnz=
//            [k_<kernel>= shares of the Beers LP solve's cycles, with
//            BEERS_LP_TIMERS=1] [a_<counter>= the engine solve's iteration
//            anatomy, engine arms]
// plus, per dump, LPREPLAY_DUMP (what the file holds), LPREPLAY_AGREE (with
// --agree or several arms), LPREPLAY_VERTEX (the native and the Beers LP arm
// both Optimal: their vertices compared), LPREPLAY_CAPTURED
// (--expect-captured) and LPREPLAY_ROUNDTRIP (--roundtrip).
//
// Exit status: 0; 1 usage or unreadable dump; 2 a requested check failed.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include "Highs.h"
#include "beers/lp/DualSimplex.h"
#include "beers/lp/Env.h"
#include "beers/lp/Timers.h"
#include "beers/lp_iface/HighsLpBackend.h"
#include "beers/lp_iface/LpRequestDump.h"
#include "beers/lp_iface/LpSolverInterface.h"

namespace {

using Clock = std::chrono::steady_clock;
double since(Clock::time_point t0) {
  return std::chrono::duration<double>(Clock::now() - t0).count();
}

enum class BeersConfig { kAuto, kCold, kNode, kLane };

struct Options {
  std::vector<std::string> dumps;
  std::vector<std::string> arms{"native", "native-presolve", "beers-lp",
                                "presolve-beers-lp"};
  double time_limit = 600;
  bool agree = false;
  double tolerance = 1e-6;
  BeersConfig beers = BeersConfig::kAuto;
  bool perturb = true;
  bool request_limits = true;
  bool dumped_method = false;
  bool roundtrip = false;
  bool expect_captured = false;
  bool slack = false;     // --start slack: ignore the dumped basis
  bool sequence = false;  // --sequence
  // --cold-entry: the entry perturbation of the engine's cold entry from a
  // basis: -1 the node route's rule (root requests only), 0 off, 1 on.
  int cold_entry = -1;
};

struct Outcome {
  std::string arm, status = "NotRun", decline = "-", recovery = "-", refused = "-", proof = "-";
  double objective = std::nan("");
  int64_t iterations = -1, cleanup_iterations = -1, refactors = -1;
  int64_t engine_iterations = -1;
  double work = -1, wall = 0, load_s = 0, presolve_s = -1;
  int64_t reduced_rows = -1, reduced_cols = -1;
  std::string kernels;
  // Start of the Beers LP solve: basis, slack, continued (--sequence).
  std::string start = "-";
  // For the agreement check: a definitive status (Optimal, Infeasible,
  // Unbounded) and, with Optimal, the objective.
  bool definitive = false;
  // Beers LP arm, for --expect-captured.
  bool engine_ran = false;
  beers::lp::Status engine_status = beers::lp::Status::kNotSolved;
  double engine_objective = 0;
  bool engine_bound = false;
  // The optimal vertex (Optimal outcomes of the native and Beers LP arms):
  // statuses and column values.
  bool vertex = false;
  std::vector<LpBasisStatus> col_status, row_status;
  std::vector<double> x;
};

void usage() {
  std::fprintf(stderr,
               "usage: beers-lp-replay DUMP... [--arms native,native-presolve,"
               "beers-lp,presolve-beers-lp]\n"
               "       [--time-limit S] [--agree] [--tolerance T]\n"
               "       [--beers-config auto|cold|node|lane] "
               "[--beers-perturb on|off]\n"
               "       [--request-limits on|off] [--method dual|dumped]\n"
               "       [--start dumped|slack] [--cold-entry route|on|off] "
               "[--sequence]\n"
               "       [--roundtrip] [--expect-captured]\n");
}

bool onOff(const char* v, bool& out) {
  if (std::strcmp(v, "on") == 0) {
    out = true;
    return true;
  }
  if (std::strcmp(v, "off") == 0) {
    out = false;
    return true;
  }
  return false;
}

bool parseArgs(int argc, char** argv, Options& o) {
  for (int k = 1; k < argc; ++k) {
    const std::string a = argv[k];
    auto value = [&]() -> const char* {
      return k + 1 < argc ? argv[++k] : nullptr;
    };
    if (a == "--arms") {
      const char* v = value();
      if (!v) return false;
      o.arms.clear();
      std::string s = v;
      size_t start = 0;
      for (;;) {
        const size_t c = s.find(',', start);
        const std::string arm = s.substr(start, c - start);
        if (arm != "native" && arm != "native-presolve" && arm != "beers-lp" &&
            arm != "presolve-beers-lp") {
          std::fprintf(stderr, "unknown arm '%s'\n", arm.c_str());
          return false;
        }
        o.arms.push_back(arm);
        if (c == std::string::npos) break;
        start = c + 1;
      }
    } else if (a == "--time-limit") {
      const char* v = value();
      char* end = nullptr;
      if (!v || (o.time_limit = std::strtod(v, &end), *end != '\0') ||
          !(o.time_limit > 0))
        return false;
    } else if (a == "--tolerance") {
      const char* v = value();
      char* end = nullptr;
      if (!v || (o.tolerance = std::strtod(v, &end), *end != '\0') ||
          !(o.tolerance > 0))
        return false;
    } else if (a == "--agree") {
      o.agree = true;
    } else if (a == "--beers-config") {
      const char* v = value();
      if (!v) return false;
      const std::string s = v;
      if (s == "auto") o.beers = BeersConfig::kAuto;
      else if (s == "cold") o.beers = BeersConfig::kCold;
      else if (s == "node") o.beers = BeersConfig::kNode;
      else if (s == "lane") o.beers = BeersConfig::kLane;
      else return false;
    } else if (a == "--beers-perturb") {
      const char* v = value();
      if (!v || !onOff(v, o.perturb)) return false;
    } else if (a == "--request-limits") {
      const char* v = value();
      if (!v || !onOff(v, o.request_limits)) return false;
    } else if (a == "--method") {
      const char* v = value();
      if (!v) return false;
      if (std::strcmp(v, "dual") == 0) o.dumped_method = false;
      else if (std::strcmp(v, "dumped") == 0) o.dumped_method = true;
      else return false;
    } else if (a == "--start") {
      const char* v = value();
      if (!v) return false;
      if (std::strcmp(v, "dumped") == 0) o.slack = false;
      else if (std::strcmp(v, "slack") == 0) o.slack = true;
      else return false;
    } else if (a == "--cold-entry") {
      const char* v = value();
      if (!v) return false;
      if (std::strcmp(v, "route") == 0) o.cold_entry = -1;
      else if (std::strcmp(v, "on") == 0) o.cold_entry = 1;
      else if (std::strcmp(v, "off") == 0) o.cold_entry = 0;
      else return false;
    } else if (a == "--sequence") {
      o.sequence = true;
    } else if (a == "--roundtrip") {
      o.roundtrip = true;
    } else if (a == "--expect-captured") {
      o.expect_captured = true;
    } else if (!a.empty() && a[0] == '-') {
      std::fprintf(stderr, "unknown option '%s'\n", a.c_str());
      return false;
    } else {
      o.dumps.push_back(a);
    }
  }
  return !o.dumps.empty();
}

std::string baseName(const std::string& p) {
  const size_t s = p.find_last_of('/');
  return s == std::string::npos ? p : p.substr(s + 1);
}

// ---- Bitwise comparisons ---------------------------------------------------------

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
  return a.size() == b.size() &&
         (a.empty() || std::memcmp(a.data(), b.data(), sizeof(T) * a.size()) == 0);
}
bool sameBits(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

bool sameModel(const LpModel& a, const LpModel& b, std::string& why) {
  if (a.num_col != b.num_col || a.num_row != b.num_row) why = "dimensions";
  else if (a.sense != b.sense) why = "sense";
  else if (!sameBits(a.offset, b.offset)) why = "offset";
  else if (!sameBits(a.col_cost, b.col_cost)) why = "costs";
  else if (!sameBits(a.col_lower, b.col_lower) || !sameBits(a.col_upper, b.col_upper))
    why = "column bounds";
  else if (!sameBits(a.row_lower, b.row_lower) || !sameBits(a.row_upper, b.row_upper))
    why = "row bounds";
  else if (!sameBits(a.a_start, b.a_start) || !sameBits(a.a_index, b.a_index) ||
           !sameBits(a.a_value, b.a_value))
    why = "matrix";
  else
    return true;
  return false;
}

bool readFile(const std::string& path, std::string& out) {
  std::FILE* f = std::fopen(path.c_str(), "rb");
  if (!f) return false;
  char buf[1 << 16];
  size_t n;
  out.clear();
  while ((n = std::fread(buf, 1, sizeof buf, f)) > 0) out.append(buf, n);
  std::fclose(f);
  return true;
}

// Reload, rewrite and compare; then load the model into the native solver
// and read it back.
bool roundtrip(const std::string& path, const LpRequestDumpFile& d) {
  std::string why;
  const std::string copy = path + ".roundtrip";
  bool ok = lpRequestDumpWrite(copy, d, &why);
  std::string a, b;
  bool bytes = ok && readFile(path, a) && readFile(copy, b) && a == b;
  LpRequestDumpFile again;
  bool reread = ok && lpRequestDumpRead(copy, again, &why);
  std::remove(copy.c_str());
  bool fields = reread && sameModel(d.model, again.model, why) &&
                again.basis.valid == d.basis.valid &&
                sameBits(again.basis.col_status, d.basis.col_status) &&
                sameBits(again.basis.row_status, d.basis.row_status) &&
                sameBits(again.request.objective_cutoff, d.request.objective_cutoff) &&
                again.request.hints == d.request.hints &&
                again.has_outcome == d.has_outcome;
  // The native solver holds exactly the dumped model.
  bool native = false;
  {
    std::unique_ptr<LpSolverInterface> lp = createLpSolver(LpNodeEngine::kNone);
    LpModel back;
    std::string nwhy;
    native = lp->loadModel(d.model) != LpReturn::kError &&
             lp->getModel(back) != LpReturn::kError &&
             sameModel(d.model, back, nwhy);
    if (!native && why.empty()) why = "native reload: " + nwhy;
  }
  const bool pass = bytes && fields && native;
  std::printf("LPREPLAY_ROUNDTRIP dump=%s bytes=%d fields=%d native=%d ok=%d%s%s\n",
              baseName(path).c_str(), bytes ? 1 : 0, fields ? 1 : 0, native ? 1 : 0,
              pass ? 1 : 0, pass ? "" : " why=", pass ? "" : why.c_str());
  return pass;
}

// ---- Native arms -------------------------------------------------------------------

bool skippedNativeOption(const std::string& name) {
  static const char* const kSkip[] = {
      "output_flag", "log_to_console", "log_file", "time_limit", "threads",
      "presolve", "solver", "objective_bound", "simplex_iteration_limit",
      "infinite_bound", "solution_file", "write_solution_to_file",
      "write_model_to_file", "write_model_file", "read_solution_file",
      "read_basis_file", "write_basis_file", "write_presolved_model_to_file",
      "write_presolved_model_file", "write_iis_model_file", "ranging",
  };
  for (const char* s : kSkip)
    if (name == s) return true;
  return false;
}

void applyNativeOptions(Highs& h, const LpRequestDumpFile& d) {
  for (const LpRequestDumpOption& x : d.native_options) {
    if (skippedNativeOption(x.name)) continue;
    HighsStatus st = HighsStatus::kOk;
    switch (x.type) {
      case 0: st = h.setOptionValue(x.name, x.i != 0); break;
      case 1: st = h.setOptionValue(x.name, HighsInt(x.i)); break;
      case 2: st = h.setOptionValue(x.name, x.d); break;
      default: st = h.setOptionValue(x.name, x.s); break;
    }
    if (st == HighsStatus::kError)
      std::fprintf(stderr, "beers-lp-replay: option %s not applied\n", x.name.c_str());
  }
}

double cutoffOf(const LpRequestDumpFile& d, const Options& o) {
  return o.request_limits ? d.request.objective_cutoff : kLpInf;
}
LpCount iterationLimitOf(const LpRequestDumpFile& d, const Options& o) {
  if (!o.request_limits) return kLpCountInf;
  return d.request.iteration_limit < kLpCountInf ? d.request.iteration_limit
                                                 : d.defaults.iteration_limit;
}
bool warmStart(const LpRequestDumpFile& d) {
  return d.basis.valid && d.request.start == LpStart::kWarm;
}

const char* lpStatusKey(LpStatus s) {
  switch (s) {
    case LpStatus::kNotSolved: return "NotSolved";
    case LpStatus::kOptimal: return "Optimal";
    case LpStatus::kInfeasible: return "Infeasible";
    case LpStatus::kUnbounded: return "Unbounded";
    case LpStatus::kUnboundedOrInfeasible: return "UnboundedOrInfeasible";
    case LpStatus::kObjectiveCutoff: return "Cutoff";
    case LpStatus::kIterationLimit: return "IterationLimit";
    case LpStatus::kTimeLimit: return "TimeLimit";
    case LpStatus::kWorkLimit: return "WorkLimit";
    case LpStatus::kInterrupted: return "Interrupted";
    case LpStatus::kUnknown: return "Unknown";
    case LpStatus::kError: return "Error";
  }
  return "Unrecognised";
}

Outcome runNative(const LpRequestDumpFile& d, const Options& o, bool presolve) {
  Outcome out;
  out.arm = presolve ? "native-presolve" : "native";
  std::unique_ptr<LpSolverInterface> lp = createLpSolver(LpNodeEngine::kNone);
  HighsLpBackend* h = HighsLpBackend::from(lp.get());
  if (h) applyNativeOptions(h->highs(), d);
  LpSettings s;
  s.output = LpToggle::kOff;
  s.threads = LpThreads::kSerial;
  s.presolve = presolve ? LpToggle::kOn : LpToggle::kOff;
  if (d.defaults.primal_feasibility_tolerance > 0)
    s.primal_feasibility_tolerance = d.defaults.primal_feasibility_tolerance;
  if (d.defaults.dual_feasibility_tolerance > 0)
    s.dual_feasibility_tolerance = d.defaults.dual_feasibility_tolerance;
  if (lp->configure(s) == LpReturn::kError || lp->loadModel(d.model) == LpReturn::kError) {
    out.status = "Error";
    out.refused = "load";
    return out;
  }
  const bool warm = !presolve && warmStart(d) && !o.slack;
  if (warm && lp->setBasis(d.basis) == LpReturn::kError) out.refused = "basis";
  LpSolveRequest q;
  q.start = warm ? LpStart::kWarm : LpStart::kCold;
  q.method = o.dumped_method && d.request.method != LpMethod::kDefault
                 ? d.request.method
                 : LpMethod::kDualSimplex;
  q.presolve = presolve ? LpToggle::kOn : LpToggle::kOff;
  q.time_limit = o.time_limit;
  q.objective_cutoff = cutoffOf(d, o);
  q.iteration_limit = iterationLimitOf(d, o);
  out.start = warm ? "basis" : "slack";
  LpSolveResult r;
  const auto t0 = Clock::now();
  lp->solve(q, r);
  out.wall = since(t0);
  out.status = lpStatusKey(r.status);
  out.objective = r.objective;
  out.iterations = r.simplex_iterations;
  out.work = r.work;
  out.definitive = r.status == LpStatus::kOptimal || r.status == LpStatus::kInfeasible ||
                   r.status == LpStatus::kUnbounded;
  LpBasis b;
  if (r.status == LpStatus::kOptimal && lp->primalValuesValid() &&
      lp->getBasis(b) == LpReturn::kOk && b.valid) {
    out.vertex = true;
    out.col_status = b.col_status;
    out.row_status = b.row_status;
    out.x = lp->colValues();
  }
  return out;
}

// ---- Beers LP arms -------------------------------------------------------------

const char* engineStatusKey(beers::lp::Status s) {
  switch (s) {
    case beers::lp::Status::kNotSolved: return "NotSolved";
    case beers::lp::Status::kOptimal: return "Optimal";
    case beers::lp::Status::kCutoff: return "Cutoff";
    case beers::lp::Status::kInfeasible: return "Infeasible";
    case beers::lp::Status::kIterationLimit: return "IterationLimit";
    case beers::lp::Status::kTimeLimit: return "TimeLimit";
    case beers::lp::Status::kUnreliable: return "Unreliable";
    case beers::lp::Status::kUnbounded: return "Unbounded";
  }
  return "Unrecognised";
}

// Which configuration auto picks for a dump: the in-solver one for the
// classes Beers LP answers there, the cold one otherwise.
BeersConfig resolveConfig(const LpRequestDumpFile& d, BeersConfig c) {
  if (c != BeersConfig::kAuto) return c;
  if (d.class_name == "tree" || d.class_name == "probe") return BeersConfig::kNode;
  if (d.class_name == "cleanup" || d.class_name == "face") return BeersConfig::kLane;
  return BeersConfig::kCold;
}

// Configures `ds` before its load:
//  cold  an engine that answers on its own (Config::standalone: no fallback
//        stands behind a cold answer): certified infeasibility, the
//        standalone recoveries and the standalone entry perturbation
//        (--beers-perturb off leaves the solve unperturbed); the engine's
//        exact DSE update and the native tolerances, not the lane's 1e-9
//        primal tolerance and approximate update (those serve the cleanup
//        LPs' conditioning and per-call cost).
//  node  the node route's workspace (pair-tree LPs: the artificial box as
//        the phase-1 side; probe LPs of models without pairs: no entry
//        perturbation; root requests: the entry perturbation also on the
//        cold entry; the recovery chain before a decline).
//  lane  the cleanup lane's engine.
void configure(beers::lp::DualSimplex& ds, const LpRequestDumpFile& d, BeersConfig c,
               const Options& o) {
  const double tolP = d.defaults.primal_feasibility_tolerance > 0
                          ? d.defaults.primal_feasibility_tolerance
                          : 1e-7;
  const double tolD = d.defaults.dual_feasibility_tolerance > 0
                          ? d.defaults.dual_feasibility_tolerance
                          : 1e-7;
  ds.tolerances().primal = tolP;
  ds.tolerances().dual = tolD;
  beers::lp::Config& cfg = ds.config();
  switch (c) {
    case BeersConfig::kNode:
      if (d.request.hints & kLpHintBilevelPairTree)
        cfg.phase1ArtificialBox = true;
      else
        cfg.entryPerturb = false;
      cfg.recoverDeclines = true;
      break;
    case BeersConfig::kLane:
      cfg.certifiedInfeasible = true;
      cfg.entryPerturb = false;
      ds.tolerances().primal = std::min(tolP, 1e-9);
      cfg.weightUpdate = 2;
      // The lane's restarts before a decline, without the tolerance claim
      // at its own primal tolerance (BeersLpCleanupLane::solve).
      cfg.recoverDeclines = true;
      cfg.toleranceClaim = false;
      if (d.model.num_row >= 1000) {
        cfg.entryPerturb = true;
        cfg.perturbColdSolves = true;
        cfg.perturbFreeAbort = 0;
      }
      break;
    default:
      cfg.certifiedInfeasible = true;
      cfg.standalone = true;
      cfg.entryPerturb = o.perturb;
      cfg.perturbColdSolves = o.perturb;
      break;
  }
}

std::string kernelShares(const beers::lp::DualSimplex& ds, const beers::lp::Counters& before,
                         uint64_t total) {
  if (!beers::lp::timersOn() || total == 0) return std::string();
  static const char* const kNames[beers::lp::kKernelCycleCount] = {
      "refactor", "chuzr", "btran", "price", "ratio",
      "ftran", "tau", "verify", "eta", "weightseed"};
  const auto& c = ds.counters();
  std::string s;
  char buf[64];
  for (int k = 0; k < beers::lp::kKernelCycleCount; ++k) {
    std::snprintf(buf, sizeof buf, " k_%s=%.4f", kNames[k],
                  double(c.cycles[k] - before.cycles[k]) / double(total));
    s += buf;
  }
  uint64_t primal = 0;
  for (int k = 0; k < beers::lp::kPrimalCycleCount; ++k)
    primal += c.primalCycles[k] - before.primalCycles[k];
  std::snprintf(buf, sizeof buf, " k_primal=%.4f", double(primal) / double(total));
  s += buf;
  return s;
}

// The solve's iteration anatomy (counter deltas): dual and primal
// iterations by kind, degenerate steps, bound flips, shifts, phase 1,
// refactors by reason, recoveries.
std::string anatomy(const beers::lp::DualSimplex& ds, const beers::lp::Counters& b) {
  const auto& c = ds.counters();
  int64_t recovery = 0;
  for (int k = 0; k < beers::lp::kRecoveryCount; ++k)
    recovery += c.recoveryIterations[k] - b.recoveryIterations[k];
  char buf[768];
  std::snprintf(
      buf, sizeof buf,
      " a_dual=%lld a_primal=%lld a_p1prim=%lld a_p1dual=%lld a_ddegen=%lld a_pdegen=%lld "
      "a_flipit=%lld a_flips=%lld a_shifts=%lld a_shiftremovals=%lld a_cleanups=%lld "
      "a_tiepert=%lld a_ladderit=%lld a_entrypert=%lld a_entryshifts=%lld a_stalls=%lld "
      "a_rejected=%lld a_accfail=%lld a_recovery_it=%lld a_artif=%lld a_weightseeds=%lld "
      "a_ref_count=%lld a_ref_eta=%lld a_ref_acc=%lld a_ref_rej=%lld a_ref_cost=%lld a_ref_ft=%lld",
      (long long)(c.iterations - b.iterations),
      (long long)(c.primalIterations - b.primalIterations),
      (long long)(c.primalPhase1Iterations - b.primalPhase1Iterations),
      (long long)(c.phase1Iterations - b.phase1Iterations),
      (long long)(c.dualDegenerate - b.dualDegenerate),
      (long long)(c.primalDegenerate - b.primalDegenerate),
      (long long)(c.flipIterations - b.flipIterations),
      (long long)(c.boundFlips - b.boundFlips), (long long)(c.costShifts - b.costShifts),
      (long long)(c.shiftRemovals - b.shiftRemovals),
      (long long)(c.primalCleanups - b.primalCleanups),
      (long long)(c.tiePerturbations - b.tiePerturbations),
      (long long)(c.tieLadderIterations - b.tieLadderIterations),
      (long long)(c.entryPerturbations - b.entryPerturbations),
      (long long)(c.entryShifts - b.entryShifts), (long long)(c.stalls - b.stalls),
      (long long)(c.rejectedRows - b.rejectedRows),
      (long long)(c.accuracyFailures - b.accuracyFailures), (long long)recovery,
      (long long)(c.artificialBounds - b.artificialBounds),
      (long long)(c.weightSeeds - b.weightSeeds),
      (long long)(c.refactorReasons[int(beers::lp::RefactorReason::kUpdateCount)] -
                  b.refactorReasons[int(beers::lp::RefactorReason::kUpdateCount)]),
      (long long)(c.refactorReasons[int(beers::lp::RefactorReason::kEtaWork)] -
                  b.refactorReasons[int(beers::lp::RefactorReason::kEtaWork)]),
      (long long)(c.refactorReasons[int(beers::lp::RefactorReason::kAccuracy)] -
                  b.refactorReasons[int(beers::lp::RefactorReason::kAccuracy)]),
      (long long)(c.refactorReasons[int(beers::lp::RefactorReason::kUpdateRejected)] -
                  b.refactorReasons[int(beers::lp::RefactorReason::kUpdateRejected)]),
      (long long)(c.refactorReasons[int(beers::lp::RefactorReason::kCost)] -
                  b.refactorReasons[int(beers::lp::RefactorReason::kCost)]),
      (long long)(c.refactorReasons[int(beers::lp::RefactorReason::kFtLimit)] -
                  b.refactorReasons[int(beers::lp::RefactorReason::kFtLimit)]));
  std::string out = buf;
  std::snprintf(buf, sizeof buf,
                " a_p1runs=%lld a_p1trig=%lld a_sh_install=%lld a_sh_ratio=%lld a_sh_repair=%lld "
                "a_sh_leftover=%lld a_sideflips=%lld a_sh_passed=%lld a_sh_edit=%lld "
                "a_p1samples=%lld a_shsamples=%lld a_dualrefines=%lld a_verifyfail=%lld a_tauswitch=%lld",
                (long long)(c.phase1Runs - b.phase1Runs), (long long)(c.phase1Triggers - b.phase1Triggers),
                (long long)(c.shiftsInstall - b.shiftsInstall), (long long)(c.shiftsRatio - b.shiftsRatio),
                (long long)(c.perturbRepairShifts - b.perturbRepairShifts),
                (long long)(c.phase1Leftovers - b.phase1Leftovers),
                (long long)(c.sideFlipsAtStart - b.sideFlipsAtStart),
                (long long)(c.shiftsPassed - b.shiftsPassed),
                (long long)(c.shiftsEdit - b.shiftsEdit), (long long)(c.phase1Samples - b.phase1Samples),
                (long long)(c.phase1ShiftSamples - b.phase1ShiftSamples),
                (long long)(c.dualRefines - b.dualRefines), (long long)(c.verifyFailures - b.verifyFailures),
                (long long)(c.tauSwitches - b.tauSwitches));
  return out + buf;
}

// One Beers LP solve of `model`: from `basis` (invalid: slack) after a
// fresh configure and load, or (`warm`) as a warm solve of the state `ds`
// holds, with the full bound diff against that state (the order in which
// the node route applies its logged edits).
void engineSolve(const LpModel& model, const LpBasis& basis, const LpRequestDumpFile& d,
                 BeersConfig c, const Options& o, double cutoff, LpCount iteration_limit,
                 double time_left, Outcome& out, beers::lp::DualSimplex& ds,
                 bool warm = false) {
  if (model.sense == LpSense::kMaximize) {
    out.status = "Refused";
    out.refused = "maximise";
    return;
  }
  if (model.num_col <= 0 || model.num_row <= 0) {
    out.status = "Refused";
    out.refused = "empty";
    return;
  }
  const auto t0 = Clock::now();
  std::string why;
  if (!warm) configure(ds, d, c, o);
  if (!warm && !ds.load(model, &why)) {
    out.load_s = since(t0);
    out.status = "Refused";
    out.refused = "load:" + (why.empty() ? std::string("refused") : why);
    for (char& ch : out.refused)
      if (ch == ' ') ch = '_';
    return;
  }
  out.load_s = since(t0);
  beers::lp::Request r;
  r.cutoff = cutoff;
  r.iterationLimit = iteration_limit;
  // The node route's root requests take the entry perturbation also on a
  // cold entry (BeersLpRoute::solveOnce).
  if (c == BeersConfig::kNode && (d.request.hints & kLpHintBilevelRoot))
    r.perturbColdEntry = true;
  if (o.cold_entry >= 0) r.perturbColdEntry = o.cold_entry == 1;
  // The lane's cold solves run the exact weight update
  // (BeersLpCleanupLane::solve).
  if (c == BeersConfig::kLane && !warm) r.exactWeightsAfter = 0;
  r.timeLimit = std::max(0.0, time_left - out.load_s);
  beers::lp::Edits bounds;
  bounds.full = true;
  bounds.colLower = model.col_lower.data();
  bounds.colUpper = model.col_upper.data();
  bounds.rowLower = model.row_lower.data();
  bounds.rowUpper = model.row_upper.data();
  if (c == BeersConfig::kLane) bounds.colCost = model.col_cost.data();
  const int64_t refactors0 = ds.counters().refactors;
  const double work0 = ds.factor().iterationWork();
  const beers::lp::Counters counters0 = ds.counters();
  // The lane's cold primal start: a primal request from a basis runs
  // primal phase 2 from it (weights carried, as the lane passes them).
  beers::lp::WeightMode weights = beers::lp::WeightMode::kExactIfSmall;
  if (c == BeersConfig::kLane && basis.valid &&
      d.request.method == LpMethod::kPrimalSimplex) {
    r.method = beers::lp::Method::kPrimalIfFeasible;
    weights = beers::lp::WeightMode::kCarry;
  }
  const uint64_t c0 = beers::lp::readTsc();
  const beers::lp::Result res =
      warm ? ds.solve(bounds, r) : ds.solveFromBasis(basis, r, weights, &bounds);
  const uint64_t cycles = beers::lp::readTsc() - c0;
  out.wall = since(t0);
  out.engine_ran = true;
  out.engine_status = res.status;
  out.engine_objective = res.objective;
  out.engine_bound = res.objectiveIsBound;
  out.status = engineStatusKey(res.status);
  out.objective = res.objective;
  out.iterations = res.iterations;
  out.refactors = ds.counters().refactors - refactors0;
  out.work = ds.factor().iterationWork() - work0;
  if (res.status == beers::lp::Status::kUnreliable)
    out.decline = beers::lp::declineName(res.reason);
  if (res.recovery != beers::lp::Recovery::kNone)
    out.recovery = std::string(beers::lp::recoveryName(res.recovery)) + ":" +
                   beers::lp::declineName(res.recoveredFrom);
  if (res.proof != beers::lp::InfeasibleProof::kNone) out.proof = beers::lp::proofName(res.proof);
  out.definitive = res.status == beers::lp::Status::kOptimal ||
                   res.status == beers::lp::Status::kInfeasible ||
                   res.status == beers::lp::Status::kUnbounded;
  out.kernels = kernelShares(ds, counters0, cycles) + anatomy(ds, counters0);
  if (res.status == beers::lp::Status::kOptimal) {
    LpBasis b;
    ds.getBasis(b);
    out.vertex = b.valid;
    out.col_status = b.col_status;
    out.row_status = b.row_status;
    ds.getColValues(out.x);
  }
}

// --sequence: one engine over the dumps of one LP, in the given order.  A
// dump whose in-solver answer was a warm node-route solve (outcome flags)
// continues the state the previous replayed solve ended at, with the full
// bound diff (the order in which the node route applies its logged edits),
// while the matrix and costs stay the same; any other dump starts a fresh
// engine from its dumped basis.  The in-solver engine may instead have
// continued from a kept state of an earlier node (a restore), which a
// replay cannot see: those solves differ.
struct Sequence {
  std::unique_ptr<beers::lp::DualSimplex> ds;
  LpModel model;
  BeersConfig config = BeersConfig::kCold;
};

bool sameStructure(const LpModel& a, const LpModel& b) {
  return a.num_col == b.num_col && a.num_row == b.num_row && a.sense == b.sense &&
         sameBits(a.offset, b.offset) && sameBits(a.col_cost, b.col_cost) &&
         sameBits(a.a_start, b.a_start) && sameBits(a.a_index, b.a_index) &&
         sameBits(a.a_value, b.a_value);
}

Outcome runBeers(const LpRequestDumpFile& d, const Options& o, Sequence* seq) {
  Outcome out;
  out.arm = "beers-lp";
  const BeersConfig c = resolveConfig(d, o.beers);
  LpBasis slack;
  const LpBasis& start = warmStart(d) && !o.slack ? d.basis : slack;
  if (!seq) {
    beers::lp::DualSimplex ds;
    engineSolve(d.model, start, d, c, o, cutoffOf(d, o), iterationLimitOf(d, o),
                o.time_limit, out, ds);
    out.start = start.valid ? "basis" : "slack";
    return out;
  }
  const uint32_t f = d.has_outcome ? d.outcome.engine_flags : 0u;
  const bool warm = seq->ds && seq->ds->hasState() && seq->config == c &&
                    (f & kLpDumpNodeAnswered) && !(f & kLpDumpNodeCold) &&
                    sameStructure(seq->model, d.model);
  if (!warm) {
    seq->ds.reset(new beers::lp::DualSimplex);
    seq->model = d.model;
    seq->config = c;
  }
  engineSolve(d.model, start, d, c, o, cutoffOf(d, o), iterationLimitOf(d, o), o.time_limit,
              out, *seq->ds, warm);
  out.start = warm ? "continued" : start.valid ? "basis" : "slack";
  return out;
}

HighsLp toHighsLp(const LpModel& m) {
  HighsLp lp;
  lp.num_col_ = m.num_col;
  lp.num_row_ = m.num_row;
  lp.sense_ = m.sense == LpSense::kMaximize ? ObjSense::kMaximize : ObjSense::kMinimize;
  lp.offset_ = m.offset;
  lp.col_cost_ = m.col_cost;
  lp.col_lower_ = m.col_lower;
  lp.col_upper_ = m.col_upper;
  lp.row_lower_ = m.row_lower;
  lp.row_upper_ = m.row_upper;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = m.num_col;
  lp.a_matrix_.num_row_ = m.num_row;
  lp.a_matrix_.start_.assign(m.a_start.begin(), m.a_start.end());
  lp.a_matrix_.index_.assign(m.a_index.begin(), m.a_index.end());
  lp.a_matrix_.value_ = m.a_value;
  return lp;
}

LpModel fromHighsLp(const HighsLp& in) {
  HighsLp lp = in;
  lp.a_matrix_.ensureColwise();
  LpModel m;
  m.num_col = LpIndex(lp.num_col_);
  m.num_row = LpIndex(lp.num_row_);
  m.sense = lp.sense_ == ObjSense::kMaximize ? LpSense::kMaximize : LpSense::kMinimize;
  m.offset = lp.offset_;
  m.col_cost = lp.col_cost_;
  m.col_lower = lp.col_lower_;
  m.col_upper = lp.col_upper_;
  m.row_lower = lp.row_lower_;
  m.row_upper = lp.row_upper_;
  m.a_start.assign(lp.a_matrix_.start_.begin(), lp.a_matrix_.start_.end());
  if (m.a_start.empty()) m.a_start.assign(size_t(m.num_col) + 1, 0);
  m.a_index.assign(lp.a_matrix_.index_.begin(), lp.a_matrix_.index_.end());
  m.a_value = lp.a_matrix_.value_;
  return m;
}

const char* modelStatusKey(HighsModelStatus s) {
  switch (s) {
    case HighsModelStatus::kOptimal: return "Optimal";
    case HighsModelStatus::kInfeasible: return "Infeasible";
    case HighsModelStatus::kUnbounded: return "Unbounded";
    case HighsModelStatus::kUnboundedOrInfeasible: return "UnboundedOrInfeasible";
    case HighsModelStatus::kObjectiveBound: return "Cutoff";
    case HighsModelStatus::kIterationLimit: return "IterationLimit";
    case HighsModelStatus::kTimeLimit: return "TimeLimit";
    case HighsModelStatus::kNotset: return "NotSet";
    default: return "Other";
  }
}

Outcome runPresolveBeers(const LpRequestDumpFile& d, const Options& o) {
  Outcome out;
  out.arm = "presolve-beers-lp";
  out.start = "slack";
  Highs h;
  h.setOptionValue("output_flag", false);
  applyNativeOptions(h, d);
  h.setOptionValue("threads", HighsInt(1));
  h.setOptionValue("presolve", std::string("on"));
  h.setOptionValue("time_limit", o.time_limit);
  if (d.defaults.primal_feasibility_tolerance > 0)
    h.setOptionValue("primal_feasibility_tolerance", d.defaults.primal_feasibility_tolerance);
  if (d.defaults.dual_feasibility_tolerance > 0)
    h.setOptionValue("dual_feasibility_tolerance", d.defaults.dual_feasibility_tolerance);
  if (h.passModel(toHighsLp(d.model)) == HighsStatus::kError) {
    out.status = "Error";
    out.refused = "load";
    return out;
  }
  const auto t0 = Clock::now();
  h.presolve();
  out.presolve_s = since(t0);
  const HighsPresolveStatus ps = h.getModelPresolveStatus();
  if (ps == HighsPresolveStatus::kInfeasible || ps == HighsPresolveStatus::kUnboundedOrInfeasible) {
    out.wall = since(t0);
    out.status = ps == HighsPresolveStatus::kInfeasible ? "Infeasible" : "UnboundedOrInfeasible";
    out.refused = "presolve-decided";
    out.definitive = ps == HighsPresolveStatus::kInfeasible;
    return out;
  }
  if (ps != HighsPresolveStatus::kReduced && ps != HighsPresolveStatus::kReducedToEmpty &&
      ps != HighsPresolveStatus::kNotReduced) {
    out.wall = since(t0);
    out.status = "Error";
    out.refused = "presolve-status-" + std::to_string(int(ps));
    return out;
  }
  const LpModel reduced = fromHighsLp(h.getPresolvedLp());
  out.reduced_rows = reduced.num_row;
  out.reduced_cols = reduced.num_col;
  HighsSolution sol;
  HighsBasis basis;
  beers::lp::DualSimplex ds;
  if (reduced.num_col > 0 && reduced.num_row > 0) {
    Outcome eng;
    LpBasis slack;
    engineSolve(reduced, slack, d, BeersConfig::kCold, o, kLpInf, kLpCountInf,
                o.time_limit - since(t0), eng, ds);
    out.engine_iterations = eng.iterations;
    out.refactors = eng.refactors;
    out.work = eng.work;
    out.kernels = eng.kernels;
    out.load_s = eng.load_s;
    out.decline = eng.decline;
    out.recovery = eng.recovery;
    out.proof = eng.proof;
    if (eng.engine_status != beers::lp::Status::kOptimal) {
      // Infeasible / Unbounded of the reduced LP answer the LP; any other
      // ending stops the arm before postsolve.
      out.wall = since(t0);
      out.status = eng.status;
      out.refused = eng.refused == "-" ? std::string("engine-not-optimal") : eng.refused;
      out.iterations = eng.iterations;
      out.objective = eng.objective;
      out.definitive = eng.definitive;
      return out;
    }
    ds.getColValues(sol.col_value);
    ds.getRowValues(sol.row_value);
    ds.getColDuals(sol.col_dual);
    ds.getRowDuals(sol.row_dual);
    LpBasis b;
    ds.getBasis(b);
    basis.col_status.resize(b.col_status.size());
    basis.row_status.resize(b.row_status.size());
    for (size_t j = 0; j < b.col_status.size(); ++j)
      basis.col_status[j] = HighsBasisStatus(uint8_t(b.col_status[j]));
    for (size_t i = 0; i < b.row_status.size(); ++i)
      basis.row_status[i] = HighsBasisStatus(uint8_t(b.row_status[i]));
  } else {
    // Presolve left an LP the engine does not load (no rows or no columns):
    // postsolve from the empty solution.
    out.engine_iterations = 0;
    sol.col_value.assign(size_t(reduced.num_col), 0.0);
    sol.col_dual.assign(size_t(reduced.num_col), 0.0);
    sol.row_value.assign(size_t(reduced.num_row), 0.0);
    sol.row_dual.assign(size_t(reduced.num_row), 0.0);
    basis.col_status.assign(size_t(reduced.num_col), HighsBasisStatus::kLower);
    basis.row_status.assign(size_t(reduced.num_row), HighsBasisStatus::kBasic);
    if (ps == HighsPresolveStatus::kReducedToEmpty) out.refused = "reduced-to-empty";
  }
  sol.value_valid = true;
  sol.dual_valid = true;
  basis.valid = true;
  basis.alien = false;
  basis.useful = true;
  basis.was_alien = false;
  h.setOptionValue("time_limit", std::max(1e-3, o.time_limit - since(t0)));
  // The clean-up simplex continues the info's count (invalid after
  // presolve, -1): its iterations are the difference.
  const int64_t count0 = h.getInfo().simplex_iteration_count;
  const HighsStatus st = h.postsolve(sol, basis);
  out.wall = since(t0);
  const HighsModelStatus ms = h.getModelStatus();
  out.status = st == HighsStatus::kError ? "Error" : modelStatusKey(ms);
  out.objective = h.getInfo().objective_function_value;
  out.cleanup_iterations = h.getInfo().simplex_iteration_count - count0;
  out.iterations = out.engine_iterations +
                   std::max<int64_t>(0, out.cleanup_iterations);
  out.definitive = ms == HighsModelStatus::kOptimal || ms == HighsModelStatus::kInfeasible ||
                   ms == HighsModelStatus::kUnbounded;
  return out;
}

void printOutcome(const std::string& dump, const LpRequestDumpFile& d, const Outcome& r) {
  std::printf(
      "LPREPLAY dump=%s class=%s occurrence=%lld arm=%s status=%s objective=%.17g "
      "iterations=%lld cleanup_iterations=%lld engine_iterations=%lld work=%.6g "
      "refactors=%lld decline=%s recovery=%s proof=%s refused=%s start=%s wall=%.6f load_s=%.6f "
      "presolve_s=%.6f "
      "reduced_rows=%lld reduced_cols=%lld rows=%d cols=%d nnz=%lld%s\n",
      baseName(dump).c_str(), d.class_name.c_str(), (long long)d.occurrence, r.arm.c_str(),
      r.status.c_str(), r.objective, (long long)r.iterations, (long long)r.cleanup_iterations,
      (long long)r.engine_iterations, r.work, (long long)r.refactors, r.decline.c_str(),
      r.recovery.c_str(), r.proof.c_str(), r.refused.c_str(), r.start.c_str(), r.wall, r.load_s, r.presolve_s, (long long)r.reduced_rows,
      (long long)r.reduced_cols, int(d.model.num_row),
      int(d.model.num_col), (long long)d.model.a_index.size(), r.kernels.c_str());
  std::fflush(stdout);
}

// Agreement between arms: equal definitive statuses, Optimal objectives
// within the relative tolerance.
bool agreement(const std::string& dump, const std::vector<Outcome>& rs, double tol) {
  const Outcome* ref = nullptr;
  bool ok = true;
  double worst = 0;
  int definitive = 0;
  for (const Outcome& r : rs) {
    if (!r.definitive) continue;
    ++definitive;
    if (!ref) {
      ref = &r;
      continue;
    }
    if (r.status != ref->status) {
      ok = false;
      continue;
    }
    if (r.status == "Optimal") {
      const double a = ref->objective, b = r.objective;
      const double rel = std::fabs(a - b) / std::max({1.0, std::fabs(a), std::fabs(b)});
      worst = std::max(worst, rel);
      if (!(rel <= tol)) ok = false;
    }
  }
  std::printf("LPREPLAY_AGREE dump=%s definitive=%d of=%d max_rel=%.3g ok=%d\n",
              baseName(dump).c_str(), definitive, int(rs.size()), worst, ok ? 1 : 0);
  return ok;
}

// The optimal vertices of the native and the Beers LP arm: the same basis
// (statuses), the largest column difference relative to max(1, |x|), and
// the multiplier mass of each: the sum of the values of the zero-cost
// columns, which on a KKT model are its dual block (the columns the
// engine's entry perturbation acts on), and how many of them are positive.
void vertexComparison(const std::string& dump, const LpRequestDumpFile& d,
                      const std::vector<Outcome>& rs) {
  const Outcome* a = nullptr;
  const Outcome* b = nullptr;
  for (const Outcome& r : rs) {
    if (r.arm == "native" && r.vertex) a = &r;
    if (r.arm == "beers-lp" && r.vertex) b = &r;
  }
  if (!a || !b || a->x.size() != size_t(d.model.num_col) ||
      b->x.size() != size_t(d.model.num_col))
    return;
  const bool same_basis =
      a->col_status == b->col_status && a->row_status == b->row_status;
  double max_dx = 0, mass_a = 0, mass_b = 0;
  int64_t positive_a = 0, positive_b = 0;
  const double tiny = 1e-9;
  for (size_t j = 0; j < a->x.size(); ++j) {
    max_dx = std::max(max_dx, std::fabs(a->x[j] - b->x[j]) /
                                  std::max({1.0, std::fabs(a->x[j]), std::fabs(b->x[j])}));
    if (d.model.col_cost[j] != 0) continue;
    mass_a += a->x[j];
    mass_b += b->x[j];
    positive_a += a->x[j] > tiny;
    positive_b += b->x[j] > tiny;
  }
  std::printf(
      "LPREPLAY_VERTEX dump=%s same_basis=%d max_dx=%.3g mass_native=%.10g "
      "mass_beers=%.10g positive_native=%lld positive_beers=%lld\n",
      baseName(dump).c_str(), same_basis ? 1 : 0, max_dx, mass_a, mass_b,
      (long long)positive_a, (long long)positive_b);
  std::fflush(stdout);
}

// The Beers LP arm against the in-solver outcome, where the in-solver
// engine started from the dumped basis on a fresh engine (the only
// situation a single-request replay reproduces).
bool captured(const std::string& dump, const LpRequestDumpFile& d, const Outcome& r,
              bool& compared) {
  compared = false;
  if (!d.has_outcome || !r.engine_ran) {
    std::printf("LPREPLAY_CAPTURED dump=%s comparable=0 reason=%s\n", baseName(dump).c_str(),
                d.has_outcome ? "engine-not-run" : "no-outcome");
    return true;
  }
  const uint32_t f = d.outcome.engine_flags;
  const bool node = (f & kLpDumpNodeAnswered) && (f & kLpDumpNodeCold) && (f & kLpDumpNodeLoaded);
  const bool lane = (f & kLpDumpLaneAnswered) && (f & kLpDumpLaneCold) && (f & kLpDumpLaneFresh);
  // --sequence: a warm in-solver engine solve replayed as the continuation
  // of the previous dump's solve.
  const bool continued = r.start == "continued" && (f & kLpDumpNodeAnswered) &&
                         !(f & kLpDumpNodeCold);
  if (!node && !lane && !continued) {
    std::printf("LPREPLAY_CAPTURED dump=%s comparable=0 reason=%s flags=%u\n",
                baseName(dump).c_str(),
                (f & (kLpDumpNodeAnswered | kLpDumpLaneAnswered)) ? "warm-engine-state"
                                                                    : "not-engine-answered",
                f);
    return true;
  }
  compared = true;
  LpStatus mapped = LpStatus::kError;
  switch (r.engine_status) {
    case beers::lp::Status::kOptimal: mapped = LpStatus::kOptimal; break;
    case beers::lp::Status::kCutoff: mapped = LpStatus::kObjectiveCutoff; break;
    case beers::lp::Status::kInfeasible: mapped = LpStatus::kInfeasible; break;
    case beers::lp::Status::kIterationLimit: mapped = LpStatus::kIterationLimit; break;
    case beers::lp::Status::kTimeLimit: mapped = LpStatus::kTimeLimit; break;
    case beers::lp::Status::kUnbounded: mapped = LpStatus::kUnbounded; break;
    default: break;
  }
  double objective = r.engine_objective;
  if ((node || continued) && !r.engine_bound) objective = -kLpInf;
  const bool status_ok = mapped == d.outcome.status;
  const bool iter_ok = r.iterations == d.outcome.simplex_iterations;
  const double a = objective, b = d.outcome.objective;
  const bool obj_ok =
      (a == b) || (std::isfinite(a) && std::isfinite(b) &&
                   std::fabs(a - b) <= 1e-9 * std::max({1.0, std::fabs(a), std::fabs(b)}));
  const bool ok = status_ok && iter_ok && obj_ok;
  std::printf(
      "LPREPLAY_CAPTURED dump=%s comparable=1 route=%s status=%s/%s iterations=%lld/%lld "
      "objective=%.17g/%.17g bitwise=%d ok=%d\n",
      baseName(dump).c_str(), continued ? "node-continued" : node ? "node" : "lane",
      lpStatusKey(mapped),
      lpStatusKey(d.outcome.status), (long long)r.iterations,
      (long long)d.outcome.simplex_iterations, a, b, sameBits(a, b) ? 1 : 0, ok ? 1 : 0);
  return ok;
}

}  // namespace

int main(int argc, char** argv) {
  Options o;
  if (!parseArgs(argc, argv, o)) {
    usage();
    return 1;
  }
  beers::lp::setTimers(beers::lp::envOn("BEERS_LP_TIMERS", false));
  bool failed = false;
  int compared_total = 0;
  Sequence sequence;
  for (const std::string& path : o.dumps) {
    LpRequestDumpFile d;
    std::string why;
    if (!lpRequestDumpRead(path, d, &why)) {
      std::fprintf(stderr, "beers-lp-replay: %s\n", why.c_str());
      return 1;
    }
    std::printf(
        "LPREPLAY_DUMP dump=%s version=%u class=%s occurrence=%lld serial=%lld backend=%s "
        "rows=%d cols=%d nnz=%lld basis=%d start=%s method=%d hints=%u cutoff=%.17g "
        "iteration_limit=%lld outcome=%s captured_status=%s captured_iterations=%lld "
        "captured_route=%d engine_flags=%u complete=%d presolve=%d captured_seconds=%.6f\n",
        baseName(path).c_str(), d.version, d.class_name.c_str(), (long long)d.occurrence,
        (long long)d.serial, lpBackendName(d.backend), int(d.model.num_row), int(d.model.num_col),
        (long long)d.model.a_index.size(), d.basis.valid ? 1 : 0,
        d.request.start == LpStart::kCold ? "cold" : "warm", int(d.request.method),
        d.request.hints, d.request.objective_cutoff, (long long)d.request.iteration_limit,
        d.has_outcome ? "yes" : "no", d.has_outcome ? lpStatusKey(d.outcome.status) : "-",
        (long long)(d.has_outcome ? d.outcome.simplex_iterations : -1),
        d.has_outcome ? int(d.outcome.route) : -1, d.has_outcome ? d.outcome.engine_flags : 0u,
        d.complete ? 1 : 0,
        // The LP presolve the request runs with: the request's toggle, else
        // the backend's default (0 off, 1 on, -1 unknown).
        d.request.presolve == LpToggle::kOn    ? 1
        : d.request.presolve == LpToggle::kOff ? 0
        : d.defaults.presolve == LpToggle::kOn ? 1
        : d.defaults.presolve == LpToggle::kOff ? 0
                                                : -1,
        d.has_outcome ? d.outcome.seconds : -1.0);
    std::fflush(stdout);
    if (o.roundtrip && !roundtrip(path, d)) failed = true;
    std::vector<Outcome> rs;
    for (const std::string& arm : o.arms) {
      Outcome r;
      if (arm == "native") r = runNative(d, o, false);
      else if (arm == "native-presolve") r = runNative(d, o, true);
      else if (arm == "beers-lp") r = runBeers(d, o, o.sequence ? &sequence : nullptr);
      else r = runPresolveBeers(d, o);
      printOutcome(path, d, r);
      if (o.expect_captured && arm == "beers-lp") {
        bool compared = false;
        if (!captured(path, d, r, compared)) failed = true;
        if (compared) ++compared_total;
      }
      rs.push_back(r);
    }
    if ((o.agree || rs.size() > 1) && !agreement(path, rs, o.tolerance) && o.agree)
      failed = true;
    vertexComparison(path, d, rs);
  }
  if (o.expect_captured) {
    std::printf("LPREPLAY_CAPTURED_TOTAL compared=%d\n", compared_total);
    if (compared_total == 0) failed = true;
  }
  return failed ? 2 : 0;
}
