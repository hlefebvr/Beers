/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsLpRelaxation written for Beers: the root LP race of the
// dual simplex against the other lanes, its gate and its lanes.  The forked
// beers/forked/mip/HighsLpRelaxation.cpp keeps the upstream members.
#include "mip/HighsLpRelaxation.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <thread>

#include "beers/util/det_effort.hpp"
#include "beers/util/feature_controls.h"
#include "beers/util/env_flag.hpp"
#include "beers/lp_iface/LpRequestDump.h"
#include "lp_data/HighsSolve.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsDomain.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"
#include "mip/HighsPseudocost.h"
#include "mip/MipTimer.h"
#include "parallel/HighsParallel.h"
#include "simplex/SimplexConst.h"
#include "util/HighsCDouble.h"
#include "beers/util/CondVarWait.h"
#include "util/HighsHash.h"

// ---------------------------------------------------------------------------
// Root LP racing (docs/root_lp_racing.md)
//
// Measured 2026-09-23 on the ten heaviest-root curated instances: no single
// algorithm wins even half of them, with 2-10x margins.  The race picks the
// winner per instance without a rule.  Only the main MIP's FIRST basis-less
// root solve races (node LPs and re-solves are warm dual simplex); the
// bilevel gate keeps the plain-MIP path byte-identical; j = 1 never enters
// this code, so -j 1 behaviour is today's.
//
// Static grace period (user decision 2026-09-23): the extra lanes start only
// after dual simplex has run kRootRaceGraceSecs (1.0) without finishing.  On the curated set ~400 of 434 root LPs finish inside
// it and pay nothing; the heavy ones lose at most the grace.  Wall-clock
// based, hence nondeterministic; to be moved to ticks later.
namespace {
struct RootRaceShared {
  // Stops the dual simplex on the relaxation (a lane has won).
  std::atomic<bool> dual_stop{false};
  // Stops the lanes (the race is decided, or the MIP's deadline passed).
  std::atomic<bool> lane_stop{false};
  std::atomic<int> winner{-1};  // 0 = dual simplex on lpsolver, k = lane k
};
// When a HiGHS lane's IPM phase ended.  IPX passes the iteration number
// to the IPM interrupt callback only from IPM iterations; its crossover and
// inner linear solves call it with -1.  So the last callback with a count >= 0 marks the end of IPM.  Another
// LP has no such hook: its lane reports its whole wall as IPM.
struct RootRaceLaneClock {
  std::atomic<double> ipm_end{-1.0};
};
// A lane is an LP on its own solver object, configured like the relaxation
// (its LpSettings plus the relaxation tuning), that solves a copy of the LP
// by its own method.
struct RootRaceLane {
  std::string name;
  LpMethod method = LpMethod::kBarrier;
  HighsInt threads = 1;
  std::unique_ptr<BeersObjectLp> lp;
  // The engine instance that finished a barrier lane's crossover basis
  // (nullptr: the lane's own answer), and its simplex iterations.
  std::unique_ptr<BeersObjectLp> finish;
  LpCount finish_iterations = 0;
  std::shared_ptr<RootRaceLaneClock> clock =
      std::make_shared<RootRaceLaneClock>();
  std::unique_ptr<HighsProfiling> profiling;
  LpSolveResult result;
  bool ran = false;
  double ipm_wall = 0.0;
  double crossover_wall = 0.0;
  double wall = 0.0;
  // The lane's LP work (its LPs' work account, on the lane's thread).
  double work = 0.0;
  std::thread thread;
};
// Largest LP that is raced (memory gate: every lane holds a copy).
constexpr double kRootRaceMaxNnz = 50e6;
// The per-lane trace is -V output; the default log carries the method list
// (Configuration), the "Start ... root relaxation" line and the winner in
// the Relaxation row.
bool rootRaceLog() { return ::beers::util::beers_verbose(); }
std::string raceSecs(double t) {
  char b[32];
  std::snprintf(b, sizeof(b), "%.2fs", t);
  return b;
}
// Display name of a lane / method, as the log prints it mid-sentence.
std::string rootLpMethodLabel(const std::string& name) {
  if (name == "ipx") return "IPX";
  if (name == "barrier") return "barrier";
  if (name == "primal") return "primal simplex";
  return "dual simplex";
}
// Lane set beside the dual simplex, which is implicit and always runs on
// lpsolver: IPX (a primal-simplex lane was measured out, and more lanes
// are not better, docs/root_lp_racing.md).  A name the LP does not offer is
// skipped.
const std::vector<std::string>& rootRaceLaneNames() {
  static const std::vector<std::string> names{"ipx"};
  return names;
}
// Whether lane `name` can run.
bool rootRaceLaneAvailable(const std::string& name) { return name == "ipx"; }
}  // namespace

const char* HighsLpRelaxation::raceGateReason(const HighsMipSolver& mipsolver,
                                              double num_nz) {
  const HighsOptions& mo = *mipsolver.options_mip_;
  const auto& bl = mipsolver.model_->bilevel_;
  const HighsInt nthreads =
      mo.threads > 0 ? mo.threads : (HighsInt)highs::parallel::num_threads();
  if (!mo.bilevel_root_lp_race) return "bilevel_root_lp_race=off";
  if (useIpm(mo.mip_lp_solver)) return "IPM requested via mip_lp_solver";
  if (mipsolver.submip) return "sub-MIP";
  if (mipsolver.mipdata_->numRestarts > 0) return "root after a restart";
  if (bl.pairs.empty() && bl.row_pairs.empty()) return "no pairs (plain MIP)";
  if (nthreads < 2) return "threads < 2";
  if (num_nz > kRootRaceMaxNnz) return "LP above the race size limit";
  return nullptr;
}

bool HighsLpRelaxation::rootRaceEligible(bool valid_basis, bool use_simplex,
                                          bool log_reason) const {
  (void)use_simplex;  // an IPM request is read from mip_lp_solver itself
  const HighsInt nthreads = mipsolver.options_mip_->threads > 0
                                ? mipsolver.options_mip_->threads
                                : (HighsInt)highs::parallel::num_threads();
  const char* why = nullptr;
  if (side_thread_mode_) why = "side thread";
  else if (this->solved_first_lp) why = "not the first root solve";
  else why = raceGateReason(mipsolver, (double)lpsolver.getNumNz());
  // A first root solve with a basis is the root seeded from the
  // strong-duality block's first LP.  Without rows after it the root LP is
  // that LP (0 iterations): the first LP's own race already covered it.
  if (!why && valid_basis) {
    if (root_seed_later_rows_ == 0)
      why = "root is the first LP (no row after it)";
    else if (root_seed_later_rows_ < 0)
      why = "warm solve (basis not from the first LP)";
  }
  if (rootRaceLog() && log_reason && !mipsolver.submip &&
      !side_thread_mode_ && !this->solved_first_lp) {
    if (why)
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "[root-race] not racing: %s (solved_first_lp=%d "
                   "threads=%d)\n",
                   why, (int)this->solved_first_lp, (int)nthreads);
    else
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "[root-race] racing the root LP (%s, %d threads)\n",
                   valid_basis ? "warm from the first LP's basis" : "cold",
                   (int)nthreads);
  }
  return why == nullptr;
}

bool HighsLpRelaxation::rootRaceWillArm() const {
  return rootRaceEligible(lpsolver.basisValid(),
                          !useIpm(mipsolver.options_mip_->mip_lp_solver),
                          /*log_reason=*/false);
}

std::vector<std::string> HighsLpRelaxation::rootLpMethods(
    const HighsOptions& options, HighsInt threads) {
  std::vector<std::string> out{"Dual simplex"};
  if (threads <= 0) threads = (HighsInt)std::thread::hardware_concurrency();
  if (!options.bilevel_root_lp_race || threads < 2) return out;
  // Mirrors runRootRace's lane loop: one lane per spare thread, in order,
  // an unavailable lane dropped.
  HighsInt used = 0;
  for (const std::string& name : rootRaceLaneNames()) {
    if (used >= threads - 1) break;
    if (!rootRaceLaneAvailable(name)) continue;
    out.push_back(rootLpMethodLabel(name));
    ++used;
  }
  return out;
}

void HighsLpRelaxation::resetRootLpMethod() {
  const std::string& s = mipsolver.options_mip_->mip_lp_solver;
  root_lp_method_ = !lpsolver.basisValid() && useIpm(s)
                        ? "IPX"
                        : "dual simplex";
  root_lp_method_iters_ = -1;
  root_lp_ipm_time_ = root_lp_crossover_time_ = 0.0;
  root_lp_crossover_iters_ = -1;
}

uint32_t HighsLpRelaxation::rootRaceFinishHints(
    const HighsMipSolver& mipsolver) {
  const bool pair_model = mipsolver.mipdata_->integral_cols.empty() &&
                          mipsolver.mipdata_->numComplementarityPairs() > 0;
  return kLpHintBilevelRoot |
         (pair_model ? kLpHintBilevelPairTree : kLpHintMipTree);
}

HighsLpRelaxation::RaceOutcome HighsLpRelaxation::raceLp(
    const HighsOptions& mo, const HighsTimer& timer, uint32_t lane_finish_hints,
    const HighsLp& lp, const LpSettings& lane_settings, double objective_cutoff,
    const std::function<LpSolveResult(const std::atomic<bool>*)>& dual_solve,
    const std::string& what, const std::string& dual_label, double grace) {
  RaceOutcome out;
  // -V trace prefix: empty for the main root LP, "first LP: " for the
  // strong-duality block's first LP.
  const std::string tag = what.empty() ? std::string() : what + ": ";
  const HighsInt nthreads =
      mo.threads > 0 ? mo.threads : (HighsInt)highs::parallel::num_threads();
  const double race_t0 = timer.read();
  // Every lane is an LP on its own solver object.  Dual simplex runs ONCE, start to finish, on this
  // thread; the lanes join it after the grace period if it is still going.
  // Stopping it at the grace point and re-entering the solve looked free
  // but is not: on supportcase19_50_50 the re-entered dual ran ~93
  // iterations/s against ~5,400/s uninterrupted and never finished (time
  // limit against 73 s) -- with no lanes at all, so the restart alone.
  // The LP is copied here, before the dual starts: during a simplex solve
  // the LP may hold the model inside its solver (HiGHS moves it), so
  // it cannot be read from another thread later.  Each lane loads the copy
  // on its own thread once the grace has passed.
  auto shared = std::make_shared<RootRaceShared>();
  // With the node-LP engine a barrier lane runs no simplex clean-up of its
  // own: its crossover basis, when the LP cannot confirm it optimal,
  // is finished on the lane's thread by an engine instance under the
  // hints of the root LP's re-solves (those of the winner's re-solve
  // below), so a lane still wins only with an optimal basis.
  const bool lane_basis_only = ::beers::core::beers_lp_selected(mo);
  const uint32_t finish_hints =
      lane_basis_only ? lane_finish_hints : (uint32_t)kLpHintNone;
  const LpSettings finish_settings = lane_settings;
  // The lanes stop when another has won AND when the MIP's own deadline
  // has passed: on netdiversion_0_100 at j = 2 both HiGHS lanes reported
  // their own "time limit reached" only after 477 s of a 300 s limit -- each
  // sub-solver's internal accounting disagreed with the MIP clock -- so the
  // race, and with it the run, overran by 60 %.  The launcher thread watches
  // the MIP clock and raises the lanes' interrupt flag at the deadline.
  const double race_deadline = mo.time_limit;
  LpModel lp_copy;
  std::vector<RootRaceLane> lanes;
  {
    const std::vector<std::string> names = rootRaceLaneNames();
    const HighsInt spare = nthreads - 1;  // dual keeps its thread
    HighsInt used = 0;
    for (const std::string& name : names) {
      if (used >= spare) break;
      if (!rootRaceLaneAvailable(name)) {
        if (rootRaceLog())
          highsLogUser(mo.log_options, HighsLogType::kInfo,
                       "[root-race] lane %s unavailable, skipped\n",
                       name.c_str());
        continue;
      }
      RootRaceLane lane;
      lane.name = name;
      lane.method = LpMethod::kBarrier;
      lane.lp.reset(new BeersObjectLp());
      lane.lp->selectSimplexSolver(mo);
      // The lane solves in the relaxation's environment: its LpSettings
      // (tolerances, seed, LP presolve: the relaxation's first root solve
      // runs with presolve as configured, and on ex10_0_100 IPX costs
      // 28.5 s with presolve and 137 s without), and on HiGHS the same
      // relaxation tuning.  Only what makes it a lane is overridden.
      LpSettings settings = lane_settings;
      settings.output = LpToggle::kOff;
      settings.threads = LpThreads::kFixed;
      settings.num_threads = (int)lane.threads;
      {
        lane.lp->setRunEntry(true);
        lane.lp->setBarrierSolver(kIpxString);
        applyRelaxationTuning(lane.lp->highs(), mo);
        std::shared_ptr<RootRaceLaneClock> clock = lane.clock;
        const HighsTimer* lane_timer = &timer;
        lane.lp->setCallbackChain(
            [clock, lane_timer](int type, const std::string&,
                           const HighsCallbackOutput* out,
                           HighsCallbackInput*, void*) {
              if (type == kCallbackIpmInterrupt && out &&
                  out->ipm_iteration_count >= 0)
                clock->ipm_end.store(lane_timer->read(),
                                     std::memory_order_relaxed);
            },
            nullptr);
      }
      if (lane.lp->configure(settings) == LpReturn::kError) {
        if (rootRaceLog())
          highsLogUser(mo.log_options, HighsLogType::kInfo,
                       "[root-race] lane %s refused its settings, skipped\n",
                       name.c_str());
        continue;
      }
      lanes.push_back(std::move(lane));
      used += 1;
    }
    if (!lanes.empty() &&
        BeersObjectLp::fromHighsLp(lp, lp_copy) != LpReturn::kOk)
      lanes.clear();
  }
  // The dual simplex solve is the caller's (dual_solve), on the caller's LP
  // object and with the caller's hints: without a basis the cold hint (the
  // node-LP engine's cold route where bilevel_node_lp_cold_solves is on),
  // from a seeded basis none.  The lanes always start cold.
  if (lanes.empty()) {  // nothing to race
    out.dual_result = dual_solve(nullptr);
    return out;
  }
  // The launcher starts the lanes once the grace period has passed with the
  // dual still running (a dual that finishes first cancels it, and the root
  // pays only the copy above), then watches the MIP deadline until every
  // lane has returned.
  struct {
    std::mutex m;
    std::condition_variable cv;
    bool dual_done = false;
    bool lanes_started = false;
  } launch;
  std::atomic<int> lanes_running{0};
  // Every lane result and the launcher's own work are guarded: an
  // exception on a lane or launcher thread (bad_alloc while loading a large
  // LP copy, a thread that cannot start) must end that lane with an error
  // result, never in std::terminate.
  auto failLane = [](RootRaceLane& lane) {
    lane.result = LpSolveResult();
    lane.result.status = LpStatus::kError;
    lane.result.call_status = LpReturn::kError;
  };
  std::thread launcher([&]() {
    try {
      {
        std::unique_lock<std::mutex> lk(launch.m);
        if (beers::util::condVarWaitFor(launch.cv, lk,
                                  std::chrono::duration<double>(grace),
                                  [&] { return launch.dual_done; }))
          return;
        launch.lanes_started = true;
      }
      const double remaining_wall =
          std::max(0.0, mo.time_limit - timer.read());
      lanes_running.store((int)lanes.size());
      for (size_t k = 0; k < lanes.size(); ++k) {
        RootRaceLane& lane = lanes[k];
        const int id = (int)k + 1;
        try {
          lane.thread = std::thread([&lane, &lp_copy, &failLane, shared, id,
                                     remaining_wall, objective_cutoff, &lanes_running,
                                     lane_basis_only, finish_hints,
                                     &finish_settings, &mo, &timer]() {
            struct Done {
              std::atomic<int>& n;
              ~Done() { n.fetch_sub(1); }
            } done{lanes_running};
            try {
              // A HiGHS solve needs the calling thread in a task scheduler of
              // the lane's size, and a profiling target of its own.
              highs::parallel::initialize_scheduler(lane.threads);
              lane.lp->setWorkAccount(&lane.work);
              lane.profiling.reset(new HighsProfiling());
              lane.lp->highs().initializeSingleThreadedProfiling(
                  lane.profiling.get());
              // LP presolve does not poll the
              // interrupt, so a lane that has entered it keeps the joining
              // thread waiting until it finishes.  Do not enter it at all
              // once the race is decided (a dual that finishes just after the
              // grace).
              auto decided = [&] {
                return shared->lane_stop.load(std::memory_order_acquire);
              };
              if (decided()) return;
              if (lane.lp->loadModel(lp_copy) != LpReturn::kOk) return;
              if (decided()) return;
              LpSolveRequest lane_request;
              lane_request.start = LpStart::kCold;
              lane_request.method = lane.method;
              if (lane.method == LpMethod::kBarrier) {
                lane_request.crossover = LpToggle::kOn;
                if (lane_basis_only)
                  lane_request.crossover_cleanup = LpToggle::kOff;
              }
              lane_request.objective_cutoff = objective_cutoff;
              if (remaining_wall > 0) lane_request.time_limit = remaining_wall;
              lane_request.interrupt = &shared->lane_stop;
              const double t0 = timer.read();
              lane.ran = true;
              lane.lp->solve(lane_request, lane.result);
              lane.wall = timer.read() - t0;
              const double ipm_end = lane.clock->ipm_end.load();
              lane.ipm_wall = lane.method != LpMethod::kBarrier ? 0.0
                              : ipm_end >= 0.0                  ? ipm_end - t0
                                                                : lane.wall;
              lane.crossover_wall =
                  lane.method != LpMethod::kBarrier
                      ? 0.0
                      : std::max(0.0, lane.wall - lane.ipm_wall);
              if (lane_basis_only && !decided() &&
                  lane.result.call_status != LpReturn::kError &&
                  lane.result.status == LpStatus::kUnknown &&
                  lane.result.basis_valid && lane.lp->highs().basisValid()) {
                // The engine finishes the crossover basis.
                LpBasis crossover_basis;
                lane.lp->getBasis(crossover_basis);
                lane.finish.reset(new BeersObjectLp());
                lane.finish->setWorkAccount(&lane.work);
                lane.finish->setUpRouted(mo);
                lane.finish->setRunEntry(true);
                applyRelaxationTuning(lane.finish->highs(), mo);
                lane.finish->highs().initializeSingleThreadedProfiling(
                    lane.profiling.get());
                LpSettings settings = finish_settings;
                settings.output = LpToggle::kOff;
                settings.threads = LpThreads::kFixed;
                settings.num_threads = (int)lane.threads;
                LpSolveRequest finish_request;
                finish_request.method = LpMethod::kDualSimplex;
                finish_request.presolve = LpToggle::kOff;
                finish_request.objective_cutoff = objective_cutoff;
                if (remaining_wall > 0)
                  finish_request.time_limit =
                      std::max(0.0, remaining_wall - lane.wall);
                finish_request.interrupt = &shared->lane_stop;
                finish_request.hints = finish_hints;
                LpSolveResult finished;
                if (lane.finish->configure(settings) != LpReturn::kError &&
                    lane.finish->loadModel(lp_copy) == LpReturn::kOk &&
                    lane.finish->setBasis(crossover_basis) !=
                        LpReturn::kError &&
                    lane.finish->solve(finish_request, finished) !=
                        LpReturn::kError) {
                  lane.finish_iterations =
                      std::max<LpCount>(0, finished.simplex_iterations);
                  lane.result.status = finished.status;
                  lane.result.objective = finished.objective;
                  lane.result.basis_valid = finished.basis_valid;
                  lane.result.simplex_iterations = finished.simplex_iterations;
                } else {
                  lane.finish.reset();
                }
                lane.wall = timer.read() - t0;
              }
              BeersObjectLp* answer =
                  lane.finish ? lane.finish.get() : lane.lp.get();
              if (lane.result.call_status != LpReturn::kError &&
                  lane.result.status == LpStatus::kOptimal &&
                  lane.result.basis_valid && answer->highs().basisValid()) {
                int expected = -1;
                if (shared->winner.compare_exchange_strong(expected, id)) {
                  shared->lane_stop.store(true, std::memory_order_release);
                  shared->dual_stop.store(true, std::memory_order_release);
                }
              }
            } catch (...) {
              failLane(lane);
            }
          });
        } catch (...) {
          // The thread did not start: this lane and the ones after it do not
          // run.
          for (size_t r = k; r < lanes.size(); ++r) failLane(lanes[r]);
          lanes_running.fetch_sub((int)(lanes.size() - k));
          break;
        }
      }
      // The MIP deadline bounds the lanes whatever their own clocks say.
      while (lanes_running.load() > 0) {
        if (race_deadline < kHighsInf &&
            timer.read() >= race_deadline)
          shared->lane_stop.store(true, std::memory_order_release);
        std::unique_lock<std::mutex> lk(launch.m);
        beers::util::condVarWaitFor(launch.cv, lk, std::chrono::milliseconds(20));
      }
    } catch (...) {
      // The launcher failed (its lanes, if any, are joined by the caller):
      // stop the lanes, whose deadline it no longer watches.
      shared->lane_stop.store(true, std::memory_order_release);
    }
  });
  // The dual stops early only when a lane has won; the MIP's deadline is its
  // own time limit, so a root that runs out reports kTimeLimit as usual.
  // Joins the launcher and every lane on every exit from here, an exception
  // in the dual solve included (the lanes are stopped first); idempotent.
  struct RaceJoiner {
    std::function<void()> join;
    ~RaceJoiner() {
      if (join) join();
    }
  } joiner;
  joiner.join = [&]() {
    if (!launcher.joinable()) return;
    {
      std::lock_guard<std::mutex> lk(launch.m);
      launch.dual_done = true;
    }
    launch.cv.notify_all();
    launcher.join();
    for (RootRaceLane& lane : lanes)
      if (lane.thread.joinable()) lane.thread.join();
    shared->lane_stop.store(true, std::memory_order_release);
  };
  // On an exception from the dual solve the lanes are stopped before the
  // joiner waits for them (destroyed first: declared last).
  struct StopOnUnwind {
    explicit StopOnUnwind(RootRaceShared& s) : shared(s) {}
    RootRaceShared& shared;
    bool armed = true;
    ~StopOnUnwind() {
      if (armed) shared.lane_stop.store(true, std::memory_order_release);
    }
  } stop_on_unwind(*shared);
  const LpSolveResult dual_result = dual_solve(&shared->dual_stop);
  stop_on_unwind.armed = false;
  const double dual_wall = timer.read() - race_t0;
  const LpStatus dual_status = dual_result.status;
  const LpCount dual_iters = std::max<LpCount>(0, dual_result.simplex_iterations);
  // The dual wins only with a verdict.  One that FAILED -- a solver error,
  // kUnknown, an iteration limit, an interrupt by a lane's win -- must not
  // stop lanes that may still deliver an optimal basis: they run on to their
  // own finish, a lane win (which stops the rest) or the MIP deadline.  A
  // time limit is the deadline itself, so it stops them as well.
  const bool dual_conclusive =
      dual_result.call_status != LpReturn::kError &&
      (dual_status == LpStatus::kOptimal ||
       dual_status == LpStatus::kInfeasible ||
       dual_status == LpStatus::kUnbounded ||
       dual_status == LpStatus::kUnboundedOrInfeasible ||
       dual_status == LpStatus::kObjectiveCutoff ||
       dual_status == LpStatus::kTimeLimit);
  if (dual_conclusive) {
    int expected = -1;
    shared->winner.compare_exchange_strong(expected, 0);
    shared->lane_stop.store(true, std::memory_order_release);
  }
  joiner.join();
  for (const RootRaceLane& lane : lanes) out.lane_work += lane.work;
  out.raced = true;
  out.dual_result = dual_result;
  out.dual_wall = dual_wall;
  out.lanes_started = launch.lanes_started;
  if (!launch.lanes_started) {
    if (rootRaceLog())
      highsLogUser(mo.log_options, HighsLogType::kInfo,
                   "[root-race] %s%s finished inside the %.2fs grace "
                   "(%s, %d iterations, %.2fs); no race\n",
                   tag.c_str(), dual_label.c_str(), grace,
                   lpStatusToString(dual_status), (int)dual_iters, dual_wall);
    return out;
  }
  const int winner = shared->winner.load();
  if (rootRaceLog()) {
    highsLogUser(mo.log_options, HighsLogType::kInfo,
                 "[root-race] %slane %s: %s, %d iterations, %.2fs (lanes "
                 "from %.2fs)%s\n",
                 tag.c_str(),
                 dual_label == "primal simplex" ? "primal" : "dual",
                 lpStatusToString(dual_status), (int)dual_iters, dual_wall,
                 grace, winner == 0 ? "  <- winner" : "");
    for (size_t k = 0; k < lanes.size(); ++k) {
      const RootRaceLane& lane = lanes[k];
      const std::string work =
          lane.method == LpMethod::kBarrier
              ? std::to_string((long long)std::max<LpCount>(
                    0, lane.result.ipm_iterations)) +
                    " IPM (" + raceSecs(lane.ipm_wall) + ") + " +
                    std::to_string((long long)std::max<LpCount>(
                        0, lane.result.crossover_iterations)) +
                    " crossover iterations (" + raceSecs(lane.crossover_wall) +
                    ")" +
                    (lane.finish ? " + " +
                                       std::to_string(
                                           (long long)lane.finish_iterations) +
                                       " engine iterations"
                                 : std::string())
              : std::to_string((long long)std::max<LpCount>(
                    0, lane.result.simplex_iterations)) +
                    " iterations";
      highsLogUser(mo.log_options, HighsLogType::kInfo,
                   "[root-race] %slane %s (%d thread%s): %s, %s, %.2fs%s\n",
                   tag.c_str(), lane.name.c_str(), (int)lane.threads,
                   lane.threads == 1 ? "" : "s",
                   lane.ran || lane.result.status == LpStatus::kError
                       ? lpStatusToString(lane.result.status)
                       : "not started",
                   work.c_str(), lane.wall,
                   winner == (int)k + 1 ? "  <- winner" : "");
    }
  }
  out.winner = winner;
  if (winner > 0) {
    const RootRaceLane& lane = lanes[winner - 1];
    out.lane_name = lane.name;
    out.lane_method = lane.method;
    out.lane_result = lane.result;
    out.lane_finish_iterations = lane.finish_iterations;
    out.lane_ipm_wall = lane.ipm_wall;
    out.lane_crossover_wall = lane.crossover_wall;
    (lane.finish ? lane.finish : lane.lp)->getBasis(out.lane_basis);
    // Statuses only: a payload of the lane's own engine instance means
    // nothing to the LP the basis is installed on.
    out.lane_basis.payload_source = BeersLpSource::kNone;
    out.lane_basis.payload_values.clear();
    out.lane_basis.payload_tags[0] = out.lane_basis.payload_tags[1] = -1;
  }
  return out;
}

const LpSolveResult& HighsLpRelaxation::runRootRace(
    const LpSolveRequest& request, bool warm_start) {
  const HighsOptions& mo = *mipsolver.options_mip_;
  const double race_t0 = mipsolver.timer_.read();
  // The dual simplex solve is the root's first solve.  Without a basis it
  // carries the cold hint (the node-LP engine's cold route where
  // bilevel_node_lp_cold_solves is on); from a seeded basis it is a warm
  // solve, as without a race.  The lanes always start cold.
  const uint32_t dual_hints = warm_start ? kLpHintNone : kLpHintColdStart;
  const RaceOutcome race = raceLp(
      mo, mipsolver.timer_, rootRaceFinishHints(mipsolver), lpsolver.getLp(),
      lp_settings_, request.objective_cutoff,
      [&](const std::atomic<bool>* stop) {
        return solveLpWith(request.method, dual_hints, /*trace=*/true, stop);
      },
      std::string(), root_lp_method_);
  // The lanes' work is the solve's own where this relaxation's is.
  if (work_tally_)
    mipsolver.mipdata_->counters_.solve_work.root_race += race.lane_work;
  if (race.winner > 0) {
    // A lane won: install its basis and re-solve warm so lpsolver's internal
    // state is consistent (the iteration-limit IPM fallback below does the
    // same).
    // The Relaxation row reports the winner's own work: the warm re-solve
    // below is 0 iterations and dual's interrupted run is not the answer.
    root_lp_method_ = rootLpMethodLabel(race.lane_name);
    if (race.lane_method == LpMethod::kBarrier) {
      root_lp_method_iters_ = (HighsInt)race.lane_result.ipm_iterations;
      root_lp_ipm_time_ = race.lane_ipm_wall;
      root_lp_crossover_time_ = race.lane_crossover_wall;
      root_lp_crossover_iters_ =
          (HighsInt)race.lane_result.crossover_iterations;
    } else {
      root_lp_method_iters_ = (HighsInt)race.lane_result.simplex_iterations;
    }
    // The dual's discarded iterations and the winner's own pivots are the
    // simplex work behind this root; the warm re-solve below is ~0.
    const LpCount dual_iters =
        std::max<LpCount>(0, race.dual_result.simplex_iterations);
    const LpCount lane_pivots =
        race.lane_method == LpMethod::kBarrier
            ? race.lane_result.crossover_iterations +
                  race.lane_finish_iterations
            : race.lane_result.simplex_iterations;
    creditRootWork((HighsInt)dual_iters +
                   (HighsInt)std::max<LpCount>(0, lane_pivots));
    setBasis(race.lane_basis);
    const LpSolveResult warm_result =
        solveLpWith(request.method, kLpHintNone, /*trace=*/true);
    if (rootRaceLog())
      highsLogUser(mo.log_options, HighsLogType::kInfo,
                   "[root-race] winner %s installed: warm re-solve %s, %d "
                   "iterations; race total %.2fs\n",
                   race.lane_name.c_str(), lpStatusToString(warm_result.status),
                   (int)std::max<LpCount>(0, warm_result.simplex_iterations),
                   mipsolver.timer_.read() - race_t0);
  }
  // winner == 0: dual's verdict stands.  winner == -1: the dual failed and no
  // lane produced an optimal basis either; run() maps the dual's status and
  // takes its usual error path.
  return lp_object_.lastResult();
}

bool HighsLpRelaxation::blockLpRaceEligible(const HighsMipSolver& mipsolver,
                                            const HighsLp& lp,
                                            const char* what) {
  const HighsOptions& mo = *mipsolver.options_mip_;
  const HighsInt nthreads =
      mo.threads > 0 ? mo.threads : (HighsInt)highs::parallel::num_threads();
  const char* why = raceGateReason(mipsolver, (double)lp.a_matrix_.numNz());
  if (rootRaceLog() && !mipsolver.submip) {
    if (why)
      highsLogUser(mo.log_options, HighsLogType::kInfo,
                   "[root-race] %s: not racing: %s\n", what, why);
    else
      highsLogUser(mo.log_options, HighsLogType::kInfo,
                   "[root-race] %s: racing (%d threads)\n", what,
                   (int)nthreads);
  }
  return why == nullptr;
}
