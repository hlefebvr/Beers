// Auxiliary LP solves inside a multi-threaded outer solve.
//
// Highs::run() refuses an instance whose `threads` option is neither 0 nor
// the size of the scheduler the calling thread belongs to.  A threads=1
// auxiliary LP therefore ran at -j 1 and failed silently on every call at
// -j >= 2 (the lambda-cleanup LP and the SD root aggregation probe).
// Every auxiliary LP now runs on the solver-neutral LP interface with
// LpSettings::threads = LpThreads::kSerial, which the HiGHS backend applies
// at each solve as threads = auxiliarySolveThreads(), parallel = off.  It
// must succeed on every kind of thread an auxiliary solve can run on: the
// thread of the outer solve, a worker of its scheduler, and a fresh
// std::thread that belongs to no scheduler.
#include <atomic>
#include <chrono>
#include <cmath>
#include <memory>
#include <string>
#include <thread>

#include "HCheckConfig.h"
#include "Highs.h"
#include "catch.hpp"
#include "lp_iface/HighsLpBackend.h"
#include "lp_iface/LpSolverInterface.h"
#include "mip/HighsAuxiliarySolve.h"
#include "parallel/HighsParallel.h"

const bool dev_run = false;

namespace {

// min x + y  s.t.  x + y >= 1,  0 <= x, y <= 10:  optimum 1.
HighsLp tinyLp() {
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
  return lp;
}

// What one serial auxiliary solve observed.  Recorded rather than asserted:
// it may run off the test's thread, where Catch's macros are not safe.
struct AuxOutcome {
  int attached = -1;      // scheduler size of the solving thread (0: none)
  bool set_up = false;    // created, configured and loaded
  LpReturn call = LpReturn::kError;
  bool optimal = false;
  HighsInt threads = -1;  // the backend's `threads` option after the solve
  std::string parallel;   // and its `parallel` option
};

// A silent auxiliary LP with the serial thread policy, built, loaded and
// solved on the calling thread.
AuxOutcome solveSerialAux() {
  AuxOutcome out;
  out.attached = highs::parallel::attached_num_threads();
  std::unique_ptr<LpSolverInterface> aux = createLpSolver(defaultLpBackend());
  const HighsLpBackend* backend = HighsLpBackend::from(aux.get());
  if (!backend) return out;
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.threads = LpThreads::kSerial;
  out.set_up =
      aux->configure(settings) == LpReturn::kOk &&
      HighsLpBackend::loadHighsLpInto(*aux, tinyLp()) == LpReturn::kOk;
  if (!out.set_up) return out;
  LpSolveResult result;
  out.call = aux->solve(LpSolveRequest(), result);
  out.optimal = result.status == LpStatus::kOptimal &&
                std::abs(result.objective - 1.0) < 1e-9;
  out.threads = backend->highs().getOptions().threads;
  out.parallel = backend->highs().getOptions().parallel;
  return out;
}

void requireSerialSolve(const AuxOutcome& out, int attached) {
  REQUIRE(out.attached == attached);
  REQUIRE(out.set_up);
  REQUIRE(out.call == LpReturn::kOk);
  REQUIRE(out.optimal);
  // auxiliarySolveThreads(): the scheduler's size, or 1 without one
  REQUIRE(out.threads == (attached > 0 ? attached : 1));
  REQUIRE(out.parallel == kHighsOffString);
}

}  // namespace

TEST_CASE("AuxiliarySolveThreads", "[parallel]") {
  const int kThreads = 2;
  Highs outer;
  outer.resetGlobalScheduler(true);
  outer.setOptionValue("output_flag", dev_run);
  outer.setOptionValue("threads", kThreads);
  REQUIRE(outer.passModel(tinyLp()) == HighsStatus::kOk);
  REQUIRE(outer.run() == HighsStatus::kOk);
  REQUIRE(highs::parallel::attached_num_threads() == kThreads);
  REQUIRE(auxiliarySolveThreads() == kThreads);

  // The trap itself: a raw threads=1 instance is refused on this thread.
  {
    Highs aux;
    aux.setOptionValue("output_flag", false);
    aux.setOptionValue("threads", 1);
    REQUIRE(aux.passModel(tinyLp()) == HighsStatus::kOk);
    REQUIRE(aux.run() == HighsStatus::kError);
  }

  // The thread of the outer solve.
  requireSerialSolve(solveSerialAux(), kThreads);

  // A worker of the outer scheduler: the task is spawned and this thread
  // waits for a worker to steal it (it runs inline at sync() otherwise,
  // which is the case above again).
  {
    std::atomic<bool> ran{false};
    AuxOutcome out;
    highs::parallel::spawn([&]() {
      out = solveSerialAux();
      ran.store(true, std::memory_order_release);
    });
    const auto deadline =
        std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (!ran.load(std::memory_order_acquire) &&
           std::chrono::steady_clock::now() < deadline)
      std::this_thread::yield();
    highs::parallel::sync();
    requireSerialSolve(out, kThreads);
  }

  // A fresh thread, which belongs to no scheduler: threads=1 gives it a
  // private one-thread executor, as before the fix.
  {
    AuxOutcome out;
    std::thread t([&]() { out = solveSerialAux(); });
    t.join();
    requireSerialSolve(out, 0);
  }

  outer.resetGlobalScheduler(true);
}
