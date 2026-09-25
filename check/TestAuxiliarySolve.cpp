// Auxiliary Highs solves inside a multi-threaded outer solve.
//
// Highs::run() refuses an instance whose `threads` option is neither 0 nor
// the size of the scheduler the calling thread belongs to.  A threads=1
// auxiliary LP therefore ran at -j 1 and failed silently on every call at
// -j >= 2 (the lambda-cleanup LP and the SD root aggregation probe).
// runAuxiliary() must succeed on every kind of thread an auxiliary solve
// can run on: the thread of the outer solve, a worker of its scheduler, and
// a fresh std::thread that belongs to no scheduler.
#include <atomic>
#include <chrono>
#include <thread>

#include "HCheckConfig.h"
#include "Highs.h"
#include "catch.hpp"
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

// A silent auxiliary instance with the hard-coded threads=1 the fixed call
// sites used to set.
void makeAux(Highs& h) {
  h.setOptionValue("output_flag", false);
  h.setOptionValue("threads", 1);
  REQUIRE(h.passModel(tinyLp()) == HighsStatus::kOk);
}

bool solvedToOptimum(Highs& h) {
  return h.getModelStatus() == HighsModelStatus::kOptimal &&
         std::abs(h.getInfo().objective_function_value - 1.0) < 1e-9;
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

  // The trap itself: a threads=1 instance is refused on this thread.
  {
    Highs aux;
    makeAux(aux);
    REQUIRE(aux.run() == HighsStatus::kError);
  }

  // The thread of the outer solve.
  {
    Highs aux;
    makeAux(aux);
    REQUIRE(runAuxiliary(aux) == HighsStatus::kOk);
    REQUIRE(solvedToOptimum(aux));
  }

  // A worker of the outer scheduler: the task is spawned and this thread
  // waits for a worker to steal it (it runs inline at sync() otherwise,
  // which is the case above again).
  {
    std::atomic<bool> ran{false};
    HighsStatus status = HighsStatus::kError;
    bool optimal = false;
    int attached = -1;
    highs::parallel::spawn([&]() {
      attached = highs::parallel::attached_num_threads();
      Highs aux;
      makeAux(aux);
      status = runAuxiliary(aux);
      optimal = solvedToOptimum(aux);
      ran.store(true, std::memory_order_release);
    });
    const auto deadline =
        std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (!ran.load(std::memory_order_acquire) &&
           std::chrono::steady_clock::now() < deadline)
      std::this_thread::yield();
    highs::parallel::sync();
    REQUIRE(attached == kThreads);
    REQUIRE(status == HighsStatus::kOk);
    REQUIRE(optimal);
  }

  // A fresh thread, which belongs to no scheduler: threads=1 gives it a
  // private one-thread executor, as before the fix.
  {
    HighsStatus status = HighsStatus::kError;
    bool optimal = false;
    int attached = -1;
    std::thread t([&]() {
      attached = highs::parallel::attached_num_threads();
      Highs aux;
      makeAux(aux);
      status = runAuxiliary(aux);
      optimal = solvedToOptimum(aux);
    });
    t.join();
    REQUIRE(attached == 0);
    REQUIRE(status == HighsStatus::kOk);
    REQUIRE(optimal);
  }

  outer.resetGlobalScheduler(true);
}
