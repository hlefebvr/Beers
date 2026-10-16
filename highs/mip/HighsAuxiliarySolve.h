/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsAuxiliarySolve.h
 * @brief Run a private, serial Highs instance from inside a solve.
 *
 * The task scheduler is per thread: the thread that ran the outer solve and
 * every worker of its executor belong to one scheduler of -j threads.
 * Highs::run() refuses an instance whose `threads` option is neither 0 nor
 * that size -- kError before any work, and silent under output_flag=false.
 * A hard-coded threads=1 on an auxiliary LP therefore works at -j 1 and
 * fails on every call at -j >= 2: the lambda-cleanup LP and the SD root
 * aggregation probe ran dead this way in every multi-threaded run.
 *
 * Every auxiliary solve goes through runAuxiliary() instead: `threads`
 * matches whatever scheduler the calling thread belongs to at the moment of
 * the call, and parallel=off keeps the solve itself serial -- what the
 * threads=1 was for.  On a thread with no scheduler (a fresh std::thread)
 * threads=1 creates a private one-thread executor, exactly as before.
 *
 * An LP on the solver-neutral interface (lp_iface/) gets the same policy
 * from LpSettings::threads = LpThreads::kSerial: the HiGHS backend applies
 * auxiliarySolveThreads() and parallel=off at each solve (the lambda-cleanup
 * LP since stage 3, highs/bilevel/docs/lp_solver_interface.md).
 */
#ifndef MIP_HIGHS_AUXILIARY_SOLVE_H_
#define MIP_HIGHS_AUXILIARY_SOLVE_H_

#include "Highs.h"
#include "parallel/HighsParallel.h"

// The `threads` value a serial auxiliary Highs must carry to run on the
// calling thread.
inline HighsInt auxiliarySolveThreads() {
  const int attached = highs::parallel::attached_num_threads();
  return attached > 0 ? (HighsInt)attached : 1;
}

// Highs::run() for an auxiliary instance: serial, and never refused for a
// thread count the calling thread's scheduler does not have.  Set just
// before the run, not at construction, because an instance may be built on
// one thread and solved on another.
inline HighsStatus runAuxiliary(Highs& h) {
  h.setOptionValue("threads", auxiliarySolveThreads());
  h.setOptionValue("parallel", kHighsOffString);
  return h.run();
}

#endif
