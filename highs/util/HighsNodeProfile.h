/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file util/HighsNodeProfile.h
 * @brief Process-wide accumulators for the HBS_NODE_PROFILE diagnostic
 *
 * Consolidates the node-LP profiling counters that were previously plain
 * file-scope globals spread across HEkk.cpp, HEkkDual.cpp, HApp.h and
 * Highs.cpp, consumed by HighsMipSolver::cleanupSolve.  All fields are only
 * ever written when the HBS_NODE_PROFILE environment variable is set (the
 * writers gate on it), and are read once at the end of the MIP solve.
 */
#ifndef UTIL_HIGHSNODEPROFILE_H_
#define UTIL_HIGHSNODEPROFILE_H_

#include <cstdint>

struct HighsNodeProfile {
  // Time spent inside HEkk::solve() itself (all exits), to split the
  // per-node-LP cost into HEkk-solve vs the surrounding optimizeLp wrapper +
  // moveLp round-trip + solution copy-out.
  double hekk_solve_time = 0.0;
  int64_t hekk_solve_calls = 0;
  double hekk_reinit_time = 0.0;   // entry -> just before strategy dispatch
  double hekk_pivot_time = 0.0;    // the HEkkDual/Primal::solve() call
  double hekk_rebuild_time = 0.0;  // HEkkDual::rebuild() (per-phase setup)
  // Per-iteration dual-simplex phase breakdown, accumulated across all
  // HEkkDual::iterate() calls to locate the per-pivot hotspot.
  double hekk_it_chuzr = 0.0;   // chooseRow (CHUZR)
  double hekk_it_chuzc = 0.0;   // chooseColumn (BTRAN + PRICE + ratio test)
  double hekk_it_ftran = 0.0;   // updateFtranBFRT + updateFtran + FtranDSE
  double hekk_it_dual = 0.0;    // updateDual
  double hekk_it_primal = 0.0;  // updatePrimal (+ edge-weight update)
  double hekk_it_pivots = 0.0;  // updatePivots (basis + factor update)
  int64_t hekk_it_count = 0;    // number of iterate() calls
  // solveLpSimplex wrapper split: where the per-call optimizeLp-minus-HEkk
  // overhead goes -- moveLp in, solution/basis copyout, moveLp back.
  double hekk_wrap_movelp = 0.0;    // ekk_instance.moveLp(solver_object)
  double hekk_wrap_copyout = 0.0;   // getSolution() + getHighsBasis()
  double hekk_wrap_moveback = 0.0;  // incumbent_lp = std::move(ekk_lp)
  int64_t hekk_wrap_calls = 0;      // solveLpSimplex unscaled-path calls
  // Node-LP fast-lane dispatch counters (Highs::optimizeLpNodeWarmFast /
  // optimizeLpNodeLean / optimizeLpNodeLeanScaled).
  int64_t warmfast_taken = 0;
  int64_t warmfast_fallback = 0;
  double warmfast_callsolve_time = 0.0;
  double warmfast_return_time = 0.0;
  int64_t lean_taken = 0;
  int64_t lean_fallback = 0;
  int64_t scaled_lean_taken = 0;
};

// Meyers-singleton accessor: one shared instance across all translation
// units, without requiring C++17 inline variables.
inline HighsNodeProfile& nodeProfile() {
  static HighsNodeProfile profile;
  return profile;
}

#endif /* UTIL_HIGHSNODEPROFILE_H_ */
