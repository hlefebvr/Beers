/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HighsCallback.h
 * @brief
 */
#ifndef LP_DATA_HIGHSCALLBACK_H_
#define LP_DATA_HIGHSCALLBACK_H_

#include <functional>

// forward declaration to avoid circular dependency
enum class HighsStatus;
class Highs;

#include "lp_data/HStruct.h"
#include "lp_data/HighsCallbackStruct.h"

enum ExternalMipSolutionQueryOrigin {
  kExternalMipSolutionQueryOriginAfterSetup = 0,
  kExternalMipSolutionQueryOriginBeforeDive,
  kExternalMipSolutionQueryOriginEvaluateRootNode0,
  kExternalMipSolutionQueryOriginEvaluateRootNode1,
  kExternalMipSolutionQueryOriginEvaluateRootNode2,
  kExternalMipSolutionQueryOriginEvaluateRootNode3,
  kExternalMipSolutionQueryOriginEvaluateRootNode4,
  // fork addition: fired from inside the dive loop every K-th evaluated
  // open node (K = mip_node_query_frequency), publishing the node LP point
  kExternalMipSolutionQueryOriginDive,
  // fork additions: the solver-driven heuristic call points (see
  // beers/mip/MipHeuristicHook.h).  RootFirstLp publishes the PLAIN root
  // LP optimum before any separation; RootSepaRound publishes the current
  // LP point after a root separation round's re-solve, fired only while
  // no incumbent exists.  Appended after Dive so existing consumers keep
  // their enum values.
  kExternalMipSolutionQueryOriginRootFirstLp,
  kExternalMipSolutionQueryOriginRootSepaRound
};

// fork addition: solver-driven external heuristics
// (beers/mip/MipHeuristicHook.h)
class MipHeuristicHook;

/**
 * Struct to handle callback output data
 */
struct HighsCallbackOutput {
  Highs* highs = nullptr;
  HighsLogType log_type;
  double running_time;
  // Deterministic stand-in for running_time: cumulative simplex work
  // (see HEkk::cumulative_synthetic_tick_).  Unlike running_time this is
  // reproducible across runs, so callbacks that gate on "how far has the
  // search got" can do so without making the solve machine-dependent.
  // In the MIP solver it is the work of the master's joint LP; the node work
  // of a node relaxation without a joint LP (beers/node) is not included.
  double synthetic_ticks = 0.0;
  HighsInt simplex_iteration_count;
  HighsInt ipm_iteration_count;
  HighsInt pdlp_iteration_count;
  double objective_function_value;
  int64_t mip_node_count;
  int64_t mip_total_lp_iterations;
  double mip_primal_bound;
  double mip_dual_bound;
  double mip_gap;
  std::vector<double> mip_solution;
  // Fork addition, C++ side only (the C conversion operator below ignores
  // it, so the C ABI is unchanged): a SECOND root LP point published at the
  // end-of-root origin when one exists that is materially different from
  // `mip_solution`.  Today that is the plain presolved-LP optimum the SD
  // root aggregation's vacuity gate already solves, published because the
  // aggregated rows are appended BEFORE the root and move the root LP to a
  // different vertex -- the vertex every root heuristic warm-starts from.
  // Empty whenever no such point exists, in which case every consumer sees
  // exactly the pre-existing single-point behaviour.
  std::vector<double> mip_solution_alt;
  // Fork addition, C++ side only (ignored by the C conversion, like
  // mip_solution_alt): the EFFECTIVE box of every ORIGINAL column -- the
  // presolved model's bounds mapped back to original space and intersected
  // with the original bounds (HighsMipSolverData::computeEffectiveOrigBounds,
  // which states when they are valid).  Published to the heuristic hook
  // only; null whenever no such box is available, in which case consumers
  // keep the original model's bounds.
  const std::vector<double>* effective_col_lower = nullptr;
  const std::vector<double>* effective_col_upper = nullptr;
  HighsInt cutpool_num_col;
  HighsInt cutpool_num_cut;
  std::vector<HighsInt> cutpool_start;
  std::vector<HighsInt> cutpool_index;
  std::vector<double> cutpool_value;
  std::vector<double> cutpool_lower;
  std::vector<double> cutpool_upper;
  ExternalMipSolutionQueryOrigin external_solution_query_origin;
  // Fork addition, C++ side only (ignored by the C conversion): the depth of
  // the node whose LP point the Dive origin publishes; 0 at the root origins.
  int64_t mip_node_depth = 0;

  operator HighsCallbackDataOut() const;
};

struct HighsCallbackInput {
  Highs* highs = nullptr;
  bool user_interrupt = false;
  bool user_has_solution = false;
  // Set by a callback that wrote its own block to the log (e.g. the bilevel
  // root-heuristics table at the end-of-root user-solution query): tells the
  // MIP display to re-print the tree-table header so the block reads as a
  // section break. C++ callbacks only; not exposed through the C API.
  bool user_printed_log = false;
  std::vector<double> user_solution;

  // fork addition: synchronous certification of a candidate user solution.
  //
  // setSolution only RECORDS a point -- the verdict (feasibility check,
  // dual re-derivation) runs after the callback has returned, and a point
  // that is rejected there has already consumed the single injection slot,
  // taking every better candidate behind it with it.  A caller that has
  // several candidates needs the verdict while it can still act on it, so
  // the solver installs a certification hook here for the duration of a
  // user-solution callback.  Not exposed through the C API.
  // Which lane produced the armed point, as a MipSolutionSource.  -1 (the
  // default) means "unattributed", and the solver then reports the generic
  // user-solution source: a callback that does not set this keeps upstream
  // behaviour exactly.  Not exposed through the C API.
  int user_solution_source = -1;
  // With user_solution_source == kSolutionSourceBilevelUser: the tree-table
  // letter of the user bilevel heuristic that produced the armed point
  // (0 = the default "E").  Ignored for every other source.
  char user_solution_letter = 0;
  // Simplex ticks the certifier's dual-repair LP has spent in this
  // callback (cumulative; set by the solver's certifier).  Lets a caller
  // budget its certifications deterministically.  Not exposed through the
  // C API.
  double user_solution_cert_ticks = 0.0;

  using UserSolutionCertifier = bool (*)(void*, const std::vector<double>&);
  UserSolutionCertifier user_solution_certifier = nullptr;
  void* user_solution_certifier_data = nullptr;

  HighsStatus setSolution(HighsInt num_entries, const double* value);

  HighsStatus setSolution(HighsInt num_entries, const HighsInt* index,
                          const double* value);

  // Record the point AND return the solver's real verdict on it: true means
  // it passed the same certification gate that decides acceptance after the
  // callback returns, and the point stays armed for injection; false means
  // it is rejected and has been DISARMED, so the caller may go on and offer
  // a different candidate without having spent the injection.
  //
  // The verdict covers the certification gate only -- the incumbent gate
  // (addIncumbent) still runs afterwards and may decline a certified point
  // for not improving.  With no certifier installed this degrades to
  // setSolution's "recorded" semantics.
  bool trySolution(HighsInt num_entries, const double* value);

  HighsStatus repairSolution();

  operator HighsCallbackDataIn() const;
  HighsCallbackInput operator=(const HighsCallbackDataIn& data_in);
};

using HighsCallbackFunctionType =
    std::function<void(int, const std::string&, const HighsCallbackOutput*,
                       HighsCallbackInput*, void*)>;

struct HighsCallback {
  HighsCallback(Highs* highs) : highs(highs) {
    data_out.highs = highs;
    data_in.highs = highs;
    clear();
  }

  // Function pointers cannot be used for Pybind11, so use std::function
  HighsCallbackFunctionType user_callback = nullptr;
  HighsCCallbackType c_callback = nullptr;
  void* user_callback_data = nullptr;
  // Fork addition: solver-driven external heuristics.  Installed through
  // Highs::setMipHeuristicHook, invoked by the MIP core at the native
  // heuristic call points (see beers/mip/MipHeuristicHook.h).  NOT owned
  // here, and deliberately NOT reset by clear(): clear() runs inside
  // setCallback, which an installer may never call.
  MipHeuristicHook* mip_heuristic_hook = nullptr;
  // Fork addition: the node query frequency K -- the MIP core publishes the
  // node LP point at every K-th evaluated open node (to the hook's kNode
  // call point, or to the kCallbackMipUserSolution callback without a
  // hook); 0 publishes none.  Set through Highs::setMipNodeQueryFrequency,
  // independent of which hook is installed, read when a MIP solve is set
  // up; sub-MIPs share this object.  Not reset by clear(), like the hook.
  int64_t mip_node_query_frequency = 0;
  Highs* highs = nullptr;
  std::vector<bool> active;
  HighsCallbackOutput data_out;
  HighsCallbackInput data_in;
  bool callbackActive(const int callback_type);
  bool callbackAction(const int callback_type, std::string message = "");
  void clearHighsCallbackOutput();
  void clearHighsCallbackInput();
  void clear();
};
#endif /* LP_DATA_HIGHSCALLBACK_H_ */
