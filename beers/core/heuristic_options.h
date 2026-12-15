// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicOptions: the options the KKT heuristics run with,
///         resolved once, when SolverHeuristics::setup_root_heuristics sets
///         the heuristic state up: the PADM options the solver passes in,
///         the run's feature controls, the KKT model's tolerances and value
///         limit, and the warm-up of the node heuristics.  The heuristics
///         read these settings here only.  One member of HeuristicManager
///         (`options`).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_OPTIONS_H
#define BEERS_HEURISTIC_OPTIONS_H 1

#include "Highs.h"

#include <beers/util/feature_controls.h>

namespace beers { namespace core {
  // ---------------------------------------------------------------------
  // PADM root heuristic
  //
  // Registered as a HiGHS user-solution callback: at the end of root-node
  // evaluation the fork publishes the root LP point (postsolved to the
  // original KKT space), PADM is warm-started from its dual block, and a
  // bilevel feasible PADM point is handed back as the first incumbent.
  // The PADM 1st model is exactly the KKT primal block (x, y) and its
  // 2nd model is exactly the dual block (row duals, lb duals, ub duals),
  // so both directions of the mapping are direct copies.
  // ---------------------------------------------------------------------
  // The PADM options the heuristics keep for the solve.
  struct PadmOptions
  {
    using Real  = double;
    using Count = int;

    bool  root            = true;     //< root PADM runs (bilevel_padm_root)
    int   mode            = 1;        //< stopping mode: 1=first feasible, 2=partial minimum, 3=objective-cut rounds
    Real  initial_penalty = Real(0);  //< 0 => scale-aware default
    Real  time_limit      = Real(0);  //< seconds; 0: the root pool decides (Options::padm_time_limit; no command-line flag sets it)
    Count max_iteration   = Count(200);
    Count threads         = Count(1);
    int   node_freq       = 0;        //< re-run PADM every K-th open node (0 = no node PADM)
  };

  // What the solver passes to SolverHeuristics::setup_root_heuristics: the
  // PADM options and the time limit the heuristic budget is sized from.
  // The two time limits are inputs of the setup only: it copies them into
  // HeuristicBudget, which holds and re-bases them; the options keep the
  // PadmOptions part.
  struct PadmRootOptions : PadmOptions
  {
    Real  bnb_time_limit     = Real(3600);   //< -t as given
    Real  nominal_time_limit = Real(3600);   //< -t as given
  };

  struct HeuristicOptions
  {
    using Real = double;

    PadmOptions          padm_root; // as SolverHeuristics was given them
    FeatureControlFields features;  // the run's feature controls
    // The KKT model's options (fixed by configure() before the setup; the
    // MIP run changes only the time limit).
    Real feasibility_tol = Real(1e-6);  // mip_feasibility_tolerance
    Real rel_gap = Real(1e-4);          // mip_rel_gap
    Real abs_gap = Real(1e-6);          // mip_abs_gap
    // infinite_bound, or kHighsInf when it is not readable or not positive:
    // the magnitude from which a user-submitted value counts as infinite.
    Real value_limit = kHighsInf;
    // Warm-up of the node heuristics in seconds on the heuristic clock: no
    // node heuristic runs before it (BEERS_NODE_HEUR_START, default 5).
    Real node_heur_start = Real(5);

    // The solver's two gap options -- mip_rel_gap and mip_abs_gap -- read
    // in ONE place each.  HeuristicFacts::at_root_bound is the predicate
    // built from them; DVS gets a copy through its Params because it must
    // not reach into the model.  Five scattered readings, one pair of them
    // with a different formula, is how the max(1, |obj|) bug survived in
    // two places at once.
    double opt_gap_tol() const { return double(rel_gap); }   // mip_rel_gap
    double abs_gap_tol() const { return double(abs_gap); }   // mip_abs_gap

    static HeuristicOptions
    resolve(const PadmRootOptions& padm,
            const FeatureControlFields& features, const Highs& model);
  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_OPTIONS_H
