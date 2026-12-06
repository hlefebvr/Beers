// -----------------------------------------------------------------------------
/// @file
/// @brief  Follower-policy root cuts: linear minorants of the follower value
///         function from affine follower rules, for any instance with a
///         continuous linear follower.  The generic counterpart of the
///         family-specific strategy-value cuts (strategy_cuts.h).
///
///         An affine rule yhat(x) = y0 + Y x that satisfies every follower
///         row and every follower bound for all points (x, y') of the
///         high-point relaxation is one feasible follower response per
///         leader decision.  The follower's optimum is at least as good, so
///         in the stored MAXIMIZE convention of the follower objective dl
///
///             dl'y - (dl'Y) x >= dl'y0
///
///         holds at every bilevel-feasible point: a row over the original
///         (x, y) columns.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_POLICY_CUTS_H
#define BEERS_POLICY_CUTS_H 1

#include <beers/data/instance_data.h>
#include <beers/data/highs_model_ops.h>
#include <beers/core/feature_controls.h>

namespace beers
{
  namespace core
  {
    namespace policy_cuts
    {
      using InstanceData = beers::util::InstanceData;

      // Size gates of the step (constants, not controls): the rule has one
      // unknown per follower variable plus one per pattern entry (a
      // follower variable and a leader variable that share a follower row).
      constexpr int kMaxRuleUnknowns = 20000;
      constexpr int kMaxHprDimension = 20000;   // columns, and rows

      // -----------------------------------------------------------------
      // Kelley root loop.  `hpr` is a fresh HPR model (integrality
      // relaxed), loaded into the loop's master LP.  Each round solves the
      // master, the follower LP at the master's leader point, and -- when
      // the master's follower point is worse than the follower optimum --
      // the rule LP whose rule gives the tightest cut at the master point.
      // A cut is taken only from a rule proven feasible on the whole HPR
      // polyhedron: by the dualized single LP when it fits the nonzero
      // budget, by constraint generation with a clean check sweep
      // otherwise.  Every cut is added to the master and, as a row, to
      // `target` (the B&B model, whose first columns are the HPR's).
      //
      // All LPs are auxiliary LPs on the LP interface (`threads` as
      // configured; with the node-LP engine selected in `controls` its
      // auxiliary route answers them).  `time_cap` bounds the whole step
      // in wall seconds (under deterministic effort also as LP work,
      // whichever comes first) and `wall_cap` is the wall time left of the
      // solve.  Prints the step's
      // log row.  Returns the number of cuts added.
      // -----------------------------------------------------------------
      int
      add_root_cuts(Highs& target, Highs& hpr,
                    const InstanceData& data,
                    const FeatureControlFields& controls,
                    double time_cap, int threads, double wall_cap = kHighsInf);

    } // namespace policy_cuts
  } // namespace core
} // namespace beers

#endif // BEERS_POLICY_CUTS_H
