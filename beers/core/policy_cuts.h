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

      // A cut  sum value*col >= lower  over the original (x, y) columns.
      using Row = HighsLp::HighsBilevelAnnotations::HighsOriginalSpaceRow;

      // -----------------------------------------------------------------
      // Kelley loop.  `hpr` is a fresh HPR model (integrality relaxed),
      // loaded into the loop's master LP.  Each round solves the master,
      // the follower LP at the master's leader point, and -- when the
      // master's follower point is worse than the follower optimum -- the
      // rule LP whose rule gives the tightest cut at the master point.
      // A cut is taken only from a rule proven feasible on the whole HPR
      // polyhedron, by constraint generation: the rule LP holds the rule
      // constraints at sampled HPR points, and a check sweep that finds no
      // violated HPR vertex (to the LP feasibility tolerance) proves the
      // rule.  Every cut is added to the master and appended to `rows`
      // (over the HPR's columns, the first columns of the B&B model).
      //
      // All LPs are auxiliary LPs on the LP interface (`threads` as
      // configured; with the node-LP engine selected in `controls` its
      // auxiliary route answers them).  The first rule search gives up
      // after the work of 20 first solves of the master (at least one
      // nominal second of work) without a proven rule.  `time_cap`
      // bounds the whole step (as work under deterministic effort, and in
      // wall seconds as the safety net) and `wall_cap` is the wall time
      // left of the solve.  Prints the step's log row.  Returns the number
      // of cuts found.
      // -----------------------------------------------------------------
      int
      find_root_cuts(Highs& hpr,
                     const InstanceData& data,
                     const FeatureControlFields& controls,
                     double time_cap, int threads, double wall_cap,
                     std::vector<Row>& rows);

    } // namespace policy_cuts
  } // namespace core
} // namespace beers

#endif // BEERS_POLICY_CUTS_H
