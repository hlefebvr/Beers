// -----------------------------------------------------------------------------
/// @file
/// @brief  Upper-level (leader) presolve for the KKT reformulation.
///
///         Model-level presolve of the leader block BEFORE the KKT
///         reformulation, symmetric to ll_presolve (highs/bilevel/core/
///         ll_presolve.hpp) but on the leader side. Reductions are applied by
///         bound PINNING in data_.primal_vars only -- InstanceData is never
///         shrunk structurally, so every downstream index formula stays valid
///         and no bilevel postsolve is needed.
///
///         WHAT IS LEFT HERE: leader-row bound tightening, and only because
///         its output is an INPUT to the follower certificates of ll_presolve
///         (tighter leader boxes narrow the follower RHS b - Cx).  The leader
///         has no inner optimization to exploit, so every other leader-side
///         reduction is a single-level one and belongs to HPresolve on the KKT
///         model -- including the dominated-column fixing of leader columns
///         decoupled from the follower, which used to live here and is now
///         HPresolve::complDualFixExempt (bilevel_presolve_compl_dual_fixing).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_UL_PRESOLVE_H
#define HIGHS_BILEVEL_UL_PRESOLVE_H 1

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include <bilevel/core/feature_controls.h>
#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/instance_data.h>

namespace highs::bilevel
{
  namespace core
  {

    class ULPresolve
    {
    public:
      using Real         = double;
      using Index        = int;
      using Count        = int;
      using InstanceData = highs::bilevel::util::InstanceData;

      struct UL_Presolve_Stats
      {
        int fbbt_tightened = 0;  //< leader bounds tightened by leader-row FBBT
        int fbbt_fixed     = 0;  //< leader vars driven to a point by FBBT
        int fbbt_rounds    = 0;  //< FBBT fixpoint rounds that tightened anything
        double secs        = 0.0; //< wall time of the whole UL presolve
        bool fired() const
        { return fbbt_tightened != 0; }
      };

    public:
      // Data-level presolve. Must run BEFORE ModelBuilder::hpr and BEFORE
      // ll_presolve, so its tightened leader boxes feed the follower
      // certificates.  Off (bilevel_presolve_upper_level) leaves the data
      // untouched.
      void
      run(InstanceData& data, const FeatureControlFields& features = {});

      const UL_Presolve_Stats& stats() const { return stats_; }

      void
      print_report() const;

    private:
      // Feasibility-based bound tightening (FBBT) on the leader rows
      // (A x + B y {sense} a), tightening LEADER variable boxes only. This
      // includes C-coupled leader vars, whose tighter boxes narrow the follower
      // RHS b - Cx and so feed ll_presolve's follower certificates.
      //
      // SOUNDNESS / REGIME. A leader box tightened by leader-row FBBT still
      // contains every leader-feasible x (FBBT only removes x-values that no
      // (x,y) in the boxes can make leader-feasible), so it is a valid leader
      // box for ll_presolve. Follower boxes are read as inputs but NEVER
      // written: a follower box tightened via leader rows would hold only at
      // leader-feasible points, not over the whole follower polytope, and would
      // corrupt follower-optimality certificates (the regime rule).
      void
      fbbt_leader_boxes(InstanceData& data);

      UL_Presolve_Stats stats_;
      bool enabled_ = true;  //< bilevel_presolve_upper_level of the last run
    };

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_UL_PRESOLVE_H
