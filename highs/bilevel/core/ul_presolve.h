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
///         WHY A SEPARATE UL PASS (and why it is NOT a full mirror of ll):
///         ll_presolve is valuable because it exploits FOLLOWER OPTIMALITY
///         (duality fixing), a certificate regular HiGHS presolve cannot
///         reproduce. The leader has no inner optimization to exploit -- it is
///         the outer problem -- so a symmetric leader pass' *direct* reductions
///         (FBBT bound tightening, redundant rows) are already found by regular
///         presolve on the KKT model. Exactly ONE class of reduction is left on
///         the table:
///
///         PURE-LEADER DUAL FIXING (lever #1). HiGHS disables dual reductions
///         (dominated column / dual fixing) WHOLESALE under complementarity
///         (HPresolve.cpp: `if (hasComplementarity()) return kOk;`), because
///         the LP-relaxation column duals do not govern the follower/dual
///         columns. But a leader column that appears in NO lower-level row (not
///         in C) and no complementarity pair is fully DECOUPLED from the
///         follower: its reduced cost is an ordinary leader-block dual, so
///         dominated-column fixing on it is sound even under complementarity.
///         Regular presolve forgoes it; this pass recovers it.
///         (measured prevalence: docs/presolve_paper_analysis.md)
///
///         SOUNDNESS. A pure-leader var x_j appears only in the leader
///         objective (cu_j; not in the quadratic Hu/Gu) and leader rows (A).
///         Fixing it to the bound that (a) never worsens the leader objective
///         and (b) is never required for feasibility of any leader row it
///         touches is an unconditional single-level dominated-column reduction
///         on the leader block -- and since x_j is decoupled from the follower,
///         it is valid for the bilevel problem. Equality rows are never safe
///         (fixing changes the row activity with no free compensation) and are
///         skipped.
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

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/instance_data.hpp>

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
        int dualfix_lb    = 0;
        int dualfix_ub    = 0;
        int pure_leader   = 0;   //< eligible universe (decoupled leader cols)
        int fbbt_tightened = 0;  //< leader bounds tightened by leader-row FBBT
        int fbbt_fixed     = 0;  //< leader vars driven to a point by FBBT
        int fbbt_rounds    = 0;  //< FBBT fixpoint rounds that tightened anything
        double secs        = 0.0; //< wall time of the whole UL presolve
        bool fired() const
        { return dualfix_lb || dualfix_ub || fbbt_tightened; }
      };

    private:
      static constexpr Real kObjEps = Real(1e-9);

    public:
      // C1-style data-level presolve. Must run BEFORE ModelBuilder::hpr, and
      // (for the box-tightening lever, once added) BEFORE ll_presolve so its
      // tightened leader boxes feed the follower certificates.
      void
      run(InstanceData& data);

      const UL_Presolve_Stats& stats() const { return stats_; }

      void
      print_report() const;

    private:
      // Lever #2: feasibility-based bound tightening (FBBT) on the leader rows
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

      // Lever #1: dominated-column fixing of pure-leader columns.
      void
      dual_fix_pure_leader(InstanceData& data);

      UL_Presolve_Stats stats_;
    };

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_UL_PRESOLVE_H
