// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicFacts: what every KKT heuristic engine knows about the
///         solve beside its own state -- the effective KKT bounds the MIP
///         core published, the leader/follower twin classes of the KKT
///         model, the root dual bound as of the root-heuristic callback,
///         and whether a run that starts now has a point in hand.  One
///         member of HeuristicManager (`facts`); the drivers get it by
///         reference.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_FACTS_H
#define BEERS_HEURISTIC_FACTS_H 1

#include <functional>
#include <vector>

#include "Highs.h"

#include <beers/core/heuristic_options.h>
#include <beers/core/kkt_reformulation.h>

namespace beers { namespace core {
  struct HeuristicFacts
  {
      using Real       = double;
      using Index      = int;
      using Count      = int;
      using Dimension  = int;
      using RealVector = std::vector<Real>;

      // EFFECTIVE KKT bounds: model_'s column bounds intersected with the
      // presolved boxes the MIP core publishes through the hook
      // (HighsCallbackOutput::effective_col_lower/upper), adopted once, at
      // the first call that carries them (KktHeuristics::adopt_effective_bounds).
      // Empty until then; every reader falls back to model_.
      RealVector eff_lb_, eff_ub_;
      // Leader/follower twin classes of the KKT model, found once by
      // leader_lift: per class the leader and the follower columns of one
      // identical KKT column.  Empty on a model without twins.
      bool leader_twins_found_ = false;
      std::vector<std::vector<int>> twin_leaders_, twin_followers_;

      // Root dual bound as of the root-heuristic callback: a candidate that
      // attains it is optimal, so the remaining root heuristics are skipped.
      Real root_dual_bound_ = Real(1e300);

      // Whether the current run started with a point in hand
      // (RootHeuristicPass::have_point during a root pass; the tree's
      // incumbent against the root bound otherwise), read by the engines
      // when they start; set by the pass for its lifetime.
      std::function<bool()> pass_has_point_;

      // Whether a run that starts now has a point in hand, for the
      // heuristics report: during a root pass the pass's own have_point()
      // (pass_has_point_), otherwise the same test on the tree's
      // incumbent `primal_bound` alone (within kHeuristicPointGap of the root
      // dual bound; no bound: any incumbent).
      bool point_in_hand(Real primal_bound) const;

      // Effective bound of KKT column `col` (the model's when none adopted).
      Real eff_lb(const Highs& model, Index col) const;
      Real eff_ub(const Highs& model, Index col) const;

      // True when `obj` is within the solver's own gap
      // max(opt_gap_tol() * |obj|, mip_abs_gap) of the root dual bound
      // (false without a usable bound or point): every root-primal-stack
      // heuristic skips / stops there (the heur_proves_optimal idiom).
      bool at_root_bound(double obj, const HeuristicOptions& options) const;

      // The leader-lifted root point (docs/heuristics.md, "Leader-lifted
      // second seed").  Twins are a leader and a follower primal column with
      // the same column in the KKT model (same rows, same coefficients),
      // the same leader cost and integrality, and follower cost 0 on the
      // follower column.  The lift moves each follower twin's value onto
      // its leader twins, within the effective boxes; every KKT row and the
      // objective keep their values.  Returns false, leaving `lifted`
      // untouched, when nothing moves by more than the feasibility
      // tolerance (always on a model without twins).
      bool leader_lift(const KktView& v, const HeuristicOptions& options,
                       const RealVector& point, RealVector& lifted);
      // The twin classes of leader_lift, among the cost-free follower
      // columns `free_followers` (non-empty) and the leader columns.
      void detect_twins(const KktView& v,
                        const std::vector<Index>& free_followers);
  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_FACTS_H
