// -----------------------------------------------------------------------------
/// @file
/// @brief  UserHeuristicHost: the host of the user-defined heuristics
///         (bilevel_heuristic.h) -- their calls at the root slots, the
///         separation rounds and the nodes, each on its own budget, the
///         context and sink of a call, and the services a context offers
///         (follower_response, submit_primal's dual completion).
///
///         Everything here runs only when the caller registered a heuristic
///         (UserHeuristicState::heuristics non-empty); every dispatch site
///         is guarded on that, which is what keeps a solve without
///         registrations byte-identical.  It holds the user heuristics'
///         state (UserHeuristicState), the shared budget, results, options
///         and facts, and the candidate injector.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_USER_HEURISTIC_HOST_H
#define BEERS_USER_HEURISTIC_HOST_H 1

#include <limits>
#include <vector>

#include "Highs.h"

#include <beers/core/bilevel_heuristic.h>
#include <beers/core/candidate_injector.h>
#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_engine_state.h>
#include <beers/core/heuristic_facts.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/heuristic_results.h>
#include <beers/core/kkt_reformulation.h>

namespace beers
{
  namespace core
  {
    class UserHeuristicHost
    {
    public:
      using Real            = KktReformulation::Real;
      using Dimension       = KktReformulation::Dimension;
      using Count           = KktReformulation::Count;
      using Index           = KktReformulation::Index;
      using RealVector      = KktReformulation::RealVector;
      using InstanceData    = KktReformulation::InstanceData;
      using GreedyHeuristic = greedy::BilevelGreedy;

      UserHeuristicHost(const KktView& v, UserHeuristicState& user,
                        HeuristicBudget& budget, HeuristicResults& results,
                        const HeuristicOptions& options,
                        const HeuristicFacts& facts,
                        CandidateInjector& injector)
        : v_(v), user_(user), budget_(budget), results_(results),
          options_(options), facts_(facts), injector_(injector)
      {}

      using UserHeuristic = UserHeuristicState::UserHeuristic;
      // BEERS_DETERMINISTIC charge per certification beyond its repair LP:
      // this fixed term + (nnz + cols + rows) of the KKT model.
      static constexpr double kUserCertFixedTicks = 5.0e3;
      struct UserRunResult
      {
        bool ran = false;
        bool found = false;          // a candidate was submitted (any verdict)
        Real best_obj = Real(1e300); // best submitted objective
        Real secs = Real(0);         // wall seconds of the call
        Real effort = Real(0);       // LP work seconds plus admission
        int  accepted = 0;           // node: points the gate took (armed)
        Real accepted_obj = Real(1e300);  // node: the last (best) of them
        bool threw = false;
      };
      // on_solve_start for every entry, once per solve (first hook call).
      void
      user_solve_start(const HighsCallbackOutput* data_out);
      // ONE call of ONE user heuristic: a context and a sink valid for the
      // call, its own wall cap (schedule time_cap, default 5 % of the B&B
      // budget, clamped to the -t deadline and to `cap_limit`), exception
      // isolation (disabled after kUserMaxThrows consecutive throws).
      // `buffer` != nullptr: ROOT mode -- submissions are queued into it as
      // kUser candidates and CERTIFIED when the call ends (verdict in
      // c.cert; only accepted ones count in the round's decisions), then
      // compete in the round's inject_best; the call leaves a
      // heuristics-table row with its best accepted point.  nullptr: NODE mode -- every submission is
      // certified at once through data_in.  Never touches heur_spent_.
      UserRunResult
      run_user_heuristic(UserHeuristic& u, HeuristicCallPoint call_point,
                         const HighsCallbackOutput* data_out,
                         HighsCallbackInput* data_in,
                         std::vector<HeurCandidate>* buffer,
                         Real cap_limit = std::numeric_limits<Real>::infinity());
      // kNode: every kNode entry on its OWN budget -- own warm-up
      // (node_start), node_freq / node_min_depth, own cumulative node pool
      // (5 % of the B&B budget) and backoff.  Never the shared node pool,
      // never the dry streak, not switched off by node_heur_off_.
      void
      user_run_node(const HighsCallbackOutput* data_out,
                    HighsCallbackInput* data_in);
      // kRootSepaRound: the opt-in entries, after the completion lane,
      // appending to the SAME candidate vector (one inject_best per round);
      // each on a cumulative sepa-round pool of one call cap.  True when
      // one ran.
      bool
      sepa_round_user(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in,
                      std::vector<HeurCandidate>& cands);
      // One call's cap: time_cap, or 5 % of the B&B budget (-t less
      // preparation) when 0.
      Real
      user_call_cap(const UserHeuristic& u) const;
      // The context's follower_response service: the follower's response
      // at leader `x` through a private BilevelGreedy (HPR fallback off),
      // within `wall_cap` wall seconds -- or, with `tick_mode`
      // (BEERS_DETERMINISTIC), within `wall_cap` EFFORT seconds enforced in
      // simplex ticks (the wall then only a safety net); `effort_used`
      // receives the effort spent.
      FollowerResponse
      user_follower_response(const RealVector& x,
                             const HighsCallbackOutput* data_out,
                             Real wall_cap, bool tick_mode = false,
                             Real* effort_used = nullptr);
      // submit_primal's dual completion: a KKT completion of the primal
      // point `xy` = [x | y] -- the KKT LP with the primal block FIXED at xy
      // and every dual whose primal side is slack pinned to 0, solved for
      // the dual block (and any auxiliary column, e.g. SD-exact's) --
      // written to `full`.  False when there is none (y is not a follower
      // optimum at x, or the point violates a row or bound), or when the
      // budget runs out: `budget` seconds of wall, or with `tick_mode`
      // (BEERS_DETERMINISTIC) effort seconds enforced in simplex ticks;
      // `effort_used` receives the effort spent.  Independent of the
      // certifier's pair-based dual repair, which does not run when the
      // model carries no complementarity pairs.
      // `wall_limit` is the -t deadline's remaining wall time: the
      // completion never starts at or past it, and its wall stop (also the
      // tick mode's safety net) is clamped to it.
      bool
      user_complete_duals(const RealVector& xy, RealVector& full, Real budget,
                          bool tick_mode, Real* effort_used,
                          Real wall_limit);
      // The model's infinite_bound: a submitted value at or beyond it cannot
      // be a primal value (HiGHS reads it as an infinite bound).
      double
      user_value_limit() const;
      // The non-simplex part of one certification, in ticks (det mode).
      double
      user_cert_floor() const;
      // The KKT model's objective (linear part + offset) at a full vector.
      Real
      kkt_objective(const RealVector& full) const;
      Index
      num_kkt_cols() const;

    private:
      const KktView v_;
      UserHeuristicState& user_;
      HeuristicBudget& budget_;
      HeuristicResults& results_;
      const HeuristicOptions& options_;
      const HeuristicFacts& facts_;
      CandidateInjector& injector_;
    }; // class UserHeuristicHost
  } // namespace core
} // namespace beers

#endif // BEERS_USER_HEURISTIC_HOST_H
