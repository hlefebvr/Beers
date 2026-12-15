// -----------------------------------------------------------------------------
/// @file
/// @brief  KktHeuristics bodies (see kkt_heuristics.h): run_heuristics,
///         the adoption of the effective bounds, and the root-LP,
///         root-done, separation-round and node entries.
///         SolverHeuristics (solver_heuristics.cpp) constructs it.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------


#include <beers/core/kkt_heuristics.h>
#include <beers/core/root_heuristic_pass.h>

#include <beers/data/aux_lp.h>
#include <beers/util/log_layout.hpp>

// kSolutionSource* -- the lane letters an injected candidate reports with.
#include "mip/HighsMipSolverData.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <atomic>
#include <future>
#include <iomanip>
#include <limits>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

#include <beers/util/env_flag.hpp>
#include <beers/data/instance_data.h>
#include <beers/data/model_ops.h>
#include <beers/core/bilevel_greedy.h>
#include <beers/core/bilevel_rounding.h>
#include <beers/padm/padm_reformulation.h>
#include <beers/padm/padm_heuristic.h>
#include "beers/util/det_effort.hpp"
#include "beers/mip/root_primal.hpp"

namespace beers
{
  namespace core
  {
      void
      KktHeuristics::run_heuristics(const MipHeuristicCallPoint call_point,
                     const HighsCallbackOutput* data_out,
                     HighsCallbackInput* data_in)
      {
        // ONE anchor per callback: every wall cap below reads
        // heur_.budget.wall_left(), which measures from here.  See
        // note_callback_entry.
        heur_.budget.note_callback_entry(data_out);
        // Before any engine (and any PADM instance) is built on this call.
        adopt_effective_bounds(data_out);
        // User heuristics' reset hook, once per solve, before their first
        // run() (none registered: never entered).
        if (!heur_.user.heuristics.empty()
            && !heur_.user.user_solve_started_)
          user_.user_solve_start(data_out);
        switch (call_point)
          {
            case MipHeuristicCallPoint::kFirstRootLp:
              root_lp_heuristics(data_out, data_in);
              break;
            case MipHeuristicCallPoint::kRootSepaRound:
              sepa_round_heuristics(data_out, data_in);
              break;
            case MipHeuristicCallPoint::kRootDone:
              root_done_heuristics(data_out, data_in);
              break;
            case MipHeuristicCallPoint::kNode:
              node_heuristics(data_out, data_in);
              break;
          }
      }

      void
      KktHeuristics::adopt_effective_bounds(const HighsCallbackOutput* data_out)
      {
        if (!heur_.facts.eff_lb_.empty()) return;   // once
        if (!data_out || !data_out->effective_col_lower ||
            !data_out->effective_col_upper)
          return;
        const HighsLp& lp = v_.model.getLp();
        const std::vector<double>& pl = *data_out->effective_col_lower;
        const std::vector<double>& pu = *data_out->effective_col_upper;
        const Index n = Index(lp.num_col_);
        if (Index(pl.size()) != n || Index(pu.size()) != n) return;
        RealVector lb(lp.col_lower_), ub(lp.col_upper_);
        const Index n_pv = v_.data.num_primal_vars;
        const Index d0 = v_.first_dual_var_idx;
        const Index d1 = d0 + Index(v_.data.num_ll_duals());
        Count primal = 0, dual = 0, other = 0, pins = 0;
        for (Index j = 0; j < n; ++j)
          {
            const Real nl = std::max(lb[j], Real(pl[j]));
            const Real nu = std::min(ub[j], Real(pu[j]));
            if (nl > nu) continue;   // never cross a box (numerical dust)
            if (!(nl > lb[j] || nu < ub[j])) continue;
            if (nl == nu && lb[j] < ub[j]) ++pins;
            if (j < n_pv) ++primal;
            else if (j >= d0 && j < d1) ++dual;
            else ++other;
            lb[j] = nl;
            ub[j] = nu;
          }
        heur_.facts.eff_lb_ = std::move(lb);
        heur_.facts.eff_ub_ = std::move(ub);
        const bool log =
          ::beers::util::beers_env_on("BEERS_PADM_DEBUG", false) ||
          ::beers::util::beers_verbose();
        if (log)
          std::cerr << "[padm-dbg] effective KKT bounds: " << primal
                    << " primal + " << dual << " dual + " << other
                    << " other column(s) tightened vs the KKT model (" << pins
                    << " of them pins)\n";
        // Every other heuristic LP takes the same effective box.  PADM reads
        // eff_lb_/eff_ub_ at build time (padm_*_bound_snapshot).  DVS and the
        // rounding polish are built lazily on a later call and pick it up
        // then (ensure_rounding / the DVS construction); an instance built
        // EARLIER is reset or re-pointed here.  Greedy exists since setup,
        // so its LPs are updated in place.
        dvs_.adopt_effective_bounds();
        greedy_.adopt_effective_bounds(log);
        // NOT the follower_response service's greedy (user_greedy_): see
        // user_follower_response.
        if (log)
          std::cerr << "[eff-bounds] DVS and rounding polish: "
                    << (primal + dual + other)
                    << " column(s) tightened (PADM: " << primal
                    << " primal in the 1st block, " << dual
                    << " dual in the 2nd)\n";
      }

      bool
      KktHeuristics::seed_differs(const RealVector& a, const RealVector& b) const
      {
        if (a.size() != b.size())
          return true;
        const Real tol = heur_.options.feasibility_tol;
        for (size_t i = 0; i < a.size(); ++i)
          if (std::fabs(a[i] - b[i]) > tol)
            return true;
        return false;
      }

      void
      KktHeuristics::root_lp_heuristics(const HighsCallbackOutput* data_out,
                         HighsCallbackInput* data_in)
      {
        if (heur_.latches.heur_root_done_)
          return;
        heur_.latches.heur_root_seed_ = data_out->mip_solution;
        // Two latches, because "the portfolio has had its shot" and "the
        // portfolio completed" are different questions and the two consumers
        // ask different ones.
        //
        // heur_root_attempted_ is set BEFORE the pass and gates the cheap
        // per-round lane, whose gate reads `if (!attempted) return;` -- the
        // lane is waiting its TURN, so a portfolio that threw has still had
        // its turn.  Gating that lane on completion instead would silently
        // disable it for the whole solve whenever the pass throws: measured
        // on biella1_0_100 with an injected throw, 1 node -> 714, because
        // the lane is what produced the incumbent there.
        //
        // heur_root_done_ is set AFTER the pass and gates re-running the
        // portfolio.  The hook adapter now catches, so a throw no longer
        // unwinds the search; leaving this clear on a throw gives
        // root_done_heuristics exactly one more attempt, from the
        // cut-strengthened end-of-root vertex.  Bounded (both call points
        // fire at most once per root) and free on the success path.
        heur_.latches.heur_root_attempted_ = true;
        // With the built-in root heuristics off the pass holds only the user
        // heuristics; with none of those either there is nothing to run.
        if (heur_.latches.builtin_root_
            || heur_.user.has_user(unsigned(HeuristicCallPoint::kRoot)))
          run_root_heuristic_pass(data_out, data_in);
        heur_.latches.heur_root_done_ = true;
      }

      void
      KktHeuristics::root_done_heuristics(const HighsCallbackOutput* data_out,
                           HighsCallbackInput* data_in)
      {
        root_done_portfolio(data_out, data_in);
      }

      void
      KktHeuristics::root_done_portfolio(const HighsCallbackOutput* data_out,
                          HighsCallbackInput* data_in)
      {
        if (!heur_.latches.heur_root_done_)
          {
            // defensive: kFirstRootLp did not fire (it publishes nothing
            // when the first root LP came back without a usable point)
            heur_.latches.heur_root_seed_ = data_out->mip_solution;
            // before the pass, as above
            heur_.latches.heur_root_attempted_ = true;
            // The first pass, run late: a user heuristic of either root bit
            // takes part.
            const unsigned bits = HeuristicCallPoint::kRoot
                                  | HeuristicCallPoint::kRootDone;
            if (heur_.latches.builtin_root_ || heur_.user.has_user(bits))
              run_root_heuristic_pass(data_out, data_in, bits);
            // after the pass, as above
            heur_.latches.heur_root_done_ = true;
            if (heur_.latches.builtin_root_)
              dvs_.dvs_nopoint(data_out, data_in, true);
            return;
          }
        if (std::fabs(data_out->mip_primal_bound) < Real(1e30))
          return;   // an incumbent exists: the tree improves it from here
        bool after_pass = false;
        if (seed_differs(data_out->mip_solution, heur_.latches.heur_root_seed_)
            && (heur_.latches.builtin_root_
                || heur_.user.has_user(
                     unsigned(HeuristicCallPoint::kRootDone))))
          {
            // a second pass from a different root point (the same point
            // would replay the first pass)
            heur_.latches.heur_root_seed_ = data_out->mip_solution;
            run_root_heuristic_pass(data_out, data_in,
                                    unsigned(HeuristicCallPoint::kRootDone));
            after_pass = true;
          }
        if (heur_.latches.builtin_root_)
          dvs_.dvs_nopoint(data_out, data_in, after_pass);
      }

      void
      KktHeuristics::sepa_round_heuristics(const HighsCallbackOutput* data_out,
                            HighsCallbackInput* data_in)
      {
        if (!heur_.latches.heur_root_attempted_)
          return;   // the portfolio owns the first shot -- its TURN, not its
                    // success: a portfolio that threw has still had it
        // ONE candidate vector and ONE inject_best for the round: the
        // completion lane's point and the opt-in user entries' points
        // compete in the same best-first injection, so a user point can
        // neither overwrite nor disarm the lane's.
        std::vector<HeurCandidate> cands;
        // This lane APPENDS to heur_results_ (only the portfolio pass clears
        // it), so attribution has to start where the lane did.
        const size_t attr_from = heur_.results.heur_results_.size();
        bool ran = false;
        if (heur_.latches.builtin_root_)
          ran = greedy_.sepa_round_builtin(data_out, cands);
        if (!heur_.user.heuristics.empty())
          ran = user_.sepa_round_user(data_out, data_in, cands) || ran;
        if (!ran)
          return;
        injector_.inject_best(cands, data_in, data_out->mip_primal_bound);
        report_.emit_attribution("sepa", data_out->mip_primal_bound,
                                 attr_from);
        for (const HeurCandidate& c : cands)
          if (c.cert == HeurCandidate::Cert::kAccepted)
            {
              std::cout << "[heur-sepa] injected " << c.tag << " objective "
                        << c.obj << " during root separation\n";
              data_in->user_printed_log = true;
              break;
            }
      }

      void
      KktHeuristics::run_root_heuristic_pass(
        const HighsCallbackOutput* data_out, HighsCallbackInput* data_in,
        unsigned user_bits)
      {
        RootHeuristicPass pass(greedy_, padm_, dvs_, user_, injector_,
                               report_, heur_, v_, data_out, data_in,
                               user_bits);
        pass.run();
      }

      void
      KktHeuristics::node_heuristics(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in)
      {
        if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
          std::cout << "[padm-node-debug] node query, published size="
                    << data_out->mip_solution.size() << "\n";
        report_.stratcut_diag("node", data_out);
        // Warm-up gate for the node heuristics (PADM re-solve, user kNode
        // heuristics): hold off until the search has run past
        // BEERS_NODE_HEUR_START (default 5s). Easy instances finish inside
        // the warm-up and never pay; only genuinely hard instances, still
        // running after it, get node-level heuristic effort.
        if (!heur_.latches.node_heur_off_
            && heur_.budget.heur_clock(data_out)
                 >= heur_.options.node_heur_start)
          {
            heur_.latches.node_heur_ran_this_call_ = false;
            heur_.latches.node_heur_improved_this_call_ = false;
            padm_.padm_run_node(data_out, data_in);
            // Hard-stop bookkeeping: only genuine RUNS (past each
            // heuristic's budget/backoff/dedup guards) count toward the
            // dry streak; a callback where both were skipped is not a
            // "dry pass".  An improvement resets the streak.
            //
            // NO-INCUMBENT EXEMPTION.  "No improvement" presupposes an
            // incumbent to improve: with best-sol = inf the test is
            // vacuously true on every pass, so the streak filled up and
            // permanently disabled the only remaining primal effort on
            // exactly the instances that never found a point (measured:
            // nidda_50_50 / mine-166-5_50_50, total heuristic time 0.07s of
            // 300s -- see the unsolved census in the review backlog).
            // Passes without an incumbent neither count nor reset; the
            // streak only runs once there is a solution to improve on.
            const bool have_incumbent =
              std::fabs(data_out->mip_primal_bound) < Real(1e30);
            if (heur_.latches.node_heur_dry_max_ > Count(0) &&
                heur_.latches.node_heur_ran_this_call_ && have_incumbent)
              {
                if (heur_.latches.node_heur_improved_this_call_)
                  heur_.latches.node_heur_dry_streak_ = Count(0);
                else if (++heur_.latches.node_heur_dry_streak_
                         >= heur_.latches.node_heur_dry_max_)
                  {
                    heur_.latches.node_heur_off_ = true;
                    if (::beers::util::beers_verbose())
                      std::cout << "[node-heur] no improvement in "
                                << heur_.latches.node_heur_dry_streak_
                                << " consecutive node passes -- disabling "
                                   "node heuristics for the rest of the "
                                   "solve\n";
                  }
              }
          }
        // User heuristics: OUTSIDE the built-ins' warm-up gate, dry-streak
        // bookkeeping and kill switch -- they have their own budget, their
        // own warm-up (HeuristicSchedule::node_start) and keep running after
        // the built-in node heuristics latch off.
        if (!heur_.user.heuristics.empty())
          user_.user_run_node(data_out, data_in);
      }

  } // namespace core
} // namespace beers
