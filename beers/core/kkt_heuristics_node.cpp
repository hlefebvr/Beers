// -----------------------------------------------------------------------------
/// @file
/// @brief  KktHeuristics bodies of the node heuristic schedule:
///         node_heuristics, the rounding engine and the shared node
///         scaffold (see kkt_heuristics.h).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------


#include <beers/core/kkt_heuristics.h>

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
            padm_run_node(data_out, data_in);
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
          user_run_node(data_out, data_in);
      }

      void
      KktHeuristics::ensure_rounding()
      {
        if (!heur_.rounding.engine)
          {
            heur_.rounding.engine.reset(new rounding::BilevelRounding(
              v_.model, v_.compl_pairs, v_.compl_row_pairs,
              v_.compl_at_upper, v_.compl_bound_val));
            if (!heur_.facts.eff_lb_.empty())
              heur_.rounding.engine->set_column_bounds(&heur_.facts.eff_lb_,
                                                    &heur_.facts.eff_ub_);
          }
      }

      void
      KktHeuristics::node_heur_scaffold(bool enabled, const HighsCallbackOutput* data_out,
                         const char* tag, NodeCadence& cadence,
                         const std::function<bool()>& prepare,
                         const std::function<int(Real, Real&)>& invoke)
      {
        if (!enabled)
          return;
        if (Dimension(data_out->mip_solution.size())
            != ::beers::util::hgs_num_vars(v_.model))
          return;  // no point published for this dive
        const Real pool = heur_.budget.node_pool();
        if (cadence.secs >= pool
            || heur_.budget.node_heur_pool_exhausted(heur_.node_heur_wall()))
          {
            // Heuristics report: a call the cadence made due that the pools
            // refused.  Both pools are cumulative and never refill, so the
            // cadence counter due() advances is never read again.
            if (cadence.due())
              {
                const std::string t(tag);
                heur_.results.tally_skip(t.substr(1, t.size() - 2),
                                         MipHeuristicTally::kNodePool);
              }
            return;
          }
        if (!cadence.due())
          return;
        if (!prepare())
          return;
        // committed to a real run
        heur_.latches.node_heur_ran_this_call_ = true;
        const Real secs_before = cadence.secs;
        Real injected_obj = Real(0);
        const int outcome = invoke(pool, injected_obj);
        if (outcome > 0)
          {
            heur_.latches.node_heur_improved_this_call_ = true;
            cadence.improved();
            if (::beers::util::beers_verbose())
              std::cout << tag << " run " << cadence.runs
                        << ": certified candidate " << injected_obj << " ("
                        << (cadence.secs - secs_before) << "s, pool "
                        << cadence.secs << "/" << pool << "s)\n";
          }
        else if (outcome == 0)
          cadence.dry();  // self-throttle on repeated dry runs
        // outcome < 0: engine aborted; pool already charged by invoke, no
        // cadence bookkeeping.
      }

  } // namespace core
} // namespace beers
