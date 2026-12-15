// -----------------------------------------------------------------------------
/// @file
/// @brief  Call-point dispatch of KktHeuristics (run_heuristics and the
///         root-LP, root-done, separation-round and DVS no-point entries).
///         SolverHeuristics (solver_heuristics.cpp) constructs it.  The
///         other KktHeuristics and RootHeuristicPass bodies are in the
///         kkt_heuristics_*.cpp files; the header carries the declarations
///         and their contract comments.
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

  } // namespace core
} // namespace beers
