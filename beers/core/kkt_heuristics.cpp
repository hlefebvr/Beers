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
          user_solve_start(data_out);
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
              dvs_nopoint(data_out, data_in, true);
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
          dvs_nopoint(data_out, data_in, after_pass);
      }

      double
      KktHeuristics::dvs_nopoint_cap() const
      {
        // 30 s keeps every measured hit (5.6-26 s at -t 300) and halves the
        // burn where the start LP alone costs 40-55 s (ex9/ex10)
        //
        // Sized from the NOMINAL -t (#27): bnb_time_limit used to be -t
        // minus the wall preparation time in every mode, so 0.1 of it moved
        // with machine load, and a fallback that runs to its cap
        // (mine-90-10_50_50: result=time-nofeas) stopped its last LP at a
        // load-dependent iteration under BEERS_DETERMINISTIC.  Deterministic
        // mode now keeps bnb_time_limit nominal anyway
        // (set_budget_after_preparation); nominal_time_limit makes this cap
        // the same in wall mode.  heur_budget still clamps the cap to the
        // effort and wall actually left.
        const double t = root_primal_config().dvs_nopoint_time;
        if (t >= 0.0)
          return t;
        return std::min(30.0,
          0.1 * double(heur_.budget.nominal_time_limit));
      }

      // bilevel_dvs_no_point (default ON, feature_controls.h): the root is done (this call point is
      // only reached when the root LP is not infeasible), the whole root
      // portfolio ran -- both passes -- and there is still NO point: run the
      // root-LP DVS once more, seeded at the last root point the portfolio
      // saw, in feasibility mode with the large cap (dvs_nopoint_cap,
      // clamped to the effort and wall left), start presolve and dual-start
      // IPM.  Once per solve.
      void
      KktHeuristics::dvs_nopoint(const HighsCallbackOutput* data_out,
                                  HighsCallbackInput* data_in,
                                  bool after_pass)
      {
        if (!heur_.options.features.bilevel_dvs_no_point
            || heur_.dvs.dvs_nopoint_done_)
          return;
        heur_.dvs.dvs_nopoint_done_ = true;
        // data_out is the ENTRY snapshot: a portfolio pass run in this same
        // callback may have injected a point it does not show yet.
        if (std::fabs(data_out->mip_primal_bound) < Real(1e30)
            || (after_pass && heur_.latches.last_pass_found_))
          return;
        // the end-of-root bound is at least as tight as the first root
        // LP's (the fallback stops at it, to the solver's gap)
        if (std::fabs(data_out->mip_dual_bound) < Real(1e30))
          heur_.facts.root_dual_bound_ = data_out->mip_dual_bound;
        std::vector<HeurCandidate> cands;
        heur_.results.clear_heur_results();
        // up to 30 s: the Heuristics row is live meanwhile on a terminal,
        // as in the root portfolio pass (stopped before the injection)
        ::beers::util::LiveRow live_row(
          "Heuristics", [this] { return heur_.results.heur_progress_text(); });
        dvs_from_rootlp(cands, data_out, dvs_nopoint_cap(), true, true,
                   "dvs-nopoint");
        live_row.stop();
        if (heur_.results.heur_results_.empty())
          return;
        injector_.inject_best(cands, data_in, data_out->mip_primal_bound);
        report_.print_heuristics_table();
        data_in->user_printed_log = true;
      }

      unsigned long long
      KktHeuristics::vec_fingerprint(const RealVector& v)
      {
        unsigned long long h = 1469598103934665603ULL;
        for (const Real x : v)
          {
            unsigned long long bits = 0;
            static_assert(sizeof(bits) >= sizeof(double), "fp width");
            std::memcpy(&bits, &x, sizeof(double));
            for (int b = 0; b < 8; ++b)
              {
                h ^= (bits >> (8 * b)) & 0xffULL;
                h *= 1099511628211ULL;
              }
          }
        return h;
      }

      bool
      KktHeuristics::round2_diff_on()
      {
        static const bool v =
          ::beers::util::beers_env_on("BEERS_ROUND2_DIFF", false);
        return v;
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
          ran = sepa_round_builtin(data_out, cands);
        if (!heur_.user.heuristics.empty())
          ran = sepa_round_user(data_out, data_in, cands) || ran;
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

      bool
      KktHeuristics::sepa_round_builtin(const HighsCallbackOutput* data_out,
                                        std::vector<HeurCandidate>& cands)
      {
        // greedy is this lane's ONLY producer (round-relax, the other one,
        // was deleted), so rounding_enabled_ cannot keep it useful.  With
        // the second disjunct still in, the 103 coupling-gated instances
        // -- greedy off, rounding on by default -- passed this guard on
        // EVERY separation round and paid ensure_rounding(), an O(nnz)
        // decode_key, a sepa_round_sigmas_ insert and a root_dual_bound_
        // overwrite, to then inject_best over an empty vector.
        if (!heur_.latches.greedy_enabled_)
          return false;
        if (Dimension(data_out->mip_solution.size())
            != ::beers::util::hgs_num_vars(v_.model))
          return false;   // no point published
        // Same sizing as the portfolio pass, via the one shared formula: this
        // lane used to re-grow the pool with the root-work multiplier of its
        // own, so by the late separation rounds it disagreed with the pass
        // about how big the budget was.  With the fraction-of-limit pool the
        // re-grow is a no-op, which is the point.
        heur_.budget.heur_pool_ =
          std::max(heur_.budget.heur_pool_, heur_.budget.heur_pool_size());
        if (heur_.budget.heur_pool_ > Real(0)
            && heur_.budget.heur_pool_left() <= Real(0))
          {
            heur_.results.tally_skip("greedy-sepa",   // heuristics report
                                    MipHeuristicTally::kRootPool);
            return false;
          }
        ensure_rounding();
        const std::string key =
          heur_.rounding.engine->decode_key(data_out->mip_solution);
        if (!heur_.latches.sepa_round_sigmas_.insert(key).second)
          return false;   // face already tried at an earlier round
        heur_.facts.root_dual_bound_ = data_out->mip_dual_bound;
        if (heur_.latches.greedy_enabled_)
          {
            // fresh thread: aux solves must not run on the engine thread
            // (thread-local scheduler mismatch; see polish_candidate)
            auto gfut = std::async(std::launch::async,
              [this, data_out]
              { return greedy_compute_root(data_out); });
            bool gfound = false;
            try { gfound = gfut.get(); }
            catch (const std::exception&) { gfound = false; }
            cands.push_back(
              greedy_candidate(gfound, "[greedy-sepa]", "greedy-sepa"));
            // NOTE: this candidate carries producer == kGreedy and is NOT
            // polished -- see polish_candidate's header.  Anyone writing
            // "polish every kGreedy candidate" wires this lane by accident
            // and pays a 5 s cap PER SEPARATION ROUND; on biella1_0_100
            // that is 35 s against a 1.75 s solve.
          }
        return true;   // the caller injects
      }

  } // namespace core
} // namespace beers
