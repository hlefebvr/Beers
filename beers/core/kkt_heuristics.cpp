// -----------------------------------------------------------------------------
/// @file
/// @brief  Call-point dispatch of KktHeuristics (run_heuristics and the
///         root-LP, root-done, separation-round and DVS no-point entries)
///         plus the two KktReformulation forwarders that construct it --
///         the HeurHookAdapter::runHeuristics override and
///         print_heuristics_summary.  The other KktHeuristics and
///         RootHeuristicPass bodies are in the kkt_heuristics_*.cpp files;
///         all of them include the complete KktReformulation, so the
///         bodies see the owner's members directly (the fat-reference
///         style); the header carries the declarations and their contract
///         comments.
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
        // r_.heur_.wall_left(), which measures from here.  See note_callback_entry.
        r_.heur_.note_callback_entry(data_out);
        // Before any engine (and any PADM instance) is built on this call.
        adopt_effective_bounds(data_out);
        // User heuristics' reset hook, once per solve, before their first
        // run() (none registered: never entered).
        if (!r_.heur_.user_heuristics_.empty() && !r_.heur_.user_solve_started_)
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
        Real tol = Real(1e-6);
        r_.model_.getOptionValue("mip_feasibility_tolerance", tol);
        for (size_t i = 0; i < a.size(); ++i)
          if (std::fabs(a[i] - b[i]) > tol)
            return true;
        return false;
      }

      void
      KktHeuristics::root_lp_heuristics(const HighsCallbackOutput* data_out,
                         HighsCallbackInput* data_in)
      {
        if (r_.heur_.heur_root_done_)
          return;
        r_.heur_.heur_root_seed_ = data_out->mip_solution;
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
        r_.heur_.heur_root_attempted_ = true;
        // With the built-in root heuristics off the pass holds only the user
        // heuristics; with none of those either there is nothing to run.
        if (r_.heur_.builtin_root_
            || r_.heur_.has_user(unsigned(HeuristicCallPoint::kRoot)))
          run_root_heuristic_pass(data_out, data_in);
        r_.heur_.heur_root_done_ = true;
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
        if (!r_.heur_.heur_root_done_)
          {
            // defensive: kFirstRootLp did not fire (it publishes nothing
            // when the first root LP came back without a usable point)
            r_.heur_.heur_root_seed_ = data_out->mip_solution;
            r_.heur_.heur_root_attempted_ = true;   // before the pass, as above
            // The first pass, run late: a user heuristic of either root bit
            // takes part.
            const unsigned bits = HeuristicCallPoint::kRoot
                                  | HeuristicCallPoint::kRootDone;
            if (r_.heur_.builtin_root_ || r_.heur_.has_user(bits))
              run_root_heuristic_pass(data_out, data_in, bits);
            r_.heur_.heur_root_done_ = true;        // after the pass, as above
            if (r_.heur_.builtin_root_)
              dvs_nopoint(data_out, data_in, true);
            return;
          }
        if (std::fabs(data_out->mip_primal_bound) < Real(1e30))
          return;   // an incumbent exists: the tree improves it from here
        bool after_pass = false;
        if (seed_differs(data_out->mip_solution, r_.heur_.heur_root_seed_)
            && (r_.heur_.builtin_root_
                || r_.heur_.has_user(unsigned(HeuristicCallPoint::kRootDone))))
          {
            // a second pass from a different root point (the same point
            // would replay the first pass)
            r_.heur_.heur_root_seed_ = data_out->mip_solution;
            run_root_heuristic_pass(data_out, data_in,
                                    unsigned(HeuristicCallPoint::kRootDone));
            after_pass = true;
          }
        if (r_.heur_.builtin_root_)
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
          0.1 * double(r_.heur_.padm_opts_.nominal_time_limit));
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
        if (!r_.heur_.features_.bilevel_dvs_no_point || r_.heur_.dvs_nopoint_done_)
          return;
        r_.heur_.dvs_nopoint_done_ = true;
        // data_out is the ENTRY snapshot: a portfolio pass run in this same
        // callback may have injected a point it does not show yet.
        if (std::fabs(data_out->mip_primal_bound) < Real(1e30)
            || (after_pass && r_.heur_.last_pass_found_))
          return;
        // the end-of-root bound is at least as tight as the first root
        // LP's (the fallback stops at it, to the solver's gap)
        if (std::fabs(data_out->mip_dual_bound) < Real(1e30))
          r_.heur_.root_dual_bound_ = data_out->mip_dual_bound;
        std::vector<HeurCandidate> cands;
        r_.heur_.clear_heur_results();
        // up to 30 s: the Heuristics row is live meanwhile on a terminal,
        // as in the root portfolio pass (stopped before the injection)
        ::beers::util::LiveRow live_row(
          "Heuristics", [this] { return r_.heur_.heur_progress_text(); });
        dvs_from_rootlp(cands, data_out, dvs_nopoint_cap(), true, true,
                   "dvs-nopoint");
        live_row.stop();
        if (r_.heur_.heur_results_.empty())
          return;
        inject_best(cands, data_in, data_out->mip_primal_bound);
        print_heuristics_table();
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
        if (!r_.heur_.heur_root_attempted_)
          return;   // the portfolio owns the first shot -- its TURN, not its
                    // success: a portfolio that threw has still had it
        // ONE candidate vector and ONE inject_best for the round: the
        // completion lane's point and the opt-in user entries' points
        // compete in the same best-first injection, so a user point can
        // neither overwrite nor disarm the lane's.
        std::vector<HeurCandidate> cands;
        // This lane APPENDS to heur_results_ (only the portfolio pass clears
        // it), so attribution has to start where the lane did.
        const size_t attr_from = r_.heur_.heur_results_.size();
        bool ran = false;
        if (r_.heur_.builtin_root_)
          ran = sepa_round_builtin(data_out, cands);
        if (!r_.heur_.user_heuristics_.empty())
          ran = sepa_round_user(data_out, data_in, cands) || ran;
        if (!ran)
          return;
        inject_best(cands, data_in, data_out->mip_primal_bound);
        emit_attribution("sepa", data_out->mip_primal_bound, attr_from);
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
        if (!r_.heur_.greedy_enabled_)
          return false;
        if (Dimension(data_out->mip_solution.size())
            != ::beers::util::hgs_num_vars(r_.model_))
          return false;   // no point published
        // Same sizing as the portfolio pass, via the one shared formula: this
        // lane used to re-grow the pool with the root-work multiplier of its
        // own, so by the late separation rounds it disagreed with the pass
        // about how big the budget was.  With the fraction-of-limit pool the
        // re-grow is a no-op, which is the point.
        r_.heur_.heur_pool_ = std::max(r_.heur_.heur_pool_, r_.heur_.heur_pool_size());
        if (r_.heur_.heur_pool_ > Real(0) && r_.heur_.heur_pool_left() <= Real(0))
          return false;
        ensure_rounding();
        const std::string key =
          r_.heur_.rounding_->decode_key(data_out->mip_solution);
        if (!r_.heur_.sepa_round_sigmas_.insert(key).second)
          return false;   // face already tried at an earlier round
        r_.heur_.root_dual_bound_ = data_out->mip_dual_bound;
        {
          CoutSilencer silence;
          if (r_.heur_.greedy_enabled_)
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
        }
        return true;   // the caller injects
      }

      // ---- KktReformulation forwarders that construct KktHeuristics -------
      // These two member bodies moved out of kkt_reformulation.hpp: that
      // header now only forward-declares KktHeuristics (for the friend
      // declaration), so its inline bodies could no longer construct the
      // complete type.  Here both types are complete.

      void
      KktReformulation::HeurHookAdapter::runHeuristics(
          MipHeuristicCallPoint call_point,
          const HighsCallbackOutput& data_out,
          HighsCallbackInput& data_in)
      {
        // A heuristic failing must never propagate into the MIP search.
        // This is the ONLY frame between the handlers and
        // HighsMipSolverData::queryExternalSolution: run_heuristics is a
        // bare switch and the four handlers all do throwing work
        // (build_models, ensure_padm_problem, build_polish, allocations),
        // so without this an out-of-memory in a heuristic unwinds through
        // the middle of the search with the certifier armed and the node
        // stack live.  Swallowed LOUDLY -- a silent catch would turn a
        // reproducible failure into "the heuristics just never fire".
        //
        // Deliberately NOT cleared here: data_in.user_has_solution.
        // Clearing it would throw away a point an EARLIER producer armed
        // just because a later one failed.  Safe to leave armed because
        // the CONSUMER certifies -- queryExternalSolution's tail runs
        // `if (!certifyUserSolution(data_in.user_solution)) return;` before
        // addIncumbent -- so even a half-written vector from a producer
        // that threw mid-setSolution is rejected there, not trusted.
        // NB the arming itself carries no verdict: HighsCallbackInput::
        // setSolution sets user_has_solution unconditionally.  Do not add a
        // fast path that skips certification on the strength of this flag.
        try
          {
            KktHeuristics(*owner).run_heuristics(call_point, &data_out,
                                                 &data_in);
          }
        catch (const std::exception& e)
          {
            std::cerr << "[heur] call point " << int(call_point)
                      << " aborted: " << e.what()
                      << " -- search continues without it\n";
          }
        catch (...)
          {
            std::cerr << "[heur] call point " << int(call_point)
                      << " aborted: unknown exception"
                      << " -- search continues without it\n";
          }
      }

      void
      KktReformulation::print_heuristics_summary() const
      {
        KktHeuristics(const_cast<KktReformulation&>(*this))
          .print_heuristics_summary();
      }

  } // namespace core
} // namespace beers
