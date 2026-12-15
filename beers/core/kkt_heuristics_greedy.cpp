// -----------------------------------------------------------------------------
/// @file
/// @brief  KktHeuristics bodies of the greedy completion driver (see
///         kkt_heuristics.h).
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
      bool
      KktHeuristics::greedy_compute_root(const HighsCallbackOutput* data_out)
      {
        HeuristicResults::HeurRunning live_mark(heur_.results, "Completion");
        // Runs on the async lane.  greedy_secs_ is lane-local until the
        // join (the caller reads it only through greedy_candidate, after
        // .get()); reset it here so an early bail-out cannot leave a STALE
        // time from a previous run for the join-side charge to re-bill.
        heur_.greedy.greedy_secs_ = Real(0);
        // For the heuristics report.  The main thread waits on this lane,
        // so the pass state the test reads stands still.
        heur_.greedy.run_had_point_ =
          heur_.facts.point_in_hand(data_out->mip_primal_bound);
        if (!heur_.greedy.engine)
          return false;
        if (Index(data_out->mip_solution.size()) < v_.data.num_primal_vars)
          return false;

        const Real ub = data_out->mip_primal_bound;
        const Real incumbent =
          (std::fabs(ub) < Real(1e30)) ? ub : Real(1e300);

        std::vector<Real> leader(v_.data.ul_num_primal_vars, Real(0));
        for (Index v = 0; v < v_.data.ul_num_primal_vars; ++v)
          leader[v] = data_out->mip_solution[v];
        // BUDGET.  The COMPLETION is UNCAPPED: bounded by the wall deadline
        // (and the effort left) and by nothing else.  It is one follower LP
        // at one seed, so it cannot expand to fill a budget -- and a follower
        // LP cut off mid-solve yields NOTHING, which is the entire mechanism
        // behind the no-primal instances (`follower status 8`, then
        // `greedy-root --`).  Truncating it does not save work, it destroys
        // the work already done.  Its cost still ACCRUES to heur_spent_ --
        // on the MAIN thread at the join (greedy_candidate), not here: this
        // function runs on the async lane, and heur_spent_ is main-writer
        // only (see the field's note in heuristic_budget.h).
        const Real cap = heur_.budget.heur_budget(
          heur_.budget.bnb_time_limit, Real(1), data_out);
        // Stop greedy the moment its point attains the root bound: the rule
        // the pass applies between heuristics, applied inside the one
        // heuristic that would otherwise keep sweeping to fill its budget.
        //
        // at_root_bound is a predicate on a candidate's objective and greedy
        // wants a THRESHOLD, which is why this is a separate expression --
        // but it is built from the same two constants, and deliberately NOT
        // from `rel * max(1, |lb|)`: that form grants an absolute 1e-4 below
        // |lb| = 1 which the solver does not, and it is the mistake
        // at_root_bound's own comment exists to warn about.
        //
        // NOT monotone in the old form's direction, despite an earlier claim
        // here that it "can only make greedy sweep longer".  At the defaults
        // it is identical for |lb| >= 1 and tighter below, but with
        // mip_rel_gap = 0 (prove exact optimality) the old threshold was lb
        // itself while this one is lb + mip_abs_gap, and whenever
        // mip_abs_gap > rel * |lb| this one is looser -- greedy then stops
        // EARLIER.  Sound either way, and that is the point of using the
        // solver's own two constants: a point inside them is one
        // computeNewUpperLimit would accept, so the sweep that stops is work
        // the solver was going to call finished.
        const Real target =
          (std::fabs(heur_.facts.root_dual_bound_) < Real(1e30))
            ? heur_.facts.root_dual_bound_
                + Real(std::max(heur_.options.opt_gap_tol()
                                  * std::fabs(double(heur_.facts.root_dual_bound_)),
                                heur_.options.abs_gap_tol()))
            : -std::numeric_limits<Real>::infinity();
        const auto t0 = std::chrono::steady_clock::now();
        // A throw out of run() used to unwind across the std::async and get
        // discarded by the caller's `catch (...) {}`, leaving greedy_secs_ at
        // its initial 0 -- so a hard exception printed EXACTLY like an honest
        // "ran, found nothing": `greedy-root -- 0.0000`.  That is what hid
        // the -inf seed bug on satellites2-40_0_100.  Catch it where the
        // timing lives, and say so on stderr.
        // Hard wall deadline for greedy's LPs: whatever the solver itself has
        // left.  `cap` is tick-denominated and HiGHS enforces against a wall
        // clock, so without this the LPs are never bounded by the real
        // remaining time (see BilevelGreedy::set_wall_deadline).
        heur_.greedy.engine->set_wall_deadline(
          heur_.budget.wall_left(data_out));
        heur_.greedy.engine->set_tick_budget(det_effort()
          ? double(cap) * det_ticks_per_sec() : 0.0);
        bool found = false;
        try
          {
            found = heur_.greedy.engine->run(leader, incumbent, cap, target);
          }
        catch (const std::exception& e)
          {
            std::cerr << "[greedy-root] aborted by exception: " << e.what()
                      << "\n";
            found = false;
          }
        heur_.greedy.greedy_secs_ = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
          {
            // The completion's budget line: what it was given, what it
            // booked, and where the work went (follower / HPR / dual LP).
            const auto& g = *heur_.greedy.engine;
            std::cerr << "[greedy-budget] cap=" << cap
                      << "s pool_left=" << heur_.budget.heur_pool_left()
                      << "s tick_limit=" << (det_effort()
                           ? double(cap) * det_ticks_per_sec() : 0.0)
                      << " ticks_used=" << g.ticks_used()
                      << " work=" << g.ticks_used() / det_ticks_per_sec()
                      << "s wall=" << heur_.greedy.greedy_secs_ << "s found="
                      << (found ? 1 : 0);
            static const char* const kName[3] = {"foll", "hpr", "dual"};
            for (int k = 0; k < 3; ++k)
              {
                const auto& t = g.tally(k);
                std::cerr << " " << kName[k] << "=" << t.solves << "/"
                          << t.iters << "it/" << t.ticks << "t/" << t.secs
                          << "s/ws" << t.work_stops << "/sp" << t.specialised;
              }
            std::cerr << "\n";
          }
        return found;
      }

      KktHeuristics::HeurCandidate
      KktHeuristics::greedy_candidate(bool found, const char* tag,
                        const char* row)
      {
        HeurCandidate c;
        c.tag = tag;
        c.producer = HeurCandidate::Producer::kGreedy;
        c.secs = heur_.greedy.greedy_secs_;
        // The lane's pool charge lands HERE: every lane join is followed by
        // exactly one greedy_candidate call on the main thread, so this is
        // once per run, after the future's synchronization, and it cannot
        // race the seed-pass rewind (greedy_compute_root resets greedy_secs_
        // on entry, so a bailed-out lane charges 0).
        c.effort = heur_.greedy.engine && heur_.greedy.greedy_secs_ > Real(0)
          ? Real(heur_.greedy.engine->ticks_used() / det_ticks_per_sec())
          : Real(0);
        heur_.budget.charge_heur_spent(det_effort() ? c.effort : c.secs);
        if (!heur_.greedy.engine)
          return c;
        const Real obj = found ? heur_.greedy.engine->best_obj() : Real(0);
        heur_.results.record_heur_result(
          {row, found, obj, heur_.greedy.greedy_secs_});
        // Heuristics report: uncapped, so a follower, HPR or dual LP that
        // stopped on the work limit stopped on the effort the whole
        // branch-and-bound budget had left, i.e. the deadline.
        {
          HeuristicResults::Stop stop = MipHeuristicTally::kOwn;
          for (int k = 0; k < 3; ++k)
            if (heur_.greedy.engine->tally(k).work_stops > 0)
              stop = MipHeuristicTally::kDeadline;
          // what was charged above, in its unit
          heur_.results.tally_run(row, det_effort() ? c.effort : c.secs,
                                  heur_.greedy.greedy_secs_, found, stop,
                                  heur_.greedy.run_had_point_,
                                  MipHeuristicTally::kRootPool);
        }
        // The completion's own accounting, on stderr.
        if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false) ||
            ::beers::util::beers_verbose())
          std::cerr << "[greedy-sel] totals: checked "
                    << heur_.greedy.engine->sel_checked() << ", violated "
                    << heur_.greedy.engine->sel_violated() << ", selected "
                    << heur_.greedy.engine->sel_ok() << ", fallback "
                    << heur_.greedy.engine->sel_fallback() << "\n";
        if (::beers::util::beers_env_on("BEERS_FC_DEBUG", false))
          std::cerr << "[greedy-root] seed="
                    << heur_.greedy.engine->completion_seed()
                    << " coupling_rows="
                    << heur_.greedy.engine->fc_num_elastic()
                    << " hpr=" << heur_.greedy.engine->hpr_secs()
                    << "s total=" << heur_.greedy.greedy_secs_ << "s\n";
        if (!found)
          return c;

        RealVector xy(heur_.greedy.engine->best_primal().begin(),
                       heur_.greedy.engine->best_primal().end());
        RealVector duals(heur_.greedy.engine->best_duals().begin(),
                          heur_.greedy.engine->best_duals().end());
        // NO SIGN GUESS.  This used to negate the whole dual vector and keep
        // whichever sign gave the smaller |strong-duality residual|.  That is
        // self-defeating three times over:
        //
        //  - it can only fire when the duals are NOT SD-consistent, i.e. on
        //    exactly the candidate the repair LP exists to rescue;
        //  - BilevelGreedy::extract_duals builds lambda >= 0 by construction
        //    (bound duals through max(0, +-rc), row duals as -y_H for the
        //    <=-normalised follower rows), so negating a vector with any
        //    strictly positive entry produces one that violates the KKT
        //    model's lambda >= 0 columns and is rejected at the
        //    user-solution gate;
        //  - the negation also undoes the C1.d aggregation extract_duals
        //    deliberately applied.
        //
        // Measured over 62 curated instances at TL 60 (50 greedy candidates):
        // the flip fired 0 times, and every one of the 50 dual vectors had a
        // strictly positive entry -- so the flipped vector would have been
        // inadmissible in all 50.  The guess was dead code carrying a live
        // hazard.  (backlog 4.3)
        c.found = true;
        c.obj   = obj;
        c.xy    = std::move(xy);
        c.duals = std::move(duals);
        return c;
      }

      KktHeuristics::HeurCandidate
      KktHeuristics::polish_candidate(const HeurCandidate& src,
                       const std::vector<HeurCandidate>& cands,
                       const HighsCallbackOutput* data_out,
                       const char* tag)
      {
        HeuristicResults::HeurRunning live_mark(heur_.results, "Polish");
        HeurCandidate pc;
        pc.tag = tag;
        pc.producer = HeurCandidate::Producer::kRound;
        if (!src.found)
          return pc;
        // The improvement bar only counts INTEGRAL candidates: a fractional
        // one (uninjectable, see candidate_integral) carries a relaxation-
        // grade objective that would block recording the feasible point its
        // own polish produces -- exactly the case where the polish lane is
        // most valuable.  With no integral candidate the bar is +inf and any
        // feasible polish is kept.
        // `src` counts toward the bar, and it is NOT yet in `cands`: the
        // caller polishes at the point of production and pushes afterwards.
        // Scanning only `cands` made the very first call see an empty vector
        // and return without polishing -- which silently dropped the primary
        // pass's polish entirely and cost opm2-z7-s2_0_100 its -11259.2248389.
        Real best_obj = injector_.candidate_integral(src) ? src.obj : Real(1e300);
        for (const auto& c : cands)
          if (c.found && c.producer != HeurCandidate::Producer::kUser
              && injector_.candidate_integral(c))
            best_obj = std::min(best_obj, c.obj);
        ensure_rounding();

        // 5 s.  The cap was cut to 2 s on 2026-09-18 to contain round-cand's
        // cost after round-relax was removed; that was the wrong axis and it
        // is reverted here together with the producer gate below.
        //
        // What the cut cost: opm2-z7-s2_0_100 is the ONE instance in 434
        // where this lane changes the reported answer, and it runs
        // 1.73 / 1.80 / 1.08 s at caps 5 / 2 / 1 -- reporting
        // -11259.2248389 at 5 s and 2 s but -11026.9913784 at 1 s, i.e. back
        // to greedy-root's raw point.  A global cap taxes the lane that WORKS
        // in order to shorten the lane that cannot, and leaves the shipped
        // value one sample point from the cliff.  The producer gate removes
        // the futile work instead, so the cap no longer has to.
        //
        // The 5 s are effort seconds of the clock the cap was sized on.
        // Since 2026-11-16 the polish LP (presolve off) also books its PRICE /
        // CHUZC / CHUZR scans, so the same solve books more work:
        // honest / old = 1.086, the median over the 189 root polish runs of
        // the 2026-11-16 root census (326 cells, p10 1.038, p90 1.150).  The
        // cap keeps its allowance at that one measured ratio.  At 5 x 1 the
        // scan term cut air04_0_100's polish 5 of 5 seeds (old work 4.66-4.98
        // of 5.0) and its root incumbent with it (docs/determinism.md, "Size
        // effort budgets from deterministic quantities only").
        constexpr Real kPolishScanRatio = Real(1.086);
        const Real cap =
          heur_.budget.heur_budget(Real(5) * kPolishScanRatio, Real(1),
                                   data_out);

        const auto t0 = std::chrono::steady_clock::now();
        // Heuristics report: the row, the point in hand at the start, and
        // the stop (its per-call cap, else its own end).
        const std::string row = std::string(tag).substr(1, std::strlen(tag) - 2);
        const bool had_point = heur_.facts.point_in_hand(data_out->mip_primal_bound);
        const auto polish_stop = [&](Real effort) {
          return effort >= cap ? MipHeuristicTally::kCap
                               : MipHeuristicTally::kOwn;
        };
        // the units its cap is in: effort, or wall seconds in wall mode
        const auto polish_units = [&] {
          return det_effort() ? pc.effort : pc.secs;
        };
        {
            const HeurCandidate& c = src;
            const RealVector vec = c.full.empty()
              ? injector_.assemble_kkt_solution(c.xy, c.duals)
              : c.full;
            // NEVER solve an aux Highs on the engine's thread: its
            // thread-local scheduler handle is the engine's j-thread
            // executor and a threads=1 instance errors against it
            // ("global scheduler has already been initialized").  A fresh
            // thread gets its own thread-local executor (this is also why
            // the greedy/rounding async lanes are safe).
            const Real wall_left = heur_.budget.wall_left(data_out);
            auto fut = std::async(std::launch::async,
              [&] {
                return heur_.rounding.engine->run(vec, cap, wall_left);
              });
            bool ok = false;
            try { ok = fut.get(); }
            catch (const std::exception&) {}
            if (round2_diff_on())
              std::cerr << "[round2-diff] phase=cand src=" << c.tag
                        << " in=" << vec_fingerprint(vec)
                        << " found=" << (ok ? 1 : 0)
                        << " obj=" << std::setprecision(17)
                        << double(ok ? heur_.rounding.engine->best_obj()
                                     : Real(1e300))
                        << " out="
                        << (ok ? vec_fingerprint(
                                   heur_.rounding.engine->best_full())
                               : 0ULL)
                        << " src_obj=" << double(c.obj) << "\n";
            if (!ok)
              {
                // Record the FAILURE too.  The loop form this replaced used
                // `continue` and fell through to the accounting below; an
                // early return here skipped pc.secs AND the heur_results_ row,
                // so the expensive failure -- cap spent, nothing found --
                // vanished from both channels.  Measured on co-100_0_100: a
                // greedy candidate produced, the polish run, and no
                // round-cand line in the table or the attribution.
                pc.effort = Real(heur_.rounding.engine->effort_used()
                                 / det_ticks_per_sec());
                pc.secs = std::chrono::duration<Real>(
                  std::chrono::steady_clock::now() - t0).count();
                heur_.results.record_heur_result(
                  {row, false, Real(0), pc.secs});
                heur_.results.tally_run(row, polish_units(), pc.secs, false,
                                        polish_stop(pc.effort), had_point,
                                        MipHeuristicTally::kNoAccount);
                return pc;
              }
            const Real obj = heur_.rounding.engine->best_obj();
            const Real tol =
              Real(1e-6) * std::max(Real(1), std::fabs(best_obj));
            // only worth keeping when it strictly improves on everything
            // already found (its source face optimum included)
            if (obj < best_obj - tol && obj < pc.obj)
              {
                pc.found = true;
                pc.obj = obj;
                pc.full = heur_.rounding.engine->best_full();
                // Also keep the split halves: PADM's seed consumer
                // (warmstart_1st) takes xy/duals, not `full`.
                injector_.split_kkt_solution(pc.full, pc.xy, pc.duals);
              }
          }
        pc.effort = Real(heur_.rounding.engine->effort_used()
                         / det_ticks_per_sec());
        pc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        heur_.results.record_heur_result(
          {row, pc.found, pc.found ? pc.obj : Real(0), pc.secs});
        heur_.results.tally_run(row, polish_units(), pc.secs, pc.found,
                                polish_stop(pc.effort), had_point,
                                MipHeuristicTally::kNoAccount);
        return pc;
      }

  } // namespace core
} // namespace beers
