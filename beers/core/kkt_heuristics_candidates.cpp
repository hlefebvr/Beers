// -----------------------------------------------------------------------------
/// @file
/// @brief  KktHeuristics bodies for heuristic candidates: the integrality
///         checks, try_candidate, inject_best and polish_candidate (see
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
      KktHeuristics::point_integral(const RealVector& v) const
      {
        const HighsLp& lp = v_.model.getLp();
        if (lp.integrality_.empty())
          return true;
        const Real tol = Real(1e-6);
        for (Index j = 0; j < Index(lp.integrality_.size()) &&
                          j < Index(v.size()); ++j)
          {
            if (lp.integrality_[j] == HighsVarType::kContinuous)
              continue;
            if (std::fabs(v[j] - std::round(v[j])) > tol)
              return false;
          }
        return true;
      }

      bool
      KktHeuristics::candidate_integral(const HeurCandidate& c) const
      {
        return point_integral(c.full.empty() ? c.xy : c.full);
      }

      bool
      KktHeuristics::try_candidate(HeurCandidate& c, HighsCallbackInput* data_in)
      {
        // A REJECTION is treated as final.  That is a POLICY, not a proven
        // property of the gate: repairAtFixedPrimal reuses a warm basis across
        // calls and its LP carries an iteration cap, so a re-ask could in
        // principle land on a different verdict (a kUnknown that resolves, or
        // the reverse).  Re-asking is not worth that -- it costs another
        // repair LP and, far more likely than not, repeats the same discard
        // report -- so the first answer stands.
        //
        // An ACCEPTANCE is re-offered every time, because the winner has to be
        // left ARMED and any candidate tried in between has disarmed the
        // buffer.  Re-offering the SAME point is cheap because the MIP side
        // caches its verdict keyed on the point -- but user_solution_cert_ is
        // a ONE-ENTRY cache, so that only holds while no OTHER candidate is
        // certified in between.  Interleaved candidates do evict it and do
        // re-solve the repair LP; inject_best's best-first order keeps that
        // rare rather than impossible.
        if (c.cert == HeurCandidate::Cert::kRejected)
          return false;
        // Name the lane BEFORE offering the point, so an accepted candidate
        // shows its own letter in the tree table's Src column instead of the
        // generic "X".  Root and node runs of a lane share a letter: the node
        // count in the same row already says which it was.
        if (c.producer == HeurCandidate::Producer::kUser)
          {
            // a user heuristic's own letter (HeuristicSchedule)
            data_in->user_solution_source = kSolutionSourceBilevelUser;
            data_in->user_solution_letter = c.letter;
          }
        else
          data_in->user_solution_source = HeuristicReport::source_for_tag(c.tag);
        bool accepted;
        if (!c.full.empty())
          accepted = data_in->trySolution(HighsInt(c.full.size()),
                                          c.full.data());
        else
          accepted = inject_padm_point(c.xy, c.duals, data_in, c.tag);
        c.cert = accepted ? HeurCandidate::Cert::kAccepted
                          : HeurCandidate::Cert::kRejected;
        return accepted;
      }

      void
      KktHeuristics::inject_best(std::vector<HeurCandidate>& cands,
                  HighsCallbackInput* data_in,
                  Real entry_bound)
      {
        // BEERS_HEUR_INJECT_DEBUG: who won the injection, and whether the win
        // CREATED the first feasible point or IMPROVED one that already
        // existed.  The distinction is not cosmetic -- both complementarity
        // probes are hard-gated on an incumbent existing, and `upper_limit`
        // only ever drops in addIncumbent, so a better incumbent is a
        // tighter cutoff and refutes strictly more pairs.  Any rule that
        // skips a producer therefore has to know which of the two it is
        // skipping.  stderr: stays out of the B&B log on stdout.
        const bool inj_dbg =
          ::beers::util::beers_env_on("BEERS_HEUR_INJECT_DEBUG", false);
        const bool had_point = std::fabs(entry_bound) < Real(1e30);
        // STABLE: on an exact tie the earlier producer is offered first, so
        // the "used" star is a fact about the run rather than about the sort
        // implementation.
        //
        // The motivating case turned out NOT to be a tie, and the check is
        // worth recording because the display hides it.  eil33-2_0_100 shows
        // round-cand and padm-root both as 817.2629 in the table, which looks
        // like PADM stealing credit for the polish's point.  At full
        // precision padm-root is 817.26287837555981 against round-cand's
        // 817.26287837556322 -- smaller by 3.4e-12, so it wins on merit.
        // Read objectives at 17 digits before concluding anything about ties
        // from this table.
        std::stable_sort(cands.begin(), cands.end(),
                  [](const HeurCandidate& a, const HeurCandidate& b)
                  { return a.obj < b.obj; });
        // User candidates not yet examined (the slot-end certification
        // stops at its first acceptance): at most kUserMaxCertifications of
        // them per injection, in case an accepted one's verdict flips.
        int user_unexamined = 0;
        for (HeurCandidate& c : cands)
          {
            if (!c.found)
              continue;
            if (!candidate_integral(c))
              continue;
            if (c.producer == HeurCandidate::Producer::kUser
                && c.cert == HeurCandidate::Cert::kUnknown
                && ++user_unexamined > kUserMaxCertifications)
              continue;
            if (try_candidate(c, data_in))
              {
                if (inj_dbg && had_point)
                  std::cerr << "[heur-inject] " << c.tag << " obj " << c.obj
                            << " IMPROVED entry-bound " << entry_bound
                            << " delta " << (entry_bound - c.obj) << "\n";
                else if (inj_dbg)
                  std::cerr << "[heur-inject] " << c.tag << " obj " << c.obj
                            << " CREATED (entry-bound inf)\n";
                // "[round-cand]" -> "round-cand" (table row name)
                heur_.results.injected_heur_ = c.tag;
                if (heur_.results.injected_heur_.size() >= 2 &&
                    heur_.results.injected_heur_.front() == '[' &&
                    heur_.results.injected_heur_.back() == ']')
                  heur_.results.injected_heur_ =
                    heur_.results.injected_heur_.substr(
                      1, heur_.results.injected_heur_.size() - 2);
                heur_.results.tally_accepted(heur_.results.injected_heur_,
                                             c.obj);
                return;
              }
          }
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
        Real best_obj = candidate_integral(src) ? src.obj : Real(1e300);
        for (const auto& c : cands)
          if (c.found && c.producer != HeurCandidate::Producer::kUser
              && candidate_integral(c))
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
              ? assemble_kkt_solution(c.xy, c.duals)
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
                split_kkt_solution(pc.full, pc.xy, pc.duals);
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
