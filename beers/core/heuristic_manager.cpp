// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line body of HeuristicManager::configure_root_engines (see
///         heuristic_manager.h).  The budget, the engine state and the
///         results table have their own files.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <set>

#include <beers/core/heuristic_manager.h>

#include <algorithm>
#include <cmath>

namespace beers::core
{
// Decide which root engines run, and under what gates, from the instance's
// own shape (the leader/follower coupling fraction) and the PADM options.
// Lives here rather than on the reformulation because every value it writes
// is this object's state; the reformulation only supplies the instance.
void
HeuristicManager::configure_root_engines(const InstanceData& data,
                                         const PadmRootOptions& opts,
                                         const FeatureControlFields& features)
      {
        // Greedy follower-response heuristic, peer of PADM, at every thread
        // count.  It runs FIRST, ahead of PADM: it targets large
        // pure-continuous LP-LP models where PADM does not complete a single
        // ADM alternation inside its cap (measured iters=0 on 28 of 31 such
        // instances, unchanged at 4x the cap) while greedy needs one
        // follower LP, and its point opens PADM warm-started with its
        // objective already cut off.
        //
        // Running it CONCURRENTLY with PADM instead was measured and is
        // gone: PADM then starts with no point in hand, so padm_run_root's
        // "no point exists yet" override hands it the whole remaining -t
        // budget (min_cap = bnb_time_left) without the greedy seed cut.  On
        // air04-0.1 at -j 4 that was 396 s of a 400 s limit in root PADM,
        // 31 tree nodes, time limit -- against 11.5 s with greedy first.
        // bilevel_greedy=off opts out.
        latches.greedy_enabled_ = features.bilevel_greedy;

        // ---- Coupling gate -------------------------------------------------
        // Greedy completes a fixed leader to the follower's response.  What
        // decides whether that completion can be UL feasible is not the
        // NUMBER of upper-level rows but how many of them contain LOWER-level
        // variables: a leader-only UL row is decided before the follower
        // responds and the bound-move sweep can steer it, while a coupling
        // row is only determined by the response, so the completion cannot
        // aim at it.  B is exactly the UL-rows x LL-vars block.
        //
        // Measured over 46 instances spanning 0..21340 UL rows, hits vs the
        // coupling fraction:
        //     frac == 0        25 hits / 28
        //     frac <= 0.091     2 hits / 2   (mushroom-best_50_50 0.046 ->
        //                                     Time limit -> Optimal;
        //                                     exp-1-500-5-5_50_50 0.091)
        //     frac >= 0.148     0 hits / 16
        // so the threshold sits in the gap between 0.091 and 0.148.  This is
        // NOT a count gate: mushroom-best_50_50 has 4290 UL rows and passes,
        // general30-20-10-20-20-10 has 20 and does not.  The whole
        // interdiction/OR family is coupling-free (the budget row is
        // leader-only), so greedy's design case is kept.
        //
        // SCOPE, 2026-09-18: ONE gate off this fraction.
        // coupling_max (0.10) disables greedy-root ENTIRELY above
        // the threshold.  Two other users of the fraction have been deleted:
        // the bound-move SWEEP it used to gate (measured worthless on 434),
        // and a second ORDER threshold at 0.15 that put the completion after
        // PADM.  The ordering was unreachable once this gate disabled greedy
        // at 0.10 -- greedy cannot be ordered after PADM above 0.15 if it is
        // off above 0.10 -- so the chain now has exactly one order:
        // completion, then PADM.  (Historical note, still worth knowing: the
        // two thresholds were briefly ONE number at 0.15, which silently
        // re-enabled the sweep on everything in (0.10, 0.15] -- two
        // behaviour changes on one knob, and a regression in that band
        // attributable to neither.)
        //
        // Why ordering and not disabling.  A high coupling fraction is
        // exactly the signal that an ARBITRARY follower completion cannot
        // satisfy the upper-level rows, so greedy's point is likely WEAK
        // there.  A weak point is not merely useless, it is expensive: it
        // takes the chain's opening slot, it draws down the soft pool, and
        // it flips the "no point exists yet" cap override that hands PADM
        // the whole remaining effort (kkt_heuristics.hpp, padm_run_root's
        // min_cap).  So greedy must not PRE-EMPT PADM here -- but it should
        // still get its shot afterwards, because when PADM comes back empty
        // greedy's point is the only one there is.
        //
        // MEASURED, 19 instances, both signs present:
        //   neos-933966_50_50 (coupling 0.2594, minimisation) greedy-first
        //     shipped 484405 against PADM's 12320 -- a 39x loss, mechanism
        //     confirmed: greedy's point collapsed padm-alt from 25.45 s
        //     (finding 12320) to 3.37 s (finding nothing).
        //   neos-934278_50_50 (coupling 0.2986) PADM finds nothing either
        //     way and greedy's 468435 is still accepted -- the first primal
        //     ever produced on that instance.
        // Reverting to "disable the completion above the threshold" would
        // recover the first and throw the second away.
        //
        // Ordering alone recovers 934278 but NOT 933966, and the reason
        // matters: greedy's PRIMARY pass still produces its point before
        // padm-alt is reached, so have_point() is already true there and
        // padm-alt's cap still collapses to 0.  The budget comes back from
        // the QUALITY gate (have_point, kkt_heuristics_root_pass.cpp), which
        // stops a 99.93%-gap point from counting as a point.  The two are
        // one change in two commits.
        //
        // The SWEEP keeps the gate as a DISABLE: its evidence is a COST
        // argument (2*|cand_| follower LPs per committed move against 0 hits
        // in 16 gated instances) and nothing about the completion's
        // tie-break makes a hill climb over rejected leaders cheaper.
        //
        // CAVEAT to revisit: in that sample every coupling-heavy model is a
        // _50_50 split, so predicate and split are confounded.
        {
          std::set<Index> coupling_rows;
          for (Count p = 0; p < data.B.num_nonzeros(); ++p)
            if (data.B.row(p) < Index(data.ul_num_primal_constraints))
              coupling_rows.insert(data.B.row(p));
          const Index ul_rows = Index(data.ul_num_primal_constraints);
          const Index ll_rows = Index(data.ll_num_primal_constraints);
          const Index total_rows = ul_rows + ll_rows;
          greedy.coupling_frac_ = total_rows > 0
            ? Real(coupling_rows.size()) / Real(total_rows) : Real(0);
          if (::beers::util::beers_env_on("BEERS_COUPLING_DIAG", false))
            std::cout << "[coupling] ul_rows=" << ul_rows
                      << " ul_rows_with_ll_vars=" << coupling_rows.size()
                      << " ll_rows=" << ll_rows
                      << " total=" << total_rows
                      << " coupling_frac=" << greedy.coupling_frac_ << "\n";
          // The SWEEP threshold: unchanged at 0.10, where the hit table put
          // it.  Raising it would hand the sweep back to instances whose
          // fraction lies in (0.10, 0.15], which no measurement asked for.
          constexpr Real coupling_max = Real(0.10);
          // The threshold above is where the bound-move SWEEP's hit table put
          // it.  The sweep itself is GONE -- measured on the full curated set
          // at 33 fires and 248.9 s, 95% of it on fires that improved
          // nothing, and its four improvements did not survive a re-run with
          // it disabled -- so `coupling_gated` now decides only whether
          // greedy runs AT ALL (see the completion gate below).
          const bool coupling_gated = greedy.coupling_frac_ > coupling_max;
          // The gate now stops the COMPLETION too, not just the sweep, and
          // that is a REVERT: before the follower-completion merge
          // `coupling > coupling_max` disabled greedy-root entirely.  The
          // merge quietly narrowed it to the sweep alone, and the 434
          // attribution sweep priced what that widening bought.  Above the
          // threshold, across 103 instances:
          //
          //     engine        tot_s   found   SURVIVED   surv&opt
          //     greedy-root  1007.2      81          1          0
          //     padm-root     284.6      87         75         35
          //     padm-alt       42.0      61         11          5
          //
          // greedy-root is the most expensive engine in the chain there and
          // its point survives ONCE, with no proven optimum -- PADM has
          // already produced something better by the time it runs.  1007.2 s
          // of the 1271.2 s greedy-root spends over the whole curated set is
          // in this bucket, concentrated in four instances that each burn
          // 170-254 s and find NOTHING (cuanza_50_50, jarama_50_50, ex9, ex10)
          // and in sing44/sing326 at 78.4 s and 66.8 s, likewise nothing.
          //
          // The one survival is `neos-934278_50_50` (coupling 0.2986), the
          // instance the merge was kept for.  Measured before deciding, at
          // -t 300: with greedy it reports 468435 against a dual of 259.5 --
          // a 99.94% gap on a TIME LIMIT solve -- and the incumbent then arms
          // a 15.1 s complementarity probe that moves the bound by zero.
          // With bilevel_greedy=off, PADM gets the freed budget, runs four passes,
          // and finds nothing: primal inf, SAME dual 259.5, 138 vs 136 nodes.
          // So what the gate costs is one worthless-but-feasible point on an
          // instance that times out either way.
          //
          // This gate made the old ORDER threshold (0.15, which put the
          // completion after PADM) unreachable -- greedy cannot be ordered
          // after PADM above 0.15 if it is off above 0.10 -- and that path
          // has since been DELETED.  The chain has one order: completion,
          // then PADM.
          const bool completion_gated =
            coupling_gated && latches.greedy_enabled_;
          if (completion_gated)
            {
              if (opts.root && ::beers::util::beers_verbose())
                std::cout << "[greedy-root] disabled: " << greedy.coupling_frac_
                          << " of all rows are upper-level rows containing "
                             "lower-level variables (> " << coupling_max
                          << ")\n";
              latches.greedy_enabled_ = false;
            }
        }

        // LP-point rounding (side-fix + polish), the cheapest peer: one
        // warm LP per root point.  bilevel_rounding=off opts out.
        latches.rounding_enabled_ = features.bilevel_rounding;
        // The two rounding lanes did OPPOSITE jobs and the 434 attribution
        // sweep separated them cleanly.  Only ONE is left:
        //
        //   round-relax  PRODUCER: rounded the relaxation point.  326 runs,
        //                324.3 s, 239 of them found nothing, 48 produced a
        //                point WORSE than what was in hand, and it was the
        //                best heuristic point exactly TWICE.  Both survivals
        //                were re-run with rounding off and neither changed an
        //                outcome.  DELETED.
        //
        //   round-cand   IMPROVER: re-optimises the leader objective over
        //                each found candidate's own complementarity pattern.
        //                45.4 s, and it STAYS ON -- see the polish asymmetry
        //                at its call site.
        // The node re-fires of the rounding polish were retired after the
        // 2026-07-30 node-heuristic sweep.
      }

bool
HeuristicManager::point_in_hand(Real primal_bound) const
{
  if (results.pass_has_point_)
    return results.pass_has_point_();
  return heuristicPointInHand(double(primal_bound), double(root_dual_bound_));
}

} // namespace beers::core
