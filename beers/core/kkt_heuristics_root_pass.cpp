// -----------------------------------------------------------------------------
/// @file
/// @brief  RootHeuristicPass bodies -- one root heuristic round -- and
///         KktHeuristics::run_root_heuristic_pass, which runs it (see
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
      // ---------------------------------------------------------------------
      // RootHeuristicPass -- ONE heuristic round (see kkt_heuristics.h).
      //
      // Nothing here is new behaviour: these are the bodies the single
      // 892-line root_portfolio_pass held as fifteen capture-all lambdas
      // over ten mutable locals, with the locals now members and the
      // lambdas now methods, in the same order, under the same gates.
      // ---------------------------------------------------------------------

      const RootHeuristicPass::LaneDef RootHeuristicPass::lane_defs_[2] = {
        {true,  false, "[padm-dual-first]",  "padm-dual-first"},
        {false, true,  "[padm-scale-aware]", "padm-scale-aware"},
      };

      RootHeuristicPass::RootHeuristicPass(KktHeuristics& h,
                                           HeuristicManager& m,
                                           const KktView& v,
                                           const HighsCallbackOutput* data_out,
                                           HighsCallbackInput* data_in,
                                           unsigned user_bits)
        : h_(h), m_(m), v_(v), model_(v.model), data_out_(data_out),
          data_in_(data_in),
          rpc_(root_primal_config()),
          entry_primal_bound_(data_out->mip_primal_bound),
          padm_nopoint_cap_(rpc_.padm_nopoint_cap),
          user_bits_(user_bits),
          user_cp_(user_bits == unsigned(HeuristicCallPoint::kRootDone)
                     ? HeuristicCallPoint::kRootDone
                     : HeuristicCallPoint::kRoot)
      {}

      // ---- the round -------------------------------------------------------

      void
      RootHeuristicPass::run()
      {
        h_.report_.stratcut_diag("root", data_out_);
        m_.results.clear_heur_results();
        // The pass runs for tens of seconds on hard roots and its table can
        // only print once every engine is back (the injected row's star is
        // decided last).  On a terminal the Heuristics row is live meanwhile:
        // engines running, rows in, best objective so far.  Stopped before
        // the injection, whose incumbent can start a probe with a row of its
        // own.
        ::beers::util::LiveRow live_row(
          "Heuristics", [this] { return m_.results.heur_progress_text(); });
        // The engines' "point in hand at the start" for the heuristics
        // report is this pass's have_point(), for the pass's lifetime.
        struct PointInHand
        {
          HeuristicFacts& f;
          ~PointInHand() { f.pass_has_point_ = nullptr; }
        } point_in_hand{m_.facts};
        m_.facts.pass_has_point_ = [this] { return have_point(); };
        note_entry_state();
        // Options::builtin_root_heuristics(false): no built-in engine runs
        // and none is built -- the round is the user heuristics' slots.
        const bool builtin = m_.latches.builtin_root_;
        // The leader-lifted root point, the second seed of the completion,
        // the DVS root-LP runs and PADM (HeuristicFacts::leader_lift).  Null
        // on a model without twins, and whenever the lift moves nothing.
        {
          RealVector lifted;
          if (builtin && !stopped_at_bound_
              && m_.facts.leader_lift(v_, m_.options,
                                      data_out_->mip_solution, lifted))
            {
              lifted_.reset(new HighsCallbackOutput(*data_out_));
              lifted_->mip_solution.swap(lifted);
              lifted_->mip_solution_alt.clear();
            }
        }
        if (builtin)
          start_padm_lanes();

        // USER HEURISTICS, kFirst slot: ahead of every built-in engine.
        // Their own caps, never the pool -- so the check after them can
        // only latch on the wall deadline (or on a pool the round entered
        // with already spent), exactly the stop the next engine would
        // have taken anyway.  No registered kFirst entry: not reached.
        if (run_user_slot(RootSlot::kFirst) && builtin)
          budget_check();

        if (builtin)
          {
            // Greedy first: complete the root LP leader point to the
            // follower's rational response BEFORE PADM starts, so PADM
            // opens warm-started at a bilevel feasible point with its
            // objective already cut off, instead of cold at the LP vertex.
            //
            // ...unless the coupling gate says otherwise.  On a coupling-heavy
            // model an arbitrary completion probably cannot satisfy the
            // upper-level rows, and a weak point taken FIRST costs PADM both
            // the opening slot and the "no point exists yet" cap override
            // below -- so there PADM opens and greedy runs after it
            // (see the coupling gate in
            // kkt_reformulation.hpp for the two measured instances).  The two
            // engines are the same in either order; only the order changes.
            m_.greedy.seed.have_greedy_seed_ = false;
            // Pool state at the start of the SEED-DEPENDENT block, so a
            // second seed pass (below) can be handed exactly the budget
            // the first one saw instead of the first one's leftovers --
            // otherwise the alternate pass's budget would depend on how
            // long the primary happened to take.
            heur_spent_before_seed_pass_ = m_.budget.heur_spent_;

            // ORDER: completion, then PADM.  There is no longer a second
            // order to choose between -- the coupling gate disables greedy
            // entirely above its threshold, so a greedy that RUNS is always a
            // greedy below the threshold, and the PADM-first arm was
            // unreachable at any default.  See the gate in
            // kkt_reformulation.hpp.
            run_greedy(data_out_, "[greedy-root]", "greedy-root",
                       "[round-cand]", lifted_.get());
            stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
            stop_lanes_at_bound();
            // FIRST between-engine check: the completion (and its polish) are
            // through.  Over budget with a point -> the chain is done and the
            // tree gets the rest.  Over budget with nothing -> PADM still runs.
            budget_check();
            run_dvs_lane();
            stop_lanes_at_bound();
            // The lane sits between the check above and PADM, so re-take the
            // WALL half of it (only): PADM must not start once the lane has
            // spent the -t deadline.  The pool half is deliberately not
            // re-evaluated here -- a lane point must not newly stop PADM.
            if (dvs_rootlp_ran_ && !stop_ && wall_left_now() <= Real(0))
              stop_ = true;
            // whether the run from the root point starts on the no-point
            // allowance, which the run from the lifted point then shares
            padm_root_min_cap_ = padm_min_cap();
            run_padm(data_out_, "[padm-root]", "padm-root");
            run_padm_lifted();
            // SECOND between-engine check: PADM is through.
            budget_check();

            run_alt_seed_pass();

            budget_check();
          }

        // USER HEURISTICS, kLast slot: after the alternate-seed pass and
        // its check, before the lanes join.  The pool latch above does not
        // suppress them -- only the bound and the wall deadline do.
        run_user_slot(RootSlot::kLast);

        if (builtin)
          {
            stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();

            stop_lanes_at_bound();

            join_padm_lanes();
          }
        if (builtin)
          run_dvs_seeded();
        note_pass_found();
        live_row.stop();
        publish();
      }

      // User heuristics of one root slot.  Registration order; each one on
      // its own per-call cap -- nothing is charged to heur_spent_, and
      // stop_ (the pool latch) is deliberately NOT consulted: the user
      // heuristics are skipped only once the round is at the root bound or
      // the -t wall deadline has passed.
      bool
      RootHeuristicPass::run_user_slot(RootSlot slot)
      {
        if (m_.user.heuristics.empty())
          return false;
        bool ran = false;
        for (UserHeuristicState::UserHeuristic& u : m_.user.heuristics)
          {
            if (u.disabled || (u.sched.call_points & user_bits_) == 0
                || u.sched.root_slot != slot)
              continue;
            if (stopped_at_bound_ || wall_left_now() <= Real(0))
              {
                if (::beers::util::beers_verbose())
                  std::cerr << "[user-heur] " << u.name << " skipped: "
                            << (stopped_at_bound_ ? "root bound attained"
                                                  : "no wall time left")
                            << "\n";
                continue;
              }
            // The defensive late first pass takes both bits: report the one
            // this entry registered for (kRoot when it has both).
            const HeuristicCallPoint cp =
              (user_bits_ & unsigned(HeuristicCallPoint::kRoot))
                && (user_bits_ & unsigned(HeuristicCallPoint::kRootDone))
              ? ((u.sched.call_points & unsigned(HeuristicCallPoint::kRoot))
                   ? HeuristicCallPoint::kRoot
                   : HeuristicCallPoint::kRootDone)
              : user_cp_;
            const std::size_t n0 = cands_.size();
            const UserHeuristicHost::UserRunResult res =
              h_.user_.run_user_heuristic(u, cp, data_out_, data_in_, &cands_);
            ran = ran || res.ran;
            // A user point at the root bound ends the round like any other
            // (the stop rules see user candidates; only the SEEDS do not).
            if (cands_.size() > n0)
              stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
          }
        if (ran)
          stop_lanes_at_bound();
        return ran;
      }

      // ---- the round's entry facts -----------------------------------------

      void
      RootHeuristicPass::note_entry_state()
      {
        // The root DUAL bound published with this call is valid whenever
        // it fires -- at kFirstRootLp it is the plain root LP bound (cuts
        // may still lift it, but can never invalidate it).  So a heuristic
        // point that attains it is already optimal: the tree closes at
        // node 0 and every further root heuristic is pure wall clock.
        // Measured on ex9_0_100:
        // greedy-root hits the root bound 81 at 15s, after which PADM
        // spends 58s and rounding 5s producing nothing.
        //
        // The bar is the solver's OWN gap tolerance, so this only skips
        // work the solver was going to declare finished anyway; it never
        // decides optimality itself (the tree still proves it) and never
        // suppresses a heuristic that could still improve the incumbent.
        m_.facts.root_dual_bound_ = data_out_->mip_dual_bound;
        // bilevel_root_dual_overlay (default ON): the MIP side ran the lambda
        // overlay on the root LP point before this callback, and the tree
        // may already hold an incumbent at the root bound -- then the whole
        // portfolio is pure cost (the tree closes at the root).
        stopped_at_bound_ = m_.options.features.bilevel_root_dual_overlay
          && m_.facts.at_root_bound(double(data_out_->mip_primal_bound),
                                   m_.options);
        if (stopped_at_bound_ && ::beers::core::root_primal_log())
          std::fprintf(stderr, "[root-stack] skip-at-bound incumbent=%.10g "
                       "bound=%.10g: root portfolio skipped\n",
                       double(data_out_->mip_primal_bound),
                       double(m_.facts.root_dual_bound_));

        // The SOFT budget for the whole consecutive chain (see
        // HeuristicBudget::heur_pool_size).  A fraction of the user's time
        // limit, not a multiple of the root work: the budget exists to
        // protect the TREE, and how hard the root LP was says nothing about
        // how much of the limit the tree needs.
        m_.budget.heur_spent_ = Real(0);
        m_.budget.heur_pool_ = m_.budget.heur_pool_size();
      }

      //
      // The candidate has to be one the solver will actually TAKE, not
      // merely one that reports a good objective.  Attaining the bound
      // is checked first because it is free; the point is then put to
      // the MIP side's own acceptance gate (try_candidate ->
      // trySolution), which both answers the question and arms the
      // point.  Skipping the remaining heuristics for a candidate that
      // is afterwards discarded abandons the search for nothing --
      // observed on atlanta-ip_0_100, where "root bound attained" was
      // printed immediately before the rejection warning for that very
      // point.  With no certifier installed the verdict is unavailable
      // and the short-circuit simply does not fire.
      bool
      RootHeuristicPass::heur_proves_optimal()
      {
        if (!(std::fabs(m_.facts.root_dual_bound_) < Real(1e30)))
          return false;   // no usable bound: never short-circuit
        // at_root_bound IS the solver's own stop (mip_rel_gap against |obj|,
        // floored by mip_abs_gap).  This used to test
        // `opt_gap_tol_ * max(1, |obj|)` instead -- the very form
        // at_root_bound's comment argues against, because below |obj| = 1 it
        // is an absolute 1e-4 the solver does not grant.  On such a root it
        // latched stopped_at_bound_ and skipped the remaining engines on a
        // bound the tree still had to close, contradicting this function's
        // own claim to "only skip work the solver was going to declare
        // finished anyway".
        for (HeurCandidate& c : cands_)
          if (in_hand(c) && h_.injector_.candidate_integral(c)
              && m_.facts.at_root_bound(c.obj, m_.options)
              && h_.injector_.try_candidate(c, data_in_))
            return true;
        return false;
      }

      // A point the round may DECIDE on: every built-in candidate that was
      // produced, but a user candidate only once the gate accepted it
      // (run_user_heuristic certifies them when the call ends).
      bool
      RootHeuristicPass::in_hand(const HeurCandidate& c)
      {
        return c.found && (c.producer != HeurCandidate::Producer::kUser
                           || c.cert == HeurCandidate::Cert::kAccepted);
      }

      // --- the between-engine stop --------------------------------------
      // Checked BETWEEN engines, never inside one.  Truncating an engine
      // mid-run is what makes a budget waste work (a half-finished follower
      // LP yields nothing at all), so the chain either lets an engine
      // finish or does not start it.
      //
      // The old check was `heur_pool_left() <= 0` with NO point condition,
      // which is the wrong half: it quit the chain empty-handed exactly
      // where the remaining engines were the only thing that could still
      // produce a primal.  The condition is a CONJUNCTION -- over budget
      // AND holding a point.
      //
      // ...but "holding a point" was EXISTENCE-aware and not QUALITY-aware,
      // and that is the other wrong half.  MEASURED on neos-933966_50_50:
      // greedy's completion produced a point whose relative gap to the root
      // dual bound was 99.93%, and on the strength of that the chain both
      // latched its stop and denied PADM the "no point yet" cap override --
      // padm-alt fell from 25.45 s (finding 12320) to 3.37 s (finding
      // nothing) and the 99.93%-gap point shipped.  A point that bad is not
      // a reason to stop searching; it is barely better than no point.
      //
      // So the predicate is "holding a point GOOD ENOUGH to stop on":
      //
      //     gap = (best - root_dual_bound) / max(1, |best|)
      //
      // with `best` the smallest objective in hand (the tree's incumbent
      // and every found candidate; the KKT MIP is a minimisation, which is
      // the same sense inject_best sorts in) and the bound the root dual
      // bound this callback published.  Denominator `max(1, |best|)` --
      // absolute below 1, relative above -- guards `best == 0` and errs
      // toward the OLD answer (a smaller gap is more likely to count as
      // good enough).  Deliberately NOT the solver's gap: this is a
      // "is the point in hand worth stopping the pass for" bar, not a
      // claim about optimality, so at_root_bound (which rejects the
      // max(1, ...) form for that purpose) is the wrong tool here.
      //
      // One case cannot be judged and therefore keeps the old answer,
      // "good enough": no usable root dual bound.  `best` itself is never
      // inf here -- the existence test comes first.  The bar kHeuristicPointGap
      // = 0.50 was measured and isolated on 19 instances.

      RootHeuristicPass::Real
      RootHeuristicPass::best_point_obj(bool with_user) const
      {
        Real best = Real(1e300);
        if (std::fabs(data_out_->mip_primal_bound) < Real(1e30))
          best = Real(data_out_->mip_primal_bound);  // the tree's incumbent
        for (const HeurCandidate& c : cands_)
          if (in_hand(c) && c.obj < best
              && (with_user || c.producer != HeurCandidate::Producer::kUser))
            best = c.obj;
        return best;
      }

      bool
      RootHeuristicPass::have_point() const
      {
        // no point at all: false; no bound (quality unjudgeable): true;
        // else the gap test (MipHeuristicHook.h, heuristicPointInHand)
        return heuristicPointInHand(double(best_point_obj()),
                                    double(m_.facts.root_dual_bound_));
      }

      // Is this candidate worth SEEDING from?  See the seed sites.
      bool
      RootHeuristicPass::seed_improves(Real obj) const
      {
        // User candidates are NOT in the bar: they never seed PADM, so
        // greedy must seed it exactly as it would without registrations.
        const Real bar = best_point_obj(/*with_user=*/false);
        return obj < bar - Real(1e-6) * std::max(Real(1), std::fabs(bar));
      }

      // The one stop that does NOT wait for a point: the user's wall
      // deadline.  data_out->running_time is the reading at callback ENTRY
      // and the chain can run for minutes after that, so the live wall has
      // to be reconstructed here.
      //
      // Every engine cap goes through heur_budget, which FLOORS at 1 s --
      // so with the time already gone each remaining engine still starts,
      // with a 1 s allowance it cannot honour.  MEASURED on
      // neos-5049753-cuanza_0_100 (-t 300, 642674 columns, no point exists
      // at any budget): the completion runs to the deadline, padm-root then
      // starts on a 1 s wall cap and takes 17.89 s inside one block LP,
      // and the solve reports 318.65 s.  Not starting an engine whose whole
      // allowance is already spent is not truncation -- it is the same
      // between-engine decision, made against the deadline instead of
      // against the soft pool.
      // Forwards to the ONE definition (HeuristicBudget::wall_left,
      // anchored at note_callback_entry).  This used to be the only live
      // wall read in the chain; the other three sites read the stale
      // snapshot.
      RootHeuristicPass::Real
      RootHeuristicPass::wall_left_now() const
      {
        return m_.budget.wall_left(data_out_);
      }

      void
      RootHeuristicPass::budget_check()
      {
        if (stop_)
          return;
        if (wall_left_now() <= Real(0))
          {
            stop_ = true;   // the time is up; a point cannot buy more
            return;
          }
        if (!(m_.budget.heur_pool_ > Real(0)))
          return;                      // no pool: no stop
        if (m_.budget.heur_spent_ < m_.budget.heur_pool_)
          return;                      // still inside the budget
        if (!have_point())
          return;                      // a point outranks the budget
        stop_ = true;
        return;
      }

      RootHeuristicPass::StopReason
      RootHeuristicPass::stop_reason() const
      {
        if (stopped_at_bound_)
          return StopReason::kAtBound;
        if (stop_)
          return StopReason::kBudget;
        return StopReason::kNone;
      }

      // ---- PADM twin lanes (bilevel_padm_lanes) ----------------------------
      // At -j >= 2, cold PADM runs start HERE, beside the serial chain
      // below, each on its own instance from the published root LP point
      // (never the alternate seed): "dual first" seeds the root DUALS, so
      // the alternation opens on the primal block; "scale-aware" seeds the
      // primal and opens at the scale-aware penalty.  The first at
      // -j >= 2, both at -j >= 3.  The chain is lane 0: the lanes never
      // write its state, and its engines and their order are unchanged
      // (what the lanes can still move is listed in the design record).
      // The lanes join after the chain's seeded DVS and are appended
      // to `cands` after the chain's candidates, in this fixed order, so
      // inject_best's stable sort hands an objective tie to the chain,
      // then to the first lane.  Budget: the pass-entry soft pool (plus
      // the wall clamp), and NEVER charged to heur_spent_ -- the sepa
      // lane's `heur_pool_left() <= 0` gate reads it.
      //
      // bilevel_padm_lanes (default on) runs them on spare threads only.
      // The test hook BEERS_TEST_PADM_LANES_SEQUENTIAL=1 runs the same two
      // runs with the same budgets one after the other on the pass's
      // timeline after the alternate pass, at any -j (ctest
      // beers_deterministic_backend); it is no feature control.
      // (design record: docs/heuristics.md, "PADM twin lanes (2026-09-29)")
      void
      RootHeuristicPass::start_padm_lanes()
      {
        const bool lanes_on = m_.options.features.bilevel_padm_lanes;
        lanes_had_point_ = have_point();
        lanes_seq_ = lanes_on && ::beers::util::beers_env_on(
                                     "BEERS_TEST_PADM_LANES_SEQUENTIAL", false);
        const int host_threads = int(m_.options.padm_root.threads);
        n_lanes_ = 0;
        if (lanes_seq_)
          n_lanes_ = 2;
        else if (lanes_on)
          n_lanes_ = host_threads >= 3 ? 2 : (host_threads >= 2 ? 1 : 0);
        if (n_lanes_ > 0)
          {
            // Each lane instance is a full InstanceData copy plus two HiGHS
            // models, so a model above the nnz gate gets none (memory gate).
            constexpr double max_nnz = 5e6;
            const double nnz = double(model_.getLp().a_matrix_.numNz());
            std::string skip;
            if (!m_.options.padm_root.root)
              skip = "PADM off";
            else if (stopped_at_bound_)
              skip = "incumbent at the root bound";
            else if (Dimension(data_out_->mip_solution.size())
                     != ::beers::util::hgs_num_vars(model_))
              skip = "no root point";
            else if (nnz > max_nnz)
              {
                std::ostringstream os;
                os << "KKT model nnz " << std::setprecision(10) << nnz
                   << " > lane limit " << max_nnz;
                skip = os.str();
              }
            else if (wall_left_now() <= Real(0))
              skip = "no wall time left";
            if (!skip.empty())
              {
                n_lanes_ = 0;
                if (::beers::util::beers_verbose())
                  std::cerr << "[padm-lanes] skipped: " << skip << "\n";
              }
          }
        if (n_lanes_ > 0)
          {
            lanes_.root_point = data_out_->mip_solution;
            lanes_.build = h_.padm_.padm_build_inputs();
            for (int k = 0; k < n_lanes_; ++k)
              lanes_.specs.push_back(h_.padm_.padm_lane_spec(
                data_out_, lane_defs_[k].seed_duals, lane_defs_[k].scale_aware,
                lane_defs_[k].tag, &lanes_.stop, lanes_.root_point,
                lanes_.build));
            if (!lanes_seq_)
              {
                for (int k = 0; k < n_lanes_; ++k)
                  {
                    const PadmLaneSpec* sp = &lanes_.specs[k];
                    // a thread that cannot start is a lane that did not run
                    try
                      {
                        lanes_.fut[k] = std::async(std::launch::async,
                          [this, sp] { return h_.padm_.padm_run_lane(*sp); });
                      }
                    catch (const std::exception&) {}
                  }
              }
          }
      }

      // The chain attained the root bound: nothing a lane finds can beat
      // it, so stop them (PadmReformulation::set_stop_flag -- they stop at
      // the next simplex iteration of a block LP).
      void
      RootHeuristicPass::stop_lanes_at_bound()
      {
        if (stopped_at_bound_)
          lanes_.stop.store(true);
      }

      // The polish is the only chain member that can sit OUTSIDE the soft
      // budget.  It is an IMPROVER -- it can only match or beat the
      // candidate it polishes -- so suppressing it is the hardest half
      // of a blanket stop to justify, and the knob ships OFF.
      // (This comment previously described the lane as sitting AFTER the
      // final budget_check(); the polish now runs FIRST, ahead of
      // PADM.)
      // POLISH SITS WITH GREEDY, AHEAD OF PADM.
      //
      // round-cand only ever improves greedy points (331 of 461; 0 of
      // 384 PADM candidates, ever -- PADM's primal block already
      // optimises the leader objective over its own pattern), so its
      // natural place is next to its only producer rather than at the
      // end of the chain.
      //
      // Running it here, not after PADM, is a DELIBERATE behaviour
      // change and not merely a tidy-up: the polished point is now what
      // PADM sees.  Two consequences, both wanted:
      //   * PADM runs in objective-cut improvement mode, so a better
      //     incumbent is a tighter cut.  On 33 of 130 instances the
      //     polished greedy point already beats padm-root outright.
      //   * a polished point has a SMALLER gap to the root dual bound,
      //     so have_point() is likelier to hold, and min_cap then hands
      //     PADM the pool LEFTOVERS instead of the whole remaining
      //     budget.  Intended: if greedy + polish is already good enough,
      //     PADM gets less effort.  Greedy only runs at coupling <= 0.10,
      //     so this cannot fire on the coupling-heavy models where PADM is
      //     the only producer.
      //
      //     PRECISELY, because the loose phrasing is misleading: PADM is
      //     never SKIPPED by have_point().  run_padm returns early
      //     only on stopped_at_bound_ || stop_, and stop_ needs
      //     heur_spent_ >= heur_pool_ AND have_point() -- while the polish
      //     does not charge heur_spent_.  So the polish can flip have_point() without ever
      //     contributing to the over-budget half: its only reachable
      //     effect is to SHRINK PADM's cap via min_cap, never to stop the
      //     chain.
      // Polish the greedy candidate we just produced, before PADM sees
      // it.  One call per candidate, at the point of production.
      // GUARD BLOCK.  This wrapper replaced `run_polish`, and the first
      // version of it inherited only two of that lambda's SIX
      // responsibilities -- call the polish, push the result -- silently
      // dropping four that each had a comment saying why they were there.
      // All four were live at the defaults:
      //
      //   bilevel_rounding=off stopped disabling the root polish entirely (a
      //     shipped, documented configuration, set by the six ctg-paper-*
      //     all-heuristics-off baselines, which were then running a
      //     polish LP per greedy candidate);
      //   stopped_at_bound stopped suppressing it, so a candidate already
      //     sitting ON the root bound -- ex9_0_100's 81, greedy's own win
      //     case -- got a full-cap polish it cannot improve;
      //   budget_check() was never called, so BEERS_HEUR_ROUND_BUDGETED
      //     lost its suppression arm while its row still documented one;
      //   and the cost accrual moved under `if (pol.found)`, so a polish
      //     that burned its whole cap and found NOTHING charged zero --
      //     the budget instrument going blind to exactly the spend it
      //     exists to catch.
      // The last two served the budgeted-polish arm, since removed with
      // its environment variable: the polish now runs outside the budget.
      //
      // The producer test uses HeurCandidate::Producer, not the display
      // tag.  That is what the enum is for, and it keeps the four call
      // sites from having to agree on a string.
      void
      RootHeuristicPass::polish_and_push(HeurCandidate&& c, const char* tag)
      {
        // PUSH FIRST.  Every predicate below reads `cands`, and the
        // candidate being judged has to be IN it.
        //
        // The previous version tested before pushing and hoisted
        // `stopped_at_bound = heur_proves_optimal()` above the call to
        // keep the flag fresh.  Fresh it was; meaningful it was not --
        // heur_proves_optimal() iterates `cands`, which on the primary
        // pass is EMPTY at that point, so the call returned false
        // unconditionally and the !stopped_at_bound term was dead on the
        // pass it was added for.  Measured on ex9_0_100, the instance the
        // guard names: greedy-root produced 81 = the root bound, and the
        // polish still ran 5.12 s on it -- more than twice greedy's own
        // 2.40 s -- before "(root bound 81 attained)" printed.
        //
        // The lesson is not about ordering.  Placing a guard by POSITION
        // ("before the reader") answers a control-flow question; what
        // matters is whether the STATE it reads is populated.  Moving it
        // earlier made it strictly more likely to be wrong, because
        // `cands` is emptiest at the start.
        const bool is_greedy =
          c.found && c.producer == HeurCandidate::Producer::kGreedy;
        cands_.push_back(std::move(c));
        if (!m_.latches.rounding_enabled_ || !is_greedy)
          return;
        // Now that the candidate is in `cands`, both predicates mean
        // something.  Nothing to free once it already sits on the root
        // bound.
        stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
        if (stopped_at_bound_)
          return;
        // Outside the between-engine budget: the polish is an improver
        // (its candidate is feasible for the region it re-solves), so it
        // neither stops at the budget nor charges heur_spent_.
        HeurCandidate pol =
          h_.greedy_.polish_candidate(cands_.back(), cands_, data_out_, tag);
        if (pol.found)
          {
            cands_.push_back(std::move(pol));
            stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
          }
      }

      // ---- the engines -----------------------------------------------------

      RootHeuristicPass::HeurCandidate
      RootHeuristicPass::complete_from(const HighsCallbackOutput* seed,
                                       const char* tag, const char* row)
      {
        // own thread: an aux solve on the engine thread hits the
        // thread-local scheduler mismatch (see polish_candidate)
        auto sfut = std::async(std::launch::async,
          [this, seed]
          { return h_.greedy_.greedy_compute_root(seed); });
        bool gfound = false;
        try { gfound = sfut.get(); }
        catch (const std::exception&) { gfound = false; }
        return h_.greedy_.greedy_candidate(gfound, tag, row);
      }

      void
      RootHeuristicPass::hand_greedy_seed(const HeurCandidate& gc)
      {
        // `found` means A POINT WAS PRODUCED (B9), so it can be a
        // DOMINATED point.  Right for attribution and right for
        // round-cand -- a dominated point is exactly what the polish
        // turns into a winning one -- but the SEED has three consumers
        // that must not take a worse point than what is in hand: PADM's
        // objective cut (add_or_update_objective_cut REPLACES the rhs, so
        // a dominated seed LOOSENS it between padm-root and padm-alt),
        // the pass best PADM cuts below, and warmstart_1st.
        //
        // The bar is best_point_obj(), NOT data_out->mip_primal_bound.
        // At the root pass the MIP bound is inf, so a bar built from it
        // degenerates to "any real objective passes" -- a guard in name
        // only, which is exactly what the first attempt at this shipped.
        // best_point_obj() takes the min over the MIP incumbent AND every
        // candidate already in `cands`, and this candidate has not been
        // pushed yet, so it reads as "best in hand, excluding me".
        if (gc.found && seed_improves(gc.obj))
          {
            m_.greedy.seed.have_greedy_seed_   = true;
            m_.greedy.seed.greedy_seed_obj_    = gc.obj;
            m_.greedy.seed.greedy_seed_xy_     = gc.xy;
            m_.greedy.seed.greedy_seed_duals_  = gc.duals;
          }
      }

      void
      RootHeuristicPass::run_greedy(const HighsCallbackOutput* seed,
                                    const char* tag, const char* row,
                                    const char* polish_tag,
                                    const HighsCallbackOutput* lifted)
      {
        // stopped_at_bound_ as well as the engine switch: note_entry_state
        // sets that flag when the tree already holds an incumbent at the
        // root bound, and then logs "root portfolio skipped".  Greedy used
        // to run anyway and push its candidate, so the log overstated what
        // was skipped by exactly this engine, and the completion plus its
        // polish were spent on a root the tree closes without them.  The
        // other four engines have always honoured it.
        if (!m_.latches.greedy_enabled_ || stopped_at_bound_ || stop_)
          {
            if (m_.latches.greedy_enabled_ && !stopped_at_bound_ && stop_)
              m_.results.tally_skip(row, MipHeuristicTally::kRootPool);  // budget (report)
            return;
          }
        HeurCandidate gc = complete_from(seed, tag, row);
        // The leader-lifted second seed (docs/heuristics.md): only when the
        // completion from the root point misses the root bound, and before
        // its polish.  The better of the two completions gets the one
        // polish; the other is kept as it is.  Without a lifted point, or
        // with a completion at the bound, this is the plain path below.
        if (lifted
            && !(gc.found
                 && m_.facts.at_root_bound(double(gc.obj), m_.options))
            && wall_left_now() > Real(0))
          {
            HeurCandidate lc =
              complete_from(lifted, "[greedy-lift]", "greedy-lift");
            const bool lift_better =
              lc.found && (!gc.found || lc.obj < gc.obj);
            HeurCandidate& kept = lift_better ? gc : lc;
            HeurCandidate& best = lift_better ? lc : gc;
            hand_greedy_seed(kept);
            cands_.push_back(std::move(kept));
            hand_greedy_seed(best);
            polish_and_push(std::move(best), polish_tag);
            return;
          }
        hand_greedy_seed(gc);
        // The alternate seed used to be a TWIN of this call with its
        // own copy of the bar above, and that is how the first fix for the
        // dominated-seed defect came to patch only one of them.  Measured
        // on interKP-100-100-2-1: greedy-alt 578.3797 against 539.1208 in
        // hand, loosening PADM's cut from 562.64 to 578.32.  One method,
        // one bar.
        polish_and_push(std::move(gc), polish_tag);
      }

      // padm_nopoint_cap (45 seconds): caps the "no point
      // exists yet" override below IN TOTAL over padm-root, the lifted run
      // (run_padm_lifted) and padm-alt, so
      // a PADM that finds nothing leaves budget for the DVS fallback at
      // the end of root instead of taking all of the remaining effort.
      RootHeuristicPass::Real
      RootHeuristicPass::padm_min_cap() const
      {
        if (have_point())
          return Real(0);
        return nopoint_allowance_left();
      }

      // What is left of the no-point allowance, in the units it is charged
      // in (padm_charge_nopoint), clamped to the branch-and-bound effort
      // left.
      RootHeuristicPass::Real
      RootHeuristicPass::nopoint_allowance_left() const
      {
        const Real m = m_.budget.bnb_time_left(data_out_);
        return std::min(m, std::max(Real(0), Real(padm_nopoint_cap_)
                                               - padm_nopoint_spent_));
      }

      void
      RootHeuristicPass::padm_charge_nopoint(const HeurCandidate& pc,
                                             bool had_point)
      {
        // budget units: deterministic PADM work under
        // BEERS_DETERMINISTIC, so the cap does not depend on load
        if (!had_point)
          padm_nopoint_spent_ += pc.effort;
      }

      void
      RootHeuristicPass::run_padm(const HighsCallbackOutput* seed,
                                  const char* tag, const char* row,
                                  bool alt_seed)
      {
        // The polish runs between greedy and here and can set
        // stopped_at_bound_ (its point may attain the root bound), so the
        // guard is re-taken on BOTH seeds.  It used to be duplicated into
        // two twins, and the second one had to be told about the first's
        // guard by hand.
        if (!m_.options.padm_root.root || stopped_at_bound_ || stop_)
          {
            // due, but the chain's budget stopped it (heuristics report)
            if (m_.options.padm_root.root && !stopped_at_bound_ && stop_)
              m_.results.tally_skip(row, MipHeuristicTally::kRootPool);
            return;
          }
        // PADM runs UNCONDITIONALLY when the chain reaches it.  With no
        // point in hand it is also handed the whole remaining effort
        // rather than the pool leftovers -- the completions may have
        // spent the pool, but a run floored at 1 s is not an attempt.
        const bool had_point = have_point();
        HeurCandidate pc = h_.padm_.padm_run_root(
          seed, padm_pass_best_, padm_min_cap(), tag, row, alt_seed);
        padm_charge_nopoint(pc, had_point);
        cands_.push_back(std::move(pc));
      }

      // The leader-lifted second seed of PADM (docs/heuristics.md,
      // "Leader-lifted second seed"): PADM again from the lifted root point,
      // only when the run from the root point missed the root bound, and
      // only when that run was seeded at the root point -- a completion in
      // hand is PADM's seed on both runs, so a second run would repeat the
      // first.  Under the literature preset PADM is the only root
      // heuristic, so this is the one place the lifted point is used there.
      // The run starts from the root run's recorded warm state, as the
      // alternate seed does, and leaves that record in place for it.
      // Budget: the lifted run is a second attempt at the root run's job and
      // shares the root run's allowance.  When the root run started with no
      // point in hand (the no-point override), the lifted run gets what is
      // left of the no-point allowance and is charged to the no-point total
      // like it, so padm_nopoint_cap stays a total over the root, lifted and
      // alternate runs; when nothing is left, the lifted run does not start.
      // Otherwise it gets the pool left, as any run.  The allowance matters
      // when the root run found a point short of the bound: on
      // satellites1-25_0_100 under the literature preset, root PADM finds
      // -18 against -20, and the lifted run needs seconds, not the pool's
      // leftovers, to reach -20.
      void
      RootHeuristicPass::run_padm_lifted()
      {
        if (!lifted_ || m_.greedy.seed.have_greedy_seed_
            || !m_.options.padm_root.root)
          return;
        stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
        if (stopped_at_bound_)
          return;
        // Skipped for the report: the chain's budget, the deadline, or the
        // no-point allowance the root run left empty.
        if (stop_ || wall_left_now() <= Real(0))
          {
            m_.results.tally_skip("padm-lift", MipHeuristicTally::kRootPool);
            return;
          }
        const bool nopoint_root = padm_root_min_cap_ > Real(0);
        const Real min_cap =
          nopoint_root ? nopoint_allowance_left() : Real(0);
        if (nopoint_root && !(min_cap > Real(0)))
          {
            m_.results.tally_skip("padm-lift", MipHeuristicTally::kRootPool);
            return;
          }
        HeurCandidate pc = h_.padm_.padm_run_root(
          lifted_.get(), padm_pass_best_, min_cap, "[padm-lift]",
          "padm-lift", true);
        padm_charge_nopoint(pc, !nopoint_root);
        cands_.push_back(std::move(pc));
        stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
        stop_lanes_at_bound();
      }

      // VOCABULARY.  The three DVS runs are named for WHAT THEY WALK
      // FROM -- dvs-seeded / dvs-rootlp / dvs-nopoint, "DVS (seeded)" /
      // "DVS (root LP)" / "DVS (no point)" in the table.  "the lane"
      // below is this one, the root-LP lane; "the fallback" is the
      // no-point run.  Neither word is the NAME of a run: the names say
      // what the walk starts from.
      //
      // bilevel_dvs_root_lp (default ON, feature_controls.h): root-LP DVS as a regular lane AHEAD
      // of PADM, with the short cap (BEERS_DVS_TIME, default 1 s, no start
      // presolve), only where the completion
      // does not open the chain (coupling-heavy models, coupling > 0.10,
      // or bilevel_greedy=off) -- there PADM is otherwise the only
      // producer.  The lane is INDEPENDENT: its point neither cuts nor
      // seeds PADM, it competes in inject_best (and, as a point in hand,
      // shrinks PADM's no-point cap via have_point()).  Measured and
      // dropped (branch pa-stack): the lane point as PADM's objective cut
      // lost xuLarge600-7 (the cut moves padm-alt out of its -139.00
      // basin); the lane on every model (after the completion) added
      // 2AP05-15/-22 for +15 s lane time over rest60.
      void
      RootHeuristicPass::run_dvs_lane()
      {
        const bool dvs_rootlp = m_.options.features.bilevel_dvs_root_lp;
        const double dvs_rootlp_time = rpc_.dvs_time;
        const bool completion_opens = m_.latches.greedy_enabled_;
        // Skip the lane when the root LP itself was expensive: the lane's
        // cold start LP costs about as much as the root LP, so a root LP
        // of more than rootlp_cost_max x the lane cap (in effort seconds:
        // its simplex ticks at the calibrated rate) cannot fit the lane's
        // cap -- the lane only burns its cap (and overruns it: ex9_50_50,
        // root LP 14.8 s, lane 4.9 s against 1 s) and arms the early
        // fallback.
        const double rootlp_cost_max = 4.0;
        if (!dvs_rootlp || completion_opens || stopped_at_bound_ || stop_)
          {
            if (dvs_rootlp && !completion_opens && !stopped_at_bound_ && stop_)
              m_.results.tally_skip("dvs-rootlp",   // budget (report)
                                    MipHeuristicTally::kNoAccount);
            return;
          }
        // Early exit: the tree's incumbent, or a candidate the MIP side
        // ACCEPTS (heur_proves_optimal puts it through try_candidate --
        // a point merely reporting a good objective may still be
        // rejected), is within the solver's gap of the root bound.
        if (m_.facts.at_root_bound(double(data_out_->mip_primal_bound),
                                   m_.options)
            || heur_proves_optimal())
          {
            if (::beers::core::root_primal_log())
              std::fprintf(stderr, "[dvs-rootlp] result=skip-at-bound "
                           "best=%.10g time=0.000\n",
                           double(best_point_obj()));
            stopped_at_bound_ = true;
            return;
          }
        // The early no-point call (on whenever bilevel_dvs_no_point is): the
        // lane found nothing because its cold start ran out of its short
        // cap (no presolve: satellites2-40 spends the whole 1 s in the
        // start LPs) and no point is in hand -> run the fallback
        // configuration NOW, ahead of PADM's no-point override, instead
        // of at the end of root.
        // The early no-point fallback is the no-point search, run early.
        const bool early_fb = m_.options.features.bilevel_dvs_no_point;
        const double root_eff =
          double(data_out_->synthetic_ticks) / double(det_ticks_per_sec());
        const bool skip_root_cost = root_eff > rootlp_cost_max * dvs_rootlp_time;
        const std::size_t n0 = cands_.size();
        bool nopoint_ran = false;
        if (skip_root_cost)
          {
            // the cold start cannot fit the lane's cap: with no point in
            // hand go straight to the early fallback (satellites2-40:
            // root LP 7.8 s, the lane burnt 1.1 s in its start LPs
            // before the fallback found the optimum)
            if (::beers::core::root_primal_log())
              std::fprintf(stderr, "[dvs-rootlp] result=skip-root-cost "
                           "root_eff=%.3f cap=%.1f time=0.000\n",
                           root_eff, dvs_rootlp_time);
            if (!early_fb)
              return;
          }
        else
          {
            dvs_rootlp_ran_ = true;
            h_.dvs_.dvs_from_rootlp(cands_, data_out_, dvs_rootlp_time, 0, 0,
                               "dvs-rootlp");
          }
        // Why the root-LP run ended, read before any further run reuses the
        // DVS instance: the no-point run below depends on it.
        const std::string rootlp_result =
          skip_root_cost ? std::string("skip-root-cost")
          : m_.dvs.engine ? std::string(m_.dvs.engine->stats().result)
                        : std::string();
        // The root-LP run again from the leader-lifted root point, when the
        // run from the root point missed the root bound, and before the run
        // without a point.  The lifted run costs about as much as the
        // root-LP run (same short cap, a warm start from a point), while the
        // run without a point starts cold and has a cap of up to 30 s.  When
        // the lifted point leads to a point, the run without a point is not
        // needed.  Run first, it can spend its whole cap where the lifted
        // run finds the optimum at once (satellites: 15-42 s against
        // 0.1-0.4 s).
        bool lifted_rootlp_ran = false;
        stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
        if (lifted_ && !skip_root_cost && !stopped_at_bound_ && !stop_
            && wall_left_now() > Real(0))
          {
            const std::size_t nl = cands_.size();
            h_.dvs_.dvs_from_rootlp(cands_, data_out_, dvs_rootlp_time, 0, 0,
                               "dvs-rootlp-lift", &lifted_->mip_solution);
            lifted_rootlp_ran = true;
            stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
            if (stopped_at_bound_)
              return;
            if (cands_.size() > nl && cands_.back().found)
              return;
          }
        if (early_fb && (cands_.size() == n0 || !cands_.back().found)
            && !have_point() && !m_.dvs.dvs_nopoint_done_
            && (skip_root_cost || m_.dvs.engine))
          {
            const char* res = rootlp_result.c_str();
            // the COLD START ran out (a start or gap LP hit the cap);
            // not a feasibility walk that spent the cap on a gap
            // plateau (time-nofeas: mine-90-10_50_50 is bilevel
            // infeasible and would burn the whole fallback cap)
            if (skip_root_cost || std::strcmp(res, "gap-lp-fail") == 0
                || std::strcmp(res, "dual-start-fail") == 0)
              {
                m_.dvs.dvs_nopoint_done_ = true;
                // This fallback is the lane's biggest single spend
                // (dvs_nopoint_cap, up to 30 s), so the lane counts as
                // having run and run()'s wall re-take charges it.  The flag
                // used to be set only where dvs-rootlp itself ran, so on the
                // skip-root-cost path the re-take never fired and PADM could
                // start on a deadline this call had already spent -- the
                // failure mode the wall stop in budget_check exists for.
                // Set HERE, next to the spend, rather than on entry to the
                // branch: the fallback is also gated on have_point() and
                // dvs_nopoint_done_, so an earlier set would claim a spend
                // that never happened.
                dvs_rootlp_ran_ = true;
                h_.dvs_.dvs_from_rootlp(cands_, data_out_, h_.dvs_.dvs_nopoint_cap(),
                                   true, true, "dvs-nopoint");
                nopoint_ran = true;
              }
          }
        stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
        // The run without a point again from the lifted root point (its
        // starting dual vertex is taken at that point), only when it ran
        // above, missed the root bound and left no point.
        if (!lifted_ || stopped_at_bound_ || stop_
            || wall_left_now() <= Real(0))
          return;
        const RealVector* from = &lifted_->mip_solution;
        const std::size_t n1 = cands_.size();
        if (!skip_root_cost && !lifted_rootlp_ran)
          h_.dvs_.dvs_from_rootlp(cands_, data_out_, dvs_rootlp_time, 0, 0,
                             "dvs-rootlp-lift", from);
        if (nopoint_ran && (cands_.size() == n1 || !cands_.back().found)
            && !have_point() && wall_left_now() > Real(0))
          h_.dvs_.dvs_from_rootlp(cands_, data_out_, h_.dvs_.dvs_nopoint_cap(), true,
                             true, "dvs-nopoint-lift", from);
        stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
      }

      // ---- Alternate root seed, keep-best ----
      // The SD root aggregation appends dense rows BEFORE the root,
      // which moves the root LP to a different vertex of a lifted
      // relaxation.  greedy's completion and the PADM warm start
      // both read that vertex, and the displacement costs the root
      // incumbent on whole families (interKP: padm-root = the
      // optimum on 21 of 23 with the old static z-block, 1-28%
      // above it with the aggregated rows).  When the publisher
      // supplies a second, SD-free root point, re-run the two
      // SEED-DEPENDENT producers -- greedy completion and PADM --
      // from it too and let inject_best keep the better OBJECTIVE
      // (it already sorts every candidate on c.obj and puts the
      // winner through the MIP's own acceptance gate, so the
      // choice is on the real objective, never a proxy).
      //
      // Everything here is additive: with no alternate point the
      // block does not execute and behaviour is bit-identical.
      // Determinism: both passes are tick-budgeted, the alternate
      // pass is handed the primary's starting pool state, and the
      // winner is decided by objective, not by which finished
      // first.
      void
      RootHeuristicPass::run_alt_seed_pass()
      {
        const bool have_alt_seed =
          !data_out_->mip_solution_alt.empty()
          && data_out_->mip_solution_alt.size()
               == data_out_->mip_solution.size();
        if (have_alt_seed && !stopped_at_bound_ && stop_)
          {
            // due, but the chain's budget stopped it (heuristics report)
            if (m_.latches.greedy_enabled_)
              m_.results.tally_skip("greedy-alt", MipHeuristicTally::kRootPool);
            if (m_.options.padm_root.root)
              m_.results.tally_skip("padm-alt", MipHeuristicTally::kRootPool);
          }
        if (have_alt_seed && !stopped_at_bound_ && !stop_
            && !(stopped_at_bound_ = heur_proves_optimal()))
          {
            HighsCallbackOutput alt = *data_out_;
            alt.mip_solution = data_out_->mip_solution_alt;
            alt.mip_solution_alt.clear();
            const Real spent_primary = m_.budget.heur_spent_;
            m_.budget.heur_spent_ = heur_spent_before_seed_pass_;
            // Save the primary pass's greedy seed: node PADM must keep
            // seeing it, so the alternate pass only borrows the slot.
            const bool  save_have = m_.greedy.seed.have_greedy_seed_;
            const Real  save_obj  = m_.greedy.seed.greedy_seed_obj_;
            RealVector  save_xy   = m_.greedy.seed.greedy_seed_xy_;
            RealVector  save_du   = m_.greedy.seed.greedy_seed_duals_;
            m_.greedy.seed.have_greedy_seed_ = false;
            // Same order decision as the primary pass, for the same
            // reason: the alternate pass is the primary pass on a second
            // root point, and it is where the 933966 loss was actually
            // measured (padm-alt 25.45 s -> 3.37 s once greedy had gone
            // first and drawn the pool down).
            run_greedy(&alt, "[greedy-alt]", "greedy-alt",
                       "[round-cand-alt]");
            run_padm(&alt, "[padm-alt]", "padm-alt", true);
            m_.greedy.seed.have_greedy_seed_  = save_have;
            m_.greedy.seed.greedy_seed_obj_   = save_obj;
            m_.greedy.seed.greedy_seed_xy_    = std::move(save_xy);
            m_.greedy.seed.greedy_seed_duals_ = std::move(save_du);
            // Charge BOTH passes to the pool (the alternate pass ran
            // on a rewound counter only so that its budget matched).
            m_.budget.heur_spent_ =
              spent_primary
              + (m_.budget.heur_spent_ - heur_spent_before_seed_pass_);
          }
      }

      // Join the PADM lanes, in fixed lane order whatever their finish
      // order (the table rows and BEERS_HEUR_ATTR list them that way),
      // after the chain's own seeded DVS.
      void
      RootHeuristicPass::join_padm_lanes()
      {
        if (n_lanes_ > 0)
          {
            // Only the at-bound stop can have raised it by here.
            const bool stop_raised = lanes_.stop.load();
            for (int k = 0; k < n_lanes_; ++k)
              {
                HeurCandidate c;
                c.tag = lane_defs_[k].tag;
                c.producer = HeurCandidate::Producer::kPadm;
                try
                  {
                    if (lanes_seq_)
                      {
                        if (stopped_at_bound_ || wall_left_now() <= Real(0))
                          continue;
                        // own thread, as every lane: threads = 1 there
                        const PadmLaneSpec* sp = &lanes_.specs[k];
                        auto sfut = std::async(std::launch::async,
                          [this, sp] { return h_.padm_.padm_run_lane(*sp); });
                        c = sfut.get();
                      }
                    else if (lanes_.fut[k].valid())
                      c = lanes_.fut[k].get();
                    else
                      continue;   // never started
                  }
                catch (const std::exception&) {}
                // A dropped lane (below) shows no objective in the table
                // and attributes as NONE, so its point cannot read as an
                // improvement the injection then ignored; the -V line
                // still carries the value it held.
                const bool dropped = stop_raised || c.wall_cut;
                const bool keep = c.found && !dropped;
                m_.results.record_heur_result(
                  {lane_defs_[k].row, keep, keep ? c.obj : Real(0), c.secs});
                // Lanes charge no pool; their effort is booked here only.
                m_.results.tally_run(lane_defs_[k].row, c.effort, c.secs,
                                     keep, c.stop, lanes_had_point_,
                                     MipHeuristicTally::kNoAccount);
                if (::beers::util::beers_verbose())
                  {
                    std::ostringstream os;
                    os << "[padm-lanes] " << lane_defs_[k].row
                       << " secs=" << std::setprecision(4) << c.secs
                       << " effort=" << c.effort
                       << " found=" << (c.found ? 1 : 0)
                       << " obj=" << std::setprecision(10)
                       << (c.found ? c.obj : Real(0))
                       << " stop=" << (stop_raised ? 1 : 0)
                       << " wall_cut=" << (c.wall_cut ? 1 : 0)
                       << (dropped ? " dropped" : "") << "\n";
                    std::cerr << os.str();
                  }
                // A lane cut short by the stop flag or by its wall safety
                // net holds whatever point it had reached when the stop
                // landed -- a function of thread timing and load, not of
                // its tick budget -- and it could take the injection
                // (at the bound it would even sort first), so the
                // incumbent and the star would change from run to run.
                // At the bound the chain already holds a point within the
                // gap; after a wall cut the lane simply contributes
                // nothing.  Keep the row (without its objective), drop
                // the candidate.
                if (!dropped)
                  lane_cands_.push_back(std::move(c));
              }
          }
      }

      // bilevel_dvs_seeded: last engine, on the best candidate the CHAIN produced --
      // the lane candidates are not in `cands` yet, so this call is the
      // one a lanes-off pass makes.  A lane's better objective is not a
      // better DVS seed: on 2AP05-2 the dual-seed lane's -29.5 walks to
      // nothing while padm-root's -25.75 walks to the optimum -47.375.
      // The chain's DVS source objective: dvs_root's own pick.
      void
      RootHeuristicPass::run_dvs_seeded()
      {
        Real chain_src = std::numeric_limits<Real>::infinity();
        for (const HeurCandidate& c : cands_)
          if (c.found && c.producer != HeurCandidate::Producer::kUser
              && h_.injector_.candidate_integral(c) && c.obj < chain_src)
            chain_src = c.obj;
        if (!stopped_at_bound_)
          h_.dvs_.dvs_root(cands_, data_out_);
        // Then the lanes: appended (they compete in inject_best), and when
        // the best of them strictly beats the chain's own DVS source, a
        // second seeded DVS from it -- same cap and parameters, its own row
        // "dvs-lane" (a second "dvs-seeded" row would share the injection
        // star by name), src=<lane tag> on the -V line.  That chaining
        // is what took xuLarge500-1 and xuLarge600-7 to their optimum.
        if (!lane_cands_.empty())
          {
            const std::size_t first_lane = cands_.size();
            for (HeurCandidate& c : lane_cands_)
              cands_.push_back(std::move(c));
            stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
            if (!stopped_at_bound_)
              h_.dvs_.dvs_root(cands_, data_out_, first_lane, chain_src,
                          "[dvs-lane]", "dvs-lane");
          }
      }

      // ---- the round's close -----------------------------------------------

      void
      RootHeuristicPass::note_pass_found()
      {
        m_.latches.last_pass_found_ = false;
        for (const HeurCandidate& c : cands_)
          m_.latches.last_pass_found_ =
            m_.latches.last_pass_found_ || in_hand(c);
      }

      void
      RootHeuristicPass::publish()
      {
        h_.injector_.inject_best(cands_, data_in_, entry_primal_bound_);
        h_.report_.print_heuristics_table();
        // Per-engine attribution (BEERS_HEUR_ATTR), after the injection so
        // the two channels agree about who won.  heur_results_ was cleared
        // at the top of this pass, so the whole vector is this pass's.
        h_.report_.emit_attribution("root", entry_primal_bound_, 0);
        switch (stop_reason())
          {
            case StopReason::kAtBound:
              std::cout << "  (root bound " << m_.facts.root_dual_bound_
                        << " attained: remaining root heuristics skipped)\n";
              break;
            case StopReason::kBudget:
              std::cout << "  (heuristic budget " << m_.budget.heur_pool_
                        << "s spent (" << m_.budget.heur_spent_
                        << "s), wall left "
                        << wall_left_now() << "s: chain stopped)\n";
              break;
            case StopReason::kNone:
              break;
          }
        // Tell the MIP display we wrote a log block, so it re-prints the
        // tree-table header afterwards (section break) -- see
        // queryExternalSolution. Only when the table actually printed.
        // The stop-reason line above is written whether or not any engine
        // ran, and since greedy began honouring stopped_at_bound_ a round
        // can enter with the flag already set and run NO engine -- empty
        // results, but a line on the log all the same.  Keying this on the
        // table alone left that line stranded mid-table.
        data_in_->user_printed_log =
          !m_.results.heur_results_.empty()
          || stop_reason() != StopReason::kNone;
      }

      // The one call point: one object, one round, and it dies here -- so
      // the lanes it started are joined before the ephemeral KktHeuristics
      // their futures capture goes away.
      void
      KktHeuristics::run_root_heuristic_pass(
        const HighsCallbackOutput* data_out, HighsCallbackInput* data_in,
        unsigned user_bits)
      {
        RootHeuristicPass pass(*this, heur_, v_, data_out, data_in,
                               user_bits);
        pass.run();
      }

  } // namespace core
} // namespace beers
