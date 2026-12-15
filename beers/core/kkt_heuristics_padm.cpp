// -----------------------------------------------------------------------------
/// @file
/// @brief  KktHeuristics bodies of the PADM driver: instance build, options,
///         the root and lane runs, the node run, and the assembly and
///         injection of KKT points (see kkt_heuristics.h).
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
      namespace
      {
        // Why a PADM run ended, for the heuristics report: the progress
        // probe (no alternation closed within its ticks), the run's tick
        // budget -- inside a block solve (`clamped`: the solve was cut at
        // the clamp) or between solves -- the wall deadline, or the run's
        // own end (converged, penalty or iteration limit, infeasible, a
        // stop request, a failed sub-solve).
        MipHeuristicTally::Stop
        padm_stop(const beers::padm_heuristic::PadmHeuristic& p,
                  const beers::padm_heuristic::PadmHeuristic::Options& o,
                  bool clamped)
        {
          using P = beers::padm_heuristic::PadmHeuristic;
          if (o.probe_tick_limit() > 0.0 && p.iteration() == 0
              && p.status_code()
                   == ::beers::padm_heuristic::StatusCode::MAX_ITER_REACHED
              && p.ticks_used() > o.probe_tick_limit())
            return MipHeuristicTally::kProbe;
          if (p.stop_limit() == P::StopLimit::TICKS)
            return clamped ? MipHeuristicTally::kClamp
                           : MipHeuristicTally::kPool;
          if (p.stop_limit() == P::StopLimit::WALL)
            return MipHeuristicTally::kDeadline;
          return MipHeuristicTally::kOwn;
        }
      }

      KktHeuristics::PadmBuildInputs
      KktHeuristics::padm_build_inputs() const
      {
        PadmBuildInputs in;
        in.int_cols = certified_integer_primal_cols();
        padm_dual_bound_snapshot(in.dual_lb, in.dual_ub);
        in.num_pinned = v_.ll_presolve.pinned_dual_ids().size();
        padm_primal_bound_snapshot(in.primal_lb, in.primal_ub);
        return in;
      }

      std::unique_ptr<KktHeuristics::PadmProblem>
      KktHeuristics::build_padm_instance(IntValue threads,
                                         const PadmBuildInputs* in) const
      {
        std::unique_ptr<PadmProblem> p(
          new PadmProblem(v_.data));
        // Output stays OFF regardless of -V.  -V is the HOST solve's
        // verbosity; PADM's two block LPs are internal machinery re-solved
        // once per ADM iteration, so forwarding it printed a full HiGHS
        // solve banner per iteration per block.  Measured: on
        // ctg-paper-defaults-R the single log for exp-1-500-5-5_50_50
        // reached 37 MB, 65205 copies of "Solving LP with useful basis so
        // presolve not used" -- `-V` runs averaged 64.8 MB/run against
        // 3.5 MB without it, 84% of the whole results archive.  PADM block
        // logging keeps its own dedicated opt-in, BEERS_PADM_SOLVER_LOG, which
        // build_models() applies after this call and so still wins.
        p->configure_models(threads, false);
        // The LPs inside a block solve go to the solver the host's simplex
        // solver controls select, as the host's own LPs do.
        p->set_solver_controls(
          simplex_solver_controls(v_.features));
        p->build_models();
        if (!in)
          {
            apply_padm_integrality(*p);
            apply_padm_dual_bounds(*p);
            RealVector plb, pub;
            padm_primal_bound_snapshot(plb, pub);
            if (!plb.empty()) p->restrict_primal_columns(plb, pub);
            return p;
          }
        if (!in->int_cols.empty())
          p->impose_integrality(in->int_cols);
        restrict_padm_duals(*p, in->dual_lb, in->dual_ub, in->num_pinned);
        if (!in->primal_lb.empty())
          p->restrict_primal_columns(in->primal_lb, in->primal_ub);
        return p;
      }

      void
      KktHeuristics::ensure_padm_problem()
      {
        if (heur_.padm.problem) return;
        // same thread count as the host solve: HiGHS has one global thread
        // scheduler and a mismatching LP solve breaks later ones
        heur_.padm.problem = build_padm_instance(
          IntValue(heur_.options.padm_root.threads), nullptr);
      }

      KktHeuristics::Real
      KktHeuristics::padm_penalty_auto() const
      {
        Real ul_scale = Real(0);
        for (Count p = 0; p < v_.data.cu.num_nonzeros(); ++p)
          ul_scale = std::max(ul_scale, std::fabs(v_.data.cu.value(p)));
        for (Count p = 0; p < v_.data.du.num_nonzeros(); ++p)
          ul_scale = std::max(ul_scale, std::fabs(v_.data.du.value(p)));
        Real ll_scale = Real(0);
        for (Count p = 0; p < v_.data.dl.num_nonzeros(); ++p)
          ll_scale = std::max(ll_scale, std::fabs(v_.data.dl.value(p)));
        return Real(64) * std::max(Real(1), ul_scale)
          / std::max(Real(1), ll_scale);
      }

      KktHeuristics::PadmSolver::Options
      KktHeuristics::padm_root_options(Real time_cap, Real wall_cap,
                                       Real penalty0) const
      {
        // Deterministic budget denomination (BEERS_DETERMINISTIC, default on):
        // the BUDGET is time_cap converted to synthetic ticks, and the
        // wall-clock limit is only the truncate-only OUTER deadline of the
        // solve (remaining -t budget), exactly like the node-level PADM run.
        // Handing time_cap itself to .time_limit made padm-root a race: on
        // a machine slower than the tick calibration the wall stop fires
        // first, and whether the run lands its feasible point before the
        // deadline depends on load / binary code layout (measured flip:
        // xuLarge1000-1, 119 vs 557 B&B nodes).
        const double budget_ticks = det_effort()
          ? double(time_cap) * det_ticks_per_sec()
          : 0.0;

        // Progress probe: abort a run that has closed ZERO ADM alternations.
        // 0.4 of what PADM is about to be given, AND an absolute ceiling --
        // the fraction alone is the wrong shape.
        //
        // The fraction was 0.25 while PADM work counted only factor ticks.
        // Since 2026-11 the measure also charges PRICE/CHUZC/CHUZR scan work
        // (the block clock of the block LPs), so a policy second is a wall second on
        // scan-heavy blocks too, and 0.25 no longer bought the wall the
        // probe was sized for: nursesched-sprint02_0_100's first
        // alternation (a 3523 x 10250 1st block, 15450 iterations) was cut
        // and root PADM lost 1089.5 / 1090.5 (B&B 5.2x).  A panel
        // (-t 300, seeds 0-4, both orders, fractions 0.25/0.33/0.4/0.5):
        // 0.33 restores 3 of 4 sprint02 seeds, 0.4 all of them (nodes
        // 1/1/286/1/176, the branch before), and on every espresso
        // instance whose root probe fires (air04-0.1, co-100, irp,
        // mushroom-best, neos-950242, nexp-150-20-8-5,
        // nursesched-medium-hint03, supportcase6, plus jarama) 0.4 changes
        // no incumbent (B&B 0.98-1.01, nodes 0.97-1.01); the dead runs pay
        // 1.0-2.0 s more wall.  (docs/determinism.md)
        //
        // The question the probe asks is "has the first alternation closed",
        // i.e. have two block LPs been solved.  That is a property of the
        // MODEL, not of the budget: no amount of extra allowance makes a
        // first alternation appear, and the cost of waiting for one is
        // absolute.  With the budget a fraction of the pool, the probe grew
        // with the pool and the dead runs got proportionally more expensive.
        // MEASURED on neos-5104907-jarama_0_100 (-t 300, second PADM block =
        // 672266 dual columns): iters=0 penalty_updates=0
        // improvement_rounds=0 either way -- 4.37 s from a small pool, 49.29 s
        // from a large one.  Identical verdict, 11x the price, and the new
        // soft pool would have made every large-budget run pay it.
        //
        // The ceiling only ever binds where the fraction was going to exceed
        // it, so on every instance whose old probe was under 10 s this is
        // bit-identical.  BEERS_PADM_PROBE=0 disarms the probe.
        const Real probe_frac =
          Real(::beers::util::beers_env_number("BEERS_PADM_PROBE", 0.4));
        constexpr Real probe_max = Real(10);
        const Real probe_secs = std::min(probe_frac * time_cap, probe_max);
        const double probe_ticks = probe_frac > Real(0)
          ? double(probe_secs) * det_ticks_per_sec()
          : 0.0;

        PadmSolver::Options padm_options;
        padm_options
          .time_limit(wall_cap)
          .tick_limit(budget_ticks)
          .max_iteration(IntValue(heur_.options.padm_root.max_iteration))
          .initial_penalty_param(penalty0)
          .terminate_first_feasible(heur_.options.padm_root.mode == 1)
          .objective_cut(heur_.options.padm_root.mode == 3)
          // bounding is the B&B host's job
          .compute_hpr_bound(false)
          .probe_tick_limit(probe_ticks)
          // the fork's addIncumbent tests each pair side against the MIP
          // feasibility tolerance, so only near-exact KKT points survive
          .strong_duality_error_tol(Real(1e-8));
        return padm_options;
      }

      KktHeuristics::HeurCandidate
      KktHeuristics::padm_run_root(const HighsCallbackOutput* data_out,
                    Real& pass_best, Real min_cap,
                    const char* tag,
                    const char* row,
                    bool alt_seed)
      {
        HeuristicResults::HeurRunning live_mark(heur_.results, "PADM");
        HeurCandidate cand;
        cand.tag = tag;
        cand.producer = HeurCandidate::Producer::kPadm;
        if (Dimension(data_out->mip_solution.size()) != ::beers::util::hgs_num_vars(v_.model))
          return cand;  // no root point available
        const bool had_point = heur_.facts.point_in_hand(data_out->mip_primal_bound);

        RealVector root_primals(v_.data.num_primal_vars);
        for (Index v = 0; v < v_.data.num_primal_vars; ++v)
          root_primals[v] = data_out->mip_solution[v];

        // Penalty policy: the root run OPENS LOW (standalone value 1, better
        // basins) and keeps the scale-aware value as the stall fallback; a
        // user -Q value pins both.  The scale-aware value buys fast
        // feasibility at the cost of freezing the first basin.
        // (2026-08-09 measurements: docs/heuristics.md)
        const bool user_penalty =
          heur_.options.padm_root.initial_penalty > Real(0);
        const Real penalty_auto = user_penalty ? Real(0) : padm_penalty_auto();
        const Real penalty0 =
          user_penalty ? heur_.options.padm_root.initial_penalty : Real(1);
        // Node runs keep the scale-aware start: node LP re-seeds are
        // genuinely near-complementary, where the low-penalty ramp would
        // only stall.
        heur_.padm.padm_penalty0_ = user_penalty ? penalty0 : penalty_auto;

        Real time_cap = heur_.options.padm_root.time_limit;
        // the budget of this run without the no-point override (below)
        Real point_cap = Real(-1);
        // The pool: every pass sizes it (at least 2 s) before its first
        // engine (RootHeuristicPass::note_entry_state).
        if (time_cap <= Real(0))
          {
            time_cap = heur_.budget.heur_pool_left();
            if (min_cap > time_cap)
              point_cap = heur_.budget.heur_budget(time_cap, Real(1), data_out);
            // `min_cap` is the caller's "no point exists yet" override: the
            // completions may have spent the whole soft pool without
            // producing anything, and a PADM run floored at 1 s is not an
            // attempt.  heur_budget still clamps it to the effort and the
            // wall clock actually left.
            time_cap = std::max(time_cap, min_cap);
          }
        time_cap = heur_.budget.heur_budget(time_cap, Real(1), data_out);

        PadmRunSpec spec;
        spec.time_cap = time_cap;
        // LIVE wall, not the callback-entry snapshot: PADM is engine #2 or
        // later, so a cap built from d->running_time would be counted from a
        // clock that stopped before the engines ahead of it ran.
        spec.wall_anchor = std::chrono::steady_clock::now();
        spec.wall_left = heur_.budget.wall_left(data_out);
        spec.wall_cap = det_effort() ? std::max(Real(0), spec.wall_left)
                                     : time_cap;
        spec.effort_left = heur_.budget.bnb_time_left(data_out);
        spec.penalty0 = penalty0;
        spec.penalty_auto = penalty_auto;
        spec.rescue = !user_penalty;
        spec.threads = IntValue(heur_.options.padm_root.threads);
        // Deterministic mode: the budget binds INSIDE a block solve, as on
        // the lanes and node PADM.  The terminator judges the tick budget
        // only between solves, and the wall limit here is the -t deadline,
        // so one block solve could run to the deadline.  neos-1337307_0_100
        // seeds 1 and 2: after four penalty updates the 1st block (a primal
        // re-solve on costs up to 2e10) stalled 451715 iterations, 298 s of
        // the 300 s, charged 178 s against a 15 s pool.  Clamped at 1x the
        // remaining budget it stops at 15.0 s of work (26 s of wall).  A
        // solve that finishes inside the budget finishes exactly as before;
        // only a solve that crosses it is cut, where the run was over
        // budget anyway.  (docs/determinism.md, "Root-PADM work budget")
        spec.clamp_every = det_effort();
        // With MIP blocks the no-point override buys a first point, not the
        // improvement rounds after it (docs/heuristics.md, "PADM with MIP
        // blocks"): once the run holds a point its budget falls to what a
        // run with a point in hand gets.
        spec.point_cap = point_cap;

        const auto padm_t0 = std::chrono::steady_clock::now();

        // persistent: the value-function cut loop may have built the
        // instance already, and node runs re-invoke PADM on it, so all
        // later solves warm-start off the existing bases
        ensure_padm_problem();
        // greedy-first: a bilevel feasible point already exists, so PADM
        // starts in improvement mode -- seeded at that point and with the
        // 1st model cut below its value.  Folding it into the pass best
        // makes later improvement rounds cut against it too.
        const bool seeded = heur_.greedy.have_greedy_seed_;
        const Real greedy_cut_rhs = heur_.greedy.greedy_seed_obj_
          - Real(1e-4)
              * std::max(Real(1), std::fabs(heur_.greedy.greedy_seed_obj_));
        if (seeded)
          {
            heur_.padm.problem->add_or_update_objective_cut(
              greedy_cut_rhs);
            pass_best = std::min(pass_best, heur_.greedy.greedy_seed_obj_);
          }
        // PADM (alt) runs on the same persistent instance, which carries both
        // blocks' bases.  Inheriting the main run's END state coupled the
        // alternate seed to however the main run finished (changing
        // the main run's stall tail moved OR30x250-0.25_9's alt point on 3
        // of 5 seeds).  The main run records its state after its first ADM
        // iteration, and the alternate seed starts from that record: a fixed,
        // deterministic point that nothing later in the main run reads into.
        // Without a record (the main run did not complete an iteration) the
        // instance keeps its own bases, as before.  The objective cut row
        // and its rhs stay as the main run left them: the rhs moves only
        // when a point is found.  (docs/heuristics.md, "PADM (alt) warm
        // start")
        if (alt_seed)
          {
            const bool installed =
              heur_.padm.problem->restore_warm_state();
            if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
              std::cerr << "[padm-alt-warm] installed=" << installed << "\n";
          }
        else
          {
            heur_.padm.problem->drop_warm_state();
            spec.record_warm = true;
          }
        // Primal seed: the root (x, y), opening with the 2nd problem, as the
        // standalone PADM does.
        spec.seed = seeded ? &heur_.greedy.greedy_seed_xy_ : &root_primals;
        spec.seed_first = true;
        spec.cut = seeded;
        spec.cut_rhs = greedy_cut_rhs;

        PadmRunResult res =
          padm_run_core(heur_.padm.problem, spec, pass_best, padm_t0);
        cand.secs = res.secs;   // also without a point: the no-point cap charges it
        cand.effort = res.effort;
        heur_.budget.charge_heur_spent(det_effort() ? res.effort : res.secs);
        if (res.gave_up)
          {
            heur_.results.record_heur_result({row, false, Real(0), res.secs});
            heur_.results.tally_run(row, res.effort, res.secs, false,
                                    MipHeuristicTally::kOwn, had_point,
                                    MipHeuristicTally::kRootPool);
            return cand;
          }

        heur_.results.record_heur_result(
          {row, res.found, res.found ? res.obj : Real(0), res.secs});
        // The stall rescue on its own row: the first attempt ended on the
        // penalty stall (its own rule) and the rescue took the rest.
        if (res.rescued)
          {
            // The run's point stays on the run's row, where the injection
            // books its acceptance.
            heur_.results.tally_run(row, res.effort - res.rescue_effort,
                                    res.secs - res.rescue_secs, res.found,
                                    MipHeuristicTally::kOwn, had_point,
                                    MipHeuristicTally::kRootPool);
            heur_.results.tally_run("padm-rescue", res.rescue_effort,
                                    res.rescue_secs, false, res.stop,
                                    had_point, MipHeuristicTally::kRootPool);
          }
        else
          heur_.results.tally_run(row, res.effort, res.secs, res.found,
                                  res.stop, had_point,
                                  MipHeuristicTally::kRootPool);
        if (!res.found)
          return cand;
        cand.found = true;
        cand.obj   = res.obj;
        cand.xy    = std::move(res.xy);
        cand.duals = std::move(res.duals);
        return cand;
      }

      KktHeuristics::PadmRunResult
      KktHeuristics::padm_run_core(std::unique_ptr<PadmProblem>& slot,
                                   PadmRunSpec spec, Real& pass_best,
                                   std::chrono::steady_clock::time_point t0)
      {
        PadmRunResult res;
        const Index n_duals = v_.data.num_ll_duals();
        const auto since = [](std::chrono::steady_clock::time_point a) {
          return std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - a).count();
        };
        // the retry constructs a fresh solver (PadmHeuristic::reset runs
        // only in the constructor -- a second solve() on the same object
        // would inherit the stall counters that caused the give-up)
        std::unique_ptr<PadmSolver> padm_up(new PadmSolver(*slot));
        // Deterministic work of this call for the effort: the PADM
        // instance's cumulative simplex ticks, carried across the stall
        // rescue's rebuild of the instance.
        double padm_ticks = 0.0;
        double padm_ticks0 = slot->synthetic_ticks();
        // Block solves cut at the clamp, across the rescue's rebuild.
        long long clamp_hits = 0;
        long long clamp_hits0 = slot->clamp_hits();
        const auto padm_effort = [&](Real wall_secs) {
          const double t = padm_ticks
            + (slot->synthetic_ticks() - padm_ticks0);
          return det_effort() ? Real(t / det_ticks_per_sec()) : wall_secs;
        };
        PadmSolver::Options padm_options =
          padm_root_options(spec.time_cap, spec.wall_cap, spec.penalty0);
        padm_options.clamp_every_solve(spec.clamp_every)
          .record_warm_state(spec.record_warm);
        if (det_effort() && spec.point_cap >= Real(0)
            && slot->first_block_is_mip())
          padm_options.point_tick_limit(
            std::max(1.0, double(spec.point_cap) * det_ticks_per_sec()));
        const auto padm_attempt = [&](PadmSolver& p) {
          p.set_external_incumbent(pass_best);
          if (spec.seed_first)
            p.warmstart_1st(*spec.seed);
          else
            p.warmstart_2nd(*spec.seed);
          p.solve(padm_options);
        };
        // Fold this run's best into the pass best -- also on the give-up
        // path: a run that found a point and then threw has still found it.
        const auto note_pass_best = [&] {
          if (padm_up->best_upper_bound() < Real(1e40))
            pass_best = std::min(pass_best, padm_up->best_upper_bound());
        };
        const auto padm_giveup = [&] {
          note_pass_best();
          res.gave_up = true;
          res.secs = since(t0);
          res.effort = padm_effort(res.secs);
          return res;
        };
        try
          {
            padm_attempt(*padm_up);
            // Low-open stall fallback: rerun once from the scale-aware start
            // when the low open gave up in the MAX_PENALTY_PARAM_REACHED
            // stall -- the case this rescue exists for.  A TIME-OUT is
            // excluded: `best_upper_bound() >= 1e40` alone cannot tell the two
            // apart, and on a model too large to complete a single ADM
            // iteration inside the cap the rescue rebuilds the whole PADM
            // instance and burns a second full cap for nothing.
            // (measurements: docs/heuristics.md)
            if (spec.rescue && padm_up->best_upper_bound() >= Real(1e40) &&
                padm_up->status_code() ==
                  ::beers::padm_heuristic::StatusCode::
                    MAX_PENALTY_PARAM_REACHED)
              {
                // The failed attempt poisoned the instance (re-solving on it
                // reproduces the stall or hits numerical trouble), so rebuild
                // the problem outright; the rescue gets the FULL original
                // cap, clamped against the remaining B&B budget.  On the
                // persistent instance the rebuild also hands node-level PADM
                // a clean instance.  (measured dead ends: docs/heuristics.md)
                const Real elapsed = since(t0);
                // A lane (clamp_every) has ONE tick budget: the rescue gets
                // what the first attempt left of it, in ticks, so whether
                // and how long it runs never depends on the wall.
                const Real rescue_cap = (spec.clamp_every || det_effort())
                  ? spec.time_cap - padm_effort(elapsed)
                  : std::min(spec.time_cap, spec.effort_left - elapsed);
                if (::beers::util::beers_env_on("BEERS_PADM_DEBUG",
                                                       false))
                  std::cerr << "[" << spec.dbg << "] stall give-up detected after "
                            << elapsed << "s, rescue at penalty="
                            << spec.penalty_auto << " cap=" << rescue_cap << "s\n";
                // The gate is in effort (ticks under BEERS_DETERMINISTIC),
                // never in wall: a lane's wall safety net covers the rescue
                // too, and a rescue it cuts is dropped with the lane.
                if (rescue_cap >= Real(1))
                  {
                    // Build the replacement instance locally and only adopt
                    // it once fully built: if the rebuild throws, the old
                    // instance must stay valid rather than end up null
                    // (else node-level PADM is silently disabled).
                    std::unique_ptr<PadmProblem> fresh =
                      build_padm_instance(spec.threads, spec.build);
                    fresh->set_stop_flag(spec.stop);
                    // The rebuild counts against the lane's wall cap (+inf
                    // on the serial path, where the min is a no-op): take
                    // what is left AFTER it, so the rescue cannot overrun
                    // the cap by the build time.
                    const Real run_wall_left =
                      std::max(Real(0), spec.run_wall_cap - since(t0));
                    // same denomination as the first attempt: budget in
                    // ticks (det mode), wall stays the outer deadline
                    const Real wall_left_now =
                      spec.wall_left - since(spec.wall_anchor);
                    padm_options
                      .initial_penalty_param(spec.penalty_auto)
                      .time_limit(std::min(run_wall_left, det_effort()
                        ? std::max(Real(0), wall_left_now)
                        : rescue_cap))
                      .tick_limit(det_effort()
                        ? double(rescue_cap) * det_ticks_per_sec()
                        : 0.0);
                    // the rebuild drops the greedy-first cut with the old
                    // instance; re-arm it or the rescue searches the uncut
                    // HPR and can only re-find the seeded point
                    if (spec.cut)
                      fresh->add_or_update_objective_cut(spec.cut_rhs);
                    padm_ticks += slot->synthetic_ticks() - padm_ticks0;
                    padm_ticks0 = fresh->synthetic_ticks();
                    clamp_hits += slot->clamp_hits() - clamp_hits0;
                    clamp_hits0 = fresh->clamp_hits();
                    slot = std::move(fresh);
                    padm_up.reset(new PadmSolver(*slot));
                    const Real rescue_secs0 = since(t0);
                    const Real rescue_effort0 = padm_effort(rescue_secs0);
                    res.rescued = true;
                    padm_attempt(*padm_up);
                    res.rescue_secs = since(t0) - rescue_secs0;
                    res.rescue_effort =
                      padm_effort(since(t0)) - rescue_effort0;
                  }
              }
          }
        catch (const beers::util::DefaultException&)
          {
            return padm_giveup();
          }
        catch (const std::exception&)
          {
            return padm_giveup();
          }
        note_pass_best();
        PadmSolver& padm = *padm_up;
        if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
          std::cerr << "[" << spec.dbg << "] iters=" << padm.iteration()
                    << " penalty_updates=" << padm.penalty_updates()
                    << " improvement_rounds=" << padm.improvement_rounds()
                    << " exit=" << PadmSolver::exit_msg(padm.status_code())
                    << " limit=" << PadmSolver::stop_limit_name(padm.stop_limit())
                    << " ticks_used=" << padm.ticks_used()
                    << " tick_limit=" << padm_options.tick_limit()
                    << " clamp=" << (padm_options.clamp_every_solve()
                                     ? padm_options.clamp_factor() : 0.0)
                    << "x wall=" << since(t0)
                    << " confirmations_skipped=" << padm.confirmations_skipped()
                    << "\n";

        res.secs = since(t0);
        res.effort = padm_effort(res.secs);
        RealVector xy = padm.primal_solution();
        RealVector duals = padm.incumbent_solution_2nd();
        res.wall_cut =
          padm.stop_limit() == PadmSolver::StopLimit::WALL;
        res.stop = padm_stop(
          padm, padm_options,
          clamp_hits + (slot->clamp_hits() - clamp_hits0) > 0);
        res.found = padm.best_upper_bound() < Real(1e40)
          && Index(xy.size()) >= v_.data.num_primal_vars
          && Index(duals.size()) == n_duals;
        if (!res.found)
          return res;
        res.obj   = padm.best_upper_bound();
        res.xy    = std::move(xy);
        res.duals = std::move(duals);
        return res;
      }

      KktHeuristics::PadmLaneSpec
      KktHeuristics::padm_lane_spec(const HighsCallbackOutput* data_out,
                                    bool seed_duals, bool scale_aware,
                                    const char* tag,
                                    const std::atomic<bool>* stop,
                                    const RealVector& root_point,
                                    const PadmBuildInputs& build) const
      {
        PadmLaneSpec L;
        L.seed_duals = seed_duals;
        L.scale_aware = scale_aware;
        L.tag = tag;
        L.root_point = &root_point;
        // The pass-entry soft pool -- not its leftovers, and never charged
        // back -- clamped like every engine to the effort and wall left.
        Real cap = heur_.options.padm_root.time_limit;
        // The pass-entry pool (sized by note_entry_state before the lanes
        // start).
        if (cap <= Real(0))
          cap = heur_.budget.heur_pool_;
        L.time_cap = heur_.budget.heur_budget(cap, Real(1), data_out);
        L.effort_left = heur_.budget.bnb_time_left(data_out);
        L.wall_anchor = std::chrono::steady_clock::now();
        L.wall_left = heur_.budget.wall_left(data_out);
        L.build = &build;
        L.stop = stop;
        return L;
      }

      KktHeuristics::HeurCandidate
      KktHeuristics::padm_run_lane(const PadmLaneSpec& L)
      {
        HeuristicResults::HeurRunning live_mark(heur_.results, "PADM");
        HeurCandidate cand;
        cand.tag = L.tag;
        cand.producer = HeurCandidate::Producer::kPadm;
        const auto t0 = std::chrono::steady_clock::now();
        const auto since_t0 = [&] {
          return std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - t0).count();
        };
        // Everything below may throw -- a bad_alloc building the instance
        // on a large model included.  A lane that fails yields no
        // candidate; it never unwinds into the pass that joins it.
        try
          {
            // fresh thread: threads = 1 is this thread's own scheduler
            std::unique_ptr<PadmProblem> problem =
              build_padm_instance(IntValue(1), L.build);
            problem->set_stop_flag(L.stop);
            if (!problem->stop_requested())
              {
                const Index n_duals = v_.data.num_ll_duals();
                const bool seed_first = !L.seed_duals;
                const RealVector& root = *L.root_point;
                RealVector seed;
                if (seed_first)
                  seed.assign(root.begin(),
                              root.begin() + v_.data.num_primal_vars);
                else
                  seed.assign(root.begin() + v_.first_dual_var_idx,
                              root.begin() + v_.first_dual_var_idx + n_duals);

                const bool user_penalty =
                  heur_.options.padm_root.initial_penalty > Real(0);
                const bool scale_aware = L.scale_aware;
                PadmRunSpec spec;
                spec.seed = &seed;
                spec.seed_first = seed_first;
                spec.penalty_auto =
                  user_penalty ? Real(0) : padm_penalty_auto();
                spec.penalty0 = user_penalty
                  ? heur_.options.padm_root.initial_penalty
                  : (scale_aware ? spec.penalty_auto : Real(1));
                // A rescue shares this run's work account and global
                // deadline, including replacement model construction.
                spec.rescue = !user_penalty && !scale_aware;
                spec.time_cap = L.time_cap;
                spec.wall_anchor = L.wall_anchor;
                spec.wall_left = L.wall_left;
                // Under work budgets a lane has no wall cap of its own,
                // whether it runs beside the chain at -j >= 2 or as the
                // opt-in sequential lane at -j 1: only the global deadline
                // can truncate it.  Wall mode keeps the historical relative
                // wall guard.
                const Real lane_cap = det_effort()
                  ? std::numeric_limits<Real>::infinity()
                  : std::max(Real(1), kLaneWallFactor * L.time_cap);
                spec.run_wall_cap = lane_cap;
                const Real wall_left_now = L.wall_left
                  - std::chrono::duration<Real>(
                      std::chrono::steady_clock::now()
                      - L.wall_anchor).count();
                spec.wall_cap = std::max(Real(0),
                  std::min(det_effort() ? wall_left_now
                                        : L.time_cap,
                           lane_cap - since_t0()));
                spec.effort_left = L.effort_left;
                spec.threads = IntValue(1);
                spec.build = L.build;
                spec.stop = L.stop;
                spec.clamp_every = true;
                // "[padm-dual-first]" -> "padm-dual-first-dbg"
                const std::string tag(L.tag);
                spec.dbg = tag.substr(1, tag.size() - 2) + "-dbg";
                if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
                  std::cerr << "[" << spec.dbg << "] mip_1st="
                            << (problem->first_block_is_mip() ? 1 : 0)
                            << " budget=" << L.time_cap
                            << "s wall_cap=" << spec.run_wall_cap << "s\n";
                Real lane_best = std::numeric_limits<Real>::infinity();
                PadmRunResult res =
                  padm_run_core(problem, spec, lane_best, t0);
                cand.effort = res.effort;
                cand.wall_cut = res.wall_cut;
                cand.stop = res.stop;
                if (res.found)
                  {
                    cand.found = true;
                    cand.obj   = res.obj;
                    cand.xy    = std::move(res.xy);
                    cand.duals = std::move(res.duals);
                  }
              }
          }
        catch (...)
          {
            cand.found = false;
            cand.obj = Real(1e300);
            cand.xy.clear();
            cand.duals.clear();
          }
        // the instance is gone by here: its teardown is lane time too
        cand.secs = since_t0();
        return cand;
      }

      void
      KktHeuristics::padm_run_node(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in)
      {
        // With the built-in ROOT heuristics or root PADM off no root PADM run
        // built the persistent instance; node PADM is not a root heuristic,
        // so it builds the instance at its first run instead (prepare below).
        const bool lazy_build =
          (!heur_.latches.builtin_root_ || !heur_.options.padm_root.root)
          && !heur_.padm.problem
          && !heur_.padm.padm_lazy_failed_;
        node_heur_scaffold(
          heur_.options.padm_root.node_freq > 0
            && (bool(heur_.padm.problem) || lazy_build), data_out,
          "[padm-node]", heur_.padm.padm_node_,
          [&] {
            // no dedup: PADM re-seeds from every point
            if (!heur_.padm.problem)
              {
                // latched: a build that fails is not retried every fire
                try { ensure_padm_problem(); }
                catch (const std::exception&) {}
                if (!heur_.padm.problem)
                  {
                    heur_.padm.padm_lazy_failed_ = true;
                    return false;
                  }
                // the opening penalty padm_run_root would have left behind
                const bool user_penalty =
                  heur_.options.padm_root.initial_penalty > Real(0);
                heur_.padm.padm_penalty0_ = user_penalty
                  ? heur_.options.padm_root.initial_penalty
                  : padm_penalty_auto();
              }
            return bool(heur_.padm.problem);
          },
          [&](Real pool, Real& injected_obj) -> int {
            RealVector node_primals(v_.data.num_primal_vars);
            for (Index v = 0; v < v_.data.num_primal_vars; ++v)
              node_primals[v] = data_out->mip_solution[v];

            // pin the objective cut to the incumbent: any point PADM finds
            // below it is an improvement by construction
            const Real ub = data_out->mip_primal_bound;
            const bool have_ub = std::fabs(ub) < Real(1e30);
            if (have_ub)
              heur_.padm.problem->add_or_update_objective_cut(
                ub - Real(1e-4) * std::max(Real(1), std::fabs(ub)));

            // BEERS_PADM_NODE_TRACE: per-run start-point census and outcome
            // (complementarity of the published node point, PADM result).
            static const bool trace_on =
              ::beers::util::beers_env_on("BEERS_PADM_NODE_TRACE", false);
            double tr_obj = 0, tr_maxprod = 0, tr_lmass = 0;
            long tr_both = 0, tr_lnz = 0, tr_snz = 0;
            if (trace_on)
              {
                const auto& lp = v_.model.getLp();
                for (Index v = 0; v < Index(lp.num_col_) &&
                       v < Index(data_out->mip_solution.size()); ++v)
                  tr_obj += lp.col_cost_[v] * data_out->mip_solution[v];
                for (size_t k = 0; k < v_.compl_pairs.size(); ++k)
                  {
                    const auto& p = v_.compl_pairs[k];
                    const double x = data_out->mip_solution[p.first];
                    const double s = v_.compl_at_upper[k]
                      ? double(v_.compl_bound_val[k]) - x
                      : x - double(v_.compl_bound_val[k]);
                    const double l = std::fabs(data_out->mip_solution[p.second]);
                    tr_lmass += l;
                    if (l > 1e-6) ++tr_lnz;
                    if (std::fabs(s) > 1e-6) ++tr_snz;
                    if (l > 1e-6 && std::fabs(s) > 1e-6) ++tr_both;
                    tr_maxprod = std::max(tr_maxprod, std::fabs(s) * l);
                  }
              }
            const auto padm_t0 = std::chrono::steady_clock::now();
            const long long clamp_hits0 =
              heur_.padm.problem->clamp_hits();
            const bool had_point = heur_.facts.point_in_hand(ub);
            PadmNodeSolver padm(*heur_.padm.problem);
            typename PadmNodeSolver::Options padm_options;
            // The wall-clock budget this run would have got.  The time limit
            // is frequently the binding stop, so deterministic mode must
            // REPLACE it with an equivalent budget (same seconds converted
            // to synthetic ticks) rather than drop it.
            // (measurement: docs/determinism.md)
            const Real padm_budget_secs =
              heur_.budget.heur_budget(pool - heur_.padm.padm_node_.secs,
                                       Real(1), data_out);
            // Deterministic mode has no relative wall cap: the global
            // deadline is the only wall stop, so the work budget must bind
            // inside a block solve too.  Judged only between solves, one
            // block solve ran to the deadline (neos-1337307_0_100: 288 s of
            // node heuristics in 2 runs).  How hard it binds depends on
            // whether the search already holds an incumbent (the MIP's
            // primal bound at this callback, deterministic in serial det
            // mode):
            //  - with one, PADM's point is only an improvement candidate:
            //    clamp at the remaining budget (factor 1);
            //  - without one, the point is worth finishing, and a PADM block
            //    LP is a penalty subproblem, not the node relaxation, so its
            //    being hard says nothing about the tree: only the safety
            //    clamp kNodePadmSafetyClampFactor x the remaining budget,
            //    which normal LP block solves never reach.  A MIP 1st block
            //    reaches any budget it is given (one solve took 37 s without
            //    a point on neos-950242_0_100 under -r mip-lp), so it gets
            //    factor 1 too (docs/heuristics.md, "PADM with MIP blocks").
            // (docs/determinism.md, "Node-PADM work budget")
            const double padm_budget_ticks = det_effort()
              ? double(padm_budget_secs) * det_ticks_per_sec() : 0.0;
            const double padm_clamp_factor =
              have_ub || heur_.padm.problem->first_block_is_mip()
                ? 1.0 : kNodePadmSafetyClampFactor;
            padm_options
              .time_limit(det_effort()
                ? std::max(Real(0), heur_.budget.wall_left(data_out))
                : padm_budget_secs)
              .tick_limit(padm_budget_ticks)
              .clamp_every_solve(det_effort())
              .clamp_factor(padm_clamp_factor)
              .max_iteration(IntValue(20))
              .initial_penalty_param(heur_.padm.padm_penalty0_)
              .terminate_first_feasible(false)
              .objective_cut(false)
              .compute_hpr_bound(false)
              .strong_duality_error_tol(Real(1e-8));
            padm.warmstart_1st(node_primals);
            try
              {
                padm.solve(padm_options);
              }
            catch (const std::exception&)
              {
                // Charge the pool anyway: returning without charging would
                // let a persistently-throwing node PADM burn wall time at
                // every cadence fire while never draining the pool meant to
                // stop it.  Capped at this run's budget: a throw before
                // resume() leaves ticks_used() covering the PERSISTENT
                // problem's whole tick history, and the cap keeps the charge
                // to this run's cost.
                const Real failed_raw =
                  Real(effort_secs(padm.ticks_used(), padm_t0));
                const Real failed_secs =
                  std::max(Real(0), std::min(failed_raw, padm_budget_secs));
                heur_.padm.padm_node_.secs += failed_secs;
                ++heur_.padm.padm_node_.runs;
                heur_.results.tally_run(
                  "padm-node", failed_secs,
                  std::chrono::duration<Real>(
                    std::chrono::steady_clock::now() - padm_t0).count(),
                  false, MipHeuristicTally::kOwn, had_point,
                  MipHeuristicTally::kNodePool);
                return -1;  // aborted: no cadence bookkeeping
              }

            // Charge the pool the work this run actually did, converted to
            // the seconds the pool is denominated in.  ticks_used() is
            // measured, proportional to real cost, and reproducible.
            // (flat-nominal-charge dead end: docs/determinism.md)
            const Real padm_secs = Real(effort_secs(padm.ticks_used(),
                                                    padm_t0));
            heur_.padm.padm_node_.secs += padm_secs;
            ++heur_.padm.padm_node_.runs;
            if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
              std::cout << "[padm-node-dbg] run=" << heur_.padm.padm_node_.runs
                        << " incumbent=" << (have_ub ? 1 : 0)
                        << " clamp=" << (det_effort() ? padm_clamp_factor : 0.0)
                        << "x clamp_hits="
                        << (heur_.padm.problem->clamp_hits()
                            - clamp_hits0)
                        << " budget_ticks=" << padm_budget_ticks
                        << " ticks_used=" << padm.ticks_used()
                        << " iters=" << padm.iteration()
                        << " limit="
                        << PadmNodeSolver::stop_limit_name(padm.stop_limit())
                        << " charged=" << padm_secs << "s wall="
                        << std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - padm_t0).count()
                        << "s confirmations_skipped="
                        << padm.confirmations_skipped() << "\n";

            if (trace_on)
              std::fprintf(stderr,
                "[padm-node-trace] run=%lld nodes=%lld depth=%lld ub=%.10g "
                "ptobj=%.10g pairs=%zu both=%ld lnz=%ld snz=%ld lmass=%.6g "
                "maxprod=%.3g budget=%.4g penalty0=%.4g | it=%lld status=%d "
                "stop=%s pupd=%lld best=%.10g ticks=%.4g effort=%.4g wall=%.4g\n",
                (long long)heur_.padm.padm_node_.runs,
                (long long)data_out->mip_node_count,
                (long long)data_out->mip_node_depth, double(ub), tr_obj,
                v_.compl_pairs.size(), tr_both, tr_lnz, tr_snz, tr_lmass,
                tr_maxprod, double(padm_budget_secs),
                double(heur_.padm.padm_penalty0_), (long long)padm.iteration(),
                int(padm.status_code()),
                PadmNodeSolver::stop_limit_name(padm.stop_limit()),
                (long long)padm.penalty_updates(),
                double(padm.best_upper_bound()), padm.ticks_used(),
                double(padm_secs),
                std::chrono::duration<double>(
                  std::chrono::steady_clock::now() - padm_t0).count());
            const RealVector xy = padm.primal_solution();
            const RealVector& duals = padm.incumbent_solution_2nd();
            const bool improved = padm.best_upper_bound() < Real(1e40)
              && (!have_ub || padm.best_upper_bound() < ub)
              && Index(xy.size()) >= v_.data.num_primal_vars
              && Index(duals.size()) == v_.data.num_ll_duals();
            bool injected = false;
            if (improved)
              injected = inject_padm_point(xy, duals, data_in, "[padm-node]");
            injected_obj = padm.best_upper_bound();
            // Heuristics report: the pool charge above is the run's effort.
            heur_.results.tally_run(
              "padm-node", padm_secs,
              std::chrono::duration<Real>(
                std::chrono::steady_clock::now() - padm_t0).count(),
              improved, padm_stop(padm, padm_options,
                                  heur_.padm.problem->clamp_hits()
                                    > clamp_hits0),
              had_point, MipHeuristicTally::kNodePool);
            if (injected)
              heur_.results.tally_accepted("padm-node", injected_obj);
            return injected ? 1 : 0;
          });
      }


      bool
      KktHeuristics::inject_padm_point(const RealVector& xy, const RealVector& duals,
                          HighsCallbackInput* data_in, const char* tag)
      {
        // Integer columns: a fractional point would pass setSolution (kOk
        // means "recorded", not "feasible") and be rejected later by
        // solutionFeasible.  It is a PRIMAL fault, out of the dual repair's
        // reach, so refusing it here can never discard a rescuable point --
        // and it saves the certification.
        data_in->user_solution_source = HeuristicReport::source_for_tag(tag ? tag : "");
        if (!point_integral(xy))
          {
            if (::beers::util::beers_verbose())
              std::cout << tag << " point fractional on the model's integer "
                        << "columns; skipping injection\n";
            return false;
          }

        RealVector sol = assemble_kkt_solution(xy, duals);

        // Diagnostic (BEERS_PADM_DEBUG): how far the candidate's DUAL block
        // falls outside the KKT model's dual column bounds.  A nonzero count
        // here is the user-solution gate's "bound = ..." violation before it
        // happens, attributed to PADM -- the measurement that says whether
        // apply_padm_dual_bounds is doing anything on this instance.
        if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
          {
            const Index n_duals = v_.data.num_ll_duals();
            // split the misses by cause: a column LL presolve PINNED to 0 vs
            // any other dual-block tightening (the closed form,
            // the SD-exact M_v).  Both are adopted by
            // apply_padm_dual_bounds; the split says which source was biting.
            std::vector<char> is_pin(n_duals, 0);
            for (Index k : v_.ll_presolve.pinned_dual_ids())
              if (k >= 0 && k < n_duals) is_pin[k] = 1;
            Index n_viol = Index(0), n_viol_pin = Index(0);
            Real  max_viol = Real(0);
            for (Index k = 0; k < n_duals; ++k)
              {
                const Index col = v_.first_dual_var_idx + k;
                const Real v = std::max(
                  ::beers::util::hgs_lb(v_.model, col) - sol[col],
                  sol[col] - ::beers::util::hgs_ub(v_.model, col));
                if (v > Real(1e-9))
                  {
                    ++n_viol;
                    if (is_pin[k]) ++n_viol_pin;
                    max_viol = std::max(max_viol, v);
                  }
              }
            std::cout << tag << " dual-bound check: " << n_viol
                      << " column(s) out of bounds (" << n_viol_pin
                      << " LL-presolve pins), max " << max_viol << "\n";
          }

        // No report on a negative verdict.  trySolution now runs the full
        // certification gate, and that gate already emits the ONLY useful
        // description of the failure -- the "User-supplied solution has ...
        // violations: bound / integrality / row / complementarity (dual
        // re-derivation: ...)" warning, with the actual numbers, from
        // HighsMipSolverData.  A second line here says less than that one and
        // describes a condition that no longer exists: it read "HiGHS rejected
        // the solution vector" back when this call was setSolution, which
        // merely RECORDED the point and could only fail on a malformed vector.
        return data_in->trySolution(HighsInt(sol.size()), sol.data());
      }

      void
      KktHeuristics::split_kkt_solution(const RealVector& full,
                         RealVector& xy, RealVector& duals) const
      {
        const Index n_primal = v_.data.num_primal_vars;
        const Index n_duals = v_.data.ll_num_primal_constraints
          + v_.data.ll_num_var_with_lb + v_.data.ll_num_var_with_ub;
        if (Index(full.size()) < v_.first_dual_var_idx + n_duals)
          { xy.clear(); duals.clear(); return; }
        xy.assign(full.begin(), full.begin() + n_primal);
        duals.assign(full.begin() + v_.first_dual_var_idx,
                     full.begin() + v_.first_dual_var_idx + n_duals);
      }

      KktHeuristics::RealVector
      KktHeuristics::assemble_kkt_solution(const RealVector& xy, const RealVector& duals)
      {
        RealVector sol(::beers::util::hgs_num_vars(v_.model), Real(0));
        for (Index v = 0; v < v_.data.num_primal_vars; ++v)
          sol[v] = xy[v];
        const Index n_duals = v_.data.num_ll_duals();
        for (Index k = 0; k < n_duals; ++k)
          sol[v_.first_dual_var_idx + k] = duals[k];

        // bilevel_sd_exact_row fired: fill the product columns of the exact
        // rows directly from the incoming xy/duals -- no LP solve, no side
        // model.  The list is empty otherwise.
        for (const auto& pr : v_.sd_exact_products)
          sol[pr.col] = (duals[pr.row] - pr.lo)
                        * (pr.complemented ? Real(1) - xy[pr.x_col]
                                           : xy[pr.x_col]);
        // No other auxiliary column exists: bound pairs sit on y directly
        // and the model carries no z auxiliaries (the static lin_sd block is
        // deleted), so the primal and dual copies above and the products are
        // the whole point.

        return sol;
      }

  } // namespace core
} // namespace beers
