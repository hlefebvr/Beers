// -----------------------------------------------------------------------------
/// @file
/// @brief  PadmDriver: PADM (beers/padm) as a KKT heuristic -- the build of
///         a PADM instance on the KKT model's facts (certified integer
///         columns, dual and effective bounds), the persistent instance,
///         the root runs (from the root point, the lifted point and the
///         alternate seed), the cold root lanes, and node PADM with its
///         node scaffold.  It holds its own engine state (PadmState), the
///         point the completion hands it (GreedySeed, read only), the
///         shared budget, latches, results, options and facts, and the
///         candidate injector.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_PADM_DRIVER_H
#define BEERS_PADM_DRIVER_H 1

#include <atomic>
#include <chrono>
#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "Highs.h"

#include <beers/core/candidate_injector.h>
#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_engine_state.h>
#include <beers/core/heuristic_facts.h>
#include <beers/core/heuristic_latches.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/heuristic_results.h>
#include <beers/core/kkt_reformulation.h>
#include <beers/padm/padm_heuristic.h>
#include <beers/padm/padm_reformulation.h>

namespace beers
{
  namespace core
  {
    class PadmDriver
    {
    public:
      using Real          = KktReformulation::Real;
      using IntValue      = KktReformulation::IntValue;
      using Dimension     = KktReformulation::Dimension;
      using Count         = KktReformulation::Count;
      using Index         = KktReformulation::Index;
      using RealVector    = KktReformulation::RealVector;
      using PadmProblem   = beers::padm_heuristic::PadmReformulation;
      using PadmSolver    = beers::padm_heuristic::PadmHeuristic;
      // node runs re-fire on the tree cadence but are the same concrete
      // heuristic as the root run.
      using PadmNodeSolver = PadmSolver;

      PadmDriver(const KktView& v, PadmState& padm,
                 const GreedySeed& greedy_seed, HeuristicBudget& budget,
                 HeuristicLatches& latches, HeuristicResults& results,
                 const HeuristicOptions& options,
                 const HeuristicFacts& facts, CandidateInjector& injector)
        : v_(v), padm_(padm), greedy_seed_(greedy_seed), budget_(budget),
          latches_(latches), results_(results), options_(options),
          facts_(facts), injector_(injector)
      {}

      // The primal columns the B&B model carries as INTEGER after build --
      // the linking columns enable_sd_exact_mode declared binary
      // (declare_linking_binary) and MIP-LP's integer upper level,
      // which can be strictly smaller than the source file's integer
      // columns (e.g. only the LINKING leader vars certify, not the whole
      // leader).  model_ is the single source of truth here; reading source
      // integrality off data_ instead would over-constrain the heuristics
      // on instances where nothing certifies.
      std::vector<Index>
      certified_integer_primal_cols() const;

      // Impose the certified integrality on PADM's 1st block, so the
      // alternation produces integer-feasible linking vars natively instead
      // of fractional points the injection gate discards.  DEFAULT, no knob.
      // (decision record 2026-08-04 + rationale: docs/heuristics.md)
      void
      apply_padm_integrality(PadmProblem& p) const;

      // Hand PADM's 2nd block the KKT model's DUAL COLUMN BOUNDS.
      //
      // PADM's 2nd block IS the lower-level dual block -- same ModelBuilder,
      // same InstanceData, offset 0 -- but it is built free-ranged, so it
      // knows none of the dual-column facts model_ has committed by the time
      // the heuristics run:
      //   * LL presolve's dual-side ZERO PINS (apply_dual_side: dead rows,
      //     released bounds, duality-fixed opposite sides, elastic lambda
      //     0-pins; apply_dominated: C1.d dominated ubs), and
      //   * FINITE upper bounds -- derive_and_apply_lambda_bounds' closed
      //     form,
      //     and enable_sd_exact_mode's oracle column bound.
      //     (The stationarity-FBBT ubs -- C3 -- are now committed inside
      //     HPresolve, on the PRESOLVED model, so model_ no longer carries
      //     them and this copy does not see them; step 4 of the presolve
      //     rework maps presolved boxes back for every heuristic.)
      // Each says the model keeps ONE dual representative; a PADM candidate
      // carrying a discarded one is rejected at the user-solution gate on a
      // dual bound violation.  The repair LP can sometimes rebuild it, but
      // not always (its closure guard refuses on some models), and it is not
      // free either.
      //
      // WHOLESALE COPY rather than replaying the presolve appliers: the
      // appliers have side effects (they would double-count the presolve
      // statistics and re-decide the C1.d skips against the other model's
      // bounds, i.e. reintroduce the disagreement), and they cover only the
      // zero pins.  Reading the finished column bounds off model_ subsumes
      // every source above and picks up future ones for free.
      //
      // ORDERING: every one of those mechanisms runs inside build_model() or
      // the solver's setup phases, all of which complete before Highs::run()
      // and therefore before this callback-driven code builds any PADM
      // instance.  The bounds read here are final.
      //
      // SOUNDNESS SCOPE: some adopted bounds (the capacity/SD-exact M_v) are
      // optimality-valid, not globally valid -- they retain an optimum, not
      // every KKT point.  That is fine here because PADM's output is only
      // ever a CANDIDATE which addIncumbent re-certifies; see the fuller
      // note on PadmReformulation::restrict_dual_columns.
      void
      apply_padm_dual_bounds(PadmProblem& p) const;

      // The KKT model's dual column bounds, in 2nd-block order -- the
      // EFFECTIVE ones once adopted (adopt_effective_bounds).
      void
      padm_dual_bound_snapshot(RealVector& lb, RealVector& ub) const;

      // The effective primal-column boxes for PADM's 1st block; left empty
      // while no effective bounds were published.
      void
      padm_primal_bound_snapshot(RealVector& lb, RealVector& ub) const;

      // restrict_dual_columns plus its BEERS_PADM_DEBUG line.
      static void
      restrict_padm_duals(PadmProblem& p, const RealVector& lb,
                          const RealVector& ub, std::size_t num_pinned);

      void
      ensure_padm_problem();

      // Root PADM run from the published point (greedy seed + cut when one
      // is in hand).  `pass_best` is the best objective earlier engines of
      // the same pass handed PADM (greedy seed, an earlier PADM run): the
      // improvement rounds cut below min(own best, pass_best), and the run
      // lowers it to its own best on return.  Runs on the persistent
      // instance and owns the manager side effects (heur_spent_ charge,
      // heuristics-table row, the node-run penalty padm_penalty0_).
      // The main run records the instance's warm state after its first ADM
      // iteration; the alternate-seed run (`alt_seed`) starts from that
      // record, never from the main run's end state.
      HeurCandidate
      padm_run_root(const HighsCallbackOutput* data_out, Real& pass_best,
                    Real min_cap = Real(0),
                    const char* tag = "[padm-root]",
                    const char* row = "padm-root",
                    bool alt_seed = false);

      // What a PADM instance build reads off the KKT model: the certified
      // integer columns (apply_padm_integrality) and the dual column bounds
      // (apply_padm_dual_bounds).  Taken on the calling (MIP) thread, so a
      // build on another thread never reads model_.
      struct PadmBuildInputs
      {
        std::vector<Index> int_cols;
        RealVector dual_lb, dual_ub;
        std::size_t num_pinned = 0;   // LL-presolve zero pins (debug line)
        // Effective primal boxes for the 1st block; empty = none published.
        RealVector primal_lb, primal_ub;
      };
      PadmBuildInputs
      padm_build_inputs() const;

      // A fresh, fully built PADM instance on `threads` HiGHS threads, output
      // off unless BEERS_PADM_SOLVER_LOG.  `in` == nullptr reads the KKT
      // model directly (apply_padm_integrality / apply_padm_dual_bounds,
      // calling thread only); otherwise the prepared inputs are applied,
      // which is safe on any thread.
      std::unique_ptr<PadmProblem>
      build_padm_instance(IntValue threads, const PadmBuildInputs* in) const;

      // The scale-aware opening penalty 64 * max(1, ul) / max(1, ll), with
      // ul / ll the largest |coefficient| of the leader / follower
      // objective.  Reads data_ only.
      Real
      padm_penalty_auto() const;

      // Root PADM options for an effort budget `time_cap` (ticks under
      // BEERS_DETERMINISTIC), the wall stop `wall_cap` and the opening
      // penalty, plus the zero-alternation progress probe (BEERS_PADM_PROBE,
      // at most 10 s).  Shared by padm_run_root and padm_run_lane.
      PadmSolver::Options
      padm_root_options(Real time_cap, Real wall_cap, Real penalty0) const;

      // One root PADM run on the instance in `slot`, shared by the serial
      // run and the lanes.  The low-open stall rescue (rerun at
      // penalty_auto on a rebuilt instance when the run gave up in the
      // MAX_PENALTY_PARAM_REACHED stall without a point) replaces `slot`.
      // No manager state is touched: the caller records, charges and
      // packages the result.
      struct PadmRunSpec
      {
        const RealVector* seed = nullptr;   // warm start
        bool seed_first = true;             // warmstart_1st, else warmstart_2nd
        Real penalty0 = Real(1);
        Real penalty_auto = Real(64);
        bool rescue = false;                // low-open stall rescue armed
        Real time_cap = Real(0);            // effort budget, seconds
        Real wall_cap = Real(1);            // PADM time_limit, seconds
        Real effort_left = Real(0);         // bnb_time_left at the call
        // Wall seconds since the run's t0 the whole run -- stall rescue
        // included -- may take (+inf: none; the lanes set it).
        Real run_wall_cap = std::numeric_limits<Real>::infinity();
        // the -t wall deadline: wall_left seconds were left at wall_anchor
        std::chrono::steady_clock::time_point wall_anchor;
        Real wall_left = Real(0);
        bool cut = false;                   // re-arm this cut on a rescue
        Real cut_rhs = Real(0);
        IntValue threads = 1;               // rescue rebuild
        const PadmBuildInputs* build = nullptr;   // rescue rebuild inputs
        const std::atomic<bool>* stop = nullptr;  // rescue rebuild stop flag
        bool clamp_every = false;           // Options::clamp_every_solve
        // >= 0: the effort budget, seconds, once the run holds a point of
        // its own (Options::point_tick_limit), on a MIP 1st block under
        // BEERS_DETERMINISTIC; < 0: none
        Real point_cap = Real(-1);
        bool record_warm = false;           // Options::record_warm_state
        std::string dbg = "padm-root-dbg";  // BEERS_PADM_DEBUG line prefix
      };
      struct PadmRunResult
      {
        bool found = false;
        bool gave_up = false;       // an exception ended the run
        Real obj = Real(1e300);
        RealVector xy, duals;
        Real secs = Real(0);        // wall since `t0`
        Real effort = Real(0);      // deterministic work (wall otherwise)
        bool wall_cut = false;      // a wall limit, not the tick budget,
                                    // ended the run (StopLimit::WALL)
        // Why the run ended, for the heuristics report (padm_stop).
        MipHeuristicTally::Stop stop = MipHeuristicTally::kOwn;
        // The stall rescue ran: its share of `effort` and `secs` (the
        // report books it on its own row).
        bool rescued = false;
        Real rescue_effort = Real(0);
        Real rescue_secs = Real(0);
      };
      PadmRunResult
      padm_run_core(std::unique_ptr<PadmProblem>& slot, PadmRunSpec spec,
                    Real& pass_best,
                    std::chrono::steady_clock::time_point t0);

      // A lane's wall safety net, as a multiple of its tick budget in
      // seconds (see padm_run_lane): fires only when the tick calibration
      // mis-rates the lane's work by more than 2x (OR30x250-0.25_9.dat-0:
      // ~5x), or on a MIP 1st block or IPM init, which count no ticks.
      static constexpr double kLaneWallFactor = 2.0;

      // Node PADM without an incumbent, deterministic mode: the per-block-
      // solve tick clamp is only a SAFETY clamp at this multiple of the
      // run's remaining work budget (Options::clamp_factor).  Normal block
      // solves finish far below it, so they finish exactly as without a
      // clamp; a runaway solve (neos-1337307_0_100: a
      // primal 1st block refactorizing every ~3.4 iterations) is still
      // stopped.  With an incumbent the clamp is the budget itself (1x), and
      // so it is for a MIP 1st block, which reaches any budget it is given.
      // (measurements: docs/determinism.md, "Node-PADM work budget")
      static constexpr double kNodePadmSafetyClampFactor = 5.0;

      // A root PADM LANE: a COLD run on its own instance, from the root LP
      // point alone -- no greedy warm start, no objective cut, no warm
      // bases.  `seed_duals` seeds the root duals (warmstart_2nd, the
      // alternation opens on the primal block), else the root primal
      // (warmstart_1st); `scale_aware` opens at padm_penalty_auto, else at
      // the low value 1.  `root_point` and `build` point at ONE copy owned
      // by the pass (read-only while the lanes run).
      struct PadmLaneSpec
      {
        bool seed_duals = false;
        bool scale_aware = false;
        const char* tag = "";
        const RealVector* root_point = nullptr;  // published KKT root LP point
        Real time_cap = Real(0);    // effort budget, seconds
        Real effort_left = Real(0); // bnb_time_left at launch
        std::chrono::steady_clock::time_point wall_anchor;  // as PadmRunSpec
        Real wall_left = Real(0);
        const PadmBuildInputs* build = nullptr;
        const std::atomic<bool>* stop = nullptr;
      };
      // Thread-safe by construction: reads data_ and the options (both fixed
      // during the pass) and the spec, builds and destroys its own
      // instance on the calling thread (threads = 1: run it on a fresh
      // thread, whose HiGHS scheduler is its own), prints nothing to
      // std::cout, and touches no manager state -- no PadmState::problem, no
      // heur_spent_, no heuristics-table row, no injection.  Every failure,
      // bad_alloc included, returns an empty candidate.
      HeurCandidate
      padm_run_lane(const PadmLaneSpec& spec);

      // A lane's spec, on the calling (MIP) thread: the published root
      // point, the budget (the pass-entry soft pool heur_pool_, or the -P
      // time limit when one is set, through heur_budget), the -t wall
      // anchor, the build inputs and the stop flag.
      PadmLaneSpec
      padm_lane_spec(const HighsCallbackOutput* data_out, bool seed_duals,
                     bool scale_aware, const char* tag,
                     const std::atomic<bool>* stop,
                     const RealVector& root_point,
                     const PadmBuildInputs& build) const;

      // Node-level PADM: re-invoked on the persistent instance from the LP
      // point the fork publishes every node_freq-th open node (Dive origin).
      // Budgeted: cumulative wall pool (5% of the B&B limit), tight
      // iteration cap, exponential backoff after non-improving runs.
      // INVARIANT: the incumbent-pinned objective cut is the ONLY
      // restriction a node run applies -- nothing here may leave the shared
      // persistent instance restricted; anything added that CAN restrict it
      // must restore that property itself.
      // (node-pattern localization removal record: docs/heuristics.md)
      void
      padm_run_node(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in);

      // Shared scaffold of the node heuristics (padm/round):
      // published-point check, cumulative wall pool (5% of the B&B limit),
      // skip cadence with exponential backoff after dry runs, and the
      // injected/dry bookkeeping plus the one-line report.  Engine-specific
      // work lives in two callables:
      //   prepare()             engine setup + dedup, run after the
      //                         pool/cadence gates; false = skip silently
      //                         (nothing charged, no cadence bookkeeping).
      //   invoke(pool, obj)     run the engine within its budget, charge
      //                         cadence.secs, bump cadence.runs, attempt
      //                         the injection.
      //                         Returns >0 injected (obj = injected
      //                         objective, for the log), 0 dry, <0 aborted
      //                         (pool charged, but NO backoff bookkeeping --
      //                         the padm throw path's semantics).
      void
      node_heur_scaffold(bool enabled, const HighsCallbackOutput* data_out,
                         const char* tag, NodeCadence& cadence,
                         const std::function<bool()>& prepare,
                         const std::function<int(Real, Real&)>& invoke);

    private:
      const KktView v_;
      PadmState& padm_;
      // The completion's point, PADM's warm start and objective cut
      // (padm_run_root); written by the root pass.
      const GreedySeed& greedy_seed_;
      HeuristicBudget& budget_;
      HeuristicLatches& latches_;
      HeuristicResults& results_;
      const HeuristicOptions& options_;
      const HeuristicFacts& facts_;
      CandidateInjector& injector_;
    }; // class PadmDriver
  } // namespace core
} // namespace beers

#endif // BEERS_PADM_DRIVER_H
