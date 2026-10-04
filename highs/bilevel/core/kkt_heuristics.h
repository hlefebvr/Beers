// -----------------------------------------------------------------------------
/// @file
/// @brief  Heuristics orchestration for the KKT reformulation, driven by
///         the MIP core through HighsMipHeuristicHook (run_heuristics):
///         the root chain (greedy follower-response completion, its polish,
///         PADM, the alternate-seed re-runs, DVS) on the first root LP
///         point, the cheap per-separation-round lane, the once-per-seed
///         end-of-root re-run, the node-level re-fires with
///         their budget/backoff scaffolding, candidate injection/polish,
///         and the heur_results_ reporting.
///
///         Component class: KktHeuristics owns no state -- it holds a
///         reference to the KktReformulation it works on (which declares
///         friendship) and is instantiated ephemerally by the thin
///         forwarders that remain in KktReformulation, so every heuristic
///         entry point keeps its original signature and call sites.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_KKT_HEURISTICS_H
#define HIGHS_BILEVEL_KKT_HEURISTICS_H 1

#include <atomic>
#include <chrono>
#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <vector>

// HiGHS types for the user-solution callback (PADM root heuristic)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-parameter"
#include "Highs.h"
#pragma clang diagnostic pop

#include "mip/HighsMipHeuristicHook.h"

// The complete KktReformulation: KktHeuristics names its (private, friend-
// accessible) nested types -- HeurCandidate, SdExactLink, ComplKind,
// PadmProblem, ... -- in these declarations, which requires the full type, not
// a forward declaration.  This is one-directional: kkt_reformulation.hpp no
// longer includes this header (it forward-declares KktHeuristics for the friend
// and its two forwarder bodies live in kkt_heuristics.cpp), so the include
// cycle the old class template existed to break is gone.
#include <bilevel/core/kkt_reformulation.h>
#include <bilevel/padm/padm_heuristic.h>

namespace highs::bilevel
{
  namespace core
  {
    using RelaxationMode = highs::bilevel::padm_heuristic::RelaxationMode;

    // The component works through the owner's members (friendship): all
    // heuristic state (padm_opts_, heur_results_, the node budgets and
    // backoffs, the cached PADM problem, greedy/rounding engines)
    // stays declared on the Reformulation, so the split moves CODE, not
    // data.  A plain class holding a fat reference to the complete
    // KktReformulation (compare HighsPrimalHeuristics / HighsMipSolverData&):
    // the bodies, in kkt_heuristics.cpp, see the complete owner type.
    //
    // LIFETIME RULE: instances are EPHEMERAL temporaries built by the
    // forwarders.  Any lambda in these bodies that captures [this] captures
    // the temporary -- today every such lambda is consumed synchronously
    // within its own call (async futures .get() in scope, publish/snapshot
    // passed synchronously), which is why this is sound.  NEVER let one
    // escape the call (stored callback, detached thread): that is a
    // use-after-destroy.  Long-lived callbacks (setup_root_heuristics)
    // stay on KktReformulation for exactly this reason.
    class KktHeuristics
    {
    public:
      explicit KktHeuristics(KktReformulation& r) : r_(r) {}

      // the owner's vocabulary, so the moved bodies read unchanged
      using Real          = KktReformulation::Real;
      using IntValue      = KktReformulation::IntValue;
      using Dimension     = KktReformulation::Dimension;
      using Count         = KktReformulation::Count;
      using Index         = KktReformulation::Index;
      using RealVector    = KktReformulation::RealVector;
      using IndexVector   = KktReformulation::IndexVector;
      using SparseVector  = KktReformulation::SparseVector;
      using InstanceData  = KktReformulation::InstanceData;
      using ComplPair     = KktReformulation::ComplPair;
      using ComplKind     = KktReformulation::ComplKind;
      using PadmProblem   = KktReformulation::PadmProblem;
      using PadmSolver    = KktReformulation::PadmSolver;
      using PadmNodeSolver = KktReformulation::PadmNodeSolver;
      using GreedyHeuristic = KktReformulation::GreedyHeuristic;
      using HeurCandidate = KktReformulation::HeurCandidate;
      using SdExactLink   = KktReformulation::SdExactLink;
      using CoutSilencer  = KktReformulation::CoutSilencer;


      // The primal columns the B&B model carries as INTEGER after build --
      // exactly the structurally certified set (enable_sd_exact_mode's
      // binarize_linking_vars today, MIP-LP's integer upper level later),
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
      //     add_exact_sd_row's oracle/capacity M_v column bound, and
      //     compute_slater_dual_bounds under HBS_SLATER=apply.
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
      //
      // Gate HBS_PADM_DUAL_BOUNDS, default on.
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

      // Adopt the MIP core's effective original-column boxes (published
      // through the hook while complementarity pairs are alive) as the
      // EFFECTIVE KKT bounds = model_ bounds intersected with them, once, at
      // the first call that carries them.  Intersection only: never looser
      // than model_.  The validity argument (every presolve-committed bound
      // is a feasibility consequence while dual reductions are blocked) is
      // stated where they are computed,
      // HighsMipSolverData::computeEffectiveOrigBounds.
      void
      adopt_effective_bounds(const HighsCallbackOutput* data_out);

      // Effective bound of KKT column `col` (model_'s when none adopted).
      Real eff_lb(Index col) const;
      Real eff_ub(Index col) const;

      // restrict_dual_columns plus its HBS_PADM_DEBUG line.
      static void
      restrict_padm_duals(PadmProblem& p, const RealVector& lb,
                          const RealVector& ub, std::size_t num_pinned);

      void
      ensure_padm_problem();

      // ---- Solver-driven heuristic entry (HighsMipHeuristicHook) ----------
      //
      // The MIP core invokes run_heuristics at its native heuristic call
      // points (mip/HighsMipHeuristicHook.h), publishing the postsolved LP
      // point for each in data_out->mip_solution.  The user-solution
      // callback is no longer the mechanism -- KktReformulation installs an
      // adapter (heur_hook_) through Highs::setMipHeuristicHook -- but the
      // injection channel is unchanged: candidates go through
      // data_in->trySolution / setSolution with the solver's certifier
      // installed for the duration of the call.
      void
      run_heuristics(const HighsMipHeuristicCallPoint call_point,
                     const HighsCallbackOutput* data_out,
                     HighsCallbackInput* data_in);

      // Two published points count as the same SEED when no coordinate
      // moved beyond the MIP feasibility tolerance -- the same test (and
      // tolerance) the publisher applies before offering an alternate root
      // point, so "the seed moved" means the same thing on both sides.
      bool
      seed_differs(const RealVector& a, const RealVector& b) const;

      // kFirstRootLp: the full root portfolio, on the PLAIN root LP optimum
      // before any separation.  Once per solve -- a restart re-enters the
      // root and re-fires this call point, but the portfolio does not run
      // twice (the pre-hook behaviour of the end-of-root latch, kept).
      void
      root_lp_heuristics(const HighsCallbackOutput* data_out,
                         HighsCallbackInput* data_in);

      // kRootDone, the legacy end-of-root timing.  The portfolio has
      // normally already run at kFirstRootLp; "once" is deliberately once
      // per SEED, not once per solve: when root separation MOVED the root
      // point and the solver still has no incumbent, the portfolio gets a
      // second pass from the cut-strengthened vertex (that vertex is what
      // the pre-hook behaviour warm-started from, so instances whose
      // heuristics only succeed there keep succeeding).  With an incumbent,
      // or with an unmoved seed (the no-root-cuts default path), this is a
      // no-op and the solve pays nothing extra.
      void
      root_done_heuristics(const HighsCallbackOutput* data_out,
                           HighsCallbackInput* data_in);

      // The legacy end-of-root body, unchanged.
      void
      root_done_portfolio(const HighsCallbackOutput* data_out,
                          HighsCallbackInput* data_in);

      // Deterministic fingerprint of a point, for the [round2-diff]
      // diagnostic below: FNV-1a over the raw bit patterns, so "the same
      // point" means bit-identical and nothing weaker.
      static unsigned long long
      vec_fingerprint(const RealVector& v);

      // HBS_ROUND2_DIFF: one line per rounding FIRE with the fingerprints of
      // its input and output, so fires can be compared without a debugger.
      // This is the diagnostic that produced the producer-attribution the
      // rounding-lane decisions were made on.  stderr: a CoutSilencer
      // swallows cout on this path.
      static bool
      round2_diff_on();

      // kRootSepaRound: the cheap per-round lane, mirroring the native
      // randomizedRounding/shifting that run once per separation round.
      // The MIP side fires this only while no incumbent exists (the gate is
      // the throttle -- no cadence), so on any solve where the portfolio
      // already produced a point this never runs at all.  Producers: the
      // greedy follower COMPLETION and the LP-point rounding -- the two
      // whose cost is a handful of LP solves; PADM stays on the one-shot
      // portfolio passes.  A pair-side face dedup keeps a stalling
      // separation loop from paying twice for the same answer, and the
      // shared root pool -- re-grown with the separation work done so far,
      // same HBS_HEUR_POOL_K sizing -- bounds the lane's total spend.
      void
      sepa_round_heuristics(const HighsCallbackOutput* data_out,
                            HighsCallbackInput* data_in);

      // One full portfolio pass (greedy completion, polish, PADM, the
      // alternate-seed re-runs, the PADM lanes at -j >= 2, DVS, injection,
      // report table) from the point published in data_out->mip_solution.
      // Callers own the latch and the once-per-seed policy above.
      void
      root_portfolio_pass(const HighsCallbackOutput* data_out,
                          HighsCallbackInput* data_in);

      // Dual-vertex search (HBS_DVS, default off): pivot walk on the
      // follower's dual polyhedron from the best integral candidate among
      // cands[first..] whose objective is strictly below `beat`
      // (bilevel/core/dual_vertex_search.h).  Pushes a `tag` candidate and
      // a `row` table row ("[dvs-seeded]" / "dvs-seeded" from the chain,
      // "[dvs-lane]" / "dvs-lane" from a PADM lane point).
      void
      dvs_root(std::vector<HeurCandidate>& cands,
               const HighsCallbackOutput* data_out,
               std::size_t first = 0,
               Real beat = std::numeric_limits<Real>::infinity(),
               const char* tag = "[dvs-seeded]",
               const char* row = "dvs-seeded");
      // The root dual bound DVS may stop at (-inf when there is none).
      double dvs_stop_obj() const;
      // The solver's own optimality gap (mip_rel_gap): a point within it of
      // the root dual bound is what B&B would stop on.
      double opt_gap_tol() const;
      // True when `obj` is within the solver's own gap
      // max(opt_gap_tol() * |obj|, mip_abs_gap) of the root dual bound
      // (false without a usable bound or point): every root-primal-stack
      // heuristic skips / stops there (the heur_proves_optimal idiom).
      bool at_root_bound(double obj) const;
      // Deterministic-effort vs wall budget of a DVS call (det_effort()).
      void dvs_budget_mode(DualVertexSearch::Params& P,
                           const HighsCallbackOutput* data_out) const;
      // One DVS call on `z` (seeded when z_obj < inf, root-LP walk with the
      // feasibility phase otherwise): budget clamp, run, candidate `tag`,
      // heuristics-table `row`, cost line.  False when no budget was left.
      bool dvs_call(std::vector<HeurCandidate>& cands,
                    const HighsCallbackOutput* data_out,
                    DualVertexSearch::Params& P, const RealVector& z,
                    double z_obj, const char* tag, const char* row,
                    const char* src_tag = nullptr);
      // DVS seeded from the ROOT LP point instead of a feasible candidate
      // (min-gap vertex at the root LP = follower dual optimum at its
      // leader; elastic-gap feasibility phase when that pattern's pinned LP
      // is infeasible), so it can produce a first point.  row "dvs-rootlp":
      // HBS_DVS_ROOTLP, a portfolio lane AHEAD of PADM; row "dvs-nopoint":
      // HBS_DVS_NOPOINT (end of root, or early after a lane whose cold
      // start ran out) with a large cap, start presolve and dual-start IPM,
      // when the root portfolio found nothing.  Once per solve.
      void
      dvs_nopoint(const HighsCallbackOutput* data_out,
                   HighsCallbackInput* data_in, bool after_pass);
      // The fallback's cap: HBS_DVS_NOPOINT_TIME, default
      // min(30, 0.1 * time limit).
      double dvs_nopoint_cap() const;
      void
      dvs_from_rootlp(std::vector<HeurCandidate>& cands,
                 const HighsCallbackOutput* data_out,
                 double cap, bool presolve, bool ipm, const char* row);

      // kNode: the node-level re-fires (PADM re-solve / rounding polish)
      // on the published node LP point, HIGHS_USERSOL_NODE_FREQ
      // cadence -- the legacy Dive-origin body, unchanged.
      void
      node_heuristics(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in);

      // Lazy construction of the shared rounding instance.
      void
      ensure_rounding();

      // Shared scaffold of the node heuristics (padm/round):
      // published-point check, cumulative wall pool (5% of the B&B limit),
      // skip cadence with exponential backoff after dry runs, and the
      // injected/dry bookkeeping plus the one-line report.  Engine-specific
      // work lives in two callables:
      //   prepare()             engine setup + dedup, run after the
      //                         pool/cadence gates; false = skip silently
      //                         (nothing charged, no cadence bookkeeping).
      //   invoke(pool, obj)     run the engine within its budget, charge
      //                         secs_acc, bump runs, attempt the injection.
      //                         Returns >0 injected (obj = injected
      //                         objective, for the log), 0 dry, <0 aborted
      //                         (pool charged, but NO backoff bookkeeping --
      //                         the padm throw path's semantics).
      void
      node_heur_scaffold(bool enabled, const HighsCallbackOutput* data_out,
                         const char* tag, Real& secs_acc, Count& runs,
                         Count& seen, Count& backoff, Count& nonimp,
                         const std::function<bool()>& prepare,
                         const std::function<int(Real, Real&)>& invoke);

      // Node-level rounding: decode sigma from the published node LP point
      // (argmin -- branching has already pinned many pair sides at nodes,
      // so the decode is well supported there) and polish against the
      // GLOBAL model; a feasible polish below the incumbent is a global
      // improvement (the node point is only the sigma source, so no
      // subtree-validity concern).  Budgeted like padm_run_node: cumulative
      // wall pool, exponential backoff after dry runs, and a sigma dedup so
      // revisiting the same face never pays a second LP.
      void
      round_run_node(const HighsCallbackOutput* data_out,
                     HighsCallbackInput* data_in);

      // A candidate is only worth OFFERING if it is integral on the KKT
      // model's integer columns (SD-exact binarized leader, MIP-LP integer
      // upper level): the certification gate rejects a fractional point, and
      // the dual re-derivation cannot save it (integrality is a primal
      // fault).  Checking it here just avoids paying for that verdict.
      // Duals are never integer, so a partial xy vector covers every integer
      // column it needs to.
      bool
      point_integral(const RealVector& v) const;

      bool
      candidate_integral(const HeurCandidate& c) const;

      // Hand one candidate to the MIP side's acceptance gate and record what
      // it said.  trySolution returns the REAL verdict -- the same
      // certification (feasibility, and the dual re-derivation that rescues a
      // point whose only fault is its dual block) that decides whether the
      // point becomes an incumbent -- and disarms a rejected point, so a no
      // here costs nothing and the next candidate still gets its chance.
      //
      // Note what this deliberately does NOT do: it never inspects the
      // candidate's bounds or rows itself to predict the answer.  Predicting
      // would throw away exactly the candidates the repair exists to rescue
      // (a heuristic that solves the follower on its own returns a dual that
      // need not respect this model's dual-side presolve pins, and is
      // accepted after re-derivation).  The one gate that IS applied up
      // front -- integrality, inside inject_padm_point -- is on the PRIMAL
      // side, which no repair can reach, so it cannot discard a rescuable
      // point.
      bool
      try_candidate(HeurCandidate& c, HighsCallbackInput* data_in);

      // Manager injection: try candidates best-objective-first until one is
      // ACCEPTED.  A candidate the gate turns down no longer consumes the
      // injection -- before trySolution existed, "recorded" was read as
      // "accepted", so the first candidate offered spent the slot even when
      // the MIP side went on to discard it, and every better candidate
      // behind it was lost with no signal back here.  Fractional candidates
      // are skipped up front (candidate_integral).  The injected lane is
      // recorded for the report table's "used" star, which now means the
      // point that was actually taken.
      void
      inject_best(std::vector<HeurCandidate>& cands,
                  HighsCallbackInput* data_in,
                  Real entry_bound = Real(1e300));


      // Polish every found candidate: assemble its full KKT vector, decode
      // sigma from it (argmin -- exact on a KKT-consistent point) and solve
      // LP(sigma); keep the best strict improvement over the incumbent
      // candidate set.  Main thread, after all compute futures.
      // Polish ONE candidate -- `src`, which the caller has just produced.
      //
      // This scanned the whole `cands` vector until 2026-09-19, because it
      // originally ran ONCE at the end of the chain, where scanning was the
      // only way to see everything.  Moving it ahead of PADM kept that shape
      // and then needed two pieces of scaffolding to constrain it: index
      // WINDOWS, so a later call would not re-polish an earlier call's
      // candidates, and a PRODUCER GATE, so it would not polish PADM's.
      // Both were artifacts of scanning a vector instead of being handed the
      // point to work on -- and the windows coupled correctness to push
      // ORDER, which is how padm-root landed in a window that never opened on
      // instances with no SD alternate seed, silently voiding an ablation.
      //
      // Called where a greedy candidate is built, on that candidate -- from
      // the primary completion and the alternate-seed completion.
      //
      // NOT from the sepa lane, which also builds [greedy-sepa] candidates
      // with producer == kGreedy and has never polished them.  That predates
      // this design and is left alone deliberately: the lane is load-bearing
      // on biella1_0_100 (deleting it cost 18x there) and wiring a polish
      // into a per-separation-round lane is a behaviour change that wants its
      // own measurement, not a drive-by.
      // PADM's are never passed, so there is nothing to gate; nothing is seen
      // twice, so there is nothing to window.
      //
      // `cands` is read ONLY for the improvement bar: keep the polish when it
      // strictly beats the best INTEGRAL candidate in hand (a fractional one
      // carries a relaxation-grade objective that would block recording the
      // feasible point the polish produces).
      HeurCandidate
      polish_candidate(const HeurCandidate& src,
                       const std::vector<HeurCandidate>& cands,
                       const HighsCallbackOutput* data_out,
                       const char* tag = "[round-cand]");

      // Diagnostic (HBS_STRATCUT_DIAG): report the strategy-value family cut
      // violation at the LP solution the fork publishes (KKT root LP, then a
      // capped number of node LPs).  violation > 0 at a point means a family
      // cut is violated there -- i.e. re-separating the family at that point
      // (dynamically / at nodes) would tighten the bound; ~0 everywhere means
      // the family is at its closure and a richer family is needed.
      void
      stratcut_diag(const char* where, const HighsCallbackOutput* data_out);

      // Root PADM run from the published point (greedy seed + cut when one
      // is in hand).  `pass_best` is the best objective earlier engines of
      // the same pass handed PADM (greedy seed, an earlier PADM run): the
      // improvement rounds cut below min(own best, pass_best), and the run
      // lowers it to its own best on return.  Runs on the persistent
      // instance and owns the manager side effects (heur_spent_ charge,
      // heuristics-table row, the node-run penalty padm_penalty0_).
      HeurCandidate
      padm_run_root(const HighsCallbackOutput* data_out, Real& pass_best,
                    Real min_cap = Real(0),
                    const char* tag = "[padm-root]",
                    const char* row = "padm-root");

      // What a PADM instance build reads off the KKT model: the certified
      // integer columns (apply_padm_integrality) and, under
      // HBS_PADM_DUAL_BOUNDS, the dual column bounds
      // (apply_padm_dual_bounds).  Taken on the calling (MIP) thread, so a
      // build on another thread never reads model_.
      struct PadmBuildInputs
      {
        std::vector<Index> int_cols;
        bool dual_bounds = false;
        RealVector dual_lb, dual_ub;
        std::size_t num_pinned = 0;   // LL-presolve zero pins (debug line)
        // Effective primal boxes for the 1st block; empty = none published.
        RealVector primal_lb, primal_ub;
      };
      PadmBuildInputs
      padm_build_inputs() const;

      // A fresh, fully built PADM instance on `threads` HiGHS threads, output
      // off.  `in` == nullptr reads the KKT model directly
      // (apply_padm_integrality / apply_padm_dual_bounds, calling thread
      // only); otherwise the prepared inputs are applied, which is safe on
      // any thread.  `quiet` also overrides PADM_SOLVER_LOG
      // (PadmReformulation::set_quiet).
      std::unique_ptr<PadmProblem>
      build_padm_instance(IntValue threads, const PadmBuildInputs* in,
                          bool quiet = false) const;

      // The scale-aware opening penalty 64 * max(1, ul) / max(1, ll), with
      // ul / ll the largest |coefficient| of the leader / follower
      // objective.  Reads data_ only.
      Real
      padm_penalty_auto() const;

      // Root PADM options for an effort budget `time_cap` (ticks under
      // HBS_DETERMINISTIC), the wall stop `wall_cap` and the opening
      // penalty, plus the zero-alternation progress probe (HBS_PADM_PROBE,
      // HBS_PADM_PROBE_MAX).  Shared by padm_run_root and padm_run_lane.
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
        bool quiet = false;                 // PADM progress lines off
        bool clamp_every = false;           // Options::clamp_every_solve (lanes)
        std::string dbg = "padm-root-dbg";  // HBS_PADM_DEBUG line prefix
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
      // Thread-safe by construction: reads data_ and padm_opts_ (both fixed
      // during the pass) and the spec, builds and destroys its own
      // instance on the calling thread (threads = 1: run it on a fresh
      // thread, whose HiGHS scheduler is its own), prints nothing to
      // std::cout, and touches no manager state -- no padm_problem_, no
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

      // Greedy compute step (thread-safe: reads data_out and data_, solves
      // its own follower LP, writes only into greedy_; never touches data_in
      // or model_), so it runs on its own async thread.
      // Threshold is the host primal bound only; the final best-of decision
      // against PADM's injected objective happens in the inject step.
      bool
      greedy_compute_root(const HighsCallbackOutput* data_out);

      // Greedy candidate step (main thread, after the compute future):
      // record its result and package the point for the manager.  The duals
      // arrive in the KKT sign convention already -- extract_duals builds
      // them that way -- so nothing is resolved here.  (A strong-duality
      // sign-flip used to live here; deleted under backlog 4.3, where it is
      // shown it could only ever have produced an inadmissible lambda.)
      HeurCandidate
      greedy_candidate(bool found, const char* tag = "[greedy-root]",
                        const char* row = "greedy-root");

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

      // Shared injection tail: integrality gate, assembly, and the
      // user-solution handoff. Returns true when HiGHS ACCEPTED the
      // point (trySolution's verdict), false when it was turned down -- in
      // which case the point is disarmed and the caller may offer another.
      bool
      inject_padm_point(const RealVector& xy, const RealVector& duals,
                          HighsCallbackInput* data_in, const char* tag);

      // Assemble a full KKT-space point from a PADM (primal, dual) pair:
      // primal block and dual block are direct copies; the SD-exact
      // McCormick columns (if any) follow from their defining rows.
      /// Inverse of assemble_kkt_solution: recover (xy, duals) from a full
      /// KKT vector.  polish_candidate fills only `full`, and PADM's seed
      /// consumer (warmstart_1st) needs the split halves.
      void
      split_kkt_solution(const RealVector& full,
                         RealVector& xy, RealVector& duals) const;

      RealVector
      assemble_kkt_solution(const RealVector& xy, const RealVector& duals);

      // ---- per-engine attribution (HBS_HEUR_ATTR) -------------------------
      //
      // HBS_HEUR_INJECT_DEBUG answers "who won the injection".  That is one
      // line per PASS, and it cannot say what the engines that did NOT win
      // were worth -- which is exactly the question a diminishing-returns
      // rule has to answer before it can be written.  This is the same
      // channel widened to one line per ENGINE, so the two turn on together
      // (HBS_HEUR_INJECT_DEBUG implies this) rather than becoming two knobs
      // for one measurement.
      //
      // Latched once per process: the chain re-reads nothing per fire.
      static bool
      attr_on();

      // One line per engine per instance, stderr (a CoutSilencer swallows
      // cout on this path), FIXED field order and a fixed field count so a
      // 400-instance sweep aggregates with one awk.  Never interleaves with
      // the B&B table, which goes to cout.
      //
      //   [heur-attr] phase=P engine=E secs=S found=0|1 obj=O
      //               verdict=V entry=X best_before=B d_entry=DE d_best=DB
      //
      // Two reference points, because they answer different questions and
      // only one of them is in the brief:
      //   entry       the incumbent as the PASS started -- "did this engine
      //               beat what the solver already had", the brief's
      //               CREATED / IMPROVED split.
      //   best_before the best objective in hand when THIS engine started
      //               (entry, plus every earlier engine's find).  This is
      //               what makes `this engine re-derived an earlier one's
      //               answer` legible: d_best = 0 where d_entry says
      //               CREATED.  Without it every engine on tbfp-network
      //               reports CREATED 67.9797 and the waste is invisible.
      //
      // verdict is taken against ENTRY (the brief's definition):
      //   NONE       produced no point
      //   CREATED    produced a point and no incumbent existed at entry
      //   IMPROVED   strictly better than the entry incumbent
      //   DOMINATED  produced a point that does not beat the entry incumbent
      //
      // Undefined objectives print `inf`, never a sentinel magnitude.
      void
      emit_attribution(const char* phase, Real entry_bound, size_t from) const;

      void
      print_heuristics_table();

      /// Mechanism name for a heuristic's internal tag, for the log only
      /// (kkt_heuristics.cpp).  The tags themselves are an interface: knobs,
      /// docs and benchmark scripts key on them.
      static std::string display_heur_name(const std::string& tag);

      /// MipSolutionSource for a candidate's tag, so an accepted point shows
      /// its lane's letter in the tree table (kkt_heuristics.cpp).
      static int source_for_tag(const std::string& tag);

      // Heuristics fire-count summary, printed right after HiGHS's solving
      // report so it reads as one more report section. Lists every heuristic
      // that ran and how many times -- root heuristics fire once each (from
      // heur_results_), node heuristics accumulate run counts. Supersedes the
      // old one-line [node-heuristics] block. Quiet when nothing fired.
      void
      print_heuristics_summary() const;

    private:
      KktReformulation& r_;
    }; // class KktHeuristics
  } // namespace core
} // namespace highs::bilevel

#endif
