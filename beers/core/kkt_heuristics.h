// -----------------------------------------------------------------------------
/// @file
/// @brief  Heuristics orchestration for the KKT reformulation, driven by
///         the MIP core through MipHeuristicHook (run_heuristics):
///         the root heuristic round (greedy follower-response completion,
///         its polish, PADM, the alternate-seed re-runs, DVS) on the first
///         root LP point -- that one is its own object, RootHeuristicPass
///         at the foot of this header -- the cheap per-separation-round
///         lane, the once-per-seed
///         end-of-root re-run, the node-level re-fires with
///         their budget/backoff scaffolding, candidate injection/polish,
///         and the heur_results_ reporting.
///
///         Component class: KktHeuristics owns no state -- it holds the
///         const KktView of the reformulation it reads and a reference to
///         the HeuristicManager it writes, both handed to it by
///         SolverHeuristics, which instantiates it ephemerally per hook call
///         and for the summary.
///
///         RootHeuristicPass is the one exception and deliberately so: a
///         heuristic ROUND does have state -- the candidate vector, the
///         stop flags, the PADM cut rhs.  It is an object with the round's
///         lifetime, not state on the view, and it reaches the manager
///         through a plain reference.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_KKT_HEURISTICS_H
#define BEERS_KKT_HEURISTICS_H 1

#include <atomic>
#include <chrono>
#include <cstddef>
#include <functional>
#include <future>
#include <limits>
#include <memory>
#include <string>
#include <vector>

// HiGHS types for the user-solution callback (PADM root heuristic)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-parameter"
#include "Highs.h"
#pragma clang diagnostic pop

#include "beers/mip/MipHeuristicHook.h"

// KktReformulation for its public types and KktView; the manager for the
// state the heuristics write.
#include <beers/core/bilevel_heuristic.h>
#include <beers/core/heuristic_manager.h>
#include <beers/core/kkt_reformulation.h>
#include <beers/mip/root_primal.hpp>
#include <beers/padm/padm_heuristic.h>

namespace beers
{
  namespace core
  {
    using RelaxationMode = beers::padm_heuristic::RelaxationMode;

    // The component reads the reformulation through its const view (v_)
    // and keeps all heuristic state (options, budget, latches, results
    // table, the node cadences, the cached PADM problem, greedy/rounding
    // engines) on the HeuristicManager (heur_) that SolverHeuristics owns.
    //
    // LIFETIME RULE: instances are EPHEMERAL temporaries built by
    // SolverHeuristics.  Any lambda in these bodies that captures [this] captures
    // the temporary -- today every such lambda is consumed synchronously
    // within its own call (async futures .get() in scope, publish/snapshot
    // passed synchronously), which is why this is sound.  NEVER let one
    // escape the call (stored callback, detached thread): that is a
    // use-after-destroy.  Long-lived callbacks (setup_root_heuristics)
    // stay on SolverHeuristics for exactly this reason.
    class KktHeuristics
    {
    public:
      KktHeuristics(const KktView& v, HeuristicManager& heur)
        : v_(v), heur_(heur) {}

      // the reformulation's vocabulary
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
      using PadmProblem   = beers::padm_heuristic::PadmReformulation;
      using PadmSolver    = beers::padm_heuristic::PadmHeuristic;
      // node runs re-fire on the tree cadence but are the same concrete
      // heuristic as the root run.
      using PadmNodeSolver = PadmSolver;
      using GreedyHeuristic = greedy::BilevelGreedy;

      // A root-heuristic candidate as the manager sees it: each heuristic
      // computes in isolation (no data_in access) and returns one of these;
      // the manager compares objectives and performs the single injection.
      // Either (xy, duals) -- assembled/gated through inject_padm_point --
      // or a full original-space vector `full` handed to setSolution
      // verbatim (used by heuristics whose point already satisfies every
      // model row to LP tolerance, e.g. the rounding polish LP).
      struct HeurCandidate
      {
        /// WHO produced this point.  Set where the candidate is built, never
        /// inferred from `tag`.
        ///
        /// The polish lane's eligibility reads this field, not the display
        /// string: a new or renamed tag cannot silently change which
        /// candidates get polished, and a new producer is a compile-time
        /// decision.
        /// kUser: a user-registered heuristic (bilevel_heuristic.h).  Its
        /// points take part in the stop rules and the injection but NEVER
        /// seed a built-in engine (seed_improves, the polish bar and the DVS
        /// source all skip them).
        enum class Producer { kUnknown, kGreedy, kPadm, kRound, kUser };
        Producer producer = Producer::kUnknown;
        const char* tag = "";
        /// kUser only: the heuristic's tree-table letter.
        char letter = 0;
        bool found = false;
        Real obj = Real(1e300);
        Real secs = Real(0);
        /// Budget units the engine spent: under BEERS_DETERMINISTIC its
        /// deterministic work (simplex ticks at det_ticks_per_sec), wall
        /// seconds otherwise.  Set by padm_run_root only (the
        /// padm_nopoint_cap charge); 0 elsewhere.
        Real effort = Real(0);
        /// A root PADM lane that a wall limit (its safety net or the -t
        /// deadline) cut before its tick budget: its point depends on
        /// timing and is not offered (padm_run_lane, the lane join).
        bool wall_cut = false;
        /// Why the run ended (heuristics report); set by the PADM runs.
        MipHeuristicTally::Stop stop = MipHeuristicTally::kOwn;
        RealVector xy, duals, full;
        // Memo of the MIP side's acceptance verdict on this point (see
        // HighsCallbackInput::trySolution), so a candidate that the
        // bound short-circuit already put to the gate is not certified --
        // and its dual-repair LP not re-solved -- when the injection
        // comes round to it.
        enum class Cert { kUnknown, kRejected, kAccepted };
        Cert cert = Cert::kUnknown;
      };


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

      // The leader-lifted root point (docs/heuristics.md, "Leader-lifted
      // second seed").  Twins are a leader and a follower primal column with
      // the same column in the KKT model (same rows, same coefficients),
      // the same leader cost and integrality, and follower cost 0 on the
      // follower column.  The lift moves each follower twin's value onto
      // its leader twins, within the effective boxes; every KKT row and the
      // objective keep their values.  Returns false, leaving `lifted`
      // untouched, when nothing moves by more than the feasibility
      // tolerance (always on a model without twins).
      bool leader_lift(const RealVector& point, RealVector& lifted);
      // The twin classes of leader_lift, among the cost-free follower
      // columns `free_followers` (non-empty) and the leader columns.
      void detect_twins(const std::vector<Index>& free_followers);

      // restrict_dual_columns plus its BEERS_PADM_DEBUG line.
      static void
      restrict_padm_duals(PadmProblem& p, const RealVector& lb,
                          const RealVector& ub, std::size_t num_pinned);

      void
      ensure_padm_problem();

      // ---- Solver-driven heuristic entry (MipHeuristicHook) ----------
      //
      // The MIP core invokes run_heuristics at its native heuristic call
      // points (beers/mip/MipHeuristicHook.h), publishing the
      // postsolved LP point for each in data_out->mip_solution.  The
      // user-solution callback is not the mechanism -- SolverHeuristics
      // installs an adapter (hook_) through Highs::setMipHeuristicHook --
      // but the injection channel is unchanged: candidates go through
      // data_in->trySolution / setSolution with the solver's certifier
      // installed for the duration of the call.
      void
      run_heuristics(const MipHeuristicCallPoint call_point,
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

      // BEERS_ROUND2_DIFF: one line per rounding FIRE with the fingerprints of
      // its input and output, so fires can be compared without a debugger.
      // This is the diagnostic that produced the producer-attribution the
      // rounding-lane decisions were made on.  stderr.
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
      // same heur_pool_size sizing -- bounds the lane's total spend.
      void
      sepa_round_heuristics(const HighsCallbackOutput* data_out,
                            HighsCallbackInput* data_in);
      // The completion lane above (Options::builtin_root_heuristics): its
      // candidate is appended to `cands`; true when the lane ran, and the
      // caller then runs the round's ONE inject_best.
      bool
      sepa_round_builtin(const HighsCallbackOutput* data_out,
                         std::vector<HeurCandidate>& cands);

      // ONE heuristic round (greedy completion, polish, PADM, the
      // alternate-seed re-runs, the PADM lanes at -j >= 2, DVS, injection,
      // report table) from the point published in data_out->mip_solution.
      // Callers own the latch and the once-per-seed policy above.
      //
      // The round itself is RootHeuristicPass, declared below this class:
      // its run() is the ordered engine calls with the between-engine
      // budget checks between them, and its members are the state those
      // engines share.  This is the one site that builds one and runs it,
      // so the pass object's lifetime is exactly the round's.
      //
      // `user_bits`: which user-heuristic call-point bits take part in this
      // round (HeuristicCallPoint::kRoot for the first-root-LP pass,
      // kRootDone for the end-of-root re-run, both for the defensive
      // first pass at kRootDone).
      void
      run_root_heuristic_pass(const HighsCallbackOutput* data_out,
                              HighsCallbackInput* data_in,
                              unsigned user_bits =
                                unsigned(HeuristicCallPoint::kRoot));

      // ---- user-defined heuristics (bilevel_heuristic.h) -----------------
      //
      // Everything below runs only when the caller registered a heuristic
      // (UserHeuristicState::heuristics non-empty); every dispatch site
      // is guarded on that, which is what keeps a solve without
      // registrations byte-identical.
      using UserHeuristic = UserHeuristicState::UserHeuristic;
      // Hard cap on the certifications one root / sepa call of a user
      // heuristic buys at its end (both modes), and on the unexamined user
      // candidates one inject_best certifies.
      static constexpr int kUserMaxCertifications = 64;
      // BEERS_DETERMINISTIC charge per certification beyond its repair LP:
      // this fixed term + (nnz + cols + rows) of the KKT model.
      static constexpr double kUserCertFixedTicks = 5.0e3;
      struct UserRunResult
      {
        bool ran = false;
        bool found = false;          // a candidate was submitted (any verdict)
        Real best_obj = Real(1e300); // best submitted objective
        Real secs = Real(0);         // wall seconds of the call
        Real effort = Real(0);       // LP work seconds plus admission
        int  accepted = 0;           // node: points the gate took (armed)
        Real accepted_obj = Real(1e300);  // node: the last (best) of them
        bool threw = false;
      };
      // on_solve_start for every entry, once per solve (first hook call).
      void
      user_solve_start(const HighsCallbackOutput* data_out);
      // ONE call of ONE user heuristic: a context and a sink valid for the
      // call, its own wall cap (schedule time_cap, default 5 % of the B&B
      // budget, clamped to the -t deadline and to `cap_limit`), exception
      // isolation (disabled after kUserMaxThrows consecutive throws).
      // `buffer` != nullptr: ROOT mode -- submissions are queued into it as
      // kUser candidates and CERTIFIED when the call ends (verdict in
      // c.cert; only accepted ones count in the round's decisions), then
      // compete in the round's inject_best; the call leaves a
      // heuristics-table row with its best accepted point.  nullptr: NODE mode -- every submission is
      // certified at once through data_in.  Never touches heur_spent_.
      UserRunResult
      run_user_heuristic(UserHeuristic& u, HeuristicCallPoint call_point,
                         const HighsCallbackOutput* data_out,
                         HighsCallbackInput* data_in,
                         std::vector<HeurCandidate>* buffer,
                         Real cap_limit = std::numeric_limits<Real>::infinity());
      // kNode: every kNode entry on its OWN budget -- own warm-up
      // (node_start), node_freq / node_min_depth, own cumulative node pool
      // (5 % of the B&B budget) and backoff.  Never the shared node pool,
      // never the dry streak, not switched off by node_heur_off_.
      void
      user_run_node(const HighsCallbackOutput* data_out,
                    HighsCallbackInput* data_in);
      // kRootSepaRound: the opt-in entries, after the completion lane,
      // appending to the SAME candidate vector (one inject_best per round);
      // each on a cumulative sepa-round pool of one call cap.  True when
      // one ran.
      bool
      sepa_round_user(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in,
                      std::vector<HeurCandidate>& cands);
      // One call's cap: time_cap, or 5 % of the B&B budget (-t less
      // preparation) when 0.
      Real
      user_call_cap(const UserHeuristic& u) const;
      // The context's follower_response service: the follower's response
      // at leader `x` through a private BilevelGreedy (HPR fallback off),
      // within `wall_cap` wall seconds -- or, with `tick_mode`
      // (BEERS_DETERMINISTIC), within `wall_cap` EFFORT seconds enforced in
      // simplex ticks (the wall then only a safety net); `effort_used`
      // receives the effort spent.
      FollowerResponse
      user_follower_response(const RealVector& x,
                             const HighsCallbackOutput* data_out,
                             Real wall_cap, bool tick_mode = false,
                             Real* effort_used = nullptr);
      // submit_primal's dual completion: a KKT completion of the primal
      // point `xy` = [x | y] -- the KKT LP with the primal block FIXED at xy
      // and every dual whose primal side is slack pinned to 0, solved for
      // the dual block (and any auxiliary column, e.g. SD-exact's) --
      // written to `full`.  False when there is none (y is not a follower
      // optimum at x, or the point violates a row or bound), or when the
      // budget runs out: `budget` seconds of wall, or with `tick_mode`
      // (BEERS_DETERMINISTIC) effort seconds enforced in simplex ticks;
      // `effort_used` receives the effort spent.  Independent of the
      // certifier's pair-based dual repair, which does not run when the
      // model carries no complementarity pairs.
      // `wall_limit` is the -t deadline's remaining wall time: the
      // completion never starts at or past it, and its wall stop (also the
      // tick mode's safety net) is clamped to it.
      bool
      user_complete_duals(const RealVector& xy, RealVector& full, Real budget,
                          bool tick_mode, Real* effort_used,
                          Real wall_limit);
      // The model's infinite_bound: a submitted value at or beyond it cannot
      // be a primal value (HiGHS reads it as an infinite bound).
      double
      user_value_limit() const;
      // The non-simplex part of one certification, in ticks (det mode).
      double
      user_cert_floor() const;
      // The KKT model's objective (linear part + offset) at a full vector.
      Real
      kkt_objective(const RealVector& full) const;
      Index
      num_kkt_cols() const;

      // Dual-vertex search (bilevel_dvs_seeded, default on): pivot walk on the
      // follower's dual polyhedron from the best integral candidate among
      // cands[first..] whose objective is strictly below `beat`
      // (beers/core/dual_vertex_search.h).  Pushes a `tag` candidate and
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
      // The solver's two gap options -- mip_rel_gap and mip_abs_gap -- read
      // in ONE place each.  at_root_bound is the predicate built from them;
      // DVS gets a copy through its Params because it must not reach into
      // the model.  Five scattered readings, one pair of them with a
      // different formula, is how the max(1, |obj|) bug survived in two
      // places at once.
      double opt_gap_tol() const;   // mip_rel_gap
      double abs_gap_tol() const;   // mip_abs_gap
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
      // bilevel_dvs_root_lp, a portfolio lane AHEAD of PADM; row "dvs-nopoint":
      // bilevel_dvs_no_point (end of root, or early after a lane whose cold
      // start ran out) with a large cap, start presolve and dual-start IPM,
      // when the root portfolio found nothing.  Once per solve.
      void
      dvs_nopoint(const HighsCallbackOutput* data_out,
                   HighsCallbackInput* data_in, bool after_pass);
      // The fallback's cap: dvs_nopoint_time, default
      // min(30, 0.1 * time limit).
      double dvs_nopoint_cap() const;
      // `seed`: the root point to walk from (null: heur_root_seed_).
      void
      dvs_from_rootlp(std::vector<HeurCandidate>& cands,
                 const HighsCallbackOutput* data_out,
                 double cap, bool presolve, bool ipm, const char* row,
                 const RealVector* seed = nullptr);

      // kNode: the node-level re-fires (PADM re-solve / rounding polish)
      // on the published node LP point, at the node query
      // frequency -- the legacy Dive-origin body, unchanged.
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

      // Diagnostic (BEERS_STRATCUT_DIAG): report the strategy-value family cut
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

      // Greedy compute step (thread-safe: reads data_out and data_, solves
      // its own follower LP, writes only into GreedyState::engine; never
      // touches data_in or model_), so it runs on its own async thread.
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

      // ---- per-engine attribution (BEERS_HEUR_ATTR) -------------------------
      //
      // BEERS_HEUR_INJECT_DEBUG answers "who won the injection".  That is one
      // line per PASS, and it cannot say what the engines that did NOT win
      // were worth -- which is exactly the question a diminishing-returns
      // rule has to answer before it can be written.  This is the same
      // channel widened to one line per ENGINE, so the two turn on together
      // (BEERS_HEUR_INJECT_DEBUG implies this) rather than becoming two knobs
      // for one measurement.
      //
      // Latched once per process: the chain re-reads nothing per fire.
      static bool
      attr_on();

      // One line per engine per instance, stderr, FIXED field order and a
      // fixed field count so a 400-instance sweep aggregates with one awk.
      // Never interleaves with the B&B table, which goes to cout.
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
      /// (kkt_heuristics_report.cpp).  The tags themselves are an interface: knobs,
      /// docs and benchmark scripts key on them.
      static std::string display_heur_name(const std::string& tag);

      /// MipSolutionSource for a candidate's tag, so an accepted point shows
      /// its lane's letter in the tree table
      /// (kkt_heuristics_report.cpp).
      static int source_for_tag(const std::string& tag);

      // The heuristics report (-V), printed inside the solving report
      // (MipHeuristicHook::reportHeuristics): one row per engine of the
      // solve, the bilevel engines' tallies (HeuristicResults) and the MIP
      // solver's own engines (`mip`), with calls, effort booked, wall,
      // points, accepted points, the stop reasons and the runs that started
      // with a point in hand; then the solve's own work W, the final
      // incumbent's engine, the incumbents by source and the check that the
      // rows add up to what the root and node pools were charged.  Quiet
      // when nothing ran.  (docs/heuristics.md, "Heuristics report")
      void
      print_heuristics_report(const MipHeuristicReport& mip) const;

    private:
      const KktView v_;
      HeuristicManager& heur_;
    }; // class KktHeuristics

    // ---- ONE heuristic round --------------------------------------------
    //
    // The root engines run CONSECUTIVELY, in one fixed order, under ONE
    // soft budget, and each of them can end the rest.  run() is that list
    // -- the engine calls with the between-engine budget checks between
    // them -- so the ORDER and the stop conditions are readable without
    // reading the engines, and every engine's GUARD BLOCK sits on the
    // engine it constrains instead of warning the next reader about a
    // wiring trap three hundred lines away.
    //
    // "pass" is the field's word for one sweep over the primal heuristics
    // at a point in the search (SCIP runs its heuristics loop by plugin
    // priority; this fork's own MIP side calls the native one
    // runRootHeuristicsPass).  Not "chain": the OUTPUTS do chain here --
    // the polished greedy point becomes PADM's seed -- so that word names
    // the wrong thing.  The closing log line still says "chain stopped",
    // because that text is an interface.
    //
    // OWNERSHIP.  The object exists for exactly one round and owns only
    // what dies with it: the candidate vector, the two stop flags, the
    // PADM cut rhs, the lane futures, the knob values read once.
    // Everything that OUTLIVES the round stays on HeuristicManager and is
    // written there -- the greedy seed node PADM reads, the pool counters
    // the per-separation-round lane reads, root_dual_bound_,
    // last_pass_found_, dvs_nopoint_done_, the results table.
    //
    // LIFETIME.  Built and destroyed inside
    // KktHeuristics::run_root_heuristic_pass, so it never outlives the
    // ephemeral KktHeuristics it references (see the LIFETIME RULE above).
    // The PADM lane futures capture `this`, and lanes_'s destructor joins
    // them -- which is why lanes_ is declared LAST: members are destroyed
    // in reverse declaration order, so the join happens while every other
    // member is still alive.
    class RootHeuristicPass
    {
    public:
      // the owner's vocabulary, so the moved bodies read unchanged
      using Real            = KktHeuristics::Real;
      using Index           = KktHeuristics::Index;
      using Dimension       = KktHeuristics::Dimension;
      using RealVector      = KktHeuristics::RealVector;
      using HeurCandidate   = KktHeuristics::HeurCandidate;
      using PadmBuildInputs = KktHeuristics::PadmBuildInputs;
      using PadmLaneSpec    = KktHeuristics::PadmLaneSpec;

      RootHeuristicPass(KktHeuristics& h, HeuristicManager& m,
                        const Highs& model,
                        const HighsCallbackOutput* data_out,
                        HighsCallbackInput* data_in,
                        unsigned user_bits =
                          unsigned(HeuristicCallPoint::kRoot));

      // The round: the ordered engine calls, and the budget checks between
      // them.  Called exactly once per object.
      void run();

    private:
      // ---- the engines, in run() order ----------------------------------

      // The greedy follower-response completion from `seed`, its seed
      // handoff to PADM and its polish.  ONE method for both seeds: the
      // primary (published root LP point) and the SD-free alternate point
      // are the same engine on a different point, and keeping them as
      // twins is how the dominated-seed fix came to patch only one of
      // them (see the bar inside).
      // `lifted`: the leader-lifted root point, the second seed when the
      // completion from `seed` misses the root bound (primary pass only).
      void run_greedy(const HighsCallbackOutput* seed, const char* tag,
                      const char* row, const char* polish_tag,
                      const HighsCallbackOutput* lifted = nullptr);
      // One completion from `seed`, as a candidate (not yet pushed).
      HeurCandidate complete_from(const HighsCallbackOutput* seed,
                                  const char* tag, const char* row);
      // Hand a completion to PADM as its seed when it beats what is in hand.
      void hand_greedy_seed(const HeurCandidate& gc);
      // The root-LP DVS lane (bilevel_dvs_root_lp), between the first budget
      // check and PADM.
      void run_dvs_lane();
      // One root PADM run from `seed`.  Two seeds, one method, as
      // run_greedy; `alt_seed` marks the alternate-seed run (padm_run_root).
      void run_padm(const HighsCallbackOutput* seed, const char* tag,
                    const char* row, bool alt_seed = false);
      // PADM again from the leader-lifted root point when the run from the
      // root point missed the root bound (kkt_heuristics_root_pass.cpp).
      void run_padm_lifted();
      // The alternate-seed re-run of the two SEED-DEPENDENT producers,
      // on the primary pass's starting pool state.
      void run_alt_seed_pass();
      // The last engine: the seeded DVS on the round's own best point, and
      // the second walk from a lane point that beat it.
      void run_dvs_seeded();

      // ---- the between-engine stop ---------------------------------------
      // Over budget AND holding a point GOOD ENOUGH to stop on, or the
      // wall deadline.  True once the round is latched.
      void budget_check();  // sets stop_; callers read that, not a return
      Real wall_left_now() const;
      // The smallest objective in hand: the tree's incumbent and every
      // found candidate -- user candidates only when `with_user` (the seed
      // bar excludes them: user points never seed a built-in engine).
      Real best_point_obj(bool with_user = true) const;
      // Holding a point good enough to stop on -- NOT merely holding one.
      bool have_point() const;
      // Is this candidate worth SEEDING from?  See the seed sites.
      bool seed_improves(Real obj) const;
      // A candidate attains the root dual bound AND the MIP side takes it.
      bool heur_proves_optimal();
      // A point the round may decide on (user candidates: accepted only).
      static bool in_hand(const HeurCandidate& c);
      // Which stop ended the round, for the closing log line.  DERIVED
      // from the two flags rather than recorded beside them: the flags
      // stay the only state, so the name cannot drift from the predicates.
      enum class StopReason { kNone, kAtBound, kBudget };
      StopReason stop_reason() const;

      // ---- user heuristics, at their slots ------------------------------
      // Every registered entry of `slot` whose schedule has a bit of
      // user_bits_, in registration order, each on its own cap (never the
      // pool); skipped only at the bound or on the wall deadline.  Their
      // candidates join cands_.  True when at least one ran.
      bool run_user_slot(RootSlot slot);

      // ---- the polish, at its producer -----------------------------------
      void polish_and_push(HeurCandidate&& c, const char* tag);

      // ---- PADM's "no point exists yet" cap override ---------------------
      Real padm_min_cap() const;
      // The no-point allowance left (padm_nopoint_cap minus what the root
      // PADM runs were charged), clamped to the branch-and-bound effort
      // left; padm_min_cap without its have_point() test.
      Real nopoint_allowance_left() const;
      void padm_charge_nopoint(const HeurCandidate& pc, bool had_point);

      // ---- the PADM twin lanes -------------------------------------------
      struct LaneDef
      {
        bool seed_duals;    // root duals seed the 2nd block, else primal
        bool scale_aware;   // scale-aware opening penalty, else low
        const char* tag;
        const char* row;
      };
      static const LaneDef lane_defs_[2];
      // Joined in the destructor on every exit, the throwing ones
      // included: the futures reference `specs`, `root_point`, `build`
      // and `stop`, and a lane must never outlive this pass (nor the
      // KktHeuristics temporary its lambda captures).
      struct PadmLanes
      {
        std::atomic<bool> stop{false};
        RealVector root_point;     // one copy, shared read-only by the lanes
        PadmBuildInputs build;     // ditto
        std::vector<PadmLaneSpec> specs;
        std::future<HeurCandidate> fut[2];
        ~PadmLanes()
        {
          stop.store(true);
          for (std::future<HeurCandidate>& f : fut)
            if (f.valid())
              f.wait();
        }
      };
      void start_padm_lanes();
      void stop_lanes_at_bound();
      void join_padm_lanes();

      // ---- the round's opening and closing -------------------------------
      // The entry facts every engine is measured against, and a freshly
      // sized pool.
      void note_entry_state();
      void note_pass_found();
      // Injection, the report table, the attribution lines and the
      // closing stop line.
      void publish();

      // ---- collaborators -------------------------------------------------
      KktHeuristics&             h_;
      HeuristicManager&          m_;
      const Highs&               model_;
      const HighsCallbackOutput* data_out_;
      HighsCallbackInput*        data_in_;
      const RootPrimalConfig&    rpc_;

      // ---- the state the engines share -----------------------------------
      // The incumbent as this round STARTS -- what a winning candidate is
      // measured against (see inject_best).
      const Real entry_primal_bound_;
      // padm_nopoint_cap, in TOTAL over padm-root + padm-alt.
      const double padm_nopoint_cap_;
      // User-heuristic call-point bits taking part in this round, and the
      // call point their contexts report.
      const unsigned user_bits_;
      const HeuristicCallPoint user_cp_;

      // The best objective an earlier engine of THIS round handed PADM (a
      // greedy seed, an earlier PADM run): padm_run_root lowers it, and
      // every PADM improvement round cuts below it -- so padm-alt cuts
      // against padm-root's best, not only its own.  NOT best_point_obj():
      // that is the best point IN HAND over the tree's incumbent and every
      // candidate, recomputed at each reader; this is PADM's cut rhs and
      // only PADM writes it.  Keeping the two apart is not tidiness --
      // padm_run_root takes this one by reference and lowers it.
      Real padm_pass_best_ = std::numeric_limits<Real>::infinity();
      std::vector<HeurCandidate> cands_;
      // A candidate attained the root dual bound and the MIP side took it:
      // every remaining engine is pure wall clock.
      bool stopped_at_bound_ = false;
      // The soft budget (or the wall deadline) latched the round.  Was
      // `chain_stop`, and the closing log line still calls it that.
      bool stop_ = false;
      bool dvs_rootlp_ran_ = false;   // bilevel_dvs_root_lp ran this round
      // The leader-lifted root point as a callback snapshot (null: none).
      std::unique_ptr<HighsCallbackOutput> lifted_;
      Real padm_nopoint_spent_ = Real(0);
      // Pool state at the start of the SEED-DEPENDENT block, so the
      // alternate seed pass can be handed exactly the budget the primary
      // one saw instead of the primary one's leftovers -- otherwise the
      // alternate pass's budget would depend on how long the primary
      // happened to take.
      Real heur_spent_before_seed_pass_ = Real(0);
      // The minimum cap of the PADM run from the root point (> 0: it started
      // on the no-point allowance, which the lifted run then shares).
      Real padm_root_min_cap_ = Real(0);
      int  n_lanes_ = 0;
      bool lanes_seq_ = false;
      // Whether a point was in hand when the lanes started (report).
      bool lanes_had_point_ = false;
      // The joined lane candidates, held apart until the round's own DVS
      // has run (see join_padm_lanes).
      std::vector<HeurCandidate> lane_cands_;
      // LAST MEMBER, and it has to stay last -- see LIFETIME above.
      PadmLanes lanes_;
    }; // class RootHeuristicPass
  } // namespace core
} // namespace beers

#endif
