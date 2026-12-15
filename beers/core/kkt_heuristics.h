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
#include <beers/core/candidate_injector.h>
#include <beers/core/dvs_driver.h>
#include <beers/core/greedy_driver.h>
#include <beers/core/heuristic_manager.h>
#include <beers/core/heuristic_report.h>
#include <beers/core/padm_driver.h>
#include <beers/core/user_heuristic_host.h>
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
        : v_(v), heur_(heur),
          injector_(v_, heur_.results),
          report_(v_, heur_.results, heur_.budget, heur_.padm.padm_node_,
                  heur_.user.heuristics, heur_.sc_diag_nodes_),
          greedy_(v_, heur_.greedy, heur_.rounding, heur_.budget,
                  heur_.latches, heur_.results, heur_.options, heur_.facts,
                  injector_),
          dvs_(v_, heur_.dvs, heur_.budget, heur_.latches, heur_.results,
               heur_.options, heur_.facts, injector_, report_),
          padm_(v_, heur_.padm, heur_.greedy.seed, heur_.budget,
                heur_.latches, heur_.results, heur_.options, heur_.facts,
                injector_),
          user_(v_, heur_.user, heur_.budget, heur_.results, heur_.options,
                heur_.facts, injector_)
      {}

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
      using HeurCandidate   = ::beers::core::HeurCandidate;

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

      // kNode: the node-level re-fires (PADM re-solve / rounding polish)
      // on the published node LP point, at the node query
      // frequency -- the legacy Dive-origin body, unchanged.
      void
      node_heuristics(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in);

    private:
      const KktView v_;
      HeuristicManager& heur_;

    public:
      // Candidate injection and KKT point assembly (candidate_injector.h).
      CandidateInjector injector_;
      // What the heuristics print (heuristic_report.h).
      HeuristicReport report_;
      // The greedy completion and its polish (greedy_driver.h).
      GreedyDriver greedy_;
      // The dual-vertex search (dvs_driver.h).
      DvsDriver dvs_;
      // PADM at the root and at nodes (padm_driver.h).
      PadmDriver padm_;
      // The user heuristics (user_heuristic_host.h).
      UserHeuristicHost user_;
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
      using PadmBuildInputs = PadmDriver::PadmBuildInputs;
      using PadmLaneSpec    = PadmDriver::PadmLaneSpec;

      RootHeuristicPass(KktHeuristics& h, HeuristicManager& m,
                        const KktView& v,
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
      const KktView              v_;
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
