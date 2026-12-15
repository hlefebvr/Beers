// -----------------------------------------------------------------------------
/// @file
/// @brief  RootHeuristicPass: ONE root heuristic round of the KKT
///         heuristics -- the completion, its polish, the root-LP DVS lane,
///         PADM, the alternate-seed re-runs, the PADM lanes, the seeded
///         DVS and the user heuristics' root slots, in one fixed order with
///         the between-engine budget checks, then the injection and the
///         round's table.  KktHeuristics builds one per round and runs it;
///         the round calls the drivers (greedy_driver.h, padm_driver.h,
///         dvs_driver.h, user_heuristic_host.h).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_ROOT_HEURISTIC_PASS_H
#define BEERS_ROOT_HEURISTIC_PASS_H 1

#include <atomic>
#include <future>
#include <limits>
#include <memory>
#include <vector>

#include "Highs.h"

#include <beers/core/bilevel_heuristic.h>
#include <beers/core/candidate_injector.h>
#include <beers/core/dvs_driver.h>
#include <beers/core/greedy_driver.h>
#include <beers/core/heuristic_manager.h>
#include <beers/core/heuristic_report.h>
#include <beers/core/kkt_reformulation.h>
#include <beers/core/padm_driver.h>
#include <beers/core/user_heuristic_host.h>
#include <beers/mip/root_primal.hpp>

namespace beers
{
  namespace core
  {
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
    // ephemeral KktHeuristics whose drivers it references (see the
    // LIFETIME RULE in kkt_heuristics.h).
    // The PADM lane futures capture `this`, and lanes_'s destructor joins
    // them -- which is why lanes_ is declared LAST: members are destroyed
    // in reverse declaration order, so the join happens while every other
    // member is still alive.
    class RootHeuristicPass
    {
    public:
      // the reformulation's vocabulary
      using Real            = KktReformulation::Real;
      using Index           = KktReformulation::Index;
      using Dimension       = KktReformulation::Dimension;
      using RealVector      = KktReformulation::RealVector;
      using PadmBuildInputs = PadmDriver::PadmBuildInputs;
      using PadmLaneSpec    = PadmDriver::PadmLaneSpec;

      // The drivers the round calls, the candidate injector and the report
      // it publishes through, the manager it keeps its round-outliving
      // state on, and the reformulation view.
      RootHeuristicPass(GreedyDriver& greedy, PadmDriver& padm,
                        DvsDriver& dvs, UserHeuristicHost& user,
                        CandidateInjector& injector, HeuristicReport& report,
                        HeuristicManager& m, const KktView& v,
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
      // root point missed the root bound (root_heuristic_pass.cpp).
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
      // PADM driver its lambda calls).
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
      GreedyDriver&              greedy_;
      PadmDriver&                padm_;
      DvsDriver&                 dvs_;
      UserHeuristicHost&         user_;
      CandidateInjector&         injector_;
      HeuristicReport&           report_;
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

#endif // BEERS_ROOT_HEURISTIC_PASS_H
