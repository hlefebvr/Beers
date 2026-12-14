// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicManager: every piece of ROOT/NODE heuristic state the KKT
///         solve carries, extracted out of KktReformulation.  Motivation
///         (owner question that triggered this): the reformulation had no
///         business owning heuristic state -- KktHeuristics is a
///         stateless behaviour view, so ALL heuristic state had accreted on
///         the reformulation.  This struct now owns it: engine instances
///         (PADM problem, greedy, rounding, DVS), engine flags,
///         seeds, the root latches, the wall/pool budget state and its
///         methods, node-level backoff counters, and the results table.
///
///         The heuristics remain KKT-SPECIFIC by nature, not by accident:
///         every candidate is a KKT-space vector [x, y | lambda, mu] in the
///         reformulation's exact column layout, injection goes through the
///         KKT MIP's acceptance gate, and greedy must package duals onto
///         the model's C1.d representatives.  Generic MIP heuristics live
///         inside HiGHS itself.
///
///         KktReformulation embeds one HeuristicManager (`heur_`) and re-exports
///         the nested types (PadmRootOptions, HeurResult, CoutSilencer) so
///         solver.hpp and the KktHeuristics view keep their spellings.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_MANAGER_H
#define BEERS_HEURISTIC_MANAGER_H 1

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <cstdlib>
#include <deque>
#include <exception>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>

#include "Highs.h"
#include "beers/lp_iface/BeersObjectLp.h"

#include <beers/core/bilevel_greedy.h>
#include <beers/core/bilevel_heuristic.h>
#include <beers/core/bilevel_rounding.h>
#include <beers/core/dual_vertex_search.h>
#include <beers/core/det_effort.hpp>
#include <beers/data/env_flag.hpp>
#include <beers/data/instance_data.h>
#include <beers/padm/padm_heuristic.h>
#include <beers/padm/padm_reformulation.h>

namespace beers { namespace core {
  // One long-lived thread that runs jobs handed to it, one at a time, while
  // the caller waits.  For the user services (follower_response,
  // submit_primal's dual completion), which must not solve on the engine
  // thread (its thread-local scheduler has -j threads) and are called up to
  // hundreds of times per heuristic call.  A new thread per call (the former
  // std::async) waited a full scheduler period before it first ran on a
  // loaded machine: ~20 ms, up to 0.2 s, against ~0.2 ms of work.  A woken
  // waiting thread runs at once.  The thread starts on the first job.
  // Its first solve gives the thread a one-thread scheduler, which stays for
  // the thread's life: jobs must be serial solves (thread setting 1).
  class ServiceThread
  {
  public:
    ServiceThread() = default;
    ServiceThread(const ServiceThread&) = delete;
    ServiceThread& operator=(const ServiceThread&) = delete;
    ~ServiceThread();
    // Runs `job` on the service thread and returns when it has finished;
    // an exception out of `job` is rethrown here.
    void run(const std::function<void()>& job);

  private:
    void loop();
    std::mutex call_mx_;   // one caller at a time
    std::mutex mx_;
    std::condition_variable cv_;
    const std::function<void()>* job_ = nullptr;
    bool done_ = false;
    bool stop_ = false;
    std::exception_ptr error_;
    std::thread thread_;
  };

  struct HeuristicManager
  {
    using Real        = double;
    using Index       = int;
    using Count       = int;
    using RealVector  = std::vector<Real>;
    using InstanceData =
      beers::util::InstanceData;
    using PadmProblem =
      beers::padm_heuristic::PadmReformulation;
    using GreedyHeuristic = greedy::BilevelGreedy;

      // ---------------------------------------------------------------------
      // PADM root heuristic
      //
      // Registered as a HiGHS user-solution callback: at the end of root-node
      // evaluation the fork publishes the root LP point (postsolved to the
      // original KKT space), PADM is warm-started from its dual block, and a
      // bilevel feasible PADM point is handed back as the first incumbent.
      // The PADM 1st model is exactly the KKT primal block (x, y) and its
      // 2nd model is exactly the dual block (row duals, lb duals, ub duals),
      // so both directions of the mapping are direct copies.
      // ---------------------------------------------------------------------

      struct PadmRootOptions
      {
        bool  root            = true;     //< root PADM runs (bilevel_padm_root)
        int   mode            = 1;        //< stopping mode: 1=first feasible, 2=partial minimum, 3=objective-cut rounds
        Real  initial_penalty = Real(0);  //< 0 => scale-aware default
        Real  time_limit      = Real(0);  //< seconds; 0 => 10% of the B&B time limit
        Count max_iteration   = Count(200);
        Real  bnb_time_limit  = Real(3600);
        //< -t as given, in every mode.  In wall mode (BEERS_DETERMINISTIC=0)
        //< bnb_time_limit is re-based to -t minus the WALL preparation time
        //< (set_budget_after_preparation), so a budget sized from it varies
        //< with machine load; in deterministic mode the two are equal.
        Real  nominal_time_limit = Real(3600);
        Count threads         = Count(1);
        int   node_freq       = 0;        //< re-run PADM every K-th open node (0 = no node PADM)
      };

      bool heur_root_done_ = false;             // root portfolio ran AND returned
      // Set BEFORE the portfolio pass, so it means "the portfolio has had
      // its shot", success or not.  sepa_round_heuristics gates on this and
      // not on heur_root_done_: the lane only has to wait its turn, and
      // tying it to completion turns a thrown portfolio into a silently
      // disabled lane for the rest of the solve.
      bool heur_root_attempted_ = false;
      // The (original-space) root point the portfolio pass ran from.  The
      // end-of-root call point re-runs the portfolio only when the point
      // MOVED -- once per SEED, not once per solve (see
      // root_done_heuristics) -- and while no incumbent exists.
      RealVector heur_root_seed_;
      // Pair-side faces the per-separation-round lane has already tried
      // (decode_key of the published point): a stalling loop that keeps
      // re-publishing the same face never pays twice.
      std::unordered_set<std::string> sepa_round_sigmas_;
      PadmRootOptions padm_opts_;

      // Decide which root engines run and under what gates, from the
      // instance's coupling shape and the PADM options.  Call once, before
      // the first hook fire.  Every value it writes is this struct's own
      // state; the reformulation only supplies the instance.
      void
      configure_root_engines(const InstanceData& data,
                             const PadmRootOptions& opts,
                             const FeatureControlFields& features);
      // The run's feature controls, as configure_root_engines received them.
      FeatureControlFields features_;
      std::unique_ptr<PadmProblem> padm_problem_;  // persistent across invocations
      // Root PADM on a MIP 1st block is paced by the solve around it
      // (docs/heuristics.md, "Paced root runs"): its runs together may have
      // spent at most the solve's own work so far, in synthetic ticks, and a
      // run that reaches that mark pauses between two alternations.  At most
      // one run is paused at a time; it waits here with its options and
      // what is left of its budgets until a later callback, or the next
      // root PADM call, continues it (KktHeuristics::advance_paced_padm).
      // Node PADM, which works on the same instance, waits while it does.
      std::unique_ptr<beers::padm_heuristic::PadmHeuristic> paced_padm_;
      beers::padm_heuristic::Options paced_padm_options_;
      double paced_padm_ticks_left_ = 0.0;   // its tick_limit left (0: none)
      double paced_padm_point_left_ = 0.0;   // its point_tick_limit left
      double paced_padm_wall_left_ = 0.0;    // wall-clock mode: its cap left
      double paced_padm_best_ = 1e300;       // best point it has handed over
      std::string paced_padm_dbg_;           // BEERS_PADM_DEBUG prefix
      // its newest point while it waits for a callback whose single
      // injection is free (empty xy: none)
      RealVector paced_padm_xy_, paced_padm_duals_;
      double root_padm_ticks_ = 0.0;         // ticks of the paced runs
      // EFFECTIVE KKT bounds: model_'s column bounds intersected with the
      // presolved boxes the MIP core publishes through the hook
      // (HighsCallbackOutput::effective_col_lower/upper), adopted once, at
      // the first call that carries them (KktHeuristics::adopt_effective_bounds).
      // Empty until then; every reader falls back to model_.
      RealVector eff_lb_, eff_ub_;
      // Leader/follower twin classes of the KKT model, found once by
      // KktHeuristics::leader_lift: per class the leader and the follower
      // columns of one identical KKT column.  Empty on a model without twins.
      bool leader_twins_found_ = false;
      std::vector<std::vector<int>> twin_leaders_, twin_followers_;

      // Greedy follower-response heuristic (root, peer of PADM).  HiGHS owns
      // the incumbent; greedy proposes through the same user-solution channel.
      bool greedy_enabled_ = false;
      // Table row name of the candidate inject_best actually injected
      // (empty: nothing injected).  Drives the report table's "used" star.
      std::string injected_heur_;
      // bilevel_dvs_root_lp: the last lane run walked out its neighbourhood (dry /
      // stuck / patience) from the point it reported, so a seeded DVS from
      // that very point would repeat the same walk.
      bool dvs_rootlp_walked_out_ = false;
      double dvs_rootlp_best_ = 1e300;
      // bilevel_dvs_no_point: once per solve; did the last root heuristic pass
      // produce a point (data_out at the end-of-root call is the ENTRY
      // snapshot and does not show a point that pass injected)?
      bool dvs_nopoint_done_ = false;
      bool last_pass_found_ = false;
      Real greedy_secs_ = Real(0);         // wall time of the last greedy run
      std::unique_ptr<GreedyHeuristic> greedy_;

      // Greedy runs ahead of PADM and its point becomes PADM's warm start +
      // objective cut (see configure_root_heuristic_engines).
      bool       have_greedy_seed_ = false;
      Real       greedy_seed_obj_ = Real(1e300);
      RealVector greedy_seed_xy_;
      RealVector greedy_seed_duals_;
      /// Share of ALL rows that are upper-level rows containing lower-level
      /// variables; drives the greedy coupling gate.
      Real       coupling_frac_ = Real(0);

      // Root dual bound as of the root-heuristic callback: a candidate that
      // attains it is optimal, so the remaining root heuristics are skipped.
      Real root_dual_bound_ = Real(1e300);

      // ---- Root-heuristic budget (BEERS_HEUR_POOL_FRAC) ---------------------
      // ONE pool for the whole root-heuristic phase, drawn down in run order.
      // Until 2026-09-15 it was sized from the work the solve had ALREADY
      // done rather than from a fraction of the user's time limit.
      //
      // The old per-heuristic fractions (greedy 5%, PADM 10% of
      // bnb_time_limit) had two defects.  They made the SEARCH a function of
      // -t: on ex9_0_100 greedy got 15.0s / 3.0s / 2.0s at -t 300 / 60 / 40
      // and produced three different trees, so re-running with a larger limit
      // could return a worse answer.  And they were independent slices, so a
      // greedy that finished in 0.008s (2AP05-1) handed PADM nothing back.
      //
      // heur_clock() at the root callback measures presolve + root LP +
      // separation -- the only instance-intrinsic cost available at that
      // moment, in the same units the heuristics will spend, and (under the
      // default BEERS_DETERMINISTIC) denominated in synthetic ticks rather than
      // wall clock.  So the pool is deterministic and scales with instance
      // hardness by construction.
      // 2026-09-15 REDESIGN.  The pool is now a SOFT budget for the whole
      // consecutive chain (completion -> PADM -> sweep), sized as a fixed
      // FRACTION of the user's time limit instead of from root work, and
      // checked BETWEEN engines rather than inside them:
      //
      //   * completion runs UNCAPPED (the wall deadline is its only bound).
      //     A truncated follower LP yields NOTHING -- that is the whole
      //     mechanism behind the five no-primal instances -- so cutting an
      //     engine off mid-run does not save work, it destroys it.
      //   * PADM then runs unconditionally while we are under the budget.
      //   * if an engine finishes with a POINT in hand and the accumulated
      //     heuristic spend is over the budget, the chain stops.  With NO
      //     point we keep going: a point is worth more than the budget.
      //
      // SIZING (BEERS_HEUR_POOL_FRAC, default 0.05 -> 15 s at -t 300), and the
      // value was MEASURED, not assumed.  The old formula's two tails pull
      // in opposite directions and only one of them is visible from the
      // instances that motivated this:
      //
      //   * upper tail: `1.5 * root_work` gives ~117 s on
      //     neos-5104907-jarama_0_100 and ~84 s on neos-5049753-cuanza_0_100
      //     at -t 300 -- 39% and 28% of the user's limit.
      //   * lower tail, and this is the one that decides k: root_work is
      //     under a second on most of the curated set, so the pool is its
      //     `max(2, ...)` FLOOR.  The shipped, measured-best budget for the
      //     whole chain is therefore ~2 s on a typical instance, and any k
      //     that puts the pool far above that is not "a budget" -- it is a
      //     licence for the two engines that expand to fill one.
      //
      // Measured with the redesign in place, root-heuristic seconds at -t 300
      // (`bd131ac21` in brackets), objective identical in every cell:
      //     tbfp-network_0_100     k=0.10  33.3   k=0.05 15.2   k=0.02  8.4  [8.6]
      //     eilA101-2_0_100        k=0.10  32.7   k=0.05 (n/a)  k=0.02  6.8  [6.9]
      //     supportcase6_0_100     k=0.10  43.3                              [4.1]
      // i.e. the larger pools bought 25-40 s of PADM and bound-move sweep
      // per instance and changed NO objective.  The two pathologies are far
      // above any of these values, so they trip the between-engine check at
      // every k.
      //
      // 0.05 (2026-09-15, user decision).  Two things to be honest about.
      //
      // First, the sweep above was taken with ROUNDING OUTSIDE the budget:
      // round-relax and the polish ran whatever the pool said, so a pool
      // sized against the engines it did bound was sized against an
      // incomplete chain.  The rounding tax is real and measured -- 9.17 s
      // on neos-5104907-jarama_0_100 -- and raising the fraction is what
      // leaves room for it once a rule brings it in.
      //
      // Second, and this is the part a later reader would otherwise get
      // wrong: rounding is NOT in the budget.  The candidate polish
      // (round-cand) is an IMPROVER and a blanket stop would suppress it,
      // so it runs outside the between-engine check.  So this raise does
      // not yet buy the slack it was asked for; it makes the room ahead of
      // a rule, and what it costs meanwhile is bounded by the sweep above
      // -- the two capped engines expand into a bigger pool and change no
      // objective.
      //
      // 15 s at -t 300, with the cheap end of the set still bounded below
      // by the same 2 s floor.
      // Wall-clock anchor for wall_left(); see note_callback_entry.
      // Hard wall allowance after preparation; distinct from nominal work caps.
      Real wall_budget_ = Real(-1);
      void set_budget_after_preparation(Real remaining_wall)
      {
        wall_budget_ = remaining_wall;
        if (!det_effort()) padm_opts_.bnb_time_limit = remaining_wall;
      }
      Real heur_wall_at_entry_ = Real(0);
      std::chrono::steady_clock::time_point heur_wall_anchor_{};
      bool heur_wall_valid_ = false;

      // Soft chain budget: LP work seconds in deterministic mode,
      // wall seconds otherwise. Every producer charges the same denomination.
      Real heur_pool_ = Real(0);
      // Drawn down by each heuristic in turn, by the main thread only.  The
      // greedy completion READS it on its own thread (heur_pool_left, in the
      // capped-completion config), but every such std::async is joined
      // before the main thread charges again, so the future's
      // synchronisation orders the accesses.  The greedy cost itself lands
      // at the JOIN (greedy_candidate), never on the async thread: a
      // thread-side charge raced the seed-pass rewind.
      Real heur_spent_ = Real(0);
      void charge_heur_spent(Real s) { heur_spent_ += s; }

      Real heur_pool_left() const;

      // Size of the soft chain budget.  ONE formula, used by the portfolio
      // pass and by the per-separation-round lane, so the two can never
      // disagree about how big the pool is (they did: the lane re-grew the
      // pool with the root-work formula, which is what let it reach 117 s).
      Real heur_pool_size() const;

      // LP-point rounding heuristic (side-fix + polish), peer of PADM and
      // greedy; built lazily at the first root callback (model_ is final
      // there).  Reuses compl_pairs_/compl_row_pairs_ directly.
      bool rounding_enabled_ = false;
      std::unique_ptr<rounding::BilevelRounding> rounding_;
      // Dual-vertex search (bilevel_dvs_seeded, default on): built lazily.
      std::unique_ptr<DualVertexSearch> dvs_;


      // Shared hard-stop for ALL node heuristics (padm/round-node): after
      // node_heur_dry_max_ CONSECUTIVE Dive callbacks in which at least one
      // node heuristic actually ran but NONE improved the incumbent, latch
      // them all off for the rest of the solve.  Conservative: never fires
      // before a run has had its chance.  BEERS_NODE_HEUR_DRY_MAX=0 opts out.
      // (motivating measurement: docs/heuristics.md)
      bool  node_heur_off_ = false;             // latched off for the solve
      Count node_heur_dry_streak_ = Count(0);   // consecutive dry Dive passes
      bool  node_heur_ran_this_call_ = false;   // any heuristic ran this call
      bool  node_heur_improved_this_call_ = false;  // any injected this call
      Count node_heur_dry_max_ = Count(std::max(
          0, ::beers::util::beers_env_int("BEERS_NODE_HEUR_DRY_MAX", 8)));
      // COMBINED wall-budget cap across all three node heuristics: a single
      // shared pool (fraction of the B&B time limit) as the hard bound on
      // node-heuristic overhead; the per-heuristic 5% pools remain as a
      // secondary guard.  0.05 recovered 1 of 5 seeds, so it stays at 2 %.
      // (sizing rationale: docs/heuristics.md)
      static constexpr Real kNodeHeurPoolFrac = Real(0.02);
      // --- Deterministic effort accounting (BEERS_DETERMINISTIC=1) ---------
      // In deterministic mode the wall-clock heuristic budgets are driven by
      // cumulative simplex WORK instead (synthetic_ticks, converted to
      // second-equivalents so every existing constant keeps its meaning).
      // (why ticks, calibration measurements: docs/determinism.md and
      //  det_effort.hpp)
      // "Elapsed", in the seconds every existing budget is written in.
      static Real heur_clock(const HighsCallbackOutput* d);
      // Effort left in the whole B&B budget, in the same seconds every
      // heuristic cap is written in.  ALWAYS via heur_clock, never via
      // d->running_time: under BEERS_DETERMINISTIC (default on) the caps are
      // tick-denominated, and a wall read here lets machine speed decide
      // whether a heuristic fires and thus reshapes the tree.  That is not
      // hypothetical -- backlog 3.3 is a wall-clock quantity clamping a tick
      // budget, and the xu coin-flip was a wall race in exactly this spot.
      Real bnb_time_left(const HighsCallbackOutput* d) const
      { return padm_opts_.bnb_time_limit - heur_clock(d); }

      // ---- THE ONE definition of "wall time left" ------------------------
      //
      // d->running_time is written ONCE per callback, at
      // HighsMipSolverData::setCallbackDataOut, immediately before the
      // callback is invoked.  It does NOT advance while the chain runs, and
      // the chain runs for minutes.  Every wall cap of the form
      //   bnb_time_limit - d->running_time
      // is therefore correct for the FIRST engine and stale for every engine
      // after it: the subtrahend is time already spent, so the clamp stops
      // binding exactly when it is needed.
      //
      // Measured shape of the bug (-t 300, callback entry at running_time
      // 20 s): the completion burns 150 s and finds nothing, so nothing
      // latches; padm_run_root is then handed min_cap = bnb_time_left and a
      // wall_cap of 300 - 20 = 280 s, counted from when PADM STARTS -- i.e.
      // PADM begins at wall 170 s holding a 280 s deadline.  Worst-case
      // overrun is one whole bnb_time_limit.
      //
      // The correction already existed as a lambda local to
      // RootHeuristicPass::run and could not be reached from padm_run_root,
      // greedy_compute_root or heur_budget (different function, different
      // class), which is exactly why it was applied once and never
      // propagated.  It lives here now and there is ONE of it.
      //
      // FRAME OF REFERENCE (checked, not assumed): bnb_time_limit is re-based
      // to `-t minus preparation` by set_heuristic_time_budget, and
      // running_time is the HiGHS MIP timer, which starts after prep.  Both
      // sides measure from the same origin, so the subtraction is sound --
      // the defect was only ever the stale read.
      //
      // WALL, deliberately, and NOT via heur_clock: this is the user's
      // -t contract, which is a wall-clock promise.  It is a CLAMP on top of
      // the tick-denominated budgets, never a substitute for them -- it can
      // only ever shorten a cap, so it cannot make a heuristic fire that the
      // deterministic budget would not have fired.
      void note_callback_entry(const HighsCallbackOutput* d);

      Real wall_left(const HighsCallbackOutput* d) const;

      // The heuristic cap formula: an engine's own cap, clamped against the
      // effort left, floored so a nearly-exhausted budget still buys one
      // usable attempt rather than a degenerate zero-length run.  Written out
      // by hand at seven sites before this; the floor is the part that varies
      // (1s everywhere except DVS's 0), so it is a parameter.
      Real heur_budget(Real cap, Real floor,
                       const HighsCallbackOutput* d) const;

      // Sum of the per-engine wall accumulators, i.e. total node-heur
      // wall so far.  Cheap to recompute from the existing *_secs_ members.
      Real node_heur_wall() const
      { return padm_node_secs_; }
      bool node_heur_pool_exhausted() const;

      int  sc_diag_nodes_ = 0;             // strat-cut diagnostic node counter

      // One aggregated root-heuristics table instead of per-heuristic spew.
      struct HeurResult
      {
        std::string name;
        bool   has_obj;   // heuristic produced a bilevel point
        Real   obj;
        Real   secs;
      };
      std::vector<HeurResult> heur_results_;

      // Live view of the root pass, for the terminal's Heuristics row
      // (util::LiveRow): which engines are running now, and the rows in so
      // far.  The engines run on their own lanes and the row is drawn on
      // another thread, so everything here is taken under the lock --
      // record_heur_result() is the only way into heur_results_.
      std::mutex heur_progress_mutex_;
      std::vector<std::string> heur_running_;   // display names, one per run
      void record_heur_result(HeurResult r)
      {
        std::lock_guard<std::mutex> lk(heur_progress_mutex_);
        heur_results_.push_back(std::move(r));
      }
      void clear_heur_results()
      {
        std::lock_guard<std::mutex> lk(heur_progress_mutex_);
        heur_results_.clear();
      }
      void heur_begin(const std::string& name)
      {
        std::lock_guard<std::mutex> lk(heur_progress_mutex_);
        heur_running_.push_back(name);
      }
      void heur_end(const std::string& name)
      {
        std::lock_guard<std::mutex> lk(heur_progress_mutex_);
        for (auto it = heur_running_.begin(); it != heur_running_.end(); ++it)
          if (*it == name) { heur_running_.erase(it); break; }
      }
      // "PADM running · 2 done, best -0.1174136655"
      std::string heur_progress_text()
      {
        std::lock_guard<std::mutex> lk(heur_progress_mutex_);
        std::vector<std::string> names;
        for (const std::string& n : heur_running_)
          if (std::find(names.begin(), names.end(), n) == names.end())
            names.push_back(n);
        std::string out;
        for (size_t k = 0; k < names.size(); ++k)
          out += (k ? ", " : "") + names[k];
        if (!out.empty()) out += " running";
        if (!heur_results_.empty())
          {
            bool have = false;
            Real best = Real(0);
            for (const HeurResult& h : heur_results_)
              if (h.has_obj && (!have || h.obj < best))
                { best = h.obj; have = true; }   // the KKT MIP minimises
            std::ostringstream os;
            os << (out.empty() ? "" : " \u00b7 ") << heur_results_.size()
               << " done";
            if (have) os << ", best " << std::setprecision(10) << best;
            out += os.str();
          }
        return out;
      }
      // Marks one engine run as live for the row above, for its scope.
      struct HeurRunning
      {
        HeuristicManager& m; std::string name;
        HeurRunning(HeuristicManager& m_, std::string n)
          : m(m_), name(std::move(n)) { m.heur_begin(name); }
        ~HeurRunning() { m.heur_end(name); }
      };

      // RAII: silence std::cout for its lifetime (hides native PADM solver
      // output -- "Iterate ignored", "Improvement round", etc.).
      struct CoutSilencer
      {
        std::streambuf* old_;
        std::ostringstream sink_;
        CoutSilencer() : old_(std::cout.rdbuf()) { std::cout.rdbuf(sink_.rdbuf()); }
        ~CoutSilencer() { std::cout.rdbuf(old_); }
      };

      // ---- user-defined heuristics (bilevel_heuristic.h) -----------------
      //
      // Registered through Solver::add_heuristic before solve();
      // run by KktHeuristics at the call points each schedule names.  EMPTY
      // unless the caller registered one, and every code path that reads it
      // is guarded on that, so a solve without registrations is
      // byte-identical to one built without this block.  Budget: each entry
      // has ONLY its own budget -- a per-call wall cap, and at nodes its own
      // cumulative node pool and backoff.  Nothing here is charged to
      // heur_spent_ or to the shared node pool, user runs never count toward
      // the node dry streak, and neither the root pool latch nor
      // node_heur_off_ suppresses one (design record:
      // docs/internal/user_heuristics_plan.md).
      struct UserHeuristic
      {
        std::shared_ptr<BilevelHeuristic> h;
        std::string name;        // table row / attribution (unique)
        std::string tag;         // "[name]": HeurCandidate::tag points here
        HeuristicSchedule sched; // snapshot taken at registration
        char letter = 'E';       // validated tree-table letter
        // node scaffold state (node_heur_scaffold), per method
        Real  node_secs = Real(0);
        Count node_runs = Count(0);
        Count node_seen = Count(0);
        Count node_backoff = Count(1);
        Count node_nonimp = Count(0);
        long long node_dispatch = 0;   // kNode dispatches seen (node_freq)
        long long node_nodes = 0;      // open nodes since the last fire
        Count root_runs = Count(0);    // root / sepa / root-done calls
        Real  sepa_secs = Real(0);     // cumulative kRootSepaRound time
        // failure handling: disabled after kUserMaxThrows CONSECUTIVE throws
        Count throws_in_row = Count(0);
        bool  disabled = false;
      };
      static constexpr Count kUserMaxThrows = 3;
      // deque: entries never move once registered, so `tag` stays put for
      // the HeurCandidate::tag pointers into it.
      std::deque<UserHeuristic> user_heuristics_;
      bool user_solve_started_ = false;   // on_solve_start fired
      // follower_response service: a private BilevelGreedy with the HPR
      // fallback off, built on the first request only.
      std::unique_ptr<GreedyHeuristic> user_greedy_;
      // submit_primal's dual completion: the KKT LP (integrality and pairs
      // stripped, zero objective) with the primal block fixed per request;
      // built on the first request.  Original column bounds kept for reset.
      // An auxiliary LP on the LP interface (aux_lp).
      std::unique_ptr<BeersObjectLp> user_dual_lp_;
      std::vector<double> user_dual_lb0_, user_dual_ub0_;
      // The thread both services solve on (declared after them: it stops
      // before they are destroyed).
      ServiceThread user_service_thread_;

      // bilevel_root_heuristics: false switches the built-in ROOT
      // engines off (RootHeuristicPass engines, the sepa-round lane, the
      // kRootDone re-run and DVS-nopoint).  Node heuristics are unaffected.
      bool builtin_root_ = true;

      // Register `h` (snapshot of name() and schedule()); returns the entry.
      UserHeuristic&
      add_user_heuristic(std::shared_ptr<BilevelHeuristic> h);
      // Any enabled entry whose schedule has this call-point bit.
      bool has_user(unsigned call_point_bits) const;
      // Node publication cadence the user heuristics asked for: 0 when the
      // built-in node engines set BEERS_USERSOL_NODE_FREQ (then node_freq
      // counts kNode dispatches), else the min node_freq over the enabled
      // kNode entries (then node_freq counts evaluated open nodes, in steps
      // of this cadence).  Set by setup_root_heuristics.
      long long user_node_pub_freq_ = 0;
      // The BEERS_USERSOL_NODE_FREQ value the user-owned cadence replaced,
      // restored after the solve (restore_user_node_env).
      bool user_env_set_ = false;
      bool user_env_had_prev_ = false;
      std::string user_env_prev_;
      // A lazy node-PADM build (built-ins off) that failed: not retried.
      bool padm_lazy_failed_ = false;
      // The letter a schedule asked for, or 'E' (with a warning on stderr)
      // when it is not an ASCII letter/digit or clashes with a built-in
      // MipSolutionSource letter.
      static char validate_source_letter(char c, const std::string& name);

      Real  padm_penalty0_ = Real(64);  // scale-aware penalty; node re-seeds use it
      Real  padm_node_secs_ = Real(0);  // cumulative node-run wall clock
      Count padm_node_runs_ = Count(0);
      Count padm_node_seen_ = Count(0); // published node points seen
      Count padm_node_backoff_ = Count(1);  // skip cadence after dry runs
      Count padm_node_nonimp_ = Count(0);   // consecutive non-improving runs
  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_MANAGER_H
