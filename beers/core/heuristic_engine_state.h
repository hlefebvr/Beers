// -----------------------------------------------------------------------------
/// @file
/// @brief  The state each KKT heuristic engine keeps between its runs: one
///         struct per engine (PADM, greedy, rounding, DVS, the registered
///         user heuristics), each one member of HeuristicManager (`padm`,
///         `greedy`, `rounding`, `dvs`, `user`), plus the two pieces two of
///         them share in shape: the node skip cadence (NodeCadence) and the
///         user services' thread (ServiceThread).  Each struct also holds its
///         engine's own one-shot latches; the latches that concern the root
///         pass as a whole and the on/off switches are in
///         HeuristicLatches (heuristic_latches.h).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_ENGINE_STATE_H
#define BEERS_HEURISTIC_ENGINE_STATE_H 1

#include <algorithm>
#include <condition_variable>
#include <deque>
#include <exception>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "beers/lp_iface/BeersObjectLp.h"

#include <beers/core/bilevel_greedy.h>
#include <beers/core/bilevel_heuristic.h>
#include <beers/core/bilevel_rounding.h>
#include <beers/core/dual_vertex_search.h>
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

  // The skip cadence of one node heuristic: every published node point
  // it sees is counted, and it runs on every `backoff`-th one.  An improving
  // run resets the cadence to every point; two non-improving runs in a row
  // double it, up to every 64th.  `secs` and `runs` are the heuristic's
  // cumulative node budget units and run count, which its scheduler charges.
  struct NodeCadence
  {
    using Real  = double;
    using Count = int;

    Real  secs = Real(0);      // cumulative node-run budget units
    Count runs = Count(0);
    Count seen = Count(0);     // published node points seen
    Count backoff = Count(1);  // skip cadence after dry runs
    Count nonimp = Count(0);   // consecutive non-improving runs

    // Counts this point; true when the cadence lets the heuristic run on it.
    bool due() { return (++seen % backoff) == 0; }
    // An improving run.
    void improved()
    {
      backoff = Count(1);
      nonimp = Count(0);
    }
    // A run that did not improve: repeated dry runs double the skip cadence.
    void dry()
    {
      if (++nonimp >= Count(2))
        {
          backoff = std::min(Count(64), backoff * Count(2));
          nonimp = Count(0);
        }
    }
  };

  // PADM: the persistent instance root, lane and node runs share, its
  // scale-aware penalty, node PADM's cadence, and the latch on a failed
  // lazy build.
  struct PadmState
  {
      using Real        = double;
      using PadmProblem =
        beers::padm_heuristic::PadmReformulation;

      std::unique_ptr<PadmProblem> problem;  // persistent across invocations
      Real  padm_penalty0_ = Real(64);  // scale-aware penalty; node re-seeds use it
      NodeCadence padm_node_;  // node PADM's cadence (node_heur_scaffold)
      // A lazy node-PADM build (built-ins off) that failed: not retried.
      bool padm_lazy_failed_ = false;
  };

  // The point the greedy completion hands PADM: PADM's warm start and
  // objective cut (PadmDriver::padm_run_root).  Written by the root pass
  // (RootHeuristicPass::hand_greedy_seed), read by PADM.
  struct GreedySeed
  {
      using Real       = double;
      using RealVector = std::vector<Real>;

      bool       have_greedy_seed_ = false;
      Real       greedy_seed_obj_ = Real(1e300);
      RealVector greedy_seed_xy_;
      RealVector greedy_seed_duals_;
  };

  // Greedy follower-response heuristic (root, peer of PADM): the engine,
  // the wall time of its last run, and the point it hands PADM.
  struct GreedyState
  {
      using Real            = double;
      using RealVector      = std::vector<Real>;
      using GreedyHeuristic = greedy::BilevelGreedy;

      Real greedy_secs_ = Real(0);         // wall time of the last greedy run
      // Whether the last run started with a point in hand (heuristics
      // report; HeuristicFacts::point_in_hand).
      bool run_had_point_ = false;
      std::unique_ptr<GreedyHeuristic> engine;

      // Greedy runs ahead of PADM and its point becomes PADM's warm start +
      // objective cut (see configure_root_heuristic_engines).
      GreedySeed seed;
      /// Share of ALL rows that are upper-level rows containing lower-level
      /// variables; drives the greedy coupling gate.
      Real       coupling_frac_ = Real(0);
  };

  // LP-point rounding heuristic (side-fix + polish), peer of PADM and
  // greedy; built lazily at the first root callback (model_ is final
  // there).  Reuses compl_pairs_/compl_row_pairs_ directly.
  struct RoundingState
  {
      std::unique_ptr<rounding::BilevelRounding> engine;
  };

  // Dual-vertex search (bilevel_dvs_seeded, default on): built lazily; its
  // lanes' one-shot latches.
  struct DvsState
  {
      std::unique_ptr<DualVertexSearch> engine;
      // bilevel_dvs_root_lp: the last lane run walked out its neighbourhood (dry /
      // stuck / patience) from the point it reported, so a seeded DVS from
      // that very point would repeat the same walk.
      bool dvs_rootlp_walked_out_ = false;
      double dvs_rootlp_best_ = 1e300;
      // bilevel_dvs_no_point: once per solve.
      bool dvs_nopoint_done_ = false;
  };

  // The registered user heuristics and the services they call.
  struct UserHeuristicState
  {
      using Real            = double;
      using Count           = int;
      using GreedyHeuristic = greedy::BilevelGreedy;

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
        // node cadence state (user_run_node), per method
        NodeCadence node;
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
      std::deque<UserHeuristic> heuristics;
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

      // Register `h` (snapshot of name() and schedule()); returns the entry.
      UserHeuristic&
      add_user_heuristic(std::shared_ptr<BilevelHeuristic> h);
      // Any enabled entry whose schedule has this call-point bit.
      bool has_user(unsigned call_point_bits) const;
      // Node publication cadence the user heuristics asked for: 0 when the
      // built-in node engines set the node query frequency (then node_freq
      // counts kNode dispatches), else the min node_freq over the enabled
      // kNode entries (then node_freq counts evaluated open nodes, in steps
      // of this cadence).  Set by setup_root_heuristics.
      long long user_node_pub_freq_ = 0;
      // The letter a schedule asked for, or 'E' (with a warning on stderr)
      // when it is not an ASCII letter/digit or clashes with a built-in
      // MipSolutionSource letter.
      static char validate_source_letter(char c, const std::string& name);
  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_ENGINE_STATE_H
