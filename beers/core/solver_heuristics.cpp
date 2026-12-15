// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for SolverHeuristics (see solver_heuristics.h):
///         setup of the heuristics on the KKT model, the hook adapter the MIP
///         core calls, the budget re-base and the summary.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/solver_heuristics.h>

#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <utility>

#include <beers/core/heuristic_report.h>
#include <beers/core/kkt_heuristics.h>
#include <beers/util/env_flag.hpp>

namespace beers
{
  namespace core
  {
SolverHeuristics::SolverHeuristics(KktReformulation& problem)
      : problem_(problem)
      {}

SolverHeuristics::~SolverHeuristics()
      {
        if (hook_installed_)
          problem_.set_mip_heuristic_hook(nullptr);
      }

void
SolverHeuristics::set_heuristic_time_budget(Real bnb_budget)
      {
        heur_.budget.set_budget_after_preparation(bnb_budget);
      }

void
SolverHeuristics::print_heuristics_report(const MipHeuristicReport& mip)
      {
        HeuristicReport(problem_.heuristic_view(), heur_.results, heur_.budget,
                        heur_.padm.padm_node_, heur_.user.heuristics,
                        heur_.sc_diag_nodes_)
          .print_heuristics_report(mip);
      }

void
SolverHeuristics::HookAdapter::reportHeuristics(
          const MipHeuristicReport& report)
      {
        // A report must not unwind into the MIP solver either.
        try
          {
            owner->print_heuristics_report(report);
          }
        catch (const std::exception& e)
          {
            std::cerr << "[heuristics-report] failed: " << e.what() << "\n";
          }
      }

void
SolverHeuristics::install_greedy(const PadmRootOptions& opts)
      {
        if (heur_.latches.greedy_enabled_)
          {
            const KktView v = problem_.heuristic_view();
            heur_.greedy.engine.reset(
              new greedy::BilevelGreedy(v.model, v.data, v.greedy_dom_shift()));
            if (!heur_.greedy.engine->ok())
              {
                if (::beers::util::beers_verbose())
                  std::cout << "[greedy-root] no lower level detected; "
                               "disabled\n";
                heur_.greedy.engine.reset();
                heur_.latches.greedy_enabled_ = false;
              }
            else if (opts.root && heur_.greedy.engine->fc_num_elastic() > 0 &&
                     ::beers::util::beers_verbose())
              std::cout << "[greedy-root] completion tie-break armed ("
                        << heur_.greedy.engine->fc_num_elastic()
                        << " coupling upper-level rows)\n";
          }

      }

void
SolverHeuristics::add_user_heuristic(std::shared_ptr<BilevelHeuristic> h)
      {
        if (!h)
          throw std::invalid_argument("add_heuristic: null heuristic");
        heur_.user.add_user_heuristic(std::move(h));
      }

void
SolverHeuristics::setup_root_heuristics(const PadmRootOptions& opts)
      {
        // bilevel_root_heuristics: the bilevel side reads the manager's flag,
        // the MIP side (CLNS, root overlay) the KKT model's option.
        heur_.latches.builtin_root_ =
          problem_.feature_controls().bilevel_root_heuristics;
        // no node queries unless a node engine below asks for them
        problem_.set_mip_node_query_frequency(0);
        heur_.configure_root_engines(problem_.instance_data(), opts,
                                     problem_.feature_controls());
        // bilevel_root_heuristics=off: no completion engine is
        // ever built (nor the sepa lane that shares it).  PADM stays
        // configured -- node PADM is not a root heuristic -- and builds its
        // persistent instance at the first node run instead (padm_run_node).
        if (!heur_.latches.builtin_root_)
          heur_.latches.greedy_enabled_ = false;
        const bool user_heurs = !heur_.user.heuristics.empty();

        if (!opts.root && opts.node_freq == 0 &&
            !heur_.latches.greedy_enabled_ &&
            !heur_.latches.rounding_enabled_
            && !user_heurs)
          return;
        // The same heuristics run in both relaxations (issue #104): under
        // mip-lp each engine keeps the integer leader columns integral on
        // its own -- the completion rounds its leader seed, the polish fixes
        // integer columns at rounded values, the dual vertex search walks
        // at a fixed rounded point of them, PADM's first block keeps their
        // integrality (a MIP), and a user point passes the integrality
        // pre-gate -- and every candidate ends in the MIP's own acceptance,
        // which checks integrality.
        if (problem_.relaxation_mode() != RelaxationMode::LP_LP &&
            ::beers::util::beers_verbose())
          {
            // the leader columns the engines keep integral
            const std::vector<HighsVarType>& integrality =
              problem_.kkt_model().getLp().integrality_;
            Index n_int = 0;
            for (Index j = 0; j < problem_.instance_data().ul_num_primal_vars
                   && j < Index(integrality.size()); ++j)
              if (integrality[j] != HighsVarType::kContinuous)
                ++n_int;
            std::cout << "[heuristics] enabled under mip-lp: " << n_int
                      << " integer leader column" << (n_int == 1 ? "" : "s")
                      << "\n";
          }
        heur_.options = HeuristicOptions::resolve(
          opts, problem_.feature_controls(), problem_.kkt_model());
        heur_.budget.bnb_time_limit     = opts.bnb_time_limit;
        heur_.budget.nominal_time_limit = opts.nominal_time_limit;

        install_greedy(opts);

        // the MIP core publishes the node LP point at every K-th evaluated
        // open node, K the model's node query frequency (read in the fork's
        // runSetup), whichever hook is installed
        // Node PADM (bilevel_padm_node) does not depend on root PADM: with
        // the root run off it builds its instance at its first node run.
        if (opts.node_freq > 0)
          problem_.set_mip_node_query_frequency(opts.node_freq);
        else if (heur_.user.has_user(unsigned(HeuristicCallPoint::kNode)))
          {
            // No built-in node engine publishes node points: the kNode user
            // heuristics own the cadence -- the smallest node_freq among
            // them, in evaluated open nodes (HeuristicSchedule::node_freq).
            long long k = 0;
            for (const auto& u : heur_.user.heuristics)
              if (!u.disabled && (u.sched.call_points
                                  & unsigned(HeuristicCallPoint::kNode)))
                {
                  const long long f = std::max(1, u.sched.node_freq);
                  k = k == 0 ? f : std::min(k, f);
                }
            heur_.user.user_node_pub_freq_ = std::max(1LL, k);
            problem_.set_mip_node_query_frequency(
              heur_.user.user_node_pub_freq_);
          }
        // The MIP core drives the heuristics through the MipHeuristicHook
        // at its native call points (first root LP before separation, per
        // incumbent-less separation round, end of root, node cadence) -- see
        // KktHeuristics::run_heuristics in kkt_heuristics.h.  The first root
        // LP call point gives them a seed before the separation loop, so a
        // loop that spends the whole budget cannot starve them.
        hook_.owner = this;
        problem_.set_mip_heuristic_hook(&hook_);
        hook_installed_ = true;
      }

      void
      SolverHeuristics::HookAdapter::runHeuristics(
          MipHeuristicCallPoint call_point,
          const HighsCallbackOutput& data_out,
          HighsCallbackInput& data_in)
      {
        // A heuristic failing must never propagate into the MIP search.
        // This is the ONLY frame between the handlers and
        // HighsMipSolverData::queryExternalSolution: run_heuristics is a
        // bare switch and the four handlers all do throwing work
        // (build_models, ensure_padm_problem, build_polish, allocations),
        // so without this an out-of-memory in a heuristic unwinds through
        // the middle of the search with the certifier armed and the node
        // stack live.  Swallowed LOUDLY -- a silent catch would turn a
        // reproducible failure into "the heuristics just never fire".
        //
        // Deliberately NOT cleared here: data_in.user_has_solution.
        // Clearing it would throw away a point an EARLIER producer armed
        // just because a later one failed.  Safe to leave armed because
        // the CONSUMER certifies -- queryExternalSolution's tail runs
        // `if (!certifyUserSolution(data_in.user_solution)) return;` before
        // addIncumbent -- so even a half-written vector from a producer
        // that threw mid-setSolution is rejected there, not trusted.
        // NB the arming itself carries no verdict: HighsCallbackInput::
        // setSolution sets user_has_solution unconditionally.  Do not add a
        // fast path that skips certification on the strength of this flag.
        try
          {
            KktHeuristics(owner->problem_.heuristic_view(), owner->heur_)
              .run_heuristics(call_point, &data_out, &data_in);
          }
        catch (const std::exception& e)
          {
            std::cerr << "[heur] call point " << int(call_point)
                      << " aborted: " << e.what()
                      << " -- search continues without it\n";
          }
        catch (...)
          {
            std::cerr << "[heur] call point " << int(call_point)
                      << " aborted: unknown exception"
                      << " -- search continues without it\n";
          }
      }

  } // namespace core
} // namespace beers
