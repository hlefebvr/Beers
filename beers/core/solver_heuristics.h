// -----------------------------------------------------------------------------
/// @file
/// @brief  SolverHeuristics: the heuristics a Solver runs on a
///         KktReformulation.  Owns their state (the HeuristicManager) and
///         the hook the MIP core calls them through, does their setup on the
///         KKT model, and prints their section of the solving report.  The
///         heuristics read the reformulation only through its const
///         KktView; the two settings they make on the KKT model (the node
///         query frequency and the hook) go through the reformulation's
///         public setters.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_SOLVER_HEURISTICS_H
#define BEERS_SOLVER_HEURISTICS_H 1

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "beers/mip/MipHeuristicHook.h"

#include <beers/core/bilevel_heuristic.h>
#include <beers/core/heuristic_manager.h>
#include <beers/core/kkt_reformulation.h>

namespace beers
{
  namespace core
  {
    class SolverHeuristics
    {
    public:
      using Real            = KktReformulation::Real;
      using Index           = KktReformulation::Index;
      using PadmRootOptions = ::beers::core::PadmRootOptions;
      using HeurResult      = HeuristicResults::HeurResult;

      // `problem` must outlive this object.
      explicit SolverHeuristics(KktReformulation& problem);
      // Takes the hook off the KKT model when setup_root_heuristics
      // installed it, so the model never holds a pointer to a destroyed
      // hook.
      ~SolverHeuristics();
      SolverHeuristics(const SolverHeuristics&) = delete;
      SolverHeuristics& operator=(const SolverHeuristics&) = delete;

      // ---- user-defined heuristics (bilevel_heuristic.h) ------------------
      // Register before the solve; forwarded to the HeuristicManager.
      void
      add_user_heuristic(std::shared_ptr<BilevelHeuristic> h);
      std::size_t num_user_heuristics() const
      { return heur_.user.heuristics.size(); }
      std::vector<std::string> user_heuristic_names() const
      {
        std::vector<std::string> n;
        for (const auto& u : heur_.user.heuristics) n.push_back(u.name);
        return n;
      }

      // Root-heuristic manager setup: registers the single heuristic hook
      // under which every root heuristic (PADM, greedy follower-response,
      // LP-point rounding) runs as an isolated peer; the manager collects
      // their candidates and injects the best one.  Call after the model is
      // built and configured.
      void
      setup_root_heuristics(const PadmRootOptions& opts);

      // Re-base the heuristic wall budgets on the REDUCED B&B budget (-t
      // minus preparation).  The budget's bnb_time_limit is captured at
      // setup_root_heuristics time -- before prep_total exists -- and every
      // heuristic cap of the form bnb_time_limit - running_time measures
      // against the HiGHS MIP timer, which only starts after prep; left
      // unadjusted, a prep-heavy run lets a root-callback heuristic
      // overshoot the -t contract by up to its own cap.  Call right before
      // run_mip, alongside publish_prep_time.
      void set_heuristic_time_budget(Real bnb_budget);

      // The heuristics report (-V), inside the solving report: the MIP
      // solver calls it through the hook (HookAdapter::reportHeuristics).
      void
      print_heuristics_report(const MipHeuristicReport& mip);

    private:
      // Build greedy with its C1.d dominated-multiplier shift list (see
      // KktView::greedy_dom_shift); disables greedy when no lower level is
      // detected.
      void
      install_greedy(const PadmRootOptions& opts);

      // Adapter the MIP core calls back through (Highs::setMipHeuristicHook,
      // installed by setup_root_heuristics).  Not owned by HiGHS; the
      // destructor takes it off the model again.
      struct HookAdapter final : MipHeuristicHook
      {
        SolverHeuristics* owner = nullptr;
        // A heuristic failing must never propagate into the MIP search:
        // this is the ONLY frame between the handlers and
        // HighsMipSolverData::queryExternalSolution, so it catches and
        // swallows LOUDLY -- see the fuller note with the definition.
        void
        runHeuristics(MipHeuristicCallPoint call_point,
                      const HighsCallbackOutput& data_out,
                      HighsCallbackInput& data_in) override;
        void
        reportHeuristics(const MipHeuristicReport& report) override;
      };

      KktReformulation& problem_;
      // ALL root/node heuristic state -- engines, flags, seeds, latches,
      // budgets, node backoff, results -- lives on the manager (see
      // core/heuristic_manager.h).  The KktHeuristics dispatcher hands each
      // driver its own slice of it.
      HeuristicManager heur_;
      HookAdapter hook_;
      bool hook_installed_ = false;
    }; // class SolverHeuristics
  } // namespace core
} // namespace beers

#endif // BEERS_SOLVER_HEURISTICS_H
