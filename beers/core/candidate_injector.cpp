// -----------------------------------------------------------------------------
/// @file
/// @brief  CandidateInjector bodies (see candidate_injector.h): the
///         integrality checks, try_candidate, inject_best, the injection of
///         a (primal, dual) pair and the KKT point assembly.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------


#include <beers/core/candidate_injector.h>
#include <beers/core/heuristic_report.h>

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
      bool
      CandidateInjector::point_integral(const RealVector& v) const
      {
        const HighsLp& lp = v_.model.getLp();
        if (lp.integrality_.empty())
          return true;
        const Real tol = Real(1e-6);
        for (Index j = 0; j < Index(lp.integrality_.size()) &&
                          j < Index(v.size()); ++j)
          {
            if (lp.integrality_[j] == HighsVarType::kContinuous)
              continue;
            if (std::fabs(v[j] - std::round(v[j])) > tol)
              return false;
          }
        return true;
      }

      bool
      CandidateInjector::candidate_integral(const HeurCandidate& c) const
      {
        return point_integral(c.full.empty() ? c.xy : c.full);
      }

      bool
      CandidateInjector::try_candidate(HeurCandidate& c, HighsCallbackInput* data_in)
      {
        // A REJECTION is treated as final.  That is a POLICY, not a proven
        // property of the gate: repairAtFixedPrimal reuses a warm basis across
        // calls and its LP carries an iteration cap, so a re-ask could in
        // principle land on a different verdict (a kUnknown that resolves, or
        // the reverse).  Re-asking is not worth that -- it costs another
        // repair LP and, far more likely than not, repeats the same discard
        // report -- so the first answer stands.
        //
        // An ACCEPTANCE is re-offered every time, because the winner has to be
        // left ARMED and any candidate tried in between has disarmed the
        // buffer.  Re-offering the SAME point is cheap because the MIP side
        // caches its verdict keyed on the point -- but user_solution_cert_ is
        // a ONE-ENTRY cache, so that only holds while no OTHER candidate is
        // certified in between.  Interleaved candidates do evict it and do
        // re-solve the repair LP; inject_best's best-first order keeps that
        // rare rather than impossible.
        if (c.cert == HeurCandidate::Cert::kRejected)
          return false;
        // Name the lane BEFORE offering the point, so an accepted candidate
        // shows its own letter in the tree table's Src column instead of the
        // generic "X".  Root and node runs of a lane share a letter: the node
        // count in the same row already says which it was.
        if (c.producer == HeurCandidate::Producer::kUser)
          {
            // a user heuristic's own letter (HeuristicSchedule)
            data_in->user_solution_source = kSolutionSourceBilevelUser;
            data_in->user_solution_letter = c.letter;
          }
        else
          data_in->user_solution_source = HeuristicReport::source_for_tag(c.tag);
        bool accepted;
        if (!c.full.empty())
          accepted = data_in->trySolution(HighsInt(c.full.size()),
                                          c.full.data());
        else
          accepted = inject_padm_point(c.xy, c.duals, data_in, c.tag);
        c.cert = accepted ? HeurCandidate::Cert::kAccepted
                          : HeurCandidate::Cert::kRejected;
        return accepted;
      }

      void
      CandidateInjector::inject_best(std::vector<HeurCandidate>& cands,
                  HighsCallbackInput* data_in,
                  Real entry_bound)
      {
        // BEERS_HEUR_INJECT_DEBUG: who won the injection, and whether the win
        // CREATED the first feasible point or IMPROVED one that already
        // existed.  The distinction is not cosmetic -- both complementarity
        // probes are hard-gated on an incumbent existing, and `upper_limit`
        // only ever drops in addIncumbent, so a better incumbent is a
        // tighter cutoff and refutes strictly more pairs.  Any rule that
        // skips a producer therefore has to know which of the two it is
        // skipping.  stderr: stays out of the B&B log on stdout.
        const bool inj_dbg =
          ::beers::util::beers_env_on("BEERS_HEUR_INJECT_DEBUG", false);
        const bool had_point = std::fabs(entry_bound) < Real(1e30);
        // STABLE: on an exact tie the earlier producer is offered first, so
        // the "used" star is a fact about the run rather than about the sort
        // implementation.
        //
        // The motivating case turned out NOT to be a tie, and the check is
        // worth recording because the display hides it.  eil33-2_0_100 shows
        // round-cand and padm-root both as 817.2629 in the table, which looks
        // like PADM stealing credit for the polish's point.  At full
        // precision padm-root is 817.26287837555981 against round-cand's
        // 817.26287837556322 -- smaller by 3.4e-12, so it wins on merit.
        // Read objectives at 17 digits before concluding anything about ties
        // from this table.
        std::stable_sort(cands.begin(), cands.end(),
                  [](const HeurCandidate& a, const HeurCandidate& b)
                  { return a.obj < b.obj; });
        // User candidates not yet examined (the slot-end certification
        // stops at its first acceptance): at most kUserMaxCertifications of
        // them per injection, in case an accepted one's verdict flips.
        int user_unexamined = 0;
        for (HeurCandidate& c : cands)
          {
            if (!c.found)
              continue;
            if (!candidate_integral(c))
              continue;
            if (c.producer == HeurCandidate::Producer::kUser
                && c.cert == HeurCandidate::Cert::kUnknown
                && ++user_unexamined > kUserMaxCertifications)
              continue;
            if (try_candidate(c, data_in))
              {
                if (inj_dbg && had_point)
                  std::cerr << "[heur-inject] " << c.tag << " obj " << c.obj
                            << " IMPROVED entry-bound " << entry_bound
                            << " delta " << (entry_bound - c.obj) << "\n";
                else if (inj_dbg)
                  std::cerr << "[heur-inject] " << c.tag << " obj " << c.obj
                            << " CREATED (entry-bound inf)\n";
                // "[round-cand]" -> "round-cand" (table row name)
                results_.injected_heur_ = c.tag;
                if (results_.injected_heur_.size() >= 2 &&
                    results_.injected_heur_.front() == '[' &&
                    results_.injected_heur_.back() == ']')
                  results_.injected_heur_ =
                    results_.injected_heur_.substr(
                      1, results_.injected_heur_.size() - 2);
                results_.tally_accepted(results_.injected_heur_,
                                             c.obj);
                return;
              }
          }
      }

      bool
      CandidateInjector::inject_padm_point(const RealVector& xy, const RealVector& duals,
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
      CandidateInjector::split_kkt_solution(const RealVector& full,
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

      CandidateInjector::RealVector
      CandidateInjector::assemble_kkt_solution(const RealVector& xy, const RealVector& duals)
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
