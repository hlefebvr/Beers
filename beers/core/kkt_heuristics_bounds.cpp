// -----------------------------------------------------------------------------
/// @file
/// @brief  KktHeuristics bodies for the bounds the heuristics work with:
///         the adoption of the effective bounds, certified integer columns,
///         and the PADM bound snapshots (see kkt_heuristics.h).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------


#include <beers/core/kkt_heuristics.h>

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
      std::vector<KktHeuristics::Index>
      KktHeuristics::certified_integer_primal_cols() const
      {
        std::vector<Index> cols;
        const HighsLp& lp = v_.model.getLp();
        for (Index j = 0; j < Index(lp.integrality_.size()) &&
                          j < v_.data.num_primal_vars; ++j)
          if (lp.integrality_[j] != HighsVarType::kContinuous)
            cols.push_back(j);
        return cols;
      }

      void
      KktHeuristics::apply_padm_integrality(PadmProblem& p) const
      {
        const std::vector<Index> cols = certified_integer_primal_cols();
        if (!cols.empty())
          p.impose_integrality(cols);
      }

      void
      KktHeuristics::padm_dual_bound_snapshot(RealVector& lb,
                                              RealVector& ub) const
      {
        const Index n_duals = v_.data.num_ll_duals();
        lb.assign(n_duals, Real(0));
        ub.assign(n_duals, Real(0));
        for (Index k = 0; k < n_duals; ++k)
          {
            const Index col = v_.first_dual_var_idx + k;
            lb[k] = heur_.facts.eff_lb(v_.model, col);
            ub[k] = heur_.facts.eff_ub(v_.model, col);
          }
      }

      void
      KktHeuristics::padm_primal_bound_snapshot(RealVector& lb,
                                                RealVector& ub) const
      {
        lb.clear();
        ub.clear();
        if (heur_.facts.eff_lb_.empty()) return;
        const Index n = v_.data.num_primal_vars;
        lb.assign(heur_.facts.eff_lb_.begin(), heur_.facts.eff_lb_.begin() + n);
        ub.assign(heur_.facts.eff_ub_.begin(), heur_.facts.eff_ub_.begin() + n);
      }

      void
      KktHeuristics::adopt_effective_bounds(const HighsCallbackOutput* data_out)
      {
        if (!heur_.facts.eff_lb_.empty()) return;   // once
        if (!data_out || !data_out->effective_col_lower ||
            !data_out->effective_col_upper)
          return;
        const HighsLp& lp = v_.model.getLp();
        const std::vector<double>& pl = *data_out->effective_col_lower;
        const std::vector<double>& pu = *data_out->effective_col_upper;
        const Index n = Index(lp.num_col_);
        if (Index(pl.size()) != n || Index(pu.size()) != n) return;
        RealVector lb(lp.col_lower_), ub(lp.col_upper_);
        const Index n_pv = v_.data.num_primal_vars;
        const Index d0 = v_.first_dual_var_idx;
        const Index d1 = d0 + Index(v_.data.num_ll_duals());
        Count primal = 0, dual = 0, other = 0, pins = 0;
        for (Index j = 0; j < n; ++j)
          {
            const Real nl = std::max(lb[j], Real(pl[j]));
            const Real nu = std::min(ub[j], Real(pu[j]));
            if (nl > nu) continue;   // never cross a box (numerical dust)
            if (!(nl > lb[j] || nu < ub[j])) continue;
            if (nl == nu && lb[j] < ub[j]) ++pins;
            if (j < n_pv) ++primal;
            else if (j >= d0 && j < d1) ++dual;
            else ++other;
            lb[j] = nl;
            ub[j] = nu;
          }
        heur_.facts.eff_lb_ = std::move(lb);
        heur_.facts.eff_ub_ = std::move(ub);
        const bool log =
          ::beers::util::beers_env_on("BEERS_PADM_DEBUG", false) ||
          ::beers::util::beers_verbose();
        if (log)
          std::cerr << "[padm-dbg] effective KKT bounds: " << primal
                    << " primal + " << dual << " dual + " << other
                    << " other column(s) tightened vs the KKT model (" << pins
                    << " of them pins)\n";
        // Every other heuristic LP takes the same effective box.  PADM reads
        // eff_lb_/eff_ub_ at build time (padm_*_bound_snapshot).  DVS and the
        // rounding polish are built lazily on a later call and pick it up
        // then (ensure_rounding / the DVS construction); an instance built
        // EARLIER is reset or re-pointed here.  Greedy exists since setup,
        // so its LPs are updated in place.
        if (heur_.dvs.engine) heur_.dvs.engine.reset();
        if (heur_.rounding.engine &&
            !heur_.rounding.engine->set_column_bounds(&heur_.facts.eff_lb_,
                                                   &heur_.facts.eff_ub_))
          heur_.rounding.engine.reset();
        if (heur_.greedy.engine && heur_.greedy.engine->ok())
          {
            Index nl = 0, nf = 0;
            heur_.greedy.engine->apply_column_bounds(heur_.facts.eff_lb_,
                                                  heur_.facts.eff_ub_,
                                                  v_.first_dual_var_idx,
                                                  nl, nf);
            const double gate_tol = heur_.options.feasibility_tol;
            heur_.greedy.engine->set_gate_tolerance(Real(gate_tol));
            if (log)
              std::cerr << "[eff-bounds] greedy: " << nl << " leader + " << nf
                        << " follower column(s) tightened\n";
          }
        // NOT the follower_response service's greedy (user_greedy_): see
        // user_follower_response.
        if (log)
          std::cerr << "[eff-bounds] DVS and rounding polish: "
                    << (primal + dual + other)
                    << " column(s) tightened (PADM: " << primal
                    << " primal in the 1st block, " << dual
                    << " dual in the 2nd)\n";
      }

      void
      KktHeuristics::restrict_padm_duals(PadmProblem& p, const RealVector& lb,
                                         const RealVector& ub,
                                         std::size_t num_pinned)
      {
        const Count n = p.restrict_dual_columns(lb, ub);
        // stderr: stays out of the B&B log on stdout.
        if (n > 0 && ::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
          std::cerr << "[padm-dbg] adopted " << n << " of " << lb.size()
                    << " KKT dual column bound(s) in the 2nd block ("
                    << num_pinned
                    << " of them LL-presolve zero pins)\n";
      }

      void
      KktHeuristics::apply_padm_dual_bounds(PadmProblem& p) const
      {
        RealVector lb, ub;
        padm_dual_bound_snapshot(lb, ub);
        restrict_padm_duals(p, lb, ub, v_.ll_presolve.pinned_dual_ids().size());
      }

  } // namespace core
} // namespace beers
