// -----------------------------------------------------------------------------
/// @file
/// @brief  KktHeuristics bodies for the bounds the heuristics work with:
///         effective bounds, certified integer columns, leader twins and
///         the leader-lifted root point, and the PADM bound snapshots (see
///         kkt_heuristics.h).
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
        const HighsLp& lp = r_.model_.getLp();
        for (Index j = 0; j < Index(lp.integrality_.size()) &&
                          j < r_.data_.num_primal_vars; ++j)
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
        const Index n_duals = r_.data_.num_ll_duals();
        lb.assign(n_duals, Real(0));
        ub.assign(n_duals, Real(0));
        for (Index k = 0; k < n_duals; ++k)
          {
            const Index col = r_.first_dual_var_idx_ + k;
            lb[k] = eff_lb(col);
            ub[k] = eff_ub(col);
          }
      }

      void
      KktHeuristics::padm_primal_bound_snapshot(RealVector& lb,
                                                RealVector& ub) const
      {
        lb.clear();
        ub.clear();
        if (r_.heur_.eff_lb_.empty()) return;
        const Index n = r_.data_.num_primal_vars;
        lb.assign(r_.heur_.eff_lb_.begin(), r_.heur_.eff_lb_.begin() + n);
        ub.assign(r_.heur_.eff_ub_.begin(), r_.heur_.eff_ub_.begin() + n);
      }

      KktHeuristics::Real
      KktHeuristics::eff_lb(Index col) const
      {
        return r_.heur_.eff_lb_.empty()
                 ? ::beers::util::hgs_lb(r_.model_, col)
                 : r_.heur_.eff_lb_[col];
      }

      KktHeuristics::Real
      KktHeuristics::eff_ub(Index col) const
      {
        return r_.heur_.eff_ub_.empty()
                 ? ::beers::util::hgs_ub(r_.model_, col)
                 : r_.heur_.eff_ub_[col];
      }

      // ---- the leader-lifted root point ------------------------------------
      // Twins: a leader primal column x and a follower primal column y whose
      // KKT columns are identical (the same rows with bitwise the same
      // coefficients, at least one row), with the same leader cost and
      // integrality, and follower cost 0 on y.  The roles come from the
      // instance layout (leader columns first), never from names.
      //
      // Validity.  Because the two columns are identical, every row of the
      // KKT model reads x and y only through a * (x + y), and the objective
      // only through c * (x + y).  Moving t from y to x therefore leaves
      // every row activity and the objective value unchanged, and t is
      // clipped so that x stays inside its effective upper bound and y
      // inside its effective lower bound.  So the lifted point satisfies
      // every KKT row and the effective box with the root point's
      // objective: it is feasible and optimal for the KKT LP relaxation
      // over the effective box whenever the root point is.  That is not
      // the root LP itself: the root LP's own column bounds (root
      // propagation and probing, pins) can be tighter than the effective
      // box, and the rows the MIP adds at the root are not KKT rows, so
      // either may cut the lifted point off, as the rows cut off the
      // SD-free alternate seed.  It is only a seed: every candidate a
      // heuristic builds from it goes through the MIP's own acceptance.
      //
      // Why move toward the leader: the follower re-optimises its own
      // columns at a fixed leader, so the value a follower twin carries in
      // the root point is not the leader's to keep.  Held by the leader
      // twin, the same value is a leader decision the follower has to
      // respond to.
      // Twin classes among `free_followers` (cost-free follower columns) and
      // the leader columns, into r_.heur_.twin_leaders_ / twin_followers_.
      // A column's key is an order-independent hash of its entries, its
      // cost and its integrality, computed without allocation.  The
      // follower keys go into one sorted array; a sorted copy of a column
      // is built only for a leader column whose key matches a follower key
      // (and for those followers), and the twin test compares the copies
      // exactly.
      void
      KktHeuristics::detect_twins(const std::vector<Index>& free_followers)
      {
        HeuristicManager& m = r_.heur_;
        const HighsLp& lp = r_.model_.getLp();
        const Index n_ul = r_.data_.ul_num_primal_vars;
        HighsSparseMatrix colwise;
        const HighsSparseMatrix* a = &lp.a_matrix_;
        if (!a->isColwise())
          {
            colwise = lp.a_matrix_;
            colwise.ensureColwise();
            a = &colwise;
          }
        auto vartype = [&](Index j) {
          return lp.integrality_.empty() ? HighsVarType::kContinuous
                                         : lp.integrality_[j];
        };
        auto mix = [](std::uint64_t h) {
          h ^= h >> 33;
          h *= 0xff51afd7ed558ccdULL;
          h ^= h >> 33;
          h *= 0xc4ceb9fe1a85ec53ULL;
          h ^= h >> 33;
          return h;
        };
        auto bits = [](double d) {
          std::uint64_t u;
          std::memcpy(&u, &d, sizeof u);
          return u;
        };
        auto key = [&](Index j) {
          std::uint64_t h = 0;
          for (HighsInt k = a->start_[j]; k < a->start_[j + 1]; ++k)
            h += mix(mix(std::uint64_t(a->index_[k])) ^ bits(a->value_[k]));
          h ^= mix(bits(lp.col_cost_[j]) + 0x9e3779b97f4a7c15ULL);
          h ^= mix(std::uint64_t(int(vartype(j))) + 0x632be59bd9b4e019ULL);
          return h;
        };
        using Column = std::vector<std::pair<HighsInt, double>>;
        auto column = [&](Index j) {
          Column c;
          for (HighsInt k = a->start_[j]; k < a->start_[j + 1]; ++k)
            c.emplace_back(a->index_[k], a->value_[k]);
          std::sort(c.begin(), c.end());
          return c;
        };
        auto same = [&](Index i, Index j) {
          return lp.col_cost_[i] == lp.col_cost_[j]
            && vartype(i) == vartype(j);
        };
        // the cost-free follower columns by key, in one sorted array
        std::vector<std::pair<std::uint64_t, Index>> fkeys;
        for (const Index j : free_followers)
          if (a->start_[j + 1] > a->start_[j])
            fkeys.emplace_back(key(j), j);
        if (fkeys.empty())
          return;
        std::sort(fkeys.begin(), fkeys.end());
        struct TwinClass
        {
          Column col;
          Index rep;
          std::vector<int> leaders, followers;
        };
        std::vector<TwinClass> classes;
        std::unordered_map<std::uint64_t, std::vector<std::size_t>> class_of;
        for (Index j = 0; j < n_ul; ++j)
          {
            if (a->start_[j + 1] == a->start_[j]) continue;
            const std::uint64_t h = key(j);
            auto lo = std::lower_bound(
              fkeys.begin(), fkeys.end(),
              std::make_pair(h, std::numeric_limits<Index>::min()));
            if (lo == fkeys.end() || lo->first != h) continue;
            Column c = column(j);
            bool joined = false;
            for (const std::size_t k : class_of[h])
              if (classes[k].col == c && same(classes[k].rep, j))
                {
                  classes[k].leaders.push_back(int(j));
                  joined = true;
                  break;
                }
            if (joined) continue;
            TwinClass tc;
            for (auto it = lo; it != fkeys.end() && it->first == h; ++it)
              if (same(it->second, j) && column(it->second) == c)
                tc.followers.push_back(int(it->second));
            if (tc.followers.empty()) continue;
            tc.col = std::move(c);
            tc.rep = j;
            tc.leaders.push_back(int(j));
            class_of[h].push_back(classes.size());
            classes.push_back(std::move(tc));
          }
        for (TwinClass& tc : classes)
          if (!tc.leaders.empty())
            {
              m.twin_leaders_.push_back(std::move(tc.leaders));
              m.twin_followers_.push_back(std::move(tc.followers));
            }
      }

      bool
      KktHeuristics::leader_lift(const RealVector& point, RealVector& lifted)
      {
        HeuristicManager& m = r_.heur_;
        if (!m.leader_twins_found_)
          {
            m.leader_twins_found_ = true;
            const HighsLp& lp = r_.model_.getLp();
            const Index n_ul = r_.data_.ul_num_primal_vars;
            const Index n_pv = r_.data_.num_primal_vars;
            if (n_ul > 0
                && n_pv > n_ul && Index(lp.num_col_) >= n_pv)
              {
                RealVector fcost(n_pv, Real(0));
                for (Count p = 0; p < r_.data_.dl.num_nonzeros(); ++p)
                  if (r_.data_.dl.index(p) < n_pv)
                    fcost[r_.data_.dl.index(p)] = r_.data_.dl.value(p);
                // the follower side first: cost-free follower columns; with
                // none there is nothing to compare and nothing to build
                std::vector<Index> free_followers;
                for (Index j = n_ul; j < n_pv; ++j)
                  if (fcost[j] == Real(0))
                    free_followers.push_back(j);
                if (!free_followers.empty())
                  detect_twins(free_followers);
              }
            if (root_primal_config().log && !m.twin_leaders_.empty())
              {
                std::size_t nl = 0, nf = 0;
                for (std::size_t k = 0; k < m.twin_leaders_.size(); ++k)
                  {
                    nl += m.twin_leaders_[k].size();
                    nf += m.twin_followers_[k].size();
                  }
                std::fprintf(stderr, "[leader-lift] twins classes=%d "
                             "leader=%d follower=%d\n",
                             int(m.twin_leaders_.size()), int(nl), int(nf));
              }
          }
        if (m.twin_leaders_.empty()
            || Dimension(point.size()) != ::beers::util::hgs_num_vars(r_.model_))
          return false;
        double tol = 1e-6;
        r_.model_.getOptionValue("mip_feasibility_tolerance", tol);
        RealVector out(point);
        int moved = 0;
        for (std::size_t k = 0; k < m.twin_leaders_.size(); ++k)
          for (const int y : m.twin_followers_[k])
            {
              const Real ly = eff_lb(y);
              if (!std::isfinite(ly)) continue;
              for (const int x : m.twin_leaders_[k])
                {
                  if (!(out[y] - ly > Real(tol))) break;   // y is empty
                  const Real t = std::min(out[y] - ly, eff_ub(x) - out[x]);
                  if (!(t > Real(tol))) continue;
                  out[x] += t;
                  out[y] -= t;
                  ++moved;
                }
            }
        if (moved == 0)
          return false;
        if (root_primal_config().log)
          std::fprintf(stderr, "[leader-lift] moves=%d\n", moved);
        lifted.swap(out);
        return true;
      }

      void
      KktHeuristics::adopt_effective_bounds(const HighsCallbackOutput* data_out)
      {
        if (!r_.heur_.eff_lb_.empty()) return;   // once
        if (!data_out || !data_out->effective_col_lower ||
            !data_out->effective_col_upper)
          return;
        const HighsLp& lp = r_.model_.getLp();
        const std::vector<double>& pl = *data_out->effective_col_lower;
        const std::vector<double>& pu = *data_out->effective_col_upper;
        const Index n = Index(lp.num_col_);
        if (Index(pl.size()) != n || Index(pu.size()) != n) return;
        RealVector lb(lp.col_lower_), ub(lp.col_upper_);
        const Index n_pv = r_.data_.num_primal_vars;
        const Index d0 = r_.first_dual_var_idx_;
        const Index d1 = d0 + Index(r_.data_.num_ll_duals());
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
        r_.heur_.eff_lb_ = std::move(lb);
        r_.heur_.eff_ub_ = std::move(ub);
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
        if (r_.heur_.dvs_) r_.heur_.dvs_.reset();
        if (r_.heur_.rounding_ &&
            !r_.heur_.rounding_->set_column_bounds(&r_.heur_.eff_lb_,
                                                   &r_.heur_.eff_ub_))
          r_.heur_.rounding_.reset();
        if (r_.heur_.greedy_ && r_.heur_.greedy_->ok())
          {
            Index nl = 0, nf = 0;
            r_.heur_.greedy_->apply_column_bounds(r_.heur_.eff_lb_,
                                                  r_.heur_.eff_ub_,
                                                  r_.first_dual_var_idx_,
                                                  nl, nf);
            double gate_tol = 1e-6;
            r_.model_.getOptionValue("mip_feasibility_tolerance", gate_tol);
            r_.heur_.greedy_->set_gate_tolerance(Real(gate_tol));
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
        // stderr: the root heuristics build their PADM instances inside a
        // CoutSilencer, which would swallow a std::cout line here.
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
        restrict_padm_duals(p, lb, ub, r_.ll_presolve_.pinned_dual_ids().size());
      }

  } // namespace core
} // namespace beers
