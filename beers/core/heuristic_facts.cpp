// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicFacts bodies (see heuristic_facts.h): the effective
///         bounds, the root-bound test, the point-in-hand test, and the
///         leader twins with the leader-lifted root point.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/heuristic_facts.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

#include <beers/data/instance_data.h>
#include <beers/data/model_ops.h>
#include "beers/mip/MipHeuristicHook.h"
#include "beers/mip/root_primal.hpp"

namespace beers
{
  namespace core
  {
      bool
      HeuristicFacts::point_in_hand(Real primal_bound) const
      {
        if (pass_has_point_)
          return pass_has_point_();
        return heuristicPointInHand(double(primal_bound),
                                    double(root_dual_bound_));
      }

      HeuristicFacts::Real
      HeuristicFacts::eff_lb(const Highs& model, Index col) const
      {
        return eff_lb_.empty()
                 ? ::beers::util::hgs_lb(model, col)
                 : eff_lb_[col];
      }

      HeuristicFacts::Real
      HeuristicFacts::eff_ub(const Highs& model, Index col) const
      {
        return eff_ub_.empty()
                 ? ::beers::util::hgs_ub(model, col)
                 : eff_ub_[col];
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
      // the leader columns, into twin_leaders_ / twin_followers_.
      // A column's key is an order-independent hash of its entries, its
      // cost and its integrality, computed without allocation.  The
      // follower keys go into one sorted array; a sorted copy of a column
      // is built only for a leader column whose key matches a follower key
      // (and for those followers), and the twin test compares the copies
      // exactly.
      void
      HeuristicFacts::detect_twins(const KktView& v,
                                   const std::vector<Index>& free_followers)
      {
        const HighsLp& lp = v.model.getLp();
        const Index n_ul = v.data.ul_num_primal_vars;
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
              twin_leaders_.push_back(std::move(tc.leaders));
              twin_followers_.push_back(std::move(tc.followers));
            }
      }

      bool
      HeuristicFacts::leader_lift(const KktView& v,
                                  const HeuristicOptions& options,
                                  const RealVector& point, RealVector& lifted)
      {
        if (!leader_twins_found_)
          {
            leader_twins_found_ = true;
            const HighsLp& lp = v.model.getLp();
            const Index n_ul = v.data.ul_num_primal_vars;
            const Index n_pv = v.data.num_primal_vars;
            if (n_ul > 0
                && n_pv > n_ul && Index(lp.num_col_) >= n_pv)
              {
                RealVector fcost(n_pv, Real(0));
                for (Count p = 0; p < v.data.dl.num_nonzeros(); ++p)
                  if (v.data.dl.index(p) < n_pv)
                    fcost[v.data.dl.index(p)] = v.data.dl.value(p);
                // the follower side first: cost-free follower columns; with
                // none there is nothing to compare and nothing to build
                std::vector<Index> free_followers;
                for (Index j = n_ul; j < n_pv; ++j)
                  if (fcost[j] == Real(0))
                    free_followers.push_back(j);
                if (!free_followers.empty())
                  detect_twins(v, free_followers);
              }
            if (root_primal_log() && !twin_leaders_.empty())
              {
                std::size_t nl = 0, nf = 0;
                for (std::size_t k = 0; k < twin_leaders_.size(); ++k)
                  {
                    nl += twin_leaders_[k].size();
                    nf += twin_followers_[k].size();
                  }
                std::fprintf(stderr, "[leader-lift] twins classes=%d "
                             "leader=%d follower=%d\n",
                             int(twin_leaders_.size()), int(nl), int(nf));
              }
          }
        if (twin_leaders_.empty()
            || Dimension(point.size()) != ::beers::util::hgs_num_vars(v.model))
          return false;
        const double tol = options.feasibility_tol;
        RealVector out(point);
        int moved = 0;
        for (std::size_t k = 0; k < twin_leaders_.size(); ++k)
          for (const int y : twin_followers_[k])
            {
              const Real ly = eff_lb(v.model, y);
              if (!std::isfinite(ly)) continue;
              for (const int x : twin_leaders_[k])
                {
                  if (!(out[y] - ly > Real(tol))) break;   // y is empty
                  const Real t = std::min(out[y] - ly,
                                          eff_ub(v.model, x) - out[x]);
                  if (!(t > Real(tol))) continue;
                  out[x] += t;
                  out[y] -= t;
                  ++moved;
                }
            }
        if (moved == 0)
          return false;
        if (root_primal_log())
          std::fprintf(stderr, "[leader-lift] moves=%d\n", moved);
        lifted.swap(out);
        return true;
      }

      bool
      HeuristicFacts::at_root_bound(double obj,
                                    const HeuristicOptions& options) const
      {
        const double lb = double(root_dual_bound_);
        if (!(std::fabs(lb) < 1e30) || !(std::fabs(obj) < 1e30))
          return false;
        // The solver's own stop (HighsMipSolverData::computeNewUpperLimit
        // for a continuous objective): lb >= ub - max(rel * |ub|, abs), with
        // |ub| the original-space objective.  NOT rel * max(1, |ub|): below
        // |ub| = 1 that is an absolute 1e-4 the solver does not grant, so
        // the root stack would skip its engines (PADM, DVS, the whole
        // portfolio under bilevel_root_dual_overlay) on a root the tree still has to
        // close.  The integral-objective rounding only makes the solver
        // stop earlier, so this test stays on the safe side of it.
        return obj - lb <= std::max(options.opt_gap_tol() * std::fabs(obj),
                                    options.abs_gap_tol());
      }

  } // namespace core
} // namespace beers
