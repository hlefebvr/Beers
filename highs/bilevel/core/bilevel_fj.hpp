// -----------------------------------------------------------------------------
/// @file
/// @brief  Pair-aware Feasibility Jump for LP-LP bilevel (LPCC) KKT models:
///         a sigma-pattern generator run as a root-heuristic manager peer.
///
///         Pull-based variant of Feasibility Jump (Luteberget & Sartor, MPC
///         2023): variables are sampled from violated constraints and their
///         exact 1-D weighted-violation minimizer is evaluated fresh over
///         the breakpoint-candidate set -- correct for the CONCAVE min(a,b)
///         complementarity violation terms (FJ's convex early-stop is not).
///
///         FJ itself never fixes pair sides: it moves a continuous point and
///         hands near-complementary points to the rounding polisher (argmin
///         side decode + LP(sigma) solve).  Any feasible polish below the
///         cutoff is automatically a strict global improvement.
///         (design rationale + decision experiment: docs/heuristics.md)
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_BILEVEL_FJ_CCT
#define HIGHS_BILEVEL_BILEVEL_FJ_CCT 1

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <random>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include <Highs.h>

#include <bilevel/core/bilevel_rounding.hpp>
#include <bilevel/data/env_flag.hpp>
#include "bilevel/core/det_effort.hpp"

namespace highs::bilevel
{
  namespace core
  {
    namespace fj
    {
      // ---------------------------------------------------------------
      // static problem data (arrays extracted once from the KKT model)
      // ---------------------------------------------------------------
      struct FjProblem
      {
        using Real  = double;
        using Index = int;
        using Pair  = std::pair<Index, Index>;

        static constexpr Real kInf = 1e30;

        int num_col = 0, num_row = 0;
        std::vector<Real> col_lo, col_hi, obj;
        Real obj_offset = 0;
        std::vector<Real> row_lo, row_hi;
        std::vector<int>  cstart, cindex;   // colwise
        std::vector<Real> cvalue;
        std::vector<int>  rstart, rindex;   // rowwise
        std::vector<Real> rvalue;

        std::vector<Pair> col_pairs;   // (s, lambda): s-residual * lambda = 0
        std::vector<Pair> row_pairs;   // (row, dual): residual perp dual
        // Lockstep with col_pairs: the s side's residual is
        //   sign * (x[s] - bound), sign +1 / bound 0 for the historic slack
        // encoding, sign -1 / bound ub for an upper-side bound pair.
        std::vector<Real> cpair_sign;
        std::vector<Real> cpair_bound;

        std::vector<std::vector<int>> var_col_pairs;
        std::vector<std::vector<int>> var_dual_row_pairs;
        std::vector<int> row_row_pair;

        FjProblem(const Highs& src,
                   const std::vector<Pair>& cpairs,
                   const std::vector<Pair>& rpairs,
                   const std::vector<char>& cpair_at_upper,
                   const std::vector<Real>& cpair_bound_val)
          : col_pairs(cpairs), row_pairs(rpairs)
        {
          cpair_sign.assign(col_pairs.size(), Real(1));
          cpair_bound.assign(col_pairs.size(), Real(0));
          for (size_t k = 0; k < col_pairs.size(); ++k)
            {
              if (k < cpair_at_upper.size() && cpair_at_upper[k])
                cpair_sign[k] = Real(-1);
              if (k < cpair_bound_val.size()) cpair_bound[k] = cpair_bound_val[k];
            }
          const HighsLp& lp = src.getLp();
          num_col = int(lp.num_col_);
          num_row = int(lp.num_row_);
          col_lo = lp.col_lower_; col_hi = lp.col_upper_;
          obj = lp.col_cost_; obj_offset = lp.offset_;
          row_lo = lp.row_lower_; row_hi = lp.row_upper_;
          HighsSparseMatrix cw = lp.a_matrix_;
          cw.ensureColwise();
          cstart.assign(cw.start_.begin(), cw.start_.end());
          cindex.assign(cw.index_.begin(), cw.index_.end());
          cvalue.assign(cw.value_.begin(), cw.value_.end());
          HighsSparseMatrix rw = lp.a_matrix_;
          rw.ensureRowwise();
          rstart.assign(rw.start_.begin(), rw.start_.end());
          rindex.assign(rw.index_.begin(), rw.index_.end());
          rvalue.assign(rw.value_.begin(), rw.value_.end());

          var_col_pairs.assign(num_col, {});
          var_dual_row_pairs.assign(num_col, {});
          row_row_pair.assign(num_row, -1);
          for (int k = 0; k < (int)col_pairs.size(); ++k)
            {
              var_col_pairs[col_pairs[k].first].push_back(k);
              var_col_pairs[col_pairs[k].second].push_back(k);
            }
          for (int k = 0; k < (int)row_pairs.size(); ++k)
            {
              var_dual_row_pairs[row_pairs[k].second].push_back(k);
              row_row_pair[row_pairs[k].first] = k;
            }
        }
      };

      // Indexed set with O(1) insert / swap-remove and random access --
      // the violated-constraint sets, maintained incrementally per move.
      struct ViolSet
      {
        std::vector<int> items;
        std::vector<int> pos;   // pos[i] = index in items, or -1

        void init(int n) { items.clear(); pos.assign(n, -1); }
        size_t size() const { return items.size(); }
        void set(int i, bool v)
        {
          const bool in = pos[i] >= 0;
          if (v == in) return;
          if (v)
            {
              pos[i] = int(items.size());
              items.push_back(i);
            }
          else
            {
              const int p = pos[i], last = items.back();
              items[p] = last;
              pos[last] = p;
              items.pop_back();
              pos[i] = -1;
            }
        }
      };

      // ---------------------------------------------------------------
      // the pull-based FJ engine
      // ---------------------------------------------------------------
      class FjEngine
      {
      public:
        using Real  = FjProblem::Real;
        static constexpr Real kInf     = FjProblem::kInf;
        static constexpr Real kFeasTol = 1e-6;

        FjEngine(const FjProblem& p, unsigned seed)
          : p_(p), rng_(seed)
        {
          x_.assign(p_.num_col, 0.0);
          act_.assign(p_.num_row, 0.0);
          w_row_.assign(p_.num_row, 1.0);
          w_cpair_.assign(p_.col_pairs.size(), 1.0);
          w_rpair_.assign(p_.row_pairs.size(), 1.0);
          bump_cpair_.assign(p_.col_pairs.size(), 0.0);
          bump_rpair_.assign(p_.row_pairs.size(), 0.0);
          cutoff_ub_ = kInf;
          w_cutoff_ = 1.0;
          dual_in_own_row_.assign(p_.row_pairs.size(), 0);
          for (int k = 0; k < (int)p_.row_pairs.size(); ++k)
            {
              const auto& rp = p_.row_pairs[k];
              for (int e = p_.cstart[rp.second];
                   e < p_.cstart[rp.second + 1]; ++e)
                if (p_.cindex[e] == rp.first)
                  { dual_in_own_row_[k] = 1; break; }
            }
          for (int j = 0; j < p_.num_col; ++j)
            if (p_.obj[j] != 0) obj_support_.push_back(j);
        }

        void set_point(const std::vector<Real>& v)
        {
          for (int j = 0; j < p_.num_col; ++j)
            x_[j] = clamp(j < (int)v.size() ? v[j] : 0.0, p_.col_lo[j],
                          p_.col_hi[j]);
          rebuild();
        }

        void set_cutoff(Real ub) { cutoff_ub_ = ub; refresh_violated(); }
        void reset_weights()
        {
          std::fill(w_row_.begin(), w_row_.end(), 1.0);
          std::fill(w_cpair_.begin(), w_cpair_.end(), 1.0);
          std::fill(w_rpair_.begin(), w_rpair_.end(), 1.0);
          w_cutoff_ = 1.0;
        }

        const std::vector<Real>& point() const { return x_; }
        long long moves() const { return n_moves_; }
        long long minima() const { return n_minima_; }
        const std::vector<Real>& bump_cpair() const { return bump_cpair_; }
        const std::vector<Real>& bump_rpair() const { return bump_rpair_; }

        // one iteration: sample, evaluate, move (or bump weights + kick);
        // returns true when the move landed pair-feasible (polish trigger)
        bool step(int sample_constraints, int max_candidates)
        {
          collect_candidates(sample_constraints, max_candidates);
          int best_j = -1;
          Real best_t = 0, best_gain = 1e-12;
          for (int j : cand_)
            {
              Real t = x_[j], gain = 0;
              if (best_jump(j, t, gain) && gain > best_gain)
                { best_j = j; best_t = t; best_gain = gain; }
            }
          if (best_j >= 0)
            {
              apply(best_j, best_t);
              ++n_moves_;
              // viol_cpairs_/viol_rpairs_ track exactly the
              // pair_violation_count() predicate incrementally (same
              // kFeasTol test, maintained in apply()); the O(#pairs) fresh
              // scan here was the dominant per-step cost of the hot loop.
              assert((viol_cpairs_.size() == 0 && viol_rpairs_.size() == 0) ==
                     (pair_violation_count() == 0));
              return viol_cpairs_.size() == 0 && viol_rpairs_.size() == 0;
            }
          ++n_minima_;
          bump_weights();
          kick();
          return false;
        }

#ifndef NDEBUG
        // Assert-only oracle for the incremental viol_cpairs_/viol_rpairs_
        // tracking (see step()); the O(#pairs) fresh scan is exactly what
        // the incremental sets replaced in the hot loop.
        int pair_violation_count() const
        {
          int n = 0;
          for (int k = 0; k < (int)p_.col_pairs.size(); ++k)
            if (cpair_viol(k) > kFeasTol) ++n;
          for (const auto& rp : p_.row_pairs)
            if (std::min(pos(row_slack(rp.first)), pos(x_[rp.second]))
                > kFeasTol)
              ++n;
          return n;
        }
#endif

      private:
        static Real pos(Real v) { return v > 0 ? v : 0; }
        static Real clamp(Real v, Real lo, Real hi)
        { return std::max(lo, std::min(hi, v)); }

        Real row_slack(int i) const
        {
          if (p_.row_hi[i] < kInf && p_.row_lo[i] <= -kInf)
            return p_.row_hi[i] - act_[i];
          if (p_.row_lo[i] > -kInf && p_.row_hi[i] >= kInf)
            return act_[i] - p_.row_lo[i];
          return 0;
        }
        Real row_viol(int i) const
        {
          Real v = 0;
          if (p_.row_hi[i] <  kInf) v += pos(act_[i] - p_.row_hi[i]);
          if (p_.row_lo[i] > -kInf) v += pos(p_.row_lo[i] - act_[i]);
          return v;
        }
        // s-side residual of column pair k at the current point: the
        // signed distance of x[s] from the pair's reference bound
        // (sign +1 / bound 0 == the historic plain value).
        Real cpair_resid(int k) const
        {
          const auto& cp = p_.col_pairs[k];
          return p_.cpair_sign[k] * (x_[cp.first] - p_.cpair_bound[k]);
        }
        Real cpair_viol(int k) const
        {
          const auto& cp = p_.col_pairs[k];
          return std::min(pos(cpair_resid(k)), pos(x_[cp.second]));
        }
        Real rpair_viol(int k) const
        {
          const auto& rp = p_.row_pairs[k];
          return std::min(pos(row_slack(rp.first)), pos(x_[rp.second]));
        }
        // Objective value at the current point, maintained INCREMENTALLY by
        // apply() (rank-1 update, mirroring act_): the fresh O(|obj support|)
        // summation ran inside every best_jump/local_f cutoff term.
        Real cutoff_val() const
        {
#ifndef NDEBUG
          Real v = p_.obj_offset;
          for (int j : obj_support_) v += p_.obj[j] * x_[j];
          assert(std::fabs(v - obj_val_)
                 <= Real(1e-6) * std::max(Real(1), std::fabs(v)));
#endif
          return obj_val_;
        }
        Real cutoff_viol() const
        {
          if (cutoff_ub_ >= kInf) return 0;
          return pos(cutoff_val() - cutoff_ub_);
        }

        void rebuild()
        {
          std::fill(act_.begin(), act_.end(), 0.0);
          for (int j = 0; j < p_.num_col; ++j)
            {
              const Real xj = x_[j];
              if (xj == 0) continue;
              for (int e = p_.cstart[j]; e < p_.cstart[j + 1]; ++e)
                act_[p_.cindex[e]] += p_.cvalue[e] * xj;
            }
          obj_val_ = p_.obj_offset;
          for (int j : obj_support_) obj_val_ += p_.obj[j] * x_[j];
          refresh_violated();
        }

        void refresh_violated()
        {
          viol_rows_.init(p_.num_row);
          viol_cpairs_.init(int(p_.col_pairs.size()));
          viol_rpairs_.init(int(p_.row_pairs.size()));
          for (int i = 0; i < p_.num_row; ++i)
            viol_rows_.set(i, row_viol(i) > kFeasTol);
          for (int k = 0; k < (int)p_.col_pairs.size(); ++k)
            viol_cpairs_.set(k, cpair_viol(k) > kFeasTol);
          for (int k = 0; k < (int)p_.row_pairs.size(); ++k)
            viol_rpairs_.set(k, rpair_viol(k) > kFeasTol);
        }

        void collect_candidates(int sample_constraints, int max_candidates)
        {
          // seen_ is only ever set for entries pushed into cand_ (add_var),
          // so resetting exactly the previous candidate set -- capped at
          // max_candidates, ~25 -- replaces the O(num_col) assign that ran
          // every step.
          if (seen_.size() != size_t(p_.num_col))
            seen_.assign(p_.num_col, 0);
          else
            for (int j : cand_) seen_[j] = 0;
          cand_.clear();
          const size_t nv =
            viol_rows_.size() + viol_cpairs_.size() + viol_rpairs_.size()
            + (cutoff_viol() > kFeasTol ? 1 : 0);
          if (nv == 0) return;
          for (int s = 0; s < sample_constraints
                          && (int)cand_.size() < max_candidates; ++s)
            {
              size_t r = rng_() % nv;
              if (r < viol_rows_.size())
                add_row_vars(viol_rows_.items[r], max_candidates);
              else if ((r -= viol_rows_.size()) < viol_cpairs_.size())
                {
                  const auto& cp = p_.col_pairs[viol_cpairs_.items[r]];
                  add_var(cp.first); add_var(cp.second);
                }
              else if ((r -= viol_cpairs_.size()) < viol_rpairs_.size())
                {
                  const auto& rp = p_.row_pairs[viol_rpairs_.items[r]];
                  add_var(rp.second);
                  add_row_vars(rp.first, max_candidates);
                }
              else
                for (int q = 0; q < 10 && !obj_support_.empty()
                                && (int)cand_.size() < max_candidates; ++q)
                  add_var(obj_support_[rng_() % obj_support_.size()]);
            }
        }

        void add_var(int j)
        {
          if (!seen_[j] && p_.col_lo[j] < p_.col_hi[j])
            { seen_[j] = 1; cand_.push_back(j); }
        }
        void add_row_vars(int i, int max_candidates)
        {
          const int len = p_.rstart[i + 1] - p_.rstart[i];
          const int take = std::min(len, 10);
          for (int s = 0; s < take && (int)cand_.size() < max_candidates;
               ++s)
            add_var(p_.rindex[p_.rstart[i]
                              + (len <= 10 ? s : (int)(rng_() % len))]);
        }

        // Exact 1-D minimization of the local weighted violation via an
        // analytic EVENT SWEEP: each term contributes its slope-change
        // events (negative deltas from the concave min(a,b) pair terms are
        // fine -- the sweep tracks values, not convexity), the sorted
        // events are walked once accumulating the value, and the minimum
        // over all kinks/bounds is exact.  O(E log E) per jump, which is
        // what makes dense KKT columns affordable.
        //
        // best_t is the best NON-current value (usable as an uphill kick),
        // gain relative to the current value decides improvement.
        bool best_jump(int j, Real& best_t, Real& gain)
        {
          const Real lo = p_.col_lo[j], hi = p_.col_hi[j];
          ev_.clear();
          Real base_slope = 0;
          auto event = [&](Real t, Real d) { ev_.push_back({t, d}); };

          for (int e = p_.cstart[j]; e < p_.cstart[j + 1]; ++e)
            {
              const int  i = p_.cindex[e];
              const Real a = p_.cvalue[e];
              if (a == 0) continue;
              const Real w = w_row_[i];
              const Real rest = act_[i] - a * x_[j];
              // row hinge: slope -w|a| left of the feasible band, 0 inside,
              // +w|a| right of it (band endpoints from the finite bounds)
              if (p_.row_hi[i] < kInf)
                {
                  event((p_.row_hi[i] - rest) / a, w * std::fabs(a));
                  if (a < 0) base_slope -= w * std::fabs(a);
                }
              if (p_.row_lo[i] > -kInf)
                {
                  event((p_.row_lo[i] - rest) / a, w * std::fabs(a));
                  if (a > 0) base_slope -= w * std::fabs(a);
                }
              // row-pair term on this row: min(pos(s(t)), dual)
              const int rp = p_.row_row_pair[i];
              if (rp >= 0)
                {
                  const Real wp = w_rpair_[rp];
                  Real s0, s1;   // slack s(t) = s0 + s1 t (one-sided rows)
                  if (p_.row_hi[i] < kInf && p_.row_lo[i] <= -kInf)
                    { s0 = p_.row_hi[i] - rest; s1 = -a; }
                  else if (p_.row_lo[i] > -kInf && p_.row_hi[i] >= kInf)
                    { s0 = rest - p_.row_lo[i]; s1 = a; }
                  else
                    goto colpairs_done_row;   // two-sided: term is 0
                  {
                    const int d = p_.row_pairs[rp].second;
                    if (d != j)
                      {
                        const Real dv = pos(x_[d]);
                        if (dv > 0)
                          {
                            // slope wp*s1 inside the band 0 < s(t) < dv
                            const Real r1 = -s0 / s1, r2 = (dv - s0) / s1;
                            event(std::min(r1, r2),  wp * s1);
                            event(std::max(r1, r2), -wp * s1);
                          }
                      }
                    else
                      {
                        // dual in its own row: min(pos(s0+s1 t), pos(t)) --
                        // probe the slope on each segment between the <=3
                        // breakpoints (arm roots + arm crossing)
                        bp_.clear();
                        bp_.push_back(0.0);
                        bp_.push_back(-s0 / s1);
                        if (std::fabs(1 - s1) > 1e-12)
                          bp_.push_back(s0 / (1 - s1));
                        std::sort(bp_.begin(), bp_.end());
                        auto seg_slope = [&](Real m)
                        {
                          const Real u = s0 + s1 * m;
                          const Real su = u > 0 ? s1 : 0;
                          const Real sv = m > 0 ? 1.0 : 0.0;
                          return wp * (pos(u) < pos(m) ? su
                                       : pos(u) > pos(m) ? sv
                                       : std::min(su, sv));
                        };
                        Real left = seg_slope(bp_.front() - 1);
                        base_slope += left;
                        for (size_t q = 0; q < bp_.size(); ++q)
                          {
                            const Real m = (q + 1 < bp_.size())
                              ? Real(0.5) * (bp_[q] + bp_[q + 1])
                              : bp_[q] + 1;
                            const Real right = seg_slope(m);
                            if (right != left)
                              event(bp_[q], right - left);
                            left = right;
                          }
                      }
                  }
                colpairs_done_row:;
                }
            }
          for (int k : p_.var_col_pairs[j])
            {
              const auto& cp = p_.col_pairs[k];
              if (cp.second == j)
                {
                  // j is the dual side: term = min(pos(t), beta) with beta
                  // the partner's RESIDUAL at the current point.  Kinks at
                  // t = 0 and t = beta, as always.
                  const Real beta = pos(cpair_resid(k));
                  if (beta > 0)
                    {
                      event(0.0,   w_cpair_[k]);
                      event(beta, -w_cpair_[k]);
                    }
                }
              else
                {
                  // j is the s side: term = min(pos(sign*(t - b)), beta).
                  // sign +1: rises on [b, b+beta] -- kinks at b (+w) and
                  // b+beta (-w); the historic b == 0 case exactly.
                  // sign -1 (upper-side pair): falls on [b-beta, b] --
                  // kinks at b-beta (-w) and b (+w).  Slopes are what the
                  // sweep integrates; the constant offset before the first
                  // kink is carried by local_f at the anchor.
                  const Real beta = pos(x_[cp.second]);
                  if (beta > 0)
                    {
                      const Real b = p_.cpair_bound[k];
                      if (p_.cpair_sign[k] > 0)
                        {
                          event(b,        w_cpair_[k]);
                          event(b + beta, -w_cpair_[k]);
                        }
                      else
                        {
                          event(b - beta, -w_cpair_[k]);
                          event(b,        w_cpair_[k]);
                        }
                    }
                }
            }
          for (int k : p_.var_dual_row_pairs[j])
            {
              if (dual_in_own_row_[k]) continue;   // handled via the row
              const Real sp = pos(row_slack(p_.row_pairs[k].first));
              if (sp > 0)
                {
                  event(0.0, w_rpair_[k]);
                  event(sp, -w_rpair_[k]);
                }
            }
          if (cutoff_ub_ < kInf && p_.obj[j] != 0)
            {
              const Real a = p_.obj[j];
              const Real rest = cutoff_val() - a * x_[j];
              event((cutoff_ub_ - rest) / a, w_cutoff_ * std::fabs(a));
              if (a < 0) base_slope -= w_cutoff_ * std::fabs(a);
            }
          event(0.0, 0.0);   // t = 0 is always a candidate jump target

          std::sort(ev_.begin(), ev_.end());

          // anchor at the domain start (virtual when lb = -inf)
          const Real t_start = lo > -kInf
            ? lo : std::min(std::min(x_[j], ev_.front().first), Real(0)) - 1;
          const Real f0 = local_f(j, x_[j]);
          Real cur_t = t_start;
          Real cur_f = local_f(j, t_start);
          Real slope = base_slope;
          size_t idx = 0;
          while (idx < ev_.size() && ev_[idx].first <= t_start + 1e-12)
            slope += ev_[idx++].second;

          Real best_f = kInf;
          bool have = false;
          auto consider = [&](Real t, Real f)
          {
            if (t < lo - 1e-12 || t > hi + 1e-12) return;
            if (std::fabs(t - x_[j]) < 1e-12) return;
            if (!have || f < best_f - 1e-12)
              { best_f = f; best_t = clamp(t, lo, hi); have = true; }
            if (check_) ts_.push_back(clamp(t, lo, hi));
          };
          if (check_) ts_.clear();
          if (lo > -kInf)
            consider(t_start, cur_f);
          while (idx < ev_.size() && ev_[idx].first < hi + 1e-12)
            {
              const Real tau = ev_[idx].first;
              cur_f += slope * (tau - cur_t);
              cur_t = tau;
              while (idx < ev_.size() && ev_[idx].first <= tau + 1e-12)
                slope += ev_[idx++].second;
              consider(tau, cur_f);
            }
          if (hi < kInf)
            {
              cur_f += slope * (hi - cur_t);
              consider(hi, cur_f);
            }
          if (!have) return false;

          if (check_ && checks_ < 200000)
            {
              ++checks_;
              Real brute = kInf;
              for (Real t : ts_)
                brute = std::min(brute, local_f(j, t));
              if (std::fabs(brute - best_f)
                  > 1e-6 * std::max(Real(1), std::fabs(brute)))
                {
                  ++check_fails_;
                  std::fprintf(stderr,
                    "[fj-check] j=%d sweep=%.12g brute=%.12g (fail %lld)\n",
                    j, best_f, brute, check_fails_);
                }
            }

          gain = f0 - best_f;
          return gain > 0;
        }

      public:
        void enable_check() { check_ = true; }
        long long check_fails() const { return check_fails_; }

      private:

        Real local_f(int j, Real t)
        {
          const Real dt = t - x_[j];
          Real f = 0;
          for (int e = p_.cstart[j]; e < p_.cstart[j + 1]; ++e)
            {
              const int  i = p_.cindex[e];
              const Real a = act_[i] + p_.cvalue[e] * dt;
              Real v = 0;
              if (p_.row_hi[i] <  kInf) v += pos(a - p_.row_hi[i]);
              if (p_.row_lo[i] > -kInf) v += pos(p_.row_lo[i] - a);
              f += w_row_[i] * v;
              const int rp = p_.row_row_pair[i];
              if (rp >= 0)
                {
                  Real s = 0;
                  if (p_.row_hi[i] < kInf && p_.row_lo[i] <= -kInf)
                    s = p_.row_hi[i] - a;
                  else if (p_.row_lo[i] > -kInf && p_.row_hi[i] >= kInf)
                    s = a - p_.row_lo[i];
                  const int d = p_.row_pairs[rp].second;
                  const Real dv = (d == j) ? t : x_[d];
                  f += w_rpair_[rp] * std::min(pos(s), pos(dv));
                }
            }
          for (int k : p_.var_col_pairs[j])
            {
              const auto& cp = p_.col_pairs[k];
              // s side enters as its RESIDUAL from the pair's reference
              // bound (sign +1 / bound 0 == the historic plain value)
              const Real xs = (cp.first == j) ? t : x_[cp.first];
              const Real va = p_.cpair_sign[k] * (xs - p_.cpair_bound[k]);
              const Real vb = (cp.second == j) ? t : x_[cp.second];
              f += w_cpair_[k] * std::min(pos(va), pos(vb));
            }
          for (int k : p_.var_dual_row_pairs[j])
            {
              const auto& rp = p_.row_pairs[k];
              if (dual_in_own_row_[k]) continue;   // handled via the row
              f += w_rpair_[k] * std::min(pos(row_slack(rp.first)), pos(t));
            }
          if (cutoff_ub_ < kInf && p_.obj[j] != 0)
            f += w_cutoff_ * pos(cutoff_val() + p_.obj[j] * dt - cutoff_ub_);
          return f;
        }

        // incremental: only rows/pairs the moved variable touches are
        // re-classified -- O(col nnz + pairs of j) instead of O(m + pairs)
        void apply(int j, Real t)
        {
          const Real dt = t - x_[j];
          x_[j] = t;
          obj_val_ += p_.obj[j] * dt;   // see cutoff_val()
          for (int e = p_.cstart[j]; e < p_.cstart[j + 1]; ++e)
            {
              const int i = p_.cindex[e];
              act_[i] += p_.cvalue[e] * dt;
              viol_rows_.set(i, row_viol(i) > kFeasTol);
              const int rp = p_.row_row_pair[i];
              if (rp >= 0)
                viol_rpairs_.set(rp, rpair_viol(rp) > kFeasTol);
            }
          for (int k : p_.var_col_pairs[j])
            viol_cpairs_.set(k, cpair_viol(k) > kFeasTol);
          for (int k : p_.var_dual_row_pairs[j])
            viol_rpairs_.set(k, rpair_viol(k) > kFeasTol);
        }

        void bump_weights()
        {
          for (int i : viol_rows_.items)   w_row_[i]   += 1.0;
          // pair bumps also accumulate into never-reset counters: the
          // cumulative per-pair difficulty profile handed to PADM (B+)
          for (int k : viol_cpairs_.items)
            { w_cpair_[k] += 1.0; bump_cpair_[k] += 1.0; }
          for (int k : viol_rpairs_.items)
            { w_rpair_[k] += 1.0; bump_rpair_[k] += 1.0; }
          if (cutoff_viol() > kFeasTol) w_cutoff_ += 1.0;
        }

        void kick()
        {
          collect_candidates(1, 20);
          int best_j = -1; Real best_t = 0, best_f = kInf;
          for (int j : cand_)
            {
              Real t = x_[j], g = 0;
              best_jump(j, t, g);
              if (t == x_[j]) continue;
              const Real f = local_f(j, t);
              if (f < best_f) { best_f = f; best_t = t; best_j = j; }
            }
          if (best_j >= 0 && std::fabs(best_t - x_[best_j]) > 1e-12)
            apply(best_j, best_t);
        }

        const FjProblem& p_;
        std::mt19937 rng_;
        std::vector<Real> x_, act_, w_row_, w_cpair_, w_rpair_;
        std::vector<Real> bump_cpair_, bump_rpair_;  // cumulative, never reset
        Real cutoff_ub_, w_cutoff_;
        Real obj_val_ = 0;   // incremental objective (see cutoff_val())
        ViolSet viol_rows_, viol_cpairs_, viol_rpairs_;
        std::vector<int> cand_, obj_support_;
        std::vector<char> seen_, dual_in_own_row_;
        std::vector<Real> ts_, bp_;
        std::vector<std::pair<Real, Real>> ev_;   // (t, slope delta)
        bool check_ = false;                      // HBS_FJ_CHECK cross-check
        long long checks_ = 0, check_fails_ = 0;
        long long n_moves_ = 0, n_minima_ = 0;
      };

      // ---------------------------------------------------------------
      // the driver: FJ loop + sigma dedup + polish via BilevelRounding
      // ---------------------------------------------------------------
      class FjHeuristic
      {
      public:
        using Real = double;
        using Pair = FjProblem::Pair;
        static constexpr Real kInf = FjProblem::kInf;

        FjHeuristic(const Highs& src,
                     const std::vector<Pair>& col_pairs,
                     const std::vector<Pair>& row_pairs,
                     const std::vector<char>& cpair_at_upper,
                     const std::vector<Real>& cpair_bound_val)
          : problem_(src, col_pairs, row_pairs, cpair_at_upper,
                     cpair_bound_val)
        {}

        // Bus hooks (both optional): `publish` hands an FJ-certified
        // improvement (obj, full vector) to the shared incumbent so PADM's
        // improvement rounds cut below it; `snapshot` returns true with a
        // better foreign point (epoch-guarded, cheap when nothing changed)
        // which FJ adopts as its new seed + cutoff -- the lazy-seed side.
        using PublishFn  = std::function<void(Real,
                                               const std::vector<Real>&)>;
        using SnapshotFn = std::function<bool(long&, Real&,
                                               std::vector<Real>&)>;

        // Run FJ seeded at `seed` (a full original-space vector; empty ->
        // bound-projected zeros).  incumbent_obj < inf arms the cutoff row.
        // Polishing (sigma decode + LP) goes through `polisher`; the caller
        // must run this off the engine thread (the polish LPs solve here).
        // Returns true when a point strictly better than incumbent_obj was
        // certified; best_full()/best_obj() hold it.  `found` stays false
        // when the current best is a foreign (bus) point.
        bool
        run(const std::vector<Real>& seed, Real incumbent_obj,
            rounding::BilevelRounding& polisher, Real time_cap,
            PublishFn publish = {}, SnapshotFn snapshot = {})
        {
          const auto t0 = std::chrono::steady_clock::now();
          // Deterministic clock for the burst: FJ is NOT LP-bound, so its
          // work model has two terms (engine steps + polish LP ticks), each
          // converted to seconds at its own calibrated rate.
          // (rationale: docs/determinism.md)
          long long fj_steps = 0;
          const double polish_ticks0 =
            det_effort() ? polisher.polish_ticks() : 0.0;
          auto elapsed = [&] {
            if (det_effort())
              return Real(double(fj_steps) / det_fj_steps_per_sec()
                          + (polisher.polish_ticks() - polish_ticks0)
                              / det_ticks_per_sec());
            return std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - t0).count();
          };

          const bool check = ::highs::bilevel::util::hbs_env_on("HBS_FJ_CHECK", false);
          Real best = incumbent_obj;
          bool found = false;
          if (!seed.empty())
            sigmas_.insert(polisher.decode_key(seed));

          // Adaptive stall handling: when a walk stops producing NEW side
          // assignments for HBS_FJ_STALL_SECS this trajectory is done --
          // RESTART with a fresh RNG seed (diversity across walks) while
          // time remains.  A walk that stalled without a single new sigma
          // exhausted its seed's neighbourhood: exit entirely, so easy
          // instances never burn the full cap.
          Real stall = Real(0.5);
          if (const char* s = std::getenv("HBS_FJ_STALL_SECS"))
            stall = Real(std::atof(s));
          // per-walk cap: even a continuously-progressing walk restarts a
          // few times per run -- trajectory diversity beats one long walk
          // (the sigma dedup makes every restart explore new ground)
          Real walk_cap = std::max(stall, time_cap / Real(4));
          if (const char* s = std::getenv("HBS_FJ_WALK_SECS"))
            walk_cap = std::max(stall, Real(std::atof(s)));

          // HBS_FJ_SEED shifts the walk-RNG base seed: replicate studies
          // need independent trajectories, and FJ outcomes are otherwise
          // only perturbed by wall-clock jitter
          unsigned rng_seed =
            42 + unsigned(::highs::bilevel::util::hbs_env_int("HBS_FJ_SEED", 0))
                   * 1000003u;
          long bus_seen = 0;
          long long minima = 0, check_fails = 0;
          // The FIRST walk of each run starts at the caller's `seed`.
          // best_full_ is a MEMBER that persists across calls, so starting
          // every walk there meant that from the second run() on the passed
          // seed only primed sigmas_ -- the node burst never started from the
          // node LP point the cadence had just published for it, and the
          // dedup key it inserted named a point the walk never visited.
          // Later restarts WITHIN a run still resume from the run's best:
          // that is where the armed cutoff has traction, and it is the
          // behaviour the restart loop was written for.  (backlog 4.4)
          bool first_walk = true;
          while (elapsed() < time_cap)
            {
              FjEngine engine(problem_, rng_seed++);
              if (check)
                engine.enable_check();
              const std::vector<Real>& start =
                (first_walk && !seed.empty())
                  ? seed
                  : (!best_full_.empty() ? best_full_ : seed);
              first_walk = false;
              engine.set_point(start);
              auto arm = [&](Real ub)
              { engine.set_cutoff(ub - Real(1e-4)
                                  * std::max(Real(1), std::fabs(ub))); };
              if (best < kInf)
                arm(best);

              // lazy-seed adoption: a better foreign incumbent becomes the
              // new seed + cutoff; `found` drops (best is no longer ours)
              auto adopt = [&]() -> bool
              {
                if (!snapshot) return false;
                Real bobj;
                std::vector<Real> bfull;
                if (!snapshot(bus_seen, bobj, bfull)) return false;
                if (!(bobj < best - Real(1e-6)
                              * std::max(Real(1), std::fabs(bobj))))
                  return false;
                best = bobj;
                best_full_ = std::move(bfull);
                found = false;
                sigmas_.insert(polisher.decode_key(best_full_));
                engine.set_point(best_full_);
                engine.reset_weights();
                arm(best);
                return true;
              };
              adopt();

              const Real walk_t0 = elapsed();
              Real last_progress = walk_t0;
              long long since_polish = 0;
              bool progressed = false;
              while (elapsed() < time_cap)
                {
                  if (elapsed() - last_progress > stall
                      || elapsed() - walk_t0 > walk_cap)
                    break;
                  ++fj_steps;
                  const bool pair_ok = engine.step(12, 25);
                  ++since_polish;
                  if (!pair_ok
                      && !(engine.minima() > 0 && since_polish >= 2000))
                    continue;
                  since_polish = 0;
                  ++triggers_;
                  if (adopt())
                    {
                      last_progress = elapsed();
                      progressed = true;
                      continue;
                    }

                  const std::string key =
                    polisher.decode_key(engine.point());
                  if (!sigmas_.insert(key).second)
                    continue;
                  last_progress = elapsed();
                  progressed = true;
                  ++polish_tries_;
                  const Real cap = std::max(Real(0.2),
                    std::min(Real(1), time_cap - elapsed()));
                  if (!polisher.run(engine.point(), cap,
                                    /*kkt_consistent=*/true))
                    continue;
                  ++polish_feas_;
                  const Real obj = polisher.best_obj();
                  const bool better =
                    obj < best - Real(1e-6) * std::max(Real(1),
                                                       std::fabs(best));
                  if (better || best >= kInf)
                    {
                      best = obj;
                      best_full_ = polisher.best_full();
                      found = true;
                      if (publish)
                        publish(best, best_full_);
                    }
                  // improvement or tie-plateau walk: continue from the new
                  // face's point under the (re)armed cutoff pressure
                  engine.set_point(polisher.best_full());
                  engine.reset_weights();
                  arm(best);
                }
              moves_ += engine.moves();
              minima += engine.minima();
              check_fails += engine.check_fails();
              // fold this walk's pair bumps into the run-spanning profile
              if (bumps_cpair_.size() != problem_.col_pairs.size())
                bumps_cpair_.assign(problem_.col_pairs.size(), 0.0);
              if (bumps_rpair_.size() != problem_.row_pairs.size())
                bumps_rpair_.assign(problem_.row_pairs.size(), 0.0);
              for (size_t k = 0; k < bumps_cpair_.size(); ++k)
                bumps_cpair_[k] += engine.bump_cpair()[k];
              for (size_t k = 0; k < bumps_rpair_.size(); ++k)
                bumps_rpair_[k] += engine.bump_rpair()[k];
              if (!progressed)
                break;   // neighbourhood dry; restarts would replay it
            }
          best_obj_ = best;
          if (check_fails > 0)
            std::fprintf(stderr, "[fj-check] %lld sweep mismatches!\n",
                         check_fails);
          if (::highs::bilevel::util::hbs_env_on("HBS_FJ_DEBUG", false))
            std::fprintf(stderr,
              "[fj-dbg] moves=%lld (%.0f/s) minima=%lld triggers=%lld "
              "polish=%lld/%lld sigmas=%zu restarts=%u secs=%.2f\n",
              moves_, moves_ / std::max(Real(1e-9), elapsed()), minima,
              triggers_, polish_feas_, polish_tries_, sigmas_.size(),
              rng_seed - 43, elapsed());
          return found;
        }

        Real best_obj() const { return best_obj_; }
        const std::vector<Real>& best_full() const { return best_full_; }
        // Cumulative GLS bump counts per pair (aligned with the pair
        // vectors the heuristic was constructed with), across all walks
        // and run() calls -- the difficulty profile PADM's per-pair
        // penalty weights are derived from (option B+). Empty until the
        // first walk completes.
        const std::vector<Real>& bump_counts_cpair() const
        { return bumps_cpair_; }
        const std::vector<Real>& bump_counts_rpair() const
        { return bumps_rpair_; }

      private:
        FjProblem problem_;
        std::unordered_set<std::string> sigmas_;
        std::vector<Real> bumps_cpair_, bumps_rpair_;
        std::vector<Real> best_full_;
        Real best_obj_ = kInf;
        long long moves_ = 0, triggers_ = 0;
        long long polish_tries_ = 0, polish_feas_ = 0;
      };
    } // namespace fj
  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_BILEVEL_FJ_CCT
