// -----------------------------------------------------------------------------
/// @file
/// @brief  Pair-aware Feasibility Jump for LP-LP bilevel (LPCC) KKT models:
///         a sigma-pattern generator run as a root-heuristic manager peer.
///
///         Pull-based variant of Feasibility Jump (Luteberget & Sartor, MPC
///         2023): variables are sampled from violated constraints and their
///         exact 1-D weighted-violation minimizer is evaluated fresh over
///         the breakpoint-candidate set -- correct for the CONCAVE min(a,b)
///         complementarity violation terms (FJ's convex early-stop is not),
///         and it survives dense KKT matrices where push-based score
///         maintenance collapses.  GLS weight bumps + an uphill kick escape
///         local minima; a soft objective-cutoff row armed at the incumbent
///         provides improvement pressure; restarts from every feasible
///         polish walk tie plateaus.
///
///         FJ itself never fixes pair sides: it moves a continuous point
///         whose min(a,b) terms pressure one side of each pair toward zero,
///         and hands near-complementary points to the rounding polisher
///         (argmin side decode + LP(sigma) solve).  Any feasible polish
///         below the cutoff is automatically a strict global improvement.
///
///         Decision experiment (offline prototype, 2026-07-15): finds exact
///         optima where root rounding fails (interdiction55-10), feasible
///         incumbents on tree/rndgraph, plateau-walk improvements; sparse
///         families only.
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_BILEVEL_FJ_CCT
#define HIGHS_BILEVEL_BILEVEL_FJ_CCT 1

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <random>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include <Highs.h>

#include <bilevel/core/bilevel_rounding.hpp>

namespace highs::bilevel
{
  namespace core
  {
    namespace fj
    {
      // ---------------------------------------------------------------
      // static problem data (arrays extracted once from the KKT model)
      // ---------------------------------------------------------------
      struct Fj_Problem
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

        std::vector<Pair> col_pairs;   // (s, lambda): s * lambda = 0
        std::vector<Pair> row_pairs;   // (row, dual): residual perp dual

        std::vector<std::vector<int>> var_col_pairs;
        std::vector<std::vector<int>> var_dual_row_pairs;
        std::vector<int> row_row_pair;

        Fj_Problem(const Highs& src,
                   const std::vector<Pair>& cpairs,
                   const std::vector<Pair>& rpairs)
          : col_pairs(cpairs), row_pairs(rpairs)
        {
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

      // ---------------------------------------------------------------
      // the pull-based FJ engine
      // ---------------------------------------------------------------
      class Fj_Engine
      {
      public:
        using Real  = Fj_Problem::Real;
        static constexpr Real kInf     = Fj_Problem::kInf;
        static constexpr Real kFeasTol = 1e-6;

        Fj_Engine(const Fj_Problem& p, unsigned seed)
          : p_(p), rng_(seed)
        {
          x_.assign(p_.num_col, 0.0);
          act_.assign(p_.num_row, 0.0);
          w_row_.assign(p_.num_row, 1.0);
          w_cpair_.assign(p_.col_pairs.size(), 1.0);
          w_rpair_.assign(p_.row_pairs.size(), 1.0);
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
              return pair_violation_count() == 0;
            }
          ++n_minima_;
          bump_weights();
          kick();
          return false;
        }

        int pair_violation_count() const
        {
          int n = 0;
          for (const auto& cp : p_.col_pairs)
            if (std::min(pos(x_[cp.first]), pos(x_[cp.second])) > kFeasTol)
              ++n;
          for (const auto& rp : p_.row_pairs)
            if (std::min(pos(row_slack(rp.first)), pos(x_[rp.second]))
                > kFeasTol)
              ++n;
          return n;
        }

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
        Real cpair_viol(int k) const
        {
          const auto& cp = p_.col_pairs[k];
          return std::min(pos(x_[cp.first]), pos(x_[cp.second]));
        }
        Real rpair_viol(int k) const
        {
          const auto& rp = p_.row_pairs[k];
          return std::min(pos(row_slack(rp.first)), pos(x_[rp.second]));
        }
        Real cutoff_val() const
        {
          Real v = p_.obj_offset;
          for (int j : obj_support_) v += p_.obj[j] * x_[j];
          return v;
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
          refresh_violated();
        }

        void refresh_violated()
        {
          viol_rows_.clear();
          viol_cpairs_.clear();
          viol_rpairs_.clear();
          for (int i = 0; i < p_.num_row; ++i)
            if (row_viol(i) > kFeasTol) viol_rows_.push_back(i);
          for (int k = 0; k < (int)p_.col_pairs.size(); ++k)
            if (cpair_viol(k) > kFeasTol) viol_cpairs_.push_back(k);
          for (int k = 0; k < (int)p_.row_pairs.size(); ++k)
            if (rpair_viol(k) > kFeasTol) viol_rpairs_.push_back(k);
        }

        void collect_candidates(int sample_constraints, int max_candidates)
        {
          cand_.clear();
          seen_.assign(p_.num_col, 0);
          const size_t nv =
            viol_rows_.size() + viol_cpairs_.size() + viol_rpairs_.size()
            + (cutoff_viol() > kFeasTol ? 1 : 0);
          if (nv == 0) return;
          for (int s = 0; s < sample_constraints
                          && (int)cand_.size() < max_candidates; ++s)
            {
              size_t r = rng_() % nv;
              if (r < viol_rows_.size())
                add_row_vars(viol_rows_[r], max_candidates);
              else if ((r -= viol_rows_.size()) < viol_cpairs_.size())
                {
                  const auto& cp = p_.col_pairs[viol_cpairs_[r]];
                  add_var(cp.first); add_var(cp.second);
                }
              else if ((r -= viol_cpairs_.size()) < viol_rpairs_.size())
                {
                  const auto& rp = p_.row_pairs[viol_rpairs_[r]];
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

        // exact 1-D minimization over the breakpoint-candidate set; best_t
        // is the best NON-current value (usable as an uphill kick), gain
        // relative to the current value decides improvement
        bool best_jump(int j, Real& best_t, Real& gain)
        {
          const Real lo = p_.col_lo[j], hi = p_.col_hi[j];
          ts_.clear();
          auto push_t = [&](Real t)
          {
            if (t >= lo - 1e-12 && t <= hi + 1e-12)
              ts_.push_back(clamp(t, lo, hi));
          };
          if (lo > -kInf) push_t(lo);
          if (hi <  kInf) push_t(hi);
          push_t(0);

          for (int e = p_.cstart[j]; e < p_.cstart[j + 1]; ++e)
            {
              const int  i = p_.cindex[e];
              const Real a = p_.cvalue[e];
              if (a == 0) continue;
              const Real rest = act_[i] - a * x_[j];
              if (p_.row_hi[i] <  kInf) push_t((p_.row_hi[i] - rest) / a);
              if (p_.row_lo[i] > -kInf) push_t((p_.row_lo[i] - rest) / a);
              const int rp = p_.row_row_pair[i];
              if (rp >= 0)
                {
                  const Real d = x_[p_.row_pairs[rp].second];
                  if (p_.row_hi[i] < kInf)
                    push_t((p_.row_hi[i] - d - rest) / a);
                  else if (p_.row_lo[i] > -kInf)
                    push_t((p_.row_lo[i] + d - rest) / a);
                }
            }
          for (int k : p_.var_col_pairs[j])
            {
              const auto& cp = p_.col_pairs[k];
              push_t(x_[cp.first == j ? cp.second : cp.first]);
            }
          for (int k : p_.var_dual_row_pairs[j])
            push_t(pos(row_slack(p_.row_pairs[k].first)));
          if (cutoff_ub_ < kInf && p_.obj[j] != 0)
            push_t(x_[j] + (cutoff_ub_ - cutoff_val()) / p_.obj[j]);

          std::sort(ts_.begin(), ts_.end());
          ts_.erase(std::unique(ts_.begin(), ts_.end()), ts_.end());
          // dense columns: bound the per-jump cost by subsampling
          if ((int)ts_.size() > 64)
            {
              for (int s = 0; s < 64; ++s)
                ts_[s] = ts_[s + rng_() % (ts_.size() - s)];
              ts_.resize(64);
            }

          const Real f0 = local_f(j, x_[j]);
          Real best_f = kInf;
          bool have = false;
          for (Real t : ts_)
            {
              if (std::fabs(t - x_[j]) < 1e-12) continue;
              const Real f = local_f(j, t);
              if (!have || f < best_f - 1e-12)
                { best_f = f; best_t = t; have = true; }
            }
          if (!have) return false;
          gain = f0 - best_f;
          return gain > 0;
        }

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
              const Real va = (cp.first == j) ? t : x_[cp.first];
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

        void apply(int j, Real t)
        {
          const Real dt = t - x_[j];
          x_[j] = t;
          for (int e = p_.cstart[j]; e < p_.cstart[j + 1]; ++e)
            act_[p_.cindex[e]] += p_.cvalue[e] * dt;
          refresh_violated();
        }

        void bump_weights()
        {
          for (int i : viol_rows_)   w_row_[i]   += 1.0;
          for (int k : viol_cpairs_) w_cpair_[k] += 1.0;
          for (int k : viol_rpairs_) w_rpair_[k] += 1.0;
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

        const Fj_Problem& p_;
        std::mt19937 rng_;
        std::vector<Real> x_, act_, w_row_, w_cpair_, w_rpair_;
        Real cutoff_ub_, w_cutoff_;
        std::vector<int> viol_rows_, viol_cpairs_, viol_rpairs_;
        std::vector<int> cand_, obj_support_;
        std::vector<char> seen_, dual_in_own_row_;
        std::vector<Real> ts_;
        long long n_moves_ = 0, n_minima_ = 0;
      };

      // ---------------------------------------------------------------
      // the driver: FJ loop + sigma dedup + polish via Bilevel_Rounding
      // ---------------------------------------------------------------
      class Fj_Heuristic
      {
      public:
        using Real = double;
        using Pair = Fj_Problem::Pair;
        static constexpr Real kInf = Fj_Problem::kInf;

        Fj_Heuristic(const Highs& src,
                     const std::vector<Pair>& col_pairs,
                     const std::vector<Pair>& row_pairs)
          : problem_(src, col_pairs, row_pairs)
        {}

        // Run FJ seeded at `seed` (a full original-space vector; empty ->
        // bound-projected zeros).  incumbent_obj < inf arms the cutoff row.
        // Polishing (sigma decode + LP) goes through `polisher`; the caller
        // must run this off the engine thread (the polish LPs solve here).
        // Returns true when a point strictly better than incumbent_obj was
        // certified; best_full()/best_obj() hold it.
        bool
        run(const std::vector<Real>& seed, Real incumbent_obj,
            rounding::Bilevel_Rounding& polisher, Real time_cap)
        {
          const auto t0 = std::chrono::steady_clock::now();
          auto elapsed = [&] {
            return std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - t0).count();
          };

          Fj_Engine engine(problem_, 42);
          engine.set_point(seed);
          Real best = incumbent_obj;
          const bool improving_mode = best < kInf;
          auto arm = [&](Real ub)
          { engine.set_cutoff(ub - Real(1e-4)
                              * std::max(Real(1), std::fabs(ub))); };
          if (improving_mode)
            arm(best);
          if (!seed.empty())
            sigmas_.insert(polisher.decode_key(seed));

          // Adaptive stall exit: when the walk stops producing NEW side
          // assignments it has nothing left to offer -- leave instead of
          // burning the full cap (the fixed-cost trap on easy instances).
          Real stall = Real(0.5);
          if (const char* s = std::getenv("HBS_FJ_STALL_SECS"))
            stall = Real(std::atof(s));
          Real last_progress = 0;

          bool found = false;
          long long since_polish = 0;
          while (elapsed() < time_cap)
            {
              if (elapsed() - last_progress > stall)
                break;
              const bool pair_ok = engine.step(12, 25);
              ++since_polish;
              if (!pair_ok
                  && !(engine.minima() > 0 && since_polish >= 2000))
                continue;
              since_polish = 0;
              ++triggers_;

              const std::string key = polisher.decode_key(engine.point());
              if (!sigmas_.insert(key).second)
                continue;
              last_progress = elapsed();
              ++polish_tries_;
              const Real cap =
                std::max(Real(0.2), std::min(Real(1), time_cap - elapsed()));
              if (!polisher.run(engine.point(), cap,
                                /*kkt_consistent=*/true))
                continue;
              ++polish_feas_;
              const Real obj = polisher.best_obj();
              if (obj < best - Real(1e-6) * std::max(Real(1),
                                                     std::fabs(best)))
                {
                  best = obj;
                  best_full_ = polisher.best_full();
                  found = true;
                  engine.set_point(best_full_);
                  engine.reset_weights();
                  arm(best);
                }
              else if (best < kInf)
                {
                  // feasible but not better: walk the tie plateau from the
                  // new face's point under the same cutoff pressure
                  engine.set_point(polisher.best_full());
                  engine.reset_weights();
                  arm(best);
                }
              else
                {
                  // no incumbent yet: adopt the first feasible point
                  best = obj;
                  best_full_ = polisher.best_full();
                  found = true;
                  engine.set_point(best_full_);
                  engine.reset_weights();
                  arm(best);
                }
            }
          moves_ = engine.moves();
          best_obj_ = best;
          return found;
        }

        Real best_obj() const { return best_obj_; }
        const std::vector<Real>& best_full() const { return best_full_; }
        long long moves() const { return moves_; }
        long long triggers() const { return triggers_; }
        long long polish_tries() const { return polish_tries_; }
        long long polish_feas() const { return polish_feas_; }

      private:
        Fj_Problem problem_;
        std::unordered_set<std::string> sigmas_;
        std::vector<Real> best_full_;
        Real best_obj_ = kInf;
        long long moves_ = 0, triggers_ = 0;
        long long polish_tries_ = 0, polish_feas_ = 0;
      };
    } // namespace fj
  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_BILEVEL_FJ_CCT
