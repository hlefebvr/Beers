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

#ifndef HIGHS_BILEVEL_BILEVEL_FJ_H
#define HIGHS_BILEVEL_BILEVEL_FJ_H 1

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

#include <bilevel/core/bilevel_rounding.h>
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
                   const std::vector<Real>& cpair_bound_val);
      };

      // Indexed set with O(1) insert / swap-remove and random access --
      // the violated-constraint sets, maintained incrementally per move.
      struct ViolSet
      {
        std::vector<int> items;
        std::vector<int> pos;   // pos[i] = index in items, or -1

        void init(int n) { items.clear(); pos.assign(n, -1); }
        size_t size() const { return items.size(); }
        void set(int i, bool v);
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

        FjEngine(const FjProblem& p, unsigned seed);

        void set_point(const std::vector<Real>& v);

        void set_cutoff(Real ub) { cutoff_ub_ = ub; refresh_violated(); }
        void reset_weights();

        const std::vector<Real>& point() const { return x_; }
        long long moves() const { return n_moves_; }
        long long minima() const { return n_minima_; }
        const std::vector<Real>& bump_cpair() const { return bump_cpair_; }
        const std::vector<Real>& bump_rpair() const { return bump_rpair_; }

        // one iteration: sample, evaluate, move (or bump weights + kick);
        // returns true when the move landed pair-feasible (polish trigger)
        bool step(int sample_constraints, int max_candidates);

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

        Real row_slack(int i) const;
        Real row_viol(int i) const;
        // s-side residual of column pair k at the current point: the
        // signed distance of x[s] from the pair's reference bound
        // (sign +1 / bound 0 == the historic plain value).
        Real cpair_resid(int k) const;
        Real cpair_viol(int k) const;
        Real rpair_viol(int k) const;
        // Objective value at the current point, maintained INCREMENTALLY by
        // apply() (rank-1 update, mirroring act_): the fresh O(|obj support|)
        // summation ran inside every best_jump/local_f cutoff term.
        Real cutoff_val() const;
        Real cutoff_viol() const;

        void rebuild();

        void refresh_violated();

        void collect_candidates(int sample_constraints, int max_candidates);

        void add_var(int j);
        void add_row_vars(int i, int max_candidates);

        // Exact 1-D minimization of the local weighted violation.  Each
        // term contributes its slope-change events; almost all deltas are
        // POSITIVE (row hinges + cutoff are convex), the concave min(a,b)
        // pair terms contribute the few negative ones (measured ~0.4-1.1
        // per call on the curated trio vs 4-376 total events).  The
        // default path exploits that split: the negative events cut the
        // domain into a handful of segments on which the function is
        // convex, the convex minimisers of ALL segments come from one
        // shared weighted-quantile selection pass (wquantile_multi, no
        // sort), and the candidate values from one batched O(E * P) pass
        // -- no std::sort, no local_f.  Calls with <= 24 in-range events
        // still sort (the sweep is cheaper below the selection machinery's
        // fixed costs), and HBS_FJ_SORT_SWEEP=1 forces the sweep
        // everywhere; HBS_FJ_CHECK cross-validates the fast path against
        // a fresh local_f brute force over ALL kinks.
        //
        // best_t is the best NON-current value (usable as an uphill kick),
        // gain relative to the current value decides improvement.
        bool best_jump(int j, Real& best_t, Real& gain);

        // For each target in the ASCENDING list tg[0..m): the first convex
        // kink t (over cv_t_/cv_d_, ordered by t) at which the cumulative
        // positive slope mass reaches it -- the crossing points of the
        // convex part's derivative, one per concave segment.  All targets
        // must lie in (0, cv_total_].  One shared quickselect-style
        // partition pass, expected O(E + m log E); permutes the cv_
        // arrays.  Results land in out[0..m), nondecreasing.
        void wquantile_multi(const Real* tg, int m, Real* out);

      public:
        void enable_check() { check_ = true; }
        long long check_fails() const { return check_fails_; }

      private:

        Real local_f(int j, Real t);

        // incremental: only rows/pairs the moved variable touches are
        // re-classified -- O(col nnz + pairs of j) instead of O(m + pairs)
        void apply(int j, Real t);

        void bump_weights();

        void kick(int max_candidates);

        // Per-row hot data for the best_jump build loop, packed so one
        // row entry touches one struct instead of five parallel arrays
        // (row bounds, row weight, row-pair weight, pair id, pair dual).
        // w/wp MIRROR w_row_/w_rpair_ -- their only writers are the
        // constructor, reset_weights() and bump_weights(), which update
        // both sides.
        struct RowPack
        {
          Real lo, hi, w, wp;
          int pair;   // row-pair index, -1 when none
          int dual;   // that pair's dual column, -1 when none
        };
        std::vector<RowPack> rows_;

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
        // fast-path scratch: positive-delta (convex) events as SoA, the
        // few negative-delta (concave) events, and the candidate buffers
        std::vector<Real> cv_t_, cv_d_;
        std::vector<std::pair<Real, Real>> ng_;
        std::vector<Real> cand_ts_, cand_fs_;
        std::vector<Real> tg_, tq_;   // active targets / their crossings
        // explicit work stack for wquantile_multi (no recursion)
        struct QNode { int l, r, q0, q1; Real acc; };
        std::vector<QNode> qstack_;
        Real cv_total_ = 0;   // convex slope mass of the current call
        bool sweep_ref_ = false;                  // HBS_FJ_SORT_SWEEP
        bool check_ = false;                      // HBS_FJ_CHECK cross-check
        long long checks_ = 0, check_fails_ = 0;
        long long n_moves_ = 0, n_minima_ = 0;

      public:
        // structural stats for the [fj-stat] line (HBS_FJ_DEBUG): calls,
        // in-range events, concave events, column nnz scanned, calls with
        // > 16 concave events
        long long stat_calls_ = 0, stat_events_ = 0, stat_neg_ = 0;
        long long stat_nnz_ = 0, stat_fallback_ = 0;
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
            PublishFn publish = {}, SnapshotFn snapshot = {});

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
        long long stat_calls_ = 0, stat_events_ = 0, stat_neg_ = 0;
        long long stat_nnz_ = 0, stat_fallback_ = 0;
        /// Wall spent inside polisher.run(), so the walk's own cost is
        /// separable from the LP cost it triggers.
        Real polish_wall_ = Real(0);
      };
    } // namespace fj
  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_BILEVEL_FJ_H
