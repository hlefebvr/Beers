// -----------------------------------------------------------------------------
/// @file
/// @brief  Dual-vertex search (bilevel_dvs_seeded): a bilevel LP-LP root improvement
///         heuristic that walks the vertices of the LOWER-LEVEL DUAL
///         POLYHEDRON instead of flipping complementarity pairs one at a time.
///
///         Structure it exploits.  The follower's dual feasibility system
///         (stationarity rows over the dual block, dual sign/bound pins)
///         D = { lambda : stationarity(lambda) = d, bounds }
///         does NOT depend on the leader x.  For a vertex lambda of D with
///         support S, the KKT model with "lambda_k = 0 for k not in S,
///         primal side k tight for k in S" is an LP, V(S), whose every
///         feasible point is bilevel feasible (complementarity holds by
///         construction; lambda certifies follower optimality).  The
///         bilevel optimum is min over vertices of V -- so the natural
///         neighbourhood is a SIMPLEX PIVOT on D (one constraint enters the
///         active set, the ratio test decides which one leaves): exactly the
///         coordinated two-pair change that single-flip pattern search (all
///         flips of a nondegenerate pair make LP(sigma) infeasible) and the
///         pair-by-pair dive cannot express.
///
///         Start: the min-gap vertex of D at a bilevel-feasible point z
///         (cost_k = residual of pair k's primal side at z), i.e. the
///         polish of z's own pattern.  Then first improvement over the
///         pivot neighbours ranked by the entering side's residual (best
///         of the scan when none improves), tabu (visited bases) plateau
///         moves.
///
///         Every candidate is a plain LP optimum of the full KKT model with
///         pins, handed to the solver's acceptance gate like any polish.
// -----------------------------------------------------------------------------
#ifndef BEERS_DUAL_VERTEX_SEARCH_H
#define BEERS_DUAL_VERTEX_SEARCH_H 1

#include <chrono>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

#include <Highs.h>

#include "beers/lp_iface/BeersObjectLp.h"

namespace beers
{
  namespace core
  {
    class DualVertexSearch
    {
    public:
      struct Params
      {
        int max_iter = 5000;    // pivots accepted (improving + tabu)
        int max_cand = 30;      // neighbours evaluated per iteration
        int tabu = 300;         // moves allowed without a new global best
        // Budgets.  With `det` they are EFFORT seconds: deterministic work
        // (simplex ticks plus a per-solve / per-FTRAN / per-IPM-iteration
        // charge scaled by the model size, see dual_vertex_search.cpp)
        // converted at `ticks_per_sec`, and every LP is stopped by a tick
        // clamp -- the walk is then independent of machine load.  `wall_cap`
        // (seconds) is only the safety net for the caller's -t deadline.
        // Without `det` they are wall seconds (and wall_cap is unused).
        double time_cap = 1.0;  // budget of the call
        double dry_secs = 0.3;  // stop after this long without a new best
        // Relative dry window (dry_rel > 0): the window is
        // min(dry_secs, max(dry_min, dry_rel * t_best)), t_best the time of
        // the last new best since the call's start -- a walk that found its
        // best early stops early, one still improving late keeps the full
        // window.  0 = the constant dry_secs.
        double dry_rel = 0.0;
        double dry_min = 0.1;
        bool det = false;
        double ticks_per_sec = 2.1e8;
        double wall_cap = 1e300;
        int deg_max = 3;        // degenerate (same-support) moves in a row
        bool start_presolve = false;  // presolve the two cold start LPs
        bool dstart_ipm = false;  // IPM for the dual start (start_presolve only)
        // stop as soon as the best point reaches this objective (the root
        // dual bound: nothing better exists); -inf = never
        double stop_obj = -1e300;
        // ... to within the solver's own optimality gap: the walk stops once
        // best - stop_obj <= max(stop_gap * |best|, stop_abs_gap)
        // (computeNewUpperLimit's test, stop_gap = mip_rel_gap, stop_abs_gap
        // = mip_abs_gap), i.e. at the point where the tree would declare the
        // incumbent optimal anyway -- the same test as at_root_bound.  Both
        // 0 = the old 1e-9 test.
        double stop_gap = 0.0;
        double stop_abs_gap = 0.0;
        // count Stats::int_row_viol (a diagnostic printed on the log path
        // only: it costs a column-wise copy and a pass over the matrix)
        bool count_row_viol = false;
      };
      struct Stats
      {
        int iters = 0, moves = 0, improving = 0, lps = 0, ftran = 0;
        // feasibility phase (run_relax): elastic-gap LPs, moves until the
        // first feasible pattern, its time (-1: never feasible)
        int feas_lps = 0, feas_moves = 0;
        double t_feas = -1.0, start_gap = -1.0, min_gap = -1.0;
        double t_dual_start = 0.0, t_start_lp = 0.0;  // budget units
        // profile: pinned/gap LP solves, D pivots (setBasis+run), FTRANs
        double t_lp = 0.0, t_move = 0.0, t_ftran = 0.0;
        long long cache_hits = 0;
        long long lp_iters = 0;
        // secs: wall; effort: budget units (= secs without det); t_best,
        // t_feas: budget units; ticks: simplex ticks of all DVS LPs
        double secs = 0.0, effort = 0.0, t_best = 0.0, ticks = 0.0;
        // longest stretch (budget units) between two consecutive new bests
        // of the improvement walk: a dry window above it would have left
        // the walk's result unchanged
        double max_dry = 0.0;
        double start_obj = 1e300, best_obj = 1e300;
        // integer columns the run held fixed (fix_integers)
        int int_fixed = 0;
        // rows without a dual column that the fixed (rounded) start point
        // violates by more than 1e-6: a rounded start that breaks such a row
        // (a leader row) has no feasible pinned LP at this integer point.
        // Counted only with Params::count_row_viol; 0 otherwise.
        int int_row_viol = 0;
        const char* result = "none";
      };

      // `src` is the KKT model (original space; its bilevel_ pairs name the
      // complementarity sides).  Dual block = [first_dual, first_dual+n_dual).
      // `col_lb`/`col_ub` (optional, KKT column order, size num_col): the
      // EFFECTIVE KKT bounds (KktHeuristics::adopt_effective_bounds) to build
      // plp_, dlp_ and elp_ from instead of src's own column bounds.  They
      // are model_ bounds intersected with the presolved boxes, so already
      // never looser than src; used verbatim.
      DualVertexSearch(const Highs& src, int first_dual, int n_dual,
                       const std::vector<double>* col_lb = nullptr,
                       const std::vector<double>* col_ub = nullptr);

      // false when the model is not supported (no pairs, no dual-only rows,
      // an integer column in the dual block); run() is then a no-op.
      bool ok() const { return ok_; }

      // Search from bilevel-feasible KKT point `z` (full KKT vector).
      // Returns true when a point strictly better than `z_obj` was found;
      // best_full()/best_obj() then hold it.
      bool run(const std::vector<double>& z, double z_obj, const Params& p);

      // Search from an arbitrary (not necessarily bilevel-feasible) KKT
      // vector, e.g. the root LP point.  Start vertex =
      // min-gap vertex of D at z (= the follower's dual optimum at z's
      // leader).  If its pinned LP is infeasible, a FEASIBILITY phase walks
      // D minimising the elastic complementarity gap of the pattern
      // (sum over support of the primal-side residual, pins soft) until a
      // pattern with a feasible pinned LP is reached; the ordinary
      // improvement walk then continues from there.  Returns true when a
      // bilevel-feasible point was found.
      bool run_relax(const std::vector<double>& z, const Params& p);

      const std::vector<double>& best_full() const { return best_full_; }
      double best_obj() const { return best_obj_; }
      const Stats& stats() const { return stats_; }

    private:
      struct Side
      {
        int kind = 0;       // 0 none, 1 column bound, 2 row
        int idx = -1;       // primal column or row
        bool at_upper = false;
        double bound = 0.0;
      };
      bool build(const Highs& src, const std::vector<double>* col_lb,
                 const std::vector<double>* col_ub);
      // Effort accounting.  wall(): since run start; effort(): budget
      // units spent (det: work_/tps_, else wall()).  run_lp() sets the
      // limits of one solve of `m` from what is left of the budget (work
      // limit + -t safety under det, remaining wall cap otherwise) on top
      // of `request`, runs it, adds its wall to *t_acc and charges its
      // work.  Returns the solve's result (status kError if it threw).
      double wall() const;
      double effort() const;
      LpSolveResult run_lp(BeersObjectLp& m, double* t_acc,
                           bool presolved = false,
                           LpSolveRequest request = LpSolveRequest());
      bool det_ = false;
      double tps_ = 2.1e8, cap_ = 1.0, wall_cap_ = 1e300;
      double work_ = 0.0;        // tick-equivalents charged this run
      double d_size_ = 0.0;      // size of D (nnz + rows + cols)
      std::chrono::steady_clock::time_point t0_;
      bool run_impl(const std::vector<double>& z, double z_obj,
                    const Params& p, bool relax);
      // elastic gap LP of support `in` (feasibility phase); returns gap
      double solve_gap(const std::vector<char>& in);
      double residual(int k, const std::vector<double>& z,
                      const std::vector<double>& row_act) const;
      // apply support membership `in` to plp_ (diff against applied_)
      void apply(const std::vector<char>& in);
      void set_col_bounds(int col);
      // Fix every integer column at z's value rounded into its box, in plp_
      // and elp_, and write the fixed value into z; false when a box holds
      // no integer.
      bool fix_integers(std::vector<double>& z);
      // rows without a dual column violated at z (Stats::int_row_viol)
      int primal_rows_violated(const std::vector<double>& z) const;
      // solve plp_; returns objective or +inf
      double solve_primal(bool presolved = false);
      bool dual_start(const std::vector<double>& z);
      bool read_dual_state();
      std::vector<char> support_of(const std::vector<double>& lam) const;

      bool ok_ = false;
      int first_dual_ = 0, n_dual_ = 0;
      int n_col_ = 0, n_row_ = 0;
      std::vector<Side> side_;              // per dual (local index)
      std::vector<std::vector<int>> col_sides_;  // primal col -> dual locals
      std::vector<double> col_lo_, col_hi_, row_lo_, row_hi_;  // plp_ orig
      std::vector<double> dlo_, dhi_;       // dual col orig bounds (local)
      // integer columns and their boxes (build); col_lo_/col_hi_ hold the
      // run's fixed value for them
      std::vector<int> int_cols_;
      std::vector<double> int_lo_, int_hi_;
      std::vector<char> applied_;           // current membership in plp_
      // The walk's LPs, auxiliary LPs on their solver objects (aux_lp).
      std::unique_ptr<BeersObjectLp> plp_;  // full KKT LP (pairs cleared)
      std::unique_ptr<BeersObjectLp> elp_;  // elastic gap LP (lazy)
      bool dstart_presolve_ = false;
      bool dstart_ipm_ = false;
      std::vector<char> e_applied_;
      std::vector<std::vector<std::pair<int, double>>> side_row_;  // kind 2
      std::unique_ptr<BeersObjectLp> dlp_;  // D: dual cols x dual-only rows
      // The KKT model the search was built from: its options decide which
      // solver the walk's LPs get (aux_lp: make_aux_lp with a host).
      const Highs* host_ = nullptr;
      std::vector<int> drow_src_;           // D row -> src row
      // dual state (local indices)
      std::vector<double> lam_;
      std::vector<LpBasisStatus> cstat_, rstat_;
      // basic variable per basis position: j for column j, -(i+1) for the
      // logical of row i
      std::vector<int> basic_;
      std::vector<double> drow_act_;
      std::vector<double> best_full_;
      double best_obj_ = 1e300;
      Stats stats_;
    };
  }  // namespace core
}  // namespace beers

#endif
