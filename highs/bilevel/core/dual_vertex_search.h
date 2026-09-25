// -----------------------------------------------------------------------------
/// @file
/// @brief  Dual-vertex search (HBS_DVS): a bilevel LP-LP root improvement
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
///         polish of z's own pattern.  Then best-improvement over the
///         ranked pivot neighbours, tabu (visited bases) plateau moves.
///
///         Every candidate is a plain LP optimum of the full KKT model with
///         pins, handed to the solver's acceptance gate like any polish.
// -----------------------------------------------------------------------------
#ifndef HIGHS_BILEVEL_DUAL_VERTEX_SEARCH_H
#define HIGHS_BILEVEL_DUAL_VERTEX_SEARCH_H 1

#include <memory>
#include <string>
#include <vector>

#include <Highs.h>

namespace highs::bilevel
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
        double time_cap = 1.0;  // seconds
        double dry_secs = 0.3;  // stop after this long without a new best
        int deg_max = 3;        // degenerate (same-support) moves in a row
        // stop as soon as the best point reaches this objective (the root
        // dual bound: nothing better exists); -inf = never
        double stop_obj = -1e300;
      };
      struct Stats
      {
        int iters = 0, moves = 0, improving = 0, lps = 0, ftran = 0;
        // profile: pinned LP solves, D pivots (setBasis+run), FTRANs
        double t_lp = 0.0, t_move = 0.0, t_ftran = 0.0;
        long long cache_hits = 0;
        long long lp_iters = 0;
        double secs = 0.0, t_best = 0.0;
        double start_obj = 1e300, best_obj = 1e300;
        const char* result = "none";
      };

      // `src` is the KKT model (original space; its bilevel_ pairs name the
      // complementarity sides).  Dual block = [first_dual, first_dual+n_dual).
      DualVertexSearch(const Highs& src, int first_dual, int n_dual);

      // false when the model is not supported (integer columns, no pairs,
      // no dual-only rows); run() is then a no-op.
      bool ok() const { return ok_; }

      // Search from bilevel-feasible KKT point `z` (full KKT vector).
      // Returns true when a point strictly better than `z_obj` was found;
      // best_full()/best_obj() then hold it.
      bool run(const std::vector<double>& z, double z_obj, const Params& p);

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
      bool build(const Highs& src);
      double residual(int k, const std::vector<double>& z,
                      const std::vector<double>& row_act) const;
      // apply support membership `in` to plp_ (diff against applied_)
      void apply(const std::vector<char>& in);
      void set_col_bounds(int col);
      // solve plp_; returns objective or +inf
      double solve_primal();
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
      std::vector<char> applied_;           // current membership in plp_
      std::unique_ptr<Highs> plp_;          // full KKT LP (pairs cleared)
      double dstart_tl_ = 1.0;
      std::unique_ptr<Highs> dlp_;          // D: dual cols x dual-only rows
      std::vector<int> drow_src_;           // D row -> src row
      // dual state (local indices)
      std::vector<double> lam_;
      std::vector<HighsBasisStatus> cstat_, rstat_;
      std::vector<HighsInt> basic_;
      std::vector<double> drow_act_;
      std::vector<double> best_full_;
      double best_obj_ = 1e300;
      Stats stats_;
    };
  }  // namespace core
}  // namespace highs::bilevel

#endif
