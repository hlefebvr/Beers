// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for ULPresolve (see ul_presolve.h): the
///         upper-level presolve -- leader-box FBBT and the pure-leader dual
///         fixing.  The class, stats struct and stats() accessor stay in the
///         header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/core/ul_presolve.h>

#include <bilevel/data/log_layout.hpp>

namespace highs::bilevel
{
  namespace core
  {
void
ULPresolve::run(InstanceData& data)
      {
        stats_ = UL_Presolve_Stats{};
        if (!::highs::bilevel::util::hbs_env_gate_on("HBS_UL_PRESOLVE")) return;
        const auto t0 = std::chrono::steady_clock::now();
        // FBBT first: tightening (or fixing) leader boxes can (a) enable a
        // dual-fix below by making an infinite bound finite, and (b) narrow the
        // follower RHS b - Cx for C-coupled leader vars, which ll_presolve
        // (running next, on the shared data_) consumes in its LL-row activity
        // bounds -> more follower dead rows / duality fixings.
        if (::highs::bilevel::util::hbs_env_gate_on("HBS_UL_FBBT")) fbbt_leader_boxes(data);
        if (::highs::bilevel::util::hbs_env_gate_on("HBS_UL_DUALFIX")) dual_fix_pure_leader(data);
        stats_.secs = std::chrono::duration<double>(
                        std::chrono::steady_clock::now() - t0).count();
      }

void
ULPresolve::print_report() const
      {
        // The "Upper level" part of the Bilevel Presolve block; the caller owns
        // the block title and its wall time (shape: bilevel/data/log_layout.hpp).
        // A level that reduced nothing says so on its own row instead of
        // opening a sub-block, and a rule that fired nothing prints nothing.
        namespace lg = ::highs::bilevel::util;
        if (!::highs::bilevel::util::hbs_env_gate_on("HBS_UL_PRESOLVE"))
          {
            std::cout << lg::log_row("Upper level", "off (HBS_UL_PRESOLVE)");
            return;
          }
        if (!stats_.fired())
          {
            std::cout << lg::log_row("Upper level", "no reductions");
            return;
          }
        std::cout << lg::log_row("Upper level");
        if (stats_.fbbt_tightened)
          std::cout << lg::log_subrow(
            "FBBT",
            "tightened " + std::to_string(stats_.fbbt_tightened) +
              (stats_.fbbt_tightened == 1 ? " bound in " : " bounds in ") +
              std::to_string(stats_.fbbt_rounds) +
              (stats_.fbbt_rounds == 1 ? " round (" : " rounds (") +
              std::to_string(stats_.fbbt_fixed) + " fixed)");
        if (stats_.dualfix_lb + stats_.dualfix_ub)
          std::cout << lg::log_subrow(
            "Duality fixings",
            std::to_string(stats_.dualfix_lb + stats_.dualfix_ub) + " (lb " +
              std::to_string(stats_.dualfix_lb) + ", ub " +
              std::to_string(stats_.dualfix_ub) + ") of " +
              std::to_string(stats_.pure_leader) + " pure-leader cols");
      }

void
ULPresolve::fbbt_leader_boxes(InstanceData& data)
      {
        const Real  inf      = std::numeric_limits<Real>::infinity();
        const Index n_ul_rows = data.ul_num_primal_constraints;
        const Index n_ul_vars = data.ul_num_primal_vars;

        // Leader-row view: per UL row r in [0, n_ul_rows), the (var, coef)
        // entries from A (leader vars) and B (follower vars). Row indices of A
        // and B are the UL-row block [0, n_ul_rows), which also indexes
        // constraint_sense and the rhs vector a directly.
        std::vector<std::vector<std::pair<Index, Real>>> rows(n_ul_rows);
        for (Count p = 0; p < data.A.num_nonzeros(); ++p)
          if (data.A.value(p) != Real(0))
            rows[data.A.row(p)].push_back({data.A.col(p), data.A.value(p)});
        for (Count p = 0; p < data.B.num_nonzeros(); ++p)
          if (data.B.value(p) != Real(0))
            rows[data.B.row(p)].push_back({data.B.col(p), data.B.value(p)});

        std::vector<Real> rhs(n_ul_rows, Real(0));
        for (Count p = 0; p < data.a.num_nonzeros(); ++p)
          {
            const Index r = data.a.index(p);
            if (r >= 0 && r < n_ul_rows) rhs[r] += data.a.value(p);
          }

        // A tightening is committed only if it beats the current bound by this
        // margin, keeping sub-eps cascades from churning the fixpoint.
        auto improves = [](Real cand, Real cur) {
          // Replacing an INFINITE bound with a finite one always improves.
          // Without this the |cand - cur| test evaluates to inf > inf (or,
          // with HiGHS's 1e30, to a 1e21-scale threshold) and is false, so
          // the lever could never do the one thing run()'s own comment gives
          // as its purpose: "make an infinite bound finite" to enable a
          // dual-fix below.
          const Real hgs_inf = ::highs::bilevel::util::hgs_infinity();
          if (!(std::fabs(cur) < hgs_inf)) return std::fabs(cand) < hgs_inf;
          return std::fabs(cand - cur) >
                 std::max(Real(1e-7), Real(1e-9) * std::fabs(cur));
        };

        // Mark distinct leader vars whose box moves, so the report counts
        // tightened variables (not per-round re-tightening events).
        std::vector<char> touched(n_ul_vars, 0);
        const int kMaxRounds = 4;
        for (int round = 0; round < kMaxRounds; ++round)
          {
            bool changed = false;
            for (Index r = 0; r < n_ul_rows; ++r)
              {
                const char sense = data.constraint_sense[r];
                // Constraint activity bracket [L, U]:
                //   '>' : sum >= a  -> L = a,   U = +inf
                //   '<' : sum <= a  -> L = -inf, U = a
                //   '=' : sum  = a  -> L = U = a
                Real L, U;
                if (sense == ::highs::bilevel::util::hgs_greater_equal())
                  { L = rhs[r]; U = inf; }
                else if (sense == ::highs::bilevel::util::hgs_equal())
                  { L = rhs[r]; U = rhs[r]; }
                else // '<'
                  { L = -inf; U = rhs[r]; }

                // Min/max activity of the whole row, with infinity counting.
                Real minAct = 0, maxAct = 0;
                int nInfMin = 0, nInfMax = 0;
                for (const auto& e : rows[r])
                  {
                    const Real l = data.primal_vars.lb(e.first);
                    const Real u = data.primal_vars.ub(e.first);
                    const Real c = e.second;
                    const Real cmin = c > 0 ? c * l : c * u;
                    const Real cmax = c > 0 ? c * u : c * l;
                    if (cmin == -inf) ++nInfMin; else minAct += cmin;
                    if (cmax ==  inf) ++nInfMax; else maxAct += cmax;
                  }

                for (const auto& e : rows[r])
                  {
                    const Index v = e.first;
                    if (v >= n_ul_vars) continue;   // tighten LEADER vars only
                    const Real c = e.second;
                    const Real l = data.primal_vars.lb(v);
                    const Real u = data.primal_vars.ub(v);
                    const Real cmin = c > 0 ? c * l : c * u;
                    const Real cmax = c > 0 ? c * u : c * l;

                    // Residual activity of the row without v.
                    Real resMin, resMax;
                    if (nInfMin == 0)                    resMin = minAct - cmin;
                    else if (nInfMin == 1 && cmin == -inf) resMin = minAct;
                    else                                 resMin = -inf;
                    if (nInfMax == 0)                    resMax = maxAct - cmax;
                    else if (nInfMax == 1 && cmax ==  inf) resMax = maxAct;
                    else                                 resMax = inf;

                    // Bounds on c*v: from sum<=U -> c*v <= U-resMin; from
                    // sum>=L -> c*v >= L-resMax.
                    const Real cvUp = (U != inf && resMin != -inf) ? U - resMin : inf;
                    const Real cvLo = (L != -inf && resMax != inf) ? L - resMax : -inf;

                    // Translate to v (divide by c, flipping if c<0).
                    Real vLo, vUp;
                    if (c > 0) { vUp = cvUp == inf ? inf : cvUp / c;
                                 vLo = cvLo == -inf ? -inf : cvLo / c; }
                    else       { vUp = cvLo == -inf ? inf : cvLo / c;
                                 vLo = cvUp == inf ? -inf : cvUp / c; }

                    Real newLo = l, newUp = u;
                    if (vLo > newLo && improves(vLo, newLo)) newLo = vLo;
                    if (vUp < newUp && improves(vUp, newUp)) newUp = vUp;
                    if (newLo == l && newUp == u) continue;

                    // Never loosen; guard a tiny crossing from round-off.
                    newLo = std::max(newLo, l);
                    newUp = std::min(newUp, u);
                    if (newLo > newUp) newLo = newUp;  // clamp (near-fixed)

                    data.primal_vars.add_entry(v, newLo, newUp,
                                               data.primal_vars.type(v),
                                               data.primal_vars.name(v));
                    touched[v] = 1;
                    changed = true;
                  }
              }
            if (changed) ++stats_.fbbt_rounds;
            if (!changed) break;
          }
        for (Index v = 0; v < n_ul_vars; ++v)
          if (touched[v])
            {
              ++stats_.fbbt_tightened;
              if (data.primal_vars.ub(v) - data.primal_vars.lb(v) <= Real(1e-9))
                ++stats_.fbbt_fixed;
            }
      }

void
ULPresolve::dual_fix_pure_leader(InstanceData& data)
      {
        // HiGHS infinity (1e30), not numeric_limits::infinity() -- see the
        // note in LLPresolve::duality_fixing.  With the wrong one a free
        // pure-leader column is fixed at -+1e30, producing a column with
        // lower == upper == -+kHighsInf and 1e30-scale row activities.
        const Real inf   = ::highs::bilevel::util::hgs_infinity();
        const Index n_ul = data.ul_num_primal_vars;

        // Dense leader objective coefficients (linear part, cu).
        std::vector<Real> cu(n_ul, Real(0));
        for (Count p = 0; p < data.cu.num_nonzeros(); ++p)
          {
            const Index j = data.cu.index(p);
            if (j >= 0 && j < n_ul) cu[j] += data.cu.value(p);
          }

        // Decoupling / nonlinearity masks. A leader var is INELIGIBLE if it
        // appears in any LL row (C), or in the quadratic UL objective (Hu row
        // or col, Gu row or col -- either couples it to the follower or makes
        // the objective nonlinear in it).
        std::vector<char> ineligible(n_ul, 0);
        auto mark = [&](Index j) {
          if (j >= 0 && j < n_ul) ineligible[j] = 1;
        };
        for (Count p = 0; p < data.C.num_nonzeros(); ++p)  mark(data.C.col(p));
        for (Count p = 0; p < data.Hu.num_nonzeros(); ++p) { mark(data.Hu.row(p)); mark(data.Hu.col(p)); }
        for (Count p = 0; p < data.Gu.num_nonzeros(); ++p) { mark(data.Gu.row(p)); mark(data.Gu.col(p)); }

        // Column view of the leader constraint matrix A: per leader var, the
        // (row, value) entries. UL rows are the first block of constraint_sense
        // so A.row(p) indexes it directly.
        std::vector<std::vector<Index>> acol_row(n_ul);
        std::vector<std::vector<Real>>  acol_val(n_ul);
        for (Count p = 0; p < data.A.num_nonzeros(); ++p)
          {
            const Index j = data.A.col(p);
            if (j < 0 || j >= n_ul) continue;
            acol_row[j].push_back(data.A.row(p));
            acol_val[j].push_back(data.A.value(p));
          }

        for (Index j = 0; j < n_ul; ++j)
          {
            if (ineligible[j]) continue;
            ++stats_.pure_leader;

            const Real lb = data.primal_vars.lb(j);
            const Real ub = data.primal_vars.ub(j);
            if (ub - lb <= Real(1e-12)) continue;   // already fixed

            const Real c = cu[j];

            // Scan the leader rows this column touches once, deciding whether
            // moving x_j DOWN (safe_dec) and/or UP (safe_inc) can never violate
            // a leader constraint. Any equality row kills both directions.
            bool safe_dec = true, safe_inc = true;
            for (std::size_t t = 0; t < acol_row[j].size(); ++t)
              {
                const char sense = data.constraint_sense[acol_row[j][t]];
                const Real v      = acol_val[j][t];
                if (sense == ::highs::bilevel::util::hgs_equal())
                  { safe_dec = safe_inc = false; break; }
                if (sense == ::highs::bilevel::util::hgs_greater_equal())
                  {
                    // sum >= a : decreasing x_j lowers LHS iff v>0 (unsafe);
                    // increasing raises LHS iff v>0 (safe).
                    if (v > 0) safe_dec = false;
                    if (v < 0) safe_inc = false;
                  }
                else // '<' : sum <= a
                  {
                    // decreasing lowers LHS iff v>0 (safe); increasing raises
                    // LHS iff v>0 (unsafe).
                    if (v < 0) safe_dec = false;
                    if (v > 0) safe_inc = false;
                  }
                if (!safe_dec && !safe_inc) break;
              }

            // Fix toward the objective-preferred, feasibility-safe bound.
            if (c >= -kObjEps && safe_dec && lb > -inf)
              {
                data.primal_vars.add_entry(j, lb, lb, data.primal_vars.type(j),
                                           data.primal_vars.name(j));
                ++stats_.dualfix_lb;
              }
            else if (c <= kObjEps && safe_inc && ub < inf)
              {
                data.primal_vars.add_entry(j, ub, ub, data.primal_vars.type(j),
                                           data.primal_vars.name(j));
                ++stats_.dualfix_ub;
              }
          }
      }

  } // namespace core
} // namespace highs::bilevel
