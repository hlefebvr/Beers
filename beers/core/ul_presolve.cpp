// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for ULPresolve (see ul_presolve.h): the
///         upper-level presolve -- leader-box FBBT and the pure-leader dual
///         fixing.  The class, stats struct and stats() accessor stay in the
///         header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/ul_presolve.h>

#include <beers/data/log_layout.hpp>

namespace beers
{
  namespace core
  {
void
ULPresolve::run(InstanceData& data, const FeatureControlFields& features,
                bool integer_leaders)
      {
        stats_ = UL_Presolve_Stats{};
        enabled_ = features.bilevel_presolve_upper_level;
        integer_leaders_ = integer_leaders;
        if (!enabled_) return;
        const auto t0 = std::chrono::steady_clock::now();
        // Tightening (or fixing) leader boxes narrows the follower RHS b - Cx
        // for C-coupled leader vars, which ll_presolve (running next, on the
        // shared data_) consumes in its LL-row activity bounds -> more
        // follower dead rows / duality fixings.
        fbbt_leader_boxes(data);
        stats_.secs = std::chrono::duration<double>(
                        std::chrono::steady_clock::now() - t0).count();
      }

void
ULPresolve::print_report() const
      {
        // The "Upper level" part of the Bilevel Presolve block; the caller owns
        // the block title and its wall time (shape: beers/data/log_layout.hpp).
        // A level that reduced nothing says so on its own row instead of
        // opening a sub-block, and a rule that fired nothing prints nothing.
        namespace lg = ::beers::util;
        if (!enabled_)
          {
            std::cout << lg::log_row("Upper level",
                                     "off (bilevel_presolve_upper_level)");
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
          const Real hgs_inf = ::beers::util::hgs_infinity();
          if (!(std::fabs(cur) < hgs_inf)) return std::fabs(cand) < hgs_inf;
          return std::fabs(cand - cur) >
                 std::max(Real(1e-7), Real(1e-9) * std::fabs(cur));
        };

        // Integer leader columns whose bounds are rounded (see the header):
        // the tolerance is the MIP presolve's default integrality tolerance.
        auto is_integer = [&](Index v) {
          if (!integer_leaders_) return false;
          const char t = data.primal_vars.type(v);
          return t == ::beers::util::hgs_integer() ||
                 t == ::beers::util::hgs_binary();
        };
        const Real int_tol = kDefaultMipTolerance;

        // Mark distinct leader vars whose box moves, so the report counts
        // tightened variables (not per-round re-tightening events).
        std::vector<char> touched(n_ul_vars, 0);
        bool infeasible = false;
        const int kMaxRounds = 4;
        for (int round = 0; round < kMaxRounds && !infeasible; ++round)
          {
            bool changed = false;
            for (Index r = 0; r < n_ul_rows && !infeasible; ++r)
              {
                const char sense = data.constraint_sense[r];
                // Constraint activity bracket [L, U]:
                //   '>' : sum >= a  -> L = a,   U = +inf
                //   '<' : sum <= a  -> L = -inf, U = a
                //   '=' : sum  = a  -> L = U = a
                Real L, U;
                if (sense == ::beers::util::hgs_greater_equal())
                  { L = rhs[r]; U = inf; }
                else if (sense == ::beers::util::hgs_equal())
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
                    if (is_integer(v))
                      {
                        newLo = std::ceil(newLo - int_tol);
                        newUp = std::floor(newUp + int_tol);
                        // A rounded box that crosses is not round-off: no
                        // integer value is left, so stop (see the header).
                        if (newLo > newUp) { infeasible = true; break; }
                        if (newLo == l && newUp == u) continue;
                      }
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

  } // namespace core
} // namespace beers
