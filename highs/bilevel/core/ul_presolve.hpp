// -----------------------------------------------------------------------------
/// @file
/// @brief  Upper-level (leader) presolve for the KKT reformulation.
///
///         Model-level presolve of the leader block BEFORE the KKT
///         reformulation, symmetric to ll_presolve (highs/bilevel/core/
///         ll_presolve.hpp) but on the leader side. Reductions are applied by
///         bound PINNING in data_.primal_vars only -- InstanceData is never
///         shrunk structurally, so every downstream index formula stays valid
///         and no bilevel postsolve is needed.
///
///         WHY A SEPARATE UL PASS (and why it is NOT a full mirror of ll):
///         ll_presolve is valuable because it exploits FOLLOWER OPTIMALITY
///         (duality fixing), a certificate regular HiGHS presolve cannot
///         reproduce. The leader has no inner optimization to exploit -- it is
///         the outer problem -- so a symmetric leader pass' *direct* reductions
///         (FBBT bound tightening, redundant rows) are already found by regular
///         presolve on the KKT model. Exactly ONE class of reduction is left on
///         the table:
///
///         PURE-LEADER DUAL FIXING (lever #1). HiGHS disables dual reductions
///         (dominated column / dual fixing) WHOLESALE under complementarity
///         (HPresolve.cpp: `if (hasComplementarity()) return kOk;`), because
///         the LP-relaxation column duals do not govern the follower/dual
///         columns. But a leader column that appears in NO lower-level row (not
///         in C) and no complementarity pair is fully DECOUPLED from the
///         follower: its reduced cost is an ordinary leader-block dual, so
///         dominated-column fixing on it is sound even under complementarity.
///         Regular presolve forgoes it; this pass recovers it. Measured
///         prevalence on the curated set: ~28% of instances carry pure-leader
///         columns, ~18% are >=50% pure-leader (e.g. the MIPLIB-split family,
///         atlanta-ip_50_50 at 91%).
///
///         SOUNDNESS. A pure-leader var x_j appears only in the leader
///         objective (cu_j; not in the quadratic Hu/Gu) and leader rows (A).
///         Fixing it to the bound that (a) never worsens the leader objective
///         and (b) is never required for feasibility of any leader row it
///         touches is an unconditional single-level dominated-column reduction
///         on the leader block -- and since x_j is decoupled from the follower,
///         it is valid for the bilevel problem. Equality rows are never safe
///         (fixing changes the row activity with no free compensation) and are
///         skipped.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_UL_PRESOLVE_CCT
#define HIGHS_BILEVEL_UL_PRESOLVE_CCT 1

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <vector>

#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/instance_data.hpp>

namespace highs::bilevel
{
  namespace core
  {

    class ULPresolve
    {
    public:
      using Real         = double;
      using Index        = int;
      using Count        = int;
      using InstanceData = highs::bilevel::util::InstanceData<Real, Index, Count>;

      struct UL_Presolve_Stats
      {
        int dualfix_lb    = 0;
        int dualfix_ub    = 0;
        int pure_leader   = 0;   //< eligible universe (decoupled leader cols)
        bool fired() const { return dualfix_lb || dualfix_ub; }
      };

    private:
      static bool env_gate_on(const char* name)
      {
        const char* v = std::getenv(name);
        return v == nullptr || !(std::strcmp(v, "0") == 0 ||
                                 std::strcmp(v, "off") == 0);
      }

      static constexpr Real kObjEps = Real(1e-9);

    public:
      // C1-style data-level presolve. Must run BEFORE ModelBuilder::hpr, and
      // (for the box-tightening lever, once added) BEFORE ll_presolve so its
      // tightened leader boxes feed the follower certificates.
      void
      run(InstanceData& data)
      {
        stats_ = UL_Presolve_Stats{};
        if (!env_gate_on("HBS_UL_PRESOLVE")) return;
        if (env_gate_on("HBS_UL_DUALFIX")) dual_fix_pure_leader(data);
      }

      const UL_Presolve_Stats& stats() const { return stats_; }

      void
      print_report() const
      {
        if (!env_gate_on("HBS_UL_PRESOLVE")) return;
        std::cout << "Upper-level presolve\n";
        if (!stats_.fired())
          {
            std::cout << "  Status          no reductions ("
                      << stats_.pure_leader << " pure-leader cols)\n";
            return;
          }
        std::cout << "  Dual fixings    " << (stats_.dualfix_lb + stats_.dualfix_ub)
                  << " (lb " << stats_.dualfix_lb << ", ub " << stats_.dualfix_ub
                  << ") of " << stats_.pure_leader << " pure-leader cols\n";
      }

    private:
      // Lever #1: dominated-column fixing of pure-leader columns.
      void
      dual_fix_pure_leader(InstanceData& data)
      {
        const Real inf   = std::numeric_limits<Real>::infinity();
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

      UL_Presolve_Stats stats_;
    };

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_UL_PRESOLVE_CCT
