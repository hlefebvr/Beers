// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for the follower-policy root cuts (see
///         policy_cuts.h): the rule's pattern, its two feasibility proofs
///         (dualized single LP, constraint generation) and the Kelley loop
///         add_root_cuts().
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/policy_cuts.h>
#include <beers/core/det_effort.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <beers/data/aux_lp.h>
#include <beers/data/log_layout.hpp>
#include <beers/data/mip_solver_exit_codes.hpp>

#include "beers/mip/HighsCutSafety.h"

namespace beers
{
  namespace core
  {
    namespace policy_cuts
    {
// Named, not anonymous: the library is a unity build.
namespace policy_cuts_detail
{
      using Real = double;

      // Box of the rule's unknowns.
      const Real kRuleBox = Real(1e3);
      // Relative tolerance of the gap test, the cut's violation test and
      // the rule's feasibility on the HPR polyhedron.
      const Real kTol = Real(1e-6);
      // Rule entries below this are read as zero in the check sweep.
      const Real kTinyRuleEntry = Real(1e-11);
      // Cut coefficients at or below this are dropped against the box.
      const Real kTinyCutCoef = Real(1e-9);
      // The right-hand side is relaxed by this, relative.
      const Real kRhsRelax = Real(1e-7);
      // HPR points whose entries are this close to an integer are sampled
      // at the integer.
      const Real kSnap = Real(1e-9);
      const int kMaxCuts = 30;
      // Violated HPR vertices one check sweep may add.
      const int kSweepCap = 40;
      // Nonzeros of the dualized rule LP up to which it is built.
      const Real kDualNnzBudget = Real(2e6);
      // Entries scanned while the pattern is built before the size gate
      // answers, and nonzeros of one sampled point's rows likewise.
      const Real kPatternScanCap = Real(5e7);
      const Real kScenarioNnzCap = Real(5e6);

      // Why the loop ended (the log row's reason when no cut was added).
      enum class Stop
      {
        kNone,
        kNoGap,
        kNoRule,
        kNoViolatedCut,
        kTimeCap,
        kLpFailure,
        kCutLimit,
        kMasterInfeasible,
      };

      const char*
      stop_text(Stop stop)
      {
        switch (stop)
          {
          case Stop::kNoGap:            return "no gap";
          case Stop::kNoRule:           return "no feasible rule";
          case Stop::kNoViolatedCut:    return "no violated cut";
          case Stop::kTimeCap:          return "time cap";
          case Stop::kLpFailure:        return "LP failure";
          case Stop::kCutLimit:         return "cut limit";
          case Stop::kMasterInfeasible: return "relaxation infeasible";
          case Stop::kNone:             break;
          }
        return "stopped";
      }

      // The step's budget: `time_cap` wall seconds as a hard cap (the
      // rows of the sampled points are built and added outside any LP's
      // clock) and the wall time left of the solve; under deterministic
      // effort also the same figure as work over all of its LPs (the sum
      // of their auxiliary clocks), whichever comes first.
      struct Budget
      {
        std::chrono::steady_clock::time_point t0;
        double time_cap = 0;
        double wall_cap = kHighsInf;
        bool det = false;
        double work_cap = 0;
        std::vector<const BeersObjectLp*> lps;

        double elapsed() const
        {
          return std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t0).count();
        }
        double work() const
        {
          double total = 0;
          for (const BeersObjectLp* lp : lps) total += lp->effort();
          return total;
        }
        bool expired() const
        {
          const double now = elapsed();
          if (!(wall_cap - now > 0) || now >= time_cap) return true;
          return det && work() >= work_cap;
        }
        void arm(LpSolveRequest& request, const BeersObjectLp& lp) const
        {
          const double now = elapsed();
          const double wall_left = wall_cap - now;
          request.hints = ::beers::util::aux_lp_hints(lp);
          request.time_limit = std::min(wall_left, time_cap - now);
          if (det)
            request.work_deadline =
              lp.effort() + std::max(0.0, work_cap - work());
        }
      };

      MIPSolverExitCode
      solve(BeersObjectLp& lp, const Budget& budget, const char* site)
      {
        LpSolveRequest request;
        budget.arm(request, lp);
        LpSolveResult result;
        lp.solve(request, result);
        return ::beers::util::aux_lp_exit_code(lp, result, site);
      }

      // TIME_LIMIT covers the work stop as well (aux_lp_exit_code).
      Stop
      failure(MIPSolverExitCode code)
      {
        return code == MIPSolverExitCode::TIME_LIMIT ? Stop::kTimeCap
                                                     : Stop::kLpFailure;
      }

      // One constraint the rule must satisfy on the whole HPR polyhedron:
      // a follower row with a follower entry (id = its HPR row), or the
      // bounds of a follower variable with pattern entries (id = its
      // position among the follower variables).  lo / hi are the row's or
      // the variable's bounds (an equality row has lo == hi).
      struct RuleConstraint
      {
        bool is_row;
        int id;
        Real lo, hi;
      };

      // The rule's data: the HPR LP row-wise, the follower objective (dl,
      // MAXIMIZE convention), the pattern of Y and the rule constraints.
      // The rule's unknowns are p = (y0 [ny] | Y entries [npat]).
      struct Rule
      {
        const HighsLp* lp = nullptr;
        HighsSparseMatrix rows;            // the HPR matrix, row-wise
        int nx = 0, ny = 0, n = 0;
        std::vector<Real> dl;              // per follower variable
        std::vector<int> pat_start;        // per follower variable, CSR
        std::vector<int> pat_x;            // entry -> leader column
        std::vector<int> pat_y;            // entry -> follower variable
        std::vector<RuleConstraint> cons;
        int npat = 0;

        int num_unknowns() const { return ny + npat; }
        int row_begin(int r) const { return int(rows.start_[r]); }
        int row_end(int r) const { return int(rows.start_[r + 1]); }

        // The constraint's row over the unknowns p at the HPR point w
        // (appended to idx / val) and the leader part's activity there.
        Real scenario_row(const RuleConstraint& c, const std::vector<Real>& w,
                          std::vector<HighsInt>& idx,
                          std::vector<Real>& val) const
        {
          Real activity = Real(0);
          auto follower_term = [&](int k, Real a)
          {
            idx.push_back(HighsInt(k));
            val.push_back(a);
            for (int e = pat_start[k]; e < pat_start[k + 1]; ++e)
              {
                const Real v = a * w[pat_x[e]];
                if (v == Real(0)) continue;
                idx.push_back(HighsInt(ny + e));
                val.push_back(v);
              }
          };
          if (!c.is_row)
            {
              follower_term(c.id, Real(1));
              return activity;
            }
          for (int q = row_begin(c.id); q < row_end(c.id); ++q)
            {
              const int j = int(rows.index_[q]);
              const Real a = rows.value_[q];
              if (a == Real(0)) continue;
              if (j < nx) activity += a * w[j];
              else follower_term(j - nx, a);
            }
          return activity;
        }

        // The constraint under the rule p as an affine function of the HPR
        // point: coefficients accumulated into the dense `coef` (columns
        // listed in `touched`), constant returned.
        Real affine(const RuleConstraint& c, const std::vector<Real>& p,
                    std::vector<Real>& coef, std::vector<int>& touched,
                    std::vector<char>& mark) const
        {
          Real constant = Real(0);
          auto add = [&](int j, Real v)
          {
            if (!mark[j]) { mark[j] = 1; touched.push_back(j); }
            coef[j] += v;
          };
          auto follower_term = [&](int k, Real a)
          {
            constant += a * p[k];
            for (int e = pat_start[k]; e < pat_start[k + 1]; ++e)
              if (std::abs(p[ny + e]) >= kTinyRuleEntry)
                add(pat_x[e], a * p[ny + e]);
          };
          if (!c.is_row)
            {
              follower_term(c.id, Real(1));
              return constant;
            }
          for (int q = row_begin(c.id); q < row_end(c.id); ++q)
            {
              const int j = int(rows.index_[q]);
              const Real a = rows.value_[q];
              if (a == Real(0)) continue;
              if (j < nx) add(j, a);
              else follower_term(j - nx, a);
            }
          return constant;
        }

        // Column bounds of the unknowns: the box, except that a follower
        // variable without pattern entries is a constant of the rule and
        // takes its own bounds (the box only on an infinite side).
        void unknown_bounds(std::vector<Real>& lower,
                            std::vector<Real>& upper) const
        {
          lower.assign(num_unknowns(), -kRuleBox);
          upper.assign(num_unknowns(), kRuleBox);
          for (int k = 0; k < ny; ++k)
            {
              if (pat_start[k + 1] > pat_start[k]) continue;
              const Real lb = lp->col_lower_[nx + k];
              const Real ub = lp->col_upper_[nx + k];
              lower[k] = lb > -kHighsInf ? lb : std::min(-kRuleBox, ub);
              upper[k] = ub < kHighsInf ? ub : std::max(kRuleBox, lb);
            }
        }

        // Costs of the rule LP (a minimisation) for the tightest cut at
        // the HPR point w: maximise dl'(y0 + Y w).
        void costs(const std::vector<Real>& w, std::vector<Real>& cost) const
        {
          cost.assign(num_unknowns(), Real(0));
          for (int k = 0; k < ny; ++k) cost[k] = -dl[k];
          for (int e = 0; e < npat; ++e)
            cost[ny + e] = -dl[pat_y[e]] * w[pat_x[e]];
        }
      };

      // The pattern and the rule constraints.  False: over the size gate.
      bool
      build_rule(Rule& rule, const HighsLp& lp, const InstanceData& data)
      {
        rule.lp = &lp;
        rule.nx = data.ul_num_primal_vars;
        rule.ny = data.ll_num_primal_vars;
        rule.n = rule.nx + rule.ny;
        const int first_follower_row = data.ul_num_primal_constraints;
        rule.rows = lp.a_matrix_;
        rule.rows.ensureRowwise();
        HighsSparseMatrix cols = lp.a_matrix_;
        cols.ensureColwise();

        rule.dl.assign(rule.ny, Real(0));
        for (int q = 0; q < data.dl.num_nonzeros(); ++q)
          {
            const int k = data.dl.index(q) - rule.nx;
            if (k >= 0 && k < rule.ny) rule.dl[k] += data.dl.value(q);
          }

        // Pattern: Y[k, j] exists when follower variable k and leader
        // column j share a follower row.
        std::vector<char> mark(rule.nx, 0);
        std::vector<int> found;
        Real scanned = Real(0);
        rule.pat_start.assign(rule.ny + 1, 0);
        for (int k = 0; k < rule.ny; ++k)
          {
            found.clear();
            for (HighsInt q = cols.start_[rule.nx + k];
                 q < cols.start_[rule.nx + k + 1]; ++q)
              {
                const int r = int(cols.index_[q]);
                if (r < first_follower_row || cols.value_[q] == Real(0))
                  continue;
                scanned += Real(rule.row_end(r) - rule.row_begin(r));
                if (scanned > kPatternScanCap) return false;
                for (int t = rule.row_begin(r); t < rule.row_end(r); ++t)
                  {
                    const int j = int(rule.rows.index_[t]);
                    if (j >= rule.nx || mark[j] ||
                        rule.rows.value_[t] == Real(0))
                      continue;
                    mark[j] = 1;
                    found.push_back(j);
                  }
              }
            std::sort(found.begin(), found.end());
            for (int j : found)
              {
                mark[j] = 0;
                rule.pat_x.push_back(j);
                rule.pat_y.push_back(k);
              }
            rule.pat_start[k + 1] = int(rule.pat_x.size());
            if (rule.ny + int(rule.pat_x.size()) > kMaxRuleUnknowns)
              return false;
          }
        rule.npat = int(rule.pat_x.size());

        // Follower rows without a follower entry restrict the leader, not
        // the rule.
        for (int r = first_follower_row; r < int(lp.num_row_); ++r)
          {
            bool has_follower = false;
            for (int q = rule.row_begin(r); q < rule.row_end(r); ++q)
              if (int(rule.rows.index_[q]) >= rule.nx &&
                  rule.rows.value_[q] != Real(0))
                { has_follower = true; break; }
            if (has_follower)
              rule.cons.push_back({true, r, lp.row_lower_[r],
                                   lp.row_upper_[r]});
          }
        for (int k = 0; k < rule.ny; ++k)
          if (rule.pat_start[k + 1] > rule.pat_start[k])
            rule.cons.push_back({false, k, lp.col_lower_[rule.nx + k],
                                 lp.col_upper_[rule.nx + k]});
        return true;
      }

      // The follower LP in the follower variables alone: the follower
      // rows that hold one, whose bounds move with the leader point.
      struct FollowerLp
      {
        std::unique_ptr<BeersObjectLp> lp;
        std::vector<int> rows;             // HPR rows, in LP row order
        std::vector<Real> lower, upper;    // scratch row bounds

        bool build(const Rule& rule, const FeatureControlFields& controls,
                   int threads)
        {
          const HighsLp& hpr = *rule.lp;
          HighsLp model;
          model.num_col_ = rule.ny;
          model.col_cost_.resize(rule.ny);
          model.col_lower_.resize(rule.ny);
          model.col_upper_.resize(rule.ny);
          for (int k = 0; k < rule.ny; ++k)
            {
              model.col_cost_[k] = -rule.dl[k];
              model.col_lower_[k] = hpr.col_lower_[rule.nx + k];
              model.col_upper_[k] = hpr.col_upper_[rule.nx + k];
            }
          model.a_matrix_.format_ = MatrixFormat::kRowwise;
          model.a_matrix_.num_col_ = rule.ny;
          model.a_matrix_.start_.assign(1, 0);
          for (const RuleConstraint& c : rule.cons)
            {
              if (!c.is_row) continue;
              rows.push_back(c.id);
              for (int q = rule.row_begin(c.id); q < rule.row_end(c.id); ++q)
                {
                  const int j = int(rule.rows.index_[q]);
                  if (j < rule.nx || rule.rows.value_[q] == Real(0)) continue;
                  model.a_matrix_.index_.push_back(HighsInt(j - rule.nx));
                  model.a_matrix_.value_.push_back(rule.rows.value_[q]);
                }
              model.a_matrix_.start_.push_back(
                HighsInt(model.a_matrix_.index_.size()));
              model.row_lower_.push_back(c.lo);
              model.row_upper_.push_back(c.hi);
            }
          model.num_row_ = HighsInt(rows.size());
          model.a_matrix_.num_row_ = model.num_row_;
          lower.resize(rows.size());
          upper.resize(rows.size());
          lp = ::beers::util::make_aux_lp(
            ::beers::util::aux_lp_settings(threads, /*presolve_off=*/true),
            controls, ::beers::util::AuxLpOwner::kStrategyCuts);
          return lp && ::beers::util::aux_lp_load(*lp, std::move(model))
                         == LpReturn::kOk;
        }

        // Move the row bounds to the leader part of the HPR point w.
        void set_leader(const Rule& rule, const std::vector<Real>& w)
        {
          const HighsLp& hpr = *rule.lp;
          for (std::size_t i = 0; i < rows.size(); ++i)
            {
              const int r = rows[i];
              Real activity = Real(0);
              for (int q = rule.row_begin(r); q < rule.row_end(r); ++q)
                if (int(rule.rows.index_[q]) < rule.nx)
                  activity += rule.rows.value_[q] * w[rule.rows.index_[q]];
              lower[i] = hpr.row_lower_[r] > -kHighsInf
                ? hpr.row_lower_[r] - activity : -kHighsInf;
              upper[i] = hpr.row_upper_[r] < kHighsInf
                ? hpr.row_upper_[r] - activity : kHighsInf;
            }
          ::beers::util::aux_lp_set_row_bounds(*lp, lower, upper);
        }
      };

      // Proof (a): the dualized single LP.  Per rule constraint side one
      // multiplier vector pi over the HPR's rows and column bounds
      // {G w <= g, E w = e}:
      //
      //   sgn * (M(p) w + const(p)) <= sgn * bound   for all w in the HPR
      //   <=>  exists pi (>= 0 on inequalities):  G'pi = sgn * M(p),
      //        g'pi + sgn * const(p) <= sgn * bound          (LP duality;
      //        the HPR is nonempty, its LP was solved).
      //
      // Every p feasible for this LP is a rule feasible on the whole HPR.
      struct DualizedRuleLp
      {
        // Nonzeros of the LP for `rule`, without building it.
        static Real size(const Rule& rule, Real g_nnz)
        {
          Real total = Real(0);
          for (const RuleConstraint& c : rule.cons)
            {
              Real terms = Real(0);
              auto follower = [&](int k)
              { terms += Real(1 + rule.pat_start[k + 1] - rule.pat_start[k]); };
              if (!c.is_row) follower(c.id);
              else
                for (int q = rule.row_begin(c.id); q < rule.row_end(c.id); ++q)
                  if (int(rule.rows.index_[q]) >= rule.nx)
                    follower(int(rule.rows.index_[q]) - rule.nx);
              const int sides = (c.hi < kHighsInf ? 1 : 0) +
                                (c.lo > -kHighsInf ? 1 : 0);
              total += Real(sides) * (g_nnz + terms);
            }
          return total;
        }
      };

      // The HPR polyhedron as {G w <= g, E w = e}, G column-wise: its rows
      // (both finite sides), then its column bounds.
      struct HprSystem
      {
        std::vector<std::vector<std::pair<int, Real>>> col;   // (row, value)
        std::vector<Real> rhs;
        std::vector<char> is_equation;
        Real nnz = Real(0);        // entries of G plus nonzeros of g

        void add_row(Real g, bool equation)
        {
          rhs.push_back(g);
          is_equation.push_back(equation ? 1 : 0);
          if (g != Real(0)) nnz += Real(1);
        }
        void entry(int j, Real v)
        {
          col[j].push_back({int(rhs.size()) - 1, v});
          nnz += Real(1);
        }

        void build(const Rule& rule)
        {
          const HighsLp& lp = *rule.lp;
          col.assign(rule.n, {});
          auto row = [&](int r, Real sign, Real g, bool equation)
          {
            add_row(g, equation);
            for (int q = rule.row_begin(r); q < rule.row_end(r); ++q)
              if (rule.rows.value_[q] != Real(0))
                entry(int(rule.rows.index_[q]), sign * rule.rows.value_[q]);
          };
          for (int r = 0; r < int(lp.num_row_); ++r)
            {
              const Real lo = lp.row_lower_[r], hi = lp.row_upper_[r];
              if (lo == hi) { row(r, Real(1), hi, true); continue; }
              if (hi < kHighsInf) row(r, Real(1), hi, false);
              if (lo > -kHighsInf) row(r, Real(-1), -lo, false);
            }
          for (int j = 0; j < rule.n; ++j)
            {
              const Real lo = lp.col_lower_[j], hi = lp.col_upper_[j];
              if (lo == hi)
                { add_row(hi, true); entry(j, Real(1)); continue; }
              if (hi < kHighsInf) { add_row(hi, false); entry(j, Real(1)); }
              if (lo > -kHighsInf) { add_row(-lo, false); entry(j, Real(-1)); }
            }
        }
      };

      // Build the dualized rule LP (row-wise).
      HighsLp
      dualized_rule_model(const Rule& rule, const HprSystem& hpr)
      {
        const int num_p = rule.num_unknowns();
        const int num_g = int(hpr.rhs.size());
        HighsLp model;
        rule.unknown_bounds(model.col_lower_, model.col_upper_);
        HighsSparseMatrix& a = model.a_matrix_;
        a.format_ = MatrixFormat::kRowwise;
        a.start_.assign(1, 0);
        auto close_row = [&](Real lo, Real hi)
        {
          a.start_.push_back(HighsInt(a.index_.size()));
          model.row_lower_.push_back(lo);
          model.row_upper_.push_back(hi);
        };
        struct Term { int j; int col; Real value; };
        std::vector<Term> terms;
        std::vector<std::pair<int, Real>> y0_terms;
        std::vector<Real> leader(rule.n, Real(0));
        std::vector<int> leader_cols;
        int num_col = num_p;
        for (const RuleConstraint& c : rule.cons)
          {
            // The constraint: leader[j] w_j + sum over terms of
            // value * Y[col] * w_j + sum over y0_terms of value * y0.
            terms.clear();
            y0_terms.clear();
            leader_cols.clear();
            auto follower = [&](int k, Real v)
            {
              y0_terms.push_back({k, v});
              for (int e = rule.pat_start[k]; e < rule.pat_start[k + 1]; ++e)
                terms.push_back({rule.pat_x[e], rule.ny + e, v});
            };
            if (!c.is_row) follower(c.id, Real(1));
            else
              for (int q = rule.row_begin(c.id); q < rule.row_end(c.id); ++q)
                {
                  const int j = int(rule.rows.index_[q]);
                  const Real v = rule.rows.value_[q];
                  if (v == Real(0)) continue;
                  if (j < rule.nx)
                    { leader[j] += v; leader_cols.push_back(j); }
                  else follower(j - rule.nx, v);
                }
            std::sort(terms.begin(), terms.end(),
                      [](const Term& s, const Term& t) { return s.j < t.j; });
            for (int side = 0; side < 2; ++side)
              {
                const Real sgn = side == 0 ? Real(1) : Real(-1);
                const Real bound = side == 0 ? c.hi : c.lo;
                if (std::abs(bound) >= kHighsInf) continue;
                const int pi0 = num_col;
                for (int r = 0; r < num_g; ++r)
                  {
                    model.col_lower_.push_back(hpr.is_equation[r]
                                               ? -kHighsInf : Real(0));
                    model.col_upper_.push_back(kHighsInf);
                  }
                num_col += num_g;
                // G'pi = sgn * M(p), one row per HPR column.
                std::size_t t = 0;
                for (int j = 0; j < rule.n; ++j)
                  {
                    for (const auto& g : hpr.col[j])
                      {
                        a.index_.push_back(HighsInt(pi0 + g.first));
                        a.value_.push_back(g.second);
                      }
                    for (; t < terms.size() && terms[t].j == j; ++t)
                      {
                        a.index_.push_back(HighsInt(terms[t].col));
                        a.value_.push_back(-sgn * terms[t].value);
                      }
                    close_row(sgn * leader[j], sgn * leader[j]);
                  }
                // g'pi + sgn * const(p) <= sgn * bound.
                for (int r = 0; r < num_g; ++r)
                  if (hpr.rhs[r] != Real(0))
                    {
                      a.index_.push_back(HighsInt(pi0 + r));
                      a.value_.push_back(hpr.rhs[r]);
                    }
                for (const auto& y0 : y0_terms)
                  {
                    a.index_.push_back(HighsInt(y0.first));
                    a.value_.push_back(sgn * y0.second);
                  }
                close_row(-kHighsInf, sgn * bound);
              }
            for (int j : leader_cols) leader[j] = Real(0);
          }
        model.num_col_ = HighsInt(num_col);
        model.num_row_ = HighsInt(model.row_lower_.size());
        model.col_cost_.assign(num_col, Real(0));
        a.num_col_ = model.num_col_;
        a.num_row_ = model.num_row_;
        return model;
      }

      // Proof (b): constraint generation.  The rule LP holds the rule
      // constraints at sampled HPR points only; a check sweep then looks,
      // per constraint side, for an HPR vertex where the rule leaves the
      // follower set.  A clean sweep proves the rule.
      struct GeneratedRuleLp
      {
        const Rule* rule = nullptr;
        BeersObjectLp* lp = nullptr;       // the rule LP
        BeersObjectLp* check = nullptr;    // the HPR, objective changes only
        const Budget* budget = nullptr;
        std::vector<Real> coef, cost;
        std::vector<int> touched;
        std::vector<char> mark;
        int num_points = 0, num_check_lps = 0;

        void init(const Rule& r, BeersObjectLp& rule_lp,
                  BeersObjectLp& check_lp, const Budget& b)
        {
          rule = &r; lp = &rule_lp; check = &check_lp; budget = &b;
          coef.assign(r.n, Real(0));
          cost.assign(r.n, Real(0));
          mark.assign(r.n, 0);
        }

        // Nonzeros one sampled point adds (an upper bound).
        static Real scenario_nnz(const Rule& rule)
        {
          Real total = Real(0);
          auto follower = [&](int k)
          { total += Real(1 + rule.pat_start[k + 1] - rule.pat_start[k]); };
          for (const RuleConstraint& c : rule.cons)
            if (!c.is_row) follower(c.id);
            else
              for (int q = rule.row_begin(c.id); q < rule.row_end(c.id); ++q)
                if (int(rule.rows.index_[q]) >= rule.nx)
                  follower(int(rule.rows.index_[q]) - rule.nx);
          return total;
        }

        // Add the rule constraints at the HPR point w.
        void add_point(std::vector<Real> w)
        {
          for (Real& v : w)
            if (std::abs(v - std::round(v)) < kSnap) v = std::round(v);
          std::vector<HighsInt> start, idx;
          std::vector<Real> val, lower, upper;
          for (const RuleConstraint& c : rule->cons)
            {
              const HighsInt begin = HighsInt(idx.size());
              const Real activity = rule->scenario_row(c, w, idx, val);
              start.push_back(begin);
              lower.push_back(c.lo > -kHighsInf ? c.lo - activity
                                                : -kHighsInf);
              upper.push_back(c.hi < kHighsInf ? c.hi - activity : kHighsInf);
            }
          if (!start.empty() &&
              lp->addRows(HighsInt(start.size()), lower.data(), upper.data(),
                          HighsInt(idx.size()), start.data(), idx.data(),
                          val.data()) == LpReturn::kError)
            throw std::runtime_error("policy cuts: rule LP rows not added");
          ++num_points;
        }

        // The check sweep for the rule p: HPR vertices that violate a
        // constraint side are appended to `found`.  kNone = swept (clean
        // iff `found` is empty); kNoRule = a side is unbounded on the HPR.
        Stop sweep(const std::vector<Real>& p,
                   std::vector<std::vector<Real>>& found)
        {
          const HighsLp& hpr = *rule->lp;
          Stop stop = Stop::kNone;
          for (const RuleConstraint& c : rule->cons)
            {
              touched.clear();
              const Real constant = rule->affine(c, p, coef, touched, mark);
              // Interval arithmetic over the HPR's column bounds first.
              Real box_lo = constant, box_hi = constant;
              for (int j : touched)
                highsIntervalAddBoxedTerm(coef[j], hpr.col_lower_[j],
                                          hpr.col_upper_[j], box_lo, box_hi);
              for (int side = 0; side < 2 && stop == Stop::kNone; ++side)
                {
                  const Real sgn = side == 0 ? Real(1) : Real(-1);
                  const Real bound = side == 0 ? c.hi : c.lo;
                  if (std::abs(bound) >= kHighsInf) continue;
                  const Real tol = kTol * (Real(1) + std::abs(bound));
                  if (sgn * ((side == 0 ? box_hi : box_lo) - bound) <= tol)
                    continue;
                  if (budget->expired()) { stop = Stop::kTimeCap; break; }
                  // Worst case of the side over the HPR (a minimisation).
                  for (int j : touched) cost[j] = -sgn * coef[j];
                  ::beers::util::aux_lp_set_costs(*check, cost);
                  const MIPSolverExitCode code =
                    solve(*check, *budget, "policy-cuts check");
                  ++num_check_lps;
                  if (code == MIPSolverExitCode::OPTIMAL)
                    {
                      const std::vector<Real>& w = check->colValues();
                      Real value = constant;
                      for (int j : touched) value += coef[j] * w[j];
                      if (sgn * (value - bound) > tol)
                        found.emplace_back(w.begin(), w.begin() + rule->n);
                    }
                  else if (code == MIPSolverExitCode::UNBOUNDED ||
                           code == MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED)
                    stop = Stop::kNoRule;
                  else
                    stop = failure(code);
                }
              for (int j : touched)
                { coef[j] = Real(0); cost[j] = Real(0); mark[j] = 0; }
              if (stop != Stop::kNone || int(found.size()) >= kSweepCap)
                break;
            }
          return stop;
        }
      };

      std::string
      number(Real v)
      {
        char text[40];
        std::snprintf(text, sizeof(text), "%.10g", v);
        return text;
      }
} // namespace policy_cuts_detail

int
add_root_cuts(Highs& target, Highs& hpr,
                    const InstanceData& data,
                    const FeatureControlFields& controls,
                    double time_cap, int threads, double wall_cap)
      {
        using namespace policy_cuts_detail;
        namespace lg = ::beers::util;
        using Count = int;

        const bool verbose = ::beers::util::beers_verbose();
        const HighsLp& lp = hpr.getLp();
        // The loop's models are LPs.  A quadratic leader objective would
        // make the HPR a QP, which the LP interface does not take.
        if (::beers::util::hgs_num_qnzs(hpr) > 0)
          {
            if (verbose)
              std::cout << lg::log_row("Policy cuts",
                                       "skipped (quadratic leader objective)");
            return Count(0);
          }
        if (int(lp.num_col_) != data.num_primal_vars ||
            int(lp.num_row_) != data.num_primal_constraints)
          return Count(0);

        Budget budget;
        budget.t0 = std::chrono::steady_clock::now();
        budget.time_cap = time_cap;
        budget.wall_cap = wall_cap;
        budget.det = det_effort();
        budget.work_cap = time_cap * det_ticks_per_sec();

        Rule rule;
        if (!build_rule(rule, lp, data) ||
            GeneratedRuleLp::scenario_nnz(rule) > kScenarioNnzCap)
          {
            if (verbose)
              std::cout << lg::log_row("Policy cuts",
                                       "skipped (size gate: rule unknowns)");
            return Count(0);
          }

        // Master (the HPR, cut rows appended between warm solves), the
        // follower LP and the rule LP; the check LP only with proof (b).
        const LpSettings warm =
          ::beers::util::aux_lp_settings(threads, /*presolve_off=*/true);
        const ::beers::util::AuxLpOwner owner =
          ::beers::util::AuxLpOwner::kStrategyCuts;
        std::unique_ptr<BeersObjectLp> master =
          ::beers::util::make_aux_lp(warm, controls, owner);
        FollowerLp follower;
        if (!master ||
            ::beers::util::aux_lp_load(*master, lp) != LpReturn::kOk ||
            !follower.build(rule, controls, threads))
          {
            if (verbose)
              std::cout << "[policy-cuts] LPs not built; stop\n";
            return Count(0);
          }
        budget.lps.push_back(master.get());
        budget.lps.push_back(follower.lp.get());

        HprSystem system;
        system.build(rule);
        const Real dualized_nnz = DualizedRuleLp::size(rule, system.nnz);
        const bool dualized = dualized_nnz <= kDualNnzBudget;
        std::unique_ptr<BeersObjectLp> rule_lp, check_lp;
        GeneratedRuleLp generated;
        {
          HighsLp model;
          if (dualized)
            model = dualized_rule_model(rule, system);
          else
            {
              model.num_col_ = HighsInt(rule.num_unknowns());
              model.num_row_ = 0;
              model.col_cost_.assign(rule.num_unknowns(), Real(0));
              rule.unknown_bounds(model.col_lower_, model.col_upper_);
              model.a_matrix_.format_ = MatrixFormat::kRowwise;
              model.a_matrix_.num_col_ = model.num_col_;
              model.a_matrix_.num_row_ = 0;
              model.a_matrix_.start_.assign(1, 0);
            }
          // The dualized LP is solved once from scratch and re-solved
          // after objective changes: LP presolve left on for the first.
          rule_lp = ::beers::util::make_aux_lp(
            ::beers::util::aux_lp_settings(threads,
                                           /*presolve_off=*/!dualized),
            controls, owner);
          bool ok = rule_lp &&
            ::beers::util::aux_lp_load(*rule_lp, std::move(model))
              == LpReturn::kOk;
          if (ok && !dualized)
            {
              check_lp = ::beers::util::make_aux_lp(warm, controls, owner);
              ok = check_lp &&
                ::beers::util::aux_lp_load(*check_lp, lp) == LpReturn::kOk;
            }
          if (!ok)
            {
              if (verbose)
                std::cout << "[policy-cuts] rule LP not built; stop\n";
              return Count(0);
            }
          budget.lps.push_back(rule_lp.get());
          if (check_lp)
            {
              budget.lps.push_back(check_lp.get());
              generated.init(rule, *rule_lp, *check_lp, budget);
            }
        }
        if (verbose)
          std::cout << "[policy-cuts] rule: " << rule.ny << " follower "
                    << "variables, " << rule.npat << " pattern entries, "
                    << rule.cons.size() << " constraints; dualized LP "
                    << dualized_nnz << " nonzeros; proof by "
                    << (dualized ? "the dualized LP ("
                                 : "constraint generation (")
                    << rule_lp->highs().getNumRow() << " rows, "
                    << rule_lp->highs().getNumCol() << " cols)\n";

        Count n_cuts = 0;
        Stop stop = Stop::kNone;
        Real bound0 = Real(0), bound = Real(0);
        std::vector<Real> w, p, cost;
        std::vector<std::vector<Real>> violated;
        for (;;)
          {
            if (budget.expired()) { stop = Stop::kTimeCap; break; }
            // 1. Master: the HPR with the cuts so far.
            const MIPSolverExitCode master_code =
              solve(*master, budget, "policy-cuts master");
            if (master_code != MIPSolverExitCode::OPTIMAL)
              {
                // The cut rows are in the B&B model already; an infeasible
                // relaxation is the MIP's verdict to report.
                stop = master_code == MIPSolverExitCode::INFEASIBLE
                  ? Stop::kMasterInfeasible : failure(master_code);
                break;
              }
            bound = master->objectiveValue();
            if (n_cuts == 0) bound0 = bound;
            if (n_cuts >= kMaxCuts) { stop = Stop::kCutLimit; break; }
            w.assign(master->colValues().begin(),
                     master->colValues().begin() + rule.n);

            // 2. Follower LP at the master's leader point.
            follower.set_leader(rule, w);
            const MIPSolverExitCode follower_code =
              solve(*follower.lp, budget, "policy-cuts follower");
            if (follower_code != MIPSolverExitCode::OPTIMAL)
              { stop = failure(follower_code); break; }
            Real follower_opt = Real(0), follower_at_w = Real(0);
            for (int k = 0; k < rule.ny; ++k)
              {
                follower_opt += rule.dl[k] * follower.lp->colValues()[k];
                follower_at_w += rule.dl[k] * w[rule.nx + k];
              }
            if (follower_opt - follower_at_w <=
                kTol * std::max(Real(1), std::abs(follower_opt)))
              { stop = Stop::kNoGap; break; }

            // 3. The rule with the tightest cut at the master point,
            //    proven feasible on the whole HPR polyhedron.
            rule.costs(w, cost);
            if (!dualized) generated.add_point(w);
            for (;;)
              {
                if (budget.expired()) { stop = Stop::kTimeCap; break; }
                ::beers::util::aux_lp_set_costs(*rule_lp, cost);
                const MIPSolverExitCode code =
                  solve(*rule_lp, budget, "policy-cuts rule");
                if (code != MIPSolverExitCode::OPTIMAL)
                  {
                    stop = code == MIPSolverExitCode::INFEASIBLE
                      ? Stop::kNoRule : failure(code);
                    break;
                  }
                p.assign(rule_lp->colValues().begin(),
                         rule_lp->colValues().begin() + rule.num_unknowns());
                if (dualized) break;
                violated.clear();
                stop = generated.sweep(p, violated);
                if (stop != Stop::kNone || violated.empty()) break;
                for (std::vector<Real>& v : violated)
                  {
                    if (budget.expired()) { stop = Stop::kTimeCap; break; }
                    generated.add_point(std::move(v));
                  }
                if (stop != Stop::kNone) break;
              }
            if (stop != Stop::kNone) break;

            // 4. The cut  dl'y - (dl'Y) x >= dl'y0.
            std::vector<Real> row(rule.n, Real(0));
            Real rhs = Real(0);
            for (int k = 0; k < rule.ny; ++k)
              {
                row[rule.nx + k] = rule.dl[k];
                rhs += rule.dl[k] * p[k];
              }
            for (int e = 0; e < rule.npat; ++e)
              row[rule.pat_x[e]] -= rule.dl[rule.pat_y[e]] * p[rule.ny + e];
            std::vector<HighsInt> idx;
            std::vector<Real> val;
            for (int j = 0; j < rule.n; ++j)
              if (row[j] != Real(0))
                {
                  idx.push_back(HighsInt(j));
                  val.push_back(row[j]);
                }
            // Tiny coefficients go into the right-hand side at their
            // worst case over the column box (kept where that is
            // infinite), then the right-hand side is relaxed.
            highsSafeDropTinyCoefficientsOverBox(idx, val, rhs,
                                                 HighsCutSense::kGe,
                                                 lp.col_lower_, lp.col_upper_,
                                                 kTinyCutCoef, kHighsInf);
            rhs -= kRhsRelax * std::max(Real(1), std::abs(rhs));
            Real activity = Real(0);
            for (std::size_t q = 0; q < idx.size(); ++q)
              activity += val[q] * w[idx[q]];
            if (idx.empty() ||
                rhs - activity <=
                  kTol * std::max(Real(1), std::abs(follower_at_w)))
              { stop = Stop::kNoViolatedCut; break; }
            ::beers::util::aux_lp_add_constr(
              *master, int(idx.size()), idx.data(), val.data(),
              ::beers::util::hgs_greater_equal(), rhs);
            ::beers::util::hgs_add_constr(
              target, int(idx.size()), std::vector<int>(idx.begin(), idx.end()),
              val, ::beers::util::hgs_greater_equal(), rhs,
              "policy_cut_" + std::to_string(n_cuts));
            ++n_cuts;
          }
        if (n_cuts > 0) ::beers::util::hgs_update(target);

        const double elapsed = budget.elapsed();
        if (verbose)
          std::cout << "[policy-cuts] stop: " << stop_text(stop) << "; "
                    << n_cuts << " cuts, " << generated.num_points
                    << " sampled points, " << generated.num_check_lps
                    << " check LPs\n";
        std::string value;
        if (n_cuts > 0)
          value = std::to_string(n_cuts) + (n_cuts == 1 ? " cut" : " cuts") +
                  ", relaxation " + number(bound0) + " -> " +
                  (stop == Stop::kMasterInfeasible ? std::string("infeasible")
                                                   : number(bound));
        else
          value = std::string("none (") + stop_text(stop) + ")";
        std::cout << lg::log_row("Policy cuts",
                                 value + lg::log_paren(lg::log_secs(elapsed)));
        return n_cuts;
      }

    } // namespace policy_cuts
  } // namespace core
} // namespace beers
