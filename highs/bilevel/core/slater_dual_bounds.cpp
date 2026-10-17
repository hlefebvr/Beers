// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for the Slater-type aggregate dual bound
///         pipeline (see slater_dual_bounds.h): the alpha aux LPs, the
///         Charnes-Cooper per-dual bound LPs, the coverability screen and the
///         certificate row.  Free functions over an explicit Inputs view; the
///         type aliases and the Inputs struct stay in the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/core/slater_dual_bounds.h>

#include <map>
#include <memory>

#include <bilevel/data/aux_lp.h>

namespace highs::bilevel::core::slater
{
void
add_slater_scaffold_rows(const Inputs& in, LpSolverInterface& m,
                               const std::string& tag,
                               Index aux_base, bool homogeneous,
                               const std::vector<SparseVector>& D_rows,
                               const RealVector& b_dense,
                               const RealVector& alpha,
                               std::vector<Real>* target_rhs)
      {
        Index dual_off = 0;
        for (Index pos = 0; pos < in.data.ll_num_primal_constraints; ++pos)
          {
            Index cstr = in.data.ul_num_primal_constraints + pos;
            SparseVector row = D_rows[pos];
            if (::highs::bilevel::util::hgs_constr_sense(in.model, cstr) == ::highs::bilevel::util::hgs_equal())
              {
                if (homogeneous) row.add_entry(aux_base, -b_dense[pos]);
                ::highs::bilevel::util::aux_lp_add_constr(m, row.num_nonzeros(), row.indices().data(), row.values().data(),
                             ::highs::bilevel::util::hgs_equal(),
                             homogeneous ? Real(0.0) : b_dense[pos]);
              }
            else
              {
                if (homogeneous)
                  row.add_entry(aux_base, -(b_dense[pos] - alpha[pos]));
                else
                  row.add_entry(aux_base + pos, Real(1.0));
                ::highs::bilevel::util::aux_lp_add_constr(m, row.num_nonzeros(), row.indices().data(), row.values().data(),
                             ::highs::bilevel::util::hgs_less_equal(),
                             homogeneous ? Real(0.0) : b_dense[pos] - alpha[pos]);
                if (target_rhs) (*target_rhs)[pos] = Real(-1.0);
              }
            ++dual_off;
          }
        for (Index var_idx : in.data.ll_var_with_lb_idxs)
          {
            SparseVector row;
            row.add_entry(var_idx, Real(1.0));
            if (homogeneous)
              row.add_entry(aux_base, -::highs::bilevel::util::hgs_lb(in.model, var_idx));
            else
              row.add_entry(aux_base + dual_off, Real(-1.0));
            ::highs::bilevel::util::aux_lp_add_constr(m, row.num_nonzeros(), row.indices().data(), row.values().data(),
                         ::highs::bilevel::util::hgs_greater_equal(),
                         homogeneous ? Real(0.0)
                                     : ::highs::bilevel::util::hgs_lb(in.model, var_idx));
            if (target_rhs) (*target_rhs)[dual_off] = Real(1.0);
            ++dual_off;
          }
        for (Index var_idx : in.data.ll_var_with_ub_idxs)
          {
            SparseVector row;
            row.add_entry(var_idx, Real(1.0));
            if (homogeneous)
              row.add_entry(aux_base, -::highs::bilevel::util::hgs_ub(in.model, var_idx));
            else
              row.add_entry(aux_base + dual_off, Real(1.0));
            ::highs::bilevel::util::aux_lp_add_constr(m, row.num_nonzeros(), row.indices().data(), row.values().data(),
                         ::highs::bilevel::util::hgs_less_equal(),
                         homogeneous ? Real(0.0)
                                     : ::highs::bilevel::util::hgs_ub(in.model, var_idx));
            if (target_rhs) (*target_rhs)[dual_off] = Real(-1.0);
            ++dual_off;
          }
      }

bool
build_slater_hpr_lp(const Inputs& in, LpSolverInterface& hpr)
      {
        // A model only: ModelBuilder writes a Highs, which is never solved.
        Highs model;
        ::highs::bilevel::util::hgs_init(model);
        ModelBuilder::hpr(model, in.data);
        // batched: the per-column setter is O(num_col) inside HiGHS
        ::highs::bilevel::util::hgs_vtype_range(
            model, Index(0), in.data.num_primal_vars - 1,
            ::highs::bilevel::util::hgs_continuous());
        ::highs::bilevel::util::hgs_update(model);
        if (::highs::bilevel::util::hgs_num_qnzs(model) > 0) return false;
        return ::highs::bilevel::util::aux_lp_load(hpr, model.getLp())
               == LpReturn::kOk;
      }

void
build_slater_cc_lp(const Inputs& in, LpSolverInterface& cc,
                       const std::vector<SparseVector>& D_rows,
                         const RealVector& b_dense, const RealVector& alpha,
                         Real phi_max,
                         std::vector<Real>& target_rhs)
      {
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        for (Index v = 0; v < in.data.num_primal_vars; ++v)
          ::highs::bilevel::util::aux_lp_add_var(cc, 0.0, 0.0, 0.0);
        for (Index v = in.data.ul_num_primal_vars;
             v < in.data.ul_num_primal_vars + in.data.ll_num_primal_vars; ++v)
          {
            ::highs::bilevel::util::aux_lp_set_lb(cc, v, -inf);
            ::highs::bilevel::util::aux_lp_set_ub(cc, v, inf);
          }
        const Index t_idx = in.data.num_primal_vars;
        ::highs::bilevel::util::aux_lp_add_var(cc, 0.0, Real(1e10), 0.0);
        add_slater_scaffold_rows(in, cc, "cc", t_idx, /*homogeneous=*/true,
                                 D_rows, b_dense, alpha, &target_rhs);
        RealVector c(cc.numCols(), Real(0.0));
        for (Count p = 0; p < in.data.dl.num_nonzeros(); ++p)
          c[in.data.dl.index(p)] = -in.data.dl.value(p);
        c[t_idx] = phi_max;
        ::highs::bilevel::util::aux_lp_set_costs(cc, c);
        cc.changeObjectiveSense(LpSense::kMinimize);
      }

void
build_slater_screen_lp(const Inputs& in, LpSolverInterface& screen,
                             Index n_duals,
                             const std::vector<SparseVector>& D_rows,
                             const RealVector& b_dense,
                             const RealVector& alpha,
                             const std::vector<Real>& target_rhs)
      {
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        for (Index v = 0; v < in.data.num_primal_vars; ++v)
          ::highs::bilevel::util::aux_lp_add_var(screen, 0.0, 0.0, 0.0);
        for (Index v = in.data.ul_num_primal_vars;
             v < in.data.ul_num_primal_vars + in.data.ll_num_primal_vars; ++v)
          {
            ::highs::bilevel::util::aux_lp_set_lb(screen, v, -inf);
            ::highs::bilevel::util::aux_lp_set_ub(screen, v, inf);
          }
        // one capped margin variable per (non-equality) dual, at the slot
        // num_primal_vars + i
        const Index sig_base = in.data.num_primal_vars;
        for (Index i = 0; i < n_duals; ++i)
          ::highs::bilevel::util::aux_lp_add_var(screen, 0.0, target_rhs[i] == Real(0.0) ? 0.0 : 1.0, 0.0);
        add_slater_scaffold_rows(in, screen, "sc", sig_base, /*homogeneous=*/false,
                                 D_rows, b_dense, alpha, nullptr);
        screen.changeObjectiveSense(LpSense::kMaximize);
      }

void
build_slater_cert_lp(const Inputs& in, LpSolverInterface& cert,
                           Index n_duals,
                           const std::vector<SparseVector>& D_rows,
                           const RealVector& b_dense, const RealVector& alpha,
                           const RealVector& cc_bound, Real n_max,
                           Real phi_max)
      {
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        for (Index v = 0; v < in.data.num_primal_vars; ++v)
          ::highs::bilevel::util::aux_lp_add_var(cert, 0.0, 0.0, 0.0);
        for (Index v = in.data.ul_num_primal_vars;
             v < in.data.ul_num_primal_vars + in.data.ll_num_primal_vars;
             ++v)
          {
            ::highs::bilevel::util::aux_lp_set_lb(cert, v, -inf);
            ::highs::bilevel::util::aux_lp_set_ub(cert, v, inf);
          }
        const Index csig_base = in.data.num_primal_vars;
        for (Index i = 0; i < n_duals; ++i)
          {
            Real cap = Real(0.0);
            if (cc_bound[i] < inf && cc_bound[i] > Real(0.0))
              cap = n_max / cc_bound[i];
            ::highs::bilevel::util::aux_lp_add_var(cert, 0.0, cap,
                        cap > Real(0.0) ? Real(1.0) / cap : Real(0.0));
          }
        add_slater_scaffold_rows(in, cert, "ct", csig_base, /*homogeneous=*/false,
                                 D_rows, b_dense, alpha, nullptr);
        // numerator budget: dl' y_hat >= phi_max - n_max
        {
          SparseVector row;
          for (Count q = 0; q < in.data.dl.num_nonzeros(); ++q)
            row.add_entry(in.data.dl.index(q), in.data.dl.value(q));
          ::highs::bilevel::util::aux_lp_add_constr(cert, row.num_nonzeros(), row.indices().data(), row.values().data(),
                         ::highs::bilevel::util::hgs_greater_equal(), phi_max - n_max);
        }
        cert.changeObjectiveSense(LpSense::kMaximize);
      }

Real
compute(const Inputs& in, bool apply, bool add_row, Count threads)
      {
        const auto slater_t0 = std::chrono::steady_clock::now();
        Count slater_lps = 0;
        const Real inf = ::highs::bilevel::util::hgs_infinity();

        // Equality LL rows with x entries defeat a single robust y_hat.
        std::vector<char> row_has_x(in.data.ll_num_primal_constraints, 0);
        for (Count p = 0; p < in.data.C.num_nonzeros(); ++p)
          row_has_x[in.data.C.row(p) - in.data.ul_num_primal_constraints] = 1;
        for (Index pos = 0; pos < in.data.ll_num_primal_constraints; ++pos)
          {
            Index cstr = in.data.ul_num_primal_constraints + pos;
            if (::highs::bilevel::util::hgs_constr_sense(in.model, cstr) == ::highs::bilevel::util::hgs_equal() && row_has_x[pos])
              {
                std::cout << "[slater] no bound: LL equality row with x term\n";
                return inf;
              }
          }

        // The aux LPs.  Each is an auxiliary LP on the LP interface at the
        // configured thread count; every solve carries what is left of the
        // LP's own wall budget (time_budget over all of its solves -- the
        // deadline is what keeps this pipeline safe: slater-apply-300 lost
        // 29 of 434 instances to setup SIGKILLs when it had none).
        const Real lp_budget = in.time_budget > Real(0) ? in.time_budget
                                                        : kLpInf;
        // The bounds this pipeline commits (dual column ubs, the certificate
        // row) are only as valid as the LP points behind them: alpha and
        // phi_max are LP optima, a CC bound is valid at any FEASIBLE CC
        // point, the certificate row at a feasible cert point.  So the HPR,
        // CC and certificate LPs pin their feasibility tolerances rather than
        // take a backend's defaults: HiGHS's defaults, which they always ran
        // with.  (The screen only decides which CC LPs run.)
        const double kSlaterFeasTol = 1e-7;
        // Every LP here runs on the backend the KKT model's options select.
        const LpBackendKind lp_backend =
          ::highs::bilevel::util::aux_lp_backend(in.model);
        auto pin_tolerances = [&](LpSettings& settings) {
          settings.primal_feasibility_tolerance = kSlaterFeasTol;
          settings.dual_feasibility_tolerance = kSlaterFeasTol;
        };
        auto solve_aux = [&](LpSolverInterface& lp,
                             ::highs::bilevel::util::AuxLpLifetimeBudget& budget)
          -> MIPSolverExitCode {
          LpSolveRequest request;
          request.time_limit = budget.limit();
          LpSolveResult result;
          lp.solve(request, result);
          budget.charge(result);
          return ::highs::bilevel::util::aux_lp_exit_code(lp, result, "slater");
        };

        // Fresh HPR relaxation for the aux LPs (alpha_i and phi_max):
        // build_slater_hpr_lp.  Presolve off: objective flips warm-start
        // from the previous basis; and they keep that basis primal
        // feasible, so primal simplex hot-starts where dual simplex would
        // restart cold every flip.
        LpSettings hpr_settings = ::highs::bilevel::util::aux_lp_settings(
          IntValue(threads), /*presolve_off=*/true);
        hpr_settings.method = LpMethod::kPrimalSimplex;
        pin_tolerances(hpr_settings);
        std::unique_ptr<LpSolverInterface> hpr =
          ::highs::bilevel::util::make_aux_lp(lp_backend, hpr_settings);
        if (!hpr || !build_slater_hpr_lp(in, *hpr))
          {
            std::cout << "[slater] no bound: HPR LP not built (quadratic "
                         "objective or load failure)\n";
            return inf;
          }
        ::highs::bilevel::util::AuxLpLifetimeBudget hpr_budget(lp_budget);

        // Per-row worst case of the x part over the HPR.
        const std::vector<SparseVector>& C_rows = in.C_rows;

        const auto t_alpha0 = std::chrono::steady_clock::now();
        // Sparse objective flips: zero the previous objective's few entries
        // and set the new ones instead of paying num_col changeColCost calls
        // per solve (dense flips dominated the alpha phase; docs/misc.md).
        hpr->changeObjectiveSense(LpSense::kMaximize);
        // ModelBuilder::hpr loads the UL objective; clear it once so the
        // sparse flips below start from an all-zero objective.
        ::highs::bilevel::util::aux_lp_set_costs(*hpr, RealVector(hpr->numCols(), Real(0.0)));
        SparseVector hpr_prev_obj;
        auto hprMaxSparse = [&](const SparseVector& obj) -> Real {
          for (Count q = 0; q < hpr_prev_obj.num_nonzeros(); ++q)
            ::highs::bilevel::util::aux_lp_set_cost(*hpr, hpr_prev_obj.index(q), Real(0.0));
          for (Count q = 0; q < obj.num_nonzeros(); ++q)
            ::highs::bilevel::util::aux_lp_set_cost(*hpr, obj.index(q), obj.value(q));
          hpr_prev_obj = obj;
          ++slater_lps;
          MIPSolverExitCode st = solve_aux(*hpr, hpr_budget);
          if (st == MIPSolverExitCode::OPTIMAL) return hpr->objectiveValue();
          return inf;  // unbounded or numerical trouble: no certificate
        };

        // alpha_i = max C_i x.  BOX BY DEFAULT since 2026-09-11: interval
        // arithmetic over the x box, O(nnz) and no LP.  HBS_SLATER_ALPHA_LP=1
        // opts into the exact LP over the HPR instead -- one solve per LL row.
        //
        // The default was the LP.  It was flipped because the LP pipeline had
        // no deadline and was the dominant cost: slater-apply-300 lost 29
        // instances to setup SIGKILLs.  The box is looser -- it lost ALL
        // coverage on miblp/bmilplib, whose x boxes are wide -- so the exact
        // LP stays available for anyone who wants the tighter bound.
        //
        // Note the fallback direction: the LP is the FALLBACK, not the box.
        // `a` starts at inf, the box branch fills it, and the LP runs only if
        // the box came back infinite (an unbounded column in this row).  The
        // comment that used to sit here claimed the reverse.
        const bool alpha_lp_exact =
          ::highs::bilevel::util::hbs_env_on("HBS_SLATER_ALPHA_LP", false);
        RealVector alpha(in.data.ll_num_primal_constraints, Real(0.0));
        for (Index pos = 0; pos < in.data.ll_num_primal_constraints; ++pos)
          {
            if (C_rows[pos].num_nonzeros() == 0) continue;
            Real a = inf;
            if (!alpha_lp_exact)
              {
                Real box = Real(0.0);
                for (Count q = 0; q < C_rows[pos].num_nonzeros(); ++q)
                  {
                    const Index j = C_rows[pos].index(q);
                    const Real cij = C_rows[pos].value(q);
                    const Real bnd =
                      cij > 0 ? ::highs::bilevel::util::hgs_ub(in.model, j) : ::highs::bilevel::util::hgs_lb(in.model, j);
                    if (bnd >= inf || bnd <= -inf) { box = inf; break; }
                    box += cij * bnd;
                  }
                a = box;
              }
            if (a >= inf) a = hprMaxSparse(C_rows[pos]);
            if (a >= inf)
              {
                std::cout << "[slater] no bound: C_i x unbounded over HPR "
                          << "(LL row " << pos << ")\n";
                return inf;
              }
            alpha[pos] = a;
          }

        const Real t_alpha = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t_alpha0).count();
        // phi_max = max dl' y over the HPR.
        Real phi_max = hprMaxSparse(in.data.dl);
        if (phi_max >= inf)
          {
            std::cout << "[slater] no bound: dl'y unbounded above over HPR\n";
            return inf;
          }

        // Per-dual optimal Slater bound via Charnes-Cooper (one small LP per
        // dual; cost profile: docs/misc.md).  For a target dual i:
        //   bound_i = min (phi_max - dl' y_hat) / sigma_i
        // over y_hat robust-feasible with margin sigma_i > 0 in row/bound i.
        // With t = 1/sigma_i and z = y_hat/sigma_i this is the LP
        //   min  phi_max t - dl' z
        //   s.t. D_k z - (b_k - alpha_k) t <= -[k == i]   (ineq rows)
        //        D_k z -  b_k          t  = 0             (eq rows)
        //        z_j  -  lb_j t >= +[lb dual j == i]
        //        z_j  -  ub_j t <= -[ub dual j == i]
        // The margin target appears only in one row's rhs, so a single model
        // is reused across all duals with one rhs flip per solve.  A UNIFORM
        // robust margin does not exist for interdiction structure (zero width
        // at x_j = 1): those per-dual LPs are infeasible, duals stay unbounded.
        const std::vector<SparseVector>& D_rows = in.D_rows;
        RealVector b_dense(in.data.ll_num_primal_constraints, Real(0.0));
        for (Count p = 0; p < in.data.b.num_nonzeros(); ++p)
          {
            Index pos = in.data.b.index(p) - in.data.ul_num_primal_constraints;
            if (pos < in.data.ll_num_primal_constraints)
              b_dense[pos] = in.data.b.value(p);
          }

        // Row layout of the scaled model mirrors the dual column layout
        // after in.first_dual_var_idx: ineq/eq LL rows, then lb, then ub.
        const Index n_duals = in.data.num_ll_duals();
        std::vector<Real> target_rhs(n_duals, Real(0.0));
        const Index t_idx = in.data.num_primal_vars;
        // presolve off so each rhs flip warm-starts from the previous basis
        // instead of re-running presolve
        LpSettings cc_settings = ::highs::bilevel::util::aux_lp_settings(
          IntValue(threads), /*presolve_off=*/true);
        pin_tolerances(cc_settings);
        std::unique_ptr<LpSolverInterface> cc =
          ::highs::bilevel::util::make_aux_lp(lp_backend, cc_settings);
        if (!cc)
          {
            std::cout << "[slater] no bound: CC LP not built\n";
            return inf;
          }
        build_slater_cc_lp(in, *cc, D_rows, b_dense, alpha, phi_max,
                           target_rhs);
        ::highs::bilevel::util::AuxLpLifetimeBudget cc_budget(lp_budget);

        // Coverability screen: an UNCOVERABLE dual costs a full phase-1
        // infeasibility proof in the CC loop (dominant on instances with
        // many; docs/misc.md).  Screen with the unscaled margin model, all
        // margins as capped variables: iteratively maximize the margin sum
        // over the not yet proven duals; positives are coverable, and once
        // the maximum drops to ~0 the rest are proven uncoverable by one
        // certificate (no false negatives).
        std::vector<char> coverable(n_duals, 0);
        Count screen_lps = 0;
        const auto t_screen0 = std::chrono::steady_clock::now();
        {
          // presolve stays at the backend's default for this screen LP
          std::unique_ptr<LpSolverInterface> screen =
            ::highs::bilevel::util::make_aux_lp(
              lp_backend,
              ::highs::bilevel::util::aux_lp_settings(IntValue(threads),
                                                      /*presolve_off=*/false));
          if (!screen)
            {
              std::cout << "[slater] no bound: screen LP not built\n";
              return inf;
            }
          build_slater_screen_lp(in, *screen, n_duals, D_rows, b_dense, alpha,
                                 target_rhs);
          ::highs::bilevel::util::AuxLpLifetimeBudget screen_budget(lp_budget);
          const Index sig_base = in.data.num_primal_vars;

          std::vector<char> open_(n_duals, 0);
          Count n_open = 0;
          for (Index i = 0; i < n_duals; ++i)
            if (target_rhs[i] != Real(0.0)) { open_[i] = 1; ++n_open; }
          RealVector sc(screen->numCols(), Real(0.0));
          while (n_open > 0)
            {
              for (Index i = 0; i < n_duals; ++i)
                sc[sig_base + i] = open_[i] ? Real(1.0) : Real(0.0);
              ::highs::bilevel::util::aux_lp_set_costs(*screen, sc);
              ++screen_lps;
              ++slater_lps;
              if (solve_aux(*screen, screen_budget) != MIPSolverExitCode::OPTIMAL) break;
              if (screen->objectiveValue() <= Real(1e-9)) break;  // rest uncoverable
              Count newly = 0;
              for (Index i = 0; i < n_duals; ++i)
                if (open_[i] && ::highs::bilevel::util::aux_lp_x(*screen, sig_base + i) > Real(1e-9))
                  {
                    coverable[i] = 1;
                    open_[i] = 0;
                    ++newly;
                    --n_open;
                  }
              if (newly == 0) break;  // defensive; cannot happen with obj > 0
            }
        }

        const Real t_screen = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t_screen0).count();
        const auto t_cc0 = std::chrono::steady_clock::now();
        Count covered = 0, applied = 0, tightened = 0;
        Real best_bound = inf, worst_bound = Real(0.0);
        RealVector cc_bound(n_duals, inf);   // per-dual CC bound
        RealVector cc_numer(n_duals, inf);   // its numerator N_i = bound_i / t_i
        for (Index i = 0; i < n_duals; ++i)
          {
            if (target_rhs[i] == Real(0.0)) continue;  // equality-row dual
            if (!coverable[i]) continue;  // screened: CC would be infeasible
            ::highs::bilevel::util::aux_lp_set_rhs(*cc, i, target_rhs[i]);
            ++slater_lps;
            const bool ok = solve_aux(*cc, cc_budget) == MIPSolverExitCode::OPTIMAL;
            Real bound_i = ok ? std::max(cc->objectiveValue(), Real(1e-3)) : inf;
            ::highs::bilevel::util::aux_lp_set_rhs(*cc, i, Real(0.0));
            if (!ok) continue;  // no robust margin for this dual
            cc_bound[i] = bound_i;
            const Real t_i = ::highs::bilevel::util::aux_lp_x(*cc, t_idx);
            if (t_i > Real(1e-12)) cc_numer[i] = bound_i / t_i;
            ++covered;
            best_bound = std::min(best_bound, bound_i);
            worst_bound = std::max(worst_bound, bound_i);
            // Apply with small relative headroom (still valid: a relaxed
            // valid bound is valid).  An EXACTLY tight cap can sit at a
            // value the stationarity rows force, which propagation then
            // pins with bad consequences.  (incident: docs/misc.md)
            {
              // Outward safety margin, NOT a tuning parameter: an exactly
              // tight cap can sit at a value the stationarity rows force,
              // which propagation then pins with bad consequences.  A factor
              // < 1 would tighten below the certified value and be unsound,
              // so this is fixed rather than settable -- HBS_SLATER_RELAX was
              // deleted 2026-09-11.
              bound_i *= Real(1.0 + 1e-4);
            }
            if (apply)
              {
                const Index dual_idx = in.first_dual_var_idx + i;
                ++applied;
                if (::highs::bilevel::util::hgs_ub(in.model, dual_idx) > bound_i)
                  {
                    ::highs::bilevel::util::hgs_ub(in.model, dual_idx, bound_i);
                    ++tightened;
                  }
              }
          }
        // Certificate row (add_row): one point y_hat with margins for MANY
        // covered duals simultaneously yields the valid model row
        //   sum_i sigma_i lambda_i  <=  phi_max - dl' y_hat.
        // Individually each implied bound N/sigma_i is weaker than the CC
        // bound (already applied), but the row COUPLES the duals: node-local
        // lower bounds on some lambdas (from stationarity propagation after
        // branching) tighten the others' upper bounds through HiGHS's
        // existing row propagation -- node-local Slater tightening with no
        // per-node LPs.  Balancing: margins are capped at
        // target_i = N_max / bound_i (the margin that would reproduce the
        // individual bound at numerator budget N_max = 2 max_i N_i), the
        // objective maximizes normalized margins, and dl' y_hat >= phi_max
        // - N_max keeps the numerator in scale (the unconstrained max-margin
        // point had N ~ 2e10).
        Count row_nnz = 0;
        if (add_row && covered > 0)
          {
            Real n_max = Real(0.0);
            for (Index i = 0; i < n_duals; ++i)
              if (cc_numer[i] < inf) n_max = std::max(n_max, cc_numer[i]);
            n_max *= Real(2.0);

            // presolve at the backend's default; no wall budget (one solve)
            LpSettings cert_settings = ::highs::bilevel::util::aux_lp_settings(
              IntValue(threads), /*presolve_off=*/false);
            pin_tolerances(cert_settings);
            std::unique_ptr<LpSolverInterface> cert =
              ::highs::bilevel::util::make_aux_lp(lp_backend, cert_settings);
            if (cert)
              build_slater_cert_lp(in, *cert, n_duals, D_rows, b_dense, alpha,
                                   cc_bound, n_max, phi_max);
            ::highs::bilevel::util::AuxLpLifetimeBudget cert_budget;
            const Index csig_base = in.data.num_primal_vars;
            ++slater_lps;
            if (cert && solve_aux(*cert, cert_budget) == MIPSolverExitCode::OPTIMAL)
              {
                Real dl_yhat = Real(0.0);
                for (Count q = 0; q < in.data.dl.num_nonzeros(); ++q)
                  dl_yhat += in.data.dl.value(q) * ::highs::bilevel::util::aux_lp_x(*cert, in.data.dl.index(q));
                const Real numer = phi_max - dl_yhat;
                SparseVector cert_row;
                for (Index i = 0; i < n_duals; ++i)
                  {
                    const Real sig = ::highs::bilevel::util::aux_lp_x(*cert, csig_base + i);
                    if (sig > Real(1e-9))
                      cert_row.add_entry(in.first_dual_var_idx + i, sig);
                  }
                row_nnz = cert_row.num_nonzeros();
                if (row_nnz >= 2 && numer > Real(0.0) && numer < inf)
                  {
                    ::highs::bilevel::util::hgs_add_constr(in.model, cert_row.num_nonzeros(),
                                      cert_row.indices(), cert_row.values(),
                                      ::highs::bilevel::util::hgs_less_equal(), numer,
                                      "slater_cert_row");
                    ::highs::bilevel::util::hgs_update(in.model);
                  }
                else
                  row_nnz = 0;
              }
          }

        // Structure-specific "exists" bounds for interdiction-type duals
        // (disabled -- see below).  For a single-y-variable LL row
        // c'x + d y_j <= b, d > 0, whose dual lambda_r pairs against y_j's
        // lower-bound dual mu_lb_j, an optimal dual with
        // min(lambda_r, mu_lb_j) = 0 exists for EVERY x (the shift
        // (delta/d, delta) is stationarity-preserving and optimality-
        // neutral).  With mu_lb_j = 0, y_j's stationarity gives
        //   d lambda_r = dl_j - sum_{r' != r} D_{r',j} lambda_{r'} - mu_ub_j
        // whose interval max needs finite ubs only for NEGATIVE-coefficient
        // duals.  Sound model restriction (unlike the heuristic -I lever).
        // Skips y_j touched by equality rows (free duals); exists-bounds
        // never feed each other (no circularity).  DISABLED since
        // 2026-09-11: valid but slows the plain complementarity B&B, and its
        // intended consumer was -R, which no longer exists.
        // HBS_SLATER_EXISTS went with it.  The derivation is kept because it
        // is the expensive part and a future consumer would want it.
        // (measurements: docs/lambda_bound_tightening.md)
        Count exists_tightened = 0;
        const bool exists_enabled = false;
        if (apply && exists_enabled)
          {
            // var -> (row pos, coeff) incidence of D, and per-var dl
            std::map<Index, std::vector<std::pair<Index, Real> > > var_rows;
            for (Count q = 0; q < in.data.D.num_nonzeros(); ++q)
              var_rows[in.data.D.col(q)].push_back(
                {in.data.D.row(q) - in.data.ul_num_primal_constraints,
                 in.data.D.value(q)});
            std::map<Index, Real> dl_of;
            for (Count q = 0; q < in.data.dl.num_nonzeros(); ++q)
              dl_of[in.data.dl.index(q)] = in.data.dl.value(q);
            // var -> lb-dual offset
            std::map<Index, Index> lb_dual_of;
            {
              Index off = in.data.ll_num_primal_constraints;
              for (Index var_idx : in.data.ll_var_with_lb_idxs)
                lb_dual_of[var_idx] = off++;
            }

            for (const auto& vr : var_rows)
              {
                const Index y_j = vr.first;
                // equality rows touching y_j have free duals: no bound
                bool has_eq = false;
                for (const auto& rc : vr.second)
                  if (::highs::bilevel::util::hgs_constr_sense(in.model, in.data.ul_num_primal_constraints +
                                          rc.first) == ::highs::bilevel::util::hgs_equal())
                    has_eq = true;
                if (has_eq) continue;
                const auto lbit = lb_dual_of.find(y_j);
                if (lbit == lb_dual_of.end()) continue;  // no lb dual partner

                const Real dl_j =
                  dl_of.count(y_j) ? dl_of[y_j] : Real(0.0);
                for (const auto& rc : vr.second)
                  {
                    if (D_rows[rc.first].num_nonzeros() != 1) continue;
                    const Real d = rc.second;
                    if (d <= Real(0.0)) continue;  // v1: lb-partner pattern
                    // interval max of dl_j - sum_{r' != r} D lambda - mu_ub
                    Real ub_rhs = dl_j;
                    bool ok = true;
                    for (const auto& rc2 : vr.second)
                      {
                        if (rc2.first == rc.first) continue;
                        if (rc2.second < Real(0.0))
                          {
                            const Real u =
                              ::highs::bilevel::util::hgs_ub(in.model, in.first_dual_var_idx + rc2.first);
                            if (u >= inf) { ok = false; break; }
                            ub_rhs -= rc2.second * u;
                          }
                        // positive coefficient: lambda >= 0 contributes <= 0
                      }
                    if (!ok) continue;
                    const Real new_ub =
                      std::max(Real(0.0), ub_rhs / d) * (Real(1.0) + 1e-4);
                    const Index dual_idx = in.first_dual_var_idx + rc.first;
                    if (::highs::bilevel::util::hgs_ub(in.model, dual_idx) > new_ub)
                      {
                        ::highs::bilevel::util::hgs_ub(in.model, dual_idx, new_ub);
                        ++exists_tightened;
                      }
                  }
              }
            if (exists_tightened > 0) ::highs::bilevel::util::hgs_update(in.model);
          }

        if (apply) ::highs::bilevel::util::hgs_update(in.model);

        if (covered == 0)
          {
            std::cout << "[slater] no bound: no dual admits a robust "
                      << "positive margin\n";
            return inf;
          }
        const Real slater_secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - slater_t0).count();
        std::cout << "[slater] phi_max=" << phi_max << " covered=" << covered
                  << "/" << n_duals << " bounds in [" << best_bound << ", "
                  << worst_bound << "]"
                  << (apply ? " tightened=" + std::to_string(tightened) +
                                "/" + std::to_string(applied)
                            : std::string(" (report only)"))
                  << (add_row ? " cert-row nnz=" + std::to_string(row_nnz)
                              : std::string(""))
                  << (exists_tightened
                        ? " exists-bounds=" + std::to_string(exists_tightened)
                        : std::string(""))
                  << " (" << screen_lps << " screen + "
                  << (slater_lps - screen_lps) << " aux LPs, " << slater_secs
                  << "s: alpha " << t_alpha << "s, screen " << t_screen
                  << "s, cc "
                  << std::chrono::duration<Real>(
                       std::chrono::steady_clock::now() - t_cc0).count()
                  << "s)\n";
        return worst_bound;
      }

}  // namespace highs::bilevel::core::slater
