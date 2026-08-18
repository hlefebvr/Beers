// -----------------------------------------------------------------------------
/// @file
/// @brief  Follower-response ("bilevel greedy") primal heuristic for LP-LP
///         bilevel problems.
///
///         Engine (fully general): for a fixed leader x it solves the genuine
///         follower LP (min d_l^T y over the LL rows), giving the follower's
///         rational response y(x); the pair (x, y(x)) is bilevel feasible and
///         the follower LP duals complete the KKT-space point for injection.
///
///         Search:
///          * completion -- evaluate the follower response at a supplied
///            leader point (the relaxation/node point); works for any leader.
///          * bound-move greedy -- for bounded leader variables, refine by
///            repeatedly moving the single leader variable (to a bound) that
///            most improves the upper-level objective while staying UL
///            feasible.  Keyed off finite variable *bounds*, NOT declared
///            integrality: these are LP-LP problems whose leader variables are
///            continuous and only 0/1 at solutions by structure (interdiction
///            y in [0,1]).  Interdiction is the special case: continuous
///            [0,1] leaders + a budget row that enforces itself through the
///            UL-feasibility check.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_BILEVEL_GREEDY_CCT
#define HIGHS_BILEVEL_BILEVEL_GREEDY_CCT 1

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include <Highs.h>

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/data/solver_parameters.hpp>
#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/ll_row_view.hpp>

namespace highs::bilevel
{
  namespace core
  {
    namespace greedy
    {
      template<class TInstanceData>
      class BilevelGreedy
      {
      public:
        using Real     = double;
        using Index    = int;
        using Count    = int;
        using IntValue = int;

        BilevelGreedy(const Highs& src,
                       const TInstanceData& data)
          : data_(data)
        {
          ok_ = detect(src);
          if (ok_)
            build_follower(src);
        }

        // usable on any LP-LP bilevel (needs a lower level to respond to)
        bool ok() const { return ok_; }

        // From a leader point `leader0` (values over the UL columns -- e.g. the
        // relaxation/node point, or all zero at the root): complete it to the
        // follower's response, then, if the leader has binary variables, refine
        // by greedy flips.  Returns true and fills best_primal()/best_duals()/
        // best_obj() if a bilevel feasible point strictly better than
        // `incumbent` was found.
        // `target`: an objective value at or below which the point is already
        // as good as the root bound can certify, so there is nothing left to
        // search for.  Without it greedy expands to fill whatever budget it
        // is handed -- on ex9_0_100 the completion produced the optimum (81 =
        // the root bound) in ~12s and the bound-move sweep then burned the
        // remaining 25s of a 37.6s pool without improving it.  Pass -inf (the
        // default) to search the whole budget.
        bool
        run(const std::vector<Real>& leader0, Real incumbent, Real time_cap,
            const std::atomic<bool>* cancel = nullptr,
            Real target = -std::numeric_limits<Real>::infinity())
        {
          if (!ok_) return false;
          target_ = target;
          const auto t0 = std::chrono::steady_clock::now();
          const bool dbg = ::highs::bilevel::util::hbs_env_on("HBS_GREEDY_DEBUG", false);

          // Two seeds: the supplied leader point (relaxation/node completion --
          // the general primitive), and the all-lb corner (no interdiction --
          // the proven start from which bound moves ADD interdictions one at a
          // time; the relaxation point is often budget-saturated and single
          // moves cannot escape it).
          std::vector<Real> seed_relax(data_.ul_num_primal_vars, Real(0));
          std::vector<Real> seed_lb(data_.ul_num_primal_vars, Real(0));
          for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
            {
              Real val = (v < Index(leader0.size())) ? leader0[v] : Real(0);
              if (is_integer_[v]) val = std::round(val);
              seed_relax[v] = std::min(ub_[v], std::max(lb_[v], val));
              // A free leader column has no "all-lb corner": pinning it to
              // -inf is not an unlucky seed, it is a malformed model.
              // solve_follower sets lb = ub = seed, and HiGHS rejects
              // `upper <= -infinite_bound` with kError, which hgs_check turns
              // into a throw -- unwinding out of run() and taking the SECOND
              // (finite, clamped) seed with it.  On satellites2-40_0_100 that
              // discarded a completion that could not have failed: 961 free
              // leader columns, 0 upper-level constraints.  detect() already
              // applies exactly this finiteness test when it builds cand_;
              // fall back to the relaxation value where the corner does not
              // exist.
              seed_lb[v] = (lb_[v] > -Real(1e29)) ? lb_[v] : seed_relax[v];
            }

          Real best_F = Real(1e300);
          std::vector<Real> best_leader, best_foll;
          bool have_feasible = false;
          const std::vector<Real>* seeds[] = {&seed_lb, &seed_relax};
          const int n_seeds = int(sizeof(seeds) / sizeof(seeds[0]));
          for (int si = 0; si < n_seeds; ++si)
            {
              const std::vector<Real>* seed = seeds[si];
              std::vector<Real> l, f;
              Real F;
              if (cancel && cancel->load(std::memory_order_relaxed)) break;
              const Real left = time_cap - std::chrono::duration<Real>(
                std::chrono::steady_clock::now() - t0).count();
              if (left <= Real(0)) break;
              // Split what is left evenly over the seeds still to try, rather
              // than letting the first one spend everything.  seed_lb runs
              // first and can be a dead end -- on satellites2-40_0_100 its
              // follower LP is INFEASIBLE at every leader the sweep reaches,
              // and an unsplit budget let it burn the whole cap rejecting
              // leaders so seed_relax, the completion that the zero-UL-row
              // structure guarantees, was never attempted at all.
              const Real remaining = left / Real(n_seeds - si);
              if (search_from(*seed, l, f, F, remaining, dbg, cancel) &&
                  F < best_F)
                {
                  best_F = F;
                  best_leader = l;
                  best_foll = f;
                  have_feasible = true;
                }
              if (have_feasible && best_F <= target_)
                break;
            }

          if (dbg)
            std::cout << "[greedy-dbg] overall best_F=" << best_F
                      << " have_feasible=" << have_feasible
                      << " incumbent=" << incumbent << "\n";
          if (!have_feasible) return false;
          if (!(best_F < incumbent - Real(1e-6) * std::max(Real(1),
                                                          std::fabs(incumbent))))
            return false;

          best_obj_ = best_F;
          best_primal_.assign(data_.num_primal_vars, Real(0));
          for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
            best_primal_[v] = best_leader[v];
          for (Index j = 0; j < data_.ll_num_primal_vars; ++j)
            best_primal_[data_.ul_num_primal_vars + j] = best_foll[j];

          // The dual re-solve must come back clean: on a failed or infeasible
          // re-solve getSolution() would hold the LAST sweep candidate's LP,
          // and the packaged duals would be inconsistent with best_primal_.
          // Better no candidate than one that wastes the single injection.
          // A candidate without duals is unusable, so the dual re-solve gets
          // at least a second even when the sweep spent the cap -- it is one
          // warm re-solve at a leader point already solved during the search,
          // so the bounded overrun is far cheaper than discarding the point.
          const Real dual_secs = std::max(Real(1),
            time_cap - std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - t0).count());
          if (!extract_duals(best_leader, dual_secs)) return false;
          return true;
        }

        const std::vector<Real>& best_primal() const { return best_primal_; }
        const std::vector<Real>& best_duals()  const { return best_duals_; }
        Real best_obj() const { return best_obj_; }

      private:
        // Usable whenever there is a lower level to respond to.  Records the
        // finitely-bounded leader columns (candidates for the bound-move
        // refinement) -- keyed off bounds, not declared integrality, since
        // LP-LP leaders are continuous.
        bool
        detect(const Highs& src)
        {
          if (data_.ll_num_primal_constraints == 0) return false;
          if (data_.dl.num_nonzeros() == 0) return false;
          is_integer_.assign(data_.ul_num_primal_vars, false);
          lb_.assign(data_.ul_num_primal_vars, Real(0));
          ub_.assign(data_.ul_num_primal_vars, Real(0));
          for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
            {
              lb_[v] = ::highs::bilevel::util::hgs_lb(src, v);
              ub_[v] = ::highs::bilevel::util::hgs_ub(src, v);
              const char t = ::highs::bilevel::util::hgs_vtype(src, v);
              is_integer_[v] = (t == ::highs::bilevel::util::hgs_binary()) || (t == ::highs::bilevel::util::hgs_integer());
              if (lb_[v] > -Real(1e29) && ub_[v] < Real(1e29) &&
                  ub_[v] > lb_[v] + Real(1e-9))
                cand_.push_back(v);
            }
          return true;
        }

        // Completion + bound-move greedy from one leader seed.  Fills the
        // best (leader, follower, F) reached and returns whether any UL
        // feasible point was found.
        bool
        search_from(const std::vector<Real>& seed, std::vector<Real>& out_l,
                      std::vector<Real>& out_f, Real& out_F, Real time_cap,
                      bool dbg, const std::atomic<bool>* cancel = nullptr)
        {
          const auto t0 = std::chrono::steady_clock::now();
          const Real eps = Real(1e-9);
          std::vector<Real> leader = seed;
          const auto budget_left = [&] {
            return time_cap - std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - t0).count();
          };

          std::vector<Real> foll;
          Real cur_F;
          bool feas = false;
          const FollowerStatus seed_st =
            solve_follower(leader, foll, cur_F, feas, budget_left());
          if (seed_st == FollowerStatus::ABORT)
            return false;
          // A LEADER_REJECTED seed (follower infeasible/unbounded at this x)
          // is not a dead end for the SEARCH: the bound-move sweep below
          // explores other leaders, and one of them may admit a follower
          // optimum.  Only leave `feas` false so the seed itself is never
          // recorded as a solution.
          if (seed_st != FollowerStatus::OK)
            feas = false;

          Real best_F = feas ? cur_F : Real(1e300);
          out_l = leader;
          out_f = foll;
          bool have_feasible = feas;
          if (have_feasible && best_F <= target_)
            {
              out_F = best_F;
              return true;
            }
          if (dbg)
            {
              Real lsum = Real(0);
              for (Real v : leader) lsum += v;
              std::cout << "[greedy-dbg] seed_sum=" << lsum
                        << " completion F=" << cur_F << " feas=" << feas
                        << " cand=" << cand_.size() << "\n";
            }

          bool improved = true;
          // hoisted out of the candidate sweep: solve_follower assigns into
          // it, so one buffer serves every candidate instead of a fresh
          // allocation per follower LP
          std::vector<Real> f;
          while (improved && !cand_.empty())
            {
              improved = false;
              if (std::chrono::duration<Real>(
                    std::chrono::steady_clock::now() - t0).count() > time_cap)
                break;

              Real move_F = best_F;
              Index move_c = Index(-1);
              Real move_val = Real(0);
              std::vector<Real> move_foll;
              // Deadline/cancel are checked per candidate, not just per outer
              // sweep: one sweep is O(|cand_|) follower LP solves, so a coarse
              // top-of-loop check overruns the cap by a whole sweep (eil33: a
              // 9s cap ran 114s). Break as soon as the budget or an external
              // cancel trips; any move already found this sweep is still
              // applied below.
              bool timed_out = false;
              for (Index c : cand_)
                {
                  if ((cancel && cancel->load(std::memory_order_relaxed)) ||
                      std::chrono::duration<Real>(
                        std::chrono::steady_clock::now() - t0).count() >
                          time_cap)
                    {
                      timed_out = true;
                      break;
                    }
                  const Real orig = leader[c];
                  for (Real target : {lb_[c], ub_[c]})
                    {
                      if (std::fabs(orig - target) < Real(1e-9)) continue;
                      leader[c] = target;
                      Real F;
                      // Without a feasible incumbent, accept the FIRST feasible
                      // candidate (move_c still unset) and from then on require
                      // strict improvement over it -- otherwise every feasible
                      // candidate would overwrite the move and the sweep would
                      // keep the last one found, not the best.
                      const FollowerStatus st =
                        solve_follower(leader, f, F, feas, budget_left());
                      if (st == FollowerStatus::ABORT)
                        {
                          timed_out = true;
                          break;
                        }
                      if (st == FollowerStatus::OK && feas &&
                          ((!have_feasible && move_c == Index(-1)) ||
                           F < move_F - eps))
                        {
                          move_F = F;
                          move_c = c;
                          move_val = target;
                          move_foll = f;
                        }
                    }
                  leader[c] = orig;
                  if (timed_out) break;
                }
              if (move_c == Index(-1))
                {
                  if (timed_out) break;
                  continue;
                }
              leader[move_c] = move_val;
              best_F = move_F;
              out_l = leader;
              out_f = move_foll;
              have_feasible = true;
              improved = true;
              if (best_F <= target_)
                break;
              if (dbg)
                std::cout << "[greedy-dbg]  move var=" << move_c << " -> "
                          << move_val << "  F=" << best_F << "\n";
              if (timed_out) break;
            }
          out_F = best_F;
          return have_feasible;
        }

        // follower LP over the LL rows only, with the leader kept as fixed
        // columns (C-coefficients act as constants once the bounds pin them)
        void
        build_follower(const Highs& src)
        {
          foll_.reset(new Highs()); ::highs::bilevel::util::hgs_init(*foll_);
          ::highs::bilevel::util::hgs_param(*foll_, highs::bilevel::util::SolverIntParam::OUTPUT_FLAG,
                        IntValue(0), false);
          ::highs::bilevel::util::hgs_param(*foll_, highs::bilevel::util::SolverIntParam::PRESOLVE,
                        IntValue(0), false);
          // single-threaded: greedy may run concurrently with PADM's root
          // portfolio, so keep its tiny LP off the shared work-stealing pool
          ::highs::bilevel::util::hgs_param(*foll_, highs::bilevel::util::SolverIntParam::NUM_THREADS,
                        IntValue(1), false);

          // d_l is stored in MAX convention (the follower maximizes d_l^T y,
          // as strategy_cuts documents); HiGHS minimizes, so negate.
          std::vector<Real> obj(data_.num_primal_vars, Real(0));
          for (Count p = 0; p < data_.dl.num_nonzeros(); ++p)
            if (data_.dl.index(p) < data_.num_primal_vars)
              obj[data_.dl.index(p)] = -data_.dl.value(p);

          for (Index v = 0; v < data_.num_primal_vars; ++v)
            ::highs::bilevel::util::hgs_add_var(*foll_, ::highs::bilevel::util::hgs_lb(src, v), ::highs::bilevel::util::hgs_ub(src, v), obj[v], ::highs::bilevel::util::hgs_continuous());
          ::highs::bilevel::util::hgs_update(*foll_);

          const Index ul_rows = data_.ul_num_primal_constraints;
          // per-row D/C entries + dense rhs via the shared LL row view
          const ::highs::bilevel::util::LLRowView view =
            ::highs::bilevel::util::build_ll_row_view(data_);
          for (Index r = 0; r < data_.ll_num_primal_constraints; ++r)
            {
              std::vector<int> idxs;
              std::vector<double> vals;
              for (const auto& e : view.D[r])
                {
                  idxs.push_back(e.first);
                  vals.push_back(e.second);
                }
              for (const auto& e : view.C[r])
                {
                  idxs.push_back(e.first);
                  vals.push_back(e.second);
                }
              ::highs::bilevel::util::hgs_add_constr(*foll_, Count(idxs.size()), idxs, vals,
                                ::highs::bilevel::util::hgs_constr_sense(src, ul_rows + r), view.rhs[r],
                                "llr_" + std::to_string(r));
            }
          ::highs::bilevel::util::hgs_update(*foll_);

          // UL rows (all matrices are global-indexed) for the bilevel
          // feasibility test of a completed point
          ul_rows_.resize(ul_rows);
          for (Index r = 0; r < ul_rows; ++r)
            ul_rows_[r].sense = ::highs::bilevel::util::hgs_constr_sense(src, r);
          for (Count p = 0; p < data_.a.num_nonzeros(); ++p)
            if (data_.a.index(p) < ul_rows)
              ul_rows_[data_.a.index(p)].rhs = data_.a.value(p);
          for (Count p = 0; p < data_.A.num_nonzeros(); ++p)
            if (data_.A.row(p) < ul_rows)
              ul_rows_[data_.A.row(p)].terms.push_back(
                {data_.A.col(p), data_.A.value(p)});
          for (Count p = 0; p < data_.B.num_nonzeros(); ++p)
            if (data_.B.row(p) < ul_rows)
              ul_rows_[data_.B.row(p)].terms.push_back(
                {data_.B.col(p), data_.B.value(p)});   // global-indexed

          ul_obj_.assign(data_.num_primal_vars, Real(0));
          for (Count p = 0; p < data_.cu.num_nonzeros(); ++p)
            if (data_.cu.index(p) < data_.num_primal_vars)
              ul_obj_[data_.cu.index(p)] += data_.cu.value(p);
          for (Count p = 0; p < data_.du.num_nonzeros(); ++p)
            if (data_.du.index(p) < data_.num_primal_vars)
              ul_obj_[data_.du.index(p)] += data_.du.value(p);
        }

        // Outcome of one follower solve.  Three cases, not two: a rejected
        // LEADER must not be confused with an exhausted BUDGET.
        enum class FollowerStatus { OK, LEADER_REJECTED, ABORT };

        FollowerStatus
        solve_follower(const std::vector<Real>& leader,
                         std::vector<Real>& foll_out, Real& F_out, bool& feas,
                         Real time_limit)
        {
          // The caller's cap used to bound only the SWEEP: it was polled
          // between candidate moves while each individual solve ran
          // unbounded.  On the largest models that let greedy run past the
          // whole solver time limit (measured: neos-5049753-cuanza and
          // neos-5104907-jarama at -t 300 were still inside greedy when the
          // harness killed them at 400s; ex10_0_100 took 33.99s against a
          // 15s cap; on ex9_0_100 the two completions cost ~12.3s whatever
          // the cap was set to).  Every solve now carries the remaining
          // budget.
          //
          // The floor mirrors PadmReformulation::solve_1st: HiGHS aborts at
          // iteration 0 with model status kNotset for a ~0 limit, which
          // surfaces as kError and throws.  Declining to solve is the
          // honest answer when we have no time to give.
          if (!(time_limit > Real(1e-4)))
            return FollowerStatus::ABORT;
          for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
            {
              ::highs::bilevel::util::hgs_lb(*foll_, v, leader[v]);
              ::highs::bilevel::util::hgs_ub(*foll_, v, leader[v]);
            }
          ::highs::bilevel::util::hgs_param(*foll_,
            ::highs::bilevel::util::SolverRealParam::TIME_LIMIT,
            Real(time_limit), false);
          ::highs::bilevel::util::hgs_update(*foll_);
          ::highs::bilevel::util::hgs_optimize(*foll_);
          const MIPSolverExitCode st =
            ::highs::bilevel::util::hgs_status(*foll_);
          if (st != MIPSolverExitCode::OPTIMAL)
            {
              if (::highs::bilevel::util::hbs_env_on("HBS_GREEDY_DEBUG", false))
                std::cerr << "[greedy-dbg] follower status "
                          << unsigned(st) << " at this leader\n";
              // An INFEASIBLE or UNBOUNDED follower is a statement about
              // THIS leader, not about the search: with no follower optimum
              // the pair (x, y(x)) does not exist, so x cannot be bilevel
              // feasible and the search must move to a different leader.
              // Collapsing that into the same failure as "out of time" made
              // one rejected leader abort the whole seed -- and, since the
              // all-lb seed is tried first, abort the run before the
              // relaxation seed was ever attempted (satellites2-40_0_100).
              switch (st)
                {
                case MIPSolverExitCode::INFEASIBLE:
                case MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED:
                case MIPSolverExitCode::UNBOUNDED:
                case MIPSolverExitCode::CUTOFF:
                  return FollowerStatus::LEADER_REJECTED;
                default:
                  // TIME_LIMIT, NUMERIC, OUT_OF_MEMORY, ...: a statement
                  // about US, not about the leader.  Stop.
                  return FollowerStatus::ABORT;
                }
            }

          foll_out.assign(data_.ll_num_primal_vars, Real(0));
          for (Index j = 0; j < data_.ll_num_primal_vars; ++j)
            foll_out[j] = ::highs::bilevel::util::hgs_x(*foll_, data_.ul_num_primal_vars + j);

          F_out = Real(0);
          for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
            F_out += ul_obj_[v] * leader[v];
          for (Index j = 0; j < data_.ll_num_primal_vars; ++j)
            F_out += ul_obj_[data_.ul_num_primal_vars + j] * foll_out[j];

          feas = true;
          for (const auto& row : ul_rows_)
            {
              Real lhs = Real(0);
              for (const auto& t : row.terms)
                lhs += t.second * ((t.first < data_.ul_num_primal_vars)
                                     ? leader[t.first]
                                     : foll_out[t.first
                                                - data_.ul_num_primal_vars]);
              const Real slack = lhs - row.rhs;
              if ((row.sense == '<' && slack > Real(1e-6)) ||
                  (row.sense == '>' && slack < -Real(1e-6)) ||
                  (row.sense == '=' && std::fabs(slack) > Real(1e-6)))
                {
                  feas = false;
                  break;
                }
            }
          return FollowerStatus::OK;
        }

        // follower LP duals for the best leader, in KKT injection order:
        // [ ll-row duals | ll-lb-bound duals | ll-ub-bound duals ]
        // Returns false when the re-solve does not come back feasible.
        bool
        extract_duals(const std::vector<Real>& leader, Real time_limit)
        {
          std::vector<Real> f;
          Real F;
          bool feas;
          if (solve_follower(leader, f, F, feas, time_limit)
                != FollowerStatus::OK || !feas)
            return false;

          const HighsSolution& sol = (*foll_).getSolution();
          const Index n_duals = data_.ll_num_primal_constraints
            + data_.ll_num_var_with_lb + data_.ll_num_var_with_ub;
          best_duals_.assign(n_duals, Real(0));

          // Model stationarity is  D^T lambda - lambda_lb + lambda_ub = d_l
          // with lambda >= 0 for <= rows.  The follower LP min (-d_l)^T y has
          // HiGHS KKT  -d_l = D^T y_H + z_H, so lambda = -y_H (row duals
          // negated) and lambda_lb = max(0, z_H), lambda_ub = max(0, -z_H).
          for (Index r = 0; r < data_.ll_num_primal_constraints; ++r)
            if (r < Index(sol.row_dual.size()))
              best_duals_[r] = -Real(sol.row_dual[r]);

          Index off = data_.ll_num_primal_constraints;
          for (Index p = 0; p < data_.ll_num_var_with_lb; ++p)
            {
              const Index v = data_.ll_var_with_lb_idxs[p];
              const Real rc = (v < Index(sol.col_dual.size()))
                ? Real(sol.col_dual[v]) : Real(0);
              best_duals_[off + p] = std::max(Real(0), rc);
            }
          off += data_.ll_num_var_with_lb;
          for (Index p = 0; p < data_.ll_num_var_with_ub; ++p)
            {
              const Index v = data_.ll_var_with_ub_idxs[p];
              const Real rc = (v < Index(sol.col_dual.size()))
                ? Real(sol.col_dual[v]) : Real(0);
              best_duals_[off + p] = std::max(Real(0), -rc);
            }
          return true;
        }

        struct ULRow
        {
          char sense = '<';
          Real rhs = Real(0);
          std::vector<std::pair<Index, Real>> terms;   // global col, coeff
        };

        const TInstanceData& data_;
        bool ok_ = false;
        std::vector<Index> cand_;               // finitely-bounded leader cols
        std::vector<bool>  is_integer_;         // per UL column (declared)
        std::vector<Real>  lb_, ub_;           // UL column bounds
        std::unique_ptr<Highs> foll_;
        std::vector<ULRow> ul_rows_;
        std::vector<Real> ul_obj_;

        Real target_ = -std::numeric_limits<Real>::infinity();
        std::vector<Real> best_primal_;
        std::vector<Real> best_duals_;
        Real best_obj_ = Real(0);
      };

    } // namespace greedy
  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_BILEVEL_GREEDY_CCT
