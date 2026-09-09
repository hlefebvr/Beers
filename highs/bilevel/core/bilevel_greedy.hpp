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
#include <cstdlib>
#include <memory>
#include <string>
#include <utility>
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

        // ONE C1.d commit, in the ONE shape both bound sides share: a follower
        // bound whose mu column the KKT model pinned to 0, so that the model
        // owns exactly ONE dual representative and greedy has to hand back that
        // one rather than an equivalent it no longer has a column for.
        //
        //   `dual`  position in the injection-order dual vector
        //           [ ll-row lambda | ll-lb mu | ll-ub mu ] -- i.e. the pinned
        //           multiplier.  Which BLOCK it lands in is the side; nothing
        //           downstream needs to name the side again.
        //   `col`   GLOBAL follower column the dominated bound belongs to.
        //   `row`   LOCAL witness LL row that keeps the representative.
        //
        // extract_duals() aggregates every entry the same way,
        // lambda_row += mu_dual/|a| and mu_dual := 0, leaving the LP itself
        // alone.  The derivation, per side, is there.
        struct DomShift { Index dual; Index col; Index row; };

        // Pass empty to keep greedy's duals verbatim.  A variable whose BOTH
        // bounds are dominated contributes TWO entries -- that takes two
        // different witness rows, since a witness is a singleton in y and the
        // sign of its coefficient decides which side it can serve.
        BilevelGreedy(const Highs& src,
                       const TInstanceData& data,
                       const std::vector<DomShift>& dom_shift
                         = std::vector<DomShift>())
          : data_(data)
        {
          if (::highs::bilevel::util::hbs_env_on("HBS_GREEDY_DOMBOUND_SHIFT",
                                                 true))
            dom_shift_ = dom_shift;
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
        // The two halves of this heuristic have very different economics, so
        // the caller can run them separately.
        //
        //   COMPLETION  the follower's response at a given leader: ONE LP per
        //               seed.  This is what earns the wins on large
        //               pure-continuous models, where it often lands on the
        //               root bound outright (ex9_0_100, sing44_0_100,
        //               atlanta-ip_0_100 -- all pricing-insensitive, i.e. the
        //               sweep contributes nothing there).
        //   SWEEP       the bound-move hill climb, 2*|cand_| follower LPs per
        //               committed move even priced.  This is the interdiction
        //               algorithm, and on that family it costs 1.3-2.0s to
        //               produce a point PADM beats in 0.006-0.016s.
        //   FULL        both, back to back (the original behaviour).
        //
        // Measured over the 61 curated instances that regressed in the 1-10s
        // band: after pricing, the residual regression was 24.9s against
        // 23.1s of greedy wall clock -- i.e. essentially all of it was greedy
        // running at all, which no amount of making the sweep cheaper can
        // recover.  Splitting lets the completion run always and the sweep
        // run only when PADM came back empty.
        enum class Phase { COMPLETION, SWEEP, FULL };

        bool
        run(const std::vector<Real>& leader0, Real incumbent, Real time_cap,
            const std::atomic<bool>* cancel = nullptr,
            Real target = -std::numeric_limits<Real>::infinity(),
            Phase phase = Phase::FULL)
        {
          if (!ok_) return false;
          target_ = target;
          phase_ = phase;
          price_k_ = Count(8);
          if (const char* pk = std::getenv("HBS_GREEDY_PRICE_K"))
            price_k_ = Count(std::atoi(pk));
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
          // SWEEP resumes from where the completion phase left off: one seed,
          // the best leader it reached.  search_from re-solves the follower
          // there (a warm re-solve) to restore the basis and reduced costs
          // before climbing.
          std::vector<Real> resume_seed;
          if (phase_ == Phase::SWEEP)
            {
              if (resume_leader_.empty()) return false;
              resume_seed = resume_leader_;
            }
          const std::vector<Real>* full_seeds[] = {&seed_lb, &seed_relax};
          const std::vector<Real>* sweep_seeds[] = {&resume_seed};
          const std::vector<Real>* const* seeds =
            (phase_ == Phase::SWEEP) ? sweep_seeds : full_seeds;
          const int n_seeds = (phase_ == Phase::SWEEP) ? 1 : 2;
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
          // Hand the reached point to a later SWEEP phase even when it is not
          // reported as a candidate here.
          if (phase_ != Phase::SWEEP)
            resume_leader_ = best_leader;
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
          // extract_duals RE-SOLVES the follower at best_leader and reads the
          // duals off THAT solve, while best_foll came from an earlier one.
          // On a degenerate follower the warm re-solve can land on a
          // DIFFERENT optimal vertex, and packaging best_foll's y with that
          // vertex's lambda breaks complementarity on a candidate that is
          // otherwise fine.  Ship the certifying solve's own y instead, so
          // primal and dual come from ONE vertex; F is recomputed with it,
          // and the improvement test is re-applied to the point we are
          // actually shipping rather than to the one we measured.
          std::vector<Real> cert_foll;
          Real cert_F = Real(0);
          if (!extract_duals(best_leader, dual_secs, cert_foll, cert_F))
            return false;
          const bool vertex_moved =
            cert_foll.size() != best_foll.size()
            || [&]{ for (size_t j = 0; j < cert_foll.size(); ++j)
                      if (std::fabs(cert_foll[j] - best_foll[j]) > Real(1e-9))
                        return true;
                    return false; }();
          if (vertex_moved && dbg)
            std::cerr << "[greedy-dbg] certifying re-solve landed on a "
                         "different follower vertex: F " << best_F
                      << " -> " << cert_F << "\n";
          for (Index j = 0; j < data_.ll_num_primal_vars; ++j)
            best_primal_[data_.ul_num_primal_vars + j] = cert_foll[j];
          best_obj_ = cert_F;
          if (!(cert_F < incumbent - Real(1e-6) * std::max(Real(1),
                                                           std::fabs(incumbent))))
            return false;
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

          // COMPLETION stops here: the follower's response at this leader is
          // the whole product of the phase.
          if (phase_ == Phase::COMPLETION)
            {
              out_F = best_F;
              return have_feasible;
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
              // Candidate set for this round: priced down to the most
              // promising price_k_ moves, or every move when pricing is off
              // (HBS_GREEDY_PRICE_K=0 restores the exhaustive sweep).
              // Pricing ranks by estimated IMPROVEMENT, which presupposes
              // there is something to improve.  Before the first feasible
              // point the objective is feasibility, and a top-k improvement
              // filter prunes exactly the exploration that search needs:
              // measured on co-100_0_100, whose completion leader is rejected
              // so the sweep must find any feasible leader at all -- priced,
              // greedy returned NO point where the exhaustive sweep returned
              // 919013.7732.  Search exhaustively until a point exists.
              moves_.clear();
              if (price_k_ > Count(0) && have_feasible && !rc_.empty())
                price_moves(leader, moves_, price_k_);
              else
                for (Index c : cand_)
                  for (Real target : {lb_[c], ub_[c]})
                    if (std::fabs(leader[c] - target) >= Real(1e-9))
                      moves_.push_back({c, target});

              for (const auto& mv : moves_)
                {
                  if ((cancel && cancel->load(std::memory_order_relaxed)) ||
                      std::chrono::duration<Real>(
                        std::chrono::steady_clock::now() - t0).count() >
                          time_cap)
                    {
                      timed_out = true;
                      break;
                    }
                  const Index c = mv.first;
                  const Real orig = leader[c];
                  leader[c] = mv.second;
                  Real F;
                  // Without a feasible incumbent, accept the FIRST feasible
                  // candidate (move_c still unset) and from then on require
                  // strict improvement over it -- otherwise every feasible
                  // candidate would overwrite the move and the round would
                  // keep the last one found, not the best.
                  const FollowerStatus st =
                    solve_follower(leader, f, F, feas, budget_left());
                  leader[c] = orig;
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
                      move_val = mv.second;
                      move_foll = f;
                    }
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
              // Pricing is a first-order model taken AT the current point, so
              // it must be rebuilt once the point moves.  One extra solve per
              // committed move, against the 2*|cand_| it replaces.
              if (price_k_ > Count(0))
                {
                  Real refresh_F;
                  bool refresh_feas;
                  if (solve_follower(leader, f, refresh_F, refresh_feas,
                                     budget_left()) != FollowerStatus::OK)
                    break;
                  capture_pricing();
                }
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

          // Follower columns verbatim from the KKT model.  NEITHER C1.d side
          // touches this LP: the dominated bounds stay in, and extract_duals()
          // moves the DUALS onto the representative the model kept.  See the
          // derivation there, and the note on the released variant it replaced.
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

          // Resolve the C1.d shifts against the same row view the LP was built
          // from, so the coefficient used by extract_duals is the one this LP
          // actually carries rather than a second lookup that could drift.  A
          // witness row is a SINGLETON in y, so `a` is unique.
          //
          // ONE LOOP, BOTH SIDES.  The only thing the side decides here is the
          // SIGN `a` must have -- a '<='-normalised witness row bounds y_j from
          // above iff a > 0 and from below iff a < 0 -- and that sign is
          // exactly what makes mu/|a| the shift on both sides.  Checking it
          // rather than assuming it is what keeps the unified loop honest: an
          // entry whose sign disagrees with its block would be a hand-over bug,
          // and applying mu/|a| to it would move lambda the wrong way.  Dropped
          // along with any entry out of range or with a numerically zero `a`
          // (the shift would divide by it, and such a row cannot carry the
          // multiplier anyway).
          {
            const Index lb_end =
              data_.ll_num_primal_constraints + data_.ll_num_var_with_lb;
            const Index ub_end = lb_end + data_.ll_num_var_with_ub;
            std::vector<Shift> resolved;
            resolved.reserve(dom_shift_.size());
            for (const DomShift& e : dom_shift_)
              {
                if (e.dual < data_.ll_num_primal_constraints ||
                    e.dual >= ub_end) continue;
                if (e.row < 0 || e.row >= data_.ll_num_primal_constraints)
                  continue;
                Real a = Real(0);
                for (const auto& d : view.D[e.row])
                  if (d.first == e.col) { a = d.second; break; }
                const bool is_lb = e.dual < lb_end;
                if (!(std::fabs(a) > Real(1e-12))) continue;
                if (is_lb ? !(a < Real(0)) : !(a > Real(0))) continue;
                resolved.push_back({e.dual, e.row, Real(1) / std::fabs(a)});
              }
            dom_shift_resolved_.swap(resolved);
          }
          if (!dom_shift_.empty() &&
              ::highs::bilevel::util::hbs_env_on("HBS_GREEDY_DEBUG", false))
            std::cout << "[greedy-dbg] C1.d: " << dom_shift_resolved_.size()
                      << " of " << dom_shift_.size()
                      << " dual aggregation(s) armed\n";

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

          // Move pricing (see price_moves): the reduced cost of a pinned
          // leader column is exactly d(follower objective)/dx_c, so it prices
          // a candidate move for free.  What we actually rank by is the
          // change in the UPPER objective F = cu^T x + du^T y, whose y-part
          // needs dy/dx_c -- not available from duals.  It IS available
          // whenever du (over follower columns) is proportional to the
          // follower's own objective -d_l, because then du^T dy = rho * dz.
          // That is the interdiction case (the leader maximizes exactly what
          // the follower minimizes), where pricing becomes first-order exact.
          // Detect the factor once; leave it undefined otherwise and fall
          // back to ranking by raw sensitivity.
          {
            std::vector<Real> foll_obj(data_.ll_num_primal_vars, Real(0));
            for (Count p = 0; p < data_.dl.num_nonzeros(); ++p)
              {
                const Index v = data_.dl.index(p);
                if (v >= data_.ul_num_primal_vars && v < data_.num_primal_vars)
                  foll_obj[v - data_.ul_num_primal_vars] = -data_.dl.value(p);
              }
            ul_ll_proportional_ = false;
            ul_ll_ratio_ = Real(0);
            bool have_ratio = false, consistent = true;
            for (Index j = 0; j < data_.ll_num_primal_vars && consistent; ++j)
              {
                const Real a = ul_obj_[data_.ul_num_primal_vars + j];
                const Real b = foll_obj[j];
                if (std::fabs(b) <= Real(1e-12))
                  { consistent = std::fabs(a) <= Real(1e-12); continue; }
                const Real r = a / b;
                if (!have_ratio) { ul_ll_ratio_ = r; have_ratio = true; }
                else if (std::fabs(r - ul_ll_ratio_)
                           > Real(1e-9) * std::max(Real(1), std::fabs(ul_ll_ratio_)))
                  consistent = false;
              }
            ul_ll_proportional_ = have_ratio && consistent;
            if (!ul_ll_proportional_) ul_ll_ratio_ = Real(0);
          }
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

        // Reduced costs of the PINNED leader columns at the current follower
        // optimum.  For a column fixed at a bound the reduced cost is
        // obj_c - sum_r pi_r a_rc, and leader columns carry no follower
        // objective coefficient, so rc_c = -sum_r pi_r C_rc = dz/dx_c
        // exactly: the first-order change in the follower's optimal value per
        // unit of x_c.  HiGHS hands it over in col_dual, so this costs a copy
        // and no solve.
        void
        capture_pricing()
        {
          const HighsSolution& sol = (*foll_).getSolution();
          rc_.assign(data_.ul_num_primal_vars, Real(0));
          for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
            if (v < Index(sol.col_dual.size()))
              rc_[v] = Real(sol.col_dual[v]);
        }

        // Rank the single-variable moves without solving for them.
        //
        // The sweep's cost is 2*|cand_| follower LPs per COMMITTED move --
        // every candidate is scored by actually re-solving.  Measured at
        // -j 1: 40 leader columns cost 0.07s, 100 cost 0.26-0.70s, while the
        // PADM run those instances also pay for finishes in 0.002-0.004s.
        // The per-LP cost is already near the floor (persistent model, only
        // bounds change, presolve off, warm basis), so the only thing left to
        // cut is the COUNT.
        //
        // est(c -> target) = ul_obj_c * dx            [exact, direct term]
        //                  + rho * rc_c * dx          [du^T dy, when defined]
        // Where rho is undefined the indirect term is unknown, so |rc_c * dx|
        // is used as an exploration key instead: a column the follower is
        // insensitive to cannot move y, hence cannot move F through y.
        //
        // This ONLY chooses which moves to spend LPs on.  Every committed
        // move is still verified by a real follower solve, so pricing can
        // cost solution quality (a good move may go unpriced) but can never
        // admit an infeasible or mis-valued point.
        void
        price_moves(const std::vector<Real>& leader,
                     std::vector<std::pair<Index, Real>>& out, Count keep) const
        {
          std::vector<std::pair<Real, std::pair<Index, Real>>> scored;
          scored.reserve(cand_.size() * 2);
          for (Index c : cand_)
            {
              if (c >= Index(rc_.size())) continue;
              for (Real target : {lb_[c], ub_[c]})
                {
                  const Real dx = target - leader[c];
                  if (std::fabs(dx) < Real(1e-9)) continue;
                  const Real direct = ul_obj_[c] * dx;
                  const Real key = ul_ll_proportional_
                    ? (direct + ul_ll_ratio_ * rc_[c] * dx)
                    : (direct - std::fabs(rc_[c] * dx));
                  scored.push_back({key, {c, target}});
                }
            }
          // most negative key first: F is minimized
          std::sort(scored.begin(), scored.end(),
                    [](const auto& a, const auto& b) { return a.first < b.first; });
          out.clear();
          for (const auto& e : scored)
            {
              if (Count(out.size()) >= keep) break;
              out.push_back(e.second);
            }
        }

        // follower LP duals for the best leader, in KKT injection order:
        // [ ll-row duals | ll-lb-bound duals | ll-ub-bound duals ]
        // Returns false when the re-solve does not come back feasible.
        bool
        extract_duals(const std::vector<Real>& leader, Real time_limit,
                      std::vector<Real>& foll_out, Real& F_out)
        {
          std::vector<Real> f;
          Real F;
          bool feas;
          if (solve_follower(leader, f, F, feas, time_limit)
                != FollowerStatus::OK || !feas)
            return false;
          // hand the CERTIFYING vertex back: the duals below belong to this
          // solve, and so must the follower primal the caller ships with them
          foll_out = f;
          F_out = F;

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

          // ---- C1.d: aggregate onto the representative the KKT model KEPT --
          // C1.d is dual-variable AGGREGATION.  A dominated follower bound and
          // its witness row constrain y_j from the same side, and because the
          // witness row is a SINGLETON in y both duals live in exactly ONE
          // stationarity row -- the same one.  They are one degree of freedom
          // there, so the KKT model pins mu_j := 0 and keeps lambda_r as the
          // single representative.  This LP knows nothing about that and hands
          // back whichever optimal basis it landed on -- typically one with
          // mu_j > 0, for which the model has no column, so the whole candidate
          // is rejected at the user-solution gate on a dual bound violation.
          // Apply the aggregation the proof itself uses.
          //
          // ONE LOOP FOR BOTH SIDES, and that is a derived identity rather than
          // an assumed symmetry.  With stationarity written
          //     D^T lambda - mu_lb + mu_ub = d_l
          // column j's row receives, on the two sides,
          //     lb   a*lambda_r - mu_lb_j   ->   lambda_r' = lambda_r - mu_lb_j/a
          //     ub   a*lambda_r + mu_ub_j   ->   lambda_r' = lambda_r + mu_ub_j/a
          // -- OPPOSITE signs, because mu_lb and mu_ub enter stationarity with
          // opposite signs.  The witness coefficients are opposite too: a '<='-
          // normalised row  a*y_j + C_r x <= rhs  bounds y_j from BELOW only
          // when a < 0 and from ABOVE only when a > 0, and that sign is what
          // put the row on its side in the first place.  The two flips cancel:
          //     lambda_r' = lambda_r + mu_j/|a|   on both sides,
          // which is the single statement this loop implements.  (The resolve
          // in build_follower CHECKS the sign per entry rather than trusting
          // it; a wrong-signed witness is dropped, not aggregated.)
          //
          // IT PRESERVES STATIONARITY EXACTLY, not to a tolerance: column j's
          // row is unchanged by construction above, and the witness row is a
          // singleton in y, so no OTHER column's row moves.
          //
          // IT IS ALWAYS ADMISSIBLE.  mu_j >= 0 and |a| > 0 make the shift
          // >= 0, so lambda_r' >= lambda_r >= 0.
          //
          // COMPLEMENTARITY SURVIVES, by the same collapse on each side.  A
          // strictly positive shift needs mu_j > 0, which pins y_j to the
          // dominated bound; feasibility of row r then closes the detection
          // chain onto equality, so row r is TIGHT and lambda_r' > 0 is allowed
          // on it.  Written out, with t(x) = rhs - C_r x and t_hi its largest
          // value over the leader box:
          //     lb   mu_lb_j > 0 => y_j = lb_j, and a < 0 gives
          //          y_j >= t(x)/a >= t_hi/a >= lb_j = y_j
          //     ub   mu_ub_j > 0 => y_j = ub_j, and a > 0 gives
          //          y_j <= t(x)/a <= t_hi/a <= ub_j = y_j
          // both collapsing to a*y_j = t(x).  mu_j = 0 makes the shift a no-op.
          //
          // ROOM UNDER THE MODEL'S OWN lambda ub is the ONE place the two sides
          // do NOT share an argument, and the difference is already spent in
          // apply_dominated rather than here.  A witness ub that is +inf or
          // GLOBALLY valid needs nothing: lambda' is itself a KKT dual, and
          // such a bound holds at every KKT dual.  A REPRESENTATIVE-valid one
          // (the closed form M_r = dl_j/a) is admitted on the UB side only,
          // behind absorption_certified(), which is exactly the predicate that
          // lambda_r + mu_ub_j/a <= M_r; on the LB side that certificate's
          // derivation yields the OPPOSITE inequality, so apply_dominated
          // refuses representative-valid lb witnesses outright instead of
          // reusing it.  Either way every entry reaching this loop has room.
          //
          // NOT by opening the dominated bound in the LP, which is how the ub
          // side used to do it.  That works and is sound, but it changes what
          // this LP COMPUTES -- the simplex can land on a different vertex, so
          // greedy can return a different primal candidate -- whereas the
          // aggregation leaves the LP alone and moves only the duals.  On the
          // lb side the release was measured to be the coarser of the two
          // (ex9_0_100 29.5s -> 62.9s with greedy-root finding nothing);
          // docs/heuristics.md has the numbers for both sides.
          for (const Shift& s : dom_shift_resolved_)
            {
              if (s.dual >= Index(best_duals_.size())) continue;
              const Real mu = best_duals_[s.dual];
              if (!(mu > Real(0))) continue;
              best_duals_[s.row] += mu * s.w;
              best_duals_[s.dual] = Real(0);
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
        /// C1.d commits, as handed over (see DomShift).  extract_duals
        /// aggregates the duals; the LP itself is left alone.
        std::vector<DomShift> dom_shift_;
        /// the same, validated and with the witness coefficient resolved off
        /// the row view build_follower built the LP from: `w` = 1/|a|, the
        /// per-unit weight the pinned multiplier moves onto lambda_row with.
        struct Shift { Index dual; Index row; Real w; };
        std::vector<Shift> dom_shift_resolved_;
        std::vector<ULRow> ul_rows_;
        std::vector<Real> ul_obj_;

        Real target_ = -std::numeric_limits<Real>::infinity();
        /// Moves verified by a real follower solve per sweep round
        /// (HBS_GREEDY_PRICE_K, 0 = exhaustive sweep).
        Count price_k_ = Count(8);
        Phase phase_ = Phase::FULL;
        /// Best leader reached by the completion phase, for a later SWEEP.
        std::vector<Real> resume_leader_;
        std::vector<Real> rc_;                       //< leader reduced costs
        std::vector<std::pair<Index, Real>> moves_;  //< this round's candidates
        Real ul_ll_ratio_ = Real(0);
        bool ul_ll_proportional_ = false;
        std::vector<Real> best_primal_;
        std::vector<Real> best_duals_;
        Real best_obj_ = Real(0);
      };

    } // namespace greedy
  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_BILEVEL_GREEDY_CCT
