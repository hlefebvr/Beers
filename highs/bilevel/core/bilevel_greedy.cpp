// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for BilevelGreedy (see bilevel_greedy.h): the
///         greedy follower-response completion heuristic -- structure
///         detection, the HPR leader model, the follower solve, dual
///         extraction/packaging and the search driver.  Small accessors and
///         the nested shift/row structs stay in the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/core/bilevel_greedy.h>

namespace highs::bilevel
{
  namespace core
  {
    namespace greedy
    {
BilevelGreedy::BilevelGreedy(const Highs& src,
                       const highs::bilevel::util::InstanceData& data,
                       const std::vector<DomShift>& dom_shift)
          : data_(data)
        {
          if (::highs::bilevel::util::hbs_env_on("HBS_GREEDY_DOMBOUND_SHIFT",
                                                 true))
            dom_shift_ = dom_shift;
          cumulative_clock_ =
            ::highs::bilevel::util::hbs_env_on("HBS_GREEDY_CUMULATIVE_CLOCK",
                                               true);
          ok_ = detect(src);
          if (ok_)
            build_follower(src);
        }

void
BilevelGreedy::apply_column_bounds(const std::vector<Real>& lb,
                                   const std::vector<Real>& ub,
                                   Index first_dual,
                                   Index& n_leader, Index& n_follower)
        {
          n_leader = n_follower = Index(0);
          if (!ok_) return;
          const Index n_prim = data_.num_primal_vars;
          const Index n_ul = data_.ul_num_primal_vars;
          if (Index(lb.size()) < n_prim || Index(ub.size()) < n_prim) return;
          for (Index v = 0; v < n_ul; ++v)
            if (lb[v] != lb_[v] || ub[v] != ub_[v])
              {
                lb_[v] = lb[v];
                ub_[v] = ub[v];
                ++n_leader;
              }
          // Leader AND follower columns in both LPs.  The follower columns'
          // effective bounds exclude no follower optimum at any leader where
          // a bilevel-feasible point exists, so the primal side is sound.
          // They do put multipliers on bounds the KKT model does not own --
          // LP1's reduced costs are then not a KKT dual (measured before the
          // selection existed: 3 -> 205 violating columns, air04's polish
          // lost, 464 -> 2714 nodes) -- which is why the duals are no longer
          // taken from LP1 unchecked: finish_duals selects an optimal dual of
          // the ORIGINAL follower LP inside the effective dual box whenever
          // LP1's leave it.
          const Index n_cols = n_prim;
          if (foll_)
            for (Index v = 0; v < n_cols; ++v)
              {
                const Real cl = ::highs::bilevel::util::hgs_lb(*foll_, v);
                const Real cu = ::highs::bilevel::util::hgs_ub(*foll_, v);
                if (lb[v] == cl && ub[v] == cu) continue;
                // leader columns are re-pinned per solve; their effective box
                // is enforced through lb_/ub_ (solve_follower_on)
                if (v >= n_ul) ++n_follower;
                foll_->changeColBounds(HighsInt(v), lb[v], ub[v]);
              }
          if (Index(src_lb_.size()) == n_prim)
            for (Index v = 0; v < n_cols; ++v)
              {
                src_lb_[v] = lb[v];
                src_ub_[v] = ub[v];
                if (fc_hpr_)
                  fc_hpr_->changeColBounds(HighsInt(v), lb[v], ub[v]);
              }
          const Index n_duals = data_.num_ll_duals();
          if (first_dual >= 0 && first_dual + n_duals <= Index(lb.size()) &&
              first_dual + n_duals <= Index(ub.size()))
            {
              eff_dlo_.assign(lb.begin() + first_dual,
                              lb.begin() + first_dual + n_duals);
              eff_dhi_.assign(ub.begin() + first_dual,
                              ub.begin() + first_dual + n_duals);
            }
          eff_bounds_ = true;
        }

void
BilevelGreedy::set_warm_point(const std::vector<Real>& xy)
        {
          if (foll_solves_ == Count(0)) warm_xy_ = xy;
        }

void
BilevelGreedy::set_wall_deadline(Real secs_left)
        {
          have_deadline_ = secs_left > Real(0);
          if (have_deadline_)
            deadline_ = std::chrono::steady_clock::now()
              + std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                  std::chrono::duration<Real>(secs_left));
        }

// ---------------------------------------------------------------------------
// run(), in phases.  It was 307 lines, most of them the measured rationale for
// the seed order, the HPR fallback's gates and the dual re-solve's vertex
// check -- each argument sitting a hundred lines or more from the code it
// governs.  Each phase now carries its own, and `Attempt` replaces the four
// locals they threaded between them, so a signature says which part of the
// attempt a phase reads and which it writes.
// ---------------------------------------------------------------------------

// The seeds already in hand -- a copy of the supplied leader, and the all-lb
// corner read off the bounds -- each under its share of what is left of the
// cap, keeping the best completion found.  Contrast try_hpr_fallback, whose
// seed has to be SOLVED for.
void
BilevelGreedy::try_ready_seeds(const std::vector<Real>* const* seeds, int n_seeds,
                         TimePoint t0, Real time_cap, bool dbg, Attempt& a)
        {
          for (int si = 0; si < n_seeds; ++si)
            {
              const std::vector<Real>* seed = seeds[si];
              std::vector<Real> l, f;
              Real F;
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
              // The split is the ONE thing that bounds this: the sweep's many
              // candidate moves are exactly the runaway it guards, and the
              // worst case it bounds is n_seeds * cap.  It is NOT relaxed for
              // the completion -- the starvation it used to cause there is
              // fixed at the source above, by not running a second completion
              // seed at all, so `left / (n_seeds - si)` is `left / 1` and the
              // single principled seed gets the whole cap with no doubling.
              const Real remaining = left / Real(n_seeds - si);
              if (dbg)
                std::cerr << "[greedy-dbg] n_seeds=" << n_seeds << " si=" << si
                          << " time_cap=" << time_cap << " left=" << left
                          << " remaining=" << remaining << "\n";
              if (search_from(*seed, l, f, F, remaining, dbg) &&
                  F < a.best_F)
                {
                  a.best_F = F;
                  a.best_leader = l;
                  a.best_foll = f;
                  a.have_feasible = true;
                  take_pending_duals();
                }
              if (a.have_feasible && a.best_F <= target_)
                break;
            }

        }

// One more attempt, with a seed this function PAYS for: hpr_leader solves an
// LP over the whole high-point relaxation to get a plain FEASIBILITY point,
// a different vertex of the same polyhedron than the upper-objective-optimal
// leader this engine is handed.  Hence a fallback and not another entry in
// the seed list above: it runs only when the free seeds found nothing, only
// with coupling rows, and it takes what is left of the cap rather than a
// share of it.  Gates and the measurements behind them are inside.
void
BilevelGreedy::try_hpr_fallback(Real incumbent, Real time_cap, TimePoint t0,
                            bool dbg, const std::vector<Real>& seed_relax,
                            Attempt& a)
        {
          // ---- HPR fallback seed -----------------------------------------
          // The leader this engine is handed is the root LP's, which minimises
          // the UPPER-level objective.  That is not the only leader worth
          // trying, and measurably not the best one: on neos-933966_50_50 the
          // upper-objective-optimal leader leaves a residual upper-level
          // violation of 12 (matching an external value-function oracle to 7
          // digits), while the leader from a plain FEASIBILITY point of the
          // high-point relaxation leaves 0 -- same instance, different vertex
          // of the same polyhedron.  Same story on neos-934278_50_50 (8
          // against 0).  Both are instances the completion otherwise returns
          // nothing on at all.
          //
          // Strictly a FALLBACK, and narrowly gated, because it is a second
          // LP over the whole high-point relaxation plus a second follower
          // solve:
          //   * no point yet     -- a seed that worked is not improved on,
          //   * coupling rows    -- with none, every
          //                         follower-optimal y is UL feasible, so a
          //                         different leader cannot be the fix (this
          //                         is what keeps the whole cost pair, both
          //                         of them zero-UL-row, at exactly zero).
          // HBS_FC_HPR_SEED=0 turns it off.
          if (!a.have_feasible
              && hpr_fallback_
              && !fc_coupling_.empty()
              && ::highs::bilevel::util::hbs_env_on("HBS_FC_HPR_SEED", true))
            {
              const Real left = time_cap - std::chrono::duration<Real>(
                std::chrono::steady_clock::now() - t0).count();
              std::vector<Real> hpr;
              bool same = hpr_leader(left, hpr)
                && hpr.size() == seed_relax.size();
              for (size_t v = 0; same && v < hpr.size(); ++v)
                if (std::fabs(hpr[v] - seed_relax[v]) > Real(1e-9))
                  same = false;
              if (!hpr.empty() && !same)
                {
                  std::vector<Real> l, f;
                  Real F;
                  const Real hleft = time_cap - std::chrono::duration<Real>(
                    std::chrono::steady_clock::now() - t0).count();
                  if (search_from(hpr, l, f, F, hleft, dbg)
                      && F < a.best_F)
                    {
                      a.best_F = F;
                      a.best_leader = l;
                      a.best_foll = f;
                      a.have_feasible = true;
                      completion_seed_ = "hpr";
                      take_pending_duals();
                    }
                }
            }

          if (dbg)
            std::cout << "[greedy-dbg] overall best_F=" << a.best_F
                      << " have_feasible=" << a.have_feasible
                      << " incumbent=" << incumbent << "\n";
        }

// Package the best completion as the candidate and complete its duals with
// ONE follower LP at the leader it ships.
bool
BilevelGreedy::finish(Attempt& a, Real incumbent, Real time_cap,
                      TimePoint t0, bool dbg)
        {
          if (!a.have_feasible) return false;
          // `found` means A POINT WAS PRODUCED, not "an improving point was
          // produced".  This used to return false for a point that did not
          // beat the incumbent, which had two bad effects:
          //
          //  * it hid the point from round-cand, whose whole job is to take
          //    a greedy point and re-optimise the leader objective over its
          //    pattern -- 331 of 461 greedy candidates improved, median ~21%,
          //    with cases like 1999940.01 -> 672.47.  A DOMINATED point is
          //    exactly the kind that can be polished into a winning one, and
          //    suppressing it here threw away the lane's best input;
          //  * it made `found` non-comparable across engines in the
          //    attribution: greedy's found=0 conflated "no point" with
          //    "dominated point" while PADM's found=1 included dominated
          //    points, so the two columns counted different things.  The
          //    `survived` columns were unaffected (a dominated point never
          //    survives), but any found-vs-found comparison was apples to
          //    oranges.
          //
          // Nothing downstream is harmed by the extra candidate:
          // best_point_obj takes a MIN so a dominated point cannot lower it,
          // inject_best sorts on objective, and the MIP's acceptance gate
          // refuses anything worse than the incumbent.

          best_obj_ = a.best_F;
          best_primal_.assign(data_.num_primal_vars, Real(0));
          for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
            best_primal_[v] = a.best_leader[v];
          for (Index j = 0; j < data_.ll_num_primal_vars; ++j)
            best_primal_[data_.ul_num_primal_vars + j] = a.best_foll[j];

          // ---- duals: ONE follower LP where there is one ------------------
          // A COMPLETION solves the follower ONCE, at the leader it ships, so
          // the duals of that very solve are already in hand (search_from
          // packages them off foll_ before anything else touches the model)
          // and the re-solve below has nothing to add.  It is not merely
          // redundant: the re-solve is a second optimisation of a degenerate
          // LP and can land on a DIFFERENT optimal vertex, which is exactly
          // the hazard the block below then has to repair.  Skipping it is
          // both cheaper and stricter -- primal and dual provably come from
          // one solve.  With the bound-move sweep gone every successful seed
          // takes this branch; the re-solve below is a belt-and-braces
          // fallback for a seed that somehow reported a point without duals.
          if (have_best_duals_)
            {
              // best_duals_ was taken from the winning seed's LP1, and
              // a.best_foll is that same LP1's y.
              best_obj_ = a.best_F;
              return true;
            }

          // The dual re-solve must come back clean: on a failed or infeasible
          // re-solve getSolution() would hold some other leader's LP, and the
          // packaged duals would be inconsistent with best_primal_.
          // Better no candidate than one that wastes the single injection.
          // A candidate without duals is unusable, so the dual re-solve gets
          // at least a second even when the search spent the cap -- it is one
          // warm re-solve at a leader point already solved during the search,
          // so the bounded overrun is far cheaper than discarding the point.
          const Real dual_secs = std::max(Real(1),
            time_cap - std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - t0).count());
          // extract_duals RE-SOLVES the follower at a.best_leader and reads the
          // duals off THAT solve, while a.best_foll came from an earlier one.
          // On a degenerate follower the warm re-solve can land on a
          // DIFFERENT optimal vertex, and packaging a.best_foll's y with that
          // vertex's lambda breaks complementarity on a candidate that is
          // otherwise fine.  Ship the certifying solve's own y instead, so
          // primal and dual come from ONE vertex; F is recomputed with it,
          // and the improvement test is re-applied to the point we are
          // actually shipping rather than to the one we measured.
          std::vector<Real> cert_foll;
          Real cert_F = Real(0);
          if (!extract_duals(a.best_leader, dual_secs, cert_foll, cert_F))
            return false;
          const bool vertex_moved =
            cert_foll.size() != a.best_foll.size()
            || [&]{ for (size_t j = 0; j < cert_foll.size(); ++j)
                      if (std::fabs(cert_foll[j] - a.best_foll[j]) > Real(1e-9))
                        return true;
                    return false; }();
          if (vertex_moved && dbg)
            std::cerr << "[greedy-dbg] certifying re-solve landed on a "
                         "different follower vertex: F " << a.best_F
                      << " -> " << cert_F << "\n";
          for (Index j = 0; j < data_.ll_num_primal_vars; ++j)
            best_primal_[data_.ul_num_primal_vars + j] = cert_foll[j];
          best_obj_ = cert_F;
          if (!(cert_F < incumbent - Real(1e-6) * std::max(Real(1),
                                                           std::fabs(incumbent))))
            return false;
          return true;
        }

bool
BilevelGreedy::run(const std::vector<Real>& leader0, Real incumbent, Real time_cap,
            Real target)
        {
          if (!ok_) return false;
          ticks_run_ = 0.0;
          target_ = target;
          have_best_duals_ = false;
          have_pending_duals_ = false;
          completion_seed_ = "root-lp";
          const auto t0 = std::chrono::steady_clock::now();
          const bool dbg = ::highs::bilevel::util::hbs_env_on("HBS_GREEDY_DEBUG", false);

          // Up to two seeds: the supplied leader point (relaxation/node
          // completion -- the general primitive), and the all-lb corner (no
          // interdiction).  The corner was a SWEEP seed and the sweep is
          // gone, so it is off by default; see `completion_corner` below for
          // why a completion does not want it.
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
              // leader columns, 0 upper-level constraints.  Fall back to the
              // relaxation value where the corner does not exist.
              seed_lb[v] = (lb_[v] > -Real(1e29)) ? lb_[v] : seed_relax[v];
            }

          // SEED ORDER.  seed_relax -- the supplied leader, i.e. the root LP
          // optimum the hook publishes (firstlpsol, postsolved to original
          // space) -- goes FIRST.  It used to go second, behind the all-lb
          // corner, and that cost incumbents:
          //
          //   * the corner is an ARBITRARY point.  Nothing makes its follower
          //     LP feasible, and when it is not, its half of the budget buys
          //     a refutation of one leader.  seed_relax by contrast comes
          //     from a solved LP over all the primal rows, so a follower
          //     completion exists there by construction.
          //   * the budget is split evenly over the seeds still to try
          //     (`left / (n_seeds - si)` below), so running the corner first
          //     hands it half of a cap whose floor is 1s.  On a large model
          //     half of that does not fit ONE follower LP, and seed_relax --
          //     the seed that was going to work -- times out.
          //
          // Measured on supportcase6_0_100 / eilA101-2_0_100 / tbfp-network_0_100
          // (zero upper-level rows, so ANY follower-optimal y is bilevel
          // feasible, i.e. the completion cannot legitimately fail): the trace
          // is one `follower status 2` (INFEASIBLE -- the corner) followed by
          // `status 8` (TIME_LIMIT -- seed_relax starved).  All three report
          // `greedy-root --` and the solve ends with no incumbent at all.
          //
          // NOT the fix that was first considered: uncapping the completion's
          // solve.  The per-solve budget exists because without it greedy ran
          // past the whole solver time limit (see solve_follower_on: cuanza
          // and jarama still inside greedy when the harness killed them at
          // 400s on a -t 300 run).  The cap stays; only the ORDER changes, so
          // the seed that is feasible by construction is served first.
          //
          // The corner keeps its turn wherever it still runs
          // (HBS_GREEDY_COMPLETION_CORNER=1) -- it just no longer pre-empts
          // the principled seed.  HBS_GREEDY_CORNER_FIRST=1 restores the old
          // order.
          // MEASURED: the reorder ALONE is INERT on the three targets -- every
          // seed still reports TIME_LIMIT.  It is kept because serving the
          // feasible-by-construction seed first is right on its own terms, and
          // because it is what makes the budget change below reach that seed.
          const bool corner_first =
            ::highs::bilevel::util::hbs_env_on("HBS_GREEDY_CORNER_FIRST",
                                               false);
          // THE CORNER IS NOT A COMPLETION SEED.  Every argument for it was an
          // argument about the now-deleted SWEEP: it was "the proven start
          // from which bound moves ADD interdictions one at a time; the
          // relaxation point is often budget-saturated and single moves cannot
          // escape it".  That is a hill-climb argument and there is no hill
          // climb left to cash it in.  A COMPLETION is ONE follower LP with no
          // moves at all, so at that leader the corner is just an arbitrary
          // point -- and, unlike
          // seed_relax, nothing makes its follower LP feasible (seed_relax came
          // out of a solved LP over all the primal rows, so a completion exists
          // there by construction).  Running it buys at best a duplicate and at
          // worst a refutation of one arbitrary leader, paid for out of the
          // same cap the principled seed needs.
          //
          // Dropping it also retires the doubling that the previous attempt at
          // this introduced.  The cap used to be split evenly over the seeds
          // still to try, which starved seed_relax on large models; handing
          // each completion seed the WHOLE remaining cap fixed the starvation
          // but doubled the worst case, and that cost real wall clock
          // (neos-5049753-cuanza_0_100: greedy-root 42.43s -> 84.35s, still
          // finding nothing).  With one seed there is nothing to split: the
          // even split below stays exactly as it was, and `left / 1` is the
          // whole cap.  One fix, not two knobs fighting.
          //
          // HBS_GREEDY_COMPLETION_CORNER=1 puts the corner back in COMPLETION.
          const bool completion_corner =
            ::highs::bilevel::util::hbs_env_on("HBS_GREEDY_COMPLETION_CORNER",
                                               false);
          const std::vector<Real>* seeds_relax_first[] =
            {&seed_relax, &seed_lb};
          const std::vector<Real>* seeds_corner_first[] =
            {&seed_lb, &seed_relax};
          const bool drop_corner = !completion_corner || single_seed_;
          // corner_first only has anything to order when the corner runs at all
          const std::vector<Real>* const* seeds =
            (corner_first && !drop_corner) ? seeds_corner_first
                                           : seeds_relax_first;
          const int n_seeds = drop_corner ? 1 : 2;
          Attempt a;
          try_ready_seeds(seeds, n_seeds, t0, time_cap, dbg, a);
          try_hpr_fallback(incumbent, time_cap, t0, dbg, seed_relax, a);
          return finish(a, incumbent, time_cap, t0, dbg);
        }

bool
BilevelGreedy::detect(const Highs& src)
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
            }
          return true;
        }

bool
BilevelGreedy::search_from(const std::vector<Real>& seed, std::vector<Real>& out_l,
                      std::vector<Real>& out_f, Real& out_F, Real time_cap,
                      bool dbg)
        {
          const auto t0 = std::chrono::steady_clock::now();
          have_pending_duals_ = false;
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
          // is not a dead end for the SEARCH: a later seed may admit a
          // follower optimum.  Only leave `feas` false so the seed itself is
          // never recorded as a solution.
          if (seed_st != FollowerStatus::OK)
            feas = false;

          // ---- the completion's duals -----------------------------------
          // LP1 is the solve above and foll_ is holding it RIGHT NOW, so the
          // duals belong here, before anything else can touch that model.
          if (seed_st == FollowerStatus::OK)
            {
              finish_duals(leader, budget_left(), pending_duals_);
              have_pending_duals_ = true;
            }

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
                        << "\n";
            }

          out_F = best_F;
          return have_feasible;
        }

void
BilevelGreedy::build_follower(const Highs& src)
        {
          foll_.reset(new Highs());
          // Shared aux-LP preamble: silent, single-threaded (greedy runs on
          // its own async thread, so keep its LP off the shared
          // work-stealing pool).  presolve_off=false: THIS site's
          // presolve is decided by the mode logic right below.
          ::highs::bilevel::util::hgs_aux_lp(*foll_, 1,
                                             /*presolve_off=*/false);
          // PRESOLVE.  The model is PERSISTENT and only the leader column
          // bounds move between solves, so from the second solve on HiGHS has
          // a warm basis and presolve is pure overhead -- that is why it was
          // off.  But the FIRST solve has neither, and on a 65k-column model
          // that one solve is the whole cost of the phase.
          //   0  never (the behaviour this replaces)
          //   1  FIRST solve only -- pay for it exactly where there is no
          //      basis to lose, then drop back to the warm path
          //   2  always
          foll_presolve_mode_ = IntValue(1);
          if (const char* p = std::getenv("HBS_GREEDY_FOLL_PRESOLVE"))
            foll_presolve_mode_ = IntValue(std::atoi(p));
          foll_presolve_on_ = (foll_presolve_mode_ >= IntValue(1));
          ::highs::bilevel::util::hgs_param(*foll_, highs::bilevel::util::SolverIntParam::PRESOLVE,
                        IntValue(foll_presolve_on_ ? 1 : 0), false);
          // WARM START -- MEASURED NEGATIVE, so it ships OFF.  See
          // set_warm_point for what it does and solver_options.md for the
          // numbers: on ex9_0_100 the same completion that costs 22.90s cold
          // costs 44.98s started from the published point, and combined with
          // first-solve presolve it stops finding anything at all (61.41s,
          // `greedy-root --`).  The point is FEASIBLE, so this is not a bad
          // start in the modelling sense -- it is that HiGHS's crash basis
          // from an interior-ish LP point is worse for dual simplex than its
          // own default logical basis, and that presolve and a user basis
          // fight over the same solve.
          warm_enabled_ =
            ::highs::bilevel::util::hbs_env_on("HBS_GREEDY_FOLL_WARMSTART",
                                               false);
          // d_l is stored in MAX convention (the follower maximizes d_l^T y,
          // as strategy_cuts documents); HiGHS minimizes, so negate.
          // Kept as a member: the optimal-follower completion below builds a
          // SECOND LP that needs the very same objective row, and re-deriving
          // it there would be a second chance to get the sign wrong.
          foll_obj_all_.assign(data_.num_primal_vars, Real(0));
          for (Count p = 0; p < data_.dl.num_nonzeros(); ++p)
            if (data_.dl.index(p) < data_.num_primal_vars)
              foll_obj_all_[data_.dl.index(p)] = -data_.dl.value(p);
          const std::vector<Real>& obj = foll_obj_all_;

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
            const Index lb_end = data_.lb_dual_pos(data_.ll_num_var_with_lb);
            const Index ub_end = data_.num_ll_duals();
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

          // ---- what the LAZY HPR build will need -------------------------
          // Which UL rows contain follower columns: `terms` is global-indexed,
          // so a follower column is exactly one with index >=
          // ul_num_primal_vars.  This is a scan, not a model, and it is what
          // the completion's zero-UL early path tests -- so it happens
          // ALWAYS, while the HPR LP itself is built only if a completion
          // ever reaches it.
          fc_coupling_.clear();
          for (Index r = 0; r < Index(ul_rows_.size()); ++r)
            {
              bool has_y = false;
              for (const auto& t : ul_rows_[r].terms)
                if (t.first >= data_.ul_num_primal_vars) { has_y = true; break; }
              if (has_y) fc_coupling_.push_back(r);
            }
          // The HPR seed is built from the SAME src snapshot as the
          // follower LP, so they cannot drift apart from it.  `src` is a
          // reference the caller owns and only guarantees for the duration of
          // this call, so take the three things off it that the lazy builds
          // need rather than keeping the reference.
          if (!fc_coupling_.empty())
            {
              src_lb_.resize(data_.num_primal_vars);
              src_ub_.resize(data_.num_primal_vars);
              for (Index v = 0; v < data_.num_primal_vars; ++v)
                {
                  src_lb_[v] = ::highs::bilevel::util::hgs_lb(src, v);
                  src_ub_[v] = ::highs::bilevel::util::hgs_ub(src, v);
                }
              ll_sense_.resize(data_.ll_num_primal_constraints);
              for (Index r = 0; r < data_.ll_num_primal_constraints; ++r)
                ll_sense_[r] = ::highs::bilevel::util::hgs_constr_sense(
                  src, data_.ul_num_primal_constraints + r);
            }
        }

void
BilevelGreedy::take_pending_duals()
        {
          if (!have_pending_duals_) return;
          best_duals_ = pending_duals_;
          have_best_duals_ = true;
        }

bool
BilevelGreedy::ensure_hpr_model()
        {
          if (fc_hpr_) return true;
          if (Index(src_lb_.size()) != data_.num_primal_vars) return false;
          const ::highs::bilevel::util::LLRowView view =
            ::highs::bilevel::util::build_ll_row_view(data_);
          const Index n_ll   = data_.ll_num_primal_constraints;
          const Index n_prim = data_.num_primal_vars;
          std::vector<std::string> names;
          {
              fc_hpr_.reset(new Highs());
              ::highs::bilevel::util::hgs_init(*fc_hpr_);
              ::highs::bilevel::util::hgs_param(*fc_hpr_,
                highs::bilevel::util::SolverIntParam::OUTPUT_FLAG,
                IntValue(0), false);
              ::highs::bilevel::util::hgs_param(*fc_hpr_,
                highs::bilevel::util::SolverIntParam::NUM_THREADS,
                IntValue(1), false);
              std::vector<double> lbs(n_prim), ubs(n_prim);
              std::vector<char> types(n_prim,
                ::highs::bilevel::util::hgs_continuous());
              for (Index v = 0; v < n_prim; ++v)
                {
                  lbs[v] = src_lb_[v];
                  ubs[v] = src_ub_[v];
                }
              ::highs::bilevel::util::hgs_add_vars(*fc_hpr_, n_prim, lbs, ubs,
                                                   types);
              ::highs::bilevel::util::hgs_update(*fc_hpr_);
              // objective stays 0: we want a FEASIBLE point of the HPR, not
              // an optimal one -- optimising is what puts the root LP on the
              // wrong vertex in the first place.
              std::vector<int> hb, hc;
              std::vector<double> hv, hr;
              std::vector<char> hs;
              for (Index r = 0; r < Index(ul_rows_.size()); ++r)
                {
                  hb.push_back(int(hc.size()));
                  for (const auto& t : ul_rows_[r].terms)
                    { hc.push_back(t.first); hv.push_back(t.second); }
                  hs.push_back(ul_rows_[r].sense);
                  hr.push_back(ul_rows_[r].rhs);
                }
              for (Index r = 0; r < n_ll; ++r)
                {
                  hb.push_back(int(hc.size()));
                  for (const auto& e : view.D[r])
                    { hc.push_back(e.first); hv.push_back(e.second); }
                  for (const auto& e : view.C[r])
                    { hc.push_back(e.first); hv.push_back(e.second); }
                  hs.push_back(ll_sense_[r]);
                  hr.push_back(view.rhs[r]);
                }
              ::highs::bilevel::util::hgs_add_constrs(
                *fc_hpr_, Index(hs.size()), int(hc.size()), hb, hc, hv, hs,
                hr, names);
              ::highs::bilevel::util::hgs_update(*fc_hpr_);
          }
          return true;
        }

bool
BilevelGreedy::hpr_leader(Real time_limit, std::vector<Real>& out)
        {
          if (fc_hpr_done_) { out = fc_hpr_leader_; return !out.empty(); }
          if (!(time_limit > Real(1e-4))) return false;
          if (!ensure_hpr_model()) return false;
          give_budget(*fc_hpr_, time_limit);
          ::highs::bilevel::util::hgs_update(*fc_hpr_);
          const auto t0 = std::chrono::steady_clock::now();
          optimize(*fc_hpr_);
          fc_hpr_secs_ = std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - t0).count();
          // LATCH ON A VERDICT, NOT ON AN ATTEMPT.  fc_hpr_done_ used to be
          // set BEFORE the solve, so a single TIME_LIMIT left
          // fc_hpr_leader_ empty and the cached early return disabled the
          // HPR fallback for the whole rest of the solve -- including later
          // sepa fires and the alternate-seed pass, which may have had the
          // budget this call lacked.  Latch only when the LP actually
          // decided something; a timeout is retryable.
          const MIPSolverExitCode hpr_status =
            ::highs::bilevel::util::hgs_status(*fc_hpr_);
          if (hpr_status != MIPSolverExitCode::TIME_LIMIT)
            fc_hpr_done_ = true;
          if (hpr_status != MIPSolverExitCode::OPTIMAL)
            return false;
          fc_hpr_leader_.assign(data_.ul_num_primal_vars, Real(0));
          for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
            fc_hpr_leader_[v] = ::highs::bilevel::util::hgs_x(*fc_hpr_, v);
          out = fc_hpr_leader_;
          return true;
        }

void
BilevelGreedy::optimize(Highs& m) const
        {
          if (!(tick_budget_ > 0.0))
            {
              ::highs::bilevel::util::hgs_optimize(m);
              return;
            }
          const double t0 = m.cumulativeSyntheticTick();
          const double stop_tick =
            t0 + std::max(1.0, tick_budget_ - ticks_run_);
          Highs* mp = &m;
          m.setCallback(
            [mp, stop_tick](int, const std::string&, const HighsCallbackOutput*,
                            HighsCallbackInput* data_in, void*)
            {
              if (mp->cumulativeSyntheticTick() > stop_tick)
                data_in->user_interrupt = true;
            },
            nullptr);
          m.startCallback(kCallbackSimplexInterrupt);
          ::highs::bilevel::util::hgs_optimize(m);
          m.stopCallback(kCallbackSimplexInterrupt);
          // leave no callback (and its captured model pointer) installed
          m.setCallback(HighsCallbackFunctionType(nullptr), nullptr);
          ticks_run_ += m.cumulativeSyntheticTick() - t0;
        }

void
BilevelGreedy::give_budget(Highs& m, Real budget) const
        {
          // under a tick budget the work is bounded in ticks (optimize); the
          // wall limit is then only the deadline safety net
          Real eff = tick_budget_ > 0.0 ? Real(1e9) : budget;
          if (have_deadline_)
            {
              const Real wall_left = std::chrono::duration<Real>(
                deadline_ - std::chrono::steady_clock::now()).count();
              // Leave the floor solve_follower_on already honours; below it the
              // call is refused there rather than being handed a silly limit.
              eff = std::min(eff, std::max(Real(0), wall_left));
            }
          const Real limit = cumulative_clock_
            ? Real(m.getRunTime()) + eff : eff;
          ::highs::bilevel::util::hgs_param(m,
            ::highs::bilevel::util::SolverRealParam::TIME_LIMIT, limit,
            false);
        }

BilevelGreedy::FollowerStatus
BilevelGreedy::solve_follower_on(Highs& m, const std::vector<Real>& leader,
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
          // A leader outside its EFFECTIVE box (apply_column_bounds) cannot
          // be bilevel feasible: every feasible point of the KKT model lies
          // inside it.  Rejected before any solve, like an infeasible
          // follower -- a statement about THIS leader.
          if (eff_bounds_)
            for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
              {
                const Real tol = Real(1e-6) * (Real(1) + std::fabs(leader[v]));
                if (leader[v] < lb_[v] - tol || leader[v] > ub_[v] + tol)
                  {
                    if (::highs::bilevel::util::hbs_env_on("HBS_GREEDY_DEBUG",
                                                           false))
                      std::cerr << "[greedy-dbg] leader outside its effective "
                                   "box: rejected\n";
                    return FollowerStatus::LEADER_REJECTED;
                  }
              }
          for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
            {
              ::highs::bilevel::util::hgs_lb(m, v, leader[v]);
              ::highs::bilevel::util::hgs_ub(m, v, leader[v]);
            }
          // THE TIME LIMIT ON A PERSISTENT MODEL IS CUMULATIVE, NOT PER-SOLVE.
          // HiGHS compares options_.time_limit against timer_.read() -- the
          // object's run clock -- and HighsTimer::start() ACCUMULATES into
          // clock_time[] rather than zeroing it; only the constructor zeroes.
          // So on a model that is solved over and over (which is the entire
          // design of this one) "time_limit = my remaining budget" means "stop
          // once TOTAL wall across every solve ever made on this object
          // exceeds my remaining budget" -- and since the budget SHRINKS while
          // the total GROWS, every solve after the model has cumulatively run
          // longer than the budget left is refused at iteration 0.
          //
          // MEASURED on neos-5049753-cuanza_0_100 (-t 300, two-seed
          // completion, cap 84.20s):
          //   seed 1: limit 42.10 -> ran 42.14s -> TIME_LIMIT   (honest)
          //   seed 2: limit 41.94 -> ran  0.06s -> TIME_LIMIT   (refused)
          // The second seed never got a solve at all.  That is the whole of
          // the "every seed reports TIME_LIMIT" pathology the seed-order and
          // budget-split changes were chasing: it was never about the seeds.
          // It also silently truncates the bound-move SWEEP, whose budget
          // shrinks with every candidate while the model's total only grows.
          //
          // Pass the budget in the units HiGHS actually reads it in.
          // HBS_GREEDY_CUMULATIVE_CLOCK=0 restores the old reading.
          give_budget(m, time_limit);
          // ---- the FIRST solve is the cold one; treat it as such ---------
          // Everything about this model is tuned for the warm path: it is
          // persistent, only the leader bounds move, so HiGHS keeps the basis
          // and presolve would be overhead.  None of that is true of the very
          // first solve, which starts from nothing -- and on the large models
          // the first solve IS the phase (eilA101-2_0_100, 65832 cols: one
          // cold LP1 costs 4.18s, against a whole pool draw of ~2s).  Two
          // levers, independently switchable, and both are FIRST-SOLVE only so
          // that the warm path they do not belong on is untouched.
          const bool first_solve = (&m == foll_.get())
            && (foll_solves_ == Count(0));
          if (&m == foll_.get())
            {
              // presolve mode 1 = first solve only: turn it back off once the
              // basis exists, so the warm re-solves keep the cost they had
              const bool want_presolve =
                (foll_presolve_mode_ >= IntValue(2))
                || (foll_presolve_mode_ == IntValue(1) && first_solve);
              if (want_presolve != foll_presolve_on_)
                {
                  ::highs::bilevel::util::hgs_param(m,
                    highs::bilevel::util::SolverIntParam::PRESOLVE,
                    IntValue(want_presolve ? 1 : 0), false);
                  foll_presolve_on_ = want_presolve;
                }
            }
          // WARM START.  The root LP point the hook publishes is a point of
          // the KKT relaxation, so its y-part already satisfies the
          // lower-level rows at ITS OWN x -- i.e. at seed_relax, the seed this
          // phase serves first, it is a genuinely FEASIBLE point of this very
          // LP, not a guess.  setSolution + HiGHS's basisForSolution turns it
          // into a starting basis.  Only on the first solve: setSolution
          // invalidates solver data, so calling it later would DESTROY the
          // warm basis this model exists to keep.
          if (first_solve && warm_enabled_
              && Index(warm_xy_.size()) >= data_.num_primal_vars)
            {
              HighsSolution start;
              start.col_value.assign(warm_xy_.begin(),
                                     warm_xy_.begin() + data_.num_primal_vars);
              // the leader columns are PINNED to `leader` here, so hand over
              // the pinned values rather than the published ones -- a
              // col_value outside its own bounds is not a starting point
              for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
                start.col_value[v] = leader[v];
              m.setSolution(start);
            }
          ::highs::bilevel::util::hgs_update(m);
          const auto t_solve = std::chrono::steady_clock::now();
          optimize(m);
          if (&m == foll_.get()) ++foll_solves_;
          if (::highs::bilevel::util::hbs_env_on("HBS_GREEDY_DEBUG", false))
            std::cerr << "[greedy-dbg] follower solve limit=" << time_limit
                      << " took " << std::chrono::duration<Real>(
                           std::chrono::steady_clock::now() - t_solve).count()
                      << "s\n";
          const MIPSolverExitCode st =
            ::highs::bilevel::util::hgs_status(m);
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
            foll_out[j] = ::highs::bilevel::util::hgs_x(m, data_.ul_num_primal_vars + j);

          feas = evaluate_point(leader, foll_out, F_out);
          return FollowerStatus::OK;
        }

bool
BilevelGreedy::evaluate_point(const std::vector<Real>& leader,
                       const std::vector<Real>& foll, Real& F_out) const
        {
          F_out = Real(0);
          for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
            F_out += ul_obj_[v] * leader[v];
          for (Index j = 0; j < data_.ll_num_primal_vars; ++j)
            F_out += ul_obj_[data_.ul_num_primal_vars + j] * foll[j];

          for (const auto& row : ul_rows_)
            {
              Real lhs = Real(0);
              for (const auto& t : row.terms)
                lhs += t.second * ((t.first < data_.ul_num_primal_vars)
                                     ? leader[t.first]
                                     : foll[t.first
                                            - data_.ul_num_primal_vars]);
              const Real slack = lhs - row.rhs;
              if ((row.sense == '<' && slack > Real(1e-6)) ||
                  (row.sense == '>' && slack < -Real(1e-6)) ||
                  (row.sense == '=' && std::fabs(slack) > Real(1e-6)))
                return false;
            }
          return true;
        }

bool
BilevelGreedy::extract_duals(const std::vector<Real>& leader, Real time_limit,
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
          finish_duals(leader, time_limit, best_duals_);
          return true;
        }

void
BilevelGreedy::finish_duals(const std::vector<Real>& leader, Real time_limit,
                            std::vector<Real>& out)
        {
          package_duals(*foll_, out);
          if (eff_dlo_.empty()) return;
          ++sel_checked_;
          if (!dual_violates_box(out)) return;
          ++sel_violated_;
          if (::highs::bilevel::util::hbs_env_on("HBS_PADM_DEBUG", false) ||
              ::highs::bilevel::util::hbs_verbose())
            {
              // magnitude: max absolute excess over the effective box, and
              // the same relative to 1 + |bound|
              Real mabs = 0, mrel = 0, mb = 0;
              Index mk = -1, nviol = 0;
              for (size_t k = 0; k < out.size(); ++k)
                {
                  Real e = 0, b = 0;
                  if (out[k] < eff_dlo_[k]) { e = eff_dlo_[k] - out[k]; b = eff_dlo_[k]; }
                  else if (out[k] > eff_dhi_[k]) { e = out[k] - eff_dhi_[k]; b = eff_dhi_[k]; }
                  if (e <= 0) continue;
                  ++nviol;
                  if (e > mabs) { mabs = e; mk = Index(k); mb = b; }
                  mrel = std::max(mrel, e / (Real(1) + std::fabs(b)));
                }
              std::cerr << "[greedy-sel] violation: " << nviol
                        << " column(s), max abs " << mabs << " (local dual "
                        << mk << ", bound " << mb << "), max rel " << mrel
                        << "\n";
            }
          const Real lp1_obj = Real(foll_->getInfo().objective_function_value);
          std::vector<Real> sel;
          if (select_duals(leader, lp1_obj, std::max(Real(1), time_limit), sel))
            {
              out.swap(sel);
              ++sel_ok_;
            }
          else
            ++sel_fallback_;
        }

bool
BilevelGreedy::dual_violates_box(const std::vector<Real>& d) const
        {
          // The gate's own test (solutionFeasible: value < lower - tol or
          // value > upper + tol, tol absolute): anything within it ships.
          if (d.size() != eff_dlo_.size()) return false;
          for (size_t k = 0; k < d.size(); ++k)
            if (d[k] < eff_dlo_[k] - gate_tol_ || d[k] > eff_dhi_[k] + gate_tol_)
              return true;
          return false;
        }

// GREEDY DUAL SELECTION.
//
// Why a separate dual LP, and why it is sound.  For a fixed leader x, ANY
// follower-optimal y and ANY optimal dual of the ORIGINAL follower LP at x
// form an optimal primal-dual pair, hence are complementary -- there is no
// need for the dual to come from the vertex y was read off.  And the
// effective dual box (model bounds intersected with presolve's pins and
// finite ubs) contains an optimal dual by construction: its
// representative-valid bounds guarantee one exists for every x in the box,
// its feasibility-valid ones hold for all of them.  So when LP1's reduced
// costs leave that box (they put multipliers on bounds the KKT model does not
// own -- the effective follower bounds in LP1, presolve pins), the duals are
// RE-SELECTED: the dual LP of the original follower LP at x, solved over the
// effective dual box, and shipped with LP1's y.
//
// The dual LP, in the KKT model's convention (package_duals,
// ModelBuilder::ll_stationarity_constraints): variables lambda (LL rows),
// mu_lb, mu_ub, bounded by the effective dual box; one stationarity row per
// follower column,
//     D^T lambda - mu_lb + mu_ub = d_l          (d_l in MAX convention);
// objective, for the follower  max d_l^T y  s.t.  C x + D y <= b,
// lb <= y <= ub:
//     min  (b - C x)^T lambda - lb^T mu_lb + ub^T mu_ub ,
// whose optimum equals the follower's optimal value -- i.e. -(LP1's
// objective), LP1 minimising -d_l^T y.
//
// SOLVED AS A FEASIBILITY PROBLEM.  The multipliers complementary
// slackness with LP1's y forces to 0 are fixed to 0 (below), and on that
// restricted system every feasible dual is optimal when y is (dual
// feasibility + primal feasibility + complementarity), so the LP carries a
// ZERO objective; the true costs (sel_cost_) are only used to evaluate the
// found dual.  The guard is the value check: the true dual objective must
// equal -(LP1's objective) to 1e-6 relative on every selection.  If it fails
// (LP1's y is not optimal for the original LP at this x, e.g. because the
// effective follower bounds cut LP1 below the original optimum, or a sign
// error) the selection is refused and the unselected duals ship, as before.
// Persistent model: only the lambda costs (b - C x) change between calls.
bool
BilevelGreedy::select_duals(const std::vector<Real>& leader, Real lp1_obj,
                            Real time_limit, std::vector<Real>& out)
        {
          const Index n_ll = data_.ll_num_primal_constraints;
          const Index n_lb = data_.ll_num_var_with_lb;
          const Index n_ub = data_.ll_num_var_with_ub;
          const Index n_duals = data_.num_ll_duals();
          const Index ul = data_.ul_num_primal_vars;
          const Index n_ll_vars = data_.ll_num_primal_vars;
          const bool dbg =
            ::highs::bilevel::util::hbs_env_on("HBS_PADM_DEBUG", false) ||
            ::highs::bilevel::util::hbs_verbose();
          const ::highs::bilevel::util::LLRowView view =
            ::highs::bilevel::util::build_ll_row_view(data_);
          if (!dual_lp_)
            {
              sel_cost_.assign(n_duals, Real(0));
              HighsLp lp;
              lp.num_col_ = n_duals;
              lp.num_row_ = n_ll_vars;
              lp.col_cost_.assign(n_duals, 0.0);
              lp.col_lower_ = eff_dlo_;
              lp.col_upper_ = eff_dhi_;
              // stationarity rows, one per follower column (local index)
              std::vector<std::vector<std::pair<HighsInt, double>>> col(n_duals);
              for (Index r = 0; r < n_ll; ++r)
                for (const auto& e : view.D[r])
                  if (e.first >= ul && e.first < ul + n_ll_vars)
                    col[r].push_back({HighsInt(e.first - ul), e.second});
              for (Index p = 0; p < n_lb; ++p)
                {
                  const Index v = data_.ll_var_with_lb_idxs[p];
                  if (v >= ul && v < ul + n_ll_vars)
                    col[n_ll + p].push_back({HighsInt(v - ul), -1.0});
                  sel_cost_[n_ll + p] = -data_.primal_vars.lb(v);
                }
              for (Index p = 0; p < n_ub; ++p)
                {
                  const Index v = data_.ll_var_with_ub_idxs[p];
                  if (v >= ul && v < ul + n_ll_vars)
                    col[n_ll + n_lb + p].push_back({HighsInt(v - ul), 1.0});
                  sel_cost_[n_ll + n_lb + p] = data_.primal_vars.ub(v);
                }
              std::vector<double> rhs(n_ll_vars, 0.0);
              for (Count p = 0; p < data_.dl.num_nonzeros(); ++p)
                {
                  const Index v = data_.dl.index(p);
                  if (v >= ul && v < ul + n_ll_vars)
                    rhs[v - ul] += data_.dl.value(p);
                }
              lp.row_lower_ = rhs;
              lp.row_upper_ = rhs;
              lp.a_matrix_.format_ = MatrixFormat::kColwise;
              lp.a_matrix_.num_col_ = n_duals;
              lp.a_matrix_.num_row_ = n_ll_vars;
              lp.a_matrix_.start_.assign(1, 0);
              for (Index k = 0; k < n_duals; ++k)
                {
                  for (const auto& e : col[k])
                    {
                      lp.a_matrix_.index_.push_back(e.first);
                      lp.a_matrix_.value_.push_back(e.second);
                    }
                  lp.a_matrix_.start_.push_back(
                    HighsInt(lp.a_matrix_.index_.size()));
                }
              dual_lp_.reset(new Highs());
              ::highs::bilevel::util::hgs_aux_lp(*dual_lp_, 1, false);
              if (dual_lp_->passModel(lp) != HighsStatus::kOk)
                {
                  dual_lp_.reset();
                  return false;
                }
            }
          // lambda costs b(x) = b - C x at this leader
          for (Index r = 0; r < n_ll; ++r)
            {
              Real c = view.rhs[r];
              for (const auto& e : view.C[r])
                if (e.first >= 0 && e.first < Index(leader.size()))
                  c -= e.second * leader[e.first];
              sel_cost_[r] = c;   // true cost only; the LP's objective is 0
            }
          // COMPLEMENTARY SLACKNESS WITH LP1's y.  Every optimal dual of the
          // original follower LP is complementary to every optimal y, so a
          // multiplier whose primal side is SLACK at LP1's y is 0 in all of
          // them: lambda_r for a strictly slack inequality row, mu_lb_j /
          // mu_ub_j for y_j strictly off that bound.  Fixing those to 0 is
          // therefore exact (it removes no optimal dual) whenever LP1's y is
          // optimal for the original LP -- which the value check below
          // verifies -- and it turns the selection into a small feasibility
          // problem on the optimal face (measured on ex9_0_100: the full
          // dual LP took 4.6 s / 13879 iterations, the restricted one 0.05 s
          // / 58).  If 0 lies outside a fixed multiplier's effective
          // box, no optimal dual is in the box at this y: refuse.
          {
            const HighsSolution& ls = foll_->getSolution();
            const std::vector<double>& yv = ls.col_value;
            const std::vector<double>& rv = ls.row_value;
            std::vector<double> lo(eff_dlo_.begin(), eff_dlo_.end());
            std::vector<double> hi(eff_dhi_.begin(), eff_dhi_.end());
            auto slack = [](double a, double b) {
              return std::fabs(a - b) > 1e-7 * (1.0 + std::fabs(b));
            };
            auto fix0 = [&](Index k) {
              lo[k] = std::max(lo[k], 0.0);
              hi[k] = std::min(hi[k], 0.0);
            };
            const HighsLp& llp = foll_->getLp();
            for (Index r = 0; r < n_ll && r < Index(rv.size()); ++r)
              {
                const double up = llp.row_upper_[r], dn = llp.row_lower_[r];
                if (up < kHighsInf && dn > -kHighsInf) continue;  // '='
                const double b = up < kHighsInf ? up : dn;
                if (slack(rv[r], b)) fix0(r);
              }
            for (Index p = 0; p < n_lb; ++p)
              {
                const Index v = data_.ll_var_with_lb_idxs[p];
                if (v < Index(yv.size()) &&
                    slack(yv[v], data_.primal_vars.lb(v)))
                  fix0(n_ll + p);
              }
            for (Index p = 0; p < n_ub; ++p)
              {
                const Index v = data_.ll_var_with_ub_idxs[p];
                if (v < Index(yv.size()) &&
                    slack(yv[v], data_.primal_vars.ub(v)))
                  fix0(n_ll + n_lb + p);
              }
            for (Index k = 0; k < n_duals; ++k)
              if (lo[k] > hi[k])
                {
                  if (dbg)
                    std::cerr << "[greedy-sel] a slack multiplier's effective "
                                 "box excludes 0; unselected duals ship\n";
                  return false;
                }
            dual_lp_->changeColsBounds(0, HighsInt(n_duals) - 1, lo.data(),
                                       hi.data());
          }
          give_budget(*dual_lp_, time_limit);
          const auto t_sel = std::chrono::steady_clock::now();
          optimize(*dual_lp_);
          const double sel_secs = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t_sel).count();
          if (dual_lp_->getModelStatus() != HighsModelStatus::kOptimal)
            {
              if (dbg)
                std::cerr << "[greedy-sel] dual LP not optimal ("
                          << dual_lp_->modelStatusToString(
                               dual_lp_->getModelStatus())
                          << "); unselected duals ship\n";
              return false;
            }
          // the TRUE dual objective of the found point
          const std::vector<double>& dv = dual_lp_->getSolution().col_value;
          Real dual_obj = Real(0);
          for (Index k = 0; k < n_duals && k < Index(dv.size()); ++k)
            if (dv[k] != 0.0) dual_obj += sel_cost_[k] * Real(dv[k]);
          const Real primal_val = -lp1_obj;
          const Real gap = std::fabs(dual_obj - primal_val);
          if (gap > Real(1e-6) * std::max(Real(1), std::fabs(primal_val)))
            {
              if (dbg)
                std::cerr << "[greedy-sel] value mismatch: dual LP "
                          << dual_obj << " vs follower " << primal_val
                          << "; unselected duals ship\n";
              return false;
            }
          const std::vector<double>& v = dual_lp_->getSolution().col_value;
          out.assign(v.begin(), v.end());
          apply_dom_shift(out);
          if (dbg)
            std::cerr << "[greedy-sel] selected an optimal dual inside the "
                         "effective box (value " << dual_obj << ", "
                      << sel_secs << "s, "
                      << dual_lp_->getInfo().simplex_iteration_count
                      << " iterations)\n";
          return true;
        }

void
BilevelGreedy::package_duals(const Highs& m, std::vector<Real>& out) const
        {
          const HighsSolution& sol = m.getSolution();
          const Index n_duals = data_.num_ll_duals();
          out.assign(n_duals, Real(0));

          // Model stationarity is  D^T lambda - lambda_lb + lambda_ub = d_l
          // with lambda >= 0 for <= rows.  The follower LP min (-d_l)^T y has
          // HiGHS KKT  -d_l = D^T y_H + z_H, so lambda = -y_H (row duals
          // negated) and lambda_lb = max(0, z_H), lambda_ub = max(0, -z_H).
          for (Index r = 0; r < data_.ll_num_primal_constraints; ++r)
            if (r < Index(sol.row_dual.size()))
              out[r] = -Real(sol.row_dual[r]);

          Index off = data_.ll_num_primal_constraints;
          for (Index p = 0; p < data_.ll_num_var_with_lb; ++p)
            {
              const Index v = data_.ll_var_with_lb_idxs[p];
              const Real rc = (v < Index(sol.col_dual.size()))
                ? Real(sol.col_dual[v]) : Real(0);
              out[off + p] = std::max(Real(0), rc);
            }
          off += data_.ll_num_var_with_lb;
          for (Index p = 0; p < data_.ll_num_var_with_ub; ++p)
            {
              const Index v = data_.ll_var_with_ub_idxs[p];
              const Real rc = (v < Index(sol.col_dual.size()))
                ? Real(sol.col_dual[v]) : Real(0);
              out[off + p] = std::max(Real(0), -rc);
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
          apply_dom_shift(out);
        }

void
BilevelGreedy::apply_dom_shift(std::vector<Real>& out) const
        {
          for (const Shift& s : dom_shift_resolved_)
            {
              if (s.dual >= Index(out.size())) continue;
              const Real mu = out[s.dual];
              if (!(mu > Real(0))) continue;
              out[s.row] += mu * s.w;
              out[s.dual] = Real(0);
            }
        }

    } // namespace greedy
  } // namespace core
} // namespace highs::bilevel
