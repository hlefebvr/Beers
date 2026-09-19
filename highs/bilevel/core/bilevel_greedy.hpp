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
///         Search: the COMPLETION -- evaluate the follower response at a
///         supplied leader point (the relaxation/node point); works for any
///         leader.  ONE follower LP, whose duals complete the KKT point.
///         A fallback leader seed off the high-point relaxation is tried when
///         the supplied one yields nothing (see hpr_leader).
///
///         It used to carry a second half -- a bound-move hill climb that
///         repeatedly moved the single finitely-bounded leader variable most
///         improving the upper-level objective -- and a conditional second LP
///         over the follower's optimal face (the "LP2 tie-break").  Both were
///         measured and neither paid; both are deleted.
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
        //
        BilevelGreedy(const Highs& src,
                       const TInstanceData& data,
                       const std::vector<DomShift>& dom_shift
                         = std::vector<DomShift>())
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

        // usable on any LP-LP bilevel (needs a lower level to respond to)
        bool ok() const { return ok_; }

        /// A full primal point (x AND y, in the KKT model's column order) to
        /// warm-start the FIRST follower solve from.  The caller has one: the
        /// root LP point the hook publishes carries the follower coordinates
        /// as well as the leader ones, and it satisfies the lower-level rows
        /// at its own x, so at seed_relax it is a feasible point of the
        /// follower LP rather than a guess.  Ignored once the first solve has
        /// happened -- from then on the model's own basis is strictly better,
        /// and setSolution would destroy it.
        void set_warm_point(const std::vector<Real>& xy)
        {
          if (foll_solves_ == Count(0)) warm_xy_ = xy;
        }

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
        // the root bound) in ~12s.  Pass -inf (the default) to search the
        // whole budget.
        //
        // What this engine does is the COMPLETION: the follower's response at
        // a given leader, ONE LP per seed.  That is what earns the wins on
        // large pure-continuous models, where it often lands on the root
        // bound outright (ex9_0_100, sing44_0_100, atlanta-ip_0_100).
        //
        // It used to have a second half -- a bound-move hill climb over the
        // finitely-bounded leader columns, 2*|cand_| follower LPs per
        // committed move.  Measured over the full curated set it cost 248.9 s
        // for 33 fires, 95% of it on fires that improved nothing, and its
        // four improvements did not survive a re-run with it disabled.  It is
        // gone; only the completion remains.

        /// Hard WALL deadline for every LP this object solves, as a steady_clock
        /// point.  Set once per run() from the solver's own remaining time.
        ///
        /// Without it the LPs are never actually bounded by the time we have
        /// left.  `budget` below comes from heur_budget(), which is denominated
        /// in DET PSEUDO-SECONDS (ticks), while HiGHS compares its time_limit
        /// against a WALL clock -- and determinism.md documents the calibration
        /// tolerance as "a budget calibrated to T seconds lands within roughly
        /// 3x of T".  Adding a tick quantity to a wall one and handing the sum
        /// to HiGHS is therefore an allowance that can be several times the
        /// wall time actually remaining.  Measured: with the pool ceiling
        /// lifted, cuanza and jarama were still inside the root heuristics when
        /// a hard kill fired at 700s on -t 300 solves.
        ///
        /// So the tick budget still decides how much EFFORT to spend -- that
        /// part stays deterministic -- and this clamp only ever fires where the
        /// solve would otherwise run past the deadline, turning an overrun into
        /// a clean exit. A non-deterministic guard on a path that was going to
        /// break the contract anyway is the right trade.
        void set_wall_deadline(Real secs_left)
        {
          have_deadline_ = secs_left > Real(0);
          if (have_deadline_)
            deadline_ = std::chrono::steady_clock::now()
              + std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                  std::chrono::duration<Real>(secs_left));
        }



        bool
        run(const std::vector<Real>& leader0, Real incumbent, Real time_cap,
            const std::atomic<bool>* cancel = nullptr,
            Real target = -std::numeric_limits<Real>::infinity())
        {
          if (!ok_) return false;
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
              // leader columns, 0 upper-level constraints.  detect() already
              // applies exactly this finiteness test when it builds cand_;
              // fall back to the relaxation value where the corner does not
              // exist.
              seed_lb[v] = (lb_[v] > -Real(1e29)) ? lb_[v] : seed_relax[v];
            }

          Real best_F = Real(1e300);
          std::vector<Real> best_leader, best_foll;
          bool have_feasible = false;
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
          const bool drop_corner = !completion_corner;
          // corner_first only has anything to order when the corner runs at all
          const std::vector<Real>* const* seeds =
            (corner_first && !drop_corner) ? seeds_corner_first
                                           : seeds_relax_first;
          const int n_seeds = drop_corner ? 1 : 2;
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
              if (search_from(*seed, l, f, F, remaining, dbg, cancel) &&
                  F < best_F)
                {
                  best_F = F;
                  best_leader = l;
                  best_foll = f;
                  have_feasible = true;
                  take_pending_duals();
                }
              if (have_feasible && best_F <= target_)
                break;
            }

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
          if (!have_feasible
              && !fc_coupling_.empty()
              && ::highs::bilevel::util::hbs_env_on("HBS_FC_HPR_SEED", true)
              && !(cancel && cancel->load(std::memory_order_relaxed)))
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
                  if (search_from(hpr, l, f, F, hleft, dbg, cancel)
                      && F < best_F)
                    {
                      best_F = F;
                      best_leader = l;
                      best_foll = f;
                      have_feasible = true;
                      completion_seed_ = "hpr";
                      take_pending_duals();
                    }
                }
            }

          if (dbg)
            std::cout << "[greedy-dbg] overall best_F=" << best_F
                      << " have_feasible=" << have_feasible
                      << " incumbent=" << incumbent << "\n";
          if (!have_feasible) return false;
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

          best_obj_ = best_F;
          best_primal_.assign(data_.num_primal_vars, Real(0));
          for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
            best_primal_[v] = best_leader[v];
          for (Index j = 0; j < data_.ll_num_primal_vars; ++j)
            best_primal_[data_.ul_num_primal_vars + j] = best_foll[j];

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
              // best_foll is that same LP1's y.
              best_obj_ = best_F;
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

        // ---- completion diagnostics ------------------------------------
        /// which leader seed produced the completion ("root-lp" / "hpr")
        const char* completion_seed() const { return completion_seed_; }
        Real hpr_secs() const { return fc_hpr_secs_; }
        /// Upper-level rows that contain follower columns.  Zero means the
        /// HPR fallback seed can never run on this instance.
        Index fc_num_elastic() const { return Index(fc_coupling_.size()); }

      private:
        // Usable whenever there is a lower level to respond to.  Records the
        // finitely-bounded leader columns -- keyed off bounds, not declared
        // integrality, since LP-LP leaders are continuous.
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
              package_duals(*foll_, pending_duals_);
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
                        << " cand=" << cand_.size() << "\n";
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
          // single-threaded: greedy may run concurrently with PADM's root
          // portfolio, so keep its tiny LP off the shared work-stealing pool
          ::highs::bilevel::util::hgs_param(*foll_, highs::bilevel::util::SolverIntParam::NUM_THREADS,
                        IntValue(1), false);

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

        /// Promote the duals of the LP1 that produced the winning seed.  A
        /// COMPLETION is one follower LP at one leader, so these are the
        /// duals of the very solve whose primal we are about to ship.
        void take_pending_duals()
        {
          if (!have_pending_duals_) return;
          best_duals_ = pending_duals_;
          have_best_duals_ = true;
        }

        // ---- the HPR seed model (built and solved lazily) ----------------
        // The leader point the completion is handed is the root LP's, which
        // minimises the UPPER-level objective.  That is not the only leader
        // worth trying, and measurably not the best one: on
        // neos-933966_50_50 the upper-objective-optimal leader leaves a
        // residual upper-level violation of 12 (matching an external
        // value-function oracle to 7 digits), while the leader from a
        // plain FEASIBILITY point of the high-point relaxation leaves 0 --
        // the same instance, a different vertex of the same polyhedron.
        // Same story on neos-934278_50_50 (8 against 0).
        //
        // So keep a zero-objective LP over the FULL high-point relaxation
        // (all upper- and lower-level rows, original boxes) as a second
        // leader source.  Built and solved at most once per solve, and only
        // when the supplied leader has already failed, so instances that
        // succeed at the root point never pay for it.
        bool
        ensure_hpr_model()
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

        // The leader coordinates of a FEASIBILITY point of the high-point
        // relaxation, solved on first use and cached.  Returns false when
        // there is no such model, the solve fails, or the HPR is infeasible
        // (which would mean the whole instance is).
        bool
        hpr_leader(Real time_limit, std::vector<Real>& out)
        {
          if (fc_hpr_done_) { out = fc_hpr_leader_; return !out.empty(); }
          if (!(time_limit > Real(1e-4))) return false;
          if (!ensure_hpr_model()) return false;
          give_budget(*fc_hpr_, time_limit);
          ::highs::bilevel::util::hgs_update(*fc_hpr_);
          const auto t0 = std::chrono::steady_clock::now();
          ::highs::bilevel::util::hgs_optimize(*fc_hpr_);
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

        /// Give `m` `budget` seconds OF ITS OWN, on a model that is solved
        /// repeatedly.  See the long note in solve_follower_on: HiGHS reads
        /// options_.time_limit against the object's CUMULATIVE run clock, so
        /// a bare per-solve budget is a countdown that has already expired.
        void give_budget(Highs& m, Real budget) const
        {
          Real eff = budget;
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

        // Outcome of one follower solve.  Three cases, not two: a rejected
        // LEADER must not be confused with an exhausted BUDGET.
        enum class FollowerStatus { OK, LEADER_REJECTED, ABORT };

        FollowerStatus
        solve_follower(const std::vector<Real>& leader,
                         std::vector<Real>& foll_out, Real& F_out, bool& feas,
                         Real time_limit)
        { return solve_follower_on(*foll_, leader, foll_out, F_out, feas,
                                   time_limit); }

        // The same solve against an explicitly named follower model.  There
        // is only one such model today (foll_); the parameter exists so that
        // the duals and the primal can be traced to a NAMED solve, which is
        // what the optimal-follower completion's pairing argument rests on.
        FollowerStatus
        solve_follower_on(Highs& m, const std::vector<Real>& leader,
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
          ::highs::bilevel::util::hgs_optimize(m);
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

        // The upper level's verdict on a completed pair (x, y): F = cu^T x +
        // du^T y, and whether every UL row holds.  Factored out of
        // solve_follower unchanged so that the optimal-follower completion,
        // whose y comes from a different LP, is judged by exactly the same
        // test and the same 1e-6 row tolerance.
        bool
        evaluate_point(const std::vector<Real>& leader,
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
          package_duals(*foll_, best_duals_);
          return true;
        }

        // Read the follower duals off foll_'s CURRENT solution into `out`, in
        // KKT injection order [ ll-row lambda | ll-lb mu | ll-ub mu ], with
        // the C1.d dual aggregation applied.  Split out of extract_duals so
        // the optimal-follower completion can pair THESE duals (from its
        // LP1) with a follower primal that came from a DIFFERENT LP; see the
        // soundness note on run_follower_completion.  The caller owns the
        // contract that foll_ currently holds the solve whose duals it wants.
        void
        package_duals(const Highs& m, std::vector<Real>& out) const
        {
          const HighsSolution& sol = m.getSolution();
          const Index n_duals = data_.ll_num_primal_constraints
            + data_.ll_num_var_with_lb + data_.ll_num_var_with_ub;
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
          for (const Shift& s : dom_shift_resolved_)
            {
              if (s.dual >= Index(out.size())) continue;
              const Real mu = out[s.dual];
              if (!(mu > Real(0))) continue;
              out[s.row] += mu * s.w;
              out[s.dual] = Real(0);
            }
        }

        struct ULRow
        {
          char sense = '<';
          Real rhs = Real(0);
          std::vector<std::pair<Index, Real>> terms;   // global col, coeff
        };

        const TInstanceData& data_;
        bool ok_ = false;
        /// HBS_GREEDY_CUMULATIVE_CLOCK: read HiGHS's time_limit as the
        /// cumulative run clock it actually is (see give_budget)
        bool cumulative_clock_ = true;
        std::vector<Index> cand_;               // finitely-bounded leader cols
        std::vector<bool>  is_integer_;         // per UL column (declared)
        std::vector<Real>  lb_, ub_;           // UL column bounds
        std::unique_ptr<Highs> foll_;
        /// follower-LP solves done so far on foll_ -- the FIRST one is the
        /// cold one, and both first-solve levers below key off it
        Count foll_solves_ = Count(0);
        /// HBS_GREEDY_FOLL_PRESOLVE: 0 never, 1 first solve only, 2 always
        IntValue foll_presolve_mode_ = IntValue(1);
        /// what the option is actually set to right now on foll_
        bool foll_presolve_on_ = false;
        /// HBS_GREEDY_FOLL_WARMSTART
        bool warm_enabled_ = false;   // matches the ctor and the doc
        /// full primal point for the first solve (see set_warm_point)
        std::vector<Real> warm_xy_;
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
        bool have_deadline_ = false;
        std::chrono::steady_clock::time_point deadline_{};
        std::vector<Real> best_primal_;
        std::vector<Real> best_duals_;
        Real best_obj_ = Real(0);

        /// Duals of the LP1 that produced the winning COMPLETION seed, and
        /// whether best_duals_ already holds them.  Set here, the closing
        /// dual re-solve in run() is not needed at all -- one follower LP.
        std::vector<Real> pending_duals_;
        bool have_pending_duals_ = false;
        bool have_best_duals_ = false;
        /// which leader seed the completion's point came from
        const char* completion_seed_ = "root-lp";

        // ---- the completion's HPR fallback seed ---------------------------
        /// the follower LP's objective over ALL primal columns, in HiGHS MIN
        /// convention, derived once.
        std::vector<Real> foll_obj_all_;
        /// column bounds and lower-level row senses of the source model, kept
        /// so the HPR seed can be built LAZILY from the same snapshot the
        /// follower LP was built from.  Only filled when there are coupling
        /// rows, i.e. when the fallback seed can ever run.
        std::vector<Real> src_lb_, src_ub_;
        std::vector<char> ll_sense_;
        /// zero-objective LP over the full high-point relaxation; supplies
        /// the fallback leader seed.  Built and solved at most once, lazily.
        std::unique_ptr<Highs> fc_hpr_;
        bool fc_hpr_done_ = false;
        std::vector<Real> fc_hpr_leader_;
        Real fc_hpr_secs_ = Real(0);
        /// UL rows that contain follower columns.  With none, every
        /// follower-optimal y is UL feasible and a different leader cannot be
        /// the fix, so the HPR seed is skipped.
        std::vector<Index> fc_coupling_;
      };

    } // namespace greedy
  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_BILEVEL_GREEDY_CCT
