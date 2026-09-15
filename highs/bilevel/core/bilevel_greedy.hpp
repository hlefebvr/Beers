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
///          * OPTIMAL follower completion (run_follower_completion,
///            HBS_FOLLOWER_COMPLETION) -- the completion above takes whatever
///            follower vertex HiGHS returns; this one adds a second LP that
///            SEARCHES the follower's optimal face for a y satisfying the
///            upper-level rows.  It is the tie-break the coupling gate's
///            "a follower completion cannot satisfy them" assumes away.
///            The duals-from-LP1 / primal-from-LP2 pairing is sound; the
///            argument is on run_follower_completion and is not obvious.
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
        // `want_fc` arms the optimal-follower completion (see
        // run_follower_completion): it builds a SECOND, elastic LP alongside
        // the follower LP.  Default false, so a caller that does not ask for
        // it pays nothing -- not even the model build.
        BilevelGreedy(const Highs& src,
                       const TInstanceData& data,
                       const std::vector<DomShift>& dom_shift
                         = std::vector<DomShift>(),
                       bool want_fc = false)
          : data_(data), fc_wanted_(want_fc)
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

          // Up to two seeds: the supplied leader point (relaxation/node
          // completion -- the general primitive), and the all-lb corner (no
          // interdiction -- the proven start from which bound moves ADD
          // interdictions one at a time; the relaxation point is often
          // budget-saturated and single moves cannot escape it).  The corner
          // is a SWEEP seed and only the phases that sweep get it; see
          // `completion_corner` below for why COMPLETION does not.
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
          // The corner keeps its turn in the phases that SWEEP -- it is the
          // proven start for the interdiction family, where bound moves add
          // interdictions one at a time -- it just no longer pre-empts the
          // principled seed.  HBS_GREEDY_CORNER_FIRST=1 restores the old order.
          // MEASURED: the reorder ALONE is INERT on the three targets -- every
          // seed still reports TIME_LIMIT.  It is kept because serving the
          // feasible-by-construction seed first is right on its own terms, and
          // because it is what makes the budget change below reach that seed.
          const bool corner_first =
            ::highs::bilevel::util::hbs_env_on("HBS_GREEDY_CORNER_FIRST",
                                               false);
          // THE CORNER IS NOT A COMPLETION SEED.  Every argument for it is an
          // argument about the SWEEP: it is "the proven start from which bound
          // moves ADD interdictions one at a time; the relaxation point is
          // often budget-saturated and single moves cannot escape it".  That is
          // a hill-climb argument and it needs a hill climb to cash in.  A
          // COMPLETION is ONE follower LP with no moves at all, so at that
          // leader the corner is just an arbitrary point -- and, unlike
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
          const std::vector<Real>* full_seeds_relax_first[] =
            {&seed_relax, &seed_lb};
          const std::vector<Real>* full_seeds_corner_first[] =
            {&seed_lb, &seed_relax};
          const bool drop_corner =
            (phase_ == Phase::COMPLETION) && !completion_corner;
          // corner_first only has anything to order when the corner runs at all
          const std::vector<Real>* const* full_seeds =
            (corner_first && !drop_corner) ? full_seeds_corner_first
                                           : full_seeds_relax_first;
          const std::vector<Real>* sweep_seeds[] = {&resume_seed};
          const std::vector<Real>* const* seeds =
            (phase_ == Phase::SWEEP) ? sweep_seeds : full_seeds;
          const int n_seeds =
            (phase_ == Phase::SWEEP || drop_corner) ? 1 : 2;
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
                std::cerr << "[greedy-dbg] phase=" << int(phase_)
                          << " n_seeds=" << n_seeds << " si=" << si
                          << " time_cap=" << time_cap << " left=" << left
                          << " remaining=" << remaining << "\n";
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

        // =================================================================
        // OPTIMAL FOLLOWER COMPLETION  (HBS_FOLLOWER_COMPLETION)
        // =================================================================
        // Two LPs at a fixed leader x.  Where the plain completion above takes
        // whatever follower vertex HiGHS happens to return, this one SEARCHES
        // the follower's optimal face for a y that also satisfies the
        // upper-level rows.
        //
        //   LP1   phi(x) = min d_l^T y  over the lower-level rows at this x.
        //         That is the follower LP -- literally solve_follower(), the
        //         same model, so nothing is re-derived.  Keep its DUALS.
        //   LP2   min (total upper-level row violation) over y, subject to the
        //         lower-level rows AND d_l^T y <= phi(x) + tol, with elastic
        //         slacks on the coupling upper-level rows.
        //
        // If LP2's optimal violation is 0 then (x, y) is upper-level feasible
        // AND follower-optimal, i.e. bilevel feasible, and we emit it.
        //
        // WHY THIS EXISTS.  The greedy coupling gate disables the plain
        // completion whenever too many upper-level rows contain follower
        // variables, on the stated ground that "a follower completion cannot
        // satisfy them".  That is false under follower DEGENERACY: when the
        // follower LP has multiple optima, some follower-optimal y may satisfy
        // those rows even though an arbitrary one does not.  The plain
        // completion never tie-breaks, so it misses them; raising the gate was
        // measured and does NOT help (greedy still returns nothing).  The
        // tie-break is the fix, and LP2 is the tie-break.
        //
        // ---- SOUNDNESS OF THE PAIRING -- READ THIS BEFORE "FIXING" IT ----
        // The duals come from LP1 and the primal y from LP2.  They are two
        // different solves, and mixing a primal from one LP with a dual from
        // another is normally wrong.  Here it is not, and the reason is not
        // an approximation:
        //
        //   For a linear program, complementary slackness holds between ANY
        //   optimal primal and ANY optimal dual -- not merely between a
        //   matched pair.  Both attain the same objective value (strong
        //   duality), and the complementarity terms are exactly the gap
        //   between the primal and dual objectives, so a zero gap FORCES
        //   every term to vanish.  There is no "matched pair" requirement.
        //
        // So a lambda optimal for LP1 is complementary with LP2's y, PROVIDED
        // that y is genuinely optimal for LP1.  That proviso is what the
        // d_l^T y <= phi(x) + tol row enforces: LP2 may only move y inside
        // LP1's optimal face.
        //
        // The TOLERANCE is the one soft spot -- with tol > 0 the y is
        // optimal for LP1 only up to tol, so complementarity holds only up to
        // tol.  That is acceptable because it is not the last word:
        // addIncumbent independently re-certifies every candidate this
        // produces (complementarity AND original-space feasibility) and
        // rejects it if it does not hold.  We propose; the certifier decides.
        // tol cannot be zero -- LP1's own y satisfies the row only to within
        // the simplex's primal tolerance, and a zero-tolerance row could make
        // LP2 infeasible on nothing but round-off.
        //
        // Returns true and fills fc_primal()/fc_duals()/fc_obj() when the
        // completed point is upper-level feasible AND strictly better than
        // `incumbent`.
        bool
        run_follower_completion(const std::vector<Real>& leader0,
                                Real incumbent, Real time_cap,
                                const std::atomic<bool>* cancel = nullptr)
        {
          fc_lp1_secs_ = fc_lp2_secs_ = Real(0);
          fc_lp2b_secs_ = Real(0);
          fc_lead_phase_ = false;
          fc_hpr_secs_ = Real(0);
          fc_viol_ = Real(-1);
          fc_outcome_ = "not-run";
          fc_seed_used_ = "none";
          if (!ok_ || !fc_) return false;
          const bool dbg =
            ::highs::bilevel::util::hbs_env_on("HBS_FC_DEBUG", false);
          const auto t_all = std::chrono::steady_clock::now();
          const auto left_all = [&] {
            return time_cap - std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - t_all).count();
          };

          // HBS_FC_HPR_SEED: 0 = supplied leader only, 1 = HPR leader as a
          // FALLBACK (default), 2 = always try both and keep the better
          // objective.
          Index hpr_mode = Index(1);
          if (const char* m = std::getenv("HBS_FC_HPR_SEED"))
            hpr_mode = Index(std::atoi(m));

          // SEED 1: the leader we were handed (the root LP point).
          const bool got1 = try_leader(leader0, incumbent, left_all(), cancel,
                                       dbg);
          if (got1)
            {
              fc_seed_used_ = "root-lp";
              // Mode 1 stops here: on 3 of the 5 measured gains this seed is
              // the one that works, and the HPR LP would be pure added cost.
              if (hpr_mode != Index(2)) return true;
            }
          if (hpr_mode <= Index(0)) return got1;

          // SEED 2: a feasibility point of the high-point relaxation.  The
          // root LP point optimises the upper-level objective, which lands it
          // on a vertex where the follower's optimal face need not meet the
          // upper-level rows even when some other vertex's does (see
          // build_fc_model for the measured numbers).
          if (cancel && cancel->load(std::memory_order_relaxed)) return got1;
          // Snapshot seed 1's result: try_leader writes the fc_* outputs, so
          // a losing seed 2 must not be allowed to leave them half-overwritten.
          std::vector<Real> s1_primal, s1_duals;
          Real s1_obj = Real(0);
          bool s1_ul_ok = false;
          if (got1)
            { s1_primal = fc_primal_; s1_duals = fc_duals_; s1_obj = fc_obj_;
              s1_ul_ok = fc_lp1_ul_ok_; }

          std::vector<Real> hpr;
          const bool have_hpr = hpr_leader(left_all(), hpr);
          bool same = have_hpr && hpr.size() == leader0.size();
          for (size_t v = 0; same && v < hpr.size(); ++v)
            if (std::fabs(hpr[v] - leader0[v]) > Real(1e-9)) same = false;
          // Nothing to gain from re-running an identical leader.
          const bool got2 = have_hpr && !same
            && try_leader(hpr, incumbent, left_all(), cancel, dbg);

          if (got2 && (!got1 || fc_obj_ < s1_obj))
            { fc_seed_used_ = "hpr"; return true; }
          if (got1)
            { fc_primal_ = s1_primal; fc_duals_ = s1_duals; fc_obj_ = s1_obj;
              fc_lp1_ul_ok_ = s1_ul_ok; fc_seed_used_ = "root-lp";
              fc_outcome_ = "found"; return true; }
          if (!have_hpr) return false;
          if (same) fc_outcome_ = "hpr-seed-same-as-root";
          return false;
        }

        // One (x -> LP1 -> LP2 -> verdict) pass at a single leader.
        bool
        try_leader(const std::vector<Real>& leader0, Real incumbent,
                   Real time_cap, const std::atomic<bool>* cancel, bool dbg)
        {
          const auto t0 = std::chrono::steady_clock::now();
          const auto left = [&] {
            return time_cap - std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - t0).count();
          };

          // Same clamping the plain completion applies to its relaxation seed.
          std::vector<Real> leader(data_.ul_num_primal_vars, Real(0));
          for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
            {
              Real val = (v < Index(leader0.size())) ? leader0[v] : Real(0);
              if (is_integer_[v]) val = std::round(val);
              leader[v] = std::min(ub_[v], std::max(lb_[v], val));
            }

          // Leader-only UL rows first: no y can move them, so a violation
          // here rejects the LEADER outright and saves both LPs.
          for (Index r : fc_leader_only_)
            {
              const ULRow& row = ul_rows_[r];
              Real lhs = Real(0);
              for (const auto& t : row.terms)
                lhs += t.second * leader[t.first];
              const Real slack = lhs - row.rhs;
              if ((row.sense == '<' && slack > Real(1e-6)) ||
                  (row.sense == '>' && slack < -Real(1e-6)) ||
                  (row.sense == '=' && std::fabs(slack) > Real(1e-6)))
                {
                  fc_outcome_ = "leader-only-UL-row-violated";
                  if (dbg)
                    std::cerr << "[fc] leader-only UL row " << r
                              << " violated by " << slack << "\n";
                  return false;
                }
            }

          if (cancel && cancel->load(std::memory_order_relaxed))
            { fc_outcome_ = "cancelled"; return false; }

          // ---- LP1: the follower LP.  Keep its duals. -------------------
          std::vector<Real> y1;
          Real F1 = Real(0);
          bool feas1 = false;
          const auto t1 = std::chrono::steady_clock::now();
          const FollowerStatus st =
            solve_follower(leader, y1, F1, feas1, left());
          fc_lp1_secs_ += std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - t1).count();
          if (st != FollowerStatus::OK)
            {
              fc_outcome_ = (st == FollowerStatus::LEADER_REJECTED)
                ? "LP1-leader-rejected" : "LP1-abort";
              return false;
            }
          // Did the ARBITRARY follower vertex already satisfy the upper-level
          // rows?  This is the whole question the tie-break exists to answer,
          // so record the answer rather than inferring it: feas1 true means
          // LP2 contributes NOTHING at this leader and the credit belongs to
          // the seed; feas1 false with a zero-violation LP2 means the
          // tie-break is what produced the point.  Two independent
          // contributions, separately attributable.
          fc_lp1_ul_ok_ = feas1;
          const Real phi = ::highs::bilevel::util::hgs_obj_val(*foll_);
          // The duals belong to the solve foll_ is holding RIGHT NOW.  Read
          // them before anything else can touch that model.
          package_duals(*foll_, fc_duals_);

          std::vector<Real> y2;
          /// LP2 phase A's point, kept only when phase B is going to overwrite
          /// y2, so that a phase B which lands on a worse corner of the SAME
          /// face cannot cost us a candidate phase A had already earned
          std::vector<Real> y2_phase_a;
          if (fc_coupling_.empty())
            {
              // Nothing for LP2 to trade off -- every UL row is leader-only
              // and has already been checked.  The plain completion is
              // already exact here.
              y2 = y1;
              fc_outcome_ = "no-coupling-rows";
            }
          else
            {
              if (cancel && cancel->load(std::memory_order_relaxed))
                { fc_outcome_ = "cancelled"; return false; }
              // ---- LP2: minimise UL violation over the optimal face -----
              // HOW BIG MAY THIS TOLERANCE BE?  It is not a free parameter.
              // Every unit of slack allowed here is a unit of follower
              // SUBOPTIMALITY, and the duality gap it opens is exactly the
              // complementarity residual of the candidate we ship -- so the
              // acceptance gate's complementarity test
              // (<= mip_feasibility_tolerance, 1e-6) is a HARD CEILING on it.
              //
              // MEASURED, and this is how the ceiling was found: with a
              // relative 1e-7 and phi = -405, neos-933966_50_50 produced a
              // point with bound = 0, integrality = 0, row = 0 and
              // complementarity = 4.05e-05 -- i.e. exactly 1e-7 * 405, the
              // tolerance reappearing verbatim as the violation -- and was
              // rejected on that one number alone.
              //
              // So the tolerance must be ABSOLUTE, not relative to phi: the
              // gate it has to clear is absolute.  1e-9 is the floor, with a
              // 1e-13 relative term that only wakes up for very large phi,
              // where it covers round-off in the dot product itself (the row
              // recomputes d_l^T y in a different summation order than the
              // objective value it is compared against, so a strictly zero
              // tolerance could make LP2 infeasible on nothing but that).
              Real vf_tol = Real(1e-9);
              if (const char* t = std::getenv("HBS_FC_VF_TOL"))
                vf_tol = Real(std::atof(t));
              const Real rhs_vf =
                phi + std::max(vf_tol, Real(1e-13) * std::fabs(phi));
              for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
                {
                  ::highs::bilevel::util::hgs_lb(*fc_, v, leader[v]);
                  ::highs::bilevel::util::hgs_ub(*fc_, v, leader[v]);
                }
              ::highs::bilevel::util::hgs_rhs(*fc_, fc_vf_row_, rhs_vf);
              // Phase A state, restated every call rather than assumed: the
              // objective is the violation sum and the violation-budget row is
              // wide open.  Phase B below moves both.
              ::highs::bilevel::util::hgs_obj_coeffs(*fc_, fc_obj_viol_);
              set_viol_budget(::highs::bilevel::util::hgs_infinity());
              const Real lp2_budget = left();
              if (!(lp2_budget > Real(1e-4)))
                { fc_outcome_ = "LP2-no-budget"; return false; }
              give_budget(*fc_, lp2_budget);
              seed_fc_basis_from_lp1();
              ::highs::bilevel::util::hgs_update(*fc_);
              const auto t2 = std::chrono::steady_clock::now();
              ::highs::bilevel::util::hgs_optimize(*fc_);
              fc_lp2_secs_ += std::chrono::duration<Real>(
                std::chrono::steady_clock::now() - t2).count();
              if (::highs::bilevel::util::hgs_status(*fc_)
                    != MIPSolverExitCode::OPTIMAL)
                {
                  // LP2 cannot be infeasible in exact arithmetic -- LP1's own
                  // y is feasible for it with large enough slacks -- so this
                  // is a time limit or a numerical failure, about US.
                  fc_outcome_ = "LP2-not-optimal";
                  if (dbg)
                    std::cerr << "[fc] LP2 status "
                              << unsigned(::highs::bilevel::util::hgs_status(*fc_))
                              << "\n";
                  return false;
                }
              fc_viol_ = ::highs::bilevel::util::hgs_obj_val(*fc_);
              y2.assign(data_.ll_num_primal_vars, Real(0));
              for (Index j = 0; j < data_.ll_num_primal_vars; ++j)
                y2[j] = ::highs::bilevel::util::hgs_x(
                  *fc_, data_.ul_num_primal_vars + j);

              // ---- LP2 phase B: optimise the LEADER objective -------------
              // Phase A answers "is there a bilevel feasible y here at all?".
              // Once the answer is yes, ANY point of that face is accepted and
              // we were taking an arbitrary one -- but the face is generally
              // not a single point, and the upper level has a preference over
              // it.  Phase B spends it: minimise the LEADER objective subject
              // to the violation staying at its phase-A optimum.  That is a
              // LEXICOGRAPHIC refinement, so feasibility is never traded for
              // objective -- the point phase B returns is feasible exactly
              // when phase A's was.
              //
              // SOUNDNESS IS UNCHANGED, and it is worth saying why explicitly
              // because this is a third solve.  The duals still come from LP1
              // and the primal still comes from LP2, which is sound because
              // for an LP complementary slackness holds between ANY optimal
              // primal and ANY optimal dual (see the note on
              // run_follower_completion) -- there is no matched-pair
              // requirement.  The only proviso is that y stay optimal for
              // LP1, and the value-function row `d_l^T y <= phi + tol` is
              // untouched by phase B, so it still holds.  Phase B narrows the
              // feasible set further; it cannot leave LP1's optimal face.
              //
              // COST is one warm re-solve: same model, same basis, only the
              // objective row and one rhs move.  And it is only paid where it
              // can buy something -- a leader whose phase-A violation is
              // already above the per-row acceptance tolerance is going to be
              // rejected by evaluate_point regardless, so there is nothing to
              // optimise over and phase B is skipped.
              //
              // MEASURED NEUTRAL, so it ships OFF.  On the five instances the
              // follower completion produces a point for, LP2 only runs at all
              // on two -- eilA101-2_0_100 and tbfp-network_0_100 have ZERO
              // coupling rows, so there is no face to search.  On the two that
              // do (neos-933966_50_50, neos-934278_50_50) phase B FIRES
              // (lead_phase=1) in 6-7ms and returns the SAME objective as
              // phase A, 484405 and 468435 -- i.e. at those leaders the
              // zero-violation part of the follower's optimal face is already
              // at its leader-objective optimum.  Fires, costs nothing, buys
              // nothing on the population available here.  The mechanism is
              // sound and the substrate question is a set-level one, so the
              // knob is a one-character flip if a 434-instance run disagrees.
              const bool leader_obj =
                ::highs::bilevel::util::hbs_env_on("HBS_FC_LP2_LEADER_OBJ",
                                                   false);
              if (leader_obj && fc_viol_ <= Real(1e-6) && left() > Real(1e-4))
                {
                  y2_phase_a = y2;   // keep the point phase A earned
                  set_viol_budget(std::max(fc_viol_, Real(0)) + Real(1e-9));
                  ::highs::bilevel::util::hgs_obj_coeffs(*fc_, fc_obj_lead_);
                  give_budget(*fc_, left());
                  ::highs::bilevel::util::hgs_update(*fc_);
                  const auto t3 = std::chrono::steady_clock::now();
                  ::highs::bilevel::util::hgs_optimize(*fc_);
                  fc_lp2b_secs_ += std::chrono::duration<Real>(
                    std::chrono::steady_clock::now() - t3).count();
                  // A failed phase B costs us the refinement, nothing else:
                  // phase A's y2 is already in hand and is still a perfectly
                  // good candidate, so fall through with it.
                  if (::highs::bilevel::util::hgs_status(*fc_)
                        == MIPSolverExitCode::OPTIMAL)
                    {
                      for (Index j = 0; j < data_.ll_num_primal_vars; ++j)
                        y2[j] = ::highs::bilevel::util::hgs_x(
                          *fc_, data_.ul_num_primal_vars + j);
                      fc_lead_phase_ = true;
                    }
                  else if (dbg)
                    std::cerr << "[fc] LP2 phase B status "
                              << unsigned(::highs::bilevel::util::hgs_status(*fc_))
                              << " -- keeping the phase A point\n";
                }
            }

          // The verdict is the UL check itself, not LP2's objective: the
          // objective is a SUM over rows while the acceptance test the rest
          // of this file uses is PER ROW at 1e-6, and it is that test a
          // candidate has to pass.
          Real F = Real(0);
          if (!evaluate_point(leader, y2, F))
            {
              // Phase B optimises over a face whose TOTAL violation is capped,
              // while the acceptance test is PER ROW -- so in principle it can
              // redistribute a residual onto one row and fail a test phase A
              // passed.  Phase B is a refinement and must never cost a
              // candidate, so fall back to the point phase A produced.
              if (!y2_phase_a.empty()
                  && evaluate_point(leader, y2_phase_a, F))
                {
                  y2 = y2_phase_a;
                  fc_lead_phase_ = false;
                  if (dbg)
                    std::cerr << "[fc] LP2 phase B point fails the per-row UL "
                                 "check; falling back to phase A\n";
                }
              else
                {
                  fc_outcome_ = "UL-infeasible";
                  if (dbg)
                    std::cerr << "[fc] LP2 violation " << fc_viol_
                              << " but the per-row UL check still fails\n";
                  return false;
                }
            }
          if (!(F < incumbent - Real(1e-6) * std::max(Real(1),
                                                      std::fabs(incumbent))))
            {
              fc_outcome_ = "not-improving";
              return false;
            }

          fc_primal_.assign(data_.num_primal_vars, Real(0));
          for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
            fc_primal_[v] = leader[v];
          for (Index j = 0; j < data_.ll_num_primal_vars; ++j)
            fc_primal_[data_.ul_num_primal_vars + j] = y2[j];
          fc_obj_ = F;
          fc_outcome_ = "found";
          if (dbg)
            std::cerr << "[fc] phi=" << phi << " viol=" << fc_viol_
                      << " F=" << F << " lp1_ul_ok=" << fc_lp1_ul_ok_
                      << " lead_phase=" << fc_lead_phase_
                      << " lp1=" << fc_lp1_secs_
                      << "s lp2=" << fc_lp2_secs_
                      << "s lp2b=" << fc_lp2b_secs_ << "s\n";
          return true;
        }

        const std::vector<Real>& fc_primal() const { return fc_primal_; }
        const std::vector<Real>& fc_duals()  const { return fc_duals_; }
        Real fc_obj() const { return fc_obj_; }
        Real fc_lp1_secs() const { return fc_lp1_secs_; }
        Real fc_lp2_secs() const { return fc_lp2_secs_; }
        /// wall spent in LP2's leader-objective phase B
        Real fc_lp2b_secs() const { return fc_lp2b_secs_; }
        /// whether phase B ran to optimality and supplied the shipped y
        bool fc_lead_phase() const { return fc_lead_phase_; }
        Real fc_hpr_secs() const { return fc_hpr_secs_; }
        Real fc_violation() const { return fc_viol_; }
        /// True when LP1's own (arbitrary) follower vertex ALREADY satisfied
        /// the upper-level rows at the winning seed -- i.e. LP2's tie-break
        /// contributed nothing and the SEED is what produced the point.
        bool fc_lp1_ul_ok() const { return fc_lp1_ul_ok_; }
        const char* fc_outcome() const { return fc_outcome_; }
        /// which leader seed produced the candidate ("root-lp" / "hpr")
        const char* fc_seed_used() const { return fc_seed_used_; }
        /// Coupling UL rows -- the ones LP2 makes elastic.
        Index fc_num_elastic() const { return Index(fc_coupling_.size()); }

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

          // Built from the SAME src snapshot and the SAME row view as the
          // follower LP above, so LP1 and LP2 cannot drift apart.  Only when
          // the caller armed it.
          if (fc_wanted_)
            build_fc_model(src, view);
        }

        // ---------------------------------------------------------------
        // LP2 of the optimal-follower completion: minimise total upper-level
        // row violation over the follower-OPTIMAL face at a fixed leader.
        //
        //   min  sum_r s_r
        //   s.t. lower-level rows at this x        (same rows as LP1)
        //        d_l^T y <= phi(x) + tol           (the value-function row)
        //        coupling UL rows, elastic in s_r
        //        y in its box,  s >= 0
        //
        // Only COUPLING upper-level rows -- those that actually contain
        // follower columns -- get a slack, and only they are carried here at
        // all.  A leader-only UL row's activity is decided by x alone, so no
        // choice of y can move it; run_follower_completion checks those
        // directly and gives up on the leader when one is violated.  That is
        // not an approximation, it is the same test with the LP removed from
        // in front of it, and on the large models it is the difference
        // between one slack column per UL row and one per coupling row.
        //
        // Structure is FIXED; per invocation only the leader column bounds
        // and the value-function row's rhs move.
        // ---------------------------------------------------------------
        void
        build_fc_model(const Highs& src,
                       const ::highs::bilevel::util::LLRowView& view)
        {
          const Index ul_rows = data_.ul_num_primal_constraints;
          const Index n_ll    = data_.ll_num_primal_constraints;
          const Index n_prim  = data_.num_primal_vars;

          // Split the UL rows.  `terms` is global-indexed, so a follower
          // column is exactly one with index >= ul_num_primal_vars.
          fc_coupling_.clear();
          fc_leader_only_.clear();
          for (Index r = 0; r < Index(ul_rows_.size()); ++r)
            {
              bool has_y = false;
              for (const auto& t : ul_rows_[r].terms)
                if (t.first >= data_.ul_num_primal_vars) { has_y = true; break; }
              (has_y ? fc_coupling_ : fc_leader_only_).push_back(r);
            }

          fc_.reset(new Highs());
          ::highs::bilevel::util::hgs_init(*fc_);
          ::highs::bilevel::util::hgs_param(*fc_,
            highs::bilevel::util::SolverIntParam::OUTPUT_FLAG, IntValue(0),
            false);
          // single-threaded, like the follower LP: this can run on a side
          // lane concurrently with PADM's root portfolio
          ::highs::bilevel::util::hgs_param(*fc_,
            highs::bilevel::util::SolverIntParam::NUM_THREADS, IntValue(1),
            false);

          // --- columns: the primal block verbatim, then one slack per
          // elastic row.  An '=' coupling row needs two rows but SHARES one
          // slack, so the slack count is the coupling-row count.
          {
            const Index n_slack = Index(fc_coupling_.size());
            std::vector<double> lbs, ubs;
            std::vector<char> types;
            lbs.reserve(n_prim + n_slack);
            ubs.reserve(n_prim + n_slack);
            types.assign(n_prim + n_slack,
                         ::highs::bilevel::util::hgs_continuous());
            for (Index v = 0; v < n_prim; ++v)
              {
                lbs.push_back(::highs::bilevel::util::hgs_lb(src, v));
                ubs.push_back(::highs::bilevel::util::hgs_ub(src, v));
              }
            for (Index k = 0; k < n_slack; ++k)
              {
                lbs.push_back(Real(0));
                ubs.push_back(::highs::bilevel::util::hgs_infinity());
              }
            ::highs::bilevel::util::hgs_add_vars(*fc_, n_prim + n_slack, lbs,
                                                 ubs, types);
            ::highs::bilevel::util::hgs_update(*fc_);
            // TWO objectives over the SAME columns, both built here so the
            // phases below only ever swap a prepared vector in:
            //   viol  sum of the elastic slacks  -- phase A, feasibility
            //   lead  the upper-level objective  -- phase B, quality
            // The leader block of `lead` is a constant at a pinned x; it is
            // carried anyway so the vector is literally the F that
            // evaluate_point computes, with no second derivation to drift.
            fc_obj_viol_.assign(n_prim + n_slack, Real(0));
            for (Index k = 0; k < n_slack; ++k)
              fc_obj_viol_[n_prim + k] = Real(1);
            fc_obj_lead_.assign(n_prim + n_slack, Real(0));
            for (Index v = 0; v < n_prim; ++v)
              fc_obj_lead_[v] = ul_obj_[v];
            ::highs::bilevel::util::hgs_obj_coeffs(*fc_, fc_obj_viol_);
            ::highs::bilevel::util::hgs_update(*fc_);
          }

          // --- rows, batched (per-row addRow is O(num_row) inside HiGHS, and
          // these models reach tens of thousands of rows)
          std::vector<int> begins, cols;
          std::vector<double> vals;
          std::vector<char> senses;
          std::vector<double> rhs;
          std::vector<std::string> names;
          const auto open_row = [&] { begins.push_back(int(cols.size())); };

          for (Index r = 0; r < n_ll; ++r)
            {
              open_row();
              for (const auto& e : view.D[r]) { cols.push_back(e.first); vals.push_back(e.second); }
              for (const auto& e : view.C[r]) { cols.push_back(e.first); vals.push_back(e.second); }
              senses.push_back(
                ::highs::bilevel::util::hgs_constr_sense(src, ul_rows + r));
              rhs.push_back(view.rhs[r]);
            }

          // the value-function row, over the SAME objective vector the
          // follower LP minimises (leader columns included -- they are pinned
          // to the same x in both LPs, so their contribution is the same
          // constant on both sides of the inequality).  rhs set per call.
          fc_vf_row_ = Index(senses.size());
          open_row();
          for (Index v = 0; v < n_prim; ++v)
            if (foll_obj_all_[v] != Real(0))
              { cols.push_back(v); vals.push_back(foll_obj_all_[v]); }
          senses.push_back('<');
          rhs.push_back(Real(0));

          // The violation-BUDGET row, `sum_k s_k <= bound`.  Phase A leaves it
          // wide open (bound = +inf, so it is not even a constraint); phase B
          // closes it onto phase A's optimum, which is what makes the leader
          // objective a lexicographic REFINEMENT rather than a trade.  Built
          // here because the structure of this model is fixed and only rhs
          // values move per call.
          fc_viol_row_ = Index(senses.size());
          open_row();
          for (Index k = 0; k < Index(fc_coupling_.size()); ++k)
            { cols.push_back(n_prim + k); vals.push_back(Real(1)); }
          senses.push_back('<');
          rhs.push_back(::highs::bilevel::util::hgs_infinity());

          for (Index k = 0; k < Index(fc_coupling_.size()); ++k)
            {
              const ULRow& row = ul_rows_[fc_coupling_[k]];
              const Index s = n_prim + k;
              // '<':  a^T z - s <= rhs      '>':  a^T z + s >= rhs
              // '=':  BOTH of the above, sharing s -- so s bounds |violation|
              const bool want_le = (row.sense != '>');
              const bool want_ge = (row.sense != '<');
              if (want_le)
                {
                  open_row();
                  for (const auto& t : row.terms) { cols.push_back(t.first); vals.push_back(t.second); }
                  cols.push_back(s); vals.push_back(Real(-1));
                  senses.push_back('<');
                  rhs.push_back(row.rhs);
                }
              if (want_ge)
                {
                  open_row();
                  for (const auto& t : row.terms) { cols.push_back(t.first); vals.push_back(t.second); }
                  cols.push_back(s); vals.push_back(Real(1));
                  senses.push_back('>');
                  rhs.push_back(row.rhs);
                }
            }

          ::highs::bilevel::util::hgs_add_constrs(
            *fc_, Index(senses.size()), int(cols.size()), begins, cols, vals,
            senses, rhs, names);
          ::highs::bilevel::util::hgs_update(*fc_);
          fc_num_rows_ = Index(senses.size());
          fc_num_cols_ = n_prim + Index(fc_coupling_.size());

          // ---- the HPR seed model (built here, solved lazily) ------------
          // The leader point this heuristic is handed is the root LP's, which
          // minimises the UPPER-level objective.  That is not the only leader
          // worth trying, and measurably not the best one: on
          // neos-933966_50_50 the upper-objective-optimal leader leaves a
          // residual violation of 12 (LP2's optimum, matching an external
          // value-function oracle to 7 digits), while the leader from a
          // plain FEASIBILITY point of the high-point relaxation leaves 0 --
          // the same instance, a different vertex of the same polyhedron.
          // Same story on neos-934278_50_50 (8 against 0).
          //
          // So keep a zero-objective LP over the FULL high-point relaxation
          // (all upper- and lower-level rows, original boxes) as a second
          // leader source.  Solved at most once per solve, and only when the
          // supplied leader has already failed, so instances that succeed at
          // the root point never pay for it.
          if (::highs::bilevel::util::hbs_env_on("HBS_FC_HPR_SEED", true) ||
              (std::getenv("HBS_FC_HPR_SEED") &&
               std::atoi(std::getenv("HBS_FC_HPR_SEED")) > 0))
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
                  lbs[v] = ::highs::bilevel::util::hgs_lb(src, v);
                  ubs[v] = ::highs::bilevel::util::hgs_ub(src, v);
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
                  hs.push_back(::highs::bilevel::util::hgs_constr_sense(
                    src, ul_rows + r));
                  hr.push_back(view.rhs[r]);
                }
              ::highs::bilevel::util::hgs_add_constrs(
                *fc_hpr_, Index(hs.size()), int(hc.size()), hb, hc, hv, hs,
                hr, names);
              ::highs::bilevel::util::hgs_update(*fc_hpr_);
            }
        }

        /// Open or close the violation-BUDGET row `sum_k s_k <= bound`.
        /// NOT via hgs_rhs: "wide open" means bound = +inf, which makes the
        /// row FREE, and hgs_rhs starts by reading the row's SENSE back out of
        /// its bounds -- a free row has none, and hgs_constr_sense throws
        /// ("free row has no sense/rhs representation").  The row's sense is
        /// ours and fixed, so set the bound the sense implies directly.
        void set_viol_budget(Real bound)
        {
          if (fc_viol_row_ < Index(0)) return;
          ::highs::bilevel::util::hgs_check(
            fc_->changeRowBounds(HighsInt(fc_viol_row_),
                                 -::highs::bilevel::util::hgs_infinity(),
                                 bound),
            "fc violation budget");
        }

        // ---------------------------------------------------------------
        // Warm-start LP2 from LP1's basis (the FIRST time only).
        //
        // LP2 is LP1 with columns and rows APPENDED -- the same n_prim
        // columns in the same order, the same n_ll lower-level rows in the
        // same order, then the elastic slacks, the value-function row and the
        // elastic rows.  That is exactly the shape a basis extends over: keep
        // LP1's statuses verbatim, make every appended column NONBASIC at its
        // lower bound (the slacks start at 0, which is where LP1's own point
        // puts them) and every appended row's logical BASIC.
        //
        // IT IS A VALID BASIS, by counting and by structure.  LP1's basis has
        // exactly n_ll basic variables; the appended rows contribute one basic
        // logical each, giving n_ll + (fc_num_rows_ - n_ll) = fc_num_rows_,
        // which is what LP2 needs.  The basis matrix is block triangular --
        // the appended rows are covered by their own logicals -- so it is
        // nonsingular whenever LP1's was.  It is not necessarily primal
        // FEASIBLE (an elastic row's logical can start out of bounds, which is
        // precisely the violation phase A exists to remove), and that is fine:
        // a basis is a starting point, not a solution.
        //
        // ONCE only.  From the second call on, fc_ is holding its own basis
        // from the previous leader, which is strictly closer than LP1's -- the
        // two models differ by more rows than two leaders differ by.
        // HBS_FC_LP2_WARMSTART=0 leaves LP2 cold.
        void
        seed_fc_basis_from_lp1()
        {
          if (fc_basis_seeded_ || !fc_ || !foll_) return;
          fc_basis_seeded_ = true;
          if (!::highs::bilevel::util::hbs_env_on("HBS_FC_LP2_WARMSTART", true))
            return;
          const HighsBasis& b1 = foll_->getBasis();
          if (!b1.valid) return;
          const Index n_prim = data_.num_primal_vars;
          const Index n_ll   = data_.ll_num_primal_constraints;
          if (Index(b1.col_status.size()) != n_prim ||
              Index(b1.row_status.size()) != n_ll)
            return;   // not the model we think it is; leave LP2 cold
          HighsBasis b2;
          b2.col_status = b1.col_status;
          b2.col_status.resize(fc_num_cols_, HighsBasisStatus::kLower);
          b2.row_status = b1.row_status;
          b2.row_status.resize(fc_num_rows_, HighsBasisStatus::kBasic);
          b2.valid = true;
          // left alien: HiGHS then factors and repairs it rather than trusting
          // us, which is the right contract for a basis assembled by hand
          fc_->setBasis(b2, "fc-lp2-from-lp1");
        }

        // The leader coordinates of a FEASIBILITY point of the high-point
        // relaxation, solved on first use and cached.  Returns false when
        // there is no such model, the solve fails, or the HPR is infeasible
        // (which would mean the whole instance is).
        bool
        hpr_leader(Real time_limit, std::vector<Real>& out)
        {
          if (!fc_hpr_) return false;
          if (fc_hpr_done_) { out = fc_hpr_leader_; return !out.empty(); }
          fc_hpr_done_ = true;
          if (!(time_limit > Real(1e-4))) return false;
          give_budget(*fc_hpr_, time_limit);
          ::highs::bilevel::util::hgs_update(*fc_hpr_);
          const auto t0 = std::chrono::steady_clock::now();
          ::highs::bilevel::util::hgs_optimize(*fc_hpr_);
          fc_hpr_secs_ = std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - t0).count();
          if (::highs::bilevel::util::hgs_status(*fc_hpr_)
                != MIPSolverExitCode::OPTIMAL)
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
        bool warm_enabled_ = true;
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
        /// Moves verified by a real follower solve per sweep round
        /// (HBS_GREEDY_PRICE_K, 0 = exhaustive sweep).
        Count price_k_ = Count(8);
        Phase phase_ = Phase::FULL;
        bool have_deadline_ = false;
        std::chrono::steady_clock::time_point deadline_{};
        /// Best leader reached by the completion phase, for a later SWEEP.
        std::vector<Real> resume_leader_;
        std::vector<Real> rc_;                       //< leader reduced costs
        std::vector<std::pair<Index, Real>> moves_;  //< this round's candidates
        Real ul_ll_ratio_ = Real(0);
        bool ul_ll_proportional_ = false;
        std::vector<Real> best_primal_;
        std::vector<Real> best_duals_;
        Real best_obj_ = Real(0);

        // ---- optimal follower completion (see run_follower_completion) ----
        /// armed by the constructor; nothing below is built when false
        bool fc_wanted_ = false;
        /// the follower LP's objective over ALL primal columns, in HiGHS MIN
        /// convention.  Shared by LP1 and LP2 so the sign is derived once.
        std::vector<Real> foll_obj_all_;
        std::unique_ptr<Highs> fc_;
        /// zero-objective LP over the full high-point relaxation; supplies
        /// the second leader seed.  Solved at most once, lazily.
        std::unique_ptr<Highs> fc_hpr_;
        bool fc_hpr_done_ = false;
        std::vector<Real> fc_hpr_leader_;
        Real fc_hpr_secs_ = Real(0);
        const char* fc_seed_used_ = "none";
        bool fc_lp1_ul_ok_ = false;
        /// UL rows that contain follower columns -- elastic in LP2, one
        /// slack column each (an '=' row spends two LP2 rows on that slack).
        std::vector<Index> fc_coupling_;
        /// UL rows that do not: decided by x alone, checked without an LP.
        std::vector<Index> fc_leader_only_;
        /// index of the value-function row in fc_ (its rhs moves per call)
        Index fc_vf_row_ = Index(-1);
        /// index of the violation-BUDGET row `sum_k s_k <= bound`: +inf in
        /// LP2 phase A, phase A's optimum in phase B (see try_leader)
        Index fc_viol_row_ = Index(-1);
        /// fc_'s two prepared objectives: the violation sum (phase A) and the
        /// upper-level objective (phase B)
        std::vector<Real> fc_obj_viol_, fc_obj_lead_;
        /// fc_'s dimensions, for the LP1 -> LP2 basis extension
        Index fc_num_rows_ = Index(0), fc_num_cols_ = Index(0);
        bool fc_basis_seeded_ = false;
        /// wall spent in LP2 phase B, and whether it produced the shipped y
        Real fc_lp2b_secs_ = Real(0);
        bool fc_lead_phase_ = false;
        std::vector<Real> fc_primal_;
        std::vector<Real> fc_duals_;
        Real fc_obj_ = Real(0);
        Real fc_lp1_secs_ = Real(0);
        Real fc_lp2_secs_ = Real(0);
        /// LP2's optimal total violation, or -1 when LP2 did not run
        Real fc_viol_ = Real(-1);
        /// why the last invocation ended the way it did (diagnostics)
        const char* fc_outcome_ = "not-run";
      };

    } // namespace greedy
  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_BILEVEL_GREEDY_CCT
