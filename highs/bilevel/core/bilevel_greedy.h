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

#ifndef HIGHS_BILEVEL_BILEVEL_GREEDY_H
#define HIGHS_BILEVEL_BILEVEL_GREEDY_H 1

#include <algorithm>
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
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/ll_row_view.hpp>

#include "lp_iface/LpSolverInterface.h"

namespace highs::bilevel
{
  namespace core
  {
    namespace greedy
    {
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
                       const highs::bilevel::util::InstanceData& data,
                       const std::vector<DomShift>& dom_shift
                         = std::vector<DomShift>());

        // usable on any LP-LP bilevel (needs a lower level to respond to)
        bool ok() const { return ok_; }

        /// Adopt the EFFECTIVE KKT bounds (KKT column order): the leader box
        /// and both the leader and follower columns of the follower LP and
        /// of the HPR fallback seed model (so its seeds stay consistent),
        /// plus the effective DUAL box (the dual block starting at
        /// `first_dual`) that select_duals selects inside.  They are model_
        /// bounds intersected with the presolved boxes, so already never
        /// looser; used verbatim.  A leader seed outside its effective box
        /// is then LEADER_REJECTED: it cannot be bilevel feasible.  Call
        /// between runs only (the engine runs on its own thread).  Returns
        /// the number of leader / follower columns that changed.
        void apply_column_bounds(const std::vector<Real>& lb,
                                 const std::vector<Real>& ub,
                                 Index first_dual,
                                 Index& n_leader, Index& n_follower);

        /// Dual-selection counters (see select_duals): candidates whose
        /// packaged duals were checked against the effective dual box, how
        /// many violated it, and of those how many were replaced by a
        /// selected optimal dual vs shipped unselected (fallback).
        Count sel_checked() const { return sel_checked_; }
        /// The user-solution gate's bound tolerance (the MIP's
        /// mip_feasibility_tolerance, applied absolutely -- see
        /// HighsMipSolver::solutionFeasible): a packaged dual that leaves
        /// the effective box by no more than this ships unselected, since
        /// the gate accepts it as it is.
        void set_gate_tolerance(Real tol) { gate_tol_ = tol; }
        /// The HPR fallback seed (try_hpr_fallback) answers with a DIFFERENT
        /// leader when the supplied one has no bilevel-feasible completion.
        /// Right for the root completion, wrong for a service that must
        /// respond to exactly the leader it is handed (the user heuristics'
        /// follower_response), which turns it off.  Default on.
        void set_hpr_fallback(bool on) { hpr_fallback_ = on; }
        /// Only the supplied leader is ever completed: the all-lower-bound
        /// corner seed (HBS_GREEDY_COMPLETION_CORNER) is never tried, so the
        /// answer is always the response at THAT leader.  For the user
        /// heuristics' follower_response.  Default off.
        void set_single_seed(bool on) { single_seed_ = on; }
        /// DETERMINISTIC budget of the next run(), in simplex ticks summed
        /// over every LP it solves (0 = none, the default): each solve is
        /// interrupted once the run's ticks reach it (a simplex-interrupt
        /// callback, as PadmReformulation::arm_tick_clamp), and the wall
        /// limit then only carries the run()'s time_cap / deadline safety
        /// net.  ticks_used() is what the last run() spent.
        void set_tick_budget(double ticks) { tick_budget_ = ticks; }
        double ticks_used() const { return ticks_run_; }
        Count sel_violated() const { return sel_violated_; }
        Count sel_ok() const { return sel_ok_; }
        Count sel_fallback() const { return sel_fallback_; }

        /// A full primal point (x AND y, in the KKT model's column order) to
        /// warm-start the FIRST follower solve from.  The caller has one: the
        /// root LP point the hook publishes carries the follower coordinates
        /// as well as the leader ones, and it satisfies the lower-level rows
        /// at its own x, so at seed_relax it is a feasible point of the
        /// follower LP rather than a guess.  Ignored once the first solve has
        /// happened -- from then on the model's own basis is strictly better,
        /// and setSolution would destroy it.
        void set_warm_point(const std::vector<Real>& xy);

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
        // finitely-bounded leader columns (the 2*|cand_| per-round cost note
        // here belonged to the deleted bound-move sweep), follower LPs per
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
        void set_wall_deadline(Real secs_left);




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

        bool
        run(const std::vector<Real>& leader0, Real incumbent, Real time_cap,
            Real target = -std::numeric_limits<Real>::infinity());

      private:

        using TimePoint = std::chrono::steady_clock::time_point;

        // What one run() accumulates while trying its seeds.  A struct rather than
        // four locals threaded through the phases below, so each phase's signature
        // says which part of the attempt it reads and which it writes.
        struct Attempt
        {
          std::vector<Real> best_leader;
          std::vector<Real> best_foll;
          // 1e300, NOT infinity: the value the local this replaces carried, and
      // it acts as a crude sanity ceiling -- a seed whose search_from returns
      // a finite but astronomical F (a degenerate/near-unbounded follower
      // objective can) is rejected by `F < best_F` rather than packaged as a
      // candidate.  Matches the companion sentinel in search_from.
      Real              best_F = Real(1e300);
          bool              have_feasible = false;
        };


        // run()'s phases.  Each carries the measured rationale for its own
        // gates.  The two seed phases are separate because their seeds differ
        // in KIND, not count: try_ready_seeds consumes seeds already in hand,
        // try_hpr_fallback solves an LP to produce one and only runs if those
        // failed.
        void
        try_ready_seeds(const std::vector<Real>* const* seeds, int n_seeds,
                  TimePoint t0, Real time_cap, bool dbg, Attempt& a);

        void
        try_hpr_fallback(Real incumbent, Real time_cap, TimePoint t0, bool dbg,
                     const std::vector<Real>& seed_relax, Attempt& a);

        bool
        finish(Attempt& a, Real incumbent, Real time_cap, TimePoint t0, bool dbg);

        // Usable whenever there is a lower level to respond to.  Records the
        // finitely-bounded leader columns -- keyed off bounds, not declared
        // integrality, since LP-LP leaders are continuous.
        bool
        detect(const Highs& src);

        // Completion + bound-move greedy from one leader seed.  Fills the
        // best (leader, follower, F) reached and returns whether any UL
        // feasible point was found.
        bool
        search_from(const std::vector<Real>& seed, std::vector<Real>& out_l,
                      std::vector<Real>& out_f, Real& out_F, Real time_cap,
                      bool dbg);

        // follower LP over the LL rows only, with the leader kept as fixed
        // columns (C-coefficients act as constants once the bounds pin them)
        void
        build_follower(const Highs& src);

        /// Promote the duals of the LP1 that produced the winning seed.  A
        /// COMPLETION is one follower LP at one leader, so these are the
        /// duals of the very solve whose primal we are about to ship.
        void take_pending_duals();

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
        ensure_hpr_model();

        // The leader coordinates of a FEASIBILITY point of the high-point
        // relaxation, solved on first use and cached.  Returns false when
        // there is no such model, the solve fails, or the HPR is infeasible
        // (which would mean the whole instance is).
        bool
        hpr_leader(Real time_limit, std::vector<Real>& out);

        /// The time limit of `m`'s next solve when it is given `budget`
        /// seconds OF ITS OWN, on a model that is solved repeatedly.  See
        /// the long note in solve_follower_on: HiGHS read options_.time_limit
        /// against the object's CUMULATIVE run clock, so a bare per-solve
        /// budget was a countdown that had already expired.  The LP
        /// interface's limit is per solve, which is that reading;
        /// HBS_GREEDY_CUMULATIVE_CLOCK=0 restores the old one (the budget
        /// less the seconds `m` has already solved for).
        double solve_time_limit(const LpSolverInterface& m, Real budget) const;

        // The duals shipped with the follower solve foll_ is holding right
        // now, at leader `leader`: package_duals, then -- when they leave
        // the effective dual box -- select_duals.
        void finish_duals(const std::vector<Real>& leader, Real time_limit,
                          std::vector<Real>& out);
        bool dual_violates_box(const std::vector<Real>& d) const;
        bool select_duals(const std::vector<Real>& leader, Real lp1_obj,
                          Real time_limit, std::vector<Real>& out);
        // C1.d aggregation onto the representative the KKT model kept
        // (the tail of package_duals, shared with select_duals).
        void apply_dom_shift(std::vector<Real>& out) const;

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
        solve_follower_on(LpSolverInterface& m, const std::vector<Real>& leader,
                         std::vector<Real>& foll_out, Real& F_out, bool& feas,
                         Real time_limit);

        // The upper level's verdict on a completed pair (x, y): F = cu^T x +
        // du^T y, and whether every UL row holds.  Factored out of
        // solve_follower unchanged so that the optimal-follower completion,
        // whose y comes from a different LP, is judged by exactly the same
        // test and the same 1e-6 row tolerance.
        bool
        evaluate_point(const std::vector<Real>& leader,
                       const std::vector<Real>& foll, Real& F_out) const;

        // follower LP duals for the best leader, in KKT injection order:
        // [ ll-row duals | ll-lb-bound duals | ll-ub-bound duals ]
        // Returns false when the re-solve does not come back feasible.
        bool
        extract_duals(const std::vector<Real>& leader, Real time_limit,
                      std::vector<Real>& foll_out, Real& F_out);

        // Read the follower duals off foll_'s CURRENT solution into `out`, in
        // KKT injection order [ ll-row lambda | ll-lb mu | ll-ub mu ], with
        // the C1.d dual aggregation applied.  Split out of extract_duals so
        // the optimal-follower completion can pair THESE duals (from its
        // LP1) with a follower primal that came from a DIFFERENT LP; see the
        // soundness note on run_follower_completion.  The caller owns the
        // contract that foll_ currently holds the solve whose duals it wants.
        void
        package_duals(const LpSolverInterface& m, std::vector<Real>& out) const;

        struct ULRow
        {
          char sense = '<';
          Real rhs = Real(0);
          std::vector<std::pair<Index, Real>> terms;   // global col, coeff
        };

        const highs::bilevel::util::InstanceData& data_;
        // LP backend of every LP built here (aux_lp_backend of src).
        LpBackendKind backend_;
        bool ok_ = false;
        /// HBS_GREEDY_CUMULATIVE_CLOCK: read HiGHS's time_limit as the
        /// cumulative run clock it actually is (see give_budget)
        bool cumulative_clock_ = true;
        std::vector<bool>  is_integer_;         // per UL column (declared)
        std::vector<Real>  lb_, ub_;           // UL column bounds
        bool               eff_bounds_ = false; // apply_column_bounds ran
        // effective DUAL box (KKT dual-block order), empty = none adopted
        std::vector<Real>  eff_dlo_, eff_dhi_;
        std::unique_ptr<LpSolverInterface> dual_lp_;  // select_duals, persistent
        std::vector<Real>  sel_cost_;           // its TRUE objective (see there)
        Real               gate_tol_ = Real(1e-6);
        bool               hpr_fallback_ = true;
        bool               single_seed_ = false;
        double             tick_budget_ = 0.0;
        mutable double     ticks_run_ = 0.0;
        // One solve of `m` with `time_limit` (seconds, this solve) under the
        // tick budget (as work_limit; none without one).  Returns the
        // hgs_status-style outcome; m.lastResult() holds the rest.
        MIPSolverExitCode optimize(LpSolverInterface& m, double time_limit,
                                   LpToggle presolve = LpToggle::kDefault,
                                   Real effort_cap = std::numeric_limits<Real>::infinity()) const;
        // Seconds each LP has solved for (HBS_GREEDY_CUMULATIVE_CLOCK=0).
        mutable double foll_secs_ = 0.0, fc_hpr_secs_run_ = 0.0,
                       dual_lp_secs_ = 0.0;
        double& solve_secs(const LpSolverInterface& m) const;
        Count sel_checked_ = 0, sel_violated_ = 0, sel_ok_ = 0,
              sel_fallback_ = 0;
        std::unique_ptr<LpSolverInterface> foll_;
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
        std::unique_ptr<LpSolverInterface> fc_hpr_;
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

#endif // HIGHS_BILEVEL_BILEVEL_GREEDY_H
