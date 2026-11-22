// -----------------------------------------------------------------------------
/// @file
/// @brief  PADM penalty-split reformulation: builds the two alternating models
///         from the shared bilevel instance for the PADM heuristic solver.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_PADM_REFORMULATION_H
#define PADM_HEURISTIC_PADM_REFORMULATION_H 1


// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#include <atomic>
#include <map>
#include <string>
#include <set>
#include <vector>
#include <iostream>
#include <functional> // for bind, which replaces bind1st
#include <algorithm>
#include <utility>

#include <beers/data/env_flag.hpp>
#include <beers/data/mip_solver_exit_codes.hpp>
#include <beers/data/pbc.hpp>
#include <beers/data/model_builder.h>
#include <beers/data/model_sanity_checker.hpp>
#include <beers/data/highs_model_ops.h>
#include <beers/data/hgs_options.hpp>
#include <beers/data/solver_parameters.hpp>

#include <beers/data/instance_data.h>
#include <beers/data/sparse_matrix.hpp>
#include <beers/data/sparse_vector.hpp>
#include <beers/data/variable_vector.hpp>

// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace beers
{
  namespace padm_heuristic
  {
    /**
     *  @brief  Relaxation mode for integer/binary variables.
     *          - NONE: no relaxation (default).
     *          - MIP_LP: relax lower-level integer/binary to continuous (mip-lp).
     *          - LP_LP: relax both levels' integer/binary to continuous (lp-lp).
     */
    enum class RelaxationMode { NONE, MIP_LP, LP_LP };

    class PadmReformulation
    {

    public:

      /** @name  Type definitions. */
      //@{
      using Real      = double;
      using IntValue  = int;
      using Dimension = int;
      using Count     = int;
      using Index     = int;

      /// Smallest time limit worth handing a sub-solve.  At or below this the
      /// solve is skipped and reported as TIME_LIMIT: HiGHS aborts a ~0-second
      /// solve at iteration 0 with model status kNotset, which becomes
      /// HighsStatus::kError and throws out of hgs_check.  See solve_1st.
      static constexpr Real kMinSolveSecs = 1e-4;

      using SolverOptions = beers::util::HGSOptions;

      using RealVector   = std::vector<Real>;
      using IndexVector  = std::vector<Index>;

      using SparseMatrix   = beers::util::SparseMatrix;

      using InstanceData        = beers::util::InstanceData;
      using ModelBuilder        = beers::util::ModelBuilder;
      using ModelSanityChecker = beers::util::ModelSanityChecker;
      //@}

      /**
       *  @brief  Constructor.  Takes the shared, already-parsed instance data
       *          (parsed once by the host KktReformulation) rather than a file
       *          pair, so the bilevel problem is never parsed twice.
       *
       *  @param  instance_data: the shared parsed bilevel instance
       *  @param  relaxation_mode: relax integer/binary to continuous (NONE, MIP_LP, LP_LP)
       */
      PadmReformulation(const InstanceData& instance_data,
		      RelaxationMode relaxation_mode = RelaxationMode::NONE);

      /**
       *  @brief  Build the two PADM models.
       */
      void
      build_models();

      /**
       *  @brief  Deterministic sub-solve clamp: interrupt the given (LP)
       *          model once THIS solve has spent more than @p tick_clamp
       *          synthetic ticks.
       *
       *  The progress probe used to clamp early sub-solves by WALL seconds
       *  (probe ticks converted at the reference rate), which made the
       *  truncate-or-finish verdict on a cold sub-solve a race against
       *  machine speed: on a machine slower than the reference rate the
       *  clamp under-allocates and the whole PADM run lives or dies on
       *  scheduler noise (measured: xuLarge1000-1 flips 119 <-> 557 B&B
       *  nodes under load / MALLOC_PERTURB_ / binary relink).  Ticks (update,
       *  INVERT and PRICE/CHUZC/CHUZR scan work, as synthetic_ticks()) are
       *  counts accumulated per simplex kernel call and refactorization, and
       *  the interrupt is evaluated in HEkk::bailout() once per iteration,
       *  so this stop is exactly reproducible.  A solve's work is
       *  padm_work (update + build / 64 + scan entries x 0.25 + presolve
       *  units x 26 + postsolve units x 0.73), the same measure
       *  synthetic_ticks() books; the clamp also stops the block's LP
       *  presolve at the clamp.  The resulting kInterrupt maps to
       *  TIME_LIMIT in hgs_status.
       */
      void
      arm_tick_clamp(Highs& m, double tick_clamp);

      void
      disarm_tick_clamp(Highs& m);

      /// Record the counters of @p m before a traced sub-solve.
      void
      begin_trace(const Highs& m, double time_limit);

      /// BEERS_PADM_SUBSOLVE_TRACE line for a finished LP sub-solve of @p m
      /// (work since @p ticks0, clamp, wall); print-only.
      void
      trace_solve(const Highs& m, double ticks0, const char* block,
		  double wall_secs, bool clamped, double tick_clamp) const;

      /**
       *  @brief  Solve the 1st model.
       *
       *  @param  time_limit  wall-clock cap handed to the sub-solver
       *  @param  tick_clamp  if > 0, deterministic synthetic-tick cap for
       *                      THIS solve (LP only; see arm_tick_clamp)
       */
      MIPSolverExitCode
      solve_1st(Real time_limit, double tick_clamp = 0.0);

      /**
       *  @brief  Solve the 2nd model.
       *
       *  @param  time_limit  wall-clock cap handed to the sub-solver
       *  @param  tick_clamp  if > 0, deterministic synthetic-tick cap for
       *                      THIS solve (see arm_tick_clamp)
       */
      MIPSolverExitCode
      solve_2nd(Real time_limit, double tick_clamp = 0.0);

      /**
       *  @brief  Seed the 2nd-block (dual) solution for a warm start.
       *
       *  solution_2nd() returns these values until the first real
       *  solve_2nd() overwrites them, so the ADM loop can start with
       *  update_1st() from an externally provided dual point (e.g. the
       *  root LP relaxation of a KKT reformulation). Must be called after
       *  build_models().
       */
      void
      seed_2nd_solution(const RealVector& duals);

      /**
       *  @brief  Adopt the host KKT model's DUAL COLUMN BOUNDS.
       *
       *  `lb`/`ub` are the host's bounds for its dual block, in this model's
       *  own column order: build_2nd() calls dual_lower_level_native at
       *  offset 0 and the KKT model's dual block is built by the SAME
       *  builder from the SAME InstanceData, so entry k describes this
       *  model's column k over [0, lb.size()).  Extra 2nd-model columns
       *  beyond that (the Gl mus) are left alone.
       *
       *  WHY.  The host commits a whole family of dual-column facts that
       *  this model, built free-ranged, knows nothing about:
       *    * LL presolve's dual-side ZERO PINS -- dead rows, released
       *      bounds, duality-fixed opposite sides, elastic lambda 0-pins,
       *      C1.d dominated ubs (LLPresolve::apply_dual_side/apply_dominated);
       *    * FINITE upper bounds -- the closed-form singleton bounds
       *      (derive_and_apply_lambda_bounds) and the SD-exact M_v column
       *      bounds.
       *  Each of them says the host keeps ONE dual representative and drops
       *  the others.  Left free, the alternation converges to whichever
       *  representative its own LP lands on, and a candidate carrying a
       *  discarded one is thrown out wholesale at the user-solution gate on
       *  a dual bound violation -- or has to be rebuilt by an auxiliary
       *  repair LP, which is not always even available.  Adopting the host's
       *  bounds makes the unreachable multipliers structurally unreachable
       *  HERE, so PADM reproduces the host's representative directly.
       *
       *  TIGHTEN-ONLY, deliberately.  Both blocks start from identical
       *  builder bounds and the host only ever tightens, so intersecting is
       *  the same thing as copying -- but stated as an intersection it can
       *  never LOOSEN a bound, in particular it can never clamp a free
       *  ('='-row) lambda whose lb the host leaves at -inf.
       *
       *  SOUNDNESS SCOPE -- read before reusing this anywhere else.  Not all
       *  of the adopted bounds are globally valid: the capacity/SD-exact M_v
       *  is derived from an incumbent, so it RETAINS AN OPTIMUM rather than
       *  every KKT point.  That is fine here and only here, because PADM's
       *  output is never trusted: it is a CANDIDATE that addIncumbent
       *  re-certifies against the real model.  Do not reuse this copy for
       *  anything that needs the duals to be valid at every KKT point.
       *
       *  Must be called after build_models(); returns the number of columns
       *  actually tightened.
       */
      Count
      restrict_dual_columns(const RealVector& lb, const RealVector& ub);

      /**
       *  @brief  Intersect the 1st (primal, HPR) model's column bounds with
       *          `lb`/`ub`, indexed like the KKT model's primal columns
       *          (column k of model_1st_ for k in [0, lb.size())).
       *
       *  The host hands over the EFFECTIVE primal boxes -- the presolved
       *  model's bounds mapped back to original space -- which hold at every
       *  feasible point of the KKT model while its complementarity pairs are
       *  alive (HighsMipSolverData::computeEffectiveOrigBounds).  Same
       *  TIGHTEN-ONLY contract and the same "output is only a candidate"
       *  soundness scope as restrict_dual_columns.  Must be called after
       *  build_models(); returns the number of columns actually tightened.
       */
      Count
      restrict_primal_columns(const RealVector& lb, const RealVector& ub);

      /**
       *  @brief  Seed the 1st-block (primal) solution for a warm start.
       *
       *  Mirror of seed_2nd_solution(): solution_1st() returns these values
       *  until the first real solve_1st(), so update_2nd() can start the
       *  alternation from an externally provided primal point.
       */
      void
      seed_1st_solution(const RealVector& primals);

      /**
       *  @brief  Configure both PADM models' solver (threads, output).
       *
       *  When PADM runs embedded in another HiGHS-based solver, its LP
       *  solves must use the same thread count as the host: HiGHS has one
       *  global thread scheduler and a mismatching solve breaks later ones.
       *  Options are set on the solver instances, so this may be called
       *  before build_models().
       */
      void
      configure_models(IntValue threads, bool output);

      /**
       *  @brief  Set on/off solver options of the host on both models.
       *
       *  The block models are solver objects of their own with default
       *  options.  The host passes the controls that decide which solver
       *  answers the LPs inside a block solve (the node-LP engine and its
       *  routes), so a MIP block's tree, dive and sub-MIP LPs are routed
       *  as the host's own.  May be called before build_models().
       */
      void
      set_solver_controls(
	const std::vector<std::pair<std::string, bool>>& controls);

      /**
       *  @brief  Update the objective of the 1st padm model.
       */
      void
      update_1st(Real penalty_param);

      /**
       *  @brief  Fix variables in the objective in 2nd model.
       */
      void
      update_2nd();


      /**
       *  @brief  Use the primal simplex for the alternating re-solves.
       *
       *  Between consecutive PADM solves only objective coefficients change,
       *  so the previous basis stays primal feasible. The (default) dual
       *  simplex would have to run a dual phase 1 to restore dual feasibility
       *  first; the primal simplex re-optimizes directly.
       */
      void
      use_primal_simplex();

      /**
       *  @brief  True iff the upper-level objective is linear (no Hu/Gu terms).
       */
      bool
      ul_objective_is_linear() const;

      /**
       *  @brief  Add (or tighten) the upper-level objective cut
       *          cu^T x + du^T y <= rhs in the 1st PADM problem.
       *
       *  The cut only involves primal variables (x, y) and thus leaves the
       *  2nd PADM problem (the lower-level dual) untouched. On the first call
       *  the cut row is appended to the 1st model; subsequent calls only
       *  tighten its right-hand side.
       */
      void
      add_or_update_objective_cut(Real rhs);

      /**
       *  @brief  Evaluate the current strong duality error.
       */
      Real
      eval_strong_duality_error();

      void
      eval_lower_level_objective_value();

      void
      eval_upper_level_objective_value();

      void
      eval_upper_level_p_objective_value(Real penalty_param);


      /** @name  Accessor for scalar data. */
      //@{
      const InstanceData& instance_data() const { return data_; }
      Real ul_objective_value()            const { return ul_objective_value_; }
      Real ul_p_objective_value()          const { return ul_p_objective_value_; }
      Real ll_objective_value()            const { return ll_objective_value_; }
      std::string solver_name()            const { return ::beers::util::hgs_version(model_1st_); }
      //@}


      /**
       *  @brief  Getter for solution variables.
       *
       */
      // Returned by const reference: the ADM loop fetches these every
      // iteration, and the old by-value form materialized a fresh
      // num_vars-sized vector (one hgs_x call per entry) per fetch.  The
      // model's own col_value vector has identical content after a solve;
      // callers that must survive the next solve keep their own copy.
      const RealVector&
      solution_1st();

      const RealVector&
      solution_2nd();

      /**
       *  @brief  Impose integrality on an explicit set of 1st-block columns
       *          (primal-space indices, shared with the KKT model's primal
       *          block -- both HPRs come from ModelBuilder::hpr(data_)).
       *
       *          The caller passes the STRUCTURALLY CERTIFIED set -- e.g.
       *          only the linking leader columns the KKT model re-binarized
       *          (enable_sd_exact_mode), which can be strictly smaller than
       *          the source file's integer columns.  This deliberately
       *          overrides relaxation_mode_ for exactly these columns and no
       *          others: blanket source integrality would over-constrain the
       *          alternation on instances where nothing certifies.  Call
       *          after build_models(); 1st-block solves become MIPs.
       *
       *          Warm-starting changes shape: a MIP solve cannot reuse a
       *          basis or a tree, so solve_1st seeds the PREVIOUS 1st-block
       *          point as a MIP start.  CONTRACT: that seed stays feasible
       *          only because the edits between solves never shrink the
       *          feasible set under it (objective rewrites; a cut rhs the
       *          point already satisfied) -- an edit that does shrink it
       *          would invalidate the MIP start.
       */
      void
      impose_integrality(const std::vector<Index>& cols);

      /**
       *  @brief  Cumulative deterministic simplex work across both ADM
       *          subproblem solvers: update ticks plus INVERT work (build
       *          ticks) plus PRICE/CHUZC/CHUZR work (scan entries) plus
       *          LP presolve and postsolve work, all converted -- see
       *          padm_work in the .cpp.  The tick clamp
       *          (arm_tick_clamp) measures the same quantity.
       *
       *  Used instead of the wall clock to bound a PADM run when
       *  BEERS_DETERMINISTIC is set: stopping on elapsed time makes the number
       *  of ADM alternations depend on machine speed, which changes the point
       *  PADM returns and hence the whole B&B tree.
       */
      double
      synthetic_ticks() const;

      /**
       *  @brief  Whether the 1st model is still the plain HPR.
       *
       *  False once anything has RESTRICTED its feasible set relative to the
       *  high-point relaxation: an upper-level objective cut
       *  (add_or_update_objective_cut) or imposed integrality
       *  (impose_integrality).  Only then is the optimal value of the 1st
       *  model at penalty 0 a valid lower bound on the bilevel value --
       *  see PadmHeuristic::compute_hpr_bound_.
       */
      bool
      first_model_is_plain_hpr() const
      { return !has_objective_cut_ && !mip_1st_; }

      /**
       *  @brief  Whether the 1st block is solved as a MIP (imposed
       *          integrality, impose_integrality).  Its solves are then
       *          not bounded by the tick clamp -- only by the wall limit.
       */
      bool
      first_block_is_mip() const { return mip_1st_; }

      /**
       *  @brief  External stop request for a run on this instance.
       *
       *  Owned by the caller and outliving every solve on this instance
       *  (nullptr = none, the default).  Once it reads true, every LP
       *  sub-solve is interrupted at its next simplex iteration (the
       *  arm_tick_clamp callback path; the interrupt maps to TIME_LIMIT)
       *  and PadmHeuristic's terminator ends the alternation at its next
       *  check.  A MIP 1st block (imposed integrality) is not interrupted
       *  mid-solve -- the stop then lands when that solve returns.  Used by
       *  the root PADM lanes, which stop once the serial chain has
       *  attained the root bound.
       */
      void set_stop_flag(const std::atomic<bool>* flag) { stop_flag_ = flag; }

      /// Block solves interrupted by a positive tick clamp (arm_tick_clamp)
      /// so far on this instance; cumulative, callers take deltas.
      long long clamp_hits() const { return clamp_hits_; }

      /**
       *  @brief  Nothing from this instance reaches std::cout.
       *
       *  Set before build_models(): the BEERS_PADM_SOLVER_LOG diagnostics (the
       *  [padm-debug] dump and HiGHS output on both models) are skipped and
       *  both models' output is forced off.  For a run off the MIP thread,
       *  which must not write the process-global std::cout.
       */
      void set_quiet(bool quiet) { quiet_ = quiet; }

      /**
       *  @brief  Record both blocks' current bases (and the MIP start of a
       *          MIP 1st block) as this instance's warm state.
       *
       *  The instance is persistent, so a run on it otherwise starts from
       *  whatever basis the previous run ended on.  restore_warm_state()
       *  reinstalls the record instead: the alternate-seed root PADM run
       *  starts from the main run's state after its first ADM iteration,
       *  independent of how the main run ended (docs/heuristics.md,
       *  "PADM (alt) warm start").
       */
      void save_warm_state();
      /// Reinstall the recorded warm state.  Rows appended since the record
      /// (the objective cut) enter basic.  False, with the instance's own
      /// basis left in place, when nothing is recorded or the solver
      /// rejects the basis.
      bool restore_warm_state();
      void drop_warm_state() { warm_state_ = WarmState(); }
      bool stop_requested() const
      { return stop_flag_ && stop_flag_->load(std::memory_order_relaxed); }

      /**
       *  @brief  Largest primal-row/bound violation of the 1st model's
       *          current solution.
       *
       *  The strong-duality gap is only a feasibility certificate BECAUSE
       *  model_1st_ is the high-point relaxation with every upper- and
       *  lower-level primal row hard: that is what makes each
       *  lambda_i * slack_i term non-negative, so a gap of zero forces every
       *  term to zero instead of letting them cancel.  A sub-solve that came
       *  back SUBOPTIMAL (HiGHS kUnknown) is exactly the case where that
       *  premise is not guaranteed, so PadmHeuristic checks it rather than
       *  assuming it.  (backlog 3.4)
       */
      Real
      first_model_primal_infeasibility() const
      { return Real(model_1st_.getInfo().max_primal_infeasibility); }

    private:

      /**
       *  @brief  Build the 1st model.
       */
      void
      build_1st();

      /**
       *  @brief  Relax integer/binary primal variables to continuous according to relaxation_mode_.
       *          MIP_LP: lower level only; LP_LP: both levels.
       */
      void
      relax_integer_vars();
	/**
       *  @brief  Build the 2nd model without objective.
       */
      void
      build_2nd(); // build_2nd


      /** @name  PADM models init. */
      //@{
      Highs model_1st_;
      Highs model_2nd_;
      // Certified integrality imposed on the 1st block (impose_integrality):
      // solves are MIPs; the previous iterate seeds each one as a MIP start.
      bool mip_1st_ = false;
      RealVector mip_start_1st_;
      // A working copy of the shared parsed instance.  NOT a re-parse: it is
      // copied once (in memory) from the single InstanceData the host
      // KktReformulation parsed.  A copy (not a shared ref) is required because
      // model building mutates the instance (ModelBuilder::dual_lower_level_native
      // takes a non-const InstanceData&, and SparseMatrix caches unique
      // indices lazily).
      InstanceData data_;
      IndexVector map_Gl_index_to_Gl_unique_pos_;
      RelaxationMode relaxation_mode_;
      bool has_objective_cut_;  //< Whether the objective cut row exists in the 1st model
      Index objective_cut_row_; //< Row index of the objective cut in the 1st model
      RealVector base_coeffs_1st_; //< Invariant objective part of the 1st model (cu, du)
      RealVector base_coeffs_2nd_; //< Invariant objective part of the 2nd model (b, bounds)
      // per-iteration dense objective scratch buffers (see update_1st/2nd)
      RealVector coeffs_scratch_1st_;
      RealVector coeffs_scratch_2nd_;
      // cached triangular hessian maps (see update_1st/2nd): the 0.5 Hu +
      // 0.5 Gu part of the 1st model and the whole -0.5 Gl map of the 2nd
      // model are model-constant
      std::map<std::pair<HighsInt, HighsInt>, double> hess_1st_base_;
      std::map<std::pair<HighsInt, HighsInt>, double> hess_2nd_;
      bool hess_1st_base_built_ = false;
      bool hess_2nd_built_ = false;
      RealVector seeded_2nd_;      //< Warm-start 2nd-block solution (until first solve_2nd)
      RealVector seeded_1st_;      //< Warm-start 1st-block solution (until first solve_1st)
      bool models_built_ = false;    //< build_models() already ran (persistent reuse)
      const std::atomic<bool>* stop_flag_ = nullptr; //< see set_stop_flag
      long long clamp_hits_ = 0;                     //< see clamp_hits
      struct ClampObservation
      {
        double iterations = -1.0;
        double work = -1.0;
        double max_step = 0.0;  //< largest work increment between readings
      };
      ClampObservation clamp_seen_;  //< written only while tracing
      /// Counters at the start of the traced solve (filled only while
      /// BEERS_PADM_SUBSOLVE_TRACE is set; see begin_trace).
      struct TraceStart
      {
        double update = 0.0, build = 0.0, scan = 0.0;
        double presolve = 0.0, postsolve = 0.0;
        double run_time = 0.0, time_limit = 0.0;
      };
      TraceStart trace_start_;
      bool quiet_ = false;           //< see set_quiet
      struct WarmState
      {
        bool set = false;
        HighsBasis basis_1st, basis_2nd;
        RealVector mip_start_1st;
      };
      WarmState warm_state_;         //< see save_warm_state
      //@}

      /** @name  Scalar algorithmic data. */
      //@{
      Real strong_duality_error_; //< Dual - primal objecitve of the lower level
      Real ul_objective_value_;   //< Objective function value of the upper level
      Real ul_p_objective_value_; //< Penalty objective function (of the 1st PADM)
      Real ll_objective_value_;   //< Objective function value of the lower level
      //@}

    }; // class MPSAUXPADMProblem
  } // namespace padm_heuristics
} // namespace beers

#endif // PADM_HEURISTIC_PADM_REFORMULATION_H

// Local Variables:
// mode:C++
// End:
