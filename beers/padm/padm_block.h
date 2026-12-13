// -----------------------------------------------------------------------------
/// @file
/// @brief  One block of the PADM reformulation (padm_reformulation.h): the
///         model, its edits between alternations, and its solves.
///
///         A block is built in a solver object (ModelBuilder works on one).
///         A continuous linear block is moved onto an LP of its own (a
///         solver object with the per-solve recipe, BeersObjectLp) at its
///         first solve and stays there: its edits are that LP's edits and
///         its re-solves warm solves of it.  A block with integer columns
///         is solved in its solver object; a block handed a quadratic
///         objective is refused.
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_PADM_BLOCK_H
#define PADM_HEURISTIC_PADM_BLOCK_H 1

#include <atomic>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "beers/lp_iface/BeersObjectLp.h"

#include <beers/data/model_ops.h>
#include <beers/data/mip_solver_exit_codes.hpp>

namespace beers
{
  namespace padm_heuristic
  {
    class PadmBlock
    {
    public:
      using Real       = double;
      using Index      = int;
      using RealVector = std::vector<Real>;

      PadmBlock();
      ~PadmBlock();
      PadmBlock(const PadmBlock&) = delete;
      PadmBlock& operator=(const PadmBlock&) = delete;

      /** @name  Representation. */
      //@{
      /// The solver object the block is built in.  Only before the block
      /// moves onto its LP (the model builders and checks).
      Highs& model();
      const Highs& model() const;
      /// The block is on its LP (after its first solve as a continuous
      /// linear block).
      bool on_block_lp() const { return bool(lp_); }
      /// Integrality on `cols`: every later solve is a MIP solve of the
      /// solver object, seeded with mip_start().  Before the first solve
      /// only (a block on its LP is not moved back; non-empty
      /// `cols` there fail the precondition).
      void impose_integrality(const std::vector<Index>& cols);
      bool is_mip() const { return mip_; }
      //@}

      /** @name  Model reads and edits (either representation). */
      //@{
      Index num_vars() const;
      Index num_constrs() const;
      Real lb(Index col) const;
      Real ub(Index col) const;
      void set_lb(Index col, Real value);
      void set_ub(Index col, Real value);
      void set_bounds(Index col, Real lower, Real upper);
      /// Costs of the columns [0, min(costs.size(), num_vars())).
      void set_costs(const RealVector& costs);
      /// Append one row of sense '<', '>' or '='.
      void add_constr(const std::vector<Index>& idxs, const RealVector& coeffs,
                      char sense, Real rhs, const std::string& name);
      void set_rhs(Index row, Real rhs);
      //@}

      /** @name  Solver set-up (either representation). */
      //@{
      void set_threads(int threads);
      void set_output(bool output);
      /// A solver option of the host, by its value as an option string;
      /// false if the solver has none of that name or refuses the value.
      bool set_control(const std::string& name, const std::string& value);
      /// Primal simplex for every later LP solve.
      void use_primal_simplex();
      //@}

      /** @name  Solve. */
      //@{
      /// What a traced solve prints besides its own numbers
      /// (BEERS_PADM_SUBSOLVE_TRACE).
      struct TraceTag
      {
        const char* block = "";
        const void* owner = nullptr;
        double other_work = 0.0;  //< work() of the owner's other block
      };
      /**
       *  @brief  Solve the block.
       *
       *  @param  time_limit  wall seconds for this solve
       *  @param  tick_clamp  if > 0, work limit for this solve, in the
       *                      units of work(); a MIP solve reads it at the
       *                      MIP solver's limit checks against its joint
       *                      LP's work
       *  @param  stop        polled during a solve (a MIP solve: at its
       *                      limit checks); true stops it (nullptr = none)
       *
       *  A work stop and a stop request both map to TIME_LIMIT; an
       *  unmappable outcome to NUMERIC.  A failed solver call throws.
       */
      MIPSolverExitCode solve(Real time_limit, double tick_clamp,
                              const std::atomic<bool>* stop,
                              const TraceTag& tag);
      /// The last solve ended on its positive tick clamp.
      bool clamp_hit() const { return clamp_hit_; }
      /// Column values of the last solve.
      const RealVector& solution() const;
      Real objective_value() const;
      /// Largest primal violation of the last solve as the solver holds it
      /// now.
      Real max_primal_infeasibility() const;
      /// Cumulative deterministic work of this block's solves: update
      /// ticks, build ticks, scan entries, LP presolve and postsolve
      /// units, as priced for block solves by the block LP; for a MIP
      /// block also the work of its MIP solves' joint LP.
      double work() const;
      /// The point a MIP solve is seeded with (the previous optimal one).
      const RealVector& mip_start() const { return mip_start_; }
      /// A new start may lead the MIP to another of its optima: it ends the
      /// memory of the last solve.
      void set_mip_start(const RealVector& start)
      {
        mip_start_ = start;
        mip_unchanged_ = false;
      }
      //@}

      /** @name  Basis. */
      //@{
      void get_basis(LpBasis& basis) const;
      /// Install `basis`; rows appended since it was read enter basic.
      /// False (the block's own basis stays) if it does not fit or the
      /// solver rejects it.
      bool set_basis(LpBasis basis);
      //@}

    private:
      /// Continuous and linear as it stands, and not marked otherwise.
      bool lp_eligible() const;
      void to_block_lp();
      MIPSolverExitCode solve_model(Real time_limit, double tick_clamp,
                                    const std::atomic<bool>* stop,
                                    const TraceTag& tag);
      MIPSolverExitCode solve_lp(Real time_limit, double tick_clamp,
                                 const std::atomic<bool>* stop,
                                 const TraceTag& tag);

      /// Raw work counters, for the trace line.
      using Counters = BeersLpWorkCounters;
      Counters counters() const;
      /// The readings of the stop callback during a traced solve.
      struct ClampObservation
      {
        double iterations = -1.0;
        double work = -1.0;
        double max_step = 0.0;  //< largest work increment between readings
      };
      void observe(double iterations, double work_since_start);
      void trace(const TraceTag& tag, const Counters& start, double work0,
                 double time_limit, int native_status, double iterations,
                 double wall_secs, bool clamped, double tick_clamp,
                 double engine_max_step = 0.0) const;

      Highs model_;
      std::unique_ptr<BeersObjectLp> lp_;
      LpSettings lp_settings_;       //< of lp_: thread policy, method, output
      bool mip_ = false;
      bool primal_simplex_ = false;
      /// A MIP block whose model is unchanged since its last solve, which
      /// ended optimal, and whose solver object still holds that solve's
      /// solution: the next solve returns it without solving again
      /// (solve_model).  Edits that change nothing leave it set; any other
      /// edit, a solver option, a new MIP start, a basis install and a
      /// direct access to the solver object clear it.
      bool mip_unchanged_ = false;
      /// A MIP block's edits: false when the edit leaves the model as it is
      /// (no solver call then, so the solver object keeps its solution);
      /// true otherwise, and then the cached solve is void.
      bool mip_edit_changes(bool changes)
      {
        if (changes) mip_unchanged_ = false;
        return changes;
      }
      RealVector mip_start_;
      /// Work of the MIP solves so far: per solve, the last reading of its
      /// joint LP's work at the solver's limit checks (the MIP interrupt
      /// callback), which the solver object's own clocks do not see.
      double mip_work_ = 0.0;
      bool clamp_hit_ = false;
      ClampObservation seen_;        //< written only while tracing
    };
  } // namespace padm_heuristic
} // namespace beers

#endif // PADM_HEURISTIC_PADM_BLOCK_H
