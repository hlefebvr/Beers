// -----------------------------------------------------------------------------
/// @file
/// @brief  LP-point rounding ("side-fix + polish") primal heuristic for
///         bilevel problems on the KKT reformulation.
///
///         From a published LP relaxation point, decode a side assignment for
///         every complementarity pair (the side with the smaller value is
///         fixed to zero; row pairs choose between lambda = 0 and forcing the
///         row active) AND round every integer column to the nearest in-bounds
///         integer, then solve the KKT LP with those fixings under the leader
///         objective ("polish").  A feasible polish LP is an EXACT
///         bilevel-feasible point: the fixed sides are identically zero, so
///         complementarity holds exactly, the integer columns are fixed at
///         integral values, and the remaining rows are follower primal + dual
///         feasibility, i.e. a KKT certificate of follower optimality.
///         Infeasible polishes are simply discarded -- the heuristic can
///         never inject an unsound point.
///
///         Integer columns arise on the SD-exact path (leader binarized,
///         complementarity dropped -- there rounding IS the heuristic, pairs
///         are empty) and in MIP-LP mode (integer upper level); the polish
///         LP fixes them at rounded integral values.
///         (bug history + LPCC framing: docs/heuristics.md)
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_BILEVEL_ROUNDING_H
#define HIGHS_BILEVEL_BILEVEL_ROUNDING_H 1

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <Highs.h>

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/data/pbc.hpp>
#include <bilevel/data/highs_model_ops.h>
#include "bilevel/core/det_effort.hpp"
#include "lp_iface/LpSolverInterface.h"

namespace highs::bilevel
{
  namespace core
  {
    namespace rounding
    {
      class BilevelRounding
      {
      public:
        using Real     = double;
        using Index    = int;
        using Count    = int;
        using IntValue = int;
        using Pair     = std::pair<Index, Index>;

        // `src` is the full KKT model (leader objective, all rows); the pair
        // lists are the reformulation's compl_pairs_ / compl_row_pairs_ in
        // the same (original-space) index space.  col_at_upper/col_bound
        // run in lockstep with col_pairs_ (compl_at_upper_/compl_bound_val_)
        // and say which of the primal member's own bounds the pair's
        // residual is measured from: all (0, 0.0) under the historic slack
        // encoding.  The polish model is built lazily on the first run,
        // after src is final.
        BilevelRounding(const Highs& src,
                         const std::vector<Pair>& col_pairs,
                         const std::vector<Pair>& row_pairs,
                         const std::vector<char>& col_at_upper,
                         const std::vector<Real>& col_bound)
          : src_(src), col_pairs_(col_pairs), row_pairs_(row_pairs),
            col_at_upper_(col_at_upper), col_bound_(col_bound)
        {}

        // Round-and-polish from `point` (original-space KKT LP point).
        // Returns true and fills best_full()/best_obj() when a polish LP
        // solved to optimality; the caller decides whether the objective
        // beats its other candidates.  Never throws past its frame; bounds
        // are always restored so the instance can be re-run.
        //
        // kkt_consistent: the point is already (near-)complementarity
        // feasible (an incumbent from another heuristic).  One argmin
        // decode is then exact -- per pair one side is ~0 -- and LP(sigma)
        // contains the point itself, so the polish is feasible by
        // construction and its optimum can only improve on the point
        // (it re-optimizes the leader over the whole face, freeing x).
        // With integer columns present that guarantee weakens: they are
        // fixed at ROUNDED values, so a fractional-integer candidate may
        // polish infeasible -- which just discards it, never unsounds it.
        //
        // wall_left: the -t wall the caller has left (HeuristicManager::
        // wall_left); it is the deadline of the whole FIRE, counted from
        // run()'s entry and shared by every polish solve of the fire.
        // +inf = no deadline.
        bool
        run(const std::vector<Real>& point, Real time_cap,
            bool kkt_consistent = false,
            Real wall_left = std::numeric_limits<Real>::infinity());

        // Full original-space solution vector of the accepted polish LP --
        // inject it verbatim (it satisfies every model row, including any
        // lin_sd/z block, to LP tolerance; re-assembling z from exact
        // products could violate the lin_sd row check instead).
        const std::vector<Real>& best_full() const { return best_full_; }
        double effort_used() const { return polish_ticks_used(); }
        Real best_obj() const { return best_obj_; }

        // decode-only (no model mutation, no LP): the argmin sigma key of
        // `point` -- cheap enough for the engine thread.  Must build the
        // polish model first: int_cols_ is populated there, and a key
        // emitted before the first run() would lack the '#<values>' integer
        // section, never matching the same face's later keys (one redundant
        // polish per instance).
        const std::string& decode_key(const std::vector<Real>& point);

        // EFFECTIVE KKT bounds (KKT column order) for the polish LP, used
        // instead of src's column bounds when the polish model is built.
        // They are model_ bounds intersected with the presolved boxes, so
        // already never looser; used verbatim.  Only effective BEFORE the
        // lazy build; returns false (and changes nothing) once built.  The
        // vectors must outlive this object (they live on the HeuristicManager).
        bool set_column_bounds(const std::vector<Real>* lb,
                               const std::vector<Real>* ub)
        {
          if (polish_) return false;
          col_lb_ = lb;
          col_ub_ = ub;
          return true;
        }

      private:
        const std::vector<Real>* col_lb_ = nullptr;
        const std::vector<Real>* col_ub_ = nullptr;
        // Budget left, in the seconds the caller's cap is written in.
        //
        // In deterministic mode "used" is the LP work this run has done --
        // polish_ is the only thing here that costs anything -- converted at
        // the calibrated tick rate.  Wall clock would make the number of
        // polish solves depend on machine speed, which changes whether a
        // point is found and therefore the incumbent and the whole tree.
        Real
        remaining(const std::chrono::steady_clock::time_point& t0,
                  Real cap) const;

        /// Deterministic work done by the polish solver since run() began.
        double
        polish_ticks_used() const;
        double polish_ticks0_ = 0.0;
        /// Deterministic mode: the absolute polish-LP effort() at which the
        /// current polish solve stops (LpSolveRequest::work_deadline; set
        /// per solve by run() from the fire's remaining effort).
        double polish_stop_tick_ = 0.0;

        // Plain-LP copy of the KKT model.  The pair vectors MUST be cleared:
        // they would route the polish solve into the complementarity B&B.
        void
        build_polish();

        // restore_bounds() is the ONLY thing keeping the shared polish_ model
        // re-runnable across fires: every decode() fixes pair columns/rows and
        // this puts them back.  A silently failed restore leaves polish_
        // pinned on a stale sigma for every LATER fire, which is not a wrong
        // answer (the certifier still gates each candidate) but is a silent,
        // permanent loss of the heuristic.  Report failure instead, and let
        // run() mark the model for a rebuild.  Nothing is reset here: polish_
        // is still in use by the caller at every call site.
        bool
        restore_bounds();

        // Side-assignment decode modes.
        //  kPrimalTrust -- primal side fixed to 0 only where the point has
        //                  it at 0 (active set of the point); dual side
        //                  fixed everywhere else.
        //  kArgmin      -- fix the side with the smaller magnitude.
        //  kClearOnly   -- fix only pairs with one side essentially zero
        //                  (partial fixing for the refinement round).
        enum class Mode { kPrimalTrust, kArgmin, kClearOnly };

        // Decode the side assignment at `point`; when `apply` is set the
        // fixings are applied to the polish model.  Always records the
        // assignment as a canonical string in last_key_ (for callers that
        // dedup sigmas across fires).
        void
        decode(const std::vector<Real>& point, Mode mode, bool apply = true);

        bool
        polish_solve(Real effort_left, Real wall_left, bool record);

        struct ColBounds { Index idx; Real lo, hi; };
        struct RowBounds { Index idx; Real lo, hi; };
        struct IntCol    { Index idx; Real lo, hi; };

        const Highs& src_;
        const std::vector<Pair>& col_pairs_;
        const std::vector<Pair>& row_pairs_;
        // lockstep with col_pairs_: pair side + reference bound (see ctor)
        const std::vector<char>& col_at_upper_;
        const std::vector<Real>& col_bound_;
        std::unique_ptr<LpSolverInterface> polish_;
        // Seconds polish_ has solved for.  Each polish solve's time_cap was
        // written as an absolute HiGHS time_limit on this persistent
        // instance, read against its accumulated run clock; the per-solve
        // limit that keeps that reading is time_cap minus these seconds.
        double polish_secs_ = 0.0;
        // build_polish() could not build the LP (a failed load): no later
        // fire retries it (run() returns false).
        bool polish_failed_ = false;
        Index num_cols_ = 0;
        std::vector<IntCol> int_cols_;
        /// set by a failed restore_bounds(); run() rebuilds polish_ on the
        /// next fire rather than polishing against stale fixings
        bool polish_stale_ = false;
        std::vector<ColBounds> col_orig_;
        std::vector<RowBounds> row_orig_;
        std::vector<Real> best_full_;
        Real best_obj_ = Real(0);
        std::string last_key_;
        // row-activity scratch for decode(); member so the buffer's
        // allocation is reused across per-node fires
        std::vector<Real> act_;
        // HBS_ROUND_DEBUG, latched ONCE per process.  Previously run()
        // re-read getenv on every fire while build_polish() -- which can
        // also be reached first through decode_key() -- consumed a stale
        // default-false debug_, so the env var only half-controlled the
        // polish model's output flag.
        static bool debug_env();
        const bool debug_ = debug_env();
      };
    } // namespace rounding
  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_BILEVEL_ROUNDING_H
