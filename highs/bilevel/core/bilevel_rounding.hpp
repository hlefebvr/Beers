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

#ifndef HIGHS_BILEVEL_BILEVEL_ROUNDING_CCT
#define HIGHS_BILEVEL_BILEVEL_ROUNDING_CCT 1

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
#include <bilevel/data/highs_model_ops.hpp>
#include "bilevel/core/det_effort.hpp"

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
        bool
        run(const std::vector<Real>& point, Real time_cap,
            bool kkt_consistent = false)
        {
          const auto t0 = std::chrono::steady_clock::now();
          // Baseline for this run's deterministic budget.  polish_ may not
          // exist yet (build_polish() is lazy); 0.0 is still the right
          // baseline in that case, because a freshly constructed Highs starts
          // at zero ticks, so the later delta measures exactly this run.  When
          // polish_ DOES persist from an earlier run() its accumulated ticks
          // are captured here, which is what makes the delta per-run.
          //
          // Before any of that: a fire whose restore_bounds() failed left the
          // model pinned on a stale sigma, so rebuild rather than polish
          // against it.  (backlog 4.5)
          if (polish_stale_)
            {
              polish_.reset();
              polish_stale_ = false;
            }
          polish_ticks0_ = polish_ ? polish_->cumulativeSyntheticTick() : 0.0;
          if (!polish_)
            build_polish();
          if (Index(point.size()) != num_cols_)
            {
              if (debug_)
                std::cerr << "[round-dbg] point size " << point.size()
                          << " != " << num_cols_ << "\n";
              return false;
            }

          if (kkt_consistent)
            {
              decode(point, Mode::kArgmin);
              const bool found =
                polish_solve(remaining(t0, time_cap), /*record=*/true);
              restore_bounds();
              return found;
            }

          const int tries = ::highs::bilevel::util::hbs_env_int("HBS_ROUND_TRIES", 3);

          // Attempt 1 (primal trust): the point's active set decides.  A
          // pair's primal side (slack / y / row residual) is fixed to zero
          // only where the point says it is zero; everywhere else the dual
          // side is fixed.  Comparing raw primal vs dual magnitudes instead
          // is units-incommensurate (lambda scales are unrelated to slack
          // scales) and over-forces rows active.
          decode(point, Mode::kPrimalTrust);
          bool found = polish_solve(remaining(t0, time_cap), /*record=*/true);
          // a failed restore invalidates every LATER attempt in this fire:
          // attempt 2/3 would decode on top of attempt 1's leftover fixings
          if (!restore_bounds())
            return found;
          if (found || tries < 2)
            return found;

          // Attempt 2 (progressive): fix only the clearly decided pairs,
          // re-decode the undecided ones from the partial polish point, then
          // fix everything and solve again.  The partial solve is NOT a
          // valid incumbent (free pairs may violate complementarity); it
          // only refines the assignment, so it is never recorded.
          decode(point, Mode::kClearOnly);
          const bool partial =
            polish_solve(remaining(t0, time_cap), /*record=*/false);
          if (!restore_bounds())
            return found;
          if (partial)
            {
              const std::vector<Real> refined =
                polish_->getSolution().col_value;
              decode(refined, Mode::kPrimalTrust);
              found = polish_solve(remaining(t0, time_cap), /*record=*/true);
              if (!restore_bounds())
                return found;
              if (found || tries < 3)
                return found;
            }

          // Attempt 3 (magnitude argmin): the raw min-side assignment.
          decode(point, Mode::kArgmin);
          found = polish_solve(remaining(t0, time_cap), /*record=*/true);
          restore_bounds();
          return found;
        }

        // Full original-space solution vector of the accepted polish LP --
        // inject it verbatim (it satisfies every model row, including any
        // lin_sd/z block, to LP tolerance; re-assembling z from exact
        // products could violate the lin_sd row check instead).
        const std::vector<Real>& best_full() const { return best_full_; }
        Real best_obj() const { return best_obj_; }

        // decode-only (no model mutation, no LP): the argmin sigma key of
        // `point` -- cheap enough for the engine thread.  Must build the
        // polish model first: int_cols_ is populated there, and a key
        // emitted before the first run() would lack the '#<values>' integer
        // section, never matching the same face's later keys (one redundant
        // polish per instance).
        const std::string& decode_key(const std::vector<Real>& point)
        {
          if (!polish_)
            build_polish();
          decode(point, Mode::kArgmin, /*apply=*/false);
          return last_key_;
        }

        // Adopt an external column domain as the polish model's BASE bounds:
        // every column is intersected with [lo, hi], and the saved originals
        // move with it so restore_bounds() restores to the TIGHTENED base and
        // the integer clamp targets clamp into it.  Returns the number of
        // columns actually tightened.
        //
        // WHY THIS EXISTS.  `src_` is the KKT model's Highs, not the MIP's
        // live relaxation, and build_polish() copies its LP ONCE.  So the
        // polish LP's bounds are frozen at build time and NOTHING the root
        // node proves afterwards -- propagation, reduced-cost fixing, the
        // complementarity probe's pair fixings -- ever reaches it.  The decode
        // then guesses sides against a proof the model is not allowed to see.
        //
        // STICKY, deliberately: a bound the root node proved is a property of
        // the model, not of one fire, and restore_bounds() is what would
        // otherwise throw it away between attempts.
        //
        // SOUNDNESS.  Restricting the polish can only lose points, never
        // unsound one: a feasible polish LP is still an exact bilevel-feasible
        // point (the fixed sides are identically zero, the rest is follower
        // primal + dual feasibility), and every output is re-certified by the
        // MIP side anyway.  Some adopted fixings are CUTOFF-refuted, i.e.
        // valid only for IMPROVING solutions -- so applying them to a polish
        // whose candidate is worse than the incumbent correctly makes it
        // INFEASIBLE, which is a one-LP proof that nothing better lives there
        // and is already handled ("infeasible polish => discard").  EXPECT the
        // infeasible count to jump; that is the mechanism working.
        //
        // Must be called BETWEEN fires (the model in its restored state): it
        // reads the model's current bounds as the base.  All-or-nothing -- an
        // empty intersection anywhere means the caller handed us a domain this
        // model cannot represent, and half an adoption is worse than none.
        Count
        adopt_domain(const std::vector<Real>& lo, const std::vector<Real>& hi)
        {
          if (polish_stale_)
            {
              polish_.reset();
              polish_stale_ = false;
            }
          if (!polish_)
            build_polish();
          if (Index(lo.size()) != num_cols_ || Index(hi.size()) != num_cols_)
            return 0;
          const size_t nc = size_t(num_cols_);
          std::vector<Real> newlo(nc, Real(0));
          std::vector<Real> newhi(nc, Real(0));
          std::vector<char> changed(nc, 0);
          {
            const HighsLp& plp = polish_->getLp();
            for (Index j = 0; j < num_cols_; ++j)
              {
                newlo[j] = std::max(plp.col_lower_[j], lo[j]);
                newhi[j] = std::min(plp.col_upper_[j], hi[j]);
                if (newlo[j] > newhi[j])
                  return 0;   // empty box: adopt nothing, say so
                changed[j] = (newlo[j] != plp.col_lower_[j]
                              || newhi[j] != plp.col_upper_[j]) ? 1 : 0;
              }
          }
          Count n = 0;
          for (Index j = 0; j < num_cols_; ++j)
            if (changed[j]
                && polish_->changeColBounds(j, newlo[j], newhi[j])
                     == HighsStatus::kOk)
              ++n;
          // The saved originals ARE the base; move them with it, or the very
          // next restore_bounds() undoes the adoption on every pair column.
          for (auto& c : col_orig_)
            { c.lo = newlo[c.idx]; c.hi = newhi[c.idx]; }
          for (auto& c : int_cols_)
            { c.lo = newlo[c.idx]; c.hi = newhi[c.idx]; }
          return n;
        }

        /// FNV-1a over the polish model's CURRENT column bounds.  The direct
        /// test of "the polish LP's bounds are frozen at build time": read it
        /// at two fires and compare.  0 before the model exists.
        unsigned long long
        bounds_fingerprint() const
        {
          if (!polish_)
            return 0;
          const HighsLp& plp = polish_->getLp();
          unsigned long long h = 1469598103934665603ULL;
          const auto mix = [&h](Real x) {
            unsigned long long bits = 0;
            std::memcpy(&bits, &x, sizeof(double));
            for (int b = 0; b < 8; ++b)
              { h ^= (bits >> (8 * b)) & 0xffULL; h *= 1099511628211ULL; }
          };
          for (Index j = 0; j < num_cols_; ++j)
            { mix(plp.col_lower_[j]); mix(plp.col_upper_[j]); }
          for (Index i = 0; i < Index(plp.num_row_); ++i)
            { mix(plp.row_lower_[i]); mix(plp.row_upper_[i]); }
          return h;
        }

        /// Absolute cumulative deterministic work done by the polish solver.
        /// Public so callers that drive this class inside their own budget
        /// (the FJ burst) can measure their share of it.
        double
        polish_ticks() const
        { return polish_ ? polish_->cumulativeSyntheticTick() : 0.0; }

      private:
        // Budget left, in the seconds the caller's cap is written in.
        //
        // In deterministic mode "used" is the LP work this run has done --
        // polish_ is the only thing here that costs anything -- converted at
        // the calibrated tick rate.  Wall clock would make the number of
        // polish solves depend on machine speed, which changes whether a
        // point is found and therefore the incumbent and the whole tree.
        Real
        remaining(const std::chrono::steady_clock::time_point& t0,
                  Real cap) const
        {
          const Real used = Real(effort_secs(polish_ticks_used(), t0));
          return std::max(Real(0.05), cap - used);
        }

        /// Deterministic work done by the polish solver since run() began.
        double
        polish_ticks_used() const
        {
          return polish_ ? polish_->cumulativeSyntheticTick() - polish_ticks0_
                         : 0.0;
        }
        double polish_ticks0_ = 0.0;

        // Plain-LP copy of the KKT model.  The pair vectors MUST be cleared:
        // they would route the polish solve into the complementarity B&B.
        void
        build_polish()
        {
          HighsLp lp = src_.getLp();
          // Integer columns are handled by ROUNDING-AND-FIXING (decode), not
          // by the polish solve: record them with their original bounds (the
          // clamp targets), then strip integrality so the polish stays a
          // plain LP.
          for (Index j = 0; j < Index(lp.integrality_.size()); ++j)
            if (lp.integrality_[j] != HighsVarType::kContinuous)
              int_cols_.push_back({j, lp.col_lower_[j], lp.col_upper_[j]});
          lp.integrality_.clear();
          lp.bilevel_.pairs.clear();
          lp.bilevel_.row_pairs.clear();
          num_cols_ = Index(lp.num_col_);

          polish_.reset(new Highs());
          ::highs::bilevel::util::hgs_init(*polish_);
          ::highs::bilevel::util::hgs_param(*polish_,
            highs::bilevel::util::SolverIntParam::OUTPUT_FLAG,
            IntValue(debug_ ? 1 : 0), false);
          ::highs::bilevel::util::hgs_param(*polish_,
            highs::bilevel::util::SolverIntParam::PRESOLVE,
            IntValue(0), false);
          // single-threaded: may run concurrently with the PADM portfolio,
          // keep it off the shared work-stealing pool
          ::highs::bilevel::util::hgs_param(*polish_,
            highs::bilevel::util::SolverIntParam::NUM_THREADS,
            IntValue(1), false);
          polish_->passModel(lp);

          // originals for restore_bounds(): only pair columns / pair rows
          // are ever touched
          const HighsLp& plp = polish_->getLp();
          for (const auto& p : col_pairs_)
            {
              col_orig_.push_back({p.first,  plp.col_lower_[p.first],
                                              plp.col_upper_[p.first]});
              col_orig_.push_back({p.second, plp.col_lower_[p.second],
                                              plp.col_upper_[p.second]});
            }
          for (const auto& p : row_pairs_)
            {
              col_orig_.push_back({p.second, plp.col_lower_[p.second],
                                              plp.col_upper_[p.second]});
              row_orig_.push_back({p.first,  plp.row_lower_[p.first],
                                              plp.row_upper_[p.first]});
            }
          // integer columns are fixed at rounded values by every decode
          for (const auto& c : int_cols_)
            col_orig_.push_back({c.idx, c.lo, c.hi});
        }

        // restore_bounds() is the ONLY thing keeping the shared polish_ model
        // re-runnable across fires: every decode() fixes pair columns/rows and
        // this puts them back.  A silently failed restore leaves polish_
        // pinned on a stale sigma for every LATER fire, which is not a wrong
        // answer (the certifier still gates each candidate) but is a silent,
        // permanent loss of the heuristic.  Report failure instead, and let
        // run() mark the model for a rebuild.  Nothing is reset here: polish_
        // is still in use by the caller at every call site.
        bool
        restore_bounds()
        {
          bool ok = true;
          for (const auto& c : col_orig_)
            ok = (polish_->changeColBounds(c.idx, c.lo, c.hi)
                    == HighsStatus::kOk) && ok;
          for (const auto& r : row_orig_)
            ok = (polish_->changeRowBounds(r.idx, r.lo, r.hi)
                    == HighsStatus::kOk) && ok;
          if (!ok)
            {
              polish_stale_ = true;
              std::cerr << "[round] restoring the polish model's bounds "
                           "failed; it will be rebuilt before the next fire\n";
            }
          return ok;
        }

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
        decode(const std::vector<Real>& point, Mode mode, bool apply = true)
        {
          const Real eps = Real(1e-9);
          Count n_col_fix = 0, n_lam_fix = 0, n_row_active = 0;
          last_key_.clear();
          last_key_.reserve(col_pairs_.size() + row_pairs_.size() + 1);

          for (Count k = 0; k < (Count)col_pairs_.size(); ++k)
            {
              const auto& p = col_pairs_[k];
              const bool up = k < (Count)col_at_upper_.size() &&
                              col_at_upper_[k] != 0;
              const Real bv =
                  k < (Count)col_bound_.size() ? col_bound_[k] : Real(0);
              // a = |primal RESIDUAL from the pair's reference bound|
              // (== |value| for the historic slack encoding, bv 0 lower)
              const Real a = std::fabs(up ? bv - point[p.first]
                                          : point[p.first] - bv);
              const Real b = std::fabs(point[p.second]);
              Index fix;
              if (mode == Mode::kClearOnly)
                {
                  if (std::min(a, b) > Real(1e-7) * std::max(Real(1),
                                                             std::max(a, b)))
                    { last_key_.push_back('-'); continue; }
                  fix = (a < b - eps) ? p.first : p.second;
                }
              else if (mode == Mode::kPrimalTrust)
                // primal side at its bound -> pin it; else zero the dual side
                fix = (a <= Real(1e-6) * std::max(Real(1), b)) ? p.first
                                                               : p.second;
              else
                // zero the smaller side; on a 0-0 tie prefer the dual side
                // (keeps the primal free to satisfy the follower rows)
                fix = (a < b - eps) ? p.first : p.second;
              last_key_.push_back(fix == p.first ? 'a' : 'b');
              if (apply)
                {
                  if (fix == p.first)
                    {
                      // Pin the PRIMAL side at its reference bound with a
                      // ONE-SIDED tightening: a y carrying both an lb-pair
                      // and a ub-pair can receive both pins, and one-sided
                      // tightenings then intersect to an empty box -> the
                      // polish LP goes infeasible and the candidate is
                      // soundly discarded, instead of a second two-sided
                      // fix certifying a point that violates the
                      // overwritten pair.
                      const HighsLp& plp = polish_->getLp();
                      if (up)
                        polish_->changeColBounds(fix, bv,
                                                 plp.col_upper_[fix]);
                      else
                        polish_->changeColBounds(fix, plp.col_lower_[fix],
                                                 bv);
                    }
                  else
                    polish_->changeColBounds(fix, Real(0), Real(0));
                }
              ++n_col_fix;
            }
          last_key_.push_back('|');

          // row pairs need the row activities at the point.  The walk below
          // indexes a_matrix_ COLUMN-wise; the incumbent model stays colwise
          // today, but a silent format flip would misindex every activity,
          // so fail loudly instead.  Skipped entirely when there are no row
          // pairs: decode_key() advertises itself as cheap and is called per
          // node trigger, and this O(nnz) pass was its dominant cost.
          const HighsLp& lp = src_.getLp();
          // act_ is a MEMBER buffer: decode fires once per node trigger, and
          // a fresh O(num_row) allocation per fire showed up in the profile;
          // assign() reuses the capacity across fires.
          if (!row_pairs_.empty())
            {
              require(lp.a_matrix_.isColwise());
              act_.assign(lp.num_row_, Real(0));
              for (Index j = 0; j < lp.num_col_; ++j)
                {
                  const Real xj = point[j];
                  if (xj == Real(0)) continue;
                  for (HighsInt e = lp.a_matrix_.start_[j];
                       e < lp.a_matrix_.start_[j + 1]; ++e)
                    act_[lp.a_matrix_.index_[e]] += lp.a_matrix_.value_[e] * xj;
                }
            }
          for (const auto& p : row_pairs_)
            {
              const Real lo = lp.row_lower_[p.first];
              const Real hi = lp.row_upper_[p.first];
              // registered row pairs are one-sided inequalities; anything
              // else has no well-defined "active side" here -- leave free
              // (an unfixed pair can only make the polish point violate the
              // engine's pair certificate, never accept an unsound one)
              Real slack, bnd;
              if (hi < kHighsInf && lo <= -kHighsInf)
                { slack = hi - act_[p.first]; bnd = hi; }
              else if (lo > -kHighsInf && hi >= kHighsInf)
                { slack = act_[p.first] - lo; bnd = lo; }
              else
                { last_key_.push_back('-'); continue; }
              const Real lam = std::fabs(point[p.second]);
              bool fix_lam;
              if (mode == Mode::kClearOnly)
                {
                  if (std::min(lam, std::fabs(slack)) >
                        Real(1e-7) * std::max(Real(1),
                                              std::max(lam,
                                                       std::fabs(slack))))
                    { last_key_.push_back('-'); continue; }
                  fix_lam = lam <= slack + eps;
                }
              else if (mode == Mode::kPrimalTrust)
                // row active only where the point has it active
                fix_lam = slack > Real(1e-6) * std::max(Real(1),
                                                        std::fabs(bnd));
              else
                fix_lam = lam <= slack + eps;
              last_key_.push_back(fix_lam ? 'l' : 'r');
              if (!apply)
                continue;
              if (fix_lam)
                {
                  polish_->changeColBounds(p.second, Real(0), Real(0));
                  ++n_lam_fix;
                }
              else if (hi < kHighsInf)
                {
                  polish_->changeRowBounds(p.first, hi, hi);
                  ++n_row_active;
                }
              else
                {
                  polish_->changeRowBounds(p.first, lo, lo);
                  ++n_row_active;
                }
            }
          // Integer columns: round to the nearest in-bounds integer and fix.
          // Same treatment in every mode -- the attempt structure varies the
          // pair assignment, not the rounding.  Part of the canonical key:
          // with integer columns present, sigma alone no longer determines
          // the polish point, so dedup across fires must see the values too.
          Count n_int_fix = 0;
          if (!int_cols_.empty())
            {
              last_key_.push_back('#');
              for (const auto& c : int_cols_)
                {
                  const Real v = std::min(
                    c.hi, std::max(c.lo, std::round(point[c.idx])));
                  last_key_ += std::to_string((long long)v);
                  last_key_.push_back(',');
                  if (!apply)
                    continue;
                  polish_->changeColBounds(c.idx, v, v);
                  ++n_int_fix;
                }
            }
          if (debug_)
            std::cerr << "[round-dbg] decode mode=" << int(mode)
                      << " col_fix=" << n_col_fix << "/" << col_pairs_.size()
                      << " lam_fix=" << n_lam_fix
                      << " row_active=" << n_row_active
                      << " (row pairs " << row_pairs_.size() << ")"
                      << " int_fix=" << n_int_fix << "/" << int_cols_.size()
                      << "\n";
        }

        bool
        polish_solve(Real time_cap, bool record)
        {
          // a rejected time limit leaves the PREVIOUS one in force, which on a
          // shared, long-lived polish_ means the LP can run to someone else's
          // (larger) budget.  remaining() floors at 0.05s so this is not
          // reachable today; decline to solve rather than overrun if it ever
          // becomes so.
          if (polish_->setOptionValue("time_limit", double(time_cap))
                != HighsStatus::kOk)
            {
              std::cerr << "[round] polish time limit " << double(time_cap)
                        << " rejected; skipping this polish solve\n";
              return false;
            }
          try
            {
              ::highs::bilevel::util::hgs_optimize(*polish_);
            }
          catch (const std::exception& e)
            {
              if (debug_)
                std::cerr << "[round-dbg] polish threw: " << e.what() << "\n";
              return false;
            }
          if (debug_)
            std::cerr << "[round-dbg] polish status = "
                      << polish_->modelStatusToString(
                           polish_->getModelStatus())
                      << " obj = "
                      << polish_->getInfo().objective_function_value << "\n";
          if (::highs::bilevel::util::hgs_status(*polish_)
              != MIPSolverExitCode::OPTIMAL)
            return false;
          if (record)
            {
              best_full_ = polish_->getSolution().col_value;
              best_obj_  = polish_->getInfo().objective_function_value;
            }
          return true;
        }

        struct ColBounds { Index idx; Real lo, hi; };
        struct RowBounds { Index idx; Real lo, hi; };
        struct IntCol    { Index idx; Real lo, hi; };

        const Highs& src_;
        const std::vector<Pair>& col_pairs_;
        const std::vector<Pair>& row_pairs_;
        // lockstep with col_pairs_: pair side + reference bound (see ctor)
        const std::vector<char>& col_at_upper_;
        const std::vector<Real>& col_bound_;
        std::unique_ptr<Highs> polish_;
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
        static bool debug_env()
        {
          static const bool v =
            ::highs::bilevel::util::hbs_env_on("HBS_ROUND_DEBUG", false);
          return v;
        }
        const bool debug_ = debug_env();
      };
    } // namespace rounding
  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_BILEVEL_ROUNDING_CCT
