// -----------------------------------------------------------------------------
/// @file
/// @brief  KktHeuristics bodies of the dual vertex search driver: budget
///         mode, gap tolerances, and the DVS calls at the root and from the
///         root LP (see kkt_heuristics.h).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------


#include <beers/core/kkt_heuristics.h>

#include <beers/data/aux_lp.h>
#include <beers/util/log_layout.hpp>

// kSolutionSource* -- the lane letters an injected candidate reports with.
#include "mip/HighsMipSolverData.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <atomic>
#include <future>
#include <iomanip>
#include <limits>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

#include <beers/util/env_flag.hpp>
#include <beers/data/instance_data.h>
#include <beers/data/model_ops.h>
#include <beers/core/bilevel_greedy.h>
#include <beers/core/bilevel_rounding.h>
#include <beers/padm/padm_reformulation.h>
#include <beers/padm/padm_heuristic.h>
#include "beers/util/det_effort.hpp"
#include "beers/mip/root_primal.hpp"

namespace beers
{
  namespace core
  {
      // Budget denomination of a DVS call.  Under BEERS_DETERMINISTIC
      // (default on) the caps are EFFORT seconds -- deterministic work at
      // the calibrated tick rate, every LP stopped by a tick clamp -- so the
      // walk, and every point it hands the tree, is independent of machine
      // load.  The live wall left before the -t deadline is only the safety
      // net (the same contract heur_budget's wall clamp keeps).
      void
      KktHeuristics::dvs_budget_mode(DualVertexSearch::Params& P,
                                     const HighsCallbackOutput* data_out) const
      {
        P.det = det_effort();
        P.ticks_per_sec = det_ticks_per_sec();
        P.wall_cap =
          double(std::max(Real(0), heur_.budget.wall_left(data_out)));
        // Hard wall safety clamp relative to the cap (kHeurWallFactor): the
        // work model underestimates huge cold LP solves / presolve / IPM
        // starts (ex9_50_50: a 1 s lane took 4.9 s), so a call may not
        // exceed max(1, factor x cap) + 0.05 s of wall (the floor keeps a
        // cap that heur_budget shrank from turning the clamp into a
        // load-dependent stop).
        if (!P.det)
          P.wall_cap = std::min(P.wall_cap,
                                std::max(1.0, kHeurWallFactor * P.time_cap) + 0.05);
        // DVS applies the same rule on its own copy of the two constants --
        // it must not reach into the model -- so they come from the one
        // place that reads them.
        P.stop_gap = opt_gap_tol();
        P.stop_abs_gap = abs_gap_tol();
      }

      double
      KktHeuristics::opt_gap_tol() const
      {
        return double(heur_.options.rel_gap);
      }

      double
      KktHeuristics::abs_gap_tol() const
      {
        return double(heur_.options.abs_gap);
      }

      bool
      KktHeuristics::at_root_bound(double obj) const
      {
        const double lb = double(heur_.root_dual_bound_);
        if (!(std::fabs(lb) < 1e30) || !(std::fabs(obj) < 1e30))
          return false;
        // The solver's own stop (HighsMipSolverData::computeNewUpperLimit
        // for a continuous objective): lb >= ub - max(rel * |ub|, abs), with
        // |ub| the original-space objective.  NOT rel * max(1, |ub|): below
        // |ub| = 1 that is an absolute 1e-4 the solver does not grant, so
        // the root stack would skip its engines (PADM, DVS, the whole
        // portfolio under bilevel_root_dual_overlay) on a root the tree still has to
        // close.  The integral-objective rounding only makes the solver
        // stop earlier, so this test stays on the safe side of it.
        return obj - lb <= std::max(opt_gap_tol() * std::fabs(obj),
                                    abs_gap_tol());
      }

      // DVS stops once its best point reaches the root dual bound (to 1e-9
      // relative): nothing better exists, the rest of the walk is pure cost.
      double
      KktHeuristics::dvs_stop_obj() const
      {
        if (!(std::fabs(heur_.root_dual_bound_) < Real(1e30)))
          return -1e300;
        return double(heur_.root_dual_bound_);
      }

      // One DVS call: clamp the cap to the effort and live wall left
      // (heur_budget, NOT bnb_time_left: the latter reads the callback-ENTRY
      // snapshot and ignores the wall the chain has already burnt), run it
      // off the engine's thread (the aux Highs would bind the engine's
      // thread-local scheduler, see polish_candidate), and push the
      // candidate + its heuristics-table row.  `z_obj` < inf: seeded walk
      // from the bilevel-feasible `z`; inf: root-LP walk with the
      // feasibility phase.  Returns false when the budget left was too
      // small to start.
      bool
      KktHeuristics::dvs_call(std::vector<HeurCandidate>& cands,
                              const HighsCallbackOutput* data_out,
                              DualVertexSearch::Params& P,
                              const RealVector& z, double z_obj,
                              const char* tag, const char* row,
                              const char* src_tag)
      {
        const auto t0 = std::chrono::steady_clock::now();
        P.time_cap = double(heur_.budget.heur_budget(Real(P.time_cap), Real(0),
                                                 data_out));
        if (!(P.time_cap > 0.05))
          {
            // The only skip that used to be SILENT even at -V: every gate in
            // dvs_root/dvs_nopoint announces itself, but a call starved of
            // budget returned here without a line, so the log showed neither
            // a run nor a reason.  No table row either way -- a skip never
            // reaches record_heur_result, which is what keeps the Heuristics
            // table and the report tally counting runs, not attempts.
            if (root_primal_log())
              std::fprintf(stderr, "%s result=skip-budget cap=%.3f "
                           "time=0.000\n", tag, P.time_cap);
            heur_.results.tally_skip(row,   // heuristics report
                                    MipHeuristicTally::kNoAccount);
            return false;
          }
        P.stop_obj = dvs_stop_obj();
        // int_row_viol is printed only on the log line below
        P.count_row_viol = root_primal_log();
        dvs_budget_mode(P, data_out);
        HeuristicResults::HeurRunning live_mark(heur_.results, "DVS");
        const bool had_point = heur_.point_in_hand(data_out->mip_primal_bound);
        const bool seeded = z_obj < 1e300;
        bool ok = false;
        auto fut = std::async(std::launch::async, [&] {
          if (!heur_.dvs.engine)
            heur_.dvs.engine.reset(new DualVertexSearch(
              v_.model, int(v_.first_dual_var_idx),
              int(v_.data.num_ll_duals()),
              heur_.eff_lb_.empty() ? nullptr : &heur_.eff_lb_,
              heur_.eff_ub_.empty() ? nullptr : &heur_.eff_ub_));
          return seeded ? heur_.dvs.engine->run(z, z_obj, P)
                        : heur_.dvs.engine->run_relax(z, P);
        });
        try { ok = fut.get(); }
        catch (const std::exception&) { ok = false; }
        HeurCandidate dc;
        dc.tag = tag;
        if (ok)
          {
            dc.found = true;
            dc.obj = Real(heur_.dvs.engine->best_obj());
            dc.full = heur_.dvs.engine->best_full();
            split_kkt_solution(dc.full, dc.xy, dc.duals);
          }
        dc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        if (heur_.dvs.engine && root_primal_log())
          {
            // one line per call with the heuristic's own cost
            const auto& st = heur_.dvs.engine->stats();
            char src[160] = "";
            if (src_tag)
              std::snprintf(src, sizeof(src), " src=%s src_obj=%.10g",
                            src_tag, z_obj);
            std::fprintf(stderr,
                    "%s%s start=%.10g best=%.10g result=%s "
                    "start_gap=%.4g min_gap=%.4g feas_lps=%d feas_moves=%d "
                    "t_feas=%.3f iters=%d moves=%d improving=%d lps=%d "
                    "lp_iters=%lld ftran=%d t_best=%.3f t_dstart=%.3f "
                    "t_startlp=%.3f cap=%.1f presolve=%d t_lp=%.3f t_move=%.3f "
                    "t_ftran=%.3f hits=%lld ticks=%.4g eff=%.3f time=%.3f "
                    "root_eff=%.3f max_dry=%.3f int_fixed=%d "
                    "int_row_viol=%d\n",
                    tag, src, st.start_obj, st.best_obj,
                    st.result, st.start_gap, st.min_gap, st.feas_lps,
                    st.feas_moves, st.t_feas, st.iters, st.moves, st.improving,
                    st.lps, (long long)st.lp_iters, st.ftran, st.t_best,
                    st.t_dual_start, st.t_start_lp, P.time_cap,
                    int(P.start_presolve), st.t_lp, st.t_move, st.t_ftran,
                    st.cache_hits, st.ticks, st.effort, double(dc.secs),
                    double(data_out->synthetic_ticks)
                      / double(det_ticks_per_sec()), st.max_dry,
                    st.int_fixed, st.int_row_viol);
          }
        heur_.results.record_heur_result(
          {row, dc.found, dc.found ? dc.obj : Real(0), dc.secs});
        // Heuristics report: the walk's own work model is its effort; a
        // walk out of time stopped on its per-call cap, or on the wall
        // deadline when its effort was still under the cap.
        {
          Real effort = Real(0);
          HeuristicResults::Stop stop = MipHeuristicTally::kOwn;
          if (heur_.dvs.engine)
            {
              const auto& st = heur_.dvs.engine->stats();
              effort = Real(st.effort);
              if (std::strncmp(st.result, "time", 4) == 0)
                stop = st.effort >= P.time_cap ? MipHeuristicTally::kCap
                                               : MipHeuristicTally::kDeadline;
            }
          heur_.results.tally_run(row, effort, dc.secs, dc.found, stop,
                                  had_point, MipHeuristicTally::kNoAccount);
        }
        cands.push_back(std::move(dc));
        return true;
      }

      void
      KktHeuristics::dvs_root(std::vector<HeurCandidate>& cands,
                              const HighsCallbackOutput* data_out,
                              std::size_t first, Real beat,
                              const char* tag, const char* row)
      {
        const RootPrimalConfig& rpc = root_primal_config();
        if (!heur_.options.features.bilevel_dvs_seeded)
          return;
        // dvs_max_nnz: the seeded walk is DEAD on big models, so do not
        // pay its start LP there.  Measured over rpb-lean-434 and
        // rpb-mid-434 (434 instances each, 2026-09-27): above 10 000
        // presolved nonzeros the walk does 0 pivots and 1 LP in 97 of 97
        // calls on both runs -- median walk iterations collapse 153 (< 1k
        // nnz) -> 5 (1-10k) -> 0 (> 10k), median LPs 402 -> 94 -> 1 -- and
        // those calls carry 74.9 s, 91% of this lane's whole cost, for one
        // 0.15% move that owns no win.  The largest IMPROVING seeded call
        // sits at 4 174 nonzeros, so the threshold keeps 2.4x margin.  The
        // seeded lane's analogue of the lane's expensive-root-LP skip.
        {
          const HighsInt nnz = v_.model.getLp().a_matrix_.value_.size();
          if (int64_t(nnz) > rpc.dvs_max_nnz)
            {
              if (::beers::core::root_primal_log())
                std::fprintf(stderr, "%s result=skip-max-nnz nnz=%d "
                             "limit=%lld time=0.000\n", tag, int(nnz),
                             (long long)rpc.dvs_max_nnz);
              return;
            }
        }
        const HeurCandidate* src = nullptr;
        for (std::size_t i = first; i < cands.size(); ++i)
          {
            const HeurCandidate& c = cands[i];
            // user points never seed a built-in engine
            if (c.producer == HeurCandidate::Producer::kUser)
              continue;
            if (c.found && candidate_integral(c) && c.obj < beat
                && (!src || c.obj < src->obj))
              src = &c;
          }
        if (!src)
          return;
        // Universal early exit: the source (or the tree's incumbent) is
        // already within the solver's gap of the root bound.
        if (at_root_bound(double(src->obj))
            || at_root_bound(double(data_out->mip_primal_bound)))
          {
            if (::beers::core::root_primal_log())
              std::fprintf(stderr, "%s src=%s src_obj=%.10g "
                           "result=skip-at-bound time=0.000\n",
                           tag, src->tag, double(src->obj));
            return;
          }
        // The source is the DVS lane's own point and the lane ended by
        // walking out its neighbourhood (dry / stuck / patience): the seeded
        // walk would restart at the same vertex and repeat the lane's walk.
        // A lane cut off by its cap or a numerically moved vertex
        // (move-infeasible) is still continued.
        if (std::strncmp(src->tag, "[dvs-rootlp", 11) == 0
            && heur_.dvs.dvs_rootlp_walked_out_
            && double(src->obj) == heur_.dvs.dvs_rootlp_best_)
          {
            if (::beers::core::root_primal_log())
              std::fprintf(stderr, "%s src=%s src_obj=%.10g "
                           "result=skip-rootlp-walked time=0.000\n",
                           tag, src->tag, double(src->obj));
            return;
          }
        const RealVector z = src->full.empty()
          ? assemble_kkt_solution(src->xy, src->duals) : src->full;
        DualVertexSearch::Params P;
        P.time_cap = rpc.dvs_time;
        P.dry_secs = rpc.dvs_seeded_dry;
        dvs_call(cands, data_out, P, z, double(src->obj), tag, row, src->tag);
      }

      void
      KktHeuristics::dvs_from_rootlp(std::vector<HeurCandidate>& cands,
                                const HighsCallbackOutput* data_out,
                                double cap, bool presolve, bool ipm,
                                const char* row, const RealVector* from)
      {
        const RealVector& seed = from ? *from : heur_.latches.heur_root_seed_;
        if (Dimension(seed.size()) != ::beers::util::hgs_num_vars(v_.model))
          return;
        const RootPrimalConfig& rpc = root_primal_config();
        // rows "dvs-rootlp" / "dvs-nopoint", and the same two runs from the
        // leader-lifted root point, "dvs-rootlp-lift" / "dvs-nopoint-lift"
        const bool rootlp = std::strncmp(row, "dvs-rootlp", 10) == 0;
        const bool lifted = std::strstr(row, "-lift") != nullptr;
        DualVertexSearch::Params P;
        P.time_cap = cap;
        P.start_presolve = presolve;
        P.dstart_ipm = ipm;
        P.dry_secs = rpc.dvs_dry;
        // The lane's dry window is relative: the time the walk took to its
        // last new best, floored at dvs_rootlp_dry_min and capped at
        // dvs_dry.  Measured on easy.txt: 71 lane calls spent 16.8 of
        // 23.1 effort seconds in the dry tail after their last improvement;
        // the general* wins improve last at ~0.01.
        if (rootlp)
          {
            P.dry_rel = 1.0;
            P.dry_min = rpc.dvs_rootlp_dry_min;
          }
        const char* tag = rootlp
          ? (lifted ? "[dvs-rootlp-lift]" : "[dvs-rootlp]")
          : (lifted ? "[dvs-nopoint-lift]" : "[dvs-nopoint]");
        if (!dvs_call(cands, data_out, P, seed, 1e300, tag, row))
          return;
        // A lifted run replaces the primary run's record only when it found
        // a strictly better point: the seeded walk starts from the best
        // point, so the record has to describe the run that produced it.
        if (rootlp && heur_.dvs.engine
            && (!lifted
                || (cands.back().found
                    && double(cands.back().obj) < heur_.dvs.dvs_rootlp_best_)))
          {
            const HeurCandidate& dc = cands.back();
            const char* res = heur_.dvs.engine->stats().result;
            heur_.dvs.dvs_rootlp_walked_out_ = dc.found
              && (std::strcmp(res, "dry") == 0 || std::strcmp(res, "stuck") == 0
                  || std::strcmp(res, "patience") == 0);
            heur_.dvs.dvs_rootlp_best_ = dc.found ? double(dc.obj) : 1e300;
          }
      }

  } // namespace core
} // namespace beers
