// -----------------------------------------------------------------------------
/// @file
/// @brief  Bodies for KktHeuristics (see kkt_heuristics.h) plus the two
///         KktReformulation forwarders that construct it -- the
///         HeurHookAdapter::runHeuristics override and print_heuristics_summary.
///         The .cpp includes the complete KktReformulation, so these bodies see
///         the owner's members directly (the fat-reference style); the header
///         only forward-declares nothing (it includes the owner) and carries
///         the declarations and their contract comments.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/core/kkt_heuristics.h>

#include <bilevel/data/log_layout.hpp>

// kSolutionSource* -- the lane letters an injected candidate reports with.
#include "mip/HighsMipSolverData.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <future>
#include <iomanip>
#include <limits>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/instance_data.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/core/bilevel_greedy.h>
#include <bilevel/core/bilevel_rounding.h>
#include <bilevel/core/bilevel_fj.h>
#include <bilevel/padm/padm_reformulation.h>
#include <bilevel/padm/padm_heuristic.h>
#include <bilevel/padm/padm_portfolio.hpp>
#include "bilevel/core/det_effort.hpp"

namespace highs::bilevel
{
  namespace core
  {
      std::vector<KktHeuristics::Index>
      KktHeuristics::certified_integer_primal_cols() const
      {
        std::vector<Index> cols;
        const HighsLp& lp = r_.model_.getLp();
        for (Index j = 0; j < Index(lp.integrality_.size()) &&
                          j < r_.data_.num_primal_vars; ++j)
          if (lp.integrality_[j] != HighsVarType::kContinuous)
            cols.push_back(j);
        return cols;
      }

      void
      KktHeuristics::apply_padm_integrality(PadmProblem& p) const
      {
        const std::vector<Index> cols = certified_integer_primal_cols();
        if (!cols.empty())
          p.impose_integrality(cols);
      }

      void
      KktHeuristics::apply_padm_dual_bounds(PadmProblem& p) const
      {
        if (!::highs::bilevel::util::hbs_env_on("HBS_PADM_DUAL_BOUNDS", true))
          return;
        const Index n_duals = r_.data_.num_ll_duals();
        RealVector lb(n_duals), ub(n_duals);
        for (Index k = 0; k < n_duals; ++k)
          {
            const Index col = r_.first_dual_var_idx_ + k;
            lb[k] = ::highs::bilevel::util::hgs_lb(r_.model_, col);
            ub[k] = ::highs::bilevel::util::hgs_ub(r_.model_, col);
          }
        const Count n = p.restrict_dual_columns(lb, ub);
        // stderr: the root heuristics build their PADM instances inside a
        // CoutSilencer, which would swallow a std::cout line here.
        if (n > 0 && ::highs::bilevel::util::hbs_env_on("HBS_PADM_DEBUG", false))
          std::cerr << "[padm-dbg] adopted " << n << " of " << n_duals
                    << " KKT dual column bound(s) in the 2nd block ("
                    << r_.ll_presolve_.pinned_dual_ids().size()
                    << " of them LL-presolve zero pins)\n";
      }

      void
      KktHeuristics::ensure_padm_problem()
      {
        if (r_.heur_.padm_problem_) return;
        r_.heur_.padm_problem_.reset(new PadmProblem(r_.data_, RelaxationMode::LP_LP));
        // same thread count as the host solve: HiGHS has one global thread
        // scheduler and a mismatching LP solve breaks later ones.
        //
        // Output stays OFF regardless of -V.  -V is the HOST solve's verbosity;
        // PADM's two block LPs are internal machinery re-solved once per ADM
        // iteration, so forwarding it printed a full HiGHS solve banner per
        // iteration per block.  Measured: on ctg-paper-defaults-R the single
        // log for exp-1-500-5-5_50_50 reached 37 MB, 65205 copies of "Solving
        // LP with useful basis so presolve not used" -- `-V` runs averaged
        // 64.8 MB/run against 3.5 MB without it, 84% of the whole results
        // archive.  Every other internal solver the fork builds is already
        // silent (greedy hardwires 0, rounding uses its own debug_ gate) and
        // the portfolio path below already passed false; this was the outlier.
        // PADM block logging keeps its own dedicated opt-in, PADM_SOLVER_LOG,
        // which build_models() applies after this call and so still wins.
        r_.heur_.padm_problem_->configure_models(IntValue(r_.heur_.padm_opts_.threads),
                                           false);
        r_.heur_.padm_problem_->build_models();
        apply_padm_integrality(*r_.heur_.padm_problem_);
        apply_padm_dual_bounds(*r_.heur_.padm_problem_);
      }

      void
      KktHeuristics::ensure_padm_portfolio(int n)
      {
        if (Index(r_.heur_.padm_portfolio_problems_.size()) == Index(n)) return;
        r_.heur_.padm_portfolio_problems_.clear();
        for (int i = 0; i < n; ++i)
          {
            std::unique_ptr<PadmProblem> p(
              new PadmProblem(r_.data_, RelaxationMode::LP_LP));
            p->configure_models(IntValue(1), false);
            p->build_models();
            apply_padm_integrality(*p);
            apply_padm_dual_bounds(*p);
            r_.heur_.padm_portfolio_problems_.push_back(std::move(p));
          }
      }

      void
      KktHeuristics::run_heuristics(const HighsMipHeuristicCallPoint call_point,
                     const HighsCallbackOutput* data_out,
                     HighsCallbackInput* data_in)
      {
        // ONE anchor per callback: every wall cap below reads
        // r_.heur_.wall_left(), which measures from here.  See note_callback_entry.
        r_.heur_.note_callback_entry(data_out);
        switch (call_point)
          {
            case HighsMipHeuristicCallPoint::kFirstRootLp:
              root_lp_heuristics(data_out, data_in);
              break;
            case HighsMipHeuristicCallPoint::kRootSepaRound:
              sepa_round_heuristics(data_out, data_in);
              break;
            case HighsMipHeuristicCallPoint::kRootDone:
              root_done_heuristics(data_out, data_in);
              break;
            case HighsMipHeuristicCallPoint::kNode:
              node_heuristics(data_out, data_in);
              break;
          }
      }

      bool
      KktHeuristics::seed_differs(const RealVector& a, const RealVector& b) const
      {
        if (a.size() != b.size())
          return true;
        Real tol = Real(1e-6);
        r_.model_.getOptionValue("mip_feasibility_tolerance", tol);
        for (size_t i = 0; i < a.size(); ++i)
          if (std::fabs(a[i] - b[i]) > tol)
            return true;
        return false;
      }

      void
      KktHeuristics::root_lp_heuristics(const HighsCallbackOutput* data_out,
                         HighsCallbackInput* data_in)
      {
        if (r_.heur_.heur_root_done_)
          return;
        r_.heur_.heur_root_seed_ = data_out->mip_solution;
        // Two latches, because "the portfolio has had its shot" and "the
        // portfolio completed" are different questions and the two consumers
        // ask different ones.
        //
        // heur_root_attempted_ is set BEFORE the pass and gates the cheap
        // per-round lane, whose gate reads `if (!attempted) return;` -- the
        // lane is waiting its TURN, so a portfolio that threw has still had
        // its turn.  Gating that lane on completion instead would silently
        // disable it for the whole solve whenever the pass throws: measured
        // on biella1_0_100 with an injected throw, 1 node -> 714, because
        // the lane is what produced the incumbent there.
        //
        // heur_root_done_ is set AFTER the pass and gates re-running the
        // portfolio.  The hook adapter now catches, so a throw no longer
        // unwinds the search; leaving this clear on a throw gives
        // root_done_heuristics exactly one more attempt, from the
        // cut-strengthened end-of-root vertex.  Bounded (both call points
        // fire at most once per root) and free on the success path.
        r_.heur_.heur_root_attempted_ = true;
        root_portfolio_pass(data_out, data_in);
        r_.heur_.heur_root_done_ = true;
      }

      void
      KktHeuristics::root_done_heuristics(const HighsCallbackOutput* data_out,
                           HighsCallbackInput* data_in)
      {
        root_done_portfolio(data_out, data_in);
      }

      void
      KktHeuristics::root_done_portfolio(const HighsCallbackOutput* data_out,
                          HighsCallbackInput* data_in)
      {
        if (!r_.heur_.heur_root_done_)
          {
            // defensive: kFirstRootLp did not fire (it publishes nothing
            // when the first root LP came back without a usable point)
            r_.heur_.heur_root_seed_ = data_out->mip_solution;
            r_.heur_.heur_root_attempted_ = true;   // before the pass, as above
            root_portfolio_pass(data_out, data_in);
            r_.heur_.heur_root_done_ = true;        // after the pass, as above
            dvs_fallback(data_out, data_in, true);
            return;
          }
        if (std::fabs(data_out->mip_primal_bound) < Real(1e30))
          return;   // an incumbent exists: the tree improves it from here
        bool after_pass = false;
        if (seed_differs(data_out->mip_solution, r_.heur_.heur_root_seed_))
          {
            // a second pass from a different root point (the same point
            // would replay the first pass)
            r_.heur_.heur_root_seed_ = data_out->mip_solution;
            root_portfolio_pass(data_out, data_in);
            after_pass = true;
          }
        dvs_fallback(data_out, data_in, after_pass);
      }

      double
      KktHeuristics::dvs_fallback_cap() const
      {
        // 30 s keeps every measured hit (5.6-26 s at -t 300) and halves the
        // burn where the start LP alone costs 40-55 s (ex9/ex10)
        double cap = std::min(30.0,
          0.1 * double(r_.heur_.padm_opts_.bnb_time_limit));
        if (const char* v = std::getenv("HBS_DVS_FALLBACK_TIME"))
          cap = std::atof(v);
        return cap;
      }

      // HBS_DVS_FALLBACK (default off): the root is done (this call point is
      // only reached when the root LP is not infeasible), the whole root
      // portfolio ran -- both passes -- and there is still NO point: run the
      // root-LP DVS once more, seeded at the last root point the portfolio
      // saw, in feasibility mode with the large cap (dvs_fallback_cap,
      // clamped to the effort and wall left), start presolve and dual-start
      // IPM (HBS_DVS_FALLBACK_PRESOLVE=0 / HBS_DVS_FALLBACK_IPM=0 opt out).
      // Once per solve.
      void
      KktHeuristics::dvs_fallback(const HighsCallbackOutput* data_out,
                                  HighsCallbackInput* data_in,
                                  bool after_pass)
      {
        static const bool fb_on =
          ::highs::bilevel::util::hbs_env_on("HBS_DVS_FALLBACK", false);
        if (!fb_on || r_.heur_.dvs_fallback_done_)
          return;
        r_.heur_.dvs_fallback_done_ = true;
        // data_out is the ENTRY snapshot: a portfolio pass run in this same
        // callback may have injected a point it does not show yet.
        if (std::fabs(data_out->mip_primal_bound) < Real(1e30)
            || (after_pass && r_.heur_.last_pass_found_))
          return;
        // the end-of-root bound is at least as tight as the first root
        // LP's (the fallback stops at it, to the solver's gap)
        if (std::fabs(data_out->mip_dual_bound) < Real(1e30))
          r_.heur_.root_dual_bound_ = data_out->mip_dual_bound;
        std::vector<HeurCandidate> cands;
        r_.heur_.clear_heur_results();
        dvs_rootlp(cands, data_out, dvs_fallback_cap(),
          ::highs::bilevel::util::hbs_env_on("HBS_DVS_FALLBACK_PRESOLVE", true),
          ::highs::bilevel::util::hbs_env_on("HBS_DVS_FALLBACK_IPM", true),
          "dvs-fallback");
        if (r_.heur_.heur_results_.empty())
          return;
        inject_best(cands, data_in, data_out->mip_primal_bound);
        print_heuristics_table();
        data_in->user_printed_log = true;
      }

      unsigned long long
      KktHeuristics::vec_fingerprint(const RealVector& v)
      {
        unsigned long long h = 1469598103934665603ULL;
        for (const Real x : v)
          {
            unsigned long long bits = 0;
            static_assert(sizeof(bits) >= sizeof(double), "fp width");
            std::memcpy(&bits, &x, sizeof(double));
            for (int b = 0; b < 8; ++b)
              {
                h ^= (bits >> (8 * b)) & 0xffULL;
                h *= 1099511628211ULL;
              }
          }
        return h;
      }

      bool
      KktHeuristics::round2_diff_on()
      {
        static const bool v =
          ::highs::bilevel::util::hbs_env_on("HBS_ROUND2_DIFF", false);
        return v;
      }

      void
      KktHeuristics::sepa_round_heuristics(const HighsCallbackOutput* data_out,
                            HighsCallbackInput* data_in)
      {
        if (!r_.heur_.heur_root_attempted_)
          return;   // the portfolio owns the first shot -- its TURN, not its
                    // success: a portfolio that threw has still had it
        // greedy is this lane's ONLY producer (round-relax, the other one,
        // was deleted), so rounding_enabled_ cannot keep it useful.  With
        // the second disjunct still in, the 103 coupling-gated instances
        // -- greedy off, rounding on by default -- passed this guard on
        // EVERY separation round and paid ensure_rounding(), an O(nnz)
        // decode_key, a sepa_round_sigmas_ insert and a root_dual_bound_
        // overwrite, to then inject_best over an empty vector.
        if (!r_.heur_.greedy_enabled_)
          return;
        if (Dimension(data_out->mip_solution.size())
            != ::highs::bilevel::util::hgs_num_vars(r_.model_))
          return;   // no point published
        // Same sizing as the portfolio pass, via the one shared formula: this
        // lane used to re-grow the pool with the root-work multiplier of its
        // own, so by the late separation rounds it disagreed with the pass
        // about how big the budget was.  With the fraction-of-limit pool the
        // re-grow is a no-op, which is the point.
        r_.heur_.heur_pool_ = std::max(r_.heur_.heur_pool_, r_.heur_.heur_pool_size(data_out));
        if (r_.heur_.heur_pool_ > Real(0) && r_.heur_.heur_pool_left() <= Real(0))
          return;
        ensure_rounding();
        const std::string key =
          r_.heur_.rounding_->decode_key(data_out->mip_solution);
        if (!r_.heur_.sepa_round_sigmas_.insert(key).second)
          return;   // face already tried at an earlier round
        r_.heur_.root_dual_bound_ = data_out->mip_dual_bound;
        std::vector<HeurCandidate> cands;
        // This lane APPENDS to heur_results_ (only the portfolio pass clears
        // it), so attribution has to start where the lane did.
        const size_t attr_from = r_.heur_.heur_results_.size();
        {
          CoutSilencer silence;
          if (r_.heur_.greedy_enabled_)
            {
              r_.heur_.greedy_cancel_.store(false);
              // fresh thread: aux solves must not run on the engine thread
              // (thread-local scheduler mismatch; see polish_candidate)
              auto gfut = std::async(std::launch::async,
                [this, data_out]
                { return greedy_compute_root(data_out); });
              bool gfound = false;
              try { gfound = gfut.get(); }
              catch (const std::exception&) { gfound = false; }
              cands.push_back(
                greedy_candidate(gfound, "[greedy-sepa]", "greedy-sepa"));
              // NOTE: this candidate carries producer == kGreedy and is NOT
              // polished -- see polish_candidate's header.  Anyone writing
              // "polish every kGreedy candidate" wires this lane by accident
              // and pays a 5 s cap PER SEPARATION ROUND; on biella1_0_100
              // that is 35 s against a 1.75 s solve.
            }
        }
        inject_best(cands, data_in, data_out->mip_primal_bound);
        emit_attribution("sepa", data_out->mip_primal_bound, attr_from);
        for (const HeurCandidate& c : cands)
          if (c.cert == HeurCandidate::Cert::kAccepted)
            {
              std::cout << "[heur-sepa] injected " << c.tag << " objective "
                        << c.obj << " during root separation\n";
              data_in->user_printed_log = true;
              break;
            }
      }

      void
      KktHeuristics::root_portfolio_pass(const HighsCallbackOutput* data_out,
                          HighsCallbackInput* data_in)
      {
        stratcut_diag("root", data_out);
        r_.heur_.clear_heur_results();
        // The pass runs for tens of seconds on hard roots and its table can
        // only print once every engine is back (the injected row's star is
        // decided last).  On a terminal the Heuristics row is live meanwhile:
        // engines running, rows in, best objective so far.  Stopped before
        // the injection, whose incumbent can start a probe with a row of its
        // own.
        ::highs::bilevel::util::LiveRow live_row(
          "Heuristics", [this] { return r_.heur_.heur_progress_text(); });
        // The incumbent as this pass STARTS -- what a winning candidate is
        // measured against (see inject_best).
        const Real entry_primal_bound = data_out->mip_primal_bound;
        // Each peer COMPUTES in isolation (own models / own thread, no
        // data_in access): greedy and rounding overlap the PADM
        // portfolio on side threads, the manager then collects all
        // candidates and injects the best through one setSolution.
        // HBS_GREEDY_PARALLEL=0 forces the side lanes sequential.
        const bool parallel =
          ::highs::bilevel::util::hbs_env_on("HBS_GREEDY_PARALLEL", true);
        // Lane plan (j = padm_opts_.threads):
        //   j == 1: sequential -- PADM, then FJ seeded from the best
        //           candidate (fj_root below).
        //   j >= 2: FJ gets its own lane, running from the start:
        //           UNSEEDED until PADM publishes a first incumbent to
        //           the bus, then adopting it as seed + cutoff.  PADM
        //           workers ladder-resume on FJ improvements.
        //   greedy: own lane only at j >= 3 (FJ outranks it at j == 2);
        //           at j == 2 it runs as a filler after FJ's lane ends.
        const bool fj_par = r_.heur_.fj_enabled_ && parallel
          && r_.heur_.padm_opts_.threads >= 2
          && ::highs::bilevel::util::hbs_env_on("HBS_FJ_PAR", true);
        // greedy-first owns the greedy run itself (below), so the lane
        // machinery must not fire a second one
        const bool greedy_lane = r_.heur_.greedy_enabled_ && !r_.heur_.greedy_first_
          && (!fj_par || r_.heur_.padm_opts_.threads >= 3);
        HeurBus bus;
        // Budget the FJ lanes only when the engine is enabled -- the cap
        // computation is harmless but used nowhere without it (Appendix A
        // residue: it used to run unconditionally).
        const Real fj_cap = r_.heur_.fj_enabled_ ? fj_time_cap(data_out) : Real(0);        std::vector<HeurCandidate> cands;

        // The root DUAL bound published with this call is valid whenever
        // it fires -- at kFirstRootLp it is the plain root LP bound (cuts
        // may still lift it, but can never invalidate it).  So a heuristic
        // point that attains it is already optimal: the tree closes at
        // node 0 and every further root heuristic is pure wall clock.
        // Measured on ex9_0_100:
        // greedy-root hits the root bound 81 at 15s, after which PADM
        // spends 58s and rounding 5s producing nothing.
        //
        // The bar is the solver's OWN gap tolerance, so this only skips
        // work the solver was going to declare finished anyway; it never
        // decides optimality itself (the tree still proves it) and never
        // suppresses a heuristic that could still improve the incumbent.
        r_.heur_.root_dual_bound_ = data_out->mip_dual_bound;
        Real opt_gap_tol = Real(1e-4);
        r_.model_.getOptionValue("mip_rel_gap", opt_gap_tol);
        //
        // The candidate has to be one the solver will actually TAKE, not
        // merely one that reports a good objective.  Attaining the bound
        // is checked first because it is free; the point is then put to
        // the MIP side's own acceptance gate (try_candidate ->
        // trySolution), which both answers the question and arms the
        // point.  Skipping the remaining heuristics for a candidate that
        // is afterwards discarded abandons the search for nothing --
        // observed on atlanta-ip_0_100, where "root bound attained" was
        // printed immediately before the rejection warning for that very
        // point.  With no certifier installed the verdict is unavailable
        // and the short-circuit simply does not fire.
        const auto heur_proves_optimal = [&]() {
          if (!(std::fabs(r_.heur_.root_dual_bound_) < Real(1e30)))
            return false;   // no usable bound: never short-circuit
          for (HeurCandidate& c : cands)
            if (c.found && candidate_integral(c)
                && c.obj - r_.heur_.root_dual_bound_
                     <= opt_gap_tol * std::max(Real(1), std::fabs(c.obj))
                && try_candidate(c, data_in))
              return true;
          return false;
        };
        // HBS_ROOT_OVERLAY (default off): the MIP side ran the lambda
        // overlay on the root LP point before this callback, and the tree
        // may already hold an incumbent at the root bound -- then the whole
        // portfolio is pure cost (the tree closes at the root).
        static const bool root_overlay =
          ::highs::bilevel::util::hbs_env_on("HBS_ROOT_OVERLAY", false);
        bool stopped_at_bound = root_overlay
          && at_root_bound(double(data_out->mip_primal_bound));
        if (stopped_at_bound)
          std::fprintf(stderr, "[root-stack] skip-at-bound incumbent=%.10g "
                       "bound=%.10g: root portfolio skipped\n",
                       double(data_out->mip_primal_bound),
                       double(r_.heur_.root_dual_bound_));

        // The SOFT budget for the whole consecutive chain (see
        // r_.heur_pool_size).  A fraction of the user's time limit, not a
        // multiple of the root work: the budget exists to protect the TREE,
        // and how hard the root LP was says nothing about how much of the
        // limit the tree needs.
        r_.heur_.heur_spent_ = Real(0);
        r_.heur_.heur_pool_ = r_.heur_.heur_pool_size(data_out);

        // --- the between-engine stop --------------------------------------
        // Checked BETWEEN engines, never inside one.  Truncating an engine
        // mid-run is what makes a budget waste work (a half-finished follower
        // LP yields nothing at all), so the chain either lets an engine
        // finish or does not start it.
        //
        // The old check was `heur_pool_left() <= 0` with NO point condition,
        // which is the wrong half: it quit the chain empty-handed exactly
        // where the remaining engines were the only thing that could still
        // produce a primal.  The condition is a CONJUNCTION -- over budget
        // AND holding a point.
        //
        // ...but "holding a point" was EXISTENCE-aware and not QUALITY-aware,
        // and that is the other wrong half.  MEASURED on neos-933966_50_50:
        // greedy's completion produced a point whose relative gap to the root
        // dual bound was 99.93%, and on the strength of that the chain both
        // latched its stop and denied PADM the "no point yet" cap override --
        // padm-alt fell from 25.45 s (finding 12320) to 3.37 s (finding
        // nothing) and the 99.93%-gap point shipped.  A point that bad is not
        // a reason to stop searching; it is barely better than no point.
        //
        // So the predicate is "holding a point GOOD ENOUGH to stop on":
        //
        //     gap = (best - root_dual_bound) / max(1, |best|)
        //
        // with `best` the smallest objective in hand (the tree's incumbent
        // and every found candidate; the KKT MIP is a minimisation, which is
        // the same sense inject_best sorts in) and the bound the root dual
        // bound this callback published.  Denominator `max(1, |best|)` --
        // absolute below 1, relative above -- matches heur_proves_optimal
        // just above, guards `best == 0`, and errs toward the OLD answer
        // (a smaller gap is more likely to count as good enough).
        //
        // Two cases cannot be judged and therefore keep the old answer,
        // "good enough": no usable root dual bound, and the knob turned off.
        // `best` itself is never inf here -- the existence test comes first.
        // HBS_HEUR_SKIP_GAP < 0 restores the existence-only predicate.
        Real skip_gap = Real(0.50);
        if (const char* g = std::getenv("HBS_HEUR_SKIP_GAP"))
          skip_gap = Real(std::atof(g));
        const auto best_point_obj = [&]() {
          Real best = Real(1e300);
          if (std::fabs(data_out->mip_primal_bound) < Real(1e30))
            best = Real(data_out->mip_primal_bound);  // the tree's incumbent
          for (const HeurCandidate& c : cands)
            if (c.found && c.obj < best)
              best = c.obj;
          return best;
        };
        const auto have_point = [&]() {
          const Real best = best_point_obj();
          if (!(std::fabs(best) < Real(1e30)))
            return false;                 // no point at all
          if (skip_gap < Real(0))
            return true;                  // knob off: existence-only
          if (!(std::fabs(r_.heur_.root_dual_bound_) < Real(1e30)))
            return true;                  // no bound: quality unjudgeable
          const Real gap = (best - r_.heur_.root_dual_bound_)
            / std::max(Real(1), std::fabs(best));
          return gap <= skip_gap;
        };
        // Is this candidate worth SEEDING from?  See the seed sites.
        const auto seed_improves = [&](Real obj) {
          const Real bar = best_point_obj();
          return obj < bar - Real(1e-6) * std::max(Real(1), std::fabs(bar));
        };
        bool chain_stop = false;
        bool dvs_lane_ran = false;   // HBS_DVS_LANE ran this pass
        // The one stop that does NOT wait for a point: the user's wall
        // deadline.  data_out->running_time is the reading at callback ENTRY
        // and the chain can run for minutes after that, so the live wall has
        // to be reconstructed here.
        //
        // Every engine cap goes through heur_budget, which FLOORS at 1 s --
        // so with the time already gone each remaining engine still starts,
        // with a 1 s allowance it cannot honour.  MEASURED on
        // neos-5049753-cuanza_0_100 (-t 300, 642674 columns, no point exists
        // at any budget): the completion runs to the deadline, padm-root then
        // starts on a 1 s wall cap and takes 17.89 s inside one block LP,
        // and the solve reports 318.65 s.  Not starting an engine whose whole
        // allowance is already spent is not truncation -- it is the same
        // between-engine decision, made against the deadline instead of
        // against the soft pool.  HBS_HEUR_WALL_STOP=0 opts out.
        // Forwards to the ONE definition (r_.wall_left, anchored at
        // note_callback_entry).  This used to be the only live wall read in
        // the chain; the other three sites read the stale snapshot.
        const auto wall_left_now = [&]() { return r_.heur_.wall_left(data_out); };
        const auto chain_budget_check = [&]() {
          if (chain_stop)
            return true;
          if (wall_left_now() <= Real(0)
              && ::highs::bilevel::util::hbs_env_on("HBS_HEUR_WALL_STOP",
                                                    true))
            {
              chain_stop = true;   // the time is up; a point cannot buy more
              return true;
            }
          // Attribution mode (HBS_HEUR_ALL): the WALL still stops the chain
          // -- that branch is above and deliberately ahead of this one --
          // but the soft pool no longer does, so every engine below runs and
          // HBS_HEUR_ATTR can say what each of them was worth.
          if (r_.heur_.heur_all_)
            return false;
          if (!(r_.heur_.heur_pool_ > Real(0)))
            return false;                      // no pool: no stop
          if (r_.heur_.heur_spent_ < r_.heur_.heur_pool_)
            return false;                      // still inside the budget
          if (!have_point())
            return false;                      // a point outranks the budget
          chain_stop = true;
          return true;
        };
        {
          // silence native PADM solver output; each heuristic records its
          // result, and one aggregated table is printed below.
          CoutSilencer silence;
          std::future<bool> gfut;
          std::future<HeurCandidate> fjfut;
          r_.heur_.greedy_cancel_.store(false);
          if (greedy_lane && parallel)
            gfut = std::async(std::launch::async,
                              [this, data_out]
                              { return greedy_compute_root(data_out); });
          if (fj_par)
            {
              bus.helpers_.fetch_add(1);
              fjfut = std::async(std::launch::async,
                [this, data_out, &bus, fj_cap]
                {
                  HeurCandidate c;
                  try { c = fj_root_bus(data_out, &bus, fj_cap); }
                  catch (const std::exception&) {}
                  bus.helpers_.fetch_sub(1);
                  return c;
                });
            }

          // Greedy first: complete the root LP leader point to the
          // follower's rational response BEFORE PADM starts, so PADM
          // opens warm-started at a bilevel feasible point with its
          // objective already cut off, instead of cold at the LP vertex.
          //
          // ...unless the coupling gate says otherwise.  On a coupling-heavy
          // model an arbitrary completion probably cannot satisfy the
          // upper-level rows, and a weak point taken FIRST costs PADM both
          // the opening slot and the "no point exists yet" cap override
          // below -- so there PADM opens and greedy runs after it
          // (see the coupling gate in
          // kkt_reformulation.hpp for the two measured instances).  The two
          // engines are the same in either order; only the order changes.
          r_.heur_.have_greedy_seed_ = false;
          // Pool state at the start of the SEED-DEPENDENT block, so a
          // second seed pass (below) can be handed exactly the budget
          // the first one saw instead of the first one's leftovers --
          // otherwise the alternate pass's budget would depend on how
          // long the primary happened to take.
          const Real heur_spent_before_seed_pass = r_.heur_.heur_spent_;

          const bool round_budgeted =
            ::highs::bilevel::util::hbs_env_on("HBS_HEUR_ROUND_BUDGETED",
                                               false);
          // Polish the greedy candidate we just produced, before PADM sees
          // it.  One call per candidate, at the point of production.
          // GUARD BLOCK.  This wrapper replaced `run_polish`, and the first
          // version of it inherited only two of that lambda's SIX
          // responsibilities -- call the polish, push the result -- silently
          // dropping four that each had a comment saying why they were there.
          // All four were live at the defaults:
          //
          //   HBS_ROUND=0 stopped disabling the root polish entirely (a
          //     shipped, documented configuration, set by the six ctg-paper-*
          //     all-heuristics-off baselines, which were then running a
          //     polish LP per greedy candidate);
          //   stopped_at_bound stopped suppressing it, so a candidate already
          //     sitting ON the root bound -- ex9_0_100's 81, greedy's own win
          //     case -- got a full-cap polish it cannot improve;
          //   chain_budget_check() was never called, so HBS_HEUR_ROUND_BUDGETED
          //     lost its suppression arm while its row still documented one;
          //   and the cost accrual moved under `if (pol.found)`, so a polish
          //     that burned its whole cap and found NOTHING charged zero --
          //     the budget instrument going blind to exactly the spend it
          //     exists to catch.
          //
          // The producer test uses HeurCandidate::Producer, not the display
          // tag.  That is what the enum is for, and it keeps the four call
          // sites from having to agree on a string.
          const auto polish_and_push = [&](HeurCandidate&& c,
                                           const char* tag)
          {
            // PUSH FIRST.  Every predicate below reads `cands`, and the
            // candidate being judged has to be IN it.
            //
            // The previous version tested before pushing and hoisted
            // `stopped_at_bound = heur_proves_optimal()` above the call to
            // keep the flag fresh.  Fresh it was; meaningful it was not --
            // heur_proves_optimal() iterates `cands`, which on the primary
            // pass is EMPTY at that point, so the call returned false
            // unconditionally and the !stopped_at_bound term was dead on the
            // pass it was added for.  Measured on ex9_0_100, the instance the
            // guard names: greedy-root produced 81 = the root bound, and the
            // polish still ran 5.12 s on it -- more than twice greedy's own
            // 2.40 s -- before "(root bound 81 attained)" printed.
            //
            // The lesson is not about ordering.  Placing a guard by POSITION
            // ("before the reader") answers a control-flow question; what
            // matters is whether the STATE it reads is populated.  Moving it
            // earlier made it strictly more likely to be wrong, because
            // `cands` is emptiest at the start.
            const bool is_greedy =
              c.found && c.producer == HeurCandidate::Producer::kGreedy;
            cands.push_back(std::move(c));
            if (!r_.heur_.rounding_enabled_ || !is_greedy)
              return;
            // Now that the candidate is in `cands`, both predicates mean
            // something.  Nothing to free once it already sits on the root
            // bound.
            stopped_at_bound = stopped_at_bound || heur_proves_optimal();
            if (stopped_at_bound)
              return;
            if (round_budgeted)
              {
                chain_budget_check();
                if (chain_stop)
                  return;
              }
            HeurCandidate pol =
              polish_candidate(cands.back(), cands, data_out, tag);
            // Charged whether or not it FOUND anything: a polish that spends
            // its cap and returns nothing is precisely the spend worth
            // charging.
            if (round_budgeted)
              r_.heur_.charge_heur_spent(pol.secs);
            if (pol.found)
              {
                cands.push_back(std::move(pol));
                stopped_at_bound = stopped_at_bound || heur_proves_optimal();
              }
          };

          const auto run_greedy_completion = [&]()
          {
            if (!(r_.heur_.greedy_first_ && r_.heur_.greedy_enabled_))
              return;
            r_.heur_.greedy_cancel_.store(false);
            // own thread: an aux solve on the engine thread hits the
            // thread-local scheduler mismatch (see polish_candidate)
            auto sfut = std::async(std::launch::async,
              [this, data_out]
              { return greedy_compute_root(data_out); });
            bool gfound = false;
            try { gfound = sfut.get(); }
            catch (const std::exception&) { gfound = false; }
            HeurCandidate gc = greedy_candidate(gfound);
            // `found` means A POINT WAS PRODUCED (B9), so it can be a
            // DOMINATED point.  Right for attribution and right for
            // round-cand -- a dominated point is exactly what the polish
            // turns into a winning one -- but the SEED has three consumers
            // that must not take a worse point than what is in hand: PADM's
            // objective cut (add_or_update_objective_cut REPLACES the rhs, so
            // a dominated seed LOOSENS it between padm-root and padm-alt),
            // the shared-bus publish, and warmstart_1st.
            //
            // The bar is best_point_obj(), NOT data_out->mip_primal_bound.
            // At the root pass the MIP bound is inf, so a bar built from it
            // degenerates to "any real objective passes" -- a guard in name
            // only, which is exactly what the first attempt at this shipped.
            // best_point_obj() takes the min over the MIP incumbent AND every
            // candidate already in `cands`, and this candidate has not been
            // pushed yet, so it reads as "best in hand, excluding me".
            if (gc.found && seed_improves(gc.obj))
              {
                r_.heur_.have_greedy_seed_   = true;
                r_.heur_.greedy_seed_obj_    = gc.obj;
                r_.heur_.greedy_seed_xy_     = gc.xy;
                r_.heur_.greedy_seed_duals_  = gc.duals;
              }
            polish_and_push(std::move(gc), "[round-cand]");
          };

          // HBS_PADM_NOPOINT_CAP (seconds, default off): caps the "no point
          // exists yet" override below IN TOTAL over padm-root + padm-alt, so
          // a PADM that finds nothing leaves budget for the DVS fallback at
          // the end of root instead of taking all of the remaining effort.
          static const double padm_nopoint_cap = [] {
            const char* v = std::getenv("HBS_PADM_NOPOINT_CAP");
            return v ? std::atof(v) : -1.0;
          }();
          Real padm_nopoint_spent = Real(0);
          const auto padm_min_cap = [&]() {
            if (have_point())
              return Real(0);
            Real m = r_.heur_.bnb_time_left(data_out);
            if (padm_nopoint_cap >= 0.0)
              m = std::min(m, std::max(Real(0), Real(padm_nopoint_cap)
                                                  - padm_nopoint_spent));
            return m;
          };
          const auto padm_charge_nopoint = [&](const HeurCandidate& pc,
                                               bool had_point) {
            // budget units: deterministic PADM work under
            // HBS_DETERMINISTIC, so the cap does not depend on load
            if (!had_point)
              padm_nopoint_spent += pc.effort;
          };
          const auto run_padm_primary = [&]()
          {
            if (r_.heur_.padm_opts_.mode == 0 || stopped_at_bound || chain_stop)
              return;
            // PADM runs UNCONDITIONALLY when the chain reaches it.  With no
            // point in hand it is also handed the whole remaining effort
            // rather than the pool leftovers -- the completions may have
            // spent the pool, but a run floored at 1 s is not an attempt.
            const bool had_point = have_point();
            HeurCandidate pc = padm_run_root(
              data_out, &bus, fj_par ? fj_cap : Real(0),
              (greedy_lane && parallel ? 1 : 0) + (fj_par ? 1 : 0),
              padm_min_cap());
            padm_charge_nopoint(pc, had_point);
            cands.push_back(std::move(pc));
          };

          // HBS_DVS_LANE=1 (default 0): root-LP DVS as a regular lane AHEAD
          // of PADM, with the short cap (HBS_DVS_LANE_TIME, default
          // HBS_DVS_TIME = 1 s, no start presolve), only where the completion
          // does not open the chain (coupling-heavy models, coupling > 0.10,
          // or greedy-first off) -- there PADM is otherwise the only
          // producer.  The lane is INDEPENDENT: its point neither cuts nor
          // seeds PADM, it competes in inject_best (and, as a point in hand,
          // shrinks PADM's no-point cap via have_point()).  Measured and
          // dropped (branch pa-stack): the lane point as PADM's objective cut
          // lost xuLarge600-7 (the cut moves padm-alt out of its -139.00
          // basin); the lane on every model (after the completion) added
          // 2AP05-15/-22 for +15 s lane time over rest60.
          static const bool dvs_lane =
            ::highs::bilevel::util::hbs_env_on("HBS_DVS_LANE", false);
          static const double dvs_lane_time = [] {
            if (const char* v = std::getenv("HBS_DVS_LANE_TIME"))
              return std::atof(v);
            if (const char* v = std::getenv("HBS_DVS_TIME"))
              return std::atof(v);
            return 1.0;
          }();
          const bool completion_opens =
            r_.heur_.greedy_first_ && r_.heur_.greedy_enabled_;
          // Skip the lane when the root LP itself was expensive
          // (HBS_DVS_LANE_ROOTLP, default 4; <= 0 = off): the lane's cold
          // start LP costs about as much as the root LP, so a root LP of
          // more than factor x the lane cap (in effort seconds: its simplex
          // ticks at the calibrated rate) cannot fit the lane's cap -- the
          // lane only burns its cap (and overruns it: ex9_50_50, root LP
          // 14.8 s, lane 4.9 s against 1 s) and arms the early fallback.
          static const double lane_rootlp_max = [] {
            const char* v = std::getenv("HBS_DVS_LANE_ROOTLP");
            return v ? std::atof(v) : 4.0;
          }();
          const auto run_dvs_lane = [&]()
          {
            if (!dvs_lane || completion_opens || stopped_at_bound || chain_stop)
              return;
            // Early exit: the tree's incumbent, or a candidate the MIP side
            // ACCEPTS (heur_proves_optimal puts it through try_candidate --
            // a point merely reporting a good objective may still be
            // rejected), is within the solver's gap of the root bound.
            if (at_root_bound(double(data_out->mip_primal_bound))
                || heur_proves_optimal())
              {
                std::fprintf(stderr, "[dvs-lane] result=skip-at-bound "
                             "best=%.10g time=0.000\n",
                             double(best_point_obj()));
                stopped_at_bound = true;
                return;
              }
            // HBS_DVS_EARLY_FALLBACK (default 0, needs HBS_DVS_FALLBACK): the
            // lane found nothing because its cold start ran out of its short
            // cap (no presolve: satellites2-40 spends the whole 1 s in the
            // start LPs) and no point is in hand -> run the fallback
            // configuration NOW, ahead of PADM's no-point override, instead
            // of at the end of root.
            static const bool early_fb =
              ::highs::bilevel::util::hbs_env_on("HBS_DVS_EARLY_FALLBACK", false)
              && ::highs::bilevel::util::hbs_env_on("HBS_DVS_FALLBACK", false);
            const double root_eff =
              double(data_out->synthetic_ticks) / double(det_ticks_per_sec());
            const bool skip_rootlp = lane_rootlp_max > 0.0
              && root_eff > lane_rootlp_max * dvs_lane_time;
            const std::size_t n0 = cands.size();
            if (skip_rootlp)
              {
                // the cold start cannot fit the lane's cap: with no point in
                // hand go straight to the early fallback (satellites2-40:
                // root LP 7.8 s, the lane burnt 1.1 s in its start LPs
                // before the fallback found the optimum)
                std::fprintf(stderr, "[dvs-lane] result=skip-rootlp "
                             "root_eff=%.3f cap=%.1f time=0.000\n",
                             root_eff, dvs_lane_time);
                if (!early_fb)
                  return;
              }
            else
              {
                dvs_lane_ran = true;
                dvs_rootlp(cands, data_out, dvs_lane_time, 0, 0, "dvs-lane");
              }
            if (early_fb && (cands.size() == n0 || !cands.back().found)
                && !have_point() && !r_.heur_.dvs_fallback_done_
                && (skip_rootlp || r_.heur_.dvs_))
              {
                const char* res =
                  skip_rootlp ? "skip-rootlp" : r_.heur_.dvs_->stats().result;
                // the COLD START ran out (a start or gap LP hit the cap);
                // not a feasibility walk that spent the cap on a gap
                // plateau (time-nofeas: mine-90-10_50_50 is bilevel
                // infeasible and would burn the whole fallback cap)
                if (skip_rootlp || std::strcmp(res, "gap-lp-fail") == 0
                    || std::strcmp(res, "dual-start-fail") == 0)
                  {
                    r_.heur_.dvs_fallback_done_ = true;
                    dvs_rootlp(cands, data_out, dvs_fallback_cap(),
                      ::highs::bilevel::util::hbs_env_on("HBS_DVS_FALLBACK_PRESOLVE", true),
                      ::highs::bilevel::util::hbs_env_on("HBS_DVS_FALLBACK_IPM", true),
                      "dvs-fallback");
                  }
              }
            stopped_at_bound = stopped_at_bound || heur_proves_optimal();
          };

          // ORDER: completion, then PADM.  There is no longer a second
          // order to choose between -- the coupling gate disables greedy
          // entirely above its threshold, so a greedy that RUNS is always a
          // greedy below the threshold, and the PADM-first arm was
          // unreachable at any default.  See the gate in
          // kkt_reformulation.hpp.
          // The polish is the only chain member that can sit OUTSIDE the soft
          // budget.  It is an IMPROVER -- it can only match or beat the
          // candidate it polishes -- so suppressing it is the hardest half
          // of a blanket stop to justify, and the knob ships OFF.
          // (This comment previously described the lane as sitting AFTER the
          // final chain_budget_check(); the polish now runs FIRST, ahead of
          // PADM.)
          // POLISH SITS WITH GREEDY, AHEAD OF PADM.
          //
          // round-cand only ever improves greedy points (331 of 461; 0 of
          // 384 PADM candidates, ever -- PADM's primal block already
          // optimises the leader objective over its own pattern), so its
          // natural place is next to its only producer rather than at the
          // end of the chain.
          //
          // Running it here, not after PADM, is a DELIBERATE behaviour
          // change and not merely a tidy-up: the polished point is now what
          // PADM sees.  Two consequences, both wanted:
          //   * PADM runs in objective-cut improvement mode, so a better
          //     incumbent is a tighter cut.  On 33 of 130 instances the
          //     polished greedy point already beats padm-root outright.
          //   * a polished point has a SMALLER gap to the root dual bound,
          //     so have_point() is likelier to hold, and min_cap then hands
          //     PADM the pool LEFTOVERS instead of the whole remaining
          //     budget.  Intended: if greedy + polish is already good enough,
          //     PADM gets less effort.  Greedy only runs at coupling <= 0.10,
          //     so this cannot fire on the coupling-heavy models where PADM is
          //     the only producer.
          //
          //     PRECISELY, because the loose phrasing is misleading: PADM is
          //     never SKIPPED by have_point().  run_padm_primary returns early
          //     only on stopped_at_bound || chain_stop, and chain_stop needs
          //     heur_spent_ >= heur_pool_ AND have_point() -- while the polish
          //     does not charge heur_spent_ at the default (round_budgeted is
          //     off).  So the polish can flip have_point() without ever
          //     contributing to the over-budget half: its only reachable
          //     effect is to SHRINK PADM's cap via min_cap, never to stop the
          //     chain.
          run_greedy_completion();
          stopped_at_bound = stopped_at_bound || heur_proves_optimal();
          // FIRST between-engine check: the completion (and its polish) are
          // through.  Over budget with a point -> the chain is done and the
          // tree gets the rest.  Over budget with nothing -> PADM still runs.
          chain_budget_check();
          run_dvs_lane();
          // The lane sits between the check above and PADM, so re-take the
          // WALL half of it (only): PADM must not start once the lane has
          // spent the -t deadline.  The pool half is deliberately not
          // re-evaluated here -- a lane point must not newly stop PADM.
          if (dvs_lane_ran && !chain_stop && wall_left_now() <= Real(0)
              && ::highs::bilevel::util::hbs_env_on("HBS_HEUR_WALL_STOP", true))
            chain_stop = true;
          run_padm_primary();
          // SECOND between-engine check: PADM is through.
          chain_budget_check();

          // ---- Alternate root seed, keep-best (HBS_SD_DUAL_SEED) ----
          // The SD root aggregation appends dense rows BEFORE the root,
          // which moves the root LP to a different vertex of a lifted
          // relaxation.  greedy's completion and the PADM warm start
          // both read that vertex, and the displacement costs the root
          // incumbent on whole families (interKP: padm-root = the
          // optimum on 21 of 23 with the old static z-block, 1-28%
          // above it with the aggregated rows).  When the publisher
          // supplies a second, SD-free root point, re-run the two
          // SEED-DEPENDENT producers -- greedy completion and PADM --
          // from it too and let inject_best keep the better OBJECTIVE
          // (it already sorts every candidate on c.obj and puts the
          // winner through the MIP's own acceptance gate, so the
          // choice is on the real objective, never a proxy).
          //
          // Everything here is additive: with no alternate point the
          // block does not execute and behaviour is bit-identical.
          // Determinism: both passes are tick-budgeted, the alternate
          // pass is handed the primary's starting pool state, and the
          // winner is decided by objective, not by which finished
          // first.
          const bool have_alt_seed =
            !data_out->mip_solution_alt.empty()
            && data_out->mip_solution_alt.size()
                 == data_out->mip_solution.size()
            && ::highs::bilevel::util::hbs_env_on("HBS_SD_DUAL_SEED",
                                                  true);
          if (have_alt_seed && !stopped_at_bound && !chain_stop
              && !(stopped_at_bound = heur_proves_optimal()))
            {
              HighsCallbackOutput alt = *data_out;
              alt.mip_solution = data_out->mip_solution_alt;
              alt.mip_solution_alt.clear();
              const Real spent_primary = r_.heur_.heur_spent_;
              r_.heur_.heur_spent_ = heur_spent_before_seed_pass;
              // Save the primary pass's greedy seed: every consumer
              // downstream (fj_padm_ladder, node PADM) must keep seeing
              // it, so the alternate pass only borrows the slot.
              const bool  save_have = r_.heur_.have_greedy_seed_;
              const Real  save_obj  = r_.heur_.greedy_seed_obj_;
              RealVector  save_xy   = r_.heur_.greedy_seed_xy_;
              RealVector  save_du   = r_.heur_.greedy_seed_duals_;
              r_.heur_.have_greedy_seed_ = false;
              // Same order decision as the primary pass, for the same
              // reason: the alternate pass is the primary pass on a second
              // root point, and it is where the 933966 loss was actually
              // measured (padm-alt 25.45 s -> 3.37 s once greedy had gone
              // first and drawn the pool down).
              const auto run_greedy_alt = [&]()
              {
                if (!(r_.heur_.greedy_first_ && r_.heur_.greedy_enabled_))
                  return;
                r_.heur_.greedy_cancel_.store(false);
                auto afut = std::async(std::launch::async,
                  [this, &alt]
                  { return greedy_compute_root(&alt); });
                bool afound = false;
                try { afound = afut.get(); }
                catch (const std::exception&) { afound = false; }
                HeurCandidate ac = greedy_candidate(
                  afound, "[greedy-alt]", "greedy-alt");
                // Same bar as the primary pass.  THIS is the site where the
                // dominated-seed defect was measured -- interKP-100-100-2-1,
                // greedy-alt 578.3797 against 539.1208 in hand, loosening
                // PADM's cut from 562.64 to 578.32 -- and the first fix
                // patched only the primary pass.
                if (ac.found && seed_improves(ac.obj))
                  {
                    r_.heur_.have_greedy_seed_  = true;
                    r_.heur_.greedy_seed_obj_   = ac.obj;
                    r_.heur_.greedy_seed_xy_    = ac.xy;
                    r_.heur_.greedy_seed_duals_ = ac.duals;
                  }
                polish_and_push(std::move(ac), "[round-cand-alt]");
              };
              const auto run_padm_alt = [&]()
              {
                // The polish runs between greedy-alt and here and can set
                // stopped_at_bound (its point may attain the root bound), so
                // this twin needs the same guard run_padm_primary has.
                if (r_.heur_.padm_opts_.mode == 0 || stopped_at_bound || chain_stop)
                  return;
                const bool had_point = have_point();
                HeurCandidate ap = padm_run_root(
                  &alt, &bus, fj_par ? fj_cap : Real(0),
                  (greedy_lane && parallel ? 1 : 0) + (fj_par ? 1 : 0),
                  padm_min_cap(),
                  "[padm-alt]", "padm-alt");
                padm_charge_nopoint(ap, had_point);
                cands.push_back(std::move(ap));
              };
              // Same order as the primary pass, for the same reason --
              // including the polish, which belongs with greedy on this
              // seed too.
              run_greedy_alt();
              run_padm_alt();
              r_.heur_.have_greedy_seed_  = save_have;
              r_.heur_.greedy_seed_obj_   = save_obj;
              r_.heur_.greedy_seed_xy_    = std::move(save_xy);
              r_.heur_.greedy_seed_duals_ = std::move(save_du);
              // Charge BOTH passes to the pool (the alternate pass ran
              // on a rewound counter only so that its budget matched).
              r_.heur_.heur_spent_ =
                spent_primary
                + (r_.heur_.heur_spent_ - heur_spent_before_seed_pass);
            }

          chain_budget_check();

          if (greedy_lane)
            {
              bool gfound = false;
              if (parallel)
                {
                  // Greedy overlaps PADM for free; cap its TOTAL wall at
                  // a small multiple of PADM's runtime, then cancel
                  // (cancel is safe: greedy yields valid intermediate
                  // points, so it returns a less-refined feasible point,
                  // never junk).  total = max(HBS_GREEDY_MIN_SECS=2,
                  // HBS_GREEDY_PADM_MULT=1.5 * padm_secs); grace =
                  // total - padm_secs.  The engine's internal cap remains
                  // a hard backstop.  (motivation: docs/heuristics.md)
                  Real mult = Real(1.5), floor_s = Real(2);
                  if (const char* p = std::getenv("HBS_GREEDY_PADM_MULT"))
                    mult = Real(std::atof(p));
                  if (const char* p = std::getenv("HBS_GREEDY_MIN_SECS"))
                    floor_s = Real(std::atof(p));
                  Real padm_secs = Real(0);
                  for (const auto& r : r_.heur_.heur_results_)
                    if (r.name == "padm-root") padm_secs = r.secs;
                  const Real total = std::max(floor_s, mult * padm_secs);
                  const Real grace = std::max(Real(0), total - padm_secs);
                  if (gfut.wait_for(std::chrono::duration<double>(
                          double(grace))) != std::future_status::ready)
                    r_.heur_.greedy_cancel_.store(true);
                  try { gfound = gfut.get(); }
                  catch (const std::exception&) { gfound = false; }
                }
              else
                {
                  // sequential still needs a fresh thread: an aux solve
                  // on the engine thread hits the thread-local
                  // scheduler mismatch (see polish_candidate)
                  auto sfut = std::async(std::launch::async,
                    [this, data_out]
                    { return greedy_compute_root(data_out); });
                  try { gfound = sfut.get(); }
                  catch (const std::exception&) { gfound = false; }
                }
              polish_and_push(greedy_candidate(gfound),
                              "[round-cand-lane]");
            }

          stopped_at_bound = stopped_at_bound || heur_proves_optimal();

          if (fj_par)
            {
              HeurCandidate fc;
              try { fc = fjfut.get(); }
              catch (const std::exception&) {}
              r_.heur_.record_heur_result(
                {"fj-root", fc.found, fc.found ? fc.obj : Real(0),
                 fc.secs});
              cands.push_back(std::move(fc));

              // greedy filler at j == 2: FJ outranked it off its lane,
              // but an early FJ exit leaves budget -- spend a short
              // grace on greedy's completion, cancellable as usual
              if (r_.heur_.greedy_enabled_ && !greedy_lane &&
                  !r_.heur_.greedy_first_)  // greedy-first already ran it
                {
                  r_.heur_.greedy_cancel_.store(false);
                  auto sfut = std::async(std::launch::async,
                    [this, data_out]
                    { return greedy_compute_root(data_out); });
                  Real floor_s = Real(2);
                  if (const char* p = std::getenv("HBS_GREEDY_MIN_SECS"))
                    floor_s = Real(std::atof(p));
                  if (sfut.wait_for(std::chrono::duration<double>(
                          double(floor_s))) != std::future_status::ready)
                    r_.heur_.greedy_cancel_.store(true);
                  bool gfound = false;
                  try { gfound = sfut.get(); }
                  catch (const std::exception&) {}
                  polish_and_push(greedy_candidate(gfound),
                                  "[round-cand-lane]");
                }
            }
          else if (r_.heur_.fj_enabled_ && r_.heur_.padm_opts_.threads >= 2
                   && !(stopped_at_bound || heur_proves_optimal()))
            {
              // Root FJ is DISABLED at j == 1 (serial FJ after PADM
              // rarely beats it; node bursts cover hard instances).
              // This sequential fallback fires only when the parallel
              // lane was explicitly turned off (HBS_FJ_PAR=0) while
              // still threaded.  FJ is seeded at the best candidate with
              // the objective-cutoff row armed; unseeded it hunts from
              // the root LP point.  (rationale: docs/heuristics.md)
              HeurCandidate fc = fj_root(cands, data_out);
              // option B, restructured: an fj-root HIT proves the
              // basin has more to give -- alternate PADM re-solves
              // and further bursts from it.  A dry fj-root is the
              // pre-B behavior bit-for-bit (no burst tax).
              if (fc.found)
                fj_padm_ladder(fc, data_out, &bus);
              cands.push_back(std::move(fc));
            }

          stopped_at_bound = stopped_at_bound || heur_proves_optimal();
        }
        static const bool dvs_rootlp_tail =
          ::highs::bilevel::util::hbs_env_on("HBS_DVS_ROOTLP", false);
        if (!stopped_at_bound && dvs_rootlp_tail && !dvs_lane_ran)
          dvs_rootlp(cands, data_out);
        // HBS_DVS: last engine, on the best candidate the chain produced.
        if (!stopped_at_bound)
          dvs_root(cands, data_out);
        r_.heur_.last_pass_found_ = false;
        for (const HeurCandidate& c : cands)
          r_.heur_.last_pass_found_ = r_.heur_.last_pass_found_ || c.found;
        live_row.stop();
        inject_best(cands, data_in, entry_primal_bound);
        print_heuristics_table();
        // Per-engine attribution (HBS_HEUR_ATTR), after the injection so
        // the two channels agree about who won.  heur_results_ was cleared
        // at the top of this pass, so the whole vector is this pass's.
        emit_attribution("root", entry_primal_bound, 0);
        if (stopped_at_bound)
          std::cout << "  (root bound " << r_.heur_.root_dual_bound_
                    << " attained: remaining root heuristics skipped)\n";
        else if (chain_stop)
          std::cout << "  (heuristic budget " << r_.heur_.heur_pool_
                    << "s spent (" << r_.heur_.heur_spent_ << "s), wall left "
                    << wall_left_now() << "s: chain stopped)\n";
        // Tell the MIP display we wrote a log block, so it re-prints the
        // tree-table header afterwards (section break) -- see
        // queryExternalSolution. Only when the table actually printed.
        data_in->user_printed_log = !r_.heur_.heur_results_.empty();
      }

      // Budget denomination of a DVS call.  Under HBS_DETERMINISTIC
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
        P.wall_cap = double(std::max(Real(0.05), r_.heur_.wall_left(data_out)));
        // Hard wall safety clamp relative to the cap (HBS_HEUR_WALL_FACTOR,
        // default 5; <= 0 = off): the work model underestimates huge cold
        // LP solves / presolve / IPM starts (ex9_50_50: a 1 s lane took
        // 4.9 s, a 30 s fallback 33.8 s), so a call may not exceed
        // max(1, factor x cap) + 0.05 s of wall (the floor keeps a cap that
        // heur_budget shrank from turning the clamp into a load-dependent
        // stop).  Only a safety net: within it the walk stays deterministic.
        static const double wall_factor = [] {
          const char* v = std::getenv("HBS_HEUR_WALL_FACTOR");
          return v ? std::atof(v) : 5.0;
        }();
        if (wall_factor > 0.0)
          P.wall_cap = std::min(P.wall_cap,
                                std::max(1.0, wall_factor * P.time_cap) + 0.05);
        P.stop_gap = opt_gap_tol();
      }

      double
      KktHeuristics::opt_gap_tol() const
      {
        Real tol = Real(1e-4);
        r_.model_.getOptionValue("mip_rel_gap", tol);
        return double(tol);
      }

      bool
      KktHeuristics::at_root_bound(double obj) const
      {
        const double lb = double(r_.heur_.root_dual_bound_);
        if (!(std::fabs(lb) < 1e30) || !(std::fabs(obj) < 1e30))
          return false;
        return obj - lb <= opt_gap_tol() * std::max(1.0, std::fabs(obj));
      }

      // DVS stops once its best point reaches the root dual bound (to 1e-9
      // relative): nothing better exists, the rest of the walk is pure cost.
      double
      KktHeuristics::dvs_stop_obj() const
      {
        if (!(std::fabs(r_.heur_.root_dual_bound_) < Real(1e30)))
          return -1e300;
        return double(r_.heur_.root_dual_bound_);
      }

      void
      KktHeuristics::dvs_root(std::vector<HeurCandidate>& cands,
                              const HighsCallbackOutput* data_out)
      {
        static const bool on =
          ::highs::bilevel::util::hbs_env_on("HBS_DVS", false);
        if (!on || r_.sd_exact_mode())
          return;
        const HeurCandidate* src = nullptr;
        for (const HeurCandidate& c : cands)
          if (c.found && candidate_integral(c) && (!src || c.obj < src->obj))
            src = &c;
        if (!src)
          return;
        // Universal early exit: the source (or the tree's incumbent) is
        // already within the solver's gap of the root bound.
        if (at_root_bound(double(src->obj))
            || at_root_bound(double(data_out->mip_primal_bound)))
          {
            std::fprintf(stderr, "[dvs] src=%s src_obj=%.10g "
                         "result=skip-at-bound time=0.000\n",
                         src->tag, double(src->obj));
            return;
          }
        // The source is the DVS lane's own point and the lane ended by
        // walking out its neighbourhood (dry / stuck / patience): the seeded
        // walk restarts at the same vertex and repeats the lane's walk (0
        // improvements in 41 such calls, 8.5 s, over miss99+rest60).  A lane
        // cut off by its cap or a numerically moved vertex
        // (move-infeasible) is still continued.
        if (std::strcmp(src->tag, "[dvs-lane]") == 0
            && r_.heur_.dvs_lane_walked_out_
            && double(src->obj) == r_.heur_.dvs_lane_best_)
          {
            std::fprintf(stderr, "[dvs] src=%s src_obj=%.10g "
                         "result=skip-lane-walked time=0.000\n",
                         src->tag, double(src->obj));
            return;
          }
        HeurManager::HeurRunning live_mark(r_.heur_, "Dual vertex search");
        const auto t0 = std::chrono::steady_clock::now();
        const RealVector z = src->full.empty()
          ? assemble_kkt_solution(src->xy, src->duals) : src->full;
        DualVertexSearch::Params P;
        P.max_iter = ::highs::bilevel::util::hbs_env_int("HBS_DVS_ITERS", 5000);
        P.max_cand = ::highs::bilevel::util::hbs_env_int("HBS_DVS_CAND", 30);
        P.tabu = ::highs::bilevel::util::hbs_env_int("HBS_DVS_TABU", 300);
        P.deg_max = ::highs::bilevel::util::hbs_env_int("HBS_DVS_DEG", 3);
        P.time_cap = 1.0;
        if (const char* s = std::getenv("HBS_DVS_TIME"))
          P.time_cap = std::atof(s);
        if (const char* s = std::getenv("HBS_DVS_DRY"))
          P.dry_secs = std::atof(s);
        // HBS_DVS_SEEDED_DRY: dry window of the SEEDED walk only (the lane
        // and fallback keep HBS_DVS_DRY).  Over miss99 the last improvement
        // of a seeded walk came <= 0.07 s after its start in 95% of the
        // improving calls (max 0.27 s).
        if (const char* s = std::getenv("HBS_DVS_SEEDED_DRY"))
          P.dry_secs = std::atof(s);
        // heur_budget, NOT bnb_time_left: the latter is the tick budget
        // read against the callback-ENTRY snapshot, so it ignores the wall
        // the chain has already burnt (this runs last, after PADM) and let
        // DVS start with the -t deadline already gone.  Floor 0 = skip.
        P.time_cap = double(r_.heur_.heur_budget(Real(P.time_cap), Real(0),
                                                 data_out));
        if (!(P.time_cap > 0.05))
          return;
        P.stop_obj = dvs_stop_obj();
        dvs_budget_mode(P, data_out);
        const double src_obj = double(src->obj);
        bool ok = false;
        // Never on the engine's thread -- the aux Highs would bind the
        // engine's thread-local scheduler (see polish_candidate).
        auto fut = std::async(std::launch::async, [&] {
          if (!r_.heur_.dvs_)
            r_.heur_.dvs_.reset(new DualVertexSearch(
              r_.model_, int(r_.first_dual_var_idx_),
              int(r_.data_.num_ll_duals())));
          return r_.heur_.dvs_->run(z, src_obj, P);
        });
        try { ok = fut.get(); }
        catch (const std::exception&) { ok = false; }
        HeurCandidate dc;
        dc.tag = "[dvs]";
        if (ok)
          {
            dc.found = true;
            dc.obj = Real(r_.heur_.dvs_->best_obj());
            dc.full = r_.heur_.dvs_->best_full();
            split_kkt_solution(dc.full, dc.xy, dc.duals);
          }
        dc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        if (r_.heur_.dvs_)
          {
            // one line per call with the heuristic's own cost
            const auto& st = r_.heur_.dvs_->stats();
            std::fprintf(stderr,
                    "[dvs] src=%s src_obj=%.10g start=%.10g best=%.10g "
                    "result=%s iters=%d moves=%d improving=%d lps=%d "
                    "lp_iters=%lld ftran=%d t_best=%.3f t_lp=%.3f t_move=%.3f "
                    "t_ftran=%.3f hits=%lld ticks=%.4g eff=%.3f time=%.3f "
                    "max_dry=%.3f\n",
                    src->tag, src_obj, st.start_obj, st.best_obj, st.result,
                    st.iters, st.moves, st.improving, st.lps,
                    (long long)st.lp_iters, st.ftran, st.t_best, st.t_lp,
                    st.t_move, st.t_ftran, st.cache_hits, st.ticks, st.effort,
                    double(dc.secs), st.max_dry);
          }
        r_.heur_.record_heur_result(
          {"dvs", dc.found, dc.found ? dc.obj : Real(0), dc.secs});
        cands.push_back(std::move(dc));
      }

      void
      KktHeuristics::dvs_rootlp(std::vector<HeurCandidate>& cands,
                                const HighsCallbackOutput* data_out,
                                double cap, int presolve, int ipm,
                                const char* row)
      {
        if (r_.sd_exact_mode())
          return;
        const RealVector& seed = r_.heur_.heur_root_seed_;
        if (Dimension(seed.size()) != ::highs::bilevel::util::hgs_num_vars(r_.model_))
          return;
        const auto t0 = std::chrono::steady_clock::now();
        DualVertexSearch::Params P;
        P.max_iter = ::highs::bilevel::util::hbs_env_int("HBS_DVS_ITERS", 5000);
        P.max_cand = ::highs::bilevel::util::hbs_env_int("HBS_DVS_CAND", 30);
        P.tabu = ::highs::bilevel::util::hbs_env_int("HBS_DVS_TABU", 300);
        P.deg_max = ::highs::bilevel::util::hbs_env_int("HBS_DVS_DEG", 3);
        P.time_cap = 1.0;
        if (const char* s = std::getenv("HBS_DVS_TIME"))
          P.time_cap = std::atof(s);
        if (cap >= 0.0)
          P.time_cap = cap;
        P.start_presolve = presolve >= 0 ? presolve > 0
          : ::highs::bilevel::util::hbs_env_on("HBS_DVS_START_PRESOLVE", false);
        P.dstart_ipm = ipm;
        if (const char* s = std::getenv("HBS_DVS_DRY"))
          P.dry_secs = std::atof(s);
        // The lane's dry window (HBS_DVS_LANE_DRY, default HBS_DVS_DRY),
        // relative (HBS_DVS_LANE_DRY_REL, default 1: the window is the time
        // the walk took to its last new best, floored at HBS_DVS_LANE_DRY_MIN
        // = 0.05 and capped at the lane dry).  Measured on easy.txt: 71 lane
        // calls spent 16.8 of 23.1 effort seconds in the dry tail after
        // their last improvement; the general* wins improve last at ~0.01.
        // A floor of 0.1 keeps one more root hit (general30-20-10-20-20-10
        // improves after a 0.06 gap) for ~2.5 s more lane time on easy.txt.
        if (std::strcmp(row, "dvs-lane") == 0)
          {
            static const double lane_dry = [] {
              const char* v = std::getenv("HBS_DVS_LANE_DRY");
              return v ? std::atof(v) : -1.0;
            }();
            static const double lane_dry_rel = [] {
              const char* v = std::getenv("HBS_DVS_LANE_DRY_REL");
              return v ? std::atof(v) : 1.0;
            }();
            static const double lane_dry_min = [] {
              const char* v = std::getenv("HBS_DVS_LANE_DRY_MIN");
              return v ? std::atof(v) : 0.05;
            }();
            if (lane_dry >= 0.0)
              P.dry_secs = lane_dry;
            P.dry_rel = lane_dry_rel;
            P.dry_min = lane_dry_min;
          }
        // effort budget AND live wall (heur_budget), as in dvs_root
        P.time_cap = double(r_.heur_.heur_budget(Real(P.time_cap), Real(0),
                                                 data_out));
        if (!(P.time_cap > 0.05))
          return;
        P.stop_obj = dvs_stop_obj();
        dvs_budget_mode(P, data_out);
        bool ok = false;
        auto fut = std::async(std::launch::async, [&] {
          if (!r_.heur_.dvs_)
            r_.heur_.dvs_.reset(new DualVertexSearch(
              r_.model_, int(r_.first_dual_var_idx_),
              int(r_.data_.num_ll_duals())));
          return r_.heur_.dvs_->run_relax(seed, P);
        });
        try { ok = fut.get(); }
        catch (const std::exception&) { ok = false; }
        HeurCandidate dc;
        dc.tag = std::strcmp(row, "dvs-lane") == 0 ? "[dvs-lane]"
          : std::strcmp(row, "dvs-fallback") == 0 ? "[dvs-fallback]"
          : "[dvs-rootlp]";
        if (ok)
          {
            dc.found = true;
            dc.obj = Real(r_.heur_.dvs_->best_obj());
            dc.full = r_.heur_.dvs_->best_full();
            split_kkt_solution(dc.full, dc.xy, dc.duals);
          }
        dc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        if (r_.heur_.dvs_)
          {
            const auto& st = r_.heur_.dvs_->stats();
            std::fprintf(stderr,
                    "%s start=%.10g best=%.10g result=%s "
                    "start_gap=%.4g min_gap=%.4g feas_lps=%d feas_moves=%d "
                    "t_feas=%.3f iters=%d moves=%d improving=%d lps=%d "
                    "lp_iters=%lld ftran=%d t_best=%.3f t_dstart=%.3f "
                    "t_startlp=%.3f cap=%.1f presolve=%d t_lp=%.3f t_move=%.3f "
                    "t_ftran=%.3f hits=%lld ticks=%.4g eff=%.3f time=%.3f "
                    "root_eff=%.3f max_dry=%.3f\n",
                    dc.tag, st.start_obj, st.best_obj, st.result, st.start_gap,
                    st.min_gap, st.feas_lps, st.feas_moves, st.t_feas,
                    st.iters, st.moves, st.improving, st.lps,
                    (long long)st.lp_iters, st.ftran, st.t_best,
                    st.t_dual_start, st.t_start_lp, P.time_cap,
                    int(P.start_presolve), st.t_lp, st.t_move, st.t_ftran,
                    st.cache_hits, st.ticks, st.effort, double(dc.secs),
                    double(data_out->synthetic_ticks)
                      / double(det_ticks_per_sec()), st.max_dry);
          }
        if (std::strcmp(row, "dvs-lane") == 0 && r_.heur_.dvs_)
          {
            const char* res = r_.heur_.dvs_->stats().result;
            r_.heur_.dvs_lane_walked_out_ = dc.found
              && (std::strcmp(res, "dry") == 0 || std::strcmp(res, "stuck") == 0
                  || std::strcmp(res, "patience") == 0);
            r_.heur_.dvs_lane_best_ = dc.found ? double(dc.obj) : 1e300;
          }
        r_.heur_.heur_results_.push_back(
          {row, dc.found, dc.found ? dc.obj : Real(0), dc.secs});
        cands.push_back(std::move(dc));
      }

      void
      KktHeuristics::node_heuristics(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in)
      {
        if (::highs::bilevel::util::hbs_env_on("HBS_PADM_DEBUG", false))
          std::cout << "[padm-node-debug] node query, published size="
                    << data_out->mip_solution.size() << "\n";
        stratcut_diag("node", data_out);
        // Warm-up gate for ALL node heuristics (PADM re-solve / rounding
        // polish / FJ burst): hold off until the search has run past
        // HBS_NODE_HEUR_START (default 5s). Easy instances finish inside
        // the warm-up and never pay; only genuinely hard instances, still
        // running after it, get node-level heuristic effort.
        Real node_heur_start = Real(5);
        if (const char* s = std::getenv("HBS_NODE_HEUR_START"))
          node_heur_start = Real(std::atof(s));
        if (!r_.heur_.node_heur_off_ && r_.heur_.heur_clock(data_out) >= node_heur_start)
          {
            r_.heur_.node_heur_ran_this_call_ = false;
            r_.heur_.node_heur_improved_this_call_ = false;
            padm_run_node(data_out, data_in);
            round_run_node(data_out, data_in);
            fj_run_node(data_out, data_in);
            // Hard-stop bookkeeping: only genuine RUNS (past each
            // heuristic's budget/backoff/dedup guards) count toward the
            // dry streak; a callback where all three were skipped is not a
            // "dry pass".  An improvement resets the streak.
            //
            // NO-INCUMBENT EXEMPTION.  "No improvement" presupposes an
            // incumbent to improve: with best-sol = inf the test is
            // vacuously true on every pass, so the streak filled up and
            // permanently disabled the only remaining primal effort on
            // exactly the instances that never found a point (measured:
            // nidda_50_50 / mine-166-5_50_50, total heuristic time 0.07s of
            // 300s -- see the unsolved census in the review backlog).
            // Passes without an incumbent neither count nor reset; the
            // streak only runs once there is a solution to improve on.
            const bool have_incumbent =
              std::fabs(data_out->mip_primal_bound) < Real(1e30);
            if (r_.heur_.node_heur_dry_max_ > Count(0) &&
                r_.heur_.node_heur_ran_this_call_ && have_incumbent)
              {
                if (r_.heur_.node_heur_improved_this_call_)
                  r_.heur_.node_heur_dry_streak_ = Count(0);
                else if (++r_.heur_.node_heur_dry_streak_ >= r_.heur_.node_heur_dry_max_)
                  {
                    r_.heur_.node_heur_off_ = true;
                    std::cout << "[node-heur] no improvement in "
                              << r_.heur_.node_heur_dry_streak_
                              << " consecutive node passes -- disabling "
                                 "node heuristics for the rest of the "
                                 "solve\n";
                  }
              }
          }
      }

      void
      KktHeuristics::ensure_rounding()
      {
        if (!r_.heur_.rounding_)
          r_.heur_.rounding_.reset(new rounding::BilevelRounding(
            r_.model_, r_.compl_pairs_, r_.compl_row_pairs_,
            r_.compl_at_upper_, r_.compl_bound_val_));
      }

      void
      KktHeuristics::node_heur_scaffold(bool enabled, const HighsCallbackOutput* data_out,
                         const char* tag, Real& secs_acc, Count& runs,
                         Count& seen, Count& backoff, Count& nonimp,
                         const std::function<bool()>& prepare,
                         const std::function<int(Real, Real&)>& invoke)
      {
        if (!enabled)
          return;
        if (Dimension(data_out->mip_solution.size())
            != ::highs::bilevel::util::hgs_num_vars(r_.model_))
          return;  // no point published for this dive
        const Real pool = Real(0.05) * r_.heur_.padm_opts_.bnb_time_limit;
        if (secs_acc >= pool || r_.heur_.node_heur_pool_exhausted())
          return;
        if ((++seen % backoff) != 0)
          return;
        if (!prepare())
          return;
        r_.heur_.node_heur_ran_this_call_ = true;  // committed to a real run
        const Real secs_before = secs_acc;
        Real injected_obj = Real(0);
        const int outcome = invoke(pool, injected_obj);
        if (outcome > 0)
          {
            r_.heur_.node_heur_improved_this_call_ = true;
            backoff = Count(1);
            nonimp = Count(0);
            std::cout << tag << " run " << runs
                      << ": improved incumbent to " << injected_obj << " ("
                      << (secs_acc - secs_before) << "s, pool " << secs_acc
                      << "/" << pool << "s)\n";
          }
        else if (outcome == 0 && ++nonimp >= Count(2))
          {
            // self-throttle: repeated dry runs double the skip cadence
            backoff = std::min(Count(64), backoff * Count(2));
            nonimp = Count(0);
          }
        // outcome < 0: engine aborted; pool already charged by invoke, no
        // cadence bookkeeping.
      }

      void
      KktHeuristics::round_run_node(const HighsCallbackOutput* data_out,
                     HighsCallbackInput* data_in)
      {
        node_heur_scaffold(
          r_.heur_.rounding_enabled_ && r_.heur_.round_nodes_enabled_, data_out,
          "[round-node]", r_.heur_.round_node_secs_, r_.heur_.round_node_runs_,
          r_.heur_.round_node_seen_, r_.heur_.round_node_backoff_, r_.heur_.round_node_nonimp_,
          [&] {
            ensure_rounding();
            // sigma dedup BEFORE paying the LP (decode-only, engine thread ok)
            const std::string key =
              r_.heur_.rounding_->decode_key(data_out->mip_solution);
            return r_.heur_.round_node_sigmas_.insert(key).second;
          },
          [&](Real pool, Real& injected_obj) -> int {
            Real cap = Real(1);
            if (const char* s = std::getenv("HBS_ROUND_NODE_SECS"))
              cap = Real(std::atof(s));
            cap = std::max(Real(0.1),
              std::min(cap, std::min(pool - r_.heur_.round_node_secs_,
                r_.heur_.bnb_time_left(data_out))));

            const auto t0 = std::chrono::steady_clock::now();
            // fresh thread: aux solves must not run on the engine thread
            // (thread-local scheduler mismatch; see polish_candidate)
            auto fut = std::async(std::launch::async,
              [this, data_out, cap]
              { return r_.heur_.rounding_->run(data_out->mip_solution, cap,
                                      /*kkt_consistent=*/true); });
            bool found = false;
            try { found = fut.get(); }
            catch (const std::exception&) {}
            const Real secs = det_effort()
              ? cap  // deterministic: charge the cap, not the measured wall
              : std::chrono::duration<Real>(
                  std::chrono::steady_clock::now() - t0).count();
            r_.heur_.round_node_secs_ += secs;
            ++r_.heur_.round_node_runs_;

            const Real ub = data_out->mip_primal_bound;
            const bool have_ub = std::fabs(ub) < Real(1e30);
            const bool improved = found
              && (!have_ub
                  || r_.heur_.rounding_->best_obj()
                       < ub - Real(1e-6) * std::max(Real(1), std::fabs(ub)));
            bool injected = false;
            if (improved)
              {
                const RealVector& full = r_.heur_.rounding_->best_full();
                // the real verdict, not "recorded": a point the gate turns
                // down must not be counted as an injection (it drives the
                // dry-run backoff below)
                data_in->user_solution_source = kSolutionSourceBilevelPolish;
                injected = data_in->trySolution(HighsInt(full.size()),
                                                full.data());
              }
            injected_obj = r_.heur_.rounding_->best_obj();
            return injected ? 1 : 0;
          });
      }

      void
      KktHeuristics::fj_run_node(const HighsCallbackOutput* data_out,
                  HighsCallbackInput* data_in)
      {
        // (Warm-up time gate is applied once for all node heuristics in the
        // Dive-origin handler; see HBS_NODE_HEUR_START.)
        node_heur_scaffold(
          r_.heur_.fj_nodes_enabled_, data_out, "[fj-node]", r_.heur_.fj_node_secs_,
          r_.heur_.fj_node_runs_, r_.heur_.fj_node_seen_, r_.heur_.fj_node_backoff_,
          r_.heur_.fj_node_nonimp_,
          [&] {
            ensure_fj();
            // Node-pattern dedup BEFORE paying the burst (decode-only,
            // engine thread ok): revisiting the same pinned face never pays
            // twice.
            const std::string key =
              r_.heur_.fj_polisher_->decode_key(data_out->mip_solution);
            return r_.heur_.fj_node_sigmas_.insert(key).second;
          },
          [&](Real pool, Real& injected_obj) -> int {
            Real cap = Real(1);
            if (const char* s = std::getenv("HBS_FJ_NODE_SECS"))
              cap = Real(std::atof(s));
            cap = std::max(Real(0.1),
              std::min(cap, std::min(pool - r_.heur_.fj_node_secs_,
                r_.heur_.bnb_time_left(data_out))));

            // Arm the cutoff at the current incumbent so any FJ hit is a
            // strict improvement (mirrors fj_root's `inc`).
            const Real ub = data_out->mip_primal_bound;
            const bool have_ub = std::fabs(ub) < Real(1e30);
            const Real inc = have_ub ? ub : Real(1e300);

            const auto t0 = std::chrono::steady_clock::now();
            RealVector seed = data_out->mip_solution;
            auto fut = std::async(std::launch::async,
              [this, &seed, inc, cap]
              { return r_.heur_.fj_->run(seed, inc, *r_.heur_.fj_polisher_, cap); });
            bool found = false;
            try { found = fut.get(); }
            catch (const std::exception&) {}
            const Real secs = det_effort()
              ? cap  // deterministic: charge the cap (see round_run_node)
              : std::chrono::duration<Real>(
                  std::chrono::steady_clock::now() - t0).count();
            r_.heur_.fj_node_secs_ += secs;
            ++r_.heur_.fj_node_runs_;

            const bool improved = found
              && (!have_ub
                  || r_.heur_.fj_->best_obj()
                       < ub - Real(1e-6) * std::max(Real(1), std::fabs(ub)));
            bool injected = false;
            if (improved)
              {
                const RealVector& full = r_.heur_.fj_->best_full();
                // the real verdict, not "recorded" (see round_run_node).
                // The pair-aware FJ has no letter of its own, so it reports
                // as the generic user solution -- but the field PERSISTS
                // between callbacks, so it has to be reset explicitly or the
                // point inherits the lane of whoever injected last.
                data_in->user_solution_source = -1;
                injected = data_in->trySolution(HighsInt(full.size()),
                                                full.data());
              }
            injected_obj = r_.heur_.fj_->best_obj();
            return injected ? 1 : 0;
          });
      }

      bool
      KktHeuristics::point_integral(const RealVector& v) const
      {
        const HighsLp& lp = r_.model_.getLp();
        if (lp.integrality_.empty())
          return true;
        const Real tol = Real(1e-6);
        for (Index j = 0; j < Index(lp.integrality_.size()) &&
                          j < Index(v.size()); ++j)
          {
            if (lp.integrality_[j] == HighsVarType::kContinuous)
              continue;
            if (std::fabs(v[j] - std::round(v[j])) > tol)
              return false;
          }
        return true;
      }

      bool
      KktHeuristics::candidate_integral(const HeurCandidate& c) const
      {
        return point_integral(c.full.empty() ? c.xy : c.full);
      }

      bool
      KktHeuristics::try_candidate(HeurCandidate& c, HighsCallbackInput* data_in)
      {
        // A REJECTION is treated as final.  That is a POLICY, not a proven
        // property of the gate: repairAtFixedPrimal reuses a warm basis across
        // calls and its LP carries an iteration cap, so a re-ask could in
        // principle land on a different verdict (a kUnknown that resolves, or
        // the reverse).  Re-asking is not worth that -- it costs another
        // repair LP and, far more likely than not, repeats the same discard
        // report -- so the first answer stands.
        //
        // An ACCEPTANCE is re-offered every time, because the winner has to be
        // left ARMED and any candidate tried in between has disarmed the
        // buffer.  Re-offering the SAME point is cheap because the MIP side
        // caches its verdict keyed on the point -- but user_solution_cert_ is
        // a ONE-ENTRY cache, so that only holds while no OTHER candidate is
        // certified in between.  Interleaved candidates do evict it and do
        // re-solve the repair LP; inject_best's best-first order keeps that
        // rare rather than impossible.
        if (c.cert == HeurCandidate::Cert::kRejected)
          return false;
        // Name the lane BEFORE offering the point, so an accepted candidate
        // shows its own letter in the tree table's Src column instead of the
        // generic "X".  Root and node runs of a lane share a letter: the node
        // count in the same row already says which it was.
        data_in->user_solution_source = source_for_tag(c.tag);
        bool accepted;
        if (!c.full.empty())
          accepted = data_in->trySolution(HighsInt(c.full.size()),
                                          c.full.data());
        else
          accepted = inject_padm_point(c.xy, c.duals, data_in, c.tag);
        c.cert = accepted ? HeurCandidate::Cert::kAccepted
                          : HeurCandidate::Cert::kRejected;
        return accepted;
      }

      void
      KktHeuristics::inject_best(std::vector<HeurCandidate>& cands,
                  HighsCallbackInput* data_in,
                  Real entry_bound)
      {
        // HBS_HEUR_INJECT_DEBUG: who won the injection, and whether the win
        // CREATED the first feasible point or IMPROVED one that already
        // existed.  The distinction is not cosmetic -- both complementarity
        // probes are hard-gated on an incumbent existing, and `upper_limit`
        // only ever drops in addIncumbent, so a better incumbent is a
        // tighter cutoff and refutes strictly more pairs.  Any rule that
        // skips a producer therefore has to know which of the two it is
        // skipping.  stderr: CoutSilencer swallows cout on this path.
        const bool inj_dbg =
          ::highs::bilevel::util::hbs_env_on("HBS_HEUR_INJECT_DEBUG", false);
        const bool had_point = std::fabs(entry_bound) < Real(1e30);
        // STABLE: on an exact tie the earlier producer is offered first, so
        // the "used" star is a fact about the run rather than about the sort
        // implementation.
        //
        // The motivating case turned out NOT to be a tie, and the check is
        // worth recording because the display hides it.  eil33-2_0_100 shows
        // round-cand and padm-root both as 817.2629 in the table, which looks
        // like PADM stealing credit for the polish's point.  At full
        // precision padm-root is 817.26287837555981 against round-cand's
        // 817.26287837556322 -- smaller by 3.4e-12, so it wins on merit.
        // Read objectives at 17 digits before concluding anything about ties
        // from this table.
        std::stable_sort(cands.begin(), cands.end(),
                  [](const HeurCandidate& a, const HeurCandidate& b)
                  { return a.obj < b.obj; });
        for (HeurCandidate& c : cands)
          {
            if (!c.found)
              continue;
            if (!candidate_integral(c))
              continue;
            if (try_candidate(c, data_in))
              {
                if (inj_dbg && had_point)
                  std::cerr << "[heur-inject] " << c.tag << " obj " << c.obj
                            << " IMPROVED entry-bound " << entry_bound
                            << " delta " << (entry_bound - c.obj) << "\n";
                else if (inj_dbg)
                  std::cerr << "[heur-inject] " << c.tag << " obj " << c.obj
                            << " CREATED (entry-bound inf)\n";
                // "[round-cand]" -> "round-cand" (table row name)
                r_.heur_.injected_heur_ = c.tag;
                if (r_.heur_.injected_heur_.size() >= 2 &&
                    r_.heur_.injected_heur_.front() == '[' &&
                    r_.heur_.injected_heur_.back() == ']')
                  r_.heur_.injected_heur_ =
                    r_.heur_.injected_heur_.substr(1, r_.heur_.injected_heur_.size() - 2);
                return;
              }
          }
      }


      KktHeuristics::HeurCandidate
      KktHeuristics::polish_candidate(const HeurCandidate& src,
                       const std::vector<HeurCandidate>& cands,
                       const HighsCallbackOutput* data_out,
                       const char* tag)
      {
        HeurManager::HeurRunning live_mark(r_.heur_, "Polish");
        HeurCandidate pc;
        pc.tag = tag;
        pc.producer = HeurCandidate::Producer::kRound;
        if (!src.found)
          return pc;
        // The improvement bar only counts INTEGRAL candidates: a fractional
        // one (uninjectable, see candidate_integral) carries a relaxation-
        // grade objective that would block recording the feasible point its
        // own polish produces -- exactly the case where the polish lane is
        // most valuable.  With no integral candidate the bar is +inf and any
        // feasible polish is kept.
        // `src` counts toward the bar, and it is NOT yet in `cands`: the
        // caller polishes at the point of production and pushes afterwards.
        // Scanning only `cands` made the very first call see an empty vector
        // and return without polishing -- which silently dropped the primary
        // pass's polish entirely and cost opm2-z7-s2_0_100 its -11259.2248389.
        Real best_obj = candidate_integral(src) ? src.obj : Real(1e300);
        for (const auto& c : cands)
          if (c.found && candidate_integral(c))
            best_obj = std::min(best_obj, c.obj);
        ensure_rounding();

        // 5 s.  The cap was cut to 2 s on 2026-09-18 to contain round-cand's
        // cost after round-relax was removed; that was the wrong axis and it
        // is reverted here together with the producer gate below.
        //
        // What the cut cost: opm2-z7-s2_0_100 is the ONE instance in 434
        // where this lane changes the reported answer, and it runs
        // 1.73 / 1.80 / 1.08 s at caps 5 / 2 / 1 -- reporting
        // -11259.2248389 at 5 s and 2 s but -11026.9913784 at 1 s, i.e. back
        // to greedy-root's raw point.  A global cap taxes the lane that WORKS
        // in order to shorten the lane that cannot, and leaves the shipped
        // value one sample point from the cliff.  The producer gate removes
        // the futile work instead, so the cap no longer has to.
        Real cap = Real(5);
        if (const char* s = std::getenv("HBS_ROUND_SECS"))
          cap = Real(std::atof(s));
        cap = r_.heur_.heur_budget(cap, Real(1), data_out);

        const auto t0 = std::chrono::steady_clock::now();
        {
            const HeurCandidate& c = src;
            const RealVector vec = c.full.empty()
              ? assemble_kkt_solution(c.xy, c.duals)
              : c.full;
            // NEVER solve an aux Highs on the engine's thread: its
            // thread-local scheduler handle is the engine's j-thread
            // executor and a threads=1 instance errors against it
            // ("global scheduler has already been initialized").  A fresh
            // thread gets its own thread-local executor (this is also why
            // the greedy/rounding async lanes are safe).
            auto fut = std::async(std::launch::async,
              [&] { return r_.heur_.rounding_->run(vec, cap,
                                          /*kkt_consistent=*/true); });
            bool ok = false;
            try { ok = fut.get(); }
            catch (const std::exception&) {}
            if (round2_diff_on())
              std::cerr << "[round2-diff] phase=cand src=" << c.tag
                        << " in=" << vec_fingerprint(vec)
                        << " found=" << (ok ? 1 : 0)
                        << " obj=" << std::setprecision(17)
                        << double(ok ? r_.heur_.rounding_->best_obj() : Real(1e300))
                        << " out="
                        << (ok ? vec_fingerprint(r_.heur_.rounding_->best_full())
                               : 0ULL)
                        << " src_obj=" << double(c.obj) << "\n";
            if (!ok)
              {
                // Record the FAILURE too.  The loop form this replaced used
                // `continue` and fell through to the accounting below; an
                // early return here skipped pc.secs AND the heur_results_ row,
                // so the expensive failure -- cap spent, nothing found --
                // vanished from both channels.  Measured on co-100_0_100: a
                // greedy candidate produced, the polish run, and no
                // round-cand line in the table or the attribution.
                pc.secs = std::chrono::duration<Real>(
                  std::chrono::steady_clock::now() - t0).count();
                r_.heur_.record_heur_result(
                  {std::string(tag).substr(1, std::strlen(tag) - 2),
                   false, Real(0), pc.secs});
                return pc;
              }
            const Real obj = r_.heur_.rounding_->best_obj();
            const Real tol =
              Real(1e-6) * std::max(Real(1), std::fabs(best_obj));
            // only worth keeping when it strictly improves on everything
            // already found (its source face optimum included)
            if (obj < best_obj - tol && obj < pc.obj)
              {
                pc.found = true;
                pc.obj = obj;
                pc.full = r_.heur_.rounding_->best_full();
                // Also keep the split halves: PADM's seed consumers
                // (warmstart_1st, the bus publish) take xy/duals, not `full`.
                split_kkt_solution(pc.full, pc.xy, pc.duals);
              }
          }
        pc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        r_.heur_.record_heur_result(
          {std::string(tag).substr(1, std::strlen(tag) - 2),
           pc.found, pc.found ? pc.obj : Real(0), pc.secs});
        return pc;
      }

      KktHeuristics::Real
      KktHeuristics::fj_time_cap(const HighsCallbackOutput* data_out) const
      {
        Real cap = Real(2);
        if (const char* s = std::getenv("HBS_FJ_SECS"))
          cap = Real(std::atof(s));
        return r_.heur_.heur_budget(cap, Real(0.5), data_out);
      }

      void
      KktHeuristics::ensure_fj()
      {
        // FJ owns its polish instance: its lane runs concurrently with the
        // rounding lane, and BilevelRounding mutates its polish model's
        // bounds per run -- sharing would race
        if (!r_.heur_.fj_polisher_)
          r_.heur_.fj_polisher_.reset(new rounding::BilevelRounding(
            r_.model_, r_.compl_pairs_, r_.compl_row_pairs_,
            r_.compl_at_upper_, r_.compl_bound_val_));
        if (!r_.heur_.fj_)
          r_.heur_.fj_.reset(new fj::FjHeuristic(r_.model_, r_.compl_pairs_,
                                         r_.compl_row_pairs_,
                                         r_.compl_at_upper_,
                                         r_.compl_bound_val_));
      }

      KktHeuristics::HeurCandidate
      KktHeuristics::fj_root_bus(const HighsCallbackOutput* data_out, HeurBus* bus,
                  Real cap)
      {
        HeurManager::HeurRunning live_mark(r_.heur_, "Feasibility jump");
        HeurCandidate fc;
        fc.tag = "[fj-root]";
        fc.producer = HeurCandidate::Producer::kFj;
        const auto t0 = std::chrono::steady_clock::now();
        ensure_fj();

        RealVector seed;
        if (Dimension(data_out->mip_solution.size())
            == ::highs::bilevel::util::hgs_num_vars(r_.model_))
          seed = data_out->mip_solution;

        const Index n_duals = r_.data_.num_ll_duals();
        auto publish = [this, bus, n_duals](Real obj, const RealVector& f)
        {
          RealVector xy(f.begin(), f.begin() + r_.data_.num_primal_vars);
          RealVector duals(f.begin() + r_.first_dual_var_idx_,
                            f.begin() + r_.first_dual_var_idx_ + n_duals);
          bus->publish(obj, xy, duals);
        };
        auto snapshot = [this, bus](long& seen, Real& obj,
                                    RealVector& full) -> bool
        {
          const long e = bus->epoch_.load(std::memory_order_acquire);
          if (e == seen)
            return false;
          seen = e;
          Real ub;
          RealVector s1, s2;
          if (!bus->best(ub, s1, s2)
              || Index(s1.size()) < r_.data_.num_primal_vars)
            return false;
          obj = ub;
          full = assemble_kkt_solution(s1, s2);
          return true;
        };

        bool found = false;
        try
          {
            found = r_.heur_.fj_->run(seed, Real(1e300), *r_.heur_.fj_polisher_, cap,
                             publish, snapshot);
          }
        catch (const std::exception&) {}
        fc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        if (found)
          {
            fc.found = true;
            fc.obj = r_.heur_.fj_->best_obj();
            fc.full = r_.heur_.fj_->best_full();
          }
        return fc;
      }

      KktHeuristics::HeurCandidate
      KktHeuristics::fj_root(const std::vector<HeurCandidate>& cands,
              const HighsCallbackOutput* data_out)
      {
        HeurManager::HeurRunning live_mark(r_.heur_, "Feasibility jump");
        HeurCandidate fc;
        fc.tag = "[fj-root]";
        fc.producer = HeurCandidate::Producer::kFj;
        const auto t0 = std::chrono::steady_clock::now();

        const HeurCandidate* best = nullptr;
        for (const auto& c : cands)
          if (c.found && (!best || c.obj < best->obj))
            best = &c;
        RealVector seed;
        Real inc = Real(1e300);
        if (best)
          {
            seed = best->full.empty()
              ? assemble_kkt_solution(best->xy, best->duals)
              : best->full;
            inc = best->obj;
          }
        else if (Dimension(data_out->mip_solution.size())
                 == ::highs::bilevel::util::hgs_num_vars(r_.model_))
          seed = data_out->mip_solution;

        const auto ens0 = std::chrono::steady_clock::now();
        ensure_fj();
        const Real ens_secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - ens0).count();
        const Real cap = fj_time_cap(data_out);
        if (::highs::bilevel::util::hbs_env_on("HBS_FJ_DEBUG", false))
          std::cerr << "[fj-setup] ensure_fj " << ens_secs
                    << "s, cap handed to run() " << cap << "s\n";

        const auto a0 = std::chrono::steady_clock::now();
        Real in_lambda = Real(0);
        auto fut = std::async(std::launch::async,
          [this, &seed, inc, cap, &in_lambda]
          {
            const auto l0 = std::chrono::steady_clock::now();
            const bool r = r_.heur_.fj_->run(seed, inc,
                                             *r_.heur_.fj_polisher_, cap);
            in_lambda = std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - l0).count();
            return r;
          });
        bool found = false;
        try { found = fut.get(); }
        catch (const std::exception&) {}
        if (::highs::bilevel::util::hbs_env_on("HBS_FJ_DEBUG", false))
          std::cerr << "[fj-setup] async+get "
                    << std::chrono::duration<Real>(
                         std::chrono::steady_clock::now() - a0).count()
                    << "s, of which inside the lambda " << in_lambda << "s\n";
        fc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        if (found)
          {
            fc.found = true;
            fc.obj = r_.heur_.fj_->best_obj();
            fc.full = r_.heur_.fj_->best_full();
          }
        r_.heur_.record_heur_result(
          {"fj-root", fc.found, fc.found ? fc.obj : Real(0), fc.secs});
        return fc;
      }

      void
      KktHeuristics::fj_padm_ladder(HeurCandidate& fc,
                     const HighsCallbackOutput* data_out, HeurBus* bus)
      {
        if (r_.heur_.padm_opts_.mode == 0)
          return;   // PADM disabled: nothing to alternate with
        const bool enabled =
          ::highs::bilevel::util::hbs_env_on("HBS_FJ_BURST", true);
        if (!enabled || fc.full.empty())
          return;
        Real burst_secs = Real(0.5);
        if (const char* s = std::getenv("HBS_FJ_BURST_SECS"))
          burst_secs = Real(std::atof(s));
        const int max_rounds =
          ::highs::bilevel::util::hbs_env_int("HBS_FJ_BURST_MAX", 4);
        // root-time tax cap: cumulative burst wall stays under this
        // fraction of the remaining B&B time, so ladder bursts only run
        // where they are effectively free (measurement: docs/heuristics.md)
        Real burst_frac = Real(0.02);
        if (const char* s = std::getenv("HBS_FJ_BURST_FRAC"))
          burst_frac = Real(std::atof(s));
        // B+: hand FJ's learned per-pair difficulty profile (cumulative
        // GLS bump counts) to PADM as per-pair penalty weights for the
        // re-solves.  HBS_PADM_PW=0 keeps the re-solves uniform.
        const bool pw_enabled =
          ::highs::bilevel::util::hbs_env_on("HBS_PADM_PW", true);
        Real pw_cap = Real(10);
        if (const char* s = std::getenv("HBS_PADM_PW_CAP"))
          pw_cap = std::max(Real(1), Real(std::atof(s)));
        const Index n_duals = r_.data_.num_ll_duals();
        bool pw_set = false;
        auto apply_fj_weights = [&]() {
          if (!pw_enabled) return;
          // fold both pair kinds onto the shared dual index space
          // (dual column - first_dual_var_idx_ = 2nd-model variable)
          std::vector<Real> cnt(n_duals, Real(0));
          std::vector<char> covered(n_duals, 0);
          const auto& cb = r_.heur_.fj_->bump_counts_cpair();
          for (size_t k = 0; k < cb.size(); ++k)
            {
              const Index d = r_.compl_pairs_[k].second - r_.first_dual_var_idx_;
              if (d >= 0 && d < n_duals)
                { cnt[d] += cb[k]; covered[d] = 1; }
            }
          const auto& rb = r_.heur_.fj_->bump_counts_rpair();
          for (size_t k = 0; k < rb.size(); ++k)
            {
              const Index d = r_.compl_row_pairs_[k].second
                - r_.first_dual_var_idx_;
              if (d >= 0 && d < n_duals)
                { cnt[d] += rb[k]; covered[d] = 1; }
            }
          Real mean = Real(0), maxc = Real(0);
          Index ncov = 0;
          for (Index i = 0; i < n_duals; ++i)
            if (covered[i])
              {
                mean += cnt[i];
                maxc = std::max(maxc, cnt[i]);
                ++ncov;
              }
          if (ncov == 0 || maxc <= Real(0))
            return;   // no signal: stay on the uniform path
          mean /= Real(ncov);
          // self-normalizing: mean weight ~1 keeps the penalty ramp
          // semantics comparable to the uniform run
          RealVector w(n_duals, Real(1));
          for (Index i = 0; i < n_duals; ++i)
            if (covered[i])
              w[i] = std::min(pw_cap, std::max(Real(1) / pw_cap,
                (Real(1) + cnt[i]) / (Real(1) + mean)));
          pw_set = r_.heur_.padm_problem_->set_penalty_weights(w);
          if (pw_set &&
              ::highs::bilevel::util::hbs_env_on("HBS_FJ_DEBUG", false))
            std::fprintf(stderr,
              "[padm-pw] weights set: %d duals covered, max count %g, "
              "mean %g\n", int(ncov), double(maxc), double(mean));
        };
        ensure_padm_problem();
        ensure_fj();

        const auto t0 = std::chrono::steady_clock::now();
        auto elapsed = [&] {
          return std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - t0).count();
        };
        // one root budget for the whole heuristic phase: the same cap
        // PADM's own run used, minus what the serial heuristics already
        // spent (their rows are all recorded by this point)
        Real time_cap = r_.heur_.padm_opts_.time_limit;
        if (time_cap <= Real(0))
          time_cap = Real(0.1) * r_.heur_.padm_opts_.bnb_time_limit;
        time_cap = std::min(time_cap, r_.heur_.bnb_time_left(data_out));
        for (const auto& r : r_.heur_.heur_results_)
          time_cap -= r.secs;

        Real best = fc.obj;
        RealVector best_full = fc.full;
        RealVector xy, duals;   // set when a p2 re-solve wins the round
        int improved = 0;
        Real burst_spent = Real(0);
        for (int round = 0; round < max_rounds; ++round)
          {
            // PADM re-solve from the current FJ basin (the ladder is
            // entered holding a hit), cut below its value
            const Real left = time_cap - elapsed();
            if (left < Real(0.5))
              break;
            apply_fj_weights();
            PadmSolver p2(*r_.heur_.padm_problem_);
            if (bus)
              p2.set_shared_incumbent(bus);
            typename PadmSolver::Options o2;
            o2.time_limit(IntValue(std::max(Real(1), left)))
              .max_iteration(IntValue(r_.heur_.padm_opts_.max_iteration))
              .initial_penalty_param(r_.heur_.padm_ladder_penalty_)
              .terminate_first_feasible(r_.heur_.padm_opts_.mode == 1)
              .objective_cut(r_.heur_.padm_opts_.mode == 3)
                  .compute_hpr_bound(false)
              .strong_duality_error_tol(Real(1e-8));
            if (!best_full.empty())
              {
                RealVector bxy(best_full.begin(),
                                best_full.begin() + r_.data_.num_primal_vars);
                p2.warmstart_1st(bxy);
              }
            try { p2.solve(o2); }
            catch (const std::exception&) { break; }
            const RealVector p_xy = p2.primal_solution();
            const RealVector& p_d = p2.incumbent_solution_2nd();
            if (p2.best_upper_bound()
                  < best - Real(1e-6) * std::max(Real(1), std::fabs(best))
                && Index(p_xy.size()) >= r_.data_.num_primal_vars
                && Index(p_d.size()) == n_duals)
              {
                best = p2.best_upper_bound();
                xy = p_xy;
                duals = p_d;
                best_full.clear();
                ++improved;
              }
            // else: the next burst continues from the burst point; the
            // sigma dedup makes it explore new faces, not replay

            const Real used = elapsed();
            const Real b_secs = std::min(burst_secs, time_cap - used);
            if (b_secs < Real(0.25))
              break;
            if (burst_frac > Real(0))
              {
                // heur_clock, not running_time: under HBS_DETERMINISTIC the
                // admission budgets are tick-denominated, and a wall-clock
                // read here would let machine speed decide whether a burst
                // fires (and thus reshape the tree).
                const Real bnb_left = r_.heur_.bnb_time_left(data_out) - used;
                if (burst_spent + b_secs > burst_frac * bnb_left)
                  {
                    if (::highs::bilevel::util::hbs_env_on("HBS_FJ_DEBUG",
                                                           false))
                      std::fprintf(stderr,
                        "[fj-burst] gated: budget (%.2fs + %.2fs > "
                        "%.0f%% of %.1fs left)\n",
                        double(burst_spent), double(b_secs),
                        double(100 * burst_frac), double(bnb_left));
                    break;
                  }
              }
            const RealVector seed = best_full.empty()
              ? assemble_kkt_solution(xy, duals) : best_full;
            const Real inc = best;
            // fresh thread for the burst (scheduler rule)
            const auto burst_t0 = std::chrono::steady_clock::now();
            auto fut = std::async(std::launch::async,
              [this, &seed, inc, b_secs]
              { return r_.heur_.fj_->run(seed, inc, *r_.heur_.fj_polisher_, b_secs); });
            bool hit = false;
            try { hit = fut.get(); }
            catch (const std::exception&) {}
            burst_spent += std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - burst_t0).count();
            if (!hit)
              break;   // FJ dry: the alternation has converged
            ++improved;
            best = r_.heur_.fj_->best_obj();
            best_full = r_.heur_.fj_->best_full();
            if (bus)
              {
                RealVector bxy(best_full.begin(),
                                best_full.begin() + r_.data_.num_primal_vars);
                RealVector bd(best_full.begin() + r_.first_dual_var_idx_,
                               best_full.begin() + r_.first_dual_var_idx_
                                 + n_duals);
                bus->publish(best, bxy, bd);
              }
          }
        // the PADM instance is persistent (node runs reuse it):
        // leave it on the uniform path
        if (pw_set)
          r_.heur_.padm_problem_->clear_penalty_weights();
        if (improved > 0)
          {
            fc.obj = best;
            // The candidate now carries the LADDER's point, not fj-root's:
            // retag so an injection stars the fj-burst row (whose printed
            // objective is what the B&B received), not the stale fj-root
            // row.
            fc.tag = "[fj-burst]";
            fc.producer = HeurCandidate::Producer::kFj;
            if (best_full.empty())
              {
                fc.full.clear();
                fc.xy = std::move(xy);
                fc.duals = std::move(duals);
              }
            else
              fc.full = std::move(best_full);
            r_.heur_.record_heur_result({"fj-burst", true, best, elapsed()});
          }
      }

      void
      KktHeuristics::stratcut_diag(const char* where, const HighsCallbackOutput* data_out)
      {
        if (!::highs::bilevel::util::hbs_env_on("HBS_STRATCUT_DIAG", false))
          return;
        if (Dimension(data_out->mip_solution.size()) < r_.data_.num_primal_vars)
          return;
        if (std::string(where) == "node" && r_.heur_.sc_diag_nodes_ >= 20)
          return;
        bool structured = false;
        const Real viol = strategy_cuts::family_cut_violation(
          r_.model_, r_.data_, data_out->mip_solution, structured);
        if (!structured)
          {
            if (r_.heur_.sc_diag_nodes_ == 0)
              std::cout << "[stratcut-diag] family not present on this "
                           "instance\n";
            r_.heur_.sc_diag_nodes_ = 21;   // suppress further prints
            return;
          }
        std::cout << "[stratcut-diag] " << where
                  << " LP obj=" << data_out->objective_function_value
                  << " family-cut violation=" << viol
                  << (viol > Real(1e-6) ? "  (UNDER-SEPARATED)"
                                        : "  (at closure)") << "\n";
        if (std::string(where) == "node") ++r_.heur_.sc_diag_nodes_;
      }

      KktHeuristics::HeurCandidate
      KktHeuristics::padm_run_root(const HighsCallbackOutput* data_out, HeurBus* bus,
                    Real ladder_secs, int reserved_lanes,
                    Real min_cap,
                    const char* tag,
                    const char* row)
      {
        HeurManager::HeurRunning live_mark(r_.heur_, "PADM");
        HeurCandidate cand;
        cand.tag = tag;
        cand.producer = HeurCandidate::Producer::kPadm;
        if (Dimension(data_out->mip_solution.size()) != ::highs::bilevel::util::hgs_num_vars(r_.model_))
          return cand;  // no root point available

        const Index n_duals = r_.data_.num_ll_duals();
        RealVector root_duals(n_duals);
        for (Index k = 0; k < n_duals; ++k)
          root_duals[k] = data_out->mip_solution[r_.first_dual_var_idx_ + k];
        RealVector root_primals(r_.data_.num_primal_vars);
        for (Index v = 0; v < r_.data_.num_primal_vars; ++v)
          root_primals[v] = data_out->mip_solution[v];

        // Penalty policy: the root run OPENS LOW (standalone value 1, better
        // basins) and keeps the scale-aware value as the stall fallback; a
        // user -Q value pins both.  The scale-aware value buys fast
        // feasibility at the cost of freezing the first basin.
        // (2026-08-09 measurements: docs/heuristics.md)
        const bool user_penalty = r_.heur_.padm_opts_.initial_penalty > Real(0);
        Real penalty_auto = Real(0);
        if (!user_penalty)
          {
            Real ul_scale = Real(0);
            for (Count p = 0; p < r_.data_.cu.num_nonzeros(); ++p)
              ul_scale = std::max(ul_scale, std::fabs(r_.data_.cu.value(p)));
            for (Count p = 0; p < r_.data_.du.num_nonzeros(); ++p)
              ul_scale = std::max(ul_scale, std::fabs(r_.data_.du.value(p)));
            Real ll_scale = Real(0);
            for (Count p = 0; p < r_.data_.dl.num_nonzeros(); ++p)
              ll_scale = std::max(ll_scale, std::fabs(r_.data_.dl.value(p)));
            penalty_auto = Real(64) * std::max(Real(1), ul_scale)
              / std::max(Real(1), ll_scale);
          }
        Real penalty0 = user_penalty ? r_.heur_.padm_opts_.initial_penalty : Real(1);
        // Node runs keep the scale-aware start: node LP re-seeds are
        // genuinely near-complementary, where the low-penalty ramp would
        // only stall.
        r_.heur_.padm_penalty0_ = user_penalty ? penalty0 : penalty_auto;
        // fj_padm_ladder re-solves warmstart from an FJ-improved point, a
        // root-like basin search -- unlike node re-seeds they want the
        // penalty that actually opened the root run, not the scale-aware
        // node value; updated below if the stall rescue fires.
        r_.heur_.padm_ladder_penalty_ = penalty0;

        Real time_cap = r_.heur_.padm_opts_.time_limit;
        if (time_cap <= Real(0))
          {
            time_cap = r_.heur_.heur_pool_ > Real(0)
              ? r_.heur_.heur_pool_left()
              : Real(0.1) * r_.heur_.padm_opts_.bnb_time_limit;
            // `min_cap` is the caller's "no point exists yet" override: the
            // completions may have spent the whole soft pool without
            // producing anything, and a PADM run floored at 1 s is not an
            // attempt.  heur_budget still clamps it to the effort and the
            // wall clock actually left.
            time_cap = std::max(time_cap, min_cap);
          }
        time_cap = r_.heur_.heur_budget(time_cap, Real(1), data_out);

        // Deterministic budget denomination (HBS_DETERMINISTIC, default on):
        // the BUDGET is time_cap converted to synthetic ticks, and the
        // wall-clock limit is only the truncate-only OUTER deadline of the
        // solve (remaining -t budget), exactly like the node-level PADM run.
        // Handing time_cap itself to .time_limit made padm-root a race: on
        // a machine slower than the tick calibration the wall stop fires
        // first, and whether the run lands its feasible point before the
        // deadline depends on load / binary code layout (measured flip:
        // xuLarge1000-1, 119 vs 557 B&B nodes).
        const double budget_ticks = det_effort()
          ? double(time_cap) * det_ticks_per_sec()
          : 0.0;
        // LIVE wall, not the callback-entry snapshot: PADM is engine #2 or
        // later, so a cap built from d->running_time would be counted from a
        // clock that stopped before the engines ahead of it ran.
        const Real wall_cap = det_effort()
          ? std::max(Real(1), r_.heur_.wall_left(data_out))
          : time_cap;

        // Progress probe: abort a run that has closed ZERO ADM alternations.
        // A quarter of what PADM is about to be given, AND an absolute
        // ceiling -- the fraction alone is the wrong shape.
        //
        // The question the probe asks is "has the first alternation closed",
        // i.e. have two block LPs been solved.  That is a property of the
        // MODEL, not of the budget: no amount of extra allowance makes a
        // first alternation appear, and the cost of waiting for one is
        // absolute.  With the budget a fraction of the pool, the probe grew
        // with the pool and the dead runs got proportionally more expensive.
        // MEASURED on neos-5104907-jarama_0_100 (-t 300, second PADM block =
        // 672266 dual columns): iters=0 penalty_updates=0
        // improvement_rounds=0 either way -- 4.37 s from a small pool, 49.29 s
        // from a large one.  Identical verdict, 11x the price, and the new
        // soft pool would have made every large-budget run pay it.
        //
        // The ceiling only ever binds where the fraction was going to exceed
        // it, so on every instance whose old probe was under 10 s this is
        // bit-identical.  HBS_PADM_PROBE=0 disarms the probe;
        // HBS_PADM_PROBE_MAX=0 drops the ceiling.
        Real probe_frac = Real(0.25);
        if (const char* pf = std::getenv("HBS_PADM_PROBE"))
          probe_frac = Real(std::atof(pf));
        Real probe_max = Real(10);
        if (const char* pm = std::getenv("HBS_PADM_PROBE_MAX"))
          probe_max = Real(std::atof(pm));
        Real probe_secs = probe_frac * time_cap;
        if (probe_max > Real(0))
          probe_secs = std::min(probe_secs, probe_max);
        const double probe_ticks = probe_frac > Real(0)
          ? double(probe_secs) * det_ticks_per_sec()
          : 0.0;

        const auto padm_t0 = std::chrono::steady_clock::now();

        // --- Parallel PADM portfolio (threads>1): run n_workers diversified
        // instances concurrently, sharing a global incumbent; each worker's
        // improvement rounds cut against the portfolio-wide best. ---
        // Portfolio opt-in (HBS_PADM_PORTFOLIO=1), at any -j >= 2 and in
        // either tree mode: never measured under the parallel tree, pending
        // a decision to turn it on by default or remove it.  Off, PADM runs
        // as the single serial chain, as at -j 1.
        const bool portfolio_enabled =
          ::highs::bilevel::util::hbs_env_on("HBS_PADM_PORTFOLIO", false);
        // Reserve threads for the concurrently running side lanes (greedy,
        // FJ), so side-lanes + portfolio(j - reserved) = j threads total.
        const int n_workers = std::max(
            1, int(r_.heur_.padm_opts_.threads) - reserved_lanes);
        if (n_workers > 1 && portfolio_enabled)
          {
            // node-level PADM (fired later during the search) reuses the
            // persistent single instance, so build it here too.
            ensure_padm_problem();
            ensure_padm_portfolio(n_workers);
            using Portfolio = padm_heuristic::PadmPortfolio;
            HeurBus& shared = *bus;
            std::vector<typename Portfolio::Entry> entries(n_workers);
            for (int i = 0; i < n_workers; ++i)
              {
                // Diversify by worker over three INDEPENDENT binary axes, one
                // per bit of the worker index, so the first eight workers are
                // pairwise distinct by construction:
                //
                //   bit 0 (i%2)      penalty: low open / scale-aware
                //   bit 1 ((i/2)%2)  seed side: configured / flipped
                //   bit 2 ((i/4)%2)  ipm init: configured / toggled
                //
                // Axes TOGGLE rather than assign, so workers stay distinct
                // when the user has already flipped a default.
                // (collision history: docs/heuristics.md)
                const bool seed_primal = ((i / 2) % 2) ? !r_.heur_.padm_opts_.seed_primal
                                                       : r_.heur_.padm_opts_.seed_primal;
                const bool ipm = ((i / 4) % 2) ? !r_.heur_.padm_opts_.ipm_init
                                               : r_.heur_.padm_opts_.ipm_init;
                // penalty axis: even workers open low (better basins on
                // interdiction-type models), odd workers keep the
                // scale-aware start (the stall-proof fast-feasibility
                // fallback); a forced -Q value pins every worker.
                const Real worker_penalty = user_penalty ? penalty0
                  : ((i % 2) ? penalty_auto : Real(1));
                entries[i].problem = r_.heur_.padm_portfolio_problems_[i].get();
                // IPM-initialized lanes accrue NO synthetic ticks (the tick
                // clamp fires in HEkk::bailout, simplex only), so the
                // widened deterministic wall_cap would leave them bounded
                // only by the whole -t budget and Portfolio::run joins all
                // workers (review finding M2).  Keep the classic per-
                // heuristic cap for those lanes; the simplex lanes stay on
                // ticks + outer deadline.
                const Real lane_wall_cap = ipm ? time_cap : wall_cap;
                entries[i].options
                  .time_limit(IntValue(lane_wall_cap))
                  .tick_limit(budget_ticks)
                  .max_iteration(IntValue(r_.heur_.padm_opts_.max_iteration))
                  .initial_penalty_param(worker_penalty)
                  .terminate_first_feasible(r_.heur_.padm_opts_.mode == 1)
                  .objective_cut(r_.heur_.padm_opts_.mode == 3)
                  .ipm_init(ipm)
                  .compute_hpr_bound(false)
                  .probe_tick_limit(probe_ticks)
                  .strong_duality_error_tol(Real(1e-8));
                if (seed_primal)
                  entries[i].seed = [root_primals](typename Portfolio::Heur& h)
                    { h.warmstart_1st(root_primals); };
                else
                  entries[i].seed = [root_duals](typename Portfolio::Heur& h)
                    { h.warmstart_2nd(root_duals); };
              }
            Portfolio::run(entries, shared, double(ladder_secs));

            const Real padm_secs = std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - padm_t0).count();
            // read under the bus mutex: the FJ lane may still be publishing
            Real ub;
            RealVector s1, s2;
            const bool have_incumbent = shared.best(ub, s1, s2)
              && Index(s1.size()) >= r_.data_.num_primal_vars
              && Index(s2.size()) == n_duals;
            r_.heur_.record_heur_result(
              {row, have_incumbent, have_incumbent ? ub : Real(0),
               padm_secs});
            cand.secs = padm_secs;   // also without a point: the no-point cap
            // the portfolio's workers run on their own instances; charge
            // wall (-j >= 2 only, never deterministic at that boundary)
            cand.effort = padm_secs;
            if (!have_incumbent) return cand;
            cand.found = true;
            cand.obj   = ub;
            cand.secs  = padm_secs;
            cand.xy    = std::move(s1);
            cand.duals = std::move(s2);
            return cand;
          }

        // persistent: the value-function cut loop may have built the
        // instance already, and node runs re-invoke PADM on it, so all
        // later solves warm-start off the existing bases
        ensure_padm_problem();
        // greedy-first: a bilevel feasible point already exists, so PADM
        // starts in improvement mode -- seeded at that point and with the
        // 1st model cut below its value.  Publishing it to the bus makes
        // later improvement rounds cut against it too.
        const Real greedy_cut_rhs = r_.heur_.greedy_seed_obj_
          - Real(1e-4) * std::max(Real(1), std::fabs(r_.heur_.greedy_seed_obj_));
        if (r_.heur_.have_greedy_seed_)
          {
            r_.heur_.padm_problem_->add_or_update_objective_cut(greedy_cut_rhs);
            if (bus)
              bus->publish(r_.heur_.greedy_seed_obj_, r_.heur_.greedy_seed_xy_,
                           r_.heur_.greedy_seed_duals_);
          }
        // the retry constructs a fresh solver (PadmHeuristic::reset runs
        // only in the constructor -- a second solve() on the same object
        // would inherit the stall counters that caused the give-up)
        std::unique_ptr<PadmSolver> padm_up(new PadmSolver(*r_.heur_.padm_problem_));
        // Deterministic work of this call for cand.effort: the PADM
        // instance's cumulative simplex ticks, carried across the stall
        // rescue's rebuild of the instance.
        double padm_ticks = 0.0;
        double padm_ticks0 = r_.heur_.padm_problem_->synthetic_ticks();
        const auto padm_effort = [&](Real wall_secs) {
          const double t = padm_ticks
            + (r_.heur_.padm_problem_->synthetic_ticks() - padm_ticks0);
          return det_effort() ? Real(t / det_ticks_per_sec()) : wall_secs;
        };
        typename PadmSolver::Options padm_options;
        padm_options
          .time_limit(wall_cap)
          .tick_limit(budget_ticks)
          .max_iteration(IntValue(r_.heur_.padm_opts_.max_iteration))
          .initial_penalty_param(penalty0)
          .terminate_first_feasible(r_.heur_.padm_opts_.mode == 1)
          .objective_cut(r_.heur_.padm_opts_.mode == 3)
          .ipm_init(r_.heur_.padm_opts_.ipm_init)
          // bounding is the B&B host's job
          .compute_hpr_bound(false)
          .probe_tick_limit(probe_ticks)
          // the fork's addIncumbent tests each pair side against the MIP
          // feasibility tolerance, so only near-exact KKT points survive
          .strong_duality_error_tol(Real(1e-8));
        const auto padm_attempt = [&](PadmSolver& p) {
          // serial path feeds the bus too: improvements publish
          // incrementally so a parallel FJ lane can adopt them the moment
          // they exist
          if (bus)
            p.set_shared_incumbent(bus);
          if (r_.heur_.have_greedy_seed_)
            p.warmstart_1st(r_.heur_.greedy_seed_xy_);
          else if (r_.heur_.padm_opts_.seed_primal)
            p.warmstart_1st(root_primals);
          else
            p.warmstart_2nd(root_duals);
          p.solve(padm_options);
        };
        const auto padm_root_giveup = [&] {
          const Real padm_secs = std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - padm_t0).count();
          r_.heur_.record_heur_result({row, false, Real(0), padm_secs});
          cand.secs = padm_secs;   // the no-point cap charges it
          cand.effort = padm_effort(padm_secs);
          return cand;
        };
        try
          {
            padm_attempt(*padm_up);
            // Low-open stall fallback: rerun once from the scale-aware start
            // when the low open gave up in the MAX_PENALTY_PARAM_REACHED
            // stall -- the case this rescue exists for.  A TIME-OUT is
            // excluded: `best_upper_bound() >= 1e40` alone cannot tell the two
            // apart, and on a model too large to complete a single ADM
            // iteration inside the cap the rescue rebuilds the whole PADM
            // instance and burns a second full cap for nothing.
            // (measurements: docs/heuristics.md)
            if (!user_penalty && padm_up->best_upper_bound() >= Real(1e40) &&
                padm_up->status_code() ==
                  ::highs::bilevel::padm_heuristic::StatusCode::
                    MAX_PENALTY_PARAM_REACHED)
              {
                // The failed attempt poisoned the persistent instance
                // (re-solving on it reproduces the stall or hits numerical
                // trouble), so rebuild the problem outright; the rescue gets
                // the FULL original cap, clamped against the remaining B&B
                // budget.  The rebuild also hands node-level PADM a clean
                // instance.  (measured dead ends: docs/heuristics.md)
                const Real elapsed = std::chrono::duration<Real>(
                  std::chrono::steady_clock::now() - padm_t0).count();
                const Real rescue_cap = std::min(time_cap,
                  r_.heur_.bnb_time_left(data_out) - elapsed);
                if (::highs::bilevel::util::hbs_env_on("HBS_PADM_DEBUG",
                                                       false))
                  std::cerr << "[padm-root-dbg] stall give-up detected after "
                            << elapsed << "s, rescue at penalty="
                            << penalty_auto << " cap=" << rescue_cap << "s\n";
                if (rescue_cap >= Real(1))
                  {
                    // same denomination as the first attempt: budget in
                    // ticks (det mode), wall stays the outer deadline
                    padm_options
                      .initial_penalty_param(penalty_auto)
                      .time_limit(det_effort()
                        ? std::max(Real(1), r_.heur_.wall_left(data_out) - elapsed)
                        : rescue_cap)
                      .tick_limit(det_effort()
                        ? double(rescue_cap) * det_ticks_per_sec()
                        : 0.0);
                    // Build the replacement instance locally and only adopt
                    // it once fully built: if the rebuild throws, the old
                    // padm_problem_ must stay valid rather than end up null
                    // (else node-level PADM is silently disabled).
                    std::unique_ptr<PadmProblem> fresh(
                      new PadmProblem(r_.data_, RelaxationMode::LP_LP));
                    // output off regardless of -V, same rationale as
                    // ensure_padm_problem(): this is the NODE-level rebuild,
                    // the site that produced the 37 MB logs.
                    fresh->configure_models(IntValue(r_.heur_.padm_opts_.threads),
                                            false);
                    fresh->build_models();
                    apply_padm_integrality(*fresh);
                    apply_padm_dual_bounds(*fresh);
                    // the rebuild drops the greedy-first cut with the old
                    // instance; re-arm it or the rescue searches the uncut
                    // HPR and can only re-find the seeded point
                    if (r_.heur_.have_greedy_seed_)
                      fresh->add_or_update_objective_cut(greedy_cut_rhs);
                    padm_ticks += r_.heur_.padm_problem_->synthetic_ticks()
                                  - padm_ticks0;
                    padm_ticks0 = fresh->synthetic_ticks();
                    r_.heur_.padm_problem_ = std::move(fresh);
                    padm_up.reset(new PadmSolver(*r_.heur_.padm_problem_));
                    padm_attempt(*padm_up);
                    r_.heur_.padm_ladder_penalty_ = penalty_auto;
                  }
              }
          }
        catch (const highs::bilevel::util::DefaultException&)
          {
            return padm_root_giveup();
          }
        catch (const std::exception&)
          {
            return padm_root_giveup();
          }
        PadmSolver& padm = *padm_up;
        if (::highs::bilevel::util::hbs_env_on("HBS_PADM_DEBUG", false))
          std::cerr << "[padm-root-dbg] iters=" << padm.iteration()
                    << " penalty_updates=" << padm.penalty_updates()
                    << " improvement_rounds=" << padm.improvement_rounds()
                    << " exit=" << PadmSolver::exit_msg(padm.status_code())
                    << "\n";

        const Real padm_secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - padm_t0).count();
        // Pool draw: WALL seconds, matching the pool itself.
        //
        // This used to charge deterministic pseudo-seconds under det mode,
        // to keep heur_pool_left() machine-independent.  That made
        // heur_spent_ a sum of two different units -- greedy and the polish
        // charge steady_clock, PADM charged ticks -- compared against a pool
        // that is itself 0.05 * bnb_time_limit, i.e. WALL.  A wall-sized
        // pool cannot be drawn down by tick-denominated spending without a
        // conversion, and that conversion is the ~3x calibration tolerance
        // documented in determinism.md; the budget's MEANING then drifted
        // with machine speed on the engine that owns most of the survivals.
        //
        // The soft pool is a WALL-CLOCK OVERSHOOT DETECTOR: its whole job is
        // to notice that one heuristic ran long and stop the chain.  So it
        // is sized in wall, charged in wall, and compared in wall.
        //
        // Per-ENGINE caps stay TICK-denominated -- PADM's budget_ticks,
        // greedy's follower-LP budget, BilevelRounding::remaining() -- so
        // what an individual heuristic is allowed to do remains
        // deterministic.  The handoff at heur_pool_left() -> padm_run_root's
        // time_cap is therefore a deliberate wall->tick conversion: the pool
        // says how much wall is left, the engine spends it as ticks, and the
        // charge-back above records what it actually cost in wall so the
        // pool keeps tracking reality.
        //
        // ACCEPTED COST (user decision, 2026-09-19): an engine finishing
        // just before or just after the soft budget can flip the chain's
        // stop on a wall read, so the chain length is not bit-deterministic
        // at that boundary.  HBS_DETERMINISTIC still governs every per-engine
        // budget; this is the one place the wall decides, and it decides a
        // stop, never an allowance.
        r_.heur_.charge_heur_spent(padm_secs);
        RealVector xy = padm.primal_solution();
        RealVector duals = padm.incumbent_solution_2nd();
        bool have_incumbent = padm.best_upper_bound() < Real(1e40)
          && Index(xy.size()) >= r_.data_.num_primal_vars
          && Index(duals.size()) == n_duals;
        r_.heur_.record_heur_result(
          {row, have_incumbent,
           have_incumbent ? padm.best_upper_bound() : Real(0), padm_secs});
        // secs also without a point: HBS_PADM_NOPOINT_CAP charges it
        cand.secs = padm_secs;
        cand.effort = padm_effort(padm_secs);
        if (!have_incumbent)
          return cand;
        // option B (FJ-burst basin hopping) moved to fj_padm_ladder: it now
        // fires only off a serial fj-root HIT, so PADM's own candidate step
        // carries no burst logic (and no dry-burst tax)
        cand.found = true;
        cand.obj   = padm.best_upper_bound();
        cand.secs  = padm_secs;
        cand.xy    = std::move(xy);
        cand.duals = std::move(duals);
        return cand;
      }

      bool
      KktHeuristics::greedy_compute_root(const HighsCallbackOutput* data_out)
      {
        HeurManager::HeurRunning live_mark(r_.heur_, "Completion");
        // Runs on the async lane.  greedy_secs_ is lane-local until the
        // join (the caller reads it only through greedy_candidate, after
        // .get()); reset it here so an early bail-out cannot leave a STALE
        // time from a previous run for the join-side charge to re-bill.
        r_.heur_.greedy_secs_ = Real(0);
        if (!r_.heur_.greedy_)
          return false;
        if (Index(data_out->mip_solution.size()) < r_.data_.num_primal_vars)
          return false;

        const Real ub = data_out->mip_primal_bound;
        const Real incumbent =
          (std::fabs(ub) < Real(1e30)) ? ub : Real(1e300);

        std::vector<Real> leader(r_.data_.ul_num_primal_vars, Real(0));
        for (Index v = 0; v < r_.data_.ul_num_primal_vars; ++v)
          leader[v] = data_out->mip_solution[v];
        // The published point carries the FOLLOWER coordinates too, and they
        // satisfy the lower-level rows at this very leader -- so they are a
        // feasible starting point for the follower LP, not a guess.  Hand
        // them over for the (cold) first follower solve; the engine ignores
        // them afterwards (see BilevelGreedy::set_warm_point).
        r_.heur_.greedy_->set_warm_point(std::vector<Real>(
          data_out->mip_solution.begin(),
          data_out->mip_solution.begin() + r_.data_.num_primal_vars));

        // BUDGET.  The COMPLETION is UNCAPPED: bounded by the wall deadline
        // (and the effort left) and by nothing else.  It is one follower LP
        // at one seed, so it cannot expand to fill a budget -- and a follower
        // LP cut off mid-solve yields NOTHING, which is the entire mechanism
        // behind the no-primal instances (`follower status 8`, then
        // `greedy-root --`).  Truncating it does not save work, it destroys
        // the work already done.  Its cost still ACCRUES to heur_spent_ --
        // on the MAIN thread at the join (greedy_candidate), not here: this
        // function runs on the async lane, and heur_spent_ is main-writer
        // only (see the field's note in heur_manager.h).
        // HBS_HEUR_COMPLETION_UNCAPPED=0 restores the pool draw.
        const bool uncapped_completion =
          ::highs::bilevel::util::hbs_env_on("HBS_HEUR_COMPLETION_UNCAPPED",
                                             true);
        const Real cap = uncapped_completion
          ? r_.heur_.heur_budget(r_.heur_.padm_opts_.bnb_time_limit, Real(1), data_out)
          : (r_.heur_.heur_pool_ > Real(0)
             ? r_.heur_.heur_budget(r_.heur_.heur_pool_left(), Real(1), data_out)
             : r_.heur_.heur_budget(Real(0.05) * r_.heur_.padm_opts_.bnb_time_limit,
                              Real(1), data_out));
        // Stop greedy the moment its point attains the root bound: the same
        // rule the phase applies between heuristics, applied inside the one
        // heuristic that would otherwise keep sweeping to fill its budget.
        Real gap_tol = Real(1e-4);
        r_.model_.getOptionValue("mip_rel_gap", gap_tol);
        const Real target =
          (std::fabs(r_.heur_.root_dual_bound_) < Real(1e30))
            ? r_.heur_.root_dual_bound_
                + gap_tol * std::max(Real(1), std::fabs(r_.heur_.root_dual_bound_))
            : -std::numeric_limits<Real>::infinity();
        const auto t0 = std::chrono::steady_clock::now();
        // A throw out of run() used to unwind across the std::async and get
        // discarded by the caller's `catch (...) {}`, leaving greedy_secs_ at
        // its initial 0 -- so a hard exception printed EXACTLY like an honest
        // "ran, found nothing": `greedy-root -- 0.0000`.  That is what hid
        // the -inf seed bug on satellites2-40_0_100.  Catch it where the
        // timing lives, and say so on stderr (CoutSilencer only redirects
        // cout).
        // Hard wall deadline for greedy's LPs: whatever the solver itself has
        // left.  `cap` is tick-denominated and HiGHS enforces against a wall
        // clock, so without this the LPs are never bounded by the real
        // remaining time (see BilevelGreedy::set_wall_deadline).
        r_.heur_.greedy_->set_wall_deadline(r_.heur_.wall_left(data_out));
        bool found = false;
        try
          {
            found = r_.heur_.greedy_->run(leader, incumbent, cap, &r_.heur_.greedy_cancel_,
                                    target);
          }
        catch (const std::exception& e)
          {
            std::cerr << "[greedy-root] aborted by exception: " << e.what()
                      << "\n";
            found = false;
          }
        r_.heur_.greedy_secs_ = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        return found;
      }

      KktHeuristics::HeurCandidate
      KktHeuristics::greedy_candidate(bool found, const char* tag,
                        const char* row)
      {
        HeurCandidate c;
        c.tag = tag;
        c.producer = HeurCandidate::Producer::kGreedy;
        c.secs = r_.heur_.greedy_secs_;
        // The lane's pool charge lands HERE: every lane join is followed by
        // exactly one greedy_candidate call on the main thread, so this is
        // once per run, after the future's synchronization, and it cannot
        // race the seed-pass rewind (greedy_compute_root resets greedy_secs_
        // on entry, so a bailed-out lane charges 0).
        r_.heur_.charge_heur_spent(r_.heur_.greedy_secs_);
        if (!r_.heur_.greedy_)
          return c;
        const Real obj = found ? r_.heur_.greedy_->best_obj() : Real(0);
        r_.heur_.record_heur_result({row, found, obj, r_.heur_.greedy_secs_});
        // The completion's own accounting, on stderr: CoutSilencer swallows
        // cout on this path.
        if (::highs::bilevel::util::hbs_env_on("HBS_FC_DEBUG", false))
          std::cerr << "[greedy-root] seed=" << r_.heur_.greedy_->completion_seed()
                    << " coupling_rows=" << r_.heur_.greedy_->fc_num_elastic()
                    << " hpr=" << r_.heur_.greedy_->hpr_secs()
                    << "s total=" << r_.heur_.greedy_secs_ << "s\n";
        if (!found)
          return c;

        RealVector xy(r_.heur_.greedy_->best_primal().begin(),
                       r_.heur_.greedy_->best_primal().end());
        RealVector duals(r_.heur_.greedy_->best_duals().begin(),
                          r_.heur_.greedy_->best_duals().end());
        // NO SIGN GUESS.  This used to negate the whole dual vector and keep
        // whichever sign gave the smaller |strong-duality residual|.  That is
        // self-defeating three times over:
        //
        //  - it can only fire when the duals are NOT SD-consistent, i.e. on
        //    exactly the candidate the repair LP exists to rescue;
        //  - BilevelGreedy::extract_duals builds lambda >= 0 by construction
        //    (bound duals through max(0, +-rc), row duals as -y_H for the
        //    <=-normalised follower rows), so negating a vector with any
        //    strictly positive entry produces one that violates the KKT
        //    model's lambda >= 0 columns and is rejected at the
        //    user-solution gate;
        //  - the negation also undoes the C1.d aggregation extract_duals
        //    deliberately applied.
        //
        // Measured over 62 curated instances at TL 60 (50 greedy candidates):
        // the flip fired 0 times, and every one of the 50 dual vectors had a
        // strictly positive entry -- so the flipped vector would have been
        // inadmissible in all 50.  The guess was dead code carrying a live
        // hazard.  (backlog 4.3)
        c.found = true;
        c.obj   = obj;
        c.xy    = std::move(xy);
        c.duals = std::move(duals);
        return c;
      }

      void
      KktHeuristics::padm_run_node(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in)
      {
        node_heur_scaffold(
          r_.heur_.padm_opts_.node_freq > 0 && bool(r_.heur_.padm_problem_), data_out,
          "[padm-node]", r_.heur_.padm_node_secs_, r_.heur_.padm_node_runs_,
          r_.heur_.padm_node_seen_, r_.heur_.padm_node_backoff_, r_.heur_.padm_node_nonimp_,
          [] { return true; },  // no dedup: PADM re-seeds from every point
          [&](Real pool, Real& injected_obj) -> int {
            const Index n_duals = r_.data_.num_ll_duals();
            // node_duals is consumed only by the non-default dual seed side
            // (its other consumer, the node-pattern localization, was
            // removed), so build it lazily instead of on every cadence fire
            RealVector node_duals;
            if (!r_.heur_.padm_opts_.seed_primal)
              {
                node_duals.resize(n_duals);
                for (Index k = 0; k < n_duals; ++k)
                  node_duals[k] =
                    data_out->mip_solution[r_.first_dual_var_idx_ + k];
              }
            RealVector node_primals(r_.data_.num_primal_vars);
            for (Index v = 0; v < r_.data_.num_primal_vars; ++v)
              node_primals[v] = data_out->mip_solution[v];

            // pin the objective cut to the incumbent: any point PADM finds
            // below it is an improvement by construction
            const Real ub = data_out->mip_primal_bound;
            const bool have_ub = std::fabs(ub) < Real(1e30);
            if (have_ub)
              r_.heur_.padm_problem_->add_or_update_objective_cut(
                ub - Real(1e-4) * std::max(Real(1), std::fabs(ub)));

            const auto padm_t0 = std::chrono::steady_clock::now();
            PadmNodeSolver padm(*r_.heur_.padm_problem_);
            typename PadmNodeSolver::Options padm_options;
            // The wall-clock budget this run would have got.  The time limit
            // is frequently the binding stop, so deterministic mode must
            // REPLACE it with an equivalent budget (same seconds converted
            // to synthetic ticks) rather than drop it.
            // (measurement: docs/determinism.md)
            const Real padm_budget_secs =
              r_.heur_.heur_budget(pool - r_.heur_.padm_node_secs_, Real(1), data_out);
            padm_options
              .time_limit(IntValue(padm_budget_secs))
              .tick_limit(det_effort()
                ? padm_budget_secs * det_ticks_per_sec()
                : Real(0))
              .max_iteration(IntValue(20))
              .initial_penalty_param(r_.heur_.padm_penalty0_)
              .terminate_first_feasible(false)
              .objective_cut(false)
              .compute_hpr_bound(false)
              .strong_duality_error_tol(Real(1e-8));
            if (r_.heur_.padm_opts_.seed_primal)
              padm.warmstart_1st(node_primals);
            else
              padm.warmstart_2nd(node_duals);
            try
              {
                CoutSilencer silence;   // hide native PADM solver output
                padm.solve(padm_options);
              }
            catch (const std::exception&)
              {
                // Charge the pool anyway: returning without charging would
                // let a persistently-throwing node PADM burn wall time at
                // every cadence fire while never draining the pool meant to
                // stop it.  Capped at this run's budget: a throw before
                // resume() leaves ticks_used() covering the PERSISTENT
                // problem's whole tick history, and the cap keeps the charge
                // to this run's cost.
                const Real failed_raw =
                  Real(effort_secs(padm.ticks_used(), padm_t0));
                const Real failed_secs =
                  std::max(Real(0), std::min(failed_raw, padm_budget_secs));
                r_.heur_.padm_node_secs_ += failed_secs;
                ++r_.heur_.padm_node_runs_;
                return -1;  // aborted: no cadence bookkeeping
              }

            // Charge the pool the work this run actually did, converted to
            // the seconds the pool is denominated in.  ticks_used() is
            // measured, proportional to real cost, and reproducible.
            // (flat-nominal-charge dead end: docs/determinism.md)
            const Real padm_secs = Real(effort_secs(padm.ticks_used(),
                                                    padm_t0));
            r_.heur_.padm_node_secs_ += padm_secs;
            ++r_.heur_.padm_node_runs_;

            const RealVector xy = padm.primal_solution();
            const RealVector& duals = padm.incumbent_solution_2nd();
            const bool improved = padm.best_upper_bound() < Real(1e40)
              && (!have_ub || padm.best_upper_bound() < ub)
              && Index(xy.size()) >= r_.data_.num_primal_vars
              && Index(duals.size()) == n_duals;
            bool injected = false;
            if (improved)
              injected = inject_padm_point(xy, duals, data_in, "[padm-node]");
            injected_obj = padm.best_upper_bound();
            return injected ? 1 : 0;
          });
      }


      bool
      KktHeuristics::inject_padm_point(const RealVector& xy, const RealVector& duals,
                          HighsCallbackInput* data_in, const char* tag)
      {
        // Integer columns: a fractional point would pass setSolution (kOk
        // means "recorded", not "feasible") and be rejected later by
        // solutionFeasible.  It is a PRIMAL fault, out of the dual repair's
        // reach, so refusing it here can never discard a rescuable point --
        // and it saves the certification.
        data_in->user_solution_source = source_for_tag(tag ? tag : "");
        if (!point_integral(xy))
          {
            std::cout << tag << " point fractional on the model's integer "
                      << "columns; skipping injection\n";
            return false;
          }

        RealVector sol = assemble_kkt_solution(xy, duals);

        // Diagnostic (HBS_PADM_DEBUG): how far the candidate's DUAL block
        // falls outside the KKT model's dual column bounds.  A nonzero count
        // here is the user-solution gate's "bound = ..." violation before it
        // happens, attributed to PADM -- the measurement that says whether
        // apply_padm_dual_bounds is doing anything on this instance.
        if (::highs::bilevel::util::hbs_env_on("HBS_PADM_DEBUG", false))
          {
            const Index n_duals = r_.data_.num_ll_duals();
            // split the misses by cause: a column LL presolve PINNED to 0 vs
            // any other dual-block tightening (C3 FBBT ubs, the closed form,
            // the SD-exact/capacity M_v, Slater).  Both are adopted by
            // apply_padm_dual_bounds; the split says which source was biting.
            std::vector<char> is_pin(n_duals, 0);
            for (Index k : r_.ll_presolve_.pinned_dual_ids())
              if (k >= 0 && k < n_duals) is_pin[k] = 1;
            Index n_viol = Index(0), n_viol_pin = Index(0);
            Real  max_viol = Real(0);
            for (Index k = 0; k < n_duals; ++k)
              {
                const Index col = r_.first_dual_var_idx_ + k;
                const Real v = std::max(
                  ::highs::bilevel::util::hgs_lb(r_.model_, col) - sol[col],
                  sol[col] - ::highs::bilevel::util::hgs_ub(r_.model_, col));
                if (v > Real(1e-9))
                  {
                    ++n_viol;
                    if (is_pin[k]) ++n_viol_pin;
                    max_viol = std::max(max_viol, v);
                  }
              }
            std::cout << tag << " dual-bound check: " << n_viol
                      << " column(s) out of bounds (" << n_viol_pin
                      << " LL-presolve pins), max " << max_viol << "\n";
          }

        // No report on a negative verdict.  trySolution now runs the full
        // certification gate, and that gate already emits the ONLY useful
        // description of the failure -- the "User-supplied solution has ...
        // violations: bound / integrality / row / complementarity (dual
        // re-derivation: ...)" warning, with the actual numbers, from
        // HighsMipSolverData.  A second line here says less than that one and
        // describes a condition that no longer exists: it read "HiGHS rejected
        // the solution vector" back when this call was setSolution, which
        // merely RECORDED the point and could only fail on a malformed vector.
        return data_in->trySolution(HighsInt(sol.size()), sol.data());
      }

      void
      KktHeuristics::split_kkt_solution(const RealVector& full,
                         RealVector& xy, RealVector& duals) const
      {
        const Index n_primal = r_.data_.num_primal_vars;
        const Index n_duals = r_.data_.ll_num_primal_constraints
          + r_.data_.ll_num_var_with_lb + r_.data_.ll_num_var_with_ub;
        if (Index(full.size()) < r_.first_dual_var_idx_ + n_duals)
          { xy.clear(); duals.clear(); return; }
        xy.assign(full.begin(), full.begin() + n_primal);
        duals.assign(full.begin() + r_.first_dual_var_idx_,
                     full.begin() + r_.first_dual_var_idx_ + n_duals);
      }

      KktHeuristics::RealVector
      KktHeuristics::assemble_kkt_solution(const RealVector& xy, const RealVector& duals)
      {
        RealVector sol(::highs::bilevel::util::hgs_num_vars(r_.model_), Real(0));
        for (Index v = 0; v < r_.data_.num_primal_vars; ++v)
          sol[v] = xy[v];
        const Index n_duals = r_.data_.num_ll_duals();
        for (Index k = 0; k < n_duals; ++k)
          sol[r_.first_dual_var_idx_ + k] = duals[k];

        // HBS_SD_EXACT fired: there are no complementarity slack columns to
        // fill (add_complementarity_pairs()'s sd_exact_mode_ early-out), so
        // instead fill the u_v McCormick columns directly from the incoming
        // xy/duals -- no LP solve, no side model (see add_exact_sd_row()).
        if (r_.sd_exact_mode_)
          {
            for (Index r = 0; r < (Index) r_.sd_exact_links_by_row_.size(); ++r)
              {
                const SdExactLink& link = r_.sd_exact_links_by_row_[r];
                if (link.u_col < 0) continue;
                sol[link.u_col] = std::max(Real(0), duals[r] - link.M * xy[link.x_col]);
              }
          }
        // else: no slack columns exist (bound pairs sit on y directly) and
        // the model carries no z auxiliaries (the static lin_sd block is
        // deleted), so the primal and dual copies above are the whole point.

        return sol;
      }

      bool
      KktHeuristics::attr_on()
      {
        static const bool v =
          ::highs::bilevel::util::hbs_env_on("HBS_HEUR_ATTR", false)
          || ::highs::bilevel::util::hbs_env_on("HBS_HEUR_INJECT_DEBUG",
                                                false);
        return v;
      }

      void
      KktHeuristics::emit_attribution(const char* phase, Real entry_bound, size_t from) const
      {
        if (!attr_on())
          return;
        const auto num = [](Real v) {
          std::ostringstream os;
          if (!(std::fabs(v) < Real(1e30)))
            os << "inf";
          else
            os << std::setprecision(10) << double(v);
          return os.str();
        };
        Real best_before = std::fabs(entry_bound) < Real(1e30)
          ? entry_bound : Real(1e300);
        const Real entry = best_before;
        for (size_t i = from; i < r_.heur_.heur_results_.size(); ++i)
          {
            const auto& h = r_.heur_.heur_results_[i];
            const Real obj = h.has_obj ? h.obj : Real(1e300);
            const char* verdict = "NONE";
            if (h.has_obj)
              {
                if (!(std::fabs(entry) < Real(1e30))) verdict = "CREATED";
                else if (obj < entry)                 verdict = "IMPROVED";
                else                                  verdict = "DOMINATED";
              }
            const Real d_entry = (h.has_obj && std::fabs(entry) < Real(1e30))
              ? entry - obj : Real(1e300);
            const Real d_best =
              (h.has_obj && std::fabs(best_before) < Real(1e30))
              ? best_before - obj : Real(1e300);
            std::cerr << "[heur-attr] phase=" << phase
                      << " engine=" << h.name
                      << " secs=" << std::setprecision(6) << double(h.secs)
                      << " found=" << (h.has_obj ? 1 : 0)
                      << " obj=" << num(obj)
                      << " verdict=" << verdict
                      << " entry=" << num(entry)
                      << " best_before=" << num(best_before)
                      << " d_entry=" << num(d_entry)
                      << " d_best=" << num(d_best)
                      << "\n";
            if (h.has_obj && obj < best_before)
              best_before = obj;
          }
      }

      // Row label for the log.  The INTERNAL tags (greedy-root, round-cand,
      // padm-alt, ...) stay exactly as they are -- env knobs, docs, the
      // attribution diagnostics and every benchmark script key on them -- but
      // what the tags name is the mechanism, so the table says that instead:
      // the greedy lane COMPLETES a leader assignment into a bilevel-feasible
      // point, round-cand POLISHES such a point by decoding its sigma and
      // re-solving LP(sigma) (it is not a rounding of the LP relaxation; those
      // lanes were culled), and PADM is PADM.  The suffix names the pass.
      std::string
      KktHeuristics::display_heur_name(const std::string& tag)
      {
        auto suffix = [&](const char* base, const char* pass) {
          return std::string(base) + (pass[0] ? std::string(" (") + pass + ")"
                                              : std::string());
        };
        if (tag == "greedy-root")     return suffix("Completion", "");
        if (tag == "greedy-alt")      return suffix("Completion", "alt");
        if (tag == "greedy-sepa")     return suffix("Completion", "sepa");
        if (tag == "round-cand")      return suffix("Polish", "");
        if (tag == "round-cand-alt")  return suffix("Polish", "alt");
        if (tag == "round-cand-lane") return suffix("Polish", "lane");
        if (tag == "round-node")      return suffix("Polish", "nodes");
        if (tag == "padm-root")       return suffix("PADM", "");
        if (tag == "padm-alt")        return suffix("PADM", "alt");
        if (tag == "padm-node")       return suffix("PADM", "nodes");
        if (tag == "fj-root")         return suffix("Feasibility jump", "");
        if (tag == "fj-node")         return suffix("Feasibility jump", "nodes");
        if (tag == "fj-burst")        return suffix("Feasibility jump", "burst");
        if (tag == "dvs")             return suffix("Dual vertex search", "");
        if (tag == "dvs-rootlp")      return suffix("Dual vertex search", "root LP");
        if (tag == "dvs-lane")        return suffix("Dual vertex search", "lane");
        if (tag == "dvs-fallback")    return suffix("Dual vertex search", "fallback");
        return tag;  // anything new shows its tag rather than vanishing
      }

      // Which solution source a candidate's tag belongs to.  Mirrors
      // display_heur_name: the tags are the interface, the lanes are what the
      // log reports.  An unmapped tag keeps the generic user-solution source
      // rather than borrowing a letter that means something else.
      int
      KktHeuristics::source_for_tag(const std::string& tag)
      {
        if (tag.rfind("[greedy", 0) == 0 || tag.rfind("greedy", 0) == 0)
          return kSolutionSourceBilevelCompletion;
        if (tag.rfind("[round", 0) == 0 || tag.rfind("round", 0) == 0)
          return kSolutionSourceBilevelPolish;
        if (tag.rfind("[padm", 0) == 0 || tag.rfind("padm", 0) == 0)
          return kSolutionSourceBilevelPadm;
        if (tag.rfind("[dvs", 0) == 0 || tag.rfind("dvs", 0) == 0)
          return kSolutionSourceBilevelVertex;
        return kSolutionSourceUserSolution;
      }

      void
      KktHeuristics::print_heuristics_table()
      {
        if (r_.heur_.heur_results_.empty())
          return;
        const std::ios_base::fmtflags f = std::cout.flags();
        const std::streamsize p = std::cout.precision();
        // A row of the Root block whose value is a small table (shape:
        // bilevel/data/log_layout.hpp): the label sits in the block's label
        // column, the per-heuristic rows one level deeper, and the injection
        // marker takes the two columns before them -- it belongs to the row it
        // marks, and as a trailing "used" column it was a header-width of
        // mostly-empty space.
        namespace lg = ::highs::bilevel::util;
        std::cout << lg::log_row(
          "Heuristics",
          lg::log_dim(std::string(7, ' ') + "objective   time(s)"));
        // Ten significant digits for the objective, not four decimals: the
        // value printed here is the one a reader (or a log parser) matches
        // against the final primal in the report, which carries full
        // precision.  At four decimals a root incumbent that IS the reported
        // optimum reads as different from it -- 2155.7370 vs 2155.73700787 --
        // and ownership of the primal becomes unprovable from the log.
        auto num = [](double v, int prec, bool fixed) {
          std::ostringstream os;
          if (fixed) os << std::fixed;
          os << std::setprecision(prec) << v;
          return os.str();
        };
        // The star marks the candidate the manager actually INJECTED (the
        // one the B&B received as first incumbent), not the lowest
        // objective: an uninjectable fractional candidate can carry a
        // relaxation-grade objective no feasible point beats.
        for (const auto& h : r_.heur_.heur_results_)
          {
            const bool injected = h.name == r_.heur_.injected_heur_;
            std::cout << "  " << (injected ? lg::log_accent("*")
                                           : std::string(" "))
                      << " " << std::left << std::setw(17)
                      << display_heur_name(h.name) << std::right
                      << std::setw(16)
                      << (h.has_obj ? num(h.obj, 10, false) : std::string("--"))
                      << std::setw(10) << num(h.secs, 4, true) << "\n";
          }
        std::cout.flags(f);
        std::cout.precision(p);
      }

      void
      KktHeuristics::print_heuristics_summary() const
      {
        std::vector<std::pair<std::string, long long>> rows;
        for (const auto& h : r_.heur_.heur_results_)
          rows.push_back({h.name, 1});
        if (r_.heur_.padm_node_runs_)
          rows.push_back({"padm-node", (long long)r_.heur_.padm_node_runs_});
        if (r_.heur_.round_node_runs_)
          rows.push_back({"round-node", (long long)r_.heur_.round_node_runs_});
        if (r_.heur_.fj_node_runs_)
          rows.push_back({"fj-node", (long long)r_.heur_.fj_node_runs_});
        if (rows.empty()) return;
        long long total = 0;
        for (const auto& r : rows) total += r.second;
        namespace lg = ::highs::bilevel::util;
        std::cout << lg::log_row("Heuristics", std::to_string(total));
        // Name first, count second.  "1 (Completion (alt))" nested the pass
        // inside the count's own parentheses and read as one garbled label.
        // Same names as the root table -- one vocabulary per log.
        for (const auto& r : rows)
          {
            const std::string nm = display_heur_name(r.first);
            std::cout << "    " << std::left << std::setw(lg::kLogLabel - 2)
                      << nm
                      << ((int)nm.size() >= lg::kLogLabel - 2 ? " " : "")
                      << r.second << "\n";
          }
      }

      // ---- KktReformulation forwarders that construct KktHeuristics -------
      // These two member bodies moved out of kkt_reformulation.hpp: that
      // header now only forward-declares KktHeuristics (for the friend
      // declaration), so its inline bodies could no longer construct the
      // complete type.  Here both types are complete.

      void
      KktReformulation::HeurHookAdapter::runHeuristics(
          HighsMipHeuristicCallPoint call_point,
          const HighsCallbackOutput& data_out,
          HighsCallbackInput& data_in)
      {
        // A heuristic failing must never propagate into the MIP search.
        // This is the ONLY frame between the handlers and
        // HighsMipSolverData::queryExternalSolution: run_heuristics is a
        // bare switch and the four handlers all do throwing work
        // (build_models, ensure_padm_problem, build_polish, allocations),
        // so without this an out-of-memory in a heuristic unwinds through
        // the middle of the search with the certifier armed and the node
        // stack live.  Swallowed LOUDLY -- a silent catch would turn a
        // reproducible failure into "the heuristics just never fire".
        //
        // Deliberately NOT cleared here: data_in.user_has_solution.
        // Clearing it would throw away a point an EARLIER producer armed
        // just because a later one failed.  Safe to leave armed because
        // the CONSUMER certifies -- queryExternalSolution's tail runs
        // `if (!certifyUserSolution(data_in.user_solution)) return;` before
        // addIncumbent -- so even a half-written vector from a producer
        // that threw mid-setSolution is rejected there, not trusted.
        // NB the arming itself carries no verdict: HighsCallbackInput::
        // setSolution sets user_has_solution unconditionally.  Do not add a
        // fast path that skips certification on the strength of this flag.
        try
          {
            KktHeuristics(*owner).run_heuristics(call_point, &data_out,
                                                 &data_in);
          }
        catch (const std::exception& e)
          {
            std::cerr << "[heur] call point " << int(call_point)
                      << " aborted: " << e.what()
                      << " -- search continues without it\n";
          }
        catch (...)
          {
            std::cerr << "[heur] call point " << int(call_point)
                      << " aborted: unknown exception"
                      << " -- search continues without it\n";
          }
      }

      void
      KktReformulation::print_heuristics_summary() const
      {
        KktHeuristics(const_cast<KktReformulation&>(*this))
          .print_heuristics_summary();
      }

  } // namespace core
} // namespace highs::bilevel
