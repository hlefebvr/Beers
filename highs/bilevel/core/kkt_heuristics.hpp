// -----------------------------------------------------------------------------
/// @file
/// @brief  Heuristics orchestration for the KKT reformulation, driven by
///         the MIP core through HighsMipHeuristicHook (run_heuristics):
///         the root portfolio (PADM portfolio, greedy follower-response,
///         LP-point rounding, Feasibility Jump, the FJ/PADM ladder) on the
///         first root LP point, the cheap per-separation-round lane, the
///         once-per-seed end-of-root re-run, the node-level re-fires with
///         their budget/backoff scaffolding, candidate injection/polish,
///         and the heur_results_ reporting.
///
///         Component class: KktHeuristics owns no state -- it holds a
///         reference to the KktReformulation it works on (which declares
///         friendship) and is instantiated ephemerally by the thin
///         forwarders that remain in KktReformulation, so every heuristic
///         entry point keeps its original signature and call sites.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_KKT_HEURISTICS_CCT
#define HIGHS_BILEVEL_KKT_HEURISTICS_CCT 1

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

// HiGHS types for the user-solution callback (PADM root heuristic)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-parameter"
#include "Highs.h"
#pragma clang diagnostic pop

#include "mip/HighsMipHeuristicHook.h"

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/core/bilevel_greedy.hpp>
#include <bilevel/core/bilevel_rounding.hpp>
#include <bilevel/core/bilevel_fj.hpp>
#include <bilevel/padm/padm_reformulation.hpp>
#include <bilevel/padm/padm_heuristic.hpp>
#include <bilevel/padm/padm_portfolio.hpp>
#include "bilevel/core/det_effort.hpp"

namespace highs::bilevel
{
  namespace core
  {
    using RelaxationMode = highs::bilevel::padm_heuristic::RelaxationMode;

    // The component works through the owner's members (friendship): all
    // heuristic state (padm_opts_, heur_results_, the node budgets and
    // backoffs, the cached PADM problems, greedy/rounding/FJ engines)
    // stays declared on the Reformulation, so the split moves CODE, not
    // data.  A class template so this header needs no complete
    // KktReformulation: bodies only instantiate from the forwarders inside
    // KktReformulation, where the type is complete.
    //
    // LIFETIME RULE: instances are EPHEMERAL temporaries built by the
    // forwarders.  Any lambda in these bodies that captures [this] captures
    // the temporary -- today every such lambda is consumed synchronously
    // within its own call (async futures .get() in scope, publish/snapshot
    // passed synchronously), which is why this is sound.  NEVER let one
    // escape the call (stored callback, detached thread): that is a
    // use-after-destroy.  Long-lived callbacks (setup_root_heuristics)
    // stay on KktReformulation for exactly this reason.
    template <class Reformulation>
    class KktHeuristics
    {
    public:
      explicit KktHeuristics(Reformulation& r) : r_(r) {}

      // the owner's vocabulary, so the moved bodies read unchanged
      using Real          = typename Reformulation::Real;
      using IntValue      = typename Reformulation::IntValue;
      using Dimension     = typename Reformulation::Dimension;
      using Count         = typename Reformulation::Count;
      using Index         = typename Reformulation::Index;
      using RealVector    = typename Reformulation::RealVector;
      using IndexVector   = typename Reformulation::IndexVector;
      using SparseVector  = typename Reformulation::SparseVector;
      using InstanceData  = typename Reformulation::InstanceData;
      using ComplPair     = typename Reformulation::ComplPair;
      using ComplKind     = typename Reformulation::ComplKind;
      using PadmProblem   = typename Reformulation::PadmProblem;
      using PadmSolver    = typename Reformulation::PadmSolver;
      using PadmNodeSolver = typename Reformulation::PadmNodeSolver;
      using GreedyHeuristic = typename Reformulation::GreedyHeuristic;
      using HeurCandidate = typename Reformulation::HeurCandidate;
      using SdExactLink   = typename Reformulation::SdExactLink;
      using HeurBus       = typename Reformulation::HeurBus;
      using CoutSilencer  = typename Reformulation::CoutSilencer;


      // The primal columns the B&B model carries as INTEGER after build --
      // exactly the structurally certified set (enable_sd_exact_mode's
      // binarize_linking_vars today, MIP-LP's integer upper level later),
      // which can be strictly smaller than the source file's integer
      // columns (e.g. only the LINKING leader vars certify, not the whole
      // leader).  model_ is the single source of truth here; reading source
      // integrality off data_ instead would over-constrain the heuristics
      // on instances where nothing certifies.
      std::vector<Index>
      certified_integer_primal_cols() const
      {
        std::vector<Index> cols;
        const HighsLp& lp = r_.model_.getLp();
        for (Index j = 0; j < Index(lp.integrality_.size()) &&
                          j < r_.data_.num_primal_vars; ++j)
          if (lp.integrality_[j] != HighsVarType::kContinuous)
            cols.push_back(j);
        return cols;
      }

      // Impose the certified integrality on PADM's 1st block, so the
      // alternation produces integer-feasible linking vars natively instead
      // of fractional points the injection gate discards.  DEFAULT, no knob.
      // (decision record 2026-08-04 + rationale: docs/heuristics.md)
      void
      apply_padm_integrality(PadmProblem& p) const
      {
        const std::vector<Index> cols = certified_integer_primal_cols();
        if (!cols.empty())
          p.impose_integrality(cols);
      }

      // Hand PADM's 2nd block the KKT model's DUAL COLUMN BOUNDS.
      //
      // PADM's 2nd block IS the lower-level dual block -- same ModelBuilder,
      // same InstanceData, offset 0 -- but it is built free-ranged, so it
      // knows none of the dual-column facts model_ has committed by the time
      // the heuristics run:
      //   * LL presolve's dual-side ZERO PINS (apply_dual_side: dead rows,
      //     released bounds, duality-fixed opposite sides, elastic lambda
      //     0-pins; apply_dominated: C1.d dominated ubs), and
      //   * FINITE upper bounds -- lambda_fbbt_commit's C3 stationarity
      //     FBBT, derive_and_apply_lambda_bounds' closed form,
      //     add_exact_sd_row's oracle/capacity M_v column bound, and
      //     compute_slater_dual_bounds under HBS_SLATER=apply.
      // Each says the model keeps ONE dual representative; a PADM candidate
      // carrying a discarded one is rejected at the user-solution gate on a
      // dual bound violation.  The repair LP can sometimes rebuild it, but
      // not always (its closure guard refuses on some models), and it is not
      // free either.
      //
      // WHOLESALE COPY rather than replaying the presolve appliers: the
      // appliers have side effects (they would double-count the presolve
      // statistics and re-decide the C1.d skips against the other model's
      // bounds, i.e. reintroduce the disagreement), and they cover only the
      // zero pins.  Reading the finished column bounds off model_ subsumes
      // every source above and picks up future ones for free.
      //
      // ORDERING: every one of those mechanisms runs inside build_model() or
      // the solver's setup phases, all of which complete before Highs::run()
      // and therefore before this callback-driven code builds any PADM
      // instance.  The bounds read here are final.
      //
      // SOUNDNESS SCOPE: some adopted bounds (the capacity/SD-exact M_v) are
      // optimality-valid, not globally valid -- they retain an optimum, not
      // every KKT point.  That is fine here because PADM's output is only
      // ever a CANDIDATE which addIncumbent re-certifies; see the fuller
      // note on PadmReformulation::restrict_dual_columns.
      //
      // Gate HBS_PADM_DUAL_BOUNDS, default on.
      void
      apply_padm_dual_bounds(PadmProblem& p) const
      {
        if (!::highs::bilevel::util::hbs_env_on("HBS_PADM_DUAL_BOUNDS", true))
          return;
        const Index n_duals = r_.data_.ll_num_primal_constraints
          + r_.data_.ll_num_var_with_lb + r_.data_.ll_num_var_with_ub;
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
      ensure_padm_problem()
      {
        if (r_.padm_problem_) return;
        r_.padm_problem_.reset(new PadmProblem(r_.data_, RelaxationMode::LP_LP));
        // same thread count as the host solve: HiGHS has one global thread
        // scheduler and a mismatching LP solve breaks later ones
        r_.padm_problem_->configure_models(IntValue(r_.padm_opts_.threads),
                                         r_.padm_opts_.verbose);
        r_.padm_problem_->build_models();
        apply_padm_integrality(*r_.padm_problem_);
        apply_padm_dual_bounds(*r_.padm_problem_);
      }

      // Build N distinct PADM problems for the root portfolio (cached). Each
      // solves its subproblems single-threaded (the portfolio uses the cores;
      // per-solve parallelism would oversubscribe).
      void
      ensure_padm_portfolio(int n)
      {
        if (Index(r_.padm_portfolio_problems_.size()) == Index(n)) return;
        r_.padm_portfolio_problems_.clear();
        for (int i = 0; i < n; ++i)
          {
            std::unique_ptr<PadmProblem> p(
              new PadmProblem(r_.data_, RelaxationMode::LP_LP));
            p->configure_models(IntValue(1), false);
            p->build_models();
            apply_padm_integrality(*p);
            apply_padm_dual_bounds(*p);
            r_.padm_portfolio_problems_.push_back(std::move(p));
          }
      }

      // ---- Solver-driven heuristic entry (HighsMipHeuristicHook) ----------
      //
      // The MIP core invokes run_heuristics at its native heuristic call
      // points (mip/HighsMipHeuristicHook.h), publishing the postsolved LP
      // point for each in data_out->mip_solution.  The user-solution
      // callback is no longer the mechanism -- KktReformulation installs an
      // adapter (heur_hook_) through Highs::setMipHeuristicHook -- but the
      // injection channel is unchanged: candidates go through
      // data_in->trySolution / setSolution with the solver's certifier
      // installed for the duration of the call.
      void
      run_heuristics(const HighsMipHeuristicCallPoint call_point,
                     const HighsCallbackOutput* data_out,
                     HighsCallbackInput* data_in)
      {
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

      // Two published points count as the same SEED when no coordinate
      // moved beyond the MIP feasibility tolerance -- the same test (and
      // tolerance) the publisher applies before offering an alternate root
      // point, so "the seed moved" means the same thing on both sides.
      bool
      seed_differs(const RealVector& a, const RealVector& b) const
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

      // kFirstRootLp: the full root portfolio, on the PLAIN root LP optimum
      // before any separation.  Once per solve -- a restart re-enters the
      // root and re-fires this call point, but the portfolio does not run
      // twice (the pre-hook behaviour of the end-of-root latch, kept).
      void
      root_lp_heuristics(const HighsCallbackOutput* data_out,
                         HighsCallbackInput* data_in)
      {
        if (r_.heur_root_done_)
          return;
        r_.heur_root_seed_ = data_out->mip_solution;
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
        r_.heur_root_attempted_ = true;
        root_portfolio_pass(data_out, data_in);
        r_.heur_root_done_ = true;
      }

      // kRootDone, the legacy end-of-root timing.  The portfolio has
      // normally already run at kFirstRootLp; "once" is deliberately once
      // per SEED, not once per solve: when root separation MOVED the root
      // point and the solver still has no incumbent, the portfolio gets a
      // second pass from the cut-strengthened vertex (that vertex is what
      // the pre-hook behaviour warm-started from, so instances whose
      // heuristics only succeed there keep succeeding).  With an incumbent,
      // or with an unmoved seed (the no-root-cuts default path), this is a
      // no-op and the solve pays nothing extra.
      void
      root_done_heuristics(const HighsCallbackOutput* data_out,
                           HighsCallbackInput* data_in)
      {
        root_done_portfolio(data_out, data_in);
        root_done_round2(data_out, data_in);
      }

      // The legacy end-of-root body, unchanged.
      void
      root_done_portfolio(const HighsCallbackOutput* data_out,
                          HighsCallbackInput* data_in)
      {
        if (!r_.heur_root_done_)
          {
            // defensive: kFirstRootLp did not fire (it publishes nothing
            // when the first root LP came back without a usable point)
            r_.heur_root_seed_ = data_out->mip_solution;
            r_.heur_root_attempted_ = true;   // before the pass, as above
            root_portfolio_pass(data_out, data_in);
            r_.heur_root_done_ = true;        // after the pass, as above
            return;
          }
        if (std::fabs(data_out->mip_primal_bound) < Real(1e30))
          return;   // an incumbent exists: the tree improves it from here
        if (!seed_differs(data_out->mip_solution, r_.heur_root_seed_))
          return;   // same root point: a second pass would replay the first
        r_.heur_root_seed_ = data_out->mip_solution;
        root_portfolio_pass(data_out, data_in);
      }

      // Deterministic fingerprint of a point, for the frozen-bounds control
      // arm below: FNV-1a over the raw bit patterns, so "the same point" means
      // bit-identical and nothing weaker.
      static unsigned long long
      vec_fingerprint(const RealVector& v)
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

      // HBS_ROUND2_DIFF: one line per rounding FIRE with the fingerprints of
      // its input and output, so the two round-relax fires can be compared
      // without a debugger.  See root_done_round2 for what the comparison is
      // for.  stderr: a CoutSilencer swallows cout on this path.
      static bool
      round2_diff_on()
      {
        static const bool v =
          ::highs::bilevel::util::hbs_env_on("HBS_ROUND2_DIFF", false);
        return v;
      }

      void
      round2_diff_line(const char* phase, const RealVector& in,
                       bool found, Real obj, const RealVector& out) const
      {
        if (!round2_diff_on())
          return;
        std::cerr << "[round2-diff] phase=" << phase
                  << " in=" << vec_fingerprint(in)
                  << " found=" << (found ? 1 : 0)
                  << " obj=" << std::setprecision(17) << double(obj)
                  << " out=" << (found ? vec_fingerprint(out) : 0ULL)
                  // the DIRECT test: the polish model's own bound state.
                  // Equal across two fires means the model saw nothing the
                  // root node proved in between -- which is the claim.
                  << " polish_bounds="
                  << (r_.rounding_ ? r_.rounding_->bounds_fingerprint() : 0ULL)
                  << "\n";
      }

      // ---- CHANGE 2: a SECOND round-relax at the END of the root node -----
      //
      // The rounding engine is the one the complementarity probe helps on BOTH
      // sides, and today it sees neither.
      //
      //   INPUT.  Its decode is "the smaller side wins".  Run on the root LP
      //   point re-solved under the probe-tightened domain, the proven sides
      //   sit AT their proven values, so the decode AGREES with the proof
      //   instead of guessing against it.  (round-cand gains nothing here:
      //   probing does not change the candidates it starts from.)
      //
      //   RESTRICTION.  bilevel_rounding's `src_` is the KKT model's Highs,
      //   not the MIP's live HighsLpRelaxation, and build_polish() copies its
      //   LP ONCE -- so the polish LP's bounds are frozen at build time and
      //   the probe's fixings, which live in getDomain(), never reach it.  A
      //   polish LP that carries them cannot wander onto a refuted side.
      //
      // WHY HERE and not earlier: both probes are incumbent-gated, so the end
      // of the root node is the first point in the solve at which the fixings
      // EXIST.  kRootDone is the call point that fires after the post-incumbent
      // evaluateRootLp re-solve the probe runs inside; the earlier root origins
      // are not even hook points.
      //
      // SOUNDNESS is not at risk either way: rounding validates by SOLVING the
      // polish LP and checking feasibility, and a feasible polish is an exact
      // bilevel-feasible point.  Applying fixings costs strength and time,
      // never correctness.  EXPECT the infeasible-polish count to JUMP --
      // cutoff-refuted fixings are valid only for IMPROVING solutions, so a
      // polish whose candidate is worse than the incumbent correctly goes
      // infeasible, which is a one-LP proof that nothing better lives there.
      // The existing "infeasible polish => discard" path already handles it.
      //
      // THREE knobs, and two of them are control arms rather than tuning:
      //   HBS_ROOT_ROUND2         run this at all (default 1)
      //   HBS_ROOT_ROUND2_POINT   feed the LIVE post-probe LP point (default
      //                           1); 0 feeds the same published point the
      //                           first fire got
      //   HBS_ROOT_ROUND2_BOUNDS  adopt the live domain (default 1); 0 leaves
      //                           the polish model's frozen bounds alone
      // With POINT=0 and BOUNDS=0 this fire is the FROZEN-BOUNDS CONTROL: same
      // input, same model, and its [round2-diff] line must match the first
      // fire's bit for bit.  If it ever does not, something DOES leak into the
      // polish model between the two call points and this whole design needs
      // revisiting.
      void
      root_done_round2(const HighsCallbackOutput* data_out,
                       HighsCallbackInput* data_in)
      {
        if (!r_.rounding_enabled_)
          return;
        if (!::highs::bilevel::util::hbs_env_on("HBS_ROOT_ROUND2", false))
          return;
        if (r_.root_round2_done_)
          return;   // once per solve, like the portfolio's own latch
        r_.root_round2_done_ = true;

        const Dimension nv = ::highs::bilevel::util::hgs_num_vars(r_.model_);
        const bool want_live =
          ::highs::bilevel::util::hbs_env_on("HBS_ROOT_ROUND2_POINT", true);
        const bool have_live_point =
          want_live && Dimension(data_out->mip_root_lp_point.size()) == nv;
        // POINT=0 replays the PORTFOLIO'S OWN SEED, not the point published
        // at this call point.  Those are different vectors -- kFirstRootLp
        // publishes firstlpsol and kRootDone publishes rootlpsol -- and a
        // control arm that changes the input is not a control arm.
        const RealVector& pt = have_live_point
          ? data_out->mip_root_lp_point
          : (!want_live && Dimension(r_.heur_root_seed_.size()) == nv
               ? r_.heur_root_seed_ : data_out->mip_solution);
        if (Dimension(pt.size()) != nv)
          return;   // no usable point published

        ensure_rounding();

        Count n_tight = 0;
        if (::highs::bilevel::util::hbs_env_on("HBS_ROOT_ROUND2_BOUNDS", true)
            && Dimension(data_out->mip_domain_col_lower.size()) == nv
            && Dimension(data_out->mip_domain_col_upper.size()) == nv)
          n_tight = r_.rounding_->adopt_domain(data_out->mip_domain_col_lower,
                                               data_out->mip_domain_col_upper);

        Real cap = Real(5);
        if (const char* s = std::getenv("HBS_ROUND_SECS"))
          cap = Real(std::atof(s));
        cap = r_.heur_budget(cap, Real(1), data_out);

        const size_t attr_from = r_.heur_results_.size();
        HeurCandidate c;
        c.tag = "[round-relax2]";
        const auto t0 = std::chrono::steady_clock::now();
        {
          CoutSilencer silence;
          // fresh thread: an aux solve on the engine thread hits the
          // thread-local scheduler mismatch (see polish_candidate)
          auto fut = std::async(std::launch::async,
            [this, &pt, cap] { return r_.rounding_->run(pt, cap); });
          try { c.found = fut.get(); }
          catch (const std::exception&) { c.found = false; }
          if (c.found)
            {
              c.obj  = r_.rounding_->best_obj();
              c.full = r_.rounding_->best_full();
              c.leader_optimal_on_pattern = true;
            }
        }
        c.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        round2_diff_line(have_live_point ? "root2-livept" : "root2-samept",
                         pt, c.found, c.obj, c.full);
        if (round2_diff_on())
          std::cerr << "[round2-diff] adopted_col_bounds=" << n_tight << "\n";

        r_.heur_results_.push_back(
          {"round-relax2", c.found, c.found ? c.obj : Real(0), c.secs});
        const Real entry = data_out->mip_primal_bound;
        std::vector<HeurCandidate> one;
        one.push_back(std::move(c));
        inject_best(one, data_in, entry);
        emit_attribution("root2", entry, attr_from);
        if (one.front().cert == HeurCandidate::Cert::kAccepted)
          {
            std::cout << "[heur-root2] injected " << one.front().tag
                      << " objective " << one.front().obj
                      << " at the end of the root node\n";
            data_in->user_printed_log = true;
          }
      }

      // kRootSepaRound: the cheap per-round lane, mirroring the native
      // randomizedRounding/shifting that run once per separation round.
      // The MIP side fires this only while no incumbent exists (the gate is
      // the throttle -- no cadence), so on any solve where the portfolio
      // already produced a point this never runs at all.  Producers: the
      // greedy follower COMPLETION and the LP-point rounding -- the two
      // whose cost is a handful of LP solves; PADM and FJ stay on the
      // one-shot portfolio passes.  A pair-side face dedup keeps a stalling
      // separation loop from paying twice for the same answer, and the
      // shared root pool -- re-grown with the separation work done so far,
      // same HBS_HEUR_POOL_K sizing -- bounds the lane's total spend.
      void
      sepa_round_heuristics(const HighsCallbackOutput* data_out,
                            HighsCallbackInput* data_in)
      {
        if (!r_.heur_root_attempted_)
          return;   // the portfolio owns the first shot -- its TURN, not its
                    // success: a portfolio that threw has still had it
        if (!r_.greedy_enabled_ && !r_.rounding_enabled_)
          return;
        if (Dimension(data_out->mip_solution.size())
            != ::highs::bilevel::util::hgs_num_vars(r_.model_))
          return;   // no point published
        // Same sizing as the portfolio pass, via the one shared formula: this
        // lane used to re-grow the pool with the root-work multiplier of its
        // own, so by the late separation rounds it disagreed with the pass
        // about how big the budget was.  With the fraction-of-limit pool the
        // re-grow is a no-op, which is the point.
        r_.heur_pool_ = std::max(r_.heur_pool_, r_.heur_pool_size(data_out));
        if (r_.heur_pool_ > Real(0) && r_.heur_pool_left() <= Real(0))
          return;
        ensure_rounding();
        const std::string key =
          r_.rounding_->decode_key(data_out->mip_solution);
        if (!r_.sepa_round_sigmas_.insert(key).second)
          return;   // face already tried at an earlier round
        r_.root_dual_bound_ = data_out->mip_dual_bound;
        std::vector<HeurCandidate> cands;
        // This lane APPENDS to heur_results_ (only the portfolio pass clears
        // it), so attribution has to start where the lane did.
        const size_t attr_from = r_.heur_results_.size();
        {
          CoutSilencer silence;
          if (r_.greedy_enabled_)
            {
              r_.greedy_cancel_.store(false);
              // fresh thread: aux solves must not run on the engine thread
              // (thread-local scheduler mismatch; see polish_candidate)
              auto gfut = std::async(std::launch::async,
                [this, data_out]
                { return greedy_compute_root(
                    data_out, GreedyHeuristic::Phase::COMPLETION); });
              bool gfound = false;
              try { gfound = gfut.get(); }
              catch (const std::exception&) { gfound = false; }
              cands.push_back(
                greedy_candidate(gfound, "[greedy-sepa]", "greedy-sepa"));
            }
          if (r_.round_relax_enabled_)
            {
              auto rfut = std::async(std::launch::async,
                [this, data_out]
                { return rounding_compute_root(data_out); });
              HeurCandidate rc;
              try { rc = rfut.get(); }
              catch (const std::exception&) {}
              rc.tag = "[round-sepa]";
              r_.heur_results_.push_back(
                {"round-sepa", rc.found, rc.found ? rc.obj : Real(0),
                 rc.secs});
              r_.heur_spent_ += rc.secs;
              cands.push_back(std::move(rc));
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

      // One full portfolio pass (PADM portfolio, greedy, rounding, FJ, the
      // alternate-seed re-runs, polish, injection, report table) from the
      // point published in data_out->mip_solution.  Callers own the latch
      // and the once-per-seed policy above.
      void
      root_portfolio_pass(const HighsCallbackOutput* data_out,
                          HighsCallbackInput* data_in)
      {
        stratcut_diag("root", data_out);
        r_.heur_results_.clear();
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
        const bool fj_par = r_.fj_enabled_ && parallel
          && r_.padm_opts_.threads >= 2
          && ::highs::bilevel::util::hbs_env_on("HBS_FJ_PAR", true);
        // greedy-first owns the greedy run itself (below), so the lane
        // machinery must not fire a second one
        const bool greedy_lane = r_.greedy_enabled_ && !r_.greedy_first_
          && (!fj_par || r_.padm_opts_.threads >= 3);
        HeurBus bus;
        const Real fj_cap = fj_time_cap(data_out);
        std::vector<HeurCandidate> cands;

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
        r_.root_dual_bound_ = data_out->mip_dual_bound;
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
          if (!(std::fabs(r_.root_dual_bound_) < Real(1e30)))
            return false;   // no usable bound: never short-circuit
          for (HeurCandidate& c : cands)
            if (c.found && candidate_integral(c)
                && c.obj - r_.root_dual_bound_
                     <= opt_gap_tol * std::max(Real(1), std::fabs(c.obj))
                && try_candidate(c, data_in))
              return true;
          return false;
        };
        bool stopped_at_bound = false;

        // The SOFT budget for the whole consecutive chain (see
        // r_.heur_pool_size).  A fraction of the user's time limit, not a
        // multiple of the root work: the budget exists to protect the TREE,
        // and how hard the root LP was says nothing about how much of the
        // limit the tree needs.
        r_.heur_spent_ = Real(0);
        r_.heur_pool_ = r_.heur_pool_size(data_out);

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
          if (!(std::fabs(r_.root_dual_bound_) < Real(1e30)))
            return true;                  // no bound: quality unjudgeable
          const Real gap = (best - r_.root_dual_bound_)
            / std::max(Real(1), std::fabs(best));
          return gap <= skip_gap;
        };
        bool chain_stop = false;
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
        const auto pass_t0 = std::chrono::steady_clock::now();
        const Real wall_at_entry = Real(data_out->running_time);
        const auto wall_left_now = [&]() {
          return r_.padm_opts_.bnb_time_limit - wall_at_entry
            - std::chrono::duration<Real>(
                std::chrono::steady_clock::now() - pass_t0).count();
        };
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
          if (r_.heur_all_)
            return false;
          if (!(r_.heur_pool_ > Real(0)))
            return false;                      // no pool: no stop
          if (r_.heur_spent_ < r_.heur_pool_)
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
          std::future<HeurCandidate> rfut, fjfut;
          r_.greedy_cancel_.store(false);
          if (greedy_lane && parallel)
            gfut = std::async(std::launch::async,
                              [this, data_out]
                              { return greedy_compute_root(data_out); });
          if (r_.round_relax_enabled_ && parallel)
            rfut = std::async(std::launch::async,
                              [this, data_out]
                              { return rounding_compute_root(data_out); });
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
          // (greedy_after_padm_, see the coupling gate in
          // kkt_reformulation.hpp for the two measured instances).  The two
          // engines are the same in either order; only the order changes.
          r_.have_greedy_seed_ = false;
          // Pool state at the start of the SEED-DEPENDENT block, so a
          // second seed pass (below) can be handed exactly the budget
          // the first one saw instead of the first one's leftovers --
          // otherwise the alternate pass's budget would depend on how
          // long the primary happened to take.
          const Real heur_spent_before_seed_pass = r_.heur_spent_;
          bool padm_found = false;

          const auto run_greedy_completion = [&]()
          {
            if (!(r_.greedy_first_ && r_.greedy_enabled_))
              return;
            r_.greedy_cancel_.store(false);
            // own thread: an aux solve on the engine thread hits the
            // thread-local scheduler mismatch (see polish_candidate)
            auto sfut = std::async(std::launch::async,
              [this, data_out]
              { return greedy_compute_root(
                  data_out, GreedyHeuristic::Phase::COMPLETION); });
            bool gfound = false;
            try { gfound = sfut.get(); }
            catch (const std::exception&) { gfound = false; }
            HeurCandidate gc = greedy_candidate(gfound);
            if (gc.found)
              {
                r_.have_greedy_seed_   = true;
                r_.greedy_seed_obj_    = gc.obj;
                r_.greedy_seed_xy_     = gc.xy;
                r_.greedy_seed_duals_  = gc.duals;
              }
            cands.push_back(std::move(gc));
          };

          const auto run_padm_primary = [&]()
          {
            if (r_.padm_opts_.mode == 0 || stopped_at_bound || chain_stop)
              return;
            // PADM runs UNCONDITIONALLY when the chain reaches it.  With no
            // point in hand it is also handed the whole remaining effort
            // rather than the pool leftovers -- the completions may have
            // spent the pool, but a run floored at 1 s is not an attempt.
            HeurCandidate pc = padm_run_root(
              data_out, &bus, fj_par ? fj_cap : Real(0),
              (greedy_lane && parallel ? 1 : 0) + (fj_par ? 1 : 0),
              have_point() ? Real(0) : r_.bnb_time_left(data_out));
            padm_found = pc.found;
            cands.push_back(std::move(pc));
          };

          if (r_.greedy_after_padm_)
            {
              run_padm_primary();
              // FIRST between-engine check: PADM is through.  Over budget
              // with a point -> the chain is done and the tree gets the
              // rest.  Over budget with nothing -> greedy still runs.
              chain_budget_check();
              if (!stopped_at_bound && !chain_stop)
                run_greedy_completion();
              stopped_at_bound = stopped_at_bound || heur_proves_optimal();
              // SECOND between-engine check: the completion is through.
              chain_budget_check();
            }
          else
            {
              run_greedy_completion();
              stopped_at_bound = heur_proves_optimal();
              // FIRST between-engine check: the completion is through.  Over
              // budget with a point -> the chain is done and the tree gets
              // the rest.  Over budget with nothing -> PADM still runs.
              chain_budget_check();
              run_padm_primary();
              // SECOND between-engine check: PADM is through.
              chain_budget_check();
            }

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
              const Real spent_primary = r_.heur_spent_;
              r_.heur_spent_ = heur_spent_before_seed_pass;
              // Save the primary pass's greedy seed: every consumer
              // downstream (fj_padm_ladder, node PADM) must keep seeing
              // it, so the alternate pass only borrows the slot.
              const bool  save_have = r_.have_greedy_seed_;
              const Real  save_obj  = r_.greedy_seed_obj_;
              RealVector  save_xy   = r_.greedy_seed_xy_;
              RealVector  save_du   = r_.greedy_seed_duals_;
              r_.have_greedy_seed_ = false;
              // Same order decision as the primary pass, for the same
              // reason: the alternate pass is the primary pass on a second
              // root point, and it is where the 933966 loss was actually
              // measured (padm-alt 25.45 s -> 3.37 s once greedy had gone
              // first and drawn the pool down).
              const auto run_greedy_alt = [&]()
              {
                if (!(r_.greedy_first_ && r_.greedy_enabled_))
                  return;
                r_.greedy_cancel_.store(false);
                auto afut = std::async(std::launch::async,
                  [this, &alt]
                  { return greedy_compute_root(
                      &alt, GreedyHeuristic::Phase::COMPLETION); });
                bool afound = false;
                try { afound = afut.get(); }
                catch (const std::exception&) { afound = false; }
                HeurCandidate ac = greedy_candidate(
                  afound, "[greedy-alt]", "greedy-alt");
                if (ac.found)
                  {
                    r_.have_greedy_seed_  = true;
                    r_.greedy_seed_obj_   = ac.obj;
                    r_.greedy_seed_xy_    = ac.xy;
                    r_.greedy_seed_duals_ = ac.duals;
                  }
                cands.push_back(std::move(ac));
              };
              const auto run_padm_alt = [&]()
              {
                if (r_.padm_opts_.mode == 0)
                  return;
                HeurCandidate ap = padm_run_root(
                  &alt, &bus, fj_par ? fj_cap : Real(0),
                  (greedy_lane && parallel ? 1 : 0) + (fj_par ? 1 : 0),
                  have_point() ? Real(0) : r_.bnb_time_left(data_out),
                  "[padm-alt]", "padm-alt");
                padm_found = padm_found || ap.found;
                cands.push_back(std::move(ap));
              };
              if (r_.greedy_after_padm_)
                {
                  run_padm_alt();
                  run_greedy_alt();
                }
              else
                {
                  run_greedy_alt();
                  run_padm_alt();
                }
              r_.have_greedy_seed_  = save_have;
              r_.greedy_seed_obj_   = save_obj;
              r_.greedy_seed_xy_    = std::move(save_xy);
              r_.greedy_seed_duals_ = std::move(save_du);
              // Charge BOTH passes to the pool (the alternate pass ran
              // on a rewound counter only so that its budget matched).
              r_.heur_spent_ =
                spent_primary
                + (r_.heur_spent_ - heur_spent_before_seed_pass);
            }

          // Greedy's bound-move SWEEP is the last resort, not the opener.
          // It only ever runs when PADM came back empty -- which is the
          // instance class it was added for -- so the families where PADM
          // answers instantly never pay for it.  Measured over the 61
          // curated instances that regressed in the 1-10s band: PADM won
          // the injection on nearly all of them in 0.006-0.016s while the
          // sweep cost 1.3-2.0s, and across all 434 there was not one
          // instance where PADM found a point and greedy did not.
          //
          // The sweep is the one engine that stays CAPPED (it is the search
          // that expands to fill whatever it is given: 2*|cand_| follower LPs
          // per committed move, and on jarama it spent 156.58 s re-deriving
          // greedy-root's own 54500.8814).  Its `!padm_found` gate is
          // deliberate and unchanged: completion feeds PADM as an improver,
          // and the sweep is the improver of last resort when PADM returns
          // nothing -- so it is NOT gated on "no point exists".
          chain_budget_check();
          if (r_.greedy_first_ && r_.greedy_enabled_
              && r_.greedy_sweep_enabled_ && !stopped_at_bound
              && !padm_found && !chain_stop
              && r_.heur_pool_left() > Real(0))
            {
              r_.greedy_cancel_.store(false);
              auto sfut = std::async(std::launch::async,
                [this, data_out]
                { return greedy_compute_root(
                    data_out, GreedyHeuristic::Phase::SWEEP); });
              bool sfound = false;
              try { sfound = sfut.get(); }
              catch (const std::exception&) { sfound = false; }
              cands.push_back(greedy_candidate(
                sfound, "[greedy-sweep]", "greedy-sweep"));
            }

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
                  for (const auto& r : r_.heur_results_)
                    if (r.name == "padm-root") padm_secs = r.secs;
                  const Real total = std::max(floor_s, mult * padm_secs);
                  const Real grace = std::max(Real(0), total - padm_secs);
                  if (gfut.wait_for(std::chrono::duration<double>(
                          double(grace))) != std::future_status::ready)
                    r_.greedy_cancel_.store(true);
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
              cands.push_back(greedy_candidate(gfound));
            }

          stopped_at_bound = stopped_at_bound || heur_proves_optimal();

          // Rounding is the last stretch of the chain, and it is the only
          // part of it outside the budget: both call sites sit AFTER the
          // final chain_budget_check() and test only rounding_enabled_ and
          // stopped_at_bound, so they run even where the chain has already
          // stopped -- measured on neos-5104907-jarama_0_100, where the
          // chain skipped padm-root to save 2.93 s and round-relax + the
          // polish below then spent 8.24 + 0.93 = 9.17 s anyway.  Their
          // wall does not accrue to heur_spent_ either, so the chain's own
          // "budget spent" line under-reports by exactly that.
          //
          // HBS_HEUR_ROUND_BUDGETED PUTS BOTH UNDER THE CHECK, AND SHIPS
          // OFF.  It is a diagnostic arm, not the intended design, because
          // the two call sites do DIFFERENT JOBS -- and they are ONE ENGINE
          // differing only in its INPUT, which is what the names now say
          // (they used to be round-root / round-polish, a call-SITE name
          // and a verb, neither of which is the distinction):
          //
          //   round-relax  runs on data_out->mip_solution, a RELAXATION
          //                point.  A pure PRODUCER.
          //   round-cand   loops over every found CANDIDATE and re-solves
          //                the leader objective over the region that
          //                candidate's own complementarity pattern
          //                defines.  The candidate is feasible for that
          //                region, so the polish can only match or beat
          //                it: a genuine IMPROVER, and unconditional is
          //                exactly what an improver should be.
          //
          // A blanket stop suppresses the improver along with the producer,
          // which is the wrong half.  So this knob exists to MEASURE the
          // tax (with HBS_HEUR_INJECT_DEBUG, which splits the two by who
          // actually won an injection and whether the win CREATED a first
          // point or IMPROVED an existing one) and the default stays at the
          // shipped behaviour until that split says what the real rule is.
          //
          // Note what the knob can and cannot reach: a parallel rounding
          // lane was launched before any candidate existed, so it is
          // already paid for and is joined either way.  Only the SEQUENTIAL
          // round-relax launch is skippable.
          const bool round_budgeted =
            ::highs::bilevel::util::hbs_env_on("HBS_HEUR_ROUND_BUDGETED",
                                               false);
          // Knob off => not even the CHECK runs.  chain_budget_check()
          // latches chain_stop, which the chain's closing log line reports,
          // so calling it unconditionally would change the output of a
          // default solve for a decision that default solve never makes.
          if (round_budgeted)
            chain_budget_check();
          const bool round_stop = round_budgeted && chain_stop;
          if (r_.round_relax_enabled_
              && (parallel || (!stopped_at_bound && !round_stop)))
            {
              HeurCandidate rc;
              if (parallel)
                {
                  // bounded by the rounding heuristic's own time cap
                  try { rc = rfut.get(); }
                  catch (const std::exception&) {}
                }
              else
                {
                  auto sfut = std::async(std::launch::async,
                    [this, data_out]
                    { return rounding_compute_root(data_out); });
                  try { rc = sfut.get(); }
                  catch (const std::exception&) {}
                }
              r_.heur_results_.push_back(
                {"round-relax", rc.found, rc.found ? rc.obj : Real(0),
                 rc.secs});
              // ...and under the knob it also ACCRUES, which it never did.
              // Being outside the budget was two things: never skipped, and
              // INVISIBLE -- the polish check below could not see the
              // 8.24 s that had just gone, and heur_spent_ carries into the
              // per-separation-round lane, which sizes itself from
              // heur_pool_left().  Tied to the same knob so that the
              // shipped default is inert here too, not merely un-skipped.
              if (round_budgeted)
                r_.heur_spent_ += rc.secs;
              cands.push_back(std::move(rc));

            }

          if (fj_par)
            {
              HeurCandidate fc;
              try { fc = fjfut.get(); }
              catch (const std::exception&) {}
              r_.heur_results_.push_back(
                {"fj-root", fc.found, fc.found ? fc.obj : Real(0),
                 fc.secs});
              cands.push_back(std::move(fc));

              // greedy filler at j == 2: FJ outranked it off its lane,
              // but an early FJ exit leaves budget -- spend a short
              // grace on greedy's completion, cancellable as usual
              if (r_.greedy_enabled_ && !greedy_lane)
                {
                  r_.greedy_cancel_.store(false);
                  auto sfut = std::async(std::launch::async,
                    [this, data_out]
                    { return greedy_compute_root(data_out); });
                  Real floor_s = Real(2);
                  if (const char* p = std::getenv("HBS_GREEDY_MIN_SECS"))
                    floor_s = Real(std::atof(p));
                  if (sfut.wait_for(std::chrono::duration<double>(
                          double(floor_s))) != std::future_status::ready)
                    r_.greedy_cancel_.store(true);
                  bool gfound = false;
                  try { gfound = sfut.get(); }
                  catch (const std::exception&) {}
                  cands.push_back(greedy_candidate(gfound));
                }
            }
          else if (r_.fj_enabled_ && r_.padm_opts_.threads >= 2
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

          // Candidate polish, after ALL lanes have joined (it owns the
          // rounding_ polish instance): decode the side assignment
          // from each found candidate's own (KKT-consistent) point and
          // re-optimize the leader over that face.  LP(sigma) contains
          // the candidate, so this is feasible by construction and can
          // only improve -- the polish frees x where the source
          // heuristic had it pinned.
          // Nothing to free once a candidate already sits on the root
          // bound.  The budget stop is the diagnostic arm only (see the
          // knob above): this is the IMPROVER of the pair, it can only
          // match or beat the candidate it polishes, and suppressing it is
          // the half of a blanket rounding stop that is hardest to justify.
          stopped_at_bound = stopped_at_bound || heur_proves_optimal();
          if (round_budgeted)
            chain_budget_check();
          if (r_.rounding_enabled_ && !stopped_at_bound
              && !(round_budgeted && chain_stop))
            {
              HeurCandidate pc = polish_candidate(cands, data_out);
              if (round_budgeted)
                r_.heur_spent_ += pc.secs;
              cands.push_back(std::move(pc));
            }
        }
        inject_best(cands, data_in, entry_primal_bound);
        print_heuristics_table();
        // Per-engine attribution (HBS_HEUR_ATTR), after the injection so
        // the two channels agree about who won.  heur_results_ was cleared
        // at the top of this pass, so the whole vector is this pass's.
        emit_attribution("root", entry_primal_bound, 0);
        if (stopped_at_bound)
          std::cout << "  (root bound " << r_.root_dual_bound_
                    << " attained: remaining root heuristics skipped)\n";
        else if (chain_stop)
          std::cout << "  (heuristic budget " << r_.heur_pool_
                    << "s spent (" << r_.heur_spent_ << "s), wall left "
                    << wall_left_now() << "s: chain stopped)\n";
        // Tell the MIP display we wrote a log block, so it re-prints the
        // tree-table header afterwards (section break) -- see
        // queryExternalSolution. Only when the table actually printed.
        data_in->user_printed_log = !r_.heur_results_.empty();
      }

      // kNode: the node-level re-fires (PADM re-solve / rounding polish /
      // FJ burst) on the published node LP point, HIGHS_USERSOL_NODE_FREQ
      // cadence -- the legacy Dive-origin body, unchanged.
      void
      node_heuristics(const HighsCallbackOutput* data_out,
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
        if (!r_.node_heur_off_ && r_.heur_clock(data_out) >= node_heur_start)
          {
            r_.node_heur_ran_this_call_ = false;
            r_.node_heur_improved_this_call_ = false;
            padm_run_node(data_out, data_in);
            round_run_node(data_out, data_in);
            fj_run_node(data_out, data_in);
            // Hard-stop bookkeeping: only genuine RUNS (past each
            // heuristic's budget/backoff/dedup guards) count toward the
            // dry streak; a callback where all three were skipped is not a
            // "dry pass".  An improvement resets the streak.
            if (r_.node_heur_dry_max_ > Count(0) && r_.node_heur_ran_this_call_)
              {
                if (r_.node_heur_improved_this_call_)
                  r_.node_heur_dry_streak_ = Count(0);
                else if (++r_.node_heur_dry_streak_ >= r_.node_heur_dry_max_)
                  {
                    r_.node_heur_off_ = true;
                    std::cout << "[node-heur] no improvement in "
                              << r_.node_heur_dry_streak_
                              << " consecutive node passes -- disabling "
                                 "node heuristics for the rest of the "
                                 "solve\n";
                  }
              }
          }
      }

      // Lazy construction of the shared rounding instance (mirrors
      // ensure_fj; FJ keeps its own polisher, see the note there).
      void
      ensure_rounding()
      {
        if (!r_.rounding_)
          r_.rounding_.reset(new rounding::BilevelRounding(
            r_.model_, r_.compl_pairs_, r_.compl_row_pairs_,
            r_.compl_at_upper_, r_.compl_bound_val_));
      }

      // Shared scaffold of the three node heuristics (padm/round/fj):
      // published-point check, cumulative wall pool (5% of the B&B limit),
      // skip cadence with exponential backoff after dry runs, and the
      // injected/dry bookkeeping plus the one-line report.  Engine-specific
      // work lives in two callables:
      //   prepare()             engine setup + dedup, run after the
      //                         pool/cadence gates; false = skip silently
      //                         (nothing charged, no cadence bookkeeping).
      //   invoke(pool, obj)     run the engine within its budget, charge
      //                         secs_acc, bump runs, attempt the injection.
      //                         Returns >0 injected (obj = injected
      //                         objective, for the log), 0 dry, <0 aborted
      //                         (pool charged, but NO backoff bookkeeping --
      //                         the padm throw path's semantics).
      template <typename Prepare, typename Invoke>
      void
      node_heur_scaffold(bool enabled, const HighsCallbackOutput* data_out,
                         const char* tag, Real& secs_acc, Count& runs,
                         Count& seen, Count& backoff, Count& nonimp,
                         Prepare prepare, Invoke invoke)
      {
        if (!enabled)
          return;
        if (Dimension(data_out->mip_solution.size())
            != ::highs::bilevel::util::hgs_num_vars(r_.model_))
          return;  // no point published for this dive
        const Real pool = Real(0.05) * r_.padm_opts_.bnb_time_limit;
        if (secs_acc >= pool || r_.node_heur_pool_exhausted())
          return;
        if ((++seen % backoff) != 0)
          return;
        if (!prepare())
          return;
        r_.node_heur_ran_this_call_ = true;  // committed to a real run
        const Real secs_before = secs_acc;
        Real injected_obj = Real(0);
        const int outcome = invoke(pool, injected_obj);
        if (outcome > 0)
          {
            r_.node_heur_improved_this_call_ = true;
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

      // Node-level rounding: decode sigma from the published node LP point
      // (argmin -- branching has already pinned many pair sides at nodes,
      // so the decode is well supported there) and polish against the
      // GLOBAL model; a feasible polish below the incumbent is a global
      // improvement (the node point is only the sigma source, so no
      // subtree-validity concern).  Budgeted like padm_run_node: cumulative
      // wall pool, exponential backoff after dry runs, and a sigma dedup so
      // revisiting the same face never pays a second LP.
      void
      round_run_node(const HighsCallbackOutput* data_out,
                     HighsCallbackInput* data_in)
      {
        node_heur_scaffold(
          r_.rounding_enabled_ && r_.round_nodes_enabled_, data_out,
          "[round-node]", r_.round_node_secs_, r_.round_node_runs_,
          r_.round_node_seen_, r_.round_node_backoff_, r_.round_node_nonimp_,
          [&] {
            ensure_rounding();
            // sigma dedup BEFORE paying the LP (decode-only, engine thread ok)
            const std::string key =
              r_.rounding_->decode_key(data_out->mip_solution);
            return r_.round_node_sigmas_.insert(key).second;
          },
          [&](Real pool, Real& injected_obj) -> int {
            Real cap = Real(1);
            if (const char* s = std::getenv("HBS_ROUND_NODE_SECS"))
              cap = Real(std::atof(s));
            cap = std::max(Real(0.1),
              std::min(cap, std::min(pool - r_.round_node_secs_,
                r_.bnb_time_left(data_out))));

            const auto t0 = std::chrono::steady_clock::now();
            // fresh thread: aux solves must not run on the engine thread
            // (thread-local scheduler mismatch; see polish_candidate)
            auto fut = std::async(std::launch::async,
              [this, data_out, cap]
              { return r_.rounding_->run(data_out->mip_solution, cap,
                                      /*kkt_consistent=*/true); });
            bool found = false;
            try { found = fut.get(); }
            catch (const std::exception&) {}
            const Real secs = det_effort()
              ? cap  // deterministic: charge the cap, not the measured wall
              : std::chrono::duration<Real>(
                  std::chrono::steady_clock::now() - t0).count();
            r_.round_node_secs_ += secs;
            ++r_.round_node_runs_;

            const Real ub = data_out->mip_primal_bound;
            const bool have_ub = std::fabs(ub) < Real(1e30);
            const bool improved = found
              && (!have_ub
                  || r_.rounding_->best_obj()
                       < ub - Real(1e-6) * std::max(Real(1), std::fabs(ub)));
            bool injected = false;
            if (improved)
              {
                const RealVector& full = r_.rounding_->best_full();
                // the real verdict, not "recorded": a point the gate turns
                // down must not be counted as an injection (it drives the
                // dry-run backoff below)
                injected = data_in->trySolution(HighsInt(full.size()),
                                                full.data());
              }
            injected_obj = r_.rounding_->best_obj();
            return injected ? 1 : 0;
          });
      }

      // Node-level FJ burst: seed a short pair-aware Feasibility Jump walk
      // from the published node LP point (branching has pinned pair sides,
      // so it is a well-supported basin), polish, and inject any strict
      // global improvement. The node point is only a seed -- FJ + polish
      // certify a fresh globally feasible bilevel point -- so no
      // subtree-validity concern, same as round_run_node. Budgeted
      // identically (cumulative wall pool, exponential backoff on dry runs,
      // node-pattern dedup). Inline on the engine thread; the FJ loop and
      // its polish LPs run on a fresh thread (scheduler rule). Reuses the
      // root FJ engine/polisher, which are idle by node time (the root
      // lanes joined before the B&B began diving).
      void
      fj_run_node(const HighsCallbackOutput* data_out,
                  HighsCallbackInput* data_in)
      {
        // (Warm-up time gate is applied once for all node heuristics in the
        // Dive-origin handler; see HBS_NODE_HEUR_START.)
        node_heur_scaffold(
          r_.fj_nodes_enabled_, data_out, "[fj-node]", r_.fj_node_secs_,
          r_.fj_node_runs_, r_.fj_node_seen_, r_.fj_node_backoff_,
          r_.fj_node_nonimp_,
          [&] {
            ensure_fj();
            // Node-pattern dedup BEFORE paying the burst (decode-only,
            // engine thread ok): revisiting the same pinned face never pays
            // twice.
            const std::string key =
              r_.fj_polisher_->decode_key(data_out->mip_solution);
            return r_.fj_node_sigmas_.insert(key).second;
          },
          [&](Real pool, Real& injected_obj) -> int {
            Real cap = Real(1);
            if (const char* s = std::getenv("HBS_FJ_NODE_SECS"))
              cap = Real(std::atof(s));
            cap = std::max(Real(0.1),
              std::min(cap, std::min(pool - r_.fj_node_secs_,
                r_.bnb_time_left(data_out))));

            // Arm the cutoff at the current incumbent so any FJ hit is a
            // strict improvement (mirrors fj_root's `inc`).
            const Real ub = data_out->mip_primal_bound;
            const bool have_ub = std::fabs(ub) < Real(1e30);
            const Real inc = have_ub ? ub : Real(1e300);

            const auto t0 = std::chrono::steady_clock::now();
            RealVector seed = data_out->mip_solution;
            auto fut = std::async(std::launch::async,
              [this, &seed, inc, cap]
              { return r_.fj_->run(seed, inc, *r_.fj_polisher_, cap); });
            bool found = false;
            try { found = fut.get(); }
            catch (const std::exception&) {}
            const Real secs = det_effort()
              ? cap  // deterministic: charge the cap (see round_run_node)
              : std::chrono::duration<Real>(
                  std::chrono::steady_clock::now() - t0).count();
            r_.fj_node_secs_ += secs;
            ++r_.fj_node_runs_;

            const bool improved = found
              && (!have_ub
                  || r_.fj_->best_obj()
                       < ub - Real(1e-6) * std::max(Real(1), std::fabs(ub)));
            bool injected = false;
            if (improved)
              {
                const RealVector& full = r_.fj_->best_full();
                // the real verdict, not "recorded" (see round_run_node)
                injected = data_in->trySolution(HighsInt(full.size()),
                                                full.data());
              }
            injected_obj = r_.fj_->best_obj();
            return injected ? 1 : 0;
          });
      }

      // A candidate is only worth OFFERING if it is integral on the KKT
      // model's integer columns (SD-exact binarized leader, MIP-LP integer
      // upper level): the certification gate rejects a fractional point, and
      // the dual re-derivation cannot save it (integrality is a primal
      // fault).  Checking it here just avoids paying for that verdict.
      // Duals are never integer, so a partial xy vector covers every integer
      // column it needs to.
      bool
      point_integral(const RealVector& v) const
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
      candidate_integral(const HeurCandidate& c) const
      {
        return point_integral(c.full.empty() ? c.xy : c.full);
      }

      // Hand one candidate to the MIP side's acceptance gate and record what
      // it said.  trySolution returns the REAL verdict -- the same
      // certification (feasibility, and the dual re-derivation that rescues a
      // point whose only fault is its dual block) that decides whether the
      // point becomes an incumbent -- and disarms a rejected point, so a no
      // here costs nothing and the next candidate still gets its chance.
      //
      // Note what this deliberately does NOT do: it never inspects the
      // candidate's bounds or rows itself to predict the answer.  Predicting
      // would throw away exactly the candidates the repair exists to rescue
      // (a heuristic that solves the follower on its own returns a dual that
      // need not respect this model's dual-side presolve pins, and is
      // accepted after re-derivation).  The one gate that IS applied up
      // front -- integrality, inside inject_padm_point -- is on the PRIMAL
      // side, which no repair can reach, so it cannot discard a rescuable
      // point.
      bool
      try_candidate(HeurCandidate& c, HighsCallbackInput* data_in)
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

      // Manager injection: try candidates best-objective-first until one is
      // ACCEPTED.  A candidate the gate turns down no longer consumes the
      // injection -- before trySolution existed, "recorded" was read as
      // "accepted", so the first candidate offered spent the slot even when
      // the MIP side went on to discard it, and every better candidate
      // behind it was lost with no signal back here.  Fractional candidates
      // are skipped up front (candidate_integral).  The injected lane is
      // recorded for the report table's "used" star, which now means the
      // point that was actually taken.
      void
      inject_best(std::vector<HeurCandidate>& cands,
                  HighsCallbackInput* data_in,
                  Real entry_bound = Real(1e300))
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
        std::sort(cands.begin(), cands.end(),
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
                // "[round-relax]" -> "round-relax" (table row name)
                r_.injected_heur_ = c.tag;
                if (r_.injected_heur_.size() >= 2 &&
                    r_.injected_heur_.front() == '[' &&
                    r_.injected_heur_.back() == ']')
                  r_.injected_heur_ =
                    r_.injected_heur_.substr(1, r_.injected_heur_.size() - 2);
                return;
              }
          }
      }

      // Polish every found candidate: assemble its full KKT vector, decode
      // sigma from it (argmin -- exact on a KKT-consistent point) and solve
      // LP(sigma); keep the best strict improvement over the incumbent
      // candidate set.  Main thread, after all compute futures.
      HeurCandidate
      polish_candidate(const std::vector<HeurCandidate>& cands,
                       const HighsCallbackOutput* data_out)
      {
        HeurCandidate pc;
        pc.tag = "[round-cand]";
        // The improvement bar only counts INTEGRAL candidates: a fractional
        // one (uninjectable, see candidate_integral) carries a relaxation-
        // grade objective that would block recording the feasible point its
        // own polish produces -- exactly the case where the polish lane is
        // most valuable.  With no integral candidate the bar is +inf and any
        // feasible polish is kept.
        Real best_obj = Real(1e300);
        bool any_found = false;
        for (const auto& c : cands)
          if (c.found)
            {
              any_found = true;
              if (candidate_integral(c))
                best_obj = std::min(best_obj, c.obj);
            }
        if (!any_found)
          return pc;
        ensure_rounding();

        // 2 s, MEASURED 2026-09-18, pinned from BOTH sides.  Note this is
        // the POLISH lane's default only; root_done_round2 and round_run_node
        // keep 5 s and both ship OFF, so the split is unobservable at the
        // defaults and HBS_ROUND_SECS still overrides all three.
        //
        // It was 5 s, which never bound while round-relax ran ahead of the
        // polish and drew the pool down.  Removing round-relax handed
        // round-cand the full pool and the 434 sweep caught the cost:
        //
        //     heurattr-ctl-300   round-polish  257 fires   42.9 s   used 5
        //     heurcull-300       round-cand    258 fires  129.9 s   used 4
        //
        // Three times the time for one FEWER use.  Measured at 5 / 2 / 1 s,
        // objective in brackets:
        //
        //     square47_0_100     6.29 -> 3.40 -> 2.42   (645.154069767 all)
        //     jarama_0_100       6.55 -> 3.76 -> 2.78   (54500.8814088 all)
        //     s250r10_0_100      5.91 -> 2.97 -> 1.95   (inf all)
        //     cmflsp50-24-8-8    2.72 -> 2.05 -> 1.05   (54825895.4869 all)
        //     opm2-z7-s2_0_100   1.73 -> 1.80 -> 1.08
        //                        -11259.2248389 / -11259.2248389 / -11026.9913784
        //
        // opm2-z7-s2_0_100 is the floor, and it is the ONE instance in 434
        // where round-cand changes the reported answer: 2.05% better primal,
        // 2.4 points of gap, on a TIME LIMIT solve whose tree never catches
        // it in 5265 nodes.  At 1 s that collapses back to greedy-root's raw
        // -11026.9914 and the lane stops doing its job.  2 s keeps every
        // objective and roughly halves the cost.
        //
        // The overshoot is CONSTANT, not proportional -- 5 -> 6.3, 2 -> 3.4,
        // 1 -> 2.4 on square47 is ~1.4 s of fixed cost outside the cap (model
        // copy plus bound restore).  The lane has a floor no cap reaches; do
        // not chase it by lowering the cap further, that spends the one thing
        // the cap protects.
        Real cap = Real(2);
        if (const char* s = std::getenv("HBS_ROUND_SECS"))
          cap = Real(std::atof(s));
        cap = r_.heur_budget(cap, Real(1), data_out);

        // HBS_ROUND_CAND_SKIP_EXACT: skip candidates that are ALREADY the
        // leader optimum over their own complementarity pattern -- i.e. the
        // rounding engine's own output.  The argument is that re-polishing
        // one is empty: every member the producer fixed to zero IS zero in
        // its output, so the argmin decode reconstructs the same pattern and
        // re-solves the same LP.
        //
        // MEASURED, and it ships OFF, because the argument is right about the
        // OBJECTIVE and wrong about the POINT.  HBS_ROUND2_DIFF on the
        // general30 family, `src=[round-relax]` rows:
        //   -20-10-20-20-10   src_obj 280.49205356061168
        //                     polish  280.49205356061378   out fingerprint differs
        //   -20-20-20-20-3    src_obj 222.54883982878991
        //                     polish  222.5488398287907    out fingerprint differs
        // Same value to 1e-15, different vertex: LP(sigma) is degenerate, its
        // argmin is not unique, and the re-solve warm-starts from a basis the
        // earlier candidates moved.  So the skip cannot lose anything
        // round-cand could KEEP -- its bar is a strict improvement beyond
        // 1e-6 relative, which 1e-13 can never clear -- but "identical point"
        // is false as stated, and the default stays at the measured
        // behaviour until a sweep says the saved work is worth having.
        //
        // What the same run DID show, and it is the more interesting half:
        // round-cand is near-inert on PADM candidates too (padm-root
        // 159.96426543170648 -> ...648, padm-alt 179.85041811519307 ->
        // ...321) and enormous on GREEDY ones (1999940.01 -> 672.47,
        // 2000027.28 -> 215.98).  Its slot is earned by greedy, not by PADM.
        const bool skip_exact =
          ::highs::bilevel::util::hbs_env_on("HBS_ROUND_CAND_SKIP_EXACT",
                                             false);
        Count n_exact = 0, n_eligible = 0;

        // AGGREGATE CEILING over the whole polish loop.
        //
        // `cap` is PER CANDIDATE and until now t0 was only read at the end to
        // fill pc.secs -- nothing bounded the loop as a whole, so the lane
        // could spend k * cap on k found candidates.  That stayed hidden while
        // round-relax ran first and drew the pool down ahead of it; removing
        // round-relax handed the polish a bigger per-candidate cap and the
        // missing ceiling became visible on the 434 sweep:
        //
        //     heurattr-ctl-300   round-polish  257 fires   42.9 s   used 5
        //     heurcull-300       round-cand    258 fires  129.9 s   used 4
        //
        // Three times the time, the same number of fires, and one FEWER use --
        // so the extra 87 s bought nothing.  Per-fire worst cases went from
        // ~3 s to 7.3 s (supportcase12_0_100), 6.5 s (jarama_0_100), 6.3 s
        // (square47_0_100): polish LPs running longer against a looser cap on
        // degenerate problems, not more candidates being polished.
        //
        // The ceiling uses the same steady_clock the loop already reads for
        // pc.secs, deliberately: mixing in the tick-denominated budget here
        // would put two clocks on one decision.  The per-candidate cap keeps
        // its own meaning; this only stops the SUM from exceeding it.
        // HBS_ROUND_CAND_TOTAL=0 restores the unbounded-sum behaviour.
        const bool total_cap_on =
          ::highs::bilevel::util::hbs_env_on("HBS_ROUND_CAND_TOTAL", true);
        const Real total_cap = cap;
        const auto t0 = std::chrono::steady_clock::now();
        const auto elapsed = [&t0]() -> Real {
          return std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - t0).count();
        };
        for (const auto& c : cands)
          {
            if (!c.found)
              continue;
            ++n_eligible;
            // counted whether or not the skip is on, so the OFF arm still
            // reports how much of round-cand's work this would remove
            if (c.leader_optimal_on_pattern)
              {
                ++n_exact;
                if (skip_exact)
                  continue;
              }
            Real this_cap = cap;
            if (total_cap_on)
              {
                const Real left = total_cap - elapsed();
                if (left <= Real(0))
                  break;          // ceiling reached: stop polishing
                this_cap = std::min(cap, left);
              }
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
              [&] { return r_.rounding_->run(vec, this_cap,
                                          /*kkt_consistent=*/true); });
            bool ok = false;
            try { ok = fut.get(); }
            catch (const std::exception&) {}
            if (round2_diff_on())
              std::cerr << "[round2-diff] phase=cand src=" << c.tag
                        << " in=" << vec_fingerprint(vec)
                        << " found=" << (ok ? 1 : 0)
                        << " obj=" << std::setprecision(17)
                        << double(ok ? r_.rounding_->best_obj() : Real(1e300))
                        << " out="
                        << (ok ? vec_fingerprint(r_.rounding_->best_full())
                               : 0ULL)
                        << " src_obj=" << double(c.obj) << "\n";
            if (!ok)
              continue;
            const Real obj = r_.rounding_->best_obj();
            const Real tol =
              Real(1e-6) * std::max(Real(1), std::fabs(best_obj));
            // only worth keeping when it strictly improves on everything
            // already found (its source face optimum included)
            if (obj < best_obj - tol && obj < pc.obj)
              {
                pc.found = true;
                pc.obj = obj;
                pc.full = r_.rounding_->best_full();
              }
          }
        pc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        r_.heur_results_.push_back(
          {"round-cand", pc.found, pc.found ? pc.obj : Real(0), pc.secs});
        // The skip stays VISIBLE.  With it off, `n=0 of=M` still reports how
        // many of round-cand's M polishes were spent on its own engine's
        // output -- which is the number that decides whether turning it on is
        // worth anything.  Stable prefix, fixed fields, stderr, like the rest.
        if (attr_on())
          std::cerr << "[heur-skip] engine=round-cand"
                    << " reason=leader-optimal-on-pattern"
                    << " enabled=" << (skip_exact ? 1 : 0)
                    << " n=" << int(n_exact)
                    << " of=" << int(n_eligible) << "\n";
        return pc;
      }

      Real
      fj_time_cap(const HighsCallbackOutput* data_out) const
      {
        Real cap = Real(2);
        if (const char* s = std::getenv("HBS_FJ_SECS"))
          cap = Real(std::atof(s));
        return r_.heur_budget(cap, Real(0.5), data_out);
      }

      void
      ensure_fj()
      {
        // FJ owns its polish instance: its lane runs concurrently with the
        // rounding lane, and BilevelRounding mutates its polish model's
        // bounds per run -- sharing would race
        if (!r_.fj_polisher_)
          r_.fj_polisher_.reset(new rounding::BilevelRounding(
            r_.model_, r_.compl_pairs_, r_.compl_row_pairs_,
            r_.compl_at_upper_, r_.compl_bound_val_));
        if (!r_.fj_)
          r_.fj_.reset(new fj::FjHeuristic(r_.model_, r_.compl_pairs_,
                                         r_.compl_row_pairs_,
                                         r_.compl_at_upper_,
                                         r_.compl_bound_val_));
      }

      // Pair-aware FJ bus lane (j >= 2): runs from the start of the root
      // phase on its own thread, UNSEEDED (root LP point) until PADM
      // publishes a first incumbent to the bus, which it adopts as seed +
      // cutoff; its own certified improvements are published back so PADM
      // improvement rounds cut below them and ladder-resumes fire.
      HeurCandidate
      fj_root_bus(const HighsCallbackOutput* data_out, HeurBus* bus,
                  Real cap)
      {
        HeurCandidate fc;
        fc.tag = "[fj-root]";
        const auto t0 = std::chrono::steady_clock::now();
        ensure_fj();

        RealVector seed;
        if (Dimension(data_out->mip_solution.size())
            == ::highs::bilevel::util::hgs_num_vars(r_.model_))
          seed = data_out->mip_solution;

        const Index n_duals = r_.data_.ll_num_primal_constraints
          + r_.data_.ll_num_var_with_lb + r_.data_.ll_num_var_with_ub;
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
            found = r_.fj_->run(seed, Real(1e300), *r_.fj_polisher_, cap,
                             publish, snapshot);
          }
        catch (const std::exception&) {}
        fc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        if (found)
          {
            fc.found = true;
            fc.obj = r_.fj_->best_obj();
            fc.full = r_.fj_->best_full();
          }
        return fc;
      }

      // Pair-aware FJ root run (sequential, j == 1): seed at the best found
      // candidate (cutoff armed -> any hit is a strict improvement) or,
      // with no candidate, at the root LP point hunting a first incumbent.
      // Main thread orchestration; the FJ loop and its polish LPs run on a
      // fresh thread (scheduler rule).
      HeurCandidate
      fj_root(const std::vector<HeurCandidate>& cands,
              const HighsCallbackOutput* data_out)
      {
        HeurCandidate fc;
        fc.tag = "[fj-root]";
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

        ensure_fj();
        const Real cap = fj_time_cap(data_out);

        auto fut = std::async(std::launch::async,
          [this, &seed, inc, cap]
          { return r_.fj_->run(seed, inc, *r_.fj_polisher_, cap); });
        bool found = false;
        try { found = fut.get(); }
        catch (const std::exception&) {}
        fc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        if (found)
          {
            fc.found = true;
            fc.obj = r_.fj_->best_obj();
            fc.full = r_.fj_->best_full();
          }
        r_.heur_results_.push_back(
          {"fj-root", fc.found, fc.found ? fc.obj : Real(0), fc.secs});
        return fc;
      }

      // FJ/PADM coupling ladder: only an fj-root HIT buys it -- PADM
      // re-solves warm from the FJ point under a tighter objective cut, a
      // further burst hunts from the improved basin, repeating until either
      // side comes back dry.  Mutates `fc` in place when the ladder improves
      // it.  (option-B restructure history + measurements: docs/heuristics.md)
      void
      fj_padm_ladder(HeurCandidate& fc,
                     const HighsCallbackOutput* data_out, HeurBus* bus)
      {
        if (r_.padm_opts_.mode == 0)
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
        const Index n_duals = r_.data_.ll_num_primal_constraints
          + r_.data_.ll_num_var_with_lb + r_.data_.ll_num_var_with_ub;
        bool pw_set = false;
        auto apply_fj_weights = [&]() {
          if (!pw_enabled) return;
          // fold both pair kinds onto the shared dual index space
          // (dual column - first_dual_var_idx_ = 2nd-model variable)
          std::vector<Real> cnt(n_duals, Real(0));
          std::vector<char> covered(n_duals, 0);
          const auto& cb = r_.fj_->bump_counts_cpair();
          for (size_t k = 0; k < cb.size(); ++k)
            {
              const Index d = r_.compl_pairs_[k].second - r_.first_dual_var_idx_;
              if (d >= 0 && d < n_duals)
                { cnt[d] += cb[k]; covered[d] = 1; }
            }
          const auto& rb = r_.fj_->bump_counts_rpair();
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
          pw_set = r_.padm_problem_->set_penalty_weights(w);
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
        Real time_cap = r_.padm_opts_.time_limit;
        if (time_cap <= Real(0))
          time_cap = Real(0.1) * r_.padm_opts_.bnb_time_limit;
        time_cap = std::min(time_cap, r_.bnb_time_left(data_out));
        for (const auto& r : r_.heur_results_)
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
            PadmSolver p2(*r_.padm_problem_);
            if (bus)
              p2.set_shared_incumbent(bus);
            typename PadmSolver::Options o2;
            o2.time_limit(IntValue(std::max(Real(1), left)))
              .max_iteration(IntValue(r_.padm_opts_.max_iteration))
              .initial_penalty_param(r_.padm_ladder_penalty_)
              .terminate_first_feasible(r_.padm_opts_.mode == 1)
              .objective_cut(r_.padm_opts_.mode == 3)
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
                const Real bnb_left = r_.bnb_time_left(data_out) - used;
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
              { return r_.fj_->run(seed, inc, *r_.fj_polisher_, b_secs); });
            bool hit = false;
            try { hit = fut.get(); }
            catch (const std::exception&) {}
            burst_spent += std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - burst_t0).count();
            if (!hit)
              break;   // FJ dry: the alternation has converged
            ++improved;
            best = r_.fj_->best_obj();
            best_full = r_.fj_->best_full();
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
          r_.padm_problem_->clear_penalty_weights();
        if (improved > 0)
          {
            fc.obj = best;
            // The candidate now carries the LADDER's point, not fj-root's:
            // retag so an injection stars the fj-burst row (whose printed
            // objective is what the B&B received), not the stale fj-root
            // row.
            fc.tag = "[fj-burst]";
            if (best_full.empty())
              {
                fc.full.clear();
                fc.xy = std::move(xy);
                fc.duals = std::move(duals);
              }
            else
              fc.full = std::move(best_full);
            r_.heur_results_.push_back({"fj-burst", true, best, elapsed()});
          }
      }

      // Rounding compute step (thread-safe: reads data_out / model_ /
      // the pair lists, owns its polish LP; never touches data_in, model_
      // mutably, or heur_results_ -- the manager records the result).
      HeurCandidate
      rounding_compute_root(const HighsCallbackOutput* data_out)
      {
        HeurCandidate c;
        c.tag = "[round-relax]";
        const auto t0 = std::chrono::steady_clock::now();
        if (Dimension(data_out->mip_solution.size())
            != ::highs::bilevel::util::hgs_num_vars(r_.model_))
          return c;  // no root point published
        ensure_rounding();

        Real cap = Real(5);
        if (const char* s = std::getenv("HBS_ROUND_SECS"))
          cap = Real(std::atof(s));
        cap = r_.heur_budget(cap, Real(1), data_out);

        c.found = r_.rounding_->run(data_out->mip_solution, cap);
        if (c.found)
          {
            c.obj = r_.rounding_->best_obj();
            c.full = r_.rounding_->best_full();
            // the polish LP IS a leader re-optimisation over this point's
            // own pattern (see HeurCandidate::leader_optimal_on_pattern)
            c.leader_optimal_on_pattern = true;
          }
        c.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        // the other half of the frozen-bounds control arm (root_done_round2)
        round2_diff_line("root", data_out->mip_solution, c.found, c.obj,
                         c.full);
        return c;
      }

      // Diagnostic (HBS_STRATCUT_DIAG): report the strategy-value family cut
      // violation at the LP solution the fork publishes (KKT root LP, then a
      // capped number of node LPs).  violation > 0 at a point means a family
      // cut is violated there -- i.e. re-separating the family at that point
      // (dynamically / at nodes) would tighten the bound; ~0 everywhere means
      // the family is at its closure and a richer family is needed.
      void
      stratcut_diag(const char* where, const HighsCallbackOutput* data_out)
      {
        if (!::highs::bilevel::util::hbs_env_on("HBS_STRATCUT_DIAG", false))
          return;
        if (Dimension(data_out->mip_solution.size()) < r_.data_.num_primal_vars)
          return;
        if (std::string(where) == "node" && r_.sc_diag_nodes_ >= 20)
          return;
        bool structured = false;
        const Real viol = strategy_cuts::family_cut_violation(
          r_.model_, r_.data_, data_out->mip_solution, structured);
        if (!structured)
          {
            if (r_.sc_diag_nodes_ == 0)
              std::cout << "[stratcut-diag] family not present on this "
                           "instance\n";
            r_.sc_diag_nodes_ = 21;   // suppress further prints
            return;
          }
        std::cout << "[stratcut-diag] " << where
                  << " LP obj=" << data_out->objective_function_value
                  << " family-cut violation=" << viol
                  << (viol > Real(1e-6) ? "  (UNDER-SEPARATED)"
                                        : "  (at closure)") << "\n";
        if (std::string(where) == "node") ++r_.sc_diag_nodes_;
      }

      HeurCandidate
      padm_run_root(const HighsCallbackOutput* data_out, HeurBus* bus,
                    Real ladder_secs, int reserved_lanes,
                    Real min_cap = Real(0),
                    const char* tag = "[padm-root]",
                    const char* row = "padm-root")
      {
        HeurCandidate cand;
        cand.tag = tag;
        if (Dimension(data_out->mip_solution.size()) != ::highs::bilevel::util::hgs_num_vars(r_.model_))
          return cand;  // no root point available

        const Index n_duals = r_.data_.ll_num_primal_constraints
          + r_.data_.ll_num_var_with_lb + r_.data_.ll_num_var_with_ub;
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
        const bool user_penalty = r_.padm_opts_.initial_penalty > Real(0);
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
        Real penalty0 = user_penalty ? r_.padm_opts_.initial_penalty : Real(1);
        // Node runs keep the scale-aware start: node LP re-seeds are
        // genuinely near-complementary, where the low-penalty ramp would
        // only stall.
        r_.padm_penalty0_ = user_penalty ? penalty0 : penalty_auto;
        // fj_padm_ladder re-solves warmstart from an FJ-improved point, a
        // root-like basin search -- unlike node re-seeds they want the
        // penalty that actually opened the root run, not the scale-aware
        // node value; updated below if the stall rescue fires.
        r_.padm_ladder_penalty_ = penalty0;

        Real time_cap = r_.padm_opts_.time_limit;
        if (time_cap <= Real(0))
          {
            time_cap = r_.heur_pool_ > Real(0)
              ? r_.heur_pool_left()
              : Real(0.1) * r_.padm_opts_.bnb_time_limit;
            // `min_cap` is the caller's "no point exists yet" override: the
            // completions may have spent the whole soft pool without
            // producing anything, and a PADM run floored at 1 s is not an
            // attempt.  heur_budget still clamps it to the effort and the
            // wall clock actually left.
            time_cap = std::max(time_cap, min_cap);
          }
        time_cap = r_.heur_budget(time_cap, Real(1), data_out);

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
        const Real wall_cap = det_effort()
          ? std::max(Real(1), Real(r_.padm_opts_.bnb_time_limit)
                       - Real(data_out->running_time))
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
        // Portfolio default-on (HBS_PADM_PORTFOLIO=0 opts out); engages only
        // with >1 thread.
        const bool portfolio_enabled =
          ::highs::bilevel::util::hbs_env_on("HBS_PADM_PORTFOLIO", true);
        // Reserve threads for the concurrently running side lanes (greedy,
        // FJ), so side-lanes + portfolio(j - reserved) = j threads total.
        const int n_workers = std::max(
            1, int(r_.padm_opts_.threads) - reserved_lanes);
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
                const bool seed_primal = ((i / 2) % 2) ? !r_.padm_opts_.seed_primal
                                                       : r_.padm_opts_.seed_primal;
                const bool ipm = ((i / 4) % 2) ? !r_.padm_opts_.ipm_init
                                               : r_.padm_opts_.ipm_init;
                // penalty axis: even workers open low (better basins on
                // interdiction-type models), odd workers keep the
                // scale-aware start (the stall-proof fast-feasibility
                // fallback); a forced -Q value pins every worker.
                const Real worker_penalty = user_penalty ? penalty0
                  : ((i % 2) ? penalty_auto : Real(1));
                entries[i].problem = r_.padm_portfolio_problems_[i].get();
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
                  .max_iteration(IntValue(r_.padm_opts_.max_iteration))
                  .initial_penalty_param(worker_penalty)
                  .terminate_first_feasible(r_.padm_opts_.mode == 1)
                  .objective_cut(r_.padm_opts_.mode == 3)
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
            r_.heur_results_.push_back(
              {row, have_incumbent, have_incumbent ? ub : Real(0),
               padm_secs});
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
        const Real greedy_cut_rhs = r_.greedy_seed_obj_
          - Real(1e-4) * std::max(Real(1), std::fabs(r_.greedy_seed_obj_));
        if (r_.have_greedy_seed_)
          {
            r_.padm_problem_->add_or_update_objective_cut(greedy_cut_rhs);
            if (bus)
              bus->publish(r_.greedy_seed_obj_, r_.greedy_seed_xy_,
                           r_.greedy_seed_duals_);
          }
        // the retry constructs a fresh solver (PadmHeuristic::reset runs
        // only in the constructor -- a second solve() on the same object
        // would inherit the stall counters that caused the give-up)
        std::unique_ptr<PadmSolver> padm_up(new PadmSolver(*r_.padm_problem_));
        typename PadmSolver::Options padm_options;
        padm_options
          .time_limit(IntValue(wall_cap))
          .tick_limit(budget_ticks)
          .max_iteration(IntValue(r_.padm_opts_.max_iteration))
          .initial_penalty_param(penalty0)
          .terminate_first_feasible(r_.padm_opts_.mode == 1)
          .objective_cut(r_.padm_opts_.mode == 3)
          .ipm_init(r_.padm_opts_.ipm_init)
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
          if (r_.have_greedy_seed_)
            p.warmstart_1st(r_.greedy_seed_xy_);
          else if (r_.padm_opts_.seed_primal)
            p.warmstart_1st(root_primals);
          else
            p.warmstart_2nd(root_duals);
          p.solve(padm_options);
        };
        const auto padm_root_giveup = [&] {
          const Real padm_secs = std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - padm_t0).count();
          r_.heur_results_.push_back({row, false, Real(0), padm_secs});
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
                  r_.bnb_time_left(data_out) - elapsed);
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
                      .time_limit(IntValue(det_effort()
                        ? std::max(Real(1),
                            Real(r_.padm_opts_.bnb_time_limit)
                              - Real(data_out->running_time) - elapsed)
                        : rescue_cap))
                      .tick_limit(det_effort()
                        ? double(rescue_cap) * det_ticks_per_sec()
                        : 0.0);
                    // Build the replacement instance locally and only adopt
                    // it once fully built: if the rebuild throws, the old
                    // padm_problem_ must stay valid rather than end up null
                    // (else node-level PADM is silently disabled).
                    std::unique_ptr<PadmProblem> fresh(
                      new PadmProblem(r_.data_, RelaxationMode::LP_LP));
                    fresh->configure_models(IntValue(r_.padm_opts_.threads),
                                             r_.padm_opts_.verbose);
                    fresh->build_models();
                    apply_padm_integrality(*fresh);
                    apply_padm_dual_bounds(*fresh);
                    // the rebuild drops the greedy-first cut with the old
                    // instance; re-arm it or the rescue searches the uncut
                    // HPR and can only re-find the seeded point
                    if (r_.have_greedy_seed_)
                      fresh->add_or_update_objective_cut(greedy_cut_rhs);
                    r_.padm_problem_ = std::move(fresh);
                    padm_up.reset(new PadmSolver(*r_.padm_problem_));
                    padm_attempt(*padm_up);
                    r_.padm_ladder_penalty_ = penalty_auto;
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
        // Pool draw: deterministic pseudo-seconds (this run's ticks at the
        // reference rate) under det mode, so heur_pool_left() -- and with it
        // every later heuristic budget -- stays machine-independent.  Wall
        // seconds are still what the results table reports.  (If the stall
        // rescue rebuilt the solver, only the rescue's ticks are counted;
        // an under-draw, but a deterministic one.)
        r_.heur_spent_ += det_effort()
          ? Real(padm.ticks_used() / det_ticks_per_sec())
          : padm_secs;
        RealVector xy = padm.primal_solution();
        RealVector duals = padm.incumbent_solution_2nd();
        bool have_incumbent = padm.best_upper_bound() < Real(1e40)
          && Index(xy.size()) >= r_.data_.num_primal_vars
          && Index(duals.size()) == n_duals;
        r_.heur_results_.push_back(
          {row, have_incumbent,
           have_incumbent ? padm.best_upper_bound() : Real(0), padm_secs});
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

      // Greedy compute step (thread-safe: reads data_out and data_, solves
      // its own follower LP, writes only into greedy_; never touches data_in
      // or model_).  Safe to run concurrently with PADM's root portfolio.
      // Threshold is the host primal bound only; the final best-of decision
      // against PADM's injected objective happens in the inject step.
      bool
      greedy_compute_root(const HighsCallbackOutput* data_out,
                           typename GreedyHeuristic::Phase phase
                             = GreedyHeuristic::Phase::FULL)
      {
        if (!r_.greedy_)
          return false;
        if (Index(data_out->mip_solution.size()) < r_.data_.num_primal_vars)
          return false;
        // The coupling gate scopes the bound-move SWEEP only (see the gate in
        // kkt_reformulation).  A gated instance still gets the completion, so
        // a FULL request is served as its completion half rather than
        // refused; a bare SWEEP request has nothing left and is refused.
        if (!r_.greedy_sweep_enabled_)
          {
            if (phase == GreedyHeuristic::Phase::SWEEP)
              return false;
            phase = GreedyHeuristic::Phase::COMPLETION;
          }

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
        r_.greedy_->set_warm_point(std::vector<Real>(
          data_out->mip_solution.begin(),
          data_out->mip_solution.begin() + r_.data_.num_primal_vars));

        // BUDGET.  The COMPLETION phase is UNCAPPED: bounded by the wall
        // deadline (and the effort left) and by nothing else.  It is one
        // follower LP at one seed, so it cannot expand to fill a budget --
        // and a follower LP cut off mid-solve yields NOTHING, which is the
        // entire mechanism behind the no-primal instances (`follower status
        // 8`, then `greedy-root --`).  Truncating it does not save work, it
        // destroys the work already done.  Its cost still ACCRUES to
        // heur_spent_, so the chain's soft budget still sees it -- the
        // between-engine check is where that is paid for.
        //
        // SWEEP and FULL keep the pool draw: the sweep is 2*|cand_| follower
        // LPs per committed move, i.e. exactly the search a budget has to
        // bound.  HBS_HEUR_COMPLETION_UNCAPPED=0 restores the pool draw for
        // the completion too.
        const bool uncapped_completion =
          phase == GreedyHeuristic::Phase::COMPLETION
          && ::highs::bilevel::util::hbs_env_on("HBS_HEUR_COMPLETION_UNCAPPED",
                                                true);
        const Real cap = uncapped_completion
          ? r_.heur_budget(r_.padm_opts_.bnb_time_limit, Real(1), data_out)
          : (r_.heur_pool_ > Real(0)
             ? r_.heur_budget(r_.heur_pool_left(), Real(1), data_out)
             : r_.heur_budget(Real(0.05) * r_.padm_opts_.bnb_time_limit,
                              Real(1), data_out));
        // Stop greedy the moment its point attains the root bound: the same
        // rule the phase applies between heuristics, applied inside the one
        // heuristic that would otherwise keep sweeping to fill its budget.
        Real gap_tol = Real(1e-4);
        r_.model_.getOptionValue("mip_rel_gap", gap_tol);
        const Real target =
          (std::fabs(r_.root_dual_bound_) < Real(1e30))
            ? r_.root_dual_bound_
                + gap_tol * std::max(Real(1), std::fabs(r_.root_dual_bound_))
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
        r_.greedy_->set_wall_deadline(
          r_.padm_opts_.bnb_time_limit - Real(data_out->running_time));
        bool found = false;
        try
          {
            found = r_.greedy_->run(leader, incumbent, cap, &r_.greedy_cancel_,
                                    target, phase);
          }
        catch (const std::exception& e)
          {
            std::cerr << "[greedy-root] aborted by exception: " << e.what()
                      << "\n";
            found = false;
          }
        r_.greedy_secs_ = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        r_.heur_spent_ += r_.greedy_secs_;
        return found;
      }

      // Greedy candidate step (main thread, after the compute future):
      // record its result and package the point for the manager.  The duals
      // arrive in the KKT sign convention already -- extract_duals builds
      // them that way -- so nothing is resolved here.  (A strong-duality
      // sign-flip used to live here; deleted under backlog 4.3, where it is
      // shown it could only ever have produced an inadmissible lambda.)
      HeurCandidate
      greedy_candidate(bool found, const char* tag = "[greedy-root]",
                        const char* row = "greedy-root")
      {
        HeurCandidate c;
        c.tag = tag;
        c.secs = r_.greedy_secs_;
        if (!r_.greedy_)
          return c;
        const Real obj = found ? r_.greedy_->best_obj() : Real(0);
        r_.heur_results_.push_back({row, found, obj, r_.greedy_secs_});
        // The completion's tie-break, on stderr: CoutSilencer swallows cout
        // on this path.  `rescued`/`improved` are the two things LP2 exists
        // for -- a point the arbitrary vertex would have lost, and a leader
        // objective the arbitrary vertex would have reported too high.
        if (::highs::bilevel::util::hbs_env_on("HBS_FC_DEBUG", false))
          std::cerr << "[greedy-root] seed=" << r_.greedy_->completion_seed()
                    << " elastic=" << r_.greedy_->fc_num_elastic()
                    << " lp2_fired=" << r_.greedy_->lp2_fired()
                    << " lp2_rescued=" << r_.greedy_->lp2_rescued()
                    << " lp2_improved=" << r_.greedy_->lp2_improved()
                    << " lp2_unique_skips=" << r_.greedy_->lp2_unique_skips()
                    << " viol=" << r_.greedy_->lp2_violation()
                    << " lp2=" << r_.greedy_->lp2_secs()
                    << "s lp2b=" << r_.greedy_->lp2b_secs()
                    << "s hpr=" << r_.greedy_->hpr_secs()
                    << "s total=" << r_.greedy_secs_ << "s\n";
        if (!found)
          return c;

        RealVector xy(r_.greedy_->best_primal().begin(),
                       r_.greedy_->best_primal().end());
        RealVector duals(r_.greedy_->best_duals().begin(),
                          r_.greedy_->best_duals().end());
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

      // Node-level PADM: re-invoked on the persistent instance from the LP
      // point the fork publishes every node_freq-th open node (Dive origin).
      // Budgeted: cumulative wall pool (5% of the B&B limit), tight
      // iteration cap, exponential backoff after non-improving runs.
      // INVARIANT: the incumbent-pinned objective cut is the ONLY
      // restriction a node run applies -- nothing here may leave the shared
      // persistent instance restricted; anything added that CAN restrict it
      // must restore that property itself.
      // (node-pattern localization removal record: docs/heuristics.md)
      void
      padm_run_node(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in)
      {
        node_heur_scaffold(
          r_.padm_opts_.node_freq > 0 && bool(r_.padm_problem_), data_out,
          "[padm-node]", r_.padm_node_secs_, r_.padm_node_runs_,
          r_.padm_node_seen_, r_.padm_node_backoff_, r_.padm_node_nonimp_,
          [] { return true; },  // no dedup: PADM re-seeds from every point
          [&](Real pool, Real& injected_obj) -> int {
            const Index n_duals = r_.data_.ll_num_primal_constraints
              + r_.data_.ll_num_var_with_lb + r_.data_.ll_num_var_with_ub;
            // node_duals is consumed only by the non-default dual seed side
            // (its other consumer, the node-pattern localization, was
            // removed), so build it lazily instead of on every cadence fire
            RealVector node_duals;
            if (!r_.padm_opts_.seed_primal)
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
              r_.padm_problem_->add_or_update_objective_cut(
                ub - Real(1e-4) * std::max(Real(1), std::fabs(ub)));

            const auto padm_t0 = std::chrono::steady_clock::now();
            PadmNodeSolver padm(*r_.padm_problem_);
            typename PadmNodeSolver::Options padm_options;
            // The wall-clock budget this run would have got.  The time limit
            // is frequently the binding stop, so deterministic mode must
            // REPLACE it with an equivalent budget (same seconds converted
            // to synthetic ticks) rather than drop it.
            // (measurement: docs/determinism.md)
            const Real padm_budget_secs =
              r_.heur_budget(pool - r_.padm_node_secs_, Real(1), data_out);
            padm_options
              .time_limit(IntValue(padm_budget_secs))
              .tick_limit(det_effort()
                ? padm_budget_secs * det_ticks_per_sec()
                : Real(0))
              .max_iteration(IntValue(20))
              .initial_penalty_param(r_.padm_penalty0_)
              .terminate_first_feasible(false)
              .objective_cut(false)
              .compute_hpr_bound(false)
              .strong_duality_error_tol(Real(1e-8));
            if (r_.padm_opts_.seed_primal)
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
                r_.padm_node_secs_ += failed_secs;
                ++r_.padm_node_runs_;
                return -1;  // aborted: no cadence bookkeeping
              }

            // Charge the pool the work this run actually did, converted to
            // the seconds the pool is denominated in.  ticks_used() is
            // measured, proportional to real cost, and reproducible.
            // (flat-nominal-charge dead end: docs/determinism.md)
            const Real padm_secs = Real(effort_secs(padm.ticks_used(),
                                                    padm_t0));
            r_.padm_node_secs_ += padm_secs;
            ++r_.padm_node_runs_;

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


      // Shared injection tail: integrality gate, assembly, and the
      // user-solution handoff. Returns true when HiGHS ACCEPTED the
      // point (trySolution's verdict), false when it was turned down -- in
      // which case the point is disarmed and the caller may offer another.
      bool
      inject_padm_point(const RealVector& xy, const RealVector& duals,
                          HighsCallbackInput* data_in, const char* tag)
      {
        // Integer columns: a fractional point would pass setSolution (kOk
        // means "recorded", not "feasible") and be rejected later by
        // solutionFeasible.  It is a PRIMAL fault, out of the dual repair's
        // reach, so refusing it here can never discard a rescuable point --
        // and it saves the certification.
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
            const Index n_duals = r_.data_.ll_num_primal_constraints
              + r_.data_.ll_num_var_with_lb + r_.data_.ll_num_var_with_ub;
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

      // Assemble a full KKT-space point from a PADM (primal, dual) pair:
      // primal block and dual block are direct copies; the SD-exact
      // McCormick columns (if any) follow from their defining rows.
      RealVector
      assemble_kkt_solution(const RealVector& xy, const RealVector& duals)
      {
        RealVector sol(::highs::bilevel::util::hgs_num_vars(r_.model_), Real(0));
        for (Index v = 0; v < r_.data_.num_primal_vars; ++v)
          sol[v] = xy[v];
        const Index n_duals = r_.data_.ll_num_primal_constraints
          + r_.data_.ll_num_var_with_lb + r_.data_.ll_num_var_with_ub;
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

      // ---- per-engine attribution (HBS_HEUR_ATTR) -------------------------
      //
      // HBS_HEUR_INJECT_DEBUG answers "who won the injection".  That is one
      // line per PASS, and it cannot say what the engines that did NOT win
      // were worth -- which is exactly the question a diminishing-returns
      // rule has to answer before it can be written.  This is the same
      // channel widened to one line per ENGINE, so the two turn on together
      // (HBS_HEUR_INJECT_DEBUG implies this) rather than becoming two knobs
      // for one measurement.
      //
      // Latched once per process: the chain re-reads nothing per fire.
      static bool
      attr_on()
      {
        static const bool v =
          ::highs::bilevel::util::hbs_env_on("HBS_HEUR_ATTR", false)
          || ::highs::bilevel::util::hbs_env_on("HBS_HEUR_INJECT_DEBUG",
                                                false);
        return v;
      }

      // One line per engine per instance, stderr (a CoutSilencer swallows
      // cout on this path), FIXED field order and a fixed field count so a
      // 400-instance sweep aggregates with one awk.  Never interleaves with
      // the B&B table, which goes to cout.
      //
      //   [heur-attr] phase=P engine=E secs=S found=0|1 obj=O
      //               verdict=V entry=X best_before=B d_entry=DE d_best=DB
      //
      // Two reference points, because they answer different questions and
      // only one of them is in the brief:
      //   entry       the incumbent as the PASS started -- "did this engine
      //               beat what the solver already had", the brief's
      //               CREATED / IMPROVED split.
      //   best_before the best objective in hand when THIS engine started
      //               (entry, plus every earlier engine's find).  This is
      //               what makes `greedy-sweep re-derived greedy-root's own
      //               answer` legible: d_best = 0 where d_entry says
      //               CREATED.  Without it every engine on tbfp-network
      //               reports CREATED 67.9797 and the waste is invisible.
      //
      // verdict is taken against ENTRY (the brief's definition):
      //   NONE       produced no point
      //   CREATED    produced a point and no incumbent existed at entry
      //   IMPROVED   strictly better than the entry incumbent
      //   DOMINATED  produced a point that does not beat the entry incumbent
      //
      // Undefined objectives print `inf`, never a sentinel magnitude.
      void
      emit_attribution(const char* phase, Real entry_bound, size_t from) const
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
        for (size_t i = from; i < r_.heur_results_.size(); ++i)
          {
            const auto& h = r_.heur_results_[i];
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

      void
      print_heuristics_table()
      {
        if (r_.heur_results_.empty())
          return;
        const std::ios_base::fmtflags f = std::cout.flags();
        const std::streamsize p = std::cout.precision();
        std::cout << "Root heuristics\n";
        std::cout << "  " << std::left << std::setw(14) << "heuristic"
                  << std::right << std::setw(14) << "objective"
                  << std::setw(10) << "time(s)" << "  used\n";
        std::cout << std::fixed << std::setprecision(4);
        // The star marks the candidate the manager actually INJECTED (the
        // one the B&B received as first incumbent), not the lowest
        // objective: an uninjectable fractional candidate can carry a
        // relaxation-grade objective no feasible point beats.
        for (const auto& h : r_.heur_results_)
          {
            std::cout << "  " << std::left << std::setw(14) << h.name
                      << std::right << std::setw(14);
            if (h.has_obj) std::cout << h.obj; else std::cout << "--";
            std::cout << std::setw(10) << h.secs << "  "
                      << (h.name == r_.injected_heur_ ? "*" : "")
                      << "\n";
          }
        std::cout.flags(f);
        std::cout.precision(p);
      }

      // Heuristics fire-count summary, printed right after HiGHS's solving
      // report so it reads as one more report section. Lists every heuristic
      // that ran and how many times -- root heuristics fire once each (from
      // heur_results_), node heuristics accumulate run counts. Supersedes the
      // old one-line [node-heuristics] block. Quiet when nothing fired.
      void
      print_heuristics_summary() const
      {
        std::vector<std::pair<std::string, long long>> rows;
        for (const auto& h : r_.heur_results_)
          rows.push_back({h.name, 1});
        if (r_.padm_node_runs_)
          rows.push_back({"padm-node", (long long)r_.padm_node_runs_});
        if (r_.round_node_runs_)
          rows.push_back({"round-node", (long long)r_.round_node_runs_});
        if (r_.fj_node_runs_)
          rows.push_back({"fj-node", (long long)r_.fj_node_runs_});
        if (rows.empty()) return;
        long long total = 0;
        for (const auto& r : rows) total += r.second;
        std::cout << "  Heuristics        " << total << "\n";
        for (const auto& r : rows)
          std::cout << "                    " << r.second << " (" << r.first
                    << ")\n";
      }

    private:
      Reformulation& r_;
    }; // class KktHeuristics
  } // namespace core
} // namespace highs::bilevel

#endif
