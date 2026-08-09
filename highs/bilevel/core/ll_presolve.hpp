// -----------------------------------------------------------------------------
/// @file
/// @brief  Lower-level (follower) presolve for the KKT reformulation.
///
///         Model-level presolve of the bilevel instance BEFORE the KKT
///         reformulation (spec: highs/bilevel/docs/ll_presolve_spec.md,
///         components C1 + C3).  Reductions are applied by bound PINNING and
///         pair-registration SKIPPING only -- InstanceData is never shrunk
///         structurally, so every downstream index formula stays valid and no
///         bilevel postsolve is needed.
///
///         REGIME RULE (the paper's Fig.-1 catch; Kleinert/Manns/Schmidt/
///         Weninger, EJCO 2021): every certificate below uses ONLY follower
///         rows (C x + D y <= / = b) plus VARIABLE boxes.  Leader rows
///         (A x + B y >= a) are never imported into a follower deduction --
///         a fact derived from leader rows holds at leader-feasible points
///         only, while follower optimality must be certified over the whole
///         follower polytope.  Leader variable BOXES are admissible (they are
///         follower-independent), with leader integrality relaxed to its box
///         (a relaxation, so certificates stay sound in lp-lp AND mip-lp).
///
///         SIGN CONVENTION (the spec's #1 trap, verified against this fork):
///         the follower objective `data.dl` is stored in MAXIMIZE convention.
///         Two independent witnesses in the code base:
///           * InstanceLoader::cl_dl() stores  dl = -1 * ll_obj_sense * coeff
///             with ll_obj_sense == 1 meaning the aux file MINIMIZES -- i.e.
///             an aux-min objective arrives NEGATED; and
///           * ModelBuilder::lower_level() sets the LL model to hgs_maximize().
///         The stationarity rows built by ModelBuilder::
///         ll_stationarity_constraints() (dual_lower_level path) are, per LL
///         primal variable j:
///
///             - sum_i D_ij * lambda_i  +  mu_lb_j  -  mu_ub_j  =  -dl_j   (*)
///
///         with lambda_i >= 0 for '<='-sense LL rows, lambda_i FREE for '='
///         rows, and mu_lb_j, mu_ub_j >= 0 -- exactly the KKT stationarity of
///             max  dl^T y   s.t.  C x + D y <= b,  lb <= y <= ub.
///         (LL inequality rows are ALWAYS '<=' internally: the loader
///         normalizes '>=' LL rows by negating coefficients and rhs.)
///         All duality-fixing signs below are therefore the MAX-convention
///         mirror of the paper's min-convention Theorem 2, and the sign
///         convention is pinned by check/bilevel/TestLLPresolve.cpp.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_LL_PRESOLVE_CCT
#define HIGHS_BILEVEL_LL_PRESOLVE_CCT 1

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/instance_data.hpp>

namespace highs::bilevel
{
  namespace core
  {

    /// One recorded reduction (spec C1.d).  `idx` is a GLOBAL variable index
    /// for variable-side reductions and a GLOBAL constraint index for
    /// row-side reductions; `value` is the fixing value / pinned lambda.
    enum class LLReductionKind
    {
      DUALITY_FIX_LB,   //< follower var pinned at its lower bound
      DUALITY_FIX_UB,   //< follower var pinned at its upper bound
      DEAD_ROW,         //< LL inequality can never bind -> lambda := 0
      FORCED_ROW,       //< LL inequality always binds -> sense flipped to '='
      BOUND_RELEASE_LB, //< follower lb can never be active -> mu_lb := 0
      BOUND_RELEASE_UB, //< follower ub can never be active -> mu_ub := 0
      LAMBDA_PIN,       //< stationarity pins lambda (0 => dead, >0 => flip)
    };

    struct LL_Reduction
    {
      LLReductionKind kind;
      int             idx;
      double          value;
    };

    /// Aggregated statistics (spec C1.d + C3).  `pairs_removed` (Delta k) is
    /// the headline number: complementarity pairs whose registration is
    /// skipped, i.e. branching dimensions removed.
    struct LL_Presolve_Stats
    {
      int    duality_fix_lb      = 0;
      int    duality_fix_ub      = 0;
      int    dead_rows           = 0;
      int    forced_rows         = 0;
      int    bound_releases_lb   = 0;
      int    bound_releases_ub   = 0;
      int    lambda_pinned       = 0;
      int    pairs_removed       = 0;
      int    fbbt_rounds         = 0;
      int    lambda_ubs_committed = 0;  //< C3: finite lambda ubs committed
      int    mu_ubs_committed     = 0;  //< C3: finite mu ubs committed
      // C3b (HBS_LAMBDA_COMPL_FBBT): of the bounds committed above, how many
      // are STRICTLY stronger than what the complementarity-blind
      // fbbt_fixpoint alone derived -- i.e. what the new pass contributed.
      int    compl_ubs_committed  = 0;
      int    compl_ubs_newly_finite = 0;  //< of those, previously +inf
      int    compl_ubs_derived    = 0;    //< derived (pre-commit) tightenings
      int    compl_rounds         = 0;    //< generic<->complementarity sweeps
      double secs                = 0.0;

      int  bound_releases() const { return bound_releases_lb + bound_releases_ub; }
      bool fired() const
      {
        return duality_fix_lb || duality_fix_ub || dead_rows || forced_rows ||
               bound_releases_lb || bound_releases_ub || lambda_pinned ||
               pairs_removed || lambda_ubs_committed || mu_ubs_committed;
      }
    };

    /**
     * @class LLPresolve
     * @brief Follower-only presolve (spec C1) + stationarity lambda-ub FBBT
     *        at model build (spec C3).
     *
     * Usage (KktReformulation::build_model):
     *   1. run(data)                -- BEFORE ModelBuilder::hpr.  Pins bounds
     *      in data.primal_vars and flips LL row senses in
     *      data.constraint_sense; records everything else.
     *   2. apply_dual_side(...)     -- AFTER ModelBuilder::dual_lower_level.
     *      Zeroes the dual columns of dead rows / released bounds / fixed
     *      vars, so add_complementarity_pairs' existing "ub <= 1e-8" guard
     *      skips the corresponding pairs.
     *   3. lambda_fbbt_commit(...)  -- C3: stationarity interval FBBT over
     *      the (post-zeroing) dual columns; commits finite upper bounds.
     *
     * Env gates: HBS_LL_PRESOLVE (master, default on; "off"/"0" disables),
     * sub-gates HBS_LL_DUALITY_FIX / HBS_LL_DEADROWS / HBS_LL_ELASTIC (each
     * default on when the master gate is on), and HBS_LAMBDA_FBBT for C3
     * (independent of the master gate, default on).
     */
    class LLPresolve
    {
    public:
      using Real         = double;
      using Index        = int;
      using Count        = int;
      using InstanceData = highs::bilevel::util::InstanceData<Real, Index, Count>;

      // --------------------------------------------------------------------
      // env gates ("off"/"0"/"false"/"no" disable; unset/anything else = on)
      // --------------------------------------------------------------------
      static bool env_gate_on(const char* name)
      {
        const char* v = std::getenv(name);
        if (!v) return true;
        std::string s(v);
        std::transform(s.begin(), s.end(), s.begin(),
                       [](unsigned char c) { return std::tolower(c); });
        return !(s == "off" || s == "0" || s == "false" || s == "no");
      }

      /// Opt-IN gate: unset means OFF (mirror of env_gate_on, used by the
      /// experimental C3b complementarity-aware pass).
      static bool env_opt_in(const char* name)
      {
        const char* v = std::getenv(name);
        if (!v) return false;
        std::string s(v);
        std::transform(s.begin(), s.end(), s.begin(),
                       [](unsigned char c) { return std::tolower(c); });
        return !(s.empty() || s == "off" || s == "0" || s == "false" || s == "no");
      }

      // --------------------------------------------------------------------
      // C1 -- data-level presolve.  Must run BEFORE ModelBuilder::hpr.
      // --------------------------------------------------------------------
      void
      run(InstanceData& data)
      {
        const auto t0 = std::chrono::steady_clock::now();
        enabled_ = env_gate_on("HBS_LL_PRESOLVE");
        const Index n_vars = data.num_primal_vars;
        const Index n_ll_rows = data.ll_num_primal_constraints;
        fixed_side_.assign(n_vars, 0);
        fixed_value_.assign(n_vars, Real(0));
        released_lb_.assign(n_vars, 0);
        released_ub_.assign(n_vars, 0);
        dead_row_.assign(n_ll_rows, 0);
        flipped_row_.assign(n_ll_rows, 0);
        if (!enabled_) return;

        // Quadratic follower data (Gl) changes both the duality-fixing rule
        // and the stationarity system (Gl*y terms); none of the certificates
        // below cover it.  The fork's KKT path requires an LP follower
        // anyway (loader ensures Hl empty; LL vars relaxed), but be
        // defensive: a nonzero Gl silently disables the whole component.
        if (data.Gl.num_nonzeros() > 0 || data.Hl.num_nonzeros() > 0)
          {
            enabled_ = false;
            return;
          }

        build_ll_structure(data);

        // Rule order matters: fixings shrink the boxes the FBBT uses.
        if (env_gate_on("HBS_LL_DUALITY_FIX")) duality_fixing(data);
        if (env_gate_on("HBS_LL_DEADROWS"))    fbbt_rows_and_bounds(data);
        if (env_gate_on("HBS_LL_ELASTIC"))     elastic_chain(data);

        stats_.secs += std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - t0).count();
      }

      // --------------------------------------------------------------------
      // C1 dual-side application.  Must run AFTER ModelBuilder::
      // dual_lower_level appended the dual columns (layout: lambda per LL
      // row, then mu_lb per ll_var_with_lb_idxs, then mu_ub per
      // ll_var_with_ub_idxs, all starting at first_dual_var_idx).
      //
      // Zeroing certificates (each makes add_complementarity_pairs' guard
      // skip the pair):
      //  * dead row r: activity < rhs at EVERY follower-feasible point (of
      //    the pinned model), so the row never binds and complementarity
      //    forces lambda_r = 0 at every KKT point.  Commit ub := 0.
      //  * released bound: the bound can never be active, so its mu is 0 at
      //    every KKT point.  Commit ub := 0.
      //  * duality-fixed var: y_j sits at ONE bound, so the OPPOSITE bound
      //    is strictly slack at every point -> its mu is 0.  The mu of the
      //    FIXED side must stay free-ranged [0, inf): it absorbs the reduced
      //    cost in stationarity row (*) (zeroing BOTH sides would constrain
      //    lambda through row (*) and can make the model infeasible).  The
      //    fixed side's pair disappears on the primal side instead: the
      //    Tier-1 pair carrier (y_j itself, ub 0) or the bound-slack column
      //    (identically 0 for a fixed var; see add_complementarity_pairs).
      // --------------------------------------------------------------------
      void
      apply_dual_side(Highs& model, const InstanceData& data,
                      Index first_dual_var_idx)
      {
        if (!enabled_) return;
        const auto t0 = std::chrono::steady_clock::now();
        const Index n_ll_rows = data.ll_num_primal_constraints;

        for (Index r = 0; r < n_ll_rows; ++r)
          if (dead_row_[r])
            {
              ::highs::bilevel::util::hgs_ub(model, first_dual_var_idx + r, 0.0);
              ++stats_.pairs_removed;  // row pair skipped by the <=1e-8 guard
            }
        // Flipped rows ('=' in data now) already lost their pair: equality
        // LL rows get free duals and no row pair in add_complementarity_
        // slacks.  Count them here so pairs_removed is complete.
        for (Index r = 0; r < n_ll_rows; ++r)
          if (flipped_row_[r]) ++stats_.pairs_removed;

        Count pos = 0;
        for (Index var_idx : data.ll_var_with_lb_idxs)
          {
            const Index dual_col = first_dual_var_idx + n_ll_rows + pos;
            if (released_lb_[var_idx] || fixed_side_[var_idx] == 'u')
              ::highs::bilevel::util::hgs_ub(model, dual_col, 0.0);
            // lb pair removed for: release / ub-fix (mu_lb zeroed above) or
            // lb-fix (primal-side carrier fixed to 0).
            if (released_lb_[var_idx] || fixed_side_[var_idx] != 0)
              ++stats_.pairs_removed;
            ++pos;
          }
        pos = 0;
        for (Index var_idx : data.ll_var_with_ub_idxs)
          {
            const Index dual_col = first_dual_var_idx + n_ll_rows +
              data.ll_num_var_with_lb + pos;
            if (released_ub_[var_idx] || fixed_side_[var_idx] == 'l')
              ::highs::bilevel::util::hgs_ub(model, dual_col, 0.0);
            if (released_ub_[var_idx] || fixed_side_[var_idx] != 0)
              ++stats_.pairs_removed;
            ++pos;
          }
        stats_.secs += std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - t0).count();
      }

      // --------------------------------------------------------------------
      // C3 -- lambda-ub FBBT at model build (gate HBS_LAMBDA_FBBT, default
      // on, INDEPENDENT of the master gate).  Runs the stationarity interval
      // FBBT seeded from the KKT model's CURRENT dual column bounds (so it
      // sees the C1 zeroings and the equality rows' free lambdas) and
      // commits every finite derived upper bound as a column bound.  These
      // are master-valid facts: any KKT point's dual block satisfies
      // stationarity + the dual sign constraints, and the derived bounds are
      // interval consequences of exactly those -- committing an implied
      // bound never changes the feasible set, but it feeds the McCormick /
      // OBBT / SD / Balas machinery ("the interdiction lever is finite
      // lambda bounds").  No follower-primal data is touched.
      // --------------------------------------------------------------------
      void
      lambda_fbbt_commit(Highs& model, const InstanceData& data,
                         Index first_dual_var_idx)
      {
        if (!env_gate_on("HBS_LAMBDA_FBBT")) return;
        if (data.Gl.num_nonzeros() > 0 || data.Hl.num_nonzeros() > 0) return;
        const auto t0 = std::chrono::steady_clock::now();
        // structure may not have been built if the master gate is off
        if (stat_rows_.empty()) build_ll_structure(data);

        const Index n_ll_rows = data.ll_num_primal_constraints;
        const Index n_dual = n_ll_rows + data.ll_num_var_with_lb +
                             data.ll_num_var_with_ub;
        std::vector<Real> lo(n_dual), hi(n_dual);
        for (Index k = 0; k < n_dual; ++k)
          {
            lo[k] = ::highs::bilevel::util::hgs_lb(model, first_dual_var_idx + k);
            hi[k] = ::highs::bilevel::util::hgs_ub(model, first_dual_var_idx + k);
          }
        bool infeasible = false;
        stats_.fbbt_rounds +=
          fbbt_fixpoint(stat_rows_, lo, hi, kMaxRounds, kWorkLimit, infeasible);

        // ---- C3b: complementarity-aware pass (HBS_LAMBDA_COMPL_FBBT) -------
        // Runs AFTER the generic fixpoint and alternates with it: the derived
        // bound-dual ubs are new intervals the generic FBBT can push back
        // through stationarity onto the row duals, which in turn sharpens
        // r_j.  `hi_generic` freezes what the complementarity-BLIND pass alone
        // achieved, so the commit loop can attribute each committed bound.
        std::vector<Real> hi_generic;
        const bool compl_on = env_opt_in("HBS_LAMBDA_COMPL_FBBT");
        if (compl_on && !infeasible)
          {
            hi_generic = hi;
            for (int round = 0; round < kComplRounds; ++round)
              {
                ++stats_.compl_rounds;
                const int n_new = complementarity_bound_pass(
                    model, data, first_dual_var_idx, lo, hi,
                    &stats_.compl_ubs_newly_finite);
                stats_.compl_ubs_derived += n_new;
                if (n_new == 0) break;
                stats_.fbbt_rounds += fbbt_fixpoint(stat_rows_, lo, hi,
                                                    kMaxRounds, kWorkLimit,
                                                    infeasible);
                if (infeasible) break;
              }
          }

        // An interval-infeasible stationarity system would mean the KKT model
        // has no dual-feasible point at all; leave that verdict to the solver
        // and commit nothing (conservative).
        if (!infeasible)
          {
            const Real inf = std::numeric_limits<Real>::infinity();
            for (Index k = 0; k < n_dual; ++k)
              {
                if (!(hi[k] < inf) || hi[k] > kCommitCap) continue;
                const Index col = first_dual_var_idx + k;
                // Outward safety margin (same rationale as the SD refiner's
                // sdUb): the bound feeds cut machinery that can be exactly
                // tight at the optimum, so never commit a razor-tight value.
                const Real safe_ub = hi[k] + kSafeMargin * (1.0 + std::fabs(hi[k]));
                // Do NOT clamp the FIXED-side bound dual of a duality-fixed
                // variable.  C1.a pins y_j at one bound and apply_dual_side
                // deliberately leaves that side's mu free-ranged [0, inf):
                // stationarity row (*) becomes  mu_fixed = d_j - sum_i D_ij
                // lambda_i, and that mu is the ONLY term left to absorb the
                // follower reduced cost (the opposite-side mu is zeroed).
                // When every LL row incident to y_j is dead (lambda_i := 0)
                // the stationarity FBBT pins mu_fixed to exactly d_j and C3
                // would commit mu_fixed <= d_j.  The commit is *redundant*
                // (stationarity + the committed lambda := 0 already force
                // mu_fixed = d_j, so no branching lever is lost by skipping
                // it), but NOT inert: turning that free dual into a
                // finite-ub column flips it from "kept free" to "clamped" in
                // the downstream complementarity presolve / node strong-
                // duality handling, which then reports feasible nodes as
                // Infeasible (the fast0507_0_100 / vpphard_50_50 bug -- the
                // interaction of C1.a duality fixing and C1.b dead rows,
                // surfaced through C3).  Skipping the fixed side keeps every
                // sound reduction (dead-row lambda := 0, opposite-side
                // mu := 0, and all non-fixed-side C3 bounds still commit)
                // while honoring apply_dual_side's free-mu invariant.
                if (k >= n_ll_rows && is_fixed_side_dual(data, n_ll_rows, k))
                  continue;
                if (safe_ub < ::highs::bilevel::util::hgs_ub(model, col))
                  {
                    ::highs::bilevel::util::hgs_ub(model, col, safe_ub);
                    if (k < n_ll_rows) ++stats_.lambda_ubs_committed;
                    else               ++stats_.mu_ubs_committed;
                    // Attribution: strictly stronger than the generic-only
                    // fixpoint => the complementarity pass produced it.
                    if (!hi_generic.empty() &&
                        (!(hi_generic[k] < inf) || hi[k] < hi_generic[k] - kImprEps))
                      ++stats_.compl_ubs_committed;
                  }
              }
          }
        stats_.secs += std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - t0).count();
      }

      // --------------------------------------------------------------------
      // queries for add_complementarity_pairs (a presolve-fixed variable's
      // bound residual is identically zero, so its pair is skipped)
      // --------------------------------------------------------------------
      // True when local dual id `k` (>= n_ll_rows) is the bound dual of the
      // bound at which a duality-fixed variable was pinned -- the side
      // apply_dual_side keeps free-ranged.  Used by lambda_fbbt_commit (C3) to
      // avoid clamping that mu (see the note at the commit site).
      bool
      is_fixed_side_dual(const InstanceData& data, Index n_ll_rows, Index k) const
      {
        const Index n_lb = (Index)data.ll_num_var_with_lb;
        if (k < n_ll_rows + n_lb)
          {
            const Index v = data.ll_var_with_lb_idxs[k - n_ll_rows];
            return fixed_side_[v] == 'l';
          }
        const Index v = data.ll_var_with_ub_idxs[k - n_ll_rows - n_lb];
        return fixed_side_[v] == 'u';
      }

      bool fixed_at_lb(Index var_idx) const
      {
        return var_idx >= 0 && var_idx < (Index)fixed_side_.size() &&
               fixed_side_[var_idx] == 'l';
      }
      bool fixed_at_ub(Index var_idx) const
      {
        return var_idx >= 0 && var_idx < (Index)fixed_side_.size() &&
               fixed_side_[var_idx] == 'u';
      }

      bool enabled() const { return enabled_; }
      const LL_Presolve_Stats&        stats()      const { return stats_; }
      const std::vector<LL_Reduction>& reductions() const { return reductions_; }

      // --------------------------------------------------------------------
      // C4 -- runtime report, printed next to "Bilevel structure".  One quiet
      // line when nothing fired, the full block otherwise.
      // --------------------------------------------------------------------
      void
      print_report() const
      {
        auto row = [](const std::string& label, const std::string& value) {
          std::cout << "  " << std::left << std::setw(16) << label << value
                    << "\n";
        };
        std::cout << "Lower-level presolve\n";
        if (!env_gate_on("HBS_LL_PRESOLVE"))
          {
            row("Status", std::string("off (HBS_LL_PRESOLVE)") +
                (env_gate_on("HBS_LAMBDA_FBBT")
                   ? ", lambda-ub FBBT on: " +
                     std::to_string(stats_.lambda_ubs_committed) + " committed"
                   : ", lambda-ub FBBT off"));
            std::cout << "\n";
            return;
          }
        if (!stats_.fired())
          {
            row("No reductions", "");
            std::ostringstream oss;
            oss << std::fixed << std::setprecision(3) << stats_.secs << " s";
            row("Wall time", oss.str());
            std::cout << "\n";
            return;
          }
        {
          std::ostringstream oss;
          oss << (stats_.duality_fix_lb + stats_.duality_fix_ub) << " (lb "
              << stats_.duality_fix_lb << ", ub " << stats_.duality_fix_ub
              << ")";
          row("Duality fixings", oss.str());
        }
        row("Dead rows", std::to_string(stats_.dead_rows));
        row("Forced rows", std::to_string(stats_.forced_rows));
        {
          std::ostringstream oss;
          oss << stats_.bound_releases() << " (lb " << stats_.bound_releases_lb
              << ", ub " << stats_.bound_releases_ub << ")";
          row("Bound releases", oss.str());
        }
        {
          std::ostringstream oss;
          oss << stats_.lambda_pinned;
          if (!pin_values_.empty())
            {
              oss << " (values:";
              const std::size_t show = std::min<std::size_t>(pin_values_.size(), 8);
              for (std::size_t i = 0; i < show; ++i)
                oss << " " << pin_values_[i];
              if (pin_values_.size() > show) oss << " ...";
              oss << ")";
            }
          row("Lambda pins", oss.str());
        }
        row("Pairs removed", std::to_string(stats_.pairs_removed));
        {
          // FBBT here commits finite upper bounds on the dual (lambda/mu)
          // columns; the committed count is what it tightened.
          std::ostringstream oss;
          const int tightened =
            stats_.lambda_ubs_committed + stats_.mu_ubs_committed;
          oss << "tightened " << tightened << " bounds in " << stats_.fbbt_rounds
              << " rounds";
          if (stats_.mu_ubs_committed)
            oss << " (incl " << stats_.mu_ubs_committed << " mu)";
          row("FBBT", oss.str());
        }
        if (env_opt_in("HBS_LAMBDA_COMPL_FBBT"))
          {
            std::ostringstream oss;
            oss << stats_.compl_ubs_committed << " of them (derived "
                << stats_.compl_ubs_derived << ", newly finite "
                << stats_.compl_ubs_newly_finite << ") in "
                << stats_.compl_rounds << " sweeps";
            row("Compl FBBT", oss.str());
          }
        {
          std::ostringstream oss;
          oss << std::fixed << std::setprecision(3) << stats_.secs << " s";
          row("Wall time", oss.str());
        }
        std::cout << "\n";
      }

    private:
      // tolerances -----------------------------------------------------------
      // Optimism catch: |dl_j| <= kObjEps never fixes (a zero-cost follower
      // var can be tie-broken by the leader; fixing it would silently turn
      // the optimistic solution pessimistic -- paper section 3.4).  Kept at
      // 1e-7 (not 1e-9) so a file-level rounding artifact of an intended
      // zero cannot silently violate the catch (review finding 4).
      static constexpr Real kObjEps    = 1e-7;
      // Strictness margin for "provably" dead / forced / released, matched to
      // the LP primal feasibility tolerance and to the certificate-ceiling
      // prototype (scripts/ll_presolve_sweep_prototype.py, EPS = 1e-6).
      static constexpr Real kCertEps   = 1e-6;
      // Exactness margin for the forced-row ('<=' -> '=') flip: the flip's
      // certificate needs act_lo >= b exactly (see the deduction site), so
      // only floating-point dust is tolerated -- NOT feasibility slack.
      static constexpr Real kForcedEps = 1e-9;
      // FBBT division guard: skip pivots with |a| below this when deriving
      // scratch bounds -- tiny stored coefficients yield huge-but-finite
      // bounds that would then feed strict-inequality certificates
      // (review finding 3).
      static constexpr Real kDivEps    = 1e-10;
      // Interval improvement threshold inside the FBBT (prototype parity).
      static constexpr Real kImprEps   = 1e-9;
      // Lambda pin detection: interval width for "pinned", positivity floor.
      static constexpr Real kPinGap    = 1e-7;
      static constexpr Real kPosTol    = 1e-7;
      // C3 commit hygiene: outward margin and an absurd-bound cap.
      static constexpr Real kSafeMargin = 1e-9;
      static constexpr Real kCommitCap  = 1e14;
      // C3b: minimum lb_j < ub_j separation for the complementarity
      // disjunction to survive numerics -- the same > 2 * mip-feastol margin
      // the derived dual-dual pairs use (kkt_reformulation.hpp, min_sep).
      static constexpr Real kPairSep    = 1e-5;
      // C3b: outward slack for the complementarity dust a numerically
      // feasible point may carry on the OTHER bound dual (feastol-sized).
      static constexpr Real kComplSlack = 1e-6;
      // C3b: alternation cap between the generic FBBT and the
      // complementarity pass (each feeds the other; converges fast).
      static constexpr int  kComplRounds = 4;
      // FBBT budgets: round cap (spec default 10) + coefficient-visit limit.
      static constexpr int  kMaxRounds = 10;
      static constexpr long kWorkLimit = 20000000L;
      // Verification-loop cap for the elastic flips (monotone shrink, so this
      // is only a backstop).
      static constexpr int  kMaxFlipVerifyIters = 10;

      // one interval row: sum_j val[j] * x[idx[j]]  {<=, =}  rhs -------------
      struct FbbtRow
      {
        std::vector<Index> idx;
        std::vector<Real>  val;
        Real               rhs = 0.0;
        bool               eq  = false;
      };

      // ----------------------------------------------------------------------
      // shared fixpoint interval FBBT.  Tightens lo/hi in place; returns the
      // number of rounds executed.  Infinity-safe residuals: a variable's own
      // infinite contribution must not poison its residual (single-inf trick).
      // ----------------------------------------------------------------------
      static int
      fbbt_fixpoint(const std::vector<FbbtRow>& rows, std::vector<Real>& lo,
                    std::vector<Real>& hi, int max_rounds, long work_limit,
                    bool& infeasible)
      {
        const Real inf = std::numeric_limits<Real>::infinity();
        infeasible = false;
        long work = 0;
        int round = 0;
        for (; round < max_rounds; ++round)
          {
            bool changed = false;
            for (const FbbtRow& row : rows)
              {
                const std::size_t nnz = row.idx.size();
                work += (long)nnz;
                if (work > work_limit) return round + 1;
                // activity bounds with per-side infinity counters
                Real act_lo = 0.0, act_hi = 0.0;
                int n_lo_inf = 0, n_hi_inf = 0;
                for (std::size_t p = 0; p < nnz; ++p)
                  {
                    const Real a = row.val[p];
                    const Index j = row.idx[p];
                    const Real clo = a > 0 ? a * lo[j] : a * hi[j];
                    const Real chi = a > 0 ? a * hi[j] : a * lo[j];
                    if (clo == -inf) ++n_lo_inf; else act_lo += clo;
                    if (chi ==  inf) ++n_hi_inf; else act_hi += chi;
                  }
                for (std::size_t p = 0; p < nnz; ++p)
                  {
                    const Real a = row.val[p];
                    if (std::abs(a) < kDivEps) continue;
                    const Index j = row.idx[p];
                    const Real clo = a > 0 ? a * lo[j] : a * hi[j];
                    const Real chi = a > 0 ? a * hi[j] : a * lo[j];
                    // residual activity of the OTHER variables
                    const int rlo_inf = n_lo_inf - (clo == -inf ? 1 : 0);
                    const int rhi_inf = n_hi_inf - (chi ==  inf ? 1 : 0);
                    const Real rlo = rlo_inf > 0 ? -inf
                                     : act_lo - (clo == -inf ? 0.0 : clo);
                    const Real rhi = rhi_inf > 0 ? inf
                                     : act_hi - (chi ==  inf ? 0.0 : chi);
                    // upper side  a*x_j <= rhs - rlo  (valid for '<=' and '=')
                    if (rlo > -inf)
                      {
                        const Real q = (row.rhs - rlo) / a;
                        if (a > 0)
                          {
                            if (q < hi[j] - kImprEps) { hi[j] = q; changed = true; }
                          }
                        else
                          {
                            if (q > lo[j] + kImprEps) { lo[j] = q; changed = true; }
                          }
                      }
                    // lower side  a*x_j >= rhs - rhi  (equality rows only)
                    if (row.eq && rhi < inf)
                      {
                        const Real q = (row.rhs - rhi) / a;
                        if (a > 0)
                          {
                            if (q > lo[j] + kImprEps) { lo[j] = q; changed = true; }
                          }
                        else
                          {
                            if (q < hi[j] - kImprEps) { hi[j] = q; changed = true; }
                          }
                      }
                    if (lo[j] > hi[j] + kCertEps) { infeasible = true; return round + 1; }
                  }
              }
            if (!changed) { ++round; break; }
          }
        return round;
      }

      // ----------------------------------------------------------------------
      // C3b -- COMPLEMENTARITY-AWARE bound-dual upper bounds.
      //
      // Stationarity row (*) for LL primal var y_j reads
      //
      //     - sum_i D_ij lambda_i  +  mu_lb_j  -  mu_ub_j  =  -dl_j ,
      //
      // i.e., with the follower reduced cost
      //
      //     r_j  :=  -dl_j  +  sum_i D_ij lambda_i        (ROW duals only),
      //
      //     mu_lb_j - mu_ub_j = r_j .
      //
      // DEDUCTION.  When lb_j < ub_j STRICTLY, complementarity gives what
      // generic interval FBBT cannot: at most one of the two bound duals is
      // positive, hence
      //
      //     mu_lb_j <= max(0,  r_j^max)      mu_ub_j <= max(0, -r_j^min) .
      //
      // PROOF (ub side; the lb side is the mirror image).  If mu_ub_j = 0 the
      // bound holds trivially since max(0, .) >= 0.  If mu_ub_j > 0 then
      // complementarity mu_ub_j * (ub_j - y_j) = 0 forces y_j = ub_j; because
      // lb_j < ub_j we get y_j != lb_j, so the OTHER complementarity
      // mu_lb_j * (y_j - lb_j) = 0 forces mu_lb_j = 0, and (*) collapses to
      // mu_ub_j = -r_j <= -r_j^min <= max(0, -r_j^min).  QED.
      //
      // Generic FBBT on the same row can only conclude
      // mu_lb_j <= r_j^max + ub(mu_ub_j), which is +inf because bound duals
      // are born [0, inf) -- this is exactly why the complementarity-BLIND
      // fbbt_fixpoint above cannot find these bounds.
      //
      // VALIDITY COMPOSITION.  The derived number is only as valid as the
      // ROW-dual bounds it consumes, and the two ingredients compose as:
      //   * complementarity itself is a MASTER fact -- it holds at every
      //     feasible point of the KKT model (and, when HBS_SD_EXACT replaced
      //     the pairs by the exact strong-duality row, at every INTEGER
      //     feasible point, since LP primal feasibility + dual feasibility +
      //     equal objectives is equivalent to complementary slackness);
      //   * the lambda_i bounds are read from the KKT model as it stands at
      //     this point of build_model(), i.e. from dual_lower_level's sign
      //     constraints, apply_dual_side's dead-row/released-bound zeroings
      //     and the generic stationarity FBBT -- ALL of them "every feasible
      //     point satisfies this" facts, none cutoff- or incumbent-dependent.
      // So the result inherits master validity.  Should this pass ever be
      // moved AFTER derive_and_apply_lambda_bounds() (whose certificates are
      // of the weaker "SOME optimal dual satisfies this" kind, see
      // lambda_bound_derivation.hpp), the composition still preserves "at
      // least one optimum survives" -- but the RESULT must then be marked the
      // same weaker way, and it must never consume a bound that is valid only
      // under the current cutoff/incumbent.  Nothing of that kind is readable
      // here, which is why the pass sits where it sits.
      //
      // The derived bound is relaxed outward by kComplSlack before use: the
      // MIP enforces complementarity only to its feasibility tolerance, so a
      // numerically feasible point may carry mu_lb_j = O(feastol) dust while
      // y_j sits at ub_j, which shifts mu_ub_j by the same dust.
      //
      // MEASURED 2026-08-09 -- WHY THIS IS DEFAULT OFF.
      // The pass fires exactly where predicted (bound-dual ubs newly finite:
      // interdiction40-1/40-7 40, 45-1 45, 50-1/50-3 50, 55-10 55,
      // hp1.dat-100 28, general20-20-10-20-20-4 20, synth_elastic 2,
      // bmilplib_110_10 0) and is INERT for the search: over 11 OFF/ON cells
      // at -t 120 every objective is identical, every status is identical,
      // the Complementarity cut counts move by a few percent in both
      // directions, and the node deltas (-13% to +10%) sit well inside the
      // documented 29%-sd pure-pair seed noise -- an 8-seed paired run on
      // interdiction40-1/45-1/50-1 and general20 confirms no effect.
      //
      // Worse, it TRIPS THE SOUNDNESS GATE.  On
      // general20-20-10-20-20-4 -X with the default seed the flag makes the
      // solver claim Optimal at -197.361653272 instead of the true
      // -201.513513514 (1 of 20 flag-ON seed/mode cells wrong, 0 of 20 with
      // the flag off), and DEBUGSOL aborts there on a root-level,
      // non-branching ub change of a [0,1] primal column.  The committed
      // bounds are NOT the excluding fact -- the true optimum satisfies every
      // one of them with a ~10x margin -- the exclusion happens downstream:
      // HIGHS_COMPL_BPC=0 or HIGHS_COMPL_GLOBALIZE=0 restores the correct
      // answer, i.e. the newly finite bound-dual ubs unlock bound-product
      // cuts whose shifted-apex globalization pools something that is not
      // globally valid.  Until that consumer is fixed, a finite mu ub is a
      // liability rather than the "interdiction lever" it was expected to be
      // -- the same lesson as the fixed-side skip documented at the commit
      // site, one layer further out.
      //
      // Returns the number of strict tightenings written into `hi`.
      int
      complementarity_bound_pass(Highs& model, const InstanceData& data,
                                 Index first_dual_var_idx,
                                 const std::vector<Real>& lo,
                                 std::vector<Real>& hi, int* newly_finite)
      {
        const Real inf = std::numeric_limits<Real>::infinity();
        const Index n_ll_rows = data.ll_num_primal_constraints;
        const Index n_lb      = (Index)data.ll_num_var_with_lb;
        int n_tight = 0;

        for (std::size_t t = 0; t < stat_rows_.size(); ++t)
          {
            const FbbtRow& row = stat_rows_[t];
            const Index    j   = stat_row_var_[t];
            // Both bound duals must exist: the disjunction needs two bounds.
            // (With only one bound dual present, (*) already determines it
            // exactly and the generic FBBT is not weaker.)
            if (mu_lb_pos_[j] < 0 || mu_ub_pos_[j] < 0) continue;
            // A duality-fixed variable has lb == ub; the free-ranged
            // fixed-side mu must not be clamped (see the long note at the
            // commit site).  Belt and braces on top of the width test.
            if (fixed_side_[j] != 0) continue;
            // STRICT lb_j < ub_j, with the same separation margin the derived
            // dual-dual pairs use (> 2 * mip feastol): closer than that, a
            // numerically feasible point can sit at BOTH bounds at once and
            // the disjunction evaporates.
            const Real ylb = ::highs::bilevel::util::hgs_lb(model, j);
            const Real yub = ::highs::bilevel::util::hgs_ub(model, j);
            if (!(yub - ylb > kPairSep)) continue;

            // r_j interval from the ROW duals of this stationarity row: walk
            // the row and skip the two +1/-1 bound-dual entries (local id
            // >= n_ll_rows).  S = sum of the lambda terms AS STORED (that is
            // -sum_i D_ij lambda_i), so r_j = rhs - S.
            Real s_lo = 0.0, s_hi = 0.0;
            for (std::size_t p = 0; p < row.idx.size(); ++p)
              {
                const Index k = row.idx[p];
                if (k >= n_ll_rows) continue;  // bound dual, not a row dual
                const Real a = row.val[p];
                const Real clo = a > 0 ? a * lo[k] : a * hi[k];
                const Real chi = a > 0 ? a * hi[k] : a * lo[k];
                if (s_lo != -inf) s_lo = (clo == -inf) ? -inf : s_lo + clo;
                if (s_hi !=  inf) s_hi = (chi ==  inf) ?  inf : s_hi + chi;
              }
            const Real r_max = (s_lo == -inf) ?  inf : row.rhs - s_lo;
            const Real r_min = (s_hi ==  inf) ? -inf : row.rhs - s_hi;

            const Index k_lb = n_ll_rows + mu_lb_pos_[j];
            const Index k_ub = n_ll_rows + n_lb + mu_ub_pos_[j];
            const Real  cand_lb = (r_max ==  inf) ? inf : std::max(Real(0), r_max);
            const Real  cand_ub = (r_min == -inf) ? inf : std::max(Real(0), -r_min);

            // Diagnostic knob (HBS_LAMBDA_COMPL_PAD): add a constant to every
            // derived bound.  A large pad keeps the bound FINITE while making
            // it far too weak to be the binding fact anywhere -- the exact
            // discriminator between "this bound is too tight (wrong)" and
            // "some downstream consumer mishandles a finite bound-dual ub".
            static const Real pad = [] {
              const char* p = std::getenv("HBS_LAMBDA_COMPL_PAD");
              return p ? std::atof(p) : 0.0;
            }();
            auto apply = [&](Index k, Real cand) {
              if (!(cand < inf)) return;
              const Real safe = cand + pad + kComplSlack +
                                kSafeMargin * (1.0 + std::fabs(cand));
              if (safe < hi[k] - kImprEps)
                {
                  if (newly_finite && !(hi[k] < inf)) ++(*newly_finite);
                  hi[k] = safe;
                  ++n_tight;
                }
            };
            apply(k_lb, cand_lb);
            apply(k_ub, cand_ub);
          }
        (void)first_dual_var_idx;
        return n_tight;
      }

      static void
      row_activity(const FbbtRow& row, const std::vector<Real>& lo,
                   const std::vector<Real>& hi, Real& act_lo, Real& act_hi)
      {
        const Real inf = std::numeric_limits<Real>::infinity();
        act_lo = 0.0; act_hi = 0.0;
        for (std::size_t p = 0; p < row.idx.size(); ++p)
          {
            const Real a = row.val[p];
            const Index j = row.idx[p];
            const Real clo = a > 0 ? a * lo[j] : a * hi[j];
            const Real chi = a > 0 ? a * hi[j] : a * lo[j];
            if (act_lo != -inf) act_lo = clo == -inf ? -inf : act_lo + clo;
            if (act_hi !=  inf) act_hi = chi ==  inf ?  inf : act_hi + chi;
          }
      }

      // ----------------------------------------------------------------------
      // structure caches (built once from data; row indices are LOCAL LL row
      // indices r = global - ul_num_primal_constraints)
      // ----------------------------------------------------------------------
      void
      build_ll_structure(const InstanceData& data)
      {
        const Index n_vars = data.num_primal_vars;
        const Index n_ll_rows = data.ll_num_primal_constraints;
        const Index ul_rows = data.ul_num_primal_constraints;

        // dense follower objective (MAX convention, see file header)
        dl_.assign(n_vars, 0.0);
        for (Count p = 0; p < data.dl.num_nonzeros(); ++p)
          dl_[data.dl.index(p)] += data.dl.value(p);

        // dense LL rhs
        ll_rhs_.assign(n_ll_rows, 0.0);
        for (Count p = 0; p < data.b.num_nonzeros(); ++p)
          {
            const Index r = data.b.index(p) - ul_rows;
            if (r >= 0 && r < n_ll_rows) ll_rhs_[r] += data.b.value(p);
          }

        // LL primal rows (C block: leader vars, D block: follower vars) as
        // FBBT rows over the GLOBAL variable index space.  LL inequality rows
        // are always '<=' internally (loader normalization); '=' stays '='.
        ll_rows_.assign(n_ll_rows, FbbtRow());
        for (Index r = 0; r < n_ll_rows; ++r)
          {
            ll_rows_[r].rhs = ll_rhs_[r];
            ll_rows_[r].eq =
              data.constraint_sense[ul_rows + r] == ::highs::bilevel::util::hgs_equal();
          }
        for (Count p = 0; p < data.C.num_nonzeros(); ++p)
          {
            const Index r = data.C.row(p) - ul_rows;
            ll_rows_[r].idx.push_back(data.C.col(p));
            ll_rows_[r].val.push_back(data.C.value(p));
          }
        // D column view for the duality-fixing scan (per follower var:
        // (local row, coeff) pairs)
        dcol_idx_.assign(n_vars, std::vector<Index>());
        dcol_val_.assign(n_vars, std::vector<Real>());
        for (Count p = 0; p < data.D.num_nonzeros(); ++p)
          {
            const Index r = data.D.row(p) - ul_rows;
            const Index j = data.D.col(p);
            ll_rows_[r].idx.push_back(j);
            ll_rows_[r].val.push_back(data.D.value(p));
            dcol_idx_[j].push_back(r);
            dcol_val_[j].push_back(data.D.value(p));
          }

        // Stationarity system (*) over LOCAL dual ids: [0, n_ll_rows) lambda,
        // then mu_lb per ll_var_with_lb_idxs, then mu_ub per
        // ll_var_with_ub_idxs -- the EXACT column layout dual_lower_level
        // appends after first_dual_var_idx.  One equality row per LL primal
        // var j:   -sum_i D_ij lambda_i + mu_lb_j - mu_ub_j = -dl_j.
        mu_lb_pos_.assign(n_vars, -1);
        mu_ub_pos_.assign(n_vars, -1);
        {
          Count pos = 0;
          for (Index v : data.ll_var_with_lb_idxs) mu_lb_pos_[v] = pos++;
          pos = 0;
          for (Index v : data.ll_var_with_ub_idxs) mu_ub_pos_[v] = pos++;
        }
        stat_rows_.clear();
        stat_row_var_.clear();
        for (Index j = data.ul_num_primal_vars; j < n_vars; ++j)
          {
            FbbtRow row;
            row.eq = true;
            row.rhs = -dl_[j];
            for (std::size_t t = 0; t < dcol_idx_[j].size(); ++t)
              {
                row.idx.push_back(dcol_idx_[j][t]);
                row.val.push_back(-dcol_val_[j][t]);
              }
            if (mu_lb_pos_[j] >= 0)
              {
                row.idx.push_back(n_ll_rows + mu_lb_pos_[j]);
                row.val.push_back(1.0);
              }
            if (mu_ub_pos_[j] >= 0)
              {
                row.idx.push_back(n_ll_rows + (Index)data.ll_num_var_with_lb +
                                  mu_ub_pos_[j]);
                row.val.push_back(-1.0);
              }
            if (!row.idx.empty())
              {
                stat_rows_.push_back(std::move(row));
                stat_row_var_.push_back(j);
              }
          }
      }

      // ----------------------------------------------------------------------
      // C1.a -- duality fixing (paper Thm 2, MAX-convention mirror).
      //
      // For follower var y_j with LL objective coefficient dl_j (MAXIMIZED)
      // and coefficients D_ij in the '<='-form LL inequality rows:
      //  * dl_j < -eps and all D_ij >= 0 and lb_j finite -> fix y_j := lb_j.
      //    Certificate: from ANY feasible point, moving y_j down to lb_j
      //    strictly improves the (max) objective and weakly loosens every
      //    '<=' row, so EVERY follower optimum has y_j = lb_j -- for every x
      //    (only dl and y_j's own LL column enter; parametrically valid).
      //  * dl_j > +eps and all D_ij <= 0 and ub_j finite -> fix y_j := ub_j
      //    (symmetric).
      //  * |dl_j| <= eps: NEVER fix (optimism catch, see kObjEps).
      //  * y_j touching any LL equality row: skip (moving y_j is not
      //    feasibility-safe there in either direction).
      // Application = pin lb = ub in data.primal_vars (no structural change);
      // the dual/pair side is handled in apply_dual_side.
      // ----------------------------------------------------------------------
      void
      duality_fixing(InstanceData& data)
      {
        const Real inf = std::numeric_limits<Real>::infinity();
        const Index ul_rows = data.ul_num_primal_constraints;
        for (Index j = data.ul_num_primal_vars; j < data.num_primal_vars; ++j)
          {
            const Real lb = data.primal_vars.lb(j);
            const Real ub = data.primal_vars.ub(j);
            if (ub - lb <= 1e-12) continue;         // already fixed: nothing to do
            const Real d = dl_[j];
            if (std::fabs(d) <= kObjEps) continue;   // optimism catch
            bool touches_eq = false, all_nonneg = true, all_nonpos = true;
            for (std::size_t t = 0; t < dcol_idx_[j].size(); ++t)
              {
                const Index r = dcol_idx_[j][t];
                if (data.constraint_sense[ul_rows + r] ==
                    ::highs::bilevel::util::hgs_equal())
                  {
                    touches_eq = true;
                    break;
                  }
                const Real v = dcol_val_[j][t];
                if (v < 0) all_nonneg = false;
                if (v > 0) all_nonpos = false;
              }
            if (touches_eq) continue;
            if (d < -kObjEps && all_nonneg && lb > -inf)
              {
                data.primal_vars.add_entry(j, lb, lb, data.primal_vars.type(j),
                                           data.primal_vars.name(j));
                fixed_side_[j] = 'l';
                fixed_value_[j] = lb;
                reductions_.push_back({LLReductionKind::DUALITY_FIX_LB, j, lb});
                ++stats_.duality_fix_lb;
              }
            else if (d > kObjEps && all_nonpos && ub < inf)
              {
                data.primal_vars.add_entry(j, ub, ub, data.primal_vars.type(j),
                                           data.primal_vars.name(j));
                fixed_side_[j] = 'u';
                fixed_value_[j] = ub;
                reductions_.push_back({LLReductionKind::DUALITY_FIX_UB, j, ub});
                ++stats_.duality_fix_ub;
              }
          }
      }

      // ----------------------------------------------------------------------
      // C1.b -- shared fixpoint interval FBBT over the LL rows only, with
      // variable boxes = leader bounds (integrality relaxed to the box) +
      // follower bounds POST-fixing.  Scratch arrays only; the model's
      // follower bounds are NEVER tightened (a derived y-bound would change
      // follower data consumed by greedy / fathoming / PADM -- the scratch
      // bounds serve purely as certificates).  The fixpoint is essential:
      // single-round interval arithmetic provably misses the general*
      // reductions (dense-row activities become finite only after y-ubs
      // propagate in).
      //
      // Deductions per LL inequality row r ('<='-form, rhs b_r):
      //  1. dead row:   act_hi < b_r - eps  -> the row can never bind at any
      //     follower-feasible point of the pinned model, so lambda_r = 0 at
      //     every KKT point (safe computable case of paper Thm 3).
      //  2. forced row: act_lo > b_r - eps  -> together with feasibility
      //     (activity <= b_r) the row ALWAYS binds -> flip its sense to '='
      //     in data (equality LL rows get a free dual and no pair; the
      //     feasible set is unchanged, so any lambda sign is certified).
      // Per follower bound (lb side; ub symmetric):
      //  3. bound release: scratch lb' > lb + eps -> the bound can never be
      //     active -> mu_lb = 0 at every KKT point (bound NOT moved).
      //
      // Regime-1 soundness of using OTHER LL rows in a certificate: a dead/
      // forced/release fact must hold at every FOLLOWER-FEASIBLE point, and
      // follower-feasible points satisfy all LL rows simultaneously.  Using
      // C1.a-pinned boxes is sound compositionally: the deductions then hold
      // on the pinned model, which is the model actually solved (and the
      // pinning itself preserved the follower optimal set).
      // ----------------------------------------------------------------------
      void
      fbbt_rows_and_bounds(InstanceData& data)
      {
        const Index n_vars = data.num_primal_vars;
        const Index n_ll_rows = data.ll_num_primal_constraints;
        const Index ul_rows = data.ul_num_primal_constraints;
        scratch_lo_.resize(n_vars);
        scratch_hi_.resize(n_vars);
        for (Index j = 0; j < n_vars; ++j)
          {
            scratch_lo_[j] = data.primal_vars.lb(j);
            scratch_hi_[j] = data.primal_vars.ub(j);
          }
        bool infeasible = false;
        stats_.fbbt_rounds += fbbt_fixpoint(ll_rows_, scratch_lo_, scratch_hi_,
                                            kMaxRounds, kWorkLimit, infeasible);
        // Interval-infeasible LL system: the instance has no follower-feasible
        // point inside the boxes at all.  Deduce nothing and let the solver
        // report infeasibility itself (conservative).
        if (infeasible) return;

        for (Index r = 0; r < n_ll_rows; ++r)
          {
            if (ll_rows_[r].eq) continue;  // deductions are for inequalities
            Real act_lo, act_hi;
            row_activity(ll_rows_[r], scratch_lo_, scratch_hi_, act_lo, act_hi);
            const Real b = ll_rhs_[r];
            if (act_hi < b - kCertEps)
              {
                dead_row_[r] = 1;
                reductions_.push_back(
                  {LLReductionKind::DEAD_ROW, ul_rows + r, 0.0});
                ++stats_.dead_rows;
              }
            else if (act_lo > b - kForcedEps)
              {
                // NB: unlike the dead-row test (where kCertEps is the
                // conservative direction), the forced-row flip is exact only
                // when act_lo >= b: the '<=' and '=' feasible sets must
                // coincide, otherwise the free-dual argument certifies
                // optimality over a strict subset.  Hence the tighter,
                // fp-dust-only margin here (review finding 1).
                data.constraint_sense[ul_rows + r] =
                  ::highs::bilevel::util::hgs_equal();
                ll_rows_[r].eq = true;  // keep the cached system in sync
                flipped_row_[r] = 1;
                reductions_.push_back(
                  {LLReductionKind::FORCED_ROW, ul_rows + r, b});
                ++stats_.forced_rows;
              }
          }

        // bound releases (skip presolve-fixed vars: their pairs are already
        // fully accounted for by the fixing itself)
        for (Index v : data.ll_var_with_lb_idxs)
          {
            if (fixed_side_[v]) continue;
            const Real lb = data.primal_vars.lb(v);
            if (scratch_lo_[v] > lb + kCertEps)
              {
                released_lb_[v] = 1;
                reductions_.push_back(
                  {LLReductionKind::BOUND_RELEASE_LB, v, scratch_lo_[v]});
                ++stats_.bound_releases_lb;
              }
          }
        for (Index v : data.ll_var_with_ub_idxs)
          {
            if (fixed_side_[v]) continue;
            const Real ub = data.primal_vars.ub(v);
            if (scratch_hi_[v] < ub - kCertEps)
              {
                released_ub_[v] = 1;
                reductions_.push_back(
                  {LLReductionKind::BOUND_RELEASE_UB, v, scratch_hi_[v]});
                ++stats_.bound_releases_ub;
              }
          }
      }

      // ----------------------------------------------------------------------
      // C1.c -- elastic chain (lambda pinning; the general* mechanism).
      //
      // Interval FBBT over the stationarity system (*) with the C1.b results
      // applied as inputs (released mu := 0, dead lambda := 0, fixed vars'
      // opposite-side mu := 0 -- all of which become COMMITTED model facts in
      // apply_dual_side, so they are valid inputs regardless of what else
      // changes).  A lambda whose interval pins:
      //  * to a strictly positive value: the row binds at every KKT point
      //    (complementarity), so its sense is flipped to '=' in data
      //    (releasing the row pair; the flipped model's feasible set only
      //    keeps points every KKT point satisfies anyway).
      //  * to 0: same commitment as a dead row (lambda ub := 0, pair skipped)
      //    -- the row itself stays '<='.
      //
      // FLIP VERIFICATION (soundness subtlety beyond the spec's letter): a
      // pin derived WITH lambda_r's own sign constraint might not survive the
      // flip, because the flipped model's lambda_r is FREE -- a "flipped-KKT"
      // point could then carry lambda_r < 0, which does NOT certify follower
      // optimality over the ORIGINAL (larger) '<=' feasible set.  So flip
      // candidates are re-verified with ALL candidates' lambdas relaxed to
      // free; candidates whose pin does not survive are dropped (monotone
      // shrink, terminates).  The 0-pins and any pin VALUES reported are
      // taken from the FINAL verification run for the same reason.  (Forced
      // rows from C1.b need no such check: there the '<=' and '=' feasible
      // sets coincide, so any dual sign is certified.)
      // ----------------------------------------------------------------------
      void
      elastic_chain(InstanceData& data)
      {
        if (stat_rows_.empty()) return;
        const Real inf = std::numeric_limits<Real>::infinity();
        const Index n_ll_rows = data.ll_num_primal_constraints;
        const Index ul_rows = data.ul_num_primal_constraints;
        const Index n_dual = n_ll_rows + data.ll_num_var_with_lb +
                             data.ll_num_var_with_ub;

        // seed boxes reflecting what the final model will commit
        auto seed_boxes = [&](const std::vector<char>& lam_free,
                              std::vector<Real>& lo, std::vector<Real>& hi) {
          lo.assign(n_dual, 0.0);
          hi.assign(n_dual, inf);
          for (Index r = 0; r < n_ll_rows; ++r)
            {
              const bool eq = data.constraint_sense[ul_rows + r] ==
                              ::highs::bilevel::util::hgs_equal();
              if (eq || lam_free[r]) lo[r] = -inf;
              if (dead_row_[r]) { lo[r] = 0.0; hi[r] = 0.0; }
            }
          Count pos = 0;
          for (Index v : data.ll_var_with_lb_idxs)
            {
              if (released_lb_[v] || fixed_side_[v] == 'u')
                hi[n_ll_rows + pos] = 0.0;
              ++pos;
            }
          pos = 0;
          for (Index v : data.ll_var_with_ub_idxs)
            {
              if (released_ub_[v] || fixed_side_[v] == 'l')
                hi[n_ll_rows + (Index)data.ll_num_var_with_lb + pos] = 0.0;
              ++pos;
            }
        };

        std::vector<char> cand(n_ll_rows, 0);
        std::vector<Real> lo, hi;
        bool have_result = false;
        for (int iter = 0; iter < kMaxFlipVerifyIters; ++iter)
          {
            seed_boxes(cand, lo, hi);
            bool infeasible = false;
            stats_.fbbt_rounds += fbbt_fixpoint(stat_rows_, lo, hi, kMaxRounds,
                                                kWorkLimit, infeasible);
            // interval-infeasible dual space: no KKT point exists at all;
            // deduce nothing (conservative), the solver will find out.
            if (infeasible) return;
            have_result = true;
            bool shrunk = false;
            for (Index r = 0; r < n_ll_rows; ++r)
              {
                if (!cand[r]) continue;
                const bool still_pinned =
                  hi[r] - lo[r] <= kPinGap * (1.0 + std::fabs(hi[r])) &&
                  lo[r] > kPosTol;
                if (!still_pinned) { cand[r] = 0; shrunk = true; }
              }
            if (shrunk) continue;  // re-verify the smaller candidate set
            if (iter > 0) break;   // candidates stable under relaxation
            // first (fully signed) run: collect the initial candidates
            bool found = false;
            for (Index r = 0; r < n_ll_rows; ++r)
              {
                if (ll_rows_[r].eq || dead_row_[r]) continue;
                if (hi[r] - lo[r] <= kPinGap * (1.0 + std::fabs(hi[r])) &&
                    lo[r] > kPosTol)
                  {
                    cand[r] = 1;
                    found = true;
                  }
              }
            if (!found) break;  // nothing to verify; lo/hi are final
          }
        if (!have_result) return;

        // commit: positive pins -> flip to '='; 0-pins -> dead (lambda := 0).
        // Both read from the FINAL verification run (see comment above).
        for (Index r = 0; r < n_ll_rows; ++r)
          {
            if (cand[r])
              {
                data.constraint_sense[ul_rows + r] =
                  ::highs::bilevel::util::hgs_equal();
                ll_rows_[r].eq = true;
                flipped_row_[r] = 1;
                reductions_.push_back(
                  {LLReductionKind::LAMBDA_PIN, ul_rows + r, lo[r]});
                pin_values_.push_back(lo[r]);
                ++stats_.lambda_pinned;
              }
            else if (dead_row_[r])
              {
                // C1.b already killed this row primally, so its lambda is
                // COMMITTED to [0,0] -- trivially pinned at 0 in the
                // stationarity system.  Counted as a pin (value 0) to match
                // the certificate-ceiling sweep's lam_pinned accounting; the
                // pair removal was already booked by the dead-row record.
                reductions_.push_back(
                  {LLReductionKind::LAMBDA_PIN, ul_rows + r, 0.0});
                pin_values_.push_back(0.0);
                ++stats_.lambda_pinned;
              }
            else if (!ll_rows_[r].eq && hi[r] <= kPosTol)
              {
                dead_row_[r] = 1;  // lambda ub := 0 in apply_dual_side
                reductions_.push_back(
                  {LLReductionKind::LAMBDA_PIN, ul_rows + r, 0.0});
                pin_values_.push_back(0.0);
                ++stats_.lambda_pinned;
              }
          }
      }

      // ---- state ----
      bool                      enabled_ = true;
      LL_Presolve_Stats         stats_;
      std::vector<LL_Reduction> reductions_;
      std::vector<Real>         pin_values_;

      // per-variable (GLOBAL index): 0 = untouched, 'l'/'u' = duality-fixed
      std::vector<char> fixed_side_;
      std::vector<Real> fixed_value_;
      std::vector<char> released_lb_;
      std::vector<char> released_ub_;
      // per LL row (LOCAL index)
      std::vector<char> dead_row_;     //< lambda := 0 (dead or pinned at 0)
      std::vector<char> flipped_row_;  //< sense flipped to '=' (forced / pin>0)

      // cached structure
      std::vector<Real>               dl_;
      std::vector<Real>               ll_rhs_;
      std::vector<FbbtRow>            ll_rows_;
      std::vector<std::vector<Index>> dcol_idx_;
      std::vector<std::vector<Real>>  dcol_val_;
      std::vector<Index>              mu_lb_pos_;
      std::vector<Index>              mu_ub_pos_;
      std::vector<FbbtRow>            stat_rows_;
      // GLOBAL LL primal var index owning stat_rows_[t] (rows with an empty
      // support are dropped, so the mapping is not the identity).  Needed by
      // the complementarity-aware pass, which must look at y_j's own box.
      std::vector<Index>              stat_row_var_;
      std::vector<Real>               scratch_lo_;
      std::vector<Real>               scratch_hi_;
    }; // class LLPresolve

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_LL_PRESOLVE_CCT

// Local Variables:
// mode:C++
// End:
