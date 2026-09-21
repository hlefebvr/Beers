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
///         the follower objective `data.dl` is stored in MAXIMIZE convention
///         (code witnesses: docs/ll_presolve_spec.md).  The stationarity rows
///         built by ModelBuilder::ll_stationarity_constraints()
///         (dual_lower_level path) are, per LL primal variable j:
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

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/ll_row_view.hpp>

namespace highs::bilevel
{
  namespace core
  {

    /// C1.d counters, PER BOUND SIDE.  Kept apart on purpose: the two sides
    /// commit different dual shifts and reach different refusal causes (the
    /// absorption argument is asymmetric -- see apply_dominated()), so a
    /// shared counter would attribute to one side a verdict the other side's
    /// code path reached.
    struct LL_Dominated_Side_Stats
    {
      int found      = 0;  //< bounds detected by dominated_bounds();
                           //  DECREMENTED by apply_dominated() on every
                           //  refusal, so it ends as the number actually PINNED
      int refused    = 0;  //< pins refused, all causes
      int no_room    = 0;  //< of those: the witness ub is not certified to
                           //  leave room for the shift
      int late_bound = 0;  //< of those: a LATER dual-bound writer can commit an
                           //  only-representative-valid witness ub, so C1.d
                           //  stands down wholesale (see apply_dominated)
      int gv_witness = 0;  //< pins KEPT on a FINITE witness ub that needs no
                           //  absorption argument because it is globally valid
      bool any() const { return found || refused; }
    };

    /// Aggregated statistics (spec C1.d + C3).  `pairs_removed` (Delta k) is
    /// the headline number: complementarity pairs whose registration is
    /// skipped, i.e. branching dimensions removed.
    struct LL_Presolve_Stats
    {
      int    duality_fix_lb      = 0;
      int    duality_fix_ub      = 0;
      int    dead_rows           = 0;
      int    empty_d_rows        = 0;  //< C1.e: LL rows with D_p == 0, lambda
                                       //  pinned to [0, 0] (see apply_dual_side)
      int    forced_rows         = 0;
      int    bound_releases_lb   = 0;
      int    bound_releases_ub   = 0;
      //< C1.d: explicit follower bounds duplicated by a singleton LL row
      LL_Dominated_Side_Stats dominated_ub;
      LL_Dominated_Side_Stats dominated_lb;
      int    lambda_pinned       = 0;
      int    pairs_removed       = 0;
      int    fbbt_rounds         = 0;
      int    lambda_ubs_committed = 0;  //< C3: finite lambda ubs committed
      int    mu_ubs_committed     = 0;  //< C3: finite mu ubs committed
      double secs                = 0.0;

      int  bound_releases() const { return bound_releases_lb + bound_releases_ub; }
      bool fired() const
      {
        // `refused` is in here deliberately (that is what any() adds to
        // `found`): apply_dominated DECREMENTS `found` on every refusal, so an
        // instance where every C1.d pin is refused would otherwise report "No
        // reductions" and suppress the very "Dominated bnds ... (N restored:
        // ...)" line that explains why.
        // empty_d_rows is in here for the same reason the report prints it:
        // an instance whose ONLY reduction is the empty-D pin (common -- the
        // rule is purely structural and fires on models where no FBBT
        // certificate does) must not report "No reductions" and suppress the
        // block that explains where its pairs went.
        return duality_fix_lb || duality_fix_ub || dead_rows ||
               empty_d_rows || forced_rows ||
               bound_releases_lb || bound_releases_ub ||
               dominated_ub.any() || dominated_lb.any() || lambda_pinned ||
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
     *      data.constraint_sense; remembers the rest for steps 2 and 3.
     *   2. apply_dual_side(...)     -- AFTER ModelBuilder::dual_lower_level.
     *      Zeroes the dual columns of dead rows / released bounds / fixed
     *      vars, so add_complementarity_pairs' existing "ub <= 1e-8" guard
     *      skips the corresponding pairs.
     *   3. lambda_fbbt_commit(...)  -- C3: stationarity interval FBBT over
     *      the (post-zeroing) dual columns; commits finite upper bounds.
     *
     * Env gates: HBS_LL_PRESOLVE (master, default on; "off"/"0" disables),
     * sub-gates HBS_LL_DUALITY_FIX / HBS_LL_DEADROWS / HBS_LL_ELASTIC /
     * HBS_LL_EMPTY_D (each default on when the master gate is on), and
     * HBS_LAMBDA_FBBT for C3 (independent of the master gate, default on).
     */
    class LLPresolve
    {
    public:
      using Real         = double;
      using Index        = int;
      using Count        = int;
      using InstanceData = highs::bilevel::util::InstanceData<Real, Index, Count>;

      // --------------------------------------------------------------------
      // C1 -- data-level presolve.  Must run BEFORE ModelBuilder::hpr.
      // --------------------------------------------------------------------
      void
      run(InstanceData& data)
      {
        const auto t0 = std::chrono::steady_clock::now();
        enabled_ = ::highs::bilevel::util::hbs_env_gate_on("HBS_LL_PRESOLVE");
        const Index n_vars = data.num_primal_vars;
        const Index n_ll_rows = data.ll_num_primal_constraints;
        fixed_side_.assign(n_vars, 0);
        released_lb_.assign(n_vars, 0);
        released_ub_.assign(n_vars, 0);
        dead_row_.assign(n_ll_rows, 0);
        empty_d_row_.assign(n_ll_rows, 0);
        flipped_row_.assign(n_ll_rows, 0);
        dom_ub_row_.assign(n_vars, Index(-1));
        dom_lb_row_.assign(n_vars, Index(-1));
        dom_ub_pinned_.assign(n_vars, 0);
        dom_lb_pinned_.assign(n_vars, 0);
        eq_col_mark_.clear();
        eq_marks_computed_ = false;
        pinned_dual_ids_.clear();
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

        // C1.e's detection rides inside build_ll_structure (it is the one
        // place that already holds the per-row D lists), so its gate has to
        // be read BEFORE the call rather than in the dispatch block below.
        empty_d_enabled_ =
          ::highs::bilevel::util::hbs_env_gate_on("HBS_LL_EMPTY_D");
        build_ll_structure(data);

        // Rule order matters: fixings shrink the boxes the FBBT uses.
        if (::highs::bilevel::util::hbs_env_gate_on("HBS_LL_DUALITY_FIX")) duality_fixing(data);
        if (::highs::bilevel::util::hbs_env_gate_on("HBS_LL_DEADROWS"))    fbbt_rows_and_bounds(data);
        if (::highs::bilevel::util::hbs_env_gate_on("HBS_LL_ELASTIC"))     elastic_chain(data);
        // C1.d LAST: it reads dead_row_/eq, which elastic_chain still writes.
        if (::highs::bilevel::util::hbs_env_gate_on("HBS_LL_DOMBOUND"))    dominated_bounds(data);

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
      //  * empty-D row p (C1.e): D_p == 0, i.e. the LL row C_p x <=/= b_p
      //    contains no follower variable at all.  Commit lb := ub := 0.
      //    Certificate (three independent facts, none of them a tolerance):
      //     1. lambda_p occurs in NO stationarity row.  Its coefficient in
      //        column j is -D_pj (ll_stationarity_constraints scatters
      //        exactly data.D), which is 0 for every j -- so pinning it
      //        cannot make stationarity unsatisfiable.
      //     2. Its contribution to the strong-duality row is identically
      //        zero: build_sd_base_form carries -b_p*lambda_p and the SD
      //        link carries z_p = lambda_p*(C_p x), together
      //        lambda_p*(C_p x - b_p) = -lambda_p*s_p, which complementarity
      //        forces to 0 for an inequality row and which vanishes
      //        identically for an equality row (s_p == 0 there).
      //     3. In the follower's dual objective the term is
      //        lambda_p*(b_p - C_p x) = lambda_p*s_p >= 0 for an inequality
      //        (primal feasibility of the row gives s_p >= 0, the sign
      //        constraint lambda_p >= 0), and identically 0 for an equality.
      //        So zeroing it weakly IMPROVES the (minimised) dual objective
      //        while keeping dual feasibility: from any KKT multiplier
      //        vector we reach another one with lambda_p = 0 and the SAME
      //        (x, y).
      //    Follower optimality is certified by the EXISTENCE of a valid
      //    multiplier vector, so discarding the others discards no
      //    bilevel-feasible (x, y).
      //
      //    The ROW ITSELF STAYS ENFORCED as an ordinary model row: it
      //    constrains x, and under the optimistic convention x must keep the
      //    follower feasible.  Deleting it would change the feasible set;
      //    RE-TAGGING it as a leader row would shift
      //    data.ul_num_primal_constraints and with it every index keyed off
      //    the UL/LL split (C_rows_for_primal_var_idxs_, build_d_rows, the
      //    dual column layout, the SD template).  Pinning the dual buys the
      //    same reduction with none of that blast radius.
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
              record_pin(r);
              ++stats_.pairs_removed;  // row pair skipped by the <=1e-8 guard
            }
        // C1.e -- empty-D rows (certificate above).  Runs alongside the dead
        // rows, i.e. BEFORE C1.d's apply_dominated: this is a lambda PIN
        // SOURCE, and C1.d is deliberately last among those because a
        // witness lambda pinned to 0 can no longer absorb mu.  C1.d's live
        // re-check reads the witness column's ub off the model, so it sees
        // this pin -- but it can never collide with it anyway: a witness row
        // is a SINGLETON in the follower columns, which an empty-D row is
        // not (dominated_bounds bails on `j < 0`).
        for (Index r = 0; r < n_ll_rows; ++r)
          {
            // A dead row already committed ub := 0 above and booked its pair;
            // both rules want the same [0, 0] column, so let the first one
            // own it rather than double-count.  (Dead rows are inequalities
            // only, so their lb is already 0 -- nothing is left to pin.)
            if (!empty_d_row_[r] || dead_row_[r]) continue;
            const Index dual_col = first_dual_var_idx + r;
            // BOTH bounds, and this is the trap.  An LL EQUALITY row's dual
            // column is FREE ([-inf, +inf], see
            // ll_dual_variables_for_primal_constraints), so committing only
            // ub := 0 would leave [-inf, 0] -- which asserts lambda_p <= 0,
            // a claim the certificate does not make and which is plainly
            // wrong for a row whose equality multiplier wants either sign.
            // Equality rows are a large share of this population (they are
            // also the rows that never had a complementarity pair to remove,
            // so the pin is pure dual-space tightening there).
            ::highs::bilevel::util::hgs_lb(model, dual_col, 0.0);
            ::highs::bilevel::util::hgs_ub(model, dual_col, 0.0);
            record_pin(r);
            ++stats_.empty_d_rows;
            // Only an INEQUALITY row ever had a pair to lose.  ll_rows_[r].eq
            // is the live sense (elastic_chain's and the forced-row flip both
            // keep it in step with data.constraint_sense), so this covers
            // originally-'=' rows and flipped ones alike -- the latter are
            // booked by the flipped_row_ loop below.
            if (!ll_rows_[r].eq) ++stats_.pairs_removed;
          }
        // Flipped rows ('=' in data now) already lost their pair: equality
        // LL rows get free duals and no row pair in add_complementarity_
        // slacks.  Count them here so pairs_removed is complete.
        for (Index r = 0; r < n_ll_rows; ++r)
          if (flipped_row_[r]) ++stats_.pairs_removed;

        Count pos = 0;
        for (Index var_idx : data.ll_var_with_lb_idxs)
          {
            const Index dual_col = first_dual_var_idx + (Index)data.lb_dual_pos(pos);
            // NB C1.d does NOT commit here either -- see apply_dominated(),
            // which runs after every lambda-pinning mechanism.
            if (released_lb_[var_idx] || fixed_side_[var_idx] == 'u')
              {
                ::highs::bilevel::util::hgs_ub(model, dual_col, 0.0);
                record_pin(dual_col - first_dual_var_idx);
              }
            // lb pair removed for: release / ub-fix (mu_lb zeroed above) or
            // lb-fix (primal-side carrier fixed to 0).
            if (released_lb_[var_idx] || fixed_side_[var_idx] != 0)
              ++stats_.pairs_removed;
            ++pos;
          }
        pos = 0;
        for (Index var_idx : data.ll_var_with_ub_idxs)
          {
            const Index dual_col = first_dual_var_idx + (Index)data.ub_dual_pos(pos);
            // NB C1.d does NOT commit here -- see apply_dominated(), which
            // runs after every lambda-pinning mechanism.
            if (released_ub_[var_idx] || fixed_side_[var_idx] == 'l')
              {
                ::highs::bilevel::util::hgs_ub(model, dual_col, 0.0);
                record_pin(dual_col - first_dual_var_idx);
              }
            if (released_ub_[var_idx] || fixed_side_[var_idx] != 0)
              ++stats_.pairs_removed;
            ++pos;
          }
        stats_.secs += std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - t0).count();
      }

      // --------------------------------------------------------------------
      // C1.d commit.  Must run AFTER every mechanism that can pin a lambda
      // upper bound (apply_dual_side's dead rows, lambda_fbbt_commit,
      // derive_and_apply_lambda_bounds) and BEFORE add_complementarity_pairs.
      //
      // Deliberately NOT done inside apply_dual_side: lambda_fbbt_commit runs
      // afterwards and seeds its interval FBBT from the live dual bounds, so a
      // provisional mu_j := 0 there would let it derive bounds JUSTIFIED BY
      // that commit.  Undoing the commit later (witness lambda pinned to 0 in
      // the meantime) would not undo those derived bounds -- an unsound
      // ordering.  Committing once, last, when the witness bounds are final,
      // removes the failure mode instead of compensating for it.
      //
      // BOTH BOUND SIDES are committed here: the ub side pins mu_ub_j in the
      // mu_ub block, the lb side pins mu_lb_j (nu_j) in the mu_lb block.  A
      // witness row is a SINGLETON in the follower columns, so it serves at
      // most one variable and -- the sign of its coefficient decides which --
      // at most one SIDE of it; the two loops can never target the same
      // lambda, and a variable with both sides dominated uses two DIFFERENT
      // rows whose shifts are independent.  (Detection and the two shifts:
      // dominated_bounds().)
      //
      // The witness lambda must be free to absorb mu (see dominated_bounds()):
      // if it has since been pinned to 0, forcing mu_j = 0 as well can make
      // stationarity unsatisfiable at a genuine KKT point and cut off
      // bilevel-feasible solutions, so that variable is simply skipped.
      //
      // ROOM FOR THE SHIFT (the invariant, not a defensive check).  A witness
      // lambda whose committed ub is finite must still admit
      // lambda_r + mu_j/a.  No test is needed for a GLOBALLY VALID ub: the
      // shifted point is itself a KKT dual, and a bound that holds at every
      // KKT dual holds at that one too.  That covers apply_dual_side's zero
      // pins and lambda_fbbt_commit's interval bounds, which are implications
      // of stationarity plus already-committed globally valid bounds.
      //
      // The one PRE-C1.d source that is only REPRESENTATIVE-valid ("SOME
      // optimal dual satisfies it") is the closed form
      // M_r = dl_j/a (lambda_bound_derivation.hpp), and it lands on exactly
      // the rows C1.d uses as witnesses -- both rules need r to be a
      // singleton in the follower columns, so they meet on the same (r, j).
      // For those, stationarity for column j after the shift reads
      //     a*lambda_r' = dl_j + mu_lb_j - sum_{r' != r} D_r'j lambda_r'
      // so lambda_r' <= dl_j/a = M_r EXACTLY WHEN the last sum is >= 0 and
      // mu_lb_j = 0.  The closed form's own guards give D_r'j >= 0; the sum
      // is then >= 0 provided no OTHER row carrying j has a FREE dual, and
      // mu_lb_j = 0 follows from complementarity (mu_j > 0 puts y_j at ub_j,
      // and mu_lb_j > 0 would put it at lb_j) provided lb_j < ub_j.  Those
      // two residual conditions are what absorption_certified() tests -- and
      // only where the committed ub is actually REPRESENTATIVE-valid makes
      // them load-bearing, which is what witness_ub_representative_valid()
      // decides (the same discriminator the audit uses).  FINITENESS IS NOT
      // THAT TEST: a globally valid finite ub -- an apply_dual_side zero pin,
      // a lambda_fbbt_commit interval bound -- is satisfied by the shifted
      // dual too, so gating on finiteness alone refused pins for nothing.
      // (measurements + the closed form's own exposure to the same free-dual
      //  configuration: kkt_reformulation::report_c1d_absorption,
      //  HBS_C1D_ABSORB_STATS=1)
      //
      // THE LB SIDE DOES NOT REUSE absorption_certified(), AND MUST NOT.  That
      // predicate is not the mirror of itself: run the same algebra for the nu
      // side and the residual condition comes out with the OPPOSITE sign.  With
      // stationarity written as  sum_i D_ij lambda_i + mu_ub_j - mu_lb_j = dl_j
      // and the lb shift lambda_r' = lambda_r - mu_lb_j/a (a < 0),
      //     a*lambda_r' = dl_j - sum_{i != r} D_ij lambda_i - mu_ub_j,
      // and dividing by the NEGATIVE a flips the comparison, so
      // lambda_r' <= dl_j/a demands
      //     sum_{i != r} D_ij lambda_i + mu_ub_j <= 0,
      // whereas the ub side demands that same sum be >= 0.  The closed form's
      // guards (every other D_ij >= 0) deliver >= 0, i.e. exactly the WRONG
      // direction here; absorption_certified() would silently certify a claim
      // its derivation does not support.
      //
      // So the lb side runs the same discriminator and, where it says
      // "representative-valid", REFUSES the pin outright (counted as
      // dominated_lb.no_room) rather than reaching for a certificate it does
      // not have.  That costs nothing today, because the branch is
      // structurally unreachable -- twice over:
      //   * the closed form derives nothing for a row whose singleton follower
      //     coefficient is negative (`a <= eps` in lambda_bounds::derive), and
      //     an lb witness row has a < -kCertEps by construction; and
      //   * that same negative entry makes col_neg[j] != 0, which makes the
      //     closed form decline EVERY row whose singleton column is j.
      // The second half also settles the converse direction: the closed form's
      // compensation step needs the mu_lb_j column of its OWN singleton column
      // j to be free, and C1.d's lb side can never pin that column, because
      // the closed form never derives a bound on any row carrying such a j.
      // The two rules are disjoint on the lb side; the refusal above exists so
      // that stays true if the closed form is ever extended to a < 0.
      //
      // WHAT MAY STILL RUN AFTER THIS (`witness_ubs_final`).  C1.d is NOT the
      // last dual-bound mutation, and does not need to be.  add_exact_sd_row
      // commits h_r <= M_col on LL rows, and the opt-in Slater/CC caps write
      // later still, all after build_model has called this.  The invariant
      // that is actually required is narrower:
      //   every LATER ub committed on a C1.d WITNESS lambda must be certified
      //   by an argument that survives C1.d's own reduction.
      //
      // This is load-bearing, not hypothetical: on the gated-network family
      // C1.d's witness rows ARE the node cap rows the SD machinery bounds
      // (measured 22 of 22 pins on rndgraph-25_3-3-3_001), so the two always
      // meet.  What makes it safe is that C1.d does not change the follower's
      // FEASIBLE SET -- the ub it drops is implied by the witness row at every
      // leader point -- so the reduced follower LP P' is P with a redundant
      // constraint removed, and any certificate proved by a PRIMAL argument
      // over that feasible set re-derives verbatim on P'.  The reachability
      // bound M_v = W(R(v)) is exactly such a certificate: its proof shrinks a
      // primal solution's a_w on the reachable set (gated_network_structure.hpp,
      // reachability_bounds), which is untouched by dropping a redundant
      // bound.  So "dual optimal face of P' intersect {h_v <= M_v}" is
      // non-empty -- the composition holds.  (NB the reachability bound is
      // itself only a SOME-optimal-dual statement; it is the re-derivation on
      // P', not global validity, that licenses composing it with C1.d.)
      //
      // HBS_SD_CAPBOUND=<Z> is the one live configuration with no such
      // re-derivation.  The capacity bound is OPTIMALITY-valid: it constrains
      // the LEADER space (it holds where phi(y) <= Z), so it is not an
      // argument over the follower's feasible set at all, and composing it
      // with C1.d would combine two independent "SOME optimal ..." claims into
      // one that neither certificate makes.  The caller passes
      // witness_ubs_final = false there and C1.d stands down wholesale.
      //
      // Deliberately NOT handled by re-checking after the fact: the sharper
      // test below only recognises the CLOSED FORM as representative-valid, so
      // re-running it after a capacity-bound write would silently pass.  A
      // real re-check would need every later writer to declare its validity
      // class -- machinery for one experiment knob.  The stand-down is
      // conservative (it does not ask whether the capacity provider is
      // certified, nor whether it reaches a witness row) and costs nothing on
      // defaults, where the variable is unset.
      //
      // ASYMMETRY, ON PURPOSE.  HBS_SD_CAPBOUND_LAZY is default ON and emits
      // the SAME optimality-valid capacity bound as node cuts, and C1.d is
      // NOT stood down there.  That is a decision, not an oversight: the
      // composition is argued (C1.d leaves the follower feasible set and hence
      // phi(y) untouched, and the capacity derivation never uses the a_v
      // upper-bound dual) but NOT PROVED, and standing C1.d down on the lazy
      // path would forfeit its pairs_removed on every interdiction instance.
      // Do not "restore symmetry" in either direction without reading
      // docs/sd_capacity_bound.md, "OPEN (2026-08-26): does the capacity bound
      // compose with LL presolve's C1.d?", which states exactly what would
      // have to be shown to close it.
      // --------------------------------------------------------------------
      void
      apply_dominated(Highs& model, const InstanceData& data,
                      Index first_dual_var_idx, bool witness_ubs_final,
                      const std::vector<double>& closed_form_ub)
      {
        if (!enabled_) return;
        const auto t0 = std::chrono::steady_clock::now();
        const Index n_ll_rows = data.ll_num_primal_constraints;
        const Real  inf = ::highs::bilevel::util::hgs_infinity();

        // ---- mu_lb (nu) block: dual columns [first_dual + n_ll_rows, ...) --
        Count pos = 0;
        for (Index var_idx : data.ll_var_with_lb_idxs)
          {
            const Index dual_col = first_dual_var_idx + (Index)data.lb_dual_pos(pos);
            ++pos;
            const Index wrow = dom_lb_row_[var_idx];
            if (wrow < 0) continue;
            if (!witness_ubs_final)
              {                       // a later writer may undercut the witness
                --stats_.dominated_lb.found;
                ++stats_.dominated_lb.refused;
                ++stats_.dominated_lb.late_bound;
                continue;
              }
            const Real wub =
              ::highs::bilevel::util::hgs_ub(model, first_dual_var_idx + wrow);
            if (wub <= kZeroDualUb)
              {                       // witness lambda pinned: cannot absorb
                --stats_.dominated_lb.found;
                ++stats_.dominated_lb.refused;
                continue;
              }
            // No absorption CERTIFICATE exists on this side (the ub side's
            // predicate needs the opposite sign; see the note above), so a
            // representative-valid witness ub is refused outright.  Structurally
            // unreachable today -- the closed form declines every a < 0 row --
            // and deliberately kept as a stand-down rather than a claim.
            if (witness_ub_representative_valid(closed_form_ub, wrow, wub))
              {
                --stats_.dominated_lb.found;
                ++stats_.dominated_lb.refused;
                ++stats_.dominated_lb.no_room;
                continue;
              }
            // Anything left is a witness ub that is +inf or GLOBALLY valid
            // (apply_dual_side's zero pins, lambda_fbbt_commit's interval
            // bounds).  Neither needs an argument: the shifted dual is itself a
            // KKT dual, so a bound holding at every KKT dual holds at it too.
            // gv_witness is deliberately NOT counted here -- on the ub side it
            // measures the pins the old finiteness test used to refuse, which
            // is a ub-side artefact with no lb counterpart.
            ::highs::bilevel::util::hgs_ub(model, dual_col, 0.0);
            record_pin(dual_col - first_dual_var_idx);
            if (var_idx < (Index)dom_lb_pinned_.size())
              dom_lb_pinned_[var_idx] = 1;
            ++stats_.pairs_removed;
          }

        // ---- mu_ub block: after the whole mu_lb block -----------------------
        pos = 0;
        for (Index var_idx : data.ll_var_with_ub_idxs)
          {
            const Index dual_col = first_dual_var_idx + (Index)data.ub_dual_pos(pos);
            ++pos;
            const Index wrow = dom_ub_row_[var_idx];
            if (wrow < 0) continue;
            if (!witness_ubs_final)
              {                       // a later writer may undercut the witness
                --stats_.dominated_ub.found;
                ++stats_.dominated_ub.refused;
                ++stats_.dominated_ub.late_bound;
                continue;
              }
            const Real wub =
              ::highs::bilevel::util::hgs_ub(model, first_dual_var_idx + wrow);
            if (wub <= kZeroDualUb)
              {                       // witness lambda pinned: cannot absorb
                --stats_.dominated_ub.found;
                ++stats_.dominated_ub.refused;
                continue;
              }
            // Only a REPRESENTATIVE-valid witness ub can run out of room.
            // Finiteness alone is the wrong test: a globally valid ub is
            // satisfied by the shifted dual too (which is itself a KKT dual),
            // so refusing the pin there gives up a reduction for nothing.
            if (witness_ub_representative_valid(closed_form_ub, wrow, wub))
              {
                if (!absorption_certified(data, var_idx))
                  {
                    --stats_.dominated_ub.found;
                    ++stats_.dominated_ub.refused;
                    ++stats_.dominated_ub.no_room;
                    continue;
                  }
              }
            else if (wub < inf && !absorption_certified(data, var_idx))
              {
                // Kept: the guards fail, but the ub they would protect is
                // globally valid and needs no absorption argument.  Counted
                // because this is exactly the set the old finiteness test
                // refused.
                ++stats_.dominated_ub.gv_witness;
              }
            ::highs::bilevel::util::hgs_ub(model, dual_col, 0.0);
            record_pin(dual_col - first_dual_var_idx);
            if (var_idx < (Index)dom_ub_pinned_.size())
              dom_ub_pinned_[var_idx] = 1;
            ++stats_.pairs_removed;
          }
        stats_.secs += std::chrono::duration<double>(
                         std::chrono::steady_clock::now() - t0).count();
      }

      // --------------------------------------------------------------------
      // C3 -- lambda-ub FBBT at model build (gate HBS_LAMBDA_FBBT, default
      // on, INDEPENDENT of the master gate).  Stationarity interval FBBT
      // seeded from the KKT model's CURRENT dual column bounds; commits every
      // finite derived upper bound as a column bound.  SOUND: the bounds are
      // interval consequences of stationarity + dual sign constraints, so
      // they are master-valid implied bounds -- the feasible set is
      // unchanged.  No follower-primal data is touched.
      // (rationale: docs/ll_presolve_spec.md)
      // --------------------------------------------------------------------
      void
      lambda_fbbt_commit(Highs& model, const InstanceData& data,
                         Index first_dual_var_idx)
      {
        if (!::highs::bilevel::util::hbs_env_gate_on("HBS_LAMBDA_FBBT")) return;
        if (data.Gl.num_nonzeros() > 0 || data.Hl.num_nonzeros() > 0) return;
        const auto t0 = std::chrono::steady_clock::now();
        // structure may not have been built if the master gate is off
        if (stat_rows_.empty()) build_ll_structure(data);

        const Index n_ll_rows = data.ll_num_primal_constraints;
        const Index n_dual = (Index)data.num_ll_duals();
        std::vector<Real> lo(n_dual), hi(n_dual);
        for (Index k = 0; k < n_dual; ++k)
          {
            lo[k] = fbbt_seed(
              ::highs::bilevel::util::hgs_lb(model, first_dual_var_idx + k));
            hi[k] = fbbt_seed(
              ::highs::bilevel::util::hgs_ub(model, first_dual_var_idx + k));
          }
        bool infeasible = false;
        stats_.fbbt_rounds +=
          fbbt_fixpoint(stat_rows_, lo, hi, kMaxRounds, kWorkLimit, infeasible);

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
                Real safe_ub = hi[k] + kSafeMargin * (1.0 + std::fabs(hi[k]));
                // Never commit an upper bound below the column's own lower
                // bound.  fbbt_fixpoint only reports infeasibility at
                // lo > hi + kCertEps, so a derived hi[k] in [-kCertEps, 0)
                // on a sign-constrained dual (lb = 0) passes as "feasible"
                // and would be written as a NEGATIVE ub on a [0, inf)
                // column, making the KKT model infeasible for purely
                // numerical reasons.  Clamping to the column lb reads that
                // dust as what it is -- the dual pinned at its lb -- and is
                // a no-op whenever the derived bound is genuinely above it.
                // MEASURED on the 434 curated instances: 434 runs, 0
                // crossings, but 178 of them commit at exactly
                // safe_ub - lb == kSafeMargin, i.e. one FBBT ULP away.
                const Real col_lb = ::highs::bilevel::util::hgs_lb(model, col);
                if (safe_ub < col_lb) safe_ub = col_lb;
                // CONTRACT: never clamp the FIXED-side bound dual of a
                // duality-fixed variable -- apply_dual_side keeps that mu
                // free-ranged [0, inf) as the only term absorbing the
                // follower reduced cost in row (*), and clamping it makes
                // the downstream complementarity presolve / node SD handling
                // report feasible nodes as Infeasible.  Skipping it loses no
                // sound reduction (the commit would be redundant).
                // (full derivation + bug history: docs/ll_presolve_spec.md)
                if (k >= n_ll_rows && is_fixed_side_dual(data, n_ll_rows, k))
                  continue;
                if (safe_ub < ::highs::bilevel::util::hgs_ub(model, col))
                  {
                    ::highs::bilevel::util::hgs_ub(model, col, safe_ub);
                    if (k < n_ll_rows) ++stats_.lambda_ubs_committed;
                    else               ++stats_.mu_ubs_committed;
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
            // fixed_side_ is sized only by run(); a standalone
            // lambda_fbbt_commit (master gate off) never fixed anything
            return v < (Index)fixed_side_.size() && fixed_side_[v] == 'l';
          }
        const Index v = data.ll_var_with_ub_idxs[k - n_ll_rows - n_lb];
        return v < (Index)fixed_side_.size() && fixed_side_[v] == 'u';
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

      // --------------------------------------------------------------------
      // C1.d query, one per SIDE.  True when apply_dominated() actually
      // COMMITTED mu_j := 0 for follower variable `var_idx` (GLOBAL index) --
      // i.e. the KKT model no longer owns a multiplier for that upper (resp.
      // lower) bound and has adopted the shifted dual representative
      // (lambda_witness += mu_j/a on the ub side, -= on the lb side) instead.
      //
      // NOT the same as "dom_ub_row_[j] >= 0": apply_dominated skips a
      // variable whose witness lambda was pinned to 0 in the meantime, and
      // for those the KKT model DOES still carry mu_j.  Any consumer that
      // wants to reproduce the model's dual choice must key off the commit,
      // not off the detection (see BilevelGreedy::build_follower).
      //
      // The two are INDEPENDENT flags on the same variable, not a tri-state: a
      // variable can have both bounds dominated, by two different witness rows
      // (a witness is a singleton in y and the sign of its coefficient picks
      // the side, so one row can never serve both).
      //
      // The consumer is HBS_GREEDY_DOMBOUND_SHIFT, which replays this same
      // aggregation on the duals greedy read off its PRIVATE follower LP, so
      // HiGHS cannot hand back a discarded representative.  Both sides need it
      // for the same reason: greedy assembles mu_lb and mu_ub from the same
      // reduced costs (BilevelGreedy::extract_duals, max(0, +-rc)), and a
      // multiplier is nonzero exactly when its bound is tight.  The lb side
      // needs it MORE, because a follower variable sitting at its LOWER bound
      // is the common case.  Measured: with the lb pins in and no lb
      // aggregation, sing326_0_100 has greedy's exact-optimum candidate
      // rejected on a bound violation of 2.232e+04 and pays 14.1s -> 177.0s
      // for it.  PADM needs no analogue -- its 2nd block copies this model's
      // dual column bounds wholesale.
      // --------------------------------------------------------------------
      bool dominated_ub_pinned(Index var_idx) const
      {
        return var_idx >= 0 && var_idx < (Index)dom_ub_pinned_.size() &&
               dom_ub_pinned_[var_idx] != 0;
      }

      bool dominated_lb_pinned(Index var_idx) const
      {
        return var_idx >= 0 && var_idx < (Index)dom_lb_pinned_.size() &&
               dom_lb_pinned_[var_idx] != 0;
      }

      // The WITNESS row (LOCAL LL row index) C1.d detected for `var_idx`
      // (GLOBAL), or -1.  Detection, not commit -- pair with
      // dominated_ub_pinned() when the model's actual dual choice matters.
      // Read-only; exposed for the absorption audit
      // (kkt_reformulation::report_c1d_absorption).
      Index dominated_ub_row(Index var_idx) const
      {
        return (var_idx >= 0 && var_idx < (Index)dom_ub_row_.size())
                 ? dom_ub_row_[var_idx] : Index(-1);
      }

      // Same for the LOWER side.  Consumer: the greedy dual shift, which needs
      // the row AND its coefficient to reproduce lambda_r' = lambda_r - mu/a.
      Index dominated_lb_row(Index var_idx) const
      {
        return (var_idx >= 0 && var_idx < (Index)dom_lb_row_.size())
                 ? dom_lb_row_[var_idx] : Index(-1);
      }

      // --------------------------------------------------------------------
      // True when LL row `r` (LOCAL) carries '=' in data ONLY because C1.b's
      // forced-row rule or C1.c's positive lambda pin flipped it.
      //
      // The distinction is load-bearing for any argument that needs
      // lambda_r >= 0: the KKT model gives every '=' row a FREE dual column,
      // but a flipped row still admits its original sign-constrained dual --
      // C1.b's flip certificate requires act_lo >= b (dust-only margin), so
      // the '<=' and '=' follower feasible sets coincide and every KKT dual
      // of the '<=' model is one of the flipped model; and C1.c's flip
      // re-verifies its pin with ALL candidate lambdas relaxed to free, so in
      // the flipped model lambda_r is forced >= the pin value > 0 anyway.  A
      // row that was '=' in the INSTANCE has no such fallback.
      // (consumer: lambda_bounds::derive()'s free-dual guard)
      // --------------------------------------------------------------------
      bool row_sense_flipped(Index r) const
      {
        return r >= 0 && r < (Index)flipped_row_.size() && flipped_row_[r] != 0;
      }

      // C1.e detection result for LOCAL LL row r: the row carries no follower
      // variable, so apply_dual_side committed lambda_r := [0, 0].  Detection
      // AND commit agree here (unlike C1.d's witness/pin split): the rule has
      // no refusal path.  Read-only; exposed for the unit test.
      bool row_has_empty_d(Index r) const
      {
        return r >= 0 && r < (Index)empty_d_row_.size() && empty_d_row_[r] != 0;
      }

      // --------------------------------------------------------------------
      // The two residual conditions under which the C1.d dual shift is
      // guaranteed to fit inside a finite, only-representative-valid witness
      // ub (derivation at apply_dominated()):
      //   * no OTHER row carrying y_j has a FREE dual -- a free lambda can
      //     contribute a NEGATIVE term to y_j's stationarity row, which is
      //     what would let the shifted lambda_r overshoot dl_j/a.  Rows that
      //     presolve FLIPPED to '=' do not count: the flip certificate says
      //     the '<=' and '=' feasible sets coincide, so the original
      //     sign-constrained dual is still admissible and can be chosen.
      //   * lb_j < ub_j -- otherwise complementarity permits mu_lb_j > 0 and
      //     mu_ub_j > 0 at the same point, and the mu_lb_j term reappears.
      //     REACHABLE, and doing real work: dominated_bounds() skips a
      //     DUALITY-FIXED j (fixed_side_[j]) but not a j the INSTANCE already
      //     fixes with lb_j == ub_j, so that one arrives here.
      // Both are cheap lookups; the caller reaches them only for a witness
      // whose committed ub is representative-valid.
      // --------------------------------------------------------------------
      // --------------------------------------------------------------------
      // "Which follower columns carry a genuinely FREE dual" -- the single
      // implementation.  Indexed by GLOBAL primal column, tri-state:
      //   0  no LL '=' row touches this column
      //   1  a row that is '=' IN THE INSTANCE touches it: its dual column is
      //      free, so no argument may assume lambda_r >= 0 for it
      //   2  only rows presolve FLIPPED to '=' touch it: those still admit
      //      their original sign-constrained dual as a representative (see
      //      row_sense_flipped), so the sign argument survives -- a WEAKER
      //      mark that the absorption audit reports separately
      //
      // Three copies of this predicate existed, disagreeing about the mark:
      // dominated_bounds' col_free_dual_ (binary, from the cached ll_rows_),
      // lambda_bound_derivation's col_free_dual (binary, from
      // data.constraint_sense plus a marshalled `presolve_flipped` vector) and
      // report_c1d_absorption's in_eq_row (tri-state).  They are equivalent --
      // both flip sites keep ll_rows_[r].eq, data.constraint_sense and
      // flipped_row_ in step -- but "equivalent by inspection" is what item 2
      // of the review turned out to be about.  One source now, with the
      // tri-state, and each consumer says which marks it treats as free.
      //
      // Computed on first use rather than in run(): run() returns early when
      // the master gate is off or the follower is quadratic, and the closed
      // form still needs the marks then.  flipped_row_ is empty in that case,
      // so every '=' row correctly reads as a genuine one.
      // --------------------------------------------------------------------
      const std::vector<char>&
      eq_row_column_marks(const InstanceData& data) const
      {
        if (eq_marks_computed_) return eq_col_mark_;
        eq_marks_computed_ = true;
        const Index n_pv = data.num_primal_vars;
        eq_col_mark_.assign(n_pv > 0 ? n_pv : 0, 0);
        const Index n_ll = data.ll_num_primal_constraints;
        const Index ul   = data.ul_num_primal_constraints;
        const ::highs::bilevel::util::LLRowView view =
          ::highs::bilevel::util::build_ll_row_view(data);
        for (Index r = 0; r < n_ll && r < (Index) view.D.size(); ++r)
          {
            if (data.constraint_sense[ul + r] !=
                ::highs::bilevel::util::hgs_equal())
              continue;
            const char mark = row_sense_flipped(r) ? 2 : 1;
            for (const auto& e : view.D[r])
              if (e.first >= 0 && e.first < n_pv && eq_col_mark_[e.first] != 1)
                eq_col_mark_[e.first] = mark;
          }
        return eq_col_mark_;
      }

      // Convenience for the consumers that only care about mark 1.
      bool col_has_free_dual(const InstanceData& data, Index j) const
      {
        const std::vector<char>& m = eq_row_column_marks(data);
        return j >= 0 && j < (Index) m.size() && m[j] == 1;
      }

      // --------------------------------------------------------------------
      // Is the committed ub `wub` on witness row `r` only REPRESENTATIVE-valid
      // ("SOME optimal dual satisfies it"), i.e. does the C1.d shift have to
      // be shown to fit inside it?
      //
      // `closed_form_ub` is lambda_bound_derivation's per-row result (< 0
      // where it derived nothing; empty when it never ran).  It is the ONE
      // pre-C1.d source that is not globally valid, and it lands on exactly
      // the rows C1.d uses as witnesses -- both rules need r to be a singleton
      // in the follower columns.  A committed ub STRICTLY BELOW the closed-form
      // value therefore came from a globally valid source (apply_dual_side's
      // zero pins, lambda_fbbt_commit's interval bounds), and a bound that
      // holds at EVERY KKT dual holds at the shifted one, which is itself a
      // KKT dual -- no absorption argument needed.
      //
      // Shared verbatim with the audit (kkt_reformulation::report_c1d_absorption)
      // so the decision and the report can never disagree about which pins
      // are at risk.
      // --------------------------------------------------------------------
      static bool
      witness_ub_representative_valid(const std::vector<double>& closed_form_ub,
                                      Index r, Real wub)
      {
        if (!(wub < ::highs::bilevel::util::hgs_infinity())) return false;
        const double cf = (r >= 0 && r < (Index)closed_form_ub.size())
                            ? closed_form_ub[r] : -1.0;
        return cf >= 0.0 && wub >= Real(cf) * Real(1.0 - 1e-9);
      }

      bool
      absorption_certified(const InstanceData& data, Index var_idx) const
      {
        // Mark 1 only: a presolve-flipped '=' row (mark 2) still admits its
        // original nonnegative dual, so the sign argument survives there.
        if (col_has_free_dual(data, var_idx)) return false;
        return data.primal_vars.ub(var_idx) - data.primal_vars.lb(var_idx)
                 > kCertEps;
      }

      // The dual-side COMMIT record.  LOCAL dual ids (offsets from
      // first_dual_var_idx into the [lambda | mu_lb | mu_ub] block) whose
      // upper bound apply_dual_side()/apply_dominated() actually wrote to 0
      // in the KKT model -- dead rows, released bounds, duality-fixed
      // opposite sides, elastic 0-pins and C1.d dominated ubs, in the order
      // they were committed.
      //
      // The record exists so a SECOND model over the same dual block (PADM's
      // 2nd block: ModelBuilder::dual_lower_level_native at offset 0) can be
      // given the IDENTICAL pins without re-running the appliers.  Re-running
      // them would double-count stats_ and re-decide the C1.d skips against
      // the other model's bounds, which is exactly the disagreement the
      // record removes: a heuristic that hands back a dual violating a pin
      // the KKT model committed has its whole candidate rejected at the
      // user-solution gate.
      //
      // NB the PADM 2nd block no longer replays this record: 603903eb2
      // replaced PadmReformulation::pin_dual_columns with a wholesale copy of
      // the KKT model's dual column bounds (restrict_dual_columns), which
      // subsumes the pins.  The accessor stays live, but its only remaining
      // consumers are two HBS_PADM_DEBUG diagnostics in kkt_heuristics.hpp.
      // --------------------------------------------------------------------
      // Replaying the record writes column bounds only -- no statistics, no
      // C1.d re-decision -- so it is safe for any number of models in any
      // order relative to the appliers.
      const std::vector<Index>& pinned_dual_ids() const
      {
        return pinned_dual_ids_;
      }

      const LL_Presolve_Stats& stats() const { return stats_; }

      // --------------------------------------------------------------------
      // C4 -- runtime report, printed next to "Bilevel structure".  One quiet
      // line when nothing fired, the full block otherwise.
      // --------------------------------------------------------------------
      // One side's C1.d refusal detail, appended only where there is any --
      // so an instance that pins everything on both sides still prints the
      // bare "N (lb X, ub Y)".
      static void
      append_dominated_detail(std::ostringstream& oss, const char* side,
                              const LL_Dominated_Side_Stats& s)
      {
        if (!s.refused && !s.gv_witness) return;
        oss << "; " << side << ":";
        if (s.refused)
          {
            oss << " " << s.refused << " restored ("
                << (s.refused - s.no_room - s.late_bound)
                << " witness lambda pinned";
            if (s.no_room)
              oss << ", " << s.no_room << " witness ub cannot absorb";
            if (s.late_bound)
              oss << ", " << s.late_bound
                  << " later dual-bound writer not globally valid";
            oss << ")";
          }
        if (s.gv_witness)
          oss << " [" << s.gv_witness
              << " kept on a globally valid witness ub]";
      }

      void
      print_report() const
      {
        auto row = [](const std::string& label, const std::string& value) {
          // An empty value would leave setw's padding as trailing whitespace,
          // so a value-less row prints the bare label.
          if (value.empty())
            std::cout << "  " << label << "\n";
          else
            std::cout << "  " << std::left << std::setw(16) << label << value
                      << "\n";
        };
        std::cout << "Lower-level presolve\n";
        if (!::highs::bilevel::util::hbs_env_gate_on("HBS_LL_PRESOLVE"))
          {
            row("Status", std::string("off (HBS_LL_PRESOLVE)") +
                (::highs::bilevel::util::hbs_env_gate_on("HBS_LAMBDA_FBBT")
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
        // A RULE THAT FIRED NOTHING PRINTS NOTHING.  stats_.fired() above
        // already established that something happened, so the reader wants
        // the rules that did it, not a fixed ten-row form in which most
        // values are 0 (the dominated-bounds row has always worked this way;
        // the rest now match it).  The Wall time line closes the block
        // unconditionally, so "block present, few rows" still reads as a
        // presolve that ran.
        if (stats_.duality_fix_lb + stats_.duality_fix_ub)
          {
            std::ostringstream oss;
            oss << (stats_.duality_fix_lb + stats_.duality_fix_ub) << " (lb "
                << stats_.duality_fix_lb << ", ub " << stats_.duality_fix_ub
                << ")";
            row("Duality fixings", oss.str());
          }
        if (stats_.dead_rows)
          row("Dead rows", std::to_string(stats_.dead_rows));
        if (stats_.empty_d_rows)
          row("Empty-D rows", std::to_string(stats_.empty_d_rows));
        if (stats_.forced_rows)
          row("Forced rows", std::to_string(stats_.forced_rows));
        if (stats_.bound_releases())
          {
            std::ostringstream oss;
            oss << stats_.bound_releases() << " (lb " << stats_.bound_releases_lb
                << ", ub " << stats_.bound_releases_ub << ")";
            row("Bound releases", oss.str());
          }
        if (stats_.dominated_ub.any() || stats_.dominated_lb.any())
          {
            std::ostringstream oss;
            oss << (stats_.dominated_lb.found + stats_.dominated_ub.found)
                << " (lb " << stats_.dominated_lb.found
                << ", ub " << stats_.dominated_ub.found << ")";
            append_dominated_detail(oss, "lb", stats_.dominated_lb);
            append_dominated_detail(oss, "ub", stats_.dominated_ub);
            row("Dominated bnds", oss.str());
          }
        if (stats_.lambda_pinned)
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
        if (stats_.pairs_removed)
          row("Pairs removed", std::to_string(stats_.pairs_removed));
        if (stats_.fbbt_rounds)
        {
          // FBBT here commits finite upper bounds on the dual (lambda/mu)
          // columns; the committed count is what it tightened.  Kept even at
          // 0 tightened: the round count says it RAN and found nothing, which
          // is a different statement from a rule that never fired.
          std::ostringstream oss;
          const int tightened =
            stats_.lambda_ubs_committed + stats_.mu_ubs_committed;
          oss << "tightened " << tightened << " bounds in " << stats_.fbbt_rounds
              << " rounds";
          if (stats_.mu_ubs_committed)
            oss << " (incl " << stats_.mu_ubs_committed << " mu)";
          row("FBBT", oss.str());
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
      // the optimistic solution pessimistic -- paper section 3.4).  1e-7 so
      // a file-level rounding artifact of an intended zero cannot silently
      // violate the catch.
      static constexpr Real kObjEps    = 1e-7;
      // Strictness margin for "provably" dead / forced / released, matched
      // to the LP primal feasibility tolerance.
      static constexpr Real kCertEps   = 1e-6;
      // Exactness margin for the forced-row ('<=' -> '=') flip: the flip's
      // certificate needs act_lo >= b exactly (see the deduction site), so
      // only floating-point dust is tolerated -- NOT feasibility slack.
      static constexpr Real kForcedEps = 1e-9;
      // FBBT division guard: skip pivots with |a| below this when deriving
      // scratch bounds -- tiny stored coefficients yield huge-but-finite
      // bounds that would then feed strict-inequality certificates.
      static constexpr Real kDivEps    = 1e-10;
      // Interval improvement threshold inside the FBBT.
      static constexpr Real kImprEps   = 1e-9;
      // Lambda pin detection: interval width for "pinned", positivity floor.
      static constexpr Real kPinGap    = 1e-7;
      static constexpr Real kPosTol    = 1e-7;
      // C3 commit hygiene: outward margin and an absurd-bound cap.
      static constexpr Real kSafeMargin = 1e-9;
      static constexpr Real kCommitCap  = 1e14;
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
                Real act_lo, act_hi;
                int n_lo_inf, n_hi_inf;
                row_activity_counted(row, lo, hi, act_lo, act_hi,
                                     n_lo_inf, n_hi_inf);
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

      // shared per-row interval-activity scan: finite-part sums plus per-side
      // infinity counters.  fbbt_fixpoint needs the counters for its
      // single-inf residual trick; row_activity saturates them back to +-inf.
      // HiGHS stores an infinite bound as +-kHighsInf (1e30), but the FBBT
      // machinery below detects infinity with `== +-numeric_limits::infinity()`
      // and saturates to it.  Seeds therefore have to be normalized on the way
      // in, or the infinity COUNTERS never fire: n_lo_inf/n_hi_inf stay 0, the
      // documented single-infinity residual trick is dead, and residuals
      // computed over several 1e30 terms come out finite -- fabricating a
      // bound, or crossing lo > hi and reporting a spurious infeasibility.
      static Real
      fbbt_seed(Real v)
      {
        const Real hgs_inf = ::highs::bilevel::util::hgs_infinity();
        if (v >= hgs_inf) return std::numeric_limits<Real>::infinity();
        if (v <= -hgs_inf) return -std::numeric_limits<Real>::infinity();
        return v;
      }

      static void
      row_activity_counted(const FbbtRow& row, const std::vector<Real>& lo,
                           const std::vector<Real>& hi, Real& act_lo,
                           Real& act_hi, int& n_lo_inf, int& n_hi_inf)
      {
        const Real inf = std::numeric_limits<Real>::infinity();
        act_lo = 0.0; act_hi = 0.0;
        n_lo_inf = 0; n_hi_inf = 0;
        for (std::size_t p = 0; p < row.idx.size(); ++p)
          {
            const Real a = row.val[p];
            const Index j = row.idx[p];
            const Real clo = a > 0 ? a * lo[j] : a * hi[j];
            const Real chi = a > 0 ? a * hi[j] : a * lo[j];
            if (clo == -inf) ++n_lo_inf; else act_lo += clo;
            if (chi ==  inf) ++n_hi_inf; else act_hi += chi;
          }
      }

      static void
      row_activity(const FbbtRow& row, const std::vector<Real>& lo,
                   const std::vector<Real>& hi, Real& act_lo, Real& act_hi)
      {
        const Real inf = std::numeric_limits<Real>::infinity();
        int n_lo_inf, n_hi_inf;
        row_activity_counted(row, lo, hi, act_lo, act_hi, n_lo_inf, n_hi_inf);
        if (n_lo_inf > 0) act_lo = -inf;
        if (n_hi_inf > 0) act_hi =  inf;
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

        // dense follower objective (MAX convention, see file header);
        // guarded like the identical scatters in gated_network_structure /
        // bilevel_greedy
        dl_.assign(n_vars, 0.0);
        for (Count p = 0; p < data.dl.num_nonzeros(); ++p)
          if (data.dl.index(p) >= 0 && data.dl.index(p) < n_vars)
            dl_[data.dl.index(p)] += data.dl.value(p);

        // per-row C/D entries + dense LL rhs via the shared LL row view
        const ::highs::bilevel::util::LLRowView view =
          ::highs::bilevel::util::build_ll_row_view(data);
        ll_rhs_ = view.rhs;

        // LL primal rows (C block: leader vars, D block: follower vars) as
        // FBBT rows over the GLOBAL variable index space.  LL inequality rows
        // are always '<=' internally (loader normalization); '=' stays '='.
        ll_rows_.assign(n_ll_rows, FbbtRow());
        // D column view for the duality-fixing scan (per follower var:
        // (local row, coeff) pairs)
        dcol_idx_.assign(n_vars, std::vector<Index>());
        dcol_val_.assign(n_vars, std::vector<Real>());
        for (Index r = 0; r < n_ll_rows; ++r)
          {
            ll_rows_[r].rhs = ll_rhs_[r];
            ll_rows_[r].eq =
              data.constraint_sense[ul_rows + r] == ::highs::bilevel::util::hgs_equal();
            for (const auto& e : view.C[r])
              {
                ll_rows_[r].idx.push_back(e.first);
                ll_rows_[r].val.push_back(e.second);
              }
            for (const auto& e : view.D[r])
              {
                ll_rows_[r].idx.push_back(e.first);
                ll_rows_[r].val.push_back(e.second);
                dcol_idx_[e.first].push_back(r);
                dcol_val_[e.first].push_back(e.second);
              }
            // C1.e -- LL row with NO follower variable (D_p == 0).  Purely
            // structural: the test is the emptiness of the D list, no FBBT,
            // no tolerance, no fixpoint, so it is done here rather than in a
            // rule of its own.  The commit (lambda_p := 0 on BOTH bounds) is
            // in apply_dual_side, which carries the certificate.
            //
            // The test is on STORED entries, not on values: an explicit
            // structural zero in D, or two entries that cancel, leaves the
            // list non-empty and the rule simply does not fire.  That is the
            // conservative direction (we forgo a reduction, never claim an
            // unjustified one), so no value scan is worth its cost here.
            if (empty_d_enabled_ && view.D[r].empty()) empty_d_row_[r] = 1;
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
                row.idx.push_back((Index)data.lb_dual_pos(mu_lb_pos_[j]));
                row.val.push_back(1.0);
              }
            if (mu_ub_pos_[j] >= 0)
              {
                row.idx.push_back((Index)data.ub_dual_pos(mu_ub_pos_[j]));
                row.val.push_back(-1.0);
              }
            if (!row.idx.empty())
              stat_rows_.push_back(std::move(row));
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
        // MUST be the HiGHS infinity (1e30), not numeric_limits::infinity():
        // data.primal_vars holds bounds verbatim from HiGHS, so a FREE
        // variable reads -+1e30 and `lb > -numeric_limits::infinity()` is
        // true for it.  The variable would then be "fixed" at lb = -1e30 and
        // fixed_side_ set, driving apply_dual_side's mu zeroing and pair
        // removal for a variable that has no bound-dual column at all.
        const Real inf = ::highs::bilevel::util::hgs_infinity();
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
                ++stats_.duality_fix_lb;
              }
            else if (d > kObjEps && all_nonpos && ub < inf)
              {
                data.primal_vars.add_entry(j, ub, ub, data.primal_vars.type(j),
                                           data.primal_vars.name(j));
                fixed_side_[j] = 'u';
                ++stats_.duality_fix_ub;
              }
          }
      }

      // ----------------------------------------------------------------------
      // C1.b -- shared fixpoint interval FBBT over the LL rows only, with
      // variable boxes = leader bounds (integrality relaxed to the box) +
      // follower bounds POST-fixing.  Scratch arrays only; the model's
      // follower bounds are NEVER tightened (the scratch bounds serve purely
      // as certificates).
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
      // Using other LL rows and C1.a-pinned boxes in a certificate is sound
      // (proof + why the fixpoint is essential: docs/ll_presolve_spec.md).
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
            scratch_lo_[j] = fbbt_seed(data.primal_vars.lb(j));
            scratch_hi_[j] = fbbt_seed(data.primal_vars.ub(j));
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
                ++stats_.bound_releases_ub;
              }
          }
      }

      // ----------------------------------------------------------------------
      // C1.d -- dominated variable bounds (leader-parameterised duplicates).
      //
      // An explicit follower bound -- EITHER side -- that is ALREADY implied,
      // over the whole leader box, by a lower-level row that is a SINGLETON in
      // the follower variables needs no complementarity pair of its own.
      //
      // DETECTION.  LL inequality rows are '<=' internally (the loader negates
      // '>=' rows; build_ll_structure flags only '=' separately, via
      // FbbtRow::eq), so there is ONE row shape and the SIGN OF a picks the
      // side:
      //
      //   row r:  a*y_j + C_r x <= rhs   (r an inequality)
      //     =>    a*y_j <= t(x)   with  t(x) = rhs - C_r x
      //   t_hi = max over the leader box of t(x)  (subtract the MINIMUM of each
      //   v*x_c), i.e. the row at its LOOSEST.
      //
      //  * a > 0:  y_j <= t(x)/a at every leader point, and t/a is INCREASING
      //    in t, so the weakest implied ub is t_hi/a.  The explicit ub is
      //    dominated when t_hi/a <= ub_j.
      //  * a < 0:  dividing FLIPS the row into a LOWER bound, y_j >= t(x)/a at
      //    every leader point, and t/a is DECREASING in t, so min_x t(x)/a is
      //    ALSO attained at t_hi.  The explicit lb is dominated when
      //    t_hi/a >= lb_j.
      //
      // The box extreme is therefore the SAME t_hi on both sides, NOT the
      // opposite one.  Flipping the division direction and flipping which
      // extreme is the worst case for "must hold at EVERY leader point" cancel:
      // both sides need the WEAKEST row-implied bound, which is the row at its
      // loosest rhs.  (a < 0 example:  -2y + 3x <= 6, x in [0,1]  =>
      //  y >= (6-3x)/(-2) = -3 + 1.5x, weakest at x = 0, i.e. at t_hi = 6,
      //  giving y >= -3; any explicit lb_j <= -3 is dominated.)
      //
      // This is the one step of the rule that is easy to get backwards, so it
      // is measured, not asserted: taking the other extreme on the lb side
      // fires on  -y + x <= 1, x in [0,1], y >= 0  -- where the row only ever
      // gives y >= -1 -- and returns 1 for a leader `min x` whose true optimum
      // is 0, i.e. it cuts the optimum off.  The rule above does not fire
      // there: t_hi = 1, t_hi/a = -1, and -1 >= 0 is false.
      //
      // SOUNDNESS is the DUAL-SHIFT argument, NOT C1.b's "never active" one:
      // here the bound CAN be active (at the tie, e.g. x_j = 0 in
      // y_j <= 1 - x_j against y_j <= 1).  Write stationarity per follower
      // column j as
      //     (*)   sum_i D_ij lambda_i + mu_ub_j - mu_lb_j = dl_j,
      // in which the witness row contributes only the term a*lambda_r, being a
      // singleton -- it touches no OTHER follower column.
      //
      //  * ub side (a > 0).  If mu_ub_j > 0 then y_j = ub_j, and row
      //    feasibility gives y_j <= t(x)/a <= t_hi/a <= ub_j, so the chain
      //    collapses to equality and row r is TIGHT.  Set
      //    lambda_r' = lambda_r + mu_ub_j/a, mu_ub_j' = 0: the two changes to
      //    (*) are +a*(mu_ub_j/a) = +mu_ub_j and -mu_ub_j, so stationarity is
      //    preserved; lambda_r' > lambda_r >= 0 because a > 0; complementarity
      //    holds because row r is tight.
      //  * lb side (a < 0).  If mu_lb_j > 0 then y_j = lb_j, and row
      //    feasibility gives y_j >= t(x)/a >= t_hi/a >= lb_j; with y_j = lb_j
      //    the chain again collapses to equality, so row r is TIGHT.  Set
      //    lambda_r' = lambda_r - mu_lb_j/a, mu_lb_j' = 0: the changes to (*)
      //    are a*(-mu_lb_j/a) = -mu_lb_j and +mu_lb_j, so stationarity is
      //    preserved; the shift -mu_lb_j/a is POSITIVE precisely because a < 0,
      //    so lambda_r' > lambda_r >= 0 again; complementarity holds because
      //    row r is tight.
      //
      // The shift's SIGN differs between the sides (mu_ub enters (*) with +1,
      // mu_lb with -1) and in both cases the sign of a is what makes the shift
      // itself positive, which is what keeps lambda' dual-feasible.  Both
      // sides' magnitude is mu/|a|.  So an optimal dual with the bound's
      // multiplier at 0 always exists, and committing it to 0 retains one.
      //
      // We must FORCE the multiplier to 0 (commit ub := 0), not merely drop the
      // pair: leaving it free without its complementarity condition would let a
      // spurious mu > 0 absorb reduced cost at a strictly interior y_j and
      // admit NON-optimal followers.
      //
      // The witness row must keep a FREE lambda -- a lambda pinned to 0 can
      // absorb nothing -- hence the !dead_row_/!eq guards here, and the LIVE
      // re-check in apply_dominated(), which reads the witness column's ub
      // off the built model after every lambda-pinning mechanism has run.
      //
      // A witness row is a SINGLETON in y, so it serves at most one variable
      // and, the sign of a deciding, at most one SIDE of it: the two shifts can
      // never compete for the same lambda.  A variable with BOTH sides
      // dominated uses two DIFFERENT rows, and the two shifts are independent.
      //
      // NB this canNOT be expressed as "relax C1.b's strict <": scratch_hi_ /
      // scratch_lo_ are FBBT fixpoints SEEDED WITH ub_j / lb_j themselves, so
      // scratch_hi_[j] <= ub_j and scratch_lo_[j] >= lb_j hold by construction
      // for EVERY variable and that change would release the whole model.  The
      // implied bound is recomputed here from the row alone.
      // ----------------------------------------------------------------------
      void
      dominated_bounds(const InstanceData& data)
      {
        const Index n_ll_rows = data.ll_num_primal_constraints;
        const Index n_ul_vars = data.ul_num_primal_vars;
        const Real  inf = ::highs::bilevel::util::hgs_infinity();

        // Materialise the shared '='-row column marks now, while the flip
        // state is final (elastic_chain ran) and before absorption_certified()
        // needs them.  See eq_row_column_marks().
        (void) eq_row_column_marks(data);

        for (Index r = 0; r < n_ll_rows; ++r)
          {
            // equality rows carry a free dual and no pair; dead rows have
            // lambda pinned to 0 and cannot absorb mu.
            if (ll_rows_[r].eq || dead_row_[r]) continue;
            Index j = Index(-1);
            Real  a = 0.0;
            Real  t_hi = ll_rows_[r].rhs;   // max of (rhs - C_r x) over the box
            bool  bad = false;
            for (std::size_t p = 0; p < ll_rows_[r].idx.size(); ++p)
              {
                const Index c = ll_rows_[r].idx[p];
                const Real  v = ll_rows_[r].val[p];
                if (c >= n_ul_vars)
                  {
                    if (j >= 0) { bad = true; break; }  // not a singleton
                    j = c;
                    a = v;
                  }
                else
                  {
                    // subtract the MINIMUM of v*x_c to maximise (rhs - C_r x)
                    const Real lo = data.primal_vars.lb(c);
                    const Real hi = data.primal_vars.ub(c);
                    const Real m = (v >= 0.0) ? v * lo : v * hi;
                    if (m <= -inf || m >= inf) { bad = true; break; }
                    t_hi -= m;
                  }
              }
            if (bad || j < 0) continue;
            // a duality-fixed var's mu is handled by the fixing itself, and
            // the fixed side's mu must stay free-ranged (see apply_dual_side)
            if (fixed_side_[j]) continue;
            // The dominance test is stated in ROW space (t_hi <= a*bound)
            // rather than as t_hi/a vs the bound, and carries only
            // floating-point dust -- NOT a feasibility slack.  Both halves
            // are load-bearing:
            //  * DIRECTION.  The absorption argument above needs the witness
            //    row TIGHT whenever the multiplier is positive, and it is
            //    tight only because y_j <= t(x)/a <= t_hi/a <= bound
            //    collapses to equality.  A permissive margin (the historic
            //    `t_hi/a <= ub + kCertEps`) breaks that chain: the witness
            //    row may then carry a slack of up to a*kCertEps, its lambda
            //    is forced to 0 by complementarity, and the multiplier this
            //    site pins to 0 has nothing to absorb it.
            //  * SIZE.  kCertEps is the LP primal feasibility tolerance;
            //    tolerating that much here would admit witness slack larger
            //    than the tolerance the complementarity branching itself
            //    uses.  kForcedEps is the same "only dust" choice made for
            //    the forced-row flip, whose certificate has the same
            //    exactness requirement.
            //  * ROW SPACE.  Dividing the margin by a would make the
            //    admitted witness slack (a * margin) grow with the
            //    coefficient; comparing t_hi against a*bound keeps it flat.
            // MEASURED on the 434 curated instances: the permissive form was
            // decisive on 4 of 2344 ub-side certificates (momentum1_0_100 /
            // _50_50, max gap 9.2e-7); everywhere else t_hi/a == bound
            // EXACTLY, so the tightened test keeps every other reduction.
            if (a > kCertEps)
              {                                    // ub side: y_j <= t_hi/a
                if (released_ub_[j] || dom_ub_row_[j] >= 0) continue;
                const Real ub = data.primal_vars.ub(j);
                if (ub >= inf) continue;
                if (t_hi <= a * ub + kForcedEps)
                  {
                    dom_ub_row_[j] = r;
                    ++stats_.dominated_ub.found;
                  }
              }
            else if (a < -kCertEps)
              {                                    // lb side: y_j >= t_hi/a
                if (released_lb_[j] || dom_lb_row_[j] >= 0) continue;
                const Real lb = data.primal_vars.lb(j);
                if (lb <= -inf) continue;
                // a < 0, so t_hi/a >= lb  <=>  t_hi <= a*lb
                if (t_hi <= a * lb + kForcedEps)
                  {
                    dom_lb_row_[j] = r;
                    ++stats_.dominated_lb.found;
                  }
              }
          }
      }

      // ----------------------------------------------------------------------
      // C1.c -- elastic chain (lambda pinning; the general* mechanism).
      //
      // Interval FBBT over the stationarity system (*) with the C1.b results
      // applied as inputs (all committed model facts, so valid inputs).  A
      // lambda whose interval pins:
      //  * to a strictly positive value: the row binds at every KKT point
      //    (complementarity) -> sense flipped to '=' in data.
      //  * to 0: same commitment as a dead row (lambda ub := 0, pair
      //    skipped) -- the row itself stays '<='.
      //
      // FLIP VERIFICATION (soundness-critical): a pin derived WITH
      // lambda_r's own sign constraint might not survive the flip (the
      // flipped model's lambda_r is FREE), so flip candidates are
      // re-verified with ALL candidates' lambdas relaxed to free; pins that
      // do not survive are dropped (monotone shrink, terminates), and the
      // 0-pins / reported pin values are read from the FINAL run.  Forced
      // rows from C1.b need no such check.
      // (full argument: docs/ll_presolve_spec.md)
      // ----------------------------------------------------------------------
      void
      elastic_chain(InstanceData& data)
      {
        if (stat_rows_.empty()) return;
        const Real inf = std::numeric_limits<Real>::infinity();
        const Index n_ll_rows = data.ll_num_primal_constraints;
        const Index ul_rows = data.ul_num_primal_constraints;
        const Index n_dual = (Index)data.num_ll_duals();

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
              // C1.e's [0, 0] pin is deliberately NOT seeded here.  An
              // empty-D row contributes no entry to dcol_idx_, so its lambda
              // column appears in NO stationarity row and stat_rows_ never
              // reads lo[r]/hi[r] for it -- seeding would be inert.  Worse
              // than inert, in fact: the commit loop below would then see
              // hi[r] <= 0 on an inequality row and re-book the same column
              // as a dead row plus a lambda pin, inflating two counters for
              // a reduction apply_dual_side already made.
            }
          Count pos = 0;
          for (Index v : data.ll_var_with_lb_idxs)
            {
              if (released_lb_[v] || fixed_side_[v] == 'u')
                hi[data.lb_dual_pos(pos)] = 0.0;
              ++pos;
            }
          pos = 0;
          for (Index v : data.ll_var_with_ub_idxs)
            {
              if (released_ub_[v] || fixed_side_[v] == 'l')
                hi[data.ub_dual_pos(pos)] = 0.0;
              ++pos;
            }
        };

        std::vector<char> cand(n_ll_rows, 0);
        std::vector<Real> lo, hi;
        for (int iter = 0; iter < kMaxFlipVerifyIters; ++iter)
          {
            seed_boxes(cand, lo, hi);
            bool infeasible = false;
            stats_.fbbt_rounds += fbbt_fixpoint(stat_rows_, lo, hi, kMaxRounds,
                                                kWorkLimit, infeasible);
            // interval-infeasible dual space: no KKT point exists at all;
            // deduce nothing (conservative), the solver will find out.
            if (infeasible) return;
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
                pin_values_.push_back(0.0);
                ++stats_.lambda_pinned;
              }
            else if (!ll_rows_[r].eq && hi[r] <= 0.0)
              {
                // The interval must say lambda_r <= 0, not merely "small":
                // with lo[r] >= 0 seeded from the sign constraint, hi[r] <= 0
                // pins lambda_r at 0 as a consequence, whereas hi[r] in
                // (0, kPosTol] only says it is small.  Forcing that to zero
                // perturbs stationarity by up to hi[r]*max|D_ij|, which no
                // feasibility tolerance bounds on a badly scaled row -- and
                // the commit is PERMANENT (lambda ub := 0 plus pair removal).
                // kPosTol stays the right test for the POSITIVE pin above,
                // where it only decides whether a pinned value counts as
                // nonzero.
                // MEASURED on the 434 curated instances: the 0-pin fires
                // 3021 times (3 instances) and hi[r] <= 0 held in every
                // single case, so this is a free tightening.
                dead_row_[r] = 1;  // lambda ub := 0 in apply_dual_side
                pin_values_.push_back(0.0);
                ++stats_.lambda_pinned;
              }
          }
      }

      // ---- state ----
      bool              enabled_ = true;
      LL_Presolve_Stats stats_;
      std::vector<Real> pin_values_;

      // per-variable (GLOBAL index): 0 = untouched, 'l'/'u' = duality-fixed
      std::vector<char> fixed_side_;
      std::vector<char> released_lb_;
      std::vector<char> released_ub_;
      // per LL row (LOCAL index)
      std::vector<char> dead_row_;     //< lambda := 0 (dead or pinned at 0)
      std::vector<char> empty_d_row_;  //< C1.e: D_p == 0, lambda := [0, 0]
      std::vector<char> flipped_row_;  //< sense flipped to '=' (forced / pin>0)
      // C1.e gate, read once in run() because the detection sits inside
      // build_ll_structure rather than in the rule dispatch block
      bool              empty_d_enabled_ = true;

      // C1.d: per-variable (GLOBAL index) witness LL row (LOCAL index) whose
      // singleton bound dominates the explicit ub / lb, or -1.  Disjoint by
      // construction: the sign of the row's follower coefficient decides which
      // of the two a given row can ever land in.
      std::vector<Index> dom_ub_row_;
      std::vector<Index> dom_lb_row_;
      // Shared '='-row column marks, built once on first use (see
      // eq_row_column_marks()).  mutable: the accessor is const because its
      // consumers are, and the vector is a pure cache of `data`.
      mutable std::vector<char> eq_col_mark_;
      mutable bool              eq_marks_computed_ = false;
      // C1.d: per-variable (GLOBAL index) flags, set by apply_dominated() only
      // for the mu columns it actually pinned to 0 -- one per SIDE, and a
      // variable can carry both (see dominated_ub_pinned/dominated_lb_pinned)
      std::vector<char>  dom_ub_pinned_;
      std::vector<char>  dom_lb_pinned_;
      // Every dual column the appliers committed to ub 0, as a LOCAL dual id
      // (see pinned_dual_ids()).  Appended at the write site so the record
      // can never drift from what the model actually carries.
      std::vector<Index> pinned_dual_ids_;
      // a dual column ub at or below this counts as pinned to zero -- matches
      // add_complementarity_pairs' own "ub <= 1e-8" pair-skipping guard
      static constexpr double kZeroDualUb = 1e-8;

      void record_pin(Index local_dual_id)
      {
        pinned_dual_ids_.push_back(local_dual_id);
      }

      // cached structure
      std::vector<Real>               dl_;
      std::vector<Real>               ll_rhs_;
      std::vector<FbbtRow>            ll_rows_;
      std::vector<std::vector<Index>> dcol_idx_;
      std::vector<std::vector<Real>>  dcol_val_;
      std::vector<Index>              mu_lb_pos_;
      std::vector<Index>              mu_ub_pos_;
      std::vector<FbbtRow>            stat_rows_;
      std::vector<Real>               scratch_lo_;
      std::vector<Real>               scratch_hi_;
    }; // class LLPresolve

  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_LL_PRESOLVE_CCT

// Local Variables:
// mode:C++
// End:
