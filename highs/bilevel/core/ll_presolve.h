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

#ifndef HIGHS_BILEVEL_LL_PRESOLVE_H
#define HIGHS_BILEVEL_LL_PRESOLVE_H 1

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

#include <bilevel/data/dual_column_facts.hpp>
#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/instance_data.h>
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
     * Usage (KktReformulation::build_model / derive_dual_facts):
     *   1. run(data)                -- BEFORE ModelBuilder::hpr.  Pins bounds
     *      in data.primal_vars and flips LL row senses in
     *      data.constraint_sense; remembers the rest for the steps below.
     *   2. apply_dual_side(facts)   -- on the dual-column FACTS TABLE
     *      (dual_column_facts.hpp), seeded with the sign constraints.
     *      Zeroes the dual columns of dead rows / released bounds / fixed
     *      vars, so add_complementarity_pairs' existing "ub <= 1e-8" guard
     *      skips the corresponding pairs.
     *   3. lambda_fbbt_commit(facts) -- C3: stationarity interval FBBT over
     *      the (post-zeroing) dual boxes; commits finite upper bounds.
     *   4. apply_dominated(facts)   -- C1.d, after the closed form.
     * None of these touch a model: ModelBuilder::dual_lower_level creates
     * the dual columns with the table's final boxes.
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
      using InstanceData = highs::bilevel::util::InstanceData;
      using DualColumnFacts = highs::bilevel::util::DualColumnFacts;

      // --------------------------------------------------------------------
      // C1 -- data-level presolve.  Must run BEFORE ModelBuilder::hpr.
      // --------------------------------------------------------------------
      void
      run(InstanceData& data);

      // --------------------------------------------------------------------
      // C1 dual-side application, onto the dual-column facts table (LOCAL
      // dual ids, layout: lambda per LL row, then mu_lb per
      // ll_var_with_lb_idxs, then mu_ub per ll_var_with_ub_idxs).  The model
      // does not exist yet; ModelBuilder::dual_lower_level creates the
      // columns with the boxes this leaves.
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
      apply_dual_side(DualColumnFacts& facts, const InstanceData& data);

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
      // optimal dual satisfies it") -- the one the facts table classes
      // Validity::kRepresentative -- is the closed form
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
      // them load-bearing, which is what the witness's validity class in the
      // facts table records (stamped by witness_ub_representative_valid(),
      // and read by the audit too).  FINITENESS IS NOT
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
      // commits h_r <= M_col on LL rows of the BUILT model, and the opt-in
      // Slater/CC caps write later still -- writers the facts table never
      // sees, so their bounds carry no class there.  The invariant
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
      apply_dominated(DualColumnFacts& facts, const InstanceData& data,
                      bool witness_ubs_final);

      // --------------------------------------------------------------------
      // C3 -- lambda-ub FBBT before the model build (gate HBS_LAMBDA_FBBT,
      // default on, INDEPENDENT of the master gate).  Stationarity interval
      // FBBT seeded from the facts table's CURRENT dual boxes; commits every
      // finite derived upper bound into the table (Validity::kGlobal,
      // Source::kStationarityFbbt), tighten-only.  SOUND: the bounds are
      // interval consequences of stationarity + dual sign constraints, so
      // they are master-valid implied bounds -- the feasible set is
      // unchanged.  No follower-primal data is touched.
      // (rationale: docs/ll_presolve_spec.md)
      // --------------------------------------------------------------------
      void
      lambda_fbbt_commit(DualColumnFacts& facts, const InstanceData& data);

      // --------------------------------------------------------------------
      // queries for add_complementarity_pairs (a presolve-fixed variable's
      // bound residual is identically zero, so its pair is skipped)
      // --------------------------------------------------------------------
      // True when local dual id `k` (>= n_ll_rows) is the bound dual of the
      // bound at which a duality-fixed variable was pinned -- the side
      // apply_dual_side keeps free-ranged.  Used by lambda_fbbt_commit (C3) to
      // avoid clamping that mu (see the note at the commit site).
      bool
      is_fixed_side_dual(const InstanceData& data, Index n_ll_rows, Index k) const;

      bool fixed_at_lb(Index var_idx) const;
      bool fixed_at_ub(Index var_idx) const;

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
      bool dominated_ub_pinned(Index var_idx) const;

      bool dominated_lb_pinned(Index var_idx) const;

      // The WITNESS row (LOCAL LL row index) C1.d detected for `var_idx`
      // (GLOBAL), or -1.  Detection, not commit -- pair with
      // dominated_ub_pinned() when the model's actual dual choice matters.
      // Read-only; exposed for the absorption audit
      // (kkt_reformulation::report_c1d_absorption).
      Index dominated_ub_row(Index var_idx) const;

      // Same for the LOWER side.  Consumer: the greedy dual shift, which needs
      // the row AND its coefficient to reproduce lambda_r' = lambda_r - mu/a.
      Index dominated_lb_row(Index var_idx) const;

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
      bool row_sense_flipped(Index r) const;

      // C1.e detection result for LOCAL LL row r: the row carries no follower
      // variable, so apply_dual_side committed lambda_r := [0, 0].  Detection
      // AND commit agree here (unlike C1.d's witness/pin split): the rule has
      // no refusal path.  Read-only; exposed for the unit test.
      bool row_has_empty_d(Index r) const;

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
      eq_row_column_marks(const InstanceData& data) const;

      // Convenience for the consumers that only care about mark 1.
      bool col_has_free_dual(const InstanceData& data, Index j) const;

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
      // The ONE classifier: KktReformulation::derive_and_apply_lambda_bounds
      // runs it on every LL row right after the closed form and stamps
      // Validity::kRepresentative into the facts table where it holds.
      // apply_dominated and the audit (report_c1d_absorption) both read that
      // stamp, so the decision and the report can never disagree about which
      // pins are at risk.  Valid because nothing between the closed form and
      // C1.d writes a lambda ub (C1.d itself writes mu columns only).
      // --------------------------------------------------------------------
      static bool
      witness_ub_representative_valid(const std::vector<double>& closed_form_ub,
                                      Index r, Real wub);

      bool
      absorption_certified(const InstanceData& data, Index var_idx) const;

      // The dual-side COMMIT record.  LOCAL dual ids (offsets from
      // first_dual_var_idx into the [lambda | mu_lb | mu_ub] block) whose
      // upper bound apply_dual_side()/apply_dominated() actually wrote to 0
      // in the facts table, and so in the KKT model built from it -- dead rows, released bounds, duality-fixed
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
      const std::vector<Index>& pinned_dual_ids() const;

      const LL_Presolve_Stats& stats() const { return stats_; }

      // Whether the component is live.  run() clears this when the master gate
      // is off OR the follower is quadratic (nonzero Gl/Hl): none of the C1/C3
      // certificates cover a quadratic follower, so the whole component stands
      // down and apply_dual_side no-ops.  Read-only; exposed for the unit test.
      bool enabled() const { return enabled_; }

      // --------------------------------------------------------------------
      // C4 -- runtime report, printed next to "Bilevel structure".  One quiet
      // line when nothing fired, the full block otherwise.
      // --------------------------------------------------------------------
      // One side's C1.d refusal detail, appended only where there is any --
      // so an instance that pins everything on both sides still prints the
      // bare "N (lb X, ub Y)".
      static void
      append_dominated_detail(std::ostringstream& oss, const char* side,
                              const LL_Dominated_Side_Stats& s);

      void
      print_report() const;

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
                    bool& infeasible);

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
      fbbt_seed(Real v);

      static void
      row_activity_counted(const FbbtRow& row, const std::vector<Real>& lo,
                           const std::vector<Real>& hi, Real& act_lo,
                           Real& act_hi, int& n_lo_inf, int& n_hi_inf);

      static void
      row_activity(const FbbtRow& row, const std::vector<Real>& lo,
                   const std::vector<Real>& hi, Real& act_lo, Real& act_hi);

      // ----------------------------------------------------------------------
      // structure caches (built once from data; row indices are LOCAL LL row
      // indices r = global - ul_num_primal_constraints)
      // ----------------------------------------------------------------------
      void
      build_ll_structure(const InstanceData& data);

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
      duality_fixing(InstanceData& data);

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
      fbbt_rows_and_bounds(InstanceData& data);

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
      // off the facts table after every lambda-pinning mechanism has run.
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
      dominated_bounds(const InstanceData& data);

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
      elastic_chain(InstanceData& data);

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

      void record_pin(Index local_dual_id);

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

#endif // HIGHS_BILEVEL_LL_PRESOLVE_H

// Local Variables:
// mode:C++
// End:
