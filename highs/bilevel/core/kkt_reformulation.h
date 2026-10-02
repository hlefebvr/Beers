// -----------------------------------------------------------------------------
/// @file
/// @brief  KKT LP relaxation for LP-LP bilevel problems (no big-M).
///         Complementarity is enforced by branch-and-bound, not by
///         binary indicator variables.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_KKT_REFORMULATION_H
#define HIGHS_BILEVEL_KKT_REFORMULATION_H 1

#include <algorithm>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <utility>
#include <numeric>
#include <cmath>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <string>
#include <atomic>
#include <chrono>
#include <future>
#include <condition_variable>
#include <limits>
#include <memory>
#include <set>
#include <cstdlib>
#include <iostream>
#include <exception>

// HiGHS types for the user-solution callback (PADM root heuristic)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-parameter"
#include "Highs.h"
#include "mip/HighsMipHeuristicHook.h"
#pragma clang diagnostic pop

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/data/pbc.hpp>
#include <bilevel/data/instance_data.h>
#include <bilevel/data/instance_loader.h>
#include <bilevel/data/ll_row_view.hpp>
#include <bilevel/data/model_builder.h>
#include <bilevel/data/model_sanity_checker.hpp>
#include <bilevel/data/solution_handler.h>
#include <bilevel/data/solver_parameters.hpp>
#include <bilevel/data/default_exception.hpp>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/hgs_options.hpp>
#include <bilevel/data/sparse_matrix.hpp>
#include <bilevel/data/sparse_vector.hpp>
#include <bilevel/data/variable_vector.hpp>
#include <bilevel/core/ll_presolve.h>
#include <bilevel/core/ul_presolve.h>
#include <bilevel/core/heur_manager.h>
#include <bilevel/core/sd_exact_row.h>
#include <bilevel/core/slater_dual_bounds.h>
#include <bilevel/core/strategy_cuts.h>
#include <bilevel/core/dual_bound_provider.h>
#include <bilevel/core/lambda_bound_derivation.h>
#include <bilevel/core/lambda_bound_oracle.hpp>
#include <bilevel/core/bilevel_greedy.h>
#include <bilevel/core/bilevel_rounding.h>
#include <bilevel/padm/padm_reformulation.h>
#include <bilevel/padm/padm_heuristic.h>
#include "bilevel/core/det_effort.hpp"

namespace highs::bilevel
{
  namespace core
  {
    using RelaxationMode = highs::bilevel::padm_heuristic::RelaxationMode;

    // heuristics component (kkt_heuristics.h): a plain class that holds a
    // reference to this object and works on its members through the
    // friendship.  Only forward-declared here -- its two construction sites
    // (the HeurHookAdapter override and the print_heuristics_summary
    // forwarder) have their bodies in kkt_heuristics.cpp, where the complete
    // type is available.  This one-directional dependency is what lets the
    // header stop including the heuristics header (the old class template
    // existed only to break that include cycle).
    class KktHeuristics;

    class KktReformulation
    {
      // heuristics component (kkt_heuristics.h): stateless, works on this
      // object's members through the friendship
      friend class KktHeuristics;

    public:
      using Self = KktReformulation;

      using Real            = double;
      using IntValue        = int;
      using Dimension       = int;
      using Count           = int;
      using Index           = int;

      using RealVector     = std::vector<double>;
      using IndexVector    = std::vector<int>;
      using CountVector    = std::vector<int>;

      using SparseMatrix   = highs::bilevel::util::SparseMatrix;
      using SparseVector   = highs::bilevel::util::SparseVector;
      using VariableVector = highs::bilevel::util::VariableVector;

      using InstanceLoader      = highs::bilevel::util::InstanceLoader;
      using InstanceData        = highs::bilevel::util::InstanceData;
      using ModelBuilder        = highs::bilevel::util::ModelBuilder;
      using ModelSanityChecker = highs::bilevel::util::ModelSanityChecker;

      // A complementarity pair: (primal_col, dual_var_idx).  For constraint and
      // (lb!=0 / ub) complementarities primal_col is an explicit slack column;
      // for the Tier-1 lb==0 case it is the lower-level variable itself.
      using ComplPair = std::pair<Index, Index>;

      // Kind of a complementarity pair, in lockstep with compl_pairs_.
      enum class ComplKind { CONSTRAINT, VAR_LB, VAR_UB };

      KktReformulation(std::string mps_filename, std::string aux_filename,
                      RelaxationMode relaxation_mode = RelaxationMode::LP_LP);

      ~KktReformulation() = default;

      // ---------------------------------------------------------------------
      // Model construction
      // ---------------------------------------------------------------------

      void
      build_model();

      // The bilevel presolve phase on its own, so a caller can print the
      // phase title BEFORE the work rather than after it (log_layout.hpp).
      // Idempotent: build_model calls it too, and a caller that did not
      // announce the phase still gets the reductions.
      void
      run_bilevel_presolve();

      // The Single-level Reformulation block's content rows: the size of the
      // reformulation as built (with the build's wall time) and the
      // coefficient ranges HiGHS would otherwise print in a geometry of its
      // own.  The caller owns the block title.
      void
      print_kkt_model_rows(Real build_secs) const;

      // Memoized structural-fingerprint accessor: gated_network::detect() is
      // not free (scans the LL block), so compute it once per instance.
      const gated_network::Consensus&
      consensus();

      // Tightest certified upper bound on lambda_r, or -1 when NO source
      // certifies one.  prepare_sd_corners prefers it over the column box
      // for the lambda upper corner -- per-row, never per-family.  Two
      // sources, BOTH needed: the oracle knows every certified mechanism
      // (including late registrants); the live column ub is the accumulated
      // min of every mechanism that COMMITTED.  CONTRACT: the -1 sentinel
      // stays tied to the ORACLE, not the column -- an uncertified row
      // carries ub = +inf, and returning that as a "derived" bound would
      // hand the caller a vacuous McCormick box while claiming it was
      // certified.  (This used to gate a max-lambda OBBT LP; that LP is
      // deleted, so the fallback is now the column box.)
      // (redundancy measurements + guard rationale:
      //  docs/lambda_bound_tightening.md and lambda_bound_derivation.hpp)
      Real
      derived_lambda_ub(Index r) const;

      // Would enable_sd_exact_mode() fire? Answers the gate chain WITHOUT
      // building anything, so derive_and_apply_lambda_bounds() can decide
      // whether the closed form is MANDATORY on this instance (sd_exact uses
      // M as the McCormick big-M with compl_pairs_ empty, so a looser M is
      // strictly worse and the discretionary flag must not suppress it).
      // Deliberately stops one gate short: it does not run
      // build_sd_row_spec() -- erring towards "mandatory" only applies a
      // valid bound.  (call-site rationale: docs/misc.md)
      bool
      sd_exact_gates_pass();

      void
      derive_and_apply_lambda_bounds();

      // ---------------------------------------------------------------------
      // C1.d ABSORPTION AUDIT (HBS_C1D_ABSORB_STATS=1; off by default, and
      // deliberately a separate sweep rather than a test inside
      // apply_dominated's per-bound loop).
      //
      // C1.d pins mu_j := 0 and relies on the shifted dual
      // lambda_r' = lambda_r + mu_j/a being REPRESENTABLE.  apply_dominated
      // only checks that the witness lambda is not pinned to 0; it does not
      // check that a finite committed ub M_r leaves room for the shift.  That
      // check is unnecessary for every GLOBALLY VALID M_r (a bound that holds
      // at every KKT dual holds at the shifted one, which is itself a KKT
      // dual), so the audit only counts the pins whose witness ub is
      // REPRESENTATIVE-valid -- i.e. supplied by the closed form
      // (lambda_bound_derivation.hpp, "SOME optimal dual satisfies it") and
      // not undercut by a globally valid source.  For those it also counts
      // the two configurations in which the composition proof fails:
      // lb_j == ub_j (both bound duals may be positive at once, so the
      // absorption bound picks up a mu_lb_j term) and a follower column
      // touched by an LL EQUALITY row (free dual, so the sign argument the
      // closed form's forcing step needs is lost as well).
      // ---------------------------------------------------------------------
      void
      report_c1d_absorption();

      // ---------------------------------------------------------------------
      // HBS_SD_EXACT (default on, strict certificate gate): add the exact
      // strong-duality row directly to the existing KKT model (validity
      // check: check/bilevel/TestSdBound.cpp). Requires, in order:
      //   - leader_binarization_certified(): STRUCTURE proves the linking
      //     vars are implied binary (declared types are deliberately not
      //     consulted -- structure is the only sound certificate),
      //   - data_.zero_sum_interdiction_certificate().ok: the leader's
      //     objective genuinely minimizes the follower's value; dropping
      //     complementarity is only sound when this holds too.
      // (full rationale: docs/sd_capacity_bound.md)
      // ---------------------------------------------------------------------
      // HBS_SD_CAPBOUND=<Z>, parsed once and shared by the two call sites that
      // must agree on it: enable_sd_exact_mode(), which selects the capacity
      // provider, and derive_dual_facts(), which must know BEFORE
      // apply_dominated that a later dual-bound write may be only
      // optimality-valid.
      // Non-positive / unset / unparseable => the experiment is off.
      static double
      capbound_experiment_Z();

      void
      enable_sd_exact_mode();

      // Publish the per-link data the LAZY capacity-bound separator needs
      // (HighsSdCapBoundCuts). The static McCormick rows keep the globally
      // valid reachability M; the separator re-derives the sharper
      // phi-aware bound whenever the incumbent improves and adds a stronger
      // row, which is what makes this work WITHOUT knowing an incumbent at
      // build time (the limitation of the eager HBS_SD_CAPBOUND knob).
      //
      // HBS_SD_CAPBOUND_LAZY=0 disables; default on (see below).
      void
      publish_capbound_links(const gated_network::Consensus& S);

      // Whether HBS_SD_EXACT fired for this instance.
      bool sd_exact_mode() const { return sd_exact_mode_; }


      // Re-declare the linking leader columns (only) as binary. Called by
      // enable_sd_exact_mode(), which requires a binary leader for its
      // dropped-complementarity soundness argument -- see
      // add_exact_sd_row()'s docs.
      void
      binarize_linking_vars();


      // ---------------------------------------------------------------------
      // HBS_SD_EXACT: add the exact strong-duality row as a persistent model
      // row. Adds only:
      //   - one column u_r >= 0 per McCormick-linked row,
      //   - one McCormick row  u_r - h_r + M_r*x_r >= 0  per such row (h_r,
      //     x_r are the ALREADY-EXISTING dual/leader columns),
      //   - a column-bound h_r <= M_r (load-bearing: without it the
      //     McCormick row is vacuous),
      //   - ONE linking row tying the primal witness a to the dual side:
      //       sum_v w_v*a_v  >=  [budget_row term] + sum_r (direct_coeff_r*h_r
      //                          + u_r) + sum_k ub_k*lambda_ub_k
      //                          - sum_k lb_k*lambda_lb_k
      // Validity: at binary x_r, u_r = max(0, h_r - M_r*x_r) equals
      // h_r*(1-x_r) EXACTLY for any dual-feasible h_r <= M_r.  CONTRACT:
      // never add a McCormick term for a row the provider left uncertified
      // -- an invalid M cuts off bilevel-feasible points silently.
      // (validity essay + sign verification: docs/sd_capacity_bound.md,
      //  check/bilevel/TestSdBound.cpp, TestSdBruteForce.cpp)
      // ---------------------------------------------------------------------
      void
      add_exact_sd_row(const sd_exact::SdRowSpec& spec, const core::DualBoundProvider& provider);

      // Lower-level presolve results (stats printing lives in solver.hpp,
      // next to report_structure()).
      const LLPresolve& ll_presolve() const { return ll_presolve_; }
      const ULPresolve& ul_presolve() const { return ul_presolve_; }

      // Register complementarity conditions with HiGHS for native branching.
      //  * LL inequality constraints stay inequalities and are registered as
      //    row-based pairs (row_i, lambda_i) -- no slack column is created;
      //    branching forces the row active or fixes lambda_i to zero.
      //  * Variable lower bounds with lb == 0 are registered directly as
      //    (y_j, lambda_lb_j); nonzero lb and upper bounds use an explicit
      //    slack column plus its defining row.
      // All complementarity bound tightening now happens inside HiGHS presolve
      // (HPresolve::complementarityBoundTighten); there is no outer presolve.
      // Must be called after build_model().
      void
      add_complementarity_pairs();

      // Run HiGHS native MIP B&B (complementarity branching inside HiGHS).
      // branching_rule: 0 = max-product (default), 1 = pseudocost,
      // 2 = probe strong-branching scores (needs LP-backed probing).
      MIPSolverExitCode
      run_mip(Real time_limit, int branching_rule = 0,
              bool complementarity_root_cuts = true,
              bool complementarity_node_cuts = false,
              bool complementarity_cuts = true);

      Real         mip_obj_val()    const { return ::highs::bilevel::util::hgs_obj_val(model_); }
      Real         mip_dual_bound() const { return ::highs::bilevel::util::hgs_mip_dual_bound(model_); }
      int64_t      mip_node_count() const { return ::highs::bilevel::util::hgs_mip_node_count(model_); }

      Real construction_time() const { return Real(construction_time_); }

      // Re-base the heuristic wall budgets on the REDUCED B&B budget (-t
      // minus preparation).  heur_.padm_opts_.bnb_time_limit is captured at
      // setup_root_heuristics time -- before prep_total exists -- and every
      // heuristic cap of the form bnb_time_limit - running_time measures
      // against the HiGHS MIP timer, which only starts after prep; left
      // unadjusted, a prep-heavy run lets a root-callback heuristic
      // overshoot the -t contract by up to its own cap (review finding).
      // Call right before run_mip, alongside publish_prep_time.
      void set_heuristic_time_budget(Real bnb_budget);

      // Publish the preparation wall time (total + named phases) onto the
      // B&B model so HighsMipSolver::cleanupSolve folds it into the solving
      // report's Timing block.  Call once, right before run_mip.
      void
      publish_prep_time(Real total,
                        std::vector<std::pair<std::string, Real>> phases);

      // Publish the follower's objective (linear part, in the instance's own
      // sense) onto the B&B model, for the log's per-incumbent follower
      // value.  Skipped when the follower objective is quadratic.
      void publish_follower_objective();

      // ---------------------------------------------------------------------
      // Strategy-value root cuts (family-structural; see strategy_cuts.hpp).
      //
      // Strict structural detection of the consensus-interdiction (KNP
      // tree-*) family, then a Kelley closure loop on a fresh HPR LP whose
      // separated cuts -- linear minorants of the follower value function,
      // valid at every bilevel-feasible point -- are added to the B&B
      // model.  No-op (one O(nnz) scan) on non-matching instances.
      // Must be called after add_complementarity_pairs() (row indices of
      // the registered pairs must not shift) -- cuts are appended, existing
      // indices are unchanged -- and after configure() (thread scheduler).
      // ---------------------------------------------------------------------
      Count
      add_strategy_value_root_cuts(Real bnb_time_limit, Count threads);

      // PADM root-heuristic options, the results table and the cout
      // silencer now live on HeurManager (core/heur_manager.hpp) -- the
      // aliases keep solver.hpp's and the KktHeuristics view's spellings.
      using PadmRootOptions = HeurManager::PadmRootOptions;
      using HeurResult      = HeurManager::HeurResult;
      using CoutSilencer    = HeurManager::CoutSilencer;

      // Decide which root-heuristic engines run: greedy, the greedy
      // coupling gate, rounding and its node variant, with the console
      // notes that document each default.  Writes the engine flags on
      // *this; the caller applies the mode / relaxation early-outs on top.
      void
      configure_root_heuristic_engines(const PadmRootOptions& opts);

      // Build greedy with its C1.d dominated-multiplier shift list (see the
      // block comment inside); disables greedy when no lower level is
      // detected.
      void
      install_greedy(const PadmRootOptions& opts);

      // Root-heuristic manager setup: registers the single user-solution
      // callback under which every root heuristic (PADM, greedy
      // follower-response, LP-point rounding) runs as an isolated peer; the
      // manager collects their candidates and injects the best one.
      void
      setup_root_heuristics(const PadmRootOptions& opts);

      // ---------------------------------------------------------------------
      // Strong-duality valid inequality: the -R root-aggregation template
      // ---------------------------------------------------------------------

      // ---------------------------------------------------------------------
      // C1.e: lower-level row p carries NO follower variable (D_p == 0), so
      // ll_presolve committed its multiplier to [0, 0] (ll_presolve.hpp,
      // apply_dual_side).  BOTH of the row's contributions to lin_sd are then
      // identically zero:
      //     base form:  -b_p * lambda_p         == 0
      //     link:        z_p = lambda_p*(C_p x) == 0
      // so neither is emitted at all.  What the row still is, of course, is an
      // ordinary model row constraining x -- C1.e pins the DUAL, it does not
      // delete the row.
      //
      // THIS IS NOT THE FORBIDDEN TERM DROP, and the next reader will assume
      // it is.  The standing rule the coverage gate enforces -- "an incomplete
      // sum is not a valid inequality, so the term cannot just be dropped"
      // (first_uncovered_sd_link, remapSdTemplate) -- is about terms we cannot
      // ESTIMATE.  Dropping an uncovered z_p there replaces an UNKNOWN
      // quantity with 0, and the resulting row is no longer implied by the
      // KKT system, i.e. it can cut off feasible points.  Here the quantity IS
      // 0, provably and at every point of the model, because the column is
      // pinned to [0, 0].  Removing it changes lin_sd by exactly 0.  The
      // distinction is "unknown" versus "known to be zero" -- never "small"
      // versus "large", which is why no tolerance appears below.
      //
      // The bound re-read is the self-certification.  This predicate deletes
      // model content, so it asks the MODEL whether the pin is really
      // committed instead of trusting a detection flag: if some future
      // dual-bound writer ever left the column unpinned, the term comes back
      // rather than silently vanishing.  (Nothing can today -- every dual-ub
      // writer in this file is tighten-only guarded and none writes an lb.)
      //
      // Keyed on C1.e ALONE, deliberately.  A DEAD row's lambda is pinned to
      // [0, 0] as well and its link is equally vacuous, but that is a second,
      // independent reduction with its own flip-set risk; it is not made here
      // so this change carries exactly one behavioural delta.  Rides the
      // HBS_LL_EMPTY_D gate for free: with C1.e off nothing is detected, the
      // predicate is false everywhere and every link and base entry is emitted
      // exactly as before.
      // ---------------------------------------------------------------------
      bool
      sd_row_contributes_nothing(Index p) const;

      // Base linear form of the SD row:
      //   d_l^T y - b^T lambda + lb^T lambda_lb - ub^T lambda_ub
      // over the KKT model's columns.
      void
      build_sd_base_form(IndexVector& base_idx, RealVector& base_val);

      // Root-aggregation mode (the ONLY -R semantics; the former static
      // z-block and the pre-presolve aggregate-and-drop mode are deleted):
      // install the mapped SD template as PURE BOOKKEEPING -- no z column,
      // no lin_sd row, no overestimator touches model_.  remapSdTemplate
      // pushes the forms through the affine postsolve map, and
      // HighsSdRootAggregate rebuilds the z-block in PRESOLVED space at the
      // root -- inside a throwaway SIDE aux LP, never the solved model --
      // solves it once warm from the root basis, and pools the
      // dual-aggregated row + regime corners as cuts.
      //
      // The per-link corner data (prepare_sd_corners must have run):
      // expr box = [Cix-, Cix+], u box = [lam-, lam+], and -- when
      // HBS_R_COMPL_OES=1, its default -- the compl-substituted form
      // z_i = b_i*lambda_i - lambda_i*(D_i y) with the box of D_i y.
      // All boxes are ORIGINAL-space; the mip-side builder recomputes
      // presolved-space boxes and intersects.
      void
      setup_sd_aggregate_root_template();

      // First pass of prepare_sd_corners: max(C_i x) as an INTERVAL bound
      // over the model's committed column box.  Zero LPs.
      //
      // This used to be an OBBT sweep -- one bound LP per lower-level row
      // over a dedicated presolved HPR separation model, thread-chunked.
      // HBS_R_BOXBOUNDS=1 replaced it with the box reading in 2026-08 and
      // became the default; the sweep lost on every axis measured (nodes,
      // tree time with setup excluded, wall time, completion rate --
      // hard-killed on 140/434 vs 9) and on SOUNDNESS, proving an invalid
      // optimum on general30-30-30-20-20-9.  The sweep and its separation
      // models are deleted (2026-09), so the box reading is unconditional.
      // (measurements: docs/sd_lazy_modes.md; the box bounds are only ever
      // LOOSER than OBBT's, so every facet built from them stays valid)
      void
      first_oes_cix_plus_pass(Index n_ll);

      // Row-wise cache of the coupling matrix C, keyed by lower-level row.
      // Plain model data, not separation state: the overestimators are built
      // from committed column bounds without any separation model at all,
      // and the first version of that path core-dumped on an empty cache.
      // Idempotent -- adding the entries twice would double every coefficient.
      void
      ensure_c_rows();

      // Interval bounds of C_i x over the model's column box, saturating so
      // one unbounded term does not produce a NaN.
      void
      cix_box_bounds(const SparseVector& C_i, Real& lo, Real& hi) const;

      // ---------------------------------------------------------------------
      // SD BLOCK COVERAGE GATE.
      //
      // lin_sd is  base + sum_p z_p >= 0  with every z_p free ABOVE, so a
      // SINGLE link without an overestimator makes the WHOLE row vacuous;
      // partial coverage is worth exactly as much as no coverage.  SOUNDNESS:
      // dropping the uncovered TERM is not an option -- an incomplete sum is
      // not a valid inequality (same all-or-nothing rule as remapSdTemplate).
      // So the only choices are "all links covered" or "add nothing", decided
      // here before any column or row is created.  The gate answers "is there
      // a facet AT BUILD TIME" -- revisit if OEs ever become dynamic.
      // (measurement + revisit notes: docs/sd_lazy_modes.md, docs/todo.md)
      Index
      first_uncovered_sd_link() const;

      // ---------------------------------------------------------------------
      // SD GATE SCREEN (HBS_SD_GATE_SCREEN=1, default OFF, READ-ONLY).
      //
      // first_uncovered_sd_link() asks only for a CLASSIC overestimator per
      // link (OE1 / OE2), both of which need a finite box on C_i x.  The
      // complementarity-substituted forms C1 / C2 -- which the template
      // already carries (r_compl_oes(), default on) and which
      // HighsSdRootAggregate already emits -- need a box on D_i y instead,
      // and are never consulted by either gate.  On an instance whose leader
      // columns are unbounded but whose follower columns are boxed, the
      // block is therefore discarded although a valid upper estimate of
      // every z_p exists.
      //
      // This screen answers "is there substrate" WITHOUT changing a single
      // decision: it prints a per-family coverage census and, for every
      // family that covers ALL links, the box-arithmetic vacuity margin of
      // the corner row that family would produce.  Nothing is added to
      // model_ and the gate's verdict is untouched.
      //
      //   lin_sd is   base'w + sum_p z_p >= 0 .
      //   Substituting any valid  z_p <= UB_p(w) + K_p  keeps it valid:
      //     R(w) := base'w + sum_p UB_p(w)  >=  -sum_p K_p .
      //   The row can never cut iff  min_box R  >=  -sum_p K_p , and
      //   margin := min_box R + sum_p K_p  is then >= 0 (VACUOUS).
      //   A negative margin is necessary (not sufficient) for the row to
      //   have content -- same criterion as the shipped vacuity gate, see
      //   docs/sd_row_sparsification.md.
      //
      // Families, exactly as HighsSdRootAggregate emits them:
      //   OE1  z <= Ul*(C_p x) + Eu*lam  - Ul*Eu     needs Ul, Eu finite
      //   OE2  z <= Uh*(C_p x) + El*lam  - Uh*El     needs Uh, El finite
      //   C1   z <= (b-Vl)*lam - Ul*(D_p y) + Ul*Vl  needs Ul, Vl finite
      //   C2   z <= (b-Vh)*lam - Uh*(D_p y) + Uh*Vh  needs Uh, Vh finite
      // plus the EXACT case D_p = 0, where z_p = b_p*lam_p is LINEAR and
      // needs no bound at all (HighsLp.h:188) -- it is always covered, and
      // the current gate can still reject the link that carries it.
      //
      // NB the `exact` counter below still censuses D_p = 0 rows that the
      // template no longer emits at all (C1.e pins their lambda to [0, 0],
      // see sd_row_contributes_nothing).  That is deliberate: this screen is
      // a census of RAW STRUCTURE, asking what substrate exists, not a
      // mirror of what was installed.  Read `exact` as "rows for which the
      // linear form would apply", and expect it to exceed the difference
      // between the template's link count and this screen's.
      //
      // McCormick validity needs FINITE corners, not SIGNED ones: none of
      // the four families assumes lambda >= 0.  An equality LL row is
      // therefore not hopeless in principle, only unbounded in practice --
      // its dual column carries [-inf, +inf] unless something derives a
      // two-sided range.  The screen reports free-dual links separately so
      // that population can be sized on its own.
      // 0 = off (default), 1 = census, 2 = census + per-blocker detail.
      static int
      screen_level();

      void
      screen_sd_gate();

      // Fill the four corner arrays ONCE, using exactly the sources the
      // builders use, so the gate decides on the same numbers that would be
      // built from and the builders do not repeat the work (which under OBBT
      // means repeating the bound LPs).
      void
      prepare_sd_corners();

      // HBS_R_COMPL_OES: whether the -R root-aggregation template carries
      // the complementarity-substituted forms (setup_sd_aggregate_root_template
      // reads == 1, the default).  Historical values: =1 once meant "all
      // static compl facets" and =2 "violated only" in the DELETED static
      // z-block; the row builders are gone, only the template gate remains.
      static int
      r_compl_oes();

      void
      configure(Count threads, bool output,
                const std::string& presolve = "choose",
                bool parallel_tree = false, int random_seed = 0,
                const std::vector<std::pair<std::string, std::string>>&
                  highs_options = {});

      // Accessors
      const InstanceData& instance_data()  const { return data_; }
      // Structural leader-integrality certificate; the logic lives in
      // core/sd_exact_row.hpp, this forwarder supplies the consensus cache.
      bool leader_binarization_certified();
      RelaxationMode        relaxation_mode() const { return relaxation_mode_; }
      // Read-only view of the built KKT model (columns, rows, bilevel_
      // pair annotations).  Test-facing: check/bilevel/TestCutValidity.cpp
      // samples bilevel-feasible points in exactly this column space.
      const Highs& kkt_model() const { return model_; }
      // True iff the KKT model still carries complementarity structure (column
      // or row pairs).  When ll_presolve fully resolves the lower level, ALL
      // pairs are removed and HiGHS solves model_ as a plain LP -- which emits
      // HiGHS's LP report, NOT the bilevel "Solving report"; the solver then
      // synthesizes one (see solver.hpp run_native_bnb).  Query BEFORE run_mip:
      // HiGHS presolve may clear the pairs during the solve.
      bool model_has_pairs() const;

      // True iff run_mip will solve model_ as a MIP and hence HiGHS itself
      // prints the bilevel "Solving report": complementarity pairs OR integer
      // columns.  The latter matters on the HBS_SD_EXACT path, which
      // binarizes the leader and drops the pairs -- pairs-only detection
      // wrongly classified that as "plain LP" and appended a second,
      // contradictory synthesized report after the real one.
      bool model_is_mip() const;

    public:

      // ---------------------------------------------------------------------
      // Slater-type aggregate dual bound -- pipeline extracted to
      // core/slater_dual_bounds.hpp (free functions over slater::Inputs);
      // the derivation and every measured verdict live there.  This
      // forwarder owns the two cache contracts (ensure_c_rows, build_d_rows)
      // and is the ONLY caller.
      // ---------------------------------------------------------------------
      Real
      compute_slater_dual_bounds(bool apply, bool add_row, Count threads,
                                Real time_budget);

    private:

      // ---------------------------------------------------------------------
      // The DUAL-SIDE FACTS of the bilevel presolve, derived onto the facts
      // table dual_facts_ (bilevel/data/dual_column_facts.hpp) BEFORE the
      // dual block exists; ModelBuilder::dual_lower_level then creates the
      // dual columns WITH those boxes.  C1/C3, the closed form and C1.d are
      // facts about the BILEVEL INSTANCE (follower-LP structure), so they
      // are handed to the builder rather than written onto a built model:
      // the front end runs no presolve on the reformulation -- that is
      // HPresolve's job.
      //
      // Two invariants own the ordering, and owning them is why this is a
      // function instead of four calls in build_model:
      //
      //  1. EVERY writer here precedes add_complementarity_pairs() -- by
      //     construction now, since the columns are created with the final
      //     boxes.  A dual column whose ub lands at <= 1e-8 makes its pair
      //     trivially satisfied, and registration SKIPS it -- the pair is
      //     never created (Delta k).  Committed afterwards the pair would
      //     exist and have to be retired by the MIP-side machinery instead,
      //     which is strictly more work for the same reduction.
      //  2. C1.d is LAST among the writers that can pin a witness lambda
      //     to 0, because its dual-shift certificate needs that witness free
      //     to absorb mu (see apply_dominated).  It reads the witness ub and
      //     its validity class from the table.
      //
      // Each writer is one line in the body, so dropping a source (C3 is
      // meant to move into HPresolve) is a one-line change.
      //
      // PRIVATE, and not idempotent, deliberately: both exist to own an
      // ordering, so a second call would violate it silently -- in
      // particular apply_dominated DECREMENTS its `found` counters on a
      // refusal, so re-entering it corrupts the C1.d statistics with no
      // diagnostic.  build_model() is the one caller.
      //
      // The consumers are still pre-run -- the SD corners and template
      // facets, and the heuristics' dual spaces, all read these bounds off
      // the built model before Highs::run().  (open item: the extension
      // overlay in docs/architecture_flow.html)
      // ---------------------------------------------------------------------
      void
      derive_dual_facts();

      // The static (spec-free) part of the HBS_SD_EXACT gate chain, shared
      // by sd_exact_gates_pass() and enable_sd_exact_mode() so the two can
      // never drift apart again (they used to be hand-synced copies).
      bool
      sd_exact_static_gates_pass();

      // Row-wise view of the lower-level D block, keyed by LL row position
      // (0-based below the UL rows).  Shared scaffolding: the consumers used
      // to rebuild this identical vector inline (see also ensure_c_rows()
      // for the C-block analogue).
      std::vector<SparseVector>
      build_d_rows() const;

      // Dense lower-level right-hand side b, keyed like build_d_rows().
      RealVector
      b_of_vector() const;


      bool hpr_model_is_sane();

      void relax_all_vars();


      // ---------------------------------------------------------------------
      // PADM root heuristic internals
      // ---------------------------------------------------------------------

      using PadmProblem =
        highs::bilevel::padm_heuristic::PadmReformulation;
      using PadmSolver =
        highs::bilevel::padm_heuristic::PadmHeuristic;

      using GreedyHeuristic =
        greedy::BilevelGreedy;

      // PADM plumbing, the root/node heuristics, and their reporting live
      // in KktHeuristics (kkt_heuristics.hpp), a stateless component that
      // works on this object directly; the only entry points from here are
      // the heur_hook_ adapter and the print_heuristics_summary forwarder
      // below.  The const_cast in the latter is sound: the const entry
      // point forwards to a body that was a const member here before the
      // move.  CAUTION: this also means the compiler no longer enforces
      // const-ness through that path -- a future mutation of r_ inside a
      // body reached from the const forwarder compiles silently.  Keep the
      // const entry point's body read-only.

      // node runs re-fire on the tree cadence but are the same concrete,
      // always-quiet heuristic as the root run.
      using PadmNodeSolver = PadmSolver;

      // A root-heuristic candidate as the manager sees it: each heuristic
      // computes in isolation (no data_in access) and returns one of these;
      // the manager compares objectives and performs the single injection.
      // Either (xy, duals) -- assembled/gated through inject_padm_point --
      // or a full original-space vector `full` handed to setSolution
      // verbatim (used by heuristics whose point already satisfies every
      // model row to LP tolerance, e.g. the rounding polish LP).
      struct HeurCandidate
      {
        /// WHO produced this point.  Set where the candidate is built, never
        /// inferred from `tag`.
        ///
        /// The polish lane's eligibility used to be recovered from the
        /// display string (`tag.rfind("[greedy", 0) == 0`), which was correct
        /// but silent: a new or renamed tag changed which candidates get
        /// polished with no compile-time signal, and the failure mode is a
        /// lane quietly losing its polish.  That happened twice -- the
        /// since-removed parallel greedy lanes, and the OFF arm of
        /// HBS_ROUND_CAND_GREEDY_ONLY.  A typed field makes the next one a
        /// compile error.
        enum class Producer { kUnknown, kGreedy, kPadm, kRound };
        Producer producer = Producer::kUnknown;
        const char* tag = "";
        bool found = false;
        Real obj = Real(1e300);
        Real secs = Real(0);
        /// Budget units the engine spent: under HBS_DETERMINISTIC its
        /// deterministic work (simplex ticks at det_ticks_per_sec), wall
        /// seconds otherwise.  Set by padm_run_root only (the
        /// HBS_PADM_NOPOINT_CAP charge); 0 elsewhere.
        Real effort = Real(0);
        /// A root PADM lane that a wall limit (its safety net or the -t
        /// deadline) cut before its tick budget: its point depends on
        /// timing and is not offered (padm_run_lane, the lane join).
        bool wall_cut = false;
        RealVector xy, duals, full;
        // Memo of the MIP side's acceptance verdict on this point (see
        // HighsCallbackInput::trySolution), so a candidate that the
        // bound short-circuit already put to the gate is not certified --
        // and its dual-repair LP not re-solved -- when the injection
        // comes round to it.
        enum class Cert { kUnknown, kRejected, kAccepted };
        Cert cert = Cert::kUnknown;
      };

      // Adapter the MIP core calls back through (Highs::setMipHeuristicHook,
      // installed by setup_root_heuristics).  Not owned by HiGHS; this
      // object outlives the model_ member it is installed on, so the
      // pointer can never dangle during a run.
      struct HeurHookAdapter final : HighsMipHeuristicHook
      {
        Self* owner = nullptr;
        // Body in kkt_heuristics.cpp (constructs the complete KktHeuristics).
        // A heuristic failing must never propagate into the MIP search: this
        // is the ONLY frame between the handlers and
        // HighsMipSolverData::queryExternalSolution, so it catches and
        // swallows LOUDLY -- see the fuller note with the definition.
        void
        runHeuristics(HighsMipHeuristicCallPoint call_point,
                      const HighsCallbackOutput& data_out,
                      HighsCallbackInput& data_in) override;
      };
      HeurHookAdapter heur_hook_;

      Highs model_;
      // Wall time of the constructor (instance parsing); charged to the
      // "instance load" preparation phase by the solver's timing report.
      double construction_time_ = 0.0;
      // Per-LL-row corner data for the -R root-aggregation template, read
      // from model_'s committed column box: Cix+/-, lambda-/+ (infinity =
      // absent).
      RealVector vi_cix_plus_, vi_cix_minus_, vi_lam_lo_, vi_lam_hi_;
      InstanceData   data_;
      // Lower-level presolve (spec C1 + C3): runs at the top of
      // build_model(), owns the reduction records/stats consumed by the
      // solver's report and by add_complementarity_pairs' fixed-var query.
      LLPresolve     ll_presolve_;
      ULPresolve     ul_presolve_;

      Index first_dual_var_idx_;

      std::vector<ComplPair> compl_pairs_;      // column-based (var-bound) pairs
      std::vector<ComplKind> compl_kind_;       // kind of each col pair (lockstep)
      // Lockstep with compl_pairs_: which of the primal member's own bounds
      // the pair's residual is measured from (true = upper), and that
      // reference bound's value.  VAR_UB pairs sit directly on y with
      // at_upper=true; VAR_LB pairs on y with bound=lb (0 for the common
      // zero-lb case).
      std::vector<char> compl_at_upper_;
      std::vector<Real> compl_bound_val_;
      std::vector<ComplPair> compl_row_pairs_;  // (row_idx, dual_col) constraint pairs
      std::vector<SparseVector> C_rows_for_primal_var_idxs_;

      // NB on the overestimator families (OE1/OE2/compl C1/C2): they do
      // DIFFERENT jobs -- measured on interKP: OE2 carries the ROOT LEVEL
      // (drop it and the root LP falls to 0, and interKP-500-100-3-1 goes
      // 178 nodes -> 253013), while OE1 carries the COLLAPSE under branching
      // (with lambda_lo = 0 it reads z_p <= Cix_max*lambda_p, so branching
      // lambda_p to 0 forces z_p <= 0).  The regime-corner aggregates in
      // HighsSdRootAggregate keep them apart for exactly this reason.
      bool sd_corners_ready_ = false;       // vi_* filled by prepare_sd_corners

      // Per LL row: the ClosedFormLambdaProvider bound, or -1.  Audit only
      // (the closed-form census in report_c1d_absorption; C1.d decides on
      // dual_facts_' validity stamp instead).
      std::vector<double> closed_form_bound_;
      // The bilevel presolve's per-dual-column facts (LOCAL dual ids; see
      // derive_dual_facts).  Final once build_model has created the dual
      // block from it; NOT updated by later writers on the built model
      // (enable_sd_exact_mode, Slater caps), so read the model, not this,
      // for a column's live box.
      ::highs::bilevel::util::DualColumnFacts dual_facts_;
      // The single place that answers "tightest certified ub on lambda_r"
      // (lambda_bound_oracle.hpp).  Sources register as they certify.
      core::LambdaBoundOracle lambda_oracle_;
      gated_network::Consensus consensus_;
      bool consensus_computed_ = false;

      // HBS_SD_EXACT (add_exact_sd_row()/enable_sd_exact_mode()): whether it
      // fired for this instance (leader binarized, complementarity dropped,
      // exact SD row present). Guards add_complementarity_pairs()'s
      // registration and assemble_kkt_solution()'s solution-filling branch.
      bool sd_exact_mode_ = false;
      bool bilevel_presolve_done_ = false;
      struct SdExactLink { Index u_col = -1; Real M = 0; Index x_col = -1; };
      std::vector<SdExactLink> sd_exact_links_by_row_;

      // ALL root/node heuristic state -- engines, flags, seeds, latches,
      // budgets, node backoff, results -- lives on the manager (see
      // core/heur_manager.hpp).  The friend KktHeuristics view reaches it
      // as r_.heur_.<name>; nothing else may.
      HeurManager heur_;

      // Heuristics fire-count summary -- body in kkt_heuristics.cpp (it
      // constructs the complete KktHeuristics and forwards).
      void
      print_heuristics_summary() const;


      RelaxationMode relaxation_mode_;

      // Wall cap handed to each Slater aux LP (hpr / cc / screen).
      // <= 0 means no cap, which is what it was before 2026-09-11.

    }; // class KktReformulation
  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_KKT_REFORMULATION_H
