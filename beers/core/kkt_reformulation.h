// -----------------------------------------------------------------------------
/// @file
/// @brief  KKT LP relaxation for LP-LP bilevel problems (no big-M).
///         Complementarity is enforced by branch-and-bound, not by
///         binary indicator variables.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_KKT_REFORMULATION_H
#define BEERS_KKT_REFORMULATION_H 1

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
#include "beers/mip/HighsMipHeuristicHook.h"
#pragma clang diagnostic pop

#include <beers/data/env_flag.hpp>
#include <beers/data/mip_solver_exit_codes.hpp>
#include <beers/data/pbc.hpp>
#include <beers/data/instance_data.h>
#include <beers/data/instance_loader.h>
#include <beers/data/ll_row_view.hpp>
#include <beers/data/model_builder.h>
#include <beers/data/model_sanity_checker.hpp>
#include <beers/data/solution_handler.h>
#include <beers/data/solver_parameters.hpp>
#include <beers/data/default_exception.hpp>
#include <beers/data/highs_model_ops.h>
#include <beers/data/hgs_options.hpp>
#include <beers/data/sparse_matrix.hpp>
#include <beers/data/sparse_vector.hpp>
#include <beers/data/variable_vector.hpp>
#include <beers/core/ll_presolve.h>
#include <beers/core/ul_presolve.h>
#include <beers/core/heuristic_manager.h>
#include <beers/core/sd_exact_row.h>
#include <beers/core/strategy_cuts.h>
#include <beers/core/dual_bound_provider.h>
#include <beers/core/lambda_bound_derivation.h>
#include <beers/core/lambda_bound_oracle.hpp>
#include <beers/core/bilevel_greedy.h>
#include <beers/core/bilevel_rounding.h>
#include <beers/padm/padm_reformulation.h>
#include <beers/padm/padm_heuristic.h>
#include "beers/core/det_effort.hpp"

namespace beers
{
  namespace core
  {
    using RelaxationMode = beers::padm_heuristic::RelaxationMode;

    // heuristics component (kkt_heuristics.h): a plain class that holds a
    // reference to this object and works on its members through the
    // friendship.  Only forward-declared here -- its two construction sites
    // (the HeurHookAdapter override and the print_heuristics_summary
    // forwarder) have their bodies in kkt_heuristics.cpp, where the complete
    // type is available.  This one-directional dependency is what lets the
    // header stop including the heuristics header (the old class template
    // existed only to break that include cycle).
    class KktHeuristics;

    /// What the run's option list said about the tree search, as
    /// apply_run_options() derived it.
    struct TreeScheduling
    {
      /// The list set the HiGHS option `parallel` itself; it then decides
      /// the tree over bilevel_parallel_tree.
      bool raw_parallel = false;
      /// The run asked for threads = 0, HiGHS's automatic count; the
      /// `threads` option now holds the count the scheduler will have.
      bool threads_automatic = false;
    };

    /// Applies the run's option list to `highs` after the caller's own
    /// settings (the thread count first), replaces threads = 0 by the
    /// scheduler's actual size, then derives the tree switch from the final
    /// values: `parallel` follows bilevel_parallel_tree at two or
    /// more threads unless the list set `parallel` itself, and a one-thread
    /// run under work budgets keeps `parallel` off.  The KKT model
    /// (configure), the preparation phase and the banner all resolve the
    /// options here, so they cannot disagree.  A setting HiGHS rejects
    /// throws std::runtime_error when `strict`, else it is skipped (the
    /// banner path: usage_error() reports it).
    TreeScheduling
    apply_run_options(Highs& highs,
                      const std::vector<std::pair<std::string, std::string>>&
                        highs_options,
                      bool strict);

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

      using SparseMatrix   = beers::util::SparseMatrix;
      using SparseVector   = beers::util::SparseVector;
      using VariableVector = beers::util::VariableVector;

      using InstanceLoader      = beers::util::InstanceLoader;
      using InstanceData        = beers::util::InstanceData;
      using ModelBuilder        = beers::util::ModelBuilder;
      using ModelSanityChecker = beers::util::ModelSanityChecker;

      // A complementarity pair: (primal_col, dual_var_idx).  For constraint and
      // (lb!=0 / ub) complementarities primal_col is an explicit slack column;
      // for the Tier-1 lb==0 case it is the lower-level variable itself.
      using ComplPair = std::pair<Index, Index>;

      // Kind of a complementarity pair, in lockstep with compl_pairs_.
      enum class ComplKind { CONSTRAINT, VAR_LB, VAR_UB };

      // RelaxationMode::LP_LP is the solver's relaxation.  MIP_LP (the
      // leader keeps its integrality) is internal and experimental: no
      // primal heuristics when the leader has integer columns (issue
      // #104).  Every later test of the mode is `== LP_LP` or `!= LP_LP`,
      // so the constructor admits LP_LP, MIP_LP only under
      // mip_lp_allowed(), and nothing else: it throws a DefaultException
      // with relaxation_refusal() before the instance load.  The CLI checks
      // first for a plain usage error.
      KktReformulation(std::string mps_filename, std::string aux_filename,
                      RelaxationMode relaxation_mode = RelaxationMode::LP_LP);

      // The internal switch for MIP_LP, for development and tests:
      // BEERS_ALLOW_MIP_LP holding an explicit on-value (1, on, true, yes,
      // any nonzero integer; beers_env_switch).  It fails closed: unset, an
      // off-value, the empty string and anything unrecognised refuse.
      static bool mip_lp_allowed();
      // Why the constructor refuses `mode` (one line, no line ending), or ""
      // when it admits it: MIP_LP without the switch (saying so when the
      // switch's value was not understood); NONE or an out-of-range value
      // always, since the KKT reformulation needs a continuous follower and
      // NONE would otherwise run as MIP_LP.
      static std::string relaxation_refusal(RelaxationMode mode);

      ~KktReformulation() = default;

      // ---------------------------------------------------------------------
      // Model construction
      // ---------------------------------------------------------------------

      void
      build_model();

      // The bilevel presolve phase on its own, so a caller can print the
      // phase title BEFORE the work rather than after it (log_layout.hpp).
      // Returns a terminal outcome if follower presolve proves infeasibility
      // or its overall deadline expires. Idempotent: build_model calls it
      // too, and a caller that did not
      // announce the phase still gets the reductions.
      BilevelPresolveOutcome
      run_bilevel_presolve(const LLPresolveOptions& options = {});

      // The run's feature controls (feature_controls.h), resolved from the
      // option list before the bilevel presolve: the presolve and the model
      // build run before configure() applies the same list to the KKT
      // model.  Without a call every control is at its default.
      void
      set_feature_controls(const FeatureControlFields& features)
      { features_ = features; }
      const FeatureControlFields& feature_controls() const
      { return features_; }

      const std::string& presolve_outcome_reason() const
      { return ll_presolve_.outcome_reason(); }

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
      // valid bound.  (call-site rationale: docs/internal/misc.md)
      bool
      sd_exact_gates_pass();

      void
      derive_and_apply_lambda_bounds();

      // ---------------------------------------------------------------------
      // C1.d ABSORPTION AUDIT (BEERS_C1D_ABSORB_STATS=1; off by default, and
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
      // bilevel_sd_exact_row (default on, strict certificate gate): add the exact
      // strong-duality row directly to the existing KKT model (validity
      // check: beers/check/TestSdBound.cpp). Requires, in order:
      //   - leader_binarization_certified(): STRUCTURE proves the linking
      //     vars are implied binary (declared types are deliberately not
      //     consulted -- structure is the only sound certificate),
      //   - data_.zero_sum_interdiction_certificate().ok: the leader's
      //     objective genuinely minimizes the follower's value; dropping
      //     complementarity is only sound when this holds too.
      // (full rationale: docs/sd_capacity_bound.md)
      // ---------------------------------------------------------------------
      void
      enable_sd_exact_mode();

      // The exact formulation without a structural certificate, outside
      // lp-lp: every linking leader column is a DECLARED integer column
      // with a box inside [0, 1], and every follower row dual that
      // multiplies one has a finite box on the model.  Then each product
      // lambda_p * x_j is linearized exactly with one column and two rows,
      // and the strong-duality row is exact at every integer leader point.
      // The complementarity pairs stay registered: the rows replace the
      // root strong-duality block only.  No zero-sum certificate is
      // needed: that one only supports the implied-binary argument.
      // Called by enable_sd_exact_mode() when the structural chain does
      // not fire; does nothing when no product would be built.
      void
      enable_sd_exact_mode_declared_binary();

      // The box [lo, hi] of follower row dual p that the strong-duality
      // rows are stated for: the model column's lower bound, and the
      // derived upper bound where one exists, else the column's.
      std::pair<Real, Real>
      sd_dual_box(Index p) const;
      // The structural chain of enable_sd_exact_mode(): true when it built
      // the exact row.
      bool
      enable_sd_exact_mode_structural();

      // Publish the per-link data the LAZY capacity-bound separator needs
      // (HighsSdCapBoundCuts). The static McCormick rows keep the globally
      // valid reachability M; the separator re-derives the sharper
      // phi-aware bound whenever the incumbent improves and adds a stronger
      // row, which is what makes this work WITHOUT knowing an incumbent at
      // build time.
      //
      // bilevel_sd_capacity_bounds=off disables; default on (see below).
      void
      publish_capbound_links(const gated_network::Consensus& S);

      // Whether bilevel_sd_exact_row fired for this instance.
      // Which exact strong-duality formulation the build chose.
      //   Structural:     certified implied-binary leader; the exact row
      //                   REPLACES the complementarity pairs (none are
      //                   registered).
      //   DeclaredBinary: declared-binary leader under mip-lp; the exact
      //                   rows sit NEXT TO the pairs and replace only the
      //                   root strong-duality block.
      enum class SdExactMode { None, Structural, DeclaredBinary };
      // Exact rows are on the model (either mode): the root
      // strong-duality block is not installed.
      bool sd_exact_rows_present() const
      { return sd_exact_mode_ != SdExactMode::None; }
      // The exact row replaced the pairs: nothing that works on pairs has
      // anything to work on.
      bool sd_exact_without_pairs() const
      { return sd_exact_mode_ == SdExactMode::Structural; }

      // Whether derive_and_apply_lambda_bounds() applied the closed form
      // although bilevel_derived_dual_bounds is off, because the exact SD
      // row's certificate holds (sd_exact_gates_pass()).  That is decided
      // one gate before enable_sd_exact_mode(), so the row itself may still
      // not fire.
      bool derived_dual_bounds_forced() const
      { return derived_dual_bounds_forced_; }

      // Re-declare the linking leader columns (only) as binary. Called by
      // enable_sd_exact_mode(), which requires a binary leader for its
      // dropped-complementarity soundness argument -- see
      // add_exact_sd_row()'s docs.
      void
      binarize_linking_vars();

      // ---------------------------------------------------------------------
      // bilevel_sd_exact_row: add the exact strong-duality row as a persistent model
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
      //  beers/check/TestSdBound.cpp, TestSdBruteForce.cpp)
      // ---------------------------------------------------------------------
      void
      add_exact_sd_row(const sd_exact::SdRowSpec& spec, const core::DualBoundProvider& provider);

      // Lower-level presolve results (stats printing lives in solver.hpp,
      // next to report_structure()).
      const LLPresolve& ll_presolve() const { return ll_presolve_; }
      const ULPresolve& ul_presolve() const { return ul_presolve_; }

      // Run HiGHS native MIP B&B (complementarity branching inside HiGHS)
      // with the options configure() set: the time limit is the only one
      // written here.
      MIPSolverExitCode
      run_mip(Real time_limit);

      Real         mip_obj_val()    const { return ::beers::util::hgs_obj_val(model_); }
      Real         mip_dual_bound() const { return ::beers::util::hgs_mip_dual_bound(model_); }
      int64_t      mip_node_count() const { return ::beers::util::hgs_mip_node_count(model_); }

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
      add_strategy_value_root_cuts(Real bnb_time_limit, Count threads,
                                   Real wall_cap = kHighsInf);

      // PADM root-heuristic options, the results table and the cout
      // silencer now live on HeuristicManager (core/heuristic_manager.h) -- the
      // aliases keep solver.hpp's and the KktHeuristics view's spellings.
      using PadmRootOptions = HeuristicManager::PadmRootOptions;
      using HeurResult      = HeuristicManager::HeurResult;
      using CoutSilencer    = HeuristicManager::CoutSilencer;

      // Build greedy with its C1.d dominated-multiplier shift list (see the
      // block comment inside); disables greedy when no lower level is
      // detected.
      void
      install_greedy(const PadmRootOptions& opts);

      // The C1.d commits greedy must move its duals onto (see
      // install_greedy); shared with the user heuristics' follower_response
      // service, which builds its own BilevelGreedy.
      std::vector<greedy::BilevelGreedy::DomShift>
      greedy_dom_shift() const;

      // ---- user-defined heuristics (bilevel_heuristic.h) ------------------
      // Register before solve(); forwarded to the HeuristicManager.
      void
      add_user_heuristic(std::shared_ptr<BilevelHeuristic> h);
      std::size_t num_user_heuristics() const
      { return heur_.user_heuristics_.size(); }
      std::vector<std::string> user_heuristic_names() const
      {
        std::vector<std::string> n;
        for (const auto& u : heur_.user_heuristics_) n.push_back(u.name);
        return n;
      }
      // Undo the BEERS_USERSOL_NODE_FREQ the user-owned node cadence set
      // (no-op otherwise).  Called by the solver once run_mip returns.
      void
      restore_user_node_env();

      // Root-heuristic manager setup: registers the single user-solution
      // callback under which every root heuristic (PADM, greedy
      // follower-response, LP-point rounding) runs as an isolated peer; the
      // manager collects their candidates and injects the best one.
      void
      setup_root_heuristics(const PadmRootOptions& opts);

      // ---------------------------------------------------------------------
      // Strong-duality valid inequality: the -R root-aggregation template
      // ---------------------------------------------------------------------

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
      // expr box = [Cix-, Cix+], u box = [lam-, lam+], and the
      // compl-substituted form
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
      // The box reading replaced it in 2026-08 (first opt-in, then the
      // default); the sweep lost on every axis measured (nodes,
      // tree time with setup excluded, wall time, completion rate --
      // hard-killed on 140/434 vs 9) and on SOUNDNESS, proving an invalid
      // optimum on general30-30-30-20-20-9.  The sweep and its separation
      // models are deleted (2026-09), so the box reading is unconditional.
      // (the box bounds are
      // only ever LOOSER than OBBT's, so every facet built from them stays
      // valid)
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

      // Fill the four corner arrays ONCE -- the ORIGINAL-space boxes the
      // template stores per link (expr_lb/ub, u_lb/ub), read from the
      // committed column bounds and the lambda oracle.  The coverage gate is
      // NOT decided here: HighsSdRootAggregate decides it at the root, on
      // these boxes intersected with the live presolved ones, after folding
      // every link whose factor box is a single point into the base form.
      void
      prepare_sd_corners();

      void
      configure(Count threads, bool output,
                const std::string& presolve = "choose",
                int random_seed = 0,
                const std::vector<std::pair<std::string, std::string>>&
                  highs_options = {});

      // Accessors
      const InstanceData& instance_data()  const { return data_; }
      // Structural leader-integrality certificate; the logic lives in
      // core/sd_exact_row.hpp, this forwarder supplies the consensus cache.
      bool leader_binarization_certified();
      RelaxationMode        relaxation_mode() const { return relaxation_mode_; }
      // Read-only view of the built KKT model (columns, rows, bilevel_
      // pair annotations).  Test-facing: beers/check/TestCutValidity.cpp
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
      // columns.  The latter matters on the bilevel_sd_exact_row path, which
      // binarizes the leader and drops the pairs -- pairs-only detection
      // wrongly classified that as "plain LP" and appended a second,
      // contradictory synthesized report after the real one.
      bool model_is_mip() const;

    public:

    private:

      // Register complementarity conditions with HiGHS for native branching.
      // build_model's closing step, and NOT idempotent (it appends), so it
      // has exactly one caller and stays private.
      //  * LL inequality constraints stay inequalities and are registered as
      //    row-based pairs (row_i, lambda_i) -- no slack column is created;
      //    branching forces the row active or fixes lambda_i to zero.
      //  * Variable lower bounds with lb == 0 are registered directly as
      //    (y_j, lambda_lb_j); nonzero lb and upper bounds use an explicit
      //    slack column plus its defining row.
      // All complementarity bound tightening now happens inside HiGHS presolve
      // (HPresolve::complementarityBoundTighten); there is no outer presolve.
      void
      add_complementarity_pairs();

      // ---------------------------------------------------------------------
      // The DUAL-SIDE FACTS of the bilevel presolve, derived onto the facts
      // table dual_facts_ (beers/data/dual_column_facts.hpp) BEFORE the
      // dual block exists; ModelBuilder::dual_lower_level then creates the
      // dual columns WITH those boxes.  C1, the closed form and C1.d are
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
      // Each writer is one line in the body, so dropping a source is a
      // one-line change (C3, the stationarity FBBT, left this way for
      // HPresolve::complementarityBoundTighten).
      //
      // PRIVATE, and not idempotent, deliberately: both exist to own an
      // ordering, so a second call would violate it silently -- in
      // particular apply_dominated DECREMENTS its `found` counters on a
      // refusal, so re-entering it corrupts the C1.d statistics with no
      // diagnostic.  build_model() is the one caller.
      //
      // The consumers are still pre-run -- the SD corners and template
      // facets, and the heuristics' dual spaces, all read these bounds off
      // the built model before Highs::run().  (open items: the backlog in
      // docs/ll_presolve_spec.md, section 8; the rest of the extension list
      // of the old architecture_flow.html went to the backlogs of
      // sd_architecture.md, compl_probe.md and branching_policies.md,
      // issue #106)
      // ---------------------------------------------------------------------
      void
      derive_dual_facts();

      // Publish the follower's FREE duals -- lambda_r of every '=' LL row
      // whose facts lb is -inf -- onto the KKT model
      // (HighsBilevelAnnotations::follower_free_duals), right after
      // dual_lower_level created them.  HPresolve commits their finite
      // scratch-FBBT upper bounds before its initial sweep
      // (complFreeDualUbPass).  Bound duals (mu) are never listed: the
      // fixed-side mu of a duality-fixed follower variable must stay free.
      void
      publish_follower_free_duals();

      // The static (spec-free) part of the bilevel_sd_exact_row gate chain, shared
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

      // Relaxes the integrality the mode drops (lp-lp: both levels, mip-lp:
      // the follower) and records in leader_integer_cols_ how many leader
      // columns stay integer.
      void relax_all_vars();

      // ---------------------------------------------------------------------
      // PADM root heuristic internals
      // ---------------------------------------------------------------------

      using PadmProblem =
        beers::padm_heuristic::PadmReformulation;
      using PadmSolver =
        beers::padm_heuristic::PadmHeuristic;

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
        /// since-removed parallel greedy lanes, and the off arm of
        /// the former greedy-only rounding-candidate switch.  A typed field
        /// makes the next one a compile error.
        /// kUser: a user-registered heuristic (bilevel_heuristic.h).  Its
        /// points take part in the stop rules and the injection but NEVER
        /// seed a built-in engine (seed_improves, the polish bar and the DVS
        /// source all skip them).
        enum class Producer { kUnknown, kGreedy, kPadm, kRound, kUser };
        Producer producer = Producer::kUnknown;
        const char* tag = "";
        /// kUser only: the heuristic's tree-table letter.
        char letter = 0;
        bool found = false;
        Real obj = Real(1e300);
        Real secs = Real(0);
        /// Budget units the engine spent: under BEERS_DETERMINISTIC its
        /// deterministic work (simplex ticks at det_ticks_per_sec), wall
        /// seconds otherwise.  Set by padm_run_root only (the
        /// padm_nopoint_cap charge); 0 elsewhere.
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
      // Lower-level presolve (spec C1): runs at the top of
      // build_model(), owns the reduction records/stats consumed by the
      // solver's report and by add_complementarity_pairs' fixed-var query.
      LLPresolve     ll_presolve_;
      ULPresolve     ul_presolve_;
      FeatureControlFields features_;  //< see set_feature_controls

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
      // (enable_sd_exact_mode), so read the model, not this,
      // for a column's live box.
      ::beers::util::DualColumnFacts dual_facts_;
      // The single place that answers "tightest certified ub on lambda_r"
      // (lambda_bound_oracle.hpp).  Sources register as they certify.
      core::LambdaBoundOracle lambda_oracle_;
      gated_network::Consensus consensus_;
      bool consensus_computed_ = false;

      // bilevel_sd_exact_row: which exact formulation fired for this
      // instance, if any (see SdExactMode).
      SdExactMode sd_exact_mode_ = SdExactMode::None;
      // See derived_dual_bounds_forced().
      bool derived_dual_bounds_forced_ = false;
      bool bilevel_presolve_done_ = false;
      struct SdExactLink { Index u_col = -1; Real M = 0; Index x_col = -1; };
      std::vector<SdExactLink> sd_exact_links_by_row_;
      // The product columns of enable_sd_exact_mode_declared_binary():
      // w_col carries lambda_row * x_col.
      struct SdExactProduct { Index w_col = -1; Index row = -1; Index x_col = -1; };
      std::vector<SdExactProduct> sd_exact_products_;

      // ALL root/node heuristic state -- engines, flags, seeds, latches,
      // budgets, node backoff, results -- lives on the manager (see
      // core/heuristic_manager.h).  The friend KktHeuristics view reaches it
      // as r_.heur_.<name>; nothing else may.
      HeuristicManager heur_;

      // Heuristics fire-count summary -- body in kkt_heuristics.cpp (it
      // constructs the complete KktHeuristics and forwards).
      void
      print_heuristics_summary() const;

      RelaxationMode relaxation_mode_;
      // Leader columns relax_all_vars left integer: 0 under lp-lp, the
      // leader's integer and binary columns under mip-lp.  Counted before
      // enable_sd_exact_mode, whose binarization is the same in both modes.
      // Zero makes the mip-lp model the lp-lp model, so
      // setup_root_heuristics gates on it rather than on the mode.
      Index leader_integer_cols_ = 0;


    }; // class KktReformulation
  } // namespace core
} // namespace beers

#endif // BEERS_KKT_REFORMULATION_H
