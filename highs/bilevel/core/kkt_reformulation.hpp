// -----------------------------------------------------------------------------
/// @file
/// @brief  KKT LP relaxation for LP-LP bilevel problems (no big-M).
///         Complementarity is enforced by branch-and-bound, not by
///         binary indicator variables.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_KKT_REFORMULATION_CCT
#define HIGHS_BILEVEL_KKT_REFORMULATION_CCT 1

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
#include <deque>
#include <limits>
#include <memory>
#include <mutex>
#include <set>
#include <thread>
#include <cstdlib>

// HiGHS types for the user-solution callback (PADM root heuristic)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-parameter"
#include "Highs.h"
#pragma clang diagnostic pop

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/data/pbc.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/instance_loader.hpp>
#include <bilevel/data/ll_row_view.hpp>
#include <bilevel/data/model_builder.hpp>
#include <bilevel/data/model_sanity_checker.hpp>
#include <bilevel/data/solution_handler.hpp>
#include <bilevel/data/solver_parameters.hpp>
#include <bilevel/data/default_exception.hpp>
#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/hgs_options.hpp>
#include <bilevel/data/sparse_matrix.hpp>
#include <bilevel/data/sparse_vector.hpp>
#include <bilevel/data/variable_vector.hpp>
#include <bilevel/core/ll_presolve.hpp>
#include <bilevel/core/ul_presolve.hpp>
#include <bilevel/core/strategy_cuts.hpp>
#include <bilevel/core/dual_bound_provider.hpp>
#include <bilevel/core/lambda_bound_derivation.hpp>
#include <bilevel/core/lambda_bound_oracle.hpp>
#include <bilevel/core/bilevel_greedy.hpp>
#include <bilevel/core/bilevel_rounding.hpp>
#include <bilevel/core/bilevel_fj.hpp>
#include <bilevel/core/sd_expr_bound_refiner.hpp>
#include <bilevel/core/kkt_heuristics.hpp>
#include <bilevel/padm/padm_reformulation.hpp>
#include <bilevel/padm/padm_heuristic.hpp>
#include <bilevel/padm/padm_portfolio.hpp>
#include "bilevel/core/det_effort.hpp"

namespace highs::bilevel
{
  namespace core
  {
    using RelaxationMode = highs::bilevel::padm_heuristic::RelaxationMode;

    class KktReformulation
    {
      // heuristics component (kkt_heuristics.hpp): stateless, works on this
      // object's members through the friendship
      template <class> friend class KktHeuristics;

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

      using SparseMatrix   = highs::bilevel::util::SparseMatrix<Real, Dimension, Count>;
      using SparseVector   = highs::bilevel::util::SparseVector<Real, Dimension, Count>;
      using VariableVector = highs::bilevel::util::VariableVector<Real, Dimension, Count>;

      using InstanceLoader      = highs::bilevel::util::InstanceLoader;
      using InstanceData        = highs::bilevel::util::InstanceData<Real, Dimension, Count>;
      using ModelBuilder        = highs::bilevel::util::ModelBuilder;
      using ModelSanityChecker = highs::bilevel::util::ModelSanityChecker;

      // A complementarity pair: (primal_col, dual_var_idx).  For constraint and
      // (lb!=0 / ub) complementarities primal_col is an explicit slack column;
      // for the Tier-1 lb==0 case it is the lower-level variable itself.
      using ComplPair = std::pair<Index, Index>;

      // Kind of a complementarity pair, in lockstep with compl_pairs_.
      enum class ComplKind { CONSTRAINT, VAR_LB, VAR_UB };

      KktReformulation(std::string mps_filename, std::string aux_filename,
                      RelaxationMode relaxation_mode = RelaxationMode::LP_LP)
        : data_()
        , first_dual_var_idx_(0)
        , has_lin_sd_(false)
        , heur_root_done_(false)
        , relaxation_mode_(relaxation_mode)
      {
        // Construction (dominated by parsing the MPS/aux pair) happens before
        // the solver's own clock starts; record it so solve() can charge it
        // to the "instance load" preparation phase.
        const auto t0 = std::chrono::steady_clock::now();
        ::highs::bilevel::util::hgs_init(model_);
        ::highs::bilevel::util::hgs_init(separation_model_);
        ::highs::bilevel::util::hgs_init(sep_dual_model_);
        InstanceLoader loader(mps_filename, aux_filename);
        data_ = loader.get_instance_data();
        construction_time_ = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t0).count();
      }

      ~KktReformulation()
      {
        // The SD bound refiner's background worker solves on
        // separation_model_/sep_dual_model_, which die with this object;
        // stop it first (idempotent -- the refiner's own destructor also
        // calls shutdown, but template shared_ptr copies may outlive us).
        if (sd_refiner_) sd_refiner_->shutdown();
        // (Node-heuristic activity is now reported in the solving report's
        // "Heuristics" section via print_heuristics_summary().)
      }

      // ---------------------------------------------------------------------
      // Model construction
      // ---------------------------------------------------------------------

      void
      build_model()
      {
        // Lower-level presolve (C1, see ll_presolve.hpp / the spec in
        // highs/bilevel/docs/ll_presolve_spec.md): duality fixing + LL-row
        // FBBT (dead/forced rows, bound releases) + elastic lambda pinning.
        // Must run BEFORE hpr: it applies its reductions by pinning bounds
        // in data_.primal_vars and flipping LL row senses in
        // data_.constraint_sense -- no structural change, so every index
        // formula below stays valid.  HBS_LL_PRESOLVE=off disables.
        // Upper-level presolve (see ul_presolve.hpp): dominated-column fixing
        // of pure-leader columns (decoupled from the follower, so sound under
        // complementarity where HiGHS disables dual reductions wholesale). Runs
        // BEFORE ll_presolve so any future leader-box tightening feeds the
        // follower certificates. Pins bounds in data_ only; HBS_UL_PRESOLVE=off
        // disables.
        ul_presolve_.run(data_);
        ll_presolve_.run(data_);
        // Build HPR (upper + lower level constraints + UL objective)
        ModelBuilder::hpr(model_, data_);
        // Relax all integer/binary variables (LP-LP mode)
        relax_all_vars();
        // Check model sanity
        require(hpr_model_is_sane());
        // Add dual lower-level variables and stationarity constraints
        first_dual_var_idx_ = ::highs::bilevel::util::hgs_num_vars(model_);
        ModelBuilder::dual_lower_level(model_, data_, first_dual_var_idx_);
        // C1 dual-side application: zero the dual columns of dead rows,
        // released bounds and fixed vars' opposite-side bounds, so
        // add_complementarity_pairs' existing "ub <= 1e-8" guard skips the
        // corresponding pairs (Delta k).
        ll_presolve_.apply_dual_side(model_, data_, first_dual_var_idx_);
        // C3: stationarity interval FBBT over the dual columns; commits
        // finite lambda/mu upper bounds onto the KKT model (master-valid;
        // feeds McCormick/OBBT/SD/Balas).  HBS_LAMBDA_FBBT=off disables.
        ll_presolve_.lambda_fbbt_commit(model_, data_, first_dual_var_idx_);
        // Closed-form lambda upper bounds for singleton leader-coupled rows
        // (lambda_bound_derivation.hpp -- no LPs, no fingerprint). Applied
        // here, before setup_separation_model() mirrors the dual bounds and
        // before any McCormick/OBBT/SD machinery reads them, so every consumer
        // sees them. TIGHTEN ONLY: ll_presolve's dual zeroing and the FBBT
        // commit above may already be stronger on a given column.
        // HBS_LAMBDA_DERIVED=0 disables.
        derive_and_apply_lambda_bounds();
        // C1.d commit: zero the mu of follower bounds -- BOTH sides, mu_ub and
        // mu_lb -- already implied by a singleton LL row, so
        // add_complementarity_pairs' "ub <= 1e-8" guard
        // skips their pairs.  Deliberately LAST of the dual-bound mutations
        // that can PIN A WITNESS LAMBDA TO 0 (dead rows, lambda_fbbt_commit,
        // the closed form above): a witness whose lambda is pinned to 0 can no
        // longer absorb mu.
        //
        // It is NOT last overall, and does not need to be.  enable_sd_exact_mode
        // below and the opt-in Slater caps still write LL-row dual ubs
        // afterwards -- on the gated-network family they land on C1.d's own
        // witness rows -- and that is safe because their certificates
        // re-derive on the follower LP C1.d reduces (which has the SAME
        // feasible set: the dropped ub was redundant).  The one configuration
        // with no such re-derivation is HBS_SD_CAPBOUND=<Z>, the
        // OPTIMALITY-valid capacity provider, and C1.d stands down there
        // rather than compose two independent "SOME optimal ..." claims.
        // (full statement of the invariant, and why a re-check cannot replace
        //  the stand-down: ll_presolve.hpp apply_dominated)
        // closed_form_bound_ (set by derive_and_apply_lambda_bounds above) is
        // the ONE pre-C1.d lambda-ub source that is only representative-valid,
        // so it is what decides whether a finite witness ub needs the
        // absorption argument at all.  Empty when the closed form never ran,
        // which correctly means "no representative-valid ub exists".
        ll_presolve_.apply_dominated(model_, data_, first_dual_var_idx_,
                                     /*witness_ubs_final=*/
                                     !(capbound_experiment_Z() > 0.0),
                                     closed_form_bound_);
        // Audit only, off by default and OUTSIDE apply_dominated's loop:
        // HBS_C1D_ABSORB_STATS=1 reports whether any C1.d pin sits on a
        // witness lambda whose committed ub is only REPRESENTATIVE-valid.
        if (std::getenv("HBS_C1D_ABSORB_STATS")) report_c1d_absorption();
        // HBS_SD_EXACT (default on, strict certificate gate): when the
        // STRUCTURE certifies the linking leader vars are implied binary,
        // add the exact SD row, re-declare the linking vars (only) as
        // binary, and drop ALL complementarities --
        // add_complementarity_pairs() checks sd_exact_mode_ and skips
        // registration entirely when this fired.
        enable_sd_exact_mode();
      }

      // Memoized structural-fingerprint accessor: gated_network::detect() is
      // not free (scans the LL block), so compute it once per instance and
      // share it across enable_sd_exact_mode() and setup_lazy_sd_projected()'s
      // HBS_SD_CUT wiring.
      const gated_network::Consensus&
      consensus()
      {
        if (!consensus_computed_)
          {
            consensus_ = gated_network::detect(model_, data_);
            consensus_computed_ = true;
          }
        return consensus_;
      }

      // Tightest certified upper bound on lambda_r, or -1 when NO source
      // certifies one.  Where this is >= 0 the lambda-OBBT LP (max lambda_r
      // over the dual-feasibility relaxation) is redundant and call sites
      // skip it -- per-row, never per-family (OBBT still runs where the rule
      // declined).  Two sources, BOTH needed: the oracle knows every
      // certified mechanism (including late registrants); the live column ub
      // is the accumulated min of every mechanism that COMMITTED.  CONTRACT:
      // the -1 sentinel stays tied to the ORACLE, not the column -- an
      // uncertified row carries ub = +inf, and returning that would make
      // callers skip their OBBT LP and take a vacuous McCormick box.
      // (redundancy measurements + guard rationale:
      //  docs/lambda_bound_tightening.md and lambda_bound_derivation.hpp)
      Real
      derived_lambda_ub(Index r) const
      {
        const double o = lambda_oracle_.ub((int) r);
        if (o < 0.0) return Real(-1);
        const Index col = first_dual_var_idx_ + r;
        if (col < 0 || col >= (Index) ::highs::bilevel::util::hgs_num_vars(model_))
          return Real(o);
        return std::min(Real(o), ::highs::bilevel::util::hgs_ub(model_, col));
      }

      // Would enable_sd_exact_mode() fire? Answers the gate chain WITHOUT
      // building anything, so derive_and_apply_lambda_bounds() can decide
      // whether the closed form is MANDATORY on this instance (sd_exact uses
      // M as the McCormick big-M with compl_pairs_ empty, so a looser M is
      // strictly worse and the discretionary flag must not suppress it).
      // Deliberately stops one gate short: it does not run
      // build_sd_row_spec() -- erring towards "mandatory" only applies a
      // valid bound.  (call-site rationale: docs/misc.md)
      bool
      sd_exact_gates_pass()
      {
        if (!sd_exact_static_gates_pass()) return false;
        // == select_reachability_provider(consensus())->certified(), and also
        // == select_capacity_provider(...)->certified() for any usable Z.
        return consensus().ok;
      }

      void
      derive_and_apply_lambda_bounds()
      {
        // DISCRETIONARY off-switch, with the MANDATORY override: where the
        // structural certificate chain fires there is no harm channel for a
        // tighter lambda bound, so the flag does not reach those instances.
        if (!::highs::bilevel::util::hbs_env_on("HBS_LAMBDA_DERIVED", true) &&
            !sd_exact_gates_pass())
          return;
        // The shared column marks: a column touched only by rows C1.b's
        // forced-row rule or C1.c's positive lambda pin FLIPPED to '=' keeps
        // an admissible non-negative dual, so it must NOT disqualify the
        // closed form's free-dual guard (mark 2, not 1).  One implementation,
        // shared with absorption_certified() and the C1.d audit
        // (LLPresolve::eq_row_column_marks) -- the whole point of item 2 of
        // the review was these predicates drifting apart.
        const std::vector<char>& col_eq_mark =
          ll_presolve_.eq_row_column_marks(data_);
        auto closed_form = std::make_shared<core::ClosedFormLambdaProvider>(
            data_, &col_eq_mark);
        lambda_oracle_.add(closed_form);
        const auto& res = closed_form->result();
        Count applied = 0;
        Real tightest = ::highs::bilevel::util::hgs_infinity();
        for (Index r = 0; r < (Index) res.bound.size(); ++r)
          {
            // Single entry point: the tightest bound ANY certified source
            // has for this row. Only the closed form is registered at this
            // point in build_model(); a structural provider registers later
            // (enable_sd_exact_mode) and reaches the same columns through
            // add_exact_sd_row's own oracle query.
            const double Mv = lambda_oracle_.ub((int) r);
            if (Mv < 0.0) continue;
            const Index col = first_dual_var_idx_ + r;
            if (::highs::bilevel::util::hgs_ub(model_, col) > Real(Mv))
              {
                ::highs::bilevel::util::hgs_ub(model_, col, Real(Mv));
                ++applied;
                tightest = std::min(tightest, Real(Mv));
              }
          }
        if (applied > 0) ::highs::bilevel::util::hgs_update(model_);
        lambda_derived_count_ = res.derived;
        // Kept for the C1.d absorption audit only (HBS_C1D_ABSORB_STATS):
        // this is the one PRE-C1.d lambda-ub source that is
        // representative-valid ("SOME optimal dual satisfies it") rather than
        // globally valid, so it is the only one whose room C1.d's dual shift
        // could in principle exhaust.  See report_c1d_absorption().
        // NB with the free-dual guard above in place this set is much smaller,
        // and on the current curated set the absorption gate never refuses.
        closed_form_bound_ = res.bound;
        if (res.derived > 0 || applied > 0 || res.declined_free_dual > 0)
          std::cout << "[lambda-derived] coupled rows " << res.coupled_rows
                    << ", singleton " << res.singleton_rows
                    << ", derived " << res.derived
                    << ", declined (free dual) " << res.declined_free_dual
                    << ", tightened " << (int) applied
                    << (applied > 0 ? " (smallest bound " + std::to_string(tightest) + ")" : "")
                    << "\n";
      }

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
      report_c1d_absorption()
      {
        const Real  inf  = ::highs::bilevel::util::hgs_infinity();
        const Index n_ll = data_.ll_num_primal_constraints;
        const Index n_pv = data_.num_primal_vars;
        const ::highs::bilevel::util::LLRowView view =
          ::highs::bilevel::util::build_ll_row_view(data_);

        // in_eq_row[j] = 1: some LL '=' row touches j and that row was '=' in
        // the INSTANCE (genuinely free dual).  = 2: only presolve-FLIPPED '='
        // rows touch j, which still admit their original lambda >= 0
        // representative, so the sign argument survives.
        // Same marks the applier (absorption_certified) and the closed form
        // decide on -- one implementation, so the audit cannot report a
        // different set from the one the code acted on.
        const std::vector<char>& in_eq_row =
          ll_presolve_.eq_row_column_marks(data_);

        Count pins = 0, wit_finite = 0, wit_cf = 0;
        Count hole_fixed = 0, hole_freedual = 0, soft_freedual = 0;
        Real  min_headroom = inf;   // min over risky pins of (M_r - lambda-free)
        for (Index j : data_.ll_var_with_ub_idxs)
          {
            if (!ll_presolve_.dominated_ub_pinned(j)) continue;
            ++pins;
            const Index r = ll_presolve_.dominated_ub_row(j);
            if (r < 0 || r >= n_ll) continue;
            const Real wub =
              ::highs::bilevel::util::hgs_ub(model_, first_dual_var_idx_ + r);
            if (!(wub < inf)) continue;      // no finite ub: unlimited room
            ++wit_finite;
            // A committed ub STRICTLY below the closed-form value came from a
            // globally valid source (dual zeroing / C3 FBBT), and a globally
            // valid bound cannot be broken by the shift.  Same predicate the
            // APPLIER decides on, so the report cannot drift from the code.
            if (!LLPresolve::witness_ub_representative_valid(closed_form_bound_,
                                                             r, wub))
              continue;
            ++wit_cf;
            min_headroom = std::min(min_headroom, wub);
            const Real lbj = data_.primal_vars.lb(j);
            const Real ubj = data_.primal_vars.ub(j);
            if (ubj - lbj <= Real(1e-9)) ++hole_fixed;
            if (j >= 0 && j < n_pv)
              {
                if (in_eq_row[j] == 1) ++hole_freedual;
                else if (in_eq_row[j] == 2) ++soft_freedual;
              }
          }

        // The closed form's OWN exposure to the same free-dual configuration,
        // independent of C1.d: a derived row whose follower column is touched
        // by a genuine '=' LL row has no sign argument for the forcing step.
        Count cf_rows = 0, cf_freedual = 0;
        for (Index r = 0; r < (Index) closed_form_bound_.size() && r < n_ll; ++r)
          {
            if (!(closed_form_bound_[r] >= 0.0)) continue;
            ++cf_rows;
            for (const auto& e : view.D[r])
              if (e.first >= 0 && e.first < n_pv && in_eq_row[e.first] == 1)
                { ++cf_freedual; break; }
          }
        std::cout << "[c1d-absorb] closed-form rows " << cf_rows
                  << ", of those on a genuine-'=' column " << cf_freedual
                  << "\n";

        std::cout << "[c1d-absorb] pins " << pins
                  << ", witness ub finite " << wit_finite
                  << ", of those closed-form-bound (representative-valid) "
                  << wit_cf;
        if (wit_cf > 0)
          std::cout << " [smallest M_r " << min_headroom << "]";
        std::cout << ", proof holes: lb==ub " << hole_fixed
                  << ", free-dual column " << hole_freedual
                  << " (flipped-only " << soft_freedual << ")\n";
        if (hole_fixed > 0 || hole_freedual > 0)
          std::cout << "[c1d-absorb] WARNING: C1.d pin on a representative-"
                       "valid witness bound outside the proof's guards\n";
      }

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
      // provider, and build_model(), which must know BEFORE apply_dominated
      // that a later dual-bound write may be only optimality-valid.
      // Non-positive / unset / unparseable => the experiment is off.
      static double
      capbound_experiment_Z()
      {
        const char* z = std::getenv("HBS_SD_CAPBOUND");
        return z ? std::atof(z) : -1.0;
      }

      void
      enable_sd_exact_mode()
      {
        if (!sd_exact_static_gates_pass()) return;
        // HBS_SD_CAPBOUND=<Z>: EXPERIMENT KNOB ONLY -- build the STATIC
        // McCormick rows with the capacity bound at a supplied incumbent Z
        // instead of the reachability bound (derivation:
        // dual_bound_provider.hpp).  Z MUST be a genuine upper bound on the
        // optimum -- an undershoot silently removes it.  Unset (default)
        // keeps the globally-valid reachability bound; the real tightening
        // is the lazy HighsSdCapBoundCuts path.
        // (measurements + why lazy beats eager: docs/sd_capacity_bound.md)
        const double capbound_Z = capbound_experiment_Z();
        std::shared_ptr<const ::highs::bilevel::core::DualBoundProvider>
          provider =
            capbound_Z > 0.0
              ? ::highs::bilevel::core::select_capacity_provider(consensus(),
                                                                 capbound_Z)
              : ::highs::bilevel::core::select_reachability_provider(consensus());
        if (!provider->certified()) return;
        // Register the structural source with the single oracle, so the
        // column bounds add_exact_sd_row commits are the min over BOTH
        // mechanisms rather than the structural one alone.
        lambda_oracle_.add(provider);
        if (capbound_Z > 0.0)
          std::cout << "[sd-capbound] capacity bound active at Z=" << capbound_Z
                    << "\n";
        const SdRowSpec spec = build_sd_row_spec(consensus());
        if (!spec.ok) return;  // spec cannot describe the whole lower level
        add_exact_sd_row(spec, *provider);
        publish_capbound_links(consensus());
        binarize_linking_vars();
        sd_exact_mode_ = true;
        std::cout << "[sd-exact] structural certificate fired: "
                  << data_.num_linking_variables
                  << " linking vars implied binary (binarized), "
                     "complementarity dropped\n";
      }

      // Publish the per-link data the LAZY capacity-bound separator needs
      // (HighsSdCapBoundCuts). The static McCormick rows keep the globally
      // valid reachability M; the separator re-derives the sharper
      // phi-aware bound whenever the incumbent improves and adds a stronger
      // row, which is what makes this work WITHOUT knowing an incumbent at
      // build time (the limitation of the eager HBS_SD_CAPBOUND knob).
      //
      // HBS_SD_CAPBOUND_LAZY=0 disables; default on (see below).
      void
      publish_capbound_links(const gated_network::Consensus& S)
      {
        // DEFAULT ON. The gate chain below (sd_exact_mode_, the gated-network
        // fingerprint, the zero-sum certificate, and the cu check) already
        // restricts this to instances where the bound is provably valid, so
        // flipping the default only affects instances it was designed for.
        // HBS_SD_CAPBOUND_LAZY=0 disables.
        if (!::highs::bilevel::util::hbs_env_on("HBS_SD_CAPBOUND_LAZY", true))
          return;

        // The bound is stated in the FOLLOWER value phi(y), but the separator
        // only sees the LEADER's MIP objective. Publishing the conversion is
        // only safe when it is a pure positive scaling:
        //   * leader objective = ratio * phi on the follower columns (the
        //     zero-sum certificate's proportionality constant), and
        //   * NO leader-variable objective terms (cu), since those add a
        //     y-dependent amount the separator cannot subtract without
        //     knowing the incumbent's leader part.
        // Refuse otherwise -- an overstated phi only weakens the bound, but
        // an understated one removes the optimum.
        const auto& zs = data_.zero_sum_interdiction_certificate();
        if (!zs.ok || !(zs.ratio > Real(0))) return;
        if (data_.cu.num_nonzeros() != 0)
          {
            std::cout << "[sd-capbound-lazy] declined: leader objective has "
                         "own (cu) terms, so the MIP objective is not a pure "
                         "multiple of phi\n";
            return;
          }

        const std::vector<double> reach =
          gated_network::reachability_bounds(S);
        const Index n_ll = data_.ll_num_primal_constraints;

        std::vector<HighsLp::HighsSdCapBoundLink> links;
        for (std::size_t v = 0; v < S.node_cap_row.size(); ++v)
          {
            const Index r = S.node_cap_row[v];
            if (r < 0 || r >= n_ll) continue;
            const SdExactLink& lk = sd_exact_links_by_row_[r];
            if (lk.u_col < 0 || lk.x_col < 0) continue;

            int outdeg = 0;
            for (const auto& nb : S.adj[v])
              {
                const int w = nb.first;
                const gated_network::Consensus::Edge& ed = S.edges[nb.second];
                const bool arc_into_w = (w == ed.u) ? ed.into_u : ed.into_v;
                if (arc_into_w) ++outdeg;
              }

            HighsLp::HighsSdCapBoundLink out;
            out.u_col  = HighsInt(lk.u_col);
            out.h_col  = HighsInt(first_dual_var_idx_ + r);
            out.y_col  = HighsInt(lk.x_col);
            // The M ACTUALLY installed in the static row, which under the
            // eager HBS_SD_CAPBOUND knob is already tighter than reach[v].
            // Publishing reach[v] would let the separator emit a row weaker
            // than the model already has.
            out.m_installed = (lk.M > Real(0)) ? double(lk.M) : reach[v];
            out.outdeg  = double(outdeg);
            out.node_w  = (v < S.node_w.size()) ? S.node_w[v] : 1.0;
            links.push_back(out);
          }
        if (links.empty()) return;

        // through the setter (like setSdTemplate/setBilevelPrepTime), not a
        // const_cast mutation of getLp()'s reference
        HighsLp::HighsSdCapBoundData capbound;
        capbound.links  = links;
        capbound.lambda = (S.budget > 0) ? double(S.budget) : 1.0;
        capbound.obj_ratio = double(zs.ratio);
        capbound.published_num_col =
          HighsInt(::highs::bilevel::util::hgs_num_vars(model_));
        model_.setSdCapBound(capbound);
        std::cout << "[sd-capbound-lazy] published " << links.size()
                  << " links (Lambda=" << capbound.lambda << ")\n";
      }

      // Max-lambda OBBT LPs avoided because a closed-form bound already
      // covered the row, and how many rows carry such a bound.
      Count lambda_obbt_skipped() const { return lambda_obbt_skipped_; }
      Count lambda_derived_count() const { return lambda_derived_count_; }

      // Whether HBS_SD_EXACT fired for this instance.
      bool sd_exact_mode() const { return sd_exact_mode_; }

      // Certificate that binarizing the linking leader vars is sound
      // (HBS_SD_EXACT gates on this; the structure report reuses it as its
      // budget_polytope_integral input). The implied-binary theorem needs
      // the leader polytope PROJECTED TO THE LINKING VARS to be INTEGRAL;
      // the class certified here is box + a laminar family of
      // unit-coefficient cardinality rows with integral rhs (nested budgets
      // included), totally unimodular, hence integral vertices.  Checks
      // every leg of that claim: coverage, exact [0,1] boxes, the
      // laminar/unit/integral-rhs shape of every UL row touching a linking
      // var, and Phi integral with Phi <= n.  PURELY STRUCTURAL, by design:
      // declared variable types in data_ are never consulted.
      // Each guard has a concrete counterexample: see
      // check/bilevel/TestSdCertRefusal.cpp and docs/sd_capacity_bound.md.
      bool
      leader_binarization_certified()
      {
        const auto& S = consensus();
        if (!S.ok) return false;
        const Real eps = Real(1e-9);

        // Coverage: the certificate must speak for every column
        // binarize_linking_vars() will touch. A linking var that is no
        // node's cap partner (a_v + y <= 1 against an a_v in [0,1]) is
        // invisible to the fingerprint, so nothing proves it binary at
        // the vertex -- refuse rather than binarize it uncertified.
        // (With full coverage, find_leader_budget_row's `want` below is
        // exactly the linking set, so the Phi row prices ALL of them.)
        std::set<Index> cap_partners;
        for (std::size_t v = 0; v < S.node_y.size(); ++v)
          if (S.node_cap_row[v] >= 0 && S.node_y[v] >= 0)
            cap_partners.insert(Index(S.node_y[v]));
        std::set<Index> linking(data_.linking_vars_idxs.begin(),
                                data_.linking_vars_idxs.end());
        for (Index y : linking)
          if (!cap_partners.count(y)) return false;

        // Exact [0,1] boxes. detect()'s cap-partner check only requires
        // the box to sit INSIDE [-eps, 1+eps] (that is all the strategy-
        // cut shield argument needs), so a linking var with box [0.4, 1]
        // reaches here -- and nothing about such a var is implied binary;
        // binarizing it manufactures bounds like [1, 0.4] and a false
        // "Infeasible". The vertex argument needs lb == 0 and ub == 1
        // exactly. Read from model_, the snapshot detect() fingerprinted.
        for (Index y : linking)
          {
            if (std::abs(::highs::bilevel::util::hgs_lb(model_, y)) > eps)
              return false;
            if (std::abs(::highs::bilevel::util::hgs_ub(model_, y) - Real(1)) > eps)
              return false;
          }

        // Leader-polytope integrality over the WHOLE UL block on the
        // linking vars (TU by the laminar-family argument; with integral
        // rhs the vertices are integral): every UL row touching a linking
        // var must
        //   * carry ONLY linking vars,
        //   * have unit-magnitude, uniform-sign coefficients,
        //   * have an integral rhs,
        // and the row supports must form a LAMINAR family (pairwise nested
        // or disjoint; conservative, never wrong).  Coefficient and rhs
        // checks are EXACT (==), not eps-tolerant, on purpose -- data_.A/a
        // come straight from the MPS parse; an eps window is unsound in
        // aggregate.  The [0,1] box check above keeps its eps.
        // (full essay + counterexamples: docs/sd_capacity_bound.md)
        {
          std::map<Index, std::set<Index>> support;
          std::map<Index, Real> row_sign;
          for (Count p = 0; p < data_.A.num_nonzeros(); ++p)
            if (data_.A.value(p) != Real(0) && linking.count(data_.A.col(p)))
              support[data_.A.row(p)];  // mark as touching
          for (Count p = 0; p < data_.A.num_nonzeros(); ++p)
            {
              const Real v = data_.A.value(p);
              if (v == Real(0)) continue;
              auto it = support.find(data_.A.row(p));
              if (it == support.end()) continue;
              // only linking vars, unit magnitude (exact), uniform sign
              if (!linking.count(data_.A.col(p))) return false;
              if (std::abs(v) != Real(1)) return false;
              Real& s = row_sign[it->first];
              if (s == Real(0)) s = (v > Real(0)) ? Real(1) : Real(-1);
              else if (s * v < Real(0)) return false;
              it->second.insert(data_.A.col(p));
            }
            // no follower vars in a touching row (B is UL x follower; the
            // zero-sum certificate checks B empty globally, but this
            // certificate must stand on its own for report_structure)
          for (Count p = 0; p < data_.B.num_nonzeros(); ++p)
            if (data_.B.value(p) != Real(0) && support.count(data_.B.row(p)))
              return false;
          // exactly integral rhs per touching row (missing sparse entry = 0)
          std::map<Index, Real> rhs;
          for (Count p = 0; p < data_.a.num_nonzeros(); ++p)
            rhs[data_.a.index(p)] = data_.a.value(p);
          for (const auto& kv : support)
            {
              const auto it = rhs.find(kv.first);
              const Real b = (it == rhs.end()) ? Real(0) : it->second;
              if (b != std::round(b)) return false;
            }
          // laminar supports: pairwise disjoint or nested
          for (auto i = support.begin(); i != support.end(); ++i)
            for (auto j = std::next(i); j != support.end(); ++j)
              {
                const std::set<Index>& a = i->second;
                const std::set<Index>& b = j->second;
                const std::set<Index>& small = a.size() <= b.size() ? a : b;
                const std::set<Index>& big   = a.size() <= b.size() ? b : a;
                Count inside = 0;
                for (Index c : small) inside += Count(big.count(c));
                if (inside != 0 && inside != Count(small.size()))
                  return false;
              }
        }

        // Phi guards: Phi is the LEADER's own cardinality budget (sum y <=
        // Phi, a UL row) via find_leader_budget_row -- NOT Consensus::budget,
        // which is the FOLLOWER's resource budget (Lambda); the two are
        // unrelated.  Phi must be INTEGRAL ({0<=y<=1, sum y <= 0.5} has
        // vertices like (0.5,0,0)) and Phi <= n (vertex-certifying).
        const double Phi = gated_network::find_leader_budget_row(data_, S);
        if (Phi < 0.0) return false;
        if (Phi != std::round(Phi)) return false;
        return Phi <= data_.num_linking_variables;
      }

      // Re-declare the linking leader columns (only) as binary. Called by
      // enable_sd_exact_mode(), which requires a binary leader for its
      // dropped-complementarity soundness argument -- see
      // add_exact_sd_row()'s docs.
      void
      binarize_linking_vars()
      {
        // batched: the per-column setter is O(num_col) inside HiGHS, and
        // linking_vars_idxs scales with the leader block
        ::highs::bilevel::util::hgs_vtype_set(
            model_, data_.linking_vars_idxs,
            ::highs::bilevel::util::hgs_binary());
      }

      // ---------------------------------------------------------------------
      // Family-agnostic description of an exact-SD row: what varies between
      // structural families is DATA (which rows get a McCormick term, what
      // direct dual coefficient each row contributes, whether a follower-
      // side budget term exists, which follower vars to sum), not the row-
      // building MATH itself -- add_exact_sd_row() below is the single
      // shared builder; a build_sd_row_spec() overload turns a family's
      // Consensus into this common shape. gated-network is currently the
      // only such family, so the direct_coeff and linking_var < 0 paths are
      // presently unexercised; they are kept because they cost two lines in
      // the builder and make it total over any spec a future family emits.
      //   - follower_cols/follower_weights: sum_v w_v*a_v, one entry per
      //     DISTINCT follower var that appears in at least one linked row
      //     (weight = its LL objective coefficient).
      //   - rows: one entry per LL row contributing a dual term. direct_coeff
      //     is the coefficient on h_row that does NOT need McCormick (0 for
      //     gated-network's cap rows, since K=1 makes it vanish).
      //     linking_var is the leader column whose McCormick term ALSO
      //     contributes h_row's (1-x)-shaped part, or -1 if the row has no
      //     leader var at all -- direct_coeff-only in that case.
      //   - budget_row: LL row index of a follower-side cardinality budget
      //     (gated-network's Lambda), or -1 if the family has none.
      // ---------------------------------------------------------------------
      struct SdRowSpec
      {
        IndexVector follower_cols;
        RealVector  follower_weights;
        struct LinkedRow { Index row; Real direct_coeff; Index linking_var; };
        std::vector<LinkedRow> rows;
        Index budget_row = -1;
        // False when the spec cannot describe the whole lower level (see
        // build_sd_row_spec()'s completeness check). Callers must NOT build
        // a row from an ok == false spec.
        bool ok = true;
      };

      SdRowSpec
      build_sd_row_spec(const gated_network::Consensus& S)
      {
        SdRowSpec spec;
        const Real eps = Real(1e-9);
        spec.budget_row = S.budget_row;
        // EVERY node contributes w_v*a_v to the primal side, including one
        // with no cap row. The dual side carries a term per CAP row, so
        // dropping an uncapped node's weight from the primal sum alone would
        // make the row demand more than duality gives -- at the true follower
        // optimum sum_{capped} w*a is strictly below the full dual objective,
        // so the row would cut off the bilevel optimum. Only capped nodes
        // additionally get a dual/McCormick term.
        for (Index v = 0; v < (Index) S.node_col.size(); ++v)
          {
            spec.follower_cols.push_back(S.node_col[v]);
            spec.follower_weights.push_back(S.node_w[v]);
            const int r = S.node_cap_row[v];
            if (r >= 0) spec.rows.push_back({Index(r), Real(0), S.node_y[v]});
          }

        // Completeness -- the same requirement conflict_graph::detect()
        // enforces, checked here because gated_network::detect() accepts
        // instances with LL rows it never classified ("unrelated LL row:
        // harmless"). For the row to characterise follower optimality, the
        // primal side must cover every objective-carrying follower column,
        // and every LL row left out of the dual side must contribute
        // identically zero -- rhs 0 AND no leader coupling, which is exactly
        // what the edge rows are. Anything else and the row silently stops
        // enforcing optimality, with complementarity dropped and nothing
        // else to fall back on.
        {
          std::vector<Real> dl(data_.num_primal_vars, Real(0));
          for (Count p = 0; p < data_.dl.num_nonzeros(); ++p)
            if (data_.dl.index(p) < data_.num_primal_vars)
              dl[data_.dl.index(p)] = data_.dl.value(p);
          std::vector<char> covered(data_.num_primal_vars, 0);
          for (Index c : spec.follower_cols) covered[c] = 1;
          for (Index c = 0; c < data_.num_primal_vars; ++c)
            if (std::abs(dl[c]) > eps && !covered[c]) { spec.ok = false; return spec; }

          const Index ul_row = data_.ul_num_primal_constraints;
          const Index n_ll   = data_.ll_num_primal_constraints;
          std::vector<char> accounted(n_ll, 0);
          if (spec.budget_row >= 0) accounted[spec.budget_row] = 1;
          for (const auto& rt : spec.rows) accounted[rt.row] = 1;
          std::vector<Real> rhs(n_ll, Real(0));
          for (Count p = 0; p < data_.b.num_nonzeros(); ++p)
            {
              const Index pos = data_.b.index(p) - ul_row;
              if (pos >= 0 && pos < n_ll) rhs[pos] = data_.b.value(p);
            }
          std::vector<char> has_C(n_ll, 0);
          for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
            {
              const Index pos = data_.C.row(p) - ul_row;
              if (pos >= 0 && pos < n_ll) has_C[pos] = 1;
            }
          for (Index r = 0; r < n_ll; ++r)
            if (!accounted[r] && (std::abs(rhs[r]) > eps || has_C[r]))
              { spec.ok = false; return spec; }
        }
        return spec;
      }

      // ---------------------------------------------------------------------
      // HBS_SD_EXACT: add the exact strong-duality row as a persistent model
      // row (not fed to the lazy separator, unlike HBS_SD_CUT). Adds only:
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
      add_exact_sd_row(const SdRowSpec& spec, const core::DualBoundProvider& provider)
      {
        IndexVector sd_idx;
        RealVector sd_val;
        sd_exact_links_by_row_.assign(data_.ll_num_primal_constraints, SdExactLink{});

        if (spec.budget_row >= 0)
          {
            const Index ul_row = data_.ul_num_primal_constraints;
            Real Lambda = Real(0);
            for (int k = 0; k < data_.b.num_nonzeros(); ++k)
              if (data_.b.index(k) == ul_row + spec.budget_row) { Lambda = data_.b.value(k); break; }
            sd_idx.push_back(first_dual_var_idx_ + spec.budget_row);
            sd_val.push_back(-Lambda);
          }

        // Coefficient on each a_v is its LL objective weight, not a
        // hardcoded 1: phi(x) = sum_v w_v*a_v BY DEFINITION (the follower
        // maximizes that weighted sum).
        for (std::size_t i = 0; i < spec.follower_cols.size(); ++i)
          {
            sd_idx.push_back(spec.follower_cols[i]);
            sd_val.push_back(spec.follower_weights[i]);
          }

        for (const auto& rt : spec.rows)
          {
            const Index h_col = first_dual_var_idx_ + rt.row;
            // Direct coefficient on h_r that needs no McCormick (0 for
            // gated-network's K=1 cap rows -- see build_sd_row_spec()).
            if (rt.direct_coeff != Real(0))
              {
                sd_idx.push_back(h_col);
                sd_val.push_back(-rt.direct_coeff);
              }
            if (rt.linking_var < 0) continue;  // no leader var: direct term only

            const double Mv = provider.M(rt.row);
            if (Mv < 0.0) continue;  // no certified bound for this row

            // h_r <= M (load-bearing dual bound, see docs above). TIGHTEN
            // ONLY: ll_presolve's dual-side zeroing and lambda_fbbt_commit
            // may already have committed a smaller ub on this column, and
            // overwriting would silently discard a proven bound.
            //
            // The COLUMN bound comes from the oracle (min over every
            // certified source -- structural and closed form); the McCORMICK
            // COEFFICIENT above stays this provider's own M_r. They are not
            // interchangeable: the envelope's exactness argument is stated
            // for the M it was built with, so swapping in a different number
            // there would change the row, not just a bound. A tighter column
            // bound only shrinks the domain the envelope must be exact over,
            // which is always safe.
            const double Mcol = [&] {
              const double o = lambda_oracle_.ub((int) rt.row);
              return (o >= 0.0 && o < Mv) ? o : Mv;
            }();
            if (::highs::bilevel::util::hgs_ub(model_, h_col) > Real(Mcol))
              ::highs::bilevel::util::hgs_ub(model_, h_col, Real(Mcol));

            // u_r column
            ::highs::bilevel::util::hgs_add_var(
                model_, 0.0, ::highs::bilevel::util::hgs_infinity(), 0.0,
                ::highs::bilevel::util::hgs_continuous(), "u_sd_" + std::to_string(rt.row));
            const Index u_col = ::highs::bilevel::util::hgs_num_vars(model_) - 1;
            sd_exact_links_by_row_[rt.row] = SdExactLink{u_col, Real(Mv), rt.linking_var};

            // McCormick: u_r - h_r + M_r*x_r >= 0
            {
              IndexVector idx = {u_col, h_col, rt.linking_var};
              RealVector val = {Real(1), Real(-1), Real(Mv)};
              ::highs::bilevel::util::hgs_add_constr(
                  model_, 3, idx, val, ::highs::bilevel::util::hgs_greater_equal(),
                  Real(0), "mccormick_sd_" + std::to_string(rt.row));
            }

            sd_idx.push_back(u_col);
            sd_val.push_back(Real(-1));
          }

        // bound-dual terms: + sum lb_k*lambda_lb_k - sum ub_k*lambda_ub_k.
        // Load-bearing, not cosmetic: omitting them lets the LP satisfy
        // stationarity "for free" through an untaxed slack, making the floor
        // too weak to certify anything (see check/bilevel/TestSdBound.cpp).
        const Index n_ll = data_.ll_num_primal_constraints;
        for (Index k = 0; k < data_.ll_num_var_with_lb; ++k)
          {
            const Real lbv = data_.primal_vars.lb(data_.ll_var_with_lb_idxs[k]);
            if (lbv == Real(0)) continue;
            sd_idx.push_back(first_dual_var_idx_ + n_ll + k);
            sd_val.push_back(lbv);
          }
        for (Index k = 0; k < data_.ll_num_var_with_ub; ++k)
          {
            const Real ubv = data_.primal_vars.ub(data_.ll_var_with_ub_idxs[k]);
            if (ubv == Real(0)) continue;
            sd_idx.push_back(first_dual_var_idx_ + n_ll + data_.ll_num_var_with_lb + k);
            sd_val.push_back(-ubv);
          }

        ::highs::bilevel::util::hgs_add_constr(
            model_, (int) sd_idx.size(), sd_idx, sd_val,
            ::highs::bilevel::util::hgs_greater_equal(), Real(0), "sd_exact_row");
      }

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
      add_complementarity_pairs()
      {
        // HBS_SD_EXACT fired (enable_sd_exact_mode()): the exact SD row +
        // binary leader already certify follower optimality at every binary
        // leaf (see add_exact_sd_row()'s docs) -- complementarity would be
        // redundant, and merely REGISTERING pairs (even if never branched
        // on) suppresses generic MIP cut separators
        // (HighsSeparation.cpp's complementarityPresent() gate) and most
        // primal heuristics (HighsPrimalHeuristics.cpp's early-outs), so
        // skip entirely rather than register-but-deprioritize.
        // compl_pairs_/compl_row_pairs_ stay empty (assemble_kkt_solution
        // guards on sd_exact_mode_ for exactly this reason).
        if (sd_exact_mode_) return;

        // ---- LL primal constraints: row-based complementarity, no slack -----
        for (Index pos = 0; pos < data_.ll_num_primal_constraints; ++pos)
          {
            Index cstr_idx = data_.ul_num_primal_constraints + pos;
            if (::highs::bilevel::util::hgs_constr_sense(model_, cstr_idx) != ::highs::bilevel::util::hgs_equal())
              {
                Index dual_var_idx = first_dual_var_idx_ + pos;
                compl_row_pairs_.push_back({cstr_idx, dual_var_idx});
              }
          }

        // Variable-bound complementarities sit directly on y's column as
        // bound-aware pairs -- the core measures the residual from y's own
        // model bound (lower or upper), so no slack column and no defining
        // row is ever materialized.  (history + size impact: docs/misc.md)

        // ---- variable lower bounds -------------------------------------------
        // y_j at its lower bound  perp  lambda_lb_j >= 0.  lb == 0 is the
        // historic Tier-1 drop-in; a nonzero lb rides the same shape with
        // reference bound lb_j.
        Count pos = 0;
        for (Index var_idx : data_.ll_var_with_lb_idxs)
          {
            Index dual_var_idx = first_dual_var_idx_
              + data_.ll_num_primal_constraints
              + pos;
            Real lb = ::highs::bilevel::util::hgs_lb(model_, var_idx);

            compl_pairs_.push_back({var_idx, dual_var_idx});
            compl_kind_.push_back(ComplKind::VAR_LB);
            compl_at_upper_.push_back(0);
            compl_bound_val_.push_back(lb);
            ++pos;
          }

        // ---- variable upper bounds -------------------------------------------
        // y_j at its UPPER bound  perp  lambda_ub_j >= 0 -- the mirror of
        // the lb case, expressible by the core's at_upper pair side.
        pos = 0;
        for (Index var_idx : data_.ll_var_with_ub_idxs)
          {
            Index dual_var_idx = first_dual_var_idx_
              + data_.ll_num_primal_constraints
              + data_.ll_num_var_with_lb
              + pos;
            compl_pairs_.push_back({var_idx, dual_var_idx});
            compl_kind_.push_back(ComplKind::VAR_UB);
            compl_at_upper_.push_back(1);
            compl_bound_val_.push_back(
                ::highs::bilevel::util::hgs_ub(model_, var_idx));
            ++pos;
          }

        ::highs::bilevel::util::hgs_update(model_);

        // Register column- and row-based complementarity pairs with HiGHS.
        // Skip trivially satisfied pairs: dual side fixed at 0, or primal
        // side whose RESIDUAL RANGE from its reference bound is empty --
        // for a slack that is the historic ub <= eps test (bound 0), for a
        // direct bound pair it is the far model bound sitting on the
        // reference bound (which also covers ll_presolve's duality fixings,
        // whose bound pinning lands in the model via hpr).  Belt and
        // braces: also consult fixed_at_lb/fixed_at_ub directly.
        const Real eps_fixed = 1e-8;
        for (Count k = 0; k < (Count)compl_pairs_.size(); ++k)
          {
            const auto& p = compl_pairs_[k];
            if (::highs::bilevel::util::hgs_ub(model_, p.second) <= eps_fixed)
              continue;  // dual side fixed at 0
            const bool up = compl_at_upper_[k] != 0;
            const Real bv = compl_bound_val_[k];
            const Real resid_range =
                up ? bv - ::highs::bilevel::util::hgs_lb(model_, p.first)
                   : ::highs::bilevel::util::hgs_ub(model_, p.first) - bv;
            if (resid_range <= eps_fixed) continue;  // primal side pinned
            if (compl_kind_[k] == ComplKind::VAR_UB &&
                ll_presolve_.fixed_at_ub(p.first))
              continue;
            if (compl_kind_[k] == ComplKind::VAR_LB &&
                ll_presolve_.fixed_at_lb(p.first))
              continue;
            ::highs::bilevel::util::hgs_add_compl_pair(model_, p.first,
                                                       p.second, up);
          }
        for (const auto& p : compl_row_pairs_)
          if (::highs::bilevel::util::hgs_ub(model_, p.second) > eps_fixed)
            ::highs::bilevel::util::hgs_add_compl_row_pair(model_, p.first, p.second);

        // Diagnostic breakdown, gated behind an env var.
        if (::highs::bilevel::util::hbs_env_on("HBS_COMPL_BREAKDOWN", false))
          {
            Count n_lb = 0, n_ub = 0;
            for (Count k = 0; k < (Count)compl_pairs_.size(); ++k)
              {
                if (compl_kind_[k] == ComplKind::VAR_UB) ++n_ub;
                else ++n_lb;
              }
            std::cout << "\n[compl-breakdown] total pairs: "
                      << (compl_pairs_.size() + compl_row_pairs_.size()) << "\n"
                      << "  constraint (row-based): " << compl_row_pairs_.size() << "\n"
                      << "  var lower-bnd: " << n_lb << "\n"
                      << "  var upper-bnd: " << n_ub << "\n\n";
          }
      }

      // Run HiGHS native MIP B&B (complementarity branching inside HiGHS).
      // branching_rule: 0 = max-product (default), 1 = pseudocost,
      // 2 = probe strong-branching scores (needs LP-backed probing).
      MIPSolverExitCode
      run_mip(Real time_limit, int branching_rule = 0,
              bool complementarity_root_cuts = false,
              bool complementarity_node_cuts = true,
              bool complementarity_cuts = true)
      {
        ::highs::bilevel::util::hgs_param(model_, util::SolverRealParam::TIME_LIMIT, time_limit, false);
        // Parallelism (-j sets the thread count; N>1 needed for both):
        //  - background side-probe: on by default for -j N (opt out with
        //    HIGHS_COMPL_PROBE_BACKGROUND=0) -- runs the complementarity probe
        //    concurrently with the tree instead of the serial root probe
        //    blocking the root ~5s,
        //  - parallel MIP tree search: -j N + HBS_HIGHS_OPTS="parallel=on"
        //    (measured negative on <=4 cores: node inflation, net slower).
        // The tree search is NOT auto-enabled by -j because it currently hurts.
        ::highs::bilevel::util::hgs_set_int_option(model_, "mip_complementarity_branching_rule",
                             branching_rule);
        ::highs::bilevel::util::hgs_set_bool_option(model_, "mip_complementarity_root_cuts",
                              complementarity_root_cuts);
        ::highs::bilevel::util::hgs_set_bool_option(model_, "mip_complementarity_node_cuts",
                              complementarity_node_cuts);
        ::highs::bilevel::util::hgs_set_bool_option(model_, "mip_complementarity_cuts",
                              complementarity_cuts);
        if (const char* p = std::getenv("HBS_PRESOLVE"))
          ::highs::bilevel::util::hgs_set_string_option(model_, "presolve", std::string(p));
        // NOTE: nothing forces presolve or restarts off. Every published
        // piece of side-data (sd_capbound, bilevel_.product,
        // bilevel_.sd_template) is remapped through the postsolve map each
        // presolve round; consumers refuse on a published_num_col mismatch.
        // CONTRACT: any NEW publisher must arrive with its own remap and
        // stamp -- see highs/bilevel/docs/presolve_raw_index_contract.md.
        // Diagnostic: enable HiGHS analysis clocks (bitmask, see
        // HighsAnalysisLevel; 128 = MIP time, 8 = solver time, 32 = NLA time).
        if (const char* a = std::getenv("HBS_MIP_TIMING"))
          ::highs::bilevel::util::hgs_set_int_option(model_, "highs_analysis_level",
                               128 | std::atoi(a));
        // Experiment hook: HBS_HIGHS_OPTS="opt=value,opt=value" sets
        // arbitrary HiGHS options (values parsed per option type).
        if (const char* o = std::getenv("HBS_HIGHS_OPTS"))
          {
            std::string s(o);
            for (std::size_t pos = 0; pos < s.size();)
              {
                std::size_t comma = s.find(',', pos);
                if (comma == std::string::npos) comma = s.size();
                std::string kv = s.substr(pos, comma - pos);
                std::size_t eq = kv.find('=');
                if (eq != std::string::npos)
                  ::highs::bilevel::util::hgs_set_string_option(model_, kv.substr(0, eq),
                                          kv.substr(eq + 1));
                pos = comma + 1;
              }
            // Nothing is re-asserted after this hook: every publisher is
            // remapped (see presolve_raw_index_contract.md), so the
            // experiment hook is free to set whatever it likes.
          }
        // Diagnostic oracle: load a reference solution (first NumVars values of
        // a correct solve) as a MIP start.  If HiGHS accepts it, the optimum is
        // feasible and only unreachable by branching; if rejected, a check
        // discards it.
        if (const char* fp = std::getenv("HBS_LOAD_SOL"))
          {
            std::ifstream in(fp);
            RealVector vals;
            Real v;
            while (in >> v) vals.push_back(v);
            Dimension n = ::highs::bilevel::util::hgs_num_vars(model_);
            if ((Dimension)vals.size() >= n)
              {
                vals.resize(n);
                mip_start_ = vals;
                std::cout << "[load-sol] MIP start with " << n << " values\n";
              }
          }
        if (const char* wp = std::getenv("HBS_WRITE_MODEL"))
          {
            ::highs::bilevel::util::hgs_write(model_, wp);
            std::cout << "[write-model] KKT model written to " << wp << "\n";
          }
        // Companion dump for offline cut prototyping: the registered
        // complementarity pairs in the written model's index space, using
        // the same fixed-side filter as the registration above.
        // Lines: "C <col_s> <col_lambda>" and "R <row> <col_lambda>".
        if (const char* pp = std::getenv("HBS_WRITE_PAIRS"))
          {
            std::ofstream out(pp);
            const Real eps_fixed = 1e-8;
            // "C <col_s> <col_l>" keeps the historic zero-side meaning; a
            // bound-aware pair emits "CL <y> <col_l> <lb>" / "CU <y> <col_l>
            // <ub>" instead, so offline consumers can reconstruct the
            // residual (the first column of a plain C line is NOT one for
            // these pairs).  The skip guard mirrors the registration guard.
            for (Count k = 0; k < (Count)compl_pairs_.size(); ++k)
              {
                const auto& p = compl_pairs_[k];
                if (::highs::bilevel::util::hgs_ub(model_, p.second) <=
                    eps_fixed)
                  continue;
                const bool up = compl_at_upper_[k] != 0;
                const Real bv = compl_bound_val_[k];
                const Real resid_range =
                    up ? bv - ::highs::bilevel::util::hgs_lb(model_, p.first)
                       : ::highs::bilevel::util::hgs_ub(model_, p.first) - bv;
                if (resid_range <= eps_fixed) continue;
                if (!up && bv == Real(0))
                  out << "C " << p.first << " " << p.second << "\n";
                else
                  out << (up ? "CU " : "CL ") << p.first << " " << p.second
                      << " " << bv << "\n";
              }
            for (const auto& p : compl_row_pairs_)
              if (::highs::bilevel::util::hgs_ub(model_, p.second) > eps_fixed)
                out << "R " << p.first << " " << p.second << "\n";
            std::cout << "[write-pairs] pairs written to " << pp << "\n";
          }
        ::highs::bilevel::util::hgs_optimize(model_, mip_start_);
        // Append the heuristics fire-count section to the solving report just
        // emitted by the HiGHS solve above.
        print_heuristics_summary();
        // Diagnostic: dump the full KKT-space solution (all columns) so it
        // can serve as a reference point for cut-validity checks
        // (HIGHS_COMPL_CUT_CHECK_SOL in HighsComplementarityCuts).
        if (const char* sp = std::getenv("HBS_WRITE_SOL"))
          {
            std::ofstream out(sp);
            // Full precision: default 6 digits leaves ~1e-5 residuals
            // that get the solution rejected when re-loaded as a MIP
            // start.
            out.precision(17);
            for (Index i = 0; i < ::highs::bilevel::util::hgs_num_vars(model_); ++i)
              out << ::highs::bilevel::util::hgs_x(model_, i) << "\n";
            std::cout << "[write-sol] solution written to " << sp << "\n";
          }
        return ::highs::bilevel::util::hgs_status(model_);
      }

      Real         mip_obj_val()    const { return ::highs::bilevel::util::hgs_obj_val(model_); }
      Real         mip_dual_bound() const { return ::highs::bilevel::util::hgs_mip_dual_bound(model_); }
      int64_t      mip_node_count() const { return ::highs::bilevel::util::hgs_mip_node_count(model_); }

      Real construction_time() const { return Real(construction_time_); }

      // Re-base the heuristic wall budgets on the REDUCED B&B budget (-t
      // minus preparation).  padm_opts_.bnb_time_limit is captured at
      // setup_root_heuristics time -- before prep_total exists -- and every
      // heuristic cap of the form bnb_time_limit - running_time measures
      // against the HiGHS MIP timer, which only starts after prep; left
      // unadjusted, a prep-heavy run lets a root-callback heuristic
      // overshoot the -t contract by up to its own cap (review finding).
      // Call right before run_mip, alongside publish_prep_time.
      void set_heuristic_time_budget(Real bnb_budget)
      {
        padm_opts_.bnb_time_limit = bnb_budget;
      }

      // Publish the preparation wall time (total + named phases) onto the
      // B&B model so HighsMipSolver::cleanupSolve folds it into the solving
      // report's Timing block.  Call once, right before run_mip.
      void
      publish_prep_time(Real total,
                        std::vector<std::pair<std::string, Real>> phases)
      {
        HighsLp::HighsBilevelAnnotations::HighsBilevelPrepTime prep;
        prep.total = double(total);
        prep.phases.reserve(phases.size());
        for (auto& p : phases)
          prep.phases.emplace_back(std::move(p.first), double(p.second));
        model_.setBilevelPrepTime(prep);
      }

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
      add_strategy_value_root_cuts(Real bnb_time_limit, Count threads)
      {
        Highs kel; ::highs::bilevel::util::hgs_init(kel);
        ::highs::bilevel::util::hgs_param(kel, util::SolverIntParam::NUM_THREADS, IntValue(threads),
                  false);
        ::highs::bilevel::util::hgs_param(kel, util::SolverIntParam::OUTPUT_FLAG, IntValue(0), false);
        // rows are appended between solves: keep the basis warm
        ::highs::bilevel::util::hgs_param(kel, util::SolverIntParam::PRESOLVE, IntValue(0), false);
        ModelBuilder::hpr(kel, data_);
        // batched: the per-column setter is O(num_col) inside HiGHS
        ::highs::bilevel::util::hgs_vtype_range(
            kel, Index(0), data_.num_primal_vars - 1,
            ::highs::bilevel::util::hgs_continuous());
        ::highs::bilevel::util::hgs_update(kel);
        const Real time_cap =
          std::min(Real(30), std::max(Real(5), Real(0.1) * bnb_time_limit));
        return strategy_cuts::add_root_cuts(model_, kel, data_, time_cap);
      }

      // ---------------------------------------------------------------------
      // PADM root heuristic
      //
      // Registered as a HiGHS user-solution callback: at the end of root-node
      // evaluation the fork publishes the root LP point (postsolved to the
      // original KKT space), PADM is warm-started from its dual block, and a
      // bilevel feasible PADM point is handed back as the first incumbent.
      // The PADM 1st model is exactly the KKT primal block (x, y) and its
      // 2nd model is exactly the dual block (row duals, lb duals, ub duals),
      // so both directions of the mapping are direct copies.
      // ---------------------------------------------------------------------

      struct PadmRootOptions
      {
        int   mode            = 1;        //< 0=off, 1=first feasible, 2=partial minimum, 3=objective-cut rounds
        Real  initial_penalty = Real(0);  //< 0 => scale-aware default
        Real  time_limit      = Real(0);  //< seconds; 0 => 10% of the B&B time limit
        Count max_iteration   = Count(200);
        Real  bnb_time_limit  = Real(3600);
        Count threads         = Count(1);
        bool  verbose         = false;
        bool  ipm_init        = false;    //< barrier for each model's first solve
        bool  seed_primal     = false;    //< seed root (x,y), open with the 2nd problem
        int   node_freq       = 0;        //< re-run PADM every K-th open node (0 = root only)
        int   node_min_depth  = 0;        //< nodes shallower than this neither fire nor count
      };

      // Root-heuristic manager setup: registers the single user-solution
      // callback under which every root heuristic (PADM portfolio, greedy
      // follower-response, LP-point rounding) runs as an isolated peer; the
      // manager collects their candidates and injects the best one.
      void
      setup_root_heuristics(const PadmRootOptions& opts)
      {
        // Greedy follower-response heuristic, peer of PADM.  Thread policy:
        //   j == 1 : PADM only (greedy off) -- no spare thread to run it on.
        //   j >= 2 : greedy uses 1 thread, the remaining j-1 go to the PADM
        //            portfolio (see n_workers in padm_run_root).
        // HBS_GREEDY=0 opts out entirely.
        greedy_enabled_ = opts.threads >= 2;
        // Greedy-first is the DEFAULT at -j 1, where the thread policy above
        // leaves greedy off entirely, so nothing it displaces was running.
        // It targets large pure-continuous LP-LP models where PADM does not
        // complete a single ADM alternation inside its cap (measured iters=0
        // on 28 of 31 such instances, unchanged at 4x the cap) while greedy
        // needs one follower LP.  At -j >= 2 the existing lane already
        // overlaps PADM for free and running greedy first would only
        // serialize it, so the lane stays.  HBS_GREEDY_FIRST=0 opts out, =1
        // forces it at any thread count.
        greedy_first_ = ::highs::bilevel::util::hbs_env_on(
          "HBS_GREEDY_FIRST", opts.threads == 1);
        if (greedy_first_)
          greedy_enabled_ = true;
        if (!::highs::bilevel::util::hbs_env_on("HBS_GREEDY", true))
          greedy_enabled_ = false;

        // ---- Coupling gate -------------------------------------------------
        // Greedy completes a fixed leader to the follower's response.  What
        // decides whether that completion can be UL feasible is not the
        // NUMBER of upper-level rows but how many of them contain LOWER-level
        // variables: a leader-only UL row is decided before the follower
        // responds and the bound-move sweep can steer it, while a coupling
        // row is only determined by the response, so the completion cannot
        // aim at it.  B is exactly the UL-rows x LL-vars block.
        //
        // Measured over 46 instances spanning 0..21340 UL rows, hits vs the
        // coupling fraction:
        //     frac == 0        25 hits / 28
        //     frac <= 0.091     2 hits / 2   (mushroom-best_50_50 0.046 ->
        //                                     Time limit -> Optimal;
        //                                     exp-1-500-5-5_50_50 0.091)
        //     frac >= 0.148     0 hits / 16
        // so the threshold sits in the gap between 0.091 and 0.148.  This is
        // NOT a count gate: mushroom-best_50_50 has 4290 UL rows and passes,
        // general30-20-10-20-20-10 has 20 and does not.  The whole
        // interdiction/OR family is coupling-free (the budget row is
        // leader-only), so greedy's design case is kept.
        //
        // Greedy has no node-level variant, so failing this gate means greedy
        // never runs at all on the instance.
        //
        // CAVEAT to revisit: in that sample every coupling-heavy model is a
        // _50_50 split, so predicate and split are confounded.
        {
          std::set<Index> coupling_rows;
          for (Count p = 0; p < data_.B.num_nonzeros(); ++p)
            if (data_.B.row(p) < Index(data_.ul_num_primal_constraints))
              coupling_rows.insert(data_.B.row(p));
          const Index ul_rows = Index(data_.ul_num_primal_constraints);
          const Index ll_rows = Index(data_.ll_num_primal_constraints);
          const Index total_rows = ul_rows + ll_rows;
          coupling_frac_ = total_rows > 0
            ? Real(coupling_rows.size()) / Real(total_rows) : Real(0);
          if (::highs::bilevel::util::hbs_env_on("HBS_COUPLING_DIAG", false))
            std::cout << "[coupling] ul_rows=" << ul_rows
                      << " ul_rows_with_ll_vars=" << coupling_rows.size()
                      << " ll_rows=" << ll_rows
                      << " total=" << total_rows
                      << " coupling_frac=" << coupling_frac_ << "\n";
          Real coupling_max = Real(0.10);
          if (const char* cm = std::getenv("HBS_GREEDY_COUPLING_MAX"))
            coupling_max = Real(std::atof(cm));
          if (greedy_enabled_ && coupling_frac_ > coupling_max)
            {
              if (opts.mode != 0)
                std::cout << "[greedy-root] disabled: " << coupling_frac_
                          << " of all rows are upper-level rows containing "
                             "lower-level variables (> " << coupling_max
                          << "); a follower completion cannot satisfy them\n";
              greedy_enabled_ = false;
              greedy_first_ = false;
            }
        }

        // LP-point rounding (side-fix + polish), the cheapest peer: one
        // warm LP per root point.  HBS_ROUND=0 opts out; HBS_ROUND_NODES=0
        // keeps the root run but disables the node re-fires.
        rounding_enabled_ = ::highs::bilevel::util::hbs_env_on("HBS_ROUND", true);
        // Node re-fires now default OFF -- see the FJ/node-heuristic note
        // below.  HBS_ROUND_NODES=1 restores them.
        round_nodes_enabled_ =
          rounding_enabled_ &&
          ::highs::bilevel::util::hbs_env_on("HBS_ROUND_NODES", false);

        // Pair-aware Feasibility Jump, seeded from the best root candidate
        // (needs the rounding polisher).  DEFAULT OFF (2026-07-30, measured
        // dry-or-negative at -j 1); kept one flag away (HBS_FJ=1) because
        // the -j >= 2 bus-lane regime was not covered -- re-measure before
        // trusting.  (measurement table: docs/heuristics.md)
        fj_enabled_ = rounding_enabled_ &&
                      ::highs::bilevel::util::hbs_env_on("HBS_FJ", false);
        // What fj_enabled_=false suppresses depends on the thread count:
        // root FJ is independently gated on threads >= 2, so at -j 1 this
        // flag only controls the node-level FJ burst (HBS_FJ=1 will NOT
        // bring root FJ back at -j 1).
        if (opts.mode != 0 && !fj_enabled_ && rounding_enabled_)
          {
            // NB: padm_opts_ is only assigned below -- read the incoming opts
            if (opts.threads >= 2)
              std::cout << "[fj] off by default: root FJ and node bursts "
                           "(HBS_FJ=1 enables)\n";
            else
              std::cout << "[fj] node bursts off by default (HBS_FJ=1 "
                           "enables them; root FJ is separately disabled at "
                           "-j 1 regardless)\n";
          }
        if (opts.mode != 0 && !round_nodes_enabled_ && rounding_enabled_)
          std::cout << "[round-node] off by default (HBS_ROUND_NODES=1 "
                       "enables)\n";

        // Node-level FJ burst (Dive origin): seed a short pair-aware FJ walk
        // from the published node LP point, polish, inject any strict global
        // improvement -- a distinct primal move from padm_run_node (penalty
        // re-solve) and round_run_node (single-sigma polish). Inline like
        // its siblings, same budget/backoff/dedup scaffolding. Default ON
        // (needs the FJ engine, so gated on fj_enabled_); the shared node
        // warm-up gate (HBS_NODE_HEUR_START) keeps it off easy instances.
        // HBS_FJ_NODE=0 to disable.
        fj_nodes_enabled_ =
          fj_enabled_ &&
          ::highs::bilevel::util::hbs_env_on("HBS_FJ_NODE", true);

        if (opts.mode == 0 && !greedy_enabled_ && !rounding_enabled_)
          return;
        if (relaxation_mode_ != RelaxationMode::LP_LP)
          {
            if (opts.mode != 0)
              std::cout << "[padm-root] disabled (requires lp-lp relaxation)\n";
            if (greedy_enabled_)
              std::cout << "[greedy-root] disabled (requires lp-lp "
                           "relaxation)\n";
            greedy_enabled_ = false;
            rounding_enabled_ = false;
            return;
          }
        padm_opts_ = opts;

        if (greedy_enabled_)
          {
            // Hand greedy the C1.d commits so the duals it reads off its
            // private follower LP can be moved onto the KKT model's dual
            // representative instead of an equivalent one the model has no
            // column for (see BilevelGreedy::extract_duals).  Keyed off the
            // actual COMMIT, not off the detection: a variable
            // apply_dominated() skipped still owns its mu here.
            //
            // ONE LIST, ONE SHAPE, BOTH SIDES.  Each entry names the pinned
            // multiplier by its position in the injection-order dual vector
            // [ lambda | mu_lb | mu_ub ], the follower column and the witness
            // row; greedy does the same thing to every one of them,
            // lambda_r += mu_j/|a| with mu_j := 0.  The block the dual index
            // lands in IS the side, so nothing downstream has to be told.
            std::vector<typename GreedyHeuristic::DomShift> dom_shift;
            const Index lb_off = data_.ll_num_primal_constraints;
            const Index ub_off = lb_off + data_.ll_num_var_with_lb;
            for (Count p = 0; p < Count(data_.ll_var_with_lb_idxs.size()); ++p)
              {
                const Index v = data_.ll_var_with_lb_idxs[p];
                if (!ll_presolve_.dominated_lb_pinned(v)) continue;
                const Index r = ll_presolve_.dominated_lb_row(v);
                if (r >= 0) dom_shift.push_back({lb_off + Index(p), v, r});
              }
            for (Count p = 0; p < Count(data_.ll_var_with_ub_idxs.size()); ++p)
              {
                const Index v = data_.ll_var_with_ub_idxs[p];
                if (!ll_presolve_.dominated_ub_pinned(v)) continue;
                const Index r = ll_presolve_.dominated_ub_row(v);
                if (r >= 0) dom_shift.push_back({ub_off + Index(p), v, r});
              }
            greedy_.reset(new GreedyHeuristic(model_, data_, dom_shift));
            if (!greedy_->ok())
              {
                std::cout << "[greedy-root] no lower level detected; "
                             "disabled\n";
                greedy_.reset();
                greedy_enabled_ = false;
              }
          }

        // the fork publishes the node LP point at every K-th evaluated open
        // node when this is set (read in the fork's runSetup), optionally
        // gated to nodes at or below a minimum depth; node-level rounding
        // consumes the same publications, so it keeps them on when PADM is
        // disabled
        if ((opts.mode != 0 || round_nodes_enabled_ || fj_nodes_enabled_) &&
            opts.node_freq > 0)
          setenv("HIGHS_USERSOL_NODE_FREQ",
                 std::to_string(opts.node_freq).c_str(), 1);
        if (opts.mode != 0 && opts.node_min_depth > 0)
          setenv("HIGHS_USERSOL_MIN_DEPTH",
                 std::to_string(opts.node_min_depth).c_str(), 1);
        Highs& highs = model_;
        highs.setCallback(
          [this](int callback_type, const std::string&,
                 const HighsCallbackOutput* data_out,
                 HighsCallbackInput* data_in, void*)
          {
            if (callback_type == kCallbackMipUserSolution)
              heuristics_callback(data_out, data_in);
          },
          nullptr);
        highs.startCallback(kCallbackMipUserSolution);
      }

      // ---------------------------------------------------------------------
      // Optional: linearized SD (valid inequality) + McCormick overestimators
      // ---------------------------------------------------------------------

      // Build the linearized SD row (z auxiliaries + lin_sd) into an
      // arbitrary target model with the same primal/dual column layout as
      // model_; returns the index of the first z column.  Shared by the
      // -R path (target = model_) and the auto-SD probe (target = a plain
      // LP side copy).
      Index
      add_linearized_sd_to(Highs& m)
      {
        SparseVector vi_coeffs;

        // d_l^T y
        for (Count p = 0; p < data_.dl.num_nonzeros(); ++p)
          vi_coeffs.add_entry(data_.dl.index(p), data_.dl.value(p));

        // -b^T lambda
        for (Count p = 0; p < data_.b.num_nonzeros(); ++p)
          {
            Index cstr_pos   = data_.b.index(p) - data_.ul_num_primal_constraints;
            Index dual_idx   = data_.num_primal_vars + cstr_pos;
            vi_coeffs.add_entry(dual_idx, -data_.b.value(p));
          }

        // lb^T lambda_lb
        for (Index p = 0; p < data_.ll_num_var_with_lb; ++p)
          {
            Index dual_idx = data_.num_primal_vars + data_.ll_num_primal_constraints + p;
            Real  coeff    = ::highs::bilevel::util::hgs_lb(m, data_.ll_var_with_lb_idxs[p]);
            vi_coeffs.add_entry(dual_idx, coeff);
          }

        // -ub^T lambda_ub
        for (Index p = 0; p < data_.ll_num_var_with_ub; ++p)
          {
            Index dual_idx = data_.num_primal_vars
              + data_.ll_num_primal_constraints
              + data_.ll_num_var_with_lb
              + p;
            Real coeff = -::highs::bilevel::util::hgs_ub(m, data_.ll_var_with_ub_idxs[p]);
            vi_coeffs.add_entry(dual_idx, coeff);
          }

        // non-zero Ci rows
        std::vector<bool> non_zero_rows(data_.ll_num_primal_constraints, false);
        for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
          non_zero_rows[data_.C.row(p) - data_.ul_num_primal_constraints] = true;

        // z_i auxiliary variables -- ONE PER LINK THAT ACTUALLY ENTERS
        // lin_sd, not one per lower-level row (an empty-C_i row contributes
        // no bilinear term).  z_index_of_link_ maps link -> z column;
        // z_col(p) returns -1 for a link with no z.
        // (rationale + measurement: docs/sd_lazy_modes.md)
        const Index first_aux = ::highs::bilevel::util::hgs_num_vars(m);
        z_index_of_link_.assign(data_.ll_num_primal_constraints, Index(-1));
        {
          Index next = first_aux;
          for (Index p = 0; p < data_.ll_num_primal_constraints; ++p)
            {
              if (!non_zero_rows[p]) continue;
              ::highs::bilevel::util::hgs_add_var(m, -::highs::bilevel::util::hgs_infinity(), ::highs::bilevel::util::hgs_infinity(), 0.0,
                       ::highs::bilevel::util::hgs_continuous(), "z_" + std::to_string(p));
              z_index_of_link_[p] = next;
              vi_coeffs.add_entry(next, Real(1.0));
              ++next;
            }
        }

        ::highs::bilevel::util::hgs_add_constr(m, vi_coeffs.num_nonzeros(),
                    vi_coeffs.indices(), vi_coeffs.values(),
                    ::highs::bilevel::util::hgs_greater_equal(), Real(0.0), "lin_sd");
        ::highs::bilevel::util::hgs_update(m);
        return first_aux;
      }

      void
      add_linearized_sd()
      {
        add_linearized_sd_to(model_);
        has_lin_sd_ = true;

        // HBS_PRODUCT_PROP=1: register the product links z_p = lambda_p *
        // (C_p x) with HiGHS, so the B&B tightens the z bounds node-locally
        // (interval products over the local domain) instead of relying only
        // on the root-time McCormick coefficients.
        if (::highs::bilevel::util::hbs_env_on("HBS_PRODUCT_PROP", false))
          register_product_triples();
      }

      // Register the product links z_p = lambda_p * (C_p x) with HiGHS,
      // driving both node-local z-bound propagation (propagateProductTriples)
      // and the lazy McCormick separator (HighsProductMcCormickCuts).
      // z columns must already exist (add_linearized_sd_to appended them
      // after the structural columns).  The triples ARE remapped through
      // presolve now
      // (HighsMipSolverData::remapProductTriples), so presolve and restarts
      // stay on; the consumer refuses on a published_num_col mismatch.
      // tight_cix: also compute and attach root-LP bounds on each C_p x
      // (max/min over the HPR relaxation) -- far tighter than the interval
      // bounds the separator would otherwise use, and the dominant term in
      // the McCormick cut quality.  Requires the separation model.
      void
      register_product_triples(bool tight_cix = false)
      {
        ensure_c_rows();
        const std::vector<SparseVector>& C_rows = C_rows_for_primal_var_idxs_;
        if (tight_cix) setup_separation_model();
        const Real inf = std::numeric_limits<Real>::infinity();
        Count registered = 0;
        for (Index p = 0; p < data_.ll_num_primal_constraints; ++p)
          {
            if (C_rows[p].num_nonzeros() == 0) continue;
            Real cix_lb = -inf, cix_ub = inf;
            if (tight_cix)
              {
                cix_ub = optimize_over(separation_model_, C_rows[p],
                                         ::highs::bilevel::util::hgs_maximize(),
                                         /*primal_hpr=*/true, sep_primal_amap());
                cix_lb = optimize_over(separation_model_, C_rows[p],
                                         ::highs::bilevel::util::hgs_minimize(),
                                         /*primal_hpr=*/true, sep_primal_amap());
              }
            if (z_col(p) < 0) continue;
            ::highs::bilevel::util::hgs_add_product_triple(model_, z_col(p),
                                     data_.num_primal_vars + p,
                                     C_rows[p].num_nonzeros(),
                                     C_rows[p].indices(),
                                     C_rows[p].values(),
                                     cix_lb, cix_ub);
            ++registered;
          }
        std::cout << "[product-links] registered " << registered
                  << " z = lambda*(Cx) links"
                  << (tight_cix ? " (tight root Cix bounds)" : "") << "\n";
      }

      // Lazy-SD scaffold (HBS_LAZY_SD=6, also auto-SD probe mode 3): lin_sd
      // row + z columns + product links, NO static McCormick rows -- the
      // HighsProductMcCormickCuts separator adds only violated facets with
      // the box taken live from the domain.  (design essay: docs/sd_lazy_modes.md)
      void
      setup_lazy_sd()
      {
        add_linearized_sd_to(model_);
        has_lin_sd_ = true;
        register_product_triples(/*tight_cix=*/true);
      }

      // z-FREE lazy SD (no probe): install a projected-cut template -- the
      // base linear form of the SD inequality plus the per-link data -- and
      // let HighsSdProjectedCuts separate McCormick cuts on demand.  No z
      // columns, no lin_sd row, no product links: the model stays a plain
      // KKT model.  The separator self-gates by violation.
      // sd_mode: 3 = row-carried template (protected carrier rows);
      //          4 = mapped column-list template -- remapSdTemplate pushes
      //              the original forms through the affine postsolve map,
      //              so presolve stays ON with NO carrier rows (no fill-in).
      // (mode history: docs/sd_lazy_modes.md)

      // Base linear form of the SD row:
      //   d_l^T y - b^T lambda + lb^T lambda_lb - ub^T lambda_ub
      // over the KKT model's columns; shared by setup_lazy_sd_projected and
      // add_root_sd_cuts_kelley.
      void
      build_sd_base_form(IndexVector& base_idx, RealVector& base_val)
      {
        auto push = [&](Index j, Real v) {
          if (v != Real(0.0)) { base_idx.push_back(j); base_val.push_back(v); }
        };
        for (Count p = 0; p < data_.dl.num_nonzeros(); ++p)
          push(data_.dl.index(p), data_.dl.value(p));
        for (Count p = 0; p < data_.b.num_nonzeros(); ++p)
          push(data_.num_primal_vars
                 + (data_.b.index(p) - data_.ul_num_primal_constraints),
               -data_.b.value(p));
        for (Index p = 0; p < data_.ll_num_var_with_lb; ++p)
          push(data_.num_primal_vars + data_.ll_num_primal_constraints + p,
               ::highs::bilevel::util::hgs_lb(model_, data_.ll_var_with_lb_idxs[p]));
        for (Index p = 0; p < data_.ll_num_var_with_ub; ++p)
          push(data_.num_primal_vars + data_.ll_num_primal_constraints
                 + data_.ll_num_var_with_lb + p,
               -::highs::bilevel::util::hgs_ub(model_, data_.ll_var_with_ub_idxs[p]));
      }

      void
      setup_lazy_sd_projected(int sd_mode = 4)
      {
        const bool row_carried = sd_mode == 3;
        setup_separation_model();

        IndexVector base_idx;
        RealVector  base_val;
        build_sd_base_form(base_idx, base_val);

        // Per-link data: u = lambda_p, expr = C_p x, with tight root-LP
        // bounds on C_p x.
        ensure_c_rows();
        const std::vector<SparseVector>& C_rows = C_rows_for_primal_var_idxs_;

        // Bound-mode knobs (why box is the default: docs/sd_lazy_modes.md):
        //   default                  box bounds at install (0 LPs) + dynamic
        //                            refiner (bound LPs only on demand).
        //   HBS_LAZY_SD_BOXBOUNDS=1  box bounds, NO refiner (static box).
        //   HBS_LAZY_SD_SWEEP=1      classic full upfront LP sweep
        //                            (4 LPs/link), no refiner.
        static const bool box_static =
          ::highs::bilevel::util::hbs_env_on("HBS_LAZY_SD_BOXBOUNDS", false);
        static const bool sweep =
          ::highs::bilevel::util::hbs_env_on("HBS_LAZY_SD_SWEEP", false);
        const Real inf = std::numeric_limits<Real>::infinity();

        std::vector<Index> link_u;
        std::vector<IndexVector> link_expr_idx;
        std::vector<RealVector> link_expr_val;
        RealVector link_expr_lb, link_expr_ub, link_u_lb, link_u_ub;
        for (Index p = 0; p < data_.ll_num_primal_constraints; ++p)
          {
            if (C_rows[p].num_nonzeros() == 0) continue;
            link_u.push_back(data_.num_primal_vars + p);
            link_expr_idx.push_back(C_rows[p].indices());
            link_expr_val.push_back(C_rows[p].values());
            if (!sweep)
              {
                link_expr_ub.push_back(inf);
                link_expr_lb.push_back(-inf);
                // The sweep's bound LPs are off by default, so this link would
                // otherwise carry u_ub = +inf and its McCormick facet would be
                // vacuous (the comment below: these bounds, not [0, inf], are
                // what makes the cut bite). A closed-form lambda bound costs no
                // LP, so hand it over even here -- strictly better than inf,
                // and the whole point of deriving it up front.
                const Real derived_ub_nosweep = derived_lambda_ub(p);
                link_u_ub.push_back(derived_ub_nosweep >= Real(0)
                                        ? derived_ub_nosweep : inf);
                link_u_lb.push_back(-inf);
                continue;
              }
            link_expr_ub.push_back(optimize_over(
                separation_model_, C_rows[p], ::highs::bilevel::util::hgs_maximize(),
                /*primal_hpr=*/true, sep_primal_amap()));
            link_expr_lb.push_back(optimize_over(
                separation_model_, C_rows[p], ::highs::bilevel::util::hgs_minimize(),
                /*primal_hpr=*/true, sep_primal_amap()));
            // LP-optimized bounds on lambda_p over the dual-feasibility
            // relaxation (dual-block model; its columns start at 0, so the
            // dual index p maps directly).  These, not the domain [0,inf],
            // are what make the McCormick cut bite (see HighsSdLink).
            SparseVector lv;
            lv.add_entry(Index(p), Real(1.0));
            // Skip the max-lambda LP when a closed-form bound exists for this
            // row (see derived_lambda_ub()): it cannot be tighter.
            const Real derived_ub = derived_lambda_ub(p);
            if (derived_ub >= Real(0))
              {
                link_u_ub.push_back(derived_ub);
                ++lambda_obbt_skipped_;
              }
            else
              link_u_ub.push_back(
                  optimize_over(sep_dual_model_, lv, ::highs::bilevel::util::hgs_maximize(),
                                /*primal_hpr=*/false, sep_dual_amap()));
            link_u_lb.push_back(
                optimize_over(sep_dual_model_, lv, ::highs::bilevel::util::hgs_minimize(),
                              /*primal_hpr=*/false, sep_dual_amap()));
          }

        // HBS_SD_CUT=1 (default off): tighten the just-computed link_u_ub
        // via the generic DualBoundProvider interface (never names a
        // specific structural family directly -- see
        // dual_bound_provider.hpp), for whichever cap-row links the
        // selected provider certifies a bound for. Strictly tighter-or-
        // equal to whatever HBS_LAZY_SD already computed above; a no-op
        // when the provider is uncertified, or uncertified for a
        // particular row.
        {
          if (::highs::bilevel::util::hbs_env_on("HBS_SD_CUT", false))
            {
              auto provider = ::highs::bilevel::core::select_reachability_provider(consensus());
              if (provider->certified())
                {
                  Index li = 0;
                  for (Index p = 0; p < data_.ll_num_primal_constraints; ++p)
                    {
                      if (C_rows[p].num_nonzeros() == 0) continue;
                      const double Mv = provider->M((int) p);
                      if (Mv >= 0.0) link_u_ub[li] = std::min(link_u_ub[li], Real(Mv));
                      ++li;
                    }
                }
            }
        }

        // Refiner data in dual-model-local indices: per kept row-link the
        // lambda column (= constraint position p), and per leader column j
        // the dual form C_.j (entries (p, C_pj)) for the column channel.
        std::vector<int> u_dual_idx;
        for (Index p = 0; p < data_.ll_num_primal_constraints; ++p)
          if (C_rows[p].num_nonzeros() != 0) u_dual_idx.push_back((int)p);
        std::map<Index, std::pair<std::vector<int>, std::vector<double>>>
            col_dual_forms;
        for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
          {
            auto& f = col_dual_forms[data_.C.col(p)];
            f.first.push_back(
                (int)(data_.C.row(p) - data_.ul_num_primal_constraints));
            f.second.push_back(data_.C.value(p));
          }
        std::vector<std::vector<int>> col_didx;
        std::vector<std::vector<double>> col_dval;
        for (auto& [j, f] : col_dual_forms)
          {
            col_didx.push_back(std::move(f.first));
            col_dval.push_back(std::move(f.second));
          }

        std::shared_ptr<HighsLp::HighsSdBoundRefiner> refiner;
        if (!sweep && !box_static)
          {
            // Retained as a member: the destructor must shut down the
            // refiner's background worker before the side models it solves
            // on die with this object.  The affine maps (nullptr unless the
            // sep model was presolved) let solveDir push its ORIGINAL-space
            // directions onto the reduced columns.
            sd_refiner_ = std::make_shared<SdExprBoundRefiner>(
                &separation_model_, &sep_dual_model_, link_expr_idx,
                link_expr_val, u_dual_idx, col_didx, col_dval,
                sep_primal_amap(), sep_dual_amap());
            refiner = sd_refiner_;
          }

        if (!row_carried)
          {
            // Column-list template, always presolve_transform: remapSdTemplate
            // pushes it through the affine postsolve map after every presolve
            // round, so presolve stays ON with no carrier rows.
            HighsLp::HighsSdTemplate t;
            t.presolve_transform = true;
            t.refiner = refiner;
            t.base_const = Real(0.0);
            t.base_index.assign(base_idx.begin(), base_idx.end());
            t.base_value.assign(base_val.begin(), base_val.end());
            // Channel-A links (row slicing), with the compl-substituted
            // estimator data:  z_i = b_i*lambda_i - lambda_i*(D_i y)  at
            // every bilevel-feasible point (lambda_i*s_i = 0 there).
            std::vector<SparseVector> D_rows = build_d_rows();
            RealVector b_of = b_of_vector();
            if (::highs::bilevel::util::hbs_env_on("HBS_SD_DEBUG_B", false))
              {
                const HighsLp& mlp = model_.getLp();
                for (Index p = 0;
                     p < std::min(data_.ll_num_primal_constraints, Index(12));
                     ++p)
                  {
                    const Index r = data_.ul_num_primal_constraints + p;
                    HighsInt got_rows = 0, rlen = 0;
                    double rl = 0.0, ru = 0.0;
                    model_.getRows(r, r, got_rows, &rl, &ru, rlen, nullptr,
                                   nullptr, nullptr);
                    std::cerr << "[sd-debug-b] row " << p << " data_b "
                              << b_of[p] << " model_lo " << mlp.row_lower_[r]
                              << " model_up " << mlp.row_upper_[r]
                              << " model_nnz " << rlen << " C_nnz "
                              << C_rows[p].num_nonzeros() << " D_nnz "
                              << D_rows[p].num_nonzeros() << "\n";
                  }
              }
            {
              // link position -> lower-level constraint index: rebuild the
              // same skip-empty-C-row order used for link_u above.
              std::size_t li = 0;
              for (Index p = 0; p < data_.ll_num_primal_constraints; ++p)
                {
                  if (C_rows[p].num_nonzeros() == 0) continue;
                  HighsLp::HighsSdLink lk;
                  lk.u_col = (HighsInt)link_u[li];
                  lk.refiner_key = (HighsInt)li;
                  lk.expr_index.assign(link_expr_idx[li].begin(),
                                       link_expr_idx[li].end());
                  lk.expr_value.assign(link_expr_val[li].begin(),
                                       link_expr_val[li].end());
                  lk.expr_lb = link_expr_lb[li];
                  lk.expr_ub = link_expr_ub[li];
                  lk.u_lb = link_u_lb[li];
                  lk.u_ub = link_u_ub[li];
                  lk.has_compl_form = true;
                  lk.compl_b = b_of[p];
                  lk.expr2_index.assign(D_rows[p].indices().begin(),
                                        D_rows[p].indices().end());
                  lk.expr2_value.assign(D_rows[p].values().begin(),
                                        D_rows[p].values().end());
                  t.links.push_back(std::move(lk));
                  ++li;
                }
            }
            // Channel-B links (column slicing): u = leader x_j, expr =
            // C_.j' lambda over the dual columns.  Bounds are left to the
            // live domain box (x_j is tightly boxed; the dual-form bounds
            // improve via the refiner's dual-block OBBT).
            {
              std::map<Index, SparseVector> C_cols;
              for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
                C_cols[data_.C.col(p)].add_entry(
                    Index(data_.num_primal_vars +
                          (data_.C.row(p) - data_.ul_num_primal_constraints)),
                    data_.C.value(p));
              // Both this map and the refiner's col_dual_forms iterate the
              // SAME key set (leader columns with C nonzeros) in ascending
              // order, so position aligns -- recorded as refiner_key.
              HighsInt col_key = 0;
              for (const auto& [j, form] : C_cols)
                {
                  HighsLp::HighsSdLink lk;
                  lk.u_col = (HighsInt)j;
                  lk.refiner_key = col_key++;
                  lk.expr_index.assign(form.indices().begin(),
                                       form.indices().end());
                  lk.expr_value.assign(form.values().begin(),
                                       form.values().end());
                  t.col_links.push_back(std::move(lk));
                }
            }
            // Channel-C links (pair slicing): one link per C nonzero,
            // u = lambda_i, expr = C_ij * x_j.  refiner_key = the ROW
            // link's key for constraint i, so the pair links read the
            // lambda-corner OBBT results (see HighsSdLink::pair_links doc).
            {
              std::vector<HighsInt> key_of_p(data_.ll_num_primal_constraints,
                                             -1);
              {
                HighsInt li2 = 0;
                for (Index p = 0; p < data_.ll_num_primal_constraints; ++p)
                  {
                    if (C_rows[p].num_nonzeros() == 0) continue;
                    key_of_p[p] = li2++;
                  }
              }
              for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
                {
                  const Index r =
                    data_.C.row(p) - data_.ul_num_primal_constraints;
                  HighsLp::HighsSdLink lk;
                  lk.u_col = (HighsInt)(data_.num_primal_vars + r);
                  lk.refiner_key = key_of_p[r];
                  lk.expr_index.assign(1, (HighsInt)data_.C.col(p));
                  lk.expr_value.assign(1, data_.C.value(p));
                  t.pair_links.push_back(std::move(lk));
                }
            }
            ::highs::bilevel::util::hgs_check(model_.setSdTemplate(t),
                                              "setSdTemplate");
          }
        else
          {
        // Carrier rows: add the base form and each link expr as FREE model
        // rows.  Presolve protects, rewrites and remaps them, so the
        // template survives presolve/restarts and HighsSdProjectedCuts
        // separates natively in the presolved space.  Free rows never
        // constrain, so model validity is untouched.  COST: presolve
        // fill-in from column substitutions (see docs/sd_lazy_modes.md);
        // pick this mode when in-tree SD cuts are expected to pay.
        const Real hinf = ::highs::bilevel::util::hgs_infinity();
        const HighsInt base_row = model_.getNumRow();
        {
          std::vector<HighsInt> bi(base_idx.begin(), base_idx.end());
          std::vector<double> bv(base_val.begin(), base_val.end());
          model_.addRow(-hinf, hinf, (HighsInt)bi.size(), bi.data(),
                        bv.data());
        }
        std::vector<HighsInt> link_rows;
        link_rows.reserve(link_u.size());
        for (std::size_t i = 0; i < link_u.size(); ++i)
          {
            std::vector<HighsInt> ri(link_expr_idx[i].begin(),
                                     link_expr_idx[i].end());
            std::vector<double> rv(link_expr_val[i].begin(),
                                   link_expr_val[i].end());
            link_rows.push_back(model_.getNumRow());
            model_.addRow(-hinf, hinf, (HighsInt)ri.size(), ri.data(),
                          rv.data());
          }

        HighsLp::HighsSdTemplate t;
        t.base_const = Real(0.0);
        t.base_row = base_row;
        t.refiner = refiner;
        t.links.reserve(link_u.size());
        for (std::size_t i = 0; i < link_u.size(); ++i)
          {
            HighsLp::HighsSdLink lk;
            lk.u_col = (HighsInt)link_u[i];
            lk.refiner_key = (HighsInt)i;
            lk.expr_row = link_rows[i];
            lk.expr_lb = link_expr_lb[i];
            lk.expr_ub = link_expr_ub[i];
            lk.u_lb = link_u_lb[i];
            lk.u_ub = link_u_ub[i];
            t.links.push_back(std::move(lk));
          }
        ::highs::bilevel::util::hgs_check(model_.setSdTemplate(t),
                                          "setSdTemplate");
          }

        // Primitive validation: at a KNOWN bilevel-feasible reference point
        // (HIGHS_COMPL_CUT_CHECK_SOL, presolve off) the full SD expression
        // base + sum lambda_i*(C_i x) must be ~0 (strong duality holds).  A
        // large value here would mean the base form / index mapping is
        // wrong; ~0 confirms it and shows the +big at the relaxation point
        // is just the duality gap.
        if (const char* rp = std::getenv("HIGHS_COMPL_CUT_CHECK_SOL"))
          {
            std::ifstream in(rp);
            std::vector<double> ref;
            double v;
            while (in >> v) ref.push_back(v);
            if ((Index)ref.size() >= ::highs::bilevel::util::hgs_num_vars(model_))
              {
                double sd = 0.0, lin = 0.0;
                for (Count k = 0; k < (Count)base_idx.size(); ++k)
                  lin += base_val[k] * ref[base_idx[k]];
                sd = lin;
                for (Count i = 0; i < (Count)link_u.size(); ++i)
                  {
                    double w = 0.0;
                    for (Count k = 0; k < (Count)link_expr_idx[i].size(); ++k)
                      w += link_expr_val[i][k] * ref[link_expr_idx[i][k]];
                    sd += ref[link_u[i]] * w;
                  }
                // Also the Cx-bound-replaced expressions at the reference,
                // to decide the valid direction empirically: base + sum
                // lam_i*(Cix)^+ (upper) and base + sum lam_i*(Cix)^- (lower).
                // The user's cut is  lam'b - lam'(Cx)^+ - f'y >= 0, i.e.
                // (my sign) base + sum lam*(Cix)^+ <= 0 -- valid iff <= 0
                // here.
                double sd_up = lin, sd_lo = lin;
                for (Count i = 0; i < (Count)link_u.size(); ++i) {
                  const double lam = ref[link_u[i]];
                  if (link_expr_ub[i] < std::numeric_limits<Real>::infinity())
                    sd_up += lam * link_expr_ub[i];
                  if (link_expr_lb[i] > -std::numeric_limits<Real>::infinity())
                    sd_lo += lam * link_expr_lb[i];
                }
                std::cout << "[lazy-sd-check] at reference: base = " << lin
                          << ", base+sum lam*Cx = " << sd
                          << ", base+sum lam*(Cix)^+ = " << sd_up
                          << ", base+sum lam*(Cix)^- = " << sd_lo
                          << " (user's cut valid iff base+sum lam*(Cix)^+ <= 0)\n";
              }
          }
        if (::highs::bilevel::util::hbs_env_on("HBS_VERBOSE", false))
          std::cout << "[lazy-sd] installed projected-cut template: "
                    << link_u.size() << " links"
                    << (sweep ? " (upfront LP sweep)"
                              : box_static ? " (box bounds, no LPs)"
                                           : " (box bounds + dynamic refiner)")
                    << (row_carried ? " [carrier rows]"
                                    : " [mapped: presolve on, no carrier rows]")
                    << "\n";
      }

      // Root-Kelley SD cuts (HBS_LAZY_SD=2): derive the violated SD
      // projected cuts at the ORIGINAL-SPACE root LP and add them as model
      // rows, so presolve/restarts stay fully ON.
      // (motivation + measurements: docs/sd_lazy_modes.md)
      //
      // Same evaluation math as HighsSdProjectedCuts (over-form): per link
      // z = lambda_p*(C_p x), the pointwise-tighter overestimator over the
      // McCormick box from the ORIGINAL column bounds, merged with
      // slack-ranked gap-triggered refinement LPs (SdExprBoundRefiner,
      // warm primal on the separation model).  Cut: base + sum OE >= 0,
      // feasibility-valid for the KKT model (SD holds with equality at every
      // KKT point, OE >= lambda*(Cx) pointwise, bounds are globally valid).
      Count
      add_root_sd_cuts_kelley()
      {
        setup_separation_model();

        // Base linear form (see build_sd_base_form):
        // d_l^T y - b^T lambda + lb^T lambda_lb - ub^T lambda_ub.
        IndexVector base_idx;
        RealVector  base_val;
        build_sd_base_form(base_idx, base_val);

        ensure_c_rows();
        const std::vector<SparseVector>& C_rows = C_rows_for_primal_var_idxs_;

        std::vector<Index> link_u;
        std::vector<IndexVector> link_expr_idx;
        std::vector<RealVector> link_expr_val;
        for (Index p = 0; p < data_.ll_num_primal_constraints; ++p)
          {
            if (C_rows[p].num_nonzeros() == 0) continue;
            link_u.push_back(data_.num_primal_vars + p);
            link_expr_idx.push_back(C_rows[p].indices());
            link_expr_val.push_back(C_rows[p].values());
          }

        SdExprBoundRefiner refiner(&separation_model_, &sep_dual_model_,
                                      link_expr_idx, link_expr_val, {}, {},
                                      {}, sep_primal_amap(), sep_dual_amap());

        // Kelley LP: the master model's LP relaxation without any
        // complementarity machinery (clear the pair vectors so Highs::run
        // solves a plain LP; clear integrality too -- cf. the LP-copy
        // gotcha that stale pair/integrality data flips the solve path).
        HighsLp kelley_lp = model_.getLp();
        kelley_lp.bilevel_.pairs.clear();
        kelley_lp.bilevel_.row_pairs.clear();
        kelley_lp.bilevel_.sd_template = HighsLp::HighsSdTemplate();
        kelley_lp.integrality_.clear();
        Highs kelley;
        kelley.setOptionValue("output_flag", false);
        // House rules for pre-solve LP instances (cf. setup_separation_model
        // and the global-thread-scheduler note there): presolve off and a
        // fixed simplex strategy, so this run neither initializes the global
        // parallel scheduler differently from configure()'s settings nor
        // re-presolves per Kelley round.  Warm bases across the row
        // additions are the point; presolve would discard them anyway.
        kelley.setOptionValue("presolve", "off");
        kelley.setOptionValue("threads", 1);
        kelley.passModel(kelley_lp);

        const Real inf = std::numeric_limits<Real>::infinity();
        const Real tol = Real(1e-6);
        static const int max_rounds =
          ::highs::bilevel::util::hbs_env_int("HBS_SD_KELLEY_ROUNDS", 100);
        static const int refine_k =
          ::highs::bilevel::util::hbs_env_int("HIGHS_SD_REFINE_K", 32);

        struct Ev { Real u_val, w_val, ulo, uhi, wlo, whi, est; };
        // Pointwise-tighter overestimator of u*w over the box (over-form
        // only; mirrors HighsSdProjectedCuts::chooseEst).
        auto chooseEst = [&](const Ev& e) -> Real {
          const bool h1 = e.uhi < inf && e.wlo > -inf;
          const bool h2 = e.ulo > -inf && e.whi < inf;
          if (!h1 && !h2) return inf;
          const Real v1 =
            h1 ? e.uhi * e.w_val + e.wlo * e.u_val - e.uhi * e.wlo : inf;
          const Real v2 =
            h2 ? e.whi * e.u_val + e.ulo * e.w_val - e.ulo * e.whi : inf;
          return std::min(v1, v2);
        };

        Count added = 0;
        long refine_lps = 0;
        int round = 0;
        for (; round < max_rounds; ++round)
          {
            if (kelley.run() != HighsStatus::kOk ||
                kelley.getModelStatus() != HighsModelStatus::kOptimal)
              break;
            const std::vector<double>& x = kelley.getSolution().col_value;
            const HighsLp& klp = kelley.getLp();

            Real base_act = Real(0.0);
            for (Count k = 0; k < (Count)base_idx.size(); ++k)
              base_act += base_val[k] * x[base_idx[k]];

            std::vector<Ev> evs(link_u.size());
            Real act = base_act, true_gap = base_act;
            bool okall = true;
            for (Count i = 0; i < (Count)link_u.size(); ++i)
              {
                Ev e{};
                e.wlo = Real(0.0);
                e.whi = Real(0.0);
                e.w_val = Real(0.0);
                for (Count k = 0; k < (Count)link_expr_idx[i].size(); ++k)
                  {
                    const Index c = link_expr_idx[i][k];
                    const Real a = link_expr_val[i][k];
                    const Real lo_t =
                      a > 0 ? a * klp.col_lower_[c] : a * klp.col_upper_[c];
                    const Real hi_t =
                      a > 0 ? a * klp.col_upper_[c] : a * klp.col_lower_[c];
                    e.wlo = (std::abs(lo_t) >= inf || std::abs(e.wlo) >= inf)
                              ? -inf : e.wlo + lo_t;
                    e.whi = (std::abs(hi_t) >= inf || std::abs(e.whi) >= inf)
                              ? inf : e.whi + hi_t;
                    e.w_val += a * x[c];
                  }
                e.whi = std::min(e.whi, (Real)refiner.exprUb(i));
                e.ulo = klp.col_lower_[link_u[i]];
                e.uhi = klp.col_upper_[link_u[i]];
                e.u_val = x[link_u[i]];
                e.est = chooseEst(e);
                if (std::abs(e.est) >= inf) { okall = false; break; }
                act += e.est;
                true_gap += e.u_val * e.w_val;
                evs[i] = e;
              }
            if (!okall) break;

            bool violated = act < -tol;
            if (!violated && true_gap < -tol)
              {
                std::vector<Count> order(evs.size());
                for (Count i = 0; i < (Count)order.size(); ++i) order[i] = i;
                std::sort(order.begin(), order.end(), [&](Count a, Count b) {
                  return (evs[a].est - evs[a].u_val * evs[a].w_val) >
                         (evs[b].est - evs[b].u_val * evs[b].w_val);
                });
                int lps = 0;
                for (Count oi = 0;
                     oi < (Count)order.size() && lps < refine_k; ++oi)
                  {
                    Ev& e = evs[order[oi]];
                    if (e.est - e.u_val * e.w_val <= tol) break;
                    if (refiner.exprUbDone(order[oi])) continue;
                    const Real nb = (Real)refiner.refineExprUb(order[oi]);
                    ++lps;
                    ++refine_lps;
                    if (nb < e.whi)
                      {
                        e.whi = nb;
                        const Real est_new = chooseEst(e);
                        act += est_new - e.est;
                        e.est = est_new;
                        if (act < -tol) { violated = true; break; }
                      }
                  }
              }
            if (!violated) break;

            // Assemble  base + sum OE >= 0  as a row  coeff'v >= -constant
            // and add it to BOTH the Kelley LP and the master model.
            std::map<Index, Real> coeff;
            Real constant = Real(0.0);
            for (Count k = 0; k < (Count)base_idx.size(); ++k)
              coeff[base_idx[k]] += base_val[k];
            for (Count i = 0; i < (Count)link_u.size(); ++i)
              {
                const Ev& e = evs[i];
                const bool h1 = e.uhi < inf && e.wlo > -inf;
                const bool h2 = e.ulo > -inf && e.whi < inf;
                const Real v1 =
                  h1 ? e.uhi * e.w_val + e.wlo * e.u_val - e.uhi * e.wlo : inf;
                const Real v2 =
                  h2 ? e.whi * e.u_val + e.ulo * e.w_val - e.ulo * e.whi : inf;
                // OE1 = uhi*w + wlo*u - uhi*wlo ; OE2 = ulo*w + whi*u -
                // ulo*whi (w-scale on the expr, u-coeff on lambda).
                if (h1 && (!h2 || v1 <= v2))
                  {
                    for (Count k = 0; k < (Count)link_expr_idx[i].size(); ++k)
                      coeff[link_expr_idx[i][k]] += e.uhi * link_expr_val[i][k];
                    coeff[link_u[i]] += e.wlo;
                    constant += -e.uhi * e.wlo;
                  }
                else
                  {
                    for (Count k = 0; k < (Count)link_expr_idx[i].size(); ++k)
                      coeff[link_expr_idx[i][k]] += e.ulo * link_expr_val[i][k];
                    coeff[link_u[i]] += e.whi;
                    constant += -e.ulo * e.whi;
                  }
              }
            std::vector<HighsInt> inds;
            std::vector<double> vals;
            for (const auto& [c, v] : coeff)
              {
                if (std::abs(v) <= 1e-11) continue;
                inds.push_back((HighsInt)c);
                vals.push_back((double)v);
              }
            if (inds.empty()) break;
            const double row_lower = (double)(-constant);
            const HighsStatus st_k =
              kelley.addRow(row_lower, kHighsInf, (HighsInt)inds.size(),
                            inds.data(), vals.data());
            const HighsStatus st_m =
              model_.addRow(row_lower, kHighsInf, (HighsInt)inds.size(),
                            inds.data(), vals.data());
            if (st_k != HighsStatus::kOk || st_m != HighsStatus::kOk)
              std::cerr << "[sd-kelley] addRow status kelley="
                        << (int)st_k << " master=" << (int)st_m << "\n";
            ++added;
          }

        std::cout << "[sd-kelley] added " << added << " SD root rows in "
                  << (round + 1) << " rounds (" << refine_lps
                  << " refine LPs); presolve + restarts stay ON\n";
        return added;
      }

      // Build one independent LP-relaxed HPR ("primal separation") model
      // from data_, matching separation_model_'s setup exactly. Factored
      // out of setup_separation_model() so add_first_oes_to can build
      // extra, fully independent copies for its worker threads: HiGHS's
      // Highs::run() is not safe to call concurrently on a shared instance,
      // and Highs has no defined copy semantics to clone an existing one.
      void
      build_separation_model_into(Highs& m)
      {
        ::highs::bilevel::util::hgs_param(m, util::SolverIntParam::PRESOLVE,
                                 IntValue(0), false);
        ::highs::bilevel::util::hgs_set_int_option(m, "simplex_strategy", 4);
        ModelBuilder::hpr(m, data_);
        // Relax integrality (else a bound "LP" is silently a full MIP solve
        // on mixed-integer instances); LP-relaxation bounds remain valid --
        // the relaxation contains every bilevel-feasible point.  One batched
        // range call: the per-column setter is O(num_col) inside HiGHS.
        // (profiling history: docs/separation_model_presolve.md)
        ::highs::bilevel::util::hgs_vtype_range(
            m, Index(0), data_.num_primal_vars - 1,
            ::highs::bilevel::util::hgs_continuous());
        ::highs::bilevel::util::hgs_update(m);
      }

      void
      setup_separation_model()
      {
        if (sep_ready_) return;
        sep_ready_ = true;
        // The bound LPs (optimize_over) differ only in the objective, and
        // every objective lives entirely in ONE block (Cix: primal HPR;
        // lambda: dual).  Keep two separate models -- a combined model makes
        // the simplex wander the objective-free block's degenerate subspace
        // (measurement: docs/separation_model_presolve.md).  Recipe:
        // presolve off + primal simplex, so hot starts survive objective
        // flips.
        build_separation_model_into(separation_model_);
        ::highs::bilevel::util::hgs_param(sep_dual_model_, util::SolverIntParam::PRESOLVE,
                               IntValue(0), false);
        ::highs::bilevel::util::hgs_set_int_option(sep_dual_model_, "simplex_strategy", 4);
        ModelBuilder::dual_lower_level(sep_dual_model_, data_, Index(0));

        // Mirror the main model's tightened DUAL column bounds onto the
        // dual-block separation model.  dual_lower_level builds sep_dual_model_
        // with the ORIGINAL [0, inf] dual bounds, so without this the dual
        // bound LPs (optimize_over on sep_dual_model_, and the SD/OBBT refiner)
        // would solve over a LOOSER polytope than the KKT model itself -- every
        // dual tightening derived for model_ would be invisible here.  The dual
        // columns are built by the SAME dual_lower_level in the SAME order,
        // sep_dual_model_ starting at 0 and model_ at first_dual_var_idx_, so
        // sep_dual column k maps 1:1 to model_ column first_dual_var_idx_ + k.
        // By the time setup_separation_model runs, model_ already carries, on
        // exactly those columns:
        //   * ll_presolve's dual-side zeroing (apply_dual_side: dead-row /
        //     released-bound / fixed-var dual ubs set to 0),
        //   * the committed lambda/mu-FBBT finite upper bounds
        //     (lambda_fbbt_commit), and
        //   * the Slater dual bounds (compute_slater_dual_bounds --apply,
        //     which runs before setup_separation_model in the solver).
        // Copying the bounds across imports all three at once.
        {
          const Index n_dual = data_.ll_num_primal_constraints +
                               data_.ll_num_var_with_lb + data_.ll_num_var_with_ub;
          for (Index k = 0; k < n_dual; ++k)
            {
              const Index src = first_dual_var_idx_ + k;
              ::highs::bilevel::util::hgs_lb(
                  sep_dual_model_, k, ::highs::bilevel::util::hgs_lb(model_, src));
              ::highs::bilevel::util::hgs_ub(
                  sep_dual_model_, k, ::highs::bilevel::util::hgs_ub(model_, src));
            }
          ::highs::bilevel::util::hgs_update(sep_dual_model_);
        }

        ensure_c_rows();

        // Presolve-once (default ON on this branch; HBS_SEP_PRESOLVE=0
        // disables): now that both models carry every bound tightening (primal
        // bound pins baked into data_; dual zeroing / FBBT / Slater mirrored
        // just above), presolve each ONCE and replace it by its reduced LP.
        // optimize_over then solves the reduced model and remaps each
        // directional objective through the model's affine map.
        static const bool sep_presolve_on =
          ::highs::bilevel::util::hbs_env_on("HBS_SEP_PRESOLVE", true);
        if (sep_presolve_on)
          {
            presolve_sep_model(separation_model_, sep_primal_amap_,
                               sep_primal_ps_active_);
            presolve_sep_model(sep_dual_model_, sep_dual_amap_,
                               sep_dual_ps_active_);
          }
      }

      // Presolve `m` once and, on a genuine reduction, REPLACE its model by the
      // reduced LP (cost zeroed + offset dropped -- optimize_over sets its own
      // per-call objective) and build the affine map from every original column
      // onto the reduced columns.  On anything other than a clean reduction
      // (no reduction / infeasible / empty / timeout / map-build failure) leave
      // `m` untouched and active=false, so optimize_over falls back to solving
      // the original model.  presolve() does not itself replace m's model, so
      // the fallback is always available until we passModel the reduced LP.
      void
      presolve_sep_model(Highs& m,
                         presolve::HighsPostsolveStack::AffinePrimalMap& amap,
                         bool& active)
      {
        active = false;
        const HighsInt orig_ncol = HighsInt(m.getNumCol());
        if (orig_ncol == 0) return;
        // SOUNDNESS: presolve here must be OBJECTIVE-INDEPENDENT, since
        // optimize_over re-solves the reduced model with a DIFFERENT
        // directional objective every call; an objective-dependent reduction
        // gives a wrong (too-tight) bound -> a McCormick cut that removes
        // the true optimum.  Two complementary guards:
        //  (1) Zero the objective (neutralizes cost-difference-keyed rules)
        //      and switch off the objective-driven rules that can be.
        //  (2) Disable the always-on rules that fire objective-dependently
        //      even at zero cost -- EmptyCol and DominatedCol -- via
        //      presolve_rule_off_allow_all.
        // (full rationale + observed incident: docs/separation_model_presolve.md)
        // HBS_SEP_DUPCOL_MERGE=1 restores the duplicate-column merge for A/B
        // (parsed once, used by both the rule mask and the merge option below).
        const bool dupcol_merge_on =
          ::highs::bilevel::util::hbs_env_on("HBS_SEP_DUPCOL_MERGE", false);
        {
          RealVector zeros((std::size_t)orig_ncol, Real(0.0));
          ::highs::bilevel::util::hgs_obj_coeffs(m, zeros);
          m.changeObjectiveOffset(0.0);
          HighsInt rule_off = (HighsInt(1) << kPresolveRuleForcingCol) |
                              (HighsInt(1) << kPresolveRuleDualFixing) |
                              (HighsInt(1) << kPresolveRuleColStuffing) |
                              (HighsInt(1) << kPresolveRuleEmptyCol) |
                              (HighsInt(1) << kPresolveRuleDominatedCol);
          //  (3) ParallelRowsAndCols must be off ENTIRELY (not just the
          //      duplicate-column merge): the rest of the rule produces a
          //      reduced model whose affine map returns a plausible-looking
          //      but WRONG value for a directional re-objective, yielding
          //      invalid McCormick facets.  HBS_SEP_DUPCOL_MERGE=1 restores
          //      the old behaviour for A/B.
          //      (post-mortem + measurements: docs/separation_model_presolve.md)
          if (!dupcol_merge_on)
            rule_off |= (HighsInt(1) << kPresolveRuleParallelRowsAndCols);
          m.setOptionValue("presolve_rule_off_allow_all", true);
          m.setOptionValue("presolve_rule_off", rule_off);
        }
        // build_separation_model_into left presolve OFF (for the warm-resolve
        // loop); turn it ON for this one-shot presolve, then ALWAYS back OFF
        // (below) so the per-objective re-solves keep their warm basis -- both
        // on the reduced model when we activate and on the original model when
        // we bail (else the fallback would needlessly re-presolve every call).
        ::highs::bilevel::util::hgs_param(m, util::SolverIntParam::PRESOLVE,
                                          IntValue(1), false);
        // Disable the duplicate-column MERGE for the separation models: a
        // merged parallel column cannot recover its directional objective
        // through the affine map, so facets get silently dropped and the
        // tree diverges.  Merge off = bit-identical cuts to the un-presolved
        // path.  HBS_SEP_DUPCOL_MERGE=1 restores the merge for A/B.
        // (measurements: docs/separation_model_presolve.md)
        m.setOptionValue("presolve_no_duplicate_col_merge", !dupcol_merge_on);
        const HighsStatus pstat = m.presolve();
        const HighsPresolveStatus pmodel = m.getModelPresolveStatus();
        ::highs::bilevel::util::hgs_param(m, util::SolverIntParam::PRESOLVE,
                                          IntValue(0), false);
        if (pstat != HighsStatus::kOk ||
            pmodel != HighsPresolveStatus::kReduced)
          return;
        // Map every original column; a directional objective supported only on
        // non-poisoned columns can then be pushed onto the reduced model.  With
        // the objective zeroed and the objective-dependent rules (incl. the
        // always-on EmptyCol/DominatedCol) disabled above, every surviving
        // fix-to-constant is feasibility-forced and hence valid for ANY
        // objective, so the map is trustworthy as-is (no poisoning needed).
        std::vector<HighsInt> cols(orig_ncol);
        std::iota(cols.begin(), cols.end(), HighsInt(0));
        if (!m.getPresolveAffinePrimalMap(cols, amap)) return;
        HighsLp reduced = m.getPresolvedLp();   // copy before passModel
        std::fill(reduced.col_cost_.begin(), reduced.col_cost_.end(), 0.0);
        reduced.offset_ = 0.0;
        reduced.bilevel_.pairs.clear();
        reduced.bilevel_.row_pairs.clear();
        reduced.integrality_.clear();
        reduced.bilevel_.sd_template = HighsLp::HighsSdTemplate();
        if (m.passModel(std::move(reduced)) != HighsStatus::kOk) return;
        ::highs::bilevel::util::hgs_param(m, util::SolverIntParam::PRESOLVE,
                                          IntValue(0), false);
        ::highs::bilevel::util::hgs_set_int_option(m, "simplex_strategy", 4);
        active = true;
      }

      // Push an original-space linear form `obj` through `amap` onto the
      // reduced columns:  a'x_orig = (out)'z + out_const.  Returns false iff
      // any support column is poisoned (non-affine recovery) -- the caller then
      // takes the sound no_bound fallback rather than a wrong bound.
      bool
      remap_form(const SparseVector& obj,
                 const presolve::HighsPostsolveStack::AffinePrimalMap& amap,
                 SparseVector& out, Real& out_const) const
      {
        std::map<Index, Real> acc;
        Real cst = Real(0.0);
        for (Count p = 0; p < obj.num_nonzeros(); ++p)
          {
            const Index j = obj.index(p);
            const Real  v = obj.value(p);
            auto it = amap.expr.find(j);
            if (it == amap.expr.end() || it->second.poisoned) return false;
            cst += v * it->second.constant;
            for (const auto& t : it->second.lin) acc[t.first] += v * t.second;
          }
        out = SparseVector();
        for (const auto& t : acc)
          if (t.second != Real(0.0)) out.add_entry(t.first, t.second);
        out_const = cst;
        return true;
      }

      // Affine map to hand optimize_over, or nullptr when the model still holds
      // its original (un-presolved) LP -> optimize_over uses the objective as-is.
      const presolve::HighsPostsolveStack::AffinePrimalMap* sep_primal_amap()
      {
        return sep_primal_ps_active_ ? &sep_primal_amap_ : nullptr;
      }
      const presolve::HighsPostsolveStack::AffinePrimalMap* sep_dual_amap()
      {
        return sep_dual_ps_active_ ? &sep_dual_amap_ : nullptr;
      }

      // ---------------------------------------------------------------------
      // -R root gate: what does the static SD block actually buy at the root?
      // ---------------------------------------------------------------------

      // (rows, cols) of the master model right now -- the mark
      // drop_sd_block rewinds to.
      std::pair<Index, Index>
      model_dims() const
      {
        return { Index(::highs::bilevel::util::hgs_num_constrs(model_)),
                 Index(::highs::bilevel::util::hgs_num_vars(model_)) };
      }

      // Remove the static SD block again: every row and column appended since
      // (first_row, first_col).  The z columns are the LAST columns and the
      // lin_sd/overestimator rows the LAST rows at this point (nothing else has
      // been added between), so the deletion shifts no index any other
      // structure holds -- complementarity pairs live on the primal/dual
      // columns that keep their positions.
      void
      drop_sd_block(Index first_row, Index first_col)
      {
        const Index nrow = ::highs::bilevel::util::hgs_num_constrs(model_);
        const Index ncol = ::highs::bilevel::util::hgs_num_vars(model_);
        if (nrow > first_row)
          ::highs::bilevel::util::hgs_check(
              model_.deleteRows((HighsInt)first_row, (HighsInt)(nrow - 1)),
              "deleteRows(sd-block)");
        if (ncol > first_col)
          ::highs::bilevel::util::hgs_check(
              model_.deleteCols((HighsInt)first_col, (HighsInt)(ncol - 1)),
              "deleteCols(sd-block)");
        z_index_of_link_.assign(data_.ll_num_primal_constraints, Index(-1));
        has_lin_sd_ = false;
      }

      // One-shot SD surrogate: keep the block's ROOT BOUND, throw the block
      // away.  Solve the plain LP relaxation once with the block in place and
      // aggregate its rows with their own LP duals.  Every z column is FREE
      // and zero-cost, so LP dual feasibility prices it out exactly -- the
      // z terms of the aggregate cancel identically, and what is left is a
      // single globally valid inequality over the original KKT columns that
      // supports the root LP optimum.  It is a nonnegative combination of
      // valid rows, so it is valid everywhere, not just at the root.
      //
      // What it gives up against the block: the overestimators sharpen as
      // branching tightens the boxes, while this row is frozen at the root
      // combination.  That is exactly the term measured NEGATIVE on the
      // families where the block hurts.
      //
      // Returns false (block left untouched) when the LP does not solve or
      // the z coefficients do not cancel to tolerance.
      bool
      aggregate_and_drop_sd_block(Index first_row, Index first_col,
                                  Real lp_budget)
      {
        // Corners are PURE BOX ARITHMETIC -- no LP solution enters them -- so
        // they are assembled before the auxiliary solve.  They are NOT added
        // to the aux model: being implied by the block already in it they
        // cannot change its optimal value, only which optimal basis the
        // simplex reaches, and seeding it with them measured 2.2 points of
        // geomean WORSE (c6-auxcorners-nosep-r270, 0.913 -> 0.935).
        const HighsLp& mlp = model_.getLp();
        const Index nrow = Index(::highs::bilevel::util::hgs_num_constrs(model_));
        const Index ncol = Index(::highs::bilevel::util::hgs_num_vars(model_));
        // REGIME CORNERS (HBS_SD_AGGREGATE_CORNERS, default on): the
        // dual-optimal row freezes ONE convex combination per link, chosen at
        // the root where OE2 binds -- so it carries the root level and can
        // never switch to the OE1 regime that collapses when branching drives
        // lambda_p to 0.  The block switches per link for free; a frozen row
        // cannot.  So also emit the two PURE-FAMILY aggregates,
        //     base(v) + sum_p OE_f,p(v) >= 0   for each facet family f,
        // each valid by the same substitution argument (any valid upper
        // estimate of z_p may replace it).  A family is only usable when
        // EVERY link has a facet of it -- one missing link leaves that z
        // unbounded above and the row vacuous, the coverage-gate rule again.
        std::vector<std::pair<std::vector<HighsInt>, std::pair<std::vector<double>, double>>>
            corner_rows;
        if (::highs::bilevel::util::hbs_env_on("HBS_SD_AGGREGATE_CORNERS", true))
          {
            // link -> its facet row of each family
            std::map<Index, std::map<int, Index>> facet_of;
            for (Index r = first_row + 1; r < nrow; ++r)
              {
                auto fit = sd_facet_family_.find(r);
                if (fit == sd_facet_family_.end()) continue;
                Index link = -1;
                for (HighsInt k = mlp.a_matrix_.start_[r];
                     k < mlp.a_matrix_.start_[r + 1]; ++k)
                  if (mlp.a_matrix_.index_[k] >= (HighsInt)first_col)
                    { link = mlp.a_matrix_.index_[k]; break; }
                if (link >= 0) facet_of[link][fit->second] = r;
              }
            std::vector<Index> zcols;
            for (Index c = first_col; c < ncol; ++c) zcols.push_back(c);

            // Assemble  base(v) + sum_p OE_{sel(p),p}(v) >= 0  for an
            // arbitrary per-link family selection.  Each facet row is stored
            // as  z_p + c_r . v <= u_r, i.e. z_p <= u_r - c_r . v, so
            // substituting it for z_p weakens the row and keeps it valid.
            auto assemble = [&](const std::map<Index, int>& sel) -> bool {
              IndexVector cb_idx; RealVector cb_val;
              build_sd_base_form(cb_idx, cb_val);
              std::map<Index, double> ccoef;
              for (Count k = 0; k < (Count)cb_idx.size(); ++k)
                ccoef[cb_idx[k]] += cb_val[k];
              double crhs = 0.0;
              for (Index zc : zcols)
                {
                  auto sit = sel.find(zc);
                  auto fit = facet_of.find(zc);
                  if (sit == sel.end() || fit == facet_of.end()) return false;
                  auto rit = fit->second.find(sit->second);
                  if (rit == fit->second.end()) return false;
                  const Index r = rit->second;
                  if (std::abs(mlp.row_upper_[r]) >= kHighsInf) return false;
                  crhs -= mlp.row_upper_[r];
                  for (HighsInt k = mlp.a_matrix_.start_[r];
                       k < mlp.a_matrix_.start_[r + 1]; ++k)
                    if (mlp.a_matrix_.index_[k] < (HighsInt)first_col)
                      ccoef[mlp.a_matrix_.index_[k]] -= mlp.a_matrix_.value_[k];
                }
              std::vector<HighsInt> ci;
              std::vector<double> cv;
              for (const auto& [c, v] : ccoef)
                if (std::abs(v) > 1e-11)
                  { ci.push_back((HighsInt)c); cv.push_back(v); }
              if (ci.empty()) return false;
              corner_rows.push_back({ci, {cv, crhs}});
              return true;
            };

            // One PURE row per facet family: 1/2 are the two opposite
            // McCormick corners of z_p = lambda_p*(C_p x), 3/4 the
            // complementarity-substituted C1/C2 estimating the same z_p
            // through lambda_p*(D_p y).  A family missing on even ONE link
            // gives no row -- that z stays unbounded above and the row is
            // vacuous.  A per-link fallback to another family was implemented
            // and measured to fire on NOTHING: families are all-or-nothing per
            // instance here, not partial (2AP05-17: 25 z columns, 25 with a
            // facet, 25 tagged facet rows -- exactly one family present).
            for (int fam : {1, 2, 3, 4})
              {
                std::map<Index, int> sel;
                for (Index zc : zcols) sel[zc] = fam;
                assemble(sel);
              }
          }


        // The corners are NOT appended to the aux model.  They are implied by
        // the block that is already in it, so they cannot change its optimal
        // value -- only which optimal basis the simplex reaches, hence which
        // dual certificate is extracted.  Measured (c6-auxcorners-nosep-r270):
        // seeding the aux LP with them costs 2.2 points of geomean over the
        // 270 (0.913 -> 0.935), harmful bucket 0.25 -> 0.29.  Steering the
        // basis toward the regimes gives a WORSE certificate than leaving the
        // simplex alone.
        HighsLp lp = model_.getLp();
        lp.bilevel_.pairs.clear();
        lp.bilevel_.row_pairs.clear();
        lp.bilevel_.sd_template = HighsLp::HighsSdTemplate();
        lp.integrality_.clear();
        Highs h;
        h.setOptionValue("output_flag", false);
        // Presolve ON, unlike the Kelley loop's house rule: this is a SINGLE
        // solve with no warm basis to protect, and on the big KKT LPs the
        // reduction is the difference between 23 s and a fraction of it
        // (neos-934278_0_100).  Duals come back postsolved into the original
        // row space, which is what the aggregation indexes.
        h.setOptionValue("presolve",
                         ::highs::bilevel::util::hbs_env_on(
                             "HBS_SD_AGGREGATE_PRESOLVE", true) ? "on" : "off");
        h.setOptionValue("threads", 1);
        // Budgeted: this LP is pure setup, outside the -t accounting, and on
        // a KKT model whose own root LP costs seconds it can dominate the
        // solve.  Out of budget -> keep the block, which is the status quo.
        if (lp_budget > Real(0)) h.setOptionValue("time_limit", (double)lp_budget);
        h.passModel(lp);
        if (h.run() != HighsStatus::kOk ||
            h.getModelStatus() != HighsModelStatus::kOptimal)
          {
            std::cout << "[sd-aggregate] aux LP not optimal ("
                      << h.modelStatusToString(h.getModelStatus())
                      << "); block kept\n";
            return false;
          }
        const std::vector<double>& rdual = h.getSolution().row_dual;
        if (Index(rdual.size()) != nrow) return false;

        // Aggregate  sum_i y_i * a_i' x >= sum_i y_i * rhs_i, taking each
        // row's lower bound when y_i > 0 and its upper bound when y_i < 0
        // (the side the multiplier's sign makes valid).
        std::vector<double> agg(ncol, 0.0);
        double rhs = 0.0;
        for (Index r = first_row; r < nrow; ++r)
          {
            const double y = rdual[r];
            if (std::abs(y) <= 1e-12) continue;
            const double side = y > 0 ? mlp.row_lower_[r] : mlp.row_upper_[r];
            if (std::abs(side) >= kHighsInf) return false;
            rhs += y * side;
            for (HighsInt k = mlp.a_matrix_.start_[r];
                 k < mlp.a_matrix_.start_[r + 1]; ++k)
              agg[mlp.a_matrix_.index_[k]] += y * mlp.a_matrix_.value_[k];
          }

        // The z terms must leave the aggregate.  A FREE zero-cost column is
        // priced out exactly by dual feasibility, so the default path cancels
        // to rounding error; any residual is charged to the rhs against the
        // column's own box, and only an unbounded residual is unusable.
        double scale = std::abs(rhs);
        for (Index c = 0; c < first_col; ++c)
          scale = std::max(scale, std::abs(agg[c]));
        double zresid = 0.0;
        for (Index c = first_col; c < ncol; ++c)
          {
            const double a = agg[c];
            if (std::abs(a) <= 1e-7 * std::max(1.0, scale)) continue;
            const double worst = a > 0 ? mlp.col_upper_[c] : mlp.col_lower_[c];
            if (std::abs(worst) >= kHighsInf)
              { zresid = std::max(zresid, std::abs(a)); continue; }
            rhs -= a * worst;
          }
        if (zresid > 0.0)
          {
            std::cout << "[sd-aggregate] z coefficients did not cancel "
                         "(residual " << zresid << "); block kept\n";
            return false;
          }

        std::vector<HighsInt> inds;
        std::vector<double> vals;
        for (Index c = 0; c < first_col; ++c)
          if (std::abs(agg[c]) > 1e-11)
            { inds.push_back((HighsInt)c); vals.push_back(agg[c]); }
        const bool vacuous = inds.empty();
        if (vacuous)
          // VACUOUS: no block row carries a dual, so the block does not move
          // the root LP and there is no aggregated row to build.  The regime
          // corners do NOT depend on the duals -- they are pure box
          // arithmetic -- so they are still emitted below.  (This used to
          // return here, which left 137 of the 270 instances with the block
          // dropped and nothing put back.)
          std::cout << "[sd-aggregate] vacuous (block does not move the root "
                       "LP); no aux-LP row\n";
        drop_sd_block(first_row, first_col);
        if (!vacuous)
          ::highs::bilevel::util::hgs_check(
              model_.addRow(rhs, kHighsInf, (HighsInt)inds.size(), inds.data(),
                            vals.data()),
              "addRow(sd-aggregate)");
        for (auto& cr : corner_rows)
          ::highs::bilevel::util::hgs_check(
              model_.addRow(cr.second.second, kHighsInf,
                            (HighsInt)cr.first.size(), cr.first.data(),
                            cr.second.first.data()),
              "addRow(sd-aggregate-corner)");
        if (!corner_rows.empty())
          std::cout << "[sd-aggregate] + " << (long long) corner_rows.size()
                    << " pure-family regime corner row(s)\n";
        if (vacuous) return true;
        std::cout << "[sd-aggregate] block replaced by 1 dual-aggregated row ("
                  << inds.size() << " nonzeros)\n";
        return true;
      }

      // HBS_SD_AGGREGATE=2 (root-aggregation mode): install the mapped SD
      // template as PURE BOOKKEEPING -- no z column, no lin_sd row, no
      // overestimator touches model_.  remapSdTemplate pushes the forms
      // through the affine postsolve map, and HighsSdRootAggregate rebuilds
      // the z-block in PRESOLVED space at the root, solves it once warm from
      // the root basis, and pools the dual-aggregated row + regime corners
      // as cuts.  Against mode 1 this pays presolve and the root-scale LP
      // ONCE instead of twice, at the price of deriving the certificate on
      // the presolved model (a different, to-be-measured cut).
      //
      // The per-link corner data mirrors exactly what the mode-1 builders
      // consume (prepare_sd_corners must have run): expr box = [Cix-, Cix+],
      // u box = [lam-, lam+], and -- when HBS_R_COMPL_OES=1, its default --
      // the compl-substituted form  z_i = b_i*lambda_i - lambda_i*(D_i y)
      // with the box of D_i y.  All boxes are ORIGINAL-space; the mip-side
      // builder recomputes presolved-space boxes and intersects.
      void
      setup_sd_aggregate_root_template()
      {
        ensure_c_rows();

        HighsLp::HighsSdTemplate t;
        t.presolve_transform = true;
        t.aggregate_root = true;
        t.base_const = Real(0.0);
        {
          IndexVector base_idx;
          RealVector base_val;
          build_sd_base_form(base_idx, base_val);
          t.base_index.assign(base_idx.begin(), base_idx.end());
          t.base_value.assign(base_val.begin(), base_val.end());
        }

        const bool with_compl = r_compl_oes() == 1;
        std::vector<SparseVector> D_rows;
        RealVector b_of;
        if (with_compl)
          {
            D_rows = build_d_rows();
            b_of = b_of_vector();
          }

        Count links = 0;
        for (Index p = 0; p < data_.ll_num_primal_constraints; ++p)
          {
            const SparseVector& C_i = C_rows_for_primal_var_idxs_[p];
            if (C_i.num_nonzeros() == 0) continue;
            HighsLp::HighsSdLink lk;
            lk.u_col = (HighsInt)(data_.num_primal_vars + p);
            lk.expr_index.assign(C_i.indices().begin(), C_i.indices().end());
            lk.expr_value.assign(C_i.values().begin(), C_i.values().end());
            lk.expr_lb = vi_cix_minus_[p];
            lk.expr_ub = vi_cix_plus_[p];
            lk.u_lb = vi_lam_lo_[p];
            lk.u_ub = vi_lam_hi_[p];
            if (with_compl)
              {
                lk.has_compl_form = true;
                lk.compl_b = b_of[p];
                lk.expr2_index.assign(D_rows[p].indices().begin(),
                                      D_rows[p].indices().end());
                lk.expr2_value.assign(D_rows[p].values().begin(),
                                      D_rows[p].values().end());
                Real vlo = Real(0.0), vhi = Real(0.0);
                cix_box_bounds(D_rows[p], vlo, vhi);
                lk.expr2_lb = vlo;
                lk.expr2_ub = vhi;
              }
            t.links.push_back(std::move(lk));
            ++links;
          }

        ::highs::bilevel::util::hgs_check(model_.setSdTemplate(t),
                                          "setSdTemplate(aggregate-root)");
        std::cout << "[sd-root-agg] template installed: " << (long long)links
                  << " links, compl forms "
                  << (with_compl ? "on" : "off") << "\n";
      }

      Count
      add_initial_first_overestimators(bool initial_lambda_bounds, Count threads = 1)
      {
        return add_first_oes_to(model_, initial_lambda_bounds, threads);
      }

      Count
      add_initial_second_overestimators()
      {
        return add_second_oes_to(model_);
      }

      // First pass of add_first_oes_to: max(C_i x) over the UL-feasible
      // polytope, one independent LP per lower-level row.  Each row's bound
      // is independent, so this parallelizes cleanly: split [0, n_ll) into
      // `threads` chunks, each on its OWN separation-model copy
      // (Highs::run() is not safe to call concurrently on a shared instance;
      // Highs has no defined copy semantics, hence fresh independent builds).
      // (bottleneck profile: docs/separation_model_presolve.md)
      void
      first_oes_cix_plus_pass(Index n_ll, Count threads)
      {
        // Already filled by prepare_sd_corners (the coverage gate): reusing it
        // is what keeps the gate from doubling the OBBT bound LPs.
        if (sd_corners_ready_) return;
        if (r_box_bounds())
          {
            for (Index p = 0; p < n_ll; ++p)
              {
                const SparseVector& C_i = C_rows_for_primal_var_idxs_[p];
                if (C_i.num_nonzeros() == 0) continue;
                Real lo = Real(0.0), hi = Real(0.0);
                cix_box_bounds(C_i, lo, hi);
                vi_cix_plus_[p] = hi;
              }
            return;
          }
        const Count nthreads =
          std::max(Count(1), std::min(threads, Count(std::max(Index(1), n_ll))));
        // Shared, read-only after setup: the affine map for the (possibly
        // presolved) primal HPR.  Every worker's model is the SAME reduced LP,
        // so they all remap through this one map.
        const presolve::HighsPostsolveStack::AffinePrimalMap* pamap =
          sep_primal_amap();
        auto run_chunk = [&](Highs& model, Index lo, Index hi)
          {
            for (Index p = lo; p < hi; ++p)
              {
                const SparseVector& C_i = C_rows_for_primal_var_idxs_[p];
                if (C_i.num_nonzeros() != 0)
                  vi_cix_plus_[p] = optimize_over(model, C_i,
                                                    ::highs::bilevel::util::hgs_maximize(),
                                                    /*primal_hpr=*/true, pamap);
              }
          };
        if (nthreads <= 1)
          {
            run_chunk(separation_model_, 0, n_ll);
            return;
          }
        // One independent HPR-model copy per extra worker (main thread reuses
        // separation_model_ for the last chunk).  When presolve is active,
        // separation_model_ already holds the REDUCED LP -- copy that (not a
        // fresh original build) so the workers solve the same reduced model the
        // shared map was built against.
        std::deque<Highs> workers(nthreads - 1);
        for (Highs& w : workers)
          {
            ::highs::bilevel::util::hgs_init(w);
            if (sep_primal_ps_active_)
              {
                w.passModel(separation_model_.getLp());
                ::highs::bilevel::util::hgs_param(w, util::SolverIntParam::PRESOLVE,
                                                  IntValue(0), false);
                ::highs::bilevel::util::hgs_set_int_option(w, "simplex_strategy", 4);
              }
            else
              build_separation_model_into(w);
          }
        const Index chunk = (n_ll + nthreads - 1) / nthreads;
        std::vector<std::thread> pool;
        pool.reserve(nthreads - 1);
        for (Count t = 0; t < nthreads - 1; ++t)
          {
            const Index lo = Index(t) * chunk;
            const Index hi = std::min(n_ll, lo + chunk);
            if (lo < hi) pool.emplace_back(run_chunk, std::ref(workers[t]), lo, hi);
          }
        const Index lo = Index(nthreads - 1) * chunk;
        run_chunk(separation_model_, lo, n_ll);
        for (std::thread& th : pool) th.join();
        // The workers die with this deque; their obj_prev_nz_idx_ entries are
        // keyed by address and MUST go with them, or a later Highs allocated
        // at a reused address would be treated as already-reset (first_touch
        // false) and solve with the HPR's baked-in leader objective on top.
        {
          std::lock_guard<std::mutex> lock(obj_prev_nz_idx_mutex_);
          for (Highs& w : workers) obj_prev_nz_idx_.erase(&w);
        }
      }

      // Model column of link p's z, or -1 if that link has no z (empty C_i,
      // so it contributes no bilinear term and never enters lin_sd).
      // Replaces the old "first_aux + p" identity assumption.
      Index
      z_col(Index p) const
      {
        return (p >= 0 && p < (Index) z_index_of_link_.size())
                 ? z_index_of_link_[p] : Index(-1);
      }

      // Row-wise cache of the coupling matrix C, keyed by lower-level row.
      // Lives here rather than inside setup_separation_model() because it is
      // plain model data, not separation state: HBS_R_BOXBOUNDS builds the
      // overestimators without ever constructing a separation model, and the
      // first version of that path core-dumped on an empty cache.
      // Idempotent -- adding the entries twice would double every coefficient.
      void
      ensure_c_rows()
      {
        if (!C_rows_for_primal_var_idxs_.empty()) return;
        C_rows_for_primal_var_idxs_.resize(data_.ll_num_primal_constraints);
        for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
          {
            Index row = data_.C.row(p);
            Index col = data_.C.col(p);
            Real  val = data_.C.value(p);
            Index ll_pos = row - data_.ul_num_primal_constraints;
            C_rows_for_primal_var_idxs_[ll_pos].add_entry(col, val);
          }
      }

      // HBS_R_BOXBOUNDS=1: build the -R overestimator block from the column
      // bounds already committed to model_ instead of from the OBBT bound
      // LPs -- zero LPs at install.  SOUND: the box bounds are only ever
      // LOOSER than OBBT's, so every facet built from them stays valid.
      // (motivation + measurements: docs/sd_lazy_modes.md)
      static bool
      r_box_bounds()
      {
        // DEFAULT ON; =0 restores the OBBT sweep
        static const bool v =
          ::highs::bilevel::util::hbs_env_on("HBS_R_BOXBOUNDS", true);
        return v;
      }

      // Interval bounds of C_i x over the model's column box.  Mirrors the
      // accumulation HighsProductMcCormickCuts does on the live domain, and
      // saturates the same way so one unbounded term does not produce a NaN.
      void
      cix_box_bounds(const SparseVector& C_i, Real& lo, Real& hi) const
      {
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        lo = Real(0.0);
        hi = Real(0.0);
        for (Count e = 0; e < C_i.num_nonzeros(); ++e)
          {
            const Real a = C_i.value(e);
            if (a == Real(0.0)) continue;   // 0 * inf would be NaN
            const Index c  = C_i.index(e);
            const Real  cl = ::highs::bilevel::util::hgs_lb(model_, c);
            const Real  cu = ::highs::bilevel::util::hgs_ub(model_, c);
            const Real lo_t = a > Real(0.0) ? a * cl : a * cu;
            const Real hi_t = a > Real(0.0) ? a * cu : a * cl;
            lo = (lo <= -inf || lo_t <= -inf) ? -inf : lo + lo_t;
            hi = (hi >=  inf || hi_t >=  inf) ?  inf : hi + hi_t;
          }
      }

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
      first_uncovered_sd_link(bool initial_lambda_bounds) const
      {
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        const Index n_ll = data_.ll_num_primal_constraints;
        for (Index p = 0; p < n_ll; ++p)
          {
            // Only links that would actually enter lin_sd can make it vacuous.
            if (p >= (Index) C_rows_for_primal_var_idxs_.size()) break;
            if (C_rows_for_primal_var_idxs_[p].num_nonzeros() == 0) continue;
            // OE1 (add_first_oes_to): needs a finite max C_i x, and a finite
            // lambda lower corner unless the caller supplies lambda bounds.
            const bool have1 =
              vi_cix_plus_[p] < inf
              && (initial_lambda_bounds || vi_lam_lo_[p] > -inf);
            // OE2 (add_second_oes_to): needs a finite lambda upper corner and
            // a finite min C_i x.
            const bool have2 = vi_lam_hi_[p] < inf && vi_cix_minus_[p] > -inf;
            if (!have1 && !have2) return p;   // early dropout: one is enough
          }
        return Index(-1);
      }

      // Fill the four corner arrays ONCE, using exactly the sources the
      // builders use, so the gate decides on the same numbers that would be
      // built from and the builders do not repeat the work (which under OBBT
      // means repeating the bound LPs).
      void
      prepare_sd_corners(bool initial_lambda_bounds, Count threads)
      {
        ensure_c_rows();
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        const Index n_ll = data_.ll_num_primal_constraints;
        vi_cix_plus_.assign(n_ll, Real(0.0));
        vi_lam_lo_.assign(n_ll, Real(0.0));
        vi_lam_hi_.assign(n_ll, inf);
        vi_cix_minus_.assign(n_ll, Real(0.0));

        first_oes_cix_plus_pass(n_ll, threads);          // -> vi_cix_plus_

        for (Index p = 0; p < n_ll; ++p)
          {
            const SparseVector& C_i = C_rows_for_primal_var_idxs_[p];
            if (C_i.num_nonzeros() == 0) continue;
            const Index dual_idx = data_.num_primal_vars + p;

            if (!initial_lambda_bounds)
              {
                SparseVector lv;
                lv.add_entry(Index(p), Real(1.0));
                vi_lam_lo_[p] =
                  r_box_bounds()
                    ? Real(::highs::bilevel::util::hgs_lb(model_, dual_idx))
                    : optimize_over(sep_dual_model_, lv,
                                    ::highs::bilevel::util::hgs_minimize(),
                                    /*primal_hpr=*/false, sep_dual_amap());
              }

            SparseVector lv2;
            lv2.add_entry(Index(p), Real(1.0));
            Real lami_plus = derived_lambda_ub(p);
            if (lami_plus < Real(0))
              lami_plus =
                r_box_bounds()
                  ? Real(::highs::bilevel::util::hgs_ub(model_, dual_idx))
                  : optimize_over(sep_dual_model_, lv2,
                                  ::highs::bilevel::util::hgs_maximize(),
                                  /*primal_hpr=*/false, sep_dual_amap());
            vi_lam_hi_[p] = lami_plus;

            if (r_box_bounds())
              {
                Real hi = Real(0.0);
                cix_box_bounds(C_i, vi_cix_minus_[p], hi);
              }
            else
              vi_cix_minus_[p] =
                optimize_over(separation_model_, C_i,
                              ::highs::bilevel::util::hgs_minimize(),
                              /*primal_hpr=*/true, sep_primal_amap());
          }
        sd_corners_ready_ = true;
      }

      // Parametrized OE builders (shared by -R and the auto-SD probe).
      // Besides adding the overestimator rows to the target model, the
      // per-row bound data (Cix+/-, lambda-/+) is retained in members so
      // the projected z-free SD cut can be assembled afterwards.
      Count
      add_first_oes_to(Highs& m, bool initial_lambda_bounds, Count threads = 1)
      {
        ensure_c_rows();
        Count first_oes = 0;
        const Index n_ll = data_.ll_num_primal_constraints;
        if (!sd_corners_ready_)
          {
            vi_cix_plus_.assign(n_ll, Real(0.0));
            vi_lam_lo_.assign(n_ll, Real(0.0));
          }

        first_oes_cix_plus_pass(n_ll, threads);

        for (Index p = 0; p < n_ll; ++p)
          {
            const SparseVector& C_i = C_rows_for_primal_var_idxs_[p];
            if (C_i.num_nonzeros() == 0) continue;

            Real Cix_plus    = vi_cix_plus_[p];
            Index dual_idx   = data_.num_primal_vars + p;

            // The OE1 facet  z <= Cix_plus*lam + lam_lo*(C_i x)
            // - lam_lo*Cix_plus  needs BOTH corners finite; an unbounded
            // bound LP means the facet does not exist -- skip the row
            // (omitting an overestimator only loosens the relaxation).
            if (Cix_plus >= ::highs::bilevel::util::hgs_infinity()) continue;

            SparseVector oe;
            Real rhs = Real(0.0);

            const Index zc = z_col(p);
            if (zc < 0) continue;   // no z for this link -> no facet to write
            oe.add_entry(zc, Real(1.0));

            if (Cix_plus != 0)
              oe.add_entry_with_tolerance(dual_idx, -Cix_plus);

            if (!initial_lambda_bounds)
              {
                // Dual-block model: its variables start at 0, so the dual
                // index drops the primal offset.
                SparseVector lv;
                lv.add_entry(dual_idx - data_.num_primal_vars, Real(1.0));
                Real lami_minus =
                  sd_corners_ready_
                    ? vi_lam_lo_[p]
                    : (r_box_bounds()
                         ? Real(::highs::bilevel::util::hgs_lb(model_, dual_idx))
                         : optimize_over(sep_dual_model_, lv,
                                         ::highs::bilevel::util::hgs_minimize(),
                                         /*primal_hpr=*/false, sep_dual_amap()));
                vi_lam_lo_[p] = lami_minus;
                // Unbounded-below lambda LP (should not happen for lambda
                // >= 0, but optimize_over now reports it sense-correctly
                // as -inf): no finite corner, no facet.
                if (lami_minus <= -::highs::bilevel::util::hgs_infinity())
                  continue;
                if (lami_minus != 0)
                  for (Count e = 0; e < C_i.num_nonzeros(); ++e)
                    oe.add_entry_with_tolerance(C_i.index(e),
                                               -lami_minus * C_i.value(e));
                rhs = -lami_minus * Cix_plus;
              }

            ::highs::bilevel::util::hgs_add_constr(m, oe.num_nonzeros(), oe.indices(), oe.values(),
                        ::highs::bilevel::util::hgs_less_equal(), rhs);
            if (&m == &model_)
              sd_facet_family_[Index(
                  ::highs::bilevel::util::hgs_num_constrs(m) - 1)] = 1;
            ++first_oes;
          }
        return first_oes;
      }

      Count
      add_second_oes_to(Highs& m)
      {
        ensure_c_rows();
        Count second_oes = 0;
        const Index n_ll = data_.ll_num_primal_constraints;
        if (!sd_corners_ready_)
          {
            vi_lam_hi_.assign(n_ll, ::highs::bilevel::util::hgs_infinity());
            vi_cix_minus_.assign(n_ll, Real(0.0));
          }
        for (Index p = 0; p < n_ll; ++p)
          {
            Index dual_idx = data_.num_primal_vars + p;
            // Dual-block model: variables start at 0 (no primal offset).
            SparseVector lv;
            lv.add_entry(Index(p), Real(1.0));
            // Skip the max-lambda LP when a closed-form bound exists for this
            // row (see derived_lambda_ub()): it cannot be tighter.
            Real lami_plus = derived_lambda_ub(p);
            if (sd_corners_ready_)
              lami_plus = vi_lam_hi_[p];      // cached by the coverage gate
            else if (lami_plus >= Real(0))
              ++lambda_obbt_skipped_;
            else if (r_box_bounds())
              // The column already carries the tightest bound any of the
              // pre-B&B tighteners proved; where none did it is +inf and the
              // facet correctly does not exist.
              lami_plus = Real(::highs::bilevel::util::hgs_ub(model_, dual_idx));
            else
              lami_plus = optimize_over(sep_dual_model_, lv,
                                         ::highs::bilevel::util::hgs_maximize(),
                                         /*primal_hpr=*/false, sep_dual_amap());
            vi_lam_hi_[p] = lami_plus;

            const SparseVector& C_i = C_rows_for_primal_var_idxs_[p];
            if (lami_plus == ::highs::bilevel::util::hgs_infinity() || C_i.num_nonzeros() == 0)
              continue;

            SparseVector oe;
            const Index zc = z_col(p);
            if (zc < 0) continue;   // no z for this link -> no facet to write
            oe.add_entry(zc, Real(1.0));

            if (lami_plus != 0)
              for (Count e = 0; e < C_i.num_nonzeros(); ++e)
                oe.add_entry_with_tolerance(C_i.index(e), -lami_plus * C_i.value(e));

            Real Cix_minus;
            if (sd_corners_ready_)
              Cix_minus = vi_cix_minus_[p];   // cached by the coverage gate
            else if (r_box_bounds())
              {
                Real hi = Real(0.0);
                cix_box_bounds(C_i, Cix_minus, hi);
              }
            else
              Cix_minus = optimize_over(separation_model_, C_i,
                                        ::highs::bilevel::util::hgs_minimize(),
                                        /*primal_hpr=*/true, sep_primal_amap());
            vi_cix_minus_[p] = Cix_minus;
            // Same finite-corner rule as the lami_plus guard above: an
            // unbounded min C_i x (-inf) means the OE2 facet does not exist.
            if (Cix_minus <= -::highs::bilevel::util::hgs_infinity()) continue;
            if (Cix_minus != 0)
              oe.add_entry_with_tolerance(dual_idx, -Cix_minus);

            Real rhs = -lami_plus * Cix_minus;
            ::highs::bilevel::util::hgs_add_constr(m, oe.num_nonzeros(), oe.indices(), oe.values(),
                        ::highs::bilevel::util::hgs_less_equal(), rhs);
            if (&m == &model_)
              sd_facet_family_[Index(
                  ::highs::bilevel::util::hgs_num_constrs(m) - 1)] = 2;
            ++second_oes;
          }
        return second_oes;
      }

      // HBS_R_COMPL_OES=1 (default): add the COMPLEMENTARITY-substituted
      // overestimators alongside the two classic McCormick ones.
      //
      // At every bilevel-feasible point row i gives C_i x = b_i - D_i y
      // (+- s_i with lambda_i*s_i = 0), so
      //     z_i = lambda_i*(C_i x) = b_i*lambda_i - lambda_i*(D_i y).
      // With u = lambda_i over [ulo,uhi] and v = D_i y over [vlo,vhi], the
      // two McCormick LOWER facets of u*v give
      //     C1:  z_i <= (b_i - vlo)*u - ulo*v + ulo*vlo     (needs ulo, vlo)
      //     C2:  z_i <= (b_i - vhi)*u - uhi*v + uhi*vhi     (needs uhi, vhi)
      // These estimate the SAME term z_i as the classic facets (so they may
      // be added alongside them per link; more valid upper bounds on the
      // same z_i is monotone).  NB the same substitution in the LAZY
      // separator (HIGHS_SD_COMPL_CANDS) remains gated off -- root cause open.
      // (why C1 pays on -R families, default-on evidence, lazy-candidate
      //  incident: docs/sd_lazy_modes.md)
      Count
      add_compl_oes_to(Highs& m)
      {
        ensure_c_rows();
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        const Index n_ll = data_.ll_num_primal_constraints;

        std::vector<SparseVector> D_rows = build_d_rows();
        RealVector b_of = b_of_vector();

        Count added = 0;
        for (Index p = 0; p < n_ll; ++p)
          {
            // Only links that carry a z in lin_sd: add_linearized_sd_to gives
            // z_p a coefficient exactly when C_p is nonzero.
            if (C_rows_for_primal_var_idxs_[p].num_nonzeros() == 0) continue;
            const Index zc = z_col(p);
            if (zc < 0) continue;   // no z for this link -> no facet to write

            const Index dual_idx = data_.num_primal_vars + p;
            const Real  b        = b_of[p];
            const SparseVector& D_i = D_rows[p];

            // v = D_i y over the model's column box.  Empty D_i gives
            // vlo = vhi = 0, where z_i = b_i*lambda_i is EXACT (no
            // overestimation error at all).
            Real vlo = Real(0.0), vhi = Real(0.0);
            cix_box_bounds(D_i, vlo, vhi);

            // The lambda corners: whatever the column already proves.  These
            // are the same values the classic builders consume, so the two
            // facet families stay consistent.
            const Real ulo = ::highs::bilevel::util::hgs_lb(m, dual_idx);
            const Real uhi = ::highs::bilevel::util::hgs_ub(m, dual_idx);

            // C1: z <= (b - vlo)*u - ulo*v + ulo*vlo
            //
            // DOMINANCE MERGE (ulo == 0, the usual case): C1 collapses to
            // z <= (b - vlo)*lambda and the classic A2 facet to
            // z <= Cix_plus*lambda; with lambda >= 0 the smaller coefficient
            // implies the larger, so emit only the winner.  Presolve cannot
            // rescue this (the implication needs the sign of lambda).
            // (measurement: docs/sd_lazy_modes.md)
            const bool lambda_only = (ulo == Real(0.0));
            const Real a2_coeff =
              (p < (Index) vi_cix_plus_.size()) ? vi_cix_plus_[p] : inf;
            const bool c1_dominated =
              lambda_only && a2_coeff < inf && (b - vlo) >= a2_coeff;
            if (c1_dominated) ++compl_dominated_;
            if (!c1_dominated && ulo > -inf && vlo > -inf)
              {
                SparseVector oe;
                oe.add_entry(zc, Real(1.0));
                oe.add_entry_with_tolerance(dual_idx, -(b - vlo));
                if (ulo != Real(0.0))
                  for (Count e = 0; e < D_i.num_nonzeros(); ++e)
                    oe.add_entry_with_tolerance(D_i.index(e),
                                                ulo * D_i.value(e));
                ::highs::bilevel::util::hgs_add_constr(
                    m, oe.num_nonzeros(), oe.indices(), oe.values(),
                    ::highs::bilevel::util::hgs_less_equal(), ulo * vlo);
                if (&m == &model_)
                  sd_facet_family_[Index(
                      ::highs::bilevel::util::hgs_num_constrs(m) - 1)] = 3;
                ++added;
              }

            // C2: z <= (b - vhi)*u - uhi*v + uhi*vhi
            if (uhi < inf && vhi < inf)
              {
                SparseVector oe;
                oe.add_entry(zc, Real(1.0));
                oe.add_entry_with_tolerance(dual_idx, -(b - vhi));
                if (uhi != Real(0.0))
                  for (Count e = 0; e < D_i.num_nonzeros(); ++e)
                    oe.add_entry_with_tolerance(D_i.index(e),
                                                uhi * D_i.value(e));
                ::highs::bilevel::util::hgs_add_constr(
                    m, oe.num_nonzeros(), oe.indices(), oe.values(),
                    ::highs::bilevel::util::hgs_less_equal(), uhi * vhi);
                if (&m == &model_)
                  sd_facet_family_[Index(
                      ::highs::bilevel::util::hgs_num_constrs(m) - 1)] = 4;
                ++added;
              }
          }
        return added;
      }

      Count compl_dominated() const { return compl_dominated_; }

      Count
      add_initial_compl_overestimators()
      {
        return add_compl_oes_to(model_);
      }

      // HBS_R_COMPL_OES=2: add the complementarity facets ON VIOLATION only
      // -- root Kelley loop (same shape as add_root_sd_cuts_kelley), rows
      // added to BOTH the side copy (progress) and model_ (reach the solve)
      // BEFORE the MIP starts, so nothing must survive a presolve remap.
      // The budget cap below is LOAD-BEARING: the loop runs outside the -t
      // accounting, so without it it is pure additional wall clock.
      // (why root-loop-not-in-tree + harness-kill measurements: docs/sd_lazy_modes.md)
      Count
      add_compl_oes_lazy(Count threads = 1, Real time_limit = Real(0))
      {
        static const int max_rounds =
          ::highs::bilevel::util::hbs_env_int("HBS_R_COMPL_ROUNDS", 5);
        // Same shape as the auto-SD probe's cap: a small fraction of the
        // solve, with a floor so tiny time limits still allow one round.
        const Real budget = [&] {
          if (const char* p = std::getenv("HBS_R_COMPL_TL")) return Real(std::atof(p));
          return time_limit > Real(0)
                   ? std::max(Real(2.0), Real(0.05) * time_limit)
                   : Real(10.0);
        }();
        const auto t_start = std::chrono::steady_clock::now();
        auto elapsed = [&] {
          return std::chrono::duration<Real>(std::chrono::steady_clock::now()
                                             - t_start).count();
        };
        const bool log =
          ::highs::bilevel::util::hbs_env_on("HBS_R_COMPL_LOG", false);

        ensure_c_rows();
        const Real inf  = ::highs::bilevel::util::hgs_infinity();
        const Index n_ll = data_.ll_num_primal_constraints;

        std::vector<SparseVector> D_rows = build_d_rows();
        RealVector b_of = b_of_vector();

        Highs side;
        ::highs::bilevel::util::hgs_init(side);
        side.passModel(model_.getModel());
        ::highs::bilevel::util::hgs_clear_compl_data(side);
        ::highs::bilevel::util::hgs_param(side, util::SolverIntParam::NUM_THREADS,
                                          IntValue(threads), false);
        ::highs::bilevel::util::hgs_param(side, util::SolverIntParam::OUTPUT_FLAG,
                                          IntValue(0), false);

        Count added = 0;
        for (int round = 0; round < max_rounds; ++round)
          {
            const Real left = budget - elapsed();
            if (left <= Real(0))
              {
                if (log)
                  std::cerr << "[r-compl] budget " << budget
                            << "s exhausted after round " << round
                            << " -- stopping with " << added << " facets\n";
                break;
              }
            // Cap the individual solve too: one slow LP must not blow the
            // whole budget. A capped solve returns non-optimal and the loop
            // stops below, keeping whatever facets are already committed
            // (each is valid on its own).
            ::highs::bilevel::util::hgs_param(side, util::SolverRealParam::TIME_LIMIT,
                                              left, false);
            ::highs::bilevel::util::hgs_optimize(side);
            if (::highs::bilevel::util::hgs_status(side)
                != MIPSolverExitCode::OPTIMAL)
              {
                if (log)
                  std::cerr << "[r-compl] round " << round
                            << ": side LP not optimal -- stopping\n";
                break;
              }

            Count added_this = 0;
            for (Index p = 0; p < n_ll; ++p)
              {
                if (C_rows_for_primal_var_idxs_[p].num_nonzeros() == 0)
                  continue;
                const Index dual_idx = data_.num_primal_vars + p;
                const Index z_idx    = z_col(p);
                if (z_idx < 0) continue;
                const SparseVector& D_i = D_rows[p];
                const Real b = b_of[p];

                Real vlo = Real(0.0), vhi = Real(0.0);
                cix_box_bounds(D_i, vlo, vhi);
                const Real ulo = ::highs::bilevel::util::hgs_lb(model_, dual_idx);
                const Real uhi = ::highs::bilevel::util::hgs_ub(model_, dual_idx);

                const Real z_val = ::highs::bilevel::util::hgs_x(side, z_idx);
                const Real u_val = ::highs::bilevel::util::hgs_x(side, dual_idx);
                Real v_val = Real(0.0);
                for (Count e = 0; e < D_i.num_nonzeros(); ++e)
                  v_val += D_i.value(e)
                           * ::highs::bilevel::util::hgs_x(side, D_i.index(e));

                // Emit a facet only when it CUTS the current point: a facet
                // that is already slack is exactly the dead weight the static
                // variant paid for.
                auto emit = [&](Real ucorner, Real vcorner) {
                  const Real est = (b - vcorner) * u_val - ucorner * v_val
                                   + ucorner * vcorner;
                  const Real tol =
                    Real(1e-7) * std::max(Real(1.0), std::abs(est));
                  if (z_val <= est + tol) return;
                  SparseVector oe;
                    oe.add_entry(z_idx, Real(1.0));
                  oe.add_entry_with_tolerance(dual_idx, -(b - vcorner));
                  if (ucorner != Real(0.0))
                    for (Count e = 0; e < D_i.num_nonzeros(); ++e)
                      oe.add_entry_with_tolerance(D_i.index(e),
                                                  ucorner * D_i.value(e));
                  const Real rhs = ucorner * vcorner;
                  ::highs::bilevel::util::hgs_add_constr(
                      model_, oe.num_nonzeros(), oe.indices(), oe.values(),
                      ::highs::bilevel::util::hgs_less_equal(), rhs);
                  ::highs::bilevel::util::hgs_add_constr(
                      side, oe.num_nonzeros(), oe.indices(), oe.values(),
                      ::highs::bilevel::util::hgs_less_equal(), rhs);
                  ++added;
                  ++added_this;
                };

                if (ulo > -inf && vlo > -inf) emit(ulo, vlo);
                if (uhi <  inf && vhi <  inf) emit(uhi, vhi);
              }

            if (log)
              std::cerr << "[r-compl] round " << round << ": added "
                        << added_this << " violated facets (total " << added
                        << ")\n";
            if (added_this == 0) break;
            ::highs::bilevel::util::hgs_update(side);
            ::highs::bilevel::util::hgs_update(model_);
          }
        return added;
      }

      // 0 = off, 1 = all facets statically (default since 383a4f08c),
      // 2 = violated only (root Kelley loop, see add_compl_oes_lazy).
      static int
      r_compl_oes()
      {
        // DEFAULT 1 (static compl facets); =0 off
        static const int v =
          ::highs::bilevel::util::hbs_env_int("HBS_R_COMPL_OES", 1);
        return v;
      }

      void
      configure(Count threads, bool output)
      {
        ::highs::bilevel::util::hgs_param(model_, util::SolverIntParam::NUM_THREADS, IntValue(threads), false);
        ::highs::bilevel::util::hgs_param(model_, util::SolverIntParam::OUTPUT_FLAG, IntValue(output ? 1 : 0), false);
        // Also configure the separation model so the global HiGHS thread scheduler
        // is initialized with the correct thread count before any separation solves.
        ::highs::bilevel::util::hgs_param(separation_model_, util::SolverIntParam::NUM_THREADS, IntValue(threads), false);
        ::highs::bilevel::util::hgs_param(sep_dual_model_, util::SolverIntParam::NUM_THREADS, IntValue(threads), false);
      }

      // Accessors
      const InstanceData& instance_data()  const { return data_; }
      RelaxationMode        relaxation_mode() const { return relaxation_mode_; }
      // True once a primal-HPR bound LP proved the HPR empty during the -R /
      // McCormick construction -> the bilevel instance is infeasible.
      bool separation_infeasible() const { return separation_infeasible_.load(); }

      // True iff the KKT model still carries complementarity structure (column
      // or row pairs).  When ll_presolve fully resolves the lower level, ALL
      // pairs are removed and HiGHS solves model_ as a plain LP -- which emits
      // HiGHS's LP report, NOT the bilevel "Solving report"; the solver then
      // synthesizes one (see solver.hpp run_native_bnb).  Query BEFORE run_mip:
      // HiGHS presolve may clear the pairs during the solve.
      bool model_has_pairs() const
      {
        const HighsLp& lp = model_.getLp();
        return !lp.bilevel_.pairs.empty() ||
               !lp.bilevel_.row_pairs.empty();
      }

      // True iff run_mip will solve model_ as a MIP and hence HiGHS itself
      // prints the bilevel "Solving report": complementarity pairs OR integer
      // columns.  The latter matters on the HBS_SD_EXACT path, which
      // binarizes the leader and drops the pairs -- pairs-only detection
      // wrongly classified that as "plain LP" and appended a second,
      // contradictory synthesized report after the real one.
      bool model_is_mip() const
      {
        if (model_has_pairs()) return true;
        const HighsLp& lp = model_.getLp();
        for (const HighsVarType vt : lp.integrality_)
          if (vt != HighsVarType::kContinuous) return true;
        return false;
      }

    public:

      // ---------------------------------------------------------------------
      // Slater-type aggregate dual bound.
      //
      // The stored dl is normalized to the MAX convention (data factory:
      // dl = -sense * coeffs), so the lower level is  max dl'y  s.t.
      // C x + D y <=/= b, lb <= y <= ub, and stationarity reads
      // D'lambda - mu_lb + mu_ub = dl with lambda, mu >= 0.
      //
      // For any KKT point, lambda is a dual-optimal solution of the lower
      // level at its x, so for any y_hat that is primal-feasible for LL(x)
      // the complementary-slackness identity gives
      //   phi(x) - dl' y_hat = sum_i lambda_i slack_i(y_hat)
      //                        + sum_j mu_j (bound slacks of y_hat),
      // with every term nonnegative.  A single y_hat that keeps margin
      // sigma > 0 in every LL inequality and every dual-carrying variable
      // bound, robustly over all x in the HPR, therefore certifies
      //   sum(lambda) + sum(mu)  <=  (phi_max - dl' y_hat) / sigma =: Lambda,
      // where phi_max upper-bounds the LL objective over the HPR.  Lambda is
      // then a valid upper bound for EVERY inequality-row dual and bound
      // dual individually.  Equality rows have free duals, are not in
      // complementarity pairs, and must carry no x term (their residual at a
      // fixed y_hat would not vanish for all x); otherwise no bound exists.
      //
      // Robustification: alpha_i = max C_i x over the HPR (aux LPs), so
      //   D_i y_hat <= b_i - alpha_i - sigma  implies  slack_i >= sigma
      // for every feasible x.  Returns the bound (infinity() if none) and,
      // when apply is true, tightens the dual column upper bounds.
      // ---------------------------------------------------------------------
      Real
      compute_slater_dual_bounds(bool apply, bool add_row, Count threads)
      {
        const auto slater_t0 = std::chrono::steady_clock::now();
        Count slater_lps = 0;
        const Real inf = ::highs::bilevel::util::hgs_infinity();

        // Equality LL rows with x entries defeat a single robust y_hat.
        std::vector<char> row_has_x(data_.ll_num_primal_constraints, 0);
        for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
          row_has_x[data_.C.row(p) - data_.ul_num_primal_constraints] = 1;
        for (Index pos = 0; pos < data_.ll_num_primal_constraints; ++pos)
          {
            Index cstr = data_.ul_num_primal_constraints + pos;
            if (::highs::bilevel::util::hgs_constr_sense(model_, cstr) == ::highs::bilevel::util::hgs_equal() && row_has_x[pos])
              {
                std::cout << "[slater] no bound: LL equality row with x term\n";
                return inf;
              }
          }

        // Fresh HPR relaxation for the aux LPs (alpha_i and phi_max):
        // build_slater_hpr_lp.
        Highs hpr;
        build_slater_hpr_lp(hpr, threads);

        // Per-row worst case of the x part over the HPR.
        ensure_c_rows();
        const std::vector<SparseVector>& C_rows = C_rows_for_primal_var_idxs_;

        const auto t_alpha0 = std::chrono::steady_clock::now();
        // Sparse objective flips: zero the previous objective's few entries
        // and set the new ones instead of paying num_col changeColCost calls
        // per solve (dense flips dominated the alpha phase; docs/misc.md).
        ::highs::bilevel::util::hgs_model_sense(hpr, ::highs::bilevel::util::hgs_maximize());
        // ModelBuilder::hpr loads the UL objective; clear it once so the
        // sparse flips below start from an all-zero objective.
        ::highs::bilevel::util::hgs_obj_coeffs(hpr, RealVector(::highs::bilevel::util::hgs_num_vars(hpr), Real(0.0)));
        SparseVector hpr_prev_obj;
        auto hprMaxSparse = [&](const SparseVector& obj) -> Real {
          for (Count q = 0; q < hpr_prev_obj.num_nonzeros(); ++q)
            ::highs::bilevel::util::hgs_obj_coeff(hpr, hpr_prev_obj.index(q), Real(0.0));
          for (Count q = 0; q < obj.num_nonzeros(); ++q)
            ::highs::bilevel::util::hgs_obj_coeff(hpr, obj.index(q), obj.value(q));
          hpr_prev_obj = obj;
          ++slater_lps;
          ::highs::bilevel::util::hgs_optimize(hpr);
          MIPSolverExitCode st = ::highs::bilevel::util::hgs_status(hpr);
          if (st == MIPSolverExitCode::OPTIMAL) return ::highs::bilevel::util::hgs_obj_val(hpr);
          return inf;  // unbounded or numerical trouble: no certificate
        };

        // alpha_i = max C_i x: exact LP over the HPR per row (default).
        // HBS_SLATER_ALPHA=box switches to interval arithmetic over the x
        // box -- O(nnz) but far looser (it lost ALL coverage on
        // miblp/bmilplib, whose x boxes are wide); the box value is always
        // used as a fallback attempt before the LP.
        const bool alpha_lp_exact = [] {
          const char* p = std::getenv("HBS_SLATER_ALPHA");
          return !(p && std::string(p) == "box");
        }();
        RealVector alpha(data_.ll_num_primal_constraints, Real(0.0));
        for (Index pos = 0; pos < data_.ll_num_primal_constraints; ++pos)
          {
            if (C_rows[pos].num_nonzeros() == 0) continue;
            Real a = inf;
            if (!alpha_lp_exact)
              {
                Real box = Real(0.0);
                for (Count q = 0; q < C_rows[pos].num_nonzeros(); ++q)
                  {
                    const Index j = C_rows[pos].index(q);
                    const Real cij = C_rows[pos].value(q);
                    const Real bnd =
                      cij > 0 ? ::highs::bilevel::util::hgs_ub(model_, j) : ::highs::bilevel::util::hgs_lb(model_, j);
                    if (bnd >= inf || bnd <= -inf) { box = inf; break; }
                    box += cij * bnd;
                  }
                a = box;
              }
            if (a >= inf) a = hprMaxSparse(C_rows[pos]);
            if (a >= inf)
              {
                std::cout << "[slater] no bound: C_i x unbounded over HPR "
                          << "(LL row " << pos << ")\n";
                return inf;
              }
            alpha[pos] = a;
          }

        const Real t_alpha = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t_alpha0).count();
        // phi_max = max dl' y over the HPR.
        Real phi_max = hprMaxSparse(data_.dl);
        if (phi_max >= inf)
          {
            std::cout << "[slater] no bound: dl'y unbounded above over HPR\n";
            return inf;
          }

        // Per-dual optimal Slater bound via Charnes-Cooper (one small LP per
        // dual; cost profile: docs/misc.md).  For a target dual i:
        //   bound_i = min (phi_max - dl' y_hat) / sigma_i
        // over y_hat robust-feasible with margin sigma_i > 0 in row/bound i.
        // With t = 1/sigma_i and z = y_hat/sigma_i this is the LP
        //   min  phi_max t - dl' z
        //   s.t. D_k z - (b_k - alpha_k) t <= -[k == i]   (ineq rows)
        //        D_k z -  b_k          t  = 0             (eq rows)
        //        z_j  -  lb_j t >= +[lb dual j == i]
        //        z_j  -  ub_j t <= -[ub dual j == i]
        // The margin target appears only in one row's rhs, so a single model
        // is reused across all duals with one rhs flip per solve.  A UNIFORM
        // robust margin does not exist for interdiction structure (zero width
        // at x_j = 1): those per-dual LPs are infeasible, duals stay unbounded.
        std::vector<SparseVector> D_rows = build_d_rows();
        RealVector b_dense(data_.ll_num_primal_constraints, Real(0.0));
        for (Count p = 0; p < data_.b.num_nonzeros(); ++p)
          {
            Index pos = data_.b.index(p) - data_.ul_num_primal_constraints;
            if (pos < data_.ll_num_primal_constraints)
              b_dense[pos] = data_.b.value(p);
          }

        // Row layout of the scaled model mirrors the dual column layout
        // after first_dual_var_idx_: ineq/eq LL rows, then lb, then ub.
        const Index n_duals = data_.ll_num_primal_constraints +
          data_.ll_num_var_with_lb + data_.ll_num_var_with_ub;
        std::vector<Real> target_rhs(n_duals, Real(0.0));
        const Index t_idx = data_.num_primal_vars;
        Highs cc;
        build_slater_cc_lp(cc, D_rows, b_dense, alpha, phi_max, threads,
                           target_rhs);

        // Coverability screen: an UNCOVERABLE dual costs a full phase-1
        // infeasibility proof in the CC loop (dominant on instances with
        // many; docs/misc.md).  Screen with the unscaled margin model, all
        // margins as capped variables: iteratively maximize the margin sum
        // over the not yet proven duals; positives are coverable, and once
        // the maximum drops to ~0 the rest are proven uncoverable by one
        // certificate (no false negatives).
        std::vector<char> coverable(n_duals, 0);
        Count screen_lps = 0;
        const auto t_screen0 = std::chrono::steady_clock::now();
        {
          Highs screen;
          build_slater_screen_lp(screen, n_duals, D_rows, b_dense, alpha,
                                 target_rhs, threads);
          const Index sig_base = data_.num_primal_vars;

          std::vector<char> open_(n_duals, 0);
          Count n_open = 0;
          for (Index i = 0; i < n_duals; ++i)
            if (target_rhs[i] != Real(0.0)) { open_[i] = 1; ++n_open; }
          RealVector sc(::highs::bilevel::util::hgs_num_vars(screen), Real(0.0));
          while (n_open > 0)
            {
              for (Index i = 0; i < n_duals; ++i)
                sc[sig_base + i] = open_[i] ? Real(1.0) : Real(0.0);
              ::highs::bilevel::util::hgs_obj_coeffs(screen, sc);
              ++screen_lps;
              ++slater_lps;
              ::highs::bilevel::util::hgs_optimize(screen);
              if (::highs::bilevel::util::hgs_status(screen) != MIPSolverExitCode::OPTIMAL) break;
              if (::highs::bilevel::util::hgs_obj_val(screen) <= Real(1e-9)) break;  // rest uncoverable
              Count newly = 0;
              for (Index i = 0; i < n_duals; ++i)
                if (open_[i] && ::highs::bilevel::util::hgs_x(screen, sig_base + i) > Real(1e-9))
                  {
                    coverable[i] = 1;
                    open_[i] = 0;
                    ++newly;
                    --n_open;
                  }
              if (newly == 0) break;  // defensive; cannot happen with obj > 0
            }
        }

        const Real t_screen = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t_screen0).count();
        const auto t_cc0 = std::chrono::steady_clock::now();
        Count covered = 0, applied = 0, tightened = 0;
        Real best_bound = inf, worst_bound = Real(0.0);
        RealVector cc_bound(n_duals, inf);   // per-dual CC bound
        RealVector cc_numer(n_duals, inf);   // its numerator N_i = bound_i / t_i
        for (Index i = 0; i < n_duals; ++i)
          {
            if (target_rhs[i] == Real(0.0)) continue;  // equality-row dual
            if (!coverable[i]) continue;  // screened: CC would be infeasible
            ::highs::bilevel::util::hgs_rhs(cc, i, target_rhs[i]);
            ++slater_lps;
            ::highs::bilevel::util::hgs_optimize(cc);
            const bool ok = ::highs::bilevel::util::hgs_status(cc) == MIPSolverExitCode::OPTIMAL;
            Real bound_i = ok ? std::max(::highs::bilevel::util::hgs_obj_val(cc), Real(1e-3)) : inf;
            ::highs::bilevel::util::hgs_rhs(cc, i, Real(0.0));
            if (!ok) continue;  // no robust margin for this dual
            cc_bound[i] = bound_i;
            const Real t_i = ::highs::bilevel::util::hgs_x(cc, t_idx);
            if (t_i > Real(1e-12)) cc_numer[i] = bound_i / t_i;
            ++covered;
            best_bound = std::min(best_bound, bound_i);
            worst_bound = std::max(worst_bound, bound_i);
            // Apply with small relative headroom (still valid: a relaxed
            // valid bound is valid).  An EXACTLY tight cap can sit at a
            // value the stationarity rows force, which propagation then
            // pins with bad consequences.  (incident: docs/misc.md)
            {
              double relax = 1.0 + 1e-4;
              if (const char* rl = std::getenv("HBS_SLATER_RELAX"))
                relax = std::atof(rl);
              // A factor < 1 would TIGHTEN the bound below the certified
              // value (unsound); clamp to >= 1 so a typo or parse failure
              // (atof -> 0) cannot cut off the optimum.
              relax = std::max(relax, 1.0);
              bound_i *= relax;
            }
            if (apply)
              {
                const Index dual_idx = first_dual_var_idx_ + i;
                ++applied;
                if (::highs::bilevel::util::hgs_ub(model_, dual_idx) > bound_i)
                  {
                    ::highs::bilevel::util::hgs_ub(model_, dual_idx, bound_i);
                    ++tightened;
                  }
              }
          }
        // Certificate row (add_row): one point y_hat with margins for MANY
        // covered duals simultaneously yields the valid model row
        //   sum_i sigma_i lambda_i  <=  phi_max - dl' y_hat.
        // Individually each implied bound N/sigma_i is weaker than the CC
        // bound (already applied), but the row COUPLES the duals: node-local
        // lower bounds on some lambdas (from stationarity propagation after
        // branching) tighten the others' upper bounds through HiGHS's
        // existing row propagation -- node-local Slater tightening with no
        // per-node LPs.  Balancing: margins are capped at
        // target_i = N_max / bound_i (the margin that would reproduce the
        // individual bound at numerator budget N_max = 2 max_i N_i), the
        // objective maximizes normalized margins, and dl' y_hat >= phi_max
        // - N_max keeps the numerator in scale (the unconstrained max-margin
        // point had N ~ 2e10).
        Count row_nnz = 0;
        if (add_row && covered > 0)
          {
            Real n_max = Real(0.0);
            for (Index i = 0; i < n_duals; ++i)
              if (cc_numer[i] < inf) n_max = std::max(n_max, cc_numer[i]);
            n_max *= Real(2.0);

            Highs cert;
            build_slater_cert_lp(cert, n_duals, D_rows, b_dense, alpha,
                                 cc_bound, n_max, phi_max, threads);
            const Index csig_base = data_.num_primal_vars;
            ++slater_lps;
            ::highs::bilevel::util::hgs_optimize(cert);
            if (::highs::bilevel::util::hgs_status(cert) == MIPSolverExitCode::OPTIMAL)
              {
                Real dl_yhat = Real(0.0);
                for (Count q = 0; q < data_.dl.num_nonzeros(); ++q)
                  dl_yhat += data_.dl.value(q) * ::highs::bilevel::util::hgs_x(cert, data_.dl.index(q));
                const Real numer = phi_max - dl_yhat;
                SparseVector cert_row;
                for (Index i = 0; i < n_duals; ++i)
                  {
                    const Real sig = ::highs::bilevel::util::hgs_x(cert, csig_base + i);
                    if (sig > Real(1e-9))
                      cert_row.add_entry(first_dual_var_idx_ + i, sig);
                  }
                row_nnz = cert_row.num_nonzeros();
                if (row_nnz >= 2 && numer > Real(0.0) && numer < inf)
                  {
                    ::highs::bilevel::util::hgs_add_constr(model_, cert_row.num_nonzeros(),
                                      cert_row.indices(), cert_row.values(),
                                      ::highs::bilevel::util::hgs_less_equal(), numer,
                                      "slater_cert_row");
                    ::highs::bilevel::util::hgs_update(model_);
                  }
                else
                  row_nnz = 0;
              }
          }

        // Structure-specific "exists" bounds for interdiction-type duals
        // (OPT-IN, HBS_SLATER_EXISTS=1).  For a single-y-variable LL row
        // c'x + d y_j <= b, d > 0, whose dual lambda_r pairs against y_j's
        // lower-bound dual mu_lb_j, an optimal dual with
        // min(lambda_r, mu_lb_j) = 0 exists for EVERY x (the shift
        // (delta/d, delta) is stationarity-preserving and optimality-
        // neutral).  With mu_lb_j = 0, y_j's stationarity gives
        //   d lambda_r = dl_j - sum_{r' != r} D_{r',j} lambda_{r'} - mu_ub_j
        // whose interval max needs finite ubs only for NEGATIVE-coefficient
        // duals.  Sound model restriction (unlike the heuristic -I lever).
        // Skips y_j touched by equality rows (free duals); exists-bounds
        // never feed each other (no circularity).  Kept opt-in: valid but
        // slows the plain complementarity B&B; intended consumer is -R.
        // (measurements: docs/lambda_bound_tightening.md)
        Count exists_tightened = 0;
        const bool exists_enabled =
          ::highs::bilevel::util::hbs_env_on("HBS_SLATER_EXISTS", false);
        if (apply && exists_enabled)
          {
            // var -> (row pos, coeff) incidence of D, and per-var dl
            std::map<Index, std::vector<std::pair<Index, Real> > > var_rows;
            for (Count q = 0; q < data_.D.num_nonzeros(); ++q)
              var_rows[data_.D.col(q)].push_back(
                {data_.D.row(q) - data_.ul_num_primal_constraints,
                 data_.D.value(q)});
            std::map<Index, Real> dl_of;
            for (Count q = 0; q < data_.dl.num_nonzeros(); ++q)
              dl_of[data_.dl.index(q)] = data_.dl.value(q);
            // var -> lb-dual offset
            std::map<Index, Index> lb_dual_of;
            {
              Index off = data_.ll_num_primal_constraints;
              for (Index var_idx : data_.ll_var_with_lb_idxs)
                lb_dual_of[var_idx] = off++;
            }

            for (const auto& vr : var_rows)
              {
                const Index y_j = vr.first;
                // equality rows touching y_j have free duals: no bound
                bool has_eq = false;
                for (const auto& rc : vr.second)
                  if (::highs::bilevel::util::hgs_constr_sense(model_, data_.ul_num_primal_constraints +
                                          rc.first) == ::highs::bilevel::util::hgs_equal())
                    has_eq = true;
                if (has_eq) continue;
                const auto lbit = lb_dual_of.find(y_j);
                if (lbit == lb_dual_of.end()) continue;  // no lb dual partner

                const Real dl_j =
                  dl_of.count(y_j) ? dl_of[y_j] : Real(0.0);
                for (const auto& rc : vr.second)
                  {
                    if (D_rows[rc.first].num_nonzeros() != 1) continue;
                    const Real d = rc.second;
                    if (d <= Real(0.0)) continue;  // v1: lb-partner pattern
                    // interval max of dl_j - sum_{r' != r} D lambda - mu_ub
                    Real ub_rhs = dl_j;
                    bool ok = true;
                    for (const auto& rc2 : vr.second)
                      {
                        if (rc2.first == rc.first) continue;
                        if (rc2.second < Real(0.0))
                          {
                            const Real u =
                              ::highs::bilevel::util::hgs_ub(model_, first_dual_var_idx_ + rc2.first);
                            if (u >= inf) { ok = false; break; }
                            ub_rhs -= rc2.second * u;
                          }
                        // positive coefficient: lambda >= 0 contributes <= 0
                      }
                    if (!ok) continue;
                    const Real new_ub =
                      std::max(Real(0.0), ub_rhs / d) * (Real(1.0) + 1e-4);
                    const Index dual_idx = first_dual_var_idx_ + rc.first;
                    if (::highs::bilevel::util::hgs_ub(model_, dual_idx) > new_ub)
                      {
                        ::highs::bilevel::util::hgs_ub(model_, dual_idx, new_ub);
                        ++exists_tightened;
                      }
                  }
              }
            if (exists_tightened > 0) ::highs::bilevel::util::hgs_update(model_);
          }

        if (apply) ::highs::bilevel::util::hgs_update(model_);

        if (covered == 0)
          {
            std::cout << "[slater] no bound: no dual admits a robust "
                      << "positive margin\n";
            return inf;
          }
        const Real slater_secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - slater_t0).count();
        std::cout << "[slater] phi_max=" << phi_max << " covered=" << covered
                  << "/" << n_duals << " bounds in [" << best_bound << ", "
                  << worst_bound << "]"
                  << (apply ? " tightened=" + std::to_string(tightened) +
                                "/" + std::to_string(applied)
                            : std::string(" (report only)"))
                  << (add_row ? " cert-row nnz=" + std::to_string(row_nnz)
                              : std::string(""))
                  << (exists_tightened
                        ? " exists-bounds=" + std::to_string(exists_tightened)
                        : std::string(""))
                  << " (" << screen_lps << " screen + "
                  << (slater_lps - screen_lps) << " aux LPs, " << slater_secs
                  << "s: alpha " << t_alpha << "s, screen " << t_screen
                  << "s, cc "
                  << std::chrono::duration<Real>(
                       std::chrono::steady_clock::now() - t_cc0).count()
                  << "s)\n";
        return worst_bound;
      }

    private:

      // The static (spec-free) part of the HBS_SD_EXACT gate chain, shared
      // by sd_exact_gates_pass() and enable_sd_exact_mode() so the two can
      // never drift apart again (they used to be hand-synced copies).
      bool
      sd_exact_static_gates_pass()
      {
        // DEFAULT ON; HBS_SD_EXACT=0 disables.  An instance that does not
        // certify is untouched.
        if (!::highs::bilevel::util::hbs_env_on("HBS_SD_EXACT", true))
          return false;
        if (!leader_binarization_certified()) return false;
        if (!data_.zero_sum_interdiction_certificate().ok) return false;
        return true;
      }

      // Row-wise view of the lower-level D block, keyed by LL row position
      // (0-based below the UL rows).  Shared scaffolding: the consumers used
      // to rebuild this identical vector inline (see also ensure_c_rows()
      // for the C-block analogue).
      std::vector<SparseVector>
      build_d_rows() const
      {
        std::vector<SparseVector> D_rows(data_.ll_num_primal_constraints);
        for (Count p = 0; p < data_.D.num_nonzeros(); ++p)
          D_rows[data_.D.row(p) - data_.ul_num_primal_constraints]
            .add_entry(data_.D.col(p), data_.D.value(p));
        return D_rows;
      }

      // Dense lower-level right-hand side b, keyed like build_d_rows().
      RealVector
      b_of_vector() const
      {
        RealVector b_of(data_.ll_num_primal_constraints, Real(0.0));
        for (Count p = 0; p < data_.b.num_nonzeros(); ++p)
          b_of[data_.b.index(p) - data_.ul_num_primal_constraints] =
            data_.b.value(p);
        return b_of;
      }

      // ---------------------------------------------------------------------
      // compute_slater_dual_bounds scaffolding: its three aux models (the
      // Charnes-Cooper model, the coverability screen, and the certificate-
      // row model) all mirror the dual column layout after
      // first_dual_var_idx_ -- ineq/eq LL rows, then lb duals, then ub
      // duals -- and used to carry three hand-synced copies of this
      // row-construction loop.  One shared builder now:
      //   * homogeneous (Charnes-Cooper, tag "cc"): the rhs is folded onto
      //     the scaling column t at aux_base (rhs 0), and target_rhs records
      //     the per-dual rhs-flip pattern (-1 ineq/ub row, +1 lb row, 0 for
      //     an equality row -- free dual, never targeted);
      //   * margin form (tags "sc"/"ct", target_rhs unused): the rhs stays,
      //     and each non-equality dual's row instead carries its own margin
      //     column at aux_base + <dual offset>.
      // Row names are "<tag>_{eq,le,lb,ub}_<pos-or-var>", exactly as the
      // three inline copies produced them.
      // ---------------------------------------------------------------------
      void
      add_slater_scaffold_rows(Highs& m, const std::string& tag,
                               Index aux_base, bool homogeneous,
                               const std::vector<SparseVector>& D_rows,
                               const RealVector& b_dense,
                               const RealVector& alpha,
                               std::vector<Real>* target_rhs)
      {
        Index dual_off = 0;
        for (Index pos = 0; pos < data_.ll_num_primal_constraints; ++pos)
          {
            Index cstr = data_.ul_num_primal_constraints + pos;
            SparseVector row = D_rows[pos];
            if (::highs::bilevel::util::hgs_constr_sense(model_, cstr) == ::highs::bilevel::util::hgs_equal())
              {
                if (homogeneous) row.add_entry(aux_base, -b_dense[pos]);
                ::highs::bilevel::util::hgs_add_constr(m, row.num_nonzeros(), row.indices(), row.values(),
                             ::highs::bilevel::util::hgs_equal(),
                             homogeneous ? Real(0.0) : b_dense[pos],
                             tag + "_eq_" + std::to_string(pos));
              }
            else
              {
                if (homogeneous)
                  row.add_entry(aux_base, -(b_dense[pos] - alpha[pos]));
                else
                  row.add_entry(aux_base + pos, Real(1.0));
                ::highs::bilevel::util::hgs_add_constr(m, row.num_nonzeros(), row.indices(), row.values(),
                             ::highs::bilevel::util::hgs_less_equal(),
                             homogeneous ? Real(0.0) : b_dense[pos] - alpha[pos],
                             tag + "_le_" + std::to_string(pos));
                if (target_rhs) (*target_rhs)[pos] = Real(-1.0);
              }
            ++dual_off;
          }
        for (Index var_idx : data_.ll_var_with_lb_idxs)
          {
            SparseVector row;
            row.add_entry(var_idx, Real(1.0));
            if (homogeneous)
              row.add_entry(aux_base, -::highs::bilevel::util::hgs_lb(model_, var_idx));
            else
              row.add_entry(aux_base + dual_off, Real(-1.0));
            ::highs::bilevel::util::hgs_add_constr(m, row.num_nonzeros(), row.indices(), row.values(),
                         ::highs::bilevel::util::hgs_greater_equal(),
                         homogeneous ? Real(0.0)
                                     : ::highs::bilevel::util::hgs_lb(model_, var_idx),
                         tag + "_lb_" + std::to_string(var_idx));
            if (target_rhs) (*target_rhs)[dual_off] = Real(1.0);
            ++dual_off;
          }
        for (Index var_idx : data_.ll_var_with_ub_idxs)
          {
            SparseVector row;
            row.add_entry(var_idx, Real(1.0));
            if (homogeneous)
              row.add_entry(aux_base, -::highs::bilevel::util::hgs_ub(model_, var_idx));
            else
              row.add_entry(aux_base + dual_off, Real(1.0));
            ::highs::bilevel::util::hgs_add_constr(m, row.num_nonzeros(), row.indices(), row.values(),
                         ::highs::bilevel::util::hgs_less_equal(),
                         homogeneous ? Real(0.0)
                                     : ::highs::bilevel::util::hgs_ub(model_, var_idx),
                         tag + "_ub_" + std::to_string(var_idx));
            if (target_rhs) (*target_rhs)[dual_off] = Real(-1.0);
            ++dual_off;
          }
      }

      // Fresh HPR relaxation for the Slater aux LPs (alpha_i and phi_max).
      // The stationarity/dual constraints involve only dual variables, so
      // the (x, y)-projection of HPR + duals equals the plain HPR -- adding
      // the dual block would not change alpha_i or phi_max, only slow the
      // ~#rows objective flips.  Presolve off so the objective flips
      // warm-start from the previous basis.  (profile: docs/misc.md)
      void
      build_slater_hpr_lp(Highs& hpr, Count threads)
      {
        ::highs::bilevel::util::hgs_init(hpr);
        // match the configured thread count: HiGHS has one global scheduler
        // and a mismatching aux solve breaks later solves (see configure())
        ::highs::bilevel::util::hgs_param(hpr, util::SolverIntParam::NUM_THREADS, IntValue(threads), false);
        ::highs::bilevel::util::hgs_param(hpr, util::SolverIntParam::OUTPUT_FLAG, IntValue(0), false);
        ::highs::bilevel::util::hgs_param(hpr, util::SolverIntParam::PRESOLVE, IntValue(0), false);
        // objective flips keep the previous basis primal-feasible: primal
        // simplex hot-starts, dual simplex would restart cold every flip
        ::highs::bilevel::util::hgs_set_int_option(hpr, "simplex_strategy", 4);
        ModelBuilder::hpr(hpr, data_);
        // batched: the per-column setter is O(num_col) inside HiGHS
        ::highs::bilevel::util::hgs_vtype_range(
            hpr, Index(0), data_.num_primal_vars - 1,
            ::highs::bilevel::util::hgs_continuous());
        ::highs::bilevel::util::hgs_update(hpr);
      }

      // The Charnes-Cooper model for the per-dual Slater bound LPs (the
      // derivation lives at the call site): variables z (free on the LL
      // block) plus the scaling t, homogeneous scaffold rows, objective
      // min phi_max t - dl' z.  target_rhs receives the per-dual rhs-flip
      // pattern the solve loop then applies one dual at a time.
      void
      build_slater_cc_lp(Highs& cc, const std::vector<SparseVector>& D_rows,
                         const RealVector& b_dense, const RealVector& alpha,
                         Real phi_max, Count threads,
                         std::vector<Real>& target_rhs)
      {
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        ::highs::bilevel::util::hgs_init(cc);
        ::highs::bilevel::util::hgs_param(cc, util::SolverIntParam::NUM_THREADS, IntValue(threads), false);
        ::highs::bilevel::util::hgs_param(cc, util::SolverIntParam::OUTPUT_FLAG, IntValue(0), false);
        // one rhs flip per solve: let simplex warm-start from the previous
        // basis instead of re-running presolve every time
        ::highs::bilevel::util::hgs_param(cc, util::SolverIntParam::PRESOLVE, IntValue(0), false);
        for (Index v = 0; v < data_.num_primal_vars; ++v)
          ::highs::bilevel::util::hgs_add_var(cc, 0.0, 0.0, 0.0, ::highs::bilevel::util::hgs_continuous(),
                    "z_" + std::to_string(v));
        for (Index v = data_.ul_num_primal_vars;
             v < data_.ul_num_primal_vars + data_.ll_num_primal_vars; ++v)
          {
            ::highs::bilevel::util::hgs_lb(cc, v, -inf);
            ::highs::bilevel::util::hgs_ub(cc, v, inf);
          }
        const Index t_idx = data_.num_primal_vars;
        ::highs::bilevel::util::hgs_add_var(cc, 0.0, Real(1e10), 0.0, ::highs::bilevel::util::hgs_continuous(), "t");
        add_slater_scaffold_rows(cc, "cc", t_idx, /*homogeneous=*/true,
                                 D_rows, b_dense, alpha, &target_rhs);
        ::highs::bilevel::util::hgs_update(cc);
        RealVector c(::highs::bilevel::util::hgs_num_vars(cc), Real(0.0));
        for (Count p = 0; p < data_.dl.num_nonzeros(); ++p)
          c[data_.dl.index(p)] = -data_.dl.value(p);
        c[t_idx] = phi_max;
        ::highs::bilevel::util::hgs_obj_coeffs(cc, c);
        ::highs::bilevel::util::hgs_model_sense(cc, ::highs::bilevel::util::hgs_minimize());
      }

      // The unscaled margin model for the coverability screen: all margins
      // as capped variables at slots num_primal_vars + i (cap 0 for the
      // never-targeted equality-row duals, 1 otherwise), maximized by the
      // caller's iterative loop.
      void
      build_slater_screen_lp(Highs& screen, Index n_duals,
                             const std::vector<SparseVector>& D_rows,
                             const RealVector& b_dense,
                             const RealVector& alpha,
                             const std::vector<Real>& target_rhs,
                             Count threads)
      {
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        ::highs::bilevel::util::hgs_init(screen);
        ::highs::bilevel::util::hgs_param(screen, util::SolverIntParam::NUM_THREADS, IntValue(threads),
                     false);
        ::highs::bilevel::util::hgs_param(screen, util::SolverIntParam::OUTPUT_FLAG, IntValue(0),
                     false);
        for (Index v = 0; v < data_.num_primal_vars; ++v)
          ::highs::bilevel::util::hgs_add_var(screen, 0.0, 0.0, 0.0, ::highs::bilevel::util::hgs_continuous(),
                        "yh_" + std::to_string(v));
        for (Index v = data_.ul_num_primal_vars;
             v < data_.ul_num_primal_vars + data_.ll_num_primal_vars; ++v)
          {
            ::highs::bilevel::util::hgs_lb(screen, v, -inf);
            ::highs::bilevel::util::hgs_ub(screen, v, inf);
          }
        // one capped margin variable per (non-equality) dual, at the slot
        // num_primal_vars + i
        const Index sig_base = data_.num_primal_vars;
        for (Index i = 0; i < n_duals; ++i)
          ::highs::bilevel::util::hgs_add_var(screen, 0.0, target_rhs[i] == Real(0.0) ? 0.0 : 1.0, 0.0,
                        ::highs::bilevel::util::hgs_continuous(), "sig_" + std::to_string(i));
        add_slater_scaffold_rows(screen, "sc", sig_base, /*homogeneous=*/false,
                                 D_rows, b_dense, alpha, nullptr);
        ::highs::bilevel::util::hgs_update(screen);
        ::highs::bilevel::util::hgs_model_sense(screen, ::highs::bilevel::util::hgs_maximize());
      }

      // The certificate-row model: margin variables cs_i capped at
      // n_max / bound_i (0 where no CC bound exists), objective maximizing
      // normalized margins, plus the numerator budget row
      // dl' y_hat >= phi_max - n_max that keeps the row's rhs in scale.
      void
      build_slater_cert_lp(Highs& cert, Index n_duals,
                           const std::vector<SparseVector>& D_rows,
                           const RealVector& b_dense, const RealVector& alpha,
                           const RealVector& cc_bound, Real n_max,
                           Real phi_max, Count threads)
      {
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        ::highs::bilevel::util::hgs_init(cert);
        ::highs::bilevel::util::hgs_param(cert, util::SolverIntParam::NUM_THREADS, IntValue(threads),
                   false);
        ::highs::bilevel::util::hgs_param(cert, util::SolverIntParam::OUTPUT_FLAG, IntValue(0),
                   false);
        for (Index v = 0; v < data_.num_primal_vars; ++v)
          ::highs::bilevel::util::hgs_add_var(cert, 0.0, 0.0, 0.0, ::highs::bilevel::util::hgs_continuous(),
                      "yc_" + std::to_string(v));
        for (Index v = data_.ul_num_primal_vars;
             v < data_.ul_num_primal_vars + data_.ll_num_primal_vars;
             ++v)
          {
            ::highs::bilevel::util::hgs_lb(cert, v, -inf);
            ::highs::bilevel::util::hgs_ub(cert, v, inf);
          }
        const Index csig_base = data_.num_primal_vars;
        for (Index i = 0; i < n_duals; ++i)
          {
            Real cap = Real(0.0);
            if (cc_bound[i] < inf && cc_bound[i] > Real(0.0))
              cap = n_max / cc_bound[i];
            ::highs::bilevel::util::hgs_add_var(cert, 0.0, cap,
                        cap > Real(0.0) ? Real(1.0) / cap : Real(0.0),
                        ::highs::bilevel::util::hgs_continuous(), "cs_" + std::to_string(i));
          }
        add_slater_scaffold_rows(cert, "ct", csig_base, /*homogeneous=*/false,
                                 D_rows, b_dense, alpha, nullptr);
        // numerator budget: dl' y_hat >= phi_max - n_max
        {
          SparseVector row;
          for (Count q = 0; q < data_.dl.num_nonzeros(); ++q)
            row.add_entry(data_.dl.index(q), data_.dl.value(q));
          ::highs::bilevel::util::hgs_add_constr(cert, row.num_nonzeros(), row.indices(), row.values(),
                         ::highs::bilevel::util::hgs_greater_equal(), phi_max - n_max,
                         "ct_numer");
        }
        ::highs::bilevel::util::hgs_update(cert);
        ::highs::bilevel::util::hgs_model_sense(cert, ::highs::bilevel::util::hgs_maximize());
      }

      bool hpr_model_is_sane()
      {
        require(ModelSanityChecker::sizes_are_sane(model_, data_));
        require(ModelSanityChecker::constraints_all_linear(model_));
        require(ModelSanityChecker::inequalities_have_correct_sense(
          model_, data_.ul_num_primal_constraints, data_.ll_num_primal_constraints));
        require(ModelSanityChecker::ll_vars_all_continuous(
          model_, data_.ul_num_primal_vars, data_.ll_num_primal_vars));
        return true;
      }

      void relax_all_vars()
      {
        const Index start = (relaxation_mode_ == RelaxationMode::LP_LP)
          ? Index(0)
          : data_.ul_num_primal_vars;
        const Index end = data_.num_primal_vars;
        // One batched range call (setting an already-continuous column to
        // continuous is a no-op): the per-column setter is O(num_col)
        // inside HiGHS, and this loop was one of the O(num_col^2) walls on
        // supportcase19_0_100 (1.43M columns).
        ::highs::bilevel::util::hgs_vtype_range(
            model_, start, end - 1, ::highs::bilevel::util::hgs_continuous());
      }

      Real optimize_over(Highs& model, const SparseVector& obj,
                           IntValue sense, bool primal_hpr = false,
                           const presolve::HighsPostsolveStack::AffinePrimalMap*
                               amap = nullptr)
      {
        // Timing diagnostic (HBS_VI_TIMING=1): per-LP wall time of the
        // overestimator bound solves, printed at exit via vi_lp_*_ below.
        static const bool vi_timing =
          ::highs::bilevel::util::hbs_env_on("HBS_VI_TIMING", false);
        const auto t0 = vi_timing ? std::chrono::steady_clock::now()
                                  : std::chrono::steady_clock::time_point{};
        // Sense-correct "no bound available" sentinel (see the long note at
        // the status branches below); computed up front so the presolve
        // poisoned-column fallback and the error/inconclusive branches can all
        // return it.
        const Real no_bound = sense == ::highs::bilevel::util::hgs_minimize()
                                  ? -::highs::bilevel::util::hgs_infinity()
                                  : ::highs::bilevel::util::hgs_infinity();
        // Presolve-once path: `model` holds the REDUCED LP, so the original-
        // space objective must be pushed onto the reduced columns via the
        // affine map (a'x_orig = eff_obj'z + obj_const).  A poisoned support
        // column has no affine image -> take the sound no_bound fallback
        // rather than a wrong bound.  obj_const is added back to the reduced
        // optimum at the OPTIMAL return.
        Real obj_const = Real(0.0);
        SparseVector remapped;
        const SparseVector* eff_obj = &obj;
        if (amap)
          {
            if (!remap_form(obj, *amap, remapped, obj_const)) return no_bound;
            eff_obj = &remapped;
          }
        // Sparse objective swap (called up to tens of thousands of times
        // against the same persistent models): only touch the columns that
        // actually change -- zero what the PREVIOUS call left nonzero, then
        // set the new obj's entries.  CONTRACT: pay one full O(num_col)
        // reset on the FIRST call per model, because ModelBuilder::hpr()
        // bakes in the original UL objective, invisible to the prev-call
        // diff -- without the reset it leaks into every bound.
        // Thread-safety: callers use one Highs model per thread; the lock
        // guards only the obj_prev_nz_idx_ bookkeeping, never the solve.
        // (perf history: docs/misc.md)
        bool first_touch;
        IndexVector prev_idx_snapshot;
        {
          std::lock_guard<std::mutex> lock(obj_prev_nz_idx_mutex_);
          auto [cache_it, inserted] = obj_prev_nz_idx_.try_emplace(&model);
          first_touch = inserted;
          prev_idx_snapshot = cache_it->second;
        }
        if (first_touch)
          {
            RealVector zeros(::highs::bilevel::util::hgs_num_vars(model), Real(0.0));
            ::highs::bilevel::util::hgs_obj_coeffs(model, zeros);
          }
        const IndexVector& prev_idx = prev_idx_snapshot;
        std::unordered_set<Index> new_idx_set;
        new_idx_set.reserve(eff_obj->num_nonzeros());
        for (Count p = 0; p < eff_obj->num_nonzeros(); ++p)
          new_idx_set.insert(eff_obj->index(p));

        IndexVector set_idx;
        RealVector set_val;
        set_idx.reserve(prev_idx.size() + eff_obj->num_nonzeros());
        set_val.reserve(prev_idx.size() + eff_obj->num_nonzeros());
        for (Index c : prev_idx)
          if (!new_idx_set.count(c))
            {
              set_idx.push_back(c);
              set_val.push_back(Real(0.0));
            }
        for (Count p = 0; p < eff_obj->num_nonzeros(); ++p)
          {
            set_idx.push_back(eff_obj->index(p));
            set_val.push_back(eff_obj->value(p));
          }
        ::highs::bilevel::util::hgs_obj_coeffs_sparse(model, set_idx, set_val);
        {
          std::lock_guard<std::mutex> lock(obj_prev_nz_idx_mutex_);
          obj_prev_nz_idx_[&model].assign(new_idx_set.begin(), new_idx_set.end());
        }

        ::highs::bilevel::util::hgs_model_sense(model, sense);
        // Call model.run() directly rather than the throwing hgs_optimize()
        // helper: a cold start can numerically break down before HiGHS
        // reaches any model status (kError) -- exactly as untrustworthy as
        // a SUBOPTIMAL status below, so it gets the same safe no_bound
        // fallback instead of crashing the whole solve.  (incident: docs/misc.md)
        const HighsStatus run_status = model.run();
        if (vi_timing)
          {
            // add_first_oes_to's worker threads all reach this concurrently;
            // vi_lp_count_/vi_lp_time_ are plain (non-atomic) members, so
            // without a lock this races -- both the counters and the
            // interleaved stderr lines were observed corrupted under -j>1.
            const double dt = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - t0).count();
            std::lock_guard<std::mutex> lock(vi_timing_mutex_);
            ++vi_lp_count_;
            vi_lp_time_ += dt;
            std::cerr << "[vi-timing] LP " << vi_lp_count_ << ": " << dt
                      << "s (total " << vi_lp_time_ << "s)\n";
          }
        if (run_status == HighsStatus::kError)
          {
            std::cerr << "[warn] Separation LP errored during solve, "
                         "skipping tightening for this term\n";
            return no_bound;
          }
        MIPSolverExitCode st = ::highs::bilevel::util::hgs_status(model);
        if (st == MIPSolverExitCode::OPTIMAL)
          // Reduced-model optimum is over eff_obj = the affine image of obj;
          // add back the composed constant to recover max/min of obj itself.
          // obj_const is 0 on the non-presolve path (amap == nullptr).
          return ::highs::bilevel::util::hgs_obj_val(model) + obj_const;
        if (st == MIPSolverExitCode::UNBOUNDED
            || st == MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED)
          return no_bound;
        // Definitively INFEASIBLE bound LP.  On the PRIMAL HPR this is a
        // legitimate result: the HPR is a relaxation of the bilevel-feasible
        // set, so an empty HPR proves the bilevel instance is infeasible --
        // flag it and unwind via no_bound (the solver reports Infeasible
        // before the B&B).  On the DUAL block an empty region means primal
        // unbounded, NOT bilevel-infeasible: never set the flag there, fall
        // through to the inconclusive no_bound below.
        if (st == MIPSolverExitCode::INFEASIBLE && primal_hpr)
          {
            separation_infeasible_.store(true);
            return no_bound;
          }
        // Inconclusive but not structurally wrong: the LP solver attempted a
        // solve and stopped short of a certified optimum (numerical trouble,
        // an internal resource limit, etc.) rather than reporting a hard
        // problem with the model itself. Trusting hgs_obj_val(model) here
        // would risk an UNSOUND bound (a suboptimal maximize can undershoot
        // the true max, so using it as cix_ub could cut off the true
        // optimum) -- fall back to the always-safe no_bound instead of
        // crashing the whole solve over one unresolved separation LP.
        if (st == MIPSolverExitCode::SUBOPTIMAL
            || st == MIPSolverExitCode::NUMERIC
            || st == MIPSolverExitCode::ITERATION_LIMIT
            || st == MIPSolverExitCode::TIME_LIMIT
            || st == MIPSolverExitCode::INTERRUPTED
            || st == MIPSolverExitCode::SOLUTION_LIMIT
            || st == MIPSolverExitCode::NODE_LIMIT
            || st == MIPSolverExitCode::CUTOFF
            || st == MIPSolverExitCode::USER_OBJ_LIMIT
            // Dual-block INFEASIBLE reaches here (primal-HPR INFEASIBLE was
            // handled above): an empty dual region is not a bilevel-
            // infeasibility proof, so treat it as just-can't-bound.
            || st == MIPSolverExitCode::INFEASIBLE)
          {
            std::cerr << "[warn] Separation LP inconclusive (status "
                      << IntValue(st) << "), skipping tightening for this term\n";
            return no_bound;
          }
        // Anything else (LOADED / INPROGRESS / OUT_OF_MEMORY) is a genuine
        // structural problem, not just an unresolved bound.  Throw rather
        // than exit(1): destructors must run (the refiner worker thread
        // joins in its destructor) and callers/harnesses get a status.
        throw ::highs::bilevel::util::DefaultException(
          "KKT_REFORMULATION::optimize_over",
          "Separation LP exited with status " + std::to_string(IntValue(st)));
      }

      Count vi_lp_count_ = 0;
      double vi_lp_time_ = 0.0;
      std::mutex vi_timing_mutex_; // guards the two counters above

      // ---------------------------------------------------------------------
      // PADM root heuristic internals
      // ---------------------------------------------------------------------

      using PadmProblem =
        highs::bilevel::padm_heuristic::PadmReformulation;
      using PadmSolver =
        highs::bilevel::padm_heuristic::PadmHeuristic;

      using GreedyHeuristic =
        greedy::BilevelGreedy<InstanceData>;

      // PADM plumbing, the root/node heuristics, and their reporting live
      // in KktHeuristics (kkt_heuristics.hpp), a stateless component that
      // works on this object directly; the only entry points from here are
      // the heuristics_callback and print_heuristics_summary forwarders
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
        const char* tag = "";
        bool found = false;
        Real obj = Real(1e300);
        Real secs = Real(0);
        RealVector xy, duals, full;
        // Memo of the MIP side's acceptance verdict on this point (see
        // HighsCallbackInput::trySolution), so a candidate that the
        // bound short-circuit already put to the gate is not certified --
        // and its dual-repair LP not re-solved -- when the injection
        // comes round to it.
        enum class Cert { kUnknown, kRejected, kAccepted };
        Cert cert = Cert::kUnknown;
      };

      // Cross-heuristic bus type: the portfolio's shared incumbent, extended
      // with an epoch counter (see shared_incumbent.hpp).  PADM workers and
      // FJ publish improving points here; PADM improvement rounds cut below
      // the bus best, FJ adopts better bus points as seed + cutoff.
      using HeurBus = padm_heuristic::PadmPortfolio::Incumbent;

      void
      heuristics_callback(const HighsCallbackOutput* data_out,
                          HighsCallbackInput* data_in)
      { KktHeuristics<Self>(*this).heuristics_callback(data_out, data_in); }

      Highs model_;
      Highs separation_model_;   // primal (HPR) block: Cix bounds
      Highs sep_dual_model_;     // dual-feasibility block: λ bounds
      // Wall time of the constructor (instance parsing); charged to the
      // "instance load" preparation phase by the solver's timing report.
      double construction_time_ = 0.0;
      // Set true when a bound LP over the PRIMAL HPR (separation_model_ or a
      // worker copy of it) comes back INFEASIBLE.  The HPR is a relaxation of
      // the bilevel-feasible set, so an empty HPR proves the bilevel instance
      // itself is infeasible (see optimize_over).  Atomic because
      // first_oes_cix_plus_pass's worker threads may set it concurrently; only
      // ever transitions false->true, read by the solver after the -R build.
      std::atomic<bool> separation_infeasible_{false};
      // Per-model record of which columns optimize_over last set a nonzero
      // cost on, so the next call only has to touch the (small) symmetric
      // difference instead of resetting a dense num_col-sized cost vector.
      // Guarded by a mutex since add_first_oes_to's worker threads each
      // call optimize_over concurrently (on their own, distinct model).
      std::unordered_map<Highs*, IndexVector> obj_prev_nz_idx_;
      std::mutex obj_prev_nz_idx_mutex_;
      // Presolve-once for the separation models (HBS_SEP_PRESOLVE, default
      // ON on this branch; =0 disables).  After all bound tightenings are
      // applied, each sep model is
      // presolved ONCE and REPLACED by its reduced LP; the affine map below
      // pushes each original-space directional objective (Cix / lambda) onto
      // the reduced columns via buildAffinePrimalMap (a'x_orig = composed'z +
      // const), poisoned columns -> sound no_bound fallback.  The maps are
      // built once at setup and read-only thereafter, so the parallel
      // first_oes worker copies can share them.
      bool sep_primal_ps_active_ = false;  // separation_model_ holds reduced LP
      bool sep_dual_ps_active_   = false;  // sep_dual_model_  holds reduced LP
      presolve::HighsPostsolveStack::AffinePrimalMap sep_primal_amap_;
      presolve::HighsPostsolveStack::AffinePrimalMap sep_dual_amap_;
      bool sep_ready_ = false;             // separation models built
      // Per-LL-row bound data retained by the OE builders (for the
      // projected z-free SD cut): Cix+/-, lambda-/+ (infinity = absent).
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

      bool has_lin_sd_;                 // lin_sd row + z auxiliaries present (-R)
      std::vector<Index> z_index_of_link_;  // link -> z column, -1 if none
      // Block row -> overestimator family (1 = classic first / OE1,
      // 2 = classic second / OE2, 3 = complementarity-substituted), recorded
      // only for facets added to model_ itself.  The families do DIFFERENT
      // jobs -- measured on interKP: OE2 carries the ROOT LEVEL (drop it and
      // the root LP falls to 0, and interKP-500-100-3-1 goes 178 nodes ->
      // 253013), while OE1 carries the COLLAPSE under branching (with
      // lambda_lo = 0 it reads z_p <= Cix_max*lambda_p, so branching lambda_p
      // to 0 forces z_p <= 0).  The regime-corner aggregates below need to
      // tell them apart.
      std::map<Index, int> sd_facet_family_;
      bool sd_corners_ready_ = false;       // vi_* filled by prepare_sd_corners
      Count compl_dominated_ = 0;   // C1 facets skipped as dominated by A2
      // Retained SD bound refiner (also handed to templates as the base
      // interface); see ~KktReformulation.
      std::shared_ptr<SdExprBoundRefiner> sd_refiner_;

      Count lambda_obbt_skipped_ = 0;          // max-lambda LPs avoided
      Count lambda_derived_count_ = 0;         // rows with a closed-form ub
      // Per LL row: the ClosedFormLambdaProvider bound, or -1.  Audit only.
      std::vector<double> closed_form_bound_;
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
      struct SdExactLink { Index u_col = -1; Real M = 0; Index x_col = -1; };
      std::vector<SdExactLink> sd_exact_links_by_row_;

      bool heur_root_done_;             // root heuristics already ran
      PadmRootOptions padm_opts_;
      std::unique_ptr<PadmProblem> padm_problem_;  // persistent across invocations

      // Greedy follower-response heuristic (root, peer of PADM).  HiGHS owns
      // the incumbent; greedy proposes through the same user-solution channel.
      bool greedy_enabled_ = false;
      // Table row name of the candidate inject_best actually injected
      // (empty: nothing injected).  Drives the report table's "used" star.
      std::string injected_heur_;
      Real greedy_secs_ = Real(0);         // wall time of the last greedy run
      // Cooperative cancel for the concurrent greedy root run: set once PADM
      // has finished and greedy has had its grace period, so a greedy pass much
      // longer than PADM is abandoned instead of blocking the callback.
      std::atomic<bool> greedy_cancel_{false};
      std::unique_ptr<GreedyHeuristic> greedy_;

      // Greedy runs ahead of PADM and its point becomes PADM's warm start +
      // objective cut (default at -j 1, see setup_root_heuristics).
      bool       greedy_first_ = false;
      bool       have_greedy_seed_ = false;
      Real       greedy_seed_obj_ = Real(1e300);
      RealVector greedy_seed_xy_;
      RealVector greedy_seed_duals_;
      /// Share of ALL rows that are upper-level rows containing lower-level
      /// variables; drives the greedy coupling gate.
      Real       coupling_frac_ = Real(0);

      // Root dual bound as of the root-heuristic callback: a candidate that
      // attains it is optimal, so the remaining root heuristics are skipped.
      Real root_dual_bound_ = Real(1e300);

      // ---- Root-heuristic budget (HBS_HEUR_POOL_K, 0 disables) ------------
      // ONE pool for the whole root-heuristic phase, drawn down in run order,
      // sized from the work the solve has ALREADY done rather than from a
      // fraction of the user's time limit.
      //
      // The old per-heuristic fractions (greedy 5%, PADM 10% of
      // bnb_time_limit) had two defects.  They made the SEARCH a function of
      // -t: on ex9_0_100 greedy got 15.0s / 3.0s / 2.0s at -t 300 / 60 / 40
      // and produced three different trees, so re-running with a larger limit
      // could return a worse answer.  And they were independent slices, so a
      // greedy that finished in 0.008s (2AP05-1) handed PADM nothing back.
      //
      // heur_clock() at the root callback measures presolve + root LP +
      // separation -- the only instance-intrinsic cost available at that
      // moment, in the same units the heuristics will spend, and (under the
      // default HBS_DETERMINISTIC) denominated in synthetic ticks rather than
      // wall clock.  So the pool is deterministic and scales with instance
      // hardness by construction.
      Real heur_pool_ = Real(0);      // total pool, det pseudo-seconds
      Real heur_spent_ = Real(0);     // drawn down by each heuristic in turn
      Real heur_pool_left() const
      { return std::max(Real(0), heur_pool_ - heur_spent_); }

      // LP-point rounding heuristic (side-fix + polish), peer of PADM and
      // greedy; built lazily at the first root callback (model_ is final
      // there).  Reuses compl_pairs_/compl_row_pairs_ directly.
      bool rounding_enabled_ = false;
      std::unique_ptr<rounding::BilevelRounding> rounding_;

      // pair-aware Feasibility Jump (root peer, seeded from the best
      // candidate; see bilevel_fj.hpp).  Owns a dedicated polisher: its
      // lane overlaps the rounding lane, which mutates rounding_'s model.
      bool fj_enabled_ = false;
      std::unique_ptr<fj::FjHeuristic> fj_;
      std::unique_ptr<rounding::BilevelRounding> fj_polisher_;

      // node-level FJ bursts (Dive origin), round_run_node-style budgeting
      // plus a node-pattern dedup across fires; reuses fj_/fj_polisher_.
      bool  fj_nodes_enabled_ = false;
      Real  fj_node_secs_ = Real(0);
      Count fj_node_runs_ = Count(0);
      Count fj_node_seen_ = Count(0);
      Count fj_node_backoff_ = Count(1);
      Count fj_node_nonimp_ = Count(0);
      std::unordered_set<std::string> fj_node_sigmas_;

      // node-level rounding re-fires (Dive origin), padm_run_node-style
      // budgeting plus a sigma dedup across fires
      bool  round_nodes_enabled_ = false;
      Real  round_node_secs_ = Real(0);
      Count round_node_runs_ = Count(0);
      Count round_node_seen_ = Count(0);
      Count round_node_backoff_ = Count(1);
      Count round_node_nonimp_ = Count(0);
      std::unordered_set<std::string> round_node_sigmas_;

      // Shared hard-stop for ALL node heuristics (padm/round/fj-node): after
      // node_heur_dry_max_ CONSECUTIVE Dive callbacks in which at least one
      // node heuristic actually ran but NONE improved the incumbent, latch
      // them all off for the rest of the solve.  Conservative: never fires
      // before a run has had its chance.  HBS_NODE_HEUR_DRY_MAX=0 opts out.
      // (motivating measurement: docs/heuristics.md)
      bool  node_heur_off_ = false;             // latched off for the solve
      Count node_heur_dry_streak_ = Count(0);   // consecutive dry Dive passes
      bool  node_heur_ran_this_call_ = false;   // any heuristic ran this call
      bool  node_heur_improved_this_call_ = false;  // any injected this call
      Count node_heur_dry_max_ = Count(std::max(
          0, ::highs::bilevel::util::hbs_env_int("HBS_NODE_HEUR_DRY_MAX", 8)));
      // COMBINED wall-budget cap across all three node heuristics: a single
      // shared pool (fraction of the B&B time limit) as the hard bound on
      // node-heuristic overhead; the per-heuristic 5% pools remain as a
      // secondary guard.  HBS_NODE_HEUR_POOL_FRAC=0 opts out.
      // (sizing rationale: docs/heuristics.md)
      Real node_heur_pool_frac_ = [] {
        const char* s = std::getenv("HBS_NODE_HEUR_POOL_FRAC");
        return Real(s ? std::max(0.0, std::atof(s)) : 0.02);
      }();
      // --- Deterministic effort accounting (HBS_DETERMINISTIC=1) ---------
      // In deterministic mode the wall-clock heuristic budgets are driven by
      // cumulative simplex WORK instead (synthetic_ticks, converted to
      // second-equivalents so every existing constant keeps its meaning).
      // (why ticks, calibration measurements: docs/determinism.md and
      //  det_effort.hpp)
      // "Elapsed", in the seconds every existing budget is written in.
      static Real heur_clock(const HighsCallbackOutput* d)
      {
        return det_effort()
          ? Real(d->synthetic_ticks) / det_ticks_per_sec()
          : Real(d->running_time);
      }
      // Sum of the three per-engine wall accumulators, i.e. total node-heur
      // wall so far.  Cheap to recompute from the existing *_secs_ members.
      Real node_heur_wall() const
      { return padm_node_secs_ + round_node_secs_ + fj_node_secs_; }
      bool node_heur_pool_exhausted() const
      {
        return node_heur_pool_frac_ > Real(0) &&
               node_heur_wall() >=
                   node_heur_pool_frac_ * padm_opts_.bnb_time_limit;
      }

      int  sc_diag_nodes_ = 0;             // strat-cut diagnostic node counter

      // One aggregated root-heuristics table instead of per-heuristic spew.
      struct HeurResult
      {
        std::string name;
        bool   has_obj;   // heuristic produced a bilevel point
        Real   obj;
        Real   secs;
      };
      std::vector<HeurResult> heur_results_;

      // RAII: silence std::cout for its lifetime (hides native PADM solver
      // output -- "Iterate ignored", "Improvement round", etc.).
      struct CoutSilencer
      {
        std::streambuf* old_;
        std::ostringstream sink_;
        CoutSilencer() : old_(std::cout.rdbuf()) { std::cout.rdbuf(sink_.rdbuf()); }
        ~CoutSilencer() { std::cout.rdbuf(old_); }
      };

      // Heuristics fire-count summary -- body in KktHeuristics.
      void
      print_heuristics_summary() const
      { KktHeuristics<Self>(const_cast<Self&>(*this))
          .print_heuristics_summary(); }

      // Distinct problems for the parallel root PADM portfolio (one per worker,
      // single-threaded subproblems); built once, cached across invocations.
      std::vector<std::unique_ptr<PadmProblem>> padm_portfolio_problems_;
      Real  padm_penalty0_ = Real(64);  // scale-aware penalty; node re-seeds use it
      Real  padm_ladder_penalty_ = Real(1);  // penalty that opened the last root run
      Real  padm_node_secs_ = Real(0);  // cumulative node-run wall clock
      Count padm_node_runs_ = Count(0);
      Count padm_node_seen_ = Count(0); // published node points seen
      Count padm_node_backoff_ = Count(1);  // skip cadence after dry runs
      Count padm_node_nonimp_ = Count(0);   // consecutive non-improving runs

      RelaxationMode relaxation_mode_;

      // Optional MIP warm-start vector (HBS_LOAD_SOL); applied at run_mip's
      // optimize (formerly wrapper Start()/optimize()).
      RealVector mip_start_;

    }; // class KktReformulation
  } // namespace core
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_KKT_REFORMULATION_CCT
