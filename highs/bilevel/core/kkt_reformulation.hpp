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
        , heur_root_done_(false)
        , heur_root_attempted_(false)
        , relaxation_mode_(relaxation_mode)
      {
        // Construction (dominated by parsing the MPS/aux pair) happens before
        // the solver's own clock starts; record it so solve() can charge it
        // to the "instance load" preparation phase.
        const auto t0 = std::chrono::steady_clock::now();
        ::highs::bilevel::util::hgs_init(model_);
        InstanceLoader loader(mps_filename, aux_filename);
        data_ = loader.get_instance_data();
        construction_time_ = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t0).count();
      }

      ~KktReformulation() = default;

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
        // here, before any McCormick/SD machinery reads them, so every
        // consumer sees them. TIGHTEN ONLY: ll_presolve's dual zeroing and the FBBT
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
      // not free (scans the LL block), so compute it once per instance.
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
        //
        // The bounds are read off model_ (hgs_lb/hgs_ub), NOT off
        // data_.primal_vars, so that this row and build_sd_base_form() -- the
        // second strong-duality row, which already reads model_ -- can never
        // disagree on lb^T mu_lb - ub^T mu_ub.  The two agree today only
        // because nothing writes a primal column bound on model_ after
        // ModelBuilder::hpr (MEASURED: 282 builds over the 434 curated
        // instances, 0 divergences); any future primal tightening on model_
        // would silently split them, and a strong-duality row built from
        // bounds the model no longer has is not a valid inequality.  model_
        // is the authority because it is the system actually solved.
        const Index n_ll = data_.ll_num_primal_constraints;
        for (Index k = 0; k < data_.ll_num_var_with_lb; ++k)
          {
            const Real lbv = ::highs::bilevel::util::hgs_lb(
              model_, data_.ll_var_with_lb_idxs[k]);
            if (lbv == Real(0)) continue;
            sd_idx.push_back(first_dual_var_idx_ + n_ll + k);
            sd_val.push_back(lbv);
          }
        for (Index k = 0; k < data_.ll_num_var_with_ub; ++k)
          {
            const Real ubv = ::highs::bilevel::util::hgs_ub(
              model_, data_.ll_var_with_ub_idxs[k]);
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
              bool complementarity_root_cuts = true,
              bool complementarity_node_cuts = false,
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
        // piece of side-data (sd_capbound,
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
        // SCOPE, 2026-09-15: there are now TWO gates off the same fraction,
        // with two thresholds and two knobs, because they decide two
        // different things and must be attributable separately.
        //   HBS_GREEDY_COUPLING_MAX (default 0.10, unchanged) DISABLES the
        //     bound-move SWEEP above the threshold.
        //   HBS_GREEDY_COUPLING_ORDER_MAX (default 0.15) ORDERS the
        //     COMPLETION: above it greedy's completion still runs, but PADM
        //     runs FIRST and greedy after it; at or below, greedy opens the
        //     chain as before.
        // They were briefly one number at 0.15, which silently RE-ENABLED
        // the sweep on every instance whose coupling fraction lies in
        // (0.10, 0.15] -- two behaviour changes on one knob, and a
        // regression in that band attributable to neither.  The sweep's
        // threshold therefore stays where its evidence put it.
        //
        // Why ordering and not disabling.  A high coupling fraction is
        // exactly the signal that an ARBITRARY follower completion cannot
        // satisfy the upper-level rows, so greedy's point is likely WEAK
        // there.  A weak point is not merely useless, it is expensive: it
        // takes the chain's opening slot, it draws down the soft pool, and
        // it flips the "no point exists yet" cap override that hands PADM
        // the whole remaining effort (kkt_heuristics.hpp, padm_run_root's
        // min_cap).  So greedy must not PRE-EMPT PADM here -- but it should
        // still get its shot afterwards, because when PADM comes back empty
        // greedy's point is the only one there is.
        //
        // MEASURED, 19 instances, both signs present:
        //   neos-933966_50_50 (coupling 0.2594, minimisation) greedy-first
        //     shipped 484405 against PADM's 12320 -- a 39x loss, mechanism
        //     confirmed: greedy's point collapsed padm-alt from 25.45 s
        //     (finding 12320) to 3.37 s (finding nothing).
        //   neos-934278_50_50 (coupling 0.2986) PADM finds nothing either
        //     way and greedy's 468435 is still accepted -- the first primal
        //     ever produced on that instance.
        // Reverting to "disable the completion above the threshold" would
        // recover the first and throw the second away.
        //
        // Ordering alone recovers 934278 but NOT 933966, and the reason
        // matters: greedy's PRIMARY pass still produces its point before
        // padm-alt is reached, so have_point() is already true there and
        // padm-alt's cap still collapses to 0.  The budget comes back from
        // the QUALITY gate (HBS_HEUR_SKIP_GAP, kkt_heuristics.hpp), which
        // stops a 99.93%-gap point from counting as a point.  The two are
        // one change in two commits.
        //
        // The SWEEP keeps the gate as a DISABLE: its evidence is a COST
        // argument (2*|cand_| follower LPs per committed move against 0 hits
        // in 16 gated instances) and nothing about the completion's
        // tie-break makes a hill climb over rejected leaders cheaper.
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
          // The SWEEP threshold: unchanged at 0.10, where the hit table put
          // it.  Raising it would hand the sweep back to instances whose
          // fraction lies in (0.10, 0.15], which no measurement asked for.
          Real coupling_max = Real(0.10);
          if (const char* cm = std::getenv("HBS_GREEDY_COUPLING_MAX"))
            coupling_max = Real(std::atof(cm));
          // The ORDER threshold: 0.15, also inside the measured 0.091 /
          // 0.148 gap.  It may sit higher than the sweep's because it only
          // decides an ORDER -- crossing it costs a position in the chain,
          // not a heuristic.
          Real coupling_order_max = Real(0.15);
          if (const char* om = std::getenv("HBS_GREEDY_COUPLING_ORDER_MAX"))
            coupling_order_max = Real(std::atof(om));
          const bool sweep_gated = coupling_frac_ > coupling_max;
          const bool order_gated = coupling_frac_ > coupling_order_max;
          // The bound-move SWEEP ships OFF (HBS_GREEDY_SWEEP=1 restores it,
          // still coupling-gated).  It was measured on the full curated set
          // and the case for it did not survive.
          //
          // Shipped cost: 33 fires, 248.9 s, of which 237.0 s (95%) is spent
          // on 30 fires that improve NOTHING.  One round of the hill climb is
          // 2*|cand_| follower LPs, so a single non-improving scan is the
          // whole bill -- and the loop already stops after the first
          // non-improving round, so there is no stall rule left to add.
          //
          // Its four improvements were then re-run with the sweep disabled,
          // which is the check that decides it:
          //
          //   normalClique40-90-8   Opt 20, 0.93 s ->  Opt 20, 0.28 s  (3.3x FASTER)
          //   BCPIns_10_9_1..._K10  Opt  5, 0.01 s ->  Opt  5, 0.01 s  (identical)
          //   cmflsp50-24-8-8_0_100 54825895.4869  ->  54825895.4869   (identical)
          //   nursesched-...-hint03 44239.90       ->  44254.53        (0.033% worse, TL)
          //
          // The two proven optima do NOT depend on the sweep: with it off,
          // root cut separation drives the bound to the optimum anyway
          // (`5 rounds, 18 cuts, objective 20` and `5 rounds, 8 cuts,
          // objective 5`).  The sweep was racing separation to an answer
          // separation produces for free, and winning by 0.84 s of its own
          // time.  cmflsp is unchanged because round-cand was already
          // polishing greedy-root's raw point to 60363024.944 in both arms.
          //
          // So the whole demonstrated contribution is 0.033% on ONE instance
          // that times out either way, for 248.9 s.
          //
          // Its objective is also load-dependent: cmflsp improved 0.27% at a
          // 15.02 s cap and NOT AT ALL at 11.19 s, because the climb is
          // stopped by a steady_clock stopwatch against a tick-denominated
          // budget.  One of the four "improvements" was a lottery ticket.
          greedy_sweep_enabled_ =
            !sweep_gated
            && ::highs::bilevel::util::hbs_env_on("HBS_GREEDY_SWEEP", false);
          greedy_after_padm_    = order_gated;
          // The gate now stops the COMPLETION too, not just the sweep, and
          // that is a REVERT: before the follower-completion merge
          // `coupling > coupling_max` disabled greedy-root entirely.  The
          // merge quietly narrowed it to the sweep alone, and the 434
          // attribution sweep priced what that widening bought.  Above the
          // threshold, across 103 instances:
          //
          //     engine        tot_s   found   SURVIVED   surv&opt
          //     greedy-root  1007.2      81          1          0
          //     padm-root     284.6      87         75         35
          //     padm-alt       42.0      61         11          5
          //
          // greedy-root is the most expensive engine in the chain there and
          // its point survives ONCE, with no proven optimum -- PADM has
          // already produced something better by the time it runs.  1007.2 s
          // of the 1271.2 s greedy-root spends over the whole curated set is
          // in this bucket, concentrated in four instances that each burn
          // 170-254 s and find NOTHING (cuanza_50_50, jarama_50_50, ex9, ex10)
          // and in sing44/sing326 at 78.4 s and 66.8 s, likewise nothing.
          //
          // The one survival is `neos-934278_50_50` (coupling 0.2986), the
          // instance the merge was kept for.  Measured before deciding, at
          // -t 300: with greedy it reports 468435 against a dual of 259.5 --
          // a 99.94% gap on a TIME LIMIT solve -- and the incumbent then arms
          // a 15.1 s complementarity probe that moves the bound by zero.
          // With HBS_GREEDY=0, PADM gets the freed budget, runs four passes,
          // and finds nothing: primal inf, SAME dual 259.5, 138 vs 136 nodes.
          // So what the gate costs is one worthless-but-feasible point on an
          // instance that times out either way.
          //
          // NOTE: at the shipped defaults this makes `greedy_after_padm_`
          // unreachable -- greedy is off above 0.10, so it can never be
          // ordered after PADM above 0.15.  The ordering path is retained,
          // not deleted, because it becomes live again the moment
          // HBS_GREEDY_COUPLING_MAX is raised above the order threshold, and
          // that is exactly how the threshold would be re-tuned.
          // HBS_GREEDY_COUPLING_GATES_COMPLETION=0 restores the merge's
          // sweep-only behaviour.
          const bool gate_completion =
            ::highs::bilevel::util::hbs_env_on(
              "HBS_GREEDY_COUPLING_GATES_COMPLETION", true);
          const bool completion_gated =
            gate_completion && sweep_gated && greedy_enabled_;
          if (completion_gated)
            {
              if (opts.mode != 0)
                std::cout << "[greedy-root] disabled: " << coupling_frac_
                          << " of all rows are upper-level rows containing "
                             "lower-level variables (> " << coupling_max
                          << ")\n";
              greedy_enabled_ = false;
            }
          if (greedy_enabled_ && sweep_gated && opts.mode != 0)
            std::cout << "[greedy-root] bound-move sweep disabled: "
                      << coupling_frac_
                      << " of all rows are upper-level rows containing "
                         "lower-level variables (> " << coupling_max
                      << "); the completion still runs\n";
          if (greedy_enabled_ && order_gated && opts.mode != 0)
            std::cout << "[greedy-root] PADM runs first: " << coupling_frac_
                      << " of all rows are upper-level rows containing "
                         "lower-level variables (> " << coupling_order_max
                      << "); the completion still runs, after PADM\n";
        }

        // LP-point rounding (side-fix + polish), the cheapest peer: one
        // warm LP per root point.  HBS_ROUND=0 opts out; HBS_ROUND_NODES=0
        // keeps the root run but disables the node re-fires.
        rounding_enabled_ = ::highs::bilevel::util::hbs_env_on("HBS_ROUND", true);
        // The two rounding lanes do OPPOSITE jobs and the 434 attribution
        // sweep separated them cleanly, so they now have separate switches.
        //
        //   round-relax  PRODUCER: rounds the relaxation point.  326 runs,
        //                324.3 s, 239 of them find nothing, 48 produce a
        //                point WORSE than what is in hand, and it survives
        //                as the best heuristic point exactly TWICE.  Both
        //                survivals were re-run with rounding off and neither
        //                changes an outcome: satellites2-60-fs_50_50 gives
        //                -15 instead of -14.9994949431, which the 0.01% gap
        //                tolerance already accepts (Optimal either way), and
        //                general30-30-20-20-20-8 reaches the same
        //                186.097560976 in 1763 nodes and 0.21 s more.  It
        //                also feeds round-cand 66 candidates for ONE
        //                improvement, and that one is above the coupling
        //                gate.  324.3 s for nothing that changes an answer.
        //                SHIPS OFF; HBS_ROUND_RELAX=1 restores it.
        //
        //   round-cand   IMPROVER: re-optimises the leader objective over
        //                each found candidate's own complementarity pattern.
        //                45.4 s, and it STAYS ON -- see the polish asymmetry
        //                at its call site.
        round_relax_enabled_ =
          rounding_enabled_ &&
          ::highs::bilevel::util::hbs_env_on("HBS_ROUND_RELAX", false);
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
            else if (opts.mode != 0 && greedy_->fc_num_elastic() > 0)
              std::cout << "[greedy-root] completion tie-break armed ("
                        << greedy_->fc_num_elastic()
                        << " coupling upper-level rows)\n";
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
        // First-class invocation: the MIP core drives the heuristics
        // through the HighsMipHeuristicHook at its native call points
        // (first root LP before separation, per incumbent-less separation
        // round, end of root, node cadence) -- see run_heuristics in
        // kkt_heuristics.hpp.  This replaces the kCallbackMipUserSolution
        // route, whose only seeded root call point was END of root: a
        // separation loop that ate the whole budget starved the heuristics
        // outright (neos-934278_0_100 with root cuts).
        heur_hook_.owner = this;
        model_.setMipHeuristicHook(&heur_hook_);
      }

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
      sd_row_contributes_nothing(Index p) const
      {
        // Order matters: row_has_empty_d() is the RANGE-GUARDED query, so a
        // stray out-of-range row index short-circuits here and never reaches
        // the column read below.
        if (!ll_presolve_.row_has_empty_d(p)) return false;
        const Index dual_col = data_.num_primal_vars + p;
        return ::highs::bilevel::util::hgs_lb(model_, dual_col) == Real(0.0) &&
               ::highs::bilevel::util::hgs_ub(model_, dual_col) == Real(0.0);
      }

      // Base linear form of the SD row:
      //   d_l^T y - b^T lambda + lb^T lambda_lb - ub^T lambda_ub
      // over the KKT model's columns.
      void
      build_sd_base_form(IndexVector& base_idx, RealVector& base_val)
      {
        auto push = [&](Index j, Real v) {
          if (v != Real(0.0)) {
            base_idx.push_back(j);
            base_val.push_back(v);
          }
        };
        for (Count p = 0; p < data_.dl.num_nonzeros(); ++p)
          push(data_.dl.index(p), data_.dl.value(p));
        for (Count p = 0; p < data_.b.num_nonzeros(); ++p)
          {
            const Index ll_row =
              data_.b.index(p) - data_.ul_num_primal_constraints;
            // C1.e: -b_p*lambda_p is identically 0 on an empty-D row, so the
            // entry would be pure bookkeeping -- carried through
            // remapSdTemplate on every presolve round for nothing.  (Why this
            // is not the forbidden term drop: sd_row_contributes_nothing.)
            if (sd_row_contributes_nothing(ll_row)) continue;
            push(data_.num_primal_vars + ll_row, -data_.b.value(p));
          }
        for (Index p = 0; p < data_.ll_num_var_with_lb; ++p)
          push(data_.num_primal_vars + data_.ll_num_primal_constraints + p,
               ::highs::bilevel::util::hgs_lb(model_, data_.ll_var_with_lb_idxs[p]));
        for (Index p = 0; p < data_.ll_num_var_with_ub; ++p)
          push(data_.num_primal_vars + data_.ll_num_primal_constraints
                 + data_.ll_num_var_with_lb + p,
               -::highs::bilevel::util::hgs_ub(model_, data_.ll_var_with_ub_idxs[p]));
      }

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
            // C1.e: z_p = lambda_p*(C_p x) is identically 0 on an empty-D
            // row, so the link carries no content -- only an expr vector to
            // remap and a corner box to intersect at every root rebuild.
            // (Why this is not the forbidden term drop:
            // sd_row_contributes_nothing.)
            if (sd_row_contributes_nothing(p)) continue;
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
      first_oes_cix_plus_pass(Index n_ll)
      {
        // Already filled by prepare_sd_corners (the coverage gate): reusing
        // it is what keeps the gate from doubling the work.
        if (sd_corners_ready_) return;
        for (Index p = 0; p < n_ll; ++p)
          {
            const SparseVector& C_i = C_rows_for_primal_var_idxs_[p];
            if (C_i.num_nonzeros() == 0) continue;
            Real lo = Real(0.0), hi = Real(0.0);
            cix_box_bounds(C_i, lo, hi);
            vi_cix_plus_[p] = hi;
          }
      }

      // Row-wise cache of the coupling matrix C, keyed by lower-level row.
      // Plain model data, not separation state: the overestimators are built
      // from committed column bounds without any separation model at all,
      // and the first version of that path core-dumped on an empty cache.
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

      // Interval bounds of C_i x over the model's column box, saturating so
      // one unbounded term does not produce a NaN.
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
      first_uncovered_sd_link() const
      {
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        const Index n_ll = data_.ll_num_primal_constraints;
        for (Index p = 0; p < n_ll; ++p)
          {
            // Only links that would actually enter lin_sd can make it vacuous.
            if (p >= (Index) C_rows_for_primal_var_idxs_.size()) break;
            if (C_rows_for_primal_var_idxs_[p].num_nonzeros() == 0) continue;
            // C1.e: setup_sd_aggregate_root_template no longer emits a link
            // for this row, so it is not in the sum and cannot make it
            // vacuous.  This removes rows from the SET being iterated; the
            // ACCEPTANCE RULE below is untouched and still demands OE1 or
            // OE2 of every link that remains.
            //
            // NOT a pure no-op, and the difference was measured rather than
            // reasoned about.  Judging an empty-D link on its merits used to
            // accept it via the trivially finite [0, 0] lambda corners --
            // but ONLY when the row's C_p x box also had a finite side, since
            // have1 still wants Cix+ < inf and have2 still wants Cix- > -inf.
            // An empty-D row whose C_p x is unbounded in BOTH directions was
            // therefore REJECTED, and rejecting one link discards the whole
            // block: the gate was demanding an estimate of a term that is
            // identically zero.  Over the 434 curated instances this changes
            // exactly ONE verdict -- neos-476283_50_50, where old link 1362
            // is such a row and the block flips from skipped to installed
            // (2419 links, all of them classic-covered).  The installed row
            // is valid: every emitted term carries OE1/OE2 and every omitted
            // term is 0, so nothing was estimated away.
            if (sd_row_contributes_nothing(p)) continue;
            // OE1 (aggregated in HighsSdRootAggregate): needs a finite max
            // C_i x AND a finite lambda lower corner.
            //
            // This used to read `(initial_lambda_bounds || vi_lam_lo_[p] >
            // -inf)`, because under -I the corner was not filled by a bound
            // LP and the gate had to take the caller's word for it.  Both
            // paths now read the same committed column bound (see the note
            // below), so the disjunct would let the gate declare OE1
            // "covered" for a link whose lambda lower corner is genuinely
            // -inf.  That yields a VACUOUS row rather than an invalid one --
            // intersectBox re-derives a finite presolved-space box -- but
            // there is no longer any reason to claim coverage we do not have.
            const bool have1 =
              vi_cix_plus_[p] < inf && vi_lam_lo_[p] > -inf;
            // OE2 (aggregated in HighsSdRootAggregate): needs a finite
            // lambda upper corner and
            // a finite min C_i x.
            const bool have2 = vi_lam_hi_[p] < inf && vi_cix_minus_[p] > -inf;
            if (!have1 && !have2) return p;   // early dropout: one is enough
          }
        return Index(-1);
      }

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
      screen_level()
      {
        static const int v =
          ::highs::bilevel::util::hbs_env_int("HBS_SD_GATE_SCREEN", 0);
        return v;
      }

      void
      screen_sd_gate()
      {
        if (screen_level() <= 0) return;
        ensure_c_rows();
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        const Index n_ll = data_.ll_num_primal_constraints;
        const std::vector<SparseVector> D_rows = build_d_rows();
        const RealVector b_of = b_of_vector();

        // Per-family accumulators for the corner row R(w) and its constant.
        enum { kOE1 = 0, kOE2, kC1, kC2, kMix, kNumFam };
        static const char* fam_name[kNumFam] =
          { "OE1", "OE2", "C1", "C2", "MIX" };
        std::vector<std::map<Index, Real>> acc(kNumFam);
        RealVector konst(kNumFam, Real(0.0));
        std::vector<Count> armed(kNumFam, Count(0));
        for (int f = 0; f < kNumFam; ++f)
          {
            IndexVector bi; RealVector bv;
            build_sd_base_form(bi, bv);
            for (Count k = 0; k < (Count) bi.size(); ++k) acc[f][bi[k]] += bv[k];
          }

        Count links = 0, exact = 0, free_dual = 0, uncovered = 0;
        Count cix_hi_inf = 0, cix_lo_inf = 0, lam_hi_inf = 0, lam_lo_inf = 0;
        Count classic = 0, compl_only = 0;
        // Blocker anatomy: which single missing quantity would cover it.
        Count blk_lam_only = 0, blk_box_only = 0, blk_both = 0;
        // Q3 census: links whose lambda is ALREADY PINNED to [0,0] by some
        // reduction (dead row, FBBT commit, C1.d, C1.e, ...).  For those
        // z_p = lambda_p*expr_p is identically 0, so every McCormick facet we
        // emit for them is arithmetic over a settled product.  Split by
        // whether C1.e's empty-D rule is the cause, so the PRE-EXISTING
        // population can be read off with HBS_LL_EMPTY_D=0.
        Count pinned_links = 0, pinned_emptyd = 0, pinned_other = 0;
        for (Index p = 0; p < n_ll; ++p)
          {
            if (p >= (Index) C_rows_for_primal_var_idxs_.size()) break;
            const SparseVector& C_i = C_rows_for_primal_var_idxs_[p];
            if (C_i.num_nonzeros() == 0) continue;
            ++links;
            const Index u_col = data_.num_primal_vars + p;
            const Real Ul = vi_lam_lo_[p], Uh = vi_lam_hi_[p];
            const Real Eu = vi_cix_plus_[p], El = vi_cix_minus_[p];
            const SparseVector& D_i = D_rows[p];
            Real Vl = Real(0.0), Vh = Real(0.0);
            cix_box_bounds(D_i, Vl, Vh);
            const Real b_p = b_of[p];

            if (Ul <= -inf && Uh >= inf) ++free_dual;
            if (Eu >= inf) ++cix_hi_inf;
            if (El <= -inf) ++cix_lo_inf;
            if (Uh >= inf) ++lam_hi_inf;
            if (Ul <= -inf) ++lam_lo_inf;

            if (Ul == Real(0.0) && Uh == Real(0.0))
              {
                ++pinned_links;
                if (D_i.num_nonzeros() == 0) ++pinned_emptyd; else ++pinned_other;
              }
            const bool is_exact = (D_i.num_nonzeros() == 0);
            const bool h1 = Eu < inf && Ul > -inf;
            const bool h2 = Uh < inf && El > -inf;
            const bool h3 = Ul > -inf && Vl > -inf;
            const bool h4 = Uh < inf && Vh < inf;
            if (is_exact) ++exact;
            if (h1 || h2) ++classic;
            else if (is_exact || h3 || h4) ++compl_only;
            else
              {
                ++uncovered;
                // A link is coverable by C1 as soon as BOTH lam_lo and the
                // D_p y lower corner are finite.  Split the blockers by which
                // of the two is missing: a free dual needs a derived lambda
                // range, an unbounded D_p y needs follower column bounds.
                // They are different levers with different costs.
                const bool lam_ok = Ul > -inf;
                const bool box_ok = Vl > -inf;
                if (!lam_ok && box_ok) ++blk_lam_only;
                else if (lam_ok && !box_ok) ++blk_box_only;
                else ++blk_both;
                // HBS_SD_GATE_SCREEN=2: name the FIRST few blocking links and
                // the offending column, so an "N links block the whole block"
                // instance can be costed without guessing which bound is
                // missing.
                if (screen_level() >= 2 && uncovered <= Count(8))
                  {
                    std::cout << "[sd-gate-screen]   blocker link " << (long long) p
                              << ": lam [" << Ul << ", " << Uh << "]"
                              << (Ul <= -inf && Uh >= inf ? " FREE-DUAL" : "")
                              << ", Cx [" << El << ", " << Eu << "] (nnz "
                              << (long long) C_i.num_nonzeros() << ")"
                              << ", Dy [" << Vl << ", " << Vh << "] (nnz "
                              << (long long) D_i.num_nonzeros() << ")\n";
                    auto blame = [&](const char* tag, const SparseVector& v) {
                      Count shown = 0;
                      for (Count e = 0; e < v.num_nonzeros() && shown < Count(3); ++e)
                        {
                          const Index c = v.index(e);
                          const Real cl = ::highs::bilevel::util::hgs_lb(model_, c);
                          const Real cu = ::highs::bilevel::util::hgs_ub(model_, c);
                          if (cl > -inf && cu < inf) continue;
                          std::cout << "[sd-gate-screen]     " << tag
                                    << " unbounded col " << (long long) c
                                    << " coeff " << v.value(e) << " box ["
                                    << cl << ", " << cu << "]\n";
                          ++shown;
                        }
                    };
                    blame("C", C_i);
                    blame("D", D_i);
                  }
                continue;
              }

            // Add each armed family's UB_p to its corner row.  MIX takes the
            // family with the smallest box-max of UB_p (least overestimation
            // over the whole box) -- mixing is sound, only TERM-dropping is
            // not (HighsLp.h:188).
            Real best_hi = inf; int best = -1;
            auto add = [&](int f, const std::map<Index, Real>& G, Real K) {
              for (const auto& t : G) acc[f][t.first] += t.second;
              konst[f] += K;
              ++armed[f];
            };
            auto ub_hi = [&](const std::map<Index, Real>& G, Real K) {
              SparseVector v;
              for (const auto& t : G) v.add_entry(t.first, t.second);
              Real lo = Real(0.0), hi = Real(0.0);
              cix_box_bounds(v, lo, hi);
              return hi >= inf ? inf : hi + K;
            };
            std::map<Index, Real> G[kNumFam]; RealVector K(kNumFam, Real(0.0));
            if (is_exact)
              {
                // z_p = b_p*lam_p exactly; file it under C1 (its Vl=Vh=0
                // degenerate case) so a D=0 instance can still be covered.
                G[kC1][u_col] += b_p; K[kC1] = Real(0.0);
              }
            else
              {
                if (h3)
                  {
                    G[kC1][u_col] += b_p - Vl;
                    for (Count e = 0; e < D_i.num_nonzeros(); ++e)
                      G[kC1][D_i.index(e)] += -Ul * D_i.value(e);
                    K[kC1] = Ul * Vl;
                  }
                if (h4)
                  {
                    G[kC2][u_col] += b_p - Vh;
                    for (Count e = 0; e < D_i.num_nonzeros(); ++e)
                      G[kC2][D_i.index(e)] += -Uh * D_i.value(e);
                    K[kC2] = Uh * Vh;
                  }
              }
            if (h1)
              {
                G[kOE1][u_col] += Eu;
                for (Count e = 0; e < C_i.num_nonzeros(); ++e)
                  G[kOE1][C_i.index(e)] += Ul * C_i.value(e);
                K[kOE1] = -Ul * Eu;
              }
            if (h2)
              {
                G[kOE2][u_col] += El;
                for (Count e = 0; e < C_i.num_nonzeros(); ++e)
                  G[kOE2][C_i.index(e)] += Uh * C_i.value(e);
                K[kOE2] = -Uh * El;
              }
            const bool have[kNumFam] = { h1, h2, is_exact || h3, h4, false };
            for (int f = 0; f < kC2 + 1; ++f)
              {
                if (!have[f]) continue;
                add(f, G[f], K[f]);
                // Smallest box-max of UB_p wins.  An infinite box-max is
                // still a VALID estimate (it only risks vacuity), so a
                // family must be picked even when every candidate is
                // infinite -- otherwise MIX silently under-counts its own
                // coverage and reads as un-armed.
                const Real hi = ub_hi(G[f], K[f]);
                if (best < 0 || hi < best_hi) { best_hi = hi; best = f; }
              }
            if (best >= 0) add(kMix, G[best], K[best]);
          }

        // Vacuity margin of every family that covers ALL links.
        std::cout << "[sd-gate-screen] links " << (long long) links
                  << ", classic-covered " << (long long) classic
                  << ", compl-only " << (long long) compl_only
                  << ", exact(D=0) " << (long long) exact
                  << ", uncovered " << (long long) uncovered
                  << ", free-dual " << (long long) free_dual << "\n";
        std::cout << "[sd-gate-screen] lambda pinned to [0,0] on "
                  << (long long) pinned_links << " of " << (long long) links
                  << " links (empty-D " << (long long) pinned_emptyd
                  << ", other cause " << (long long) pinned_other << ")\n";
        if (uncovered > Count(0))
          std::cout << "[sd-gate-screen] blockers by missing quantity: "
                    << "lambda-range-only " << (long long) blk_lam_only
                    << ", Dy-box-only " << (long long) blk_box_only
                    << ", both " << (long long) blk_both << "\n";
        std::cout << "[sd-gate-screen] infinite corners: max Cx "
                  << (long long) cix_hi_inf << ", min Cx "
                  << (long long) cix_lo_inf << ", lam ub "
                  << (long long) lam_hi_inf << ", lam lb "
                  << (long long) lam_lo_inf << " (of " << (long long) links
                  << ")\n";
        for (int f = 0; f < kNumFam; ++f)
          {
            if (armed[f] != links || links == 0)
              {
                std::cout << "[sd-gate-screen] " << fam_name[f]
                          << ": armed " << (long long) armed[f] << "/"
                          << (long long) links << " -- no corner\n";
                continue;
              }
            SparseVector row;
            for (const auto& t : acc[f])
              if (t.second != Real(0.0)) row.add_entry(t.first, t.second);
            Real lo = Real(0.0), hi = Real(0.0);
            cix_box_bounds(row, lo, hi);
            const Real margin = (lo <= -inf) ? -inf : lo + konst[f];
            std::cout << "[sd-gate-screen] " << fam_name[f]
                      << ": armed " << (long long) links << "/"
                      << (long long) links << ", nnz "
                      << (long long) row.num_nonzeros() << ", margin "
                      << margin << (margin >= Real(0.0) ? "  VACUOUS"
                                                        : "  has content")
                      << "\n";
          }
      }

      // Fill the four corner arrays ONCE, using exactly the sources the
      // builders use, so the gate decides on the same numbers that would be
      // built from and the builders do not repeat the work (which under OBBT
      // means repeating the bound LPs).
      void
      prepare_sd_corners()
      {
        ensure_c_rows();
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        const Index n_ll = data_.ll_num_primal_constraints;
        vi_cix_plus_.assign(n_ll, Real(0.0));
        vi_lam_lo_.assign(n_ll, Real(0.0));
        vi_lam_hi_.assign(n_ll, inf);
        vi_cix_minus_.assign(n_ll, Real(0.0));

        first_oes_cix_plus_pass(n_ll);                   // -> vi_cix_plus_

        for (Index p = 0; p < n_ll; ++p)
          {
            const SparseVector& C_i = C_rows_for_primal_var_idxs_[p];
            if (C_i.num_nonzeros() == 0) continue;
            const Index dual_idx = data_.num_primal_vars + p;

            // Read the lambda corners from the COLUMN bounds committed to
            // model_.  (Under -I / initial_lambda_bounds the bounds are
            // already committed there too, so both cases read the same
            // place -- they only diverged while the OBBT bound sweep
            // existed.)  Reading is not optional: leaving the vi_lam_lo_
            // vector at its 0 default instead asserts lambda_p >= 0 for
            // EVERY link, and intersectBox() in HighsSdRootAggregate takes
            // max(live_lo, stored_lo) -- so that 0 OVERRIDES a genuinely
            // free dual's -inf.  A link is built from a nonempty C row,
            // which an original '=' LL row (free dual) can perfectly well
            // have, and OE1 plus the C1 family are invalid wherever that
            // lambda_p goes negative.
            vi_lam_lo_[p] = Real(::highs::bilevel::util::hgs_lb(model_, dual_idx));

            Real lami_plus = derived_lambda_ub(p);
            if (lami_plus < Real(0))
              lami_plus = Real(::highs::bilevel::util::hgs_ub(model_, dual_idx));
            vi_lam_hi_[p] = lami_plus;

            Real cix_hi = Real(0.0);
            cix_box_bounds(C_i, vi_cix_minus_[p], cix_hi);
          }
        sd_corners_ready_ = true;
      }

      // HBS_R_COMPL_OES: whether the -R root-aggregation template carries
      // the complementarity-substituted forms (setup_sd_aggregate_root_template
      // reads == 1, the default).  Historical values: =1 once meant "all
      // static compl facets" and =2 "violated only" in the DELETED static
      // z-block; the row builders are gone, only the template gate remains.
      static int
      r_compl_oes()
      {
        // DEFAULT 1 (compl forms in the template); anything else disables
        static const int v =
          ::highs::bilevel::util::hbs_env_int("HBS_R_COMPL_OES", 1);
        return v;
      }

      void
      configure(Count threads, bool output)
      {
        ::highs::bilevel::util::hgs_param(model_, util::SolverIntParam::NUM_THREADS, IntValue(threads), false);
        ::highs::bilevel::util::hgs_param(model_, util::SolverIntParam::OUTPUT_FLAG, IntValue(output ? 1 : 0), false);
      }

      // Accessors
      const InstanceData& instance_data()  const { return data_; }
      RelaxationMode        relaxation_mode() const { return relaxation_mode_; }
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
        // This point is already the LEADER OPTIMUM over its own
        // complementarity pattern -- set by the rounding engine, whose whole
        // job that is.  round-cand's argument for re-polishing such a point
        // is empty: it decodes the point, every member the producer fixed to
        // zero IS zero, so the argmin decode reconstructs the SAME pattern
        // and re-solves the SAME LP.  See polish_candidate for the measured
        // form of that claim and for why the skip nevertheless ships OFF.
        bool leader_optimal_on_pattern = false;
      };

      // Cross-heuristic bus type: the portfolio's shared incumbent, extended
      // with an epoch counter (see shared_incumbent.hpp).  PADM workers and
      // FJ publish improving points here; PADM improvement rounds cut below
      // the bus best, FJ adopts better bus points as seed + cutoff.
      using HeurBus = padm_heuristic::PadmPortfolio::Incumbent;

      // Adapter the MIP core calls back through (Highs::setMipHeuristicHook,
      // installed by setup_root_heuristics).  Not owned by HiGHS; this
      // object outlives the model_ member it is installed on, so the
      // pointer can never dangle during a run.
      struct HeurHookAdapter final : HighsMipHeuristicHook
      {
        Self* owner = nullptr;
        void
        runHeuristics(HighsMipHeuristicCallPoint call_point,
                      const HighsCallbackOutput& data_out,
                      HighsCallbackInput& data_in) override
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
              KktHeuristics<Self>(*owner).run_heuristics(call_point, &data_out,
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

      bool heur_root_done_;             // root portfolio ran AND returned
      // Set BEFORE the portfolio pass, so it means "the portfolio has had
      // its shot", success or not.  sepa_round_heuristics gates on this and
      // not on heur_root_done_: the lane only has to wait its turn, and
      // tying it to completion turns a thrown portfolio into a silently
      // disabled lane for the rest of the solve.
      bool heur_root_attempted_;
      // The (original-space) root point the portfolio pass ran from.  The
      // end-of-root call point re-runs the portfolio only when the point
      // MOVED -- once per SEED, not once per solve (see
      // root_done_heuristics) -- and while no incumbent exists.
      RealVector heur_root_seed_;
      // HBS_ROOT_ROUND2: the end-of-root second round-relax has fired.  Once
      // per solve, like the portfolio's own latch -- a restart re-enters the
      // root and re-fires kRootDone, and the fixings a second fire would see
      // are the same ones (the probe is incumbent-gated, and the incumbent
      // survives the restart).  (see kkt_heuristics.hpp, root_done_round2)
      bool root_round2_done_ = false;
      // Pair-side faces the per-separation-round lane has already tried
      // (decode_key of the published point): a stalling loop that keeps
      // re-publishing the same face never pays twice.
      std::unordered_set<std::string> sepa_round_sigmas_;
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
      /// The coupling gate's verdict for the bound-move SWEEP, which it
      /// still DISABLES, at its own threshold HBS_GREEDY_COUPLING_MAX
      /// (0.10, where the hit table put it; cost argument, see the gate).
      bool       greedy_sweep_enabled_ = true;
      /// The COMPLETION's verdict, off a SEPARATE threshold
      /// (HBS_GREEDY_COUPLING_ORDER_MAX, 0.15), which only ORDERS:
      /// true => PADM opens the root chain and greedy's completion runs
      /// after it, in both the primary and the alternate-seed pass.  High
      /// coupling means an arbitrary completion probably cannot satisfy the
      /// upper-level rows, so its point must not pre-empt PADM -- but it
      /// still runs, because when PADM is empty it is the only point there
      /// is (see the gate for the two measured instances).
      bool       greedy_after_padm_ = false;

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
      // 2026-09-15 REDESIGN.  The pool is now a SOFT budget for the whole
      // consecutive chain (completion -> PADM -> sweep), sized as a fixed
      // FRACTION of the user's time limit instead of from root work, and
      // checked BETWEEN engines rather than inside them:
      //
      //   * completion runs UNCAPPED (the wall deadline is its only bound).
      //     A truncated follower LP yields NOTHING -- that is the whole
      //     mechanism behind the five no-primal instances -- so cutting an
      //     engine off mid-run does not save work, it destroys it.
      //   * PADM then runs unconditionally while we are under the budget.
      //   * if an engine finishes with a POINT in hand and the accumulated
      //     heuristic spend is over the budget, the chain stops.  With NO
      //     point we keep going: a point is worth more than the budget.
      //
      // SIZING (HBS_HEUR_POOL_FRAC, default 0.05 -> 15 s at -t 300), and the
      // value was MEASURED, not assumed.  The old formula's two tails pull
      // in opposite directions and only one of them is visible from the
      // instances that motivated this:
      //
      //   * upper tail: `1.5 * root_work` gives ~117 s on
      //     neos-5104907-jarama_0_100 and ~84 s on neos-5049753-cuanza_0_100
      //     at -t 300 -- 39% and 28% of the user's limit.
      //   * lower tail, and this is the one that decides k: root_work is
      //     under a second on most of the curated set, so the pool is its
      //     `max(2, ...)` FLOOR.  The shipped, measured-best budget for the
      //     whole chain is therefore ~2 s on a typical instance, and any k
      //     that puts the pool far above that is not "a budget" -- it is a
      //     licence for the two engines that expand to fill one.
      //
      // Measured with the redesign in place, root-heuristic seconds at -t 300
      // (`bd131ac21` in brackets), objective identical in every cell:
      //     tbfp-network_0_100     k=0.10  33.3   k=0.05 15.2   k=0.02  8.4  [8.6]
      //     eilA101-2_0_100        k=0.10  32.7   k=0.05 (n/a)  k=0.02  6.8  [6.9]
      //     supportcase6_0_100     k=0.10  43.3                              [4.1]
      // i.e. the larger pools bought 25-40 s of PADM and bound-move sweep
      // per instance and changed NO objective.  The two pathologies are far
      // above any of these values, so they trip the between-engine check at
      // every k.
      //
      // 0.05 (2026-09-15, user decision).  Two things to be honest about.
      //
      // First, the sweep above was taken with ROUNDING OUTSIDE the budget:
      // round-relax and the polish ran whatever the pool said, so a pool
      // sized against the engines it did bound was sized against an
      // incomplete chain.  The rounding tax is real and measured -- 9.17 s
      // on neos-5104907-jarama_0_100 -- and raising the fraction is what
      // leaves room for it once a rule brings it in.
      //
      // Second, and this is the part a later reader would otherwise get
      // wrong: rounding is NOT in the budget at the shipped default.
      // HBS_HEUR_ROUND_BUDGETED ships OFF, because round-relax (producer)
      // and round-cand (improver) want opposite treatment and a blanket
      // stop suppresses the improver.  So this raise does not yet buy the
      // slack it was asked for; it makes the room ahead of the rule, and
      // what it costs meanwhile is bounded by the sweep above -- the two
      // capped engines expand into a bigger pool and change no objective.
      //
      // 15 s at -t 300, with the cheap end of the set still bounded below
      // by the same 2 s floor.
      // HBS_HEUR_POOL_FRAC=0 restores the old root-work formula.
      Real heur_pool_ = Real(0);      // total pool, det pseudo-seconds
      Real heur_spent_ = Real(0);     // drawn down by each heuristic in turn

      // ATTRIBUTION MODE (HBS_HEUR_ALL, default OFF).
      //
      // The chain has no diminishing-returns rule: it stops only on the wall
      // deadline, on a proven-optimal candidate, or on (budget spent AND a
      // good-enough point in hand).  It never stops on "the last several
      // engines all produced nothing", so a cheap early win guarantees
      // maximum waste -- `tbfp-network_0_100`, greedy holds the answer at
      // 0.9 s and the chain then spends 16.0 s producing nothing (`padm-root`
      // 6.14, `greedy-sweep` 4.20 re-deriving the SAME 67.9797, `round-relax`
      // 5.44, `round-cand` 0.25) and overruns a 300 s limit by 8.88 s.
      //
      // Before ANY gate is added, the per-engine contribution has to be
      // measured -- twice now something has been gated before it was known
      // what it did.  This knob is that measurement arm: it removes the
      // BUDGET from every decision so that each engine actually runs, and
      // HBS_HEUR_ATTR then reports what each one produced.
      //
      // Exactly two things change, and both are budget-only:
      //   * chain_budget_check() can no longer latch on the pool (the WALL
      //     branch is untouched: we accept overrun, not runaway), and
      //   * heur_pool_left() reports the WHOLE pool instead of the
      //     leftovers, so every engine sized from it gets the same shot as
      //     the first one rather than 1 s of floor.
      // Everything else -- the two coupling thresholds that order the chain
      // and gate the sweep, `!padm_found`, `stopped_at_bound`, the wall
      // clamp in heur_budget -- is deliberately UNCHANGED.
      //
      // NOT changed, and the deviation is deliberate: padm_run_root's
      // `min_cap` override still consults have_point().  Ignoring it there
      // would hand PADM the entire remaining time limit on every instance,
      // which does not make the attribution run more informative -- it makes
      // every engine after PADM unmeasurable.  The full pool is the fair
      // shot; the whole limit is not a shot, it is the limit.
      const bool heur_all_ =
        ::highs::bilevel::util::hbs_env_on("HBS_HEUR_ALL", false);

      Real heur_pool_left() const
      {
        return heur_all_ ? heur_pool_
                         : std::max(Real(0), heur_pool_ - heur_spent_);
      }

      // Size of the soft chain budget.  ONE formula, used by the portfolio
      // pass and by the per-separation-round lane, so the two can never
      // disagree about how big the pool is (they did: the lane re-grew the
      // pool with the root-work formula, which is what let it reach 117 s).
      Real heur_pool_size(const HighsCallbackOutput* d) const
      {
        Real frac = Real(0.05);
        if (const char* f = std::getenv("HBS_HEUR_POOL_FRAC"))
          frac = Real(std::atof(f));
        if (frac > Real(0))
          return std::max(Real(2), frac * padm_opts_.bnb_time_limit);
        // --- legacy: pool sized from the root work already spent ---------
        Real pool_k = Real(1.5);
        if (const char* k = std::getenv("HBS_HEUR_POOL_K"))
          pool_k = Real(std::atof(k));
        if (pool_k <= Real(0))
          return Real(0);   // per-heuristic fractions, no pool at all
        const Real root_work = heur_clock(d);
        const bool pool_full =
          ::highs::bilevel::util::hbs_env_on("HBS_HEUR_POOL_FULL", false);
        const Real ceiling = pool_full
          ? padm_opts_.bnb_time_limit - root_work
          : std::min(pool_k * root_work,
                     padm_opts_.bnb_time_limit - root_work);
        return std::max(Real(2), ceiling);
      }

      // LP-point rounding heuristic (side-fix + polish), peer of PADM and
      // greedy; built lazily at the first root callback (model_ is final
      // there).  Reuses compl_pairs_/compl_row_pairs_ directly.
      bool rounding_enabled_ = false;
      // round-relax (the PRODUCER lane) only; round-cand keys off
      // rounding_enabled_ as before.  See setup_root_heuristics.
      bool round_relax_enabled_ = false;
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
      // Effort left in the whole B&B budget, in the same seconds every
      // heuristic cap is written in.  ALWAYS via heur_clock, never via
      // d->running_time: under HBS_DETERMINISTIC (default on) the caps are
      // tick-denominated, and a wall read here lets machine speed decide
      // whether a heuristic fires and thus reshapes the tree.  That is not
      // hypothetical -- backlog 3.3 is a wall-clock quantity clamping a tick
      // budget, and the xu coin-flip was a wall race in exactly this spot.
      Real bnb_time_left(const HighsCallbackOutput* d) const
      { return padm_opts_.bnb_time_limit - heur_clock(d); }

      // The heuristic cap formula: an engine's own cap, clamped against the
      // effort left, floored so a nearly-exhausted budget still buys one
      // usable attempt rather than a degenerate zero-length run.  Written out
      // by hand at seven sites before this; the floor is the part that varies
      // (1s everywhere except fj_time_cap's 0.5s), so it is a parameter.
      Real heur_budget(Real cap, Real floor,
                       const HighsCallbackOutput* d) const
      {
        // TWO clamps, and they are not the same clamp.
        //
        // bnb_time_left is TICK-denominated under HBS_DETERMINISTIC (default
        // on): that is the EFFORT budget, and it is what keeps the search
        // reproducible across machines.  Keep it.
        //
        // But ticks are not seconds.  determinism.md puts the calibration
        // tolerance at roughly 3x, so a phase that respects its tick budget
        // can still run far past the wall deadline the user asked for -- and
        // several phases each doing that COMPOUND.  Measured on
        // neos-5104907-jarama_0_100 at -t 300: root LP 3.89 + separation 0.47
        // + root heuristics 116.93 + compl. probe 69.09 + B&B ~156 = 346s of
        // Solve, every phase inside its own allowance and the total 15% over.
        //
        // So also clamp by the WALL time actually remaining.  When the time is
        // up it is up; that is a contract with the caller, not a modelling
        // choice, and it has nothing to do with determinism -- this clamp only
        // ever binds where we were going to break the stated limit anyway.
        // HBS_HEUR_WALL_CLAMP=0 restores the tick-only budget.
        const Real tick_left = bnb_time_left(d);
        Real left = tick_left;
        if (::highs::bilevel::util::hbs_env_on("HBS_HEUR_WALL_CLAMP", true))
          {
            const Real wall_left =
              padm_opts_.bnb_time_limit - Real(d->running_time);
            left = std::min(left, std::max(Real(0), wall_left));
          }
        return std::max(floor, std::min(cap, left));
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
