// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for KktReformulation (see kkt_reformulation.h):
///         the KKT LP relaxation for LP-LP bilevel problems (no big-M).
///         Complementarity is enforced by branch-and-bound, not by binary
///         indicator variables.  Only the substantial method bodies live here;
///         trivial accessors, nested types and member data stay in the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <stdexcept>
#include <iomanip>
#include <sstream>

#include <bilevel/core/kkt_reformulation.h>
#include <bilevel/core/critical_price_bound.h>
#include <bilevel/core/vector_price_bound.h>
#include <bilevel/core/radial_policy_bound.h>
#include <bilevel/core/optimized_radial_bound.h>
#include <bilevel/core/radial_profit_cut.h>
#include <bilevel/core/radial_cglp_cuts.h>
#include <bilevel/core/radial_value_cglp.h>
#include <bilevel/core/packing_maximality_cuts.h>
#include <bilevel/core/packing_price_mixing_cuts.h>
#include <bilevel/core/resource_core_price_floor.h>
#include <bilevel/core/slack_clause_root_cuts.h>
#include <bilevel/core/native_packing_policy_cuts.h>
#include <bilevel/core/resource_price_cap.h>
#include <bilevel/core/density_resource_price_bound.h>
#include <bilevel/core/other_resource_density_price_bound.h>
#include <bilevel/core/packing_resource_response_cuts.h>
#include <bilevel/core/packing_cut_policy.h>
#include <bilevel/core/conic_exchange_cuts.h>

#include <bilevel/data/log_layout.hpp>

#include "mip/HighsSdRootAggregate.h"

namespace highs::bilevel
{
  namespace core
  {
KktReformulation::KktReformulation(std::string mps_filename, std::string aux_filename,
                      RelaxationMode relaxation_mode)
        : data_()
        , first_dual_var_idx_(0)
        , relaxation_mode_(relaxation_mode)
      {
        // Construction (dominated by parsing the MPS/aux pair) happens before
        // the solver's own clock starts; record it so solve() can charge it
        // to the "instance load" preparation phase.
        const auto t0 = std::chrono::steady_clock::now();
        ::highs::bilevel::util::hgs_init(model_);
        InstanceLoader loader(mps_filename, aux_filename);
        data_ = loader.get_instance_data();
        const auto price_policy = packing_cut_policy::resolve_price(
            data_, relaxation_mode_ == RelaxationMode::LP_LP);
        const auto conic_policy = packing_cut_policy::resolve_conic(
            data_, relaxation_mode_ == RelaxationMode::LP_LP);
        const auto resource_core_policy = packing_cut_policy::resolve_resource_core(
            data_, relaxation_mode_ == RelaxationMode::LP_LP);
        // Resolve automatic families before optimality-based presolve. Their
        // ordinary misses add neither a raw-data copy nor auxiliary work.
        if (util::hbs_env_on("HBS_RESPONSE_CUTS", false) ||
            util::hbs_env_on("HBS_PACKING_RESPONSE_INTERSECTION_CUTS", false) ||
            util::hbs_env_on("HBS_PACKING_STRATEGY_CUTS", false) ||
            util::hbs_env_on("HBS_PACKING_PRECEDENCE", false) ||
            util::hbs_env_on("HBS_PACKING_AGGREGATE", false) ||
            price_policy.row || price_policy.primal ||
            radial_policy_bound::enabled_for(data_, relaxation_mode_ == RelaxationMode::LP_LP,
                                            conic_policy.radial_companion) ||
            optimized_radial_bound::enabled() ||
            radial_profit_cut::enabled() ||
            radial_cglp_cuts::enabled() ||
            radial_value_cglp::enabled() ||
            packing_maximality_cuts::enabled() ||
            packing_price_mixing_cuts::enabled() ||
            resource_core_policy.enabled ||
            slack_clause_root_cuts::enabled() ||
            native_packing_policy_cuts::enabled() ||
            resource_price_cap::enabled() ||
            other_resource_density_price_bound::enabled() ||
            packing_resource_response_cuts::enabled() ||
            density_resource_price_bound::enabled_for(
                data_, relaxation_mode_ == RelaxationMode::LP_LP) ||
            (relaxation_mode_ == RelaxationMode::LP_LP && conic_policy.has_work()) ||
            (util::hbs_env_on("HBS_CRITICAL_PRICE_BOUND", true) &&
             critical_price_bound::detect(data_).valid))
          response_certificate_data_ = std::make_unique<InstanceData>(data_);
        construction_time_ = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t0).count();
      }

BilevelPresolveOutcome
KktReformulation::run_bilevel_presolve(const LLPresolveOptions& options)
      {
        if (bilevel_presolve_done_) return ll_presolve_.outcome();
        // Keep upper-level presolve first: it changes only leader bounds,
        // so D/dl and original follower bounds/senses remain available to
        // the optional recession rule at the start of follower presolve.
        ul_presolve_.run(data_);
        const auto outcome = ll_presolve_.run(data_, options);
        bilevel_presolve_done_ = true;
        return outcome;
      }

// The dual-side facts of the bilevel presolve, in the one order that
// composes.  Ordering is load-bearing; the two invariants it owns are
// stated on the declaration.  Every writer is ONE line here, onto the facts
// table -- the model does not exist yet.
void
KktReformulation::derive_dual_facts()
      {
        dual_facts_ = ::highs::bilevel::util::DualColumnFacts::sign_constraints(data_);
        // C1 dual-side application: zero the duals of dead rows, released
        // bounds and fixed vars' opposite-side bounds, so
        // add_complementarity_pairs' existing "ub <= 1e-8" guard skips the
        // corresponding pairs (Delta k).
        ll_presolve_.apply_dual_side(dual_facts_, data_);
        // (C3, the stationarity interval FBBT that used to commit finite
        // lambda/mu upper bounds here, is a model presolve and lives in
        // HPresolve::complementarityBoundTighten: it commits the same finite
        // member upper bounds from its scratch FBBT pass.)
        // Closed-form lambda upper bounds for singleton leader-coupled rows
        // (lambda_bound_derivation.hpp -- no LPs, no fingerprint).
        // REPRESENTATIVE-valid, TIGHTEN ONLY: the dual zeroing above may
        // already be stronger on a given column.  Stamps the validity
        // class C1.d decides on.  HBS_LAMBDA_DERIVED=0 disables.
        derive_and_apply_lambda_bounds();
        // C1.d commit: zero the mu of follower bounds -- BOTH sides, mu_ub and
        // mu_lb -- already implied by a singleton LL row, so
        // add_complementarity_pairs' "ub <= 1e-8" guard
        // skips their pairs.  Deliberately LAST of the dual-bound writers
        // that can PIN A WITNESS LAMBDA TO 0 (dead rows, the closed form
        // above): a witness whose lambda is pinned to 0 can no
        // longer absorb mu.
        //
        // It is NOT last overall, and does not need to be.  enable_sd_exact_mode
        // (build_model, on the built model) and the opt-in Slater caps still
        // write LL-row dual ubs
        // afterwards -- on the gated-network family they land on C1.d's own
        // witness rows -- and that is safe because their certificates
        // re-derive on the follower LP C1.d reduces (which has the SAME
        // feasible set: the dropped ub was redundant).  The one configuration
        // with no such re-derivation is HBS_SD_CAPBOUND=<Z>, the
        // OPTIMALITY-valid capacity provider, and C1.d stands down there
        // rather than compose two independent "SOME optimal ..." claims.
        // (full statement of the invariant, and why a re-check cannot replace
        //  the stand-down: ll_presolve.hpp apply_dominated)
        // The witness ubs' validity class (stamped by the closed form above)
        // decides whether a finite witness ub needs the absorption argument
        // at all.  No stamp when the closed form never ran, which correctly
        // means "no representative-valid ub exists".
        ll_presolve_.apply_dominated(dual_facts_, data_,
                                     /*witness_ubs_final=*/
                                     !(capbound_experiment_Z() > 0.0));
        // Audit only, off by default and OUTSIDE apply_dominated's loop:
        // HBS_C1D_ABSORB_STATS=1 reports whether any C1.d pin sits on a
        // witness lambda whose committed ub is only REPRESENTATIVE-valid.
        if (std::getenv("HBS_C1D_ABSORB_STATS")) report_c1d_absorption();
      }

// The size and the coefficient ranges are printed HERE, in block shape,
// instead of by Highs::reportModelStats and
// assessExcessiveObjectiveBoundScaling -- those print a semicolon-separated
// sentence and a four-line sub-table in a geometry of their own, and they
// report the model TWICE with the "Solving MIP model with:" block that
// follows presolve.  All three are suppressed for a bilevel model and a
// vanilla MIP still gets them verbatim.
void
KktReformulation::print_kkt_model_rows(Real build_secs) const
      {
        namespace lg = ::highs::bilevel::util;
        const HighsLp& lp = model_.getLp();
        const long long nnz = (long long)lp.a_matrix_.value_.size();
        const long long pairs =
          (long long)(lp.bilevel_.pairs.size() + lp.bilevel_.row_pairs.size());

        std::ostringstream size;
        size << lp.num_row_ << " rows, " << lp.num_col_ << " cols, " << nnz
             << " nonzeros";
        if (pairs) size << ", " << pairs << " compl. pairs";

        // Ranges over FINITE NONZERO magnitudes, the convention HiGHS uses: a
        // zero cost or an infinite bound says nothing about scaling.
        auto range = [](const std::vector<double>& v) {
          double lo = std::numeric_limits<double>::infinity(), hi = 0.0;
          for (double x : v)
            {
              const double a = std::abs(x);
              if (a > 0.0 && a < std::numeric_limits<double>::infinity())
                { lo = std::min(lo, a); hi = std::max(hi, a); }
            }
          char buf[64];
          if (!(lo <= hi)) return std::string("[0, 0]");
          std::snprintf(buf, sizeof(buf), "[%.0e, %.0e]", lo, hi);
          return std::string(buf);
        };
        std::vector<double> bounds;
        bounds.reserve(lp.col_lower_.size() + lp.col_upper_.size());
        bounds.insert(bounds.end(), lp.col_lower_.begin(), lp.col_lower_.end());
        bounds.insert(bounds.end(), lp.col_upper_.begin(), lp.col_upper_.end());
        std::vector<double> rhs;
        rhs.reserve(lp.row_lower_.size() + lp.row_upper_.size());
        rhs.insert(rhs.end(), lp.row_lower_.begin(), lp.row_lower_.end());
        rhs.insert(rhs.end(), lp.row_upper_.begin(), lp.row_upper_.end());

        std::cout << lg::log_row("Model",
                                 size.str() +
                                   lg::log_paren(lg::log_secs(double(build_secs))))
                  << lg::log_row("Coefficients",
                                 "matrix " + range(lp.a_matrix_.value_) +
                                   "   cost " + range(lp.col_cost_))
                  << lg::log_row_cont("bound  " + range(bounds) +
                                      "   rhs  " + range(rhs));
        std::cout << std::flush;
      }

void
KktReformulation::build_model()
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
        if (run_bilevel_presolve() != BilevelPresolveOutcome::kReady)
          throw std::logic_error("cannot build KKT model after terminal bilevel presolve");
        // Build HPR (upper + lower level constraints + UL objective)
        ModelBuilder::hpr(model_, data_);
        // Relax all integer/binary variables (LP-LP mode)
        relax_all_vars();
        // Check model sanity
        require(hpr_model_is_sane());
        // The bilevel presolve's dual-side facts (C1 pins, the closed form,
        // C1.d), on the facts table -- BEFORE the dual block exists,
        // because the block is created with them.  (contract + the two
        // ordering invariants: kkt_reformulation.h, derive_dual_facts)
        // After hpr: the closed form's mandatory-override gate reads the
        // HPR's primal columns and rows (consensus()).
        derive_dual_facts();
        // Add dual lower-level variables -- WITH the final boxes from the
        // facts table -- and stationarity constraints
        first_dual_var_idx_ = ::highs::bilevel::util::hgs_num_vars(model_);
        ModelBuilder::dual_lower_level(model_, data_, first_dual_var_idx_,
                                       dual_facts_);
        publish_follower_free_duals();
        // HBS_SD_EXACT (default on, strict certificate gate): when the
        // STRUCTURE certifies the linking leader vars are implied binary,
        // add the exact SD row, re-declare the linking vars (only) as
        // binary, and drop ALL complementarities --
        // add_complementarity_pairs() checks sd_exact_mode_ and skips
        // registration entirely when this fired.
        enable_sd_exact_mode();

        // Register the complementarity conditions (column- and row-based)
        // with HiGHS for native complementarity branching.  Closes the
        // build: every dual bound the facts table carries is already on the
        // model, and a dual ub at <= 1e-8 makes its pair trivially satisfied
        // so registration skips it -- the pair is never created (Delta k).
        add_complementarity_pairs();

        // NOTE the SD template is deliberately NOT installed here, even
        // though it is model content and reads these dual facts.
        // prepare_sd_corners snapshots the dual columns' bounds, and the
        // LAST writer of those bounds is the Slater pipeline
        // (HBS_SLATER=apply|row, compute_slater_dual_bounds), which solves
        // LPs and therefore runs after configure().  Installing the template
        // here would snapshot +inf for every dual whose only finite ub comes
        // from the Slater cap, which silently flips the template to
        // "unprotected" and costs the HPresolve template veto and the
        // root-separation rounds that key on it.  The install stays in the
        // solver's root-cut phase, after every dual-bound writer.
      }

const gated_network::Consensus&
KktReformulation::consensus()
      {
        if (!consensus_computed_)
          {
            consensus_ = gated_network::detect(model_, data_);
            consensus_computed_ = true;
          }
        return consensus_;
      }

KktReformulation::Real
KktReformulation::derived_lambda_ub(Index r) const
      {
        const double o = lambda_oracle_.ub((int) r);
        if (o < 0.0) return Real(-1);
        const Index col = first_dual_var_idx_ + r;
        if (col < 0 || col >= (Index) ::highs::bilevel::util::hgs_num_vars(model_))
          return Real(o);
        return std::min(Real(o), ::highs::bilevel::util::hgs_ub(model_, col));
      }

bool
KktReformulation::sd_exact_gates_pass()
      {
        if (!sd_exact_static_gates_pass()) return false;
        // == select_reachability_provider(consensus())->certified(), and also
        // == select_capacity_provider(...)->certified() for any usable Z.
        return consensus().ok;
      }

void
KktReformulation::derive_and_apply_lambda_bounds()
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
            using Facts = ::highs::bilevel::util::DualColumnFacts;
            if (dual_facts_.tighten_ub(r, Real(Mv), Facts::Source::kClosedForm,
                                       Facts::Validity::kRepresentative))
              {
                ++applied;
                tightest = std::min(tightest, Real(Mv));
              }
          }
        // The validity stamp C1.d decides on.  This is the one PRE-C1.d
        // lambda-ub source that is representative-valid ("SOME optimal dual
        // satisfies it") rather than globally valid, so it is the only one
        // whose room C1.d's dual shift could in principle exhaust.  Stamped
        // by the shared classifier, which also downgrades a committed ub the
        // closed form merely TIES (within its tolerance) -- the conservative
        // reading (DualColumnFacts::mark_representative).
        // NB with the free-dual guard above in place this set is much smaller,
        // and on the current curated set the absorption gate never refuses.
        for (Index r = 0; r < (Index) res.bound.size(); ++r)
          if (LLPresolve::witness_ub_representative_valid(res.bound, r,
                                                          dual_facts_.ub[r]))
            dual_facts_.mark_representative(r);
        // Kept for the C1.d absorption audit's closed-form census only.
        closed_form_bound_ = res.bound;
        if ((res.derived > 0 || applied > 0 || res.declined_free_dual > 0) &&
            ::highs::bilevel::util::hbs_verbose())
          std::cout << "[lambda-derived] coupled rows " << res.coupled_rows
                    << ", singleton " << res.singleton_rows
                    << ", derived " << res.derived
                    << ", declined (free dual) " << res.declined_free_dual
                    << ", tightened " << (int) applied
                    << (applied > 0 ? " (smallest bound " + std::to_string(tightest) + ")" : "")
                    << "\n";
      }

void
KktReformulation::report_c1d_absorption()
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
            const Real wub = dual_facts_.ub[r];
            if (!(wub < inf)) continue;      // no finite ub: unlimited room
            ++wit_finite;
            // A committed ub STRICTLY below the closed-form value came from a
            // globally valid source (dual zeroing), and a globally
            // valid bound cannot be broken by the shift.  Same validity stamp
            // the APPLIER decides on, so the report cannot drift from the code.
            if (!dual_facts_.ub_representative(r)) continue;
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

double
KktReformulation::capbound_experiment_Z()
      {
        const char* z = std::getenv("HBS_SD_CAPBOUND");
        return z ? std::atof(z) : -1.0;
      }

void
KktReformulation::publish_follower_free_duals()
      {
        // Row duals only (local ids k < n_ll): every bound dual mu has the
        // sign constraint lb = 0 and is never listed.  That is what keeps
        // the FIXED-side mu of a duality-fixed follower variable -- it alone
        // absorbs the variable's reduced cost and must stay free above (the
        // fast0507_0_100 / vpphard_50_50 false-Infeasible class) -- out of
        // the commit by construction, not by a runtime test.
        HighsLp::HighsBilevelAnnotations::HighsFollowerFreeDuals fd;
        const Index n_ll = data_.ll_num_primal_constraints;
        for (Index k = 0; k < n_ll; ++k)
          if (dual_facts_.lb[k] <= -::highs::bilevel::util::hgs_infinity())
            fd.cols.push_back(HighsInt(first_dual_var_idx_ + k));
        if (fd.cols.empty()) return;
        fd.published_num_col =
            HighsInt(::highs::bilevel::util::hgs_num_vars(model_));
        ::highs::bilevel::util::hgs_check(model_.setFollowerFreeDuals(fd),
                                          "setFollowerFreeDuals");
      }

void
KktReformulation::enable_sd_exact_mode()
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
        const sd_exact::SdRowSpec spec =
          sd_exact::build_sd_row_spec(data_, consensus());
        if (!spec.ok) return;  // spec cannot describe the whole lower level
        add_exact_sd_row(spec, *provider);
        publish_capbound_links(consensus());
        binarize_linking_vars();
        sd_exact_mode_ = true;
        // Default-view line, not a diagnostic: this changes the model that
        // gets solved (binary leader, no complementarity, exact SD row), so
        // it replaces the banner row that used to advertise the possibility
        // on every instance.
        std::cout << "Detected implied-binary leader: using the exact "
                     "strong-duality formulation ("
                  << data_.num_linking_variables
                  << " linking vars binarized, complementarity dropped)\n\n";
      }

void
KktReformulation::publish_capbound_links(const gated_network::Consensus& S)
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
            if (::highs::bilevel::util::hbs_verbose())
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
        if (::highs::bilevel::util::hbs_verbose())
          std::cout << "[sd-capbound-lazy] published " << links.size()
                    << " links (Lambda=" << capbound.lambda << ")\n";
      }

void
KktReformulation::binarize_linking_vars()
      {
        // batched: the per-column setter is O(num_col) inside HiGHS, and
        // linking_vars_idxs scales with the leader block
        ::highs::bilevel::util::hgs_vtype_set(
            model_, data_.linking_vars_idxs,
            ::highs::bilevel::util::hgs_binary());
      }

void
KktReformulation::add_exact_sd_row(const sd_exact::SdRowSpec& spec, const core::DualBoundProvider& provider)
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
            // ONLY: ll_presolve's dual-side zeroing and the closed form may
            // already have committed a smaller ub on this column, and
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

void
KktReformulation::add_complementarity_pairs()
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

      }

MIPSolverExitCode
KktReformulation::run_mip(Real time_limit, int branching_rule,
              bool complementarity_root_cuts,
              bool complementarity_node_cuts,
              bool complementarity_cuts)
      {
        ::highs::bilevel::util::hgs_param(model_, util::SolverRealParam::TIME_LIMIT, time_limit, false);
        ::highs::bilevel::util::hgs_set_int_option(model_, "mip_complementarity_branching_rule",
                             branching_rule);
        ::highs::bilevel::util::hgs_set_bool_option(model_, "mip_complementarity_root_cuts",
                              complementarity_root_cuts);
        ::highs::bilevel::util::hgs_set_bool_option(model_, "mip_complementarity_node_cuts",
                              complementarity_node_cuts);
        ::highs::bilevel::util::hgs_set_bool_option(model_, "mip_complementarity_cuts",
                              complementarity_cuts);
        // NOTE: nothing forces presolve or restarts off. Every published
        // piece of side-data (sd_capbound,
        // bilevel_.sd_template) is remapped through the postsolve map each
        // presolve round; consumers refuse on a published_num_col mismatch.
        // CONTRACT: any NEW publisher must arrive with its own remap and
        // stamp -- see highs/bilevel/docs/presolve_raw_index_contract.md.
        if (const char* wp = std::getenv("HBS_WRITE_MODEL"))
          {
            ::highs::bilevel::util::hgs_write(model_, wp);
            std::cout << "[write-model] KKT model written to " << wp << "\n";
          }
        ::highs::bilevel::util::hgs_optimize(model_);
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

void
KktReformulation::set_heuristic_time_budget(Real bnb_budget)
      {
        heur_.set_budget_after_preparation(bnb_budget);
      }

void
KktReformulation::publish_prep_time(Real total,
                        std::vector<std::pair<std::string, Real>> phases)
      {
        HighsLp::HighsBilevelAnnotations::HighsBilevelPrepTime prep;
        prep.total = double(total);
        prep.phases.reserve(phases.size());
        for (auto& p : phases)
          prep.phases.emplace_back(std::move(p.first), double(p.second));
        model_.setBilevelPrepTime(prep);
      }

void
KktReformulation::publish_follower_objective()
      {
        if (data_.Gl.num_nonzeros() > 0) return;   // quadratic: not shown
        HighsLp::HighsBilevelAnnotations::HighsBilevelFollowerObjective obj;
        // dl is MAXIMIZE convention, dl = -sense * c, so c.y = -sense * dl.y;
        // the KKT model's first columns are the bilevel variables (x, y) in
        // the instance's ordering, which is what dl indexes.
        obj.scale = -double(data_.ll_obj_sense);
        // Zero-sum with no leader-only cost: the leader's objective IS a
        // multiple of the follower's, so the log need not plot both.
        obj.mirrors_leader =
            data_.zero_sum_interdiction_certificate().zero_sum &&
            data_.cu.num_nonzeros() == 0;
        for (Count p = 0; p < data_.dl.num_nonzeros(); ++p)
          {
            obj.idx.push_back(HighsInt(data_.dl.index(p)));
            obj.val.push_back(double(data_.dl.value(p)));
          }
        if (!obj.idx.empty()) model_.setBilevelFollowerObjective(obj);
      }

KktReformulation::Count
KktReformulation::add_strategy_value_root_cuts(Real bnb_time_limit, Count threads,
                                                 Real wall_cap)
      {
        // DEFAULT ON; HBS_STRATEGY_CUTS=0 disables (literature-only arms).
        if (!::highs::bilevel::util::hbs_env_on("HBS_STRATEGY_CUTS", true))
          return 0;
        // The HPR, integrality relaxed: a model only (no solve here); the
        // Kelley closure loads it into its LP once the structure matches.
        Highs hpr;
        ::highs::bilevel::util::hgs_init(hpr);
        ModelBuilder::hpr(hpr, data_);
        // batched: the per-column setter is O(num_col) inside HiGHS
        ::highs::bilevel::util::hgs_vtype_range(
            hpr, Index(0), data_.num_primal_vars - 1,
            ::highs::bilevel::util::hgs_continuous());
        ::highs::bilevel::util::hgs_update(hpr);
        const Real time_cap =
          std::min(Real(30), std::max(Real(5), Real(0.1) * bnb_time_limit));
        return strategy_cuts::add_root_cuts(model_, hpr, data_, time_cap,
                                            IntValue(threads), wall_cap);
      }


KktReformulation::Count
KktReformulation::add_critical_price_root_bound(Real wall_cap)
      {
        if (!util::hbs_env_on("HBS_CRITICAL_PRICE_BOUND", true) ||
            !response_certificate_data_) return 0;
        // Another active family may have retained a raw snapshot even on a
        // model outside the scalar-price class. Automatic misses stay quiet;
        // explicit requests retain their diagnostic refusal.
        const char* setting = std::getenv("HBS_CRITICAL_PRICE_BOUND");
        if ((!setting || !*setting) &&
            !critical_price_bound::detect(*response_certificate_data_).valid)
          return 0;
        return critical_price_bound::add_root_bound(model_,
            *response_certificate_data_, std::min(Real(10), wall_cap)).added;
      }

KktReformulation::Count
KktReformulation::add_vector_price_root_bound(Real wall_cap)
      {
        if (!response_certificate_data_) return 0;
        const auto policy = packing_cut_policy::resolve_price(
            *response_certificate_data_, relaxation_mode_ == RelaxationMode::LP_LP);
        if (!policy.row && !policy.primal) return 0;
        if (policy.automatic)
          std::cout << "[packing-cut-policy] resources=" << policy.resources
                    << " row=" << policy.row << " primal=" << policy.primal
                    << " compact=" << policy.compact << " seconds=" << policy.seconds
                    << " work_scale=" << policy.work_scale << '\n';
        vector_price_bound::Settings settings;
        settings.activation_override = true;
        settings.activate_row = policy.row;
        settings.activate_primal = policy.primal;
        settings.time_limit = policy.seconds;
        settings.compact_relaxation = policy.compact;
        settings.compact_fallback_work_scale = policy.compact_fallback_work_scale;
        settings.simplex_mixing = vector_price_bound::simplex_mixing_enabled();
        const int work_scale = policy.work_scale;
        settings.max_boxes *= work_scale;
        settings.max_splits *= work_scale;
        settings.max_lp_solves *= work_scale;
        settings.max_simplex_iterations *= work_scale;
        const auto stats = vector_price_bound::add_root_bound(model_,
            *response_certificate_data_, wall_cap, settings);
        if (policy.primal) {
          if (relaxation_mode_ == RelaxationMode::LP_LP) {
            auto primal = vector_price_bound::make_primal_heuristic(stats);
            const bool registered = bool(primal);
            if (primal) add_user_heuristic(std::move(primal));
            std::cout << "[vector-price-primal] cached=" << stats.has_primal
                      << " registered=" << registered << '\n';
          } else {
            std::cout << "[vector-price-primal] registered=0 reason=requires lp-lp relaxation\n";
          }
        }
        return stats.added;
      }

KktReformulation::Count
KktReformulation::add_radial_policy_root_bound(Real wall_cap)
      {
        radial_certified_floor_ = 0;
        if (!response_certificate_data_) return 0;
        const auto conic_policy = packing_cut_policy::resolve_conic(
            *response_certificate_data_, relaxation_mode_ == RelaxationMode::LP_LP);
        if (!radial_policy_bound::enabled_for(*response_certificate_data_,
            relaxation_mode_ == RelaxationMode::LP_LP, conic_policy.radial_companion)) return 0;
        radial_policy_bound::Settings settings;
        settings.activation_override = settings.activate = true;
        settings.automatic_companion = conic_policy.radial_companion;
        settings.automatic_exact = !settings.automatic_companion &&
            std::getenv("HBS_RADIAL_POLICY_BOUND") == nullptr;
        settings.deferred_delivery = util::hbs_env_on("HBS_RADIAL_POLICY_BOUND_LATE", false);
        const auto stats = radial_policy_bound::add_root_bound(model_,
            *response_certificate_data_, wall_cap, settings);
        if (stats.valid && std::isfinite(stats.lower_bound))
          radial_certified_floor_ = std::max(radial_certified_floor_, stats.lower_bound);
        return stats.added;
      }

KktReformulation::Count
KktReformulation::add_optimized_radial_root_bound(Real wall_cap)
      {
        optimized_radial_theta_.clear();
        if (!response_certificate_data_ || !optimized_radial_bound::enabled()) return 0;
        const auto stats = optimized_radial_bound::add_root_bound(model_,
            *response_certificate_data_, wall_cap);
        if (stats.valid && std::isfinite(stats.lower_bound))
          radial_certified_floor_ = std::max(radial_certified_floor_, stats.lower_bound);
        if (stats.valid && stats.theta.size() ==
            std::size_t(response_certificate_data_->ll_num_primal_vars))
          optimized_radial_theta_ = stats.theta;
        return stats.added;
      }

KktReformulation::Count
KktReformulation::add_radial_profit_root_cut(Real wall_cap)
      {
        if (!radial_profit_cut::enabled()) return 0;
        // A continuous-leader seed is not an upper bound for MIP-LP.
        if (relaxation_mode_ != RelaxationMode::LP_LP) {
          std::cout << "[radial-profit-cut] matched=0 added=0 reason=requires lp-lp relaxation\n";
          return 0;
        }
        if (!response_certificate_data_) return 0;
        return radial_profit_cut::add_root_cut(model_,
            *response_certificate_data_, wall_cap).added;
      }

KktReformulation::Count
KktReformulation::add_radial_cglp_root_cuts(Real wall_cap)
      {
        if (!radial_cglp_cuts::enabled()) return 0;
        if (relaxation_mode_ != RelaxationMode::LP_LP) {
          std::cout << "[radial-cglp-cuts] matched=0 added=0 reason=requires lp-lp relaxation\n";
          return 0;
        }
        if (!response_certificate_data_) return 0;
        radial_cglp_cuts::Settings settings;
        settings.policy_weights = optimized_radial_theta_;
        return radial_cglp_cuts::add_root_cuts(model_,
            *response_certificate_data_, wall_cap, settings).added;
      }

KktReformulation::Count
KktReformulation::add_radial_value_root_cuts(Real wall_cap)
      {
        if (!radial_value_cglp::enabled()) return 0;
        if (relaxation_mode_ != RelaxationMode::LP_LP) {
          std::cout << "[radial-value-cglp] matched=0 added=0 reason=requires lp-lp relaxation\n";
          return 0;
        }
        if (!response_certificate_data_) return 0;
        radial_value_cglp::Settings settings;
        settings.local_policy = radial_cglp_cuts::local_policy_enabled();
        settings.policy_weights = optimized_radial_theta_;
        settings.global_lower_bound = radial_certified_floor_;
        return radial_value_cglp::add_root_cuts(model_,
            *response_certificate_data_, wall_cap, settings).added;
      }

KktReformulation::Count
KktReformulation::add_packing_maximality_root_cuts(Real wall_cap)
      {
        if (!packing_maximality_cuts::enabled()) return 0;
        if (relaxation_mode_ != RelaxationMode::LP_LP) {
          std::cout << "[packing-maximality-cuts] matched=0 added=0 reason=requires lp-lp relaxation\n";
          return 0;
        }
        if (!response_certificate_data_) return 0;
        packing_maximality_cuts::Settings settings;
        settings.time_limit = packing_maximality_cuts::root_time_limit();
        settings.max_rounds = packing_maximality_cuts::root_round_limit();
        return packing_maximality_cuts::add_root_cuts(model_,
            *response_certificate_data_, wall_cap, settings).added;
      }

KktReformulation::Count
KktReformulation::add_packing_price_mixing_root_cuts(Real wall_cap)
      {
        if (!packing_price_mixing_cuts::enabled()) return 0;
        if (relaxation_mode_ != RelaxationMode::LP_LP) {
          std::cout << "[packing-price-mixing-cuts] matched=0 added=0 reason=requires lp-lp relaxation\n";
          return 0;
        }
        if (!response_certificate_data_) return 0;
        packing_price_mixing_cuts::Settings settings;
        settings.max_rounds = packing_price_mixing_cuts::root_round_limit();
        return packing_price_mixing_cuts::add_root_cuts(model_,
            *response_certificate_data_, data_, first_dual_var_idx_, wall_cap, settings).added;
      }

KktReformulation::Count
KktReformulation::add_resource_core_price_root_cuts(Real wall_cap)
      {
        if (packing_cut_policy::resource_core_activation() ==
            packing_cut_policy::ResourceCoreActivation::kOff) return 0;
        if (relaxation_mode_ != RelaxationMode::LP_LP) {
          if (resource_core_price_floor::enabled())
            std::cout << "[resource-core-price-floor] matched=0 added=0 reason=requires lp-lp relaxation\n";
          return 0;
        }
        if (!response_certificate_data_) return 0;
        const auto policy = packing_cut_policy::resolve_resource_core(
            *response_certificate_data_, true);
        if (!policy.enabled) return 0;
        if (policy.automatic) {
          std::ostringstream out;
          out << std::setprecision(17)
              << "[packing-resource-floor-policy] activation=auto provisional=1"
              << " items=" << policy.items << " resources=" << policy.resources
              << " leader_budgets=" << policy.budgets
              << " leader_ratio_upper=" << policy.leader_ratio_upper
              << " max_resource_ratio_upper=" << policy.max_resource_ratio_upper
              << " cores=" << policy.max_cores << " rows=" << policy.max_rows
              << " outer_seconds=" << policy.seconds << " full_policy_seconds=3"
              << " reason=" << policy.reason << '\n';
          std::cout << out.str();
        }
        resource_core_price_floor::Settings settings;
        settings.activation_override = settings.activate = true;
        settings.automatic = policy.automatic;
        settings.time_limit = policy.seconds;
        settings.max_cores = policy.max_cores;
        settings.max_rows = policy.max_rows;
        settings.full_policy_trials = policy.full_policy_trials;
        settings.probe_mode = policy.probe_mode;
        // Reduced-core guarantees are conditional on their price penalties;
        // they must never populate radial_certified_floor_ or another global floor.
        return resource_core_price_floor::add_root_cuts(model_,
            *response_certificate_data_, data_, first_dual_var_idx_, wall_cap, settings).added;
      }

KktReformulation::Count
KktReformulation::add_slack_clause_cglp_root_cuts(Real wall_cap)
      {
        if (!slack_clause_root_cuts::enabled()) return 0;
        if (relaxation_mode_ != RelaxationMode::LP_LP) {
          std::cout << "[slack-clause-cglp-cuts] matched=0 added=0 reason=requires lp-lp relaxation\n";
          return 0;
        }
        if (!response_certificate_data_) return 0;
        slack_clause_root_cuts::Settings settings;
        settings.max_rows = slack_clause_root_cuts::root_row_limit();
        return slack_clause_root_cuts::add_root_cuts(model_,
            *response_certificate_data_, data_, first_dual_var_idx_, wall_cap, settings).added;
      }

KktReformulation::Count
KktReformulation::add_native_diagonal_policy_root_cuts(Real wall_cap)
      {
        if (!native_packing_policy_cuts::enabled()) return 0;
        native_packing_policy_cuts::Settings settings;
        settings.max_rows = native_packing_policy_cuts::root_row_limit();
        if (settings.max_rows == 0) return 0;
        if (relaxation_mode_ != RelaxationMode::LP_LP) {
          std::cout << "[native-diagonal-policy-cuts] matched=0 added=0 reason=requires lp-lp relaxation\n";
          return 0;
        }
        if (!response_certificate_data_) return 0;
        return native_packing_policy_cuts::add_root_cuts(model_,
            *response_certificate_data_, data_, first_dual_var_idx_, wall_cap, settings).added;
      }

KktReformulation::Count
KktReformulation::add_resource_price_cap_root_cut(Real wall_cap)
      {
        if (!resource_price_cap::enabled()) return 0;
        if (relaxation_mode_ != RelaxationMode::LP_LP) {
          std::cout << "[resource-price-cap] matched=0 added=0 reason=requires lp-lp relaxation\n";
          return 0;
        }
        if (!response_certificate_data_) return 0;
        resource_price_cap::Settings settings;
        settings.mode = resource_price_cap::guidance_mode();
        return resource_price_cap::add_root_cut(model_,
            *response_certificate_data_, data_, first_dual_var_idx_, wall_cap, settings).added;
      }

KktReformulation::Count
KktReformulation::add_packing_resource_response_root_cuts(Real wall_cap)
      {
        if (!packing_resource_response_cuts::enabled()) return 0;
        if (relaxation_mode_ != RelaxationMode::LP_LP) {
          std::cout << "[packing-resource-response-cuts] matched=0 added=0 reason=requires lp-lp relaxation\n";
          return 0;
        }
        if (!response_certificate_data_) return 0;
        packing_resource_response_cuts::Settings settings;
        settings.enabled = true;
        const auto stats = packing_resource_response_cuts::add_root_cuts(
            model_, *response_certificate_data_, data_, first_dual_var_idx_, wall_cap, settings);
        std::ostringstream out;
        out << std::setprecision(17)
            << "[packing-resource-response-cuts] matched=" << stats.matched
            << " added=" << stats.added << " omitted_tiny=" << stats.omitted_tiny
            << " profit_box_upper=" << stats.certificate.profit_box_upper
            << " profit_upper=" << stats.certificate.profit_upper
            << " lp_solves=0 seconds=" << stats.seconds << " reason=" << stats.reason << '\n';
        if (stats.added) {
          out << "[packing-resource-response-profit] profit_box_upper=" << stats.certificate.profit_box_upper
              << " profit_upper=" << stats.certificate.profit_upper << " prices=";
          for (size_t r = 0; r < stats.certificate.profit_prices.size(); ++r) {
            if (r) out << ',';
            out << stats.certificate.profit_prices[r];
          }
          out << '\n';
        }
        for (const auto& row : stats.rows) {
          const auto& proof = stats.certificate.items[row.item];
          out << "[packing-resource-response-row] item=" << row.item
              << " follower_column=" << row.follower_column
              << " resource_box_upper=" << proof.resource_box_upper
              << " resource_upper=" << proof.resource_upper
              << " support_price=" << proof.support_price
              << " response_coefficient=" << proof.response_coefficient
              << " rhs=" << row.rhs << " nnz=" << row.columns.size() << '\n';
        }
        std::cout << out.str();
        return stats.added;
      }

KktReformulation::Count
KktReformulation::add_other_resource_density_price_root_cuts(Real wall_cap)
      {
        if (!other_resource_density_price_bound::enabled()) return 0;
        if (relaxation_mode_ != RelaxationMode::LP_LP) {
          std::cout << "[other-resource-density-price-bound] matched=0 added=0 reason=requires lp-lp relaxation\n";
          return 0;
        }
        if (!response_certificate_data_) return 0;
        other_resource_density_price_bound::Settings settings;
        settings.enabled = true;
        settings.time_limit = other_resource_density_price_bound::root_time_limit();
        const auto stats = other_resource_density_price_bound::add_root_cuts(
            model_, *response_certificate_data_, data_, first_dual_var_idx_, wall_cap, settings);
        std::ostringstream out;
        out << std::setprecision(17)
            << "[other-resource-density-price-bound] matched=" << stats.matched
            << " added=" << stats.added << " lp_solves=" << stats.lp_solves
            << " refused_guidance=" << stats.refused_guidance
            << " simplex_iterations=" << stats.simplex_iterations
            << " seconds=" << stats.seconds << " reason=" << stats.reason << '\n';
        for (size_t r = 0; r < stats.caps.size(); ++r) {
          const auto& proof = stats.certificates[r];
          out << "[other-resource-density-price-bound-row] follower_row=" << stats.follower_rows[r]
              << " column=" << stats.original_columns[r] << " old_cap=" << stats.old_caps[r]
              << " cap=" << stats.caps[r] << " load_upper=" << proof.load_upper
              << " resource=" << proof.resource << " prices=";
          for (size_t s = 0; s < proof.prices.size(); ++s) {
            if (s) out << ',';
            out << proof.prices[s];
          }
          out << '\n';
        }
        std::cout << out.str();
        return stats.added;
      }

KktReformulation::Count
KktReformulation::add_density_resource_price_root_cuts(Real wall_cap)
      {
        const auto mode = density_resource_price_bound::activation();
        if (mode == density_resource_price_bound::Activation::kOff) return 0;
        const bool automatic = mode == density_resource_price_bound::Activation::kAutomatic;
        if (relaxation_mode_ != RelaxationMode::LP_LP) {
          if (!automatic)
            std::cout << "[density-resource-price-bound] matched=0 added=0 mode=force reason=requires lp-lp relaxation\n";
          return 0;
        }
        if (!response_certificate_data_ || !(wall_cap > 0)) {
          if (!automatic)
            std::cout << "[density-resource-price-bound] matched=0 added=0 mode=force reason=no original data or root allowance\n";
          return 0;
        }
        // A canonical unit-gated model has one gate per follower item.
        // This necessary raw count test keeps one/two-resource paths quiet;
        // the actual binding below rechecks the detected resource count.
        if (automatic && response_certificate_data_->ll_num_primal_constraints -
            response_certificate_data_->ll_num_primal_vars < 3) return 0;
        density_resource_price_bound::Settings settings;
        settings.enabled = true;
        settings.minimum_resources = automatic ? 3 : 1;
        settings.max_items = automatic ? 128 : 2000;
        const auto start = std::chrono::steady_clock::now();
        const auto stats = density_resource_price_bound::add_root_cuts(model_,
            *response_certificate_data_, data_, first_dual_var_idx_, settings);
        if (automatic && !stats.added) return 0;
        std::ostringstream out;
        out << std::setprecision(17)
            << "[density-resource-price-bound] matched=" << stats.matched
            << " added=" << stats.added << " finite_caps=" << stats.finite_caps
            << " unbounded_before=" << stats.unbounded_before << " lp_solves=0"
            << " mode=" << (automatic ? "auto" : "force")
            << " seconds=" << std::chrono::duration<Real>(
                std::chrono::steady_clock::now() - start).count();
        if (!stats.caps.empty())
          out << " caps_min=" << *std::min_element(stats.caps.begin(), stats.caps.end())
              << " caps_max=" << *std::max_element(stats.caps.begin(), stats.caps.end());
        out << " reason=" << stats.reason << '\n';
        for (size_t r = 0; r < stats.caps.size(); ++r)
          out << "[density-resource-price-bound-row] follower_row=" << stats.follower_rows[r]
              << " resource_row=" << data_.ul_num_primal_constraints + stats.follower_rows[r]
              << " column=" << stats.original_columns[r] << " cap=" << stats.caps[r]
              << " high_load_upper=" << stats.certificate.resources[r].high_load_upper
              << " rhs=" << stats.capacities[r] << '\n';
        std::cout << out.str();
        return stats.added;
      }

KktReformulation::Count
KktReformulation::add_conic_exchange_root_cuts(Real wall_cap)
      {
        if (relaxation_mode_ != RelaxationMode::LP_LP) {
          if (conic_exchange_cuts::enabled())
            std::cout << "[conic-exchange-cuts] matched=0 added=0 reason=requires lp-lp relaxation\n";
          return 0;
        }
        if (!response_certificate_data_) return 0;
        const auto policy = packing_cut_policy::resolve_conic(*response_certificate_data_, true);
        if (!policy.has_work()) return 0;
        conic_exchange_cuts::Settings settings;
        settings.activation_override = settings.activate = true;
        settings.time_limit = policy.seconds;
        settings.max_rounds = policy.rounds;
        settings.max_cuts = policy.max_cuts;
        settings.rank_three = policy.rank_three;
        settings.slack_assisted = policy.slack_assisted;
        settings.slack_floor_cap = settings.slack_assisted && conic_exchange_cuts::slack_floor_cap_enabled();
        settings.slack_rank_three = settings.slack_assisted && conic_exchange_cuts::slack_rank_three_enabled();
        settings.private_rank = conic_exchange_cuts::private_rank_enabled();
        // Cache is p'y from the raw radial proof. The deferred-floor owner
        // adds the objective offset separately; do not subtract it here.
        settings.certified_profit_floor = radial_certified_floor_;
        if (settings.private_rank)
          return conic_exchange_cuts::prepare_private_rank(model_,
              *response_certificate_data_, wall_cap, settings).added;
        if (policy.global_menu)
          return conic_exchange_cuts::prepare_global_menu(model_,
              *response_certificate_data_, wall_cap, settings).added;
        return conic_exchange_cuts::add_root_cuts(model_,
            *response_certificate_data_, wall_cap, settings).added;
      }

KktReformulation::Count
KktReformulation::add_response_root_cuts(Real bnb_time_limit, Count threads,
                                         Real wall_cap)
      {
        if (!util::hbs_env_on("HBS_RESPONSE_CUTS", false) ||
            !response_certificate_data_) return 0;
        Highs hpr;
        util::hgs_init(hpr);
        ModelBuilder::hpr(hpr, data_);
        util::hgs_vtype_range(hpr, Index(0), data_.num_primal_vars - 1,
                              util::hgs_continuous());
        util::hgs_update(hpr);
        const Real time_cap =
            std::min(Real(10), std::max(Real(1), Real(0.03) * bnb_time_limit));
        return response_cuts::add_root_cuts(model_, hpr,
            *response_certificate_data_, time_cap, IntValue(threads), wall_cap).added;
      }

KktReformulation::Count
KktReformulation::add_packing_strategy_root_cuts(Real bnb_time_limit, Count threads,
                                                 Real wall_cap)
      {
        if ((!util::hbs_env_on("HBS_PACKING_STRATEGY_CUTS", false) &&
             !util::hbs_env_on("HBS_PACKING_PRECEDENCE", false) &&
             !util::hbs_env_on("HBS_PACKING_AGGREGATE", false)) ||
            !response_certificate_data_) return 0;
        Highs hpr;
        util::hgs_init(hpr);
        ModelBuilder::hpr(hpr, data_);
        util::hgs_vtype_range(hpr, Index(0), data_.num_primal_vars - 1,
                              util::hgs_continuous());
        util::hgs_update(hpr);
        const Real time_cap =
            std::min(Real(10), std::max(Real(1), Real(0.03) * bnb_time_limit));
        return packing_strategy_cuts::add_root_cuts(model_, hpr,
            *response_certificate_data_, time_cap, IntValue(threads), wall_cap);
      }


std::vector<greedy::BilevelGreedy::DomShift>
KktReformulation::greedy_dom_shift() const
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
        return dom_shift;
      }

void
KktReformulation::install_greedy(const PadmRootOptions& opts)
      {
        if (heur_.greedy_enabled_)
          {
            heur_.greedy_.reset(
              new GreedyHeuristic(model_, data_, greedy_dom_shift()));
            if (!heur_.greedy_->ok())
              {
                if (::highs::bilevel::util::hbs_verbose())
                  std::cout << "[greedy-root] no lower level detected; "
                               "disabled\n";
                heur_.greedy_.reset();
                heur_.greedy_enabled_ = false;
              }
            else if (opts.mode != 0 && heur_.greedy_->fc_num_elastic() > 0 &&
                     ::highs::bilevel::util::hbs_verbose())
              std::cout << "[greedy-root] completion tie-break armed ("
                        << heur_.greedy_->fc_num_elastic()
                        << " coupling upper-level rows)\n";
          }

      }

void
KktReformulation::add_user_heuristic(std::shared_ptr<BilevelHeuristic> h)
      {
        if (!h)
          throw std::invalid_argument("add_heuristic: null heuristic");
        heur_.add_user_heuristic(std::move(h));
      }

void
KktReformulation::restore_user_node_env()
      {
        if (!heur_.user_env_set_)
          return;
        if (heur_.user_env_had_prev_)
          setenv("HIGHS_USERSOL_NODE_FREQ", heur_.user_env_prev_.c_str(), 1);
        else
          unsetenv("HIGHS_USERSOL_NODE_FREQ");
        heur_.user_env_set_ = false;
      }

void
KktReformulation::set_builtin_root_heuristics(bool on)
      {
        heur_.builtin_root_ = on;
        // Only the OFF value is written: the default leaves the model's
        // options exactly as configure() (and --highs-option) left them.
        if (!on)
          model_.setOptionValue("mip_bilevel_root_heuristics", false);
      }

void
KktReformulation::setup_root_heuristics(const PadmRootOptions& opts)
      {
        heur_.configure_root_engines(data_, opts);
        // Options::builtin_root_heuristics(false): no completion engine is
        // ever built (nor the sepa lane that shares it).  PADM stays
        // configured -- node PADM is not a root heuristic -- and builds its
        // persistent instance at the first node run instead (padm_run_node).
        if (!heur_.builtin_root_)
          heur_.greedy_enabled_ = false;
        const bool user_heurs = !heur_.user_heuristics_.empty();

        if (opts.mode == 0 && !heur_.greedy_enabled_ && !heur_.rounding_enabled_
            && !user_heurs)
          return;
        if (relaxation_mode_ != RelaxationMode::LP_LP)
          {
            const bool verbose = ::highs::bilevel::util::hbs_verbose();
            if (opts.mode != 0 && verbose)
              std::cout << "[padm-root] disabled (requires lp-lp relaxation)\n";
            if (heur_.greedy_enabled_ && verbose)
              std::cout << "[greedy-root] disabled (requires lp-lp "
                           "relaxation)\n";
            heur_.greedy_enabled_ = false;
            heur_.rounding_enabled_ = false;
            if (user_heurs)
              {
                // Same rule as the built-ins: the KKT candidate layout the
                // heuristics hand over is the LP-LP one.
                std::cerr << "[user-heur] " << heur_.user_heuristics_.size()
                          << " registered heuristic(s) disabled (requires "
                             "lp-lp relaxation)\n";
                heur_.user_heuristics_.clear();
              }
            return;
          }
        heur_.padm_opts_ = opts;

        install_greedy(opts);

        // the fork publishes the node LP point at every K-th evaluated open
        // node when this is set (read in the fork's runSetup), optionally
        // gated to nodes at or below a minimum depth; node-level rounding
        // consumes the same publications, so it keeps them on when PADM is
        // disabled
        if ((opts.mode != 0 || heur_.round_nodes_enabled_) &&
            opts.node_freq > 0)
          setenv("HIGHS_USERSOL_NODE_FREQ",
                 std::to_string(opts.node_freq).c_str(), 1);
        else if (heur_.has_user(unsigned(HeuristicCallPoint::kNode)))
          {
            // No built-in node engine publishes node points: the kNode user
            // heuristics own the cadence -- the smallest node_freq among
            // them, in evaluated open nodes (HeuristicSchedule::node_freq).
            long long k = 0;
            for (const auto& u : heur_.user_heuristics_)
              if (!u.disabled && (u.sched.call_points
                                  & unsigned(HeuristicCallPoint::kNode)))
                {
                  const long long f = std::max(1, u.sched.node_freq);
                  k = k == 0 ? f : std::min(k, f);
                }
            heur_.user_node_pub_freq_ = std::max(1LL, k);
            // remembered so the solve leaves the process as it found it
            const char* prev = std::getenv("HIGHS_USERSOL_NODE_FREQ");
            heur_.user_env_set_ = true;
            heur_.user_env_had_prev_ = prev != nullptr;
            heur_.user_env_prev_ = prev ? prev : "";
            setenv("HIGHS_USERSOL_NODE_FREQ",
                   std::to_string(heur_.user_node_pub_freq_).c_str(), 1);
          }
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

void
KktReformulation::build_sd_base_form(IndexVector& base_idx, RealVector& base_val)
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
            // Emitted for every LL row, C1.e's [0, 0]-pinned empty-D rows
            // included: presolve removes the fixed column, and its zero
            // constant folds away in remapSdTemplate.
            push(data_.num_primal_vars + ll_row, -data_.b.value(p));
          }
        for (Index p = 0; p < data_.ll_num_var_with_lb; ++p)
          push(data_.num_primal_vars + data_.lb_dual_pos(p),
               ::highs::bilevel::util::hgs_lb(model_, data_.ll_var_with_lb_idxs[p]));
        for (Index p = 0; p < data_.ll_num_var_with_ub; ++p)
          push(data_.num_primal_vars + data_.ub_dual_pos(p),
               -::highs::bilevel::util::hgs_ub(model_, data_.ll_var_with_ub_idxs[p]));
      }

void
KktReformulation::setup_sd_aggregate_root_template()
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

        const Real inf = ::highs::bilevel::util::hgs_infinity();
        auto is_point = [inf](Real lo, Real hi) {
          return lo == hi && lo > -inf && lo < inf;
        };
        // Terms the constant-factor fold moves into the base form, merged
        // into it after the loop (only when there is any, so a template
        // with nothing to fold keeps its base form byte for byte).
        std::map<Index, Real> folded_base;
        Count links = 0, folded = 0;
        for (Index p = 0; p < data_.ll_num_primal_constraints; ++p)
          {
            const SparseVector& C_i = C_rows_for_primal_var_idxs_[p];
            if (C_i.num_nonzeros() == 0) continue;
            // CONSTANT-FACTOR FOLD on the STORED boxes -- the same rule the
            // root applies on live (presolved) intersect stored boxes
            // (HighsSdRootAggregate, foldConstantSdLinks; the arithmetic is
            // duplicated there in presolved space).  z_p = lambda_p*(C_p x)
            // with lambda_p in [c, c] is c*(C_p x) exactly, and with C_p x in
            // [e, e] it is e*lambda_p exactly, at every point of the model:
            // the term is MOVED into the base form, not estimated away.
            // c = 0 (C1.e's empty-D rows, dead rows: lambda committed to
            // [0, 0]) emits nothing at all.
            const Real ulo = vi_lam_lo_[p], uhi = vi_lam_hi_[p];
            if (is_point(ulo, uhi))
              {
                if (ulo != Real(0.0))
                  for (Count e = 0; e < C_i.num_nonzeros(); ++e)
                    folded_base[C_i.index(e)] += ulo * C_i.value(e);
                ++folded;
                continue;
              }
            if (is_point(vi_cix_minus_[p], vi_cix_plus_[p]))
              {
                if (vi_cix_minus_[p] != Real(0.0))
                  folded_base[data_.num_primal_vars + p] += vi_cix_minus_[p];
                ++folded;
                continue;
              }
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
        if (!folded_base.empty())
          {
            for (size_t k = 0; k < t.base_index.size(); ++k)
              folded_base[t.base_index[k]] += t.base_value[k];
            t.base_index.clear();
            t.base_value.clear();
            for (const auto& kv : folded_base)
              {
                if (kv.second == Real(0.0)) continue;
                t.base_index.push_back((HighsInt)kv.first);
                t.base_value.push_back(kv.second);
              }
          }

        ::highs::bilevel::util::hgs_check(model_.setSdTemplate(t),
                                          "setSdTemplate(aggregate-root)");
        // A row of the Single-level Reformulation block, which is still
        // open: the template is the build-time half of the SD machinery --
        // the link list and the corner DATA computed from committed column
        // bounds.  No rows enter the KKT model here; the aggregate and the
        // corner rows are appended post-presolve (HighsSdRootAggregate),
        // which the SD root block row of the same block reports.
        std::cout << ::highs::bilevel::util::log_row(
          "SD template",
          std::to_string((long long)links) + " link" +
            (links == 1 ? "" : "s") +
            (folded ? " (" + std::to_string((long long)folded) +
                        " folded: constant factor)"
                    : std::string()) +
            ", compl forms " + (with_compl ? "on" : "off") +
            // The presolve protection policy's verdict on this template
            // (sdTemplateCoveredOnStoredBoxes): reporting only.
            (sdTemplateCoveredOnStoredBoxes(t) ? ", protected"
                                               : ", unprotected"));
      }

void
KktReformulation::first_oes_cix_plus_pass(Index n_ll)
      {
        // Already filled by an earlier prepare_sd_corners: reuse it.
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

void
KktReformulation::ensure_c_rows()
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

void
KktReformulation::cix_box_bounds(const SparseVector& C_i, Real& lo, Real& hi) const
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

void
KktReformulation::prepare_sd_corners()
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

int
KktReformulation::r_compl_oes()
      {
        // DEFAULT 1 (compl forms in the template); anything else disables
        static const int v =
          ::highs::bilevel::util::hbs_env_int("HBS_R_COMPL_OES", 1);
        return v;
      }

void
KktReformulation::configure(Count threads, bool output,
                const std::string& presolve, bool parallel_tree,
                int random_seed,
                const std::vector<std::pair<std::string, std::string>>&
                  highs_options,
                const std::string& lp_backend)
      {
        // The app already printed a header naming this HiGHS version; the
        // library's own one-shot header would otherwise land at the first
        // model mutation made with output on, which is the strategy-cut pass.
        model_.suppressLogHeader();
        // Every model this class builds is a bilevel model, whatever survives
        // in it: pairs, the binarized exact-SD form, or a plain LP left by a
        // fully resolved lower level.  The log shape follows the RUN, not the
        // residue (HighsLp::bilevel_.from_driver).
        model_.setBilevelDriverModel(true);
        ::highs::bilevel::util::hgs_param(model_, util::SolverIntParam::NUM_THREADS, IntValue(threads), false);
        ::highs::bilevel::util::hgs_param(model_, util::SolverIntParam::OUTPUT_FLAG, IntValue(output ? 1 : 0), false);
        ::highs::bilevel::util::hgs_set_string_option(model_, "presolve", presolve);
        // Parallel tree search is a SEPARATE switch from the thread count:
        // HighsMipSolver::getMaxNumWorkers() returns 1 unless the HiGHS
        // option `parallel` is "on" (its default is "choose", which the MIP
        // side reads as off).  -j alone therefore never reaches the worker
        // machinery; --parallel-tree does.  Meaningless at one thread.
        if (parallel_tree && threads >= 2)
          ::highs::bilevel::util::hgs_set_string_option(model_, "parallel", "on");
        if (random_seed != 0)
          ::highs::bilevel::util::hgs_set_int_option(model_, "random_seed",
                                                     HighsInt(random_seed));
        // The LP backend of every LP the run builds on the LP interface
        // (node LP, the MIP's and the bilevel layer's auxiliary LPs; each
        // reads it from this model's options).  "" leaves HiGHS's default.
        // HiGHS validates it: an unknown name, or "cplex" in a build
        // without CPLEX, is refused here.
        if (!lp_backend.empty() &&
            model_.setOptionValue("lp_backend", lp_backend) != HighsStatus::kOk)
          throw std::runtime_error("--lp-backend: HiGHS rejected '" +
                                   lp_backend + "'");
        // Raw passthrough LAST, so it overrides the values set above.  HiGHS
        // parses the string into the option's own type; a bad name or value
        // is a usage error and must not run silently on the defaults.
        for (const auto& kv : highs_options)
          if (model_.setOptionValue(kv.first, kv.second) != HighsStatus::kOk)
            throw std::runtime_error("--highs-option: HiGHS rejected '"
                                     + kv.first + "=" + kv.second + "'");
        // Bilevel deterministic mode serializes algorithm scheduling even when
        // -j or raw options request parallel work. Ordinary HiGHS is untouched.
        if (det_effort())
          {
            model_.setOptionValue("threads", HighsInt{1});
            model_.setOptionValue("parallel", "off");
          }
      }

bool
KktReformulation::leader_binarization_certified()
      {
        return sd_exact::leader_binarization_certified(model_, data_,
                                                       consensus());
      }

bool
KktReformulation::model_has_pairs() const
      {
        const HighsLp& lp = model_.getLp();
        return !lp.bilevel_.pairs.empty() ||
               !lp.bilevel_.row_pairs.empty();
      }

bool
KktReformulation::model_is_mip() const
      {
        if (model_has_pairs()) return true;
        const HighsLp& lp = model_.getLp();
        for (const HighsVarType vt : lp.integrality_)
          if (vt != HighsVarType::kContinuous) return true;
        return false;
      }

KktReformulation::Real
KktReformulation::compute_slater_dual_bounds(bool apply, bool add_row, Count threads,
                                Real time_budget)
      {
        ensure_c_rows();
        const std::vector<SparseVector> D_rows = build_d_rows();
        const slater::Inputs in{model_,
                                data_,
                                first_dual_var_idx_,
                                C_rows_for_primal_var_idxs_,
                                D_rows,
                                time_budget};
        return slater::compute(in, apply, add_row, threads);
      }

bool
KktReformulation::sd_exact_static_gates_pass()
      {
        // DEFAULT ON; HBS_SD_EXACT=0 disables.  An instance that does not
        // certify is untouched.
        if (!::highs::bilevel::util::hbs_env_on("HBS_SD_EXACT", true))
          return false;
        if (!sd_exact::leader_binarization_certified(model_, data_,
                                                     consensus()))
          return false;
        if (!data_.zero_sum_interdiction_certificate().ok) return false;
        return true;
      }

std::vector<KktReformulation::SparseVector>
KktReformulation::build_d_rows() const
      {
        std::vector<SparseVector> D_rows(data_.ll_num_primal_constraints);
        for (Count p = 0; p < data_.D.num_nonzeros(); ++p)
          D_rows[data_.D.row(p) - data_.ul_num_primal_constraints]
            .add_entry(data_.D.col(p), data_.D.value(p));
        return D_rows;
      }

KktReformulation::RealVector
KktReformulation::b_of_vector() const
      {
        RealVector b_of(data_.ll_num_primal_constraints, Real(0.0));
        for (Count p = 0; p < data_.b.num_nonzeros(); ++p)
          b_of[data_.b.index(p) - data_.ul_num_primal_constraints] =
            data_.b.value(p);
        return b_of;
      }

bool
KktReformulation::hpr_model_is_sane()
      {
        require(ModelSanityChecker::sizes_are_sane(model_, data_));
        require(ModelSanityChecker::constraints_all_linear(model_));
        require(ModelSanityChecker::inequalities_have_correct_sense(
          model_, data_.ul_num_primal_constraints, data_.ll_num_primal_constraints));
        require(ModelSanityChecker::ll_vars_all_continuous(
          model_, data_.ul_num_primal_vars, data_.ll_num_primal_vars));
        return true;
      }

void
KktReformulation::relax_all_vars()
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

  } // namespace core
} // namespace highs::bilevel
