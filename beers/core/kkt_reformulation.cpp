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

#include <cassert>
#include <stdexcept>

#include <beers/core/kkt_reformulation.h>

#include <beers/data/default_exception.hpp>
#include <beers/data/env_flag.hpp>
#include <beers/data/log_layout.hpp>

#include "beers/mip/HighsCutSafety.h"
#include "beers/mip/HighsSdRootAggregate.h"
#include "parallel/HighsParallel.h"

namespace beers
{
  namespace core
  {
KktReformulation::KktReformulation(std::string mps_filename, std::string aux_filename,
                      RelaxationMode relaxation_mode)
        : data_()
        , first_dual_var_idx_(0)
        , relaxation_mode_(relaxation_mode)
      {
        const std::string refusal = relaxation_refusal(relaxation_mode);
        if (!refusal.empty())
          throw ::beers::util::DefaultException("KktReformulation", refusal);
        // Construction (dominated by parsing the MPS/aux pair) happens before
        // the solver's own clock starts; record it so solve() can charge it
        // to the "instance load" preparation phase.
        const auto t0 = std::chrono::steady_clock::now();
        ::beers::util::hgs_init(model_);
        InstanceLoader loader(mps_filename, aux_filename);
        data_ = loader.get_instance_data();
        construction_time_ = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t0).count();
      }

bool
KktReformulation::mip_lp_allowed()
      {
        return ::beers::util::beers_env_switch("BEERS_ALLOW_MIP_LP") ==
               ::beers::util::EnvSwitch::kOn;
      }

std::string
KktReformulation::relaxation_refusal(RelaxationMode mode)
      {
        namespace u = ::beers::util;
        if (mode == RelaxationMode::LP_LP) return "";
        if (mode != RelaxationMode::MIP_LP)
          return "relaxation mode " +
                 std::string(mode == RelaxationMode::NONE
                                 ? "NONE"
                                 : std::to_string(static_cast<int>(mode))) +
                 " is not a KKT relaxation (the follower must be "
                 "continuous); use LP_LP";
        const u::EnvSwitch sw = u::beers_env_switch("BEERS_ALLOW_MIP_LP");
        if (sw == u::EnvSwitch::kOn) return "";
        std::string why;
        if (sw == u::EnvSwitch::kInvalid)
          {
            // The message stays one short line: control characters become
            // '?', and a value longer than 32 characters is cut, marked
            // by "...".
            const std::string raw(std::getenv("BEERS_ALLOW_MIP_LP"));
            const std::size_t kShown = 32;
            std::string shown;
            for (std::size_t i = 0; i < raw.size() && i < kShown; ++i)
              {
                const unsigned char c = (unsigned char)raw[i];
                shown += (c < 0x20 || c == 0x7f) ? '?' : raw[i];
              }
            if (raw.size() > kShown) shown += "...";
            why = "BEERS_ALLOW_MIP_LP='" + shown + "' is not understood; ";
          }
        return why +
               "the mip-lp relaxation is internal and experimental (no "
               "primal heuristics when the leader has integer columns, "
               "issue #104); "
               "set BEERS_ALLOW_MIP_LP=1 to run it";
      }

BilevelPresolveOutcome
KktReformulation::run_bilevel_presolve(const LLPresolveOptions& options)
      {
        if (bilevel_presolve_done_) return ll_presolve_.outcome();
        // Keep upper-level presolve first: it changes only leader bounds,
        // so D/dl and original follower bounds/senses remain available to
        // the optional recession rule at the start of follower presolve.
        // relax_all_vars keeps the leader integrality outside lp-lp, so only
        // then may the leader FBBT round integer leader bounds.
        ul_presolve_.run(data_, features_,
                         relaxation_mode_ != RelaxationMode::LP_LP);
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
        dual_facts_ = ::beers::util::DualColumnFacts::sign_constraints(data_);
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
        // class C1.d decides on.  bilevel_derived_dual_bounds=off disables.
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
        // (build_model, on the built model) still writes LL-row dual ubs
        // afterwards -- on the gated-network family they land on C1.d's own
        // witness rows -- and that is safe because their certificates
        // re-derive on the follower LP C1.d reduces (which has the SAME
        // feasible set: the dropped ub was redundant).
        // (full statement of the invariant: ll_presolve.hpp apply_dominated)
        // The witness ubs' validity class (stamped by the closed form above)
        // decides whether a finite witness ub needs the absorption argument
        // at all.  No stamp when the closed form never ran, which correctly
        // means "no representative-valid ub exists".
        ll_presolve_.apply_dominated(dual_facts_, data_);
        // Audit only, off by default and OUTSIDE apply_dominated's loop:
        // BEERS_C1D_ABSORB_STATS=1 reports whether any C1.d pin sits on a
        // witness lambda whose committed ub is only REPRESENTATIVE-valid.
        if (std::getenv("BEERS_C1D_ABSORB_STATS")) report_c1d_absorption();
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
        namespace lg = ::beers::util;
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
        // beers/docs/ll_presolve_spec.md): duality fixing + LL-row
        // FBBT (dead/forced rows, bound releases) + elastic lambda pinning.
        // Must run BEFORE hpr: it applies its reductions by pinning bounds
        // in data_.primal_vars and flipping LL row senses in
        // data_.constraint_sense -- no structural change, so every index
        // formula below stays valid.  bilevel_presolve_lower_level=off disables.
        // Upper-level presolve (see ul_presolve.hpp): dominated-column fixing
        // of pure-leader columns (decoupled from the follower, so sound under
        // complementarity where HiGHS disables dual reductions wholesale). Runs
        // BEFORE ll_presolve so any future leader-box tightening feeds the
        // follower certificates. Pins bounds in data_ only; bilevel_presolve_upper_level=off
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
        first_dual_var_idx_ = ::beers::util::hgs_num_vars(model_);
        ModelBuilder::dual_lower_level(model_, data_, first_dual_var_idx_,
                                       dual_facts_);
        publish_follower_free_duals();
        // bilevel_sd_exact_row (default on, strict certificate gate): when the
        // STRUCTURE certifies the linking leader vars are implied binary,
        // add the exact SD row, re-declare the linking vars (only) as
        // binary, and drop ALL complementarities --
        // add_complementarity_pairs() skips registration entirely when
        // this fired (sd_exact_without_pairs()).  Where the structure does
        // not certify, a declared-binary leader under mip-lp gets the exact
        // rows next to the pairs (enable_sd_exact_mode_declared_binary).
        enable_sd_exact_mode();

        // Register the complementarity conditions (column- and row-based)
        // with HiGHS for native complementarity branching.  Closes the
        // build: every dual bound the facts table carries is already on the
        // model, and a dual ub at <= 1e-8 makes its pair trivially satisfied
        // so registration skips it -- the pair is never created (Delta k).
        add_complementarity_pairs();

        // NOTE the SD template is deliberately NOT installed here, even
        // though it is model content and reads these dual facts.
        // prepare_sd_corners snapshots the dual columns' bounds, so the
        // install stays in the solver's root-cut phase, after every
        // dual-bound writer.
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
        if (col < 0 || col >= (Index) ::beers::util::hgs_num_vars(model_))
          return Real(o);
        return std::min(Real(o), ::beers::util::hgs_ub(model_, col));
      }

bool
KktReformulation::sd_exact_gates_pass()
      {
        if (!sd_exact_static_gates_pass()) return false;
        // == select_reachability_provider(consensus())->certified().
        return consensus().ok;
      }

void
KktReformulation::derive_and_apply_lambda_bounds()
      {
        // DISCRETIONARY off-switch, with the MANDATORY override: where the
        // structural certificate chain fires there is no harm channel for a
        // tighter lambda bound, so the flag does not reach those instances.
        derived_dual_bounds_forced_ = false;
        if (!features_.bilevel_derived_dual_bounds)
          {
            if (!sd_exact_gates_pass())
              return;
            derived_dual_bounds_forced_ = true;
          }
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
        Real tightest = ::beers::util::hgs_infinity();
        for (Index r = 0; r < (Index) res.bound.size(); ++r)
          {
            // Single entry point: the tightest bound ANY certified source
            // has for this row. Only the closed form is registered at this
            // point in build_model(); a structural provider registers later
            // (enable_sd_exact_mode) and reaches the same columns through
            // add_exact_sd_row's own oracle query.
            const double Mv = lambda_oracle_.ub((int) r);
            if (Mv < 0.0) continue;
            using Facts = ::beers::util::DualColumnFacts;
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
            ::beers::util::beers_verbose())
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
        const Real  inf  = ::beers::util::hgs_infinity();
        const Index n_ll = data_.ll_num_primal_constraints;
        const Index n_pv = data_.num_primal_vars;
        const ::beers::util::LLRowView view =
          ::beers::util::build_ll_row_view(data_);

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
          if (dual_facts_.lb[k] <= -::beers::util::hgs_infinity())
            fd.cols.push_back(HighsInt(first_dual_var_idx_ + k));
        if (fd.cols.empty()) return;
        fd.published_num_col =
            HighsInt(::beers::util::hgs_num_vars(model_));
        ::beers::util::hgs_check(model_.setFollowerFreeDuals(fd),
                                          "setFollowerFreeDuals");
      }

void
KktReformulation::enable_sd_exact_mode()
      {
        if (!enable_sd_exact_mode_structural())
          enable_sd_exact_mode_declared_binary();
      }

bool
KktReformulation::enable_sd_exact_mode_structural()
      {
        if (!sd_exact_static_gates_pass()) return false;
        // The STATIC McCormick rows use the reachability bound; the capacity
        // bound tightens them lazily (HighsSdCapBoundCuts, from the real
        // incumbent; docs/sd_capacity_bound.md).
        std::shared_ptr<const ::beers::core::DualBoundProvider>
          provider =
            ::beers::core::select_reachability_provider(consensus());
        if (!provider->certified()) return false;
        // Register the structural source with the single oracle, so the
        // column bounds add_exact_sd_row commits are the min over BOTH
        // mechanisms rather than the structural one alone.
        lambda_oracle_.add(provider);
        const sd_exact::SdRowSpec spec =
          sd_exact::build_sd_row_spec(data_, consensus());
        if (!spec.ok)  // spec cannot describe the whole lower level
          return false;
        add_exact_sd_row(spec, *provider);
        publish_capbound_links(consensus());
        binarize_linking_vars();
        sd_exact_mode_ = SdExactMode::Structural;
        // Default-view line, not a diagnostic: this changes the model that
        // gets solved (binary leader, no complementarity, exact SD row), so
        // it replaces the banner row that used to advertise the possibility
        // on every instance.
        std::cout << "Detected implied-binary leader: using the exact "
                     "strong-duality formulation ("
                  << data_.num_linking_variables
                  << " linking vars binarized, complementarity dropped)\n\n";
        return true;
      }

std::pair<KktReformulation::Real, KktReformulation::Real>
KktReformulation::sd_dual_box(Index p) const
      {
        const Index dual_idx = first_dual_var_idx_ + p;
        Real hi = derived_lambda_ub(p);
        if (hi < Real(0))
          hi = Real(::beers::util::hgs_ub(model_, dual_idx));
        return {Real(::beers::util::hgs_lb(model_, dual_idx)), hi};
      }

void
KktReformulation::enable_sd_exact_mode_declared_binary()
      {
        if (!features_.bilevel_sd_exact_row) return;
        // Declared types only mean something where the model keeps them:
        // under lp-lp the leader is relaxed and the structural certificate
        // above is the only sound one.
        if (relaxation_mode_ == RelaxationMode::LP_LP) return;
        if (data_.num_linking_variables == 0) return;
        const Real inf = ::beers::util::hgs_infinity();
        // Gate 1: every linking leader column is an integer column of the
        // model with a box inside [0, 1].
        for (Index j : data_.linking_vars_idxs)
          {
            if (::beers::util::hgs_vtype(model_, j) ==
                ::beers::util::hgs_continuous())
              return;
            if (::beers::util::hgs_lb(model_, j) < Real(0) ||
                ::beers::util::hgs_ub(model_, j) > Real(1))
              return;
          }
        // Gate 2: every follower row dual that multiplies a leader column
        // has a finite box.  The box is read exactly as prepare_sd_corners
        // reads it for the root strong-duality row: the model's dual
        // column after the bilevel presolve and every dual-bound writer of
        // the build (sign constraints, the dual zeroing, the closed form),
        // before the MIP presolve.  Nothing writes a dual bound between
        // this point and prepare_sd_corners.  The complementarity model
        // relies on the same bounds, so the exact row asks nothing new of
        // them.
        ensure_c_rows();
        const Index n_ll = data_.ll_num_primal_constraints;
        Count products = 0;
        for (Index p = 0; p < n_ll; ++p)
          {
            const SparseVector& C_p = C_rows_for_primal_var_idxs_[p];
            if (C_p.num_nonzeros() == 0) continue;
            const std::pair<Real, Real> box = sd_dual_box(p);
            const Real lo = box.first;
            const Real hi = box.second;
            if (!(lo > -inf) || !(hi < inf)) return;
            if (lo == Real(0) && hi == Real(0)) continue;
            products += C_p.num_nonzeros();
          }
        // No product to linearize: the row would be the base form alone,
        // and the model stays the plain pair model.
        if (products == 0) return;

        // The strong-duality row in the template's form (build_sd_base_form):
        //   base(y, lambda, mu) + sum_p lambda_p * (C_p x) >= 0.
        // Each product lambda_p * x_j gets its own column w_pj.  The row
        // needs w_pj * C_pj bounded from ABOVE by the true product, so a
        // positive C_pj takes the two upper McCormick facets and a negative
        // one the two lower facets.  With x_j in {0, 1} and lambda_p inside
        // [lo, hi] either pair is exact, hence so is the row.
        IndexVector sd_idx;
        RealVector sd_val;
        build_sd_base_form(sd_idx, sd_val);
        sd_exact_products_.clear();
        sd_exact_products_.reserve(products);
        for (Index p = 0; p < n_ll; ++p)
          {
            const SparseVector& C_p = C_rows_for_primal_var_idxs_[p];
            if (C_p.num_nonzeros() == 0) continue;
            const Index h_col = first_dual_var_idx_ + p;
            // The facets below are stated for [lo, hi], which is inside
            // the column's box (sd_dual_box).
            const std::pair<Real, Real> box = sd_dual_box(p);
            const Real lo = box.first;
            const Real hi = box.second;
            if (lo == Real(0) && hi == Real(0)) continue;
            for (Count e = 0; e < C_p.num_nonzeros(); ++e)
              {
                const Index x_col = C_p.index(e);
                const Real c = C_p.value(e);
                if (c == Real(0)) continue;
                ::beers::util::hgs_add_var(
                    model_, std::min(Real(0), lo), std::max(Real(0), hi), 0.0,
                    ::beers::util::hgs_continuous(),
                    "w_sd_" + std::to_string(p) + "_" + std::to_string(x_col));
                const Index w_col = ::beers::util::hgs_num_vars(model_) - 1;
                sd_exact_products_.push_back({w_col, p, x_col});
                const std::string tag =
                  std::to_string(p) + "_" + std::to_string(x_col);
                if (c > Real(0))
                  {
                    // w <= hi * x
                    {
                      IndexVector idx = {w_col, x_col};
                      RealVector val = {Real(1), -hi};
                      ::beers::util::hgs_add_constr(
                          model_, 2, idx, val, ::beers::util::hgs_less_equal(),
                          Real(0), "mcc_sd_a_" + tag);
                    }
                    // w <= lambda - lo * (1 - x)
                    {
                      IndexVector idx = {w_col, h_col, x_col};
                      RealVector val = {Real(1), Real(-1), -lo};
                      ::beers::util::hgs_add_constr(
                          model_, 3, idx, val, ::beers::util::hgs_less_equal(),
                          -lo, "mcc_sd_b_" + tag);
                    }
                  }
                else
                  {
                    // w >= lo * x
                    {
                      IndexVector idx = {w_col, x_col};
                      RealVector val = {Real(1), -lo};
                      ::beers::util::hgs_add_constr(
                          model_, 2, idx, val,
                          ::beers::util::hgs_greater_equal(), Real(0),
                          "mcc_sd_a_" + tag);
                    }
                    // w >= lambda - hi * (1 - x)
                    {
                      IndexVector idx = {w_col, h_col, x_col};
                      RealVector val = {Real(1), Real(-1), -hi};
                      ::beers::util::hgs_add_constr(
                          model_, 3, idx, val,
                          ::beers::util::hgs_greater_equal(), -hi,
                          "mcc_sd_b_" + tag);
                    }
                  }
                sd_idx.push_back(w_col);
                sd_val.push_back(c);
              }
          }
        ::beers::util::hgs_add_constr(
            model_, (int) sd_idx.size(), sd_idx, sd_val,
            ::beers::util::hgs_greater_equal(), Real(0), "sd_exact_row");
        sd_exact_mode_ = SdExactMode::DeclaredBinary;
        // The free-dual list was stamped against the model before the
        // product columns existed (publish_follower_free_duals), and its
        // reader refuses a list whose stamp is not the model's width.
        publish_follower_free_duals();
        // The pairs stay registered (add_complementarity_pairs), so the
        // whole pair machinery keeps working on this model: complementarity
        // presolve and propagation, probing, the pair restarts, the
        // complementarity cuts, the pair heuristics.  The rows replace the
        // root strong-duality block and change what the tree branches on:
        // integer columns are branched first (HighsSearch::branch), and at
        // an integral leader the rows give strong duality, hence
        // complementary slackness, so no pair is left to branch on beyond
        // tolerance.  The annotation lets the generic MIP separators and
        // the stock primal heuristics run next to the pairs
        // (HighsBilevelAnnotations::sd_exact_rows).
        model_.setSdExactRows(true);
        std::cout << "Detected declared-binary leader with bounded follower "
                     "duals: adding the exact strong-duality rows ("
                  << data_.num_linking_variables << " linking vars, "
                  << sd_exact_products_.size()
                  << " products, complementarity kept)\n\n";
      }

void
KktReformulation::publish_capbound_links(const gated_network::Consensus& S)
      {
        // DEFAULT ON. The gate chain below (sd_exact_mode_, the gated-network
        // fingerprint, the zero-sum certificate, and the cu check) already
        // restricts this to instances where the bound is provably valid, so
        // flipping the default only affects instances it was designed for.
        // bilevel_sd_capacity_bounds=off disables.
        if (!features_.bilevel_sd_capacity_bounds)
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
            if (::beers::util::beers_verbose())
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
            // The M ACTUALLY installed in the static row (lk.M), falling back
            // to reach[v] only when none was recorded, so the separator never
            // emits a row weaker than the model already has.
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
          HighsInt(::beers::util::hgs_num_vars(model_));
        // The dual block (duals, then the u columns of add_exact_sd_row)
        // starts here; every column below is a leader or follower primal.
        capbound.orig_first_dual_col = HighsInt(first_dual_var_idx_);
        model_.setSdCapBound(capbound);
        if (::beers::util::beers_verbose())
          std::cout << "[sd-capbound-lazy] published " << links.size()
                    << " links (Lambda=" << capbound.lambda << ")\n";
      }

void
KktReformulation::binarize_linking_vars()
      {
        // batched: the per-column setter is O(num_col) inside HiGHS, and
        // linking_vars_idxs scales with the leader block
        ::beers::util::hgs_vtype_set(
            model_, data_.linking_vars_idxs,
            ::beers::util::hgs_binary());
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
            //
            // JOINT VALIDITY (#182): both sources are only representative-
            // valid, so taking their min needs ONE optimal dual meeting both
            // (and the C1.d pins, and the lazy capacity cuts).  Proven: the
            // reachability bound holds for all cap rows at once on the C1.d-
            // reduced follower LP, and the closed form and the capacity
            // step (i) only LOWER duals from there (docs/sd_capacity_bound.md,
            // "Joint validity of the representative dual bounds").  At the
            // default mip_lifting_for_probing=-1, the cut composed with
            // HiGHS presolve and restarts is proven for the reductions that
            // the capacity-cut guard leaves on, under the assumptions of
            // docs/sd_capacity_bound.md, "Status for the paper"; symmetry
            // handling is off under the guard (HPresolve::capacityGuard;
            // "The capacity cut composed with HiGHS reductions").
            const double Mcol = [&] {
              const double o = lambda_oracle_.ub((int) rt.row);
              return (o >= 0.0 && o < Mv) ? o : Mv;
            }();
            if (::beers::util::hgs_ub(model_, h_col) > Real(Mcol))
              ::beers::util::hgs_ub(model_, h_col, Real(Mcol));

            // u_r column
            ::beers::util::hgs_add_var(
                model_, 0.0, ::beers::util::hgs_infinity(), 0.0,
                ::beers::util::hgs_continuous(), "u_sd_" + std::to_string(rt.row));
            const Index u_col = ::beers::util::hgs_num_vars(model_) - 1;
            sd_exact_links_by_row_[rt.row] = SdExactLink{u_col, Real(Mv), rt.linking_var};

            // McCormick: u_r - h_r + M_r*x_r >= 0
            {
              IndexVector idx = {u_col, h_col, rt.linking_var};
              RealVector val = {Real(1), Real(-1), Real(Mv)};
              ::beers::util::hgs_add_constr(
                  model_, 3, idx, val, ::beers::util::hgs_greater_equal(),
                  Real(0), "mccormick_sd_" + std::to_string(rt.row));
            }

            sd_idx.push_back(u_col);
            sd_val.push_back(Real(-1));
          }

        // bound-dual terms: + sum lb_k*lambda_lb_k - sum ub_k*lambda_ub_k.
        // Load-bearing, not cosmetic: omitting them lets the LP satisfy
        // stationarity "for free" through an untaxed slack, making the floor
        // too weak to certify anything (see beers/check/TestSdBound.cpp).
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
            const Real lbv = ::beers::util::hgs_lb(
              model_, data_.ll_var_with_lb_idxs[k]);
            if (lbv == Real(0)) continue;
            sd_idx.push_back(first_dual_var_idx_ + n_ll + k);
            sd_val.push_back(lbv);
          }
        for (Index k = 0; k < data_.ll_num_var_with_ub; ++k)
          {
            const Real ubv = ::beers::util::hgs_ub(
              model_, data_.ll_var_with_ub_idxs[k]);
            if (ubv == Real(0)) continue;
            sd_idx.push_back(first_dual_var_idx_ + n_ll + data_.ll_num_var_with_lb + k);
            sd_val.push_back(-ubv);
          }

        ::beers::util::hgs_add_constr(
            model_, (int) sd_idx.size(), sd_idx, sd_val,
            ::beers::util::hgs_greater_equal(), Real(0), "sd_exact_row");
      }

void
KktReformulation::add_complementarity_pairs()
      {
        // bilevel_sd_exact_row fired (enable_sd_exact_mode()): the exact SD row +
        // binary leader already certify follower optimality at every binary
        // leaf (see add_exact_sd_row()'s docs) -- complementarity would be
        // redundant, and merely REGISTERING pairs (even if never branched
        // on) suppresses generic MIP cut separators
        // (HighsSeparation.cpp's complementarityPresent() gate) and most
        // primal heuristics (HighsPrimalHeuristics.cpp's early-outs), so
        // skip entirely rather than register-but-deprioritize.
        // compl_pairs_/compl_row_pairs_ stay empty.  The declared-binary
        // exact mode keeps its pairs and registers them here as usual.
        if (sd_exact_without_pairs()) return;

        // ---- LL primal constraints: row-based complementarity, no slack -----
        for (Index pos = 0; pos < data_.ll_num_primal_constraints; ++pos)
          {
            Index cstr_idx = data_.ul_num_primal_constraints + pos;
            if (::beers::util::hgs_constr_sense(model_, cstr_idx) != ::beers::util::hgs_equal())
              {
                Index dual_var_idx = first_dual_var_idx_ + pos;
                compl_row_pairs_.push_back({cstr_idx, dual_var_idx});
              }
          }

        // Variable-bound complementarities sit directly on y's column as
        // bound-aware pairs -- the core measures the residual from y's own
        // model bound (lower or upper), so no slack column and no defining
        // row is ever materialized.
        // (history + size impact: docs/internal/misc.md)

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
            Real lb = ::beers::util::hgs_lb(model_, var_idx);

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
                ::beers::util::hgs_ub(model_, var_idx));
            ++pos;
          }

        ::beers::util::hgs_update(model_);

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
            if (::beers::util::hgs_ub(model_, p.second) <= eps_fixed)
              continue;  // dual side fixed at 0
            const bool up = compl_at_upper_[k] != 0;
            const Real bv = compl_bound_val_[k];
            const Real resid_range =
                up ? bv - ::beers::util::hgs_lb(model_, p.first)
                   : ::beers::util::hgs_ub(model_, p.first) - bv;
            if (resid_range <= eps_fixed) continue;  // primal side pinned
            if (compl_kind_[k] == ComplKind::VAR_UB &&
                ll_presolve_.fixed_at_ub(p.first))
              continue;
            if (compl_kind_[k] == ComplKind::VAR_LB &&
                ll_presolve_.fixed_at_lb(p.first))
              continue;
            ::beers::util::hgs_add_compl_pair(model_, p.first,
                                                       p.second, up);
          }
        for (const auto& p : compl_row_pairs_)
          if (::beers::util::hgs_ub(model_, p.second) > eps_fixed)
            ::beers::util::hgs_add_compl_row_pair(model_, p.first, p.second);

      }

MIPSolverExitCode
KktReformulation::run_mip(Real time_limit)
      {
        ::beers::util::hgs_param(model_, util::SolverRealParam::TIME_LIMIT, time_limit, false);
        // NOTE: nothing forces presolve or restarts off. Every published
        // piece of side-data (sd_capbound,
        // bilevel_.sd_template) is remapped through the postsolve map each
        // presolve round; consumers refuse on a published_num_col mismatch.
        // CONTRACT: any NEW publisher must arrive with its own remap and
        // stamp -- see beers/docs/presolve_raw_index_contract.md.
        if (const char* wp = std::getenv("BEERS_WRITE_MODEL"))
          {
            ::beers::util::hgs_write(model_, wp);
            std::cout << "[write-model] KKT model written to " << wp << "\n";
          }
        ::beers::util::hgs_optimize(model_);
        // Append the heuristics fire-count section to the solving report just
        // emitted by the HiGHS solve above.
        print_heuristics_summary();
        // Diagnostic: dump the full KKT-space solution (all columns) so it
        // can serve as a reference point for cut-validity checks
        // (BEERS_COMPL_CUT_CHECK_SOL in HighsComplementarityCuts).
        if (const char* sp = std::getenv("BEERS_WRITE_SOL"))
          {
            std::ofstream out(sp);
            // Full precision: default 6 digits leaves ~1e-5 residuals
            // that get the solution rejected when re-loaded as a MIP
            // start.
            out.precision(17);
            for (Index i = 0; i < ::beers::util::hgs_num_vars(model_); ++i)
              out << ::beers::util::hgs_x(model_, i) << "\n";
            std::cout << "[write-sol] solution written to " << sp << "\n";
          }
        return ::beers::util::hgs_status(model_);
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
        // DEFAULT OFF; bilevel_strategy_value_cuts=on enables.
        if (!features_.bilevel_strategy_value_cuts)
          return 0;
        // The HPR, integrality relaxed: a model only (no solve here); the
        // Kelley closure loads it into its LP once the structure matches.
        Highs hpr;
        ::beers::util::hgs_init(hpr);
        ModelBuilder::hpr(hpr, data_);
        // batched: the per-column setter is O(num_col) inside HiGHS
        ::beers::util::hgs_vtype_range(
            hpr, Index(0), data_.num_primal_vars - 1,
            ::beers::util::hgs_continuous());
        ::beers::util::hgs_update(hpr);
        const Real time_cap =
          std::min(Real(30), std::max(Real(5), Real(0.1) * bnb_time_limit));
        return strategy_cuts::add_root_cuts(model_, hpr, data_, features_,
                                            time_cap, IntValue(threads),
                                            wall_cap);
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
                if (::beers::util::beers_verbose())
                  std::cout << "[greedy-root] no lower level detected; "
                               "disabled\n";
                heur_.greedy_.reset();
                heur_.greedy_enabled_ = false;
              }
            else if (opts.root && heur_.greedy_->fc_num_elastic() > 0 &&
                     ::beers::util::beers_verbose())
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
          setenv("BEERS_USERSOL_NODE_FREQ", heur_.user_env_prev_.c_str(), 1);
        else
          unsetenv("BEERS_USERSOL_NODE_FREQ");
        heur_.user_env_set_ = false;
      }

void
KktReformulation::setup_root_heuristics(const PadmRootOptions& opts)
      {
        // bilevel_root_heuristics: the bilevel side reads the manager's flag,
        // the MIP side (CLNS, root overlay) the KKT model's option.
        heur_.builtin_root_ = features_.bilevel_root_heuristics;
        heur_.configure_root_engines(data_, opts, features_);
        // bilevel_root_heuristics=off: no completion engine is
        // ever built (nor the sepa lane that shares it).  PADM stays
        // configured -- node PADM is not a root heuristic -- and builds its
        // persistent instance at the first node run instead (padm_run_node).
        if (!heur_.builtin_root_)
          heur_.greedy_enabled_ = false;
        const bool user_heurs = !heur_.user_heuristics_.empty();

        if (!opts.root && opts.node_freq == 0 && !heur_.greedy_enabled_ &&
            !heur_.rounding_enabled_
            && !user_heurs)
          return;
        // The heuristics are written for the lp-lp model.  A mip-lp model
        // whose leader has no integer columns IS that model (the follower
        // is continuous in both modes), so they run there unchanged; with
        // integer leader columns they stay off (issue #104).
        if (relaxation_mode_ != RelaxationMode::LP_LP &&
            leader_integer_cols_ > 0)
          {
            const bool verbose = ::beers::util::beers_verbose();
            if (opts.root && verbose)
              std::cout << "[padm-root] disabled (mip-lp with "
                        << leader_integer_cols_
                        << " integer leader columns)\n";
            if (heur_.greedy_enabled_ && verbose)
              std::cout << "[greedy-root] disabled (mip-lp with "
                        << leader_integer_cols_
                        << " integer leader columns)\n";
            heur_.greedy_enabled_ = false;
            heur_.rounding_enabled_ = false;
            if (user_heurs)
              {
                // Same rule as the built-ins: the KKT candidate layout the
                // heuristics hand over is the LP-LP one.
                std::cerr << "[user-heur] " << heur_.user_heuristics_.size()
                          << " registered heuristic(s) disabled (mip-lp "
                             "with integer leader columns)\n";
                heur_.user_heuristics_.clear();
              }
            return;
          }
        if (relaxation_mode_ != RelaxationMode::LP_LP &&
            ::beers::util::beers_verbose())
          std::cout << "[heuristics] enabled under mip-lp: the leader has "
                       "no integer columns\n";
        heur_.padm_opts_ = opts;

        install_greedy(opts);

        // the fork publishes the node LP point at every K-th evaluated open
        // node when this is set (read in the fork's runSetup)
        // Node PADM (bilevel_padm_node) does not depend on root PADM: with
        // the root run off it builds its instance at its first node run.
        if (opts.node_freq > 0)
          setenv("BEERS_USERSOL_NODE_FREQ",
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
            const char* prev = std::getenv("BEERS_USERSOL_NODE_FREQ");
            heur_.user_env_set_ = true;
            heur_.user_env_had_prev_ = prev != nullptr;
            heur_.user_env_prev_ = prev ? prev : "";
            setenv("BEERS_USERSOL_NODE_FREQ",
                   std::to_string(heur_.user_node_pub_freq_).c_str(), 1);
          }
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
               ::beers::util::hgs_lb(model_, data_.ll_var_with_lb_idxs[p]));
        for (Index p = 0; p < data_.ll_num_var_with_ub; ++p)
          push(data_.num_primal_vars + data_.ub_dual_pos(p),
               -::beers::util::hgs_ub(model_, data_.ll_var_with_ub_idxs[p]));
      }

void
KktReformulation::setup_sd_aggregate_root_template()
      {
        ensure_c_rows();

        HighsLp::HighsSdTemplate t;
        t.aggregate_root = true;
        t.base_const = Real(0.0);
        {
          IndexVector base_idx;
          RealVector base_val;
          build_sd_base_form(base_idx, base_val);
          t.base_index.assign(base_idx.begin(), base_idx.end());
          t.base_value.assign(base_val.begin(), base_val.end());
        }

        // The template always carries the complementarity-substituted forms.
        const std::vector<SparseVector> D_rows = build_d_rows();
        const RealVector b_of = b_of_vector();

        const Real inf = ::beers::util::hgs_infinity();
        auto is_point = [inf](Real lo, Real hi) {
          return lo == hi && lo > -inf && lo < inf;
        };
        // Terms the constant-factor fold moves into the base form, merged
        // into it after the loop (only when there is any, so a template
        // with nothing to fold keeps its base form byte for byte).  The
        // merged coefficients are summed in double-double; when one of them
        // is not a double the build folds nothing and keeps those links,
        // which the root's fold takes over (foldConstantSdLinks pays the
        // rounding on the side over the presolved box).
        std::map<Index, HighsCDouble> folded_base;
        Count links = 0, folded = 0;
        for (int attempt = 0; attempt < 2; ++attempt)
          {
            const bool fold_here = attempt == 0;
            folded_base.clear();
            t.links.clear();
            links = 0;
            folded = 0;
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
                if (fold_here && is_point(ulo, uhi))
                  {
                    if (ulo != Real(0.0))
                      for (Count e = 0; e < C_i.num_nonzeros(); ++e)
                        folded_base[C_i.index(e)] +=
                          HighsCDouble(ulo) * C_i.value(e);
                    ++folded;
                    continue;
                  }
                if (fold_here && is_point(vi_cix_minus_[p], vi_cix_plus_[p]))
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
                t.links.push_back(std::move(lk));
                ++links;
              }
            if (folded_base.empty()) break;
            std::map<Index, HighsCDouble> merged = folded_base;
            for (size_t k = 0; k < t.base_index.size(); ++k)
              merged[t.base_index[k]] += t.base_value[k];
            bool exact = true;
            for (auto& kv : merged)
              {
                kv.second.renormalize();
                if (double(kv.second - double(kv.second)) != 0.0) exact = false;
              }
            if (!exact) continue;
            t.base_index.clear();
            t.base_value.clear();
            for (const auto& kv : merged)
              {
                const Real v = double(kv.second);
                if (v == Real(0.0)) continue;
                t.base_index.push_back((HighsInt)kv.first);
                t.base_value.push_back(v);
              }
            break;
          }

        ::beers::util::hgs_check(model_.setSdTemplate(t),
                                          "setSdTemplate(aggregate-root)");
        // A row of the Single-level Reformulation block, which is still
        // open: the template is the build-time half of the SD machinery --
        // the link list and the corner DATA computed from committed column
        // bounds.  No rows enter the KKT model here; the aggregate and the
        // corner rows are appended post-presolve (HighsSdRootAggregate),
        // which the SD root block row of the same block reports.
        std::cout << ::beers::util::log_row(
          "SD template",
          std::to_string((long long)links) + " link" +
            (links == 1 ? "" : "s") +
            (folded ? " (" + std::to_string((long long)folded) +
                        " folded: constant factor)"
                    : std::string()) +
            ", compl forms on" +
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
        // Rounded outward (HighsBoxInterval): the box encloses the exact
        // range of C_i x, so a point box means C_i x is that double at every
        // point of the box, and the root's intersection with it stays an
        // enclosure.
        HighsBoxInterval box;
        for (Count e = 0; e < C_i.num_nonzeros(); ++e)
          {
            const Index c = C_i.index(e);
            box.add(C_i.value(e), ::beers::util::hgs_lb(model_, c),
                    ::beers::util::hgs_ub(model_, c));
          }
        lo = box.lower();
        hi = box.upper();
      }

void
KktReformulation::prepare_sd_corners()
      {
        ensure_c_rows();
        const Real inf = ::beers::util::hgs_infinity();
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
            const std::pair<Real, Real> box = sd_dual_box(p);
            vi_lam_lo_[p] = box.first;
            vi_lam_hi_[p] = box.second;

            Real cix_hi = Real(0.0);
            cix_box_bounds(C_i, vi_cix_minus_[p], cix_hi);
          }
        sd_corners_ready_ = true;
      }

TreeScheduling
apply_run_options(Highs& highs,
                  const std::vector<std::pair<std::string, std::string>>&
                    highs_options,
                  bool strict)
      {
        // Raw options override the API settings.  The tree switch is derived
        // only after the last thread override, and a raw `parallel` (an
        // explicit "choose" included) is kept as set.
        TreeScheduling tree;
        for (const auto& kv : highs_options)
          {
            if (highs.setOptionValue(kv.first, kv.second) != HighsStatus::kOk)
              {
                if (!strict) continue;
                throw std::runtime_error("option: HiGHS rejected '"
                                         + kv.first + "=" + kv.second + "'");
              }
            tree.raw_parallel |= kv.first == "parallel";
          }
        const HighsOptions& options = highs.getOptions();
        // threads = 0 is HiGHS's automatic count.  Every decision below and
        // the banner need the count the run really gets: the size of the
        // scheduler this thread already belongs to, else the size a new
        // one gets for 0.  Neither looks at the CPU affinity.
        if (options.threads == 0)
          {
            const int attached = highs::parallel::attached_num_threads();
            highs.setOptionValue("threads", HighsInt(
                attached > 0 ? attached : highs::parallel::default_num_threads()));
            tree.threads_automatic = true;
          }
        if (!tree.raw_parallel)
          highs.setOptionValue("parallel",
            options.bilevel_parallel_tree && options.threads >= 2 ? "on" : "off");
        // Work budgets do not constrain the requested thread count.  Only a
        // single-thread run can promise deterministic scheduling; keep that
        // path serial even if a raw parallel option was supplied.
        if (det_effort() && options.threads == 1)
          highs.setOptionValue("parallel", "off");
        return tree;
      }

void
KktReformulation::configure(Count threads, bool output,
                const std::string& presolve, int random_seed,
                const std::vector<std::pair<std::string, std::string>>&
                  highs_options)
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
        ::beers::util::hgs_param(model_, util::SolverIntParam::NUM_THREADS, IntValue(threads), false);
        ::beers::util::hgs_param(model_, util::SolverIntParam::OUTPUT_FLAG, IntValue(output ? 1 : 0), false);
        ::beers::util::hgs_set_string_option(model_, "presolve", presolve);
        if (random_seed != 0)
          ::beers::util::hgs_set_int_option(model_, "random_seed",
                                                     HighsInt(random_seed));
        apply_run_options(model_, highs_options, /*strict=*/true);
        // The bilevel layer read the same list before the presolve
        // (set_feature_controls); both readers must agree.
        assert(feature_controls_equal(features_, model_.getOptions()));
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

bool
KktReformulation::sd_exact_static_gates_pass()
      {
        // DEFAULT ON; bilevel_sd_exact_row=off disables.  An instance that
        // does not certify is untouched.
        if (!features_.bilevel_sd_exact_row)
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
        // The leader columns left integer (below start): read off the
        // model, not the loader's int/bin counts, so any non-continuous
        // type counts.
        leader_integer_cols_ = 0;
        const std::vector<HighsVarType>& integrality =
          model_.getLp().integrality_;
        for (Index j = 0; j < start && j < Index(integrality.size()); ++j)
          if (integrality[j] != HighsVarType::kContinuous)
            ++leader_integer_cols_;
        // One batched range call (setting an already-continuous column to
        // continuous is a no-op): the per-column setter is O(num_col)
        // inside HiGHS, and this loop was one of the O(num_col^2) walls on
        // supportcase19_0_100 (1.43M columns).
        ::beers::util::hgs_vtype_range(
            model_, start, end - 1, ::beers::util::hgs_continuous());
      }

  } // namespace core
} // namespace beers
