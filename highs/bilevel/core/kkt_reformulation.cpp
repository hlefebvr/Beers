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

#include <bilevel/core/kkt_reformulation.h>

#include <bilevel/data/log_layout.hpp>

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
        construction_time_ = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t0).count();
      }

void
KktReformulation::run_bilevel_presolve()
      {
        if (bilevel_presolve_done_) return;
        ul_presolve_.run(data_);
        ll_presolve_.run(data_);
        bilevel_presolve_done_ = true;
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
        run_bilevel_presolve();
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

double
KktReformulation::capbound_experiment_Z()
      {
        const char* z = std::getenv("HBS_SD_CAPBOUND");
        return z ? std::atof(z) : -1.0;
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
        // Parallelism (-j sets the thread count; N>1 needed for both):
        //  - background side-probe: on by default for -j N (opt out with
        //    HIGHS_COMPL_PROBE_BACKGROUND=0) -- runs the complementarity probe
        //    concurrently with the tree instead of the serial root probe
        //    blocking the root ~5s,
        // Parallel MIP TREE search is deliberately unreachable: it is not
        // auto-enabled by -j, it measured negative on <=4 cores (node
        // inflation, net slower), and the env hook that could opt into it
        // (HBS_HIGHS_OPTS="parallel=on") was deleted 2026-09-11.  Setting
        // the HiGHS `parallel` option from library code is still possible;
        // nothing in this binary does it.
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
        heur_.padm_opts_.bnb_time_limit = bnb_budget;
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
KktReformulation::add_strategy_value_root_cuts(Real bnb_time_limit, Count threads)
      {
        Highs kel;
        // rows are appended between solves: keep the basis warm (presolve off)
        ::highs::bilevel::util::hgs_aux_lp(kel, IntValue(threads));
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

void
KktReformulation::configure_root_heuristic_engines(const PadmRootOptions& opts)
      {
        // Greedy follower-response heuristic, peer of PADM.  Thread policy:
        //   j == 1 : PADM only (greedy off) -- no spare thread to run it on
        //            ... except that greedy-first (below) turns it back on.
        //   j >= 2 : greedy runs FIRST (one follower LP), then the PADM
        //            portfolio gets all j threads (see n_workers in
        //            padm_run_root); the old j-1 split belonged to the lane
        //            plan that greedy-first replaced.
        // HBS_GREEDY=0 opts out entirely.
        heur_.greedy_enabled_ = opts.threads >= 2;
        // Greedy-first is the DEFAULT at every thread count.  It targets
        // large pure-continuous LP-LP models where PADM does not complete a
        // single ADM alternation inside its cap (measured iters=0 on 28 of
        // 31 such instances, unchanged at 4x the cap) while greedy needs one
        // follower LP.
        //
        // It used to default to -j 1 only, with greedy on its own LANE at
        // -j >= 2 so it overlapped PADM "for free".  That overlap was not
        // free: PADM then STARTS with no point in hand, by construction, so
        // padm_run_root's "no point exists yet" override hands it the whole
        // remaining -t budget (min_cap = bnb_time_left) and it runs without
        // the greedy seed cut.  Measured on air04-0.1 at -j 4: 396 s of a
        // 400 s limit in the root PADM portfolio, 31 tree nodes, time limit
        // -- against 20 s to optimality at -j 1.  Greedy-first at -j 4: 11.5 s.
        // The completion the lane was hiding costs 0.02 s there; the
        // expensive completions (170-254 s, coupling-heavy) are gone anyway,
        // removed by the coupling gate below.  HBS_GREEDY_FIRST=0 restores
        // the lane plan.
        heur_.greedy_first_ = ::highs::bilevel::util::hbs_env_on(
          "HBS_GREEDY_FIRST", true);
        if (heur_.greedy_first_)
          heur_.greedy_enabled_ = true;
        if (!::highs::bilevel::util::hbs_env_on("HBS_GREEDY", true))
          heur_.greedy_enabled_ = false;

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
        // SCOPE, 2026-09-18: ONE gate off this fraction.
        // HBS_GREEDY_COUPLING_MAX (0.10) disables greedy-root ENTIRELY above
        // the threshold.  Two other users of the fraction have been deleted:
        // the bound-move SWEEP it used to gate (measured worthless on 434),
        // and a second ORDER threshold at 0.15 that put the completion after
        // PADM.  The ordering was unreachable once this gate disabled greedy
        // at 0.10 -- greedy cannot be ordered after PADM above 0.15 if it is
        // off above 0.10 -- so the chain now has exactly one order:
        // completion, then PADM.  (Historical note, still worth knowing: the
        // two thresholds were briefly ONE number at 0.15, which silently
        // re-enabled the sweep on everything in (0.10, 0.15] -- two
        // behaviour changes on one knob, and a regression in that band
        // attributable to neither.)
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
          heur_.coupling_frac_ = total_rows > 0
            ? Real(coupling_rows.size()) / Real(total_rows) : Real(0);
          if (::highs::bilevel::util::hbs_env_on("HBS_COUPLING_DIAG", false))
            std::cout << "[coupling] ul_rows=" << ul_rows
                      << " ul_rows_with_ll_vars=" << coupling_rows.size()
                      << " ll_rows=" << ll_rows
                      << " total=" << total_rows
                      << " coupling_frac=" << heur_.coupling_frac_ << "\n";
          // The SWEEP threshold: unchanged at 0.10, where the hit table put
          // it.  Raising it would hand the sweep back to instances whose
          // fraction lies in (0.10, 0.15], which no measurement asked for.
          const Real coupling_max = Real(::highs::bilevel::util::hbs_env_double(
            "HBS_GREEDY_COUPLING_MAX", 0.10));
          // The threshold above is where the bound-move SWEEP's hit table put
          // it.  The sweep itself is GONE -- measured on the full curated set
          // at 33 fires and 248.9 s, 95% of it on fires that improved
          // nothing, and its four improvements did not survive a re-run with
          // it disabled -- so `coupling_gated` now decides only whether
          // greedy runs AT ALL (see the completion gate below).
          const bool coupling_gated = heur_.coupling_frac_ > coupling_max;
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
          // This gate made the old ORDER threshold (0.15, which put the
          // completion after PADM) unreachable -- greedy cannot be ordered
          // after PADM above 0.15 if it is off above 0.10 -- and that path
          // has since been DELETED.  The chain has one order: completion,
          // then PADM.
          // HBS_GREEDY_COUPLING_GATES_COMPLETION=0 makes the coupling gate
          // inert: with the sweep deleted the completion is all greedy has,
          // so a gate that does not stop it stops nothing.
          const bool gate_completion =
            ::highs::bilevel::util::hbs_env_on(
              "HBS_GREEDY_COUPLING_GATES_COMPLETION", true);
          const bool completion_gated =
            gate_completion && coupling_gated && heur_.greedy_enabled_;
          if (completion_gated)
            {
              if (opts.mode != 0 && ::highs::bilevel::util::hbs_verbose())
                std::cout << "[greedy-root] disabled: " << heur_.coupling_frac_
                          << " of all rows are upper-level rows containing "
                             "lower-level variables (> " << coupling_max
                          << ")\n";
              heur_.greedy_enabled_ = false;
            }
        }

        // LP-point rounding (side-fix + polish), the cheapest peer: one
        // warm LP per root point.  HBS_ROUND=0 opts out; HBS_ROUND_NODES=0
        // keeps the root run but disables the node re-fires.
        heur_.rounding_enabled_ = ::highs::bilevel::util::hbs_env_on("HBS_ROUND", true);
        // The two rounding lanes did OPPOSITE jobs and the 434 attribution
        // sweep separated them cleanly.  Only ONE is left:
        //
        //   round-relax  PRODUCER: rounded the relaxation point.  326 runs,
        //                324.3 s, 239 of them found nothing, 48 produced a
        //                point WORSE than what was in hand, and it was the
        //                best heuristic point exactly TWICE.  Both survivals
        //                were re-run with rounding off and neither changed an
        //                outcome.  DELETED.
        //
        //   round-cand   IMPROVER: re-optimises the leader objective over
        //                each found candidate's own complementarity pattern.
        //                45.4 s, and it STAYS ON -- see the polish asymmetry
        //                at its call site.
        // Node re-fires now default OFF -- see the FJ/node-heuristic note
        // below.  HBS_ROUND_NODES=1 restores them.
        heur_.round_nodes_enabled_ =
          heur_.rounding_enabled_ &&
          ::highs::bilevel::util::hbs_env_on("HBS_ROUND_NODES", false);

        // Pair-aware Feasibility Jump, seeded from the best root candidate
        // (needs the rounding polisher).  DEFAULT OFF (2026-07-30, measured
        // dry-or-negative at -j 1); kept one flag away (HBS_FJ=1) because
        // the -j >= 2 bus-lane regime was not covered -- re-measure before
        // trusting.  (measurement table: docs/heuristics.md)
        heur_.fj_enabled_ = heur_.rounding_enabled_ &&
                      ::highs::bilevel::util::hbs_env_on("HBS_FJ", false);
        // What heur_.fj_enabled_=false suppresses depends on the thread count:
        // root FJ is independently gated on threads >= 2, so at -j 1 this
        // flag only controls the node-level FJ burst (HBS_FJ=1 will NOT
        // bring root FJ back at -j 1).
        if (opts.mode != 0 && !heur_.fj_enabled_ && heur_.rounding_enabled_ &&
            ::highs::bilevel::util::hbs_verbose())
          {
            // NB: heur_.padm_opts_ is only assigned below -- read the incoming opts
            if (opts.threads >= 2)
              std::cout << "[fj] off by default: root FJ and node bursts "
                           "(HBS_FJ=1 enables)\n";
            else
              std::cout << "[fj] node bursts off by default (HBS_FJ=1 "
                           "enables them; root FJ is separately disabled at "
                           "-j 1 regardless)\n";
          }
        if (opts.mode != 0 && !heur_.round_nodes_enabled_ &&
            heur_.rounding_enabled_ && ::highs::bilevel::util::hbs_verbose())
          std::cout << "[round-node] off by default (HBS_ROUND_NODES=1 "
                       "enables)\n";

        // Node-level FJ burst (Dive origin): seed a short pair-aware FJ walk
        // from the published node LP point, polish, inject any strict global
        // improvement -- a distinct primal move from padm_run_node (penalty
        // re-solve) and round_run_node (single-sigma polish). Inline like
        // its siblings, same budget/backoff/dedup scaffolding. Default ON
        // (needs the FJ engine, so gated on heur_.fj_enabled_); the shared node
        // warm-up gate (HBS_NODE_HEUR_START) keeps it off easy instances.
        // HBS_FJ_NODE=0 to disable.
        heur_.fj_nodes_enabled_ =
          heur_.fj_enabled_ &&
          ::highs::bilevel::util::hbs_env_on("HBS_FJ_NODE", true);

      }

void
KktReformulation::install_greedy(const PadmRootOptions& opts)
      {
        if (heur_.greedy_enabled_)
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
            heur_.greedy_.reset(new GreedyHeuristic(model_, data_, dom_shift));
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
KktReformulation::setup_root_heuristics(const PadmRootOptions& opts)
      {
        configure_root_heuristic_engines(opts);

        if (opts.mode == 0 && !heur_.greedy_enabled_ && !heur_.rounding_enabled_)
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
            return;
          }
        heur_.padm_opts_ = opts;

        install_greedy(opts);

        // the fork publishes the node LP point at every K-th evaluated open
        // node when this is set (read in the fork's runSetup), optionally
        // gated to nodes at or below a minimum depth; node-level rounding
        // consumes the same publications, so it keeps them on when PADM is
        // disabled
        if ((opts.mode != 0 || heur_.round_nodes_enabled_ || heur_.fj_nodes_enabled_) &&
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

bool
KktReformulation::sd_row_contributes_nothing(Index p) const
      {
        // Order matters: row_has_empty_d() is the RANGE-GUARDED query, so a
        // stray out-of-range row index short-circuits here and never reaches
        // the column read below.
        if (!ll_presolve_.row_has_empty_d(p)) return false;
        const Index dual_col = data_.num_primal_vars + p;
        return ::highs::bilevel::util::hgs_lb(model_, dual_col) == Real(0.0) &&
               ::highs::bilevel::util::hgs_ub(model_, dual_col) == Real(0.0);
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
            // C1.e: -b_p*lambda_p is identically 0 on an empty-D row, so the
            // entry would be pure bookkeeping -- carried through
            // remapSdTemplate on every presolve round for nothing.  (Why this
            // is not the forbidden term drop: sd_row_contributes_nothing.)
            if (sd_row_contributes_nothing(ll_row)) continue;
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
        // A row of the Single-level Reformulation block, which is still
        // open: the template is the build-time half of the SD machinery --
        // the link list and the corner DATA computed from committed column
        // bounds.  No rows enter the KKT model here; the aggregate and the
        // corner rows are appended post-presolve (HighsSdRootAggregate),
        // which the Extended form. row of the same block reports.
        std::cout << ::highs::bilevel::util::log_row(
          "SD template",
          std::to_string((long long)links) + " link" +
            (links == 1 ? "" : "s") + ", compl forms " +
            (with_compl ? "on" : "off"));
      }

void
KktReformulation::first_oes_cix_plus_pass(Index n_ll)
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

KktReformulation::Index
KktReformulation::first_uncovered_sd_link() const
      {
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        const Index n_ll = data_.ll_num_primal_constraints;
        // The gate must accept EXACTLY the links HighsSdRootAggregate can later
        // emit a facet for.  The builder emits four families: the classic
        // overestimators OE1/OE2 (each needs a finite C_p x box) and -- when
        // the template carries the complementarity-substituted forms
        // (HBS_R_COMPL_OES=1, its default) -- C1/C2 (each needs a finite D_p y
        // box instead).  Demanding only OE1/OE2 wrongly discarded the WHOLE
        // block whenever a link had an open C_p x box but a closed D_p y box,
        // although the template already carries and the builder already emits
        // C1/C2 for exactly that link.  So a link is covered when ANY family
        // covers it; each accepted link then really gets a facet (builder
        // agreement: HighsSdRootAggregate deriveSdBlockAndCorners, whose
        // presolved-space gate mirrors this term for term).  HBS_SD_GATE_MIX=0
        // reverts to the classic-only gate.  (screen census: screen_sd_gate.)
        const bool gate_mix =
          ::highs::bilevel::util::hbs_env_on("HBS_SD_GATE_MIX", true) &&
          r_compl_oes() == 1;
        std::vector<SparseVector> D_rows;
        if (gate_mix) D_rows = build_d_rows();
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
            if (have1 || have2) continue;   // a classic overestimator covers it
            if (gate_mix)
              {
                // C1 needs (lambda lower, D_p y lower) finite; C2 needs
                // (lambda upper, D_p y upper) finite -- verbatim the emission
                // conditions of families 3/4 in HighsSdRootAggregate.  The
                // exact D_p == 0 case falls out with a degenerate [0, 0] D_p y
                // box: it still consults a lambda corner here, because the
                // builder emits it AS a C1/C2 facet (z <= b*u), which needs
                // one -- a link whose lambda is free on BOTH sides is covered
                // by no builder family and must still veto the block.
                Real Vl = Real(0.0), Vh = Real(0.0);
                if (p < (Index) D_rows.size())
                  cix_box_bounds(D_rows[p], Vl, Vh);
                else { Vl = -inf; Vh = inf; }
                const bool have3 = vi_lam_lo_[p] > -inf && Vl > -inf;
                const bool have4 = vi_lam_hi_[p] < inf && Vh < inf;
                if (have3 || have4) continue;   // a compl form covers it
              }
            return p;   // no family covers this link: the whole row is vacuous
          }
        return Index(-1);
      }

int
KktReformulation::screen_level()
      {
        static const int v =
          ::highs::bilevel::util::hbs_env_int("HBS_SD_GATE_SCREEN", 0);
        return v;
      }

void
KktReformulation::screen_sd_gate()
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
        // Raw passthrough LAST, so it overrides the values set above.  HiGHS
        // parses the string into the option's own type; a bad name or value
        // is a usage error and must not run silently on the defaults.
        for (const auto& kv : highs_options)
          if (model_.setOptionValue(kv.first, kv.second) != HighsStatus::kOk)
            throw std::runtime_error("--highs-option: HiGHS rejected '"
                                     + kv.first + "=" + kv.second + "'");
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
