// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for LLPresolve (see ll_presolve.h): the
///         lower-level presolve (spec C1 + C3) -- dual-side zeroing, dominated
///         bounds, duality fixing, FBBT and the elastic chain.  Small
///         predicates/accessors stay inline in the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/core/ll_presolve.h>

#include <bilevel/data/log_layout.hpp>

namespace highs::bilevel
{
  namespace core
  {
void
LLPresolve::run(InstanceData& data)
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

void
LLPresolve::apply_dual_side(Highs& model, const InstanceData& data,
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

void
LLPresolve::apply_dominated(Highs& model, const InstanceData& data,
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

void
LLPresolve::lambda_fbbt_commit(Highs& model, const InstanceData& data,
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

bool
LLPresolve::is_fixed_side_dual(const InstanceData& data, Index n_ll_rows, Index k) const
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

bool
LLPresolve::fixed_at_lb(Index var_idx) const
      {
        return var_idx >= 0 && var_idx < (Index)fixed_side_.size() &&
               fixed_side_[var_idx] == 'l';
      }

bool
LLPresolve::fixed_at_ub(Index var_idx) const
      {
        return var_idx >= 0 && var_idx < (Index)fixed_side_.size() &&
               fixed_side_[var_idx] == 'u';
      }

bool
LLPresolve::dominated_ub_pinned(Index var_idx) const
      {
        return var_idx >= 0 && var_idx < (Index)dom_ub_pinned_.size() &&
               dom_ub_pinned_[var_idx] != 0;
      }

bool
LLPresolve::dominated_lb_pinned(Index var_idx) const
      {
        return var_idx >= 0 && var_idx < (Index)dom_lb_pinned_.size() &&
               dom_lb_pinned_[var_idx] != 0;
      }

LLPresolve::Index
LLPresolve::dominated_ub_row(Index var_idx) const
      {
        return (var_idx >= 0 && var_idx < (Index)dom_ub_row_.size())
                 ? dom_ub_row_[var_idx] : Index(-1);
      }

LLPresolve::Index
LLPresolve::dominated_lb_row(Index var_idx) const
      {
        return (var_idx >= 0 && var_idx < (Index)dom_lb_row_.size())
                 ? dom_lb_row_[var_idx] : Index(-1);
      }

bool
LLPresolve::row_sense_flipped(Index r) const
      {
        return r >= 0 && r < (Index)flipped_row_.size() && flipped_row_[r] != 0;
      }

bool
LLPresolve::row_has_empty_d(Index r) const
      {
        return r >= 0 && r < (Index)empty_d_row_.size() && empty_d_row_[r] != 0;
      }

const std::vector<char>&
LLPresolve::eq_row_column_marks(const InstanceData& data) const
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

bool
LLPresolve::col_has_free_dual(const InstanceData& data, Index j) const
      {
        const std::vector<char>& m = eq_row_column_marks(data);
        return j >= 0 && j < (Index) m.size() && m[j] == 1;
      }

bool
LLPresolve::witness_ub_representative_valid(const std::vector<double>& closed_form_ub,
                                      Index r, Real wub)
      {
        if (!(wub < ::highs::bilevel::util::hgs_infinity())) return false;
        const double cf = (r >= 0 && r < (Index)closed_form_ub.size())
                            ? closed_form_ub[r] : -1.0;
        return cf >= 0.0 && wub >= Real(cf) * Real(1.0 - 1e-9);
      }

bool
LLPresolve::absorption_certified(const InstanceData& data, Index var_idx) const
      {
        // Mark 1 only: a presolve-flipped '=' row (mark 2) still admits its
        // original nonnegative dual, so the sign argument survives there.
        if (col_has_free_dual(data, var_idx)) return false;
        return data.primal_vars.ub(var_idx) - data.primal_vars.lb(var_idx)
                 > kCertEps;
      }

const std::vector<LLPresolve::Index>&
LLPresolve::pinned_dual_ids() const
      {
        return pinned_dual_ids_;
      }

void
LLPresolve::append_dominated_detail(std::ostringstream& oss, const char* side,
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
LLPresolve::print_report() const
      {
        // The "Lower level" part of the Bilevel Presolve block; the caller
        // owns the block title and its wall time (shape:
        // bilevel/data/log_layout.hpp).
        namespace lg = ::highs::bilevel::util;
        auto row = [](const std::string& label, const std::string& value) {
          std::cout << ::highs::bilevel::util::log_subrow(label, value);
        };
        if (!::highs::bilevel::util::hbs_env_gate_on("HBS_LL_PRESOLVE"))
          {
            std::cout << lg::log_row(
              "Lower level",
              std::string("off (HBS_LL_PRESOLVE)") +
                (::highs::bilevel::util::hbs_env_gate_on("HBS_LAMBDA_FBBT")
                   ? ", lambda-ub FBBT on: " +
                     std::to_string(stats_.lambda_ubs_committed) + " committed"
                   : ", lambda-ub FBBT off"));
            return;
          }
        if (!stats_.fired())
          {
            std::cout << lg::log_row("Lower level", "no reductions");
            return;
          }
        std::cout << lg::log_row("Lower level");
        // A RULE THAT FIRED NOTHING PRINTS NOTHING.  stats_.fired() above
        // already established that something happened, so the reader wants the
        // rules that did it, not a fixed ten-row form in which most values
        // are 0 (the dominated-bounds row has always worked this way).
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
          oss << "tightened " << tightened
              << (tightened == 1 ? " bound in " : " bounds in ")
              << stats_.fbbt_rounds
              << (stats_.fbbt_rounds == 1 ? " round" : " rounds");
          if (stats_.mu_ubs_committed)
            oss << " (incl " << stats_.mu_ubs_committed << " mu)";
          row("FBBT", oss.str());
        }
      }

int
LLPresolve::fbbt_fixpoint(const std::vector<FbbtRow>& rows, std::vector<Real>& lo,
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

LLPresolve::Real
LLPresolve::fbbt_seed(Real v)
      {
        const Real hgs_inf = ::highs::bilevel::util::hgs_infinity();
        if (v >= hgs_inf) return std::numeric_limits<Real>::infinity();
        if (v <= -hgs_inf) return -std::numeric_limits<Real>::infinity();
        return v;
      }

void
LLPresolve::row_activity_counted(const FbbtRow& row, const std::vector<Real>& lo,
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

void
LLPresolve::row_activity(const FbbtRow& row, const std::vector<Real>& lo,
                   const std::vector<Real>& hi, Real& act_lo, Real& act_hi)
      {
        const Real inf = std::numeric_limits<Real>::infinity();
        int n_lo_inf, n_hi_inf;
        row_activity_counted(row, lo, hi, act_lo, act_hi, n_lo_inf, n_hi_inf);
        if (n_lo_inf > 0) act_lo = -inf;
        if (n_hi_inf > 0) act_hi =  inf;
      }

void
LLPresolve::build_ll_structure(const InstanceData& data)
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

void
LLPresolve::duality_fixing(InstanceData& data)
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

void
LLPresolve::fbbt_rows_and_bounds(InstanceData& data)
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

void
LLPresolve::dominated_bounds(const InstanceData& data)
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

void
LLPresolve::elastic_chain(InstanceData& data)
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

void
LLPresolve::record_pin(Index local_dual_id)
      {
        pinned_dual_ids_.push_back(local_dual_id);
      }

  } // namespace core
} // namespace highs::bilevel
