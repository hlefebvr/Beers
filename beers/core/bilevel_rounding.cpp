// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for BilevelRounding (see bilevel_rounding.h): the
///         LP-point rounding/polish heuristic -- sigma decode, the polish model
///         build/solve, bound save/restore.  Small accessors and the bound
///         structs stay in the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/bilevel_rounding.h>

#include <beers/data/aux_lp.h>

namespace beers
{
  namespace core
  {
    namespace rounding
    {
bool
BilevelRounding::run(const std::vector<Real>& point, Real time_cap,
            Real wall_left)
        {
          // One wall deadline for the whole FIRE, counted from t0, so it also covers a lazy
          // build_polish() (the first fire pays the model copy): the -t wall
          // the caller has left.  Under BEERS_DETERMINISTIC that is the only
          // wall stop -- no relative kHeurWallFactor x cap net, as for DVS
          // and the other auxiliary LPs (determinism.md, "Current
          // contract") -- and each solve stops on work at the fire's
          // remaining effort.  Without it the per-solve limit is remaining()
          // itself (wall), clamped to this deadline.  Each solve's limits
          // are relative to that solve (LpSolveRequest), never to the
          // persistent polish LP's lifetime clock (#27).
          const auto t0 = std::chrono::steady_clock::now();
          polish_ticks0_ = polish_ ? polish_->effort() : 0.0;
          if (!(time_cap > 0) || !std::isfinite(time_cap) ||
              !(wall_left > 0) || std::isnan(wall_left))
            return false;
          // Baseline for this run's deterministic budget.  polish_ may not
          // exist yet (build_polish() is lazy); 0.0 is still the right
          // baseline in that case, because a freshly constructed Highs starts
          // at zero ticks, so the later delta measures exactly this run.  When
          // polish_ DOES persist from an earlier run() its accumulated ticks
          // are captured here, which is what makes the delta per-run.
          //
          // Before any of that: a fire whose restore_bounds() failed left the
          // model pinned on a stale sigma, so rebuild rather than polish
          // against it.  (backlog 4.5)
          if (polish_stale_)
            {
              polish_.reset();
              polish_stale_ = false;
            }
          polish_ticks0_ = polish_ ? polish_->effort() : 0.0;
          const double rate = det_ticks_per_sec();
          if (det_effort() && (!(rate > 0) || !std::isfinite(rate) ||
                              !std::isfinite(time_cap * rate)))
            return false;
          if (!polish_ && !polish_failed_)
            build_polish();
          if (!polish_)
            return false;
          if (Index(point.size()) != num_cols_)
            {
              if (debug_)
                std::cerr << "[round-dbg] point size " << point.size()
                          << " != " << num_cols_ << "\n";
              return false;
            }

          const auto solve = [&]() {
            const Real wall_used = std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - t0).count();
            const Real effort_left = remaining(t0, time_cap);
            // Deterministic work stop of THIS solve: what the fire has left,
            // relative to the polish LP's current effort (at least one work
            // unit), as #27 set it.  Equivalent to one fire-level stop at
            // ticks0 + cap x rate while only the solves count work, and still
            // per solve if something else (a lazy build) ever does.
            if (polish_)
              polish_stop_tick_ = polish_->effort()
                + std::max(1.0, double(effort_left) * rate);
            return polish_solve(effort_left, wall_left - wall_used);
          };
          decode(point);
          const bool found = solve();
          restore_bounds();
          return found;
        }

const std::string&
BilevelRounding::decode_key(const std::vector<Real>& point)
        {
          if (!polish_ && !polish_failed_)
            build_polish();
          decode(point, /*apply=*/false);
          return last_key_;
        }

BilevelRounding::Real
BilevelRounding::remaining(const std::chrono::steady_clock::time_point& t0,
                  Real cap) const
        {
          const Real used = Real(effort_secs(polish_ticks_used(), t0));
          return std::max(Real(0), cap - used);
        }

double
BilevelRounding::polish_ticks_used() const
        {
          return polish_ ? polish_->effort() - polish_ticks0_ : 0.0;
        }

void
BilevelRounding::build_polish()
        {
          HighsLp lp = src_.getLp();
          // Effective KKT bounds (set_column_bounds), when supplied: the
          // polish LP, its restore originals and the integer clamp targets
          // all read the effective box.
          if (col_lb_ && col_ub_ && col_lb_->size() == lp.col_lower_.size() &&
              col_ub_->size() == lp.col_upper_.size())
            {
              lp.col_lower_ = *col_lb_;
              lp.col_upper_ = *col_ub_;
            }
          // A rebuild (run() after a failed restore_bounds()) refills the
          // bookkeeping below from scratch: appending to the previous build's
          // entries duplicated every integer column, so decode() wrote the
          // '#<values>' key section twice and no later key matched a face
          // tried before the rebuild.  (#27)
          int_cols_.clear();
          col_orig_.clear();
          row_orig_.clear();
          // Integer columns are handled by ROUNDING-AND-FIXING (decode), not
          // by the polish solve: record them with their original bounds (the
          // clamp targets), then strip integrality so the polish stays a
          // plain LP.
          for (Index j = 0; j < Index(lp.integrality_.size()); ++j)
            if (lp.integrality_[j] != HighsVarType::kContinuous)
              int_cols_.push_back({j, lp.col_lower_[j], lp.col_upper_[j]});
          lp.integrality_.clear();
          lp.bilevel_.pairs.clear();
          lp.bilevel_.row_pairs.clear();
          num_cols_ = Index(lp.num_col_);

          // An auxiliary LP (aux_lp), single-threaded: runs on its own async
          // thread, keep it off the shared work-stealing pool.  A failed load
          // was ignored before (the restore originals below then read past
          // an empty model); now it leaves no polish LP, and run() fails.
          polish_ = ::beers::util::make_aux_lp(
            ::beers::util::aux_lp_settings(1, /*presolve_off=*/true,
                                           /*output=*/debug_),
            src_, ::beers::util::AuxLpOwner::kPolish);
          polish_secs_ = 0.0;
          if (polish_ &&
              ::beers::util::aux_lp_load(*polish_, std::move(lp))
                != LpReturn::kOk)
            polish_.reset();
          if (!polish_)
            {
              // Latched: the old code kept its (empty) polish model and
              // never rebuilt it, so neither do later fires.
              polish_failed_ = true;
              if (debug_ || ::beers::util::beers_verbose())
                std::cerr << "[round] polish LP not built\n";
              return;
            }

          // originals for restore_bounds(): only pair columns / pair rows
          // are ever touched
          const HighsLp& polish_lp = polish_->highs().getLp();
          const double* col_lo = polish_lp.col_lower_.data();
          const double* col_hi = polish_lp.col_upper_.data();
          const double* row_lo = polish_lp.row_lower_.data();
          const double* row_hi = polish_lp.row_upper_.data();
          for (const auto& p : col_pairs_)
            {
              col_orig_.push_back({p.first,  col_lo[p.first],
                                              col_hi[p.first]});
              col_orig_.push_back({p.second, col_lo[p.second],
                                              col_hi[p.second]});
            }
          for (const auto& p : row_pairs_)
            {
              col_orig_.push_back({p.second, col_lo[p.second],
                                              col_hi[p.second]});
              row_orig_.push_back({p.first,  row_lo[p.first],
                                              row_hi[p.first]});
            }
          // integer columns are fixed at rounded values by every decode
          for (const auto& c : int_cols_)
            col_orig_.push_back({c.idx, c.lo, c.hi});
        }

bool
BilevelRounding::restore_bounds()
        {
          bool ok = true;
          for (const auto& c : col_orig_)
            ok = (polish_->highs().changeColsBounds(1, &c.idx, &c.lo, &c.hi)
                    == HighsStatus::kOk) && ok;
          for (const auto& r : row_orig_)
            ok = (polish_->highs().changeRowsBounds(1, &r.idx, &r.lo, &r.hi)
                    == HighsStatus::kOk) && ok;
          if (!ok)
            {
              polish_stale_ = true;
              std::cerr << "[round] restoring the polish model's bounds "
                           "failed; it will be rebuilt before the next fire\n";
            }
          return ok;
        }

void
BilevelRounding::decode(const std::vector<Real>& point, bool apply)
        {
          const Real eps = Real(1e-9);
          Count n_col_fix = 0, n_lam_fix = 0, n_row_active = 0;
          last_key_.clear();
          last_key_.reserve(col_pairs_.size() + row_pairs_.size() + 1);

          for (Count k = 0; k < (Count)col_pairs_.size(); ++k)
            {
              const auto& p = col_pairs_[k];
              const bool up = k < (Count)col_at_upper_.size() &&
                              col_at_upper_[k] != 0;
              const Real bv =
                  k < (Count)col_bound_.size() ? col_bound_[k] : Real(0);
              // a = |primal RESIDUAL from the pair's reference bound|
              // (== |value| for the historic slack encoding, bv 0 lower)
              const Real a = std::fabs(up ? bv - point[p.first]
                                          : point[p.first] - bv);
              const Real b = std::fabs(point[p.second]);
              // zero the smaller side; on a 0-0 tie prefer the dual side
              // (keeps the primal free to satisfy the follower rows)
              const Index fix = (a < b - eps) ? p.first : p.second;
              last_key_.push_back(fix == p.first ? 'a' : 'b');
              if (apply)
                {
                  if (fix == p.first)
                    {
                      // Pin the PRIMAL side at its reference bound with a
                      // ONE-SIDED tightening: a y carrying both an lb-pair
                      // and a ub-pair can receive both pins, and one-sided
                      // tightenings then intersect to an empty box -> the
                      // polish LP goes infeasible and the candidate is
                      // soundly discarded, instead of a second two-sided
                      // fix certifying a point that violates the
                      // overwritten pair.
                      if (up)
                        ::beers::util::aux_lp_set_lb(*polish_, fix, bv);
                      else
                        ::beers::util::aux_lp_set_ub(*polish_, fix, bv);
                    }
                  else
                    {
                      const Real zero = Real(0);
                      polish_->highs().changeColsBounds(1, &fix, &zero, &zero);
                    }
                }
              ++n_col_fix;
            }
          last_key_.push_back('|');

          // row pairs need the row activities at the point.  The walk below
          // indexes a_matrix_ COLUMN-wise; the incumbent model stays colwise
          // today, but a silent format flip would misindex every activity,
          // so fail loudly instead.  Skipped entirely when there are no row
          // pairs: decode_key() advertises itself as cheap and is called per
          // node trigger, and this O(nnz) pass was its dominant cost.
          const HighsLp& lp = src_.getLp();
          // act_ is a MEMBER buffer: decode fires once per node trigger, and
          // a fresh O(num_row) allocation per fire showed up in the profile;
          // assign() reuses the capacity across fires.
          if (!row_pairs_.empty())
            {
              require(lp.a_matrix_.isColwise());
              act_.assign(lp.num_row_, Real(0));
              for (Index j = 0; j < lp.num_col_; ++j)
                {
                  const Real xj = point[j];
                  if (xj == Real(0)) continue;
                  for (HighsInt e = lp.a_matrix_.start_[j];
                       e < lp.a_matrix_.start_[j + 1]; ++e)
                    act_[lp.a_matrix_.index_[e]] += lp.a_matrix_.value_[e] * xj;
                }
            }
          for (const auto& p : row_pairs_)
            {
              const Real lo = lp.row_lower_[p.first];
              const Real hi = lp.row_upper_[p.first];
              // registered row pairs are one-sided inequalities; anything
              // else has no well-defined "active side" here -- leave free
              // (an unfixed pair can only make the polish point violate the
              // engine's pair certificate, never accept an unsound one)
              Real slack;
              if (hi < kHighsInf && lo <= -kHighsInf)
                slack = hi - act_[p.first];
              else if (lo > -kHighsInf && hi >= kHighsInf)
                slack = act_[p.first] - lo;
              else
                { last_key_.push_back('-'); continue; }
              const Real lam = std::fabs(point[p.second]);
              const bool fix_lam = lam <= slack + eps;
              last_key_.push_back(fix_lam ? 'l' : 'r');
              if (!apply)
                continue;
              if (fix_lam)
                {
                  const Real zero = Real(0);
                  polish_->highs().changeColsBounds(1, &p.second, &zero, &zero);
                  ++n_lam_fix;
                }
              else if (hi < kHighsInf)
                {
                  polish_->highs().changeRowsBounds(1, &p.first, &hi, &hi);
                  ++n_row_active;
                }
              else
                {
                  polish_->highs().changeRowsBounds(1, &p.first, &lo, &lo);
                  ++n_row_active;
                }
            }
          // Integer columns: round to the nearest in-bounds integer and fix.
          // Part of the canonical key:
          // with integer columns present, sigma alone no longer determines
          // the polish point, so dedup across fires must see the values too.
          Count n_int_fix = 0;
          if (!int_cols_.empty())
            {
              last_key_.push_back('#');
              for (const auto& c : int_cols_)
                {
                  const Real v = std::min(
                    c.hi, std::max(c.lo, std::round(point[c.idx])));
                  last_key_ += std::to_string((long long)v);
                  last_key_.push_back(',');
                  if (!apply)
                    continue;
                  polish_->highs().changeColsBounds(1, &c.idx, &v, &v);
                  ++n_int_fix;
                }
            }
          if (debug_)
            std::cerr << "[round-dbg] decode"
                      << " col_fix=" << n_col_fix << "/" << col_pairs_.size()
                      << " lam_fix=" << n_lam_fix
                      << " row_active=" << n_row_active
                      << " (row pairs " << row_pairs_.size() << ")"
                      << " int_fix=" << n_int_fix << "/" << int_cols_.size()
                      << "\n";
        }

bool
BilevelRounding::polish_solve(Real effort_left, Real wall_left)
        {
          if (!(effort_left > 0)) return false;
          if (!(wall_left > 0))
            {
              if (debug_)
                std::cerr << "[round-dbg] polish skipped: fire deadline "
                             "reached\n";
              return false;
            }
          LpSolveRequest request;
          request.time_limit = det_effort() ? double(wall_left)
                                           : double(std::min(wall_left, effort_left));
          if (det_effort()) request.work_deadline = polish_stop_tick_;
          // the engine answers the LP where the instance routes it
          request.hints = ::beers::util::aux_lp_hints(*polish_);
          LpSolveResult result;
          try
            {
              polish_->solve(request, result);
            }
          catch (const std::exception& e)
            {
              if (debug_)
                std::cerr << "[round-dbg] polish threw: " << e.what() << "\n";
              return false;
            }
          polish_secs_ += result.seconds;
          if (debug_)
            std::cerr << "[round-dbg] polish status = "
                      << lpStatusToString(result.status)
                      << " obj = "
                      << polish_->objectiveValue()
                      << " iters = " << result.simplex_iterations
                      << " work = " << result.work
                      << " wall_limit = " << request.time_limit << "\n";
          if (::beers::util::aux_lp_exit_code(*polish_, result, "round polish")
              != MIPSolverExitCode::OPTIMAL)
            return false;
          best_full_ = polish_->colValues();
          best_obj_  = polish_->objectiveValue();
          return true;
        }

bool
BilevelRounding::debug_env()
        {
          static const bool v =
            ::beers::util::beers_env_on("BEERS_ROUND_DEBUG", false);
          return v;
        }

    } // namespace rounding
  } // namespace core
} // namespace beers
