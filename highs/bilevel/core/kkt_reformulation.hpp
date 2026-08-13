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

#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/data/pbc.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/instance_loader.hpp>
#include <bilevel/data/model_builder.hpp>
#include <bilevel/data/model_sanity_checker.hpp>
#include <bilevel/data/solution_handler.hpp>
#include <bilevel/data/solution_checker.hpp>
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
#include <bilevel/padm/padm_reformulation.hpp>
#include <bilevel/padm/padm_heuristic.hpp>
#include <bilevel/padm/padm_portfolio.hpp>
#include "bilevel/core/det_effort.hpp"

namespace highs::bilevel
{
  namespace core
  {
    using RelaxationMode = highs::bilevel::padm_heuristic::RelaxationMode;

    // Warm-basis dynamic refiner for the SD projected-cut expr bounds
    // (max C_i x over the HPR relaxation).  Handed to the separator via
    // HighsLp::HighsSdTemplate::refiner; the separator calls refineExprUb
    // only when the true bilinear SD gap at the LP point is violated but the
    // box-bound cut is still slack (see HighsSdProjectedCuts.cpp), ranked by
    // McCormick slack, under a per-call budget.  Solves run on the wrapper's
    // separation model -- presolve off, simplex_strategy=4 (primal) -- so
    // objective-only changes warm-start from the retained basis.  A
    // COMPLETED solve yields the exact (valid) bound; an iteration-capped or
    // unbounded solve yields nothing (a truncated PRIMAL iterate only bounds
    // max C_i x from BELOW, invalid as an upper bound) and the link is
    // marked done either way so a hopeless LP is never re-paid.  The raw
    // Highs* stays valid for the whole solve: the refiner lives on the
    // master model's template and dies with the enclosing KktReformulation
    // that owns the separation model.  Thread-safe (node separation may run
    // in MIP workers).
    class SdExprBoundRefiner final : public HighsLp::HighsSdBoundRefiner
    {
    public:
      SdExprBoundRefiner(Highs* sep_model, Highs* dual_model,
                            std::vector<std::vector<int>> expr_idx,
                            std::vector<std::vector<double>> expr_val,
                            std::vector<int> u_dual_idx,
                            std::vector<std::vector<int>> col_idx,
                            std::vector<std::vector<double>> col_val,
                            const presolve::HighsPostsolveStack::AffinePrimalMap*
                                primal_amap = nullptr,
                            const presolve::HighsPostsolveStack::AffinePrimalMap*
                                dual_amap = nullptr)
        : model_(sep_model),
          dual_model_(dual_model),
          primal_amap_(primal_amap),
          dual_amap_(dual_amap),
          idx_(std::move(expr_idx)),
          val_(std::move(expr_val)),
          u_idx_(std::move(u_dual_idx)),
          col_idx_(std::move(col_idx)),
          col_val_(std::move(col_val)),
          best_(idx_.size(), std::numeric_limits<double>::infinity()),
          done_(idx_.size(), 0),
          u_lb_(idx_.size(), -std::numeric_limits<double>::infinity()),
          u_done_(idx_.size(), 0),
          col_lo_(col_idx_.size(), -std::numeric_limits<double>::infinity()),
          col_hi_(col_idx_.size(), std::numeric_limits<double>::infinity()),
          col_done_(col_idx_.size(), 0),
          u_ub_(idx_.size(), std::numeric_limits<double>::infinity()),
          u_ub_done_(idx_.size(), 0),
          expr_lb_(idx_.size(), -std::numeric_limits<double>::infinity()),
          expr_lb_done_(idx_.size(), 0)
      {}

      // Relative safety margin applied to EVERY refined OBBT bound so it is a
      // RIGOROUS over/under-estimate despite FP / LP-solver noise. The SD
      // McCormick overestimator facets are built from these bounds and are
      // exactly tight at the true optimum on some instances; a razor-tight
      // exact OBBT optimum can then be invalidated by a ~1e-15 perturbation
      // (e.g. an -march FMA, or just a different LP tolerance), so the cut cuts
      // OFF the true optimum -> unsound (miblp_20_20_50 returned Optimal at
      // -245.53 vs the true -285.82). Margin 1e-9: ~1e6x above FP noise, and
      // <<feastol (1e-6/1e-7) so it never collides with the cut firing
      // thresholds. Loosen upper bounds up, lower bounds down; must be applied
      // at the SOURCE here since the bound feeds the cut RHS, propagate=true
      // OBBT facts, and the persisted node boxes.
      // Margin defaults to 1e-9; HBS_SD_MARGIN overrides (0 = disabled, i.e.
      // the pre-fix razor-tight behavior -- for A/B measurement of the margin's
      // effect on SD-sensitive families).
      static double sdRefineMargin() {
        static const double m = [] {
          const char* e = std::getenv("HBS_SD_MARGIN");
          return e ? std::atof(e) : 1e-9;
        }();
        return m;
      }
      static double sdUb(double v) {
        return v + sdRefineMargin() * (1.0 + std::fabs(v));
      }
      static double sdLb(double v) {
        return v - sdRefineMargin() * (1.0 + std::fabs(v));
      }

      double exprUb(HighsInt k) const override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= best_.size())
          return std::numeric_limits<double>::infinity();
        return best_[k];
      }

      bool exprUbDone(HighsInt k) const override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= done_.size()) return true;
        return done_[k] != 0;
      }

      double refineExprUb(HighsInt k) override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= best_.size())
          return std::numeric_limits<double>::infinity();
        if (done_[k] || stop_) return best_[k];
        done_[k] = 1;
        bool solved = false;
        const double v =
            solveDir(model_, idx_[k], val_[k], /*maximize=*/true, solved);
        if (solved) best_[k] = sdUb(v);
        return best_[k];
      }

      double exprLb(HighsInt k) const override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= expr_lb_.size())
          return -std::numeric_limits<double>::infinity();
        return expr_lb_[k];
      }

      bool exprLbDone(HighsInt k) const override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= expr_lb_done_.size()) return true;
        return expr_lb_done_[k] != 0;
      }

      double refineExprLb(HighsInt k) override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= expr_lb_.size())
          return -std::numeric_limits<double>::infinity();
        if (expr_lb_done_[k] || stop_) return expr_lb_[k];
        expr_lb_done_[k] = 1;
        bool solved = false;
        const double v =
            solveDir(model_, idx_[k], val_[k], /*maximize=*/false, solved);
        if (solved) expr_lb_[k] = sdLb(v);
        return expr_lb_[k];
      }

      double uUb(HighsInt k) const override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= u_ub_.size())
          return std::numeric_limits<double>::infinity();
        return u_ub_[k];
      }

      bool uUbDone(HighsInt k) const override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= u_ub_done_.size()) return true;
        return u_ub_done_[k] != 0;
      }

      double refineUUb(HighsInt k) override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= u_ub_.size() ||
            (std::size_t)k >= u_idx_.size() || !dual_model_)
          return std::numeric_limits<double>::infinity();
        if (u_ub_done_[k] || stop_) return u_ub_[k];
        u_ub_done_[k] = 1;
        bool solved = false;
        std::vector<int> one_idx{u_idx_[k]};
        std::vector<double> one_val{1.0};
        const double v =
            solveDir(dual_model_, one_idx, one_val, /*maximize=*/true,
                       solved);
        if (solved) u_ub_[k] = sdUb(v);
        return u_ub_[k];
      }

      double uLb(HighsInt k) const override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= u_lb_.size())
          return -std::numeric_limits<double>::infinity();
        return u_lb_[k];
      }

      bool uLbDone(HighsInt k) const override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= u_done_.size()) return true;
        return u_done_[k] != 0;
      }

      double refineULb(HighsInt k) override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= u_lb_.size() ||
            (std::size_t)k >= u_idx_.size() || !dual_model_)
          return -std::numeric_limits<double>::infinity();
        if (u_done_[k] || stop_) return u_lb_[k];
        u_done_[k] = 1;
        bool solved = false;
        std::vector<int> one_idx{u_idx_[k]};
        std::vector<double> one_val{1.0};
        const double v =
            solveDir(dual_model_, one_idx, one_val, /*maximize=*/false,
                       solved);
        if (solved) u_lb_[k] = sdLb(v);
        return u_lb_[k];
      }

      double colLo(HighsInt k) const override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= col_lo_.size())
          return -std::numeric_limits<double>::infinity();
        return col_lo_[k];
      }

      double colHi(HighsInt k) const override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= col_hi_.size())
          return std::numeric_limits<double>::infinity();
        return col_hi_[k];
      }

      bool colDone(HighsInt k) const override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= col_done_.size()) return true;
        return col_done_[k] != 0;
      }

      void refineCol(HighsInt k) override
      {
        std::lock_guard<std::mutex> guard(mu_);
        if (k < 0 || (std::size_t)k >= col_done_.size() || !dual_model_)
          return;
        if (col_done_[k] || stop_) return;
        col_done_[k] = 1;
        bool solved = false;
        double v = solveDir(dual_model_, col_idx_[k], col_val_[k],
                              /*maximize=*/false, solved);
        if (solved) col_lo_[k] = sdLb(v);
        v = solveDir(dual_model_, col_idx_[k], col_val_[k],
                       /*maximize=*/true, solved);
        if (solved) col_hi_[k] = sdUb(v);
      }

      double refineULbLocal(HighsInt k, const std::vector<double>& lam_lo,
                            const std::vector<double>& lam_hi) override
      {
        std::lock_guard<std::mutex> guard(mu_);
        const double ninf = -std::numeric_limits<double>::infinity();
        const double pinf = std::numeric_limits<double>::infinity();
        if (k < 0 || (std::size_t)k >= u_idx_.size() || !dual_model_ || stop_)
          return ninf;
        // Presolved dual model: the ORIGINAL lambda column u_idx_[i] maps to an
        // affine image lambda_i = const_i + sum_k coef_ik z_k over the reduced
        // columns.  Impose each node box as a REDUCED-COLUMN bound whenever the
        // image is a single column (the common case: a surviving lambda is
        // z_k itself, or coef*z_k+const from a scale/substitution):
        //   lam_lo <= coef*z_k + const <= lam_hi
        //     -> z_k in [(lam_lo-const)/coef, (lam_hi-const)/coef]  (flip if coef<0)
        // intersected with z_k's static bounds (already in the reduced model)
        // and with any other box that maps onto the same z_k.  A fixed image
        // (no columns) is a feasibility check; a multi-column image (presolve
        // folded lambda_i into a combination) or a poisoned column can't be a
        // single column bound -> skip that box (conservative, sound: the local
        // uLb is just looser).  The objective (min lambda_k) is remapped by
        // solveDir.  Bounds are restored via a scope guard (must run even on
        // throw -- the dual model is shared with the global corner LPs).
        if (dual_amap_)
          {
            const HighsInt n = dual_model_->getNumCol();
            if (saved_dual_lo_.empty())
              {
                const HighsLp& dlp = dual_model_->getLp();
                saved_dual_lo_ = dlp.col_lower_;
                saved_dual_up_ = dlp.col_upper_;
              }
            // Accumulate the tightest imposed [lo,up] per reduced column, then
            // apply once (so several lambdas mapping onto the same z_k, or a
            // lambda plus its static bound, intersect rather than overwrite).
            std::map<HighsInt, std::pair<double, double>> box;
            bool infeasible_box = false;
            for (std::size_t i = 0; i < u_idx_.size() && !infeasible_box; ++i)
              {
                double lo = (i < lam_lo.size()) ? lam_lo[i] : ninf;
                double up = (i < lam_hi.size()) ? lam_hi[i] : pinf;
                if (lo <= ninf && up >= pinf) continue;  // no node box
                auto it = dual_amap_->expr.find(u_idx_[i]);
                if (it == dual_amap_->expr.end() || it->second.poisoned)
                  continue;                              // no affine image -> skip
                const double c = it->second.constant;
                if (it->second.lin.empty())
                  {
                    if (c < lo - 1e-9 || c > up + 1e-9) infeasible_box = true;
                    continue;                            // fixed: feasibility only
                  }
                if (it->second.lin.size() != 1)
                  {
                    // multi-column affine image -> not a single reduced-column
                    // bound.  Skip this node box (looser local uLb, still
                    // sound).  Warn once so a high skip rate is visible.
                    if (!warned_local_multicol_)
                      {
                        warned_local_multicol_ = true;
                        std::fprintf(stderr,
                                     "[warn] refineULbLocal: a presolve-"
                                     "substituted lambda maps to a %zu-column "
                                     "affine image; skipping its node-local box "
                                     "(looser bound, sound). Further such skips "
                                     "suppressed.\n",
                                     it->second.lin.size());
                      }
                    continue;
                  }
                const HighsInt zk = it->second.lin[0].first;
                const double coef = it->second.lin[0].second;
                if (coef == 0.0 || zk < 0 || zk >= n) continue;
                // lambda_i = coef*z_k + c, box lo <= lambda_i <= up.  The two
                // z-values where lambda_i hits its bounds bound the z_k box;
                // take min/max so it is correct for either sign of coef AND for
                // one-sided-infinite boxes (IEEE gives the sign-correct inf, and
                // c is finite so there is no inf-inf).  A prior swap-of-sentinels
                // mishandled the coef<0 one-sided-infinite case (inverted box).
                const double za = (lo - c) / coef;
                const double zb = (up - c) / coef;
                double zlo = std::min(za, zb);
                double zup = std::max(za, zb);
                auto& b = box.emplace(zk, std::make_pair(saved_dual_lo_[zk],
                                                         saved_dual_up_[zk]))
                              .first->second;
                if (zlo > b.first) b.first = zlo;
                if (zup < b.second) b.second = zup;
              }
            struct RestoreBox {
              SdExprBoundRefiner* r;
              std::map<HighsInt, std::pair<double, double>>* box;
              ~RestoreBox() {
                for (const auto& e : *box)
                  r->dual_model_->changeColBounds(e.first,
                                                  r->saved_dual_lo_[e.first],
                                                  r->saved_dual_up_[e.first]);
              }
            } restore_box{this, &box};
            if (infeasible_box) return ninf;
            for (const auto& e : box)
              dual_model_->changeColBounds(e.first, e.second.first,
                                           e.second.second);
            bool solved = false;
            std::vector<int> one_idx{u_idx_[k]};
            std::vector<double> one_val{1.0};
            const double v =
                solveDir(dual_model_, one_idx, one_val, /*maximize=*/false,
                           solved);
            return solved ? sdLb(v) : ninf;
          }
        const HighsInt n = dual_model_->getNumCol();
        // Snapshot the STATIC dual-model bounds once; every local call
        // imposes-and-restores against this snapshot, so local boxes can
        // never leak into the global refine LPs.
        if (saved_dual_lo_.empty())
          {
            const HighsLp& dlp = dual_model_->getLp();
            saved_dual_lo_ = dlp.col_lower_;
            saved_dual_up_ = dlp.col_upper_;
          }
        // Restore MUST run even if the solve throws (std::async can throw
        // system_error, .get() rethrows anything Highs::run throws): the
        // dual model is shared with the GLOBAL corner LPs, and node boxes
        // left imposed would silently turn their persisted -- and
        // OBBT-pushed -- results into subtree-only bounds.  Scope guard,
        // not a post-solve loop.
        struct RestoreBounds {
          SdExprBoundRefiner* r;
          HighsInt n;
          ~RestoreBounds() {
            for (std::size_t i = 0; i < r->u_idx_.size(); ++i) {
              const int c = r->u_idx_[i];
              if (c < 0 || c >= n) continue;
              r->dual_model_->changeColBounds(c, r->saved_dual_lo_[c],
                                              r->saved_dual_up_[c]);
            }
          }
        } restore{this, n};
        for (std::size_t i = 0; i < u_idx_.size(); ++i)
          {
            const int c = u_idx_[i];
            if (c < 0 || c >= n) continue;
            double lo = saved_dual_lo_[c];
            double up = saved_dual_up_[c];
            if (i < lam_lo.size() && lam_lo[i] > lo) lo = lam_lo[i];
            if (i < lam_hi.size() && lam_hi[i] < up) up = lam_hi[i];
            dual_model_->changeColBounds(c, lo, up);
          }
        bool solved = false;
        std::vector<int> one_idx{u_idx_[k]};
        std::vector<double> one_val{1.0};
        const double v =
            solveDir(dual_model_, one_idx, one_val, /*maximize=*/false,
                       solved);
        // An infeasible boxed dual block means the subtree has no
        // KKT-feasible point at all; returning ninf (no information) is
        // simply conservative.
        return solved ? sdLb(v) : ninf;
      }

      // Background prefetch: queue link k's remaining bound LPs for the
      // worker thread (lazily started), so a LATER separation call finds
      // the bounds ready in the persistence arrays instead of paying them
      // synchronously.  Duplicate and done requests are cheap no-ops; the
      // queue is capped as a backstop.
      void requestAsync(int kind, HighsInt k) override
      {
        // Fully-done links are pure queue churn (the worker would no-op
        // through the done checks); measured 66k such re-enqueues on a
        // 42-instance sweep.  The done flags live under mu_, which is held
        // across whole bound-LP solves -- an enqueue must NEVER block behind
        // one, so probe with try_lock and skip the optimization (not the
        // enqueue) when mu_ is busy; the worker no-ops on done items anyway.
        {
          std::unique_lock<std::mutex> mlock(mu_, std::try_to_lock);
          if (mlock.owns_lock())
            {
              const auto flag = [](const std::vector<char>& v, HighsInt i) {
                return i < 0 || (std::size_t)i >= v.size() || v[i] != 0;
              };
              const bool done =
                  kind == 0 ? (flag(done_, k) && flag(u_done_, k) &&
                               flag(u_ub_done_, k) && flag(expr_lb_done_, k))
                            : flag(col_done_, k);
              if (done) return;
            }
        }
        std::lock_guard<std::mutex> qguard(qmu_);
        if (stop_ || queue_.size() >= 512) return;
        const auto item = std::make_pair(kind, k);
        if (!queued_.insert(item).second) return;
        queue_.push_back(item);
        if (!worker_.joinable())
          worker_ = std::thread([this] { workerLoop(); });
        qcv_.notify_one();
      }

      // Stop the worker and join.  Idempotent.  Called by the destructor
      // AND by the owning KktReformulation's destructor: the bound LPs run
      // on the owner's side models, so a template shared_ptr copy that
      // outlives the owner must never leave the worker solving on dangling
      // Highs instances.
      void shutdown()
      {
        {
          std::lock_guard<std::mutex> qguard(qmu_);
          if (stop_) return;
          stop_ = true;
        }
        qcv_.notify_all();
        if (worker_.joinable()) worker_.join();
        // Barrier: a synchronous refine* call through a surviving template
        // copy may still hold mu_ and be solving on the owner's models.
        // Taking mu_ once here guarantees it has finished before the owner
        // (and its models) go away; later calls see stop_ and return their
        // cached values without touching model_/dual_model_.
        { std::lock_guard<std::mutex> guard(mu_); }
        if (std::getenv("HIGHS_SD_PROJ_STATS") && bg_items_)
          std::fprintf(stderr, "[sd-refine-bg] background items %ld\n",
                       bg_items_);
      }

      ~SdExprBoundRefiner() override { shutdown(); }

    private:
      void workerLoop()
      {
        for (;;)
          {
            std::pair<int, HighsInt> item;
            {
              std::unique_lock<std::mutex> qlock(qmu_);
              qcv_.wait(qlock, [this] { return stop_ || !queue_.empty(); });
              if (stop_) return;
              item = queue_.front();
              queue_.pop_front();
              queued_.erase(item);
            }
            // Public methods take mu_ and skip done corners; each solve
            // runs std::async on a fresh thread (engine-thread house rule
            // holds trivially here, but the wrap costs nothing).
            if (item.first == 0)
              {
                refineExprUb(item.second);
                refineULb(item.second);
                refineUUb(item.second);
                refineExprLb(item.second);
              }
            else
              {
                refineCol(item.second);
              }
            ++bg_items_;
          }
      }

      // One budgeted warm-primal solve on `m` (caller holds the mutex).
      // Only a COMPLETED solve is accepted (a truncated primal iterate
      // bounds from the wrong side); capped/unbounded yields solved=false.
      double solveDir(Highs* m, const std::vector<int>& idx,
                        const std::vector<double>& val, bool maximize,
                        bool& solved)
      {
        solved = false;
        static const int iter_cap = [] {
          const char* p = std::getenv("HIGHS_SD_REFINE_ITERS");
          return p ? std::atoi(p) : 2000;
        }();
        const HighsInt n = m->getNumCol();
        if (n <= 0) return 0.0;
        // Presolve-once: `m` may hold a REDUCED LP, so push the original-space
        // direction (idx,val) onto its reduced columns via the affine map that
        // matches this model (primal for model_, dual for dual_model_).  A
        // poisoned support column has no affine image -> return unsolved (0.0,
        // solved stays false), so the caller keeps its prior bound (sound).
        // obj_const carries the composed constant, added back to the optimum.
        const presolve::HighsPostsolveStack::AffinePrimalMap* amap =
            (m == model_) ? primal_amap_
          : (m == dual_model_) ? dual_amap_
                               : nullptr;
        double obj_const = 0.0;
        std::vector<double> c((std::size_t)n, 0.0);
        if (amap)
          {
            for (std::size_t t = 0; t < idx.size(); ++t)
              {
                auto it = amap->expr.find(idx[t]);
                if (it == amap->expr.end() || it->second.poisoned) return 0.0;
                obj_const += val[t] * it->second.constant;
                for (const auto& lt : it->second.lin)
                  if (lt.first >= 0 && lt.first < n)
                    c[lt.first] += val[t] * lt.second;
              }
          }
        else
          {
            // accumulate (like the amap branch above) so a duplicate index in
            // the direction sums instead of silently overwriting
            for (std::size_t t = 0; t < idx.size(); ++t)
              if (idx[t] >= 0 && idx[t] < n) c[idx[t]] += val[t];
          }
        m->changeColsCost(0, n - 1, c.data());
        m->changeObjectiveSense(maximize ? ObjSense::kMaximize
                                         : ObjSense::kMinimize);
        m->setOptionValue("output_flag", false);
        m->setOptionValue("simplex_iteration_limit", iter_cap);
        // Experiment (HIGHS_SD_REFINE_STRATEGY): override the simplex strategy
        // for these OBBT re-solves. Models are built primal (strategy 4,
        // warm-starts across the cost swap); dual (1) is worth an A/B since it
        // maintains a valid OUTER bound at every iterate (see notes on early
        // stop). Unset -> leave the model's configured strategy.
        static const int strat = [] {
          const char* p = std::getenv("HIGHS_SD_REFINE_STRATEGY");
          return p ? std::atoi(p) : -1;
        }();
        if (strat >= 0) m->setOptionValue("simplex_strategy", strat);
        // Per-LP diagnostic (HIGHS_SD_REFINE_DIAG=1): dims, simplex iters and
        // wall per solve -- to see whether these OBBT re-solves warm-start.
        static const bool diag = std::getenv("HIGHS_SD_REFINE_DIAG") != nullptr;
        const double t0 = diag ? m->getRunTime() : 0.0;
        const long it0 =
            diag ? (long)m->getInfo().simplex_iteration_count : 0;
        // fresh thread, as in refineExprUb (engine-thread house rule)
        std::async(std::launch::async, [m] { m->run(); }).get();
        const HighsModelStatus st = m->getModelStatus();
        m->setOptionValue("simplex_iteration_limit", kHighsIInf);
        if (diag)
          std::fprintf(stderr,
                       "[sd-lp] %s cols=%d rows=%d iters=%ld wall=%.4f st=%d\n",
                       maximize ? "max" : "min", (int)n, (int)m->getNumRow(),
                       (long)m->getInfo().simplex_iteration_count - it0,
                       m->getRunTime() - t0, (int)st);
        if (st != HighsModelStatus::kOptimal) return 0.0;
        solved = true;
        return m->getInfo().objective_function_value + obj_const;
      }

      Highs* model_;
      Highs* dual_model_;
      // Presolve-once affine maps (nullptr unless the corresponding sep model
      // was presolved).  solveDir pushes each ORIGINAL-space direction onto the
      // reduced columns of `m` via the map that matches `m`.
      const presolve::HighsPostsolveStack::AffinePrimalMap* primal_amap_;
      const presolve::HighsPostsolveStack::AffinePrimalMap* dual_amap_;
      // One-shot latch: warn the first time refineULbLocal skips a node box
      // because a presolve-substituted lambda maps to a multi-column affine
      // image (can't be a single reduced-column bound).  Guarded by mu_.
      bool warned_local_multicol_ = false;
      std::vector<std::vector<int>> idx_;
      std::vector<std::vector<double>> val_;
      std::vector<int> u_idx_;
      std::vector<std::vector<int>> col_idx_;
      std::vector<std::vector<double>> col_val_;
      std::vector<double> best_;
      std::vector<char> done_;
      std::vector<double> u_lb_;
      std::vector<char> u_done_;
      std::vector<double> col_lo_;
      std::vector<double> col_hi_;
      std::vector<char> col_done_;
      std::vector<double> u_ub_;
      std::vector<char> u_ub_done_;
      std::vector<double> expr_lb_;
      std::vector<char> expr_lb_done_;
      // static dual-model bound snapshot for refineULbLocal impose/restore
      std::vector<double> saved_dual_lo_;
      std::vector<double> saved_dual_up_;
      mutable std::mutex mu_;
      // background prefetch state (guarded by qmu_, NOT mu_: enqueue must
      // never block behind a running bound LP)
      std::mutex qmu_;
      std::condition_variable qcv_;
      std::deque<std::pair<int, HighsInt>> queue_;
      std::set<std::pair<int, HighsInt>> queued_;
      std::thread worker_;
      // atomic: written in shutdown() under qmu_, but also read by the
      // synchronous refine* paths under mu_ as their liveness guard
      std::atomic<bool> stop_{false};
      long bg_items_ = 0;
    };

    class KktReformulation
    {
    public:
      using Self = KktReformulation;

      using Real            = double;
      using IntValue        = int;
      using Dimension       = int;
      using Count           = int;
      using Index           = int;
      using SolverOptions  = highs::bilevel::util::HGSOptions;

      using RealVector     = std::vector<double>;
      using IndexVector    = std::vector<int>;
      using CountVector    = std::vector<int>;
      using CharVector     = std::vector<char>;
      using StringVector   = std::vector<std::string>;

      using SparseMatrix   = highs::bilevel::util::SparseMatrix<Real, Dimension, Count>;
      using SparseVector   = highs::bilevel::util::SparseVector<Real, Dimension, Count>;
      using VariableVector = highs::bilevel::util::VariableVector<Real, Dimension, Count>;

      using InstanceLoader      = highs::bilevel::util::InstanceLoader;
      using InstanceData        = highs::bilevel::util::InstanceData<Real, Dimension, Count>;
      using ModelBuilder        = highs::bilevel::util::ModelBuilder;
      using ModelSanityChecker = highs::bilevel::util::ModelSanityChecker;
      using SolutionHandler     = highs::bilevel::util::SolutionHandler;
      using SolutionChecker     = highs::bilevel::util::SolutionChecker;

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
        , first_aux_var_idx_(0)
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

      // Derive closed-form lambda upper bounds and commit the ones that
      // strictly tighten what the column already carries. See
      // lambda_bound_derivation.hpp for the argument and for why each guard is
      // load-bearing (inter-fire, assignment-interdiction and
      // generalized-interdiction each violate exactly one and are correctly
      // declined).
      // Tightest certified upper bound on lambda_r, or -1 when NO source
      // certifies one (see the two-source note on the accessor below -- this
      // is no longer the closed form alone, and -1 no longer means "the
      // closed-form rule declined this row").
      // Where this is >= 0 the lambda-OBBT LP (max lambda_r over the
      // dual-feasibility relaxation) is REDUNDANT: measured across every
      // family where the rule fires -- multidimensional-knapsack 100/100,
      // knapsack-interdiction kp 100/100, inter-kp 10/10, cclw 35/35,
      // inter-fire 3/3 -- that LP comes back UNBOUNDED on the raw polytope, so
      // it can never be tighter. Once the derived bound is committed to model_
      // and mirrored into sep_dual_model_ the same LP would merely rediscover
      // the number we already hold, at one full solve per row. So the call
      // sites take this value and skip. Per-row, never per-family: OBBT still
      // runs wherever the rule declined, where it may well be tighter.
      // Two sources, and BOTH are needed -- neither dominates the other.
      //
      // * The oracle knows every certified mechanism, including a structural
      //   provider that registers late (enable_sd_exact_mode runs AFTER
      //   derive_and_apply_lambda_bounds). It does NOT know what the model
      //   already proves by other means.
      // * The live column ub is the EFFECTIVE bound: the accumulated min of
      //   every mechanism that COMMITTED, so where ll_presolve's dual-side
      //   zeroing or the FBBT commit was stronger (a dead row pins the ub to
      //   0) it holds that smaller value. It does not reflect a source that
      //   registered without committing -- which is exactly the window where
      //   a certified provider is followed by `!spec.ok`.
      //
      // The -1 sentinel must stay tied to the ORACLE, not to the column: a
      // row no source certifies carries ub = +inf, and returning that would
      // make callers skip their OBBT LP and take a vacuous McCormick box
      // instead of computing a real bound.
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
      // whether the closed form is MANDATORY on this instance (see
      // lambda_bound_oracle.hpp: sd_exact McCormicks lambda*x with M as the
      // big-M coefficient and leaves compl_pairs_ empty, so a looser M is
      // strictly worse there and the discretionary flag must not suppress it).
      //
      // Deliberately stops one gate SHORT of enable_sd_exact_mode(): it does
      // not run build_sd_row_spec(). Erring towards "mandatory" only ever
      // applies a valid bound the model would have taken anyway at
      // HBS_LAMBDA_DERIVED's default, and skipping the spec build keeps this
      // predicate free of the completeness scan.
      //
      // ONLY CALLED WHEN THE FLAG IS OFF, but NOT for the reason you might
      // assume. consensus() memoizes a scan of model_, so calling it earlier
      // looks like it would move the snapshot the fingerprint is taken from
      // -- it does not: gated_network::detect() reads only PRIMAL column
      // bounds (leader/node/gate columns), while derive_and_apply_lambda_
      // bounds() writes only DUAL columns (first_dual_var_idx_ + r). The
      // fingerprint is invariant to the derivation either way.
      //
      // The gate is kept because it is cheap and avoids perturbing a memoized
      // scan for no benefit on the default path. consensus()'s real first
      // site is enable_sd_exact_mode().
      bool
      sd_exact_gates_pass()
      {
        const char* e = std::getenv("HBS_SD_EXACT");
        if (e && std::atoi(e) == 0) return false;
        if (!leader_binarization_certified()) return false;
        if (!data_.zero_sum_interdiction_certificate().ok) return false;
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
        if (const char* e = std::getenv("HBS_LAMBDA_DERIVED"))
          if (std::atoi(e) == 0 && !sd_exact_gates_pass()) return;
        auto closed_form =
            std::make_shared<core::ClosedFormLambdaProvider>(data_);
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
        if (res.derived > 0 || applied > 0)
          std::cout << "[lambda-derived] coupled rows " << res.coupled_rows
                    << ", singleton " << res.singleton_rows
                    << ", derived " << res.derived
                    << ", tightened " << (int) applied
                    << (applied > 0 ? " (smallest bound " + std::to_string(tightest) + ")" : "")
                    << "\n";
      }

      // ---------------------------------------------------------------------
      // HBS_SD_EXACT (default on, strict certificate gate): add the exact
      // strong-duality row directly to the existing KKT model instead of
      // running a separate dual-only reference model -- see
      // check/bilevel/TestSdBound.cpp for the strong-duality/McCormick
      // validity check this relies on. Requires, in order:
      //   - leader_binarization_certified(): the structural fingerprint
      //     matched and the leader's own cardinality budget Phi <= n
      //     (vertex-certifying for the budget polytope), i.e. the STRUCTURE
      //     proves the linking vars are implied binary. Declared types in
      //     data_ are deliberately NOT consulted: under -r lp-lp only
      //     model_ is relaxed while data_ keeps the source declarations, so
      //     they say nothing about the relaxation actually solved -- and a
      //     genuinely continuous source instance can still be implied
      //     binary. Structure is the only sound certificate.
      //   - data_.zero_sum_interdiction_certificate().ok: the leader's own
      //     objective genuinely correlates with minimizing the follower's
      //     value (independent of the structural fingerprint, which says
      //     nothing about the leader's objective) -- dropping
      //     complementarity is only sound when this holds too. Every
      //     instance tested this session happens to satisfy both, which is
      //     why this gap didn't surface empirically; still real for the
      //     general case.
      // ---------------------------------------------------------------------
      void
      enable_sd_exact_mode()
      {
        // DEFAULT ON: fire whenever the certificate chain below permits it.
        // HBS_SD_EXACT=0 disables. The gates are unchanged -- an instance that
        // does not certify is untouched, so this flip only affects instances
        // where the row is provably valid.
        const char* e = std::getenv("HBS_SD_EXACT");
        if (e && std::atoi(e) == 0) return;
        if (!leader_binarization_certified()) return;
        if (!data_.zero_sum_interdiction_certificate().ok) return;
        // HBS_SD_CAPBOUND=<Z>: build the STATIC McCormick rows with the
        // capacity bound at a supplied incumbent objective Z instead of the
        // reachability bound (see dual_bound_provider.hpp for the
        // derivation and for why this is OPTIMALITY-valid, not globally
        // valid). Z MUST be a genuine upper bound on the optimum -- an
        // undershoot silently removes it. Unset (the default) keeps the
        // globally-valid reachability bound, so this changes no existing run.
        //
        // EXPERIMENT KNOB ONLY -- this is not how the feature is meant to
        // be used. No incumbent exists at BUILD time, and rather than stand
        // up a second heuristic here just to invent one, the tightening is
        // done by HighsSdCapBoundCuts during the search: it reads
        // mipdata.upper_bound, which is exactly the incumbent the EXISTING
        // heuristic stack (PADM, greedy, rounding, FJ) already produces, and
        // re-emits a stronger row on every improvement. Measured: that lazy
        // path alone closes 23 of 24 rndgraph-50/80 stems at 60s, versus
        // 21 for this eager knob fed a hand-supplied Z.
        double capbound_Z = -1.0;
        if (const char* z = std::getenv("HBS_SD_CAPBOUND"))
          capbound_Z = std::atof(z);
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
        const char* e = std::getenv("HBS_SD_CAPBOUND_LAZY");
        if (e && std::atoi(e) == 0) return;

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
      // unit-coefficient cardinality rows with integral rhs (nested
      // budgets included), totally unimodular, hence integral vertices.
      // Beyond the gated-network fingerprint this checks every leg of
      // that claim: coverage, exact [0,1] boxes, the laminar/unit/
      // integral-rhs shape of every UL row touching a linking var, and
      // Phi integral with Phi <= n (the linear-leader-objective leg lives
      // in zero_sum_interdiction_certificate(), which refuses quadratic
      // objective blocks). Each guard has a concrete counterexample (adversarial
      // review, 2026-08-04, see check/bilevel/TestSdCertRefusal.cpp): a
      // second UL row `sum y <= 0.5`, a fractional Phi = 0.5, and a
      // linking box [0.4, 1] each let the old check fire and produce a
      // wrong proven-"Optimal" or a false "Infeasible" on the default
      // path.
      //
      // PURELY STRUCTURAL, by design. The declared variable types in data_
      // are never consulted: -r lp-lp relaxes integrality only in model_
      // (relax_all_vars()), leaving data_'s declarations as whatever the
      // source file said -- meaningless for the relaxation actually solved
      // -- and an instance whose linking vars are declared continuous can
      // still be implied binary. Structure is the only sound way to
      // certify implied binariness.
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
        // linking vars, not just the one budget row: any touching row can
        // cut the box+cardinality polytope and make every attainable
        // vertex fractional (a second `sum y <= 0.5` beside `sum y <= 1`
        // does exactly that -- binarizing then cuts off the true optimum
        // while still reporting "Optimal"). But refusing on the mere
        // EXISTENCE of further rows would be too blunt: nested integer
        // budgets (`sum y <= 1` and `sum y <= 2`, or a global budget plus
        // per-region budgets) keep every vertex integral. The sufficient
        // class certified here is totally unimodular by the standard
        // laminar-family argument, so with integral rhs the polytope's
        // vertices are integral: every UL row touching a linking var must
        //   * carry ONLY linking vars (a row mixing linking with
        //     pure-leader or follower columns couples y to coordinates
        //     whose vertex values need not be integral in y),
        //   * have unit-magnitude, uniform-sign coefficients,
        //   * have an integral rhs (this is what `sum y <= 0.5` fails),
        // and the row supports must form a LAMINAR family (pairwise
        // nested or disjoint). Overlapping non-nested supports may still
        // be TU (interval matrices), but laminar is the class we can
        // certify cheaply -- refusing there is conservative, never wrong.
        //
        // Coefficient and rhs checks are EXACT (==), not eps-tolerant, on
        // purpose. data_.A/data_.a come straight from the MPS parse and
        // no presolve rewrites them, so genuine unit rows compare exactly;
        // an eps window would instead admit rows perturbed by up to
        // nnz*eps in aggregate, and once that outgrows HiGHS's MIP
        // feasibility tolerance (1e-6 -- reachable around 1000 nonzeros
        // at a 1e-9 eps) a binding budget row silently loses one
        // interdiction unit while still reporting "Optimal". Refusing the
        // perturbed row costs only the sd-exact speedup. (The [0,1] box
        // check above keeps its eps: an integer-typed column's bounds are
        // rounded at the MIP feasibility tolerance, which absorbs a 1e-9
        // perturbation instead of accumulating it.)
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

        // Phi guards: Phi is the LEADER's own cardinality budget
        // (sum y <= Phi, a UL row), found via find_leader_budget_row --
        // NOT Consensus::budget, which is floor(gate budget rhs), i.e.
        // the FOLLOWER's own resource budget (Lambda). These are
        // unrelated quantities that happen to look similar; using the
        // wrong one here was a latent bug (masked in every tested
        // instance because Lambda is always small relative to
        // num_linking_variables, so the guard trivially passed either
        // way). Phi must be INTEGRAL ({0<=y<=1, sum y <= 0.5} has
        // vertices like (0.5,0,0)) and Phi <= n (vertex-certifying for
        // the budget polytope).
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
      // HBS_SD_EXACT (default on, strict certificate gate): add the exact
      // strong-duality row directly to the existing KKT model -- brief
      // Stage A, implemented as an actual persistent row (not fed into the
      // lazy separator, unlike HBS_SD_CUT). The model already has the
      // primal leader/follower columns (HPR) and the dual columns
      // (dual_lower_level) from build_model(); this adds only:
      //   - one column u_r >= 0 per McCormick-linked row,
      //   - one McCormick row  u_r - h_r + M_r*x_r >= 0  per such row (h_r,
      //     x_r are the ALREADY-EXISTING dual/leader columns -- no
      //     duplicates),
      //   - a column-bound h_r <= M_r (load-bearing: without it the
      //     McCormick row is vacuous, see brief pitfalls),
      //   - ONE linking row tying the primal witness a to the dual side:
      //       sum_v w_v*a_v  >=  [budget_row term] + sum_r (direct_coeff_r*h_r
      //                          + u_r) + sum_k ub_k*lambda_ub_k
      //                          - sum_k lb_k*lambda_lb_k
      //
      // Validity: at binary x_r, u_r = max(0, h_r - M_r*x_r) equals the true
      // bilinear term h_r*(1-x_r) EXACTLY for any dual-feasible h_r <= M_r
      // (not just the optimal one) -- brief Section 0. The leader objective
      // (unchanged by this method) is proportional to sum w_v*a_v at the
      // true follower optimum (zero-sum certificate); the row provides the
      // floor that keeps the LP relaxation from reporting an artificially
      // small sum, which is the "~HPR, nearly vacuous" weakness this whole
      // effort targets. Never adds a McCormick term for a row the provider
      // left uncertified: an invalid M would cut off bilevel-feasible
      // points silently (brief: "never prune with an uncertified M").
      //
      // Row direction/signs were verified empirically by random binary-x
      // sampling against the brute-force/strong-duality tests -- see
      // check/bilevel/TestSdBound.cpp and TestSdBruteForce.cpp.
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
        // maximizes that weighted sum). Every gated-network instance tested
        // this session happens to have w_v = 1 uniformly, which is why a
        // hardcoded 1 was never caught empirically before this weight was
        // threaded through explicitly.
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
        // stationarity "for free" through an untaxed slack (e.g. a_v's own
        // redundant explicit upper bound, separate from its linking row),
        // which would make the floor too weak to certify anything --
        // verified empirically this session (see check/bilevel/TestSdBound.cpp).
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
        // row is ever materialized.  On supportcase19_0_100 that is 714,549
        // columns AND 714,549 rows less than the historic slack encoding
        // (removed once bound pairs reached parity: restarts and cone-cut
        // globalization sound, nonbasic members served by synthetic unit
        // tableau rows).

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
        // Which pairs actually reached hgs_add_compl_pair -- the derived
        // dual-dual pass below requires BOTH of a variable's primal pairs to
        // be registered (a skipped primal pair means that side's
        // complementarity is trivially resolved, and the derived pair is
        // then vacuous or implied by the surviving single pair).
        std::vector<char> registered(compl_pairs_.size(), 0);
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
            registered[k] = 1;
          }
        for (const auto& p : compl_row_pairs_)
          if (::highs::bilevel::util::hgs_ub(model_, p.second) > eps_fixed)
            ::highs::bilevel::util::hgs_add_compl_row_pair(model_, p.first, p.second);

        // Diagnostic breakdown, gated behind an env var.
        if (std::getenv("HBS_COMPL_BREAKDOWN"))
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
        // NOTE: nothing forces presolve or restarts off any more. Every piece
        // of side-data this wrapper publishes onto the model is pushed
        // through the postsolve map at every presolve round, so all of it
        // stays valid under presolve AND restarts:
        //   sd_capbound  -> HighsMipSolverData::remapCapBoundLinks()
        //   bilevel_.product -> ...::remapProductTriples()
        //   bilevel_.sd_template -> ...::remapSdTemplate() (mapped column-list), or
        //                   maintained inside presolve itself (row-carried)
        // and each consumer refuses outright on a published_num_col mismatch
        // rather than range-checking a raw index. Any NEW publisher must
        // arrive with its own remap and stamp; see
        // highs/bilevel/docs/presolve_raw_index_contract.md.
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
            // Nothing is re-asserted after this hook any more. It used to
            // force presolve/restarts back off, because the modes that
            // published raw indices would otherwise have read unrelated
            // columns and emitted plausible-looking but wrong rows -- a
            // silent wrong-answer path, not a crash -- and HBS_HIGHS_OPTS
            // could re-enable them. Every publisher is remapped now, so the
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

      // Accessors for debugging
      const std::vector<ComplPair>& compl_pairs() const { return compl_pairs_; }
      Dimension num_vars() const { return ::highs::bilevel::util::hgs_num_vars(model_); }

      RealVector
      mip_solution() const
      {
        RealVector sol(::highs::bilevel::util::hgs_num_vars(model_));
        for (Index i = 0; i < ::highs::bilevel::util::hgs_num_vars(model_); ++i)
          sol[i] = ::highs::bilevel::util::hgs_x(model_, i);
        return sol;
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
        if (const char* g = std::getenv("HBS_GREEDY"))
          if (std::atoi(g) == 0)
            greedy_enabled_ = false;

        // LP-point rounding (side-fix + polish), the cheapest peer: one
        // warm LP per root point.  HBS_ROUND=0 opts out; HBS_ROUND_NODES=0
        // keeps the root run but disables the node re-fires.
        rounding_enabled_ = true;
        if (const char* r = std::getenv("HBS_ROUND"))
          rounding_enabled_ = std::atoi(r) != 0;
        // Node re-fires now default OFF -- see the FJ/node-heuristic note
        // below.  HBS_ROUND_NODES=1 restores them.
        round_nodes_enabled_ = false;
        if (const char* rn = std::getenv("HBS_ROUND_NODES"))
          round_nodes_enabled_ = rounding_enabled_ && std::atoi(rn) != 0;

        // Pair-aware Feasibility Jump, seeded from the best root candidate
        // (needs the rounding polisher).
        //
        // DEFAULT FLIPPED TO OFF (2026-07-30).  Measured with the
        // complementarity-propagation fix in place, -j 1, -r lp-lp -R -I:
        //
        //   instance             default   FJ+rnd-nodes off
        //   interKP-400-100-4-1   20.48s    16.49s  (-19%, same 18022 nodes)
        //   2AP05-1               13.25s     9.25s  (-30%, same optimum)
        //   tree-50_1-5-5_007     primal 31  primal 28  (BETTER incumbent)
        //
        // FJ was dry or negative on every one of 11 instances tried, spanning
        // interKP/interdiction/tree/rndgraph/general20/2AP05 -- including
        // tree-50, where paying for FJ cost enough throughput to end on a
        // WORSE incumbent, and including interdiction55-10, the instance the
        // header rationale cites as FJ's win case (now solved in 0.6s with a
        // bit-identical tree either way, i.e. that justification is stale).
        //
        // Kept in the build and one flag away (HBS_FJ=1) rather than removed:
        // the evidence is single-instance-per-family at -j 1, and FJ also runs
        // as a parallel bus lane at -j >= 2, a regime this study did not
        // cover.  Re-enable + re-measure before trusting it again.
        fj_enabled_ = false;
        if (const char* f = std::getenv("HBS_FJ"))
          fj_enabled_ = rounding_enabled_ && std::atoi(f) != 0;
        // What fj_enabled_=false actually suppresses depends on the thread
        // count, so say so rather than naming a heuristic that may not have
        // been running anyway: root FJ is independently gated on
        // padm_opts_.threads >= 2 (see the "Root FJ is DISABLED at j == 1"
        // branch further down), so at -j 1 the only thing this flag turns off
        // is the node-level FJ burst -- and HBS_FJ=1 will NOT bring root FJ
        // back at -j 1.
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
        fj_nodes_enabled_ = fj_enabled_;
        if (const char* fn = std::getenv("HBS_FJ_NODE"))
          fj_nodes_enabled_ = fj_enabled_ && std::atoi(fn) != 0;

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
            greedy_.reset(new GreedyHeuristic(model_, data_));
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
        // lin_sd, not one per lower-level row.  A row with an empty C_i
        // contributes no bilinear term, so its z would appear in no row at
        // all: presolve strips it, but only after it has been built, shipped
        // and remapped, and with HBS_PRESOLVE=off it simply stays.  Measured
        // on air04-0.100000: 823 z columns created for the 39 that matter.
        // z_index_of_link_ replaces the old implicit "first_aux + p" identity
        // mapping; z_col(p) returns -1 for a link with no z.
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
        first_aux_var_idx_ = add_linearized_sd_to(model_);
        has_lin_sd_ = true;

        // HBS_PRODUCT_PROP=1: register the product links z_p = lambda_p *
        // (C_p x) with HiGHS, so the B&B tightens the z bounds node-locally
        // (interval products over the local domain) instead of relying only
        // on the root-time McCormick coefficients.
        if (const char* pp = std::getenv("HBS_PRODUCT_PROP"))
          if (std::atoi(pp) != 0)
            register_product_triples();
      }

      // Register the product links z_p = lambda_p * (C_p x) with HiGHS,
      // driving both node-local z-bound propagation (propagateProductTriples)
      // and the lazy McCormick separator (HighsProductMcCormickCuts).
      // z columns must already exist (add_linearized_sd_to set them at
      // first_aux_var_idx_).  The triples ARE remapped through presolve now
      // (HighsMipSolverData::remapProductTriples), so presolve and restarts
      // stay on; the consumer refuses on a published_num_col mismatch.
      // tight_cix: also compute and attach root-LP bounds on each C_p x
      // (max/min over the HPR relaxation) -- far tighter than the interval
      // bounds the separator would otherwise use, and the dominant term in
      // the McCormick cut quality.  Requires the separation model.
      void
      register_product_triples(bool tight_cix = false)
      {
        std::vector<SparseVector> C_rows(data_.ll_num_primal_constraints);
        for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
          C_rows[data_.C.row(p) - data_.ul_num_primal_constraints]
            .add_entry(data_.C.col(p), data_.C.value(p));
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

      // Lazy-SD scaffold (HBS_LAZY_SD=6, also auto-SD probe mode 3): the
      // lin_sd row + z columns +
      // product links, but NO static McCormick overestimator rows -- the
      // HighsProductMcCormickCuts separator adds only the violated facets,
      // with the box taken live from the domain (so they sharpen as redcost
      // fixing tightens lambda and node domains tighten x).  This is the
      // "one generic scaffold, cuts added along the way only when they cut"
      // design; contrast add_linearized_sd + add_initial_*_overestimators,
      // which freezes 2*m_C dense rows into every node LP.
      void
      setup_lazy_sd()
      {
        first_aux_var_idx_ = add_linearized_sd_to(model_);
        has_lin_sd_ = true;
        register_product_triples(/*tight_cix=*/true);
      }

      // z-FREE lazy SD (no probe): install a projected-cut template -- the
      // base linear form of the SD inequality plus the per-link data -- and
      // let HighsSdProjectedCuts separate McCormick cuts on demand.  No z
      // columns, no lin_sd row, no product links enter the model, so it
      // stays a plain KKT model (the SD-structure x presolve-off blowup
      // that sank the z-persistent mode cannot occur).  The separator
      // self-gates by violation, so no root probe is needed.
      // sd_mode: 3 = row-carried template (protected carrier rows);
      //          4 = mapped column-list template -- remapSdTemplate pushes
      //              the original forms through the affine postsolve map,
      //              so presolve stays ON with NO carrier rows (no fill-in).
      // A legacy mode 1 used to build the SAME column-list template but leave
      // presolve_transform false, which forced presolve and restarts off for
      // the whole solve.  It was the A/B baseline that justified writing the
      // remap, not a feature of its own, so it is gone: every column-list
      // template is mapped now.
      void
      setup_lazy_sd_projected(int sd_mode = 4)
      {
        const bool row_carried = sd_mode == 3;
        setup_separation_model();

        // Base linear form:  d_l^T y - b^T lambda + lb^T lambda_lb
        //                    - ub^T lambda_ub.
        IndexVector base_idx;
        RealVector  base_val;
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

        // Per-link data: u = lambda_p, expr = C_p x, with tight root-LP
        // bounds on C_p x.
        std::vector<SparseVector> C_rows(data_.ll_num_primal_constraints);
        for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
          C_rows[data_.C.row(p) - data_.ul_num_primal_constraints]
            .add_entry(data_.C.col(p), data_.C.value(p));

        // Bound-mode knobs (measured 2026-07-15 on BOBILib clique: box
        // bounds give IDENTICAL cuts to the full sweep at zero install
        // cost, so the sweep is no longer the default):
        //   default                  box bounds at install (0 LPs) + dynamic
        //                            refiner -- the separator requests
        //                            warm-started bound LPs only when the
        //                            true bilinear SD gap is violated but
        //                            the box-bound cut is slack.
        //   HBS_LAZY_SD_BOXBOUNDS=1  box bounds, NO refiner (static box).
        //   HBS_LAZY_SD_SWEEP=1      classic full upfront LP sweep
        //                            (4 LPs/link), no refiner.
        static const bool box_static = [] {
          const char* p = std::getenv("HBS_LAZY_SD_BOXBOUNDS");
          return p && std::atoi(p) != 0;
        }();
        static const bool sweep = [] {
          const char* p = std::getenv("HBS_LAZY_SD_SWEEP");
          return p && std::atoi(p) != 0;
        }();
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
          const char* sdcut = std::getenv("HBS_SD_CUT");
          if (sdcut && std::atoi(sdcut) != 0)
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
            std::vector<SparseVector> D_rows(data_.ll_num_primal_constraints);
            for (Count p = 0; p < data_.D.num_nonzeros(); ++p)
              D_rows[data_.D.row(p) - data_.ul_num_primal_constraints]
                .add_entry(data_.D.col(p), data_.D.value(p));
            RealVector b_of(data_.ll_num_primal_constraints, Real(0.0));
            for (Count p = 0; p < data_.b.num_nonzeros(); ++p)
              b_of[data_.b.index(p) - data_.ul_num_primal_constraints] =
                data_.b.value(p);
            if (std::getenv("HBS_SD_DEBUG_B"))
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
        // rows.  Presolve protects them (rowComplMember, unconditional),
        // rewrites them under column substitutions, remaps their indices
        // and tracks their constant shifts -- so the template survives
        // presolve/restarts and HighsSdProjectedCuts separates natively in
        // the presolved space, at the root AND at tree nodes, with presolve
        // fully ON.  Free rows never constrain, so validity of the model is
        // untouched.  COST: presolve fill-in -- every column substitution
        // splices its expression into every carrier row containing it
        // (measured 2.7x on xuLarge1000-1); pick this mode when in-tree SD
        // cuts are expected to pay.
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
        sd_template_installed_ = true;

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
        if (std::getenv("HBS_VERBOSE"))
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
      // projected cuts at the ORIGINAL-SPACE root LP, add them as model
      // rows, and hand the model to the MIP solve with presolve/restarts
      // fully ON -- rows are first-class citizens of presolve, so nothing
      // needs to survive a coordinate change.  This is the paper's C&B done
      // in the bilevel layer.  Motivation (measured 2026-07-15,
      // xuLarge1000-1 lp-lp): the template mode's entire regression vs
      // default (95s/95 nodes -> 141s/214 nodes with the separator OFF) is
      // its presolve+restarts-off requirement; the cuts themselves cost ~6s.
      // What this mode gives up is node-level re-derivation; the follow-up
      // for that is the compositional seeded-cut transform through the
      // postsolve stack (push an original-space cut row through the affine
      // substitutions instead of seeded_cuts_'s conservative drop).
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

        // Base linear form (see setup_lazy_sd_projected for the derivation):
        // d_l^T y - b^T lambda + lb^T lambda_lb - ub^T lambda_ub.
        IndexVector base_idx;
        RealVector  base_val;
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

        std::vector<SparseVector> C_rows(data_.ll_num_primal_constraints);
        for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
          C_rows[data_.C.row(p) - data_.ul_num_primal_constraints]
            .add_entry(data_.C.col(p), data_.C.value(p));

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
        static const int max_rounds = [] {
          const char* p = std::getenv("HBS_SD_KELLEY_ROUNDS");
          return p ? std::atoi(p) : 100;
        }();
        static const int refine_k = [] {
          const char* p = std::getenv("HIGHS_SD_REFINE_K");
          return p ? std::atoi(p) : 32;
        }();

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
                // ulo*whi (w_scale on the expr, u_coeff on lambda -- an
                // earlier version had OE1's two coefficients swapped; OE1
                // needs a finite lambda upper bound and so never fired at
                // the root, but the assembled cut would have been invalid).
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
        // Relax integrality (as the Slater aux LPs do): the builder carries
        // the original variable types, so on (mixed-)integer instances every
        // bound "LP" was silently a full MIP solve (1-4s each on
        // bmilplib_110_10).  LP-relaxation bounds remain valid: the
        // relaxation contains every bilevel-feasible point.  One batched
        // range call -- the per-column setter is O(num_col) inside HiGHS,
        // and this loop was THE sampled hotspot of the 400+ s
        // supportcase19_0_100 build (O(num_col^2) over 1.43M columns).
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
        // The overestimator bound LPs (optimize_over) differ only in the
        // objective, and every objective lives entirely in ONE block: Cix
        // bounds in the primal (HPR) block, lambda bounds in the dual
        // block.  The blocks are independent polyhedra, so a combined model
        // makes the simplex wander the objective-free block's degenerate
        // subspace (observed: 2-5s per 400-column bound LP, ~130s of -R
        // construction on bmilplib_110_10).  Keep them as two models.
        // Recipe as for the hpr model: presolve off (a re-presolve per
        // objective swap discards the warm basis) and primal simplex,
        // whose hot start survives objective flips.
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
        static const bool sep_presolve_on = [] {
          const char* e = std::getenv("HBS_SEP_PRESOLVE");
          return !e || std::atoi(e) != 0;
        }();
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
        // SOUNDNESS: make presolve OBJECTIVE-INDEPENDENT, since optimize_over
        // re-solves the reduced model with a DIFFERENT directional objective on
        // every call.  Any presolve reduction that depends on the objective is
        // valid only for the objective presolve saw, so a column fixed/bounded
        // on objective grounds would give a wrong (too-tight) bound -> a
        // McCormick cut that removes the true optimum (observed:
        // miblp_20_20_50 -> -245.53 vs true -285.82).  Two complementary
        // guards:
        //  (1) Zero the objective: HiGHS presolve keys most objective-dependent
        //      decisions off cost DIFFERENCES (spread across ~20 col_cost_-
        //      reading functions), so a zero cost neutralizes them all without
        //      enumerating them.  Also switch off the objective-driven rules
        //      that CAN be turned off, belt-and-suspenders.
        //  (2) The handful of always-on rules that fire objective-dependently
        //      even at ZERO/equal cost via a purely STRUCTURAL condition --
        //      EmptyCol (fixes a free empty column to a bound; the leader-only
        //      LL-row lambda bug) and DominatedCol -- are what zeroing cannot
        //      neutralize.  Disable them via presolve_rule_off_allow_all (our
        //      HiGHS extension that lets the mask reach the always-on block).
        //      Keeping them LIVE preserves the columns' true bounds (no lost
        //      tightening, unlike a consumer-side poison of the affine map).
        {
          RealVector zeros((std::size_t)orig_ncol, Real(0.0));
          ::highs::bilevel::util::hgs_obj_coeffs(m, zeros);
          m.changeObjectiveOffset(0.0);
          HighsInt rule_off = (HighsInt(1) << kPresolveRuleForcingCol) |
                              (HighsInt(1) << kPresolveRuleDualFixing) |
                              (HighsInt(1) << kPresolveRuleColStuffing) |
                              (HighsInt(1) << kPresolveRuleEmptyCol) |
                              (HighsInt(1) << kPresolveRuleDominatedCol);
          //  (3) ParallelRowsAndCols. The `presolve_no_duplicate_col_merge`
          //      option below switches off only the duplicate-COLUMN merge;
          //      the rest of the rule still fires and produces a reduced model
          //      whose affine map returns a WRONG value for a directional
          //      re-objective -- not a detectable failure that would unwind to
          //      no_bound, but a plausible-looking number. Measured on
          //      inter-fire tree-25 under -R: min lambda_p came back as 19 (and
          //      2, and 1) on rows whose true minimum is 0. OE1 is the
          //      McCormick facet from (lambda - lambda_lo)(u - u_hi) <= 0, so a
          //      lambda_lo above the true minimum makes the facet INVALID and
          //      it cuts off feasible points: with the dual columns carrying
          //      finite upper bounds this turned a solve with known optimum 13
          //      into a spurious "Infeasible". Without those bounds the same
          //      corruption is still present, just smaller (3 of 24 rows got
          //      lambda_lo = 1 instead of 0), i.e. -R has been building a few
          //      invalid facets on this family all along -- it simply happened
          //      not to remove the optimum. Turning the whole rule off restores
          //      bit-exact agreement with the un-presolved path on all 24 rows.
          //      HBS_SEP_DUPCOL_MERGE=1 restores the old behaviour for A/B.
          {
            const char* dm = std::getenv("HBS_SEP_DUPCOL_MERGE");
            if (!(dm && std::atoi(dm) != 0))
              rule_off |= (HighsInt(1) << kPresolveRuleParallelRowsAndCols);
          }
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
        // Disable the duplicate-column MERGE for the separation models.  A
        // merged parallel column cannot recover its directional objective
        // through the affine map, so optimize_over() reports no_bound and the
        // corresponding overestimator facet is silently dropped.  Dropped
        // facets renumber the cut pool and steer B&B into a different (and on
        // near-degenerate instances, much larger) tree.  With the merge off the
        // separation models yield BIT-IDENTICAL cuts to the un-presolved path
        // while keeping the rest of presolve's OBBT speedup (~10-20% on
        // separation-heavy xuLarge under -R).  Escape hatch for A/B:
        // HBS_SEP_DUPCOL_MERGE=1 restores the merge.
        {
          const char* e = std::getenv("HBS_SEP_DUPCOL_MERGE");
          const bool merge_on = e && std::atoi(e) != 0;
          m.setOptionValue("presolve_no_duplicate_col_merge", !merge_on);
        }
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

      Count
      add_initial_first_overestimators(bool initial_lambda_bounds, Count threads = 1)
      {
        return add_first_oes_to(model_, first_aux_var_idx_,
                                initial_lambda_bounds, threads);
      }

      Count
      add_initial_second_overestimators()
      {
        return add_second_oes_to(model_, first_aux_var_idx_);
      }

      // First pass of add_first_oes_to: max(C_i x) over the UL-feasible
      // polytope, one independent LP per lower-level row. This is the
      // measured bottleneck of the -R root-VI construction on row-heavy,
      // near-all-lower-level instances (confirmed via HBS_VI_TIMING: ~4.6ms
      // per solve, essentially unrelated to how sparse the per-row
      // objective is -- so the earlier optimize_over sparse-cost-vector
      // fix does not touch this cost; only fewer, or parallel, solves do).
      // Each row's bound is fully independent of every other row's, so
      // this parallelizes cleanly: split [0, n_ll) into `threads` chunks,
      // each on its OWN separation-model copy (Highs::run() is not safe to
      // call concurrently on a shared Highs instance; Highs has no defined
      // copy semantics, hence fresh independent builds, not clones).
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
      // bounds already committed to model_ (bilevel presolve, ll_presolve's
      // dual-side zeroing, lambda FBBT and derive_and_apply_lambda_bounds all
      // run inside build_model(), i.e. BEFORE this) instead of from the OBBT
      // bound LPs.  Zero LPs at install.  Measured motivation: on
      // normalClique60-90-1 the OBBT sweep is 6.56s of a 7.21s -R run while
      // the tree itself takes 0.65s, so the sweep -- not the block -- is what
      // makes -R look expensive.
      //
      // The bounds are only ever LOOSER than OBBT's (interval arithmetic
      // cannot see the LL constraints, notably a leader cardinality budget),
      // so every facet built from them stays valid; the open question this
      // knob exists to answer is whether they are as TIGHT, which shows up as
      // the node count.
      static bool
      r_box_bounds()
      {
        static const bool v = [] {
          const char* p = std::getenv("HBS_R_BOXBOUNDS");
          return !p || std::atoi(p) != 0;   // DEFAULT ON; =0 restores the OBBT sweep
        }();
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
      // SINGLE link without an overestimator makes the WHOLE row vacuous: the
      // LP pushes that one z_p up and satisfies the row no matter what the
      // others do.  Partial coverage is worth exactly as much as no coverage,
      // and the block is then pure cost -- columns, rows, and a perturbed
      // search.  Measured: -R builds ZERO overestimators on 48 of 434 curated
      // instances yet still pays for the block on all of them.
      //
      // Dropping the uncovered TERM instead is not an option: lin_sd is a sum
      // that represents lambda'Cx, and an incomplete sum is not a valid
      // inequality (the same all-or-nothing rule remapSdTemplate obeys).  So
      // the only sound choices are "all links covered" or "add nothing", which
      // is what this gate decides -- before any column or row is created.
      //
      // REVISIT IF OES EVER BECOME DYNAMIC.  This gate answers "is there a
      // facet AT BUILD TIME".  If a later change tightens or adds
      // overestimators during the search -- from node-local bounds, a
      // re-derived corner, an incumbent-driven bound -- then a link that is
      // uncovered at the root may become covered later, and refusing the block
      // up front would forfeit that.  The gate would then have to become
      // "could this link EVER be covered", or the block would have to be
      // installable lazily.  Nothing today does this: -R's block is static.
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
      add_first_oes_to(Highs& m, Index first_aux,
                       bool initial_lambda_bounds, Count threads = 1)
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
            ++first_oes;
          }
        return first_oes;
      }

      Count
      add_second_oes_to(Highs& m, Index first_aux)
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
            ++second_oes;
          }
        return second_oes;
      }

      // HBS_R_COMPL_OES=1: add the COMPLEMENTARITY-substituted overestimators
      // alongside the two classic McCormick ones.
      //
      // At every bilevel-feasible point row i gives C_i x = b_i - D_i y (+- s_i
      // with lambda_i*s_i = 0), so
      //     z_i = lambda_i*(C_i x) = b_i*lambda_i - lambda_i*(D_i y),
      // and OVERestimating z_i means UNDERestimating lambda_i*(D_i y).  Writing
      // u = lambda_i over [ulo,uhi] and v = D_i y over [vlo,vhi], the two
      // McCormick LOWER facets of u*v give
      //     C1:  z_i <= (b_i - vlo)*u - ulo*v + ulo*vlo     (needs ulo, vlo)
      //     C2:  z_i <= (b_i - vhi)*u - uhi*v + uhi*vhi     (needs uhi, vhi)
      //
      // These are estimators of the SAME term z_i as the classic facets, not a
      // different partition of the bilinear block, so they may be added
      // alongside them per link -- unlike the column/pair SLICINGS, which
      // partition lambda'Cx differently and would each need their own lin_sd
      // row.  Adding more valid upper bounds on the same z_i is monotone: the
      // LP takes the binding one.
      //
      // WHY THIS IS WORTH IT ON EXACTLY THE FAMILIES -R HELPS: C1 needs only a
      // lambda LOWER bound, and lambda >= 0 always supplies one.  With ulo = 0
      // it collapses to z_i <= (b_i - vlo)*lambda_i -- a facet available where
      // the classic OE1 is NOT, since that one needs a finite lambda UPPER
      // bound and the max-lambda LP returns +inf on clique, xuLarge and
      // general20 alike (measured: 0 second overestimators on every one).
      // Its coefficient b_i - vlo is a row-derived bound on max C_i x, which
      // can be far tighter than the box bound Cix_plus the classic facet uses.
      //
      // DEFAULT ON since 383a4f08c (2026-08-08: 434-instance sweep, box+compl
      // +3 solved over plain box, reproduced across four independent sweeps).
      // NB the SAME substitution in the lazy separator (HIGHS_SD_COMPL_CANDS)
      // remains gated off: candidate c1 there cut off the known optimum on
      // miblp_20_20_50_0110_15_5 (-245.5 vs -285.8 true), suspected mismatch
      // between the assumed lambda_i*s_i = 0 and the pair/dual semantics of
      // that row-pair reformulation.  The static facets here went through the
      // full sweep with no objective mismatch, which is the evidence the
      // default rests on; the lazy-candidate root cause stays open.
      Count
      add_compl_oes_to(Highs& m, Index first_aux)
      {
        ensure_c_rows();
        const Real inf = ::highs::bilevel::util::hgs_infinity();
        const Index n_ll = data_.ll_num_primal_constraints;

        std::vector<SparseVector> D_rows(n_ll);
        for (Count p = 0; p < data_.D.num_nonzeros(); ++p)
          D_rows[data_.D.row(p) - data_.ul_num_primal_constraints]
            .add_entry(data_.D.col(p), data_.D.value(p));
        RealVector b_of(n_ll, Real(0.0));
        for (Count p = 0; p < data_.b.num_nonzeros(); ++p)
          b_of[data_.b.index(p) - data_.ul_num_primal_constraints] =
            data_.b.value(p);

        Count added = 0;
        for (Index p = 0; p < n_ll; ++p)
          {
            // Only links that carry a z in lin_sd: add_linearized_sd_to gives
            // z_p a coefficient exactly when C_p is nonzero.
            if (C_rows_for_primal_var_idxs_[p].num_nonzeros() == 0) continue;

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
            // DOMINANCE MERGE (the ulo == 0 case, which is the usual one since
            // lambda >= 0 is often the only lower bound known).  There C1
            // collapses to  z <= (b - vlo)*lambda  and the classic A2 facet
            // built by add_first_oes_to collapses to  z <= Cix_plus*lambda.
            // Two rows in the same two columns differing only in one
            // coefficient: with lambda >= 0 the smaller coefficient implies the
            // larger, so the weaker row is redundant EVERYWHERE, not just at
            // the current point.  Emit only the winner.
            //
            // Presolve does not rescue this.  The rows are not proportional, so
            // parallel/duplicate-row detection does not match them, and z has
            // no a-priori upper bound, so activity-based redundancy cannot
            // prove either one redundant either -- the implication needs the
            // sign of lambda.  Measured: on xuLarge500-1 (lambda_ub infinite,
            // so A2 and C1 are the only facets) adding the 200 dominated C1
            // rows still moved the search, 83 -> 87 nodes.
            const bool lambda_only = (ulo == Real(0.0));
            const Real a2_coeff =
              (p < (Index) vi_cix_plus_.size()) ? vi_cix_plus_[p] : inf;
            const bool c1_dominated =
              lambda_only && a2_coeff < inf && (b - vlo) >= a2_coeff;
            if (c1_dominated) ++compl_dominated_;
            if (!c1_dominated && ulo > -inf && vlo > -inf)
              {
                SparseVector oe;
                const Index zc = z_col(p);
            if (zc < 0) continue;   // no z for this link -> no facet to write
            oe.add_entry(zc, Real(1.0));
                oe.add_entry_with_tolerance(dual_idx, -(b - vlo));
                if (ulo != Real(0.0))
                  for (Count e = 0; e < D_i.num_nonzeros(); ++e)
                    oe.add_entry_with_tolerance(D_i.index(e),
                                                ulo * D_i.value(e));
                ::highs::bilevel::util::hgs_add_constr(
                    m, oe.num_nonzeros(), oe.indices(), oe.values(),
                    ::highs::bilevel::util::hgs_less_equal(), ulo * vlo);
                ++added;
              }

            // C2: z <= (b - vhi)*u - uhi*v + uhi*vhi
            if (uhi < inf && vhi < inf)
              {
                SparseVector oe;
                const Index zc = z_col(p);
            if (zc < 0) continue;   // no z for this link -> no facet to write
            oe.add_entry(zc, Real(1.0));
                oe.add_entry_with_tolerance(dual_idx, -(b - vhi));
                if (uhi != Real(0.0))
                  for (Count e = 0; e < D_i.num_nonzeros(); ++e)
                    oe.add_entry_with_tolerance(D_i.index(e),
                                                uhi * D_i.value(e));
                ::highs::bilevel::util::hgs_add_constr(
                    m, oe.num_nonzeros(), oe.indices(), oe.values(),
                    ::highs::bilevel::util::hgs_less_equal(), uhi * vhi);
                ++added;
              }
          }
        return added;
      }

      Count compl_dominated() const { return compl_dominated_; }

      Count
      add_initial_compl_overestimators()
      {
        return add_compl_oes_to(model_, first_aux_var_idx_);
      }

      // HBS_R_COMPL_OES=2: add the complementarity facets ON VIOLATION only.
      //
      // The static form (=1) measured slightly NEGATIVE: the facets are
      // dominated by the classic ones at the points actually visited, so all
      // 2*m_C of them sit in every node LP earning nothing.  This variant pays
      // only for the ones that bite -- solve the root LP with the A block in
      // place, add the compl facets that are violated AT THAT POINT, re-solve,
      // repeat.  Same Kelley shape as add_root_sd_cuts_kelley.
      //
      // Why a ROOT loop rather than in-tree separation: the rows are added to
      // model_ BEFORE the MIP starts, so they are ordinary model rows and
      // nothing has to survive a presolve remap.  In-tree separation would
      // need per-link metadata to stay index-stable, which is exactly what
      // kills the product-triple path (remapProductTriples admits only a pure
      // renaming and drops 100% of links; see the HBS_LAZY_SD=6 comment in
      // solver.hpp).
      //
      // The side copy strips complementarity metadata so it solves as a plain
      // LP.  Facets are added to
      // BOTH the side copy (so the loop makes progress) and model_ (so they
      // reach the solve).
      // time_limit is the SOLVER's limit; the loop takes a small slice of it.
      // This budget is load-bearing, not defensive: the loop runs BEFORE the
      // MIP and is therefore outside the -t accounting entirely, so without a
      // cap it is pure additional wall clock. Measured on the curated sweep
      // before this cap existed: 20 runs were hard-killed by the harness
      // against 3 for plain -R box, and on 17 of those -R box finished
      // normally -- the loop had eaten the slack on its own.  It also made the
      // arm look BETTER on timeouts (73 vs 90) purely because killed runs
      // never got to report one.
      Count
      add_compl_oes_lazy(Count threads = 1, Real time_limit = Real(0))
      {
        static const int max_rounds = [] {
          const char* p = std::getenv("HBS_R_COMPL_ROUNDS");
          return p ? std::atoi(p) : 5;
        }();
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
        const bool log = std::getenv("HBS_R_COMPL_LOG") != nullptr;

        ensure_c_rows();
        const Real inf  = ::highs::bilevel::util::hgs_infinity();
        const Index n_ll = data_.ll_num_primal_constraints;

        std::vector<SparseVector> D_rows(n_ll);
        for (Count p = 0; p < data_.D.num_nonzeros(); ++p)
          D_rows[data_.D.row(p) - data_.ul_num_primal_constraints]
            .add_entry(data_.D.col(p), data_.D.value(p));
        RealVector b_of(n_ll, Real(0.0));
        for (Count p = 0; p < data_.b.num_nonzeros(); ++p)
          b_of[data_.b.index(p) - data_.ul_num_primal_constraints] =
            data_.b.value(p);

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
        static const int v = [] {
          const char* p = std::getenv("HBS_R_COMPL_OES");
          return p ? std::atoi(p) : 1;      // DEFAULT 1 (static compl facets); =0 off
        }();
        return v;
      }

      // ---------------------------------------------------------------------
      // configure() is pure virtual in Problem base — must be overridden
      void
      configure(const SolverOptions& solver_options,
                bool solver_output = true,
                bool parameter_output = true)
      {
        ::highs::bilevel::util::hgs_configure(model_, solver_options, parameter_output);
        ::highs::bilevel::util::hgs_param(model_, util::SolverIntParam::OUTPUT_FLAG,
                      solver_output ? IntValue(1) : IntValue(0), false);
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

      // Check strong duality (for post-solve verification)
      bool
      check_numerics(RealVector& sol, Real sd_tolerance)
      {
        bool sd_ok = SolutionChecker::check_relative_sd_error(
          data_, sol, first_dual_var_idx_, sd_tolerance);
        if (!sd_ok)
          {
            std::cout << "Numerical Trouble: SD error exceeds tolerance.\n";
            return false;
          }
        bool compl_ok = SolutionChecker::check_complementarity(
          model_, data_, sol, first_dual_var_idx_, 1e-6);
        if (!compl_ok)
          {
            std::cout << "Numerical Trouble: Max complementarity error too large!\n";
            return false;
          }
        std::cout << "\nNumerics checked.\n";
        return true;
      }

      // Extract a full solution for reporting
      RealVector
      full_solution(bool polish = false, Real int_feas_tol = 1e-5,
                    Real feas_tol = 1e-6)
      {
        RealVector sol(::highs::bilevel::util::hgs_num_vars(model_));
        SolutionHandler::solution(sol, model_, data_, 0, polish, int_feas_tol, feas_tol);
        return sol;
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

      Count num_qnzs()       const { return ::highs::bilevel::util::hgs_num_qnzs(model_); }
      Real  best_bound()     const { return Real(0.0); } // unused
      Real  obj_val()        const { return ::highs::bilevel::util::hgs_obj_val(model_); }
      std::string mip_solver() const { return ::highs::bilevel::util::hgs_version(model_); }

      Count num_compl_pairs() const {
        return Count(compl_pairs_.size() + compl_row_pairs_.size());
      }
      std::string version()   const { return ::highs::bilevel::util::hgs_version(model_); }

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

        // Fresh HPR relaxation for the aux LPs (alpha_i and phi_max).  The
        // stationarity/dual constraints involve only dual variables, so the
        // (x, y)-projection of HPR + duals equals the plain HPR -- adding
        // the dual block would not change alpha_i or phi_max, only slow the
        // ~#rows objective flips (observed: 17s of 19s on bmilplib_410_8
        // with the dual block, each alpha LP re-solving the large model).
        // Presolve off so the objective flips warm-start from the previous
        // basis.
        Highs hpr; ::highs::bilevel::util::hgs_init(hpr);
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

        // Per-row worst case of the x part over the HPR.
        std::vector<SparseVector> C_rows(data_.ll_num_primal_constraints);
        for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
          C_rows[data_.C.row(p) - data_.ul_num_primal_constraints]
            .add_entry(data_.C.col(p), data_.C.value(p));

        const auto t_alpha0 = std::chrono::steady_clock::now();
        // Sparse objective flips: zero the previous objective's few entries
        // and set the new ones instead of paying num_col changeColCost calls
        // per solve (the dense ObjCoeffs path made the alpha phase dominate:
        // 12.6s of 14.9s on bmilplib_410_8).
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

        // Per-dual optimal Slater bound via Charnes-Cooper.  Cost: one
        // small LP per dual (plus one per x-carrying LL row for alpha_i).
        // Coverable duals solve in ~1ms; UNCOVERABLE duals cost a full
        // phase-1 infeasibility proof each and dominate on instances with
        // many of them (bmilplib_410_8: 574 duals, 455 uncoverable, ~22s
        // total; interdiction/miblp instances: < 0.05s).  If this matters,
        // add a one-LP screen (max sum of margins with small caps) to skip
        // provably-uncoverable duals.  For a target
        // dual i, the best certificate is
        //   bound_i = min (phi_max - dl' y_hat) / sigma_i
        // over y_hat robust-feasible with margin sigma_i > 0 in row/bound i
        // (all other rows only need plain robust feasibility).  With
        // t = 1/sigma_i and z = y_hat/sigma_i this is the LP
        //   min  phi_max t - dl' z
        //   s.t. D_k z - (b_k - alpha_k) t <= -[k == i]   (ineq rows)
        //        D_k z -  b_k          t  = 0             (eq rows)
        //        z_j  -  lb_j t >= +[lb dual j == i]
        //        z_j  -  ub_j t <= -[ub dual j == i]
        // where the margin target appears only in one row's rhs, so a single
        // model is reused across all duals with one rhs flip per solve.
        // A UNIFORM robust margin does not exist for interdiction structure
        // (y_j <= u_j (1 - x_j) has zero width at x_j = 1): the per-dual LP
        // is simply infeasible for those duals and they remain unbounded.
        Highs cc; ::highs::bilevel::util::hgs_init(cc);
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

        std::vector<SparseVector> D_rows(data_.ll_num_primal_constraints);
        for (Count p = 0; p < data_.D.num_nonzeros(); ++p)
          D_rows[data_.D.row(p) - data_.ul_num_primal_constraints]
            .add_entry(data_.D.col(p), data_.D.value(p));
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
        Index cc_row = 0;
        for (Index pos = 0; pos < data_.ll_num_primal_constraints; ++pos)
          {
            Index cstr = data_.ul_num_primal_constraints + pos;
            SparseVector row = D_rows[pos];
            if (::highs::bilevel::util::hgs_constr_sense(model_, cstr) == ::highs::bilevel::util::hgs_equal())
              {
                row.add_entry(t_idx, -b_dense[pos]);
                ::highs::bilevel::util::hgs_add_constr(cc, row.num_nonzeros(), row.indices(), row.values(),
                             ::highs::bilevel::util::hgs_equal(), Real(0.0),
                             "cc_eq_" + std::to_string(pos));
              }
            else
              {
                row.add_entry(t_idx, -(b_dense[pos] - alpha[pos]));
                ::highs::bilevel::util::hgs_add_constr(cc, row.num_nonzeros(), row.indices(), row.values(),
                             ::highs::bilevel::util::hgs_less_equal(), Real(0.0),
                             "cc_le_" + std::to_string(pos));
                target_rhs[pos] = Real(-1.0);
              }
            ++cc_row;
          }
        for (Index var_idx : data_.ll_var_with_lb_idxs)
          {
            SparseVector row;
            row.add_entry(var_idx, Real(1.0));
            row.add_entry(t_idx, -::highs::bilevel::util::hgs_lb(model_, var_idx));
            ::highs::bilevel::util::hgs_add_constr(cc, row.num_nonzeros(), row.indices(), row.values(),
                         ::highs::bilevel::util::hgs_greater_equal(), Real(0.0),
                         "cc_lb_" + std::to_string(var_idx));
            target_rhs[cc_row] = Real(1.0);
            ++cc_row;
          }
        for (Index var_idx : data_.ll_var_with_ub_idxs)
          {
            SparseVector row;
            row.add_entry(var_idx, Real(1.0));
            row.add_entry(t_idx, -::highs::bilevel::util::hgs_ub(model_, var_idx));
            ::highs::bilevel::util::hgs_add_constr(cc, row.num_nonzeros(), row.indices(), row.values(),
                         ::highs::bilevel::util::hgs_less_equal(), Real(0.0),
                         "cc_ub_" + std::to_string(var_idx));
            target_rhs[cc_row] = Real(-1.0);
            ++cc_row;
          }
        ::highs::bilevel::util::hgs_update(cc);
        RealVector c(::highs::bilevel::util::hgs_num_vars(cc), Real(0.0));
        for (Count p = 0; p < data_.dl.num_nonzeros(); ++p)
          c[data_.dl.index(p)] = -data_.dl.value(p);
        c[t_idx] = phi_max;
        ::highs::bilevel::util::hgs_obj_coeffs(cc, c);
        ::highs::bilevel::util::hgs_model_sense(cc, ::highs::bilevel::util::hgs_minimize());

        // Coverability screen: an UNCOVERABLE dual costs a full phase-1
        // infeasibility proof in the CC loop, and those dominate on
        // instances with many of them (bmilplib_410_8: 455 of 574, ~22s).
        // Screen with the unscaled margin model, all margins as capped
        // variables: iteratively maximize the margin sum over the not yet
        // proven duals; positives are coverable, and once the maximum drops
        // to ~0 every remaining margin is zero across the whole feasible
        // set -- proven uncoverable by one certificate (no false negatives).
        std::vector<char> coverable(n_duals, 0);
        Count screen_lps = 0;
        const auto t_screen0 = std::chrono::steady_clock::now();
        {
          Highs screen; ::highs::bilevel::util::hgs_init(screen);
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
          Index srow = 0;
          for (Index pos = 0; pos < data_.ll_num_primal_constraints; ++pos)
            {
              Index cstr = data_.ul_num_primal_constraints + pos;
              SparseVector row = D_rows[pos];
              if (::highs::bilevel::util::hgs_constr_sense(model_, cstr) == ::highs::bilevel::util::hgs_equal())
                ::highs::bilevel::util::hgs_add_constr(screen, row.num_nonzeros(), row.indices(),
                                 row.values(), ::highs::bilevel::util::hgs_equal(), b_dense[pos],
                                 "sc_eq_" + std::to_string(pos));
              else
                {
                  row.add_entry(sig_base + pos, Real(1.0));
                  ::highs::bilevel::util::hgs_add_constr(screen, row.num_nonzeros(), row.indices(),
                                   row.values(), ::highs::bilevel::util::hgs_less_equal(),
                                   b_dense[pos] - alpha[pos],
                                   "sc_le_" + std::to_string(pos));
                }
              ++srow;
            }
          Index sig_off = data_.ll_num_primal_constraints;
          for (Index var_idx : data_.ll_var_with_lb_idxs)
            {
              SparseVector row;
              row.add_entry(var_idx, Real(1.0));
              row.add_entry(sig_base + sig_off, Real(-1.0));
              ::highs::bilevel::util::hgs_add_constr(screen, row.num_nonzeros(), row.indices(),
                               row.values(), ::highs::bilevel::util::hgs_greater_equal(),
                               ::highs::bilevel::util::hgs_lb(model_, var_idx),
                               "sc_lb_" + std::to_string(var_idx));
              ++sig_off;
            }
          for (Index var_idx : data_.ll_var_with_ub_idxs)
            {
              SparseVector row;
              row.add_entry(var_idx, Real(1.0));
              row.add_entry(sig_base + sig_off, Real(1.0));
              ::highs::bilevel::util::hgs_add_constr(screen, row.num_nonzeros(), row.indices(),
                               row.values(), ::highs::bilevel::util::hgs_less_equal(),
                               ::highs::bilevel::util::hgs_ub(model_, var_idx),
                               "sc_ub_" + std::to_string(var_idx));
              ++sig_off;
            }
          ::highs::bilevel::util::hgs_update(screen);
          ::highs::bilevel::util::hgs_model_sense(screen, ::highs::bilevel::util::hgs_maximize());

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
            // value the stationarity rows force (observed on
            // general20-20-20-20-20-5: dl_j = 1e5 forces lambda_r =
            // 1e5 + mu >= cap), so propagation fixes pair duals at positive
            // values and a latent B&B bug then prunes the optimum
            // (spurious global Infeasible; see plan memory / task queue).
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

            Highs cert; ::highs::bilevel::util::hgs_init(cert);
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
            for (Index pos = 0; pos < data_.ll_num_primal_constraints; ++pos)
              {
                Index cstr = data_.ul_num_primal_constraints + pos;
                SparseVector row = D_rows[pos];
                if (::highs::bilevel::util::hgs_constr_sense(model_, cstr) == ::highs::bilevel::util::hgs_equal())
                  ::highs::bilevel::util::hgs_add_constr(cert, row.num_nonzeros(), row.indices(),
                                 row.values(), ::highs::bilevel::util::hgs_equal(), b_dense[pos],
                                 "ct_eq_" + std::to_string(pos));
                else
                  {
                    row.add_entry(csig_base + pos, Real(1.0));
                    ::highs::bilevel::util::hgs_add_constr(cert, row.num_nonzeros(), row.indices(),
                                   row.values(), ::highs::bilevel::util::hgs_less_equal(),
                                   b_dense[pos] - alpha[pos],
                                   "ct_le_" + std::to_string(pos));
                  }
              }
            Index csig_off = data_.ll_num_primal_constraints;
            for (Index var_idx : data_.ll_var_with_lb_idxs)
              {
                SparseVector row;
                row.add_entry(var_idx, Real(1.0));
                row.add_entry(csig_base + csig_off, Real(-1.0));
                ::highs::bilevel::util::hgs_add_constr(cert, row.num_nonzeros(), row.indices(),
                               row.values(), ::highs::bilevel::util::hgs_greater_equal(),
                               ::highs::bilevel::util::hgs_lb(model_, var_idx),
                               "ct_lb_" + std::to_string(var_idx));
                ++csig_off;
              }
            for (Index var_idx : data_.ll_var_with_ub_idxs)
              {
                SparseVector row;
                row.add_entry(var_idx, Real(1.0));
                row.add_entry(csig_base + csig_off, Real(1.0));
                ::highs::bilevel::util::hgs_add_constr(cert, row.num_nonzeros(), row.indices(),
                               row.values(), ::highs::bilevel::util::hgs_less_equal(),
                               ::highs::bilevel::util::hgs_ub(model_, var_idx),
                               "ct_ub_" + std::to_string(var_idx));
                ++csig_off;
              }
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
        // (HBS_SLATER_EXISTS=0 disables).  For a single-y-variable LL row
        //   c'x + d y_j <= b,  d > 0,
        // whose dual lambda_r pairs against y_j's lower-bound dual mu_lb_j:
        // if both are positive at an optimal dual, both constraints are
        // active, which forces both dual-objective coefficients to zero
        // (b - c'x = d y_j = d lb_j and the bound rhs), so the
        // stationarity-preserving shift (delta/d, delta) is
        // optimality-neutral -- an optimal dual with
        // min(lambda_r, mu_lb_j) = 0 exists for EVERY x.  With mu_lb_j = 0,
        // y_j's stationarity (max convention, D'lambda - mu_lb + mu_ub =
        // dl_j) gives
        //   d lambda_r = dl_j - sum_{r' != r} D_{r',j} lambda_{r'} - mu_ub_j
        // whose interval maximum needs finite upper bounds only for the
        // NEGATIVE-coefficient duals (lambda >= 0 and mu_ub >= 0 enter with
        // the harmless sign).  Imposing ub(lambda_r) = max(0, that) and the
        // symmetric mu_lb_j bound keeps the shifted certificate feasible in
        // both exists-states, so this is a sound model restriction (unlike
        // the heuristic -I lever).  Skips y_j touched by equality rows
        // (free duals).  Only Slater/pre-existing bounds feed the interval
        // arithmetic -- exists-bounds never feed each other (no
        // circularity).
        //
        // OPT-IN (HBS_SLATER_EXISTS=1): the bounds are valid (gen-10-4
        // converges to the exact optimum with them) and close the coverage
        // gap to 80/80 interdiction duals (magnitudes ~1e5-1.6e6), but they
        // SLOW the complementarity B&B 3-6x (tighter dual boxes make
        // propagation force duals positive more often -> more violated
        // pairs -> more branching).  Their intended consumer is the
        // VI/McCormick machinery (-R), which needs finite dual bounds, not
        // the plain B&B.
        Count exists_tightened = 0;
        const bool exists_enabled = [] {
          const char* p = std::getenv("HBS_SLATER_EXISTS");
          return p && std::string(p) == "1";
        }();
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

      SparseVector negated(const SparseVector& v)
      {
        SparseVector out;
        for (Count p = 0; p < v.num_nonzeros(); ++p)
          out.add_entry(v.index(p), -v.value(p));
        return out;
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
        static const bool vi_timing = std::getenv("HBS_VI_TIMING") != nullptr;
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
        // Sparse objective swap: this is called once per row/pair (up to
        // tens of thousands of times for row-heavy instances, e.g. the -R
        // overestimator loop in add_first_oes_to), always against the SAME
        // handful of persistent models (separation_model_, sep_dual_model_).
        // Rebuilding+setting a DENSE cost vector of size num_col every call
        // (the previous implementation) is O(num_col) per call regardless
        // of how sparse `obj` is -- O(num_col) x O(num_rows) calls is
        // exactly the anti-pattern already fixed once in InstanceLoader
        // (see hgs_all_constrs_lhs). Only touch the columns that actually
        // change: zero out whatever the PREVIOUS call at this model left
        // nonzero, then set the new obj's nonzero entries.
        //
        // separation_model_ is built by ModelBuilder::hpr(), which bakes in
        // the ORIGINAL upper-level objective (c_u^T x + d_u^T y) as the
        // model's starting cost -- entries this function has never itself
        // set, so they're invisible to the prev-call diff below. Pay one
        // full O(num_col) reset on the FIRST call per model (not one per
        // row) so that baseline objective can't leak into every bound.
        //
        // add_first_oes_to may call this concurrently from multiple threads,
        // one Highs model per thread (each thread only ever touches its OWN
        // model -- Highs::run() itself is not safe to share across threads).
        // The lock only ever guards the obj_prev_nz_idx_ map bookkeeping,
        // never the solve itself, so it does not serialize the actual work.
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
        // helper: this LP is the FULL root relaxation (not a small bound
        // LP), deliberately cold-started without presolve or a warm basis
        // on the first call per model (see build_separation_model_into) so
        // later calls in the same loop can warm-start instead. On a
        // large/degenerate instance that cold start can numerically break
        // down before HiGHS reaches any model status at all (observed:
        // irish-electricity_0_100, Highs::run() returns kError after 150s+
        // of non-converging Phase-1 primal simplex). That is exactly as
        // untrustworthy as a SUBOPTIMAL status below, so it gets the same
        // safe fallback instead of throwing and crashing the whole solve.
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
        // Definitively INFEASIBLE bound LP. On the PRIMAL HPR this is not an
        // error but a legitimate, informative result: a max/min over the HPR
        // can only be infeasible if the HPR polytope itself is EMPTY, and the
        // HPR is a relaxation of the bilevel-feasible set (every bilevel-
        // feasible point, incl. every ll_presolve-pinned one, is HPR-feasible)
        // -- so an empty HPR proves the whole bilevel instance is infeasible.
        // (This is exactly how ll_presolve's duality fixings surface a
        // genuinely-infeasible _50_50 instance during -R: air04_50_50 etc.
        // are reported Infeasible by the plain MIP path too, just later.)
        // Flag it and unwind via no_bound; the solver checks the flag before
        // the B&B and reports Infeasible instead of running a doomed solve.
        // On the DUAL block, an empty dual region means something else
        // (primal unbounded), NOT bilevel-infeasible, so never set the flag
        // there -- just fall through to the inconclusive no_bound below.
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

      // The primal columns the B&B model carries as INTEGER after build --
      // exactly the structurally certified set (enable_sd_exact_mode's
      // binarize_linking_vars today, MIP-LP's integer upper level later),
      // which can be strictly smaller than the source file's integer
      // columns (e.g. only the LINKING leader vars certify, not the whole
      // leader).  model_ is the single source of truth here; reading source
      // integrality off data_ instead would over-constrain the heuristics
      // on instances where nothing certifies.
      std::vector<Index>
      certified_integer_primal_cols() const
      {
        std::vector<Index> cols;
        const HighsLp& lp = model_.getLp();
        for (Index j = 0; j < Index(lp.integrality_.size()) &&
                          j < data_.num_primal_vars; ++j)
          if (lp.integrality_[j] != HighsVarType::kContinuous)
            cols.push_back(j);
        return cols;
      }

      // Impose the certified integrality on PADM's 1st block, so the
      // alternation produces integer-feasible linking vars natively instead
      // of fractional points the injection gate then discards.  DEFAULT,
      // no knob (user decision 2026-08-04): a heuristic exists to produce
      // FEASIBLE points, and implied binarity of the leader BUDGET polytope
      // does not survive into PADM's 1st-block polytope (the HPR couples x
      // to the follower rows, plus objective cuts / trust regions cut it
      // further), so explicit integrality is the only mechanism that
      // delivers it -- at the price of a small MIP per 1st-block solve,
      // warm-seeded with the previous iterate (see impose_integrality).
      void
      apply_padm_integrality(PadmProblem& p) const
      {
        const std::vector<Index> cols = certified_integer_primal_cols();
        if (!cols.empty())
          p.impose_integrality(cols);
      }

      void
      ensure_padm_problem()
      {
        if (padm_problem_) return;
        padm_problem_.reset(new PadmProblem(data_, RelaxationMode::LP_LP));
        // same thread count as the host solve: HiGHS has one global thread
        // scheduler and a mismatching LP solve breaks later ones
        padm_problem_->configure_models(IntValue(padm_opts_.threads),
                                         padm_opts_.verbose);
        padm_problem_->build_models();
        apply_padm_integrality(*padm_problem_);
      }

      // Build N distinct PADM problems for the root portfolio (cached). Each
      // solves its subproblems single-threaded (the portfolio uses the cores;
      // per-solve parallelism would oversubscribe).
      void
      ensure_padm_portfolio(int n)
      {
        if (Index(padm_portfolio_problems_.size()) == Index(n)) return;
        padm_portfolio_problems_.clear();
        for (int i = 0; i < n; ++i)
          {
            std::unique_ptr<PadmProblem> p(
              new PadmProblem(data_, RelaxationMode::LP_LP));
            p->configure_models(IntValue(1), false);
            p->build_models();
            apply_padm_integrality(*p);
            padm_portfolio_problems_.push_back(std::move(p));
          }
      }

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
      };

      // Cross-heuristic bus type: the portfolio's shared incumbent, extended
      // with an epoch counter (see shared_incumbent.hpp).  PADM workers and
      // FJ publish improving points here; PADM improvement rounds cut below
      // the bus best, FJ adopts better bus points as seed + cutoff.
      using HeurBus = padm_heuristic::PadmPortfolio::Incumbent;

      void
      heuristics_callback(const HighsCallbackOutput* data_out,
                          HighsCallbackInput* data_in)
      {
        const auto origin = data_out->external_solution_query_origin;
        if (origin == kExternalMipSolutionQueryOriginEvaluateRootNode4)
          {
            // root run: once (a restart re-fires this origin)
            if (heur_root_done_)
              return;
            heur_root_done_ = true;
            stratcut_diag("root", data_out);
            root_best_obj_ = Real(1e300);
            heur_results_.clear();
            // Each peer COMPUTES in isolation (own models / own thread, no
            // data_in access): greedy and rounding overlap the PADM
            // portfolio on side threads, the manager then collects all
            // candidates and injects the best through one setSolution.
            // HBS_GREEDY_PARALLEL=0 forces the side lanes sequential.
            bool parallel = true;
            if (const char* p = std::getenv("HBS_GREEDY_PARALLEL"))
              parallel = std::atoi(p) != 0;
            // Lane plan (j = padm_opts_.threads):
            //   j == 1: sequential -- PADM, then FJ seeded from the best
            //           candidate (fj_root below).
            //   j >= 2: FJ gets its own lane, running from the start:
            //           UNSEEDED until PADM publishes a first incumbent to
            //           the bus, then adopting it as seed + cutoff.  PADM
            //           workers ladder-resume on FJ improvements.
            //   greedy: own lane only at j >= 3 (FJ outranks it at j == 2);
            //           at j == 2 it runs as a filler after FJ's lane ends.
            const bool fj_par = fj_enabled_ && parallel
              && padm_opts_.threads >= 2
              && !(std::getenv("HBS_FJ_PAR")
                   && std::atoi(std::getenv("HBS_FJ_PAR")) == 0);
            const bool greedy_lane = greedy_enabled_
              && (!fj_par || padm_opts_.threads >= 3);
            HeurBus bus;
            const Real fj_cap = fj_time_cap(data_out);
            std::vector<HeurCandidate> cands;
            {
              // silence native PADM solver output; each heuristic records its
              // result, and one aggregated table is printed below.
              CoutSilencer silence;
              std::future<bool> gfut;
              std::future<HeurCandidate> rfut, fjfut;
              greedy_cancel_.store(false);
              if (greedy_lane && parallel)
                gfut = std::async(std::launch::async,
                                  [this, data_out]
                                  { return greedy_compute_root(data_out); });
              if (rounding_enabled_ && parallel)
                rfut = std::async(std::launch::async,
                                  [this, data_out]
                                  { return rounding_compute_root(data_out); });
              if (fj_par)
                {
                  bus.helpers_.fetch_add(1);
                  fjfut = std::async(std::launch::async,
                    [this, data_out, &bus, fj_cap]
                    {
                      HeurCandidate c;
                      try { c = fj_root_bus(data_out, &bus, fj_cap); }
                      catch (const std::exception&) {}
                      bus.helpers_.fetch_sub(1);
                      return c;
                    });
                }

              if (padm_opts_.mode != 0)
                cands.push_back(padm_run_root(
                  data_out, &bus, fj_par ? fj_cap : Real(0),
                  (greedy_lane && parallel ? 1 : 0) + (fj_par ? 1 : 0)));

              if (greedy_lane)
                {
                  bool gfound = false;
                  if (parallel)
                    {
                      // Greedy overlaps PADM for free; cap its TOTAL wall at a
                      // small multiple of PADM's runtime, then cancel -- a
                      // greedy pass much longer than PADM rarely earns its
                      // wall-clock (eil33: 114s greedy for a point worse than
                      // PADM's). Greedy yields valid intermediate points (each
                      // hill-climbing move updates the best-so-far), so a cancel
                      // just returns a less-refined feasible point, never junk.
                      // total = max(HBS_GREEDY_MIN_SECS=2, HBS_GREEDY_PADM_MULT
                      // =1.5 * padm_secs); since greedy already overlapped PADM
                      // (~padm_secs), the remaining grace is total - padm_secs.
                      // The engine's internal cap remains a hard backstop.
                      Real mult = Real(1.5), floor_s = Real(2);
                      if (const char* p = std::getenv("HBS_GREEDY_PADM_MULT"))
                        mult = Real(std::atof(p));
                      if (const char* p = std::getenv("HBS_GREEDY_MIN_SECS"))
                        floor_s = Real(std::atof(p));
                      Real padm_secs = Real(0);
                      for (const auto& r : heur_results_)
                        if (r.name == "padm-root") padm_secs = r.secs;
                      const Real total = std::max(floor_s, mult * padm_secs);
                      const Real grace = std::max(Real(0), total - padm_secs);
                      if (gfut.wait_for(std::chrono::duration<double>(
                              double(grace))) != std::future_status::ready)
                        greedy_cancel_.store(true);
                      try { gfound = gfut.get(); }
                      catch (const std::exception&) { gfound = false; }
                    }
                  else
                    {
                      // sequential still needs a fresh thread: an aux solve
                      // on the engine thread hits the thread-local
                      // scheduler mismatch (see polish_candidate)
                      auto sfut = std::async(std::launch::async,
                        [this, data_out]
                        { return greedy_compute_root(data_out); });
                      try { gfound = sfut.get(); }
                      catch (const std::exception&) { gfound = false; }
                    }
                  cands.push_back(greedy_candidate(gfound));
                }

              if (rounding_enabled_)
                {
                  HeurCandidate rc;
                  if (parallel)
                    {
                      // bounded by the rounding heuristic's own time cap
                      try { rc = rfut.get(); }
                      catch (const std::exception&) {}
                    }
                  else
                    {
                      auto sfut = std::async(std::launch::async,
                        [this, data_out]
                        { return rounding_compute_root(data_out); });
                      try { rc = sfut.get(); }
                      catch (const std::exception&) {}
                    }
                  heur_results_.push_back(
                    {"round-root", rc.found, rc.found ? rc.obj : Real(0),
                     rc.secs});
                  cands.push_back(std::move(rc));

                }

              if (fj_par)
                {
                  HeurCandidate fc;
                  try { fc = fjfut.get(); }
                  catch (const std::exception&) {}
                  heur_results_.push_back(
                    {"fj-root", fc.found, fc.found ? fc.obj : Real(0),
                     fc.secs});
                  cands.push_back(std::move(fc));

                  // greedy filler at j == 2: FJ outranked it off its lane,
                  // but an early FJ exit leaves budget -- spend a short
                  // grace on greedy's completion, cancellable as usual
                  if (greedy_enabled_ && !greedy_lane)
                    {
                      greedy_cancel_.store(false);
                      auto sfut = std::async(std::launch::async,
                        [this, data_out]
                        { return greedy_compute_root(data_out); });
                      Real floor_s = Real(2);
                      if (const char* p = std::getenv("HBS_GREEDY_MIN_SECS"))
                        floor_s = Real(std::atof(p));
                      if (sfut.wait_for(std::chrono::duration<double>(
                              double(floor_s))) != std::future_status::ready)
                        greedy_cancel_.store(true);
                      bool gfound = false;
                      try { gfound = sfut.get(); }
                      catch (const std::exception&) {}
                      cands.push_back(greedy_candidate(gfound));
                    }
                }
              else if (fj_enabled_ && padm_opts_.threads >= 2)
                {
                  // Root FJ is DISABLED at j == 1 (single thread): it would
                  // run serially after PADM for its full budget and, on the
                  // dense KKT model, rarely beats PADM -- pure wall-clock
                  // waste. The time-gated node bursts (fj_run_node) cover the
                  // hard instances instead. At j >= 2 root FJ normally runs in
                  // its own parallel lane (fj_par above, overlapping PADM for
                  // free); this sequential fallback fires only if that lane was
                  // explicitly turned off (HBS_FJ_PAR=0) while still threaded.
                  // FJ seeded at the best candidate with the objective-cutoff
                  // row armed; unseeded it hunts from the root LP point.
                  HeurCandidate fc = fj_root(cands, data_out);
                  // option B, restructured: an fj-root HIT proves the
                  // basin has more to give -- alternate PADM re-solves
                  // and further bursts from it.  A dry fj-root is the
                  // pre-B behavior bit-for-bit (no burst tax).
                  if (fc.found)
                    fj_padm_ladder(fc, data_out, &bus);
                  cands.push_back(std::move(fc));
                }

              // Candidate polish, after ALL lanes have joined (it owns the
              // rounding_ polish instance): decode the side assignment
              // from each found candidate's own (KKT-consistent) point and
              // re-optimize the leader over that face.  LP(sigma) contains
              // the candidate, so this is feasible by construction and can
              // only improve -- the polish frees x where the source
              // heuristic had it pinned.
              if (rounding_enabled_)
                cands.push_back(polish_candidate(cands, data_out));
            }
            inject_best(cands, data_in);
            print_heuristics_table();
            // Tell the MIP display we wrote a log block, so it re-prints the
            // tree-table header afterwards (section break) -- see
            // queryExternalSolution. Only when the table actually printed.
            data_in->user_printed_log = !heur_results_.empty();
          }
        else if (origin == kExternalMipSolutionQueryOriginDive)
          {
            if (std::getenv("HBS_PADM_DEBUG"))
              std::cout << "[padm-node-debug] node query, published size="
                        << data_out->mip_solution.size() << "\n";
            stratcut_diag("node", data_out);
            // Warm-up gate for ALL node heuristics (PADM re-solve / rounding
            // polish / FJ burst): hold off until the search has run past
            // HBS_NODE_HEUR_START (default 5s). Easy instances finish inside
            // the warm-up and never pay; only genuinely hard instances, still
            // running after it, get node-level heuristic effort.
            Real node_heur_start = Real(5);
            if (const char* s = std::getenv("HBS_NODE_HEUR_START"))
              node_heur_start = Real(std::atof(s));
            if (!node_heur_off_ && heur_clock(data_out) >= node_heur_start)
              {
                node_heur_ran_this_call_ = false;
                node_heur_improved_this_call_ = false;
                padm_run_node(data_out, data_in);
                round_run_node(data_out, data_in);
                fj_run_node(data_out, data_in);
                // Hard-stop bookkeeping: only genuine RUNS (past each
                // heuristic's budget/backoff/dedup guards) count toward the
                // dry streak; a callback where all three were skipped is not a
                // "dry pass".  An improvement resets the streak.
                if (node_heur_dry_max_ > Count(0) && node_heur_ran_this_call_)
                  {
                    if (node_heur_improved_this_call_)
                      node_heur_dry_streak_ = Count(0);
                    else if (++node_heur_dry_streak_ >= node_heur_dry_max_)
                      {
                        node_heur_off_ = true;
                        std::cout << "[node-heur] no improvement in "
                                  << node_heur_dry_streak_
                                  << " consecutive node passes -- disabling "
                                     "node heuristics for the rest of the "
                                     "solve\n";
                      }
                  }
              }
          }
      }

      // Node-level rounding: decode sigma from the published node LP point
      // (argmin -- branching has already pinned many pair sides at nodes,
      // so the decode is well supported there) and polish against the
      // GLOBAL model; a feasible polish below the incumbent is a global
      // improvement (the node point is only the sigma source, so no
      // subtree-validity concern).  Budgeted like padm_run_node: cumulative
      // wall pool, exponential backoff after dry runs, and a sigma dedup so
      // revisiting the same face never pays a second LP.
      void
      round_run_node(const HighsCallbackOutput* data_out,
                     HighsCallbackInput* data_in)
      {
        if (!rounding_enabled_ || !round_nodes_enabled_)
          return;
        if (Dimension(data_out->mip_solution.size())
            != ::highs::bilevel::util::hgs_num_vars(model_))
          return;  // no point published for this dive
        const Real pool = Real(0.05) * padm_opts_.bnb_time_limit;
        if (round_node_secs_ >= pool || node_heur_pool_exhausted())
          return;
        if ((++round_node_seen_ % round_node_backoff_) != 0)
          return;
        if (!rounding_)
          rounding_.reset(new rounding::BilevelRounding(
            model_, compl_pairs_, compl_row_pairs_,
            compl_at_upper_, compl_bound_val_));

        // sigma dedup BEFORE paying the LP (decode-only, engine thread ok)
        const std::string key = rounding_->decode_key(data_out->mip_solution);
        if (!round_node_sigmas_.insert(key).second)
          return;
        node_heur_ran_this_call_ = true;  // committed to a real LP run

        Real cap = Real(1);
        if (const char* s = std::getenv("HBS_ROUND_NODE_SECS"))
          cap = Real(std::atof(s));
        cap = std::max(Real(0.1),
          std::min(cap, std::min(pool - round_node_secs_,
            padm_opts_.bnb_time_limit - heur_clock(data_out))));

        const auto t0 = std::chrono::steady_clock::now();
        // fresh thread: aux solves must not run on the engine thread
        // (thread-local scheduler mismatch; see polish_candidate)
        auto fut = std::async(std::launch::async,
          [this, data_out, cap]
          { return rounding_->run(data_out->mip_solution, cap,
                                  /*kkt_consistent=*/true); });
        bool found = false;
        try { found = fut.get(); }
        catch (const std::exception&) {}
        const Real secs = det_effort()
          ? cap  // deterministic: charge the cap, not the measured wall
          : std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - t0).count();
        round_node_secs_ += secs;
        ++round_node_runs_;

        const Real ub = data_out->mip_primal_bound;
        const bool have_ub = std::fabs(ub) < Real(1e30);
        const bool improved = found
          && (!have_ub
              || rounding_->best_obj()
                   < ub - Real(1e-6) * std::max(Real(1), std::fabs(ub)));
        bool injected = false;
        if (improved)
          {
            const RealVector& full = rounding_->best_full();
            injected = data_in->setSolution(HighsInt(full.size()),
                                            full.data())
                       == HighsStatus::kOk;
          }
        if (injected)
          {
            node_heur_improved_this_call_ = true;
            round_node_backoff_ = Count(1);
            round_node_nonimp_ = Count(0);
            std::cout << "[round-node] run " << round_node_runs_
                      << ": improved incumbent to "
                      << rounding_->best_obj() << " (" << secs
                      << "s, pool " << round_node_secs_ << "/" << pool
                      << "s)\n";
          }
        else if (++round_node_nonimp_ >= Count(2))
          {
            // self-throttle: repeated dry runs double the skip cadence
            round_node_backoff_ = std::min(Count(64),
                                           round_node_backoff_ * Count(2));
            round_node_nonimp_ = Count(0);
          }
      }

      // Node-level FJ burst: seed a short pair-aware Feasibility Jump walk
      // from the published node LP point (branching has pinned pair sides,
      // so it is a well-supported basin), polish, and inject any strict
      // global improvement. The node point is only a seed -- FJ + polish
      // certify a fresh globally feasible bilevel point -- so no
      // subtree-validity concern, same as round_run_node. Budgeted
      // identically (cumulative wall pool, exponential backoff on dry runs,
      // node-pattern dedup). Inline on the engine thread; the FJ loop and
      // its polish LPs run on a fresh thread (scheduler rule). Reuses the
      // root FJ engine/polisher, which are idle by node time (the root
      // lanes joined before the B&B began diving).
      void
      fj_run_node(const HighsCallbackOutput* data_out,
                  HighsCallbackInput* data_in)
      {
        if (!fj_nodes_enabled_)
          return;
        // (Warm-up time gate is applied once for all node heuristics in the
        // Dive-origin handler; see HBS_NODE_HEUR_START.)
        if (Dimension(data_out->mip_solution.size())
            != ::highs::bilevel::util::hgs_num_vars(model_))
          return;  // no point published for this dive
        const Real pool = Real(0.05) * padm_opts_.bnb_time_limit;
        if (fj_node_secs_ >= pool || node_heur_pool_exhausted())
          return;
        if ((++fj_node_seen_ % fj_node_backoff_) != 0)
          return;
        ensure_fj();

        // Node-pattern dedup BEFORE paying the burst (decode-only, engine
        // thread ok): revisiting the same pinned face never pays twice.
        const std::string key =
          fj_polisher_->decode_key(data_out->mip_solution);
        if (!fj_node_sigmas_.insert(key).second)
          return;
        node_heur_ran_this_call_ = true;  // committed to a real FJ burst

        Real cap = Real(1);
        if (const char* s = std::getenv("HBS_FJ_NODE_SECS"))
          cap = Real(std::atof(s));
        cap = std::max(Real(0.1),
          std::min(cap, std::min(pool - fj_node_secs_,
            padm_opts_.bnb_time_limit - heur_clock(data_out))));

        // Arm the cutoff at the current incumbent so any FJ hit is a strict
        // improvement (mirrors fj_root's `inc`).
        const Real ub = data_out->mip_primal_bound;
        const bool have_ub = std::fabs(ub) < Real(1e30);
        const Real inc = have_ub ? ub : Real(1e300);

        const auto t0 = std::chrono::steady_clock::now();
        RealVector seed = data_out->mip_solution;
        auto fut = std::async(std::launch::async,
          [this, &seed, inc, cap]
          { return fj_->run(seed, inc, *fj_polisher_, cap); });
        bool found = false;
        try { found = fut.get(); }
        catch (const std::exception&) {}
        const Real secs = det_effort()
          ? cap  // deterministic: charge the cap (see round_run_node)
          : std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - t0).count();
        fj_node_secs_ += secs;
        ++fj_node_runs_;

        const bool improved = found
          && (!have_ub
              || fj_->best_obj()
                   < ub - Real(1e-6) * std::max(Real(1), std::fabs(ub)));
        bool injected = false;
        if (improved)
          {
            const RealVector& full = fj_->best_full();
            injected = data_in->setSolution(HighsInt(full.size()),
                                            full.data())
                       == HighsStatus::kOk;
          }
        if (injected)
          {
            node_heur_improved_this_call_ = true;
            fj_node_backoff_ = Count(1);
            fj_node_nonimp_ = Count(0);
            std::cout << "[fj-node] run " << fj_node_runs_
                      << ": improved incumbent to " << fj_->best_obj()
                      << " (" << secs << "s, pool " << fj_node_secs_
                      << "/" << pool << "s)\n";
          }
        else if (++fj_node_nonimp_ >= Count(2))
          {
            fj_node_backoff_ = std::min(Count(64),
                                        fj_node_backoff_ * Count(2));
            fj_node_nonimp_ = Count(0);
          }
      }

      // A candidate is only worth injecting if it is integral on the KKT
      // model's integer columns (SD-exact binarized leader, MIP-LP integer
      // upper level).  setSolution kOk merely means "recorded": the real
      // feasibility check runs later in HighsMipSolverData::solutionFeasible,
      // which REJECTS a fractional point with a log warning and no signal
      // back here -- so an unchecked fractional candidate silently consumes
      // the single injection and every feasible candidate behind it is lost
      // (seen live: PADM's fractional-leader point blocking round-root's
      // feasible one on rndgraph-25).  Duals are never integer, so a partial
      // xy vector covers every integer column it needs to.
      bool
      point_integral(const RealVector& v) const
      {
        const HighsLp& lp = model_.getLp();
        if (lp.integrality_.empty())
          return true;
        const Real tol = Real(1e-6);
        for (Index j = 0; j < Index(lp.integrality_.size()) &&
                          j < Index(v.size()); ++j)
          {
            if (lp.integrality_[j] == HighsVarType::kContinuous)
              continue;
            if (std::fabs(v[j] - std::round(v[j])) > tol)
              return false;
          }
        return true;
      }

      bool
      candidate_integral(const HeurCandidate& c) const
      {
        return point_integral(c.full.empty() ? c.xy : c.full);
      }

      // Manager injection: try candidates best-objective-first until one
      // passes the injection gates; setSolution is called exactly once.
      // Fractional candidates are skipped up front (candidate_integral) --
      // downstream would reject them after the slot is already spent.  The
      // injected lane is recorded for the report table's "used" star.
      void
      inject_best(std::vector<HeurCandidate>& cands,
                  HighsCallbackInput* data_in)
      {
        std::sort(cands.begin(), cands.end(),
                  [](const HeurCandidate& a, const HeurCandidate& b)
                  { return a.obj < b.obj; });
        for (const HeurCandidate& c : cands)
          {
            if (!c.found)
              continue;
            if (!candidate_integral(c))
              continue;
            bool injected;
            if (!c.full.empty())
              injected = data_in->setSolution(HighsInt(c.full.size()),
                                              c.full.data())
                         == HighsStatus::kOk;
            else
              injected = inject_padm_point(c.xy, c.duals, data_in, c.tag);
            if (injected)
              {
                root_best_obj_ = c.obj;
                // "[round-root]" -> "round-root" (table row name)
                injected_heur_ = c.tag;
                if (injected_heur_.size() >= 2 &&
                    injected_heur_.front() == '[' &&
                    injected_heur_.back() == ']')
                  injected_heur_ =
                    injected_heur_.substr(1, injected_heur_.size() - 2);
                return;
              }
          }
      }

      // Polish every found candidate: assemble its full KKT vector, decode
      // sigma from it (argmin -- exact on a KKT-consistent point) and solve
      // LP(sigma); keep the best strict improvement over the incumbent
      // candidate set.  Main thread, after all compute futures.
      HeurCandidate
      polish_candidate(const std::vector<HeurCandidate>& cands,
                       const HighsCallbackOutput* data_out)
      {
        HeurCandidate pc;
        pc.tag = "[round-polish]";
        // The improvement bar only counts INTEGRAL candidates: a fractional
        // one (uninjectable, see candidate_integral) carries a relaxation-
        // grade objective that would block recording the feasible point its
        // own polish produces -- exactly the case where the polish lane is
        // most valuable.  With no integral candidate the bar is +inf and any
        // feasible polish is kept.
        Real best_obj = Real(1e300);
        bool any_found = false;
        for (const auto& c : cands)
          if (c.found)
            {
              any_found = true;
              if (candidate_integral(c))
                best_obj = std::min(best_obj, c.obj);
            }
        if (!any_found)
          return pc;
        if (!rounding_)
          rounding_.reset(new rounding::BilevelRounding(
            model_, compl_pairs_, compl_row_pairs_,
            compl_at_upper_, compl_bound_val_));

        Real cap = Real(5);
        if (const char* s = std::getenv("HBS_ROUND_SECS"))
          cap = Real(std::atof(s));
        cap = std::max(Real(1),
          std::min(cap, padm_opts_.bnb_time_limit - heur_clock(data_out)));

        const auto t0 = std::chrono::steady_clock::now();
        for (const auto& c : cands)
          {
            if (!c.found)
              continue;
            const RealVector vec = c.full.empty()
              ? assemble_kkt_solution(c.xy, c.duals)
              : c.full;
            // NEVER solve an aux Highs on the engine's thread: its
            // thread-local scheduler handle is the engine's j-thread
            // executor and a threads=1 instance errors against it
            // ("global scheduler has already been initialized").  A fresh
            // thread gets its own thread-local executor (this is also why
            // the greedy/rounding async lanes are safe).
            auto fut = std::async(std::launch::async,
              [&] { return rounding_->run(vec, cap,
                                          /*kkt_consistent=*/true); });
            bool ok = false;
            try { ok = fut.get(); }
            catch (const std::exception&) {}
            if (!ok)
              continue;
            const Real obj = rounding_->best_obj();
            const Real tol =
              Real(1e-6) * std::max(Real(1), std::fabs(best_obj));
            // only worth keeping when it strictly improves on everything
            // already found (its source face optimum included)
            if (obj < best_obj - tol && obj < pc.obj)
              {
                pc.found = true;
                pc.obj = obj;
                pc.full = rounding_->best_full();
              }
          }
        pc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        heur_results_.push_back(
          {"round-polish", pc.found, pc.found ? pc.obj : Real(0), pc.secs});
        return pc;
      }

      Real
      fj_time_cap(const HighsCallbackOutput* data_out) const
      {
        Real cap = Real(2);
        if (const char* s = std::getenv("HBS_FJ_SECS"))
          cap = Real(std::atof(s));
        return std::max(Real(0.5),
          std::min(cap, padm_opts_.bnb_time_limit - heur_clock(data_out)));
      }

      void
      ensure_fj()
      {
        // FJ owns its polish instance: its lane runs concurrently with the
        // rounding lane, and BilevelRounding mutates its polish model's
        // bounds per run -- sharing would race
        if (!fj_polisher_)
          fj_polisher_.reset(new rounding::BilevelRounding(
            model_, compl_pairs_, compl_row_pairs_,
            compl_at_upper_, compl_bound_val_));
        if (!fj_)
          fj_.reset(new fj::FjHeuristic(model_, compl_pairs_,
                                         compl_row_pairs_,
                                         compl_at_upper_,
                                         compl_bound_val_));
      }

      // Pair-aware FJ bus lane (j >= 2): runs from the start of the root
      // phase on its own thread, UNSEEDED (root LP point) until PADM
      // publishes a first incumbent to the bus, which it adopts as seed +
      // cutoff; its own certified improvements are published back so PADM
      // improvement rounds cut below them and ladder-resumes fire.
      HeurCandidate
      fj_root_bus(const HighsCallbackOutput* data_out, HeurBus* bus,
                  Real cap)
      {
        HeurCandidate fc;
        fc.tag = "[fj-root]";
        const auto t0 = std::chrono::steady_clock::now();
        ensure_fj();

        RealVector seed;
        if (Dimension(data_out->mip_solution.size())
            == ::highs::bilevel::util::hgs_num_vars(model_))
          seed = data_out->mip_solution;

        const Index n_duals = data_.ll_num_primal_constraints
          + data_.ll_num_var_with_lb + data_.ll_num_var_with_ub;
        auto publish = [this, bus, n_duals](Real obj, const RealVector& f)
        {
          RealVector xy(f.begin(), f.begin() + data_.num_primal_vars);
          RealVector duals(f.begin() + first_dual_var_idx_,
                            f.begin() + first_dual_var_idx_ + n_duals);
          bus->publish(obj, xy, duals);
        };
        auto snapshot = [this, bus](long& seen, Real& obj,
                                    RealVector& full) -> bool
        {
          const long e = bus->epoch_.load(std::memory_order_acquire);
          if (e == seen)
            return false;
          seen = e;
          Real ub;
          RealVector s1, s2;
          if (!bus->best(ub, s1, s2)
              || Index(s1.size()) < data_.num_primal_vars)
            return false;
          obj = ub;
          full = assemble_kkt_solution(s1, s2);
          return true;
        };

        bool found = false;
        try
          {
            found = fj_->run(seed, Real(1e300), *fj_polisher_, cap,
                             publish, snapshot);
          }
        catch (const std::exception&) {}
        fc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        if (found)
          {
            fc.found = true;
            fc.obj = fj_->best_obj();
            fc.full = fj_->best_full();
          }
        return fc;
      }

      // Pair-aware FJ root run (sequential, j == 1): seed at the best found
      // candidate (cutoff armed -> any hit is a strict improvement) or,
      // with no candidate, at the root LP point hunting a first incumbent.
      // Main thread orchestration; the FJ loop and its polish LPs run on a
      // fresh thread (scheduler rule).
      HeurCandidate
      fj_root(const std::vector<HeurCandidate>& cands,
              const HighsCallbackOutput* data_out)
      {
        HeurCandidate fc;
        fc.tag = "[fj-root]";
        const auto t0 = std::chrono::steady_clock::now();

        const HeurCandidate* best = nullptr;
        for (const auto& c : cands)
          if (c.found && (!best || c.obj < best->obj))
            best = &c;
        RealVector seed;
        Real inc = Real(1e300);
        if (best)
          {
            seed = best->full.empty()
              ? assemble_kkt_solution(best->xy, best->duals)
              : best->full;
            inc = best->obj;
          }
        else if (Dimension(data_out->mip_solution.size())
                 == ::highs::bilevel::util::hgs_num_vars(model_))
          seed = data_out->mip_solution;

        ensure_fj();
        const Real cap = fj_time_cap(data_out);

        auto fut = std::async(std::launch::async,
          [this, &seed, inc, cap]
          { return fj_->run(seed, inc, *fj_polisher_, cap); });
        bool found = false;
        try { found = fut.get(); }
        catch (const std::exception&) {}
        fc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        if (found)
          {
            fc.found = true;
            fc.obj = fj_->best_obj();
            fc.full = fj_->best_full();
          }
        heur_results_.push_back(
          {"fj-root", fc.found, fc.found ? fc.obj : Real(0), fc.secs});
        return fc;
      }

      // Option B, restructured (2026-07-16): the serial fj-root run IS the
      // first burst -- seeded at the best candidate with the cutoff armed
      // and self-limiting via the stall exit.  fj-root is a pre-B
      // component, so a dry run leaves pre-B behavior bit-for-bit: the
      // former standalone first burst (whose dry runs taxed every easy
      // instance ~0.5 s, +18% sgm total time, and whose nothing-to-gain
      // dual-bound gate proved vacuous -- the root bound is still unlifted
      // when heuristics fire) is gone.  Only an fj-root HIT, which proves
      // the basin has more to give, buys the coupling ladder: PADM
      // re-solves warm from the FJ point under the tighter objective cut
      // (with the B+ per-pair penalty weights from FJ's bump profile),
      // a further burst hunts from the improved basin, and the loop
      // repeats until either side comes back dry.  Mutates `fc` (the
      // [fj-root] candidate) in place when the ladder improves it.
      void
      fj_padm_ladder(HeurCandidate& fc,
                     const HighsCallbackOutput* data_out, HeurBus* bus)
      {
        if (padm_opts_.mode == 0)
          return;   // PADM disabled: nothing to alternate with
        bool enabled = true;
        if (const char* b = std::getenv("HBS_FJ_BURST"))
          enabled = std::atoi(b) != 0;
        if (!enabled || fc.full.empty())
          return;
        Real burst_secs = Real(0.5);
        if (const char* s = std::getenv("HBS_FJ_BURST_SECS"))
          burst_secs = Real(std::atof(s));
        int max_rounds = 4;
        if (const char* s = std::getenv("HBS_FJ_BURST_MAX"))
          max_rounds = std::atoi(s);
        // root-time tax cap: cumulative burst wall stays under this
        // fraction of the remaining B&B time, so ladder bursts only run
        // where they are effectively free (replicates at TL 45: root
        // gains did not survive the tree search losing 7-25% of its time)
        Real burst_frac = Real(0.02);
        if (const char* s = std::getenv("HBS_FJ_BURST_FRAC"))
          burst_frac = Real(std::atof(s));
        // B+: hand FJ's learned per-pair difficulty profile (cumulative
        // GLS bump counts) to PADM as per-pair penalty weights for the
        // re-solves.  HBS_PADM_PW=0 keeps the re-solves uniform.
        bool pw_enabled = true;
        if (const char* s = std::getenv("HBS_PADM_PW"))
          pw_enabled = std::atoi(s) != 0;
        Real pw_cap = Real(10);
        if (const char* s = std::getenv("HBS_PADM_PW_CAP"))
          pw_cap = std::max(Real(1), Real(std::atof(s)));
        const Index n_duals = data_.ll_num_primal_constraints
          + data_.ll_num_var_with_lb + data_.ll_num_var_with_ub;
        bool pw_set = false;
        auto apply_fj_weights = [&]() {
          if (!pw_enabled) return;
          // fold both pair kinds onto the shared dual index space
          // (dual column - first_dual_var_idx_ = 2nd-model variable)
          std::vector<Real> cnt(n_duals, Real(0));
          std::vector<char> covered(n_duals, 0);
          const auto& cb = fj_->bump_counts_cpair();
          for (size_t k = 0; k < cb.size(); ++k)
            {
              const Index d = compl_pairs_[k].second - first_dual_var_idx_;
              if (d >= 0 && d < n_duals)
                { cnt[d] += cb[k]; covered[d] = 1; }
            }
          const auto& rb = fj_->bump_counts_rpair();
          for (size_t k = 0; k < rb.size(); ++k)
            {
              const Index d = compl_row_pairs_[k].second
                - first_dual_var_idx_;
              if (d >= 0 && d < n_duals)
                { cnt[d] += rb[k]; covered[d] = 1; }
            }
          Real mean = Real(0), maxc = Real(0);
          Index ncov = 0;
          for (Index i = 0; i < n_duals; ++i)
            if (covered[i])
              {
                mean += cnt[i];
                maxc = std::max(maxc, cnt[i]);
                ++ncov;
              }
          if (ncov == 0 || maxc <= Real(0))
            return;   // no signal: stay on the uniform path
          mean /= Real(ncov);
          // self-normalizing: mean weight ~1 keeps the penalty ramp
          // semantics comparable to the uniform run
          RealVector w(n_duals, Real(1));
          for (Index i = 0; i < n_duals; ++i)
            if (covered[i])
              w[i] = std::min(pw_cap, std::max(Real(1) / pw_cap,
                (Real(1) + cnt[i]) / (Real(1) + mean)));
          pw_set = padm_problem_->set_penalty_weights(w);
          if (pw_set && std::getenv("HBS_FJ_DEBUG"))
            std::fprintf(stderr,
              "[padm-pw] weights set: %d duals covered, max count %g, "
              "mean %g\n", int(ncov), double(maxc), double(mean));
        };
        ensure_padm_problem();
        ensure_fj();

        const auto t0 = std::chrono::steady_clock::now();
        auto elapsed = [&] {
          return std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - t0).count();
        };
        // one root budget for the whole heuristic phase: the same cap
        // PADM's own run used, minus what the serial heuristics already
        // spent (their rows are all recorded by this point)
        Real time_cap = padm_opts_.time_limit;
        if (time_cap <= Real(0))
          time_cap = Real(0.1) * padm_opts_.bnb_time_limit;
        time_cap = std::min(time_cap,
          padm_opts_.bnb_time_limit - heur_clock(data_out));
        for (const auto& r : heur_results_)
          time_cap -= r.secs;

        Real best = fc.obj;
        RealVector best_full = fc.full;
        RealVector xy, duals;   // set when a p2 re-solve wins the round
        int improved = 0;
        Real burst_spent = Real(0);
        for (int round = 0; round < max_rounds; ++round)
          {
            // PADM re-solve from the current FJ basin (the ladder is
            // entered holding a hit), cut below its value
            const Real left = time_cap - elapsed();
            if (left < Real(0.5))
              break;
            apply_fj_weights();
            PadmSolver p2(*padm_problem_);
            if (bus)
              p2.set_shared_incumbent(bus);
            typename PadmSolver::Options o2;
            o2.time_limit(IntValue(std::max(Real(1), left)))
              .max_iteration(IntValue(padm_opts_.max_iteration))
              .initial_penalty_param(padm_ladder_penalty_)
              .terminate_first_feasible(padm_opts_.mode == 1)
              .objective_cut(padm_opts_.mode == 3)
                  .compute_hpr_bound(false)
              .strong_duality_error_tol(Real(1e-8));
            if (!best_full.empty())
              {
                RealVector bxy(best_full.begin(),
                                best_full.begin() + data_.num_primal_vars);
                p2.warmstart_1st(bxy);
              }
            try { p2.solve(o2); }
            catch (const std::exception&) { break; }
            const RealVector p_xy = p2.primal_solution();
            const RealVector& p_d = p2.incumbent_solution_2nd();
            if (p2.best_upper_bound()
                  < best - Real(1e-6) * std::max(Real(1), std::fabs(best))
                && Index(p_xy.size()) >= data_.num_primal_vars
                && Index(p_d.size()) == n_duals)
              {
                best = p2.best_upper_bound();
                xy = p_xy;
                duals = p_d;
                best_full.clear();
                ++improved;
              }
            // else: the next burst continues from the burst point; the
            // sigma dedup makes it explore new faces, not replay

            const Real used = elapsed();
            const Real b_secs = std::min(burst_secs, time_cap - used);
            if (b_secs < Real(0.25))
              break;
            if (burst_frac > Real(0))
              {
                // heur_clock, not running_time: under HBS_DETERMINISTIC the
                // admission budgets are tick-denominated, and a wall-clock
                // read here would let machine speed decide whether a burst
                // fires (and thus reshape the tree).
                const Real bnb_left = padm_opts_.bnb_time_limit
                  - heur_clock(data_out) - used;
                if (burst_spent + b_secs > burst_frac * bnb_left)
                  {
                    if (std::getenv("HBS_FJ_DEBUG"))
                      std::fprintf(stderr,
                        "[fj-burst] gated: budget (%.2fs + %.2fs > "
                        "%.0f%% of %.1fs left)\n",
                        double(burst_spent), double(b_secs),
                        double(100 * burst_frac), double(bnb_left));
                    break;
                  }
              }
            const RealVector seed = best_full.empty()
              ? assemble_kkt_solution(xy, duals) : best_full;
            const Real inc = best;
            // fresh thread for the burst (scheduler rule)
            const auto burst_t0 = std::chrono::steady_clock::now();
            auto fut = std::async(std::launch::async,
              [this, &seed, inc, b_secs]
              { return fj_->run(seed, inc, *fj_polisher_, b_secs); });
            bool hit = false;
            try { hit = fut.get(); }
            catch (const std::exception&) {}
            burst_spent += std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - burst_t0).count();
            if (!hit)
              break;   // FJ dry: the alternation has converged
            ++improved;
            best = fj_->best_obj();
            best_full = fj_->best_full();
            if (bus)
              {
                RealVector bxy(best_full.begin(),
                                best_full.begin() + data_.num_primal_vars);
                RealVector bd(best_full.begin() + first_dual_var_idx_,
                               best_full.begin() + first_dual_var_idx_
                                 + n_duals);
                bus->publish(best, bxy, bd);
              }
          }
        // the PADM instance is persistent (node runs reuse it):
        // leave it on the uniform path
        if (pw_set)
          padm_problem_->clear_penalty_weights();
        if (improved > 0)
          {
            fc.obj = best;
            // The candidate now carries the LADDER's point, not fj-root's:
            // retag so an injection stars the fj-burst row (whose printed
            // objective is what the B&B received), not the stale fj-root
            // row.
            fc.tag = "[fj-burst]";
            if (best_full.empty())
              {
                fc.full.clear();
                fc.xy = std::move(xy);
                fc.duals = std::move(duals);
              }
            else
              fc.full = std::move(best_full);
            heur_results_.push_back({"fj-burst", true, best, elapsed()});
          }
      }

      // Rounding compute step (thread-safe: reads data_out / model_ /
      // the pair lists, owns its polish LP; never touches data_in, model_
      // mutably, or heur_results_ -- the manager records the result).
      HeurCandidate
      rounding_compute_root(const HighsCallbackOutput* data_out)
      {
        HeurCandidate c;
        c.tag = "[round-root]";
        const auto t0 = std::chrono::steady_clock::now();
        if (Dimension(data_out->mip_solution.size())
            != ::highs::bilevel::util::hgs_num_vars(model_))
          return c;  // no root point published
        if (!rounding_)
          rounding_.reset(new rounding::BilevelRounding(
            model_, compl_pairs_, compl_row_pairs_,
            compl_at_upper_, compl_bound_val_));

        Real cap = Real(5);
        if (const char* s = std::getenv("HBS_ROUND_SECS"))
          cap = Real(std::atof(s));
        cap = std::max(Real(1),
          std::min(cap, padm_opts_.bnb_time_limit - heur_clock(data_out)));

        c.found = rounding_->run(data_out->mip_solution, cap);
        if (c.found)
          {
            c.obj = rounding_->best_obj();
            c.full = rounding_->best_full();
          }
        c.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        return c;
      }

      // Diagnostic (HBS_STRATCUT_DIAG): report the strategy-value family cut
      // violation at the LP solution the fork publishes (KKT root LP, then a
      // capped number of node LPs).  violation > 0 at a point means a family
      // cut is violated there -- i.e. re-separating the family at that point
      // (dynamically / at nodes) would tighten the bound; ~0 everywhere means
      // the family is at its closure and a richer family is needed.
      void
      stratcut_diag(const char* where, const HighsCallbackOutput* data_out)
      {
        if (!std::getenv("HBS_STRATCUT_DIAG"))
          return;
        if (Dimension(data_out->mip_solution.size()) < data_.num_primal_vars)
          return;
        if (std::string(where) == "node" && sc_diag_nodes_ >= 20)
          return;
        bool structured = false;
        const Real viol = strategy_cuts::family_cut_violation(
          model_, data_, data_out->mip_solution, structured);
        if (!structured)
          {
            if (sc_diag_nodes_ == 0)
              std::cout << "[stratcut-diag] family not present on this "
                           "instance\n";
            sc_diag_nodes_ = 21;   // suppress further prints
            return;
          }
        std::cout << "[stratcut-diag] " << where
                  << " LP obj=" << data_out->objective_function_value
                  << " family-cut violation=" << viol
                  << (viol > Real(1e-6) ? "  (UNDER-SEPARATED)"
                                        : "  (at closure)") << "\n";
        if (std::string(where) == "node") ++sc_diag_nodes_;
      }

      HeurCandidate
      padm_run_root(const HighsCallbackOutput* data_out, HeurBus* bus,
                    Real ladder_secs, int reserved_lanes)
      {
        HeurCandidate cand;
        cand.tag = "[padm-root]";
        if (Dimension(data_out->mip_solution.size()) != ::highs::bilevel::util::hgs_num_vars(model_))
          return cand;  // no root point available

        const Index n_duals = data_.ll_num_primal_constraints
          + data_.ll_num_var_with_lb + data_.ll_num_var_with_ub;
        RealVector root_duals(n_duals);
        for (Index k = 0; k < n_duals; ++k)
          root_duals[k] = data_out->mip_solution[first_dual_var_idx_ + k];
        RealVector root_primals(data_.num_primal_vars);
        for (Index v = 0; v < data_.num_primal_vars; ++v)
          root_primals[v] = data_out->mip_solution[v];

        // Scale-aware penalty: several doublings above the standalone
        // start (default 1), balanced against the objective scales.  It
        // buys fast feasibility (crushes the complementarity products
        // immediately) at the cost of freezing the first basin the warm
        // seed sits in.  Measured 2026-08-09 (root-only probes, 95
        // mixed-integer + 45 interdiction-family instances): opening LOW
        // instead reaches far better basins on interdiction-type models
        // (rndgraph root gaps 411%->0.7%, 1338%->13.5%) and is neutral-to
        // -better on 93/95 mixed-integer instances; its one failure mode
        // is a cheap, detectable stall (see the retry below).  So the
        // root run opens at the standalone value 1 and keeps the
        // scale-aware value as the fallback; a user -Q value pins both.
        const bool user_penalty = padm_opts_.initial_penalty > Real(0);
        Real penalty_auto = Real(0);
        if (!user_penalty)
          {
            Real ul_scale = Real(0);
            for (Count p = 0; p < data_.cu.num_nonzeros(); ++p)
              ul_scale = std::max(ul_scale, std::fabs(data_.cu.value(p)));
            for (Count p = 0; p < data_.du.num_nonzeros(); ++p)
              ul_scale = std::max(ul_scale, std::fabs(data_.du.value(p)));
            Real ll_scale = Real(0);
            for (Count p = 0; p < data_.dl.num_nonzeros(); ++p)
              ll_scale = std::max(ll_scale, std::fabs(data_.dl.value(p)));
            penalty_auto = Real(64) * std::max(Real(1), ul_scale)
              / std::max(Real(1), ll_scale);
          }
        Real penalty0 = user_penalty ? padm_opts_.initial_penalty : Real(1);
        // Node runs keep the scale-aware start: their re-seeds are node LP
        // vertices deep in the tree, genuinely near-complementary, where
        // the low-penalty ramp would only stall (the original rationale
        // holds there; only the ROOT probes justified the low open).
        padm_penalty0_ = user_penalty ? penalty0 : penalty_auto;
        // fj_padm_ladder re-solves warmstart from an FJ-improved point, a
        // root-like basin search -- unlike node re-seeds they want the
        // penalty that actually opened the root run, not the scale-aware
        // node value; updated below if the stall rescue fires.
        padm_ladder_penalty_ = penalty0;

        Real time_cap = padm_opts_.time_limit;
        if (time_cap <= Real(0))
          time_cap = Real(0.1) * padm_opts_.bnb_time_limit;
        time_cap = std::max(Real(1),
          std::min(time_cap,
                   padm_opts_.bnb_time_limit - heur_clock(data_out)));

        const auto padm_t0 = std::chrono::steady_clock::now();

        // --- Parallel PADM portfolio (threads>1): run n_workers diversified
        // instances concurrently, sharing a global incumbent; each worker's
        // improvement rounds cut against the portfolio-wide best. ---
        // Portfolio default-on (HBS_PADM_PORTFOLIO=0 opts out); engages only
        // with >1 thread.
        bool portfolio_enabled = true;
        if (const char* pf = std::getenv("HBS_PADM_PORTFOLIO"))
          portfolio_enabled = std::atoi(pf) != 0;
        // Reserve threads for the concurrently running side lanes (greedy,
        // FJ), so side-lanes + portfolio(j - reserved) = j threads total.
        const int n_workers = std::max(
            1, int(padm_opts_.threads) - reserved_lanes);
        if (n_workers > 1 && portfolio_enabled)
          {
            // node-level PADM (fired later during the search) reuses the
            // persistent single instance, so build it here too.
            ensure_padm_problem();
            ensure_padm_portfolio(n_workers);
            using Portfolio = padm_heuristic::PadmPortfolio;
            HeurBus& shared = *bus;
            std::vector<typename Portfolio::Entry> entries(n_workers);
            for (int i = 0; i < n_workers; ++i)
              {
                // Diversify by worker over three INDEPENDENT binary axes, one
                // per bit of the worker index, so the first eight workers are
                // pairwise distinct by construction:
                //
                //   bit 0 (i%2)      penalty: low open / scale-aware
                //   bit 1 ((i/2)%2)  seed side: configured / flipped
                //   bit 2 ((i/4)%2)  ipm init: configured / toggled
                //
                // The fourth slot used to run a box trust region, dropped with
                // the localization feature (188-instance A/B: no wins, several
                // losses).  Replacing it with a plain seed flip made worker 3
                // byte-identical to worker 1 -- same seed side, same ipm, and
                // both odd so the same penalty -- silently costing a core; the
                // bit decomposition removes that whole class of collision.
                // Both axes TOGGLE rather than assign, so the workers stay
                // distinct when the user has already flipped the default (e.g.
                // HBS_PADM_IPM=1 previously collapsed worker 2 onto worker 0).
                const bool seed_primal = ((i / 2) % 2) ? !padm_opts_.seed_primal
                                                       : padm_opts_.seed_primal;
                const bool ipm = ((i / 4) % 2) ? !padm_opts_.ipm_init
                                               : padm_opts_.ipm_init;
                // penalty axis: even workers open low (better basins on
                // interdiction-type models), odd workers keep the
                // scale-aware start (the stall-proof fast-feasibility
                // fallback); a forced -Q value pins every worker.
                const Real worker_penalty = user_penalty ? penalty0
                  : ((i % 2) ? penalty_auto : Real(1));
                entries[i].problem = padm_portfolio_problems_[i].get();
                entries[i].options
                  .time_limit(IntValue(time_cap))
                  .max_iteration(IntValue(padm_opts_.max_iteration))
                  .initial_penalty_param(worker_penalty)
                  .terminate_first_feasible(padm_opts_.mode == 1)
                  .objective_cut(padm_opts_.mode == 3)
                  .ipm_init(ipm)
                  .compute_hpr_bound(false)
                  .strong_duality_error_tol(Real(1e-8));
                if (seed_primal)
                  entries[i].seed = [root_primals](typename Portfolio::Heur& h)
                    { h.warmstart_1st(root_primals); };
                else
                  entries[i].seed = [root_duals](typename Portfolio::Heur& h)
                    { h.warmstart_2nd(root_duals); };
              }
            Portfolio::run(entries, shared, double(ladder_secs));

            const Real padm_secs = std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - padm_t0).count();
            // read under the bus mutex: the FJ lane may still be publishing
            Real ub;
            RealVector s1, s2;
            const bool have_incumbent = shared.best(ub, s1, s2)
              && Index(s1.size()) >= data_.num_primal_vars
              && Index(s2.size()) == n_duals;
            heur_results_.push_back(
              {"padm-root", have_incumbent, have_incumbent ? ub : Real(0),
               padm_secs});
            if (!have_incumbent) return cand;
            cand.found = true;
            cand.obj   = ub;
            cand.secs  = padm_secs;
            cand.xy    = std::move(s1);
            cand.duals = std::move(s2);
            return cand;
          }

        // persistent: the value-function cut loop may have built the
        // instance already, and node runs re-invoke PADM on it, so all
        // later solves warm-start off the existing bases
        ensure_padm_problem();
        // the retry constructs a fresh solver (PadmHeuristic::reset runs
        // only in the constructor -- a second solve() on the same object
        // would inherit the stall counters that caused the give-up)
        std::unique_ptr<PadmSolver> padm_up(new PadmSolver(*padm_problem_));
        typename PadmSolver::Options padm_options;
        padm_options
          .time_limit(IntValue(time_cap))
          .max_iteration(IntValue(padm_opts_.max_iteration))
          .initial_penalty_param(penalty0)
          .terminate_first_feasible(padm_opts_.mode == 1)
          .objective_cut(padm_opts_.mode == 3)
          .ipm_init(padm_opts_.ipm_init)
          // bounding is the B&B host's job
          .compute_hpr_bound(false)
          // the fork's addIncumbent tests each pair side against the MIP
          // feasibility tolerance and the lin_sd row absorbs the full
          // strong-duality error, so only near-exact KKT points survive
          .strong_duality_error_tol(Real(1e-8));
        const auto padm_attempt = [&](PadmSolver& p) {
          // serial path feeds the bus too: improvements publish
          // incrementally so a parallel FJ lane can adopt them the moment
          // they exist
          if (bus)
            p.set_shared_incumbent(bus);
          if (padm_opts_.seed_primal)
            p.warmstart_1st(root_primals);
          else
            p.warmstart_2nd(root_duals);
          p.solve(padm_options);
        };
        const auto padm_root_giveup = [&] {
          const Real padm_secs = std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - padm_t0).count();
          heur_results_.push_back({"padm-root", false, Real(0), padm_secs});
          return cand;
        };
        try
          {
            padm_attempt(*padm_up);
            // Low-open stall fallback: at the low opening penalty the
            // warm-seeded iterate can fail to move at all; the stall
            // escalation then jumps to the max penalty and gives up after
            // ~10 iterations without a point (measured: xuLarge1000-2/-10).
            // Rerun once from the scale-aware start -- the pre-change
            // behavior -- within the leftover budget whenever the low
            // open didn't produce a point, whatever the exact give-up
            // status (MAX_PENALTY_PARAM_REACHED is the measured signature,
            // but any other no-incumbent exit is just as worth the retry;
            // the rescue_cap check below already skips it once there's no
            // time left to matter).
            if (!user_penalty && padm_up->best_upper_bound() >= Real(1e40))
              {
                // The failed attempt poisoned the persistent instance:
                // re-solving on it at the scale-aware penalty reproduces
                // the stall (warm simplex) or hits numerical trouble
                // (barrier, or after clearSolver) -- all measured -- so
                // rebuild the problem outright.  The rescue is exactly
                // the pre-change scale-aware run and gets the full
                // original cap: rebuild + first cold MIP solve already
                // exceed typical leftovers on the largest instances
                // (measured: half-cap rescues finished 0 iterations).
                // Only stall instances pay the overrun (~1.5x cap total),
                // clamped against the remaining B&B budget; the rebuild
                // also hands node-level PADM a clean instance.
                const Real elapsed = std::chrono::duration<Real>(
                  std::chrono::steady_clock::now() - padm_t0).count();
                const Real rescue_cap = std::min(time_cap,
                  padm_opts_.bnb_time_limit - heur_clock(data_out) - elapsed);
                if (std::getenv("HBS_PADM_DEBUG"))
                  std::cerr << "[padm-root-dbg] stall give-up detected after "
                            << elapsed << "s, rescue at penalty="
                            << penalty_auto << " cap=" << rescue_cap << "s\n";
                if (rescue_cap >= Real(1))
                  {
                    padm_options
                      .initial_penalty_param(penalty_auto)
                      .time_limit(IntValue(rescue_cap));
                    // Build the replacement instance locally and only
                    // adopt it once fully built: if the rebuild throws
                    // (e.g. bad_alloc on the largest models), the old
                    // padm_problem_ must stay valid rather than end up
                    // null, or node-level PADM is silently disabled for
                    // the rest of the B&B search.
                    std::unique_ptr<PadmProblem> fresh(
                      new PadmProblem(data_, RelaxationMode::LP_LP));
                    fresh->configure_models(IntValue(padm_opts_.threads),
                                             padm_opts_.verbose);
                    fresh->build_models();
                    apply_padm_integrality(*fresh);
                    padm_problem_ = std::move(fresh);
                    padm_up.reset(new PadmSolver(*padm_problem_));
                    padm_attempt(*padm_up);
                    padm_ladder_penalty_ = penalty_auto;
                  }
              }
          }
        catch (const highs::bilevel::util::DefaultException&)
          {
            return padm_root_giveup();
          }
        catch (const std::exception&)
          {
            return padm_root_giveup();
          }
        PadmSolver& padm = *padm_up;
        if (std::getenv("HBS_PADM_DEBUG"))
          std::cerr << "[padm-root-dbg] iters=" << padm.iteration()
                    << " penalty_updates=" << padm.penalty_updates()
                    << " improvement_rounds=" << padm.improvement_rounds()
                    << " exit=" << PadmSolver::exit_msg(padm.status_code())
                    << "\n";

        const Real padm_secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - padm_t0).count();
        RealVector xy = padm.primal_solution();
        RealVector duals = padm.incumbent_solution_2nd();
        bool have_incumbent = padm.best_upper_bound() < Real(1e40)
          && Index(xy.size()) >= data_.num_primal_vars
          && Index(duals.size()) == n_duals;
        heur_results_.push_back(
          {"padm-root", have_incumbent,
           have_incumbent ? padm.best_upper_bound() : Real(0), padm_secs});
        if (!have_incumbent)
          return cand;
        // option B (FJ-burst basin hopping) moved to fj_padm_ladder: it now
        // fires only off a serial fj-root HIT, so PADM's own candidate step
        // carries no burst logic (and no dry-burst tax)
        cand.found = true;
        cand.obj   = padm.best_upper_bound();
        cand.secs  = padm_secs;
        cand.xy    = std::move(xy);
        cand.duals = std::move(duals);
        return cand;
      }

      // Greedy compute step (thread-safe: reads data_out and data_, solves
      // its own follower LP, writes only into greedy_; never touches data_in
      // or model_).  Safe to run concurrently with PADM's root portfolio.
      // Threshold is the host primal bound only; the final best-of decision
      // against PADM's injected objective happens in the inject step.
      bool
      greedy_compute_root(const HighsCallbackOutput* data_out)
      {
        if (!greedy_)
          return false;
        if (Index(data_out->mip_solution.size()) < data_.num_primal_vars)
          return false;

        const Real ub = data_out->mip_primal_bound;
        const Real incumbent =
          (std::fabs(ub) < Real(1e30)) ? ub : Real(1e300);

        std::vector<Real> leader(data_.ul_num_primal_vars, Real(0));
        for (Index v = 0; v < data_.ul_num_primal_vars; ++v)
          leader[v] = data_out->mip_solution[v];

        const Real cap = std::max(Real(1),
          std::min(Real(0.05) * padm_opts_.bnb_time_limit,
                   padm_opts_.bnb_time_limit - heur_clock(data_out)));
        const auto t0 = std::chrono::steady_clock::now();
        const bool found = greedy_->run(leader, incumbent, cap, &greedy_cancel_);
        greedy_secs_ = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        return found;
      }

      // Greedy candidate step (main thread, after the compute future):
      // record its result and package the point for the manager.  Resolves
      // the LL dual-sign convention against strong duality.
      HeurCandidate
      greedy_candidate(bool found)
      {
        HeurCandidate c;
        c.tag = "[greedy-root]";
        c.secs = greedy_secs_;
        if (!greedy_)
          return c;
        const Real obj = found ? greedy_->best_obj() : Real(0);
        heur_results_.push_back({"greedy-root", found, obj, greedy_secs_});
        if (!found)
          return c;

        RealVector xy(greedy_->best_primal().begin(),
                       greedy_->best_primal().end());
        RealVector duals(greedy_->best_duals().begin(),
                          greedy_->best_duals().end());
        RealVector duals_neg(duals);
        for (Real& d : duals_neg) d = -d;
        const RealVector& d =
          std::fabs(strong_duality_residual(xy, duals)) <=
          std::fabs(strong_duality_residual(xy, duals_neg))
            ? duals : duals_neg;

        c.found = true;
        c.obj   = obj;
        c.xy    = std::move(xy);
        c.duals = (&d == &duals) ? std::move(duals) : std::move(duals_neg);
        return c;
      }

      // Node-level PADM: re-invoked on the persistent instance from the LP
      // point the fork publishes every node_freq-th open node (Dive origin).
      // Budgeted: one cumulative wall-clock pool (5% of the B&B limit), a
      // tight iteration cap, and exponential backoff after non-improving
      // runs. The objective cut pinned to the incumbent makes every accepted
      // point an improvement, and it is now the ONLY restriction a node run
      // applies: the node-pattern localization that used to fix the node
      // point's complementarity pattern here was removed 2026-08-10 after a
      // 188-instance A/B measured it byte-identical to plain.  With it went
      // the never-recover policy and the catch-block unrestrict, so nothing
      // a node run does can leave the shared persistent instance restricted.
      // Anything added here that CAN must restore that property itself.
      void
      padm_run_node(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in)
      {
        if (padm_opts_.node_freq <= 0 || !padm_problem_)
          return;
        if (Dimension(data_out->mip_solution.size()) != ::highs::bilevel::util::hgs_num_vars(model_))
          return;  // no point published for this dive
        const Real pool = Real(0.05) * padm_opts_.bnb_time_limit;
        if (padm_node_secs_ >= pool || node_heur_pool_exhausted())
          return;
        if ((++padm_node_seen_ % padm_node_backoff_) != 0)
          return;
        node_heur_ran_this_call_ = true;  // committed to a real PADM re-solve

        const Index n_duals = data_.ll_num_primal_constraints
          + data_.ll_num_var_with_lb + data_.ll_num_var_with_ub;
        // node_duals is consumed only by the non-default dual seed side
        // (its other consumer, the node-pattern localization, was removed),
        // so build it lazily instead of on every cadence fire
        RealVector node_duals;
        if (!padm_opts_.seed_primal)
          {
            node_duals.resize(n_duals);
            for (Index k = 0; k < n_duals; ++k)
              node_duals[k] = data_out->mip_solution[first_dual_var_idx_ + k];
          }
        RealVector node_primals(data_.num_primal_vars);
        for (Index v = 0; v < data_.num_primal_vars; ++v)
          node_primals[v] = data_out->mip_solution[v];

        // pin the objective cut to the incumbent: any point PADM finds
        // below it is an improvement by construction
        const Real ub = data_out->mip_primal_bound;
        const bool have_ub = std::fabs(ub) < Real(1e30);
        if (have_ub)
          padm_problem_->add_or_update_objective_cut(
            ub - Real(1e-4) * std::max(Real(1), std::fabs(ub)));

        const auto padm_t0 = std::chrono::steady_clock::now();
        PadmNodeSolver padm(*padm_problem_);
        typename PadmNodeSolver::Options padm_options;
        // The wall-clock budget this run would have got.  max_iteration(20)
        // bounds the alternations, but the time limit is frequently the
        // binding stop (measured: simply removing it cost interdiction45-3
        // +24% time and +72% nodes), so deterministic mode must REPLACE it
        // with an equivalent budget rather than drop it -- the same seconds
        // converted to synthetic ticks, which is what PADM then stops on.
        const Real padm_budget_secs = std::max(Real(1),
          std::min(pool - padm_node_secs_,
                   padm_opts_.bnb_time_limit - heur_clock(data_out)));
        padm_options
          .time_limit(IntValue(padm_budget_secs))
          .tick_limit(det_effort()
            ? padm_budget_secs * det_ticks_per_sec()
            : Real(0))
          .max_iteration(IntValue(20))
          .initial_penalty_param(padm_penalty0_)
          .terminate_first_feasible(false)
          .objective_cut(false)
          .compute_hpr_bound(false)
          .strong_duality_error_tol(Real(1e-8));
        if (padm_opts_.seed_primal)
          padm.warmstart_1st(node_primals);
        else
          padm.warmstart_2nd(node_duals);
        try
          {
            CoutSilencer silence;   // hide native PADM solver output
            padm.solve(padm_options);
          }
        catch (const std::exception&)
          {
            // Charge the pool anyway.  Before DefaultException derived from
            // std::exception this catch was dead and the throw killed the
            // solve; now it fires, and returning without charging would let a
            // persistently-throwing node PADM burn wall time at every cadence
            // fire while never draining the pool that is meant to stop it.
            // Capped at this run's budget: ticks_used() is
            // synthetic_ticks() - ticks_resume_, and ticks_resume_ is only
            // set inside resume().  A throw from configure()/build_models()
            // therefore leaves it 0 and would charge the PERSISTENT problem's
            // entire cumulative tick history for one failed run.  The cap
            // keeps the charge to what this run could possibly have cost.
            const Real failed_raw = det_effort()
              ? Real(padm.ticks_used()) / det_ticks_per_sec()
              : std::chrono::duration<Real>(
                  std::chrono::steady_clock::now() - padm_t0).count();
            const Real failed_secs =
              std::max(Real(0), std::min(failed_raw, padm_budget_secs));
            padm_node_secs_ += failed_secs;
            ++padm_node_runs_;
            return;
          }

        // Charge the pool the work this run actually did, converted to the
        // seconds the pool is denominated in.  A flat nominal charge was
        // tried first and was badly wrong: real node-PADM runs cost ~5e-4 s,
        // so charging 1 s each drained the 15 s pool after a handful of runs
        // (10 runs -> 6) and changed the search far more than the
        // nondeterminism it was meant to remove.  ticks_used() is measured,
        // proportional to real cost, and reproducible.
        const Real padm_secs = det_effort()
          ? Real(padm.ticks_used()) / det_ticks_per_sec()
          : std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - padm_t0).count();
        padm_node_secs_ += padm_secs;
        ++padm_node_runs_;

        const RealVector xy = padm.primal_solution();
        const RealVector& duals = padm.incumbent_solution_2nd();
        const bool improved = padm.best_upper_bound() < Real(1e40)
          && (!have_ub || padm.best_upper_bound() < ub)
          && Index(xy.size()) >= data_.num_primal_vars
          && Index(duals.size()) == n_duals;
        bool injected = false;
        if (improved)
          injected = inject_padm_point(xy, duals, data_in, "[padm-node]");
        if (injected)
          {
            node_heur_improved_this_call_ = true;
            padm_node_backoff_ = Count(1);
            padm_node_nonimp_ = Count(0);
            std::cout << "[padm-node] run " << padm_node_runs_
                      << ": improved incumbent to " << padm.best_upper_bound()
                      << " (" << padm_secs << "s, pool "
                      << padm_node_secs_ << "/" << pool << "s)\n";
          }
        else if (++padm_node_nonimp_ >= Count(2))
          {
            // self-throttle: repeated dry runs double the skip cadence
            padm_node_backoff_ = std::min(Count(64),
                                           padm_node_backoff_ * Count(2));
            padm_node_nonimp_ = Count(0);
          }
      }

      // Strong-duality residual of a (primal xy, LL-dual duals) pair:
      // b^T lambda - lb^T lambda_lb + ub^T lambda_ub - (Cx)^T lambda - d_l^T y.
      // Zero at an exact bilevel point; also used to resolve the sign
      // convention of externally computed duals (e.g. the greedy heuristic).
      Real
      strong_duality_residual(const RealVector& xy,
                                const RealVector& duals) const
      {
        Real sd_error = Real(0);
        for (Count p = 0; p < data_.b.num_nonzeros(); ++p)
          {
            const Index pos =
              data_.b.index(p) - data_.ul_num_primal_constraints;
            sd_error += data_.b.value(p) * duals[pos];
          }
        for (Index p = 0; p < data_.ll_num_var_with_lb; ++p)
          sd_error -= ::highs::bilevel::util::hgs_lb(model_, data_.ll_var_with_lb_idxs[p])
            * duals[data_.ll_num_primal_constraints + p];
        for (Index p = 0; p < data_.ll_num_var_with_ub; ++p)
          sd_error += ::highs::bilevel::util::hgs_ub(model_, data_.ll_var_with_ub_idxs[p])
            * duals[data_.ll_num_primal_constraints
                    + data_.ll_num_var_with_lb + p];
        for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
          sd_error -= data_.C.value(p)
            * duals[data_.C.row(p) - data_.ul_num_primal_constraints]
            * xy[data_.C.col(p)];
        for (Count p = 0; p < data_.dl.num_nonzeros(); ++p)
          sd_error -= data_.dl.value(p) * xy[data_.dl.index(p)];
        return sd_error;
      }

      // Shared injection tail: sd-error gate for the lin_sd row, assembly,
      // and the user-solution handoff. Returns true when the point was
      // handed to HiGHS.
      bool
      inject_padm_point(const RealVector& xy, const RealVector& duals,
                          HighsCallbackInput* data_in, const char* tag)
      {
        // Integer columns (SD-exact binarized linking vars; MIP-LP later):
        // a fractional point would pass setSolution -- kOk means "recorded",
        // not "feasible" -- and be rejected later by solutionFeasible with
        // no signal back here.  Worse, at node level the phantom success
        // RESET the PADM backoff, locking node-PADM at maximum cadence for
        // zero contribution.  Gate here so every PADM injection path (root
        // fallback + padm-node) reports failure honestly and throttles.
        if (!point_integral(xy))
          {
            std::cout << tag << " point fractional on the model's integer "
                      << "columns; skipping injection\n";
            return false;
          }

        RealVector sol = assemble_kkt_solution(xy, duals);

        // The lin_sd VI row (-R) absorbs the strong-duality error of the
        // point: with the z auxiliaries at their exact products the row
        // residual equals -sd_error, so a not-quite-exact point would be
        // rejected by the row feasibility check anyway -- skip it early.
        if (has_lin_sd_)
          {
            const Real sd_error = strong_duality_residual(xy, duals);
            if (std::fabs(sd_error) > Real(5e-7))
              {
                std::cout << tag << " point not exact enough for the "
                          << "lin_sd row (sd error " << sd_error
                          << "); skipping injection\n";
                return false;
              }
          }

        HighsStatus status =
          data_in->setSolution(HighsInt(sol.size()), sol.data());
        if (status != HighsStatus::kOk)
          {
            std::cout << tag << " HiGHS rejected the solution vector\n";
            return false;
          }
        return true;
      }

      // Assemble a full KKT-space point from a PADM (primal, dual) pair:
      // primal block and dual block are direct copies; explicit slack
      // columns and lin_sd z auxiliaries follow from their defining rows.
      RealVector
      assemble_kkt_solution(const RealVector& xy, const RealVector& duals)
      {
        RealVector sol(::highs::bilevel::util::hgs_num_vars(model_), Real(0));
        for (Index v = 0; v < data_.num_primal_vars; ++v)
          sol[v] = xy[v];
        const Index n_duals = data_.ll_num_primal_constraints
          + data_.ll_num_var_with_lb + data_.ll_num_var_with_ub;
        for (Index k = 0; k < n_duals; ++k)
          sol[first_dual_var_idx_ + k] = duals[k];

        // HBS_SD_EXACT fired: there are no complementarity slack columns to
        // fill (add_complementarity_pairs()'s sd_exact_mode_ early-out), so
        // instead fill the u_v McCormick columns directly from the incoming
        // xy/duals -- no LP solve, no side model (see add_exact_sd_row()).
        if (sd_exact_mode_)
          {
            for (Index r = 0; r < (Index) sd_exact_links_by_row_.size(); ++r)
              {
                const SdExactLink& link = sd_exact_links_by_row_[r];
                if (link.u_col < 0) continue;
                sol[link.u_col] = std::max(Real(0), duals[r] - link.M * xy[link.x_col]);
              }
          }
        else
          {
            // No slack columns exist (bound pairs sit on y directly), so
            // nothing lies between the duals and the z block.
            // z auxiliaries of the linearized SD VI: z_p = lambda_p * (C_p x)
            if (has_lin_sd_)
              for (Count p = 0; p < data_.C.num_nonzeros(); ++p)
                {
                  const Index pos =
                    data_.C.row(p) - data_.ul_num_primal_constraints;
                  const Index zc = z_col(pos);
                  if (zc < 0) continue;   // link carries no z column
                  sol[zc] +=
                    duals[pos] * data_.C.value(p) * xy[data_.C.col(p)];
                }
          }

        return sol;
      }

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
      Index first_aux_var_idx_;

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
      bool sd_corners_ready_ = false;       // vi_* filled by prepare_sd_corners
      Count compl_dominated_ = 0;   // C1 facets skipped as dominated by A2
      bool sd_template_installed_ = false;        // z-free SD projected-cut template
      // Retained SD bound refiner (also handed to templates as the base
      // interface); see ~KktReformulation.
      std::shared_ptr<SdExprBoundRefiner> sd_refiner_;

      Count lambda_obbt_skipped_ = 0;          // max-lambda LPs avoided
      Count lambda_derived_count_ = 0;         // rows with a closed-form ub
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
      Real root_best_obj_ = Real(1e300);   // best obj injected this root cb
      // Table row name of the candidate inject_best actually injected
      // (empty: nothing injected).  Drives the "used" star -- which used to
      // mark the LOWEST OBJECTIVE, so an uninjectable fractional candidate
      // could outshine the feasible point the solver really received.
      std::string injected_heur_;
      Real greedy_secs_ = Real(0);         // wall time of the last greedy run
      // Cooperative cancel for the concurrent greedy root run: set once PADM
      // has finished and greedy has had its grace period, so a greedy pass much
      // longer than PADM is abandoned instead of blocking the callback.
      std::atomic<bool> greedy_cancel_{false};
      std::unique_ptr<GreedyHeuristic> greedy_;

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

      // Shared hard-stop for ALL node heuristics (padm/round/fj-node).  On
      // most instances the node heuristics never improve the incumbent (repo
      // measurement: +1 solve in a 59-instance family) yet each keeps burning
      // its 5%-of-TL wall pool, adding several seconds of pure overhead (and,
      // historically, mis-charged to "root heuristics").  After
      // node_heur_dry_max_ CONSECUTIVE Dive callbacks in which at least one
      // node heuristic actually ran but NONE improved the incumbent, latch
      // them all off for the rest of the solve.  Conservative by design: it
      // never fires before a run has had its chance, so it cannot pre-empt an
      // instance where the node heuristics eventually do find the incumbent.
      // HBS_NODE_HEUR_DRY_MAX=0 opts out (never latch off).
      bool  node_heur_off_ = false;             // latched off for the solve
      Count node_heur_dry_streak_ = Count(0);   // consecutive dry Dive passes
      bool  node_heur_ran_this_call_ = false;   // any heuristic ran this call
      bool  node_heur_improved_this_call_ = false;  // any injected this call
      Count node_heur_dry_max_ = [] {
        const char* s = std::getenv("HBS_NODE_HEUR_DRY_MAX");
        return Count(s ? std::max(0, std::atoi(s)) : 8);
      }();
      // COMBINED wall-budget cap across all three node heuristics: a single
      // shared pool (fraction of the B&B time limit) instead of 5% each.  This
      // is the hard bound on node-heuristic overhead; the per-heuristic 5%
      // pools remain as a secondary per-engine guard.  On interKP the node
      // PADM finds the optimal incumbent in its first ~1ms run, so a small
      // combined pool keeps that early win while capping the dry-run tax.
      // HBS_NODE_HEUR_POOL_FRAC=0 opts out (falls back to the per-heuristic
      // 5% pools + the dry-streak latch alone).
      Real node_heur_pool_frac_ = [] {
        const char* s = std::getenv("HBS_NODE_HEUR_POOL_FRAC");
        return Real(s ? std::max(0.0, std::atof(s)) : 0.02);
      }();
      // --- Deterministic effort accounting (HBS_DETERMINISTIC=1) ---------
      // Node-heuristic admission is normally driven by the wall clock, which
      // makes the whole solve irreproducible: how often a heuristic gets to
      // run depends on machine speed, each run can change the incumbent, and
      // the tree diverges from there.  (Measured: with ASLR disabled, a
      // pinned CPU and an idle machine, 2AP05-1 still explored 2-3 distinct
      // trees; disabling the node PADM heuristic made it bit-reproducible.)
      //
      // In deterministic mode the same budgets are driven by cumulative
      // simplex WORK instead -- HighsCallbackOutput::synthetic_ticks, i.e.
      // HFactor's count_pivot*20 + count_entry*10 -- converted to
      // second-equivalents so every existing constant keeps its meaning.
      //
      // Work, not iteration count, because per-iteration cost varies hugely
      // with model size.  Measured over 8 instances spanning 100..1800 rows:
      //     LP iterations/s   max/min 39.5x   (CV 0.65)
      //     synthetic ticks/s max/min  3.0x   (CV 0.40)
      // so ticks track wall time about 13x better.  The residual 3x is a
      // documented tolerance, not exactness: a budget calibrated to T seconds
      // is T within roughly that factor across model classes.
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

      void
      print_heuristics_table()
      {
        if (heur_results_.empty())
          return;
        const std::ios_base::fmtflags f = std::cout.flags();
        const std::streamsize p = std::cout.precision();
        std::cout << "Root heuristics\n";
        std::cout << "  " << std::left << std::setw(14) << "heuristic"
                  << std::right << std::setw(14) << "objective"
                  << std::setw(10) << "time(s)" << "  used\n";
        std::cout << std::fixed << std::setprecision(4);
        // The star marks the candidate the manager actually INJECTED (the
        // one the B&B received as first incumbent), not the lowest
        // objective: an uninjectable fractional candidate can carry a
        // relaxation-grade objective no feasible point beats.
        for (const auto& h : heur_results_)
          {
            std::cout << "  " << std::left << std::setw(14) << h.name
                      << std::right << std::setw(14);
            if (h.has_obj) std::cout << h.obj; else std::cout << "--";
            std::cout << std::setw(10) << h.secs << "  "
                      << (h.name == injected_heur_ ? "*" : "")
                      << "\n";
          }
        std::cout.flags(f);
        std::cout.precision(p);
      }

      // Heuristics fire-count summary, printed right after HiGHS's solving
      // report so it reads as one more report section. Lists every heuristic
      // that ran and how many times -- root heuristics fire once each (from
      // heur_results_), node heuristics accumulate run counts. Supersedes the
      // old one-line [node-heuristics] block. Quiet when nothing fired.
      void
      print_heuristics_summary() const
      {
        std::vector<std::pair<std::string, long long>> rows;
        for (const auto& h : heur_results_)
          rows.push_back({h.name, 1});
        if (padm_node_runs_)
          rows.push_back({"padm-node", (long long)padm_node_runs_});
        if (round_node_runs_)
          rows.push_back({"round-node", (long long)round_node_runs_});
        if (fj_node_runs_)
          rows.push_back({"fj-node", (long long)fj_node_runs_});
        if (rows.empty()) return;
        long long total = 0;
        for (const auto& r : rows) total += r.second;
        std::cout << "  Heuristics        " << total << "\n";
        for (const auto& r : rows)
          std::cout << "                    " << r.second << " (" << r.first
                    << ")\n";
      }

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
