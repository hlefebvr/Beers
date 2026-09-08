// -----------------------------------------------------------------------------
/// @file
/// @brief  Warm-basis dynamic refiner for the SD projected-cut expr bounds
///         (max C_i x over the HPR relaxation), handed to the lazy SD
///         separator via HighsLp::HighsSdTemplate::refiner.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_SD_EXPR_BOUND_REFINER_CCT
#define HIGHS_BILEVEL_SD_EXPR_BOUND_REFINER_CCT 1

#include <atomic>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <future>
#include <limits>
#include <mutex>
#include <set>
#include <thread>
#include <utility>
#include <vector>

// HiGHS types (Highs, HighsLp::HighsSdBoundRefiner, postsolve affine maps)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-parameter"
#include "Highs.h"
#pragma clang diagnostic pop

#include <bilevel/data/env_flag.hpp>

namespace highs::bilevel
{
  namespace core
  {
    // Warm-basis dynamic refiner for the SD expr bounds (max C_i x over
    // the HPR relaxation).  Handed to consumers via
    // HighsLp::HighsSdTemplate::refiner and called only when the true
    // bilinear SD gap at the LP point is violated but the box-bound cut is
    // still slack, ranked by McCormick slack, under a per-call budget.
    // (The projected-cut separator that drove it is deleted; the
    // exact-SD/aggregate paths still consume the refined bounds.)  Solves run on the wrapper's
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

      // Relative safety margin applied to EVERY refined OBBT bound (loosen
      // upper bounds up, lower bounds down) so it stays a RIGOROUS bound under
      // FP/LP noise; applied at the SOURCE because the bound feeds the cut RHS,
      // propagate=true OBBT facts, and the persisted node boxes.  Default
      // 1e-9; HBS_SD_MARGIN overrides (0 = razor-tight, unsound, A/B only).
      // (rationale + the miblp_20_20_50 incident: docs/separation_model_presolve.md)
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
        // Skip fully-done links (pure queue churn).  The done flags live
        // under mu_, held across whole bound-LP solves -- an enqueue must
        // NEVER block behind one, so probe with try_lock and skip the
        // optimization (not the enqueue) when mu_ is busy.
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
        if (::highs::bilevel::util::hbs_env_on("HIGHS_SD_PROJ_STATS", false) &&
            bg_items_)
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
        static const int iter_cap =
          ::highs::bilevel::util::hbs_env_int("HIGHS_SD_REFINE_ITERS", 2000);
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
        // Reused member scratch (all solveDir calls run under mu_): avoids a
        // fresh dense num_col allocation per bound LP; assign() keeps the
        // capacity across calls.
        std::vector<double>& c = obj_buf_;
        c.assign((std::size_t)n, 0.0);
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
        static const bool diag =
          ::highs::bilevel::util::hbs_env_on("HIGHS_SD_REFINE_DIAG", false);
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
      // solveDir's dense objective scratch (guarded by mu_ like every solve)
      std::vector<double> obj_buf_;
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
  } // namespace core
} // namespace highs::bilevel

#endif
