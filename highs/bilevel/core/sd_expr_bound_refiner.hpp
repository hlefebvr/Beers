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

#include <cstdio>
#include <cstdlib>
#include <future>
#include <limits>
#include <mutex>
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

      // Retire the refiner.  Idempotent.  Called by the destructor AND by
      // the owning KktReformulation's destructor: the bound LPs run on the
      // owner's side models, so a template shared_ptr copy that outlives
      // the owner must never solve on dangling Highs instances.
      void shutdown()
      {
        {
          std::lock_guard<std::mutex> guard(mu_);
          if (stop_) return;
          stop_ = true;
        }
        // Barrier: a synchronous refine* call through a surviving template
        // copy may still hold mu_ and be solving on the owner's models.
        // Taking mu_ once here guarantees it has finished before the owner
        // (and its models) go away; later calls see stop_ and return their
        // cached values without touching model_/dual_model_.
        { std::lock_guard<std::mutex> guard(mu_); }
      }

      ~SdExprBoundRefiner() override { shutdown(); }

    private:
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
      // solveDir's dense objective scratch (guarded by mu_ like every solve)
      std::vector<double> obj_buf_;
      mutable std::mutex mu_;
      // liveness guard: set by shutdown(), read by every synchronous
      // refine* path under mu_ before it touches model_/dual_model_
      bool stop_ = false;
    };
  } // namespace core
} // namespace highs::bilevel

#endif
