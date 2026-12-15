// -----------------------------------------------------------------------------
/// @file
/// @brief  KktHeuristics bodies that host user-defined heuristics: the
///         context and sink classes, the services, run_user_heuristic and
///         the separation-round and node schedules (see kkt_heuristics.h
///         and bilevel_heuristic.h).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------


#include <beers/core/kkt_heuristics.h>

#include <beers/data/aux_lp.h>
#include <beers/util/log_layout.hpp>

// kSolutionSource* -- the lane letters an injected candidate reports with.
#include "mip/HighsMipSolverData.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <atomic>
#include <future>
#include <iomanip>
#include <limits>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

#include <beers/util/env_flag.hpp>
#include <beers/data/instance_data.h>
#include <beers/data/model_ops.h>
#include <beers/core/bilevel_greedy.h>
#include <beers/core/bilevel_rounding.h>
#include <beers/padm/padm_reformulation.h>
#include <beers/padm/padm_heuristic.h>
#include "beers/util/det_effort.hpp"
#include "beers/mip/root_primal.hpp"

namespace beers
{
  namespace core
  {
      // ---- user-defined heuristics (bilevel_heuristic.h) -------------------
      //
      // The context and the sink are plain objects built per CALL by
      // run_user_heuristic (which, as a KktHeuristics member, reads the
      // reformulation through its view and hands them pointers): they
      // die with the call, which is the "do not retain" contract of the
      // public header.

      namespace
      {
        using UserPair = BilevelHeuristicContext::Pair;

        class UserHeurContext final : public BilevelHeuristicContext
        {
        public:
          const InstanceData* data = nullptr;
          const Highs* model = nullptr;
          int n_kkt = 0;
          int first_dual = 0;
          const std::vector<UserPair>* col_pairs = nullptr;
          const std::vector<UserPair>* row_pairs_v = nullptr;
          const std::vector<double>* eff_lb = nullptr;   // null: model bounds
          const std::vector<double>* eff_ub = nullptr;
          const HighsCallbackOutput* d = nullptr;        // null: no call data
          HeuristicCallPoint cp = HeuristicCallPoint::kRoot;
          int depth = 0;
          double cap = 0.0;          // own wall cap, seconds from t0
          double wall_left = 0.0;    // -t deadline, seconds from t0
          double effort = 0.0;
          bool det = false;
          std::chrono::steady_clock::time_point t0;
          // (leader, budget, tick mode, out: effort used)
          std::function<FollowerResponse(const std::vector<double>&, double,
                                         bool, double*)>
            fr;
          // BEERS_DETERMINISTIC: the call's DETERMINISTIC account, in effort
          // seconds -- the cap, drawn down by the solver's own work for this
          // call (follower_response LPs, certification LPs), never by the
          // user's wall time.  Mutable: the services charge it.
          mutable double effort_left = 0.0;

          HeuristicCallPoint call_point() const override { return cp; }
          int node_depth() const override { return depth; }
          const InstanceData& instance() const override { return *data; }
          int num_kkt_cols() const override { return n_kkt; }
          int first_dual_col() const override { return first_dual; }
          const std::vector<UserPair>& column_pairs() const override
          { return *col_pairs; }
          const std::vector<UserPair>& row_pairs() const override
          { return *row_pairs_v; }
          const std::vector<double>& lp_point() const override
          {
            static const std::vector<double> none;
            return d && int(d->mip_solution.size()) == n_kkt
              ? d->mip_solution : none;
          }
          const std::vector<double>& alt_lp_point() const override
          {
            static const std::vector<double> none;
            return d && int(d->mip_solution_alt.size()) == n_kkt
              ? d->mip_solution_alt : none;
          }
          double incumbent_objective() const override
          {
            return d && std::fabs(d->mip_primal_bound) < 1e30
              ? d->mip_primal_bound
              : std::numeric_limits<double>::infinity();
          }
          double dual_bound() const override
          {
            return d && std::fabs(d->mip_dual_bound) < 1e30
              ? d->mip_dual_bound
              : -std::numeric_limits<double>::infinity();
          }
          bool has_valid_bounds() const override { return eff_lb != nullptr; }
          double col_lower(int j) const override
          {
            if (j < 0 || j >= n_kkt) return -kHighsInf;
            return eff_lb ? (*eff_lb)[j] : model->getLp().col_lower_[j];
          }
          double col_upper(int j) const override
          {
            if (j < 0 || j >= n_kkt) return kHighsInf;
            return eff_ub ? (*eff_ub)[j] : model->getLp().col_upper_[j];
          }
          bool is_integer(int j) const override
          {
            const HighsLp& lp = model->getLp();
            return j >= 0 && j < int(lp.integrality_.size())
              && lp.integrality_[j] != HighsVarType::kContinuous;
          }
          double elapsed() const
          {
            return std::chrono::duration<double>(
              std::chrono::steady_clock::now() - t0).count();
          }
          double time_left() const override
          {
            if (det) return std::max(0.0, effort_left);
            return std::max(0.0, std::min(cap, wall_left) - elapsed());
          }
          bool should_stop() const override
          { return time_left() <= 0.0 || deadline_left() <= 0.0; }
          // Wall seconds left before the -t deadline, whatever the cap.
          double deadline_left() const
          {
            return std::max(0.0, wall_left - elapsed());
          }
          double effort_budget() const override { return effort; }
          bool deterministic() const override { return det; }
          FollowerResponse
          follower_response(const std::vector<double>& x) const override
          {
            if (!fr) return FollowerResponse();
            if (det)
              {
                // ticks, against the call's deterministic account
                double used = 0.0;
                FollowerResponse r = fr(x, effort_left, true, &used);
                effort_left -= used;
                return r;
              }
            return fr(x, time_left(), false, nullptr);
          }
        };

        bool all_finite(const std::vector<double>& v)
        {
          for (const double a : v)
            if (!std::isfinite(a)) return false;
          return true;
        }

        // ROOT mode (buffer != nullptr): every submission is queued as a
        // kUser candidate for the round's inject_best.  NODE mode: every
        // submission is certified at once; the best accepted point is kept
        // ARMED (the callback buffer holds one point, and a rejected offer
        // disarms whatever was armed -- see HighsCallbackInput::trySolution)
        // by re-offering it after a rejection.
        class UserHeurSink final : public BilevelCandidateSink
        {
        public:
          using HeurCandidate = KktHeuristics::HeurCandidate;

          UserHeurSink(KktHeuristics& h,
                       const UserHeuristicState::UserHeuristic& u,
                       const UserHeurContext& ctx, HighsCallbackInput* in,
                       std::vector<HeurCandidate>* buffer)
            : h_(h), u_(u), ctx_(ctx), in_(in), buffer_(buffer)
          {
            if (!buffer_ && in_ && in_->user_has_solution
                && int(in_->user_solution.size()) == ctx_.n_kkt
                && all_finite(in_->user_solution))
              {
                // A point an earlier node engine armed in this callback:
                // the bar to beat, and the point to restore after a
                // rejection.
                armed_ = in_->user_solution;
                armed_src_ = in_->user_solution_source;
                armed_letter_ = in_->user_solution_letter;
                armed_obj_ = h_.kkt_objective(armed_);
              }
          }

          SubmitStatus submit_kkt(const std::vector<double>& full) override
          {
            if (int(full.size()) != ctx_.n_kkt)
              return invalid("submit_kkt: expected " +
                             std::to_string(ctx_.n_kkt) + " entries, got " +
                             std::to_string(full.size()));
            if (!values_ok(full))
              return invalid("submit_kkt: " + bad_value_text());
            return offer(full);
          }

          SubmitStatus submit_primal(const std::vector<double>& x,
                                     const std::vector<double>& y) override
          {
            const BilevelHeuristicContext::InstanceData& d = *ctx_.data;
            if (int(x.size()) != d.ul_num_primal_vars
                || int(y.size()) != d.ll_num_primal_vars)
              return invalid("submit_primal: expected |x| = " +
                             std::to_string(d.ul_num_primal_vars) +
                             " and |y| = " +
                             std::to_string(d.ll_num_primal_vars));
            if (!values_ok(x) || !values_ok(y))
              return invalid("submit_primal: " + bad_value_text());
            std::vector<double> xy(x);
            xy.insert(xy.end(), y.begin(), y.end());
            // The duals are COMPLETED here, by an LP at the fixed primal
            // point (user_complete_duals), not left to the certifier's dual
            // repair, so a primal-only submission does not depend on that
            // repair finding duals from zeros.  The completed vector still
            // goes through the full certification.
            // The -t deadline binds in both modes: in det mode the tick
            // account alone would let the completion start (or run) past it.
            const double deadline = ctx_.deadline_left();
            if (deadline <= 0.0)
              return reject("submit_primal: no wall time left before the "
                            "time limit");
            if (ctx_.det ? ctx_.effort_left <= 0.0 : ctx_.time_left() <= 0.0)
              return reject("submit_primal: no time left for the dual "
                            "completion");
            std::vector<double> full;
            KktHeuristics::Real used = KktHeuristics::Real(0);
            const bool ok = h_.user_complete_duals(
              xy, full, KktHeuristics::Real(ctx_.det ? ctx_.effort_left : ctx_.time_left()),
              ctx_.det, &used, KktHeuristics::Real(deadline));
            if (ctx_.det) ctx_.effort_left -= double(used);
            if (!ok)
              return reject("submit_primal: no KKT completion at this (x, y) "
                            "-- y is not a follower optimum at x, or the point "
                            "violates a row or bound (or the budget ran out)");
            return offer(std::move(full));
          }

          SubmitStatus submit_leader(const std::vector<double>& x) override
          {
            const BilevelHeuristicContext::InstanceData& d = *ctx_.data;
            if (int(x.size()) != d.ul_num_primal_vars)
              return invalid("submit_leader: expected |x| = " +
                             std::to_string(d.ul_num_primal_vars));
            if (!values_ok(x))
              return invalid("submit_leader: " + bad_value_text());
            if (ctx_.det ? ctx_.effort_left <= 0.0 : ctx_.time_left() <= 0.0)
              return reject("submit_leader: no time left for the follower "
                            "response");
            const FollowerResponse fr = ctx_.follower_response(x);
            if (fr.status != FollowerResponse::Status::kOk)
              return reject("submit_leader: no bilevel-feasible follower "
                            "response at this leader");
            // the response's leader: x rounded / clamped to its box
            std::vector<double> xy(fr.leader);
            xy.insert(xy.end(), fr.y.begin(), fr.y.end());
            return offer(h_.injector_.assemble_kkt_solution(xy, fr.duals));
          }

          const std::string& last_reason() const override { return reason_; }

          bool found() const { return found_; }
          double best_obj() const { return best_; }
          int accepted() const { return accepted_; }
          double accepted_obj() const { return accepted_obj_; }

        private:
          // Finite AND below the model's infinite_bound: HiGHS reads a value
          // at or beyond it as an infinite bound, so it is never a point.
          bool values_ok(const std::vector<double>& v) const
          {
            const double lim = h_.user_value_limit();
            for (const double a : v)
              if (!std::isfinite(a) || std::fabs(a) >= lim) return false;
            return true;
          }
          std::string bad_value_text() const
          {
            std::ostringstream o;
            o << "non-finite entry or |value| >= infinite_bound ("
              << h_.user_value_limit() << ")";
            return o.str();
          }

          SubmitStatus invalid(const std::string& why)
          {
            reason_ = why;
            return SubmitStatus::kInvalid;
          }
          SubmitStatus reject(const std::string& why)
          {
            reason_ = why;
            return SubmitStatus::kRejected;
          }

          SubmitStatus offer(std::vector<double> full)
          {
            HeurCandidate c;
            c.producer = HeurCandidate::Producer::kUser;
            c.tag = u_.tag.c_str();
            c.letter = u_.letter;
            c.found = true;
            c.obj = h_.kkt_objective(full);
            c.full = std::move(full);
            found_ = true;
            best_ = std::min(best_, double(c.obj));
            // The integrality pre-gate every candidate passes: a fractional
            // integer column is a PRIMAL fault no repair can reach.
            if (!h_.injector_.point_integral(c.full))
              return reject("fractional on the model's integer columns");
            if (buffer_)
              {
                buffer_->push_back(std::move(c));
                reason_.clear();
                return SubmitStatus::kQueued;
              }
            // NODE: only a point better than everything in hand can become
            // the incumbent (addIncumbent declines the rest anyway).
            double bar = ctx_.incumbent_objective();
            if (!armed_.empty()) bar = std::min(bar, armed_obj_);
            if (std::isfinite(bar)
                && !(c.obj < bar - 1e-9 * std::max(1.0, std::fabs(bar))))
              return reject("does not improve the incumbent");
            // The same limits as the root's slot-end certification: the
            // per-call count, and the call's budget -- under
            // BEERS_DETERMINISTIC its effort account, charged below with the
            // certification's work (repair LP ticks + the per-certification
            // floor, re-arming included).
            if (certified_ >= CandidateInjector::kUserMaxCertifications)
              return reject("certification limit reached ("
                            + std::to_string(
                                CandidateInjector::kUserMaxCertifications)
                            + " per call)");
            if (ctx_.det ? ctx_.effort_left <= 0.0 : ctx_.time_left() <= 0.0)
              return reject("no budget left for the certification");
            ++certified_;
            const double cert0 = in_->user_solution_cert_ticks;
            int tries = 1;
            const bool accepted_now = h_.injector_.try_candidate(c, in_);
            if (!accepted_now && !armed_.empty())
              {
                // the rejection disarmed the buffer: restore the best point
                in_->user_solution_source = armed_src_;
                in_->user_solution_letter = armed_letter_;
                in_->trySolution(HighsInt(armed_.size()), armed_.data());
                ++tries;
              }
            if (ctx_.det)
              ctx_.effort_left -=
                (in_->user_solution_cert_ticks - cert0
                 + tries * h_.user_cert_floor()) / det_ticks_per_sec();
            if (accepted_now)
              {
                armed_ = c.full;
                armed_obj_ = c.obj;
                armed_src_ = in_->user_solution_source;
                armed_letter_ = in_->user_solution_letter;
                ++accepted_;
                accepted_obj_ = c.obj;
                reason_.clear();
                return SubmitStatus::kAccepted;
              }
            return reject("refused by the certification gate "
                          "(bounds, rows, integrality or complementarity)");
          }

          KktHeuristics& h_;
          const UserHeuristicState::UserHeuristic& u_;
          const UserHeurContext& ctx_;
          HighsCallbackInput* in_;
          std::vector<HeurCandidate>* buffer_;
          std::string reason_;
          bool found_ = false;
          double best_ = 1e300;
          int accepted_ = 0;
          int certified_ = 0;   // node certifications this call
          double accepted_obj_ = 1e300;
          std::vector<double> armed_;
          double armed_obj_ = 1e300;
          int armed_src_ = -1;
          char armed_letter_ = 0;
        };
      }  // namespace

      double
      KktHeuristics::user_cert_floor() const
      {
        const HighsLp& klp = v_.model.getLp();
        return kUserCertFixedTicks
          + double(klp.a_matrix_.numNz() + klp.num_col_ + klp.num_row_);
      }

      double
      KktHeuristics::user_value_limit() const
      {
        return double(heur_.options.value_limit);
      }

      bool
      KktHeuristics::user_complete_duals(const RealVector& xy, RealVector& full,
                                         Real budget, bool tick_mode,
                                         Real* effort_used, Real wall_limit)
      {
        if (effort_used) *effort_used = tick_mode
          ? Real(kUserCertFixedTicks / det_ticks_per_sec()) : Real(0);
        // never start at or past the -t deadline
        if (!(wall_limit > Real(0)))
          return false;
        HeuristicManager& m = heur_;
        const InstanceData& d = v_.data;
        const Index n_primal = d.num_primal_vars;
        if (Index(xy.size()) != n_primal || !(budget > Real(0)))
          return false;
        if (!m.user.user_dual_lp_)
          {
            HighsLp lp = v_.model.getLp();
            lp.integrality_.clear();
            lp.bilevel_.pairs.clear();
            lp.bilevel_.row_pairs.clear();
            // any completion: the primal block is fixed, so the objective
            // is a constant
            lp.col_cost_.assign(lp.num_col_, 0.0);
            lp.offset_ = 0.0;
            m.user.user_dual_lb0_ = lp.col_lower_;
            m.user.user_dual_ub0_ = lp.col_upper_;
            // silent, one thread (it is solved on its own thread below),
            // presolve off; with the node-LP engine and its control on in
            // the model's options, the engine answers it
            m.user.user_dual_lp_ = ::beers::util::make_aux_lp(
                ::beers::util::aux_lp_settings(1, /*presolve_off=*/true),
                v_.model, ::beers::util::AuxLpOwner::kUserDuals);
            if (!m.user.user_dual_lp_ ||
                ::beers::util::aux_lp_load(*m.user.user_dual_lp_,
                                                    std::move(lp))
                  == LpReturn::kError)
              {
                m.user.user_dual_lp_.reset();
                return false;
              }
          }
        BeersObjectLp& lp = *m.user.user_dual_lp_;
        std::vector<double> lb(m.user.user_dual_lb0_),
          ub(m.user.user_dual_ub0_);
        for (Index j = 0; j < n_primal; ++j)
          lb[j] = ub[j] = xy[j];
        // Complementarity: a dual whose primal side is slack must be 0.
        // Slacks off the instance AS STORED (follower rows <=, its boxes).
        const double tol = 1e-6;
        const Index d0 = v_.first_dual_var_idx;
        const Index ul_rows = d.ul_num_primal_constraints;
        std::vector<double> act(d.ll_num_primal_constraints, 0.0),
          rhs(d.ll_num_primal_constraints, 0.0);
        for (const auto* M : {&d.C, &d.D})
          for (Count p = 0; p < M->num_nonzeros(); ++p)
            {
              const Index r = M->row(p) - ul_rows;
              if (r >= 0 && r < Index(act.size()))
                act[r] += M->value(p) * xy[M->col(p)];
            }
        for (Count p = 0; p < d.b.num_nonzeros(); ++p)
          {
            const Index r = d.b.index(p) - ul_rows;
            if (r >= 0 && r < Index(rhs.size())) rhs[r] = d.b.value(p);
          }
        auto pin = [&](Index col) {
          if (col >= 0 && col < Index(lb.size()))
            lb[col] = ub[col] = 0.0;
        };
        for (Index r = 0; r < Index(act.size()); ++r)
          if (d.constraint_sense[ul_rows + r] != '='
              && rhs[r] - act[r] > tol * std::max(1.0, std::fabs(rhs[r])))
            pin(d0 + r);
        for (Index p = 0; p < Index(d.ll_var_with_lb_idxs.size()); ++p)
          {
            const Index v = d.ll_var_with_lb_idxs[p];
            const double bnd = d.primal_vars.lb(v);
            if (xy[v] - bnd > tol * std::max(1.0, std::fabs(bnd)))
              pin(d0 + d.lb_dual_pos(p));
          }
        for (Index p = 0; p < Index(d.ll_var_with_ub_idxs.size()); ++p)
          {
            const Index v = d.ll_var_with_ub_idxs[p];
            const double bnd = d.primal_vars.ub(v);
            if (bnd - xy[v] > tol * std::max(1.0, std::fabs(bnd)))
              pin(d0 + d.ub_dual_pos(p));
          }
        for (Index j = 0; j < Index(lb.size()); ++j)
          if (lb[j] > ub[j]) return false;   // fixed primal outside its box
        // A refused update leaves the LP at the PREVIOUS request's bounds:
        // solving it would hand back that earlier point as this one.
        if (lp.highs().changeColsBounds(0, HighsInt(lb.size()) - 1, lb.data(),
                                        ub.data()) != HighsStatus::kOk)
          return false;
        // budget: work units (det) with the built-ins' wall safety net, or
        // wall; both per solve
        LpSolveRequest request;
        request.hints = ::beers::util::aux_lp_hints(lp);
        double wall = double(budget);
        const double t0 = lp.effort();
        if (tick_mode)
          {
            request.work_limit =
              std::max(1.0, double(budget) * det_ticks_per_sec());
            wall = double(wall_limit);
          }
        request.time_limit = std::min(wall, double(wall_limit));
        LpSolveResult result;
        result.status = LpStatus::kError;
        BeersObjectLp* lpp = &lp;
        // the service thread: never an aux solve on the engine thread
        try { m.user.user_service_thread_.run([lpp, &request, &result] {
                lpp->solve(request, result); }); }
        catch (const std::exception&) { result.status = LpStatus::kError; }
        if (tick_mode && effort_used)
          *effort_used = Real((lp.effort() - t0 + kUserCertFixedTicks)
                             / det_ticks_per_sec());
        if (result.status != LpStatus::kOptimal)
          return false;
        full = lp.colValues();
        return Index(full.size()) == num_kkt_cols();
      }

      KktHeuristics::Index
      KktHeuristics::num_kkt_cols() const
      {
        return ::beers::util::hgs_num_vars(v_.model);
      }

      KktHeuristics::Real
      KktHeuristics::kkt_objective(const RealVector& full) const
      {
        const HighsLp& lp = v_.model.getLp();
        Real v = Real(lp.offset_);
        const Index n = std::min(Index(full.size()), Index(lp.col_cost_.size()));
        for (Index j = 0; j < n; ++j)
          v += Real(lp.col_cost_[j]) * full[j];
        return v;
      }

      FollowerResponse
      KktHeuristics::user_follower_response(const RealVector& x,
                                            const HighsCallbackOutput* data_out,
                                            Real wall_cap, bool tick_mode,
                                            Real* effort_used)
      {
        if (effort_used) *effort_used = tick_mode
          ? Real(kUserCertFixedTicks / det_ticks_per_sec()) : Real(0);
        FollowerResponse fr;
        if (Index(x.size()) != v_.data.ul_num_primal_vars)
          return fr;
        for (const Real v : x)
          if (!std::isfinite(v)) return fr;
        if (!(wall_cap > Real(0)))
          {
            // the call's time is up: no LP is started at all
            fr.status = FollowerResponse::Status::kFailed;
            return fr;
          }
        HeuristicManager& m = heur_;
        if (!m.user.user_greedy_)
          {
            // Built on the first request only: a solve whose heuristics
            // never ask pays nothing.
            m.user.user_greedy_.reset(
              new GreedyHeuristic(v_.model, v_.data, v_.greedy_dom_shift()));
            m.user.user_greedy_->set_hpr_fallback(false);
            // and never the EFFECTIVE bounds (adopt_effective_bounds): they
            // are consequences of the whole KKT model, leader rows included,
            // valid only where a bilevel-feasible point exists.  At another
            // leader they can cut off the follower's optimum, and this
            // service answers "the follower's optimum at x", certified by
            // nothing downstream -- a built-in candidate is re-certified,
            // a response is handed straight to user code.  The model's own
            // bounds stay: bilevel presolve pins follow the regime rule
            // (follower rows and boxes only).
            const double gate_tol = m.options.feasibility_tol;
            m.user.user_greedy_->set_gate_tolerance(Real(gate_tol));
          }
        if (!m.user.user_greedy_->ok())
          return fr;
        // the time actually left -- no floor: below a usable minimum the
        // LP is not started at all.  TICK mode (BEERS_DETERMINISTIC):
        // `wall_cap` is the call's remaining EFFORT budget, enforced in
        // simplex ticks on every LP the response solves; the wall limit is
        // only the safety net the built-ins use (the -t deadline, and
        // kHeurWallFactor x the budget, floored at 1 s).
        Real cap = wall_cap;
        double tick_budget = 0.0;
        if (tick_mode)
          {
            tick_budget = double(wall_cap) * det_ticks_per_sec();
            if (!(tick_budget >= 1.0))
              {
                fr.status = FollowerResponse::Status::kFailed;
                return fr;
              }
            cap = std::numeric_limits<Real>::infinity();
          }
        if (data_out)
          cap = std::min(cap, m.budget.wall_left(data_out));
        if (!(cap >= Real(1e-3)))
          {
            fr.status = FollowerResponse::Status::kFailed;
            return fr;
          }
        m.user.user_greedy_->set_wall_deadline(cap);
        m.user.user_greedy_->set_tick_budget(tick_budget);
        // the service thread: an aux solve on the engine thread hits the
        // thread-local scheduler mismatch (see polish_candidate)
        GreedyHeuristic* g = m.user.user_greedy_.get();
        const Real nominal_cap = tick_mode ? wall_cap : cap;
        bool ok = false;
        try { m.user.user_service_thread_.run([g, &x, nominal_cap, &ok] {
                ok = g->run(x, Real(1e300), nominal_cap); }); }
        catch (const std::exception&) { ok = false; }
        if (tick_mode && effort_used)
          // A policy admission charge also bounds repeated zero-pivot services.
          // It is not a calibration of wall time or a cross-solver unit.
          *effort_used = Real((g->ticks_used() + kUserCertFixedTicks)
                             / det_ticks_per_sec());
        m.user.user_greedy_->set_tick_budget(0.0);
        fr.status = FollowerResponse::Status::kFailed;
        if (!ok)
          return fr;
        const RealVector& xy = g->best_primal();
        const Index ul = v_.data.ul_num_primal_vars;
        const Index n = v_.data.num_primal_vars;
        if (Index(xy.size()) < n)
          return fr;
        fr.status = FollowerResponse::Status::kOk;
        fr.leader.assign(xy.begin(), xy.begin() + ul);
        fr.y.assign(xy.begin() + ul, xy.begin() + n);
        fr.duals = g->best_duals();
        // greedy's objective is the linear part only: add the leader
        // objective CONSTANT, as leader_objective_value, the KKT objective
        // and the incumbent do
        fr.leader_objective = double(g->best_obj()) + double(v_.data.ul_obj_const);
        return fr;
      }

      void
      KktHeuristics::user_solve_start(const HighsCallbackOutput* data_out)
      {
        heur_.user.user_solve_started_ = true;
        for (UserHeuristic& u : heur_.user.heuristics)
          {
            if (u.disabled)
              continue;
            UserHeurContext ctx;
            ctx.data = &v_.data;
            ctx.model = &v_.model;
            ctx.n_kkt = num_kkt_cols();
            ctx.first_dual = v_.first_dual_var_idx;
            ctx.col_pairs = &v_.compl_pairs;
            ctx.row_pairs_v = &v_.compl_row_pairs;
            if (!heur_.facts.eff_lb_.empty())
              {
                ctx.eff_lb = &heur_.facts.eff_lb_;
                ctx.eff_ub = &heur_.facts.eff_ub_;
              }
            ctx.d = data_out;
            ctx.cp = HeuristicCallPoint::kRoot;
            ctx.t0 = std::chrono::steady_clock::now();
            ctx.det = det_effort();
            try
              {
                u.h->on_solve_start(ctx);
              }
            catch (const std::exception& e)
              {
                std::cerr << "[user-heur] " << u.name
                          << ": on_solve_start threw: " << e.what() << "\n";
                if (++u.throws_in_row >= UserHeuristicState::kUserMaxThrows)
                  u.disabled = true;
              }
            catch (...)
              {
                std::cerr << "[user-heur] " << u.name
                          << ": on_solve_start threw an unknown exception\n";
                if (++u.throws_in_row >= UserHeuristicState::kUserMaxThrows)
                  u.disabled = true;
              }
          }
      }

      KktHeuristics::Real
      KktHeuristics::user_call_cap(const UserHeuristic& u) const
      {
        return u.sched.time_cap > 0.0
          ? Real(u.sched.time_cap)
          : Real(0.05) * heur_.budget.bnb_time_limit;
      }

      KktHeuristics::UserRunResult
      KktHeuristics::run_user_heuristic(UserHeuristic& u,
                                        HeuristicCallPoint call_point,
                                        const HighsCallbackOutput* data_out,
                                        HighsCallbackInput* data_in,
                                        std::vector<HeurCandidate>* buffer,
                                        Real cap_limit)
      {
        UserRunResult res;
        HeuristicManager& m = heur_;
        // OWN cap only: schedule time_cap, default 5 % of the B&B budget
        // (the -t limit less preparation), clamped to the wall deadline.
        const Real cap = std::min(user_call_cap(u), cap_limit);
        const std::size_t n0 = buffer ? buffer->size() : 0;
        const Real wall = std::max(Real(0), m.budget.wall_left(data_out));

        UserHeurContext ctx;
        ctx.data = &v_.data;
        ctx.model = &v_.model;
        ctx.n_kkt = num_kkt_cols();
        ctx.first_dual = v_.first_dual_var_idx;
        ctx.col_pairs = &v_.compl_pairs;
        ctx.row_pairs_v = &v_.compl_row_pairs;
        if (!m.facts.eff_lb_.empty())
          {
            ctx.eff_lb = &m.facts.eff_lb_;
            ctx.eff_ub = &m.facts.eff_ub_;
          }
        ctx.d = data_out;
        ctx.cp = call_point;
        ctx.depth = call_point == HeuristicCallPoint::kNode && data_out
          ? int(data_out->mip_node_depth) : 0;
        ctx.cap = double(std::max(Real(0), cap));
        ctx.wall_left = double(wall);
        ctx.det = det_effort();
        // The remaining per-heuristic pool is already in the active
        // denomination; do not renew it or clamp work by measured wall time.
        ctx.effort = data_out
          ? double(std::max(Real(0),
                            std::min(cap, m.budget.bnb_time_left(data_out))))
          : double(cap);
        ctx.fr = [this, data_out](const std::vector<double>& x, double left,
                                  bool tick_mode, double* used) {
          Real u = Real(0);
          FollowerResponse r =
            user_follower_response(x, data_out, Real(left), tick_mode, &u);
          if (used) *used = double(u);
          return r;
        };
        ctx.effort_left = ctx.det ? ctx.effort : ctx.cap;
        ctx.t0 = std::chrono::steady_clock::now();
        UserHeurSink sink(*this, u, ctx, data_in, buffer);

        HeuristicResults::HeurRunning live_mark(m.results, u.name);
        const bool had_point = m.facts.point_in_hand(
          data_out ? Real(data_out->mip_primal_bound) : Real(1e300));
        res.ran = true;
        try
          {
            u.h->run(ctx, sink);
            u.throws_in_row = 0;
          }
        catch (const std::exception& e)
          {
            res.threw = true;
            std::cerr << "[user-heur] " << u.name << " threw: " << e.what();
          }
        catch (...)
          {
            res.threw = true;
            std::cerr << "[user-heur] " << u.name
                      << " threw an unknown exception";
          }
        if (res.threw)
          {
            // Per heuristic, never per call point: the rest of the
            // portfolio carries on.  Points it submitted before throwing
            // stay in (the gate judges them like any other).
            if (++u.throws_in_row >= UserHeuristicState::kUserMaxThrows)
              {
                u.disabled = true;
                std::cerr << " -- " << u.throws_in_row
                          << " consecutive throws: disabled for the rest of "
                             "the solve\n";
              }
            else
              std::cerr << " -- search continues without it\n";
          }
        res.found = sink.found();
        res.best_obj = Real(sink.best_obj());
        res.accepted = sink.accepted();
        res.accepted_obj = Real(sink.accepted_obj());
        if (buffer)
          {
            // ROOT mode: certify the call's queued points NOW, so the
            // round's decisions (have_point, the at-bound stop, the
            // pass-found flag) see only points the gate ACCEPTED -- an
            // uncertified or rejected user point must never starve a
            // built-in engine.  Verdicts are memoised in c.cert.
            //
            // BOUNDED: best objective first, and STOP at the first
            // acceptance -- only the best accepted point matters to those
            // decisions, and it is the point left ARMED (the worse ones
            // stay kUnknown; inject_best sorts best-first, so it re-offers
            // this one before it could ever reach them).  Also stop once
            // the call's own cap or the -t deadline has passed (the best
            // point is always certified, unless the deadline is gone); the
            // points not reached are DROPPED (kRejected) -- one repair LP
            // each is exactly the cost a flood of submissions must not
            // impose.  The time is the heuristic's own (row time, sepa
            // pool), never the shared pool.
            std::vector<std::size_t> idx;
            for (std::size_t k = n0; k < buffer->size(); ++k)
              idx.push_back(k);
            std::stable_sort(idx.begin(), idx.end(),
                             [buffer](std::size_t a, std::size_t b)
                             { return (*buffer)[a].obj < (*buffer)[b].obj; });
            // BEERS_DETERMINISTIC: the stop is the certification's own WORK
            // (the repair LP's ticks, HighsCallbackInput::
            // user_solution_cert_ticks) against the call's deterministic
            // account, so which points get certified does not depend on
            // machine load; the -t deadline still stops it.  Otherwise the
            // call's wall cap, as before.
            res.found = false;
            res.best_obj = Real(1e300);
            bool stop = false;
            std::size_t dropped = 0;
            const double cert_floor = user_cert_floor();
            // wall mode: the certification's OWN allowance -- one call cap
            // measured from here, so a heuristic that ran to its cap still
            // gets its points judged (total <= ~2x cap)
            const auto cert_t0 = std::chrono::steady_clock::now();
            for (std::size_t q = 0; q < idx.size(); ++q)
              {
                HeurCandidate& c = (*buffer)[idx[q]];
                if (!stop)
                  stop = m.budget.wall_left(data_out) <= Real(0)
                         || q >= std::size_t(
                                   CandidateInjector::kUserMaxCertifications)
                         || (q > 0
                             && (ctx.det
                                   ? ctx.effort_left <= 0.0
                                   : std::chrono::duration<double>(
                                       std::chrono::steady_clock::now()
                                       - cert_t0).count() >= ctx.cap));
                if (stop)
                  {
                    c.cert = HeurCandidate::Cert::kRejected;
                    ++dropped;
                    continue;
                  }
                const double cert0 = data_in->user_solution_cert_ticks;
                const bool accepted = injector_.try_candidate(c, data_in);
                // charged: the repair LP's ticks, plus one tick per KKT
                // nonzero for the work that is not simplex work (the
                // postsolve and the feasibility check, O(nnz) passes; a
                // certification that never reaches a repair LP still
                // costs that).  Calibrated: bmilplib_410_8, 306k nonzeros,
                // ~1.8 ms per repair-free certification = ~1.2 ticks/nnz at
                // the reference rate.  The fixed term covers the per-call
                // overhead that does not scale with the model (measured
                // ~22 us per certification on hp1.dat-100, = ~4.6e3 ticks).
                if (ctx.det)
                  ctx.effort_left -=
                    (data_in->user_solution_cert_ticks - cert0 + cert_floor)
                    / det_ticks_per_sec();
                if (accepted)
                  {
                    res.found = true;
                    res.best_obj = c.obj;
                    break;   // the best accepted point; the rest: kUnknown
                  }
              }
            if (dropped && ::beers::util::beers_verbose())
              std::cerr << "[user-heur] " << u.name << ": " << dropped
                        << " queued point(s) dropped uncertified (cap or "
                           "deadline passed)\n";
            ++u.root_runs;
          }
        res.effort = Real(std::max(0.0, ctx.effort - ctx.effort_left));
        // Account for a callback admission even if it invokes no LP service.
        if (ctx.det) res.effort += Real(kUserCertFixedTicks / det_ticks_per_sec());
        res.secs = Real(ctx.elapsed());
        if (buffer)
          // the row reports the best ACCEPTED point (certification included
          // in the time)
          m.results.record_heur_result(
            {u.name, res.found, res.found ? res.best_obj : Real(0), res.secs});
        // Heuristics report: one row per heuristic and call point; a call
        // that used up its cap stopped on it.
        {
          const std::string row =
            call_point == HeuristicCallPoint::kNode ? u.name + " (nodes)"
            : call_point == HeuristicCallPoint::kRootSepaRound
              ? u.name + " (sepa)" : u.name;
          // what its own account is charged, in its unit
          m.results.tally_run(row, det_effort() ? res.effort : res.secs,
                              res.secs, res.found || res.accepted > 0,
                              ctx.time_left() <= 0.0
                                ? MipHeuristicTally::kCap
                                : MipHeuristicTally::kOwn,
                              had_point, MipHeuristicTally::kOwnAccount);
          if (!buffer && res.accepted > 0)
            m.results.tally_accepted(row, res.accepted_obj);
        }
        if (::beers::util::beers_verbose() && ctx.time_left() <= 0.0
            && res.secs > ctx.cap + 1.0)
          std::cerr << "[user-heur] " << u.name << " overran its cap ("
                    << res.secs << "s against " << ctx.cap
                    << "s): poll should_stop()\n";
        return res;
      }

      bool
      KktHeuristics::sepa_round_user(const HighsCallbackOutput* data_out,
                                     HighsCallbackInput* data_in,
                                     std::vector<HeurCandidate>& cands)
      {
        HeuristicManager& m = heur_;
        if (!m.user.has_user(unsigned(HeuristicCallPoint::kRootSepaRound)))
          return false;
        if (Dimension(data_out->mip_solution.size()) != num_kkt_cols())
          return false;   // no point published
        // The lane's own gate (plan 2.3): skipped once the shared root pool
        // is spent.  Read, never charged.
        if (m.budget.heur_pool_ > Real(0)
            && m.budget.heur_pool_left() <= Real(0))
          return false;
        bool ran = false;
        for (UserHeuristic& u : m.user.heuristics)
          {
            if (u.disabled
                || (u.sched.call_points
                    & unsigned(HeuristicCallPoint::kRootSepaRound)) == 0)
              continue;
            if (m.budget.wall_left(data_out) <= Real(0))
              break;
            // Its own CUMULATIVE sepa-round pool: one call's cap
            // (time_cap, default 5 % of the B&B budget) over ALL rounds.
            const Real pool = user_call_cap(u);
            if (u.sepa_secs >= pool)
              continue;
            const UserRunResult res =
              run_user_heuristic(u, HeuristicCallPoint::kRootSepaRound,
                                 data_out, data_in, &cands,
                                 pool - u.sepa_secs);
            u.sepa_secs += det_effort() ? res.effort : res.secs;
            ran = true;
          }
        return ran;
      }

      void
      KktHeuristics::user_run_node(const HighsCallbackOutput* data_out,
                                   HighsCallbackInput* data_in)
      {
        // Its OWN scaffold, deliberately not node_heur_scaffold: that one
        // reads the shared node pool and feeds the dry streak, and a user
        // heuristic has only its own budget.  Same shape otherwise: a
        // cumulative per-heuristic pool (5 % of the B&B budget, as padm
        // node), skip cadence with exponential backoff, one log line per
        // improvement.
        HeuristicManager& m = heur_;
        if (Dimension(data_out->mip_solution.size()) != num_kkt_cols())
          return;   // no point published
        const Real builtin_start = m.options.node_heur_start;
        const Real clock = m.budget.heur_clock(data_out);
        const Real pool = m.budget.node_pool();
        for (UserHeuristic& u : m.user.heuristics)
          {
            if (u.disabled
                || (u.sched.call_points & unsigned(HeuristicCallPoint::kNode))
                     == 0)
              continue;
            const Real start = u.sched.node_start >= 0.0
              ? Real(u.sched.node_start) : builtin_start;
            if (clock < start)
              continue;   // warm-up
            // shallower nodes neither fire nor count
            if (data_out->mip_node_depth < u.sched.node_min_depth)
              continue;
            const long long freq = std::max(1, u.sched.node_freq);
            if (m.user.user_node_pub_freq_ > 0)
              {
                // the user heuristics own the publication cadence: node_freq
                // counts evaluated open nodes
                u.node_nodes += m.user.user_node_pub_freq_;
                if (u.node_nodes < freq)
                  continue;
                u.node_nodes = 0;
              }
            else if (++u.node_dispatch % freq != 0)
              continue;   // built-in cadence: node_freq counts dispatches
            if (u.node.secs >= pool)
              continue;   // own cumulative node pool spent
            if (u.sched.backoff && !u.node.due())
              continue;
            const UserRunResult res = run_user_heuristic(
              u, HeuristicCallPoint::kNode, data_out, data_in, nullptr,
              std::max(Real(0.05), pool - u.node.secs));
            u.node.secs += det_effort() ? res.effort : res.secs;
            ++u.node.runs;
            if (res.accepted > 0)
              {
                u.node.improved();
                std::cout << u.tag << " run " << u.node.runs
                          << ": improved incumbent to " << res.accepted_obj
                          << " (" << res.secs << "s, pool " << u.node.secs
                          << "/" << pool << "s)\n";
              }
            else if (u.sched.backoff)
              u.node.dry();
          }
      }

  } // namespace core
} // namespace beers
