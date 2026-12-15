/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsLpRelaxation written for Beers: the face-canonical point
// of the optimal face (the branching-point strategy's face LPs).  The forked
// beers/forked/mip/HighsLpRelaxation.cpp keeps the upstream members.
#include "mip/HighsLpRelaxation.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <thread>

#include "beers/util/det_effort.hpp"
#include "beers/util/feature_controls.h"
#include "beers/util/env_flag.hpp"
#include "beers/lp_iface/LpRequestDump.h"
#include "lp_data/HighsSolve.h"
#include "mip/HighsCutPool.h"
#include "mip/HighsDomain.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"
#include "mip/HighsPseudocost.h"
#include "mip/MipTimer.h"
#include "parallel/HighsParallel.h"
#include "simplex/SimplexConst.h"
#include "util/HighsCDouble.h"
#include "beers/util/CondVarWait.h"
#include "util/HighsHash.h"

bool HighsLpRelaxation::faceCanonicalPoint(const std::vector<double>& cost,
                                           double dtol,
                                           std::vector<double>& out,
                                           FaceCanonStats& stats,
                                           HighsInt depth) {
  ++stats.calls;
  const LpSolveResult& r = lp_object_.lastResult();
  if (r.status != LpStatus::kOptimal || !lpsolver.primalValuesValid() ||
      !lpsolver.dualValuesValid() || !lpsolver.basisValid()) {
    ++stats.fail_status;
    return false;
  }
  const auto t0 = std::chrono::steady_clock::now();
  const HighsInt ncol = lpsolver.getNumCol(), nrow = lpsolver.getNumRow();
  if ((HighsInt)cost.size() != ncol) return false;
  const std::vector<double>& x = colValues();
  const std::vector<double>& cd = colDuals();
  const std::vector<double>& rv = rowValues();
  const std::vector<double>& rd = rowDuals();
  const HighsInt nmodelcol = mipsolver.numCol();
  const ModelView m = getModelView();

  // Face bounds: the node LP's bounds, with every column of nonzero reduced
  // cost (and every integer column) fixed at its value and every row of
  // nonzero dual fixed at its activity.
  std::vector<double>& cl = face_col_lower_;
  std::vector<double>& cu = face_col_upper_;
  std::vector<double>& rl = face_row_lower_;
  std::vector<double>& ru = face_row_upper_;
  cl.assign(m.col_lower, m.col_lower + ncol);
  cu.assign(m.col_upper, m.col_upper + ncol);
  rl.assign(m.row_lower, m.row_lower + nrow);
  ru.assign(m.row_upper, m.row_upper + nrow);
  double obj0 = 0.0;
  // dd_nonbasic is printed by BEERS_FACE_CANON_STATS only: the per-column
  // basis-status query runs only then.
  const bool count_dd = faceLaneEnv().stats;
  for (HighsInt j = 0; j < ncol; ++j) {
    obj0 += m.col_cost[j] * x[j];
    const bool fix = std::fabs(cd[j]) > dtol ||
                     (j < nmodelcol && mipsolver.isColIntegral(j));
    if (fix && cl[j] < cu[j]) {
      const double v = std::max(cl[j], std::min(cu[j], x[j]));
      cl[j] = v;
      cu[j] = v;
    } else if (count_dd && !fix && cl[j] < cu[j] &&
               colBasisStatus(j) != LpBasisStatus::kBasic) {
      ++stats.dd_nonbasic;  // dual-degenerate nonbasic: the face extends here
    }
  }
  for (HighsInt i = 0; i < nrow; ++i) {
    if (!(std::fabs(rd[i]) > dtol)) continue;
    const double v = std::max(rl[i], std::min(ru[i], rv[i]));
    rl[i] = v;
    ru[i] = v;
  }
  const bool lane_stats = faceLaneEnv().stats;
  if (lane_stats) {
    // Lane anatomy: path delta (node bounds that moved since the previous
    // call) and fix-status flips of columns / rows.
    const bool have = face_prev_lo_.size() == (size_t)ncol &&
                      face_prev_rfix_.size() == (size_t)nrow;
    face_prev_lo_.resize(ncol);
    face_prev_up_.resize(ncol);
    face_prev_fix_.resize(ncol);
    face_prev_rfix_.resize(nrow);
    for (HighsInt j = 0; j < ncol; ++j) {
      const uint8_t f = cl[j] == cu[j] && m.col_lower[j] < m.col_upper[j];
      if (have) {
        stats.path_cols += m.col_lower[j] != face_prev_lo_[j] ||
                           m.col_upper[j] != face_prev_up_[j];
        stats.fix_flips += f != face_prev_fix_[j];
      }
      face_prev_lo_[j] = m.col_lower[j];
      face_prev_up_[j] = m.col_upper[j];
      face_prev_fix_[j] = f;
    }
    for (HighsInt i = 0; i < nrow; ++i) {
      const uint8_t f = std::fabs(rd[i]) > dtol;
      if (have) stats.row_fix_flips += f != face_prev_rfix_[i];
      face_prev_rfix_[i] = f;
    }
    stats.t_bounds += std::chrono::duration<double>(
                          std::chrono::steady_clock::now() - t0)
                          .count();
  }

  // Persistent face LP on its own solver object (the engine the
  // options select, BeersObjectLp::setUpRouted): rebuilt from the node LP (with the node
  // basis as its start) only when the LP's rows change or its previous solve was not Optimal; otherwise only the
  // bounds that moved are sent and the previous face optimum's basis --
  // dual feasible for the unchanged cost on every column it kept fixed --
  // starts the solve.
  if (!face_lp_) {
    std::unique_ptr<BeersObjectLp> lane(new BeersObjectLp());
    lane->setUpRouted(*mipsolver.options_mip_);
    LpSettings settings;
    settings.output = LpToggle::kOff;
    settings.presolve = LpToggle::kOff;
    settings.threads = LpThreads::kSerial;
    settings.iteration_limit = 20000;
    settings.random_seed = 0;
    if (lane->configure(settings) == LpReturn::kError) {
      ++stats.fail_status;
      return false;
    }
    face_lp_ = std::move(lane);
    if (work_tally_) face_lp_->setWorkAccount(&work_tally_->face);
  }
  return faceCanonicalLane(cost, obj0, m.col_cost, out, stats, t0, depth);
}

const HighsLpRelaxation::FaceLaneEnv& HighsLpRelaxation::faceLaneEnv() {
  static const FaceLaneEnv env = [] {
    FaceLaneEnv f;
    f.stats = std::getenv("BEERS_FACE_CANON_STATS") != nullptr;
    f.iteration_limit = (LpCount)std::max(
        0, ::beers::util::beers_env_integer(
               "BEERS_FACE_CANON_ITERS", (int)f.iteration_limit));
    return f;
  }();
  return env;
}

// A face solve whose node is not one level below the previous face solve's
// node: a backtrack or a queue pop.
bool HighsLpRelaxation::faceJump(HighsInt depth) const {
  return depth >= 0 && face_prev_depth_ >= 0 && depth != face_prev_depth_ + 1;
}

// A dive whose face moved as much as after a jump: bound edits on more than
// a quarter of the columns and rows, the cleanup lane's own full-edit
// threshold.
bool HighsLpRelaxation::faceMoved(HighsInt num_edits, HighsInt ncol,
                                  HighsInt nrow) {
  return 4 * (int64_t)num_edits > (int64_t)ncol + nrow;
}

// The face LP solve of faceCanonicalPoint: the face bounds already sit in
// face_col_lower_ / ... ; the lane LP receives only the entries that changed
// since its previous solve, or the whole LP on a rebuild with the node basis
// as its start.  Every solve carries the MIP's remaining time and, when this
// relaxation has one, its remaining work deadline; kLpHintBilevelCleanup
// lets a simplex solver with a resident cleanup solver answer it (the
// engine's cleanup lane: sparse beers::lp::Edits, the object's own solve
// otherwise).
bool HighsLpRelaxation::faceCanonicalLane(
    const std::vector<double>& cost, double obj0, const double* model_cost,
    std::vector<double>& out, FaceCanonStats& stats,
    std::chrono::steady_clock::time_point t0, HighsInt depth) {
  BeersObjectLp& L = *face_lp_;
  Highs& face = L.highs();
  const HighsInt ncol = lpsolver.getNumCol(), nrow = lpsolver.getNumRow();
  const std::vector<double>& cl = face_col_lower_;
  const std::vector<double>& cu = face_col_upper_;
  const std::vector<double>& rl = face_row_lower_;
  const std::vector<double>& ru = face_row_upper_;
  // A cut row is identified by its pool slot and the slot's occupancy
  // generation (a recycled slot holds another cut); model rows change only
  // at a restart.
  auto slotGeneration = [&](const LpRow& lr) -> uint32_t {
    return lr.origin == LpRow::Origin::kCutPool
               ? mipsolver.mipdata_->cutpools[lr.cutpoolindex]
                     .getSlotGeneration(lr.index)
               : 0;
  };
  bool rebuild = face.getNumCol() != ncol || face.getNumRow() != nrow ||
                 face_sig_rows_.size() != (size_t)nrow ||
                 face_sig_gen_.size() != (size_t)nrow ||
                 face_sig_restarts_ != mipsolver.mipdata_->numRestarts ||
                 face_sig_nnz_ != (int64_t)lpsolver.getNumNz() ||
                 L.lastResult().status != LpStatus::kOptimal;
  if (!rebuild)
    for (HighsInt i = 0; i < nrow; ++i) {
      const LpRow& lr = lprows[i];
      const auto& sg = face_sig_rows_[i];
      if (sg.first != (lr.origin == LpRow::Origin::kModel ? lr.index
                                                          : -1 - lr.index) ||
          sg.second != lr.cutpoolindex ||
          face_sig_gen_[i] != slotGeneration(lr)) {
        rebuild = true;
        break;
      }
    }
  const bool lane_stats = faceLaneEnv().stats;
  const auto te0 = lane_stats ? std::chrono::steady_clock::now() : t0;
  bool ready = false;
  HighsInt num_edits = 0;  // bound edits sent on a warm call
  // The relaxation's first face solve (the auto selector's) runs cold, from
  // the slack basis: from the node basis, dual simplex faces every
  // dual-degenerate nonbasic of the optimal face with the face objective's
  // wrong signs, which a cold start avoids.  Later rebuilds keep the node
  // basis.
  const bool first_face_solve = face_prev_depth_ < 0 && rebuild;
  face_prev_basis_.valid = false;
  if (rebuild) {
    ++stats.rebuilds;
    HighsLp hlp;
    exportLp(hlp);
    hlp.col_cost_ = cost;
    hlp.offset_ = 0.0;
    hlp.col_lower_ = cl;
    hlp.col_upper_ = cu;
    hlp.row_lower_ = rl;
    hlp.row_upper_ = ru;
    face_sig_rows_.resize(nrow);
    face_sig_gen_.resize(nrow);
    for (HighsInt i = 0; i < nrow; ++i) {
      face_sig_rows_[i] = {lprows[i].origin == LpRow::Origin::kModel
                               ? lprows[i].index
                               : -1 - lprows[i].index,
                           lprows[i].cutpoolindex};
      face_sig_gen_[i] = slotGeneration(lprows[i]);
    }
    face_sig_restarts_ = mipsolver.mipdata_->numRestarts;
    face_sig_nnz_ = (int64_t)lpsolver.getNumNz();
    if (L.loadLp(std::move(hlp)) != LpReturn::kError) {
      if (first_face_solve) {
        ready = face.clearSolver() != HighsStatus::kError;  // cold, see below
      } else {
        LpBasis lb;
        getBasis(lb);
        ready = L.setBasis(lb) != LpReturn::kError;
      }
    }
  } else {
    // Sparse diff against the lane LP's current bounds: both passes first,
    // so the start rule below knows the edit count before anything is sent.
    ready = true;
    for (int pass = 0; pass < 2; ++pass) {
      const HighsInt dim = pass == 0 ? ncol : nrow;
      const HighsLp& face_lp = face.getLp();
      const double* lo0 = pass == 0 ? face_lp.col_lower_.data()
                                    : face_lp.row_lower_.data();
      const double* up0 = pass == 0 ? face_lp.col_upper_.data()
                                    : face_lp.row_upper_.data();
      const std::vector<double>& lo = pass == 0 ? cl : rl;
      const std::vector<double>& up = pass == 0 ? cu : ru;
      std::vector<LpIndex>& ix = pass == 0 ? face_edit_index_ : face_redit_index_;
      std::vector<double>& el = pass == 0 ? face_edit_lower_ : face_redit_lower_;
      std::vector<double>& eu = pass == 0 ? face_edit_upper_ : face_redit_upper_;
      ix.clear();
      el.clear();
      eu.clear();
      for (HighsInt k = 0; k < dim; ++k)
        if (lo[k] != lo0[k] || up[k] != up0[k]) {
          ix.push_back((LpIndex)k);
          el.push_back(lo[k]);
          eu.push_back(up[k]);
        }
    }
    num_edits = (HighsInt)(face_edit_index_.size() + face_redit_index_.size());
    stats.edit_cols += (long long)face_edit_index_.size();
    stats.edit_rows += (long long)face_redit_index_.size();
    // The previous face optimum's basis, read before the edits make the
    // lane's state stale, when this call may start from the node basis
    // (restored if that start fails).
    if (!face_start_off_ && lpsolver.basisValid() &&
        (faceJump(depth) || faceMoved(num_edits, ncol, nrow)))
      L.getBasis(face_prev_basis_);
    if (!face_edit_index_.empty())
      ready = face.changeColsBounds((HighsInt)face_edit_index_.size(),
                                    face_edit_index_.data(),
                                    face_edit_lower_.data(),
                                    face_edit_upper_.data()) != HighsStatus::kError;
    if (ready && !face_redit_index_.empty())
      ready = face.changeRowsBounds((HighsInt)face_redit_index_.size(),
                                    face_redit_index_.data(),
                                    face_redit_lower_.data(),
                                    face_redit_upper_.data()) != HighsStatus::kError;
    // The caller's cost changes when its cache re-keys (restart, pair or
    // row counts): the warm LP must solve the current objective.
    if (ready && ncol > 0 &&
        !std::equal(cost.begin(), cost.end(), face.getLp().col_cost_.data()))
      ready = face.changeColsCost(0, ncol - 1, cost.data()) !=
              HighsStatus::kError;
  }
  bool ok = false;
  if (ready) {
    stats.setup_seconds += std::chrono::duration<double>(
                               std::chrono::steady_clock::now() - t0)
                               .count();
    const LpCount iteration_limit = faceLaneEnv().iteration_limit;
    LpSolveRequest request;
    request.start = LpStart::kWarm;
    request.method = LpMethod::kDualSimplex;
    request.iteration_limit = iteration_limit;
    request.time_limit = std::max(
        mipsolver.options_mip_->time_limit - mipsolver.timer_.read(), 0.0);
    // The relaxation's work deadline is an absolute stop on ITS effort;
    // the face LP gets what is left of it on its own counter.
    if (work_deadline_ < kHighsInf)
      request.work_deadline =
          L.effort() + std::max(0.0, work_deadline_ - effort());
    request.hints = kLpHintBilevelCleanup | kLpHintFaceLp;
    // The face code reads statuses, the objective and column values only.
    request.hints |= kLpHintNoQualityMeasures;
    // The first solve keeps the lane hint: the lane's cold solve from the
    // slack basis (exact weights) answers it.
    if (first_face_solve) request.start = LpStart::kCold;
    // Start rule: a warm solve starts from the previous face optimum (dual
    // simplex; the cost does not change between rebuilds, so that basis
    // stays dual feasible), except that a solve whose node
    // is not a child of the previous face solve's node (a backtrack or a
    // queue pop: depth != previous depth + 1) starts from the NODE's
    // optimal basis with primal simplex instead -- that vertex lies on the
    // face, so it is primal feasible for the face LP, and after a jump it
    // is far closer to the face optimum than the previous face optimum.
    // Dives keep the warm dual start.  On the solver object's cleanup lane
    // this is the engine's cold primal start; elsewhere a native primal
    // solve.
    const bool jump = faceJump(depth);
    face_prev_depth_ = depth;
    // A dive whose face moved as much as after a jump (bound edits on more
    // than a quarter of the columns and rows -- the cleanup lane's own
    // full-edit threshold) starts from the node basis as well (such dives
    // took several times the iterations of a node start).
    const bool face_moved = faceMoved(num_edits, ncol, nrow);
    // A node start that does not finish Optimal within kNodeStartIters
    // turns the rule off for this relaxation (sticky): on LPs whose optimal
    // face is huge (many thousands of dual-degenerate nonbasics) primal
    // simplex over the face crawls.
    constexpr LpCount kNodeStartIters = 1000;
    const bool node_start = !face_start_off_ &&
                            (jump || face_moved) && !rebuild &&
                            lpsolver.basisValid();
    const LpCount warm_iteration_limit = request.iteration_limit;
    // The previous face optimum (read before the edits above), restored if
    // the node start fails: a failed solve would otherwise leave the
    // lane non-Optimal and the next call rebuilds it with a dual solve from
    // the node basis.
    const bool restore_prev = face_prev_basis_.valid;
    if (node_start) {
      LpBasis& nb = face_node_basis_;
      nb.clear();
      nb.valid = true;
      // The node LP's optimal statuses: m basics, consistent (no alien
      // repair, which would refactor in the LP's setBasis).
      nb.exact = true;
      nb.col_status.resize(ncol);
      nb.row_status.resize(nrow);
      for (HighsInt j = 0; j < ncol; ++j)
        nb.col_status[j] = colBasisStatus(j);
      for (HighsInt i = 0; i < nrow; ++i)
        nb.row_status[i] = rowBasisStatus(i);
      if (L.setBasis(nb) != LpReturn::kError) {
        request.method = LpMethod::kPrimalSimplex;
        request.iteration_limit =
            std::min<LpCount>(request.iteration_limit, kNodeStartIters);
        ++stats.node_starts;
      }
    }
    const double effort0 = L.effort();
    LpSolveResult res;
    const auto ts0 = lane_stats ? std::chrono::steady_clock::now() : t0;
    LpReturn rs = L.solve(request, res);
    stats.iters += std::max<LpCount>(0, res.simplex_iterations);
    if (request.method == LpMethod::kPrimalSimplex) {
      stats.node_start_iters += std::max<LpCount>(0, res.simplex_iterations);
      if (rs == LpReturn::kError || res.status != LpStatus::kOptimal) {
        face_start_off_ = true;
        ++stats.node_start_offs;
        // Finish this call as the warm rule would have: dual simplex from
        // the previous face optimum (dual feasible: the cost never changes).
        if (restore_prev && L.setBasis(face_prev_basis_) != LpReturn::kError) {
          request.method = LpMethod::kDualSimplex;
          request.iteration_limit = warm_iteration_limit;
          rs = L.solve(request, res);
          stats.iters += std::max<LpCount>(0, res.simplex_iterations);
        }
      }
    }
    const auto ts1 = lane_stats ? std::chrono::steady_clock::now() : t0;
    stats.ticks += L.effort() - effort0;
    if (lane_stats) {
      stats.t_edits += std::chrono::duration<double>(ts0 - te0).count();
      stats.t_solve += std::chrono::duration<double>(ts1 - ts0).count();
      stats.warm_solves += !rebuild;
      const LpCount it = std::max<LpCount>(0, res.simplex_iterations);
      stats.hist[it == 0 ? 0 : it == 1 ? 1 : it == 2 ? 2 : it <= 5 ? 3
                 : it <= 10 ? 4 : it <= 20 ? 5 : it <= 50 ? 6 : 7]++;
    }
    if (rs != LpReturn::kError && res.status == LpStatus::kOptimal &&
        face.primalValuesValid()) {
      const std::vector<double>& z = L.colValues();
      double obj1 = 0.0;
      for (HighsInt j = 0; j < ncol; ++j) obj1 += model_cost[j] * z[j];
      if (obj1 <= obj0 + 1e-6 * (1.0 + std::fabs(obj0))) {
        out = z;
        ok = true;
        ++stats.ok;
        if (lane_stats) {
          const std::vector<double>& xn = colValues();
          double md = 0.0;
          for (HighsInt j = 0; j < ncol; ++j)
            md = std::max(md, std::fabs(z[j] - xn[j]));
          stats.same_point += md <= 1e-9;
          stats.t_extract += std::chrono::duration<double>(
                                 std::chrono::steady_clock::now() - ts1)
                                 .count();
        }
      } else {
        ++stats.fail_obj;
      }
    } else {
      ++stats.fail_status;
    }
  }
  stats.seconds += std::chrono::duration<double>(
                       std::chrono::steady_clock::now() - t0)
                       .count();
  return ok;
}
