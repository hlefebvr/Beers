/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsSdCapBoundCuts.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

#include <atomic>

#include "mip/HighsCutPool.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsMipWorker.h"

namespace {
// A column-space refusal disables this separator for the WHOLE solve without
// saying so. That silence is the exact failure mode the old
// `model_ != orig_model_` guard produced, and it cost real debugging time
// precisely because nothing announced it. Report once per process under the
// existing debug env -- atomic because separation runs on the tree thread and
// on the background probe's private copy concurrently.
void reportCapBoundRefusal(HighsInt model_num_col, HighsInt published_num_col) {
  // Env check FIRST: consuming the once-flag before knowing whether we are
  // allowed to print would burn the single report on a run that stays silent.
  if (!std::getenv("HBS_SD_CAPBOUND_DEBUG")) return;
  static std::atomic<bool> reported{false};
  if (reported.exchange(true)) return;
  std::fprintf(stderr,
               "[sd-capbound] REFUSED: model has %d columns but the links were "
               "published/remapped against %d -- separator disabled for this "
               "solve\n",
               (int)model_num_col, (int)published_num_col);
}
}  // namespace

void HighsSdCapBoundCuts::separateLpSolution(HighsLpRelaxation& lpRelaxation,
                                             HighsLpAggregator& lpAggregator,
                                             HighsTransformedLp& transLp,
                                             HighsCutPool& cutpool) {
  (void)lpAggregator;
  (void)transLp;

  const HighsMipSolver& mipsolver = lpRelaxation.getMipSolver();
  const auto& data = mipsolver.model_->bilevel_.sd_capbound;
  if (data.links.empty()) return;
  if (!mipsolver.mipdata_) return;

  // REFUSE rather than range-check. The links are raw column indices into
  // the original KKT model and nothing remaps them, so any model whose
  // column space may differ is off limits:
  //   * a sub-MIP solves a different (restricted) model entirely, and its
  //     incumbent is a LOCAL bound -- using it as Z would be unsound even
  //     if the indices happened to line up;
  //   * a presolved model has a permuted/shrunk column space, where an
  //     in-range index silently addresses an UNRELATED column and yields a
  //     plausible-looking but wrong McCormick row.
  // A sub-MIP solves a different, restricted model, and its incumbent is a
  // LOCAL bound -- not a valid global Z -- so refuse outright.
  if (mipsolver.submip) return;
  // Column-space check. Either the links were remapped into this model's
  // space by remapCapBoundLinks() (presolve on), or they are still in the
  // publisher's space and the width must match exactly (presolve off).
  // NOTE: comparing model_ against orig_model_ does NOT work as a guard --
  // HPresolve::okSetInput repoints model_ at presolvedModel unconditionally
  // (HPresolve.cpp:299), even for a no-op presolve, so that test rejects
  // every run and silently disables this separator.
  if (data.published_num_col < 0 ||
      mipsolver.model_->num_col_ != data.published_num_col) {
    reportCapBoundRefusal(mipsolver.model_->num_col_, data.published_num_col);
    return;
  }

  HighsMipSolverData& mipdata = *mipsolver.mipdata_;

  // Need a real incumbent: Z is what makes the tightened bound
  // optimality-valid, and without one there is nothing to substitute for
  // phi(y).
  if (mipdata.incumbent.empty()) return;
  // mipdata.upper_bound is the LEADER's objective in PRESOLVED space; the
  // bound is stated in the follower value phi(y). Two corrections, both of
  // which would otherwise UNDERSTATE phi and so remove the optimum:
  //   * presolve subtracts model_->offset_ from the bounds (runSetup), and
  //     a non-zero offset appears as soon as presolve fixes an
  //     objective-carrying column -- which it does here, since sd_exact_mode
  //     leaves no complementarity pairs to suppress its dual reductions;
  //   * the zero-sum certificate only guarantees
  //     leader objective = obj_ratio * phi, for some positive ratio.
  // publish_capbound_links refuses to publish at all when the leader
  // objective additionally carries its own (cu) terms, which no scaling
  // could undo here.
  // Per-worker snapshot, not the shared mipdata.upper_bound: see the ctor.
  // Falls back to the shared field only if the worker was not supplied.
  const double worker_ub =
      mipworker_ ? mipworker_->upper_bound : mipdata.upper_bound;
  const double leader_obj = worker_ub + mipsolver.model_->offset_;
  const double lower_obj = mipdata.lower_bound + mipsolver.model_->offset_;
  const double ratio = (data.obj_ratio > 0.0) ? data.obj_ratio : 1.0;
  const double Z = leader_obj / ratio;
  if (!(Z < kHighsInf) || Z < 0.0) return;
  // Z must be a GLOBAL upper bound on the optimum for the tightened bound to
  // retain an optimum. A Z that has slipped below the global lower bound is
  // not one, and would mean the bound removes the optimum.
  if (leader_obj < lower_obj - mipdata.feastol) return;

  // Only a strict improvement can shrink M'. Relative tolerance so a
  // numerically-noisy re-report of the same incumbent does not re-fire.
  if (!(Z < last_Z_ - 1e-9 * std::max(1.0, std::fabs(Z)))) return;

  const double lambda = (data.lambda > 0.0) ? data.lambda : 1.0;
  const HighsInt ncol = mipsolver.model_->num_col_;

  // Key the cache on the mapping generation, not just the link count. The
  // presolve remap drops a VARIABLE subset each round, so after a restart
  // position i can denote a different node while the count coincidentally
  // matches, leaving the cache misaligned. (Bounded damage -- m_new is
  // always recomputed from the current link -- but it silently suppresses
  // useful emissions.)
  if (emitted_M_.size() != data.links.size() ||
      cached_generation_ != data.mapped_generation) {
    emitted_M_.assign(data.links.size(), kHighsInf);
    cached_generation_ = data.mapped_generation;
    last_Z_ = kHighsInf;
  }

  static const bool dbg = std::getenv("HBS_SD_CAPBOUND_DEBUG") != nullptr;

  HighsInt added = 0;
  for (size_t i = 0; i < data.links.size(); ++i) {
    const auto& lk = data.links[i];
    if (lk.u_col < 0 || lk.u_col >= ncol) continue;
    if (lk.h_col < 0 || lk.h_col >= ncol) continue;
    if (lk.y_col < 0 || lk.y_col >= ncol) continue;

    // HBS_SD_CAPBOUND_MUT=<scale> scales the bound for mutation testing.
    // A deliberately-too-tight bound (e.g. 0.9) MUST produce a wrong
    // optimum; if the corpus still agrees, the presolve remap is not
    // actually exercised and a passing run proves nothing.
    static const double mut = [] {
      const char* p = std::getenv("HBS_SD_CAPBOUND_MUT");
      const double v = p ? std::atof(p) : 1.0;
      if (v != 1.0)
        std::fprintf(stderr,
                     "[sd-capbound] WARNING: HBS_SD_CAPBOUND_MUT=%g scales the "
                     "dual bound; values below 1 are DELIBERATELY UNSOUND and "
                     "will report wrong optima. Testing only.\n",
                     v);
      return v;
    }();
    // Constant term is the node's follower objective weight w_v, not 1:
    // a_v's stationarity row reads h_v + in - out + mu_ub = w_v.
    const double cap =
        mut * (lk.node_w + Z * std::max(lk.outdeg / lambda, 1.0));
    // Never loosen: the static row already carries the globally valid
    // reachability bound, and a previous emission may already be tighter.
    const double m_new = std::min(lk.m_installed, cap);
    if (!(m_new < emitted_M_[i] - 1e-9 * std::max(1.0, m_new))) continue;
    // A bound at or above the one already in the model buys nothing.
    if (!(m_new < lk.m_installed - 1e-9 * std::max(1.0, lk.m_installed))) {
      emitted_M_[i] = std::min(emitted_M_[i], m_new);
      continue;
    }

    // u - h + m_new*y >= 0  ->  pool form a'x <= rhs:  -u + h - m_new*y <= 0
    HighsInt inds[3] = {lk.u_col, lk.h_col, lk.y_col};
    double vals[3] = {-1.0, 1.0, -m_new};
    cutpool.addCut(mipsolver, inds, vals, 3, 0.0,
                   /*integral=*/false, /*propagate=*/false,
                   /*extractCliques=*/false);
    emitted_M_[i] = m_new;
    ++added;
  }

  last_Z_ = Z;
  if (dbg && added)
    std::fprintf(stderr,
                 "[sd-capbound-lazy] Z=%.6g lambda=%.3g -> %d tightened "
                 "McCormick rows\n",
                 Z, lambda, (int)added);
}
