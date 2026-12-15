/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// The stderr report of the separator statistics (SeparationDiagnostics.h).
#include "beers/mip/SeparationDiagnostics.h"

#include <algorithm>
#include <cstdio>

namespace beers {
namespace mip {

namespace {
// Names of the log2 depth buckets of depthBucket (SeparationHelpers.h).
const char* const kCutDepthName[13] = {
    "0",      "1",       "2-3",     "4-7",     "8-15",    "16-31", "32-63",
    "64-127", "128-255", "256-511", "512-1k",  "1k-2k",   "2k+"};
}  // namespace

void CutDiag::report() const {
  if (!enabled) return;
  std::fprintf(stderr,
               "[cutdiag] shift: cols %ld (sum|d| %.4g, of which lambda %ld "
               "sum|d| %.4g) rows %ld (sum|d| %.4g) | side-flips %ld "
               "saving %.4g\n",
               shift_cols, shift_col_abs, shift_lambda_cols,
               shift_lambda_abs, shift_rows, shift_row_abs, shift_side_flip,
               shift_flip_saved);
  std::fprintf(stderr,
               "[cutdiag] globalize: attempts %ld dead-s %ld dead-l %ld "
               "avg|dv_s| %.4g avg|dv_l| %.4g\n",
               g_attempt, g_dead_s, g_dead_l,
               g_attempt ? g_absdvs / g_attempt : 0.0,
               g_attempt ? g_absdvl / g_attempt : 0.0);
  std::fprintf(stderr,
               "[cutdiag] node builds %ld: avg min(s*,l*) %.4g avg min_t "
               "%.4g avg ratio %.4g avg score %.4g | bind l %ld s %ld | "
               "argmin ray: col@lo %ld col@up %ld row %ld (lambda %ld)\n",
               cuts, cuts ? sum_minmarg / cuts : 0.0,
               cuts ? sum_mint / cuts : 0.0, cuts ? sum_ratio / cuts : 0.0,
               cuts ? sum_score / cuts : 0.0, bind_l, bind_s,
               argmin_col_lower, argmin_col_upper, argmin_row,
               argmin_is_lambda);
  std::fprintf(stderr,
               "[cutdiag] build failures: needs-zero %ld min-step %ld "
               "dynamism %ld viol %ld empty %ld wide-risk %ld unpayable "
               "%ld | eps-rescued rays %ld\n",
               f_needzero, f_minstep, f_dyn, f_viol, f_empty, f_widerisk,
               f_unpayable, g_eps_rescued);
}

void CandStat::report() const {
  if (!enabled) return;
  const double c = (double)std::max<long>(1, calls.load());
  std::fprintf(stderr,
               "[candstat] main-node calls %ld | violated %ld (%.2f/call, "
               "calls with n_violated>cand_limit: %ld) | built %ld "
               "(%.2f/call) | accepted %ld (%.2f/call) | rejected-parallel "
               "%ld | calls hitting cut limit %ld\n",
               calls.load(), viol.load(), viol.load() / c,
               viol_gt_limit.load(), built.load(), built.load() / c,
               accepted.load(), accepted.load() / c, rej_par.load(),
               hit_limit.load());
  std::fprintf(stderr,
               "[candstat] sub-MIP node calls %ld built %ld accepted %ld\n",
               sub_calls.load(), sub_built.load(), sub_accepted.load());
}

void CutDepthStat::report() const {
  if (!enabled) return;
  long tc = 0, tk = 0;
  for (int i = 0; i < 13; ++i) {
    tc += calls[i].load();
    tk += cuts[i].load();
  }
  std::fprintf(stderr,
               "[depthstat-cut] main-node sepa calls %ld, cuts accepted %ld "
               "(%.2f/call)\n",
               tc, tk, tc ? (double)tk / tc : 0.0);
  for (int i = 0; i < 13; ++i) {
    const long c = calls[i].load();
    if (!c) continue;
    std::fprintf(stderr,
                 "[depthstat-cut]   d=%-8s calls %8ld (%5.1f%%) cuts %8ld "
                 "(%5.1f%%, %.2f/call)\n",
                 kCutDepthName[i], c, 100.0 * c / std::max(1L, tc),
                 cuts[i].load(), 100.0 * cuts[i].load() / std::max(1L, tk),
                 (double)cuts[i].load() / c);
  }
}

void FloorStat::report() const {
  if (!enabled) return;
  const double r = (double)std::max<long>(1, rounds.load());
  std::fprintf(stderr,
               "[floorstat] node rounds %ld | candidates %ld (%.2f/round) | "
               "cleared floor %ld (%.1f%%) | rounds all-passed %ld\n",
               rounds.load(), cand.load(), cand.load() / r, passed.load(),
               100.0 * passed.load() / std::max<long>(1, cand.load()),
               tightened.load());
}

void GlobalizeStats::report() const {
  if (enabled && (attempts.load() || bpc.load() || bpc_seen.load()))
    std::fprintf(stderr,
                 "[compl-globalize] attempts %ld pooled %ld margin-dead %ld "
                 "build-dead %ld score-dead %ld bpc %ld\n"
                 "[compl-bpc] pass run %ld blocked(pool-full) %ld | pairs "
                 "seen %ld -> no-lambda-ub %ld no-s-ub %ld not-violated %ld "
                 "throttled %ld dynamism %ld unpayable %ld emitted %ld\n",
                 attempts.load(), pooled.load(), margin_dead.load(),
                 build_dead.load(), score_dead.load(), bpc.load(),
                 bpc_pass_run.load(), bpc_pass_blocked.load(),
                 bpc_seen.load(), bpc_no_lub.load(), bpc_no_sub.load(),
                 bpc_not_viol.load(), bpc_throttled.load(),
                 bpc_dynamism.load(), bpc_unpayable.load(), bpc.load());
}

void SeparationDiagnostics::report() const {
  globalize.report();
  floor.report();
  cut_depth.report();
  candidates.report();
  cut.report();
}

}  // namespace mip
}  // namespace beers
