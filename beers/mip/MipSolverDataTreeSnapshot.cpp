/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsMipSolverData written for Beers: the terminal footer's
// tree snapshot.  The forked beers/forked/mip/HighsMipSolverData.cpp keeps
// the upstream members.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>

#include "beers/util/log_layout.hpp"
#include "mip/HighsMipSolverData.h"

// The terminal footer's tree snapshot (and BEERS_BNB_PLOT's data point), four
// times a second, whether or not a table row prints: between rows it is what
// shows the search moving.  Called from printDisplayLine and, so that a long
// dive does not freeze it, after every node the serial search evaluates --
// `unflushed_nodes` is that search's count not yet added to num_nodes.
// Cheap when not due: a timer read and a comparison.
void HighsMipSolverData::publishTreeSnapshot(const int solution_source,
                                             const int64_t unflushed_nodes) {
  if (mipsolver.submip || root_eval_active_ ||
      mipsolver.options_mip_->timeless_log ||
      !mipsolver.model_->bilevel_.from_bilevel_driver())
    return;
  const double now = mipsolver.timer_.read();
  if (now - display_.last_footer_time_ < 0.25 &&
      solution_source == kSolutionSourceNone)
    return;
  if (!beers::util::log_tree_view()) return;
  {
    display_.last_footer_time_ = now;
    const int64_t shown_nodes = num_nodes + unflushed_nodes;
    double flb, fub;
    const double fgap = 1e2 * limitsToGap(lower_bound, upper_bound, flb, fub);
    char gap_s[32];
    if (fgap >= 9999.)
      std::snprintf(gap_s, sizeof(gap_s), "gap large");
    else
      std::snprintf(gap_s, sizeof(gap_s), "gap %.2f%%", fgap);
    // What a reader wants at a glance first: incumbent, bound, gap (the
    // clocks are the footer's own), then how far the tree has come.
    const int sense = (int)mipsolver.orig_model_->sense_;
    const std::string inc_s =
        upper_bound != kHighsInf
            ? highsFormatToString("incumbent %.10g", sense * fub) +
                  (display_.has_follower_obj_
                       ? highsFormatToString(" \u00b7 follower %.10g",
                                             display_.follower_obj_)
                       : std::string())
            : std::string("no incumbent");
    char b[240] = "";
    if (beers::util::log_tree_view()) {
      // The tree view's table carries the figures: the footer keeps only
      // the stage and its clocks.
    } else
      std::snprintf(b, sizeof(b),
                    "%s \u00b7 bound %.10g \u00b7 %s \u00b7 %s nodes",
                    inc_s.c_str(), sense * flb, gap_s,
                    convertToPrintString(shown_nodes).data());
    beers::util::log_footer_detail(b);
    // The source letter marks the incumbent's step on the chart and its row
    // in the chart's table -- only for a STRICT improvement: HiGHS also
    // reports solutions that merely tie the incumbent.
    // "Strict" beyond round-off: a tie can come back smaller in the last
    // digits, below what the table shows (1e-9 relative).
    const bool improving =
        solution_source != kSolutionSourceNone &&
        (display_.last_plot_ub_ == kHighsInf ||
         upper_bound <
             display_.last_plot_ub_ - 1e-9 * std::max(1.0, std::fabs(display_.last_plot_ub_)));
    if (improving) display_.last_plot_ub_ = upper_bound;
    const std::string src_s =
        improving ? solutionSourceToString(solution_source) : std::string();
    const size_t src_at = src_s.find_first_not_of(' ');
    beers::util::log_plot_point(
        sense * flb, sense * fub, upper_bound != kHighsInf, fgap,
        (long long)shown_nodes,
        src_at == std::string::npos ? '\0' : src_s[src_at],
        src_at == std::string::npos
            ? std::string()
            : solutionSourceToString(solution_source, false),
        // Under the async tree the open nodes live in the workers' queues:
        // the driver's pause sets the count, as for the tree table.
        (long long)(display_.display_open_nodes_override_ >= 0
                        ? display_.display_open_nodes_override_
                        : nodequeue.numActiveNodes()));
  }
}
