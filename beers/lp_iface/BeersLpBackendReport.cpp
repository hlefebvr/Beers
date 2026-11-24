/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/BeersLpBackendReport.cpp
 * @brief BeersLpBackend::reportRoutes: the engine lanes' report lines
 * (BEERS_LP_NODE_LP_REPORT), one field list per line.
 *
 * Every line is "NAME key=value ...".  The keys are the ones the evaluation
 * parsers (report.py, the identity scripts) and the ctests read; a key is
 * written once, next to the value it prints.  Formats: counts %lld,
 * seconds %.6f, MB %.1f, giga-cycles and mem_s %.3f.
 */
#include <cstdarg>
#include <cstdio>
#include <string>

#include "beers/lp_iface/BeersLpRoute.h"
#include "beers/lp_iface/BeersLpCleanupLane.h"

// Named, not anonymous: the library is built as a unity build.
namespace lp_iface_beers_lp_report {

// One report line, built field by field and written with a newline.
class Line {
 public:
  explicit Line(const char* name) : text_(name) {}
  Line& i(const char* key, long long value) { return put(key, "%lld", value); }
  Line& f(const char* key, double value, int digits) {
    return put(key, "%.*f", digits, value);
  }
  Line& seconds(const char* key, double value) { return f(key, value, 6); }
  Line& mb(const char* key, double bytes) {
    return f(key, bytes / 1048576.0, 1);
  }
  Line& gcycles(const char* key, double cycles) {
    return f(key, cycles / 1e9, 3);
  }
  // key=name:value,name:value,... (counts)
  Line& named(const char* key, const char* const* names,
              const long long* values, int n) {
    begin(key);
    for (int k = 0; k < n; ++k)
      append("%s%s:%lld", k ? "," : "", names[k], values[k]);
    return *this;
  }
  // key=name:value,... (giga-cycles)
  Line& namedGcycles(const char* key, const char* const* names,
                     const double* cycles, int n) {
    begin(key);
    for (int k = 0; k < n; ++k)
      append("%s%s:%.3f", k ? "," : "", names[k], cycles[k] / 1e9);
    return *this;
  }
  // key=v,v,... (counts / giga-cycles)
  template <typename T>
  Line& list(const char* key, const T* values, int n) {
    begin(key);
    for (int k = 0; k < n; ++k)
      append("%s%lld", k ? "," : "", (long long)values[k]);
    return *this;
  }
  Line& listGcycles(const char* key, const double* cycles, int n) {
    begin(key);
    for (int k = 0; k < n; ++k) append("%s%.3f", k ? "," : "", cycles[k] / 1e9);
    return *this;
  }
  // key=<text>
  Line& text(const char* key, const std::string& value) {
    begin(key);
    text_ += value;
    return *this;
  }
  void emit() const { std::fprintf(stderr, "%s\n", text_.c_str()); }

 private:
  void begin(const char* key) {
    text_ += ' ';
    text_ += key;
    text_ += '=';
  }
  void append(const char* format, ...) {
    char buffer[256];
    va_list args;
    va_start(args, format);
    std::vsnprintf(buffer, sizeof buffer, format, args);
    va_end(args);
    text_ += buffer;
  }
  template <typename... Args>
  Line& put(const char* key, const char* format, Args... args) {
    begin(key);
    append(format, args...);
    return *this;
  }
  std::string text_;
};

// The count of the LpStatus slots other than optimal, infeasible and cutoff.
inline long long otherStatuses(const int64_t* by_status, long long total) {
  return total - by_status[int(LpStatus::kOptimal)] -
         by_status[int(LpStatus::kInfeasible)] -
         by_status[int(LpStatus::kObjectiveCutoff)];
}

}  // namespace lp_iface_beers_lp_report

void BeersLpBackend::reportRoutes() {
  using lp_iface_beers_lp_report::Line;
  if (reported_) return;
  reported_ = true;
  if (clean_->stats().solves > 0 && route_->report) clean_->report();
  const BeersLpNodeStats& s = route_->stats;
  if (!route_->enabled || !route_->report ||
      !(s.attempts > 0 || s.native_starts + s.slack_starts > 0))
    return;
  // One-line summary; the BEERS_LP_NODE_* lines below carry the detail.
  Line("BEERS_LP_NODE_LP")
      .i("attempts", s.attempts)
      .i("accepted", s.accepted)
      .i("declined", s.declined)
      .emit();
  Line("BEERS_LP_NODE_DETAIL")
      .i("cache_hit", s.cache_hits)
      .i("cache_miss", s.cache_misses)
      .i("size_refused", s.seed_size_refusals)
      .i("load_refused", s.load_refusals)
      .list("accepted_pivots", s.accepted_pivots, 5)
      .i("no_state_declines", s.declined_no_state)
      .i("finite_iter", s.finite_iteration_attempts)
      .emit();
  if (route_->ws) {
    const beers::lp::Counters& c = route_->ws->ds.counters();
    if (s.probe_solves == 0) {
      // The node route's cutoff checks (checks skipped by the failure
      // estimate, unrefined bounds that needed the refined y).
      Line("BEERS_LP_NODE_CUTOFF")
          .i("checks", c.cutoffChecks)
          .i("below", c.cutoffBelow)
          .i("noclaim", c.cutoffNoClaim)
          .i("claims", c.cutoffClaims)
          .i("screens", c.cutoffScreens)
          .i("screen_skips", c.cutoffScreenSkips)
          .i("predicted", c.cutoffPredicted)
          .i("refined", c.cutoffRefines)
          .i("passes", c.cutoffPasses)
          .emit();
    } else {
      // The probe backend's workspace serves only probe solves: its cutoff
      // trigger counters (checks, claims, screens, screens that skipped).
      Line("BEERS_LP_NODE_PROBE_CUTOFF")
          .i("level", route_->report_level)
          .i("checks", c.cutoffChecks)
          .i("below", c.cutoffBelow)
          .i("noclaim", c.cutoffNoClaim)
          .i("claims", c.cutoffClaims)
          .i("screens", c.cutoffScreens)
          .i("screen_skips", c.cutoffScreenSkips)
          .emit();
    }
  }
  if (s.probe_solves > 0)
    Line("BEERS_LP_NODE_PROBE")
        .i("level", route_->report_level)
        .i("solves", s.probe_solves)
        .i("shaped", s.probe_shaped)
        .i("accepted", s.probe_accepted)
        .i("declined", s.probe_declined)
        .i("iters", s.probe_iterations)
        .i("native_starts", s.probe_native_starts)
        .seconds("engine_s", s.probe_engine_seconds)
        .seconds("native_s", s.probe_native_seconds)
        .i("optimal", s.probe_status[0])
        .i("cutoff", s.probe_status[1])
        .i("infeasible", s.probe_status[2])
        .i("limit", s.probe_status[3])
        .i("other", s.probe_status[4])
        .emit();
  if (s.root_solves > 0) {
    // The root route: declines by engine reason, unshaped solves by the
    // shape rule they fail.
    const char* reasons[beers::lp::kDeclineCount];
    long long declines[beers::lp::kDeclineCount];
    const int nreasons = beers::lp::kDeclineCount - 1;
    for (int k = 1; k <= nreasons; ++k) {
      reasons[k - 1] = beers::lp::declineName(beers::lp::Decline(k));
      declines[k - 1] = s.root_unreliable[k];
    }
    static const char* const kUnshaped[] = {"presolve", "work", "method",
                                            "cold", "other"};
    long long unshaped[5];
    for (int k = 0; k < 5; ++k) unshaped[k] = s.root_unshaped[k];
    Line("BEERS_LP_NODE_ROOT")
        .i("level", route_->report_level)
        .i("solves", s.root_solves)
        .i("shaped", s.root_shaped)
        .i("accepted", s.root_accepted)
        .i("declined", s.root_declined)
        .i("iters", s.root_iterations)
        .i("native_starts", s.root_native_starts)
        .i("loads", s.root_loads)
        .i("handovers", s.root_handovers)
        .named("unreliable", reasons, declines, nreasons)
        .named("unshaped", kUnshaped, unshaped, 5)
        .emit();
  }
  if (s.mip_solves > 0) {
    // The integer-tree route: declines by engine reason, unshaped solves by
    // the shape rule they fail; this backend's workspace loads and their
    // wall against the engine's solve wall (warm and cold).
    const char* reasons[beers::lp::kDeclineCount];
    long long declines[beers::lp::kDeclineCount];
    const int nreasons = beers::lp::kDeclineCount - 1;
    for (int k = 1; k <= nreasons; ++k) {
      reasons[k - 1] = beers::lp::declineName(beers::lp::Decline(k));
      declines[k - 1] = s.mip_unreliable[k];
    }
    static const char* const kUnshaped[] = {"presolve", "work", "method",
                                            "cold", "other"};
    long long unshaped[5];
    for (int k = 0; k < 5; ++k) unshaped[k] = s.mip_unshaped[k];
    Line("BEERS_LP_NODE_MIP_TREE")
        .i("level", route_->report_level)
        .i("solves", s.mip_solves)
        .i("shaped", s.mip_shaped)
        .i("accepted", s.mip_accepted)
        .i("declined", s.mip_declined)
        .i("iters", s.mip_iterations)
        .i("native_starts", s.mip_native_starts)
        .i("loads", s.loads)
        .seconds("load_s", s.load_seconds)
        .seconds("solve_s", s.warm_seconds + s.cold_seconds)
        .seconds("engine_s", s.mip_engine_seconds)
        .seconds("native_s", s.mip_native_seconds)
        .i("trials", s.trial_solves)
        .i("trial_accepted", s.trial_accepted)
        .i("trial_declined", s.trial_declined)
        .i("trial_iters", s.trial_iterations)
        .i("parent_triggers", s.parent_triggers)
        .i("parent_starts", s.parent_starts)
        .i("warm", s.warm)
        .i("cold", s.cold)
        .named("unreliable", reasons, declines, nreasons)
        .named("unshaped", kUnshaped, unshaped, 5)
        .emit();
  }
  if (s.dive_solves > 0) {
    // The dive route (an LP copy of a heuristic search): declines by engine
    // reason, unshaped solves by the shape rule they fail; the copy's
    // workspace loads and their wall against the engine's solve wall; the
    // work-limited solves, the work they were allowed and charged.
    const char* reasons[beers::lp::kDeclineCount];
    long long declines[beers::lp::kDeclineCount];
    const int nreasons = beers::lp::kDeclineCount - 1;
    for (int k = 1; k <= nreasons; ++k) {
      reasons[k - 1] = beers::lp::declineName(beers::lp::Decline(k));
      declines[k - 1] = s.dive_unreliable[k];
    }
    static const char* const kUnshaped[] = {"presolve", "work", "method",
                                            "cold", "other"};
    long long unshaped[5];
    for (int k = 0; k < 5; ++k) unshaped[k] = s.dive_unshaped[k];
    Line("BEERS_LP_NODE_DIVE")
        .i("level", route_->report_level)
        .i("solves", s.dive_solves)
        .i("shaped", s.dive_shaped)
        .i("accepted", s.dive_accepted)
        .i("declined", s.dive_declined)
        .i("iters", s.dive_iterations)
        .i("native_starts", s.dive_native_starts)
        .i("loads", s.loads)
        .i("shared_loads", s.shared_loads)
        .seconds("load_s", s.load_seconds)
        .seconds("solve_s", s.warm_seconds + s.cold_seconds)
        .seconds("engine_s", s.dive_engine_seconds)
        .seconds("native_s", s.dive_native_seconds)
        .i("work_limited", s.dive_work_limited)
        .i("work_stops", s.dive_work_stops)
        .i("no_work", s.dive_no_work)
        .f("work_allowed", s.dive_work_allowed, 0)
        .f("work_charged", s.dive_work_charged, 0)
        .i("warm", s.warm)
        .i("cold", s.cold)
        .named("unreliable", reasons, declines, nreasons)
        .named("unshaped", kUnshaped, unshaped, 5)
        .emit();
  }
  if (s.cold_solves > 0) {
    // The cold route: the stages of its solves and the stages that gave up
    // by engine reason.
    const char* reasons[beers::lp::kDeclineCount];
    const int nreasons = beers::lp::kDeclineCount - 1;
    for (int k = 1; k <= nreasons; ++k)
      reasons[k - 1] = beers::lp::declineName(beers::lp::Decline(k));
    long long failed[kLpColdStageCount][beers::lp::kDeclineCount];
    for (int a = 0; a < kLpColdStageCount; ++a)
      for (int k = 1; k <= nreasons; ++k)
        failed[a][k - 1] = s.cold_unreliable[a][k];
    Line("BEERS_LP_NODE_COLD")
        .i("level", route_->report_level)
        .i("solves", s.cold_solves)
        .i("shaped", s.cold_shaped)
        .i("accepted", s.cold_accepted)
        .i("declined", s.cold_declined)
        .i("no_basis", s.cold_no_basis)
        .i("reductions", s.cold_reductions)
        .i("reduced_optimal", s.cold_reduced_optimal)
        .i("reduced_infeasible", s.cold_reduced_infeasible)
        .i("reduction_skips", s.cold_reduction_skips)
        .i("reduced_iters", s.cold_reduced_iterations)
        .i("cleanup_iters", s.cold_cleanup_iterations)
        .i("direct_iters", s.cold_direct_iterations)
        .seconds("reduce_s", s.cold_reduce_seconds)
        .seconds("reduced_s", s.cold_reduced_seconds)
        .seconds("expand_s", s.cold_expand_seconds)
        .seconds("original_s", s.cold_original_seconds)
        .named("failed_reduced", reasons, failed[0], nreasons)
        .named("failed_cleanup", reasons, failed[1], nreasons)
        .named("failed_direct", reasons, failed[2], nreasons)
        .emit();
  }
  Line("BEERS_LP_NODE_MIP")
      .i("level", route_->report_level)
      .i("drops", s.drops_all)
      .i("row_add", s.drops_row_add)
      .i("row_delete", s.drops_row_delete)
      .emit();

  // The live workspace's counters join the totals of the dropped ones.
  route_->accumulateWorkspace();
  const BeersLpStartStore::Stats& st = route_->store.stats();
  Line("BEERS_LP_NODE_ROWS")
      .i("append_batches", s.row_append_batches)
      .i("rows_appended", s.rows_appended)
      .i("delete_batches", s.row_delete_batches)
      .i("rows_deleted", s.rows_deleted)
      .i("event_drops", s.row_event_drops)
      .i("active_deletes", s.row_active_deletes)
      .i("block_refactors", s.row_block_refactors)
      .i("reconciles", s.row_reconciles)
      .i("reconcile_appends", s.row_reconcile_appends)
      .i("reconcile_drops", s.row_reconcile_drops)
      .i("reconcile_active", s.row_reconcile_active)
      .emit();
  Line("BEERS_LP_NODE_COLS")
      .i("cost_edits", s.cost_edit_batches)
      .i("add_events", s.col_add_events)
      .i("cols_appended", s.cols_appended)
      .i("delete_events", s.col_delete_events)
      .i("cols_deleted", s.cols_deleted)
      .i("repairs", s.col_repairs)
      .i("fills", s.col_fills)
      .i("coef_events", s.coef_events)
      .emit();
  Line("BEERS_LP_NODE_ROWS_LAYOUT")
      .i("builds", s.row_layout_builds)
      .i("ftran", s.row_layout_columns)
      .i("btran", s.row_layout_rows)
      .i("block_entries", s.row_layout_block_entries)
      .i("compaction_refactors", s.row_compaction_refactors)
      .emit();
  {
    static const char* const kStatus[] = {"opt",        "cutoff",  "infeas",
                                          "iterlim",    "timelim", "unreliable",
                                          "interrupted"};
    const long long status[] = {
        s.status[int(beers::lp::Status::kOptimal)],
        s.status[int(beers::lp::Status::kCutoff)],
        s.status[int(beers::lp::Status::kInfeasible)],
        s.status[int(beers::lp::Status::kIterationLimit)],
        s.status[int(beers::lp::Status::kTimeLimit)],
        s.status[int(beers::lp::Status::kUnreliable)],
        s.status[int(beers::lp::Status::kInterrupted)]};
    Line("BEERS_LP_NODE_SPARSE")
        .i("loads", s.loads)
        .i("native_starts", s.native_starts)
        .i("slack_starts", s.slack_starts)
        .i("cold", s.cold)
        .i("warm", s.warm)
        .i("full_diffs", s.full_diffs)
        .i("zero_pivot", s.zero_pivot)
        .i("edits", s.edits)
        .named("status", kStatus, status, 7)
        .i("iters", s.iterations)
        .i("declined_iters", s.declined_iterations)
        .i("log_replays", s.log_replays)
        .emit();
  }
  Line("BEERS_LP_NODE_SPARSE_CACHE")
      .i("hit_self", s.hit_self)
      .i("hit_tag", s.hit_tag)
      .i("hit_same", s.hit_same)
      .i("hit_hash", s.hit_hash)
      .i("cold_restore", s.cold_restores)
      .text("parent", std::to_string((long long)s.parent_starts) + "/" +
                          std::to_string((long long)s.parent_triggers) + "/" +
                          std::to_string((long long)st.parent_held) + "/" +
                          std::to_string((long long)s.parent_requests))
      .i("kept_peak", st.kept_peak)
      .i("wrong_unfix", s.parent_wrong)
      .i("derives", s.derives)
      .i("snapshots", s.snapshots)
      .f("snapshot_mb", s.snapshot_mb, 1)
      .i("shared_snapshots", s.shared_snapshots)
      .f("shared_mb", s.shared_mb, 1)
      .i("activations", s.activations)
      .i("activation_failed", s.activation_failures)
      .mb("retained_mb", double(st.retained_bytes))
      .mb("retained_peak_mb", double(st.retained_peak))
      .mb("cache_peak_mb", double(st.cache_bytes_peak))
      .mb("kept_peak_mb", double(st.kept_bytes_peak))
      .mb("kept_budget_mb", double(st.kept_budget))
      .i("peak_epochs", st.retained_epochs)
      .i("peak_tables", st.retained_tables)
      .i("kept_dead", st.kept_dead)
      .i("kept_evicted", st.kept_evicted)
      .i("kept_released", st.kept_released)
      .i("cache_byte_evictions", st.cache_byte_evictions)
      .i("mem_recounts", st.mem_recounts)
      .f("mem_s", st.mem_seconds, 3)
      .mb("resident_peak_mb", double(st.resident_peak))
      .mb("cache_resident_peak_mb", double(st.cache_resident_peak))
      .i("epoch_sleeps", st.epoch_sleeps)
      .i("epoch_wakes", s.epoch_wakes)
      .f("sleep_released_mb", st.sleep_released_mb, 1)
      .f("sleep_gcycles", st.sleep_gcycles, 3)
      .f("wake_gcycles", s.wake_gcycles, 3)
      .i("tally_walks", st.tally_walks)
      .i("tally_verify_mismatch", st.tally_verify_mismatch)
      .i("tally_sealed_peak", st.tally_sealed_peak)
      .emit();
  {
    static const char* const kNative[] = {"opt", "infeas", "cutoff", "other"};
    long long unproven_total = 0;
    for (int k = 0; k < kLpStatusCount; ++k) unproven_total += s.unproven_native[k];
    const long long unproven[] = {
        s.unproven_native[int(LpStatus::kOptimal)],
        s.unproven_native[int(LpStatus::kInfeasible)],
        s.unproven_native[int(LpStatus::kObjectiveCutoff)],
        lp_iface_beers_lp_report::otherStatuses(s.unproven_native,
                                             unproven_total)};
    Line("BEERS_LP_NODE_SPARSE_DECLINE")
        .seconds("engine", s.decline_seconds)
        .seconds("sync", s.decline_sync_seconds)
        .seconds("native", s.decline_native_seconds)
        .i("native_iters", s.decline_native_iterations)
        .i("next_solves", s.post_decline)
        .i("next_cold", s.post_decline_cold)
        .i("next_activation_refactors", s.post_decline_refactors)
        .seconds("next_seconds", s.post_decline_seconds)
        .named("unproven_native", kNative, unproven, 4)
        .i("unproven_probe", s.unproven_probe)
        .i("strict_failed", s.strict_failed)
        .i("absolute_refused", s.absolute_refused)
        .i("tolerance_claims", s.tolerance_claims)
        .emit();
    Line("BEERS_LP_NODE_SPARSE_TICKS")
        .f("charged", s.ticks, 0)
        .f("uncapped", route_->charge_uncapped, 0)
        .f("native_iters", route_->native_iteration_sum, 0)
        .f("native_rate",
           route_->native_iteration_sum > 0
               ? route_->native_tick_sum / route_->native_iteration_sum
               : 0.0,
           1)
        .emit();
    // Declines by reason (beers::lp::Decline), and the native status of the
    // solve after a decline (other: every attempt not accepted and not one
    // of the three, so it also counts non-shaped native solves).
    const char* reasons[beers::lp::kDeclineCount];
    long long declines[beers::lp::kDeclineCount];
    const int nreasons = beers::lp::kDeclineCount - 1;
    for (int k = 1; k <= nreasons; ++k) {
      reasons[k - 1] = beers::lp::declineName(beers::lp::Decline(k));
      declines[k - 1] = s.unreliable[k];
    }
    const long long after[] = {
        s.decline_native[int(LpStatus::kOptimal)],
        s.decline_native[int(LpStatus::kInfeasible)],
        s.decline_native[int(LpStatus::kObjectiveCutoff)],
        lp_iface_beers_lp_report::otherStatuses(s.decline_native,
                                             s.attempts - s.accepted)};
    Line("BEERS_LP_NODE_SPARSE_TIME")
        .seconds("warm", s.warm_seconds)
        .seconds("cold", s.cold_seconds)
        .seconds("declined", s.decline_seconds)
        .seconds("native", s.fallback_seconds)
        .seconds("load", s.load_seconds)
        .seconds("derive", s.derive_seconds)
        .seconds("snapshot", s.snapshot_seconds)
        .seconds("activation", s.activation_seconds)
        .seconds("sync", s.synchronize_seconds)
        .named("unreliable", reasons, declines, nreasons)
        .named("native_after_decline", kNative, after, 4)
        .emit();
    // The engine's recovery restarts by step, each by the decline reason
    // of the solve's first attempt: tried and answered, and the restarts'
    // iterations.
    long long tried[beers::lp::kRecoveryCount][beers::lp::kDeclineCount];
    long long answered[beers::lp::kRecoveryCount][beers::lp::kDeclineCount];
    for (int a = 1; a < beers::lp::kRecoveryCount; ++a)
      for (int k = 1; k <= nreasons; ++k) {
        tried[a][k - 1] = s.recovery_tried[a][k];
        answered[a][k - 1] = s.recovery_answered[a][k];
      }
    const int fresh = int(beers::lp::Recovery::kFreshBasis);
    const int entry = int(beers::lp::Recovery::kEntryBasis);
    const int standalone = int(beers::lp::Recovery::kStandalone);
    Line("BEERS_LP_NODE_SPARSE_RECOVERY")
        .named("fresh_tried", reasons, tried[fresh], nreasons)
        .named("fresh_answered", reasons, answered[fresh], nreasons)
        .i("fresh_iters", s.recovery_iterations[fresh])
        .named("entry_tried", reasons, tried[entry], nreasons)
        .named("entry_answered", reasons, answered[entry], nreasons)
        .i("entry_iters", s.recovery_iterations[entry])
        .named("standalone_tried", reasons, tried[standalone], nreasons)
        .named("standalone_answered", reasons, answered[standalone], nreasons)
        .i("standalone_iters", s.recovery_iterations[standalone])
        .emit();
  }
  {
    static const char* const kKernels[] = {"refactor", "chuzr",  "btran",
                                           "price",    "ratio",  "ftran",
                                           "tau",      "verify", "eta"};
    Line("BEERS_LP_NODE_SPARSE_KERNEL")
        .i("refactors", s.refactors)
        .i("bound_flips", s.bound_flips)
        .i("shifts", s.shifts)
        .i("primal_cleanups", s.primal_cleanups)
        .i("stalls", s.stalls)
        .i("accuracy", s.accuracy)
        .i("weight_seeds", s.weight_seeds)
        .namedGcycles("gcycles", kKernels, s.cycles, 9)
        .i("rejected_rows", s.rejected_rows)
        .i("aux_refines", s.aux_refines)
        .emit();
  }
  Line("BEERS_LP_NODE_SPARSE_REFACTORS")
      .list("reasons", s.refactor_reasons, beers::lp::kRefactorReasonCount)
      .listGcycles("extra_gcycles", s.extra_cycles, beers::lp::kExtraCycleCount)
      .listGcycles("pass_gcycles", s.pass_cycles, beers::lp::kPassCycleCount)
      .emit();
  {
    static const char* const kPhases[] = {"classify", "minor", "maps", "rest"};
    const double nb = s.minor[0] > 0 ? s.minor[0] : 1.0;
    Line("BEERS_LP_NODE_SPARSE_FACTOR")
        .i("refactor_calls", s.rprof_calls)
        .namedGcycles("gcycles", kPhases, s.rprof_cycles, 4)
        .f("builds", s.minor[0], 0)
        .f("k", s.minor[1] / nb, 1)
        .f("nnz", s.minor[2] / nb, 1)
        .f("fill", s.minor[3] / nb, 1)
        .f("singletons", s.minor[4] / nb, 1)
        .f("markowitz", s.minor[5] / nb, 1)
        .f("dense", s.minor[6] / nb, 1)
        .f("dense_builds", s.minor[7], 0)
        .f("dense_area", s.minor[7] > 0 ? s.minor[8] / s.minor[7] : 0.0, 1)
        .f("schur", s.minor[9] / nb, 1)
        .emit();
  }
  Line("BEERS_LP_NODE_SPARSE_BOXED")
      .i("scans", s.boxed_scans)
      .i("hits", s.boxed_hits)
      .i("flips", s.boxed_flips)
      .gcycles("gcycles", s.boxed_cycles)
      .emit();
}

const char* lpRouteColdReasonName(int reason) {
  static_assert(beers::lp::kDeclineCount <= kLpColdReasonCount,
                "the cold-decline tally holds every engine reason");
  return reason >= 0 && reason < beers::lp::kDeclineCount
             ? beers::lp::declineName(beers::lp::Decline(reason))
             : "?";
}
