/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/LpRouteTally.cpp
 * @brief The process-wide route tally (LpRouteTally.h).
 */
#include "beers/lp_iface/LpRouteTally.h"

#include <atomic>

namespace lp_iface_route_tally {

const int kClassFields = 10;
const int kStateFields = 19;
const int kBlockFields = 7;

struct Tally {
  std::atomic<int64_t> cls[kLpRouteClassCount][kClassFields];
  std::atomic<int64_t> state[kStateFields];
  std::atomic<int64_t> refused[kLpRouteClassCount][kLpRouteRefusalCount];
  std::atomic<int64_t> block_cls[kLpRouteClassCount][5];
  std::atomic<int64_t> block[kBlockFields];
  std::atomic<int64_t> cold[kLpColdStageCount][kLpColdReasonCount];
  std::atomic<int64_t> heuristic[kLpRouteHeuristicCount][kLpColdReasonCount];
  std::atomic<int64_t> retries[kLpRouteHeuristicCount][2];
  Tally() { reset(); }
  void reset() {
    for (auto& c : cls)
      for (auto& f : c) f.store(0, std::memory_order_relaxed);
    for (auto& f : state) f.store(0, std::memory_order_relaxed);
    for (auto& c : refused)
      for (auto& f : c) f.store(0, std::memory_order_relaxed);
    for (auto& c : block_cls)
      for (auto& f : c) f.store(0, std::memory_order_relaxed);
    for (auto& f : block) f.store(0, std::memory_order_relaxed);
    for (auto& c : cold)
      for (auto& f : c) f.store(0, std::memory_order_relaxed);
    for (auto& c : heuristic)
      for (auto& f : c) f.store(0, std::memory_order_relaxed);
    for (auto& c : retries)
      for (auto& f : c) f.store(0, std::memory_order_relaxed);
  }
};

// Block solves running on this thread (LpRouteBlockScope).
thread_local int block_depth = 0;

Tally& tally() {
  static Tally t;
  return t;
}

int64_t micros(double seconds) {
  return seconds > 0 ? int64_t(seconds * 1e6 + 0.5) : 0;
}

void add(std::atomic<int64_t>& f, int64_t v) {
  if (v) f.fetch_add(v, std::memory_order_relaxed);
}

}  // namespace lp_iface_route_tally

bool LpRouteCounts::any() const {
  for (const LpRouteClassCounts& c : cls)
    if (c.offered) return true;
  return workspace_loads || standard_solves || seam_simplex_solves ||
         seam_basis_installs;
}

void lpRouteTallyReset() { lp_iface_route_tally::tally().reset(); }

void lpRouteTallyRead(LpRouteCounts& out) {
  using namespace lp_iface_route_tally;
  Tally& t = tally();
  out = LpRouteCounts();
  for (int k = 0; k < kLpRouteClassCount; ++k) {
    auto get = [&](int f) { return t.cls[k][f].load(std::memory_order_relaxed); };
    LpRouteClassCounts& c = out.cls[k];
    c.offered = get(0);
    c.answered = get(1);
    c.declined = get(2);
    c.unshaped = get(3);
    c.clamped = get(4);
    c.engine_iterations = get(5);
    c.declined_iterations = get(6);
    c.standard_iterations = get(7);
    c.engine_us = get(8);
    c.standard_us = get(9);
  }
  auto st = [&](int f) { return t.state[f].load(std::memory_order_relaxed); };
  out.workspace_loads = st(0);
  out.cold_starts = st(1);
  out.slack_starts = st(2);
  out.cold_restores = st(3);
  out.drops = st(4);
  out.standard_solves = st(5);
  out.standard_iterations = st(6);
  out.standard_us = st(7);
  out.recovered_fresh = st(8);
  out.recovered_entry = st(9);
  out.recovered_standalone = st(10);
  out.builtin_simplex_solves = st(11);
  out.builtin_simplex_iterations = st(12);
  out.seam_simplex_solves = st(13);
  out.seam_simplex_unanswered = st(14);
  out.seam_simplex_iterations = st(15);
  out.seam_basis_installs = st(16);
  out.small_pivot_restarts = st(17);
  out.small_pivot_answered = st(18);
  for (int k = 0; k < kLpRouteClassCount; ++k) {
    for (int r = 0; r < kLpRouteRefusalCount; ++r)
      out.refused[k][r] = t.refused[k][r].load(std::memory_order_relaxed);
    for (int e = 0; e < 5; ++e)
      out.block.cls[k][e] = t.block_cls[k][e].load(std::memory_order_relaxed);
  }
  auto bl = [&](int f) { return t.block[f].load(std::memory_order_relaxed); };
  out.block.lp_solves = bl(0);
  out.block.lp_iterations = bl(1);
  out.block.lp_us = bl(2);
  out.block.mip_solves = bl(3);
  out.block.mip_us = bl(4);
  out.block.standard_solves = bl(5);
  out.block.standard_iterations = bl(6);
  for (int k = 0; k < kLpColdStageCount; ++k)
    for (int r = 0; r < kLpColdReasonCount; ++r)
      out.cold_declines[k][r] = t.cold[k][r].load(std::memory_order_relaxed);
  for (int k = 0; k < kLpRouteHeuristicCount; ++k)
    for (int r = 0; r < kLpColdReasonCount; ++r)
      out.heuristic_declines[k][r] =
          t.heuristic[k][r].load(std::memory_order_relaxed);
  for (int k = 0; k < kLpRouteHeuristicCount; ++k)
    for (int r = 0; r < 2; ++r)
      out.heuristic_retries[k][r] =
          t.retries[k][r].load(std::memory_order_relaxed);
}

void lpRouteTallyHeuristicRetry(LpRouteClass cls, bool answered) {
  if (!lpRouteHeuristicClass(cls)) return;
  auto& r = lp_iface_route_tally::tally()
                .retries[int(cls) - kLpRouteHeuristicFirst];
  r[0].fetch_add(1, std::memory_order_relaxed);
  if (answered) r[1].fetch_add(1, std::memory_order_relaxed);
}

void lpRouteTallyHeuristicDecline(LpRouteClass cls, int reason) {
  if (!lpRouteHeuristicClass(cls)) return;
  if (reason < 0 || reason >= kLpColdReasonCount) reason = 0;
  lp_iface_route_tally::tally()
      .heuristic[int(cls) - kLpRouteHeuristicFirst][reason]
      .fetch_add(1, std::memory_order_relaxed);
}

void lpRouteTallyColdDecline(LpColdStage stage, int reason) {
  if (reason < 0 || reason >= kLpColdReasonCount) reason = 0;
  lp_iface_route_tally::tally().cold[int(stage)][reason].fetch_add(
      1, std::memory_order_relaxed);
}

const char* lpRouteColdStageName(LpColdStage stage) {
  switch (stage) {
    case LpColdStage::kReduced:
      return "reduced";
    case LpColdStage::kCleanup:
      return "clean-up";
    case LpColdStage::kDirect:
      return "direct";
  }
  return "?";
}

void lpRouteTallyEvent(LpRouteClass cls, LpRouteEvent event) {
  using namespace lp_iface_route_tally;
  tally().cls[int(cls)][int(event)].fetch_add(1, std::memory_order_relaxed);
  if (block_depth > 0)
    tally().block_cls[int(cls)][int(event)].fetch_add(
        1, std::memory_order_relaxed);
}

void lpRouteTallyRefused(LpRouteClass cls, LpRouteRefusal rule) {
  lp_iface_route_tally::tally().refused[int(cls)][int(rule)].fetch_add(
      1, std::memory_order_relaxed);
}

const char* lpRouteRefusalName(LpRouteRefusal rule) {
  switch (rule) {
    case LpRouteRefusal::kPresolve:
      return "presolve";
    case LpRouteRefusal::kMethod:
      return "method";
    case LpRouteRefusal::kStart:
      return "start";
    case LpRouteRefusal::kObjectSolve:
      return "object solve";
    case LpRouteRefusal::kIterationLimit:
      return "iteration limit";
    case LpRouteRefusal::kTimeLimit:
      return "time limit";
    case LpRouteRefusal::kInterrupt:
      return "interrupt";
  }
  return "?";
}

LpRouteBlockScope::LpRouteBlockScope() {
  ++lp_iface_route_tally::block_depth;
}
LpRouteBlockScope::~LpRouteBlockScope() {
  --lp_iface_route_tally::block_depth;
}

void lpRouteTallyBlockSolve(bool mip, int64_t iterations, double seconds) {
  using namespace lp_iface_route_tally;
  Tally& t = tally();
  if (mip) {
    t.block[3].fetch_add(1, std::memory_order_relaxed);
    add(t.block[4], micros(seconds));
  } else {
    t.block[0].fetch_add(1, std::memory_order_relaxed);
    add(t.block[1], iterations > 0 ? iterations : 0);
    add(t.block[2], micros(seconds));
  }
}

void lpRouteTallyIterations(LpRouteClass cls, int64_t engine,
                            int64_t declined, int64_t standard) {
  using namespace lp_iface_route_tally;
  add(tally().cls[int(cls)][5], engine);
  add(tally().cls[int(cls)][6], declined);
  add(tally().cls[int(cls)][7], standard);
}

void lpRouteTallySeconds(LpRouteClass cls, double engine_seconds,
                         double standard_seconds) {
  using namespace lp_iface_route_tally;
  add(tally().cls[int(cls)][8], micros(engine_seconds));
  add(tally().cls[int(cls)][9], micros(standard_seconds));
}

void lpRouteTallyState(LpRouteStateEvent event) {
  lp_iface_route_tally::tally().state[int(event)].fetch_add(
      1, std::memory_order_relaxed);
}

void lpRouteTallyRecovered(int step) {
  if (step < 1 || step > 3) return;
  lp_iface_route_tally::tally().state[7 + step].fetch_add(
      1, std::memory_order_relaxed);
}

void lpRouteTallySmallPivotRestart(int outcome) {
  if (outcome < 1) return;
  lp_iface_route_tally::Tally& t = lp_iface_route_tally::tally();
  t.state[17].fetch_add(1, std::memory_order_relaxed);
  if (outcome >= 2) t.state[18].fetch_add(1, std::memory_order_relaxed);
}

void lpRouteTallyStandard(int64_t iterations, double seconds) {
  using namespace lp_iface_route_tally;
  Tally& t = tally();
  t.state[5].fetch_add(1, std::memory_order_relaxed);
  add(t.state[6], iterations > 0 ? iterations : 0);
  add(t.state[7], micros(seconds));
}

void lpRouteTallyBuiltinSimplex(int64_t iterations) {
  using namespace lp_iface_route_tally;
  Tally& t = tally();
  t.state[11].fetch_add(1, std::memory_order_relaxed);
  add(t.state[12], iterations > 0 ? iterations : 0);
}

void lpRouteTallySeamSimplex(int64_t iterations, bool answered) {
  using namespace lp_iface_route_tally;
  Tally& t = tally();
  t.state[13].fetch_add(1, std::memory_order_relaxed);
  if (!answered) t.state[14].fetch_add(1, std::memory_order_relaxed);
  add(t.state[15], iterations > 0 ? iterations : 0);
}

void lpRouteTallySeamRepair() {
  lp_iface_route_tally::tally().state[16].fetch_add(1,
                                                    std::memory_order_relaxed);
}

void lpRouteTallyBlockStandard(int64_t iterations) {
  using namespace lp_iface_route_tally;
  if (block_depth <= 0) return;
  Tally& t = tally();
  t.block[5].fetch_add(1, std::memory_order_relaxed);
  add(t.block[6], iterations > 0 ? iterations : 0);
}

const char* lpRouteClassName(LpRouteClass cls) {
  switch (cls) {
    case LpRouteClass::kTree:
      return "tree";
    case LpRouteClass::kProbe:
      return "probe";
    case LpRouteClass::kCleanup:
      return "cleanup";
    case LpRouteClass::kFace:
      return "face";
    case LpRouteClass::kRoot:
      return "root";
    case LpRouteClass::kMipTree:
      return "mip";
    case LpRouteClass::kDive:
      return "dive";
    case LpRouteClass::kCold:
      return "cold";
    case LpRouteClass::kDvs:
      return "dvs";
    case LpRouteClass::kCompletion:
      return "completion";
    case LpRouteClass::kPolish:
      return "polish";
    case LpRouteClass::kPadmBlock:
      return "padm block";
    case LpRouteClass::kStrategyCuts:
      return "strategy cuts";
    case LpRouteClass::kFollowerCheck:
      return "follower check";
    case LpRouteClass::kUserDuals:
      return "user duals";
    case LpRouteClass::kRepair:
      return "repair";
    case LpRouteClass::kRounding:
      return "rounding";
  }
  return "?";
}
