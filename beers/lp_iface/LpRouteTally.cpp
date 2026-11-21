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
const int kStateFields = 9;

struct Tally {
  std::atomic<int64_t> cls[kLpRouteClassCount][kClassFields];
  std::atomic<int64_t> state[kStateFields];
  Tally() { reset(); }
  void reset() {
    for (auto& c : cls)
      for (auto& f : c) f.store(0, std::memory_order_relaxed);
    for (auto& f : state) f.store(0, std::memory_order_relaxed);
  }
};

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
  return workspace_loads || seeds || standard_solves;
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
    c.fallback_iterations = get(7);
    c.engine_us = get(8);
    c.fallback_us = get(9);
  }
  auto st = [&](int f) { return t.state[f].load(std::memory_order_relaxed); };
  out.workspace_loads = st(0);
  out.seeds = st(1);
  out.seed_failures = st(2);
  out.cold_starts = st(3);
  out.cold_restores = st(4);
  out.drops = st(5);
  out.standard_solves = st(6);
  out.standard_iterations = st(7);
  out.standard_us = st(8);
}

void lpRouteTallyEvent(LpRouteClass cls, LpRouteEvent event) {
  lp_iface_route_tally::tally().cls[int(cls)][int(event)].fetch_add(
      1, std::memory_order_relaxed);
}

void lpRouteTallyIterations(LpRouteClass cls, int64_t engine,
                            int64_t declined, int64_t fallback) {
  using namespace lp_iface_route_tally;
  add(tally().cls[int(cls)][5], engine);
  add(tally().cls[int(cls)][6], declined);
  add(tally().cls[int(cls)][7], fallback);
}

void lpRouteTallySeconds(LpRouteClass cls, double engine_seconds,
                         double fallback_seconds) {
  using namespace lp_iface_route_tally;
  add(tally().cls[int(cls)][8], micros(engine_seconds));
  add(tally().cls[int(cls)][9], micros(fallback_seconds));
}

void lpRouteTallyState(LpRouteStateEvent event) {
  lp_iface_route_tally::tally().state[int(event)].fetch_add(
      1, std::memory_order_relaxed);
}

void lpRouteTallyStandard(int64_t iterations, double seconds) {
  using namespace lp_iface_route_tally;
  Tally& t = tally();
  t.state[6].fetch_add(1, std::memory_order_relaxed);
  add(t.state[7], iterations > 0 ? iterations : 0);
  add(t.state[8], micros(seconds));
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
  }
  return "?";
}
