// Thread-safety test of the pinlp engine (milestone M11b).
//
// Each pinlp engine (PinWorkspace + PinEngine objects) must be fully
// per-instance: no shared mutable statics (checkpoint stamps, serials,
// generations, RNG state, scratch), so that engines driven on different
// threads cannot affect each other.  The test drives a tree-like workload on
// random LPs -- derive / snapshot / activate / bound-edit solves / exports of
// snapshots (lean checkpoint expansion) -- once serially per LP to record a
// reference trace, then concurrently on several threads (two copies of each
// LP plus distinct LPs), and requires every concurrent trace to be bitwise
// identical to its serial reference.  Built with -fsanitize=thread it is the
// race detector for pin/.
//
// R97: a second workload releases the factor and exports of random snapshots
// (PinEngine::releaseForStart, the adapter's lean kept starts); its solves
// must reach the plain workload's status and objective at every step whose
// solve ran without an iteration limit, and its concurrent traces must also
// equal their serial reference.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <random>
#include <string>
#include <thread>
#include <vector>

#include "lp_iface/pin/PinEngine.h"

using namespace pinlp;

namespace {

uint64_t mix(uint64_t h, uint64_t v) {
  h ^= v + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
  return h;
}
uint64_t bits(double d) {
  uint64_t u;
  std::memcpy(&u, &d, sizeof u);
  return u;
}

// Random bounded LP: n columns in [0, u], m ranged / one-sided rows,
// ~30% density, a feasible point x0 inside the box.
LpModel randomLp(uint32_t seed, int m, int n) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> U(-1.0, 1.0);
  std::uniform_real_distribution<double> P(0.0, 1.0);
  LpModel md;
  md.num_col = n;
  md.num_row = m;
  md.col_cost.resize(size_t(n));
  md.col_lower.assign(size_t(n), 0.0);
  md.col_upper.resize(size_t(n));
  std::vector<double> x0(static_cast<size_t>(n));
  for (int j = 0; j < n; ++j) {
    md.col_cost[size_t(j)] = std::round(10 * U(rng));
    md.col_upper[size_t(j)] = 1 + std::floor(9 * P(rng));
    x0[size_t(j)] = md.col_upper[size_t(j)] * P(rng);
  }
  std::vector<std::vector<std::pair<int, double>>> cols(static_cast<size_t>(n));
  std::vector<double> act(size_t(m), 0.0);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < m; ++i)
      if (P(rng) < 0.3) {
        const double a = std::round(20 * U(rng)) / 4;
        if (a == 0) continue;
        cols[size_t(j)].push_back({i, a});
        act[size_t(i)] += a * x0[size_t(j)];
      }
  md.a_start.push_back(0);
  for (int j = 0; j < n; ++j) {
    for (const auto& e : cols[size_t(j)]) {
      md.a_index.push_back(e.first);
      md.a_value.push_back(e.second);
    }
    md.a_start.push_back(LpIndex(md.a_index.size()));
  }
  for (int i = 0; i < m; ++i) {
    const double r = P(rng);
    const double slack = 1 + 5 * P(rng);
    md.row_lower.push_back(r < 0.66 ? act[size_t(i)] - slack : -kLpInf);
    md.row_upper.push_back(r > 0.33 ? act[size_t(i)] + slack : kLpInf);
  }
  return md;
}

struct Node {
  std::unique_ptr<PinEngine> eng;
  std::vector<double> lo, up;
};

// The workload: a pool of tree nodes; each step derives a child of a random
// node (copy-before-mutate: the parent becomes a snapshot or shares its
// base), tightens one column bound and solves with a full bound diff; some
// steps read a snapshot's exports (lean expansion through the workspace's
// export cache, keyed by checkpoint stamp).  Returns a trace hash of every
// status, objective, iteration count, serial and exported value.
struct WorkloadStats {
  int solves = 0;
  int status[8] = {};
  int64_t snapshots = 0, shared = 0, activations = 0, iterations = 0, released = 0, refactors = 0;
};

struct StepResult {
  PinStatus status;
  double objective;
  bool limited;
};

uint64_t runWorkload(const LpModel& md, uint32_t seed, int steps, WorkloadStats* stats,
                     bool release = false, std::vector<StepResult>* trace = nullptr) {
  std::mt19937 rng(seed);
  auto ws = std::make_shared<PinWorkspace>();
  if (!ws->ds.load(md)) return 0;
  uint64_t h = 1469598103934665603ull;
  std::vector<Node> pool;
  {
    Node root;
    root.lo = md.col_lower;
    root.up = md.col_upper;
    root.eng.reset(new PinEngine(ws, LpBasis()));
    PinEdits ed;
    ed.full = true;
    ed.colLower = root.lo.data();
    ed.colUpper = root.up.data();
    ed.rowLower = md.row_lower.data();
    ed.rowUpper = md.row_upper.data();
    PinRequest req;
    const PinResult r = root.eng->solve(ed, req);
    if (stats) ++stats->status[int(r.status) & 7];
    h = mix(h, uint64_t(r.status));
    h = mix(h, bits(r.objective));
    pool.push_back(std::move(root));
  }
  int done = 1;
  for (int s = 0; s < steps; ++s) {
    Node& parent = pool[size_t(rng() % pool.size())];
    if (!parent.eng->hasState()) continue;
    if (rng() % 4 == 0) {
      // Exports of a (possibly snapshot, possibly lean) state.
      const std::vector<double>& x = parent.eng->colValues();
      for (double v : x) h = mix(h, bits(v));
      const std::vector<double>& y = parent.eng->rowDuals();
      for (double v : y) h = mix(h, bits(v));
    }
    Node child;
    child.lo = parent.lo;
    child.up = parent.up;
    child.eng.reset(new PinEngine(ws, *parent.eng));
    const int j = int(rng() % uint32_t(md.num_col));
    const double mid = std::floor(0.5 * (child.lo[size_t(j)] + child.up[size_t(j)]));
    if (rng() & 1)
      child.up[size_t(j)] = std::max(child.lo[size_t(j)], mid);
    else
      child.lo[size_t(j)] = std::min(child.up[size_t(j)], mid + 1);
    PinEdits ed;
    ed.full = true;
    ed.colLower = child.lo.data();
    ed.colUpper = child.up.data();
    ed.rowLower = md.row_lower.data();
    ed.rowUpper = md.row_upper.data();
    PinRequest req;
    if (rng() % 5 == 0) req.iterationLimit = 1 + rng() % 4;
    if (rng() % 5 == 0) req.cutoff = std::floor(parent.eng->objective()) + double(rng() % 8);
    const PinResult r = child.eng->solve(ed, req);
    ++done;
    if (trace) trace->push_back({r.status, r.objective, req.iterationLimit > 0});
    // The release draws from its own stream so both workloads walk one tree.
    if (release && (seed + uint32_t(s)) % 3 == 0) {
      Node& victim = pool[size_t((seed * 7u + uint32_t(s) * 13u) % pool.size())];
      if (victim.eng->releaseForStart() && stats) ++stats->released;
    }
    if (stats) {
      ++stats->status[int(r.status) & 7];
      stats->iterations += r.iterations;
    }
    h = mix(h, uint64_t(r.status));
    h = mix(h, bits(r.objective));
    h = mix(h, uint64_t(r.iterations));
    h = mix(h, child.eng->serial());
    if (pool.size() < 24)
      pool.push_back(std::move(child));
    else
      pool[size_t(rng() % pool.size())] = std::move(child);
  }
  if (stats) {
    stats->solves = done;
    stats->snapshots = ws->snapshots;
    stats->shared = ws->sharedSnapshots;
    stats->activations = ws->activations;
    stats->refactors = ws->ds.counters().activationRefactors;
  }
  return h;
}

}  // namespace

int main(int argc, char** argv) {
  const int steps = argc > 1 ? std::atoi(argv[1]) : 2000;
  struct Job {
    uint32_t lpSeed;
    int m, n;
  };
  const std::vector<Job> lps = {{11, 30, 40}, {23, 45, 35}, {37, 20, 60}};
  std::vector<LpModel> models;
  for (const Job& j : lps) models.push_back(randomLp(j.lpSeed, j.m, j.n));
  // Serial references.
  std::vector<uint64_t> ref(models.size());
  std::vector<WorkloadStats> refStats(models.size());
  for (size_t k = 0; k < models.size(); ++k)
    ref[k] = runWorkload(models[k], 1000 + uint32_t(k), steps, &refStats[k]);
  // Concurrent: two threads per LP, all at once, three rounds.
  int failures = 0;
  for (int round = 0; round < 3; ++round) {
    const size_t T = 2 * models.size();
    std::vector<uint64_t> got(T, 0);
    std::vector<std::thread> threads;
    for (size_t t = 0; t < T; ++t)
      threads.emplace_back([&, t]() {
        const size_t k = t % models.size();
        got[t] = runWorkload(models[k], 1000 + uint32_t(k), steps, nullptr);
      });
    for (std::thread& th : threads) th.join();
    for (size_t t = 0; t < T; ++t) {
      const size_t k = t % models.size();
      if (got[t] != ref[k] || ref[k] == 0) {
        ++failures;
        std::fprintf(stderr, "FAIL: round %d thread %zu lp %zu trace %016llx != serial %016llx\n", round, t, k,
                     (unsigned long long)got[t], (unsigned long long)ref[k]);
      }
    }
  }
  // R97: released starts reach the same solves.
  for (size_t k = 0; k < models.size(); ++k) {
    std::vector<StepResult> plain, lean;
    WorkloadStats ls;
    runWorkload(models[k], 1000 + uint32_t(k), steps, nullptr, false, &plain);
    const uint64_t leanRef = runWorkload(models[k], 1000 + uint32_t(k), steps, &ls, true, &lean);
    int mismatches = 0;
    for (size_t a = 0; a < plain.size() && a < lean.size(); ++a) {
      const StepResult &p = plain[a], &q = lean[a];
      if (p.limited || q.limited) continue;
      const bool sameStatus = p.status == q.status;
      const bool sameObj = p.status != PinStatus::kOptimal ||
                           std::fabs(p.objective - q.objective) <= 1e-6 * (1 + std::fabs(p.objective));
      if (!sameStatus || !sameObj) {
        if (mismatches++ < 5)
          std::fprintf(stderr, "FAIL: lp %zu step %zu released start status %d obj %.12g vs plain %d %.12g\n", k,
                       a, int(q.status), q.objective, int(p.status), p.objective);
      }
    }
    // Released starts must have been claimed (activation refactors).
    if (plain.size() != lean.size() || ls.released == 0 || ls.refactors <= refStats[k].refactors) ++mismatches;
    failures += mismatches;
    std::thread th([&]() {
      if (runWorkload(models[k], 1000 + uint32_t(k), steps, nullptr, true) != leanRef) ++failures;
    });
    const uint64_t again = runWorkload(models[k], 1000 + uint32_t(k), steps, nullptr, true);
    th.join();
    if (again != leanRef) ++failures;
    std::printf("lp %zu released starts: %lld releases, %lld activation refactors (plain %lld), %zu steps, %d mismatches\n",
                k, (long long)ls.released, (long long)ls.refactors, (long long)refStats[k].refactors, lean.size(),
                mismatches);
  }
  for (size_t k = 0; k < models.size(); ++k)
  {
    const WorkloadStats& w = refStats[k];
    std::printf("lp %zu: %d solves (status", k, w.solves);
    for (int st = 0; st < 8; ++st) std::printf(" %d", w.status[st]);
    std::printf("), %lld iterations, %lld snapshots, %lld shared, %lld activations, trace %016llx\n",
                (long long)w.iterations, (long long)w.snapshots, (long long)w.shared, (long long)w.activations,
                (unsigned long long)ref[k]);
  }
  std::printf("pin threads: %s (%d failures)\n", failures ? "FAIL" : "ok", failures);
  return failures ? 1 : 0;
}
