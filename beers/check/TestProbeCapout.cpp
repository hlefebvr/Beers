// The complementarity probe's cap-out miss run, driven on a hand-built
// model through HighsMipSolverData::probePass.
//
// The path (rebase mode, i.e. the probe route on the engine): forced sides
// that stop at the probe LP's iteration cap form a cap-out run; once the run
// holds kProbeCapout capped solves and kProbeCapoutSecs of effort the LP is
// paused for 8 evals.  The first LP-backed eval after the pause is a retry.
// A retry that converges WITHOUT refuting (a converged miss) neither ends
// the run nor lifts the pause: the LP is paused again at the same length
// ("[probe-capout] LP paused again ... after a converged miss").  Only an
// LP refutation resets both.
//
// The model is a set of independent gadgets, one complementarity pair
// (h, t) each, with k rows x_i - t - z_i <= 0 (i = 1..k):
//   min -sum x_i + cz sum z_i - 0.01 t + 0.01 h,
//   x, z, h in [0, 1], t in [0, 2].
// The LP optimum is x = 1, z = 0, t = 2, h = 0 with every row slack at -1
// (non-degenerate, every row slack basic).  Side A of the pair (t <= 0)
// makes all k rows infeasible by 1; each row can be repaired only by its
// own x_i or z_i, so the dual simplex needs exactly k pivots and the
// objective rises by k * min(cz, 1) + 0.02.  Propagation cannot help (with
// t = 0 the row still admits x_i = z_i = 1).  Side B (h <= 0) is a no-op.
//   hard  gadgets: k = 210 > the probe's 200-iteration cap, side A caps;
//   easy  gadgets: k = 2, cz = 0.1, side A converges in 2 pivots, rise 0.22;
//   refute gadget: k = 2, cz = 0.6, side A rises by 1.22: refuted at the
//                  objective bound after its second pivot.
// With the cutoff at the LP optimum + 1 only the refute gadgets' side A is
// refuted: the decision is h <= 0, which the LP optimum (a complementary
// point below the cutoff) satisfies.  The refutation takes two pivots in the
// first run.  A second run (issue #170) puts a one-pivot refute gadget at
// the retry instead:
//   quick refute gadget: k = 1, cz = 1.0, side A rises by 1.02 after its
//                  single pivot: refuted at the objective bound.
// A forced side that ends after at most one pivot on the engine is classed
// as a no-op force and touches neither the run nor the pause, unless the LP
// refutes it: the refutation is tested first, so the quick refute gadget
// ends the pause like the two-pivot one.  Before #170 it was taken for a
// no-op, the LP stayed paused and the next converged miss paused it again.
//
// The effort floor of the run (kProbeCapoutSecs) is met by setting the
// existing work-rate setting BEERS_TICKS_PER_SEC to one tick per effort
// second; the effort gates (futility, tail) are off through
// ProbePassConfig::effort_gates.  The probe LP census (BEERS_LP_PROBE_LOG)
// is the observation point: one PROBELP line per solve and the PROBEPASS
// line with the pass's capout_pauses and miss_repauses.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "Highs.h"
#include "beers/mip/ProbePass.h"
#include "TestUtil.hpp"
#include "mip/HighsDomain.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

namespace {
using beers_test::check;

constexpr const char* kCensusPath = "probe_capout_census.log";

struct Gadget {
  HighsInt t, h;  // pair (s = h, lambda = t)
  int k;
  double cz;
};

struct Model {
  HighsLp lp;
  std::vector<Gadget> gadgets;
  std::vector<double> optimum;  // the complementary LP optimum
};

// Column-wise model of the gadgets in this order; pair index = gadget index.
Model buildModel(const std::vector<std::pair<int, double>>& spec) {
  Model m;
  HighsLp& lp = m.lp;
  std::vector<HighsInt> start{0}, index;
  std::vector<double> value;
  HighsInt row = 0;
  auto addCol = [&](double cost, double lo, double up, double opt,
                    const std::vector<std::pair<HighsInt, double>>& entries) {
    lp.col_cost_.push_back(cost);
    lp.col_lower_.push_back(lo);
    lp.col_upper_.push_back(up);
    m.optimum.push_back(opt);
    for (const auto& e : entries) {
      index.push_back(e.first);
      value.push_back(e.second);
    }
    start.push_back((HighsInt)index.size());
    return (HighsInt)lp.col_cost_.size() - 1;
  };
  for (const auto& g : spec) {
    const int k = g.first;
    const double cz = g.second;
    std::vector<std::pair<HighsInt, double>> t_entries;
    for (int i = 0; i < k; ++i) t_entries.push_back({row + i, -1.0});
    Gadget gd;
    gd.k = k;
    gd.cz = cz;
    gd.t = addCol(-0.01, 0.0, 2.0, 2.0, t_entries);
    gd.h = addCol(0.01, 0.0, 1.0, 0.0, {});
    for (int i = 0; i < k; ++i) addCol(-1.0, 0.0, 1.0, 1.0, {{row + i, 1.0}});
    for (int i = 0; i < k; ++i) addCol(cz, 0.0, 1.0, 0.0, {{row + i, -1.0}});
    for (int i = 0; i < k; ++i) {
      lp.row_lower_.push_back(-kHighsInf);
      lp.row_upper_.push_back(0.0);
    }
    row += k;
    m.gadgets.push_back(gd);
    lp.bilevel_.pairs.emplace_back(gd.h, gd.t);
  }
  lp.num_col_ = (HighsInt)lp.col_cost_.size();
  lp.num_row_ = row;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_ = start;
  lp.a_matrix_.index_ = index;
  lp.a_matrix_.value_ = value;
  return m;
}

// One census line as key -> value (the leading tag under "tag").
std::map<std::string, std::string> parseLine(const std::string& line) {
  std::map<std::string, std::string> kv;
  std::istringstream in(line);
  std::string tok;
  in >> tok;
  kv["tag"] = tok;
  while (in >> tok) {
    const size_t eq = tok.find('=');
    if (eq != std::string::npos) kv[tok.substr(0, eq)] = tok.substr(eq + 1);
  }
  return kv;
}

struct Solve {
  std::string kind;
  int st, lpst, ref;
  long long it;
  size_t ev;
};

// Census lines written from byte `offset` on (the file is shared by the
// runs of this process; each run reads only its own pass).
std::streamoff censusSize() {
  std::ifstream in(kCensusPath, std::ios::ate);
  if (!in.good()) return 0;
  const std::streamoff size = in.tellg();
  return size > 0 ? size : 0;
}

// `retry_refute`: the gadget of pair 14, the refutable pair a retry reaches.
void capoutMissRun(const char* label, std::pair<int, double> retry_refute) {
  std::printf("=== %s: retry refute gadget k = %d, cz = %g\n", label,
              retry_refute.first, retry_refute.second);
  // Layout of the scan (N pairs, one eval per side): the propagation-only
  // sweep takes 2N evals, the pre-sniff the last four pairs (8 evals, on a
  // copy at its own 1000-iteration cap, so nothing caps out there), then the
  // column loop walks `order` from the front, pair p's side A at eval
  // 2N + 9 + 2p.  Pairs 0-2 cap out (the run; the pause starts after pair 2's
  // side A), the pause skips 8 evals (pair 3, hard, is never solved), and
  // the retries land on the side A of pairs 6, 10 and 14: 6 and 10 are easy
  // (converged misses: paused again), 14 refutes (the run and the pause end;
  // the LP is back for every following eval).
  const std::pair<int, double> hard{210, 0.001}, easy{2, 0.1}, refute{2, 0.6};
  std::vector<std::pair<int, double>> spec;
  for (int i = 0; i < 4; ++i) spec.push_back(hard);     // pairs 0-3
  for (int i = 0; i < 10; ++i) spec.push_back(easy);    // pairs 4-13
  spec.push_back(retry_refute);                         // pair 14
  for (int i = 0; i < 8; ++i) spec.push_back(easy);     // pairs 15-22
  spec.push_back(refute);                               // pair 23: pre-sniff
  Model model = buildModel(spec);
  const size_t num_pairs = model.gadgets.size();
  const std::vector<size_t> refute_pairs{14, num_pairs - 1};

  Highs owner;
  owner.setOptionValue("output_flag", false);
  owner.setOptionValue("threads", 1);
  check(owner.initializeMultiThreading() == HighsStatus::kOk, "scheduler");
  HighsOptions options = owner.getOptions();
  options.presolve = "off";
  HighsCallback callback(nullptr);
  HighsSolution solution;
  HighsMipSolver mip(callback, options, model.lp, solution);
  HighsProfiling profiling;
  profiling.multi_threaded = false;
  profiling.initialize(mip.timer_, false);
  mip.setProfiling(&profiling);
  mip.mipdata_.reset(new HighsMipSolverData(mip));
  HighsMipSolverData& data = *mip.mipdata_;
  data.feastol = options.mip_feasibility_tolerance;
  data.epsilon = options.small_matrix_value;
  data.setupDomainPropagation();

  // The root LP, then the probe LP seeded from it as the root probe does
  // (the probe's 200-iteration cap, no recovery re-solve, the probe route).
  HighsLpRelaxation& rootlp = data.getLp();
  rootlp.setProfiling(&profiling);
  rootlp.loadModel();
  const HighsLpRelaxation::Status root_st = rootlp.run();
  check(root_st == HighsLpRelaxation::Status::kOptimal, "root LP optimal");
  double opt_obj = 0.0;
  for (HighsInt j = 0; j < model.lp.num_col_; ++j)
    opt_obj += model.lp.col_cost_[j] * model.optimum[j];
  const std::vector<double>& root_x = rootlp.getSolution().col_value;
  double max_dev = root_x.size() == model.optimum.size() ? 0.0 : kHighsInf;
  for (size_t j = 0; j < root_x.size() && j < model.optimum.size(); ++j)
    max_dev = std::max(max_dev, std::fabs(root_x[j] - model.optimum[j]));
  std::printf("root LP point: objective %.9g, max deviation %g\n", opt_obj,
              max_dev);
  check(max_dev < 1e-9, "root LP optimum is the complementary point");
  data.complementarityProbeSeedLp(rootlp);
  HighsLpRelaxation* lp = data.compl_probe_.lp.get();
  check(lp != nullptr, "probe LP seeded");
  if (!lp) return;
  check(lp->beersLpProbeEnabled(), "probe route on (rebase mode)");

  // The cutoff is also the MIP's upper limit, as for every production call
  // (the root probe passes upper_limit itself): a solve stopped at the
  // objective bound builds its dual proof against upper_limit
  // (HighsLpRelaxation::storeDualUBProof), which must be finite (#176).
  const double cutoff = opt_obj + 1.0;
  data.upper_limit = cutoff;
  std::vector<size_t> order(num_pairs);
  for (size_t i = 0; i < num_pairs; ++i) order[i] = i;
  HighsDomain dom(data.getDomain());
  std::atomic<bool> cancel{false};
  std::vector<HighsDomainChange> out;
  beers::mip::ProbePassConfig config;
  config.effort_gates = false;
  std::fflush(nullptr);
  const std::streamoff census_offset = censusSize();
  const bool proved =
      data.probePass(dom, lp, cutoff, order, /*stall_limit=*/1000, cancel, out,
                     config, beers::mip::ProbePassOutputs());
  std::fflush(nullptr);

  // --- Outcome: no closure claimed (an improving point exists), the refute
  // gadget decided, every decision satisfied by that improving point.
  check(!proved, "no root closure claimed");
  bool all_valid = true;
  std::vector<bool> decided(num_pairs, false);
  for (const HighsDomainChange& d : out) {
    if (d.isRow || d.column < 0 || d.column >= model.lp.num_col_) {
      all_valid = false;
      continue;
    }
    const double v = model.optimum[d.column];
    if (d.boundtype == HighsBoundType::kUpper ? v > d.boundval + 1e-9
                                              : v < d.boundval - 1e-9)
      all_valid = false;
    for (size_t p = 0; p < num_pairs; ++p)
      if (d.column == model.gadgets[p].h &&
          d.boundtype == HighsBoundType::kUpper && d.boundval == 0.0)
        decided[p] = true;
  }
  std::printf("decisions %zu\n", out.size());
  check(decided[refute_pairs[0]],
        "the refutable pair reached by a retry is decided (h <= 0)");
  check(decided[refute_pairs[1]],
        "the refutable pair of the pre-sniff is decided (h <= 0)");
  check(all_valid, "every decision holds at the improving point");
  check(out.size() == refute_pairs.size(), "nothing else is decided");

  // --- The path: read the pass's census.
  std::ifstream in(kCensusPath);
  check(in.good(), "census readable");
  in.seekg(census_offset);
  std::vector<Solve> sides;
  long long capout_pauses = -1, miss_repauses = -1;
  std::string line;
  while (std::getline(in, line)) {
    auto kv = parseLine(line);
    if (kv["tag"] == "PROBEPASS") {
      capout_pauses = std::atoll(kv["capout_pauses"].c_str());
      miss_repauses = std::atoll(kv["miss_repauses"].c_str());
    } else if (kv["tag"] == "PROBELP" && kv["kind"].rfind("col", 0) == 0 &&
               kv["ph"] == "1") {
      Solve s;
      s.kind = kv["kind"];
      s.st = std::atoi(kv["st"].c_str());
      s.lpst = std::atoi(kv["lpst"].c_str());
      s.ref = std::atoi(kv["ref"].c_str());
      s.it = std::atoll(kv["it"].c_str());
      s.ev = (size_t)std::atoll(kv["ev"].c_str());
      sides.push_back(s);
    }
  }
  std::printf("census: %zu column-loop side solves, capout_pauses=%lld "
              "miss_repauses=%lld\n",
              sides.size(), capout_pauses, miss_repauses);
  for (const Solve& s : sides)
    std::printf("  ev=%zu kind=%s st=%d lpst=%d it=%lld ref=%d\n", s.ev,
                s.kind.c_str(), s.st, s.lpst, s.it, s.ref);
  check(capout_pauses >= 1, "the cap-out run paused the LP");
  check(miss_repauses >= 1, "a converged miss paused the LP again");

  // The sequence behind the counters (gaps of >= 8 evals between two
  // column-loop solves are the pauses).
  auto gapBefore = [&](size_t n) {
    return n > 0 && sides[n].ev >= sides[n - 1].ev + 8;
  };
  size_t first_gap = 0;
  while (first_gap < sides.size() && !gapBefore(first_gap)) ++first_gap;
  size_t capped_before = 0;
  for (size_t n = 0; n < first_gap; ++n)
    if (sides[n].lpst == int(LpStatus::kIterationLimit)) ++capped_before;
  check(first_gap < sides.size() && capped_before >= 3,
        "three capped sides, then the LP pauses");
  const int optimal = int(HighsLpRelaxation::Status::kOptimal);
  size_t repauses = 0, reset_at = sides.size();
  long long reset_it = -1;
  for (size_t n = first_gap; n < sides.size(); ++n) {
    if (!gapBefore(n)) continue;  // only the retries
    const Solve& s = sides[n];
    if (s.ref == 1) {
      reset_at = n;
      reset_it = s.it;
      break;
    }
    // A converged miss as a retry: the next solve is again 8 evals away.
    if (s.st == optimal && s.it >= 2 && n + 1 < sides.size() &&
        gapBefore(n + 1))
      ++repauses;
  }
  check(repauses >= 1 && (long long)repauses <= miss_repauses,
        "converged misses as retries pause the LP again");
  // No gadget after the refuting retry caps, so with the run and the pause
  // ended no later solve is a retry: every following eval is solved.  (A
  // refutation taken for a no-op leaves the LP paused: its next converged
  // miss pauses it again.)
  bool no_pause_after = reset_at + 2 < sides.size();
  for (size_t n = reset_at + 1; n < sides.size(); ++n)
    if (gapBefore(n)) no_pause_after = false;
  check(no_pause_after,
        "a refuting retry ends the pause: the LP solves every later eval");
  // The refuting retry needed the gadget's k pivots (one for the quick
  // gadget: the case of issue #170).
  check(reset_it == retry_refute.first,
        "the refuting retry took the gadget's pivot count");
  owner.resetGlobalScheduler(true);
}
}  // namespace

int main() {
  // Before anything reads them (each is latched on first use).
  setenv("BEERS_TICKS_PER_SEC", "1", 1);
  // The census writer truncates the file at its first line, so a file left
  // by an earlier run of this test would give a wrong start offset.
  std::remove(kCensusPath);
  setenv("BEERS_LP_PROBE_LOG", kCensusPath, 1);
  setenv("BEERS_PROBE_TRACE", "1", 1);
  capoutMissRun("two-pivot refutation", {2, 0.6});
  capoutMissRun("one-pivot refutation", {1, 1.0});
  return beers_test::failures ? 1 : 0;
}
