// pin-cleanup-replay: open-loop replay of a lambda-cleanup LP trace
// (HBS_LAMBDA_CLEANUP_TRACE, format in highs/mip/HighsLambdaCleanup.cpp)
// against the resident native solver and the pinlp cleanup lane (M6b).
//
//   pin-cleanup-replay FILE.trace [--cpu C] [--arms native,pin] [--reps R]
//                      [--tsv FILE] [--max-calls N]
//
// Each arm is one LP backend (the default composite) per traced worker LP, configured as
// buildWorkerLp configures it (output off, presolve off, serial, the traced
// iteration limit, carried densities / DSE weights); the pin arm enables
// the cleanup lane (enablePinCleanup), the native arm does not.  Every call
// applies the traced sparse edits and then runs run()'s own solve sequence
// (warm; non-Optimal -> cold retry; Infeasible on a system with mixed rows
// -> cold probe with the mixed rows freed, restored afterwards), so the LP
// at every call is the captured one whatever either solver returned
// (open loop: no output of a call feeds a later input).
//
// Reports per arm: outcomes (cleaned / fallback / prune), iterations, us per
// call (edits + solves; best of --reps passes), charged work; for the
// native arm its agreement with the CAPTURED outcomes (G0: outcome, the
// objective of the final Optimal solve within 1e-7 relative, incoming
// basis hash); between the arms: outcome agreement, objective
// disagreements (1e-7 relative), prunes claimed by one arm only,
// certificates (cleaned points primal feasible within 1e-6 relative,
// prune claims with a verified Farkas ray) and the agreement of the product
// pick argmax |primal| * |cleaned dual| over the raw-violated pairs (the
// tree-impact proxy).
#include "lp_iface/pin/PinTimers.h"
#include "pin_bench_platform.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "Highs.h"
#include "lp_iface/HighsLpBackend.h"
#include "lp_iface/PinlpBackend.h"
#include "lp_iface/PinCleanupLane.h"
#include "lp_iface/LpSolverInterface.h"

namespace {

struct Model {
  int wid = -1;
  int n = 0, m = 0;
  long long iterlimit = -1;
  bool selfContained = false;
  double feastol = 1e-6;
  LpModel lp;
  std::vector<int> mixed;
};
struct Edit {
  int index;
  double a, b;
};
struct Cand {
  int pair, col;
  double primal, dual;
};
struct Solve {
  char kind;
  int status;
  double objective;
  long long iterations;
  long long ns;
};
struct Call {
  int wid = -1;
  long long id = -1, parent = -1;
  int depth = -1;
  uint64_t hash = 0;
  std::vector<Cand> cand;
  std::vector<Edit> b, o, r;
  std::vector<Solve> solves;
  bool probe = false;
  int result = 0;
  long long nodeIters = -1;  // N record (R31): node LP iterations, -1 unknown
  long long weighted = -1;   // N record: cleanup columns with w != 0
  int qChanged = -1;         // Q record: cleaned duals changed the pick
  long long qCand = -1;      // Q record: branching candidates
  std::vector<double> cleaned;
};
struct Event {
  bool model;
  size_t index;
};

double parseD(const char* s, char** end) { return std::strtod(s, end); }

bool readTrace(const char* path, std::vector<Model>& models, std::vector<Call>& calls,
               std::vector<Event>& events) {
  std::ifstream in(path);
  if (!in) return false;
  std::string line;
  Model* cm = nullptr;
  Call* cc = nullptr;
  auto doubles = [](const std::string& l, std::vector<double>& out) {
    out.clear();
    const char* p = l.c_str() + 1;
    char* end;
    for (;;) {
      while (*p == ' ') ++p;
      if (!*p) break;
      out.push_back(parseD(p, &end));
      if (end == p) break;
      p = end;
    }
  };
  auto ints = [](const std::string& l, std::vector<long long>& out) {
    out.clear();
    const char* p = l.c_str() + 1;
    char* end;
    for (;;) {
      while (*p == ' ') ++p;
      if (!*p) break;
      out.push_back(std::strtoll(p, &end, 10));
      if (end == p) break;
      p = end;
    }
  };
  std::vector<double> dv;
  std::vector<long long> iv;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    const char t = line[0];
    std::istringstream ss(line.substr(1));
    if (t == 'M') {
      models.emplace_back();
      cm = &models.back();
      long long gen, nnz;
      std::string feastol;
      ss >> cm->wid >> gen >> cm->n >> cm->m >> nnz >> cm->iterlimit;
      int sc;
      ss >> sc >> feastol;
      cm->selfContained = sc != 0;
      cm->feastol = std::strtod(feastol.c_str(), nullptr);
      cm->lp.num_col = cm->n;
      cm->lp.num_row = cm->m;
      events.push_back({true, models.size() - 1});
      cc = nullptr;
    } else if (cm && !cc && t == 'c') {
      doubles(line, cm->lp.col_cost);
    } else if (cm && !cc && t == 'l') {
      doubles(line, cm->lp.col_lower);
    } else if (cm && !cc && t == 'u') {
      doubles(line, cm->lp.col_upper);
    } else if (cm && !cc && t == 'L') {
      doubles(line, cm->lp.row_lower);
    } else if (cm && !cc && t == 'U') {
      doubles(line, cm->lp.row_upper);
    } else if (cm && !cc && t == 's') {
      ints(line, iv);
      cm->lp.a_start.assign(iv.begin(), iv.end());
    } else if (cm && !cc && t == 'i') {
      ints(line, iv);
      cm->lp.a_index.assign(iv.begin(), iv.end());
    } else if (cm && !cc && t == 'v') {
      doubles(line, cm->lp.a_value);
    } else if (cm && !cc && t == 'x') {
      ints(line, iv);
      if (!iv.empty()) cm->mixed.assign(iv.begin() + 1, iv.end());
    } else if (t == 'C') {
      calls.emplace_back();
      cc = &calls.back();
      std::string h;
      ss >> cc->wid >> cc->id >> cc->parent >> cc->depth >> h;
      cc->hash = std::strtoull(h.c_str(), nullptr, 16);
      events.push_back({false, calls.size() - 1});
    } else if (cc && t == 'K') {
      size_t k;
      ss >> k;
      std::string a, b, c, d;
      for (size_t i = 0; i < k; ++i) {
        ss >> a >> b >> c >> d;
        cc->cand.push_back({std::atoi(a.c_str()), std::atoi(b.c_str()),
                            std::strtod(c.c_str(), nullptr), std::strtod(d.c_str(), nullptr)});
      }
    } else if (cc && (t == 'b' || t == 'r' || t == 'o')) {
      size_t k;
      ss >> k;
      std::vector<Edit>& e = t == 'b' ? cc->b : t == 'r' ? cc->r : cc->o;
      std::string a, b, c;
      for (size_t i = 0; i < k; ++i) {
        ss >> a >> b;
        Edit ed{std::atoi(a.c_str()), std::strtod(b.c_str(), nullptr), 0.0};
        if (t != 'o') {
          ss >> c;
          ed.b = std::strtod(c.c_str(), nullptr);
        }
        e.push_back(ed);
      }
    } else if (cc && t == 'S') {
      Solve s;
      std::string kind, obj;
      ss >> kind >> s.status >> obj >> s.iterations >> s.ns;
      s.kind = kind.empty() ? '?' : kind[0];
      s.objective = std::strtod(obj.c_str(), nullptr);
      cc->solves.push_back(s);
    } else if (cc && t == 'N') {
      ss >> cc->nodeIters >> cc->weighted;
    } else if (t == 'Q') {
      int wid;
      long long id;
      int ch;
      long long nc;
      ss >> wid >> id >> ch >> nc;
      for (size_t k = calls.size(); k-- > 0;)
        if (calls[k].wid == wid && calls[k].id == id) {
          calls[k].qChanged = ch;
          calls[k].qCand = nc;
          break;
        }
    } else if (cc && t == 'P') {
      cc->probe = true;
    } else if (cc && t == 'E') {
      size_t k;
      ss >> cc->result >> k;
      std::string a;
      for (size_t i = 0; i < k; ++i) {
        ss >> a;
        cc->cleaned.push_back(std::strtod(a.c_str(), nullptr));
      }
      cc = nullptr;
    }
  }
  // drop a truncated last call (no E line)
  if (!calls.empty() && cc == &calls.back()) {
    calls.pop_back();
    events.pop_back();
  }
  return true;
}

struct ArmLp {
  std::unique_ptr<LpSolverInterface> lp;
  const Model* model = nullptr;
  std::vector<double> cl, cu, rl, ru, cost;
  // PCR_PARENT_BASIS: optimal bases by call id, the previous call's id
  std::map<long long, LpBasis> bases;
  long long lastId = -1;
};

struct CallOut {
  int result = 0;           // 0 fallback, 1 cleaned, 2 prune
  int finalStatus = -1;     // LpStatus of the last solve
  double objective = std::nan("");
  long long iterations = 0;
  int solves = 0;
  double us = 1e300;
  double editUs = 1e300;
  double work = 0;
  uint64_t inHash = 0;
  double maxViol = 0;       // cleaned: max relative bound / row violation
  int farkas = -1;          // prune: 1 verified ray, 0 no / failed
  int pick = -1;
  double referee = std::nan("");  // --referee: tight cold native optimum
  std::vector<double> cvals;      // --cand: cleaned value per candidate
  double massAll = 0;             // --cand: sum |x_j| over all columns
  double massFree = 0;            // --cand: sum |x_j| over free columns
  int nzFree = 0, nzBounded = 0;  // --cand: nonzero free / bounded columns
  // R31: engine counters of this call (pin arm): dual-loop iterations,
  // primal phase-2 iterations, primal entries, cost-edit solve, lane
  // fallback (native) iterations
  long long dualIt = 0, primIt = 0, nativeIt = 0;
  int primEntry = 0, costEdit = 0;
};

uint64_t basisHash(LpSolverInterface& lp) {
  LpBasis basis;
  if (lp.getBasis(basis) == LpReturn::kError || !basis.valid) return 0;
  uint64_t hash = 1469598103934665603ULL;
  for (LpBasisStatus st : basis.col_status) {
    hash ^= (uint64_t)st + 1;
    hash *= 1099511628211ULL;
  }
  for (LpBasisStatus st : basis.row_status) {
    hash ^= (uint64_t)st + 1;
    hash *= 1099511628211ULL;
  }
  return hash;
}

bool buildArm(ArmLp& arm, const Model& model, bool pin) {
  arm.lp = createLpSolver(LpBackendKind::kHiGHS);
  if (!arm.lp) return false;
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.presolve = LpToggle::kOff;
  settings.threads = LpThreads::kSerial;
  settings.iteration_limit = model.iterlimit < 0 ? kLpCountInf : LpCount(model.iterlimit);
  if (arm.lp->configure(settings) == LpReturn::kError) return false;
  HighsLpBackend* h = HighsLpBackend::from(arm.lp.get());
  h->setHighsOptionValue("simplex_carry_densities", true);
  h->setHighsOptionValue("simplex_carry_dse_weights", true);
  // Before the load (the backend's configuration) and after it (the lane
  // is dropped and re-armed by a model load).
  PinlpBackend* engine = PinlpBackend::from(arm.lp.get());
  if (engine) engine->enablePinCleanup(pin);
  if (arm.lp->loadModel(model.lp) == LpReturn::kError) return false;
  if (engine) engine->enablePinCleanup(pin);
  arm.model = &model;
  arm.cl = model.lp.col_lower;
  arm.cu = model.lp.col_upper;
  arm.rl = model.lp.row_lower;
  arm.ru = model.lp.row_upper;
  arm.cost = model.lp.col_cost;
  return true;
}

// Farkas certificate check for the system rl <= A x <= ru, cl <= x <= cu.
bool verifyFarkas(const ArmLp& arm, const LpSparseVector& y) {
  const LpModel& m = arm.model->lp;
  std::vector<double> yd(size_t(m.num_row), 0.0);
  for (LpIndex k = 0; k < y.count; ++k) yd[size_t(y.index[size_t(k)])] = y.array[size_t(y.index[size_t(k)])];
  for (int sign = 1; sign >= -1; sign -= 2) {
    double scale = 0;
    // min over row box of (s y)^T r
    double minYR = 0;
    bool finite = true;
    for (int i = 0; i < m.num_row && finite; ++i) {
      const double v = sign * yd[size_t(i)];
      if (v == 0) continue;
      const double bnd = v > 0 ? arm.rl[size_t(i)] : arm.ru[size_t(i)];
      if (!std::isfinite(bnd)) finite = false;
      minYR += v * bnd;
      scale = std::max(scale, std::fabs(v * bnd));
    }
    if (!finite) continue;
    // z_j = y^T a_j in long double; a column on an infinite side is ignored
    // only when |z_j| is at rounding level (2 (nnz_j + 1) u sum |y_i a_ij|,
    // the engine's own rule), anything larger voids the certificate.
    double maxDX = 0;
    for (int j = 0; j < m.num_col && finite; ++j) {
      long double dl = 0;
      double dabs = 0;
      for (LpIndex k = m.a_start[size_t(j)]; k < m.a_start[size_t(j) + 1]; ++k) {
        const double t = sign * yd[size_t(m.a_index[size_t(k)])] * m.a_value[size_t(k)];
        dl += t;
        dabs += std::fabs(t);
      }
      const double d = double(dl);
      if (d == 0) continue;
      const double tau = 2.0 * double(m.a_start[size_t(j) + 1] - m.a_start[size_t(j)] + 1) *
                         1.1102230246251565e-16 * dabs;
      const double bnd = d > 0 ? arm.cu[size_t(j)] : arm.cl[size_t(j)];
      if (!std::isfinite(bnd) && std::fabs(d) <= tau) continue;
      if (!std::isfinite(bnd) && std::getenv("PCR_DEBUG_FARKAS"))
        std::fprintf(stderr, "  col %d d %.3e bounds [%g, %g]\n", j, d, arm.cl[size_t(j)], arm.cu[size_t(j)]);
      if (!std::isfinite(bnd)) finite = false;
      maxDX += d * bnd;
      scale = std::max(scale, std::fabs(d * bnd));
    }
    if (finite && minYR > maxDX + 1e-9 * std::max(1.0, scale)) return true;
    if (std::getenv("PCR_DEBUG_FARKAS"))
      std::fprintf(stderr, "farkas sign %d finite %d minYR %.17g maxDX %.17g scale %g count %d\n",
                   sign, int(finite), minYR, maxDX, scale, int(y.count));
  }
  return false;
}

double maxViolation(const ArmLp& arm, const std::vector<double>& x, bool dump = false) {
  const LpModel& m = arm.model->lp;
  double viol = 0;
  if (dump) {
    for (int j = 0; j < m.num_col; ++j)
      if (x[size_t(j)] < arm.cl[size_t(j)] - 1e-10 || x[size_t(j)] > arm.cu[size_t(j)] + 1e-10)
        std::fprintf(stderr, "  col %d x %.12g [%.12g, %.12g] cost %g\n", j, x[size_t(j)], arm.cl[size_t(j)], arm.cu[size_t(j)], arm.cost[size_t(j)]);
    std::vector<double> act(size_t(m.num_row), 0.0), amax(size_t(m.num_row), 0.0);
    for (int j = 0; j < m.num_col; ++j)
      for (LpIndex k = m.a_start[size_t(j)]; k < m.a_start[size_t(j) + 1]; ++k) {
        act[size_t(m.a_index[size_t(k)])] += m.a_value[size_t(k)] * x[size_t(j)];
        amax[size_t(m.a_index[size_t(k)])] = std::max(amax[size_t(m.a_index[size_t(k)])], std::fabs(m.a_value[size_t(k)]));
      }
    for (int i = 0; i < m.num_row; ++i)
      if (act[size_t(i)] < arm.rl[size_t(i)] - 1e-10 || act[size_t(i)] > arm.ru[size_t(i)] + 1e-10)
        std::fprintf(stderr, "  row %d act %.12g [%.12g, %.12g] amax %g\n", i, act[size_t(i)], arm.rl[size_t(i)], arm.ru[size_t(i)], amax[size_t(i)]);
  }
  for (int j = 0; j < m.num_col; ++j) {
    const double v = x[size_t(j)];
    viol = std::max(viol, (arm.cl[size_t(j)] - v) / std::max(1.0, std::fabs(arm.cl[size_t(j)])));
    viol = std::max(viol, (v - arm.cu[size_t(j)]) / std::max(1.0, std::fabs(arm.cu[size_t(j)])));
  }
  std::vector<double> act(size_t(m.num_row), 0.0);
  for (int j = 0; j < m.num_col; ++j)
    for (LpIndex k = m.a_start[size_t(j)]; k < m.a_start[size_t(j) + 1]; ++k)
      act[size_t(m.a_index[size_t(k)])] += m.a_value[size_t(k)] * x[size_t(j)];
  for (int i = 0; i < m.num_row; ++i) {
    viol = std::max(viol, (arm.rl[size_t(i)] - act[size_t(i)]) / std::max(1.0, std::fabs(arm.rl[size_t(i)])));
    viol = std::max(viol, (act[size_t(i)] - arm.ru[size_t(i)]) / std::max(1.0, std::fabs(arm.ru[size_t(i)])));
  }
  return viol;
}

int productPick(const Call& c, const std::vector<double>* x) {
  int best = -1;
  double bs = -1;
  for (const Cand& k : c.cand) {
    const double d = x && k.col >= 0 && size_t(k.col) < x->size() ? (*x)[size_t(k.col)] : k.dual;
    const double s = std::fabs(k.primal) * std::fabs(d);
    if (s > bs) {
      bs = s;
      best = k.pair;
    }
  }
  return best;
}

// A fresh native solve of the arm's current LP, cold, tolerances 1e-9.
double refereeObjective(const ArmLp& arm) {
  LpModel model = arm.model->lp;
  model.col_lower = arm.cl;
  model.col_upper = arm.cu;
  model.row_lower = arm.rl;
  model.row_upper = arm.ru;
  model.col_cost = arm.cost;
  std::unique_ptr<LpSolverInterface> lp = createLpSolver(LpBackendKind::kHiGHS);
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.presolve = LpToggle::kOff;
  settings.threads = LpThreads::kSerial;
  settings.primal_feasibility_tolerance = 1e-9;
  settings.dual_feasibility_tolerance = 1e-9;
  lp->configure(settings);
  lp->loadModel(model);
  LpSolveRequest req;
  LpSolveResult res;
  lp->solve(req, res);
  return res.status == LpStatus::kOptimal ? res.objective : std::nan("");
}

// run()'s solve sequence on one arm.  Edits are applied inside the timing.
void runCall(ArmLp& arm, const Call& c, CallOut& out, bool measureOnly) {
  LpSolverInterface& lp = *arm.lp;
  if (!measureOnly) out.inHash = basisHash(lp);
  std::vector<LpIndex> idx;
  std::vector<double> v1, v2;
  const double work0 = lp.effort();
  const auto t0 = std::chrono::steady_clock::now();
  if (!c.b.empty()) {
    idx.clear(); v1.clear(); v2.clear();
    for (const Edit& e : c.b) { idx.push_back(e.index); v1.push_back(e.a); v2.push_back(e.b); }
    lp.changeColBounds(LpIndex(idx.size()), idx.data(), v1.data(), v2.data());
  }
  if (!c.o.empty()) {
    idx.clear(); v1.clear();
    for (const Edit& e : c.o) {
      idx.push_back(e.index); v1.push_back(e.a);
    }
    if (!idx.empty()) lp.changeColCosts(LpIndex(idx.size()), idx.data(), v1.data());
  }
  if (!c.r.empty()) {
    idx.clear(); v1.clear(); v2.clear();
    for (const Edit& e : c.r) { idx.push_back(e.index); v1.push_back(e.a); v2.push_back(e.b); }
    lp.changeRowBounds(LpIndex(idx.size()), idx.data(), v1.data(), v2.data());
  }
  const auto tEdit = std::chrono::steady_clock::now();
  LpSolveRequest req;
  req.hints = kLpHintBilevelCleanup;
  LpSolveResult res;
  int solves = 0;
  long long iters = 0;
  req.start = LpStart::kWarm;
  // PCR_PARENT_BASIS=1: a call whose parent is not the previous call warm
  // starts from the parent's optimal basis (what a per-node basis store
  // would give); =2 also when the parent is the previous call (no-op).
  static const int parentBasis = std::getenv("PCR_PARENT_BASIS") ? std::atoi(std::getenv("PCR_PARENT_BASIS")) : 0;
  if (parentBasis > 0 && c.parent >= 0 && c.parent != arm.lastId) {
    auto it = arm.bases.find(c.parent);
    if (it != arm.bases.end()) lp.setBasis(it->second);
  }
  // R31 per-call engine counters (pin arm)
  const pinlp::DualSimplex* eng = nullptr;
  if (const PinlpBackend* h = PinlpBackend::from(arm.lp.get())) eng = h->pinCleanupEngine();
  long long c0It = 0, c0Prim = 0, c0Entry = 0, c0Cost = 0, l0It = 0;
  auto laneIts = [&]() -> long long {
    const PinlpBackend* h = PinlpBackend::from(arm.lp.get());
    return h ? (long long)h->pinCleanupStats().iterations : 0;
  };
  if (eng) {
    const pinlp::Counters& cc0 = eng->counters();
    c0It = cc0.iterations; c0Prim = cc0.primalPhase2Iterations;
    c0Entry = cc0.primalEntries; c0Cost = cc0.costEditSolves;
  }
  l0It = laneIts();
  lp.solve(req, res);
  ++solves;
  iters += std::max<LpCount>(0, res.simplex_iterations);
  LpReturn rs = LpReturn::kOk;
  if (res.status != LpStatus::kOptimal) {
    req.start = LpStart::kCold;
    rs = lp.solve(req, res);
    ++solves;
    iters += std::max<LpCount>(0, res.simplex_iterations);
  }
  const LpStatus stReal = res.status;
  if (!measureOnly) {
    if (eng) {
      const pinlp::Counters& cc1 = eng->counters();
      out.primIt = cc1.primalPhase2Iterations - c0Prim;
      out.dualIt = (cc1.iterations - c0It) - out.primIt;
      out.primEntry = int(cc1.primalEntries - c0Entry);
      out.costEdit = int(cc1.costEditSolves - c0Cost);
    }
    out.nativeIt = iters - (laneIts() - l0It);
  }
  if (parentBasis > 0) {
    arm.lastId = c.id;
    if (stReal == LpStatus::kOptimal) {
      LpBasis b;
      if (lp.getBasis(b) != LpReturn::kError && b.valid) arm.bases[c.id] = b;
    }
  }
  int result = 0;
  bool probed = false;
  LpSolveResult probeRes;
  if (rs != LpReturn::kError) {
    if (stReal == LpStatus::kOptimal) {
      result = 1;
    } else if (stReal == LpStatus::kInfeasible) {
      if (arm.model->selfContained) {
        result = 2;
      } else if ((int)arm.model->mixed.size() < arm.model->m) {
        for (int r : arm.model->mixed) {
          const LpIndex ri = r;
          const double lo = -kLpInf, up = kLpInf;
          lp.changeRowBounds(1, &ri, &lo, &up);
        }
        req.start = LpStart::kCold;
        const LpReturn ps = lp.solve(req, probeRes);
        ++solves;
        iters += std::max<LpCount>(0, probeRes.simplex_iterations);
        probed = true;
        if (ps != LpReturn::kError && probeRes.status == LpStatus::kInfeasible) result = 2;
      }
    }
  }
  const auto t1 = std::chrono::steady_clock::now();
  const double us = std::chrono::duration<double, std::micro>(t1 - t0).count();
  out.us = std::min(out.us, us);
  out.editUs = std::min(out.editUs, std::chrono::duration<double, std::micro>(tEdit - t0).count());
  // mirrors of the captured LP (after the edits)
  for (const Edit& e : c.b) { arm.cl[size_t(e.index)] = e.a; arm.cu[size_t(e.index)] = e.b; }
  for (const Edit& e : c.r) { arm.rl[size_t(e.index)] = e.a; arm.ru[size_t(e.index)] = e.b; }
  for (const Edit& e : c.o)
    arm.cost[size_t(e.index)] = e.a;
  if (measureOnly) {
    if (probed) {
      for (int r : arm.model->mixed) {
        const LpIndex ri = r;
        lp.changeRowBounds(1, &ri, &arm.rl[size_t(r)], &arm.ru[size_t(r)]);
      }
    }
    return;
  }
  out.work = lp.effort() - work0;
  out.result = result;
  out.finalStatus = int(res.status);
  out.solves = solves;
  out.iterations = iters;
  if (result == 1) {
    out.objective = res.objective;
    static const bool referee = std::getenv("PCR_REFEREE") != nullptr;
    if (referee) {
      double capObj = std::nan("");
      for (const Solve& sv : c.solves)
        if (sv.kind != 'p' && sv.status == int(LpStatus::kOptimal)) capObj = sv.objective;
      if (!(std::fabs(out.objective - capObj) <= 1e-7 * std::max(1.0, std::fabs(capObj))))
        out.referee = refereeObjective(arm);
    }
    const std::vector<double> x = lp.colValues();
    static const long long dumpCall = std::getenv("PCR_DUMP_CALL") ? std::atoll(std::getenv("PCR_DUMP_CALL")) : -1;
    out.maxViol = maxViolation(arm, x, c.id == dumpCall);
    if (c.id == dumpCall) {
      double cx = 0;
      for (size_t j = 0; j < x.size(); ++j) cx += arm.cost[j] * x[j];
      std::fprintf(stderr, "  reported obj %.12g  c^T x (mirror costs) %.12g\n", res.objective, cx);
      if (const PinlpBackend* h = PinlpBackend::from(arm.lp.get()))
        if (const pinlp::DualSimplex* ds = h->pinCleanupEngine())
          for (int j = 0; j < ds->numCol(); ++j)
            if (ds->colCost(j) != arm.cost[size_t(j)])
              std::fprintf(stderr, "  cost mismatch col %d engine %.12g mirror %.12g\n", j, ds->colCost(j), arm.cost[size_t(j)]);
    }
    out.pick = productPick(c, &x);
    out.cvals.clear();
    for (const Cand& k : c.cand)
      out.cvals.push_back(k.col >= 0 && size_t(k.col) < x.size() ? x[size_t(k.col)] : k.dual);
    out.massAll = 0;
    out.massFree = 0;
    out.nzFree = out.nzBounded = 0;
    for (size_t j = 0; j < x.size(); ++j) {
      const bool fr = arm.cl[j] <= -kLpInf && arm.cu[j] >= kLpInf;
      out.massAll += std::fabs(x[j]);
      if (fr) out.massFree += std::fabs(x[j]);
      if (std::fabs(x[j]) > 1e-9) ++(fr ? out.nzFree : out.nzBounded);
    }
  } else {
    out.pick = productPick(c, nullptr);
  }
  if (result == 2) {
    // The certificate of the solve that proved it (probe: rows freed).
    bool has = false;
    LpSparseVector y;
    lp.getFarkasRay(has, y);
    if (probed) {
      std::vector<double> rl = arm.rl, ru = arm.ru;
      for (int r : arm.model->mixed) { arm.rl[size_t(r)] = -kLpInf; arm.ru[size_t(r)] = kLpInf; }
      out.farkas = has && verifyFarkas(arm, y) ? 1 : 0;
      arm.rl = rl;
      arm.ru = ru;
    } else {
      out.farkas = has && verifyFarkas(arm, y) ? 1 : 0;
    }
  }
  if (probed) {
    for (int r : arm.model->mixed) {
      const LpIndex ri = r;
      lp.changeRowBounds(1, &ri, &arm.rl[size_t(r)], &arm.ru[size_t(r)]);
    }
  }
}

struct ArmRun {
  std::string name;
  bool pin = false;
  std::vector<CallOut> out;
  PinCleanupStats lane;
  pinlp::Counters ds;
};

void runArm(ArmRun& arm, const std::vector<Model>& models, const std::vector<Call>& calls,
            const std::vector<Event>& events, size_t maxCalls, int reps) {
  arm.out.assign(calls.size(), CallOut());
  for (int rep = 0; rep < reps; ++rep) {
    std::vector<ArmLp> lps;
    auto armOf = [&](int wid) -> ArmLp& {
      if (size_t(wid) >= lps.size()) lps.resize(size_t(wid) + 1);
      return lps[size_t(wid)];
    };
    auto harvest = [&](ArmLp& a) {
      if (!a.lp || rep != 0) return;
      const PinlpBackend* h = PinlpBackend::from(a.lp.get());
      if (!h) return;
      const auto& s = h->pinCleanupStats();
      arm.lane.solves += s.solves; arm.lane.warm += s.warm; arm.lane.cold += s.cold;
      arm.lane.answered += s.answered; arm.lane.fallbacks += s.fallbacks;
      arm.lane.not_shaped += s.not_shaped; arm.lane.full_edits += s.full_edits;
      arm.lane.iterations += s.iterations; arm.lane.primal_iterations += s.primal_iterations;
      arm.lane.seconds += s.seconds; arm.lane.fallback_seconds += s.fallback_seconds;
      for (int i = 0; i < pinlp::kPinStatusCount; ++i) arm.lane.status[i] += s.status[i];
      for (int i = 0; i < pinlp::kPinDeclineCount; ++i) arm.lane.unreliable[i] += s.unreliable[i];
      for (int i = 0; i < kLpStatusCount; ++i) arm.lane.fallback_status[i] += s.fallback_status[i];
      if (const pinlp::DualSimplex* ds = h->pinCleanupEngine()) {
        const pinlp::Counters& c = ds->counters();
        arm.ds.solves += c.solves; arm.ds.coldSolves += c.coldSolves; arm.ds.warmSolves += c.warmSolves;
        arm.ds.zeroPivotSolves += c.zeroPivotSolves; arm.ds.iterations += c.iterations;
        arm.ds.primalEntries += c.primalEntries; arm.ds.primalRuns += c.primalRuns;
        arm.ds.primalPhase2Iterations += c.primalPhase2Iterations;
        arm.ds.costEditSolves += c.costEditSolves; arm.ds.refactors += c.refactors;
        arm.ds.costShifts += c.costShifts; arm.ds.primalCleanups += c.primalCleanups;
        arm.ds.boundPerturbations += c.boundPerturbations; arm.ds.unboundedClaims += c.unboundedClaims;
        arm.ds.dualRefines += c.dualRefines; arm.ds.rayExempts += c.rayExempts;
        for (int k = 0; k < 10; ++k) arm.ds.cycles[k] += c.cycles[k];
        for (int k = 0; k < 20; ++k) arm.ds.extraCycles[k] += c.extraCycles[k];
        for (int k = 0; k < 7; ++k) arm.ds.primalCycles[k] += c.primalCycles[k];
        for (int k = 0; k < pinlp::kRefactorReasonCount; ++k) arm.ds.refactorReasons[k] += c.refactorReasons[k];
      }
    };
    size_t done = 0;
    for (const Event& ev : events) {
      if (ev.model) {
        const Model& m = models[ev.index];
        ArmLp& a = armOf(m.wid);
        harvest(a);
        a = ArmLp();
        if (!buildArm(a, m, arm.pin)) {
          std::fprintf(stderr, "arm %s: model %zu refused\n", arm.name.c_str(), ev.index);
          std::exit(2);
        }
        continue;
      }
      if (done >= maxCalls) break;
      ++done;
      const Call& c = calls[ev.index];
      ArmLp& a = armOf(c.wid);
      if (!a.lp) continue;
      runCall(a, c, arm.out[ev.index], rep != 0);
    }
    for (ArmLp& a : lps) harvest(a);
  }
}

bool sameObjective(double a, double b) {
  return std::fabs(a - b) <= 1e-7 * std::max(1.0, std::fabs(b));
}

double median(std::vector<double> v) {
  if (v.empty()) return 0;
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}

}  // namespace

int main(int argc, char** argv) {
  // Kernel cycle counters on for the reports (R4: off by default in the
  // solver); HBS_PIN_TIMERS=0 measures without them.
  {
    const char* e = std::getenv("HBS_PIN_TIMERS");
    pinlp::setPinTimers(e == nullptr || std::atoi(e) != 0);
  }
  if (argc < 2) {
    std::fprintf(stderr, "usage: %s FILE.trace [--cpu C] [--arms native,pin] [--reps R] [--tsv FILE] [--max-calls N]\n", argv[0]);
    return 1;
  }
  const char* path = argv[1];
  int cpu = -1, reps = 1;
  size_t maxCalls = size_t(-1);
  std::string arms = "native,pin", tsv, candPath;
  for (int a = 2; a < argc; ++a) {
    const std::string k = argv[a];
    if (k == "--cpu" && a + 1 < argc) cpu = std::atoi(argv[++a]);
    else if (k == "--arms" && a + 1 < argc) arms = argv[++a];
    else if (k == "--reps" && a + 1 < argc) reps = std::max(1, std::atoi(argv[++a]));
    else if (k == "--tsv" && a + 1 < argc) tsv = argv[++a];
    else if (k == "--max-calls" && a + 1 < argc) maxCalls = size_t(std::atoll(argv[++a]));
    else if (k == "--cand" && a + 1 < argc) candPath = argv[++a];
  }
  if (cpu >= 0 && !pinbench::pinToCpu(cpu))
    std::fprintf(stderr, "--cpu %d: CPU affinity not supported on this platform, ignored\n", cpu);
  std::vector<Model> models;
  std::vector<Call> calls;
  std::vector<Event> events;
  if (!readTrace(path, models, calls, events)) {
    std::fprintf(stderr, "cannot read %s\n", path);
    return 1;
  }
  const size_t ncalls = std::min(calls.size(), maxCalls);
  std::printf("trace %s: models=%zu calls=%zu", path, models.size(), calls.size());
  if (!models.empty())
    std::printf(" (n=%d m=%d mixed=%zu selfcontained=%d)", models[0].n, models[0].m,
                models[0].mixed.size(), int(models[0].selfContained));
  std::printf("\n");

  std::vector<ArmRun> runs;
  if (arms.find("native") != std::string::npos) { runs.emplace_back(); runs.back().name = "native"; }
  if (arms.find("pin") != std::string::npos) { runs.emplace_back(); runs.back().name = "pin"; runs.back().pin = true; }
  for (ArmRun& r : runs) runArm(r, models, calls, events, ncalls, reps);

  for (const ArmRun& r : runs) {
    long long cnt[3] = {0, 0, 0}, it = 0, farkasOk = 0, farkasBad = 0, viol = 0;
    double us = 0, work = 0, maxViol = 0, editUs = 0;
    std::vector<double> usv;
    for (size_t i = 0; i < ncalls; ++i) {
      const CallOut& o = r.out[i];
      ++cnt[o.result];
      it += o.iterations;
      us += o.us;
      editUs += o.editUs;
      usv.push_back(o.us);
      work += o.work;
      if (o.result == 2) (o.farkas == 1 ? farkasOk : farkasBad)++;
      if (o.result == 1) {
        maxViol = std::max(maxViol, o.maxViol);
        if (o.maxViol > 1e-6) ++viol;
      }
    }
    std::printf("arm %-6s edit_us/call=%.1f ", r.name.c_str(), ncalls ? editUs / ncalls : 0);
    std::printf("arm %-6s calls=%zu cleaned=%lld fallback=%lld prune=%lld iters=%lld it/call=%.2f us/call=%.1f median=%.1f work/call=%.0f prune_farkas=%lld/%lld cleaned_viol>1e-6=%lld max_viol=%.2e\n",
                r.name.c_str(), ncalls, cnt[1], cnt[0], cnt[2], it, ncalls ? double(it) / ncalls : 0,
                ncalls ? us / ncalls : 0, median(usv), ncalls ? work / ncalls : 0, farkasOk,
                farkasOk + farkasBad, viol, maxViol);
    if (r.pin) {
      const auto& s = r.lane;
      std::printf("  lane solves=%lld warm=%lld cold=%lld answered=%lld fallbacks=%lld not_shaped=%lld full_edits=%lld status=opt:%lld,cutoff:%lld,infeas:%lld,iterlim:%lld,timelim:%lld,unreliable:%lld,unbounded:%lld unreliable=",
                  (long long)s.solves, (long long)s.warm, (long long)s.cold, (long long)s.answered,
                  (long long)s.fallbacks, (long long)s.not_shaped, (long long)s.full_edits,
                  (long long)s.status[1], (long long)s.status[2], (long long)s.status[3],
                  (long long)s.status[4], (long long)s.status[5], (long long)s.status[6],
                  (long long)s.status[7]);
      for (int i = 1; i < int(pinlp::PinDecline::kCount); ++i)
        if (s.unreliable[i]) std::printf("%s:%lld,", pinlp::pinDeclineName(pinlp::PinDecline(i)), (long long)s.unreliable[i]);
      std::printf(" fallback_native_by_status=");
      for (int i = 0; i < kLpStatusCount; ++i) std::printf("%s%lld", i ? "," : "", (long long)s.fallback_status[i]);
      std::printf("\n");
      const auto& d = r.ds;
      std::printf("  engine solves=%lld cold=%lld warm=%lld zero_pivot=%lld iters=%lld primal_entries=%lld primal_runs=%lld primal_iters=%lld cost_edit_solves=%lld refactors=%lld shifts=%lld primal_cleanups=%lld bound_perturb=%lld unbounded=%lld dual_refines=%lld ray_exempts=%lld\n",
                  (long long)d.solves, (long long)d.coldSolves, (long long)d.warmSolves,
                  (long long)d.zeroPivotSolves, (long long)d.iterations, (long long)d.primalEntries,
                  (long long)d.primalRuns, (long long)d.primalPhase2Iterations,
                  (long long)d.costEditSolves, (long long)d.refactors, (long long)d.costShifts,
                  (long long)d.primalCleanups, (long long)d.boundPerturbations,
                  (long long)d.unboundedClaims, (long long)d.dualRefines, (long long)d.rayExempts);
      std::printf("  refactor_reasons=");
      for (int k = 0; k < pinlp::kRefactorReasonCount; ++k) std::printf("%s%lld", k ? "," : "", (long long)r.ds.refactorReasons[k]);
      std::printf("\n");
      const double g = 1e3 * double(ncalls);  // kcycles per call (rep 0)
      std::printf("  kcycles/call: refactor %.2f chuzr %.2f btran %.2f price %.2f ratio %.2f ftran %.2f tau %.2f verify %.2f eta %.2f seed %.2f |",
                  d.cycles[0] / g, d.cycles[1] / g, d.cycles[2] / g, d.cycles[3] / g, d.cycles[4] / g,
                  d.cycles[5] / g, d.cycles[6] / g, d.cycles[7] / g, d.cycles[8] / g, d.cycles[9] / g);
      std::printf(" extra:");
      for (int k = 0; k < 20; ++k) std::printf(" %d:%.2f", k, d.extraCycles[k] / g);
      std::printf(" | primal:");
      for (int k = 0; k < 7; ++k) std::printf(" %d:%.2f", k, d.primalCycles[k] / g);
      std::printf("\n");
    }
  }
  // G0: native arm vs the capture.
  const ArmRun* nat = nullptr;
  const ArmRun* pin = nullptr;
  for (const ArmRun& r : runs) (r.pin ? pin : nat) = &r;
  if (nat) {
    long long outcome = 0, obj = 0, objN = 0, hash = 0, pick = 0, pickN = 0;
    double capUs = 0;
    long long capIt = 0;
    for (size_t i = 0; i < ncalls; ++i) {
      const Call& c = calls[i];
      const CallOut& o = nat->out[i];
      if (o.result == c.result) ++outcome;
      if (c.hash == o.inHash) ++hash;
      double capObj = std::nan("");
      for (const Solve& s : c.solves) {
        capUs += s.ns * 1e-3;
        capIt += std::max(0LL, s.iterations);
        if (s.kind != 'p' && s.status == int(LpStatus::kOptimal)) capObj = s.objective;
      }
      if (c.result == 1 && o.result == 1) {
        ++objN;
        if (sameObjective(o.objective, capObj)) ++obj;
        std::vector<double> x;  // the captured cleaned values, by candidate
        int best = -1;
        double bs = -1;
        for (size_t k = 0; k < c.cand.size(); ++k) {
          const double d = c.cand[k].col >= 0 ? c.cleaned[k] : c.cand[k].dual;
          const double s = std::fabs(c.cand[k].primal) * std::fabs(d);
          if (s > bs) { bs = s; best = c.cand[k].pair; }
        }
        ++pickN;
        if (best == o.pick) ++pick;
      }
    }
    std::printf("G0 native-vs-capture: outcome %lld/%zu (%.3f%%) objective %lld/%lld basis_hash %lld/%zu pick %lld/%lld; captured solve us/call=%.1f it/call=%.2f\n",
                outcome, ncalls, ncalls ? 100.0 * outcome / ncalls : 0, obj, objN, hash, ncalls,
                pick, pickN, ncalls ? capUs / ncalls : 0, ncalls ? double(capIt) / ncalls : 0);
  }
  if (nat && pin) {
    long long agree = 0, objDis = 0, objN = 0, falsePrune = 0, missedPrune = 0, pick = 0, pickN = 0;
    long long pinOnlyClean = 0, natOnlyClean = 0;
    long long refUnknown = 0, refPinExact = 0, refPinBelow = 0, refPinAbove = 0;
    double maxBelow = 0, maxAbove = 0;
    std::vector<double> ratio;
    int shown = 0;
    for (size_t i = 0; i < ncalls; ++i) {
      const CallOut& a = nat->out[i];
      const CallOut& b = pin->out[i];
      if (a.result == b.result) ++agree;
      if (b.result == 2 && a.result != 2) ++falsePrune;
      if (a.result == 2 && b.result != 2) ++missedPrune;
      if (b.result == 1 && a.result != 1) ++pinOnlyClean;
      if (a.result == 1 && b.result != 1) ++natOnlyClean;
      if (a.result == 1 && b.result == 1) {
        ++objN;
        if (!sameObjective(b.objective, a.objective)) {
          ++objDis;
          if (std::isnan(b.referee)) ++refUnknown;
          else if (sameObjective(b.objective, b.referee)) ++refPinExact;
          else if (b.objective < b.referee) { ++refPinBelow; maxBelow = std::max(maxBelow, b.referee - b.objective); }
          else { ++refPinAbove; maxAbove = std::max(maxAbove, b.objective - b.referee); }
          if (shown++ < 10)
            std::printf("  objective disagreement call %zu: native %.12g pin %.12g\n", i, a.objective, b.objective);
        }
        ++pickN;
        if (a.pick == b.pick) ++pick;
      }
    }
    if (objDis)
      std::printf("  disagreements vs referee (cold native, tol 1e-9): pin_exact(native off) %lld pin_below %lld (max abs %.3g) pin_above %lld (max abs %.3g) no_referee %lld\n",
                  refPinExact, refPinBelow, maxBelow, refPinAbove, maxAbove, refUnknown);
    double usA = 0, usB = 0;
    for (size_t i = 0; i < ncalls; ++i) { usA += nat->out[i].us; usB += pin->out[i].us; }
    std::printf("PIN-vs-NATIVE: outcome %lld/%zu objective_disagree %lld/%lld false_prune %lld missed_prune %lld pin_only_cleaned %lld native_only_cleaned %lld pick %lld/%lld (%.1f%%) us/call %.1f vs %.1f ratio %.3f\n",
                agree, ncalls, objDis, objN, falsePrune, missedPrune, pinOnlyClean, natOnlyClean,
                pick, pickN, pickN ? 100.0 * pick / pickN : 0, ncalls ? usB / ncalls : 0,
                ncalls ? usA / ncalls : 0, usA > 0 ? usB / usA : 0);
  }
  if (!candPath.empty()) {
    // --cand: one line per (call, arm, candidate): raw primal/dual and the
    // arm's cleaned value (R13 vertex study).
    FILE* f = std::fopen(candPath.c_str(), "w");
    if (f) {
      std::fprintf(f, "call\tid\tdepth\tarm\tresult\tmass_all\tpick\tpair\tprimal\traw_dual\tcleaned\tmass_free\tnz_free\tnz_bounded\n");
      for (size_t i = 0; i < ncalls; ++i) {
        const Call& c = calls[i];
        for (const ArmRun& r : runs) {
          const CallOut& o = r.out[i];
          for (size_t k = 0; k < c.cand.size(); ++k)
            std::fprintf(f, "%zu\t%lld\t%d\t%s\t%d\t%.10g\t%d\t%d\t%.10g\t%.10g\t%.10g\t%.10g\t%d\t%d\n", i, c.id, c.depth,
                         r.name.c_str(), o.result, o.massAll, o.pick, c.cand[k].pair, c.cand[k].primal,
                         c.cand[k].dual, k < o.cvals.size() ? o.cvals[k] : std::nan(""), o.massFree, o.nzFree,
                         o.nzBounded);
        }
      }
      std::fclose(f);
    }
  }
  if (!tsv.empty()) {
    FILE* f = std::fopen(tsv.c_str(), "w");
    if (f) {
      std::fprintf(f, "call\twid\tid\tparent\tdepth\tcap_result\tcap_it\tnb\tno\tnr\tnode_it\tweighted\tq_changed\tq_cand\tncand\tcap_ns");
      for (const ArmRun& r : runs)
        std::fprintf(f, "\t%s_result\t%s_status\t%s_obj\t%s_it\t%s_solves\t%s_us\t%s_work\t%s_pick\t%s_ref"
                        "\t%s_dit\t%s_pit\t%s_nit\t%s_pentry\t%s_costedit",
                     r.name.c_str(), r.name.c_str(), r.name.c_str(), r.name.c_str(),
                     r.name.c_str(), r.name.c_str(), r.name.c_str(), r.name.c_str(), r.name.c_str(),
                     r.name.c_str(), r.name.c_str(), r.name.c_str(), r.name.c_str(), r.name.c_str());
      std::fprintf(f, "\n");
      for (size_t i = 0; i < ncalls; ++i) {
        const Call& c = calls[i];
        long long capIt = 0;
        for (const Solve& s : c.solves) capIt += std::max(0LL, s.iterations);
        long long capNs = 0;
        for (const Solve& s : c.solves) capNs += std::max(0LL, s.ns);
        std::fprintf(f, "%zu\t%d\t%lld\t%lld\t%d\t%d\t%lld\t%zu\t%zu\t%zu\t%lld\t%lld\t%d\t%lld\t%zu\t%lld", i, c.wid, c.id,
                     c.parent, c.depth, c.result, capIt, c.b.size(), c.o.size(), c.r.size(), c.nodeIters,
                     c.weighted, c.qChanged, c.qCand, c.cand.size(), capNs);
        for (const ArmRun& r : runs) {
          const CallOut& o = r.out[i];
          std::fprintf(f, "\t%d\t%d\t%.12g\t%lld\t%d\t%.2f\t%.0f\t%d\t%.12g\t%lld\t%lld\t%lld\t%d\t%d",
                       o.result, o.finalStatus, o.objective, o.iterations, o.solves, o.us, o.work, o.pick,
                       o.referee, o.dualIt, o.primIt, o.nativeIt, o.primEntry, o.costEdit);
        }
        std::fprintf(f, "\n");
      }
      std::fclose(f);
    }
  }
  return 0;
}
