// This test executable links the fork and the isolated pristine engine
// together.
#include <cmath>
#include <iostream>
#include <stdexcept>

#include "lp_iface/HighsLpBackend.h"
#include "lp_iface/LpSolverInterface.h"
#include "parallel/HighsParallel.h"
#define CHECK(x)                            \
  do {                                      \
    if (!(x)) throw std::runtime_error(#x); \
  } while (false)
LpModel model() {
  LpModel m;
  m.num_col = 2;
  m.num_row = 1;
  m.col_cost = {-1, -2};
  m.col_lower = {0, 0};
  m.col_upper = {4, 4};
  m.row_lower = {-kLpInf};
  m.row_upper = {5};
  m.a_start = {0, 1, 2};
  m.a_index = {0, 0};
  m.a_value = {1, 1};
  return m;
}
void solve(LpSolverInterface& lp, double expected) {
  LpSolveRequest r;
  r.method = LpMethod::kDualSimplex;
  r.time_limit = 10;
  LpSolveResult s;
  CHECK(lp.solve(r, s) != LpReturn::kError);
  CHECK(s.status == LpStatus::kOptimal);
  CHECK(std::abs(s.objective - expected) < 1e-9);
}
int main(int argc, char** argv) {
  try {
    if (argc > 1 && std::string(argv[1]) == "--work-proxy") {
      auto lp = createLpSolver(LpBackendKind::kHiGHSUpstream);
      CHECK(lp->honoursWorkLimit(LpMethod::kDualSimplex));
      CHECK(lp->honoursWorkLimit(LpMethod::kBarrier, LpToggle::kOn));
      CHECK(!lp->countsAllWork(LpMethod::kDualSimplex));
      CHECK(lp->loadModel(model()) == LpReturn::kOk);
      solve(*lp, -9);
      CHECK(lp->effort() >= 1e5);
      const double stop = lp->effort() + 3e5;
      int admitted = 0;
      for (int attempt = 0; attempt < 10; ++attempt) {
        LpSolveRequest request;
        request.work_deadline = stop;
        LpSolveResult result;
        CHECK(lp->solve(request, result) != LpReturn::kError);
        if (result.status == LpStatus::kWorkLimit) break;
        CHECK(result.status == LpStatus::kOptimal);
        CHECK(result.simplex_iterations == 0);
        CHECK(result.work >= 1e5 - 1e-6);
        ++admitted;
      }
      CHECK(admitted == 3);
      LpSolveResult state;
      CHECK(lp->currentSolveState(state) == LpReturn::kOk);
      CHECK(state.status == LpStatus::kWorkLimit);
      CHECK(std::abs(lp->effort() - stop) < 1e-6);
      auto clone = lp->clone();
      CHECK(clone->effort() == 0);
      // An explicit simplex cap must retain iteration-limit status even when
      // the unused IPM budget would allow zero IPM iterations.
      auto iteration_limited = createLpSolver(LpBackendKind::kHiGHSUpstream);
      CHECK(iteration_limited->loadModel(model()) == LpReturn::kOk);
      LpSolveRequest iteration_request;
      iteration_request.method = LpMethod::kDualSimplex;
      iteration_request.presolve = LpToggle::kOff;
      iteration_request.iteration_limit = 0;
      iteration_request.work_limit = 1e6;
      LpSolveResult iteration_result;
      CHECK(iteration_limited->solve(iteration_request, iteration_result) !=
            LpReturn::kError);
      CHECK(iteration_result.status == LpStatus::kIterationLimit);
      CHECK(iteration_limited->currentSolveState(state) == LpReturn::kOk);
      CHECK(state.status == LpStatus::kIterationLimit);
      for (LpMethod method : {LpMethod::kDualSimplex, LpMethod::kPrimalSimplex,
                              LpMethod::kBarrier}) {
        auto cold = createLpSolver(LpBackendKind::kHiGHSUpstream);
        CHECK(cold->loadModel(model()) == LpReturn::kOk);
        LpSolveRequest request;
        request.method = method;
        request.presolve = LpToggle::kOff;
        request.start = LpStart::kCold;
        request.work_limit = 1e5;
        LpSolveResult result;
        CHECK(cold->solve(request, result) != LpReturn::kError);
        CHECK(result.status == LpStatus::kWorkLimit);
        CHECK(result.work >= 1e5);
        CHECK(cold->currentSolveState(state) == LpReturn::kOk);
        CHECK(state.status == LpStatus::kWorkLimit);
        solve(*cold, -9);
      }
      // Public IPM inner polls must charge work, including crossover/basis
      // operations. Compare a full deterministic solve with a binding budget
      // for each crossover setting; do not infer coverage from simplex alone.
      LpModel dense;
      dense.num_col = 50;
      dense.num_row = 30;
      dense.col_cost.assign(50, -1);
      dense.col_lower.assign(50, 0);
      dense.col_upper.assign(50, 1);
      dense.row_lower.assign(30, -kLpInf);
      dense.row_upper.assign(30, 5);
      dense.a_start.clear();
      for (int j = 0; j < 50; ++j) {
        dense.a_start.push_back(dense.a_value.size());
        for (int i = 0; i < 30; ++i) {
          dense.a_index.push_back(i);
          dense.a_value.push_back(
              .1 + double((i * 37 + j * 17 + i * j * 13) % 100) / 100);
        }
      }
      dense.a_start.push_back(dense.a_value.size());
      for (auto crossover : {LpToggle::kOn, LpToggle::kOff}) {
        auto ipm = createLpSolver(LpBackendKind::kHiGHSUpstream);
        CHECK(ipm->loadModel(dense) == LpReturn::kOk);
        LpSolveRequest request;
        request.method = LpMethod::kBarrier;
        request.start = LpStart::kCold;
        request.presolve = LpToggle::kOff;
        request.crossover = crossover;
        LpSolveResult full, limited;
        CHECK(ipm->solve(request, full) == LpReturn::kOk);
        CHECK(full.status == LpStatus::kOptimal && full.ipm_iterations > 0);
        CHECK(full.work >
              1e5 * (1 + 20 * full.ipm_iterations + full.simplex_iterations));
        request.work_limit = full.work / 3;
        CHECK(ipm->solve(request, limited) == LpReturn::kWarning);
        CHECK(limited.status == LpStatus::kWorkLimit);
        CHECK(limited.work >= request.work_limit);
        CHECK(limited.work <= request.work_limit + 21e5);
        CHECK(ipm->currentSolveState(state) == LpReturn::kOk);
        CHECK(state.status == LpStatus::kWorkLimit);
        request.work_limit = kLpInf;
        request.ipm_iteration_limit = 0;
        CHECK(ipm->solve(request, limited) == LpReturn::kWarning);
        CHECK(limited.status == LpStatus::kIterationLimit);
        CHECK(limited.work >= 1e5);
      }
      LpSolveRequest tiny;
      tiny.work_limit = 0.25;
      LpSolveResult result;
      const double before = lp->effort();
      CHECK(lp->solve(tiny, result) == LpReturn::kWarning);
      CHECK(result.status == LpStatus::kWorkLimit);
      CHECK(std::abs(result.work - 0.25) < 1e-5);
      CHECK(lp->effort() > before);
      std::atomic<bool> interrupted{true};
      tiny = LpSolveRequest();
      tiny.interrupt = &interrupted;
      CHECK(lp->solve(tiny, result) == LpReturn::kWarning);
      CHECK(result.status == LpStatus::kInterrupted && result.work == 0);
      std::cout << "Upstream work proxy charges zero-pivot solves and stops "
                   "finite budgets\n";
      return 0;
    }
    if (argc > 1 && std::string(argv[1]) == "--parallel-policy") {
      auto lp = createLpSolver(LpBackendKind::kHiGHSUpstream);
      LpSettings settings;
      settings.threads = LpThreads::kFixed;
      settings.num_threads = 2;
      CHECK(lp->configure(settings) == LpReturn::kOk);
      CHECK(lp->loadModel(model()) == LpReturn::kOk);
      solve(*lp, -9);
      auto serial = lp->clone();
      settings.threads = LpThreads::kSerial;
      CHECK(serial->configure(settings) == LpReturn::kOk);
      solve(*serial, -9);
      solve(*lp, -9);
      std::cout
          << "Serial auxiliary solve preserves upstream two-thread scheduler\n";
      return 0;
    }
    if (argc > 1) {
      auto lp = createLpSolver(LpBackendKind::kHiGHSUpstream);
      CHECK(lp);
      LpSettings set;
      set.presolve = LpToggle::kOff;
      set.threads = LpThreads::kFixed;
      set.num_threads = 1;
      CHECK(lp->configure(set) == LpReturn::kOk);
      CHECK(lp->loadModel(model()) == LpReturn::kOk);
      for (int k = 0; k < 3; k++) {
        if (k) {
          double lower = 0, upper = k == 1 ? 1 : 4;
          CHECK(lp->changeColBoundsRange(1, 1, &lower, &upper) ==
                LpReturn::kOk);
        }
        solve(*lp, k == 1 ? -6 : -9);
        LpSolveResult state;
        lp->currentSolveState(state);
        std::cout << state.objective << " " << state.simplex_iterations;
        for (double x : lp->colValues()) std::cout << " " << x;
        std::cout << "\n";
      }
      return 0;
    }

    CHECK(defaultLpBackend() == LpBackendKind::kHiGHS);
    auto up = createLpSolver(LpBackendKind::kHiGHSUpstream);
    auto native = createLpSolver(LpBackendKind::kHiGHS);
    CHECK(up && native);
    CHECK(!HighsLpBackend::from(up.get()));
    CHECK(HighsLpBackend::from(native.get()));
    LpSettings settings;
    settings.presolve = LpToggle::kOff;
    settings.threads = LpThreads::kFixed;
    settings.num_threads = 1;
    CHECK(up->configure(settings) == LpReturn::kOk);
    LpSettings native_settings = settings;
    native_settings.num_threads = 2;
    CHECK(native->configure(native_settings) == LpReturn::kOk);
    CHECK(up->loadModel(model()) == LpReturn::kOk);
    CHECK(native->loadModel(model()) == LpReturn::kOk);
    for (auto* lp : {native.get(), up.get()}) {
      solve(*lp, -9);
      LpSolveResult state;
      CHECK(lp->currentSolveState(state) == LpReturn::kOk);
      std::cout << state.objective << " " << state.simplex_iterations;
      for (double x : lp->colValues()) std::cout << " " << x;
      std::cout << "\n";
    }
    // Fork scheduler has two threads and upstream has one: independent globals.
    auto other = up->clone();
    LpSettings two = settings;
    two.dual_feasibility_tolerance = 1e-6;
    CHECK(other->configure(two) == LpReturn::kOk);
    CHECK(other->dualFeasibilityTolerance() == 1e-6);
    CHECK(up->dualFeasibilityTolerance() != 1e-6);
    solve(*other, -9);
    solve(*native, -9);
    auto copy = up->clone();
    CHECK(copy->effort() == 0);
    CHECK(copy->basisValid());
    CHECK(up->changeColBoundsRange(1, 1, std::vector<double>{0}.data(),
                                   std::vector<double>{1}.data()) ==
          LpReturn::kOk);
    solve(*up, -6);
    solve(*copy, -9);
    solve(*native, -9);
    CHECK(up->changeColBoundsRange(1, 1, std::vector<double>{0}.data(),
                                   std::vector<double>{4}.data()) ==
          LpReturn::kOk);
    solve(*up, -9);
    CHECK(up->hasFactorization());
    CHECK(up->basicHeader());
    LpSparseVector inverse, tableau, column;
    CHECK(up->basisInverseRow(0, inverse) == LpReturn::kOk);
    CHECK(up->tableauRow(0, tableau, &inverse) == LpReturn::kOk);
    CHECK(up->tableauColumn(0, column) == LpReturn::kOk);
    CHECK(inverse.dim == 1 && tableau.dim == 2 && column.dim == 1);
    CHECK(std::abs(tableau.array[0] - inverse.array[0]) < 1e-12);
    CHECK(std::abs(tableau.array[1] - inverse.array[0]) < 1e-12);
    CHECK(up->saveIterate() == LpReturn::kOk);
    CHECK(up->restoreIterate() == LpReturn::kOk);
    solve(*up, -9);
    // A sub-quantum budget stops before entering the solver, preserving its
    // warm basis and point while charging the small deterministic remainder.
    LpSolveRequest request;
    request.work_limit = 1;
    request.start = LpStart::kCold;
    LpSolveResult result;
    CHECK(up->solve(request, result) == LpReturn::kWarning);
    CHECK(result.status == LpStatus::kWorkLimit && up->basisValid() &&
          up->objectiveValue() == -9);
    CHECK(up->honoursWorkLimit(LpMethod::kDualSimplex));
    CHECK(!up->countsAllWork(LpMethod::kDualSimplex));
    // Invalid partial edits leave all bounds untouched.
    const LpIndex cols[] = {0, 1};
    const double lo[] = {0, kLpInf}, hi[] = {2, 4};
    CHECK(up->changeColBounds(2, cols, lo, hi) == LpReturn::kError);
    CHECK(up->colUpperData()[0] == 4 && up->colUpperData()[1] == 4);
    // Crossing a finite bound is a zero-work infeasibility, then releasing
    // recovers.
    const double lower = 5, upper = 4;
    CHECK(up->changeColBoundsRange(0, 0, &lower, &upper) != LpReturn::kError);
    request = LpSolveRequest();
    CHECK(up->solve(request, result) != LpReturn::kError);
    CHECK(result.status == LpStatus::kInfeasible && result.work >= 1e5 &&
          result.simplex_iterations == 0);
    CHECK(up->loadModel(model()) == LpReturn::kOk);
    request.presolve = LpToggle::kOff;
    request.objective_cutoff = -20;
    CHECK(up->solve(request, result) != LpReturn::kError);
    CHECK(result.status == LpStatus::kObjectiveCutoff);
    solve(*up, -9);
    // Row infeasibility and normalized Farkas multipliers.
    LpModel inf = model();
    inf.row_lower = {9};
    inf.row_upper = {kLpInf};
    CHECK(up->loadModel(inf) == LpReturn::kOk);
    request = LpSolveRequest();
    request.presolve = LpToggle::kOff;
    CHECK(up->solve(request, result) != LpReturn::kError);
    CHECK(result.status == LpStatus::kInfeasible);
    bool has = false;
    LpSparseVector ray;
    CHECK(up->getFarkasRay(has, ray) != LpReturn::kError);
    CHECK(has && ray.dim == 1 && ray.array[0] < 0);
    // Unboundedness, max-cutoff refusal and interrupts.
    LpModel unb = model();
    unb.col_upper = {kLpInf, kLpInf};
    unb.row_upper = {kLpInf};
    CHECK(up->loadModel(unb) == LpReturn::kOk);
    CHECK(up->solve(request, result) != LpReturn::kError);
    CHECK(result.status == LpStatus::kUnbounded);
    auto max = model();
    max.sense = LpSense::kMaximize;
    CHECK(up->loadModel(max) == LpReturn::kOk);
    request.objective_cutoff = 0;
    CHECK(up->solve(request, result) == LpReturn::kError);
    CHECK(result.native_status == -1);
    CHECK(up->loadModel(model()) == LpReturn::kOk);
    std::atomic<bool> stop(true);
    request = LpSolveRequest();
    request.interrupt = &stop;
    request.presolve = LpToggle::kOff;
    CHECK(up->solve(request, result) != LpReturn::kError);
    CHECK(result.status == LpStatus::kInterrupted);
    // Restore independent native scheduler/configuration after upstream
    // destructions.
    up.reset();
    copy.reset();
    other.reset();
    solve(*native, -9);
    std::cout << "upstream coexistence/conformance passed\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
