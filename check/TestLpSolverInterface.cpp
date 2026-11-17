// Stage 1 of the solver-neutral LP interface (highs/lp_iface/): the HiGHS
// backend must forward every call bitwise, convert work units at exactly one
// point, restore per-solve overrides, and refuse what it cannot do.
// Design and brief: highs/bilevel/docs/lp_solver_interface.md.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <set>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "Avgas.h"
#include "HCheckConfig.h"
#include "Highs.h"
#include "catch.hpp"
#include "lp_iface/HighsLpBackend.h"
#include "lp_iface/LpSolverInterface.h"
#ifdef LP_IFACE_HAVE_CPLEX
#include <ilcplex/cplex.h>

#include "lp_iface/CplexLpBackend.h"
#endif
#include "mip/HighsAuxiliarySolve.h"
#include "parallel/HighsParallel.h"

namespace {

// The raw recipe LpThreads::kSerial stands for on the HiGHS backend (the
// former runAuxiliary): `threads` fitted to the calling thread's scheduler,
// no intra-solve parallelism, then Highs::run().
HighsStatus rawSerialRun(Highs& h) {
  h.setOptionValue("threads", auxiliarySolveThreads());
  h.setOptionValue("parallel", kHighsOffString);
  return h.run();
}

// min x + y  s.t.  x + y >= 1,  0 <= x, y <= 10:  optimum 1.
HighsLp ifaceTinyLp() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {1.0, 1.0};
  lp.col_lower_ = {0.0, 0.0};
  lp.col_upper_ = {10.0, 10.0};
  lp.row_lower_ = {1.0};
  lp.row_upper_ = {kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1.0, 1.0};
  return lp;
}

HighsLp ifaceAvgasLp() {
  Avgas avgas;
  HighsInt num_row = 0;
  HighsInt num_row_nz = 0;
  std::vector<double> row_lower, row_upper, ar_value;
  std::vector<HighsInt> ar_start, ar_index;
  for (HighsInt row = 0; row < avgas_num_row; row++)
    avgas.addRow(row, num_row, num_row_nz, row_lower, row_upper, ar_start,
                 ar_index, ar_value);
  HighsInt num_col = 0;
  HighsInt num_col_nz = 0;
  std::vector<double> cost, col_lower, col_upper, a_value;
  std::vector<HighsInt> a_start, a_index;
  for (HighsInt col = 0; col < avgas_num_col; col++)
    avgas.addCol(col, num_col, num_col_nz, cost, col_lower, col_upper, a_start,
                 a_index, a_value);
  a_start.push_back(num_col_nz);
  HighsLp lp;
  lp.num_col_ = num_col;
  lp.num_row_ = num_row;
  lp.col_cost_ = cost;
  lp.col_lower_ = col_lower;
  lp.col_upper_ = col_upper;
  lp.row_lower_ = row_lower;
  lp.row_upper_ = row_upper;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = a_start;
  lp.a_matrix_.index_ = a_index;
  lp.a_matrix_.value_ = a_value;
  return lp;
}

// x + y >= 3 and x + y <= 1 over 0 <= x, y <= 10.
HighsLp ifaceInfeasibleLp() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.col_cost_ = {1.0, 2.0};
  lp.col_lower_ = {0.0, 0.0};
  lp.col_upper_ = {10.0, 10.0};
  lp.row_lower_ = {3.0, -kHighsInf};
  lp.row_upper_ = {kHighsInf, 1.0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1.0, 1.0, 1.0, 1.0};
  return lp;
}

// min -x - y  s.t.  x - y <= 1,  x, y >= 0: unbounded along (1, 1).
HighsLp ifaceUnboundedLp() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {-1.0, -1.0};
  lp.col_lower_ = {0.0, 0.0};
  lp.col_upper_ = {kHighsInf, kHighsInf};
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {1.0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1.0, -1.0};
  return lp;
}

// A ranged row, an equality row and a free row.
HighsLp ifaceRowKindsLp() {
  HighsLp lp;
  lp.num_col_ = 3;
  lp.num_row_ = 3;
  lp.col_cost_ = {-1.0, -2.0, 1.0};
  lp.col_lower_ = {0.0, 0.0, 0.0};
  lp.col_upper_ = {3.0, 3.0, 3.0};
  // 1 <= x + y + z <= 4;  x - y = 0.5;  x + z free.
  lp.row_lower_ = {1.0, 0.5, -kHighsInf};
  lp.row_upper_ = {4.0, 0.5, kHighsInf};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 3, 5, 7};
  lp.a_matrix_.index_ = {0, 1, 2, 0, 1, 0, 2};
  lp.a_matrix_.value_ = {1.0, 1.0, 1.0, 1.0, -1.0, 1.0, 1.0};
  return lp;
}

HighsLp ifaceMpsLp(const std::string& name) {
  Highs reader;
  reader.setOptionValue("output_flag", false);
  const std::string file =
      std::string(HIGHS_DIR) + "/check/instances/" + name + ".mps";
  REQUIRE(reader.readModel(file) == HighsStatus::kOk);
  HighsLp lp = reader.getLp();
  lp.integrality_.clear();
  return lp;
}

HighsLp ifaceAdlittle() { return ifaceMpsLp("adlittle"); }

// Highs::optimizeLp needs two things run() would set up itself (the MIP
// has both when it calls optimizeLp): a profiling target, and a task
// scheduler on the calling thread (HEkk::chooseSimplexStrategyThreads asks
// it for its size).  The fixtures provide both.  initialize_scheduler() is a
// no-op when the thread already has one, and uses the default size, as a
// default run() would.
void ensureScheduler() { highs::parallel::initialize_scheduler(); }

// Base-from-member, so the profiling target outlives the Highs that points
// at it.
struct ProfilingHolder {
  HighsProfiling profiling_target;
};

// A raw Highs set up as the backend sets up its own (silent), with a
// profiling target when it will be solved through optimizeLp.
class RawHighs : private ProfilingHolder, public Highs {
 public:
  explicit RawHighs(HighsLpEntry entry = HighsLpEntry::kRun) {
    setOptionValue("output_flag", false);
    if (entry == HighsLpEntry::kOptimizeLp) {
      ensureScheduler();
      initializeSingleThreadedProfiling(&profiling_target);
    }
  }
};

// The backend with a profiling target for the kOptimizeLp entry, the way
// the MIP owner would give it one (through the configuration/raw hatch).
class ProfiledBackend : private ProfilingHolder, public HighsLpBackend {
 public:
  explicit ProfiledBackend(HighsLpEntry entry = HighsLpEntry::kRun,
                           uint32_t mask = 0)
      : mask_(mask) {
    setEntry(entry);
    if (entry == HighsLpEntry::kOptimizeLp) {
      ensureScheduler();
      highs().initializeSingleThreadedProfiling(&profiling_target);
    }
  }
  // Optionally masks capabilities and routes the iterate snapshot to the
  // base-class emulation.
  uint32_t capabilities() const override {
    return HighsLpBackend::capabilities() & ~mask_;
  }
  LpReturn saveIterate() override {
    if (mask_ & kLpCapabilityIterateSnapshot)
      return LpSolverInterface::saveIterate();
    return HighsLpBackend::saveIterate();
  }
  LpReturn restoreIterate() override {
    if (mask_ & kLpCapabilityIterateSnapshot)
      return LpSolverInterface::restoreIterate();
    return HighsLpBackend::restoreIterate();
  }

 private:
  uint32_t mask_;
};

LpReturn R(HighsStatus status) { return HighsLpBackend::returnFromHighs(status); }

// HighsLp -> LpModel through the backend's conversion.
LpModel toModel(const HighsLp& lp) {
  LpModel model;
  REQUIRE(HighsLpBackend::fromHighsLp(lp, model) == LpReturn::kOk);
  REQUIRE(model.consistent());
  return model;
}

// The backend's model queries agree exactly with a raw Highs's model.
void requireSameModel(const HighsLp& lp, const LpSolverInterface& be) {
  REQUIRE(be.numCols() == lp.num_col_);
  REQUIRE(be.numRows() == lp.num_row_);
  REQUIRE((be.objectiveSense() == LpSense::kMaximize) ==
          (lp.sense_ == ObjSense::kMaximize));
  REQUIRE(be.objectiveOffset() == lp.offset_);
  const LpIndex n = be.numCols();
  const LpIndex m = be.numRows();
  std::vector<double> a(n), b(n), c(n);
  if (n > 0) {
    REQUIRE(be.getColCosts(0, n - 1, a.data()) == LpReturn::kOk);
    REQUIRE(be.getColBounds(0, n - 1, b.data(), c.data()) == LpReturn::kOk);
    REQUIRE(a == lp.col_cost_);
    REQUIRE(b == lp.col_lower_);
    REQUIRE(c == lp.col_upper_);
  }
  if (m > 0) {
    std::vector<double> rl(m), ru(m);
    REQUIRE(be.getRowBounds(0, m - 1, rl.data(), ru.data()) == LpReturn::kOk);
    REQUIRE(rl == lp.row_lower_);
    REQUIRE(ru == lp.row_upper_);
  }
  // (Fixtures built by hand leave the matrix dimensions unset.)
  HighsSparseMatrix colwise = lp.a_matrix_;
  colwise.num_col_ = lp.num_col_;
  colwise.num_row_ = lp.num_row_;
  colwise.ensureColwise();
  std::vector<LpIndex> index;
  std::vector<double> value;
  for (LpIndex j = 0; j < n; j++) {
    REQUIRE(be.getColumn(j, index, value) == LpReturn::kOk);
    const HighsInt from = colwise.start_[j];
    REQUIRE(index.size() == size_t(colwise.start_[j + 1] - from));
    for (size_t k = 0; k < index.size(); k++) {
      REQUIRE(index[k] == colwise.index_[from + k]);
      REQUIRE(value[k] == colwise.value_[from + k]);
    }
  }
  HighsSparseMatrix rowwise = colwise;
  rowwise.ensureRowwise();
  for (LpIndex i = 0; i < m; i++) {
    REQUIRE(be.getRow(i, index, value) == LpReturn::kOk);
    const HighsInt from = rowwise.start_[i];
    REQUIRE(index.size() == size_t(rowwise.start_[i + 1] - from));
    for (size_t k = 0; k < index.size(); k++) {
      REQUIRE(index[k] == rowwise.index_[from + k]);
      REQUIRE(value[k] == rowwise.value_[from + k]);
    }
  }
}

// A basic structural column strictly above its lower bound, or -1.  Halving
// its distance to the lower bound makes the current basis primal
// infeasible, so the next dual simplex solve must pivot.
LpIndex basicColumnAboveLower(const LpSolverInterface& be) {
  LpBasis basis;
  be.getBasis(basis);
  const LpIndex n = be.numCols();
  std::vector<double> lower(n);
  be.getColBounds(0, n - 1, lower.data(), nullptr);
  for (LpIndex j = 0; j < n; j++)
    if (basis.col_status[j] == LpBasisStatus::kBasic &&
        be.colValues()[j] > lower[j] + 1e-6)
      return j;
  return -1;
}

HighsStatus solveRaw(Highs& h, HighsLpEntry entry, bool node_resolve = false) {
  if (entry == HighsLpEntry::kRun) return h.run();
  return node_resolve ? h.optimizeLpNodeResolve() : h.optimizeLp();
}

// convert_indices: run the HIGHSINT64 index-conversion paths
// (HighsLpBackend::forceIndexConversionForTesting) in this build too.
std::unique_ptr<HighsLpBackend> makeBackend(HighsLpEntry entry,
                                            bool convert_indices = false) {
  std::unique_ptr<HighsLpBackend> be(new ProfiledBackend(entry));
  if (convert_indices) be->forceIndexConversionForTesting();
  return be;
}

// Bitwise comparison of one solve on a raw Highs and on the backend.
// work_stop: the raw run was stopped by a tick clamp, which the backend
// reports as kWorkLimit rather than kInterrupted.
void requireSameSolve(Highs& raw, HighsStatus raw_call, LpSolverInterface& be,
                      LpReturn be_call, const LpSolveResult& result,
                      bool work_stop = false) {
  REQUIRE(be_call == R(raw_call));
  REQUIRE(result.call_status == R(raw_call));
  const HighsModelStatus raw_status = raw.getModelStatus();
  REQUIRE(result.native_status == static_cast<int>(raw_status));
  if (raw_call == HighsStatus::kError) {
    // The backend reports nothing from a failed call.
    REQUIRE(result.status == LpStatus::kError);
    REQUIRE(result.simplex_iterations == -1);
    REQUIRE(be.effort() == raw.cumulativeSyntheticTick());
    return;
  }
  if (work_stop) {
    REQUIRE(raw_status == HighsModelStatus::kInterrupt);
    REQUIRE(result.status == LpStatus::kWorkLimit);
  } else {
    REQUIRE(result.status == HighsLpBackend::statusFromHighs(raw_status));
  }
  const HighsInfo& info = raw.getInfo();
  REQUIRE(result.objective == info.objective_function_value);
  REQUIRE(be.objectiveValue() == info.objective_function_value);
  REQUIRE(result.simplex_iterations == info.simplex_iteration_count);
  REQUIRE(result.ipm_iterations == info.ipm_iteration_count);
  REQUIRE(result.crossover_iterations == info.crossover_iteration_count);
  REQUIRE(result.basis_valid ==
          (info.basis_validity == kBasisValidityValid));
  REQUIRE(result.max_primal_infeasibility == info.max_primal_infeasibility);
  REQUIRE(result.max_dual_infeasibility == info.max_dual_infeasibility);
  const HighsSolution& sol = raw.getSolution();
  REQUIRE(be.primalValuesValid() == sol.value_valid);
  REQUIRE(be.dualValuesValid() == sol.dual_valid);
  REQUIRE(be.colValues() == sol.col_value);
  REQUIRE(be.colDuals() == sol.col_dual);
  REQUIRE(be.rowValues() == sol.row_value);
  REQUIRE(be.rowDuals() == sol.row_dual);
  LpBasis basis;
  REQUIRE(be.getBasis(basis) == LpReturn::kOk);
  const HighsBasis& raw_basis = raw.getBasis();
  REQUIRE(basis.valid == raw_basis.valid);
  REQUIRE(basis.exact == !raw_basis.alien);
  REQUIRE(basis.col_status.size() == raw_basis.col_status.size());
  REQUIRE(basis.row_status.size() == raw_basis.row_status.size());
  for (size_t j = 0; j < basis.col_status.size(); j++)
    REQUIRE(static_cast<int>(basis.col_status[j]) ==
            static_cast<int>(raw_basis.col_status[j]));
  for (size_t i = 0; i < basis.row_status.size(); i++)
    REQUIRE(static_cast<int>(basis.row_status[i]) ==
            static_cast<int>(raw_basis.row_status[i]));
  REQUIRE(basis.payload_backend == LpBackendKind::kHiGHS);
  REQUIRE(basis.payload_values == raw_basis.scattered_dual_edge_weight);
  REQUIRE(basis.payload_tags[0] == raw_basis.dse_generation);
  REQUIRE(basis.payload_tags[1] == raw_basis.dse_num_col);
  REQUIRE(be.effort() == raw.cumulativeSyntheticTick());
}

// The scripted sequence of LpIfaceForwardingBitwise.  The raw side calls
// Highs with HighsInt indices; the backend gets LpIndex indices (the same
// type unless HIGHSINT64).
// load_mode: 0 = LpModel rvalue (vectors moved), 1 = LpModel lvalue
// (copied), 2 = HighsLp directly.
void runForwardingScript(const HighsLp& lp, HighsLpEntry entry,
                         int load_mode, bool convert_indices) {
  RawHighs raw(entry);
  std::unique_ptr<HighsLpBackend> be = makeBackend(entry, convert_indices);
  LpSolveResult result;
  HighsStatus raw_call;
  LpReturn be_call;

  // Load and solve.
  const LpModel model = toModel(lp);
  const LpReturn be_load = load_mode == 0   ? be->loadModel(toModel(lp))
                           : load_mode == 1 ? be->loadModel(model)
                                            : be->loadHighsLp(lp);
  REQUIRE(R(raw.passModel(lp)) == be_load);
  requireSameModel(raw.getLp(), *be);
  raw_call = solveRaw(raw, entry);
  be_call = be->solve(LpSolveRequest(), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);

  const HighsInt n = lp.num_col_;
  const LpIndex be_n = static_cast<LpIndex>(n);
  // Set and range bound edits.
  {
    const HighsInt col = 0;
    const LpIndex be_col = 0;
    const double lower = lp.col_lower_[0];
    const double upper =
        std::min(lp.col_upper_[0], std::max(lp.col_lower_[0], 0.0) + 1.0);
    REQUIRE(R(raw.changeColsBounds(1, &col, &lower, &upper)) ==
            be->changeColBounds(1, &be_col, &lower, &upper));
    const double last_lower = lp.col_lower_[n - 1];
    const double last_upper = lp.col_upper_[n - 1];
    REQUIRE(R(raw.changeColsBounds(n - 1, n - 1, &last_lower, &last_upper)) ==
            be->changeColBoundsRange(be_n - 1, be_n - 1, &last_lower,
                                     &last_upper));
    const HighsInt row = 0;
    const LpIndex be_row = 0;
    const double row_lower = lp.row_lower_[0];
    const double row_upper = lp.row_upper_[0];
    REQUIRE(R(raw.changeRowsBounds(1, &row, &row_lower, &row_upper)) ==
            be->changeRowBounds(1, &be_row, &row_lower, &row_upper));
    REQUIRE(R(raw.changeRowsBounds(HighsInt{0}, HighsInt{0}, &row_lower, &row_upper)) ==
            be->changeRowBoundsRange(0, 0, &row_lower, &row_upper));
  }
  // Cost edits.
  {
    const HighsInt col = 0;
    const LpIndex be_col = 0;
    const double cost0 = lp.col_cost_[0] + 0.5;
    REQUIRE(R(raw.changeColsCost(1, &col, &cost0)) ==
            be->changeColCosts(1, &be_col, &cost0));
    const double cost_last = 2.0 * lp.col_cost_[n - 1];
    REQUIRE(R(raw.changeColsCost(n - 1, n - 1, &cost_last)) ==
            be->changeColCostsRange(be_n - 1, be_n - 1, &cost_last));
  }
  requireSameModel(raw.getLp(), *be);
  raw_call = solveRaw(raw, entry);
  be_call = be->solve(LpSolveRequest(), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);

  // addRows: a nonbinding row on column 0.
  {
    const double lower = -kHighsInf;
    const double upper = 1e6;
    const HighsInt start = 0;
    const HighsInt index = 0;
    const LpIndex be_start = 0;
    const LpIndex be_index = 0;
    const double value = 1.0;
    REQUIRE(R(raw.addRows(1, &lower, &upper, 1, &start, &index, &value)) ==
            be->addRows(1, &lower, &upper, 1, &be_start, &be_index, &value));
  }
  requireSameModel(raw.getLp(), *be);
  raw_call = solveRaw(raw, entry);
  be_call = be->solve(LpSolveRequest(), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);

  // deleteRowsMask: drop the added row; the masks come back identical.
  {
    const HighsInt m = raw.getLp().num_row_;
    REQUIRE(be->numRows() == m);
    std::vector<HighsInt> raw_mask(m, 0);
    std::vector<LpIndex> be_mask(m, 0);
    raw_mask[m - 1] = 1;
    be_mask[m - 1] = 1;
    REQUIRE(R(raw.deleteRows(raw_mask.data())) ==
            be->deleteRowsMask(be_mask.data()));
    for (HighsInt i = 0; i < m; i++) REQUIRE(raw_mask[i] == be_mask[i]);
  }
  // Warm re-solve (with the node-resolve hint on the kOptimizeLp entry).
  {
    LpSolveRequest request;
    request.hints = kLpHintNodeResolve;
    raw_call = solveRaw(raw, entry, true);
    be_call = be->solve(request, result);
    requireSameSolve(raw, raw_call, *be, be_call, result);
  }
  // Cold solve.
  {
    LpSolveRequest request;
    request.start = LpStart::kCold;
    raw.clearSolver();
    raw_call = solveRaw(raw, entry);
    be_call = be->solve(request, result);
    requireSameSolve(raw, raw_call, *be, be_call, result);
  }
  // Basis round trip, then a warm solve.
  {
    HighsBasis raw_basis = raw.getBasis();
    REQUIRE(raw.setBasis(raw_basis) == HighsStatus::kOk);
    LpBasis basis;
    REQUIRE(be->getBasis(basis) == LpReturn::kOk);
    REQUIRE(be->setBasis(basis) == LpReturn::kOk);
    raw_call = solveRaw(raw, entry);
    be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);
  }
  // changeCoefficient, then addCols / deleteColsMask, addRows /
  // deleteRowsRange, addCols / deleteColsRange.
  {
    const double value = 1.5;
    REQUIRE(R(raw.changeCoeff(0, 0, value)) ==
            be->changeCoefficient(0, 0, value));
    requireSameModel(raw.getLp(), *be);
    raw_call = solveRaw(raw, entry);
    be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);

    const double cost = 1.0, lower = 0.0, upper = 1.0, coef = 1.0;
    const HighsInt start = 0, index = 0;
    const LpIndex be_start = 0, be_index = 0;
    REQUIRE(R(raw.addCols(1, &cost, &lower, &upper, 1, &start, &index,
                          &coef)) ==
            be->addCols(1, &cost, &lower, &upper, 1, &be_start, &be_index,
                        &coef));
    requireSameModel(raw.getLp(), *be);
    raw_call = solveRaw(raw, entry);
    be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);

    const HighsInt nc = raw.getLp().num_col_;
    std::vector<HighsInt> raw_mask(nc, 0);
    std::vector<LpIndex> be_mask(nc, 0);
    raw_mask[nc - 1] = 1;
    be_mask[nc - 1] = 1;
    REQUIRE(R(raw.deleteCols(raw_mask.data())) ==
            be->deleteColsMask(be_mask.data()));
    for (HighsInt j = 0; j < nc; j++) REQUIRE(raw_mask[j] == be_mask[j]);
    requireSameModel(raw.getLp(), *be);

    const double row_lower = -kHighsInf, row_upper = 1e6;
    REQUIRE(R(raw.addRows(1, &row_lower, &row_upper, 1, &start, &index,
                          &coef)) ==
            be->addRows(1, &row_lower, &row_upper, 1, &be_start, &be_index,
                        &coef));
    const HighsInt last_row = raw.getLp().num_row_ - 1;
    REQUIRE(R(raw.deleteRows(last_row, last_row)) ==
            be->deleteRowsRange(static_cast<LpIndex>(last_row),
                                static_cast<LpIndex>(last_row)));
    REQUIRE(R(raw.addCols(1, &cost, &lower, &upper, 1, &start, &index,
                          &coef)) ==
            be->addCols(1, &cost, &lower, &upper, 1, &be_start, &be_index,
                        &coef));
    const HighsInt last_col = raw.getLp().num_col_ - 1;
    REQUIRE(R(raw.deleteCols(last_col, last_col)) ==
            be->deleteColsRange(static_cast<LpIndex>(last_col),
                                static_cast<LpIndex>(last_col)));
    requireSameModel(raw.getLp(), *be);
    raw_call = solveRaw(raw, entry);
    be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);
  }
  requireSameModel(raw.getLp(), *be);
}

}  // namespace

TEST_CASE("LpIfaceStatusMap", "[lp_iface]") {
  for (int s = static_cast<int>(HighsModelStatus::kMin);
       s <= static_cast<int>(HighsModelStatus::kMax); s++) {
    const HighsModelStatus ms = static_cast<HighsModelStatus>(s);
    LpStatus expected = LpStatus::kError;
    switch (ms) {
      case HighsModelStatus::kNotset:
        expected = LpStatus::kNotSolved;
        break;
      case HighsModelStatus::kOptimal:
        expected = LpStatus::kOptimal;
        break;
      case HighsModelStatus::kModelEmpty:
        expected = LpStatus::kUnknown;  // a solve refines it (row bounds)
        break;
      case HighsModelStatus::kInfeasible:
        expected = LpStatus::kInfeasible;
        break;
      case HighsModelStatus::kUnbounded:
        expected = LpStatus::kUnbounded;
        break;
      case HighsModelStatus::kUnboundedOrInfeasible:
        expected = LpStatus::kUnboundedOrInfeasible;
        break;
      case HighsModelStatus::kObjectiveBound:
        expected = LpStatus::kObjectiveCutoff;
        break;
      case HighsModelStatus::kIterationLimit:
        expected = LpStatus::kIterationLimit;
        break;
      case HighsModelStatus::kTimeLimit:
        expected = LpStatus::kTimeLimit;
        break;
      case HighsModelStatus::kInterrupt:
      case HighsModelStatus::kHighsInterrupt:
        expected = LpStatus::kInterrupted;
        break;
      case HighsModelStatus::kUnknown:
      case HighsModelStatus::kObjectiveTarget:
        expected = LpStatus::kUnknown;
        break;
      default:
        expected = LpStatus::kError;
        break;
    }
    REQUIRE(HighsLpBackend::statusFromHighs(ms) == expected);
  }
  std::set<std::string> names;
  for (int s = static_cast<int>(LpStatus::kNotSolved);
       s <= static_cast<int>(LpStatus::kError); s++)
    names.insert(lpStatusToString(static_cast<LpStatus>(s)));
  REQUIRE(names.size() == 12);
}

TEST_CASE("LpIfaceSelection", "[lp_iface]") {
  const LpBackendKind kinds[] = {LpBackendKind::kHiGHS, LpBackendKind::kCplex};
  for (LpBackendKind kind : kinds) {
    LpBackendKind parsed = kind == LpBackendKind::kHiGHS
                               ? LpBackendKind::kCplex
                               : LpBackendKind::kHiGHS;
    REQUIRE(lpBackendFromString(lpBackendName(kind), parsed));
    REQUIRE(parsed == kind);
  }
  LpBackendKind untouched = LpBackendKind::kCplex;
  REQUIRE(!lpBackendFromString("gurobi", untouched));
  REQUIRE(!lpBackendFromString("HiGHS", untouched));
  REQUIRE(!lpBackendFromString(lpBackendName(LpBackendKind::kNone), untouched));
  REQUIRE(untouched == LpBackendKind::kCplex);
  REQUIRE(!lpBackendAvailable(LpBackendKind::kNone));
  std::string none_error;
  REQUIRE(createLpSolver(LpBackendKind::kNone, &none_error) == nullptr);
  REQUIRE(!none_error.empty());
  // A default basis carries no payload.
  LpBasis empty;
  REQUIRE(empty.payload_backend == LpBackendKind::kNone);

  REQUIRE(lpBackendAvailable(LpBackendKind::kHiGHS));
  // HiGHS stays the default whether or not CPLEX is compiled in.
  REQUIRE(defaultLpBackend() == LpBackendKind::kHiGHS);
#ifdef LP_IFACE_HAVE_CPLEX
  REQUIRE(lpBackendAvailable(LpBackendKind::kCplex));
  {
    std::string error;
    std::unique_ptr<LpSolverInterface> cplex =
        createLpSolver(LpBackendKind::kCplex, &error);
    REQUIRE(cplex != nullptr);
    REQUIRE(error.empty());
    REQUIRE(cplex->kind() == LpBackendKind::kCplex);
    REQUIRE(CplexLpBackend::from(cplex.get()) != nullptr);
    REQUIRE(HighsLpBackend::from(cplex.get()) == nullptr);
    REQUIRE(cplex->numCols() == 0);
  }
#else
  REQUIRE(!lpBackendAvailable(LpBackendKind::kCplex));
  std::string error;
  REQUIRE(createLpSolver(LpBackendKind::kCplex, &error) == nullptr);
  REQUIRE(!error.empty());
#endif
  std::unique_ptr<LpSolverInterface> highs =
      createLpSolver(LpBackendKind::kHiGHS);
  REQUIRE(highs != nullptr);
  // The default build wraps the adapter in the node-engine composite
  // (unless HBS_PIN_NODE_LP=0); its standard backend is the adapter.
  REQUIRE((highs->kind() == LpBackendKind::kHiGHS ||
           highs->kind() == LpBackendKind::kPinlp));
  REQUIRE(highs->standardSolver()->kind() == LpBackendKind::kHiGHS);
  // Backend-specific access goes through kind() and the concrete class.
  REQUIRE(HighsLpBackend::from(highs.get()) != nullptr);
  REQUIRE(HighsLpBackend::from(static_cast<LpSolverInterface*>(nullptr)) ==
          nullptr);
  REQUIRE(highs->numCols() == 0);
}

// Stage 5b: the HiGHS option lp_backend selects the backend of every LP the
// MIP builds on the interface; it is validated when set (a known name,
// compiled into this build) and read per Highs instance.
TEST_CASE("LpIfaceBackendOption", "[lp_iface]") {
  Highs highs;
  highs.setOptionValue("output_flag", false);
  REQUIRE(highs.getOptions().lp_backend == "highs");
  REQUIRE(lpBackendFromOptions(highs.getOptions()) == LpBackendKind::kHiGHS);
  // Unknown names are refused and leave the value alone; HiGHS lower-cases
  // string option values before checking them.
  REQUIRE(highs.setOptionValue("lp_backend", "gurobi") == HighsStatus::kError);
  REQUIRE(highs.setOptionValue("lp_backend", "none") == HighsStatus::kError);
  REQUIRE(highs.getOptions().lp_backend == "highs");
  REQUIRE(highs.setOptionValue("lp_backend", "HiGHS") == HighsStatus::kOk);
  REQUIRE(highs.getOptions().lp_backend == "highs");

  // A small MIP solved on each available backend reaches the same optimum.
  const std::string model =
      std::string(HIGHS_DIR) + "/check/instances/flugpl.mps";
  REQUIRE(highs.readModel(model) == HighsStatus::kOk);
  REQUIRE(highs.run() == HighsStatus::kOk);
  REQUIRE(highs.getModelStatus() == HighsModelStatus::kOptimal);
  const double highs_objective = highs.getInfo().objective_function_value;
#ifdef LP_IFACE_HAVE_CPLEX
  {
    Highs on_cplex;
    on_cplex.setOptionValue("output_flag", false);
    REQUIRE(on_cplex.setOptionValue("lp_backend", "cplex") ==
            HighsStatus::kOk);
    REQUIRE(lpBackendFromOptions(on_cplex.getOptions()) ==
            LpBackendKind::kCplex);
    // Per instance: the first Highs keeps its own choice.
    REQUIRE(lpBackendFromOptions(highs.getOptions()) == LpBackendKind::kHiGHS);
    REQUIRE(on_cplex.readModel(model) == HighsStatus::kOk);
    REQUIRE(on_cplex.run() == HighsStatus::kOk);
    REQUIRE(on_cplex.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(std::fabs(on_cplex.getInfo().objective_function_value -
                      highs_objective) <=
            1e-6 * std::max(1.0, std::fabs(highs_objective)));
  }
  {
    // One thread unless a policy or `parallel` asks for more: CPLEX's own
    // default (0) would let CPXlpopt and barrier take every core.
    std::unique_ptr<CplexLpBackend> cplex = CplexLpBackend::create();
    REQUIRE(cplex != nullptr);
    CPXINT threads = -1;
    REQUIRE(CPXgetintparam(cplex->env(), CPX_PARAM_THREADS, &threads) == 0);
    REQUIRE(threads == 1);
    std::unique_ptr<LpSolverInterface> copy = cplex->clone();
    REQUIRE(copy != nullptr);
    threads = -1;
    REQUIRE(CPXgetintparam(CplexLpBackend::from(copy.get())->env(),
                           CPX_PARAM_THREADS, &threads) == 0);
    REQUIRE(threads == 1);
  }
#else
  REQUIRE(highs.setOptionValue("lp_backend", "cplex") == HighsStatus::kError);
  REQUIRE(highs.getOptions().lp_backend == "highs");
#endif
}

TEST_CASE("LpIfaceForwardingBitwise", "[lp_iface]") {
  std::vector<HighsLp> fixtures;
  fixtures.push_back(ifaceTinyLp());
  fixtures.push_back(ifaceAvgasLp());
  fixtures.push_back(ifaceInfeasibleLp());
  fixtures.push_back(ifaceUnboundedLp());
  fixtures.push_back(ifaceRowKindsLp());
  fixtures.push_back(ifaceAdlittle());
  const HighsLpEntry entries[] = {HighsLpEntry::kRun,
                                  HighsLpEntry::kOptimizeLp};
  for (size_t f = 0; f < fixtures.size(); f++) {
    for (HighsLpEntry entry : entries) {
      INFO("fixture " << f << " entry " << static_cast<int>(entry));
      for (int load_mode = 0; load_mode < 3; load_mode++)
        for (int convert = 0; convert < 2; convert++)
          runForwardingScript(fixtures[f], entry, load_mode, convert != 0);
    }
  }
}

TEST_CASE("LpIfaceRequestRestores", "[lp_iface]") {
  const LpMethod methods[] = {LpMethod::kDualSimplex, LpMethod::kPrimalSimplex,
                              LpMethod::kBarrier, LpMethod::kFirstOrder};
  for (LpMethod method : methods) {
    HighsLpBackend be;
    Highs& h = be.highs();
    REQUIRE(be.loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
    // Distinctive pre-solve values.
    h.setOptionValue("time_limit", 1234.5);
    h.setOptionValue("objective_bound", 9.75e7);
    h.setOptionValue("simplex_iteration_limit", HighsInt{77777});
    h.setOptionValue("ipm_iteration_limit", HighsInt{555});
    h.setOptionValue("presolve", kHighsChooseString);
    h.setOptionValue("run_crossover", kHighsChooseString);
    h.setOptionValue("simplex_strategy", HighsInt{kSimplexStrategyChoose});
    h.setOptionValue("solver", kHighsChooseString);
    const HighsOptions before = h.getOptions();

    std::atomic<bool> flag(false);
    LpSolveRequest request;
    request.method = method;
    request.presolve = LpToggle::kOff;
    request.crossover = LpToggle::kOn;
    request.time_limit = 100.0;
    // Only what the method honours; the rest is refused (LpIfaceMethodLimits).
    if (be.honoursWorkLimit(method)) {
      request.work_limit = 1e12;
      request.work_deadline = 1e13;
    }
    request.iteration_limit = 100000;
    request.ipm_iteration_limit = 1000;
    request.objective_cutoff = 1e9;
    if (be.honoursInterrupt(method)) request.interrupt = &flag;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(result.status == LpStatus::kOptimal);

    const HighsOptions& after = h.getOptions();
    REQUIRE(after.time_limit == before.time_limit);
    REQUIRE(after.objective_bound == before.objective_bound);
    REQUIRE(after.simplex_iteration_limit == before.simplex_iteration_limit);
    REQUIRE(after.ipm_iteration_limit == before.ipm_iteration_limit);
    REQUIRE(after.presolve == before.presolve);
    REQUIRE(after.run_crossover == before.run_crossover);
    REQUIRE(after.simplex_strategy == before.simplex_strategy);
    REQUIRE(after.solver == before.solver);
  }
}

TEST_CASE("LpIfaceRequestFailureHygiene", "[lp_iface]") {
  HighsLpBackend be;
  REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
  // A successful solve that arms the callback with a flag and a work stop.
  std::atomic<bool> flag(false);
  LpSolveRequest armed;
  armed.interrupt = &flag;
  armed.work_limit = 1e12;
  LpSolveResult result;
  REQUIRE(be.solve(armed, result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(result.simplex_iterations > 0);
  REQUIRE(be.basisValid());

  // An option that cannot be applied (threads = -5) fails the next request
  // after other overrides went in: they are restored, the kCold clear does
  // not happen, and nothing was solved.
  const HighsOptions before = be.highs().getOptions();
  LpSettings bad;
  bad.threads = LpThreads::kFixed;
  bad.num_threads = -5;
  REQUIRE(be.configure(bad) == LpReturn::kOk);  // applied at solve time
  LpSolveRequest request;
  request.start = LpStart::kCold;
  request.time_limit = 10.0;
  request.presolve = LpToggle::kOff;
  request.iteration_limit = 5;
  request.interrupt = &flag;
  const double effort_before = be.effort();
  REQUIRE(be.solve(request, result) == LpReturn::kError);
  REQUIRE(result.native_status == -1);
  REQUIRE(be.basisValid());
  REQUIRE(be.effort() == effort_before);
  const HighsOptions& after = be.highs().getOptions();
  REQUIRE(after.time_limit == before.time_limit);
  REQUIRE(after.presolve == before.presolve);
  REQUIRE(after.simplex_iteration_limit == before.simplex_iteration_limit);

  // Neither solve left the callback armed: with the flag now set, a cold
  // raw run through the adapter pivots and finishes Optimal (an armed
  // callback would interrupt it at its first check).
  flag.store(true);
  REQUIRE(be.highs().setOptionValue("threads", HighsInt{0}) ==
          HighsStatus::kOk);
  REQUIRE(be.highs().clearSolver() == HighsStatus::kOk);
  REQUIRE(be.highs().run() == HighsStatus::kOk);
  REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kOptimal);
  REQUIRE(be.highs().getInfo().simplex_iteration_count > 0);
  // Control: the same flag through the interface does interrupt.
  REQUIRE(be.configure(LpSettings()) == LpReturn::kOk);
  LpSolveRequest cold = armed;
  cold.start = LpStart::kCold;
  be.solve(cold, result);
  REQUIRE(result.status == LpStatus::kInterrupted);
}

TEST_CASE("LpIfaceLimits", "[lp_iface]") {
  // Iteration limit.
  {
    HighsLpBackend be;
    REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
    LpSolveRequest request;
    request.iteration_limit = 1;
    request.presolve = LpToggle::kOff;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(result.status == LpStatus::kIterationLimit);
    REQUIRE(result.native_status ==
            static_cast<HighsInt>(HighsModelStatus::kIterationLimit));
  }
  // Cutoff below the optimum, cold.  The cutoff is advisory: HiGHS applies
  // it in dual simplex phase 2 of the LP it solves, and clears it while
  // solving a presolved LP (Highs.cpp, "Don't try dual cut-off when solving
  // the presolved LP"), so with presolve on the solve runs to Optimal.
  {
    double optimum = 0;
    {
      HighsLpBackend be;
      REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
      LpSolveResult result;
      be.solve(LpSolveRequest(), result);
      REQUIRE(result.status == LpStatus::kOptimal);
      optimum = result.objective;
    }
    const LpToggle presolves[] = {LpToggle::kOff, LpToggle::kOn};
    for (LpToggle presolve : presolves) {
      HighsLpBackend be;
      REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
      LpSolveRequest request;
      request.presolve = presolve;
      request.objective_cutoff = optimum - 0.5 * std::fabs(optimum);
      LpSolveResult result;
      be.solve(request, result);
      REQUIRE(result.status == (presolve == LpToggle::kOff
                                    ? LpStatus::kObjectiveCutoff
                                    : LpStatus::kOptimal));
      REQUIRE(be.highs().getOptions().objective_bound == kHighsInf);
    }
  }
  // A finite cutoff on a maximisation model is refused before any work.
  {
    HighsLpBackend be;
    REQUIRE(be.loadModel(toModel(ifaceTinyLp())) == LpReturn::kOk);
    REQUIRE(be.changeObjectiveSense(LpSense::kMaximize) == LpReturn::kOk);
    const double effort_before = be.effort();
    LpSolveRequest request;
    request.objective_cutoff = 5.0;
    LpSolveResult result;
    REQUIRE(be.solve(request, result) == LpReturn::kError);
    REQUIRE(result.status == LpStatus::kError);
    REQUIRE(result.native_status == -1);
    REQUIRE(be.effort() == effort_before);
    REQUIRE(result.work == 0.0);
    REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kNotset);
  }
}

TEST_CASE("LpIfaceWorkClamp", "[lp_iface]") {
  const HighsLp lp = ifaceAdlittle();
  // Full solve's ticks, to pick a limit that stops mid-solve.
  double full_ticks = 0;
  {
    RawHighs h;
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    REQUIRE(h.run() == HighsStatus::kOk);
    full_ticks = h.cumulativeSyntheticTick();
  }
  REQUIRE(full_ticks > 0);
  const double limit = 0.1 * full_ticks;

  const HighsLpEntry entries[] = {HighsLpEntry::kRun,
                                  HighsLpEntry::kOptimizeLp};
  for (HighsLpEntry entry : entries) {
    for (int use_deadline = 0; use_deadline < 2; use_deadline++) {
      INFO("entry " << static_cast<int>(entry) << " deadline "
                    << use_deadline);
      // Raw Highs with today's clamp lambda.
      RawHighs raw(entry);
      REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
      const double stop = raw.cumulativeSyntheticTick() + limit;
      Highs* rp = &raw;
      raw.setCallback(
          [rp, stop](int, const std::string&, const HighsCallbackOutput*,
                     HighsCallbackInput* data_in, void*) {
            if (rp->cumulativeSyntheticTick() > stop)
              data_in->user_interrupt = true;
          },
          nullptr);
      raw.startCallback(kCallbackSimplexInterrupt);
      const HighsStatus raw_call = solveRaw(raw, entry);
      REQUIRE(raw.getModelStatus() == HighsModelStatus::kInterrupt);

      std::unique_ptr<HighsLpBackend> be = makeBackend(entry);
      REQUIRE(be->loadModel(toModel(lp)) == LpReturn::kOk);
      LpSolveRequest request;
      if (use_deadline)
        request.work_deadline = be->effort() + limit;
      else
        request.work_limit = limit;
      LpSolveResult result;
      const LpReturn be_call = be->solve(request, result);
      requireSameSolve(raw, raw_call, *be, be_call, result, true);
      REQUIRE(result.work == be->effort());
      REQUIRE(result.simplex_iterations > 0);

      // The clamp is disarmed: the next solve without a limit completes,
      // warm, as the raw instance does once its callback is stopped.
      raw.stopCallback(kCallbackSimplexInterrupt);
      const HighsStatus raw_call2 = solveRaw(raw, entry);
      const LpReturn be_call2 = be->solve(LpSolveRequest(), result);
      requireSameSolve(raw, raw_call2, *be, be_call2, result);
      REQUIRE(result.status == LpStatus::kOptimal);
    }
  }
}

TEST_CASE("LpIfaceTimeLimit", "[lp_iface]") {
  // A zero wall limit stops the solve with kTimeLimit, and the configured
  // limit is restored.
  HighsLpBackend be;
  REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
  const double configured = be.highs().getOptions().time_limit;
  LpSolveRequest request;
  request.time_limit = 0.0;
  request.presolve = LpToggle::kOff;
  LpSolveResult result;
  be.solve(request, result);
  REQUIRE(result.status == LpStatus::kTimeLimit);
  REQUIRE(be.highs().getOptions().time_limit == configured);
  be.solve(LpSolveRequest(), result);
  REQUIRE(result.status == LpStatus::kOptimal);
  // A negative limit also stops at once; the solver never sees a negative
  // absolute limit (a chained callback reads it during the solve).
  double seen = -1.0;
  be.setCallbackChain(
      [&](int, const std::string&, const HighsCallbackOutput*,
          HighsCallbackInput*, void*) {
        seen = be.highs().getOptions().time_limit;
      },
      nullptr);
  request.time_limit = -5.0;
  request.start = LpStart::kCold;
  be.solve(request, result);
  REQUIRE(result.status == LpStatus::kTimeLimit);
  if (seen != -1.0) REQUIRE(seen >= 0.0);
  REQUIRE(be.highs().getOptions().time_limit == configured);
}

TEST_CASE("LpIfaceInterrupt", "[lp_iface]") {
  const HighsLp lp = ifaceAdlittle();
  // A preset flag, even together with an exhausted work limit.
  for (int with_work = 0; with_work < 2; with_work++) {
    HighsLpBackend be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    std::atomic<bool> flag(true);
    LpSolveRequest request;
    request.interrupt = &flag;
    if (with_work) request.work_limit = 0.0;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(result.status == LpStatus::kInterrupted);
    REQUIRE(result.native_status ==
            static_cast<HighsInt>(HighsModelStatus::kInterrupt));
  }
  // A chained callback is invoked; it does not interrupt here.
  {
    HighsLpBackend be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    int calls = 0;
    be.setCallbackChain(
        [&calls](int callback_type, const std::string&,
                 const HighsCallbackOutput*, HighsCallbackInput*, void*) {
          if (callback_type == kCallbackSimplexInterrupt) calls++;
        },
        nullptr);
    LpSolveResult result;
    be.solve(LpSolveRequest(), result);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(calls > 0);
  }
  // A chained callback's interrupt is kInterrupted, not kWorkLimit.
  {
    HighsLpBackend be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    int calls = 0;
    be.setCallbackChain(
        [&calls](int, const std::string&, const HighsCallbackOutput*,
                 HighsCallbackInput* data_in, void*) {
          if (++calls >= 3) data_in->user_interrupt = true;
        },
        nullptr);
    LpSolveRequest request;
    request.work_limit = 1e12;  // armed but never fires
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(calls >= 3);
    REQUIRE(result.status == LpStatus::kInterrupted);
  }
}

TEST_CASE("LpIfaceChainAndFlagPatterns", "[lp_iface]") {
  const HighsLp lp = ifaceAdlittle();
  // The chain also sees the IPM interrupt point, and its interrupt stops a
  // barrier solve.
  {
    HighsLpBackend be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    int ipm_calls = 0;
    be.setCallbackChain(
        [&ipm_calls](int callback_type, const std::string&,
                     const HighsCallbackOutput*, HighsCallbackInput* data_in,
                     void*) {
          if (callback_type == kCallbackIpmInterrupt &&
              ++ipm_calls >= 2)
            data_in->user_interrupt = true;
        },
        nullptr);
    LpSolveRequest request;
    request.method = LpMethod::kBarrier;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(ipm_calls >= 2);
    REQUIRE(result.status == LpStatus::kInterrupted);
  }
  // Today's raw flag pattern (padm_reformulation: one simplex-interrupt
  // callback testing a tick stop and a flag) is reproduced bitwise.
  {
    std::atomic<bool> flag(false);
    double full_ticks = 0;
    {
      RawHighs h;
      REQUIRE(h.passModel(lp) == HighsStatus::kOk);
      h.run();
      full_ticks = h.cumulativeSyntheticTick();
    }
    const double clamp = 0.3 * full_ticks;
    RawHighs raw;
    REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
    const double stop_tick = raw.cumulativeSyntheticTick() + clamp;
    Highs* mp = &raw;
    const std::atomic<bool>* fp = &flag;
    raw.setCallback(
        [mp, stop_tick, fp](int, const std::string&,
                            const HighsCallbackOutput*,
                            HighsCallbackInput* data_in, void*) {
          if (mp->cumulativeSyntheticTick() > stop_tick ||
              (fp && fp->load(std::memory_order_relaxed)))
            data_in->user_interrupt = true;
        },
        nullptr);
    raw.startCallback(kCallbackSimplexInterrupt);
    const HighsStatus raw_call = raw.run();

    HighsLpBackend be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveRequest request;
    request.work_limit = clamp;
    request.interrupt = &flag;
    LpSolveResult result;
    const LpReturn be_call = be.solve(request, result);
    requireSameSolve(raw, raw_call, be, be_call, result, true);
  }
}

TEST_CASE("LpIfaceEffort", "[lp_iface]") {
  HighsLpBackend be;
  REQUIRE(be.effort() == 0.0);
  REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
  double previous = be.effort();
  LpSolveResult result;
  be.solve(LpSolveRequest(), result);
  // Simplex only: the methods that did not run report 0, not -1.
  REQUIRE(result.simplex_iterations > 0);
  REQUIRE(result.ipm_iterations == 0);
  REQUIRE(result.crossover_iterations == 0);
  REQUIRE(be.effort() > previous);
  REQUIRE(result.work == be.effort() - previous);
  previous = be.effort();
  REQUIRE(be.clearSolverState() == LpReturn::kOk);
  REQUIRE(be.effort() == previous);
  REQUIRE(be.loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  REQUIRE(be.effort() == previous);
  be.solve(LpSolveRequest(), result);
  REQUIRE(be.effort() >= previous);
  REQUIRE(result.work == be.effort() - previous);
  REQUIRE(be.lastResult().work == result.work);
  REQUIRE(be.effort() == be.highs().cumulativeSyntheticTick());
}

TEST_CASE("LpIfaceFarkas", "[lp_iface]") {
  // x + y >= 3 and x + y <= 1 over [0, 10]^2, solved cold.
  const HighsLp lp = ifaceInfeasibleLp();
  const LpToggle presolves[] = {LpToggle::kOff, LpToggle::kOn};
  for (LpToggle presolve : presolves) {
    INFO("presolve " << static_cast<int>(presolve));
    const bool on = presolve == LpToggle::kOn;
    RawHighs raw;
    REQUIRE(raw.setOptionValue("presolve", on ? kHighsOnString
                                              : kHighsOffString) ==
            HighsStatus::kOk);
    REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
    raw.run();
    REQUIRE(raw.getModelStatus() == HighsModelStatus::kInfeasible);
    bool raw_has = false;
    HVector raw_ray;
    raw_ray.setup(lp.num_row_);
    REQUIRE(raw.getDualRaySparse(raw_has, raw_ray) == HighsStatus::kOk);

    HighsLpBackend be;
    REQUIRE(be.hasCapability(kLpCapabilityFarkasRay));
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveRequest request;
    request.presolve = presolve;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(result.status == LpStatus::kInfeasible);
    bool has_ray = !raw_has;
    LpSparseVector w;
    REQUIRE(be.getFarkasRay(has_ray, w) == LpReturn::kOk);
    REQUIRE(has_ray == raw_has);
    REQUIRE(w.dim == lp.num_row_);
    if (on) {
      // Presolve proves infeasibility without a simplex solve: no ray,
      // which the contract allows after kInfeasible.
      REQUIRE(result.simplex_iterations == 0);
      REQUIRE(!has_ray);
      REQUIRE(w.count == 0);
      continue;
    }
    REQUIRE(has_ray);
    REQUIRE(w.count == raw_ray.count);
    for (HighsInt k = 0; k < w.count; k++) {
      REQUIRE(w.index[k] == raw_ray.index[k]);
      REQUIRE(w.array[w.index[k]] == -raw_ray.array[raw_ray.index[k]]);
    }
    // (w^T A) x <= sum_i w_i (w_i > 0 ? upper_i : lower_i) has no solution
    // in the column box.
    double rhs = 0.0;
    for (LpIndex k = 0; k < w.count; k++) {
      const LpIndex i = w.index[k];
      const double wi = w.array[i];
      if (wi == 0.0) continue;
      const double side = wi > 0 ? lp.row_upper_[i] : lp.row_lower_[i];
      REQUIRE(std::fabs(side) < kHighsInf);
      rhs += wi * side;
    }
    std::vector<double> agg(lp.num_col_, 0.0);
    for (HighsInt j = 0; j < lp.num_col_; j++)
      for (HighsInt el = lp.a_matrix_.start_[j];
           el < lp.a_matrix_.start_[j + 1]; el++)
        agg[j] += w.array[lp.a_matrix_.index_[el]] * lp.a_matrix_.value_[el];
    double min_lhs = 0.0;
    for (HighsInt j = 0; j < lp.num_col_; j++)
      min_lhs +=
          std::min(agg[j] * lp.col_lower_[j], agg[j] * lp.col_upper_[j]);
    REQUIRE(min_lhs > rhs + 1e-9);
  }
}

TEST_CASE("LpIfaceTableau", "[lp_iface]") {
  for (int convert = 0; convert < 2; convert++) {
  INFO("convert_indices " << convert);
  std::unique_ptr<HighsLpBackend> be =
      makeBackend(HighsLpEntry::kOptimizeLp, convert != 0);
  REQUIRE(be->loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  LpSolveResult result;
  be->solve(LpSolveRequest(), result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(be->hasFactorization());
  Highs& h = be->highs();
  const LpIndex num_col = be->numCols();
  const LpIndex num_row = be->numRows();
  const LpIndex* header = be->basicHeader();
  REQUIRE(header != nullptr);
  std::vector<HighsInt> raw_header(num_row);
  REQUIRE(h.getBasicVariables(raw_header.data()) == HighsStatus::kOk);
  for (HighsInt p = 0; p < num_row; p++) {
    const HighsInt translated =
        raw_header[p] >= 0 ? raw_header[p] : num_col + (-raw_header[p] - 1);
    REQUIRE(header[p] == translated);
  }
  // Re-read the header: getBasicVariables does not move it.
  header = be->basicHeader();
  LpSparseVector column, row, row_binv, binv;
  HVector raw_binv;
  raw_binv.setup(num_row);
  std::vector<double> raw_row(num_col);
  std::vector<HighsInt> raw_row_index(num_col);
  HighsInt num_structural = 0;
  for (HighsInt p = 0; p < num_row; p++) {
    const LpIndex var = header[p];
    if (var < num_col) {
      num_structural++;
      REQUIRE(be->tableauColumn(var, column) == LpReturn::kOk);
      REQUIRE(column.dim == num_row);
      for (HighsInt i = 0; i < num_row; i++)
        REQUIRE(std::fabs(column.array[i] - (i == p ? 1.0 : 0.0)) < 1e-9);
      // Bitwise the raw indexed getReducedColumn, in its order (stage 4b).
      std::vector<double> raw_column(num_row);
      std::vector<HighsInt> raw_column_index(num_row);
      HighsInt raw_column_nz = -1;
      REQUIRE(h.getReducedColumn(var, raw_column.data(), &raw_column_nz,
                                 raw_column_index.data()) == HighsStatus::kOk);
      REQUIRE(column.count == raw_column_nz);
      for (HighsInt k = 0; k < raw_column_nz; k++)
        REQUIRE(column.index[k] == raw_column_index[k]);
      REQUIRE(column.array == raw_column);
    }
    // basisInverseRow equals the raw sparse B^{-1} row, in order.
    REQUIRE(be->basisInverseRow(p, binv) == LpReturn::kOk);
    REQUIRE(h.getBasisInverseRowSparse(p, raw_binv) == HighsStatus::kOk);
    REQUIRE(binv.count == raw_binv.count);
    for (HighsInt k = 0; k < binv.count; k++) {
      REQUIRE(binv.index[k] == raw_binv.index[k]);
      REQUIRE(binv.array[binv.index[k]] == raw_binv.array[raw_binv.index[k]]);
    }
    // tableauRow is bitwise raw getReducedRow, with and without B^{-1} row.
    for (int pass = 0; pass < 2; pass++) {
      HighsInt raw_nz = 0;
      LpSparseVector& out = pass == 0 ? row : row_binv;
      REQUIRE(be->tableauRow(p, out, pass == 0 ? nullptr : &binv) ==
              LpReturn::kOk);
      REQUIRE(h.getReducedRow(p, raw_row.data(), &raw_nz, raw_row_index.data(),
                              pass == 0 ? nullptr : binv.array.data()) ==
              HighsStatus::kOk);
      REQUIRE(out.count == raw_nz);
      for (HighsInt k = 0; k < raw_nz; k++)
        REQUIRE(out.index[k] == raw_row_index[k]);
      REQUIRE(out.array == raw_row);
    }
  }
  REQUIRE(num_structural > 0);
  // Dual simplex leaves DSE weights, one per basis position.
  const double* weights = be->dualEdgeWeights();
  REQUIRE(weights != nullptr);
  for (LpIndex p = 0; p < num_row; p++) REQUIRE(weights[p] > 0.0);

  // A B^{-1} row of the wrong dimension is refused, output cleared.
  {
    LpSparseVector short_binv;
    short_binv.setup(num_row - 1);
    REQUIRE(row.count > 0);
    REQUIRE(be->tableauRow(0, row, &short_binv) == LpReturn::kError);
    REQUIRE(row.count == 0);
    for (double x : row.array) REQUIRE(x == 0.0);
    REQUIRE(be->tableauRow(0, row) == LpReturn::kOk);  // refill for below
  }

  // Without a factorization every query fails and leaves its output empty
  // (row, binv and column still hold the last position's nonzeros).
  REQUIRE(row.count > 0);
  std::unique_ptr<HighsLpBackend> unsolved =
      makeBackend(HighsLpEntry::kOptimizeLp, convert != 0);
  REQUIRE(unsolved->loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  REQUIRE(!unsolved->hasFactorization());
  REQUIRE(unsolved->basicHeader() == nullptr);
  LpSparseVector* outputs[] = {&row, &binv, &column};
  REQUIRE(unsolved->tableauRow(0, row) == LpReturn::kError);
  REQUIRE(unsolved->basisInverseRow(0, binv) == LpReturn::kError);
  REQUIRE(unsolved->tableauColumn(0, column) == LpReturn::kError);
  for (LpSparseVector* v : outputs) {
    REQUIRE(v->count == 0);
    for (double x : v->array) REQUIRE(x == 0.0);
  }
  }
}

TEST_CASE("LpIfaceBasisRoundTrip", "[lp_iface]") {
  std::unique_ptr<HighsLpBackend> be = makeBackend(HighsLpEntry::kOptimizeLp);
  REQUIRE(be->loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  LpSolveResult result;
  be->solve(LpSolveRequest(), result);
  REQUIRE(result.status == LpStatus::kOptimal);
  const double optimum = result.objective;

  LpBasis first, second;
  REQUIRE(be->getBasis(first) == LpReturn::kOk);
  REQUIRE(first.valid);
  REQUIRE(first.exact);
  REQUIRE(first.payload_backend == LpBackendKind::kHiGHS);
  REQUIRE(be->setBasis(first) == LpReturn::kOk);
  REQUIRE(be->getBasis(second) == LpReturn::kOk);
  REQUIRE(second.valid == first.valid);
  REQUIRE(second.exact == first.exact);
  REQUIRE(second.col_status == first.col_status);
  REQUIRE(second.row_status == first.row_status);
  REQUIRE(second.payload_values == first.payload_values);
  REQUIRE(second.payload_tags[0] == first.payload_tags[0]);
  REQUIRE(second.payload_tags[1] == first.payload_tags[1]);
  // Another backend's payload is ignored.
  {
    LpBasis foreign = first;
    foreign.payload_backend = LpBackendKind::kCplex;
    HighsBasis hb;
    HighsLpBackend::toHighsBasis(foreign, hb);
    REQUIRE(hb.scattered_dual_edge_weight.empty());
    REQUIRE(hb.dse_generation == -1);
    REQUIRE(hb.dse_num_col == -1);
  }
  be->solve(LpSolveRequest(), result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(result.simplex_iterations == 0);
  REQUIRE(result.objective == optimum);

  // An incomplete basis with exact = false is repaired like an alien basis.
  const HighsLp lp = ifaceAvgasLp();
  LpBasis partial;
  partial.valid = true;
  partial.exact = false;
  partial.col_status.assign(lp.num_col_, LpBasisStatus::kLower);
  partial.row_status.assign(lp.num_row_, LpBasisStatus::kBasic);
  partial.row_status[0] = LpBasisStatus::kLower;  // one basic short
  partial.col_status[0] = LpBasisStatus::kBasic;
  partial.col_status[1] = LpBasisStatus::kBasic;  // ...and two columns extra
  HighsBasis alien;
  HighsLpBackend::toHighsBasis(partial, alien);
  REQUIRE(alien.alien);

  RawHighs raw(HighsLpEntry::kOptimizeLp);
  REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
  std::unique_ptr<HighsLpBackend> fresh =
      makeBackend(HighsLpEntry::kOptimizeLp);
  REQUIRE(fresh->loadModel(toModel(lp)) == LpReturn::kOk);
  const HighsStatus raw_set = raw.setBasis(alien);
  REQUIRE(fresh->setBasis(partial) == R(raw_set));
  REQUIRE(raw_set == HighsStatus::kOk);
  LpBasis repaired;
  REQUIRE(fresh->getBasis(repaired) == LpReturn::kOk);
  REQUIRE(repaired.exact);
  for (HighsInt j = 0; j < lp.num_col_; j++)
    REQUIRE(static_cast<int>(repaired.col_status[j]) ==
            static_cast<int>(raw.getBasis().col_status[j]));
  for (HighsInt i = 0; i < lp.num_row_; i++)
    REQUIRE(static_cast<int>(repaired.row_status[i]) ==
            static_cast<int>(raw.getBasis().row_status[i]));
  const HighsStatus raw_call = raw.optimizeLp();
  const LpReturn be_call = fresh->solve(LpSolveRequest(), result);
  requireSameSolve(raw, raw_call, *fresh, be_call, result);
  REQUIRE(result.status == LpStatus::kOptimal);
}

TEST_CASE("LpIfaceIterate", "[lp_iface]") {
  const HighsLp lp = ifaceAvgasLp();
  // Native snapshot: bitwise against raw putIterate / getIterate.
  {
    RawHighs raw(HighsLpEntry::kOptimizeLp);
    REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
    std::unique_ptr<HighsLpBackend> be =
        makeBackend(HighsLpEntry::kOptimizeLp);
    REQUIRE(be->hasCapability(kLpCapabilityIterateSnapshot));
    REQUIRE(be->loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveResult result;
    HighsStatus raw_call = raw.optimizeLp();
    LpReturn be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);

    REQUIRE(R(raw.putIterate()) == be->saveIterate());
    const LpIndex col = basicColumnAboveLower(*be);
    REQUIRE(col >= 0);
    const HighsInt raw_col = col;
    const double lower = lp.col_lower_[col];
    const double upper = 0.5 * (lower + be->colValues()[col]);
    REQUIRE(R(raw.changeColsBounds(1, &raw_col, &lower, &upper)) ==
            be->changeColBounds(1, &col, &lower, &upper));
    raw_call = raw.optimizeLp();
    be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);
    REQUIRE(result.simplex_iterations > 0);

    REQUIRE(R(raw.getIterate()) == be->restoreIterate());
    raw_call = raw.optimizeLp();
    be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);
  }
  // Base-class emulation: getBasis / setBasis.
  {
    ProfiledBackend be(HighsLpEntry::kOptimizeLp, kLpCapabilityIterateSnapshot);
    REQUIRE(!be.hasCapability(kLpCapabilityIterateSnapshot));
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveResult result;
    be.solve(LpSolveRequest(), result);
    REQUIRE(result.status == LpStatus::kOptimal);
    const double optimum = result.objective;
    REQUIRE(be.saveIterate() == LpReturn::kOk);
    LpBasis saved;
    be.getBasis(saved);

    const LpIndex col = basicColumnAboveLower(be);
    REQUIRE(col >= 0);
    const double lower = lp.col_lower_[col];
    const double upper = 0.5 * (lower + be.colValues()[col]);
    REQUIRE(be.changeColBounds(1, &col, &lower, &upper) == LpReturn::kOk);
    be.solve(LpSolveRequest(), result);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(result.simplex_iterations > 0);
    LpBasis moved;
    be.getBasis(moved);
    REQUIRE((moved.col_status != saved.col_status ||
             moved.row_status != saved.row_status));

    const double old_upper = lp.col_upper_[col];
    REQUIRE(be.changeColBounds(1, &col, &lower, &old_upper) ==
            LpReturn::kOk);
    REQUIRE(be.restoreIterate() == LpReturn::kOk);
    be.solve(LpSolveRequest(), result);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(result.simplex_iterations == 0);
    REQUIRE(std::fabs(result.objective - optimum) < 1e-9);

    // A structural edit drops the emulated snapshot.
    const double row_lower = -kHighsInf;
    const double row_upper = 1e6;
    const LpIndex start = 0;
    const LpIndex index = 0;
    const double value = 1.0;
    REQUIRE(be.addRows(1, &row_lower, &row_upper, 1, &start, &index, &value) ==
            LpReturn::kOk);
    REQUIRE(be.restoreIterate() == LpReturn::kError);
  }
}

TEST_CASE("LpIfaceClone", "[lp_iface]") {
  const HighsLpEntry entries[] = {HighsLpEntry::kRun,
                                  HighsLpEntry::kOptimizeLp};
  for (HighsLpEntry entry : entries) {
    std::unique_ptr<HighsLpBackend> be = makeBackend(entry);
    LpSettings settings;
    settings.random_seed = 7;
    REQUIRE(be->configure(settings) == LpReturn::kOk);
    REQUIRE(be->loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
    LpSolveResult result;
    be->solve(LpSolveRequest(), result);
    REQUIRE(result.status == LpStatus::kOptimal);
    // Perturb so the clone has a nontrivial warm start.
    const LpIndex col = 0;
    const double lower = 0.0;
    const double upper = 0.5 * be->colValues()[0] + 1.0;
    REQUIRE(be->changeColBounds(1, &col, &lower, &upper) == LpReturn::kOk);

    // The raw copy recipe (HighsLpRelaxation copy constructor).
    const Highs& source = be->highs();
    RawHighs raw(entry);
    raw.setOptionValue("output_flag", false);
    raw.passOptions(source.getOptions());
    raw.passModel(source.getLp());
    raw.setBasis(source.getBasis());

    HighsProfiling copy_profiling;  // optimizeLp needs a target (see above)
    std::unique_ptr<LpSolverInterface> copy = be->clone();
    if (entry == HighsLpEntry::kOptimizeLp)
      HighsLpBackend::from(copy.get())->highs().initializeSingleThreadedProfiling(&copy_profiling);
    REQUIRE(copy->effort() == 0.0);
    REQUIRE(HighsLpBackend::from(copy.get())->entry() == entry);
    REQUIRE(HighsLpBackend::from(copy.get())->highs().getOptions().random_seed == 7);
    const HighsStatus raw_call = solveRaw(raw, entry);
    const LpReturn copy_call = copy->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *copy, copy_call, result);
  }
}

TEST_CASE("LpIfaceThreads", "[lp_iface]") {
  LpSettings serial;
  serial.threads = LpThreads::kSerial;

  // A fresh thread, which belongs to no scheduler.
  {
    LpStatus status = LpStatus::kNotSolved;
    std::thread t([&]() {
      HighsLpBackend be;
      be.configure(serial);
      be.loadModel(toModel(ifaceTinyLp()));
      LpSolveResult result;
      be.solve(LpSolveRequest(), result);
      status = result.status;
    });
    t.join();
    REQUIRE(status == LpStatus::kOptimal);
  }

  const int kThreads = 2;
  Highs outer;
  outer.resetGlobalScheduler(true);
  outer.setOptionValue("output_flag", false);
  outer.setOptionValue("threads", kThreads);
  REQUIRE(outer.passModel(ifaceTinyLp()) == HighsStatus::kOk);
  REQUIRE(outer.run() == HighsStatus::kOk);
  REQUIRE(highs::parallel::attached_num_threads() == kThreads);

  // Control: kInherit with a hard-coded threads=1 is refused at -j 2.
  {
    HighsLpBackend be;
    be.highs().setOptionValue("threads", HighsInt{1});
    REQUIRE(be.loadModel(toModel(ifaceTinyLp())) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kError);
    // kSerial on the same instance fixes it.
    REQUIRE(be.configure(serial) == LpReturn::kOk);
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
  }

  // kFixed: run() accepts only the calling thread's scheduler size.
  {
    LpSettings fixed;
    fixed.threads = LpThreads::kFixed;
    fixed.num_threads = kThreads;
    HighsLpBackend be;
    REQUIRE(be.configure(fixed) == LpReturn::kOk);
    REQUIRE(be.loadModel(toModel(ifaceTinyLp())) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(be.highs().getOptions().threads == kThreads);
    REQUIRE(result.simplex_iterations >= 0);
    fixed.num_threads = 1;
    REQUIRE(be.configure(fixed) == LpReturn::kOk);
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kError);
    REQUIRE(be.highs().getOptions().threads == 1);
    // run() refused before solving; the previous solve's status and
    // iteration counts are not reported as this one's.
    REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(result.status == LpStatus::kError);
    REQUIRE(result.native_status ==
            static_cast<int>(HighsModelStatus::kOptimal));
    REQUIRE(result.simplex_iterations == -1);
    REQUIRE(result.ipm_iterations == -1);
    REQUIRE(result.crossover_iterations == -1);
    REQUIRE(result.objective == kLpInf);
  }
  // kFixed on a fresh thread creates a scheduler of that size.
  {
    LpStatus status = LpStatus::kNotSolved;
    int attached = -1;
    std::thread t([&]() {
      LpSettings fixed;
      fixed.threads = LpThreads::kFixed;
      fixed.num_threads = 1;
      HighsLpBackend be;
      be.configure(fixed);
      be.loadModel(toModel(ifaceTinyLp()));
      LpSolveResult result;
      be.solve(LpSolveRequest(), result);
      status = result.status;
      attached = highs::parallel::attached_num_threads();
      Highs::resetGlobalScheduler(true);
    });
    t.join();
    REQUIRE(status == LpStatus::kOptimal);
    REQUIRE(attached == 1);
  }

  // A worker of the -j 2 scheduler.
  {
    std::atomic<bool> ran(false);
    LpStatus status = LpStatus::kNotSolved;
    int attached = -1;
    highs::parallel::spawn([&]() {
      attached = highs::parallel::attached_num_threads();
      HighsLpBackend be;
      be.highs().setOptionValue("threads", HighsInt{1});
      be.configure(serial);
      be.loadModel(toModel(ifaceTinyLp()));
      LpSolveResult result;
      be.solve(LpSolveRequest(), result);
      status = result.status;
      ran.store(true, std::memory_order_release);
    });
    const auto deadline =
        std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (!ran.load(std::memory_order_acquire) &&
           std::chrono::steady_clock::now() < deadline)
      std::this_thread::yield();
    highs::parallel::sync();
    REQUIRE(attached == kThreads);
    REQUIRE(status == LpStatus::kOptimal);
  }

  outer.resetGlobalScheduler(true);
}

TEST_CASE("LpIfaceRefusals", "[lp_iface]") {
  HighsLpBackend be;
  REQUIRE(be.loadModel(toModel(ifaceTinyLp())) == LpReturn::kOk);
  // Integer column: refused by the HighsLp load and by the conversion,
  // model untouched.
  HighsLp mip = ifaceAvgasLp();
  mip.integrality_.assign(mip.num_col_, HighsVarType::kContinuous);
  mip.integrality_[1] = HighsVarType::kInteger;
  REQUIRE(be.loadHighsLp(mip) == LpReturn::kError);
  REQUIRE(be.loadHighsLp(HighsLp(mip)) == LpReturn::kError);
  LpModel converted;
  REQUIRE(HighsLpBackend::fromHighsLp(mip, converted) == LpReturn::kError);
  // An inconsistent LpModel: refused, model untouched.
  LpModel broken = toModel(ifaceAvgasLp());
  broken.a_index[0] = broken.num_row;  // row index out of range
  REQUIRE(!broken.consistent());
  REQUIRE(be.loadModel(broken) == LpReturn::kError);
  broken = toModel(ifaceAvgasLp());
  broken.col_cost.pop_back();
  REQUIRE(be.loadModel(std::move(broken)) == LpReturn::kError);
  requireSameModel(ifaceTinyLp(), be);
  // An all-continuous integrality_ is accepted.
  mip.integrality_[1] = HighsVarType::kContinuous;
  REQUIRE(be.loadHighsLp(mip) == LpReturn::kOk);
  REQUIRE(be.numCols() == avgas_num_col);

  // Base defaults of the optional methods refuse.
  LpSolveResult result;
  be.solve(LpSolveRequest(), result);
  REQUIRE(result.status == LpStatus::kOptimal);
  bool has_ray = true;
  LpSparseVector v;
  REQUIRE(be.LpSolverInterface::getFarkasRay(has_ray, v) ==
          LpReturn::kWarning);
  REQUIRE(!has_ray);
  REQUIRE(!be.LpSolverInterface::hasFactorization());
  REQUIRE(be.LpSolverInterface::basicHeader() == nullptr);
  REQUIRE(be.LpSolverInterface::basisInverseRow(0, v) == LpReturn::kWarning);
  REQUIRE(be.LpSolverInterface::tableauRow(0, v) == LpReturn::kWarning);
  REQUIRE(be.LpSolverInterface::tableauColumn(0, v) == LpReturn::kWarning);
  {
    const std::vector<double> point(be.numCols(), 0.0);
    REQUIRE(be.LpSolverInterface::setPrimalStart(be.numCols(), point.data()) ==
            LpReturn::kWarning);
  }
  REQUIRE(be.LpSolverInterface::dualEdgeWeights() == nullptr);
  // The HiGHS overrides do answer.
  REQUIRE(be.hasFactorization());
  REQUIRE(be.basicHeader() != nullptr);

  // A method without its capability is refused before any work.
  ProfiledBackend masked(HighsLpEntry::kRun, kLpCapabilityBarrier);
  REQUIRE(masked.loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  LpSolveRequest request;
  request.method = LpMethod::kBarrier;
  REQUIRE(masked.solve(request, result) == LpReturn::kError);
  REQUIRE(result.status == LpStatus::kError);
  REQUIRE(result.native_status == -1);
  REQUIRE(masked.effort() == 0.0);
  REQUIRE(masked.highs().getModelStatus() == HighsModelStatus::kNotset);
  // ... and kDefault still works.
  REQUIRE(masked.solve(LpSolveRequest(), result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kOptimal);
}

TEST_CASE("LpIfaceMethodLimits", "[lp_iface]") {
  const HighsLp lp = ifaceAdlittle();
  // What each method honours (HighsLpBackend.h documents the source).
  {
    HighsLpBackend be;
    REQUIRE(be.honoursWorkLimit(LpMethod::kDualSimplex));
    REQUIRE(be.honoursWorkLimit(LpMethod::kPrimalSimplex));
    // Barrier counts (and stops within) the simplex clean-up after
    // crossover only: it honours the limit whenever crossover can run.
    REQUIRE(be.highs().getOptions().run_crossover == kHighsOnString);
    REQUIRE(be.honoursWorkLimit(LpMethod::kBarrier));
    REQUIRE(be.honoursWorkLimit(LpMethod::kBarrier, LpToggle::kOn));
    REQUIRE(!be.honoursWorkLimit(LpMethod::kBarrier, LpToggle::kOff));
    REQUIRE(!be.honoursWorkLimit(LpMethod::kFirstOrder));
    REQUIRE(!be.honoursWorkLimit(LpMethod::kFirstOrder, LpToggle::kOn));
    // Whether an honoured limit bounds the whole solve: simplex only.
    REQUIRE(be.countsAllWork(LpMethod::kDualSimplex));
    REQUIRE(be.countsAllWork(LpMethod::kPrimalSimplex));
    REQUIRE(be.countsAllWork(LpMethod::kDefault));  // "choose" is simplex
    REQUIRE(!be.countsAllWork(LpMethod::kBarrier));
    REQUIRE(!be.countsAllWork(LpMethod::kBarrier, LpToggle::kOn));
    REQUIRE(!be.countsAllWork(LpMethod::kBarrier, LpToggle::kOff));
    REQUIRE(!be.countsAllWork(LpMethod::kFirstOrder));
    REQUIRE(be.honoursInterrupt(LpMethod::kDualSimplex));
    REQUIRE(be.honoursInterrupt(LpMethod::kBarrier));
    REQUIRE(!be.honoursInterrupt(LpMethod::kFirstOrder));
    // kDefault follows the configured `solver`: "choose" is simplex.
    REQUIRE(be.highs().getOptions().solver == kHighsChooseString);
    REQUIRE(be.honoursWorkLimit(LpMethod::kDefault));
    LpSettings settings;
    settings.method = LpMethod::kBarrier;
    REQUIRE(be.configure(settings) == LpReturn::kOk);
    REQUIRE(be.honoursWorkLimit(LpMethod::kDefault));
    REQUIRE(!be.countsAllWork(LpMethod::kDefault));
    REQUIRE(be.highs().setOptionValue("run_crossover", kHighsOffString) ==
            HighsStatus::kOk);
    REQUIRE(!be.honoursWorkLimit(LpMethod::kDefault));
    REQUIRE(be.honoursWorkLimit(LpMethod::kDefault, LpToggle::kOn));
    REQUIRE(be.highs().setOptionValue("run_crossover", kHighsChooseString) ==
            HighsStatus::kOk);
    REQUIRE(be.honoursWorkLimit(LpMethod::kDefault));
    REQUIRE(be.honoursInterrupt(LpMethod::kDefault));
    settings.method = LpMethod::kFirstOrder;
    REQUIRE(be.configure(settings) == LpReturn::kOk);
    REQUIRE(!be.honoursInterrupt(LpMethod::kDefault));
    REQUIRE(be.highs().setOptionValue("solver", "qpasm") == HighsStatus::kOk);
    REQUIRE(!be.honoursWorkLimit(LpMethod::kDefault));
    REQUIRE(!be.honoursInterrupt(LpMethod::kDefault));
  }
  // Refusals: no work, no side effect.
  struct Case {
    LpMethod method;
    bool work;
    bool interrupt;
    LpToggle crossover;
  };
  const Case refused[] = {
      {LpMethod::kBarrier, true, false, LpToggle::kOff},
      {LpMethod::kFirstOrder, true, false, LpToggle::kDefault},
      {LpMethod::kFirstOrder, false, true, LpToggle::kDefault}};
  for (const Case& c : refused) {
    INFO("method " << static_cast<int>(c.method));
    HighsLpBackend be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    std::atomic<bool> flag(false);
    LpSolveRequest request;
    request.method = c.method;
    request.crossover = c.crossover;
    if (c.work) request.work_limit = 1.0;
    if (c.interrupt) request.interrupt = &flag;
    LpSolveResult result;
    REQUIRE(be.solve(request, result) == LpReturn::kError);
    REQUIRE(result.status == LpStatus::kError);
    REQUIRE(result.native_status == -1);
    REQUIRE(result.simplex_iterations == -1);
    REQUIRE(result.ipm_iterations == -1);
    REQUIRE(result.crossover_iterations == -1);
    REQUIRE(be.effort() == 0.0);
    REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kNotset);
    REQUIRE(be.highs().getOptions().solver == kHighsChooseString);
  }
  // kDefault resolved through the configuration is refused the same way.
  {
    HighsLpBackend be;
    LpSettings settings;
    settings.method = LpMethod::kBarrier;
    REQUIRE(be.configure(settings) == LpReturn::kOk);
    REQUIRE(be.highs().setOptionValue("run_crossover", kHighsOffString) ==
            HighsStatus::kOk);
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveRequest request;
    request.work_deadline = 1e9;
    LpSolveResult result;
    REQUIRE(be.solve(request, result) == LpReturn::kError);
    REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kNotset);
  }
  // run_centring and icrash override even an explicit method.
  {
    HighsLpBackend be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    REQUIRE(be.highs().setOptionValue("run_centring", true) ==
            HighsStatus::kOk);
    REQUIRE(!be.honoursWorkLimit(LpMethod::kDualSimplex));
    REQUIRE(!be.countsAllWork(LpMethod::kDualSimplex));
    REQUIRE(be.honoursInterrupt(LpMethod::kDualSimplex));
    LpSolveRequest request;
    request.method = LpMethod::kDualSimplex;
    request.work_limit = 1.0;
    LpSolveResult result;
    REQUIRE(be.solve(request, result) == LpReturn::kError);
    REQUIRE(result.native_status == -1);
    REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kNotset);
    REQUIRE(be.highs().setOptionValue("run_centring", false) ==
            HighsStatus::kOk);
    REQUIRE(be.highs().setOptionValue("icrash", true) == HighsStatus::kOk);
    REQUIRE(!be.honoursWorkLimit(LpMethod::kDualSimplex));
    REQUIRE(!be.countsAllWork(LpMethod::kDualSimplex));
    REQUIRE(!be.honoursInterrupt(LpMethod::kDualSimplex));
  }
  // Barrier honours a preset interrupt flag.
  {
    HighsLpBackend be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    std::atomic<bool> flag(true);
    LpSolveRequest request;
    request.method = LpMethod::kBarrier;
    request.interrupt = &flag;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(result.status == LpStatus::kInterrupted);
  }
  // Barrier with crossover under a work limit: not refused, and bitwise the
  // raw recipe -- IPX with a tick clamp callback that only the simplex
  // clean-up after crossover polls (the dual-vertex search's IPM dual start,
  // stage 4b).  A clamp of one tick stops a clean-up that does any work:
  // adlittle needs none, gas11's takes hundreds of simplex iterations.
  int clamped = 0;
  for (int pass = 0; pass < 4; pass++) {
    const int presolve = pass % 2;
    HighsLp ipm_lp = lp;
    if (pass >= 2) {
      // gas11 reads with a warning (ifaceMpsLp requires kOk)
      Highs reader;
      reader.setOptionValue("output_flag", false);
      REQUIRE(reader.readModel(std::string(HIGHS_DIR) +
                               "/check/instances/gas11.mps") !=
              HighsStatus::kError);
      ipm_lp = reader.getLp();
      ipm_lp.integrality_.clear();
    }
    INFO("presolve " << presolve << " fixture " << (pass < 2 ? "adlittle" : "gas11"));
    RawHighs raw;
    raw.setOptionValue("solver", kIpmString);
    if (!presolve) raw.setOptionValue("presolve", kHighsOffString);
    double stop = 0;
    {
      Highs* rp = &raw;
      const double* sp = &stop;
      raw.setCallback(
          [rp, sp](int, const std::string&, const HighsCallbackOutput*,
                   HighsCallbackInput* data_in, void*) {
            data_in->user_interrupt = rp->cumulativeSyntheticTick() > *sp;
          },
          nullptr);
      raw.startCallback(kCallbackSimplexInterrupt);
    }
    REQUIRE(raw.passModel(ipm_lp) == HighsStatus::kOk);
    stop = raw.cumulativeSyntheticTick() + 1.0;
    const HighsStatus raw_call = raw.run();
    HighsLpBackend be;
    REQUIRE(be.loadModel(toModel(ipm_lp)) == LpReturn::kOk);
    LpSolveRequest request;
    request.method = LpMethod::kBarrier;
    if (!presolve) request.presolve = LpToggle::kOff;
    request.work_limit = 1.0;
    LpSolveResult result;
    const LpReturn be_call = be.solve(request, result);
    REQUIRE(result.native_status != -1);  // not refused
    const bool stopped = raw.getModelStatus() == HighsModelStatus::kInterrupt;
    requireSameSolve(raw, raw_call, be, be_call, result, stopped);
    // (presolve may solve gas11 without the interior point)
    if (!presolve) REQUIRE(result.ipm_iterations > 0);
    if (stopped) clamped++;
  }
  REQUIRE(clamped > 0);  // the work limit did stop a clean-up
  // Barrier without crossover counts no work (the effort contract's "may
  // be 0").
  {
    HighsLpBackend be;
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveRequest request;
    request.method = LpMethod::kBarrier;
    request.crossover = LpToggle::kOff;
    LpSolveResult result;
    be.solve(request, result);
    REQUIRE(result.ipm_iterations > 0);
    REQUIRE(result.crossover_iterations == 0);  // did not run
    REQUIRE(result.work == 0.0);
  }
}

TEST_CASE("LpIfaceInfiniteBound", "[lp_iface]") {
  // |v| >= kLpInfiniteBound is infinite on input; reported as +-kLpInf.
  HighsLpBackend be;
  REQUIRE(be.highs().getOptions().infinite_bound == kLpInfiniteBound);
  LpModel model = toModel(ifaceTinyLp());
  model.col_upper = {kLpInfiniteBound, 5e20};
  model.col_lower = {-kLpInfiniteBound, 0.0};
  model.row_upper = {2e30};
  REQUIRE(be.loadModel(model) == LpReturn::kOk);
  double lower[2], upper[2], row_upper = 0;
  REQUIRE(be.getColBounds(0, 1, lower, upper) == LpReturn::kOk);
  REQUIRE(lower[0] == -kLpInf);
  REQUIRE(lower[1] == 0.0);
  REQUIRE(upper[0] == kLpInf);
  REQUIRE(upper[1] == kLpInf);
  REQUIRE(be.getRowBounds(0, 0, nullptr, &row_upper) == LpReturn::kOk);
  REQUIRE(row_upper == kLpInf);
  // Just below the threshold is finite.
  const LpIndex col = 1;
  const double lo = 0.0, up = 0.99e20;
  REQUIRE(be.changeColBounds(1, &col, &lo, &up) == LpReturn::kOk);
  REQUIRE(be.getColBounds(1, 1, nullptr, upper) == LpReturn::kOk);
  REQUIRE(upper[0] == up);
  // Edits apply the same threshold.
  const double huge = 1e21;
  REQUIRE(be.changeColBounds(1, &col, &lo, &huge) == LpReturn::kOk);
  REQUIRE(be.getColBounds(1, 1, nullptr, upper) == LpReturn::kOk);
  REQUIRE(upper[0] == kLpInf);
}

TEST_CASE("LpIfaceInfiniteBoundOption", "[lp_iface]") {
  // Options that change infinite_bound are corrected back to
  // kLpInfiniteBound, with a warning, at construction and on a later pass.
  HighsOptions options;
  options.infinite_bound = 1e15;
  options.output_flag = false;
  {
    HighsLpBackendConfig config;
    config.options = &options;
    HighsLpBackend be(config);
    REQUIRE(be.constructionStatus() == HighsStatus::kWarning);
    REQUIRE(be.highs().getOptions().infinite_bound == kLpInfiniteBound);
  }
  {
    HighsLpBackend be;
    REQUIRE(be.constructionStatus() == HighsStatus::kOk);
    REQUIRE(be.passHighsOptions(options) == HighsStatus::kWarning);
    REQUIRE(be.highs().getOptions().infinite_bound == kLpInfiniteBound);
    options.infinite_bound = kLpInfiniteBound;
    REQUIRE(be.passHighsOptions(options) == HighsStatus::kOk);
  }
}

// ---- Stage 2 additions: the queries the node LP (HighsLpRelaxation) uses --

TEST_CASE("LpIfaceModelViews", "[lp_iface]") {
  const HighsLp fixtures[] = {ifaceAdlittle(), ifaceAvgasLp(),
                              ifaceRowKindsLp()};
  for (const HighsLp& fixture : fixtures) {
    for (int convert = 0; convert < 2; convert++) {
      std::unique_ptr<HighsLpBackend> be =
          makeBackend(HighsLpEntry::kRun, convert != 0);
      REQUIRE(be->loadModel(toModel(fixture)) == LpReturn::kOk);
      LpSolveResult result;
      be->solve(LpSolveRequest(), result);
      // A cut-like edit, so the views see an appended row too.
      const double lower = -kHighsInf, upper = 100.0;
      const LpIndex start = 0, index[2] = {0, 1};
      const double value[2] = {1.0, 1.0};
      REQUIRE(be->addRows(1, &lower, &upper, 2, &start, index, value) ==
              LpReturn::kOk);
      const HighsLp& raw = be->highs().getLp();
      REQUIRE(be->numNonzeros() == raw.a_matrix_.numNz());
      const LpIndex n = be->numCols(), m = be->numRows();
      REQUIRE(std::vector<double>(be->colCostData(), be->colCostData() + n) ==
              raw.col_cost_);
      REQUIRE(std::vector<double>(be->colLowerData(),
                                  be->colLowerData() + n) == raw.col_lower_);
      REQUIRE(std::vector<double>(be->colUpperData(),
                                  be->colUpperData() + n) == raw.col_upper_);
      REQUIRE(std::vector<double>(be->rowLowerData(),
                                  be->rowLowerData() + m) == raw.row_lower_);
      REQUIRE(std::vector<double>(be->rowUpperData(),
                                  be->rowUpperData() + m) == raw.row_upper_);
      const LpIndex* a_start = nullptr;
      const LpIndex* a_index = nullptr;
      const double* a_value = nullptr;
      REQUIRE(raw.a_matrix_.isColwise());
      REQUIRE(be->colwiseMatrixData(a_start, a_index, a_value));
      for (LpIndex j = 0; j <= n; j++)
        REQUIRE(a_start[j] == raw.a_matrix_.start_[j]);
      for (HighsInt k = 0; k < raw.a_matrix_.numNz(); k++) {
        REQUIRE(a_index[k] == raw.a_matrix_.index_[k]);
        REQUIRE(a_value[k] == raw.a_matrix_.value_[k]);
      }
      // getModel: the override and the base-class assembly agree exactly.
      LpModel direct, assembled, expected;
      REQUIRE(be->getModel(direct) == LpReturn::kOk);
      REQUIRE(be->LpSolverInterface::getModel(assembled) == LpReturn::kOk);
      REQUIRE(HighsLpBackend::fromHighsLp(raw, expected) == LpReturn::kOk);
      for (const LpModel* model : {&direct, &assembled}) {
        REQUIRE(model->consistent());
        REQUIRE(model->num_col == expected.num_col);
        REQUIRE(model->num_row == expected.num_row);
        REQUIRE(model->col_cost == expected.col_cost);
        REQUIRE(model->col_lower == expected.col_lower);
        REQUIRE(model->col_upper == expected.col_upper);
        REQUIRE(model->row_lower == expected.row_lower);
        REQUIRE(model->row_upper == expected.row_upper);
        REQUIRE(model->a_start == expected.a_start);
        REQUIRE(model->a_index == expected.a_index);
        REQUIRE(model->a_value == expected.a_value);
      }
    }
  }
}

TEST_CASE("LpIfaceLiveSolveState", "[lp_iface]") {
  std::unique_ptr<HighsLpBackend> be = makeBackend(HighsLpEntry::kOptimizeLp);
  LpSolveResult state;
  // Nothing loaded (HiGHS's HighsInfo::valid is uninitialised until the
  // first load; the backend must not read it), then loaded and unsolved:
  // no current information either way.
  REQUIRE(be->currentSolveState(state) == LpReturn::kWarning);
  REQUIRE(state.status == LpStatus::kNotSolved);
  REQUIRE(be->loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
  REQUIRE(be->currentSolveState(state) == LpReturn::kWarning);
  REQUIRE(state.status == LpStatus::kNotSolved);
  LpSolveResult result;
  be->solve(LpSolveRequest(), result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(be->currentSolveState(state) == LpReturn::kOk);
  REQUIRE(state.status == result.status);
  REQUIRE(state.native_status == result.native_status);
  REQUIRE(state.objective == result.objective);
  REQUIRE(state.basis_valid == result.basis_valid);
  REQUIRE(state.primal_status == result.primal_status);
  REQUIRE(state.dual_status == result.dual_status);
  REQUIRE(state.max_primal_infeasibility == result.max_primal_infeasibility);
  REQUIRE(state.max_dual_infeasibility == result.max_dual_infeasibility);
  REQUIRE(state.simplex_iterations == result.simplex_iterations);
  REQUIRE(state.work == 0.0);
  // Basis statuses one by one equal the copied basis.
  LpBasis basis;
  REQUIRE(be->getBasis(basis) == LpReturn::kOk);
  for (LpIndex j = 0; j < be->numCols(); j++)
    REQUIRE(be->colBasisStatus(j) == basis.col_status[j]);
  for (LpIndex i = 0; i < be->numRows(); i++)
    REQUIRE(be->rowBasisStatus(i) == basis.row_status[i]);
  // The duals' tolerance is the option.
  REQUIRE(be->dualFeasibilityTolerance() ==
          be->highs().getOptions().dual_feasibility_tolerance);
  // An edit invalidates the live state (HiGHS: model status and info), not
  // the snapshot.
  const double lower = 0.0, upper = 1.0;
  REQUIRE(be->changeColBoundsRange(0, 0, &lower, &upper) == LpReturn::kOk);
  REQUIRE(be->currentSolveState(state) == LpReturn::kWarning);
  REQUIRE(state.status == LpStatus::kNotSolved);
  REQUIRE(!state.basis_valid);
  REQUIRE(be->lastResult().status == LpStatus::kOptimal);
}

TEST_CASE("LpIfaceMutableSolution", "[lp_iface]") {
  std::unique_ptr<HighsLpBackend> be = makeBackend(HighsLpEntry::kRun);
  REQUIRE(be->loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  LpSolveResult result;
  be->solve(LpSolveRequest(), result);
  REQUIRE(&be->mutableColValues() == &be->colValues());
  REQUIRE(&be->mutableColDuals() == &be->colDuals());
  const double x0 = be->colValues()[0];
  be->mutableColValues()[0] = x0 + 1.0;
  be->mutableColDuals()[1] = 42.0;
  REQUIRE(be->colValues()[0] == x0 + 1.0);
  REQUIRE(be->colDuals()[1] == 42.0);
  REQUIRE(be->highs().getSolution().col_value[0] == x0 + 1.0);
  // The next solve replaces the edited values.
  be->solve(LpSolveRequest(), result);
  REQUIRE(be->colValues()[0] == x0);
}

TEST_CASE("LpIfaceDenseTableau", "[lp_iface]") {
  for (int convert = 0; convert < 2; convert++) {
    std::unique_ptr<HighsLpBackend> be =
        makeBackend(HighsLpEntry::kOptimizeLp, convert != 0);
    REQUIRE(be->loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
    LpSolveResult result;
    be->solve(LpSolveRequest(), result);
    REQUIRE(be->hasFactorization());
    Highs& h = be->highs();
    const LpIndex num_col = be->numCols();
    const LpIndex num_row = be->numRows();
    std::vector<double> binv(num_row), raw_binv(num_row);
    std::vector<double> row(num_col), raw_row(num_col);
    std::vector<double> base_binv(num_row), base_row(num_col);
    LpSparseVector sparse_binv, sparse_row;
    for (LpIndex p = 0; p < num_row; p++) {
      REQUIRE(be->basisInverseRowDense(p, binv.data()) == LpReturn::kOk);
      REQUIRE(h.getBasisInverseRow(p, raw_binv.data()) == HighsStatus::kOk);
      REQUIRE(binv == raw_binv);
      for (int pass = 0; pass < 2; pass++) {
        const double* pass_binv = pass == 0 ? nullptr : binv.data();
        REQUIRE(be->tableauRowDense(p, row.data(), pass_binv) ==
                LpReturn::kOk);
        REQUIRE(h.getReducedRow(p, raw_row.data(), nullptr, nullptr,
                                pass_binv) == HighsStatus::kOk);
        REQUIRE(row == raw_row);
      }
      // The base-class defaults scatter the sparse forms.
      REQUIRE(be->basisInverseRow(p, sparse_binv) == LpReturn::kOk);
      REQUIRE(be->LpSolverInterface::basisInverseRowDense(
                  p, base_binv.data()) == LpReturn::kOk);
      REQUIRE(base_binv == sparse_binv.array);
      REQUIRE(be->tableauRow(p, sparse_row) == LpReturn::kOk);
      REQUIRE(be->LpSolverInterface::tableauRowDense(p, base_row.data()) ==
              LpReturn::kOk);
      REQUIRE(base_row == sparse_row.array);
    }
    REQUIRE(be->basisInverseRowDense(0, nullptr) == LpReturn::kError);
    REQUIRE(be->tableauRowDense(0, nullptr) == LpReturn::kError);
  }
}

TEST_CASE("LpIfaceSettingsIterationLimit", "[lp_iface]") {
  HighsLpBackend be;
  const HighsOptions& options = be.highs().getOptions();
  const HighsInt default_limit = options.simplex_iteration_limit;
  LpSettings settings;
  REQUIRE(be.configure(settings) == LpReturn::kOk);  // leave alone
  REQUIRE(options.simplex_iteration_limit == default_limit);
  settings.iteration_limit = 5;
  REQUIRE(be.configure(settings) == LpReturn::kOk);
  REQUIRE(options.simplex_iteration_limit == 5);
  settings.iteration_limit = kLpCountInf;
  REQUIRE(be.configure(settings) == LpReturn::kOk);
  REQUIRE(options.simplex_iteration_limit == kHighsIInf);
  // A simplex request writes the strategy only when it differs, and
  // restores it either way.
  REQUIRE(be.loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
  const HighsInt strategy = options.simplex_strategy;
  REQUIRE(strategy == kSimplexStrategyDual);
  LpSolveRequest request;
  LpSolveResult result;
  request.method = LpMethod::kDualSimplex;
  be.solve(request, result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(options.simplex_strategy == strategy);
  request.method = LpMethod::kPrimalSimplex;
  request.start = LpStart::kCold;
  be.solve(request, result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(options.simplex_strategy == strategy);
}

TEST_CASE("LpIfaceHighsSetup", "[lp_iface]") {
  HighsLpBackend be;
  const HighsOptions& options = be.highs().getOptions();
  REQUIRE(be.setHighsOptionValue("simplex_carry_densities", true) ==
          HighsStatus::kOk);
  REQUIRE(options.simplex_carry_densities);
  REQUIRE(be.setHighsOptionValue("simplex_update_limit", HighsInt{123}) ==
          HighsStatus::kOk);
  REQUIRE(options.simplex_update_limit == 123);
  REQUIRE(be.setHighsOptionValue(
              "primal_simplex_bound_perturbation_multiplier", 0.0) ==
          HighsStatus::kOk);
  REQUIRE(options.primal_simplex_bound_perturbation_multiplier == 0.0);
  REQUIRE(be.setHighsOptionValue("parallel", kHighsOffString) ==
          HighsStatus::kOk);
  REQUIRE(options.parallel == kHighsOffString);
  REQUIRE(be.setHighsOptionValue("parallel", std::string(kHighsOnString)) ==
          HighsStatus::kOk);
  REQUIRE(options.parallel == kHighsOnString);
  // infinite_bound is the interface's threshold: refused, unchanged.
  REQUIRE(be.setHighsOptionValue("infinite_bound", 1e10) ==
          HighsStatus::kError);
  REQUIRE(options.infinite_bound == kLpInfiniteBound);
  // The barrier solver kBarrier selects.
  be.setBarrierSolver(kIpxString);
  LpSettings settings;
  settings.method = LpMethod::kBarrier;
  REQUIRE(be.configure(settings) == LpReturn::kOk);
  REQUIRE(options.solver == kIpxString);
  // A private profiling target makes the kOptimizeLp entry usable.
  ensureScheduler();
  HighsProfiling profiling;
  HighsLpBackend lp;
  lp.setEntry(HighsLpEntry::kOptimizeLp);
  lp.initializeSingleThreadedProfiling(&profiling);
  REQUIRE(lp.loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  LpSolveResult result;
  REQUIRE(lp.solve(LpSolveRequest(), result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kOptimal);
}

TEST_CASE("LpIfaceFrozenRandvecGuard", "[lp_iface]") {
  // Low iteration counts never trip the guard.
  HighsLpBackend calm;
  for (int k = 0; k < 100; k++) calm.sampleNodeResolveIterations(3);
  REQUIRE(!calm.frozenRandvecLatchedOff());
  // A high mean trips it at the 16th sample, not before.
  HighsLpBackend be;
  for (int k = 0; k < 15; k++) be.sampleNodeResolveIterations(1000);
  REQUIRE(!be.frozenRandvecLatchedOff());
  be.sampleNodeResolveIterations(1000);
  REQUIRE(be.frozenRandvecLatchedOff());
  // A clone starts with a fresh guard and a fresh latch.
  std::unique_ptr<LpSolverInterface> copy = be.clone();
  REQUIRE(!HighsLpBackend::from(copy.get())->frozenRandvecLatchedOff());
  // Once freezing is off on a solver, its samples are ignored.
  HighsLpBackend off;
  off.disableFrozenRandvec();
  for (int k = 0; k < 40; k++) off.sampleNodeResolveIterations(1000);
  REQUIRE(off.frozenRandvecLatchedOff());
}

TEST_CASE("LpIfaceSettingsParallel", "[lp_iface]") {
  HighsLpBackend be;
  const HighsOptions& options = be.highs().getOptions();
  const std::string initial = options.parallel;
  LpSettings settings;
  REQUIRE(be.configure(settings) == LpReturn::kOk);  // leave alone
  REQUIRE(options.parallel == initial);
  settings.parallel = LpToggle::kOff;
  REQUIRE(be.configure(settings) == LpReturn::kOk);
  REQUIRE(options.parallel == kHighsOffString);
  settings.parallel = LpToggle::kOn;
  REQUIRE(be.configure(settings) == LpReturn::kOk);
  REQUIRE(options.parallel == kHighsOnString);
}

TEST_CASE("LpIfaceEmptyModelStatus", "[lp_iface]") {
  // No columns: every row activity is 0, so the rows' bounds decide.
  for (int infeasible = 0; infeasible < 2; infeasible++) {
    HighsLpBackend be;
    LpModel model;
    model.num_col = 0;
    model.num_row = 1;
    model.row_lower = {infeasible ? 1.0 : -1.0};
    model.row_upper = {2.0};
    model.a_start = {0};
    REQUIRE(be.loadModel(model) == LpReturn::kOk);
    LpSolveResult result;
    be.solve(LpSolveRequest(), result);
    REQUIRE(be.highs().getModelStatus() == HighsModelStatus::kModelEmpty);
    REQUIRE(result.status ==
            (infeasible ? LpStatus::kInfeasible : LpStatus::kOptimal));
  }
}

// ---- Backend-neutral conformance: views against queries -------------------
// Uses only the neutral API, so stage 5 can run it over every backend.

void requireViewsMatchQueries(const LpSolverInterface& be) {
  const LpIndex n = be.numCols(), m = be.numRows();
  std::vector<double> cost(n), lower(n), upper(n), rlower(m), rupper(m);
  if (n > 0) {
    REQUIRE(be.getColCosts(0, n - 1, cost.data()) == LpReturn::kOk);
    REQUIRE(be.getColBounds(0, n - 1, lower.data(), upper.data()) ==
            LpReturn::kOk);
  }
  if (m > 0)
    REQUIRE(be.getRowBounds(0, m - 1, rlower.data(), rupper.data()) ==
            LpReturn::kOk);
  for (LpIndex j = 0; j < n; j++) {
    REQUIRE(be.colCostData()[j] == cost[j]);
    REQUIRE(be.colLowerData()[j] == lower[j]);
    REQUIRE(be.colUpperData()[j] == upper[j]);
  }
  for (LpIndex i = 0; i < m; i++) {
    REQUIRE(be.rowLowerData()[i] == rlower[i]);
    REQUIRE(be.rowUpperData()[i] == rupper[i]);
  }
  // Infinite bounds are reported as +-kLpInf, never as a large number.
  for (const std::vector<double>* v : {&lower, &upper, &rlower, &rupper})
    for (double x : *v)
      REQUIRE((std::fabs(x) < kLpInfiniteBound || std::fabs(x) == kLpInf));
  const LpIndex* start = nullptr;
  const LpIndex* index = nullptr;
  const double* value = nullptr;
  REQUIRE(be.colwiseMatrixData(start, index, value));
  REQUIRE(start[0] == 0);
  REQUIRE(LpCount(start[n]) == be.numNonzeros());
  std::vector<LpIndex> col_index;
  std::vector<double> col_value;
  for (LpIndex j = 0; j < n; j++) {
    REQUIRE(be.getColumn(j, col_index, col_value) == LpReturn::kOk);
    REQUIRE(LpIndex(col_index.size()) == start[j + 1] - start[j]);
    // Same entries in the same order (the order itself is unspecified).
    for (LpIndex k = start[j]; k < start[j + 1]; k++) {
      REQUIRE(index[k] == col_index[k - start[j]]);
      REQUIRE(value[k] == col_value[k - start[j]]);
      REQUIRE(index[k] >= 0);
      REQUIRE(index[k] < m);
    }
  }
}

TEST_CASE("LpIfaceConformanceViews", "[lp_iface]") {
  const LpBackendKind kinds[] = {LpBackendKind::kHiGHS, LpBackendKind::kCplex};
  for (LpBackendKind kind : kinds) {
    if (!lpBackendAvailable(kind)) continue;
    INFO("backend " << lpBackendName(kind));
    std::unique_ptr<LpSolverInterface> be = createLpSolver(kind);
    REQUIRE(be != nullptr);
    LpModel model = toModel(ifaceAvgasLp());
    // Bounds at or beyond the infinite threshold load as infinite.
    model.col_upper[0] = 1e25;
    model.row_lower[0] = -1e30;
    REQUIRE(be->loadModel(model) == LpReturn::kOk);
    requireViewsMatchQueries(*be);
    REQUIRE(be->colUpperData()[0] == kLpInf);
    REQUIRE(be->rowLowerData()[0] == -kLpInf);
    // Bound and cost edits, one of them to "infinity".
    const LpIndex cols[2] = {1, 3};
    const double lo[2] = {0.25, 0.0}, up[2] = {0.75, 2e20};
    REQUIRE(be->changeColBounds(2, cols, lo, up) == LpReturn::kOk);
    const double cost[2] = {-3.0, 1.5};
    REQUIRE(be->changeColCosts(2, cols, cost) == LpReturn::kOk);
    const LpIndex rows[1] = {1};
    const double rlo[1] = {-2.0}, rup[1] = {1e21};
    REQUIRE(be->changeRowBounds(1, rows, rlo, rup) == LpReturn::kOk);
    requireViewsMatchQueries(*be);
    REQUIRE(be->colUpperData()[3] == kLpInf);
    REQUIRE(be->rowUpperData()[1] == kLpInf);
    // Structural edits: two rows added, one deleted.
    const double alower[2] = {-kLpInf, 0.0}, aupper[2] = {3.0, 4.0};
    const LpIndex astart[2] = {0, 2};
    const LpIndex aindex[4] = {0, 2, 1, 4};
    const double avalue[4] = {1.0, 1.0, 2.0, -1.0};
    const LpIndex m0 = be->numRows();
    REQUIRE(be->addRows(2, alower, aupper, 4, astart, aindex, avalue) ==
            LpReturn::kOk);
    requireViewsMatchQueries(*be);
    std::vector<LpIndex> mask(be->numRows(), 0);
    mask[m0] = 1;
    REQUIRE(be->deleteRowsMask(mask.data()) == LpReturn::kOk);
    REQUIRE(be->numRows() == m0 + 1);
    requireViewsMatchQueries(*be);
    // A solve is a mutating call: views read afresh still match.
    LpSolveResult result;
    be->solve(LpSolveRequest(), result);
    requireViewsMatchQueries(*be);
  }
}

// The lambda-cleanup LP's pattern (stage 3): one persistent LP configured
// once (log off, presolve off, carried densities and DSE weights, a sticky
// iteration limit), edited and re-solved warm, with a cumulative work
// deadline on every solve and a cold retry.  Before stage 3 it was a raw
// Highs solved through runAuxiliary() (rawSerialRun() here) with a
// tick-clamp callback installed once; the factory instance with
// LpThreads::kSerial and work_deadline must match it bitwise.  Run on a thread of a -j 2 scheduler, where a
// hard-coded threads=1 would be refused.
TEST_CASE("LpIfaceAuxiliaryPattern", "[lp_iface]") {
  const int kThreads = 2;
  Highs outer;
  outer.resetGlobalScheduler(true);
  outer.setOptionValue("output_flag", false);
  outer.setOptionValue("threads", kThreads);
  REQUIRE(outer.passModel(ifaceTinyLp()) == HighsStatus::kOk);
  REQUIRE(outer.run() == HighsStatus::kOk);
  REQUIRE(highs::parallel::attached_num_threads() == kThreads);

  const HighsLp lp = ifaceAdlittle();
  double full_ticks = 0;
  {
    RawHighs h;
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    REQUIRE(rawSerialRun(h) == HighsStatus::kOk);
    full_ticks = h.cumulativeSyntheticTick();
  }
  REQUIRE(full_ticks > 0);

  // Before: the raw recipe.
  RawHighs raw;
  raw.setOptionValue("presolve", kHighsOffString);
  raw.setOptionValue("simplex_carry_densities", true);
  raw.setOptionValue("simplex_carry_dse_weights", true);
  raw.setOptionValue("simplex_iteration_limit", HighsInt{10000});
  double stop = 1e300;
  {
    Highs* rp = &raw;
    const double* sp = &stop;
    raw.setCallback(
        [rp, sp](int, const std::string&, const HighsCallbackOutput*,
                 HighsCallbackInput* data_in, void*) {
          data_in->user_interrupt = rp->cumulativeSyntheticTick() > *sp;
        },
        nullptr);
    raw.startCallback(kCallbackSimplexInterrupt);
  }
  REQUIRE(raw.passModel(lp) == HighsStatus::kOk);

  // After: the factory instance, neutral settings plus HiGHS-only tuning.
  std::unique_ptr<LpSolverInterface> be = createLpSolver(defaultLpBackend());
  REQUIRE(be != nullptr);
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.presolve = LpToggle::kOff;
  settings.threads = LpThreads::kSerial;
  settings.iteration_limit = 10000;
  REQUIRE(be->configure(settings) == LpReturn::kOk);
  HighsLpBackend* hb = HighsLpBackend::from(be.get());
  REQUIRE(hb != nullptr);
  REQUIRE(hb->setHighsOptionValue("simplex_carry_densities", true) ==
          HighsStatus::kOk);
  REQUIRE(hb->setHighsOptionValue("simplex_carry_dse_weights", true) ==
          HighsStatus::kOk);
  REQUIRE(be->loadModel(toModel(lp)) == LpReturn::kOk);

  auto request = [&](LpStart start) {
    LpSolveRequest r;
    r.start = start;
    r.time_limit = 1e3;
    r.work_deadline = stop;
    return r;
  };
  LpSolveResult result;
  // 1. First solve (cold by construction).
  raw.setOptionValue("time_limit", raw.getRunTime() + 1e3);
  HighsStatus raw_call = rawSerialRun(raw);
  LpReturn be_call = be->solve(request(LpStart::kWarm), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(raw.getOptions().threads == kThreads);
  REQUIRE(hb->highs().getOptions().threads == kThreads);
  REQUIRE(hb->highs().getOptions().parallel == kHighsOffString);

  // 2. Cost and row-bound edits, warm re-solve.
  std::vector<double> cost(lp.col_cost_.begin(), lp.col_cost_.begin() + 10);
  for (double& c : cost) c *= 1.5;
  REQUIRE(raw.changeColsCost(0, 9, cost.data()) == HighsStatus::kOk);
  REQUIRE(be->changeColCostsRange(0, 9, cost.data()) == LpReturn::kOk);
  const LpIndex row = 0;
  const double lo = lp.row_lower_[0] - 1, up = lp.row_upper_[0] + 1;
  REQUIRE(raw.changeRowBounds(row, lo, up) == HighsStatus::kOk);
  REQUIRE(be->changeRowBounds(1, &row, &lo, &up) == LpReturn::kOk);
  raw_call = rawSerialRun(raw);
  be_call = be->solve(request(LpStart::kWarm), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);

  // 3. Cold solve under a deadline that binds.
  stop = raw.cumulativeSyntheticTick() + 0.1 * full_ticks;
  raw.clearSolver();
  raw_call = rawSerialRun(raw);
  REQUIRE(raw.getModelStatus() == HighsModelStatus::kInterrupt);
  be_call = be->solve(request(LpStart::kCold), result);
  requireSameSolve(raw, raw_call, *be, be_call, result, true);

  // 4. Cold retry with the deadline out of reach.
  stop = 1e300;
  raw.clearSolver();
  raw_call = rawSerialRun(raw);
  be_call = be->solve(request(LpStart::kCold), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);
  REQUIRE(result.status == LpStatus::kOptimal);

  // 5. The load (design note, stage 3 decision 4).  The cleanup assembles
  // its closure row-wise and used to pass that HighsLp as is; now it
  // transposes it into the column-wise LpModel, each column listing its
  // rows in increasing order.  That must be exactly the matrix HiGHS
  // builds from the row-wise HighsLp, and solve the same.
  {
    HighsLp rowwise = lp;
    rowwise.ensureRowwise();
    REQUIRE(rowwise.a_matrix_.isRowwise());
    const HighsInt num_col = rowwise.num_col_, num_row = rowwise.num_row_;
    const std::vector<HighsInt>& rs = rowwise.a_matrix_.start_;
    const std::vector<HighsInt>& ri = rowwise.a_matrix_.index_;
    const std::vector<double>& rv = rowwise.a_matrix_.value_;
    // The cleanup's transpose (buildWorkerLp).
    LpModel model;
    model.num_col = num_col;
    model.num_row = num_row;
    model.col_cost = rowwise.col_cost_;
    model.col_lower = rowwise.col_lower_;
    model.col_upper = rowwise.col_upper_;
    model.row_lower = rowwise.row_lower_;
    model.row_upper = rowwise.row_upper_;
    const LpIndex num_nz = rs[num_row];
    model.a_start.assign(num_col + 1, 0);
    for (LpIndex k = 0; k < num_nz; ++k) ++model.a_start[ri[k] + 1];
    for (HighsInt c = 0; c < num_col; ++c)
      model.a_start[c + 1] += model.a_start[c];
    model.a_index.resize(num_nz);
    model.a_value.resize(num_nz);
    std::vector<LpIndex> fill(model.a_start.begin(), model.a_start.end() - 1);
    for (HighsInt r = 0; r < num_row; ++r)
      for (LpIndex k = rs[r]; k < rs[r + 1]; ++k) {
        const LpIndex pos = fill[ri[k]]++;
        model.a_index[pos] = r;
        model.a_value[pos] = rv[k];
      }

    RawHighs raw_rw;
    raw_rw.setOptionValue("presolve", kHighsOffString);
    REQUIRE(raw_rw.passModel(rowwise) == HighsStatus::kOk);
    std::unique_ptr<LpSolverInterface> be_rw =
        createLpSolver(defaultLpBackend());
    REQUIRE(be_rw->configure(settings) == LpReturn::kOk);
    REQUIRE(be_rw->loadModel(std::move(model)) == LpReturn::kOk);

    const HighsSparseMatrix& held = raw_rw.getLp().a_matrix_;
    REQUIRE(held.isColwise());
    const LpIndex* start = nullptr;
    const LpIndex* index = nullptr;
    const double* value = nullptr;
    REQUIRE(be_rw->colwiseMatrixData(start, index, value));
    REQUIRE(std::vector<LpIndex>(start, start + num_col + 1) == held.start_);
    REQUIRE(std::vector<LpIndex>(index, index + num_nz) == held.index_);
    REQUIRE(std::vector<double>(value, value + num_nz) == held.value_);

    const HighsStatus raw_rw_call = rawSerialRun(raw_rw);
    LpSolveRequest plain;
    const LpReturn be_rw_call = be_rw->solve(plain, result);
    requireSameSolve(raw_rw, raw_rw_call, *be_rw, be_rw_call, result);
    REQUIRE(result.status == LpStatus::kOptimal);
  }

  outer.resetGlobalScheduler(true);
}

// A backend that is HiGHS underneath but does not identify as such, so
// HighsLpBackend::from() refuses it: the path any other backend takes.
class ForeignKindBackend : public HighsLpBackend {
 public:
  LpBackendKind kind() const override { return LpBackendKind::kCplex; }
};

// HighsLpBackend::loadHighsLpInto (stage 4a): the HiGHS adapter takes the
// HighsLp as is (loadHighsLp); any other backend gets fromHighsLp +
// loadModel.  Both hold the same model and solve the same; a
// non-continuous integrality is refused by both, the instance untouched.
TEST_CASE("LpIfaceLoadHighsLpInto", "[lp_iface]") {
  const HighsLp lp = ifaceAvgasLp();
  std::unique_ptr<LpSolverInterface> native = createLpSolver(LpBackendKind::kHiGHS);
  ForeignKindBackend foreign_backend;
  LpSolverInterface& foreign = foreign_backend;
  REQUIRE(HighsLpBackend::from(native.get()) != nullptr);
  REQUIRE(HighsLpBackend::from(&foreign) == nullptr);
  REQUIRE(HighsLpBackend::loadHighsLpInto(*native, lp) == LpReturn::kOk);
  HighsLp moved = lp;
  REQUIRE(HighsLpBackend::loadHighsLpInto(foreign, std::move(moved)) ==
          LpReturn::kOk);
  LpModel a, b;
  REQUIRE(native->getModel(a) == LpReturn::kOk);
  REQUIRE(foreign.getModel(b) == LpReturn::kOk);
  REQUIRE(a.num_col == b.num_col);
  REQUIRE(a.num_row == b.num_row);
  REQUIRE(a.col_cost == b.col_cost);
  REQUIRE(a.col_lower == b.col_lower);
  REQUIRE(a.col_upper == b.col_upper);
  REQUIRE(a.row_lower == b.row_lower);
  REQUIRE(a.row_upper == b.row_upper);
  REQUIRE(a.a_start == b.a_start);
  REQUIRE(a.a_index == b.a_index);
  REQUIRE(a.a_value == b.a_value);
  LpSolveResult ra, rb;
  REQUIRE(native->solve(LpSolveRequest(), ra) == LpReturn::kOk);
  REQUIRE(foreign.solve(LpSolveRequest(), rb) == LpReturn::kOk);
  REQUIRE(ra.status == LpStatus::kOptimal);
  REQUIRE(rb.status == LpStatus::kOptimal);
  REQUIRE(ra.objective == rb.objective);
  REQUIRE(native->colValues() == foreign.colValues());

  HighsLp integer = ifaceTinyLp();
  integer.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous};
  REQUIRE(HighsLpBackend::loadHighsLpInto(*native, integer) ==
          LpReturn::kError);
  REQUIRE(HighsLpBackend::loadHighsLpInto(foreign, std::move(integer)) ==
          LpReturn::kError);
  REQUIRE(native->numCols() == a.num_col);
  REQUIRE(foreign.numCols() == b.num_col);

  // The HiGHS path is loadHighsLp: annotation channels are forwarded (the
  // copy keeps the caller's model, the rvalue overload moves it).
  HighsLp annotated = lp;
  annotated.bilevel_.pairs.emplace_back(0, 1);
  std::unique_ptr<LpSolverInterface> copied =
      createLpSolver(LpBackendKind::kHiGHS);
  REQUIRE(HighsLpBackend::loadHighsLpInto(*copied, annotated) ==
          LpReturn::kOk);
  REQUIRE(annotated.col_cost_.size() == (size_t)lp.num_col_);
  const HighsLp& held = HighsLpBackend::from(copied.get())->highs().getLp();
  REQUIRE(held.bilevel_.pairs.size() == 1);
  REQUIRE(held.bilevel_.pairs[0].first == 0);
  REQUIRE(held.bilevel_.pairs[0].second == 1);
  std::unique_ptr<LpSolverInterface> moved_in =
      createLpSolver(LpBackendKind::kHiGHS);
  REQUIRE(HighsLpBackend::loadHighsLpInto(*moved_in, std::move(annotated)) ==
          LpReturn::kOk);
  REQUIRE(annotated.col_cost_.empty());
  REQUIRE(annotated.bilevel_.pairs.empty());
  const HighsLp& held2 = HighsLpBackend::from(moved_in.get())->highs().getLp();
  REQUIRE(held2.bilevel_.pairs.size() == 1);
  REQUIRE(held2.col_cost_ == lp.col_cost_);
}

// The certification repair LP's pattern (stage 4a, M10): a fresh instance
// on the optimizeLp entry with the MIP's profiling target; the primal
// feasibility tolerance, dual simplex, presolve left to the backend and the
// serial thread policy as settings; every solve with the remaining wall time
// and, when capped, a work limit relative to its own start.  Before: a raw
// Highs with the same options but no thread policy, and a tick-clamp
// callback started only for a capped solve.  On the optimizeLp entry the
// thread policy's two option writes change nothing (the simplex reads
// neither), so the two must agree bitwise: cold, then warm after bound
// edits under a binding cap, then warm again uncapped.
TEST_CASE("LpIfaceRepairPattern", "[lp_iface]") {
  const HighsLp lp = ifaceAdlittle();
  const double primal_tol = 1e-6;

  RawHighs raw(HighsLpEntry::kOptimizeLp);
  raw.setOptionValue("primal_feasibility_tolerance", primal_tol);
  raw.setOptionValue("solver", kSimplexString);
  double stop = kHighsInf;
  {
    Highs* rp = &raw;
    const double* sp = &stop;
    raw.setCallback(
        [rp, sp](int, const std::string&, const HighsCallbackOutput*,
                 HighsCallbackInput* data_in, void*) {
          data_in->user_interrupt = rp->cumulativeSyntheticTick() > *sp;
        },
        nullptr);
  }
  REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
  // One raw solve as the site wrote it: time limit on the instance's clock,
  // the callback started only under a finite cap.
  auto raw_solve = [&](double cap) {
    raw.setOptionValue("time_limit", raw.getRunTime() + 1e3);
    stop = raw.cumulativeSyntheticTick() + cap;
    if (cap < kHighsInf) raw.startCallback(kCallbackSimplexInterrupt);
    const HighsStatus call = raw.optimizeLp();
    if (cap < kHighsInf) raw.stopCallback(kCallbackSimplexInterrupt);
    return call;
  };

  ProfiledBackend backend(HighsLpEntry::kOptimizeLp);
  LpSolverInterface& be = backend;
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.primal_feasibility_tolerance = primal_tol;
  settings.method = LpMethod::kDualSimplex;
  settings.threads = LpThreads::kSerial;
  REQUIRE(be.configure(settings) == LpReturn::kOk);
  REQUIRE(HighsLpBackend::loadHighsLpInto(be, lp) == LpReturn::kOk);
  auto request = [](double cap) {
    LpSolveRequest r;
    r.time_limit = 1e3;
    r.work_limit = cap;
    return r;
  };
  LpSolveResult result;

  // 1. Cold, presolved, uncapped.
  HighsStatus raw_call = raw_solve(kHighsInf);
  LpReturn be_call = be.solve(request(kLpInf), result);
  requireSameSolve(raw, raw_call, be, be_call, result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(backend.highs().getOptions().parallel == kHighsOffString);
  REQUIRE(raw.getOptions().parallel == kHighsChooseString);
  const double cold_ticks = result.work;
  REQUIRE(cold_ticks > 0);

  // 2. All bounds reset (the repair writes every column and row bound);
  // columns above their optimum's half are pulled down to it, so the held
  // basis is primal infeasible.  Warm, under a cap that binds.
  std::vector<double> col_lower = lp.col_lower_, col_upper = lp.col_upper_;
  const std::vector<double> x = raw.getSolution().col_value;
  for (HighsInt j = 0; j < lp.num_col_; j++)
    if (x[j] > 0) col_upper[j] = std::max(col_lower[j], 0.5 * x[j]);
  const HighsInt n = lp.num_col_, m = lp.num_row_;
  REQUIRE(raw.changeColsBounds(0, n - 1, col_lower.data(), col_upper.data()) ==
          HighsStatus::kOk);
  REQUIRE(raw.changeRowsBounds(0, m - 1, lp.row_lower_.data(),
                               lp.row_upper_.data()) == HighsStatus::kOk);
  REQUIRE(be.changeColBoundsRange(0, n - 1, col_lower.data(),
                                  col_upper.data()) == LpReturn::kOk);
  REQUIRE(be.changeRowBoundsRange(0, m - 1, lp.row_lower_.data(),
                                  lp.row_upper_.data()) == LpReturn::kOk);
  REQUIRE(be.basisValid());
  const double cap = 1e-3 * cold_ticks;
  raw_call = raw_solve(cap);
  REQUIRE(raw.getModelStatus() == HighsModelStatus::kInterrupt);
  be_call = be.solve(request(cap), result);
  requireSameSolve(raw, raw_call, be, be_call, result, true);

  // 3. Warm again, uncapped.
  raw_call = raw_solve(kHighsInf);
  be_call = be.solve(request(kLpInf), result);
  requireSameSolve(raw, raw_call, be, be_call, result);
  REQUIRE(result.status != LpStatus::kWorkLimit);
}

// The SD extended-formulation LP's pattern (stage 4a, M13): a fresh
// instance with presolve on and the serial thread policy, a loaded base
// model, zero-cost free columns appended without nonzeros, rows appended one
// at a time over old and new columns, one cold solve, row duals read.
// Before: a raw default Highs with presolve on, addCols with null index
// arrays, addRow per row and runAuxiliary.  Bitwise equal.
TEST_CASE("LpIfaceExtendedFormulationPattern", "[lp_iface]") {
  const HighsLp lp = ifaceAvgasLp();
  const HighsInt n0 = lp.num_col_;
  const HighsInt nz = 3;
  // z_k <= x_k (k < nz) and sum_k z_k >= 1
  struct Row {
    double lo, up;
    std::vector<HighsInt> index;
    std::vector<double> value;
  };
  std::vector<Row> rows;
  for (HighsInt k = 0; k < nz; k++)
    rows.push_back(Row{-kHighsInf, 0.0, {k, n0 + k}, {-1.0, 1.0}});
  rows.push_back(Row{1.0, kHighsInf, {n0, n0 + 1, n0 + 2}, {1.0, 1.0, 1.0}});
  const std::vector<double> zeros(nz, 0.0);
  const std::vector<double> lbs(nz, -kHighsInf), ubs(nz, kHighsInf);

  RawHighs raw;
  raw.setOptionValue("presolve", kHighsOnString);
  REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
  REQUIRE(raw.addCols(nz, zeros.data(), lbs.data(), ubs.data(), 0, nullptr,
                      nullptr, nullptr) == HighsStatus::kOk);
  for (const Row& r : rows)
    REQUIRE(raw.addRow(r.lo, r.up, (HighsInt)r.index.size(), r.index.data(),
                       r.value.data()) == HighsStatus::kOk);
  const HighsStatus raw_call = rawSerialRun(raw);

  std::unique_ptr<LpSolverInterface> be = createLpSolver(defaultLpBackend());
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.presolve = LpToggle::kOn;
  settings.threads = LpThreads::kSerial;
  REQUIRE(be->configure(settings) == LpReturn::kOk);
  REQUIRE(HighsLpBackend::loadHighsLpInto(*be, lp) == LpReturn::kOk);
  const std::vector<LpIndex> starts(nz, 0);
  REQUIRE(be->addCols(nz, zeros.data(), lbs.data(), ubs.data(), 0,
                      starts.data(), nullptr, nullptr) == LpReturn::kOk);
  const LpIndex row_start = 0;
  for (const Row& r : rows)
    REQUIRE(be->addRows(1, &r.lo, &r.up, (LpIndex)r.index.size(), &row_start,
                        r.index.data(), r.value.data()) == LpReturn::kOk);
  REQUIRE(be->numCols() == n0 + nz);
  REQUIRE(be->numRows() == lp.num_row_ + (HighsInt)rows.size());
  LpSolveResult result;
  const LpReturn be_call = be->solve(LpSolveRequest(), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(be->rowDuals().size() == (size_t)be->numRows());
}

// Stage 4b, B12: the dual-vertex search's hand pivot on its dual polyhedron
// LP (bilevel/core/dual_vertex_search.cpp).  The walk reads the basis
// statuses and the basic header, takes tableau columns for its own ratio
// test, installs the pivoted basis it builds (an alien basis: a fresh
// HighsBasis before) and re-solves.  The interface sequence must be bitwise
// the raw one: same solves, same header, same tableau columns in the same
// order (the ratio test breaks near-ties in that order), same pivots.
TEST_CASE("LpIfaceDualVertexPattern", "[lp_iface]") {
  ensureScheduler();
  size_t unsorted_columns = 0;
  for (const char* name : {"adlittle", "25fv47"}) {
    INFO("fixture " << name);
    const HighsLp lp = ifaceMpsLp(name);
    const HighsInt num_col = lp.num_col_, num_row = lp.num_row_;

    // Before: hgs_aux_lp's preamble plus the walk's scale strategy.
    RawHighs raw;
    raw.setOptionValue("presolve", kHighsOffString);
    raw.setOptionValue("simplex_carry_densities", true);
    raw.setOptionValue("simplex_carry_dse_weights", true);
    raw.setOptionValue("simplex_freeze_random_vectors", true);
    raw.setOptionValue("simplex_scale_strategy", HighsInt{0});
    REQUIRE(raw.passModel(lp) == HighsStatus::kOk);

    // After: the factory instance.
    std::unique_ptr<LpSolverInterface> be = createLpSolver(defaultLpBackend());
    LpSettings settings;
    settings.output = LpToggle::kOff;
    settings.presolve = LpToggle::kOff;
    settings.threads = LpThreads::kSerial;
    REQUIRE(be->configure(settings) == LpReturn::kOk);
    HighsLpBackend* hb = HighsLpBackend::from(be.get());
    REQUIRE(hb != nullptr);
    REQUIRE(hb->setHighsOptionValue("simplex_carry_densities", true) ==
            HighsStatus::kOk);
    REQUIRE(hb->setHighsOptionValue("simplex_carry_dse_weights", true) ==
            HighsStatus::kOk);
    REQUIRE(hb->setHighsOptionValue("simplex_freeze_random_vectors", true) ==
            HighsStatus::kOk);
    REQUIRE(hb->setHighsOptionValue("simplex_scale_strategy", HighsInt{0}) ==
            HighsStatus::kOk);
    REQUIRE(HighsLpBackend::loadHighsLpInto(*be, lp) == LpReturn::kOk);

    // The start: costs replaced through the set form, then solved.
    std::vector<double> cost(lp.col_cost_);
    std::vector<HighsInt> idx(num_col);
    for (HighsInt j = 0; j < num_col; j++) {
      idx[j] = j;
      cost[j] = std::fabs(cost[j]) + 0.25 * (j % 3);
    }
    REQUIRE(raw.changeColsCost(num_col, idx.data(), cost.data()) ==
            HighsStatus::kOk);
    REQUIRE(be->changeColCosts(num_col, idx.data(), cost.data()) ==
            LpReturn::kOk);
    LpSolveResult result;
    HighsStatus raw_call = rawSerialRun(raw);
    LpReturn be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);
    REQUIRE(result.status == LpStatus::kOptimal);

    std::vector<double> w_raw(num_row), w_raw_again(num_row);
    std::vector<HighsInt> w_raw_index(num_row);
    LpSparseVector w;
    int pivots = 0;
    for (int move = 0; move < 6; move++) {
      // State, as read_dual_state reads it.
      const HighsBasis raw_basis = raw.getBasis();
      REQUIRE(raw_basis.valid);
      REQUIRE(be->basisValid());
      std::vector<HighsInt> raw_basic(num_row);
      REQUIRE(raw.getBasicVariables(raw_basic.data()) == HighsStatus::kOk);
      const LpIndex* header = be->basicHeader();
      REQUIRE(header != nullptr);
      std::vector<HighsInt> basic(num_row);
      for (HighsInt p = 0; p < num_row; p++) {
        basic[p] = header[p] < num_col ? header[p]
                                       : -(1 + header[p] - num_col);
        REQUIRE(basic[p] == raw_basic[p]);
      }
      std::vector<LpBasisStatus> cstat(num_col);
      std::vector<LpBasisStatus> rstat(num_row);
      for (HighsInt j = 0; j < num_col; j++) {
        cstat[j] = be->colBasisStatus(j);
        REQUIRE(static_cast<int>(cstat[j]) ==
                static_cast<int>(raw_basis.col_status[j]));
      }
      for (HighsInt i = 0; i < num_row; i++)
        rstat[i] = be->rowBasisStatus(i);
      const std::vector<double>& lam = be->colValues();
      REQUIRE(lam == raw.getSolution().col_value);

      // Every nonbasic column's tableau column, raw (indexed) and through
      // the interface; the first one with a finite ratio is the move.
      HighsInt enter = -1, leave_pos = -1;
      bool leave_up = false;
      for (HighsInt j = 0; j < num_col; j++) {
        if (cstat[j] == LpBasisStatus::kBasic) continue;
        HighsInt nnz = -1;
        REQUIRE(raw.getReducedColumn(j, w_raw.data(), &nnz,
                                     w_raw_index.data()) == HighsStatus::kOk);
        REQUIRE(be->tableauColumn(j, w) == LpReturn::kOk);
        REQUIRE(w.count == nnz);
        bool sorted = true;
        for (HighsInt k = 0; k < nnz; k++) {
          REQUIRE(w.index[k] == w_raw_index[k]);
          if (k > 0 && w_raw_index[k] < w_raw_index[k - 1]) sorted = false;
        }
        REQUIRE(w.array == w_raw);
        if (!sorted) unsorted_columns++;
        if (enter >= 0) continue;
        // The walk's ratio test (towards the column's other bound).
        const double dir = cstat[j] == LpBasisStatus::kUpper ? -1.0 : 1.0;
        double tbest = kHighsInf, lw = 0.0;
        HighsInt lpos = -1;
        bool lup = false;
        for (HighsInt k = 0; k < nnz; k++) {
          const HighsInt i = w_raw_index[k];
          const double wi = dir * w_raw[i];
          if (std::fabs(wi) < 1e-9) continue;
          const HighsInt v = basic[i];
          if (v < 0) continue;
          double ratio;
          bool to_up = false;
          if (wi > 0) {
            if (!std::isfinite(lp.col_lower_[v])) continue;
            ratio = (lam[v] - lp.col_lower_[v]) / wi;
          } else {
            if (!std::isfinite(lp.col_upper_[v])) continue;
            ratio = (lp.col_upper_[v] - lam[v]) / (-wi);
            to_up = true;
          }
          ratio = std::max(0.0, ratio);
          if (ratio < tbest - 1e-12 ||
              (ratio <= tbest + 1e-12 && lpos >= 0 && std::fabs(wi) > lw)) {
            tbest = ratio;
            lpos = i;
            lup = to_up;
            lw = std::fabs(wi);
          }
        }
        if (lpos >= 0) {
          enter = j;
          leave_pos = lpos;
          leave_up = lup;
        }
      }
      if (enter < 0) break;

      // The pivoted basis: a fresh (alien) HighsBasis before, an inexact
      // LpBasis now.
      HighsBasis b;
      b.valid = true;
      b.col_status = raw_basis.col_status;
      b.row_status = raw_basis.row_status;
      LpBasis lb;
      lb.valid = true;
      lb.exact = false;
      lb.col_status = cstat;
      lb.row_status = rstat;
      b.col_status[enter] = HighsBasisStatus::kBasic;
      lb.col_status[enter] = LpBasisStatus::kBasic;
      const HighsInt v = basic[leave_pos];
      b.col_status[v] =
          leave_up ? HighsBasisStatus::kUpper : HighsBasisStatus::kLower;
      lb.col_status[v] = leave_up ? LpBasisStatus::kUpper : LpBasisStatus::kLower;
      const HighsStatus raw_set = raw.setBasis(b);
      REQUIRE(be->setBasis(lb) == R(raw_set));
      raw_call = rawSerialRun(raw);
      be_call = be->solve(LpSolveRequest(), result);
      requireSameSolve(raw, raw_call, *be, be_call, result);
      if (result.status != LpStatus::kOptimal) break;
      pivots++;
    }
    REQUIRE(pivots > 0);
  }
  // The order is exercised: some column's nonzeros are not in position order.
  REQUIRE(unsorted_columns > 0);
}

// Stage 4b review: the primal start (kLpCapabilityPrimalStart), greedy's
// opt-in follower warm start.  On HiGHS it is exactly Highs::setSolution
// with the column values: a cold solve from the point is bitwise the raw
// recipe, for a point off the optimum and at it, with presolve off (the
// warm start's case) and on.  A wrong size or null pointer is refused with
// the instance untouched.
TEST_CASE("LpIfacePrimalStart", "[lp_iface]") {
  ensureScheduler();
  for (const char* name : {"adlittle", "avgas"}) {
    INFO("fixture " << name);
    const HighsLp lp =
        std::string(name) == "avgas" ? ifaceAvgasLp() : ifaceMpsLp(name);
    // The optimum, for a start at it and a perturbed one.
    std::vector<double> opt;
    {
      RawHighs h;
      REQUIRE(h.passModel(lp) == HighsStatus::kOk);
      REQUIRE(h.run() == HighsStatus::kOk);
      opt = h.getSolution().col_value;
    }
    for (int variant = 0; variant < 4; variant++) {
      const bool at_opt = variant < 2;
      const bool presolve = variant % 2 == 1;
      INFO("at_opt " << at_opt << " presolve " << presolve);
      std::vector<double> point(opt);
      if (!at_opt)
        for (size_t j = 0; j < point.size(); j++)
          point[j] = 0.5 * point[j] + 0.25 * (j % 3);
      RawHighs raw;
      if (!presolve) raw.setOptionValue("presolve", kHighsOffString);
      REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
      HighsSolution start;
      start.col_value = point;
      const HighsStatus raw_set = raw.setSolution(start);
      const HighsStatus raw_call = raw.run();

      HighsLpBackend be;
      REQUIRE(be.hasCapability(kLpCapabilityPrimalStart));
      LpSettings settings;
      if (!presolve) settings.presolve = LpToggle::kOff;
      REQUIRE(be.configure(settings) == LpReturn::kOk);
      REQUIRE(HighsLpBackend::loadHighsLpInto(be, lp) == LpReturn::kOk);
      REQUIRE(be.setPrimalStart(be.numCols(), point.data()) == R(raw_set));
      LpSolveResult result;
      const LpReturn be_call = be.solve(LpSolveRequest(), result);
      requireSameSolve(raw, raw_call, be, be_call, result);
      REQUIRE(result.status == LpStatus::kOptimal);
    }
    // Refusals leave the instance untouched: its next solve is a warm 0.
    HighsLpBackend be;
    REQUIRE(HighsLpBackend::loadHighsLpInto(be, lp) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(be.setPrimalStart(be.numCols() - 1, opt.data()) ==
            LpReturn::kError);
    REQUIRE(be.setPrimalStart(be.numCols(), nullptr) == LpReturn::kError);
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.simplex_iterations == 0);
  }
}

// Conformance (any available backend): a primal start never changes the
// result, only the path -- from the optimum or a perturbed point the solve
// reaches the same optimal objective; without the capability the call is a
// kWarning no-op.
TEST_CASE("LpIfaceConformancePrimalStart", "[lp_iface]") {
  ensureScheduler();
  const LpBackendKind kinds[] = {LpBackendKind::kHiGHS, LpBackendKind::kCplex};
  for (LpBackendKind kind : kinds) {
    if (!lpBackendAvailable(kind)) continue;
    INFO("backend " << lpBackendName(kind));
    const LpModel model = toModel(ifaceAdlittle());
    std::unique_ptr<LpSolverInterface> ref = createLpSolver(kind);
    REQUIRE(ref->loadModel(model) == LpReturn::kOk);
    LpSolveResult ref_result;
    REQUIRE(ref->solve(LpSolveRequest(), ref_result) == LpReturn::kOk);
    REQUIRE(ref_result.status == LpStatus::kOptimal);
    const std::vector<double> opt = ref->colValues();
    for (int perturb = 0; perturb < 2; perturb++) {
      std::vector<double> point(opt);
      if (perturb)
        for (size_t j = 0; j < point.size(); j++) point[j] *= 0.5;
      std::unique_ptr<LpSolverInterface> be = createLpSolver(kind);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      const LpReturn set = be->setPrimalStart(be->numCols(), point.data());
      if (!be->hasCapability(kLpCapabilityPrimalStart)) {
        REQUIRE(set == LpReturn::kWarning);
      } else {
        REQUIRE(set != LpReturn::kError);
      }
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(std::fabs(result.objective - ref_result.objective) <=
              1e-9 * std::max(1.0, std::fabs(ref_result.objective)));
    }
  }
}

// ---- Stage 5a: backend-neutral conformance suite --------------------------
// Every case below uses the neutral API only and runs over every backend
// compiled into the build (HiGHS always; CPLEX with LP_IFACE_CPLEX=ON).
// It asserts backend-independent truths -- optima, statuses, sign
// conventions, basis and tableau identities, limits -- not bitwise equality
// (the bitwise cases above stay HiGHS-only).

std::vector<LpBackendKind> conformanceBackends() {
  std::vector<LpBackendKind> kinds;
  const LpBackendKind all[] = {LpBackendKind::kHiGHS, LpBackendKind::kCplex,
                               LpBackendKind::kHiGHSUpstream};
  for (LpBackendKind kind : all)
    if (lpBackendAvailable(kind)) kinds.push_back(kind);
  return kinds;
}

std::unique_ptr<LpSolverInterface> conformanceSolver(LpBackendKind kind) {
  std::string error;
  std::unique_ptr<LpSolverInterface> be = createLpSolver(kind, &error);
  INFO("createLpSolver: " << error);
  REQUIRE(be != nullptr);
  if (kind == LpBackendKind::kHiGHSUpstream) {
    LpSettings settings;
    settings.threads = LpThreads::kFixed;
    settings.num_threads = 1;
    REQUIRE(be->configure(settings) == LpReturn::kOk);
  }
  return be;
}

// Two ranged rows, one active at each end, a '>=' row and a second ranged
// row whose logicals are basic at the optimum, and a free row:
//   min -2x - y + z + 2w,  0 <= x, y, z, w <= 3
//   r0: 1 <= x + y <= 4   (optimum: at upper, nonbasic)
//   r1: 2 <= z + w <= 6   (optimum: at lower, nonbasic)
//   r2: x - z >= -1       (basic)
//   r3: x + y + z + w     (free, basic)
//   r4: -10 <= x - y <= 10 (basic)
// Unique primal (x, y, z, w) = (3, 1, 2, 0) and unique duals.
HighsLp ifaceRangedLp() {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 5;
  lp.col_cost_ = {-2.0, -1.0, 1.0, 2.0};
  lp.col_lower_ = {0.0, 0.0, 0.0, 0.0};
  lp.col_upper_ = {3.0, 3.0, 3.0, 3.0};
  lp.row_lower_ = {1.0, 2.0, -1.0, -kHighsInf, -10.0};
  lp.row_upper_ = {4.0, 6.0, kHighsInf, kHighsInf, 10.0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  // x: r0 r2 r3 r4; y: r0 r3 r4; z: r1 r2 r3; w: r1 r3
  lp.a_matrix_.start_ = {0, 4, 7, 10, 12};
  lp.a_matrix_.index_ = {0, 2, 3, 4, 0, 3, 4, 1, 2, 3, 1, 3};
  lp.a_matrix_.value_ = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, -1.0,
                         1.0, -1.0, 1.0, 1.0, 1.0};
  return lp;
}

// The same LP as a maximisation (costs negated): optimum 5.
HighsLp ifaceRangedMaxLp() {
  HighsLp lp = ifaceRangedLp();
  lp.sense_ = ObjSense::kMaximize;
  for (double& c : lp.col_cost_) c = -c;
  return lp;
}

struct ConformanceFixture {
  std::string name;
  HighsLp lp;
  LpStatus status;
};

std::vector<ConformanceFixture> conformanceFixtures() {
  std::vector<ConformanceFixture> f;
  f.push_back({"tiny", ifaceTinyLp(), LpStatus::kOptimal});
  f.push_back({"avgas", ifaceAvgasLp(), LpStatus::kOptimal});
  f.push_back({"adlittle", ifaceAdlittle(), LpStatus::kOptimal});
  f.push_back({"25fv47", ifaceMpsLp("25fv47"), LpStatus::kOptimal});
  f.push_back({"rowkinds", ifaceRowKindsLp(), LpStatus::kOptimal});
  f.push_back({"ranged", ifaceRangedLp(), LpStatus::kOptimal});
  f.push_back({"ranged-max", ifaceRangedMaxLp(), LpStatus::kOptimal});
  f.push_back({"infeasible", ifaceInfeasibleLp(), LpStatus::kInfeasible});
  f.push_back({"unbounded", ifaceUnboundedLp(), LpStatus::kUnbounded});
  return f;
}

// Reference optimum: a raw Highs run.
double referenceObjective(const HighsLp& lp) {
  Highs h;
  h.setOptionValue("output_flag", false);
  REQUIRE(h.passModel(lp) == HighsStatus::kOk);
  REQUIRE(h.run() == HighsStatus::kOk);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  return h.getInfo().objective_function_value;
}

bool closeRel(double a, double b, double tol) {
  return std::fabs(a - b) <= tol * std::max(1.0, std::max(std::fabs(a),
                                                          std::fabs(b)));
}

// The last solve's solution is a primal-dual optimal pair of the model the
// instance holds, in the contract's conventions: row values are activities,
// c - A^T y = d, the objective includes the offset, and the dual signs
// match the basis statuses in the model's sense.
void requireOptimalSolution(const LpSolverInterface& be, double tol) {
  LpModel model;
  REQUIRE(be.getModel(model) == LpReturn::kOk);
  const LpIndex n = model.num_col, m = model.num_row;
  REQUIRE(be.primalValuesValid());
  REQUIRE(be.dualValuesValid());
  const std::vector<double>& x = be.colValues();
  const std::vector<double>& d = be.colDuals();
  const std::vector<double>& r = be.rowValues();
  const std::vector<double>& y = be.rowDuals();
  REQUIRE(LpIndex(x.size()) == n);
  REQUIRE(LpIndex(d.size()) == n);
  REQUIRE(LpIndex(r.size()) == m);
  REQUIRE(LpIndex(y.size()) == m);
  std::vector<double> activity(m, 0.0), aty(n, 0.0);
  for (LpIndex j = 0; j < n; j++)
    for (LpIndex k = model.a_start[j]; k < model.a_start[j + 1]; k++) {
      activity[model.a_index[k]] += model.a_value[k] * x[j];
      aty[j] += model.a_value[k] * y[model.a_index[k]];
    }
  double cx = model.offset;
  for (LpIndex j = 0; j < n; j++) {
    cx += model.col_cost[j] * x[j];
    REQUIRE(x[j] >= model.col_lower[j] - tol * (1 + std::fabs(x[j])));
    REQUIRE(x[j] <= model.col_upper[j] + tol * (1 + std::fabs(x[j])));
    INFO("col " << j << " d " << d[j] << " c - A^T y "
                << model.col_cost[j] - aty[j]);
    REQUIRE(closeRel(d[j], model.col_cost[j] - aty[j], tol));
  }
  for (LpIndex i = 0; i < m; i++) {
    INFO("row " << i << " value " << r[i] << " activity " << activity[i]);
    REQUIRE(closeRel(r[i], activity[i], tol));
    REQUIRE(r[i] >= model.row_lower[i] - tol * (1 + std::fabs(r[i])));
    REQUIRE(r[i] <= model.row_upper[i] + tol * (1 + std::fabs(r[i])));
  }
  REQUIRE(closeRel(be.objectiveValue(), cx, tol));
  REQUIRE(closeRel(be.lastResult().objective, cx, tol));
  // Dual signs and complementary slackness against the basis statuses.
  if (!be.basisValid()) return;
  const double s = model.sense == LpSense::kMinimize ? 1.0 : -1.0;
  LpIndex num_basic = 0;
  for (LpIndex j = 0; j < n; j++) {
    const LpBasisStatus st = be.colBasisStatus(j);
    INFO("col " << j << " status " << int(st) << " x " << x[j] << " d "
                << d[j]);
    if (st == LpBasisStatus::kBasic) {
      num_basic++;
      REQUIRE(std::fabs(d[j]) <= tol * (1 + std::fabs(model.col_cost[j])));
    } else if (st == LpBasisStatus::kLower) {
      REQUIRE(closeRel(x[j], model.col_lower[j], tol));
      if (model.col_lower[j] != model.col_upper[j]) REQUIRE(s * d[j] >= -tol);
    } else if (st == LpBasisStatus::kUpper) {
      REQUIRE(closeRel(x[j], model.col_upper[j], tol));
      if (model.col_lower[j] != model.col_upper[j]) REQUIRE(s * d[j] <= tol);
    } else if (st == LpBasisStatus::kZero) {
      REQUIRE(std::fabs(x[j]) <= tol);
    }
  }
  for (LpIndex i = 0; i < m; i++) {
    const LpBasisStatus st = be.rowBasisStatus(i);
    INFO("row " << i << " status " << int(st) << " value " << r[i] << " in ["
                << model.row_lower[i] << ", " << model.row_upper[i]
                << "] dual " << y[i]);
    if (st == LpBasisStatus::kBasic) {
      num_basic++;
      REQUIRE(std::fabs(y[i]) <= tol);
    } else if (st == LpBasisStatus::kLower) {
      REQUIRE(closeRel(r[i], model.row_lower[i], tol));
      if (model.row_lower[i] != model.row_upper[i]) REQUIRE(s * y[i] >= -tol);
    } else if (st == LpBasisStatus::kUpper) {
      REQUIRE(closeRel(r[i], model.row_upper[i], tol));
      if (model.row_lower[i] != model.row_upper[i]) REQUIRE(s * y[i] <= tol);
    } else if (st == LpBasisStatus::kZero) {
      REQUIRE(model.row_lower[i] == -kLpInf);
      REQUIRE(model.row_upper[i] == kLpInf);
    }
  }
  REQUIRE(num_basic == m);
}

TEST_CASE("LpIfaceConformanceSolve", "[lp_iface]") {
  const std::vector<ConformanceFixture> fixtures = conformanceFixtures();
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    for (const ConformanceFixture& f : fixtures) {
      INFO("fixture " << f.name);
      const double reference =
          f.status == LpStatus::kOptimal ? referenceObjective(f.lp) : 0.0;
      const LpToggle presolves[] = {LpToggle::kDefault, LpToggle::kOff,
                                    LpToggle::kOn};
      for (LpToggle presolve : presolves) {
        INFO("presolve " << int(presolve));
        std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
        REQUIRE(be->loadModel(toModel(f.lp)) == LpReturn::kOk);
        LpSolveRequest request;
        request.presolve = presolve;
        LpSolveResult result;
        REQUIRE(be->solve(request, result) == LpReturn::kOk);
        REQUIRE(result.status == f.status);
        REQUIRE(result.call_status == LpReturn::kOk);
        REQUIRE(result.native_status >= 0);
        REQUIRE(result.simplex_iterations >= 0);
        REQUIRE(result.work >= 0.0);
        if (f.status != LpStatus::kOptimal) continue;
        REQUIRE(closeRel(result.objective, reference, 1e-7));
        REQUIRE(result.primal_status == LpSolutionStatus::kFeasible);
        REQUIRE(result.dual_status == LpSolutionStatus::kFeasible);
        REQUIRE(result.basis_valid);
        REQUIRE(result.max_primal_infeasibility <= 1e-6);
        REQUIRE(result.max_dual_infeasibility <= 1e-6);
        requireOptimalSolution(*be, 1e-6);
        // The live state agrees with the snapshot right after the solve.
        LpSolveResult state;
        REQUIRE(be->currentSolveState(state) == LpReturn::kOk);
        REQUIRE(state.status == result.status);
        REQUIRE(state.objective == result.objective);
      }
    }
  }
}

// The ranged fixture has unique primal and dual solutions: every backend
// reports the same values, in both senses.
TEST_CASE("LpIfaceConformanceDualSigns", "[lp_iface]") {
  const HighsLp fixtures[] = {ifaceRangedLp(), ifaceRangedMaxLp()};
  for (const HighsLp& lp : fixtures) {
    Highs h;
    h.setOptionValue("output_flag", false);
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    REQUIRE(h.run() == HighsStatus::kOk);
    const HighsSolution& ref = h.getSolution();
    for (LpBackendKind kind : conformanceBackends()) {
      INFO("backend " << lpBackendName(kind) << " sense " << int(lp.sense_));
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(toModel(lp)) == LpReturn::kOk);
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      for (LpIndex j = 0; j < be->numCols(); j++) {
        REQUIRE(std::fabs(be->colValues()[j] - ref.col_value[j]) < 1e-9);
        REQUIRE(std::fabs(be->colDuals()[j] - ref.col_dual[j]) < 1e-9);
      }
      for (LpIndex i = 0; i < be->numRows(); i++) {
        REQUIRE(std::fabs(be->rowValues()[i] - ref.row_value[i]) < 1e-9);
        REQUIRE(std::fabs(be->rowDuals()[i] - ref.row_dual[i]) < 1e-9);
      }
      // Both ranged rows are nonbasic, one at each end: the status mapping
      // of ranged rows ('R' on CPLEX) in both directions.
      REQUIRE(be->rowBasisStatus(0) == LpBasisStatus::kUpper);
      REQUIRE(be->rowBasisStatus(1) == LpBasisStatus::kLower);
      REQUIRE(be->colBasisStatus(0) == LpBasisStatus::kUpper);
      REQUIRE(be->colBasisStatus(3) == LpBasisStatus::kLower);
      requireOptimalSolution(*be, 1e-9);
    }
  }
}

// Statuses agree, where kLower and kUpper of an equality row or a fixed
// column are the same thing (contract, LpBasisStatus: HiGHS may report
// either; CPLEX's 'E' row and a fixed column read back as kLower).
void requireSameStatuses(const LpModel& model, const LpBasis& a,
                         const LpBasis& b) {
  REQUIRE(a.col_status.size() == b.col_status.size());
  REQUIRE(a.row_status.size() == b.row_status.size());
  auto same = [](LpBasisStatus x, LpBasisStatus y, bool fixed) {
    if (x == y) return true;
    const bool xb = x == LpBasisStatus::kLower || x == LpBasisStatus::kUpper;
    const bool yb = y == LpBasisStatus::kLower || y == LpBasisStatus::kUpper;
    return fixed && xb && yb;
  };
  for (size_t j = 0; j < a.col_status.size(); j++) {
    INFO("col " << j);
    REQUIRE(same(a.col_status[j], b.col_status[j],
                 model.col_lower[j] == model.col_upper[j]));
  }
  for (size_t i = 0; i < a.row_status.size(); i++) {
    INFO("row " << i);
    REQUIRE(same(a.row_status[i], b.row_status[i],
                 model.row_lower[i] == model.row_upper[i]));
  }
}

// get -> set -> get keeps the statuses; a warm re-solve from the installed
// basis takes 0 iterations, on the same instance, on a fresh one, and on
// every other backend (the basis-status mapping round-trips through each
// backend's native form).
TEST_CASE("LpIfaceConformanceBasisRoundTrip", "[lp_iface]") {
  const HighsLp fixtures[] = {ifaceRangedLp(), ifaceRowKindsLp(),
                              ifaceAvgasLp(), ifaceAdlittle(),
                              ifaceMpsLp("25fv47")};
  const std::vector<LpBackendKind> kinds = conformanceBackends();
  for (const HighsLp& lp : fixtures) {
    const LpModel model = toModel(lp);
    for (LpBackendKind kind : kinds) {
      INFO("backend " << lpBackendName(kind) << " rows " << lp.num_row_);
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      REQUIRE(!be->basisValid());
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      requireOptimalSolution(*be, 1e-6);
      const double objective = result.objective;
      LpBasis basis, again;
      REQUIRE(be->getBasis(basis) == LpReturn::kOk);
      REQUIRE(basis.valid);
      REQUIRE(basis.exact);
      REQUIRE(LpIndex(basis.col_status.size()) == be->numCols());
      REQUIRE(LpIndex(basis.row_status.size()) == be->numRows());
      for (LpIndex j = 0; j < be->numCols(); j++)
        REQUIRE(basis.col_status[j] == be->colBasisStatus(j));
      for (LpIndex i = 0; i < be->numRows(); i++)
        REQUIRE(basis.row_status[i] == be->rowBasisStatus(i));
      REQUIRE(be->setBasis(basis) == LpReturn::kOk);
      REQUIRE(be->basisValid());
      REQUIRE(be->getBasis(again) == LpReturn::kOk);
      REQUIRE(again.col_status == basis.col_status);
      REQUIRE(again.row_status == basis.row_status);
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(result.simplex_iterations == 0);
      REQUIRE(closeRel(result.objective, objective, 1e-9));
      // Into a fresh instance of every backend.
      for (LpBackendKind target : kinds) {
        INFO("target " << lpBackendName(target));
        std::unique_ptr<LpSolverInterface> other = conformanceSolver(target);
        REQUIRE(other->loadModel(model) == LpReturn::kOk);
        REQUIRE(other->setBasis(basis) == LpReturn::kOk);
        REQUIRE(other->basisValid());
        LpSolveRequest request;
        request.presolve = LpToggle::kOff;
        REQUIRE(other->solve(request, result) == LpReturn::kOk);
        REQUIRE(result.status == LpStatus::kOptimal);
        REQUIRE(result.simplex_iterations == 0);
        REQUIRE(closeRel(result.objective, objective, 1e-7));
        LpBasis installed;
        REQUIRE(other->getBasis(installed) == LpReturn::kOk);
        requireSameStatuses(model, installed, basis);
      }
      // kLower and kUpper swapped on every nonbasic equality row and fixed
      // column: the same basis, accepted by every backend.
      {
        LpBasis swapped = basis;
        swapped.exact = true;
        int num_swapped = 0;
        auto swap = [&num_swapped](LpBasisStatus& st) {
          if (st == LpBasisStatus::kLower) {
            st = LpBasisStatus::kUpper;
            num_swapped++;
          } else if (st == LpBasisStatus::kUpper) {
            st = LpBasisStatus::kLower;
            num_swapped++;
          }
        };
        for (LpIndex j = 0; j < model.num_col; j++)
          if (model.col_lower[j] == model.col_upper[j])
            swap(swapped.col_status[j]);
        for (LpIndex i = 0; i < model.num_row; i++)
          if (model.row_lower[i] == model.row_upper[i])
            swap(swapped.row_status[i]);
        for (LpBackendKind target : kinds) {
          INFO("swapped into " << lpBackendName(target) << ", "
                               << num_swapped << " swapped");
          std::unique_ptr<LpSolverInterface> other =
              conformanceSolver(target);
          REQUIRE(other->loadModel(model) == LpReturn::kOk);
          REQUIRE(other->setBasis(swapped) == LpReturn::kOk);
          LpSolveRequest request;
          request.presolve = LpToggle::kOff;
          REQUIRE(other->solve(request, result) == LpReturn::kOk);
          REQUIRE(result.status == LpStatus::kOptimal);
          REQUIRE(result.simplex_iterations == 0);
          REQUIRE(closeRel(result.objective, objective, 1e-7));
        }
      }
      // clearSolverState drops the basis: the next solve is cold.
      REQUIRE(be->clearSolverState() == LpReturn::kOk);
      REQUIRE(!be->basisValid());
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(be->basisValid());
    }
  }
}

// Applies one scripted edit to both an instance and an LpModel copy.
struct EditScript {
  LpSolverInterface& be;
  LpModel& model;
  void colBounds(LpIndex j, double lo, double up) {
    REQUIRE(be.changeColBounds(1, &j, &lo, &up) == LpReturn::kOk);
    model.col_lower[j] = lo;
    model.col_upper[j] = up;
  }
  void colBoundsRange(LpIndex from, LpIndex to, double lo, double up) {
    std::vector<double> l(to - from + 1, lo), u(to - from + 1, up);
    REQUIRE(be.changeColBoundsRange(from, to, l.data(), u.data()) ==
            LpReturn::kOk);
    for (LpIndex j = from; j <= to; j++) {
      model.col_lower[j] = lo;
      model.col_upper[j] = up;
    }
  }
  void cost(LpIndex j, double c) {
    REQUIRE(be.changeColCosts(1, &j, &c) == LpReturn::kOk);
    model.col_cost[j] = c;
  }
  void costRange(LpIndex from, LpIndex to, double factor) {
    std::vector<double> c(to - from + 1);
    for (LpIndex j = from; j <= to; j++)
      c[j - from] = model.col_cost[j] * factor;
    REQUIRE(be.changeColCostsRange(from, to, c.data()) == LpReturn::kOk);
    for (LpIndex j = from; j <= to; j++) model.col_cost[j] = c[j - from];
  }
  void rowBounds(LpIndex i, double lo, double up) {
    REQUIRE(be.changeRowBounds(1, &i, &lo, &up) == LpReturn::kOk);
    model.row_lower[i] = lo;
    model.row_upper[i] = up;
  }
  void rowBoundsRange(LpIndex from, LpIndex to, const double* lo,
                      const double* up) {
    REQUIRE(be.changeRowBoundsRange(from, to, lo, up) == LpReturn::kOk);
    for (LpIndex i = from; i <= to; i++) {
      model.row_lower[i] = lo[i - from];
      model.row_upper[i] = up[i - from];
    }
  }
};

// The model the instance holds equals `model` exactly (bounds, costs,
// sense, offset; A as a set of entries per column).
void requireHoldsModel(const LpSolverInterface& be, const LpModel& model) {
  LpModel held;
  REQUIRE(be.getModel(held) == LpReturn::kOk);
  REQUIRE(held.num_col == model.num_col);
  REQUIRE(held.num_row == model.num_row);
  REQUIRE(held.sense == model.sense);
  REQUIRE(held.offset == model.offset);
  REQUIRE(held.col_cost == model.col_cost);
  REQUIRE(held.col_lower == model.col_lower);
  REQUIRE(held.col_upper == model.col_upper);
  REQUIRE(held.row_lower == model.row_lower);
  REQUIRE(held.row_upper == model.row_upper);
  for (LpIndex j = 0; j < model.num_col; j++) {
    std::vector<std::pair<LpIndex, double>> a, b;
    for (LpIndex k = held.a_start[j]; k < held.a_start[j + 1]; k++)
      a.push_back(std::make_pair(held.a_index[k], held.a_value[k]));
    for (LpIndex k = model.a_start[j]; k < model.a_start[j + 1]; k++)
      if (model.a_value[k] != 0.0)
        b.push_back(std::make_pair(model.a_index[k], model.a_value[k]));
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    REQUIRE(a == b);
  }
}

// A warm re-solve after edits reaches what a fresh instance of the same
// backend reaches on the edited model, solved from scratch.
void requireMatchesScratch(LpSolverInterface& be, LpBackendKind kind,
                           const LpModel& model) {
  requireHoldsModel(be, model);
  LpSolveResult warm, cold;
  REQUIRE(be.solve(LpSolveRequest(), warm) == LpReturn::kOk);
  std::unique_ptr<LpSolverInterface> scratch = conformanceSolver(kind);
  REQUIRE(scratch->loadModel(model) == LpReturn::kOk);
  REQUIRE(scratch->solve(LpSolveRequest(), cold) == LpReturn::kOk);
  REQUIRE(warm.status == cold.status);
  if (warm.status == LpStatus::kOptimal) {
    REQUIRE(closeRel(warm.objective, cold.objective, 1e-7));
    requireOptimalSolution(be, 1e-6);
  }
}

TEST_CASE("LpIfaceConformanceEdits", "[lp_iface]") {
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    {
      INFO("ranged");
      LpModel model = toModel(ifaceRangedLp());
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      EditScript edit{*be, model};
      edit.colBounds(0, 0.5, 2.5);
      requireMatchesScratch(*be, kind, model);
      edit.cost(3, -1.0);
      edit.costRange(0, 1, 2.0);
      requireMatchesScratch(*be, kind, model);
      // Row kinds change: ranged -> one-sided -> equality -> free -> ranged.
      edit.rowBounds(0, -kLpInf, 3.5);
      requireMatchesScratch(*be, kind, model);
      edit.rowBounds(0, 2.0, 2.0);
      requireMatchesScratch(*be, kind, model);
      edit.rowBounds(1, -kLpInf, kLpInf);
      requireMatchesScratch(*be, kind, model);
      const double lo[3] = {0.1, 1.5, -1e30}, up[3] = {0.3, 1e30, 2.0};
      edit.rowBoundsRange(0, 2, lo, up);
      // Bounds at or beyond 1e20 are infinite.
      model.row_upper[1] = kLpInf;
      model.row_lower[2] = -kLpInf;
      requireMatchesScratch(*be, kind, model);
      edit.colBoundsRange(1, 3, -1.0, 1e25);
      model.col_upper[1] = model.col_upper[2] = model.col_upper[3] = kLpInf;
      requireMatchesScratch(*be, kind, model);
      // Sense and offset.
      REQUIRE(be->changeObjectiveOffset(5.0) == LpReturn::kOk);
      model.offset = 5.0;
      requireMatchesScratch(*be, kind, model);
      REQUIRE(be->changeObjectiveSense(LpSense::kMaximize) == LpReturn::kOk);
      model.sense = LpSense::kMaximize;
      edit.colBoundsRange(0, 3, -2.0, 2.0);
      requireMatchesScratch(*be, kind, model);
    }
    {
      INFO("adlittle");
      LpModel model = toModel(ifaceAdlittle());
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      EditScript edit{*be, model};
      const LpIndex j = basicColumnAboveLower(*be);
      REQUIRE(j >= 0);
      edit.colBounds(j, model.col_lower[j], be->colValues()[j] * 0.5);
      requireMatchesScratch(*be, kind, model);
      edit.costRange(0, model.num_col / 2, 1.5);
      requireMatchesScratch(*be, kind, model);
      for (LpIndex i = 0; i < model.num_row; i += 5)
        if (model.row_upper[i] < kLpInf)
          edit.rowBounds(i, model.row_lower[i], model.row_upper[i] * 1.1 + 1);
      requireMatchesScratch(*be, kind, model);
      // A coefficient change.
      const LpIndex row = model.a_index[model.a_start[2]];
      REQUIRE(be->changeCoefficient(row, 2, 0.75) == LpReturn::kOk);
      model.a_value[model.a_start[2]] = 0.75;
      requireMatchesScratch(*be, kind, model);
    }
  }
}

TEST_CASE("LpIfaceConformanceAddDelete", "[lp_iface]") {
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    const LpModel base = toModel(ifaceAvgasLp());
    std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
    REQUIRE(be->loadModel(base) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    LpModel model = base;
    // Rows: one '<=', one ranged, one free, one equality, one with no
    // entries.
    {
      const double lo[5] = {-kLpInf, -1.0, -kLpInf, 0.5, -2.0};
      const double up[5] = {1.5, 0.25, kLpInf, 0.5, 2.0};
      const LpIndex start[5] = {0, 2, 4, 6, 8};
      const LpIndex index[8] = {0, 1, 2, 3, 4, 5, 6, 7};
      const double value[8] = {1.0, 1.0, 1.0, -1.0, 1.0, 1.0, 2.0, 1.0};
      REQUIRE(be->addRows(5, lo, up, 8, start, index, value) == LpReturn::kOk);
      // Transpose into the column-wise copy.
      LpModel next = model;
      next.num_row += 5;
      for (LpIndex k = 0; k < 5; k++) {
        next.row_lower.push_back(lo[k]);
        next.row_upper.push_back(up[k]);
      }
      next.a_start.assign(1, 0);
      next.a_index.clear();
      next.a_value.clear();
      for (LpIndex j = 0; j < model.num_col; j++) {
        for (LpIndex k = model.a_start[j]; k < model.a_start[j + 1]; k++) {
          next.a_index.push_back(model.a_index[k]);
          next.a_value.push_back(model.a_value[k]);
        }
        for (LpIndex r = 0; r < 5; r++) {
          const LpIndex end = r == 4 ? 8 : start[r + 1];
          for (LpIndex k = start[r]; k < end; k++)
            if (index[k] == j) {
              next.a_index.push_back(model.num_row + r);
              next.a_value.push_back(value[k]);
            }
        }
        next.a_start.push_back(LpIndex(next.a_index.size()));
      }
      model = next;
    }
    REQUIRE(be->numRows() == model.num_row);
    requireMatchesScratch(*be, kind, model);
    // Columns: one with entries, one without.
    {
      const double cost[2] = {-1.0, 0.5}, lo[2] = {0.0, -kLpInf},
                   up[2] = {1.0, 3.0};
      const LpIndex start[2] = {0, 1};
      const LpIndex index[2] = {0, model.num_row - 1};
      const double value[2] = {1.0, -1.0};
      REQUIRE(be->addCols(2, cost, lo, up, 2, start, index, value) ==
              LpReturn::kOk);
      model.num_col += 2;
      for (int k = 0; k < 2; k++) {
        model.col_cost.push_back(cost[k]);
        model.col_lower.push_back(lo[k]);
        model.col_upper.push_back(up[k]);
      }
      model.a_index.push_back(0);
      model.a_value.push_back(1.0);
      model.a_index.push_back(model.num_row - 1);
      model.a_value.push_back(-1.0);
      model.a_start.push_back(LpIndex(model.a_index.size()) - 1);
      model.a_start.push_back(LpIndex(model.a_index.size()));
    }
    REQUIRE(be->numCols() == model.num_col);
    requireMatchesScratch(*be, kind, model);
    // Deletions, checked against a model rebuilt from the instance's
    // queries before the delete with the same rows/columns removed.
    auto dropRows = [](const LpModel& from, const std::vector<int>& keep) {
      LpModel to = from;
      std::vector<LpIndex> map(from.num_row, -1);
      to.row_lower.clear();
      to.row_upper.clear();
      for (LpIndex i = 0; i < from.num_row; i++)
        if (keep[i]) {
          map[i] = LpIndex(to.row_lower.size());
          to.row_lower.push_back(from.row_lower[i]);
          to.row_upper.push_back(from.row_upper[i]);
        }
      to.num_row = LpIndex(to.row_lower.size());
      to.a_start.assign(1, 0);
      to.a_index.clear();
      to.a_value.clear();
      for (LpIndex j = 0; j < from.num_col; j++) {
        for (LpIndex k = from.a_start[j]; k < from.a_start[j + 1]; k++)
          if (map[from.a_index[k]] >= 0) {
            to.a_index.push_back(map[from.a_index[k]]);
            to.a_value.push_back(from.a_value[k]);
          }
        to.a_start.push_back(LpIndex(to.a_index.size()));
      }
      return to;
    };
    auto dropCols = [](const LpModel& from, const std::vector<int>& keep) {
      LpModel to = from;
      to.col_cost.clear();
      to.col_lower.clear();
      to.col_upper.clear();
      to.a_start.assign(1, 0);
      to.a_index.clear();
      to.a_value.clear();
      for (LpIndex j = 0; j < from.num_col; j++) {
        if (!keep[j]) continue;
        to.col_cost.push_back(from.col_cost[j]);
        to.col_lower.push_back(from.col_lower[j]);
        to.col_upper.push_back(from.col_upper[j]);
        for (LpIndex k = from.a_start[j]; k < from.a_start[j + 1]; k++) {
          to.a_index.push_back(from.a_index[k]);
          to.a_value.push_back(from.a_value[k]);
        }
        to.a_start.push_back(LpIndex(to.a_index.size()));
      }
      to.num_col = LpIndex(to.col_cost.size());
      return to;
    };
    {
      std::vector<int> keep(model.num_row, 1);
      keep[1] = keep[2] = 0;
      REQUIRE(be->deleteRowsRange(1, 2) == LpReturn::kOk);
      model = dropRows(model, keep);
      requireMatchesScratch(*be, kind, model);
    }
    {
      std::vector<LpIndex> mask(model.num_row, 0);
      mask[0] = mask[model.num_row - 2] = 1;
      std::vector<int> keep(model.num_row, 1);
      keep[0] = keep[model.num_row - 2] = 0;
      REQUIRE(be->deleteRowsMask(mask.data()) == LpReturn::kOk);
      LpIndex next = 0;
      for (LpIndex i = 0; i < model.num_row; i++)
        REQUIRE(mask[i] == (keep[i] ? next++ : -1));
      model = dropRows(model, keep);
      requireMatchesScratch(*be, kind, model);
    }
    {
      std::vector<int> keep(model.num_col, 1);
      keep[0] = 0;
      REQUIRE(be->deleteColsRange(0, 0) == LpReturn::kOk);
      model = dropCols(model, keep);
      requireMatchesScratch(*be, kind, model);
    }
    {
      std::vector<LpIndex> mask(model.num_col, 0);
      mask[1] = mask[model.num_col - 1] = 1;
      std::vector<int> keep(model.num_col, 1);
      keep[1] = keep[model.num_col - 1] = 0;
      REQUIRE(be->deleteColsMask(mask.data()) == LpReturn::kOk);
      LpIndex next = 0;
      for (LpIndex j = 0; j < model.num_col; j++)
        REQUIRE(mask[j] == (keep[j] ? next++ : -1));
      model = dropCols(model, keep);
      requireMatchesScratch(*be, kind, model);
    }
  }
}

// (w^T A) x <= sum_i w_i (w_i > 0 ? upper_i : lower_i) has no solution in
// the column box.
void requireFarkasProof(const LpModel& model, const LpSparseVector& w) {
  REQUIRE(w.dim == model.num_row);
  REQUIRE(w.count > 0);
  std::vector<char> listed(model.num_row, 0);
  double rhs = 0.0;
  for (LpIndex k = 0; k < w.count; k++) {
    const LpIndex i = w.index[k];
    listed[i] = 1;
    const double wi = w.array[i];
    if (wi == 0.0) continue;
    const double side = wi > 0 ? model.row_upper[i] : model.row_lower[i];
    REQUIRE(std::fabs(side) < kLpInf);
    rhs += wi * side;
  }
  for (LpIndex i = 0; i < model.num_row; i++)
    if (!listed[i]) REQUIRE(w.array[i] == 0.0);
  double min_lhs = 0.0;
  for (LpIndex j = 0; j < model.num_col; j++) {
    double agg = 0.0;
    for (LpIndex k = model.a_start[j]; k < model.a_start[j + 1]; k++)
      agg += w.array[model.a_index[k]] * model.a_value[k];
    if (std::fabs(agg) < 1e-12) continue;
    const double bound = agg > 0 ? model.col_lower[j] : model.col_upper[j];
    REQUIRE(std::fabs(bound) < kLpInf);
    min_lhs += agg * bound;
  }
  REQUIRE(min_lhs > rhs + 1e-9);
}

TEST_CASE("LpIfaceConformanceFarkas", "[lp_iface]") {
  // Each case: a feasible LP solved warm, then one row edit that makes it
  // infeasible, re-solved warm by dual simplex without presolve.
  struct Case {
    std::string name;
    HighsLp lp;
    LpIndex row;
    double lower, upper;
  };
  std::vector<Case> cases;
  {
    // x + y >= 3 against x + y <= 10 -> <= 1 ('G' / 'L').
    HighsLp lp = ifaceInfeasibleLp();
    lp.row_upper_[1] = 10.0;
    cases.push_back({"G-L", lp, 1, -kHighsInf, 1.0});
  }
  {
    // A ranged row's upper end against a '>=' row.
    HighsLp lp = ifaceInfeasibleLp();
    lp.row_lower_ = {0.0, 0.0};
    lp.row_upper_ = {2.0, kHighsInf};  // r0: 0 <= x + y <= 2 (ranged)
    cases.push_back({"R-G", lp, 1, 6.0, kHighsInf});
  }
  {
    // A ranged row's lower end against an equality.
    HighsLp lp = ifaceInfeasibleLp();
    lp.row_lower_ = {5.0, 0.0};
    lp.row_upper_ = {9.0, 7.0};  // r0: 5 <= x + y <= 9, r1 ranged
    cases.push_back({"R-E", lp, 1, 2.0, 2.0});
  }
  {
    // Ranged rows over the ranged fixture: r1 (z + w) forced above the box.
    cases.push_back({"ranged", ifaceRangedLp(), 1, 7.0, 9.0});
  }
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    for (const Case& c : cases) {
      INFO("case " << c.name);
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      REQUIRE(be->hasCapability(kLpCapabilityFarkasRay));
      REQUIRE(be->loadModel(toModel(c.lp)) == LpReturn::kOk);
      LpSolveRequest request;
      request.presolve = LpToggle::kOff;
      request.method = LpMethod::kDualSimplex;
      LpSolveResult result;
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(be->changeRowBounds(1, &c.row, &c.lower, &c.upper) ==
              LpReturn::kOk);
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kInfeasible);
      bool has_ray = false;
      LpSparseVector w;
      REQUIRE(be->getFarkasRay(has_ray, w) == LpReturn::kOk);
      REQUIRE(has_ray);
      LpModel model;
      REQUIRE(be->getModel(model) == LpReturn::kOk);
      requireFarkasProof(model, w);
    }
    // Cold with presolve: a ray may be absent, never a wrong one.
    std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
    REQUIRE(be->loadModel(toModel(ifaceInfeasibleLp())) == LpReturn::kOk);
    LpSolveRequest request;
    request.presolve = LpToggle::kOn;
    LpSolveResult result;
    REQUIRE(be->solve(request, result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kInfeasible);
    bool has_ray = true;
    LpSparseVector w;
    REQUIRE(be->getFarkasRay(has_ray, w) == LpReturn::kOk);
    REQUIRE(w.dim == be->numRows());
    if (has_ray) {
      LpModel model;
      REQUIRE(be->getModel(model) == LpReturn::kOk);
      requireFarkasProof(model, w);
    } else {
      REQUIRE(w.count == 0);
    }
  }
}

// The sparse vector lists exactly its nonzeros, each once.
void requireSparseConsistent(const LpSparseVector& v, LpIndex dim) {
  REQUIRE(v.dim == dim);
  REQUIRE(LpIndex(v.array.size()) == dim);
  std::vector<char> listed(dim, 0);
  for (LpIndex k = 0; k < v.count; k++) {
    REQUIRE(v.index[k] >= 0);
    REQUIRE(v.index[k] < dim);
    REQUIRE(!listed[v.index[k]]);
    listed[v.index[k]] = 1;
  }
  for (LpIndex i = 0; i < dim; i++)
    if (!listed[i]) REQUIRE(v.array[i] == 0.0);
}

// When the backend holds a factorization it describes the current basis and
// matrix: the header lists the basic variables and B^{-1} B = I with B's
// columns from the current [A I].  Returns whether it held one.
bool requireFactorizationCurrent(LpSolverInterface& be) {
  if (!be.hasFactorization()) return false;
  const LpIndex n = be.numCols(), m = be.numRows();
  const LpIndex* header = be.basicHeader();
  REQUIRE(header != nullptr);
  const std::vector<LpIndex> head(header, header + m);
  REQUIRE(be.basisValid());
  for (LpIndex p = 0; p < m; p++) {
    if (head[p] < n)
      REQUIRE(be.colBasisStatus(head[p]) == LpBasisStatus::kBasic);
    else
      REQUIRE(be.rowBasisStatus(head[p] - n) == LpBasisStatus::kBasic);
  }
  LpModel model;
  REQUIRE(be.getModel(model) == LpReturn::kOk);
  LpSparseVector binv;
  for (LpIndex p = 0; p < m; p++) {
    REQUIRE(be.basisInverseRow(p, binv) == LpReturn::kOk);
    for (LpIndex q = 0; q < m; q++) {
      double dot = 0.0;
      const LpIndex var = head[q];
      if (var < n) {
        for (LpIndex k = model.a_start[var]; k < model.a_start[var + 1]; k++)
          dot += binv.array[model.a_index[k]] * model.a_value[k];
      } else {
        dot = binv.array[var - n];
      }
      INFO("p " << p << " q " << q << " variable " << var);
      REQUIRE(std::fabs(dot - (p == q ? 1.0 : 0.0)) < 1e-9);
    }
  }
  return true;
}

TEST_CASE("LpIfaceConformanceTableau", "[lp_iface]") {
  struct Fixture {
    std::string name;
    HighsLp lp;
  };
  const Fixture fixtures[] = {{"ranged", ifaceRangedLp()},
                              {"ranged-max", ifaceRangedMaxLp()},
                              {"rowkinds", ifaceRowKindsLp()},
                              {"avgas", ifaceAvgasLp()},
                              {"adlittle", ifaceAdlittle()}};
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    for (const Fixture& f : fixtures) {
      INFO("fixture " << f.name);
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      REQUIRE(be->hasCapability(kLpCapabilityTableau));
      REQUIRE(be->loadModel(toModel(f.lp)) == LpReturn::kOk);
      REQUIRE(!be->hasFactorization());
      REQUIRE(be->basicHeader() == nullptr);
      LpSolveRequest request;
      request.method = LpMethod::kDualSimplex;
      request.presolve = LpToggle::kOff;
      LpSolveResult result;
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(be->hasFactorization());
      const LpIndex n = be->numCols(), m = be->numRows();
      const LpIndex* header = be->basicHeader();
      REQUIRE(header != nullptr);
      const std::vector<LpIndex> head(header, header + m);
      LpModel model;
      REQUIRE(be->getModel(model) == LpReturn::kOk);
      // The header lists the basic variables, each once.
      std::vector<LpIndex> position(n + m, -1);
      for (LpIndex p = 0; p < m; p++) {
        REQUIRE(head[p] >= 0);
        REQUIRE(head[p] < n + m);
        REQUIRE(position[head[p]] == -1);
        position[head[p]] = p;
        if (head[p] < n)
          REQUIRE(be->colBasisStatus(head[p]) == LpBasisStatus::kBasic);
        else
          REQUIRE(be->rowBasisStatus(head[p] - n) == LpBasisStatus::kBasic);
      }
      if (f.name == "ranged" || f.name == "ranged-max") {
        // Basic logicals of a '>=' row (r2), a free row (r3) and a ranged
        // row (r4): the logical's sign in B is exercised for each kind.
        REQUIRE(position[n + 2] >= 0);
        REQUIRE(position[n + 3] >= 0);
        REQUIRE(position[n + 4] >= 0);
      }
      LpSparseVector binv, row, column;
      std::vector<double> dense_binv(m), dense_row(n);
      std::vector<std::vector<double>> tableau(m);
      for (LpIndex p = 0; p < m; p++) {
        INFO("position " << p << " basic variable " << head[p]);
        REQUIRE(be->basisInverseRow(p, binv) == LpReturn::kOk);
        requireSparseConsistent(binv, m);
        REQUIRE(be->basisInverseRowDense(p, dense_binv.data()) ==
                LpReturn::kOk);
        for (LpIndex i = 0; i < m; i++)
          REQUIRE(std::fabs(dense_binv[i] - binv.array[i]) <=
                  1e-12 * (1 + std::fabs(binv.array[i])));
        // B^{-1} B = I with B's columns from [A I]: the logical of row i
        // is +e_i.
        for (LpIndex q = 0; q < m; q++) {
          double dot = 0.0;
          const LpIndex var = head[q];
          if (var < n) {
            for (LpIndex k = model.a_start[var]; k < model.a_start[var + 1];
                 k++)
              dot += binv.array[model.a_index[k]] * model.a_value[k];
          } else {
            dot = binv.array[var - n];
          }
          INFO("q " << q << " variable " << var);
          REQUIRE(std::fabs(dot - (p == q ? 1.0 : 0.0)) < 1e-9);
        }
        // The structural tableau row is B^{-1}_p A.
        for (int pass = 0; pass < 2; pass++) {
          REQUIRE(be->tableauRow(p, row, pass ? &binv : nullptr) ==
                  LpReturn::kOk);
          requireSparseConsistent(row, n);
          for (LpIndex j = 0; j < n; j++) {
            double expect = 0.0;
            for (LpIndex k = model.a_start[j]; k < model.a_start[j + 1]; k++)
              expect += binv.array[model.a_index[k]] * model.a_value[k];
            REQUIRE(std::fabs(row.array[j] - expect) <=
                    1e-9 * (1 + std::fabs(expect)));
          }
        }
        REQUIRE(be->tableauRowDense(p, dense_row.data()) == LpReturn::kOk);
        for (LpIndex j = 0; j < n; j++)
          REQUIRE(std::fabs(dense_row[j] - row.array[j]) <=
                  1e-12 * (1 + std::fabs(row.array[j])));
        tableau[p] = row.array;
      }
      // Tableau columns: the unit vector at a basic structural's position;
      // the column of the tableau rows for every structural.
      for (LpIndex j = 0; j < n; j++) {
        INFO("column " << j);
        REQUIRE(be->tableauColumn(j, column) == LpReturn::kOk);
        requireSparseConsistent(column, m);
        for (LpIndex p = 0; p < m; p++) {
          if (position[j] >= 0)
            REQUIRE(std::fabs(column.array[p] -
                              (p == position[j] ? 1.0 : 0.0)) < 1e-9);
          REQUIRE(std::fabs(column.array[p] - tableau[p][j]) <=
                  1e-9 * (1 + std::fabs(tableau[p][j])));
        }
      }
      if (be->hasCapability(kLpCapabilityDualEdgeWeights)) {
        const double* weights = be->dualEdgeWeights();
        REQUIRE(weights != nullptr);
        for (LpIndex p = 0; p < m; p++) REQUIRE(weights[p] > 0.0);
      }
      // Out-of-range positions are refused.
      REQUIRE(be->basisInverseRow(m, binv) == LpReturn::kError);
      REQUIRE(be->tableauColumn(n, column) == LpReturn::kError);
      if (f.name != "ranged") continue;
      // After edits the factorization may be gone; if it is still there,
      // it describes the current basis and matrix (CPLEX keeps it across
      // column bound, cost and nonbasic-coefficient edits, HiGHS across
      // bound and cost edits).  r2 (a '>=' row with a basic logical) then
      // changes kind twice.
      INFO("after edits");
      requireFactorizationCurrent(*be);
      const LpIndex c1 = 1;
      const double c1lo = 0.0, c1up = 2.5, cost = -1.5;
      REQUIRE(be->changeColBounds(1, &c1, &c1lo, &c1up) == LpReturn::kOk);
      requireFactorizationCurrent(*be);
      REQUIRE(be->changeColCosts(1, &c1, &cost) == LpReturn::kOk);
      requireFactorizationCurrent(*be);
      // A coefficient of a nonbasic column (w, index 3, at its bound).
      REQUIRE(be->colBasisStatus(3) != LpBasisStatus::kBasic);
      REQUIRE(be->changeCoefficient(1, 3, 2.0) == LpReturn::kOk);
      requireFactorizationCurrent(*be);
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      requireFactorizationCurrent(*be);
      const LpIndex r2 = 2;
      const double ranged_lo = -1.0, ranged_up = 50.0;
      REQUIRE(be->changeRowBounds(1, &r2, &ranged_lo, &ranged_up) ==
              LpReturn::kOk);
      requireFactorizationCurrent(*be);
      const double less_lo = -kLpInf, less_up = 50.0;
      REQUIRE(be->changeRowBounds(1, &r2, &less_lo, &less_up) ==
              LpReturn::kOk);
      requireFactorizationCurrent(*be);
      // A re-solve always gives one again.
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(requireFactorizationCurrent(*be));
    }
  }
}

// Work limits, interrupts, iteration and time limits, and the cutoff.
TEST_CASE("LpIfaceConformanceLimits", "[lp_iface]") {
  const LpModel big = toModel(ifaceMpsLp("25fv47"));
  const LpModel small = toModel(ifaceAdlittle());
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    LpSolveRequest cold;
    cold.start = LpStart::kCold;
    cold.presolve = LpToggle::kOff;
    cold.method = LpMethod::kDualSimplex;
    // Work: the full cold solve's work W, then W/4 as a relative limit and
    // as an absolute deadline.
    {
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      if (be->honoursWorkLimit(LpMethod::kDualSimplex)) {
        // The pristine public-API proxy counts deterministic admissions and
        // iterations, but deliberately does not claim to count presolve.
        REQUIRE(be->countsAllWork(LpMethod::kDualSimplex) ==
                (kind != LpBackendKind::kHiGHSUpstream));
        REQUIRE(be->loadModel(big) == LpReturn::kOk);
        LpSolveResult full;
        REQUIRE(be->solve(cold, full) == LpReturn::kOk);
        REQUIRE(full.status == LpStatus::kOptimal);
        REQUIRE(full.work > 0.0);
        const double quarter = full.work / 4;
        for (int absolute = 0; absolute < 2; absolute++) {
          INFO("absolute " << absolute);
          LpSolveRequest request = cold;
          const double before = be->effort();
          if (absolute)
            request.work_deadline = before + quarter;
          else
            request.work_limit = quarter;
          LpSolveResult result;
          // A stop short of a verdict is a kWarning call outcome.
          REQUIRE(be->solve(request, result) == LpReturn::kWarning);
          REQUIRE(result.status == LpStatus::kWorkLimit);
          REQUIRE(result.work >= quarter * 0.99);
          REQUIRE(result.work < full.work);
          REQUIRE(be->effort() - before == result.work);
        }
        // The limit is per solve: the next unlimited solve finishes.
        LpSolveResult result;
        REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
        REQUIRE(result.status == LpStatus::kOptimal);
        // Where barrier counts all its work, a work limit bounds it too.
        if (be->hasCapability(kLpCapabilityBarrier) &&
            be->countsAllWork(LpMethod::kBarrier)) {
          REQUIRE(be->honoursWorkLimit(LpMethod::kBarrier));
          LpSolveRequest bar;
          bar.start = LpStart::kCold;
          bar.method = LpMethod::kBarrier;
          LpSolveResult bar_full;
          REQUIRE(be->solve(bar, bar_full) == LpReturn::kOk);
          REQUIRE(bar_full.status == LpStatus::kOptimal);
          REQUIRE(bar_full.ipm_iterations > 0);
          bar.work_limit = bar_full.work / 3;
          REQUIRE(be->solve(bar, result) != LpReturn::kError);
          REQUIRE(result.status == LpStatus::kWorkLimit);
          REQUIRE(result.work >= bar.work_limit * 0.99);
        }
      } else {
        REQUIRE(be->loadModel(big) == LpReturn::kOk);
        LpSolveRequest finite = cold;
        finite.work_limit = 1;
        LpSolveResult refused;
        REQUIRE(be->solve(finite, refused) == LpReturn::kError);
        REQUIRE(refused.native_status == -1);
        REQUIRE(be->effort() == 0);
      }
    }
    // Interrupt: a preset flag, alone and with an exhausted work limit.
    for (int with_work = 0; with_work < 2; with_work++) {
      INFO("preset flag, with_work " << with_work);
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      REQUIRE(be->honoursInterrupt(LpMethod::kDualSimplex));
      REQUIRE(be->loadModel(small) == LpReturn::kOk);
      std::atomic<bool> flag(true);
      LpSolveRequest request = cold;
      request.interrupt = &flag;
      if (with_work) request.work_limit = 0.0;
      LpSolveResult result;
      if (with_work && !be->honoursWorkLimit(request.method)) {
        REQUIRE(be->solve(request, result) == LpReturn::kError);
        REQUIRE(result.native_status == -1);
        continue;
      }
      REQUIRE(be->solve(request, result) == LpReturn::kWarning);
      REQUIRE(result.status == LpStatus::kInterrupted);
      // The flag is not kept: the next solve finishes.
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
    }
    // Interrupt raised during the solve (latency is coarse: the solve must
    // not run to its end long after the flag is up).
    {
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(toModel(ifaceMpsLp("greenbea"))) == LpReturn::kOk);
      std::atomic<bool> flag(false);
      LpSolveRequest request = cold;
      request.interrupt = &flag;
      std::chrono::steady_clock::time_point raised;
      std::thread raiser([&flag, &raised] {
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
        raised = std::chrono::steady_clock::now();
        flag.store(true);
      });
      LpSolveResult result;
      be->solve(request, result);
      const std::chrono::steady_clock::time_point done =
          std::chrono::steady_clock::now();
      raiser.join();
      if (result.status != LpStatus::kInterrupted) {
        // Only acceptable if the solve was over before the flag went up.
        REQUIRE(result.status == LpStatus::kOptimal);
        REQUIRE(done <= raised);
      } else {
        REQUIRE(std::chrono::duration<double>(done - raised).count() < 0.5);
      }
    }
    // Iteration and time limits, each restored after its solve.
    {
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(small) == LpReturn::kOk);
      LpSolveRequest request = cold;
      request.iteration_limit = 1;
      LpSolveResult result;
      REQUIRE(be->solve(request, result) == LpReturn::kWarning);
      REQUIRE(result.status == LpStatus::kIterationLimit);
      REQUIRE(result.simplex_iterations <= 1);
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      request = cold;
      request.time_limit = 0.0;
      REQUIRE(be->solve(request, result) == LpReturn::kWarning);
      REQUIRE(result.status == LpStatus::kTimeLimit);
      request.time_limit = -1.0;
      REQUIRE(be->solve(request, result) != LpReturn::kError);
      REQUIRE(result.status == LpStatus::kTimeLimit);
      REQUIRE(be->solve(cold, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      // The cutoff (advisory) stops a cold dual simplex solve without
      // presolve once its bound passes a value below the optimum.
      const double optimum = result.objective;
      request = cold;
      request.objective_cutoff = optimum - 0.5 * std::fabs(optimum);
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kObjectiveCutoff);
      REQUIRE(be->solve(cold, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      // A finite cutoff on a maximisation model is refused before any work.
      REQUIRE(be->changeObjectiveSense(LpSense::kMaximize) == LpReturn::kOk);
      const double effort = be->effort();
      request = cold;
      request.objective_cutoff = 0.0;
      REQUIRE(be->solve(request, result) == LpReturn::kError);
      REQUIRE(result.status == LpStatus::kError);
      REQUIRE(result.native_status == -1);
      REQUIRE(be->effort() == effort);
    }
  }
}

// Alternative methods reach the same optimum.
TEST_CASE("LpIfaceConformanceMethods", "[lp_iface]") {
  const HighsLp lp = ifaceAdlittle();
  const double reference = referenceObjective(lp);
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
    REQUIRE(be->loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveRequest request;
    request.start = LpStart::kCold;
    LpSolveResult result;
    if (be->hasCapability(kLpCapabilityPrimalSimplex)) {
      request.method = LpMethod::kPrimalSimplex;
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(closeRel(result.objective, reference, 1e-7));
      requireOptimalSolution(*be, 1e-6);
    }
    if (be->hasCapability(kLpCapabilityBarrier)) {
      request.method = LpMethod::kBarrier;
      const LpToggle crossovers[] = {LpToggle::kDefault, LpToggle::kOn,
                                     LpToggle::kOff};
      for (LpToggle crossover : crossovers) {
        INFO("crossover " << int(crossover));
        if (crossover != LpToggle::kDefault &&
            !be->hasCapability(kLpCapabilityCrossover))
          continue;
        request.crossover = crossover;
        REQUIRE(be->solve(request, result) == LpReturn::kOk);
        REQUIRE(result.ipm_iterations > 0);
        REQUIRE((result.status == LpStatus::kOptimal ||
                 result.status == LpStatus::kUnknown));
        REQUIRE(closeRel(result.objective, reference, 1e-6));
        if (crossover == LpToggle::kOn) {
          REQUIRE(result.status == LpStatus::kOptimal);
          REQUIRE(result.basis_valid);
        }
      }
    }
    // A method the backend lacks is refused before any work.
    if (!be->hasCapability(kLpCapabilityFirstOrder)) {
      request = LpSolveRequest();
      request.method = LpMethod::kFirstOrder;
      const double effort = be->effort();
      REQUIRE(be->solve(request, result) == LpReturn::kError);
      REQUIRE(result.native_status == -1);
      REQUIRE(be->effort() == effort);
    }
  }
}

TEST_CASE("LpIfaceConformanceClone", "[lp_iface]") {
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
    LpSettings settings;
    settings.presolve = LpToggle::kOff;
    settings.dual_feasibility_tolerance = 1e-8;
    REQUIRE(be->configure(settings) == LpReturn::kOk);
    REQUIRE(be->loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    if (be->honoursWorkLimit(LpMethod::kDualSimplex))
      REQUIRE(be->effort() > 0.0);
    else
      REQUIRE(be->effort() == 0.0);
    std::unique_ptr<LpSolverInterface> copy = be->clone();
    REQUIRE(copy != nullptr);
    REQUIRE(copy->kind() == be->kind());
    REQUIRE(copy->standardSolver()->kind() == kind);
    REQUIRE(copy->effort() == 0.0);
    REQUIRE(copy->dualFeasibilityTolerance() == 1e-8);
    LpModel a, b;
    REQUIRE(be->getModel(a) == LpReturn::kOk);
    REQUIRE(copy->getModel(b) == LpReturn::kOk);
    requireHoldsModel(*copy, a);
    requireViewsMatchQueries(*copy);
    // Same basis: the clone's warm solve takes no iteration.
    REQUIRE(copy->basisValid());
    LpSolveResult copy_result;
    REQUIRE(copy->solve(LpSolveRequest(), copy_result) == LpReturn::kOk);
    REQUIRE(copy_result.status == LpStatus::kOptimal);
    REQUIRE(copy_result.simplex_iterations == 0);
    REQUIRE(closeRel(copy_result.objective, result.objective, 1e-9));
    // Independent: an edit on the clone leaves the original alone.
    const LpIndex j = 0;
    const double lo = 0.0, up = 0.0;
    REQUIRE(copy->changeColBounds(1, &j, &lo, &up) == LpReturn::kOk);
    REQUIRE(be->colUpperData()[0] == a.col_upper[0]);
    REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.simplex_iterations == 0);
    // The clone may be destroyed first, or outlive the original.
    std::unique_ptr<LpSolverInterface> second = copy->clone();
    copy.reset();
    be.reset();
    REQUIRE(second->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
  }
}

// The thread policy applies at solve time, on any thread.
TEST_CASE("LpIfaceConformanceThreads", "[lp_iface]") {
  const LpModel model = toModel(ifaceAdlittle());
  const double reference = referenceObjective(ifaceAdlittle());
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    for (int fixed = 0; fixed < 2; fixed++) {
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      LpSettings settings;
      settings.threads = fixed ? LpThreads::kFixed : LpThreads::kSerial;
      settings.num_threads = 1;
      REQUIRE(be->configure(settings) == LpReturn::kOk);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      LpSolveResult result;
      std::thread worker([&be, &result] {
        be->solve(LpSolveRequest(), result);
      });
      worker.join();
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(closeRel(result.objective, reference, 1e-7));
    }
  }
}

// An LP without columns: optimal iff every row admits 0.
TEST_CASE("LpIfaceConformanceEmptyModel", "[lp_iface]") {
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    for (int infeasible = 0; infeasible < 2; infeasible++) {
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      LpModel model;
      model.num_row = 2;
      model.row_lower = {-1.0, infeasible ? 1.0 : 0.0};
      model.row_upper = {1.0, kLpInf};
      model.a_start = {0};
      model.offset = 2.5;
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status ==
              (infeasible ? LpStatus::kInfeasible : LpStatus::kOptimal));
      // Its objective is the offset.
      if (!infeasible) {
        REQUIRE(result.objective == 2.5);
        REQUIRE(be->objectiveValue() == 2.5);
      }
    }
    // Nothing at all.
    std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
    LpModel nothing;
    nothing.a_start = {0};
    REQUIRE(be->loadModel(nothing) == LpReturn::kOk);
    REQUIRE(be->numCols() == 0);
    REQUIRE(be->numRows() == 0);
    requireViewsMatchQueries(*be);
  }
}

// Crossed bounds: accepted by every edit and load, reported as given; a
// crossing of at least the primal feasibility tolerance makes the next
// solve kInfeasible with no ray, no iterations and 0 work; uncrossing
// restores the LP.  A crossing far below the tolerance still solves.
TEST_CASE("LpIfaceConformanceCrossedBounds", "[lp_iface]") {
  const LpModel base = toModel(ifaceRangedLp());
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    auto requireCrossedVerdict = [](LpSolverInterface& be) {
      const double effort = be.effort();
      LpSolveResult result;
      REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kInfeasible);
      REQUIRE(result.simplex_iterations == 0);
      REQUIRE(result.ipm_iterations == 0);
      REQUIRE(result.work ==
              (be.kind() == LpBackendKind::kHiGHSUpstream ? 1e5 : 0.0));
      REQUIRE(be.effort() == effort + result.work);
      bool has_ray = true;
      LpSparseVector w;
      REQUIRE(be.getFarkasRay(has_ray, w) == LpReturn::kOk);
      REQUIRE(!has_ray);
    };
    std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
    REQUIRE(be->loadModel(base) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    const double optimum = result.objective;
    // Rows, in one batch with an ordinary edit: both land.
    const LpIndex rows[2] = {1, 4};
    const double lo[2] = {5.0, -9.0}, up[2] = {4.0, 9.0};
    REQUIRE(be->changeRowBounds(2, rows, lo, up) != LpReturn::kError);
    REQUIRE(be->rowLowerData()[1] == 5.0);
    REQUIRE(be->rowUpperData()[1] == 4.0);
    REQUIRE(be->rowLowerData()[4] == -9.0);
    requireViewsMatchQueries(*be);
    requireCrossedVerdict(*be);
    // The verdict holds while the row stays crossed (another edit).
    const LpIndex c0 = 0;
    const double clo = 0.0, cup = 2.5;
    REQUIRE(be->changeColBounds(1, &c0, &clo, &cup) == LpReturn::kOk);
    requireCrossedVerdict(*be);
    // Uncrossed: the LP solves again as from scratch.
    const double rlo = 2.0, rup = 6.0;
    REQUIRE(be->changeRowBounds(1, &rows[0], &rlo, &rup) == LpReturn::kOk);
    LpModel model = base;
    model.row_lower[4] = -9.0;
    model.row_upper[4] = 9.0;
    model.col_upper[0] = 2.5;
    requireMatchesScratch(*be, kind, model);
    // Columns.
    const LpIndex c1 = 1;
    const double xlo = 2.0, xup = 1.0;
    REQUIRE(be->changeColBounds(1, &c1, &xlo, &xup) != LpReturn::kError);
    REQUIRE(be->colLowerData()[1] == 2.0);
    REQUIRE(be->colUpperData()[1] == 1.0);
    requireCrossedVerdict(*be);
    const double ylo = 0.0, yup = 3.0;
    REQUIRE(be->changeColBounds(1, &c1, &ylo, &yup) == LpReturn::kOk);
    requireMatchesScratch(*be, kind, model);
    // Loads and added rows/columns may carry crossed bounds too.
    LpModel crossed = base;
    crossed.col_lower[2] = 3.0;
    crossed.col_upper[2] = 0.0;
    std::unique_ptr<LpSolverInterface> fresh = conformanceSolver(kind);
    REQUIRE(fresh->loadModel(crossed) != LpReturn::kError);
    REQUIRE(fresh->colLowerData()[2] == 3.0);
    requireCrossedVerdict(*fresh);
    std::unique_ptr<LpSolverInterface> grown = conformanceSolver(kind);
    REQUIRE(grown->loadModel(base) == LpReturn::kOk);
    const LpIndex start = 0, index = 0;
    const double value = 1.0, alo = 1.0, aup = -1.0;
    REQUIRE(grown->addRows(1, &alo, &aup, 1, &start, &index, &value) !=
            LpReturn::kError);
    requireCrossedVerdict(*grown);
    // A crossing far below the tolerance is solved.
    std::unique_ptr<LpSolverInterface> tiny = conformanceSolver(kind);
    REQUIRE(tiny->loadModel(base) == LpReturn::kOk);
    const LpIndex r0 = 0;
    const double tlo = 4.0 + 1e-10, tup = 4.0;
    REQUIRE(tiny->changeRowBounds(1, &r0, &tlo, &tup) != LpReturn::kError);
    REQUIRE(tiny->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(closeRel(result.objective, optimum, 1e-8));
    // Both backends snap it (to the integer end, 4) and show that, so a
    // later, tighter tolerance finds nothing crossed.
    REQUIRE(tiny->rowLowerData()[0] == 4.0);
    REQUIRE(tiny->rowUpperData()[0] == 4.0);
    LpSettings tight;
    tight.primal_feasibility_tolerance = 1e-9;
    REQUIRE(tiny->configure(tight) == LpReturn::kOk);
    REQUIRE(tiny->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
  }
}

// A lower bound of +inf or an upper bound of -inf is invalid: loads, bound
// edits and adds refuse it with kError and the model stays as it was.
TEST_CASE("LpIfaceConformanceInvalidBounds", "[lp_iface]") {
  const LpModel model = toModel(ifaceRangedLp());
  const double pairs[4][2] = {
      {kLpInf, kLpInf}, {kLpInf, -kLpInf}, {1e25, 5.0}, {5.0, -1e20}};
  REQUIRE(lpBoundsValid(-kLpInf, kLpInf));
  REQUIRE(lpBoundsValid(5.0, 4.0));  // crossed but finite: valid input
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    for (const auto& p : pairs) {
      INFO("bounds [" << p[0] << ", " << p[1] << "]");
      REQUIRE(!lpBoundsValid(p[0], p[1]));
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      for (int what = 0; what < 2; what++) {
        LpModel bad = model;
        (what ? bad.row_lower[1] : bad.col_lower[1]) = p[0];
        (what ? bad.row_upper[1] : bad.col_upper[1]) = p[1];
        REQUIRE(be->loadModel(bad) == LpReturn::kError);
        requireHoldsModel(*be, model);
      }
      const LpIndex one = 1;
      std::vector<double> lo(2, p[0]), up(2, p[1]);
      REQUIRE(be->changeColBounds(1, &one, &lo[0], &up[0]) ==
              LpReturn::kError);
      REQUIRE(be->changeRowBounds(1, &one, &lo[0], &up[0]) ==
              LpReturn::kError);
      REQUIRE(be->changeColBoundsRange(1, 2, lo.data(), up.data()) ==
              LpReturn::kError);
      REQUIRE(be->changeRowBoundsRange(1, 2, lo.data(), up.data()) ==
              LpReturn::kError);
      const LpIndex start = 0, index = 0;
      const double value = 1.0, cost = 0.0;
      REQUIRE(be->addRows(1, &lo[0], &up[0], 1, &start, &index, &value) ==
              LpReturn::kError);
      REQUIRE(be->addCols(1, &cost, &lo[0], &up[0], 1, &start, &index,
                          &value) == LpReturn::kError);
      requireHoldsModel(*be, model);
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(closeRel(result.objective, -5.0, 1e-9));
    }
  }
}

// Out-of-range indices (and a column or row listing an index twice, or a
// coefficient that is not finite or reaches kLpLargeMatrixValue) are
// refused by every indexed call with kError and nothing changed.
TEST_CASE("LpIfaceConformanceIndexRange", "[lp_iface]") {
  const LpModel model = toModel(ifaceRangedLp());
  const LpIndex n = model.num_col, m = model.num_row;
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
    REQUIRE(be->loadModel(model) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
    const double one = 1.0, zero = 0.0;
    const std::vector<double> ones(n + m + 2, 1.0), zeros(n + m + 2, 0.0);
    const LpIndex bad_cols[2] = {-1, n};
    const LpIndex bad_rows[2] = {-1, m};
    for (int k = 0; k < 2; k++) {
      INFO("index " << bad_cols[k] << " / " << bad_rows[k]);
      REQUIRE(be->changeColCosts(1, &bad_cols[k], &one) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->changeColBounds(1, &bad_cols[k], &zero, &one) ==
              LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->changeRowBounds(1, &bad_rows[k], &zero, &one) ==
              LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->changeCoefficient(0, bad_cols[k], 1.0) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->changeCoefficient(bad_rows[k], 0, 1.0) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      // A new row naming a column that does not exist; a new column naming
      // a row that does not exist.
      const LpIndex start = 0;
      REQUIRE(be->addRows(1, &zero, &one, 1, &start, &bad_cols[k], &one) ==
              LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->addCols(1, &one, &zero, &one, 1, &start, &bad_rows[k],
                          &one) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      std::vector<LpIndex> index;
      std::vector<double> value;
      REQUIRE(be->getColumn(bad_cols[k], index, value) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->getRow(bad_rows[k], index, value) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      LpSparseVector v;
      REQUIRE(be->basisInverseRow(bad_rows[k], v) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->tableauRow(bad_rows[k], v) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->tableauColumn(bad_cols[k], v) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    }
    // An index twice in one set-form edit ("no duplicates").
    {
      const LpIndex twice[2] = {1, 1};
      const double a[2] = {0.25, 0.5}, b[2] = {0.75, 1.0};
      REQUIRE(be->changeColCosts(2, twice, a) == LpReturn::kError);
      REQUIRE(be->changeColBounds(2, twice, a, b) == LpReturn::kError);
      REQUIRE(be->changeRowBounds(2, twice, a, b) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    }
    // Ranges reaching past the end.
    REQUIRE(be->changeColCostsRange(0, n, ones.data()) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    REQUIRE(be->changeColBoundsRange(0, n, zeros.data(), ones.data()) ==
            LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    REQUIRE(be->changeRowBoundsRange(0, m, zeros.data(), ones.data()) ==
            LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    REQUIRE(be->deleteRowsRange(0, m) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    REQUIRE(be->deleteColsRange(0, n) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    // An index listed twice in one new row or column.
    {
      const LpIndex start = 0, twice[2] = {0, 0};
      const double values[2] = {1.0, 2.0};
      REQUIRE(be->addRows(1, &zero, &one, 2, &start, twice, values) ==
              LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->addCols(1, &one, &zero, &one, 2, &start, twice, values) ==
              LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    }
    // Values that are not finite or reach kLpLargeMatrixValue.
    {
      const LpIndex start = 0, index = 0;
      const double values[3] = {kLpLargeMatrixValue, -2e15, std::nan("")};
      for (double v : values) {
        INFO("value " << v);
        REQUIRE(be->addRows(1, &zero, &one, 1, &start, &index, &v) ==
                LpReturn::kError);
        REQUIRE((be->numCols() == n && be->numRows() == m));
        REQUIRE(be->addCols(1, &one, &zero, &one, 1, &start, &index, &v) ==
                LpReturn::kError);
        REQUIRE((be->numCols() == n && be->numRows() == m));
      }
      // Just below the threshold is accepted (then removed again).
      const double fine = 0.5 * kLpLargeMatrixValue;
      REQUIRE(be->addCols(1, &one, &zero, &one, 1, &start, &index, &fine) ==
              LpReturn::kOk);
      REQUIRE(be->deleteColsRange(n, n) == LpReturn::kOk);
    }
    requireHoldsModel(*be, model);
    // Nothing changed: still the same optimum, warm.
    REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(closeRel(result.objective, -5.0, 1e-9));
  }
}

// The node-resolve hint never changes the crossed-bound verdict: a warm
// hinted re-solve after crossing a column or a row is kInfeasible with no
// iterations, on factory instances of every backend and on the HiGHS
// optimizeLp entry, whose fast lane the hint selects.
void requireHintedCrossedVerdict(LpSolverInterface& be, int what) {
  LpSolveRequest request;
  request.presolve = LpToggle::kOff;
  LpSolveResult result;
  REQUIRE(be.solve(request, result) != LpReturn::kError);
  REQUIRE(result.status == LpStatus::kOptimal);
  request.hints = kLpHintNodeResolve;
  // Every hinted re-solve of the uncrossed LP stays optimal.
  REQUIRE(be.solve(request, result) != LpReturn::kError);
  REQUIRE(result.status == LpStatus::kOptimal);
  const LpIndex index = 0;
  const double lo = 6.0, up = 5.0;  // crossed by 1
  if (what == 0)
    REQUIRE(be.changeColBounds(1, &index, &lo, &up) != LpReturn::kError);
  else
    REQUIRE(be.changeRowBounds(1, &index, &lo, &up) != LpReturn::kError);
  const double effort = be.effort();
  REQUIRE(be.solve(request, result) != LpReturn::kError);
  REQUIRE(result.status == LpStatus::kInfeasible);
  REQUIRE(result.simplex_iterations == 0);
  REQUIRE(result.work ==
          (be.kind() == LpBackendKind::kHiGHSUpstream ? 1e5 : 0.0));
  REQUIRE(be.effort() == effort + result.work);
  bool has_ray = true;
  LpSparseVector w;
  REQUIRE(be.getFarkasRay(has_ray, w) == LpReturn::kOk);
  REQUIRE(!has_ray);
  // Uncrossed again: hinted solves are optimal.
  const double ok_lo = 0.0, ok_up = 3.0;
  if (what == 0)
    REQUIRE(be.changeColBounds(1, &index, &ok_lo, &ok_up) == LpReturn::kOk);
  else
    REQUIRE(be.changeRowBounds(1, &index, &ok_lo, &ok_up) == LpReturn::kOk);
  REQUIRE(be.solve(request, result) != LpReturn::kError);
  REQUIRE(result.status == LpStatus::kOptimal);
}

TEST_CASE("LpIfaceConformanceCrossedBoundsHint", "[lp_iface]") {
  const LpModel model = toModel(ifaceRangedLp());
  for (LpBackendKind kind : conformanceBackends()) {
    for (int what = 0; what < 2; what++) {
      INFO("backend " << lpBackendName(kind) << (what ? " row" : " column"));
      std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      requireHintedCrossedVerdict(*be, what);
    }
  }
  // The HiGHS fast lane itself (optimizeLpNodeResolve on the optimizeLp
  // entry), plus a crossing that a deletion and an addition carry.
  for (int what = 0; what < 2; what++) {
    INFO("HiGHS optimizeLp entry" << (what ? " row" : " column"));
    std::unique_ptr<HighsLpBackend> be = makeBackend(HighsLpEntry::kOptimizeLp);
    REQUIRE(be->loadModel(model) == LpReturn::kOk);
    requireHintedCrossedVerdict(*be, what);
  }
  {
    std::unique_ptr<HighsLpBackend> be = makeBackend(HighsLpEntry::kOptimizeLp);
    REQUIRE(be->loadModel(model) == LpReturn::kOk);
    LpSolveRequest request;
    request.presolve = LpToggle::kOff;
    LpSolveResult result;
    REQUIRE(be->solve(request, result) == LpReturn::kOk);
    request.hints = kLpHintNodeResolve;
    // A crossed added row, then rows deleted around it, then the crossed
    // row deleted.
    const double lo = 2.0, up = 1.0;
    const LpIndex start = 0, index = 0;
    const double value = 1.0;
    REQUIRE(be->addRows(1, &lo, &up, 1, &start, &index, &value) !=
            LpReturn::kError);
    REQUIRE(be->solve(request, result) != LpReturn::kError);
    REQUIRE(result.status == LpStatus::kInfeasible);
    REQUIRE(be->deleteRowsRange(0, 0) == LpReturn::kOk);
    REQUIRE(be->solve(request, result) != LpReturn::kError);
    REQUIRE(result.status == LpStatus::kInfeasible);
    std::vector<LpIndex> mask(be->numRows(), 0);
    mask.back() = 1;
    REQUIRE(be->deleteRowsMask(mask.data()) == LpReturn::kOk);
    REQUIRE(be->solve(request, result) != LpReturn::kError);
    REQUIRE(result.status == LpStatus::kOptimal);
  }
}

// ---- Stage 5a: CPLEX backend fixtures (LP_IFACE_CPLEX=ON only) -------------
#ifdef LP_IFACE_HAVE_CPLEX

TEST_CASE("LpIfaceCplexStatusMap", "[lp_iface]") {
  struct Row {
    int stat;
    LpStatus status;
  };
  const Row table[] = {
      {0, LpStatus::kNotSolved},
      {CPX_STAT_OPTIMAL, LpStatus::kOptimal},
      {CPX_STAT_INFEASIBLE, LpStatus::kInfeasible},
      {CPX_STAT_UNBOUNDED, LpStatus::kUnbounded},
      {CPX_STAT_INForUNBD, LpStatus::kUnboundedOrInfeasible},
      {CPX_STAT_ABORT_OBJ_LIM, LpStatus::kObjectiveCutoff},
      {CPX_STAT_ABORT_DUAL_OBJ_LIM, LpStatus::kObjectiveCutoff},
      {CPX_STAT_ABORT_IT_LIM, LpStatus::kIterationLimit},
      {CPX_STAT_ABORT_TIME_LIM, LpStatus::kTimeLimit},
      {CPX_STAT_ABORT_DETTIME_LIM, LpStatus::kWorkLimit},
      {CPX_STAT_ABORT_USER, LpStatus::kInterrupted},
      {CPX_STAT_OPTIMAL_INFEAS, LpStatus::kUnknown},
      {CPX_STAT_NUM_BEST, LpStatus::kUnknown},
      {CPX_STAT_FEASIBLE, LpStatus::kUnknown},
      {CPX_STAT_ABORT_PRIM_OBJ_LIM, LpStatus::kUnknown},
      {CPX_STAT_OPTIMAL_FACE_UNBOUNDED, LpStatus::kUnknown},
      {CPX_STAT_FEASIBLE_RELAXED_SUM, LpStatus::kError},
      {CPXMIP_OPTIMAL, LpStatus::kError},
  };
  for (const Row& r : table) {
    INFO("CPLEX status " << r.stat);
    REQUIRE(CplexLpBackend::statusFromCplex(r.stat) == r.status);
  }
}

// The row form written for each kind of row, and the mirror the views serve
// against what CPLEX itself holds (re-read through notifyExternalChange).
TEST_CASE("LpIfaceCplexRowForm", "[lp_iface]") {
  char sense = 0;
  double rhs = 0, range = 0;
  REQUIRE(CplexLpBackend::rowForm(-kLpInf, 3.0, sense, rhs, range));
  REQUIRE((sense == 'L' && rhs == 3.0 && range == 0.0));
  REQUIRE(CplexLpBackend::rowForm(2.0, 1e20, sense, rhs, range));
  REQUIRE((sense == 'G' && rhs == 2.0));
  REQUIRE(CplexLpBackend::rowForm(1.5, 1.5, sense, rhs, range));
  REQUIRE((sense == 'E' && rhs == 1.5));
  REQUIRE(CplexLpBackend::rowForm(-1e25, kLpInf, sense, rhs, range));
  REQUIRE((sense == 'L' && rhs == CPX_INFBOUND));
  // Crossed: no CPLEX form, the placeholder is an equality at the snap
  // value (an integer end, else the midpoint).
  REQUIRE(!CplexLpBackend::rowForm(2.0, 1.0, sense, rhs, range));
  REQUIRE((sense == 'E' && rhs == 2.0));
  REQUIRE(!CplexLpBackend::rowForm(1.5, 1.2, sense, rhs, range));
  REQUIRE((sense == 'E' && rhs == 0.5 * (1.5 + 1.2)));
  // Ranged rows: rhs = lower and rhs + rngval == upper exactly.
  const double ends[][2] = {{0.1, 0.3}, {1.0, 4.0}, {-1e-7, 3e-7},
                            {1e10 + 0.1, 1e10 + 0.7}, {-5.3, -0.7}};
  for (const auto& e : ends) {
    REQUIRE(CplexLpBackend::rowForm(e[0], e[1], sense, rhs, range));
    REQUIRE(sense == 'R');
    REQUIRE(rhs == e[0]);
    REQUIRE(range > 0.0);
    // Exact where a double allows it, else within an ulp of the ends.
    REQUIRE(std::fabs((rhs + range) - e[1]) <=
            2.3e-16 * std::max(std::fabs(e[0]), std::fabs(e[1])));
    if (e[0] != -5.3) REQUIRE(rhs + range == e[1]);
  }

  CplexLpBackend be;
  REQUIRE(be.ok());
  REQUIRE(be.loadModel(toModel(ifaceRangedLp())) == LpReturn::kOk);
  const LpIndex rows[3] = {0, 1, 2};
  const double lo[3] = {0.1, -kLpInf, 1e10 + 0.1},
               up[3] = {0.3, kLpInf, 1e10 + 0.7};
  REQUIRE(be.changeRowBounds(3, rows, lo, up) == LpReturn::kOk);
  std::vector<char> senses(be.numRows());
  REQUIRE(CPXgetsense(be.env(), be.problem(), senses.data(), 0,
                      be.numRows() - 1) == 0);
  REQUIRE(std::string(senses.begin(), senses.end()) == "RLRLR");
  const std::vector<double> before_lower(be.rowLowerData(),
                                         be.rowLowerData() + be.numRows());
  const std::vector<double> before_upper(be.rowUpperData(),
                                         be.rowUpperData() + be.numRows());
  be.notifyExternalChange(kLpExternalChangeBounds);
  for (LpIndex i = 0; i < be.numRows(); i++) {
    REQUIRE(be.rowLowerData()[i] == before_lower[i]);
    REQUIRE(be.rowUpperData()[i] == before_upper[i]);
  }
  // Crossed row bounds: the mirror keeps them, CPLEX holds the midpoint
  // equality; uncrossing restores the real row.  Per row, in one batch.
  const LpIndex two[2] = {0, 4};
  const double bad_lo[2] = {2.0, -1.0}, bad_up[2] = {1.0, 1.0};
  REQUIRE(be.changeRowBounds(2, two, bad_lo, bad_up) == LpReturn::kOk);
  REQUIRE(be.rowLowerData()[0] == 2.0);
  REQUIRE(be.rowUpperData()[0] == 1.0);
  REQUIRE(be.rowLowerData()[4] == -1.0);
  char s0 = 0, s4 = 0;
  double r0 = 0;
  REQUIRE(CPXgetsense(be.env(), be.problem(), &s0, 0, 0) == 0);
  REQUIRE(CPXgetsense(be.env(), be.problem(), &s4, 4, 4) == 0);
  REQUIRE(CPXgetrhs(be.env(), be.problem(), &r0, 0, 0) == 0);
  REQUIRE((s0 == 'E' && r0 == 2.0 && s4 == 'R'));
  const double good_lo = 0.1, good_up = 0.3;
  REQUIRE(be.changeRowBounds(1, two, &good_lo, &good_up) == LpReturn::kOk);
  REQUIRE(CPXgetsense(be.env(), be.problem(), &s0, 0, 0) == 0);
  REQUIRE(s0 == 'R');
  REQUIRE(be.addRows(1, bad_lo, bad_up, 0, nullptr, nullptr, nullptr) ==
          LpReturn::kOk);
  REQUIRE(be.numRows() == 6);
  REQUIRE(be.rowLowerData()[5] == 2.0);
}

// A row-bound edit writes only the parts of the CPLEX row that change: an
// edit that keeps the row's sense keeps CPLEX's factorization; a sense
// change drops it.  Each re-solve agrees with a fresh instance.
TEST_CASE("LpIfaceCplexRowEditFactorization", "[lp_iface]") {
  CplexLpBackend be;
  REQUIRE(be.ok());
  REQUIRE(be.loadModel(toModel(ifaceRangedLp())) == LpReturn::kOk);
  auto solveAndCompare = [&be]() {
    LpSolveResult result;
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    LpModel model;
    REQUIRE(be.getModel(model) == LpReturn::kOk);
    CplexLpBackend fresh;
    REQUIRE(fresh.loadModel(model) == LpReturn::kOk);
    LpSolveResult fresh_result;
    REQUIRE(fresh.solve(LpSolveRequest(), fresh_result) == LpReturn::kOk);
    REQUIRE(fresh_result.status == LpStatus::kOptimal);
    REQUIRE(std::fabs(result.objective - fresh_result.objective) <= 1e-9);
  };
  solveAndCompare();
  REQUIRE(be.hasFactorization());
  auto senseOf = [&be](LpIndex row) {
    char s = 0;
    REQUIRE(CPXgetsense(be.env(), be.problem(), &s, row, row) == 0);
    return s;
  };
  auto rangeOf = [&be](LpIndex row) {
    double r = -1;
    REQUIRE(CPXgetrngval(be.env(), be.problem(), &r, row, row) == 0);
    return r;
  };
  // 'G' row, new rhs: sense kept, factorization kept.
  const LpIndex r2 = 2;
  const double g_lo = -2.0, g_up = kLpInf;
  REQUIRE(be.changeRowBounds(1, &r2, &g_lo, &g_up) == LpReturn::kOk);
  REQUIRE(senseOf(2) == 'G');
  REQUIRE(be.hasFactorization());
  solveAndCompare();
  // Ranged row, new upper end: sense kept, range rewritten.
  const LpIndex r0 = 0;
  const double r_lo = 1.0, r_up = 5.0;
  REQUIRE(be.changeRowBounds(1, &r0, &r_lo, &r_up) == LpReturn::kOk);
  REQUIRE(senseOf(0) == 'R');
  REQUIRE(rangeOf(0) == 4.0);
  REQUIRE(be.hasFactorization());
  solveAndCompare();
  // The same bounds again: nothing to write.
  REQUIRE(be.changeRowBounds(1, &r0, &r_lo, &r_up) == LpReturn::kOk);
  REQUIRE(be.hasFactorization());
  // Ranged to equality: sense changes, the range is reset to 0.
  const double e_val = 2.0;
  REQUIRE(be.changeRowBounds(1, &r0, &e_val, &e_val) == LpReturn::kOk);
  REQUIRE(senseOf(0) == 'E');
  REQUIRE(rangeOf(0) == 0.0);
  REQUIRE(!be.hasFactorization());
  solveAndCompare();
  // Equality back to a one-sided row, and a free row to a ranged one.
  const LpIndex two[2] = {0, 3};
  const double lo2[2] = {-kLpInf, -3.0}, up2[2] = {4.0, 3.0};
  REQUIRE(be.changeRowBounds(2, two, lo2, up2) == LpReturn::kOk);
  REQUIRE(senseOf(0) == 'L');
  REQUIRE(senseOf(3) == 'R');
  REQUIRE(rangeOf(3) == 6.0);
  solveAndCompare();
  // The mirror still matches CPLEX after a refresh.
  const std::vector<double> lower(be.rowLowerData(),
                                  be.rowLowerData() + be.numRows());
  const std::vector<double> upper(be.rowUpperData(),
                                  be.rowUpperData() + be.numRows());
  be.notifyExternalChange(kLpExternalChangeBounds);
  for (LpIndex i = 0; i < be.numRows(); i++) {
    REQUIRE(be.rowLowerData()[i] == lower[i]);
    REQUIRE(be.rowUpperData()[i] == upper[i]);
  }
}

// CPX_PARAM_THREADS follows the thread policy of every instance: 1 by
// default (kInherit, parallel untouched) and for kSerial or parallel off,
// the given count for kFixed; a clone keeps it.  CPLEX's barrier and its
// automatic (concurrent) method take no more threads than this parameter.
TEST_CASE("LpIfaceCplexThreadPolicy", "[lp_iface]") {
  auto threadsOf = [](CplexLpBackend& be) {
    CPXINT v = -1;
    REQUIRE(CPXgetintparam(be.env(), CPX_PARAM_THREADS, &v) == 0);
    return (int)v;
  };
  struct Case {
    LpThreads policy;
    int num;
    LpToggle parallel;
    int expect;
  };
  const Case cases[] = {{LpThreads::kInherit, 0, LpToggle::kDefault, 1},
                        {LpThreads::kInherit, 0, LpToggle::kOff, 1},
                        {LpThreads::kInherit, 0, LpToggle::kOn, 1},
                        {LpThreads::kSerial, 0, LpToggle::kDefault, 1},
                        {LpThreads::kSerial, 0, LpToggle::kOn, 1},
                        {LpThreads::kFixed, 1, LpToggle::kDefault, 1},
                        {LpThreads::kFixed, 3, LpToggle::kDefault, 3}};
  for (const Case& c : cases) {
    CplexLpBackend be;
    REQUIRE(be.ok());
    LpSettings settings;
    settings.threads = c.policy;
    settings.num_threads = c.num;
    settings.parallel = c.parallel;
    REQUIRE(be.configure(settings) != LpReturn::kError);
    REQUIRE(be.loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
    for (LpMethod method :
         {LpMethod::kDualSimplex, LpMethod::kBarrier, LpMethod::kDefault}) {
      LpSolveRequest request;
      request.method = method;
      request.start = LpStart::kCold;
      LpSolveResult result;
      REQUIRE(be.solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(threadsOf(be) == c.expect);
    }
    std::unique_ptr<LpSolverInterface> copy = be.clone();
    REQUIRE(copy != nullptr);
    REQUIRE(threadsOf(*CplexLpBackend::from(copy.get())) == c.expect);
  }
}

// Reinstalling the basis CPLEX already holds keeps its factorization (and
// pricing norms): the next solve takes 0 iterations and needs no
// refactorization.  A different basis is installed as before.
TEST_CASE("LpIfaceCplexSameBasisReinstall", "[lp_iface]") {
  const HighsLp fixtures[] = {ifaceAdlittle(), ifaceRangedLp(),
                              ifaceMpsLp("25fv47")};
  for (const HighsLp& lp : fixtures) {
    CplexLpBackend be;
    REQUIRE(be.ok());
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    const double objective = result.objective;
    LpBasis basis;
    REQUIRE(be.getBasis(basis) == LpReturn::kOk);
    REQUIRE(basis.valid);
    REQUIRE(be.hasFactorization());
    // The held basis, with its payload and without.
    for (int with_payload = 1; with_payload >= 0; with_payload--) {
      LpBasis again = basis;
      if (!with_payload) {
        again.payload_backend = LpBackendKind::kNone;
        again.payload_values.clear();
      }
      REQUIRE(be.setBasis(again) == LpReturn::kOk);
      REQUIRE(be.hasFactorization());
      REQUIRE(be.basisValid());
      REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(result.simplex_iterations == 0);
      REQUIRE(std::fabs(result.objective - objective) <=
              1e-9 * std::max(1.0, std::fabs(objective)));
    }
    // A different basis (all logicals basic) drops the factorization.
    LpBasis slack = basis;
    slack.payload_backend = LpBackendKind::kNone;
    slack.payload_values.clear();
    for (auto& st : slack.col_status) st = LpBasisStatus::kLower;
    for (auto& st : slack.row_status) st = LpBasisStatus::kBasic;
    REQUIRE(be.setBasis(slack) == LpReturn::kOk);
    REQUIRE(!be.hasFactorization());
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(std::fabs(result.objective - objective) <=
            1e-7 * std::max(1.0, std::fabs(objective)));
  }
}

// currentSolveState after a solve is the solve's own scalars (kept, not
// re-queried) and equals what CPLEX reports when asked again; an edit
// invalidates it.
TEST_CASE("LpIfaceCplexLiveSolveState", "[lp_iface]") {
  const HighsLp fixtures[] = {ifaceAdlittle(), ifaceInfeasibleLp(),
                              ifaceUnboundedLp()};
  for (const HighsLp& lp : fixtures) {
    CplexLpBackend be;
    REQUIRE(be.ok());
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveResult result, cached, queried;
    be.solve(LpSolveRequest(), result);
    REQUIRE(result.call_status != LpReturn::kError);
    REQUIRE(be.currentSolveState(cached) == LpReturn::kOk);
    // An options change drops the kept state, not CPLEX's solution.
    be.notifyExternalChange(kLpExternalChangeOptions);
    REQUIRE(be.currentSolveState(queried) == LpReturn::kOk);
    for (const LpSolveResult* s : {&cached, &queried}) {
      REQUIRE(s->status == result.status);
      REQUIRE(s->call_status == LpReturn::kOk);
      REQUIRE(s->native_status == result.native_status);
      REQUIRE(s->objective == result.objective);
      REQUIRE(s->primal_status == result.primal_status);
      REQUIRE(s->dual_status == result.dual_status);
      REQUIRE(s->basis_valid == result.basis_valid);
      REQUIRE(s->max_primal_infeasibility == result.max_primal_infeasibility);
      REQUIRE(s->max_dual_infeasibility == result.max_dual_infeasibility);
      REQUIRE(s->simplex_iterations == result.simplex_iterations);
      REQUIRE(s->ipm_iterations == result.ipm_iterations);
      REQUIRE(s->crossover_iterations == result.crossover_iterations);
      REQUIRE(s->work == 0.0);
      REQUIRE(s->seconds == 0.0);
    }
    be.solve(LpSolveRequest(), result);
    const double lower = 0.0, upper = 1.0;
    REQUIRE(be.changeColBoundsRange(0, 0, &lower, &upper) == LpReturn::kOk);
    REQUIRE(be.currentSolveState(cached) == LpReturn::kWarning);
    REQUIRE(cached.status == LpStatus::kNotSolved);
  }
}

// An optimal basic solution's maximum infeasibilities are computed from
// the vectors and the basis; they agree with CPLEX's own quality measures
// (minimisation and maximisation, ranged, free and equality rows).
TEST_CASE("LpIfaceCplexOptimalInfeasibilities", "[lp_iface]") {
  const HighsLp fixtures[] = {ifaceAdlittle(),   ifaceAvgasLp(),
                              ifaceRangedLp(),   ifaceRangedMaxLp(),
                              ifaceRowKindsLp(), ifaceMpsLp("25fv47")};
  for (const HighsLp& lp : fixtures) {
    CplexLpBackend be;
    REQUIRE(be.ok());
    REQUIRE(be.loadModel(toModel(lp)) == LpReturn::kOk);
    for (LpMethod method : {LpMethod::kDualSimplex, LpMethod::kPrimalSimplex}) {
      LpSolveRequest request;
      request.method = method;
      request.start = LpStart::kCold;
      LpSolveResult result;
      REQUIRE(be.solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      double primal = -1, dual = -1;
      REQUIRE(CPXgetdblquality(be.env(), be.problem(), &primal,
                               CPX_MAX_PRIMAL_INFEAS) == 0);
      REQUIRE(CPXgetdblquality(be.env(), be.problem(), &dual,
                               CPX_MAX_DUAL_INFEAS) == 0);
      REQUIRE(result.max_primal_infeasibility >= 0.0);
      REQUIRE(result.max_dual_infeasibility >= 0.0);
      REQUIRE(std::fabs(result.max_primal_infeasibility - primal) <= 1e-8);
      REQUIRE(std::fabs(result.max_dual_infeasibility - dual) <= 1e-8);
    }
    // After a cost change the old basis is dual infeasible: a solve stopped
    // at once (iteration limit 0) keeps CPLEX's measures.
    std::vector<double> cost(be.numCols());
    REQUIRE(be.getColCosts(0, be.numCols() - 1, cost.data()) == LpReturn::kOk);
    for (double& c : cost) c = -c;
    REQUIRE(be.changeColCostsRange(0, be.numCols() - 1, cost.data()) ==
            LpReturn::kOk);
    LpSolveRequest stop;
    stop.method = LpMethod::kPrimalSimplex;
    stop.iteration_limit = 0;
    LpSolveResult result;
    be.solve(stop, result);
    if (result.status == LpStatus::kIterationLimit &&
        result.dual_status != LpSolutionStatus::kNone) {
      double dual = -1;
      REQUIRE(CPXgetdblquality(be.env(), be.problem(), &dual,
                               CPX_MAX_DUAL_INFEAS) == 0);
      REQUIRE(result.max_dual_infeasibility == dual);
    }
  }
}

// CPLEX's own basis and slack conventions, read raw, against the neutral
// statuses: 'L' nonbasic is kUpper, 'G'/'E' kLower, 'R' CPX_AT_LOWER /
// CPX_AT_UPPER = kLower / kUpper, a free row nonbasic kZero.
TEST_CASE("LpIfaceCplexBasisConventions", "[lp_iface]") {
  CplexLpBackend be;
  REQUIRE(be.ok());
  // The ranged fixture: r0 ('R') nonbasic at its upper end, r1 ('R') at
  // its lower end.
  REQUIRE(be.loadModel(toModel(ifaceRangedLp())) == LpReturn::kOk);
  LpSolveResult result;
  REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
  std::vector<int> cstat(be.numCols()), rstat(be.numRows());
  REQUIRE(CPXgetbase(be.env(), be.problem(), cstat.data(), rstat.data()) == 0);
  REQUIRE(rstat[0] == CPX_AT_UPPER);
  REQUIRE(be.rowBasisStatus(0) == LpBasisStatus::kUpper);
  REQUIRE(rstat[1] == CPX_AT_LOWER);
  REQUIRE(be.rowBasisStatus(1) == LpBasisStatus::kLower);
  // One-sided rows: x + y >= 1 ('G') binding, then the same as 'L' (-x - y
  // <= -1) binding.
  for (int as_less = 0; as_less < 2; as_less++) {
    HighsLp lp = ifaceTinyLp();
    if (as_less) {
      lp.row_lower_ = {-kHighsInf};
      lp.row_upper_ = {-1.0};
      lp.a_matrix_.value_ = {-1.0, -1.0};
    }
    CplexLpBackend tiny;
    REQUIRE(tiny.loadModel(toModel(lp)) == LpReturn::kOk);
    REQUIRE(tiny.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    int r = -1;
    std::vector<int> c(2);
    REQUIRE(CPXgetbase(tiny.env(), tiny.problem(), c.data(), &r) == 0);
    REQUIRE(r == CPX_AT_LOWER);
    REQUIRE(tiny.rowBasisStatus(0) ==
            (as_less ? LpBasisStatus::kUpper : LpBasisStatus::kLower));
    REQUIRE(std::fabs(tiny.rowValues()[0] - (as_less ? -1.0 : 1.0)) < 1e-12);
  }
  // A free row made nonbasic through setBasis reads back as kZero.
  {
    CplexLpBackend free_row;
    REQUIRE(free_row.loadModel(toModel(ifaceRangedLp())) == LpReturn::kOk);
    REQUIRE(free_row.solve(LpSolveRequest(), result) == LpReturn::kOk);
    LpBasis basis;
    REQUIRE(free_row.getBasis(basis) == LpReturn::kOk);
    REQUIRE(basis.row_status[3] == LpBasisStatus::kBasic);
    REQUIRE(basis.payload_backend == LpBackendKind::kCplex);
    REQUIRE(LpIndex(basis.payload_values.size()) ==
            free_row.numCols() + free_row.numRows());
    // Swap the free row's logical out for column w (index 3).
    basis.row_status[3] = LpBasisStatus::kZero;
    basis.col_status[3] = LpBasisStatus::kBasic;
    basis.exact = false;
    REQUIRE(free_row.setBasis(basis) == LpReturn::kOk);
    REQUIRE(free_row.rowBasisStatus(3) == LpBasisStatus::kZero);
    REQUIRE(free_row.colBasisStatus(3) == LpBasisStatus::kBasic);
    REQUIRE(free_row.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(closeRel(result.objective, -5.0, 1e-9));
  }
}

// One environment per instance: settings do not leak between instances,
// and a clone has its own environment with the same parameters.
TEST_CASE("LpIfaceCplexEnvironments", "[lp_iface]") {
  CplexLpBackend a, b;
  REQUIRE(a.ok());
  REQUIRE(b.ok());
  REQUIRE(a.env() != b.env());
  LpSettings settings;
  settings.dual_feasibility_tolerance = 1e-8;
  settings.primal_feasibility_tolerance = 1e-12;  // below CPLEX's range
  REQUIRE(a.configure(settings) == LpReturn::kWarning);
  REQUIRE(a.dualFeasibilityTolerance() == 1e-8);
  REQUIRE(b.dualFeasibilityTolerance() == 1e-6);  // CPLEX's default
  double eprhs = 0;
  REQUIRE(CPXgetdblparam(a.env(), CPX_PARAM_EPRHS, &eprhs) == 0);
  REQUIRE(eprhs == 1e-9);
  REQUIRE(a.setCplexIntParam(CPX_PARAM_SCAIND, -1) == LpReturn::kOk);
  REQUIRE(a.loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
  std::unique_ptr<LpSolverInterface> copy = a.clone();
  REQUIRE(copy != nullptr);
  CplexLpBackend* c = CplexLpBackend::from(copy.get());
  REQUIRE(c != nullptr);
  REQUIRE(c->env() != a.env());
  REQUIRE(c->dualFeasibilityTolerance() == 1e-8);
  CPXINT scaind = 0;
  REQUIRE(CPXgetintparam(c->env(), CPX_PARAM_SCAIND, &scaind) == 0);
  REQUIRE(scaind == -1);
  // No per-optimization parameter display, on a new instance and a clone.
  CPXINT display = 1;
  REQUIRE(CPXgetintparam(b.env(), CPX_PARAM_PARAMDISPLAY, &display) == 0);
  REQUIRE(display == CPX_OFF);
  display = 1;
  REQUIRE(CPXgetintparam(c->env(), CPX_PARAM_PARAMDISPLAY, &display) == 0);
  REQUIRE(display == CPX_OFF);
  // An instance can be created, solved and destroyed on another thread.
  std::thread worker([] {
    CplexLpBackend t;
    REQUIRE(t.ok());
    REQUIRE(t.loadModel(toModel(ifaceAvgasLp())) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(t.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
  });
  worker.join();
}

// INForUNBD from presolve is resolved like HiGHS does: the original LP is
// solved by primal simplex.  Effort is the summed dettime of both calls.
TEST_CASE("LpIfaceCplexPresolveUnboundedOrInfeasible", "[lp_iface]") {
  CplexLpBackend be;
  REQUIRE(be.loadModel(toModel(ifaceUnboundedLp())) == LpReturn::kOk);
  LpSolveRequest request;
  request.presolve = LpToggle::kOn;
  LpSolveResult result;
  REQUIRE(be.solve(request, result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kUnbounded);
  REQUIRE(result.native_status == CPX_STAT_UNBOUNDED);
  REQUIRE(result.work == be.effort());
  // The presolve setting is restored.
  CPXINT preind = -1;
  REQUIRE(CPXgetintparam(be.env(), CPX_PARAM_PREIND, &preind) == 0);
  REQUIRE(preind == CPX_ON);
  // The re-solve gets the iterations the first call left, never more than
  // the request's limit; the configured limit is restored.
  CPXLONG configured = 0;
  REQUIRE(CPXgetlongparam(be.env(), CPX_PARAM_ITLIM, &configured) == 0);
  for (LpCount limit = 0; limit < 3; limit++) {
    INFO("iteration limit " << limit);
    CplexLpBackend limited;
    REQUIRE(limited.loadModel(toModel(ifaceUnboundedLp())) == LpReturn::kOk);
    request.iteration_limit = limit;
    limited.solve(request, result);
    REQUIRE(result.simplex_iterations <= limit);
    if (limit == 0) REQUIRE(result.status == LpStatus::kIterationLimit);
    CPXLONG after = -1;
    REQUIRE(CPXgetlongparam(limited.env(), CPX_PARAM_ITLIM, &after) == 0);
    REQUIRE(after == configured);
  }
}

// A mirror refresh (external change, or a failed CPLEX call) keeps the true
// bounds of crossed entries, so the next solve still answers kInfeasible.
TEST_CASE("LpIfaceCplexCrossedRefresh", "[lp_iface]") {
  CplexLpBackend be;
  REQUIRE(be.loadModel(toModel(ifaceRangedLp())) == LpReturn::kOk);
  const LpIndex col = 1, row = 2;
  const double clo = 2.0, cup = 1.0, rlo = 7.0, rup = -3.0;
  REQUIRE(be.changeColBounds(1, &col, &clo, &cup) == LpReturn::kOk);
  REQUIRE(be.changeRowBounds(1, &row, &rlo, &rup) == LpReturn::kOk);
  auto requireStillCrossed = [&]() {
    REQUIRE(be.colLowerData()[1] == 2.0);
    REQUIRE(be.colUpperData()[1] == 1.0);
    REQUIRE(be.rowLowerData()[2] == 7.0);
    REQUIRE(be.rowUpperData()[2] == -3.0);
    LpSolveResult result;
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kInfeasible);
    REQUIRE(result.simplex_iterations == 0);
  };
  requireStillCrossed();
  // A failed CPLEX call takes the backend's refresh path: with CPLEX's
  // data check on, an added column with a NaN cost passes the backend's
  // own checks (costs are not range-checked) and is refused by CPLEX.
  REQUIRE(be.setCplexIntParam(CPX_PARAM_DATACHECK, CPX_DATACHECK_WARN) ==
          LpReturn::kOk);
  const double nan = std::nan(""), lo = 0.0, up = 1.0, value = 1.0;
  const LpIndex start = 0, index = 0;
  REQUIRE(be.addCols(1, &nan, &lo, &up, 1, &start, &index, &value) ==
          LpReturn::kError);
  REQUIRE(be.numCols() == 4);
  requireStillCrossed();
  // And a refresh after an external change.
  be.notifyExternalChange(kLpExternalChangeBounds |
                          kLpExternalChangeStructure);
  requireStillCrossed();
  // Uncrossing one keeps the other's verdict; uncrossing both solves.
  const double ok_lo = 0.0, ok_up = 3.0;
  REQUIRE(be.changeColBounds(1, &col, &ok_lo, &ok_up) == LpReturn::kOk);
  LpSolveResult result;
  REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kInfeasible);
  const double row_lo = -1.0, row_up = kLpInf;
  REQUIRE(be.changeRowBounds(1, &row, &row_lo, &row_up) == LpReturn::kOk);
  REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
  REQUIRE(result.status == LpStatus::kOptimal);
}

// A primal start under kDefault: CPLEX runs primal simplex, which uses it
// (from the optimum, far fewer iterations than a cold dual solve).
TEST_CASE("LpIfaceCplexPrimalStartMethod", "[lp_iface]") {
  const LpModel model = toModel(ifaceMpsLp("25fv47"));
  CplexLpBackend ref;
  REQUIRE(ref.loadModel(model) == LpReturn::kOk);
  LpSolveResult cold;
  REQUIRE(ref.solve(LpSolveRequest(), cold) == LpReturn::kOk);
  REQUIRE(cold.status == LpStatus::kOptimal);
  const std::vector<double> optimum = ref.colValues();
  CplexLpBackend be;
  REQUIRE(be.loadModel(model) == LpReturn::kOk);
  REQUIRE(be.setPrimalStart(be.numCols(), optimum.data()) == LpReturn::kOk);
  LpSolveResult warm;
  REQUIRE(be.solve(LpSolveRequest(), warm) == LpReturn::kOk);
  REQUIRE(warm.status == LpStatus::kOptimal);
  REQUIRE(closeRel(warm.objective, cold.objective, 1e-9));
  REQUIRE(warm.simplex_iterations * 4 < cold.simplex_iterations);
}

#endif  // LP_IFACE_HAVE_CPLEX

// A row-wise HighsLp built by hand, with the matrix's own num_col_ /
// num_row_ left unset (as the follower recession check builds its direction
// LP): Highs::passModel takes the dimensions from the LP, so every backend's
// load must too.  Before stage 5b fromHighsLp transposed with the matrix's
// zero dimensions, dropped every entry, and CPLEX refused the load.
TEST_CASE("LpIfaceConformanceRowwiseHighsLp", "[lp_iface]") {
  // max x0 + x1  s.t.  x0 + 2 x1 <= 4,  3 x0 + x1 <= 6,  x >= 0:
  // optimum at (8/5, 6/5), objective 14/5.
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_ = {1.0, 1.0};
  lp.col_lower_ = {0.0, 0.0};
  lp.col_upper_ = {kHighsInf, kHighsInf};
  lp.row_lower_ = {-kHighsInf, -kHighsInf};
  lp.row_upper_ = {4.0, 6.0};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1.0, 2.0, 3.0, 1.0};
  REQUIRE(lp.a_matrix_.num_col_ == 0);
  REQUIRE(lp.a_matrix_.num_row_ == 0);

  LpModel model;
  REQUIRE(HighsLpBackend::fromHighsLp(lp, model) == LpReturn::kOk);
  REQUIRE(model.consistent());
  REQUIRE(model.a_value.size() == 4);
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
    REQUIRE(HighsLpBackend::loadHighsLpInto(*be, lp) != LpReturn::kError);
    REQUIRE(be->numNonzeros() == 4);
    LpSolveResult result;
    be->solve(LpSolveRequest(), result);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(std::fabs(result.objective - 14.0 / 5.0) <= 1e-9);
    // The rvalue load takes the same path.
    std::unique_ptr<LpSolverInterface> moved = conformanceSolver(kind);
    HighsLp copy = lp;
    REQUIRE(HighsLpBackend::loadHighsLpInto(*moved, std::move(copy)) !=
            LpReturn::kError);
    REQUIRE(moved->numNonzeros() == 4);
  }
}

// An infeasible LP whose barrier iterates diverge: 20 random rows
// a_i x <= b_i on a box and their sum >= sum b_i + 1.  With no cutoff in
// the request, no backend may report kObjectiveCutoff.  CPLEX's barrier
// stops with CPX_STAT_ABORT_DUAL_OBJ_LIM when its objective leaves
// CPX_PARAM_BAROBJRNG (the stage 5b review saw it on 14 of 56 forced M7
// recoveries on eil33-2_0_100); that is no certificate and maps to kUnknown.
static LpModel divergingInfeasibleLp() {
  const LpIndex n = 20, m = 20;
  LpModel model;
  model.num_col = n;
  model.num_row = m + 1;
  unsigned state = 7;
  auto next = [&state]() {
    state = state * 1103515245u + 12345u;
    return int((state >> 16) & 0x7fff);
  };
  for (LpIndex j = 0; j < n; j++) {
    model.col_cost.push_back(double(next() % 21) - 10.0);
    model.col_lower.push_back(-10.0);
    model.col_upper.push_back(10.0);
  }
  std::vector<std::vector<double>> a(m + 1, std::vector<double>(n, 0.0));
  double sum_b = 0.0;
  for (LpIndex i = 0; i < m; i++) {
    for (LpIndex j = 0; j < n; j++) {
      a[i][j] = double(next() % 11) - 5.0;
      a[m][j] += a[i][j];
    }
    const double b = double(next() % 7) - 3.0;
    sum_b += b;
    model.row_lower.push_back(-kLpInf);
    model.row_upper.push_back(b);
  }
  model.row_lower.push_back(sum_b + 1.0);
  model.row_upper.push_back(kLpInf);
  model.a_start.assign(1, 0);
  for (LpIndex j = 0; j < n; j++) {
    for (LpIndex i = 0; i <= m; i++)
      if (a[i][j] != 0.0) {
        model.a_index.push_back(i);
        model.a_value.push_back(a[i][j]);
      }
    model.a_start.push_back(LpIndex(model.a_index.size()));
  }
  return model;
}

TEST_CASE("LpIfaceConformanceBarrierNoSpuriousCutoff", "[lp_iface]") {
  const LpToggle crossovers[] = {LpToggle::kOff, LpToggle::kOn};
  const LpToggle presolves[] = {LpToggle::kOff, LpToggle::kOn};
  for (LpBackendKind kind : conformanceBackends()) {
    INFO("backend " << lpBackendName(kind));
    for (LpToggle crossover : crossovers)
      for (LpToggle presolve : presolves) {
        INFO("crossover " << int(crossover) << " presolve " << int(presolve));
        std::unique_ptr<LpSolverInterface> be = conformanceSolver(kind);
        REQUIRE(be->loadModel(divergingInfeasibleLp()) == LpReturn::kOk);
        LpSolveRequest request;
        request.method = LpMethod::kBarrier;
        request.crossover = crossover;
        request.presolve = presolve;
        LpSolveResult result;
        be->solve(request, result);
        REQUIRE(result.status != LpStatus::kObjectiveCutoff);
        REQUIRE((result.status == LpStatus::kInfeasible ||
                 result.status == LpStatus::kUnboundedOrInfeasible ||
                 result.status == LpStatus::kUnknown));
        // Dual simplex proves it.
        LpSolveRequest dual;
        dual.method = LpMethod::kDualSimplex;
        dual.start = LpStart::kCold;
        be->solve(dual, result);
        REQUIRE(result.status == LpStatus::kInfeasible);
      }
  }
#ifdef LP_IFACE_HAVE_CPLEX
  // Force the divergence stop: a small barrier objective range makes CPLEX
  // end with CPX_STAT_ABORT_DUAL_OBJ_LIM, which is not a cutoff.
  for (LpToggle crossover : crossovers) {
    std::unique_ptr<CplexLpBackend> cplex = CplexLpBackend::create();
    REQUIRE(cplex != nullptr);
    REQUIRE(cplex->setCplexDblParam(CPX_PARAM_BAROBJRNG, 1e5) ==
            LpReturn::kOk);
    REQUIRE(cplex->loadModel(divergingInfeasibleLp()) == LpReturn::kOk);
    LpSolveRequest request;
    request.method = LpMethod::kBarrier;
    request.crossover = crossover;
    request.presolve = LpToggle::kOff;
    LpSolveResult result;
    cplex->solve(request, result);
    INFO("native status " << result.native_status);
    REQUIRE(result.native_status == CPX_STAT_ABORT_DUAL_OBJ_LIM);
    REQUIRE(result.status == LpStatus::kUnknown);
    // currentSolveState agrees.
    LpSolveResult state;
    cplex->currentSolveState(state);
    REQUIRE(state.status == LpStatus::kUnknown);
  }
#endif
}
