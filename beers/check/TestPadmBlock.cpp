// A PADM block (beers/padm/padm_block.h): a continuous linear block moves
// onto the LP interface at its first solve and from then on behaves as the
// solver object it was built in did -- same optimum, same point, same
// charged work after every edit and re-solve, the same stop under a tick
// clamp -- while a block with integer columns or a quadratic objective
// stays a solver object.  The reference is a second solver object given the
// same model, the same edits and the callback clamp a solver-object block
// uses.
#include <atomic>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "Highs.h"
#include "beers/data/highs_model_ops.h"
#include "beers/lp_iface/HighsLpBackend.h"
#include "beers/padm/padm_block.h"

namespace util = beers::util;
using beers::padm_heuristic::PadmBlock;

static void check(bool ok, const std::string& message) {
  if (!ok) throw std::runtime_error(message);
}

// A packing LP: min -c x, A x <= b, 0 <= x <= 10, A >= 0 sparse.
struct Model {
  int n = 0, m = 0;
  std::vector<double> cost;
  std::vector<std::vector<int>> idx;
  std::vector<std::vector<double>> val;
  std::vector<double> rhs;
};

static Model model(int n, int m, unsigned seed) {
  Model d;
  d.n = n;
  d.m = m;
  unsigned state = seed;
  const auto next = [&state]() {
    state = state * 1664525u + 1013904223u;
    return (state >> 8) % 1000;
  };
  for (int j = 0; j < n; ++j) d.cost.push_back(-(1.0 + next() % 17));
  d.idx.resize(m);
  d.val.resize(m);
  for (int i = 0; i < m; ++i) {
    for (int j = 0; j < n; ++j)
      if (next() % 4 == 0 || j == i % n) {
        d.idx[i].push_back(j);
        d.val[i].push_back(1.0 + next() % 9);
      }
    d.rhs.push_back(20.0 + next() % 60);
  }
  return d;
}

static void build(Highs& h, const Model& d) {
  const std::vector<double> lb(d.n, 0.0), ub(d.n, 10.0);
  const std::vector<char> types(d.n, 'C');
  util::hgs_add_vars(h, d.n, lb, ub, types);
  for (int i = 0; i < d.m; ++i)
    util::hgs_add_constr(h, int(d.idx[i].size()), d.idx[i], d.val[i], '<',
                         d.rhs[i]);
  util::hgs_obj_coeffs(h, d.cost);
}

// The solve of a solver-object block: the time limit against the run
// clock, the tick clamp as a callback on the block work.
static beers::MIPSolverExitCode solveReference(Highs& h, double tick_clamp) {
  util::hgs_param(h, util::SolverRealParam::TIME_LIMIT, h.getRunTime() + 1e6,
                  false);
  if (tick_clamp > 0) {
    const double stop = HighsLpBackend::blockWorkOf(h) + tick_clamp;
    Highs* hp = &h;
    h.setPresolveWorkLimit(tick_clamp /
                           HighsLpBackend::kPolicyTicksPerPresolveWork);
    h.setCallback(
        [hp, stop](int, const std::string&, const HighsCallbackOutput*,
                   HighsCallbackInput* in, void*) {
          if (HighsLpBackend::blockWorkOf(*hp) > stop)
            in->user_interrupt = true;
        },
        nullptr);
    h.startCallback(kCallbackSimplexInterrupt);
  }
  util::hgs_optimize(h);
  if (tick_clamp > 0) {
    h.stopCallback(kCallbackSimplexInterrupt);
    h.setPresolveWorkLimit(kHighsInf);
  }
  return util::hgs_status_or(h, beers::MIPSolverExitCode::NUMERIC);
}

static void same(const PadmBlock& block, const Highs& ref,
                 beers::MIPSolverExitCode block_code,
                 beers::MIPSolverExitCode ref_code, const std::string& step) {
  check(block_code == ref_code, step + ": exit code");
  check(block.work() == HighsLpBackend::blockWorkOf(ref),
        step + ": charged work " + std::to_string(block.work()) + " against " +
            std::to_string(HighsLpBackend::blockWorkOf(ref)));
  if (ref_code != beers::MIPSolverExitCode::OPTIMAL) return;
  check(block.objective_value() == ref.getInfo().objective_function_value,
        step + ": objective");
  check(block.solution() == ref.getSolution().col_value, step + ": point");
  check(block.max_primal_infeasibility() ==
            ref.getInfo().max_primal_infeasibility,
        step + ": primal infeasibility");
}

// Every edit PADM makes between alternations, on a block and on the
// reference, compared after each solve.
static void continuousBlock(unsigned seed) {
  const Model d = model(60, 40, seed);
  PadmBlock::TraceTag tag;
  PadmBlock block;
  Highs ref;
  util::hgs_init(ref);
  for (Highs* h : {&block.model(), &ref}) build(*h, d);
  block.set_threads(1);
  util::hgs_param(ref, util::SolverIntParam::NUM_THREADS, 1, false);
  check(!block.on_lp_interface(), "on the interface before its first solve");

  // cold first solve (with the LP presolve), default method
  beers::MIPSolverExitCode code = block.solve(1e6, 0.0, nullptr, tag);
  beers::MIPSolverExitCode ref_code = solveReference(ref, 0.0);
  check(block.on_lp_interface(), "a continuous block left off the interface");
  check(code == beers::MIPSolverExitCode::OPTIMAL, "first solve not optimal");
  check(block.work() > 0, "no work charged");
  same(block, ref, code, ref_code, "first solve");
  check(block.num_vars() == d.n && block.num_constrs() == d.m, "sizes");

  // the alternation: primal simplex, new costs each round
  block.use_primal_simplex();
  util::hgs_param(ref, util::SolverIntParam::LP_METHOD, 1, false);
  LpBasis recorded;
  std::vector<double> cost = d.cost;
  for (int round = 0; round < 6; ++round) {
    for (int j = 0; j < d.n; ++j)
      cost[j] = d.cost[j] * (1.0 + 0.37 * ((j + 3 * round) % 5)) +
                (j % 3 == round % 3 ? 4.0 : 0.0);
    block.set_costs(cost);
    util::hgs_obj_coeffs(ref, cost);
    code = block.solve(1e6, 0.0, nullptr, tag);
    ref_code = solveReference(ref, 0.0);
    same(block, ref, code, ref_code, "cost round " + std::to_string(round));
    if (round == 1) block.get_basis(recorded);
  }
  const HighsBasis ref_recorded = [&]() {
    HighsBasis b;
    HighsLpBackend::toHighsBasis(recorded, b);
    return b;
  }();

  // column bounds
  for (int j = 0; j < d.n; j += 7) {
    block.set_ub(j, 6.0);
    util::hgs_ub(ref, j, 6.0);
    block.set_lb(j, 0.5);
    util::hgs_lb(ref, j, 0.5);
    check(block.lb(j) == 0.5 && block.ub(j) == 6.0, "bounds read back");
  }
  block.set_bounds(1, 1.0, 2.0);
  ref.changeColBounds(1, 1.0, 2.0);
  code = block.solve(1e6, 0.0, nullptr, tag);
  ref_code = solveReference(ref, 0.0);
  same(block, ref, code, ref_code, "bounds");

  // a new row (the objective cut), then its right-hand side
  std::vector<int> cut_idx;
  std::vector<double> cut_val;
  for (int j = 0; j < d.n; ++j) {
    cut_idx.push_back(j);
    cut_val.push_back(-d.cost[j]);
  }
  const double cut = -0.8 * block.objective_value() + 50.0;
  const int cut_row = block.num_constrs();
  block.add_constr(cut_idx, cut_val, '<', cut, "cut");
  util::hgs_add_constr(ref, d.n, cut_idx, cut_val, '<', cut, "cut");
  check(block.num_constrs() == d.m + 1, "row count after the cut");
  code = block.solve(1e6, 0.0, nullptr, tag);
  ref_code = solveReference(ref, 0.0);
  same(block, ref, code, ref_code, "cut row");
  block.set_rhs(cut_row, 0.9 * cut);
  util::hgs_rhs(ref, cut_row, 0.9 * cut);
  code = block.solve(1e6, 0.0, nullptr, tag);
  ref_code = solveReference(ref, 0.0);
  same(block, ref, code, ref_code, "cut right-hand side");

  // a recorded basis, one row short: the cut row enters basic
  check(block.set_basis(recorded), "recorded basis refused");
  {
    HighsBasis b = ref_recorded;
    b.row_status.resize(ref.getNumRow(), HighsBasisStatus::kBasic);
    check(ref.setBasis(b) == HighsStatus::kOk, "reference basis refused");
  }
  code = block.solve(1e6, 0.0, nullptr, tag);
  ref_code = solveReference(ref, 0.0);
  same(block, ref, code, ref_code, "recorded basis");
  LpBasis wrong = recorded;
  wrong.col_status.pop_back();
  check(!block.set_basis(wrong), "a basis of another size accepted");

  // the tick clamp: a third of what an unclamped solve after this cost
  // change is charged
  for (int j = 0; j < d.n; ++j) cost[j] = -1.0 - (7 * j) % 11;
  double full = 0;
  {
    Highs probe;
    util::hgs_init(probe);
    probe.passOptions(ref.getOptions());
    probe.passModel(ref.getLp());
    probe.setBasis(ref.getBasis());
    util::hgs_obj_coeffs(probe, cost);
    const double before = HighsLpBackend::blockWorkOf(probe);
    solveReference(probe, 0.0);
    full = HighsLpBackend::blockWorkOf(probe) - before;
  }
  check(full > 0, "the clamp case needs a solve that does work");
  const double clamp = full / 3;
  block.set_costs(cost);
  util::hgs_obj_coeffs(ref, cost);
  const double work_before = block.work();
  code = block.solve(1e6, clamp, nullptr, tag);
  ref_code = solveReference(ref, clamp);
  check(code == beers::MIPSolverExitCode::TIME_LIMIT,
        "a binding clamp did not stop the solve");
  check(block.clamp_hit(), "clamp hit not reported");
  check(block.work() - work_before > clamp, "stopped below the clamp");
  same(block, ref, code, ref_code, "clamped solve");
  // ... and the next solve finishes it, warm
  code = block.solve(1e6, 0.0, nullptr, tag);
  ref_code = solveReference(ref, 0.0);
  check(code == beers::MIPSolverExitCode::OPTIMAL, "solve after the clamp");
  check(!block.clamp_hit(), "clamp hit kept after an unclamped solve");
  same(block, ref, code, ref_code, "solve after the clamp");

  // a stop request ends a solve at once and is not a clamp hit
  for (int j = 0; j < d.n; ++j) cost[j] = d.cost[j];
  block.set_costs(cost);
  const std::atomic<bool> stop(true);
  code = block.solve(1e6, clamp, &stop, tag);
  check(code == beers::MIPSolverExitCode::TIME_LIMIT, "stop request ignored");
  check(!block.clamp_hit(), "a stop request counted as a clamp hit");
}

// Integer columns: a solver object from the start, and a block that is
// already on the interface comes back when integrality is imposed.
static void integerBlock() {
  const Model d = model(30, 20, 7u);
  PadmBlock::TraceTag tag;
  {
    PadmBlock block;
    build(block.model(), d);
    block.impose_integrality({0, 1, 2, 3, 4});
    check(block.is_mip(), "not a MIP after imposed integrality");
    const beers::MIPSolverExitCode code = block.solve(1e6, 0.0, nullptr, tag);
    check(code == beers::MIPSolverExitCode::OPTIMAL, "MIP block not optimal");
    check(!block.on_lp_interface(), "a MIP block on the LP interface");
    check(!block.mip_start().empty(), "no MIP start kept");
    for (int j = 0; j < 5; ++j)
      check(std::fabs(block.solution()[j] - std::round(block.solution()[j])) <
                1e-6,
            "fractional integer column");
  }
  PadmBlock block;
  build(block.model(), d);
  beers::MIPSolverExitCode code = block.solve(1e6, 0.0, nullptr, tag);
  check(code == beers::MIPSolverExitCode::OPTIMAL && block.on_lp_interface(),
        "continuous solve");
  const double lp_objective = block.objective_value();
  const double lp_work = block.work();
  block.set_ub(7, 3.5);
  block.impose_integrality({0, 1, 2, 3, 4});
  check(!block.on_lp_interface(), "still on the interface as a MIP");
  check(block.num_vars() == d.n && block.num_constrs() == d.m &&
            block.ub(7) == 3.5,
        "model lost on the way back");
  check(block.work() == lp_work, "charged work lost on the way back");
  code = block.solve(1e6, 0.0, nullptr, tag);
  check(code == beers::MIPSolverExitCode::OPTIMAL, "MIP solve after the move");
  check(block.objective_value() >= lp_objective - 1e-9,
        "MIP optimum below the relaxation");
  check(block.work() >= lp_work, "charged work went down");
}

// A block that will get a quadratic objective is never an interface block.
static void quadraticBlock() {
  const Model d = model(20, 12, 11u);
  PadmBlock block;
  build(block.model(), d);
  block.set_quadratic();
  const beers::MIPSolverExitCode code =
      block.solve(1e6, 0.0, nullptr, PadmBlock::TraceTag());
  check(code == beers::MIPSolverExitCode::OPTIMAL, "solve");
  check(!block.on_lp_interface(), "a quadratic block on the LP interface");
  std::map<std::pair<HighsInt, HighsInt>, double> hess;
  for (int j = 0; j < d.n; ++j) hess[{j, j}] = 1.0;
  block.pass_hessian(hess);
  check(block.solve(1e6, 0.0, nullptr, PadmBlock::TraceTag()) ==
            beers::MIPSolverExitCode::OPTIMAL,
        "QP solve");
  check(!block.on_lp_interface(), "a QP block on the LP interface");
}

int main() {
  try {
    for (unsigned seed : {1u, 2u, 3u, 4u}) continuousBlock(seed);
    integerBlock();
    quadraticBlock();
  } catch (const std::exception& e) {
    std::cerr << "FAILED: " << e.what() << "\n";
    return 1;
  }
  std::cout << "PADM block: ok\n";
  return 0;
}
