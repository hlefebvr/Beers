// A PADM block (beers/padm/padm_block.h): a continuous linear block moves
// onto its LP at its first solve and from then on behaves as the
// solver object it was built in did -- same optimum, same point, same
// charged work after every edit and re-solve, the same stop under a tick
// clamp -- while a block with integer columns stays a solver object, and a
// block handed a quadratic objective is refused.  The reference is a second solver object given the
// same model, the same edits and the callback clamp a solver-object block
// uses.
//
// With the node-LP engine and bilevel_node_lp_padm_blocks on (the default
// of a block's options) the block is the engine composite and every solve
// is a request of the tally class `padm block`: the engine answers each
// one (cold with presolve, warm primal after cost edits, after bound and
// row edits, from an installed basis, under a tick clamp) at the
// reference's optimum, and with the control off none is offered.
#include <atomic>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "Highs.h"
#include "beers/data/model_ops.h"
#include "beers/data/instance_loader.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "beers/padm/padm_block.h"
#include "beers/padm/padm_reformulation.h"
#include "parallel/HighsParallel.h"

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
static beers::MIPSolverExitCode solveReference(Highs& h, double tick_clamp,
                                               double time_limit = 1e6) {
  util::hgs_param(h, util::SolverRealParam::TIME_LIMIT,
                  h.getRunTime() + time_limit, false);
  if (tick_clamp > 0) {
    const double stop = BeersObjectLp::blockWorkOf(h) + tick_clamp;
    Highs* hp = &h;
    h.setPresolveWorkLimit(tick_clamp /
                           BeersObjectLp::kPolicyTicksPerPresolveWork);
    h.setCallback(
        [hp, stop](int, const std::string&, const HighsCallbackOutput*,
                   HighsCallbackInput* in, void*) {
          if (BeersObjectLp::blockWorkOf(*hp) > stop)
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
  check(block.work() == BeersObjectLp::blockWorkOf(ref),
        step + ": charged work " + std::to_string(block.work()) + " against " +
            std::to_string(BeersObjectLp::blockWorkOf(ref)));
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
// The solver object alone for `block` (no request offered to the
// engine): the cases that compare against a solver object bitwise.
static void standardBackend(PadmBlock& block) {
  check(block.set_control("bilevel_node_lp_padm_blocks", "off"),
        "no control bilevel_node_lp_padm_blocks");
}

static void continuousBlock(unsigned seed) {
  const Model d = model(60, 40, seed);
  PadmBlock::TraceTag tag;
  PadmBlock block;
  Highs ref;
  util::hgs_init(ref);
  for (Highs* h : {&block.model(), &ref}) build(*h, d);
  block.set_threads(1);
  util::hgs_param(ref, util::SolverIntParam::NUM_THREADS, 1, false);
  check(!block.on_block_lp(), "on its LP before its first solve");
  // the solver object alone: no request is offered to the engine
  check(block.set_control("bilevel_node_lp_padm_blocks", "off"),
        "no control bilevel_node_lp_padm_blocks");
  lpRouteTallyReset();

  // cold first solve (with the LP presolve), default method
  beers::MIPSolverExitCode code = block.solve(1e6, 0.0, nullptr, tag);
  beers::MIPSolverExitCode ref_code = solveReference(ref, 0.0);
  check(block.on_block_lp(), "a continuous block left off its LP");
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
    BeersObjectLp::toHighsBasis(recorded, b);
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

  // a new row (the objective cut), then its right-hand side; both below
  // the row's activity at the current optimum, so each binds
  std::vector<int> cut_idx;
  std::vector<double> cut_val;
  for (int j = 0; j < d.n; ++j) {
    cut_idx.push_back(j);
    cut_val.push_back(-d.cost[j]);
  }
  const auto activity = [&]() {
    double a = 0;
    for (int j = 0; j < d.n; ++j) a += cut_val[j] * block.solution()[j];
    return a;
  };
  const auto active = [&](double rhs) {
    return std::fabs(activity() - rhs) <= 1e-7 * std::max(1.0, rhs);
  };
  const double cut = 0.9 * activity();
  const int cut_row = block.num_constrs();
  double objective = block.objective_value();
  block.add_constr(cut_idx, cut_val, '<', cut, "cut");
  util::hgs_add_constr(ref, d.n, cut_idx, cut_val, '<', cut, "cut");
  check(block.num_constrs() == d.m + 1, "row count after the cut");
  code = block.solve(1e6, 0.0, nullptr, tag);
  ref_code = solveReference(ref, 0.0);
  same(block, ref, code, ref_code, "cut row");
  check(code == beers::MIPSolverExitCode::OPTIMAL && active(cut),
        "the cut row does not bind");
  check(block.objective_value() > objective, "the cut left the optimum");
  objective = block.objective_value();
  block.set_rhs(cut_row, 0.9 * cut);
  util::hgs_rhs(ref, cut_row, 0.9 * cut);
  code = block.solve(1e6, 0.0, nullptr, tag);
  ref_code = solveReference(ref, 0.0);
  same(block, ref, code, ref_code, "cut right-hand side");
  check(code == beers::MIPSolverExitCode::OPTIMAL && active(0.9 * cut),
        "the cut row is not active at its new right-hand side");
  check(block.objective_value() > objective,
        "the new right-hand side left the optimum");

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
    const double before = BeersObjectLp::blockWorkOf(probe);
    solveReference(probe, 0.0);
    full = BeersObjectLp::blockWorkOf(probe) - before;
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
  for (int j = 0; j < d.n; ++j) cost[j] = d.cost[j] * (1.0 + 0.5 * (j % 4));
  block.set_costs(cost);
  const std::atomic<bool> stop(true);
  const double work_before_stop = block.work();
  code = block.solve(1e6, clamp, &stop, tag);
  check(code == beers::MIPSolverExitCode::TIME_LIMIT,
        "stop request ignored (exit code " + std::to_string(int(code)) + ")");
  check(!block.clamp_hit(), "a stop request counted as a clamp hit");
  // at once: at the first reading, well before the clamp would stop it
  check(block.work() - work_before_stop < clamp,
        "a stop request ran on to the clamp");
  LpRouteCounts counts;
  lpRouteTallyRead(counts);
  check(counts.cls[int(LpRouteClass::kPadmBlock)].offered == 0,
        "a request offered to the engine with the control off");
}

// A larger packing LP, built in a solver object, with every other column
// fixed at 0: presolve removes those columns entry by entry, so its work
// goes well past loading the matrix.
static void buildLarge(Highs& h) {
  const Model d = model(1500, 600, 29u);
  build(h, d);
  for (int j = 0; j < d.n; j += 2) h.changeColBounds(j, 0.0, 0.0);
}

// A cold clamped first solve: the clamp is below the presolve's own work,
// so it stops the LP presolve (its presolve work limit) and then the
// simplex at its first reading.  Exit code and charged work as the
// solver object's.
static void clampedFirstSolve() {
  double presolve_work = 0;
  {
    Highs probe;
    util::hgs_init(probe);
    buildLarge(probe);
    util::hgs_param(probe, util::SolverIntParam::NUM_THREADS, 1, false);
    check(solveReference(probe, 0.0) == beers::MIPSolverExitCode::OPTIMAL,
          "large LP not optimal");
    presolve_work = probe.cumulativePresolveWork() *
                    BeersObjectLp::kPolicyTicksPerPresolveWork;
    check(presolve_work > 0, "the large LP was not presolved");
  }
  const double clamp = presolve_work / 4;
  PadmBlock block;
  Highs ref;
  util::hgs_init(ref);
  for (Highs* h : {&block.model(), &ref}) buildLarge(*h);
  block.set_threads(1);
  standardBackend(block);
  util::hgs_param(ref, util::SolverIntParam::NUM_THREADS, 1, false);
  const beers::MIPSolverExitCode code =
      block.solve(1e6, clamp, nullptr, PadmBlock::TraceTag());
  const beers::MIPSolverExitCode ref_code = solveReference(ref, clamp);
  check(block.on_block_lp(), "large block left off its LP");
  check(code == beers::MIPSolverExitCode::TIME_LIMIT,
        "a clamp inside the presolve did not stop the solve");
  check(block.clamp_hit(), "clamp hit not reported (cold)");
  check(ref.cumulativePresolveWork() *
                BeersObjectLp::kPolicyTicksPerPresolveWork <
            presolve_work,
        "the reference presolve was not stopped");
  same(block, ref, code, ref_code, "cold clamped solve");
}

// A wall time limit far below what the solve needs stops it.  The limit
// is a fiftieth of the same cold solve's wall time on this machine, so the
// margin does not depend on its speed; load only slows the limited solve
// down, which makes the limit easier to hit (the safe direction).
static void timeLimit() {
  double full = 0;
  {
    PadmBlock unlimited;
    buildLarge(unlimited.model());
    unlimited.set_threads(1);
    standardBackend(unlimited);
    const auto t0 = std::chrono::steady_clock::now();
    check(unlimited.solve(1e6, 0.0, nullptr, PadmBlock::TraceTag()) ==
              beers::MIPSolverExitCode::OPTIMAL,
          "unlimited solve");
    full = std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                         t0).count();
  }
  const double limit = full / 50;
  PadmBlock block;
  buildLarge(block.model());
  block.set_threads(1);
  standardBackend(block);
  const beers::MIPSolverExitCode code =
      block.solve(limit, 0.0, nullptr, PadmBlock::TraceTag());
  check(block.on_block_lp(), "time-limit block left off its LP");
  check(code == beers::MIPSolverExitCode::TIME_LIMIT,
        "time limit " + std::to_string(limit) + " s ignored (exit code " +
            std::to_string(int(code)) + ", unlimited solve " +
            std::to_string(full) + " s)");
  // ... and is per solve: the next one, with room, finishes
  check(block.solve(1e6, 0.0, nullptr, PadmBlock::TraceTag()) ==
            beers::MIPSolverExitCode::OPTIMAL,
        "solve after the time limit");
}

static bool close(double a, double b) {
  return std::fabs(a - b) <= 1e-7 * std::max(1.0, std::fabs(b));
}

// The same sequence on a routed block: every request is answered by the
// engine, at the reference's optimal value.
static void routedBlock(unsigned seed, bool primal) {
  const Model d = model(60, 40, seed);
  PadmBlock::TraceTag tag;
  PadmBlock block;
  Highs ref;
  util::hgs_init(ref);
  for (Highs* h : {&block.model(), &ref}) build(*h, d);
  block.set_threads(1);
  util::hgs_param(ref, util::SolverIntParam::NUM_THREADS, 1, false);
  lpRouteTallyReset();
  int solves = 0;
  const auto step = [&](const std::string& name) {
    const beers::MIPSolverExitCode code = block.solve(1e6, 0.0, nullptr, tag);
    const beers::MIPSolverExitCode ref_code = solveReference(ref, 0.0);
    ++solves;
    check(code == ref_code, name + ": exit code");
    check(code == beers::MIPSolverExitCode::OPTIMAL, name + ": not optimal");
    check(close(block.objective_value(),
                ref.getInfo().objective_function_value),
          name + ": objective " + std::to_string(block.objective_value()) +
              " against " +
              std::to_string(ref.getInfo().objective_function_value));
    // the point is primal feasible for the reference model
    const std::vector<double>& x = block.solution();
    const HighsLp& lp = ref.getLp();
    check(int(x.size()) == lp.num_col_, name + ": point size");
    for (int j = 0; j < lp.num_col_; ++j)
      check(x[j] >= lp.col_lower_[j] - 1e-6 && x[j] <= lp.col_upper_[j] + 1e-6,
            name + ": column bound");
    check(block.max_primal_infeasibility() <= 1e-6,
          name + ": primal infeasibility");
    LpRouteCounts counts;
    lpRouteTallyRead(counts);
    const LpRouteClassCounts& c = counts.cls[int(LpRouteClass::kPadmBlock)];
    check(c.offered == solves && c.answered == solves,
          name + ": " + std::to_string(c.answered) + " of " +
              std::to_string(c.offered) + " requests answered by the engine, " +
              std::to_string(solves) + " solves");
  };
  step("first solve");
  check(block.on_block_lp(), "a continuous block left off its LP");
  check(block.work() > 0, "no work charged");
  if (primal) {
    block.use_primal_simplex();
    util::hgs_param(ref, util::SolverIntParam::LP_METHOD, 1, false);
  }
  LpBasis recorded;
  std::vector<double> cost = d.cost;
  for (int round = 0; round < 6; ++round) {
    for (int j = 0; j < d.n; ++j)
      cost[j] = d.cost[j] * (1.0 + 0.37 * ((j + 3 * round) % 5)) +
                (j % 3 == round % 3 ? 4.0 : 0.0);
    block.set_costs(cost);
    util::hgs_obj_coeffs(ref, cost);
    step("cost round " + std::to_string(round));
    if (round == 1) block.get_basis(recorded);
  }
  for (int j = 0; j < d.n; j += 7) {
    block.set_ub(j, 6.0);
    util::hgs_ub(ref, j, 6.0);
    block.set_lb(j, 0.5);
    util::hgs_lb(ref, j, 0.5);
  }
  step("bounds");
  std::vector<int> cut_idx;
  std::vector<double> cut_val;
  for (int j = 0; j < d.n; ++j) {
    cut_idx.push_back(j);
    cut_val.push_back(-d.cost[j]);
  }
  double activity = 0;
  for (int j = 0; j < d.n; ++j) activity += -d.cost[j] * block.solution()[j];
  const double cut = 0.8 * activity;
  const int cut_row = block.num_constrs();
  block.add_constr(cut_idx, cut_val, '<', cut, "cut");
  util::hgs_add_constr(ref, d.n, cut_idx, cut_val, '<', cut, "cut");
  step("cut row");
  block.set_rhs(cut_row, 0.9 * cut);
  util::hgs_rhs(ref, cut_row, 0.9 * cut);
  step("cut right-hand side");
  check(block.set_basis(recorded), "recorded basis refused");
  step("recorded basis");

  // the tick clamp: a stop, a clamp hit, and the next solve finishes
  for (int j = 0; j < d.n; ++j) cost[j] = -1.0 - (7 * j) % 11;
  block.set_costs(cost);
  util::hgs_obj_coeffs(ref, cost);
  const double work_before = block.work();
  beers::MIPSolverExitCode code = block.solve(1e6, 1.0, nullptr, tag);
  ++solves;
  check(code == beers::MIPSolverExitCode::TIME_LIMIT,
        "a binding clamp did not stop the solve");
  check(block.clamp_hit(), "clamp hit not reported");
  check(block.work() > work_before, "no work charged to the clamped solve");
  step("solve after the clamp");
  check(!block.clamp_hit(), "clamp hit kept after an unclamped solve");
}

// A serial block (set_threads(1)) solved on a thread whose scheduler has
// two threads runs serially there, as hgs_optimize's swap did for a
// solver object, rather than being refused.
static void serialOnSchedulerThread() {
  std::string failure;
  std::thread t([&failure]() {
    try {
      const Model d = model(40, 30, 5u);
      Highs outer;
      util::hgs_init(outer);
      build(outer, d);
      outer.setOptionValue("threads", HighsInt{2});
      check(outer.run() == HighsStatus::kOk, "outer solve");
      check(highs::parallel::attached_num_threads() == 2,
            "no 2-thread scheduler on this thread");
      PadmBlock block;
      build(block.model(), d);
      block.set_threads(1);
      standardBackend(block);
      check(block.solve(1e6, 0.0, nullptr, PadmBlock::TraceTag()) ==
                    beers::MIPSolverExitCode::OPTIMAL &&
                block.on_block_lp(),
            "serial block on a 2-thread scheduler not solved");
      check(block.objective_value() == outer.getInfo().objective_function_value,
            "serial block objective");
    } catch (const std::exception& e) {
      failure = e.what();
    }
    Highs::resetGlobalScheduler(true);
  });
  t.join();
  check(failure.empty(), failure);
}

// Infeasible column bounds and an unbounded block: the exit code the
// solver object reports, on its LP.
static void infeasibleAndUnbounded() {
  const Model d = model(30, 20, 13u);
  {
    PadmBlock block;
    Highs ref;
    util::hgs_init(ref);
    for (Highs* h : {&block.model(), &ref}) build(*h, d);
    block.set_threads(1);
    util::hgs_param(ref, util::SolverIntParam::NUM_THREADS, 1, false);
    standardBackend(block);
    beers::MIPSolverExitCode code =
        block.solve(1e6, 0.0, nullptr, PadmBlock::TraceTag());
    beers::MIPSolverExitCode ref_code = solveReference(ref, 0.0);
    same(block, ref, code, ref_code, "before the infeasible bounds");
    block.set_bounds(3, 4.0, 2.0);
    ref.changeColBounds(3, 4.0, 2.0);
    code = block.solve(1e6, 0.0, nullptr, PadmBlock::TraceTag());
    ref_code = solveReference(ref, 0.0);
    check(code == beers::MIPSolverExitCode::INFEASIBLE,
          "infeasible bounds: exit code " + std::to_string(int(code)));
    same(block, ref, code, ref_code, "infeasible bounds");
  }
  {
    // min -x0 - x1 over x >= 0, one row x0 - x1 <= 1: unbounded along x1
    PadmBlock block;
    Highs ref;
    util::hgs_init(ref);
    for (Highs* h : {&block.model(), &ref}) {
      const std::vector<double> lb(2, 0.0), ub(2, kHighsInf);
      util::hgs_add_vars(*h, 2, lb, ub, std::vector<char>(2, 'C'));
      util::hgs_add_constr(*h, 2, {0, 1}, {1.0, -1.0}, '<', 1.0);
      util::hgs_obj_coeffs(*h, {-1.0, -1.0});
    }
    block.set_threads(1);
    util::hgs_param(ref, util::SolverIntParam::NUM_THREADS, 1, false);
    standardBackend(block);
    const beers::MIPSolverExitCode code =
        block.solve(1e6, 0.0, nullptr, PadmBlock::TraceTag());
    const beers::MIPSolverExitCode ref_code = solveReference(ref, 0.0);
    check(block.on_block_lp(), "unbounded block left off its LP");
    check(code == beers::MIPSolverExitCode::UNBOUNDED ||
              code == beers::MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED,
          "unbounded: exit code " + std::to_string(int(code)));
    same(block, ref, code, ref_code, "unbounded");
  }
}

// The alternate run's warm state on a PadmReformulation whose blocks are
// on its LP: save_warm_state() records both bases and
// restore_warm_state() installs them, so a re-solve after the restore
// starts from the recorded bases, not from the current optimal ones.
static void reformulationWarmState(const std::string& stem) {
  using beers::padm_heuristic::PadmReformulation;
  beers::util::InstanceLoader loader(stem + ".mps.gz", stem + ".aux");
  const beers::util::InstanceData data = loader.get_instance_data();
  PadmReformulation p(data);
  p.configure_models(1, false);
  // The built-in simplex's block clock: a restore must show its refactor
  // (the engine books no factor-build work of its own)
  p.set_solver_controls({{"bilevel_simplex_solver", "highs"}});
  p.set_quiet(true);
  p.build_models();
  const auto ok = [](beers::MIPSolverExitCode code) {
    return code == beers::MIPSolverExitCode::OPTIMAL;
  };
  p.update_2nd();
  check(ok(p.solve_2nd(1e6)), "PADM: first 2nd-block solve");
  p.use_primal_simplex();
  p.update_1st(1.0);
  check(ok(p.solve_1st(1e6)), "PADM: 1st-block solve");
  p.update_2nd();
  check(ok(p.solve_2nd(1e6)), "PADM: 2nd-block solve");
  p.save_warm_state();
  // move both blocks away from the recorded bases
  p.update_1st(50.0);
  check(ok(p.solve_1st(1e6)), "PADM: 1st-block solve after the record");
  p.update_2nd();
  check(ok(p.solve_2nd(1e6)), "PADM: 2nd-block solve after the record");
  // The work of one block's re-solve (synthetic_ticks() is the sum over
  // both blocks, so each solve is measured on its own).
  const auto work_of = [&p, &ok](bool first, const char* what) {
    const double w0 = p.synthetic_ticks();
    check(ok(first ? p.solve_1st(1e6) : p.solve_2nd(1e6)), what);
    return p.synthetic_ticks() - w0;
  };
  // without a restore each block's re-solve starts optimal ...
  const double warm_1st = work_of(true, "PADM: 1st-block re-solve");
  const double warm_2nd = work_of(false, "PADM: 2nd-block re-solve");
  // ... after it each starts from its recorded basis, which must be
  // re-factored
  check(p.restore_warm_state(), "PADM: warm state not restored");
  const double restored_1st =
      work_of(true, "PADM: 1st-block solve after the restore");
  const double restored_2nd =
      work_of(false, "PADM: 2nd-block solve after the restore");
  check(restored_1st > warm_1st,
        "PADM: the restore installed no 1st-block basis (work " +
            std::to_string(restored_1st) + " against " +
            std::to_string(warm_1st) + ")");
  check(restored_2nd > warm_2nd,
        "PADM: the restore installed no 2nd-block basis (work " +
            std::to_string(restored_2nd) + " against " +
            std::to_string(warm_2nd) + ")");
}

// Integer columns: a solver object from the start; integrality on a block
// already on its LP is refused.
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
    check(!block.on_block_lp(), "a MIP block on its LP");
    check(!block.mip_start().empty(), "no MIP start kept");
    for (int j = 0; j < 5; ++j)
      check(std::fabs(block.solution()[j] - std::round(block.solution()[j])) <
                1e-6,
            "fractional integer column");
  }
  PadmBlock block;
  build(block.model(), d);
  const beers::MIPSolverExitCode code = block.solve(1e6, 0.0, nullptr, tag);
  check(code == beers::MIPSolverExitCode::OPTIMAL && block.on_block_lp(),
        "continuous solve");
  block.impose_integrality({});
  check(!block.is_mip(), "empty integrality made a MIP");
  bool refused = false;
  try {
    block.impose_integrality({0, 1, 2, 3, 4});
  } catch (const std::exception&) {
    refused = true;
  }
  check(refused, "integrality imposed on a block on its LP");
}

// A MIP block whose model is unchanged since its last optimal solve returns
// that solve's solution without solving again (no work charged); an edit
// that changes nothing keeps the memory, one that changes the model ends
// it.
static void mipRepeat() {
  const Model d = model(30, 20, 7u);
  PadmBlock::TraceTag tag;
  PadmBlock block;
  build(block.model(), d);
  const std::vector<double> costs = block.model().getLp().col_cost_;
  block.impose_integrality({0, 1, 2, 3, 4});
  check(block.solve(1e6, 0.0, nullptr, tag) ==
            beers::MIPSolverExitCode::OPTIMAL,
        "MIP repeat: first solve");
  const double work1 = block.work();
  const std::vector<double> x1 = block.solution();
  check(work1 > 0.0, "MIP repeat: the first solve charged no work");
  block.set_costs(costs);       // the same costs: no change
  block.set_ub(0, block.ub(0));  // the same bound: no change
  check(block.solve(1e6, 0.0, nullptr, tag) ==
            beers::MIPSolverExitCode::OPTIMAL,
        "MIP repeat: repeated solve");
  check(block.work() == work1,
        "MIP repeat: the repeated solve was solved again (work " +
            std::to_string(block.work()) + " against " +
            std::to_string(work1) + ")");
  check(block.solution() == x1, "MIP repeat: another solution returned");
  std::vector<double> changed = costs;
  changed[0] -= 1.0;
  block.set_costs(changed);
  check(block.solve(1e6, 0.0, nullptr, tag) ==
            beers::MIPSolverExitCode::OPTIMAL,
        "MIP repeat: solve after a cost change");
  check(block.work() > work1,
        "MIP repeat: a changed model was not solved again");
  // the objective cut's right-hand side and a column's bounds: the same
  // value keeps the memory, another ends it
  const double work_cut0 = block.work();
  std::vector<int> cut_idx;
  std::vector<double> cut_val;
  for (int j = 0; j < d.n; ++j) {
    cut_idx.push_back(j);
    cut_val.push_back(changed[j]);
  }
  double cut_rhs = 0.0;
  for (int j = 0; j < d.n; ++j) cut_rhs += changed[j] * block.solution()[j];
  cut_rhs += 1.0;  // not binding: the solution stays optimal
  block.add_constr(cut_idx, cut_val, '<', cut_rhs, "cut");
  block.solve(1e6, 0.0, nullptr, tag);
  const double work_cut1 = block.work();
  check(work_cut1 > work_cut0, "MIP repeat: an added row kept the memory");
  const int cut_row = block.num_constrs() - 1;
  block.set_rhs(cut_row, cut_rhs);
  block.set_bounds(1, block.lb(1), block.ub(1));
  block.solve(1e6, 0.0, nullptr, tag);
  check(block.work() == work_cut1,
        "MIP repeat: the same rhs or bounds ended the memory");
  block.set_rhs(cut_row, cut_rhs + 1.0);
  block.solve(1e6, 0.0, nullptr, tag);
  const double work_cut2 = block.work();
  check(work_cut2 > work_cut1, "MIP repeat: another rhs kept the memory");
  block.set_bounds(1, block.lb(1), block.ub(1) + 1.0);
  block.solve(1e6, 0.0, nullptr, tag);
  check(block.work() > work_cut2, "MIP repeat: other bounds kept the memory");
  // a solver option and a new MIP start end the memory too
  const double work2 = block.work();
  check(block.set_control("mip_rel_gap", "1e-4"), "MIP repeat: set_control");
  block.solve(1e6, 0.0, nullptr, tag);
  check(block.work() > work2, "MIP repeat: a solver option kept the memory");
  const double work3 = block.work();
  block.set_mip_start(block.mip_start());
  block.solve(1e6, 0.0, nullptr, tag);
  check(block.work() > work3, "MIP repeat: a new MIP start kept the memory");
}

// The time limit of a MIP block is per solve on the MIP solver's own
// clock, which starts at zero in every solve: the block's solver object
// must hold the bare limit, not the limit plus the run clock its earlier
// solves accumulated (an LP block's offset; on a MIP block it let a solve
// run past its caller's deadline by the block's whole solve history).
static void mipTimeLimit() {
  const Model d = model(30, 20, 7u);
  PadmBlock::TraceTag tag;
  PadmBlock block;
  build(block.model(), d);
  block.impose_integrality({0, 1, 2, 3, 4});
  for (int k = 0; k < 3; ++k)
    check(block.solve(1e6, 0.0, nullptr, tag) ==
              beers::MIPSolverExitCode::OPTIMAL,
          "MIP time limit: unlimited solve");
  check(block.model().getRunTime() > 0, "MIP time limit: no run clock");
  const double limit = 50.0;
  check(block.solve(limit, 0.0, nullptr, tag) ==
            beers::MIPSolverExitCode::OPTIMAL,
        "MIP time limit: limited solve");
  const double set = block.model().getOptions().time_limit;
  check(set <= limit && set > 0.9 * limit,
        "MIP time limit: the block's MIP solve was given " +
            std::to_string(set) + " s for a limit of " +
            std::to_string(limit) + " s (run clock " +
            std::to_string(block.model().getRunTime()) + " s)");
  // a limit already spent stops the MIP solve at once
  check(block.solve(0.0, 0.0, nullptr, tag) ==
            beers::MIPSolverExitCode::TIME_LIMIT,
        "MIP time limit: a zero limit did not stop the MIP solve");
}

// The tick clamp of a MIP block binds inside its LPs: it becomes an LP
// iteration limit of the block's MIP solve (the clamp over the block's
// charge per iteration), and every simplex solve of the MIP is capped at the
// iterations left.  Read only at the MIP solver's limit checks, the clamp
// let a block's root LP run to its end (neos-934278_50_50: a 407 393
// iteration root LP in a node PADM block, 4x its clamp).  The limit is
// lifted after the solve.
static void mipClampInsideLp() {
  const Model d = model(240, 180, 5u);
  std::vector<int> ints;
  for (int j = 0; j < 40; ++j) ints.push_back(j);
  PadmBlock::TraceTag tag;
  PadmBlock free_block, block;
  build(free_block.model(), d);
  build(block.model(), d);
  free_block.impose_integrality(ints);
  block.impose_integrality(ints);
  check(free_block.solve(1e6, 0.0, nullptr, tag) ==
            beers::MIPSolverExitCode::OPTIMAL,
        "MIP clamp: unclamped solve");
  const HighsInt free_iters =
      free_block.model().getInfo().simplex_iteration_count;
  // the block's charge per LP iteration at this size: the 42 000 floor
  const int64_t limit = 10;
  check(free_iters > 4 * limit,
        "MIP clamp: the unclamped solve takes only " +
            std::to_string(free_iters) + " LP iterations");
  const beers::MIPSolverExitCode code =
      block.solve(1e6, double(limit) * 42000.0, nullptr, tag);
  const HighsInt iters = block.model().getInfo().simplex_iteration_count;
  check(code != beers::MIPSolverExitCode::OPTIMAL && block.clamp_hit(),
        "MIP clamp: the clamped solve was not stopped at its clamp");
  check(iters <= limit,
        "MIP clamp: " + std::to_string(iters) +
            " LP iterations under a clamp of " + std::to_string(limit));
  check(block.solve(1e6, 0.0, nullptr, tag) ==
            beers::MIPSolverExitCode::OPTIMAL,
        "MIP clamp: the limit outlived its solve");
}

// Whether `run` throws an exception whose message carries the refusal of a
// quadratic objective.
template <class Run>
static bool refusesQuadratic(Run run) {
  try {
    run();
  } catch (const std::exception& e) {
    return std::string(e.what()).find(
               beers::util::kQuadraticObjectiveRefusal) != std::string::npos;
  }
  return false;
}

// A quadratic objective is refused with one message: by the instance loader
// (a QUADOBJ section) and by a block handed a Hessian.  InstanceData has no
// quadratic blocks, so a reformulation is built from linear data only.
static void quadraticRefusal(const std::string& quadratic_stem) {
  check(refusesQuadratic([&] {
          beers::util::InstanceLoader loader(quadratic_stem + ".mps",
                                             quadratic_stem + ".aux");
          loader.get_instance_data();
        }),
        "the loader refuses a quadratic objective");
  const Model d = model(20, 12, 11u);
  PadmBlock block;
  build(block.model(), d);
  std::vector<HighsInt> start(d.n + 1), index(d.n);
  std::vector<double> value(d.n, 1.0);
  for (int j = 0; j < d.n; ++j) {
    start[j] = j;
    index[j] = j;
  }
  start[d.n] = d.n;
  check(block.model().passHessian(d.n, d.n, (HighsInt)HessianFormat::kTriangular,
                                  start.data(), index.data(),
                                  value.data()) == HighsStatus::kOk,
        "pass a Hessian to the block's solver object");
  check(refusesQuadratic([&] {
          block.solve(1e6, 0.0, nullptr, PadmBlock::TraceTag());
        }),
        "a block refuses a quadratic objective");
  check(!block.on_block_lp(), "a refused block on its LP");
}

// The MIP start of a MIP block whose discrete values stay integral but
// which an edit made infeasible: its completion LP (continuous columns, the
// discrete ones fixed) is a request of the tally class `padm block` with
// the control on, answered by the engine; the block reaches the optimum of
// the control-off block, whose solver object completes the start itself.
static void mipStartCompletion() {
  const Model d = model(30, 20, 7u);
  const std::vector<int> ints = {0, 1, 2, 3, 4};
  PadmBlock::TraceTag tag;
  PadmBlock on, off;
  build(on.model(), d);
  build(off.model(), d);
  standardBackend(off);
  on.impose_integrality(ints);
  off.impose_integrality(ints);
  check(on.solve(1e6, 0.0, nullptr, tag) == beers::MIPSolverExitCode::OPTIMAL &&
            off.solve(1e6, 0.0, nullptr, tag) ==
                beers::MIPSolverExitCode::OPTIMAL,
        "completion: first solves");
  check(on.mip_start() == off.mip_start(), "completion: first starts differ");
  // halve the upper bound of every continuous column the start uses
  int cut = 0;
  for (int j = 5; j < d.n; ++j)
    if (on.mip_start()[j] > 1e-3) {
      on.set_ub(j, 0.5 * on.mip_start()[j]);
      off.set_ub(j, 0.5 * off.mip_start()[j]);
      ++cut;
    }
  check(cut > 0, "completion: no continuous column in the start");
  lpRouteTallyReset();
  const beers::MIPSolverExitCode on_code = on.solve(1e6, 0.0, nullptr, tag);
  LpRouteCounts counts;
  lpRouteTallyRead(counts);
  const beers::MIPSolverExitCode off_code = off.solve(1e6, 0.0, nullptr, tag);
  check(on_code == off_code && on_code == beers::MIPSolverExitCode::OPTIMAL,
        "completion: exit codes");
  check(close(on.objective_value(), off.objective_value()),
        "completion: objective " + std::to_string(on.objective_value()) +
            " against " + std::to_string(off.objective_value()));
  const auto& row = counts.cls[int(LpRouteClass::kPadmBlock)];
  check(row.offered == 1 && row.answered == 1,
        "completion: padm block requests offered " +
            std::to_string(row.offered) + ", answered " +
            std::to_string(row.answered));
}

int main(int argc, char** argv) {
  if (argc != 3) {
    std::cerr << "usage: " << argv[0]
              << " <instance stem> <quadratic-objective instance stem>\n";
    return 2;
  }
  try {
    for (unsigned seed : {1u, 2u, 3u, 4u}) continuousBlock(seed);
    clampedFirstSolve();
    timeLimit();
    serialOnSchedulerThread();
    infeasibleAndUnbounded();
    reformulationWarmState(argv[1]);
    for (unsigned seed : {1u, 2u, 3u, 4u}) {
      routedBlock(seed, true);
      routedBlock(seed, false);
    }
    integerBlock();
    mipRepeat();
    mipTimeLimit();
    mipClampInsideLp();
    mipStartCompletion();
    quadraticRefusal(argv[2]);
  } catch (const std::exception& e) {
    std::cerr << "FAILED: " << e.what() << "\n";
    return 1;
  }
  std::cout << "PADM block: ok\n";
  return 0;
}
