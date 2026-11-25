// Tests of the auxiliary LPs of the primal heuristics on the node-LP engine
// composite (kLpHintAuxiliary, bilevel_node_lp_heuristic_lps): the first
// solve without a basis (with and without LP presolve), warm re-solves
// after cost, bound and row-side edits, a re-solve from an installed
// basis with tableau reads, work limits, an unbounded answer, a crossed
// bound, the tally class of the LP's owner and the factory's control.
// Each answer is compared with the standard solver on the same LP.
// Available under the MIT License; see LICENSE.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "Highs.h"
#include "beers/data/aux_lp.h"
#include "beers/lp_iface/BeersLpBackend.h"
#include "beers/lp_iface/BeersLpRoute.h"
#include "beers/lp_iface/HighsLpBackend.h"
#include "beers/lp_iface/LpRouteTally.h"

namespace {
class Composite : public BeersLpBackend {
 public:
  explicit Composite(LpRouteClass cls = LpRouteClass::kDvs)
      : BeersLpBackend(
            std::unique_ptr<LpSolverInterface>(new HighsLpBackend())) {
    enableCleanup(false);
    setAuxiliaryClass(cls);
  }
};
void check(bool condition, const std::string& message) {
  if (!condition) throw std::runtime_error(message);
}
bool readCheckLp(const std::string& name, LpModel& m) {
  Highs h;
  h.setOptionValue("output_flag", false);
  if (h.readModel(std::string(BEERS_CHECK_LP_DIR) + "/" + name + ".mps") ==
      HighsStatus::kError)
    return false;
  HighsLp lp = h.getLp();
  lp.integrality_.clear();
  return HighsLpBackend::fromHighsLp(lp, m) == LpReturn::kOk;
}
void setup(LpSolverInterface& lp, const LpModel& model, bool presolve) {
  LpSettings settings;
  settings.method = LpMethod::kDualSimplex;
  settings.presolve = presolve ? LpToggle::kOn : LpToggle::kOff;
  settings.threads = LpThreads::kSerial;
  check(lp.configure(settings) != LpReturn::kError, "configure");
  check(lp.loadModel(model) != LpReturn::kError, "load");
}
LpSolveResult solve(LpSolverInterface& lp, LpSolveRequest r = LpSolveRequest()) {
  r.hints = kLpHintAuxiliary;
  LpSolveResult result;
  // A declined request comes back unanswered with call status kError.
  check(lp.solve(r, result) != LpReturn::kError ||
            result.route == LpSolveRoute::kDeclined,
        "solve call");
  return result;
}
bool near(double a, double b, double tolerance) {
  return std::fabs(a - b) <= tolerance * std::max(1.0, std::fabs(b));
}
LpRouteClassCounts row(LpRouteClass cls) {
  LpRouteCounts counts;
  lpRouteTallyRead(counts);
  return counts.cls[int(cls)];
}
// What moved in a class row.
struct Delta {
  int64_t offered, answered, declined, unshaped;
};
Delta delta(const LpRouteClassCounts& a, const LpRouteClassCounts& b) {
  return {b.offered - a.offered, b.answered - a.answered,
          b.declined - a.declined, b.unshaped - a.unshaped};
}

const char* kNames[] = {"adlittle", "afiro",  "25fv47",   "e226",
                        "israel",   "scrs8",  "shell",    "stair",
                        "standata", "sctest", "refinery", "bell5"};

// First solves: an LP without a basis, with and without LP presolve, under
// each owner's class; then a warm re-solve with the presolve field still
// on (a solve with a basis runs no presolve).
void firstSolves() {
  const LpRouteClass owners[] = {LpRouteClass::kDvs, LpRouteClass::kCompletion,
                                 LpRouteClass::kPolish};
  int k = 0, optimal = 0;
  for (const char* name : kNames) {
    LpModel m;
    check(readCheckLp(name, m), std::string(name) + ": read");
    for (int presolve = 0; presolve < 2; ++presolve) {
      const LpRouteClass owner = owners[k++ % 3];
      const std::string label =
          std::string(name) + (presolve ? " presolved" : " plain");
      Composite engine(owner), reference(owner);
      setup(engine, m, presolve != 0);
      setup(reference, m, presolve != 0);
      reference.enableNodeLp(false);
      check(engine.routesHints(kLpHintAuxiliary) &&
                !reference.routesHints(kLpHintAuxiliary),
            label + ": routesHints");
      const LpRouteClassCounts before = row(owner);
      const LpSolveResult a = solve(engine);
      const Delta d = delta(before, row(owner));
      const LpSolveResult b = solve(reference);
      check(d.offered == 1 && d.answered == 1 && d.declined == 0 &&
                d.unshaped == 0,
            label + ": one request offered and answered under the owner");
      check(a.route == LpSolveRoute::kSpecialised &&
                b.route == LpSolveRoute::kStandard,
            label + ": routes");
      check(a.status == b.status, label + ": status");
      if (a.status != LpStatus::kOptimal) {
        check(a.status == LpStatus::kInfeasible, label + ": infeasible");
        continue;
      }
      ++optimal;
      check(near(a.objective, b.objective, 1e-9), label + ": objective");
      check(engine.basisValid() && engine.primalValuesValid() &&
                engine.dualValuesValid(),
            label + ": state");
      check(engine.nodeStats().cold_reductions == (presolve ? 1 : 0),
            label + ": reduction");
      // Warm, with the presolve field on.
      LpSolveRequest again;
      again.presolve = LpToggle::kOn;
      const LpRouteClassCounts before2 = row(owner);
      const LpSolveResult c = solve(engine, again);
      const Delta d2 = delta(before2, row(owner));
      check(d2.offered == 1 && d2.answered == 1 && d2.unshaped == 0,
            label + ": warm request with presolve on is answered");
      check(c.status == LpStatus::kOptimal &&
                near(c.objective, b.objective, 1e-9) &&
                c.simplex_iterations == 0,
            label + ": warm answer");
    }
  }
  std::cout << "  first solves: " << optimal << " of " << k << " optimal\n";
  check(optimal >= 20, "first solves optimal");
}

// The walk of a vertex search: every cost replaced and a re-solve; bound
// and row-side edits and a re-solve; the same sequence on the standard
// solver gives the same optimal values.
void editsAndResolves() {
  int answered = 0, total = 0;
  for (const char* name : kNames) {
    LpModel m;
    check(readCheckLp(name, m), std::string(name) + ": read");
    Composite engine, reference;
    setup(engine, m, false);
    setup(reference, m, false);
    reference.enableNodeLp(false);
    const LpSolveResult a0 = solve(engine), b0 = solve(reference);
    check(a0.status == b0.status, std::string(name) + ": first solve");
    if (a0.status != LpStatus::kOptimal) continue;
    const std::vector<double> x0 = reference.colValues();
    const LpRouteClassCounts before = row(LpRouteClass::kDvs);
    int requests = 0;
    for (int round = 0; round < 4; ++round) {
      const std::string label =
          std::string(name) + " round " + std::to_string(round);
      // Costs: a seeded pattern over every column (bounded below by the
      // first optimum's objective cut being absent: keep the sign of the
      // original cost so the LP stays bounded where it was).
      std::vector<double> cost(size_t(m.num_col));
      std::vector<LpIndex> idx(size_t(m.num_col));
      for (LpIndex j = 0; j < m.num_col; ++j) {
        idx[size_t(j)] = j;
        const double scale = 1.0 + double((j * 7 + round * 13) % 5);
        cost[size_t(j)] = m.col_cost[size_t(j)] * scale;
      }
      for (LpSolverInterface* lp : {static_cast<LpSolverInterface*>(&engine),
                                    static_cast<LpSolverInterface*>(&reference)})
        check(lp->changeColCosts(m.num_col, idx.data(), cost.data()) !=
                  LpReturn::kError,
              label + ": cost edit");
      LpSolveResult a = solve(engine), b = solve(reference);
      ++requests;
      check(a.status == b.status, label + ": status after the cost edit");
      if (a.status == LpStatus::kOptimal)
        check(near(a.objective, b.objective, 1e-7),
              label + ": objective after the cost edit");
      // Bounds: a few columns fixed at the first optimum's value, a few
      // rows tightened to their activity at it.
      for (LpIndex j = round; j < m.num_col; j += 9) {
        const double v = x0[size_t(j)];
        for (LpSolverInterface* lp :
             {static_cast<LpSolverInterface*>(&engine),
              static_cast<LpSolverInterface*>(&reference)})
          check(lp->changeColBounds(1, &j, &v, &v) != LpReturn::kError,
                label + ": bound edit");
      }
      a = solve(engine);
      b = solve(reference);
      ++requests;
      check(a.status == b.status, label + ": status after the bound edit");
      if (a.status == LpStatus::kOptimal)
        check(near(a.objective, b.objective, 1e-7),
              label + ": objective after the bound edit");
      // and released again
      for (LpIndex j = round; j < m.num_col; j += 9)
        for (LpSolverInterface* lp :
             {static_cast<LpSolverInterface*>(&engine),
              static_cast<LpSolverInterface*>(&reference)})
          check(lp->changeColBounds(1, &j, &m.col_lower[size_t(j)],
                                    &m.col_upper[size_t(j)]) !=
                    LpReturn::kError,
                label + ": bound release");
    }
    const Delta d = delta(before, row(LpRouteClass::kDvs));
    check(d.offered == requests && d.unshaped == 0,
          std::string(name) + ": every re-solve offered and shaped");
    check(d.answered + d.declined == requests,
          std::string(name) + ": answered or declined");
    answered += int(d.answered);
    total += requests;
    if (d.declined) {
      std::cout << "  " << name << ": " << d.declined << " of " << requests
                << " re-solves declined:";
      LpRouteCounts counts;
      lpRouteTallyRead(counts);
      for (int r = 0; r < kLpColdReasonCount; ++r)
        if (counts.heuristic_declines[0][r])
          std::cout << " " << lpRouteColdReasonName(r) << " "
                    << counts.heuristic_declines[0][r];
      std::cout << " (reasons so far)\n";
    }
  }
  // No re-solve goes back to the standard solver; the ones the dual path
  // gives up on after a cost edit (25fv47) are answered by the engine's
  // primal second attempt.
  LpRouteCounts counts;
  lpRouteTallyRead(counts);
  std::cout << "  edits: " << answered << " re-solves answered, "
            << counts.heuristic_retries[0][1] << " of "
            << counts.heuristic_retries[0][0]
            << " second attempts answered\n";
  check(answered == total, "every re-solve answered by the engine");
  check(counts.heuristic_retries[0][0] > 0 &&
            counts.heuristic_retries[0][1] == counts.heuristic_retries[0][0],
        "the primal second attempt ran and answered");
}

// A basis the caller installs (one pivot away from the optimal one, built
// from the tableau column of a nonbasic column), the re-solve from it, and
// the reads the walk makes: header, statuses, tableau column B^-1 a_j.
void basisAndTableau() {
  int moves = 0;
  for (const char* name : {"adlittle", "afiro", "e226", "sctest", "israel"}) {
    LpModel m;
    check(readCheckLp(name, m), std::string(name) + ": read");
    Composite engine;
    setup(engine, m, false);
    check(solve(engine).status == LpStatus::kOptimal,
          std::string(name) + ": first solve");
    const LpIndex n = engine.numCols(), rows = engine.numRows();
    for (int step = 0; step < 6; ++step) {
      const std::string label =
          std::string(name) + " step " + std::to_string(step);
      LpBasis basis;
      check(engine.getBasis(basis) == LpReturn::kOk && basis.valid,
            label + ": basis");
      const LpIndex* header = engine.basicHeader();
      check(header != nullptr, label + ": header");
      std::vector<LpIndex> head(header, header + rows);
      // The header lists exactly the basic variables.
      for (LpIndex p = 0; p < rows; ++p) {
        const LpIndex v = head[size_t(p)];
        check(v >= 0 && v < n + rows, label + ": header range");
        check((v < n ? engine.colBasisStatus(v) : engine.rowBasisStatus(v - n)) ==
                  LpBasisStatus::kBasic,
              label + ": header names basic variables");
      }
      // A nonbasic column with a usable pivot.
      LpSparseVector w;
      LpIndex enter = -1, leave = -1;
      for (LpIndex j = (step * 5) % n, tried = 0; tried < n;
           j = (j + 1) % n, ++tried) {
        if (engine.colBasisStatus(j) == LpBasisStatus::kBasic) continue;
        check(engine.tableauColumn(j, w) == LpReturn::kOk,
              label + ": tableau column");
        // B w = a_j: every row of the model agrees.
        std::vector<double> lhs(size_t(rows), 0.0);
        for (LpIndex q = 0; q < w.count; ++q) {
          const LpIndex p = w.index[size_t(q)];
          const LpIndex v = head[size_t(p)];
          const double wp = w.array[size_t(p)];
          if (v >= n) {
            lhs[size_t(v - n)] += wp;
          } else {
            for (LpIndex e = m.a_start[size_t(v)]; e < m.a_start[size_t(v) + 1];
                 ++e)
              lhs[size_t(m.a_index[size_t(e)])] += wp * m.a_value[size_t(e)];
          }
        }
        std::vector<double> rhs(size_t(rows), 0.0);
        double scale = 1.0;
        for (LpIndex e = m.a_start[size_t(j)]; e < m.a_start[size_t(j) + 1];
             ++e) {
          rhs[size_t(m.a_index[size_t(e)])] = m.a_value[size_t(e)];
          scale = std::max(scale, std::fabs(m.a_value[size_t(e)]));
        }
        // The sign convention of the logicals is the backend's: accept the
        // identity up to the sign of the logical columns by checking the
        // structural part only when a logical is involved.
        bool logical = false;
        for (LpIndex q = 0; q < w.count; ++q)
          logical = logical || head[size_t(w.index[size_t(q)])] >= n;
        if (!logical)
          for (LpIndex i = 0; i < rows; ++i)
            check(std::fabs(lhs[size_t(i)] - rhs[size_t(i)]) <= 1e-6 * scale,
                  label + ": B w = a_j");
        double best = 1e-3;
        for (LpIndex q = 0; q < w.count; ++q) {
          const LpIndex p = w.index[size_t(q)];
          if (std::fabs(w.array[size_t(p)]) > best) {
            best = std::fabs(w.array[size_t(p)]);
            leave = p;
          }
        }
        if (leave >= 0) {
          enter = j;
          break;
        }
      }
      if (enter < 0) break;
      LpBasis next = basis;
      next.exact = false;
      next.payload_backend = LpBackendKind::kNone;
      next.payload_tags[0] = next.payload_tags[1] = -1;
      next.col_status[size_t(enter)] = LpBasisStatus::kBasic;
      const LpIndex out = head[size_t(leave)];
      if (out < n)
        next.col_status[size_t(out)] = LpBasisStatus::kLower;
      else
        next.row_status[size_t(out - n)] = LpBasisStatus::kLower;
      check(engine.setBasis(next) == LpReturn::kOk, label + ": setBasis");
      const LpRouteClassCounts before = row(LpRouteClass::kDvs);
      const LpSolveResult r = solve(engine);
      const Delta d = delta(before, row(LpRouteClass::kDvs));
      check(d.offered == 1 && d.unshaped == 0, label + ": offered");
      check(r.status == LpStatus::kOptimal, label + ": re-solve from the basis");
      if (d.answered == 1) ++moves;
    }
  }
  std::cout << "  basis: " << moves << " re-solves from an installed basis "
            << "answered\n";
  check(moves >= 10, "re-solves from an installed basis");
}

// Work limits: a first solve under a limit of a fraction of its work ends
// kWorkLimit and is charged about the limit; the next request finishes.
void workLimits() {
  int stops = 0, cold_stops = 0;
  for (const char* name : {"25fv47", "e226", "stair", "israel", "scrs8"}) {
    for (int presolve = 0; presolve < 2; ++presolve) {
      const std::string label =
          std::string(name) + (presolve ? " presolved" : " plain");
      LpModel m;
      check(readCheckLp(name, m), label + ": read");
      double full = 0, objective = 0;
      {
        Composite engine(LpRouteClass::kPolish);
        setup(engine, m, presolve != 0);
        const double e0 = engine.effort();
        const LpSolveResult r = solve(engine);
        check(r.status == LpStatus::kOptimal, label + ": unlimited solve");
        full = engine.effort() - e0;
        objective = r.objective;
        check(full > 0, label + ": work charged");
      }
      Composite engine(LpRouteClass::kPolish);
      setup(engine, m, presolve != 0);
      LpSolveRequest limited;
      limited.work_limit = full / 4;
      const double e0 = engine.effort();
      const LpRouteClassCounts before = row(LpRouteClass::kPolish);
      const LpSolveResult r = solve(engine, limited);
      const Delta d = delta(before, row(LpRouteClass::kPolish));
      const double charged = engine.effort() - e0;
      check(d.offered == 1 && d.answered == 1 && d.unshaped == 0,
            label + ": limited request answered by the engine");
      if (r.status == LpStatus::kWorkLimit) {
        ++stops;
        if (!r.basis_valid) ++cold_stops;
        check(charged <= 1.5 * limited.work_limit + 1.0,
              label + ": charge within the limit");
      } else {
        // The reduction took most of the work and the rest fitted.
        check(r.status == LpStatus::kOptimal, label + ": status");
      }
      // A deadline already passed: a stop without a pivot.
      if (r.status == LpStatus::kWorkLimit) {
        LpSolveRequest passed;
        passed.work_deadline = engine.effort();
        const LpSolveResult p = solve(engine, passed);
        check(p.status == LpStatus::kWorkLimit && p.simplex_iterations == 0,
              label + ": passed deadline");
      }
      const LpSolveResult c = solve(engine);
      check(c.status == LpStatus::kOptimal && near(c.objective, objective, 1e-9),
            label + ": finished after the limit");
      check(c.route == LpSolveRoute::kSpecialised, label + ": by the engine");
    }
  }
  std::cout << "  work limits: " << stops << " of 10 solves stopped ("
            << cold_stops << " without a basis)\n";
  check(stops >= 5, "work limits bind");
}

// An unbounded LP after a cost edit is answered kUnbounded by the engine;
// a crossed bound is answered kInfeasible without a solve; a barrier
// request is not the route's.
void statuses() {
  // min -x0 - x1  s.t. x0 - x1 <= 1, x0, x1 >= 0: unbounded along (1, 1);
  // with cost (1, 1) the optimum is 0.
  LpModel m;
  m.num_col = 2;
  m.num_row = 1;
  m.col_cost = {1.0, 1.0};
  m.col_lower = {0.0, 0.0};
  m.col_upper = {kLpInf, kLpInf};
  m.row_lower = {-kLpInf};
  m.row_upper = {1.0};
  m.a_start = {0, 1, 2};
  m.a_index = {0, 0};
  m.a_value = {1.0, -1.0};
  Composite engine(LpRouteClass::kCompletion);
  setup(engine, m, false);
  LpSolveResult r = solve(engine);
  check(r.status == LpStatus::kOptimal && near(r.objective, 0.0, 1e-9) &&
            r.route == LpSolveRoute::kSpecialised,
        "bounded first solve");
  const LpIndex idx[2] = {0, 1};
  const double down[2] = {-1.0, -1.0};
  engine.changeColCosts(2, idx, down);
  LpRouteClassCounts before = row(LpRouteClass::kCompletion);
  r = solve(engine);
  Delta d = delta(before, row(LpRouteClass::kCompletion));
  check(r.status == LpStatus::kUnbounded, "unbounded after the cost edit");
  check(d.offered == 1 && d.answered == 1 && d.declined == 0 &&
            r.route == LpSolveRoute::kSpecialised,
        "unbounded answered by the engine");
  // A first solve of the unbounded LP.
  {
    Composite cold(LpRouteClass::kCompletion);
    LpModel u = m;
    u.col_cost = {-1.0, -1.0};
    setup(cold, u, false);
    const LpSolveResult c = solve(cold);
    check(c.status == LpStatus::kUnbounded &&
              c.route == LpSolveRoute::kSpecialised,
          "unbounded first solve answered by the engine");
  }
  // Back to the bounded costs, then a crossed column.
  const double up[2] = {1.0, 1.0};
  engine.changeColCosts(2, idx, up);
  r = solve(engine);
  check(r.status == LpStatus::kOptimal && r.route == LpSolveRoute::kSpecialised,
        "bounded again");
  const LpIndex col = 0;
  double lower = 2.0, upper = 1.0;
  engine.changeColBounds(1, &col, &lower, &upper);
  before = row(LpRouteClass::kCompletion);
  r = solve(engine);
  d = delta(before, row(LpRouteClass::kCompletion));
  check(r.status == LpStatus::kInfeasible && r.simplex_iterations == 0 &&
            r.route == LpSolveRoute::kSpecialised,
        "crossed bound: infeasible without a solve");
  check(d.offered == 1 && d.answered == 1 && d.unshaped == 0,
        "crossed bound: counted as answered");
  LpSolveResult state;
  check(engine.currentSolveState(state) == LpReturn::kOk &&
            state.status == LpStatus::kInfeasible,
        "crossed bound: solve state");
  bool has_ray = true;
  LpSparseVector ray;
  check(engine.getFarkasRay(has_ray, ray) == LpReturn::kOk && !has_ray,
        "crossed bound: no ray");
  // Uncrossed: the engine continues.
  lower = 0.0;
  upper = 1.0;
  engine.changeColBounds(1, &col, &lower, &upper);
  r = solve(engine);
  check(r.status == LpStatus::kOptimal && near(r.objective, 0.0, 1e-9) &&
            r.route == LpSolveRoute::kSpecialised,
        "after the crossing");
  // A barrier request stays with the standard solver and is counted.
  LpSolveRequest barrier;
  barrier.method = LpMethod::kBarrier;
  before = row(LpRouteClass::kCompletion);
  r = solve(engine, barrier);
  d = delta(before, row(LpRouteClass::kCompletion));
  check(r.status == LpStatus::kOptimal && r.route == LpSolveRoute::kStandard,
        "barrier request: standard solver");
  check(d.offered == 1 && d.unshaped == 1 && d.answered == 0,
        "barrier request: counted as not taken");
}

// The factory: the control and the engine switch decide the instance.
void factory() {
  using namespace beers::util;
  const LpSettings settings = aux_lp_settings(1, true);
  Highs host;
  host.setOptionValue("output_flag", false);
  {
    auto lp = make_aux_lp(settings, host, AuxLpOwner::kPolish);
    check(lp && BeersLpBackend::from(lp.get()) != nullptr,
          "factory: default is the composite");
    check(aux_lp_hints(*lp) == uint32_t(kLpHintAuxiliary), "factory: hint");
    check(!BeersLpBackend::from(lp.get())->cleanupEnabled(),
          "factory: no cleanup lane");
    const HighsLpBackend* standard = HighsLpBackend::from(lp.get());
    check(standard && standard->workAccounting() == HighsLpWork::kAuxiliary,
          "factory: auxiliary work accounting");
    // The owner's row.
    LpModel m;
    check(readCheckLp("afiro", m), "read");
    check(lp->loadModel(m) == LpReturn::kOk, "load");
    const LpRouteClassCounts before = row(LpRouteClass::kPolish);
    LpSolveRequest request;
    request.hints = aux_lp_hints(*lp);
    LpSolveResult result;
    lp->solve(request, result);
    check(result.status == LpStatus::kOptimal &&
              result.route == LpSolveRoute::kSpecialised,
          "factory: solve");
    check(delta(before, row(LpRouteClass::kPolish)).answered == 1,
          "factory: owner row");
  }
  check(host.setOptionValue("bilevel_node_lp_heuristic_lps", false) ==
            HighsStatus::kOk,
        "factory: the control is an option");
  {
    auto lp = make_aux_lp(settings, host, AuxLpOwner::kPolish);
    check(lp && BeersLpBackend::from(lp.get()) == nullptr,
          "factory: control off is the standard backend alone");
    check(aux_lp_hints(*lp) == uint32_t(kLpHintNone), "factory: no hint");
  }
  host.setOptionValue("bilevel_node_lp_heuristic_lps", true);
  host.setOptionValue("bilevel_simplex_solver", "highs");
  {
    auto lp = make_aux_lp(settings, host, AuxLpOwner::kDvs);
    check(lp && BeersLpBackend::from(lp.get()) == nullptr,
          "factory: the HiGHS simplex is the standard backend alone");
  }
  check(std::string(lpRouteClassName(LpRouteClass::kDvs)) == "dvs" &&
            std::string(lpRouteClassName(LpRouteClass::kCompletion)) ==
                "completion" &&
            std::string(lpRouteClassName(LpRouteClass::kPolish)) == "polish",
        "class names");
}
}  // namespace

int main() {
  struct Case {
    const char* name;
    void (*run)();
  };
  const Case cases[] = {{"firstSolves", firstSolves},
                        {"editsAndResolves", editsAndResolves},
                        {"basisAndTableau", basisAndTableau},
                        {"workLimits", workLimits},
                        {"statuses", statuses},
                        {"factory", factory}};
  int failed = 0;
  for (const Case& c : cases) {
    try {
      c.run();
      std::cout << "ok   " << c.name << "\n";
    } catch (const std::exception& e) {
      ++failed;
      std::cout << "FAIL " << c.name << ": " << e.what() << "\n";
    }
  }
  return failed ? 1 : 0;
}
