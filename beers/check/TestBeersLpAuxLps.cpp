// Tests of the auxiliary LPs of the model build on the node-LP engine
// composite (kLpHintAuxiliary): the Kelley LP of the strategy-value root
// cuts (bilevel_node_lp_strategy_cut_lps), the direction LP of the
// follower unboundedness check (bilevel_node_lp_follower_check) and the
// dual completion LP of the user-heuristic services
// (bilevel_node_lp_user_duals).  Each
// case runs the request sequence of its site on the engine and on the
// standard solver and compares the answers, and checks the factory's
// control and the tally row of the owner.
// Available under the MIT License; see LICENSE.
#include <algorithm>
#include <cmath>
#include <future>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "Highs.h"
#include "beers/core/feature_controls.h"
#include "beers/data/aux_lp.h"
#include "beers/lp_iface/BeersLpBackend.h"
#include "beers/lp_iface/HighsLpBackend.h"
#include "beers/lp_iface/LpRouteTally.h"

namespace {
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
bool near(double a, double b, double tolerance) {
  return std::fabs(a - b) <= tolerance * std::max(1.0, std::fabs(b));
}
LpRouteClassCounts row(LpRouteClass cls) {
  LpRouteCounts counts;
  lpRouteTallyRead(counts);
  return counts.cls[int(cls)];
}
struct Delta {
  int64_t offered, answered, declined, unshaped;
};
Delta delta(const LpRouteClassCounts& a, const LpRouteClassCounts& b) {
  return {b.offered - a.offered, b.answered - a.answered,
          b.declined - a.declined, b.unshaped - a.unshaped};
}
LpSolveResult solve(LpSolverInterface& lp, LpSolveRequest r) {
  r.hints = beers::util::aux_lp_hints(lp);
  LpSolveResult result;
  // A declined request comes back unanswered with call status kError.
  check(lp.solve(r, result) != LpReturn::kError ||
            result.route == LpSolveRoute::kDeclined,
        "solve call");
  return result;
}

// The Kelley closure: the HPR loaded once (presolve off), a first solve
// from no basis, then rounds that append rows cutting off the current
// point and re-solve under the closure's work deadline.  The engine and
// the standard solver get the same rows (cut at the standard solver's
// point) and must agree on every status and objective.
void strategyCuts() {
  using namespace beers::util;
  beers::core::FeatureControlFields on;
  beers::core::FeatureControlFields off;
  off.bilevel_node_lp_strategy_cut_lps = false;
  int rounds = 0, answered = 0;
  for (const char* name : {"afiro", "adlittle", "sctest", "e226", "israel",
                           "scrs8", "25fv47", "stair", "shell"}) {
    LpModel m;
    check(readCheckLp(name, m), std::string(name) + ": read");
    const LpSettings settings = aux_lp_settings(1, /*presolve_off=*/true);
    auto engine = make_aux_lp(settings, on, AuxLpOwner::kStrategyCuts);
    auto reference = make_aux_lp(settings, off, AuxLpOwner::kStrategyCuts);
    check(engine && BeersLpBackend::from(engine.get()) &&
              aux_lp_hints(*engine) == uint32_t(kLpHintAuxiliary),
          std::string(name) + ": routed instance");
    check(reference && !BeersLpBackend::from(reference.get()) &&
              aux_lp_hints(*reference) == uint32_t(kLpHintNone),
          std::string(name) + ": standard instance");
    check(engine->loadModel(m) == LpReturn::kOk &&
              reference->loadModel(m) == LpReturn::kOk,
          std::string(name) + ": load");
    const LpIndex n = m.num_col;
    for (int round = 0; round < 12; ++round) {
      const std::string label =
          std::string(name) + " round " + std::to_string(round);
      LpSolveRequest request;
      // The closure's work deadline: generous, as at the site.
      request.work_deadline = engine->effort() + 1e12;
      const LpRouteClassCounts before = row(LpRouteClass::kStrategyCuts);
      const LpSolveResult a = solve(*engine, request);
      const Delta d = delta(before, row(LpRouteClass::kStrategyCuts));
      LpSolveRequest plain;
      plain.work_deadline = reference->effort() + 1e12;
      const LpSolveResult b = solve(*reference, plain);
      check(d.offered == 1 && d.unshaped == 0, label + ": offered");
      // The rows of the sequence may make an LP that the standard solver
      // cannot settle (kUnknown): the sequence ends there.
      if (b.status == LpStatus::kUnknown) break;
      check(a.status == b.status, label + ": status");
      ++rounds;
      if (d.answered == 1 && a.route == LpSolveRoute::kSpecialised)
        ++answered;
      if (a.status != LpStatus::kOptimal) break;
      check(near(a.objective, b.objective, 1e-7), label + ": objective");
      check(near(engine->objectiveValue(), a.objective, 1e-9),
            label + ": objective read");
      // A cut at the standard point: the column with the largest move
      // from its lower bound is moved a quarter of the way back.
      const std::vector<double>& x = reference->colValues();
      LpIndex pick = -1;
      double gap = 1e-6;
      for (LpIndex j = 0; j < n; ++j) {
        const double lb = m.col_lower[size_t(j)];
        if (!std::isfinite(lb)) continue;
        if (x[size_t(j)] - lb > gap) {
          gap = x[size_t(j)] - lb;
          pick = j;
        }
      }
      if (pick < 0) break;
      const double cut = x[size_t(pick)] - 0.25 * gap;
      const double one = 1.0;
      aux_lp_add_constr(*engine, 1, &pick, &one, '<', cut);
      aux_lp_add_constr(*reference, 1, &pick, &one, '<', cut);
    }
  }
  std::cout << "  strategy cuts: " << answered << " of " << rounds
            << " Kelley solves answered by the engine\n";
  check(answered == rounds && rounds >= 40, "Kelley solves answered");
}

// The direction LP of the follower unboundedness check: the recession cone
// of an LP (every finite row side and column bound moved to 0, an infinite
// bound replaced by -1 or 1) maximised over the box, presolve on, dual
// simplex, `threads` fixed; and LPs over bounds alone (no rows), bounded
// and unbounded.  The engine (make_owned_lp with the control on) and the
// standard solver (control off) must agree on status, objective and the
// optimal values' objective.
void followerCheck() {
  using namespace beers::util;
  beers::core::FeatureControlFields on;
  beers::core::FeatureControlFields off;
  off.bilevel_node_lp_follower_check = false;
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.presolve = LpToggle::kOn;
  settings.method = LpMethod::kDualSimplex;
  settings.threads = LpThreads::kFixed;
  settings.num_threads = 1;
  std::vector<LpModel> models;
  for (const char* name : {"afiro", "adlittle", "sctest", "e226", "israel",
                           "scrs8", "25fv47", "stair", "shell", "standata",
                           "refinery"}) {
    LpModel m;
    check(readCheckLp(name, m), std::string(name) + ": read");
    m.sense = LpSense::kMaximize;
    for (LpIndex j = 0; j < m.num_col; ++j) {
      const bool lower = std::isfinite(m.col_lower[size_t(j)]) &&
                         m.col_lower[size_t(j)] > -kLpInf;
      const bool upper = std::isfinite(m.col_upper[size_t(j)]) &&
                         m.col_upper[size_t(j)] < kLpInf;
      m.col_lower[size_t(j)] = lower ? 0.0 : -1.0;
      m.col_upper[size_t(j)] = upper ? 0.0 : 1.0;
    }
    for (LpIndex i = 0; i < m.num_row; ++i) {
      if (m.row_lower[size_t(i)] > -kLpInf) m.row_lower[size_t(i)] = 0.0;
      if (m.row_upper[size_t(i)] < kLpInf) m.row_upper[size_t(i)] = 0.0;
    }
    models.push_back(m);
  }
  // Over bounds alone: one bounded, one unbounded (a free column with a
  // cost), one with a zero-cost free column.
  for (int variant = 0; variant < 3; ++variant) {
    LpModel m;
    m.sense = LpSense::kMaximize;
    m.num_col = 4;
    m.num_row = 0;
    m.col_cost = {1.0, -2.0, 0.5, variant == 2 ? 0.0 : 3.0};
    m.col_lower = {0.0, -1.0, -1.0, variant == 0 ? -1.0 : -kLpInf};
    m.col_upper = {1.0, 0.0, 1.0, variant == 0 ? 1.0 : kLpInf};
    m.a_start = {0, 0, 0, 0, 0};
    models.push_back(m);
  }
  int answered = 0, solves = 0;
  for (size_t k = 0; k < models.size(); ++k) {
    const std::string label = "model " + std::to_string(k);
    auto engine = make_owned_lp(on, AuxLpOwner::kFollowerCheck);
    auto reference = make_owned_lp(off, AuxLpOwner::kFollowerCheck);
    check(engine && BeersLpBackend::from(engine.get()) &&
              reference && !BeersLpBackend::from(reference.get()),
          label + ": instances");
    check(engine->configure(settings) != LpReturn::kError &&
              reference->configure(settings) != LpReturn::kError,
          label + ": configure");
    check(engine->loadModel(models[k]) == LpReturn::kOk &&
              reference->loadModel(models[k]) == LpReturn::kOk,
          label + ": load");
    const LpRouteClassCounts before = row(LpRouteClass::kFollowerCheck);
    const LpSolveResult a = solve(*engine, LpSolveRequest());
    const Delta d = delta(before, row(LpRouteClass::kFollowerCheck));
    const LpSolveResult b = solve(*reference, LpSolveRequest());
    ++solves;
    check(d.offered == 1 && d.unshaped == 0, label + ": offered");
    if (d.answered == 1 && a.route == LpSolveRoute::kSpecialised) ++answered;
    const bool unbounded = a.status == LpStatus::kUnbounded ||
                           a.status == LpStatus::kUnboundedOrInfeasible;
    check(a.status == b.status ||
              (unbounded && (b.status == LpStatus::kUnbounded ||
                             b.status == LpStatus::kUnboundedOrInfeasible)),
          label + ": status");
    if (a.status != LpStatus::kOptimal) continue;
    check(near(a.objective, b.objective, 1e-7), label + ": objective");
    // The values the check certifies give the answer's objective.
    check(engine->primalValuesValid(), label + ": values");
    double value = models[k].offset;
    const std::vector<double>& x = engine->colValues();
    for (LpIndex j = 0; j < models[k].num_col; ++j)
      value += models[k].col_cost[size_t(j)] * x[size_t(j)];
    check(near(value, a.objective, 1e-7), label + ": objective of the values");
  }
  std::cout << "  follower check: " << answered << " of " << solves
            << " direction LPs answered by the engine\n";
  check(answered == solves, "direction LPs answered");
}

// The dual completion LP of the user-heuristic services: the LP with its
// costs zeroed, loaded once (auxiliary preset, one thread, presolve off);
// every completion sets the bounds of every column (a block of columns
// fixed at a point, the rest at their box, some pinned at 0) and solves
// once on a thread of its own, under a work limit.  The engine and the
// standard solver must agree on every status; an Optimal answer's values
// keep the fixed columns and the rows.
void userDuals() {
  using namespace beers::util;
  Highs on, off;
  on.setOptionValue("output_flag", false);
  off.setOptionValue("output_flag", false);
  check(off.setOptionValue("bilevel_node_lp_user_duals", false) ==
            HighsStatus::kOk,
        "user duals: the control is an option");
  int answered = 0, solves = 0, optimal = 0;
  for (const char* name : {"afiro", "adlittle", "sctest", "e226", "israel",
                           "scrs8", "stair", "shell", "standata"}) {
    LpModel m;
    check(readCheckLp(name, m), std::string(name) + ": read");
    // The points to fix: the LP's optimum, then points moved off it.
    Highs h;
    h.setOptionValue("output_flag", false);
    h.readModel(std::string(BEERS_CHECK_LP_DIR) + "/" + name + ".mps");
    h.run();
    const std::vector<double> x0 = h.getSolution().col_value;
    LpModel z = m;
    std::fill(z.col_cost.begin(), z.col_cost.end(), 0.0);
    z.offset = 0.0;
    const LpSettings settings = aux_lp_settings(1, /*presolve_off=*/true);
    auto engine = make_aux_lp(settings, on, AuxLpOwner::kUserDuals);
    auto reference = make_aux_lp(settings, off, AuxLpOwner::kUserDuals);
    check(engine && BeersLpBackend::from(engine.get()) && reference &&
              !BeersLpBackend::from(reference.get()),
          std::string(name) + ": instances");
    check(engine->loadModel(z) == LpReturn::kOk &&
              reference->loadModel(z) == LpReturn::kOk,
          std::string(name) + ": load");
    const LpIndex n = z.num_col;
    for (int round = 0; round < 6; ++round) {
      const std::string label =
          std::string(name) + " completion " + std::to_string(round);
      std::vector<double> lb(z.col_lower), ub(z.col_upper);
      // A block of columns fixed at the point (the first third; a sixth in
      // round 1; rounds 4+: the point moved by 1 %, which may leave no
      // completion); in rounds 2 and 5 every other column at 0 in the
      // point pinned at 0, as the services pin multipliers of slack sides.
      const LpIndex fixed = round == 1 ? n / 6 : n / 3;
      for (LpIndex j = 0; j < n; ++j) {
        if (j < fixed) {
          const double v = x0[size_t(j)] * (round >= 4 ? 1.01 : 1.0);
          lb[size_t(j)] = ub[size_t(j)] = v;
        } else if ((round == 2 || round == 5) && x0[size_t(j)] == 0.0 &&
                   lb[size_t(j)] <= 0 && ub[size_t(j)] >= 0) {
          lb[size_t(j)] = ub[size_t(j)] = 0.0;
        }
      }
      LpSolveResult a, b;
      const LpRouteClassCounts before = row(LpRouteClass::kUserDuals);
      for (int arm = 0; arm < 2; ++arm) {
        LpSolverInterface* lp = arm == 0 ? engine.get() : reference.get();
        check(lp->changeColBoundsRange(0, n - 1, lb.data(), ub.data()) ==
                  LpReturn::kOk,
              label + ": bounds");
        LpSolveRequest request;
        request.hints = aux_lp_hints(*lp);
        request.work_limit = 1e9;
        request.time_limit = 60;
        // Odd rounds start cold, as the repair LP re-solves a warm solve
        // without an optimum: the engine answers that request as well.
        request.start = round % 2 ? LpStart::kCold : LpStart::kWarm;
        LpSolveResult& result = arm == 0 ? a : b;
        result.status = LpStatus::kError;
        // On a thread of its own, as the services solve it.
        auto fut = std::async(std::launch::async, [lp, &request, &result] {
          lp->solve(request, result);
        });
        fut.get();
      }
      const Delta d = delta(before, row(LpRouteClass::kUserDuals));
      ++solves;
      check(d.offered == 1 && d.unshaped == 0, label + ": offered");
      if (d.answered == 1 && a.route == LpSolveRoute::kSpecialised)
        ++answered;
      check(a.status == b.status, label + ": status");
      if (a.status != LpStatus::kOptimal) continue;
      ++optimal;
      const std::vector<double>& x = engine->colValues();
      // A fixed column the solve made basic carries the residual of its
      // row solve (as on the standard solver).
      for (LpIndex j = 0; j < fixed; ++j)
        check(near(x[size_t(j)], lb[size_t(j)], 1e-9),
              label + ": fixed column kept");
      const std::vector<double>& r = engine->rowValues();
      for (LpIndex i = 0; i < z.num_row; ++i)
        check(r[size_t(i)] >= z.row_lower[size_t(i)] -
                                  1e-6 * std::max(1.0, std::fabs(z.row_lower[size_t(i)])) &&
                  r[size_t(i)] <= z.row_upper[size_t(i)] +
                                      1e-6 * std::max(1.0, std::fabs(z.row_upper[size_t(i)])),
              label + ": rows hold");
    }
  }
  std::cout << "  user duals: " << answered << " of " << solves
            << " completions answered by the engine (" << optimal
            << " optimal)\n";
  check(answered == solves && optimal >= 15, "completions answered");
  check(std::string(lpRouteClassName(LpRouteClass::kUserDuals)) ==
            "user duals",
        "user duals class name");
}

// The factory: the owner's control and the engine switch decide the
// instance; the class name of the tally row.
void factory() {
  using namespace beers::util;
  const LpSettings settings = aux_lp_settings(1, true);
  beers::core::FeatureControlFields controls;
  {
    auto lp = make_aux_lp(settings, controls, AuxLpOwner::kStrategyCuts);
    check(lp && BeersLpBackend::from(lp.get()) != nullptr &&
              !BeersLpBackend::from(lp.get())->cleanupEnabled(),
          "factory: default is the composite without the cleanup lane");
    const HighsLpBackend* standard = HighsLpBackend::from(lp.get());
    check(standard && standard->workAccounting() == HighsLpWork::kAuxiliary,
          "factory: auxiliary work accounting");
    // The heuristic control does not route this owner's LP.
    controls.bilevel_node_lp_heuristic_lps = false;
    auto still = make_aux_lp(settings, controls, AuxLpOwner::kStrategyCuts);
    check(still && BeersLpBackend::from(still.get()) != nullptr,
          "factory: the owner's control alone decides");
    controls.bilevel_node_lp_heuristic_lps = true;
  }
  controls.bilevel_node_lp_strategy_cut_lps = false;
  {
    auto lp = make_aux_lp(settings, controls, AuxLpOwner::kStrategyCuts);
    check(lp && BeersLpBackend::from(lp.get()) == nullptr &&
              aux_lp_hints(*lp) == uint32_t(kLpHintNone),
          "factory: control off is the standard backend alone");
    auto dvs = make_aux_lp(settings, controls, AuxLpOwner::kDvs);
    check(dvs && BeersLpBackend::from(dvs.get()) != nullptr,
          "factory: the heuristic LPs keep their own control");
  }
  controls.bilevel_node_lp_strategy_cut_lps = true;
  controls.bilevel_simplex_solver = "highs";
  {
    auto lp = make_aux_lp(settings, controls, AuxLpOwner::kStrategyCuts);
    check(lp && BeersLpBackend::from(lp.get()) == nullptr,
          "factory: the HiGHS simplex is the standard backend alone");
  }
  Highs host;
  host.setOptionValue("output_flag", false);
  check(host.setOptionValue("bilevel_node_lp_strategy_cut_lps", false) ==
            HighsStatus::kOk,
        "factory: the control is an option");
  check(std::string(lpRouteClassName(LpRouteClass::kStrategyCuts)) ==
            "strategy cuts",
        "class name");
  // The follower check's factory instance: unconfigured, routed by its own
  // control.
  beers::core::FeatureControlFields defaults;
  {
    auto lp = make_owned_lp(defaults, AuxLpOwner::kFollowerCheck);
    check(lp && BeersLpBackend::from(lp.get()) != nullptr &&
              aux_lp_hints(*lp) == uint32_t(kLpHintAuxiliary),
          "factory: the follower check's LP is the composite");
    const HighsLpBackend* standard = HighsLpBackend::from(lp.get());
    check(standard && standard->workAccounting() != HighsLpWork::kAuxiliary,
          "factory: the follower check's LP keeps the backend's accounting");
  }
  defaults.bilevel_node_lp_follower_check = false;
  {
    auto lp = make_owned_lp(defaults, AuxLpOwner::kFollowerCheck);
    check(lp && BeersLpBackend::from(lp.get()) == nullptr &&
              aux_lp_hints(*lp) == uint32_t(kLpHintNone),
          "factory: follower check control off");
  }
  check(host.setOptionValue("bilevel_node_lp_follower_check", false) ==
            HighsStatus::kOk,
        "factory: the follower check control is an option");
  check(std::string(lpRouteClassName(LpRouteClass::kFollowerCheck)) ==
            "follower check",
        "follower check class name");
}
}  // namespace

int main() {
  struct Case {
    const char* name;
    void (*run)();
  };
  const Case cases[] = {{"strategyCuts", strategyCuts},
                        {"followerCheck", followerCheck},
                        {"userDuals", userDuals},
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
