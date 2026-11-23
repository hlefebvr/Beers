// Tests of the auxiliary LPs of the model build on the node-LP engine
// composite (kLpHintAuxiliary): the Kelley LP of the strategy-value root
// cuts (bilevel_node_lp_strategy_cut_lps).  Each case runs the request
// sequence of its site on the engine and on the standard solver and
// compares the answers, and checks the factory's control and the tally
// row of the owner.
// Available under the MIT License; see LICENSE.
#include <algorithm>
#include <cmath>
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
  check(lp.solve(r, result) != LpReturn::kError, "solve call");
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
  controls.bilevel_node_lp_engine = false;
  {
    auto lp = make_aux_lp(settings, controls, AuxLpOwner::kStrategyCuts);
    check(lp && BeersLpBackend::from(lp.get()) == nullptr,
          "factory: engine off is the standard backend alone");
  }
  Highs host;
  host.setOptionValue("output_flag", false);
  check(host.setOptionValue("bilevel_node_lp_strategy_cut_lps", false) ==
            HighsStatus::kOk,
        "factory: the control is an option");
  check(std::string(lpRouteClassName(LpRouteClass::kStrategyCuts)) ==
            "strategy cuts",
        "class name");
}
}  // namespace

int main() {
  struct Case {
    const char* name;
    void (*run)();
  };
  const Case cases[] = {{"strategyCuts", strategyCuts}, {"factory", factory}};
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
