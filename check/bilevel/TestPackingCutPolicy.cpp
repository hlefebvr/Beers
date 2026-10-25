#include <bilevel/core/packing_cut_policy.h>
#include <cstdlib>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include "TestUtil.hpp"

namespace policy = highs::bilevel::core::packing_cut_policy;
namespace util = highs::bilevel::util;
using hbs_test::check;
namespace {
const char* const names[] = {
  "HBS_VECTOR_PRICE_BOUND", "HBS_VECTOR_PRICE_PRIMAL",
  "HBS_VECTOR_PRICE_COMPACT", "HBS_VECTOR_PRICE_SECONDS",
  "HBS_VECTOR_PRICE_WORK_SCALE"
};
struct Environment {
  std::vector<std::pair<bool, std::string>> saved;
  Environment() {
    for (const char* name : names) {
      const char* value = std::getenv(name);
      saved.emplace_back(value != nullptr, value ? value : "");
      unsetenv(name);
    }
  }
  ~Environment() {
    for (int i = 0; i < 5; ++i)
      if (saved[i].first) setenv(names[i], saved[i].second.c_str(), 1);
      else unsetenv(names[i]);
  }
};
void clear() { for (const char* name : names) unsetenv(name); }
util::InstanceData packing(int resources, int budgets = 2, bool binary = false) {
  util::InstanceData raw;
  constexpr int n = 3;
  raw.ul_num_primal_vars = raw.ll_num_primal_vars = n;
  raw.num_primal_vars = 2*n;
  raw.ul_num_primal_constraints = budgets;
  raw.ll_num_primal_constraints = resources+n;
  raw.num_primal_constraints = budgets+resources+n;
  raw.constraint_sense.assign(raw.num_primal_constraints, '<');
  raw.primal_vars.resize(2*n);
  for (int r = 0; r < budgets; ++r) {
    // Loader-normalized leader budget: -w'x >= -capacity.
    raw.constraint_sense[r] = '>';
    raw.a.add_entry(r, -(2.+r));
    for (int j = 0; j < n; ++j)
      raw.A.add_entry(j, r, -(1.+j+r));
  }
  for (int r = 0; r < resources; ++r) {
    raw.b.add_entry(budgets+r, 2.+r);
    for (int j = 0; j < n; ++j)
      raw.D.add_entry(n+j, budgets+r, 1.+j+r);
  }
  for (int j = 0; j < n; ++j) {
    raw.primal_vars.add_entry(j, 0., 1., binary ? 'B' : 'C', "x"+std::to_string(j));
    raw.primal_vars.add_entry(n+j, 0., std::numeric_limits<double>::infinity(), 'C', "y"+std::to_string(j));
    raw.du.add_entry(n+j, 3.-j);
    raw.dl.add_entry(n+j, 3.-j);
    const int gate = budgets+resources+j;
    raw.C.add_entry((j+1)%n, gate, 1.);
    raw.D.add_entry(n+j, gate, 1.);
    raw.b.add_entry(gate, 1.);
  }
  return raw;
}
std::string snapshot(const util::InstanceData& raw) {
  std::ostringstream s;
  s.precision(17);
  s << raw.num_primal_vars << ',' << raw.ul_num_primal_vars << ','
    << raw.ll_num_primal_vars << ',' << raw.num_primal_constraints << ','
    << raw.ul_num_primal_constraints << ',' << raw.ll_num_primal_constraints
    << ',' << raw.ul_obj_const << ',' << raw.ll_obj_sense;
  for (const auto* matrix : {&raw.Hu,&raw.Gu,&raw.A,&raw.B,&raw.Hl,&raw.Gl,&raw.C,&raw.D})
    for (int i = 0; i < matrix->num_nonzeros(); ++i)
      s << 'm' << matrix->col(i) << ',' << matrix->row(i) << ',' << matrix->value(i);
  for (const auto* vector : {&raw.cu,&raw.du,&raw.a,&raw.cl,&raw.dl,&raw.b})
    for (int i = 0; i < vector->num_nonzeros(); ++i)
      s << 'v' << vector->index(i) << ',' << vector->value(i);
  for (int j = 0; j < raw.primal_vars.size(); ++j)
    s << raw.primal_vars.lb(j) << ',' << raw.primal_vars.ub(j) << ','
      << raw.primal_vars.type(j) << ',' << raw.primal_vars.name(j);
  for (char sense : raw.constraint_sense) s << sense;
  return s.str();
}
}
int main() {
  Environment restore;
  for (int resources : {2,4,5,15}) {
    const auto raw = packing(resources);
    const auto before = snapshot(raw);
    const auto p = policy::resolve_price(raw, true);
    check(p.matched && p.resources == resources && p.budgets == 2,
          "strict detector recognizes synthetic "+std::to_string(resources)+" resource packing with mapped gates");
    check(snapshot(raw) == before, "policy preserves all raw coefficients, bounds, types, names and sizes");
    if (resources == 2)
      check(p.row && !p.primal && !p.compact && p.automatic && p.seconds == 10. && p.work_scale == 1,
            "two-resource automatic row-only policy is preserved");
    if (resources == 4)
      check(p.row && p.primal && !p.compact && p.automatic && p.seconds == 30. && p.work_scale == 1,
            "four-resource automatic LP-LP policy uses original price and cached primal at30s");
    if (resources == 5)
      check(p.row && p.primal && p.compact && p.automatic && p.seconds == 60. && p.work_scale == 10,
            "five-resource automatic LP-LP policy uses compact price and cached primal at60s/work10");
    if (resources == 15)
      check(!p.row && !p.primal && !p.automatic,
            "experimental fifteen-resource class remains automatic-off");
    const auto mip = policy::resolve_price(raw, false);
    check(mip.matched && mip.row == (resources == 2) && !mip.primal,
          "MIP-LP preserves only existing two-resource automatic lower-bound activation");
  }

  const auto four = packing(4);
  const auto five = packing(5);
  setenv(names[0], "0", 1);
  auto p = policy::resolve_price(five, true);
  check(!p.row && !p.primal && !p.matched && p.resources == 0,
        "explicit parent-off with no primal request returns before structure detection");
  setenv(names[1], "false", 1);
  setenv(names[2], "1", 1); setenv(names[3], "60", 1); setenv(names[4], "10", 1);
  p = policy::resolve_price(five, true);
  check(!p.row && !p.primal && !p.matched,
        "explicit parent/primal off cannot be reactivated by child effort settings");
  clear(); setenv(names[0], "0", 1); setenv(names[1], "1", 1);
  p = policy::resolve_price(five, true);
  check(!p.row && p.primal && !p.automatic && p.matched && !p.compact && p.seconds == 10. && p.work_scale == 1,
        "explicit primal-only ablation retains legacy effort instead of higher-resource automatic settings");
  clear(); setenv(names[0], "1", 1);
  p = policy::resolve_price(five, true);
  check(p.row && !p.primal && !p.automatic && !p.compact && p.seconds == 10. && p.work_scale == 1,
        "explicit parent-on remains legacy row-only when primal is unset");
  const auto manual_mip = policy::resolve_price(five, false);
  check(manual_mip.row && !manual_mip.primal && !manual_mip.automatic,
        "manual broad price lower-bound request remains available in MIP-LP");
  setenv(names[1], "1", 1);
  p = policy::resolve_price(five, false);
  check(p.row && p.primal,
        "manual MIP-LP primal request is retained for the producer's existing target-type refusal");

  clear(); setenv(names[1], "0", 1);
  p = policy::resolve_price(four, true);
  check(p.row && !p.primal && p.automatic && p.seconds == 30.,
        "explicit primal-off disables automatic cached primal without disabling four-resource row");
  p = policy::resolve_price(five, true);
  check(p.row && !p.primal && p.compact && p.seconds == 60. && p.work_scale == 10,
        "explicit primal-off also preserves five-resource automatic row and effort");
  clear(); setenv(names[1], "1", 1);
  p = policy::resolve_price(five, true);
  check(p.row && p.primal && p.automatic && p.compact && p.seconds == 60. && p.work_scale == 10,
        "explicit primal-on agrees with an automatic row policy without replacing its effort preset");
  p = policy::resolve_price(packing(15), true);
  check(!p.row && p.primal && !p.automatic && !p.compact && p.seconds == 10. && p.work_scale == 1,
        "explicit primal-on in an unsupported automatic resource class remains legacy primal-only");
  clear(); setenv(names[2], "0", 1); setenv(names[3], "7.5", 1); setenv(names[4], "3", 1);
  p = policy::resolve_price(five, true);
  check(p.row && p.primal && !p.compact && p.seconds == 7.5 && p.work_scale == 3,
        "explicit child effort settings override higher-resource automatic defaults");
  setenv(names[2], "yes", 1); setenv(names[3], "999", 1); setenv(names[4], "999", 1);
  p = policy::resolve_price(four, true);
  check(p.compact && p.seconds == 60. && p.work_scale == 10,
        "child parsing retains existing on-word and effort-cap semantics");
  setenv(names[3], "nan", 1); setenv(names[4], "1.5", 1);
  p = policy::resolve_price(five, true);
  check(p.seconds == 10. && p.work_scale == 1,
        "explicit invalid child values use existing helper fallbacks rather than automatic defaults");
  setenv(names[3], "off", 1);
  p = policy::resolve_price(five, true);
  check(p.seconds == 0., "explicit zero child allowance remains zero for the producer's no-work guard");

  clear();
  auto invalid = packing(5); invalid.cu.add_entry(0, 1.);
  p = policy::resolve_price(invalid, true);
  check(!p.matched && !p.row && !p.primal && !p.automatic,
        "strict non-zero-sum nonmatch cannot activate automatic rows or primal work");
  setenv(names[0], "1", 1); setenv(names[1], "1", 1);
  p = policy::resolve_price(invalid, true);
  check(!p.matched && p.row && p.primal && !p.automatic && p.seconds == 10.,
        "manual gates remain live on unsupported data so producer refusal diagnostics are preserved");
  clear();
  auto wrong_gate = packing(4); wrong_gate.C.add_entry(0, 2+4, .25);
  p = policy::resolve_price(wrong_gate, true);
  check(!p.matched && !p.row && !p.primal,
        "nearby unsupported gate coefficients are refused instead of classified by resource count alone");
  auto wrong_sense = packing(5); wrong_sense.constraint_sense[0] = '<';
  p = policy::resolve_price(wrong_sense, true);
  check(!p.matched && !p.row && !p.primal,
        "leader packing budgets require loader-normalized greater-equal negative form");
  const auto binary = packing(5, 2, true);
  p = policy::resolve_price(binary, true);
  check(p.row && p.primal && p.automatic,
        "LP-LP mode legitimately relaxes original binary leader types");
  p = policy::resolve_price(binary, false);
  check(!p.row && !p.primal && !p.automatic,
        "original binary leaders gain no higher-resource automatic activation in MIP-LP");
  setenv(names[0], "off", 1);
  util::InstanceData malformed; malformed.ll_num_primal_vars = -99;
  p = policy::resolve_price(malformed, true);
  check(!p.matched && !p.row && !p.primal && p.reason.find("explicit vector price parent disabled") == 0,
        "manual disable fast path is independent of malformed original dimensions");
  return hbs_test::failures ? 1 : 0;
}
