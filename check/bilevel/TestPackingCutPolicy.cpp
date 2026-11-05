#include <bilevel/core/packing_cut_policy.h>
#include <bilevel/core/radial_policy_bound.h>
#include <cstdlib>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include "TestUtil.hpp"

namespace policy = highs::bilevel::core::packing_cut_policy;
namespace util = highs::bilevel::util;
namespace radial = highs::bilevel::core::radial_policy_bound;
using hbs_test::check;
namespace {
const char* const names[] = {
  "HBS_VECTOR_PRICE_BOUND", "HBS_VECTOR_PRICE_PRIMAL",
  "HBS_VECTOR_PRICE_COMPACT", "HBS_VECTOR_PRICE_SECONDS",
  "HBS_VECTOR_PRICE_WORK_SCALE",
  "HBS_CONIC_EXCHANGE_CUTS", "HBS_CONIC_EXCHANGE_SLACK_CUTS",
  "HBS_CONIC_EXCHANGE_RANK_THREE_CUTS", "HBS_CONIC_EXCHANGE_GLOBAL_MENU",
  "HBS_CONIC_EXCHANGE_SECONDS", "HBS_CONIC_EXCHANGE_ROUNDS",
  "HBS_CONIC_EXCHANGE_MAXCUTS", "HBS_RADIAL_POLICY_BOUND",
  "HBS_RADIAL_POLICY_BOUND_LATE"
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
    for (int i = 0; i < int(saved.size()); ++i)
      if (saved[i].first) setenv(names[i], saved[i].second.c_str(), 1);
      else unsetenv(names[i]);
  }
};
void clear() { for (const char* name : names) unsetenv(name); }
util::InstanceData packing(int resources, int budgets = 2, bool binary = false, int n = 3) {
  util::InstanceData raw;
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
    raw.du.add_entry(n+j, 3.-j%3);
    raw.dl.add_entry(n+j, 3.-j%3);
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
      check(p.row && !p.primal && !p.compact && p.automatic && p.seconds == 10. && p.work_scale == 1 && p.compact_fallback_work_scale == 0,
            "two-resource automatic row-only policy is preserved");
    if (resources == 4)
      check(p.row && p.primal && !p.compact && p.automatic && p.seconds == 30. && p.work_scale == 1 && p.compact_fallback_work_scale == 10,
            "four-resource automatic LP-LP policy uses original price at30s and bounded compact failure rescue");
    if (resources == 5)
      check(p.row && p.primal && p.compact && p.automatic && p.seconds == 60. && p.work_scale == 10 && p.compact_fallback_work_scale == 0,
            "five-resource automatic LP-LP policy uses compact price and cached primal at60s/work10");
    if (resources == 15)
      check(!p.row && !p.primal && !p.automatic,
            "experimental fifteen-resource class remains automatic-off");
    const auto mip = policy::resolve_price(raw, false);
    check(mip.matched && mip.row == (resources == 2) && !mip.primal && mip.compact_fallback_work_scale == 0,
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
  check(p.row && !p.primal && !p.automatic && !p.compact && p.seconds == 10. && p.work_scale == 1 && p.compact_fallback_work_scale == 0,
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
  setenv(names[2], "0", 1);
  p = policy::resolve_price(four, true);
  check(!p.compact && p.compact_fallback_work_scale == 0,
        "explicit compact-off forbids an automatic formulation retry");
  setenv(names[2], "bad", 1);
  p = policy::resolve_price(four, true);
  check(!p.compact && p.compact_fallback_work_scale == 0,
        "explicit invalid compact value preserves its off-parser semantics without retry");
  clear(); setenv(names[4], "3", 1);
  p = policy::resolve_price(four, true);
  check(!p.compact && p.work_scale == 3 && p.compact_fallback_work_scale == 3,
        "explicit work scale also caps the automatic failure rescue");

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

  clear();
  using Profile = policy::ConicAutomaticProfile;
  const auto high = packing(15);
  const auto high_before = snapshot(high);
  auto conic = policy::resolve_conic(high, true, Profile::kDisabled);
  check(!conic.enabled && !conic.has_work() && !conic.matched && !conic.radial_companion,
        "held release profile performs no automatic conic detection or work");
  setenv("HBS_CONIC_EXCHANGE_SLACK_CUTS", "1", 1);
  setenv("HBS_CONIC_EXCHANGE_RANK_THREE_CUTS", "1", 1);
  setenv("HBS_CONIC_EXCHANGE_GLOBAL_MENU", "1", 1);
  conic = policy::resolve_conic(high, true, Profile::kDisabled);
  check(!conic.enabled && !conic.matched && !conic.radial_companion,
        "child requests cannot activate an unset parent with a disabled release profile");
  setenv("HBS_CONIC_EXCHANGE_CUTS", "off", 1);
  conic = policy::resolve_conic(malformed, true, Profile::kSlackRadial);
  check(!conic.enabled && !conic.matched && !conic.radial_companion &&
        conic.reason == "explicit conic exchange parent disabled",
        "explicit parent off refuses children and malformed raw input before detection");

  clear(); setenv("HBS_CONIC_EXCHANGE_CUTS", "1", 1);
  conic = policy::resolve_conic(high, true, Profile::kSlackRadial);
  check(conic.enabled && conic.has_work() && !conic.automatic && !conic.matched &&
        !conic.slack_assisted && !conic.rank_three && !conic.global_menu &&
        !conic.radial_companion && conic.seconds == 5. && conic.rounds == 3 && conic.max_cuts == 20,
        "manual parent retains legacy child-off effort and no automatic radial companion");
  check(policy::resolve_conic(packing(2, 1), true, Profile::kSlackRadial).enabled &&
        policy::resolve_conic(malformed, true, Profile::kSlackRadial).enabled,
        "manual parent preserves broader requests for producer admission or detailed refusal");
  const auto manual_conic_mip = policy::resolve_conic(high, false, Profile::kSlackRadial);
  check(manual_conic_mip.enabled && !manual_conic_mip.automatic && !manual_conic_mip.radial_companion,
        "manual MIP-LP request is retained for the existing facade refusal");

  clear();
  conic = policy::resolve_conic(high, true, Profile::kUnitOnly);
  check(conic.enabled && conic.automatic && conic.matched && conic.items == 3 &&
        conic.resources == 15 && conic.budgets == 2 && !conic.slack_assisted &&
        !conic.rank_three && !conic.global_menu && !conic.radial_companion,
        "pure unit profile enables only strict high-resource multi-budget conic units");
  conic = policy::resolve_conic(high, true, Profile::kSlackRadial);
  check(conic.enabled && conic.automatic && conic.matched && conic.has_work() &&
        conic.slack_assisted && conic.radial_companion && !conic.rank_three && !conic.global_menu,
        "pure bundled profile selects units slack and the unset radial companion only");
  check(snapshot(high) == high_before,
        "automatic resolution preserves all original coefficients boxes types names and indices");
  const auto default_conic = policy::resolve_conic(high, true);
  check(default_conic.enabled == (policy::conic_automatic_profile() != Profile::kDisabled),
        "default resolution uses only the explicit release-profile selector");
  check(!policy::resolve_conic(high, false, Profile::kSlackRadial).enabled &&
        !policy::resolve_conic(packing(15, 2, true), false, Profile::kSlackRadial).enabled &&
        policy::resolve_conic(packing(15, 2, true), true, Profile::kSlackRadial).enabled,
        "automatic activation refuses MIP-LP but permits original binary types relaxed by LP-LP");

  setenv("HBS_CONIC_EXCHANGE_SLACK_CUTS", "false", 1);
  conic = policy::resolve_conic(high, true, Profile::kSlackRadial);
  check(conic.enabled && !conic.slack_assisted && conic.radial_companion,
        "explicit slack disable overrides the bundle without silently disabling its other components");
  setenv("HBS_CONIC_EXCHANGE_RANK_THREE_CUTS", "yes", 1);
  setenv("HBS_CONIC_EXCHANGE_GLOBAL_MENU", "1", 1);
  conic = policy::resolve_conic(high, true, Profile::kUnitOnly);
  check(conic.rank_three && conic.global_menu && !conic.radial_companion,
        "explicit rank and menu children retain manual override semantics on an active parent");

  clear(); setenv("HBS_RADIAL_POLICY_BOUND", "0", 1);
  conic = policy::resolve_conic(high, true, Profile::kSlackRadial);
  check(conic.enabled && conic.slack_assisted && !conic.radial_companion &&
        !radial::enabled_for(high, true, true),
        "explicit radial off overrides the automatic companion and its owner gate");
  setenv("HBS_RADIAL_POLICY_BOUND", "1", 1);
  conic = policy::resolve_conic(high, true, Profile::kSlackRadial);
  check(!conic.radial_companion && radial::enabled_for(high, false),
        "explicit radial on retains its independent manual MIP-LP semantics");
  setenv("HBS_CONIC_EXCHANGE_CUTS", "0", 1);
  check(!policy::resolve_conic(high, true, Profile::kSlackRadial).enabled &&
        radial::enabled_for(high, true),
        "parent off disables the conic bundle but not an independent explicit radial request");
  clear();
  check(!radial::enabled_for(high, true) && radial::enabled_for(high, true, true) &&
        !radial::enabled_for(high, false, true),
        "radial companion admission is distinct from the old automatic exact-gap path and mode guard");
  check(radial::enabled_for(packing(15, 1), true) &&
        !radial::enabled_for(packing(15, 1), true, true),
        "existing single-budget automatic exact-gap class is preserved and not a companion class");

  setenv("HBS_CONIC_EXCHANGE_SECONDS", "1.25", 1);
  setenv("HBS_CONIC_EXCHANGE_ROUNDS", "2", 1);
  setenv("HBS_CONIC_EXCHANGE_MAXCUTS", "9", 1);
  conic = policy::resolve_conic(high, true, Profile::kSlackRadial);
  check(conic.seconds == 1.25 && conic.rounds == 2 && conic.max_cuts == 9,
        "explicit conic effort children override automatic profile allowances");
  setenv("HBS_CONIC_EXCHANGE_SECONDS", "999", 1);
  setenv("HBS_CONIC_EXCHANGE_ROUNDS", "999", 1);
  setenv("HBS_CONIC_EXCHANGE_MAXCUTS", "999", 1);
  conic = policy::resolve_conic(high, true, Profile::kSlackRadial);
  check(conic.seconds == 5. && conic.rounds == 3 && conic.max_cuts == 20,
        "existing child cap and out-of-range fallback semantics remain intact");
  setenv("HBS_CONIC_EXCHANGE_SECONDS", "nan", 1);
  setenv("HBS_CONIC_EXCHANGE_ROUNDS", "1.5", 1);
  setenv("HBS_CONIC_EXCHANGE_MAXCUTS", "-1", 1);
  conic = policy::resolve_conic(high, true, Profile::kSlackRadial);
  check(conic.seconds == 5. && conic.rounds == 3 && conic.max_cuts == 20,
        "invalid explicit children use established helper fallbacks rather than new profile defaults");
  for (const char* child : {"HBS_CONIC_EXCHANGE_SECONDS", "HBS_CONIC_EXCHANGE_ROUNDS", "HBS_CONIC_EXCHANGE_MAXCUTS"}) {
    clear(); setenv(child, "0", 1);
    conic = policy::resolve_conic(high, true, Profile::kSlackRadial);
    check(conic.enabled && !conic.has_work() && !conic.radial_companion,
          "zero conic effort suppresses all automatic bundle work including radial preparation");
  }
  clear();
  check(policy::conic_automatic_class(1, 6, 2) && policy::conic_automatic_class(128, 32, 64) &&
        !policy::conic_automatic_class(0, 6, 2) && !policy::conic_automatic_class(129, 6, 2) &&
        !policy::conic_automatic_class(3, 5, 2) && !policy::conic_automatic_class(3, 33, 2) &&
        !policy::conic_automatic_class(3, 6, 1) && !policy::conic_automatic_class(3, 6, 65),
        "automatic class has explicit machine-independent inclusive size resource and budget boundaries");
  const auto boundary = packing(32, 64, false, 128);
  check(policy::resolve_conic(boundary, true, Profile::kSlackRadial).enabled &&
        !policy::resolve_conic(packing(33), true, Profile::kSlackRadial).matched &&
        !policy::resolve_conic(packing(15, 65), true, Profile::kSlackRadial).matched &&
        !policy::resolve_conic(packing(15, 2, false, 129), true, Profile::kSlackRadial).matched,
        "strict detector accepts the true boundary and cheap dimensional misses do not inspect structures");
  check(!policy::resolve_conic(packing(5), true, Profile::kSlackRadial).enabled &&
        !policy::resolve_conic(packing(29, 1), true, Profile::kSlackRadial).enabled,
        "new profile excludes existing low-resource price and single-budget radial families");
  auto bad_high = high; bad_high.cu.add_entry(0, 1.);
  check(!policy::resolve_conic(bad_high, true, Profile::kSlackRadial).matched,
        "automatic class requires exact zero-sum coefficients not dimensions alone");
  bad_high = high; bad_high.C.add_entry(0, 2+15, .25);
  check(!policy::resolve_conic(bad_high, true, Profile::kSlackRadial).matched &&
        !radial::enabled_for(bad_high, true, true),
        "nearby incorrect gate coefficients refuse both conic and radial companion admission");
  bad_high = high; bad_high.ll_num_primal_constraints = std::numeric_limits<int>::min();
  check(!policy::resolve_conic(bad_high, true, Profile::kSlackRadial).matched &&
        !radial::enabled_for(bad_high, true, true),
        "malformed negative row counts refuse before subtracting tentative gate dimensions");
  clear();
  return hbs_test::failures ? 1 : 0;
}
