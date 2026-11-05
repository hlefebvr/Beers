#include <bilevel/core/packing_response_intersection.h>

#include <cfenv>
#include <cmath>
#include <limits>
#include <vector>

#include "TestUtil.hpp"

namespace response = highs::bilevel::core::packing_response_intersection;
namespace packing = highs::bilevel::core::vector_price_bound;
namespace util = highs::bilevel::util;
using hbs_test::check;

namespace {
packing::Data data() {
  packing::Data d;
  d.item_count = 2;
  d.p = {3., 1.};
  d.follower_rows = {{{0, 1.}, {1, 1.}}};
  d.b = {.75};
  d.leader_column = {1, 0};
  return d;
}
util::InstanceData fixture() {
  util::InstanceData r;
  r.num_primal_vars = 4;
  r.ul_num_primal_vars = r.ll_num_primal_vars = 2;
  r.ul_num_primal_constraints = 1;
  r.ll_num_primal_constraints = 3;
  r.num_primal_constraints = 4;
  r.constraint_sense = {'>', '<', '<', '<'};
  r.primal_vars.resize(4);
  r.a.add_entry(0, -.5);
  for (int i = 0; i < 2; ++i) {
    r.A.add_entry(i, 0, -1.);
    r.primal_vars.add_entry(i, 0., 1., 'C', "x" + std::to_string(i));
    r.primal_vars.add_entry(2 + i, 0., kLpInf, 'C', "y" + std::to_string(i));
    r.du.add_entry(2 + i, i == 0 ? 3. : 1.);
    r.dl.add_entry(2 + i, i == 0 ? 3. : 1.);
    r.ll_var_with_lb_idxs.push_back(2 + i);
  }
  r.C.add_entry(1, 1, 1.);
  r.D.add_entry(2, 1, 1.);
  r.b.add_entry(1, 1.);
  r.D.add_entry(2, 2, 1.);
  r.D.add_entry(3, 2, 1.);
  r.b.add_entry(2, .75);
  r.C.add_entry(0, 3, 1.);
  r.D.add_entry(3, 3, 1.);
  r.b.add_entry(3, 1.);
  r.ll_num_var_with_lb = 2;
  return r;
}
}  // namespace

int main() {
  const auto d = data();
  const std::vector<double> point = {.125, .25, .1, .1};
  auto proof = response::certify_response(d, 2, point, {.25, .25});
  check(proof.valid && proof.matched && proof.facets.size() == 3,
        "raw-feasible profitable strategy gives all support facets and profit facet");
  check(proof.facets[0].index == std::vector<int>({1}) &&
            proof.facets[1].index == std::vector<int>({0}),
        "availability facets follow reversed actual gate partners");
  check((long double)proof.facets[0].upper + .25L <= 1.L &&
            proof.lower_profit <= 1. &&
            proof.lower_profit > proof.current_profit_upper,
        "represented thresholds shrink the free set and retain strict apex improvement");
  check(proof.facets.back().index == std::vector<int>({2, 3}) &&
            proof.facets.back().value == std::vector<double>({3., 1.}),
        "follower objective facet retains the complete original profit form");
  proof = response::certify_response(d, 2, point, {.25, 0.});
  check(proof.valid && proof.facets.size() == 2 &&
            proof.facets.back().index.size() == 2 &&
            proof.facets.back().value[1] == 1.,
        "zero response items lose availability facets but never profit coefficients");
  check(!response::certify_response(d, 2, point, {.5, .5}).valid,
        "resource-overloading response is rejected independently of LP status");
  check(!response::certify_response(d, 2, point, {.375, .375}).valid,
        "unresolved outward resource equality is conservatively refused");
  check(!response::certify_response(d, 2, point, {-.1, .25}).valid &&
            !response::certify_response(d, 2, point, {1.1, 0.}).valid,
        "genuine response unit boxes are proof premises");
  check(!response::certify_response(d, 2, point, {.1, 0.}).valid,
        "a feasible strategy with no profit improvement supplies no free set");
  auto boundary = point;
  boundary[1] = .75;
  check(!response::certify_response(d, 2, boundary, {.25, 0.}).valid,
        "a gate-boundary apex cannot be silently accepted as strict interior");
  auto bad = d;
  bad.leader_column = {0, 0};
  check(!response::certify_response(bad, 2, point, {.25, .25}).valid,
        "duplicate gate partners refuse");
  bad = d;
  bad.follower_rows[0][0].value = -1.;
  check(!response::certify_response(bad, 2, point, {.25, .25}).valid,
        "negative raw packing coefficients refuse");
  bad = d;
  bad.p[0] = std::numeric_limits<double>::infinity();
  check(!response::certify_response(bad, 2, point, {.25, .25}).valid,
        "nonfinite profit cannot produce a free-set certificate");
  const int rounding = std::fegetround();
  std::fesetround(FE_UPWARD);
  const auto unsupported = response::certify_response(d, 2, point, {.25, .25});
  std::fesetround(rounding);
  check(!unsupported.valid, "unsupported process rounding mode refuses");

  // These actual guidance calls are exercised only by the root-owned test
  // build. Source preparation itself launches no LP/native computation.
  const auto raw = fixture();
  response::Settings settings;
  const auto result = response::produce(raw, point, .25, settings);
  check(result.valid && result.matched && result.lp_solves == 1 &&
            result.lower_profit > result.current_profit_upper &&
            result.facets.size() >= 2,
        "actual bounded serial follower guidance fires the independently certified provider");
  check(result.response.size() == 2 && result.response[0] > 0 &&
            result.response[0] < .75 && result.response[1] == 0,
        "post-LP repair/shrink creates genuine strict gate and resource margins");
  const auto recertified = response::certify_response(d, 2, point, result.response);
  check(recertified.valid && recertified.facets.size() == result.facets.size(),
        "actual LP guidance is independently recertifiable without solver status");
  const auto exhausted = response::produce(raw, point, 0., settings);
  check(!exhausted.valid && exhausted.lp_solves == 0,
        "zero caller deadline launches no guidance LP");
  return hbs_test::failures ? 1 : 0;
}
