#include "beers/core/follower_unboundedness.h"
#include "Highs.h"
#include "TestUtil.hpp"

#include <chrono>

int main() {
  beers::util::InstanceData data;
  data.num_primal_vars = data.ll_num_primal_vars = 1;
  data.primal_vars.resize(1);
  data.primal_vars.add_entry(0, 0, kHighsInf, 'C');
  data.dl.add_entry(0, 1);
  const auto result = beers::core::check_follower_unboundedness(
      data, 1, std::chrono::steady_clock::now() + std::chrono::seconds(5));
  beers_test::check(!result.lp_solved,
                  "unsafe arithmetic is refused before bounds or LP solving");
  beers_test::check(result.outcome ==
                      beers::core::FollowerUnboundednessOutcome::kInconclusive,
                  "unsupported arithmetic cannot certify an improving direction");
  beers_test::check(result.reason == "inconclusive: unsupported floating-point arithmetic",
                    "the unsafe-arithmetic guard actually fired");
  return beers_test::failures ? 1 : 0;
}
