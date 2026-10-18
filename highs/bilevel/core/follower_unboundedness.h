#ifndef HIGHS_BILEVEL_FOLLOWER_UNBOUNDEDNESS_H
#define HIGHS_BILEVEL_FOLLOWER_UNBOUNDEDNESS_H

#include <chrono>
#include <string>

#include "bilevel/data/instance_data.h"
#include "lp_iface/LpSolverTypes.h"

namespace highs::bilevel::core {

enum class FollowerUnboundednessOutcome {
  kBoxed,
  kZeroBoxObjective,
  kNoImprovingDirection,
  kImprovingDirection,
  kInconclusive
};

struct FollowerUnboundednessResult {
  FollowerUnboundednessOutcome outcome =
      FollowerUnboundednessOutcome::kInconclusive;
  std::string reason;
  bool lp_solved = false;
  double improvement = 0;
  double work = 0;
};

// Beck et al., Theorem 4.6, in the loader's MAXIMIZE / <= convention.
// Must see ORIGINAL follower rows/bounds, before follower transformations.
// Upper-level presolve may precede it while changing only leader bounds.
// The absolute deadline covers scans, construction, solve and validation.
// `backend`: the LP backend of the direction LP (the run's lp_backend).
FollowerUnboundednessResult check_follower_unboundedness(
    const util::InstanceData& data, int threads,
    std::chrono::steady_clock::time_point deadline,
    LpBackendKind backend = LpBackendKind::kHiGHS,
    double work_limit = kLpInf);

}  // namespace highs::bilevel::core
#endif
