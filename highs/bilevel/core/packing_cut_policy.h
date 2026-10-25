#ifndef HIGHS_BILEVEL_CORE_PACKING_CUT_POLICY_H_
#define HIGHS_BILEVEL_CORE_PACKING_CUT_POLICY_H_

#include <string>
#include <bilevel/data/instance_data.h>

namespace highs::bilevel::core::packing_cut_policy {

// Root activation and effort only. This object is not a bound or a primal
// certificate; the producer and normal heuristic sink still certify both.
struct PriceRootPolicy {
  bool row = false;
  bool primal = false;
  bool compact = false;
  double seconds = 10.0;
  int work_scale = 1;
  bool matched = false;
  int resources = 0;
  int budgets = 0;
  bool automatic = false;
  std::string reason;
};

// Uses the strict original-data vector-price detector without solving an LP
// or copying InstanceData. Explicit parent/primal gates retain their old
// meaning even on unsupported raw data, so the producer can report refusal.
// Higher-resource automatic cached-primal use is restricted to LP-LP.
PriceRootPolicy resolve_price(const util::InstanceData& raw, bool lp_lp);

}  // namespace highs::bilevel::core::packing_cut_policy
#endif
