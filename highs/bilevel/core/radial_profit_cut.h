#ifndef HIGHS_BILEVEL_CORE_RADIAL_PROFIT_CUT_H_
#define HIGHS_BILEVEL_CORE_RADIAL_PROFIT_CUT_H_

#include <limits>
#include <string>
#include <vector>

#include <bilevel/core/vector_price_bound.h>

class Highs;

namespace highs::bilevel::core::radial_profit_cut {

struct CutResult {
  bool valid = false;
  double upper = std::numeric_limits<double>::infinity();
  double availability_upper = std::numeric_limits<double>::infinity();
  double profit_lower = 0.0;
  int terms = 0;
  std::vector<double> tau;
  std::string reason;
};

struct Stats : CutResult {
  bool enabled = false;
  bool matched = false;
  int added = 0;
  int seed_lp_solves = 0;
  double rhs = 0.0;
  double seconds = 0.0;
};

bool enabled();

// The caller must supply a VALID objective upper bound for this leader
// domain. The resulting p'x>=profit_lower preserves all competitive
// solutions with objective<=upper; it need not preserve worse solutions.
// No LP objective or approximate multiplier is a certificate.
CutResult compute_cut(const vector_price_bound::Data& data, double upper);

// Default-off LP-LP root experiment. Obtain a guarded continuous-leader
// upper seed inside the remaining deadline and add one leader-only row.
// Refuses noncontinuous TARGET leader types before deriving that upper.
Stats add_root_cut(Highs& target, const util::InstanceData& raw,
                   double wall_cap = kLpInf);

}  // namespace highs::bilevel::core::radial_profit_cut
#endif
