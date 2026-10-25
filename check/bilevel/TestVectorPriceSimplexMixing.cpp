// Complete-cover controls for competitive-simplex item mixing. The exact
// one-item optimum and the two root-relaxation values are derived below.
#include <cmath>
#include <cstdlib>
#include <iostream>

#include <bilevel/core/vector_price_bound.h>
#include "TestUtil.hpp"

namespace price = highs::bilevel::core::vector_price_bound;
using hbs_test::check;

namespace {
price::Data one_item() {
  price::Data d;
  d.item_count = 1;
  d.p = {1};
  d.leader_rows = {{{0, 1}}};
  d.d = {.75};
  d.follower_rows = {{{0, 4}}, {{0, 1}}};
  d.b = {2, 4};
  // x<=3/4, 4y<=2, y<=4, y<=1-x. Thus the follower optimum
  // is min(1-x,1/2), whose minimum over the leader box is exactly1/4.
  return d;
}
bool safe(const price::Result& r) {
  return std::isfinite(r.lower_bound) && r.lower_bound >= 0 &&
         r.lower_bound <= .25+1e-9 &&
         (!r.has_incumbent || (r.upper_bound >= .25 &&
                               r.lower_bound <= r.upper_bound));
}
void report(const char* arm, const price::Result& r) {
  std::cerr << "simplex-mixing-control arm=" << arm
            << " status=" << int(r.status) << " lower=" << r.lower_bound
            << " upper=" << r.upper_bound << " splits=" << r.splits
            << " lps=" << r.lp_solves << " active=" << r.active_boxes
            << " rows=" << r.mixing_rows << " generated=" << r.mixing_rows_generated
            << " skipped=" << r.mixing_boxes_skipped << " reason=" << r.message << '\n';
}
}  // namespace

int main() {
  unsetenv("HBS_VECTOR_PRICE_SIMPLEX_MIXING");
  check(!price::simplex_mixing_enabled(), "competitive mixing root child defaults off");
  setenv("HBS_VECTOR_PRICE_SIMPLEX_MIXING", "1", 1);
  check(price::simplex_mixing_enabled(), "explicit root child admits mixing");

  price::Settings base;
  base.time_limit = 5;
  base.relative_gap = 1e-7;
  base.compact_relaxation = true;
  base.max_splits = 0;
  const auto compact = price::compute_bound(one_item(), base);
  report("compact", compact);
  check(safe(compact) && compact.status == price::Status::kSearchLimit &&
        compact.has_incumbent && compact.splits == 0 && compact.active_boxes == 1 &&
        compact.mixing_rows == 0 && compact.mixing_rows_generated == 0,
        "explicit settings preserve the old compact search despite the root environment child");
  // After the feasible leader x=3/4 supplies U=1/4, price caps are
  // (1/8,1/16) and qL=1-4/8-1/16=7/16. Compact root planes give
  // z>=7a/16 and z+4lambda0+lambda1>=a. At a=1/4 their minimum
  // objective is z+2lambda0+4lambda1=23/128.
  check(std::abs(compact.lower_bound-23./128.) < 1e-7,
        "ordinary compact root has the independently derived value23/128");

  auto mixed_options = base;
  mixed_options.simplex_mixing = true;
  const auto mixed = price::compute_bound(one_item(), mixed_options);
  report("mixing", mixed);
  // tau=2 gives z>=a/2, and tau=1/4 gives z>=15a/16-7lambda0/2.
  // Together with tau0 their optimum is a=1/4,z=1/8,lambda0=1/32,
  // lambda1=0: value3/16, strictly above23/128 but below the true1/4.
  check(safe(mixed) && mixed.status == price::Status::kSearchLimit &&
        mixed.mixing_rows > 0 && mixed.mixing_rows_generated > 0 &&
        mixed.relaxation_columns == compact.relaxation_columns &&
        mixed.relaxation_rows > compact.relaxation_rows &&
        std::abs(mixed.lower_bound-3./16.) < 1e-7 &&
        mixed.lower_bound > compact.lower_bound+1e-3,
        "live simplex item planes raise the root to the independently derived3/16");

  auto interrupted_options = mixed_options;
  interrupted_options.max_splits = 10000;
  interrupted_options.max_lp_solves = mixed.lp_solves+1;
  const auto interrupted = price::compute_bound(one_item(), interrupted_options);
  report("interrupted", interrupted);
  check(safe(interrupted) && interrupted.status == price::Status::kSearchLimit &&
        interrupted.active_boxes > 0 &&
        interrupted.lower_bound >= mixed.lower_bound-1e-9,
        "work interruption after popping a parent retains its complete unresolved price cover");

  auto full_options = mixed_options;
  full_options.max_splits = 10000;
  const auto full = price::compute_bound(one_item(), full_options);
  report("complete", full);
  check(safe(full) && full.status == price::Status::kOptimal && full.splits > 0 &&
        full.mixing_rows_generated > mixed.mixing_rows_generated &&
        full.lower_bound >= .25-1e-6 && std::abs(full.upper_bound-.25) < 1e-7,
        "shifted mixing rows across the complete price cover recover the independent optimum1/4");

  auto ordinary_options = full_options;
  ordinary_options.simplex_mixing = false;
  const auto ordinary = price::compute_bound(one_item(), ordinary_options);
  report("ordinary-complete", ordinary);
  check(safe(ordinary) && ordinary.status == price::Status::kOptimal &&
        ordinary.lower_bound >= .25-1e-6 && std::abs(ordinary.upper_bound-full.upper_bound) < 1e-7,
        "mixing on and off preserve the independent complete-search objective");

  auto stopped_options = mixed_options;
  stopped_options.time_limit = 0;
  const auto stopped = price::compute_bound(one_item(), stopped_options);
  check(stopped.status == price::Status::kTimeLimit && safe(stopped) && stopped.lower_bound == 0 &&
        stopped.lp_solves == 0,
        "mixing construction obeys the shared zero-time deadline without a false certificate");
  auto invalid_options = mixed_options;
  invalid_options.compact_relaxation = false;
  const auto invalid = price::compute_bound(one_item(), invalid_options);
  check(invalid.status == price::Status::kUnsupported && invalid.lp_solves == 0 &&
        invalid.message.find("compact") != std::string::npos,
        "mixing explicitly refuses the incompatible full-product relaxation");
  setenv("HBS_VECTOR_PRICE_SIMPLEX_MIXING", "0", 1);
  check(!price::simplex_mixing_enabled(), "explicit root child zero disables mixing");
  unsetenv("HBS_VECTOR_PRICE_SIMPLEX_MIXING");
  return hbs_test::failures ? 1 : 0;
}
