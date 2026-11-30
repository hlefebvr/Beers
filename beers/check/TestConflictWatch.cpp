// Conflict propagation through the watched literals of
// HighsDomain::ConflictPoolPropagation (upstream HiGHS #3571).  A stored
// conflict {l1, ..., lk} forbids all of its literals at once; it watches two
// literals that are not yet active, and a bound change that activates a
// watched literal queues the conflict so that it fixes the last open
// literal's complement.  Before the fix, linkWatchedLiteral set the head of a
// watch list only when that list was already non-empty, so every list stayed
// empty and a stored conflict propagated only at the moment it was added.
//
// Part 1: the conflict {x0 >= 1, x1 >= 1} is added while both literals are
// open; raising x0's lower bound to 1 afterwards must fix x1 <= 0.  The
// control adds {x0 >= 1, x2 >= 1} while x0 >= 1 is already active, which
// propagates at addition on both versions.
//
// Part 2: the second watch of a conflict added with one open literal must be
// an active literal.  With x0 >= 1, y >= 1 and y <= 2 on the stack, the
// conflict {x0 >= 1, y >= 3} watches y >= 3 and must watch x0 >= 1 as its
// second literal; before the fix it took the literal with the latest
// position among all of them, here y >= 3 again (y's lower bound moved
// after x0's).  The conflict deduces nothing at addition (y <= 2 holds
// already), so no bound change carries it as a reason and nothing re-queues
// it on the backtrack, which would repair the watches; after a backtrack to
// the global domain, raising x0 again must fix y <= 2.
#include <vector>

#include "Highs.h"
#include "TestUtil.hpp"
#include "mip/HighsConflictPool.h"
#include "mip/HighsDomain.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"

namespace {
// x0, x1, x2 in [0, 1] and y in [0, 5], all integer; one non-binding row
// x0 + x1 + x2 + y <= 100.
HighsLp model() {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 1;
  lp.col_cost_ = {0, 0, 0, 0};
  lp.col_lower_ = {0, 0, 0, 0};
  lp.col_upper_ = {1, 1, 1, 5};
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {100};
  lp.integrality_.assign(4, HighsVarType::kInteger);
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = 4;
  lp.a_matrix_.num_row_ = 1;
  lp.a_matrix_.start_ = {0, 1, 2, 3, 4};
  lp.a_matrix_.index_ = {0, 0, 0, 0};
  lp.a_matrix_.value_ = {1, 1, 1, 1};
  return lp;
}

HighsDomainChange atLeast(HighsInt col, double val) {
  return HighsDomainChange{val, col, HighsBoundType::kLower};
}
}  // namespace

int main() {
  using beers_test::check;
  HighsCallback callback(nullptr);
  HighsOptions options;
  options.output_flag = false;
  HighsLp lp = model();
  HighsSolution solution;
  HighsMipSolver mip(callback, options, lp, solution);
  mip.mipdata_.reset(new HighsMipSolverData(mip));
  mip.mipdata_->feastol = options.mip_feasibility_tolerance;
  mip.mipdata_->epsilon = options.small_matrix_value;
  mip.mipdata_->setupDomainPropagation();
  // setupDomainPropagation rebuilds the global domain without the pools;
  // presolve registers them again, as here.
  HighsConflictPool& pool = mip.mipdata_->getConflictPool();
  mip.mipdata_->getDomain().addCutpool(mip.mipdata_->getCutPool());
  mip.mipdata_->getDomain().addConflictPool(pool);
  HighsDomain local = mip.mipdata_->getDomain();

  // Part 1
  const std::vector<HighsDomainChange> later = {atLeast(0, 1), atLeast(1, 1)};
  pool.addConflictFromOtherPool(later.data(), HighsInt(later.size()));
  local.propagate();
  check(!local.infeasible() && local.col_upper_[1] == 1,
        "a conflict with two open literals deduces nothing at addition");

  local.changeBound(atLeast(0, 1), HighsDomain::Reason::branching());
  local.propagate();
  check(!local.infeasible(), "raising x0 stays feasible");
  std::printf("after x0 >= 1: x1 <= %g\n", local.col_upper_[1]);
  check(local.col_upper_[1] == 0,
        "the stored conflict {x0 >= 1, x1 >= 1} fixes x1 <= 0 once x0 >= 1");

  const std::vector<HighsDomainChange> now = {atLeast(0, 1), atLeast(2, 1)};
  pool.addConflictFromOtherPool(now.data(), HighsInt(now.size()));
  local.propagate();
  check(!local.infeasible() && local.col_upper_[2] == 0,
        "control: a conflict added with one open literal propagates at once");

  // Part 2
  local.backtrackToGlobal();
  local.propagate();
  check(local.col_lower_[0] == 0 && local.col_upper_[1] == 1 &&
            local.col_upper_[2] == 1,
        "the backtrack restores the global bounds");
  local.changeBound(atLeast(0, 1), HighsDomain::Reason::branching());
  local.changeBound(atLeast(3, 1), HighsDomain::Reason::branching());
  local.changeBound(HighsDomainChange{2.0, 3, HighsBoundType::kUpper},
                    HighsDomain::Reason::branching());
  local.propagate();
  const std::vector<HighsDomainChange> mixed = {atLeast(0, 1), atLeast(3, 3)};
  pool.addConflictFromOtherPool(mixed.data(), HighsInt(mixed.size()));
  local.propagate();
  check(!local.infeasible() && local.col_upper_[3] == 2,
        "{x0 >= 1, y >= 3} added under y <= 2 stays feasible");

  local.backtrackToGlobal();
  local.propagate();
  check(local.col_lower_[0] == 0 && local.col_upper_[3] == 5,
        "the backtrack restores y's bounds");
  local.changeBound(atLeast(0, 1), HighsDomain::Reason::branching());
  local.propagate();
  std::printf("after x0 >= 1 again: x1 <= %g, x2 <= %g, y <= %g\n",
              local.col_upper_[1], local.col_upper_[2], local.col_upper_[3]);
  check(!local.infeasible() && local.col_upper_[1] == 0 &&
            local.col_upper_[2] == 0,
        "after the backtrack the stored conflicts fix x1 and x2 again");
  check(local.col_upper_[3] == 2,
        "the conflict added with one open literal watches x0 >= 1 and fixes "
        "y <= 2 again");
  return beers_test::failures ? 1 : 0;
}
