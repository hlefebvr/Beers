// Analytic tests of native rank-one response cuts. No exhaustive oracle or
// reference binary is needed: the follower below has y=max(x,1-x).
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <string>
#include <vector>

#include <Highs.h>
#include <bilevel/core/response_cuts.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include "TestUtil.hpp"

namespace {
using highs::bilevel::util::InstanceData;
namespace response = highs::bilevel::core::response_cuts;
using hbs_test::check;

InstanceData tent(double row_scale = 1.0, double objective_scale = 1.0,
                  bool leader_row = false) {
  InstanceData data;
  data.num_primal_vars = 2;
  data.ul_num_primal_vars = 1;
  data.ll_num_primal_vars = 1;
  data.ul_num_primal_constraints = leader_row ? 1 : 0;
  data.ll_num_primal_constraints = 2;
  data.num_primal_constraints = data.ul_num_primal_constraints + 2;
  data.constraint_sense.assign(data.num_primal_constraints, '<');
  data.primal_vars.resize(2);
  data.primal_vars.add_entry(0, 0.0, 1.0, 'C', "x");
  data.primal_vars.add_entry(1, 0.0, 2.0, 'C', "y");
  data.dl.add_entry(1, -objective_scale);  // maximize -y == minimize y
  data.du.add_entry(1, -1.0);             // leader minimizes -y
  const int r = data.ul_num_primal_constraints;
  data.C.add_entry(0, r, row_scale);
  data.C.add_entry(0, r+1, -row_scale);
  data.D.add_entry(1, r, -row_scale);
  data.D.add_entry(1, r+1, -row_scale);
  data.b.add_entry(r, 0.0);
  data.b.add_entry(r+1, -row_scale);
  if (leader_row) {
    data.constraint_sense[0] = '>';
    data.B.add_entry(1, 0, -1.0);
    data.a.add_entry(0, -0.5);
  }
  return data;
}

double violation(const response::Cut& cut, const std::vector<double>& point) {
  double value = -cut.rhs;
  for (std::size_t p = 0; p < cut.indices.size(); ++p)
    value += cut.values[p] * point[cut.indices[p]];
  return value;
}

void check_tent_cut(const response::Cut& cut, const std::string& label) {
  check(cut.valid, label+": separator returns a certified cut");
  if (!cut.valid) return;
  check(violation(cut, {0.5, 2.0}) > 0.5, label+": cuts off suboptimal candidate");
  for (int i = 0; i <= 100; ++i) {
    const double x = i / 100.0;
    const double y = std::max(x, 1.0-x);
    if (violation(cut, {x, y}) > 1e-8) {
      check(false, label+": valid at all analytic follower optima");
      return;
    }
  }
  check(true, label+": valid at all analytic follower optima");
}
}  // namespace

int main() {
  const std::vector<double> point{0.5, 2.0}, direction{-1.0};
  check_tent_cut(response::separate_direction(tent(), point, direction,
                                             LpBackendKind::kHiGHS), "native signs");
  for (double rows : {1e-10, 1e10})
    for (double objective : {1e-12, 1e12})
      check_tent_cut(response::separate_direction(tent(rows, objective), point,
                                                  direction, LpBackendKind::kHiGHS),
                     "row/objective unit invariance");

  // Candidate y=2 violates the optional leader row y<=0.5. The separator
  // must not use that row: the same globally valid follower-domain cut is
  // required, and it must preserve follower-optimal points with y>0.5.
  check_tent_cut(response::separate_direction(tent(1.0, 1.0, true), point,
                                              direction, LpBackendKind::kHiGHS),
                 "leader rows excluded from certificate domain");

  response::Settings small;
  small.max_blockers = 1;
  const auto support_refusal = response::separate_direction(tent(), point, direction,
                                                            LpBackendKind::kHiGHS, small);
  check(!support_refusal.valid && support_refusal.reason.find("support") != std::string::npos,
        "support gate refuses rather than truncates blockers");
  const auto budget_refusal = response::separate_direction(tent(), point, direction,
                        LpBackendKind::kHiGHS, response::Settings(), 0.0);
  check(!budget_refusal.valid, "zero deterministic work allowance refuses");

  InstanceData tangent;
  tangent.num_primal_vars = 3;
  tangent.ul_num_primal_vars = 1;
  tangent.ll_num_primal_vars = 2;
  tangent.ll_num_primal_constraints = tangent.num_primal_constraints = 5;
  tangent.constraint_sense.assign(5, '<');
  tangent.primal_vars.resize(3);
  tangent.primal_vars.add_entry(0, 0.0, 0.0, 'C');
  tangent.primal_vars.add_entry(1, -1.0, 1.0, 'C');
  tangent.primal_vars.add_entry(2, -1.0, 1.0, 'C');
  tangent.dl.add_entry(1, -1.0);
  const double eps = 1e-10;
  tangent.D.add_entry(2, 0, 1.0);
  tangent.D.add_entry(1, 1, -1.0);
  tangent.D.add_entry(1, 2, -eps);
  tangent.D.add_entry(2, 2, -1.0);
  tangent.D.add_entry(1, 3, 1.0);
  tangent.D.add_entry(2, 4, -1.0);
  for (int i = 0; i < 5; ++i) tangent.b.add_entry(i, i == 0 || i == 2 ? 0.0 : 1.0);
  const auto tangent_refusal = response::separate_direction(tangent, {0.0, 0.5, 0.0},
                                      {-1.0, eps}, LpBackendKind::kHiGHS);
  check(!tangent_refusal.valid && tangent_refusal.reason.find("tangent") != std::string::npos,
        "near-tangent blocker refuses instead of accepting a suppressed residual");

  InstanceData cancellation;
  cancellation.num_primal_vars = 4;
  cancellation.ul_num_primal_vars = 1;
  cancellation.ll_num_primal_vars = 3;
  cancellation.ll_num_primal_constraints = cancellation.num_primal_constraints = 2;
  cancellation.constraint_sense = {'=', '<'};
  cancellation.primal_vars.resize(4);
  cancellation.primal_vars.add_entry(0, 0.0, 0.0, 'C');
  for (int j = 1; j <= 3; ++j) cancellation.primal_vars.add_entry(j, -1.0, 1.0, 'C');
  cancellation.dl.add_entry(2, 1.0);  // maximize y2
  cancellation.D.add_entry(1, 0, 1.0);
  cancellation.D.add_entry(3, 0, -1.0);  // y1=y3
  cancellation.D.add_entry(1, 1, 1e12);
  cancellation.D.add_entry(2, 1, 1e-8);
  cancellation.D.add_entry(3, 1, -1e12);
  cancellation.b.add_entry(0, 0.0);
  cancellation.b.add_entry(1, 0.0);
  const auto cancellation_refusal = response::separate_direction(cancellation,
                        {0.0, 0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, LpBackendKind::kHiGHS);
  check(!cancellation_refusal.valid &&
        cancellation_refusal.reason.find("uncertain blocker sign") != std::string::npos,
        "extreme cancellation cannot hide a truly positive blocker");

  Highs target, hpr;
  highs::bilevel::util::hgs_init(target);
  highs::bilevel::util::hgs_init(hpr);
  InstanceData data = tent();
  highs::bilevel::util::ModelBuilder::hpr(target, data);
  highs::bilevel::util::ModelBuilder::hpr(hpr, data);
  const int before_rows = target.getNumRow();
  unsetenv("HBS_RESPONSE_CUTS");
  const auto off = response::add_root_cuts(target, hpr, data, 2.0, 1, 20.0);
  check(!off.enabled && target.getNumRow() == before_rows, "default-off gate leaves model unchanged");
  setenv("HBS_RESPONSE_CUTS", "1", 1);
  const auto on = response::add_root_cuts(target, hpr, data, 2.0, 1, 20.0);
  unsetenv("HBS_RESPONSE_CUTS");
  check(on.enabled && on.added > 0 && on.attempts > 0,
        "opt-in native root loop actually adds a cut (nonvacuity)");
  check(target.getNumRow() == before_rows+on.added, "ordinary cut rows appended without renumbering");
  check(hbs_test::near(on.bound_before, -2.0) && hbs_test::near(on.bound_after, -1.0),
        "root HPR bound improves -2 to analytic bilevel optimum -1");
  check(target.getNumCol() == 2, "no dual/product columns are added");

  Highs lifted_target, weaker_hpr;
  highs::bilevel::util::hgs_init(lifted_target);
  highs::bilevel::util::hgs_init(weaker_hpr);
  highs::bilevel::util::ModelBuilder::hpr(lifted_target, data);
  highs::bilevel::util::ModelBuilder::hpr(weaker_hpr, data);
  highs::bilevel::util::hgs_add_var(lifted_target, 0.0, 0.0, 0.0, 'C');
  highs::bilevel::util::hgs_add_constr(lifted_target, 2, {1, 2}, {1.0, 1.0}, '<', 1.5);
  lifted_target.changeColIntegrality(0, HighsVarType::kInteger);
  lifted_target.addComplementarityPair(2, 1);  // fixed auxiliary zero
  setenv("HBS_RESPONSE_CUTS", "1", 1);
  const auto lifted = response::add_root_cuts(lifted_target, weaker_hpr, data, 2.0, 1, 20.0);
  unsetenv("HBS_RESPONSE_CUTS");
  check(lifted.added > 0 && hbs_test::near(lifted.bound_before, -1.5) &&
        hbs_test::near(lifted.bound_after, -1.0),
        "candidate closure uses full target relaxation instead of weaker HPR");
  check(lifted_target.getNumCol() == 3, "lifted candidate columns survive and cut uses primal prefix");
  check(lifted_target.getLp().integrality_[0] == HighsVarType::kInteger &&
        lifted_target.getLp().bilevel_.pairs.size() == 1,
        "response closure leaves target integrality and annotations unchanged");

  // At the normal/subnormal boundary, a double FMA rounds the exact
  // half-subnormal product residual to zero. Opposite rounded products
  // therefore do not prove exact cancellation of a true positive blocker.
  InstanceData underflow;
  underflow.num_primal_vars = 4;
  underflow.ul_num_primal_vars = 1;
  underflow.ll_num_primal_vars = 3;
  underflow.ll_num_primal_constraints = underflow.num_primal_constraints = 1;
  underflow.constraint_sense.assign(1, '<');
  underflow.primal_vars.resize(4);
  underflow.primal_vars.add_entry(0, 0., 0., 'C');
  underflow.primal_vars.add_entry(1, -1., 1., 'C');
  underflow.primal_vars.add_entry(2, -1., 1., 'C');
  underflow.primal_vars.add_entry(3, 0., 0., 'C');
  underflow.dl.add_entry(2, 1.);
  underflow.D.add_entry(1, 0, std::numeric_limits<double>::min());
  underflow.D.add_entry(2, 0, std::numeric_limits<double>::min());
  underflow.D.add_entry(3, 0, 1.);
  const auto underflow_refusal = response::separate_direction(underflow,
      {0., 0., 0., 0.}, {-std::nextafter(1., 0.), 1., 0.}, LpBackendKind::kHiGHS);
  check(!underflow_refusal.valid &&
        underflow_refusal.reason.find("uncertain blocker sign") != std::string::npos,
        "underflowed double product residual cannot certify exact blocker cancellation");

  InstanceData two;
  two.num_primal_vars = 3;
  two.ul_num_primal_vars = 1;
  two.ll_num_primal_vars = 2;
  two.ll_num_primal_constraints = two.num_primal_constraints = 4;
  two.constraint_sense.assign(4, '<');
  two.primal_vars.resize(3);
  two.primal_vars.add_entry(0, 0.0, 1.0, 'C');
  for (int j = 1; j <= 2; ++j) {
    two.primal_vars.add_entry(j, 0.0, 2.0, 'C');
    two.dl.add_entry(j, -1.0);
    two.du.add_entry(j, -1.0);
    const int r = 2*(j-1);
    two.C.add_entry(0, r, 1.0);
    two.C.add_entry(0, r+1, -1.0);
    two.D.add_entry(j, r, -1.0);
    two.D.add_entry(j, r+1, -1.0);
    two.b.add_entry(r, 0.0);
    two.b.add_entry(r+1, -1.0);
  }
  response::Settings sparse_settings;
  sparse_settings.max_blockers = 3;
  sparse_settings.max_rounds = 4;
  sparse_settings.max_direction_trials = 4;
  const auto dense_refusal = response::separate_direction(two, {0.0, 2.0, 2.0},
                       {-1.0, -1.0}, LpBackendKind::kHiGHS, sparse_settings);
  check(!dense_refusal.valid && dense_refusal.reason.find("support") != std::string::npos,
        "full response difference exceeds support cap in fallback control");
  Highs sparse_target, sparse_hpr;
  highs::bilevel::util::hgs_init(sparse_target);
  highs::bilevel::util::hgs_init(sparse_hpr);
  highs::bilevel::util::ModelBuilder::hpr(sparse_target, two);
  highs::bilevel::util::ModelBuilder::hpr(sparse_hpr, two);
  setenv("HBS_RESPONSE_CUTS", "1", 1);
  const auto sparse = response::add_root_cuts(sparse_target, sparse_hpr, two,
                                              2.0, 1, 20.0, sparse_settings);
  unsetenv("HBS_RESPONSE_CUTS");
  check(sparse.added >= 2 && sparse.rejected > 0 &&
        hbs_test::near(sparse.bound_before, -4.0) && hbs_test::near(sparse.bound_after, -2.0),
        "sparse coordinate fallback separates where full response ray is gated");

  // Candidate and alternative domains are deliberately different. A
  // selected-optimum model can pin y=1 (the leader optimum is at x=0 or1),
  // but that pin must not be used as a genuine follower bound when proving
  // a cut about the ORIGINAL follower graph y=max(x,1-x), including y=0.5.
  InstanceData selected = data;
  selected.primal_vars.add_entry(1, 1.0, 1.0, 'C', "y");
  Highs selected_target, original_hpr;
  highs::bilevel::util::hgs_init(selected_target);
  highs::bilevel::util::hgs_init(original_hpr);
  highs::bilevel::util::ModelBuilder::hpr(selected_target, selected);
  highs::bilevel::util::ModelBuilder::hpr(original_hpr, data);
  setenv("HBS_RESPONSE_CUTS", "1", 1);
  const auto raw = response::add_root_cuts(selected_target, original_hpr,
                                           data, 2.0, 1, 20.0);
  unsetenv("HBS_RESPONSE_CUTS");
  check(raw.added == 0 && raw.follower_solves > 0,
        "selected target pin affects candidate closure but raw follower remains separate");
  check(hbs_test::near(data.primal_vars.lb(1), 0.0) &&
        hbs_test::near(data.primal_vars.ub(1), 2.0), "raw follower snapshot remains immutable");
  check_tent_cut(response::separate_direction(data, point, direction,
                                             LpBackendKind::kHiGHS),
                 "cut still preserves original optima outside selected target box");
  return hbs_test::failures ? 1 : 0;
}
