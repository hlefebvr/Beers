// A genuine two-resource optimum and bounded complete-cover controls.
// No enumeration of a sampled subset of vector prices is a lower certificate.
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include <Highs.h>
#include <bilevel/core/critical_price_bound.h>
#include <bilevel/core/vector_price_bound.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/model_builder.h>
#include "TestUtil.hpp"

namespace price = highs::bilevel::core::vector_price_bound;
namespace util = highs::bilevel::util;
using hbs_test::check;

namespace {
util::InstanceData make_two_resources(const std::vector<double>& profit = {1.,1.},
                                      bool integer_leader = false) {
  util::InstanceData raw;
  raw.num_primal_vars = 4;
  raw.ul_num_primal_vars = raw.ll_num_primal_vars = 2;
  raw.ul_num_primal_constraints = 1;
  raw.ll_num_primal_constraints = 4;
  raw.num_primal_constraints = 5;
  raw.constraint_sense = {'>', '<', '<', '<', '<'};
  raw.primal_vars.resize(4);
  raw.a.add_entry(0, -.5);
  raw.A.add_entry(0, 0, -1.);
  raw.A.add_entry(1, 0, -1.);
  // Resource rows are (2,1)y<=1 and (1,2)y<=1. Keep row ordering,
  // because the native model builder consumes the loader's sorted matrices.
  raw.D.add_entry(2, 1, 2.); raw.D.add_entry(3, 1, 1.);
  raw.D.add_entry(2, 2, 1.); raw.D.add_entry(3, 2, 2.);
  raw.b.add_entry(1, 1.); raw.b.add_entry(2, 1.);
  for (int i = 0; i < 2; ++i) {
    raw.primal_vars.add_entry(i, 0., 1., integer_leader ? 'B' : 'C',
                              "x"+std::to_string(i));
    raw.primal_vars.add_entry(2+i, 0., kHighsInf, 'C', "y"+std::to_string(i));
    raw.C.add_entry(i, 3+i, 1.);
    raw.D.add_entry(2+i, 3+i, 1.);
    raw.b.add_entry(3+i, 1.);
    raw.du.add_entry(2+i, profit[i]);
    raw.dl.add_entry(2+i, profit[i]);
  }
  return raw;
}

util::InstanceData make_three_resources() {
  auto raw = make_two_resources();
  raw.ll_num_primal_constraints = 5;
  raw.num_primal_constraints = 6;
  raw.constraint_sense.push_back('<');
  raw.C = util::SparseMatrix();
  raw.D = util::SparseMatrix();
  raw.b = util::SparseVector();
  raw.D.add_entry(2, 1, 2.); raw.D.add_entry(3, 1, 1.);
  raw.D.add_entry(2, 2, 1.); raw.D.add_entry(3, 2, 2.);
  // A third genuine resource row; redundancy does not affect its admission
  // to the explicit research configuration or the exact dimension gate.
  raw.D.add_entry(2, 3, 1.); raw.D.add_entry(3, 3, 1.);
  for (int r = 1; r <= 3; ++r) raw.b.add_entry(r, 1.);
  for (int i = 0; i < 2; ++i) {
    raw.C.add_entry(i, 4+i, 1.);
    raw.D.add_entry(2+i, 4+i, 1.);
    raw.b.add_entry(4+i, 1.);
  }
  return raw;
}

bool safe_lower(const price::Result& result, double optimum) {
  return std::isfinite(result.lower_bound) && result.lower_bound >= 0. &&
         result.lower_bound <= optimum + 1e-9;
}
}  // namespace

int main() {
  unsetenv("HBS_VECTOR_PRICE_WORK_SCALE");
  check(price::root_work_scale() == 1, "default work limits remain unchanged");
  setenv("HBS_VECTOR_PRICE_WORK_SCALE", "4", 1);
  check(price::root_work_scale() == 4, "research work factor admits fourfold finite effort");
  setenv("HBS_VECTOR_PRICE_WORK_SCALE", "1000", 1);
  check(price::root_work_scale() == 10, "research work factor has a tenfold ceiling");
  for (const char* value : {"0", "-1", "2.5", "nan", "inf", "bad"}) {
    setenv("HBS_VECTOR_PRICE_WORK_SCALE", value, 1);
    check(price::root_work_scale() == 1, "invalid work factor retains ordinary limits");
  }
  unsetenv("HBS_VECTOR_PRICE_WORK_SCALE");
  unsetenv("HBS_VECTOR_PRICE_PRIMAL");
  unsetenv("HBS_VECTOR_PRICE_SECONDS");
  check(price::root_time_limit() == 10., "default price preparation cap is ten seconds");
  setenv("HBS_VECTOR_PRICE_SECONDS", "30", 1);
  check(price::root_time_limit() == 30., "research cap admits thirty seconds");
  setenv("HBS_VECTOR_PRICE_SECONDS", "1000", 1);
  check(price::root_time_limit() == 60., "research wall cap cannot exceed sixty seconds");
  for (const char* value : {"bad", "nan", "inf", "-1"}) {
    setenv("HBS_VECTOR_PRICE_SECONDS", value, 1);
    check(price::root_time_limit() == 10., "invalid wall cap returns the ten-second default");
  }
  setenv("HBS_VECTOR_PRICE_SECONDS", "0", 1);
  check(price::root_time_limit() == 0., "zero wall cap explicitly skips price preparation");
  unsetenv("HBS_VECTOR_PRICE_SECONDS");
  const double optimum = 2./3.;
  // Every leader choice has x_i<=1/2, hence y=(1/3,1/3) remains feasible.
  // Adding the two follower rows proves 3(y0+y1)<=2. Thus both rows bind
  // at a follower optimum, for every feasible leader, and the value is2/3.
  // Searching only the scalar coordinate axes instead yields3/4, an unsafe
  // lower bound: the joint price (1/3,1/3) must be represented by the cover.
  const auto raw = make_two_resources();
  price::Data data;
  std::string reason;
  check(price::detect(raw, data, reason) && data.follower_rows.size() == 2,
        "two noncollinear genuine follower resources are admitted");
  check(!highs::bilevel::core::critical_price_bound::detect(raw).valid,
        "the scalar-price detector refuses this genuine two-resource model");
  price::Settings full;
  full.time_limit = 3.; full.relative_gap = 1e-7;
  const auto solved = price::compute_bound(data, full);
  check(safe_lower(solved, optimum) && solved.lower_bound >= optimum-1e-5 &&
        solved.status == price::Status::kOptimal && solved.has_incumbent &&
        std::abs(solved.upper_bound-optimum) < 1e-5 && solved.price_dimensions == 2,
        "joint-price cover closes the analytically known two-resource value");
  price::Settings compact = full;
  compact.compact_relaxation = true;
  const auto compact_solved = price::compute_bound(data, compact);
  check(safe_lower(compact_solved, optimum) &&
        compact_solved.status == price::Status::kOptimal &&
        compact_solved.lower_bound >= optimum-1e-5 &&
        std::abs(compact_solved.upper_bound-optimum) < 1e-5 &&
        compact_solved.relaxation_columns == 6 && compact_solved.relaxation_rows == 5 &&
        solved.relaxation_columns == 8 && solved.relaxation_rows == 11,
        "projected compact relaxation certifies the independent joint optimum with fewer columns and rows");

  price::Settings root_only = full;
  root_only.max_splits = 0;
  const auto root = price::compute_bound(data, root_only);
  check(safe_lower(root, optimum) && root.lp_solves > 0 && root.splits == 0,
        "a root-only search retains a conservative lower bound without full convergence");
  auto compact_root_settings = compact;
  compact_root_settings.max_splits = 0;
  const auto compact_root = price::compute_bound(data, compact_root_settings);
  check(safe_lower(compact_root, optimum) && compact_root.splits == 0 &&
        std::abs(compact_root.lower_bound-root.lower_bound) < 1e-6,
        "compact projection preserves the original root relaxation bound");
  auto compact_interrupted_settings = compact;
  compact_interrupted_settings.max_lp_solves = compact_root.lp_solves+1;
  const auto compact_interrupted = price::compute_bound(data, compact_interrupted_settings);
  check(compact_interrupted.status == price::Status::kSearchLimit &&
        safe_lower(compact_interrupted, optimum) && compact_interrupted.active_boxes > 0,
        "compact interrupted search retains complete unresolved price coverage");
  // Stop after root preparation plus one LP: the next tree pass pops its
  // parent before doing heuristic/child work. That uncovered parent must
  // remain represented if the work allowance interrupts the pass.
  if (root.status != price::Status::kOptimal) {
    price::Settings interrupted = full;
    interrupted.max_lp_solves = root.lp_solves+1;
    const auto partial = price::compute_bound(data, interrupted);
    check(partial.status == price::Status::kSearchLimit &&
          safe_lower(partial, optimum) && partial.active_boxes > 0 &&
          partial.lower_bound >= root.lower_bound-1e-9,
          "interrupted tree work retains complete parent coverage and its safe bound");
  } else {
    check(false, "interruption control requires a live open root cover");
  }
  const auto combined_forward = price::combine_independent_covers(root, compact_solved);
  const auto combined_reverse = price::combine_independent_covers(compact_solved, root);
  for (const auto* combined : {&combined_forward, &combined_reverse})
    check(safe_lower(*combined, optimum) &&
          combined->lower_bound == std::max(root.lower_bound, compact_solved.lower_bound) &&
          combined->upper_bound == std::min(root.upper_bound, compact_solved.upper_bound) &&
          combined->has_incumbent &&
          ((root.upper_bound <= compact_solved.upper_bound && combined->x == root.x &&
            combined->y == root.y && combined->pi == root.pi && combined->q == root.q) ||
           (compact_solved.upper_bound <= root.upper_bound && combined->x == compact_solved.x &&
            combined->y == compact_solved.y && combined->pi == compact_solved.pi &&
            combined->q == compact_solved.q)) &&
          combined->lp_solves == root.lp_solves + compact_solved.lp_solves &&
          combined->simplex_iterations == root.simplex_iterations + compact_solved.simplex_iterations &&
          combined->splits == root.splits + compact_solved.splits,
          "independent complete covers retain the strongest bound and best feasible witness with cumulative work");
  auto no_witness = root;
  no_witness.has_incumbent = false;
  const auto retained = price::combine_independent_covers(compact_solved, no_witness);
  check(retained.has_incumbent && retained.x == compact_solved.x &&
        retained.y == compact_solved.y && safe_lower(retained, optimum),
        "an interrupted retry with no witness preserves the earlier valid primal candidate");

  price::Settings zero_time = full; zero_time.time_limit = 0.;
  const auto timed = price::compute_bound(data, zero_time);
  check(safe_lower(timed, optimum) && timed.lower_bound == 0. &&
        timed.status != price::Status::kOptimal,
        "no-time stop yields the independent zero lower bound");

  auto mismatch = raw; mismatch.du.clear(); mismatch.du.add_entry(2, 1.1);
  mismatch.du.add_entry(3, 1.);
  check(!price::detect(mismatch, data, reason), "nonzero-sum objective is refused");
  auto coupled = raw; coupled.B.add_entry(2, 0, -.1);
  check(!price::detect(coupled, data, reason), "follower-dependent leader row is refused");
  auto equality = raw; equality.constraint_sense[1] = '=';
  check(!price::detect(equality, data, reason), "follower equality is refused");

  const auto three_resources = make_three_resources();
  check(price::detect(three_resources, data, reason) && data.follower_rows.size() == 3,
        "three-resource control is valid for the broader explicit research path");
  unsetenv("HBS_VECTOR_PRICE_BOUND");
  check(price::enabled_for(raw), "unset gate automatically admits strict two-resource structure");
  check(!price::enabled_for(three_resources),
        "unset gate leaves other resource dimensions outside automatic activation");
  check(!price::enabled_for(mismatch),
        "unset gate refuses unsupported objectives even with two resource rows");

  Highs target;
  util::hgs_init(target); util::ModelBuilder::hpr(target, raw);
  const int original_rows = target.getNumRow();
  setenv("HBS_VECTOR_PRICE_BOUND", "0", 1);
  const auto off = price::add_root_bound(target, raw, 3., full);
  check(!price::enabled_for(raw) && !off.enabled && target.getNumRow() == original_rows,
        "explicit opt-out control does not change target");
  setenv("HBS_VECTOR_PRICE_PRIMAL", "1", 1);
  const auto primal_only = price::add_root_bound(target, raw, 3., full);
  check(primal_only.enabled && primal_only.has_primal && primal_only.added == 0 &&
        primal_only.x.size() == 2 && primal_only.y.size() == 2 &&
        target.getNumRow() == original_rows &&
        price::make_primal_heuristic(primal_only) != nullptr,
        "primal-only search preserves target rows and exports a finite candidate");
  unsetenv("HBS_VECTOR_PRICE_PRIMAL");
  unsetenv("HBS_VECTOR_PRICE_BOUND");
  const auto on = price::add_root_bound(target, raw, 3., full);
  check(on.enabled && on.matched && on.added == 1 &&
        target.getNumRow() == original_rows+1,
        "automatic two-resource gate appends exactly one global objective row");
  check(on.witness_fingerprint != "none" &&
        on.witness_fingerprint == primal_only.witness_fingerprint &&
        on.search_upper_bound == primal_only.search_upper_bound &&
        on.lp_solves == primal_only.lp_solves && on.splits == primal_only.splits,
        "row-only and primal-only retain the identical converged private search witness");
  util::hgs_optimize(target);
  check(target.getModelStatus() == HighsModelStatus::kOptimal &&
        std::abs(target.getObjectiveValue()-optimum) < 1e-5,
        "delivered objective row raises the HPR bound to the two-resource value");

  setenv("HBS_VECTOR_PRICE_BOUND", "1", 1);
  check(price::enabled_for(three_resources),
        "explicit enable retains the broader multi-resource research configuration");

  Highs no_time;
  util::hgs_init(no_time); util::ModelBuilder::hpr(no_time, raw);
  const auto not_started = price::add_root_bound(no_time, raw, 0., full);
  check(not_started.added == 0 && no_time.getNumRow() == original_rows,
        "exhausted root wall allowance adds no row");
  setenv("HBS_VECTOR_PRICE_SECONDS", "0", 1);
  const auto disabled_budget = price::add_root_bound(no_time, raw, 3., full);
  check(disabled_budget.added == 0 && disabled_budget.lp_solves == 0 &&
        !disabled_budget.has_primal && no_time.getNumRow() == original_rows,
        "explicit zero environment allowance does no auxiliary LP work or model mutation");
  unsetenv("HBS_VECTOR_PRICE_SECONDS");

  const auto binary_raw = make_two_resources({1.,1.}, true);
  Highs annotated;
  util::hgs_init(annotated); util::ModelBuilder::hpr(annotated, binary_raw);
  check(annotated.addComplementarityPair(2, 3) == HighsStatus::kOk,
        "preservation control registers a continuous-column pair");
  const auto types = annotated.getLp().integrality_;
  const auto pairs = annotated.getLp().bilevel_.pairs;
  const auto annotated_stats = price::add_root_bound(annotated, binary_raw, 3., full);
  check(annotated_stats.added == 1 && annotated.getNumCol() == 4 &&
        annotated.getLp().integrality_ == types && pairs.size() == 1 &&
        annotated.getLp().bilevel_.pairs.size() == 1 &&
        annotated.getLp().bilevel_.pairs[0].first == pairs[0].first &&
        annotated.getLp().bilevel_.pairs[0].second == pairs[0].second,
        "private search preserves original target integer types and pair indices");

  // With profit(3,1), y0=1/2 is always feasible and value3/2 is attainable
  // at x0=1/2: 3y0+y1 <= (2y0+y1)+y0 <=1+1/2. Dropping y1's coefficient
  // requires subtracting its genuine maximum contribution1 from the RHS.
  const auto dropped_raw = make_two_resources({3.,1.});
  Highs dropping;
  util::hgs_init(dropping); util::ModelBuilder::hpr(dropping, dropped_raw);
  dropping.setOptionValue("small_matrix_value", 1.5);
  const auto dropped = price::add_root_bound(dropping, dropped_raw, 3., full);
  // A bounded cover search may stop below the exact optimum. Check the
  // coefficient compensation against its actual certified bound instead.
  const double compensated_rhs = dropped.certified_lower_bound-1.;
  check(dropped.added == 1 && dropped.certified_lower_bound >= 1.49 &&
        dropped.certified_lower_bound <= 1.5+1e-9 &&
        dropping.getLp().row_lower_.back() <= .5+1e-9 &&
        dropping.getLp().row_lower_.back() <= compensated_rhs+1e-12 &&
        dropping.getLp().row_lower_.back() >= compensated_rhs-1e-12,
        "omitted positive profit coefficient is compensated in delivered RHS");
  unsetenv("HBS_VECTOR_PRICE_BOUND");
  return hbs_test::failures ? 1 : 0;
}
