// -----------------------------------------------------------------------------
/// @file
/// @brief  ComplementarityBranchingPolicy: registry, built-in rules, engine
///         contracts (mip/HighsComplementarityBranching.h).
///
///         Two layers:
///          - CONTROLLED unit tests of the policy side: hand-built candidate
///            lists fed to the built-in rules and stages, pinning tie-breaking
///            (strict >, first wins), the tiny-product case, the pseudocost
///            fallback, the lambda-cleanup re-rank and the leverage promotion.
///          - END-TO-END solves of small complementarity models through the
///            public Highs API with policies registered by name, exactly as an
///            application would: an example rule, a RECORDING rule that checks
///            the engine's candidate contract at every call (violated, child
///            strictly tightens, side-aware pin incl. the flip, row pairs,
///            upper-side column pairs), and two misbehaving rules (abstain /
///            out-of-range index) that the engine's safety net must absorb.
///            Every solve is checked against an optimum ENUMERATED with plain
///            LPs over all pair sides.
///
///         The example policy (`ExampleLargestDualPolicy`) is the template a
///         new rule follows: implement select(), register a factory, select
///         it with mip_complementarity_branching_policy.  Nothing in
///         HighsSearch is touched.
// -----------------------------------------------------------------------------

#define CATCH_CONFIG_MAIN
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "Highs.h"
#include "catch.hpp"
#include "lp_iface/LpSolverInterface.h"
#include "mip/HighsComplementarityBranching.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsPseudocost.h"

namespace {

using Source = HighsComplBranchSelection::Source;
using PairValue = HighsMipSolverData::ComplementarityPairValue;

// ---------------------------------------------------------------------------
// The example rule: branch on the violated candidate with the largest dual
// value (first wins on ties).  Registered through the public API only.
// ---------------------------------------------------------------------------
class ExampleLargestDualPolicy : public ComplementarityBranchingPolicy {
 public:
  const char* name() const override { return "example-largest-dual"; }
  HighsComplBranchSelection select(
      const HighsComplBranchContext& ctx) override {
    ++calls();
    HighsComplBranchSelection sel;
    for (size_t k = 0; k < ctx.candidates.size(); ++k) {
      const double d = std::fabs(ctx.candidates[k].value.dual);
      if (sel.empty() || d > sel.score) {
        sel.source = Source::kViolated;
        sel.index = (HighsInt)k;
        sel.score = d;
      }
    }
    return sel;
  }
  static int& calls() {
    static int n = 0;
    return n;
  }
};

const ComplementarityBranchingPolicyRegistrar kExampleRegistrar(
    "example-largest-dual", "test: largest |lambda| first", [] {
      return std::unique_ptr<ComplementarityBranchingPolicy>(
          new ExampleLargestDualPolicy());
    });

// ---------------------------------------------------------------------------
// The worked example of highs/bilevel/docs/branching_policies.md: branch on
// the violated pair with the smallest pair index.  Kept here, compiled and
// solved, so the documented code cannot rot -- edit both together.
// ---------------------------------------------------------------------------
// [doc-example-begin]
class SmallestIndexPolicy : public ComplementarityBranchingPolicy {
 public:
  const char* name() const override { return "smallest-index"; }

  HighsComplBranchSelection select(
      const HighsComplBranchContext& ctx) override {
    HighsComplBranchSelection sel;  // empty = abstain
    for (size_t k = 0; k < ctx.candidates.size(); ++k) {
      const HighsInt pair = ctx.candidates[k].pair_index;
      if (sel.empty() || pair < ctx.candidates[(size_t)sel.index].pair_index) {
        sel.source = HighsComplBranchSelection::Source::kViolated;
        sel.index = (HighsInt)k;
        sel.score = -(double)pair;  // diagnostic only (HBS_BRANCH_TRACE)
      }
    }
    return sel;
  }
};

const ComplementarityBranchingPolicyRegistrar kSmallestIndexRegistrar(
    "smallest-index", "branch on the violated pair with the smallest index",
    [] {
      return std::unique_ptr<ComplementarityBranchingPolicy>(
          new SmallestIndexPolicy());
    });
// [doc-example-end]

// Records what the engine offers and checks the candidate contract; then
// defers to the built-in product rule.
struct RecordStats {
  int calls = 0;
  int candidates = 0;
  int row_candidates = 0;
  int upper_side_candidates = 0;  // column pairs pinned with kLower
  int flipped = 0;
  int contract_violations = 0;
};
RecordStats& recordStats() {
  static RecordStats s;
  return s;
}

class RecordingPolicy : public ComplementarityBranchingPolicy {
 public:
  RecordingPolicy()
      : inner_("max-product", complBranchScoreProduct, true, true) {}
  const char* name() const override { return "test-recording"; }
  HighsComplBranchSelection select(
      const HighsComplBranchContext& ctx) override {
    RecordStats& st = recordStats();
    ++st.calls;
    if (ctx.candidates.empty()) ++st.contract_violations;
    for (const HighsComplBranchCandidate& c : ctx.candidates) {
      ++st.candidates;
      const PairValue& pv = c.value;
      // violated by the per-part test
      if (!pv.valid || !(pv.violation > ctx.feastol)) ++st.contract_violations;
      if (pv.is_row) {
        ++st.row_candidates;
        // the row-active child strictly tightens the local row bounds
        const bool tightens = pv.row_boundtype == HighsBoundType::kLower
                                  ? pv.row_boundval > c.primal_lower
                                  : pv.row_boundval < c.primal_upper;
        if (!tightens) ++st.contract_violations;
      } else {
        if (pv.col_boundtype == HighsBoundType::kLower)
          ++st.upper_side_candidates;
        if (c.pin_flipped) ++st.flipped;
        const bool tightens = pv.col_boundtype == HighsBoundType::kUpper
                                  ? pv.col_boundval < c.primal_upper
                                  : pv.col_boundval > c.primal_lower;
        if (!tightens) ++st.contract_violations;
      }
      // the sibling child (dual := 0) must also be a real dichotomy side
      if (!(c.dual_upper >= c.dual_lower)) ++st.contract_violations;
    }
    return inner_.select(ctx);
  }

 private:
  HighsComplBranchingScoredPolicy inner_;
};

int& abstainCalls() {
  static int n = 0;
  return n;
}
class AbstainPolicy : public ComplementarityBranchingPolicy {
 public:
  const char* name() const override { return "test-abstain"; }
  HighsComplBranchSelection select(const HighsComplBranchContext&) override {
    ++abstainCalls();
    return HighsComplBranchSelection();
  }
};
class GarbagePolicy : public ComplementarityBranchingPolicy {
 public:
  const char* name() const override { return "test-garbage"; }
  HighsComplBranchSelection select(
      const HighsComplBranchContext& ctx) override {
    HighsComplBranchSelection sel;
    sel.source = Source::kPromoted;
    sel.index = (HighsInt)ctx.promoted.size() + 7;  // out of range
    return sel;
  }
};

void registerTestPolicies() {
  ComplementarityBranchingPolicyRegistry::registerPolicy(
      "test-recording", "test", [] {
        return std::unique_ptr<ComplementarityBranchingPolicy>(
            new RecordingPolicy());
      });
  ComplementarityBranchingPolicyRegistry::registerPolicy(
      "test-abstain", "test", [] {
        return std::unique_ptr<ComplementarityBranchingPolicy>(
            new AbstainPolicy());
      });
  ComplementarityBranchingPolicyRegistry::registerPolicy(
      "test-garbage", "test", [] {
        return std::unique_ptr<ComplementarityBranchingPolicy>(
            new GarbagePolicy());
      });
}

// ---------------------------------------------------------------------------
// Candidate builders for the controlled tests.
// ---------------------------------------------------------------------------
HighsComplBranchCandidate colCand(HighsInt pair, HighsInt s, HighsInt lam,
                                  double primal, double dual,
                                  bool upper_side = false) {
  HighsComplBranchCandidate c;
  c.pair_index = pair;
  PairValue& v = c.value;
  v.valid = true;
  v.is_row = false;
  v.primal_col = s;
  v.dual_col = lam;
  v.primal = primal;
  v.dual = dual;
  v.violation = std::min(std::fabs(primal), std::fabs(dual));
  v.col_boundtype =
      upper_side ? HighsBoundType::kLower : HighsBoundType::kUpper;
  v.col_boundval = upper_side ? 10.0 : 0.0;
  v.col_value = upper_side ? 10.0 - primal : primal;
  c.primal_lower = 0.0;
  c.primal_upper = 10.0;
  c.dual_lower = 0.0;
  c.dual_upper = 10.0;
  return c;
}

HighsComplBranchCandidate rowCand(HighsInt pair, HighsInt row, HighsInt lam,
                                  double primal, double dual) {
  HighsComplBranchCandidate c;
  c.pair_index = pair;
  PairValue& v = c.value;
  v.valid = true;
  v.is_row = true;
  v.row = row;
  v.dual_col = lam;
  v.primal = primal;
  v.dual = dual;
  v.violation = std::min(std::fabs(primal), std::fabs(dual));
  v.row_boundtype = HighsBoundType::kLower;
  v.row_boundval = 5.0;
  v.row_activity = 5.0 - primal;
  c.primal_lower = -kHighsInf;
  c.primal_upper = 5.0;
  c.dual_lower = 0.0;
  c.dual_upper = 10.0;
  return c;
}

HighsComplBranchSelection runBuiltin(const std::string& name,
                                     const HighsComplBranchContext& ctx) {
  std::unique_ptr<ComplementarityBranchingPolicy> p =
      ComplementarityBranchingPolicyRegistry::create(name);
  REQUIRE(p != nullptr);
  REQUIRE(name == p->name());
  return p->select(ctx);
}

const double kFeastol = 1e-6;

}  // namespace

// ===========================================================================
// Registry and option resolution
// ===========================================================================
TEST_CASE("compl-branching-registry", "[compl_branching]") {
  registerTestPolicies();
  for (const char* n :
       {"max-product", "pseudocost", "probe", "maxminviolation"})
    REQUIRE(ComplementarityBranchingPolicyRegistry::contains(n));
  REQUIRE(kExampleRegistrar.ok());
  REQUIRE(
      ComplementarityBranchingPolicyRegistry::contains("example-largest-dual"));
  // duplicates (including the built-ins), empty names and empty factories
  // are refused
  auto f = [] {
    return std::unique_ptr<ComplementarityBranchingPolicy>(
        new ExampleLargestDualPolicy());
  };
  REQUIRE(!ComplementarityBranchingPolicyRegistry::registerPolicy("max-product",
                                                                  "", f));
  REQUIRE(!ComplementarityBranchingPolicyRegistry::registerPolicy(
      "example-largest-dual", "", f));
  REQUIRE(!ComplementarityBranchingPolicyRegistry::registerPolicy("", "", f));
  REQUIRE(!ComplementarityBranchingPolicyRegistry::registerPolicy(
      "test-null", "", ComplementarityBranchingPolicyRegistry::Factory()));
  REQUIRE(ComplementarityBranchingPolicyRegistry::create("no-such-policy") ==
          nullptr);
  std::unique_ptr<ComplementarityBranchingPolicy> p =
      ComplementarityBranchingPolicyRegistry::create("example-largest-dual");
  REQUIRE(p != nullptr);
  REQUIRE(std::string(p->name()) == "example-largest-dual");
  const std::vector<std::string> names =
      ComplementarityBranchingPolicyRegistry::names();
  REQUIRE(std::is_sorted(names.begin(), names.end()));
}

TEST_CASE("compl-branching-option-resolution", "[compl_branching]") {
  HighsOptions options;
  REQUIRE(options.mip_complementarity_branching_policy.empty());
  const char* expect[] = {"max-product", "pseudocost", "probe",
                          "maxminviolation"};
  for (HighsInt rule = 0; rule <= 3; ++rule) {
    options.mip_complementarity_branching_rule = rule;
    REQUIRE(complementarityBranchingPolicyName(options) == expect[rule]);
    // only rule 2 warm-starts pseudocosts from the root probe
    REQUIRE(complementarityBranchingSeedsPseudocost(options) == (rule == 2));
  }
  // a registered name wins over the int rule
  options.mip_complementarity_branching_rule = 3;
  options.mip_complementarity_branching_policy = "probe";
  REQUIRE(complementarityBranchingPolicyName(options) == "probe");
  REQUIRE(complementarityBranchingSeedsPseudocost(options));
  options.mip_complementarity_branching_policy = "example-largest-dual";
  REQUIRE(complementarityBranchingPolicyName(options) ==
          "example-largest-dual");
  REQUIRE(!complementarityBranchingSeedsPseudocost(options));
  // an unknown name falls back to the int rule
  bool unknown = false;
  options.mip_complementarity_branching_policy = "no-such-policy";
  REQUIRE(complementarityBranchingPolicyName(options, &unknown) ==
          "maxminviolation");
  REQUIRE(unknown);
  // and the option is settable through Highs by name
  Highs highs;
  highs.setOptionValue("output_flag", false);
  REQUIRE(highs.setOptionValue("mip_complementarity_branching_policy",
                               "example-largest-dual") == HighsStatus::kOk);
  std::string value;
  REQUIRE(highs.getOptionValue("mip_complementarity_branching_policy", value) ==
          HighsStatus::kOk);
  REQUIRE(value == "example-largest-dual");
}

// ===========================================================================
// Controlled tests of the built-in rules and stages
// ===========================================================================
TEST_CASE("compl-branching-product-tiebreak", "[compl_branching]") {
  // equal products: the FIRST in list order wins (strict >)
  std::vector<HighsComplBranchCandidate> cands = {colCand(0, 0, 10, 1.0, 2.0),
                                                  colCand(1, 1, 11, 2.0, 1.0),
                                                  colCand(2, 2, 12, 0.5, 3.0)};
  std::vector<HighsComplBranchCandidate> promoted;
  HighsComplBranchContext ctx(cands, promoted, kFeastol);
  HighsComplBranchSelection sel = runBuiltin("max-product", ctx);
  REQUIRE(sel.source == Source::kViolated);
  REQUIRE(sel.index == 0);
  REQUIRE(sel.score == 2.0);
  // maxminviolation scores min(|s|,|lam|): 1, 1, 0.5 -> first again
  sel = runBuiltin("maxminviolation", ctx);
  REQUIRE(sel.index == 0);
  // ... and the rules genuinely differ: (0.5 x 30) has the largest product
  // but the smallest min
  cands.push_back(colCand(3, 3, 13, 0.5, 30.0));
  sel = runBuiltin("max-product", ctx);
  REQUIRE(sel.index == 3);
  sel = runBuiltin("maxminviolation", ctx);
  REQUIRE(sel.index == 0);
}

TEST_CASE("compl-branching-tiny-product", "[compl_branching]") {
  // min(|s|,|lam|) > feastol but s*lam < feastol: still a candidate, and
  // the argmax starting from -inf must select it
  std::vector<HighsComplBranchCandidate> cands = {
      colCand(0, 0, 10, 2e-6, 1e-2)};
  REQUIRE(cands[0].value.violation > kFeastol);
  REQUIRE(cands[0].value.primal * cands[0].value.dual < kFeastol);
  std::vector<HighsComplBranchCandidate> promoted;
  HighsComplBranchContext ctx(cands, promoted, kFeastol);
  for (const char* n :
       {"max-product", "pseudocost", "probe", "maxminviolation"}) {
    HighsComplBranchSelection sel = runBuiltin(n, ctx);
    REQUIRE(sel.source == Source::kViolated);
    REQUIRE(sel.index == 0);
  }
}

TEST_CASE("compl-branching-row-and-upper-side-pairs", "[compl_branching]") {
  // a row pair and an upper-side column pair compete with a lower-side one
  std::vector<HighsComplBranchCandidate> cands = {
      colCand(0, 0, 10, 1.0, 1.0), rowCand(1, 3, 11, 2.0, 2.0),
      colCand(2, 2, 12, 3.0, 1.5, /*upper_side=*/true)};
  std::vector<HighsComplBranchCandidate> promoted;
  HighsComplBranchContext ctx(cands, promoted, kFeastol);
  HighsComplBranchSelection sel = runBuiltin("max-product", ctx);
  REQUIRE(sel.index == 2);  // 4.5 > 4 > 1
  REQUIRE(cands[sel.index].value.col_boundtype == HighsBoundType::kLower);
  cands[2].value.dual = 1.0;  // now the row pair wins (4 > 3)
  sel = runBuiltin("max-product", ctx);
  REQUIRE(sel.index == 1);
  REQUIRE(cands[sel.index].value.is_row);
}

TEST_CASE("compl-branching-pseudocost-fallback", "[compl_branching]") {
  std::vector<HighsComplBranchCandidate> cands = {colCand(0, 0, 4, 1.0, 1.0),
                                                  colCand(1, 1, 5, 0.5, 4.0),
                                                  rowCand(2, 0, 6, 1.0, 1.5)};
  std::vector<HighsComplBranchCandidate> promoted;
  HighsComplBranchContext ctx(cands, promoted, kFeastol);
  const HighsComplBranchSelection product = runBuiltin("max-product", ctx);
  REQUIRE(product.index == 1);
  // no pseudocost object: rules 1/2 are the product rule
  REQUIRE(runBuiltin("pseudocost", ctx).index == product.index);
  REQUIRE(runBuiltin("probe", ctx).index == product.index);

  // A real pseudocost store with zero average pseudocost: still the product.
  HighsCallback callback(nullptr);
  HighsOptions options;
  HighsLp lp;
  lp.num_col_ = 8;
  lp.num_row_ = 0;
  lp.col_cost_.assign(8, 0.0);
  lp.col_lower_.assign(8, 0.0);
  lp.col_upper_.assign(8, 10.0);
  lp.a_matrix_.start_.assign(9, 0);
  HighsSolution solution;
  HighsMipSolver mipsolver(callback, options, lp, solution);
  HighsPseudocost pseudocost(mipsolver);
  REQUIRE(pseudocost.getAvgPseudocost() == 0.0);
  ctx.pseudocost = &pseudocost;
  REQUIRE(runBuiltin("pseudocost", ctx).index == product.index);
  REQUIRE(runBuiltin("pseudocost", ctx).score == product.score);

  // Make pseudocosts informative: column 0 / dual 4 become very expensive to
  // move, so pair 0 now scores highest; the row pair keeps its product.
  pseudocost.setMinReliable(0);
  pseudocost.addObservation(0, -1.0, 100.0);
  pseudocost.addObservation(4, -1.0, 100.0);
  pseudocost.addObservation(1, -1.0, 0.01);
  pseudocost.addObservation(5, -1.0, 0.01);
  REQUIRE(pseudocost.getAvgPseudocost() > 0.0);
  HighsComplBranchSelection pcsel = runBuiltin("pseudocost", ctx);
  REQUIRE(pcsel.index == 0);
  REQUIRE(pcsel.score == pseudocost.getPseudocostDownByDelta(0, 1.0) *
                             pseudocost.getPseudocostDownByDelta(4, 1.0));
}

TEST_CASE("compl-branching-cleanup-rerank", "[compl_branching]") {
  std::vector<HighsComplBranchCandidate> cands = {colCand(0, 0, 10, 1.0, 5.0),
                                                  colCand(1, 1, 11, 2.0, 1.0),
                                                  rowCand(2, 0, 12, 1.0, 0.5)};
  std::vector<HighsComplBranchCandidate> promoted;
  HighsComplBranchContext ctx(cands, promoted, kFeastol);
  REQUIRE(runBuiltin("max-product", ctx).index == 0);  // raw: 5 > 2 > 0.5

  // cleaned duals (indexed by PAIR index) move the pick to pair 1
  std::vector<double> cleaned = {0.0, 3.0, 1.0};
  ctx.cleaned_dual = &cleaned;
  HighsComplBranchSelection sel = runBuiltin("max-product", ctx);
  REQUIRE(sel.index == 1);
  REQUIRE(sel.cleanup_changed_pick);
  REQUIRE(sel.score == 5.0);  // diagnostic score stays the raw winner's
  // the re-rank is a product-rule stage only
  REQUIRE(runBuiltin("maxminviolation", ctx).index == 0);
  REQUIRE(!runBuiltin("pseudocost", ctx).cleanup_changed_pick);

  // the cleanup zeroed every candidate's dual: the raw pick stands
  cleaned.assign(3, 0.0);
  sel = runBuiltin("max-product", ctx);
  REQUIRE(sel.index == 0);
  REQUIRE(!sel.cleanup_changed_pick);

  // a cleaned winner on the SAME pair is not counted as a change
  cleaned = {9.0, 1.0, 0.0};
  bool changed = true;
  REQUIRE(complBranchCleanupRerank(ctx, 0, &changed) == 0);
  REQUIRE(!changed);
}

TEST_CASE("compl-branching-promotion", "[compl_branching]") {
  std::vector<HighsComplBranchCandidate> cands = {colCand(0, 0, 10, 1.0, 2.0)};
  // promoted pairs are open but need not be violated (dual at 0 in the LP)
  std::vector<HighsComplBranchCandidate> promoted = {
      colCand(5, 5, 15, 1.0, 0.0), colCand(6, 6, 16, 1.0, 0.0)};
  HighsComplBranchContext ctx(cands, promoted, kFeastol);
  for (const char* n :
       {"max-product", "pseudocost", "probe", "maxminviolation"}) {
    HighsComplBranchSelection sel = runBuiltin(n, ctx);
    REQUIRE(sel.source == Source::kPromoted);
    REQUIRE(sel.index == 0);  // the first (best) promoted pair
  }
  // promotion only REORDERS: an empty selection stays empty
  HighsComplBranchSelection none;
  complBranchPromote(ctx, none);
  REQUIRE(none.empty());
}

// ===========================================================================
// End-to-end: small complementarity models through the public API
// ===========================================================================
namespace {

struct PairSpec {
  HighsInt s;
  HighsInt lam;
  bool at_upper;
};
struct RowPairSpec {
  HighsInt row;
  HighsInt lam;
};

struct ComplModel {
  HighsLp lp;
  std::vector<PairSpec> pairs;
  std::vector<RowPairSpec> row_pairs;
};

// Brute-force optimum: every pair side combination as a plain LP.
double enumerateOptimum(const ComplModel& m) {
  const size_t k = m.pairs.size() + m.row_pairs.size();
  double best = kHighsInf;
  for (size_t mask = 0; mask < (size_t(1) << k); ++mask) {
    HighsLp lp = m.lp;
    lp.integrality_.clear();
    for (size_t i = 0; i < k; ++i) {
      const bool primal_side = (mask >> i) & 1;
      if (i < m.pairs.size()) {
        const PairSpec& p = m.pairs[i];
        if (primal_side) {
          if (p.at_upper)
            lp.col_lower_[p.s] = lp.col_upper_[p.s];
          else
            lp.col_upper_[p.s] = lp.col_lower_[p.s];
        } else {
          lp.col_upper_[p.lam] = 0.0;
        }
      } else {
        const RowPairSpec& r = m.row_pairs[i - m.pairs.size()];
        if (primal_side)
          lp.row_lower_[r.row] = lp.row_upper_[r.row];  // <= row active
        else
          lp.col_upper_[r.lam] = 0.0;
      }
    }
    Highs h;
    h.setOptionValue("output_flag", false);
    h.passModel(lp);
    h.run();
    if (h.getModelStatus() == HighsModelStatus::kOptimal)
      best = std::min(best, h.getInfo().objective_function_value);
  }
  return best;
}

double solveWithPolicy(const ComplModel& m, const std::string& policy,
                       HighsInt rule = 0) {
  Highs h;
  h.setOptionValue("output_flag", false);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("mip_complementarity_branching_rule", rule);
  REQUIRE(h.setOptionValue("mip_complementarity_branching_policy", policy) ==
          HighsStatus::kOk);
  REQUIRE(h.passModel(m.lp) == HighsStatus::kOk);
  for (const PairSpec& p : m.pairs)
    REQUIRE(h.addComplementarityPair(p.s, p.lam, p.at_upper) ==
            HighsStatus::kOk);
  for (const RowPairSpec& r : m.row_pairs)
    REQUIRE(h.addComplementarityRowPair(r.row, r.lam, 1) == HighsStatus::kOk);
  h.run();
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  return h.getInfo().objective_function_value;
}

// x_i and y_i complementary at their lower bound 0, u_i complementary to
// v_i at u_i's UPPER bound, and a row pair (sum_i x_i <= cap, w); a knapsack
// row couples everything so the LP relaxation violates many pairs at once.
ComplModel buildModel(HighsInt n) {
  ComplModel m;
  // columns: x (n), y (n), u (n), v (n), w
  const HighsInt ncol = 4 * n + 1;
  HighsLp& lp = m.lp;
  lp.num_col_ = ncol;
  lp.sense_ = ObjSense::kMinimize;
  lp.col_cost_.assign(ncol, 0.0);
  lp.col_lower_.assign(ncol, 0.0);
  lp.col_upper_.assign(ncol, 1.0);
  for (HighsInt i = 0; i < n; ++i) {
    lp.col_cost_[i] = -(1.0 + 0.37 * i);            // x_i
    lp.col_cost_[n + i] = -(1.3 + 0.21 * (n - i));  // y_i
    lp.col_cost_[2 * n + i] = 0.5 + 0.11 * i;       // u_i (wants 0)
    lp.col_cost_[3 * n + i] = -(0.8 + 0.17 * i);    // v_i
    lp.col_upper_[2 * n + i] = 2.0;                 // u_i in [0,2]
  }
  lp.col_cost_[4 * n] = -1.7;  // w
  // rows: 0: sum x_i <= cap (the row pair's row)
  //       1: sum (x_i + y_i + 0.5 v_i) <= 0.6 n (knapsack)
  std::vector<std::vector<std::pair<HighsInt, double>>> rows(2);
  for (HighsInt i = 0; i < n; ++i) {
    rows[0].push_back({i, 1.0});
    rows[1].push_back({i, 1.0});
    rows[1].push_back({n + i, 1.0});
    rows[1].push_back({3 * n + i, 0.5});
  }
  lp.num_row_ = 2;
  lp.row_lower_ = {-kHighsInf, -kHighsInf};
  lp.row_upper_ = {0.4 * n + 0.3, 0.6 * n};
  // column-wise matrix
  std::vector<std::vector<std::pair<HighsInt, double>>> cols(ncol);
  for (HighsInt r = 0; r < 2; ++r)
    for (const auto& e : rows[r]) cols[e.first].push_back({r, e.second});
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_.assign(1, 0);
  for (HighsInt c = 0; c < ncol; ++c) {
    for (const auto& e : cols[c]) {
      lp.a_matrix_.index_.push_back(e.first);
      lp.a_matrix_.value_.push_back(e.second);
    }
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  }
  for (HighsInt i = 0; i < n; ++i) {
    m.pairs.push_back({i, n + i, false});
    m.pairs.push_back({2 * n + i, 3 * n + i, true});
  }
  m.row_pairs.push_back({0, 4 * n});
  return m;
}

}  // namespace

TEST_CASE("compl-branching-end-to-end", "[compl_branching]") {
  registerTestPolicies();
  const ComplModel m = buildModel(4);
  const double expected = enumerateOptimum(m);
  REQUIRE(expected < 0.0);
  const double tol = 1e-6 * (1.0 + std::fabs(expected));

  // the built-ins, by int rule and by name
  for (HighsInt rule = 0; rule <= 3; ++rule)
    REQUIRE(std::fabs(solveWithPolicy(m, "", rule) - expected) <= tol);
  for (const char* n :
       {"max-product", "pseudocost", "probe", "maxminviolation"})
    REQUIRE(std::fabs(solveWithPolicy(m, n) - expected) <= tol);

  // the example rule, selected by name, is actually consulted
  ExampleLargestDualPolicy::calls() = 0;
  REQUIRE(std::fabs(solveWithPolicy(m, "example-largest-dual") - expected) <=
          tol);
  REQUIRE(ExampleLargestDualPolicy::calls() > 0);

  // the engine's candidate contract holds at every call, and the model
  // exercises row pairs and upper-side column pairs
  recordStats() = RecordStats();
  REQUIRE(std::fabs(solveWithPolicy(m, "test-recording") - expected) <= tol);
  const RecordStats st = recordStats();
  REQUIRE(st.calls > 0);
  REQUIRE(st.contract_violations == 0);
  REQUIRE(st.row_candidates > 0);
  REQUIRE(st.upper_side_candidates > 0);

  // safety net: a policy that abstains, or returns an out-of-range index,
  // must not cost the optimum (the engine falls back to max-product instead
  // of the all-fixed prune)
  abstainCalls() = 0;
  REQUIRE(std::fabs(solveWithPolicy(m, "test-abstain") - expected) <= tol);
  REQUIRE(abstainCalls() > 0);
  REQUIRE(std::fabs(solveWithPolicy(m, "test-garbage") - expected) <= tol);

  // an unknown name falls back to the int rule (and still solves)
  REQUIRE(std::fabs(solveWithPolicy(m, "no-such-policy", 3) - expected) <= tol);
}

TEST_CASE("compl-branching-pin-flip-and-noop-guard", "[compl_branching]") {
  // A lower-side pair whose primal column sits BELOW its reference bound:
  // s in [-1, 0], reference 0, lam in [0, 1].  At the LP point s = -1,
  // lam = 1 the pair is violated, but the standard child s <= 0 is a no-op
  // (col_upper is already 0): the engine must flip the pin to s >= 0 rather
  // than offer a non-tightening child (infinite no-op dive) or drop the
  // pair (the all-fixed prune would lose the optimum).
  //   min s - 2 lam:  {s = 0, lam = 1} -> -2;  {lam = 0, s = -1} -> -1.
  registerTestPolicies();
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 0;
  lp.col_cost_ = {1.0, -2.0};
  lp.col_lower_ = {-1.0, 0.0};
  lp.col_upper_ = {0.0, 1.0};
  lp.a_matrix_.start_ = {0, 0, 0};
  // register the pair with an explicit reference bound of 0 (the public
  // addComplementarityPair snapshots the column's own lower bound, -1)
  lp.bilevel_.pairs.push_back(
      HighsLp::HighsComplementarityPair(0, 1, false, 0.0));
  for (const char* policy : {"max-product", "test-recording"}) {
    recordStats() = RecordStats();
    Highs h;
    h.setOptionValue("output_flag", false);
    h.setOptionValue("presolve", "off");
    h.setOptionValue("mip_complementarity_branching_policy", policy);
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    h.run();
    REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
    REQUIRE(std::fabs(h.getInfo().objective_function_value + 2.0) <= 1e-6);
    if (std::string(policy) == "test-recording") {
      REQUIRE(recordStats().calls > 0);
      REQUIRE(recordStats().contract_violations == 0);
      REQUIRE(recordStats().flipped > 0);
    }
  }
}

namespace {
int& mixedCaseCalls() {
  static int n = 0;
  return n;
}
class MixedCasePolicy : public ComplementarityBranchingPolicy {
 public:
  const char* name() const override { return "Mixed-Case-Rule"; }
  HighsComplBranchSelection select(
      const HighsComplBranchContext& ctx) override {
    ++mixedCaseCalls();
    HighsComplBranchSelection sel;
    sel.source = Source::kViolated;
    sel.index = 0;
    (void)ctx;
    return sel;
  }
};
}  // namespace

TEST_CASE("compl-branching-name-case-insensitive", "[compl_branching]") {
  // Highs::setOptionValue lowercases string options, so a name registered
  // with upper case must still be selectable through the option.
  registerTestPolicies();
  const auto factory = [] {
    return std::unique_ptr<ComplementarityBranchingPolicy>(
        new MixedCasePolicy());
  };
  ComplementarityBranchingPolicyRegistry::registerPolicy(
      "Mixed-Case-Rule", "test: upper-case name", factory);
  REQUIRE(ComplementarityBranchingPolicyRegistry::contains("mixed-case-rule"));
  REQUIRE(
      ComplementarityBranchingPolicyRegistry::contains(" MIXED-case-RULE "));
  // the same name in another case is a duplicate, not a second policy
  REQUIRE(!ComplementarityBranchingPolicyRegistry::registerPolicy(
      "mixed-case-rule", "dup", factory));
  REQUIRE(!ComplementarityBranchingPolicyRegistry::registerPolicy(
      "MAX-PRODUCT", "dup", factory));

  const ComplModel m = buildModel(4);
  const double expected = enumerateOptimum(m);
  mixedCaseCalls() = 0;
  REQUIRE(std::fabs(solveWithPolicy(m, "Mixed-Case-Rule") - expected) <=
          1e-6 * (1.0 + std::fabs(expected)));
  REQUIRE(mixedCaseCalls() > 0);
}

TEST_CASE("compl-branching-doc-example-smallest-index", "[compl_branching]") {
  // docs/branching_policies.md: the rule registers at start-up through the
  // static registrar, is selected by name, and picks the smallest index.
  REQUIRE(kSmallestIndexRegistrar.ok());
  REQUIRE(ComplementarityBranchingPolicyRegistry::contains("smallest-index"));

  // controlled: the smallest pair index wins wherever it sits in the list
  std::vector<HighsComplBranchCandidate> cands = {colCand(7, 7, 17, 1.0, 1.0),
                                                  rowCand(3, 0, 20, 0.5, 0.5),
                                                  colCand(5, 5, 15, 9.0, 9.0)};
  std::vector<HighsComplBranchCandidate> none;
  HighsComplBranchContext ctx(cands, none, kFeastol);
  HighsComplBranchSelection sel = runBuiltin("smallest-index", ctx);
  REQUIRE(sel.source == Source::kViolated);
  REQUIRE(sel.index == 1);  // pair 3
  // no candidates -> abstain (the engine never asks then, but be total)
  HighsComplBranchContext empty_ctx(none, none, kFeastol);
  REQUIRE(runBuiltin("smallest-index", empty_ctx).empty());

  // end to end: still the enumerated optimum
  const ComplModel m = buildModel(4);
  const double expected = enumerateOptimum(m);
  REQUIRE(std::fabs(solveWithPolicy(m, "smallest-index") - expected) <=
          1e-6 * (1.0 + std::fabs(expected)));
}

// ---------------------------------------------------------------------------
// Engine-side leverage promotion.  Hidden ([.]): compl_leverage_pairs_ is
// only published when the root probe's two-sided value clears
// HBS_BRANCH_LEVERAGE_FRAC of the root gap, and that knob is latched per
// process, so ctest runs this case in its own process with the gate at 0
// (hbs_unit_compl_branching_promotion in CMakeLists.txt).
// ---------------------------------------------------------------------------
namespace {
struct PromoteStats {
  int calls = 0;
  int calls_with_promoted = 0;
  int promoted = 0;
  int contract_violations = 0;
};
PromoteStats& promoteStats() {
  static PromoteStats s;
  return s;
}
// Checks what the engine puts on the promoted list, then branches on the
// first promoted pair whenever there is one (else defers to max-product).
class PromoteRecordingPolicy : public ComplementarityBranchingPolicy {
 public:
  PromoteRecordingPolicy()
      : inner_("max-product", complBranchScoreProduct, true, false) {}
  const char* name() const override { return "test-promote-recording"; }
  HighsComplBranchSelection select(
      const HighsComplBranchContext& ctx) override {
    PromoteStats& st = promoteStats();
    ++st.calls;
    // promoted pairs are only offered next to a violated candidate
    if (ctx.candidates.empty()) ++st.contract_violations;
    if (!ctx.promoted.empty()) ++st.calls_with_promoted;
    for (const HighsComplBranchCandidate& c : ctx.promoted) {
      ++st.promoted;
      const PairValue& pv = c.value;
      if (!pv.valid || c.pin_flipped) ++st.contract_violations;
      // still open: the dual can move, so the sibling (dual := 0) tightens
      if (!(c.dual_upper > ctx.feastol)) ++st.contract_violations;
      // ... and the primal-tight child strictly tightens too
      const bool tightens = pv.is_row
                                ? (pv.row_boundtype == HighsBoundType::kLower
                                       ? pv.row_boundval > c.primal_lower
                                       : pv.row_boundval < c.primal_upper)
                                : (pv.col_boundtype == HighsBoundType::kUpper
                                       ? pv.col_boundval < c.primal_upper
                                       : pv.col_boundval > c.primal_lower);
      if (!tightens) ++st.contract_violations;
    }
    HighsComplBranchSelection sel = inner_.select(ctx);
    if (!ctx.promoted.empty()) {
      sel.source = Source::kPromoted;
      sel.index = 0;
    }
    return sel;
  }

 private:
  HighsComplBranchingScoredPolicy inner_;
};
}  // namespace

TEST_CASE("compl-branching-engine-promotion", "[.compl_branching_promotion]") {
  registerTestPolicies();
  ComplementarityBranchingPolicyRegistry::registerPolicy(
      "test-promote-recording", "test", [] {
        return std::unique_ptr<ComplementarityBranchingPolicy>(
            new PromoteRecordingPolicy());
      });
  const ComplModel m = buildModel(6);
  const double expected = enumerateOptimum(m);
  const double tol = 1e-6 * (1.0 + std::fabs(expected));
  promoteStats() = PromoteStats();
  REQUIRE(std::fabs(solveWithPolicy(m, "test-promote-recording") - expected) <=
          tol);
  const PromoteStats st = promoteStats();
  INFO("calls=" << st.calls << " with_promoted=" << st.calls_with_promoted
                << " promoted=" << st.promoted);
  REQUIRE(st.calls > 0);
  REQUIRE(st.calls_with_promoted > 0);
  REQUIRE(st.contract_violations == 0);
  // the built-ins promote on the same model without losing the optimum
  for (const char* n :
       {"max-product", "pseudocost", "probe", "maxminviolation"})
    REQUIRE(std::fabs(solveWithPolicy(m, n) - expected) <= tol);
}

// ===========================================================================
// Branching-point strategies (ComplementarityBranchingPointStrategy)
// ===========================================================================
namespace {

struct PointStats {
  int prepares = 0;      // calls of the wrapped strategy
  int points = 0;        // ... that proposed a point
  int differs = 0;       // ... different from the node point
  int resolves = 0;      // ... resolving every pair
  int used = 0, fallback = 0, incumbents = 0, pruned = 0;  // engine outcomes
  std::vector<double> last;  // the last proposed point
};
PointStats& pointStats() {
  static PointStats s;
  return s;
}

// Wraps a built-in strategy and records what it proposes and what the
// engine did with it.
class WrapStrategy : public ComplementarityBranchingPointStrategy {
 public:
  explicit WrapStrategy(const char* inner)
      : inner_(ComplementarityBranchingPointRegistry::create(inner)) {}
  const char* name() const override { return "test-wrap"; }
  HighsComplBranchPoint prepare(
      const HighsComplBranchPointContext& ctx) override {
    PointStats& st = pointStats();
    ++st.prepares;
    HighsComplBranchPoint bp = inner_->prepare(ctx);
    if (bp.point) {
      ++st.points;
      st.last = *bp.point;
      double d = 0.0;
      for (size_t j = 0; j < ctx.node_point.size() && j < bp.point->size(); ++j)
        d = std::max(d, std::fabs((*bp.point)[j] - ctx.node_point[j]));
      if (d > 1e-7) ++st.differs;

      if (bp.resolves_all) ++st.resolves;
    }
    return bp;
  }
  void outcome(HighsComplBranchPointOutcome o) override {
    PointStats& st = pointStats();
    switch (o) {
      case HighsComplBranchPointOutcome::kUsed: ++st.used; break;
      case HighsComplBranchPointOutcome::kFallback: ++st.fallback; break;
      case HighsComplBranchPointOutcome::kIncumbent: ++st.incumbents; break;
      case HighsComplBranchPointOutcome::kPruned: ++st.pruned; break;
    }
    inner_->outcome(o);
  }

 private:
  std::unique_ptr<ComplementarityBranchingPointStrategy> inner_;
};

// Misbehaving strategies the engine must absorb: a point of the wrong
// size, a non-finite point, a "resolving" claim that is false, and a face
// LP that cannot solve (unbounded objective on a free-above column).
class BadPointStrategy : public ComplementarityBranchingPointStrategy {
 public:
  explicit BadPointStrategy(int kind) : kind_(kind) {}
  const char* name() const override { return "test-bad-point"; }
  HighsComplBranchPoint prepare(
      const HighsComplBranchPointContext& ctx) override {
    ++pointStats().prepares;
    HighsComplBranchPoint bp;
    point_ = ctx.node_point;
    if (kind_ == 0) {
      point_.push_back(0.0);
    } else if (kind_ == 1) {
      if (!point_.empty()) point_[0] = std::numeric_limits<double>::quiet_NaN();
    } else if (kind_ == 2) {
      bp.resolves_all = true;  // false claim: the node point is violated
    } else {
      std::vector<double> cost(ctx.node_point.size(), -1.0);
      if (ctx.lp == nullptr || !ctx.lp->faceOptimum(cost, 1e-7, point_))
        return bp;  // failed aux solve: no point
      ++pointStats().points;
    }
    bp.point = &point_;
    bp.cleanup = HighsComplBranchPoint::Cleanup::kSkip;
    return bp;
  }
  void outcome(HighsComplBranchPointOutcome o) override {
    if (o == HighsComplBranchPointOutcome::kUsed) ++pointStats().used;
  }

 private:
  int kind_;
  std::vector<double> point_;
};

// Records the policy's view: how often the candidates came from a strategy
// point, and that every candidate's values are those of ctx.point.
struct PointPolicyStats {
  int calls = 0, strategy_calls = 0, mismatches = 0, last_point_mismatch = 0;
};
PointPolicyStats& pointPolicyStats() {
  static PointPolicyStats s;
  return s;
}
class PointRecordingPolicy : public ComplementarityBranchingPolicy {
 public:
  PointRecordingPolicy()
      : inner_("max-product", complBranchScoreProduct, true, true) {}
  const char* name() const override { return "test-point-recording"; }
  HighsComplBranchSelection select(
      const HighsComplBranchContext& ctx) override {
    PointPolicyStats& st = pointPolicyStats();
    ++st.calls;
    if (ctx.point == nullptr) {
      ++st.mismatches;
    } else {
      const std::vector<double>& x = *ctx.point;
      if (ctx.strategy_point) {
        ++st.strategy_calls;
        if (x != pointStats().last) ++st.last_point_mismatch;
      }
      for (const HighsComplBranchCandidate& c : ctx.candidates) {
        const PairValue& pv = c.value;
        if (pv.dual_col < 0 || pv.dual_col >= (HighsInt)x.size() ||
            std::fabs(pv.dual - x[pv.dual_col]) > 1e-7)
          ++st.mismatches;
        if (!pv.is_row && std::fabs(pv.col_value - x[pv.primal_col]) > 1e-7)
          ++st.mismatches;
      }
    }
    return inner_.select(ctx);
  }

 private:
  HighsComplBranchingScoredPolicy inner_;
};

void registerTestStrategies() {
  static bool done = [] {
    ComplementarityBranchingPointRegistry::registerStrategy(
        "test-wrap-face", "test", [] {
          return std::unique_ptr<ComplementarityBranchingPointStrategy>(
              new WrapStrategy("face"));
        });
    ComplementarityBranchingPointRegistry::registerStrategy(
        "test-wrap-node", "test", [] {
          return std::unique_ptr<ComplementarityBranchingPointStrategy>(
              new WrapStrategy("node"));
        });
    const char* bad[] = {"test-point-size", "test-point-nan",
                         "test-point-false-resolve", "test-point-unbounded"};
    for (int k = 0; k < 4; ++k)
      ComplementarityBranchingPointRegistry::registerStrategy(
          bad[k], "test", [k] {
            return std::unique_ptr<ComplementarityBranchingPointStrategy>(
                new BadPointStrategy(k));
          });
    ComplementarityBranchingPolicyRegistry::registerPolicy(
        "test-point-recording", "test", [] {
          return std::unique_ptr<ComplementarityBranchingPolicy>(
              new PointRecordingPolicy());
        });
    return true;
  }();
  (void)done;
}

// n gadgets with a dual-degenerate optimal face: a_i in [0,1] (cost -1)
// complementary to c_i, and b_i + c_i = 1 with b_i, c_i zero-cost in
// [0,1].  The node LP's vertex takes b_i or c_i basic at 1 (pivot luck;
// HiGHS takes c_i here); the face-canonical point moves the mass onto the
// unpaired b_i and resolves those pairs.  Plus the coupled model of buildModel(4), so the
// tree also branches where the face does not resolve, and a free-above
// zero-cost column t with no row (the unbounded face objective).
ComplModel buildFaceModel(HighsInt n) {
  ComplModel m = buildModel(4);
  HighsLp& lp = m.lp;
  const HighsInt base = lp.num_col_;
  const HighsInt row0 = lp.num_row_;
  for (HighsInt i = 0; i < n; ++i) {
    const HighsInt a = base + 3 * i, b = a + 1, c = a + 2;
    lp.col_cost_.insert(lp.col_cost_.end(), {-1.0 - 0.1 * i, 0.0, 0.0});
    lp.col_lower_.insert(lp.col_lower_.end(), {0.0, 0.0, 0.0});
    lp.col_upper_.insert(lp.col_upper_.end(), {1.0, 1.0, 1.0});
    // a: no rows; b, c: row row0 + i
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
    lp.a_matrix_.index_.push_back(row0 + i);
    lp.a_matrix_.value_.push_back(1.0);
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
    lp.a_matrix_.index_.push_back(row0 + i);
    lp.a_matrix_.value_.push_back(1.0);
    lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
    lp.row_lower_.push_back(1.0);
    lp.row_upper_.push_back(1.0);
    m.pairs.push_back({a, c, false});
    (void)b;
  }
  lp.num_col_ = base + 3 * n;
  lp.num_row_ = row0 + n;
  // t: zero cost, [0, inf), no rows
  lp.col_cost_.push_back(0.0);
  lp.col_lower_.push_back(0.0);
  lp.col_upper_.push_back(kHighsInf);
  lp.a_matrix_.start_.push_back((HighsInt)lp.a_matrix_.index_.size());
  lp.num_col_ += 1;
  return m;
}

double solveWithPoint(const ComplModel& m, const std::string& policy,
                      const std::string& point,
                      std::vector<double>* solution = nullptr,
                      const std::string& lp_backend = "") {
  Highs h;
  h.setOptionValue("output_flag", false);
  if (!lp_backend.empty())
    REQUIRE(h.setOptionValue("lp_backend", lp_backend) == HighsStatus::kOk);
  h.setOptionValue("presolve", "off");
  REQUIRE(h.setOptionValue("mip_complementarity_branching_policy", policy) ==
          HighsStatus::kOk);
  REQUIRE(h.setOptionValue("mip_complementarity_branching_point", point) ==
          HighsStatus::kOk);
  REQUIRE(h.passModel(m.lp) == HighsStatus::kOk);
  for (const PairSpec& p : m.pairs)
    REQUIRE(h.addComplementarityPair(p.s, p.lam, p.at_upper) ==
            HighsStatus::kOk);
  for (const RowPairSpec& r : m.row_pairs)
    REQUIRE(h.addComplementarityRowPair(r.row, r.lam, 1) == HighsStatus::kOk);
  h.run();
  REQUIRE(h.getModelStatus() == HighsModelStatus::kOptimal);
  if (solution) *solution = h.getSolution().col_value;
  return h.getInfo().objective_function_value;
}

// Every pair of `m` complementary at x (|s| or |lambda| <= tol).
bool pairsComplementary(const ComplModel& m, const std::vector<double>& x) {
  const double tol = 1e-6;
  for (const PairSpec& p : m.pairs) {
    const double s = p.at_upper ? m.lp.col_upper_[p.s] - x[p.s]
                                : x[p.s] - m.lp.col_lower_[p.s];
    if (std::fabs(s) > tol && std::fabs(x[p.lam]) > tol) return false;
  }
  return true;
}

}  // namespace

TEST_CASE("compl-branching-point-registry", "[compl_branching]") {
  registerTestStrategies();
  for (const char* n : {"node", "face", "auto"})
    REQUIRE(ComplementarityBranchingPointRegistry::contains(n));
  const auto f = [] {
    return std::unique_ptr<ComplementarityBranchingPointStrategy>(
        new WrapStrategy("node"));
  };
  REQUIRE(!ComplementarityBranchingPointRegistry::registerStrategy("Face", "",
                                                                   f));
  REQUIRE(!ComplementarityBranchingPointRegistry::registerStrategy("", "", f));
  REQUIRE(!ComplementarityBranchingPointRegistry::registerStrategy(
      "test-null-strategy", "",
      ComplementarityBranchingPointRegistry::Factory()));
  REQUIRE(ComplementarityBranchingPointRegistry::create("no-such") == nullptr);
  for (const char* n : {"node", "face", "auto"}) {
    auto s = ComplementarityBranchingPointRegistry::create(n);
    REQUIRE(s != nullptr);
    REQUIRE(std::string(s->name()) == n);
  }
  // option resolution: empty is "auto", or "node" under the environment off
  // switch HBS_FACE_CANON=0 (the suite also runs under it)
  const char* env = std::getenv("HBS_FACE_CANON");
  const std::string legacy =
      env != nullptr && std::string(env) == "0" ? "node" : "auto";
  HighsOptions options;
  REQUIRE(options.mip_complementarity_branching_point.empty());
  bool unknown = true;
  REQUIRE(complementarityBranchingPointName(options, &unknown) == legacy);
  REQUIRE(!unknown);
  options.mip_complementarity_branching_point = "node";
  REQUIRE(complementarityBranchingPointName(options) == "node");
  options.mip_complementarity_branching_point = "Face";
  REQUIRE(complementarityBranchingPointName(options) == "face");
  options.mip_complementarity_branching_point = "no-such";
  REQUIRE(complementarityBranchingPointName(options, &unknown) == legacy);
  REQUIRE(unknown);
  Highs highs;
  highs.setOptionValue("output_flag", false);
  REQUIRE(highs.setOptionValue("mip_complementarity_branching_point", "face") ==
          HighsStatus::kOk);
}

TEST_CASE("compl-branching-point-end-to-end", "[compl_branching]") {
  registerTestPolicies();
  registerTestStrategies();
  const ComplModel m = buildFaceModel(3);
  const double expected = enumerateOptimum(m);
  const double tol = 1e-6 * (1.0 + std::fabs(expected));

  // every strategy composes with every built-in policy, same optimum
  for (const char* point : {"node", "face", "auto"})
    for (const char* policy :
         {"max-product", "pseudocost", "probe", "maxminviolation"})
      REQUIRE(std::fabs(solveWithPoint(m, policy, point) - expected) <= tol);

  // "face" activates and changes the policy's input: it proposes points
  // other than the node point, the engine builds candidates from them, and
  // the policy sees exactly that point
  pointStats() = PointStats();
  pointPolicyStats() = PointPolicyStats();
  std::vector<double> x;
  REQUIRE(std::fabs(solveWithPoint(m, "test-point-recording",
                                   "test-wrap-face", &x) -
                    expected) <= tol);
  {
    const PointStats st = pointStats();
    const PointPolicyStats ps = pointPolicyStats();
    INFO("prepares=" << st.prepares << " points=" << st.points
                     << " differs=" << st.differs << " resolves="
                     << st.resolves << " used=" << st.used
                     << " incumbents=" << st.incumbents
                     << " policy calls=" << ps.calls
                     << " strategy calls=" << ps.strategy_calls);
    REQUIRE(st.prepares > 0);
    REQUIRE(st.points > 0);
    REQUIRE(st.differs > 0);
    REQUIRE(st.resolves > 0);
    REQUIRE(ps.mismatches == 0);
    REQUIRE(ps.last_point_mismatch == 0);
    REQUIRE(ps.strategy_calls == st.used);
    // an incumbent from a resolving point is certified independently: the
    // reported solution is complementary and optimal
    REQUIRE(pairsComplementary(m, x));
  }

  // disabled ("node"): the strategy is asked but proposes nothing, and the
  // user-defined policy gets the node point at every call
  pointStats() = PointStats();
  pointPolicyStats() = PointPolicyStats();
  REQUIRE(std::fabs(solveWithPoint(m, "test-point-recording",
                                   "test-wrap-node") -
                    expected) <= tol);
  REQUIRE(pointStats().prepares > 0);
  REQUIRE(pointStats().points == 0);
  REQUIRE(pointPolicyStats().calls > 0);
  REQUIRE(pointPolicyStats().strategy_calls == 0);
  REQUIRE(pointPolicyStats().mismatches == 0);
  // ... and the same tree as the built-in "node" strategy
  pointPolicyStats() = PointPolicyStats();
  solveWithPoint(m, "test-point-recording", "node");
  const int node_calls = pointPolicyStats().calls;
  pointPolicyStats() = PointPolicyStats();
  solveWithPoint(m, "test-point-recording", "test-wrap-node");
  REQUIRE(pointPolicyStats().calls == node_calls);
}

TEST_CASE("compl-branching-point-fallback", "[compl_branching]") {
  registerTestStrategies();
  const ComplModel m = buildFaceModel(3);
  const double expected = enumerateOptimum(m);
  const double tol = 1e-6 * (1.0 + std::fabs(expected));
  // unusable points (wrong size, non-finite) and a false "resolves all"
  // claim: the engine uses the node point, the optimum is unchanged
  for (const char* point :
       {"test-point-size", "test-point-nan", "test-point-false-resolve"}) {
    pointStats() = PointStats();
    pointPolicyStats() = PointPolicyStats();
    REQUIRE(std::fabs(solveWithPoint(m, "test-point-recording", point) -
                      expected) <= tol);
    REQUIRE(pointStats().prepares > 0);
    REQUIRE(pointStats().used == 0);
    REQUIRE(pointPolicyStats().calls > 0);
    REQUIRE(pointPolicyStats().strategy_calls == 0);
    REQUIRE(pointPolicyStats().mismatches == 0);
  }
  // a failing auxiliary solve (the face LP is unbounded through t): no
  // point, node point and ordinary path
  pointStats() = PointStats();
  pointPolicyStats() = PointPolicyStats();
  REQUIRE(std::fabs(solveWithPoint(m, "test-point-recording",
                                   "test-point-unbounded") -
                    expected) <= tol);
  REQUIRE(pointStats().prepares > 0);
  REQUIRE(pointStats().points == 0);
  REQUIRE(pointPolicyStats().strategy_calls == 0);
}

TEST_CASE("compl-branching-point-selected-backend", "[compl_branching]") {
  // The face LP runs on the MIP's selected LP backend: there is no other
  // route, so on pristine upstream HiGHS (or CPLEX) the strategy still
  // proposes points, and the solve keeps its optimum.
  registerTestStrategies();
  const ComplModel m = buildFaceModel(3);
  const double expected = enumerateOptimum(m);
  const double tol = 1e-6 * (1.0 + std::fabs(expected));
  for (const char* backend : {"highs", "highs-upstream", "cplex"}) {
    LpBackendKind kind;
    REQUIRE(lpBackendFromString(backend, kind));
    if (!lpBackendAvailable(kind)) continue;
    INFO("backend " << backend);
    pointStats() = PointStats();
    std::vector<double> x;
    REQUIRE(std::fabs(solveWithPoint(m, "max-product", "test-wrap-face", &x,
                                     backend) -
                      expected) <= tol);
    REQUIRE(pointStats().points > 0);
    REQUIRE(pointStats().differs > 0);
    REQUIRE(pairsComplementary(m, x));
  }
}

// A real auxiliary LP stopped before simplex work must fall back to the node
// point and still solve the independently enumerated model (registered as
// hbs_face_iteration_fallback, run under HBS_FACE_CANON_ITERS=0).
TEST_CASE("compl-branching-point-iteration-fallback",
          "[.face_iteration_fallback]") {
  registerTestPolicies();
  registerTestStrategies();
  const ComplModel m = buildFaceModel(3);
  const double expected = enumerateOptimum(m);
  pointStats() = PointStats();
  pointPolicyStats() = PointPolicyStats();
  REQUIRE(std::fabs(solveWithPoint(m, "test-point-recording",
                                   "test-wrap-face") -
                    expected) <= 1e-6 * (1.0 + std::fabs(expected)));
  REQUIRE(pointStats().prepares > 0);
  REQUIRE(pointStats().points == 0);
  REQUIRE(pointPolicyStats().calls > 0);
  REQUIRE(pointPolicyStats().strategy_calls == 0);
}

// The face LP is warm across calls; a cost that changes between two calls
// on the same node (the face cost cache re-keys after a restart or a pair
// or row count change) must reach it.  At every node the strategy minimises
// c_i and then -c_i over buildFaceModel(3)'s gadgets (b_i + c_i = 1, both
// zero-cost, so the face holds both orientations): where c_i is not fixed
// the second point is strictly better for the second cost.  A face LP that
// kept the cost of its last rebuild returns the first point again, at every
// node.
namespace {
struct CostFlipStats {
  int pairs = 0, flipped = 0;
};
CostFlipStats& costFlipStats() {
  static CostFlipStats s;
  return s;
}
class CostFlipStrategy : public ComplementarityBranchingPointStrategy {
 public:
  const char* name() const override { return "test-point-cost-flip"; }
  HighsComplBranchPoint prepare(
      const HighsComplBranchPointContext& ctx) override {
    const HighsInt ncol = (HighsInt)ctx.node_point.size();
    const HighsInt n = 3, base = ncol - 1 - 3 * n;  // gadgets, then t
    if (ctx.lp == nullptr || base < 0) return HighsComplBranchPoint();
    std::vector<double> c1(ncol, 0.0), c2(ncol, 0.0), p1, p2;
    for (HighsInt i = 0; i < n; ++i) {
      c1[base + 3 * i + 2] = 1.0;
      c2[base + 3 * i + 2] = -1.0;
    }
    if (ctx.lp->faceOptimum(c1, 1e-7, p1) && ctx.lp->faceOptimum(c2, 1e-7, p2)) {
      CostFlipStats& st = costFlipStats();
      ++st.pairs;
      double v1 = 0.0, v2 = 0.0;
      for (HighsInt j = 0; j < ncol; ++j) {
        v1 += c2[j] * p1[j];
        v2 += c2[j] * p2[j];
      }
      if (v2 < v1 - 1e-6) ++st.flipped;
    }
    return HighsComplBranchPoint();  // node point: the tree is "node"'s
  }
};
}  // namespace

TEST_CASE("compl-branching-point-face-cost-change", "[compl_branching]") {
  registerTestPolicies();
  static bool done = [] {
    ComplementarityBranchingPointRegistry::registerStrategy(
        "test-point-cost-flip", "test", [] {
          return std::unique_ptr<ComplementarityBranchingPointStrategy>(
              new CostFlipStrategy());
        });
    return true;
  }();
  (void)done;
  const ComplModel m = buildFaceModel(3);
  const double expected = enumerateOptimum(m);
  costFlipStats() = CostFlipStats();
  REQUIRE(std::fabs(solveWithPoint(m, "max-product", "test-point-cost-flip") -
                    expected) <= 1e-6 * (1.0 + std::fabs(expected)));
  const CostFlipStats st = costFlipStats();
  INFO("pairs=" << st.pairs << " flipped=" << st.flipped);
  REQUIRE(st.pairs > 0);
  REQUIRE(st.flipped > 0);
}
