#include <Highs.h>
#include "mip/HighsPackingResponseIntersectionCuts.h"
#include "mip/HighsMipHeuristicHook.h"

#include <cfenv>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "TestUtil.hpp"

namespace ic = highs_packing_response_ic;
using hbs_test::check;
namespace {
HighsLp box_lp() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 0;
  lp.col_cost_ = {0., 0.};
  lp.col_lower_ = {0., 0.};
  lp.col_upper_ = {.25, .5};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0};
  return lp;
}
HighsLp logical_lp() {
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {0., 0.};
  lp.col_lower_ = {0., 0.};
  lp.col_upper_ = {1., 1.};
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {1.};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2};
  lp.a_matrix_.index_ = {0, 1};
  lp.a_matrix_.value_ = {1., 1.};
  return lp;
}
double activity(const ic::Cut& cut, const std::vector<double>& point) {
  double value = 0.;
  for (size_t k = 0; k < cut.index.size(); ++k)
    value += cut.value[k] * point[cut.index[k]];
  return value;
}
bool satisfies(const ic::Cut& cut, const std::vector<double>& point) {
  return activity(cut, point) >= cut.rhs - 1e-12;
}
bool outside(const std::vector<ic::Facet>& facets, const std::vector<double>& point) {
  for (const auto& facet : facets) {
    double value = 0.;
    for (size_t k = 0; k < facet.index.size(); ++k)
      value += facet.value[k] * point[facet.index[k]];
    if (value >= facet.upper) return true;
  }
  return false;
}
struct NativeHook : HighsMipHeuristicHook {
  int responses = 0;
  bool responseIntersectionEnabled() const override { return true; }
  bool responseFreeSet(const std::vector<double>& point, double,
                       HighsPackingResponseFreeSet& out) override {
    ++responses;
    if (point.size() != 3 || point[0] <= 1e-8 || point[1] <= 1e-8) return false;
    out = HighsPackingResponseFreeSet();
    out.published_num_col = 3;
    // This generic cone-kernel control uses the independently valid free
    // set x>0,y>0 for the registered x*y=0 pair. The separate raw packing
    // provider has its own feasibility tests; no fake packing q is assumed.
    out.facets = {{{0}, {-1.}, 0.}, {{1}, {-1.}, 0.}};
    out.reason = "unit complementarity-free region";
    return true;
  }
  void runHeuristics(HighsMipHeuristicCallPoint, const HighsCallbackOutput&,
                     HighsCallbackInput&) override {}
};
void native_generation_control() {
  NativeHook hook;
  Highs native;
  struct NativeLog {
    bool pooled = false;
    std::string text;
  } log;
  check(native.setOptionValue("output_flag", true) == HighsStatus::kOk &&
            native.setOptionValue("log_to_console", false) == HighsStatus::kOk &&
            native.setOptionValue("threads", 1) == HighsStatus::kOk &&
            native.setOptionValue("parallel", "off") == HighsStatus::kOk &&
            native.setOptionValue("presolve", "off") == HighsStatus::kOk &&
            // The root loop needs its complementarity trigger. Disable the
            // legacy separator through frequency, without disabling the loop.
            native.setOptionValue("mip_complementarity_root_cuts", true) == HighsStatus::kOk &&
            native.setOptionValue("mip_complementarity_cut_frequency", 0) == HighsStatus::kOk &&
            native.setOptionValue("mip_heuristic_effort", 0.) == HighsStatus::kOk &&
            native.setOptionValue("time_limit", 10.) == HighsStatus::kOk,
        "configure bounded actual native basis-generation control");
  check(native.setCallback([](int type, const std::string& message,
                              const HighsCallbackOutput*, HighsCallbackInput*, void* data) {
          if (type != kCallbackLogging) return;
          auto& log = *static_cast<NativeLog*>(data);
          log.text += message;
          if (message.find("[packing-response-intersection]") != std::string::npos &&
              message.find("pooled=1") != std::string::npos)
            log.pooled = true;
        }, &log) == HighsStatus::kOk &&
            native.startCallback(kCallbackLogging) == HighsStatus::kOk,
        "actual pool instrumentation is enabled");
  HighsLp lp;
  lp.num_col_ = lp.num_row_ = 3;
  lp.col_cost_ = {0., 0., 1.};
  lp.col_lower_ = {0., 0., 0.};
  lp.col_upper_ = {1., 1., 1.};
  lp.row_lower_ = {1., -kHighsInf, -kHighsInf};
  lp.row_upper_ = {kHighsInf, 0., 0.};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 4, 6};
  lp.a_matrix_.index_ = {0, 1, 0, 2, 1, 2};
  lp.a_matrix_.value_ = {1., 1., 1., -1., 1., -1.};
  check(native.passModel(std::move(lp)) == HighsStatus::kOk &&
            native.addComplementarityPair(0, 1, false) == HighsStatus::kOk &&
            native.setMipHeuristicHook(&hook) == HighsStatus::kOk,
        "register actual complementarity model and free-set provider");
  const auto status = native.run();
  const bool valid = status != HighsStatus::kError &&
      native.getModelStatus() == HighsModelStatus::kOptimal &&
      std::abs(native.getObjectiveValue() - 1.) < 1e-8 && hook.responses > 0 && log.pooled;
  if (!valid)
    std::cerr << "Native response control: return=" << int(status)
              << " model=" << int(native.getModelStatus())
              << " objective=" << native.getObjectiveValue()
              << " responses=" << hook.responses << " pooled=" << log.pooled
              << '\n' << log.text;
  check(valid,
        "actual native full-cone basis generation pools a live cut and proves objective one");
}
}  // namespace

int main() {
  ic::Settings settings;
  settings.retain_certificate = true;
  const auto upper = LpBasisStatus::kUpper;
  const auto lower = LpBasisStatus::kLower;
  const auto basic = LpBasisStatus::kBasic;
  const std::vector<ic::Facet> box_facets = {{{0}, {1.}, .5}, {{1}, {1.}, .5}};
  const auto box = box_lp();
  const auto cut = ic::certify_cut(box, {upper, lower}, {}, box_facets, {{}, {}}, settings);
  check(cut.valid && cut.index == std::vector<HighsInt>({1}) &&
            cut.branches.size() == 2 && cut.nonbasic_index.size() == 2 &&
            cut.alpha[0] == 0. && cut.alpha[1] >= 2.,
        "complete root box cone yields the exact follower floor up to outward weakening");
  check(!satisfies(cut, {.25, 0.}) && satisfies(cut, {.25, .5}) && satisfies(cut, {0., .5}),
        "root apex is separated and every boundary follower point survives");
  for (size_t f = 0; f < cut.branches.size(); ++f) {
    const auto& branch = cut.branches[f];
    check(branch.lower_rhs > 0 && branch.nonbasic_upper.size() == cut.alpha.size(),
          "every outside alternative has a retained positive repaired margin");
    for (size_t j = 0; j < cut.alpha.size(); ++j)
      check((long double)branch.nonbasic_upper[j] <=
                (long double)branch.lower_rhs * cut.alpha[j],
            "common ray coefficient dominates each independent branch certificate");
  }
  auto boundary = box_facets;
  boundary[1].upper = 0.;
  check(!ic::certify_cut(box, {upper, lower}, {}, boundary, {{}, {}}, settings).valid,
        "boundary-apex free facet refuses instead of dividing by zero margin");
  auto malformed = box_facets;
  malformed[0].index = {0, 0};
  malformed[0].value = {1., 1.};
  check(!ic::certify_cut(box, {upper, lower}, {}, malformed, {{}, {}}, settings).valid,
        "ambiguous duplicate facet support refuses");
  auto free_box = box;
  free_box.col_lower_[0] = -kHighsInf;
  free_box.col_upper_[0] = kHighsInf;
  check(!ic::certify_cut(free_box, {LpBasisStatus::kZero, lower}, {}, box_facets,
                          {{}, {}}, settings).valid,
        "unanchored bidirectional nonbasic coordinate refuses");

  const auto logical = logical_lp();
  // C={x>1/2, lambda<1/2}, outside is x<=1/2 OR lambda>=1/2.
  // The LP row x+lambda<=1 makes x<=1/2 a valid intersection cut.
  const std::vector<ic::Facet> logical_facets = {{{0}, {-1.}, -.5}, {{1}, {1.}, .5}};
  const auto row_cut = ic::certify_cut(logical, {basic, lower}, {upper},
                                       logical_facets, {{-1.}, {0.}}, settings);
  check(row_cut.valid && !satisfies(row_cut, {1., 0.}) &&
            satisfies(row_cut, {.5, 0.}) && satisfies(row_cut, {.5, .5}),
        "logical upper ray expands through its full row without a sign reversal");
  for (int i = 0; i <= 16; ++i)
    for (int j = 0; j <= 16 - i; ++j) {
      const std::vector<double> point = {i / 16., j / 16.};
      if (outside(logical_facets, point))
        check(satisfies(row_cut, point), "all enumerated outer-domain alternatives satisfy repaired cut");
    }
  const auto perturbed = ic::certify_cut(logical, {basic, lower}, {upper},
                                         logical_facets, {{-1.001}, {0.}}, settings);
  check(perturbed.valid && !satisfies(perturbed, {1., 0.}) &&
            satisfies(perturbed, {.5, 0.}) &&
            perturbed.branches[0].max_basic_residual > .0009,
        "perturbed inverse guidance is explicitly repaired rather than assumed exact");
  check(!ic::certify_cut(logical, {basic, lower}, {upper}, logical_facets,
                          {{1.}, {0.}}, settings).valid,
        "wrong-sign equality guide fails the branch proof");
  auto infinite_basic = logical;
  infinite_basic.col_upper_[0] = kHighsInf;
  check(ic::certify_cut(infinite_basic, {basic, lower}, {upper}, logical_facets,
                         {{-1.}, {0.}}, settings).valid &&
            !ic::certify_cut(infinite_basic, {basic, lower}, {upper}, logical_facets,
                              {{-1.001}, {0.}}, settings).valid,
        "unsafe residual at an unbounded basic variable is rejected by a live negative control");
  check(!ic::certify_cut(logical, {basic, lower}, {upper}, logical_facets,
                          {{std::numeric_limits<double>::infinity()}, {0.}}, settings).valid,
        "nonfinite equality multiplier refuses");

  // Every input bound and the free-set threshold are below the native
  // infinity threshold. Coefficient normalization nevertheless expands
  // the final RHS to about 2.536e20, which the LP interface cannot accept.
  auto huge = box;
  huge.num_col_ = 3;
  huge.col_cost_.assign(3, 0.);
  huge.col_lower_.assign(3, 9e19);
  huge.col_upper_.assign(3, 9.3e19);
  const std::vector<ic::Facet> huge_facets = {{{0, 1, 2}, {.1, .1, .1}, 2.75e19}};
  const auto huge_cut = ic::certify_cut(huge, {lower, lower, lower}, {}, huge_facets,
                                       {{}}, settings);
  check(!huge_cut.valid && std::isfinite(huge_cut.rhs) &&
            huge_cut.rhs >= kLpInfiniteBound &&
            huge_cut.reason == "response IC structural RHS reaches native infinity threshold",
        "finite normalized RHS at native infinity scale refuses before pooling");

  auto tiny = box;
  tiny.col_upper_ = {1., 1.};
  const double epsilon = 1e-10;
  const std::vector<ic::Facet> tiny_facets = {{{0, 1}, {1., epsilon}, .5}};
  const auto tiny_cut = ic::certify_cut(tiny, {lower, lower}, {}, tiny_facets, {{}}, settings);
  check(tiny_cut.valid && tiny_cut.index == std::vector<HighsInt>({0}) &&
            satisfies(tiny_cut, {.5 - epsilon, 1.}) && !satisfies(tiny_cut, {0., 0.}),
        "tiny positive structural term is removed only with finite-box RHS compensation");
  tiny.col_upper_[1] = kHighsInf;
  check(!ic::certify_cut(tiny, {lower, lower}, {}, tiny_facets, {{}}, settings).valid,
        "dropping a tiny nonzero coefficient on an unbounded variable refuses");

  auto no_work = settings;
  no_work.time_limit = 0.;
  check(!ic::certify_cut(box, {upper, lower}, {}, box_facets, {{}, {}}, no_work).valid,
        "zero shared allowance performs no certificate work");
  no_work = settings;
  no_work.max_certificate_cells = 1;
  check(!ic::certify_cut(box, {upper, lower}, {}, box_facets, {{}, {}}, no_work).valid,
        "bounded certificate workspace is enforced");
  if (std::fesetround(FE_UPWARD) == 0) {
    check(!ic::certify_cut(box, {upper, lower}, {}, box_facets, {{}, {}}, settings).valid,
          "unsupported arithmetic mode refuses");
    check(std::fesetround(FE_TONEAREST) == 0, "restore nearest rounding");
  }
  native_generation_control();
  return hbs_test::failures ? 1 : 0;
}
