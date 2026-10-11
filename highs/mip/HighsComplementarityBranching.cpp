/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsComplementarityBranching.cpp
 * @brief Complementarity pair branching: the engine side
 * (HighsSearch::complementarityBranch, HighsSearch::openComplementaritySibling)
 * and the policy side (built-in rules, stages, registry).  Overview and the
 * how-to for new policies: HighsComplementarityBranching.h.
 */
#include "mip/HighsComplementarityBranching.h"

#include <algorithm>
#include <cassert>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>

#include "io/HighsIO.h"
#include "lp_data/HighsOptions.h"
#include "mip/HighsDomain.h"
#include "mip/HighsLambdaCleanup.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsSearch.h"

// ===========================================================================
// Policy side: scorers, stages, built-in rules.
// ===========================================================================

double complBranchScoreProduct(const HighsComplBranchContext&,
                               const HighsComplBranchCandidate& c) {
  return std::fabs(c.value.primal) * std::fabs(c.value.dual);
}

// Rule 3 (maxminviolation): score each pair by min(|s|,|lambda|) and (via
// the argmax selection) branch on the pair with the largest such value --
// the most two-sided-infeasible pair. Unlike the product, a large-magnitude
// side cannot inflate the score of a pair that is nearly satisfied on its
// other side (scale-robust).
double complBranchScoreMinViolation(const HighsComplBranchContext&,
                                    const HighsComplBranchCandidate& c) {
  return c.value.violation;
}

// Rules 1 and 2 both branch by pseudocost; rule 2 additionally seeds the
// pseudocosts from LP-backed probing at the root (done in
// complementarityRootProbe, see complementarityBranchingSeedsPseudocost), so
// the estimates are warm from node 1 and then update dynamically like any
// pseudocost.  Row pairs, and every pair while the average pseudocost is
// still zero, are scored by the product.
double complBranchScorePseudocost(const HighsComplBranchContext& ctx,
                                  const HighsComplBranchCandidate& c) {
  const HighsPseudocost* pc = ctx.pseudocost;
  if (pc == nullptr || !(pc->getAvgPseudocost() > 0.0) || c.value.is_row)
    return complBranchScoreProduct(ctx, c);
  const auto& pv = c.value;
  // The primal-tight child moves the column BY the residual -- downward onto
  // a lower-side reference bound, upward onto an upper-side one; pick the
  // matching pseudocost direction.
  const double score_s =
      pv.col_boundtype == HighsBoundType::kUpper
          ? pc->getPseudocostDownByDelta(pv.primal_col, pv.primal)
          : pc->getPseudocostUpByDelta(pv.primal_col, pv.primal);
  const double score_lam = pc->getPseudocostDownByDelta(pv.dual_col, pv.dual);
  return score_s * score_lam;
}

HighsInt complBranchArgmax(const HighsComplBranchContext& ctx,
                           HighsComplBranchScorer scorer, double* best_score) {
  // The score is only a preference: every candidate is a violated pair that
  // MUST be branchable (a violated pair with a sub-feastol *product*, e.g.
  // s ~ 2e-6, lambda ~ 1e-2 on badly scaled instances, must still be
  // branched on), so the argmax starts from -inf, not from 0.
  double best = -kHighsInf;
  HighsInt best_k = -1;
  for (size_t k = 0; k < ctx.candidates.size(); ++k) {
    const double score = scorer(ctx, ctx.candidates[k]);
    if (score > best) {
      best = score;
      best_k = (HighsInt)k;
    }
  }
  if (best_score) *best_score = best;
  return best_k;
}

HighsInt complBranchCleanupRerank(const HighsComplBranchContext& ctx,
                                  HighsInt current, bool* changed) {
  if (changed) *changed = false;
  if (ctx.cleaned_dual == nullptr || ctx.candidates.empty()) return current;
  const std::vector<double>& lc_dual = *ctx.cleaned_dual;
  // Two ranking modes over the raw survivors (HBS_LAMBDA_CLEANUP_RANK):
  //   product (DEFAULT): no filter, score with the CLEANED dual.
  //   veto: filter on the cleaned dual, score with the RAW one --
  //     branch only among pairs stationarity actually forces.
  // Product is the measured default (434-instance sweep, uniform
  // weights: beats veto on every metric, no flips).  A third "guarded"
  // mode (product score + veto filter) is a measured DEAD END.
  // If the cleanup zeroed every candidate's dual, the modified products
  // are all ~0 / the veto set is empty, so the raw pick stands.
  // (full measurements + dead-end analysis: docs/lambda_cleanup.md)
  //
  // The candidate SET stays raw -- search progress semantics untouched --
  // only the ranking reads cleaned duals.
  static const bool lc_veto = [] {
    const char* p = std::getenv("HBS_LAMBDA_CLEANUP_RANK");
    return p != nullptr && std::strcmp(p, "veto") == 0;
  }();
  double lc_best_score = -kHighsInf;
  HighsInt lc_best = -1;
  double lc_max_dual = 0.0;
  for (size_t k = 0; k < ctx.candidates.size(); ++k) {
    const HighsComplBranchCandidate& c = ctx.candidates[k];
    const double cd = std::fabs(lc_dual[c.pair_index]);
    lc_max_dual = std::max(lc_max_dual, cd);
    if (lc_veto && cd <= ctx.feastol) continue;
    const double cscore =
        std::fabs(c.value.primal) * (lc_veto ? std::fabs(c.value.dual) : cd);
    if (cscore > lc_best_score) {
      lc_best_score = cscore;
      lc_best = (HighsInt)k;
    }
  }
  if (!(lc_max_dual > ctx.feastol && lc_best >= 0)) return current;
  if (changed) {
    // Same pair identity test the inline version used (by row / primal
    // column, not by list index).
    const auto& pv = ctx.candidates[lc_best].value;
    const bool cur_valid = current >= 0;
    const bool cur_is_row = cur_valid && ctx.candidates[current].value.is_row;
    const HighsInt cur_row = cur_valid ? ctx.candidates[current].value.row : -1;
    const HighsInt cur_s = cur_valid && !cur_is_row
                               ? ctx.candidates[current].value.primal_col
                               : -1;
    *changed = pv.is_row ? (!cur_is_row || pv.row != cur_row)
                         : (cur_is_row || pv.primal_col != cur_s);
  }
  // The engine commits the cleaned winner with EVERY per-winner field of the
  // candidate, including the bound-aware pin (col_boundtype/col_boundval):
  // a mismatched pin is a wrong bound spec (no-op children or an unsound
  // wrong-side pin).  Branching points stay the RAW clamped values: only the
  // RANKING used cleaned duals.  (rationale: docs/lambda_cleanup.md)
  return lc_best;
}

void complBranchPromote(const HighsComplBranchContext& ctx,
                        HighsComplBranchSelection& sel) {
  // LEVERAGE-PROMOTED PICK.  The candidate list only holds pairs the node LP
  // VIOLATES.  A complementarity pair is a valid dichotomy either way (one
  // child pins the primal member at its reference bound, the other zeroes
  // the dual; together they cover every complementarity-feasible point), and
  // the highest-value dichotomy on a KKT model is routinely one the LP
  // satisfies: the dual sits at 0 in the LP, so the pair scores zero
  // violation, yet fixing its UPPER bound to 0 is what unlocks the
  // stationarity FBBT cascade that pins thousands of primal members at once.
  // complementarityRootProbe measured each pair's TWO-SIDED value min(zA, zB)
  // and published the winners in compl_leverage_pairs_ (best first, capped,
  // gated on a large fraction of the root gap).  Branch on the first one
  // still open here (the engine already dropped the closed ones).
  // Priority only; never correctness.
  // (mushroom-best_50_50: 2231 -> 5 nodes.  docs: compl_probe.md)
  //
  // CONTRACT: only ever REORDER a branching decision already made.  With no
  // selection the node is not a branching node at all -- it falls through
  // to the all-fixed prune in branch() -- and turning that into a branch
  // would spend nodes re-deriving the same prune.
  if (sel.empty() || ctx.promoted.empty()) return;
  sel.source = HighsComplBranchSelection::Source::kPromoted;
  sel.index = 0;
}

HighsComplBranchSelection HighsComplBranchingScoredPolicy::select(
    const HighsComplBranchContext& ctx) {
  HighsComplBranchSelection sel;
  HighsInt pick = complBranchArgmax(ctx, scorer_, &sel.score);
  if (cleanup_rerank_)
    pick = complBranchCleanupRerank(ctx, pick, &sel.cleanup_changed_pick);
  if (pick >= 0) {
    sel.source = HighsComplBranchSelection::Source::kViolated;
    sel.index = pick;
  }
  if (promote_) complBranchPromote(ctx, sel);
  return sel;
}

HighsComplBranchSelection HighsComplBranchingPackingPolicy::select(
    const HighsComplBranchContext& ctx) {
  auto fallback = [&] {
    return HighsComplBranchingScoredPolicy("max-product", complBranchScoreProduct,
                                           true, true).select(ctx);
  };
  if (!ctx.packing_price || !ctx.lp_solution) return fallback();
  const auto& data = *ctx.packing_price;
  const auto& point = *ctx.lp_solution;
  const HighsInt ncol = point.size();
  if (data.resources.empty() || data.published_num_col != ncol) return fallback();
  auto valid_col = [&](HighsInt c) { return c >= 0 && c < ncol; };
  const size_t nr = data.resources.size();
  std::vector<double> uncertainty(nr), influence(nr), weighted_proximity(nr, 0),
                      weight_sum(nr, 0), item_proximity(data.items.size(), 0);
  double max_influence = 0, max_profit = 1;
  for (const auto& resource : data.resources)
    max_influence = std::max(max_influence, resource.influence);
  for (const auto& item : data.items) max_profit = std::max(max_profit, item.profit);
  boosts_.assign(ncol, 1);
  for (size_t i = 0; i < nr; ++i) {
    const auto& resource = data.resources[i];
    if (!valid_col(resource.dual_col) ||
        !(std::isfinite(resource.initial_cap) && resource.initial_cap > 0) ||
        !std::isfinite(resource.influence)) return fallback();
    double lower = 0, upper = resource.initial_cap;
    if (ctx.localdom && resource.dual_col < (HighsInt)ctx.localdom->col_lower_.size() &&
        resource.dual_col < (HighsInt)ctx.localdom->col_upper_.size()) {
      lower = std::max(0.0, ctx.localdom->col_lower_[resource.dual_col]);
      upper = std::min(upper, ctx.localdom->col_upper_[resource.dual_col]);
    }
    uncertainty[i] = std::min(1.0, std::max(0.0, upper - lower) / resource.initial_cap);
    influence[i] = max_influence > 0 ? std::min(1.0, std::max(0.0,
                                  resource.influence / max_influence)) : 1.0;
  }
  for (size_t j = 0; j < data.items.size(); ++j) {
    const auto& item = data.items[j];
    if (!(std::isfinite(item.profit) && item.profit > 0)) return fallback();
    long double reduced = item.profit;
    for (const auto& entry : item.coefficients) {
      if (entry.resource < 0 || entry.resource >= (HighsInt)nr ||
          !(std::isfinite(entry.value) && entry.value > 0)) return fallback();
      const double price = point[data.resources[entry.resource].dual_col];
      if (!std::isfinite(price)) return fallback();
      reduced -= (long double)entry.value * std::max(0.0, price);
    }
    // Proximity to p-F'pi=0 is a preference only. It cannot supply any
    // bound, prune, candidate or alternative branch disjunction.
    const double proximity = std::isfinite(reduced)
        ? 1 / (1 + std::abs(reduced) / std::max(1.0, item.profit)) : 0;
    item_proximity[j] = proximity;
    for (const auto& entry : item.coefficients) {
      const long double t = (long double)entry.value *
          data.resources[entry.resource].initial_cap / item.profit;
      const double normalized = std::isfinite(t) ? (double)(t / (1 + t)) : 1;
      const double weight = (item.profit / max_profit) * normalized;
      weighted_proximity[entry.resource] += weight * proximity;
      weight_sum[entry.resource] += weight;
    }
  }
  for (size_t i = 0; i < nr; ++i) {
    const double proximity = weight_sum[i] > 0
        ? weighted_proximity[i] / weight_sum[i] : 0;
    boosts_[data.resources[i].dual_col] = 1 +
        2 * influence[i] * uncertainty[i] * (0.5 + 0.5 * proximity);
  }
  for (size_t j = 0; j < data.items.size(); ++j) {
    const auto& item = data.items[j];
    double collective = 0;
    for (const auto& entry : item.coefficients)
      collective += influence[entry.resource] * uncertainty[entry.resource];
    if (!item.coefficients.empty()) collective /= item.coefficients.size();
    const double boost = 1 + 0.5 * collective * item_proximity[j];
    for (HighsInt column : {item.cap_dual_col, item.lower_dual_col, item.upper_dual_col})
      if (valid_col(column)) boosts_[column] = std::max(boosts_[column], boost);
  }
  HighsComplBranchSelection selection;
  bool cleaned_active = false;
  if (ctx.cleaned_dual)
    for (const auto& candidate : ctx.candidates)
      if (candidate.pair_index >= 0 &&
          candidate.pair_index < (HighsInt)ctx.cleaned_dual->size() &&
          std::isfinite((*ctx.cleaned_dual)[candidate.pair_index]) &&
          std::abs((*ctx.cleaned_dual)[candidate.pair_index]) > ctx.feastol)
        cleaned_active = true;
  static const bool cleaned_veto = [] {
    const char* rank = std::getenv("HBS_LAMBDA_CLEANUP_RANK");
    return rank && std::strcmp(rank, "veto") == 0;
  }();
  HighsInt raw_pick = -1;
  double raw_score = -kHighsInf;
  for (size_t i = 0; i < ctx.candidates.size(); ++i) {
    const auto& candidate = ctx.candidates[i];
    const double boost = valid_col(candidate.value.dual_col)
        ? boosts_[candidate.value.dual_col] : 1;
    const double raw = complBranchScoreProduct(ctx, candidate) * boost;
    if (raw > raw_score) { raw_score = raw; raw_pick = i; }
    double score = raw;
    if (cleaned_active && candidate.pair_index >= 0 &&
        candidate.pair_index < (HighsInt)ctx.cleaned_dual->size()) {
      const double dual = std::abs((*ctx.cleaned_dual)[candidate.pair_index]);
      if (!std::isfinite(dual)) continue;
      if (cleaned_veto && dual <= ctx.feastol) continue;
      if (!cleaned_veto) score = std::abs(candidate.value.primal) * dual * boost;
    }
    if (score > selection.score) {
      selection.source = HighsComplBranchSelection::Source::kViolated;
      selection.index = i;
      selection.score = score;
    }
  }
  selection.cleanup_changed_pick = cleaned_active && raw_pick >= 0 &&
                                   selection.index != raw_pick;
  complBranchPromote(ctx, selection);
  return selection;
}

// ===========================================================================
// Registry.
// ===========================================================================

HighsInt complBranchPackingResponsePair(const HighsComplBranchContext& ctx,
                                       const HighsLp& model) {
  if (ctx.candidates.empty() || !ctx.packing_price || !ctx.lp_solution)
    return -1;
  const auto& data = *ctx.packing_price;
  const auto& point = *ctx.lp_solution;
  const HighsInt ncol = model.num_col_;
  if (data.published_num_col != ncol || (HighsInt)point.size() != ncol)
    return -1;
  auto valid_col = [&](HighsInt col) { return col >= 0 && col < ncol; };
  auto lower = [&](HighsInt col) {
    return ctx.localdom ? ctx.localdom->col_lower_[col] : model.col_lower_[col];
  };
  auto upper = [&](HighsInt col) {
    return ctx.localdom ? ctx.localdom->col_upper_[col] : model.col_upper_[col];
  };
  if (ctx.localdom && ((HighsInt)ctx.localdom->col_lower_.size() != ncol ||
                      (HighsInt)ctx.localdom->col_upper_.size() != ncol))
    return -1;
  double max_profit = 1, max_influence = 1;
  for (const auto& item : data.items) max_profit = std::max(max_profit, item.profit);
  for (const auto& r : data.resources) max_influence = std::max(max_influence, r.influence);
  HighsInt best_pair = -1;
  double best_score = 0;
  for (const auto& item : data.items) {
    const HighsInt index = item.response_pair_index;
    if (index < 0 || index >= (HighsInt)model.bilevel_.pairs.size()) continue;
    const auto& pair = model.bilevel_.pairs[index];
    const HighsInt q = item.cap_dual_col, mu = item.lower_dual_col;
    if (!valid_col(q) || !valid_col(mu) || pair.first != q || pair.second != mu ||
        pair.at_upper || pair.bound_val != 0 || lower(q) < 0 || lower(mu) < 0 ||
        upper(q) <= ctx.feastol || upper(mu) <= ctx.feastol ||
        !(std::isfinite(item.profit) && item.profit > 0)) continue;
    long double lo = 0, hi = 0, at = 0;
    double influence = 0;
    bool valid = true;
    for (const auto& entry : item.coefficients) {
      if (entry.resource < 0 || entry.resource >= (HighsInt)data.resources.size() ||
          !std::isfinite(entry.value) || entry.value <= 0) { valid = false; break; }
      const auto& r = data.resources[entry.resource];
      if (!valid_col(r.dual_col) || !std::isfinite(r.initial_cap) || r.initial_cap <= 0 ||
          !std::isfinite(point[r.dual_col])) { valid = false; break; }
      const double l = std::max(0.0, lower(r.dual_col));
      const double u = std::min(r.initial_cap, upper(r.dual_col));
      lo += (long double)entry.value * l;
      hi += (long double)entry.value * std::max(l, u);
      at += (long double)entry.value * std::max(0.0, point[r.dual_col]);
      influence += std::min(1.0, std::max(0.0, r.influence / max_influence));
    }
    // An unpinned upper multiplier moves the threshold too. Its current
    // value is a heuristic box shift; no bound/certificate uses this score.
    if (valid_col(item.upper_dual_col)) {
      const double upper_dual = point[item.upper_dual_col];
      if (!std::isfinite(upper_dual)) valid = false;
      else { lo += std::max(0.0, upper_dual); hi += std::max(0.0, upper_dual);
             at += std::max(0.0, upper_dual); }
    }
    if (!valid || !std::isfinite(lo) || !std::isfinite(hi) || hi <= lo) continue;
    const long double t = (item.profit - lo) / (hi - lo);
    if (!(t > 0 && t < 1)) continue;
    const double balance = (double)(4 * t * (1 - t));
    const double proximity = (double)(1 / (1 + std::abs(item.profit - at) / item.profit));
    if (!item.coefficients.empty()) influence /= item.coefficients.size();
    const double score = balance * (0.5 + 0.5 * proximity) *
                         (0.5 + 0.5 * influence) * item.profit / max_profit;
    if (score > best_score) { best_score = score; best_pair = index; }
  }
  return best_pair;
}

namespace {

struct RegistryEntry {
  std::string description;
  ComplementarityBranchingPolicyRegistry::Factory factory;
  bool seeds_pseudocost_from_probe;
};

struct Registry {
  std::mutex mutex;
  std::map<std::string, RegistryEntry> entries;
};

// Registry key of a policy name.  Highs::setOptionValue trims and lowercases
// every non-file-name string option (possibleLowerCaseOptionValue in
// HighsOptions.cpp), so mip_complementarity_branching_policy always arrives
// normalised; normalising registration and every lookup the same way makes
// names case-insensitive instead of silently unselectable when registered
// with upper case.
std::string registryKey(const std::string& name) {
  const size_t b = name.find_first_not_of(' ');
  if (b == std::string::npos) return std::string();
  const size_t e = name.find_last_not_of(' ');
  std::string key = name.substr(b, e - b + 1);
  std::transform(key.begin(), key.end(), key.begin(),
                 [](unsigned char c) { return (char)std::tolower(c); });
  return key;
}

ComplementarityBranchingPolicyRegistry::Factory scoredFactory(
    const char* name, HighsComplBranchScorer scorer, bool cleanup_rerank) {
  return [name, scorer, cleanup_rerank] {
    return std::unique_ptr<ComplementarityBranchingPolicy>(
        new HighsComplBranchingScoredPolicy(name, scorer, cleanup_rerank,
                                            /*promote=*/true));
  };
}

// Function-local static: built-ins exist before any static registrar in
// another translation unit can run, whatever the initialisation order.
Registry& registry() {
  static Registry* reg = [] {
    Registry* r = new Registry();
    // The four historic rules of mip_complementarity_branching_rule.  The
    // lambda-cleanup re-rank applies to the product rule only.
    r->entries["max-product"] = {
        "rule 0: largest |s|*|lambda|, lambda-cleanup re-rank, promotion",
        scoredFactory("max-product", complBranchScoreProduct, true), false};
    r->entries["pseudocost"] = {
        "rule 1: pseudocost product (max-product until pseudocosts exist), "
        "promotion",
        scoredFactory("pseudocost", complBranchScorePseudocost, false), false};
    r->entries["probe"] = {
        "rule 2: as pseudocost, warm-started from root probing, promotion",
        scoredFactory("probe", complBranchScorePseudocost, false), true};
    r->entries["maxminviolation"] = {
        "rule 3: largest min(|s|,|lambda|), promotion",
        scoredFactory("maxminviolation", complBranchScoreMinViolation, false),
        false};
    r->entries["packing-resource"] = {
        "packing resource influence and price-uncertainty weighted product",
        [] { return std::unique_ptr<ComplementarityBranchingPolicy>(
                 new HighsComplBranchingPackingPolicy()); }, false};
    return r;
  }();
  return *reg;
}

}  // namespace

bool ComplementarityBranchingPolicyRegistry::registerPolicy(
    const std::string& name, const std::string& description, Factory factory,
    bool seeds_pseudocost_from_probe) {
  const std::string key = registryKey(name);
  if (key.empty() || !factory) return false;
  Registry& reg = registry();
  std::lock_guard<std::mutex> lock(reg.mutex);
  if (reg.entries.count(key)) return false;
  RegistryEntry entry;
  entry.description = description;
  entry.factory = std::move(factory);
  entry.seeds_pseudocost_from_probe = seeds_pseudocost_from_probe;
  reg.entries[key] = std::move(entry);
  return true;
}

bool ComplementarityBranchingPolicyRegistry::contains(const std::string& name) {
  Registry& reg = registry();
  std::lock_guard<std::mutex> lock(reg.mutex);
  return reg.entries.count(registryKey(name)) != 0;
}

std::unique_ptr<ComplementarityBranchingPolicy>
ComplementarityBranchingPolicyRegistry::create(const std::string& name) {
  Factory factory;
  {
    Registry& reg = registry();
    std::lock_guard<std::mutex> lock(reg.mutex);
    auto it = reg.entries.find(registryKey(name));
    if (it == reg.entries.end()) return nullptr;
    factory = it->second.factory;
  }
  // Called outside the lock, so a factory may itself use the registry.
  return factory();
}

std::vector<std::string> ComplementarityBranchingPolicyRegistry::names() {
  Registry& reg = registry();
  std::lock_guard<std::mutex> lock(reg.mutex);
  std::vector<std::string> out;
  for (const auto& e : reg.entries) out.push_back(e.first);
  return out;
}

std::string ComplementarityBranchingPolicyRegistry::description(
    const std::string& name) {
  Registry& reg = registry();
  std::lock_guard<std::mutex> lock(reg.mutex);
  auto it = reg.entries.find(registryKey(name));
  return it == reg.entries.end() ? std::string() : it->second.description;
}

bool ComplementarityBranchingPolicyRegistry::seedsPseudocostFromProbe(
    const std::string& name) {
  Registry& reg = registry();
  std::lock_guard<std::mutex> lock(reg.mutex);
  auto it = reg.entries.find(registryKey(name));
  return it != reg.entries.end() && it->second.seeds_pseudocost_from_probe;
}

const char* complementarityBranchingRuleName(HighsInt rule) {
  switch (rule) {
    case 1:
      return "pseudocost";
    case 2:
      return "probe";
    case 3:
      return "maxminviolation";
    default:
      return "max-product";
  }
}

std::string complementarityBranchingPolicyName(const HighsOptions& options,
                                               bool* unknown) {
  if (unknown) *unknown = false;
  const std::string& name = options.mip_complementarity_branching_policy;
  if (!name.empty()) {
    if (ComplementarityBranchingPolicyRegistry::contains(name))
      return registryKey(name);
    if (unknown) *unknown = true;
  }
  return complementarityBranchingRuleName(
      options.mip_complementarity_branching_rule);
}

std::string complementarityBranchingPolicyName(
    const HighsOptions& options, const HighsLp::HighsPackingPriceData& packing,
    bool* unknown) {
  if (options.mip_complementarity_branching_policy.empty() &&
      options.mip_complementarity_branching_rule == 0 &&
      !packing.resources.empty()) {
    if (unknown) *unknown = false;
    return "packing-resource";
  }
  // In particular, an unknown explicit name follows the ordinary integer
  // rule fallback. A typo must never opt into a structural policy.
  return complementarityBranchingPolicyName(options, unknown);
}

bool complementarityBranchingSeedsPseudocost(const HighsOptions& options) {
  return ComplementarityBranchingPolicyRegistry::seedsPseudocostFromProbe(
      complementarityBranchingPolicyName(options));
}

std::string complementarityBranchingCheckOptions(const HighsOptions& options) {
  bool unknown = false;
  std::string name = complementarityBranchingPolicyName(options, &unknown);
  if (unknown)
    highsLogUser(options.log_options, HighsLogType::kWarning,
                 "Unknown mip_complementarity_branching_policy \"%s\"; "
                 "using mip_complementarity_branching_rule = %d (%s)\n",
                 options.mip_complementarity_branching_policy.c_str(),
                 (int)options.mip_complementarity_branching_rule, name.c_str());
  return name;
}

// ===========================================================================
// Engine side (HighsSearch members; see HighsComplementarityBranching.h).
// ===========================================================================

namespace {

// Policy instance for a search: the configured one, or the int rule's
// built-in when the configured name is unknown (reported once per solve by
// complementarityBranchingCheckOptions) or its factory returns nullptr.
std::unique_ptr<ComplementarityBranchingPolicy> createConfiguredPolicy(
    const HighsOptions& options, const HighsLp::HighsPackingPriceData* packing) {
  const std::string name = packing
      ? complementarityBranchingPolicyName(options, *packing)
      : complementarityBranchingPolicyName(options);
  std::unique_ptr<ComplementarityBranchingPolicy> policy =
      ComplementarityBranchingPolicyRegistry::create(name);
  if (!policy) {
    const char* fallback = complementarityBranchingRuleName(
        options.mip_complementarity_branching_rule);
    // Once per process: a search is created per worker and per heuristic
    // dive, so a per-search warning would flood the log.
    static std::once_flag warned;
    std::call_once(warned, [&] {
      highsLogUser(options.log_options, HighsLogType::kWarning,
                   "Complementarity branching policy \"%s\": factory "
                   "returned no policy; using \"%s\"\n",
                   name.c_str(), fallback);
    });
    policy = ComplementarityBranchingPolicyRegistry::create(fallback);
  }
  assert(policy);
  return policy;
}

// Does the primal-tight child of `pv` strictly tighten the local domain?
bool primalChildTightens(
    const HighsDomain& localdom,
    const HighsMipSolverData::ComplementarityPairValue& pv) {
  if (pv.is_row)
    return !(pv.row_boundtype == HighsBoundType::kLower
                 ? pv.row_boundval <= localdom.row_lower_[pv.row]
                 : pv.row_boundval >= localdom.row_upper_[pv.row]);
  return !(pv.col_boundtype == HighsBoundType::kUpper
               ? localdom.col_upper_[pv.primal_col] <= pv.col_boundval
               : localdom.col_lower_[pv.primal_col] >= pv.col_boundval);
}

HighsComplBranchCandidate makeCandidate(
    const HighsDomain& localdom, HighsInt pair_index,
    const HighsMipSolverData::ComplementarityPairValue& pv, bool pin_flipped) {
  HighsComplBranchCandidate c;
  c.pair_index = pair_index;
  c.value = pv;
  c.pin_flipped = pin_flipped;
  if (pv.is_row) {
    c.primal_lower = localdom.row_lower_[pv.row];
    c.primal_upper = localdom.row_upper_[pv.row];
  } else {
    c.primal_lower = localdom.col_lower_[pv.primal_col];
    c.primal_upper = localdom.col_upper_[pv.primal_col];
  }
  c.dual_lower = localdom.col_lower_[pv.dual_col];
  c.dual_upper = localdom.col_upper_[pv.dual_col];
  return c;
}

}  // namespace

bool HighsSearch::complementarityBranch(NodeData& currnode, double childLb,
                                        NodeResult& result) {
  if (mipsolver.model_->bilevel_.pairs.empty() &&
      mipsolver.model_->bilevel_.row_pairs.empty())
    return false;
  const auto& sol = lp->getLpSolver().getSolution().col_value;
  if (sol.empty()) return false;
  HighsMipSolverData& mipdata = *mipsolver.mipdata_;
  const auto& packing_data = mipsolver.model_->bilevel_.packing_price;
  const HighsLp::HighsPackingPriceData* packing =
      !mipsolver.submip && !packing_data.resources.empty() &&
      packing_data.published_num_col == mipsolver.model_->num_col_ &&
      packing_data.published_num_col == (HighsInt)sol.size() &&
      packing_data.mapped_generation == mipdata.numRestarts + 1
          ? &packing_data : nullptr;

  // ---- Engine pre-selection step: lambda-cleanup ------------------------
  // λ-cleanup (HBS_LAMBDA_CLEANUP): the node LP's dual-block values are
  // pivot luck (zero cost, pinned only by stationarity), so re-derive
  // canonical duals as the min-complementarity-gap point of the small
  // auxiliary LP before scoring pairs.  Cleaned values feed ONLY the policy
  // (read-only, HighsComplBranchContext::cleaned_dual) and the incumbent
  // overlay here -- never the LP solution, pseudocosts, or the domain (see
  // HighsLambdaCleanup.h).
  HighsLambdaCleanup& lc = mipdata.lambda_cleanup_;
  std::vector<double> lc_dual, lc_float;
  bool lc_ok = false;
  if (lambdaCleanupEnabled() && lc.built) {
    const HighsLambdaCleanup::Result lc_res =
        lc.run(mipdata, localdom, sol, lambdaCleanupWorker_, lc_dual, lc_float);
    if (lc_res == HighsLambdaCleanup::Result::kInfeasiblePrune) {
      // The subtree's dual-completion system is empty under the current
      // local bounds (see HighsLambdaCleanup::run).  Those bounds include
      // cutoff-conditional tightenings, so the exact claim is "no KKT
      // point BETTER THAN THE CUTOFF below this node" -- which is
      // precisely kBoundExceeding, and why this must never be upgraded
      // to an infeasibility result or conflict.
      mipdata.debugSolution.nodePruned(localdom);
      // Credit the pruned subtree, as every other prune site does
      // (evaluateNode, currentNodeToQueue, openNodesToQueue, backtrack).
      // dive() returns straight out on a non-kBranched result and
      // backtrack() credits nothing for the popped node, so omitting this
      // silently under-counts pruned_treeweight -- which drives the
      // heuristic-effort estimator, making the solver believe it is
      // earlier in the tree than it is and over-spend on heuristics.
      treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
      currnode.opensubtrees = 0;
      result = NodeResult::kBoundExceeding;
      return true;
    }
    lc_ok = lc_res == HighsLambdaCleanup::Result::kCleaned;
    if (lc_ok && lp->getFractionalIntegers().empty() &&
        lp->unscaledPrimalFeasible(lp->getStatus())) {
      // Gap-zero incumbent hunt: if the cleaned duals resolve every pair,
      // the node solution overlaid with them is a feasible candidate.
      // addIncumbent independently re-certifies complementarity and
      // original-space feasibility, so a rejected overlay just falls
      // through to raw branching.
      std::vector<double> overlay(sol);
      for (size_t c = 0; c < lc.float_cols.size(); ++c) {
        const HighsInt mc = lc.float_cols[c];
        if (mc >= 0 && mc < (HighsInt)overlay.size() && c < lc_float.size())
          overlay[mc] = lc_float[c];
      }
      lc.normalizePackingResponseDuals(overlay);
      if (mipdata.complementarityFeasible(overlay)) {
        ++lc.gapzero_nodes_;
        ++lc.incumbent_attempts_;
        double cutoffbnd = getCutoffBound();
        // Float columns all carry zero cost in the PRESOLVED model (a
        // build eligibility condition), so the overlay's objective equals
        // the node objective in that space.  Note this is NOT necessarily
        // its ORIGINAL-space objective: postsolve can reconstruct
        // eliminated columns, with their original cost, as functions of
        // surviving float columns.  Safe in the worsening direction (the
        // transformed value is re-read on acceptance); in the improving
        // direction a solobj < upper_bound gate can discard a genuinely
        // improving overlay.  Quality only, never unsound.
        if (addIncumbent(overlay, lp->getObjective(),
                         inheuristic ? heuristic_source
                                     : kSolutionSourceBilevelLambdaOverlay))
          ++lc.incumbents_;
        if (getUpperLimit() < cutoffbnd) lp->setObjectiveLimit(getUpperLimit());
        if (lp->unscaledDualFeasible(lp->getStatus()) &&
            lp->getObjective() >= getUpperLimit()) {
          addBoundExceedingConflict();
          mipdata.debugSolution.nodePruned(localdom);
          treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
          currnode.opensubtrees = 0;
          result = NodeResult::kBoundExceeding;
          return true;
        }
      }
    }
  }

  if (!complBranching_)
    complBranching_ = std::make_shared<HighsComplBranchingState>();
  HighsComplBranchingState& state = *complBranching_;
  if (!state.policy)
    state.policy = createConfiguredPolicy(*mipsolver.options_mip_, packing);
  std::vector<HighsComplBranchCandidate>& candidates = state.candidates;
  std::vector<HighsComplBranchCandidate>& promoted = state.promoted;
  candidates.clear();
  promoted.clear();
  HighsInt response_promoted_index = -1;

  // ---- Candidate construction (violated pairs) --------------------------
  // Any pair that fails the leaf feasibility test (min(|s|,|lam|) >
  // feastol, see evaluateNode) MUST become a branching candidate, else
  // the node falls through to the all-columns-fixed pruning path in
  // branch() and a feasible subtree is lost.
  const double feastol = mipdata.feastol;
  const HighsInt numpairs = mipdata.numComplementarityPairs();
  for (HighsInt i = 0; i < numpairs; ++i) {
    // Clamped against the local domain: this is a branching decision, so
    // the question is what is still open in THIS node.  Without it a node
    // LP that is only scaled-optimal reports violations of pairs the node
    // has already resolved -- see the comment on the no-op guard below.
    auto pairval = mipdata.complementarityPairValue(i, sol, &localdom);
    // A pair is a branching candidate only if it fails the same per-part
    // test the leaf check uses; the product is used only for scoring.
    if (!pairval.valid || pairval.violation <= feastol) continue;
    // ... and only if its primal-tight child would actually tighten the
    // local domain.  CONTRACT: without this guard a non-tightening child
    // still lands on the domain stack (changeBound accepts it for reason
    // kBranching) and dive() reads it as progress -- an infinite no-op
    // dive.  Also covers the one case the clamp above does not: a column
    // pair whose primal side has a NEGATIVE lower bound.
    // (hang history + measurements: docs/propagation_hardening.md)
    //
    // Indexing localdom directly is safe: a `valid` pair value has already
    // established `primal_col < colvalue.size()` and `row + 1 <
    // ARstart_.size()`, and HighsDomain's bound arrays are copies of the
    // model's, so they are exactly numCol / numRow.
    bool pin_flipped = false;
    if (pairval.is_row) {
      assert(pairval.row < (HighsInt)localdom.row_lower_.size());
      assert(pairval.row < (HighsInt)localdom.row_upper_.size());
      if (!primalChildTightens(localdom, pairval)) continue;
    } else {
      assert(pairval.primal_col < (HighsInt)localdom.col_upper_.size());
      // No-op guard, side-aware: the primal-tight child pins the column
      // AT the pair's reference bound (col_boundval/col_boundtype), so
      // it only tightens when the local domain is not already there.
      if (!primalChildTightens(localdom, pairval)) {
        // Backlog 2.4, the REAL fix.  This guard's own scenario is a
        // primal side that can sit BELOW its reference bound (the pair
        // is violated with the pin side already at the reference), and
        // there the standard one-sided pin never enforced s == 0 in the
        // first place: with the pin side at the reference, s = 0 means
        // the column is FIXED there, i.e. the OTHER side must rise to
        // the reference.  So flip the pin to the side that tightens.
        // The dichotomy is unchanged -- {column fixed at the reference}
        // union {lambda = 0} still covers every pair-feasible point --
        // and both children strictly tighten, so this candidate goes
        // through the ordinary pair-branch machinery (the reverted
        // repair's mistake was inventing a NEW exit instead).  If the
        // flipped side is ALSO at the reference the column is fixed
        // there, the clamped residual is 0 and the pair was never a
        // candidate, so this branch is complete.
        const bool flipped_tightens =
            pairval.col_boundtype == HighsBoundType::kUpper
                ? localdom.col_lower_[pairval.primal_col] < pairval.col_boundval
                : localdom.col_upper_[pairval.primal_col] >
                      pairval.col_boundval;
        if (!flipped_tightens) continue;
        pairval.col_boundtype = pairval.col_boundtype == HighsBoundType::kUpper
                                    ? HighsBoundType::kLower
                                    : HighsBoundType::kUpper;
        pin_flipped = true;
      }
    }
    candidates.push_back(makeCandidate(localdom, i, pairval, pin_flipped));
  }

  // ---- Probe-promoted open pairs ----------------------------------------
  // Offered only when there is a violated candidate (a promotion reorders a
  // branching decision, it never creates one).  Both children must still
  // strictly tighten the local domain -- the same guard the violated loop
  // applies -- so a promoted pick can neither lose a feasible subtree nor
  // create a no-op dive.
  if (!candidates.empty()) {
    for (HighsInt pi : mipdata.compl_leverage_pairs_) {
      if (pi < 0 || pi >= numpairs) continue;
      const auto pv = mipdata.complementarityPairValue(pi, sol, &localdom);
      if (!pv.valid) continue;
      // Already resolved in this node: nothing left to branch on.
      if (pv.dual_col < 0 || localdom.col_upper_[pv.dual_col] <= feastol)
        continue;
      if (!primalChildTightens(localdom, pv)) continue;
      promoted.push_back(makeCandidate(localdom, pi, pv, false));
    }
    if (packing && std::strcmp(state.policy->name(), "packing-resource") == 0) {
      HighsComplBranchContext response_ctx(candidates, promoted, feastol);
      response_ctx.packing_price = packing;
      response_ctx.lp_solution = &sol;
      response_ctx.localdom = &localdom;
      const HighsInt pi = complBranchPackingResponsePair(response_ctx, *mipsolver.model_);
      if (pi >= 0) {
        const auto pv = mipdata.complementarityPairValue(pi, sol, &localdom);
        if (pv.valid && !pv.is_row && pv.col_boundtype == HighsBoundType::kUpper &&
            pv.col_boundval == 0 && localdom.col_upper_[pv.dual_col] > feastol &&
            primalChildTightens(localdom, pv)) {
          response_promoted_index = promoted.size();
          promoted.push_back(makeCandidate(localdom, pi, pv, false));
        }
      }
    }
  }

  // ---- Selection (policy) -----------------------------------------------
  HighsComplBranchSelection sel;
  if (!candidates.empty()) {
    HighsComplBranchContext ctx(candidates, promoted, feastol);
    ctx.cleaned_dual = lc_ok ? &lc_dual : nullptr;
    ctx.pseudocost = &pseudocost;
    ctx.localdom = &localdom;
    ctx.depth = localdom.getBranchDepth();
    ctx.packing_price = packing;
    ctx.lp_solution = &sol;
    const char* packing_verbose = std::getenv("HBS_VERBOSE");
    if (packing && std::strcmp(state.policy->name(), "packing-resource") == 0 &&
        packing_verbose && std::atoi(packing_verbose) != 0 &&
        !mipdata.packing_resource_policy_reported.exchange(true))
      highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                   "[packing-resource] complementarity policy active: "
                   "%d resource prices, %d items\n",
                   (int)packing->resources.size(), (int)packing->items.size());
    sel = state.policy->select(ctx);
    if (sel.cleanup_changed_pick) ++lc.picks_changed_;
    const bool sel_ok =
        (sel.source == HighsComplBranchSelection::Source::kViolated &&
         sel.index >= 0 && sel.index < (HighsInt)candidates.size()) ||
        (sel.source == HighsComplBranchSelection::Source::kPromoted &&
         sel.index >= 0 && sel.index < (HighsInt)promoted.size());
    if (!sel_ok) {
      // SAFETY NET: violated pairs remain, so this node MUST branch -- the
      // all-fixed prune in branch() would discard a feasible subtree.  A
      // policy that abstains (or returns garbage) gets the max-product
      // pick; if even that scores nothing (NaN), the first candidate.
      double score = -kHighsInf;
      HighsInt k = complBranchArgmax(ctx, complBranchScoreProduct, &score);
      if (k < 0) k = 0;
      sel.source = HighsComplBranchSelection::Source::kViolated;
      sel.index = k;
      sel.score = score;
    }
  }

  const HighsComplBranchCandidate* pick =
      sel.empty() ? nullptr
      : sel.source == HighsComplBranchSelection::Source::kViolated
          ? &candidates[sel.index]
          : &promoted[sel.index];

  // DIAGNOSTIC ONLY (HBS_BRANCH_TRACE): one line per complementarity
  // branching decision -- which dual column was picked and at what depth.
  {
    static const bool btrace = std::getenv("HBS_BRANCH_TRACE") != nullptr;
    if (btrace)
      fprintf(
          stderr, "[btrace] depth=%d lam=%d s=%d row=%d score=%g\n",
          (int)localdom.getBranchDepth(), pick ? (int)pick->value.dual_col : -1,
          pick && !pick->value.is_row ? (int)pick->value.primal_col : -1,
          pick && pick->value.is_row ? (int)pick->value.row : -1, sel.score);
  }
  if (pick == nullptr) return false;
  if (sel.source == HighsComplBranchSelection::Source::kPromoted &&
      sel.index == response_promoted_index)
    ++mipdata.packing_response_branches;

  // ---- Execution ---------------------------------------------------------
  // Branching points come from the clamped values: they feed pseudocost
  // observations, which must describe the node the child was actually cut
  // from.
  const auto& pv = pick->value;
  if (pv.is_row) {
    // Row-active branch: the primal-tight child forces the inequality row
    // to equality.
    currnode.branchingdecision.column = pv.row;
    currnode.branchingdecision.boundtype = pv.row_boundtype;
    currnode.branchingdecision.boundval = pv.row_boundval;
    currnode.branchingdecision.isRow = true;
    currnode.branching_point = pv.row_activity;
  } else {
    currnode.branchingdecision.column = pv.primal_col;
    // Pin the primal member AT its pair's reference bound: {kUpper, 0}
    // for the historic lower-side-at-zero pairs, {kLower, ub} for an
    // upper-side pair (or the flipped side, see the candidate loop).
    currnode.branchingdecision.boundtype = pv.col_boundtype;
    currnode.branchingdecision.boundval = pv.col_boundval;
    currnode.branchingdecision.isRow = false;
    // CONTRACT: the branching POINT is the column VALUE, not the residual
    // -- pseudocost deltas are boundval - point.  They coincide only for
    // the historic at_upper=false, bound_val=0 encoding.
    // (bug history: docs/lambda_cleanup.md)
    currnode.branching_point = pv.col_value;
  }
  currnode.compl_sibling_col = pv.dual_col;
  currnode.compl_sibling_branching_point = pv.dual;
  currnode.other_child_lb = childLb;
  return false;
}

bool HighsSearch::openComplementaritySibling(NodeData& currnode) {
  if (currnode.compl_sibling_col == -1) return false;
  // CONTRACT: the second child of a complementarity branch fixes the
  // sibling (dual) variable -- NEVER the integer-complement flip, which
  // would turn (s = 0 OR lambda = 0) into (s <= 0 OR s >= 1) on a
  // continuous column and silently lose every solution with s in (0,1).
  // (bug history: docs/propagation_hardening.md)
  // Reset isRow: the dual side is always a column bound change even when
  // the primal-tight side was a row-active branch.
  currnode.branchingdecision.column = currnode.compl_sibling_col;
  currnode.branchingdecision.boundtype = HighsBoundType::kUpper;
  currnode.branchingdecision.boundval = 0.0;
  currnode.branchingdecision.isRow = false;
  currnode.branching_point = currnode.compl_sibling_branching_point;
  currnode.compl_sibling_col = -1;
  currnode.compl_sibling_branching_point = 0.0;
  return true;
}
