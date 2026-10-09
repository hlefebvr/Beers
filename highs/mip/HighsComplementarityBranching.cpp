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

// ===========================================================================
// Registry.
// ===========================================================================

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
    return r;
  }();
  return *reg;
}

}  // namespace

bool ComplementarityBranchingPolicyRegistry::registerPolicy(
    const std::string& name, const std::string& description, Factory factory,
    bool seeds_pseudocost_from_probe) {
  if (name.empty() || !factory) return false;
  Registry& reg = registry();
  std::lock_guard<std::mutex> lock(reg.mutex);
  if (reg.entries.count(name)) return false;
  RegistryEntry entry;
  entry.description = description;
  entry.factory = std::move(factory);
  entry.seeds_pseudocost_from_probe = seeds_pseudocost_from_probe;
  reg.entries[name] = std::move(entry);
  return true;
}

bool ComplementarityBranchingPolicyRegistry::contains(const std::string& name) {
  Registry& reg = registry();
  std::lock_guard<std::mutex> lock(reg.mutex);
  return reg.entries.count(name) != 0;
}

std::unique_ptr<ComplementarityBranchingPolicy>
ComplementarityBranchingPolicyRegistry::create(const std::string& name) {
  Factory factory;
  {
    Registry& reg = registry();
    std::lock_guard<std::mutex> lock(reg.mutex);
    auto it = reg.entries.find(name);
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
  auto it = reg.entries.find(name);
  return it == reg.entries.end() ? std::string() : it->second.description;
}

bool ComplementarityBranchingPolicyRegistry::seedsPseudocostFromProbe(
    const std::string& name) {
  Registry& reg = registry();
  std::lock_guard<std::mutex> lock(reg.mutex);
  auto it = reg.entries.find(name);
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
    if (ComplementarityBranchingPolicyRegistry::contains(name)) return name;
    if (unknown) *unknown = true;
  }
  return complementarityBranchingRuleName(
      options.mip_complementarity_branching_rule);
}

bool complementarityBranchingSeedsPseudocost(const HighsOptions& options) {
  return ComplementarityBranchingPolicyRegistry::seedsPseudocostFromProbe(
      complementarityBranchingPolicyName(options));
}
