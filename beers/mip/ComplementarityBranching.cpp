/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/ComplementarityBranching.cpp
 * @brief Complementarity pair branching: the engine side
 * (HighsSearch::complementarityBranch, HighsSearch::openComplementaritySibling)
 * and the policy side (built-in rules, stages, registry).  Overview and the
 * how-to for new policies: ComplementarityBranching.h.
 */
#include "beers/mip/ComplementarityBranching.h"

#include <algorithm>
#include <cassert>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>

#include "beers/util/env_flag.hpp"
#include "beers/util/log_layout.hpp"
#include "io/HighsIO.h"
#include "lp_data/HighsOptions.h"
#include "mip/HighsDomain.h"
#include "beers/mip/LambdaCleanup.h"
#include "beers/node/default_node_relaxation.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsSearch.h"

namespace beers {
namespace mip {

// ====================================================================
// Policy side: scorers, stages, built-in rules.
// ====================================================================
double complBranchScoreProduct(const ComplBranchContext&,
                               const ComplBranchCandidate& c) {
  return std::fabs(c.value.primal) * std::fabs(c.value.dual);
}

// Rule 3 (maxminviolation): score each pair by min(|s|,|lambda|) and (via
// the argmax selection) branch on the pair with the largest such value --
// the most two-sided-infeasible pair. Unlike the product, a large-magnitude
// side cannot inflate the score of a pair that is nearly satisfied on its
// other side (scale-robust).
double complBranchScoreMinViolation(const ComplBranchContext&,
                                    const ComplBranchCandidate& c) {
  return c.value.violation;
}

// Rules 1 and 2 both branch by pseudocost; rule 2 additionally seeds the
// pseudocosts from LP-backed probing at the root (done in
// complementarityRootProbe, see complementarityBranchingSeedsPseudocost), so
// the estimates are warm from node 1 and then update dynamically like any
// pseudocost.  Row pairs, and every pair while the average pseudocost is
// still zero, are scored by the product.
double complBranchScorePseudocost(const ComplBranchContext& ctx,
                                  const ComplBranchCandidate& c) {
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

HighsInt complBranchArgmax(const ComplBranchContext& ctx,
                           ComplBranchScorer scorer, double* best_score) {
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

HighsInt complBranchCleanupRerank(const ComplBranchContext& ctx,
                                  HighsInt current, bool* changed) {
  if (changed) *changed = false;
  if (ctx.cleaned_dual == nullptr || ctx.candidates.empty()) return current;
  const std::vector<double>& lc_dual = *ctx.cleaned_dual;
  // Ranking over the raw survivors: no filter, score |raw primal| times the
  // CLEANED dual.  This product rule beat the veto rule (filter on the
  // cleaned dual, score with the raw one) on every metric of the
  // 434-instance sweep with no flips, and a "guarded" mix of the two is a
  // measured dead end (docs/lambda_cleanup.md).  If the cleanup zeroed every
  // candidate's dual, the modified products are all ~0 and the raw pick
  // stands.
  //
  // The candidate SET stays raw -- search progress semantics untouched --
  // only the ranking reads cleaned duals.
  double lc_best_score = -kHighsInf;
  HighsInt lc_best = -1;
  double lc_max_dual = 0.0;
  for (size_t k = 0; k < ctx.candidates.size(); ++k) {
    const ComplBranchCandidate& c = ctx.candidates[k];
    const double cd = std::fabs(lc_dual[c.pair_index]);
    lc_max_dual = std::max(lc_max_dual, cd);
    const double cscore = std::fabs(c.value.primal) * cd;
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

void complBranchPromote(const ComplBranchContext& ctx,
                        ComplBranchSelection& sel) {
  // LEVERAGE-PROMOTED PICK.  The candidate list only holds pairs the node LP
  // VIOLATES.  A complementarity pair is a valid dichotomy either way (one
  // child pins the primal member at its reference bound, the other zeroes
  // the dual; together they cover every complementarity-feasible point), and
  // the highest-value dichotomy on a KKT model is routinely one the LP
  // satisfies: the dual sits at 0 in the LP, so the pair scores zero
  // violation, yet fixing its UPPER bound to 0 is what unlocks the
  // stationarity FBBT cascade that pins thousands of primal members at once.
  // complementarityRootProbe measured each pair's TWO-SIDED value min(zA, zB)
  // and published the winners in compl_probe_.leverage_pairs (best first,
  // capped, gated on a large fraction of the root gap).  Branch on the first
  // one still open here (the engine already dropped the closed ones).
  // Priority only; never correctness.
  // (mushroom-best_50_50: 2231 -> 5 nodes.  docs: compl_probe.md)
  //
  // CONTRACT: only ever REORDER a branching decision already made.  With no
  // selection the node is not a branching node at all -- it falls through
  // to the all-fixed prune in branch() -- and turning that into a branch
  // would spend nodes re-deriving the same prune.
  if (sel.empty() || ctx.promoted.empty()) return;
  sel.source = ComplBranchSelection::Source::kPromoted;
  sel.index = 0;
}

ComplBranchSelection ComplBranchingScoredPolicy::select(
    const ComplBranchContext& ctx) {
  ComplBranchSelection sel;
  HighsInt pick = complBranchArgmax(ctx, scorer_, &sel.score);
  if (cleanup_rerank_)
    pick = complBranchCleanupRerank(ctx, pick, &sel.cleanup_changed_pick);
  if (pick >= 0) {
    sel.source = ComplBranchSelection::Source::kViolated;
    sel.index = pick;
  }
  if (promote_) complBranchPromote(ctx, sel);
  return sel;
}

// ====================================================================
// Registry.
// ====================================================================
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
// HighsOptions.cpp), so bilevel_complementarity_branching_policy always arrives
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
    const char* name, ComplBranchScorer scorer, bool cleanup_rerank) {
  return [name, scorer, cleanup_rerank] {
    return std::unique_ptr<ComplementarityBranchingPolicy>(
        new ComplBranchingScoredPolicy(name, scorer, cleanup_rerank,
                                            /*promote=*/true));
  };
}

// Function-local static: built-ins exist before any static registrar in
// another translation unit can run, whatever the initialisation order.
Registry& registry() {
  static Registry* reg = [] {
    Registry* r = new Registry();
    // The four built-in rules.  The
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

std::string complementarityBranchingPolicyName(const HighsOptions& options,
                                               bool* unknown) {
  if (unknown) *unknown = false;
  const std::string& name = options.bilevel_complementarity_branching_policy;
  if (!name.empty()) {
    if (ComplementarityBranchingPolicyRegistry::contains(name))
      return registryKey(name);
    if (unknown) *unknown = true;
  }
  return "max-product";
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
                 "Unknown bilevel_complementarity_branching_policy \"%s\"; "
                 "using \"%s\"\n",
                 options.bilevel_complementarity_branching_policy.c_str(),
                 name.c_str());
  bool unknown_point = false;
  const std::string point =
      complementarityBranchingPointName(options, &unknown_point);
  if (unknown_point)
    highsLogUser(options.log_options, HighsLogType::kWarning,
                 "Unknown bilevel_complementarity_branching_point \"%s\"; using "
                 "\"%s\"\n",
                 options.bilevel_complementarity_branching_point.c_str(),
                 point.c_str());
  return name;
}

// ====================================================================
// Engine side (HighsSearch members; see ComplementarityBranching.h).
// ====================================================================
namespace {

// Policy instance for a search: the configured one, or max-product when
// the configured name is unknown (reported once per solve by
// complementarityBranchingCheckOptions) or its factory returns nullptr.
std::unique_ptr<ComplementarityBranchingPolicy> createConfiguredPolicy(
    const HighsOptions& options) {
  const std::string name = complementarityBranchingPolicyName(options);
  std::unique_ptr<ComplementarityBranchingPolicy> policy =
      ComplementarityBranchingPolicyRegistry::create(name);
  if (!policy) {
    const char* fallback = "max-product";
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

ComplBranchCandidate makeCandidate(
    const HighsDomain& localdom, HighsInt pair_index,
    const HighsMipSolverData::ComplementarityPairValue& pv, bool pin_flipped) {
  ComplBranchCandidate c;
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

// Candidate construction for one pair (both candidate loops of
// complementarityBranch): appends pair i's candidate to `out` when it fails
// the leaf test and its children strictly tighten the local domain.
void tryAddCandidate(const HighsDomain& localdom, HighsInt i,
                     HighsMipSolverData::ComplementarityPairValue pairval,
                     double feastol,
                     std::vector<ComplBranchCandidate>& out) {
  // A pair is a branching candidate only if it fails the same per-part
  // test the leaf check uses; the product is used only for scoring.
  if (!pairval.valid || pairval.violation <= feastol) return;
  // ... and only if its primal-tight child would actually tighten the
  // local domain.  CONTRACT: without this guard a non-tightening child
  // still lands on the domain stack (changeBound accepts it for reason
  // kBranching) and dive() reads it as progress -- an infinite no-op
  // dive.  Also covers the one case the clamp of the pair value does not:
  // a column pair whose primal side has a NEGATIVE lower bound.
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
    if (!primalChildTightens(localdom, pairval)) return;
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
      if (!flipped_tightens) return;
      pairval.col_boundtype = pairval.col_boundtype == HighsBoundType::kUpper
                                  ? HighsBoundType::kLower
                                  : HighsBoundType::kUpper;
      pin_flipped = true;
    }
  }
  out.push_back(makeCandidate(localdom, i, pairval, pin_flipped));
}

// ---- Branching-point strategies (ComplementarityBranching.h) ---------
// Face canonicalisation: the minimiser of a hashed generic dual-side
// objective over the node LP's optimal face, used for branching only.
// Face objective constants (measured as one setting; no knob):
// generic column weight and the dual tolerance that identifies the face.
constexpr double kFaceCanonEps = 1e-3;
constexpr double kFaceCanonDualTol = 1e-7;
// Deterministic weight in [1, 2) from an index and a purpose.
double faceCanonHash(uint64_t a, uint64_t b) {
  uint64_t h = a * 0x9E3779B97F4A7C15ull ^ (b + 0x632BE59BD9B4E019ull);
  h ^= h >> 31;
  h *= 0xBF58476D1CE4E5B9ull;
  h ^= h >> 29;
  return 1.0 + (double)(h >> 11) * (1.0 / 9007199254740992.0);
}
// Generic dual-side pair-gap objective: sum over pairs of w_l * dual, plus
// an eps-generic term on every column pushing it towards its finite bound,
// minimised over the node LP's optimal face.  The generic weights make ties
// on the face unlikely; they do not guarantee a unique minimiser (face
// identification from approximate duals and the LP tolerances decide the
// rest; docs: branching_policies.md).
struct FaceCostCache {
  const void* mipdata = nullptr;
  HighsInt restarts = -1, ncol = -1;
  size_t pairs = 0, row_pairs = 0, ar = 0;
  std::vector<double> cost;
  bool matches(const HighsMipSolver& ms, HighsInt n) const {
    const HighsMipSolverData& d = *ms.mipdata_;
    return mipdata == &d && restarts == d.numRestarts && ncol == n &&
           pairs == ms.model_->bilevel_.pairs.size() &&
           row_pairs == ms.model_->bilevel_.row_pairs.size() &&
           ar == d.ARindex_.size() && cost.size() == (size_t)n;
  }
  void key(const HighsMipSolver& ms, HighsInt n) {
    const HighsMipSolverData& d = *ms.mipdata_;
    mipdata = &d;
    restarts = d.numRestarts;
    ncol = n;
    pairs = ms.model_->bilevel_.pairs.size();
    row_pairs = ms.model_->bilevel_.row_pairs.size();
    ar = d.ARindex_.size();
  }
};
bool faceCanonPoint(const HighsMipSolver& mipsolver, ComplBranchPointLp& lp,
                    HighsInt ncol, std::vector<double>& out,
                    FaceCostCache& cache) {
  const HighsMipSolverData& mipdata = *mipsolver.mipdata_;
  if (cache.matches(mipsolver, ncol))
    return lp.faceOptimum(cache.cost, kFaceCanonDualTol, out);
  const auto& glb = mipsolver.model_->col_lower_;
  const auto& gub = mipsolver.model_->col_upper_;
  auto dir = [&](HighsInt j) {
    if (j >= (HighsInt)glb.size() || glb[j] > -kHighsInf) return 1.0;
    if (gub[j] < kHighsInf) return -1.0;
    return 0.0;
  };
  std::vector<double> cost(ncol, 0.0);
  for (HighsInt j = 0; j < ncol; ++j)
    cost[j] = kFaceCanonEps * dir(j) * faceCanonHash(j, 0);
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver.model_->bilevel_.row_pairs;
  for (size_t k = 0; k < pairs.size(); ++k) {
    const auto& p = pairs[k];
    if (p.first < 0 || p.second < 0 || p.first >= ncol || p.second >= ncol)
      continue;
    cost[p.second] += dir(p.second) * faceCanonHash(k, 2);
  }
  for (size_t k = 0; k < row_pairs.size(); ++k) {
    const auto& p = row_pairs[k];
    const HighsInt r = p.first;
    if (r < 0 || p.second < 0 || p.second >= ncol ||
        r + 1 >= (HighsInt)mipdata.ARstart_.size())
      continue;
    cost[p.second] += dir(p.second) * faceCanonHash(k, 4);
  }
  cache.key(mipsolver, ncol);
  cache.cost = std::move(cost);
  return lp.faceOptimum(cache.cost, kFaceCanonDualTol, out);
}

HighsInt countViolatedPairs(const HighsMipSolverData& mipdata,
                            const std::vector<double>& x,
                            const HighsDomain& localdom) {
  HighsInt n = 0;
  for (HighsInt i = 0; i < mipdata.numComplementarityPairs(); ++i) {
    const auto pv = mipdata.complementarityPairValue(i, x, &localdom);
    n += pv.valid && pv.violation > mipdata.feastol;
  }
  return n;
}

// "node": the node LP point, no auxiliary LP.
class NodePointStrategy : public ComplementarityBranchingPointStrategy {
 public:
  const char* name() const override { return "node"; }
  ComplBranchPoint prepare(const ComplBranchPointContext&) override {
    return ComplBranchPoint();
  }
};

// "face" and "auto".
//
// "face": the face-canonical point at every pair-branching node with an
// Optimal node LP outside heuristic dives, dual-side objective, cleanup
// skipped while the point is used (what "auto" does once it is on).
//
// "auto": decided once per solve at the first tree branching (the selector
// below); on: as "face"; off: as "node".  The decision is taken under the
// solve state's mutex by the first search that reaches an eligible
// branching node: at -j 1 and in the parallel tree's serial pre-phase that
// node is fixed; when worker searches race for it, which node decides
// depends on timing, as does the async tree itself.
class FaceCanonicalStrategy : public ComplementarityBranchingPointStrategy {
 public:
  explicit FaceCanonicalStrategy(bool auto_select)
      : auto_select_(auto_select) {}
  const char* name() const override { return auto_select_ ? "auto" : "face"; }
  ComplBranchPoint prepare(const ComplBranchPointContext& ctx) override;

 private:
  // Called with ctx.solve_state.mutex held.
  void decide(const ComplBranchPointContext& ctx);
  bool auto_select_;
  std::vector<double> point_;
  FaceCostCache cost_cache_;
  bool decided_point_ = false;
};

// The "auto" selector (measured as one rule; no knobs): on when the model
// has inequality lower-level rows (row pairs), no free columns (no
// equality-row duals), at least kAutoMinCoupledRows coupled follower rows,
// a finite bound on both sides of every pair's dual column in the node's
// domain, an incumbent at the first tree branching, and at least kAutoMinCandidates violated
// pairs at that node's canonical point; off otherwise.  "An incumbent" is
// read as a finite upper limit, which an objective cutoff set by the user
// also gives.  The decision is taken once: an incumbent found later does
// not turn the face rule on.
//
// Every input is independent of which optimal vertex the node LP returned:
// the gates read the model and the bounds that presolve and propagation
// derived for it, and the canonical point is the minimiser of a
// fixed objective over the optimal face, which is the same for every
// optimal vertex up to the LP tolerances (it is identified from the
// vertex's duals, and any optimal dual identifies the whole optimal face;
// branching_policies.md, section 7).  The vertex's own violated
// pairs are logged only.  A test that compares them with the canonical
// point's decides by the LP solver's pivot path: on multidimensional
// knapsack interdiction the vertex count moves by up to 45 % between
// optimal vertices while the canonical count stays put, and the tree with
// the face rule on does not follow their ratio.
//
// The incumbent condition: while the face point is used the lambda-cleanup
// is skipped, and with it the overlay incumbent of a node whose cleaned
// duals resolve every pair.  On models whose incumbents come from that
// overlay (integer leader, continuous follower, relaxation mip-lp: the
// bmilplib and xuLarge families, without an incumbent at the first
// branching in every measured run) the face rule then finds no incumbent
// at all.
constexpr HighsInt kAutoMinCandidates = 30;
// Coupled follower rows: lower-level inequality rows (row pairs) with at
// least 3 nonzeros, i.e. not a single-item linking row.  With one such row
// (knapsack interdiction: one follower knapsack) the face rule loses.
constexpr HighsInt kAutoMinCoupledRows = 2;
// Bounded duals: the face objective minimises a generic dual mass over the
// optimal face.  Where a pair dual has no finite bound (the general bilevel
// models derived from MIPLIB), the optimal face reaches along dual directions
// the LP leaves undetermined, the minimiser sets those duals to zero and
// resolves pairs instead of exposing them, and the face rule then ranks a
// nearly complementary point without the lambda-cleanup and loses.  Where
// every pair dual is boxed (multidimensional knapsack interdiction: the
// derived dual bounds box the link duals, propagation through stationarity
// the knapsack-row duals) the canonical point violates about as many pairs
// as a vertex does and the face rule wins.  The bounds are read from the
// node's domain, which belongs to the calling search (the global domain may
// change under concurrent searches).
HighsInt countUnboundedPairDuals(const HighsMipSolver& mipsolver,
                                 const HighsDomain& dom) {
  const auto& lb = dom.col_lower_;
  const auto& ub = dom.col_upper_;
  const HighsInt ncol = (HighsInt)lb.size();
  HighsInt n = 0;
  auto count = [&](HighsInt c) {
    if (c >= 0 && c < ncol) n += lb[c] == -kHighsInf || ub[c] == kHighsInf;
  };
  for (const auto& p : mipsolver.model_->bilevel_.pairs) count(p.second);
  for (const auto& p : mipsolver.model_->bilevel_.row_pairs) count(p.second);
  return n;
}
void FaceCanonicalStrategy::decide(const ComplBranchPointContext& ctx) {
  const HighsMipSolver& mipsolver = ctx.mipsolver;
  const HighsMipSolverData& mipdata = *mipsolver.mipdata_;
  ComplBranchPointSolveState& ss = ctx.solve_state;
  const auto& glb = mipsolver.model_->col_lower_;
  const auto& gub = mipsolver.model_->col_upper_;
  HighsInt nfree = 0;
  for (size_t j = 0; j < glb.size(); ++j)
    nfree += glb[j] == -kHighsInf && gub[j] == kHighsInf;
  const HighsInt nviol = countViolatedPairs(mipdata, ctx.node_point, ctx.localdom);
  bool on = !mipsolver.model_->bilevel_.row_pairs.empty() && nfree == 0;
  HighsInt ndense = 0;
  for (const auto& rp : mipsolver.model_->bilevel_.row_pairs) {
    const HighsInt r = rp.first;
    if (r >= 0 && r + 1 < (HighsInt)mipdata.ARstart_.size() &&
        mipdata.ARstart_[r + 1] - mipdata.ARstart_[r] >= 3)
      ++ndense;
  }
  if (ndense < kAutoMinCoupledRows) on = false;
  const HighsInt nunbounded = countUnboundedPairDuals(mipsolver, ctx.localdom);
  if (nunbounded > 0) on = false;
  const bool incumbent = ctx.upper_limit < kHighsInf;
  if (!incumbent) on = false;
  HighsInt nviol_face = -1;
  decided_point_ = false;
  if (on) {
    if (faceCanonPoint(mipsolver, *ctx.lp, (HighsInt)ctx.node_point.size(),
                       point_, cost_cache_)) {
      nviol_face = countViolatedPairs(mipdata, point_, ctx.localdom);
      decided_point_ = true;
    }
    if (nviol_face < kAutoMinCandidates) on = false;
  }
  ss.decision = on ? 1 : 0;
  if (mipsolver.orig_model_->bilevel_.from_bilevel_driver() &&
      !beers::util::beers_verbose()) {
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "%s", beers::util::log_row("Branching point",
                     on ? "face solution (automatic)" : "node solution (automatic)").c_str());
    return;
  }
  highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
               "Face-canonical branching (auto): %s (row pairs %d, free "
               "columns %d, coupled follower rows %d, unbounded pair duals "
               "%d, incumbent %s, violated pairs at first branching %d, at "
               "its canonical point %d)\n",
               on ? "on" : "off",
               (int)mipsolver.model_->bilevel_.row_pairs.size(), (int)nfree,
               (int)ndense, (int)nunbounded, incumbent ? "yes" : "no",
               (int)nviol, (int)nviol_face);
}

ComplBranchPoint FaceCanonicalStrategy::prepare(
    const ComplBranchPointContext& ctx) {
  ComplBranchPoint bp;
  if (ctx.lp == nullptr) return bp;
  const HighsMipSolver& mipsolver = ctx.mipsolver;
  const HighsMipSolverData& mipdata = *mipsolver.mipdata_;
  ComplBranchPointSolveState& ss = ctx.solve_state;
  const bool lp_optimal = ctx.lp->optimal();
  bool decided_here = false;
  if (auto_select_) {
    int decision;
    {
      std::lock_guard<std::mutex> lock(ss.mutex);
      if (ss.decision < 0 && !ctx.in_heuristic && lp_optimal) {
        decide(ctx);
        decided_here = decided_point_;
      }
      decision = ss.decision;
    }
    if (decision <= 0) return bp;
  }
  if (ctx.in_heuristic || !lp_optimal) return bp;
  if (!decided_here &&
      !faceCanonPoint(mipsolver, *ctx.lp, (HighsInt)ctx.node_point.size(),
                      point_, cost_cache_))
    return bp;
  // Early exit: only "is any pair violated" decides.  This repeats part of
  // the engine's candidate scan, one extra O(pairs) pass per node.
  bool any_violated = false;
  for (HighsInt i = 0; i < mipdata.numComplementarityPairs(); ++i) {
    const auto pv = mipdata.complementarityPairValue(i, point_, &ctx.localdom);
    if (pv.valid && pv.violation > mipdata.feastol) {
      any_violated = true;
      break;
    }
  }
  bp.point = &point_;
  bp.cleanup = ComplBranchPoint::Cleanup::kSkip;
  bp.resolves_all = !any_violated;
  return bp;
}

std::unique_ptr<ComplementarityBranchingPointStrategy> makeFaceStrategy() {
  return std::unique_ptr<ComplementarityBranchingPointStrategy>(
      new FaceCanonicalStrategy(false));
}

}  // namespace

// ===========================================================================
// Branching-point strategy registry.
// ===========================================================================

namespace {

struct PointRegistryEntry {
  std::string description;
  ComplementarityBranchingPointRegistry::Factory factory;
};

struct PointRegistry {
  std::mutex mutex;
  std::map<std::string, PointRegistryEntry> entries;
};

PointRegistry& pointRegistry() {
  static PointRegistry* reg = [] {
    PointRegistry* r = new PointRegistry();
    r->entries["node"] = {"the node LP point (no auxiliary LP)", [] {
      return std::unique_ptr<ComplementarityBranchingPointStrategy>(
          new NodePointStrategy());
    }};
    r->entries["face"] = {
        "the face-canonical point of the node LP's optimal face at every "
        "pair-branching node (lambda-cleanup skipped while it is used)",
        makeFaceStrategy};
    r->entries["auto"] = {
        "decides once per solve between node and face (the selector rules "
        "in branching_policies.md)",
        [] {
          return std::unique_ptr<ComplementarityBranchingPointStrategy>(
              new FaceCanonicalStrategy(true));
        }};
    return r;
  }();
  return *reg;
}

}  // namespace

bool ComplementarityBranchingPointRegistry::registerStrategy(
    const std::string& name, const std::string& description, Factory factory) {
  const std::string key = registryKey(name);
  if (key.empty() || !factory) return false;
  PointRegistry& reg = pointRegistry();
  std::lock_guard<std::mutex> lock(reg.mutex);
  if (reg.entries.count(key)) return false;
  PointRegistryEntry entry;
  entry.description = description;
  entry.factory = std::move(factory);
  reg.entries[key] = std::move(entry);
  return true;
}

bool ComplementarityBranchingPointRegistry::contains(const std::string& name) {
  PointRegistry& reg = pointRegistry();
  std::lock_guard<std::mutex> lock(reg.mutex);
  return reg.entries.count(registryKey(name)) != 0;
}

std::unique_ptr<ComplementarityBranchingPointStrategy>
ComplementarityBranchingPointRegistry::create(const std::string& name) {
  Factory factory;
  {
    PointRegistry& reg = pointRegistry();
    std::lock_guard<std::mutex> lock(reg.mutex);
    auto it = reg.entries.find(registryKey(name));
    if (it == reg.entries.end()) return nullptr;
    factory = it->second.factory;
  }
  return factory();
}

std::vector<std::string> ComplementarityBranchingPointRegistry::names() {
  PointRegistry& reg = pointRegistry();
  std::lock_guard<std::mutex> lock(reg.mutex);
  std::vector<std::string> out;
  for (const auto& e : reg.entries) out.push_back(e.first);
  return out;
}

std::string ComplementarityBranchingPointRegistry::description(
    const std::string& name) {
  PointRegistry& reg = pointRegistry();
  std::lock_guard<std::mutex> lock(reg.mutex);
  auto it = reg.entries.find(registryKey(name));
  return it == reg.entries.end() ? std::string() : it->second.description;
}

std::string complementarityBranchingPointName(const HighsOptions& options,
                                              bool* unknown) {
  if (unknown) *unknown = false;
  const std::string& name = options.bilevel_complementarity_branching_point;
  if (!name.empty()) {
    if (ComplementarityBranchingPointRegistry::contains(name))
      return registryKey(name);
    if (unknown) *unknown = true;
  }
  return "auto";
}

namespace {

std::unique_ptr<ComplementarityBranchingPointStrategy> createConfiguredStrategy(
    const HighsOptions& options) {
  const std::string name = complementarityBranchingPointName(options);
  std::unique_ptr<ComplementarityBranchingPointStrategy> strategy =
      ComplementarityBranchingPointRegistry::create(name);
  if (!strategy) {
    static std::once_flag warned;
    std::call_once(warned, [&] {
      highsLogUser(options.log_options, HighsLogType::kWarning,
                   "Complementarity branching point strategy \"%s\": factory "
                   "returned no strategy; using \"node\"\n",
                   name.c_str());
    });
    strategy = ComplementarityBranchingPointRegistry::create("node");
  }
  assert(strategy);
  return strategy;
}

// The engine's LP service for the strategy: the node relaxation's joint LP.
// The face-LP statistics go to `stats` (the node's tally, below).
class JointLpPointService : public ComplBranchPointLp {
 public:
  JointLpPointService(HighsLpRelaxation& lp, HighsInt depth,
                      HighsLpRelaxation::FaceCanonStats& stats)
      : lp_(lp), depth_(depth), stats_(stats) {}
  bool optimal() const override {
    return lp_.getStatus() == HighsLpRelaxation::Status::kOptimal;
  }
  double effort() const override { return lp_.effort(); }
  bool faceOptimum(const std::vector<double>& cost, double dual_tolerance,
                   std::vector<double>& out) override {
    return lp_.faceCanonicalPoint(cost, dual_tolerance, out, stats_, depth_);
  }

 private:
  HighsLpRelaxation& lp_;
  HighsInt depth_;
  HighsLpRelaxation::FaceCanonStats& stats_;
};

// One node's branching-point statistics, added to the solve's
// (HighsMipSolverData::compl_branch_point_stats_) once, under its mutex,
// when the node leaves complementarityBranch; outcome() also forwards each
// outcome to the strategy.
class BranchPointTally {
 public:
  BranchPointTally(ComplBranchPointStats& sink,
                   ComplementarityBranchingPointStrategy& strategy)
      : sink_(sink), strategy_(strategy) {}
  ~BranchPointTally() {
    if (lp.calls == 0 && used_ + fallback_ + incumbents_ + prunes_ +
                                 resolved_ ==
                             0)
      return;
    std::lock_guard<std::mutex> lock(sink_.mutex);
    sink_.lp.add(lp);
    sink_.used += used_;
    sink_.fallback += fallback_;
    sink_.incumbents += incumbents_;
    sink_.prunes += prunes_;
    sink_.resolved += resolved_;
  }
  void outcome(ComplBranchPointOutcome o) {
    switch (o) {
      case ComplBranchPointOutcome::kUsed: ++used_; break;
      case ComplBranchPointOutcome::kFallback: ++fallback_; break;
      case ComplBranchPointOutcome::kIncumbent: ++incumbents_; break;
      case ComplBranchPointOutcome::kPruned: ++prunes_; break;
    }
    strategy_.outcome(o);
  }
  void resolved() { ++resolved_; }
  HighsLpRelaxation::FaceCanonStats lp;

 private:
  ComplBranchPointStats& sink_;
  ComplementarityBranchingPointStrategy& strategy_;
  long long used_ = 0, fallback_ = 0, incumbents_ = 0, prunes_ = 0,
            resolved_ = 0;
};

// An engine-usable strategy point: one finite value per column.
bool usableBranchPoint(const std::vector<double>* point, size_t ncol) {
  if (point == nullptr || point->size() != ncol) return false;
  for (double v : *point)
    if (!std::isfinite(v)) return false;
  return true;
}

}  // namespace

namespace {

// Rejected-leaf branching (issue #36).  Both children must strictly
// tighten, as for the violated loop: the dual-zero child and the
// primal-tight child (no side flip here -- a pair whose pin side is already
// at the reference is not branchable).
bool rejectedPairBranchable(
    const HighsDomain& localdom,
    const HighsMipSolverData::ComplementarityPairValue& pv) {
  if (!pv.valid || pv.dual_col < 0) return false;
  if (!(localdom.col_upper_[pv.dual_col] > 0.0)) return false;
  return primalChildTightens(localdom, pv);
}

// The clean-up worker of the default relaxation (its trace fields), or
// nullptr for any other relaxation.
LambdaCleanupWorker* defaultCleanupWorker(beers::NodeRelaxation& r) {
  auto* d = dynamic_cast<beers::DefaultNodeRelaxation*>(&r);
  return d ? &d->cleanupWorker() : nullptr;
}

}  // namespace

}  // namespace mip
}  // namespace beers

using namespace beers::mip;

void HighsSearch::filterBranchableRejectedPairs(
    const std::vector<double>& sol) {
  const HighsMipSolverData& mipdata = *mipsolver.mipdata_;
  const HighsInt numpairs = mipdata.numComplementarityPairs();
  size_t keep = 0;
  for (HighsInt i : rejectedLeafPairs_) {
    if (i < 0 || i >= numpairs) continue;
    if (rejectedPairBranchable(
            localdom, mipdata.complementarityPairValue(i, sol, &localdom)))
      rejectedLeafPairs_[keep++] = i;
  }
  rejectedLeafPairs_.resize(keep);
}

bool HighsSearch::complementarityBranch(NodeData& currnode, double childLb,
                                        NodeResult& result) {
  if (mipsolver.model_->bilevel_.pairs.empty() &&
      mipsolver.model_->bilevel_.row_pairs.empty())
    return false;
  const beers::NodeSolveOutcome& outcome = relaxation_->lastOutcome();
  if (outcome.point == nullptr) return false;
  const auto& rawsol = *outcome.point;
  if (rawsol.empty()) return false;
  HighsMipSolverData& mipdata = *mipsolver.mipdata_;

  if (!complBranching_)
    complBranching_ = std::make_shared<ComplBranchingState>();
  ComplBranchingState& state = *complBranching_;

  // ---- Branching-point strategy (ComplementarityBranching.h) --------
  // The strategy proposes the point the candidates are built from: the node
  // LP point (strategy "node", or nothing proposed) or another point of the
  // node LP's optimal face ("face", "auto": the minimiser of a generic
  // pair-gap objective over the face, a function of the face rather than of
  // the vertex the LP engine returned).  The engine owns everything else: a
  // point that resolves every pair is a gap-zero incumbent candidate at the
  // node bound (addIncumbent re-certifies it in the original space) and may
  // prune the node by bound; otherwise the node point is used.
  if (!state.point_strategy)
    state.point_strategy = createConfiguredStrategy(*mipsolver.options_mip_);
  BranchPointTally point_tally(mipdata.compl_branch_point_stats_,
                               *state.point_strategy);
  ComplBranchPoint bpoint;
  {
    // Without a joint LP the strategy has no LP service and proposes the
    // node point.
    HighsLpRelaxation* joint = relaxation_->jointLp();
    std::unique_ptr<JointLpPointService> point_lp;
    if (joint)
      point_lp.reset(
          new JointLpPointService(*joint, getCurrentDepth(), point_tally.lp));
    const ComplBranchPointContext pctx{
        mipsolver,   rawsol,         localdom, (HighsInt)getCurrentDepth(),
        inheuristic, point_lp.get(), mipdata.compl_branch_point_,
        getUpperLimit()};
    bpoint = state.point_strategy->prepare(pctx);
  }
  const std::vector<double>* solp = &rawsol;
  if (usableBranchPoint(bpoint.point, rawsol.size())) {
    const std::vector<double>& facesol = *bpoint.point;
    if (bpoint.resolves_all) {
      point_tally.resolved();
      if (outcome.fractional && outcome.fractional->empty() &&
          mipdata.complementarityFeasible(facesol)) {
        double cutoffbnd = getCutoffBound();
        if (addIncumbent(facesol, outcome.objective,
                         kSolutionSourceBilevelLambdaOverlay))
          point_tally.outcome(
              ComplBranchPointOutcome::kIncumbent);
        if (getUpperLimit() < cutoffbnd) relaxation_->setCutoff(getUpperLimit());
        if (outcome.bound_valid && outcome.bound >= getUpperLimit()) {
          point_tally.outcome(ComplBranchPointOutcome::kPruned);
          addBoundExceedingConflict();
          mipdata.debugSolution.nodePruned(localdom);
          treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
          currnode.opensubtrees = 0;
          result = NodeResult::kBoundExceeding;
          return true;
        }
      }
      // Not prunable: branch on the node point.
    } else {
      solp = &facesol;
    }
  }
  // The cleanup behaviour the strategy chose for its point; the node point
  // always gets the ordinary cleanup.
  const ComplBranchPoint::Cleanup point_cleanup =
      solp != &rawsol ? bpoint.cleanup : ComplBranchPoint::Cleanup::kRun;
  const auto& sol = *solp;

  // ---- Engine pre-selection step: lambda-cleanup ------------------------
  // λ-cleanup (bilevel_dual_cleanup): the node LP's dual-block values are
  // pivot luck (zero cost, pinned only by stationarity), so re-derive
  // canonical duals as the min-complementarity-gap point of the small
  // auxiliary LP before scoring pairs.  Cleaned values feed ONLY the policy
  // (read-only, ComplBranchContext::cleaned_dual) and the incumbent
  // overlay here -- never the LP solution, pseudocosts, or the domain (see
  // LambdaCleanup.h).
  beers::BranchingDuals duals;
  if (point_cleanup != ComplBranchPoint::Cleanup::kSkip) {
    // The default relaxation's clean-up trace (the node's depth and LP
    // iterations of its evaluation) for the call it is about to make.
    if (LambdaCleanupWorker* trace = defaultCleanupWorker(*relaxation_)) {
      trace->trace_depth = (int)getCurrentDepth();
      trace->node_iters = nodeEvalIters0_ >= 0 && lp
                              ? lp->getNumLpIterations() - nodeEvalIters0_
                              : -1;
    }
    duals = relaxation_->branchingDuals(beers::BranchingDualRequest{localdom, sol});
    if (duals.verdict ==
        beers::BranchingDuals::Verdict::kPruneBoundExceeding) {
      // The relaxation's lambda system proves that no completion better than
      // the cutoff exists below this node -- which is precisely
      // kBoundExceeding, and why this must never be upgraded to an
      // infeasibility result or conflict.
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
  }
  bool lc_ok = duals.verdict == beers::BranchingDuals::Verdict::kRanked;
  // The candidate loop reads the pair values the relaxation computed at the
  // same point and domain instead of evaluating every pair again.
  const std::vector<HighsMipSolverData::ComplementarityPairValue>* lc_pv =
      duals.pair_values;
  const uint8_t* lc_cand = duals.candidate_flags;
  if (lc_ok && outcome.fractional && outcome.fractional->empty() &&
      beers::primalFeasible(outcome.status)) {
    // Gap-zero incumbent hunt: if the ranking duals resolve every pair, the
    // node solution overlaid with them is a feasible candidate.
    // addIncumbent independently re-certifies complementarity and
    // original-space feasibility, so a rejected overlay just falls through
    // to raw branching.
    std::vector<double> overlay(sol);
    LambdaCleanup& lc = mipdata.lambda_cleanup_;
    if (relaxation_->overlayBranchingDuals(overlay) &&
        mipdata.complementarityFeasible(overlay)) {
      lc_pv = nullptr;
      lc_cand = nullptr;
      ++lc.gapzero_nodes_;
      ++lc.incumbent_attempts_;
      double cutoffbnd = getCutoffBound();
      // Float columns all carry zero cost in the PRESOLVED model (a build
      // eligibility condition of the clean-up), so the overlay's objective
      // equals the node objective in that space.  Note this is NOT
      // necessarily its ORIGINAL-space objective: postsolve can reconstruct
      // eliminated columns, with their original cost, as functions of
      // surviving float columns.  Safe in the worsening direction (the
      // transformed value is re-read on acceptance); in the improving
      // direction a solobj < upper_bound gate can discard a genuinely
      // improving overlay.  Quality only, never unsound.
      if (addIncumbent(overlay, outcome.objective,
                       inheuristic ? heuristic_source
                                   : kSolutionSourceBilevelLambdaOverlay))
        ++lc.incumbents_;
      if (getUpperLimit() < cutoffbnd) relaxation_->setCutoff(getUpperLimit());
      if (outcome.bound_valid && outcome.bound >= getUpperLimit()) {
        addBoundExceedingConflict();
        mipdata.debugSolution.nodePruned(localdom);
        treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
        currnode.opensubtrees = 0;
        result = NodeResult::kBoundExceeding;
        return true;
      }
    }
  }

  if (!state.policy)
    state.policy = createConfiguredPolicy(*mipsolver.options_mip_);
  std::vector<ComplBranchCandidate>& candidates = state.candidates;
  std::vector<ComplBranchCandidate>& promoted = state.promoted;
  candidates.clear();
  promoted.clear();

  // ---- Candidate construction (violated pairs) --------------------------
  // Any pair that fails the leaf feasibility test (min(|s|,|lam|) >
  // feastol, see evaluateNode) MUST become a branching candidate, else
  // the node falls through to the all-columns-fixed pruning path in
  // branch() and a feasible subtree is lost.
  const double feastol = mipdata.feastol;
  const HighsInt numpairs = mipdata.numComplementarityPairs();
  // With the cleanup's pair values, its per-pair flags of the test below
  // skip the pairs that cannot become candidates without reading them.
  for (HighsInt i = 0; i < numpairs; ++i) {
    if (lc_cand && !lc_cand[i]) continue;
    // Clamped against the local domain: this is a branching decision, so
    // the question is what is still open in THIS node.  Without it a node
    // LP that is only scaled-optimal reports violations of pairs the node
    // has already resolved -- see the no-op guard in tryAddCandidate.
    tryAddCandidate(localdom, i,
                    lc_pv ? (*lc_pv)[i]
                          : mipdata.complementarityPairValue(i, sol, &localdom),
                    feastol, candidates);
  }

  // A canonical point whose violated pairs are all already resolved in this
  // node (no tightening child) must not turn a branching node into an
  // all-fixed prune: fall back to the raw vertex's candidates.
  if (candidates.empty() && solp != &rawsol) {
    point_tally.outcome(ComplBranchPointOutcome::kFallback);
    lc_ok = false;
    solp = &rawsol;
    for (HighsInt i = 0; i < numpairs; ++i)
      tryAddCandidate(localdom, i,
                      mipdata.complementarityPairValue(i, rawsol, &localdom),
                      feastol, candidates);
  }
  if (solp != &rawsol)
    point_tally.outcome(ComplBranchPointOutcome::kUsed);

  // ---- Rejected leaf: pairs violated in the original space --------------
  // evaluateNode kept this node open because its LP point passed the
  // presolved test but failed the original-space check (issue #36), and it
  // already filtered rejectedLeafPairs_ to branchable pairs
  // (filterBranchableRejectedPairs).  The presolved test finds no candidate
  // here, so branch on those pairs instead.
  if (candidates.empty() && !rejectedLeafPairs_.empty()) {
    for (HighsInt i : rejectedLeafPairs_) {
      if (i < 0 || i >= numpairs) continue;
      const auto pairval = mipdata.complementarityPairValue(i, rawsol, &localdom);
      if (!rejectedPairBranchable(localdom, pairval)) continue;
      candidates.push_back(makeCandidate(localdom, i, pairval, false));
      candidates.back().no_pseudocost = true;
    }
    if (!candidates.empty()) ++mipdata.counters_.rejected_leaves_branched_;
    rejectedLeafPairs_.clear();
  }

  // ---- Probe-promoted open pairs ----------------------------------------
  // Offered only when there is a violated candidate (a promotion reorders a
  // branching decision, it never creates one).  Both children must still
  // strictly tighten the local domain -- the same guard the violated loop
  // applies -- so a promoted pick can neither lose a feasible subtree nor
  // create a no-op dive.
  if (!candidates.empty()) {
    for (HighsInt pi : mipdata.compl_probe_.leverage_pairs) {
      if (pi < 0 || pi >= numpairs) continue;
      const auto pv = mipdata.complementarityPairValue(pi, *solp, &localdom);
      if (!pv.valid) continue;
      // Already resolved in this node: nothing left to branch on.
      if (pv.dual_col < 0 || localdom.col_upper_[pv.dual_col] <= feastol)
        continue;
      if (!primalChildTightens(localdom, pv)) continue;
      promoted.push_back(makeCandidate(localdom, pi, pv, false));
    }
  }

  // ---- Selection (policy) -----------------------------------------------
  ComplBranchSelection sel;
  if (!candidates.empty()) {
    ComplBranchContext ctx(candidates, promoted, feastol);
    ctx.cleaned_dual = lc_ok ? duals.per_pair : nullptr;
    ctx.pseudocost = &pseudocost;
    ctx.localdom = &localdom;
    ctx.depth = localdom.getBranchDepth();
    ctx.point = solp;
    ctx.strategy_point = solp != &rawsol;
    sel = state.policy->select(ctx);
    relaxation_->noteBranchingSelection(sel.cleanup_changed_pick);
    if (LambdaCleanupWorker* trace = defaultCleanupWorker(*relaxation_))
      LambdaCleanup::traceOutcome(*trace, sel.cleanup_changed_pick,
                                       (int64_t)candidates.size());
    const bool sel_ok =
        (sel.source == ComplBranchSelection::Source::kViolated &&
         sel.index >= 0 && sel.index < (HighsInt)candidates.size()) ||
        (sel.source == ComplBranchSelection::Source::kPromoted &&
         sel.index >= 0 && sel.index < (HighsInt)promoted.size());
    if (!sel_ok) {
      // SAFETY NET: violated pairs remain, so this node MUST branch -- the
      // all-fixed prune in branch() would discard a feasible subtree.  A
      // policy that abstains (or returns garbage) gets the max-product
      // pick; if even that scores nothing (NaN), the first candidate.
      double score = -kHighsInf;
      HighsInt k = complBranchArgmax(ctx, complBranchScoreProduct, &score);
      if (k < 0) k = 0;
      sel.source = ComplBranchSelection::Source::kViolated;
      sel.index = k;
      sel.score = score;
    }
  }

  const ComplBranchCandidate* pick =
      sel.empty() ? nullptr
      : sel.source == ComplBranchSelection::Source::kViolated
          ? &candidates[sel.index]
          : &promoted[sel.index];

  // DIAGNOSTIC ONLY (BEERS_BRANCH_TRACE): one line per complementarity
  // branching decision -- which dual column was picked and at what depth.
  {
    static const bool btrace = std::getenv("BEERS_BRANCH_TRACE") != nullptr;
    if (btrace)
      fprintf(
          stderr, "[btrace] depth=%d lam=%d s=%d row=%d score=%g\n",
          (int)localdom.getBranchDepth(), pick ? (int)pick->value.dual_col : -1,
          pick && !pick->value.is_row ? (int)pick->value.primal_col : -1,
          pick && pick->value.is_row ? (int)pick->value.row : -1, sel.score);
  }
  if (pick == nullptr) return false;
  applyPairBranching(currnode, *pick, childLb);
  return false;
}

void HighsSearch::applyPairBranching(NodeData& currnode,
                                     const ComplBranchCandidate& pick,
                                     double childLb) {
  // See ComplBranchCandidate::no_pseudocost: a branching point equal to
  // the bound value makes every pseudocost site skip the observation.
  const bool no_pc = pick.no_pseudocost;

  // ---- Execution ---------------------------------------------------------
  // Branching points come from the clamped values: they feed pseudocost
  // observations, which must describe the node the child was actually cut
  // from.
  const auto& pv = pick.value;
  if (pv.is_row) {
    // Row-active branch: the primal-tight child forces the inequality row
    // to equality.
    currnode.branchingdecision.column = pv.row;
    currnode.branchingdecision.boundtype = pv.row_boundtype;
    currnode.branchingdecision.boundval = pv.row_boundval;
    currnode.branchingdecision.isRow = true;
    currnode.branching_point = no_pc ? pv.row_boundval : pv.row_activity;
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
    currnode.branching_point = no_pc ? pv.col_boundval : pv.col_value;
  }
  currnode.compl_sibling_col = pv.dual_col;
  currnode.compl_sibling_branching_point = no_pc ? 0.0 : pv.dual;
  currnode.other_child_lb = childLb;
}

bool HighsSearch::branchOnOpenPair(NodeData& currnode, double childLb) {
  if (mipsolver.model_->bilevel_.pairs.empty() &&
      mipsolver.model_->bilevel_.row_pairs.empty())
    return false;
  const HighsMipSolverData& mipdata = *mipsolver.mipdata_;
  const HighsInt numpairs = mipdata.numComplementarityPairs();
  // Whether a pair is open depends on the local domain alone.  The pair
  // values are read at the origin clamped into the domain, so they are
  // finite whatever the node's iterate holds, and the pair is offered to the
  // candidate construction as violated: a pair is open when its dual column
  // can still be positive and a primal-tight child (the standard pin or the
  // flipped one) strictly tightens the domain.
  const std::vector<double> origin(size_t(mipsolver.numCol()), 0.0);
  std::vector<ComplBranchCandidate> open;
  for (HighsInt i = 0; i < numpairs; ++i) {
    auto pv = mipdata.complementarityPairValue(i, origin, &localdom);
    if (!pv.valid || pv.dual_col < 0 ||
        !(localdom.col_upper_[pv.dual_col] > 0.0))
      continue;
    pv.violation = kHighsInf;
    tryAddCandidate(localdom, i, pv, mipdata.feastol, open);
    if (open.empty()) continue;
    // No pseudocost observation: the branching point is the bound value.
    open.back().no_pseudocost = true;
    applyPairBranching(currnode, open.back(), childLb);
    return true;
  }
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
