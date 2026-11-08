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

// ====================================================================// Policy side: scorers, stages, built-in rules.
// ====================================================================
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

// ====================================================================// Registry.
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

// ====================================================================// Engine side (HighsSearch members; see HighsComplementarityBranching.h).
// ====================================================================
namespace {

// Policy instance for a search: the configured one, or the int rule's
// built-in when the configured name is unknown (reported once per solve by
// complementarityBranchingCheckOptions) or its factory returns nullptr.
std::unique_ptr<ComplementarityBranchingPolicy> createConfiguredPolicy(
    const HighsOptions& options) {
  const std::string name = complementarityBranchingPolicyName(options);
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


// ---- R20 face canonicalisation helpers (HBS_FACE_CANON) -----------------
struct FaceCanonCounters {
  HighsLpRelaxation::FaceCanonStats lp;
  long long viol_face = 0, resolved = 0, incumbents = 0, prunes = 0,
            fallback = 0, used = 0;
  ~FaceCanonCounters() {
    if (lp.calls == 0) return;
    std::fprintf(stdout,
                 "[face-canon] calls %lld ok %lld iters %lld fail_status %lld "
                 "fail_obj %lld seconds %.3f setup %.3f rebuilds %lld viol_face %lld used %lld "
                 "resolved %lld incumbents %lld prunes %lld fallback %lld "
                 "check %lld diff %lld maxdiff %.3g\n",
                 lp.calls, lp.ok, lp.iters, lp.fail_status, lp.fail_obj,
                 lp.seconds, lp.setup_seconds, lp.rebuilds, viol_face, used, resolved, incumbents, prunes,
                 fallback, lp.check_calls, lp.check_diff, lp.check_maxdiff);
    std::fflush(stdout);
  }
};
FaceCanonCounters& faceCanonStats() {
  static FaceCanonCounters c;
  return c;
}
// HBS_FACE_CANON=auto (default): decided once, at the first tree branching (see
// complementarityBranch): mode 2 without the cleanup ranking when the model
// has inequality lower-level rows (row pairs), no free columns (no
// equality-row duals), at least HBS_FACE_CANON_AUTO_MINCAND (30) violated
// pairs at that node (R20), at least HBS_FACE_CANON_AUTO_MINDENSE (2)
// coupled follower rows, and a canonical point of that node with at least
// HBS_FACE_CANON_AUTO_RATIO (1.05) x the vertex's violated pairs (R22);
// off otherwise.  MINDENSE=0 RATIO=0 is the R20 selector.
bool faceCanonTrial() {
  static const bool a = [] {
    const char* e = std::getenv("HBS_FACE_CANON");
    return e != nullptr && std::strcmp(e, "trial") == 0;
  }();
  return a;
}
bool faceCanonAuto() {
  // Default since the efe0803e9 campaigns (espresso/lungo, 4 arms, 0 wrong
  // results): lungo total 0.971x of the vertex rule, OR (mdki) 0.835x, no
  // other family moves by more than 0.2%; HBS_FACE_CANON=0 restores the
  // vertex rule.
  static const bool a = [] {
    const char* e = std::getenv("HBS_FACE_CANON");
    return e == nullptr || std::strcmp(e, "auto") == 0;
  }();
  return a || faceCanonTrial();
}
// HBS_FACE_TRIAL_RULE (with HBS_FACE_CANON=trial): 0 "facetree" (default):
// the face rule branches from the first node; after HBS_FACE_TRIAL_NODES
// face nodes it stays on iff the canonical points carried at least
// HBS_FACE_TRIAL_RATIO x as many violated pairs as the raw vertices of the
// same nodes.  1 "count": the same statistic on the default tree (the trial
// nodes branch by the default rule).  2 "lookahead": child-bound scores of
// the two picks on the default tree.
int faceTrialRule() {
  static const int r = [] {
    const char* e = std::getenv("HBS_FACE_TRIAL_RULE");
    if (e == nullptr || std::strcmp(e, "facetree") == 0) return 0;
    if (std::strcmp(e, "count") == 0) return 1;
    return 2;
  }();
  return r;
}
int faceTrialEnvInt(const char* name, int dflt) {
  const char* e = std::getenv(name);
  return e ? std::atoi(e) : dflt;
}
int faceCanonMode(const HighsMipSolverData* mipdata = nullptr) {
  if (faceCanonAuto())
    return mipdata && mipdata->face_canon_auto_state_ > 0 ? 2 : 0;
  static const int mode = [] {
    const char* e = std::getenv("HBS_FACE_CANON");
    return e ? std::atoi(e) : 0;
  }();
  return mode;
}
// Deterministic weight in [1, 2) from an index and a purpose.
double faceCanonHash(uint64_t a, uint64_t b) {
  uint64_t h = a * 0x9E3779B97F4A7C15ull ^ (b + 0x632BE59BD9B4E019ull);
  h ^= h >> 31;
  h *= 0xBF58476D1CE4E5B9ull;
  h ^= h >> 29;
  return 1.0 + (double)(h >> 11) * (1.0 / 9007199254740992.0);
}
// Generic pair-gap objective: sum over pairs of w_s * residual + w_l * dual,
// plus an eps-generic term on every column so the face optimum is unique.
bool faceCanonPoint(const HighsMipSolver& mipsolver, HighsLpRelaxation& lp,
                    std::vector<double>& out) {
  const HighsMipSolverData& mipdata = *mipsolver.mipdata_;
  const HighsInt ncol = (HighsInt)lp.colValues().size();
  static const double eps = [] {
    const char* e = std::getenv("HBS_FACE_CANON_EPS");
    return e ? std::atof(e) : 1e-3;
  }();
  static const double dtol = [] {
    const char* e = std::getenv("HBS_FACE_CANON_DTOL");
    return e ? std::atof(e) : 1e-7;
  }();
  std::vector<double> cost(ncol, 0.0);
  for (HighsInt j = 0; j < ncol; ++j) cost[j] = eps * faceCanonHash(j, 0);
  const auto& pairs = mipsolver.model_->bilevel_.pairs;
  const auto& row_pairs = mipsolver.model_->bilevel_.row_pairs;
  // Mode 1: both sides; 2: dual sides only; 3: primal sides only.
  const bool dual_only = faceCanonMode() == 2;
  const bool primal_only = faceCanonMode() == 3;
  for (size_t k = 0; k < pairs.size(); ++k) {
    const auto& p = pairs[k];
    if (p.first < 0 || p.second < 0 || p.first >= ncol || p.second >= ncol)
      continue;
    if (!dual_only)
      cost[p.first] += (p.at_upper ? -1.0 : 1.0) * faceCanonHash(k, 1);
    if (!primal_only) cost[p.second] += faceCanonHash(k, 2);
  }
  for (size_t k = 0; k < row_pairs.size(); ++k) {
    const auto& p = row_pairs[k];
    const HighsInt r = p.first;
    if (r < 0 || p.second < 0 || p.second >= ncol ||
        r + 1 >= (HighsInt)mipdata.ARstart_.size())
      continue;
    if (!dual_only) {
      const double w = (p.at_upper ? -1.0 : 1.0) * faceCanonHash(k, 3);
      for (HighsInt q = mipdata.ARstart_[r]; q < mipdata.ARstart_[r + 1]; ++q)
        if (mipdata.ARindex_[q] < ncol)
          cost[mipdata.ARindex_[q]] += w * mipdata.ARvalue_[q];
    }
    if (!primal_only) cost[p.second] += faceCanonHash(k, 4);
  }
  return lp.faceCanonicalPoint(cost, dtol, out, faceCanonStats().lp);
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

}  // namespace

void HighsSearch::filterBranchableRejectedPairs() {
  const auto& sol = lp->colValues();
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
  const auto& rawsol = lp->colValues();
  if (rawsol.empty()) return false;
  HighsMipSolverData& mipdata = *mipsolver.mipdata_;

  // ---- Engine pre-selection step: face canonicalisation (R20) -----------
  // HBS_FACE_CANON=1: replace the node vertex, FOR BRANCHING ONLY, by the
  // unique optimum of a generic pair-gap objective over the node LP's
  // optimal face (HighsLpRelaxation::faceCanonicalPoint).  The candidate
  // set, cleanup input, scores and branching points then read a point
  // that is a function of the face, not of the vertex the LP engine
  // returned.  A canonical point that resolves every pair is a
  // gap-zero incumbent at the node bound (addIncumbent re-certifies it),
  // and the node is pruned.
  std::vector<double> facesol;
  const std::vector<double>* solp = &rawsol;
  static const int fc_maxdepth = [] {
    const char* e = std::getenv("HBS_FACE_CANON_MAXDEPTH");
    return e ? std::atoi(e) : 1 << 30;
  }();
  if (faceCanonMode() != 0 && !inheuristic &&
  if (faceCanonAuto() && mipdata.face_canon_auto_state_ < 0 && !inheuristic &&
      lp->getStatus() == HighsLpRelaxation::Status::kOptimal) {
    static const HighsInt mincand = [] {
      const char* e = std::getenv("HBS_FACE_CANON_AUTO_MINCAND");
      return e ? (HighsInt)std::atoi(e) : (HighsInt)30;
    }();
    const auto& glb = mipsolver.model_->col_lower_;
    const auto& gub = mipsolver.model_->col_upper_;
    HighsInt nfree = 0;
    for (size_t j = 0; j < glb.size(); ++j)
      nfree += glb[j] == -kHighsInf && gub[j] == kHighsInf;
    HighsInt nviol = 0;
    for (HighsInt i = 0; i < mipdata.numComplementarityPairs(); ++i) {
      const auto pv = mipdata.complementarityPairValue(i, rawsol, &localdom);
      nviol += pv.valid && pv.violation > mipdata.feastol;
    }
    bool on = !mipsolver.model_->bilevel_.row_pairs.empty() && nfree == 0 &&
              nviol >= mincand;
    // R22 face-excess test: the canonical point of the root face against the
    // raw vertex.  Where the face objective (minimum generic dual mass)
    // RESOLVES pairs of the vertex, the face rule ranks a near-complementary
    // point and loses (interKP); where it exposes more violated pairs than
    // the vertex (OR) it wins.  HBS_FACE_CANON_AUTO_RATIO (default 1.05,
    // 0 = test off, the R20 selector): on requires nviol(face) >= ratio *
    // nviol(vertex).
    static const double ratio = [] {
      const char* e = std::getenv("HBS_FACE_CANON_AUTO_RATIO");
      return e ? std::atof(e) : 1.05;
    }();
    // Coupled follower rows: lower-level inequality rows (row pairs) with
    // at least 3 nonzeros, i.e. not a single-item linking row.  With one
    // such row (knapsack interdiction: one follower knapsack) the face rule
    // loses (R22); HBS_FACE_CANON_AUTO_MINDENSE (default 2, 0 = test off).
    static const HighsInt mindense = [] {
      const char* e = std::getenv("HBS_FACE_CANON_AUTO_MINDENSE");
      return e ? (HighsInt)std::atoi(e) : (HighsInt)2;
    }();
    HighsInt ndense = 0;
    for (const auto& rp : mipsolver.model_->bilevel_.row_pairs) {
      const HighsInt r = rp.first;
      if (r >= 0 && r + 1 < (HighsInt)mipdata.ARstart_.size() &&
          mipdata.ARstart_[r + 1] - mipdata.ARstart_[r] >= 3)
        ++ndense;
    }
    if (ndense < mindense) on = false;
    HighsInt nviol_face = -1;
    if (on || std::getenv("HBS_FACE_CANON_AUTO_PROBE")) {
      mipdata.face_canon_auto_state_ = 1;  // mode 2 for faceCanonPoint
      std::vector<double> fs;
      if (faceCanonPoint(mipsolver, *lp, fs)) {
        nviol_face = 0;
        for (HighsInt i = 0; i < mipdata.numComplementarityPairs(); ++i) {
          const auto pv = mipdata.complementarityPairValue(i, fs, &localdom);
          nviol_face += pv.valid && pv.violation > mipdata.feastol;
        }
      }
    }
    // Refined selector (ratio > 0): face excess >= ratio: on; else, with
    // HBS_FACE_CANON_AUTO_TRIAL_RATIO > 0 and face excess >= that: a
    // face-tree trial (on for HBS_FACE_TRIAL_NODES nodes, kept iff the
    // trial nodes' canonical points carry >= HBS_FACE_TRIAL_RATIO x the
    // vertices' violated pairs); else off.
    static const double trial_ratio = [] {
      const char* e = std::getenv("HBS_FACE_CANON_AUTO_TRIAL_RATIO");
      return e ? std::atof(e) : 0.0;
    }();
    bool pending = on && faceCanonTrial() && faceTrialRule() == 0;
    if (on && ratio > 0.0) {
      const double rr = nviol_face >= 0 ? (double)nviol_face / nviol : 0.0;
      if (rr < ratio) {
        pending = trial_ratio > 0.0 && rr >= trial_ratio;
        on = pending;
      }
    }
    mipdata.face_canon_auto_state_ =
        on ? (faceCanonTrial() && faceTrialRule() != 0 ? 2 : 1) : 0;
    mipdata.face_trial_pending_ = pending;
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Face-canonical branching (%s): %s (row pairs %d, free "
                 "columns %d, coupled follower rows %d, violated pairs at "
                 "first branching %d, at its canonical point %d)\n",
                 faceCanonTrial() ? "trial" : "auto",
                 on ? (pending || faceCanonTrial() ? "trial" : "on") : "off",
                 (int)mipsolver.model_->bilevel_.row_pairs.size(), (int)nfree,
                 (int)ndense, (int)nviol, (int)nviol_face);
  }
  // Rule trial (state 2): the node branches by the default rule; the face
  // pick is computed and compared after the selection below.
  const bool fc_trial = mipdata.face_canon_auto_state_ == 2 && !inheuristic &&
                        lp->getStatus() == HighsLpRelaxation::Status::kOptimal;
  if (faceCanonMode(&mipdata) != 0 && !inheuristic &&
      mipdata.face_canon_auto_state_ != 2 &&
      (int)getCurrentDepth() <= fc_maxdepth &&
      lp->getStatus() == HighsLpRelaxation::Status::kOptimal) {
    if (faceCanonPoint(mipsolver, *lp, facesol)) {
      HighsInt nviol = 0;
      for (HighsInt i = 0; i < mipdata.numComplementarityPairs(); ++i) {
        const auto pv = mipdata.complementarityPairValue(i, facesol, &localdom);
        if (pv.valid && pv.violation > mipdata.feastol) ++nviol;
      }
      faceCanonStats().viol_face += nviol;
      if (mipdata.face_trial_pending_) {
        static const int tn = faceTrialEnvInt("HBS_FACE_TRIAL_NODES", 20);
        static const double tr = [] {
          const char* e = std::getenv("HBS_FACE_TRIAL_RATIO");
          return e ? std::atof(e) : 1.1;
        }();
        static const bool tdiag = std::getenv("HBS_FACE_TRIAL_DIAG") != nullptr;
        ++mipdata.face_trial_nodes_;
        mipdata.face_trial_viol_face_ += nviol;
        mipdata.face_trial_viol_raw_ += nraw;
        if (tdiag)
          std::fprintf(stderr, "[face-trial] node %d depth %d viol vertex %d face %d\n",
                       mipdata.face_trial_nodes_, (int)getCurrentDepth(), (int)nraw,
                       (int)nviol);
        if (!tdiag && mipdata.face_trial_nodes_ >= tn) {
          mipdata.face_trial_pending_ = false;
          const bool keep = mipdata.face_trial_viol_raw_ > 0 &&
                            mipdata.face_trial_viol_face_ >=
                                tr * mipdata.face_trial_viol_raw_;
          if (!keep) mipdata.face_canon_auto_state_ = 0;
          highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                       "Face-canonical branching (trial): %s after %d nodes "
                       "(violated pairs: canonical points %lld, vertices %lld, "
                       "ratio %.3f, threshold %.3f)\n",
                       keep ? "kept on" : "off", mipdata.face_trial_nodes_,
                       mipdata.face_trial_viol_face_, mipdata.face_trial_viol_raw_,
                       mipdata.face_trial_viol_raw_ > 0
                           ? (double)mipdata.face_trial_viol_face_ /
                                 mipdata.face_trial_viol_raw_
                           : 0.0,
                       tr);
        }
      }
      if (nviol == 0) {
        ++faceCanonStats().resolved;
        if (lp->getFractionalIntegers().empty() &&
            mipdata.complementarityFeasible(facesol)) {
          double cutoffbnd = getCutoffBound();
          if (addIncumbent(facesol, lp->getObjective(),
                           kSolutionSourceBilevelLambdaOverlay))
            ++faceCanonStats().incumbents;
          if (getUpperLimit() < cutoffbnd) lp->setObjectiveLimit(getUpperLimit());
          if (lp->unscaledDualFeasible(lp->getStatus()) &&
              lp->getObjective() >= getUpperLimit()) {
            ++faceCanonStats().prunes;
            addBoundExceedingConflict();
            mipdata.debugSolution.nodePruned(localdom);
            treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
            currnode.opensubtrees = 0;
            result = NodeResult::kBoundExceeding;
            return true;
          }
        }
        // Not prunable: branch on the raw vertex as before.
      } else {
        solp = &facesol;
      }
    }
  }
  const auto& sol = *solp;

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
    state.policy = createConfiguredPolicy(*mipsolver.options_mip_);
  std::vector<HighsComplBranchCandidate>& candidates = state.candidates;
  std::vector<HighsComplBranchCandidate>& promoted = state.promoted;
  candidates.clear();
  promoted.clear();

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

  // ---- Rejected leaf: pairs violated in the original space --------------
  // evaluateNode kept this node open because its LP point passed the
  // presolved test but failed the original-space check (issue #36), and it
  // already filtered rejectedLeafPairs_ to branchable pairs
  // (filterBranchableRejectedPairs).  The presolved test finds no candidate
  // here, so branch on those pairs instead.
  if (candidates.empty() && !rejectedLeafPairs_.empty()) {
    for (HighsInt i : rejectedLeafPairs_) {
      if (i < 0 || i >= numpairs) continue;
      const auto pairval = mipdata.complementarityPairValue(i, sol, &localdom);
      if (!rejectedPairBranchable(localdom, pairval)) continue;
      candidates.push_back(makeCandidate(localdom, i, pairval, false));
      candidates.back().no_pseudocost = true;
    }
    if (!candidates.empty()) ++mipdata.rejected_leaves_branched_;
    rejectedLeafPairs_.clear();
  }
  // A canonical point whose violated pairs are all already resolved in this
  // node (no tightening child) must not turn a branching node into an
  // all-fixed prune: fall back to the raw vertex's candidates.
  if (candidates.empty() && solp != &rawsol) {
    ++faceCanonStats().fallback;
    lc_ok = false;
    solp = &rawsol;
    for (HighsInt i = 0; i < numpairs; ++i) {
      auto pairval = mipdata.complementarityPairValue(i, rawsol, &localdom);
      if (!pairval.valid || pairval.violation <= feastol) continue;
      bool pin_flipped = false;
      if (!primalChildTightens(localdom, pairval)) {
        if (pairval.is_row) continue;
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
      candidates.push_back(makeCandidate(localdom, i, pairval, pin_flipped));
    }
  }
  if (solp != &rawsol) ++faceCanonStats().used;

  // ---- Probe-promoted open pairs ----------------------------------------
  // Offered only when there is a violated candidate (a promotion reorders a
  // branching decision, it never creates one).  Both children must still
  // strictly tighten the local domain -- the same guard the violated loop
  // applies -- so a promoted pick can neither lose a feasible subtree nor
  // create a no-op dive.
  if (!candidates.empty()) {
    for (HighsInt pi : mipdata.compl_leverage_pairs_) {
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
  HighsComplBranchSelection sel;
  if (!candidates.empty()) {
    HighsComplBranchContext ctx(candidates, promoted, feastol);
    ctx.cleaned_dual = lc_ok ? &lc_dual : nullptr;
    ctx.pseudocost = &pseudocost;
    ctx.localdom = &localdom;
    ctx.depth = localdom.getBranchDepth();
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

  // ---- R22 rule trial on the default tree (diagnostic) -------------------
  // HBS_FACE_CANON=trial with HBS_FACE_TRIAL_RULE=count or lookahead: the
  // node branches by the default pick and faceRuleTrial measures the face
  // rule beside it (see there).  Both were rejected as selectors (R22).
  if (fc_trial && pick != nullptr) faceRuleTrial(pick);

  // S2 DIAGNOSTIC (HBS_S2_SHADOW): compare the branching inputs of this
  // node's vertex with those of the shadow native vertex of the same LP
  // (HighsLpRelaxation::s2ShadowSolve): candidate sets, cleaned duals and
  // the simulated product+cleanup pick of each.  Never changes the search.
  {
    static FILE* s2b = [] {
      const char* e = std::getenv("HBS_S2_SHADOW");
      return e ? std::fopen((std::string(e) + ".br").c_str(), "w") : nullptr;
    }();
    if (s2b && lp->s2_shadow_valid && lp->s2_shadow_x.size() == sol.size()) {
      static HighsLambdaCleanupWorker w2;
      std::vector<double> d2, f2;
      const std::vector<double>& xb = lp->s2_shadow_x;
      const bool ok2 = lambdaCleanupEnabled() && lc.built &&
                       lc.run(mipdata, localdom, xb, w2, d2, f2) ==
                           HighsLambdaCleanup::Result::kCleaned;
      auto simpick = [&](const std::vector<double>& x, bool ok,
                         const std::vector<double>& cd, std::vector<char>& in,
                         int& ncand) {
        in.assign(numpairs, 0);
        ncand = 0;
        int raw = -1, cl = -1;
        double rb = -1, cb = -1, mx = 0;
        for (HighsInt i = 0; i < numpairs; ++i) {
          const auto v = mipdata.complementarityPairValue(i, x, &localdom);
          if (!v.valid || v.violation <= feastol) continue;
          in[i] = 1;
          ++ncand;
          const double p = std::fabs(v.primal) * std::fabs(v.dual);
          if (p > rb) { rb = p; raw = i; }
          if (ok) {
            const double c = std::fabs(v.primal) * std::fabs(cd[i]);
            mx = std::max(mx, std::fabs(cd[i]));
            if (c > cb) { cb = c; cl = i; }
          }
        }
        return (ok && mx > feastol && cl >= 0) ? cl : raw;
      };
      std::vector<char> ina, inb;
      int na = 0, nb = 0;
      const int pa = simpick(sol, lc_ok, lc_dual, ina, na);
      const int pb = simpick(xb, ok2, d2, inb, nb);
      int sym = 0, ndd = 0;
      double maxdd = 0;
      for (HighsInt i = 0; i < numpairs; ++i) sym += ina[i] != inb[i];
      if (lc_ok && ok2)
        for (HighsInt i = 0; i < numpairs; ++i) {
          const double d = std::fabs(lc_dual[i] - d2[i]);
          ndd += d > 1e-6;
          maxdd = std::max(maxdd, d);
        }
      std::fprintf(s2b,
                   "%lld depth=%d cand=%d,%d sym=%d lc=%d,%d lcdiff=%d,%.3g "
                   "pick=%d,%d actual=%d\n",
                   lp->s2_seq, (int)localdom.getBranchDepth(), na, nb, sym,
                   (int)lc_ok, (int)ok2, ndd, maxdd, pa, pb,
                   pick && sel.source == HighsComplBranchSelection::Source::kViolated
                       ? (int)pick->pair_index : -2);
      std::fflush(s2b);
    }
  }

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
  // See HighsComplBranchCandidate::no_pseudocost: a branching point equal to
  // the bound value makes every pseudocost site skip the observation.
  const bool no_pc = pick->no_pseudocost;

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
  return false;
}

void HighsSearch::faceRuleTrial(const HighsComplBranchCandidate* defpick) {
  HighsMipSolverData& mipdata = *mipsolver.mipdata_;
  // HBS_FACE_TRIAL_DIAG=1: print every trial node and never decide (the
  // whole solve then follows the default rule).
  static const bool diag = std::getenv("HBS_FACE_TRIAL_DIAG") != nullptr;
  // HBS_FACE_TRIAL_RULE=count: the number of violated pairs at the
  // canonical point against the number at the raw vertex, summed over the
  // trial nodes: on iff sum(face) >= HBS_FACE_TRIAL_RATIO (1.1) x
  // sum(vertex).  =lookahead: where the face pick (canonical point, face
  // duals rank) differs from the default pick, each pick's two children
  // are solved on a private copy of the node LP and scored by the product
  // of the capped child-bound gains; after HBS_FACE_TRIAL_DIFF differing
  // nodes (or HBS_FACE_TRIAL_NODES) the rule with the larger mean log score
  // wins.  R22 measured the lookahead ANTI-correlated with tree size on
  // interKP (the face picks score higher and grow the tree 7x).
  static const bool lookahead = faceTrialRule() == 2;
  static const double count_ratio = [] {
    const char* e = std::getenv("HBS_FACE_TRIAL_RATIO");
    return e ? std::atof(e) : 1.1;
  }();
  static const int max_nodes =
      faceTrialEnvInt("HBS_FACE_TRIAL_NODES", lookahead ? 100 : 20);
  static const int need_diff = faceTrialEnvInt("HBS_FACE_TRIAL_DIFF", 20);
  HighsComplBranchingState& state = *complBranching_;
  const double feastol = mipdata.feastol;
  ++mipdata.face_trial_nodes_;
  std::vector<double> facesol;
  if (!lookahead && faceCanonPoint(mipsolver, *lp, facesol)) {
    HighsInt nf = 0, nr = 0;
    for (HighsInt i = 0; i < mipdata.numComplementarityPairs(); ++i) {
      const auto pf = mipdata.complementarityPairValue(i, facesol, &localdom);
      nf += pf.valid && pf.violation > feastol;
      const auto pr = mipdata.complementarityPairValue(i, lp->colValues(), &localdom);
      nr += pr.valid && pr.violation > feastol;
    }
    ++mipdata.face_trial_diff_;
    mipdata.face_trial_viol_face_ += nf;
    mipdata.face_trial_viol_raw_ += nr;
    if (diag)
      std::fprintf(stderr, "[face-trial] node %d depth %d viol vertex %d face %d\n",
                   mipdata.face_trial_nodes_, (int)getCurrentDepth(), (int)nr,
                   (int)nf);
  } else if (lookahead && faceCanonPoint(mipsolver, *lp, facesol)) {
    const HighsInt numpairs = mipdata.numComplementarityPairs();
    std::vector<HighsComplBranchCandidate> fc;
    for (HighsInt i = 0; i < numpairs; ++i) {
      auto pv = mipdata.complementarityPairValue(i, facesol, &localdom);
      if (!pv.valid || pv.violation <= feastol) continue;
      bool pin_flipped = false;
      if (!primalChildTightens(localdom, pv)) {
        if (pv.is_row) continue;
        const bool flipped_tightens =
            pv.col_boundtype == HighsBoundType::kUpper
                ? localdom.col_lower_[pv.primal_col] < pv.col_boundval
                : localdom.col_upper_[pv.primal_col] > pv.col_boundval;
        if (!flipped_tightens) continue;
        pv.col_boundtype = pv.col_boundtype == HighsBoundType::kUpper
                               ? HighsBoundType::kLower
                               : HighsBoundType::kUpper;
        pin_flipped = true;
      }
      fc.push_back(makeCandidate(localdom, i, pv, pin_flipped));
    }
    const HighsComplBranchCandidate* facepick = nullptr;
    if (!fc.empty()) {
      HighsComplBranchContext ctx(fc, state.promoted, feastol);
      ctx.cleaned_dual = nullptr;
      ctx.pseudocost = &pseudocost;
      ctx.localdom = &localdom;
      ctx.depth = localdom.getBranchDepth();
      const HighsComplBranchSelection fsel = state.policy->select(ctx);
      if (fsel.source == HighsComplBranchSelection::Source::kViolated &&
          fsel.index >= 0 && fsel.index < (HighsInt)fc.size())
        facepick = &fc[fsel.index];
      else if (fsel.source == HighsComplBranchSelection::Source::kPromoted &&
               fsel.index >= 0 && fsel.index < (HighsInt)state.promoted.size())
        facepick = &state.promoted[fsel.index];
    }
    double obj0 = 0.0;
    if (facepick != nullptr && facepick->pair_index != defpick->pair_index &&
        lp->lookaheadBegin(obj0)) {
      const double cutoff = getCutoffBound();
      const double nodeobj = lp->getObjective();
      // Gains are capped at the node's distance to the cutoff (an
      // infeasible or cut-off child gains exactly that much).
      const double cap = cutoff < kHighsInf
                             ? std::max(cutoff - nodeobj, 0.0)
                             : 1e3 * (1.0 + std::fabs(nodeobj));
      const double eps = 1e-6 * (1.0 + std::fabs(obj0));
      long long it = 0;
      auto gain = [&](bool is_row, HighsInt idx, HighsBoundType bt, double v,
                      bool& ok) {
        double obj = 0.0;
        const int r = lp->lookaheadChild(is_row, idx, bt, v, obj, it);
        if (r < 0) {
          ok = false;
          return 0.0;
        }
        const double g = r == 1 ? cap : std::min(cap, obj - obj0);
        return std::max(g, eps);
      };
      auto score = [&](const HighsComplBranchCandidate& c, bool& ok,
                       double& ga, double& gb) {
        const auto& pv = c.value;
        ga = pv.is_row ? gain(true, pv.row, pv.row_boundtype, pv.row_boundval, ok)
                       : gain(false, pv.primal_col, pv.col_boundtype,
                              pv.col_boundval, ok);
        gb = gain(false, pv.dual_col, HighsBoundType::kUpper, 0.0, ok);
        return ga * gb;
      };
      bool ok = true;
      double da, db, fa, fb;
      const double sd = score(*defpick, ok, da, db);
      const double sf = score(*facepick, ok, fa, fb);
      mipdata.face_trial_iters_ += it;
      if (ok) {
        ++mipdata.face_trial_diff_;
        mipdata.face_trial_wins_ += sf > sd;
        mipdata.face_trial_logsum_ += std::log(sf / sd);
      }
      if (diag)
        std::fprintf(stderr,
                     "[face-trial] node %d depth %d ok %d def %d (%.4g, %.4g) "
                     "face %d (%.4g, %.4g) cap %.4g it %lld\n",
                     mipdata.face_trial_nodes_, (int)getCurrentDepth(), (int)ok,
                     (int)defpick->pair_index, da, db, (int)facepick->pair_index,
                     fa, fb, cap, it);
    }
  }
  if (diag) return;
  if (!lookahead) {
    if (mipdata.face_trial_nodes_ < max_nodes) return;
    const bool on = mipdata.face_trial_viol_raw_ > 0 &&
                    mipdata.face_trial_viol_face_ >=
                        count_ratio * mipdata.face_trial_viol_raw_;
    mipdata.face_canon_auto_state_ = on ? 1 : 0;
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Face-canonical branching (trial): %s after %d nodes "
                 "(violated pairs: canonical point %lld, vertex %lld, ratio "
                 "%.3f, threshold %.3f)\n",
                 on ? "on" : "off", mipdata.face_trial_nodes_,
                 mipdata.face_trial_viol_face_, mipdata.face_trial_viol_raw_,
                 mipdata.face_trial_viol_raw_ > 0
                     ? (double)mipdata.face_trial_viol_face_ /
                           mipdata.face_trial_viol_raw_
                     : 0.0,
                 count_ratio);
    return;
  }
  if (mipdata.face_trial_diff_ >= need_diff ||
      mipdata.face_trial_nodes_ >= max_nodes) {
    const bool on = mipdata.face_trial_diff_ > 0 && mipdata.face_trial_logsum_ > 0.0;
    mipdata.face_canon_auto_state_ = on ? 1 : 0;
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Face-canonical branching (trial): %s after %d nodes (%d "
                 "differing picks, face wins %d, mean log score ratio %.3f, "
                 "%lld lookahead iterations)\n",
                 on ? "on" : "off", mipdata.face_trial_nodes_,
                 mipdata.face_trial_diff_, mipdata.face_trial_wins_,
                 mipdata.face_trial_diff_ > 0
                     ? mipdata.face_trial_logsum_ / mipdata.face_trial_diff_
                     : 0.0,
                 mipdata.face_trial_iters_);
  }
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
