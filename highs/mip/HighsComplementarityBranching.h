/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/HighsComplementarityBranching.h
 * @brief Complementarity pair branching: the selection POLICY interface, its
 * name -> factory registry, the built-in rules, and the engine-side state.
 *
 * WHO OWNS WHAT
 * -------------
 * HighsSearch::branch() branches on an integer column first; only when it
 * selected none (and the model registers complementarity pairs) does it call
 * HighsSearch::complementarityBranch (defined in HighsComplementarityBranching
 * .cpp).  That ENGINE function owns everything with a correctness contract:
 *
 *   1. lambda-cleanup (HBS_LAMBDA_CLEANUP): may PRUNE the node
 *      (kBoundExceeding) or publish a gap-zero overlay incumbent.  Its
 *      cleaned duals reach the policy read-only and nowhere else.
 *   2. Candidate construction: every pair that fails the leaf test
 *      (min(|s|,|lam|) > feastol, clamped to the local domain) AND whose
 *      primal-tight child strictly tightens the local domain -- with the
 *      side-aware pin flip when only the other side tightens.  A child that
 *      would not tighten the domain is never offered (infinite no-op dive:
 *      docs/propagation_hardening.md).
 *   3. Probe-promoted open pairs (compl_leverage_pairs_): valid dichotomies
 *      the LP may SATISFY, offered as a separate list, and only when at least
 *      one violated candidate exists (a promotion may reorder a branching
 *      decision, never turn a non-branching node into a branching one).
 *   4. Executing the pick: the node's branching decision (row-active or
 *      column pin), the sibling child (compl_sibling_col / _branching_point,
 *      opened by HighsSearch::openComplementaritySibling), branching points
 *      for the pseudocost observations.
 *   5. The safety net: if the policy selects nothing valid while violated
 *      candidates exist, the engine branches anyway on the max-product
 *      candidate.  A violated pair can therefore never fall through to the
 *      all-columns-fixed prune in branch().
 *
 * A POLICY only picks: it receives the engine-validated candidate lists in a
 * read-only context and returns an index into one of them.  It can never
 * supply a bound change of its own.
 *
 * WRITING AND REGISTERING A POLICY
 * --------------------------------
 * Walkthrough with a worked example ("smallest index first"):
 * highs/bilevel/docs/branching_policies.md.
 *
 *   class MyPolicy : public ComplementarityBranchingPolicy {
 *    public:
 *     const char* name() const override { return "my-rule"; }
 *     HighsComplBranchSelection select(
 *         const HighsComplBranchContext& ctx) override {
 *       // e.g. the largest dual among the violated candidates
 *       HighsComplBranchSelection sel;
 *       for (size_t k = 0; k < ctx.candidates.size(); ++k)
 *         if (sel.source == HighsComplBranchSelection::Source::kNone ||
 *             ctx.candidates[k].value.dual > sel.score) {
 *           sel.source = HighsComplBranchSelection::Source::kViolated;
 *           sel.index = (HighsInt)k;
 *           sel.score = ctx.candidates[k].value.dual;
 *         }
 *       return sel;
 *     }
 *   };
 *
 *   // once, before Highs::run() -- typically at program start-up:
 *   ComplementarityBranchingPolicyRegistry::registerPolicy(
 *       "my-rule", "largest dual first",
 *       [] { return std::unique_ptr<ComplementarityBranchingPolicy>(
 *                new MyPolicy()); });
 *   // (or a namespace-scope ComplementarityBranchingPolicyRegistrar object)
 *
 *   highs.setOptionValue("mip_complementarity_branching_policy", "my-rule");
 *   // highs-bilevel: --highs-option
 * mip_complementarity_branching_policy=my-rule
 *
 * The stages the built-in rules are composed from (complBranchArgmax with a
 * scorer, complBranchCleanupRerank, complBranchPromote) are public so a new
 * rule can reuse them.  check/bilevel/TestComplementarityBranching.cpp
 * registers an example rule exactly this way.
 *
 * SELECTION OF THE ACTIVE POLICY
 * ------------------------------
 * mip_complementarity_branching_policy (string, default "") names a
 * registered policy.  Empty means "use the int option
 * mip_complementarity_branching_rule": 0 -> "max-product" (or automatically
 * "packing-resource" with matching structure), 1 -> "pseudocost",
 * 2 -> "probe", 3 -> "maxminviolation".  An unknown name falls back to the int
 * rule; HighsMipSolver::run warns about it once per solve at set-up
 * (complementarityBranchingCheckOptions).
 *
 * LIFETIME AND STATE
 * ------------------
 * One policy instance per HighsSearch, created by the factory on the first
 * complementarity branch of that search.  A HighsSearch exists per worker
 * (HighsMipWorker) and per heuristic dive; HighsMipWorker::resetSearch --
 * after the root, and after every restart -- discards the search and with it
 * the policy, so policy state never outlives a tree (restarts re-presolve and
 * REMAP the pair index space, so stale per-pair state would be wrong).
 * Workers never share an instance, so a policy's OWN state needs no
 * locking; that does not extend to solver state reachable through the
 * context (see HighsComplBranchContext::localdom).  The registry itself is
 * locked and may be used from any thread, but policies should be registered
 * before a solve starts.
 *
 * A factory must not return nullptr.  If one does, the engine logs a warning
 * and uses the int rule's built-in instead (the root probe's pseudocost
 * seeding still follows the registered entry's flag).
 */
#ifndef MIP_HIGHS_COMPLEMENTARITY_BRANCHING_H_
#define MIP_HIGHS_COMPLEMENTARITY_BRANCHING_H_

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "lp_data/HConst.h"
#include "mip/HighsMipSolverData.h"
#include "util/HighsInt.h"

class HighsDomain;
class HighsMipSolver;
class HighsPseudocost;
class HighsOptions;

// One engine-validated branching candidate.
struct HighsComplBranchCandidate {
  // Flat pair index: [0, #column pairs) are column pairs, the rest row pairs
  // (HighsMipSolverData::numComplementarityPairs).  Also the index into
  // HighsComplBranchContext::cleaned_dual.
  HighsInt pair_index = -1;
  // Raw pair value at the node LP point, CLAMPED to the local domain
  // (HighsMipSolverData::complementarityPairValue with the local domain).
  // For a column pair, col_boundtype/col_boundval are the pin the engine
  // will impose -- after the pin-side flip when pin_flipped is set.
  HighsMipSolverData::ComplementarityPairValue value;
  // The standard primal-tight pin was a no-op, so the engine pins the OTHER
  // side of the primal column at the reference bound (see the .cpp).
  bool pin_flipped = false;
  // Local bounds at selection time.  Column pairs: the primal column's
  // bounds; row pairs: the row's bounds.  dual_*: the dual column's bounds.
  double primal_lower = -kHighsInf;
  double primal_upper = kHighsInf;
  double dual_lower = -kHighsInf;
  double dual_upper = kHighsInf;
};

// Read-only decision context handed to a policy.
struct HighsComplBranchContext {
  // Violated pairs (min(|s|,|lam|) > feastol) whose primal-tight child
  // strictly tightens the local domain, in flat pair-index order.  Never
  // empty when a policy is asked to select.
  const std::vector<HighsComplBranchCandidate>& candidates;
  // Probe-promoted open pairs, followed by an optional packing response: both
  // children strictly tighten, but the node LP may satisfy the pair.  Empty
  // when neither promotion source supplied an offer.
  const std::vector<HighsComplBranchCandidate>& promoted;
  // lambda-cleanup's canonical duals, indexed by flat pair index; nullptr
  // unless the cleanup ran and produced them at this node.
  const std::vector<double>* cleaned_dual;
  // Pseudocosts of this search; nullptr when unavailable (unit tests).
  const HighsPseudocost* pseudocost;
  // Local domain of this search, for policies that need more than the
  // per-candidate bounds; nullptr in unit tests.
  //
  // CONTRACT: the context is a VIEW for choosing an index, nothing more.
  // `const` here is shallow -- HighsDomain and HighsPseudocost hold non-const
  // pointers back into the solver -- so it does not stop a policy from
  // reaching shared solver state (global domain, incumbent, pools).  Doing so
  // is outside the contract: it bypasses the engine's validity checks, and in
  // the parallel tree that state is shared with other workers, so even READING
  // it through those back-pointers is unsynchronised.  Use only the fields of
  // this struct and the candidates' own data.
  const HighsDomain* localdom;
  // Branching depth of the node (HighsDomain::getBranchDepth).
  HighsInt depth;
  // The MIP feasibility tolerance the candidate filter used.
  double feastol;
  // Read-only, column-space-checked packing metadata and this worker's own
  // current LP point. Null for unsupported models/sub-MIPs/unit contexts.
  const HighsLp::HighsPackingPriceData* packing_price = nullptr;
  const std::vector<double>* lp_solution = nullptr;

  HighsComplBranchContext(
      const std::vector<HighsComplBranchCandidate>& candidates_,
      const std::vector<HighsComplBranchCandidate>& promoted_, double feastol_)
      : candidates(candidates_),
        promoted(promoted_),
        cleaned_dual(nullptr),
        pseudocost(nullptr),
        localdom(nullptr),
        depth(0),
        feastol(feastol_) {}
};

// What a policy returns: an index into one of the context's lists.
struct HighsComplBranchSelection {
  enum class Source { kNone, kViolated, kPromoted };
  Source source = Source::kNone;
  HighsInt index = -1;
  // Diagnostic only (printed by HBS_BRANCH_TRACE).
  double score = -kHighsInf;
  // Statistics only: the cleanup re-rank replaced the raw pick
  // (lambda-cleanup's picks-changed counter).
  bool cleanup_changed_pick = false;

  bool empty() const { return source == Source::kNone; }
};

// Choose a still-open native canonical response pair for structural promotion.
// Priority only: the caller validates both children and executes their pins.
HighsInt complBranchPackingResponsePair(const HighsComplBranchContext& context,
                                       const HighsLp& model);

class ComplementarityBranchingPolicy {
 public:
  virtual ~ComplementarityBranchingPolicy() {}
  virtual const char* name() const = 0;
  // Pick one candidate.  Returning an empty or out-of-range selection is
  // allowed (abstain): the engine then branches on its max-product fallback.
  virtual HighsComplBranchSelection select(
      const HighsComplBranchContext& ctx) = 0;
};

// ---------------------------------------------------------------------------
// Composable stages (the built-in rules are made of these).
// ---------------------------------------------------------------------------
typedef double (*HighsComplBranchScorer)(const HighsComplBranchContext& ctx,
                                         const HighsComplBranchCandidate& c);

// |s| * |lam| (rule 0).
double complBranchScoreProduct(const HighsComplBranchContext& ctx,
                               const HighsComplBranchCandidate& c);
// min(|s|, |lam|) (rule 3).
double complBranchScoreMinViolation(const HighsComplBranchContext& ctx,
                                    const HighsComplBranchCandidate& c);
// Pseudocost product (rules 1 and 2); the product for row pairs, and for
// every pair while the average pseudocost is still zero (or unavailable).
double complBranchScorePseudocost(const HighsComplBranchContext& ctx,
                                  const HighsComplBranchCandidate& c);

// Argmax over ctx.candidates in list order with a STRICT > from -inf, so the
// first of equal scores wins and a NaN score never wins.  Returns -1 if no
// candidate scored above -inf; *best_score receives the winning score.
HighsInt complBranchArgmax(const HighsComplBranchContext& ctx,
                           HighsComplBranchScorer scorer, double* best_score);

// lambda-cleanup re-rank of the violated candidates (post-pass of the
// product rule).  Returns the new pick, or `current` when there are no
// cleaned duals or the cleanup zeroed every candidate's dual.  *changed
// reports whether the pick moved to a different pair.
HighsInt complBranchCleanupRerank(const HighsComplBranchContext& ctx,
                                  HighsInt current, bool* changed);

// Leverage promotion: replace a NON-EMPTY selection by the first promoted
// pair, if any.  An empty selection stays empty.
void complBranchPromote(const HighsComplBranchContext& ctx,
                        HighsComplBranchSelection& sel);

// The built-in rules: score, optionally re-rank with cleaned duals, then
// promote.
class HighsComplBranchingScoredPolicy : public ComplementarityBranchingPolicy {
 public:
  HighsComplBranchingScoredPolicy(const char* name,
                                  HighsComplBranchScorer scorer,
                                  bool cleanup_rerank, bool promote)
      : name_(name),
        scorer_(scorer),
        cleanup_rerank_(cleanup_rerank),
        promote_(promote) {}
  const char* name() const override { return name_; }
  HighsComplBranchSelection select(const HighsComplBranchContext& ctx) override;

 private:
  const char* name_;
  HighsComplBranchScorer scorer_;
  bool cleanup_rerank_;
  bool promote_;
};

class HighsComplBranchingPackingPolicy : public ComplementarityBranchingPolicy {
 public:
  const char* name() const override { return "packing-resource"; }
  HighsComplBranchSelection select(const HighsComplBranchContext& ctx) override;
 private:
  // Reused per-search storage; never shared between workers.
  std::vector<double> boosts_;
};

// ---------------------------------------------------------------------------
// Registry: name -> factory.
// ---------------------------------------------------------------------------
class ComplementarityBranchingPolicyRegistry {
 public:
  typedef std::function<std::unique_ptr<ComplementarityBranchingPolicy>()>
      Factory;

  // Register a policy under `name`.  Names are case-insensitive and
  // surrounding spaces are ignored, matching how Highs::setOptionValue
  // normalises the option value ("MyRule" and "myrule" are the same name;
  // names() lists them lower-cased).  Returns false (and changes nothing) for
  // an empty name, an empty factory or a name already registered -- the
  // built-ins cannot be replaced.  `seeds_pseudocost_from_probe` asks the
  // root complementarity probe to warm-start the pseudocosts (what rule 2
  // does); only meaningful for pseudocost-reading policies.
  static bool registerPolicy(const std::string& name,
                             const std::string& description, Factory factory,
                             bool seeds_pseudocost_from_probe = false);
  static bool contains(const std::string& name);
  // nullptr for an unknown name.
  static std::unique_ptr<ComplementarityBranchingPolicy> create(
      const std::string& name);
  // Registered names, sorted.
  static std::vector<std::string> names();
  static std::string description(const std::string& name);
  static bool seedsPseudocostFromProbe(const std::string& name);
};

// Static registration helper: a namespace-scope
//   static ComplementarityBranchingPolicyRegistrar reg("name", "desc", f);
// registers at start-up.  ok() reports whether the name was accepted.
class ComplementarityBranchingPolicyRegistrar {
 public:
  ComplementarityBranchingPolicyRegistrar(
      const std::string& name, const std::string& description,
      ComplementarityBranchingPolicyRegistry::Factory factory,
      bool seeds_pseudocost_from_probe = false)
      : ok_(ComplementarityBranchingPolicyRegistry::registerPolicy(
            name, description, std::move(factory),
            seeds_pseudocost_from_probe)) {}
  bool ok() const { return ok_; }

 private:
  bool ok_;
};

// Built-in name of an int rule (0..3); "max-product" for anything else.
const char* complementarityBranchingRuleName(HighsInt rule);
// The policy the options select (see SELECTION OF THE ACTIVE POLICY).  An
// unknown mip_complementarity_branching_policy resolves to the int rule's
// name; `unknown`, when given, is set in that case.
std::string complementarityBranchingPolicyName(const HighsOptions& options,
                                               bool* unknown = nullptr);
// Structural default selection; an explicit named policy or nonzero int
// rule always retains the requested policy.
std::string complementarityBranchingPolicyName(
    const HighsOptions& options, const HighsLp::HighsPackingPriceData& packing,
    bool* unknown = nullptr);
// Whether the root probe should seed pseudocosts for the selected policy.
bool complementarityBranchingSeedsPseudocost(const HighsOptions& options);
// Resolve the configured policy once at solve set-up: logs a warning for an
// unknown mip_complementarity_branching_policy and returns the name that
// will be used.
std::string complementarityBranchingCheckOptions(const HighsOptions& options);

// Engine-side state a HighsSearch keeps for complementarity branching: the
// policy instance and reusable candidate buffers.  Not part of the policy
// interface.
struct HighsComplBranchingState {
  std::unique_ptr<ComplementarityBranchingPolicy> policy;
  std::vector<HighsComplBranchCandidate> candidates;
  std::vector<HighsComplBranchCandidate> promoted;
};

#endif
