/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/HighsComplementarityBranching.h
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
 *   0. The BRANCHING-POINT STRATEGY (ComplementarityBranchingPointStrategy,
 *      below) is asked first which point the candidates are built from: the
 *      node LP point (strategy "node") or another point of the node LP's
 *      optimal face ("face", and "auto", the default selector), and how
 *      lambda-cleanup treats that point.  The strategy only proposes a point;
 *      the engine checks it is usable, certifies and publishes any incumbent
 *      it yields, prunes, and falls back to the node point.
 *   1. lambda-cleanup (bilevel_dual_cleanup): may PRUNE the node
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
 * supply a bound change of its own.  The strategy and the policy are chosen
 * independently (mip_complementarity_branching_point and
 * mip_complementarity_branching_policy), so any strategy composes with any
 * policy; with strategy "node" a policy sees exactly the inputs it saw
 * before strategies existed.
 *
 * WRITING AND REGISTERING A POLICY
 * --------------------------------
 * Walkthrough with a worked example ("smallest index first"):
 * beers/docs/branching_policies.md.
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
 *   // beers: --highs-option
 * mip_complementarity_branching_policy=my-rule
 *
 * The stages the built-in rules are composed from (complBranchArgmax with a
 * scorer, complBranchCleanupRerank, complBranchPromote) are public so a new
 * rule can reuse them.  beers/check/TestComplementarityBranching.cpp
 * registers an example rule exactly this way.
 *
 * SELECTION OF THE ACTIVE POLICY
 * ------------------------------
 * mip_complementarity_branching_policy (string, default "") names a
 * registered policy.  Empty means "use the int option
 * mip_complementarity_branching_rule": 0 -> "max-product", 1 -> "pseudocost",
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
  // A pair branched on because the leaf's point was rejected in the original
  // space (HighsSearch::rejectedLeafPairs_).  Its presolved violation is at
  // most feastol, so a branching delta measured on it would be ~0 and blow
  // up the pseudocost ratio; the engine records no observation for it.
  bool no_pseudocost = false;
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
  // Probe-promoted open pairs (compl_leverage_pairs_ order, best first): both
  // children strictly tighten, but the node LP may satisfy the pair.  Empty
  // when the root probe published no leverage pairs.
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
  // The column values the candidates (and the promoted list) were built
  // from: the node LP point, or the branching-point strategy's point when
  // strategy_point is set.  nullptr in unit tests.
  const std::vector<double>* point;
  bool strategy_point;

  HighsComplBranchContext(
      const std::vector<HighsComplBranchCandidate>& candidates_,
      const std::vector<HighsComplBranchCandidate>& promoted_, double feastol_)
      : candidates(candidates_),
        promoted(promoted_),
        cleaned_dual(nullptr),
        pseudocost(nullptr),
        localdom(nullptr),
        depth(0),
        feastol(feastol_),
        point(nullptr),
        strategy_point(false) {}
};

// What a policy returns: an index into one of the context's lists.
struct HighsComplBranchSelection {
  enum class Source { kNone, kViolated, kPromoted };
  Source source = Source::kNone;
  HighsInt index = -1;
  // Diagnostic only (printed by BEERS_BRANCH_TRACE).
  double score = -kHighsInf;
  // Statistics only: the cleanup re-rank replaced the raw pick
  // (lambda-cleanup's picks-changed counter).
  bool cleanup_changed_pick = false;

  bool empty() const { return source == Source::kNone; }
};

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

// ---------------------------------------------------------------------------
// Branching-point strategy: WHICH POINT the candidates are built from.
// ---------------------------------------------------------------------------
// The node LP point is one vertex of the node LP's optimal face, and which
// one is pivot-order luck.  A branching-point strategy may replace it, for
// branching only, by another point of that face.  The engine asks it once per
// pair-branching node, before lambda-cleanup and candidate construction:
//
//   - The strategy returns a point (or none: the node point) and the cleanup
//     behaviour for that point.  It never changes the LP, the domain, the
//     incumbent or the node result.
//   - The engine ignores an unusable point (wrong size, non-finite entries)
//     and uses the node point.  A point the strategy reports as resolving
//     every pair is offered as an incumbent (complementarityFeasible, then
//     addIncumbent, which certifies it in the original space) and may let
//     the engine prune the node by bound; otherwise the node point is used.
//   - Candidates built from a strategy point pass the same leaf test and
//     strict-tightening guards as node-point candidates, so every child pair
//     is still the original disjunction {primal side pinned} | {dual := 0}.
//     If none is branchable there, the engine rebuilds the candidates from
//     the node point (and drops the cleanup ranking).
//   - Rejected-leaf branching (issue #36) always evaluates its pairs at the
//     node point: they are the pairs the original-space check rejected
//     there.
//
// LP work a strategy needs goes through HighsComplBranchPointLp, a service
// the engine implements over the node relaxation (the face LP runs on the
// MIP's selected solver object; HighsLpRelaxation::faceCanonicalPoint).

// The LP service of a branching-point strategy.
class HighsComplBranchPointLp {
 public:
  virtual ~HighsComplBranchPointLp() {}
  // The node LP's last solve ended Optimal.
  virtual bool optimal() const = 0;
  // The node LP's cumulative work (LP work units), for work gates.
  virtual double effort() const = 0;
  // The minimiser of `cost` over the node LP's optimal face (see
  // HighsLpRelaxation::faceCanonicalPoint): false, `out` untouched, unless
  // the face LP solved Optimal and kept the node objective within tolerance.
  // The engine keeps the face-LP statistics.
  virtual bool faceOptimum(const std::vector<double>& cost,
                           double dual_tolerance,
                           std::vector<double>& out) = 0;
};

// What a strategy sees.  Model data is read through mipsolver (pairs,
// bounds, rows), read-only; solve_state is the strategy's own per-solve
// record (HighsMipSolverData::compl_branch_point_), shared by the concurrent
// searches of the parallel tree: hold solve_state.mutex while reading or
// writing it.
struct HighsComplBranchPointContext {
  const HighsMipSolver& mipsolver;
  // The node LP's column values.
  const std::vector<double>& node_point;
  const HighsDomain& localdom;
  // Tree depth of the node (HighsSearch::getCurrentDepth).
  HighsInt depth;
  // The search is a heuristic dive.
  bool in_heuristic;
  // nullptr when no LP service is available (unit tests).
  HighsComplBranchPointLp* lp;
  HighsComplBranchPointSolveState& solve_state;
  // The search's upper limit (HighsSearch::getUpperLimit): infinite while
  // the solve has neither an incumbent nor an objective cutoff set by the
  // user.
  double upper_limit;
};

// A strategy's answer.
struct HighsComplBranchPoint {
  // lambda-cleanup for a strategy point: kRun as for the node point; kSkip
  // no cleanup LP at all (no overlay incumbent, no infeasibility prune, no
  // cleaned duals).  Applies only while the strategy point is used; the
  // node point always runs the ordinary cleanup.
  enum class Cleanup { kRun, kSkip };
  // nullptr: the node point.  Else numCol entries owned by the strategy,
  // valid until its next prepare().
  const std::vector<double>* point = nullptr;
  // The strategy found no violated pair at `point` (the engine then tries it
  // as an incumbent and branches from the node point).
  bool resolves_all = false;
  Cleanup cleanup = Cleanup::kRun;
};

// What the engine did with a strategy point (statistics only).
enum class HighsComplBranchPointOutcome {
  kUsed,        // candidates were built from it
  kFallback,    // no branchable candidate there: node point used
  kIncumbent,   // a resolving point was accepted as incumbent
  kPruned,      // ... and the node was pruned by bound
};

class ComplementarityBranchingPointStrategy {
 public:
  virtual ~ComplementarityBranchingPointStrategy() {}
  virtual const char* name() const = 0;
  virtual HighsComplBranchPoint prepare(
      const HighsComplBranchPointContext& ctx) = 0;
  virtual void outcome(HighsComplBranchPointOutcome) {}
};

// Registry: name -> factory, the same rules as the policy registry (case-
// insensitive names, duplicates and the built-ins refused).  Built-ins:
//   "node"  the node LP point (the ordinary path; no auxiliary LP);
//   "face"  the face-canonical point at every pair-branching node outside
//           heuristic dives, lambda-cleanup skipped while it is used;
//   "auto"  decides once per solve, at the first tree branching, between
//           "node" and "face" (the selector rules are in the .cpp and in
//           branching_policies.md).
// One instance per HighsSearch, created with the policy's lifetime.
class ComplementarityBranchingPointRegistry {
 public:
  typedef std::function<
      std::unique_ptr<ComplementarityBranchingPointStrategy>()>
      Factory;
  static bool registerStrategy(const std::string& name,
                               const std::string& description,
                               Factory factory);
  static bool contains(const std::string& name);
  static std::unique_ptr<ComplementarityBranchingPointStrategy> create(
      const std::string& name);
  static std::vector<std::string> names();
  static std::string description(const std::string& name);
};

// The strategy the options select: mip_complementarity_branching_point when
// it names a registered strategy; when it is empty, "auto"; an unknown name
// resolves the same way as empty, with `unknown` set.
std::string complementarityBranchingPointName(const HighsOptions& options,
                                              bool* unknown = nullptr);

// Built-in name of an int rule (0..3); "max-product" for anything else.
const char* complementarityBranchingRuleName(HighsInt rule);
// The policy the options select (see SELECTION OF THE ACTIVE POLICY).  An
// unknown mip_complementarity_branching_policy resolves to the int rule's
// name; `unknown`, when given, is set in that case.
std::string complementarityBranchingPolicyName(const HighsOptions& options,
                                               bool* unknown = nullptr);
// Whether the root probe should seed pseudocosts for the selected policy.
bool complementarityBranchingSeedsPseudocost(const HighsOptions& options);
// Resolve the configured policy once at solve set-up: logs a warning for an
// unknown mip_complementarity_branching_policy or
// mip_complementarity_branching_point and returns the policy name that will
// be used.
std::string complementarityBranchingCheckOptions(const HighsOptions& options);

// Engine-side state a HighsSearch keeps for complementarity branching: the
// strategy and policy instances and reusable candidate buffers.  Not part of
// the policy interface.
struct HighsComplBranchingState {
  std::unique_ptr<ComplementarityBranchingPointStrategy> point_strategy;
  std::unique_ptr<ComplementarityBranchingPolicy> policy;
  std::vector<HighsComplBranchCandidate> candidates;
  std::vector<HighsComplBranchCandidate> promoted;
};

#endif
