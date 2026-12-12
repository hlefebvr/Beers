/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Node-relaxation interface of the Beers solver                      */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file node/node_relaxation.h
 * @brief The seam between the tree search and whatever computes the
 * relaxation of a tree node.
 *
 * One instance per HighsSearch.  The root node (root LP, root cuts, root
 * probing, root heuristics) does not go through this interface.
 */
#ifndef BEERS_NODE_NODE_RELAXATION_H_
#define BEERS_NODE_NODE_RELAXATION_H_

#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

#include "util/HighsInt.h"

class HighsConflictPool;
class HighsCutPool;
struct HighsCutSet;
class HighsDomain;
class HighsLpRelaxation;
class HighsMipWorker;
class HighsPseudocost;

namespace beers {

namespace mip {
struct ComplementarityPairValue;
}  // namespace mip

// The outcome of a node solve.  Mirrors the joint LP's status one to one.
enum class NodeSolveStatus : uint8_t {
  kNotSolved,       // nothing usable: not run, error, iteration limit
  kOptimal,         // primal and dual feasible
  kPrimalFeasible,  // solved; the point is primal feasible, the bound is not
                    // certified
  kDualFeasible,    // solved; the bound is certified, the point violates the
                    // primal tolerance
  kNeither,         // solved in scaled space only
  kInfeasible,      // infeasible, or the bound passed the cutoff
                    // (NodeSolveOutcome::cutoff_reached)
  kUnbounded,
};

// A point the search may branch on and read values from.
inline bool solved(NodeSolveStatus s) {
  return s == NodeSolveStatus::kOptimal ||
         s == NodeSolveStatus::kPrimalFeasible ||
         s == NodeSolveStatus::kDualFeasible || s == NodeSolveStatus::kNeither;
}
inline bool primalFeasible(NodeSolveStatus s) {
  return s == NodeSolveStatus::kOptimal ||
         s == NodeSolveStatus::kPrimalFeasible;
}
inline bool dualFeasible(NodeSolveStatus s) {
  return s == NodeSolveStatus::kOptimal || s == NodeSolveStatus::kDualFeasible;
}

// What the point's entries on the lower-level dual columns (lambda) mean.
enum class DualMeaning : uint8_t {
  kAbsent,         // they carry no information
  kPartial,        // they satisfy the implementation's own lambda system;
                   // feasibility for the joint rows is not claimed
  kJointFeasible,  // the whole point satisfies every model row and every
                   // cut row the implementation holds, within feastol
};

// Which pool cut rows an implementation takes (acceptCuts).
enum class CutRowSupport : uint8_t {
  kNone,                // none: the pools are not separated for it
  kWithoutDualColumns,  // no dual columns; currently all nonempty rows refused
  kAll,
};

struct NodeSolveRequest {
  // Column and row bounds of the node.  The domain's changed-column and
  // changed-row lists name the bounds changed since the last syncDomain or
  // evaluate; the search clears them once the solve returns.
  HighsDomain& localdom;
  // Objective limit: the solve may stop once its bound passes it.  The
  // upper limit of the node's evaluation: the search prunes the node, and
  // hands DualReductionContext and ConflictContext, with this same value,
  // unless the evaluation installs an incumbent of its own after the solve,
  // which only lowers it.  An incumbent another worker of the parallel tree
  // publishes meanwhile is not seen before the next evaluation.
  double cutoff;
  // > 0: solve at this primal feasibility tolerance (the tolerance retry of
  // a leaf the original-space check rejected); 0: the implementation's own.
  // An implementation may ignore it.
  double primal_tolerance;
  // A tree node, not a node of a heuristic dive (instrumentation only).
  bool tree_trace;
};

struct NodeSolveOutcome {
  NodeSolveStatus status = NodeSolveStatus::kNotSolved;
  // kInfeasible because the bound passed the cutoff.
  bool cutoff_reached = false;
  // The solve was stopped by a work deadline (heuristic dives only).
  bool interrupted = false;
  // Relaxation objective of `point`; feeds the pseudocosts and the estimate.
  double objective = -1e300;
  // A lower bound on every point of the node's subproblem with an objective
  // below the cutoff, from any relaxation; it may be weaker than the joint
  // LP's.  Unusable unless bound_valid: it then prunes and bounds the node.
  bool bound_valid = false;
  double bound = -1e300;
  // No point of the relaxation is better than `point` (objective <= bound
  // within tolerance): only then may a leaf close the node.
  bool point_attains_bound = false;
  DualMeaning duals = DualMeaning::kAbsent;
  // The point, one value per column.  Non-null whenever solved(status).
  const std::vector<double>* point = nullptr;
  // Integral columns fractional at the point, with the semantics of
  // HighsLpRelaxation::getFractionalIntegers.  Non-null whenever
  // solved(status) for an outcome of evaluate (a trial outcome may leave it
  // nullptr).
  const std::vector<std::pair<HighsInt, double>>* fractional = nullptr;
  // Simplex iterations and LP work units of this solve.
  int64_t iterations = 0;
  double work = 0.0;
};

// Strong branching: trial solves of the node under tentative bound changes.
// The destructor restores the node's own state.  A trial never changes the
// node's outcome, except that its `point` may show a trial's values while
// the session is open (the destructor restores it).  boundConflict and
// infeasibilityConflict called while the session is open refer to its last
// trial solve.
//
// What the search reads from a trial's outcome, and what each field
// licenses:
//   status          solved(): the point is read (below).  kInfeasible: the
//                   child has no point better than the cutoff; it is
//                   pruned, with infeasibilityConflict.  Any other status:
//                   no information about the child.
//   point           when solved(): priced by the search with the model
//                   costs; that objective scores the candidate (pseudocosts,
//                   strong-branching scores) and nothing else.  When also
//                   primalFeasible() and integral, the point is offered as
//                   an incumbent, which the search certifies itself.
//   bound_valid,    a valid lower bound on the child (as
//   bound           NodeSolveOutcome::bound): it bounds the child and prunes
//                   it once it passes the optimality limit, with
//                   boundConflict.  Without bound_valid a point priced
//                   above the cutoff only asks for boundConflict; the child
//                   is pruned only if that conflict makes its domain
//                   infeasible.
//   point_attains_  with bound_valid: the point's objective as the search
//   bound           prices it is the child's bound (bound is not read).
//   iterations      strong-branching iterations of the search.
// Not read: objective, cutoff_reached, interrupted, duals, fractional
// (may be nullptr), work.
class TrialSession {
 public:
  virtual ~TrialSession() = default;
  // Solve the relaxation of the node under `localdom` (the node's domain
  // with one trial bound change).  The outcome stays valid until the next
  // solve or the session's destruction.
  virtual const NodeSolveOutcome& solve(HighsDomain& localdom) = 0;
};

// The node's domain and pools for the reductions that read the relaxation's
// duals (reduced-cost fixing and tightening).
struct DualReductionContext {
  HighsDomain& localdom;
  HighsDomain& globaldom;
  HighsConflictPool& conflictpool;
  HighsPseudocost& pseudocost;
  // The evaluation's upper limit (NodeSolveRequest::cutoff, or lower after
  // an incumbent the evaluation installed); kHighsInf: no incumbent yet.
  double upper_limit;
  bool in_heuristic;
};

// The node's domain and pools for a conflict from a proof of the last solve.
struct ConflictContext {
  HighsDomain& localdom;
  HighsDomain& globaldom;
  HighsConflictPool& conflictpool;
  HighsPseudocost& pseudocost;
  HighsCutPool& cutpool;
  // Inside the node's evaluation, its upper limit (as in
  // DualReductionContext); from the branching (trial solves, pair-branching
  // prunes), the limit at that moment.
  double upper_limit;
};

// The lambda the pair branching ranks its candidates with.
struct BranchingDualRequest {
  const HighsDomain& localdom;
  // The point the candidates are built from: the node's, or the branching
  // point strategy's.
  const std::vector<double>& point;
};

struct BranchingDuals {
  enum class Verdict : uint8_t {
    kNone,    // no ranking lambda; the policy ranks on the point alone
    kRanked,  // per_pair is filled
    // No lambda completion better than the cutoff exists in the subtree:
    // the node is pruned as bound-exceeding, never as infeasible and never
    // with a conflict.  Only an implementation whose lambda system is the
    // exact dual-completion system of the subtree under the local bounds
    // may return it.
    kPruneBoundExceeding,
  };
  Verdict verdict = Verdict::kNone;
  // kRanked: the ranking lambda of every pair, by flat pair index.
  const std::vector<double>* per_pair = nullptr;
  // Optional, valid until the next call: the pair values at (point,
  // localdom), bitwise equal to HighsMipSolverData::complementarityPairValue
  // with the local domain, and one byte per pair, nonzero exactly when the
  // pair passes the branching candidate test.
  const std::vector<mip::ComplementarityPairValue>* pair_values = nullptr;
  const uint8_t* candidate_flags = nullptr;
};

// The warm start a node keeps for its subtree, opaque to the search.
// `kind` is the address of a tag of the implementation that made it; an
// instance ignores a handle of another kind.
struct NodeStartHandle {
  std::shared_ptr<const void> state;
  const void* kind = nullptr;
  explicit operator bool() const { return state != nullptr; }
};

// What an instance is built for.
struct NodeRelaxationSetup {
  // The worker whose search the instance serves: the MIP solver, the pools,
  // the worker's global domain and pseudocosts.  A clone for a new worker
  // of the parallel tree is made while that worker is being constructed:
  // the clone must not read it before its first call.  A factory is called
  // on a complete worker.
  HighsMipWorker& worker;
  // The worker's joint LP (mipdata->lps[k]); the default wraps it, others
  // may ignore it.  Never owned by the instance.
  HighsLpRelaxation* joint_lp;
  // The MIP's restart count at creation: every restart builds new instances
  // from the new root.
  int64_t root_generation;
};

class NodeRelaxation {
 public:
  virtual ~NodeRelaxation() = default;

  // The name the implementation is registered under.
  virtual const char* name() const = 0;

  // ---- domain and limits ----
  // Take over the changed bounds of `localdom`: its changed-column and
  // changed-row lists name the bounds changed since the last syncDomain or
  // evaluate.  The search clears both lists once the call returns, so an
  // implementation may read them or the full bounds, and need not clear
  // them.
  virtual void syncDomain(HighsDomain& localdom) = 0;
  virtual void resetToGlobalDomain(const HighsDomain& globaldom) = 0;
  virtual void setCutoff(double cutoff) = 0;

  // ---- solve ----
  // Solve the node relaxation.
  //
  // The outcome (also returned by lastOutcome()) and the vectors behind its
  // point and fractional pointers stay valid and unchanged until the next
  // evaluate or resetToGlobalDomain.  The search reads them across every
  // other call, so these must leave them untouched: syncDomain, setCutoff,
  // commitSolve, setStart, restoreStart, refreshStartAfterSeparation,
  // acceptCuts, setIterationLimit, reduceDomainWithDuals, boundConflict,
  // infeasibilityConflict, branchingDuals, overlayBranchingDuals,
  // noteBranchingSelection and the const calls.  The one exception is a
  // trial session (TrialSession): while it is open, `point` may show a
  // trial's values, and its destructor restores them.  With a joint LP the
  // driver's node separation re-solves jointLp() between two evaluations;
  // the search evaluates the node again before it reads the outcome.
  virtual const NodeSolveOutcome& evaluate(const NodeSolveRequest& request) = 0;
  virtual const NodeSolveOutcome& lastOutcome() const = 0;
  // The search accepted the last solved outcome as the node's evaluation:
  // the implementation's housekeeping, and the start the node keeps.
  virtual NodeStartHandle commitSolve() = 0;

  // ---- starts ----
  // Use `start` for the next solve; with `only_if_consistent`, only if it
  // still fits the current relaxation.
  virtual void setStart(const NodeStartHandle& start, bool only_if_consistent) {}
  // Restore the start set last.
  virtual void restoreStart() {}
  // After node separation: keep a start that fits the separated relaxation.
  virtual void refreshStartAfterSeparation() {}

  // ---- cut rows ----
  // Fixed for the instance's lifetime.
  virtual CutRowSupport cutRowSupport() const { return CutRowSupport::kNone; }
  // Rows the pools separated at the last point, globally valid, already
  // filtered by cutRowSupport().  Each row arrives with one in-LP reference
  // of its pool (HighsCutPool::separate takes it): a kept row's reference
  // is the implementation's to release (HighsCutPool::lpCutRemoved) when it
  // drops the row; a row it does not keep must be released here.
  virtual void acceptCuts(HighsCutSet& cuts) {}

  // ---- optional; the defaults do nothing ----
  // Stop node solves after `limit` simplex iterations (kHighsIInf: none).
  virtual void setIterationLimit(HighsInt limit) {}
  // Reduced costs that certify the last outcome's bound, or nullptr.
  virtual const std::vector<double>* reducedCosts() const { return nullptr; }
  // How degenerate the last solve was (1 = not; >= 10 turns strong branching
  // off at the node).
  virtual double degeneracyFactor(const HighsDomain& localdom) const {
    return 1.0;
  }
  // Tighten the node's domain from the duals of the last solve.  May add
  // only bound changes valid for every point of the node better than the
  // upper limit, and may mark the domain infeasible when it proves that no
  // such point exists (the search then closes the node as infeasible).
  virtual void reduceDomainWithDuals(const DualReductionContext& context) {}
  // A conflict from the proof that the last solve's bound exceeds the upper
  // limit, and one from the proof of its infeasibility.  Only globally
  // valid cuts and conflicts may enter the pools.
  virtual void boundConflict(const ConflictContext& context) {}
  virtual void infeasibilityConflict(const ConflictContext& context) {}
  // Trial solves for strong branching, or nullptr: the search then branches
  // on pseudocosts alone at the node.
  virtual std::unique_ptr<TrialSession> openTrials() { return nullptr; }

  // ---- branching lambda ----
  virtual BranchingDuals branchingDuals(const BranchingDualRequest& request) {
    return {};
  }
  // After kRanked: write the ranking lambda's completion into `point`
  // (an incumbent candidate the search certifies); false if there is none.
  virtual bool overlayBranchingDuals(std::vector<double>& point) {
    return false;
  }
  // The policy's pick differed from the pick without the ranking lambda.
  virtual void noteBranchingSelection(bool ranking_changed_pick) {}

  // ---- clocks ----
  // Monotone LP work units of every node solve of this instance.
  virtual double cumulativeWork() const = 0;
  // Average simplex iterations per solve (sizes the iteration limit).
  virtual double averageSolveIterations() const { return 0.0; }

  // ---- lifetime ----
  // A new instance for another search of the same root generation: a new
  // worker of the parallel tree, or the search of this worker recreated.
  // It may share immutable root data with *this, never mutable state.
  virtual std::unique_ptr<NodeRelaxation> clone(
      const NodeRelaxationSetup& setup) const = 0;

  // The joint LP over (x, y, lambda, slacks) and the cut rows when the
  // implementation solves it at every node, else nullptr.  When non-null it
  // must be setup.joint_lp, the worker's joint LP: the driver separates
  // that LP at the node and runs the stock tree heuristics from its point,
  // and treats any other pointer as nullptr (pool-only separation through
  // acceptCuts, no stock heuristics).  The branching-point strategy's LP
  // service works on the returned LP.
  virtual HighsLpRelaxation* jointLp() { return nullptr; }
};

}  // namespace beers

#endif
