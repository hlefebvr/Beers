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

class HighsDomain;
class HighsLpRelaxation;

namespace beers {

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

struct NodeSolveRequest {
  // Column and row bounds of the node.  The solve consumes (clears) the
  // domain's changed-column and changed-row lists.
  HighsDomain& localdom;
  // Objective limit: the solve may stop once its bound passes it.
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
  // The point, one value per column; valid while the outcome is.
  const std::vector<double>* point = nullptr;
  // Integral columns fractional at the point, with the semantics of
  // HighsLpRelaxation::getFractionalIntegers.
  const std::vector<std::pair<HighsInt, double>>* fractional = nullptr;
  // Simplex iterations and LP work units of this solve.
  int64_t iterations = 0;
  double work = 0.0;
};

// The warm start a node keeps for its subtree, opaque to the search.
// `kind` is the address of a tag of the implementation that made it; an
// instance ignores a handle of another kind.
struct NodeStartHandle {
  std::shared_ptr<const void> state;
  const void* kind = nullptr;
  explicit operator bool() const { return state != nullptr; }
};

class NodeRelaxation {
 public:
  virtual ~NodeRelaxation() = default;

  // The name the implementation is registered under.
  virtual const char* name() const = 0;

  // ---- domain and limits ----
  // Take over the changed bounds of `localdom`; must clear its
  // changed-column and changed-row lists.
  virtual void syncDomain(HighsDomain& localdom) = 0;
  virtual void resetToGlobalDomain(const HighsDomain& globaldom) = 0;
  virtual void setCutoff(double cutoff) = 0;

  // ---- solve ----
  // Solve the node relaxation.  The outcome stays valid until the next
  // non-const call.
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

  // ---- clocks ----
  // Monotone LP work units of every node solve of this instance.
  virtual double cumulativeWork() const = 0;

  // The joint LP over (x, y, lambda, slacks) and the cut rows when the
  // implementation solves it at every node, else nullptr.
  virtual HighsLpRelaxation* jointLp() { return nullptr; }
};

}  // namespace beers

#endif
