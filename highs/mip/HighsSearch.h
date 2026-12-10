/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef HIGHS_SEARCH_H_
#define HIGHS_SEARCH_H_

#include <cstdint>
#include <memory>
#include <queue>
#include <vector>

#include "mip/HighsConflictPool.h"
#include "mip/HighsDebugSol.h"
#include "mip/HighsDomain.h"
#include "beers/mip/HighsLambdaCleanup.h"
#include "beers/mip/HighsLambdaProbe.h"
#include "beers/node/node_relaxation.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolver.h"
#include "mip/HighsMipWorker.h"
#include "mip/HighsNodeQueue.h"
#include "mip/HighsPseudocost.h"
#include "mip/HighsSeparation.h"
#include "presolve/HighsSymmetry.h"
#include "util/HighsHash.h"

class HighsMipSolver;
class HighsMipWorker;
class HighsImplications;
class HighsCliqueTable;
struct HighsComplBranchingState;
struct HighsComplBranchCandidate;

class HighsSearch {
 public:
  HighsMipWorker& mipworker;

  const HighsMipSolver& mipsolver;
  // The joint LP of the node relaxation (relaxation_->jointLp()), kept in
  // step with relaxation_ by setRelaxation.
  HighsLpRelaxation* lp;
  HighsDomain localdom;
  HighsPseudocost& pseudocost;
  HighsRandom random;
  int64_t nnodes;
  int64_t nleaves;
  int64_t lpiterations;
  int64_t heurlpiterations;
  int64_t sblpiterations;
  double upper_limit;
  HighsCDouble treeweight;
  HighsInt depthoffset;
  bool inbranching;
  bool inheuristic;
  // MipSolutionSource of this search's incumbents while inheuristic.  Not
  // initialised here: the enum lives in HighsMipSolverData.h, which includes
  // THIS header, so the constant is not visible at this point.  Set to
  // kSolutionSourceHeuristic in the constructor.
  int heuristic_source;
  bool countTreeWeight;

 public:
  enum class ChildSelectionRule {
    kUp,
    kDown,
    kRootSol,
    kObj,
    kRandom,
    kBestCost,
    kWorstCost,
    kDisjunction,
    kHybridInferenceCost,
  };

  enum class NodeResult {
    kBoundExceeding,
    kDomainInfeasible,
    kLpInfeasible,
    kBranched,
    kSubOptimal,
    kOpen,
  };

 private:
  ChildSelectionRule childselrule;

  struct NodeData {
    double lower_bound;
    double estimate;
    double branching_point;
    // we store the lp objective separately to the lower bound since the lower
    // bound could be above the LP objective when cuts age out or below when the
    // LP is unscaled dual infeasible and it is not set. We still want to use
    // the objective for pseudocost updates and tiebreaking of best bound node
    // selection
    double lp_objective;
    double other_child_lb;
    beers::NodeStartHandle nodeStart;
    std::shared_ptr<const StabilizerOrbits> stabilizerOrbits;
    HighsDomainChange branchingdecision;
    HighsInt domgchgStackPos;
    // For complementarity branching: index of the second (sibling) column to
    // fix in the second child (-1 for regular integer branching).
    HighsInt compl_sibling_col;
    // LP value of the sibling column at branch time (needed for pseudocost
    // update of the second child — branching_point would otherwise be 0.0
    // matching boundval, causing the observation to be skipped).
    double compl_sibling_branching_point;
    uint8_t skipDepthCount;
    uint8_t opensubtrees;
    // The start the open second child will ask for (keepStart at
    // branching; handed to the queued node, or released when popped).
    LpStartTag kept;

    NodeData(double parentlb = -kHighsInf, double parentestimate = -kHighsInf,
             beers::NodeStartHandle parentStart = {},
             std::shared_ptr<const StabilizerOrbits> stabilizerOrbits = nullptr)
        : lower_bound(parentlb),
          estimate(parentestimate),
          branching_point(0.0),
          lp_objective(-kHighsInf),
          other_child_lb(parentlb),
          nodeStart(std::move(parentStart)),
          stabilizerOrbits(std::move(stabilizerOrbits)),
          branchingdecision{0.0, -1, HighsBoundType::kLower},
          domgchgStackPos(-1),
          compl_sibling_col(-1),
          compl_sibling_branching_point(0.0),
          skipDepthCount(0),
          opensubtrees(2) {}
  };

  enum ReliableFlags {
    kUpReliable = 1,
    kDownReliable = 2,
    kReliable = kDownReliable | kUpReliable,
  };

  std::vector<double> subrootsol;
  std::vector<NodeData> nodestack;
  // What computes the relaxation of this search's nodes
  // (beers/node/node_relaxation.h).
  std::unique_ptr<beers::NodeRelaxation> relaxation_;
  // Node LP iteration count at the start of the current node's evaluation
  // (not reset by a lambda-probe re-evaluation); -1 before the first.
  int64_t nodeEvalIters0_ = -1;
  // lambda-side node probing (bilevel_lambda_probing): this search's skip state.
  HighsLambdaProbeWorker lambdaProbeWorker_;
  // Complementarity pair branching (beers/mip/HighsComplementarityBranching.h):
  // this search's policy instance and candidate buffers, created on the
  // first pair branch.  shared_ptr only because the type is incomplete here.
  std::shared_ptr<HighsComplBranchingState> complBranching_;
  // Pairs (numComplementarityPairs() indices) violated in the ORIGINAL space
  // by the current node's LP point, filled by evaluateNode when a leaf that
  // passed the presolved complementarity test was rejected after postsolve.
  // complementarityBranch branches on them when the presolved test finds no
  // candidate, so the leaf is not pruned with its point (issue #36).
  std::vector<HighsInt> rejectedLeafPairs_;
  // Set by evaluateNode on a rejected leaf: the next evaluation of the same
  // node re-solves its LP once at a tighter primal feasibility tolerance.
  bool tightLeafRetry_ = false;
  // Set by evaluateNode on an accepted leaf that cannot close its node
  // because its point does not attain the node's valid bound: branch()
  // recovers the node instead of branching on it.
  bool leafNeedsRecovery_ = false;
  // True while recoverWithJointRelaxation evaluates and branches the node.
  bool recoveryEvaluation_ = false;
  // One upper limit per node evaluation (issue #155).  In the asynchronous
  // tree the shared limits another worker publishes are read once, at the
  // start of evaluateNode, and getUpperLimit / getOptimalityLimit use these
  // copies until it returns: the node's solve, its prune, its reductions
  // and its conflicts all see one limit.  This worker's own copies stay
  // live, so an incumbent the evaluation itself installs tightens every
  // later read at once.  Off at -j 1 and in the barrier loop, where the
  // limits cannot change from outside during an evaluation.
  bool evalLimitsPinned_ = false;
  double evalSharedUpperLimit_ = kHighsInf;
  double evalSharedOptimalityLimit_ = kHighsInf;

  // Engine side of complementarity pair branching, defined in
  // HighsComplementarityBranching.cpp.  complementarityBranch returns true
  // iff it pruned the node (`result` set); otherwise the node either carries
  // a pair branching decision or none was possible.
  bool complementarityBranch(NodeData& currnode, double childLb,
                             NodeResult& result);
  // A node without an LP verdict and without a violated pair: sets a pair
  // branching decision on the first pair whose two children both strictly
  // tighten the local domain, with no pseudocost observation.  Returns false
  // when no pair is left open.
  bool branchOnOpenPair(NodeData& currnode, double childLb);
  // Sets the pair branching decision of `pick` on the node (primal-tight
  // child first; openComplementaritySibling makes the dual-zero child).
  void applyPairBranching(NodeData& currnode,
                          const HighsComplBranchCandidate& pick,
                          double childLb);
  // Turn a complementarity node's remaining child into the sibling child
  // (dual column fixed to 0).  Returns false for any other node.
  bool openComplementaritySibling(NodeData& currnode);
  // Rejected-leaf branching (issue #36): filters rejectedLeafPairs_ in place
  // to pairs whose two children both strictly tighten the local domain at
  // the leaf point `sol`.
  void filterBranchableRejectedPairs(const std::vector<double>& sol);
  // The point a leaf claim may use: the outcome's own when its lambda is
  // joint feasible, else the point with its lambda re-derived at the fixed
  // primal part (completedLeaf_), or nullptr when no completion exists.
  // `objective` receives the returned point's objective.
  const std::vector<double>* completeLeafLambda(
      const beers::NodeSolveOutcome& outcome, double& objective);
  // Hands the local domain to the relaxation (syncDomain) and clears the
  // domain's changed-column and changed-row lists: the relaxation has seen
  // every bound in them.
  void syncRelaxation();
  // The all-fixed fresh LP of the node: model rows, local column and row
  // bounds.
  void loadNodeLp(HighsLpRelaxation& lpCopy) const;
  // Recovery with a temporary default relaxation: evaluates (and, if it
  // stays open, branches) the node with a fresh joint LP.
  NodeResult recoverWithJointRelaxation();
  // Lambda completion of leaf points (completeLeafLambda), created at its
  // first use: the elastic clean-up LP of this search.
  std::unique_ptr<HighsLambdaCleanupWorker> completionWorker_;
  std::vector<double> completedLeaf_;

 private:
  StabilizerOrbitWorkspace stabilizerOrbitWorkspace;
  HighsHashTable<HighsInt, int> reliableatnode;

  int branchingVarReliableAtNodeFlags(HighsInt col) const {
    auto it = reliableatnode.find(col);
    if (it == nullptr) return 0;
    return *it;
  }

  bool branchingVarReliableAtNode(HighsInt col) const {
    auto it = reliableatnode.find(col);
    if (it == nullptr || *it != kReliable) return false;

    return true;
  }

  void markBranchingVarUpReliableAtNode(HighsInt col) {
    reliableatnode[col] |= kUpReliable;
  }

  void markBranchingVarDownReliableAtNode(HighsInt col) {
    reliableatnode[col] |= kDownReliable;
  }

  bool orbitsValidInChildNode(const HighsDomainChange& branchChg) const;

 public:
  HighsSearch(HighsMipWorker& mipworker, HighsPseudocost& pseudocost);

  void setRINSNeighbourhood(const std::vector<double>& basesol,
                            const std::vector<double>& relaxsol);

  void setRENSNeighbourhood(const std::vector<double>& lpsol);

  double getCutoffBound() const;

  // Installs the node relaxation; `lp` follows its joint LP.
  void setRelaxation(std::unique_ptr<beers::NodeRelaxation> relaxation);

  // Installs the default node relaxation over `lp` (not owned).
  void setLpRelaxation(HighsLpRelaxation* lp);

  beers::NodeRelaxation& relaxation() { return *relaxation_; }

  double checkSol(const std::vector<double>& sol, bool& integerfeasible) const;

  void createNewNode();

  void cutoffNode();

  void branchDownwards(HighsInt col, double newub, double branchpoint);

  void branchUpwards(HighsInt col, double newlb, double branchpoint);

  void setMinReliable(HighsInt minreliable);

  void setHeuristic(bool inheuristic) {
    this->inheuristic = inheuristic;
    if (inheuristic) childselrule = ChildSelectionRule::kHybridInferenceCost;
  }

  // Which source letter this search's incumbents carry while inheuristic.
  // Default kSolutionSourceHeuristic ("H", upstream's generic heuristic
  // source); a named bilevel lane that publishes through a dive sets its own
  // so the tree table and log parsers can attribute the point.  Only read on
  // the inheuristic branches -- a tree search keeps Branching/EvaluateNode.
  void setHeuristicSource(int source) { heuristic_source = source; }
  int getHeuristicSource() const { return heuristic_source; }

  void addBoundExceedingConflict();

  // The node's domain, pools and limit for a conflict of the relaxation.
  beers::ConflictContext conflictContext();

  void resetLocalDomain();

  int64_t getHeuristicLpIterations() const;

  int64_t getTotalLpIterations() const;

  int64_t getLocalLpIterations() const;

  int64_t& getLocalNodes();

  int64_t& getLocalLeaves();

  int64_t getStrongBranchingLpIterations() const;

  bool hasNode() const { return !nodestack.empty(); }

  bool currentNodePruned() const { return nodestack.back().opensubtrees == 0; }

  double getCurrentEstimate() const { return nodestack.back().estimate; }

  double getCurrentLowerBound() const { return nodestack.back().lower_bound; }

  HighsInt getCurrentDepth() const { return nodestack.size() + depthoffset; }

  // With `abandoned` set (pair models), the limits are checked while the
  // stack is queued, and once one is hit the rest is dropped: `abandoned`
  // receives their count and the return value their smallest lower bound
  // (kHighsInf if nothing was dropped).  See abandonOpenNodes for why.
  double openNodesToQueue(HighsNodeQueue& nodequeue,
                          int64_t* abandoned = nullptr);

  // Limit stop: drop the open subtrees on the node stack instead of queueing
  // them, and return the smallest lower bound among them (kHighsInf if none);
  // `num_open` receives their count.  See the definition for why.
  double abandonOpenNodes(int64_t& num_open);

  void currentNodeToQueue(HighsNodeQueue& nodequeue);

  // Queue the node the local domain describes: the local stack goes into
  // the queue's path tree (queuePathCache_ remembers the segments of the
  // current stack).
  double queueLocalNode(HighsNodeQueue& nodequeue, double lower_bound,
                        double estimate, HighsInt depth,
                        const LpStartTag& start);
  HighsNodeQueue::PathCache queuePathCache_;
  // branchings of the local stack this search cannot backtrack: those of the
  // node it installed (HighsNodeQueue::emplaceLocalNode's units)
  HighsInt queueFrozenBranchings_ = 0;

  void flushStatistics(HighsMipSolver& mipsolver);

  void installNode(HighsNodeQueue::OpenNode&& node);

  // The start tag of a node set aside with this basis (its parent's): the
  // parent's kept tag when the node is the parent's second child, else a
  // new keep of the basis.
  LpStartTag queuedStart(const LpBasis* basis, NodeData* parent);
  void releaseKept(NodeData& node);

  void addInfeasibleConflict();

  HighsInt selectBranchingCandidate(int64_t maxSbIters, double& downNodeLb,
                                    double& upNodeLb);

  void evalUnreliableBranchCands();

  const NodeData* getParentNodeData() const;

  NodeResult evaluateNode();

  NodeResult branch();

  /// backtrack one level in DFS manner
  bool backtrack(bool recoverBasis = true);

  /// backtrack an unspecified amount of depth level until the next
  /// node that seems worthwhile to continue the plunge. Put unpromising nodes
  /// to the node queue
  bool backtrackPlunge(HighsNodeQueue& nodequeue);

  /// for heuristics. Will discard nodes above targetDepth regardless of their
  /// status
  bool backtrackUntilDepth(HighsInt targetDepth);

  void printDisplayLine(char first, bool header = false);

  NodeResult dive(int64_t nodeLim = std::numeric_limits<int64_t>::max());

  HighsDomain& getLocalDomain() { return localdom; }

  const HighsDomain& getLocalDomain() const { return localdom; }

  HighsPseudocost& getPseudoCost() { return pseudocost; }

  const HighsPseudocost& getPseudoCost() const { return pseudocost; }

  void solveDepthFirst(int64_t maxbacktracks = 1);

  double getFeasTol() const;
  double getUpperLimit() const;
  double getEpsilon() const;
  double getOptimalityLimit() const;

  const std::vector<double>& getRootLpSol() const;
  const std::vector<HighsInt>& getIntegralCols() const;

  HighsDomain& getDomain() const;
  HighsConflictPool& getConflictPool() const;
  HighsCutPool& getCutPool() const;

  const HighsNodeQueue& getNodeQueue() const;

  bool checkLimits(int64_t nodeOffset = 0) const;

  bool checkLocalLimits() const;

  HighsSymmetries& getSymmetries() const;

  // `rejected`: set to true iff the point was rejected by the
  // original-space check (HighsMipSolverData::transformNewIntegerFeasibleSolution).
  bool addIncumbent(const std::vector<double>& sol, double solobj,
                    const int solution_source,
                    const bool print_display_line = true,
                    bool* rejected = nullptr);
};

#endif
