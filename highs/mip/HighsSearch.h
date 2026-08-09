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
#include <queue>
#include <vector>

#include "mip/HighsConflictPool.h"
#include "mip/HighsDebugSol.h"
#include "mip/HighsDomain.h"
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

class HighsSearch {
 public:
  HighsMipWorker& mipworker;

  const HighsMipSolver& mipsolver;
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
  std::vector<HighsInt> inds;
  std::vector<double> vals;
  HighsInt depthoffset;
  bool inbranching;
  bool inheuristic;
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
    std::shared_ptr<const HighsBasis> nodeBasis;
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
    // Flat index of the COLUMN complementarity pair branched at this node
    // (-1 for integer, row-pair, or no branching).  Consumed by the
    // partner-pair branching priority (HBS_PARTNER_PRIORITY) when the CHILD
    // picks its own pair; deliberately NOT reset by the sibling flip in
    // backtrack() — both children descend from the same pair.  Plunge-local
    // by construction: it lives on the nodestack entry and dies with it.
    HighsInt compl_branched_pair;
    // Genuine 3-way complementarity branching (HBS_3WAY_BRANCH, default off).
    // A bounded lower-level variable y carries TWO pairs -- (y - lb) perp
    // lambda_lb and (ub - y) perp lambda_ub -- and complementarity for y is
    // the three-way disjunction {y = lb} u {y = ub} u {lambda_lb = 0 and
    // lambda_ub = 0}.  When this node branches 3-way, these fields describe
    // the SECOND-STAGE decision: the dual-zero child produced by the sibling
    // flip is, at the moment it is created, immediately configured as a
    // complementarity branch on the PARTNER pair and its first grandchild is
    // pushed, with no LP solve in between (see pushCompl3Stage2).  The three
    // leaves are then {y = lb}, {lambda_lb = 0, y = ub} and {lambda_lb = 0,
    // lambda_ub = 0} -- the 3-way disjunction, with the middle leaf validly
    // strengthened (y = ub with lb < ub forces lambda_lb = 0 anyway).
    // compl3_primal_col == -1 means "no 3-way plan" (always so with the flag
    // off, which is what makes the search byte-identical to base then).
    HighsInt compl3_primal_col;
    HighsInt compl3_dual_col;
    double compl3_primal_boundval;
    double compl3_primal_point;
    double compl3_dual_point;
    HighsBoundType compl3_primal_boundtype;
    uint8_t skipDepthCount;
    uint8_t opensubtrees;
    HighsInt localCutStart;

    NodeData(double parentlb = -kHighsInf, double parentestimate = -kHighsInf,
             std::shared_ptr<const HighsBasis> parentBasis = nullptr,
             std::shared_ptr<const StabilizerOrbits> stabilizerOrbits = nullptr)
        : lower_bound(parentlb),
          estimate(parentestimate),
          branching_point(0.0),
          lp_objective(-kHighsInf),
          other_child_lb(parentlb),
          nodeBasis(std::move(parentBasis)),
          stabilizerOrbits(std::move(stabilizerOrbits)),
          branchingdecision{0.0, -1, HighsBoundType::kLower},
          domgchgStackPos(-1),
          compl_sibling_col(-1),
          compl_sibling_branching_point(0.0),
          compl_branched_pair(-1),
          compl3_primal_col(-1),
          compl3_dual_col(-1),
          compl3_primal_boundval(0.0),
          compl3_primal_point(0.0),
          compl3_dual_point(0.0),
          compl3_primal_boundtype(HighsBoundType::kLower),
          skipDepthCount(0),
          opensubtrees(2),
          localCutStart(0) {}
  };

  enum ReliableFlags {
    kUpReliable = 1,
    kDownReliable = 2,
    kReliable = kDownReliable | kUpReliable,
  };

  std::vector<double> subrootsol;
  std::vector<NodeData> nodestack;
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

  // Second stage of a 3-way complementarity branch (HBS_3WAY_BRANCH).
  // Captured from the parent NodeData at sibling-flip time, i.e. BEFORE the
  // dual-zero child is pushed onto nodestack (emplace_back invalidates the
  // `currnode` reference the three backtrack paths hold).
  struct Compl3Plan {
    HighsInt primal_col = -1;
    HighsInt dual_col = -1;
    double primal_boundval = 0.0;
    double primal_point = 0.0;
    double dual_point = 0.0;
    HighsBoundType primal_boundtype = HighsBoundType::kLower;
    bool active() const { return primal_col != -1; }
  };

  // Capture (and consume) `node`'s 3-way plan.  One-shot: the plan is cleared
  // on the node so a later visit can never re-apply it.
  Compl3Plan takeCompl3Plan(NodeData& node) const;

  // Install `plan` on the node currently on top of nodestack (the dual-zero
  // child) and push its first grandchild.  Re-validates the plan against the
  // CURRENT local domain -- the dual-zero fix has been propagated since the
  // plan was made, so either side of the partner disjunction may have become
  // a no-op -- and does nothing (leaving an ordinary 2-child node) if it no
  // longer strictly tightens.
  void pushCompl3Stage2(const Compl3Plan& plan);

 public:
  HighsSearch(HighsMipWorker& mipworker, HighsPseudocost& pseudocost);

  void setRINSNeighbourhood(const std::vector<double>& basesol,
                            const std::vector<double>& relaxsol);

  void setRENSNeighbourhood(const std::vector<double>& lpsol);

  double getCutoffBound() const;

  void setLpRelaxation(HighsLpRelaxation* lp) { this->lp = lp; }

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

  void addBoundExceedingConflict();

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

  void openNodesToQueue(HighsNodeQueue& nodequeue);

  void currentNodeToQueue(HighsNodeQueue& nodequeue);

  void flushStatistics(HighsMipSolver& mipsolver);

  void installNode(HighsNodeQueue::OpenNode&& node);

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

  bool addIncumbent(const std::vector<double>& sol, double solobj,
                    const int solution_source,
                    const bool print_display_line = true);
};

#endif
