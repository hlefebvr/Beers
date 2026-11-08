/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef HIGHS_NODE_QUEUE_H_
#define HIGHS_NODE_QUEUE_H_

#include <cassert>
#include <cmath>
#include <cstddef>
#include <functional>
#include <memory>
#include <queue>
#include <set>
#include <vector>

#include "lp_data/HConst.h"
#include "mip/HighsDomainChange.h"
#include "util/HighsCDouble.h"
#include "util/HighsRbTree.h"

class HighsDomain;
class HighsLpRelaxation;

class HighsNodeQueue {
 public:
  // Open nodes by the bound one of their stacked domain changes puts on a
  // column side (lower side: a lower bound on the column, upper side: an
  // upper bound), one key per node and side -- a queued stack holds only the
  // last change of each column side.  A side keeps its keys unordered: an
  // insert is a push, an erase a swap-remove that fixes the moved key's
  // link, where an ordered (value, node) set paid a red-black-tree search
  // over nodes scattered on the heap for every key of every queued node
  // (hundreds to thousands per node on wide models).  No query depends on
  // the order of the keys: the global-bound prune collects node ids into an
  // ordered set, the counts are sizes, the extreme keys break value ties by
  // node as the ordered set did (this only shows for the sign of zero), and
  // sortedUpNodes / sortedDownNodes sort.  Per side the queue also keeps a
  // bound on the value at the prune end (lower side: >= every value, upper
  // side: <= every value; exact after a scan, widened by inserts, left
  // alone by erases) for the per-round prune's exit test, and the exact key
  // at the other end, which the global-bound deduction reads, rescanned
  // only after the key that held it was erased.
  struct BoundKey {
    double val;
    int64_t node;
    HighsInt link;  // index of the domain change in the node's stack
  };
  struct ExtremeKey {
    double val = 0.0;
    int64_t node = -1;
    bool valid = false;
  };

  struct OpenNode {
    std::vector<HighsDomainChange> domchgstack;
    std::vector<HighsInt> branchings;
    std::vector<HighsInt> domchglinks;  // position of each key in its side
    double lower_bound;
    double estimate;
    HighsInt depth;
    highs::RbTreeLinks<int64_t> lowerLinks;
    highs::RbTreeLinks<int64_t> hybridEstimLinks;

    OpenNode()
        : domchgstack(),
          branchings(),
          domchglinks(),
          lower_bound(-kHighsInf),
          estimate(-kHighsInf),
          depth(0),
          lowerLinks(),
          hybridEstimLinks() {}

    OpenNode(std::vector<HighsDomainChange>&& domchgstack,
             std::vector<HighsInt>&& branchings, double lower_bound,
             double estimate, HighsInt depth)
        : domchgstack(std::move(domchgstack)),
          branchings(std::move(branchings)),
          lower_bound(lower_bound),
          estimate(estimate),
          depth(depth),
          lowerLinks(),
          hybridEstimLinks() {}

    OpenNode& operator=(OpenNode&& other) = default;
    OpenNode(OpenNode&&) = default;

    OpenNode& operator=(const OpenNode& other) = delete;
    OpenNode(const OpenNode&) = delete;
  };

  void checkGlobalBounds(HighsInt col, double lb, double ub, double feastol,
                         HighsCDouble& treeweight);

 private:
  class NodeLowerRbTree;
  class NodeHybridEstimRbTree;
  class SuboptimalNodeRbTree;

  std::vector<OpenNode> nodes;
  // Total length of the domchgstacks of the linked nodes (see estimatedBytes).
  int64_t numDomchgs = 0;
  std::priority_queue<int64_t, std::vector<int64_t>, std::greater<int64_t>>
      freeslots;

  // per column: the keys of its lower and upper side
  std::vector<std::vector<BoundKey>> colLowerKeys;
  std::vector<std::vector<BoundKey>> colUpperKeys;
  // per column: >= every lower-side value / <= every upper-side value
  std::vector<double> colLowerKeyMax;
  std::vector<double> colUpperKeyMin;
  // per column: the smallest lower-side / largest upper-side (value, node)
  std::vector<ExtremeKey> colLowerMinKey;
  std::vector<ExtremeKey> colUpperMaxKey;
  int64_t lowerRoot = -1;
  int64_t lowerMin = -1;
  int64_t hybridEstimRoot = -1;
  int64_t hybridEstimMin = -1;
  int64_t suboptimalRoot = -1;
  int64_t suboptimalMin = -1;
  int64_t numSuboptimal = 0;
  double optimality_limit = kHighsInf;
  HighsInt numCol = 0;

  void link_estim(int64_t node);

  void unlink_estim(int64_t node);

  void link_lower(int64_t node);

  void unlink_lower(int64_t node);

  void link_suboptimal(int64_t node);

  void unlink_suboptimal(int64_t node);

  void link_domchgs(int64_t node);

  void unlink_domchgs(int64_t node);

  // insert (val, node) for the node's domain change `link` into a side
  void linkKey(std::vector<BoundKey>& keys, double& pruneEnd,
               ExtremeKey& extreme, bool upperSide, double val, int64_t node,
               HighsInt link);
  void unlinkKey(std::vector<BoundKey>& keys, double& pruneEnd,
                 ExtremeKey& extreme, bool upperSide, HighsInt pos);

  // the value of the smallest (upperSide: largest) (val, node) key of a
  // non-empty side
  static double extremeKeyValue(const std::vector<BoundKey>& keys,
                                ExtremeKey& extreme, bool upperSide);
  // number of keys whose value is above (below) val
  static int64_t countAbove(const std::vector<BoundKey>& keys, double val);
  static int64_t countBelow(const std::vector<BoundKey>& keys, double val);
  static std::vector<std::pair<double, int64_t>> sortedKeys(
      const std::vector<BoundKey>& keys);

  double link(int64_t node);

  void unlink(int64_t node);

 public:
  void setOptimalityLimit(double optimality_limit) {
    this->optimality_limit = optimality_limit;
  }

  double performBounding(double upper_limit);

  void setNumCol(HighsInt numcol);

  double emplaceNode(std::vector<HighsDomainChange>&& domchgs,
                     std::vector<HighsInt>&& branchings, double lower_bound,
                     double estimate, HighsInt depth);

  OpenNode&& popBestNode();

  OpenNode&& popBestBoundNode();

  int64_t numNodesUp(HighsInt col) const { return colLowerKeys[col].size(); }

  int64_t numNodesDown(HighsInt col) const {
    return colUpperKeys[col].size();
  }

  // open nodes whose lower bound on col is above val
  int64_t numNodesUp(HighsInt col, double val) const {
    assert(numCol > col);
    return countAbove(colLowerKeys[col], val);
  }

  // open nodes whose upper bound on col is below val
  int64_t numNodesDown(HighsInt col, double val) const {
    assert(numCol > col);
    return countBelow(colUpperKeys[col], val);
  }

  // the (bound value, node) keys of the open nodes with a lower (upper) bound
  // on col, in ascending order
  std::vector<std::pair<double, int64_t>> sortedUpNodes(HighsInt col) const {
    return sortedKeys(colLowerKeys[col]);
  }

  std::vector<std::pair<double, int64_t>> sortedDownNodes(HighsInt col) const {
    return sortedKeys(colUpperKeys[col]);
  }

  double pruneInfeasibleNodes(HighsDomain& globaldomain, double feastol);

  double pruneNode(int64_t nodeId);

  double getBestLowerBound() const;

  HighsInt getBestBoundDomchgStackSize() const;

  void clear();

  int64_t numNodes() const { return nodes.size() - freeslots.size(); }

  // Estimated heap bytes held by the open nodes: per stored domain change a
  // HighsDomainChange (16), its link (8) and the red-black-tree entry that
  // link_domchgs() allocated (48) when the keys lived in ordered sets, plus
  // one OpenNode slot and its vector headers per node.  Measured with massif
  // on a 112k-node tree (tree-25_3-3-3_002).  A key now takes a 24-byte slot
  // of its side's vector and a 4-byte link; the estimate is kept as
  // measured so mip_max_tree_memory stops at the same queue as before.
  // This deterministic logical-content proxy is not an allocation or RSS
  // upper bound: vector capacity and allocator overhead are excluded.
  double estimatedBytes() const {
    constexpr double kBytesPerDomchg = 72.0;
    constexpr double kBytesPerNode = double(sizeof(OpenNode)) + 48.0;
    return kBytesPerDomchg * double(numDomchgs) +
           kBytesPerNode * double(numNodes());
  }

  int64_t numActiveNodes() const {
    return nodes.size() - freeslots.size() - numSuboptimal;
  }

  bool empty() const { return numActiveNodes() == 0; }
};

#endif
