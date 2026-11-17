/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsNodeQueue.h"

#include <algorithm>
#include <set>
#include <tuple>

#include "lp_data/HConst.h"
#include "mip/HighsDomain.h"
#include "mip/HighsLpRelaxation.h"
#include "mip/HighsMipSolverData.h"
#include "util/HighsSplay.h"

#define ESTIMATE_WEIGHT .5
#define LOWERBOUND_WEIGHT .5

namespace highs {
template <>
struct RbTreeTraits<HighsNodeQueue::NodeLowerRbTree> {
  using KeyType = std::tuple<double, HighsInt, double, int64_t>;
  using LinkType = int64_t;
};

template <>
struct RbTreeTraits<HighsNodeQueue::NodeHybridEstimRbTree> {
  using KeyType = std::tuple<double, HighsInt, int64_t>;
  using LinkType = int64_t;
};

template <>
struct RbTreeTraits<HighsNodeQueue::SuboptimalNodeRbTree> {
  using KeyType = std::pair<double, int64_t>;
  using LinkType = int64_t;
};
}  // namespace highs

using namespace highs;

class HighsNodeQueue::NodeLowerRbTree : public CacheMinRbTree<NodeLowerRbTree> {
  HighsNodeQueue* nodeQueue;

 public:
  NodeLowerRbTree(HighsNodeQueue* nodeQueue)
      : CacheMinRbTree<NodeLowerRbTree>(nodeQueue->lowerRoot,
                                        nodeQueue->lowerMin),
        nodeQueue(nodeQueue) {}

  RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) {
    return nodeQueue->nodes[node].lowerLinks;
  }
  const RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) const {
    return nodeQueue->nodes[node].lowerLinks;
  }
  std::tuple<double, HighsInt, double, int64_t> getKey(int64_t node) const {
    return std::make_tuple(
        nodeQueue->nodes[node].lower_bound,
        static_cast<HighsInt>(nodeQueue->nodes[node].domchgstack.size()),
        nodeQueue->nodes[node].estimate, node);
  }
};

class HighsNodeQueue::NodeHybridEstimRbTree
    : public CacheMinRbTree<NodeHybridEstimRbTree> {
  HighsNodeQueue* nodeQueue;

 public:
  NodeHybridEstimRbTree(HighsNodeQueue* nodeQueue)
      : CacheMinRbTree<NodeHybridEstimRbTree>(nodeQueue->hybridEstimRoot,
                                              nodeQueue->hybridEstimMin),
        nodeQueue(nodeQueue) {}

  RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) {
    return nodeQueue->nodes[node].hybridEstimLinks;
  }
  const RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) const {
    return nodeQueue->nodes[node].hybridEstimLinks;
  }
  std::tuple<double, HighsInt, int64_t> getKey(int64_t node) const {
    constexpr double kLbWeight = 0.5;
    constexpr double kEstimWeight = 0.5;
    return std::make_tuple(kLbWeight * nodeQueue->nodes[node].lower_bound +
                               kEstimWeight * nodeQueue->nodes[node].estimate,
                           -HighsInt(nodeQueue->nodes[node].domchgstack.size()),
                           node);
  }
};

class HighsNodeQueue::SuboptimalNodeRbTree
    : public CacheMinRbTree<SuboptimalNodeRbTree> {
  HighsNodeQueue* nodeQueue;

 public:
  SuboptimalNodeRbTree(HighsNodeQueue* nodeQueue)
      : CacheMinRbTree<SuboptimalNodeRbTree>(nodeQueue->suboptimalRoot,
                                             nodeQueue->suboptimalMin),
        nodeQueue(nodeQueue) {}

  RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) {
    return nodeQueue->nodes[node].lowerLinks;
  }
  const RbTreeLinks<int64_t>& getRbTreeLinks(int64_t node) const {
    return nodeQueue->nodes[node].lowerLinks;
  }

  std::pair<double, int64_t> getKey(int64_t node) const {
    return std::make_pair(nodeQueue->nodes[node].lower_bound, node);
  }
};

void HighsNodeQueue::link_estim(int64_t node) {
  assert(node != -1);
  NodeHybridEstimRbTree rbTree(this);
  rbTree.link(node);
}

void HighsNodeQueue::unlink_estim(int64_t node) {
  assert(node != -1);
  NodeHybridEstimRbTree rbTree(this);
  rbTree.unlink(node);
}

void HighsNodeQueue::link_lower(int64_t node) {
  assert(node != -1);
  NodeLowerRbTree rbTree(this);
  rbTree.link(node);
}

void HighsNodeQueue::unlink_lower(int64_t node) {
  assert(node != -1);
  NodeLowerRbTree rbTree(this);
  rbTree.unlink(node);
}

void HighsNodeQueue::link_suboptimal(int64_t node) {
  assert(node != -1);
  SuboptimalNodeRbTree rbTree(this);
  rbTree.link(node);
  ++numSuboptimal;
}

void HighsNodeQueue::unlink_suboptimal(int64_t node) {
  assert(node != -1);
  SuboptimalNodeRbTree rbTree(this);
  rbTree.unlink(node);
  --numSuboptimal;
}

// The order of the ordered (value, node) sets the sides replace: values by
// <, ties (equal values, i.e. only +0.0 against -0.0) by node.
static bool keyLess(double v1, int64_t n1, double v2, int64_t n2) {
  return std::make_pair(v1, n1) < std::make_pair(v2, n2);
}

void HighsNodeQueue::linkKey(std::vector<BoundKey>& keys, double& pruneEnd,
                             ExtremeKey& extreme, bool upperSide, double val,
                             int64_t node, HighsInt link) {
  nodes[node].domchglinks[link] = (HighsInt)keys.size();
  if (keys.empty()) {
    extreme.val = val;
    extreme.node = node;
    extreme.valid = true;
  } else if (extreme.valid &&
             (upperSide ? keyLess(extreme.val, extreme.node, val, node)
                        : keyLess(val, node, extreme.val, extreme.node))) {
    extreme.val = val;
    extreme.node = node;
  }
  if (upperSide ? val < pruneEnd : val > pruneEnd) pruneEnd = val;
  keys.push_back(BoundKey{val, node, link});
  ++numKeys;
}

void HighsNodeQueue::unlinkKey(std::vector<BoundKey>& keys, double& pruneEnd,
                               ExtremeKey& extreme, bool upperSide,
                               HighsInt pos) {
  assert(pos >= 0 && pos < (HighsInt)keys.size());
  if (extreme.valid && keys[pos].node == extreme.node) extreme.valid = false;
  if (pos + 1 != (HighsInt)keys.size()) {
    keys[pos] = keys.back();
    nodes[keys[pos].node].domchglinks[keys[pos].link] = pos;
  }
  keys.pop_back();
  --numKeys;
  if (keys.empty()) pruneEnd = upperSide ? kHighsInf : -kHighsInf;
}

void HighsNodeQueue::link_domchgs(int64_t node) {
  assert(node != -1);
  HighsInt numchgs = nodes[node].domchgstack.size();
  nodes[node].domchglinks.resize(numchgs);

  for (HighsInt i = 0; i != numchgs; ++i) {
    // Row-based domain changes (complementarity "row-active" branching,
    // see HighsDomainChange::column) store a ROW index in .column, not a
    // column index. The per-column key sides are sized to numCol
    // and exist purely for column-bound-indexed queries (numNodesUp/Down)
    // -- indexing them with a row index is an
    // out-of-bounds heap write once the row index reaches/exceeds numCol,
    // which row-heavy instances do routinely. There is no row-indexed
    // equivalent of this structure, so row-based changes are simply not
    // tracked here (leaving domchglinks[i] unset for them -- unlink_domchgs
    // below must skip the exact same entries).
    if (nodes[node].domchgstack[i].isRow) continue;
    double val = nodes[node].domchgstack[i].boundval;
    HighsInt col = nodes[node].domchgstack[i].column;
    switch (nodes[node].domchgstack[i].boundtype) {
      case HighsBoundType::kLower:
        linkKey(colLowerKeys[col], colLowerPruneEnd[col], colLowerMinKey[col],
                false, val, node, i);
        break;
      case HighsBoundType::kUpper:
        linkKey(colUpperKeys[col], colUpperPruneEnd[col], colUpperMaxKey[col],
                true, val, node, i);
    }
  }
}

void HighsNodeQueue::unlink_domchgs(int64_t node) {
  assert(node != -1);
  HighsInt numchgs = nodes[node].domchgstack.size();

  for (HighsInt i = 0; i != numchgs; ++i) {
    // see the matching skip in link_domchgs above -- these entries were
    // never inserted, so domchglinks[i] holds no valid link to erase.
    if (nodes[node].domchgstack[i].isRow) continue;
    HighsInt col = nodes[node].domchgstack[i].column;
    switch (nodes[node].domchgstack[i].boundtype) {
      case HighsBoundType::kLower:
        unlinkKey(colLowerKeys[col], colLowerPruneEnd[col], colLowerMinKey[col],
                  false, nodes[node].domchglinks[i]);
        break;
      case HighsBoundType::kUpper:
        unlinkKey(colUpperKeys[col], colUpperPruneEnd[col], colUpperMaxKey[col],
                  true, nodes[node].domchglinks[i]);
    }
  }

  nodes[node].domchglinks.clear();
  nodes[node].domchglinks.shrink_to_fit();
}

double HighsNodeQueue::extremeKeyValue(const std::vector<BoundKey>& keys,
                                       ExtremeKey& extreme, bool upperSide) {
  assert(!keys.empty());
  if (!extreme.valid) {
    const BoundKey* best = &keys[0];
    for (const BoundKey& k : keys)
      if (upperSide ? keyLess(best->val, best->node, k.val, k.node)
                    : keyLess(k.val, k.node, best->val, best->node))
        best = &k;
    extreme.val = best->val;
    extreme.node = best->node;
    extreme.valid = true;
  }
  return extreme.val;
}

// The largest lower-side (upperSide: smallest upper-side) value: the exact
// prune end.  Not extremeKeyValue's scan, which looks for the opposite
// extreme with node tie-breaks.
double HighsNodeQueue::exactPruneEnd(const std::vector<BoundKey>& keys,
                                     bool upperSide) {
  assert(!keys.empty());
  double e = keys[0].val;
  for (const BoundKey& k : keys)
    if (upperSide ? k.val < e : k.val > e) e = k.val;
  return e;
}

// The ordered sets answered these with (val, kHighsIInf) / (val, -1) probes;
// node ids lie strictly between, so the counts compare values only.
int64_t HighsNodeQueue::countAbove(const std::vector<BoundKey>& keys,
                                   double val) {
  int64_t n = 0;
  for (const BoundKey& k : keys) n += k.val > val;
  return n;
}

int64_t HighsNodeQueue::countBelow(const std::vector<BoundKey>& keys,
                                   double val) {
  int64_t n = 0;
  for (const BoundKey& k : keys) n += k.val < val;
  return n;
}

double HighsNodeQueue::link(int64_t node) {
  numDomchgs += int64_t(nodes[node].domchgstack.size());
  numBranchings += int64_t(nodes[node].branchings.size());
  double treeweight = 0.0;
  if (nodes[node].lower_bound > optimality_limit) {
    assert(nodes[node].estimate != kHighsInf);
    nodes[node].estimate = kHighsInf;
    link_suboptimal(node);
    treeweight = std::ldexp(1.0, 1 - nodes[node].depth);
  } else {
    link_estim(node);
    link_lower(node);
  }
  link_domchgs(node);
  peakBytes = std::max(peakBytes, footprint().bytes);
  return treeweight;
}

void HighsNodeQueue::unlink(int64_t node) {
  if (nodes[node].estimate == kHighsInf) {
    unlink_suboptimal(node);
  } else {
    unlink_estim(node);
    unlink_lower(node);
  }
  unlink_domchgs(node);
  numDomchgs -= int64_t(nodes[node].domchgstack.size());
  numBranchings -= int64_t(nodes[node].branchings.size());
  freeslots.push(node);
}

void HighsNodeQueue::setNumCol(HighsInt numCol) {
  if (this->numCol == numCol) return;
  this->numCol = numCol;
  colLowerKeys.clear();
  colUpperKeys.clear();
  colLowerKeys.resize(numCol);
  colUpperKeys.resize(numCol);
  colLowerPruneEnd.assign(numCol, -kHighsInf);
  colUpperPruneEnd.assign(numCol, kHighsInf);
  colLowerMinKey.assign(numCol, ExtremeKey());
  colUpperMaxKey.assign(numCol, ExtremeKey());
}

void HighsNodeQueue::checkGlobalBounds(HighsInt col, double lb, double ub,
                                       double feastol,
                                       HighsCDouble& treeweight) {
  // Exit (called for every column at every driver round) unless an open node
  // has a lower bound at or above ub + feastol or an upper bound at or below
  // lb - feastol.  The kept bounds on the extreme values decide most calls;
  // a bound left loose by erases is tightened by a scan before it decides.
  const std::vector<BoundKey>& lowerKeys = colLowerKeys[col];
  const std::vector<BoundKey>& upperKeys = colUpperKeys[col];
  bool pruneLower = colLowerPruneEnd[col] >= ub + feastol;
  if (pruneLower) {
    if (!lowerKeys.empty())
      colLowerPruneEnd[col] = exactPruneEnd(lowerKeys, false);
    pruneLower = colLowerPruneEnd[col] >= ub + feastol;
  }
  bool pruneUpper = colUpperPruneEnd[col] <= lb - feastol;
  if (pruneUpper) {
    if (!upperKeys.empty())
      colUpperPruneEnd[col] = exactPruneEnd(upperKeys, true);
    pruneUpper = colUpperPruneEnd[col] <= lb - feastol;
  }
  if (!pruneLower && !pruneUpper) return;

  std::set<int64_t> delnodes;

  if (pruneLower)
    for (const BoundKey& k : lowerKeys)
      if (k.val >= ub + feastol) delnodes.insert(k.node);

  if (pruneUpper)
    for (const BoundKey& k : upperKeys)
      if (k.val <= lb - feastol) delnodes.insert(k.node);

  for (int64_t delnode : delnodes) {
    if (nodes[delnode].estimate != kHighsInf)
      treeweight += std::ldexp(1.0, 1 - nodes[delnode].depth);
    unlink(delnode);
  }
}

double HighsNodeQueue::pruneInfeasibleNodes(HighsDomain& globaldomain,
                                            double feastol) {
  size_t numchgs;

  HighsCDouble treeweight = 0.0;

  do {
    if (globaldomain.infeasible()) break;

    numchgs = globaldomain.getDomainChangeStack().size();

    assert(numCol == (HighsInt)globaldomain.col_lower_.size());

    for (HighsInt i = 0; i < numCol; ++i) {
      checkGlobalBounds(i, globaldomain.col_lower_[i],
                        globaldomain.col_upper_[i], feastol, treeweight);
    }

    size_t numopennodes = numNodes();
    if (numopennodes == 0) break;

    for (HighsInt i = 0; i < numCol; ++i) {
      if (colLowerKeys[i].size() == numopennodes) {
        double globallb =
            extremeKeyValue(colLowerKeys[i], colLowerMinKey[i], false);
        if (globallb > globaldomain.col_lower_[i]) {
          globaldomain.changeBound(HighsBoundType::kLower, i, globallb,
                                   HighsDomain::Reason::unspecified());
          if (globaldomain.infeasible()) break;
        }
      }

      if (colUpperKeys[i].size() == numopennodes) {
        double globalub =
            extremeKeyValue(colUpperKeys[i], colUpperMaxKey[i], true);
        if (globalub < globaldomain.col_upper_[i]) {
          globaldomain.changeBound(HighsBoundType::kUpper, i, globalub,
                                   HighsDomain::Reason::unspecified());
          if (globaldomain.infeasible()) break;
        }
      }
    }

    globaldomain.propagate();
  } while (numchgs != globaldomain.getDomainChangeStack().size());

  return double(treeweight);
}

double HighsNodeQueue::pruneNode(int64_t nodeId) {
  double treeweight = nodes[nodeId].estimate != kHighsInf
                          ? std::ldexp(1.0, 1 - nodes[nodeId].depth)
                          : 0.0;
  unlink(nodeId);
  return treeweight;
}

double HighsNodeQueue::performBounding(double upper_limit) {
  NodeLowerRbTree lowerTree(this);

  if (lowerTree.empty()) return 0.0;

  HighsCDouble treeweight = 0.0;

  int64_t maxLbNode = lowerTree.last();
  while (maxLbNode != -1) {
    if (nodes[maxLbNode].lower_bound < upper_limit) break;
    int64_t next = lowerTree.predecessor(maxLbNode);
    treeweight += pruneNode(maxLbNode);
    maxLbNode = next;
  }

  if (optimality_limit < upper_limit) {
    while (maxLbNode != -1) {
      if (nodes[maxLbNode].lower_bound < optimality_limit) break;
      int64_t next = lowerTree.predecessor(maxLbNode);
      assert(nodes[maxLbNode].estimate != kHighsInf);
      unlink_estim(maxLbNode);
      unlink_lower(maxLbNode);
      treeweight += std::ldexp(1.0, 1 - nodes[maxLbNode].depth);
      nodes[maxLbNode].estimate = kHighsInf;
      link_suboptimal(maxLbNode);
      maxLbNode = next;
    }
  }

  if (numSuboptimal) {
    SuboptimalNodeRbTree suboptimalTree(this);
    maxLbNode = suboptimalTree.last();
    while (maxLbNode != -1) {
      if (nodes[maxLbNode].lower_bound < upper_limit) break;
      int64_t next = suboptimalTree.predecessor(maxLbNode);
      unlink(maxLbNode);
      maxLbNode = next;
    }
  }

  return double(treeweight);
}

double HighsNodeQueue::emplaceNode(std::vector<HighsDomainChange>&& domchgs,
                                   std::vector<HighsInt>&& branchPositions,
                                   double lower_bound, double estimate,
                                   HighsInt depth) {
  int64_t pos;

  assert(estimate != kHighsInf);

  if (freeslots.empty()) {
    pos = nodes.size();
    nodes.emplace_back(std::move(domchgs), std::move(branchPositions),
                       lower_bound, estimate, depth);
  } else {
    pos = freeslots.top();
    freeslots.pop();
    nodes[pos] = OpenNode(std::move(domchgs), std::move(branchPositions),
                          lower_bound, estimate, depth);
  }

  assert(nodes[pos].lower_bound == lower_bound);
  assert(nodes[pos].estimate == estimate);
  assert(nodes[pos].depth == depth);

  return link(pos);
}

HighsNodeQueue::OpenNode&& HighsNodeQueue::popBestNode() {
  int64_t bestNode = hybridEstimMin;

  unlink(bestNode);

  return std::move(nodes[bestNode]);
}

HighsNodeQueue::OpenNode&& HighsNodeQueue::popBestBoundNode() {
  int64_t bestBoundNode = lowerMin;

  unlink(bestBoundNode);

  return std::move(nodes[bestBoundNode]);
}

double HighsNodeQueue::getBestLowerBound() const {
  double lb = lowerMin == -1 ? kHighsInf : nodes[lowerMin].lower_bound;

  if (suboptimalMin == -1) return lb;

  return std::min(nodes[suboptimalMin].lower_bound, lb);
}

HighsInt HighsNodeQueue::getBestBoundDomchgStackSize() const {
  HighsInt domchgStackSize = lowerMin == -1
                                 ? kHighsIInf
                                 : HighsInt(nodes[lowerMin].domchgstack.size());
  if (suboptimalMin == -1) return domchgStackSize;

  return std::min(HighsInt(nodes[suboptimalMin].domchgstack.size()),
                  domchgStackSize);
}

void HighsNodeQueue::clear() {
  const bool original = false;
  HighsNodeQueue nodequeue;
  nodequeue.setNumCol(numCol);
  if (original) {
    *this = std::move(nodequeue);
  } else {
    (*this).nodes = std::move(nodequeue.nodes);
    (*this).colLowerKeys = std::move(nodequeue.colLowerKeys);
    (*this).colUpperKeys = std::move(nodequeue.colUpperKeys);
    (*this).colLowerPruneEnd = std::move(nodequeue.colLowerPruneEnd);
    (*this).colUpperPruneEnd = std::move(nodequeue.colUpperPruneEnd);
    (*this).colLowerMinKey = std::move(nodequeue.colLowerMinKey);
    (*this).colUpperMaxKey = std::move(nodequeue.colUpperMaxKey);
    (*this).freeslots = std::move(nodequeue.freeslots);
    (*this).lowerRoot = nodequeue.lowerRoot;
    (*this).lowerMin = nodequeue.lowerMin;
    (*this).hybridEstimRoot = nodequeue.hybridEstimRoot;
    (*this).hybridEstimMin = nodequeue.hybridEstimMin;
    (*this).suboptimalRoot = nodequeue.suboptimalRoot;
    (*this).suboptimalMin = nodequeue.suboptimalMin;
    (*this).numSuboptimal = nodequeue.numSuboptimal;
    (*this).optimality_limit = nodequeue.optimality_limit;
    (*this).numCol = nodequeue.numCol;
    (*this).numDomchgs = 0;
    (*this).numBranchings = 0;
    (*this).numKeys = 0;
  }
}
