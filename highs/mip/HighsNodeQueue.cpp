/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsNodeQueue.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <set>
#include <tuple>
#include <unordered_map>

#include "beers/data/env_flag.hpp"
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
        nodeQueue->nodes[node].lower_bound, nodeQueue->nodes[node].stackSize,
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
                           -nodeQueue->nodes[node].stackSize,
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

double HighsNodeQueue::link(int64_t node) {
  // the node's chain was attached (and its entries counted) by the emplace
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
  const double bytes = footprint().bytes;
  if (bytes > peakBytes) peakBytes = bytes;
  return treeweight;
}

// A node dropped without being taken up: its start tag goes with it, so a
// state the block LP kept for it (LpStartTag::holder) can be released.
void HighsNodeQueue::unlinkPruned(int64_t node) {
  unlink(node);
  nodes[node].start = LpStartTag();
}

void HighsNodeQueue::unlink(int64_t node) {
  if (nodes[node].estimate == kHighsInf) {
    unlink_suboptimal(node);
  } else {
    unlink_estim(node);
    unlink_lower(node);
  }
  detachNode(node);
  if (selfCheck_) checkRef_.erase(node);
  freeslots.push(node);
  publishTally();
}

// Moves every node of src into this queue with src's path tree: each
// segment of src is copied once, so nodes that share a prefix in src share
// it here too (moving them one by one through popBestNode / emplaceNode
// would give each node a parentless copy of its whole reduced stack).  The
// copied forest hangs off no segment of this queue.  src is left empty.
void HighsNodeQueue::absorb(HighsNodeQueue& src) {
  if (src.numNodes() == 0) return;
  assert(src.numCol == numCol);
  // src segment -> segment here; parents first (DFS from src's roots)
  std::vector<int32_t> map(src.segs_.size(), -1);
  std::vector<int32_t> order;
  order.reserve(src.numSegs_);
  std::vector<int32_t> stack;
  for (int32_t s = 0; s != (int32_t)src.segs_.size(); ++s) {
    const Segment& g = src.segs_[s];
    if (g.uid == 0 || g.parent != -1) continue;  // free, or not a root
    stack.push_back(s);
    while (!stack.empty()) {
      const int32_t x = stack.back();
      stack.pop_back();
      order.push_back(x);
      for (int32_t c = src.segs_[x].firstChild; c != -1; c = src.segs_[c].nextSib)
        stack.push_back(c);
    }
  }
  for (const int32_t s : order) {
    const Segment& g = src.segs_[s];
    const int32_t d = allocSegment(g.parent == -1 ? -1 : map[g.parent]);
    map[s] = d;
    segs_[d].entries.reserve(g.entries.size());
    for (const SegEntry& e : g.entries) {
      const uint8_t f = e.flags();
      double predVal = (f & kSegUpper) ? kHighsInf : -kHighsInf;
      if (!(f & kSegRow))
        predVal = ((f & kSegUpper) ? src.colUpperRecs_[e.index()]
                                   : src.colLowerRecs_[e.index()])[e.recPos]
                      .predVal;
      const HighsDomainChange chg{
          e.val, HighsInt(e.index()),
          (f & kSegUpper) ? HighsBoundType::kUpper : HighsBoundType::kLower,
          (f & kSegRow) != 0};
      pushSegEntry(d, chg, (f & kSegChain) != 0, !(f & kSegFirst), predVal,
                   0);
    }
    segs_[d].rawBegin = g.rawBegin;
    segs_[d].rawEnd = g.rawEnd;
    assert(segs_[d].redSize == g.redSize);
  }
  // the open nodes, with their start tags
  std::vector<uint8_t> isFree(src.nodes.size(), 0);
  {
    auto fs = src.freeslots;
    while (!fs.empty()) {
      isFree[fs.top()] = 1;
      fs.pop();
    }
  }
  for (int64_t n = 0; n != (int64_t)src.nodes.size(); ++n) {
    if (isFree[n]) continue;
    OpenNode& o = src.nodes[n];
    const double estimate = o.estimate == kHighsInf ? o.lower_bound : o.estimate;
    const int64_t pos = placeNode(o.lower_bound, estimate, o.depth,
                                  std::move(o.start), o.stackSize);
    const int32_t seg = src.nodePath_[n].seg;
    attachNode(pos, seg == -1 ? -1 : map[seg]);
    if (selfCheck_) {
      auto it = src.checkRef_.find(n);
      if (it != src.checkRef_.end()) checkRef_[pos] = std::move(it->second);
    }
    link(pos);
  }
  // a copied segment with one child and no node of its own (src kept it
  // apart while a search's cache held it) absorbs its child
  for (auto it = order.rbegin(); it != order.rend(); ++it) {
    const int32_t d = map[*it];
    if (segs_[d].uid != 0) mergeOnlyChild(d);
  }
  src.clear();
  if (selfCheck_) validateIndex();
  publishTally();
}

void HighsNodeQueue::publishTallySlow() {
  const int64_t est = int64_t(estimatedBytes());
  const int64_t fp = int64_t(footprint().bytes);
  if (est != tallyEstimated_)
    tally_->estimatedBytes.fetch_add(est - tallyEstimated_,
                                     std::memory_order_relaxed);
  if (fp != tallyFootprint_) {
    const int64_t total =
        tally_->footprintBytes.fetch_add(fp - tallyFootprint_,
                                         std::memory_order_relaxed) +
        (fp - tallyFootprint_);
    int64_t peak = tally_->peakFootprintBytes.load(std::memory_order_relaxed);
    while (total > peak && !tally_->peakFootprintBytes.compare_exchange_weak(
                               peak, total, std::memory_order_relaxed)) {
    }
  }
  tallyEstimated_ = est;
  tallyFootprint_ = fp;
}

void HighsNodeQueue::setSharedTally(SharedTally* tally) {
  if (tally_ != nullptr) {
    tally_->estimatedBytes.fetch_sub(tallyEstimated_, std::memory_order_relaxed);
    tally_->footprintBytes.fetch_sub(tallyFootprint_, std::memory_order_relaxed);
  }
  tally_ = tally;
  tallyEstimated_ = 0;
  tallyFootprint_ = 0;
  publishTally();
}

void HighsNodeQueue::setNumCol(HighsInt numCol) {
  if (this->numCol == numCol) return;
  this->numCol = numCol;
  colLowerPruneEnd.assign(numCol, -kHighsInf);
  colUpperPruneEnd.assign(numCol, kHighsInf);
  colLowerRecs_.clear();
  colUpperRecs_.clear();
  colLowerRecs_.resize(numCol);
  colUpperRecs_.resize(numCol);
  colSideLast_.assign(2 * size_t(numCol), -1);
  colLowerCount_.assign(numCol, 0);
  colUpperCount_.assign(numCol, 0);
  sideHist_.assign(2 * size_t(numCol), -1);
  hists_.clear();
  freeHists_.clear();
  sideStamp_.assign(2 * size_t(numCol), 0);
  curStamp_ = 0;
}

// Exit (called for every column at every driver round) unless an open node
// has a lower bound at or above ub + feastol or an upper bound at or below
// lb - feastol.  The kept bounds on the extreme values decide most calls; a
// bound left loose by erases is tightened by a scan before it decides.  The
// nodes to prune are those below the records that are the first of their
// side at or beyond the threshold.
void HighsNodeQueue::checkGlobalBounds(HighsInt col, double lb, double ub,
                                       double feastol,
                                       HighsCDouble& treeweight) {
  const std::vector<SideRec>& lowerRecs = colLowerRecs_[col];
  const std::vector<SideRec>& upperRecs = colUpperRecs_[col];
  bool pruneLower = colLowerPruneEnd[col] >= ub + feastol;
  if (pruneLower) {
    if (!lowerRecs.empty()) {
      double e = lowerRecs[0].val;
      for (const SideRec& r : lowerRecs) e = std::max(e, r.val);
      colLowerPruneEnd[col] = e;
    }
    pruneLower = colLowerPruneEnd[col] >= ub + feastol;
  }
  bool pruneUpper = colUpperPruneEnd[col] <= lb - feastol;
  if (pruneUpper) {
    if (!upperRecs.empty()) {
      double e = upperRecs[0].val;
      for (const SideRec& r : upperRecs) e = std::min(e, r.val);
      colUpperPruneEnd[col] = e;
    }
    pruneUpper = colUpperPruneEnd[col] <= lb - feastol;
  }
  if (!pruneLower && !pruneUpper) return;

  std::set<int64_t> delnodes;
  if (pruneLower)
    for (const SideRec& r : lowerRecs)
      if (r.val >= ub + feastol && !(r.predVal >= ub + feastol))
        collectSubtreeNodes(r.seg, delnodes);
  if (pruneUpper)
    for (const SideRec& r : upperRecs)
      if (r.val <= lb - feastol && !(r.predVal <= lb - feastol))
        collectSubtreeNodes(r.seg, delnodes);

  for (int64_t delnode : delnodes) {
    if (nodes[delnode].estimate != kHighsInf)
      treeweight += std::ldexp(1.0, 1 - nodes[delnode].depth);
    unlinkPruned(delnode);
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

    const int64_t anyNode = lowerMin != -1 ? lowerMin : suboptimalMin;
    assert(anyNode != -1);
    deduceGlobalBounds(globaldomain, anyNode, numopennodes);
    globaldomain.propagate();
  } while (numchgs != globaldomain.getDomainChangeStack().size());

  return double(treeweight);
}

double HighsNodeQueue::pruneNode(int64_t nodeId) {
  double treeweight = nodes[nodeId].estimate != kHighsInf
                          ? std::ldexp(1.0, 1 - nodes[nodeId].depth)
                          : 0.0;
  unlinkPruned(nodeId);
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
      unlinkPruned(maxLbNode);
      maxLbNode = next;
    }
  }

  return double(treeweight);
}

int64_t HighsNodeQueue::placeNode(double lower_bound, double estimate,
                                  HighsInt depth, LpStartTag&& start,
                                  HighsInt stackSize) {
  int64_t pos;

  assert(estimate != kHighsInf);

  if (freeslots.empty()) {
    pos = nodes.size();
    nodes.emplace_back(lower_bound, estimate, depth, stackSize);
  } else {
    pos = freeslots.top();
    freeslots.pop();
    nodes[pos] = OpenNode(lower_bound, estimate, depth, stackSize);
  }

  nodes[pos].start = std::move(start);
  assert(nodes[pos].lower_bound == lower_bound);
  assert(nodes[pos].estimate == estimate);
  assert(nodes[pos].depth == depth);
  if (nodePath_.size() < nodes.size()) nodePath_.resize(nodes.size());
  return pos;
}

double HighsNodeQueue::emplaceNode(std::vector<HighsDomainChange>&& domchgs,
                                   std::vector<HighsInt>&& branchPositions,
                                   double lower_bound, double estimate,
                                   HighsInt depth, LpStartTag start) {
  // A stack handed over whole (the root, a node moved between queues): one
  // segment without a parent.  Queued stacks are reduced, so no entry has
  // an earlier one on its side.
  const HighsInt n = domchgs.size();
  const int64_t pos =
      placeNode(lower_bound, estimate, depth, std::move(start), n);
  int32_t seg = -1;
  if (n != 0) {
    seg = allocSegment(-1);
    size_t b = 0;
    for (HighsInt k = 0; k != n; ++k) {
      const bool chain = b < branchPositions.size() && branchPositions[b] == k;
      if (chain) ++b;
      const bool upper = domchgs[k].boundtype == HighsBoundType::kUpper;
      pushSegEntry(seg, domchgs[k], chain, false,
                   upper ? kHighsInf : -kHighsInf, k);
    }
    assert(segs_[seg].redSize == n);
  }
  attachNode(pos, seg);

  const double treeweight = link(pos);
  publishTally();
  return treeweight;
}

HighsNodeQueue::OpenNode&& HighsNodeQueue::popBestNode() {
  int64_t bestNode = hybridEstimMin;

  materialize(nodePath_[bestNode].seg, nodes[bestNode].domchgstack,
              nodes[bestNode].branchings);
  if (selfCheck_) checkPopped(bestNode);
  unlink(bestNode);

  return std::move(nodes[bestNode]);
}

HighsNodeQueue::OpenNode&& HighsNodeQueue::popBestBoundNode() {
  int64_t bestBoundNode = lowerMin;

  materialize(nodePath_[bestBoundNode].seg, nodes[bestBoundNode].domchgstack,
              nodes[bestBoundNode].branchings);
  if (selfCheck_) checkPopped(bestBoundNode);
  unlink(bestBoundNode);

  return std::move(nodes[bestBoundNode]);
}

double HighsNodeQueue::getBestLowerBound() const {
  double lb = lowerMin == -1 ? kHighsInf : nodes[lowerMin].lower_bound;

  if (suboptimalMin == -1) return lb;

  return std::min(nodes[suboptimalMin].lower_bound, lb);
}

HighsInt HighsNodeQueue::getBestBoundDomchgStackSize() const {
  HighsInt domchgStackSize =
      lowerMin == -1 ? kHighsIInf : nodes[lowerMin].stackSize;
  if (suboptimalMin == -1) return domchgStackSize;

  return std::min(nodes[suboptimalMin].stackSize, domchgStackSize);
}

void HighsNodeQueue::clear() {
  const bool original = false;
  HighsNodeQueue nodequeue;
  nodequeue.setNumCol(numCol);
  if (original) {
    *this = std::move(nodequeue);
  } else {
    (*this).nodes = std::move(nodequeue.nodes);
    (*this).colLowerPruneEnd = std::move(nodequeue.colLowerPruneEnd);
    (*this).colUpperPruneEnd = std::move(nodequeue.colUpperPruneEnd);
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
    // the path tree (the uid counter keeps running, so a search's path
    // cache never matches a segment of the cleared queue)
    (*this).segs_ = std::move(nodequeue.segs_);
    (*this).segBelow_ = std::move(nodequeue.segBelow_);
    (*this).freeSegs_ = std::move(nodequeue.freeSegs_);
    (*this).numSegs_ = 0;
    (*this).numRecs_ = 0;
    (*this).numChainEntries_ = 0;
    (*this).colLowerRecs_ = std::move(nodequeue.colLowerRecs_);
    (*this).colUpperRecs_ = std::move(nodequeue.colUpperRecs_);
    (*this).colLowerCount_ = std::move(nodequeue.colLowerCount_);
    (*this).colUpperCount_ = std::move(nodequeue.colUpperCount_);
    (*this).sideHist_ = std::move(nodequeue.sideHist_);
    (*this).hists_ = std::move(nodequeue.hists_);
    (*this).freeHists_ = std::move(nodequeue.freeHists_);
    (*this).sideStamp_ = std::move(nodequeue.sideStamp_);
    (*this).curStamp_ = 0;
    (*this).nodePath_ = std::move(nodequeue.nodePath_);
    (*this).colSideLast_ = std::move(nodequeue.colSideLast_);
    (*this).rowSideLast_.clear();
    (*this).checkRef_.clear();
  }
  publishTally();
}

// ---------------------------------------------------------------------------
// Path tree, see the header.
//
// Along a chain the stored entries of one column side only tighten (a
// HighsDomain stack records a lower-side change only when it is at or above
// the current lower bound), so a node's bound on a side -- the last entry of
// that side on its chain, the one its reduced stack keeps -- is the largest
// (upper side: smallest) of them.  Every record carries the value of the
// previous stored entry of its side on the chain (predVal, -inf / +inf for
// none), and an entry's segment counts the open nodes whose chain holds it
// (below).  With that:
//  - open nodes with a lower bound above v: each such node's chain holds
//    exactly one entry that is the first of its side above v, so the count
//    is the sum of below over the records with val > v >= predVal;
//  - the nodes a global bound prunes: the open nodes below the records that
//    are the first of their side at or beyond the threshold (the subtrees
//    of one side are disjoint, the sides' node sets are merged into an
//    ordered set);
//  - open nodes with any bound on a side (numNodesUp/Down, the hot query):
//    kept per column by attach/detach, which walk the node's chain and
//    count the first stored entry of each side;
//  - the global-bound deduction: a side held by every open node (its count
//    equals the open nodes) bounds the global domain by the smallest node
//    bound.  The side then keeps a histogram of its best node bounds
//    (SideHist), kept by the attach/detach walks and rebuilt from the
//    records (sideHistogram, one pass) only when the nodes at all its held
//    values left, so a deduction round costs O(1) per side.
// ---------------------------------------------------------------------------

bool HighsNodeQueue::selfCheckFromEnv() {
  static const bool on = [] {
    // The shared word parser: off/false/no/0 leave the check off (the old
    // first-character test turned it on for every word but "0...").
    return beers::util::beers_env_on("BEERS_NODE_STACK_CHECK", false);
  }();
  return on;
}

int32_t HighsNodeQueue::allocSegment(int32_t parent) {
  int32_t s;
  if (!freeSegs_.empty()) {
    s = freeSegs_.back();
    freeSegs_.pop_back();
  } else {
    s = (int32_t)segs_.size();
    segs_.emplace_back();
    segBelow_.push_back(0);
  }
  Segment& g = segs_[s];
  segBelow_[s] = 0;
  g.keepRaw = false;
  g.raw.clear();
  g.rawBegin = 0;
  g.rawEnd = 0;
  g.firstLeaf = -1;
  g.uid = nextSegUid_++;
  g.parent = parent;
  g.firstChild = -1;
  g.prevSib = -1;
  g.nextSib = -1;
  g.redSize = 0;
  if (parent != -1) {
    g.nextSib = segs_[parent].firstChild;
    if (g.nextSib != -1) segs_[g.nextSib].prevSib = s;
    segs_[parent].firstChild = s;
    g.redSize = segs_[parent].redSize;
  }
  ++numSegs_;
  return s;
}

// Forgets a stored entry's record and counters (its segment slot is the
// caller's).
void HighsNodeQueue::dropEntry(const SegEntry& e) {
  if (e.flags() & kSegChain) --numChainEntries_;
  if (e.flags() & kSegRow) return;
  --numRecs_;
  const bool upper = e.flags() & kSegUpper;
  std::vector<SideRec>& recs =
      upper ? colUpperRecs_[e.index()] : colLowerRecs_[e.index()];
  const int32_t pos = e.recPos;
  assert(pos >= 0 && pos < (int32_t)recs.size());
  if (pos + 1 != (int32_t)recs.size()) {
    recs[pos] = recs.back();
    segs_[recs[pos].seg].entries[recs[pos].idx].recPos = pos;
  }
  recs.pop_back();
  if (recs.empty()) {
    if (upper)
      colUpperPruneEnd[e.index()] = kHighsInf;
    else
      colLowerPruneEnd[e.index()] = -kHighsInf;
  }
}

void HighsNodeQueue::freeSegment(int32_t s) {
  Segment& g = segs_[s];
  assert(segBelow_[s] == 0 && g.firstLeaf == -1 && g.firstChild == -1);
  const HighsInt numEntries = g.entries.size();
  for (HighsInt j = 0; j != numEntries; ++j) dropEntry(g.entries[j]);
  if (g.prevSib != -1)
    segs_[g.prevSib].nextSib = g.nextSib;
  else if (g.parent != -1)
    segs_[g.parent].firstChild = g.nextSib;
  if (g.nextSib != -1) segs_[g.nextSib].prevSib = g.prevSib;
  numDomchgs -= numEntries;
  --numSegs_;
  std::vector<SegEntry>().swap(g.entries);
  std::vector<int32_t>().swap(g.raw);
  g.keepRaw = false;
  g.uid = 0;
  g.parent = -1;
  g.prevSib = -1;
  g.nextSib = -1;
  freeSegs_.push_back(s);
}

// The stored entry for chg at position idx of segment seg, with its record
// and counters (the caller places it there).
HighsNodeQueue::SegEntry HighsNodeQueue::makeEntry(
    int32_t seg, int32_t idx, const HighsDomainChange& chg, bool chain,
    bool hasPred, double predVal) {
  const bool upper = chg.boundtype == HighsBoundType::kUpper;
  const uint8_t flags = (upper ? kSegUpper : 0) | (chg.isRow ? kSegRow : 0) |
                        (chain ? kSegChain : 0) | (hasPred ? 0 : kSegFirst);
  assert(chg.column >= 0 && uint32_t(chg.column) <= kSegIndexMask);
  SegEntry e;
  e.val = chg.boundval;
  e.packed = uint32_t(chg.column) | (uint32_t(flags) << 28);
  e.recPos = -1;
  ++numDomchgs;
  if (chain) ++numChainEntries_;
  if (chg.isRow) return e;
  std::vector<SideRec>& recs =
      upper ? colUpperRecs_[chg.column] : colLowerRecs_[chg.column];
  assert(!hasPred || (upper ? chg.boundval <= predVal
                            : chg.boundval >= predVal));
  e.recPos = (int32_t)recs.size();
  recs.push_back(SideRec{chg.boundval, predVal, seg, idx});
  ++numRecs_;
  if (upper) {
    if (chg.boundval < colUpperPruneEnd[chg.column])
      colUpperPruneEnd[chg.column] = chg.boundval;
  } else if (chg.boundval > colLowerPruneEnd[chg.column]) {
    colLowerPruneEnd[chg.column] = chg.boundval;
  }
  return e;
}

void HighsNodeQueue::pushSegEntry(int32_t seg, const HighsDomainChange& chg,
                                  bool chain, bool hasPred, double predVal,
                                  HighsInt rawPos) {
  const int32_t idx = (int32_t)segs_[seg].entries.size();
  const SegEntry e = makeEntry(seg, idx, chg, chain, hasPred, predVal);
  segs_[seg].entries.push_back(e);
  if (segs_[seg].keepRaw) segs_[seg].raw.push_back((int32_t)rawPos);
  if (!hasPred) ++segs_[seg].redSize;
}

void HighsNodeQueue::releaseRaw(int32_t seg) {
  segs_[seg].keepRaw = false;
  std::vector<int32_t>().swap(segs_[seg].raw);
}

void HighsNodeQueue::attachNode(int64_t node, int32_t leaf) {
  NodePath& np = nodePath_[node];
  np.seg = leaf;
  np.prevLeaf = -1;
  np.nextLeaf = -1;
  if (leaf == -1) return;
  np.nextLeaf = segs_[leaf].firstLeaf;
  if (np.nextLeaf != -1) nodePath_[np.nextLeaf].prevLeaf = node;
  segs_[leaf].firstLeaf = node;
  for (int32_t s = leaf; s != -1; s = segs_[s].parent) ++segBelow_[s];
  chainSides(leaf, 1);
}

// One walk over a node's chain, leaf to root and each segment backwards, so
// the first entry seen of a side is the node's bound on it (its last stored
// entry): it counts the node on each side it holds (each side of a chain
// has one first entry) and adds it to (attach) or removes it from (detach)
// the histogram of each side that has one.
void HighsNodeQueue::chainSides(int32_t leaf, int64_t delta) {
  if (++curStamp_ == 0) {
    std::fill(sideStamp_.begin(), sideStamp_.end(), 0);
    curStamp_ = 1;
  }
  for (int32_t s = leaf; s != -1; s = segs_[s].parent) {
    const std::vector<SegEntry>& ent = segs_[s].entries;
    for (auto it = ent.rbegin(); it != ent.rend(); ++it) {
      const SegEntry& e = *it;
      const uint8_t f = e.flags();
      if (f & kSegRow) continue;
      const HighsInt col = e.index();
      const bool upper = f & kSegUpper;
      const size_t side = 2 * size_t(col) + (upper ? 1 : 0);
      uint32_t& stamp = sideStamp_[side];
      // the side's first visit (its last entry, the node's bound) comes no
      // later than its first entry
      if (stamp != curStamp_) {
        stamp = curStamp_;
        const int32_t h = sideHist_[side];
        if (h != -1) {
          if (delta > 0)
            histAdd(hists_[h], e.val, upper);
          else
            histRemove(hists_[h], e.val);
        }
      }
      if (f & kSegFirst) {
        int64_t& holders = upper ? colUpperCount_[col] : colLowerCount_[col];
        holders += delta;
        if (holders == 0 && sideHist_[side] != -1) {
          freeHists_.push_back(sideHist_[side]);
          sideHist_[side] = -1;
        }
      }
    }
  }
}

// The node bounds of a side the deduction reads: the best (lower side:
// smallest, upper side: largest) distinct values with their node counts,
// best first, exact for the values held; complete when every value is.
// A value beyond the held ones of an incomplete histogram is not known,
// so it is not added (the histogram stays the best ones exactly).
bool HighsNodeQueue::histBetter(double a, double b, bool upper) {
  return upper ? a > b : a < b;
}

void HighsNodeQueue::histAdd(SideHist& h, double v, bool upper) {
  int i = 0;
  while (i < h.size && histBetter(h.val[i], v, upper)) ++i;
  if (i < h.size && h.val[i] == v) {
    ++h.cnt[i];
    return;
  }
  if (i == h.size && !h.complete) return;
  if (h.size == kHistSize) {
    h.complete = false;
    if (i == kHistSize) return;
    --h.size;  // the worst one goes
  }
  for (int j = h.size; j > i; --j) {
    h.val[j] = h.val[j - 1];
    h.cnt[j] = h.cnt[j - 1];
  }
  h.val[i] = v;
  h.cnt[i] = 1;
  ++h.size;
}

void HighsNodeQueue::histRemove(SideHist& h, double v) {
  for (int i = 0; i < h.size; ++i) {
    if (h.val[i] != v) continue;
    if (--h.cnt[i] == 0) {
      for (int j = i + 1; j < h.size; ++j) {
        h.val[j - 1] = h.val[j];
        h.cnt[j - 1] = h.cnt[j];
      }
      --h.size;
    }
    return;
  }
}

void HighsNodeQueue::detachNode(int64_t node) {
  NodePath& np = nodePath_[node];
  const int32_t leaf = np.seg;
  if (leaf == -1) return;
  if (np.prevLeaf != -1)
    nodePath_[np.prevLeaf].nextLeaf = np.nextLeaf;
  else
    segs_[leaf].firstLeaf = np.nextLeaf;
  if (np.nextLeaf != -1) nodePath_[np.nextLeaf].prevLeaf = np.prevLeaf;
  np.seg = -1;
  np.prevLeaf = -1;
  np.nextLeaf = -1;
  chainSides(leaf, -1);
  int32_t s = leaf;
  int32_t kept = -1;  // the segment nearest the leaf that stays
  while (s != -1) {
    const int32_t parent = segs_[s].parent;
    if (--segBelow_[s] == 0)
      freeSegment(s);
    else if (kept == -1)
      kept = s;
    s = parent;
  }
  // It lost the node or a child: with one child and no node left at it,
  // nothing branches off it any more.
  if (kept != -1) mergeOnlyChild(kept);
}

// Segment p has no leaf node and one child c: every node holding p holds c,
// so p and c become one segment (in p's place), compacted -- p's entries of
// a side c has are superseded in each of those nodes.  c's entry of such a
// side takes over the dropped entry's previous entry (each chain keeps one
// first entry per side, every node's bound and every reduced size stay).
// Segments a search's cache holds are left alone (it may split them).
void HighsNodeQueue::mergeOnlyChild(int32_t p) {
  Segment& g = segs_[p];
  if (g.firstLeaf != -1 || g.firstChild == -1) return;
  const int32_t c = g.firstChild;
  if (segs_[c].nextSib != -1) return;
  if (g.keepRaw || segs_[c].keepRaw) return;
  if (buildStamp_ > 0xFFFFFFF0u) {
    std::fill(buildColStamp_.begin(), buildColStamp_.end(), 0);
    std::fill(buildRowStamp_.begin(), buildRowStamp_.end(), 0);
    buildStamp_ = 0;
  }
  const uint32_t mark = ++buildStamp_;
  // c's sides, with the position of c's entry (c holds one per side)
  {
    const std::vector<SegEntry>& ce = segs_[c].entries;
    for (int32_t j = 0; j != (int32_t)ce.size(); ++j) {
      const SegEntry& e = ce[j];
      const size_t side =
          2 * size_t(e.index()) + ((e.flags() & kSegUpper) ? 1 : 0);
      std::vector<uint32_t>& stamps =
          (e.flags() & kSegRow) ? buildRowStamp_ : buildColStamp_;
      if (stamps.size() <= side) stamps.resize(2 * side + 2, 0);
      stamps[side] = mark;
      std::vector<int32_t>& at = (e.flags() & kSegRow) ? buildRowAt_ : buildColAt_;
      if (at.size() < stamps.size()) at.resize(stamps.size());
      at[side] = j;
    }
  }
  splitMerged_.clear();
  splitMerged_.reserve(g.entries.size() + segs_[c].entries.size());
  int64_t dropped = 0;
  for (const SegEntry& e : g.entries) {
    const uint8_t f = e.flags();
    const size_t side = 2 * size_t(e.index()) + ((f & kSegUpper) ? 1 : 0);
    const std::vector<uint32_t>& stamps =
        (f & kSegRow) ? buildRowStamp_ : buildColStamp_;
    if (side < stamps.size() && stamps[side] == mark) {
      // superseded by c's entry: that one follows e's previous entry
      SegEntry& ce = segs_[c].entries[((f & kSegRow) ? buildRowAt_
                                                     : buildColAt_)[side]];
      if (f & kSegFirst)
        ce.packed |= uint32_t(kSegFirst) << 28;
      else
        ce.packed &= ~(uint32_t(kSegFirst) << 28);
      if (!(f & kSegRow)) {
        const double predVal = ((f & kSegUpper) ? colUpperRecs_[e.index()]
                                                : colLowerRecs_[e.index()])
                                   [e.recPos].predVal;
        ((f & kSegUpper) ? colUpperRecs_[ce.index()]
                         : colLowerRecs_[ce.index()])[ce.recPos]
            .predVal = predVal;
      }
      dropEntry(e);
      ++dropped;
      continue;
    }
    splitMerged_.push_back(e);
    if (!(f & kSegRow))
      ((f & kSegUpper) ? colUpperRecs_[e.index()]
                       : colLowerRecs_[e.index()])[e.recPos]
          .idx = (int32_t)splitMerged_.size() - 1;
  }
  for (const SegEntry& e : segs_[c].entries) {
    splitMerged_.push_back(e);
    if (!(e.flags() & kSegRow)) {
      SideRec& r = ((e.flags() & kSegUpper) ? colUpperRecs_[e.index()]
                                            : colLowerRecs_[e.index()])[e.recPos];
      r.seg = p;
      r.idx = (int32_t)splitMerged_.size() - 1;
    }
  }
  numDomchgs -= dropped;
  Segment& gp = segs_[p];
  Segment& gc = segs_[c];
  gp.entries.swap(splitMerged_);
  gp.redSize = gc.redSize;
  gp.rawEnd = gc.rawEnd;
  gp.uid = nextSegUid_++;
  gp.firstChild = gc.firstChild;
  for (int32_t k = gp.firstChild; k != -1; k = segs_[k].nextSib)
    segs_[k].parent = p;
  gp.firstLeaf = gc.firstLeaf;
  for (int64_t nd = gp.firstLeaf; nd != -1; nd = nodePath_[nd].nextLeaf)
    nodePath_[nd].seg = p;
  assert(segBelow_[p] == segBelow_[c]);
  // c is gone (its entries and records now are p's)
  gc.entries.clear();
  std::vector<SegEntry>().swap(gc.entries);
  gc.firstChild = -1;
  gc.firstLeaf = -1;
  segBelow_[c] = 0;
  --numSegs_;
  gc.uid = 0;
  gc.parent = -1;
  gc.prevSib = -1;
  gc.nextSib = -1;
  freeSegs_.push_back(c);
}

// The reduced stack of a chain: per side its last entry, in chain order,
// a branching position when that entry is on its side's branching chain --
// what HighsDomain::getReducedDomainChangeStack returns for the stack the
// chain was cut from.
void HighsNodeQueue::materialize(int32_t leaf,
                                 std::vector<HighsDomainChange>& stack,
                                 std::vector<HighsInt>& branchings) {
  stack.clear();
  branchings.clear();
  if (leaf == -1) return;
  chainScratch_.clear();
  for (int32_t s = leaf; s != -1; s = segs_[s].parent)
    chainScratch_.push_back(s);
  auto slot = [&](const SegEntry& e) -> int64_t& {
    const size_t side = 2 * size_t(e.index()) + ((e.flags() & kSegUpper) ? 1 : 0);
    if (e.flags() & kSegRow) {
      if (rowSideLast_.size() <= side) rowSideLast_.resize(side + 1, -1);
      return rowSideLast_[side];
    }
    return colSideLast_[side];
  };
  int64_t raw = 0;
  for (auto it = chainScratch_.rbegin(); it != chainScratch_.rend(); ++it)
    for (const SegEntry& e : segs_[*it].entries) slot(e) = raw++;
  stack.reserve(segs_[leaf].redSize);
  raw = 0;
  for (auto it = chainScratch_.rbegin(); it != chainScratch_.rend(); ++it)
    for (const SegEntry& e : segs_[*it].entries) {
      if (slot(e) == raw) {
        if (e.flags() & kSegChain) branchings.push_back(stack.size());
        stack.emplace_back(e.val, HighsInt(e.index()),
                           (e.flags() & kSegUpper) ? HighsBoundType::kUpper
                                                 : HighsBoundType::kLower,
                           (e.flags() & kSegRow) != 0);
      }
      ++raw;
    }
  for (int32_t s : chainScratch_)
    for (const SegEntry& e : segs_[s].entries) slot(e) = -1;
  assert((HighsInt)stack.size() == segs_[leaf].redSize);
}

void HighsNodeQueue::collectSubtreeNodes(int32_t seg, std::set<int64_t>& out) {
  dfsScratch_.clear();
  dfsScratch_.push_back(seg);
  while (!dfsScratch_.empty()) {
    const int32_t s = (int32_t)dfsScratch_.back();
    dfsScratch_.pop_back();
    for (int64_t n = segs_[s].firstLeaf; n != -1; n = nodePath_[n].nextLeaf)
      out.insert(n);
    for (int32_t c = segs_[s].firstChild; c != -1; c = segs_[c].nextSib)
      dfsScratch_.push_back(c);
  }
}

int64_t HighsNodeQueue::countAbove(const std::vector<SideRec>& recs,
                                         double val) const {
  int64_t n = 0;
  for (const SideRec& r : recs)
    if (r.val > val && !(r.predVal > val)) n += segBelow_[r.seg];
  return n;
}

int64_t HighsNodeQueue::countBelow(const std::vector<SideRec>& recs,
                                         double val) const {
  int64_t n = 0;
  for (const SideRec& r : recs)
    if (r.val < val && !(r.predVal < val)) n += segBelow_[r.seg];
  return n;
}

// A side held by every open node bounds the global domain by its best node
// bound.  Such a side is one of any open node's sides (each chain has one
// first entry per side it holds); the sides go in the order of a sweep over
// the columns, lower side first.
void HighsNodeQueue::deduceGlobalBounds(HighsDomain& globaldomain,
                                        int64_t anyNode,
                                        size_t numopennodes) {
  const int64_t numOpen = (int64_t)numopennodes;
  deduceSides.clear();
  for (int32_t s = nodePath_[anyNode].seg; s != -1; s = segs_[s].parent)
    for (const SegEntry& e : segs_[s].entries) {
      if ((e.flags() & (kSegFirst | kSegRow)) != kSegFirst) continue;
      const bool upper = e.flags() & kSegUpper;
      if ((upper ? colUpperCount_[e.index()] : colLowerCount_[e.index()]) ==
          numOpen)
        deduceSides.push_back(2 * HighsInt(e.index()) + (upper ? 1 : 0));
    }
  std::sort(deduceSides.begin(), deduceSides.end());

  for (HighsInt side : deduceSides) {
    const HighsInt i = side >> 1;
    const bool upper = side & 1;
    const std::vector<SideRec>& recs =
        upper ? colUpperRecs_[i] : colLowerRecs_[i];
    // the side's best node bound (its histogram, rebuilt from the
    // records only when the nodes at all its held values left)
    const size_t sideIdx = 2 * size_t(i) + (upper ? 1 : 0);
    int32_t h = sideHist_[sideIdx];
    if (h == -1 || hists_[h].size == 0) {
      if (h == -1) {
        if (!freeHists_.empty()) {
          h = freeHists_.back();
          freeHists_.pop_back();
        } else {
          h = (int32_t)hists_.size();
          hists_.emplace_back();
        }
        sideHist_[sideIdx] = h;
      }
      sideHistogram(recs, upper, hists_[h]);
    }
    assert(hists_[h].size > 0);
    const double best = hists_[h].val[0];
    if (!upper) {
      if (!(best > globaldomain.col_lower_[i])) continue;
      globaldomain.changeBound(HighsBoundType::kLower, i, best,
                               HighsDomain::Reason::unspecified());
    } else {
      if (!(best < globaldomain.col_upper_[i])) continue;
      globaldomain.changeBound(HighsBoundType::kUpper, i, best,
                               HighsDomain::Reason::unspecified());
    }
    if (globaldomain.infeasible()) break;
  }
}

// The best node bounds of a side and the number of open nodes at each
// (SideHist).  Along a node's chain its records on the side telescope:
// sum over them of ([val == v] - [predVal == v]) is 1 exactly when its
// last record (its bound) has value v, so the nodes at v number
// sum_r below(r.seg) * ([r.val == v] - [r.predVal == v]): one pass with a
// value -> count table (values compared with ==, so -0.0 counts as 0.0).
void HighsNodeQueue::sideHistogram(const std::vector<SideRec>& recs,
                                   bool upper, SideHist& out) {
  size_t cap = 16;
  while (cap < 2 * recs.size()) cap <<= 1;
  if (extKeys_.size() < cap) {
    extKeys_.resize(cap);
    extCounts_.resize(cap);
    extStamps_.assign(cap, 0);
    extStamp_ = 0;
  }
  if (++extStamp_ == 0) {
    std::fill(extStamps_.begin(), extStamps_.end(), 0);
    extStamp_ = 1;
  }
  const size_t mask = cap - 1;
  auto add = [&](double v, int64_t b) {
    if (v == 0.0) v = 0.0;  // one key for both zeros
    uint64_t bits;
    std::memcpy(&bits, &v, sizeof(bits));
    size_t h = size_t((bits * 0x9E3779B97F4A7C15ull) >> 20) & mask;
    while (extStamps_[h] == extStamp_ && extKeys_[h] != v) h = (h + 1) & mask;
    if (extStamps_[h] != extStamp_) {
      extStamps_[h] = extStamp_;
      extKeys_[h] = v;
      extCounts_[h] = 0;
      extUsed_.push_back(h);
    }
    extCounts_[h] += b;
  };
  const double none = upper ? kHighsInf : -kHighsInf;
  extUsed_.clear();
  for (const SideRec& r : recs) {
    const int64_t b = segBelow_[r.seg];
    add(r.val, b);
    if (r.predVal != none) add(r.predVal, -b);
  }
  out.size = 0;
  out.complete = true;
  for (size_t slot : extUsed_) {
    if (extCounts_[slot] <= 0) continue;
    const double v = extKeys_[slot];
    int i = 0;
    while (i < out.size && histBetter(out.val[i], v, upper)) ++i;
    if (out.size == kHistSize) {
      out.complete = false;
      if (i == kHistSize) continue;
      --out.size;
    }
    for (int j = out.size; j > i; --j) {
      out.val[j] = out.val[j - 1];
      out.cnt[j] = out.cnt[j - 1];
    }
    out.val[i] = v;
    out.cnt[i] = extCounts_[slot];
    ++out.size;
  }
}


// Appends to segment sid the entries of the stack range [a, b) that are the
// last entry of their side in the range (every node holding the segment
// holds all of it, so the others are superseded in each of them), in stack
// order; a stored entry's previous entry is the last entry of its side
// before a.
void HighsNodeQueue::appendCompacted(const HighsDomain& dom, int32_t sid,
                                     HighsInt a, HighsInt b) {
  const std::vector<HighsDomainChange>& stack = dom.getDomainChangeStack();
  const std::vector<std::pair<double, HighsInt>>& prev =
      dom.getPreviousBounds();
  if (++buildStamp_ == 0) {
    std::fill(buildColStamp_.begin(), buildColStamp_.end(), 0);
    std::fill(buildRowStamp_.begin(), buildRowStamp_.end(), 0);
    buildStamp_ = 1;
  }
  unitKeep_.assign(b - a, 0);
  size_t numKept = 0;
  for (HighsInt i = b - 1; i >= a; --i) {
    const HighsDomainChange& c = stack[i];
    const size_t side =
        2 * size_t(c.column) + (c.boundtype == HighsBoundType::kUpper ? 1 : 0);
    std::vector<uint32_t>& stamps = c.isRow ? buildRowStamp_ : buildColStamp_;
    if (stamps.size() <= side) stamps.resize(2 * side + 2, 0);
    if (stamps[side] == buildStamp_) continue;
    stamps[side] = buildStamp_;
    unitKeep_[i - a] = 1;
    ++numKept;
  }
  segs_[sid].entries.reserve(segs_[sid].entries.size() + numKept);
  if (segs_[sid].keepRaw)
    segs_[sid].raw.reserve(segs_[sid].raw.size() + numKept);
  for (HighsInt i = a; i < b; ++i) {
    if (!unitKeep_[i - a]) continue;
    HighsInt p = prev[i].second;
    while (p >= a) p = prev[p].second;
    const bool hasPred = p != -1;
    const bool upper = stack[i].boundtype == HighsBoundType::kUpper;
    pushSegEntry(sid, stack[i], dom.onBranchChain(i), hasPred,
                 hasPred ? stack[p].boundval
                         : (upper ? kHighsInf : -kHighsInf),
                 i);
  }
}

// The stack holds segment x (the compacted stretch [A, E) of an earlier
// stack) only up to position p, A < p < E.  x becomes the stretch [A, p)
// compacted: its entries before p, plus, for each side of its entries from
// p on, the last entry of the stack before p (which x dropped as
// superseded at or after p) -- found from the stack's current entry of the
// side along the previous-entry chain, so the cost is that of x's entries,
// not of the stretch.  A new child takes the entries from p on with x's
// children, leaf nodes and count; its first entry of a side that x now
// holds follows x's entry (each chain keeps one first entry per side, every
// node's bound and the reduced size of every chain are unchanged).
int32_t HighsNodeQueue::splitRebuild(const HighsDomain& dom, int32_t x,
                                     HighsInt p) {
  const std::vector<HighsDomainChange>& stack = dom.getDomainChangeStack();
  const std::vector<std::pair<double, HighsInt>>& prev =
      dom.getPreviousBounds();
  const int32_t y = allocSegment(-1);
  Segment& g = segs_[x];
  Segment& t = segs_[y];
  const HighsInt A = g.rawBegin;
  assert(A < p && p < g.rawEnd);
  // entries are in stack order: the moved ones start at the first at p
  assert(g.keepRaw && g.raw.size() == g.entries.size());
  const int32_t t0 =
      int32_t(std::lower_bound(g.raw.begin(), g.raw.end(), (int32_t)p) -
              g.raw.begin());
  t.entries.assign(g.entries.begin() + t0, g.entries.end());
  g.entries.resize(t0);
  g.raw.resize(t0);
  const int32_t numMoved = t.entries.size();
  for (int32_t j = 0; j != numMoved; ++j) {
    const SegEntry& e = t.entries[j];
    if (e.flags() & kSegRow) continue;
    SideRec& r = ((e.flags() & kSegUpper) ? colUpperRecs_[e.index()]
                                          : colLowerRecs_[e.index()])[e.recPos];
    r.seg = y;
    r.idx = j;
  }
  t.redSize = g.redSize;
  segBelow_[y] = segBelow_[x];
  t.parent = x;
  t.firstChild = g.firstChild;
  t.rawBegin = p;
  t.rawEnd = g.rawEnd;
  for (int32_t c = t.firstChild; c != -1; c = segs_[c].nextSib)
    segs_[c].parent = y;
  g.firstChild = y;
  t.firstLeaf = g.firstLeaf;
  for (int64_t n = t.firstLeaf; n != -1; n = nodePath_[n].nextLeaf)
    nodePath_[n].seg = y;
  g.firstLeaf = -1;
  g.rawEnd = p;
  g.uid = nextSegUid_++;

  // the entries x gains: per moved side, its last entry in [A, p) (with the
  // moved entry of the side: its previous entry, before the fix-up below,
  // is the last one before A, the gained entry's)
  splitAdd_.clear();
  for (int32_t j = 0; j != numMoved; ++j) {
    const SegEntry& e = segs_[y].entries[j];
    const HighsDomainChange c(e.val, e.index(),
                              (e.flags() & kSegUpper) ? HighsBoundType::kUpper
                                                      : HighsBoundType::kLower,
                              (e.flags() & kSegRow) != 0);
    HighsInt pos = dom.currentPosition(c);
    while (pos >= p) pos = prev[pos].second;
    if (pos >= A) splitAdd_.emplace_back(pos, j);
  }
  std::sort(splitAdd_.begin(), splitAdd_.end());
  // x's first entries before the split, less the moved ones
  HighsInt movedFirsts = 0;
  for (const SegEntry& e : segs_[y].entries)
    movedFirsts += (e.flags() & kSegFirst) != 0;
  const HighsInt parentRed =
      segs_[x].parent == -1 ? 0 : segs_[segs_[x].parent].redSize;
  const HighsInt keptFirsts = segs_[y].redSize - parentRed - movedFirsts;
  // merge the gained entries into x's remaining ones, in stack order: only
  // the entries from the first gained position on move
  HighsInt firstsAdded = 0;
  if (buildStamp_ > 0xFFFFFFF0u) {
    std::fill(buildColStamp_.begin(), buildColStamp_.end(), 0);
    std::fill(buildRowStamp_.begin(), buildRowStamp_.end(), 0);
    buildStamp_ = 0;
  }
  const uint32_t held = ++buildStamp_;  // the sides of the gained entries
  if (!splitAdd_.empty()) {
    std::vector<SegEntry>& ent = segs_[x].entries;
    std::vector<int32_t>& raw = segs_[x].raw;
    const int32_t m = int32_t(
        std::lower_bound(raw.begin(), raw.end(), (int32_t)splitAdd_[0].first) -
        raw.begin());
    splitMerged_.assign(ent.begin() + m, ent.end());
    splitMergedRaw_.assign(raw.begin() + m, raw.end());
    ent.resize(m);
    raw.resize(m);
    ent.reserve(m + splitMerged_.size() + splitAdd_.size());
    raw.reserve(m + splitMerged_.size() + splitAdd_.size());
    auto place = [&](const SegEntry& e, int32_t rawPos) {
      segs_[x].entries.push_back(e);
      segs_[x].raw.push_back(rawPos);
      if (!(e.flags() & kSegRow)) {
        SideRec& r = ((e.flags() & kSegUpper) ? colUpperRecs_[e.index()]
                                              : colLowerRecs_[e.index()])[e.recPos];
        r.idx = (int32_t)segs_[x].entries.size() - 1;
      }
    };
    auto addFromStack = [&](const std::pair<HighsInt, int32_t>& add) {
      const HighsInt i = add.first;
      const SegEntry& moved = segs_[y].entries[add.second];
      const bool hasPred = !(moved.flags() & kSegFirst);
      const HighsDomainChange& c = stack[i];
      const bool upper = c.boundtype == HighsBoundType::kUpper;
      double predVal = upper ? kHighsInf : -kHighsInf;
      if (hasPred && !c.isRow)
        predVal = ((moved.flags() & kSegUpper) ? colUpperRecs_[moved.index()]
                                               : colLowerRecs_[moved.index()])
                      [moved.recPos].predVal;
      segs_[x].entries.push_back(makeEntry(
          x, (int32_t)segs_[x].entries.size(), c, dom.onBranchChain(i),
          hasPred, predVal));
      segs_[x].raw.push_back((int32_t)i);
      if (!hasPred) ++firstsAdded;
      const size_t side = 2 * size_t(c.column) + (upper ? 1 : 0);
      std::vector<uint32_t>& stamps = c.isRow ? buildRowStamp_ : buildColStamp_;
      if (stamps.size() <= side) stamps.resize(2 * side + 2, 0);
      stamps[side] = held;
      if (!c.isRow) {
        if (buildColVal_.size() < stamps.size())
          buildColVal_.resize(stamps.size());
        buildColVal_[side] = c.boundval;
      }
    };
    size_t a = 0;
    for (size_t j = 0; j != splitMerged_.size(); ++j) {
      while (a < splitAdd_.size() && splitAdd_[a].first < splitMergedRaw_[j])
        addFromStack(splitAdd_[a++]);
      place(splitMerged_[j], splitMergedRaw_[j]);
    }
    while (a < splitAdd_.size()) addFromStack(splitAdd_[a++]);
  }
  Segment& gx = segs_[x];
  gx.redSize = parentRed + keptFirsts + firstsAdded;

  // the first moved entry of each side x holds now follows x's entry
  const uint32_t seen = ++buildStamp_;
  Segment& tt = segs_[y];
  HighsInt tailFirsts = 0;
  for (int32_t j = 0; j != numMoved; ++j) {
    SegEntry& e = tt.entries[j];
    const uint8_t f = e.flags();
    const size_t side = 2 * size_t(e.index()) + ((f & kSegUpper) ? 1 : 0);
    std::vector<uint32_t>& stamps =
        (f & kSegRow) ? buildRowStamp_ : buildColStamp_;
    if (stamps.size() <= side) stamps.resize(2 * side + 2, 0);
    if (stamps[side] == seen) continue;
    const bool xHolds = stamps[side] == held;
    stamps[side] = seen;
    if (!xHolds) {
      if (f & kSegFirst) ++tailFirsts;
      continue;
    }
    e.packed &= ~(uint32_t(kSegFirst) << 28);
    if (!(f & kSegRow)) {
      SideRec& r = ((f & kSegUpper) ? colUpperRecs_[e.index()]
                                    : colLowerRecs_[e.index()])[e.recPos];
      r.predVal = buildColVal_[side];
      assert((f & kSegUpper) ? e.val <= r.predVal : e.val >= r.predVal);
    }
  }
  assert(tt.redSize == gx.redSize + tailFirsts);
  (void)tailFirsts;
  return y;
}

double HighsNodeQueue::emplaceLocalNode(HighsDomain& localdom,
                                        PathCache& cache,
                                        HighsInt frozenBranchings,
                                        double lower_bound, double estimate,
                                        HighsInt depth, LpStartTag start) {
  const std::vector<HighsDomainChange>& stack = localdom.getDomainChangeStack();
  const std::vector<HighsInt>& bpos = localdom.getBranchingPositions();
  const HighsInt n = stack.size();
  const HighsInt numBranch = bpos.size();
  // the stack the search installed (up to its first own branching): no
  // later stack of this search leaves it inside, so it gets a segment of
  // its own and splits never rebuild it
  const HighsInt frozen = std::min(frozenBranchings, numBranch);
  const HighsInt frozenEnd = frozen < numBranch ? bpos[frozen] : n;

  if (cache.queue != this) {
    cache.queue = this;
    cache.ords.clear();
    cache.raw.clear();
    cache.rawChain.clear();
  }
  // The stack is the last queued one up to the floor: positions below the
  // domain's floor are unchanged since then, and from there on as far as
  // the entries the search popped were pushed again equal (compared with
  // the copy of the last queued stack, branching chain flag included).
  HighsInt floor = std::min<HighsInt>(localdom.takeStackFloor(),
                                      (HighsInt)cache.raw.size());
  {
    const HighsInt lim = std::min<HighsInt>(n, (HighsInt)cache.raw.size());
    while (floor < lim) {
      const HighsDomainChange& a = stack[floor];
      const HighsDomainChange& b = cache.raw[floor];
      if (std::memcmp(&a.boundval, &b.boundval, sizeof(double)) != 0 ||
          a.column != b.column || a.boundtype != b.boundtype ||
          a.isRow != b.isRow ||
          localdom.onBranchChain(floor) != bool(cache.rawChain[floor]))
        break;
      ++floor;
    }
  }
  cache.raw.resize(floor);
  cache.rawChain.resize(floor);
  cache.raw.insert(cache.raw.end(), stack.begin() + floor, stack.end());
  for (HighsInt i = floor; i < n; ++i)
    cache.rawChain.push_back(localdom.onBranchChain(i));

  // The chain of the last queued stack, as far as it still holds this one:
  // a segment whose stretch ends at or below the floor holds it (the stack
  // there is the one it was built from); the one the floor falls inside is
  // split at the floor.
  int32_t parent = -1;
  size_t k = 0;
  for (; k < cache.ords.size(); ++k) {
    const PathCache::Ord& o = cache.ords[k];
    if (o.seg >= (int32_t)segs_.size() || segs_[o.seg].uid != o.uid ||
        segs_[o.seg].parent != parent)
      break;
    const Segment& g = segs_[o.seg];
    if (g.rawEnd <= floor) {
      parent = o.seg;
      continue;
    }
    if (g.rawBegin < floor && g.keepRaw) {
      splitRebuild(localdom, o.seg, floor);
      parent = o.seg;
      cache.ords[k].uid = segs_[o.seg].uid;
      ++k;
    }
    break;
  }
  // segments leaving the cache can no longer be split: drop their positions
  for (size_t j = k; j < cache.ords.size(); ++j) {
    const PathCache::Ord& o = cache.ords[j];
    if (o.seg < (int32_t)segs_.size() && segs_[o.seg].uid == o.uid)
      releaseRaw(o.seg);
  }
  cache.ords.resize(k);

  // New segments for the rest, each compacted over its whole stretch (the
  // installed stack's part on its own).
  HighsInt from = parent == -1 ? 0 : segs_[parent].rawEnd;
  while (from < n) {
    const HighsInt end = from < frozenEnd ? frozenEnd : n;
    const int32_t sid = allocSegment(parent);
    segs_[sid].rawBegin = from;
    segs_[sid].rawEnd = end;
    segs_[sid].keepRaw = true;
    appendCompacted(localdom, sid, from, end);
    assert(!segs_[sid].entries.empty());
    cache.ords.push_back(PathCache::Ord{sid, segs_[sid].uid});
    parent = sid;
    from = end;
  }

  const HighsInt stackSize = parent == -1 ? 0 : segs_[parent].redSize;
  const int64_t pos =
      placeNode(lower_bound, estimate, depth, std::move(start), stackSize);
  attachNode(pos, parent);
  const double treeweight = link(pos);
  publishTally();

  if (selfCheck_) {
    // the chain against the stack's own reduction
    std::vector<HighsInt> refBranch;
    std::vector<HighsDomainChange> ref =
        localdom.getReducedDomainChangeStack(refBranch);
    std::vector<HighsDomainChange> got;
    std::vector<HighsInt> gotBranch;
    materialize(parent, got, gotBranch);
    if (got == ref && gotBranch == refBranch &&
        (HighsInt)ref.size() == stackSize) {
      checkRef_[pos] = std::make_pair(std::move(ref), std::move(refBranch));
      // the index too, often while the queue is small
      if (numNodes() < 256 || (++numSelfChecked_ & 255) == 0) validateIndex();
    } else {
      std::fprintf(stderr,
                   "BEERS_NODE_STACK_CHECK: queued stack mismatch (ref %d/%d, "
                   "got %d/%d, size %d)\n",
                   (int)ref.size(), (int)refBranch.size(), (int)got.size(),
                   (int)gotBranch.size(), (int)stackSize);
      std::abort();
    }
  }
  return treeweight;
}

// BEERS_NODE_STACK_CHECK: the per-column index against the open nodes' stacks
// (materialised): per side the number of nodes holding it, the extreme
// node bounds and their counts where a histogram is kept, sideHistogram,
// and the
// record counts above the smallest / below the largest node bound.
void HighsNodeQueue::validateIndex() {
  struct SideInfo {
    int64_t holders = 0;
    double lo = kHighsInf, hi = -kHighsInf;
    int64_t loCnt = 0, hiCnt = 0;
    std::vector<double> vals;
  };
  std::vector<SideInfo> info(2 * size_t(numCol));
  std::vector<HighsDomainChange> stk;
  std::vector<HighsInt> br;
  for (int64_t node = 0; node != (int64_t)nodes.size(); ++node) {
    if (node >= (int64_t)nodePath_.size() || nodePath_[node].seg == -1)
      continue;
    materialize(nodePath_[node].seg, stk, br);
    for (const HighsDomainChange& c : stk) {
      if (c.isRow) continue;
      const bool up = c.boundtype == HighsBoundType::kUpper;
      SideInfo& si = info[2 * size_t(c.column) + up];
      ++si.holders;
      si.vals.push_back(c.boundval);
      if (c.boundval < si.lo) si.lo = c.boundval, si.loCnt = 0;
      if (c.boundval == si.lo) ++si.loCnt;
      if (c.boundval > si.hi) si.hi = c.boundval, si.hiCnt = 0;
      if (c.boundval == si.hi) ++si.hiCnt;
    }
  }
  auto fail = [&](const char* what, HighsInt col, bool up) {
    std::fprintf(stderr, "BEERS_NODE_STACK_CHECK: index %s wrong, col %d %s\n",
                 what, (int)col, up ? "upper" : "lower");
    std::abort();
  };
  for (HighsInt col = 0; col != numCol; ++col)
    for (int up = 0; up != 2; ++up) {
      const SideInfo& si = info[2 * size_t(col) + up];
      const std::vector<SideRec>& recs =
          up ? colUpperRecs_[col] : colLowerRecs_[col];
      if ((up ? colUpperCount_[col] : colLowerCount_[col]) != si.holders)
        fail("count", col, up);
      if (si.holders == 0) continue;
      const double ext = up ? si.hi : si.lo;
      const int64_t extCnt = up ? si.hiCnt : si.loCnt;
      // the brute-force histogram, best first
      std::vector<double> vs = si.vals;
      std::sort(vs.begin(), vs.end());
      if (up) std::reverse(vs.begin(), vs.end());
      std::vector<std::pair<double, int64_t>> brute;
      for (double v : vs) {
        if (!brute.empty() && brute.back().first == v)
          ++brute.back().second;
        else
          brute.emplace_back(v, 1);
      }
      auto checkHist = [&](const SideHist& hh, const char* what) {
        if (hh.size == 0 && !hh.complete) return;  // to be rebuilt
        if (hh.complete && hh.size != (int)brute.size())
          fail(what, col, up);
        for (int j = 0; j < hh.size; ++j)
          if (j >= (int)brute.size() || hh.val[j] != brute[j].first ||
              hh.cnt[j] != brute[j].second)
            fail(what, col, up);
      };
      const int32_t hidx = sideHist_[2 * size_t(col) + up];
      if (hidx != -1) checkHist(hists_[hidx], "histogram");
      SideHist fresh;
      sideHistogram(recs, up, fresh);
      checkHist(fresh, "sideHistogram");
      if (fresh.size == 0 || fresh.val[0] != ext || fresh.cnt[0] != extCnt)
        fail("sideHistogram extreme", col, up);
      // nodes strictly beyond the extreme
      int64_t beyond = 0;
      for (double v : si.vals) beyond += up ? v < ext : v > ext;
      if ((up ? countBelow(recs, ext) : countAbove(recs, ext)) !=
          beyond)
        fail("count beyond", col, up);
    }
}

// BEERS_NODE_STACK_CHECK: the stack a node gets back at pop is the one it
// was queued with (splits rebuild segments other nodes share).
void HighsNodeQueue::checkPopped(int64_t node) {
  auto it = checkRef_.find(node);
  if (it == checkRef_.end()) return;  // queued whole (emplaceNode)
  if (nodes[node].domchgstack != it->second.first ||
      nodes[node].branchings != it->second.second) {
    std::fprintf(stderr,
                 "BEERS_NODE_STACK_CHECK: popped stack differs from the queued "
                 "one (%d/%d against %d/%d)\n",
                 (int)nodes[node].domchgstack.size(),
                 (int)nodes[node].branchings.size(),
                 (int)it->second.first.size(), (int)it->second.second.size());
    std::abort();
  }
}

double HighsNodeQueue::heapBytes() const {
  double b = double(nodes.capacity()) * sizeof(OpenNode);
  for (const OpenNode& n : nodes)
    b += double(n.domchgstack.capacity()) * sizeof(HighsDomainChange) +
         double(n.branchings.capacity()) * sizeof(HighsInt);
  b += double(segs_.capacity()) * sizeof(Segment) +
       double(segBelow_.capacity()) * sizeof(int64_t);
  for (const Segment& g : segs_)
    b += double(g.entries.capacity()) * sizeof(SegEntry);
  for (const std::vector<SideRec>& r : colLowerRecs_)
    b += double(r.capacity()) * sizeof(SideRec);
  for (const std::vector<SideRec>& r : colUpperRecs_)
    b += double(r.capacity()) * sizeof(SideRec);
  b += double(nodePath_.capacity()) * sizeof(NodePath);
  return b;
}

HighsNodeQueue::~HighsNodeQueue() {
  static const bool stats = std::getenv("BEERS_NODE_STACK_STATS") != nullptr;
  if (!stats || numNodes() == 0) return;
  const double bytes = heapBytes();
  std::fprintf(stderr,
               "BEERS_NODE_STACK_STATS open=%lld stored=%lld segments=%lld "
               "heap=%.1f MiB per_open=%.2f KiB\n",
               (long long)numNodes(), (long long)numDomchgs,
               (long long)numSegs_, bytes / 1048576.0,
               bytes / 1024.0 / double(numNodes()));
}
