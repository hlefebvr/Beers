/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Forked from HiGHS 1.15.1 highs/mip/HighsNodeQueue.h; modified for Beers.

#ifndef HIGHS_NODE_QUEUE_H_
#define HIGHS_NODE_QUEUE_H_

#include <atomic>
#include <cassert>
#include <cstdint>
#include <functional>
#include <queue>
#include <set>
#include <unordered_map>
#include <vector>

#include "lp_data/HConst.h"
#include "beers/lp_iface/LpSolverTypes.h"
#include "mip/HighsDomainChange.h"
#include "util/HighsCDouble.h"
#include "util/HighsRbTree.h"

class HighsDomain;
class HighsLpRelaxation;

class HighsNodeQueue {
 public:
  // Running totals over several queues that one thread each mutates while
  // other threads read the totals (the asynchronous tree's worker queues:
  // the tree memory limit and the solving report).  A queue attached with
  // setSharedTally adds the change of its estimatedBytes() and its
  // footprint().bytes to the totals after every mutation, one relaxed
  // atomic add each, so a reader sees each queue as of its last mutation.
  struct SharedTally {
    std::atomic<int64_t> estimatedBytes{0};
    std::atomic<int64_t> footprintBytes{0};
    // the largest footprintBytes total seen
    std::atomic<int64_t> peakFootprintBytes{0};
  };
  // Attach (nullptr: detach) the queue to a tally: its current contribution
  // leaves the old tally and enters the new one.  Only the thread that
  // mutates the queue may call it.  Detach before the queue is destroyed,
  // moved or swapped: the attachment moves with the queue's members.
  void setSharedTally(SharedTally* tally);

  // An open node.  While it is queued its stack lives in the queue's path
  // tree (below) and domchgstack and branchings are empty; popBestNode and
  // popBestBoundNode fill them with the node's reduced stack.
  struct OpenNode {
    std::vector<HighsDomainChange> domchgstack;
    std::vector<HighsInt> branchings;
    double lower_bound;
    double estimate;
    HighsInt depth;
    // length of the node's reduced stack, which breaks lower-bound and
    // estimate ties in the queue's orders
    HighsInt stackSize;
    highs::RbTreeLinks<int64_t> lowerLinks;
    highs::RbTreeLinks<int64_t> hybridEstimLinks;
    // The state the parent's basis came from (Highs::preferSimplexStart).
    LpStartTag start;

    OpenNode()
        : domchgstack(),
          branchings(),
          lower_bound(-kHighsInf),
          estimate(-kHighsInf),
          depth(0),
          stackSize(0),
          lowerLinks(),
          hybridEstimLinks() {}

    OpenNode(double lower_bound, double estimate, HighsInt depth,
             HighsInt stackSize)
        : domchgstack(),
          branchings(),
          lower_bound(lower_bound),
          estimate(estimate),
          depth(depth),
          stackSize(stackSize),
          lowerLinks(),
          hybridEstimLinks() {}

    OpenNode& operator=(OpenNode&& other) = default;
    OpenNode(OpenNode&&) = default;

    OpenNode& operator=(const OpenNode& other) = delete;
    OpenNode(const OpenNode&) = delete;
  };

  void checkGlobalBounds(HighsInt col, double lb, double ub, double feastol,
                         HighsCDouble& treeweight);

  // Path tree.  A node's raw stack (HighsDomain::domchgstack_, every change
  // on its root path, superseded ones included) is held by a chain of
  // segments, each the stretch [rawBegin, rawEnd) of the stack it was built
  // from, compacted: per side only its last entry in the stretch.  Every
  // node holding a segment holds its whole stretch, so the dropped entries
  // are superseded in each of them.  A queued node references only its last
  // segment, so siblings and descendants share every segment up to where
  // their stacks differ.  A segment lives while an open node below it does
  // (segBelow_).  The per-column index files one record per stored entry;
  // see the .cpp for how the counts, the prune and the global-bound
  // deduction read it.
  //
  // The search remembers the chain of the last stack it queued (PathCache)
  // and the stack itself; the domain reports the lowest stack length since
  // then (HighsDomain::takeStackFloor), and the floor rises over the entries
  // popped and pushed again equal.  A segment of the chain whose stretch
  // ends at or below that floor holds the new stack's stretch; the one
  // the floor falls inside is split there (splitRebuild); the rest of the
  // stack gets new segments, the installed node's stack apart from what the
  // search adds below it.  When nodes leave, a segment left with one child
  // and no node of its own absorbs the child (mergeOnlyChild), so a chain
  // nothing branches off any more is stored compacted as a whole.
  struct PathCache {
    const HighsNodeQueue* queue = nullptr;
    // the chain of segments of the last stack queued (segment id and uid)
    struct Ord {
      int32_t seg;
      uint64_t uid;
    };
    std::vector<Ord> ords;
    // the last queued stack and per entry whether it is on its side's
    // branching chain
    std::vector<HighsDomainChange> raw;
    std::vector<uint8_t> rawChain;
  };
  // frozenBranchings: the branchings of the local stack the search cannot
  // backtrack (those of the node it installed): the stack up to the next
  // branching gets a segment of its own.  Takes the domain's stack floor.
  // BEERS_NODE_STACK_CHECK=1 compares the stored chain with the stack's
  // reduction (getReducedDomainChangeStack), every pop with the stack the
  // node was queued with, and the per-column index with the open nodes'
  // stacks (validateIndex), and aborts on a mismatch.
  double emplaceLocalNode(HighsDomain& localdom, PathCache& cache,
                          HighsInt frozenBranchings, double lower_bound,
                          double estimate, HighsInt depth, LpStartTag start);

 private:
  class NodeLowerRbTree;
  class NodeHybridEstimRbTree;
  class SuboptimalNodeRbTree;

  // 16 bytes: the value, the column (row when kSegRow) in the low 28 bits
  // and the flags kSegUpper | kSegRow | kSegChain | kSegFirst in the high 4,
  // and the position of the entry's record in its side (columns)
  struct SegEntry {
    double val;
    uint32_t packed;
    int32_t recPos;
    HighsInt index() const { return HighsInt(packed & kSegIndexMask); }
    uint8_t flags() const { return uint8_t(packed >> 28); }
  };
  static constexpr uint32_t kSegIndexMask = (uint32_t(1) << 28) - 1;
  static constexpr uint8_t kSegUpper = 1;
  static constexpr uint8_t kSegRow = 2;
  static constexpr uint8_t kSegChain = 4;  // on its side's branching chain
  static constexpr uint8_t kSegFirst = 8;  // first stored entry of its side
  // A run of whole ordinals of a stack (a segment is created for the new
  // tail of a queued stack and split at an ordinal boundary when a later
  // stack leaves it there).
  struct Segment {
    std::vector<SegEntry> entries;
    int64_t firstLeaf = -1;       // open nodes whose last segment this is
    uint64_t uid = 0;
    int32_t parent = -1;
    int32_t firstChild = -1;
    int32_t nextSib = -1;
    int32_t prevSib = -1;
    HighsInt redSize = 0;  // reduced stack size of the chain ending here
    HighsInt rawBegin = 0;  // the stretch [rawBegin, rawEnd) of the stack it
    HighsInt rawEnd = 0;    // was built from (compacted)
    // per entry its stack position, kept while a search's cache holds the
    // segment (only then can it be split); empty otherwise
    std::vector<int32_t> raw;
    bool keepRaw = false;
  };
  // One record per stored column entry: its value, the value of the
  // previous stored entry of its side on the chain (-inf / +inf: none) and
  // where the entry sits.
  struct SideRec {
    double val;
    double predVal;
    int32_t seg;
    int32_t idx;
  };
  // a queued node's last segment and its neighbours in the segment's list
  // of leaf nodes
  struct NodePath {
    int32_t seg = -1;
    int64_t prevLeaf = -1;
    int64_t nextLeaf = -1;
  };
  // BEERS_NODE_STACK_CHECK (see emplaceLocalNode)
  bool selfCheck_ = selfCheckFromEnv();
  int64_t numSelfChecked_ = 0;
  static bool selfCheckFromEnv();
  std::vector<Segment> segs_;
  // per segment: the open nodes whose chain holds it (apart from the
  // segment headers for the record scans' locality)
  std::vector<int64_t> segBelow_;
  std::vector<int32_t> freeSegs_;
  int64_t numSegs_ = 0;
  int64_t numRecs_ = 0;          // index records (stored column entries)
  int64_t numChainEntries_ = 0;  // stored entries on a branching chain
  uint64_t nextSegUid_ = 1;
  std::vector<std::vector<SideRec>> colLowerRecs_;
  std::vector<std::vector<SideRec>> colUpperRecs_;
  // per column: open nodes with a stored entry on its lower / upper side
  // (numNodesUp / numNodesDown), kept by attach and detach
  std::vector<int64_t> colLowerCount_;
  std::vector<int64_t> colUpperCount_;
  // Per column side with a histogram (sideHist_, -1: none): the best node
  // bounds and their node counts (see histAdd).  Kept by attach and detach
  // for the sides the deduction asked for (held by every open node at the
  // time), rebuilt from the records when all its held values left, freed
  // when the side's last holder leaves.
  static constexpr int kHistSize = 8;
  struct SideHist {
    double val[kHistSize];
    int64_t cnt[kHistSize];
    int32_t size = 0;
    bool complete = false;
  };
  std::vector<int32_t> sideHist_;
  std::vector<SideHist> hists_;
  std::vector<int32_t> freeHists_;
  static bool histBetter(double a, double b, bool upper);
  static void histAdd(SideHist& h, double v, bool upper);
  static void histRemove(SideHist& h, double v);
  // per column side: the walk that last saw it (chainSides)
  std::vector<uint32_t> sideStamp_;
  uint32_t curStamp_ = 0;
  std::vector<NodePath> nodePath_;
  // scratch for materialisation and the deduction
  std::vector<int32_t> chainScratch_;
  std::vector<int64_t> colSideLast_;
  std::vector<int64_t> rowSideLast_;
  std::vector<double> valScratch_;
  std::vector<int64_t> dfsScratch_;

  int32_t allocSegment(int32_t parent);
  void freeSegment(int32_t seg);
  void dropEntry(const SegEntry& e);
  void checkPopped(int64_t node);
  void validateIndex();
  // BEERS_NODE_STACK_CHECK: the stack each node from the search was queued
  // with
  std::unordered_map<int64_t, std::pair<std::vector<HighsDomainChange>,
                                        std::vector<HighsInt>>>
      checkRef_;
  void appendCompacted(const HighsDomain& dom, int32_t sid, HighsInt a,
                       HighsInt b);
  int32_t splitRebuild(const HighsDomain& dom, int32_t x, HighsInt p);
  SegEntry makeEntry(int32_t seg, int32_t idx, const HighsDomainChange& chg,
                     bool chain, bool hasPred, double predVal);
  void releaseRaw(int32_t seg);
  void mergeOnlyChild(int32_t p);
  void pushSegEntry(int32_t seg, const HighsDomainChange& chg, bool chain,
                    bool hasPred, double predVal, HighsInt rawPos);
  void attachNode(int64_t node, int32_t leaf);
  void detachNode(int64_t node);
  // attach (delta 1) / detach (delta -1) of a node with this chain: the
  // side counts and the side histograms
  void chainSides(int32_t leaf, int64_t delta);
  void materialize(int32_t leaf, std::vector<HighsDomainChange>& stack,
                   std::vector<HighsInt>& branchings);
  void collectSubtreeNodes(int32_t seg, std::set<int64_t>& out);
  // open nodes whose bound on the side is above (below) val
  int64_t countAbove(const std::vector<SideRec>& recs, double val) const;
  int64_t countBelow(const std::vector<SideRec>& recs, double val) const;
  void sideHistogram(const std::vector<SideRec>& recs, bool upper,
                     SideHist& out);
  // scratch of the compaction, splits and merges
  std::vector<uint32_t> buildColStamp_;
  std::vector<uint32_t> buildRowStamp_;
  uint32_t buildStamp_ = 0;
  std::vector<uint8_t> unitKeep_;
  std::vector<double> buildColVal_;
  std::vector<int32_t> buildColAt_;
  std::vector<int32_t> buildRowAt_;
  std::vector<std::pair<HighsInt, int32_t>> splitAdd_;
  std::vector<SegEntry> splitMerged_;
  std::vector<int32_t> splitMergedRaw_;
  // scratch of sideHistogram: an open-addressing value -> count table
  std::vector<double> extKeys_;
  std::vector<int64_t> extCounts_;
  std::vector<uint32_t> extStamps_;
  uint32_t extStamp_ = 0;
  std::vector<size_t> extUsed_;
  void deduceGlobalBounds(HighsDomain& globaldomain, int64_t anyNode,
                          size_t numopennodes);

  // setSharedTally: the attached tally and what this queue added to it
  SharedTally* tally_ = nullptr;
  int64_t tallyEstimated_ = 0;
  int64_t tallyFootprint_ = 0;
  void publishTallySlow();
  void publishTally() {
    if (tally_ != nullptr) publishTallySlow();
  }

  std::vector<OpenNode> nodes;
  // The stored path-tree entries (see estimatedBytes); the largest
  // footprint bytes seen (kept across clear()).
  int64_t numDomchgs = 0;
  double peakBytes = 0.0;
  std::priority_queue<int64_t, std::vector<int64_t>, std::greater<int64_t>>
      freeslots;

  // per column: >= every lower-side value / <= every upper-side value
  std::vector<double> colLowerPruneEnd;
  std::vector<double> colUpperPruneEnd;
  // scratch: the column sides the global-bound deduction looks at
  std::vector<HighsInt> deduceSides;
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

  double link(int64_t node);
  // a slot holding the node (not linked yet)
  int64_t placeNode(double lower_bound, double estimate, HighsInt depth,
                    LpStartTag&& start, HighsInt stackSize);

  void unlink(int64_t node);
  void unlinkPruned(int64_t node);

 public:
  void setOptimalityLimit(double optimality_limit) {
    this->optimality_limit = optimality_limit;
  }

  double performBounding(double upper_limit);

  void setNumCol(HighsInt numcol);

  // Moves every node of src here, keeping the prefixes its nodes share
  // (each of src's path-tree segments is copied once); src ends empty.
  void absorb(HighsNodeQueue& src);

  double emplaceNode(std::vector<HighsDomainChange>&& domchgs,
                     std::vector<HighsInt>&& branchings, double lower_bound,
                     double estimate, HighsInt depth,
                     LpStartTag start = LpStartTag());

  OpenNode&& popBestNode();

  OpenNode&& popBestBoundNode();

  int64_t numNodesUp(HighsInt col) const { return colLowerCount_[col]; }

  int64_t numNodesDown(HighsInt col) const { return colUpperCount_[col]; }

  // open nodes whose lower bound on col is above val
  int64_t numNodesUp(HighsInt col, double val) const {
    assert(numCol > col);
    return countAbove(colLowerRecs_[col], val);
  }

  // open nodes whose upper bound on col is below val
  int64_t numNodesDown(HighsInt col, double val) const {
    assert(numCol > col);
    return countBelow(colUpperRecs_[col], val);
  }

  double pruneInfeasibleNodes(HighsDomain& globaldomain, double feastol);

  double pruneNode(int64_t nodeId);

  double getBestLowerBound() const;

  HighsInt getBestBoundDomchgStackSize() const;

  void clear();

  int64_t numNodes() const { return nodes.size() - freeslots.size(); }

  // Estimated heap bytes held by the open nodes: per stored entry a 16-byte
  // entry, a 4-byte record position and a 24-byte record (56 with vector
  // slack), per segment a header (~160 with its vectors), and per node an
  // OpenNode slot, its vector headers and its NodePath.  The slot is
  // counted without its LpStartTag; the state a tag keeps alive is the LP
  // solver object's (Highs::simplexRetainedBytes, added by
  // HighsMipSolverData::memoryStop).  The estimate depends only on queue
  // contents, so a limit on it (bilevel_max_tree_memory) is deterministic.
  double estimatedBytes() const {
    constexpr double kBytesPerEntry = 56.0;
    constexpr double kBytesPerSegment = 160.0;
    constexpr double kBytesPerNode =
        double(sizeof(OpenNode) - sizeof(LpStartTag)) + 48.0 +
        double(sizeof(NodePath));
    return kBytesPerEntry * double(numDomchgs) +
           kBytesPerSegment * double(numSegs_) +
           kBytesPerNode * double(numNodes());
  }

  // What the open nodes hold, for the solving report's "Open nodes" line:
  // the distinct stored path-tree entries, those on a branching chain, their
  // index records (the "keys"), and the bytes of the entries, records,
  // segment headers and node slots, by element size (not by vector
  // capacity, so the figure depends only on the queue contents).
  struct Footprint {
    int64_t nodes = 0;
    int64_t domchgs = 0;
    int64_t branchings = 0;
    int64_t keys = 0;
    double bytes = 0.0;
  };
  Footprint footprint() const {
    Footprint f;
    f.nodes = numNodes();
    f.domchgs = numDomchgs;
    f.branchings = numChainEntries_;
    f.keys = numRecs_;
    f.bytes = double(sizeof(SegEntry)) * double(numDomchgs) +
              double(sizeof(SideRec)) * double(numRecs_) +
              double(sizeof(Segment) + sizeof(int64_t)) * double(numSegs_) +
              double(sizeof(OpenNode) + sizeof(NodePath)) * double(f.nodes);
    return f;
  }
  // The largest footprint().bytes since the queue was created.
  double peakFootprintBytes() const { return peakBytes; }
  // Heap bytes the queue's node storage holds now (vector capacities of the
  // node slots, segments and records; an O(queue) walk), for the
  // BEERS_NODE_STACK_STATS report.
  double heapBytes() const;
  ~HighsNodeQueue();
  HighsNodeQueue() = default;
  HighsNodeQueue(HighsNodeQueue&&) = default;
  HighsNodeQueue& operator=(HighsNodeQueue&&) = default;

  int64_t numActiveNodes() const {
    return nodes.size() - freeslots.size() - numSuboptimal;
  }

  bool empty() const { return numActiveNodes() == 0; }
};

#endif
