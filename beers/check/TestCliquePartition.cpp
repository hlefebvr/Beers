// The objective clique partition (HighsCliqueTable::cliquePartition with an
// objective) finds each pivot's neighbours through an index of the pivot's
// cliques when that is cheaper than querying every remaining variable
// (issue #86).  The index must give exactly the partition of the query-only
// code it replaced, so that every tree stays the same.  This test keeps
// that code as a reference (referencePartition below, a copy of the
// pre-#86 routine without the time-limit check) and compares the two on
// random clique tables built twice with the same operations: the order of
// the variables, the partition starts and the neighbourhood query counter
// (it feeds the separation and probing budgets) must all be equal.
//
// The tables mix clique sizes from two to large, duplicate size-two edges,
// complemented literals, cliques that hold a literal together with its
// complement, removed cliques (their slots and ids get reused), variables
// outside every clique and columns outside the objective.  Objective values
// come from a small set so that ties exercise the order of the unstable
// sorts.  Sparse tables make the index answer most pivots, dense ones the
// queries.
//
// The second part guards the time-limit check of #85: with a mipsolver whose
// time limit has run out, the partition is the trivial one (every variable
// on its own), while the same table without a mipsolver or with no limit
// gives a nontrivial one (the control).  The end-to-end guard
// (TestCliquePartitionTimeLimit.cpp) needs a model whose partition is slow;
// this one tests the check whatever the partition costs.
#include <cstdio>
#include <string>
#include <vector>

#include "../extern/pdqsort/pdqsort.h"
#include "Highs.h"
#include "TestUtil.hpp"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsMipSolver.h"
#include "util/HighsRandom.h"

namespace {
using CliqueVar = HighsCliqueTable::CliqueVar;

// The pre-#86 objective partition: every pivot queries every variable left
// in its range.
void referencePartition(HighsCliqueTable& table,
                        const std::vector<double>& objective,
                        std::vector<CliqueVar>& clqVars,
                        std::vector<HighsInt>& partitionStart) {
  table.getRandgen().shuffle(clqVars.data(), clqVars.size());

  pdqsort_branchless(clqVars.begin(), clqVars.end(),
                     [&](CliqueVar v1, CliqueVar v2) {
                       return (2 * v1.val - 1) * objective[v1.col] >
                              (2 * v2.val - 1) * objective[v2.col];
                     });

  std::vector<HighsInt> neighbourhoodInds;
  HighsInt numClqVars = clqVars.size();
  partitionStart.clear();
  HighsInt extensionEnd = numClqVars;
  partitionStart.push_back(0);
  HighsInt lastSwappedIndex = 0;
  for (HighsInt i = 0; i < numClqVars; ++i) {
    if (i == extensionEnd) {
      partitionStart.push_back(i);
      extensionEnd = numClqVars;
      if (lastSwappedIndex >= i)
        pdqsort_branchless(clqVars.begin() + i,
                           clqVars.begin() + lastSwappedIndex + 1,
                           [&](CliqueVar v1, CliqueVar v2) {
                             return (2 * v1.val - 1) * objective[v1.col] >
                                    (2 * v2.val - 1) * objective[v2.col];
                           });
      lastSwappedIndex = 0;
    }
    CliqueVar v = clqVars[i];
    HighsInt extensionStart = i + 1;
    CliqueVar* q = clqVars.data() + extensionStart;
    HighsInt N = extensionEnd - extensionStart;
    // queryNeighbourhood
    neighbourhoodInds.clear();
    if (table.numCliques(v) != 0)
      for (HighsInt j = 0; j < N; ++j)
        if (table.haveCommonClique(table.numNeighbourhoodQueries, v, q[j]))
          neighbourhoodInds.push_back(j);
    // partitionNeighbourhood
    for (size_t j = 0; j < neighbourhoodInds.size(); ++j)
      std::swap(q[j], q[neighbourhoodInds[j]]);
    extensionEnd = extensionStart + neighbourhoodInds.size();
    if (!neighbourhoodInds.empty())
      lastSwappedIndex =
          std::max(neighbourhoodInds.back() + extensionStart, lastSwappedIndex);
  }

  partitionStart.push_back(numClqVars);
}

struct Case {
  HighsInt ncols;
  HighsInt numCliques;
  HighsInt maxCliqueSize;
  double sizeTwoShare;  // of the cliques
  double removeShare;   // of the cliques, removed after all are added
  double objShare;      // of the columns, in the objective
};

// Builds the same table from the same seed every time.  The clique ids are
// tracked next to the table, mirroring doAddClique: a new clique takes the
// last freed id, or the next new one; a clique that holds a literal and its
// complement, or fewer than two distinct literals, is freed at once.
class TableBuilder {
 public:
  TableBuilder(HighsCliqueTable& table) : table(table) {}

  void add(const std::vector<CliqueVar>& clique) {
    HighsInt id;
    if (freeIds.empty()) {
      id = numIds++;
      alive.push_back(false);
    } else {
      id = freeIds.back();
      freeIds.pop_back();
    }
    std::vector<CliqueVar> distinct;
    bool hasComplement = false;
    for (CliqueVar v : clique) {
      bool dup = false;
      for (CliqueVar u : distinct) {
        hasComplement = hasComplement || u == v.complement();
        dup = dup || u == v;
      }
      if (!dup) distinct.push_back(v);
    }
    table.doAddClique(clique.data(), clique.size());
    if (hasComplement || distinct.size() < 2)
      freeIds.push_back(id);
    else
      alive[id] = true;
  }

  // removes a random clique that is alive, if any
  void removeOne(HighsRandom& rng) {
    std::vector<HighsInt> ids;
    for (HighsInt id = 0; id < numIds; ++id)
      if (alive[id]) ids.push_back(id);
    if (ids.empty()) return;
    HighsInt id = ids[rng.integer(ids.size())];
    table.removeClique(id);
    alive[id] = false;
    freeIds.push_back(id);
  }

 private:
  HighsCliqueTable& table;
  HighsInt numIds = 0;
  std::vector<bool> alive;
  std::vector<HighsInt> freeIds;
};

void buildTable(HighsCliqueTable& table, const Case& c, HighsUInt seed) {
  HighsRandom rng(seed);
  TableBuilder builder(table);
  std::vector<CliqueVar> clique;
  std::vector<CliqueVar> lastSizeTwo;
  auto addRandom = [&]() {
    clique.clear();
    if (!lastSizeTwo.empty() && rng.fraction() < 0.05) {
      // a duplicate size-two edge: sizeTwoCliques keeps one id for both
      clique = lastSizeTwo;
    } else {
      HighsInt size = rng.fraction() < c.sizeTwoShare
                          ? 2
                          : 3 + rng.integer(c.maxCliqueSize - 2);
      // cliques are local in the column order, like the rows of a model
      HighsInt base = rng.integer(c.ncols);
      HighsInt window = std::min(c.ncols, 4 * size + 8);
      for (HighsInt j = 0; j < size; ++j) {
        HighsInt col = (base + rng.integer(window)) % c.ncols;
        bool dup = false;
        for (CliqueVar v : clique) dup = dup || v.col == col;
        // a repeated column now and then (the same literal, which shrinks
        // the clique, or its complement, which empties it), else distinct
        if (dup && rng.fraction() >= 0.03) continue;
        clique.emplace_back(col, rng.fraction() < 0.75 ? 1 : 0);
      }
      if (clique.size() < 2) return;
    }
    if (clique.size() == 2) lastSizeTwo = clique;
    builder.add(clique);
  };
  for (HighsInt k = 0; k < c.numCliques; ++k) addRandom();
  // remove some cliques, then add more into the freed slots and ids
  HighsInt numRemove = HighsInt(c.removeShare * c.numCliques);
  for (HighsInt r = 0; r < numRemove; ++r) builder.removeOne(rng);
  for (HighsInt k = 0; k < numRemove; ++k) addRandom();
}

void objectiveVars(const Case& c, HighsUInt seed, std::vector<double>& objective,
                   std::vector<CliqueVar>& clqVars) {
  HighsRandom rng(seed + 7919);
  objective.assign(c.ncols, 0.0);
  clqVars.clear();
  const double values[] = {-3.0, -2.0, -1.0, -0.5, 1.0, 2.0, 2.5, 4.0};
  for (HighsInt col = 0; col < c.ncols; ++col) {
    if (rng.fraction() >= c.objShare) continue;
    objective[col] = values[rng.integer(8)];
    clqVars.emplace_back(col, objective[col] < 0.0);
  }
}

bool compareCase(const Case& c, HighsUInt seed, std::string& what) {
  HighsCliqueTable ref(c.ncols);
  HighsCliqueTable fast(c.ncols);
  buildTable(ref, c, seed);
  buildTable(fast, c, seed);
  std::vector<double> objective;
  std::vector<CliqueVar> refVars;
  objectiveVars(c, seed, objective, refVars);
  std::vector<CliqueVar> fastVars = refVars;
  // the counter starts from what the table's construction left in it
  const int64_t refQueries0 = ref.numNeighbourhoodQueries;
  const int64_t fastQueries0 = fast.numNeighbourhoodQueries;
  std::vector<HighsInt> refStart, fastStart;
  referencePartition(ref, objective, refVars, refStart);
  fast.cliquePartition(objective, fastVars, fastStart);
  bool sameVars = refVars.size() == fastVars.size();
  for (size_t j = 0; sameVars && j < refVars.size(); ++j)
    sameVars = refVars[j] == fastVars[j];
  const bool sameStart = refStart == fastStart;
  const bool sameQueries = ref.numNeighbourhoodQueries - refQueries0 ==
                           fast.numNeighbourhoodQueries - fastQueries0;
  what = std::to_string(refVars.size()) + " vars, " +
         std::to_string(refStart.size() - 1) + " partitions, " +
         std::to_string(ref.numNeighbourhoodQueries - refQueries0) +
         " queries";
  if (!sameVars) what += ", variable order differs";
  if (!sameStart) what += ", partition starts differ";
  if (!sameQueries)
    what += ", query count differs (" +
            std::to_string(fast.numNeighbourhoodQueries - fastQueries0) + ")";
  return sameVars && sameStart && sameQueries;
}
// A chain of overlapping triples x_j + x_{j+1} + x_{j+2} <= 1 with distinct
// costs, partitioned with the given mipsolver; returns the partition count.
HighsInt chainPartitions(HighsInt n, const HighsMipSolver* mipsolver,
                         std::vector<HighsInt>& partitionStart) {
  HighsCliqueTable table(n);
  for (HighsInt j = 0; j + 2 < n; ++j) {
    CliqueVar triple[] = {CliqueVar(j, 1), CliqueVar(j + 1, 1),
                          CliqueVar(j + 2, 1)};
    table.doAddClique(triple, 3);
  }
  std::vector<double> objective(n);
  std::vector<CliqueVar> clqVars;
  for (HighsInt j = 0; j < n; ++j) {
    objective[j] = -double(j + 1);
    clqVars.emplace_back(j, 1);
  }
  table.cliquePartition(objective, clqVars, partitionStart, mipsolver);
  return partitionStart.size() - 1;
}

void checkTimeLimit() {
  using beers_test::check;
  const HighsInt n = 3000;
  HighsLp lp;
  lp.num_col_ = n;
  lp.col_cost_.assign(n, -1.0);
  lp.col_lower_.assign(n, 0.0);
  lp.col_upper_.assign(n, 1.0);
  lp.integrality_.assign(n, HighsVarType::kInteger);
  lp.a_matrix_.start_.assign(n + 1, 0);
  HighsSolution solution;
  HighsCallback callback(nullptr);
  std::vector<HighsInt> start;

  const HighsInt free = chainPartitions(n, nullptr, start);
  std::printf("without a mipsolver: %d partitions of %d variables\n",
              int(free), int(n));
  check(free < n, "control: the chain has a nontrivial partition");

  HighsOptions noLimit;
  HighsMipSolver noLimitSolver(callback, noLimit, lp, solution);
  check(chainPartitions(n, &noLimitSolver, start) == free,
        "control: without a time limit the mipsolver changes nothing");

  HighsOptions expired;
  expired.time_limit = 0.0;
  HighsMipSolver expiredSolver(callback, expired, lp, solution);
  const HighsInt atLimit = chainPartitions(n, &expiredSolver, start);
  std::printf("time limit 0: %d partitions\n", int(atLimit));
  bool trivial = atLimit == n;
  for (HighsInt i = 0; trivial && i <= n; ++i) trivial = start[i] == i;
  check(trivial, "at the time limit the partition is the trivial one");
}
}  // namespace

int main() {
  using beers_test::check;
  const Case cases[] = {
      // sparse: pair and triple cliques over many columns
      {2000, 1500, 3, 0.6, 0.2, 0.7},
      {3000, 4000, 4, 0.3, 0.0, 1.0},
      // mixed sizes, columns outside the objective
      {800, 600, 12, 0.4, 0.3, 0.5},
      // dense: large cliques, most pivots query
      {300, 200, 60, 0.1, 0.2, 0.9},
      {150, 400, 30, 0.2, 0.0, 1.0},
      // pairs only, many removed
      {1000, 1500, 2, 1.0, 0.4, 0.8},
      // almost no cliques
      {500, 20, 5, 0.5, 0.0, 1.0},
  };
  HighsInt numCases = 0;
  HighsInt numEqual = 0;
  std::string firstMismatch;
  for (const Case& c : cases) {
    for (HighsUInt seed = 1; seed <= 12; ++seed) {
      std::string what;
      ++numCases;
      if (compareCase(c, seed, what))
        ++numEqual;
      else if (firstMismatch.empty())
        firstMismatch = "ncols " + std::to_string(c.ncols) + " seed " +
                        std::to_string(seed) + ": " + what;
      if (seed == 1) std::printf("ncols %d: %s\n", int(c.ncols), what.c_str());
    }
  }
  std::printf("%d of %d random tables give the reference partition\n",
              int(numEqual), int(numCases));
  if (!firstMismatch.empty())
    std::printf("first mismatch: %s\n", firstMismatch.c_str());
  check(numEqual == numCases,
        "the partition equals the query-only reference on every table");
  checkTimeLimit();
  return beers_test::failures ? 1 : 0;
}
