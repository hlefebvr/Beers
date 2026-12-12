/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/MipTimer.h
 * @brief Indices of mip iClocks
 */
#ifndef MIP_MIPTIMER_H_
#define MIP_MIPTIMER_H_

// Clocks for profiling the MIP solver
enum iClockMip : int {
  kMipClockTotal = 0,
  kMipClockPresolve = kToSubSolver,
  kMipClockSolve,
  kMipClockPostsolve,
  // Level 1
  kFromMipClock,
  kMipClockInit = kFromMipClock,
  kMipClockRunPresolve,
  kMipClockRunSetup,
  kMipClockFeasibilityJump,
  kMipClockTrivialHeuristics,
  kMipClockEvaluateRootNode,
  kMipClockPerformAging0,
  kMipClockSearch,
  // Search
  kMipClockProbingPresolve,
  kMipClockEnumerationPresolve,
  kMipClockPerformAging1,
  kMipClockDive,
  kMipClockOpenNodesToQueue0,
  kMipClockDomainPropgate,
  kMipClockPruneInfeasibleNodes,
  kMipClockUpdateLocalDomain,
  kMipClockNodeSearch,

  // Evaluate root node
  kMipClockStartSymmetryDetection,
  kMipClockStartAnalyticCentreComputation,
  kMipClockEvaluateRootLp,
  kMipClockSeparateLpCuts,
  kMipClockRandomizedRounding,
  kMipClockPerformRestart,
  kMipClockRootSeparation,
  kMipClockFinishAnalyticCentreComputation,
  kMipClockRootCentralRounding,
  kMipClockRootSeparationRound0,
  kMipClockRootHeuristicsReducedCost,
  kMipClockRootSeparationRound1,
  kMipClockRootHeuristicsRens,
  kMipClockRootSeparationRound2,
  kMipClockRootFeasibilityPump,
  kMipClockRootSeparationRound3,
  //  kMipClock@,
  //  kMipClock@,
  //  kMipClock@,
  //  kMipClock@,

  kMipClockEvaluateRootNode0,
  kMipClockEvaluateRootNode1,
  kMipClockEvaluateRootNode2,

  // Dive
  kMipClockDiveEvaluateNode,
  kMipClockDivePrimalHeuristics,
  kMipClockTheDive,
  kMipClockBacktrackPlunge,
  kMipClockPerformAging2,

  // Dive primal heuristics
  kMipClockDiveRandomizedRounding,
  kMipClockDiveRens,
  kMipClockDiveRins,

  // NodeSearch
  kMipClockCurrentNodeToQueue,
  kMipClockSearchBacktrack,
  kMipClockNodePrunedLoop,
  kMipClockOpenNodesToQueue1,
  kMipClockEvaluateNode1,
  kMipClockNodeSearchSeparation,
  kMipClockStoreBasis,
  //  kMipClock@,

  // Separation
  kMipClockRootSeparationRound,
  kMipClockRootSeparationFinishAnalyticCentreComputation,
  kMipClockRootSeparationCentralRounding,
  kMipClockRootSeparationEvaluateRootLp,
  kMipClockImplboundSepa,
  kMipClockCliqueSepa,
  kMipClockTableauSepa,
  kMipClockPathAggrSepa,
  kMipClockModKSepa,

  // LP solves
  kMipClockDuSimplexBasisSolveLp,
  kMipClockDuSimplexNoBasisSolveLp,
  kMipClockIpxSolveAnalyticCentreLp,
  kMipClockIpxSolveLp,
  kMipClockPrSimplexBasisSolveLp,
  kMipClockPrSimplexNoBasisSolveLp,

  // Sub-MIP solves
  kMipClockSubMipSolve,

  kMipClockProbingImplications,

  kLastMipClock = kMipClockProbingImplications,
  kToMipClock = kLastMipClock + 1
};

const HighsInt kNumThreadMipClock = kLastMipClock;

const double tolerance_percent_report = 0.1;

inline void initialiseMipProfilingNames(std::vector<std::string>& name) {
  assert(name.size() == static_cast<size_t>(kToMipClock));
  // Level 1 - Should correspond to kMipClockTotal
  name[kMipClockInit] = "Initialise";
  name[kMipClockRunPresolve] = "Run presolve";
  name[kMipClockRunSetup] = "Run setup";
  name[kMipClockFeasibilityJump] = "Feasibility jump";
  name[kMipClockTrivialHeuristics] = "Trivial heuristics";
  name[kMipClockEvaluateRootNode] = "Evaluate root node";
  name[kMipClockPerformAging0] = "Perform aging 0";
  name[kMipClockSearch] = "Search";
  // kMipClockPostsolve

  // Evaluate root node
  name[kMipClockStartSymmetryDetection] = "Start symmetry detection";
  name[kMipClockStartAnalyticCentreComputation] = "A-centre - start";
  name[kMipClockEvaluateRootLp] = "Evaluate root LP";
  name[kMipClockSeparateLpCuts] = "Separate LP cuts";
  name[kMipClockRandomizedRounding] = "Randomized rounding";
  name[kMipClockPerformRestart] = "Perform restart";
  name[kMipClockRootSeparation] = "Root separation";
  name[kMipClockFinishAnalyticCentreComputation] = "A-centre - finish";
  name[kMipClockRootCentralRounding] = "Root central rounding";
  name[kMipClockRootSeparationRound0] = "Root separation round 0";
  name[kMipClockRootHeuristicsReducedCost] = "Root heuristics reduced cost";
  name[kMipClockRootSeparationRound1] = "Root separation round 1";
  name[kMipClockRootHeuristicsRens] = "Root heuristics RENS";
  name[kMipClockRootSeparationRound2] = "Root separation round 2";
  name[kMipClockRootFeasibilityPump] = "Root feasibility pump";
  name[kMipClockRootSeparationRound3] = "Root separation round 3";
  name[kMipClockEvaluateRootNode0] = "kMipClockEvaluateRootNode0";
  name[kMipClockEvaluateRootNode1] = "kMipClockEvaluateRootNode1";
  name[kMipClockEvaluateRootNode2] = "kMipClockEvaluateRootNode2";

  // Separation
  name[kMipClockRootSeparationRound] = "Separation";
  name[kMipClockRootSeparationFinishAnalyticCentreComputation] =
      "A-centre - finish";
  name[kMipClockRootSeparationCentralRounding] = "Central rounding";
  name[kMipClockRootSeparationEvaluateRootLp] = "Evaluate root LP";

  /*
    clock[kMipClockImplboundSepa] =
    timer_pointer->clock_def(kImplboundSepaString.c_str());
    clock[kMipClockCliqueSepa] =
    timer_pointer->clock_def(kCliqueSepaString.c_str());
    clock[kMipClockTableauSepa] =
    timer_pointer->clock_def(kTableauSepaString.c_str());
    clock[kMipClockPathAggrSepa] =
    timer_pointer->clock_def(kPathAggrSepaString.c_str());
    clock[kMipClockModKSepa] =
    timer_pointer->clock_def(kModKSepaString.c_str());
  */
  // Presolve - Should correspond to kMipClockRunPresolve
  name[kMipClockProbingPresolve] = "Probing - presolve";
  name[kMipClockEnumerationPresolve] = "Enumeration - presolve";

  // Search - Should correspond to kMipClockSearch
  name[kMipClockPerformAging1] = "Perform aging 1";
  name[kMipClockDive] = "Dive";
  name[kMipClockOpenNodesToQueue0] = "Open nodes to queue 0";
  name[kMipClockDomainPropgate] = "Domain propagate";
  name[kMipClockPruneInfeasibleNodes] = "Prune infeasible nodes";
  name[kMipClockUpdateLocalDomain] = "Update local domain";
  name[kMipClockNodeSearch] = "Node search";

  // Dive - Should correspond to kMipClockDive
  name[kMipClockDiveEvaluateNode] = "Evaluate node";
  name[kMipClockDivePrimalHeuristics] = "Dive primal heuristics";
  name[kMipClockTheDive] = "The dive";
  name[kMipClockBacktrackPlunge] = "Backtrack plunge";
  name[kMipClockPerformAging2] = "Perform aging 2";

  // Primal heuristics - Should correspond to kMipDiveClockPrimalHeuristics
  name[kMipClockDiveRandomizedRounding] = "Dive Randomized rounding";
  name[kMipClockDiveRens] = "Dive RENS";
  name[kMipClockDiveRins] = "Dive RINS";

  // Node search
  name[kMipClockCurrentNodeToQueue] = "Current node to queue";
  name[kMipClockSearchBacktrack] = "Search backtrack";
  name[kMipClockNodePrunedLoop] = "Pruned loop search";
  name[kMipClockOpenNodesToQueue1] = "Open nodes to queue 1";
  name[kMipClockEvaluateNode1] = "Evaluate node 1";
  name[kMipClockNodeSearchSeparation] = "Node search separation";
  name[kMipClockStoreBasis] = "Store basis";

  name[kMipClockProbingImplications] = "Probing - implications";
};

#endif /* MIP_MIPTIMER_H_ */
