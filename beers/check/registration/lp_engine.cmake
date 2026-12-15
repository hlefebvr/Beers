# ---------------------------------------------------------------------------
# LP engine
#
# Beers LP and the LP interface: unit programs, LP request dumps and
# replays, the routes of root and node LPs, the built-in simplex checks and
# the Catch unit suite.
#
# Included by beers/check/CMakeLists.txt; the helpers are in helpers.cmake.
# ---------------------------------------------------------------------------

# The check LPs of the agreement test (first solves without a basis).
beers_test_executable(beers-test-lp-node-lp TestBeersLpNodeLp.cpp THREADS
  DEFINITIONS
    BEERS_CHECK_LP_DIR="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances")
beers_test(NAME beers_unit_lp_node_lp COMMAND beers-test-lp-node-lp)
# The cold route: first solves without a basis, behind the LP presolve.
beers_test_executable(beers-test-lp-cold-route TestBeersLpColdRoute.cpp
  THREADS
  DEFINITIONS
    BEERS_CHECK_LP_DIR="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances")
beers_test(NAME beers_unit_lp_cold_route COMMAND beers-test-lp-cold-route)
# The auxiliary LPs of the primal heuristics on the engine composite.
beers_test_executable(beers-test-lp-heuristic-lps TestBeersLpHeuristicLps.cpp
  THREADS
  DEFINITIONS
    BEERS_CHECK_LP_DIR="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances")
beers_test(NAME beers_unit_lp_heuristic_lps COMMAND beers-test-lp-heuristic-lps)
# The auxiliary LPs of the model build on the engine composite.
beers_test_executable(beers-test-lp-aux-lps TestBeersLpAuxLps.cpp THREADS
  DEFINITIONS
    BEERS_CHECK_LP_DIR="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances")
beers_test(NAME beers_unit_lp_aux_lps COMMAND beers-test-lp-aux-lps)
beers_test_executable(beers-test-lp-factor TestBeersLpFactor.cpp)
beers_test(NAME beers_unit_lp_factor COMMAND beers-test-lp-factor)
beers_test_executable(beers-test-lp-dual-simplex TestBeersLpDualSimplex.cpp
  DEFINITIONS
    BEERS_CHECK_LP_DUMP_DIR="${CMAKE_CURRENT_SOURCE_DIR}/lp_dumps")
# The limits part (also run by "hand") bounds a time limit's overrun on
# the wall clock (testTimeLimitOverrun: 0.1 s plus 0.5 s).
beers_test(NAME beers_unit_lp_dual_simplex COMMAND beers-test-lp-dual-simplex
  TIMEOUT 3000 TIMING)
beers_test_executable(beers-test-lp-primal TestBeersLpPrimal.cpp
  DEFINITIONS
    BEERS_CHECK_LP_DIR="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances")
beers_test(NAME beers_unit_lp_primal COMMAND beers-test-lp-primal
  TIMEOUT 600)
# From the PR #49 review fixes (review item S9): the incremental
# verification (verifyIncremental, the verify cache) cross-checked against
# the full pass on the same state (beers::lp::setVerifyCrossCheck; state and
# counters restored, so the trajectory is the unchecked one): no incremental
# accept the full pass rejects, at least one comparison.  Synthetic
# sequences.
beers_test(NAME beers_unit_lp_verify_cache COMMAND beers-test-lp-dual-simplex
  TIMEOUT 120 TIMING
  ENVIRONMENT "BEERS_TEST_LP_PARTS=hand,random,cost,rows;BEERS_TEST_LP_VERIFY_CROSSCHECK=1")
# M11b: engines on concurrent threads share no state (bitwise traces).
beers_test_executable(beers-test-lp-threads TestBeersLpThreads.cpp THREADS)
beers_test(NAME beers_unit_lp_threads COMMAND beers-test-lp-threads)
# beers-lp-cleanup-replay (beers/tools/) replays a lambda-cleanup trace
# (BEERS_LAMBDA_CLEANUP_TRACE); it uses lp_bench_platform.h from here.
beers_test_executable(beers-lp-cleanup-replay
  ${PROJECT_SOURCE_DIR}/beers/tools/BeersLpCleanupReplay.cpp
  INCLUDE_DIRECTORIES
    ${CMAKE_CURRENT_SOURCE_DIR})
# beers-lp-replay solves LP request dumps (BEERS_LP_DUMP) with the native
# solver and with Beers LP (beers/docs/lp_request_dump.md).
beers_test_executable(beers-lp-replay BeersLpReplay.cpp)
beers_test_executable(beers-test-recovery-budget TestRecoveryBudget.cpp
  DEFINITIONS
    BEERS_E226_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/e226.mps")
beers_test(NAME beers_unit_recovery_budget COMMAND beers-test-recovery-budget)
# The complementarity probe's cap-out miss run on a hand-built model
# (probePass called directly): capped forced sides pause the LP, a
# converged miss as a retry pauses it again.  Instance-independent cover of
# the path beers_lp_probe_capout_missrun_neos-1337307 reaches end to end.
beers_test_executable(beers-test-probe-capout TestProbeCapout.cpp)
beers_test(NAME beers_unit_probe_capout COMMAND beers-test-probe-capout)
# The complementarity probe's decision-value gate (probeValueVerdict) on
# hand-made re-solve outcomes: the LP-idle test of a base re-solve and the
# grouping of the informative-batch bit.
beers_test_executable(beers-test-probe-value-gate TestProbeValueGate.cpp
  INCLUDE_DIRECTORIES
    "${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch")
beers_test(NAME beers_unit_probe_value_gate COMMAND beers-test-probe-value-gate)
beers_test_executable(beers-test-heuristic-budget TestHeuristicBudget.cpp)
beers_test(NAME beers_heuristic_nominal_budget COMMAND beers-test-heuristic-budget
  ENVIRONMENT "BEERS_DETERMINISTIC=1")

# The auxiliary-LP clock (BeersLpWorkClock::kAuxiliary): presolve,
# postsolve and scans are booked on make_aux_lp's LPs only, and a work
# limit stops the presolve (docs/determinism.md, "Auxiliary-LP clock").
beers_test_executable(beers-test-aux-lp-work TestAuxLpWork.cpp)
beers_test(NAME beers_aux_lp_work COMMAND beers-test-aux-lp-work)

# The work account of an LP (BeersObjectLp::setWorkAccount), on which the
# solve's own work W is built (beers/mip/SolveWork.h; docs/determinism.md,
# "The solve's own work").
beers_test_executable(beers-test-solve-work TestSolveWork.cpp
  DEFINITIONS
    BEERS_E226_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/e226.mps")
beers_test(NAME beers_unit_solve_work COMMAND beers-test-solve-work)

# The probe route (M11): the complementarity probe's warm re-solves
# (its private LP copy past the first, native solve) on Beers LP,
# checkpointed at the pass base.  Proven optimum, and the probe backend's
# report must show engine-accepted probe solves (knobs explicit so every
# ctest mode exercises the route).
foreach(_inst bmilplib_110_10 bmilplib_410_8)
  beers_instance_test(beers_lp_probe_route_${_inst}
    "benchmark-mixed-integer/${_inst}" 30
    --require-optimal
    --require "BEERS_LP_NODE_PROBE level=0 solves=[1-9][0-9]* shaped=[1-9][0-9]* accepted=[1-9]"
    ENVIRONMENT "BEERS_LP_NODE_LP_REPORT=1")
endforeach()

# The root route: the root LP's re-solves after its first solve on Beers
# LP.  The run must prove the optimum (the reference optimum where known)
# and its LP routes block must have a root row with answered re-solves.
foreach(_inst bmilplib_110_10 bmilplib_410_8)
  beers_test(NAME beers_lp_root_resolves_${_inst}
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_route.py"
              --solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/${_inst}"
              --time-limit 30
    TIMEOUT 300)
endforeach()
# The route is rebuilt for a restarted root (TestInjectedIncumbent.cpp,
# -r lp-lp): OR10x100-0.50_10.dat-50 gets a point of objective 29 301.2
# after setup and the optimum 26 100.14 at the top of the first tree
# round, 28 % of the tree-start gap to the root bound 17 955.7; the
# incumbent trigger restarts the tree, the restarted root loads the route
# again (BEERS_LP_NODE_ROOT loads >= 2) and answers re-solves on it, and
# the run ends Optimal at the optimum.  The root and stock heuristics are
# off, so the tree holds the first point when the second arrives at every
# seed (seeds 0 to 39).
beers_test(NAME beers_lp_root_resolves_restart_OR10x100-0.50_10.dat-50
  COMMAND beers-test-injected-incumbent
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/OR10x100-0.50_10.dat-50"
    "${BEERS_CHECK_POINTS}/OR10x100-0.50_10.dat-50_29301.sol,${BEERS_CHECK_POINTS}/OR10x100-0.50_10.dat-50_optimum.sol"
    setup,tree 1 1000000 26100.1384554 --lp-lp --require-optimal
    -o bilevel_root_heuristics=off -o mip_heuristic_effort=0
    "^\\[test\\] point 2 offered at the top of a tree round, incumbent 29301.21599$"
    "^\\[pair-restart\\] incumbent trigger at node [0-9]+: 29301.21599 -> 26100.13846 "
    "^BEERS_LP_NODE_ROOT level=0 .* accepted=[1-9][0-9]* .* loads=([2-9]|[1-9][0-9]+) "
  ENVIRONMENT "BEERS_LP_NODE_LP_REPORT=1" TIMEOUT 300)
# Roots of models the pair-tree route does not serve: hp1.dat-100 under -r mip-lp (integer columns in the main
# MIP: its root re-solves run on the engine and hand the basis over to
# the integer tree) and tree-25_1-3-3_001 (binarized leader, RINS / RENS
# sub-MIPs: their roots' re-solves).
# (bilevel_sd_exact_row=off on hp1.dat-100: with the exact strong-duality
# rows of its declared-binary leader the run ends at the root, before the
# hand-over under test.)
# (hp1.dat-100, not interdiction55-10: from the cold route's root vertex
# the root of interdiction55-10 separates no cut and has no re-solve.)
beers_test(NAME beers_lp_root_resolves_integer_hp1.dat-100
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_route.py"
            --solver "$<TARGET_FILE:beers>"
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
            -r mip-lp --time-limit 60 --integer-root
            -o bilevel_sd_exact_row=off ${BEERS_MIPLP_TREE_HEUR_OFF_O}
  TIMEOUT 400)
beers_test(NAME beers_lp_root_resolves_submip_tree-25_1-3-3_001
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_route.py"
            --solver "$<TARGET_FILE:beers>"
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/tree-25_1-3-3_001"
            --time-limit 60 --submip
  TIMEOUT 400)

# The cold route (bilevel_node_lp_cold_solves): the root LP's first solve,
# the strong-duality block's LPs and the repair LP's cold solve on the
# engine, under both relaxations; the reference optimum, at least one
# cold solve answered and none unanswered.
beers_instance_test(beers_lp_cold_solves_general20-20-10-20-20-4_lp-lp
  "benchmark-interdiction/general20-20-10-20-20-4" 60
  --threads 1 --require-optimal --solver-arg=-V
  --require "^ +cold: [0-9]+ offered, [1-9][0-9]* answered, 0 unanswered")
beers_instance_test(beers_lp_cold_solves_miblp_20_15_50_0110_10_10_mip-lp
  "benchmark-pure-integer/miblp_20_15_50_0110_10_10" 60
  --relaxation mip-lp --threads 1 --require-optimal
  --solver-arg=-V
  --require "^ +cold: [0-9]+ offered, [1-9][0-9]* answered, 0 unanswered")

# The split between the built-in simplex and the node-LP engine.  With
# bilevel_simplex_solver=beers-lp and every per-class control at its
# default, the solving
# report's `built-in simplex` row (every solve of the built-in simplex in
# the process, on any solver object) must show the count recorded here:
# 0 on each case today.  A later change that sends a solve class back to
# the built-in simplex fails these cases; one that moves a class to the
# engine lowers a recorded count.  With bilevel_simplex_solver=highs the
# engine answers no request: the report has no LP routes block.
# rndgraph-25_1-3-3_002 runs RENS / RINS sub-MIPs.
foreach(_split_case
    "T1-6-2:benchmark-pure-integer/T1-6-2"
    "bmilplib_110_10:benchmark-mixed-integer/bmilplib_110_10"
    "miblp_20_15_50_0110_10_10:benchmark-pure-integer/miblp_20_15_50_0110_10_10"
    "rndgraph-25_1-3-3_002:benchmark-network-interdiction/rndgraph-25_1-3-3_002")
  string(REPLACE ":" ";" _split_parts "${_split_case}")
  list(GET _split_parts 0 _split_name)
  list(GET _split_parts 1 _split_path)
  foreach(_split_relax lp-lp mip-lp)
    beers_instance_test(beers_lp_builtin_simplex_${_split_name}_${_split_relax}
      "${_split_path}" 60
      --relaxation ${_split_relax} --threads 1 --require-optimal
      --solver-arg=-V
      --require "^ +built-in simplex: 0 solves, 0 it$")
    beers_instance_test(beers_lp_builtin_simplex_${_split_name}_${_split_relax}_simplex_highs
      "${_split_path}" 60
      --relaxation ${_split_relax} --threads 1 --require-optimal
      --solver-arg=-V
      --solver-arg=--simplex --solver-arg=highs
      --forbid "^  LP routes ")
  endforeach()
endforeach()
# Two threads: the root LP race runs the root's first solve (on these
# roots the dual simplex ends inside the race's grace, so no lane starts);
# it is the engine's as at one thread.
foreach(_split_case
    "hp1.dat-100:benchmark-interdiction/hp1.dat-100"
    "miblp_20_15_50_0110_10_10:benchmark-pure-integer/miblp_20_15_50_0110_10_10")
  string(REPLACE ":" ";" _split_parts "${_split_case}")
  list(GET _split_parts 0 _split_name)
  list(GET _split_parts 1 _split_path)
  foreach(_split_relax lp-lp mip-lp)
    beers_instance_test(beers_lp_builtin_simplex_${_split_name}_${_split_relax}_j2
      "${_split_path}" 60
      --relaxation ${_split_relax} --threads 2 --require-optimal
      --solver-arg=-V
      --require "^ +built-in simplex: 0 solves, 0 it$")
  endforeach()
endforeach()

# The root LP race gates at two threads (-V lines; they hold at any machine
# speed: the race arms, and finishes inside the grace or with a winner).
# OR10x100-0.50_10.dat-50: the first LP races; when the test at its
# optimum calls for the extended formulation (it does unless a lane's win
# ends the first LP on another optimal vertex), the formulation races; and
# when an aggregated row results, the root, seeded from the first LP's
# basis with that row basic, races too.  The two later requirements are
# conditional (an alternative anchored on the banner line holds when the
# step did not happen).  bmilplib_110_10 appends no row after the first
# LP: the root is the first LP and is not raced again.  Under
# mip_lp_solver=ipm none of the three LPs is raced.  The race itself, with
# lanes that start, is checked by beers_unit_root_race (grace 0).
beers_instance_test(beers_OR10x100-0.50_10.dat-50_race_gates_j2
  "benchmark-interdiction/OR10x100-0.50_10.dat-50" 30
  --threads 2 --solver-arg=-V
  --require "^[[]root-race[]] first LP: racing [(]2 threads[)]$"
  --require "^[[]root-race[]] first LP: (dual simplex finished inside the |lane .*<- winner$)"
  --require "(?s)^Beers (?!.*^[[]sd-root-agg[]] EF (cold solve|solve from))|^[[]root-race[]] EF: racing [(]2 threads[)]$"
  --require "(?s)^Beers (?!.*^[[]sd-root-agg[]] EF (cold solve|solve from))|^[[]root-race[]] EF: (dual simplex finished inside the |(?-s:lane .*<- winner)$)"
  --forbid  "^[[]root-race[]] EF: not racing"
  --require "(?s)^Beers (?!.*SD root block .*aggregated row derived)|^[[]root-race[]] racing the root LP [(]warm from the first LP's basis, 2 threads[)]$"
  --require "(?s)^Beers (?!.*SD root block .*aggregated row derived)|^[[]root-race[]] (dual simplex finished inside the |(?-s:lane .*<- winner)$)")
beers_instance_test(beers_bmilplib_110_10_race_gates_no_row_j2
  "benchmark-mixed-integer/bmilplib_110_10" 30
  --threads 2 --solver-arg=-V
  --require "^[[]root-race[]] first LP: racing [(]2 threads[)]$"
  --require "^[[]root-race[]] not racing: root is the first LP [(]no row after it[)]"
  --forbid  "^[[]root-race[]] racing the root LP")
beers_instance_test(beers_OR10x100-0.50_10.dat-50_race_gates_ipm_j2
  "benchmark-interdiction/OR10x100-0.50_10.dat-50" 30
  --threads 2 --solver-arg=-V
  --solver-arg=-o --solver-arg=mip_lp_solver=ipm
  --require "^[[]root-race[]] first LP: not racing: IPM requested via mip_lp_solver$"
  --require "^[[]root-race[]] EF: not racing: IPM requested via mip_lp_solver$"
  --require "^[[]root-race[]] not racing: IPM requested via mip_lp_solver"
  --forbid  "^[[]root-race[]] (first LP: |EF: )?racing")
# The race on an LP object of its own with a grace of 0, so the lanes
# start deterministically: a lane's win installs its basis on the
# caller's LP (optimal, valid basis, the dual's work credited), and a
# dual that reaches its optimum after a lane's win keeps its answer.
beers_test_executable(beers-test-root-race TestRootRace.cpp)
beers_test(NAME beers_unit_root_race COMMAND beers-test-root-race)

# The integer-tree route (check_mip_trees.py): the run must prove the
# optimum and its LP routes block must have a mip row with answered node
# LPs.
# interdiction55-10 under -r mip-lp branches on its binary leader with
# strong-branching trials; bmilplib_110_10 under -r mip-lp restarts twice
# (the main tree's workspace is reloaded after each restart);
# tree-25_1-3-3_001 (binarized leader, exact rows) runs RINS / RENS
# sub-MIPs whose trees take the route; rndgraph-25_1-3-3_002 the same at
# three threads in wall-clock mode, sub-MIPs on worker threads.
beers_test(NAME beers_lp_mip_trees_interdiction55-10
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_mip_trees.py"
            --solver "$<TARGET_FILE:beers>"
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/interdiction55-10"
            -r mip-lp --time-limit 60 --trials ${BEERS_MIPLP_TREE_HEUR_OFF_O}
  TIMEOUT 400)
beers_test(NAME beers_lp_mip_trees_restart_bmilplib_110_10
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_mip_trees.py"
            --solver "$<TARGET_FILE:beers>"
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
            -r mip-lp --time-limit 60 --trials --restart
  TIMEOUT 400)
beers_test(NAME beers_lp_mip_trees_submip_tree-25_1-3-3_001
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_mip_trees.py"
            --solver "$<TARGET_FILE:beers>"
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/tree-25_1-3-3_001"
            --time-limit 60 --submip --trials
  TIMEOUT 400)
beers_test(NAME beers_lp_mip_trees_j3_rndgraph-25_1-3-3_002
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_mip_trees.py"
          --solver "$<TARGET_FILE:beers>"
          --instance "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/rndgraph-25_1-3-3_002"
          --time-limit 60 --threads 3 --submip
  THREADS_FROM_COMMAND
  TIMEOUT 400)

# The dive route (check_dives.py): the run must prove the optimum and its
# LP routes block must have a dive row with answered node LPs.  bmilplib_110_10 and
# bmilplib_410_8 run the complementarity neighbourhood search at the
# root: its node LPs carry the search's work deadline, and its LP copies
# take the engine's table of the root LP from the shared slot;
# bmilplib_110_10 under -r mip-lp runs the same search on a model with
# integer columns; rndgraph-25_1-3-3_002 (binarized leader, exact rows)
# runs the dives of the stock neighbourhood heuristics, at three threads
# in wall-clock mode on worker threads with their own LP copies.
beers_test(NAME beers_lp_dives_bmilplib_110_10
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_dives.py"
            --solver "$<TARGET_FILE:beers>"
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
            --time-limit 60 --work-limited --shared
  TIMEOUT 400)
beers_test(NAME beers_lp_dives_bmilplib_410_8
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_dives.py"
            --solver "$<TARGET_FILE:beers>"
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_410_8"
            --time-limit 60 --work-limited --shared
  TIMEOUT 400)
beers_test(NAME beers_lp_dives_miplp_bmilplib_110_10
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_dives.py"
            --solver "$<TARGET_FILE:beers>"
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
            -r mip-lp --time-limit 60 --work-limited
  TIMEOUT 400)
beers_test(NAME beers_lp_dives_j3_rndgraph-25_1-3-3_002
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_dives.py"
          --solver "$<TARGET_FILE:beers>"
          --instance "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/rndgraph-25_1-3-3_002"
          --time-limit 60 --threads 3
  THREADS_FROM_COMMAND
  TIMEOUT 400)

# PADM's block solvers take the simplex solver controls of their host
# (check_padm_blocks.py).  rndgraph-50_1-3-3_012 has a binarized leader,
# so PADM's first block is a MIP with LPs of its own (since issue #104,
# which runs MIP blocks without sub-MIPs, probing and enumeration, mostly
# its cold solves).  rndgraph-25_1-3-3_002 had them until feasibility jump minimised
# the objective (upstream HiGHS #3310); its block MIPs now close before
# the root LP, as do those of tree-25_1-3-3_001.  The default run
# must show them attempted by the engine in the LP routes block (`padm
# block LPs`, none refused); with
# bilevel_simplex_solver=highs the run has no LP routes block.  The second
# block is a continuous LP: the default run must show the `padm block`
# row with every request attempted by the engine, and with
# bilevel_node_lp_padm_blocks=off the row must be absent.
beers_test(NAME beers_lp_padm_blocks_rndgraph-50_1-3-3_012
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_padm_blocks.py"
            --solver "$<TARGET_FILE:beers>"
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/rndgraph-50_1-3-3_012"
            --time-limit 60
  TIMEOUT 400)

# M11c: the route's base re-solve (rebase) keeps its progress across a
# capped-out solve.  Without it interKP-400-100-4-3 re-solved the base
# 474 times at the 200-iteration cap, every side then capped out too and
# the probe decided 1 side instead of 224 (tree 333 -> 445 nodes, 2.6x
# wall).  Proven optimum, and the probe must still decide (at least) a
# three-digit number of sides on the engine route.
beers_instance_test(beers_lp_probe_rebase_interKP-400-100-4-3
  "benchmark-interdiction/interKP-400-100-4-3" 60
  --require-optimal
  --require "Compl. probe +[1-9][0-9][0-9]+ sides decided"
  --require "BEERS_LP_NODE_PROBE level=0 solves=[1-9][0-9]* shaped=[1-9][0-9]* accepted=[1-9]"
  ENVIRONMENT "BEERS_LP_NODE_LP_REPORT=1")

# The probe route keeps the fixings of informative idle batches: the
# value gate counts propagation refutations and decision cascades as
# information (without that rule h80x6320d's decided sides fell from 4294
# to 867, 4292 of them propagation refutations).  The probe must decide
# a four-digit number of sides at the root (its budget does not depend
# on -t); the run goes on to the node limit, about the tree a 12 s run
# explores on an idle core (990 nodes), so the driver's bound checks
# cover that tree.  -t 300 only guards against a hang.
beers_instance_test(beers_lp_probe_keeps_idle_fixings_h80x6320d
  "benchmark-mixed-integer/h80x6320d_0_100" 300
  NODE_LIMIT 900
  --require "Compl. probe +[1-9][0-9][0-9][0-9]+ sides decided")

# The probe route's decision-value gate.  The base re-solves after
# decisions must hand out verdicts (moving batches > 0) and the gate must
# keep a productive pass's fixings on interKP-400-100-4-3.
beers_instance_test(beers_lp_probe_value_gate_interKP-400-100-4-3
  "benchmark-interdiction/interKP-400-100-4-3" 60
  --require-optimal
  --require "Compl. probe +[1-9][0-9][0-9]+ sides decided"
  --require "value-gate=5 idle/moving batches=[0-9]+/[1-9][0-9]*"
  ENVIRONMENT "BEERS_PROBE_TRACE=1")

# The value gate stops a pass whose decisions are idle in every sense --
# base re-solves without a pivot, no propagation cascade, LP refutations
# only.  ns1688347: without the gate the route decided 30 such sides over
# all 1376 evals (3.4 s; native 7 sides, 0.9 s).  The gate must hand out
# idle verdicts only (idle batches >= 1, no moving batch) and the run must
# prove the optimum.  No absolute counts: the decided count and whether a
# side is aborted at a verdict or by the ordinary stall limit follow the
# LP pivot path (macOS ARM64 / FMA contraction: 16 decided, gate-aborts 0
# vs 1 on x86-64).
beers_instance_test(beers_lp_probe_value_gate_ns1688347
  "benchmark-pure-integer/ns1688347_0_100" 60
  --require-optimal
  --require "value-gate=5 idle/moving batches=[1-9][0-9]*/0 "
  ENVIRONMENT "BEERS_PROBE_TRACE=1")

# The route's cap-out run counts misses: a forced side that converges
# without refuting re-pauses the LP instead of lifting the pause.
# neos-1337307_50_50 (all decisions from propagation): the fallback scan
# must re-pause after converged misses, decide sides and prove the
# optimum.  The side count itself follows the pivot path (6 on x86-64, 4
# on macOS ARM64 and with FMA contraction), so only its presence is
# required.  The cap-out needs the perturbed probe LPs (m = 7108): with
# BEERS_LP_PERTURB_MAX_ROWS=5000 the probe never caps out (same decided
# sides and optimum, no trigger line), so the size gate is pinned.
# The 50_50 split differs from the vendored neos-1337307_0_100 only in its
# .aux: the model is that fixture's .mps.gz, copied next to the .aux in the
# build tree.  The run keeps the cold route (bilevel_node_lp_cold_solves)
# off: from its root vertex the probe does not cap out on seeds 0 to 3
# (one tree for all four), nor on neos-1337307_0_100, ns1688347_0_100,
# nursesched-sprint02_0_100 or mine-90-10_50_50.  beers_unit_probe_capout
# covers the same path on a hand-built model; this case keeps the end-to-end
# run (fallback scan, decided sides, proven optimum) on a real instance.
set(_beers_neos5050 "${CMAKE_CURRENT_BINARY_DIR}/instances/neos-1337307_50_50")
configure_file("${BEERS_INSTANCE_ROOT}/benchmark-pure-integer/neos-1337307_0_100.mps.gz"
               "${_beers_neos5050}.mps.gz" COPYONLY)
configure_file("${BEERS_INSTANCE_ROOT}/benchmark-pure-integer/neos-1337307_50_50.aux"
               "${_beers_neos5050}.aux" COPYONLY)
beers_test(NAME beers_lp_probe_capout_missrun_neos-1337307
  COMMAND ${Python3_EXECUTABLE} "${BEERS_SCRIPT}"
            --kkt-solver     "$<TARGET_FILE:beers>"
            --instance       "${_beers_neos5050}"
            --time-limit     60
            --relaxation     lp-lp
            --require-optimal
            --solver-arg=-o --solver-arg=bilevel_node_lp_cold_solves=off
            --require "LP paused again for [0-9]+ evals after a converged miss"
            --require "Compl. probe +[1-9][0-9]* sides? decided"
  ENVIRONMENT "BEERS_PROBE_TRACE=1;BEERS_LP_PERTURB_MAX_ROWS=10000")

beers_test_executable(beers-test-lambda-sparse TestLambdaCleanupSparse.cpp)
beers_test(NAME beers_unit_lambda_sparse COMMAND beers-test-lambda-sparse
  TIMEOUT 120 ENVIRONMENT "BEERS_LAMBDA_CLEANUP_STATS=1")
beers_test(NAME beers_lambda_sparse_identity
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_sparse.py"
    "$<TARGET_FILE:beers>"
    "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
  TIMEOUT 240)
beers_test(NAME beers_lambda_sparse_parallel
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_sparse.py"
    "$<TARGET_FILE:beers>"
    "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10" --parallel
  TIMEOUT 240 PROCESSORS 2)
# The probe-propagation speedups (row range pre-test and its relative
# clause, two-sided row scan, fused capacity threshold, lambda-probe
# dual-first scan) keep full solves bit-identical,
# in lp-lp and mip-lp, and their shadows find no mismatch.
beers_test(NAME beers_lambda_probe_propagation_identity
  COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_probe_propagation.py"
    "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
  TIMEOUT 900)

# LP request dumps (BEERS_LP_DUMP) are print-only and round-trip
# bit-exactly; beers-lp-replay reproduces the in-solver engine answers it
# can reproduce and its four arms agree on a root LP.
beers_test(NAME beers_lp_request_dump_replay
  COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/check_lp_replay.py"
    "$<TARGET_FILE:beers>" "$<TARGET_FILE:beers-lp-replay>"
    "${BEERS_INSTANCE_ROOT}" "${CMAKE_CURRENT_BINARY_DIR}/lp_request_dump"
  TIMEOUT 600)

# The primal finish of the engine's Optimal exit: a dumped
# strong-branching trial that the engine declined (dual infeasible after
# the shift removal, in every restart of the recovery chain) is answered
# Optimal in the first attempt, at the standard solver's objective.
beers_test(NAME beers_lp_primal_finish_replay
  COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/check_lp_primal_finish.py"
    --replay "$<TARGET_FILE:beers-lp-replay>"
    --dump "${CMAKE_CURRENT_SOURCE_DIR}/lp_dumps/trial-rndgraph-80_1-3-3_007.blpd"
  TIMEOUT 300)

# The last resorts of the recovery chain's standalone step: dumped
# integer-tree node LPs that the engine declined in every step of the
# chain are answered by the standalone step, with the standard solver's
# status (and objective).
beers_test(NAME beers_lp_last_resort_replay
  COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/check_lp_last_resort.py"
    --replay "$<TARGET_FILE:beers-lp-replay>"
    --dumps "${CMAKE_CURRENT_SOURCE_DIR}/lp_dumps"
  TIMEOUT 600)

# Face-canonical LP lane: BEERS_FACE_CANON_STATS keeps forced-face
# solves bit-identical; the node-basis start rule fires on the cleanup
# lane and keeps the optimum.
beers_test(NAME beers_face_lane_start
  COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/check_face_lane.py"
    "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
  TIMEOUT 600)

# Each simplex solver on the same instance: the Beers LP engine (default)
# and the built-in HiGHS simplex (bilevel_simplex_solver=highs, the native
# pair-tree path) must prove the same status and objective (and the
# reference optimum where known); the Beers LP arm must have answered node
# LPs on the engine.  The parent start is
# covered by parentStartWrongSign in beers_unit_lp_node_lp (none of these
# small instances triggers it).
# Under beers-lp no simplex solve enters the built-in simplex: the
# interior point clean-up (mip_lp_solver=ipm, which reaches the solver
# object's own simplex solver), mip-lp, and two threads (race arms, probe
# side workers, parallel tree).
beers_test(NAME beers_simplex_never_builtin_ipm
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_builtin_simplex_zero.py"
            --solver "$<TARGET_FILE:beers>" --relaxation mip-lp --seam
            --option mip_lp_solver=ipm --time-limit 60
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-20-20-20-2"
  TIMEOUT 300)
beers_test(NAME beers_simplex_never_builtin_miplp
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_builtin_simplex_zero.py"
            --solver "$<TARGET_FILE:beers>" --relaxation mip-lp
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
  TIMEOUT 300)
beers_test(NAME beers_simplex_never_builtin_j2
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_builtin_simplex_zero.py"
          --solver "$<TARGET_FILE:beers>" --threads 2
          --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/interKP-400-100-4-3"
  THREADS_FROM_COMMAND
  TIMEOUT 300)
# Under highs the converse: no LP of the run reaches the engine (no route
# offer, no engine workspace, no engine solve in a solver object), with
# the LPs that carry routed hints (both relaxations, two threads).
beers_test(NAME beers_simplex_never_engine_highs_miplp
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_builtin_simplex_zero.py"
            --solver "$<TARGET_FILE:beers>" --relaxation mip-lp
            --simplex-solver highs
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
  TIMEOUT 300)
beers_test(NAME beers_simplex_never_engine_highs_j2
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_builtin_simplex_zero.py"
          --solver "$<TARGET_FILE:beers>" --threads 2 --simplex-solver highs
          --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/interKP-400-100-4-3"
  THREADS_FROM_COMMAND
  TIMEOUT 300)
# A fixed-thread auxiliary LP (the follower check's direction LP, built
# with the run's thread count) at two threads is answered by the route.
beers_test(NAME beers_simplex_fixed_thread_aux_j2
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_builtin_simplex_zero.py"
          --solver "$<TARGET_FILE:beers>" --relaxation mip-lp --threads 2
          --time-limit 60 --answered-class "follower check"
          --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-20-20-20-2"
  THREADS_FROM_COMMAND
  TIMEOUT 300)

foreach(_case "benchmark-interdiction/interKP-400-100-4-3"
              "benchmark-interdiction/general20-20-20-20-20-2")
  get_filename_component(_name "${_case}" NAME)
  beers_test(NAME beers_lp_simplex_highs_matched_${_name}
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_simplex_highs_matched.py"
              --solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/${_case}" --time-limit 60
    TIMEOUT 300)
endforeach()

# The Beers Catch cases: the LP interface of the solver objects, the
# Beers LP engine behind the simplex interface and its services, the warm
# re-solve entry of the built-in simplex, auxiliary solves on threads,
# presolve with complementarity pairs, the refusal of a quadratic
# model, the node cadence of a replacement heuristic hook and the
# verbosity of repeated solves in one process.  The runner pins the simplex solver to the built-in
# (BeersTestMain.cpp); the second test runs the cases
# against the Beers LP engine, without the two that check the built-in's
# own re-solve ([highs_simplex_resolve]).  Each test has a working
# directory of its own, since cases write files there by fixed names.
# TestAuxiliarySolve.cpp and TestBeersObjectLpCalls.cpp construct
# std::thread themselves (see beers-test-lp-node-lp for the link rule).
# The cases include upstream's test helpers as check/<file>.
beers_test_executable(beers-unit-tests BeersTestMain.cpp
  TestAuxiliarySolve.cpp TestBeersObjectLp.cpp TestBeersObjectLpCalls.cpp
  TestBeersSimplex.cpp TestBeersSimplexNeutral.cpp
  TestBeersSimplexServices.cpp TestComplementarityPresolve.cpp
  TestHeuristicHookCadence.cpp TestSimplexResolve.cpp TestSquareHessian.cpp
  TestVerbosity.cpp UpstreamTestHelpers.cpp
  ${PROJECT_SOURCE_DIR}/third_party/highs/check/Avgas.cpp THREADS
  INCLUDE_DIRECTORIES
    "${PROJECT_SOURCE_DIR}/third_party/highs"
    "${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch"
  DEFINITIONS
    BEERS_CHECK_LP_DIR="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances"
    BEERS_INSTANCE_ROOT="${BEERS_INSTANCE_ROOT}")
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/beers-unit-tests-highs"
  "${CMAKE_CURRENT_BINARY_DIR}/beers-unit-tests-beers-lp")
# Both runs bound the latency of an interrupt raised during a solve on
# the wall clock (TestBeersObjectLpCalls.cpp: under 0.5 s).
beers_test(NAME beers_unit_tests COMMAND beers-unit-tests
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/beers-unit-tests-highs"
  TIMEOUT 3000 TIMING)
beers_test(NAME beers_unit_tests_beers_lp
  COMMAND beers-unit-tests --simplex-solver beers-lp "~[highs_simplex_resolve]"
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/beers-unit-tests-beers-lp"
  TIMEOUT 3000 LABELS beers_lp_conformance TIMING)
