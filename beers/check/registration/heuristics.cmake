# ---------------------------------------------------------------------------
# Heuristics and PADM
#
# Work budgets, the root primal stack, node and root PADM, the policy gates
# and user heuristics.
#
# Included by beers/check/CMakeLists.txt; the helpers are in helpers.cmake.
# ---------------------------------------------------------------------------

# A PADM block (beers/padm/padm_block.h): a continuous linear block on
# the LP interface solves, edits and stops under a tick clamp as the
# solver object it was built in; integer blocks stay solver objects; the
# warm state of a PadmReformulation on one instance; a quadratic
# objective is refused by the instance loader and by a block.
# The test starts a std::thread (the scheduler case).
beers_test_executable(beers-test-padm-block TestPadmBlock.cpp THREADS)
beers_test(NAME beers_padm_block COMMAND beers-test-padm-block
  "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
  "${BEERS_INSTANCE_ROOT}/malformed/quadratic_objective")

beers_test_executable(beers-test-rounding-budget TestRoundingBudget.cpp)
beers_test(NAME "beers_user_service_budget"
  COMMAND "$<TARGET_FILE:beers-test-user-heur>" detservice
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
    "$<TARGET_FILE:beers>"
  ENVIRONMENT "BEERS_DETERMINISTIC=1;BEERS_TICKS_PER_SEC=210000000")
beers_test(NAME "beers_deterministic_backend"
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_deterministic_backend.py"
    "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
  # its solves run at up to four threads
  PROCESSORS 4)
# The solve's own work W and the heuristics report (issue #461;
# docs/determinism.md, "The solve's own work"; docs/heuristics.md,
# "Heuristics report"): W positive, the root's part no larger, its joint
# part equal to the master LP's own counter; the pool-charging rows adding up
# to the pools' charges; two -j 1 runs printing the same W and the same
# effort columns; at -j 2 the destroyed workers' work in W.
beers_test(NAME beers_work_report
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_work_report.py"
    "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
  # its -j 2 case runs two threads
  PROCESSORS 2)
foreach(_case effort retry-budget zero deadline integer invalid-rate
              invalid-rate-inf persistent-wall)
  set(_test "beers_rounding_budget_${_case}")
  set(_mode "${_case}")
  if(_case STREQUAL "invalid-rate-inf")
    set(_mode "invalid-rate")
  endif()
  set(_timing)
  if(_case STREQUAL "persistent-wall")
    # every call must finish within its 0.1 s wall allowance
    set(_env "BEERS_DETERMINISTIC=0")
    set(_timing TIMING)
  elseif(_case STREQUAL "invalid-rate")
    set(_env "BEERS_DETERMINISTIC=1;BEERS_TICKS_PER_SEC=nan")
  elseif(_case STREQUAL "invalid-rate-inf")
    set(_env "BEERS_DETERMINISTIC=1;BEERS_TICKS_PER_SEC=inf")
  elseif(_case STREQUAL "retry-budget")
    set(_env "BEERS_DETERMINISTIC=1;BEERS_TICKS_PER_SEC=210000000")
  else()
    set(_env "BEERS_DETERMINISTIC=1;BEERS_TICKS_PER_SEC=1")
  endif()
  beers_test(NAME "${_test}" COMMAND beers-test-rounding-budget "${_mode}"
    ENVIRONMENT ${_env} ${_timing})
endforeach()

# ---------------------------------------------------------------------------
# Root primal stack (dual-vertex search, complementarity RINS, root lambda
# overlay; docs/heuristics.md).
#  * _rootprimal: the reference optimum with the whole stack on.
#  * rootprimal_alive: the DVS lane and CLNS actually run (cost lines,
#    BEERS_ROOT_PRIMAL_LOG=1), the optimum is held on the first B&B row, and
#    two runs give the same deterministic fingerprint (the stack is
#    budgeted by deterministic effort).  general20-20-10-20-20-4: the lane
#    finds the optimum at the root, CLNS searches an exhausted
#    neighbourhood after it; 0.2 s.
#  * rootprimal_off: with every part DISABLED nothing of the stack runs
#    (the log knob is on, so any part that ran would print its line).
#    The stack is default ON, so this arm names each knob explicitly --
#    there is no umbrella switch to leave unset.
# ---------------------------------------------------------------------------
beers_instance_test(beers_general20-20-10-20-20-4_rootprimal
             "benchmark-interdiction/general20-20-10-20-20-4" 60)
beers_test(
  NAME beers_rootprimal_alive
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_primal.py"
            --kkt-solver "$<TARGET_FILE:beers>"
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
            --expect-tag "[dvs-rootlp]" --expect-tag "[clns]"
            --root-opt -201.5135135 --repeat 2
  ENVIRONMENT "BEERS_ROOT_PRIMAL_LOG=1"
)
beers_instance_test(beers_rootprimal_off
  "benchmark-interdiction/general20-20-10-20-20-4" 30
  --threads 1
  --solver-arg=-o --solver-arg=bilevel_dvs_seeded=off
  --solver-arg=-o --solver-arg=bilevel_dvs_root_lp=off
  --solver-arg=-o --solver-arg=bilevel_dvs_no_point=off
  --solver-arg=-o --solver-arg=bilevel_clns=off
  --solver-arg=-o --solver-arg=bilevel_root_dual_overlay=off
  --expect-exit 0
  --require "Status +Optimal"
  --forbid  "[[](dvs|clns|root-overlay|root-stack)"
  ENVIRONMENT "BEERS_ROOT_PRIMAL_LOG=1")
#  * dvs_nopoint_repro: mine-90-10_50_50 is bilevel infeasible (exit 2), so
#    no point exists and the no-point DVS fallback runs its feasibility
#    phase to its cap (result=time-nofeas), stopping its last elastic LP on
#    work.  Four runs must give the same fingerprint (lp_iters, ticks,
#    effort): the cap used to be sized from -t minus the WALL preparation
#    time, which moved that last LP's stop with machine load (#27).
#    BEERS_DVS_TIME=0.005 makes the root LP "too expensive" for the
#    root-LP DVS lane (> 4 x its cap, 0.02 effort s), so the lane is
#    skipped and the EARLY no-point fallback runs on every platform.  The
#    root LP costs 0.036 effort s from the cold route
#    (bilevel_node_lp_cold_solves, the default) and ~0.1 from the standard
#    solver; the 0.02 used before (threshold 0.08) let the lane run on the
#    cold route's root, and no fallback ran.  Without it the
#    fallback ran only where the lane ended on gap-lp-fail (macOS arm64);
#    on Linux x86-64 the lane ends time-nofeas, the root then proves
#    infeasibility and no fallback runs at all.  The expect-tag makes a
#    missing fallback a FAILURE, never a skip.  -t 12 (cap 1.2 effort s,
#    ~2 s a run) is a limit where the old cap stopped the last LP mid-solve
#    on both platforms (ccbc00dc6e, repeated runs: lp_iters 11,942-11,972
#    on macOS arm64, 11,310-11,312 on Linux x86-64); at other limits it
#    can end between LPs and reproduce by luck.
beers_test(
  NAME beers_dvs_nopoint_repro
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_primal.py"
            --kkt-solver "$<TARGET_FILE:beers>"
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-pure-integer/mine-90-10_50_50"
            --time-limit 12 --expect-exit 2 --expect-tag "[dvs-nopoint]"
            --repeat 4
  ENVIRONMENT "BEERS_ROOT_PRIMAL_LOG=1;BEERS_DVS_TIME=0.005"
  # The root must prove infeasibility inside the 12 s wall limit, and its
  # cap is sized from that limit, so the test runs alone.
  RUN_SERIAL TIMING
)
# Leader-lifted second seed (docs/heuristics.md): satellites1-25_0_100 has
# 200 leader/follower twin pairs (identical KKT columns, leader cost 0,
# follower cost 0).  When the root LP puts their value on the follower
# twins, the completion from the root point reaches -2 against the optimum
# -20 and the completion from the lifted point reaches -20.  With the
# polish off the completion has to hold the optimum at the root itself
# (without the second seed the root incumbent is PADM's -19 and the solve
# needs a tree past the limit); the [leader-lift] line shows the twins were
# found, and the starred Heuristics row that the lifted completion's point
# is the one injected (PADM reaching -20 instead would not pass).  About
# 2 s.
beers_test(
  NAME beers_leader_lift_root
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_primal.py"
            --kkt-solver "$<TARGET_FILE:beers>"
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/satellites1-25_0_100"
            --expect-tag "[leader-lift]" --root-opt -20
            --expect-line "^ +\\* Completion \\(lift\\) "
            "--solver-arg=-o" "--solver-arg=bilevel_rounding=off"
  ENVIRONMENT "BEERS_ROOT_PRIMAL_LOG=1"
)
# The same instance under the literature preset, where PADM is the only
# root heuristic (docs/heuristics.md, "Leader-lifted second seed"): PADM
# from the root point finds nothing, PADM from the lifted point reaches
# -20, and the solve closes at the root.  Without the lifted PADM run the
# solve does not finish within the limit.  PADM's budget is set in ticks
# (BEERS_DETERMINISTIC=1, the default, set here so that the case does not
# depend on the machine's load).  About 5 s.
beers_test(
  NAME beers_leader_lift_root_padm
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_primal.py"
            --kkt-solver "$<TARGET_FILE:beers>"
            --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/satellites1-25_0_100"
            --time-limit 60
            --expect-tag "[leader-lift]" --root-opt -20
            --expect-line "^ +\\* PADM \\(lift\\) "
            "--solver-arg=--preset" "--solver-arg=literature"
  ENVIRONMENT "BEERS_ROOT_PRIMAL_LOG=1;BEERS_DETERMINISTIC=1"
)
# Node PADM stops on its WORK budget under BEERS_DETERMINISTIC
# (check_node_padm_budget.py; docs/determinism.md, "Node-PADM work
# budget").  neos-1337307_0_100's node-PADM 1st block refactorizes every
# few iterations, so update ticks alone miss most of its work.
#  * work_budget: with BEERS_TICKS_PER_SEC=1e6 the clamp binds inside the
#    first block solve, at 1x the budget with an incumbent and at the 5x
#    safety clamp without one (both overshot 17-40x before).
#  * load: at the default rate, two runs, one with every core busy, give
#    the same node-PADM runs, work and tree, and no run ends on its wall
#    cap (before, on macOS arm64: the per-call wall cap ended the
#    INVERT-heavy run, and its work and the run count moved with load).
#    Linux x86-64 does not reach that solve in these 100 nodes, so there
#    it is a plain reproducibility check.
beers_test(NAME beers_node_padm_work_budget
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
    budget "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
beers_test(NAME beers_node_padm_load_independent
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
    load "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
  # It loads every CPU the process may use with busy threads; ctest runs
  # it alone, so no test that asserts a wall-clock budget runs beside it.
  RUN_SERIAL TIMING)
# PADM's one work measure, update + build/64 + 0.25 x scan entries
# (PRICE/CHUZC/CHUZR), read by the clamp callback and charged by
# synthetic_ticks() alike (docs/determinism.md, "PADM work measure"):
#  * work_measure: deterministic, node PADM at every node; every traced
#    block solve obeys the formula, callback and charge agree, and an
#    INVERT-bound solve occurs.
#  * work_wall: wall mode with and without an incumbent; no tick clamp,
#    the same measure, and per-call wall limits on the persistent models.
beers_test(NAME beers_padm_work_measure
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
    measure "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
# mod010-0.500000's wide 1st PADM block: pricing-dominated solves are
# charged their PRICE/CHUZC/CHUZR work, and a clamp between the factor
# work and the full work stops the root 1st block.
beers_test(NAME beers_padm_scan_work
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
    scan "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
beers_test(NAME beers_padm_work_wall
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
    wall "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
  TIMING)
# The serial root PADM tick-clamps every block solve at 1x the remaining
# budget under BEERS_DETERMINISTIC (docs/determinism.md, "Root-PADM work
# budget"), and a stalled run stops at the penalty stall
# (docs/heuristics.md, "PADM penalty stall"): on neos-1337307_0_100 seed 1
# (Linux x86-64) the 1st block re-solve after the jump to the maximum
# penalty ran to the -t deadline before.  Every root run must end within
# one block-solve step of its tick limit, the stalled attempt far below
# it, the alternate-seed run must find its point, and at a tiny policy
# rate the clamp must stop a run on its ticks.
beers_test(NAME beers_padm_root_work_budget
  COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
    root "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")

# Default search policies fire where they were measured to fire
# (check_policy_gates.py): the root dense-cut rule refuses cuts
# (bmilplib_410_8), anchored long-row lookups equal full scans
# (nexp-150-20-8-5_0_100, BEERS_PROP_ROW_ANCHOR_SHADOW), the probe survivor
# skip skips (OR10x100-0.50_10.dat-50), a gated probe evaluation probes at
# most 256 candidates (h80x6320d_0_100), and root PADM on
# nursesched-sprint02_0_100 (seed 0) gets past its blocks' first solves into
# the alternation and returns a point.
foreach(_mode IN ITEMS dense anchor survivor gated-cap root-padm)
  beers_test(NAME "beers_policy_gate_${_mode}"
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_policy_gates.py"
      ${_mode} "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
    TIMEOUT 300)
endforeach()

# ---------------------------------------------------------------------------
# User-defined bilevel heuristics (beers/core/bilevel_heuristic.h,
# Solver::add_heuristic; design record
# beers/docs/internal/user_heuristics_plan.md).  TestUserHeuristics.cpp runs
# each case's solve in a child process and asserts on what its heuristics
# observed AND on the log (table row order, injection star, Src letter).
# ---------------------------------------------------------------------------
# The test starts std::threads itself; see unit_tests in ../CMakeLists.txt.
beers_test_executable(beers-test-user-heur TestUserHeuristics.cpp THREADS)
function(add_beers_user_heur CASE INSTANCE)
  beers_test(NAME beers_user_heur_${CASE}
    COMMAND beers-test-user-heur ${CASE} "${INSTANCE}" "$<TARGET_FILE:beers>"
    ${ARGN})
endfunction()
# The cases that assert wall-clock budgets keep off each other
# (RESOURCE_LOCK).  The det case loads every CPU the process may use with
# busy threads; RUN_SERIAL: ctest runs it alone, so no test that asserts a
# wall-clock budget runs beside the load.
set(_wall_lock TIMING RESOURCE_LOCK beers_user_heur_cpu)
# (hp1.dat-100: the alternate-seed pass needs an appended aggregated SD
# row, which general20-20-10-20-20-4, a single surviving facet type, no
# longer gets)
add_beers_user_heur(order   "${BEERS_UH_HP1}")   # registrations, kFirst vs kLast
add_beers_user_heur(node    "${BEERS_UH_GEN}")   # kNode dispatch, freq, depth
add_beers_user_heur(sepa    "${BEERS_UH_GEN}" ${_wall_lock}) # kRootSepaRound + its pool
add_beers_user_heur(rootdone "${BEERS_UH_GEN}")  # kRootDone second pass
add_beers_user_heur(nodeaccept "${BEERS_UH_MIBLP}") # node kAccepted + re-arm
add_beers_user_heur(bogus   "${BEERS_UH_GEN}")   # rejected point moves nothing
add_beers_user_heur(det     "${BEERS_UH_MIBLP}" RUN_SERIAL TIMING) # tick-budgeted services: load-independent
add_beers_user_heur(flooddet "${BEERS_UH_HP1}" ${_wall_lock}) # det mode: per-call certification limit
add_beers_user_heur(primal  "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/tree-25_1-3-3_001") # dual completion on an SD-exact model
add_beers_user_heur(primaldeadline "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/tree-25_1-3-3_001"
  TIMING)                                          # completion refused past -t
add_beers_user_heur(respopt "${BEERS_UH_GEN}")  # kOk responses = follower optimum (independent LP)
beers_test(NAME beers_user_heur_respopt_hp1
  COMMAND beers-test-user-heur respopt "${BEERS_UH_HP1}"
          "$<TARGET_FILE:beers>")
add_beers_user_heur(response "${BEERS_INSTANCE_ROOT}/synthetic/synth_uh_response") # constant + seed
add_beers_user_heur(nodebudget "${BEERS_UH_MIBLP}") # node certifications charged
add_beers_user_heur(flood   "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_410_8"
  ${_wall_lock})                                 # bounded certification
add_beers_user_heur(nodepub "${BEERS_UH_GEN}" ${_wall_lock}) # user-owned node cadence
add_beers_user_heur(nodeindep "${BEERS_UH_GEN}"  # own budget past the kill switch
  ENVIRONMENT "BEERS_NODE_HEUR_DRY_MAX=1")
add_beers_user_heur(cap     "${BEERS_UH_GEN}" ${_wall_lock}) # per-call cap, should_stop
add_beers_user_heur(throw   "${BEERS_UH_GEN}" ${_wall_lock}) # isolation + disable
add_beers_user_heur(accept  "${BEERS_UH_MIBLP}") # injected point, Src letter
# the same under -r mip-lp, integer leader (issue #104)
add_beers_user_heur(accept_miplp "${BEERS_UH_MIBLP}"
  ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")
add_beers_user_heur(reject  "${BEERS_UH_GEN}")   # not follower-optimal -> refused
add_beers_user_heur(invalid "${BEERS_UH_GEN}")   # sizes / NaN -> kInvalid
# Default portfolio unchanged: no-op registrations leave the built-in log
# (everything but timings and the user rows) identical to beers's.
beers_test(NAME beers_user_heur_portfolio_general20
           COMMAND beers-test-user-heur portfolio "${BEERS_UH_GEN}"
                   "$<TARGET_FILE:beers>")
beers_test(NAME beers_user_heur_portfolio_hp1
           COMMAND beers-test-user-heur portfolio "${BEERS_UH_HP1}"
                   "$<TARGET_FILE:beers>")
# Options::builtin_root_heuristics(false) (--no-builtin-root-heur): the
# reference optima still, with no built-in root engine in the table.
function(add_beers_test_nobuiltin TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
  beers_instance_test("${TEST_NAME}_nobuiltin" "${INSTANCE_RELPATH}" ${TIME_LIMIT}
    --solver-arg=--no-builtin-root-heur
    --require "^  Root heuristics +built-in off"
    --forbid  "^  [ *] (Completion|Polish|PADM|DVS|CLNS)(?! [(]nodes[)])"
    ${ARGN})
endfunction()
add_beers_test_nobuiltin(beers_user_heur_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
add_beers_test_nobuiltin(beers_user_heur_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"       60)
add_beers_test_nobuiltin(beers_user_heur_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)
# here also: node PADM is NOT a root heuristic and must still run (it
# builds its instance lazily); warm-up 0 so it fires on this short solve
beers_instance_test(beers_user_heur_general20-20-10-20-20-4_nobuiltin
  "benchmark-interdiction/general20-20-10-20-20-4" 60
  --solver-arg=--no-builtin-root-heur
  --require "^  Root heuristics +built-in off"
  --solver-arg=-V
  --require "^ +PADM [(]nodes[)] +[1-9]"
  --forbid  "^  [ *] (Completion|Polish|PADM|DVS|CLNS)(?! [(]nodes[)])"
  ENVIRONMENT "BEERS_NODE_HEUR_START=0")
add_beers_test_nobuiltin(beers_user_heur_bmilplib_110_10   "benchmark-mixed-integer/bmilplib_110_10"  30)
add_beers_test_nobuiltin(beers_user_heur_miblp_20_20_50_0110_15_5
                       "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 60)
# The standalone example (beers/examples/bilevel_user_heuristic.cpp), when built.
if(TARGET bilevel_user_heuristic)
  # check_command.py: the pattern and exit code 0.  The example exits 0
  # only on a proof of optimality, which hp1 reaches at the root at one
  # thread; the time limit of 300 s only guards against a hang.
  beers_test(NAME beers_user_heur_example
             COMMAND ${Python3_EXECUTABLE} "${BEERS_CHECK_COMMAND}"
                     --require "leader-bound-walk: [1-9][0-9]* call" --
                     $<TARGET_FILE:bilevel_user_heuristic> "${BEERS_UH_HP1}" 300)
  beers_test(NAME beers_user_heur_example_nobuiltin
             COMMAND ${Python3_EXECUTABLE} "${BEERS_CHECK_COMMAND}"
                     --require "status Optimal, objective -201[.]51" --
                     $<TARGET_FILE:bilevel_user_heuristic> "${BEERS_UH_GEN}" 60
                     --no-builtin)
endif()
