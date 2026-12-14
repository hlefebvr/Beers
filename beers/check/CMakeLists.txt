# ---------------------------------------------------------------------------
# CTest cases for Beers, the bilevel solver (binary beers).
#
# Drives the binary through check_kkt_bounds.py, which asserts the returned
# objective equals the reference optimum in reference_optima.txt (and that the
# solver does NOT report Infeasible) for every listed instance. Instances are
# vendored under instances/ so the fork is self-testing without the wrapper.
#
# Unlike the wrapper, no LD_LIBRARY_PATH juggling is needed: beers
# links the fork's libbeers directly (RPATH), so the fork-only complementarity
# symbols always resolve.
# ---------------------------------------------------------------------------

if(BUILD_BEERS)
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(NOT Python3_Interpreter_FOUND)
    message(STATUS "Bilevel CTest: python3 not found; skipping bilevel tests")
    return()
  endif()

  set(BEERS_SCRIPT        "${CMAKE_CURRENT_SOURCE_DIR}/check_kkt_bounds.py")
  set(BEERS_INSTANCE_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/instances")

  add_executable(beers-test-lp-node-lp TestBeersLpNodeLp.cpp)
  # pthread_create is referenced from this executable after LTO inlining;
  # see unit_tests in ../CMakeLists.txt for the glibc < 2.34 link rule.
  find_package(Threads REQUIRED)
  target_link_libraries(beers-test-lp-node-lp PRIVATE beers::beers
    Threads::Threads)
  target_compile_features(beers-test-lp-node-lp PRIVATE cxx_std_17)
  set_target_properties(beers-test-lp-node-lp PROPERTIES UNITY_BUILD OFF)
  # The check LPs of the agreement test (first solves without a basis).
  target_compile_definitions(beers-test-lp-node-lp PRIVATE
    BEERS_CHECK_LP_DIR="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances")
  add_test(NAME beers_unit_lp_node_lp COMMAND beers-test-lp-node-lp)
  # The cold route: first solves without a basis, behind the LP presolve.
  add_executable(beers-test-lp-cold-route TestBeersLpColdRoute.cpp)
  target_link_libraries(beers-test-lp-cold-route PRIVATE
    beers::beers Threads::Threads)
  target_compile_features(beers-test-lp-cold-route PRIVATE cxx_std_17)
  set_target_properties(beers-test-lp-cold-route PROPERTIES UNITY_BUILD OFF)
  target_compile_definitions(beers-test-lp-cold-route PRIVATE
    BEERS_CHECK_LP_DIR="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances")
  add_test(NAME beers_unit_lp_cold_route COMMAND beers-test-lp-cold-route)
  # The auxiliary LPs of the primal heuristics on the engine composite.
  add_executable(beers-test-lp-heuristic-lps TestBeersLpHeuristicLps.cpp)
  target_link_libraries(beers-test-lp-heuristic-lps PRIVATE
    beers::beers Threads::Threads)
  target_compile_features(beers-test-lp-heuristic-lps PRIVATE cxx_std_17)
  set_target_properties(beers-test-lp-heuristic-lps PROPERTIES UNITY_BUILD OFF)
  target_compile_definitions(beers-test-lp-heuristic-lps PRIVATE
    BEERS_CHECK_LP_DIR="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances")
  add_test(NAME beers_unit_lp_heuristic_lps COMMAND beers-test-lp-heuristic-lps)
  # The auxiliary LPs of the model build on the engine composite.
  add_executable(beers-test-lp-aux-lps TestBeersLpAuxLps.cpp)
  target_link_libraries(beers-test-lp-aux-lps PRIVATE
    beers::beers Threads::Threads)
  target_compile_features(beers-test-lp-aux-lps PRIVATE cxx_std_17)
  set_target_properties(beers-test-lp-aux-lps PROPERTIES UNITY_BUILD OFF)
  target_compile_definitions(beers-test-lp-aux-lps PRIVATE
    BEERS_CHECK_LP_DIR="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances")
  add_test(NAME beers_unit_lp_aux_lps COMMAND beers-test-lp-aux-lps)
  add_executable(beers-test-lp-factor TestBeersLpFactor.cpp)
  target_link_libraries(beers-test-lp-factor PRIVATE beers::beers)
  target_compile_features(beers-test-lp-factor PRIVATE cxx_std_17)
  add_test(NAME beers_unit_lp_factor COMMAND beers-test-lp-factor)
  add_executable(beers-test-lp-dual-simplex TestBeersLpDualSimplex.cpp)
  target_link_libraries(beers-test-lp-dual-simplex PRIVATE beers::beers)
  target_compile_features(beers-test-lp-dual-simplex PRIVATE cxx_std_17)
  set_target_properties(beers-test-lp-dual-simplex PROPERTIES UNITY_BUILD OFF)
  target_compile_definitions(beers-test-lp-dual-simplex PRIVATE
    BEERS_CHECK_LP_DUMP_DIR="${CMAKE_CURRENT_SOURCE_DIR}/lp_dumps")
  add_test(NAME beers_unit_lp_dual_simplex COMMAND beers-test-lp-dual-simplex)
  set_tests_properties(beers_unit_lp_dual_simplex PROPERTIES TIMEOUT 3000)
  add_executable(beers-test-lp-primal TestBeersLpPrimal.cpp)
  target_link_libraries(beers-test-lp-primal PRIVATE beers::beers)
  target_compile_features(beers-test-lp-primal PRIVATE cxx_std_17)
  target_compile_definitions(beers-test-lp-primal PRIVATE
    BEERS_CHECK_LP_DIR="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances")
  add_test(NAME beers_unit_lp_primal COMMAND beers-test-lp-primal)
  set_tests_properties(beers_unit_lp_primal PROPERTIES TIMEOUT 600)
  # From the PR #49 review fixes (review item S9): the incremental
  # verification (verifyIncremental, the verify cache) cross-checked against
  # the full pass on the same state (beers::lp::setVerifyCrossCheck; state and
  # counters restored, so the trajectory is the unchecked one): no incremental
  # accept the full pass rejects, at least one comparison.  Synthetic
  # sequences.
  add_test(NAME beers_unit_lp_verify_cache COMMAND beers-test-lp-dual-simplex)
  set_tests_properties(beers_unit_lp_verify_cache PROPERTIES TIMEOUT 120
    ENVIRONMENT "BEERS_TEST_LP_PARTS=hand,random,cost,rows;BEERS_TEST_LP_VERIFY_CROSSCHECK=1")
  # M11b: engines on concurrent threads share no state (bitwise traces).
  add_executable(beers-test-lp-threads TestBeersLpThreads.cpp)
  target_link_libraries(beers-test-lp-threads PRIVATE beers::beers)
  target_compile_features(beers-test-lp-threads PRIVATE cxx_std_17)
  target_link_libraries(beers-test-lp-threads PRIVATE Threads::Threads)
  add_test(NAME beers_unit_lp_threads COMMAND beers-test-lp-threads)
  # beers-lp-cleanup-replay (beers/tools/) replays a lambda-cleanup trace
  # (BEERS_LAMBDA_CLEANUP_TRACE); it uses lp_bench_platform.h from here.
  add_executable(beers-lp-cleanup-replay
    ${PROJECT_SOURCE_DIR}/beers/tools/BeersLpCleanupReplay.cpp)
  target_include_directories(beers-lp-cleanup-replay PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(beers-lp-cleanup-replay PRIVATE beers::beers)
  target_compile_features(beers-lp-cleanup-replay PRIVATE cxx_std_17)
  set_target_properties(beers-lp-cleanup-replay PROPERTIES UNITY_BUILD OFF)
  # beers-lp-replay solves LP request dumps (BEERS_LP_DUMP) with the native
  # solver and with Beers LP (beers/docs/lp_request_dump.md).
  add_executable(beers-lp-replay BeersLpReplay.cpp)
  target_link_libraries(beers-lp-replay PRIVATE beers::beers)
  target_compile_features(beers-lp-replay PRIVATE cxx_std_17)
  set_target_properties(beers-lp-replay PROPERTIES UNITY_BUILD OFF)
  add_executable(beers-test-recovery-budget TestRecoveryBudget.cpp)
  target_link_libraries(beers-test-recovery-budget PRIVATE beers::beers)
  target_compile_features(beers-test-recovery-budget PRIVATE cxx_std_17)
  target_compile_definitions(beers-test-recovery-budget PRIVATE
    BEERS_E226_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/e226.mps")
  add_test(NAME beers_unit_recovery_budget COMMAND beers-test-recovery-budget)
  # The complementarity probe's cap-out miss run on a hand-built model
  # (probePass called directly): capped forced sides pause the LP, a
  # converged miss as a retry pauses it again.  Instance-independent cover of
  # the path beers_lp_probe_capout_missrun_neos-1337307 reaches end to end.
  add_executable(beers-test-probe-capout TestProbeCapout.cpp)
  target_link_libraries(beers-test-probe-capout PRIVATE beers::beers)
  target_compile_features(beers-test-probe-capout PRIVATE cxx_std_17)
  add_test(NAME beers_unit_probe_capout COMMAND beers-test-probe-capout)
  add_executable(beers-test-heuristic-budget TestHeuristicBudget.cpp)
  target_link_libraries(beers-test-heuristic-budget PRIVATE beers::beers)
  target_compile_features(beers-test-heuristic-budget PRIVATE cxx_std_17)
  add_test(NAME beers_heuristic_nominal_budget COMMAND beers-test-heuristic-budget)
  set_tests_properties(beers_heuristic_nominal_budget PROPERTIES
    ENVIRONMENT "BEERS_DETERMINISTIC=1")

  # The auxiliary-LP clock (BeersLpWorkClock::kAuxiliary): presolve,
  # postsolve and scans are booked on make_aux_lp's LPs only, and a work
  # limit stops the presolve (docs/determinism.md, "Auxiliary-LP clock").
  add_executable(beers-test-aux-lp-work TestAuxLpWork.cpp)
  target_link_libraries(beers-test-aux-lp-work PRIVATE beers::beers)
  target_compile_features(beers-test-aux-lp-work PRIVATE cxx_std_17)
  add_test(NAME beers_aux_lp_work COMMAND beers-test-aux-lp-work)

  # A PADM block (beers/padm/padm_block.h): a continuous linear block on
  # the LP interface solves, edits and stops under a tick clamp as the
  # solver object it was built in; integer blocks stay solver objects; the
  # warm state of a PadmReformulation on one instance; a quadratic
  # objective is refused by the instance loader and by a block.
  add_executable(beers-test-padm-block TestPadmBlock.cpp)
  # The test starts a std::thread (the scheduler case).
  find_package(Threads REQUIRED)
  target_link_libraries(beers-test-padm-block PRIVATE beers::beers
    Threads::Threads)
  target_compile_features(beers-test-padm-block PRIVATE cxx_std_17)
  add_test(NAME beers_padm_block COMMAND beers-test-padm-block
    "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
    "${BEERS_INSTANCE_ROOT}/malformed/quadratic_objective")

  add_executable(beers-test-rounding-budget TestRoundingBudget.cpp)
  target_link_libraries(beers-test-rounding-budget PRIVATE beers::beers)
  target_compile_features(beers-test-rounding-budget PRIVATE cxx_std_17)
  if(TARGET beers)
    add_test(NAME "beers_user_service_budget"
      COMMAND "$<TARGET_FILE:beers-test-user-heur>" detservice
        "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
        "$<TARGET_FILE:beers>")
    set_tests_properties("beers_user_service_budget" PROPERTIES
      ENVIRONMENT "BEERS_DETERMINISTIC=1;BEERS_TICKS_PER_SEC=210000000")
    add_test(NAME "beers_deterministic_backend"
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_deterministic_backend.py"
        "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
    # its solves run at up to four threads
    set_tests_properties("beers_deterministic_backend" PROPERTIES PROCESSORS 4)
  endif()
  foreach(_case effort retry-budget zero deadline integer invalid-rate
                invalid-rate-inf persistent-wall)
    set(_test "beers_rounding_budget_${_case}")
    set(_mode "${_case}")
    if(_case STREQUAL "invalid-rate-inf")
      set(_mode "invalid-rate")
    endif()
    add_test(NAME "${_test}" COMMAND beers-test-rounding-budget "${_mode}")
    if(_case STREQUAL "persistent-wall")
      set_tests_properties("${_test}" PROPERTIES ENVIRONMENT "BEERS_DETERMINISTIC=0")
    elseif(_case STREQUAL "invalid-rate")
      set_tests_properties("${_test}" PROPERTIES
        ENVIRONMENT "BEERS_DETERMINISTIC=1;BEERS_TICKS_PER_SEC=nan")
    elseif(_case STREQUAL "invalid-rate-inf")
      set_tests_properties("${_test}" PROPERTIES
        ENVIRONMENT "BEERS_DETERMINISTIC=1;BEERS_TICKS_PER_SEC=inf")
    elseif(_case STREQUAL "retry-budget")
      set_tests_properties("${_test}" PROPERTIES
        ENVIRONMENT "BEERS_DETERMINISTIC=1;BEERS_TICKS_PER_SEC=210000000")
    else()
      set_tests_properties("${_test}" PROPERTIES
        ENVIRONMENT "BEERS_DETERMINISTIC=1;BEERS_TICKS_PER_SEC=1")
    endif()
  endforeach()

  add_executable(beers-test-follower-unboundedness TestFollowerUnboundedness.cpp)
  target_link_libraries(beers-test-follower-unboundedness PRIVATE beers::beers)
  target_compile_features(beers-test-follower-unboundedness PRIVATE cxx_std_17)
  set_target_properties(beers-test-follower-unboundedness PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_follower_unboundedness COMMAND beers-test-follower-unboundedness)
  if(TARGET beers)
    add_test(NAME beers_follower_unboundedness_cli
             COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_follower_unboundedness.py"
                     "$<TARGET_FILE:beers>")
  endif()

  # Compile the actual certificate routine with unsafe arithmetic flags.
  # Rename its public symbol so these binaries cannot use the safe library copy.
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
      # Clang 19 and recent Apple Clang diagnose infinity in the shared
      # headers under these deliberately unsafe flags. Keep the diagnostic
      # everywhere else; these two tests verify that the routine refuses
      # to certify before inspecting bounds in either unsafe mode.
      check_cxx_compiler_flag("-Werror=nan-infinity-disabled"
        BEERS_HAS_NAN_INFINITY_WARNING)
    endif()
    foreach(_mode fast finite)
      set(_target "beers-test-follower-unboundedness-${_mode}")
      # The harness constructs an infinite bound, so compile it normally;
      # only the separately renamed certificate routine needs unsafe flags.
      set(_unsafe_routine "${_target}-routine")
      add_library(${_unsafe_routine} OBJECT
        "${PROJECT_SOURCE_DIR}/beers/core/follower_unboundedness.cpp")
      target_link_libraries(${_unsafe_routine} PRIVATE beers::beers)
      target_compile_features(${_unsafe_routine} PRIVATE cxx_std_17)
      target_compile_definitions(${_unsafe_routine} PRIVATE
        check_follower_unboundedness=beers_unsafe_follower_unboundedness_check)
      set_target_properties(${_unsafe_routine} PROPERTIES UNITY_BUILD OFF)
      add_executable(${_target} TestFollowerUnboundednessArithmetic.cpp
        $<TARGET_OBJECTS:${_unsafe_routine}>)
      target_link_libraries(${_target} PRIVATE beers::beers)
      target_compile_features(${_target} PRIVATE cxx_std_17)
      target_compile_definitions(${_target} PRIVATE
        check_follower_unboundedness=beers_unsafe_follower_unboundedness_check)
      set_target_properties(${_target} PROPERTIES UNITY_BUILD OFF)
      if(_mode STREQUAL "fast")
        target_compile_options(${_unsafe_routine} PRIVATE -ffast-math)
      else()
        target_compile_options(${_unsafe_routine} PRIVATE -ffinite-math-only)
      endif()
      if(BEERS_HAS_NAN_INFINITY_WARNING)
        target_compile_options(${_unsafe_routine} PRIVATE -Wno-nan-infinity-disabled)
      endif()
      add_test(NAME "beers_follower_unboundedness_${_mode}_arithmetic" COMMAND ${_target})
    endforeach()
  endif()

  # A test whose solver runs at two threads or more declares its threads to
  # ctest (PROCESSORS), so that ctest -j does not run more busy threads than
  # it has slots.  The count is the value after the test's thread argument
  # (--threads N or -j N) among the arguments after TEST_NAME.
  function(_beers_processors TEST_NAME)
    set(_threads 1)
    set(_take_next FALSE)
    foreach(_arg IN LISTS ARGN)
      if(_take_next)
        set(_threads "${_arg}")
        set(_take_next FALSE)
      elseif(_arg STREQUAL "--threads" OR _arg STREQUAL "-j")
        set(_take_next TRUE)
      endif()
    endforeach()
    if(_threads GREATER 1)
      set_tests_properties("${TEST_NAME}" PROPERTIES PROCESSORS ${_threads})
    endif()
  endfunction()

  # add_test(NAME <name> COMMAND <command...>) with the PROCESSORS of the
  # command's thread argument.
  function(_beers_add_test)
    cmake_parse_arguments(PARSE_ARGV 0 _bat "" "NAME" "COMMAND")
    add_test(NAME "${_bat_NAME}" COMMAND ${_bat_COMMAND})
    _beers_processors("${_bat_NAME}" ${_bat_COMMAND})
  endfunction()

  macro(_beers_test TEST_NAME INSTANCE_RELPATH TIME_LIMIT SUFFIX)
    add_test(
      NAME "${TEST_NAME}${SUFFIX}"
      COMMAND ${Python3_EXECUTABLE} "${BEERS_SCRIPT}"
              --kkt-solver     "$<TARGET_FILE:beers>"
              --instance       "${BEERS_INSTANCE_ROOT}/${INSTANCE_RELPATH}"
              --solver-backend highs
              --time-limit     ${TIME_LIMIT}
              --relaxation     lp-lp
              ${ARGN}
    )
    _beers_processors("${TEST_NAME}${SUFFIX}" ${ARGN})
  endmacro()

  macro(add_beers_test TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _beers_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "")
  endmacro()

  # The bilevel primal heuristics that run under -r mip-lp with integer
  # leader columns since issue #104.  A case that tests a tree mechanism
  # under -r mip-lp switches them off (their early incumbents close the
  # tree it needs), which gives the solve it had before; the C++ drivers
  # use the same set (TestUtil.hpp, kMipLpTreeHeuristicsOff).
  # BEERS_MIPLP_TREE_HEUR_OFF_O: as -o pairs; ..._SA: as --solver-arg pairs
  # of check_kkt_bounds.py.
  set(BEERS_MIPLP_TREE_HEUR_OFF_O)
  set(BEERS_MIPLP_TREE_HEUR_OFF_SA)
  foreach(_o bilevel_greedy=off bilevel_padm_root=off bilevel_padm_node=off
             bilevel_dvs_seeded=off bilevel_dvs_root_lp=off
             bilevel_dvs_no_point=off)
    list(APPEND BEERS_MIPLP_TREE_HEUR_OFF_O -o ${_o})
    list(APPEND BEERS_MIPLP_TREE_HEUR_OFF_SA --solver-arg=-o --solver-arg=${_o})
  endforeach()

  macro(add_beers_test_pscost TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _beers_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "_pscost" --branching-rule pseudocost)
  endmacro()

  if(TARGET beers)
    # Easy instances — solve to optimality within 60 s
    add_beers_test(beers_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
    add_beers_test(beers_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
    add_beers_test(beers_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)

    # Harder instances — 15 s time limit
    add_beers_test(beers_bmilplib_110_10_tl "benchmark-mixed-integer/bmilplib_110_10" 15)
    add_beers_test(beers_bmilplib_410_8_tl  "benchmark-mixed-integer/bmilplib_410_8"  15)

    # Regression net for the complementarity-aware presolve + B&B completeness
    # fixes: instances that were silently wrong before the guards.
    add_beers_test(beers_miblp_20_20_50_0110_15_5 "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 30)
    add_beers_test(beers_general20-20-20-20-20-2  "benchmark-interdiction/general20-20-20-20-20-2"  30)
    add_beers_test(beers_general20-20-10-20-20-4  "benchmark-interdiction/general20-20-10-20-20-4"  60)
    # The root LP re-solved warm across the aggregated row: OR10x100-0.50_10.dat-50
    # derives an aggregated row, and the root LP must start from the first
    # LP's basis with that one row basic (not fall back to a cold solve), and
    # still reach the optimum.
    _beers_test(beers_OR10x100-0.50_10.dat-50 "benchmark-interdiction/OR10x100-0.50_10.dat-50" 60
              "_warm_root"
              --solver-arg=-V
              --require "^  SD root block .*EF: aggregated row derived"
              --require "^[[]sd-root-agg[]] root LP seeded with the first LP's basis [(]1 later rows basic[)]$"
              --require-optimal --reference-optimum 26100.1384554)
    # The second root seed is the plain LP's optimum (the presolved model
    # without the strong-duality rows), which does not depend on which optimal
    # vertex the root LP returns: on OR10x100-0.50_10.dat-50 PADM (alt) from it
    # gives the root incumbent 27383.95 on every seed, where the root vertex
    # and the first LP's vertex give 28454.82 at best.
    foreach(_seed 0 3)
      _beers_test(beers_OR10x100-0.50_10.dat-50 "benchmark-interdiction/OR10x100-0.50_10.dat-50" 60
                "_plain_seed_s${_seed}"
                --solver-arg=-V --solver-arg=--seed --solver-arg=${_seed}
                --require "^[[]sd-root-agg[]] plain LP [(]second root seed[)]: optimal"
                --require "^ +[*] PADM [(]alt[)] +27383[.]95"
                --require-optimal --reference-optimum 26100.1384554)
    endforeach()
    # One facet per link, one family on every link: the corner is the
    # extended formulation's exact projection, so the strong-duality block
    # appends that corner alone and solves no LP (no first LP, no EF).
    _beers_test(beers_general20-20-10-20-20-4 "benchmark-interdiction/general20-20-10-20-20-4" 60
              "_single_facet"
              --solver-arg=-V
              --require "^  SD root block .*one facet per link, the corner is the projection. 1 corner row appended"
              --require "^[[]sd-root-agg[]] one facet per link [(][0-9]+ links[)]: the projection row is the corner, no LP here$"
              --forbid  "^[[]sd-root-agg[]] (test at the first LP optimum|EF cold solve)"
              --require-optimal --reference-optimum -201.513514)

    # Pseudocost branching rule — verifies correct bounds when pseudocost scoring
    # selects complementarity pairs.
    add_beers_test_pscost(beers_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
    add_beers_test_pscost(beers_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
    add_beers_test_pscost(beers_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)
    add_beers_test_pscost(beers_bmilplib_110_10_tl "benchmark-mixed-integer/bmilplib_110_10" 15)
    add_beers_test_pscost(beers_bmilplib_410_8_tl  "benchmark-mixed-integer/bmilplib_410_8"  15)

    # --preset literature (beers/app/presets.cpp): the reference optimum, the banner
    # rows, and a root heuristics table holding PADM alone.  On this instance
    # the defaults also run DVS (root LP), PADM (alt) and CLNS, so the --forbid
    # is not vacuous.  The preset selects the built-in HiGHS simplex
    # (bilevel_simplex_solver=highs): the summary has no LP routes block,
    # which the engine prints whenever it took a solve.
    _beers_test(beers_general20-20-10-20-20-4 "benchmark-interdiction/general20-20-10-20-20-4" 60
              "_preset_literature"
              --solver-arg=--preset --solver-arg=literature
              --require "^  Preset +literature$"
              --require "^  Compl[.] cuts +off$"
              --forbid  "^  LP routes "
              --require "^ +[*] PADM +-?[0-9]"
              --forbid  "^ +[*]? +(DVS|CLNS|Greedy|Round|PADM [(])")
    # An explicit simplex solver beats the preset's: the banner names the
    # override and the engine answers solves.
    _beers_test(beers_general20-20-10-20-20-4 "benchmark-interdiction/general20-20-10-20-20-4" 60
              "_preset_literature_simplex_override"
              --solver-arg=--preset --solver-arg=literature
              --solver-arg=--simplex --solver-arg=beers-lp
              --require "^  Preset +literature$"
              --require "^  Overrides +bilevel_simplex_solver=beers-lp$"
              --require "^  LP routes +[1-9]")
  endif()

  add_executable(beers-test-sd-root-restart TestSdRootRestart.cpp)
  target_link_libraries(beers-test-sd-root-restart PRIVATE beers::beers)
  target_compile_features(beers-test-sd-root-restart PRIVATE cxx_std_17)
  set_target_properties(beers-test-sd-root-restart PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_sd_root_restart COMMAND beers-test-sd-root-restart)
  # Two root solves keep to the solve's limits (TestRootSolveLimits.cpp):
  # the analytic centre's interior point solve on a random LP with 600000
  # columns (52 s without a limit) ends within its 2 s limit plus 5 s with
  # kTimeLimit and no centre stored (control: a small LP without a limit
  # gets a centre); a user interrupt before the plain LP of the second
  # root-heuristic seed skips it (control: solved without one); a restart
  # drops that LP's optimum.  About 3 s and 1 GB.
  add_executable(beers-test-root-solve-limits TestRootSolveLimits.cpp)
  target_link_libraries(beers-test-root-solve-limits PRIVATE beers::beers)
  target_compile_features(beers-test-root-solve-limits PRIVATE cxx_std_17)
  set_target_properties(beers-test-root-solve-limits PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_root_solve_limits COMMAND beers-test-root-solve-limits)
  set_tests_properties(beers_unit_root_solve_limits PROPERTIES TIMEOUT 120)

  # A MIP solve with output_flag=false writes nothing to std::cout, also
  # under BEERS_VERBOSE: the PADM lanes solve their MIP blocks silenced on
  # their own threads while the root pass redirects std::cout, and the
  # [root-timing] block written from two of them at once corrupted the heap
  # (issue #445).  Control: output_flag=true prints the block.
  add_executable(beers-test-silent-mip-stdout TestSilentMipStdout.cpp)
  target_link_libraries(beers-test-silent-mip-stdout PRIVATE beers::beers
    Threads::Threads)
  target_compile_features(beers-test-silent-mip-stdout PRIVATE cxx_std_17)
  set_target_properties(beers-test-silent-mip-stdout PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_silent_mip_stdout
    COMMAND beers-test-silent-mip-stdout)
  set_tests_properties(beers_unit_silent_mip_stdout PROPERTIES TIMEOUT 120)

  if(TARGET beers)
    # Stock mip-lp restarts after SD delivery exercise the postsolve row map
    # when rebuilding an incumbent. The optimum was verified with restarts off.
    # Require restart #2 so a solve with only one restart cannot pass.
    # miblp_20_20_50_0110_15_5 restarts four times under the default
    # configuration, with the standard solver's root vertex as with the cold
    # route's (bilevel_node_lp_cold_solves).  (miblp_20_15_50_0110_10_10, used
    # before, restarts twice from the standard solver's root and not at all
    # from the cold route's, for every seed: the cold route's tree does not
    # depend on the seed there.)  -274.985580 is the -r mip-lp optimum (the
    # -r lp-lp optimum is -285.819983).
    _beers_test(beers_miblp_20_20_50_0110_15_5 "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 30
              "_miplp_restarts"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum -274.985580
              --require "^.pair-restart. #2 ")

    # Restart presolve reduces the appended SD rows with the rest of the model
    # (K5050W12.KNP: the first restart at node ~1300 cuts the matrix from 754
    # to 695 nonzeros). Require SD delivery (the aggregated row and corner
    # rows), a restart and a feasible reported incumbent.
    # (K5050W12.KNP gets an aggregated row; an instance with a single
    # overestimator type per link has none, its corner being the exact
    # projection.)
    # The tests of the pair tree under -r mip-lp below run with
    # bilevel_sd_exact_row=off: on these instances every linking leader column
    # is declared binary and every linked follower dual is bounded, so the
    # default adds the exact strong-duality rows.  The tree then closes at or
    # near the root, before the mechanism under test is reached.
    _beers_test(beers_K5050W12.KNP "benchmark-interdiction/K5050W12.KNP" 10
              "_miplp_sd_restart"
              --relaxation mip-lp --threads 1
              --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
              --require "^  SD root block .*aggregated row derived.*[1-9] corner rows? appended"
              --require "^.pair-restart. #1 "
              --require "^  Solution status +feasible")
    # The bilevel heuristics under -r mip-lp (issue #104; heuristics.md,
    # "mip-lp heuristics"): they run whether or not the leader has integer
    # columns.  h80x6320d has a continuous leader (the mip-lp model is the
    # lp-lp model); the cases below it each prove one engine's incumbent on
    # a leader with integer columns, under -V, whose line names the count.
    # Every line it requires comes from the root; the run goes on to the
    # node limit, about the tree a 20 s run explores on an idle core (1795
    # nodes), so the driver's bound checks cover that tree.  -t 300 only
    # guards against a hang.
    _beers_test(beers_h80x6320d_0_100 "benchmark-mixed-integer/h80x6320d_0_100" 300
              "_miplp_heuristics_on"
              --relaxation mip-lp --threads 1 --solver-arg=-V
              --solver-arg=-o --solver-arg=mip_max_nodes=1700
              --require "^  Relaxation +mip-lp$"
              --require "^[[]heuristics[]] enabled under mip-lp: 0 integer leader columns$"
              --require "^  Heuristics +objective"
              --require "^ +[*]? +Completion +[0-9]")
    # The completion: on T1-6-2 (50 integer leader columns) its point from
    # the root LP leader, rounded, is the optimum and the injected one.
    _beers_test(beers_T1-6-2 "benchmark-pure-integer/T1-6-2" 30
              "_miplp_heuristic_completion"
              --relaxation mip-lp --threads 1 --solver-arg=-V
              --require-optimal --reference-optimum -134.666666667
              --require "^[[]heuristics[]] enabled under mip-lp: 50 integer leader columns$"
              --require "^ +[*] +Completion +-134[.]666")
    # PADM: on K5050W12.KNP (50 integer leader columns) its first block is a
    # MIP, and its point is the optimum 4 562 and the injected one.
    _beers_test(beers_K5050W12.KNP "benchmark-interdiction/K5050W12.KNP" 30
              "_miplp_heuristic_padm"
              --relaxation mip-lp --threads 1 --solver-arg=-V
              --require-optimal --reference-optimum 4562
              --require "^[[]heuristics[]] enabled under mip-lp: 50 integer leader columns$"
              --require "^ +[*] +PADM +4562 ")
    # The dual vertex search: on bmilplib_410_8 (410 integer leader columns,
    # which the root-LP lane walks fixed: int_fixed=410) the lane's point is
    # the injected one.  The completion and PADM are off, so the case shows
    # this engine's own point (PADM's beats it with both on).
    _beers_test(beers_bmilplib_410_8 "benchmark-mixed-integer/bmilplib_410_8" 60
              "_miplp_heuristic_dvs"
              --relaxation mip-lp --threads 1 --solver-arg=-V
              --solver-arg=-o --solver-arg=mip_max_nodes=1
              --solver-arg=-o --solver-arg=bilevel_greedy=off
              --solver-arg=-o --solver-arg=bilevel_padm_root=off
              --solver-arg=-o --solver-arg=bilevel_padm_node=off
              --require "^[[]heuristics[]] enabled under mip-lp: 410 integer leader columns$"
              --require "^[[]dvs-rootlp[]] .* int_fixed=410 int_row_viol=[0-9]+$"
              --require "^ +[*] +DVS [(]root LP[)] +-?[0-9]")
    # The integer-column walk also runs on an exact strong-duality model
    # under -r lp-lp (binarized linking columns): the search refused every
    # model with an integer column before issue #104.  The seeded walk starts
    # from the completion's point (21) with its 24 binary columns fixed, finds
    # its start vertex's pinned LP feasible there (start=21) and pivots on the
    # follower's dual polyhedron (205 moves measured).
    _beers_test(beers_tree-25_1-3-3_001 "benchmark-network-interdiction/tree-25_1-3-3_001" 30
              "_dvs_integer_walk"
              --threads 1 --solver-arg=-V --require-optimal --reference-optimum 13
              --require "^[[]dvs-seeded[]] src=[^ ]+ src_obj=21 start=21 .* moves=[1-9][0-9]* .* int_fixed=24 int_row_viol=0$")
    # Incumbent restarts of pair models with integer columns
    # (bilevel_mixed_pair_restarts, restart_policy.md, issue #87).  On
    # interKP-400-100-4-3 at seed 1 the second stock restart's rebuild is
    # unchanged (the stall flag is set), and the incumbent trigger still fires
    # after it, because the incumbent's cutoff decides something (issue
    # #271): 205 of the 801 open pairs are resolved, 139 of them only by the
    # check's probe pass, so the global domain alone (66, under a tenth) would
    # not restart.  The first --require checks that order and the probe's
    # share on the trigger line.  The seed is chosen for the tree: seeds 0, 1,
    # 4, 6, 8, 11, 15, 18 and 19 show the order, seeds 13 and 16 trigger
    # before any unchanged rebuild, seed 17 after the probe budget is spent,
    # and the other seeds of 0-19 have no trigger within the node limit.  The
    # control turns the option off: no trigger, and the stock restarts still
    # happen, so the --forbid is not vacuous.  Restarts follow node counts, so
    # the lines do not depend on the machine's speed: the trigger comes at
    # node 21 300, and a node limit of 60 000 ends the run (about 16 s in a
    # release build).
    # The case keeps its seed: what the probe pass resolves beyond the
    # global domain depends on the global domain the tree has built when its
    # incumbent arrives.  A point handed to the tree
    # (TestInjectedIncumbent.cpp) is checked only at the end of the round it
    # starts, and that round's propagation under its cutoff resolves the
    # pairs first, so the pass resolves none of them.
    _beers_test(beers_interKP-400-100-4-3 "benchmark-interdiction/interKP-400-100-4-3" 300
              "_miplp_restart_policy"
              --relaxation mip-lp --threads 1
              ${BEERS_MIPLP_TREE_HEUR_OFF_SA}
              --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
              --solver-arg=--seed --solver-arg=1
              --solver-arg=-o --solver-arg=mip_max_nodes=60000
              --require "(?s)[(]unchanged[)]$.*^.pair-restart. incumbent trigger at node [0-9]+: (?-s:.*), [0-9]+ of 801 open pairs resolved, [1-9][0-9]* of them by the probe pass under the cutoff"
              --require "^  Solution status +feasible")
    _beers_test(beers_interKP-400-100-4-3 "benchmark-interdiction/interKP-400-100-4-3" 300
              "_miplp_restart_policy_off"
              --relaxation mip-lp --threads 1
              --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
              --solver-arg=--seed --solver-arg=1
              --solver-arg=-o --solver-arg=mip_max_nodes=60000
              --solver-arg=-o --solver-arg=bilevel_mixed_pair_restarts=off
              --require "^.pair-restart. #2 "
              --forbid  "incumbent trigger")
    # The LP relaxation keeps the model's free sides of pair duals and of
    # non-pair continuous columns until the first restart only
    # (HighsLpRelaxation::keepModelFreeSides): a restart's presolve may rely
    # on the derived bounds its model has as model bounds, so from then on
    # the LP uses the domain's bounds.  The case checks, on
    # interKP-400-100-4-3 at seed 0, that a restart happens (the line exists),
    # that the first round kept free sides on a nonzero number of columns,
    # and that no restart keeps any.  It checks the rule only: it does not
    # reach the leaf closure that the rule protects (a rejected leaf point
    # beyond a bound the restart's presolve relied on).  Like the other pair
    # tree cases under -r mip-lp it runs with bilevel_sd_exact_row=off: with
    # the exact rows the root takes about 12 s and the tree reaches a few
    # hundred nodes in 20 s, far from the first restart at node 2 112.
    # Restarts follow node counts: the tree restarts at nodes 2 112, 5 488
    # and 10 948, and a node limit of 15 000 ends the run after the third
    # (about 6 s in a release build); -t 300 only guards against a hang.
    _beers_test(beers_interKP-400-100-4-3 "benchmark-interdiction/interKP-400-100-4-3" 300
              "_miplp_restart_free_sides"
              --relaxation mip-lp --threads 1
              --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
              --solver-arg=--seed --solver-arg=0
              --solver-arg=-o --solver-arg=mip_max_nodes=15000
              --require "^[[]lp-free-sides[]] restart #1: LP columns with a free side kept: 0 [(]first round: [1-9][0-9]*[)]$"
              --forbid  "^[[]lp-free-sides[]] restart #[0-9]+: LP columns with a free side kept: [1-9]")
  endif()
  # The incumbent check without a restart (issue #271), on an incumbent the
  # test hands the tree (TestInjectedIncumbent.cpp): on
  # general20-20-20-20-20-2 the second stock rebuild comes back unchanged
  # (the stall flag is set) at every seed, and at the first tree round
  # after it the test offers a point that relaxes two leader rows
  # (199 941; the candidate one-opt is off, or it would offer that point
  # one row lower).  Its cutoff resolves none of the 76 open pairs and
  # fixes no column, so the tree is kept: no incumbent trigger, and the
  # run ends Optimal at 99 941, the -r mip-lp optimum.  The root and stock
  # heuristics are off: the tree's own incumbents then relax three leader
  # rows or more (299 925 and above) when the point arrives, so the point
  # reaches the check at every seed (seeds 0 to 39).
  add_executable(beers-test-injected-incumbent TestInjectedIncumbent.cpp
    "${PROJECT_SOURCE_DIR}/beers/app/presets.cpp")
  target_include_directories(beers-test-injected-incumbent PRIVATE
    "${PROJECT_SOURCE_DIR}/beers/app")
  target_link_libraries(beers-test-injected-incumbent PRIVATE beers::beers)
  target_compile_features(beers-test-injected-incumbent PRIVATE cxx_std_17)
  set_target_properties(beers-test-injected-incumbent PROPERTIES UNITY_BUILD OFF)
  set(BEERS_CHECK_POINTS "${BEERS_INSTANCE_ROOT}/points")
  add_test(NAME beers_general20-20-20-20-20-2_miplp_incumbent_check
    COMMAND beers-test-injected-incumbent
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-20-20-20-2"
      "${BEERS_CHECK_POINTS}/general20-20-20-20-20-2_two_relaxed_rows.sol"
      unchanged 0 100000 99941 --require-optimal
      -o bilevel_candidate_one_opt=off
      -o bilevel_root_heuristics=off -o mip_heuristic_effort=0
      "[(]unchanged[)]$"
      "^\\[test\\] point 1 offered"
      "^\\[pair-restart\\] incumbent check at node [0-9]+: incumbent 199941, .*, 0 of 76 open pairs resolved, 0 of them by the probe pass under the cutoff.* no restart$"
      "!incumbent trigger")
  if(TARGET beers)
    # A check that keeps the tree on pairs its probe pass resolves, then the
    # stale stall flag (issue #271): weish11.dat-50 (vendored from BOBILib) at
    # seed 7.  After an unchanged rebuild the incumbent at node 29 843
    # resolves 6 of the 80 open pairs, all of them only by the check's probe
    # pass, under a tenth: the tree is kept and takes the pass's column
    # decisions.  With them 21 of the 202 column bounds are tighter than the
    # model's, so the next incumbent restarts without a check, and the run
    # ends Optimal at 595.905882353, the -r mip-lp optimum, in 226 336
    # nodes (about 30 s in a release build).  The proof needs the whole
    # tree, so no node limit can end the run; its node count does not
    # depend on the clock, and -t 300 only guards against a hang.  The seed
    # is chosen for the tree: of seeds 0-19, 7, 9, 12, 14 and 19 show the
    # order, all without a restart between the two lines.
    # The case keeps its seed for the reason the restart policy case above
    # does: a handed point leaves the probe pass nothing to resolve.
    _beers_test(beers_weish11.dat-50 "benchmark-interdiction/weish11.dat-50" 300
              "_miplp_incumbent_check_probe"
              --relaxation mip-lp --threads 1
              ${BEERS_MIPLP_TREE_HEUR_OFF_SA} --require-optimal
              --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
              --reference-optimum 595.905882353
              --solver-arg=--seed --solver-arg=7
              --require "(?s)[(]unchanged[)]$.*^.pair-restart. incumbent check at node [0-9]+: (?-s:.*), [1-9][0-9]* of [0-9]+ open pairs resolved, [1-9][0-9]* of them by the probe pass under the cutoff(?-s:.*) no restart$.*^.pair-restart. incumbent trigger at node [0-9]+: (?-s:.*), no check: [0-9]+ of [0-9]+ columns tightened since the unchanged rebuild$")
  endif()
  # The same check at a pause of the asynchronous tree (four threads), on
  # interdiction45-3 at seed 5 (TestAsyncTreeIncumbentPause.cpp): the three
  # other scheduler threads are held by the test, so worker 0 processes
  # every node of the four-worker tree, and the run does not depend on
  # thread timing.  A stock rebuild comes back unchanged, and the incumbent
  # at node 29 124 resolves 1 of the 66 open pairs, by the check's probe
  # pass, so the tree is kept at the pause that checks it.  An
  # Optimal claim must match 558.691176471, the -r mip-lp optimum; the node
  # limit ends the run after the first checks (about 11 s in a release
  # build).
  add_executable(beers-test-async-tree-incumbent-pause TestAsyncTreeIncumbentPause.cpp)
  target_link_libraries(beers-test-async-tree-incumbent-pause PRIVATE beers::beers)
  target_compile_features(beers-test-async-tree-incumbent-pause PRIVATE cxx_std_17)
  set_target_properties(beers-test-async-tree-incumbent-pause PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_interdiction45-3_miplp_j4_incumbent_check
    COMMAND beers-test-async-tree-incumbent-pause check
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/interdiction45-3"
      5 40000 558.691176471)
  # The incumbent trigger on a mip-lp run that solves
  # (TestInjectedIncumbent.cpp): K5050W12.KNP gets a point of objective
  # 6 471 before the root and the optimum 4 562 at the first tree round,
  # which closes far more than a quarter of the tree-start gap; the trigger
  # restarts the tree, and the run ends Optimal at 4 562, the -r mip-lp
  # optimum.  The guessed-cutoff sub-MIP is off, so the test sees the
  # trigger alone, and the root and stock heuristics are off, so the tree
  # still holds the first point when the second arrives (seeds 0 to 39).
  add_test(NAME beers_K5050W12.KNP_miplp_incumbent_restart
    COMMAND beers-test-injected-incumbent
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/K5050W12.KNP"
      "${BEERS_CHECK_POINTS}/K5050W12.KNP_6471.sol,${BEERS_CHECK_POINTS}/K5050W12.KNP_optimum.sol"
      setup,tree 1 60000 4562 --require-optimal
      -o bilevel_guessed_cutoff_submip=off
      -o bilevel_root_heuristics=off -o mip_heuristic_effort=0
      -o bilevel_sd_exact_row=off
      "^\\[test\\] point 1 offered after setup"
      "^\\[test\\] point 2 offered at the top of a tree round, incumbent 6471$"
      "^\\[pair-restart\\] incumbent trigger at node [0-9]+: 6471 -> 4562 ")
  if(TARGET beers)
    # The guessed-cutoff sub-MIP (runGuessedCutoffSubMip, heuristics.md): on
    # interKP-400-100-4-4 at seed 6 the tree's incumbent is 7 749 (optimum
    # 4 755), and without the sub-MIP it is still 7 749 at node 50 000.  The
    # sub-MIP under the guessed cutoff (5 605.7, halfway between the dual
    # bound 3 462.4 and the incumbent) finds 4 755 at the first work
    # milestone, node 20 759.  The point's restart request meets an unchanged
    # rebuild, so the cutoff is checked first (issue #271): the check's probe
    # pass proves that no better solution exists, and the tree closes without
    # the restart, at node 20 868, well inside the node limit.  The seed is
    # chosen for the tree: of seeds 0-25, 6, 13, 17, 20 and 25 show the
    # check.
    # The case keeps its seed: the chain needs a tree that finds no incumbent
    # near the optimum before the first work milestone, and a global domain
    # that leaves the check to the probe pass.  The refuted-guess case below
    # and its controls show the call schedule at every seed.
    _beers_test(beers_interKP-400-100-4-4 "benchmark-interdiction/interKP-400-100-4-4" 120
              "_miplp_guessed_cutoff"
              --relaxation mip-lp --threads 1
              ${BEERS_MIPLP_TREE_HEUR_OFF_SA} --require-optimal
              --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
              --reference-optimum 4755
              --solver-arg=--seed --solver-arg=6
              --solver-arg=-o --solver-arg=mip_max_nodes=50000
              --require "(?s)[(]unchanged[)]$.*^.pair-restart. guessed-cutoff check at node [0-9]+: incumbent 4755, the probe proves no better solution. tree closed$")
  endif()
  # A refuted guess is not repeated (check_guessed_cutoff_refuted.py, on
  # the TestInjectedIncumbent.cpp driver): weish13.dat-50 (vendored from
  # BOBILib) gets its optimum 759.423076923 (a point of a full -r mip-lp
  # solve) after setup and runs without restarts, so the tree keeps a dual
  # bound well below it.  The first call, at the first work milestone
  # (50 000 LP iterations), guesses about 660, halfway between the dual
  # bound (about 561) and the cutoff, below the optimum, and its sub-MIP
  # ends Infeasible.  The second call, at four times that work (dual bound
  # about 595), must guess halfway between the refuted guess and the cutoff
  # (about 710), not halfway from the dual bound (about 677), and no call
  # may guess a refuted value.  The run stops right after the second call
  # (--stop-after), whatever node it comes at, in about 12 s; its incumbent
  # there must be the optimum, and it must not claim Infeasible.  Seeds 0
  # to 39 show the mechanism at every seed.
  add_test(NAME beers_weish13.dat-50_miplp_guessed_cutoff_refuted
    COMMAND ${Python3_EXECUTABLE}
      "${CMAKE_CURRENT_SOURCE_DIR}/check_guessed_cutoff_refuted.py"
      $<TARGET_FILE:beers-test-injected-incumbent>
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/weish13.dat-50"
      "${BEERS_CHECK_POINTS}/weish13.dat-50_optimum.sol"
      setup 0 100000000 759.423076923 --require-incumbent --echo
      --stop-after 2 "^\\[guessed-cutoff\\] at work"
      -o mip_allow_restart=false
      -o bilevel_sd_exact_row=off
      "^\\[test\\] point 1 offered after setup")
  set_tests_properties(beers_weish13.dat-50_miplp_guessed_cutoff_refuted
    PROPERTIES TIMEOUT 300)
  # A user point of another width is declined, not read: weish13.dat-50 gets
  # the exact strong-duality rows of its declared-binary leader, so its KKT
  # model has product columns that the stored point (written for the pair
  # model) lacks.
  add_test(NAME beers_weish13.dat-50_miplp_user_point_other_width
    COMMAND beers-test-injected-incumbent
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/weish13.dat-50"
      "${BEERS_CHECK_POINTS}/weish13.dat-50_optimum.sol"
      setup 0 1 759.423076923 --other-width
      "^\\[test\\] point 1 offered after setup"
      "User solution has [0-9]+ entries, the model has [0-9]+ columns: ignored$")
  # Its controls: with bilevel_guessed_cutoff_submip off, and under the
  # literature preset (which sets it off), the same run makes no call up to
  # 100 000 LP iterations (--stop-at-lp-iterations; the run must get
  # there), past the first work milestone: the stock heuristics take at
  # most a twentieth of the iterations (mip_heuristic_effort), and the run
  # with the option on calls at the milestone at every seed.
  foreach(_ctl off literature)
    if(_ctl STREQUAL "off")
      set(_ctl_args -o bilevel_guessed_cutoff_submip=off)
    else()
      set(_ctl_args --preset literature)
    endif()
    add_test(NAME beers_weish13.dat-50_miplp_guessed_cutoff_${_ctl}
      COMMAND beers-test-injected-incumbent
        "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/weish13.dat-50"
        "${BEERS_CHECK_POINTS}/weish13.dat-50_optimum.sol"
        setup 0 100000000 759.423076923 --require-incumbent
        --stop-at-lp-iterations 100000 ${_ctl_args}
        -o mip_allow_restart=false
        -o bilevel_sd_exact_row=off
        "^\\[test\\] point 1 offered after setup"
        "!guessed-cutoff")
  endforeach()
  # The candidate one-opt (setupCandidateOneOpt, heuristics.md):
  # general20-20-20-20-20-2 relaxes leader rows at objective cost 1e5 each.
  # At the first tree round the test offers a point that relaxes a row it
  # does not need (199 941, TestInjectedIncumbent.cpp); the one-opt offers
  # it one unit lower, at the optimum 99 941, whatever incumbent the seed's
  # tree holds (seeds 0 to 39).  The -V line of the move is the check.  Its
  # controls: with bilevel_candidate_one_opt off, and under the literature
  # preset (which sets it off), the same point is taken as given and no
  # point moves.  TestMechanismModels.cpp checks the move on a constructed
  # model.
  add_test(NAME beers_general20-20-20-20-20-2_miplp_candidate_one_opt
    COMMAND beers-test-injected-incumbent
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-20-20-20-2"
      "${BEERS_CHECK_POINTS}/general20-20-20-20-20-2_two_relaxed_rows.sol"
      tree 0 100000 99941 --require-optimal ${BEERS_MIPLP_TREE_HEUR_OFF_O}
      "^\\[test\\] point 1 offered"
      "^\\[one-opt\\] objective 199941 -> 99941 at node ")
  foreach(_ctl off literature)
    if(_ctl STREQUAL "off")
      set(_ctl_args -o bilevel_candidate_one_opt=off)
    else()
      set(_ctl_args --preset literature)
    endif()
    add_test(NAME beers_general20-20-20-20-20-2_miplp_candidate_one_opt_${_ctl}
      COMMAND beers-test-injected-incumbent
        "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-20-20-20-2"
        "${BEERS_CHECK_POINTS}/general20-20-20-20-20-2_two_relaxed_rows.sol"
        tree 0 20000 99941 ${_ctl_args}
        "^\\[test\\] point 1 offered"
        "!one-opt")
  endforeach()

  # The same trigger restarts the asynchronous tree at four threads (issue
  # #192): decided at each pause on the synced incumbent.  On
  # interKP-400-100-5-5 at seed 3 (TestAsyncTreeIncumbentPause.cpp, the
  # setting of the check above: four threads, the three other scheduler
  # threads held, worker 0 processes every node of the four-worker tree, so
  # the run does not depend on thread timing) the first tree starts with the
  # incumbent 10 934.1, its pre-phase ends at node 1 522 without one that
  # closes a quarter of the gap, and worker 0's first dive after the fan-out
  # finds 8 080, 53 % of the tree-start gap.  The
  # pause that syncs it fires the trigger at node 1 622 and ends the
  # asynchronous tree in a restart (-V: [async-tree] ... restart); a
  # trigger in the single-worker pre-phase restarts before the fan-out and
  # has no such report (seed 0 fires there, a live control).  The run ends
  # Optimal at 5593, the -r mip-lp optimum, in about 2 s.
  add_test(NAME beers_interKP-400-100-5-5_miplp_j4_incumbent_restart
    COMMAND beers-test-async-tree-incumbent-pause trigger
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/interKP-400-100-5-5"
      3 100000 5593)

  # -r mip-lp is internal (BEERS_ALLOW_MIP_LP, solver_options.md).
  set_tests_properties(
    beers_interdiction45-3_miplp_j4_incumbent_check
    beers_interKP-400-100-5-5_miplp_j4_incumbent_restart
    PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")
  set_tests_properties(beers_interKP-400-100-5-5_miplp_j4_incumbent_restart
    beers_interdiction45-3_miplp_j4_incumbent_check
    PROPERTIES PROCESSORS 4)
  if(TARGET beers)
    set_tests_properties(
      beers_interKP-400-100-4-3_miplp_restart_policy
      beers_interKP-400-100-4-3_miplp_restart_policy_off
      beers_interKP-400-100-4-3_miplp_restart_free_sides
      beers_weish11.dat-50_miplp_incumbent_check_probe
      beers_interKP-400-100-4-4_miplp_guessed_cutoff
      beers_miblp_20_20_50_0110_15_5_miplp_restarts
      beers_K5050W12.KNP_miplp_sd_restart
      beers_h80x6320d_0_100_miplp_heuristics_on
      beers_T1-6-2_miplp_heuristic_completion
      beers_K5050W12.KNP_miplp_heuristic_padm
      beers_bmilplib_410_8_miplp_heuristic_dvs
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")

    # Fractional bounds on integer leader columns (issue #165).  UL row
    # X1 + 11 X2 >= 9 with X1 in [4, 7] and X2 in {0, 1}; the follower row
    # X1 + Y <= 5 with Y >= 1 forces X1 = 4, so X2 = 1 and the mip-lp optimum
    # of min X1 + X2 is 5.  The X2 lower bound 2/11 comes from the leader FBBT
    # (_fbbt) or from the file itself (_frac).  Read unrounded, presolve's
    # coefficient strengthening turns the row into X1 + 3 X2 >= 7.545, which
    # cuts off (4, 1), and mip-lp reported Infeasible.  The lp-lp control keeps
    # the continuous leader: its optimum 4 + 5/11 must not be rounded away.
    _beers_test(beers_synth_intbound_fbbt "synthetic/synth_intbound_fbbt" 30
              "_miplp"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum 5)
    _beers_test(beers_synth_intbound_frac "synthetic/synth_intbound_frac" 30
              "_miplp"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum 5)
    _beers_test(beers_synth_intbound_fbbt "synthetic/synth_intbound_fbbt" 30
              "_lplp"
              --threads 1 --require-optimal
              --reference-optimum 4.454545454545)
    set_tests_properties(
      beers_synth_intbound_fbbt_miplp
      beers_synth_intbound_frac_miplp
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")

    # Dual reductions after the last complementarity pair is released (issue
    # #367).  Presolve resolves every pair of these small binary-leader
    # instances, which opens the dual reductions; the implied row-dual bounds
    # recorded before a complementarity pin fixed y0 = 0 (_inf) made y4 look
    # weakly dominated, and fixing it at 0 emptied the row 3 y0 + 5 y2 +
    # 3 y4 = 4: Presolve reported Infeasible.  On _opt the same stale bounds cut
    # off the optimum and the run ended Optimal at 60.33.  The optima are the
    # brute-force values (leader enumeration, follower LP, optimistic leader
    # LP); presolve off gives the same values under both relaxations.
    foreach(_relax miplp lplp)
      if(_relax STREQUAL "miplp")
        set(_relax_args --relaxation mip-lp)
      else()
        set(_relax_args)
      endif()
      _beers_test(beers_synth_release_dualred_inf
                "synthetic/synth_release_dualred_inf" 30 "_${_relax}"
                ${_relax_args} --threads 1 --require-optimal
                --reference-optimum -1)
      _beers_test(beers_synth_release_dualred_opt
                "synthetic/synth_release_dualred_opt" 30 "_${_relax}"
                ${_relax_args} --threads 1 --require-optimal
                --reference-optimum 47.333333333333)
    endforeach()
    set_tests_properties(
      beers_synth_release_dualred_inf_miplp
      beers_synth_release_dualred_opt_miplp
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")

    # Complementarity propagation inside presolve probing reads a row pair's
    # reference bound.  Presolve rewrites the member row (on _opt the bound of
    # a <= row moves from 2 to 1.25), so the reference
    # bound must be the row's current bound, not the value stored when the
    # pair was registered: against the stored 2 a maximal activity of 1.25
    # looks nonbinding, the row's dual is fixed at 0 in the probe, and the
    # probe's verdict cuts off the optimum.  _opt (optimum 34.89, wrong 55.56)
    # and _tall (optimum -1.714, wrong 1.6) fail at the default setting; _inf
    # (optimum -8.8) ends in a wrong Infeasible with the complementarity
    # tightening off.  The optima are brute-force values under mip-lp.
    _beers_test(beers_synth_presolve_rowpair_live_opt
              "synthetic/synth_presolve_rowpair_live_opt" 30 "_miplp"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum 34.888888888889)
    _beers_test(beers_synth_presolve_rowpair_live_tall
              "synthetic/synth_presolve_rowpair_live_tall" 30 "_miplp"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum -1.714285714286)
    _beers_test(beers_synth_presolve_rowpair_live_inf
              "synthetic/synth_presolve_rowpair_live_inf" 30
              "_miplp_tightening_off"
              --relaxation mip-lp --threads 1 --require-optimal
              --solver-arg=-o
              --solver-arg=bilevel_presolve_compl_tightening=off
              --reference-optimum -8.8)
    set_tests_properties(
      beers_synth_presolve_rowpair_live_opt_miplp
      beers_synth_presolve_rowpair_live_tall_miplp
      beers_synth_presolve_rowpair_live_inf_miplp_tightening_off
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")

    # Simple probing on an equation substitutes every non-binary column with
    # the implied bounds that make the row's activity bounds meet its
    # right-hand side.  A fixed column in the row is removed first, and that
    # resets the implied bounds derived from the rows it appears in; a later
    # column then got its weaker box bound (an infinite one on _nan, where the
    # coefficients became NaN) and the substitution cut off the optimum:
    # Presolve reported Infeasible on all three.  The fixed column comes from a
    # complementarity deduction on _tight (right with the tightening off).  The
    # optima are brute-force values under mip-lp (_nan -9, _box 30,
    # _tight -24.2); _nan and _box also fail under the literature preset.
    _beers_test(beers_synth_simple_probing_nan
              "synthetic/synth_simple_probing_nan" 30 "_miplp"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum -9)
    _beers_test(beers_synth_simple_probing_nan
              "synthetic/synth_simple_probing_nan" 30 "_miplp_literature"
              --relaxation mip-lp --threads 1 --require-optimal
              --solver-arg=--preset --solver-arg=literature
              --reference-optimum -9)
    _beers_test(beers_synth_simple_probing_box
              "synthetic/synth_simple_probing_box" 30 "_miplp"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum 30)
    _beers_test(beers_synth_simple_probing_box
              "synthetic/synth_simple_probing_box" 30 "_miplp_literature"
              --relaxation mip-lp --threads 1 --require-optimal
              --solver-arg=--preset --solver-arg=literature
              --reference-optimum 30)
    _beers_test(beers_synth_simple_probing_tight
              "synthetic/synth_simple_probing_tight" 30 "_miplp"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum -24.2)
    set_tests_properties(
      beers_synth_simple_probing_nan_miplp
      beers_synth_simple_probing_nan_miplp_literature
      beers_synth_simple_probing_box_miplp
      beers_synth_simple_probing_box_miplp_literature
      beers_synth_simple_probing_tight_miplp
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")

    # The serial root probe pass adds an improving LP candidate through
    # addIncumbent at once.  Its improved-incumbent branch must not start a
    # second probe pass while the first one is inside a re-solve of the same
    # probe LP: the nested pass checkpoints that LP, and the outer re-solve
    # then reads a released solution vector (a segmentation fault on this
    # instance, at the default setting and with the tightening off).  The
    # optimum -32 is the brute-force value under mip-lp.
    _beers_test(beers_synth_root_probe_nested
              "synthetic/synth_root_probe_nested" 30 "_miplp"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum -32)
    _beers_test(beers_synth_root_probe_nested
              "synthetic/synth_root_probe_nested" 30 "_miplp_tightening_off"
              --relaxation mip-lp --threads 1 --require-optimal
              --solver-arg=-o
              --solver-arg=bilevel_presolve_compl_tightening=off
              --reference-optimum -32)
    set_tests_properties(
      beers_synth_root_probe_nested_miplp
      beers_synth_root_probe_nested_miplp_tightening_off
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")

    # Integral scaling with rounded sides changes the slack function of a row:
    # once presolve has removed the follower columns of a complementarity row,
    # -2 x0 + 6 x1 <= -1 (_round) and 6 x1 <= 1 (_scale) are all-integer, and
    # the tightened rows -x0 + 3 x1 <= -1 and x1 <= 0 are tight at the leader
    # point where the original rows have slack 1.  The pair then took the row
    # as active, freed its dual, and the solution violated the original pair:
    # Solve error.  The optima are brute-force values under mip-lp (_round -4,
    # _scale 2), the same under the literature preset.
    foreach(_case round scale)
      if(_case STREQUAL "round")
        set(_opt -4)
      else()
        set(_opt 2)
      endif()
      _beers_test(beers_synth_compl_row_int_${_case}
                "synthetic/synth_compl_row_int_${_case}" 30 "_miplp"
                --relaxation mip-lp --threads 1 --require-optimal
                --reference-optimum ${_opt})
      _beers_test(beers_synth_compl_row_int_${_case}
                "synthetic/synth_compl_row_int_${_case}" 30 "_miplp_literature"
                --relaxation mip-lp --threads 1 --require-optimal
                --solver-arg=--preset --solver-arg=literature
                --reference-optimum ${_opt})
      set_tests_properties(
        beers_synth_compl_row_int_${_case}_miplp
        beers_synth_compl_row_int_${_case}_miplp_literature
        PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")
    endforeach()

    # Strong-duality root rows appended to a nearly empty presolved model.
    # Presolve leaves one row with two nonzeros, and the corner rows carry more
    # nonzeros than that, so Highs::addRow stores the matrix row-wise; the
    # domain propagation read its row starts as column starts.  With fewer rows
    # than columns (lb01997, lb02104, mix10714) the transpose read past its
    # arrays: a segmentation fault.  With more rows (ub02086, ub03936) it built
    # a different matrix whose first row, -0.5 x2 = -0.5 on ub02086, forced a
    # column above its upper bound: a wrong Infeasible.  The instances come
    # from the random check (beers/tools/random_bilevel_check.py); the optima
    # are its brute-force values with integer leaders, which equal the lp-lp
    # optima here (presolve off and the literature preset give the same).
    foreach(_case lb01997:69 lb02104:13.4 mix10714:47 ub02086:-61 ub03936:-16)
      string(REPLACE ":" ";" _parts "${_case}")
      list(GET _parts 0 _name)
      list(GET _parts 1 _opt)
      _beers_test(beers_synth_sd_rowwise_${_name}
                "synthetic/synth_sd_rowwise_${_name}" 30 "_lplp"
                --threads 1 --require-optimal
                --reference-optimum ${_opt})
    endforeach()

    # Folded multipliers in the strong-duality root block.  Presolve removes a
    # follower dual whose stationarity row it deletes as a forcing row, and
    # fixes it at a committed upper bound that carries the bound's outward
    # margin, so the fixed value misses the exact multiplier by about 1e-9.
    # Folded into the linear strong-duality row, the miss leaves coefficients
    # and a side of that size, and domain propagation divides by them: on _opt
    # the run ended Optimal at -27.2, on _inf and _lit (under --preset
    # literature) it ended Infeasible.  The optima are the brute-force values
    # (leader enumeration, follower LP, optimistic leader LP); the lp-lp optima
    # equal them on these instances.  Presolve commits dual bounds without a
    # margin (beers/docs/ll_presolve_spec.md, component C3).
    foreach(_relax miplp lplp)
      if(_relax STREQUAL "miplp")
        set(_relax_args --relaxation mip-lp)
      else()
        set(_relax_args)
      endif()
      _beers_test(beers_synth_sd_fold_tolerance_inf
                "synthetic/synth_sd_fold_tolerance_inf" 30 "_${_relax}"
                ${_relax_args} --threads 1 --require-optimal
                --reference-optimum 7.6)
      _beers_test(beers_synth_sd_fold_tolerance_lit
                "synthetic/synth_sd_fold_tolerance_lit" 30
                "_${_relax}_preset_literature"
                ${_relax_args} --threads 1 --require-optimal
                --solver-arg=--preset --solver-arg=literature
                --reference-optimum -54.5)
    endforeach()
    _beers_test(beers_synth_sd_fold_tolerance_opt
              "synthetic/synth_sd_fold_tolerance_opt" 30 "_miplp"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum -38.7)
    set_tests_properties(
      beers_synth_sd_fold_tolerance_inf_miplp
      beers_synth_sd_fold_tolerance_lit_miplp_preset_literature
      beers_synth_sd_fold_tolerance_opt_miplp
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")

    # The same margined dual bound reached through a singleton row: the row's
    # implied lower bound meets the margined upper bound within tolerance, and
    # the column is removed at that value.  The folded strong-duality row then
    # carries a 1e-9 side, and the optimum drifts to 42.999999994 (_a,
    # reference 43) and -2.00000000333 (_b, reference -2).  The reference
    # tolerance cannot see that drift, so the printed primal bound is required
    # to be the exact value.
    _beers_test(beers_synth_sd_margin_singleton_a
              "synthetic/synth_sd_margin_singleton_a" 30 "_miplp"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum 43
              --require "^  Primal bound +43$")
    _beers_test(beers_synth_sd_margin_singleton_b
              "synthetic/synth_sd_margin_singleton_b" 30
              "_miplp_preset_literature"
              --relaxation mip-lp --threads 1 --require-optimal
              --solver-arg=--preset --solver-arg=literature
              --reference-optimum -2
              --require "^  Primal bound +-2$")
    set_tests_properties(
      beers_synth_sd_margin_singleton_a_miplp
      beers_synth_sd_margin_singleton_b_miplp_preset_literature
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")

    # The same margined dual bound moved by a doubleton equation (issue #397):
    # the free dual of f0 gets the margined upper bound 1e-9, a doubleton
    # equation substitutes it out and gives that bound to the stay column, and
    # the stay column is fixed there.  The folded strong-duality row reads
    # 2e-9 x0 - 4e-9 x2 - 5e-9 x3 >= 7e-9; the built-in simplex scales it to
    # order 1 and declares the root LP Infeasible, and the run returns the
    # heuristic incumbent: Optimal -35 (lp-lp, optimum -37.571 with presolve
    # off) and -14.5 (mip-lp, brute-force optimum -37).
    foreach(_relax miplp lplp)
      if(_relax STREQUAL "miplp")
        set(_relax_args --relaxation mip-lp)
        set(_ref -37)
      else()
        set(_relax_args)
        set(_ref -37.571428571429)
      endif()
      _beers_test(beers_synth_sd_margin_doubleton
                "synthetic/synth_sd_margin_doubleton" 30
                "_${_relax}_preset_literature"
                ${_relax_args} --threads 1 --require-optimal
                --solver-arg=--preset --solver-arg=literature
                --reference-optimum ${_ref})
    endforeach()
    set_tests_properties(
      beers_synth_sd_margin_doubleton_miplp_preset_literature
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")

    # Cut and conflict propagation after a restart.  Under mip-lp the
    # strong-duality root block skips at the first root of
    # exp-1-500-5-5_0_100 and appends its corner rows only after the first pair
    # restart, when presolve has already returned the restart's cuts to the
    # pool.  The rebuilt global domain registers the pools again, and its
    # propagators must start from the cuts already in the pool.  Without them,
    # they read activities past the end of their arrays at the second restart
    # (a crash with seed 0) or propagate wrong activities (a false Infeasible
    # with seed 2).  No mip-lp optimum is known, so the run is time-limited and
    # must neither crash nor claim Infeasible.  The block line after restart #1
    # must report a positive count of appended corner rows, so the run reaches
    # the case the propagators must handle.
    foreach(_seed 0 2)
      _beers_test(beers_exp-1-500-5-5_0_100
                "benchmark-mixed-integer/exp-1-500-5-5_0_100" 10
                "_miplp_restart_pools_s${_seed}"
                --relaxation mip-lp --threads 1
                ${BEERS_MIPLP_TREE_HEUR_OFF_SA}
                --solver-arg=--seed --solver-arg=${_seed}
                --require "(?s)^.pair-restart. #1 .*. [1-9][0-9]* corner rows? appended "
                --require "^.pair-restart. #2 "
                --forbid "^ *Status +Infeasible")
      set_tests_properties(
        beers_exp-1-500-5-5_0_100_miplp_restart_pools_s${_seed}
        PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")
    endforeach()

    # A start solution through read_solution_file (Highs::
    # completeSolutionFromDiscreteAssignment): the solver's own optimal point,
    # read back, is a feasible MIP start under -r lp-lp and -r mip-lp; a point
    # outside its bounds is not completed (the rest would be a model with
    # pairs, not an LP) and is reported as not used.
    add_test(NAME beers_start_solution_file
      COMMAND ${Python3_EXECUTABLE}
        "${CMAKE_CURRENT_SOURCE_DIR}/check_start_solution_file.py"
        "$<TARGET_FILE:beers>"
        "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
        "${CMAKE_CURRENT_BINARY_DIR}/start_solution_file")

    # Small random bilevel instances against an exact brute force
    # (beers/docs/random_bilevel_check.md): the suite panel, one test per arm.
    # A wrong answer or a crash fails the test; undecided runs and drift are
    # printed.  The instances are generated from fixed seeds at test time and
    # kept in the build directory for a failing case.
    foreach(_arm mip-lp mip-lp-literature lp-lp lp-lp-literature)
      string(REPLACE "-" "_" _arm_name "${_arm}")
      add_test(NAME beers_random_bilevel_${_arm_name}
        COMMAND ${Python3_EXECUTABLE}
          "${PROJECT_SOURCE_DIR}/beers/tools/random_bilevel_check.py" run
          --beers "$<TARGET_FILE:beers>" --panel suite --arms ${_arm}
          --time-limit 30
          --keep "${CMAKE_CURRENT_BINARY_DIR}/random_bilevel_${_arm_name}")
    endforeach()

    # The relaxation gate (KktReformulation::mip_lp_allowed): -r mip-lp
    # without BEERS_ALLOW_MIP_LP is a usage error before the instance load;
    # with it the run solves (the matched control); an unknown -r value is
    # an error; an explicit -r lp-lp (the evaluation harness passes it)
    # still runs.
    add_test(NAME beers_relaxation_gate
      COMMAND ${Python3_EXECUTABLE}
        "${CMAKE_CURRENT_SOURCE_DIR}/check_relaxation_gate.py"
        "$<TARGET_FILE:beers>"
        "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100")
  endif()
  # The same gate at the C++ entry point: the KktReformulation constructor.
  add_executable(beers-test-relaxation-gate TestRelaxationGate.cpp)
  target_link_libraries(beers-test-relaxation-gate PRIVATE beers::beers)
  target_compile_features(beers-test-relaxation-gate PRIVATE cxx_std_17)
  add_test(NAME beers_unit_relaxation_gate
    COMMAND beers-test-relaxation-gate
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100")

  if(TARGET beers)
    # --memory-limit: a (near-)zero cap on the open-node storage estimate stops
    # the solve at the first node with the dedicated status, reporting bounds
    # instead of being killed.  The live available-memory check is not exercised
    # here: it only fires for a process holding >= 1 GB.
    # Exit code 7: memory limit reached.
    _beers_test(beers_memory_limit_stop "benchmark-mixed-integer/bmilplib_410_8" 30 ""
              --solver-arg=--memory-limit --solver-arg=1e-9
              --expect-exit 7
              --require "Status +Memory limit reached")

    # The automatic branching-point rule (branching_policies.md, section 7)
    # needs boxed pair duals and an incumbent at the first tree branching
    # before it may choose the face point, and decides both before the face
    # LP (canonical point -1).  OR10x500-0.50_6.dat-0 has boxed duals and at
    # least two coupled follower rows; under -r mip-lp it has no incumbent at
    # its first pair branching (reached after a few hundred nodes of integer
    # branching), so the incumbent condition alone keeps the rule off.  Under
    # -r lp-lp it has an incumbent and the rule turns on (140 violated pairs at
    # the canonical point, at least 30 needed).  general20-20-10-20-20-4
    # (generalized interdiction) has an incumbent, no free column and 19
    # coupled follower rows, but 20 pair duals without a finite bound: the bounded-dual condition alone keeps the
    # rule off.  The no-incumbent and unbounded-duals runs stop on a node
    # limit (exit code 8); the incumbent run ends by its proof of optimality
    # (exit code 0), which at one thread takes a fixed number of nodes (427).
    # The time limit of 300 s only guards against a hang.  The mip-lp case runs with the exact strong-duality rows off and the bilevel
    # heuristics of issue #104 off: OR10x500 has a declared-binary leader, so
    # the exact rows would be built, and both they (through the sub-MIP
    # heuristic they admit, which finds a point at the root) and the bilevel
    # heuristics give an incumbent before the first pair branching, which
    # removes the no-incumbent premise.
    # Exit code 8 where the node limit ends the run.
    _beers_test(beers_branching_point_auto_no_incumbent
              "benchmark-interdiction/OR10x500-0.50_6.dat-0" 300 ""
              --relaxation mip-lp --threads 1 --solver-arg=-V
              --solver-arg=-o --solver-arg=mip_max_nodes=500
              --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
              ${BEERS_MIPLP_TREE_HEUR_OFF_SA}
              --expect-exit 8
              --require "Face-canonical branching [(]auto[)]: off [(].*free columns 0, coupled follower rows [1-9][0-9]*, unbounded pair duals 0, incumbent no, violated pairs at first branching [0-9]+, at its canonical point -1[)]"
              --forbid  "Face-canonical branching [(]auto[)]: on")
    set_tests_properties(beers_branching_point_auto_no_incumbent PROPERTIES
      ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")
    _beers_test(beers_branching_point_auto_incumbent
              "benchmark-interdiction/OR10x500-0.50_6.dat-0" 300 ""
              --threads 1 --solver-arg=-V
              --expect-exit 0
              --require "Face-canonical branching [(]auto[)]: on [(].*unbounded pair duals 0, incumbent yes, violated pairs at first branching [0-9]+, at its canonical point [0-9]+[)]")
    _beers_test(beers_branching_point_auto_unbounded_duals
              "benchmark-interdiction/general20-20-10-20-20-4" 300 ""
              --threads 1 --solver-arg=-V
              --solver-arg=-o --solver-arg=mip_max_nodes=50
              --expect-exit 8
              --require "Face-canonical branching [(]auto[)]: off [(].*free columns 0, coupled follower rows [1-9][0-9]*, unbounded pair duals [1-9][0-9]*, incumbent yes, violated pairs at first branching [0-9]+, at its canonical point -1[)]"
              --forbid  "Face-canonical branching [(]auto[)]: on")

    # The node queue's self-check on a 1,400-node tree: every queued stack
    # against the domain's reduction, every pop against the stack queued, and
    # the per-column index against the open nodes' stacks (it aborts with an
    # "BEERS_NODE_STACK_CHECK:" message on a mismatch).
    _beers_test(beers_node_queue_self_check
              "benchmark-interdiction/OR10x100-0.50_10.dat-50" 60 ""
              --threads 1
              --expect-exit 0
              --require "Status +Optimal"
              --forbid  "BEERS_NODE_STACK_CHECK:")
    set_tests_properties(beers_node_queue_self_check PROPERTIES
      ENVIRONMENT "BEERS_NODE_STACK_CHECK=1")
    # The same check on the asynchronous tree's public queues, which take the
    # live queues' nodes with their path tree (HighsNodeQueue::absorb): a
    # -j 2 tree with a frontier of about 2,000 nodes at the node limit.
    _beers_test(beers_node_queue_self_check_async
              "benchmark-interdiction/OR10x500-0.50_6.dat-0" 120 ""
              --relaxation mip-lp --threads 2
              --solver-arg=-o --solver-arg=mip_max_nodes=5000
              --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
              --expect-exit 8
              --require "Status +Solution limit reached"
              --forbid  "BEERS_NODE_STACK_CHECK:")
    set_tests_properties(beers_node_queue_self_check_async PROPERTIES
      ENVIRONMENT "BEERS_NODE_STACK_CHECK=1;BEERS_ALLOW_MIP_LP=1")
  endif()

  # The feature controls (beers/util/feature_controls.h): option records
  # bound to their own object's fields, the retired-environment errors, the
  # documentation table checked against the registry, and the command line
  # (sources in the banner, preset order, options files, usage errors).
  add_executable(beers-test-feature-controls TestFeatureControls.cpp)
  target_link_libraries(beers-test-feature-controls PRIVATE beers::beers)
  target_compile_features(beers-test-feature-controls PRIVATE cxx_std_17)
  add_test(NAME beers_unit_feature_controls_options
           COMMAND beers-test-feature-controls options)
  add_test(NAME beers_unit_feature_controls_retired
           COMMAND beers-test-feature-controls retired)
  add_test(NAME beers_unit_feature_controls_highs
           COMMAND beers-test-feature-controls highs)
  add_test(NAME beers_unit_feature_controls_docs
           COMMAND beers-test-feature-controls docs
                   "${PROJECT_SOURCE_DIR}/beers/docs/solver_options.md")
  if(TARGET beers)
    add_test(NAME beers_feature_controls_cli
             COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_feature_controls.py"
                     "$<TARGET_FILE:beers>"
                     "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-20-20-20-2"
                     "${CMAKE_CURRENT_BINARY_DIR}/feature_controls")
    # its solves run at up to two threads
    set_tests_properties(beers_feature_controls_cli PROPERTIES PROCESSORS 2)
  endif()

  # Outside third_party/highs/highs/simplex/ the Highs object reaches its simplex only
  # through the simplex interface (beers/docs/simplex_interface.md).
  add_test(
    NAME beers_simplex_interface_access
    COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/check_simplex_access.py"
            --root "${PROJECT_SOURCE_DIR}" --self-test
  )

  # The split between the vendored HiGHS block (third_party/highs) and the
  # Beers tree: the manifest covers the tree, no vendored file includes a
  # beers/ header outside the documented exceptions, and every vendored file
  # matches its patch record against HiGHS v1.15.1.  The v1.15.1 files come
  # from the pristine tree the LP reference build fetches, else from the git
  # tag; with neither the test is reported as skipped, never as passed.
  set(_beers_split_upstream "")
  if(beers_pristine_highs_SOURCE_DIR)
    set(_beers_split_upstream --upstream "${beers_pristine_highs_SOURCE_DIR}")
  endif()
  add_test(
    NAME beers_vendored_split
    COMMAND ${Python3_EXECUTABLE}
            "${PROJECT_SOURCE_DIR}/beers/tools/standalone_split.py" check
            --require-base --root "${PROJECT_SOURCE_DIR}"
            ${_beers_split_upstream}
  )
  set_tests_properties(beers_vendored_split PROPERTIES SKIP_RETURN_CODE 77)

  # The rename map (beers/tools/rename-map.tsv) is applied: no tracked file
  # outside third_party/highs/ carries a name the map replaces.  Outside a
  # git work tree the test is reported as skipped.
  add_test(
    NAME beers_split_names
    COMMAND ${Python3_EXECUTABLE}
            "${PROJECT_SOURCE_DIR}/beers/tools/standalone_split.py" names
            --check --root "${PROJECT_SOURCE_DIR}"
  )
  set_tests_properties(beers_split_names PROPERTIES SKIP_RETURN_CODE 77)

  # Preset feature controls match the documented table; the literature
  # branching-point HiGHS option is checked separately by the same script.
  add_test(
    NAME beers_presets_documented
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_presets.py"
            --presets     "${PROJECT_SOURCE_DIR}/beers/app/presets.cpp"
            --options-doc "${PROJECT_SOURCE_DIR}/beers/docs/solver_options.md"
  )

  # Version tooling against final, -rc and malformed beers-v* tags, in
  # throwaway git repositories under a temporary directory (no remote, so
  # neither the repository's own tags nor the network are touched).
  find_package(Git QUIET)
  if(GIT_FOUND)
    add_test(
      NAME beers_version_tags
      COMMAND sh "${CMAKE_CURRENT_SOURCE_DIR}/check_version_tags.sh"
              "${CMAKE_COMMAND}"
              "${PROJECT_SOURCE_DIR}/beers/cmake/beers-version.cmake"
              "${PROJECT_SOURCE_DIR}/beers/tools/check-version-tag.sh"
    )
  endif()

  # ---------------------------------------------------------------------------
  # .aux parser: malformed input must be REFUSED, not silently reinterpreted.
  #
  # Both stems are byte-identical to synthetic/synth_deadrow except for one
  # mangled token.  Before 2026-09-09 std::stoll / std::stod stopped at the
  # first unusable character and reported success, so "1abc" parsed to 1 and
  # "1.0xyz" to 1.0 -- and BOTH files below solved to completion, reporting an
  # optimum for a problem the file does not describe.  The coefficient case is
  # the dangerous one: nothing downstream cross-checks it (the counts at least
  # get compared against the actual name counts).
  #
  # The test asserts the diagnostic itself and exit code 1 (the run produced
  # no result), not merely a non-zero exit (check_command.py).
  set(BEERS_CHECK_COMMAND "${CMAKE_CURRENT_SOURCE_DIR}/check_command.py")
  macro(add_beers_aux_reject NAME PATTERN)
    add_test(
      NAME beers_aux_reject_${NAME}
      COMMAND ${Python3_EXECUTABLE} "${BEERS_CHECK_COMMAND}"
              --expect-exit 1 --require "${PATTERN}" --
              $<TARGET_FILE:beers>
              -i "${BEERS_INSTANCE_ROOT}/malformed/${NAME}" -t 5
    )
  endmacro()
  if(TARGET beers)
    add_beers_aux_reject(aux_bad_count
                       "AUX_FILE_PARSER: Trailing characters after the @NUMVARS")
    add_beers_aux_reject(aux_bad_coeff
                       "AUX_FILE_PARSER: Trailing characters in objective coefficient")
    # A quadratic objective (synth_deadrow with a QUADOBJ, QMATRIX or
    # QSECTION section) is refused with one message: Beers solves linear
    # bilevel problems.
    foreach(_quadratic quadratic_objective quadratic_qmatrix quadratic_qsection)
      add_beers_aux_reject(${_quadratic}
                         "the instance has a quadratic objective, and Beers solves linear bilevel problems only")
    endforeach()

    # ---------------------------------------------------------------------------
    # Lower-level presolve (beers/core/ll_presolve.h, spec in
    # beers/docs/ll_presolve_spec.md).  Hand-built synthetic instances
    # with exactly known optimistic optima (listed in reference_optima.txt), so
    # a presolve reduction that changes the optimum fails hard.  Each instance
    # runs twice: with the gates at their defaults (LL presolve ON) and with
    # bilevel_presolve_lower_level=off — both must return the same known optimum.
    #
    #  * synth_dualfix: LL min 3*Y1 + Y2 s.t. -X - Y1 + 2*Y2 <= 0, Y in [0,5]^2,
    #    X in [0,4]; UL min X - 3*Y2.  Duality fixing pins Y2 := 0 (aux d=+1 > 0,
    #    <=-coeff +2 >= 0); every follower optimum is Y = (0,0), so the
    #    optimistic optimum is min X = 0.0.
    #  * synth_deadrow: LL min Y s.t. X - Y <= 0 (RF1), Y <= 100 (RF2), X in
    #    [0,2], Y in [0,3].  RF2's activity ceiling is 3 < 100, so it is a dead
    #    row (lambda_RF2 := 0, pair dropped); the follower response is Y = X and
    #    UL min X + Y = 2X gives optimum 0.0.
    #  * synth_elastic (elastic row whose lambda pins positive):
    #      UL  min -X + Y + 2*S,  X in [0,1] (leader)
    #      LL  min 0*Y + 10*S  s.t.  RF1: -X + 5*Y - S <= 2,  Y in [1,10], S >= 0.
    #    Derivation of the optimum: FBBT over RF1 gives S >= 5*lb(Y) - ub(X) - 2
    #    = 2 > 0, so S's lower bound is never active (release: mu_lb_S := 0).
    #    The stationarity row for S (max convention, dl_S = -10) is
    #    lambda_RF1 + mu_lb_S = 10, so lambda_RF1 pins to 10 > 0: RF1 binds at
    #    every KKT point and flips to '='.  Follower response for any x: minimize
    #    10*S with S >= 5*Y - x - 2 and Y >= 1 forces the unique optimum Y = 1,
    #    S = 3 - x.  UL objective = -x + 1 + 2*(3-x) = 7 - 3x, minimized at
    #    x = 1: optimum 4.0.
    #  * synth_emptyd (C1.e, LL rows with NO follower variable):
    #      UL  min X2 - 2*Y,  X1, X2 in [0,2] (leader), Y in [0,1] (follower)
    #      LL  max Y  s.t.  RE1: X1 <= 1,  RE2: X1 + X2 = 1,  RF3: Y - X1 <= 0.
    #    RE1 and RE2 carry no follower column, so both lambdas are provably
    #    removable -- and the two cover BOTH shapes: RE1 is an inequality (dual
    #    [0, inf), a complementarity pair to drop) and RE2 an equality (dual
    #    FREE, no pair, so only the [0, 0] pin is left to make).  The follower
    #    response is Y = min(1, X1) = X1, and the UL objective is
    #    (1 - X1) - 2*X1 = 1 - 3*X1 over X1 in [0,1]: optimum -2.0 at
    #    X1 = Y = 1, X2 = 0.  The _llpoff arm is what proves the pins change no
    #    optimum.  Side effect this instance also exercises: with the pins the
    #    two empty-D rows' links have a stored lambda box of [0, 0] and are
    #    folded away when the SD template is installed, so it carries only
    #    RF3's link; under _llpoff all 3 links are installed and the root
    #    decides coverage on them.
    # ---------------------------------------------------------------------------
    add_beers_test(beers_synth_dualfix "synthetic/synth_dualfix" 30)
    # Pins the MPS objective CONSTANT: identical to synth_dualfix but with an
    # objective-row RHS entry, so its optimum is 7.0 rather than 0.0.  A loader
    # that ignores HighsLp::offset_ returns 0.0 here.
    add_beers_test(beers_synth_objconst "synthetic/synth_objconst" 30)
    # synth_uh_response (TestUserHeuristics' follower_response regressions):
    # UL min Y - Z + 2W - 100, X, Z in [0,1]; LL max Y + W s.t. RF1: Y <= X,
    # RF3: Y + X/2 <= 1.5, RF2: W <= Z, RF4: W + Z/2 <= 1.5, Y, W >= 0.  On
    # [0,1] X <= 1.5 - X/2, so the follower answers Y = X, W = Z, and the
    # leader objective is X + Z - 100: optimum X = Z = 0, -100.
    add_beers_test(beers_synth_uh_response "synthetic/synth_uh_response" 30)
    add_beers_test(beers_synth_deadrow "synthetic/synth_deadrow" 30)
    add_beers_test(beers_synth_elastic "synthetic/synth_elastic" 30)
    add_beers_test(beers_synth_emptyd "synthetic/synth_emptyd" 30)
    set(_beers_llpoff --solver-arg=-o --solver-arg=bilevel_presolve_lower_level=off)
    _beers_test(beers_synth_dualfix "synthetic/synth_dualfix" 30 "_llpoff" ${_beers_llpoff})
    _beers_test(beers_synth_deadrow "synthetic/synth_deadrow" 30 "_llpoff" ${_beers_llpoff})
    _beers_test(beers_synth_elastic "synthetic/synth_elastic" 30 "_llpoff" ${_beers_llpoff})
    _beers_test(beers_synth_emptyd "synthetic/synth_emptyd" 30 "_llpoff" ${_beers_llpoff})
    # End-to-end optima for three LL-presolve corners (C1.b ub release and
    # C1.c elastic flip, pinned by the unit binary above, and the duality fix
    # of synth_glstand).
    # Derivations in reference_optima.txt; each also runs an _llpoff arm so the
    # reduction is proven to change no optimum.
    add_beers_test(beers_synth_release "synthetic/synth_release" 30)
    add_beers_test(beers_synth_c1c     "synthetic/synth_c1c"     30)
    add_beers_test(beers_synth_glstand "synthetic/synth_glstand" 30)
    _beers_test(beers_synth_release "synthetic/synth_release" 30 "_llpoff" ${_beers_llpoff})
    _beers_test(beers_synth_c1c     "synthetic/synth_c1c"     30 "_llpoff" ${_beers_llpoff})
    _beers_test(beers_synth_glstand "synthetic/synth_glstand" 30 "_llpoff" ${_beers_llpoff})
    set_tests_properties(
      beers_synth_dualfix_llpoff
      beers_synth_deadrow_llpoff
      beers_synth_elastic_llpoff
      beers_synth_emptyd_llpoff
      beers_synth_release_llpoff
      beers_synth_c1c_llpoff
      beers_synth_glstand_llpoff
      PROPERTIES ENVIRONMENT
        "BEERS_COMPL_FBBT_ROUNDS=0")

    # Optimistic ties (synth_optimistic, derivation in reference_optima.txt):
    # seven independent blocks, five with a follower TIE the optimistic leader
    # must resolve to the "upper" end, each beside a presolve rule that could
    # narrow the follower's optimal set if it were wrong -- C1.d alone, the
    # closed-form lambda bound alone, both on one row (the absorption case),
    # duality fixing next to an f_j = 0 variable (the optimism catch), a dead
    # row, an empty-D row.  Optimistic optimum -16.5, pessimistic -2.5; a rule
    # that keeps an arbitrary follower optimum lands in between.  Mutation
    # check: dropping the f_j = 0 catch from duality_fixing makes the solver
    # report the pessimistic -2.5 as Optimal.  The --require lines prove the
    # rules fired; the other arms run the same instance through the
    # literature preset, with the front-end C1.b/C1.c off (so HPresolve's
    # pair rules alone must keep the optimistic optimum), and everything off.
    _beers_test(beers_synth_optimistic "synthetic/synth_optimistic" 30 ""
              --require "Duality fixings +1 "
              --require "Dead rows +1$"
              --require "Empty-D rows +1$"
              --require "Dominated bnds +2 ")
    _beers_test(beers_synth_optimistic "synthetic/synth_optimistic" 30 "_preset_literature"
              --solver-arg=--preset --solver-arg=literature)
    _beers_test(beers_synth_optimistic "synthetic/synth_optimistic" 30 "_llbcoff"
              --solver-arg=-o --solver-arg=bilevel_ll_dead_rows=off
              --solver-arg=-o --solver-arg=bilevel_ll_elastic_chain=off)
    _beers_test(beers_synth_optimistic "synthetic/synth_optimistic" 30 "_alloff"
              --solver-arg=-p --solver-arg=off
              --solver-arg=-o --solver-arg=bilevel_presolve_lower_level=off
              --solver-arg=-o --solver-arg=bilevel_presolve_upper_level=off
              --solver-arg=-o --solver-arg=bilevel_derived_dual_bounds=off)

    # bilevel_presolve_compl_dual_fixing (HPresolve dualFixing for columns outside every pair):
    # synth_ulfix's leader columns XP, XQ sit in two leader rows each and in no
    # follower row, so only the lock-based dual fixing can remove them (a
    # single-row column would go through the singleton path instead).  The
    # [compl-dualfix] counter proves it fired; the optimum is from
    # reference_optima.txt.
    _beers_test(beers_synth_ulfix "synthetic/synth_ulfix" 30 "_dualfix"
              --require "non-member columns fixed by locks: 2$")
    set_tests_properties(beers_synth_ulfix_dualfix PROPERTIES ENVIRONMENT
      "BEERS_PRESOLVE_TIMING=1")
    # The exemption's finite-bound guard: XF is decoupled and lock-free UPWARD
    # but has no upper bound, so it must NOT be fixed (fixing it at +inf made
    # neos-2746589-doon_0_100 "Primal infeasible or unbounded").  Only XP is.
    # Mutation check: without the guard this instance reports exactly that.
    _beers_test(beers_synth_dualfix_inf "synthetic/synth_dualfix_inf" 30 ""
              --require "non-member columns fixed by locks: 1$")
    set_tests_properties(beers_synth_dualfix_inf PROPERTIES ENVIRONMENT
      "BEERS_PRESOLVE_TIMING=1")

    # SD link-gate C1/C2 coverage: the one link is covered ONLY by the compl-
    # substituted family C1 (open C_p x box, closed D_p y box, finite lambda
    # corner), so the classic-only gate discards the whole -R block while the
    # default gate keeps it.  The gate is the ROOT one (SdRootAggregate;
    # the build-time gate is deleted).  The default arm exercises it AND the
    # builder's C1 emission; the _classicgate arm (BEERS_SD_GATE_MIX=0) exercises
    # the root's "skipped: link N has no overestimator" path.  BOTH must return
    # 2.0 -- i.e. the C1 acceptance changes no optimum.  (Derivation:
    # reference_optima.txt.)
    add_beers_test(beers_synth_gatemix "synthetic/synth_gatemix" 30)
    _beers_test(beers_synth_gatemix "synthetic/synth_gatemix" 30 "_classicgate")
    set_tests_properties(
      beers_synth_gatemix_classicgate
      PROPERTIES ENVIRONMENT "BEERS_SD_GATE_MIX=0")

    # Gate budget row of the gated-network detector (issue #181; derivations
    # in reference_optima.txt).  All four switch the strategy-value cuts on
    # (bilevel_strategy_value_cuts is off by default).  _clean is the positive
    # control: a budget row of gates only, detected, and the strategy-value
    # cuts must fire.  _attract, _forced and _lb each put an idle column into
    # the budget row that takes budget from the gates at a follower optimum
    # (positive follower weight, forced up by a leader-coupled follower row,
    # lower bound 1).  The detector must refuse those rows; before the fix each
    # run returned a wrong Optimal (1, 1, 3 against 0, 0, 1), and the --forbid
    # keeps a refused structure from passing through the cuts again.
    _beers_test(beers_synth_gatebud_clean "synthetic/synth_gatebud_clean" 30 ""
              --require-optimal --solver-arg=-V
              --solver-arg=-o --solver-arg=bilevel_strategy_value_cuts=on
              --require "[[]strat-cuts[]] root bound .* with [1-9][0-9]* cuts")
    foreach(_gb attract forced lb)
      _beers_test(beers_synth_gatebud_${_gb} "synthetic/synth_gatebud_${_gb}" 30 ""
                --require-optimal --solver-arg=-V
                --solver-arg=-o --solver-arg=bilevel_strategy_value_cuts=on
                --forbid "[[]strat-cuts[]] consensus structure")
    endforeach()

    # Auxiliary solves at -j >= 2 (beers/lp_iface/AuxiliarySolve.h).  Every case
    # above runs at -j 1, where a private Highs with threads=1 matches the
    # scheduler; at -j >= 2 run() refuses it, and the SD probe (so the EF row)
    # and every lambda-cleanup LP ran dead -- no objective changes, only the
    # work, which is why a reference-optimum check never saw it.  At -j 2 this
    # instance must still derive the EF row and run lambda-cleanup without a
    # single errored solve.  The --require patterns keep the check from
    # passing vacuously if either feature stops running here for any reason.
    # (OR10x100-0.50_10.dat-50 derives an EF row; an instance with a single
    # overestimator type per link solves no EF.)
    _beers_test(beers_OR10x100-0.50_10.dat-50
              "benchmark-interdiction/OR10x100-0.50_10.dat-50" 30 "_j2"
              --threads 2
              --require "SD root block +.*EF: aggregated row derived"
              --require "[[]lambda-cleanup[]] calls=[1-9]"
              --forbid  "SD root block +.*first LP solve failed"
              --forbid  "error=[1-9]")
    set_tests_properties(
      beers_OR10x100-0.50_10.dat-50_j2
      PROPERTIES ENVIRONMENT "BEERS_LAMBDA_CLEANUP_STATS=1;BEERS_DETERMINISTIC=0")
    # The node-LP engine end to end on the parallel tree (-j 3, wall mode):
    # tree workers each solve their node LPs on their own engine.  The run
    # must reach the reference optimum and at least one backend must report
    # engine answers (BEERS_LP_NODE_SPARSE ... status=opt:k with k > 0).
    _beers_test(beers_general20-20-20-20-20-2
              "benchmark-interdiction/general20-20-20-20-20-2" 60 "_j3_engine"
              --threads 3
              --require "^BEERS_LP_NODE_SPARSE loads=.* status=opt:[1-9]"
              --forbid  "error=[1-9]")
    set_tests_properties(
      beers_general20-20-20-20-20-2_j3_engine
      PROPERTIES ENVIRONMENT "BEERS_DETERMINISTIC=0;BEERS_LP_NODE_LP_REPORT=1")
    # The tree a -j 2 run gets: the asynchronous tree on a model with pairs
    # and integer columns (until 2026-11-27 the serial tree, while the
    # asynchronous tree had no restarts) and on a pure-pair model, the serial
    # tree with --serial-tree.  Worker 1's busy time in the [worker-profile]
    # line proves that the tree really fanned out.
    add_test(NAME beers_parallel_tree_rule
             COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_parallel_tree_rule.py"
                     "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
    set_tests_properties(beers_parallel_tree_rule PROPERTIES PROCESSORS 2)

    # Tree restarts in the asynchronous tree (issue #82;
    # parallel_tree_search.md, "Tree restarts in the asynchronous tree"):
    # the stock huge-tree vote restarts a fanned-out tree, with a
    # restarts-off control.
    add_test(NAME beers_async_tree_restart_stock
             COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_async_tree_restart.py"
                     stock "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
    set_tests_properties(beers_async_tree_restart_stock PROPERTIES PROCESSORS 2)

    # The asynchronous tree's worker queues in the tree memory accounting
    # (issue #188): at -j 2 the report's "Open nodes" line shows the frontier
    # the queues hold at a node limit, and bilevel_max_tree_memory counts them
    # (the -j 1 run is the control of the memory stop).
    add_test(NAME beers_async_tree_memory
             COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_async_tree_memory.py"
                     "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
    set_tests_properties(beers_async_tree_memory PROPERTIES TIMEOUT 600 PROCESSORS 2)

    # The free-memory floor ends a running guessed-cutoff sub-MIP call in the
    # asynchronous tree (issue #288): the workers test the floor at each pass
    # of their loop, and their stop ends the call through the tree's stop
    # flag.  rss_ballast (LD_PRELOAD) raises the solver's resident
    # set past the floor's 1 GB gate when the script sees the call start.
    # PROCESSORS 4: the -j 4 run keeps four threads busy, so ctest runs it
    # alone on a smaller machine.  The memory probe reads /proc: Linux only.
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
      add_library(beers_rss_ballast MODULE rss_ballast.cpp)
      target_link_libraries(beers_rss_ballast PRIVATE Threads::Threads)
      add_test(NAME beers_floor_during_submip
               COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_floor_during_submip.py"
                       "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
                       "$<TARGET_FILE:beers_rss_ballast>")
      set_tests_properties(beers_floor_during_submip PROPERTIES TIMEOUT 600 PROCESSORS 4)
      # The same run with a bound on the stop delay (issue #325): the stop
      # comes while the call's sub-MIP is in its complementarity root probe,
      # which polls the tree's stop flag, so the call ends within 1 s of the
      # moment the floor can trip (measured 0.1 to 0.3 s on an idle machine;
      # 1.6 to 1.7 s for a probe that runs to its end).
      add_test(NAME beers_floor_during_submip_root
               COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_floor_during_submip.py"
                       "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
                       "$<TARGET_FILE:beers_rss_ballast>" 1.0)
      # It bounds a wall-clock delay, so it runs alone (RUN_SERIAL).
      set_tests_properties(beers_floor_during_submip_root PROPERTIES TIMEOUT 600 PROCESSORS 4
        RUN_SERIAL TRUE)
    endif()

    # The heuristic hook's node call point under the parallel tree (issue
    # #102; parallel_tree_search.md, "The node-heuristic hook"): with more
    # than one worker the workers defer their cadence points and the main
    # thread replays them at the asynchronous loop's pauses and at the barrier
    # loop's round tops.  Before, the hook saw only the serial pre-phase's
    # points.  Each mode has a -j 1 control (node calls, nothing deferred).
    # Neither mode depends on wall time: both end on a node limit, and
    # BEERS_TICKS_PER_SEC=1e6 makes the async run's pauses come from the
    # incumbents its workers find (issue #116; the 5 s wall heartbeat only
    # adds pauses on a slow machine).  So the async case need not run
    # alone: a loaded machine slows it down but cannot fail it.  PROCESSORS 2
    # tells ctest -j that its -j 2 run keeps two threads busy; it schedules,
    # it does not reserve CPUs against other processes.
    # The barrier loop runs a model whose PRESOLVED form has no pairs:
    # synth_barrier_mkp under -r mip-lp, a binary leader over a follower the
    # bilevel presolve resolves; since issue #104 such a leader gets the node
    # heuristics, so the hook is installed (parallel_tree_search.md, "The
    # node-heuristic hook").
    foreach(_mode IN ITEMS async barrier)
      add_test(NAME "beers_node_hook_parallel_${_mode}"
               COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_hook_parallel.py"
                       ${_mode} "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
    endforeach()
    set_tests_properties(beers_node_hook_parallel_async
      beers_node_hook_parallel_barrier PROPERTIES PROCESSORS 2)

    # The three feature controls that have no former variable, each switched
    # off, must keep the reference optimum: the complementarity tightening in
    # presolve (the pair release still runs), the parallel root probe and the
    # cut-usefulness detector (with node cuts, where it acts).  The probe fans
    # out only for an LP-backed pass over at least 64 column pairs and more
    # than one thread; bmilplib_410_8 at -j 2 in wall mode has 200, so the
    # default arm must print the side worker's slice (BEERS_PROBE_TRACE) and
    # the off arm must not.
    _beers_test(beers_general20-20-10-20-20-4 "benchmark-interdiction/general20-20-10-20-20-4" 60
              "_compl_tightening_off"
              --solver-arg=-o --solver-arg=bilevel_presolve_compl_tightening=off)
    _beers_test(beers_bmilplib_410_8 "benchmark-mixed-integer/bmilplib_410_8" 30
              "_j2_parallel_probe"
              --threads 2
              --require "^[[]probe-par[]] slice 1: [1-9]")
    _beers_test(beers_bmilplib_410_8 "benchmark-mixed-integer/bmilplib_410_8" 30
              "_j2_parallel_probe_off"
              --threads 2
              --require "^[[]probe[]] pass done"
              --forbid  "[[]probe-par[]]"
              --solver-arg=-o --solver-arg=bilevel_parallel_root_probe=off)
    set_tests_properties(
      beers_bmilplib_410_8_j2_parallel_probe
      beers_bmilplib_410_8_j2_parallel_probe_off
      PROPERTIES ENVIRONMENT "BEERS_DETERMINISTIC=0;BEERS_PROBE_TRACE=1")
    # The parallel pass's side workers must not touch shared MIP state (issue
    # #125; compl_probe.md, "Side workers never touch shared MIP state"): every
    # access on a side thread (clique extraction, global-domain bound change,
    # addIncumbent, trySolution, the shared profiler) is counted, and the
    # pass's BEERS_PROBE_TRACE line prints the count, which must be 0 on every
    # pass.  Each arm also requires the path that used to touch it:
    # -r lp-lp: the side workers' proofs (2-7 per pass at -j 4 since dual
    #   proofs keep tiny terms on unbounded columns and refuse those proofs,
    #   upstream HiGHS #3223; 7-15 before; the pre-sniff copies on the side
    #   threads ran the shared profiler);
    # -r mip-lp: the incumbent candidates of the side workers' pre-sniff
    #   copies, now buffered for the main thread (180 at the first root on
    #   every run), and the pass after the restart at node 723 (serial tree,
    #   node limit), where the side workers' proofs used to extract cliques
    #   into the shared table and corrupted the heap on eilB101_0_100.
    # The race itself needs a sanitizer; the count is the Release-visible guard.
    # The mip-lp arm runs in wall mode and ends on its node limit (48 to 76 s
    # on four idle CPUs); -t 600 only guards against a hang.
    _beers_test(beers_bmilplib_410_8 "benchmark-mixed-integer/bmilplib_410_8" 30
              "_lplp_j4_probe_side_threads"
              --threads 4
              --require "^[[]probe-par[]] 4 workers, [0-9]+ decisions merged, [1-9][0-9]* side-worker proofs, 0 side-thread shared accesses"
              --forbid  ", [1-9][0-9]* side-thread shared accesses"
              --forbid  "shared state touched on a side thread")
    _beers_test(beers_bmilplib_410_8 "benchmark-mixed-integer/bmilplib_410_8" 600
              "_miplp_j4_probe_side_threads"
              --relaxation mip-lp --threads 4
              --require "^.pair-restart. #1 "
              --require "^[[]probe-par[]] 4 workers, [0-9]+ decisions merged, [0-9]+ side-worker proofs, 0 side-thread shared accesses, ([2-9][0-9]|[1-9][0-9][0-9]+) deferred solutions$"
              --forbid  ", [1-9][0-9]* side-thread shared accesses"
              --forbid  "shared state touched on a side thread"
              --solver-arg=--serial-tree
              --solver-arg=-o --solver-arg=mip_max_nodes=1000)
    set_tests_properties(beers_bmilplib_410_8_lplp_j4_probe_side_threads
      PROPERTIES ENVIRONMENT "BEERS_DETERMINISTIC=0;BEERS_PROBE_TRACE=1")
    set_tests_properties(beers_bmilplib_410_8_miplp_j4_probe_side_threads
      PROPERTIES ENVIRONMENT
        "BEERS_ALLOW_MIP_LP=1;BEERS_DETERMINISTIC=0;BEERS_PROBE_TRACE=1")
    _beers_test(beers_general20-20-10-20-20-4 "benchmark-interdiction/general20-20-10-20-20-4" 60
              "_cut_use_detector_off"
              --solver-arg=-C --solver-arg=both
              --solver-arg=-o --solver-arg=bilevel_cut_use_detector=off)
  endif()

  # Unit test pinning the duality-fixing SIGN CONVENTION (the spec's #1 trap:
  # the fork stores the follower objective dl in MAXIMIZE convention).  Plain
  # assert-style binary; see TestLLPresolve.cpp for the case table.
  add_executable(beers-test-ll-presolve TestLLPresolve.cpp)
  target_link_libraries(beers-test-ll-presolve PRIVATE beers::beers)
  target_compile_features(beers-test-ll-presolve PRIVATE cxx_std_17)
  set_target_properties(beers-test-ll-presolve PROPERTIES UNITY_BUILD OFF)
  add_test(
    NAME beers_unit_ll_presolve_signs
    COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_signs"
  )
  # Same binary, second case table: C1.e (LL rows with D_p == 0).  Separate
  # ctest case so a failure names the RULE, not just the file -- and because
  # this arm builds the KKT dual block, which the sign arm has no need for.
  add_test(
    NAME beers_unit_ll_presolve_emptyd
    COMMAND beers-test-ll-presolve --emptyd
            "${BEERS_INSTANCE_ROOT}/synthetic/synth_emptyd"
  )
  # C1.d dominated bounds: ub side, lb side, the slack / non-singleton /
  # fixed-side controls, apply_dominated commits + dual-column arithmetic.
  add_test(
    NAME beers_unit_ll_presolve_domb
    COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_domb"
  )
  # C1.b forced-row '=' flip beside a dead row, incl. their model lambdas.
  add_test(
    NAME beers_unit_ll_presolve_forced
    COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_forced"
  )
  # The dual block C3 used to tighten in the front end: no front-end writer
  # commits lambda_R1's ub (the FBBT is HPresolve's now) or clamps the
  # fixed-side mu (fast0507 wrong-infeasible bug class); elastic gated off.
  add_test(
    NAME beers_unit_ll_presolve_c3
    COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_c3"
  )
  # ULPresolve: leader-row FBBT + pure-leader dominated-column fixing.
  add_test(
    NAME beers_unit_ul_presolve
    COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_ulpre"
  )
  # ULPresolve on integer leaders: the FBBT bound 2/11 of X2 is rounded to 1
  # (and counted as fixed) only when the KKT model keeps the leader
  # integrality; the lp-lp arm keeps 2/11 (issue #165).
  add_test(
    NAME beers_unit_ul_presolve_integer
    COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_intbound_fbbt"
  )
  # C1.b ub-side bound RELEASE: FBBT tightens Y1's ub below its declared
  # bound (release + mu_ub pin), Y2's ub stays attainable (control); the
  # bilevel_ll_dead_rows=off arm is the mutation check.
  add_test(
    NAME beers_unit_ll_presolve_release
    COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_release"
  )
  # C1.c elastic-chain flip + its relax-and-reverify loop: RF1 pins positive
  # (mu_lb_S released) and flips to '=', control row RC is untouched; the
  # bilevel_ll_elastic_chain=off arm is the mutation check.  (The verification loop's
  # drop branch is documented non-constructible through the loader; see the
  # run_c1c header in TestLLPresolve.cpp.)
  add_test(
    NAME beers_unit_ll_presolve_c1c
    COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_c1c"
  )

  # ---------------------------------------------------------------------------
  # Strong-duality (SD) bounding work: bilevel_sd_exact_row
  # (the lazy SD separator and its switch were deleted 2026-09.  NOTE: these
  # _sdoff arms only switch off bilevel_sd_exact_row; the -R root aggregation
  # is controlled separately by bilevel_sd_root_block.)
  # (beers/core/dual_bound_provider.hpp's DualBoundProvider
  # interface, wired into KktReformulation::enable_sd_exact_mode through
  # the LambdaBoundOracle). Both flags run through the
  # single beers binary -- no separate reference solver.
  # ---------------------------------------------------------------------------

  # Unit test: strong duality (primal==dual) + M-validity, on two real
  # gated-network instances VENDORED under instances/ (proven optima in
  # reference_optima.txt) so the regression net is unconditional -- an
  # external-checkout dependency silently skipped them before.
  # (history: docs/sd_capacity_bound.md)
  set(BEERS_INTERFIRE_DIR "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction")

  add_executable(beers-test-sd-bound TestSdBound.cpp)
  target_link_libraries(beers-test-sd-bound PRIVATE beers::beers)
  target_compile_features(beers-test-sd-bound PRIVATE cxx_std_17)
  set_target_properties(beers-test-sd-bound PROPERTIES UNITY_BUILD OFF)

  add_test(
    NAME beers_unit_sd_bound_tree25
    COMMAND beers-test-sd-bound "${BEERS_INTERFIRE_DIR}/tree-25_1-3-3_001" 100
  )
  add_test(
    NAME beers_unit_sd_bound_rndgraph25
    COMMAND beers-test-sd-bound "${BEERS_INTERFIRE_DIR}/rndgraph-25_1-3-3_002" 100
  )

  if(TARGET beers)
    # End-to-end regression for the exact SD row (bilevel_sd_exact_row, on by
    # default), and the only test that would catch
    # the feature silently ceasing to work. --require-optimal is the load-bearing
    # part: baseline reaches the same PRIMAL bound on both instances but cannot
    # close the gap within 30 s (dual 7.97 vs 13, and 7.0 vs 15), so without it a
    # regression to baseline behaviour would still pass the reference-optimum
    # check. With the exact row both prove optimality in well under a second.
    _beers_test(beers_sd_exact_tree25
              "benchmark-network-interdiction/tree-25_1-3-3_001" 30 ""
              --require-optimal)
    _beers_test(beers_sd_exact_rndgraph25
              "benchmark-network-interdiction/rndgraph-25_1-3-3_002" 30 ""
              --require-optimal)

    # Issue #459: an incumbent found since the last root LP evaluation can
    # leave the global domain infeasible before rootReducedCost; the
    # heuristic must then return at once, as RENS and RINS do.  At seed 4 the
    # CLNS ladder closes the domain (the -V log says end=global-infeasible).
    # Without the guard rootReducedCost runs on the infeasible copy and starts
    # a sub-MIP (Max sub-MIP depth 2); with it the solve has no sub-MIP.
    _beers_test(beers_root_closed_by_clns_rndgraph25_015
              "benchmark-network-interdiction/rndgraph-25_2-2-2_015" 30 ""
              --require-optimal --solver-arg=--seed --solver-arg=4
              --solver-arg=-V --require "end=global-infeasible"
              --forbid "Max sub-MIP depth +[1-9]")

    # The capacity cut in the parallel tree (sd_capacity_bound.md, "The
    # parallel tree next to the capacity cut (#434)").  rndgraph-50_1-3-3_012
    # publishes capacity links and, at two threads, opens the frontier gate
    # (16 open nodes) in its serial pre-phase, which is deterministic, so the
    # asynchronous tree runs on every run.  Optimum 69/7, both relaxations.
    # The [async-tree] line (BEERS_VERBOSE) counts the capacity cuts added
    # under the parallel lock and those added by a worker other than worker 0
    # (the main thread); a positive side-worker count shows that a worker
    # separated a capacity cut with its own incumbent bound, the step the
    # proof's channel "capacity cuts in a worker" argues about (47 of 94 on
    # this instance, seeds 0-4).  The _capoff control switches the capacity
    # bound off: the same line must report zero, so the count is not
    # vacuously positive.
    foreach(_capj2_relax lp-lp mip-lp)
      string(REPLACE "-" "" _capj2_tag "${_capj2_relax}")
      _beers_test(beers_sd_capbound_async_j2_rndgraph50_012
                "benchmark-network-interdiction/rndgraph-50_1-3-3_012" 120
                "_${_capj2_tag}"
                --relaxation ${_capj2_relax} --threads 2 --require-optimal
                --reference-optimum 9.857142857142858
                --solver-arg=-V
                --require "^.sd-capbound-guard. on: "
                --require "^.async-tree. workers=2 .* capcuts-parallel=[1-9][0-9]* capcuts-side-workers=[1-9][0-9]* armed-at-node=")
      set_tests_properties(
        beers_sd_capbound_async_j2_rndgraph50_012_${_capj2_tag}
        PROPERTIES ENVIRONMENT "BEERS_VERBOSE=1;BEERS_ALLOW_MIP_LP=1")
    endforeach()
    _beers_test(beers_sd_capbound_async_j2_rndgraph50_012
              "benchmark-network-interdiction/rndgraph-50_1-3-3_012" 120
              "_capoff"
              --threads 2 --require-optimal
              --reference-optimum 9.857142857142858
              --solver-arg=-V
              --solver-arg=-o --solver-arg=bilevel_sd_capacity_bounds=off
              --forbid "^.sd-capbound-guard. on: "
              --require "^.async-tree. workers=2 .* capcuts-parallel=0 capcuts-side-workers=0 armed-at-node=")
    set_tests_properties(beers_sd_capbound_async_j2_rndgraph50_012_capoff
      PROPERTIES ENVIRONMENT "BEERS_VERBOSE=1")

    # The provider combination "implied binarity + reachability bound": the
    # structural certificate makes the linking columns of tree-25 binary and
    # the reachability bound boxes the capacity-row duals (the closed form
    # alone does not).  The rows are built from one product per capacity row,
    # the pairs stay registered (the Model row counts them), and the root
    # strong-duality block is not installed.  Optimum 13.  Under -r mip-lp
    # the same instance takes its binarity from the declared types.  The _off
    # control is the pair model with the root block.
    _beers_test(beers_tree25 "benchmark-network-interdiction/tree-25_1-3-3_001" 30
              "_lplp_sd_exact_implied_binary"
              --threads 1 --require-optimal --reference-optimum 13
              --require "^Detected implied-binary leader with bounded follower duals: adding the exact strong-duality rows [(]24 linking vars, 24 products, complementarity kept[)]$"
              --require "^  Model +[0-9]+ rows, [0-9]+ cols, [0-9]+ nonzeros, [1-9][0-9]* compl. pairs "
              --forbid "^  SD root block ")
    _beers_test(beers_tree25 "benchmark-network-interdiction/tree-25_1-3-3_001" 30
              "_miplp_sd_exact_declared_binary_reachability"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum 13
              --require "^Detected declared-binary leader with bounded follower duals: adding the exact strong-duality rows [(]24 linking vars, 24 products, complementarity kept[)]$"
              --require "^  Model +[0-9]+ rows, [0-9]+ cols, [0-9]+ nonzeros, [1-9][0-9]* compl. pairs "
              --forbid "^  SD root block ")
    # The _off control asserts root lines; the run goes on to the node
    # limit, about the tree a 30 s run explores on an idle core (212412
    # nodes), so the driver's bound checks cover that tree.  -t 300 only
    # guards against a hang.
    _beers_test(beers_tree25 "benchmark-network-interdiction/tree-25_1-3-3_001" 300
              "_lplp_sd_exact_off"
              --threads 1 --reference-optimum 13
              --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
              --solver-arg=-o --solver-arg=mip_max_nodes=210000
              --forbid "^Detected (implied|declared)-binary leader"
              --require "^  SD root block ")
    set_tests_properties(
      beers_tree25_miplp_sd_exact_declared_binary_reachability
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")  # internal relaxation
    # bilevel_derived_dual_bounds=off removes the closed form only.  On tree-25
    # the reachability bound boxes every coupled dual by itself, so the rows
    # are still built from implied binarity, optimum 13.
    _beers_test(beers_tree25 "benchmark-network-interdiction/tree-25_1-3-3_001" 30
              "_lplp_sd_exact_implied_binary_no_closed_form"
              --threads 1 --require-optimal --reference-optimum 13
              --solver-arg=-o --solver-arg=bilevel_derived_dual_bounds=off
              --require "^Detected implied-binary leader with bounded follower duals: adding the exact strong-duality rows [(]24 linking vars, 24 products, complementarity kept[)]$")

    # The reachability bound without network coverage, binarity from the
    # declared types (-r mip-lp).  Two instances of the second review of
    # PR #370 (generator gen6.py, seeds 206 and 375): a gated network whose
    # capped nodes include arc tails, plus a follower block OUTSIDE the
    # network (a column z_1 with follower objective, rows with leader entries
    # and rhs != 0) and leader objective terms on y, so the network is not
    # the whole lower level and the instance is not zero-sum.  The closed
    # form bounds only the capacity rows of nodes that are never a tail (and
    # the z_1 rows); the capacity-row duals of the tail nodes are boxed by
    # the reachability bound alone (a = V2, V3, V4; b = V1, V3, V4).  The
    # reference optima 5 and 3.5 are independent of the solver: brute force
    # over the binary leader points with a follower LP and an optimistic
    # leader LP on the follower-optimal face per point (scipy linprog).
    # These tests fail if the reachability provider asked for coverage
    # again: those duals would have no finite box, the rows would not be
    # built and the "Detected" line would be missing (checked by mutation:
    # with the reachability source registered only under coverage, the runs
    # print "[sd-exact] not built: the dual of follower row lower_3 (#3)"
    # (V2) and "... lower_2 (#2)" (V1) "... has the box [0, inf]" under -V
    # and fall back to the pair tree).  On b the closed form is needed as
    # well: with bilevel_derived_dual_bounds=off the dual of X0 has no box.
    # The _off controls reach the same optima through the pair tree.
    foreach(_reach_id a b)
      if(_reach_id STREQUAL "a")
        set(_reach_opt 5)
        set(_reach_products 4)
      else()
        set(_reach_opt 3.5)
        set(_reach_products 7)
      endif()
      _beers_test(beers_synth_sd_reach_declared_${_reach_id}
                "synthetic/synth_sd_reach_declared_${_reach_id}" 30
                "_miplp_sd_exact_declared_binary"
                --relaxation mip-lp --threads 1 --require-optimal
                --reference-optimum ${_reach_opt}
                --require "^Detected declared-binary leader with bounded follower duals: adding the exact strong-duality rows [(]4 linking vars, ${_reach_products} products, complementarity kept[)]$"
                --forbid "^  SD root block ")
      _beers_test(beers_synth_sd_reach_declared_${_reach_id}
                "synthetic/synth_sd_reach_declared_${_reach_id}" 30
                "_miplp_sd_exact_declared_binary_off"
                --relaxation mip-lp --threads 1 --require-optimal
                --reference-optimum ${_reach_opt}
                --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
                --forbid "^Detected declared-binary leader")
      set_tests_properties(
        beers_synth_sd_reach_declared_${_reach_id}_miplp_sd_exact_declared_binary
        beers_synth_sd_reach_declared_${_reach_id}_miplp_sd_exact_declared_binary_off
        PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")  # internal relaxation
    endforeach()

    # Implied binarity needs a network that is the whole lower level
    # (sd_exact::linking_binarity).  Four variants of one gated network with
    # continuous linking columns y_1, y_2, y_5, leader row y_1+y_2+y_5 <= 2 and
    # follower value 8 - 2 (y_1+y_2+y_5) (the optima follow by hand from that):
    #   _free            no further row: the certificate holds, the rows are
    #                    built, optimum 4 at two interdictions.  Under -r mip-lp
    #                    the linking columns are declared continuous, so the
    #                    same implied source answers there.
    #   _llrow           a FOLLOWER row y_1+y_2+y_5 <= 1.5 outside the network.
    #                    Follower feasibility now depends on the leader point,
    #                    the leader's feasible set is no integral polytope, and
    #                    the optimum 5 is fractional.  The builder that asked
    #                    for coverage only for the reachability bound declared
    #                    the columns binary here and returned 6.
    #   _llrow_declared  the same with y declared binary: under -r lp-lp the
    #                    leader is relaxed (optimum 5, no rows); under -r mip-lp
    #                    the declared types answer and 6 is the optimum.
    #   _ulrow           the row as a LEADER row: the integral-polytope
    #                    certificate refuses it, optimum 5.
    _beers_test(beers_synth_sdcover_free "synthetic/synth_sdcover_free" 30
              "_lplp_sd_exact_implied_binary"
              --threads 1 --require-optimal --reference-optimum 4
              --require "^Detected implied-binary leader with bounded follower duals: adding the exact strong-duality rows [(]3 linking vars, 3 products, complementarity kept[)]$")
    _beers_test(beers_synth_sdcover_free "synthetic/synth_sdcover_free" 30
              "_miplp_sd_exact_implied_binary"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum 4
              --require "^Detected implied-binary leader with bounded follower duals: adding the exact strong-duality rows [(]3 linking vars, 3 products, complementarity kept[)]$")
    foreach(_cov_mode lp-lp mip-lp)
      string(REPLACE "-" "" _cov_tag "${_cov_mode}")
      _beers_test(beers_synth_sdcover_llrow "synthetic/synth_sdcover_llrow" 30
                "_${_cov_tag}_sd_exact_refused"
                --relaxation ${_cov_mode} --threads 1 --require-optimal
                --reference-optimum 5
                --forbid "^Detected (implied|declared)-binary leader")
      _beers_test(beers_synth_sdcover_ulrow "synthetic/synth_sdcover_ulrow" 30
                "_${_cov_tag}_sd_exact_refused"
                --relaxation ${_cov_mode} --threads 1 --require-optimal
                --reference-optimum 5
                --forbid "^Detected (implied|declared)-binary leader")
    endforeach()
    _beers_test(beers_synth_sdcover_llrow_declared
              "synthetic/synth_sdcover_llrow_declared" 30
              "_lplp_sd_exact_refused"
              --threads 1 --require-optimal --reference-optimum 5
              --forbid "^Detected (implied|declared)-binary leader")
    _beers_test(beers_synth_sdcover_llrow_declared
              "synthetic/synth_sdcover_llrow_declared" 30
              "_miplp_sd_exact_declared_binary"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum 6
              --require "^Detected declared-binary leader with bounded follower duals: adding the exact strong-duality rows [(]3 linking vars, 3 products, complementarity kept[)]$")
    set_tests_properties(
      beers_synth_sdcover_free_miplp_sd_exact_implied_binary
      beers_synth_sdcover_llrow_miplp_sd_exact_refused
      beers_synth_sdcover_ulrow_miplp_sd_exact_refused
      beers_synth_sdcover_llrow_declared_miplp_sd_exact_declared_binary
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")  # internal relaxation
    # The two other legs of the coverage predicate
    # (sd_exact::gated_network_covers_lower_level), each broken alone on
    # synth_sdcover_free with y declared binary and a follower column
    # z_1 in [0, 2] outside the network:
    #   _objleg  z_1 carries follower objective 1 (and leader objective 1, so
    #            the instance stays zero-sum) and sits in no row: the follower
    #            takes z_1 = 2, optimum 4 + 2 = 6.
    #   _rhsleg  z_1 has no objective and one follower row z_1 <= 1 without
    #            leader entry: optimum 4.
    # These legs are the capacity bound's (step (iv)), not the implied
    # binarity's.  Under -r lp-lp the shared predicate still refuses the
    # implied source (the -V line names the reason); under -r mip-lp the
    # declared types build the rows and the capacity links are not published.
    # The -V control on synth_sdcover_free publishes them.
    foreach(_leg objleg rhsleg)
      if(_leg STREQUAL "objleg")
        set(_leg_opt 6)
      else()
        set(_leg_opt 4)
      endif()
      _beers_test(beers_synth_sdcover_${_leg} "synthetic/synth_sdcover_${_leg}" 30
                "_lplp_sd_exact_refused"
                --threads 1 --require-optimal --reference-optimum ${_leg_opt}
                --solver-arg=-V
                --forbid "^Detected (implied|declared)-binary leader"
                --require "^[[]sd-exact[]] not built: linking column y_1 [(]#0[)] is not declared binary, and the implied source refuses: the network is not the whole lower level$")
      _beers_test(beers_synth_sdcover_${_leg} "synthetic/synth_sdcover_${_leg}" 30
                "_miplp_sd_exact_declared_binary_no_links"
                --relaxation mip-lp --threads 1 --require-optimal
                --reference-optimum ${_leg_opt} --solver-arg=-V
                --require "^Detected declared-binary leader with bounded follower duals: adding the exact strong-duality rows [(]3 linking vars, 3 products, complementarity kept[)]$"
                --forbid "^[[]sd-capbound-lazy[]] published")
      set_tests_properties(
        beers_synth_sdcover_${_leg}_miplp_sd_exact_declared_binary_no_links
        PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")  # internal relaxation
    endforeach()
    _beers_test(beers_synth_sdcover_free "synthetic/synth_sdcover_free" 30
              "_miplp_sd_exact_capacity_links"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum 4 --solver-arg=-V
              --require "^[[]sd-capbound-lazy[]] published 3 links")
    set_tests_properties(
      beers_synth_sdcover_free_miplp_sd_exact_capacity_links
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")  # internal relaxation

    # The exact rows next to the pairs on the structural class, where the
    # pair-free form used to run the barrier loop: rndgraph-50_1-3-3_002
    # (implied binarity, reachability bound, 49 capacity links, optimum 9).
    #   _j2       two workers run the asynchronous tree, with the lazy
    #             capacity cuts.  Some runs restart, some do not (the trigger
    #             depends on worker timing); the optimum must hold either way.
    #   _restart  one thread at seed 0 restarts once from the tree (seed 2
    #             until PADM's MIP first blocks lost their sub-MIPs, probing
    #             and enumeration, issue #104; seeds 0, 8 and 9 restart and
    #             separate after it now), so the capacity links and the product columns
    #             go through the restart presolve's column remap.  The run
    #             must separate capacity cuts AFTER the restart:
    #             BEERS_SD_CAPBOUND_DEBUG prints the remap of the links per
    #             presolve ("gen 2" = after the first restart of this solve; a
    #             sub-MIP's own presolve prints "gen 1") and each separation
    #             round with cuts, both on stderr, so their order is the
    #             order of events.  The pattern asks for links surviving the
    #             gen-2 remap and then a round with cuts before any other
    #             remap line.
    _beers_test(beers_rndgraph50 "benchmark-network-interdiction/rndgraph-50_1-3-3_002" 60
              "_lplp_sd_exact_implied_binary_j2"
              --threads 2 --require-optimal --reference-optimum 9
              --require "^Detected implied-binary leader with bounded follower duals"
              --require "^  Tree search +parallel, asynchronous, 2 workers"
              --require "^ +[1-9][0-9]* SD capacity bound [(]")
    _beers_test(beers_rndgraph50 "benchmark-network-interdiction/rndgraph-50_1-3-3_002" 60
              "_lplp_sd_exact_implied_binary_restart"
              --threads 1 --require-optimal --reference-optimum 9
              --solver-arg=--seed --solver-arg=0
              --require "^Detected implied-binary leader with bounded follower duals"
              --require "^.pair-restart. #1 "
              --require "^ +[1-9][0-9]* SD capacity bound [(]"
              --require "^[[]sd-capbound-remap[]] [1-9][0-9]*/[0-9]+ links survive presolve .*, gen 2,.*$(?s:.)(?:(?![[]sd-capbound-remap[]]).*$(?s:.))*?[[]sd-capbound-lazy[]] Z=.* -> [1-9][0-9]* tightened")
    set_tests_properties(
      beers_rndgraph50_lplp_sd_exact_implied_binary_restart
      PROPERTIES ENVIRONMENT "BEERS_SD_CAPBOUND_DEBUG=1")

    # The exact formulation from declared types and the closed form alone
    # (KktReformulation::enable_sd_exact_mode), under -r mip-lp only: every
    # linking leader column of K5050W12.KNP is declared binary and the closed
    # form bounds every linked follower dual, so the exact rows are built from
    # one product column per leader entry.  The pairs stay registered.  4562 is
    # the -r mip-lp optimum, which the pair tree reaches too (the _off
    # control, about 9 500 nodes against 1).  Under -r lp-lp the leader is
    # relaxed and the gate must not fire.  general20-20-10-20-20-4 is the
    # refusal: its leader is declared binary, but its linked duals have no
    # upper bound.
    _beers_test(beers_K5050W12.KNP "benchmark-interdiction/K5050W12.KNP" 30
              "_miplp_sd_exact_declared_binary"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum 4562
              --require "^Detected declared-binary leader with bounded follower duals: adding the exact strong-duality rows [(]50 linking vars, 50 products, complementarity kept[)]$"
              --forbid "^  SD root block ")
    _beers_test(beers_K5050W12.KNP "benchmark-interdiction/K5050W12.KNP" 30
              "_miplp_sd_exact_declared_binary_off"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum 4562
              --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
              --forbid "^Detected declared-binary leader"
              --require "^  SD root block ")
    _beers_test(beers_K5050W12.KNP "benchmark-interdiction/K5050W12.KNP" 30
              "_lplp_sd_exact_declared_binary_not_used"
              --threads 1
              --forbid "^Detected declared-binary leader"
              --require "^  SD root block ")
    # bilevel_derived_dual_bounds=off on the same instance: the closed form is
    # its only source of dual boxes, so the rows are not built (the -V line
    # names the first unboxed dual and the switch) and the pair tree with the
    # root block reaches the same optimum.
    _beers_test(beers_K5050W12.KNP "benchmark-interdiction/K5050W12.KNP" 60
              "_miplp_sd_exact_declared_binary_no_closed_form"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum 4562 --solver-arg=-V
              --solver-arg=-o --solver-arg=bilevel_derived_dual_bounds=off
              --forbid "^Detected declared-binary leader"
              --require "^[[]sd-exact[]] not built: the dual of follower row .* has the box [[]0, inf[]] [(]bilevel_derived_dual_bounds=off: no closed form[)]$"
              --require "^  SD root block ")
    set_tests_properties(
      beers_K5050W12.KNP_miplp_sd_exact_declared_binary_no_closed_form
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")  # internal relaxation
    # The refusal asserts root lines; the run goes on to the node limit,
    # about the tree a 30 s run explores on an idle core (179225 nodes), so
    # the driver's bound checks cover that tree.  -t 300 only guards against
    # a hang.
    _beers_test(beers_general20-20-10-20-20-4
              "benchmark-interdiction/general20-20-10-20-20-4" 300
              "_miplp_sd_exact_declared_binary_refused"
              --relaxation mip-lp --threads 1
              --solver-arg=-o --solver-arg=mip_max_nodes=170000
              --forbid "^Detected declared-binary leader"
              --require "^  SD root block ")
    set_tests_properties(
      beers_K5050W12.KNP_miplp_sd_exact_declared_binary
      beers_K5050W12.KNP_miplp_sd_exact_declared_binary_off
      beers_general20-20-10-20-20-4_miplp_sd_exact_declared_binary_refused
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")  # internal relaxation
    # The same gate on two small synthetic instances whose leader entries in
    # the follower rows have BOTH signs (so both McCormick sides of the
    # product columns are built) and whose follower has an equality row
    # without leader entries (a free dual next to the exact rows).  The
    # reference optima -15.5 and -14 are independent of the solver: brute
    # force over the binary leader points, a follower LP and a leader LP on
    # the follower-optimal face per point (scipy linprog; generator and
    # enumeration of the PR #332 review, seeds 0 and 24).  The _off controls
    # reach the same values through the pair tree.
    # synth_sd_exact_general_int is mixed_b with the box of the linking
    # column x0 widened to [0, 2]: an integer linking column that is not
    # binary refuses the gate.
    foreach(_syn_id a b)
      if(_syn_id STREQUAL "a")
        set(_syn_opt -15.5)
        set(_syn_products 5)
      else()
        set(_syn_opt -14)
        set(_syn_products 4)
      endif()
      _beers_test(beers_synth_sd_exact_mixed_${_syn_id}
                "synthetic/synth_sd_exact_mixed_${_syn_id}" 30
                "_miplp_sd_exact_declared_binary"
                --relaxation mip-lp --threads 1 --require-optimal
                --reference-optimum ${_syn_opt}
                --require "^Detected declared-binary leader with bounded follower duals: adding the exact strong-duality rows [(][0-9]+ linking vars, ${_syn_products} products, complementarity kept[)]$")
      _beers_test(beers_synth_sd_exact_mixed_${_syn_id}
                "synthetic/synth_sd_exact_mixed_${_syn_id}" 30
                "_miplp_sd_exact_declared_binary_off"
                --relaxation mip-lp --threads 1 --require-optimal
                --reference-optimum ${_syn_opt}
                --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
                --forbid "^Detected declared-binary leader")
      set_tests_properties(
        beers_synth_sd_exact_mixed_${_syn_id}_miplp_sd_exact_declared_binary
        beers_synth_sd_exact_mixed_${_syn_id}_miplp_sd_exact_declared_binary_off
        PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")  # internal relaxation
    endforeach()
    _beers_test(beers_synth_sd_exact_general_int
              "synthetic/synth_sd_exact_general_int" 30
              "_miplp_sd_exact_declared_binary_refused"
              --relaxation mip-lp --threads 1
              --forbid "^Detected declared-binary leader")
    # The exact rows next to the pairs in the parallel tree: interdiction45-3
    # leaves the root in this mode (about 110 nodes at one thread), so two
    # workers run the generic separators and the stock heuristics on a pair
    # model.  558.691176471 is the value every earlier form of the mode and
    # the pair tree's incumbent agree on.
    _beers_test(beers_interdiction45-3 "benchmark-interdiction/interdiction45-3" 60
              "_miplp_sd_exact_declared_binary_j2"
              --relaxation mip-lp --threads 2 --require-optimal
              --reference-optimum 558.691176471
              --require "^Detected declared-binary leader with bounded follower duals"
              --require "^  Nodes +([2-9]|[0-9][0-9]+)$")
    set_tests_properties(
      beers_synth_sd_exact_general_int_miplp_sd_exact_declared_binary_refused
      beers_interdiction45-3_miplp_sd_exact_declared_binary_j2
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")  # internal relaxation

    # The capacity-cut composition guard (HPresolve::capacityGuard, issue #182,
    # docs/sd_capacity_bound.md): on tree-25 the capacity links are published,
    # so the guard is active and says so.  The optimum is 13.
    # Control: the same instance with bilevel_sd_capacity_bounds=off publishes
    # no links, so the guard stays off.
    # (While the exact row replaced the pairs, the two runs also differed in
    # the presolved size and in symmetry detection.  With the pairs next to
    # the rows the complementarity ban already switches the same reductions
    # and symmetry detection off, so both runs presolve to 152 rows / 222
    # cols and neither finds generators; the guard line is what is left to
    # tell them apart.)
    _beers_test(beers_sd_capacity_guard_tree25
              "benchmark-network-interdiction/tree-25_1-3-3_001" 60 ""
              --threads 1 --solver-arg=-V
              --expect-exit 0
              --require "(?s)[[]sd-capbound-guard[]] on.*Status +Optimal$. +Primal bound +13$."
              --forbid  "Found [0-9]+ generator")
    _beers_test(beers_sd_capacity_guard_tree25_nolinks
              "benchmark-network-interdiction/tree-25_1-3-3_001" 60 ""
              --threads 1 --solver-arg=-V
              --solver-arg=-o --solver-arg=bilevel_sd_capacity_bounds=off
              --expect-exit 0
              --require "(?s)Status +Optimal$. +Primal bound +13$."
              --forbid  "sd-capbound-guard")
    # An effect of the guard on the presolved size: synth_sd_capguard (gated
    # network g0023 of the PR #370 brute-force panel, generator gen2.py seed
    # 23; brute-force optimum 1 over the binary leader points) presolves to
    # 23 rows / 43 cols with the guard and to 22 rows / 41 cols without the
    # links (bilevel_sd_capacity_bounds=off), same optimum.
    _beers_test(beers_synth_sd_capguard "synthetic/synth_sd_capguard" 30
              "_lplp_guard_on"
              --threads 1 --require-optimal --reference-optimum 1
              --solver-arg=-V
              --require "^[[]sd-capbound-guard[]] on"
              --require "^  Presolve +23 rows, 43 cols, ")
    _beers_test(beers_synth_sd_capguard "synthetic/synth_sd_capguard" 30
              "_lplp_guard_off"
              --threads 1 --require-optimal --reference-optimum 1
              --solver-arg=-V
              --solver-arg=-o --solver-arg=bilevel_sd_capacity_bounds=off
              --forbid "sd-capbound-guard"
              --require "^  Presolve +22 rows, 41 cols, ")
    # The C5 redundant-pair release is off under the capacity guard (issue
    # #417): with the capacity links no presolve report (BEERS_PRESOLVE_TIMING,
    # on stderr) shows a C5 call, and in the matched control without them the
    # main presolve calls it.  The instance starts no sub-MIP that reaches
    # the release, so every report of the guarded run reads 0 calls.
    _beers_test(beers_synth_sd_capguard "synthetic/synth_sd_capguard" 30
              "_lplp_c5_guarded"
              --threads 1 --require-optimal --reference-optimum 1
              --solver-arg=-V
              --require "C5 pair release off"
              --require "^[[]c5-timing[]] redundancy [0-9.]+s [(]0 calls"
              --forbid "^[[]c5-timing[]] redundancy [0-9.]+s [(][1-9]")
    set_tests_properties(beers_synth_sd_capguard_lplp_c5_guarded PROPERTIES
      ENVIRONMENT "BEERS_PRESOLVE_TIMING=1")
    _beers_test(beers_synth_sd_capguard "synthetic/synth_sd_capguard" 30
              "_lplp_c5_runs"
              --threads 1 --require-optimal --reference-optimum 1
              --solver-arg=-V
              --solver-arg=-o --solver-arg=bilevel_sd_capacity_bounds=off
              --forbid "sd-capbound-guard"
              --require "^[[]c5-timing[]] redundancy [0-9.]+s [(][1-9][0-9]* calls")
    set_tests_properties(beers_synth_sd_capguard_lplp_c5_runs PROPERTIES
      ENVIRONMENT "BEERS_PRESOLVE_TIMING=1")
    # The same guard in a restart presolve, where C5 would release a pair:
    # synth_sd_capguard_c5 (gated network of the issue #417 brute-force panel,
    # generator gen7.py seed 448, gen2.py's network plus a decoupled follower
    # side block; brute-force optimum 1.5) restarts once under mip-lp, and the
    # restart presolve of the build without the C5 guard released one pair
    # next to the capacity links.  Guarded, no presolve report shows a C5
    # call (so none a release; the build without the guard reports 8 calls in
    # the initial and 27 calls with 1 release in the restart presolve); the
    # control without the links (no restart there) still calls C5.  Both run
    # with the mip-lp heuristics off (BEERS_MIPLP_TREE_HEUR_OFF): with them
    # the root proves the optimum before the restart under test.
    _beers_test(beers_synth_sd_capguard_c5 "synthetic/synth_sd_capguard_c5" 30
              "_miplp_guarded"
              --relaxation mip-lp ${BEERS_MIPLP_TREE_HEUR_OFF_SA}
              --threads 1 --require-optimal --reference-optimum 1.5
              --solver-arg=-V
              --require "C5 pair release off"
              --require "^[[]pair-restart[]] #1 "
              --require "^[[]c5-timing[]] redundancy [0-9.]+s [(]0 calls"
              --forbid "^[[]c5-timing[]] redundancy [0-9.]+s [(][1-9]"
              --forbid ", [1-9][0-9]* releases[)]")
    set_tests_properties(beers_synth_sd_capguard_c5_miplp_guarded PROPERTIES
      ENVIRONMENT "BEERS_PRESOLVE_TIMING=1;BEERS_ALLOW_MIP_LP=1")
    _beers_test(beers_synth_sd_capguard_c5 "synthetic/synth_sd_capguard_c5" 30
              "_miplp_runs"
              --relaxation mip-lp ${BEERS_MIPLP_TREE_HEUR_OFF_SA}
              --threads 1 --require-optimal --reference-optimum 1.5
              --solver-arg=-V
              --solver-arg=-o --solver-arg=bilevel_sd_capacity_bounds=off
              --forbid "sd-capbound-guard"
              --require "^[[]c5-timing[]] redundancy [0-9.]+s [(][1-9][0-9]* calls")
    set_tests_properties(beers_synth_sd_capguard_c5_miplp_runs PROPERTIES
      ENVIRONMENT "BEERS_PRESOLVE_TIMING=1;BEERS_ALLOW_MIP_LP=1")

    # A root SD corner row with a coefficient below the solver's
    # small_matrix_value (synth_sd_rowwise_lb02104, the random instance
    # lb02104, under -r mip-lp with the literature preset): the family-3
    # corner keeps a 4.4e-16 coefficient whose drop it cannot pay for over
    # the column's box, so the delivery refuses the row instead of letting
    # addRow drop the coefficient (sdRootDeliverRow).  Before, addRow dropped
    # it, the row landed uncounted, and the stock restart that follows the
    # root PADM incumbent threw in its presolve (vector::_M_default_append).
    # The run must restart and prove the reference optimum 67/5.
    _beers_test(beers_synth_sd_rowwise_lb02104 "synthetic/synth_sd_rowwise_lb02104" 30
              "_miplp_literature_tiny_coefficient"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum 13.4
              --solver-arg=--preset --solver-arg=literature --solver-arg=-V
              --require "REFUSED an SD corner row [(]family 3, 4 nonzeros[)]: a coefficient below the delivery threshold"
              --require "inactive integer columns, restarting")
    set_tests_properties(beers_synth_sd_rowwise_lb02104_miplp_literature_tiny_coefficient
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")

    # The probe route (M11): the complementarity probe's warm re-solves
    # (its private LP copy past the first, native solve) on Beers LP,
    # checkpointed at the pass base.  Proven optimum, and the probe backend's
    # report must show engine-accepted probe solves (knobs explicit so every
    # ctest mode exercises the route).
    foreach(_inst bmilplib_110_10 bmilplib_410_8)
      _beers_test(beers_lp_probe_route_${_inst}
                "benchmark-mixed-integer/${_inst}" 30 ""
                --require-optimal
                --require "BEERS_LP_NODE_PROBE level=0 solves=[1-9][0-9]* shaped=[1-9][0-9]* accepted=[1-9]")
      set_tests_properties(beers_lp_probe_route_${_inst} PROPERTIES
        ENVIRONMENT "BEERS_LP_NODE_LP_REPORT=1")
    endforeach()

    # The root route: the root LP's re-solves after its first solve on Beers
    # LP.  The run must prove the optimum (the reference optimum where known)
    # and its LP routes block must have a root row with answered re-solves.
    foreach(_inst bmilplib_110_10 bmilplib_410_8)
      add_test(NAME beers_lp_root_resolves_${_inst}
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_route.py"
                --solver "$<TARGET_FILE:beers>"
                --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/${_inst}"
                --time-limit 30)
      set_tests_properties(beers_lp_root_resolves_${_inst} PROPERTIES TIMEOUT 300)
    endforeach()
  endif()
  # The route is rebuilt for a restarted root (TestInjectedIncumbent.cpp,
  # -r lp-lp): OR10x100-0.50_10.dat-50 gets a point of objective 29 301.2
  # after setup and the optimum 26 100.14 at the top of the first tree
  # round, 28 % of the tree-start gap to the root bound 17 955.7; the
  # incumbent trigger restarts the tree, the restarted root loads the route
  # again (BEERS_LP_NODE_ROOT loads >= 2) and answers re-solves on it, and
  # the run ends Optimal at the optimum.  The root and stock heuristics are
  # off, so the tree holds the first point when the second arrives at every
  # seed (seeds 0 to 39).
  add_test(NAME beers_lp_root_resolves_restart_OR10x100-0.50_10.dat-50
    COMMAND beers-test-injected-incumbent
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/OR10x100-0.50_10.dat-50"
      "${BEERS_CHECK_POINTS}/OR10x100-0.50_10.dat-50_29301.sol,${BEERS_CHECK_POINTS}/OR10x100-0.50_10.dat-50_optimum.sol"
      setup,tree 1 1000000 26100.1384554 --lp-lp --require-optimal
      -o bilevel_root_heuristics=off -o mip_heuristic_effort=0
      "^\\[test\\] point 2 offered at the top of a tree round, incumbent 29301.21599$"
      "^\\[pair-restart\\] incumbent trigger at node [0-9]+: 29301.21599 -> 26100.13846 "
      "^BEERS_LP_NODE_ROOT level=0 .* accepted=[1-9][0-9]* .* loads=([2-9]|[1-9][0-9]+) ")
  set_tests_properties(beers_lp_root_resolves_restart_OR10x100-0.50_10.dat-50
    PROPERTIES ENVIRONMENT "BEERS_LP_NODE_LP_REPORT=1" TIMEOUT 300)
  if(TARGET beers)
    # Roots of models the pair-tree route does not serve: hp1.dat-100 under -r mip-lp (integer columns in the main
    # MIP: its root re-solves run on the engine and hand the basis over to
    # the integer tree) and tree-25_1-3-3_001 (binarized leader, RINS / RENS
    # sub-MIPs: their roots' re-solves).
    # (bilevel_sd_exact_row=off on hp1.dat-100: with the exact strong-duality
    # rows of its declared-binary leader the run ends at the root, before the
    # hand-over under test.)
    # (hp1.dat-100, not interdiction55-10: from the cold route's root vertex
    # the root of interdiction55-10 separates no cut and has no re-solve.)
    add_test(NAME beers_lp_root_resolves_integer_hp1.dat-100
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_route.py"
              --solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
              -r mip-lp --time-limit 60 --integer-root
              -o bilevel_sd_exact_row=off ${BEERS_MIPLP_TREE_HEUR_OFF_O})
    add_test(NAME beers_lp_root_resolves_submip_tree-25_1-3-3_001
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_route.py"
              --solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/tree-25_1-3-3_001"
              --time-limit 60 --submip)
    set_tests_properties(beers_lp_root_resolves_integer_hp1.dat-100
      beers_lp_root_resolves_submip_tree-25_1-3-3_001 PROPERTIES TIMEOUT 400)

    # The cold route (bilevel_node_lp_cold_solves): the root LP's first solve,
    # the strong-duality block's LPs and the repair LP's cold solve on the
    # engine, under both relaxations; the reference optimum, at least one
    # cold solve answered and none unanswered.
    _beers_test(beers_lp_cold_solves_general20-20-10-20-20-4
              "benchmark-interdiction/general20-20-10-20-20-4" 60 "_lp-lp"
              --threads 1 --require-optimal --solver-arg=-V
              --require "^ +cold: [0-9]+ offered, [1-9][0-9]* answered, 0 unanswered")
    _beers_test(beers_lp_cold_solves_miblp_20_15_50_0110_10_10
              "benchmark-pure-integer/miblp_20_15_50_0110_10_10" 60 "_mip-lp"
              --relaxation mip-lp --threads 1 --require-optimal
              --reference-optimum -165.947368 --solver-arg=-V
              --require "^ +cold: [0-9]+ offered, [1-9][0-9]* answered, 0 unanswered")
    set_tests_properties(beers_lp_cold_solves_miblp_20_15_50_0110_10_10_mip-lp
      PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")  # internal relaxation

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
        _beers_test(beers_lp_builtin_simplex_${_split_name} "${_split_path}" 60
                  "_${_split_relax}"
                  --relaxation ${_split_relax} --threads 1 --require-optimal
                  --solver-arg=-V
                  --require "^ +built-in simplex: 0 solves, 0 it$")
        _beers_test(beers_lp_builtin_simplex_${_split_name} "${_split_path}" 60
                  "_${_split_relax}_simplex_highs"
                  --relaxation ${_split_relax} --threads 1 --require-optimal
                  --solver-arg=-V
                  --solver-arg=--simplex --solver-arg=highs
                  --forbid "^  LP routes ")
        if(_split_relax STREQUAL "mip-lp")  # internal relaxation
          set_tests_properties(
            beers_lp_builtin_simplex_${_split_name}_mip-lp
            beers_lp_builtin_simplex_${_split_name}_mip-lp_simplex_highs
            PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")
        endif()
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
        _beers_test(beers_lp_builtin_simplex_${_split_name} "${_split_path}" 60
                  "_${_split_relax}_j2"
                  --relaxation ${_split_relax} --threads 2 --require-optimal
                  --solver-arg=-V
                  --require "^ +built-in simplex: 0 solves, 0 it$")
        if(_split_relax STREQUAL "mip-lp")  # internal relaxation
          set_tests_properties(beers_lp_builtin_simplex_${_split_name}_mip-lp_j2
            PROPERTIES ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")
        endif()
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
    _beers_test(beers_OR10x100-0.50_10.dat-50 "benchmark-interdiction/OR10x100-0.50_10.dat-50" 30
              "_race_gates_j2"
              --threads 2 --solver-arg=-V
              --require "^[[]root-race[]] first LP: racing [(]2 threads[)]$"
              --require "^[[]root-race[]] first LP: (dual simplex finished inside the |lane .*<- winner$)"
              --require "(?s)^Beers (?!.*^[[]sd-root-agg[]] EF (cold solve|solve from))|^[[]root-race[]] EF: racing [(]2 threads[)]$"
              --require "(?s)^Beers (?!.*^[[]sd-root-agg[]] EF (cold solve|solve from))|^[[]root-race[]] EF: (dual simplex finished inside the |(?-s:lane .*<- winner)$)"
              --forbid  "^[[]root-race[]] EF: not racing"
              --require "(?s)^Beers (?!.*SD root block .*aggregated row derived)|^[[]root-race[]] racing the root LP [(]warm from the first LP's basis, 2 threads[)]$"
              --require "(?s)^Beers (?!.*SD root block .*aggregated row derived)|^[[]root-race[]] (dual simplex finished inside the |(?-s:lane .*<- winner)$)")
    _beers_test(beers_bmilplib_110_10 "benchmark-mixed-integer/bmilplib_110_10" 30
              "_race_gates_no_row_j2"
              --threads 2 --solver-arg=-V
              --require "^[[]root-race[]] first LP: racing [(]2 threads[)]$"
              --require "^[[]root-race[]] not racing: root is the first LP [(]no row after it[)]"
              --forbid  "^[[]root-race[]] racing the root LP")
    _beers_test(beers_OR10x100-0.50_10.dat-50 "benchmark-interdiction/OR10x100-0.50_10.dat-50" 30
              "_race_gates_ipm_j2"
              --threads 2 --solver-arg=-V
              --solver-arg=-o --solver-arg=mip_lp_solver=ipm
              --require "^[[]root-race[]] first LP: not racing: IPM requested via mip_lp_solver$"
              --require "^[[]root-race[]] EF: not racing: IPM requested via mip_lp_solver$"
              --require "^[[]root-race[]] not racing: IPM requested via mip_lp_solver"
              --forbid  "^[[]root-race[]] (first LP: |EF: )?racing")
  endif()
  # The race on an LP object of its own with a grace of 0, so the lanes
  # start deterministically: a lane's win installs its basis on the
  # caller's LP (optimal, valid basis, the dual's work credited), and a
  # dual that reaches its optimum after a lane's win keeps its answer.
  add_executable(beers-test-root-race TestRootRace.cpp)
  target_link_libraries(beers-test-root-race PRIVATE beers::beers)
  target_compile_features(beers-test-root-race PRIVATE cxx_std_17)
  set_target_properties(beers-test-root-race PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_root_race COMMAND beers-test-root-race)

  if(TARGET beers)
    # The integer-tree route (check_mip_trees.py): the run must prove the
    # optimum and its LP routes block must have a mip row with answered node
    # LPs.
    # interdiction55-10 under -r mip-lp branches on its binary leader with
    # strong-branching trials; bmilplib_110_10 under -r mip-lp restarts twice
    # (the main tree's workspace is reloaded after each restart);
    # tree-25_1-3-3_001 (binarized leader, exact rows) runs RINS / RENS
    # sub-MIPs whose trees take the route; rndgraph-25_1-3-3_002 the same at
    # three threads in wall-clock mode, sub-MIPs on worker threads.
    add_test(NAME beers_lp_mip_trees_interdiction55-10
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_mip_trees.py"
              --solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/interdiction55-10"
              -r mip-lp --time-limit 60 --trials ${BEERS_MIPLP_TREE_HEUR_OFF_O})
    add_test(NAME beers_lp_mip_trees_restart_bmilplib_110_10
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_mip_trees.py"
              --solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
              -r mip-lp --time-limit 60 --trials --restart)
    add_test(NAME beers_lp_mip_trees_submip_tree-25_1-3-3_001
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_mip_trees.py"
              --solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/tree-25_1-3-3_001"
              --time-limit 60 --submip --trials)
    _beers_add_test(NAME beers_lp_mip_trees_j3_rndgraph-25_1-3-3_002
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_mip_trees.py"
              --solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/rndgraph-25_1-3-3_002"
              --time-limit 60 --threads 3 --submip)
    set_tests_properties(beers_lp_mip_trees_interdiction55-10
      beers_lp_mip_trees_restart_bmilplib_110_10
      beers_lp_mip_trees_submip_tree-25_1-3-3_001
      beers_lp_mip_trees_j3_rndgraph-25_1-3-3_002 PROPERTIES TIMEOUT 400)

    # The dive route (check_dives.py): the run must prove the optimum and its
    # LP routes block must have a dive row with answered node LPs.  bmilplib_110_10 and
    # bmilplib_410_8 run the complementarity neighbourhood search at the
    # root: its node LPs carry the search's work deadline, and its LP copies
    # take the engine's table of the root LP from the shared slot;
    # bmilplib_110_10 under -r mip-lp runs the same search on a model with
    # integer columns; rndgraph-25_1-3-3_002 (binarized leader, exact rows)
    # runs the dives of the stock neighbourhood heuristics, at three threads
    # in wall-clock mode on worker threads with their own LP copies.
    add_test(NAME beers_lp_dives_bmilplib_110_10
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_dives.py"
              --solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
              --time-limit 60 --work-limited --shared)
    add_test(NAME beers_lp_dives_bmilplib_410_8
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_dives.py"
              --solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_410_8"
              --time-limit 60 --work-limited --shared)
    add_test(NAME beers_lp_dives_miplp_bmilplib_110_10
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_dives.py"
              --solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
              -r mip-lp --time-limit 60 --work-limited)
    _beers_add_test(NAME beers_lp_dives_j3_rndgraph-25_1-3-3_002
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_dives.py"
              --solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/rndgraph-25_1-3-3_002"
              --time-limit 60 --threads 3)
    set_tests_properties(beers_lp_dives_bmilplib_110_10
      beers_lp_dives_bmilplib_410_8
      beers_lp_dives_miplp_bmilplib_110_10
      beers_lp_dives_j3_rndgraph-25_1-3-3_002 PROPERTIES TIMEOUT 400)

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
    add_test(NAME beers_lp_padm_blocks_rndgraph-50_1-3-3_012
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_padm_blocks.py"
              --solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/rndgraph-50_1-3-3_012"
              --time-limit 60)
    set_tests_properties(beers_lp_padm_blocks_rndgraph-50_1-3-3_012
      PROPERTIES TIMEOUT 400)

    # M11c: the route's base re-solve (rebase) keeps its progress across a
    # capped-out solve.  Without it interKP-400-100-4-3 re-solved the base
    # 474 times at the 200-iteration cap, every side then capped out too and
    # the probe decided 1 side instead of 224 (tree 333 -> 445 nodes, 2.6x
    # wall).  Proven optimum, and the probe must still decide (at least) a
    # three-digit number of sides on the engine route.
    _beers_test(beers_lp_probe_rebase_interKP-400-100-4-3
              "benchmark-interdiction/interKP-400-100-4-3" 60 ""
              --require-optimal
              --require "Compl. probe +[1-9][0-9][0-9]+ sides decided"
              --require "BEERS_LP_NODE_PROBE level=0 solves=[1-9][0-9]* shaped=[1-9][0-9]* accepted=[1-9]")
    set_tests_properties(beers_lp_probe_rebase_interKP-400-100-4-3 PROPERTIES
      ENVIRONMENT "BEERS_LP_NODE_LP_REPORT=1")

    # The probe route keeps the fixings of informative idle batches: the
    # value gate counts propagation refutations and decision cascades as
    # information (without that rule h80x6320d's decided sides fell from 4294
    # to 867, 4292 of them propagation refutations).  The probe must decide
    # a four-digit number of sides at the root (its budget does not depend
    # on -t); the run goes on to the node limit, about the tree a 12 s run
    # explores on an idle core (990 nodes), so the driver's bound checks
    # cover that tree.  -t 300 only guards against a hang.
    _beers_test(beers_lp_probe_keeps_idle_fixings_h80x6320d
              "benchmark-mixed-integer/h80x6320d_0_100" 300 ""
              --solver-arg=-o --solver-arg=mip_max_nodes=900
              --require "Compl. probe +[1-9][0-9][0-9][0-9]+ sides decided")

    # The probe route's decision-value gate.  The base re-solves after
    # decisions must hand out verdicts (moving batches > 0) and the gate must
    # keep a productive pass's fixings on interKP-400-100-4-3.
    _beers_test(beers_lp_probe_value_gate_interKP-400-100-4-3
              "benchmark-interdiction/interKP-400-100-4-3" 60 ""
              --require-optimal
              --require "Compl. probe +[1-9][0-9][0-9]+ sides decided"
              --require "value-gate=5 idle/moving batches=[0-9]+/[1-9][0-9]*")
    set_tests_properties(beers_lp_probe_value_gate_interKP-400-100-4-3 PROPERTIES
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
    _beers_test(beers_lp_probe_value_gate_ns1688347
              "benchmark-pure-integer/ns1688347_0_100" 60 ""
              --require-optimal
              --require "value-gate=5 idle/moving batches=[1-9][0-9]*/0 ")
    set_tests_properties(beers_lp_probe_value_gate_ns1688347 PROPERTIES
      ENVIRONMENT "BEERS_PROBE_TRACE=1")
  endif()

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
  if(TARGET beers)
    add_test(NAME beers_lp_probe_capout_missrun_neos-1337307
      COMMAND ${Python3_EXECUTABLE} "${BEERS_SCRIPT}"
              --kkt-solver     "$<TARGET_FILE:beers>"
              --instance       "${_beers_neos5050}"
              --solver-backend highs
              --time-limit     60
              --relaxation     lp-lp
              --require-optimal
              --solver-arg=-o --solver-arg=bilevel_node_lp_cold_solves=off
              --require "LP paused again for [0-9]+ evals after a converged miss"
              --require "Compl. probe +[1-9][0-9]* sides? decided")
    set_tests_properties(beers_lp_probe_capout_missrun_neos-1337307 PROPERTIES
      ENVIRONMENT "BEERS_PROBE_TRACE=1;BEERS_LP_PERTURB_MAX_ROWS=10000")
  endif()

  # Brute force (brief Section 6, test 2): small hand-built synthetic
  # instance (n<=15), enumerate every binary leader assignment, and check
  # the real B&C solver (both sd_cut and the exact bilevel_sd_exact_row row)
  # reproduces the enumerated optimum. Soundness guard
  # only -- baseline already solves this instance at 0 nodes, so it cannot
  # show the feature helping; see TestSdBruteForce.cpp's SCOPE note and the
  # instance derivation.
  # Cut-validity acceptance test (review backlog par.8's top item): construct
  # verified bilevel-feasible points of the KKT model, run the solver with
  # the per-cut checker (BEERS_COMPL_CUT_CHECK_SOL) armed on each, assert
  # cuts were generated (vacuity guard via the checker's own tally) and none
  # violated.  miblp_20_20_50_0110_15_5: complementarity cuts fire reliably
  # at the root there under -p off, and the instance is seconds-fast.
  add_executable(beers-test-cut-validity TestCutValidity.cpp)
  target_link_libraries(beers-test-cut-validity PRIVATE beers::beers)
  target_compile_features(beers-test-cut-validity PRIVATE cxx_std_17)
  set_target_properties(beers-test-cut-validity PROPERTIES UNITY_BUILD OFF)
  # Each arm writes cutcheck_opt.txt and cutcheck_point_<k>.txt into its
  # working directory and hands them to the solver, so each arm has its own.
  foreach(_arm beers_unit_cut_validity beers_unit_cut_validity_rowpair)
    file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${_arm}")
  endforeach()
  if(TARGET beers)
    add_test(
      NAME beers_unit_cut_validity
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/beers_unit_cut_validity"
      COMMAND beers-test-cut-validity
              "${BEERS_INSTANCE_ROOT}/benchmark-pure-integer/miblp_20_20_50_0110_15_5"
              "$<TARGET_FILE:beers>"
              "${CMAKE_CURRENT_SOURCE_DIR}/reference_optima.txt"
    )
    # Second arm on a row-pair-heavy mixed-integer instance, so the row-pair
    # cut lanes get their own vacuity-guarded run (miblp above is the
    # column-pair-dominated shape).
    add_test(
      NAME beers_unit_cut_validity_rowpair
      WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/beers_unit_cut_validity_rowpair"
      COMMAND beers-test-cut-validity
              "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
              "$<TARGET_FILE:beers>"
              "${CMAKE_CURRENT_SOURCE_DIR}/reference_optima.txt"
    )
  endif()

  add_executable(beers-test-sd-bruteforce TestSdBruteForce.cpp)
  target_link_libraries(beers-test-sd-bruteforce PRIVATE beers::beers)
  target_compile_features(beers-test-sd-bruteforce PRIVATE cxx_std_17)
  set_target_properties(beers-test-sd-bruteforce PROPERTIES UNITY_BUILD OFF)
  if(TARGET beers)
    add_test(
      NAME beers_unit_sd_bruteforce
      COMMAND beers-test-sd-bruteforce
              "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdbrute"
              "$<TARGET_FILE:beers>"
    )
    # Same instance with the leader declared CONTINUOUS in the MPS: the
    # certificate gating bilevel_sd_exact_row is purely structural (declared types in
    # data_ are meaningless under -r lp-lp), so it must fire here too -- this
    # guards against reintroducing a declared-type check.
    add_test(
      NAME beers_unit_sd_bruteforce_cont
      COMMAND beers-test-sd-bruteforce
              "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdbrute_cont"
              "$<TARGET_FILE:beers>"
    )
    # Continuous leader + a SECOND, nested integer budget row (sum y <= 2
    # beside sum y <= 1): laminar unit rows with integral rhs keep the
    # leader polytope integral, so the certificate must STILL fire -- this
    # pins the laminar generalization against regressing to a blunt
    # "exactly one UL row" refusal.
    add_test(
      NAME beers_unit_sd_bruteforce_twobud
      COMMAND beers-test-sd-bruteforce
              "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdbrute_twobud"
              "$<TARGET_FILE:beers>"
    )
  endif()

  # Negative twins (TestSdCertRefusal.cpp): three near-miss variants of
  # synth_sdbrute_cont, each violating one leg of the box+integral-
  # cardinality claim, must make leader_binarization_certified() REFUSE and
  # the solver reproduce the true (fractional-leader) LP-LP optimum. Each
  # variant produced a wrong proven-"Optimal" or a false "Infeasible" when
  # the certificate lacked its guard.
  add_executable(beers-test-sd-cert-refusal TestSdCertRefusal.cpp)
  target_compile_features(beers-test-sd-cert-refusal PRIVATE cxx_std_17)
  set_target_properties(beers-test-sd-cert-refusal PROPERTIES UNITY_BUILD OFF)
  if(TARGET beers)
    add_test(
      NAME beers_unit_sd_cert_refusal_ulrow
      COMMAND beers-test-sd-cert-refusal
              "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdcert_ulrow"
              "$<TARGET_FILE:beers>" "2.5"
    )
    add_test(
      NAME beers_unit_sd_cert_refusal_fracphi
      COMMAND beers-test-sd-cert-refusal
              "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdcert_fracphi"
              "$<TARGET_FILE:beers>" "2.5"
    )
    add_test(
      NAME beers_unit_sd_cert_refusal_lbbox
      COMMAND beers-test-sd-cert-refusal
              "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdcert_lbbox"
              "$<TARGET_FILE:beers>" "2.0"
    )
    # mixrow / nonlam pin the two f18d506ec refusal legs no other test
    # exercises: a UL row mixing a pure-leader column with a linking var
    # (only-linking-vars leg), and overlapping non-nested supports
    # {Y1,Y2} / {Y2,Y3} with integer rhs (laminarity leg -- an interval
    # structure that happens to be TU, so refusal is conservative and both
    # arms agree on the same optimum of 1).
    add_test(
      NAME beers_unit_sd_cert_refusal_mixrow
      COMMAND beers-test-sd-cert-refusal
              "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdcert_mixrow"
              "$<TARGET_FILE:beers>" "1.0"
    )
    add_test(
      NAME beers_unit_sd_cert_refusal_nonlam
      COMMAND beers-test-sd-cert-refusal
              "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdcert_nonlam"
              "$<TARGET_FILE:beers>" "1.0"
    )
  endif()

  # ---------------------------------------------------------------------------
  # Root SD aggregation: the PERMANENT-row delivery contract
  # (TestSdRootAggDelivery.cpp).  synth_nolink's lower level has no row
  # mentioning a leader variable, so setup_sd_aggregate_root_template
  # installs a template with a full base form and ZERO links -- the
  # degenerate-linear delivery branch of SdRootAggregate, which no
  # curated instance reaches.  That branch used to set its one-shot latch and
  # log a successful append without checking addRow's return, while being fed
  # an UNMAPPED (original-KKT-space) template, because remapSdTemplate was
  # gated on the template having links.  The test asserts the claim matches
  # the model: rows(append on) == rows(append off) + rows claimed.
  add_executable(beers-test-sd-rootagg-delivery TestSdRootAggDelivery.cpp)
  target_compile_features(beers-test-sd-rootagg-delivery PRIVATE cxx_std_17)
  set_target_properties(beers-test-sd-rootagg-delivery PROPERTIES UNITY_BUILD OFF)
  if(TARGET beers)
    add_test(
      NAME beers_unit_sd_rootagg_delivery
      COMMAND beers-test-sd-rootagg-delivery
              "${BEERS_INSTANCE_ROOT}/synthetic/synth_nolink"
              "$<TARGET_FILE:beers>" "-1.0"
    )
  endif()
  # The closed-form row of a block with one facet per link of different
  # families (no corner row covers the links): it must equal the extended
  # formulation's projection (TestSdSingleFacetProjection.cpp, a hand-made
  # block; no instance in this directory has mixed single facets).
  add_executable(beers-test-sd-single-facet-projection
    TestSdSingleFacetProjection.cpp)
  target_link_libraries(beers-test-sd-single-facet-projection PRIVATE
    beers::beers)
  target_compile_features(beers-test-sd-single-facet-projection PRIVATE
    cxx_std_17)
  set_target_properties(beers-test-sd-single-facet-projection PROPERTIES
    UNITY_BUILD OFF)
  add_test(NAME beers_unit_sd_single_facet_projection
    COMMAND beers-test-sd-single-facet-projection)
  # Right-hand sides summed from large bound products (the strong-duality
  # aggregation and the single-facet projection) are rounded once, down for
  # a >= row: at or below the exact sum, and the largest such double
  # (TestCutRhsRounding.cpp, hand-made rows on sides of 1e10 to 1e16).
  # Coefficients that are not doubles are paid for on the side over the
  # column box, rounded the other way where the paying bound is infinite,
  # and leave no row on a free column; the closed-form dual bound is at or
  # above its exact quotient.
  add_executable(beers-test-cut-rhs-rounding TestCutRhsRounding.cpp)
  target_link_libraries(beers-test-cut-rhs-rounding PRIVATE
    beers::beers)
  target_compile_features(beers-test-cut-rhs-rounding PRIVATE cxx_std_17)
  set_target_properties(beers-test-cut-rhs-rounding PROPERTIES
    UNITY_BUILD OFF)
  add_test(NAME beers_unit_cut_rhs_rounding
    COMMAND beers-test-cut-rhs-rounding)
  # A strong-duality link form that presolve composes into coefficients
  # that are not doubles: the template keeps the link in double-double, and
  # the corner rows built from it are implied by their exact rows over the
  # column box (TestSdLinkFormRemap.cpp, a constructed model).
  add_executable(beers-test-sd-link-form-remap TestSdLinkFormRemap.cpp)
  target_link_libraries(beers-test-sd-link-form-remap PRIVATE
    beers::beers)
  target_compile_features(beers-test-sd-link-form-remap PRIVATE cxx_std_17)
  set_target_properties(beers-test-sd-link-form-remap PROPERTIES
    UNITY_BUILD OFF)
  add_test(NAME beers_unit_sd_link_form_remap
    COMMAND beers-test-sd-link-form-remap)
  if(TARGET beers)
    # End-to-end twin: the same instance through the ordinary reference-optimum
    # driver.  Catches a wrong optimum / false Infeasible from a row delivered
    # onto the wrong columns, which is the in-range variant of the same defect.
    add_beers_test(beers_synth_nolink "synthetic/synth_nolink" 30)

    # Joint validity of the representative dual bounds (#182,
    # docs/sd_capacity_bound.md): a gated network with weights 1-3 where the
    # exact SD rows, the reachability bound, the closed form (2 rows), the C1.d
    # pins (7) and the lazy capacity cuts all fire on one model.  Optimum 0.5
    # by brute force over every leader point.  The _capcuts case requires that
    # capacity cuts are separated at all.  The _capmut0.1 control scales
    # the capacity bound to a tenth (BEERS_SD_CAPBOUND_MUT, deliberately
    # unsound) and must exit 0 with the proven but wrong optimum 1, so the
    # case actually reaches the capacity cut.  It asserts that value rather
    # than WILL_FAIL, so a crash or a script error does not pass as the
    # expected failure.
    # The control is deterministic, but it is ONE instance: a wrong cut shows
    # only when it removes the optimum before an incumbent holds it.  On this
    # instance the factors 0.2, 0.1 and 0.05 give 1 and 0.25 and above give
    # the correct 0.5.  A change of the incumbent's timing can move that
    # threshold; the control then fails (red), it does not pass silently.
    # The broad instrument for the cut's validity is the brute-force panel of
    # gated networks (docs/sd_capacity_bound.md, "Evidence"): under the factor
    # 0.5 it returned a wrong optimum on 23 of 164 instances with the
    # heuristics on and on 10 of 164 with them off.
    add_beers_test(beers_synth_sdjoint "synthetic/synth_sdjoint" 30)
    _beers_test(beers_synth_sdjoint "synthetic/synth_sdjoint" 30 "_capcuts"
                --require-optimal --reference-optimum 0.5
                --require "^ +[1-9][0-9]* SD capacity bound [(]")
    _beers_test(beers_synth_sdjoint "synthetic/synth_sdjoint" 30 "_capmut0.1"
                --require-optimal --expect-exit 0
                --reference-optimum 1)
    set_tests_properties(
      beers_synth_sdjoint_capmut0.1
      PROPERTIES ENVIRONMENT "BEERS_SD_CAPBOUND_MUT=0.1")
  endif()

  # ---------------------------------------------------------------------------
  # Regression: SD-bounding flags pinned OFF => the pre-SD behavior stays
  # reproducible across the existing vendored instance subset (no new
  # instances needed). NOT the defaults (bilevel_sd_exact_row defaults ON): this
  # guards the =0 escape hatch, so a change to the flag-off path cannot
  # slip through while attention is on the flag-on path.
  # ---------------------------------------------------------------------------
  macro(add_beers_test_sdoff TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _beers_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "_sdoff"
              --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off)
  endmacro()
  if(TARGET beers)
    add_beers_test_sdoff(beers_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
    add_beers_test_sdoff(beers_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
    add_beers_test_sdoff(beers_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)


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
    add_beers_test(beers_general20-20-10-20-20-4_rootprimal
                 "benchmark-interdiction/general20-20-10-20-20-4" 60)
    add_test(
      NAME beers_rootprimal_alive
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_primal.py"
              --kkt-solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
              --expect-tag "[dvs-rootlp]" --expect-tag "[clns]"
              --root-opt -201.5135135 --repeat 2
    )
    set_tests_properties(beers_rootprimal_alive
      PROPERTIES ENVIRONMENT "BEERS_ROOT_PRIMAL_LOG=1")
    _beers_test(beers_rootprimal_off
              "benchmark-interdiction/general20-20-10-20-20-4" 30 ""
              --threads 1
              --solver-arg=-o --solver-arg=bilevel_dvs_seeded=off
              --solver-arg=-o --solver-arg=bilevel_dvs_root_lp=off
              --solver-arg=-o --solver-arg=bilevel_dvs_no_point=off
              --solver-arg=-o --solver-arg=bilevel_clns=off
              --solver-arg=-o --solver-arg=bilevel_root_dual_overlay=off
              --expect-exit 0
              --require "Status +Optimal"
              --forbid  "[[](dvs|clns|root-overlay|root-stack)")
    set_tests_properties(beers_rootprimal_off PROPERTIES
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
    add_test(
      NAME beers_dvs_nopoint_repro
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_primal.py"
              --kkt-solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-pure-integer/mine-90-10_50_50"
              --time-limit 12 --expect-exit 2 --expect-tag "[dvs-nopoint]"
              --repeat 4
    )
    set_tests_properties(beers_dvs_nopoint_repro
      PROPERTIES ENVIRONMENT "BEERS_ROOT_PRIMAL_LOG=1;BEERS_DVS_TIME=0.005")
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
    add_test(
      NAME beers_leader_lift_root
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_primal.py"
              --kkt-solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/satellites1-25_0_100"
              --expect-tag "[leader-lift]" --root-opt -20
              --expect-line "^ +\\* Completion \\(lift\\) "
              "--solver-arg=-o" "--solver-arg=bilevel_rounding=off"
    )
    set_tests_properties(beers_leader_lift_root
      PROPERTIES ENVIRONMENT "BEERS_ROOT_PRIMAL_LOG=1")
    # The same instance under the literature preset, where PADM is the only
    # root heuristic (docs/heuristics.md, "Leader-lifted second seed"): PADM
    # from the root point finds nothing, PADM from the lifted point reaches
    # -20, and the solve closes at the root.  Without the lifted PADM run the
    # solve does not finish within the limit.  PADM's budget is set in ticks
    # (BEERS_DETERMINISTIC=1, the default, set here so that the case does not
    # depend on the machine's load).  About 5 s.
    add_test(
      NAME beers_leader_lift_root_padm
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_primal.py"
              --kkt-solver "$<TARGET_FILE:beers>"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/satellites1-25_0_100"
              --time-limit 60
              --expect-tag "[leader-lift]" --root-opt -20
              --expect-line "^ +\\* PADM \\(lift\\) "
              "--solver-arg=--preset" "--solver-arg=literature"
    )
    set_tests_properties(beers_leader_lift_root_padm
      PROPERTIES ENVIRONMENT "BEERS_ROOT_PRIMAL_LOG=1;BEERS_DETERMINISTIC=1")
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
    add_test(NAME beers_node_padm_work_budget
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
        budget "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
    add_test(NAME beers_node_padm_load_independent
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
        load "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
    # PADM's one work measure, update + build/64 + 0.25 x scan entries
    # (PRICE/CHUZC/CHUZR), read by the clamp callback and charged by
    # synthetic_ticks() alike (docs/determinism.md, "PADM work measure"):
    #  * work_measure: deterministic, node PADM at every node; every traced
    #    block solve obeys the formula, callback and charge agree, and an
    #    INVERT-bound solve occurs.
    #  * work_wall: wall mode with and without an incumbent; no tick clamp,
    #    the same measure, and per-call wall limits on the persistent models.
    add_test(NAME beers_padm_work_measure
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
        measure "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
    # mod010-0.500000's wide 1st PADM block: pricing-dominated solves are
    # charged their PRICE/CHUZC/CHUZR work, and a clamp between the factor
    # work and the full work stops the root 1st block.
    add_test(NAME beers_padm_scan_work
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
        scan "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
    add_test(NAME beers_padm_work_wall
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
        wall "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
    # The serial root PADM tick-clamps every block solve at 1x the remaining
    # budget under BEERS_DETERMINISTIC (docs/determinism.md, "Root-PADM work
    # budget"), and a stalled run stops at the penalty stall
    # (docs/heuristics.md, "PADM penalty stall"): on neos-1337307_0_100 seed 1
    # (Linux x86-64) the 1st block re-solve after the jump to the maximum
    # penalty ran to the -t deadline before.  Every root run must end within
    # one block-solve step of its tick limit, the stalled attempt far below
    # it, the alternate-seed run must find its point, and at a tiny policy
    # rate the clamp must stop a run on its ticks.
    add_test(NAME beers_padm_root_work_budget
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
      add_test(NAME "beers_policy_gate_${_mode}"
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_policy_gates.py"
          ${_mode} "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
      set_tests_properties("beers_policy_gate_${_mode}" PROPERTIES TIMEOUT 300)
    endforeach()
  endif()

  # ---------------------------------------------------------------------------
  # User-defined bilevel heuristics (beers/core/bilevel_heuristic.h,
  # Solver::add_heuristic; design record
  # beers/docs/internal/user_heuristics_plan.md).  TestUserHeuristics.cpp runs
  # each case's solve in a child process and asserts on what its heuristics
  # observed AND on the log (table row order, injection star, Src letter).
  # ---------------------------------------------------------------------------
  add_executable(beers-test-user-heur TestUserHeuristics.cpp)
  target_compile_features(beers-test-user-heur PRIVATE cxx_std_17)
  set_target_properties(beers-test-user-heur PROPERTIES UNITY_BUILD OFF)
  # The test starts std::threads itself; see unit_tests in ../CMakeLists.txt.
  find_package(Threads REQUIRED)
  target_link_libraries(beers-test-user-heur PRIVATE beers::beers
    Threads::Threads)
  set(BEERS_UH_GEN "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4")
  set(BEERS_UH_HP1 "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100")
  # the completion is bilevel feasible at the root LP leader here, and the
  # root incumbent survives to the first tree-table row (its Src letter)
  set(BEERS_UH_MIBLP "${BEERS_INSTANCE_ROOT}/benchmark-pure-integer/miblp_20_20_50_0110_15_5")
  macro(add_beers_user_heur CASE INSTANCE)
    add_test(NAME beers_user_heur_${CASE}
             COMMAND beers-test-user-heur ${CASE} "${INSTANCE}"
                     "$<TARGET_FILE:beers>")
  endmacro()
  if(TARGET beers)
    # (hp1.dat-100: the alternate-seed pass needs an appended aggregated SD
    # row, which general20-20-10-20-20-4, a single surviving facet type, no
    # longer gets)
    add_beers_user_heur(order   "${BEERS_UH_HP1}")   # registrations, kFirst vs kLast
    add_beers_user_heur(node    "${BEERS_UH_GEN}")   # kNode dispatch, freq, depth
    add_beers_user_heur(sepa    "${BEERS_UH_GEN}")   # kRootSepaRound + its pool
    add_beers_user_heur(rootdone "${BEERS_UH_GEN}")  # kRootDone second pass
    add_beers_user_heur(nodeaccept "${BEERS_UH_MIBLP}") # node kAccepted + re-arm
    add_beers_user_heur(bogus   "${BEERS_UH_GEN}")   # rejected point moves nothing
    add_beers_user_heur(det     "${BEERS_UH_MIBLP}") # tick-budgeted services: load-independent
    add_beers_user_heur(flooddet "${BEERS_UH_HP1}")  # det mode: per-call certification limit
    add_beers_user_heur(primal  "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/tree-25_1-3-3_001") # dual completion on an SD-exact model
    add_beers_user_heur(primaldeadline "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction/tree-25_1-3-3_001") # completion refused past -t
    add_beers_user_heur(respopt "${BEERS_UH_GEN}")  # kOk responses = follower optimum (independent LP)
    add_test(NAME beers_user_heur_respopt_hp1
             COMMAND beers-test-user-heur respopt "${BEERS_UH_HP1}"
                     "$<TARGET_FILE:beers>")
    add_beers_user_heur(response "${BEERS_INSTANCE_ROOT}/synthetic/synth_uh_response") # constant + seed
    add_beers_user_heur(nodebudget "${BEERS_UH_MIBLP}") # node certifications charged
    add_beers_user_heur(flood   "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_410_8") # bounded certification
    add_beers_user_heur(nodepub "${BEERS_UH_GEN}")   # user-owned node cadence
    add_beers_user_heur(nodeindep "${BEERS_UH_GEN}") # own budget past the kill switch
    set_tests_properties(beers_user_heur_nodeindep PROPERTIES
      ENVIRONMENT "BEERS_NODE_HEUR_DRY_MAX=1")
    add_beers_user_heur(cap     "${BEERS_UH_GEN}")   # per-call cap, should_stop
    add_beers_user_heur(throw   "${BEERS_UH_GEN}")   # isolation + disable
    add_beers_user_heur(accept  "${BEERS_UH_MIBLP}") # injected point, Src letter
    # the same under -r mip-lp, integer leader (issue #104)
    add_beers_user_heur(accept_miplp "${BEERS_UH_MIBLP}")
    set_tests_properties(beers_user_heur_accept_miplp PROPERTIES
      ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")
    add_beers_user_heur(reject  "${BEERS_UH_GEN}")   # not follower-optimal -> refused
    add_beers_user_heur(invalid "${BEERS_UH_GEN}")   # sizes / NaN -> kInvalid
    # The det case and beers_node_padm_load_independent load every CPU the
    # process may use with busy threads.  RUN_SERIAL: ctest runs each of them
    # alone, so no test that asserts a wall-clock budget runs beside the load.
    set_tests_properties(beers_user_heur_det beers_node_padm_load_independent
      PROPERTIES RUN_SERIAL TRUE)
    # The cases that assert wall-clock budgets also keep off each other.
    set_tests_properties(beers_user_heur_cap beers_user_heur_flood
      beers_user_heur_flooddet beers_user_heur_nodepub beers_user_heur_sepa
      beers_user_heur_throw
      PROPERTIES RESOURCE_LOCK beers_user_heur_cpu)
    # beers_dvs_nopoint_repro expects the root to prove infeasibility inside
    # its 12 s wall limit, and its cap is sized from that limit, so it runs
    # alone as well.
    if(TEST beers_dvs_nopoint_repro)
      set_tests_properties(beers_dvs_nopoint_repro
        PROPERTIES RUN_SERIAL TRUE)
    endif()
    # Default portfolio unchanged: no-op registrations leave the built-in log
    # (everything but timings and the user rows) identical to beers's.
    add_test(NAME beers_user_heur_portfolio_general20
             COMMAND beers-test-user-heur portfolio "${BEERS_UH_GEN}"
                     "$<TARGET_FILE:beers>")
    add_test(NAME beers_user_heur_portfolio_hp1
             COMMAND beers-test-user-heur portfolio "${BEERS_UH_HP1}"
                     "$<TARGET_FILE:beers>")
  endif()
  # Options::builtin_root_heuristics(false) (--no-builtin-root-heur): the
  # reference optima still, with no built-in root engine in the table.
  macro(add_beers_test_nobuiltin TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _beers_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "_nobuiltin"
              --solver-arg=--no-builtin-root-heur
              --require "^  Root heuristics +built-in off"
              --forbid  "^  [ *] (Completion|Polish|PADM|DVS|CLNS)(?! [(]nodes[)])")
  endmacro()
  if(TARGET beers)
    add_beers_test_nobuiltin(beers_user_heur_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
    add_beers_test_nobuiltin(beers_user_heur_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"       60)
    add_beers_test_nobuiltin(beers_user_heur_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)
    # here also: node PADM is NOT a root heuristic and must still run (it
    # builds its instance lazily); warm-up 0 so it fires on this short solve
    _beers_test(beers_user_heur_general20-20-10-20-20-4
              "benchmark-interdiction/general20-20-10-20-20-4" 60 "_nobuiltin"
              --solver-arg=--no-builtin-root-heur
              --require "^  Root heuristics +built-in off"
              --solver-arg=-V
              --require "^ +PADM [(]nodes[)] +[1-9]"
              --forbid  "^  [ *] (Completion|Polish|PADM|DVS|CLNS)(?! [(]nodes[)])")
    set_tests_properties(beers_user_heur_general20-20-10-20-20-4_nobuiltin
      PROPERTIES ENVIRONMENT "BEERS_NODE_HEUR_START=0")
    add_beers_test_nobuiltin(beers_user_heur_bmilplib_110_10   "benchmark-mixed-integer/bmilplib_110_10"  30)
    add_beers_test_nobuiltin(beers_user_heur_miblp_20_20_50_0110_15_5
                           "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 60)
  endif()
  # The standalone example (beers/examples/bilevel_user_heuristic.cpp), when built.
  if(TARGET bilevel_user_heuristic)
    # check_command.py: the pattern and exit code 0.  The example exits 0
    # only on a proof of optimality, which hp1 reaches at the root at one
    # thread; the time limit of 300 s only guards against a hang.
    add_test(NAME beers_user_heur_example
             COMMAND ${Python3_EXECUTABLE} "${BEERS_CHECK_COMMAND}"
                     --require "leader-bound-walk: [1-9][0-9]* call" --
                     $<TARGET_FILE:bilevel_user_heuristic> "${BEERS_UH_HP1}" 300)
    add_test(NAME beers_user_heur_example_nobuiltin
             COMMAND ${Python3_EXECUTABLE} "${BEERS_CHECK_COMMAND}"
                     --require "status Optimal, objective -201[.]51" --
                     $<TARGET_FILE:bilevel_user_heuristic> "${BEERS_UH_GEN}" 60
                     --no-builtin)
  endif()
  # The installed package: install this build into a fresh prefix, check
  # that every include of an installed header resolves in the install tree,
  # and build and run the example against it through find_package(beers)
  # (check_install_consumer.cmake).
  add_test(NAME beers_install_consumer
           COMMAND ${CMAKE_COMMAND}
             "-DBUILD_DIR=${PROJECT_BINARY_DIR}"
             "-DSOURCE_DIR=${PROJECT_SOURCE_DIR}"
             "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/install_consumer"
             "-DPYTHON=${Python3_EXECUTABLE}"
             "-DCXX_COMPILER=${CMAKE_CXX_COMPILER}"
             "-DGENERATOR=${CMAKE_GENERATOR}"
             "-DINSTANCE=${BEERS_UH_HP1}"
             -P "${CMAKE_CURRENT_SOURCE_DIR}/check_install_consumer.cmake")
  set_tests_properties(beers_install_consumer PROPERTIES TIMEOUT 600)

  # ComplementarityBranchingPolicy (beers/mip/ComplementarityBranching.h):
  # registry + option resolution, the built-in rules on controlled candidate
  # lists (tie-breaking, tiny products, pseudocost fallback, lambda-cleanup
  # re-rank, leverage promotion), and end-to-end solves of small pair models
  # with policies registered BY NAME through the public API -- an example
  # rule, a recording rule asserting the engine's candidate contract (row
  # pairs, upper-side pairs, the pin flip), and abstaining / out-of-range
  # rules the engine's safety net must absorb.  Catch2, like third_party/highs/check/'s suite.
  # Built-in simplex and HFactor fixes (upstream HiGHS #3353, #3352 + #3354)
  # under bilevel_simplex_solver=highs: dual phase 1 does not use phase 2's
  # free-variable list, and a column's minimum pivot respects the absolute
  # pivot tolerance.
  add_executable(beers-test-builtin-simplex-fixes TestBuiltinSimplexFixes.cpp)
  target_link_libraries(beers-test-builtin-simplex-fixes PRIVATE beers::beers)
  target_compile_features(beers-test-builtin-simplex-fixes PRIVATE cxx_std_17)
  target_compile_definitions(beers-test-builtin-simplex-fixes PRIVATE
    BEERS_ISSUE2300_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-2300.mps")
  set_target_properties(beers-test-builtin-simplex-fixes PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_builtin_simplex_fixes COMMAND beers-test-builtin-simplex-fixes)
  # Presolve robustness fixes (upstream HiGHS #3261, #3270, #3367,
  # #3385, #3392, #3472, #3566, #3580): upstream's regression models
  # must presolve fully, reach the right status and not read stale data.
  add_executable(beers-test-presolve-robustness TestPresolveRobustness.cpp)
  target_link_libraries(beers-test-presolve-robustness PRIVATE beers::beers)
  target_compile_features(beers-test-presolve-robustness PRIVATE cxx_std_17)
  target_compile_definitions(beers-test-presolve-robustness PRIVATE
    BEERS_ISSUE3359_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/3359.mps"
    BEERS_DOMINATED_COLS_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/dominated-cols-container-overflow.mps")
  set_target_properties(beers-test-presolve-robustness PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_presolve_robustness COMMAND beers-test-presolve-robustness)
  # The lambda-probe gates' work unit (HighsDomain::getScanWork)
  add_executable(beers-test-scan-work TestScanWork.cpp)
  target_link_libraries(beers-test-scan-work PRIVATE beers::beers)
  target_compile_features(beers-test-scan-work PRIVATE cxx_std_17)
  set_target_properties(beers-test-scan-work PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_scan_work COMMAND beers-test-scan-work)
  # Search, MIP start and option fixes (upstream HiGHS #3135, #3523, #3492,
  # #3456, #3375, #3428): a feasible start of a model presolve calls
  # infeasible, the start's objective in the presolved model, user
  # solutions compared in the presolved space, analytic-centre fixings from
  # a centred point only, moved options and the transpose of a matrix with
  # spare capacity.
  add_executable(beers-test-search-start-ipx TestSearchStartIpx.cpp)
  target_link_libraries(beers-test-search-start-ipx PRIVATE beers::beers)
  target_compile_features(beers-test-search-start-ipx PRIVATE cxx_std_17)
  target_compile_definitions(beers-test-search-start-ipx PRIVATE
    BEERS_ISSUE3451_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3451.mps")
  set_target_properties(beers-test-search-start-ipx PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_search_start_ipx COMMAND beers-test-search-start-ipx)
  # Tiny coefficients on big domains (upstream HiGHS #3507 with #3223): the
  # LP aggregator drops a term only when it is negligible over the column's
  # global domain; issue-3478.lp had a wrong optimum from invalid cuts.
  add_executable(beers-test-tiny-coefficients TestTinyCoefficients.cpp)
  target_link_libraries(beers-test-tiny-coefficients PRIVATE beers::beers)
  target_compile_features(beers-test-tiny-coefficients PRIVATE cxx_std_17)
  target_compile_definitions(beers-test-tiny-coefficients PRIVATE
    BEERS_ISSUE3478_LP="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3478.lp")
  set_target_properties(beers-test-tiny-coefficients PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_tiny_coefficients COMMAND beers-test-tiny-coefficients)
  # Presolve and postsolve fixes for wrong results (upstream HiGHS #3234,
  # #3260, #3268, #3276, #3285, #3290, #3332, #3411, #3468, #3248, #3313):
  # upstream's regression models must reach the right status, objective and
  # postsolved duals.
  add_executable(beers-test-presolve-wrong-results TestPresolveWrongResults.cpp)
  target_link_libraries(beers-test-presolve-wrong-results PRIVATE beers::beers)
  target_compile_features(beers-test-presolve-wrong-results PRIVATE cxx_std_17)
  target_compile_definitions(beers-test-presolve-wrong-results PRIVATE
    BEERS_ISSUE2900_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-2900.mps"
    BEERS_ISSUE3461_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3461.mps")
  set_target_properties(beers-test-presolve-wrong-results PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_presolve_wrong_results COMMAND beers-test-presolve-wrong-results)
  # Conflict propagation through the watched literals (upstream HiGHS
  # #3571): a stored conflict propagates when a later bound change activates
  # a watched literal, not only at the moment it is added, and the second
  # watch of a conflict added with one open literal is an active literal.
  add_executable(beers-test-conflict-watch TestConflictWatch.cpp)
  target_link_libraries(beers-test-conflict-watch PRIVATE beers::beers)
  target_compile_features(beers-test-conflict-watch PRIVATE cxx_std_17)
  set_target_properties(beers-test-conflict-watch PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_conflict_watch COMMAND beers-test-conflict-watch)
  # Validity of learned conflicts (upstream HiGHS #3443, #3275, #3439): the
  # conflict frontier keeps the stronger of two relaxed bounds, objective
  # explanations with infinite contributions are refused, and an empty last
  # conflict synchronises between pools.
  add_executable(beers-test-conflict-validity TestConflictValidity.cpp)
  target_link_libraries(beers-test-conflict-validity PRIVATE beers::beers)
  target_compile_features(beers-test-conflict-validity PRIVATE cxx_std_17)
  target_compile_definitions(beers-test-conflict-validity PRIVATE
    BEERS_ISSUE3433_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3433.mps")
  set_target_properties(beers-test-conflict-validity PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_conflict_validity COMMAND beers-test-conflict-validity)
  # The objective clique partition: a greedy partition by objective weight
  # that walks an index of each pivot's cliques when that is cheaper than
  # querying the remaining variables (issue #86) and keeps the remaining
  # variables in sorted order instead of re-sorting them.  On random clique
  # tables: equal to the same greedy rule written with queries only, a valid
  # partition, equal to a kept copy of the routine before #86 where weights
  # are distinct and close to its partition count where they tie.  Also
  # checks the time-limit stop of #85 directly: a limit that has run out
  # before or during the partition gives the trivial partition, no limit
  # the full one.
  add_executable(beers-test-clique-partition TestCliquePartition.cpp)
  target_link_libraries(beers-test-clique-partition PRIVATE beers::beers)
  target_compile_features(beers-test-clique-partition PRIVATE cxx_std_17)
  set_target_properties(beers-test-clique-partition PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_clique_partition COMMAND beers-test-clique-partition)
  # Validity of cuts and domain reductions (upstream HiGHS #3177, #3179,
  # #3220, #3320, #3540, #3241 with #3474 and #3481): redundant variable
  # bounds and per-path bound substitutions in the cut transformation, the
  # last member of an equality clique, rounded integer bounds, duplicate
  # size-two cliques and lurking bounds on huge integer bounds.
  add_executable(beers-test-cut-domain-validity TestCutDomainValidity.cpp)
  target_link_libraries(beers-test-cut-domain-validity PRIVATE beers::beers)
  target_compile_features(beers-test-cut-domain-validity PRIVATE cxx_std_17)
  target_compile_definitions(beers-test-cut-domain-validity PRIVATE
    BEERS_ISSUE3170_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3170.mps"
    BEERS_ISSUE3171_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3171.mps")
  set_target_properties(beers-test-cut-domain-validity PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_cut_domain_validity COMMAND beers-test-cut-domain-validity)
  # Upstream's large-int-bounds model (minimum 9, integer bounds up to
  # 4.41e18) with both simplex solvers and four seeds.  Recomputed row and
  # cut activities rounded each coefficient-times-bound product to double;
  # the error survived bound tightening and propagation pruned the optimum
  # (Optimal 1499 or 2903 before the fix).
  add_executable(beers-test-large-int-bounds TestLargeIntBounds.cpp)
  target_link_libraries(beers-test-large-int-bounds PRIVATE beers::beers)
  target_compile_features(beers-test-large-int-bounds PRIVATE cxx_std_17)
  target_compile_definitions(beers-test-large-int-bounds PRIVATE
    BEERS_LARGE_INT_BOUNDS_LP="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/large-int-bounds.lp")
  set_target_properties(beers-test-large-int-bounds PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_large_int_bounds COMMAND beers-test-large-int-bounds)
  set_tests_properties(beers_unit_large_int_bounds PROPERTIES TIMEOUT 600)
  # The same with presolve off (issue #233): a cut that complements a column
  # at a bound of about 1.06e10 lost up to 9.5e-7 of its right-hand side to
  # double rounding between the bound substitution and its reversal and cut
  # off the optimum (Optimal 16 or 12 before the fix).
  add_test(NAME beers_unit_large_int_bounds_presolve_off
    COMMAND beers-test-large-int-bounds off)
  set_tests_properties(beers_unit_large_int_bounds_presolve_off PROPERTIES
    TIMEOUT 600)
  # Symmetry detection's initial refinement stops at the time limit (issue
  # #127, HighsSymmetryDetection::partitionRefinement).  Asserts the stop's
  # log line, kTimeLimit, a wall time within 5 s + 5 s, no presolve stop and
  # no simplex iteration.  The 160000-binary chain with a cost period of 10
  # makes the unchecked refinement 222-337 s on an i7-11700K, over 20x the
  # bound, while the phases before it take 1.0-1.5 s; without the check the log line
  # is missing and the overrun assertion or the 60 s timeout fails.  Also
  # checks the same stop in the search task (HighsSymmetryDetection::run)
  # directly on a 60 x 60 grid: a stop that fires ends the search with no
  # symmetries, one that never fires gives the same generators as none.
  add_executable(beers-test-symmetry-time-limit TestSymmetryTimeLimit.cpp)
  target_link_libraries(beers-test-symmetry-time-limit PRIVATE beers::beers Threads::Threads)
  target_compile_features(beers-test-symmetry-time-limit PRIVATE cxx_std_17)
  set_target_properties(beers-test-symmetry-time-limit PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_symmetry_time_limit
           COMMAND beers-test-symmetry-time-limit)
  set_tests_properties(beers_unit_symmetry_time_limit PROPERTIES TIMEOUT 60)
  # Presolve's dependent-equations search (issue #229), one test per part:
  # "agree" presolves 1800 random equations, 20 of them sums of two others,
  # at time limits of 60 s and 1e6 s and asserts both remove the 20 rows
  # and agree; "work-limit" presolves a cycle of 1e6 equations whose search
  # needs about ten times the work limit and asserts the search stops there,
  # presolve returns ok and no row is removed; "deadline" solves the cycle
  # under a 1.8 s time limit and asserts the time-limit status, no simplex
  # iteration and an unchanged model, plus presolve's time-limit report when
  # the stop falls in the search.  Each takes a few seconds in Release.
  add_executable(beers-test-dependent-equations-work TestDependentEquationsWork.cpp)
  target_link_libraries(beers-test-dependent-equations-work PRIVATE beers::beers)
  target_compile_features(beers-test-dependent-equations-work PRIVATE cxx_std_17)
  set_target_properties(beers-test-dependent-equations-work PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_dependent_equations_agree
           COMMAND beers-test-dependent-equations-work agree)
  add_test(NAME beers_unit_dependent_equations_work_limit
           COMMAND beers-test-dependent-equations-work work-limit)
  add_test(NAME beers_unit_dependent_equations_deadline
           COMMAND beers-test-dependent-equations-work deadline)
  set_tests_properties(beers_unit_dependent_equations_agree
                       beers_unit_dependent_equations_work_limit
                       beers_unit_dependent_equations_deadline
                       PROPERTIES TIMEOUT 120)
  # Two presolve loops stop at the time limit (issue #131), one test each:
  # the column loops that call colPresolve (singletonCol) on binaries in
  # pair cliques plus one dense knapsack row, 3 s limit, and
  # enumerateSolutions on a feasible model of groups of 8 binaries plus a
  # tight dense knapsack row, 2 s limit.  Each asserts the dev-level stop
  # line of its loop and none of the other stops, kTimeLimit with "Presolve:
  # Time limit reached", a wall time within 8 s (columns) or 3 s
  # (enumeration), and no simplex iteration.  The enumeration test also runs
  # presolve() alone and asserts that the presolved model keeps every
  # column the interrupted row would have fixed (its results are dropped)
  # and lost some that finished rows fixed.  No reduction comes before the
  # enumeration, and with a count of 0 finaliseProbing stopped after its
  # first column before issue #153, so none arrived.  The models are
  # smaller in a Debug build, where a step costs a row's length more.
  # Unchecked (check disabled, or main's library), the tests run 46 s or
  # more and 27-66 s on an i7-11700K in either build, over 5x their bounds.
  add_executable(beers-test-presolve-time-limit TestPresolveTimeLimit.cpp)
  target_link_libraries(beers-test-presolve-time-limit PRIVATE beers::beers)
  target_compile_features(beers-test-presolve-time-limit PRIVATE cxx_std_17)
  set_target_properties(beers-test-presolve-time-limit PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_presolve_time_limit_columns
           COMMAND beers-test-presolve-time-limit columns)
  add_test(NAME beers_unit_presolve_time_limit_enumeration
           COMMAND beers-test-presolve-time-limit enumeration)
  set_tests_properties(beers_unit_presolve_time_limit_columns
                       beers_unit_presolve_time_limit_enumeration
                       PROPERTIES TIMEOUT 60)
  add_executable(beers-test-strengthen-inequalities TestStrengthenInequalities.cpp)
  target_link_libraries(beers-test-strengthen-inequalities PRIVATE beers::beers
    Threads::Threads)
  target_compile_features(beers-test-strengthen-inequalities PRIVATE cxx_std_17)
  set_target_properties(beers-test-strengthen-inequalities PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_strengthen_inequalities
           COMMAND beers-test-strengthen-inequalities)
  set_tests_properties(beers_unit_strengthen_inequalities PROPERTIES TIMEOUT 60)
  add_executable(beers-test-candidate-logging TestCandidateLogging.cpp)
  target_link_libraries(beers-test-candidate-logging PRIVATE beers::beers)
  target_compile_features(beers-test-candidate-logging PRIVATE cxx_std_17)
  set_target_properties(beers-test-candidate-logging PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_candidate_logging COMMAND beers-test-candidate-logging)
  add_executable(beers-test-lambda-sparse TestLambdaCleanupSparse.cpp)
  target_link_libraries(beers-test-lambda-sparse PRIVATE beers::beers)
  target_compile_features(beers-test-lambda-sparse PRIVATE cxx_std_17)
  set_target_properties(beers-test-lambda-sparse PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_lambda_sparse COMMAND beers-test-lambda-sparse)
  set_tests_properties(beers_unit_lambda_sparse PROPERTIES TIMEOUT 120
    ENVIRONMENT "BEERS_LAMBDA_CLEANUP_STATS=1")
  if(TARGET beers)
    add_test(NAME beers_lambda_sparse_identity
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_sparse.py"
        "$<TARGET_FILE:beers>"
        "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10")
    add_test(NAME beers_lambda_sparse_parallel
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_sparse.py"
        "$<TARGET_FILE:beers>"
        "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10" --parallel)
    set_tests_properties(beers_lambda_sparse_identity beers_lambda_sparse_parallel
      PROPERTIES TIMEOUT 240)
    set_tests_properties(beers_lambda_sparse_parallel PROPERTIES PROCESSORS 2)
    # The probe-propagation speedups (row range pre-test and its relative
    # clause, two-sided row scan, fused capacity threshold, lambda-probe
    # dual-first scan) keep full solves bit-identical,
    # in lp-lp and mip-lp, and their shadows find no mismatch.
    add_test(NAME beers_lambda_probe_propagation_identity
      COMMAND ${Python3_EXECUTABLE}
        "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_probe_propagation.py"
        "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
    set_tests_properties(beers_lambda_probe_propagation_identity PROPERTIES
      TIMEOUT 900)


    # LP request dumps (BEERS_LP_DUMP) are print-only and round-trip
    # bit-exactly; beers-lp-replay reproduces the in-solver engine answers it
    # can reproduce and its four arms agree on a root LP.
    add_test(NAME beers_lp_request_dump_replay
      COMMAND ${Python3_EXECUTABLE}
        "${CMAKE_CURRENT_SOURCE_DIR}/check_lp_replay.py"
        "$<TARGET_FILE:beers>" "$<TARGET_FILE:beers-lp-replay>"
        "${BEERS_INSTANCE_ROOT}" "${CMAKE_CURRENT_BINARY_DIR}/lp_request_dump")
    set_tests_properties(beers_lp_request_dump_replay PROPERTIES TIMEOUT 600)
  endif()

  # The primal finish of the engine's Optimal exit: a dumped
  # strong-branching trial that the engine declined (dual infeasible after
  # the shift removal, in every restart of the recovery chain) is answered
  # Optimal in the first attempt, at the standard solver's objective.
  add_test(NAME beers_lp_primal_finish_replay
    COMMAND ${Python3_EXECUTABLE}
      "${CMAKE_CURRENT_SOURCE_DIR}/check_lp_primal_finish.py"
      --replay "$<TARGET_FILE:beers-lp-replay>"
      --dump "${CMAKE_CURRENT_SOURCE_DIR}/lp_dumps/trial-rndgraph-80_1-3-3_007.blpd")
  set_tests_properties(beers_lp_primal_finish_replay PROPERTIES TIMEOUT 300)

  # The last resorts of the recovery chain's standalone step: dumped
  # integer-tree node LPs that the engine declined in every step of the
  # chain are answered by the standalone step, with the standard solver's
  # status (and objective).
  add_test(NAME beers_lp_last_resort_replay
    COMMAND ${Python3_EXECUTABLE}
      "${CMAKE_CURRENT_SOURCE_DIR}/check_lp_last_resort.py"
      --replay "$<TARGET_FILE:beers-lp-replay>"
      --dumps "${CMAKE_CURRENT_SOURCE_DIR}/lp_dumps")
  set_tests_properties(beers_lp_last_resort_replay PROPERTIES TIMEOUT 600)

  if(TARGET beers)
    # Face-canonical LP lane: BEERS_FACE_CANON_STATS keeps forced-face
    # solves bit-identical; the node-basis start rule fires on the cleanup
    # lane and keeps the optimum.
    add_test(NAME beers_face_lane_start
      COMMAND ${Python3_EXECUTABLE}
        "${CMAKE_CURRENT_SOURCE_DIR}/check_face_lane.py"
        "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}"
        "${CMAKE_CURRENT_SOURCE_DIR}/reference_optima.txt")
    set_tests_properties(beers_face_lane_start PROPERTIES TIMEOUT 600)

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
    add_test(NAME beers_simplex_never_builtin_ipm
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_builtin_simplex_zero.py"
              --solver "$<TARGET_FILE:beers>" --relaxation mip-lp --seam
              --option mip_lp_solver=ipm --time-limit 60
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-20-20-20-2")
    add_test(NAME beers_simplex_never_builtin_miplp
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_builtin_simplex_zero.py"
              --solver "$<TARGET_FILE:beers>" --relaxation mip-lp
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10")
    _beers_add_test(NAME beers_simplex_never_builtin_j2
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_builtin_simplex_zero.py"
              --solver "$<TARGET_FILE:beers>" --threads 2
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/interKP-400-100-4-3")
    # Under highs the converse: no LP of the run reaches the engine (no route
    # offer, no engine workspace, no engine solve in a solver object), with
    # the LPs that carry routed hints (both relaxations, two threads).
    add_test(NAME beers_simplex_never_engine_highs_miplp
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_builtin_simplex_zero.py"
              --solver "$<TARGET_FILE:beers>" --relaxation mip-lp
              --simplex-solver highs
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10")
    _beers_add_test(NAME beers_simplex_never_engine_highs_j2
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_builtin_simplex_zero.py"
              --solver "$<TARGET_FILE:beers>" --threads 2 --simplex-solver highs
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/interKP-400-100-4-3")
    # A fixed-thread auxiliary LP (the follower check's direction LP, built
    # with the run's thread count) at two threads is answered by the route.
    _beers_add_test(NAME beers_simplex_fixed_thread_aux_j2
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_builtin_simplex_zero.py"
              --solver "$<TARGET_FILE:beers>" --relaxation mip-lp --threads 2
              --time-limit 60 --answered-class "follower check"
              --instance "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-20-20-20-2")
    set_tests_properties(beers_simplex_never_builtin_ipm
                         beers_simplex_never_builtin_miplp
                         beers_simplex_never_builtin_j2
                         beers_simplex_never_engine_highs_miplp
                         beers_simplex_never_engine_highs_j2
                         beers_simplex_fixed_thread_aux_j2
                         PROPERTIES TIMEOUT 300)

    foreach(_case "benchmark-interdiction/interKP-400-100-4-3"
                  "benchmark-interdiction/general20-20-20-20-20-2")
      get_filename_component(_name "${_case}" NAME)
      add_test(NAME beers_lp_simplex_highs_matched_${_name}
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_simplex_highs_matched.py"
                --solver "$<TARGET_FILE:beers>"
                --instance "${BEERS_INSTANCE_ROOT}/${_case}" --time-limit 60)
      set_tests_properties(beers_lp_simplex_highs_matched_${_name} PROPERTIES TIMEOUT 300)
    endforeach()
  endif()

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
  add_executable(beers-unit-tests
    BeersTestMain.cpp
    TestAuxiliarySolve.cpp
    TestBeersObjectLp.cpp
    TestBeersObjectLpCalls.cpp
    TestBeersSimplex.cpp
    TestBeersSimplexNeutral.cpp
    TestBeersSimplexServices.cpp
    TestComplementarityPresolve.cpp
    TestHeuristicHookCadence.cpp
    TestSimplexResolve.cpp
    TestSquareHessian.cpp
    TestVerbosity.cpp
    UpstreamTestHelpers.cpp
    ${PROJECT_SOURCE_DIR}/third_party/highs/check/Avgas.cpp)
  # TestAuxiliarySolve.cpp and TestBeersObjectLpCalls.cpp construct
  # std::thread themselves (see beers-test-lp-node-lp for the link rule).
  target_link_libraries(beers-unit-tests PRIVATE beers::beers
    Threads::Threads)
  # The cases include upstream's test helpers as check/<file>.
  target_include_directories(beers-unit-tests PRIVATE
    "${PROJECT_SOURCE_DIR}/third_party/highs"
    "${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch")
  target_compile_features(beers-unit-tests PRIVATE cxx_std_17)
  set_target_properties(beers-unit-tests PROPERTIES UNITY_BUILD OFF)
  target_compile_definitions(beers-unit-tests PRIVATE
    BEERS_CHECK_LP_DIR="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances"
    BEERS_INSTANCE_ROOT="${BEERS_INSTANCE_ROOT}")
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/beers-unit-tests-highs"
    "${CMAKE_CURRENT_BINARY_DIR}/beers-unit-tests-beers-lp")
  add_test(NAME beers_unit_tests COMMAND beers-unit-tests
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/beers-unit-tests-highs")
  add_test(NAME beers_unit_tests_beers_lp
    COMMAND beers-unit-tests --simplex-solver beers-lp "~[highs_simplex_resolve]"
    WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/beers-unit-tests-beers-lp")
  set_tests_properties(beers_unit_tests beers_unit_tests_beers_lp PROPERTIES
    TIMEOUT 3000)
  set_tests_properties(beers_unit_tests_beers_lp PROPERTIES
    LABELS beers_lp_conformance)

  add_executable(beers-test-compl-branching TestComplementarityBranching.cpp)
  target_link_libraries(beers-test-compl-branching PRIVATE beers::beers)
  target_include_directories(beers-test-compl-branching PRIVATE
    "${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch")
  target_compile_features(beers-test-compl-branching PRIVATE cxx_std_17)
  set_target_properties(beers-test-compl-branching PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_compl_branching COMMAND beers-test-compl-branching)
  # The face LP of the branching-point strategy stopped before any simplex
  # work (BEERS_FACE_CANON_ITERS=0) falls back to the node point.
  add_test(NAME beers_face_iteration_fallback
    COMMAND beers-test-compl-branching "[.face_iteration_fallback]")
  set_tests_properties(beers_face_iteration_fallback PROPERTIES
    ENVIRONMENT "BEERS_FACE_CANON_ITERS=0" TIMEOUT 120)
  # Engine-side leverage promotion: needs the per-process latched
  # BEERS_BRANCH_LEVERAGE_FRAC gate at 0, hence its own process.  A dropped
  # promoted-pair guard shows up as an endless no-op dive, hence the timeout.
  add_test(NAME beers_unit_compl_branching_promotion
    COMMAND beers-test-compl-branching "[.compl_branching_promotion]")
  set_tests_properties(beers_unit_compl_branching_promotion PROPERTIES
    ENVIRONMENT "BEERS_BRANCH_LEVERAGE_FRAC=0" TIMEOUT 120)

  # Search mechanisms on small constructed pair models
  # (TestMechanismModels.cpp): the model puts the solver into the state the
  # mechanism reacts to before any search, so the cases do not depend on a
  # seed's tree; each runs seeds 0 to 39.  The singleton complementarity
  # equation case is the guard of issue #279 (a build without the d != 0
  # skip in rowPresolve stops on SIGFPE at seed 0); its benchmark run
  # reached the guard only after a pair restart, at 1 of seeds 0 to 39.
  add_executable(beers-test-mechanism-models TestMechanismModels.cpp)
  target_link_libraries(beers-test-mechanism-models PRIVATE beers::beers)
  target_include_directories(beers-test-mechanism-models PRIVATE
    "${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch")
  target_compile_features(beers-test-mechanism-models PRIVATE cxx_std_17)
  set_target_properties(beers-test-mechanism-models PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_mechanism_models COMMAND beers-test-mechanism-models)

  # The node-relaxation seam (beers/node): a test-only relaxation that offers
  # less than the default, through every search rule the default never
  # reaches.  Each case solves in child processes of the binary.
  add_executable(beers-test-node-cut-dual-mask TestNodeCutDualMask.cpp)
  target_link_libraries(beers-test-node-cut-dual-mask PRIVATE beers::beers)
  target_compile_features(beers-test-node-cut-dual-mask PRIVATE cxx_std_17)
  add_test(NAME beers_node_cut_dual_mask COMMAND beers-test-node-cut-dual-mask)
  # Tree nodes without an LP verdict, through a test-only node relaxation:
  # a node with an open pair is branched, never closed; a node with every
  # pair fixed whose re-solves fail keeps its bound (the tree ends Unknown).
  add_executable(beers-test-unresolved-node TestUnresolvedNode.cpp)
  target_link_libraries(beers-test-unresolved-node PRIVATE
    beers::beers)
  target_compile_features(beers-test-unresolved-node PRIVATE cxx_std_17)
  set_target_properties(beers-test-unresolved-node PROPERTIES
    UNITY_BUILD OFF)
  foreach(_case branch leaf)
    add_test(NAME beers_unresolved_node_${_case}
      COMMAND beers-test-unresolved-node ${_case})
  endforeach()
  add_executable(beers-test-node-relaxation-seam TestNodeRelaxationSeam.cpp)
  target_link_libraries(beers-test-node-relaxation-seam PRIVATE
    beers::beers)
  target_compile_features(beers-test-node-relaxation-seam PRIVATE cxx_std_17)
  set_target_properties(beers-test-node-relaxation-seam PROPERTIES
    UNITY_BUILD OFF)
  # The leaves case (the last instance) needs accepted unattained leaves
  # with an unfixed integer column under the handicapped relaxation:
  # hp1.dat-100 mip-lp with the standard root has them (10 leaves, 15
  # recoveries); T1-6-2 had them only with the built-in simplex in its
  # solver objects.
  foreach(_case transparency correctness parallel restart)
    add_test(NAME beers_node_relaxation_seam_${_case}
      COMMAND beers-test-node-relaxation-seam ${_case}
        "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
        "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
        "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
        "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
        standard-root)
    set_tests_properties(beers_node_relaxation_seam_${_case} PROPERTIES
      TIMEOUT 900)
  endforeach()
  # One upper limit per evaluation at four threads (issue #155) needs a tree
  # that always fans out, also on a loaded runner, and a limit published by
  # another worker during an evaluation.  On hp1.dat-100 (the parallel
  # case's instance) the mask-0 tree is 118-128 nodes at some seeds and
  # stayed on one worker in 5 of 30 runs under load (issue #258);
  # miblp_20_20_50_0110_15_5 (-r mip-lp, about 4 s of tree at -j 1, about
  # 100,000 nodes) fanned out in 30 of 30 seeds under load and published
  # during an evaluation in every one.  It is the <parallel> argument; the
  # case reads no other instance.
  add_test(NAME beers_node_relaxation_seam_limit_snapshot
    COMMAND beers-test-node-relaxation-seam limit_snapshot
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
      "${BEERS_INSTANCE_ROOT}/benchmark-pure-integer/miblp_20_20_50_0110_15_5"
      "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
      standard-root)
  set_tests_properties(beers_node_relaxation_seam_limit_snapshot PROPERTIES
    TIMEOUT 900 PROCESSORS 4)
  # The restart case at two threads (issue #82): the asynchronous tree
  # restarts through the seam on K5050W12.KNP (-r mip-lp), with a
  # restarts-off control.
  add_test(NAME beers_node_relaxation_seam_restart_parallel
    COMMAND beers-test-node-relaxation-seam restart_parallel
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
      "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/K5050W12.KNP")
  set_tests_properties(beers_node_relaxation_seam_restart_parallel PROPERTIES
    TIMEOUT 150 PROCESSORS 2)

  # A search limit is a limit (issue #136): mip_max_nodes and
  # mip_max_improving_sols end the solve with "Solution limit reached",
  # exit code 8 and both bounds around the optimum, through the Solver API
  # and the command line (they used to report "Numerical trouble", exit 4,
  # and no bounds).  objective_target ends it with "Objective target
  # reached", exit code 9 and both bounds (issue #156: numerical trouble
  # too), under lp-lp and mip-lp.
  add_executable(beers-test-search-limits TestSearchLimits.cpp)
  target_link_libraries(beers-test-search-limits PRIVATE beers::beers)
  target_compile_features(beers-test-search-limits PRIVATE cxx_std_17)
  set_target_properties(beers-test-search-limits PROPERTIES UNITY_BUILD OFF)
  if(TARGET beers)
    add_test(NAME beers_search_limits
      COMMAND beers-test-search-limits $<TARGET_FILE:beers>
        "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
        -201.513514 -150)
    set_tests_properties(beers_search_limits PROPERTIES TIMEOUT 300)
    add_test(NAME beers_search_limits_miplp
      COMMAND beers-test-search-limits $<TARGET_FILE:beers>
        "${BEERS_INSTANCE_ROOT}/benchmark-pure-integer/miblp_20_15_50_0110_10_10"
        -165.947368 -100 mip-lp)
    set_tests_properties(beers_search_limits_miplp PROPERTIES TIMEOUT 300)
  endif()

  # An unbounded relaxation is not a verdict on the bilevel problem (issue
  # #156): "Unbounded relaxation", exit code 10, dual bound -inf and a
  # Reason row, for a bilevel problem that is unbounded, one with a finite
  # optimum and one that is infeasible, each behind an unbounded relaxation.
  # main reported the presolve and root-LP "infeasible or unbounded" verdict
  # as "Infeasible".  A model that solves as a plain LP (lower level resolved
  # by presolve) is the whole problem: its ray gives "Unbounded", exit 11;
  # with an integer column under mip-lp it stays exit 10.  Controls: a relaxation that is infeasible behind a
  # dual-infeasible column, and a plainly infeasible model, still exit 2.
  add_executable(beers-test-unbounded-relaxation TestUnboundedRelaxation.cpp)
  target_link_libraries(beers-test-unbounded-relaxation PRIVATE beers::beers)
  target_compile_features(beers-test-unbounded-relaxation PRIVATE cxx_std_17)
  set_target_properties(beers-test-unbounded-relaxation PROPERTIES UNITY_BUILD OFF)
  if(TARGET beers)
    add_test(NAME beers_unbounded_relaxation
      COMMAND beers-test-unbounded-relaxation $<TARGET_FILE:beers>
        "${BEERS_INSTANCE_ROOT}/synthetic")
    set_tests_properties(beers_unbounded_relaxation PROPERTIES TIMEOUT 300)
  endif()

  # The asynchronous tree ends when a spawned worker task never starts
  # (issue #151): the other scheduler thread is held by a task of its own for
  # the whole -j 2 solve of hp1.dat-100 (mip-lp), so worker 1 cannot enter
  # the loop; the solve must still end Optimal instead of polling until its
  # time limit.
  add_executable(beers-test-async-tree-unstarted-worker TestAsyncTreeUnstartedWorker.cpp)
  target_link_libraries(beers-test-async-tree-unstarted-worker PRIVATE beers::beers)
  target_compile_features(beers-test-async-tree-unstarted-worker PRIVATE cxx_std_17)
  set_target_properties(beers-test-async-tree-unstarted-worker PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_async_tree_unstarted_worker
    COMMAND beers-test-async-tree-unstarted-worker
      "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100" mip-lp 1536)
  set_tests_properties(beers_async_tree_unstarted_worker PROPERTIES
    ENVIRONMENT "BEERS_ALLOW_MIP_LP=1" TIMEOUT 420 PROCESSORS 2)

  # Original-space check consistency (issue #38): solutionFeasible and
  # verifyComplementarityInOriginalSpace judge a trento1-type row (b = 1e10,
  # activity 0, 1 and 2 ulps from b) on the same activities, and the row-bound
  # and row-/column-pair tests round alike (TestComplCheckConsistency.cpp).
  add_executable(beers-test-compl-check-consistency TestComplCheckConsistency.cpp)
  target_link_libraries(beers-test-compl-check-consistency PRIVATE beers::beers)
  target_compile_features(beers-test-compl-check-consistency PRIVATE cxx_std_17)
  set_target_properties(beers-test-compl-check-consistency PROPERTIES UNITY_BUILD OFF)
  add_test(NAME beers_unit_compl_check_consistency
           COMMAND beers-test-compl-check-consistency)

  # ThreadSanitizer smoke run (issue #130), only in a DEBUG_MEMORY=Thread
  # build: the root LP race, the PADM lanes and the asynchronous tree with
  # its restarts on K5050W12.KNP (mip-lp, -j 4).  Any report fails the test:
  # the run halts at the first one, before the status line the test
  # requires; beers/check/tsan.supp holds the toolchain false positives.
  # The tree at -j 4 is not deterministic and has a long tail under the
  # sanitizer (31,000 to 37,000 nodes took 312 to 381 s), so a node limit
  # ends the run; the races are checked while it runs, the optimum is not
  # needed.  See docs/parallel_tree_search.md, "Checking for data races".
  # check_tsan_smoke.py judges the run (issue #154): exit code 0 or 8 (node
  # limit), the status line, and no ThreadSanitizer in stdout or stderr.
  # A PASS_REGULAR_EXPRESSION would make CTest ignore the exit code, so a
  # run that printed the status line and then crashed would pass.  The
  # judge's self-test (stand-in commands with canned logs, no solver run)
  # runs in every build.
  set(BEERS_TSAN_SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/check_tsan_smoke.py")
  add_test(NAME beers_tsan_smoke_selftest
           COMMAND ${Python3_EXECUTABLE} "${BEERS_TSAN_SCRIPT}" selftest)
  if(TARGET beers)
    if(DEBUG_MEMORY STREQUAL "Thread")
      add_test(NAME beers_tsan_smoke
        COMMAND ${Python3_EXECUTABLE} "${BEERS_TSAN_SCRIPT}" run
          "$<TARGET_FILE:beers>" "${BEERS_INSTANCE_ROOT}")
      set_tests_properties(beers_tsan_smoke PROPERTIES
        ENVIRONMENT "BEERS_ALLOW_MIP_LP=1;TSAN_OPTIONS=suppressions=${CMAKE_CURRENT_SOURCE_DIR}/tsan.supp:halt_on_error=1:exitcode=66:history_size=7"
        TIMEOUT 600 PROCESSORS 4)
    endif()
  endif()

endif()

# Every test here runs a program linked against the library, which the test
# unit-test-build may relink (third_party/highs/check/CMakeLists.txt): none
# starts before that build has finished.
get_property(_beers_tests DIRECTORY PROPERTY TESTS)
if(_beers_tests)
  set_property(TEST ${_beers_tests} APPEND PROPERTY
               FIXTURES_REQUIRED unit_test_build)
endif()
