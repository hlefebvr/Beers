# ---------------------------------------------------------------------------
# CTest cases for the standalone HiGHS bilevel solver (highs-bilevel).
#
# Drives the binary through check_kkt_bounds.py, which asserts the returned
# objective equals the reference optimum in reference_optima.txt (and that the
# solver does NOT report Infeasible) for every listed instance. Instances are
# vendored under instances/ so the fork is self-testing without the wrapper.
#
# Unlike the wrapper, no LD_LIBRARY_PATH juggling is needed: highs-bilevel-bin
# links the fork's libhighs directly (RPATH), so the fork-only complementarity
# symbols always resolve.
# ---------------------------------------------------------------------------

if(BUILD_BILEVEL)
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(NOT Python3_Interpreter_FOUND)
    message(STATUS "Bilevel CTest: python3 not found; skipping bilevel tests")
    return()
  endif()

  set(HBS_SCRIPT        "${CMAKE_CURRENT_SOURCE_DIR}/check_kkt_bounds.py")
  set(HBS_INSTANCE_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/instances")

  add_executable(hbs-test-pin-node-lp TestPinNodeLp.cpp)
  # pthread_create is referenced from this executable after LTO inlining;
  # see unit_tests in ../CMakeLists.txt for the glibc < 2.34 link rule.
  find_package(Threads REQUIRED)
  target_link_libraries(hbs-test-pin-node-lp PRIVATE ${PROJECT_NAMESPACE}::highs
    Threads::Threads)
  target_compile_features(hbs-test-pin-node-lp PRIVATE cxx_std_17)
  set_target_properties(hbs-test-pin-node-lp PROPERTIES UNITY_BUILD OFF)
  add_test(NAME hbs_unit_pin_node_lp COMMAND hbs-test-pin-node-lp)
  add_executable(hbs-test-pin-factor TestPinFactor.cpp)
  target_link_libraries(hbs-test-pin-factor PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-pin-factor PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_pin_factor COMMAND hbs-test-pin-factor)
  add_executable(hbs-test-pin-dual-simplex TestPinDualSimplex.cpp)
  target_link_libraries(hbs-test-pin-dual-simplex PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-pin-dual-simplex PRIVATE cxx_std_17)
  set_target_properties(hbs-test-pin-dual-simplex PROPERTIES UNITY_BUILD OFF)
  add_test(NAME hbs_unit_pin_dual_simplex COMMAND hbs-test-pin-dual-simplex)
  set_tests_properties(hbs_unit_pin_dual_simplex PROPERTIES TIMEOUT 3000)
  # Reproducible real-trace fixtures (audit item 8d).  The unit runs above
  # read machine-local campaign traces/workloads when present and print
  # "OPTIONAL ... skipped" otherwise.  These tests capture a small native
  # node-LP trace of bmilplib_110_10 at test time (setup fixture), convert it
  # to a .pinwl workload, and rerun the real-trace factorization cases and a
  # workload replay on it with HBS_TEST_PIN_FIXTURE_REQUIRED=1 (a missing trace,
  # no usable basis or a missing workload fails).
  set(_hbs_pin_fixture_dir "${CMAKE_CURRENT_BINARY_DIR}/pin-fixtures")
  add_test(NAME hbs_pin_fixture_capture
    COMMAND ${CMAKE_COMMAND} -E env
            "HBS_NODE_LP_TRACE=${_hbs_pin_fixture_dir}/bmilplib_110_10.trace" HBS_PIN_NODE_LP=0
            "$<TARGET_FILE:highs-bilevel-bin>"
            -i "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
            -r lp-lp -t 60 -j 1)
  add_test(NAME hbs_pin_fixture_workload
    COMMAND pin-trace-bases "${_hbs_pin_fixture_dir}/bmilplib_110_10.trace"
            -o "${_hbs_pin_fixture_dir}/workloads/bmilplib_110_10.pinwl")
  add_test(NAME hbs_pin_fixture_options
    COMMAND pin-lp-bench --extract-options "${_hbs_pin_fixture_dir}/workloads/bmilplib_110_10.pinwl"
            -o "${_hbs_pin_fixture_dir}/workloads/bmilplib_110_10.pinopt")
  add_test(NAME hbs_pin_fixture_clean
    COMMAND ${CMAKE_COMMAND} -E rm -rf "${_hbs_pin_fixture_dir}")
  add_test(NAME hbs_pin_fixture_mkdir
    COMMAND ${CMAKE_COMMAND} -E make_directory "${_hbs_pin_fixture_dir}/workloads")
  set_tests_properties(hbs_pin_fixture_clean PROPERTIES FIXTURES_SETUP hbs_pin_fixture_dir)
  set_tests_properties(hbs_pin_fixture_mkdir PROPERTIES FIXTURES_SETUP hbs_pin_fixture_dir
    DEPENDS hbs_pin_fixture_clean)
  set_tests_properties(hbs_pin_fixture_capture PROPERTIES FIXTURES_SETUP hbs_pin_trace_fixture
    FIXTURES_REQUIRED hbs_pin_fixture_dir TIMEOUT 240)
  set_tests_properties(hbs_pin_fixture_workload PROPERTIES FIXTURES_SETUP hbs_pin_workload_fixture
    FIXTURES_REQUIRED "hbs_pin_fixture_dir;hbs_pin_trace_fixture" DEPENDS hbs_pin_fixture_capture
    TIMEOUT 240)
  set_tests_properties(hbs_pin_fixture_options PROPERTIES FIXTURES_SETUP hbs_pin_workload_fixture
    FIXTURES_REQUIRED "hbs_pin_fixture_dir;hbs_pin_trace_fixture" DEPENDS hbs_pin_fixture_workload
    TIMEOUT 240)
  foreach(_part traces compact ft)
    add_test(NAME hbs_unit_pin_factor_traces_${_part}
      COMMAND hbs-test-pin-factor ${_part})
    set_tests_properties(hbs_unit_pin_factor_traces_${_part} PROPERTIES
      FIXTURES_REQUIRED hbs_pin_trace_fixture TIMEOUT 600
      ENVIRONMENT "HBS_TEST_PIN_TRACE_DIR=${_hbs_pin_fixture_dir};HBS_TEST_PIN_FIXTURE_REQUIRED=1")
  endforeach()
  add_test(NAME hbs_unit_pin_dual_simplex_workload COMMAND hbs-test-pin-dual-simplex)
  set_tests_properties(hbs_unit_pin_dual_simplex_workload PROPERTIES
    FIXTURES_REQUIRED hbs_pin_workload_fixture TIMEOUT 600
    ENVIRONMENT "HBS_TEST_PIN_PARTS=workload;HBS_TEST_PIN_WORKLOADS=bmilplib_110_10;HBS_TEST_PIN_WORKLOAD_DIR=${_hbs_pin_fixture_dir}/workloads;HBS_TEST_PIN_FIXTURE_REQUIRED=1")
  # R96 (R91 S9): the incremental verification (verifyIncremental, the
  # verify cache) cross-checked against the full pass on the same state
  # (pinlp::setVerifyCrossCheck; state and counters restored, so the
  # trajectory is the unchecked one): no incremental accept the full pass
  # rejects, at least one comparison.  Synthetic sequences, and the
  # bmilplib_110_10 node-LP trace captured at test time.
  add_test(NAME hbs_unit_pin_verify_cache COMMAND hbs-test-pin-dual-simplex)
  set_tests_properties(hbs_unit_pin_verify_cache PROPERTIES TIMEOUT 120
    ENVIRONMENT "HBS_TEST_PIN_PARTS=hand,random,cost,rows;HBS_TEST_PIN_VERIFY_CROSSCHECK=1")
  add_test(NAME hbs_unit_pin_verify_cache_fixture COMMAND hbs-test-pin-dual-simplex)
  set_tests_properties(hbs_unit_pin_verify_cache_fixture PROPERTIES
    FIXTURES_REQUIRED hbs_pin_workload_fixture TIMEOUT 120
    ENVIRONMENT "HBS_TEST_PIN_PARTS=workload;HBS_TEST_PIN_WORKLOADS=bmilplib_110_10;HBS_TEST_PIN_WORKLOAD_DIR=${_hbs_pin_fixture_dir}/workloads;HBS_TEST_PIN_FIXTURE_REQUIRED=1;HBS_TEST_PIN_VERIFY_CROSSCHECK=1")
  # M11b: engines on concurrent threads share no state (bitwise traces).
  add_executable(hbs-test-pin-threads TestPinThreads.cpp)
  target_link_libraries(hbs-test-pin-threads PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-pin-threads PRIVATE cxx_std_17)
  target_link_libraries(hbs-test-pin-threads PRIVATE Threads::Threads)
  add_test(NAME hbs_unit_pin_threads COMMAND hbs-test-pin-threads)
  # Workload tools of the fixture chain: pin-trace-bases turns a node-LP
  # trace into a .pinwl workload, pin-lp-bench writes its .pinopt options
  # sidecar (and replays workloads); pin-cleanup-replay replays a
  # lambda-cleanup trace (HBS_LAMBDA_CLEANUP_TRACE).
  add_executable(pin-trace-bases PinTraceBases.cpp)
  target_compile_features(pin-trace-bases PRIVATE cxx_std_17)
  target_link_libraries(pin-trace-bases PRIVATE ${PROJECT_NAMESPACE}::highs)
  set_target_properties(pin-trace-bases PROPERTIES UNITY_BUILD OFF)
  add_executable(pin-lp-bench PinLpBench.cpp)
  target_link_libraries(pin-lp-bench PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(pin-lp-bench PRIVATE cxx_std_17)
  set_target_properties(pin-lp-bench PROPERTIES UNITY_BUILD OFF)
  add_executable(pin-cleanup-replay PinCleanupReplay.cpp)
  target_link_libraries(pin-cleanup-replay PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(pin-cleanup-replay PRIVATE cxx_std_17)
  set_target_properties(pin-cleanup-replay PROPERTIES UNITY_BUILD OFF)
  # Native dual-simplex rules (HEkk proof noise, HEkkDual same-state skip).
  add_executable(hbs-test-ekk-gates TestEkkGates.cpp)
  target_link_libraries(hbs-test-ekk-gates PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-ekk-gates PRIVATE cxx_std_17)
  target_compile_definitions(hbs-test-ekk-gates PRIVATE
    HBS_E226_MPS="${PROJECT_SOURCE_DIR}/check/instances/e226.mps")
  add_test(NAME hbs_unit_ekk_gates COMMAND hbs-test-ekk-gates)
  add_executable(hbs-test-recovery-budget TestRecoveryBudget.cpp)
  target_link_libraries(hbs-test-recovery-budget PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-recovery-budget PRIVATE cxx_std_17)
  target_compile_definitions(hbs-test-recovery-budget PRIVATE
    HBS_E226_MPS="${PROJECT_SOURCE_DIR}/check/instances/e226.mps")
  add_test(NAME hbs_unit_recovery_budget COMMAND hbs-test-recovery-budget)
  add_executable(hbs-test-heuristic-budget TestHeuristicBudget.cpp)
  target_link_libraries(hbs-test-heuristic-budget PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-heuristic-budget PRIVATE cxx_std_17)
  add_test(NAME hbs_heuristic_nominal_budget COMMAND hbs-test-heuristic-budget)
  set_tests_properties(hbs_heuristic_nominal_budget PROPERTIES
    ENVIRONMENT "HBS_DETERMINISTIC=1")

  # The auxiliary-LP clock (HighsLpBackend::setAuxiliaryWork): presolve,
  # postsolve and scans are booked on make_aux_lp's LPs only, and a work
  # limit stops the presolve (docs/determinism.md, "Auxiliary-LP clock").
  add_executable(hbs-test-aux-lp-work TestAuxLpWork.cpp)
  target_link_libraries(hbs-test-aux-lp-work PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-aux-lp-work PRIVATE cxx_std_17)
  add_test(NAME hbs_aux_lp_work COMMAND hbs-test-aux-lp-work)

  add_executable(hbs-test-rounding-budget TestRoundingBudget.cpp)
  target_link_libraries(hbs-test-rounding-budget PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-rounding-budget PRIVATE cxx_std_17)
  set(_budget_backends highs)
  if(LP_IFACE_UPSTREAM)
    list(APPEND _budget_backends highs-upstream)
  endif()
  if(LP_IFACE_CPLEX)
    list(APPEND _budget_backends cplex)
  endif()
  foreach(_backend IN LISTS _budget_backends)
    add_test(NAME "hbs_user_service_budget_${_backend}"
      COMMAND "$<TARGET_FILE:hbs-test-user-heur>" detservice
        "${HBS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
        "$<TARGET_FILE:highs-bilevel-bin>")
    set_tests_properties("hbs_user_service_budget_${_backend}" PROPERTIES
      ENVIRONMENT "HBS_DETERMINISTIC=1;HBS_TICKS_PER_SEC=210000000;HBS_TEST_LP_BACKEND=${_backend}")
    add_test(NAME "hbs_deterministic_backend_${_backend}"
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_deterministic_backend.py"
        "$<TARGET_FILE:highs-bilevel-bin>" "${HBS_INSTANCE_ROOT}" "${_backend}")
    foreach(_case effort retry-budget zero deadline integer invalid-rate
                  invalid-rate-inf persistent-wall)
      set(_test "hbs_rounding_budget_${_backend}_${_case}")
      set(_mode "${_case}")
      if(_case STREQUAL "invalid-rate-inf")
        set(_mode "invalid-rate")
      endif()
      add_test(NAME "${_test}" COMMAND hbs-test-rounding-budget "${_mode}" "${_backend}")
      if(_case STREQUAL "persistent-wall")
        set_tests_properties("${_test}" PROPERTIES ENVIRONMENT "HBS_DETERMINISTIC=0")
      elseif(_case STREQUAL "invalid-rate")
        set_tests_properties("${_test}" PROPERTIES
          ENVIRONMENT "HBS_DETERMINISTIC=1;HBS_TICKS_PER_SEC=nan")
      elseif(_case STREQUAL "invalid-rate-inf")
        set_tests_properties("${_test}" PROPERTIES
          ENVIRONMENT "HBS_DETERMINISTIC=1;HBS_TICKS_PER_SEC=inf")
      elseif(_case STREQUAL "retry-budget")
        set_tests_properties("${_test}" PROPERTIES
          ENVIRONMENT "HBS_DETERMINISTIC=1;HBS_TICKS_PER_SEC=210000000")
      else()
        set_tests_properties("${_test}" PROPERTIES
          ENVIRONMENT "HBS_DETERMINISTIC=1;HBS_TICKS_PER_SEC=1")
      endif()
    endforeach()
  endforeach()

  add_executable(hbs-test-follower-unboundedness TestFollowerUnboundedness.cpp)
  target_link_libraries(hbs-test-follower-unboundedness PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-follower-unboundedness PRIVATE cxx_std_17)
  set_target_properties(hbs-test-follower-unboundedness PROPERTIES UNITY_BUILD OFF)
  add_test(NAME hbs_unit_follower_unboundedness COMMAND hbs-test-follower-unboundedness)
  add_test(NAME hbs_follower_unboundedness_cli
           COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_follower_unboundedness.py"
                   "$<TARGET_FILE:highs-bilevel-bin>")

  # Compile the actual certificate routine with unsafe arithmetic flags.
  # Rename its public symbol so these binaries cannot use the safe library copy.
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    foreach(_mode fast finite)
      set(_target "hbs-test-follower-unboundedness-${_mode}")
      add_executable(${_target} TestFollowerUnboundednessArithmetic.cpp
        "${PROJECT_SOURCE_DIR}/highs/bilevel/core/follower_unboundedness.cpp")
      target_link_libraries(${_target} PRIVATE ${PROJECT_NAMESPACE}::highs)
      target_compile_features(${_target} PRIVATE cxx_std_17)
      target_compile_definitions(${_target} PRIVATE
        check_follower_unboundedness=hbs_unsafe_follower_unboundedness_check)
      set_target_properties(${_target} PROPERTIES UNITY_BUILD OFF)
      if(_mode STREQUAL "fast")
        target_compile_options(${_target} PRIVATE -ffast-math)
      else()
        target_compile_options(${_target} PRIVATE -ffinite-math-only)
      endif()
      add_test(NAME "hbs_follower_unboundedness_${_mode}_arithmetic" COMMAND ${_target})
    endforeach()
  endif()

  macro(_hbs_test TEST_NAME INSTANCE_RELPATH TIME_LIMIT SUFFIX)
    add_test(
      NAME "${TEST_NAME}${SUFFIX}_highs_bnb"
      COMMAND ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
              --kkt-solver     "$<TARGET_FILE:highs-bilevel-bin>"
              --instance       "${HBS_INSTANCE_ROOT}/${INSTANCE_RELPATH}"
              --solver-backend highs
              --time-limit     ${TIME_LIMIT}
              --relaxation     lp-lp
              ${ARGN}
    )
  endmacro()

  macro(add_hbs_test TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _hbs_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "")
  endmacro()

  macro(add_hbs_test_pscost TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _hbs_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "_pscost" --branching-rule pseudocost)
  endmacro()

  # Easy instances — solve to optimality within 60 s
  add_hbs_test(hbs_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
  add_hbs_test(hbs_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
  add_hbs_test(hbs_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)

  # Harder instances — 15 s time limit
  add_hbs_test(hbs_bmilplib_110_10_tl "benchmark-mixed-integer/bmilplib_110_10" 15)
  add_hbs_test(hbs_bmilplib_410_8_tl  "benchmark-mixed-integer/bmilplib_410_8"  15)

  # Regression net for the complementarity-aware presolve + B&B completeness
  # fixes: instances that were silently wrong before the guards.
  add_hbs_test(hbs_miblp_20_20_50_0110_15_5 "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 30)
  add_hbs_test(hbs_general20-20-20-20-20-2  "benchmark-interdiction/general20-20-20-20-20-2"  30)
  add_hbs_test(hbs_general20-20-10-20-20-4  "benchmark-interdiction/general20-20-10-20-20-4"  60)

  # Pseudocost branching rule — verifies correct bounds when pseudocost scoring
  # selects complementarity pairs.
  add_hbs_test_pscost(hbs_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
  add_hbs_test_pscost(hbs_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
  add_hbs_test_pscost(hbs_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)
  add_hbs_test_pscost(hbs_bmilplib_110_10_tl "benchmark-mixed-integer/bmilplib_110_10" 15)
  add_hbs_test_pscost(hbs_bmilplib_410_8_tl  "benchmark-mixed-integer/bmilplib_410_8"  15)

  # --preset literature (app/presets.cpp): the reference optimum, the banner
  # rows, and a root heuristics table holding PADM alone.  On this instance
  # the defaults also run DVS (root LP), PADM (alt) and CLNS, so the --forbid
  # is not vacuous.  The preset runs on pristine upstream HiGHS
  # (highs-upstream); a build without it refuses the bare preset, so there
  # the cases pass --lp-backend highs and the banner names the override.
  if(LP_IFACE_UPSTREAM)
    set(_hbs_preset_lit --solver-arg=--preset --solver-arg=literature)
    set(_hbs_preset_lit_banner "^  Preset +literature$")
    set(_hbs_preset_lit_backend "^  LP backend +highs-upstream$")
  else()
    set(_hbs_preset_lit --solver-arg=--preset --solver-arg=literature
                        --solver-arg=--lp-backend --solver-arg=highs)
    set(_hbs_preset_lit_banner "^  Preset +literature [(]overridden: --lp-backend[)]$")
    set(_hbs_preset_lit_backend "^  LP backend +highs$")
    add_test(
      NAME hbs_preset_literature_upstream_refused
      COMMAND $<TARGET_FILE:highs-bilevel-bin>
              -i "${HBS_INSTANCE_ROOT}/synthetic/synth_optimistic"
              --preset literature
    )
    set_tests_properties(hbs_preset_literature_upstream_refused PROPERTIES
      PASS_REGULAR_EXPRESSION "--preset literature runs on the highs-upstream LP backend, which is not compiled into this build")
  endif()
  _hbs_test(hbs_general20-20-10-20-20-4 "benchmark-interdiction/general20-20-10-20-20-4" 60
            "_preset_literature"
            ${_hbs_preset_lit}
            --require "${_hbs_preset_lit_banner}"
            --require "${_hbs_preset_lit_backend}"
            --require "^  Compl[.] cuts +off$"
            --require "^ +[*] PADM +-?[0-9]"
            --forbid  "^ +[*]? +(DVS|CLNS|Greedy|Round|PADM [(])")
  # --lp-backend (stage 5b).  In a CPLEX build (LP_IFACE_CPLEX=ON) these
  # cases run every LP-interface site on CPLEX: node LP, the MIP's and the
  # bilevel layer's auxiliary LPs.  They check the reference optimum, the
  # banner row (the selection reached the run) and that no auxiliary LP
  # failed ([aux-lp] lines); one runs at -j 2.  Other builds must refuse the
  # value before loading the instance.
  if(LP_IFACE_CPLEX)
    macro(add_hbs_test_cplex TEST_NAME INSTANCE_RELPATH TIME_LIMIT SUFFIX)
      _hbs_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT}
                "_lp_backend_cplex${SUFFIX}"
                --solver-arg=--lp-backend --solver-arg=cplex
                --require "^  LP backend +cplex$"
                --forbid "^[[]aux-lp[]]"
                ${ARGN})
    endmacro()
    add_hbs_test_cplex(hbs_T1-6-2            "benchmark-pure-integer/T1-6-2"            60 "")
    add_hbs_test_cplex(hbs_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60 "")
    add_hbs_test_cplex(hbs_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60 "")
    add_hbs_test_cplex(hbs_miblp_20_20_50_0110_15_5 "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 30 "")
    add_hbs_test_cplex(hbs_general20-20-10-20-20-4  "benchmark-interdiction/general20-20-10-20-20-4"  60 "")
    add_hbs_test_cplex(hbs_general20-20-10-20-20-4  "benchmark-interdiction/general20-20-10-20-20-4"  60 "_j2"
                       --threads 2)
  else()
    add_test(
      NAME hbs_lp_backend_cplex_refused
      COMMAND $<TARGET_FILE:highs-bilevel-bin>
              -i "${HBS_INSTANCE_ROOT}/benchmark-pure-integer/T1-6-2"
              --lp-backend cplex
    )
    set_tests_properties(hbs_lp_backend_cplex_refused PROPERTIES
      PASS_REGULAR_EXPRESSION "Invalid --lp-backend 'cplex': expected highs( or highs-upstream)? [(]cplex is not compiled into this build[)]")
  endif()

  # --memory-limit: a (near-)zero cap on the open-node storage estimate stops
  # the solve at the first node with the dedicated status, reporting bounds
  # instead of being killed.  The live available-memory check is not exercised
  # here: it only fires for a process holding >= 1 GB.
  add_test(
    NAME hbs_memory_limit_stop
    COMMAND $<TARGET_FILE:highs-bilevel-bin>
            -i "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_410_8"
            -t 30 --memory-limit 1e-9
  )
  set_tests_properties(hbs_memory_limit_stop PROPERTIES
    PASS_REGULAR_EXPRESSION "Status +Memory limit reached")

  # The node queue's self-check on a 1,400-node tree: every queued stack
  # against the domain's reduction, every pop against the stack queued, and
  # the per-column index against the open nodes' stacks (it aborts with an
  # "HBS_NODE_STACK_CHECK:" message on a mismatch).
  add_test(
    NAME hbs_node_queue_self_check
    COMMAND $<TARGET_FILE:highs-bilevel-bin>
            -i "${HBS_INSTANCE_ROOT}/benchmark-interdiction/OR10x100-0.50_10.dat-50"
            -r lp-lp -t 60 -j 1
  )
  set_tests_properties(hbs_node_queue_self_check PROPERTIES
    ENVIRONMENT "HBS_NODE_STACK_CHECK=1"
    PASS_REGULAR_EXPRESSION "Status +Optimal"
    FAIL_REGULAR_EXPRESSION "HBS_NODE_STACK_CHECK:")

  # Every knob a preset sets has a row in solver_options.md, so a renamed or
  # deleted knob fails here instead of silently measuring the defaults.
  add_test(
    NAME hbs_presets_documented
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_presets.py"
            --presets     "${PROJECT_SOURCE_DIR}/app/presets.cpp"
            --options-doc "${PROJECT_SOURCE_DIR}/highs/bilevel/docs/solver_options.md"
  )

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
  # PASS_REGULAR_EXPRESSION, so the test asserts the diagnostic itself rather
  # than merely a non-zero exit.
  macro(add_hbs_aux_reject NAME PATTERN)
    add_test(
      NAME hbs_aux_reject_${NAME}
      COMMAND $<TARGET_FILE:highs-bilevel-bin>
              -i "${HBS_INSTANCE_ROOT}/malformed/${NAME}" -t 5
    )
    set_tests_properties(hbs_aux_reject_${NAME} PROPERTIES
      PASS_REGULAR_EXPRESSION "${PATTERN}")
  endmacro()
  add_hbs_aux_reject(aux_bad_count
                     "AUX_FILE_PARSER: Trailing characters after the @NUMVARS")
  add_hbs_aux_reject(aux_bad_coeff
                     "AUX_FILE_PARSER: Trailing characters in objective coefficient")

  # ---------------------------------------------------------------------------
  # Lower-level presolve (highs/bilevel/core/ll_presolve.hpp, spec in
  # highs/bilevel/docs/ll_presolve_spec.md).  Hand-built synthetic instances
  # with exactly known optimistic optima (listed in reference_optima.txt), so
  # a presolve reduction that changes the optimum fails hard.  Each instance
  # runs twice: with the gates at their defaults (LL presolve ON) and with
  # HBS_LL_PRESOLVE=off — both must return the same known optimum.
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
  add_hbs_test(hbs_synth_dualfix "synthetic/synth_dualfix" 30)
  # Pins the MPS objective CONSTANT: identical to synth_dualfix but with an
  # objective-row RHS entry, so its optimum is 7.0 rather than 0.0.  A loader
  # that ignores HighsLp::offset_ returns 0.0 here.
  add_hbs_test(hbs_synth_objconst "synthetic/synth_objconst" 30)
  # synth_uh_response (TestUserHeuristics' follower_response regressions):
  # UL min Y - Z + 2W - 100, X, Z in [0,1]; LL max Y + W s.t. RF1: Y <= X,
  # RF3: Y + X/2 <= 1.5, RF2: W <= Z, RF4: W + Z/2 <= 1.5, Y, W >= 0.  On
  # [0,1] X <= 1.5 - X/2, so the follower answers Y = X, W = Z, and the
  # leader objective is X + Z - 100: optimum X = Z = 0, -100.
  add_hbs_test(hbs_synth_uh_response "synthetic/synth_uh_response" 30)
  add_hbs_test(hbs_synth_deadrow "synthetic/synth_deadrow" 30)
  add_hbs_test(hbs_synth_elastic "synthetic/synth_elastic" 30)
  add_hbs_test(hbs_synth_emptyd "synthetic/synth_emptyd" 30)
  _hbs_test(hbs_synth_dualfix "synthetic/synth_dualfix" 30 "_llpoff")
  _hbs_test(hbs_synth_deadrow "synthetic/synth_deadrow" 30 "_llpoff")
  _hbs_test(hbs_synth_elastic "synthetic/synth_elastic" 30 "_llpoff")
  _hbs_test(hbs_synth_emptyd "synthetic/synth_emptyd" 30 "_llpoff")
  # End-to-end optima for the three LL-presolve corners pinned by the unit
  # binary above (C1.b ub release, C1.c elastic flip, Gl/Hl stand-down).
  # Derivations in reference_optima.txt; each also runs an _llpoff arm so the
  # reduction is proven to change no optimum.
  add_hbs_test(hbs_synth_release "synthetic/synth_release" 30)
  add_hbs_test(hbs_synth_c1c     "synthetic/synth_c1c"     30)
  add_hbs_test(hbs_synth_glstand "synthetic/synth_glstand" 30)
  _hbs_test(hbs_synth_release "synthetic/synth_release" 30 "_llpoff")
  _hbs_test(hbs_synth_c1c     "synthetic/synth_c1c"     30 "_llpoff")
  _hbs_test(hbs_synth_glstand "synthetic/synth_glstand" 30 "_llpoff")
  set_tests_properties(
    hbs_synth_dualfix_llpoff_highs_bnb
    hbs_synth_deadrow_llpoff_highs_bnb
    hbs_synth_elastic_llpoff_highs_bnb
    hbs_synth_emptyd_llpoff_highs_bnb
    hbs_synth_release_llpoff_highs_bnb
    hbs_synth_c1c_llpoff_highs_bnb
    hbs_synth_glstand_llpoff_highs_bnb
    PROPERTIES ENVIRONMENT
      "HBS_LL_PRESOLVE=off;HIGHS_COMPL_FBBT_ROUNDS=0")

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
  _hbs_test(hbs_synth_optimistic "synthetic/synth_optimistic" 30 ""
            --require "Duality fixings +1 "
            --require "Dead rows +1$"
            --require "Empty-D rows +1$"
            --require "Dominated bnds +2 ")
  _hbs_test(hbs_synth_optimistic "synthetic/synth_optimistic" 30 "_preset_literature"
            ${_hbs_preset_lit})
  _hbs_test(hbs_synth_optimistic "synthetic/synth_optimistic" 30 "_llbcoff")
  _hbs_test(hbs_synth_optimistic "synthetic/synth_optimistic" 30 "_alloff"
            --solver-arg=-p --solver-arg=off)
  set_tests_properties(hbs_synth_optimistic_llbcoff_highs_bnb PROPERTIES ENVIRONMENT
    "HBS_LL_DEADROWS=0;HBS_LL_ELASTIC=0")
  set_tests_properties(hbs_synth_optimistic_alloff_highs_bnb PROPERTIES ENVIRONMENT
    "HBS_LL_PRESOLVE=0;HBS_UL_PRESOLVE=0;HBS_LAMBDA_DERIVED=0")

  # HBS_COMPL_DUALFIX (HPresolve dualFixing for columns outside every pair):
  # synth_ulfix's leader columns XP, XQ sit in two leader rows each and in no
  # follower row, so only the lock-based dual fixing can remove them (a
  # single-row column would go through the singleton path instead).  The
  # [compl-dualfix] counter proves it fired; the optimum is from
  # reference_optima.txt.
  _hbs_test(hbs_synth_ulfix "synthetic/synth_ulfix" 30 "_dualfix"
            --require "non-member columns fixed by locks: 2$")
  set_tests_properties(hbs_synth_ulfix_dualfix_highs_bnb PROPERTIES ENVIRONMENT
    "HBS_PRESOLVE_TIMING=1")
  # The exemption's finite-bound guard: XF is decoupled and lock-free UPWARD
  # but has no upper bound, so it must NOT be fixed (fixing it at +inf made
  # neos-2746589-doon_0_100 "Primal infeasible or unbounded").  Only XP is.
  # Mutation check: without the guard this instance reports exactly that.
  _hbs_test(hbs_synth_dualfix_inf "synthetic/synth_dualfix_inf" 30 ""
            --require "non-member columns fixed by locks: 1$")
  set_tests_properties(hbs_synth_dualfix_inf_highs_bnb PROPERTIES ENVIRONMENT
    "HBS_PRESOLVE_TIMING=1")

  # SD link-gate C1/C2 coverage: the one link is covered ONLY by the compl-
  # substituted family C1 (open C_p x box, closed D_p y box, finite lambda
  # corner), so the classic-only gate discards the whole -R block while the
  # default gate keeps it.  The gate is the ROOT one (HighsSdRootAggregate;
  # the build-time gate is deleted).  The default arm exercises it AND the
  # builder's C1 emission; the _classicgate arm (HBS_SD_GATE_MIX=0) exercises
  # the root's "skipped: link N has no overestimator" path.  BOTH must return
  # 2.0 -- i.e. the C1 acceptance changes no optimum.  (Derivation:
  # reference_optima.txt.)
  add_hbs_test(hbs_synth_gatemix "synthetic/synth_gatemix" 30)
  _hbs_test(hbs_synth_gatemix "synthetic/synth_gatemix" 30 "_classicgate")
  set_tests_properties(
    hbs_synth_gatemix_classicgate_highs_bnb
    PROPERTIES ENVIRONMENT "HBS_SD_GATE_MIX=0")

  # Auxiliary solves at -j >= 2 (mip/HighsAuxiliarySolve.h).  Every case
  # above runs at -j 1, where a private Highs with threads=1 matches the
  # scheduler; at -j >= 2 run() refuses it, and the SD probe (so the EF row)
  # and every lambda-cleanup LP ran dead -- no objective changes, only the
  # work, which is why a reference-optimum check never saw it.  At -j 2 this
  # instance must still derive the EF row and run lambda-cleanup without a
  # single errored solve.  The --require patterns keep the check from
  # passing vacuously if either feature stops running here for any reason.
  _hbs_test(hbs_general20-20-20-20-20-2
            "benchmark-interdiction/general20-20-20-20-20-2" 30 "_j2"
            --threads 2
            --require "SD root block +.*EF: aggregated row derived"
            --require "[[]lambda-cleanup[]] calls=[1-9]"
            --forbid  "SD root block +.*plain probe solve failed"
            --forbid  "error=[1-9]")
  set_tests_properties(
    hbs_general20-20-20-20-20-2_j2_highs_bnb
    PROPERTIES ENVIRONMENT "HBS_LAMBDA_CLEANUP_STATS=1;HBS_DETERMINISTIC=0")
  # The node-LP engine end to end on the parallel tree (-j 3, wall mode):
  # tree workers each solve their node LPs on their own engine.  The run
  # must reach the reference optimum and at least one backend must report
  # engine answers (PIN_NODE_SPARSE ... status=opt:k with k > 0).
  _hbs_test(hbs_general20-20-20-20-20-2
            "benchmark-interdiction/general20-20-20-20-20-2" 60 "_j3_engine"
            --threads 3 --solver-arg=--parallel-tree
            --require "^PIN_NODE_SPARSE loads=.* status=opt:[1-9]"
            --forbid  "error=[1-9]")
  set_tests_properties(
    hbs_general20-20-20-20-20-2_j3_engine_highs_bnb
    PROPERTIES ENVIRONMENT "HBS_DETERMINISTIC=0;HBS_PIN_NODE_LP=1;HBS_PIN_NODE_LP_REPORT=1")
  # Ordinary MIPs are untouched by the node-LP engine: plain HiGHS on five
  # MIPs, engine default vs HBS_PIN_NODE_LP=0, against the counts of the
  # landing base (check_plain_mip_identity.py).
  if(TARGET highs-bin)
    set(_hbs_highs_exe highs-bin)
  else()
    set(_hbs_highs_exe highs)
  endif()
  add_test(NAME hbs_plain_mip_identity
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_plain_mip_identity.py"
            --highs "$<TARGET_FILE:${_hbs_highs_exe}>"
            --instances "${PROJECT_SOURCE_DIR}/check/instances")
  set_tests_properties(hbs_plain_mip_identity PROPERTIES TIMEOUT 600)

  # Unit test pinning the duality-fixing SIGN CONVENTION (the spec's #1 trap:
  # the fork stores the follower objective dl in MAXIMIZE convention).  Plain
  # assert-style binary; see TestLLPresolve.cpp for the case table.
  add_executable(hbs-test-ll-presolve TestLLPresolve.cpp)
  target_link_libraries(hbs-test-ll-presolve PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-ll-presolve PRIVATE cxx_std_17)
  set_target_properties(hbs-test-ll-presolve PROPERTIES UNITY_BUILD OFF)
  add_test(
    NAME hbs_unit_ll_presolve_signs
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_signs"
  )
  # Same binary, second case table: C1.e (LL rows with D_p == 0).  Separate
  # ctest case so a failure names the RULE, not just the file -- and because
  # this arm builds the KKT dual block, which the sign arm has no need for.
  add_test(
    NAME hbs_unit_ll_presolve_emptyd
    COMMAND hbs-test-ll-presolve --emptyd
            "${HBS_INSTANCE_ROOT}/synthetic/synth_emptyd"
  )
  # C1.d dominated bounds: ub side, lb side, the slack / non-singleton /
  # fixed-side controls, apply_dominated commits + dual-column arithmetic.
  add_test(
    NAME hbs_unit_ll_presolve_domb
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_domb"
  )
  # C1.b forced-row '=' flip beside a dead row, incl. their model lambdas.
  add_test(
    NAME hbs_unit_ll_presolve_forced
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_forced"
  )
  # The dual block C3 used to tighten in the front end: no front-end writer
  # commits lambda_R1's ub (the FBBT is HPresolve's now) or clamps the
  # fixed-side mu (fast0507 wrong-infeasible bug class); elastic gated off.
  add_test(
    NAME hbs_unit_ll_presolve_c3
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_c3"
  )
  # ULPresolve: leader-row FBBT + pure-leader dominated-column fixing.
  add_test(
    NAME hbs_unit_ul_presolve
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_ulpre"
  )
  # C1.b ub-side bound RELEASE: FBBT tightens Y1's ub below its declared
  # bound (release + mu_ub pin), Y2's ub stays attainable (control); the
  # HBS_LL_DEADROWS=0 arm is the mutation check.
  add_test(
    NAME hbs_unit_ll_presolve_release
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_release"
  )
  # C1.c elastic-chain flip + its relax-and-reverify loop: RF1 pins positive
  # (mu_lb_S released) and flips to '=', control row RC is untouched; the
  # HBS_LL_ELASTIC=0 arm is the mutation check.  (The verification loop's
  # drop branch is documented non-constructible through the loader; see the
  # run_c1c header in TestLLPresolve.cpp.)
  add_test(
    NAME hbs_unit_ll_presolve_c1c
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_c1c"
  )
  # Gl/Hl (quadratic follower) stand-down: unit-level, because the .aux
  # loader cannot express nonzero Gl/Hl.  Loads a firing instance, injects a
  # Gl (and separately Hl) nonzero, and asserts enabled() is false, no stat
  # fires, the primal box is untouched and the dual-side appliers no-op; the
  # un-mutated run is the mutation contrast.
  add_test(
    NAME hbs_unit_ll_presolve_glstand
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_glstand"
  )

  # ---------------------------------------------------------------------------
  # Strong-duality (SD) bounding work: HBS_SD_EXACT
  # (HBS_SD_CUT was deleted 2026-09 with the lazy SD separator.  NOTE: these
  # _sdoff arms no longer disable the SURVIVING mechanism -- the -R root
  # aggregation has no off switch, so they now only suppress SD-exact.)
  # (highs/bilevel/core/dual_bound_provider.hpp's DualBoundProvider
  # interface, wired into highs/bilevel/core/kkt_reformulation.hpp's
  # setup_lazy_sd_projected / add_exact_sd_row). Both flags run through the
  # single highs-bilevel binary -- no separate reference solver.
  # ---------------------------------------------------------------------------

  # Unit test: strong duality (primal==dual) + M-validity, on two real
  # gated-network instances VENDORED under instances/ (proven optima in
  # reference_optima.txt) so the regression net is unconditional -- an
  # external-checkout dependency silently skipped them before.
  # (history: docs/sd_capacity_bound.md)
  set(HBS_INTERFIRE_DIR "${HBS_INSTANCE_ROOT}/benchmark-network-interdiction")

  add_executable(hbs-test-sd-bound TestSdBound.cpp)
  target_link_libraries(hbs-test-sd-bound PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-sd-bound PRIVATE cxx_std_17)
  set_target_properties(hbs-test-sd-bound PROPERTIES UNITY_BUILD OFF)

  add_test(
    NAME hbs_unit_sd_bound_tree25
    COMMAND hbs-test-sd-bound "${HBS_INTERFIRE_DIR}/tree-25_1-3-3_001" 100
  )
  add_test(
    NAME hbs_unit_sd_bound_rndgraph25
    COMMAND hbs-test-sd-bound "${HBS_INTERFIRE_DIR}/rndgraph-25_1-3-3_002" 100
  )

  # End-to-end regression for HBS_SD_EXACT, and the only test that would catch
  # the feature silently ceasing to work. --require-optimal is the load-bearing
  # part: baseline reaches the same PRIMAL bound on both instances but cannot
  # close the gap within 30 s (dual 7.97 vs 13, and 7.0 vs 15), so without it a
  # regression to baseline behaviour would still pass the reference-optimum
  # check. With HBS_SD_EXACT=1 both prove optimality in well under a second.
  _hbs_test(hbs_sd_exact_tree25
            "benchmark-network-interdiction/tree-25_1-3-3_001" 30 ""
            --require-optimal)
  _hbs_test(hbs_sd_exact_rndgraph25
            "benchmark-network-interdiction/rndgraph-25_1-3-3_002" 30 ""
            --require-optimal)
  set_tests_properties(
    hbs_sd_exact_tree25_highs_bnb
    hbs_sd_exact_rndgraph25_highs_bnb
    PROPERTIES ENVIRONMENT "HBS_SD_EXACT=1"
  )

  # HBS_PIN_PROBE_ROUTE (M11): the complementarity probe's warm re-solves
  # (its private LP copy past the first, native solve) on the pin engine,
  # checkpointed at the pass base.  Proven optimum, and the probe backend's
  # report must show engine-accepted probe solves (knobs explicit so every
  # ctest mode exercises the route).
  foreach(_inst bmilplib_110_10 bmilplib_410_8)
    _hbs_test(hbs_pin_probe_route_${_inst}
              "benchmark-mixed-integer/${_inst}" 30 ""
              --require-optimal
              --require "PIN_NODE_PROBE level=0 solves=[1-9][0-9]* shaped=[1-9][0-9]* accepted=[1-9]")
    set_tests_properties(hbs_pin_probe_route_${_inst}_highs_bnb PROPERTIES
      ENVIRONMENT "HBS_PIN_NODE_LP=1;HBS_PIN_PROBE_ROUTE=1;HBS_PIN_NODE_LP_REPORT=1")
  endforeach()

  # R9: the probe route's wall-rate guard (HBS_PIN_PROBE_GUARD, default on
  # only in wall mode).  A 5-iteration probe cap makes capped solves; floor 0
  # and a 5-iteration sample force the native sample; ratio 0 forces the
  # native verdict (the engine is released mid-pass, the native solver
  # continues from its own iterate, no rebase), ratio 1e9 the engine verdict
  # (the engine resumes from its checkpoint).  Proven optimum both ways.
  foreach(_v native engine)
    if(_v STREQUAL "native")
      set(_ratio 0)
    else()
      set(_ratio 1e9)
    endif()
    _hbs_test(hbs_pin_probe_guard_${_v}_bmilplib_110_10
              "benchmark-mixed-integer/bmilplib_110_10" 30 ""
              --require-optimal
              --require "PIN_NODE_PROBE_GUARD verdict=${_v} ")
    set_tests_properties(hbs_pin_probe_guard_${_v}_bmilplib_110_10_highs_bnb PROPERTIES
      ENVIRONMENT "HBS_PIN_NODE_LP=1;HBS_PIN_PROBE_ROUTE=1;HBS_PIN_NODE_LP_REPORT=1;HBS_PIN_PROBE_GUARD=1;HBS_PROBE_ITERLIMIT=5;HBS_PIN_PROBE_GUARD_ITERS=5;HBS_PIN_PROBE_GUARD_FLOOR_US=0;HBS_PIN_PROBE_GUARD_RATIO=${_ratio}")
  endforeach()

  # M11c: the route's base re-solve (rebase) keeps its progress across a
  # capped-out solve.  Without it interKP-400-100-4-3 re-solved the base
  # 474 times at the 200-iteration cap, every side then capped out too and
  # the probe decided 1 side instead of 224 (tree 333 -> 445 nodes, 2.6x
  # wall).  Proven optimum, and the probe must still decide (at least) a
  # three-digit number of sides on the engine route.
  _hbs_test(hbs_pin_probe_rebase_interKP-400-100-4-3
            "benchmark-interdiction/interKP-400-100-4-3" 60 ""
            --require-optimal
            --require "Compl. probe +[1-9][0-9][0-9]+ sides decided"
            --require "PIN_NODE_PROBE level=0 solves=[1-9][0-9]* shaped=[1-9][0-9]* accepted=[1-9]")
  set_tests_properties(hbs_pin_probe_rebase_interKP-400-100-4-3_highs_bnb PROPERTIES
    ENVIRONMENT "HBS_PIN_NODE_LP=1;HBS_PIN_PROBE_ROUTE=1;HBS_PIN_NODE_LP_REPORT=1")

  # The probe route keeps the fixings of informative idle batches: the
  # value gate counts propagation refutations and decision cascades as
  # information (without that rule h80x6320d's decided sides fell from 4294
  # to 867, 4292 of them propagation refutations).  Root-only run; the probe
  # must decide a four-digit number of sides.
  _hbs_test(hbs_pin_probe_keeps_idle_fixings_h80x6320d
            "benchmark-mixed-integer/h80x6320d_0_100" 12 ""
            --require "Compl. probe +[1-9][0-9][0-9][0-9]+ sides decided")
  set_tests_properties(hbs_pin_probe_keeps_idle_fixings_h80x6320d_highs_bnb PROPERTIES
    ENVIRONMENT "HBS_PIN_NODE_LP=1;HBS_PIN_PROBE_ROUTE=1")

  # The probe route's decision-value gate (HBS_PROBE_VALUE_GATE, default
  # on).  The base re-solves after decisions must hand out verdicts (moving
  # batches > 0) and the gate must keep a productive pass's fixings on
  # interKP-400-100-4-3.
  _hbs_test(hbs_pin_probe_value_gate_interKP-400-100-4-3
            "benchmark-interdiction/interKP-400-100-4-3" 60 ""
            --require-optimal
            --require "Compl. probe +[1-9][0-9][0-9]+ sides decided"
            --require "value-gate=5 idle/moving batches=[0-9]+/[1-9][0-9]*")
  set_tests_properties(hbs_pin_probe_value_gate_interKP-400-100-4-3_highs_bnb PROPERTIES
    ENVIRONMENT "HBS_PIN_NODE_LP=1;HBS_PIN_PROBE_ROUTE=1;HBS_PROBE_VALUE_GATE=5;HBS_PROBE_TRACE=1")

  # R24: the default value gate (HBS_PROBE_VALUE_GATE=5) stops a pass whose
  # decisions are idle in every sense -- base re-solves without a pivot, no
  # propagation cascade, LP refutations only.  ns1688347: the route decided
  # 30 such sides over all 1376 evals (3.4 s; native 7 sides, 0.9 s).  The
  # gate must hand out idle verdicts only (idle batches >= 1, no moving
  # batch) and stop the pass early: fewer evals and fewer decisions than the
  # same binary with the gate off (HBS_PROBE_VALUE_GATE=0), same proven
  # optimum.  Matched control, not absolute counts: the decided count and
  # whether a side is aborted at a verdict or by the ordinary stall limit
  # follow the LP pivot path (macOS ARM64 / FMA contraction: 16 decided,
  # gate-aborts 0 vs 1 on x86-64; control 30-31 decided).
  add_test(NAME hbs_pin_probe_value_gate_ns1688347_highs_bnb
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_probe_matched.py"
            --solver "$<TARGET_FILE:highs-bilevel-bin>"
            --instance "${HBS_INSTANCE_ROOT}/benchmark-pure-integer/ns1688347_0_100"
            --common "HBS_PIN_NODE_LP=1;HBS_PIN_PROBE_ROUTE=1;HBS_PROBE_TRACE=1"
            --test "HBS_PROBE_VALUE_GATE=5" --control "HBS_PROBE_VALUE_GATE=0"
            --require "value-gate=5 idle/moving batches=[1-9][0-9]*/0 "
            --expect "decided<control" --expect "scanned<control")
  set_tests_properties(hbs_pin_probe_value_gate_ns1688347_highs_bnb PROPERTIES TIMEOUT 300)

  # R24: the route's cap-out run counts misses (HBS_PROBE_CAPOUT_MISSRUN=1):
  # a forced side that converges without refuting re-pauses the LP instead
  # of lifting the pause.  neos-1337307_50_50 (all decisions from
  # propagation): the fallback scan must re-pause after converged misses,
  # keep every side the same binary decides without the miss run
  # (HBS_PROBE_CAPOUT_MISSRUN=0) and prove the optimum.  The side count
  # itself follows the pivot path (6 on x86-64, 4 on macOS ARM64 and with
  # FMA contraction, in both arms), so it is compared with that control.
  # The cap-out needs the perturbed probe LPs (m = 7108): with
  # HBS_PIN_PERTURB_MAX_ROWS=5000 the probe never caps out (same decided
  # sides and optimum, no trigger line), so the size gate is pinned.
  # The 50_50 split differs from the vendored neos-1337307_0_100 only in its
  # .aux: the model is that fixture's .mps.gz, copied next to the .aux in the
  # build tree.
  set(_hbs_neos5050 "${CMAKE_CURRENT_BINARY_DIR}/instances/neos-1337307_50_50")
  configure_file("${HBS_INSTANCE_ROOT}/benchmark-pure-integer/neos-1337307_0_100.mps.gz"
                 "${_hbs_neos5050}.mps.gz" COPYONLY)
  configure_file("${HBS_INSTANCE_ROOT}/benchmark-pure-integer/neos-1337307_50_50.aux"
                 "${_hbs_neos5050}.aux" COPYONLY)
  add_test(NAME hbs_pin_probe_capout_missrun_neos-1337307_highs_bnb
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_probe_matched.py"
            --solver "$<TARGET_FILE:highs-bilevel-bin>"
            --instance "${_hbs_neos5050}"
            --common "HBS_PIN_NODE_LP=1;HBS_PIN_PROBE_ROUTE=1;HBS_PROBE_TRACE=1;HBS_PIN_PERTURB_MAX_ROWS=10000"
            --test "HBS_PROBE_CAPOUT_MISSRUN=1" --control "HBS_PROBE_CAPOUT_MISSRUN=0"
            --require "LP paused again for [0-9]+ evals after a converged miss"
            --require "Compl. probe +[1-9][0-9]* sides? decided"
            --expect "decided>=control")
  set_tests_properties(hbs_pin_probe_capout_missrun_neos-1337307_highs_bnb PROPERTIES TIMEOUT 300)

  # Brute force (brief Section 6, test 2): small hand-built synthetic
  # instance (n<=15), enumerate every binary leader assignment, and check
  # the real B&C solver (both sd_cut and the exact HBS_SD_EXACT row)
  # reproduces the enumerated optimum. Soundness guard
  # only -- baseline already solves this instance at 0 nodes, so it cannot
  # show the feature helping; see TestSdBruteForce.cpp's SCOPE note and the
  # instance derivation.
  # Cut-validity acceptance test (review backlog par.8's top item): construct
  # verified bilevel-feasible points of the KKT model, run the solver with
  # the per-cut checker (HIGHS_COMPL_CUT_CHECK_SOL) armed on each, assert
  # cuts were generated (vacuity guard via the checker's own tally) and none
  # violated.  miblp_20_20_50_0110_15_5: complementarity cuts fire reliably
  # at the root there under -p off, and the instance is seconds-fast.
  add_executable(hbs-test-cut-validity TestCutValidity.cpp)
  target_link_libraries(hbs-test-cut-validity PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-cut-validity PRIVATE cxx_std_17)
  set_target_properties(hbs-test-cut-validity PROPERTIES UNITY_BUILD OFF)
  add_test(
    NAME hbs_unit_cut_validity
    COMMAND hbs-test-cut-validity
            "${HBS_INSTANCE_ROOT}/benchmark-pure-integer/miblp_20_20_50_0110_15_5"
            "$<TARGET_FILE:highs-bilevel-bin>"
            "${CMAKE_CURRENT_SOURCE_DIR}/reference_optima.txt"
  )
  # Second arm on a row-pair-heavy mixed-integer instance, so the row-pair
  # cut lanes get their own vacuity-guarded run (miblp above is the
  # column-pair-dominated shape).
  add_test(
    NAME hbs_unit_cut_validity_rowpair
    COMMAND hbs-test-cut-validity
            "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
            "$<TARGET_FILE:highs-bilevel-bin>"
            "${CMAKE_CURRENT_SOURCE_DIR}/reference_optima.txt"
  )

  add_executable(hbs-test-sd-bruteforce TestSdBruteForce.cpp)
  target_link_libraries(hbs-test-sd-bruteforce PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-sd-bruteforce PRIVATE cxx_std_17)
  set_target_properties(hbs-test-sd-bruteforce PROPERTIES UNITY_BUILD OFF)
  add_test(
    NAME hbs_unit_sd_bruteforce
    COMMAND hbs-test-sd-bruteforce
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdbrute"
            "$<TARGET_FILE:highs-bilevel-bin>"
  )
  # Same instance with the leader declared CONTINUOUS in the MPS: the
  # certificate gating HBS_SD_EXACT is purely structural (declared types in
  # data_ are meaningless under -r lp-lp), so it must fire here too -- this
  # guards against reintroducing a declared-type check.
  add_test(
    NAME hbs_unit_sd_bruteforce_cont
    COMMAND hbs-test-sd-bruteforce
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdbrute_cont"
            "$<TARGET_FILE:highs-bilevel-bin>"
  )
  # Continuous leader + a SECOND, nested integer budget row (sum y <= 2
  # beside sum y <= 1): laminar unit rows with integral rhs keep the
  # leader polytope integral, so the certificate must STILL fire -- this
  # pins the laminar generalization against regressing to a blunt
  # "exactly one UL row" refusal.
  add_test(
    NAME hbs_unit_sd_bruteforce_twobud
    COMMAND hbs-test-sd-bruteforce
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdbrute_twobud"
            "$<TARGET_FILE:highs-bilevel-bin>"
  )

  # Negative twins (TestSdCertRefusal.cpp): three near-miss variants of
  # synth_sdbrute_cont, each violating one leg of the box+integral-
  # cardinality claim, must make leader_binarization_certified() REFUSE and
  # the solver reproduce the true (fractional-leader) LP-LP optimum. Each
  # variant produced a wrong proven-"Optimal" or a false "Infeasible" when
  # the certificate lacked its guard.
  add_executable(hbs-test-sd-cert-refusal TestSdCertRefusal.cpp)
  target_compile_features(hbs-test-sd-cert-refusal PRIVATE cxx_std_17)
  set_target_properties(hbs-test-sd-cert-refusal PROPERTIES UNITY_BUILD OFF)
  add_test(
    NAME hbs_unit_sd_cert_refusal_ulrow
    COMMAND hbs-test-sd-cert-refusal
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdcert_ulrow"
            "$<TARGET_FILE:highs-bilevel-bin>" "2.5"
  )
  add_test(
    NAME hbs_unit_sd_cert_refusal_fracphi
    COMMAND hbs-test-sd-cert-refusal
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdcert_fracphi"
            "$<TARGET_FILE:highs-bilevel-bin>" "2.5"
  )
  add_test(
    NAME hbs_unit_sd_cert_refusal_lbbox
    COMMAND hbs-test-sd-cert-refusal
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdcert_lbbox"
            "$<TARGET_FILE:highs-bilevel-bin>" "2.0"
  )
  # mixrow / nonlam pin the two f18d506ec refusal legs no other test
  # exercises: a UL row mixing a pure-leader column with a linking var
  # (only-linking-vars leg), and overlapping non-nested supports
  # {Y1,Y2} / {Y2,Y3} with integer rhs (laminarity leg -- an interval
  # structure that happens to be TU, so refusal is conservative and both
  # arms agree on the same optimum of 1).
  add_test(
    NAME hbs_unit_sd_cert_refusal_mixrow
    COMMAND hbs-test-sd-cert-refusal
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdcert_mixrow"
            "$<TARGET_FILE:highs-bilevel-bin>" "1.0"
  )
  add_test(
    NAME hbs_unit_sd_cert_refusal_nonlam
    COMMAND hbs-test-sd-cert-refusal
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdcert_nonlam"
            "$<TARGET_FILE:highs-bilevel-bin>" "1.0"
  )

  # ---------------------------------------------------------------------------
  # Root SD aggregation: the PERMANENT-row delivery contract
  # (TestSdRootAggDelivery.cpp).  synth_nolink's lower level has no row
  # mentioning a leader variable, so setup_sd_aggregate_root_template
  # installs a template with a full base form and ZERO links -- the
  # degenerate-linear delivery branch of HighsSdRootAggregate, which no
  # curated instance reaches.  That branch used to set its one-shot latch and
  # log a successful append without checking addRow's return, while being fed
  # an UNMAPPED (original-KKT-space) template, because remapSdTemplate was
  # gated on the template having links.  The test asserts the claim matches
  # the model: rows(append on) == rows(append off) + rows claimed.
  add_executable(hbs-test-sd-rootagg-delivery TestSdRootAggDelivery.cpp)
  target_compile_features(hbs-test-sd-rootagg-delivery PRIVATE cxx_std_17)
  set_target_properties(hbs-test-sd-rootagg-delivery PROPERTIES UNITY_BUILD OFF)
  add_test(
    NAME hbs_unit_sd_rootagg_delivery
    COMMAND hbs-test-sd-rootagg-delivery
            "${HBS_INSTANCE_ROOT}/synthetic/synth_nolink"
            "$<TARGET_FILE:highs-bilevel-bin>" "-1.0"
  )
  # End-to-end twin: the same instance through the ordinary reference-optimum
  # driver.  Catches a wrong optimum / false Infeasible from a row delivered
  # onto the wrong columns, which is the in-range variant of the same defect.
  add_hbs_test(hbs_synth_nolink "synthetic/synth_nolink" 30)

  # ---------------------------------------------------------------------------
  # Regression: SD-bounding flags pinned OFF => the pre-SD behavior stays
  # reproducible across the existing vendored instance subset (no new
  # instances needed). NOT the defaults (HBS_SD_EXACT defaults ON): this
  # guards the =0 escape hatch, so a change to the flag-off path cannot
  # slip through while attention is on the flag-on path.
  # ---------------------------------------------------------------------------
  macro(add_hbs_test_sdoff TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _hbs_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "_sdoff")
  endmacro()
  add_hbs_test_sdoff(hbs_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
  add_hbs_test_sdoff(hbs_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
  add_hbs_test_sdoff(hbs_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)
  set_tests_properties(
    hbs_T1-6-2_sdoff_highs_bnb
    hbs_hp1.dat-100_sdoff_highs_bnb
    hbs_interdiction55-10_sdoff_highs_bnb
    PROPERTIES ENVIRONMENT "HBS_SD_EXACT=0"
  )


  # ---------------------------------------------------------------------------
  # Root primal stack (HBS_ROOT_PRIMAL: dual-vertex search, complementarity
  # RINS, root lambda overlay; docs/heuristics.md).
  #  * _rootprimal: the reference optimum with the whole stack on.
  #  * rootprimal_alive: the DVS lane and CLNS actually run (cost lines,
  #    HBS_ROOT_PRIMAL_LOG=1), the optimum is held on the first B&B row, and
  #    two runs give the same deterministic fingerprint (the stack is
  #    budgeted by deterministic effort).  general20-20-10-20-20-4: the lane
  #    finds the optimum at the root, CLNS searches an exhausted
  #    neighbourhood after it; 0.2 s.
  #  * rootprimal_off: with every part DISABLED nothing of the stack runs
  #    (the log knob is on, so any part that ran would print its line).
  #    The stack is default ON, so this arm names each knob explicitly --
  #    there is no umbrella switch to leave unset.
  # ---------------------------------------------------------------------------
  add_hbs_test(hbs_general20-20-10-20-20-4_rootprimal
               "benchmark-interdiction/general20-20-10-20-20-4" 60)
  add_test(
    NAME hbs_rootprimal_alive
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_primal.py"
            --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
            --instance "${HBS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
            --expect-tag "[dvs-rootlp]" --expect-tag "[clns]"
            --root-opt -201.5135135 --repeat 2
  )
  set_tests_properties(hbs_rootprimal_alive
    PROPERTIES ENVIRONMENT "HBS_ROOT_PRIMAL_LOG=1")
  add_test(
    NAME hbs_rootprimal_off
    COMMAND $<TARGET_FILE:highs-bilevel-bin>
            -i "${HBS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
            -r lp-lp -j 1 -t 30
  )
  set_tests_properties(hbs_rootprimal_off PROPERTIES
    ENVIRONMENT "HBS_ROOT_PRIMAL_LOG=1;HBS_DVS=0;HBS_DVS_ROOTLP=0;HBS_DVS_NOPOINT=0;HBS_CLNS=0;HBS_ROOT_OVERLAY=0"
    FAIL_REGULAR_EXPRESSION "\\[(dvs|clns|root-overlay|root-stack)"
    PASS_REGULAR_EXPRESSION "Status +Optimal")
  #  * dvs_nopoint_repro: mine-90-10_50_50 is bilevel infeasible (exit 2), so
  #    no point exists and the no-point DVS fallback runs its feasibility
  #    phase to its cap (result=time-nofeas), stopping its last elastic LP on
  #    work.  Four runs must give the same fingerprint (lp_iters, ticks,
  #    effort): the cap used to be sized from -t minus the WALL preparation
  #    time, which moved that last LP's stop with machine load (#27).
  #    HBS_DVS_TIME=0.02 makes the root LP (~0.1 effort s) "too expensive"
  #    for the root-LP DVS lane (> 4 x its cap), so the lane is skipped and
  #    the EARLY no-point fallback runs on every platform.  Without it the
  #    fallback ran only where the lane ended on gap-lp-fail (macOS arm64);
  #    on Linux x86-64 the lane ends time-nofeas, the root then proves
  #    infeasibility and no fallback runs at all.  The expect-tag makes a
  #    missing fallback a FAILURE, never a skip.  -t 12 (cap 1.2 effort s,
  #    ~2 s a run) is a limit where the old cap stopped the last LP mid-solve
  #    on both platforms (ccbc00dc6e, repeated runs: lp_iters 11,942-11,972
  #    on macOS arm64, 11,310-11,312 on Linux x86-64); at other limits it
  #    can end between LPs and reproduce by luck.
  add_test(
    NAME hbs_dvs_nopoint_repro
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_primal.py"
            --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
            --instance "${HBS_INSTANCE_ROOT}/benchmark-pure-integer/mine-90-10_50_50"
            --time-limit 12 --expect-exit 2 --expect-tag "[dvs-nopoint]"
            --repeat 4
  )
  set_tests_properties(hbs_dvs_nopoint_repro
    PROPERTIES ENVIRONMENT "HBS_ROOT_PRIMAL_LOG=1;HBS_DVS_TIME=0.02")
  # Node PADM stops on its WORK budget under HBS_DETERMINISTIC
  # (check_node_padm_budget.py; docs/determinism.md, "Node-PADM work
  # budget").  neos-1337307_0_100's node-PADM 1st block refactorizes every
  # few iterations, so update ticks alone miss most of its work.
  #  * work_budget: with HBS_TICKS_PER_SEC=1e6 the clamp binds inside the
  #    first block solve, at 1x the budget with an incumbent and at the 5x
  #    safety clamp without one (both overshot 17-40x before).
  #  * load: at the default rate, two runs, one with every core busy, give
  #    the same node-PADM runs, work and tree, and no run ends on its wall
  #    cap (before, on macOS arm64: the per-call wall cap ended the
  #    INVERT-heavy run, and its work and the run count moved with load).
  #    Linux x86-64 does not reach that solve in these 100 nodes, so there
  #    it is a plain reproducibility check.
  add_test(NAME hbs_node_padm_work_budget
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
      budget "$<TARGET_FILE:highs-bilevel-bin>" "${HBS_INSTANCE_ROOT}")
  add_test(NAME hbs_node_padm_load_independent
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
      load "$<TARGET_FILE:highs-bilevel-bin>" "${HBS_INSTANCE_ROOT}")
  # PADM's one work measure, update + build/64 + 0.25 x scan entries
  # (PRICE/CHUZC/CHUZR), read by the clamp callback and charged by
  # synthetic_ticks() alike (docs/determinism.md, "PADM work measure"):
  #  * work_measure: deterministic, node PADM at every node; every traced
  #    block solve obeys the formula, callback and charge agree, and an
  #    INVERT-bound solve occurs.
  #  * work_wall: wall mode with and without an incumbent; no tick clamp,
  #    the same measure, and per-call wall limits on the persistent models.
  add_test(NAME hbs_padm_work_measure
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
      measure "$<TARGET_FILE:highs-bilevel-bin>" "${HBS_INSTANCE_ROOT}")
  # mod010-0.500000's wide 1st PADM block: pricing-dominated solves are
  # charged their PRICE/CHUZC/CHUZR work, and a clamp between the factor
  # work and the full work stops the root 1st block.
  add_test(NAME hbs_padm_scan_work
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
      scan "$<TARGET_FILE:highs-bilevel-bin>" "${HBS_INSTANCE_ROOT}")
  add_test(NAME hbs_padm_work_wall
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
      wall "$<TARGET_FILE:highs-bilevel-bin>" "${HBS_INSTANCE_ROOT}")
  # The serial root PADM tick-clamps every block solve at 1x the remaining
  # budget under HBS_DETERMINISTIC (docs/determinism.md, "Root-PADM work
  # budget"), and a stalled run stops at the penalty stall
  # (docs/heuristics.md, "PADM penalty stall"): on neos-1337307_0_100 seed 1
  # (Linux x86-64) the 1st block re-solve after the jump to the maximum
  # penalty ran to the -t deadline before.  Every root run must end within
  # one block-solve step of its tick limit, the stalled attempt far below
  # it, the alternate-seed run must find its point, and at a tiny policy
  # rate the clamp must stop a run on its ticks.
  add_test(NAME hbs_padm_root_work_budget
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
      root "$<TARGET_FILE:highs-bilevel-bin>" "${HBS_INSTANCE_ROOT}")

  # Default search policies fire where they were measured to fire
  # (check_policy_gates.py): the "auto" face selector turns on once
  # (OR10x100-0.50_10.dat-50), the root dense-cut rule refuses cuts
  # (bmilplib_410_8), anchored long-row lookups equal full scans
  # (nexp-150-20-8-5_0_100, HBS_PROP_ROW_ANCHOR_SHADOW), the probe survivor
  # skip skips (OR10x100-0.50_10.dat-50), and root PADM finds the optimum of
  # nursesched-sprint02_0_100 on seed 0.
  foreach(_mode IN ITEMS face dense anchor survivor root-padm)
    add_test(NAME "hbs_policy_gate_${_mode}"
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_policy_gates.py"
        ${_mode} "$<TARGET_FILE:highs-bilevel-bin>" "${HBS_INSTANCE_ROOT}")
    set_tests_properties("hbs_policy_gate_${_mode}" PROPERTIES TIMEOUT 300)
  endforeach()

  # ---------------------------------------------------------------------------
  # User-defined bilevel heuristics (highs/bilevel/core/bilevel_heuristic.h,
  # HiGHSBilevelSolver::add_heuristic; design record
  # highs/bilevel/docs/user_heuristics_plan.md).  TestUserHeuristics.cpp runs
  # each case's solve in a child process and asserts on what its heuristics
  # observed AND on the log (table row order, injection star, Src letter).
  # ---------------------------------------------------------------------------
  add_executable(hbs-test-user-heur TestUserHeuristics.cpp)
  target_compile_features(hbs-test-user-heur PRIVATE cxx_std_17)
  set_target_properties(hbs-test-user-heur PROPERTIES UNITY_BUILD OFF)
  # The test starts std::threads itself; see unit_tests in ../CMakeLists.txt.
  find_package(Threads REQUIRED)
  target_link_libraries(hbs-test-user-heur PRIVATE ${PROJECT_NAMESPACE}::highs
    Threads::Threads)
  set(HBS_UH_GEN "${HBS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4")
  set(HBS_UH_HP1 "${HBS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100")
  # the completion is bilevel feasible at the root LP leader here, and the
  # root incumbent survives to the first tree-table row (its Src letter)
  set(HBS_UH_MIBLP "${HBS_INSTANCE_ROOT}/benchmark-pure-integer/miblp_20_20_50_0110_15_5")
  macro(add_hbs_user_heur CASE INSTANCE)
    add_test(NAME hbs_user_heur_${CASE}
             COMMAND hbs-test-user-heur ${CASE} "${INSTANCE}"
                     "$<TARGET_FILE:highs-bilevel-bin>")
  endmacro()
  add_hbs_user_heur(order   "${HBS_UH_GEN}")   # registrations, kFirst vs kLast
  add_hbs_user_heur(node    "${HBS_UH_GEN}")   # kNode dispatch, freq, depth
  add_hbs_user_heur(sepa    "${HBS_UH_GEN}")   # kRootSepaRound + its pool
  add_hbs_user_heur(rootdone "${HBS_UH_GEN}")  # kRootDone second pass
  add_hbs_user_heur(nodeaccept "${HBS_UH_MIBLP}") # node kAccepted + re-arm
  add_hbs_user_heur(bogus   "${HBS_UH_GEN}")   # rejected point moves nothing
  add_hbs_user_heur(det     "${HBS_UH_MIBLP}") # tick-budgeted services: load-independent
  add_hbs_user_heur(flooddet "${HBS_UH_HP1}")  # det mode: per-call certification limit
  add_hbs_user_heur(primal  "${HBS_INSTANCE_ROOT}/benchmark-network-interdiction/tree-25_1-3-3_001") # dual completion w/o pairs (SD-exact)
  add_hbs_user_heur(primaldeadline "${HBS_INSTANCE_ROOT}/benchmark-network-interdiction/tree-25_1-3-3_001") # completion refused past -t
  add_hbs_user_heur(respopt "${HBS_UH_GEN}")  # kOk responses = follower optimum (independent LP)
  add_test(NAME hbs_user_heur_respopt_hp1
           COMMAND hbs-test-user-heur respopt "${HBS_UH_HP1}"
                   "$<TARGET_FILE:highs-bilevel-bin>")
  add_hbs_user_heur(response "${HBS_INSTANCE_ROOT}/synthetic/synth_uh_response") # constant + seed
  add_hbs_user_heur(nodebudget "${HBS_UH_MIBLP}") # node certifications charged
  add_hbs_user_heur(flood   "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_410_8") # bounded certification
  add_hbs_user_heur(nodepub "${HBS_UH_GEN}")   # user-owned node cadence
  add_hbs_user_heur(nodeindep "${HBS_UH_GEN}") # own budget past the kill switch
  set_tests_properties(hbs_user_heur_nodeindep PROPERTIES
    ENVIRONMENT "HBS_NODE_HEUR_DRY_MAX=1")
  add_hbs_user_heur(cap     "${HBS_UH_GEN}")   # per-call cap, should_stop
  add_hbs_user_heur(throw   "${HBS_UH_GEN}")   # isolation + disable
  add_hbs_user_heur(accept  "${HBS_UH_MIBLP}") # injected point, Src letter
  add_hbs_user_heur(reject  "${HBS_UH_GEN}")   # not follower-optimal -> refused
  add_hbs_user_heur(invalid "${HBS_UH_GEN}")   # sizes / NaN -> kInvalid
  # The det case and hbs_node_padm_load_independent load every core with
  # busy threads; the cases that assert wall-clock budgets must not run
  # beside them.
  set_tests_properties(hbs_user_heur_det hbs_user_heur_cap hbs_user_heur_flood
    hbs_user_heur_flooddet hbs_user_heur_nodepub hbs_user_heur_sepa
    hbs_user_heur_throw hbs_node_padm_load_independent
    PROPERTIES RESOURCE_LOCK hbs_user_heur_cpu)
  # Default portfolio unchanged: no-op registrations leave the built-in log
  # (everything but timings and the user rows) identical to highs-bilevel's.
  add_test(NAME hbs_user_heur_portfolio_general20
           COMMAND hbs-test-user-heur portfolio "${HBS_UH_GEN}"
                   "$<TARGET_FILE:highs-bilevel-bin>")
  add_test(NAME hbs_user_heur_portfolio_hp1
           COMMAND hbs-test-user-heur portfolio "${HBS_UH_HP1}"
                   "$<TARGET_FILE:highs-bilevel-bin>")
  # Options::builtin_root_heuristics(false) (--no-builtin-root-heur): the
  # reference optima still, with no built-in root engine in the table.
  macro(add_hbs_test_nobuiltin TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _hbs_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "_nobuiltin"
              --solver-arg=--no-builtin-root-heur
              --require "^  Root heuristics +built-in off"
              --forbid  "^  [ *] (Completion|Polish|PADM|DVS|CLNS)(?! [(]nodes[)])")
  endmacro()
  add_hbs_test_nobuiltin(hbs_user_heur_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
  add_hbs_test_nobuiltin(hbs_user_heur_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"       60)
  add_hbs_test_nobuiltin(hbs_user_heur_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)
  # here also: node PADM is NOT a root heuristic and must still run (it
  # builds its instance lazily); warm-up 0 so it fires on this short solve
  _hbs_test(hbs_user_heur_general20-20-10-20-20-4
            "benchmark-interdiction/general20-20-10-20-20-4" 60 "_nobuiltin"
            --solver-arg=--no-builtin-root-heur
            --require "^  Root heuristics +built-in off"
            --require "^ +PADM [(]nodes[)] +[1-9]"
            --forbid  "^  [ *] (Completion|Polish|PADM|DVS|CLNS)(?! [(]nodes[)])")
  set_tests_properties(hbs_user_heur_general20-20-10-20-20-4_nobuiltin_highs_bnb
    PROPERTIES ENVIRONMENT "HBS_NODE_HEUR_START=0")
  add_hbs_test_nobuiltin(hbs_user_heur_bmilplib_110_10   "benchmark-mixed-integer/bmilplib_110_10"  30)
  add_hbs_test_nobuiltin(hbs_user_heur_miblp_20_20_50_0110_15_5
                         "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 60)
  # The standalone example (examples/bilevel_user_heuristic.cpp), when built.
  if(TARGET bilevel_user_heuristic)
    add_test(NAME hbs_user_heur_example
             COMMAND bilevel_user_heuristic "${HBS_UH_HP1}" 60)
    set_tests_properties(hbs_user_heur_example PROPERTIES
      PASS_REGULAR_EXPRESSION "leader-bound-walk: [1-9][0-9]* call")
    add_test(NAME hbs_user_heur_example_nobuiltin
             COMMAND bilevel_user_heuristic "${HBS_UH_GEN}" 60 --no-builtin)
    set_tests_properties(hbs_user_heur_example_nobuiltin PROPERTIES
      PASS_REGULAR_EXPRESSION "status Optimal, objective -201[.]51")
  endif()

  # ComplementarityBranchingPolicy (mip/HighsComplementarityBranching.h):
  # registry + option resolution, the built-in rules on controlled candidate
  # lists (tie-breaking, tiny products, pseudocost fallback, lambda-cleanup
  # re-rank, leverage promotion), and end-to-end solves of small pair models
  # with policies registered BY NAME through the public API -- an example
  # rule, a recording rule asserting the engine's candidate contract (row
  # pairs, upper-side pairs, the pin flip), and abstaining / out-of-range
  # rules the engine's safety net must absorb.  Catch2, like check/'s suite.
  add_executable(hbs-test-node-lp-trace TestNodeLpTrace.cpp)
  target_link_libraries(hbs-test-node-lp-trace PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_include_directories(hbs-test-node-lp-trace PRIVATE "${PROJECT_SOURCE_DIR}/extern/catch")
  target_compile_features(hbs-test-node-lp-trace PRIVATE cxx_std_17)
  set_target_properties(hbs-test-node-lp-trace PROPERTIES UNITY_BUILD OFF)
  add_test(NAME hbs_unit_node_lp_trace COMMAND hbs-test-node-lp-trace)
  add_test(NAME hbs_node_lp_trace_integration
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_lp_trace.py"
      "$<TARGET_FILE:highs-bilevel-bin>" "$<TARGET_FILE:highs-node-lp-replay>"
      "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10")
  set_tests_properties(hbs_node_lp_trace_integration PROPERTIES TIMEOUT 240)
  add_executable(hbs-test-lambda-sparse TestLambdaCleanupSparse.cpp)
  target_link_libraries(hbs-test-lambda-sparse PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-lambda-sparse PRIVATE cxx_std_17)
  set_target_properties(hbs-test-lambda-sparse PROPERTIES UNITY_BUILD OFF)
  add_test(NAME hbs_unit_lambda_sparse COMMAND hbs-test-lambda-sparse)
  set_tests_properties(hbs_unit_lambda_sparse PROPERTIES TIMEOUT 120
    ENVIRONMENT "HBS_LAMBDA_CLEANUP_STATS=1")
  add_test(NAME hbs_lambda_sparse_identity
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_sparse.py"
      "$<TARGET_FILE:highs-bilevel-bin>"
      "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10")
  add_test(NAME hbs_lambda_sparse_parallel
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_sparse.py"
      "$<TARGET_FILE:highs-bilevel-bin>"
      "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10" --parallel)
  set_tests_properties(hbs_lambda_sparse_identity hbs_lambda_sparse_parallel
    PROPERTIES TIMEOUT 240)
  # Backend coverage: the trace is a tuned-`highs` feature and must refuse
  # elsewhere; the sparse cleanup route is neutral and must keep each
  # backend's own ON/OFF identity.
  foreach(_backend IN LISTS _budget_backends)
    if(NOT _backend STREQUAL "highs")
      add_test(NAME "hbs_node_lp_trace_refusal_${_backend}"
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_lp_trace.py"
          "$<TARGET_FILE:highs-bilevel-bin>" "$<TARGET_FILE:highs-node-lp-replay>"
          "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10" "${_backend}")
      add_test(NAME "hbs_lambda_sparse_identity_${_backend}"
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_sparse.py"
          "$<TARGET_FILE:highs-bilevel-bin>"
          "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
          --backend "${_backend}")
      set_tests_properties("hbs_node_lp_trace_refusal_${_backend}"
        "hbs_lambda_sparse_identity_${_backend}" PROPERTIES TIMEOUT 240)
    endif()
  endforeach()
  # Warm re-solve persistence reuses: they fire, the persistence check passes
  # (and fails under corruption) with a stable replay digest, and a full
  # solve keeps the optimum.
  add_test(NAME hbs_ekk_persist_integration
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_ekk_persist.py"
      "$<TARGET_FILE:highs-bilevel-bin>" "$<TARGET_FILE:highs-node-lp-replay>"
      "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
      "${HBS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4")
  set_tests_properties(hbs_ekk_persist_integration PROPERTIES TIMEOUT 600)
  # A captured solve replays with zero mismatches and the row-wise position
  # update counts or positions; the [highs_lp_solver] unit cases (run by
  # unit_tests_all) compare positioned updates with a scanning oracle.
  add_test(NAME hbs_ekk_ar_position_integration
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_ar_position.py"
      "$<TARGET_FILE:highs-bilevel-bin>" "$<TARGET_FILE:highs-node-lp-replay>"
      "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10")
  set_tests_properties(hbs_ekk_ar_position_integration PROPERTIES TIMEOUT 600)

  # The probe-propagation speedups (row range pre-test and its relative
  # clause, two-sided row scan, fused capacity threshold, lambda-probe
  # dual-first scan) keep full solves bit-identical,
  # in lp-lp, mip-lp and a plain MIP, and their shadows find no mismatch.
  if(TARGET highs-bin)
    add_test(NAME hbs_lambda_probe_propagation_identity
      COMMAND ${Python3_EXECUTABLE}
        "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_probe_propagation.py"
        "$<TARGET_FILE:highs-bilevel-bin>" "$<TARGET_FILE:highs-bin>"
        "${HBS_INSTANCE_ROOT}" "${PROJECT_SOURCE_DIR}/check/instances/bell5.mps")
    set_tests_properties(hbs_lambda_probe_propagation_identity PROPERTIES
      TIMEOUT 900)
  endif()


  # Face-canonical LP lane (R39): HBS_FACE_CANON_STATS keeps forced-face
  # solves bit-identical; the node-basis start rule fires on the cleanup
  # lane and natively and keeps the optimum.
  add_test(NAME hbs_face_lane_start
    COMMAND ${Python3_EXECUTABLE}
      "${CMAKE_CURRENT_SOURCE_DIR}/check_face_lane.py"
      "$<TARGET_FILE:highs-bilevel-bin>" "${HBS_INSTANCE_ROOT}"
      "${CMAKE_CURRENT_SOURCE_DIR}/reference_optima.txt")
  set_tests_properties(hbs_face_lane_start PROPERTIES TIMEOUT 600)

  # R96 (R91 S9): an engine-off arm.  The same instance with the node-LP
  # engine on (default) and off (HBS_PIN_NODE_LP=0, the native pair-tree
  # path) must prove the same status and objective (and the reference
  # optimum where known); the ON arm must have answered node LPs on the
  # engine.  The R88 parent start is covered by parentStartWrongSign in
  # hbs_unit_pin_node_lp (none of these small instances triggers it).
  foreach(_case "benchmark-interdiction/interKP-400-100-4-3"
                "benchmark-interdiction/general20-20-20-20-20-2")
    get_filename_component(_name "${_case}" NAME)
    add_test(NAME hbs_pin_engine_off_matched_${_name}
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_engine_off_matched.py"
              --solver "$<TARGET_FILE:highs-bilevel-bin>"
              --instance "${HBS_INSTANCE_ROOT}/${_case}" --time-limit 60)
    set_tests_properties(hbs_pin_engine_off_matched_${_name} PROPERTIES TIMEOUT 300)
  endforeach()

  add_executable(hbs-test-compl-branching TestComplementarityBranching.cpp)
  target_link_libraries(hbs-test-compl-branching PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_include_directories(hbs-test-compl-branching PRIVATE
    "${PROJECT_SOURCE_DIR}/extern/catch")
  target_compile_features(hbs-test-compl-branching PRIVATE cxx_std_17)
  set_target_properties(hbs-test-compl-branching PROPERTIES UNITY_BUILD OFF)
  add_test(NAME hbs_unit_compl_branching COMMAND hbs-test-compl-branching)
  # The face LP of the branching-point strategy stopped before any simplex
  # work (HBS_FACE_CANON_ITERS=0) falls back to the node point.
  add_test(NAME hbs_face_iteration_fallback
    COMMAND hbs-test-compl-branching "[.face_iteration_fallback]")
  set_tests_properties(hbs_face_iteration_fallback PROPERTIES
    ENVIRONMENT "HBS_FACE_CANON_ITERS=0" TIMEOUT 120)
  # Engine-side leverage promotion: needs the per-process latched
  # HBS_BRANCH_LEVERAGE_FRAC gate at 0, hence its own process.  A dropped
  # promoted-pair guard shows up as an endless no-op dive, hence the timeout.
  add_test(NAME hbs_unit_compl_branching_promotion
    COMMAND hbs-test-compl-branching "[.compl_branching_promotion]")
  set_tests_properties(hbs_unit_compl_branching_promotion PROPERTIES
    ENVIRONMENT "HBS_BRANCH_LEVERAGE_FRAC=0" TIMEOUT 120)

  # Original-space check consistency (issue #38): solutionFeasible and
  # verifyComplementarityInOriginalSpace judge a trento1-type row (b = 1e10,
  # activity 0, 1 and 2 ulps from b) on the same activities, and the row-bound
  # and row-/column-pair tests round alike (TestComplCheckConsistency.cpp).
  add_executable(hbs-test-compl-check-consistency TestComplCheckConsistency.cpp)
  target_link_libraries(hbs-test-compl-check-consistency PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-compl-check-consistency PRIVATE cxx_std_17)
  set_target_properties(hbs-test-compl-check-consistency PROPERTIES UNITY_BUILD OFF)
  add_test(NAME hbs_unit_compl_check_consistency
           COMMAND hbs-test-compl-check-consistency)

endif()
