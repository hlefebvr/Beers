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

  macro(add_hbs_test_vis TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _hbs_test("${TEST_NAME}_vis" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "" --add-initial-vis)
  endmacro()

  macro(add_hbs_test_pscost TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _hbs_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "_pscost" --branching-rule pseudocost)
  endmacro()

  # Easy instances — solve to optimality within 60 s
  add_hbs_test(hbs_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
  add_hbs_test(hbs_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
  add_hbs_test(hbs_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)

  # Same instances with initial VIs (-R)
  add_hbs_test_vis(hbs_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
  add_hbs_test_vis(hbs_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
  add_hbs_test_vis(hbs_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)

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
  # ---------------------------------------------------------------------------
  add_hbs_test(hbs_synth_dualfix "synthetic/synth_dualfix" 30)
  add_hbs_test(hbs_synth_deadrow "synthetic/synth_deadrow" 30)
  add_hbs_test(hbs_synth_elastic "synthetic/synth_elastic" 30)
  _hbs_test(hbs_synth_dualfix "synthetic/synth_dualfix" 30 "_llpoff")
  _hbs_test(hbs_synth_deadrow "synthetic/synth_deadrow" 30 "_llpoff")
  _hbs_test(hbs_synth_elastic "synthetic/synth_elastic" 30 "_llpoff")
  set_tests_properties(
    hbs_synth_dualfix_llpoff_highs_bnb
    hbs_synth_deadrow_llpoff_highs_bnb
    hbs_synth_elastic_llpoff_highs_bnb
    PROPERTIES ENVIRONMENT
      "HBS_LL_PRESOLVE=off;HBS_LAMBDA_FBBT=off;HIGHS_COMPL_FBBT_ROUNDS=0")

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

  # ---------------------------------------------------------------------------
  # Strong-duality (SD) bounding work: HBS_SD_CUT / HBS_BRANCH_LINKING_FIRST /
  # HBS_SD_EXACT (highs/bilevel/core/dual_bound_provider.hpp's
  # DualBoundProvider interface, wired into highs/bilevel/core/
  # kkt_reformulation.hpp's setup_lazy_sd_projected / add_exact_sd_row /
  # enable_leader_branching_if_certified). All three flags run through the
  # single highs-bilevel binary -- no separate reference solver.
  # ---------------------------------------------------------------------------

  # Unit test: strong duality (primal==dual) + M-validity, on real inter-fire
  # instances. This family is not vendored in check/bilevel/instances (391
  # tree*/rndgraph* files live in the sibling BOBILib checkout); point
  # HBS_BOBILIB_DIR at it to register the test, else skip with a note.
  set(HBS_BOBILIB_DIR "$ENV{HBS_BOBILIB_DIR}" CACHE PATH
      "Path to the sibling bobilib checkout (network-interdiction/inter-fire/*)")
  if(HBS_BOBILIB_DIR STREQUAL "")
    set(HBS_BOBILIB_DIR "$ENV{HOME}/repositories/bobilib")
  endif()
  set(HBS_INTERFIRE_DIR "${HBS_BOBILIB_DIR}/network-interdiction/inter-fire")

  add_executable(hbs-test-sd-bound TestSdBound.cpp)
  target_link_libraries(hbs-test-sd-bound PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-sd-bound PRIVATE cxx_std_17)
  set_target_properties(hbs-test-sd-bound PROPERTIES UNITY_BUILD OFF)

  if(EXISTS "${HBS_INTERFIRE_DIR}/tree-25_1-3-3_001.aux")
    add_test(
      NAME hbs_unit_sd_bound_tree25
      COMMAND hbs-test-sd-bound "${HBS_INTERFIRE_DIR}/tree-25_1-3-3_001" 100
    )
    add_test(
      NAME hbs_unit_sd_bound_rndgraph25
      COMMAND hbs-test-sd-bound "${HBS_INTERFIRE_DIR}/rndgraph-25_1-3-3_002" 100
    )
  else()
    message(STATUS
      "Bilevel CTest: inter-fire instances not found under ${HBS_INTERFIRE_DIR} "
      "(set HBS_BOBILIB_DIR); skipping hbs_unit_sd_bound_* tests")
  endif()

  # Brute force (brief Section 6, test 2): small hand-built synthetic
  # instance (n<=15), enumerate every binary leader assignment, and check
  # the real B&C solver (both sd_cut+branch_linking_first and the exact
  # HBS_SD_EXACT row) reproduces the enumerated optimum. Soundness guard
  # only -- baseline already solves this instance at 0 nodes, so it cannot
  # show the feature helping; see TestSdBruteForce.cpp's SCOPE note and the
  # instance derivation.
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

  # Conflict-graph (bcpins-shaped) fingerprint + exact-SD row math. Uses a
  # vendored synthetic instance, so unlike hbs_unit_sd_bound_* it runs without
  # the BOBILib checkout. This is the only coverage of conflict_graph::detect()
  # and of build_sd_row_spec()'s conflict_graph overload, which is dead in
  # practice today (LPBoundProvider never certifies -- see the HBS_SD_EXACT
  # entry in highs/bilevel/docs/solver_options.md); see the file header for
  # why it is nonetheless pinned down now.
  add_executable(hbs-test-conflict-graph-sd TestConflictGraphSd.cpp)
  target_link_libraries(hbs-test-conflict-graph-sd PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-conflict-graph-sd PRIVATE cxx_std_17)
  set_target_properties(hbs-test-conflict-graph-sd PROPERTIES UNITY_BUILD OFF)
  add_test(
    NAME hbs_unit_conflict_graph_sd
    COMMAND hbs-test-conflict-graph-sd "${HBS_INSTANCE_ROOT}/synthetic/synth_cgraph"
  )

  # ---------------------------------------------------------------------------
  # Regression: flags off => identical to today. Explicitly re-asserts the
  # SD-bounding flags' defaults across the existing vendored instance subset
  # (no new instances needed) so a future default-flip cannot silently
  # change behavior without this test catching it.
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
    PROPERTIES ENVIRONMENT "HBS_SD_CUT=0;HBS_BRANCH_LINKING_FIRST=0;HBS_SD_EXACT=0"
  )
endif()
