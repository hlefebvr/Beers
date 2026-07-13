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
endif()
