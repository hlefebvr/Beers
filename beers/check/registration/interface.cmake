# ---------------------------------------------------------------------------
# Interface, options, input and output
#
# Command-line and option checks, input files that are refused, start
# solutions, the installed package and the repository checks.
#
# Included by beers/check/CMakeLists.txt; the helpers are in helpers.cmake.
# ---------------------------------------------------------------------------

beers_test_executable(beers-test-follower-unboundedness
  TestFollowerUnboundedness.cpp)
beers_test(NAME beers_unit_follower_unboundedness COMMAND beers-test-follower-unboundedness)
# The script gives each of its solves a wall-clock timeout (5 to 25 s).
beers_test(NAME beers_follower_unboundedness_cli
           COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_follower_unboundedness.py"
                   "$<TARGET_FILE:beers>"
  TIMING)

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
    beers_test(NAME "beers_follower_unboundedness_${_mode}_arithmetic" COMMAND ${_target})
  endforeach()
endif()

# A start solution through read_solution_file (Highs::
# completeSolutionFromDiscreteAssignment): the solver's own optimal point,
# read back, is a feasible MIP start under -r lp-lp and -r mip-lp; a point
# outside its bounds is not completed (the rest would be a model with
# pairs, not an LP) and is reported as not used.
beers_test(NAME beers_start_solution_file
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
  beers_test(NAME beers_random_bilevel_${_arm_name}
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
beers_test(NAME beers_relaxation_gate
  COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/check_relaxation_gate.py"
    "$<TARGET_FILE:beers>"
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100")
# The same gate at the C++ entry point: the KktReformulation constructor.
beers_test_executable(beers-test-relaxation-gate TestRelaxationGate.cpp)
beers_test(NAME beers_unit_relaxation_gate
  COMMAND beers-test-relaxation-gate
    "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100")

# --memory-limit: a (near-)zero cap on the open-node storage estimate stops
# the solve at the first node with the dedicated status, reporting bounds
# instead of being killed.  The live available-memory check is not exercised
# here: it only fires for a process holding >= 1 GB.
# Exit code 7: memory limit reached.
beers_instance_test(beers_memory_limit_stop
  "benchmark-mixed-integer/bmilplib_410_8" 30
  --solver-arg=--memory-limit --solver-arg=1e-9
  --expect-exit 7
  --require "Status +Memory limit reached")

# The live display hook (beers/util/log_layout.hpp) with stdout on a
# pseudo-terminal: without a display the tree view's end-of-solve output is
# the piped log's (no chart); with one the chart fits the display's size; a
# stop racing a start waits for it.
if(UNIX AND NOT APPLE)
  beers_test_executable(beers-test-live-display TestLiveDisplay.cpp THREADS)
  target_link_libraries(beers-test-live-display PRIVATE util)
  beers_test(NAME beers_unit_live_display
             COMMAND beers-test-live-display
             TIMEOUT 60)
endif()

# The feature controls (beers/util/feature_controls.h): option records
# bound to their own object's fields, the retired-environment errors, the
# documentation table checked against the registry, and the command line
# (sources in the banner, preset order, options files, usage errors).
beers_test_executable(beers-test-feature-controls TestFeatureControls.cpp)
beers_test(NAME beers_unit_feature_controls_options
           COMMAND beers-test-feature-controls options)
beers_test(NAME beers_unit_feature_controls_retired
           COMMAND beers-test-feature-controls retired)
beers_test(NAME beers_unit_feature_controls_highs
           COMMAND beers-test-feature-controls highs)
beers_test(NAME beers_unit_feature_controls_docs
           COMMAND beers-test-feature-controls docs
                   "${PROJECT_SOURCE_DIR}/beers/docs/solver_options.md")
beers_test(NAME beers_feature_controls_cli
           COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_feature_controls.py"
                   "$<TARGET_FILE:beers>"
                   "${BEERS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-20-20-20-2"
                   "${CMAKE_CURRENT_BINARY_DIR}/feature_controls"
  # its solves run at up to two threads
  PROCESSORS 2)

# Outside third_party/highs/highs/simplex/ the Highs object reaches its simplex only
# through the simplex interface (beers/docs/simplex_interface.md).
beers_test(
  NAME beers_simplex_interface_access
  COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/check_simplex_access.py"
            --root "${PROJECT_SOURCE_DIR}" --self-test
)

# The include edges between the directories of beers/ follow the layer
# order, with the back edges listed one by one; beers/lp includes only
# itself and the standard library; beers/lp and the neutral units of
# beers/lp_iface name nothing of the built-in solver; the beers/util headers
# include only the standard library and two vendored leaf headers.
beers_test(
  NAME beers_layers
  COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/check_layers.py"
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
beers_test(
  NAME beers_vendored_split
  COMMAND ${Python3_EXECUTABLE}
            "${PROJECT_SOURCE_DIR}/beers/tools/standalone_split.py" check
            --require-base --root "${PROJECT_SOURCE_DIR}"
            ${_beers_split_upstream}
  SKIP_RETURN_CODE 77
)

# The rename map (beers/tools/rename-map.tsv) is applied: no tracked file
# outside third_party/highs/ carries a name the map replaces.  Outside a
# git work tree the test is reported as skipped.
beers_test(
  NAME beers_split_names
  COMMAND ${Python3_EXECUTABLE}
            "${PROJECT_SOURCE_DIR}/beers/tools/standalone_split.py" names
            --check --root "${PROJECT_SOURCE_DIR}"
  SKIP_RETURN_CODE 77
)

# Preset feature controls match the documented table; the literature
# branching-point HiGHS option is checked separately by the same script.
beers_test(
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
  beers_test(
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
function(add_beers_aux_reject NAME PATTERN)
  beers_check_command_test(NAME beers_aux_reject_${NAME}
    EXPECT_EXIT 1 REQUIRE "${PATTERN}"
    COMMAND $<TARGET_FILE:beers>
            -i "${BEERS_INSTANCE_ROOT}/malformed/${NAME}" -t 5
    ${ARGN})
endfunction()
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

# The installed package: install this build into a fresh prefix, check
# that every include of an installed header resolves in the install tree,
# and build and run the example against it through find_package(beers)
# (check_install_consumer.cmake).
beers_test(NAME beers_install_consumer
           COMMAND ${CMAKE_COMMAND}
             "-DBUILD_DIR=${PROJECT_BINARY_DIR}"
             "-DSOURCE_DIR=${PROJECT_SOURCE_DIR}"
             "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/install_consumer"
             "-DPYTHON=${Python3_EXECUTABLE}"
             "-DCXX_COMPILER=${CMAKE_CXX_COMPILER}"
             "-DGENERATOR=${CMAKE_GENERATOR}"
             "-DINSTANCE=${BEERS_UH_HP1}"
             -P "${CMAKE_CURRENT_SOURCE_DIR}/check_install_consumer.cmake"
  TIMEOUT 600)
