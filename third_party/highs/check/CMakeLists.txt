include(CTest)

# HIGHS_DIR in HCheckConfig.h is the root of the vendored HiGHS tree,
# where the upstream tests find check/instances.  HCheckConfig.h.in
# spells it @CMAKE_SOURCE_DIR@, so the variable is set for this call.
function(beers_configure_check_config)
  set(CMAKE_SOURCE_DIR "${PROJECT_SOURCE_DIR}/third_party/highs")
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/HCheckConfig.h.in
    ${HIGHS_BINARY_DIR}/HCheckConfig.h)
endfunction()


if (NOT FAST_BUILD OR ALL_TESTS)
  # prepare Catch library
  set(CATCH_INCLUDE_DIR ${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch)
  add_library(Catch INTERFACE)
  target_include_directories(Catch INTERFACE ${CATCH_INCLUDE_DIR})

  beers_configure_check_config()

  # Make test executable
  set(TEST_SOURCES
      TestAlienBasis.cpp
      TestBasis.cpp
      TestBasisSolves.cpp
      TestCallbacks.cpp
      TestCheckSolution.cpp
      TestDualize.cpp
      TestEkk.cpp
      TestFactor.cpp
      TestFilereader.cpp
      TestHighsCDouble.cpp
      TestHighsGFkSolve.cpp
      TestHighsHash.cpp
      TestHighsHessian.cpp
      TestHighsIntegers.cpp
      TestHighsModel.cpp
      TestHighsParallel.cpp
      TestHighsRbTree.cpp
      TestHighsSparseMatrix.cpp
      TestHighsVersion.cpp
      TestHSet.cpp
      TestInfo.cpp
      TestIO.cpp
      TestIpm.cpp
      TestIpx.cpp
      TestLogging.cpp
      TestLPFileFormat.cpp
      TestLpModification.cpp
      TestLpOrientation.cpp
      TestLpSolvers.cpp
      TestLpValidation.cpp
      TestMain.cpp
      TestMipSolver.cpp
      TestNames.cpp
      TestOptions.cpp
      TestPresolve.cpp
      TestPresolveRules.cpp
      TestRays.cpp
      TestRunData.cpp
      TestSemiVariables.cpp
      TestSetup.cpp
      TestSort.cpp
      TestSpecialLps.cpp
      TestThrow.cpp
      TestTspSolver.cpp
      TestUserScale.cpp
      Avgas.cpp)


  add_executable(unit_tests ${TEST_SOURCES})

  set_target_properties(unit_tests PROPERTIES UNITY_BUILD OFF)

  # After LTO inlining, unit_tests references pthread_create directly (the
  # task scheduler's worker threads).  highs links Threads::Threads PRIVATE;
  # before glibc 2.34 pthread_create lives in libpthread, and GNU ld will
  # not resolve it through libhighs's DT_NEEDED entry ("DSO missing from
  # command line").
  find_package(Threads REQUIRED)
  target_link_libraries(unit_tests Threads::Threads)


  if (UNIX)
      target_compile_options(unit_tests PRIVATE "-Wno-unused-variable")
      target_compile_options(unit_tests PRIVATE "-Wno-unused-const-variable")
  endif()

  if (FAST_BUILD)
    target_link_libraries(unit_tests highs Catch)
  else()
    target_link_libraries(unit_tests libhighs Catch)
  endif()

  include(GNUInstallDirs)
  if(APPLE)
      set_target_properties(unit_tests PROPERTIES INSTALL_RPATH
      "@loader_path/../${CMAKE_INSTALL_LIBDIR};@loader_path")
  elseif(UNIX)
      cmake_path(RELATIVE_PATH CMAKE_INSTALL_FULL_LIBDIR
          BASE_DIRECTORY ${CMAKE_INSTALL_FULL_BINDIR}
          OUTPUT_VARIABLE libdir_relative_path)
      set_target_properties(unit_tests PROPERTIES 
      INSTALL_RPATH "$ORIGIN/${libdir_relative_path}")
  endif()


  # Check whether test executable builds OK.
  if (NOT HIGHS_COVERAGE)
    add_test(NAME unit-test-build
            COMMAND ${CMAKE_COMMAND}
                    --build ${HIGHS_BINARY_DIR}
                    --target unit_tests
                    #  --config ${CMAKE_BUILD_TYPE}
            )

    # Avoid that several build jobs try to concurretly build.
    set_tests_properties(unit-test-build
                        PROPERTIES
                        RESOURCE_LOCK unittestbin)
    # The build relinks the shared library that every test program loads:
    # the tests require this fixture, so none starts while it runs.
    set_tests_properties(unit-test-build
                        PROPERTIES
                        FIXTURES_SETUP unit_test_build)

    # create a binary running all the tests in the executable
    add_test(NAME unit_tests_all COMMAND unit_tests --success)
    set_tests_properties(unit_tests_all
                        PROPERTIES
                        DEPENDS unit-test-build)
    set_tests_properties(unit_tests_all PROPERTIES TIMEOUT 10000) 
  else()
    add_test(NAME unit_tests_all COMMAND unit_tests --success)
    set_tests_properties(unit_tests_all PROPERTIES TIMEOUT 10000) 
  endif()
  # unit_tests_all and beers_lp_conformance_highs_suite run the same cases,
  # and many cases write and delete fixed file names in the working
  # directory, so each entry runs in its own directory for ctest -j.
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/unit_tests_all")
  set_tests_properties(unit_tests_all PROPERTIES
                       WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/unit_tests_all")

  # The same unit tests against the Beers LP engine (the solver objects'
  # simplex solver under bilevel_simplex_solver=beers-lp, TestMain.cpp),
  # without the cases that check what only the built-in simplex does
  # (beers/docs/simplex_interface.md, "The HiGHS third_party/highs/check/ suite"): the
  # densities of the simplex statistics, which the engine does not
  # measure, the built-in's own iteration counts and vertex, and its ray
  # construction. Their implementation-neutral forms run under both
  # simplex solvers (beers/check/TestBeersSimplexNeutral.cpp).
  set(_beers_lp_spec "")
  foreach(_case
      user-small-cost-scale Rays Rays-galenet Rays-464a get-fixed-lp
      simplex-stats
      filereader-edge-cases check-set-lp-solution)
    string(APPEND _beers_lp_spec " ~\"${_case}\"")
  endforeach()
  string(STRIP "${_beers_lp_spec}" _beers_lp_spec)
  file(MAKE_DIRECTORY
       "${CMAKE_CURRENT_BINARY_DIR}/beers_lp_conformance_highs_suite")
  add_test(NAME beers_lp_conformance_highs_suite
           COMMAND unit_tests --simplex-solver beers-lp "${_beers_lp_spec}")
  set_tests_properties(beers_lp_conformance_highs_suite PROPERTIES
                       TIMEOUT 10000 LABELS beers_lp_conformance
                       WORKING_DIRECTORY
                       "${CMAKE_CURRENT_BINARY_DIR}/beers_lp_conformance_highs_suite")

  # An individual test can be added with the command below but the approach
  # above with a single add_test for all the unit tests automatically detects all
  # TEST_CASEs in the source files specified in TEST_SOURCES. Do not define any
  # tests in TestMain.cpp and do not define CATCH_CONFIG_MAIN anywhere else.
  # add_test(NAME correct-print-test COMMAND unit_tests correct-print)

  # --------------------------------------
  # Another way of adding the tests. Needs a script from github repo and a
  # Catch2 installation. So add tests manually if there is no build issues.
  # catch_discover_tests(unit_test)

endif()

# Standalone bilevel solver CTest cases (guarded by BUILD_BEERS internally).
add_subdirectory(${PROJECT_SOURCE_DIR}/beers/check ${PROJECT_BINARY_DIR}/beers/check)

if(BEERS_PRISTINE_LP_REFERENCE)
 # One LP solve sequence on a raw Highs, compiled against the in-tree HiGHS
 # here and against pristine 1.15.1 in the reference sub-build
 # (beers/cmake/pristine-lp-reference.cmake): the outputs must be identical.
 add_executable(beers-lp-sequence-driver ../../../beers/check/LpSequenceDriver.cpp)
 target_link_libraries(beers-lp-sequence-driver PRIVATE highs)
 # Selects the built-in simplex, the solver the reference checks.
 target_compile_definitions(beers-lp-sequence-driver PRIVATE
  BEERS_LP_SEQUENCE_IN_TREE)
 # pthread_create after LTO before glibc 2.34 (see unit_tests above).
 find_package(Threads REQUIRED)
 target_link_libraries(beers-lp-sequence-driver PRIVATE Threads::Threads)
 set_target_properties(beers-lp-sequence-driver PROPERTIES UNITY_BUILD OFF)
 find_package(Python3 COMPONENTS Interpreter)
 if(Python3_Interpreter_FOUND)
  foreach(_mode run optimizelp)
   add_test(NAME beers_untuned_lp_agreement_${_mode}
    COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/beers/check/check_untuned_agreement.py"
     "$<TARGET_FILE:beers-lp-sequence-driver>" "${BEERS_PRISTINE_SEQUENCE_DRIVER}"
     ${_mode} "${CMAKE_CURRENT_SOURCE_DIR}/instances")
   set_tests_properties(beers_untuned_lp_agreement_${_mode} PROPERTIES TIMEOUT 900)
  endforeach()
 endif()
endif()

# Upstream's suite and its runs carry the label upstream (ctest -LE upstream
# leaves them out); the LP agreement tests are Beers unit tests
# (beers/check/registration/helpers.cmake names the labels).
foreach(_test unit-test-build unit_tests_all beers_lp_conformance_highs_suite)
  if(TEST ${_test})
    set_property(TEST ${_test} APPEND PROPERTY LABELS upstream)
  endif()
endforeach()
foreach(_mode run optimizelp)
  if(TEST beers_untuned_lp_agreement_${_mode})
    set_property(TEST beers_untuned_lp_agreement_${_mode} APPEND PROPERTY
                 LABELS beers_unit)
  endif()
endforeach()

# Every test in this directory runs a program linked against the library,
# which unit-test-build may relink.
get_property(_check_tests DIRECTORY PROPERTY TESTS)
list(REMOVE_ITEM _check_tests unit-test-build)
if(_check_tests)
  set_property(TEST ${_check_tests} APPEND PROPERTY
               FIXTURES_REQUIRED unit_test_build)
endif()
