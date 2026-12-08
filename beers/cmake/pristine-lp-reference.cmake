# Test fixture, not a solver component: pristine HiGHS 1.15.1 (04024d701f),
# fetched by its archive hash and built as a separate CMake project, with
# only the LP solve sequence driver linked against it.  The agreement tests
# (third_party/highs/check/CMakeLists.txt, beers_untuned_lp_agreement_*) require the in-tree
# HiGHS to print the same status, objective, iterations and basis and value
# hashes as this reference on every LP of the sequence: the standing proof
# that the in-tree LP side is 1.15.1 plus work counters, correctness fixes
# and bilevel functionality.  Off by default because it downloads the
# archive at configure time (or reads BEERS_PRISTINE_LP_REFERENCE_ARCHIVE);
# CI turns it on.
option(BEERS_PRISTINE_LP_REFERENCE
  "Build pristine HiGHS 1.15.1 as the reference of the LP agreement tests" OFF)
set(BEERS_PRISTINE_LP_REFERENCE_ARCHIVE "" CACHE FILEPATH
  "Offline copy of the pristine HiGHS archive (same SHA256 required)")
if(BEERS_PRISTINE_LP_REFERENCE)
  if(NOT BUILD_TESTING)
    message(FATAL_ERROR "BEERS_PRISTINE_LP_REFERENCE is a test fixture and needs BUILD_TESTING=ON")
  endif()
  get_property(_pristine_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
  if(CMAKE_CROSSCOMPILING OR _pristine_multi_config)
    message(FATAL_ERROR "BEERS_PRISTINE_LP_REFERENCE supports native single-config builds only")
  endif()
  # Both drivers must see the same arithmetic: pass the parent's compiler
  # and flags, including those of a non-default configuration.
  string(TOUPPER "${CMAKE_BUILD_TYPE}" _pristine_configuration)
  set(_pristine_flag_args "")
  foreach(_language C CXX)
    foreach(_configuration DEBUG RELEASE RELWITHDEBINFO MINSIZEREL ${_pristine_configuration})
      list(APPEND _pristine_flag_args
        "-DCMAKE_${_language}_FLAGS_${_configuration}:STRING=${CMAKE_${_language}_FLAGS_${_configuration}}")
    endforeach()
    list(APPEND _pristine_flag_args
      "-DCMAKE_${_language}_COMPILER_LAUNCHER:STRING=${CMAKE_${_language}_COMPILER_LAUNCHER}")
  endforeach()
  include(FetchContent)
  set(_pristine_url "https://codeload.github.com/ERGO-Code/HiGHS/tar.gz/04024d701f79feb8e2f18bc3df0dffc04ef05088")
  if(BEERS_PRISTINE_LP_REFERENCE_ARCHIVE)
    set(_pristine_url "${BEERS_PRISTINE_LP_REFERENCE_ARCHIVE}")
  endif()
  FetchContent_Declare(beers_pristine_highs URL "${_pristine_url}"
    URL_HASH SHA256=2e121a70ae00f56db8e5ed993e4046c247248fa6280d839ff4808fa958971f0d)
  FetchContent_GetProperties(beers_pristine_highs)
  if(NOT beers_pristine_highs_POPULATED)
    FetchContent_Populate(beers_pristine_highs)
  endif()
  include(ExternalProject)
  set(BEERS_PRISTINE_SEQUENCE_DRIVER
    "${CMAKE_BINARY_DIR}/pristine-lp-reference/beers_pristine_sequence_driver${CMAKE_EXECUTABLE_SUFFIX}")
  ExternalProject_Add(beers_pristine_lp_reference
    SOURCE_DIR "${PROJECT_SOURCE_DIR}/beers/cmake/pristine-lp-reference"
    BINARY_DIR "${CMAKE_BINARY_DIR}/pristine-lp-reference-build"
    CMAKE_ARGS
      "-DUPSTREAM_SOURCE=${beers_pristine_highs_SOURCE_DIR}"
      "-DFORK_SOURCE=${PROJECT_SOURCE_DIR}"
      "-DDRIVER_OUTPUT=${CMAKE_BINARY_DIR}/pristine-lp-reference"
      "-DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}"
      "-DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}"
      "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
      "-DCMAKE_C_FLAGS=${CMAKE_C_FLAGS}"
      "-DCMAKE_CXX_FLAGS=${CMAKE_CXX_FLAGS}"
      ${_pristine_flag_args}
      "-DCMAKE_SYSROOT=${CMAKE_SYSROOT}"
      "-DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET}"
      "-DCMAKE_OSX_SYSROOT=${CMAKE_OSX_SYSROOT}"
      "-DCMAKE_OSX_ARCHITECTURES=${CMAKE_OSX_ARCHITECTURES}"
    BUILD_COMMAND "${CMAKE_COMMAND}" --build <BINARY_DIR> --parallel 3
    # The driver source lives in the fork: let the inner build decide.
    BUILD_ALWAYS ON
    BUILD_BYPRODUCTS "${BEERS_PRISTINE_SEQUENCE_DRIVER}"
    INSTALL_COMMAND "")
endif()
