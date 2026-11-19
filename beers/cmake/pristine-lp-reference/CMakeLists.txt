# Test fixture: the LP solve sequence driver (beers/check/LpSequenceDriver.cpp)
# built against pristine HiGHS 1.15.1.  A separate CMake project, so the
# pristine target names, configuration and include paths never enter the
# fork's build.  ctest beers_untuned_lp_agreement_* compares its output with
# the same driver built against the in-tree HiGHS.
cmake_minimum_required(VERSION 3.15)
project(BeersPristineLpReference LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 11)
set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)
set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(BUILD_CXX_EXE OFF CACHE BOOL "" FORCE)
set(BUILD_SHARED_EXTRAS_LIB OFF CACHE BOOL "" FORCE)
set(HIPO OFF CACHE BOOL "" FORCE)
set(ZLIB OFF CACHE BOOL "" FORCE)
add_subdirectory("${UPSTREAM_SOURCE}" upstream)
add_executable(beers_pristine_sequence_driver "${FORK_SOURCE}/beers/check/LpSequenceDriver.cpp")
target_include_directories(beers_pristine_sequence_driver PRIVATE
  "${UPSTREAM_SOURCE}/highs" "${CMAKE_CURRENT_BINARY_DIR}/upstream")
target_link_libraries(beers_pristine_sequence_driver PRIVATE highs)
set_target_properties(beers_pristine_sequence_driver PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY "${DRIVER_OUTPUT}")
