cmake_minimum_required(VERSION 3.15)
project(HbsUpstreamLp LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_C_VISIBILITY_PRESET hidden)
set(CMAKE_CXX_VISIBILITY_PRESET hidden)
set(CMAKE_VISIBILITY_INLINES_HIDDEN ON)
set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)
set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(BUILD_CXX_EXE OFF CACHE BOOL "" FORCE)
set(BUILD_SHARED_EXTRAS_LIB OFF CACHE BOOL "" FORCE)
set(HIPO OFF CACHE BOOL "" FORCE)
set(ZLIB OFF CACHE BOOL "" FORCE)
execute_process(COMMAND "${CMAKE_COMMAND}" "-DUPSTREAM_SOURCE=${UPSTREAM_SOURCE}"
  "-DMANIFEST=${CMAKE_CURRENT_SOURCE_DIR}/pristine-sha256.txt"
  -P "${CMAKE_CURRENT_SOURCE_DIR}/VerifyPristine.cmake" RESULT_VARIABLE integrity_status)
if(NOT integrity_status EQUAL 0)
  message(FATAL_ERROR "Pristine upstream source integrity verification failed")
endif()
add_custom_target(hbs_verify_pristine ALL
  COMMAND "${CMAKE_COMMAND}" "-DUPSTREAM_SOURCE=${UPSTREAM_SOURCE}"
  "-DMANIFEST=${CMAKE_CURRENT_SOURCE_DIR}/pristine-sha256.txt"
  -P "${CMAKE_CURRENT_SOURCE_DIR}/VerifyPristine.cmake")
add_subdirectory("${UPSTREAM_SOURCE}" upstream)
add_dependencies(highs hbs_verify_pristine)
add_library(hbs_upstream_lp SHARED UpstreamBackend.cpp
  "${FORK_SOURCE}/highs/lp_iface/LpSolverInterface.cpp"
  "${FORK_SOURCE}/highs/lp_iface/LpSolverTypes.cpp")
target_include_directories(hbs_upstream_lp PRIVATE
  "${UPSTREAM_SOURCE}/highs" "${CMAKE_CURRENT_BINARY_DIR}/upstream"
  "${FORK_SOURCE}/highs")
target_link_libraries(hbs_upstream_lp PRIVATE highs)
if(APPLE)
  target_link_options(hbs_upstream_lp PRIVATE
    "LINKER:-exported_symbols_list,${CMAKE_CURRENT_SOURCE_DIR}/exports-macos.txt")
else()
  # GCC may emit undefined weak TLS-init hooks even for constant-null TLS.
  # Keep those lookups from resolving against the fork or another DSO.
  include(CheckCXXSourceCompiles)
  set(CMAKE_REQUIRED_FLAGS "-Wl,--fatal-warnings -Wl,-z,nodynamic-undefined-weak")
  check_cxx_source_compiles("int main() { return 0; }" HBS_UPSTREAM_LOCAL_UNDEFINED_WEAK)
  unset(CMAKE_REQUIRED_FLAGS)
  if(NOT HBS_UPSTREAM_LOCAL_UNDEFINED_WEAK)
    message(FATAL_ERROR "The upstream backend needs a linker supporting -z nodynamic-undefined-weak")
  endif()
  target_link_options(hbs_upstream_lp PRIVATE "LINKER:-Bsymbolic"
    "LINKER:-z,nodynamic-undefined-weak"
    "LINKER:--exclude-libs,ALL"
    "LINKER:--version-script=${CMAKE_CURRENT_SOURCE_DIR}/exports-elf.txt")
endif()
set_target_properties(hbs_upstream_lp PROPERTIES
  LIBRARY_OUTPUT_DIRECTORY "${PLUGIN_OUTPUT}"
  INSTALL_NAME_DIR "@rpath" BUILD_WITH_INSTALL_NAME_DIR ON)
# This executable links pristine upstream directly, without the interface adapter.
add_executable(hbs_upstream_control StandaloneControl.cpp)
target_include_directories(hbs_upstream_control PRIVATE
  "${UPSTREAM_SOURCE}/highs" "${CMAKE_CURRENT_BINARY_DIR}/upstream")
target_link_libraries(hbs_upstream_control PRIVATE highs)
set_target_properties(hbs_upstream_control PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY "${PLUGIN_OUTPUT}")
# R142 stage 3: the LP sequence driver of check/LpSequenceDriver.cpp against
# pristine upstream (compared with the in-tree build by
# check/bilevel/check_untuned_agreement.py).
add_executable(hbs_upstream_sequence_driver "${FORK_SOURCE}/check/LpSequenceDriver.cpp")
target_include_directories(hbs_upstream_sequence_driver PRIVATE
  "${UPSTREAM_SOURCE}/highs" "${CMAKE_CURRENT_BINARY_DIR}/upstream")
target_link_libraries(hbs_upstream_sequence_driver PRIVATE highs)
set_target_properties(hbs_upstream_sequence_driver PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY "${PLUGIN_OUTPUT}")
