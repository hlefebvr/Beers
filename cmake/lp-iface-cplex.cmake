# Optional CPLEX backend of the solver-neutral LP interface (highs/lp_iface,
# design note highs/bilevel/docs/lp_solver_interface.md, "Stage 5a").
#
# IBM ILOG CPLEX is proprietary.  A library or executable built with
# LP_IFACE_CPLEX=ON links CPLEX statically and is for local use only: it
# must not be distributed.  The shared libhighs of such a build also
# exports CPLEX's own C symbols (CPX*), so a program linking it must not
# link another CPLEX copy.  The default (OFF) builds no CPLEX code at all.
# Only the CMake FAST_BUILD route supports it; Meson and Bazel never build
# it (CplexLpBackend.cpp compiles to nothing without LP_IFACE_HAVE_CPLEX).
#
#   cmake -DLP_IFACE_CPLEX=ON -DCPLEX_ROOT=<Studio root or its cplex/ dir>

option(LP_IFACE_CPLEX
  "Build the CPLEX backend of the LP interface (proprietary; local builds only)"
  OFF)
set(CPLEX_ROOT "$ENV{CPLEX_ROOT}" CACHE PATH
  "IBM ILOG CPLEX Studio root, or its cplex/ directory (LP_IFACE_CPLEX)")
message(STATUS "LP interface CPLEX backend: ${LP_IFACE_CPLEX}")

if(LP_IFACE_CPLEX)
  if(NOT FAST_BUILD)
    message(FATAL_ERROR "LP_IFACE_CPLEX requires FAST_BUILD=ON")
  endif()
  if(NOT CPLEX_ROOT)
    message(FATAL_ERROR "LP_IFACE_CPLEX=ON needs -DCPLEX_ROOT=<CPLEX Studio root or its cplex/ dir>")
  endif()
  if(APPLE)
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(arm64|aarch64)$")
      set(_lp_iface_cplex_platform arm64_osx)
    else()
      set(_lp_iface_cplex_platform x86-64_osx)
    endif()
  elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND
         CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
    set(_lp_iface_cplex_platform x86-64_linux)
  else()
    message(FATAL_ERROR "LP_IFACE_CPLEX: unsupported platform "
      "${CMAKE_SYSTEM_NAME}/${CMAKE_SYSTEM_PROCESSOR} "
      "(supported: arm64_osx, x86-64_osx, x86-64_linux)")
  endif()
  # find_path/find_library cache their results: when CPLEX_ROOT (or the
  # platform) changes from the value a previous configure used, look again
  # rather than keep the old paths.  On the first configure there is no
  # previous value, and paths the user passed (-DCPLEX_INCLUDE_DIR,
  # -DCPLEX_LIBRARY) are kept.
  set(_lp_iface_cplex_key "${CPLEX_ROOT}|${_lp_iface_cplex_platform}")
  if(DEFINED _LP_IFACE_CPLEX_KEY AND NOT "${_LP_IFACE_CPLEX_KEY}" STREQUAL ""
     AND NOT "${_lp_iface_cplex_key}" STREQUAL "${_LP_IFACE_CPLEX_KEY}")
    unset(CPLEX_INCLUDE_DIR CACHE)
    unset(CPLEX_LIBRARY CACHE)
  endif()
  set(_LP_IFACE_CPLEX_KEY "${_lp_iface_cplex_key}" CACHE INTERNAL
    "CPLEX_ROOT and platform the cached CPLEX paths were found for")
  find_path(CPLEX_INCLUDE_DIR ilcplex/cplex.h
    PATHS "${CPLEX_ROOT}/include" "${CPLEX_ROOT}/cplex/include"
    NO_DEFAULT_PATH)
  find_library(CPLEX_LIBRARY NAMES libcplex.a cplex
    PATHS "${CPLEX_ROOT}/lib/${_lp_iface_cplex_platform}/static_pic"
          "${CPLEX_ROOT}/cplex/lib/${_lp_iface_cplex_platform}/static_pic"
    NO_DEFAULT_PATH)
  if(NOT CPLEX_INCLUDE_DIR OR NOT CPLEX_LIBRARY)
    message(FATAL_ERROR "LP_IFACE_CPLEX: ilcplex/cplex.h or the "
      "${_lp_iface_cplex_platform} static_pic libcplex.a not found under "
      "CPLEX_ROOT=${CPLEX_ROOT}")
  endif()
  find_package(Threads REQUIRED)
  message(STATUS "LP interface CPLEX headers: ${CPLEX_INCLUDE_DIR}")
  message(STATUS "LP interface CPLEX library: ${CPLEX_LIBRARY}")
endif()

# Adds the backend to `target` (the highs library).  LP_IFACE_HAVE_CPLEX is
# private: only the factory and the backend see it (and the tests, which
# set it themselves).
function(lp_iface_cplex_attach target)
  if(NOT LP_IFACE_CPLEX)
    return()
  endif()
  set(_src "${PROJECT_SOURCE_DIR}/highs/lp_iface/CplexLpBackend.cpp")
  target_sources(${target} PRIVATE "${_src}")
  # cplex.h stays out of the unity batches.
  set_source_files_properties("${_src}" PROPERTIES
    SKIP_UNITY_BUILD_INCLUSION ON)
  target_include_directories(${target} PRIVATE "${CPLEX_INCLUDE_DIR}")
  target_compile_definitions(${target} PRIVATE LP_IFACE_HAVE_CPLEX)
  target_link_libraries(${target} PRIVATE "${CPLEX_LIBRARY}" Threads::Threads
    m ${CMAKE_DL_LIBS})
endfunction()
