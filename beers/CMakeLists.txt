if (NOT BUILD_CXX)
  return()
endif()

# Define library.
include(sources)
set(sources ${highs_sources} ${ipx_sources} ${basiclu_sources})
set(headers ${highs_headers} ${ipx_headers} ${basiclu_headers})

# The Beers version: beers_version.h is written at BUILD time from the
# beers-v* git tags (fallback beers/VERSION), so a rebuild after a new commit
# shows the new version without re-running cmake.  The header is rewritten
# only when the version changes, and only ../beers/core/version.cpp includes
# it, so a new version recompiles that one file.
set(_beers_version_dir "${CMAKE_CURRENT_BINARY_DIR}/beers_version")
add_custom_target(beers-version
  COMMAND ${CMAKE_COMMAND} -DSOURCE_DIR=${PROJECT_SOURCE_DIR}
          -DOUTPUT=${_beers_version_dir}/beers_version.h
          -P ${PROJECT_SOURCE_DIR}/beers/cmake/beers-version.cmake
  BYPRODUCTS ${_beers_version_dir}/beers_version.h
  COMMENT "Beers version"
  VERBATIM)
set_source_files_properties(../beers/core/version.cpp PROPERTIES
  INCLUDE_DIRECTORIES "${_beers_version_dir}")

# Library files under another name in the output directory (libhighs*) are
# removed, so that the output directory holds this library only.
file(GLOB _beers_foreign_libraries
  "${CMAKE_LIBRARY_OUTPUT_DIRECTORY}/libhighs*"
  "${CMAKE_ARCHIVE_OUTPUT_DIRECTORY}/libhighs*")
if(_beers_foreign_libraries)
  file(REMOVE ${_beers_foreign_libraries})
endif()

# Configure the config windows version file
if(MSVC)
  string(REPLACE "." ","  PROJECT_RC_VERSION "${PROJECT_VERSION}")
  configure_file(${PROJECT_SOURCE_DIR}/version.rc.in
    "${HIGHS_BINARY_DIR}/version.rc" @ONLY)
  set(win_version_file ${HIGHS_BINARY_DIR}/version.rc)
else()
  set(win_version_file)
endif()

add_library(libbeers)
set_target_properties(libbeers PROPERTIES OUTPUT_NAME beers EXPORT_NAME beers)
add_library(beers::beers ALIAS libbeers)
# The vendored tests and example link the library by its upstream names.
add_library(highs ALIAS libbeers)
add_library(${PROJECT_NAMESPACE}::highs ALIAS libbeers)
add_dependencies(libbeers beers-version)

if(APPLE)
  # linker was taking ~1 hour, unity build reduces it to ~1 minute
  set_target_properties(libbeers PROPERTIES
    UNITY_BUILD ON
    UNITY_BUILD_BATCH_SIZE 8)

  if(NOT CMAKE_VERSION VERSION_LESS 3.20)
    set_target_properties(libbeers PROPERTIES UNITY_BUILD_UNIQUE_ID "HIGHS_UNITY_ID")
  endif()
endif()

if(${BUILD_SHARED_LIBS})
  # put version information into shared library file
  set_target_properties(libbeers PROPERTIES
    VERSION ${BEERS_LIBRARY_VERSION}
    SOVERSION ${BEERS_LIBRARY_SOVERSION})
endif()

set_target_properties(libbeers PROPERTIES POSITION_INDEPENDENT_CODE ON)

if(APPLE)
    set_target_properties(libbeers PROPERTIES INSTALL_RPATH "@loader_path")
elseif (UNIX)
    # The build tree carries the install RUNPATH as well (see the beers
    # executable in beers/app/CMakeLists.txt): a build RUNPATH rewritten at
    # install time comes with empty RUNPATH elements reserved for the rewrite.
    set_target_properties(libbeers PROPERTIES INSTALL_RPATH "$ORIGIN"
      BUILD_WITH_INSTALL_RPATH ON)
endif()

# Layout-perturbation pad for debugging binary-layout nondeterminism.
# cmake -DBEERS_PAD=N inserts N bytes of inert .text/.data/.bss into libbeers;
# solver behavior must be invariant under this knob.  Linked FIRST so the
# pad shifts the layout of everything after it.
set(BEERS_PAD 0 CACHE STRING "Inert layout pad size in bytes (debugging aid)")
target_sources(libbeers PRIVATE ../beers/util/BeersLayoutPad.cpp)
set_source_files_properties(../beers/util/BeersLayoutPad.cpp PROPERTIES
  COMPILE_DEFINITIONS "BEERS_PAD=${BEERS_PAD}")

# Link-order perturbation knob (debugging aid, see BEERS_PAD above): reversing
# the object order changes relative offsets between all symbols.
option(BEERS_LINK_REVERSE "Reverse object link order (debugging aid)" OFF)
if(BEERS_LINK_REVERSE)
  list(REVERSE sources)
endif()

# Bind libbeers's calls to its own functions at link time.  The node-LP
# engine and its adapter units call each other across translation units
# and LTO partitions (IndexedVector::clear, BasisFactor::solveRow, ...);
# with default visibility every such call in this -fPIC library goes
# through the PLT.  -Bsymbolic-functions keeps every symbol exported (the
# tests and tools link against the engine's classes) but resolves the
# library's own function references locally, so the calls become direct.
# Functions only: data keeps default binding (copy relocations in the
# executables stay valid).  Call path only, no arithmetic changes.
# Protected visibility would do the same per source but GNU ld 2.34
# rejects PC32 relocations against protected functions (speculative
# devirtualization takes their address).  Scope: the `libbeers` target.
if(BUILD_SHARED_LIBS AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang"
   AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
  target_link_options(libbeers PRIVATE "LINKER:-Bsymbolic-functions")
endif()

target_sources(libbeers PRIVATE ${sources} ${headers} ${win_version_file})

# The bilevel/ layer is C++17 (generic lambdas, std::make_unique, structured
# bindings, ...), while the rest of libbeers builds at C++11 (see
# CMAKE_CXX_STANDARD).  These translation units used to compile only into the
# C++17 beers app; now that their bodies live in libbeers, raise just
# their standard.  Object files of different standards link fine within one
# compiler/libstdc++.  A header of these directories that a C++11 unit includes
# says so at its top.  MSVC selects the standard with /std:, every other
# compiler with -std=.
set(_bilevel_srcs "")
foreach(_src ${sources})
  if(_src MATCHES "^\\.\\./beers/(core|data|padm)/")
    list(APPEND _bilevel_srcs ${_src})
  endif()
endforeach()
if(_bilevel_srcs)
  if(MSVC)
    set_source_files_properties(${_bilevel_srcs} PROPERTIES
      COMPILE_OPTIONS "/std:c++17")
  else()
    set_source_files_properties(${_bilevel_srcs} PROPERTIES
      COMPILE_OPTIONS "-std=c++17")
  endif()
endif()

# Shared libbeers defaults to semantic interposition on GCC, which forces calls
# to exported functions through the PLT and blocks inlining/optimizing them
# (LTO respects it too). The node-LP hot path is call/branch-bound
# (HVector/HFactor method calls across TUs), so allowing intra-library inlining
# is the right-shaped win -- FP-safe (inlining, not fast-math; no FMA
# contraction without -march) => BIT-IDENTICAL results, unlike -march=native.
# Measured on the 434-instance set (300 s, one thread, 2026-11-19): building
# without it costs 2.0 % of total time at default settings and 2.5 % under
# the literature preset, with identical trees. GCC-specific; Clang accepts
# it as a no-op (no default interposition). Apple Clang warns that the flag
# is unused, so omit it on macOS. Applied to the `libbeers` target, which
# compiles the sources.
if(UNIX AND NOT APPLE AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(libbeers PRIVATE "-fno-semantic-interposition")
endif()

target_include_directories(libbeers PRIVATE ${include_dirs})

if(MSVC)
  list(APPEND highs_compile_opts
    "/bigobj" # Allow big object
    "/DNOMINMAX"
    "/DWIN32_LEAN_AND_MEAN=1"
    "/D_CRT_SECURE_NO_WARNINGS"
    "/D_CRT_SECURE_NO_DEPRECATE"
    "/MP" # Build with multiple processes
    "/Zc:preprocessor" # Enable preprocessor conformance mode
    "/fp:precise"
    )
  if (CMAKE_BUILD_TYPE STREQUAL Release)
    list(APPEND highs_compile_opts
      "/DNDEBUG")
  endif()
  # MSVC warning suppressions
  list(APPEND highs_compile_opts
    "/wd4005" # 'macro-redefinition'
    "/wd4018" # 'expression' : signed/unsigned mismatch
    "/wd4065" # switch statement contains 'default' but no 'case' labels
    "/wd4068" # 'unknown pragma'
    "/wd4101" # 'identifier' : unreferenced local variable
    "/wd4146" # unary minus operator applied to unsigned type, result still unsigned
    "/wd4200" # nonstandard extension used : zero-sized array in struct/union
    "/wd4244" # 'conversion' conversion from 'type1' to 'type2', possible loss of data
    "/wd4251" # 'identifier' : class 'type' needs to have dll-interface to be used by clients of class 'type2'
    "/wd4267" # 'var' : conversion from 'size_t' to 'type', possible loss of data
    "/wd4305" # 'identifier' : truncation from 'type1' to 'type2'
    "/wd4307" # 'operator' : integral constant overflow
    "/wd4309" # 'conversion' : truncation of constant value
    "/wd4334" # 'operator' : result of 32-bit shift implicitly converted to 64 bits (was 64-bit shift intended?)
    "/wd4355" # 'this' : used in base member initializer list
    "/wd4477" # 'fwprintf' : format string '%s' requires an argument of type 'wchar_t *'
    "/wd4506" # no definition for inline function 'function'
    "/wd4715" # function' : not all control paths return a value
    "/wd4800" # 'type' : forcing value to bool 'true' or 'false' (performance warning)
    "/wd4996" # The compiler encountered a deprecated declaration.
    )
  target_compile_options(libbeers PRIVATE ${highs_compile_opts})
# else()
#   list(APPEND highs_compile_opts "-fwrapv")
endif()


if(ZLIB AND ZLIB_FOUND)
  target_include_directories(libbeers PRIVATE
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/third_party/highs/extern/zstr>
  )
  target_link_libraries(libbeers PRIVATE ZLIB::ZLIB)
endif()

# allow consumers of highs to be aware of potential external dependencies
# without forcing them to explicitly call target_include_directories
target_include_directories(libbeers PUBLIC
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/third_party/highs/extern>
)

# Install the headers: every header the installed headers include, so that
# a consumer compiles against the install tree (ctest
# beers_install_consumer).  The zstr headers serve the file readers compiled
# into the library, no installed header includes them, and zstr.hpp reaches
# strict_fstream.hpp through a path that exists only in the source tree.
foreach(file ${headers})
  if(file MATCHES "/extern/zstr/")
    continue()
  endif()
  get_filename_component(dir ${file} DIRECTORY)

  if(NOT dir STREQUAL "")
    string(REGEX REPLACE "^\\.\\./(third_party/highs/highs|third_party/highs/extern|beers/forked)(/|$)" "" dir ${dir})
  endif()

  install(FILES ${file} DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/highs/${dir})
endforeach()
install(FILES ${HIGHS_BINARY_DIR}/HConfig.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/highs)

# target_compile_options(libbeers PRIVATE "-Wall")
# target_compile_options(libbeers PRIVATE "-Wunused")

if (UNIX)
  if ( CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    target_compile_options(libbeers PRIVATE "-Wall")
    target_compile_options(libbeers PRIVATE "-Wreturn-type")
    target_compile_options(libbeers PRIVATE "-Wmissing-declarations")
    target_compile_options(libbeers PRIVATE "-Wno-unused-variable")
    target_compile_options(libbeers PRIVATE "-Wno-unused-const-variable")
    target_compile_options(libbeers PRIVATE "-Wno-unused-but-set-variable")
    target_compile_options(libbeers PRIVATE "-Wno-comment")
    target_compile_options(libbeers PRIVATE "-Wno-unused-label")

    if (CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
      target_compile_options(libbeers PRIVATE "-Wno-unused-lambda-capture")
    endif()

  else()
    target_compile_options(libbeers PRIVATE "-Wno-unused-variable")
    target_compile_options(libbeers PRIVATE "-Wno-unused-const-variable")
  endif()
endif()
if (CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
  target_compile_options(libbeers PUBLIC "-Wno-invalid-offsetof")
endif()

check_cxx_compiler_flag("-Wno-invalid-offsetof" COMPILER_SUPPORTS_INVALID_OFFSET)
if(COMPILER_SUPPORTS_INVALID_OFFSET)
    target_compile_options(libbeers PUBLIC "$<$<COMPILE_LANGUAGE:CXX>:-Wno-invalid-offsetof>")
endif()

find_package(Threads)
if(Threads_FOUND)
  include(CheckAtomic)
  if(HAVE_CXX_ATOMICS64_WITH_LIB)
    target_link_libraries(libbeers PRIVATE atomic)
  endif()
endif()

if(CMAKE_SIZEOF_VOID_P EQUAL 4)
    set(THREADS_PREFER_PTHREAD_FLAG ON)
endif()

target_link_libraries(libbeers PRIVATE Threads::Threads)
