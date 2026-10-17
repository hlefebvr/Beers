# Pristine upstream is a separate CMake project: target names, configuration,
# include paths and solver global state never enter the fork's build scope.
option(LP_IFACE_UPSTREAM "Build isolated pristine HiGHS 1.15.1 LP backend" OFF)
set(LP_IFACE_UPSTREAM_ARCHIVE "" CACHE FILEPATH "Offline pristine upstream archive (same SHA256 required)")
if(LP_IFACE_UPSTREAM)
  if(NOT FAST_BUILD OR BUILD_STATIC_EXE OR CMAKE_CROSSCOMPILING OR NOT (APPLE OR CMAKE_SYSTEM_NAME STREQUAL "Linux"))
    message(FATAL_ERROR "LP_IFACE_UPSTREAM requires FAST_BUILD=ON, BUILD_STATIC_EXE=OFF, and native Linux/macOS")
  endif()
  if(NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    message(FATAL_ERROR "LP_IFACE_UPSTREAM requires a GNU/Clang visibility-capable toolchain")
  endif()
  get_property(_upstream_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
  if(CMAKE_TOOLCHAIN_FILE OR _upstream_multi_config)
    message(FATAL_ERROR "LP_IFACE_UPSTREAM currently supports native single-config builds without a custom toolchain file")
  endif()
  if(CMAKE_OSX_ARCHITECTURES MATCHES ";")
    message(FATAL_ERROR "LP_IFACE_UPSTREAM currently supports one native macOS architecture per build")
  endif()
  # The neutral C++ ABI crosses the DSO boundary: preserve parent flags,
  # including ABI-affecting flags in a non-default configuration.
  string(TOUPPER "${CMAKE_BUILD_TYPE}" _upstream_configuration)
  set(_upstream_flag_args "")
  foreach(_language C CXX)
    foreach(_configuration DEBUG RELEASE RELWITHDEBINFO MINSIZEREL ${_upstream_configuration})
      list(APPEND _upstream_flag_args
        "-DCMAKE_${_language}_FLAGS_${_configuration}:STRING=${CMAKE_${_language}_FLAGS_${_configuration}}")
    endforeach()
    list(APPEND _upstream_flag_args
      "-DCMAKE_${_language}_COMPILER_LAUNCHER:STRING=${CMAKE_${_language}_COMPILER_LAUNCHER}"
      "-DCMAKE_${_language}_COMPILER_TARGET:STRING=${CMAKE_${_language}_COMPILER_TARGET}"
      "-DCMAKE_${_language}_COMPILER_EXTERNAL_TOOLCHAIN:PATH=${CMAKE_${_language}_COMPILER_EXTERNAL_TOOLCHAIN}")
  endforeach()
  include(FetchContent)
  set(_upstream_url "https://codeload.github.com/ERGO-Code/HiGHS/tar.gz/04024d701f79feb8e2f18bc3df0dffc04ef05088")
  if(LP_IFACE_UPSTREAM_ARCHIVE)
    set(_upstream_url "${LP_IFACE_UPSTREAM_ARCHIVE}")
  endif()
  FetchContent_Declare(hbs_pristine_highs URL "${_upstream_url}"
    URL_HASH SHA256=2e121a70ae00f56db8e5ed993e4046c247248fa6280d839ff4808fa958971f0d)
  FetchContent_GetProperties(hbs_pristine_highs)
  if(NOT hbs_pristine_highs_POPULATED)
    FetchContent_Populate(hbs_pristine_highs)
  endif()
  include(ExternalProject)
  set(_upstream_build "${CMAKE_BINARY_DIR}/upstream-lp-build")
  set(_upstream_plugin "${CMAKE_BINARY_DIR}/lib/${CMAKE_SHARED_LIBRARY_PREFIX}hbs_upstream_lp${CMAKE_SHARED_LIBRARY_SUFFIX}")
  ExternalProject_Add(hbs_upstream_lp_build
    SOURCE_DIR "${PROJECT_SOURCE_DIR}/cmake/upstream-lp"
    BINARY_DIR "${_upstream_build}"
    CMAKE_ARGS
      "-DUPSTREAM_SOURCE=${hbs_pristine_highs_SOURCE_DIR}"
      "-DFORK_SOURCE=${PROJECT_SOURCE_DIR}"
      "-DPLUGIN_OUTPUT=${CMAKE_BINARY_DIR}/lib"
      "-DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}"
      "-DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}"
      "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
      "-DCMAKE_C_FLAGS=${CMAKE_C_FLAGS}"
      "-DCMAKE_CXX_FLAGS=${CMAKE_CXX_FLAGS}"
      ${_upstream_flag_args}
      "-DCMAKE_SYSROOT=${CMAKE_SYSROOT}"
      "-DCMAKE_SYSROOT_COMPILE=${CMAKE_SYSROOT_COMPILE}"
      "-DCMAKE_SYSROOT_LINK=${CMAKE_SYSROOT_LINK}"
      "-DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET}"
      "-DCMAKE_OSX_SYSROOT=${CMAKE_OSX_SYSROOT}"
      "-DCMAKE_OSX_ARCHITECTURES=${CMAKE_OSX_ARCHITECTURES}"
    BUILD_COMMAND "${CMAKE_COMMAND}" --build <BINARY_DIR> --parallel 3
    BUILD_ALWAYS ON
    BUILD_BYPRODUCTS "${_upstream_plugin}"
    INSTALL_COMMAND "")
  add_library(hbs_upstream_lp SHARED IMPORTED GLOBAL)
  set_target_properties(hbs_upstream_lp PROPERTIES IMPORTED_LOCATION "${_upstream_plugin}")
  add_dependencies(hbs_upstream_lp hbs_upstream_lp_build)
endif()
function(lp_iface_upstream_attach target)
  if(LP_IFACE_UPSTREAM)
    if(NOT BUILD_SHARED_LIBS)
      message(FATAL_ERROR "LP_IFACE_UPSTREAM requires BUILD_SHARED_LIBS=ON")
    endif()
    target_compile_definitions(${target} PRIVATE LP_IFACE_HAVE_UPSTREAM)
    target_link_libraries(${target} PRIVATE hbs_upstream_lp)
    if(APPLE)
      set_property(TARGET ${target} APPEND PROPERTY INSTALL_RPATH "@loader_path")
    else()
      set_property(TARGET ${target} APPEND PROPERTY INSTALL_RPATH "$ORIGIN")
    endif()
    install(FILES "${_upstream_plugin}" DESTINATION "${CMAKE_INSTALL_LIBDIR}")
  endif()
endfunction()
