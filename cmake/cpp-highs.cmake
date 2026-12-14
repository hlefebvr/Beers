if(NOT BUILD_CXX)
  return()
endif()
# set(CMAKE_VERBOSE_MAKEFILE ON)

# Main Target
add_subdirectory(beers highs)

# ALIAS
# The aliases beers::beers and the upstream names are in beers/CMakeLists.txt.

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Includes
target_include_directories(libbeers INTERFACE
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>
  # Also the root through which #include "../extern/pdqsort/pdqsort.h" in
  # Beers tests resolves (third_party/highs/extern/pdqsort).
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/third_party/highs/highs>
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/beers/forked>
  $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}>
  # lp_data, mip and presolve are split between the vendored block and
  # the forked files, whose headers include each other by bare name.
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/third_party/highs/highs/lp_data>
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/third_party/highs/highs/mip>
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/third_party/highs/highs/presolve>
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/beers/forked/lp_data>
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/beers/forked/mip>
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/beers/forked/presolve>
  $<INSTALL_INTERFACE:include>
  $<INSTALL_INTERFACE:include/highs>
  )

# Properties
if(NOT APPLE)
  set_target_properties(libbeers PROPERTIES VERSION ${BEERS_LIBRARY_VERSION})
else()
  # Clang don't support version x.y.z with z > 255
  set_target_properties(libbeers PROPERTIES
    INSTALL_RPATH "@loader_path"
    VERSION ${BEERS_LIBRARY_SOVERSION})
endif()
set_target_properties(libbeers PROPERTIES
  SOVERSION ${BEERS_LIBRARY_SOVERSION}
  POSITION_INDEPENDENT_CODE ON
  INTERFACE_POSITION_INDEPENDENT_CODE ON
  INTERFACE_${PROJECT_NAME}_MAJOR_VERSION ${PROJECT_VERSION_MAJOR}
  COMPATIBLE_INTERFACE_STRING ${PROJECT_NAME}_MAJOR_VERSION
)

###################
## Install rules ##
###################
include(GNUInstallDirs)


# install(RUNTIME_DEPENDENCY_SET highs_runtime_deps
#     DESTINATION ${CMAKE_INSTALL_BINDIR}
# )

install(TARGETS libbeers
    EXPORT beers-targets
    INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    # RUNTIME_DEPENDENCY_SET highs_runtime_deps
    COMPONENT libs)

if (NOT HIGHS_COVERAGE)
  # Add library targets to the build-tree export set
  export(TARGETS libbeers
    NAMESPACE beers::
    APPEND FILE "${HIGHS_BINARY_DIR}/beers-targets.cmake")
endif()

if (NOT HIGHS_COVERAGE)
  install(EXPORT beers-targets
    NAMESPACE beers::
    FILE beers-targets.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/beers)
endif()


if(ZLIB AND ZLIB_FOUND)
  set(CONF_Z "find_dependency(ZLIB)")
  set(CONF_ZLIB ${CONF_Z})
else()
  set(CONF_ZLIB "")
endif()


include(CMakePackageConfigHelpers)
set(PACKAGE_PREFIX BEERS)
set(PACKAGE_PREFIX_L beers)

configure_package_config_file(cmake/beers-config.cmake.in
  "${PROJECT_BINARY_DIR}/${PACKAGE_PREFIX_L}-config.cmake"
  INSTALL_DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/beers"
  NO_CHECK_REQUIRED_COMPONENTS_MACRO)

write_basic_package_version_file(
  "${PROJECT_BINARY_DIR}/${PACKAGE_PREFIX_L}-config-version.cmake"
  VERSION ${BEERS_LIBRARY_VERSION}
  COMPATIBILITY SameMajorVersion)

install(
  FILES
  "${PROJECT_BINARY_DIR}/${PACKAGE_PREFIX_L}-config.cmake"
  "${PROJECT_BINARY_DIR}/${PACKAGE_PREFIX_L}-config-version.cmake"
  DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/beers"
  COMPONENT Devel)

# Configure the pkg-config file for the install
configure_file(${PROJECT_SOURCE_DIR}/beers.pc.in
  "${HIGHS_BINARY_DIR}${CMAKE_FILES_DIRECTORY}/beers.pc" @ONLY)

install(FILES "${HIGHS_BINARY_DIR}${CMAKE_FILES_DIRECTORY}/beers.pc"
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)

# highs_cxx_test()
# CMake function to generate and build C++ test.
# Parameters:
#  the C++ filename
# e.g.:
# highs_cxx_test(foo.cc)
function(highs_cxx_test FILE_NAME)
  message(STATUS "Configuring test ${FILE_NAME}: ...")
  get_filename_component(TEST_NAME ${FILE_NAME} NAME_WE)
  get_filename_component(COMPONENT_DIR ${FILE_NAME} DIRECTORY)
  get_filename_component(COMPONENT_NAME ${COMPONENT_DIR} NAME)

  # cmake_path 3.20
  include(GNUInstallDirs)
  if(APPLE)
    set(CMAKE_INSTALL_RPATH
      "@loader_path/../${CMAKE_INSTALL_LIBDIR};@loader_path")
  elseif(UNIX)
    set(CMAKE_INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}:$ORIGIN/../lib64:$ORIGIN/../lib:$ORIGIN")
  endif()

  add_executable(${TEST_NAME} "")
  target_sources(${TEST_NAME} PRIVATE ${FILE_NAME})
  target_include_directories(${TEST_NAME} PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

  target_compile_features(${TEST_NAME} PRIVATE cxx_std_11)
  target_link_libraries(${TEST_NAME} PRIVATE beers::beers)
  set_target_properties(${TEST_NAME} PROPERTIES UNITY_BUILD OFF)

  # include(GNUInstallDirs)
  # if(APPLE)
  #   set_target_properties(${TEST_NAME} PROPERTIES
  #     INSTALL_RPATH "@loader_path/../${CMAKE_INSTALL_LIBDIR};@loader_path")
  # elseif(UNIX)
  #   cmake_path(RELATIVE_PATH CMAKE_INSTALL_FULL_LIBDIR
  #     BASE_DIRECTORY ${CMAKE_INSTALL_FULL_BINDIR}
  #     OUTPUT_VARIABLE libdir_relative_path)
  #   set_target_properties(${TEST_NAME} PROPERTIES
  #     INSTALL_RPATH "$ORIGIN/${libdir_relative_path}:$ORIGIN")
  # endif()

  if(BUILD_TESTING)
    add_test(NAME cxx_${COMPONENT_NAME}_${TEST_NAME} COMMAND ${TEST_NAME})
    # Runs after unit-test-build, which may relink the library
    # (third_party/highs/check/CMakeLists.txt).
    set_tests_properties(cxx_${COMPONENT_NAME}_${TEST_NAME} PROPERTIES
                         FIXTURES_REQUIRED unit_test_build LABELS upstream)
  endif()
  message(STATUS "Configuring test ${FILE_NAME}: ...DONE")
endfunction()
