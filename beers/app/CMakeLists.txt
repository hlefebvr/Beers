if (BUILD_CXX_EXE)
  include(GNUInstallDirs)

  if(BUILD_TESTING)
    if (APPLE)
      set(CMAKE_INSTALL_RPATH
              "@loader_path/../${CMAKE_INSTALL_LIBDIR};@loader_path")
    elseif (UNIX)
      set(CMAKE_INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}:$ORIGIN:$ORIGIN/../lib:$ORIGIN")
    endif ()
  endif()

  # ----------------------------------------------------------------------
  # Beers, the bilevel solver (sources in beers/app).
  # ----------------------------------------------------------------------
  if(BUILD_BEERS)
    add_executable(beers)
    target_sources(beers PRIVATE RunBeers.cpp presets.cpp TerminalFooter.cpp)

    set_target_properties(beers PROPERTIES POSITION_INDEPENDENT_CODE ON)

    set_target_properties(beers PROPERTIES OUTPUT_NAME beers)
    set_target_properties(beers PROPERTIES UNITY_BUILD OFF)

    target_compile_features(beers PRIVATE cxx_std_17)
    # The terminal footer's redraw thread: pthread_create is referenced
    # from the executable itself (glibc < 2.34 keeps it in libpthread).
    find_package(Threads REQUIRED)
    target_link_libraries(beers PRIVATE beers::beers Threads::Threads)

    if (NOT BUILD_STATIC_EXE)
      if(APPLE)
        set_target_properties(beers PROPERTIES INSTALL_RPATH
          "@loader_path/../${CMAKE_INSTALL_LIBDIR};@loader_path")
      elseif (UNIX)
        set_target_properties(beers PROPERTIES INSTALL_RPATH
          "$ORIGIN:$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
      endif()
    endif()

    # The build tree has the install layout (bin/ and lib/ side by side,
    # CMAKE_RUNTIME_OUTPUT_DIRECTORY and CMAKE_LIBRARY_OUTPUT_DIRECTORY), so
    # the binary there carries the install RUNPATH.  A separate build RUNPATH
    # would be rewritten in place at install time, and CMake reserves the
    # room for that with empty RUNPATH elements, which the loader reads as
    # the current directory.
    if (UNIX AND NOT APPLE)
      set_target_properties(beers PROPERTIES BUILD_WITH_INSTALL_RPATH ON)
    endif()

    install(TARGETS beers
      RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
      COMPONENT cli)
  endif()

endif()
