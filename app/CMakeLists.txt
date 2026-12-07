if(FAST_BUILD)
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
    # Beers, the bilevel solver (sources in beers/app).  See
    # beers/docs/internal/bilevel_internalization_plan.md.
    # ----------------------------------------------------------------------
    if(BUILD_BEERS)
      add_executable(beers)
      target_sources(beers PRIVATE ../beers/app/RunBeers.cpp ../beers/app/presets.cpp)

      set_target_properties(beers PROPERTIES POSITION_INDEPENDENT_CODE ON)

      set_target_properties(beers PROPERTIES OUTPUT_NAME beers)
      set_target_properties(beers PROPERTIES UNITY_BUILD OFF)

      target_compile_features(beers PRIVATE cxx_std_17)
      target_link_libraries(beers PRIVATE ${PROJECT_NAMESPACE}::highs)

      if (NOT BUILD_STATIC_EXE)
        if(APPLE)
          set_target_properties(beers PROPERTIES INSTALL_RPATH
            "@loader_path/../${CMAKE_INSTALL_LIBDIR};@loader_path")
        elseif (UNIX)
          set_target_properties(beers PROPERTIES INSTALL_RPATH
            "$ORIGIN:$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
        endif()
      endif()

      if (APPLE OR UNIX)
        if(BUILD_SHARED_LIBS)
          set_target_properties(beers PROPERTIES
            BUILD_RPATH "$<TARGET_FILE_DIR:highs>")
        endif()
      endif()

      install(TARGETS beers
        EXPORT highs-target
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
        COMPONENT cli)
    endif()

  endif()
endif()
