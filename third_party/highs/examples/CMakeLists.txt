if(NOT BUILD_EXAMPLES)
  return()
endif()

if(BUILD_CXX_EXAMPLE)
  file(GLOB CXX_SRCS "*.cpp")
  foreach(FILE_NAME IN LISTS CXX_SRCS)
    highs_cxx_test(${FILE_NAME})
  endforeach()
endif()

# User-defined bilevel heuristic registered next to the built-in portfolio
# (beers/core/bilevel_heuristic.h).  Run by the ctest case
# beers_user_heur_example (beers/check/CMakeLists.txt).
if(BUILD_CXX_EXAMPLE AND BUILD_BEERS)
  add_executable(bilevel_user_heuristic ../../../beers/examples/bilevel_user_heuristic.cpp)
  target_compile_features(bilevel_user_heuristic PRIVATE cxx_std_17)
  target_link_libraries(bilevel_user_heuristic PRIVATE ${PROJECT_NAMESPACE}::highs)
  set_target_properties(bilevel_user_heuristic PROPERTIES UNITY_BUILD OFF)
endif()
