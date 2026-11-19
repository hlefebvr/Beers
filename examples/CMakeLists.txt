if(NOT BUILD_EXAMPLES)
  return()
endif()

if(BUILD_CXX_EXAMPLE)
  file(GLOB CXX_SRCS "*.cpp")
  # The bilevel example needs C++17, the bilevel sources and an instance
  # argument: it gets its own target below instead of highs_cxx_test.
  list(FILTER CXX_SRCS EXCLUDE REGEX ".*/bilevel_user_heuristic\\.cpp$")
  foreach(FILE_NAME IN LISTS CXX_SRCS)
    highs_cxx_test(${FILE_NAME})
  endforeach()
endif()

# User-defined bilevel heuristic registered next to the built-in portfolio
# (beers/core/bilevel_heuristic.h).  Run by the ctest case
# beers_user_heur_example (beers/check/CMakeLists.txt).
if(BUILD_CXX_EXAMPLE AND BUILD_BEERS)
  add_executable(bilevel_user_heuristic ../beers/examples/bilevel_user_heuristic.cpp)
  target_compile_features(bilevel_user_heuristic PRIVATE cxx_std_17)
  target_link_libraries(bilevel_user_heuristic PRIVATE ${PROJECT_NAMESPACE}::highs)
  set_target_properties(bilevel_user_heuristic PROPERTIES UNITY_BUILD OFF)
endif()

# if(BUILD_PYTHON_EXAMPLE)
#   file(GLOB PYTHON_SRCS "*.py")
#   foreach(FILE_NAME IN LISTS PYTHON_SRCS)
#     add_python_example(${FILE_NAME})
#   endforeach()
# endif()

if(BUILD_CXX_EXAMPLE)
  file(GLOB C_SRCS "*_minimal.c")
  # set(C_SRCS "call_highs_from_c_minimal.c")
  foreach(FILE_NAME IN LISTS C_SRCS)
    message(${FILE_NAME})
    highs_c_test(${FILE_NAME})
  endforeach()
endif()
