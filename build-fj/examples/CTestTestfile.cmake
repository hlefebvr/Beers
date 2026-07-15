# CMake generated Testfile for 
# Source directory: /home/kleinerd/repositories/highs-bilevel/examples
# Build directory: /home/kleinerd/repositories/highs-bilevel/build-fj/examples
# 
# This file includes the relevant testing commands required for 
# testing this directory and lists subdirectories to be tested as well.
add_test([=[cxx_examples_call_highs_from_cpp]=] "/home/kleinerd/repositories/highs-bilevel/build-fj/bin/call_highs_from_cpp")
set_tests_properties([=[cxx_examples_call_highs_from_cpp]=] PROPERTIES  _BACKTRACE_TRIPLES "/home/kleinerd/repositories/highs-bilevel/cmake/cpp-highs.cmake;194;add_test;/home/kleinerd/repositories/highs-bilevel/examples/CMakeLists.txt;8;highs_cxx_test;/home/kleinerd/repositories/highs-bilevel/examples/CMakeLists.txt;0;")
add_test([=[c_examples_call_highs_from_c_minimal]=] "/home/kleinerd/repositories/highs-bilevel/build-fj/bin/call_highs_from_c_minimal")
set_tests_properties([=[c_examples_call_highs_from_c_minimal]=] PROPERTIES  _BACKTRACE_TRIPLES "/home/kleinerd/repositories/highs-bilevel/cmake/cpp-highs.cmake;241;add_test;/home/kleinerd/repositories/highs-bilevel/examples/CMakeLists.txt;24;highs_c_test;/home/kleinerd/repositories/highs-bilevel/examples/CMakeLists.txt;0;")
