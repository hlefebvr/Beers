# ---------------------------------------------------------------------------
# Registration helpers for the Beers CTest cases (included by
# beers/check/CMakeLists.txt before the subject files).
#
#   beers_test_executable   one test program of this directory
#   beers_test              add_test with its properties in one call
#   beers_instance_test     a solve of an instance through check_kkt_bounds.py
#   beers_check_command_test  a command judged by check_command.py on its
#                           exit code and its output
#
# Every test property is a keyword of the call that registers the test, so a
# test's command line and its properties stay in one place.
#
# An argument with an unmatched "[" (a regular expression such as
# "[[](a|b)") joins the list elements after it when a helper passes it on,
# so it must be the last argument of the command, and no property keyword
# may follow it except in a direct beers_instance_test call.
# ---------------------------------------------------------------------------

# pthread_create is referenced from the test programs after LTO inlining; see
# unit_tests in third_party/highs/check/CMakeLists.txt for the glibc < 2.34
# link rule.
find_package(Threads REQUIRED)

# beers_test_executable(<target> <source>...
#                       [THREADS] [NO_LIBRARY]
#                       [DEFINITIONS <definition>...]
#                       [INCLUDE_DIRECTORIES <directory>...])
#
# A C++17 test program linked against beers::beers, built outside unity
# builds.  THREADS also links Threads::Threads (after beers::beers);
# NO_LIBRARY links nothing (a program that only runs the beers executable).
function(beers_test_executable TARGET)
  cmake_parse_arguments(_bte "THREADS;NO_LIBRARY" ""
    "DEFINITIONS;INCLUDE_DIRECTORIES" ${ARGN})
  add_executable(${TARGET} ${_bte_UNPARSED_ARGUMENTS})
  if(NOT _bte_NO_LIBRARY)
    target_link_libraries(${TARGET} PRIVATE beers::beers)
  endif()
  if(_bte_THREADS)
    target_link_libraries(${TARGET} PRIVATE Threads::Threads)
  endif()
  if(_bte_INCLUDE_DIRECTORIES)
    target_include_directories(${TARGET} PRIVATE ${_bte_INCLUDE_DIRECTORIES})
  endif()
  target_compile_features(${TARGET} PRIVATE cxx_std_17)
  if(_bte_DEFINITIONS)
    target_compile_definitions(${TARGET} PRIVATE ${_bte_DEFINITIONS})
  endif()
  set_target_properties(${TARGET} PROPERTIES UNITY_BUILD OFF)
endfunction()

# The thread count of a command line: the value after its thread argument
# (--threads N or -j N), 1 without one.
function(_beers_command_threads OUT)
  set(_threads 1)
  set(_take_next FALSE)
  foreach(_arg IN LISTS ARGN)
    if(_take_next)
      set(_threads "${_arg}")
      set(_take_next FALSE)
    elseif(_arg STREQUAL "--threads" OR _arg STREQUAL "-j")
      set(_take_next TRUE)
    endif()
  endforeach()
  set(${OUT} "${_threads}" PARENT_SCOPE)
endfunction()

# The property keywords of beers_test, which the other registration helpers
# pass on.
set(_BEERS_TEST_FLAGS RUN_SERIAL THREADS_FROM_COMMAND TIMING)
set(_BEERS_TEST_VALUES WORKING_DIRECTORY TIMEOUT PROCESSORS SKIP_RETURN_CODE)
set(_BEERS_TEST_LISTS ENVIRONMENT RESOURCE_LOCK LABELS)

# The property keywords parsed by cmake_parse_arguments with <prefix>, as
# arguments of beers_test.
function(_beers_property_args OUT PREFIX)
  set(_out)
  foreach(_kw IN LISTS _BEERS_TEST_FLAGS)
    if(${PREFIX}_${_kw})
      list(APPEND _out ${_kw})
    endif()
  endforeach()
  foreach(_kw IN LISTS _BEERS_TEST_VALUES _BEERS_TEST_LISTS)
    if(DEFINED ${PREFIX}_${_kw})
      list(APPEND _out ${_kw} ${${PREFIX}_${_kw}})
    endif()
  endforeach()
  set(${OUT} ${_out} PARENT_SCOPE)
endfunction()

# beers_test(NAME <name> COMMAND <command> [<argument>...]
#            [WORKING_DIRECTORY <directory>]
#            [ENVIRONMENT <var>=<value>...]
#            [TIMEOUT <seconds>]
#            [PROCESSORS <n> | THREADS_FROM_COMMAND]
#            [RESOURCE_LOCK <lock>...] [RUN_SERIAL]
#            [SKIP_RETURN_CODE <code>]
#            [LABELS <label>...] [TIMING])
#
# add_test plus the listed test properties.  THREADS_FROM_COMMAND declares
# the command's thread argument (--threads N or -j N) as PROCESSORS when it
# is 2 or more, so that ctest -j does not run more busy threads than it has
# slots.  A test whose command runs the beers executable is registered only
# where that executable is built.
#
# Every test gets the label of its kind after its own LABELS (ctest -L and
# -LE select by them):
#   beers_instance  the command runs the beers executable (directly, through
#                   a checker script, or as an argument of a test program)
#   beers_unit      the command does not run the beers executable: a test
#                   program (some of them solve whole instances through the
#                   library), a checker's self-test, a repository check
#   beers_timing    with TIMING: the tests that run alone (RUN_SERIAL),
#                   the user-heuristic cases under the wall-clock lock, the
#                   named checks of a wall-clock limit (the overrun units,
#                   PADM's wall mode, the rounding's persistent wall
#                   allowance, the user heuristic's deadline), and the
#                   programs and scripts with a wall-clock bound among
#                   their checks.
# The upstream suite in third_party/highs/check carries the label upstream.
function(beers_test)
  cmake_parse_arguments(PARSE_ARGV 0 _bt "${_BEERS_TEST_FLAGS}"
    "NAME;${_BEERS_TEST_VALUES}" "COMMAND;${_BEERS_TEST_LISTS}")
  # A quoted list value ("A=1;B=2") counts as its elements.
  foreach(_kw IN LISTS _BEERS_TEST_LISTS)
    if(DEFINED _bt_${_kw})
      string(REPLACE "\\;" ";" _bt_${_kw} "${_bt_${_kw}}")
    endif()
  endforeach()
  if(_bt_UNPARSED_ARGUMENTS)
    message(FATAL_ERROR "beers_test(${_bt_NAME}): unknown arguments "
      "${_bt_UNPARSED_ARGUMENTS}")
  endif()
  string(FIND "${_bt_COMMAND}" "$<TARGET_FILE:beers>" _runs_beers)
  if(NOT _runs_beers EQUAL -1 AND NOT TARGET beers)
    return()
  endif()
  if(DEFINED _bt_WORKING_DIRECTORY)
    add_test(NAME "${_bt_NAME}" COMMAND ${_bt_COMMAND}
      WORKING_DIRECTORY "${_bt_WORKING_DIRECTORY}")
  else()
    add_test(NAME "${_bt_NAME}" COMMAND ${_bt_COMMAND})
  endif()
  if(_bt_THREADS_FROM_COMMAND AND NOT DEFINED _bt_PROCESSORS)
    _beers_command_threads(_threads ${_bt_COMMAND})
    if(_threads GREATER 1)
      set(_bt_PROCESSORS ${_threads})
    endif()
  endif()
  if(_runs_beers EQUAL -1)
    list(APPEND _bt_LABELS beers_unit)
  else()
    list(APPEND _bt_LABELS beers_instance)
  endif()
  if(_bt_TIMING)
    list(APPEND _bt_LABELS beers_timing)
  endif()
  foreach(_kw TIMEOUT PROCESSORS SKIP_RETURN_CODE ENVIRONMENT RESOURCE_LOCK
                LABELS)
    if(DEFINED _bt_${_kw})
      set_tests_properties("${_bt_NAME}" PROPERTIES ${_kw} "${_bt_${_kw}}")
    endif()
  endforeach()
  if(_bt_RUN_SERIAL)
    set_tests_properties("${_bt_NAME}" PROPERTIES RUN_SERIAL TRUE)
  endif()
endfunction()

# beers_instance_test(<name> <instance> <time limit>
#                     [<check_kkt_bounds.py argument>...]
#                     [<property keyword of beers_test>...])
#
# Solves <instance> (relative to BEERS_INSTANCE_ROOT) with the beers
# executable under check_kkt_bounds.py, which judges the answer against the
# instance's optimum under the run's relaxation in reference_optima.txt
# (which a run that ends Optimal must have), the solver's status and exit
# code, and the --require / --forbid patterns of the arguments.  The
# relaxation is lp-lp unless the arguments name another (--relaxation
# mip-lp); a mip-lp run gets BEERS_ALLOW_MIP_LP=1, the switch of the internal
# relaxation (solver_options.md), after its other ENVIRONMENT entries.  The test
# declares the solver's thread count (--threads N) as PROCESSORS.
#
# NODE_LIMIT <n> among the arguments stands for the node limit
# --solver-arg=-o --solver-arg=mip_max_nodes=<n>, in its place: a run that
# ends on the node limit does not depend on the machine's speed, and the
# time limit then only guards against a hang.
#
# The property keywords come after the arguments.
function(beers_instance_test NAME INSTANCE TIME_LIMIT)
  # The arguments one by one (ARGV<i>, not ARGN), so that the property
  # keywords after a pattern with an unmatched "[" are still found.  In the
  # command itself such a pattern joins the arguments after it into one
  # (CMake lists), so it must be the last argument, as in
  # beers_rootprimal_off.
  set(_args)
  set(_props)
  set(_in_props FALSE)
  set(_node_limit FALSE)
  set(_keywords ${_BEERS_TEST_FLAGS} ${_BEERS_TEST_VALUES} ${_BEERS_TEST_LISTS})
  if(ARGC GREATER 3)
    math(EXPR _last "${ARGC} - 1")
    foreach(_i RANGE 3 ${_last})
      set(_arg "${ARGV${_i}}")
      if(_in_props OR _arg IN_LIST _keywords)
        set(_in_props TRUE)
        list(APPEND _props "${_arg}")
      elseif(_node_limit)
        list(APPEND _args --solver-arg=-o --solver-arg=mip_max_nodes=${_arg})
        set(_node_limit FALSE)
      elseif(_arg STREQUAL "NODE_LIMIT")
        set(_node_limit TRUE)
      else()
        list(APPEND _args "${_arg}")
      endif()
    endforeach()
  endif()
  cmake_parse_arguments(_bit "${_BEERS_TEST_FLAGS}" "${_BEERS_TEST_VALUES}"
    "${_BEERS_TEST_LISTS}" ${_props})
  set(_relaxation lp-lp)
  set(_take_next FALSE)
  foreach(_arg IN LISTS _args)
    if(_take_next)
      set(_relaxation "${_arg}")
      set(_take_next FALSE)
    elseif(_arg STREQUAL "--relaxation")
      set(_take_next TRUE)
    endif()
  endforeach()
  if(_relaxation STREQUAL "mip-lp"
     AND NOT "BEERS_ALLOW_MIP_LP=1" IN_LIST _bit_ENVIRONMENT)
    list(APPEND _bit_ENVIRONMENT "BEERS_ALLOW_MIP_LP=1")
  endif()
  set(_bit_THREADS_FROM_COMMAND TRUE)
  _beers_property_args(_props _bit)
  beers_test(NAME "${NAME}"
    COMMAND ${Python3_EXECUTABLE} "${BEERS_SCRIPT}"
            --kkt-solver     "$<TARGET_FILE:beers>"
            --instance       "${BEERS_INSTANCE_ROOT}/${INSTANCE}"
            --time-limit     ${TIME_LIMIT}
            ${_args}
    ${_props})
endfunction()

# beers_check_command_test(NAME <name>
#                          [EXPECT_EXIT <code>] [REQUIRE <pattern>...]
#                          [FORBID <pattern>...]
#                          COMMAND <command> [<argument>...]
#                          [<property keyword of beers_test>...])
#
# Runs <command> under check_command.py, which passes only if the command
# exits with <code> (default 0), every REQUIRE pattern matches its output and
# no FORBID pattern does.  Unlike PASS_REGULAR_EXPRESSION this keeps the exit
# code in the verdict.
function(beers_check_command_test)
  cmake_parse_arguments(_bcc "${_BEERS_TEST_FLAGS}"
    "NAME;EXPECT_EXIT;${_BEERS_TEST_VALUES}"
    "REQUIRE;FORBID;COMMAND;${_BEERS_TEST_LISTS}" ${ARGN})
  set(_judge)
  if(DEFINED _bcc_EXPECT_EXIT)
    list(APPEND _judge --expect-exit ${_bcc_EXPECT_EXIT})
  endif()
  foreach(_pattern IN LISTS _bcc_REQUIRE)
    list(APPEND _judge --require "${_pattern}")
  endforeach()
  foreach(_pattern IN LISTS _bcc_FORBID)
    list(APPEND _judge --forbid "${_pattern}")
  endforeach()
  _beers_property_args(_props _bcc)
  beers_test(NAME "${_bcc_NAME}"
    COMMAND ${Python3_EXECUTABLE} "${BEERS_CHECK_COMMAND}" ${_judge} --
            ${_bcc_COMMAND}
    ${_props})
endfunction()
