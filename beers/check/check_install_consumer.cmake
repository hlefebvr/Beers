# ctest beers_install_consumer: install the build tree into a fresh prefix,
# check that the installed headers are self-contained
# (check_installed_headers.py), build beers/examples/bilevel_user_heuristic.cpp
# against the install tree through find_package(beers) and run it.
#
# cmake -DBUILD_DIR=... -DSOURCE_DIR=... -DWORK_DIR=... -DPYTHON=...
#       -DCXX_COMPILER=... -DGENERATOR=... -DINSTANCE=... -P <this file>

foreach(_var BUILD_DIR SOURCE_DIR WORK_DIR PYTHON CXX_COMPILER GENERATOR INSTANCE)
  if(NOT DEFINED ${_var})
    message(FATAL_ERROR "check_install_consumer.cmake: ${_var} is not set")
  endif()
endforeach()

function(_run what)
  execute_process(COMMAND ${ARGN} RESULT_VARIABLE _rc
                  OUTPUT_VARIABLE _out ERROR_VARIABLE _out)
  if(NOT _rc EQUAL 0)
    message("${_out}")
    message(FATAL_ERROR "${what} failed (${_rc})")
  endif()
  set(_last_output "${_out}" PARENT_SCOPE)
endfunction()

set(_prefix "${WORK_DIR}/prefix")
set(_consumer "${WORK_DIR}/consumer")
file(REMOVE_RECURSE "${WORK_DIR}")

_run("install" ${CMAKE_COMMAND} --install "${BUILD_DIR}" --prefix "${_prefix}")

_run("installed header check" ${PYTHON}
     "${SOURCE_DIR}/beers/check/check_installed_headers.py"
     --prefix "${_prefix}" --source "${SOURCE_DIR}" --build "${BUILD_DIR}")
message("${_last_output}")

_run("consumer configure" ${CMAKE_COMMAND}
     -S "${SOURCE_DIR}/beers/check/install_consumer" -B "${_consumer}"
     -G "${GENERATOR}"
     -DCMAKE_BUILD_TYPE=Release
     "-DCMAKE_CXX_COMPILER=${CXX_COMPILER}"
     "-DCMAKE_PREFIX_PATH=${_prefix}"
     "-DBEERS_EXAMPLE_SOURCE=${SOURCE_DIR}/beers/examples/bilevel_user_heuristic.cpp")
_run("consumer build" ${CMAKE_COMMAND} --build "${_consumer}")

find_program(_example bilevel_user_heuristic PATHS "${_consumer}"
             PATH_SUFFIXES Release NO_DEFAULT_PATH)
if(NOT _example)
  message(FATAL_ERROR "the consumer build made no bilevel_user_heuristic")
endif()
_run("example run" "${_example}" "${INSTANCE}" 60)
if(NOT _last_output MATCHES "leader-bound-walk: [1-9][0-9]* call")
  message("${_last_output}")
  message(FATAL_ERROR "the example ran without a call of its heuristic")
endif()
message("install consumer: built and ran against ${_prefix}")
