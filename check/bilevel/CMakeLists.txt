# ---------------------------------------------------------------------------
# CTest cases for the standalone HiGHS bilevel solver (highs-bilevel).
#
# Drives the binary through check_kkt_bounds.py, which asserts the returned
# objective equals the reference optimum in reference_optima.txt (and that the
# solver does NOT report Infeasible) for every listed instance. Instances are
# vendored under instances/ so the fork is self-testing without the wrapper.
#
# Unlike the wrapper, no LD_LIBRARY_PATH juggling is needed: highs-bilevel-bin
# links the fork's libhighs directly (RPATH), so the fork-only complementarity
# symbols always resolve.
# ---------------------------------------------------------------------------

if(BUILD_BILEVEL)
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(NOT Python3_Interpreter_FOUND)
    message(STATUS "Bilevel CTest: python3 not found; skipping bilevel tests")
    return()
  endif()

  set(HBS_SCRIPT        "${CMAKE_CURRENT_SOURCE_DIR}/check_kkt_bounds.py")
  set(HBS_INSTANCE_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/instances")
  # Mechanism isolation for the older experimental cut controls only.
  # General end-to-end cases below retain automatic density coverage.
  set(_packing_cut_control_env HBS_DENSITY_RESOURCE_PRICE_BOUND=0)
  add_executable(hbs-test-packing-response-provider TestPackingResponseIntersection.cpp)
  target_link_libraries(hbs-test-packing-response-provider PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-packing-response-provider PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_packing_response_provider COMMAND hbs-test-packing-response-provider)
  set_tests_properties(hbs_unit_packing_response_provider PROPERTIES TIMEOUT 60)
  add_executable(hbs-test-packing-response-intersection TestPackingResponseIntersectionCuts.cpp)
  target_link_libraries(hbs-test-packing-response-intersection PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-packing-response-intersection PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_packing_response_intersection COMMAND hbs-test-packing-response-intersection)
  set_tests_properties(hbs_unit_packing_response_intersection PROPERTIES TIMEOUT 60)
  foreach(_response_ic_mode lp-lp mip-lp)
    add_test(NAME "hbs_packing_response_intersection_${_response_ic_mode}"
      COMMAND ${CMAKE_COMMAND} -E env HBS_PACKING_RESPONSE_INTERSECTION_CUTS=1
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
        --time-limit 30 --relaxation ${_response_ic_mode} --threads 1 --require-optimal)
  endforeach()
  add_executable(hbs-test-packing-resource-response TestPackingResourceResponseCuts.cpp)
  target_link_libraries(hbs-test-packing-resource-response PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-packing-resource-response PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_packing_resource_response COMMAND hbs-test-packing-resource-response)
  set_tests_properties(hbs_unit_packing_resource_response PROPERTIES TIMEOUT 60)
  foreach(_response_mode lp-lp mip-lp)
    set(_response_require [=[packing-resource-response-cuts.*matched=1]=])
    if(_response_mode STREQUAL "mip-lp")
      set(_response_require [=[packing-resource-response-cuts.*added=0.*requires lp-lp]=])
    endif()
    add_test(NAME "hbs_packing_resource_response_${_response_mode}"
      COMMAND ${CMAKE_COMMAND} -E env HBS_PACKING_RESOURCE_RESPONSE_CUTS=1
        HBS_SD_ROOT_AGG_EXACT_SCALE=1
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
        --time-limit 30 --relaxation ${_response_mode} --threads 1 --require-optimal
        --require "${_response_require}")
  endforeach()
  add_executable(hbs-test-other-resource-density-price-bound TestOtherResourceDensityPriceBound.cpp)
  target_link_libraries(hbs-test-other-resource-density-price-bound PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-other-resource-density-price-bound PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_other_resource_density_price_bound COMMAND hbs-test-other-resource-density-price-bound)
  set_tests_properties(hbs_unit_other_resource_density_price_bound PROPERTIES TIMEOUT 60)
  foreach(_other_density_mode lp-lp mip-lp)
    set(_other_density_require [=[other-resource-density-price-bound.*matched=1]=])
    if(_other_density_mode STREQUAL "mip-lp")
      set(_other_density_require [=[other-resource-density-price-bound.*added=0.*requires lp-lp]=])
    endif()
    add_test(NAME "hbs_other_resource_density_${_other_density_mode}"
      COMMAND ${CMAKE_COMMAND} -E env HBS_OTHER_RESOURCE_DENSITY_PRICE_BOUND=1
        HBS_SD_ROOT_AGG_EXACT_SCALE=1
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
        --time-limit 30 --relaxation ${_other_density_mode} --threads 1 --require-optimal
        --require "${_other_density_require}")
  endforeach()
  add_executable(hbs-test-global-cut-menu TestGlobalCutMenu.cpp)
  target_link_libraries(hbs-test-global-cut-menu PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-global-cut-menu PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_global_cut_menu COMMAND hbs-test-global-cut-menu)
  set_tests_properties(hbs_unit_global_cut_menu PROPERTIES TIMEOUT 120)
  add_executable(hbs-test-conic-exchange TestConicExchangeCuts.cpp)
  target_link_libraries(hbs-test-conic-exchange PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-conic-exchange PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_conic_exchange COMMAND hbs-test-conic-exchange)
  set_tests_properties(hbs_unit_conic_exchange PROPERTIES TIMEOUT 120)
  foreach(_conic 0 1)
    set(_conic_args --forbid "conic-exchange-cuts")
    if(_conic STREQUAL "1")
      set(_conic_args --require [=[conic-exchange-cuts.*matched=1]=])
    endif()
    add_test(NAME "hbs_conic_exchange_lp_${_conic}"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_CONIC_EXCHANGE_CUTS=${_conic}
        HBS_PACKING_PRICE_MIXING_CUTS=0 HBS_PACKING_MAXIMALITY_CUTS=0
        HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
        HBS_RADIAL_POLICY_BOUND=0 HBS_OPTIMIZED_RADIAL_BOUND=0
        HBS_RADIAL_VALUE_CGLP=0 HBS_RADIAL_CGLP_CUTS=0
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
        --time-limit 30 --relaxation lp-lp --threads 1 --require-optimal ${_conic_args})
  endforeach()
  add_test(NAME hbs_conic_exchange_mip_refusal
    COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_CONIC_EXCHANGE_CUTS=1
      HBS_CONIC_EXCHANGE_GLOBAL_MENU=1 HBS_CONIC_EXCHANGE_SLACK_CUTS=1
      HBS_PACKING_PRICE_MIXING_CUTS=0 HBS_PACKING_MAXIMALITY_CUTS=0
      HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
      HBS_RADIAL_POLICY_BOUND=0 HBS_OPTIMIZED_RADIAL_BOUND=0
      HBS_RADIAL_VALUE_CGLP=0 HBS_RADIAL_CGLP_CUTS=0
      ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
      --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
      --time-limit 30 --relaxation mip-lp --threads 1 --require-optimal
      --require [=[conic-exchange-cuts.*added=0.*requires lp-lp]=])

  foreach(_slack_cglp 0 1)
    set(_slack_cglp_args --forbid "slack-clause-cglp-cuts")
    if(_slack_cglp STREQUAL "1")
      set(_slack_cglp_args --require [=[slack-clause-cglp-cuts.*matched=1]=])
    endif()
    add_test(NAME "hbs_slack_clause_lp_${_slack_cglp}"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_SLACK_CLAUSE_CGLP_CUTS=${_slack_cglp}
        HBS_CONIC_EXCHANGE_CUTS=0 HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS=0
        HBS_PACKING_PRICE_MIXING_CUTS=0 HBS_PACKING_MAXIMALITY_CUTS=0
        HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
        HBS_RADIAL_POLICY_BOUND=0 HBS_OPTIMIZED_RADIAL_BOUND=0
        HBS_RADIAL_VALUE_CGLP=0 HBS_RADIAL_CGLP_CUTS=0
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
        --time-limit 30 --relaxation lp-lp --threads 1 --require-optimal ${_slack_cglp_args})
  endforeach()
  add_test(NAME hbs_slack_clause_mip_refusal
    COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_SLACK_CLAUSE_CGLP_CUTS=1
      HBS_CONIC_EXCHANGE_CUTS=0 HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS=0
      HBS_PACKING_PRICE_MIXING_CUTS=0 HBS_PACKING_MAXIMALITY_CUTS=0
      HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
      HBS_RADIAL_POLICY_BOUND=0 HBS_OPTIMIZED_RADIAL_BOUND=0
      HBS_RADIAL_VALUE_CGLP=0 HBS_RADIAL_CGLP_CUTS=0
      ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
      --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
      --time-limit 30 --relaxation mip-lp --threads 1 --require-optimal
      --require [=[slack-clause-cglp-cuts.*added=0.*requires lp-lp]=])

  foreach(_native_diagonal 0 1)
    set(_native_diagonal_args --forbid "native-diagonal-policy-cuts")
    if(_native_diagonal STREQUAL "1")
      set(_native_diagonal_args --require [=[native-diagonal-policy-cuts.*matched=1.*direct_lps=1]=])
    endif()
    add_test(NAME "hbs_native_diagonal_lp_${_native_diagonal}"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_NATIVE_DIAGONAL_POLICY_CUTS=${_native_diagonal}
        HBS_NATIVE_DIAGONAL_POLICY_MAXROWS=1 HBS_SLACK_CLAUSE_CGLP_CUTS=0
        HBS_CONIC_EXCHANGE_CUTS=0 HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS=0
        HBS_PACKING_PRICE_MIXING_CUTS=0 HBS_PACKING_MAXIMALITY_CUTS=0
        HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
        HBS_RADIAL_POLICY_BOUND=0 HBS_OPTIMIZED_RADIAL_BOUND=0
        HBS_RADIAL_VALUE_CGLP=0 HBS_RADIAL_CGLP_CUTS=0
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
        --time-limit 30 --relaxation lp-lp --threads 1 --require-optimal ${_native_diagonal_args})
  endforeach()
  add_test(NAME hbs_native_diagonal_mip_refusal
    COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_NATIVE_DIAGONAL_POLICY_CUTS=1 HBS_NATIVE_DIAGONAL_POLICY_MAXROWS=1
      HBS_SLACK_CLAUSE_CGLP_CUTS=0 HBS_CONIC_EXCHANGE_CUTS=0 HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS=0
      HBS_PACKING_PRICE_MIXING_CUTS=0 HBS_PACKING_MAXIMALITY_CUTS=0
      HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
      HBS_RADIAL_POLICY_BOUND=0 HBS_OPTIMIZED_RADIAL_BOUND=0
      HBS_RADIAL_VALUE_CGLP=0 HBS_RADIAL_CGLP_CUTS=0
      ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
      --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
      --time-limit 30 --relaxation mip-lp --threads 1 --require-optimal
      --require [=[native-diagonal-policy-cuts.*added=0.*requires lp-lp]=])
  set(_resource_cap_env
    ${_packing_cut_control_env}
    HBS_NATIVE_DIAGONAL_POLICY_CUTS=0 HBS_SLACK_CLAUSE_CGLP_CUTS=0
    HBS_CONIC_EXCHANGE_CUTS=0 HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS=0
    HBS_PACKING_PRICE_MIXING_CUTS=0 HBS_PACKING_MAXIMALITY_CUTS=0
    HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
    HBS_RADIAL_POLICY_BOUND=0 HBS_OPTIMIZED_RADIAL_BOUND=0
    HBS_RADIAL_VALUE_CGLP=0 HBS_RADIAL_CGLP_CUTS=0 HBS_RADIAL_PROFIT_CUT=0
    HBS_RESPONSE_CUTS=0 HBS_PACKING_STRATEGY_CUTS=0
    HBS_PACKING_PRECEDENCE=0 HBS_PACKING_AGGREGATE=0)
  foreach(_resource_cap_arm off box lp)
    set(_resource_cap_enabled 1)
    set(_resource_cap_mode 1)
    if(_resource_cap_arm STREQUAL "off")
      set(_resource_cap_enabled 0)
      set(_resource_cap_args --forbid "resource-price-cap")
    elseif(_resource_cap_arm STREQUAL "box")
      set(_resource_cap_mode 0)
      set(_resource_cap_args --require [=[resource-price-cap.*matched=1.*added=1.*mode=0.*lp_solves=0]=])
    else()
      set(_resource_cap_args --require [=[resource-price-cap.*matched=1.*added=1.*mode=1.*lp_solves=1]=])
    endif()
    add_test(NAME "hbs_resource_price_cap_${_resource_cap_arm}"
      COMMAND ${CMAKE_COMMAND} -E env ${_resource_cap_env}
        HBS_RESOURCE_PRICE_CAP_CUT=${_resource_cap_enabled} HBS_RESOURCE_PRICE_CAP_MODE=${_resource_cap_mode}
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
        --time-limit 30 --relaxation lp-lp --threads 1 --require-optimal ${_resource_cap_args})
  endforeach()
  add_test(NAME hbs_resource_price_cap_mip_refusal
    COMMAND ${CMAKE_COMMAND} -E env ${_resource_cap_env}
      HBS_RESOURCE_PRICE_CAP_CUT=1 HBS_RESOURCE_PRICE_CAP_MODE=1
      ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
      --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
      --time-limit 30 --relaxation mip-lp --threads 1 --require-optimal
      --require [=[resource-price-cap.*added=0.*requires lp-lp]=])
  add_executable(hbs-test-resource-price-cap TestResourcePriceCap.cpp)
  target_link_libraries(hbs-test-resource-price-cap PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-resource-price-cap PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_resource_price_cap COMMAND hbs-test-resource-price-cap)
  set_tests_properties(hbs_unit_resource_price_cap PROPERTIES TIMEOUT 120)

  foreach(_density_arm off on auto default)
    set(_density_flags HBS_DENSITY_RESOURCE_PRICE_BOUND=0)
    set(_density_args --forbid "density-resource-price-bound")
    if(_density_arm STREQUAL "on")
      set(_density_flags HBS_DENSITY_RESOURCE_PRICE_BOUND=1)
      set(_density_args --require [=[density-resource-price-bound.*matched=1.*added=2.*finite_caps=2.*lp_solves=0.*mode=force]=])
    elseif(_density_arm STREQUAL "auto")
      set(_density_flags HBS_DENSITY_RESOURCE_PRICE_BOUND=auto)
    elseif(_density_arm STREQUAL "default")
      set(_density_flags --unset=HBS_DENSITY_RESOURCE_PRICE_BOUND)
    endif()
    add_test(NAME "hbs_density_resource_price_${_density_arm}"
      COMMAND ${CMAKE_COMMAND} -E env ${_resource_cap_env}
        HBS_RESOURCE_PRICE_CAP_CUT=0 ${_density_flags}
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
        --time-limit 30 --relaxation lp-lp --threads 1 --require-optimal ${_density_args})
  endforeach()
  add_test(NAME hbs_density_resource_price_mip_refusal
    COMMAND ${CMAKE_COMMAND} -E env ${_resource_cap_env}
      HBS_RESOURCE_PRICE_CAP_CUT=0 HBS_DENSITY_RESOURCE_PRICE_BOUND=1
      ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
      --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
      --time-limit 30 --relaxation mip-lp --threads 1 --require-optimal
      --require [=[density-resource-price-bound.*added=0.*requires lp-lp]=])
  foreach(_density_three_arm default auto off force mip_auto mip_force)
    set(_density_three_flags --unset=HBS_DENSITY_RESOURCE_PRICE_BOUND)
    set(_density_three_relaxation lp-lp)
    set(_density_three_assert --require [=[density-resource-price-bound.*matched=1.*added=3.*finite_caps=3.*lp_solves=0.*mode=auto]=])
    if(_density_three_arm STREQUAL "auto")
      set(_density_three_flags HBS_DENSITY_RESOURCE_PRICE_BOUND=auto)
    elseif(_density_three_arm STREQUAL "off")
      set(_density_three_flags HBS_DENSITY_RESOURCE_PRICE_BOUND=0)
      set(_density_three_assert --forbid "density-resource-price-bound")
    elseif(_density_three_arm STREQUAL "force")
      set(_density_three_flags HBS_DENSITY_RESOURCE_PRICE_BOUND=1)
      set(_density_three_assert --require [=[density-resource-price-bound.*matched=1.*added=3.*finite_caps=3.*lp_solves=0.*mode=force]=])
    elseif(_density_three_arm STREQUAL "mip_auto")
      set(_density_three_relaxation mip-lp)
      set(_density_three_flags HBS_DENSITY_RESOURCE_PRICE_BOUND=auto)
      set(_density_three_assert --forbid "density-resource-price-bound")
    elseif(_density_three_arm STREQUAL "mip_force")
      set(_density_three_relaxation mip-lp)
      set(_density_three_flags HBS_DENSITY_RESOURCE_PRICE_BOUND=1)
      set(_density_three_assert --require [=[density-resource-price-bound.*added=0.*mode=force.*requires lp-lp]=])
    endif()
    add_test(NAME "hbs_density_resource_price_three_${_density_three_arm}"
      COMMAND ${CMAKE_COMMAND} -E env ${_resource_cap_env}
        HBS_RESOURCE_PRICE_CAP_CUT=0 ${_density_three_flags}
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/packing_density_auto_3"
        --time-limit 30 --relaxation ${_density_three_relaxation} --threads 1 --require-optimal ${_density_three_assert})
  endforeach()
  foreach(_density_single_arm force auto off mip_force)
    set(_density_single_flags HBS_DENSITY_RESOURCE_PRICE_BOUND=1)
    set(_density_single_relaxation lp-lp)
    set(_density_single_assert --require [=[density-resource-price-bound.*matched=1.*added=1.*finite_caps=1.*lp_solves=0.*mode=force]=])
    if(_density_single_arm STREQUAL "auto")
      set(_density_single_flags HBS_DENSITY_RESOURCE_PRICE_BOUND=auto)
      set(_density_single_assert --forbid "density-resource-price-bound")
    elseif(_density_single_arm STREQUAL "off")
      set(_density_single_flags HBS_DENSITY_RESOURCE_PRICE_BOUND=0)
      set(_density_single_assert --forbid "density-resource-price-bound")
    elseif(_density_single_arm STREQUAL "mip_force")
      set(_density_single_relaxation mip-lp)
      set(_density_single_assert --require [=[density-resource-price-bound.*added=0.*mode=force.*requires lp-lp]=])
    endif()
    add_test(NAME "hbs_density_resource_price_one_${_density_single_arm}"
      COMMAND ${CMAKE_COMMAND} -E env ${_resource_cap_env}
        HBS_RESOURCE_PRICE_CAP_CUT=0 ${_density_single_flags}
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/packing_density_one_resource"
        --time-limit 30 --relaxation ${_density_single_relaxation} --threads 1
        --require-optimal ${_density_single_assert})
  endforeach()
  add_executable(hbs-test-density-resource-price-bound TestDensityResourcePriceBound.cpp)
  target_link_libraries(hbs-test-density-resource-price-bound PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-density-resource-price-bound PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_density_resource_price_bound COMMAND hbs-test-density-resource-price-bound)
  set_tests_properties(hbs_unit_density_resource_price_bound PROPERTIES TIMEOUT 120)

  add_executable(hbs-test-quantitative-recourse TestQuantitativeRecoursePolicy.cpp)
  target_link_libraries(hbs-test-quantitative-recourse PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-quantitative-recourse PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_quantitative_recourse COMMAND hbs-test-quantitative-recourse)
  set_tests_properties(hbs_unit_quantitative_recourse PROPERTIES TIMEOUT 120)

  add_executable(hbs-test-native-packing-policy TestNativePackingPolicyCuts.cpp)
  target_link_libraries(hbs-test-native-packing-policy PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-native-packing-policy PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_native_packing_policy COMMAND hbs-test-native-packing-policy)
  set_tests_properties(hbs_unit_native_packing_policy PROPERTIES TIMEOUT 120)

  add_executable(hbs-test-slack-clause-cglp TestSlackClauseCglp.cpp)
  target_link_libraries(hbs-test-slack-clause-cglp PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-slack-clause-cglp PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_slack_clause_cglp COMMAND hbs-test-slack-clause-cglp)
  set_tests_properties(hbs_unit_slack_clause_cglp PROPERTIES TIMEOUT 120)
  add_executable(hbs-test-slack-clause-root TestSlackClauseRootCuts.cpp)
  target_link_libraries(hbs-test-slack-clause-root PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-slack-clause-root PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_slack_clause_root COMMAND hbs-test-slack-clause-root)
  set_tests_properties(hbs_unit_slack_clause_root PROPERTIES TIMEOUT 120)
  add_executable(hbs-test-resource-core-price-floor TestResourceCorePriceFloor.cpp)
  target_link_libraries(hbs-test-resource-core-price-floor PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-resource-core-price-floor PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_resource_core_price_floor COMMAND hbs-test-resource-core-price-floor)
  set_tests_properties(hbs_unit_resource_core_price_floor PROPERTIES TIMEOUT 120)
  add_executable(hbs-test-packing-price-mixing TestPackingPriceMixingCuts.cpp)
  target_link_libraries(hbs-test-packing-price-mixing PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-packing-price-mixing PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_packing_price_mixing COMMAND hbs-test-packing-price-mixing)
  set_tests_properties(hbs_unit_packing_price_mixing PROPERTIES TIMEOUT 120)
  add_executable(hbs-test-vector-price-simplex-mixing TestVectorPriceSimplexMixing.cpp)
  target_link_libraries(hbs-test-vector-price-simplex-mixing PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-vector-price-simplex-mixing PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_vector_price_simplex_mixing COMMAND hbs-test-vector-price-simplex-mixing)
  set_tests_properties(hbs_unit_vector_price_simplex_mixing PROPERTIES TIMEOUT 120)
  add_executable(hbs-test-packing-cut-policy TestPackingCutPolicy.cpp)
  target_link_libraries(hbs-test-packing-cut-policy PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-packing-cut-policy PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_packing_cut_policy COMMAND hbs-test-packing-cut-policy)
  set_tests_properties(hbs_unit_packing_cut_policy PROPERTIES TIMEOUT 120)
  foreach(_mix 0 1)
    set(_mix_args --forbid "packing-price-mixing-cuts")
    if(_mix STREQUAL "1")
      set(_mix_args --require [=[packing-price-mixing-cuts.*matched=1.*added=[1-9]]=])
    endif()
    add_test(NAME "hbs_packing_price_mixing_lp_${_mix}"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_PACKING_PRICE_MIXING_CUTS=${_mix}
        HBS_PACKING_MAXIMALITY_CUTS=0 HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0
        HBS_RADIAL_POLICY_BOUND=0 HBS_RADIAL_VALUE_CGLP=0 HBS_RADIAL_CGLP_CUTS=0
        HBS_OPTIMIZED_RADIAL_BOUND=0 HBS_CRITICAL_PRICE_BOUND=0
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
        --time-limit 30 --relaxation lp-lp --threads 1 --require-optimal ${_mix_args})
  endforeach()
  add_test(NAME hbs_packing_price_mixing_mip_refusal
    COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_PACKING_PRICE_MIXING_CUTS=1
      HBS_PACKING_MAXIMALITY_CUTS=0 HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0
      HBS_RADIAL_POLICY_BOUND=0 HBS_RADIAL_VALUE_CGLP=0 HBS_RADIAL_CGLP_CUTS=0
      HBS_OPTIMIZED_RADIAL_BOUND=0 HBS_CRITICAL_PRICE_BOUND=0
      ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
      --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
      --time-limit 30 --relaxation mip-lp --threads 1 --require-optimal
      --require [=[packing-price-mixing-cuts.*added=0.*requires lp-lp]=])
  foreach(_resources 4 5)
    foreach(_auto_mode auto off mip)
      set(_auto_flags --unset=HBS_VECTOR_PRICE_BOUND --unset=HBS_VECTOR_PRICE_PRIMAL
        --unset=HBS_VECTOR_PRICE_SECONDS --unset=HBS_VECTOR_PRICE_COMPACT --unset=HBS_VECTOR_PRICE_WORK_SCALE)
      set(_auto_relaxation lp-lp)
      set(_auto_assert --require "vector-price-bound.*dimensions=${_resources}.*added=1"
        --require [=[vector-price-primal.*cached=1.*registered=1]=])
      if(_auto_mode STREQUAL "off")
        set(_auto_flags HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0)
        set(_auto_assert --forbid "vector-price-bound")
      elseif(_auto_mode STREQUAL "mip")
        set(_auto_relaxation mip-lp)
        set(_auto_assert --forbid "vector-price-bound")
      endif()
      add_test(NAME "hbs_packing_auto_${_resources}_${_auto_mode}"
        COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} ${_auto_flags}
          HBS_VECTOR_PRICE_SIMPLEX_MIXING=0 HBS_CRITICAL_PRICE_BOUND=0
          HBS_PACKING_PRICE_MIXING_CUTS=0 HBS_PACKING_MAXIMALITY_CUTS=0
          HBS_RADIAL_POLICY_BOUND=0 HBS_OPTIMIZED_RADIAL_BOUND=0
          HBS_RADIAL_VALUE_CGLP=0 HBS_RADIAL_CGLP_CUTS=0
          ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
          --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/packing_auto_${_resources}"
          --time-limit 30 --relaxation ${_auto_relaxation} --threads 1 --require-optimal ${_auto_assert})
    endforeach()
  endforeach()

  foreach(_rad_auto_mode auto off mip)
    set(_rad_auto_flags --unset=HBS_RADIAL_POLICY_BOUND)
    set(_rad_auto_relaxation lp-lp)
    set(_rad_auto_assert --require [=[radial-policy-bound.*added=1.*automatic_exact=1]=])
    if(_rad_auto_mode STREQUAL "off")
      set(_rad_auto_flags HBS_RADIAL_POLICY_BOUND=0)
      set(_rad_auto_assert --forbid "radial-policy-bound")
    elseif(_rad_auto_mode STREQUAL "mip")
      set(_rad_auto_relaxation mip-lp)
      set(_rad_auto_assert --forbid "radial-policy-bound")
    endif()
    add_test(NAME "hbs_packing_auto_6_${_rad_auto_mode}"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} ${_rad_auto_flags}
        HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
        HBS_PACKING_PRICE_MIXING_CUTS=0 HBS_PACKING_MAXIMALITY_CUTS=0
        HBS_RADIAL_POLICY_BOUND_LATE=0 HBS_OPTIMIZED_RADIAL_BOUND=0
        HBS_RADIAL_VALUE_CGLP=0 HBS_RADIAL_CGLP_CUTS=0
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}" --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/packing_auto_6"
        --time-limit 30 --relaxation ${_rad_auto_relaxation} --threads 1 --require-optimal ${_rad_auto_assert})
  endforeach()

  add_executable(hbs-test-packing-maximality TestPackingMaximalityCuts.cpp)
  target_link_libraries(hbs-test-packing-maximality PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-packing-maximality PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_packing_maximality COMMAND hbs-test-packing-maximality)
  set_tests_properties(hbs_unit_packing_maximality PROPERTIES TIMEOUT 120)
  foreach(_maximality 0 1)
    set(_maximality_args --forbid "packing-maximality-cuts")
    if(_maximality STREQUAL "1")
      set(_maximality_args --require [=[packing-maximality-cuts.*matched=1.*added=[1-9]]=])
    endif()
    add_test(NAME "hbs_packing_maximality_lp_${_maximality}"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_PACKING_MAXIMALITY_CUTS=${_maximality}
        HBS_RADIAL_VALUE_CGLP=0 HBS_RADIAL_CGLP_CUTS=0 HBS_RADIAL_LOCAL_POLICY=0
        HBS_OPTIMIZED_RADIAL_BOUND=0 HBS_RADIAL_PROFIT_CUT=0 HBS_RADIAL_POLICY_BOUND=0
        HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
        --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
        --time-limit 30 --relaxation lp-lp --threads 1 --require-optimal ${_maximality_args})
  endforeach()
  add_test(NAME hbs_packing_maximality_mip_refusal
    COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_PACKING_MAXIMALITY_CUTS=1
      HBS_RADIAL_VALUE_CGLP=0 HBS_RADIAL_CGLP_CUTS=0 HBS_RADIAL_LOCAL_POLICY=0
      HBS_OPTIMIZED_RADIAL_BOUND=0 HBS_RADIAL_PROFIT_CUT=0 HBS_RADIAL_POLICY_BOUND=0
      HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
      ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
      --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
      --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
      --time-limit 30 --relaxation mip-lp --threads 1 --require-optimal
      --require [=[packing-maximality-cuts.*added=0.*requires lp-lp]=])

  add_executable(hbs-test-deferred-floor TestDeferredObjectiveFloor.cpp)
  target_link_libraries(hbs-test-deferred-floor PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-deferred-floor PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_deferred_objective_floor COMMAND hbs-test-deferred-floor)
  set_tests_properties(hbs_unit_deferred_objective_floor PROPERTIES TIMEOUT 120)
  foreach(_late_mode lp-lp mip-lp)
    foreach(_late_parent 0 1)
      set(_late_args --forbid "radial-policy-bound")
      if(_late_parent STREQUAL "1")
        set(_late_args --require [=[radial-policy-bound.*matched=1.*added=0.*queued=1.*delivery=late]=])
      endif()
      add_test(NAME "hbs_radial_deferred_${_late_mode}_${_late_parent}"
        COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_RADIAL_POLICY_BOUND=${_late_parent}
          HBS_RADIAL_POLICY_BOUND_LATE=1 HBS_RADIAL_VALUE_CGLP=0
          HBS_RADIAL_CGLP_CUTS=0 HBS_RADIAL_LOCAL_POLICY=0
          HBS_OPTIMIZED_RADIAL_BOUND=0 HBS_RADIAL_PROFIT_CUT=0
          HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
          ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
          --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
          --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
          --time-limit 30 --relaxation ${_late_mode} --threads 1 --require-optimal ${_late_args})
    endforeach()
  endforeach()

  add_executable(hbs-test-radial-value-cglp TestRadialValueCglpCuts.cpp)
  target_link_libraries(hbs-test-radial-value-cglp PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-radial-value-cglp PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_radial_value_cglp COMMAND hbs-test-radial-value-cglp)
  set_tests_properties(hbs_unit_radial_value_cglp PROPERTIES TIMEOUT 120)
  foreach(_value 0 1)
    set(_value_args --forbid "radial-value-cglp")
    if(_value STREQUAL "1")
      set(_value_args --require [=[radial-value-cglp.*matched=1.*added=[1-9].*objective_rows=[1-9].*above_floor_rows=[1-9]]=])
    endif()
    add_test(NAME "hbs_radial_value_cglp_lp_${_value}"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_RADIAL_VALUE_CGLP=${_value}
        HBS_RADIAL_CGLP_CUTS=0 HBS_RADIAL_LOCAL_POLICY=0
        HBS_OPTIMIZED_RADIAL_BOUND=0 HBS_RADIAL_PROFIT_CUT=0 HBS_RADIAL_POLICY_BOUND=0
        HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
        --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
        --time-limit 30 --relaxation lp-lp --threads 1 --require-optimal ${_value_args})
  endforeach()
  add_test(NAME hbs_radial_value_cglp_mip_refusal
    COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_RADIAL_VALUE_CGLP=1
      HBS_RADIAL_CGLP_CUTS=0 HBS_RADIAL_LOCAL_POLICY=0
      HBS_OPTIMIZED_RADIAL_BOUND=0 HBS_RADIAL_PROFIT_CUT=0 HBS_RADIAL_POLICY_BOUND=0
      HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
      ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
      --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
      --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
      --time-limit 30 --relaxation mip-lp --threads 1 --require-optimal
      --require [=[radial-value-cglp.*added=0.*requires lp-lp]=])

  add_executable(hbs-test-radial-cglp TestRadialCglpCuts.cpp)
  target_link_libraries(hbs-test-radial-cglp PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-radial-cglp PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_radial_cglp COMMAND hbs-test-radial-cglp)
  set_tests_properties(hbs_unit_radial_cglp PROPERTIES TIMEOUT 120)
  foreach(_cglp 0 1)
    set(_cglp_args --forbid "radial-cglp-cuts")
    if(_cglp STREQUAL "1")
      set(_cglp_args --require [=[radial-cglp-cuts.*matched=1.*added=[1-9]]=])
    endif()
    add_test(NAME "hbs_radial_cglp_lp_${_cglp}"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_RADIAL_CGLP_CUTS=${_cglp}
        HBS_RADIAL_PROFIT_CUT=0 HBS_RADIAL_POLICY_BOUND=0
        HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
        --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
        --time-limit 30 --relaxation lp-lp --threads 1 --require-optimal ${_cglp_args})
  endforeach()
  add_test(NAME hbs_radial_cglp_mip_refusal
    COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_RADIAL_CGLP_CUTS=1 HBS_RADIAL_LOCAL_POLICY=1
      HBS_RADIAL_PROFIT_CUT=0 HBS_RADIAL_POLICY_BOUND=0
      HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
      ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
      --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
      --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
      --time-limit 30 --relaxation mip-lp --threads 1 --require-optimal
      --require [=[radial-cglp-cuts.*added=0.*requires lp-lp]=])

  foreach(_local_parent 0 1)
    set(_local_args --forbid "radial-cglp-cuts")
    if(_local_parent STREQUAL "1")
      set(_local_args --require [=[radial-cglp-cuts.*local_policy=1.*local_lp_solves=[1-9].*local_candidates=[1-9].*local_cglp_solves=[1-9]]=])
    endif()
    add_test(NAME "hbs_radial_local_policy_lp_${_local_parent}"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_RADIAL_CGLP_CUTS=${_local_parent}
        HBS_RADIAL_LOCAL_POLICY=1 HBS_OPTIMIZED_RADIAL_BOUND=0
        HBS_RADIAL_PROFIT_CUT=0 HBS_RADIAL_POLICY_BOUND=0
        HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
        --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/optimized_radial_strict"
        --time-limit 30 --relaxation lp-lp --threads 1 --require-optimal ${_local_args})
  endforeach()

  add_executable(hbs-test-optimized-radial TestOptimizedRadialBound.cpp)
  target_link_libraries(hbs-test-optimized-radial PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-optimized-radial PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_optimized_radial COMMAND hbs-test-optimized-radial)
  set_tests_properties(hbs_unit_optimized_radial PROPERTIES TIMEOUT 120)
  foreach(_weighted 0 1)
    set(_weighted_args --forbid "optimized-radial-bound")
    if(_weighted STREQUAL "1")
      set(_weighted_args --require [=[optimized-radial-bound.*matched=1.*added=1.*certified_trials=[1-9]]=])
    endif()
    add_test(NAME "hbs_optimized_radial_lp_${_weighted}"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_OPTIMIZED_RADIAL_BOUND=${_weighted}
        HBS_RADIAL_CGLP_CUTS=0 HBS_RADIAL_PROFIT_CUT=0 HBS_RADIAL_POLICY_BOUND=0
        HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
        --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/optimized_radial_strict"
        --time-limit 30 --relaxation lp-lp --threads 1 --require-optimal ${_weighted_args})
  endforeach()
  add_test(NAME hbs_optimized_radial_mip
    COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_OPTIMIZED_RADIAL_BOUND=1
      HBS_RADIAL_CGLP_CUTS=0 HBS_RADIAL_PROFIT_CUT=0 HBS_RADIAL_POLICY_BOUND=0
      HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
      ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
      --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
      --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
      --time-limit 30 --relaxation mip-lp --threads 1 --require-optimal
      --require [=[optimized-radial-bound.*matched=1.*added=1]=])
  foreach(_mode lp-lp mip-lp)
    foreach(_radial 0 1)
      set(_radial_args --forbid "radial-policy-bound")
      if(_radial STREQUAL "1")
        set(_radial_args --require [=[radial-policy-bound.*matched=1.*added=1]=])
      endif()
      add_test(NAME "hbs_radial_policy_${_mode}_${_radial}"
        COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_RADIAL_POLICY_BOUND=${_radial}
          HBS_VECTOR_PRICE_BOUND=0 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
          ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
          --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
          --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
          --time-limit 30 --relaxation "${_mode}" --threads 1
          --require-optimal ${_radial_args})
    endforeach()
  endforeach()
  add_executable(hbs-test-radial-policy-bound TestRadialPolicyBound.cpp)
  target_link_libraries(hbs-test-radial-policy-bound PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-radial-policy-bound PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_radial_policy_bound COMMAND hbs-test-radial-policy-bound)
  set_tests_properties(hbs_unit_radial_policy_bound PROPERTIES TIMEOUT 120)
  foreach(_profit 0 1)
    set(_profit_args --forbid "radial-profit-cut")
    if(_profit STREQUAL "1")
      set(_profit_args --require [=[radial-profit-cut.*matched=1.*added=1]=])
    endif()
    add_test(NAME "hbs_radial_profit_lp_${_profit}"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_RADIAL_PROFIT_CUT=${_profit}
        HBS_RADIAL_POLICY_BOUND=0 HBS_VECTOR_PRICE_BOUND=0
        HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
        --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
        --time-limit 30 --relaxation lp-lp --threads 1 --require-optimal ${_profit_args})
  endforeach()
  add_test(NAME hbs_radial_profit_mip_refusal
    COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_RADIAL_PROFIT_CUT=1
      HBS_RADIAL_POLICY_BOUND=0 HBS_VECTOR_PRICE_BOUND=0
      HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
      ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
      --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
      --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/radial_policy_tworesources"
      --time-limit 30 --relaxation mip-lp --threads 1 --require-optimal
      --require [=[radial-profit-cut.*added=0.*requires lp-lp]=])

  foreach(_mode lp-lp mip-lp)
    foreach(_enabled 0 1 auto)
      set(_price_test "hbs_critical_price_${_mode}_${_enabled}")
      set(_price_args --forbid "critical-price-bound")
      if(NOT _enabled STREQUAL "0")
        set(_price_args --require [=[critical-price-bound.*matched=1.*added=1]=])
      endif()
      set(_price_env "HBS_CRITICAL_PRICE_BOUND=${_enabled}")
      if(_enabled STREQUAL "auto")
        set(_price_env --unset=HBS_CRITICAL_PRICE_BOUND)
      endif()
      add_test(NAME "${_price_test}"
        COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} ${_price_env}
          ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
          --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
          --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/critical_price_twoitems"
          --time-limit 30 --relaxation "${_mode}" --threads 1
          --require-optimal ${_price_args})
      add_test(NAME "hbs_critical_price_multibudget_${_mode}_${_enabled}"
        COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} ${_price_env}
          ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
          --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
          --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/multibudget_price_overlap"
          --time-limit 30 --relaxation "${_mode}" --threads 1
          --require-optimal ${_price_args})
    endforeach()
    add_test(NAME "hbs_critical_price_${_mode}_auto_refusal"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} --unset=HBS_CRITICAL_PRICE_BOUND
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
        --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/synthetic/synth_uh_response"
        --time-limit 30 --relaxation "${_mode}" --threads 1
        --require-optimal --forbid "critical-price-bound")
    add_test(NAME "hbs_critical_price_${_mode}_auto_refusal_mixed_snapshot"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} --unset=HBS_CRITICAL_PRICE_BOUND
        HBS_PACKING_RESOURCE_RESPONSE_CUTS=1
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
        --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/synthetic/synth_uh_response"
        --time-limit 30 --relaxation "${_mode}" --threads 1
        --require-optimal --forbid "critical-price-bound"
        --require "packing-resource-response-cuts")
  endforeach()

  add_executable(hbs-test-critical-price-bound TestCriticalPriceBound.cpp)
  target_link_libraries(hbs-test-critical-price-bound PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-critical-price-bound PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_critical_price_bound COMMAND hbs-test-critical-price-bound)
  set_tests_properties(hbs_unit_critical_price_bound PROPERTIES TIMEOUT 120)

  foreach(_mode lp-lp mip-lp)
    foreach(_enabled 0 1 auto)
      set(_vector_env "HBS_VECTOR_PRICE_BOUND=${_enabled}")
      set(_vector_args --forbid "vector-price-bound")
      if(_enabled STREQUAL "auto")
        set(_vector_env --unset=HBS_VECTOR_PRICE_BOUND)
      endif()
      if(NOT _enabled STREQUAL "0")
        set(_vector_args --require [=[vector-price-bound.*matched=1.*dimensions=2.*added=1]=])
      endif()
      add_test(NAME "hbs_vector_price_${_mode}_${_enabled}"
        COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} ${_vector_env}
          ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
          --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
          --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/vector_price_tworesources"
          --time-limit 30 --relaxation "${_mode}" --threads 1
          --require-optimal ${_vector_args})
    endforeach()
    add_test(NAME "hbs_vector_price_${_mode}_auto_refusal"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} --unset=HBS_VECTOR_PRICE_BOUND
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
        --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/synthetic/synth_uh_response"
        --time-limit 30 --relaxation "${_mode}" --threads 1
        --require-optimal --forbid "vector-price-bound")
  endforeach()
  add_executable(hbs-test-vector-price-bound TestVectorPriceBound.cpp)
  target_link_libraries(hbs-test-vector-price-bound PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-vector-price-bound PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_vector_price_bound COMMAND hbs-test-vector-price-bound)
  set_tests_properties(hbs_unit_vector_price_bound PROPERTIES TIMEOUT 120)
  foreach(_mode lp-lp mip-lp)
    add_test(NAME "hbs_vector_price_compact_${_mode}"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_VECTOR_PRICE_BOUND=1
        HBS_VECTOR_PRICE_COMPACT=1 HBS_VECTOR_PRICE_WORK_SCALE=2 HBS_VECTOR_PRICE_PRIMAL=0 HBS_CRITICAL_PRICE_BOUND=0
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
        --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/vector_price_tworesources"
        --time-limit 30 --relaxation "${_mode}" --threads 1 --require-optimal
        --require [=[vector-price-bound.*added=1.*compact=1.*relax_cols=6.*relax_rows=5.*max_boxes=10000.*max_lps=40000]=])
  endforeach()

  # The 3/4-budget fixture has value5/8 and a live root heuristic pass.
  # Its off control needs branching; the cached point must be certified and
  # injected (the star), not merely registered or queued.
  foreach(_primal 0 1)
    set(_primal_args --forbid "vector-price-primal")
    if(_primal STREQUAL "1")
      set(_primal_args
        --require [=[vector-price-bound.*matched=1.*added=0]=]
        --require [=[vector-price-primal.*cached=1.*registered=1]=]
        --require [=[^  \* vector-price-primal\s+0\.625\s+]=])
    endif()
    add_test(NAME "hbs_vector_price_primal_lp_${_primal}"
      COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_VECTOR_PRICE_PRIMAL=${_primal}
        HBS_VECTOR_PRICE_BOUND=0 HBS_CRITICAL_PRICE_BOUND=0
        ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
        --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
        --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/vector_price_witness"
        --time-limit 30 --relaxation lp-lp --threads 1 --require-optimal
        --solver-arg=--no-builtin-root-heur ${_primal_args})
  endforeach()
  add_test(NAME hbs_vector_price_primal_mip_refusal
    COMMAND ${CMAKE_COMMAND} -E env ${_packing_cut_control_env} HBS_VECTOR_PRICE_PRIMAL=1
      HBS_VECTOR_PRICE_BOUND=0 HBS_CRITICAL_PRICE_BOUND=0
      ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
      --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
      --instance "${HBS_INSTANCE_ROOT}/experimental-cuts/vector_price_tworesources"
      --time-limit 30 --relaxation mip-lp --threads 1 --require-optimal
      --require [=[vector-price-primal.*registered=0.*requires lp-lp]=]
      --forbid [=[vector-price-primal.*submitted=1]=])

  add_executable(hbs-test-packing-aggregate TestPackingAggregateCuts.cpp)
  target_link_libraries(hbs-test-packing-aggregate PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-packing-aggregate PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_packing_aggregate COMMAND hbs-test-packing-aggregate)
  set_tests_properties(hbs_unit_packing_aggregate PROPERTIES TIMEOUT 120)

  add_executable(hbs-test-packing-cuts TestPackingStrategyCuts.cpp)
  target_link_libraries(hbs-test-packing-cuts PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-packing-cuts PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_packing_cuts COMMAND hbs-test-packing-cuts)
  set_tests_properties(hbs_unit_packing_cuts PROPERTIES TIMEOUT 120)

  add_executable(hbs-test-response-cuts TestResponseCuts.cpp)
  target_link_libraries(hbs-test-response-cuts PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-response-cuts PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_response_cuts COMMAND hbs-test-response-cuts)
  set_tests_properties(hbs_unit_response_cuts PROPERTIES TIMEOUT 120)

  add_executable(hbs-test-heuristic-budget TestHeuristicBudget.cpp)
  target_link_libraries(hbs-test-heuristic-budget PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-heuristic-budget PRIVATE cxx_std_17)
  add_test(NAME hbs_heuristic_nominal_budget COMMAND hbs-test-heuristic-budget)
  set_tests_properties(hbs_heuristic_nominal_budget PROPERTIES
    ENVIRONMENT "HBS_DETERMINISTIC=1")

  add_executable(hbs-test-rounding-budget TestRoundingBudget.cpp)
  target_link_libraries(hbs-test-rounding-budget PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-rounding-budget PRIVATE cxx_std_17)
  set(_budget_backends highs)
  if(LP_IFACE_UPSTREAM)
    list(APPEND _budget_backends highs-upstream)
  endif()
  if(LP_IFACE_CPLEX)
    list(APPEND _budget_backends cplex)
  endif()
  foreach(_backend IN LISTS _budget_backends)
    add_test(NAME "hbs_user_service_budget_${_backend}"
      COMMAND "$<TARGET_FILE:hbs-test-user-heur>" detservice
        "${HBS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100"
        "$<TARGET_FILE:highs-bilevel-bin>")
    set_tests_properties("hbs_user_service_budget_${_backend}" PROPERTIES
      ENVIRONMENT "HBS_DETERMINISTIC=1;HBS_TICKS_PER_SEC=210000000;HBS_TEST_LP_BACKEND=${_backend}")
    add_test(NAME "hbs_deterministic_backend_${_backend}"
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_deterministic_backend.py"
        "$<TARGET_FILE:highs-bilevel-bin>" "${HBS_INSTANCE_ROOT}" "${_backend}")
    foreach(_case effort retry-budget zero deadline integer invalid-rate
                  invalid-rate-inf persistent-wall)
      set(_test "hbs_rounding_budget_${_backend}_${_case}")
      set(_mode "${_case}")
      if(_case STREQUAL "invalid-rate-inf")
        set(_mode "invalid-rate")
      endif()
      add_test(NAME "${_test}" COMMAND hbs-test-rounding-budget "${_mode}" "${_backend}")
      if(_case STREQUAL "persistent-wall")
        set_tests_properties("${_test}" PROPERTIES ENVIRONMENT "HBS_DETERMINISTIC=0")
      elseif(_case STREQUAL "invalid-rate")
        set_tests_properties("${_test}" PROPERTIES
          ENVIRONMENT "HBS_DETERMINISTIC=1;HBS_TICKS_PER_SEC=nan")
      elseif(_case STREQUAL "invalid-rate-inf")
        set_tests_properties("${_test}" PROPERTIES
          ENVIRONMENT "HBS_DETERMINISTIC=1;HBS_TICKS_PER_SEC=inf")
      elseif(_case STREQUAL "retry-budget")
        set_tests_properties("${_test}" PROPERTIES
          ENVIRONMENT "HBS_DETERMINISTIC=1;HBS_TICKS_PER_SEC=210000000")
      else()
        set_tests_properties("${_test}" PROPERTIES
          ENVIRONMENT "HBS_DETERMINISTIC=1;HBS_TICKS_PER_SEC=1")
      endif()
    endforeach()
  endforeach()

  add_executable(hbs-test-follower-unboundedness TestFollowerUnboundedness.cpp)
  target_link_libraries(hbs-test-follower-unboundedness PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-follower-unboundedness PRIVATE cxx_std_17)
  set_target_properties(hbs-test-follower-unboundedness PROPERTIES UNITY_BUILD OFF)
  add_test(NAME hbs_unit_follower_unboundedness COMMAND hbs-test-follower-unboundedness)
  add_test(NAME hbs_follower_unboundedness_cli
           COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_follower_unboundedness.py"
                   "$<TARGET_FILE:highs-bilevel-bin>")

  # Compile the actual certificate routine with unsafe arithmetic flags.
  # Rename its public symbol so these binaries cannot use the safe library copy.
  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    foreach(_mode fast finite)
      set(_target "hbs-test-follower-unboundedness-${_mode}")
      add_executable(${_target} TestFollowerUnboundednessArithmetic.cpp
        "${PROJECT_SOURCE_DIR}/highs/bilevel/core/follower_unboundedness.cpp")
      target_link_libraries(${_target} PRIVATE ${PROJECT_NAMESPACE}::highs)
      target_compile_features(${_target} PRIVATE cxx_std_17)
      target_compile_definitions(${_target} PRIVATE
        check_follower_unboundedness=hbs_unsafe_follower_unboundedness_check)
      set_target_properties(${_target} PROPERTIES UNITY_BUILD OFF)
      if(_mode STREQUAL "fast")
        target_compile_options(${_target} PRIVATE -ffast-math)
      else()
        target_compile_options(${_target} PRIVATE -ffinite-math-only)
      endif()
      add_test(NAME "hbs_follower_unboundedness_${_mode}_arithmetic" COMMAND ${_target})
    endforeach()
  endif()

  macro(_hbs_test TEST_NAME INSTANCE_RELPATH TIME_LIMIT SUFFIX)
    add_test(
      NAME "${TEST_NAME}${SUFFIX}_highs_bnb"
      COMMAND ${Python3_EXECUTABLE} "${HBS_SCRIPT}"
              --kkt-solver     "$<TARGET_FILE:highs-bilevel-bin>"
              --instance       "${HBS_INSTANCE_ROOT}/${INSTANCE_RELPATH}"
              --solver-backend highs
              --time-limit     ${TIME_LIMIT}
              --relaxation     lp-lp
              ${ARGN}
    )
  endmacro()

  macro(add_hbs_test TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _hbs_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "")
  endmacro()

  macro(add_hbs_test_pscost TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _hbs_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "_pscost" --branching-rule pseudocost)
  endmacro()

  # Easy instances — solve to optimality within 60 s
  add_hbs_test(hbs_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
  add_hbs_test(hbs_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
  add_hbs_test(hbs_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)

  # Harder instances — 15 s time limit
  add_hbs_test(hbs_bmilplib_110_10_tl "benchmark-mixed-integer/bmilplib_110_10" 15)
  add_hbs_test(hbs_bmilplib_410_8_tl  "benchmark-mixed-integer/bmilplib_410_8"  15)

  # Regression net for the complementarity-aware presolve + B&B completeness
  # fixes: instances that were silently wrong before the guards.
  add_hbs_test(hbs_miblp_20_20_50_0110_15_5 "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 30)
  add_hbs_test(hbs_general20-20-20-20-20-2  "benchmark-interdiction/general20-20-20-20-20-2"  30)
  add_hbs_test(hbs_general20-20-10-20-20-4  "benchmark-interdiction/general20-20-10-20-20-4"  60)

  # Pseudocost branching rule — verifies correct bounds when pseudocost scoring
  # selects complementarity pairs.
  add_hbs_test_pscost(hbs_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
  add_hbs_test_pscost(hbs_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
  add_hbs_test_pscost(hbs_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)
  add_hbs_test_pscost(hbs_bmilplib_110_10_tl "benchmark-mixed-integer/bmilplib_110_10" 15)
  add_hbs_test_pscost(hbs_bmilplib_410_8_tl  "benchmark-mixed-integer/bmilplib_410_8"  15)

  # --preset literature (app/presets.cpp): the reference optimum, the banner
  # rows, and a root heuristics table holding PADM alone.  On this instance
  # the defaults also run DVS (root LP), PADM (alt) and CLNS, so the --forbid
  # is not vacuous.  The preset runs on pristine upstream HiGHS
  # (highs-upstream); a build without it refuses the bare preset, so there
  # the cases pass --lp-backend highs and the banner names the override.
  if(LP_IFACE_UPSTREAM)
    set(_hbs_preset_lit --solver-arg=--preset --solver-arg=literature)
    set(_hbs_preset_lit_banner "^  Preset +literature$")
    set(_hbs_preset_lit_backend "^  LP backend +highs-upstream$")
  else()
    set(_hbs_preset_lit --solver-arg=--preset --solver-arg=literature
                        --solver-arg=--lp-backend --solver-arg=highs)
    set(_hbs_preset_lit_banner "^  Preset +literature [(]overridden: --lp-backend[)]$")
    set(_hbs_preset_lit_backend "^  LP backend +highs$")
    add_test(
      NAME hbs_preset_literature_upstream_refused
      COMMAND $<TARGET_FILE:highs-bilevel-bin>
              -i "${HBS_INSTANCE_ROOT}/synthetic/synth_optimistic"
              --preset literature
    )
    set_tests_properties(hbs_preset_literature_upstream_refused PROPERTIES
      PASS_REGULAR_EXPRESSION "--preset literature runs on the highs-upstream LP backend, which is not compiled into this build")
  endif()
  _hbs_test(hbs_general20-20-10-20-20-4 "benchmark-interdiction/general20-20-10-20-20-4" 60
            "_preset_literature"
            ${_hbs_preset_lit}
            --require "${_hbs_preset_lit_banner}"
            --require "${_hbs_preset_lit_backend}"
            --require "^  Compl[.] cuts +off$"
            --require "^ +[*] PADM +-?[0-9]"
            --forbid  "^ +[*]? +(DVS|CLNS|Greedy|Round|PADM [(])")
  # --lp-backend (stage 5b).  In a CPLEX build (LP_IFACE_CPLEX=ON) these
  # cases run every LP-interface site on CPLEX: node LP, the MIP's and the
  # bilevel layer's auxiliary LPs.  They check the reference optimum, the
  # banner row (the selection reached the run) and that no auxiliary LP
  # failed ([aux-lp] lines); one runs at -j 2.  Other builds must refuse the
  # value before loading the instance.
  if(LP_IFACE_CPLEX)
    macro(add_hbs_test_cplex TEST_NAME INSTANCE_RELPATH TIME_LIMIT SUFFIX)
      _hbs_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT}
                "_lp_backend_cplex${SUFFIX}"
                --solver-arg=--lp-backend --solver-arg=cplex
                --require "^  LP backend +cplex$"
                --forbid "^[[]aux-lp[]]"
                ${ARGN})
    endmacro()
    add_hbs_test_cplex(hbs_T1-6-2            "benchmark-pure-integer/T1-6-2"            60 "")
    add_hbs_test_cplex(hbs_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60 "")
    add_hbs_test_cplex(hbs_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60 "")
    add_hbs_test_cplex(hbs_miblp_20_20_50_0110_15_5 "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 30 "")
    add_hbs_test_cplex(hbs_general20-20-10-20-20-4  "benchmark-interdiction/general20-20-10-20-20-4"  60 "")
    add_hbs_test_cplex(hbs_general20-20-10-20-20-4  "benchmark-interdiction/general20-20-10-20-20-4"  60 "_j2"
                       --threads 2)
  else()
    add_test(
      NAME hbs_lp_backend_cplex_refused
      COMMAND $<TARGET_FILE:highs-bilevel-bin>
              -i "${HBS_INSTANCE_ROOT}/benchmark-pure-integer/T1-6-2"
              --lp-backend cplex
    )
    set_tests_properties(hbs_lp_backend_cplex_refused PROPERTIES
      PASS_REGULAR_EXPRESSION "Invalid --lp-backend 'cplex': expected highs( or highs-upstream)? [(]cplex is not compiled into this build[)]")
  endif()

  # --memory-limit: a (near-)zero cap on the open-node storage estimate stops
  # the solve at the first node with the dedicated status, reporting bounds
  # instead of being killed.  The live available-memory check is not exercised
  # here: it only fires for a process holding >= 1 GB.
  add_test(
    NAME hbs_memory_limit_stop
    COMMAND $<TARGET_FILE:highs-bilevel-bin>
            -i "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_410_8"
            -t 30 --memory-limit 1e-9
  )
  set_tests_properties(hbs_memory_limit_stop PROPERTIES
    PASS_REGULAR_EXPRESSION "Status +Memory limit reached")

  # Every knob a preset sets has a row in solver_options.md, so a renamed or
  # deleted knob fails here instead of silently measuring the defaults.
  add_test(
    NAME hbs_presets_documented
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_presets.py"
            --presets     "${PROJECT_SOURCE_DIR}/app/presets.cpp"
            --options-doc "${PROJECT_SOURCE_DIR}/highs/bilevel/docs/solver_options.md"
  )

  # ---------------------------------------------------------------------------
  # .aux parser: malformed input must be REFUSED, not silently reinterpreted.
  #
  # Both stems are byte-identical to synthetic/synth_deadrow except for one
  # mangled token.  Before 2026-09-09 std::stoll / std::stod stopped at the
  # first unusable character and reported success, so "1abc" parsed to 1 and
  # "1.0xyz" to 1.0 -- and BOTH files below solved to completion, reporting an
  # optimum for a problem the file does not describe.  The coefficient case is
  # the dangerous one: nothing downstream cross-checks it (the counts at least
  # get compared against the actual name counts).
  #
  # PASS_REGULAR_EXPRESSION, so the test asserts the diagnostic itself rather
  # than merely a non-zero exit.
  macro(add_hbs_aux_reject NAME PATTERN)
    add_test(
      NAME hbs_aux_reject_${NAME}
      COMMAND $<TARGET_FILE:highs-bilevel-bin>
              -i "${HBS_INSTANCE_ROOT}/malformed/${NAME}" -t 5
    )
    set_tests_properties(hbs_aux_reject_${NAME} PROPERTIES
      PASS_REGULAR_EXPRESSION "${PATTERN}")
  endmacro()
  add_hbs_aux_reject(aux_bad_count
                     "AUX_FILE_PARSER: Trailing characters after the @NUMVARS")
  add_hbs_aux_reject(aux_bad_coeff
                     "AUX_FILE_PARSER: Trailing characters in objective coefficient")

  # ---------------------------------------------------------------------------
  # Lower-level presolve (highs/bilevel/core/ll_presolve.hpp, spec in
  # highs/bilevel/docs/ll_presolve_spec.md).  Hand-built synthetic instances
  # with exactly known optimistic optima (listed in reference_optima.txt), so
  # a presolve reduction that changes the optimum fails hard.  Each instance
  # runs twice: with the gates at their defaults (LL presolve ON) and with
  # HBS_LL_PRESOLVE=off — both must return the same known optimum.
  #
  #  * synth_dualfix: LL min 3*Y1 + Y2 s.t. -X - Y1 + 2*Y2 <= 0, Y in [0,5]^2,
  #    X in [0,4]; UL min X - 3*Y2.  Duality fixing pins Y2 := 0 (aux d=+1 > 0,
  #    <=-coeff +2 >= 0); every follower optimum is Y = (0,0), so the
  #    optimistic optimum is min X = 0.0.
  #  * synth_deadrow: LL min Y s.t. X - Y <= 0 (RF1), Y <= 100 (RF2), X in
  #    [0,2], Y in [0,3].  RF2's activity ceiling is 3 < 100, so it is a dead
  #    row (lambda_RF2 := 0, pair dropped); the follower response is Y = X and
  #    UL min X + Y = 2X gives optimum 0.0.
  #  * synth_elastic (elastic row whose lambda pins positive):
  #      UL  min -X + Y + 2*S,  X in [0,1] (leader)
  #      LL  min 0*Y + 10*S  s.t.  RF1: -X + 5*Y - S <= 2,  Y in [1,10], S >= 0.
  #    Derivation of the optimum: FBBT over RF1 gives S >= 5*lb(Y) - ub(X) - 2
  #    = 2 > 0, so S's lower bound is never active (release: mu_lb_S := 0).
  #    The stationarity row for S (max convention, dl_S = -10) is
  #    lambda_RF1 + mu_lb_S = 10, so lambda_RF1 pins to 10 > 0: RF1 binds at
  #    every KKT point and flips to '='.  Follower response for any x: minimize
  #    10*S with S >= 5*Y - x - 2 and Y >= 1 forces the unique optimum Y = 1,
  #    S = 3 - x.  UL objective = -x + 1 + 2*(3-x) = 7 - 3x, minimized at
  #    x = 1: optimum 4.0.
  #  * synth_emptyd (C1.e, LL rows with NO follower variable):
  #      UL  min X2 - 2*Y,  X1, X2 in [0,2] (leader), Y in [0,1] (follower)
  #      LL  max Y  s.t.  RE1: X1 <= 1,  RE2: X1 + X2 = 1,  RF3: Y - X1 <= 0.
  #    RE1 and RE2 carry no follower column, so both lambdas are provably
  #    removable -- and the two cover BOTH shapes: RE1 is an inequality (dual
  #    [0, inf), a complementarity pair to drop) and RE2 an equality (dual
  #    FREE, no pair, so only the [0, 0] pin is left to make).  The follower
  #    response is Y = min(1, X1) = X1, and the UL objective is
  #    (1 - X1) - 2*X1 = 1 - 3*X1 over X1 in [0,1]: optimum -2.0 at
  #    X1 = Y = 1, X2 = 0.  The _llpoff arm is what proves the pins change no
  #    optimum.  Side effect this instance also exercises: with the pins the
  #    two empty-D rows' links have a stored lambda box of [0, 0] and are
  #    folded away when the SD template is installed, so it carries only
  #    RF3's link; under _llpoff all 3 links are installed and the root
  #    decides coverage on them.
  # ---------------------------------------------------------------------------
  add_hbs_test(hbs_synth_dualfix "synthetic/synth_dualfix" 30)
  # Pins the MPS objective CONSTANT: identical to synth_dualfix but with an
  # objective-row RHS entry, so its optimum is 7.0 rather than 0.0.  A loader
  # that ignores HighsLp::offset_ returns 0.0 here.
  add_hbs_test(hbs_synth_objconst "synthetic/synth_objconst" 30)
  # synth_uh_response (TestUserHeuristics' follower_response regressions):
  # UL min Y - Z + 2W - 100, X, Z in [0,1]; LL max Y + W s.t. RF1: Y <= X,
  # RF3: Y + X/2 <= 1.5, RF2: W <= Z, RF4: W + Z/2 <= 1.5, Y, W >= 0.  On
  # [0,1] X <= 1.5 - X/2, so the follower answers Y = X, W = Z, and the
  # leader objective is X + Z - 100: optimum X = Z = 0, -100.
  add_hbs_test(hbs_synth_uh_response "synthetic/synth_uh_response" 30)
  add_hbs_test(hbs_synth_deadrow "synthetic/synth_deadrow" 30)
  add_hbs_test(hbs_synth_elastic "synthetic/synth_elastic" 30)
  add_hbs_test(hbs_synth_emptyd "synthetic/synth_emptyd" 30)
  _hbs_test(hbs_synth_dualfix "synthetic/synth_dualfix" 30 "_llpoff")
  _hbs_test(hbs_synth_deadrow "synthetic/synth_deadrow" 30 "_llpoff")
  _hbs_test(hbs_synth_elastic "synthetic/synth_elastic" 30 "_llpoff")
  _hbs_test(hbs_synth_emptyd "synthetic/synth_emptyd" 30 "_llpoff")
  # End-to-end optima for the three LL-presolve corners pinned by the unit
  # binary above (C1.b ub release, C1.c elastic flip, Gl/Hl stand-down).
  # Derivations in reference_optima.txt; each also runs an _llpoff arm so the
  # reduction is proven to change no optimum.
  add_hbs_test(hbs_synth_release "synthetic/synth_release" 30)
  add_hbs_test(hbs_synth_c1c     "synthetic/synth_c1c"     30)
  add_hbs_test(hbs_synth_glstand "synthetic/synth_glstand" 30)
  _hbs_test(hbs_synth_release "synthetic/synth_release" 30 "_llpoff")
  _hbs_test(hbs_synth_c1c     "synthetic/synth_c1c"     30 "_llpoff")
  _hbs_test(hbs_synth_glstand "synthetic/synth_glstand" 30 "_llpoff")
  set_tests_properties(
    hbs_synth_dualfix_llpoff_highs_bnb
    hbs_synth_deadrow_llpoff_highs_bnb
    hbs_synth_elastic_llpoff_highs_bnb
    hbs_synth_emptyd_llpoff_highs_bnb
    hbs_synth_release_llpoff_highs_bnb
    hbs_synth_c1c_llpoff_highs_bnb
    hbs_synth_glstand_llpoff_highs_bnb
    PROPERTIES ENVIRONMENT
      "HBS_LL_PRESOLVE=off;HIGHS_COMPL_FBBT_ROUNDS=0")

  # Optimistic ties (synth_optimistic, derivation in reference_optima.txt):
  # seven independent blocks, five with a follower TIE the optimistic leader
  # must resolve to the "upper" end, each beside a presolve rule that could
  # narrow the follower's optimal set if it were wrong -- C1.d alone, the
  # closed-form lambda bound alone, both on one row (the absorption case),
  # duality fixing next to an f_j = 0 variable (the optimism catch), a dead
  # row, an empty-D row.  Optimistic optimum -16.5, pessimistic -2.5; a rule
  # that keeps an arbitrary follower optimum lands in between.  Mutation
  # check: dropping the f_j = 0 catch from duality_fixing makes the solver
  # report the pessimistic -2.5 as Optimal.  The --require lines prove the
  # rules fired; the other arms run the same instance through the
  # literature preset, with the front-end C1.b/C1.c off (so HPresolve's
  # pair rules alone must keep the optimistic optimum), and everything off.
  _hbs_test(hbs_synth_optimistic "synthetic/synth_optimistic" 30 ""
            --require "Duality fixings +1 "
            --require "Dead rows +1$"
            --require "Empty-D rows +1$"
            --require "Dominated bnds +2 ")
  _hbs_test(hbs_synth_optimistic "synthetic/synth_optimistic" 30 "_preset_literature"
            ${_hbs_preset_lit})
  _hbs_test(hbs_synth_optimistic "synthetic/synth_optimistic" 30 "_llbcoff")
  _hbs_test(hbs_synth_optimistic "synthetic/synth_optimistic" 30 "_alloff"
            --solver-arg=-p --solver-arg=off)
  set_tests_properties(hbs_synth_optimistic_llbcoff_highs_bnb PROPERTIES ENVIRONMENT
    "HBS_LL_DEADROWS=0;HBS_LL_ELASTIC=0")
  set_tests_properties(hbs_synth_optimistic_alloff_highs_bnb PROPERTIES ENVIRONMENT
    "HBS_LL_PRESOLVE=0;HBS_UL_PRESOLVE=0;HBS_LAMBDA_DERIVED=0")

  # HBS_COMPL_DUALFIX (HPresolve dualFixing for columns outside every pair):
  # synth_ulfix's leader columns XP, XQ sit in two leader rows each and in no
  # follower row, so only the lock-based dual fixing can remove them (a
  # single-row column would go through the singleton path instead).  The
  # [compl-dualfix] counter proves it fired; the optimum is from
  # reference_optima.txt.
  _hbs_test(hbs_synth_ulfix "synthetic/synth_ulfix" 30 "_dualfix"
            --require "non-member columns fixed by locks: 2$")
  set_tests_properties(hbs_synth_ulfix_dualfix_highs_bnb PROPERTIES ENVIRONMENT
    "HBS_PRESOLVE_TIMING=1")
  # The exemption's finite-bound guard: XF is decoupled and lock-free UPWARD
  # but has no upper bound, so it must NOT be fixed (fixing it at +inf made
  # neos-2746589-doon_0_100 "Primal infeasible or unbounded").  Only XP is.
  # Mutation check: without the guard this instance reports exactly that.
  _hbs_test(hbs_synth_dualfix_inf "synthetic/synth_dualfix_inf" 30 ""
            --require "non-member columns fixed by locks: 1$")
  set_tests_properties(hbs_synth_dualfix_inf_highs_bnb PROPERTIES ENVIRONMENT
    "HBS_PRESOLVE_TIMING=1")

  # SD link-gate C1/C2 coverage: the one link is covered ONLY by the compl-
  # substituted family C1 (open C_p x box, closed D_p y box, finite lambda
  # corner), so the classic-only gate discards the whole -R block while the
  # default gate keeps it.  The gate is the ROOT one (HighsSdRootAggregate;
  # the build-time gate is deleted).  The default arm exercises it AND the
  # builder's C1 emission; the _classicgate arm (HBS_SD_GATE_MIX=0) exercises
  # the root's "skipped: link N has no overestimator" path.  BOTH must return
  # 2.0 -- i.e. the C1 acceptance changes no optimum.  (Derivation:
  # reference_optima.txt.)
  add_hbs_test(hbs_synth_gatemix "synthetic/synth_gatemix" 30)
  _hbs_test(hbs_synth_gatemix "synthetic/synth_gatemix" 30 "_classicgate")
  set_tests_properties(
    hbs_synth_gatemix_classicgate_highs_bnb
    PROPERTIES ENVIRONMENT "HBS_SD_GATE_MIX=0")

  # Auxiliary solves at -j >= 2 (mip/HighsAuxiliarySolve.h).  Every case
  # above runs at -j 1, where a private Highs with threads=1 matches the
  # scheduler; at -j >= 2 run() refuses it, and the SD probe (so the EF row)
  # and every lambda-cleanup LP ran dead -- no objective changes, only the
  # work, which is why a reference-optimum check never saw it.  At -j 2 this
  # instance must still derive the EF row and run lambda-cleanup without a
  # single errored solve.  The --require patterns keep the check from
  # passing vacuously if either feature stops running here for any reason.
  _hbs_test(hbs_general20-20-20-20-20-2
            "benchmark-interdiction/general20-20-20-20-20-2" 30 "_j2"
            --threads 2
            --require "SD root block +.*EF: aggregated row derived"
            --require "[[]lambda-cleanup[]] calls=[1-9]"
            --forbid  "SD root block +.*plain probe solve failed"
            --forbid  "error=[1-9]")
  set_tests_properties(
    hbs_general20-20-20-20-20-2_j2_highs_bnb
    PROPERTIES ENVIRONMENT "HBS_LAMBDA_CLEANUP_STATS=1;HBS_DETERMINISTIC=0")

  # Unit test pinning the duality-fixing SIGN CONVENTION (the spec's #1 trap:
  # the fork stores the follower objective dl in MAXIMIZE convention).  Plain
  # assert-style binary; see TestLLPresolve.cpp for the case table.
  add_executable(hbs-test-ll-presolve TestLLPresolve.cpp)
  target_link_libraries(hbs-test-ll-presolve PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-ll-presolve PRIVATE cxx_std_17)
  set_target_properties(hbs-test-ll-presolve PROPERTIES UNITY_BUILD OFF)
  add_test(
    NAME hbs_unit_ll_presolve_signs
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_signs"
  )
  # Same binary, second case table: C1.e (LL rows with D_p == 0).  Separate
  # ctest case so a failure names the RULE, not just the file -- and because
  # this arm builds the KKT dual block, which the sign arm has no need for.
  add_test(
    NAME hbs_unit_ll_presolve_emptyd
    COMMAND hbs-test-ll-presolve --emptyd
            "${HBS_INSTANCE_ROOT}/synthetic/synth_emptyd"
  )
  # C1.d dominated bounds: ub side, lb side, the slack / non-singleton /
  # fixed-side controls, apply_dominated commits + dual-column arithmetic.
  add_test(
    NAME hbs_unit_ll_presolve_domb
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_domb"
  )
  # C1.b forced-row '=' flip beside a dead row, incl. their model lambdas.
  add_test(
    NAME hbs_unit_ll_presolve_forced
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_forced"
  )
  # The dual block C3 used to tighten in the front end: no front-end writer
  # commits lambda_R1's ub (the FBBT is HPresolve's now) or clamps the
  # fixed-side mu (fast0507 wrong-infeasible bug class); elastic gated off.
  add_test(
    NAME hbs_unit_ll_presolve_c3
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_c3"
  )
  # ULPresolve: leader-row FBBT + pure-leader dominated-column fixing.
  add_test(
    NAME hbs_unit_ul_presolve
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_ulpre"
  )
  # C1.b ub-side bound RELEASE: FBBT tightens Y1's ub below its declared
  # bound (release + mu_ub pin), Y2's ub stays attainable (control); the
  # HBS_LL_DEADROWS=0 arm is the mutation check.
  add_test(
    NAME hbs_unit_ll_presolve_release
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_release"
  )
  # C1.c elastic-chain flip + its relax-and-reverify loop: RF1 pins positive
  # (mu_lb_S released) and flips to '=', control row RC is untouched; the
  # HBS_LL_ELASTIC=0 arm is the mutation check.  (The verification loop's
  # drop branch is documented non-constructible through the loader; see the
  # run_c1c header in TestLLPresolve.cpp.)
  add_test(
    NAME hbs_unit_ll_presolve_c1c
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_c1c"
  )
  # Gl/Hl (quadratic follower) stand-down: unit-level, because the .aux
  # loader cannot express nonzero Gl/Hl.  Loads a firing instance, injects a
  # Gl (and separately Hl) nonzero, and asserts enabled() is false, no stat
  # fires, the primal box is untouched and the dual-side appliers no-op; the
  # un-mutated run is the mutation contrast.
  add_test(
    NAME hbs_unit_ll_presolve_glstand
    COMMAND hbs-test-ll-presolve "${HBS_INSTANCE_ROOT}/synthetic/synth_glstand"
  )

  # ---------------------------------------------------------------------------
  # Strong-duality (SD) bounding work: HBS_SD_EXACT
  # (HBS_SD_CUT was deleted 2026-09 with the lazy SD separator.  NOTE: these
  # _sdoff arms no longer disable the SURVIVING mechanism -- the -R root
  # aggregation has no off switch, so they now only suppress SD-exact.)
  # (highs/bilevel/core/dual_bound_provider.hpp's DualBoundProvider
  # interface, wired into highs/bilevel/core/kkt_reformulation.hpp's
  # setup_lazy_sd_projected / add_exact_sd_row). Both flags run through the
  # single highs-bilevel binary -- no separate reference solver.
  # ---------------------------------------------------------------------------

  # Unit test: strong duality (primal==dual) + M-validity, on two real
  # gated-network instances VENDORED under instances/ (proven optima in
  # reference_optima.txt) so the regression net is unconditional -- an
  # external-checkout dependency silently skipped them before.
  # (history: docs/sd_capacity_bound.md)
  set(HBS_INTERFIRE_DIR "${HBS_INSTANCE_ROOT}/benchmark-network-interdiction")

  add_executable(hbs-test-sd-bound TestSdBound.cpp)
  target_link_libraries(hbs-test-sd-bound PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-sd-bound PRIVATE cxx_std_17)
  set_target_properties(hbs-test-sd-bound PROPERTIES UNITY_BUILD OFF)

  add_test(
    NAME hbs_unit_sd_bound_tree25
    COMMAND hbs-test-sd-bound "${HBS_INTERFIRE_DIR}/tree-25_1-3-3_001" 100
  )
  add_test(
    NAME hbs_unit_sd_bound_rndgraph25
    COMMAND hbs-test-sd-bound "${HBS_INTERFIRE_DIR}/rndgraph-25_1-3-3_002" 100
  )

  # End-to-end regression for HBS_SD_EXACT, and the only test that would catch
  # the feature silently ceasing to work. --require-optimal is the load-bearing
  # part: baseline reaches the same PRIMAL bound on both instances but cannot
  # close the gap within 30 s (dual 7.97 vs 13, and 7.0 vs 15), so without it a
  # regression to baseline behaviour would still pass the reference-optimum
  # check. With HBS_SD_EXACT=1 both prove optimality in well under a second.
  _hbs_test(hbs_sd_exact_tree25
            "benchmark-network-interdiction/tree-25_1-3-3_001" 30 ""
            --require-optimal)
  _hbs_test(hbs_sd_exact_rndgraph25
            "benchmark-network-interdiction/rndgraph-25_1-3-3_002" 30 ""
            --require-optimal)
  set_tests_properties(
    hbs_sd_exact_tree25_highs_bnb
    hbs_sd_exact_rndgraph25_highs_bnb
    PROPERTIES ENVIRONMENT "HBS_SD_EXACT=1"
  )

  # Brute force (brief Section 6, test 2): small hand-built synthetic
  # instance (n<=15), enumerate every binary leader assignment, and check
  # the real B&C solver (both sd_cut and the exact HBS_SD_EXACT row)
  # reproduces the enumerated optimum. Soundness guard
  # only -- baseline already solves this instance at 0 nodes, so it cannot
  # show the feature helping; see TestSdBruteForce.cpp's SCOPE note and the
  # instance derivation.
  # Cut-validity acceptance test (review backlog par.8's top item): construct
  # verified bilevel-feasible points of the KKT model, run the solver with
  # the per-cut checker (HIGHS_COMPL_CUT_CHECK_SOL) armed on each, assert
  # cuts were generated (vacuity guard via the checker's own tally) and none
  # violated.  miblp_20_20_50_0110_15_5: complementarity cuts fire reliably
  # at the root there under -p off, and the instance is seconds-fast.
  add_executable(hbs-test-cut-validity TestCutValidity.cpp)
  target_link_libraries(hbs-test-cut-validity PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-cut-validity PRIVATE cxx_std_17)
  set_target_properties(hbs-test-cut-validity PROPERTIES UNITY_BUILD OFF)
  add_test(
    NAME hbs_unit_cut_validity
    COMMAND hbs-test-cut-validity
            "${HBS_INSTANCE_ROOT}/benchmark-pure-integer/miblp_20_20_50_0110_15_5"
            "$<TARGET_FILE:highs-bilevel-bin>"
            "${CMAKE_CURRENT_SOURCE_DIR}/reference_optima.txt"
  )
  # Second arm on a row-pair-heavy mixed-integer instance, so the row-pair
  # cut lanes get their own vacuity-guarded run (miblp above is the
  # column-pair-dominated shape).
  add_test(
    NAME hbs_unit_cut_validity_rowpair
    COMMAND hbs-test-cut-validity
            "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
            "$<TARGET_FILE:highs-bilevel-bin>"
            "${CMAKE_CURRENT_SOURCE_DIR}/reference_optima.txt"
  )

  add_executable(hbs-test-sd-bruteforce TestSdBruteForce.cpp)
  target_link_libraries(hbs-test-sd-bruteforce PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-sd-bruteforce PRIVATE cxx_std_17)
  set_target_properties(hbs-test-sd-bruteforce PROPERTIES UNITY_BUILD OFF)
  add_test(
    NAME hbs_unit_sd_bruteforce
    COMMAND hbs-test-sd-bruteforce
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdbrute"
            "$<TARGET_FILE:highs-bilevel-bin>"
  )
  # Same instance with the leader declared CONTINUOUS in the MPS: the
  # certificate gating HBS_SD_EXACT is purely structural (declared types in
  # data_ are meaningless under -r lp-lp), so it must fire here too -- this
  # guards against reintroducing a declared-type check.
  add_test(
    NAME hbs_unit_sd_bruteforce_cont
    COMMAND hbs-test-sd-bruteforce
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdbrute_cont"
            "$<TARGET_FILE:highs-bilevel-bin>"
  )
  # Continuous leader + a SECOND, nested integer budget row (sum y <= 2
  # beside sum y <= 1): laminar unit rows with integral rhs keep the
  # leader polytope integral, so the certificate must STILL fire -- this
  # pins the laminar generalization against regressing to a blunt
  # "exactly one UL row" refusal.
  add_test(
    NAME hbs_unit_sd_bruteforce_twobud
    COMMAND hbs-test-sd-bruteforce
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdbrute_twobud"
            "$<TARGET_FILE:highs-bilevel-bin>"
  )

  # Negative twins (TestSdCertRefusal.cpp): three near-miss variants of
  # synth_sdbrute_cont, each violating one leg of the box+integral-
  # cardinality claim, must make leader_binarization_certified() REFUSE and
  # the solver reproduce the true (fractional-leader) LP-LP optimum. Each
  # variant produced a wrong proven-"Optimal" or a false "Infeasible" when
  # the certificate lacked its guard.
  add_executable(hbs-test-sd-cert-refusal TestSdCertRefusal.cpp)
  target_compile_features(hbs-test-sd-cert-refusal PRIVATE cxx_std_17)
  set_target_properties(hbs-test-sd-cert-refusal PROPERTIES UNITY_BUILD OFF)
  add_test(
    NAME hbs_unit_sd_cert_refusal_ulrow
    COMMAND hbs-test-sd-cert-refusal
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdcert_ulrow"
            "$<TARGET_FILE:highs-bilevel-bin>" "2.5"
  )
  add_test(
    NAME hbs_unit_sd_cert_refusal_fracphi
    COMMAND hbs-test-sd-cert-refusal
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdcert_fracphi"
            "$<TARGET_FILE:highs-bilevel-bin>" "2.5"
  )
  add_test(
    NAME hbs_unit_sd_cert_refusal_lbbox
    COMMAND hbs-test-sd-cert-refusal
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdcert_lbbox"
            "$<TARGET_FILE:highs-bilevel-bin>" "2.0"
  )
  # mixrow / nonlam pin the two f18d506ec refusal legs no other test
  # exercises: a UL row mixing a pure-leader column with a linking var
  # (only-linking-vars leg), and overlapping non-nested supports
  # {Y1,Y2} / {Y2,Y3} with integer rhs (laminarity leg -- an interval
  # structure that happens to be TU, so refusal is conservative and both
  # arms agree on the same optimum of 1).
  add_test(
    NAME hbs_unit_sd_cert_refusal_mixrow
    COMMAND hbs-test-sd-cert-refusal
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdcert_mixrow"
            "$<TARGET_FILE:highs-bilevel-bin>" "1.0"
  )
  add_test(
    NAME hbs_unit_sd_cert_refusal_nonlam
    COMMAND hbs-test-sd-cert-refusal
            "${HBS_INSTANCE_ROOT}/synthetic/synth_sdcert_nonlam"
            "$<TARGET_FILE:highs-bilevel-bin>" "1.0"
  )

  # ---------------------------------------------------------------------------
  # Root SD aggregation: the PERMANENT-row delivery contract
  # (TestSdRootAggDelivery.cpp).  synth_nolink's lower level has no row
  # mentioning a leader variable, so setup_sd_aggregate_root_template
  # installs a template with a full base form and ZERO links -- the
  # degenerate-linear delivery branch of HighsSdRootAggregate, which no
  # curated instance reaches.  That branch used to set its one-shot latch and
  # log a successful append without checking addRow's return, while being fed
  # an UNMAPPED (original-KKT-space) template, because remapSdTemplate was
  # gated on the template having links.  The test asserts the claim matches
  # the model: rows(append on) == rows(append off) + rows claimed.
  add_executable(hbs-test-sd-rootagg-delivery TestSdRootAggDelivery.cpp)
  target_compile_features(hbs-test-sd-rootagg-delivery PRIVATE cxx_std_17)
  set_target_properties(hbs-test-sd-rootagg-delivery PROPERTIES UNITY_BUILD OFF)
  add_test(
    NAME hbs_unit_sd_rootagg_delivery
    COMMAND hbs-test-sd-rootagg-delivery
            "${HBS_INSTANCE_ROOT}/synthetic/synth_nolink"
            "$<TARGET_FILE:highs-bilevel-bin>" "-1.0"
  )
  add_executable(hbs-test-sd-rootagg-warning TestSdRootAggWarning.cpp)
  target_compile_features(hbs-test-sd-rootagg-warning PRIVATE cxx_std_17)
  target_link_libraries(hbs-test-sd-rootagg-warning PRIVATE ${PROJECT_NAMESPACE}::highs)
  set_target_properties(hbs-test-sd-rootagg-warning PROPERTIES UNITY_BUILD OFF)
  add_test(NAME hbs_unit_sd_rootagg_warning COMMAND hbs-test-sd-rootagg-warning)
  add_executable(hbs-test-sd-rootagg-scaling TestSdRootAggScaling.cpp)
  target_link_libraries(hbs-test-sd-rootagg-scaling PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-sd-rootagg-scaling PRIVATE cxx_std_17)
  add_test(NAME hbs_unit_sd_rootagg_scaling COMMAND hbs-test-sd-rootagg-scaling)
  # End-to-end twin: the same instance through the ordinary reference-optimum
  # driver.  Catches a wrong optimum / false Infeasible from a row delivered
  # onto the wrong columns, which is the in-range variant of the same defect.
  add_hbs_test(hbs_synth_nolink "synthetic/synth_nolink" 30)

  # ---------------------------------------------------------------------------
  # Regression: SD-bounding flags pinned OFF => the pre-SD behavior stays
  # reproducible across the existing vendored instance subset (no new
  # instances needed). NOT the defaults (HBS_SD_EXACT defaults ON): this
  # guards the =0 escape hatch, so a change to the flag-off path cannot
  # slip through while attention is on the flag-on path.
  # ---------------------------------------------------------------------------
  macro(add_hbs_test_sdoff TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _hbs_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "_sdoff")
  endmacro()
  add_hbs_test_sdoff(hbs_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
  add_hbs_test_sdoff(hbs_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
  add_hbs_test_sdoff(hbs_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)
  set_tests_properties(
    hbs_T1-6-2_sdoff_highs_bnb
    hbs_hp1.dat-100_sdoff_highs_bnb
    hbs_interdiction55-10_sdoff_highs_bnb
    PROPERTIES ENVIRONMENT "HBS_SD_EXACT=0"
  )


  # ---------------------------------------------------------------------------
  # Root primal stack (HBS_ROOT_PRIMAL: dual-vertex search, complementarity
  # RINS, root lambda overlay; docs/heuristics.md).
  #  * _rootprimal: the reference optimum with the whole stack on.
  #  * rootprimal_alive: the DVS lane and CLNS actually run (cost lines,
  #    HBS_ROOT_PRIMAL_LOG=1), the optimum is held on the first B&B row, and
  #    two runs give the same deterministic fingerprint (the stack is
  #    budgeted by deterministic effort).  general20-20-10-20-20-4: the lane
  #    finds the optimum at the root, CLNS searches an exhausted
  #    neighbourhood after it; 0.2 s.
  #  * rootprimal_off: with every part DISABLED nothing of the stack runs
  #    (the log knob is on, so any part that ran would print its line).
  #    The stack is default ON, so this arm names each knob explicitly --
  #    there is no umbrella switch to leave unset.
  # ---------------------------------------------------------------------------
  add_hbs_test(hbs_general20-20-10-20-20-4_rootprimal
               "benchmark-interdiction/general20-20-10-20-20-4" 60)
  add_test(
    NAME hbs_rootprimal_alive
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_primal.py"
            --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
            --instance "${HBS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
            --expect-tag "[dvs-rootlp]" --expect-tag "[clns]"
            --root-opt -201.5135135 --repeat 2
  )
  set_tests_properties(hbs_rootprimal_alive
    PROPERTIES ENVIRONMENT "HBS_ROOT_PRIMAL_LOG=1")
  add_test(
    NAME hbs_rootprimal_off
    COMMAND $<TARGET_FILE:highs-bilevel-bin>
            -i "${HBS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4"
            -r lp-lp -j 1 -t 30
  )
  set_tests_properties(hbs_rootprimal_off PROPERTIES
    ENVIRONMENT "HBS_ROOT_PRIMAL_LOG=1;HBS_DVS=0;HBS_DVS_ROOTLP=0;HBS_DVS_NOPOINT=0;HBS_CLNS=0;HBS_ROOT_OVERLAY=0"
    FAIL_REGULAR_EXPRESSION "\\[(dvs|clns|root-overlay|root-stack)"
    PASS_REGULAR_EXPRESSION "Status +Optimal")
  #  * dvs_nopoint_repro: mine-90-10_50_50 is bilevel infeasible (exit 2), so
  #    no point exists and the no-point DVS fallback runs its feasibility
  #    phase to its cap (result=time-nofeas), stopping its last elastic LP on
  #    work.  Four runs must give the same fingerprint (lp_iters, ticks,
  #    effort): the cap used to be sized from -t minus the WALL preparation
  #    time, which moved that last LP's stop with machine load (#27).
  #    HBS_DVS_TIME=0.02 makes the root LP (~0.1 effort s) "too expensive"
  #    for the root-LP DVS lane (> 4 x its cap), so the lane is skipped and
  #    the EARLY no-point fallback runs on every platform.  Without it the
  #    fallback ran only where the lane ended on gap-lp-fail (macOS arm64);
  #    on Linux x86-64 the lane ends time-nofeas, the root then proves
  #    infeasibility and no fallback runs at all.  The expect-tag makes a
  #    missing fallback a FAILURE, never a skip.  -t 12 (cap 1.2 effort s,
  #    ~2 s a run) is a limit where the old cap stopped the last LP mid-solve
  #    on both platforms (ccbc00dc6e, repeated runs: lp_iters 11,942-11,972
  #    on macOS arm64, 11,310-11,312 on Linux x86-64); at other limits it
  #    can end between LPs and reproduce by luck.
  add_test(
    NAME hbs_dvs_nopoint_repro
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_root_primal.py"
            --kkt-solver "$<TARGET_FILE:highs-bilevel-bin>"
            --instance "${HBS_INSTANCE_ROOT}/benchmark-pure-integer/mine-90-10_50_50"
            --time-limit 12 --expect-exit 2 --expect-tag "[dvs-nopoint]"
            --repeat 4
  )
  set_tests_properties(hbs_dvs_nopoint_repro
    PROPERTIES ENVIRONMENT "HBS_ROOT_PRIMAL_LOG=1;HBS_DVS_TIME=0.02")
  # Node PADM stops on its WORK budget under HBS_DETERMINISTIC
  # (check_node_padm_budget.py; docs/determinism.md, "Node-PADM work
  # budget").  neos-1337307_0_100's node-PADM 1st block refactorizes every
  # few iterations, so update ticks alone miss most of its work.
  #  * work_budget: with HBS_TICKS_PER_SEC=1e6 the clamp binds inside the
  #    first block solve, at 1x the budget with an incumbent and at the 5x
  #    safety clamp without one (both overshot 17-40x before).
  #  * load: at the default rate, two runs, one with every core busy, give
  #    the same node-PADM runs, work and tree, and no run ends on its wall
  #    cap (before, on macOS arm64: the per-call wall cap ended the
  #    INVERT-heavy run, and its work and the run count moved with load).
  #    Linux x86-64 does not reach that solve in these 100 nodes, so there
  #    it is a plain reproducibility check.
  add_test(NAME hbs_node_padm_work_budget
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
      budget "$<TARGET_FILE:highs-bilevel-bin>" "${HBS_INSTANCE_ROOT}")
  add_test(NAME hbs_node_padm_load_independent
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_padm_budget.py"
      load "$<TARGET_FILE:highs-bilevel-bin>" "${HBS_INSTANCE_ROOT}")

  # ---------------------------------------------------------------------------
  # User-defined bilevel heuristics (highs/bilevel/core/bilevel_heuristic.h,
  # HiGHSBilevelSolver::add_heuristic; design record
  # highs/bilevel/docs/user_heuristics_plan.md).  TestUserHeuristics.cpp runs
  # each case's solve in a child process and asserts on what its heuristics
  # observed AND on the log (table row order, injection star, Src letter).
  # ---------------------------------------------------------------------------
  add_executable(hbs-test-user-heur TestUserHeuristics.cpp)
  target_compile_features(hbs-test-user-heur PRIVATE cxx_std_17)
  set_target_properties(hbs-test-user-heur PROPERTIES UNITY_BUILD OFF)
  # The test starts std::threads itself; see unit_tests in ../CMakeLists.txt.
  find_package(Threads REQUIRED)
  target_link_libraries(hbs-test-user-heur PRIVATE ${PROJECT_NAMESPACE}::highs
    Threads::Threads)
  set(HBS_UH_GEN "${HBS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4")
  set(HBS_UH_HP1 "${HBS_INSTANCE_ROOT}/benchmark-interdiction/hp1.dat-100")
  # the completion is bilevel feasible at the root LP leader here, and the
  # root incumbent survives to the first tree-table row (its Src letter)
  set(HBS_UH_MIBLP "${HBS_INSTANCE_ROOT}/benchmark-pure-integer/miblp_20_20_50_0110_15_5")
  macro(add_hbs_user_heur CASE INSTANCE)
    add_test(NAME hbs_user_heur_${CASE}
             COMMAND hbs-test-user-heur ${CASE} "${INSTANCE}"
                     "$<TARGET_FILE:highs-bilevel-bin>")
  endmacro()
  add_hbs_user_heur(order   "${HBS_UH_GEN}")   # registrations, kFirst vs kLast
  add_hbs_user_heur(node    "${HBS_UH_GEN}")   # kNode dispatch, freq, depth
  add_hbs_user_heur(sepa    "${HBS_UH_GEN}")   # kRootSepaRound + its pool
  add_hbs_user_heur(rootdone "${HBS_UH_GEN}")  # kRootDone second pass
  add_hbs_user_heur(nodeaccept "${HBS_UH_MIBLP}") # node kAccepted + re-arm
  add_hbs_user_heur(bogus   "${HBS_UH_GEN}")   # rejected point moves nothing
  add_hbs_user_heur(det     "${HBS_UH_MIBLP}") # tick-budgeted services: load-independent
  add_hbs_user_heur(flooddet "${HBS_UH_HP1}")  # det mode: per-call certification limit
  add_hbs_user_heur(primal  "${HBS_INSTANCE_ROOT}/benchmark-network-interdiction/tree-25_1-3-3_001") # dual completion w/o pairs (SD-exact)
  add_hbs_user_heur(primaldeadline "${HBS_INSTANCE_ROOT}/benchmark-network-interdiction/tree-25_1-3-3_001") # completion refused past -t
  add_hbs_user_heur(respopt "${HBS_UH_GEN}")  # kOk responses = follower optimum (independent LP)
  add_test(NAME hbs_user_heur_respopt_hp1
           COMMAND hbs-test-user-heur respopt "${HBS_UH_HP1}"
                   "$<TARGET_FILE:highs-bilevel-bin>")
  add_hbs_user_heur(response "${HBS_INSTANCE_ROOT}/synthetic/synth_uh_response") # constant + seed
  add_test(NAME hbs_user_heur_response_corner
           COMMAND hbs-test-user-heur response
                   "${HBS_INSTANCE_ROOT}/synthetic/synth_uh_response"
                   "$<TARGET_FILE:highs-bilevel-bin>")
  set_tests_properties(hbs_user_heur_response_corner PROPERTIES
    ENVIRONMENT "HBS_GREEDY_COMPLETION_CORNER=1")
  add_hbs_user_heur(nodebudget "${HBS_UH_MIBLP}") # node certifications charged
  add_hbs_user_heur(flood   "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_410_8") # bounded certification
  add_hbs_user_heur(nodepub "${HBS_UH_GEN}")   # user-owned node cadence
  add_hbs_user_heur(nodeindep "${HBS_UH_GEN}") # own budget past the kill switch
  set_tests_properties(hbs_user_heur_nodeindep PROPERTIES
    ENVIRONMENT "HBS_NODE_HEUR_DRY_MAX=1")
  add_hbs_user_heur(cap     "${HBS_UH_GEN}")   # per-call cap, should_stop
  add_hbs_user_heur(throw   "${HBS_UH_GEN}")   # isolation + disable
  add_hbs_user_heur(accept  "${HBS_UH_MIBLP}") # injected point, Src letter
  add_hbs_user_heur(reject  "${HBS_UH_GEN}")   # not follower-optimal -> refused
  add_hbs_user_heur(invalid "${HBS_UH_GEN}")   # sizes / NaN -> kInvalid
  # The det case and hbs_node_padm_load_independent load every core with
  # busy threads; the cases that assert wall-clock budgets must not run
  # beside them.
  set_tests_properties(hbs_user_heur_det hbs_user_heur_cap hbs_user_heur_flood
    hbs_user_heur_flooddet hbs_user_heur_nodepub hbs_user_heur_sepa
    hbs_user_heur_throw hbs_node_padm_load_independent
    PROPERTIES RESOURCE_LOCK hbs_user_heur_cpu)
  # Default portfolio unchanged: no-op registrations leave the built-in log
  # (everything but timings and the user rows) identical to highs-bilevel's.
  add_test(NAME hbs_user_heur_portfolio_general20
           COMMAND hbs-test-user-heur portfolio "${HBS_UH_GEN}"
                   "$<TARGET_FILE:highs-bilevel-bin>")
  add_test(NAME hbs_user_heur_portfolio_hp1
           COMMAND hbs-test-user-heur portfolio "${HBS_UH_HP1}"
                   "$<TARGET_FILE:highs-bilevel-bin>")
  # Options::builtin_root_heuristics(false) (--no-builtin-root-heur): the
  # reference optima still, with no built-in root engine in the table.
  macro(add_hbs_test_nobuiltin TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
    _hbs_test("${TEST_NAME}" "${INSTANCE_RELPATH}" ${TIME_LIMIT} "_nobuiltin"
              --solver-arg=--no-builtin-root-heur
              --require "^  Root heuristics +built-in off"
              --forbid  "^  [ *] (Completion|Polish|PADM|DVS|CLNS)(?! [(]nodes[)])")
  endmacro()
  add_hbs_test_nobuiltin(hbs_user_heur_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
  add_hbs_test_nobuiltin(hbs_user_heur_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"       60)
  add_hbs_test_nobuiltin(hbs_user_heur_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)
  # here also: node PADM is NOT a root heuristic and must still run (it
  # builds its instance lazily); warm-up 0 so it fires on this short solve
  _hbs_test(hbs_user_heur_general20-20-10-20-20-4
            "benchmark-interdiction/general20-20-10-20-20-4" 60 "_nobuiltin"
            --solver-arg=--no-builtin-root-heur
            --require "^  Root heuristics +built-in off"
            --require "^ +PADM [(]nodes[)] +[1-9]"
            --forbid  "^  [ *] (Completion|Polish|PADM|DVS|CLNS)(?! [(]nodes[)])")
  set_tests_properties(hbs_user_heur_general20-20-10-20-20-4_nobuiltin_highs_bnb
    PROPERTIES ENVIRONMENT "HBS_NODE_HEUR_START=0")
  add_hbs_test_nobuiltin(hbs_user_heur_bmilplib_110_10   "benchmark-mixed-integer/bmilplib_110_10"  30)
  add_hbs_test_nobuiltin(hbs_user_heur_miblp_20_20_50_0110_15_5
                         "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 60)
  # The standalone example (examples/bilevel_user_heuristic.cpp), when built.
  if(TARGET bilevel_user_heuristic)
    add_test(NAME hbs_user_heur_example
             COMMAND bilevel_user_heuristic "${HBS_UH_HP1}" 60)
    set_tests_properties(hbs_user_heur_example PROPERTIES
      PASS_REGULAR_EXPRESSION "leader-bound-walk: [1-9][0-9]* call")
    add_test(NAME hbs_user_heur_example_nobuiltin
             COMMAND bilevel_user_heuristic "${HBS_UH_GEN}" 60 --no-builtin)
    set_tests_properties(hbs_user_heur_example_nobuiltin PROPERTIES
      PASS_REGULAR_EXPRESSION "status Optimal, objective -201[.]51")
  endif()

  # ComplementarityBranchingPolicy (mip/HighsComplementarityBranching.h):
  # registry + option resolution, the built-in rules on controlled candidate
  # lists (tie-breaking, tiny products, pseudocost fallback, lambda-cleanup
  # re-rank, leverage promotion), and end-to-end solves of small pair models
  # with policies registered BY NAME through the public API -- an example
  # rule, a recording rule asserting the engine's candidate contract (row
  # pairs, upper-side pairs, the pin flip), and abstaining / out-of-range
  # rules the engine's safety net must absorb.  Catch2, like check/'s suite.
  add_executable(hbs-test-node-lp-trace TestNodeLpTrace.cpp)
  target_link_libraries(hbs-test-node-lp-trace PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_include_directories(hbs-test-node-lp-trace PRIVATE "${PROJECT_SOURCE_DIR}/extern/catch")
  target_compile_features(hbs-test-node-lp-trace PRIVATE cxx_std_17)
  set_target_properties(hbs-test-node-lp-trace PROPERTIES UNITY_BUILD OFF)
  add_test(NAME hbs_unit_node_lp_trace COMMAND hbs-test-node-lp-trace)
  add_test(NAME hbs_node_lp_trace_integration
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_lp_trace.py"
      "$<TARGET_FILE:highs-bilevel-bin>" "$<TARGET_FILE:highs-node-lp-replay>"
      "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10")
  set_tests_properties(hbs_node_lp_trace_integration PROPERTIES TIMEOUT 240)
  add_executable(hbs-test-lambda-sparse TestLambdaCleanupSparse.cpp)
  target_link_libraries(hbs-test-lambda-sparse PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-lambda-sparse PRIVATE cxx_std_17)
  set_target_properties(hbs-test-lambda-sparse PROPERTIES UNITY_BUILD OFF)
  add_test(NAME hbs_unit_lambda_sparse COMMAND hbs-test-lambda-sparse)
  set_tests_properties(hbs_unit_lambda_sparse PROPERTIES TIMEOUT 120
    ENVIRONMENT "HBS_LAMBDA_CLEANUP_FASTLANE=true;HBS_LAMBDA_CLEANUP_STATS=1")
  add_test(NAME hbs_lambda_sparse_identity
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_sparse.py"
      "$<TARGET_FILE:highs-bilevel-bin>"
      "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10")
  add_test(NAME hbs_lambda_sparse_parallel
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_sparse.py"
      "$<TARGET_FILE:highs-bilevel-bin>"
      "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10" --parallel)
  set_tests_properties(hbs_lambda_sparse_identity hbs_lambda_sparse_parallel
    PROPERTIES TIMEOUT 240)
  # Backend coverage: the trace is a tuned-`highs` feature and must refuse
  # elsewhere; the sparse cleanup route is neutral and must keep each
  # backend's own ON/OFF identity.
  foreach(_backend IN LISTS _budget_backends)
    if(NOT _backend STREQUAL "highs")
      add_test(NAME "hbs_node_lp_trace_refusal_${_backend}"
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_node_lp_trace.py"
          "$<TARGET_FILE:highs-bilevel-bin>" "$<TARGET_FILE:highs-node-lp-replay>"
          "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10" "${_backend}")
      add_test(NAME "hbs_lambda_sparse_identity_${_backend}"
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_sparse.py"
          "$<TARGET_FILE:highs-bilevel-bin>"
          "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
          --backend "${_backend}")
      set_tests_properties("hbs_node_lp_trace_refusal_${_backend}"
        "hbs_lambda_sparse_identity_${_backend}" PROPERTIES TIMEOUT 240)
    endif()
  endforeach()
  # Warm re-solve persistence reuses: they fire, the persistence check passes
  # (and fails under corruption) with a stable replay digest, and a full
  # solve keeps the optimum.
  add_test(NAME hbs_ekk_persist_integration
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_ekk_persist.py"
      "$<TARGET_FILE:highs-bilevel-bin>" "$<TARGET_FILE:highs-node-lp-replay>"
      "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
      "${HBS_INSTANCE_ROOT}/benchmark-interdiction/general20-20-10-20-20-4")
  set_tests_properties(hbs_ekk_persist_integration PROPERTIES TIMEOUT 600)
  # A captured solve replays with zero mismatches and the row-wise position
  # update counts or positions; the [highs_lp_solver] unit cases (run by
  # unit_tests_all) compare positioned updates with a scanning oracle.
  add_test(NAME hbs_ekk_ar_position_integration
    COMMAND ${Python3_EXECUTABLE} "${CMAKE_CURRENT_SOURCE_DIR}/check_ar_position.py"
      "$<TARGET_FILE:highs-bilevel-bin>" "$<TARGET_FILE:highs-node-lp-replay>"
      "${HBS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10")
  set_tests_properties(hbs_ekk_ar_position_integration PROPERTIES TIMEOUT 600)

  # The probe-propagation speedups (row range pre-test, fused capacity
  # threshold, lambda-probe dual-first scan) keep full solves bit-identical,
  # in lp-lp, mip-lp and a plain MIP, and their shadows find no mismatch.
  if(TARGET highs-bin)
    add_test(NAME hbs_lambda_probe_propagation_identity
      COMMAND ${Python3_EXECUTABLE}
        "${CMAKE_CURRENT_SOURCE_DIR}/check_lambda_probe_propagation.py"
        "$<TARGET_FILE:highs-bilevel-bin>" "$<TARGET_FILE:highs-bin>"
        "${HBS_INSTANCE_ROOT}" "${PROJECT_SOURCE_DIR}/check/instances/bell5.mps")
    set_tests_properties(hbs_lambda_probe_propagation_identity PROPERTIES
      TIMEOUT 900)
  endif()


  add_executable(hbs-test-compl-branching TestComplementarityBranching.cpp)
  target_link_libraries(hbs-test-compl-branching PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_include_directories(hbs-test-compl-branching PRIVATE
    "${PROJECT_SOURCE_DIR}/extern/catch")
  target_compile_features(hbs-test-compl-branching PRIVATE cxx_std_17)
  set_target_properties(hbs-test-compl-branching PROPERTIES UNITY_BUILD OFF)
  add_test(NAME hbs_unit_compl_branching COMMAND hbs-test-compl-branching)
  # Engine-side leverage promotion: needs the per-process latched
  # HBS_BRANCH_LEVERAGE_FRAC gate at 0, hence its own process.  A dropped
  # promoted-pair guard shows up as an endless no-op dive, hence the timeout.
  add_test(NAME hbs_unit_compl_branching_promotion
    COMMAND hbs-test-compl-branching "[.compl_branching_promotion]")
  set_tests_properties(hbs_unit_compl_branching_promotion PROPERTIES
    ENVIRONMENT "HBS_BRANCH_LEVERAGE_FRAC=0" TIMEOUT 120)

  # Original-space check consistency (issue #38): solutionFeasible and
  # verifyComplementarityInOriginalSpace judge a trento1-type row (b = 1e10,
  # activity 0, 1 and 2 ulps from b) on the same activities, and the row-bound
  # and row-/column-pair tests round alike (TestComplCheckConsistency.cpp).
  add_executable(hbs-test-compl-check-consistency TestComplCheckConsistency.cpp)
  target_link_libraries(hbs-test-compl-check-consistency PRIVATE ${PROJECT_NAMESPACE}::highs)
  target_compile_features(hbs-test-compl-check-consistency PRIVATE cxx_std_17)
  set_target_properties(hbs-test-compl-check-consistency PROPERTIES UNITY_BUILD OFF)
  add_test(NAME hbs_unit_compl_check_consistency
           COMMAND hbs-test-compl-check-consistency)

endif()
