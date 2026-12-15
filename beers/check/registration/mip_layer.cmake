# ---------------------------------------------------------------------------
# MIP layer
#
# Fixes and limits of the vendored MIP and presolve layer, checked on their
# own models.
#
# Included by beers/check/CMakeLists.txt; the helpers are in helpers.cmake.
# ---------------------------------------------------------------------------

# Built-in simplex and HFactor fixes (upstream HiGHS #3353, #3352 + #3354)
# under bilevel_simplex_solver=highs: dual phase 1 does not use phase 2's
# free-variable list, and a column's minimum pivot respects the absolute
# pivot tolerance.
beers_test_executable(beers-test-builtin-simplex-fixes
  TestBuiltinSimplexFixes.cpp
  DEFINITIONS
    BEERS_ISSUE2300_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-2300.mps")
beers_test(NAME beers_unit_builtin_simplex_fixes COMMAND beers-test-builtin-simplex-fixes)
# Presolve robustness fixes (upstream HiGHS #3261, #3270, #3367,
# #3385, #3392, #3472, #3566, #3580): upstream's regression models
# must presolve fully, reach the right status and not read stale data.
beers_test_executable(beers-test-presolve-robustness
  TestPresolveRobustness.cpp
  DEFINITIONS
    BEERS_ISSUE3359_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/3359.mps"
    BEERS_DOMINATED_COLS_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/dominated-cols-container-overflow.mps")
beers_test(NAME beers_unit_presolve_robustness COMMAND beers-test-presolve-robustness)
# The lambda-probe gates' work unit (HighsDomain::getScanWork)
beers_test_executable(beers-test-scan-work TestScanWork.cpp)
beers_test(NAME beers_unit_scan_work COMMAND beers-test-scan-work)
# Search, MIP start and option fixes (upstream HiGHS #3135, #3523, #3492,
# #3456, #3375, #3428): a feasible start of a model presolve calls
# infeasible, the start's objective in the presolved model, user
# solutions compared in the presolved space, analytic-centre fixings from
# a centred point only, moved options and the transpose of a matrix with
# spare capacity.
beers_test_executable(beers-test-search-start-ipx TestSearchStartIpx.cpp
  DEFINITIONS
    BEERS_ISSUE3451_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3451.mps")
beers_test(NAME beers_unit_search_start_ipx COMMAND beers-test-search-start-ipx)
# Tiny coefficients on big domains (upstream HiGHS #3507 with #3223): the
# LP aggregator drops a term only when it is negligible over the column's
# global domain; issue-3478.lp had a wrong optimum from invalid cuts.
beers_test_executable(beers-test-tiny-coefficients TestTinyCoefficients.cpp
  DEFINITIONS
    BEERS_ISSUE3478_LP="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3478.lp")
beers_test(NAME beers_unit_tiny_coefficients COMMAND beers-test-tiny-coefficients)
# Presolve and postsolve fixes for wrong results (upstream HiGHS #3234,
# #3260, #3268, #3276, #3285, #3290, #3332, #3411, #3468, #3248, #3313):
# upstream's regression models must reach the right status, objective and
# postsolved duals.
beers_test_executable(beers-test-presolve-wrong-results
  TestPresolveWrongResults.cpp
  DEFINITIONS
    BEERS_ISSUE2900_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-2900.mps"
    BEERS_ISSUE3461_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3461.mps")
beers_test(NAME beers_unit_presolve_wrong_results COMMAND beers-test-presolve-wrong-results)
# Conflict propagation through the watched literals (upstream HiGHS
# #3571): a stored conflict propagates when a later bound change activates
# a watched literal, not only at the moment it is added, and the second
# watch of a conflict added with one open literal is an active literal.
beers_test_executable(beers-test-conflict-watch TestConflictWatch.cpp)
beers_test(NAME beers_unit_conflict_watch COMMAND beers-test-conflict-watch)
# Validity of learned conflicts (upstream HiGHS #3443, #3275, #3439): the
# conflict frontier keeps the stronger of two relaxed bounds, objective
# explanations with infinite contributions are refused, and an empty last
# conflict synchronises between pools.
beers_test_executable(beers-test-conflict-validity TestConflictValidity.cpp
  DEFINITIONS
    BEERS_ISSUE3433_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3433.mps")
beers_test(NAME beers_unit_conflict_validity COMMAND beers-test-conflict-validity)
# The objective clique partition: a greedy partition by objective weight
# that walks an index of each pivot's cliques when that is cheaper than
# querying the remaining variables (issue #86) and keeps the remaining
# variables in sorted order instead of re-sorting them.  On random clique
# tables: equal to the same greedy rule written with queries only, a valid
# partition, equal to a kept copy of the routine before #86 where weights
# are distinct and close to its partition count where they tie.  Also
# checks the time-limit stop of #85 directly: a limit that has run out
# before or during the partition gives the trivial partition, no limit
# the full one.
beers_test_executable(beers-test-clique-partition TestCliquePartition.cpp)
# The stop checks compare wall-clock times: a 0.01 s limit, and a control
# that must take more than five times that.
beers_test(NAME beers_unit_clique_partition COMMAND beers-test-clique-partition
  TIMING)
# Validity of cuts and domain reductions (upstream HiGHS #3177, #3179,
# #3220, #3320, #3540, #3241 with #3474 and #3481): redundant variable
# bounds and per-path bound substitutions in the cut transformation, the
# last member of an equality clique, rounded integer bounds, duplicate
# size-two cliques and lurking bounds on huge integer bounds.
beers_test_executable(beers-test-cut-domain-validity TestCutDomainValidity.cpp
  DEFINITIONS
    BEERS_ISSUE3170_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3170.mps"
    BEERS_ISSUE3171_MPS="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/issue-3171.mps")
beers_test(NAME beers_unit_cut_domain_validity COMMAND beers-test-cut-domain-validity)
# Upstream's large-int-bounds model (minimum 9, integer bounds up to
# 4.41e18) with both simplex solvers and four seeds.  Recomputed row and
# cut activities rounded each coefficient-times-bound product to double;
# the error survived bound tightening and propagation pruned the optimum
# (Optimal 1499 or 2903 before the fix).
beers_test_executable(beers-test-large-int-bounds TestLargeIntBounds.cpp
  DEFINITIONS
    BEERS_LARGE_INT_BOUNDS_LP="${PROJECT_SOURCE_DIR}/third_party/highs/check/instances/large-int-bounds.lp")
beers_test(NAME beers_unit_large_int_bounds COMMAND beers-test-large-int-bounds
  TIMEOUT 600)
# The same with presolve off (issue #233): a cut that complements a column
# at a bound of about 1.06e10 lost up to 9.5e-7 of its right-hand side to
# double rounding between the bound substitution and its reversal and cut
# off the optimum (Optimal 16 or 12 before the fix).
beers_test(NAME beers_unit_large_int_bounds_presolve_off
  COMMAND beers-test-large-int-bounds off
  TIMEOUT 600)
# Symmetry detection's initial refinement stops at the time limit (issue
# #127, HighsSymmetryDetection::partitionRefinement).  Asserts the stop's
# log line, kTimeLimit, a wall time within 5 s + 5 s, no presolve stop and
# no simplex iteration.  The 160000-binary chain with a cost period of 10
# makes the unchecked refinement 222-337 s on an i7-11700K, over 20x the
# bound, while the phases before it take 1.0-1.5 s; without the check the log line
# is missing and the overrun assertion or the 60 s timeout fails.  Also
# checks the same stop in the search task (HighsSymmetryDetection::run)
# directly on a 60 x 60 grid: a stop that fires ends the search with no
# symmetries, one that never fires gives the same generators as none.
beers_test_executable(beers-test-symmetry-time-limit TestSymmetryTimeLimit.cpp
  THREADS)
beers_test(NAME beers_unit_symmetry_time_limit
           COMMAND beers-test-symmetry-time-limit
  TIMEOUT 60 TIMING)
# Presolve's dependent-equations search (issue #229), one test per part:
# "agree" presolves 1800 random equations, 20 of them sums of two others,
# at time limits of 60 s and 1e6 s and asserts both remove the 20 rows
# and agree; "work-limit" presolves a cycle of 1e6 equations whose search
# needs about ten times the work limit and asserts the search stops there,
# presolve returns ok and no row is removed; "deadline" solves the cycle
# under a 1.8 s time limit and asserts the time-limit status, no simplex
# iteration and an unchanged model, plus presolve's time-limit report when
# the stop falls in the search.  Each takes a few seconds in Release.
beers_test_executable(beers-test-dependent-equations-work
  TestDependentEquationsWork.cpp)
beers_test(NAME beers_unit_dependent_equations_agree
           COMMAND beers-test-dependent-equations-work agree
  TIMEOUT 120)
beers_test(NAME beers_unit_dependent_equations_work_limit
           COMMAND beers-test-dependent-equations-work work-limit
  TIMEOUT 120)
beers_test(NAME beers_unit_dependent_equations_deadline
           COMMAND beers-test-dependent-equations-work deadline
  TIMEOUT 120 TIMING)
# Two presolve loops stop at the time limit (issue #131), one test each:
# the column loops that call colPresolve (singletonCol) on binaries in
# pair cliques plus one dense knapsack row, 3 s limit, and
# enumerateSolutions on a feasible model of groups of 8 binaries plus a
# tight dense knapsack row, 2 s limit.  Each asserts the dev-level stop
# line of its loop and none of the other stops, kTimeLimit with "Presolve:
# Time limit reached", a wall time within 8 s (columns) or 3 s
# (enumeration), and no simplex iteration.  The enumeration test also runs
# presolve() alone and asserts that the presolved model keeps every
# column the interrupted row would have fixed (its results are dropped)
# and lost some that finished rows fixed.  No reduction comes before the
# enumeration, and with a count of 0 finaliseProbing stopped after its
# first column before issue #153, so none arrived.  The models are
# smaller in a Debug build, where a step costs a row's length more.
# Unchecked (check disabled, or main's library), the tests run 46 s or
# more and 27-66 s on an i7-11700K in either build, over 5x their bounds.
beers_test_executable(beers-test-presolve-time-limit TestPresolveTimeLimit.cpp)
beers_test(NAME beers_unit_presolve_time_limit_columns
           COMMAND beers-test-presolve-time-limit columns
  TIMEOUT 60 TIMING)
beers_test(NAME beers_unit_presolve_time_limit_enumeration
           COMMAND beers-test-presolve-time-limit enumeration
  TIMEOUT 60 TIMING)
beers_test_executable(beers-test-strengthen-inequalities
  TestStrengthenInequalities.cpp THREADS)
beers_test(NAME beers_unit_strengthen_inequalities
           COMMAND beers-test-strengthen-inequalities
  TIMEOUT 60)
beers_test_executable(beers-test-candidate-logging TestCandidateLogging.cpp)
beers_test(NAME beers_unit_candidate_logging COMMAND beers-test-candidate-logging)
