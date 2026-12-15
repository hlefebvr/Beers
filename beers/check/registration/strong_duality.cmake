# ---------------------------------------------------------------------------
# Strong duality
#
# The strong-duality rows: the root block, the exact rows and their
# reachability, capacity bounds and guards, cut validity.
#
# Included by beers/check/CMakeLists.txt; the helpers are in helpers.cmake.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Strong-duality (SD) bounding work: bilevel_sd_exact_row
# (the lazy SD separator and its switch were deleted 2026-09.  NOTE: these
# _sdoff arms only switch off bilevel_sd_exact_row; the -R root aggregation
# is controlled separately by bilevel_sd_root_block.)
# (beers/core/dual_bound_provider.hpp's DualBoundProvider
# interface, wired into KktReformulation::enable_sd_exact_mode through
# the LambdaBoundOracle). Both flags run through the
# single beers binary -- no separate reference solver.
# ---------------------------------------------------------------------------

# Unit test: strong duality (primal==dual) + M-validity, on two real
# gated-network instances VENDORED under instances/ (proven optima in
# reference_optima.txt) so the regression net is unconditional -- an
# external-checkout dependency silently skipped them before.
# (history: docs/sd_capacity_bound.md)
set(BEERS_INTERFIRE_DIR "${BEERS_INSTANCE_ROOT}/benchmark-network-interdiction")

beers_test_executable(beers-test-sd-bound TestSdBound.cpp)

beers_test(
  NAME beers_unit_sd_bound_tree25
  COMMAND beers-test-sd-bound "${BEERS_INTERFIRE_DIR}/tree-25_1-3-3_001" 100
)
beers_test(
  NAME beers_unit_sd_bound_rndgraph25
  COMMAND beers-test-sd-bound "${BEERS_INTERFIRE_DIR}/rndgraph-25_1-3-3_002" 100
)

# The gated network structure detector (gated_network::detect) on small
# hand-built models: one model per accepted structure, and per refusal
# condition the base model with exactly that condition violated.
beers_test_executable(beers-test-gated-network-structure
  TestGatedNetworkStructure.cpp
  INCLUDE_DIRECTORIES
    "${PROJECT_SOURCE_DIR}/third_party/highs/extern/catch")
beers_test(NAME beers_unit_gated_network_structure
  COMMAND beers-test-gated-network-structure)

# End-to-end regression for the exact SD row (bilevel_sd_exact_row, on by
# default), and the only test that would catch
# the feature silently ceasing to work. --require-optimal is the load-bearing
# part: baseline reaches the same PRIMAL bound on both instances but cannot
# close the gap within 30 s (dual 7.97 vs 13, and 7.0 vs 15), so without it a
# regression to baseline behaviour would still pass the reference-optimum
# check. With the exact row both prove optimality in well under a second.
beers_instance_test(beers_sd_exact_tree25
  "benchmark-network-interdiction/tree-25_1-3-3_001" 30
  --require-optimal)
beers_instance_test(beers_sd_exact_rndgraph25
  "benchmark-network-interdiction/rndgraph-25_1-3-3_002" 30
  --require-optimal)

# Issue #459: an incumbent found since the last root LP evaluation can
# leave the global domain infeasible before rootReducedCost; the
# heuristic must then return at once, as RENS and RINS do.  At seed 4 the
# CLNS ladder closes the domain (the -V log says end=global-infeasible).
# Without the guard rootReducedCost runs on the infeasible copy and starts
# a sub-MIP (Max sub-MIP depth 2); with it the solve has no sub-MIP.
beers_instance_test(beers_root_closed_by_clns_rndgraph25_015
  "benchmark-network-interdiction/rndgraph-25_2-2-2_015" 30
  --require-optimal --solver-arg=--seed --solver-arg=4
  --solver-arg=-V --require "end=global-infeasible"
  --forbid "Max sub-MIP depth +[1-9]")

# The capacity cut in the parallel tree (sd_capacity_bound.md, "The
# parallel tree next to the capacity cut (#434)").  rndgraph-50_1-3-3_012
# publishes capacity links and, at two threads, opens the frontier gate
# (16 open nodes) in its serial pre-phase, which is deterministic, so the
# asynchronous tree runs on every run.  Optimum 69/7, both relaxations.
# The [async-tree] line (BEERS_VERBOSE) counts the capacity cuts added
# under the parallel lock and those added by a worker other than worker 0
# (the main thread); a positive side-worker count shows that a worker
# separated a capacity cut with its own incumbent bound, the step the
# proof's channel "capacity cuts in a worker" argues about (47 of 94 on
# this instance, seeds 0-4).  The _capoff control switches the capacity
# bound off: the same line must report zero, so the count is not
# vacuously positive.
foreach(_capj2_relax lp-lp mip-lp)
  string(REPLACE "-" "" _capj2_tag "${_capj2_relax}")
  beers_instance_test(beers_sd_capbound_async_j2_rndgraph50_012_${_capj2_tag}
    "benchmark-network-interdiction/rndgraph-50_1-3-3_012" 120
    --relaxation ${_capj2_relax} --threads 2 --require-optimal
    --reference-optimum 9.857142857142858
    --solver-arg=-V
    --require "^.sd-capbound-guard. on: "
    --require "^.async-tree. workers=2 .* capcuts-parallel=[1-9][0-9]* capcuts-side-workers=[1-9][0-9]* armed-at-node="
    ENVIRONMENT "BEERS_VERBOSE=1;BEERS_ALLOW_MIP_LP=1")
endforeach()
beers_instance_test(beers_sd_capbound_async_j2_rndgraph50_012_capoff
  "benchmark-network-interdiction/rndgraph-50_1-3-3_012" 120
  --threads 2 --require-optimal
  --reference-optimum 9.857142857142858
  --solver-arg=-V
  --solver-arg=-o --solver-arg=bilevel_sd_capacity_bounds=off
  --forbid "^.sd-capbound-guard. on: "
  --require "^.async-tree. workers=2 .* capcuts-parallel=0 capcuts-side-workers=0 armed-at-node="
  ENVIRONMENT "BEERS_VERBOSE=1")

# The provider combination "implied binarity + reachability bound": the
# structural certificate makes the linking columns of tree-25 binary and
# the reachability bound boxes the capacity-row duals (the closed form
# alone does not).  The rows are built from one product per capacity row,
# the pairs stay registered (the Model row counts them), and the root
# strong-duality block is not installed.  Optimum 13.  Under -r mip-lp
# the same instance takes its binarity from the declared types.  The _off
# control is the pair model with the root block.
beers_instance_test(beers_tree25_lplp_sd_exact_implied_binary
  "benchmark-network-interdiction/tree-25_1-3-3_001" 30
  --threads 1 --require-optimal --reference-optimum 13
  --require "^Detected implied-binary leader with bounded follower duals: adding the exact strong-duality rows [(]24 linking vars, 24 products, complementarity kept[)]$"
  --require "^  Model +[0-9]+ rows, [0-9]+ cols, [0-9]+ nonzeros, [1-9][0-9]* compl. pairs "
  --forbid "^  SD root block ")
beers_instance_test(beers_tree25_miplp_sd_exact_declared_binary_reachability
  "benchmark-network-interdiction/tree-25_1-3-3_001" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum 13
  --require "^Detected declared-binary leader with bounded follower duals: adding the exact strong-duality rows [(]24 linking vars, 24 products, complementarity kept[)]$"
  --require "^  Model +[0-9]+ rows, [0-9]+ cols, [0-9]+ nonzeros, [1-9][0-9]* compl. pairs "
  --forbid "^  SD root block ")
# The _off control asserts root lines; the run goes on to the node
# limit, about the tree a 30 s run explores on an idle core (212412
# nodes), so the driver's bound checks cover that tree.  -t 300 only
# guards against a hang.
beers_instance_test(beers_tree25_lplp_sd_exact_off
  "benchmark-network-interdiction/tree-25_1-3-3_001" 300
  --threads 1 --reference-optimum 13
  --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
  NODE_LIMIT 210000
  --forbid "^Detected (implied|declared)-binary leader"
  --require "^  SD root block ")
# bilevel_derived_dual_bounds=off removes the closed form only.  On tree-25
# the reachability bound boxes every coupled dual by itself, so the rows
# are still built from implied binarity, optimum 13.
beers_instance_test(beers_tree25_lplp_sd_exact_implied_binary_no_closed_form
  "benchmark-network-interdiction/tree-25_1-3-3_001" 30
  --threads 1 --require-optimal --reference-optimum 13
  --solver-arg=-o --solver-arg=bilevel_derived_dual_bounds=off
  --require "^Detected implied-binary leader with bounded follower duals: adding the exact strong-duality rows [(]24 linking vars, 24 products, complementarity kept[)]$")

# The reachability bound without network coverage, binarity from the
# declared types (-r mip-lp).  Two instances of the second review of
# PR #370 (generator gen6.py, seeds 206 and 375): a gated network whose
# capped nodes include arc tails, plus a follower block OUTSIDE the
# network (a column z_1 with follower objective, rows with leader entries
# and rhs != 0) and leader objective terms on y, so the network is not
# the whole lower level and the instance is not zero-sum.  The closed
# form bounds only the capacity rows of nodes that are never a tail (and
# the z_1 rows); the capacity-row duals of the tail nodes are boxed by
# the reachability bound alone (a = V2, V3, V4; b = V1, V3, V4).  The
# reference optima 5 and 3.5 are independent of the solver: brute force
# over the binary leader points with a follower LP and an optimistic
# leader LP on the follower-optimal face per point (scipy linprog).
# These tests fail if the reachability provider asked for coverage
# again: those duals would have no finite box, the rows would not be
# built and the "Detected" line would be missing (checked by mutation:
# with the reachability source registered only under coverage, the runs
# print "[sd-exact] not built: the dual of follower row lower_3 (#3)"
# (V2) and "... lower_2 (#2)" (V1) "... has the box [0, inf]" under -V
# and fall back to the pair tree).  On b the closed form is needed as
# well: with bilevel_derived_dual_bounds=off the dual of X0 has no box.
# The _off controls reach the same optima through the pair tree.
foreach(_reach_id a b)
  if(_reach_id STREQUAL "a")
    set(_reach_opt 5)
    set(_reach_products 4)
  else()
    set(_reach_opt 3.5)
    set(_reach_products 7)
  endif()
  beers_instance_test(beers_synth_sd_reach_declared_${_reach_id}_miplp_sd_exact_declared_binary
    "synthetic/synth_sd_reach_declared_${_reach_id}" 30
    --relaxation mip-lp --threads 1 --require-optimal
    --reference-optimum ${_reach_opt}
    --require "^Detected declared-binary leader with bounded follower duals: adding the exact strong-duality rows [(]4 linking vars, ${_reach_products} products, complementarity kept[)]$"
    --forbid "^  SD root block ")
  beers_instance_test(beers_synth_sd_reach_declared_${_reach_id}_miplp_sd_exact_declared_binary_off
    "synthetic/synth_sd_reach_declared_${_reach_id}" 30
    --relaxation mip-lp --threads 1 --require-optimal
    --reference-optimum ${_reach_opt}
    --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
    --forbid "^Detected declared-binary leader")
endforeach()

# Implied binarity needs a network that is the whole lower level
# (sd_exact::linking_binarity).  Four variants of one gated network with
# continuous linking columns y_1, y_2, y_5, leader row y_1+y_2+y_5 <= 2 and
# follower value 8 - 2 (y_1+y_2+y_5) (the optima follow by hand from that):
#   _free            no further row: the certificate holds, the rows are
#                    built, optimum 4 at two interdictions.  Under -r mip-lp
#                    the linking columns are declared continuous, so the
#                    same implied source answers there.
#   _llrow           a FOLLOWER row y_1+y_2+y_5 <= 1.5 outside the network.
#                    Follower feasibility now depends on the leader point,
#                    the leader's feasible set is no integral polytope, and
#                    the optimum 5 is fractional.  The builder that asked
#                    for coverage only for the reachability bound declared
#                    the columns binary here and returned 6.
#   _llrow_declared  the same with y declared binary: under -r lp-lp the
#                    leader is relaxed (optimum 5, no rows); under -r mip-lp
#                    the declared types answer and 6 is the optimum.
#   _ulrow           the row as a LEADER row: the integral-polytope
#                    certificate refuses it, optimum 5.
beers_instance_test(beers_synth_sdcover_free_lplp_sd_exact_implied_binary
  "synthetic/synth_sdcover_free" 30
  --threads 1 --require-optimal --reference-optimum 4
  --require "^Detected implied-binary leader with bounded follower duals: adding the exact strong-duality rows [(]3 linking vars, 3 products, complementarity kept[)]$")
beers_instance_test(beers_synth_sdcover_free_miplp_sd_exact_implied_binary
  "synthetic/synth_sdcover_free" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum 4
  --require "^Detected implied-binary leader with bounded follower duals: adding the exact strong-duality rows [(]3 linking vars, 3 products, complementarity kept[)]$")
foreach(_cov_mode lp-lp mip-lp)
  string(REPLACE "-" "" _cov_tag "${_cov_mode}")
  beers_instance_test(beers_synth_sdcover_llrow_${_cov_tag}_sd_exact_refused
    "synthetic/synth_sdcover_llrow" 30
    --relaxation ${_cov_mode} --threads 1 --require-optimal
    --reference-optimum 5
    --forbid "^Detected (implied|declared)-binary leader")
  beers_instance_test(beers_synth_sdcover_ulrow_${_cov_tag}_sd_exact_refused
    "synthetic/synth_sdcover_ulrow" 30
    --relaxation ${_cov_mode} --threads 1 --require-optimal
    --reference-optimum 5
    --forbid "^Detected (implied|declared)-binary leader")
endforeach()
beers_instance_test(beers_synth_sdcover_llrow_declared_lplp_sd_exact_refused
  "synthetic/synth_sdcover_llrow_declared" 30
  --threads 1 --require-optimal --reference-optimum 5
  --forbid "^Detected (implied|declared)-binary leader")
beers_instance_test(beers_synth_sdcover_llrow_declared_miplp_sd_exact_declared_binary
  "synthetic/synth_sdcover_llrow_declared" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum 6
  --require "^Detected declared-binary leader with bounded follower duals: adding the exact strong-duality rows [(]3 linking vars, 3 products, complementarity kept[)]$")
# The two other legs of the coverage predicate
# (sd_exact::gated_network_covers_lower_level), each broken alone on
# synth_sdcover_free with y declared binary and a follower column
# z_1 in [0, 2] outside the network:
#   _objleg  z_1 carries follower objective 1 (and leader objective 1, so
#            the instance stays zero-sum) and sits in no row: the follower
#            takes z_1 = 2, optimum 4 + 2 = 6.
#   _rhsleg  z_1 has no objective and one follower row z_1 <= 1 without
#            leader entry: optimum 4.
# These legs are the capacity bound's (step (iv)), not the implied
# binarity's.  Under -r lp-lp the shared predicate still refuses the
# implied source (the -V line names the reason); under -r mip-lp the
# declared types build the rows and the capacity links are not published.
# The -V control on synth_sdcover_free publishes them.
foreach(_leg objleg rhsleg)
  if(_leg STREQUAL "objleg")
    set(_leg_opt 6)
  else()
    set(_leg_opt 4)
  endif()
  beers_instance_test(beers_synth_sdcover_${_leg}_lplp_sd_exact_refused
    "synthetic/synth_sdcover_${_leg}" 30
    --threads 1 --require-optimal --reference-optimum ${_leg_opt}
    --solver-arg=-V
    --forbid "^Detected (implied|declared)-binary leader"
    --require "^[[]sd-exact[]] not built: linking column y_1 [(]#0[)] is not declared binary, and the implied source refuses: the network is not the whole lower level$")
  beers_instance_test(beers_synth_sdcover_${_leg}_miplp_sd_exact_declared_binary_no_links
    "synthetic/synth_sdcover_${_leg}" 30
    --relaxation mip-lp --threads 1 --require-optimal
    --reference-optimum ${_leg_opt} --solver-arg=-V
    --require "^Detected declared-binary leader with bounded follower duals: adding the exact strong-duality rows [(]3 linking vars, 3 products, complementarity kept[)]$"
    --forbid "^[[]sd-capbound-lazy[]] published")
endforeach()
beers_instance_test(beers_synth_sdcover_free_miplp_sd_exact_capacity_links
  "synthetic/synth_sdcover_free" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum 4 --solver-arg=-V
  --require "^[[]sd-capbound-lazy[]] published 3 links")

# The exact rows next to the pairs on the structural class, where the
# pair-free form used to run the barrier loop: rndgraph-50_1-3-3_002
# (implied binarity, reachability bound, 49 capacity links, optimum 9).
#   _j2       two workers run the asynchronous tree, with the lazy
#             capacity cuts.  Some runs restart, some do not (the trigger
#             depends on worker timing); the optimum must hold either way.
#   _restart  one thread at seed 0 restarts once from the tree (seed 2
#             until PADM's MIP first blocks lost their sub-MIPs, probing
#             and enumeration, issue #104; seeds 0, 8 and 9 restart and
#             separate after it now), so the capacity links and the product columns
#             go through the restart presolve's column remap.  The run
#             must separate capacity cuts AFTER the restart:
#             BEERS_SD_CAPBOUND_DEBUG prints the remap of the links per
#             presolve ("gen 2" = after the first restart of this solve; a
#             sub-MIP's own presolve prints "gen 1") and each separation
#             round with cuts, both on stderr, so their order is the
#             order of events.  The pattern asks for links surviving the
#             gen-2 remap and then a round with cuts before any other
#             remap line.
beers_instance_test(beers_rndgraph50_lplp_sd_exact_implied_binary_j2
  "benchmark-network-interdiction/rndgraph-50_1-3-3_002" 60
  --threads 2 --require-optimal --reference-optimum 9
  --require "^Detected implied-binary leader with bounded follower duals"
  --require "^  Tree search +parallel, asynchronous, 2 workers"
  --require "^ +[1-9][0-9]* SD capacity bound [(]")
beers_instance_test(beers_rndgraph50_lplp_sd_exact_implied_binary_restart
  "benchmark-network-interdiction/rndgraph-50_1-3-3_002" 60
  --threads 1 --require-optimal --reference-optimum 9
  --solver-arg=--seed --solver-arg=0
  --require "^Detected implied-binary leader with bounded follower duals"
  --require "^.pair-restart. #1 "
  --require "^ +[1-9][0-9]* SD capacity bound [(]"
  --require "^[[]sd-capbound-remap[]] [1-9][0-9]*/[0-9]+ links survive presolve .*, gen 2,.*$(?s:.)(?:(?![[]sd-capbound-remap[]]).*$(?s:.))*?[[]sd-capbound-lazy[]] Z=.* -> [1-9][0-9]* tightened"
  ENVIRONMENT "BEERS_SD_CAPBOUND_DEBUG=1")

# The exact formulation from declared types and the closed form alone
# (KktReformulation::enable_sd_exact_mode), under -r mip-lp only: every
# linking leader column of K5050W12.KNP is declared binary and the closed
# form bounds every linked follower dual, so the exact rows are built from
# one product column per leader entry.  The pairs stay registered.  4562 is
# the -r mip-lp optimum, which the pair tree reaches too (the _off
# control, about 9 500 nodes against 1).  Under -r lp-lp the leader is
# relaxed and the gate must not fire.  general20-20-10-20-20-4 is the
# refusal: its leader is declared binary, but its linked duals have no
# upper bound.
beers_instance_test(beers_K5050W12.KNP_miplp_sd_exact_declared_binary
  "benchmark-interdiction/K5050W12.KNP" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum 4562
  --require "^Detected declared-binary leader with bounded follower duals: adding the exact strong-duality rows [(]50 linking vars, 50 products, complementarity kept[)]$"
  --forbid "^  SD root block ")
beers_instance_test(beers_K5050W12.KNP_miplp_sd_exact_declared_binary_off
  "benchmark-interdiction/K5050W12.KNP" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum 4562
  --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
  --forbid "^Detected declared-binary leader"
  --require "^  SD root block ")
beers_instance_test(beers_K5050W12.KNP_lplp_sd_exact_declared_binary_not_used
  "benchmark-interdiction/K5050W12.KNP" 30
  --threads 1
  --forbid "^Detected declared-binary leader"
  --require "^  SD root block ")
# bilevel_derived_dual_bounds=off on the same instance: the closed form is
# its only source of dual boxes, so the rows are not built (the -V line
# names the first unboxed dual and the switch) and the pair tree with the
# root block reaches the same optimum.
beers_instance_test(beers_K5050W12.KNP_miplp_sd_exact_declared_binary_no_closed_form
  "benchmark-interdiction/K5050W12.KNP" 60
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum 4562 --solver-arg=-V
  --solver-arg=-o --solver-arg=bilevel_derived_dual_bounds=off
  --forbid "^Detected declared-binary leader"
  --require "^[[]sd-exact[]] not built: the dual of follower row .* has the box [[]0, inf[]] [(]bilevel_derived_dual_bounds=off: no closed form[)]$"
  --require "^  SD root block ")
# The refusal asserts root lines; the run goes on to the node limit,
# about the tree a 30 s run explores on an idle core (179225 nodes), so
# the driver's bound checks cover that tree.  -t 300 only guards against
# a hang.
beers_instance_test(beers_general20-20-10-20-20-4_miplp_sd_exact_declared_binary_refused
  "benchmark-interdiction/general20-20-10-20-20-4" 300
  --relaxation mip-lp --threads 1
  NODE_LIMIT 170000
  --forbid "^Detected declared-binary leader"
  --require "^  SD root block ")
# The same gate on two small synthetic instances whose leader entries in
# the follower rows have BOTH signs (so both McCormick sides of the
# product columns are built) and whose follower has an equality row
# without leader entries (a free dual next to the exact rows).  The
# reference optima -15.5 and -14 are independent of the solver: brute
# force over the binary leader points, a follower LP and a leader LP on
# the follower-optimal face per point (scipy linprog; generator and
# enumeration of the PR #332 review, seeds 0 and 24).  The _off controls
# reach the same values through the pair tree.
# synth_sd_exact_general_int is mixed_b with the box of the linking
# column x0 widened to [0, 2]: an integer linking column that is not
# binary refuses the gate.
foreach(_syn_id a b)
  if(_syn_id STREQUAL "a")
    set(_syn_opt -15.5)
    set(_syn_products 5)
  else()
    set(_syn_opt -14)
    set(_syn_products 4)
  endif()
  beers_instance_test(beers_synth_sd_exact_mixed_${_syn_id}_miplp_sd_exact_declared_binary
    "synthetic/synth_sd_exact_mixed_${_syn_id}" 30
    --relaxation mip-lp --threads 1 --require-optimal
    --reference-optimum ${_syn_opt}
    --require "^Detected declared-binary leader with bounded follower duals: adding the exact strong-duality rows [(][0-9]+ linking vars, ${_syn_products} products, complementarity kept[)]$")
  beers_instance_test(beers_synth_sd_exact_mixed_${_syn_id}_miplp_sd_exact_declared_binary_off
    "synthetic/synth_sd_exact_mixed_${_syn_id}" 30
    --relaxation mip-lp --threads 1 --require-optimal
    --reference-optimum ${_syn_opt}
    --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off
    --forbid "^Detected declared-binary leader")
endforeach()
beers_instance_test(beers_synth_sd_exact_general_int_miplp_sd_exact_declared_binary_refused
  "synthetic/synth_sd_exact_general_int" 30
  --relaxation mip-lp --threads 1
  --forbid "^Detected declared-binary leader")
# The exact rows next to the pairs in the parallel tree: interdiction45-3
# leaves the root in this mode (about 110 nodes at one thread), so two
# workers run the generic separators and the stock heuristics on a pair
# model.  558.691176471 is the value every earlier form of the mode and
# the pair tree's incumbent agree on.
beers_instance_test(beers_interdiction45-3_miplp_sd_exact_declared_binary_j2
  "benchmark-interdiction/interdiction45-3" 60
  --relaxation mip-lp --threads 2 --require-optimal
  --reference-optimum 558.691176471
  --require "^Detected declared-binary leader with bounded follower duals"
  --require "^  Nodes +([2-9]|[0-9][0-9]+)$")

# The capacity-cut composition guard (HPresolve::capacityGuard, issue #182,
# docs/sd_capacity_bound.md): on tree-25 the capacity links are published,
# so the guard is active and says so.  The optimum is 13.
# Control: the same instance with bilevel_sd_capacity_bounds=off publishes
# no links, so the guard stays off.
# (While the exact row replaced the pairs, the two runs also differed in
# the presolved size and in symmetry detection.  With the pairs next to
# the rows the complementarity ban already switches the same reductions
# and symmetry detection off, so both runs presolve to 152 rows / 222
# cols and neither finds generators; the guard line is what is left to
# tell them apart.)
beers_instance_test(beers_sd_capacity_guard_tree25
  "benchmark-network-interdiction/tree-25_1-3-3_001" 60
  --threads 1 --solver-arg=-V
  --expect-exit 0
  --require "(?s)[[]sd-capbound-guard[]] on.*Status +Optimal$. +Primal bound +13$."
  --forbid  "Found [0-9]+ generator")
beers_instance_test(beers_sd_capacity_guard_tree25_nolinks
  "benchmark-network-interdiction/tree-25_1-3-3_001" 60
  --threads 1 --solver-arg=-V
  --solver-arg=-o --solver-arg=bilevel_sd_capacity_bounds=off
  --expect-exit 0
  --require "(?s)Status +Optimal$. +Primal bound +13$."
  --forbid  "sd-capbound-guard")
# An effect of the guard on the presolved size: synth_sd_capguard (gated
# network g0023 of the PR #370 brute-force panel, generator gen2.py seed
# 23; brute-force optimum 1 over the binary leader points) presolves to
# 23 rows / 43 cols with the guard and to 22 rows / 41 cols without the
# links (bilevel_sd_capacity_bounds=off), same optimum.
beers_instance_test(beers_synth_sd_capguard_lplp_guard_on
  "synthetic/synth_sd_capguard" 30
  --threads 1 --require-optimal --reference-optimum 1
  --solver-arg=-V
  --require "^[[]sd-capbound-guard[]] on"
  --require "^  Presolve +23 rows, 43 cols, ")
beers_instance_test(beers_synth_sd_capguard_lplp_guard_off
  "synthetic/synth_sd_capguard" 30
  --threads 1 --require-optimal --reference-optimum 1
  --solver-arg=-V
  --solver-arg=-o --solver-arg=bilevel_sd_capacity_bounds=off
  --forbid "sd-capbound-guard"
  --require "^  Presolve +22 rows, 41 cols, ")
# The C5 redundant-pair release is off under the capacity guard (issue
# #417): with the capacity links no presolve report (BEERS_PRESOLVE_TIMING,
# on stderr) shows a C5 call, and in the matched control without them the
# main presolve calls it.  The instance starts no sub-MIP that reaches
# the release, so every report of the guarded run reads 0 calls.
beers_instance_test(beers_synth_sd_capguard_lplp_c5_guarded
  "synthetic/synth_sd_capguard" 30
  --threads 1 --require-optimal --reference-optimum 1
  --solver-arg=-V
  --require "C5 pair release off"
  --require "^[[]c5-timing[]] redundancy [0-9.]+s [(]0 calls"
  --forbid "^[[]c5-timing[]] redundancy [0-9.]+s [(][1-9]"
  ENVIRONMENT "BEERS_PRESOLVE_TIMING=1")
beers_instance_test(beers_synth_sd_capguard_lplp_c5_runs
  "synthetic/synth_sd_capguard" 30
  --threads 1 --require-optimal --reference-optimum 1
  --solver-arg=-V
  --solver-arg=-o --solver-arg=bilevel_sd_capacity_bounds=off
  --forbid "sd-capbound-guard"
  --require "^[[]c5-timing[]] redundancy [0-9.]+s [(][1-9][0-9]* calls"
  ENVIRONMENT "BEERS_PRESOLVE_TIMING=1")
# The same guard in a restart presolve, where C5 would release a pair:
# synth_sd_capguard_c5 (gated network of the issue #417 brute-force panel,
# generator gen7.py seed 448, gen2.py's network plus a decoupled follower
# side block; brute-force optimum 1.5) restarts once under mip-lp, and the
# restart presolve of the build without the C5 guard released one pair
# next to the capacity links.  Guarded, no presolve report shows a C5
# call (so none a release; the build without the guard reports 8 calls in
# the initial and 27 calls with 1 release in the restart presolve); the
# control without the links (no restart there) still calls C5.  Both run
# with the mip-lp heuristics off (BEERS_MIPLP_TREE_HEUR_OFF): with them
# the root proves the optimum before the restart under test.
beers_instance_test(beers_synth_sd_capguard_c5_miplp_guarded
  "synthetic/synth_sd_capguard_c5" 30
  --relaxation mip-lp ${BEERS_MIPLP_TREE_HEUR_OFF_SA}
  --threads 1 --require-optimal --reference-optimum 1.5
  --solver-arg=-V
  --require "C5 pair release off"
  --require "^[[]pair-restart[]] #1 "
  --require "^[[]c5-timing[]] redundancy [0-9.]+s [(]0 calls"
  --forbid "^[[]c5-timing[]] redundancy [0-9.]+s [(][1-9]"
  --forbid ", [1-9][0-9]* releases[)]"
  ENVIRONMENT "BEERS_PRESOLVE_TIMING=1")
beers_instance_test(beers_synth_sd_capguard_c5_miplp_runs
  "synthetic/synth_sd_capguard_c5" 30
  --relaxation mip-lp ${BEERS_MIPLP_TREE_HEUR_OFF_SA}
  --threads 1 --require-optimal --reference-optimum 1.5
  --solver-arg=-V
  --solver-arg=-o --solver-arg=bilevel_sd_capacity_bounds=off
  --forbid "sd-capbound-guard"
  --require "^[[]c5-timing[]] redundancy [0-9.]+s [(][1-9][0-9]* calls"
  ENVIRONMENT "BEERS_PRESOLVE_TIMING=1")

# A root SD corner row with a coefficient below the solver's
# small_matrix_value (synth_sd_rowwise_lb02104, the random instance
# lb02104, under -r mip-lp with the literature preset): the family-3
# corner keeps a 4.4e-16 coefficient whose drop it cannot pay for over
# the column's box, so the delivery refuses the row instead of letting
# addRow drop the coefficient (sdRootDeliverRow).  Before, addRow dropped
# it, the row landed uncounted, and the stock restart that follows the
# root PADM incumbent threw in its presolve (vector::_M_default_append).
# The run must restart and prove the reference optimum 67/5.
beers_instance_test(beers_synth_sd_rowwise_lb02104_miplp_literature_tiny_coefficient
  "synthetic/synth_sd_rowwise_lb02104" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum 13.4
  --solver-arg=--preset --solver-arg=literature --solver-arg=-V
  --require "REFUSED an SD corner row [(]family 3, 4 nonzeros[)]: a coefficient below the delivery threshold"
  --require "inactive integer columns, restarting")

# Brute force (brief Section 6, test 2): small hand-built synthetic
# instance (n<=15), enumerate every binary leader assignment, and check
# the real B&C solver (both sd_cut and the exact bilevel_sd_exact_row row)
# reproduces the enumerated optimum. Soundness guard
# only -- baseline already solves this instance at 0 nodes, so it cannot
# show the feature helping; see TestSdBruteForce.cpp's SCOPE note and the
# instance derivation.
# Cut-validity acceptance test (review backlog par.8's top item): construct
# verified bilevel-feasible points of the KKT model, run the solver with
# the per-cut checker (BEERS_COMPL_CUT_CHECK_SOL) armed on each, assert
# cuts were generated (vacuity guard via the checker's own tally) and none
# violated.  miblp_20_20_50_0110_15_5: complementarity cuts fire reliably
# at the root there under -p off, and the instance is seconds-fast.
beers_test_executable(beers-test-cut-validity TestCutValidity.cpp)
# Each arm writes cutcheck_opt.txt and cutcheck_point_<k>.txt into its
# working directory and hands them to the solver, so each arm has its own.
foreach(_arm beers_unit_cut_validity beers_unit_cut_validity_rowpair)
  file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/${_arm}")
endforeach()
beers_test(
  NAME beers_unit_cut_validity
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/beers_unit_cut_validity"
  COMMAND beers-test-cut-validity
            "${BEERS_INSTANCE_ROOT}/benchmark-pure-integer/miblp_20_20_50_0110_15_5"
            "$<TARGET_FILE:beers>"
            "${CMAKE_CURRENT_SOURCE_DIR}/reference_optima.txt"
)
# Second arm on a row-pair-heavy mixed-integer instance, so the row-pair
# cut lanes get their own vacuity-guarded run (miblp above is the
# column-pair-dominated shape).
beers_test(
  NAME beers_unit_cut_validity_rowpair
  WORKING_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/beers_unit_cut_validity_rowpair"
  COMMAND beers-test-cut-validity
            "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/bmilplib_110_10"
            "$<TARGET_FILE:beers>"
            "${CMAKE_CURRENT_SOURCE_DIR}/reference_optima.txt"
)

beers_test_executable(beers-test-sd-bruteforce TestSdBruteForce.cpp)
beers_test(
  NAME beers_unit_sd_bruteforce
  COMMAND beers-test-sd-bruteforce
            "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdbrute"
            "$<TARGET_FILE:beers>"
)
# Same instance with the leader declared CONTINUOUS in the MPS: the
# certificate gating bilevel_sd_exact_row is purely structural (declared types in
# data_ are meaningless under -r lp-lp), so it must fire here too -- this
# guards against reintroducing a declared-type check.
beers_test(
  NAME beers_unit_sd_bruteforce_cont
  COMMAND beers-test-sd-bruteforce
            "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdbrute_cont"
            "$<TARGET_FILE:beers>"
)
# Continuous leader + a SECOND, nested integer budget row (sum y <= 2
# beside sum y <= 1): laminar unit rows with integral rhs keep the
# leader polytope integral, so the certificate must STILL fire -- this
# pins the laminar generalization against regressing to a blunt
# "exactly one UL row" refusal.
beers_test(
  NAME beers_unit_sd_bruteforce_twobud
  COMMAND beers-test-sd-bruteforce
            "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdbrute_twobud"
            "$<TARGET_FILE:beers>"
)

# Negative twins (TestSdCertRefusal.cpp): three near-miss variants of
# synth_sdbrute_cont, each violating one leg of the box+integral-
# cardinality claim, must make leader_binarization_certified() REFUSE and
# the solver reproduce the true (fractional-leader) LP-LP optimum. Each
# variant produced a wrong proven-"Optimal" or a false "Infeasible" when
# the certificate lacked its guard.
beers_test_executable(beers-test-sd-cert-refusal TestSdCertRefusal.cpp
  NO_LIBRARY)
beers_test(
  NAME beers_unit_sd_cert_refusal_ulrow
  COMMAND beers-test-sd-cert-refusal
            "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdcert_ulrow"
            "$<TARGET_FILE:beers>" "2.5"
)
beers_test(
  NAME beers_unit_sd_cert_refusal_fracphi
  COMMAND beers-test-sd-cert-refusal
            "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdcert_fracphi"
            "$<TARGET_FILE:beers>" "2.5"
)
beers_test(
  NAME beers_unit_sd_cert_refusal_lbbox
  COMMAND beers-test-sd-cert-refusal
            "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdcert_lbbox"
            "$<TARGET_FILE:beers>" "2.0"
)
# mixrow / nonlam pin the two f18d506ec refusal legs no other test
# exercises: a UL row mixing a pure-leader column with a linking var
# (only-linking-vars leg), and overlapping non-nested supports
# {Y1,Y2} / {Y2,Y3} with integer rhs (laminarity leg -- an interval
# structure that happens to be TU, so refusal is conservative and both
# arms agree on the same optimum of 1).
beers_test(
  NAME beers_unit_sd_cert_refusal_mixrow
  COMMAND beers-test-sd-cert-refusal
            "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdcert_mixrow"
            "$<TARGET_FILE:beers>" "1.0"
)
beers_test(
  NAME beers_unit_sd_cert_refusal_nonlam
  COMMAND beers-test-sd-cert-refusal
            "${BEERS_INSTANCE_ROOT}/synthetic/synth_sdcert_nonlam"
            "$<TARGET_FILE:beers>" "1.0"
)

# ---------------------------------------------------------------------------
# Root SD aggregation: the PERMANENT-row delivery contract
# (TestSdRootAggDelivery.cpp).  synth_nolink's lower level has no row
# mentioning a leader variable, so setup_sd_aggregate_root_template
# installs a template with a full base form and ZERO links -- the
# degenerate-linear delivery branch of SdRootAggregate, which no
# curated instance reaches.  That branch used to set its one-shot latch and
# log a successful append without checking addRow's return, while being fed
# an UNMAPPED (original-KKT-space) template, because remapSdTemplate was
# gated on the template having links.  The test asserts the claim matches
# the model: rows(append on) == rows(append off) + rows claimed.
beers_test_executable(beers-test-sd-rootagg-delivery TestSdRootAggDelivery.cpp
  NO_LIBRARY)
beers_test(
  NAME beers_unit_sd_rootagg_delivery
  COMMAND beers-test-sd-rootagg-delivery
            "${BEERS_INSTANCE_ROOT}/synthetic/synth_nolink"
            "$<TARGET_FILE:beers>" "-1.0"
)
# The closed-form row of a block with one facet per link of different
# families (no corner row covers the links): it must equal the extended
# formulation's projection (TestSdSingleFacetProjection.cpp, a hand-made
# block; no instance in this directory has mixed single facets).
beers_test_executable(beers-test-sd-single-facet-projection
  TestSdSingleFacetProjection.cpp)
beers_test(NAME beers_unit_sd_single_facet_projection
  COMMAND beers-test-sd-single-facet-projection)
# Right-hand sides summed from large bound products (the strong-duality
# aggregation and the single-facet projection) are rounded once, down for
# a >= row: at or below the exact sum, and the largest such double
# (TestCutRhsRounding.cpp, hand-made rows on sides of 1e10 to 1e16).
# Coefficients that are not doubles are paid for on the side over the
# column box, rounded the other way where the paying bound is infinite,
# and leave no row on a free column; the closed-form dual bound is at or
# above its exact quotient.
beers_test_executable(beers-test-cut-rhs-rounding TestCutRhsRounding.cpp)
beers_test(NAME beers_unit_cut_rhs_rounding
  COMMAND beers-test-cut-rhs-rounding)
# A strong-duality link form that presolve composes into coefficients
# that are not doubles: the template keeps the link in double-double, and
# the corner rows built from it are implied by their exact rows over the
# column box (TestSdLinkFormRemap.cpp, a constructed model).
beers_test_executable(beers-test-sd-link-form-remap TestSdLinkFormRemap.cpp)
beers_test(NAME beers_unit_sd_link_form_remap
  COMMAND beers-test-sd-link-form-remap)
# End-to-end twin: the same instance through the ordinary reference-optimum
# driver.  Catches a wrong optimum / false Infeasible from a row delivered
# onto the wrong columns, which is the in-range variant of the same defect.
beers_instance_test(beers_synth_nolink "synthetic/synth_nolink" 30)

# Joint validity of the representative dual bounds (#182,
# docs/sd_capacity_bound.md): a gated network with weights 1-3 where the
# exact SD rows, the reachability bound, the closed form (2 rows), the C1.d
# pins (7) and the lazy capacity cuts all fire on one model.  Optimum 0.5
# by brute force over every leader point.  The _capcuts case requires that
# capacity cuts are separated at all.  The _capmut0.1 control scales
# the capacity bound to a tenth (BEERS_SD_CAPBOUND_MUT, deliberately
# unsound) and must exit 0 with the proven but wrong optimum 1, so the
# case actually reaches the capacity cut.  It asserts that value rather
# than WILL_FAIL, so a crash or a script error does not pass as the
# expected failure.
# The control is deterministic, but it is ONE instance: a wrong cut shows
# only when it removes the optimum before an incumbent holds it.  On this
# instance the factors 0.2, 0.1 and 0.05 give 1 and 0.25 and above give
# the correct 0.5.  A change of the incumbent's timing can move that
# threshold; the control then fails (red), it does not pass silently.
# The broad instrument for the cut's validity is the brute-force panel of
# gated networks (docs/sd_capacity_bound.md, "Evidence"): under the factor
# 0.5 it returned a wrong optimum on 23 of 164 instances with the
# heuristics on and on 10 of 164 with them off.
beers_instance_test(beers_synth_sdjoint "synthetic/synth_sdjoint" 30)
beers_instance_test(beers_synth_sdjoint_capcuts "synthetic/synth_sdjoint" 30
  --require-optimal --reference-optimum 0.5
  --require "^ +[1-9][0-9]* SD capacity bound [(]")
beers_instance_test(beers_synth_sdjoint_capmut0.1 "synthetic/synth_sdjoint" 30
  --require-optimal --expect-exit 0
  --reference-optimum 1
  ENVIRONMENT "BEERS_SD_CAPBOUND_MUT=0.1")

# ---------------------------------------------------------------------------
# Regression: SD-bounding flags pinned OFF => the pre-SD behavior stays
# reproducible across the existing vendored instance subset (no new
# instances needed). NOT the defaults (bilevel_sd_exact_row defaults ON): this
# guards the =0 escape hatch, so a change to the flag-off path cannot
# slip through while attention is on the flag-on path.
# ---------------------------------------------------------------------------
function(add_beers_test_sdoff TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
  beers_instance_test("${TEST_NAME}_sdoff" "${INSTANCE_RELPATH}" ${TIME_LIMIT}
    --solver-arg=-o --solver-arg=bilevel_sd_exact_row=off ${ARGN})
endfunction()
add_beers_test_sdoff(beers_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
add_beers_test_sdoff(beers_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
add_beers_test_sdoff(beers_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)
