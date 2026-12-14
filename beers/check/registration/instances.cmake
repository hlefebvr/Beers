# ---------------------------------------------------------------------------
# Instance regressions
#
# The basic instance set, its pseudocost variant, and the presets on whole
# instances.
#
# Included by beers/check/CMakeLists.txt; the helpers are in helpers.cmake.
# ---------------------------------------------------------------------------

function(add_beers_test_pscost TEST_NAME INSTANCE_RELPATH TIME_LIMIT)
  beers_instance_test("${TEST_NAME}_pscost" "${INSTANCE_RELPATH}" ${TIME_LIMIT}
    --branching-rule pseudocost ${ARGN})
endfunction()

# Easy instances — solve to optimality within 60 s
beers_instance_test(beers_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
beers_instance_test(beers_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
beers_instance_test(beers_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)

# Harder instances — 15 s time limit
beers_instance_test(beers_bmilplib_110_10_tl "benchmark-mixed-integer/bmilplib_110_10" 15)
beers_instance_test(beers_bmilplib_410_8_tl  "benchmark-mixed-integer/bmilplib_410_8"  15)

# Regression net for the complementarity-aware presolve + B&B completeness
# fixes: instances that were silently wrong before the guards.
beers_instance_test(beers_miblp_20_20_50_0110_15_5 "benchmark-pure-integer/miblp_20_20_50_0110_15_5" 30)
beers_instance_test(beers_general20-20-20-20-20-2  "benchmark-interdiction/general20-20-20-20-20-2"  30)
beers_instance_test(beers_general20-20-10-20-20-4  "benchmark-interdiction/general20-20-10-20-20-4"  60)
# The root LP re-solved warm across the aggregated row: OR10x100-0.50_10.dat-50
# derives an aggregated row, and the root LP must start from the first
# LP's basis with that one row basic (not fall back to a cold solve), and
# still reach the optimum.
beers_instance_test(beers_OR10x100-0.50_10.dat-50_warm_root
  "benchmark-interdiction/OR10x100-0.50_10.dat-50" 60
  --solver-arg=-V
  --require "^  SD root block .*EF: aggregated row derived"
  --require "^[[]sd-root-agg[]] root LP seeded with the first LP's basis [(]1 later rows basic[)]$"
  --require-optimal --reference-optimum 26100.1384554)
# The second root seed is the plain LP's optimum (the presolved model
# without the strong-duality rows), which does not depend on which optimal
# vertex the root LP returns: on OR10x100-0.50_10.dat-50 PADM (alt) from it
# gives the root incumbent 27383.95 on every seed, where the root vertex
# and the first LP's vertex give 28454.82 at best.
foreach(_seed 0 3)
  beers_instance_test(beers_OR10x100-0.50_10.dat-50_plain_seed_s${_seed}
    "benchmark-interdiction/OR10x100-0.50_10.dat-50" 60
    --solver-arg=-V --solver-arg=--seed --solver-arg=${_seed}
    --require "^[[]sd-root-agg[]] plain LP [(]second root seed[)]: optimal"
    --require "^ +[*] PADM [(]alt[)] +27383[.]95"
    --require-optimal --reference-optimum 26100.1384554)
endforeach()
# One facet per link, one family on every link: the corner is the
# extended formulation's exact projection, so the strong-duality block
# appends that corner alone and solves no LP (no first LP, no EF).
beers_instance_test(beers_general20-20-10-20-20-4_single_facet
  "benchmark-interdiction/general20-20-10-20-20-4" 60
  --solver-arg=-V
  --require "^  SD root block .*one facet per link, the corner is the projection. 1 corner row appended"
  --require "^[[]sd-root-agg[]] one facet per link [(][0-9]+ links[)]: the projection row is the corner, no LP here$"
  --forbid  "^[[]sd-root-agg[]] (test at the first LP optimum|EF cold solve)"
  --require-optimal --reference-optimum -201.513514)

# Pseudocost branching rule — verifies correct bounds when pseudocost scoring
# selects complementarity pairs.
add_beers_test_pscost(beers_T1-6-2            "benchmark-pure-integer/T1-6-2"            60)
add_beers_test_pscost(beers_hp1.dat-100       "benchmark-interdiction/hp1.dat-100"      60)
add_beers_test_pscost(beers_interdiction55-10 "benchmark-interdiction/interdiction55-10" 60)
add_beers_test_pscost(beers_bmilplib_110_10_tl "benchmark-mixed-integer/bmilplib_110_10" 15)
add_beers_test_pscost(beers_bmilplib_410_8_tl  "benchmark-mixed-integer/bmilplib_410_8"  15)

# --preset literature (beers/app/presets.cpp): the reference optimum, the banner
# rows, and a root heuristics table holding PADM alone.  On this instance
# the defaults also run DVS (root LP), PADM (alt) and CLNS, so the --forbid
# is not vacuous.  The preset selects the built-in HiGHS simplex
# (bilevel_simplex_solver=highs): the summary has no LP routes block,
# which the engine prints whenever it took a solve.
beers_instance_test(beers_general20-20-10-20-20-4_preset_literature
  "benchmark-interdiction/general20-20-10-20-20-4" 60
  --solver-arg=--preset --solver-arg=literature
  --require "^  Preset +literature$"
  --require "^  Compl[.] cuts +off$"
  --forbid  "^  LP routes "
  --require "^ +[*] PADM +-?[0-9]"
  --forbid  "^ +[*]? +(DVS|CLNS|Greedy|Round|PADM [(])")
# An explicit simplex solver beats the preset's: the banner names the
# override and the engine answers solves.
beers_instance_test(beers_general20-20-10-20-20-4_preset_literature_simplex_override
  "benchmark-interdiction/general20-20-10-20-20-4" 60
  --solver-arg=--preset --solver-arg=literature
  --solver-arg=--simplex --solver-arg=beers-lp
  --require "^  Preset +literature$"
  --require "^  Overrides +bilevel_simplex_solver=beers-lp$"
  --require "^  LP routes +[1-9]")
