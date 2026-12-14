# ---------------------------------------------------------------------------
# Presolve
#
# The bilevel presolve and its lower- and upper-level reductions on
# synthetic instances, under both relaxations.
#
# Included by beers/check/CMakeLists.txt; the helpers are in helpers.cmake.
# ---------------------------------------------------------------------------

# Fractional bounds on integer leader columns (issue #165).  UL row
# X1 + 11 X2 >= 9 with X1 in [4, 7] and X2 in {0, 1}; the follower row
# X1 + Y <= 5 with Y >= 1 forces X1 = 4, so X2 = 1 and the mip-lp optimum
# of min X1 + X2 is 5.  The X2 lower bound 2/11 comes from the leader FBBT
# (_fbbt) or from the file itself (_frac).  Read unrounded, presolve's
# coefficient strengthening turns the row into X1 + 3 X2 >= 7.545, which
# cuts off (4, 1), and mip-lp reported Infeasible.  The lp-lp control keeps
# the continuous leader: its optimum 4 + 5/11 must not be rounded away.
beers_instance_test(beers_synth_intbound_fbbt_miplp
  "synthetic/synth_intbound_fbbt" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum 5)
beers_instance_test(beers_synth_intbound_frac_miplp
  "synthetic/synth_intbound_frac" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum 5)
beers_instance_test(beers_synth_intbound_fbbt_lplp
  "synthetic/synth_intbound_fbbt" 30
  --threads 1 --require-optimal
  --reference-optimum 4.454545454545)

# Dual reductions after the last complementarity pair is released (issue
# #367).  Presolve resolves every pair of these small binary-leader
# instances, which opens the dual reductions; the implied row-dual bounds
# recorded before a complementarity pin fixed y0 = 0 (_inf) made y4 look
# weakly dominated, and fixing it at 0 emptied the row 3 y0 + 5 y2 +
# 3 y4 = 4: Presolve reported Infeasible.  On _opt the same stale bounds cut
# off the optimum and the run ended Optimal at 60.33.  The optima are the
# brute-force values (leader enumeration, follower LP, optimistic leader
# LP); presolve off gives the same values under both relaxations.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  beers_instance_test(beers_synth_release_dualred_inf_${_relax}
    "synthetic/synth_release_dualred_inf" 30
    ${_relax_args} --threads 1 --require-optimal
    --reference-optimum -1)
  beers_instance_test(beers_synth_release_dualred_opt_${_relax}
    "synthetic/synth_release_dualred_opt" 30
    ${_relax_args} --threads 1 --require-optimal
    --reference-optimum 47.333333333333)
endforeach()

# Complementarity propagation inside presolve probing reads a row pair's
# reference bound.  Presolve rewrites the member row (on _opt the bound of
# a <= row moves from 2 to 1.25), so the reference
# bound must be the row's current bound, not the value stored when the
# pair was registered: against the stored 2 a maximal activity of 1.25
# looks nonbinding, the row's dual is fixed at 0 in the probe, and the
# probe's verdict cuts off the optimum.  _opt (optimum 34.89, wrong 55.56)
# and _tall (optimum -1.714, wrong 1.6) fail at the default setting; _inf
# (optimum -8.8) ends in a wrong Infeasible with the complementarity
# tightening off.  The optima are brute-force values under mip-lp.
beers_instance_test(beers_synth_presolve_rowpair_live_opt_miplp
  "synthetic/synth_presolve_rowpair_live_opt" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum 34.888888888889)
beers_instance_test(beers_synth_presolve_rowpair_live_tall_miplp
  "synthetic/synth_presolve_rowpair_live_tall" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum -1.714285714286)
beers_instance_test(beers_synth_presolve_rowpair_live_inf_miplp_tightening_off
  "synthetic/synth_presolve_rowpair_live_inf" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --solver-arg=-o
  --solver-arg=bilevel_presolve_compl_tightening=off
  --reference-optimum -8.8)

# Simple probing on an equation substitutes every non-binary column with
# the implied bounds that make the row's activity bounds meet its
# right-hand side.  A fixed column in the row is removed first, and that
# resets the implied bounds derived from the rows it appears in; a later
# column then got its weaker box bound (an infinite one on _nan, where the
# coefficients became NaN) and the substitution cut off the optimum:
# Presolve reported Infeasible on all three.  The fixed column comes from a
# complementarity deduction on _tight (right with the tightening off).  The
# optima are brute-force values under mip-lp (_nan -9, _box 30,
# _tight -24.2); _nan and _box also fail under the literature preset.
beers_instance_test(beers_synth_simple_probing_nan_miplp
  "synthetic/synth_simple_probing_nan" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum -9)
beers_instance_test(beers_synth_simple_probing_nan_miplp_literature
  "synthetic/synth_simple_probing_nan" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --solver-arg=--preset --solver-arg=literature
  --reference-optimum -9)
beers_instance_test(beers_synth_simple_probing_box_miplp
  "synthetic/synth_simple_probing_box" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum 30)
beers_instance_test(beers_synth_simple_probing_box_miplp_literature
  "synthetic/synth_simple_probing_box" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --solver-arg=--preset --solver-arg=literature
  --reference-optimum 30)
beers_instance_test(beers_synth_simple_probing_tight_miplp
  "synthetic/synth_simple_probing_tight" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum -24.2)

# The serial root probe pass adds an improving LP candidate through
# addIncumbent at once.  Its improved-incumbent branch must not start a
# second probe pass while the first one is inside a re-solve of the same
# probe LP: the nested pass checkpoints that LP, and the outer re-solve
# then reads a released solution vector (a segmentation fault on this
# instance, at the default setting and with the tightening off).  The
# optimum -32 is the brute-force value under mip-lp.
beers_instance_test(beers_synth_root_probe_nested_miplp
  "synthetic/synth_root_probe_nested" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum -32)
beers_instance_test(beers_synth_root_probe_nested_miplp_tightening_off
  "synthetic/synth_root_probe_nested" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --solver-arg=-o
  --solver-arg=bilevel_presolve_compl_tightening=off
  --reference-optimum -32)

# Integral scaling with rounded sides changes the slack function of a row:
# once presolve has removed the follower columns of a complementarity row,
# -2 x0 + 6 x1 <= -1 (_round) and 6 x1 <= 1 (_scale) are all-integer, and
# the tightened rows -x0 + 3 x1 <= -1 and x1 <= 0 are tight at the leader
# point where the original rows have slack 1.  The pair then took the row
# as active, freed its dual, and the solution violated the original pair:
# Solve error.  The optima are brute-force values under mip-lp (_round -4,
# _scale 2), the same under the literature preset.
foreach(_case round scale)
  if(_case STREQUAL "round")
    set(_opt -4)
  else()
    set(_opt 2)
  endif()
  beers_instance_test(beers_synth_compl_row_int_${_case}_miplp
    "synthetic/synth_compl_row_int_${_case}" 30
    --relaxation mip-lp --threads 1 --require-optimal
    --reference-optimum ${_opt})
  beers_instance_test(beers_synth_compl_row_int_${_case}_miplp_literature
    "synthetic/synth_compl_row_int_${_case}" 30
    --relaxation mip-lp --threads 1 --require-optimal
    --solver-arg=--preset --solver-arg=literature
    --reference-optimum ${_opt})
endforeach()

# Strong-duality root rows appended to a nearly empty presolved model.
# Presolve leaves one row with two nonzeros, and the corner rows carry more
# nonzeros than that, so Highs::addRow stores the matrix row-wise; the
# domain propagation read its row starts as column starts.  With fewer rows
# than columns (lb01997, lb02104, mix10714) the transpose read past its
# arrays: a segmentation fault.  With more rows (ub02086, ub03936) it built
# a different matrix whose first row, -0.5 x2 = -0.5 on ub02086, forced a
# column above its upper bound: a wrong Infeasible.  The instances come
# from the random check (beers/tools/random_bilevel_check.py); the optima
# are its brute-force values with integer leaders, which equal the lp-lp
# optima here (presolve off and the literature preset give the same).
foreach(_case lb01997:69 lb02104:13.4 mix10714:47 ub02086:-61 ub03936:-16)
  string(REPLACE ":" ";" _parts "${_case}")
  list(GET _parts 0 _name)
  list(GET _parts 1 _opt)
  beers_instance_test(beers_synth_sd_rowwise_${_name}_lplp
    "synthetic/synth_sd_rowwise_${_name}" 30
    --threads 1 --require-optimal
    --reference-optimum ${_opt})
endforeach()

# Folded multipliers in the strong-duality root block.  Presolve removes a
# follower dual whose stationarity row it deletes as a forcing row, and
# fixes it at a committed upper bound that carries the bound's outward
# margin, so the fixed value misses the exact multiplier by about 1e-9.
# Folded into the linear strong-duality row, the miss leaves coefficients
# and a side of that size, and domain propagation divides by them: on _opt
# the run ended Optimal at -27.2, on _inf and _lit (under --preset
# literature) it ended Infeasible.  The optima are the brute-force values
# (leader enumeration, follower LP, optimistic leader LP); the lp-lp optima
# equal them on these instances.  Presolve commits dual bounds without a
# margin (beers/docs/ll_presolve_spec.md, component C3).
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  beers_instance_test(beers_synth_sd_fold_tolerance_inf_${_relax}
    "synthetic/synth_sd_fold_tolerance_inf" 30
    ${_relax_args} --threads 1 --require-optimal
    --reference-optimum 7.6)
  beers_instance_test(beers_synth_sd_fold_tolerance_lit_${_relax}_preset_literature
    "synthetic/synth_sd_fold_tolerance_lit" 30
    ${_relax_args} --threads 1 --require-optimal
    --solver-arg=--preset --solver-arg=literature
    --reference-optimum -54.5)
endforeach()
beers_instance_test(beers_synth_sd_fold_tolerance_opt_miplp
  "synthetic/synth_sd_fold_tolerance_opt" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum -38.7)

# The same margined dual bound reached through a singleton row: the row's
# implied lower bound meets the margined upper bound within tolerance, and
# the column is removed at that value.  The folded strong-duality row then
# carries a 1e-9 side, and the optimum drifts to 42.999999994 (_a,
# reference 43) and -2.00000000333 (_b, reference -2).  The reference
# tolerance cannot see that drift, so the printed primal bound is required
# to be the exact value.
beers_instance_test(beers_synth_sd_margin_singleton_a_miplp
  "synthetic/synth_sd_margin_singleton_a" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --reference-optimum 43
  --require "^  Primal bound +43$")
beers_instance_test(beers_synth_sd_margin_singleton_b_miplp_preset_literature
  "synthetic/synth_sd_margin_singleton_b" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --solver-arg=--preset --solver-arg=literature
  --reference-optimum -2
  --require "^  Primal bound +-2$")

# The same margined dual bound moved by a doubleton equation (issue #397):
# the free dual of f0 gets the margined upper bound 1e-9, a doubleton
# equation substitutes it out and gives that bound to the stay column, and
# the stay column is fixed there.  The folded strong-duality row reads
# 2e-9 x0 - 4e-9 x2 - 5e-9 x3 >= 7e-9; the built-in simplex scales it to
# order 1 and declares the root LP Infeasible, and the run returns the
# heuristic incumbent: Optimal -35 (lp-lp, optimum -37.571 with presolve
# off) and -14.5 (mip-lp, brute-force optimum -37).
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
    set(_ref -37)
  else()
    set(_relax_args)
    set(_ref -37.571428571429)
  endif()
  beers_instance_test(beers_synth_sd_margin_doubleton_${_relax}_preset_literature
    "synthetic/synth_sd_margin_doubleton" 30
    ${_relax_args} --threads 1 --require-optimal
    --solver-arg=--preset --solver-arg=literature
    --reference-optimum ${_ref})
endforeach()

# Cut and conflict propagation after a restart.  Under mip-lp the
# strong-duality root block skips at the first root of
# exp-1-500-5-5_0_100 and appends its corner rows only after the first pair
# restart, when presolve has already returned the restart's cuts to the
# pool.  The rebuilt global domain registers the pools again, and its
# propagators must start from the cuts already in the pool.  Without them,
# they read activities past the end of their arrays at the second restart
# (a crash with seed 0) or propagate wrong activities (a false Infeasible
# with seed 2).  No mip-lp optimum is known, so the run is time-limited and
# must neither crash nor claim Infeasible.  The block line after restart #1
# must report a positive count of appended corner rows, so the run reaches
# the case the propagators must handle.
foreach(_seed 0 2)
  beers_instance_test(beers_exp-1-500-5-5_0_100_miplp_restart_pools_s${_seed}
    "benchmark-mixed-integer/exp-1-500-5-5_0_100" 10
    --relaxation mip-lp --threads 1
    ${BEERS_MIPLP_TREE_HEUR_OFF_SA}
    --solver-arg=--seed --solver-arg=${_seed}
    --require "(?s)^.pair-restart. #1 .*. [1-9][0-9]* corner rows? appended "
    --require "^.pair-restart. #2 "
    --forbid "^ *Status +Infeasible")
endforeach()

# ---------------------------------------------------------------------------
# Lower-level presolve (beers/core/ll_presolve.h, spec in
# beers/docs/ll_presolve_spec.md).  Hand-built synthetic instances
# with exactly known optimistic optima (listed in reference_optima.txt), so
# a presolve reduction that changes the optimum fails hard.  Each instance
# runs twice: with the gates at their defaults (LL presolve ON) and with
# bilevel_presolve_lower_level=off — both must return the same known optimum.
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
beers_instance_test(beers_synth_dualfix "synthetic/synth_dualfix" 30)
# Pins the MPS objective CONSTANT: identical to synth_dualfix but with an
# objective-row RHS entry, so its optimum is 7.0 rather than 0.0.  A loader
# that ignores HighsLp::offset_ returns 0.0 here.
beers_instance_test(beers_synth_objconst "synthetic/synth_objconst" 30)
# synth_uh_response (TestUserHeuristics' follower_response regressions):
# UL min Y - Z + 2W - 100, X, Z in [0,1]; LL max Y + W s.t. RF1: Y <= X,
# RF3: Y + X/2 <= 1.5, RF2: W <= Z, RF4: W + Z/2 <= 1.5, Y, W >= 0.  On
# [0,1] X <= 1.5 - X/2, so the follower answers Y = X, W = Z, and the
# leader objective is X + Z - 100: optimum X = Z = 0, -100.
beers_instance_test(beers_synth_uh_response "synthetic/synth_uh_response" 30)
beers_instance_test(beers_synth_deadrow "synthetic/synth_deadrow" 30)
beers_instance_test(beers_synth_elastic "synthetic/synth_elastic" 30)
beers_instance_test(beers_synth_emptyd "synthetic/synth_emptyd" 30)
set(_beers_llpoff --solver-arg=-o --solver-arg=bilevel_presolve_lower_level=off)
beers_instance_test(beers_synth_dualfix_llpoff "synthetic/synth_dualfix" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")
beers_instance_test(beers_synth_deadrow_llpoff "synthetic/synth_deadrow" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")
beers_instance_test(beers_synth_elastic_llpoff "synthetic/synth_elastic" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")
beers_instance_test(beers_synth_emptyd_llpoff "synthetic/synth_emptyd" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")
# End-to-end optima for three LL-presolve corners (C1.b ub release and
# C1.c elastic flip, pinned by the unit binary above, and the duality fix
# of synth_glstand).
# Derivations in reference_optima.txt; each also runs an _llpoff arm so the
# reduction is proven to change no optimum.
beers_instance_test(beers_synth_release "synthetic/synth_release" 30)
beers_instance_test(beers_synth_c1c     "synthetic/synth_c1c"     30)
beers_instance_test(beers_synth_glstand "synthetic/synth_glstand" 30)
beers_instance_test(beers_synth_release_llpoff "synthetic/synth_release" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")
beers_instance_test(beers_synth_c1c_llpoff "synthetic/synth_c1c" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")
beers_instance_test(beers_synth_glstand_llpoff "synthetic/synth_glstand" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")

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
beers_instance_test(beers_synth_optimistic "synthetic/synth_optimistic" 30
  --require "Duality fixings +1 "
  --require "Dead rows +1$"
  --require "Empty-D rows +1$"
  --require "Dominated bnds +2 ")
beers_instance_test(beers_synth_optimistic_preset_literature
  "synthetic/synth_optimistic" 30
  --solver-arg=--preset --solver-arg=literature)
beers_instance_test(beers_synth_optimistic_llbcoff "synthetic/synth_optimistic" 30
  --solver-arg=-o --solver-arg=bilevel_ll_dead_rows=off
  --solver-arg=-o --solver-arg=bilevel_ll_elastic_chain=off)
beers_instance_test(beers_synth_optimistic_alloff "synthetic/synth_optimistic" 30
  --solver-arg=-p --solver-arg=off
  --solver-arg=-o --solver-arg=bilevel_presolve_lower_level=off
  --solver-arg=-o --solver-arg=bilevel_presolve_upper_level=off
  --solver-arg=-o --solver-arg=bilevel_derived_dual_bounds=off)

# bilevel_presolve_compl_dual_fixing (HPresolve dualFixing for columns outside every pair):
# synth_ulfix's leader columns XP, XQ sit in two leader rows each and in no
# follower row, so only the lock-based dual fixing can remove them (a
# single-row column would go through the singleton path instead).  The
# [compl-dualfix] counter proves it fired; the optimum is from
# reference_optima.txt.
beers_instance_test(beers_synth_ulfix_dualfix "synthetic/synth_ulfix" 30
  --require "non-member columns fixed by locks: 2$"
  ENVIRONMENT "BEERS_PRESOLVE_TIMING=1")
# The exemption's finite-bound guard: XF is decoupled and lock-free UPWARD
# but has no upper bound, so it must NOT be fixed (fixing it at +inf made
# neos-2746589-doon_0_100 "Primal infeasible or unbounded").  Only XP is.
# Mutation check: without the guard this instance reports exactly that.
beers_instance_test(beers_synth_dualfix_inf "synthetic/synth_dualfix_inf" 30
  --require "non-member columns fixed by locks: 1$"
  ENVIRONMENT "BEERS_PRESOLVE_TIMING=1")

# SD link-gate C1/C2 coverage: the one link is covered ONLY by the compl-
# substituted family C1 (open C_p x box, closed D_p y box, finite lambda
# corner), so the classic-only gate discards the whole -R block while the
# default gate keeps it.  The gate is the ROOT one (SdRootAggregate;
# the build-time gate is deleted).  The default arm exercises it AND the
# builder's C1 emission; the _classicgate arm (BEERS_SD_GATE_MIX=0) exercises
# the root's "skipped: link N has no overestimator" path.  BOTH must return
# 2.0 -- i.e. the C1 acceptance changes no optimum.  (Derivation:
# reference_optima.txt.)
beers_instance_test(beers_synth_gatemix "synthetic/synth_gatemix" 30)
beers_instance_test(beers_synth_gatemix_classicgate "synthetic/synth_gatemix" 30
  ENVIRONMENT "BEERS_SD_GATE_MIX=0")

# Gate budget row of the gated-network detector (issue #181; derivations
# in reference_optima.txt).  All four switch the strategy-value cuts on
# (bilevel_strategy_value_cuts is off by default).  _clean is the positive
# control: a budget row of gates only, detected, and the strategy-value
# cuts must fire.  _attract, _forced and _lb each put an idle column into
# the budget row that takes budget from the gates at a follower optimum
# (positive follower weight, forced up by a leader-coupled follower row,
# lower bound 1).  The detector must refuse those rows; before the fix each
# run returned a wrong Optimal (1, 1, 3 against 0, 0, 1), and the --forbid
# keeps a refused structure from passing through the cuts again.
beers_instance_test(beers_synth_gatebud_clean "synthetic/synth_gatebud_clean" 30
  --require-optimal --solver-arg=-V
  --solver-arg=-o --solver-arg=bilevel_strategy_value_cuts=on
  --require "[[]strat-cuts[]] root bound .* with [1-9][0-9]* cuts")
foreach(_gb attract forced lb)
  beers_instance_test(beers_synth_gatebud_${_gb} "synthetic/synth_gatebud_${_gb}" 30
    --require-optimal --solver-arg=-V
    --solver-arg=-o --solver-arg=bilevel_strategy_value_cuts=on
    --forbid "[[]strat-cuts[]] consensus structure")
endforeach()

# Unit test pinning the duality-fixing SIGN CONVENTION (the spec's #1 trap:
# the fork stores the follower objective dl in MAXIMIZE convention).  Plain
# assert-style binary; see TestLLPresolve.cpp for the case table.
beers_test_executable(beers-test-ll-presolve TestLLPresolve.cpp)
beers_test(
  NAME beers_unit_ll_presolve_signs
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_signs"
)
# Same binary, second case table: C1.e (LL rows with D_p == 0).  Separate
# ctest case so a failure names the RULE, not just the file -- and because
# this arm builds the KKT dual block, which the sign arm has no need for.
beers_test(
  NAME beers_unit_ll_presolve_emptyd
  COMMAND beers-test-ll-presolve --emptyd
            "${BEERS_INSTANCE_ROOT}/synthetic/synth_emptyd"
)
# C1.d dominated bounds: ub side, lb side, the slack / non-singleton /
# fixed-side controls, apply_dominated commits + dual-column arithmetic.
beers_test(
  NAME beers_unit_ll_presolve_domb
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_domb"
)
# C1.b forced-row '=' flip beside a dead row, incl. their model lambdas.
beers_test(
  NAME beers_unit_ll_presolve_forced
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_forced"
)
# The dual block C3 used to tighten in the front end: no front-end writer
# commits lambda_R1's ub (the FBBT is HPresolve's now) or clamps the
# fixed-side mu (fast0507 wrong-infeasible bug class); elastic gated off.
beers_test(
  NAME beers_unit_ll_presolve_c3
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_c3"
)
# ULPresolve: leader-row FBBT + pure-leader dominated-column fixing.
beers_test(
  NAME beers_unit_ul_presolve
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_ulpre"
)
# ULPresolve on integer leaders: the FBBT bound 2/11 of X2 is rounded to 1
# (and counted as fixed) only when the KKT model keeps the leader
# integrality; the lp-lp arm keeps 2/11 (issue #165).
beers_test(
  NAME beers_unit_ul_presolve_integer
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_intbound_fbbt"
)
# C1.b ub-side bound RELEASE: FBBT tightens Y1's ub below its declared
# bound (release + mu_ub pin), Y2's ub stays attainable (control); the
# bilevel_ll_dead_rows=off arm is the mutation check.
beers_test(
  NAME beers_unit_ll_presolve_release
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_release"
)
# C1.c elastic-chain flip + its relax-and-reverify loop: RF1 pins positive
# (mu_lb_S released) and flips to '=', control row RC is untouched; the
# bilevel_ll_elastic_chain=off arm is the mutation check.  (The verification loop's
# drop branch is documented non-constructible through the loader; see the
# run_c1c header in TestLLPresolve.cpp.)
beers_test(
  NAME beers_unit_ll_presolve_c1c
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_c1c"
)
