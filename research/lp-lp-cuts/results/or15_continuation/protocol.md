# Higher-resource follow-up protocol

Frozen solver source 3a4c263e6; Release build; all 187 hbs tests pass.
Five OR fifteen-resource instances, every case in every variant, seed 0:
control, uniform radial, optimized radial, uniform radial plus CGLP,
optimized radial plus uniform/weighted CGLP selection. 300 seconds total,
three jobs, one solver thread, configurations sequential. All other experimental
gates explicitly zero. Correctness preflight: six independent known objectives
for each actual configuration/seed, 66/66 passing. Gate-positive analytic
fixtures are included in the native suite.

New five-resource positives: complete six-case control/compact+primal paired
cohorts at seeds 1 and 2, same settings above, 60 second preparation ceiling,
work scale 10. Compact timings include the cached primal heuristic, and are
not a cut-only claim. New 29-resource positive: isolated one-job matched
control/radial repeats at seeds 1 and 2; compare those isolated repeats to
each other, not directly to the prior three-job seed-0 cohort.

Live baseline queried and saved in recorded-baseline.json. No recorded baseline
matches this frozen code with all research gates explicitly off, paired seeds,
and cohort contention. Matched off arms are therefore deliberate controls.
The OR15 seed-0 comparisons are selection/exploratory data; a resulting
portfolio requires independent seed validation. Preserve all regressions.
No builds or competing solves during this campaign. Pins include private
libraries, verified ldd, source/cache provenance, and per-phase hash checks.
Native cutoff CGLPs can add up to three original-leader optimality rows;
these preserve all solutions competitive with a guarded feasible upper bound.
New gates remain off by default pending measured performance.
