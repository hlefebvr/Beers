# Independent density42 completion audit

The complete seven-case, three-seed on/off experiment gives a promising
repeatability signal on this fixed cohort. Density solves 21/21 observations
against control's 20/21, gains OR7 at seed zero and loses no solves. Pooled
common-solved timing ratios are **0.892750 / 0.895643** at shifts 1/10,
with 16 faster and four slower observations. The benefit is concentrated in
the five OR cases and pb6; **sento1 regresses on all three seeds**. This
does not establish a family-wide benefit or support automatic activation.

Every outcome is retained in [the 42-row table](all-outcomes.md),
[paired group/per-instance metrics](paired-metrics.md), and
[the complete audit JSON](audit.json). All timings use the final main solver
clock, including preparation. Ratios below one are faster.

## Independent completion and soundness checks

All 42 raw logs contain a final main report and runner completion marker.
Their status, time, primal and dual bounds agree with both the evaluator
parser and the controller analysis. Every exit is correct: 41 optimal
exits (0) and one control time limit (3). No numerical, infeasible, missing
or failed outcome occurs. All six configurations match the frozen plan:
same immutable executable/private library, seven inputs, LP-LP, 300 seconds,
three jobs and one solver thread. Pin/input hashes are unchanged. All 36
actual-configuration known-objective preflights passed.

Each outcome passes both its stored native proof/feasible interval and its
independently obtained CPLEX interval: **84 reference checks, no flags**.
All 15 unordered pairs among each instance's six arm/seed outcomes pass
both primal/dual directions: **105 pairs, 210 directions, no flags**.
Checks use relative tolerance `1e-4`. Stored native intervals describe
tolerance-level proof/feasible brackets, not independent exact optima;
the independent CPLEX intervals are weak and time limited. Passing these
guards supplements the certificate tests rather than replacing them.

Each of the 21 enabled runs delivered exactly 15 finite cap rows with zero
auxiliary LPs, and each disabled run delivered zero. All **315 caps in the
timing logs** were independently recertified with exact rational arithmetic
over the frozen canonical packing data. Logged original-row/dual-column
mapping agrees with the independently bound pre-timing mechanism records;
every strict-high item load is bounded above by the printed enclosure and
strictly below its raw resource capacity. This includes all cases/seeds,
not just the 105 pre-timing mechanism certificates.

## Complete timing comparisons

The pooled unit is an instance/seed observation, not an independent new
instance. Gained/lost observations are excluded from common-solved means
and reported separately.

| Group | Seed | Control/density solved | Common | Shift 1 ratio | Shift 10 ratio | Faster/slower | Gained/lost |
|---|---:|---:|---:|---:|---:|---:|---:|
| all seven | 0 | 6/7 | 6 | 0.880670 | 0.883253 | 5/1 | 1/0 |
| all seven | 1 | 7/7 | 7 | 0.883098 | 0.888564 | 6/1 | 0/0 |
| all seven | 2 | 7/7 | 7 | 0.913080 | 0.913362 | 5/2 | 0/0 |
| all seven | pooled | 20/21 | 20 | 0.892750 | 0.895643 | 16/4 | 1/0 |
| fixed OR five | pooled | 14/15 | 14 | 0.841905 | 0.842174 | 13/1 | 1/0 |
| pb6/sento1 controls | pooled | 6/6 | 6 | 1.025091 | 1.049095 | 3/3 | 0/0 |

On all-seven common solved observations, shift-1 means are 122.102s for
control and 109.007s for density; shift-10 means are 124.845s and 111.816s.
The fixed five-OR subset improves at both shifts in each seed: shift-1
ratios 0.836777, 0.824716 and 0.863654. All five OR cases have a lower
common-solved mean across seeds. Their individual observations remain mixed:

| OR case | Observed ratio seed 0 | Seed 1 | Seed 2 | Common-solved shift 1 / 10 | Common seeds |
|---|---:|---:|---:|---:|---:|
| OR10 | 0.854869 | 0.789570 | 0.762122 | 0.801248 / 0.801172 | 3 |
| OR5 | 0.739022 | 0.722402 | **1.161400** | 0.852676 / 0.852283 | 3 |
| OR6 | 0.902562 | 0.702101 | 0.785415 | 0.792470 / 0.792329 | 3 |
| OR7 | 0.752867, censored control | 0.966711 | 0.736888 | 0.844029 / 0.844168 | 2 |
| OR9 | 0.859576 | 0.984877 | 0.938371 | 0.926158 / 0.926246 | 3 |

OR7 seed-zero density solves in 225.86s; control reaches 300s at a 0.0115%
gap. Its observed ratio uses the censored 300-second control limit and is
not an exact solved-runtime ratio. OR7 common-solved means use seeds one
and two only. OR5 seed two regresses from 126.27s to 146.65s, a 16.14%
increase, despite its other two seeds improving.

The two controls must remain separate as well as combined. pb6 improves
on every seed (25.69/32.51/26.80s to 21.47/22.75/23.19s), with common
ratios 0.796770 / 0.795940. sento1 worsens on every seed
(77.89/76.73/73.21s to 88.42/119.59/93.02s), with ratios
1.310095 / 1.310958. Thus the OR signal cannot justify a general default
without retaining this material regression.

## Trajectory and load limits

The first main root relaxation is unchanged to printed precision on every
case. There is no measured root-objective improvement claim. Logged density
preparation rounds to 0.00–0.01s. Tree/work changes are consistent with a
search-trajectory effect, not a uniform cost reduction: OR5 seed two uses
28.1% more nodes and 18.2% more LP iterations; sento1 uses more nodes and
LP iterations on every seed. OR9 is faster on all seeds while visiting more
nodes on all three, and its P-D integral worsens on seeds one and two.
Synthetic ticks also vary in direction and omit costs; they do not replace
solver-clock timings.

Load-at-start ranges are 1.40–4.09 for control and 1.51–4.29 for density;
end ranges are 1.51–4.15 and 1.88–4.39. Mean start loads are 2.799 and
2.717, mean end loads 3.123 and 3.121. All per-log values are retained.
These coarse load averages do not prove equal contention, nor explain away
the regressions. No solver/runner/build process was observed at the start
of this independent audit. Three seeds on seven selected instances provide
repeatability evidence, not formal statistical significance.

## Prospective confirmation

Before activation, freeze a new seed holdout using seeds 3/4/5, both arms,
the same pin and all seven cases, with the same limits/jobs/threads and
checks. Keep all cases, including sento1, and fix execution order before
observing outcomes. Require no soundness flags, complete delivery, report
every gained/lost solve, and assess whether both the OR-specific and whole
cohort speedup directions persist across held-out seeds. Do not change a
flag, case gate or source implementation in response to an intermediate
holdout result. Further seeds on these same cases test seed repeatability;
additional previously unseen instances would still be needed for a
family-level benefit claim. Any restricted automatic policy needs a
prospective structural justification rather than an instance-name whitelist.
The separately frozen seed-3/4/5 holdout has now started; its prospective
plan, controller and freeze hashes are retained under
[holdout preparation](../evidence/holdout-prospective/).
Its active logs were not read for this audit and no holdout result is used.

The controller finalized all six runs and tracked all 42 logs; completion
and finalization records are preserved under [completion](completion/).
The read-only reproduction script is
[audit_density_price_bound42.py](../../../scripts/audit_density_price_bound42.py).
It computes metrics independently and retains SHA-256 for every log and
parameter file. No build, solve, activation or default change was performed
for this audit.
