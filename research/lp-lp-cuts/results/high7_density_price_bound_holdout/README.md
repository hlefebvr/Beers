# Density seed holdout and complete six-seed result

The prospectively frozen seeds 3/4/5 confirm useful density-bound behavior
on the fixed five-OR cohort. All seven cases and both arms are retained:
the holdout gains three OR7 solves and loses none. Across the original and
held-out seeds, density solves **42/42 versus control's 38/42**. The fixed
OR subset improves in every seed at both timing shifts. This is repeatable
value on these measured cases, with a persistent sento1 regression; it is
not independent-instance or family-wide validation.

The pin is the same immutable `abb23f8bd` executable/private library used
for the initial seeds. Both arms use LP-LP, a 300-second limit including
preparation, three jobs and one solver thread. The holdout source predates
the separate automatic-activation implementation; these runs measure the
explicit density on/off flag, not a new default.

## Independent checks

All 42 holdout raw final reports and runner markers are complete. Status,
solver time, primal and dual bounds agree with the evaluator and controller.
Control has 18 optimal results and three time limits; density has 21 optimal
results. Every exit is correct, and there are no numerical failures,
infeasibilities, missing reports or omitted cases. All six configurations,
input hashes and executable/library hashes match the frozen plan. All 36
actual-configuration known-objective preflights pass.

The independent holdout audit passes 84 native/CPLEX reference checks,
105 cross-outcome pair checks (210 directions), and exact recertification
of all 315 density caps logged by the 21 enabled runs. Every enabled log
has 15 cap rows and zero auxiliary LPs; disabled logs have zero rows.
Mappings agree with the pre-timing independently bound mechanism records,
and exact canonical high-item loads remain strictly below resource capacity.

The combined audit includes all 84 outcomes, 12 configurations and six
seeds: **168 reference checks, 462 outcome pairs, 924 directions, 630
logged-cap certificates, zero flags**. Stored native references are proof/
feasible brackets at solver tolerance, not independent exact optima. The
independent CPLEX brackets are time limited and often weak. Bound guards
use relative tolerance `1e-4`; these guards supplement certificate tests.

## Timing and gained solves

Ratios are density/control shifted geometric means on the stated common
solved set; below one is faster. Pooled observations repeat seven cases,
not independent new instances. Gained solves are excluded from timing
means and retained separately.

| Cohort | Seeds | Control/density solved | Common | Shift 1 | Shift 10 | Faster/slower | Gained/lost |
|---|---|---:|---:|---:|---:|---:|---:|
| all seven | initial 0/1/2 | 20/21 | 20 | 0.892750 | 0.895643 | 16/4 | 1/0 |
| all seven | holdout 3/4/5 | 18/21 | 18 | 0.811649 | 0.814286 | 15/3 | 3/0 |
| all seven | all six | 38/42 | 38 | 0.853395 | 0.856367 | 31/7 | 4/0 |
| fixed OR five | initial | 14/15 | 14 | 0.841905 | 0.842174 | 13/1 | 1/0 |
| fixed OR five | holdout | 12/15 | 12 | 0.762443 | 0.762571 | 11/1 | 3/0 |
| fixed OR five | all six | 26/30 | 26 | 0.804270 | 0.804636 | 24/2 | 4/0 |
| pb6/sento1 controls | initial | 6/6 | 6 | 1.025091 | 1.049095 | 3/3 | 0/0 |
| pb6/sento1 controls | holdout | 6/6 | 6 | 0.920481 | 0.936484 | 4/2 | 0/0 |
| pb6/sento1 controls | all six | 12/12 | 12 | 0.971360 | 0.991032 | 7/5 | 0/0 |

Holdout all-seven ratios at shifts 1/10 are 0.879874/0.884561 on seed 3,
0.700678/0.702612 on seed 4 and 0.867361/0.869436 on seed 5. The fixed
OR-five ratios are 0.834377/0.834502, 0.624934/0.625016 and
0.850138/0.851378 respectively. The whole-cohort and OR timing directions
therefore persist in all six seeds, rather than depending on the original
seed-zero gain.

All gained solves are `OR30x100-0.50_7.dat-50`: seed 0 initially and seeds
3/4/5 in the holdout. Holdout control reaches 300 seconds on all three;
density solves in 250.95, 225.89 and 240.69 seconds. These controls are
censored, so their measured-time ratios are descriptive and not exact
solved-runtime ratios. OR7's common-solved means use only seeds 1 and 2.

## Every case and regression

| Case | Observed ratios seeds 0/1/2 | Observed ratios seeds 3/4/5 | Common-solved shift 1 / 10 | Common seeds |
|---|---|---|---|---:|
| OR10 | 0.855 / 0.790 / 0.762 | 0.813 / 0.478 / 0.819 | 0.739607 / 0.738820 | 6 |
| OR5 | 0.739 / 0.722 / **1.161** | 0.846 / 0.633 / 0.776 | 0.797809 / 0.798072 | 6 |
| OR6 | 0.903 / 0.702 / 0.785 | 0.863 / 0.767 / 0.803 | 0.801126 / 0.801069 | 6 |
| OR7 | 0.753* / 0.967 / 0.737 | 0.837* / 0.753* / 0.802* | 0.844029 / 0.844168 | 2 |
| OR9 | 0.860 / 0.985 / 0.938 | 0.816 / 0.657 / **1.023** | 0.870722 / 0.870705 | 6 |
| pb6 | 0.836 / 0.700 / 0.865 | 0.746 / 0.720 / 0.879 | 0.787631 / 0.787287 | 6 |
| sento1 | **1.135 / 1.559 / 1.271** | **1.277 / 1.074** / 0.926 | **1.191079 / 1.191713** | 6 |

An asterisk marks a censored control. Every OR case has a lower
common-solved mean, but OR5 seed 2 and OR9 seed 5 regress. pb6 improves
in all six seeds. sento1 is slower in five of six and averages about 19.1%
slower, despite improving on holdout seed 5. Its combined loss must remain
visible when reporting the OR benefit; no instance-name exclusion is used.

## Trajectory, load and interpretation

First main root relaxation values remain identical to printed precision on
every case. No root-objective improvement is claimed. Tree/work changes
vary with the seed: OR10 seed 4 falls from 258.22s/378668 nodes to
123.49s/204975 nodes, while OR9 seed 5 rises from 198.34s/338539 nodes
to 202.91s/390790 nodes. All node, LP-iteration, tick and load records are
retained, including trajectories that do not support a speedup.

Holdout start-load ranges are 1.08–3.37 for control and 1.31–3.71 for
density; end ranges are 1.31–3.47 and 1.64–3.77. Mean start/end loads
are 2.405/2.844 and 2.540/2.966. These coarse averages do not prove
equal contention, and the favorable ratios do not simply coincide with
uniformly lower density load. Seed 4 has large baseline trajectory changes;
the smaller gains on the other seeds and both explicit regressions are
retained rather than discarding that spread.

The same-case seed holdout supports repeatable OR value and useful pb6
behavior. It does not establish a universal performance improvement or a
safe structural way to avoid sento1's loss. Automatic activation and its
final validation/capture evidence are separate from this explicit on/off
experiment. The [final automatic checkpoint](final_auto/README.md) now
records all 250 bilevel tests passing and exact identity of 105 default and
105 forced caps with the timing pin, with off emitting zero rows. Those
short captures establish delivery identity, not a new automatic-build
runtime measurement. No source/default change or new solver run was
performed by this independent audit.

## Complete artifacts

The [42 holdout outcomes](audit/all-outcomes.md),
[holdout metrics](audit/paired-metrics.md),
[independent holdout JSON](audit/audit.json),
[all-six-seed per-case table](combined_audit/all-case-seed-outcomes.md),
[all paired/subgroup metrics](combined_audit/all-paired-metrics.md) and
[combined audit JSON](combined_audit/combined-audit.json) retain all data.
The original [initial audit](../high7_density_price_bound/audit/README.md)
and prospective freeze remain unchanged. The controller finalized all six
holdout runs and tracked all 42 logs; completion records are under
[completion](audit/completion/). Controller artifact hashes are retained in
[the manifest](audit/controller-artifact-sha256.json).

Read-only reproduction uses
[audit_density_price_bound_holdout42.py](../../scripts/audit_density_price_bound_holdout42.py)
and [combine_density_price_bound84.py](../../scripts/combine_density_price_bound84.py).
All files for this report were prepared untracked during the automatic
build source freeze; committing waited for the automatic pin seal.
