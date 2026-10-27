# Resource-core KKT floors: complete three-seed timing study

The plain-probe profile is negative against feature-off: both retain21/21
solves, but compensated Core3 is11.6% slower at shift1 and10.2% slower at
shift10. It is faster than the full-floor-only arm in aggregate, while both
profiles regress substantially on the two imkp models. Keep this source
default off. These results do not establish useful objective closure from
the compensated rows or justify automatic activation.

## Fixed experiment and independent checks

The completed study has63 logs and54 actual-configuration preflights:
feature-off, one full-resource weighted radial policy floor, and that floor
plus up to three compensated reduced-resource rows; all seven structurally
eligible models, paired seeds0/1/2,300s including preparation, jobs3 and one
solver thread. Arms run sequentially on frozen executable/library pin
`/home/tkleinert/bench-pins/lp-resource-core-2937d3f72`. There is no branch
or plunge-policy change, simultaneous-arm timing or post-outcome exclusion.

The independent standard-library audit reparses every raw main report and
resource-core diagnostic, checks exact plan/parameter/raw-environment
agreement, recomputes current pin-manifest and14 input-file hashes for each
phase, verifies all54 preflight successes, and checks each parsed result
against the recorded independent reference brackets and every paired primal/
proven-dual comparison. There are zero flags. Both generic integrity summaries
also report zero status/reference/all-pair flags. This is consistency evidence,
not a new proof of the cuts. No builds, solver calls, dashboard changes or
heavy computation were performed for this audit during the later experiment.

## Pooled end-to-end results

A ratio below one means the candidate is faster. Common-solved shifted means
exclude the reported uniquely solved/lost case.

| Candidate / reference | Solves | Common pairs | Faster / slower | Shift1 ratio | Shift10 ratio |
|---|---:|---:|---:|---:|---:|
| Full-floor / off |20 /21|20|7 /13|1.205510|1.187551|
| Core3 / off |21 /21|21|7 /14|1.115792|1.102439|
| Core3 / full-floor |21 /20|20|10 /10|0.932271|0.934767|

The full-floor arm loses seed0 `OR30x100-0.50_7.dat-50` at300s; both off and
Core3 solve it. No other solve is gained or lost. All-pair300s-capped ratios
are respectively1.194844/1.177448,1.115792/1.102439, and0.933839/0.936295
at shifts1/10. Capping does not remove the solve-count distinction.

| Seed | Full-floor / off, shift1 /10 | Core3 / off, shift1 /10 | Core3 / full-floor, shift1 /10 |
|---:|---:|---:|---:|
|0|1.246902 /1.230080|1.226160 /1.204760|1.023374 /1.018402|
|1|1.169081 /1.153535|1.043149 /1.038272|0.892281 /0.900078|
|2|1.207711 /1.187031|1.086085 /1.071306|0.899292 /0.902509|

Core3/full-floor is slower on the common solved set in seed0 and faster in
seeds1/2; there is no uniformly favorable incremental result. For `_5`, the
full-floor arm is faster than off on all three seeds, and Core3 is faster
on two seeds but slower on seed2. Its pooled Core3/full-floor ratio is
1.003371, so the added core rows do not explain that model's aggregate gain.
Core3 `_7` has two favorable seeds and one regression. Core3 is slower than
off on every seed of both imkp models: pooled shift1 ratios1.697637 for
`pb6.dat-50` and1.482216 for `sento1.dat-50`. Those results remain in every
aggregate and preclude a broad automatic-class benefit claim.

## Every model and seed

Times are the final main Timing reports; all preparation is included.

| Seed | Instance | Off s | Full-floor s | Core3 s |
|---:|---|---:|---:|---:|
|0|OR30x100-0.50_10.dat-50|142.68|137.67|142.63|
|0|OR30x100-0.50_5.dat-50|143.92|115.21|124.42|
|0|OR30x100-0.50_6.dat-50|160.06|213.78|192.37|
|0|OR30x100-0.50_7.dat-50|299.61|300.00 TL|289.67|
|0|OR30x100-0.50_9.dat-50|195.34|242.50|196.26|
|0|pb6.dat-50|25.65|48.52|63.22|
|0|sento1.dat-50|77.95|122.36|132.88|
|1|OR30x100-0.50_10.dat-50|152.51|154.03|176.07|
|1|OR30x100-0.50_5.dat-50|228.03|182.50|148.40|
|1|OR30x100-0.50_6.dat-50|200.58|206.19|194.04|
|1|OR30x100-0.50_7.dat-50|277.77|263.06|293.05|
|1|OR30x100-0.50_9.dat-50|197.42|205.53|227.61|
|1|pb6.dat-50|32.44|62.38|37.84|
|1|sento1.dat-50|76.88|147.49|100.65|
|2|OR30x100-0.50_10.dat-50|166.95|130.68|144.63|
|2|OR30x100-0.50_5.dat-50|126.41|112.97|130.01|
|2|OR30x100-0.50_6.dat-50|178.76|175.88|180.88|
|2|OR30x100-0.50_7.dat-50|298.11|298.42|187.94|
|2|OR30x100-0.50_9.dat-50|196.15|259.01|251.32|
|2|pb6.dat-50|26.73|72.72|45.45|
|2|sento1.dat-50|72.94|112.30|106.41|

## First-floor pairing and attribution

All21 full-floor/Core3 pairs have matching PRINTED `full_floor`, matching
full-policy trial counts and matching full-policy LP counts. The audit found
no printed first-floor mismatch, contrary to a possible concern based solely
on the fixed3s ceiling. The same printed floor also recurs across all three
seeds of each model. However,11/21 pairs differ in reported full-policy
simplex iterations. The source can stop weighted trials at the wall ceiling,
and these historical logs print only about six significant digits. Thus
matching printed floors cannot establish bitwise equality of the actual
installed floor rows. Do not call the initial certificates exactly identical
or attribute the Core3/full-floor timing difference solely to the new rows.

| Instance | Printed full floor in both arms, all seeds | Full trials | Full LPs |
|---|---:|---:|---:|
|OR30x100-0.50_10.dat-50|24543.1|6|22|
|OR30x100-0.50_5.dat-50|24048.2|3|19|
|OR30x100-0.50_6.dat-50|24448.6|8|24|
|OR30x100-0.50_7.dat-50|24253.4|6|22|
|OR30x100-0.50_9.dat-50|25121.1|8|24|
|pb6.dat-50|560.836|7|23|
|sento1.dat-50|989.675|8|24|

All mismatching logged-prefix fields are `full_policy_iterations`; no trial
or LP-count mismatch occurs. The complete differences are:

| Seed / case | Full-only iterations | Core-arm full iterations |
|---|---:|---:|
|0 / OR30x100-0.50_10.dat-50|6480|6479|
|0 / OR30x100-0.50_5.dat-50|4988|5013|
|0 / pb6.dat-50|9524|9512|
|1 / OR30x100-0.50_5.dat-50|4890|4951|
|1 / OR30x100-0.50_7.dat-50|7436|7435|
|1 / OR30x100-0.50_9.dat-50|7014|7017|
|1 / pb6.dat-50|9524|9498|
|1 / sento1.dat-50|6402|6403|
|2 / OR30x100-0.50_5.dat-50|4939|4945|
|2 / pb6.dat-50|9498|9467|
|2 / sento1.dat-50|6402|6403|

Ten pairs match all four logged first-floor fields. Eleven differ by between
−31 and+61 iterations in the Core3 arm's full-policy prefix. These are logged
work differences rather than proof of a changed floor. A later experiment
with an explicitly uniform full floor and round-trip-precision diagnostics
provides a cleaner attribution control; it is a different experiment and
its results must not be merged into this study.

## Actual rows, charged effort and plain-probe strength

Every full-floor arm adds one global full-resource objective row and no
core/probe rows. Every Core3 arm adds that row plus three compensated KKT
rows:21 full rows and63 core rows over the21 Core3 cases. No binder refusal
or inactive case occurs. Every Core3 log reports four successful plain
original-KKT LP probes, including its final capture, and41 consumption LPs.
Policy LP counts range50–55; charged direct simplex iterations range
10056–17994. All remain within the recorded200-solve/200000-iteration
allowances. `signed_penalties=0` and `inflated_tiny=0` in every measured
Core3 case; those paths have no runtime evidence in this study.

Full-floor preparation spans2.24897–3.00240s; Core3 preparation spans
2.38414–3.50348s. The separately printed Preparation phase matches each
producer duration at its report precision, and total Timing includes it.
None reaches the shared10s preparation ceiling. The first full policy has
its separate fixed3s maximum and up to eight weighted trials; completed
trial counts range3–8.

Every Core3 case has identical first/last plain-probe objective at LOGGED
precision, equal to its printed full floor. Large represented row violations
(107.491–3027.53 on the last inserted row) and a larger reduced-core guarantee
therefore do not demonstrate objective improvement. The reduced-core value
is conditional on omitted-resource price penalties; it is never an
unconditional bound on the full follower problem.

The plain KKT probe can adjust resource and lower-bound duals while leaving
its primal point unchanged when the required dual ray is permitted by
actual bounds. All measured penalties are nonnegative, consistent with this
explanation. It is a structural diagnosis, not an assertion that a ray was
individually certified on every target. These plain-probe values are also
NOT main native root or root-done bounds: native strong-duality aggregation
and other processing differ. Timing/tree changes show an effect on search,
but do not by themselves establish stronger main root bounds.

## Replay and evidence

```bash
python3 research/lp-lp-cuts/scripts/audit_resource_core_campaign.py
```

The audit writes `results/resource_core_all_seeds/independent-pooled-audit.json`,
`all-cases.tsv` and `full-floor-pairing.json`. They retain every seed/model/arm,
raw log hashes and paths, complete parsed diagnostics, reference brackets,
per-phase integrity/preflight checks, independently recomputed pooled and
per-seed timing ratios, and each first-floor pairing. The original
`high7_resource_core` and `high7_resource_core_repeat` plan/artifact directories
and all authorized evaluation raw logs remain intact. No new timing or
publication-novelty claim follows from this audit.
