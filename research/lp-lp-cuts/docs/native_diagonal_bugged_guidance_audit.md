# Native diagonal BUGGED-GUIDANCE campaign and hybrid screen audit

The completed 63-log experiment measures **BUGGED-GUIDANCE**, not the intended
best diagonal control. Keep every measurement and its original name. Its
small pooled one-row timing move is not evidence for the intended algorithm;
the three-row arm loses two solves. The separate seven-point hybrid screen
has **zero strict gains over the entire diagonal upper**, despite seven
separated private points and seven gains over the inherited uniform floor.
Neither result establishes a new cut family or a broad runtime gain.

## Pinned guidance bug and validity boundary

All nine runs use immutable source
`a0ac0b2a41a9b1bcce428b83f7d486f742700db1` and pin
`/home/tkleinert/bench-pins/lp-native-diagonal-policy-a0ac0b2a4`.
At this source, `native_packing_policy_cuts.cpp` constructs a rowwise matrix
with `start_.push_back(0)`. The `HighsSparseMatrix` constructor calls `clear`,
which already initializes `start_` to `{0}`. The second zero shifts matrix
vectors: row zero is empty; row `r>=1` receives original resource `r-1` with
capacity `b[r]`; the final original resource vector lies beyond the first
`num_row` vectors. Thus guidance does not solve the declared resource LP.
Do not attribute any measured effect to optimal diagonal policies.

The guidance solution is not a validity premise. `certify_policy` computes
outward resource loads against the original raw resource data, scales down
if necessary, rounds represented policy coordinates down, and rechecks every
original resource. Coefficients are then rounded below `p_i*q_i`, with safe
publication rounding/omission handling. For `F>=0`, `0<=q<=1`, `Fq<=b`, the
response `q*(1-x_partner)` is follower-feasible. The reported bug changes
policy choice/strength, while that independently checked feasible-response
argument still applies. This audit checks pinned source and logs; campaign
logs do not contain every represented `q/c` payload, so it does not claim
exact rational replay of all 84 emitted campaign rows.

## Integrity and timing

The standard-library [audit script](../scripts/audit_native_diagonal_bugged_guidance.py)
re-reads all 63 raw final reports and 54 raw preflight reports. It verifies
exact expected coverage, runner completion markers, status/exit consistency,
solver `Timing` clocks (no runner-wall fallbacks), all requested environments,
seeds, 300-second limits, three jobs, one solver thread, immutable executable
and library hashes, the pin's source hashes against its recorded git commit,
and all 14 raw input files in both phases. It also checks finalized-run
markers and comparisons against the recorded reference intervals and every
matched arm's final bounds. There are no status/reference/pairwise flags.
These internal checks are not an independent proof of all solver optima.
The campaign finalizers report all nine runs/63 logs tracked and live history
preserved. This audit launches no LP, native solve, capture, build or benchmark.

The cohort is the frozen seven cases below; all cases and seeds zero, one and
two remain in the analysis. Solved counts are 21/21 off, 21/21 one-row and
19/21 three-row. No solves are gained. Three-row loses
`OR30x100-0.50_7.dat-50` at seeds zero and one. Their final primal/dual/gap
are `27127.102853 / 26951.4886613 / 0.647%` and
`27127.102853 / 27118.2799824 / 0.0325%` at 300 seconds.

Candidate/base shifted-geometric-mean ratios use each pair's common solved
set; values below one are faster. The pooled denominator is 21 for one/off
and 19 for comparisons involving three-row. These repeated model/seed pairs
are not 21 independent instances.

| Comparison | Common solved | Shift 1 | Shift 10 | Faster/slower |
|---|---:|---:|---:|---:|
| one/off, seed 0 | 7 | 1.064483 | 1.064176 | 2/5 |
| one/off, seed 1 | 7 | 0.888841 | 0.892236 | 6/1 |
| one/off, seed 2 | 7 | 0.989134 | 0.986301 | 5/2 |
| one/off, pooled | 21 | 0.978141 | 0.978278 | 13/8 |
| three/off, seed 0 | 6 | 1.162772 | 1.157963 | 2/4 |
| three/off, seed 1 | 6 | 0.979500 | 0.976795 | 3/3 |
| three/off, seed 2 | 7 | 0.984044 | 0.989532 | 3/4 |
| three/off, pooled | 19 | 1.035754 | 1.035401 | 8/11 |
| three/one, pooled | 19 | 1.063875 | 1.063606 | 5/14 |

Including every paired time capped at 300 seconds gives pooled three/off
ratios `1.036464/1.036111` and three/one `1.059627/1.059117`. This descriptive
capped comparison does not replace common-solved statistics or lost solves.
The opposite seed-zero/one one-row movements, large off-arm spread on OR_5,
all listed regressions, selected cohort and guidance bug prevent a broad
positive timing claim. Recorded load-start spans 1.17–3.88 and load-end
1.33–4.06; load averages alone cannot establish absence of contention.

Every entry below is **off / one-row / three-row solver seconds**. This table
retains slower cases and timeouts rather than selecting favorable outcomes.

| Instance | Seed 0 | Seed 1 | Seed 2 |
|---|---|---|---|
| OR30x100-0.50_10.dat-50 | 142.41 / 145.36 / 139.65 | 153.23 / 146.03 / 146.59 | 167.13 / 139.71 / 140.29 |
| OR30x100-0.50_5.dat-50 | 140.88 / 145.98 / 128.36 | 228.42 / 144.52 / 189.30 | 125.74 / 123.22 / 147.83 |
| OR30x100-0.50_6.dat-50 | 159.42 / 176.80 / 206.58 | 198.15 / 177.46 / 175.19 | 179.05 / 177.67 / 182.33 |
| OR30x100-0.50_7.dat-50 | 298.52 / 289.75 / 300.00 timeout | 276.99 / 298.29 / 300.00 timeout | 297.61 / 296.55 / 287.56 |
| OR30x100-0.50_9.dat-50 | 195.07 / 217.51 / 225.76 | 198.70 / 195.72 / 214.36 | 195.51 / 194.75 / 200.39 |
| pb6.dat-50 | 25.75 / 25.68 / 30.57 | 32.40 / 27.24 / 33.79 | 26.76 / 29.14 / 21.53 |
| sento1.dat-50 | 77.90 / 95.31 / 121.49 | 76.49 / 69.34 / 85.84 | 72.40 / 76.56 / 80.28 |

## Root mechanism and preparation

All 21 one-row logs publish exactly one row and run one guidance LP plus two
native captures. All 21 three-row logs publish exactly three rows and run
three guidance LPs plus four captures. Thus 21 and 63 rows are retained.
Every active case matches the strict binder and reports a final capture;
all guidance iteration and preparation caps pass. Rounded preparation costs
span 0.02–0.07 seconds for one-row and 0.04–0.14 for three-row.

Across all 42 active logs, the largest absolute change between first and
final **private** native FIRST objectives is `3.94357e-9`; these are flat to
useful precision despite positive source-point cut violation. A violated
row can remove one LP optimizer while leaving the optimal objective flat.
These observations belong to private auxiliary captures. They are not main
rootdone values. The original main root relaxation prints the same level
across all arms. Main post-separation/rootdone bounds agree at logged
precision except OR_9: one-row seed zero is 10.85521 above its off value;
three-row seed one is 10.85521 below its off value. The root table has limited
printed precision and native preparation can alter subsequent separation.
No consistent main-root bound improvement follows. All raw private objectives,
printed main root objectives, final bounds, nodes and preparation timings are
in [all-cases.tsv](../results/native_diagonal_bugged_guidance_audit/all-cases.tsv).

## Separate frozen hybrid clipped-policy screen

The [screen](../results/hybrid-clipped-policy-screen.json) completed exactly
seven LPs, one per case, after the timing completion marker, with no retries
or replacement coordinates. All seven LP statuses are optimal; all seven
outcomes produce certified, separated original-space rows. No inactive,
refused, time-limited or unattempted case occurs. Recorded total elapsed time
is 1.791729 seconds; per-case times are 0.085860–0.423317 seconds with no
10-second overrun. There are 50 branches in total (six cases with eight,
pb6 with two), all retained even when inactive at the source point.

The frozen q/coordinate selections match the plan and source-record hashes.
All source/input hashes are unchanged. The official `python3 -S --replay`
passes seven exact results with zero LP calls. The independent audit also
reconstructs q feasibility, the deterministic exact gain ranking, every
branch lower bound and safe intercept, binary coefficients, original-space
mapping/RHS weakening, exact stored-point demand and violation, and the
weak-dual upper for the **entire** feasible diagonal family. It checks the
inherited uniform producer log hashes and conservative printed intervals.
Raw model binding is independently rechecked by the official replay's exact
readers; this audit does not substitute numerical LP status for proof.

| Instance | Frozen clipped coordinates | Required profit | Published violation | Demand minus entire diagonal upper | Demand minus uniform interval upper |
|---|---|---:|---:|---:|---:|
| OR30x100-0.50_10.dat-50 | y11,y94,y55 | 33139.436827 | 15283.841549 | -1.77e-12 | 9468.436827 |
| OR30x100-0.50_5.dat-50 | y96,y47,y62 | 33615.675003 | 15185.730691 | -6.03e-12 | 9567.375003 |
| OR30x100-0.50_6.dat-50 | y97,y12,y21 | 32980.831115 | 15354.992821 | -1.89e-12 | 9989.631115 |
| OR30x100-0.50_7.dat-50 | y70,y6,y82 | 33680.477879 | 15661.933146 | -1.03e-12 | 10304.177879 |
| OR30x100-0.50_9.dat-50 | y18,y43,y99 | 34066.448430 | 15784.482773 | -4.63e-12 | 10510.848430 |
| pb6.dat-50 | y2 | 773.136080 | 245.027502 | -1.40e-13 | 494.980080 |
| sento1.dat-50 | y17,y24,y43 | 1435.700689 | 544.162465 | -4.15e-13 | 907.551689 |

The exact strict-gain count over the diagonal dual upper is **0/7**, also
0/7 at the predeclared `1e-6` threshold; uniform gains are 7/7 at that threshold.
The entire diagonal certificate has a retained nonzero primal/dual gap, so
being below its upper does not prove formal diagonal dominance. It provides
no certified evidence of strength beyond that family. Budget multipliers
are all zero on six cases; sento has two nonzero multipliers, without a strict
gain over the diagonal upper. The inherited uniform interval is a conservative
interpretation of a rounded earlier log, not a new exact uniform certificate.

These are the explicitly declared **PRIVATE BUILD+SD PROFILE**, with tiny
point residuals retained; no untouched-facade equivalence, full-KKT
nonimplication witness, main root gain or runtime result is established by
the hybrid screen. Fixed q, at most three clipped coordinates and bounded v
make this a restricted negative screen, not a rejection of every clipped or
affine policy. Its comparator result is separate from the native campaign's
guidance-matrix bug.

Reproduce without numerical solves:

```
python3 -S research/lp-lp-cuts/scripts/audit_native_diagonal_bugged_guidance.py
python3 -S research/lp-lp-cuts/scripts/prototype_hybrid_clipped_policy.py \
  --replay research/lp-lp-cuts/results/hybrid-clipped-policy-screen.json
```

The full [machine-readable audit](../results/native_diagonal_bugged_guidance_audit/audit.json)
and [official zero-LP replay result](../results/native_diagonal_bugged_guidance_audit/hybrid-stdlib-replay.json)
preserve hashes, per-case proof comparisons and every measured outcome.
