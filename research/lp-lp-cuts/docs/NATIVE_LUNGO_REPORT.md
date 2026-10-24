# Native LUNGO cut measurements

The critical-price objective-bound cut gives a repeated practical gain on all
30 LUNGO knapsack instances. It specializes a known exact continuous bilevel
knapsack algorithm; this is not a claim of a new mathematical cut theorem.
Its multi-leader-budget extension additionally gives a repeated3.57x
speedup on all13 eligible LUNGO OR models. The earlier diagonal
packing-policy/exchange screen was negative.

## Critical-price cut: matched all-30 cohort

All 30 members were selected by structure before observing price-cut timings.
Both arms use the same immutable executable and shared-library pin from
`b8a4a7414`, 300 seconds, jobs 3, one solver thread; seeds 0,1,2 are paired.
Configurations run sequentially, with all other new cut gates off. No builds,
model scans or exploratory solves overlapped these measurements. Input and
binary/library hashes were verified unchanged afterward.

| Seed | Solved off/on | Common sgm(1), off→on seconds | On/off ratio | Common sgm(10), off→on seconds | On/off ratio |
|---:|---:|---:|---:|---:|---:|
| 0 | 30/30 | 4.4075 → 0.1376 | 0.0312 | 4.8865 → 0.1380 | 0.0282 |
| 1 | 30/30 | 4.5073 → 0.1716 | 0.0381 | 5.0303 → 0.1848 | 0.0367 |
| 2 | 30/30 | 4.5262 → 0.1657 | 0.0366 | 5.0253 → 0.1743 | 0.0347 |

Every candidate run installs exactly one objective row. All 90 paired instance
comparisons are faster; there are no gained/lost solves because every run
solves all 30. The shift 1 speedup is26.3–32.0x and shift 10 speedup27.2–35.4x.
These are practical repeated effects on this structural cohort, not a formal
population-wide statistical claim or a claim about all 264 LUNGO instances.

An independent Python implementation uses exact integer gains and Fraction
arithmetic, enumerates true rational prices, and verifies exact leader and
follower witnesses. It certifies all 30 optima and audits all 180 native logs
within the solver relative-gap tolerance, with zero flags. The native C++
implementation uses outward interval bounds, never the verification helper.

The automatic single-budget activation passed 151 registered hbs tests. Eight
actual CLI cases covered on/off/unset gates and nonmatching-model refusal in both
LP–LP and MIP–LP modes; the bound remains valid rather than necessarily
exact for integer leaders. Cut coefficients use original primal indices and
preserve target integer types and complementarity annotations.

### Per-instance median time over three seeds

| Instance | Off seconds | Cut seconds | Median paired speedup |
|---|---:|---:|---:|
| interKP-300-100-4-1 | 1.62 | 0.07 | 23.1x |
| interKP-300-100-4-2 | 4.82 | 0.06 | 80.3x |
| interKP-400-100-1-2 | 1.89 | 1.19 | 1.5x |
| interKP-400-100-2-2 | 11.15 | 0.13 | 85.8x |
| interKP-400-100-3-1 | 4.66 | 0.11 | 42.4x |
| interKP-400-100-3-2 | 2.14 | 0.12 | 17.8x |
| interKP-400-100-4-1 | 2.77 | 0.10 | 25.9x |
| interKP-400-100-4-3 | 1.62 | 0.12 | 13.5x |
| interKP-400-100-5-1 | 4.45 | 0.11 | 40.5x |
| interKP-400-100-5-2 | 2.15 | 0.12 | 17.9x |
| interKP-400-100-8-1 | 8.38 | 0.14 | 59.9x |
| interKP-400-100-8-2 | 2.17 | 0.12 | 18.1x |
| interKP-500-100-1-1 | 2.30 | 0.16 | 14.4x |
| interKP-500-100-1-2 | 2.54 | 0.16 | 15.6x |
| interKP-500-100-1-3 | 2.79 | 0.17 | 16.4x |
| interKP-500-100-1-4 | 2.81 | 0.18 | 15.6x |
| interKP-500-100-2-1 | 4.63 | 0.15 | 30.1x |
| interKP-500-100-2-2 | 21.05 | 0.19 | 113.1x |
| interKP-500-100-2-3 | 11.86 | 0.20 | 59.3x |
| interKP-500-100-3-1 | 7.01 | 0.14 | 46.7x |
| interKP-500-100-3-2 | 4.03 | 0.16 | 25.2x |
| interKP-500-100-3-3 | 2.84 | 0.17 | 16.7x |
| interKP-500-100-4-1 | 4.97 | 0.14 | 35.5x |
| interKP-500-100-4-2 | 10.95 | 0.15 | 73.0x |
| interKP-500-100-4-3 | 2.84 | 0.12 | 23.3x |
| interKP-500-100-5-1 | 4.92 | 0.14 | 34.0x |
| interKP-500-100-5-2 | 8.64 | 0.16 | 54.0x |
| interKP-500-100-5-3 | 6.96 | 0.16 | 43.0x |
| interKP-500-100-8-1 | 5.84 | 0.14 | 41.7x |
| interKP-500-100-8-2 | 4.12 | 0.15 | 27.5x |

Full analyses, exact certificates, references and hash manifests are in
[results/native_lungo/critical_price](../results/native_lungo/critical_price).
Raw benchmark logs/params/provenance are recorded on the evaluation branch
[docs/lp-response-results](https://github.com/thkleinert/highs-bilevel-evaluation/pull/4).

The critical-price family now runs automatically when its strict coefficient
detector matches, before bilevel presolve. No user flag or family name is
needed. `HBS_CRITICAL_PRICE_BOUND=0` disables it for controls. Nonmatching
instances do not copy raw data for this family or invoke its bound routine.
The detector refuses nonzero-sum objectives, extra resources/couplings, and
unsupported bounds. Other new cut families remain default-off. The paired
measurements above used explicit on/off gates; changing the default does not
change the measured bound computation.

### Single-budget meaning and original applicability

For the follower `max p'y` under `a'y <= B` and `0 <= y <= 1-x`, and the
leader `min p'y` under `w'x <= A`, `0 <= x <= 1`, the installed row is
`p'y >= L`. In exact arithmetic the special-class optimum is

```
min over lambda in {0, p_i/a_i}:
    B*lambda + min over feasible x: sum_i max(0,p_i-lambda*a_i)*(1-x_i).
```

The inner minimization is a continuous knapsack. The implementation certifies
a lower bound for every critical price using its dual and outward rounding,
then takes the minimum. This is essentially a specialized solution method
for this tractable class expressed as one objective-bound row. It does not
produce a general-purpose follower-feasibility inequality or an incumbent.
The root row is global and remains in force at all descendant nodes.

| Family | Current applicability and evidence |
|---|---|
| LUNGO interKP | All 30 pass the coefficient detector; all 90 paired comparisons improve. |
| LUNGO OR | Native detector refuses all 35: 22 have multiple follower resources; 13 instead have one follower resource and 4, 9 or 29 leader budgets. No price-cut speedup is claimed. |
| LUNGO inter-kp / cclw | Native detector admits K5010W02.KNP, K5010W03.KNP, interdiction50-3 and interdiction55-3; runtime benefit has not been measured here. |
| Tested pb6.dat-0 / sento1.dat-0 | Each has 29 follower resource rows, so the detector refuses. |
| Other structures | No demonstrated benefit from this price family; strict detection refuses unsupported forms. |

Multiple follower resources require vector prices. Sampling a few such prices
does not establish this lower certificate. The 13 OR models with one follower
resource could instead retain scalar price enumeration and solve an inner
leader LP with several budgets; that extension is now implemented; validation and timing are recorded below.

Before the multi-budget extension below, a read-only scan of 69 LUNGO
knapsack-family models confirmed native admission
for 34 (kp30 + inter-kp2 + cclw2), and refusal for OR35. An independent exact
parser agrees. Per-model counts, input hashes, audit source and native results
are in [native_validation_auto](../results/native_validation_auto). These
structural checks provide no runtime evidence for the additional four.
The negative packing/aggregate
experiments below used different cut families and do not establish price-cut
benefit on OR.

## Negative initial packing-policy/exchange screen

On the six predeclared pb6/sento1/OR instances, both same-pin arms solve4/6;
all four common solves are slower with diagonal policies and pair cuts.
Common sgm candidate/control is1.9586 (shift 1),1.8697 (shift 10). OR_5 has a
better final dual; OR_7 is almost unchanged. A brief static audit overlapped
the late candidate run, so any positive signal needs controlled repetition.
The complete negative result is retained, rather than selecting only OR_5.

## Aggregate exchange follow-up

The aggregate family has an analytic strictness example beyond all diagonal
policies and pair cuts, preserves tied follower faces, and passes native tests.
The fresh same-pin six-instance follow-up is negative overall: both arms
solve four and time out on the two ORs. All four common solves are slower;
candidate/control sgm(1) is 1.9632 and sgm(10) is 1.8738. No soundness flags
occur. The new family is live: 80 aggregate rows are installed on OR_5 and
191 on OR_7. Final dual bounds change by +362 and -132 respectively at the
same 300-second limit, with no gained solve. This screen establishes no
repeatable practical value for the aggregate configuration. It remains
experimental/default-off, separately from the confirmed critical-price bound.
The complete audit is in
[aggregate-pair-analysis.json](../results/native_lungo/aggregate-pair-analysis.json).

## Final numerical review

A final guard strengthens generic response-blocker cancellation checks:
extended FMA prevents a half-subnormal product residual from being mistaken
for exact zero. Its new regression fails against the previous pinned library
and passes with the safeguard; the full 147-case suite passes afterward.
The measured critical-price bound arithmetic is unchanged from b8a4a7414;
the later activation change makes its existing detector run by default.
Expected-failure/current-pass logs are committed in native_validation_final.


## Multiple leader budgets: implementation and validation

The same complete scalar-price enumeration now supports up to64 nonnegative
leader-only budgets. A resident serial leader gain LP is warm-started across
prices, and its finite row duals are projected to nonnegative multipliers.
The bound is recomputed with outward interval arithmetic over original
coefficients; neither an auxiliary objective nor its tolerance residuals are
used as a certificate. The analytic single-budget path remains intact.
See the [proof and literature boundary](multibudget_critical_price.md).

This targets13 of35 LUNGO OR instances: each has500 items and one follower
resource, with4,9 or29 leader budgets and499–501 critical prices. The other22
OR models retain multiple follower resources and remain unsupported.
Independent SciPy LPs selected multipliers and points; exact integer/rational
recomputation certified lower bounds and feasible leader/follower upper
witnesses for all13. Bracket widths were below9e-10. This establishes
correctness references independently of native timing. Saved integer
multiplier certificates and rational witnesses replay without LP solves,
and a deliberately corrupted certificate is refused. All157 hbs tests pass.

Three paired seeds on the same immutable executable/library pin9a7cb081e,
300s/jobs3/thread1, sequential arms, give:

| Seed | Solved off/on | Common sgm(1), off→on seconds | Speedup shift1 | Speedup shift10 |
|---:|---:|---:|---:|---:|
| 0 | 13/13 | 3.4297 → 0.9592 | 3.576x | 3.297x |
| 1 | 13/13 | 3.4644 → 0.9702 | 3.571x | 3.279x |
| 2 | 13/13 | 3.4561 → 0.9681 | 3.570x | 3.298x |

Every one of39 paired comparisons is faster; there are no gained/lost solves.
Every enabled run installs exactly one objective row after complete price
enumeration. All78 logs are Optimal and pass checks against the independent
rational brackets; there are zero native audit flags. Pin and raw input
hashes were checked unchanged after all timing runs. No builds, verifier
computations or exploratory solves overlapped the timings. The baseline
already solves this cohort in a few seconds: this is a repeatable speedup
on a supported special class, not new coverage of time-limited instances.

| Instance | Median off seconds | Median cut seconds | Median paired speedup |
|---|---:|---:|---:|
| OR10x500-0.25_2.dat-100 | 2.93 | 0.80 | 3.74x |
| OR10x500-0.25_5.dat-100 | 2.96 | 0.69 | 4.26x |
| OR10x500-0.25_9.dat-100 | 2.91 | 0.71 | 4.10x |
| OR30x500-0.25_1.dat-100 | 5.16 | 2.21 | 2.32x |
| OR30x500-0.25_10.dat-100 | 4.33 | 2.01 | 2.15x |
| OR30x500-0.25_2.dat-100 | 4.57 | 2.06 | 2.22x |
| OR30x500-0.25_4.dat-100 | 5.28 | 2.10 | 2.51x |
| OR30x500-0.25_8.dat-100 | 4.79 | 1.87 | 2.65x |
| OR5x500-0.25_10.dat-100 | 2.78 | 0.35 | 7.54x |
| OR5x500-0.25_2.dat-100 | 2.56 | 0.37 | 7.00x |
| OR5x500-0.25_3.dat-100 | 2.58 | 0.37 | 6.97x |
| OR5x500-0.25_4.dat-100 | 2.35 | 0.38 | 6.18x |
| OR5x500-0.25_6.dat-100 | 2.64 | 0.38 | 6.95x |


The full evidence is in [native_multibudget](../results/native_multibudget);
raw logs/provenance are in the [evaluation PR](https://github.com/thkleinert/highs-bilevel-evaluation/pull/4).
The22 other LUNGO OR models still have multiple follower resources and remain
unsupported by this scalar-price certificate. Mathematical novelty is not
claimed for the extension.


## Multi-resource follower extension

A bounded vector-price root cut additionally gives a repeated3.35–3.83x
shift1 speedup on all eight two-resource LUNGO OR models, with22/24 paired
comparisons faster across three seeds. The four-resource pair still times
out. The subsequent [full OR35 census](OR35_CENSUS_REPORT.md) measures
the other12 as well and finds higher-dimensional regressions; it retains
all35 instances and every outcome.
Strict two-resource detection is now automatic. See the
[complete positive and negative report](NATIVE_VECTOR_PRICE_REPORT.md).

The subsequent [certified-candidate study](HIGHER_RESOURCE_REPORT.md)
resolves both four-resource OR models at the root in all three seeds
(11.35–11.36 s and 8.19–8.21 s), versus six plain 300-second timeouts.
It combines the objective row with normal certified cached-candidate
delivery and a 30-second preparation ceiling; row-only solves 2/6 and
candidate-only 0/6. The all-14 higher-resource screen remains negative
overall, with two gained four-resource solves and two lost fifteen-resource
solves. Automatic cuts remain limited to one/two resources; the new
combined path stays experimental. All 169 native tests pass.
