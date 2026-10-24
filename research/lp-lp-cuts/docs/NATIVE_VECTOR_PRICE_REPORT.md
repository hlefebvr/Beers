# Vector-price objective cuts on multi-resource LUNGO OR

A bounded root objective cut gives a repeated practical gain on the eight
LUNGO OR instances with exactly two follower resources. The underlying
price-box/McCormick method already exists in internal commit bbd391e30;
this work adapts its certified lower bound into one global row in the
ordinary complementarity solver. No mathematical novelty is claimed.

## Mechanism and scope

For zero-sum packing interdiction, follower dual resource prices form a
nonnegative vector. Each price box has a finite-column McCormick relaxation.
The separator recomputes a conservative lower certificate from arbitrary
LP row multipliers using outward interval residual bounds. A complete
frontier, including pending parents and pruned boxes, remains covered on
interruptions. A bounded search can therefore safely add p'y>=L even
without finishing spatial optimization. Main-model delivery adds one
ordinary row in original primal columns, preserving types and pair indices.
Private upper estimates restrict the price domain; the target receives
the objective row alone. Proof and internal prior art are recorded in
[multiresource_price_candidates.md](multiresource_price_candidates.md).

The experimental pin has a10-second root budget inside the user deadline,
with finite LP, simplex-iteration, split and box caps. The finite-box LP
certificate never trusts its reported objective or assumes dual feasibility.
Packing witnesses used for upper estimates now use outward activity upper
bounds and downward coordinate repair, including on narrow-long-double
platforms. The initial auxiliary implementation supports native HiGHS only.

## Predefined comparison

The first cohort was fixed by structure before new timings: all eight
two-resource OR instances plus both100-item/four-resource OR cases.
Both arms use the same immutable0968d9027 executable/library pin,300s,
jobs3,one solver thread,and paired seeds0/1/2. Configurations ran sequentially.
Other new experimental response/packing families were off. No builds,
extra solves or verification computations overlapped timings. Lightweight
source edits for later automatic activation did not modify the pin.
Input and pin hashes were verified unchanged afterward.

Both arms solve all eight two-resource instances and time out on both
four-resource instances in every seed. All60 logs have completion markers
and pass stored proof/feasible-interval, objective, status and cross-pair
checks; there are zero flags. References include recorded independent
CPLEX SOS1-KKT results where available. These are gap-tolerance checks,
not new exact-rational proofs for the vector-price class.

| Seed | Two-resource solved off/on | Common sgm(1), off→on seconds | Speedup shift1 | Speedup shift10 | Faster/slower |
|---:|---:|---:|---:|---:|---:|
| 0 | 8/8 | 13.2270 → 3.6247 | 3.649x | 3.382x | 8/0 |
| 1 | 8/8 | 13.6746 → 3.5678 | 3.833x | 3.467x | 8/0 |
| 2 | 8/8 | 13.6874 → 4.0885 | 3.348x | 2.697x | 6/2 |

The repeated shift1 speedup is3.35–3.83x;shift10 is2.70–3.47x.
There are22 faster and2 slower paired comparisons. Seed2 regressions are
OR5x500-0.50_10.dat-50 (13.82→16.18s) and OR5x500-0.50_6.dat-50
(7.06→8.13s). They remain in the result. There are no gained/lost solves.

| Instance | Median off seconds | Median cut seconds | Median paired speedup |
|---|---:|---:|---:|
| OR5x250-0.25_2.dat-50 | 43.09 | 0.72 | 59.85x |
| OR5x500-0.50_1.dat-50 | 14.67 | 1.68 | 8.73x |
| OR5x500-0.50_10.dat-50 | 13.82 | 5.24 | 2.38x |
| OR5x500-0.50_2.dat-50 | 15.37 | 11.97 | 1.28x |
| OR5x500-0.50_3.dat-50 | 9.60 | 1.76 | 5.42x |
| OR5x500-0.50_6.dat-50 | 7.96 | 6.39 | 1.30x |
| OR5x500-0.50_7.dat-50 | 10.80 | 4.51 | 2.39x |
| OR5x500-0.50_9.dat-50 | 9.38 | 5.66 | 1.81x |

## Negative and unmeasured scope

The four-resource pair OR5x100-0.25_{5,7}.dat-0 remains two timeouts per
arm in every seed. Bounds strengthen substantially, but no runtime benefit
or gained solve is established. This path remains explicitly experimental.
The subsequent [full35-instance census](OR35_CENSUS_REPORT.md) now also
times the other12 multi-resource LUNGO OR instances (five, fifteen or
twenty-nine follower resources). It finds mixed changes and material
regressions in those dimensions, including9.88→108.17s in dimension29.
Broad activation remains experimental. All22 structures remain listed in
[or22_target_analysis.md](or22_target_analysis.md).

## Automatic activation and validation

The final source enables the strict two-resource coefficient class
automatically before presolve. No instance names or user flag are needed.
HBS_VECTOR_PRICE_BOUND=0 opts out;1 enables the broader supported research
class. Nonmatches avoid a raw-data copy and price search by default.
Only activation changes after the measured pin; search arithmetic and
explicit enabled/disabled paths are unchanged. The final Release build passes all166 native hbs tests, including nine
focused vector cases and actual automatic/on/off/refusal controls in
LP-LP and MIP-LP.

Analytic tests include a genuine two-resource value2/3, unsafe axis-only
price restriction3/4, bounded root and interrupted-parent coverage, zero
time fallback, metadata preservation and omitted-profit compensation.
Actual CLI controls cover LP-LP and MIP-LP. Raw logs, parameters and provenance
are on the [evaluation PR](https://github.com/thkleinert/highs-bilevel-evaluation/pull/4);
full analyses, integrity records and references are in
[native_vector_price](../results/native_vector_price).

The subsequent [certified-candidate study](HIGHER_RESOURCE_REPORT.md)
resolves both four-resource OR models at the root in all three seeds
(11.35–11.36 s and 8.19–8.21 s), versus six plain 300-second timeouts.
It combines the objective row with normal certified cached-candidate
delivery and a 30-second preparation ceiling; row-only solves 2/6 and
candidate-only 0/6. The all-14 higher-resource screen remains negative
overall, with two gained four-resource solves and two lost fifteen-resource
solves. Automatic cuts remain limited to one/two resources; the new
combined path stays experimental. All 169 native tests pass.
