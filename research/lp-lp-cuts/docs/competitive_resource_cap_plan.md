# Competitive resource-price cap: source-only seven-case plan

Status: source-only preparation and zero-LP controls. No numerical LP, native
solve, capture, build or timing is authorized by this artifact. Root schedules
the bounded research screen only after the complete CAP84 timing marker and
the successful resource-core guidance regression/full-validation marker.
The script refuses `--solve` until both exist and validates the latter's
focused, build, bilevel, ordinary and CAPI outcomes. The current active timing
campaign is left alone. This is a known optimization-valid upper-bound
constraint principle, with no novelty claim.

For the strictly verified zero-sum continuous packing model, the leader
minimizes follower profit and has only genuine leader constraints:

```
z* = min { phi(1-x) : 0 <= x <= 1, W x <= B },
phi(a) = max { p'y : F y <= b, 0 <= y <= a }.
```

The reused exact raw verifier requires positive p, nonnegative resources and
budgets, positive follower capacities, unit bijective gates, zero leader-only
objective coefficients and leader-only budget rows. Its canonical W columns
are already indexed by follower item through `gate_partner_names`; do not
sort leader names independently. The original zero-sum objective must have
no extra constant or scaling. Profit and reference-bound units are identical
only because this strict binding checks the original objectives.

For any *feasible* leader witness x and any resource prices pi >= 0, weak
follower duality gives

```
phi(1-x) <= U(x,pi)
 = b'pi + sum_i (1-x_i) max(0, p_i - F[:,i]'pi).
```

Therefore z* <= U. Every globally optimal KKT solution satisfies
`b'lambda <= b'lambda + (1-x)'eta = p'y = z* <= U`, because a, lambda and
eta are nonnegative. This statement retains **all globally optimal KKT
solutions**. It does not require a particular optimal dual representation.
It is not valid for every nonoptimal bilevel-feasible leader/KKT point.
If the native KKT retains redundant follower upper-box multipliers, its
strong-duality equality includes their nonnegative upper-box-cost terms.
The inequality `b'lambda<=p'y` still holds for every such representation;
no zero-multiplier choice for redundant bounds is assumed.
Do not reuse it as an all-followers-valid cap, general local-domain deduction
or proof that every original feasible point survives. Integrality, additional
leader restrictions involving y, other objective signs/scales/constants or
stationarity conventions require a different argument and are refused by
the strict existing raw binder.

The one-item exact control has `p=F=b=1` and `x<=1/2`. Witness x=1/2 and pi=0
give U=1/2, while Phi(1)=1. The worse feasible bilevel point x=0,y=1 admits
lambda=1,eta=0 and is excluded by `lambda<=1/2`. The global optimum is
x=1/2,y=1/2, with resource slack forcing lambda=0 and eta=1, and survives.
This demonstrates the difference between optimization validity and validity
for all bilevel-feasible points without relying on an LP.

## Frozen inputs and deterministic screen

Use every one of the seven records in
`results/fresh-recourse-diagonal-screen.json`. Their exact canonical Data,
original named gate maps, previous exact structure checks and input hashes
are frozen by source-record and data-object hashes. Preparing this plan reads
those existing JSON records; it performs no raw model scan or numerical
optimization during timing. At the later gated solve, the reused exact raw
reader and private-point binder revalidate original MPS/AUX hashes,
objectives, boxes, gates, resource/RHS pairs, leader budget/RHS pairs and
mapping. The rebound Data must equal the frozen record exactly. The private
point is a binding artifact; its feasibility is never a cap premise.

The first and only leader guidance LP per case is

```
maximize sum_i p_i*x_i
subject to W*x <= B, 0 <= x <= 1.
```

This is a fixed heuristic for choosing an interdiction witness, not a proof
that it minimizes phi. A numerical status, objective or claimed feasible bit
is never a proof premise. Parse finite primal guidance as exact binary64
fractions, clip to [0,1], compute every exact budget load and a common scale
at most `min(1, B_r/load_r)` for overloaded rows, and round every scaled
coordinate down to binary64. Recheck every budget exactly. All coefficients
and RHS values retain their original row pairing. Genuine zero budget rows
are supported by scaling to zero when required. If the LP fails or supplies
no finite primal, retain that outcome and use the exact feasible x=0 fallback;
there is no retry or alternative leader objective.

Set exact a=1-x. Certify pi=0 immediately. When allowance remains, run at most
one follower guidance LP over `F*y<=b,0<=y<=a`. Finite resource marginals are
sign-converted and clamped nonnegative; all resulting prices are independently
certified by the displayed exact Fraction expression. A rounded availability
passed to the numerical LP is guidance only; certification always uses the
exact repaired witness and exact 1-x. Negative prices are never used directly.
A nonfinite price or wrong dimension refuses that candidate; arbitrary finite
nonnegative prices remain safe even when they provide a poor bound.

The guidance LPs build sparse matrices from literal raw float row/RHS pairs,
checking their sparse-to-dense image against the float input. They never
independently sort capacities, shift rows, normalize coefficients, apply tiny
coefficient thresholds or alter canonical item order. Exact certificate
arithmetic retains the frozen original rational data. No production KKT
matrix or variable bound is edited by this prototype.

Choose the smaller upward-rounded binary64 cap among the certified pi=0 and
optional follower-price candidates. Fractions retain the exact upper before
upward conversion and the exact binary representation of the emitted bound.
A finite follower primal may also be repaired against exact a and original
resources to record a feasible follower lower at the witness. LP dual bounds,
objectives and status are retained diagnostics, never proof premises.

## Comparisons and guards

For each of all seven cases, retain:

- Both pi=0 and optional follower-price cap candidates and the selected cap.
- The existing CAP packing-upper arm's seed-zero all-followers cap from its
  hash-bound producer log. Keep the exact printed 17-digit token and its
  round-tripping binary64 Fraction. It certifies Phi(1)<=U_all; do not call
  its printed upper the exact full-box optimum.
- The frozen old diagonal proof q as an independently feasible full-box
  packing, rechecking every exact Fq<=b and box. Its profit p'q is a lower
  bound on Phi(1), regardless of the source-point objective that selected q.
  Only a new cap strictly below this feasible profit proves it lies below
  the full-box optimum. An upper below another upper alone does not.
- The inherited independently recorded global optimal dual/feasible bracket
  in the same positive profit units. This is a proven bound bracket with
  printed precision, not an exact rational optimum. Widen the lower down by
  one last decimal unit before checking cap consistency. A cap below that
  lower is a retained **REFERENCE GUARD FAILURE**, requiring investigation;
  it cannot be proposed for installation. Never infer an exact target ratio
  from the reference's approximate optimal status.

Use exact signs and a fixed 1e-6 reporting threshold for cap improvements.
A null screen rejects only this fixed leader heuristic and one-price choice.
A successful cap comparison establishes optimization-valid strength, not a
main-root change, preserved nonoptimal feasible set, runtime improvement or
ordinary all-followers cut validity. The optimization-valid row would require
an explicit production contract and review before future native integration.

## Bounds, retention and reproduction

At most 14 LP calls total: one leader plus at most one follower per case,
run sequentially. All solver, BLAS and OpenMP thread counts are one. Each call
has two seconds including imports/setup and at most 200000 simplex iterations;
each case has ten seconds including binding, setup, certificate and comparison.
Stop starting LPs when that allowance is exhausted. Python/C-extension return
and JSON writing are not a hard real-time guarantee; actual elapsed times,
case overruns and every original failure remain in the output. There are no
retries, extra captures, native builds or additional points. No numerical
outcome has been observed at this source checkpoint.

`prototype_competitive_resource_cap.py --self-test` proves the one-item
competitive/global-valid distinction and checks infeasible leader refusal,
nonfinite guidance, price dimension, negative-price clipping, exact follower
repair, asymmetric budgets/reversed named gate maps and zero-budget repair.
The source-only plan stores those zero-LP controls and every selected record.

```
python3 -S research/lp-lp-cuts/scripts/prototype_competitive_resource_cap.py --self-test
python3 -S research/lp-lp-cuts/scripts/prototype_competitive_resource_cap.py --prepare-only
# Only after root schedules and BOTH completion gates exist:
python3 research/lp-lp-cuts/scripts/prototype_competitive_resource_cap.py --solve
python3 -S research/lp-lp-cuts/scripts/prototype_competitive_resource_cap.py \
  --replay research/lp-lp-cuts/results/competitive-resource-cap-screen.json
```

The ready manifest binds the exact script, reused readers, frozen source,
reference audit, document and plan. Source changes require a newly prepared
manifest before any numerical work. No C++ source, flags or native campaign
settings are changed here.
