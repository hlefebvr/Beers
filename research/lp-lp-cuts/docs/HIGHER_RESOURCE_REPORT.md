# Certified price candidates resolve the four-resource OR pair

Both LUNGO four-follower-resource instances now solve at the root across
three paired seeds, using one global price objective row plus a cached
leader/follower candidate submitted through normal KKT certification.
The plain solver times out on both at 300 seconds in every seed.
The improvement is established for this pair; broad activation remains
negative on the higher-resource census.

## Matched primary experiment

The [plan](HIGHER_RESOURCE_PLAN.md) was frozen before timing. Both
four-resource models are included, with no outcome-based selection.
Four configurations use the same immutable 8ea4f6c07 executable/private
library, 300 seconds total, jobs 2, one solver thread, and seeds 0/1/2.
Configuration order varies by seed as recorded in the plan. Every price
configuration has the same 30-second preparation ceiling; the plain solver
has both gates off and does no price search. Other experimental cuts are off.
No builds or extra numerical solves overlap timing. The executable/library
and all input hashes remain unchanged. All 72 known-objective preflights
cover the actual four gates, three seeds and six known instances.

| Configuration | Solved across the six instance/seed combinations |
|---|---:|
| Plain solver | 0/6 |
| Objective row only | 2/6 |
| Cached certified candidate only | 0/6 |
| Objective row and cached certified candidate | **6/6** |

| Instance | Plain time, every seed | Combined time, seeds 0/1/2 | Combined nodes | Final gap (%) |
|---|---:|---:|---:|---:|
| OR5x100-0.25_5.dat-0 | 300 s, TL | 11.35 / 11.36 / 11.35 s | 1 / 1 / 1 | 0.01 |
| OR5x100-0.25_7.dat-0 | 300 s, TL | 8.21 / 8.20 / 8.19 s | 1 / 1 / 1 | 0.00997 |

All preparation and certification are included in these times. Optimal
means the normal 0.01% relative-gap stopping criterion. Plain-to-combined
comparisons are censored by the plain timeouts; they are not ordinary
common-solved geometric-mean speedups. No common solve exists for that pair.

The row-only arm solves `_5` in 245.89 s and 16.23 s in seeds 0 and 1;
it times out in seed 2. It times out on `_7` in all seeds. Candidate-only
injects the cached point in all six runs but proves neither case within
300 seconds. The combined arm both installs the row and actually injects
the candidate in all six runs, then stops at the root.

## Why the combination works

The existing price search produces both a conservative global lower bound
and a private feasible upper estimate with leader/follower coordinates.
Earlier cut-only delivery discarded those coordinates. The new default-off
adapter caches them and registers one root-first, one-shot primal heuristic.
`submit_primal` rederives the KKT duals and uses the ordinary full bounds,
rows, integrality and complementarity certification path. On immediate
rejection it may instead submit the leader and recompute the follower.
No private price/cap duals bypass that gate. A queued submission is not an
acceptance; actual starred heuristic rows establish injection here.

The old 10-second cap also interrupted `_5` just before its price gap
closed. The 30-second research ceiling permits that search to finish in
about 11.3 seconds. `_7` closes its price gap in about 8.2 seconds. Their
final combined incumbent/lower-bound pairs are respectively
19996.2009344 / 19994.2015828 and 20580.5367179 / 20578.4838102.
Together they satisfy the main solver's stopping tolerance immediately.
Main branching rules, node selection and built-in heuristic policies do
not change; a new certified candidate is the added primal component.

Within each instance, all nine row/primal/combined searches have the same
recorded witness fingerprint, upper value, printed lower bound, LP solve
count and split count. `_5` uses 9527 LP solves / 4300 splits and `_7` uses
6784 / 3069. All these searches close their private price gap before the
wall ceiling, so attribution is not based on differently interrupted
searches. Fingerprints are diagnostics, and the lower bound is rounded in
the auxiliary log: matching signatures do not prove bit-identical delivered
cut coefficients. The main final bounds retain their normal precision.

## All higher-resource instances: negative scope retained

A separate predefined screen includes all 14 LUNGO OR instances with more
than two follower resources, using fresh same-pin plain/combined controls
at seed 0, 300 seconds, jobs 3, one solver thread. Do not mix these timings
with the jobs-2 primary comparison. Both configurations solve 10/14.
The combined configuration gains the two four-resource cases but loses
OR30x100-0.50_10.dat-50 and OR30x100-0.50_9.dat-50, both with 15 resources.
The other eight common solves are all slower. Their sgm(1) changes
69.5517 to 99.4253 s (candidate/control 1.4295); sgm(10) changes
76.3951 to 105.6898 s (ratio 1.3835). Broad use is not supported.

The 29-resource case slows 9.82 to 39.36 seconds. The remaining five-resource
timeout gap worsens from 1.54% to 4.32%; the remaining fifteen-resource
timeout gap worsens from 0.0325% to 5.1%. The four-resource gains remain
visible in this separate screen as 11.46 s and 8.19 s, both one-node solves.
All negative outcomes and the lost solves remain in the complete table.
This is one paired screen, not a repeatability claim outside the primary pair.

## Activation, validity and evidence

Automatic cuts remain restricted to the validated one- and two-resource
classes as requested. This experiment changes no automatic policy.
The new `HBS_VECTOR_PRICE_PRIMAL` defaults to 0. The working four-resource
configuration explicitly uses `HBS_CRITICAL_PRICE_BOUND=0`,
`HBS_VECTOR_PRICE_BOUND=1`, `HBS_VECTOR_PRICE_PRIMAL=1`, and
`HBS_VECTOR_PRICE_SECONDS=30`. The seconds knob defaults to 10, caps at 60,
and respects the total deadline and smaller explicit Settings allowances.
Candidate registration is LP-LP only; MIP-LP explicitly refuses it while
retaining ordinary valid bound delivery. Use fresh solver objects for this
experimental adapter; repeated solves share existing heuristic bookkeeping.

All 169 native tests pass, including a live analytic 5/8 fixture whose
primal-only on arm must show actual certified injection, a matched off
control, MIP-LP refusal, gate-independent witness signatures and zero-budget
no-work controls. Every expected timing log is complete: 24 primary plus
28 secondary, 52 total. Status/exit, reference intervals, and all six
primary arm-pair checks per seed have zero flags at relative tolerance 1e-4.
These are normal numerical checks, not new exact-rational optimum proofs.

This adapts the historical internal price-space search and ordinary
certified primal submission. No new mathematical cut theorem is claimed.
The changed contribution is delivering the cached candidate together with
the objective row within a bounded native root phase.

The [complete table](../results/vector_price_primal/timing/per-instance-table.md)
and [machine-readable audit](../results/vector_price_primal/timing/analysis.json)
retain every arm, incumbent, lower bound, gap, time, injection and fingerprint.
The [artifact directory](../results/vector_price_primal) contains the pin,
preflights, diagnostics, tests, frozen membership and exact launch script.
All raw timing logs, params and provenance are on the
[evaluation PR](https://github.com/thkleinert/highs-bilevel-evaluation/pull/4),
under `lp-price-witness-or4-{plain,row,primal,both}-s{0,1,2}-300` and
`lp-price-witness-high14-{plain,both}-s0-300`.
