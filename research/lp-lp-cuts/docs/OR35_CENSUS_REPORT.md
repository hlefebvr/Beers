# Full LUNGO OR on/off census at 300 seconds

All 35 LUNGO OR instances were run in both configurations with seed 0,
300 s including cut preparation, jobs 3, and one solver thread. Both solve
31/35, with exactly the same four timeouts. Cuts improve typical solved
instance times, but broad activation has material higher-resource regressions.
The total sum of solver times is essentially unchanged: 2621.24 s off versus
2626.54 s on, including timeouts. No gained solve is claimed.

## Frozen comparison and audit

The [plan](OR35_CENSUS_PLAN.md) was committed before launch. Population is
exactly all 35 OR names in evaluation instance-sets/lungo.txt, partitioned
into 13 one-resource and 22 multi-resource models. Both arms use immutable commit
0968d90272acc0636462942d50738cb44c2fb841 with a private pinned library.
All executable/library and 70 raw input hashes remain unchanged. All 18
known-objective preflights pass for the three actual knob combinations.

Off disables scalar and vector objective bounds. On selects scalar only
for the one-resource cohort and vector only for the multi-resource cohort.
The vector gate explicitly includes dimensions outside its default scope.
Every on log adds exactly one new objective row; every off log adds zero.
Other experimental response/packing cuts are disabled. Branching rules,
heuristics and node selection are identical; auxiliary price-search witnesses
are not injected. Four subruns execute sequentially in a dedicated session;
no competing builds or solves overlap timing. Timings use the final solver
Timing field, which includes the bounded root search.

All 70 expected logs have completion markers, expected exit codes, complete
final statuses and solver clocks. There are zero reference-interval,
cross-pair primal-versus-dual or status flags at relative tolerance 1e-4.
Optimal means the solver relative-gap criterion, not an exact optimum proof.
All regressions are retained. This is one paired seed; small changes do not
establish repeatable improvements. Earlier OR13 and OR8 reports separately
contain three-seed evidence.

## Runtime and resource groups

On the 31 common solves, sgm(1) is 14.4525 s off versus 8.2178 s on (1.759x speedup).
For shift 10 it is 19.7932 s versus 16.0982 s (1.230x).
25/31 are faster and6/31 slower. No gained or lost solve.

| Follower resources | Instances | Solved off/on | Faster/slower on common solves | Speedup sgm(1) | Speedup sgm(10) |
|---:|---:|---:|---:|---:|---:|
| 1 | 13 | 13/13 | 13/0 | 3.561x | 3.284x |
| 2 | 8 | 8/8 | 8/0 | 3.617x | 3.355x |
| 4 | 2 | 0/0 | 0/0 | — | — |
| 5 | 6 | 5/5 | 3/2 | 0.862x | 0.905x |
| 15 | 5 | 4/4 | 1/3 | 0.894x | 0.893x |
| 29 | 1 | 1/1 | 0/1 | 0.091x | 0.091x |

The largest regression is the 29-resource OR30x500-0.50_5.dat-0:
9.88 s off versus 108.17 s on. The two 250-item/five-resource instances also
slow from 17.45 to 30.99 s and 19.80 to 39.55 s. Three of four common solves in
dimension 15 slow by 16–24%. This supports keeping broad vector activation
experimental; the production automatic vector trigger remains exactly 2
follower resources. No defaults changed for this census.

## Matched-budget timeout bounds

| Instance | Final lower bound off/on | Final gap off/on (%) |
|---|---:|---:|
| OR10x500-0.50_10.dat-50 | 140569.821786 / 140941.219704 | 1.47 / 1.12 |
| OR30x100-0.50_7.dat-50 | 27095.087037 / 27048.686468 | 0.118 / 0.289 |
| OR5x100-0.25_5.dat-0 | 18499.555958 / 19980.225780 | 7.48 / 0.0799 |
| OR5x100-0.25_7.dat-0 | 19909.058726 / 20578.483810 | 3.52 / 0.0267 |

The four-resource pair again has much stronger bounds and smaller gaps.
The 500-item/five-resource timeout improves its final gap from 1.47% to 1.12%.
The 100-item/fifteen-resource timeout worsens from 0.118% to 0.289%, including
a weaker final proof bound. One valid root lower bound can still change the
main search adversely; stronger initial bounds do not guarantee stronger
final bounds at a wall-clock limit. No time-limited case becomes solved.

## Evidence

The [complete 35-row table](../results/or35_census/per-instance-table.md)
retains status, total time, incumbent, lower bound and gap for both arms.
The [machine-readable audit](../results/or35_census/analysis.json) includes
exact configurations, all group summaries, references and delivery counts.
The [artifact directory](../results/or35_census) contains frozen membership,
input/pin manifests, preflight logs and the exact launch script. Reproduce
with scripts/analyze_or35_census.py and the campaign path in that script.
All 70 raw timing logs, params and provenance are committed on the
[evaluation PR](https://github.com/thkleinert/highs-bilevel-evaluation/pull/4)
under lp-objective-census-{or13,or22}-{off,on}-s0-300.
