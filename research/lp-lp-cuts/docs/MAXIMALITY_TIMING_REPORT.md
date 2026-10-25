# Joint packing maximality: complete OR15 timing evidence

Joint maximality cuts alone are negative on this cohort. Adding the uniform radial objective floor gives mixed results: 14 of 15 case/seed solves in both arms, with a gained solve on `_7` offset by a lost solve on `_5`. The result does not support automatic activation for the 15-resource family. The complete predefined cohort is retained below.

## Scope and measurement

All five `OR30x100-0.50_{5,6,7,9,10}.dat-50` cases were run at 300 seconds including preparation, with three concurrent single-thread jobs and sequential configurations. Source `1648714b408ea83e49cd5ad24aab57a8e5eb7ded` and one immutable executable/private-library pin were used throughout. The seed-0 screen compared control, joint cuts, and joint cuts plus the early uniform radial floor. The predefined repeat trigger selected the combined arm after its gained solve; seeds 1 and 2 repeated that arm and its control on **all five** cases, including the seed-0 regression. Joint cuts alone were not repeated.

There are 35 completed logs and 42 successful actual-configuration known-objective preflights. Existing audits report zero status/reference/pair flags and unchanged input/pin hashes. This analysis additionally rehashed every file in the private pin manifest and read producer statistics, node counts, first-root separation bounds and start/end load from all 35 raw logs. Source, pin manifest, measurement plan and initial audit are in [the native artifacts](../results/or15_maximality_native/); repeated results are in [the repeat artifacts](../results/or15_maximality_repeat/).

These are cut-only comparisons: no cached primal solution is injected and no branching rule is changed. The combined arm adds one global radial objective row plus up to three joint maximality rows before the main solve. Clone probes, CGLPs, certification and delivery share a 10-second maximality preparation allowance; that work is included in the 300-second solver limit. Ordinary root heuristics and branching remain enabled.

## Complete paired timing and nodes

All times are seconds. `TL` means the 300-second limit; “Optimal” uses the solver’s 0.01% relative gap tolerance. `Cuts / terms` counts delivered maximality rows and certified/expected cumulative disjunction terms across three attempted rounds. Radial adds one further row in every combined run.

| Seed | Case suffix | Control seconds | Joint + radial seconds | Control nodes | Joint + radial nodes | Cuts / terms | Maximality preparation |
|---:|---:|---:|---:|---:|---:|---|---:|
| 0 | 10 | 143.20 | 135.74 | 218,093 | 225,519 | 3 / 48/48 | 7.6667 |
| 0 | 5 | 141.11 | 300.00 TL | 239,792 | 556,288 | 3 / 48/48 | 7.6224 |
| 0 | 6 | 161.16 | 206.23 | 290,494 | 352,270 | 3 / 48/48 | 8.8086 |
| 0 | 7 | 300.00 TL | 299.15 | 527,834 | 568,539 | 3 / 48/48 | 9.3960 |
| 0 | 9 | 195.61 | 207.06 | 322,138 | 373,126 | 3 / 48/48 | 6.6310 |
| 1 | 10 | 153.38 | 146.96 | 241,890 | 237,993 | 3 / 48/48 | 6.9469 |
| 1 | 5 | 229.49 | 135.61 | 399,000 | 232,045 | 3 / 48/48 | 9.2337 |
| 1 | 6 | 200.73 | 166.59 | 363,862 | 297,742 | 3 / 48/48 | 7.8042 |
| 1 | 7 | 278.72 | 265.19 | 482,683 | 366,731 | 2 / 32/48 | 10.0013 |
| 1 | 9 | 198.85 | 227.42 | 337,438 | 409,906 | 3 / 48/48 | 9.1042 |
| 2 | 10 | 167.45 | 187.38 | 278,360 | 316,543 | 3 / 48/48 | 6.6051 |
| 2 | 5 | 126.66 | 139.73 | 225,138 | 239,349 | 3 / 48/48 | 8.3169 |
| 2 | 6 | 179.13 | 182.31 | 313,873 | 315,596 | 3 / 48/48 | 8.1113 |
| 2 | 7 | 299.83 | 193.16 | 546,310 | 299,586 | 3 / 48/48 | 7.9100 |
| 2 | 9 | 198.70 | 198.60 | 317,010 | 363,294 | 3 / 48/48 | 7.2939 |

The two time-limit outcomes differ in location. Seed-0 control `_7` ends at 0.0294% gap; the combined arm solves it in 299.15 seconds. Seed-0 combined `_5` ends at 0.68% gap, while control solves it in 141.11 seconds. Those outcomes cannot be dropped when interpreting the improved common-solved average.

| Seed | Control solves | Combined solves | Gained / lost cases | Common faster / slower | Shift 1 ratio | Shift 10 ratio |
|---:|---:|---:|---|---:|---:|---:|
| 0 | 4/5 | 4/5 | 7 / 5 | 1 / 2 | 1.086967 | 1.087565 |
| 1 | 5/5 | 5/5 | none / none | 4 / 1 | 0.874529 | 0.875160 |
| 2 | 5/5 | 5/5 | none / none | 2 / 3 | 0.958347 | 0.957063 |

Ratios are candidate/control shifted geometric mean runtimes on the common-solved cases; values below one favor the candidate. Across all three seeds, there are 13 common-solved pairs, seven faster and six slower. Their pooled ratios are **0.952462** (shift 1) and **0.952188** (shift 10). As a descriptive check that retains both failures at their 300-second limit, the all-15 capped-time ratios are **1.007934** and **1.007856**, respectively. Capping a failure does not make it a completed solve or predict its eventual runtime.

Joint cuts alone, seed 0:

| Case suffix | Control seconds | Joint seconds | Control nodes | Joint nodes | Cuts / terms | Maximality preparation |
|---:|---:|---:|---:|---:|---|---:|
| 10 | 143.20 | 143.26 | 218,093 | 214,750 | 2 / 32/48 | 10.0018 |
| 5 | 141.11 | 237.59 | 239,792 | 412,125 | 3 / 48/48 | 9.6584 |
| 6 | 161.16 | 188.92 | 290,494 | 312,957 | 3 / 48/48 | 8.9578 |
| 7 | 300.00 TL | 300.00 TL | 527,834 | 526,200 | 2 / 32/48 | 10.0012 |
| 9 | 195.61 | 234.56 | 322,138 | 389,437 | 3 / 48/48 | 8.6324 |

Both arms solve 4/5; no gained or lost solve occurs, and all four common solves are slower. Candidate/control common ratios are **1.240537** (shift 1) and **1.241168** (shift 10). On `_7`, joint cuts alone worsen the final gap from 0.0294% to 0.239% at the same limit.

## What the cuts change

For positive-profit packing followers with `0 <= y <= a <= 1`, every follower optimum belongs to the union

```text
{y = a}  union  {F_s y = b_s for at least one follower resource s}.
```

If every follower resource has slack and some available positive-profit item is not fully used, that item can be increased, contradicting follower optimality. The CGLP constructs a linear inequality in the joint availability/follower variables that is valid for every term in this union. Here there are 15 follower resource terms plus the all-availability-used term, hence **16 terms per cut**. Leader budget rows belong to the outer feasible-domain constraints in this disjunction; they do not enter a follower optimality certificate. The detector reads coefficients and unit gates automatically, but the research producer is default-off.

All 20 enabled producer logs report three rounds, six probes, three annotated root captures, and three CGLP solves. Every final captured-point source is `annotated-root-joint-primal`; there is no LP-clone fallback in these runs. The annotated probe captures its clone’s first root LP point, with heuristic work disabled and a one-node cap. Each round first tries an LP clone and then prefers a successful annotated clone capture. Previously delivered rows are present in the next cloned target. Each installed row passes outward residual repair for every disjunction term; a partial disjunction is refused.

In total **57 maximality rows** are delivered across the 20 enabled runs. Seventeen runs install three rows and certify 48/48 cumulative terms. Three runs install two rows and report 32/48 terms: joint-only `_10` and `_7` at seed 0, and combined `_7` at seed 1. Each stops near the shared 10-second allowance with “no finite packing maximality multiplier candidate” on the third CGLP. The first two rows have complete 16-term certificates; the third row is not installed. The reported zero final violation in these logs belongs to the unsuccessful final round and does not describe the two delivered rows.

The observed producer time is 6.6051–10.0018 seconds. The few millisecond-scale deadline excesses include completion and logging overhead. The 10-second cutoff can change the row count, so these experiments do not establish a fixed three-cut algorithm. Random seed affects captured points and CGLP work; wall time can affect completion near the allowance. The logs do not let us isolate which effect caused a particular third-round cutoff. Reported simplex iterations omit some nested annotated-probe work and must not be treated as the full work budget.

First-root bounds after ordinary separation (rounded values printed by the solver):

| Case suffix | Control, seeds 0–2 | Joint only, seed 0 | Joint + radial, seeds 0–2 |
|---:|---:|---:|---:|
| 10 | 17855.6 | 17855.6 | 23670.9 |
| 5 | 18429.9 | 18429.9 | 24048.2 |
| 6 | 17625.8 | 17625.8 | 22991.1 |
| 7 | 18018.5 | 18018.5 | 23376.2 |
| 9 | 18282 / 18292.8 | 18292.8 | 23555.5 |

The combined first-root bounds equal the independently generated uniform radial floor to printed precision. These results show the floor’s bound gain, rather than an additional objective-bound gain attributable to maximality. Joint-only bounds are unchanged at printed precision except the small `_9` difference also seen in one plain seed. Maximality rows can still affect joint geometry, incumbents and the tree; the mixed node counts above show that this does not reliably reduce search.

## Limits on a positive claim and automatic selection

Only `_7` is faster with the combined arm in all three seeds: one barely gained 300-second solve, then 278.72→265.19 and 299.83→193.16 seconds. Its node count rises at seed 0 and falls at seeds 1 and 2. This is useful exploratory evidence for further work, but `_7` was identified by looking at outcomes and is not a structural instance family. The other four cases each show at least one regression; `_5` has a lost solve and cannot be excluded. The seed-2 `_9` win is only 0.10 seconds and should not be called a meaningful gain.

All five cases share 100 follower items, 15 follower resources, 15 leader budgets and the same detected positive packing/gating class. Eligibility therefore does not distinguish the favorable case. Neither captured-point source, successful row delivery, final-round violation nor radial root-bound improvement separates the gains from the regressions. For example, seed-0 `_5` and `_10` have almost identical last-round violations (about 0.124635 and 0.124639) but opposite outcomes. An outcome-based switch on these five instance names would be post hoc. No reliable automatic activation criterion is supported by this experiment.

Start/end one-minute load readings span 1.11–3.34, consistent with three queued single-thread solver jobs ramping up and down. They are coarse host-load snapshots, not complete CPU accounting; they neither prove an external-load problem nor explain away the observed regressions. Paired seeds use the same frozen pin and controlled job/thread counts, but different seeds and wall-limited cut generation introduce real variability.

The present evidence supports retaining this method as a default-off research option and continuing work on a better separation/delivery strategy. It does not yet establish useful coverage of all 15-resource OR cases. No activation default is changed by this report.
