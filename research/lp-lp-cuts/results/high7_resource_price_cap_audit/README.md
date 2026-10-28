# CAP84 independent completion audit

The four-arm, seven-case, three-seed experiment completed all 84 planned
300-second runs on the immutable `7777ad968` executable/private-library pin.
**The repeats do not establish a CAP runtime benefit. Keep the experiment
default off.** All outcomes, including seed zero and every regression, are
retained in [the full outcome table](all-outcomes.md),
[all paired timing metrics](paired-metrics.md), and [the audit JSON](audit.json).
This selected seven-case cohort does not establish performance elsewhere.

## Completion and correctness checks

The independent audit extracted the last main `Solving report` directly
from every raw log and cross-checked it against the evaluator parser and
both controller analyses. All 84 statuses, solver times and bounds agree.
Every log has its runner completion time and expected exit (0 optimal,
3 time limit); no numerical failure, missing report or infeasibility occurs.
All 12 parameter sets match their frozen arm/seed plan: LP-LP, 300 seconds,
three jobs, one thread, the same pin and the same seven inputs. Executable,
private library, wrapper, source metadata and input hashes still match.
All 72 actual-configuration known-objective preflights passed.

Each of the 84 outcomes was checked against both a stored native
proof/feasible interval and an independent CPLEX interval (168 outcome
checks). For each instance, all 66 pairs among its 12 arm/seed outcomes
were checked in both primal/dual directions: **462 pairs, 924 directional
checks, zero flags**. These cross-seed checks concern bound consistency;
timing comparisons remain paired within a seed.

Stored native intervals are solver proof/feasible intervals at relative gap
tolerance, not independent exact optima. The independent CPLEX SOS1-KKT
intervals for these cases are time limited and often weak; passing them is
additional consistency evidence, not independent proof of tight optimality.
Both checks use relative tolerance `1e-4`. OR reference lineage is preserved
in [the reference snapshot](or35-reference-intervals.json); pb6/sento1
native and independent CPLEX intervals come from
[the measurement plan](../../docs/lungo_measurement_plan.md#stored-correctness-intervals).

All 21 corrected native-policy runs installed exactly one native diagonal
row. All 21 box and all 21 packing-upper runs installed exactly one cap row;
control installed neither. Every box run used zero guidance LPs and every
packing-upper run used one LP and its independently recertified prices.
Every cap log reported 15 initially unbounded resource dual columns and
15 finite bounds implied by the row. That arithmetic mechanism does not
establish runtime benefit or direct column-bound mutation.

## All three seeds

Ratios below are candidate/control common-solved shifted geometric means;
below one is faster. The pooled set has 21 instance/seed observations per
arm, repeated measurements of seven cases. Uniquely solved observations
are excluded from common-solved timing and reported separately.

| Arm | Optimal / 21 | Time limits | Common with control | Ratio shift 1 | Ratio shift 10 | Faster / slower |
|---|---:|---:|---:|---:|---:|---:|
| control | 20 | 1 | — | — | — | — |
| corrected native-policy | 20 | 1 | 19 | 1.000893 | 0.998651 | 8 / 11 |
| box cap | 18 | 3 | 18 | 1.013396 | 1.016275 | 8 / 10 |
| packing-upper cap | 20 | 1 | 19 | 1.019001 | 1.018026 | 9 / 10 |

Against corrected native-policy, packing-upper has the same 20 solved
observations and no gained/lost solve; its common-solved ratios are
1.017976 and 1.019194, with 8 faster and 12 slower observations. Against
box, packing-upper gains two solves and loses none; common-solved ratios
are 1.003310 and 0.999376 on 18 observations. All six arm pairs and all
18 within-seed comparisons are retained in the linked metrics.

Seed variation changes the direction of the timing results. Packing-upper
versus control has shift-1/shift-10 ratios 1.14145/1.13967 on seed zero,
0.94651/0.94621 on seed one, and 0.99160/0.99152 on seed two. Box has
1.17044/1.16587, 0.88152/0.89113, and 1.00872/1.01059, respectively.
Small pooled differences amid these changes are descriptive measurements,
not a stable gain or a formal significance result.

All solve changes occur on `OR30x100-0.50_7.dat-50`:

| Seed | Control | Corrected native | Box | Packing-upper |
|---:|---|---|---|---|
| 0 | limit 300.00s, gap 0.0115% | optimal 292.35s | limit 300.00s, gap 0.31% | optimal 296.98s |
| 1 | optimal 277.95s | optimal 293.33s | limit 300.00s, gap 0.0469% | optimal 294.68s |
| 2 | optimal 298.04s | limit 300.00s, gap 0.127% | limit 300.00s, gap 0.61% | limit 300.00s, gap 0.288% |

Corrected native and packing-upper each gain seed zero and lose seed two
against control. Box gains none and loses seeds one and two. The seed-zero
solve gain does not survive as an increased total solved count over repeats.
All other six cases solve in every arm/seed. Timing losses remain visible:
for example packing-upper takes 205.35s against control 141.26s on OR5 seed
zero, while its seed-one time is 133.33s against control 227.40s. Box is
slower on OR9 in all three seeds (248.83/237.99/209.28s versus control
193.34/197.74/196.04s).

## Reproduction and provenance

Run the read-only audit from the solver checkout:

```bash
python3 research/lp-lp-cuts/scripts/audit_resource_price_cap84.py \
  --campaign /home/tkleinert/bench-campaigns/lp-response-lungo-20261023 \
  --output research/lp-lp-cuts/results/high7_resource_price_cap_audit
```

The audit reads raw evaluation logs and frozen configuration, independently
computes metrics and guards, and retains SHA-256 for every timing log and
parameter file. It never builds, solves, finalizes, publishes or activates
anything. The controller finalized all four seed-zero runs and all eight
repeat runs, tracking 28 and 56 logs respectively; completion/finalization
records are retained under [controller completion](completion/).

See [the main frozen archive](../high7_resource_price_cap/README.md) for
the pre-timing four-arm amendment, corrected guidance bug, build/test
validation, 14 mechanism checks and pin evidence. Earlier native results
using bugged guidance remain separately labelled and are not substituted
for the corrected native control here. No integration or default change
follows from this audit.
