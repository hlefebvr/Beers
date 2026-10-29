# Deferred density-only pilot

The [selection](selection.json) freezes one replica from each of the complete
OR810 inventory's 81 generator cells, using only existing inventory metadata
and input hashes. Each cell has ten replicas and is keyed by follower
resource count, item count, leader-budget-row count and rho. This preserves
the one-resource cases' distinct 4/9/29 leader-budget counts. The pilot has 54
cases with at most 5 resources and 27 higher-resource controls. The source
inventory contains 270 one-resource cases, and 90 cases each with
2/4/5/9/15/29 resources; each of the 100/250/500-item sizes contains 270 cases.

The selection was frozen at 2026-10-29 03:17:29 UTC from the already frozen
inventory and source-file hash manifest. No active campaign logs, outcomes,
raw MPS models or solver were consulted. The minimum SHA256 rank selects
one case per cell, with a fixed namespace and the stem/AUX/MPS hashes as
inputs. [The selector](freeze_selection.py) records the exact rule and
refuses to overwrite a selection. Reproduce its content check with:

```sh
python3 -S research/lp-lp-cuts/results/phase2_density_pilot/freeze_selection.py \
  --inventory /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/full-or-inventory.json \
  --verify
```

The [plan](plan.json) is prospective and deferred. The first complete 810-case
AUTO/NONE comparison must finish and be analyzed, then the force-only
one-resource/2000-item extension must pass native validation. A new immutable
executable and private-library pin is required for all three matched arms:
NONE, unchanged full AUTO, and DENSITY-ONLY. The latter forces density while
disabling critical/vector/radial and cached vector primals; the existing
common environment disables other experimental families. All arms use
LP-LP, seed 0, 300 seconds including preparation, three concurrent jobs and
one solver thread, with configurations run sequentially. No work is launched
by these artifacts and no current experiment/default changes.

The 54 lower-resource cases can run first. A confirmed lost solve, material
runtime regression, unsupported coverage or soundness issue can reject
universal replacement before spending on the 27 higher controls or a larger
matrix. All selected refusals, zero deliveries and failures remain visible.
Report both cohorts and all structural strata separately. Because every cell
contains ten replicas, selecting one per cell gives a proportionate 10%
stratified pilot: one-resource cases are 27/81 versus 270/810, every other
resource class is 9/81 versus 90/810, and lower-resource cases are 54/81 versus
540/810. Pilot estimates may describe the population, but they are not measured
results for all 810 cases. One replica per cell cannot establish universal
coverage or noninferiority.

Pilot success requires a later complete 810-case matched comparison before any
older method is deleted. [The frozen rejection rules](plan.json) cannot turn
pilot success into proof of universal replacement. Hash selection uses
filenames only to identify prospective input cells; native activation must
remain structural, with no filename, file-size, runtime or outcome filter.
