# Complete OR810 analysis and archival plan

Prepared during the sequential OR810 AUTO/NONE timing run. This preparation
performs no builds, solver runs, active-log scans, database ingestion, dashboard
writes, or publication. The evaluation repository's curated-benchmark skill
and measurement reference govern interpretation.

The frozen cohort is **all 810** named AUX/MPS pairs in the authoritative OR
source directory. The earlier expectation of 870 was corrected by inventory,
not by excluding outcomes. Every arm retains 810 records. Item sizes 100, 250
and 500 each contribute 270 cases. Raw resource counts 1 contribute 270, and
2, 4, 5, 9, 15 and 29 each contribute 90. Raw resources come from the frozen
inventory and must not be inferred from the filename's leading OR number.

`or810-auto-census-plan.json` and its freeze declare sequential NONE then AUTO,
seed zero, 300 seconds including preparation, three concurrent jobs, one
solver thread, the same validated private `lp-density-auto-4b8b86f00` pin, and
12 actual-profile known-objective preflight passes. AUTO includes cached
primal companions for the four/five-resource automatic price profiles. This
is a comparison of the complete automatic bundle with all five new gates off;
it does not isolate the effect of cuts alone. Legacy branching and heuristics
retain the frozen settings.

## Entry point and timing gate

The task-local prepared entry point is
`/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/finish-or810-auto-census.py`.
It imports [`finish_or810_campaign.py`](../scripts/finish_or810_campaign.py).
Root must explicitly start it after source review. Preparation does not queue
or start the controller.

Before opening raw logs, the controller requires the campaign's `complete`
marker, no actual native/CPLEX solver, benchmark runner or build/compiler
process, and one-minute load at most 1.5. Its wait loop reads only process
metadata and the completion marker. A 30-second sleep keeps it lightweight.
`--once` checks the gate and exits immediately if it is closed. No solver is
launched at any stage.

## References and complete failure retention

[`collect_or_references.py`](../scripts/collect_or_references.py) queries the
live authoritative database and the task's full database copy using SQLite
`mode=ro`. It selects exact inventory names and requires explicit LP-LP
relaxation metadata. It retains rejected rows with reasons, source run/config
metadata, CPLEX baseline-tag lookup results separately for each database, and
all coverage holes. Current campaign rows are excluded from recorded reference
evidence. Runs carrying the existing exact `invalid` curation tag have every
endpoint excluded from reference envelopes; their complete rows, original
endpoints, notes, tags and source databases remain in rejected provenance.
This uses recorded validity curation, not observed performance or whether an
endpoint agrees with the new run. Absence of a CPLEX baseline tag in the task copy does not prove
absence in the live database or elsewhere. There are no new CPLEX solves.
The initial 35-case previously audited interval file supplements the collected
rows; it never substitutes for all-810 coverage reporting. Historical databases
lack per-input hashes, so exact-name historical membership is explicitly
qualified rather than described as a hash-verified independent proof.

[`analyze_or810_plan.py`](../scripts/analyze_or810_plan.py) reuses the native
final-main-report parser and timing convention. Parser exceptions are caught
per case. Every planned case gets a record, even for a missing/malformed log,
numerical failure, kill or unexpected status. Raw evidence lines, log hashes,
parameters and family diagnostic rows remain available. It writes the full
analysis, integrity, flags and all-case table **before returning failure**.
There is no abort on the first bad case and no outcome-based membership filter.

The audit checks frozen plan/inventory/profile/input hashes, pin/library
hashes, preflight membership, actual parameters and all 810 pairwise cross-bound
guards. The pin's native source hashes are checked with `git show` at the
recorded pinned commit. Current worktree HEAD may already contain phase-two
source changes and is never substituted for the timed source. NONE requires
zero new producer delivery counters, no vector cached-primal events and no
new-family diagnostics. AUTO retains all family events, row counts, numeric
fields and refusal reasons. Quiet automatic detector refusals cannot be
reconstructed from absent lines and are reported as unavailable.

Finite historical endpoints are checked separately, including one-sided
intervals. Optimal objective disagreements, infeasibility against a paired or
recorded feasible incumbent, primal/dual cross-bound violations, own-bound
violations, unexpected statuses, clocks, exits, and numerical evidence require
review. Timeout incumbents may differ. Internal on/off agreement is not an
independent proof of soundness.

The report includes complete status/solved counts, named gained/lost solves,
common-solved shifted geometric means at shifts one and ten, faster/slower
counts, all-case time/gap statistics, capped all-case time means with explicit
missing-data handling, and per-instance bounds/gaps. Subgroups are fixed by
inventory resource count, item count and filename rho, including their joint
cells. Common-solved metrics are labeled as such; every failure/regression
remains in the main report and table.

## Archive and finalization review

After auditing, including when flags remain, the controller archives every
available campaign log and requires exactly 1,620 for a clear completion.
The evidence archive contains params, freeze/inventory/input hashes, actual
preflight logs, pin/library hash metadata, `ldd`, CMake/source metadata,
exact native source files from the pinned commit, analysis scripts, the
parser, complete reports and reference coverage. A SHA-256 manifest records
each member and byte count. Executables, shared libraries, credentials and
database files are excluded. A numerical/soundness flag produces a
`REVIEW-REQUIRED` marker and blocks finalization for root review. Cases must
never be dropped or validation overridden to clear it.

The controller **never publishes**. It prepares `finalization-review.json`
and a complete evidence archive under `or810-auto-census-analysis/`. The review
compares the live and task database's labels, per-run instance counts and
fingerprints of all stored status/bound/time/node/gap rows. Immediately before
publication, recheck the full live history and all ingestable params directories.
Do not export an incomplete database or ingest unrelated pending runs. When
unrelated pending runs exist, use explicit targeted ingestion against a complete
database; keep those directories in place.

Use explicit paired comparators: NONE against AUTO for reverse bookkeeping,
and AUTO against NONE. The generic frozen finalizer assumes an arm called
`control` and is unsuitable without adapting this mapping. Disclose partial
independent-reference coverage, bundle semantics and all regressions in notes.
Inspect each complete run's bytes: the standard finalizer has a 20 MiB guard.
All 810 logs per arm are deliberately retained; if a size exception is needed,
record that decision before using `--force`, which also regenerates provenance.
Do not use `--force` to bypass any soundness or completeness gate.

Stage only the two complete run directories and logs/params/provenance,
required `.gitignore` exceptions, `results/overrides.json`, and `site/data.json`.
Never stage derived databases, binaries or secrets. Verify all 1,620 logs are
tracked and both new run labels plus all prior live history survive export.
Commit/push and dashboard changes remain the root's reviewed finalization step.

## Source-only verification

`test_or810_analysis.py` uses only small synthetic files/databases and an
in-memory 810-case pair. It checks malformed parser retention, missing-log
retention, density evidence, numerical evidence matching, all-810 cross-bound
guards, infeasibility against a timeout incumbent, strict LP-LP metadata, and
reference rejection/coverage holes. AST parsing and these controls require no
build, real benchmark log scan or solver run.
