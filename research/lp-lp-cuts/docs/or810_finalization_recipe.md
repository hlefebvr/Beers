# Reviewed OR810 finalization

Prepared from source while timing is active; none of the operations below has
been executed. The evaluation repository's curated-benchmark skill governs
publication. This recipe records the authorized complete campaign on the
existing task branch and draft PR; it does not merge either repository.

The two exact target directories are:

```
lp-or810-auto-census-none-s0-300
lp-or810-auto-census-auto-s0-300
```

Use them as each other's explicit comparator. NONE is the reverse comparison
for bookkeeping. AUTO includes the certified cached-primal companions for the
four/five-resource profiles, so label this as the automatic bundle versus all
five new gates off. Independent historical reference coverage is partial and
must be disclosed. Report the complete 810 cases, including every timeout and
regression, with common-solved shifts 1/10 and gained/lost solves.

## Completion and root review

Wait for the already queued postprocessor. Before touching databases, metadata
or the dashboard, root reviews `or810-auto-census-analysis/analysis.json`,
`integrity.json`, `flags.json`, `per-instance-table.md`, reference coverage,
mechanism coverage, archive manifest and `finalization-review.json`. All 1,620
records/logs and 12 actual-profile preflights must be present, with no unresolved
soundness, status, parser or parameter flags. The archive must contain every
quiet log. A `REVIEW-REQUIRED` marker is a stop to investigate, not a flag to
delete merely to proceed.

The shared read-only [`or810_review_gate.py`](../scripts/or810_review_gate.py)
ties subsequent work to the exact reviewed files. Its `--template` mode prints
an **unapproved** template and never writes a marker. After actual review, root
records `or810-auto-census-root-review.json` with:

- `schema_version: 1`, absolute `campaign`, `reviewed_by: "root"`,
  `audit_clear: true`, and a timezone-bearing ISO `reviewed_utc`;
- `campaign_plan_sha256` and `artifacts_sha256` from `audit_snapshot(campaign)`;
- six exact artifact keys: `analysis.json`, `integrity.json`, `flags.json`,
  `postprocess-complete.json`, `archive-manifest.json`, and
  `finalization-review.json`, all inside `or810-auto-census-analysis/`.

`require_root_review(campaign)` rejects missing/stale markers, changed plan or
artifacts, mismatched integrity, an incomplete archive, changed archive bytes,
and unresolved database/pending-directory review. It launches no native code
and opens no raw solver logs or databases. It is also used by phase-two work.
No review marker is created as part of this source preparation.

Immediately before finalization, inspect actual solver/runner/build processes
with `finish_or810_campaign.active_measurement_processes()` and require none.
Do not launch phase-two builds or timing while finalizing/analyzing this run.

## Preserve the complete database

Set task-specific paths, with `campaign` equal to
`/home/tkleinert/bench-campaigns/lp-response-lungo-20261023` and `evaluation`
equal to its `evaluation-worktree` child. The canonical database is
`/home/tkleinert/repositories/bilevel-benchmarks/results/runs.db`.

1. Inspect both git worktrees and all `results/*/params.json` directory names.
   Keep unrelated pending directories in place. Take SQLite `Connection.backup`
   backups of the canonical and task databases into the campaign directory;
   copying a live SQLite file directly can omit WAL contents. Save pre-edit
   copies of `results/overrides.json`, `site/data.json` and `.gitignore` there.
2. Re-run `finish_or810_campaign.database_plan(campaign, target_names)` read-only
   and save its output. Require every canonical historical label, instance count
   and result fingerprint in the task database. If history differs, resolve the
   differences before export; do not replace either database with the other
   without preserving runs unique to it.
3. Also retain a logical snapshot of **all** old instance-result columns,
   including root/statistical metrics. For each old label, obtain its run ID,
   select every `instance_results` column except `run_id`, order by `instance`,
   and hash JSON-encoded rows. Store run metadata separately. IDs can differ
   between databases, so compare logical labels/rows. Curation changes from KV
   are intentional metadata updates and must be reviewed separately.
4. After each following mutation, require every old logical result fingerprint
   unchanged. Require both new labels with exactly 810 results. Check all old
   run labels and row counts in the final static export as well; a nondecreasing
   dashboard run count alone cannot prove history preservation.

The existing generic frozen finalizer assumes an arm called `control`, and its
integrity schema differs from the OR810 analysis. Do not invoke it unchanged.
The standard `bench.sh finalize` / `finalize_run.py` **always ingests every
result directory**, including unrelated unfinished ones. `--no-push` still
writes API metadata and commits. Its completion check counts available logs,
not the expected 810. Use targeted ingestion below instead.

## Targeted provenance, curation and export

From the task evaluation checkout, generate both pairwise comparisons with
explicit names and save their stdout at shifts one and ten:

```bash
python3 compare_runs.py --shift 1 new=lp-or810-auto-census-auto-s0-300 base=lp-or810-auto-census-none-s0-300
python3 compare_runs.py --shift 10 new=lp-or810-auto-census-auto-s0-300 base=lp-or810-auto-census-none-s0-300
python3 compare_runs.py --shift 1 new=lp-or810-auto-census-none-s0-300 base=lp-or810-auto-census-auto-s0-300
python3 compare_runs.py --shift 10 new=lp-or810-auto-census-none-s0-300 base=lp-or810-auto-census-auto-s0-300
```

Write each `PROVENANCE.txt` using its actual `params.json`, the actual common
pin's `source.txt` (not a guessed per-run `bench.sh` pin), the frozen input/pin
hashes, preflight count, complete-audit/archive paths and hashes, the reviewed
verdict, and both corresponding comparison outputs. Include exact env settings,
unset automatic defaults, seed zero, 300 seconds including preparation,
jobs three/thread one, partial historical references and bundle semantics.

Fetch and validate current dashboard KV overrides with the evaluation module's
`sync_overrides.fetch_overrides` / `validate`. Save a campaign-local snapshot,
compare it with the versioned mirror, and resolve differences before syncing.
Use `post_override` for only the two reviewed run labels' `notes` and `tags`,
never a whole-store replacement. Keep baseline lineage tags on old runs.
Write the validated full response to `results/overrides.json`, preserving all
other labels/fields. Require working authentication; a local-only override
must not be described as published. Never print credentials/headers.

Ingest **only** the two requested directories into the already complete task
database; the CLI supports positional targets:

```bash
python3 dashboard/ingest.py --db results/runs.db lp-or810-auto-census-none-s0-300 lp-or810-auto-census-auto-s0-300
```

This preserves historical result rows and replays the full overrides mirror.
Inspect the saved before/after logical history and new counts, then export:

```bash
python3 dashboard/export_static.py
```

Do not run a general ingest as a shortcut. If another campaign is pending,
its presence is not permission to publish it.

## Explicit staging and commit

Inspect the full bytes per run before staging. All 810 quiet logs per arm are
deliberately retained regardless of size or outcome. Record any size above the
standard finalizer's 20 MiB threshold as the full-census evidence exception in
provenance. This manual route does not use `--force`; in the standard finalizer
that option also overwrites provenance and is not a correctness override.

Append exactly the two new `!results/<name>/` exceptions **below** `results/*`
in `.gitignore`. Do not sort/rewrite unrelated ignore rules. Stage only:

```
.gitignore
results/lp-or810-auto-census-none-s0-300/
results/lp-or810-auto-census-auto-s0-300/
results/overrides.json
site/data.json
```

Use exact paths with `git add`; inspect the index and require exactly 1,620
tracked `.log` files across the target directories, plus both params/provenance
files. Exclude `runs.db`, executables, libraries, credentials and unrelated
results. Review export history against the pre-edit complete snapshots, commit
and push the existing evaluation feature branch, and update its draft PR.
No integration-branch merge is implied. Save a campaign-local completion JSON
with commit, target names, tracked-log count, archived-evidence hash, old/new
history counts and preservation checks. Actual live deployment must be reported
according to the branch/deployment state; a draft PR is not a main deployment.

The evidence archive was created before final provenance. Keep it immutable;
the two committed run directories preserve final provenance. An optional
supplement may archive final provenance/completion metadata under a new name.
