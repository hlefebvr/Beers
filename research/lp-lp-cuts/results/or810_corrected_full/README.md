# Corrected complete OR comparison: prospective setup

No campaign, native validation, pin creation or build has been launched by this
setup. The private corrected pin is deliberately TBD. All 810 original physical
input pairs and their original SHA-256 manifest are retained, with fresh result
names and fresh matched NONE/AUTO/DENSITY-ONLY measurements. The corrected
SD delivery kernel also affects NONE, so the earlier NONE results are not reused.

The original two-arm full census remains intact and is quarantined for
performance conclusions. Its two AUTO infeasibility failures were traced to SD
aggregate delivery emitting an invalid extra row; this does not establish a
failure of the new cut theorem. The historical invalid-reference eligibility
fix is separate. This corrected plan was prepared after knowing the original
failure, before any corrected-pin outcome. It retains every case and failure.
The earlier 81-case prospective pilot freeze remains unused: this full 810-case
third arm directly tests packing-only usefulness across all resource counts.

The three arms use the same corrected executable and private libraries, seed
zero, 300 seconds including preparation, jobs three/thread one, sequentially:

1. NONE disables all five new automatic gates and cached vector primals.
2. AUTO uses the unchanged automatic defaults, including cached-primal
   companions on the four/five-resource profiles.
3. DENSITY-ONLY disables the other new families and cached primals, and forces
   density bounds with the validated one-resource/large-model extension.

Manual experimental parents are off in all arms. Legacy branching, ordinary
heuristics and legacy network strategy settings remain matched. AUTO is a
portfolio bundle comparison, not a cut-only attribution. No old method is
removed by this plan; all 2,430 measurements, refusals, errors and regressions
must be retained and stratified by frozen resource/item metadata.

`plan.json` fixes the environment and stage boundary; `freeze.json` binds it
to the original inventory, input manifest and prior plan. The lean
[`run_or810_corrected_full.py`](../../scripts/run_or810_corrected_full.py)
adapter reuses the existing private-pin validation, completion and idle checks.
Without `--execute` it reads only small prospective metadata and creates nothing.

## Gates before any corrected native run

Root first archives and reviews the original failure and records
`or810-auto-census-quarantine-review.json` in the parent campaign directory:

```json
{
  "reviewed_by": "root",
  "reviewed_utc": "<ISO timestamp with timezone>",
  "original_results_quarantined": true,
  "authorize_corrected_validation": true,
  "known_failure": "sd-aggregate-delivery",
  "artifacts_sha256": {
    "<preserved audit>/flags.json": "<SHA-256>",
    "<preserved audit>/integrity.json": "<SHA-256>",
    "<preserved audit>/postprocess-complete.json": "<SHA-256>",
    "<preserved evidence archive>": "<SHA-256>"
  }
}
```

Paths are relative to the parent campaign and may refer to its preserved first
audit directory. This explicitly authorizes validation of the repair despite
the original known flags; it does not pretend those flags were cleared. The
old `require_root_review` clear-original-audit gate is intentionally not used.
No quarantine marker has been created by this source preparation.

Root manually validates the actual corrected worktree before pinning. Supply a
JSON validation certificate with `status: "passed"`, exact 40-character
`source_commit`, `native_hashes` matching the new pin's
`native-source-sha256.json`, and `checks` all true for:

```
hbs ordinary capi mip_lp density_force auto_equivalence
sd_aggregate_delivery original_failure_regressions
```

The last two checks cover sound SD aggregate row construction and the two real
full-census failures. Also validate the force-only one-resource/large-model
extension and unchanged automatic admission/cap arithmetic. The pin must have
the executable, private libraries, wrapper, manifest, native-source hashes and
commit sidecar; actual `ldd` resolution is checked before preflights. These
certificate fields document completed checks; they must not be set true before
the corresponding checks pass. No native executable is built by the adapter.

## Explicit launch and mandatory stop

After root review, correction tests and pin verification, run the adapter with
`--stage paired --pin <new private pin> --validation <completed certificate>
--execute`. It checks quarantine evidence, frozen inputs and an idle box, then
freezes the new pin/configuration under the new child campaign:

```
/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/or810-corrected-full
```

It runs twelve known-objective preflights on the actual NONE/AUTO profiles,
then the two complete arms. Exact result names in the existing evaluation
worktree are `lp-or810-corrected-full-none-s0-300` and
`lp-or810-corrected-full-auto-s0-300`. It writes
`paired-campaign-complete.txt` and stops. No third-arm native work, analysis,
ingestion or publication is automatically launched. Recovery needs explicit
review; the adapter never silently resumes or overwrites an existing run.

Root then audits all 1,620 corrected logs, paired and historical status/bound
checks, full coverage, refusal counters, pin/input/config identity and the two
original failures. The old two-arm analyzer has hardcoded prefixes/paths and
needs an explicit adapted wrapper for this child campaign; do not point it at
new results unchanged. Keep the complete original and corrected audit evidence.

Only after that audit passes, root records `paired-root-review.json` in the
child campaign with `reviewed_by: "root"`, timezone-bearing `reviewed_utc`,
`audit_clear: true`, `proceed_density_only: true`, `paired_runs` equal to the
two exact result names in NONE/AUTO order, and `paired_freeze_sha256` equal
to the hash of `execution-freeze.json`. Its `artifacts_sha256` maps child-relative
paths to the complete paired `analysis.json`, `integrity.json`, `flags.json`
and any additional reviewed evidence. The five authoritative artifact paths
`paired-audit/analysis.json`, `paired-audit/integrity.json`,
`paired-audit/flags.json`, `paired-audit/postprocess-complete.json` and
`paired-audit/archive-manifest.json` are mandatory. Flags must be empty,
integrity must retain all 1,620 records/logs, 810 pair checks and twelve
preflights, and postprocess must report a clear, complete 1,620-log archive
whose bytes still match its hash. `paired-analysis-ready.txt` must exist with
no `paired-REVIEW-REQUIRED.txt`. The read-only
[postprocessor](../../docs/or810_corrected_analysis.md) creates these audit
artifacts after the timing/idle gate and stops for this root review.

The explicit `--stage density ... --execute` invocation then requires the
same pin, native certificate, prospective plan and physical input hashes,
runs six actual-profile known-objective preflights, and executes all 810
`lp-or810-corrected-full-density_only-s0-300` cases. It stops for a final
three-arm audit and simplicity decision. It never removes methods or publishes
results. Existing full-history and targeted-finalization requirements continue
to apply; also reconcile the separately documented historical derived metrics
before any dashboard export.
