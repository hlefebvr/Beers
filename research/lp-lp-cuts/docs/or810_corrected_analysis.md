# Corrected full810 paired audit and archive

This source preparation has launched no controller, build, solver, benchmark,
database scan or publication. It follows the corrected prospective
[three-arm plan](../results/or810_corrected_full/README.md). The original
full-census evidence remains quarantined and unchanged.

Root may explicitly queue the read-only postprocessor once the corrected
NONE/AUTO run has been launched:

```bash
python3 -u research/lp-lp-cuts/scripts/finish_corrected_or810.py \
  --campaign /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/or810-corrected-full \
  --solver-repo /home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree \
  --validation <actual completed corrected-native-validation.json>
```

Run from the task solver worktree. The command does not create a pin, build
native code or launch measurements. Before reading prospective metadata, raw
logs or databases, it waits for `paired-campaign-complete.txt` with `complete`,
no actual benchmark/native/build process, and one-minute load at most 1.5.
It recognizes the corrected runner with Python interpreter flags. `--once`
checks that gate and stops immediately while it is closed. It writes only a
small process/load wait report while timing remains active.

After the gate, it creates a fresh `paired-audit/` directory; an existing audit
is never overwritten. It collects exact-name historical references read-only
from the canonical and task databases. The entire quarantined original census
and current corrected-census prefixes are excluded from independent reference
envelopes. Existing exact `invalid` tags exclude all endpoints while retaining
full rows, tags, notes and source provenance in rejected evidence. There is no
filter based on timing or agreement. The unchanged 35-case supplement is
included, with its provenance. Missing independent references remain explicit;
paired internal agreement is not an independent proof.

[`analyze_corrected_or810.py`](../scripts/analyze_corrected_or810.py) reuses the
first census's failure-retaining parser, diagnostics, comparisons and coverage
calculations, without changing the original analyzer's layout or semantics.
All 1,620 planned records and all 810 cross-bound/status pairs remain present.
Missing/malformed logs, errors, timeouts, refusals and regressions cannot alter
membership. It verifies the prospective plan, original inventory/input hashes,
actual profiles/parameters, twelve actual-profile known-objective preflights,
new execution freeze, immutable executable/library hashes, validation certificate
and native source at the **new pin's recorded commit**, rather than HEAD or the
old timing commit. It checks NONE for zero new producer rows and cached primals,
and records AUTO's actual activation, delivery and refusal evidence.

The two original SD-delivery failures have explicit per-arm status/bound records.
Failure to return a finite feasible incumbent on either case requires review,
in addition to all ordinary paired/historical consistency checks. Results are
stratified by frozen resource count, item size and rho, including joint cells;
common-solved shifts 1/10, gained/lost solves and all-case time/gap measures
retain every case. Numerical/runtime evidence and unresolved metadata,
parameter, reference, status or bound flags block a clear audit. An unexpected
metadata-stage exception triggers a salvage pass that writes all planned
records and flags before returning failure.

The controller archives every available quiet log, requiring exactly 1,620 for
a clear report, together with params/provenance, prospective plan/freeze,
execution freeze, all actual-profile preflights, input/inventory hashes, new
pin metadata, validation certificate, exact native source from the new pinned
commit, scripts/parser, complete references/rejected provenance, flags, table
and reports. It also includes the original quarantine review and its hashed
preserved evidence, including the original evidence archive. Executables,
shared libraries, databases and credentials are excluded. A SHA-256 member
manifest and the archive's own hash bind the result.

Outputs include `analysis.json`, `integrity.json`, `flags.json`,
`per-instance-table.md`, `audit-review.json`, `archive-manifest.json`,
`corrected-paired-or810-evidence.tar.gz` and `postprocess-complete.json`.
Collector/analyzer/archive errors retain available evidence and produce
`paired-REVIEW-REQUIRED.txt`. A clear audit produces `paired-analysis-ready.txt`
and still stops for root review. The controller never creates
`paired-root-review.json`, launches DENSITY-ONLY, ingests data, exports the
dashboard or publishes anything. Full historical metrics and aggregates must
be reconciled separately before future dashboard export.

`test_corrected_or810.py` uses only synthetic files/databases and an in-memory
810-case pair. It checks retention under deliberate failures, NONE leakage,
the original regression guards, reference exclusions with rejected provenance,
the timing gate, actual runner detection, metadata-failure salvage, and an
archive containing all 1,620 synthetic quiet logs without binaries/databases.
