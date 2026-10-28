# Frozen resource-price cap campaign

This archive records the validated CAP experiment at source commit
`7777ad96827649158ef66de694c42a6cbfc8421f`. The full experiment has four
single-cut arms, seven fixed cases, and paired seeds 0, 1 and 2: 84 timing
logs at 300 seconds including preparation, at most three single-threaded
jobs. The cases are OR30x100-0.50 variants 5, 6, 7, 9 and 10, pb6, and
sento1, each with the `.dat-50` suffix. The immutable pin is
`/home/tkleinert/bench-pins/lp-resource-price-cap-7777ad968`.

The arms are off (`control`), corrected native-guided diagonal one row
(`native-policy`), box resource-price cap (`box`, no guidance LP), and
packing-LP-guided resource-price cap (`packing-upper`). All other experimental
families are disabled in the plans. No incumbent cutoff, candidate injection,
branching change or plunge change is part of the experiment. The cap is a
cheap strong/weak-duality and Slater specialization; no novelty claim is made.

## Predeclared correction and lineage

The original CAP draft had three arms. Before any CAP preflight or timing,
the failed focused test exposed a sparse-row-offset bug in the new packing
guidance LP and the same bug in native diagonal guidance. Appending zero to
the LP backend's existing `start_{0}` shifted rows and dropped the final
row. Both builders were corrected before this pin, and the corrected native
one-row arm was added to the plan before any CAP preflight or timing.
The archived `DRAFT` filenames retain their preparation names; their current
contents are the amended four-arm plans, not evidence of a later selection.

Earlier native timing used bugged guidance. Its independently checked cuts
remain valid, but that timing cannot stand in for corrected guidance. The
original failure and old-builder failing control remain in
[the row-offset regression archive](../packing_guidance_row_offset_regression/README.md).
The related core-consumption LP builder has a queued regression/repair after
all CAP timing; it is disabled in every CAP arm. Its uncommitted test edit
does not alter the pinned executable or private library.

## Validation and evidence

All six validation commands exited zero: Release configure/build, 52
focused tests, 238 registered `hbs` tests, 116 ordinary HiGHS cases with
2071 assertions, and one C API test. Logs are compressed under
[`validation/`](validation/), together with reviewed source hashes and the
controller scripts. The source-ready record describes the checkpoint before
full validation; the validation summary and logs record its completed result.

All 14 actual seven-case, 20-second mechanism checks delivered exactly one
requested row: seven packing-upper cap rows and seven corrected native
diagonal rows. Their exits were all time limits (3), as expected for these
diagnostics. All mechanism logs and the summary are retained under
[`mechanism/`](mechanism/summary.json); this is delivery evidence, not timing
evidence.

The actual-configuration known-objective preflights all passed: 24 for seed
zero here and 48 for seeds one and two in
[the repeat archive](../high7_resource_price_cap_repeat/README.md). All 72
preflight logs are retained. Pin metadata includes the executable/library
manifest, private library resolution, CMake source cache and native source
hashes. Binary payloads are intentionally omitted. The
[archive manifest](validation/archive-manifest.json) records source paths,
byte counts, source SHA-256 and archive SHA-256 for the additional frozen
validation, mechanism and repeat-preflight files.
Raw preflight output and CMake cache whitespace are preserved byte for byte;
the generated evidence therefore retains its original trailing whitespace.

## Completed result audit

Seed zero has 28 complete finalized logs and seeds one/two have 56 complete
finalized logs. All controller analyses, integrity records and per-instance
tables are retained. The [independent combined audit](../high7_resource_price_cap_audit/README.md)
includes every outcome, 168 reference-interval checks and all 462 cross-arm/
seed bound-consistency pairs, with no flags. Control, corrected native and
packing-upper solve 20/21 observations each; box solves 18/21. Timing is
mixed across seeds and provides no clear CAP benefit. Default-off status
remains appropriate; no seed-zero-only verdict or activation is made.

Raw timing logs, parameters and provenance live in the evaluation repository
under `results/lp-high7-resource-price-cap-*-s0-300` and
`results/lp-high7-resource-price-cap-repeat-*-s{1,2}-300`. The campaign
controllers own their analysis and finalization; this archive does not
launch, interrupt or integrate any experiment. All flags remain default off.
