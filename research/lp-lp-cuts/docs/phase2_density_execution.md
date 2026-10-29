# Deferred matched density-only pilot execution

The [prospective selection and rejection rules](../results/phase2_density_pilot/README.md)
remain unchanged. The executable controller is
[run_phase2_density_pilot.py](../scripts/run_phase2_density_pilot.py).
It never builds, creates a pin, publishes, deletes methods or starts the higher
cohort automatically. Source preparation is not a campaign launch.

Before `--execute`, root must finish and review the first full OR810 census,
write the shared `or810-auto-census-root-review.json` certificate using the
schema in `or810_review_gate.py`, and validate the changed native worktree with
`validate_phase2_density.py`. Native validation must report all six checks
passed: `hbs`, `ordinary`, `capi`, `mip_lp`, `density_force`, and
`auto_equivalence`. The validation JSON supplies the exact source commit and
native source hashes. It does not create a pin.

Root then creates a separate immutable executable/private-library pin from
that validated worktree. Required files are `highs-bilevel`,
`highs-bilevel.real`, private `libhighs.so*`, `manifest.json`,
`native-source-sha256.json` (identical to validation `native_hashes`) and
`highs-bilevel.git-commit` (identical to validation `source_commit`). The
manifest must cover the wrapper, real executable and libraries; every member
must resolve inside the private pin. Standard executable-wrapper and private
`LD_LIBRARY_PATH` rules apply. The controller also sets the private path in
every solver environment and checks `ldd` before execution and each arm.

Metadata-only inspection is safe while the first census is timing. It reads
only the committed pilot metadata and performs no pin, input, log or database
access:

```sh
python3 -B research/lp-lp-cuts/scripts/run_phase2_density_pilot.py \
  --campaign /home/tkleinert/bench-campaigns/lp-response-lungo-20261023 \
  --cohort lower_resources
```

After every gate passes and the machine is idle, an explicit root launch is:

```sh
python3 -B -u research/lp-lp-cuts/scripts/run_phase2_density_pilot.py \
  --campaign /home/tkleinert/bench-campaigns/lp-response-lungo-20261023 \
  --cohort lower_resources \
  --validation /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/phase2-density-validation-complete.json \
  --pin /ABSOLUTE/NEW/VALIDATED/PRIVATE/PIN \
  --execute
```

The controller takes an exclusive campaign lock, rejects nonfresh run names,
copies the exact 54 frozen inputs with both hashes checked, and freezes the
matched configuration before native preflights. All inherited `HBS_*` and
`HIGHS_COMPL_*` variables are removed before applying the common frozen plan
and arm overrides. AUTO leaves its five automatic parents and automatic
vector tuning children unset. DENSITY-ONLY forces the new one-resource/large
support while disabling critical/vector/radial and cached vector primals.
The new pin must differ from the first census pin. No old-pin times substitute
for a matched arm.

All 18 actual-profile known-objective preflights must pass. Then NONE, AUTO,
and DENSITY-ONLY run sequentially on the same new pin with seed 0, 300 seconds
including preparation, jobs 3 and one solver thread. All 162 lower-cohort logs
must have their completion footer. Completion preserves errors and refusals;
it is not a correctness or performance verdict. If a launch or arm fails,
evidence stays in place and the script refuses a blind rerun. Inspect exact
processes, inputs, parameters and pin before arranging any explicit recovery.

The lower completion marker is `phase2-density-lower54-campaign-complete.txt`.
Root must review correctness, binding/publication coverage and all frozen
replacement rejection rules before considering higher controls. To continue,
write an explicit lower review JSON with `reviewed_by: "root"`,
`continue_higher_controls: true`, `replacement_rejected: false`,
`lower_freeze_sha256` matching `phase2-density-lower54-freeze.json`, and
`lower_audit_artifacts_sha256` mapping each reviewed campaign-relative audit
artifact to its SHA256. Then use the same command with
`--cohort higher_controls --lower-review /ABSOLUTE/LOWER/REVIEW.json`.
The additional 81 logs remain a separate cohort. The controller never treats
pilot success as permission to delete other methods; a complete 810-case
matched comparison is still required by the prospective rules.

Pure guard checks, with no native execution:

```sh
python3 -B -m unittest discover -s research/lp-lp-cuts/scripts \
  -p test_phase2_density_pilot.py -v
```
