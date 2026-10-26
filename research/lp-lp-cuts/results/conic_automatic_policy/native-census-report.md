# Complete LUNGO raw packing census, 2026-10-26

All 264 selected models across 20 families were loaded and inspected, without
family or filename filtering. There are 73 strict native packing matches:
47 scalar and 26 multi-resource. All 73 admissions and the proposed policy
guards pass an independent exact MPS/AUX verification. The remaining 191
models have recorded native structural refusals. There are no missing inputs,
loader failures, missing detector records, or nonzero detector exit status.

The proposed automatic LP-LP class admits **seven**, not five, models. In
addition to the measured OR15 group it includes `pb6.dat-50` and
`sento1.dat-50`. These two need the same complete profile measurement before
automatic activation. No item-count threshold or instance-name exception was
introduced to remove them.

## Complete matching-family counts

| Family | Selected | Scalar matches | Multi-resource matches | Proposed LP-LP class |
|---|---:|---:|---:|---:|
| knapsack-interdiction/kp | 30 | 30 | 0 | 0 |
| knapsack-interdiction/inter-kp | 2 | 2 | 0 | 0 |
| knapsack-interdiction/cclw | 2 | 2 | 0 | 0 |
| multidimensional-knapsack-interdiction/or | 35 | 13 | 22 | 5 |
| multidimensional-knapsack-interdiction/imkp | 4 | 0 | 4 | 2 |
| Other 15 selected families | 191 | 0 | 0 | 0 |
| Total | 264 | 47 | 26 | 7 |

Every selected member of the five matching families is admitted by one of
the two strict native detectors. Family labels are reporting metadata only.
All 20 family summaries and all 264 per-model records are in
`native-census.json`; refusal reasons and raw driver output are preserved.

## Proposed automatic-class members

The rule remains strict native multi-resource packing structure, LP-LP mode,
`1<=items<=128`, `6<=resources<=32`, and `2<=leader_budgets<=64`.

| Instance | Items | Resources | Leader budgets | Profile evidence before this census |
|---|---:|---:|---:|---|
| OR30x100-0.50_10.dat-50 | 100 | 15 | 15 | OR15 cohort |
| OR30x100-0.50_5.dat-50 | 100 | 15 | 15 | OR15 cohort |
| OR30x100-0.50_6.dat-50 | 100 | 15 | 15 | OR15 cohort |
| OR30x100-0.50_7.dat-50 | 100 | 15 | 15 | OR15 cohort |
| OR30x100-0.50_9.dat-50 | 100 | 15 | 15 | OR15 cohort |
| pb6.dat-50 | 40 | 15 | 15 | Additional class member; profile measurement required |
| sento1.dat-50 | 60 | 15 | 15 | Additional class member; profile measurement required |

Proposed automatic MIP-LP admission is zero by the mode rule. This census
does not build a target KKT model or validate actual MIP-LP cut delivery.
Original integer MPS types are interpreted under the selected continuous
LP-LP relaxation, as in the detector contract.

## What the old 69-row audit missed

The older dimensional audit covered 34 KP/inter-KP/CCLW plus 35 OR models.
All 69 are confirmed native packing matches. The complete scan discovers
four additional matches in the previously uninspected imkp family:

| Instance | Items | Resources | Budgets | New automatic candidate? |
|---|---:|---:|---:|---|
| pb6.dat-0 | 40 | 29 | 1 | no |
| pb6.dat-50 | 40 | 15 | 15 | yes |
| sento1.dat-0 | 60 | 29 | 1 | no |
| sento1.dat-50 | 60 | 15 | 15 | yes |

All four have exact bijective unit gates and positive full-support resources.
For `pb6.dat-50`, profits range 2–238, follower coefficients 1–990, and
resource capacities 1748–4766. For `sento1.dat-50`, profits range 2–974,
follower coefficients 1–999, and capacities 4000–6000. Their corresponding
`.dat-0` models are excluded by the single-budget condition; names do not
enter that decision.

The new eligible models participated in an older negative packing-policy/
pair/aggregate experiment. That is a distinct configuration and does not
establish the behavior of the present conic/slack/radial profile. Conversely,
the OR15 repeats alone cannot justify claiming performance for these two
additional class members. Keep the generic seven-model class and measure its
additional members, rather than add an outcome-driven item-count cutoff.

## Isolated detect-only build and honest validation scope

The census executable was compiled against the preserved
`83b321b637bc796bad00c5554bb3d4cfa965635d` headers and private library at
`/home/tkleinert/bench-pins/conic-policy-detector-83b321b63`. It did not use
the concurrently modified worktree headers or build library. GCC 11.4.0
compiled it successfully. All 74 archived-header dependencies actually used
by compilation match the corresponding git83 blobs; the complete archived
header manifest contains 710 files.

The wrapper sets `LD_LIBRARY_PATH` to that private pin only. Recorded `ldd`
output confirms that `libhighs.so.1` resolves to the preserved
`libhighs.so.1.15.1`. An empty-input run succeeds, and the driver has no
undefined `Highs::run` symbol. Its source loads MPS/AUX and calls only raw
structural detectors; it never constructs a KKT model or invokes an LP/MIP
solve. All pinned source/config/archive/binary/library hashes checked after
the census remain unchanged.

This inherited library had a passing core build and four passing focused
conic tests, but its separate MENU test failed. It is explicitly **not** a
fully validated benchmark solver. The source, headers and ABI were sealed
for this read-only detector purpose. Subsequent validation of a newer MENU
fix does not retroactively change this pin's validation record. The independent
exact verification of all admitted source models is separate evidence for
the reported structural classifications, not performance evidence.

Key SHA256 values:

- Detector binary: `49f3021944ce580a1b8cb3f65e37de0f33cedc45aa7ad5901ed18616c0c5a9b9`
- Private library: `f0615bcdef317ddfe70363f3e689174fbba53bfed65bd532aaeadf20ed15b4d9`
- Preserved header archive: `d3938a39e578dbd95c888e7138cbacd15d36fba361ac87f3f6328806db4a94e2`

## Retained evidence and verification

`detector-provenance/` contains the actual driver, compiler argv/version,
compile output/result, generated HConfig, inherited CMakeCache/source note,
wrapper, dependency and header manifests, linked-library hashes, raw `ldd`,
undefined symbols, and the complete pin manifest. The actual ELF/library and
full header archive remain in the immutable private pin; their hashes and
paths are recorded rather than adding large binaries to the research tree.

`native-census.stdout.log` and `.stderr.log` retain raw output.
`native-census-verification.json` records independent exact checks of profits,
boxes, normalized positive packing resources/budgets, exact unit bijective
gates, input hashes, dimensions and all seven eligibility decisions. Scalar
and multi-resource detectors are distinguished, and every mode guard is
checked. The 191 native refusals are preserved, not independently rederived
by the verifier.

The native invocation is recorded in the design protocol; independent replay
of admitted structures uses no numerical packages or optimization calls:

```bash
python3 -S research/lp-lp-cuts/scripts/verify_conic_native_census.py --census research/lp-lp-cuts/results/conic_automatic_policy/native-census.json --old-metadata research/lp-lp-cuts/results/native_validation_auto/structure-audit.json --pin-manifest /home/tkleinert/bench-pins/conic-policy-detector-83b321b63/manifest.json --output research/lp-lp-cuts/results/conic_automatic_policy/native-census-verification.json
```

No native policy change or commit was made by this task. Automatic profile
selection remains a root decision after reviewing the complete seven-member
performance evidence and current solver validation.
