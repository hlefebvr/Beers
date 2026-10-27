# Declared private native first-LP captures

Seven successful captures; no native refusal. `COMPLETE.json` seals `points.json`
and `capture-metadata.json`. The latter records original input, source, helper,
header-dependency, pin, library, compiler and loader provenance. The binary is
`/tmp/capture_private_native_first_7dde0945a`; the immutable library is from
`/home/tkleinert/bench-pins/lp-slack-clause-cglp-7dde0945a`.

The profile is **DECLARED PRIVATE BUILD+SD PROFILE**, not untouched facade
equivalence. The standalone source constructs the normal LP-LP
`KktReformulation`, saves genuine raw data, calls `build_model()`, then
`configure(1,false,"choose",false,0)`. Unless already SD-exact, it calls
`prepare_sd_corners()` and `setup_sd_aggregate_root_template()`. It copies the
model and options into a private `Highs`, then invokes the existing shared
`capture_native_first_lp(target,1.)`. The shared observer stops at the exact
native `kFirstRootLp` event before later evaluation. Private heuristic effort
is disabled by that existing helper. No full facade `prepare()`, new production
flag, cut, candidate, custom branching rule or heuristic engine is added.

All native pin files and recorded native source hashes matched before capture;
`highs/` had no tracked difference from the pinned revision. The helper's
`ldd` resolved `libhighs.so.1` to that immutable pin, and its actual library
hash was checked. The control environment came from
`high7-slack-clause-cglp-plan.json`; other ambient `HBS_` variables were removed.
OMP/BLAS threads were one. All seven runs were sequential, with one-second
native requests and an external 20-second safeguard per process. There were
exactly seven native calls and no retries.

| Instance | Native iterations | Native seconds | Captured LP objective |
| --- | ---: | ---: | ---: |
| OR `_10` | 330 | 0.029280 | 17855.595278 |
| OR `_5` | 452 | 0.031283 | 18429.944311 |
| OR `_6` | 359 | 0.030377 | 17625.838294 |
| OR `_7` | 355 | 0.030232 | 18018.544733 |
| OR `_9` | 424 | 0.030656 | 18281.965657 |
| `pb6` | 98 | 0.008568 | 528.108578 |
| `sento1` | 148 | 0.014213 | 891.538224 |

Total native work was 2166 iterations / 0.174610 seconds. All captured native
statuses are `17` (Interrupt), expected after successful immediate capture.
The five OR full original KKT point vectors and named primal point maps are
exactly equal as parsed binary64 to the older qualified first-slot dumps.
This run establishes exact-event provenance for this declared current profile;
it does not claim that every current feature configuration shares its points.

All raw profits, paired resource coefficient/RHS rows, gate partners and saved
original names/values pass the existing affine screen's `bind_point`. Genuine
raw leader rows are also checked as coefficient/RHS **pairs** against the
original MPS. Their native order differs from lexical MPS row-name order. The
first Python validation incorrectly compared these row arrays by ordinal and
reported refusals after each already-successful native call. The initial
metadata is retained in `initial-validation-row-order-refusals.json`. The
assertion was corrected to compare paired multisets, and validation replayed
from the same seven raw JSON files without launching another native process.
`capture-metadata.json` separates original execution times from replay time.

The C++ source is
[`capture_private_native_first.cpp`](../../scripts/capture_private_native_first.cpp).
The explicit runner is
[`run_private_native_first_capture.py`](../../scripts/run_private_native_first_capture.py).
It does not compile or retry. Its `--replay-only` mode starts no native process.
This dataset is diagnostic guidance for a separately authorized comparison of
native-guided diagonal and affine cuts. It is not timing or runtime evidence.
