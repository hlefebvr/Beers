# Frozen density resource-price experiment

The 42-run on/off experiment is running on the immutable executable and
private-library pin
`/home/tkleinert/bench-pins/lp-density-price-bound-abb23f8bd`, source commit
`abb23f8bda5429d1f15be5f6e678a75143b149b4`. This archive contains frozen
setup evidence only. Active timing logs have not been inspected for this
checkpoint, and no runtime verdict is made.

The frozen cohort has seven 15-resource cases: OR30x100-0.50 variants 5,
6, 7, 9 and 10, pb6 and sento1, each with the `.dat-50` suffix. The arms
are control and `HBS_DENSITY_RESOURCE_PRICE_BOUND=1`, paired at seeds 0,
1 and 2. Each run has a 300-second limit including preparation, at most
three concurrent jobs, and one solver thread. The remaining experimental
families are disabled by the plan. There are no candidate, branch or plunge
changes. This is known rowwise continuous-knapsack dual-bound machinery;
the producer remains default off.

Before the first mechanism or timing run, the
[scheduling record](evidence/density-price-bound-scheduling.json) froze the
draft plan and pipeline hashes. Both the original
[draft](evidence/high7-density-price-bound-DRAFT-plan.json) and the
[pin-bound plan](evidence/high7-density-price-bound-plan.json) are retained.
The [pipeline](evidence/run-high7-density-price-bound.py), frozen campaign
runner, input manifest and pin metadata are archived under `evidence/`.

The final-source validation record reports successful Release
configure/build, four focused tests, all 242 registered bilevel tests,
116 ordinary HiGHS cases with 2071 assertions, and one C API test. It
records unchanged native source hashes and an HConfig hash matching the
final source HEAD. All validation logs, including the preliminary focused
build logs, are retained under [validation](evidence/validation/status.json).
No validation is rerun during timing.

All seven five-second mechanism checks delivered 15 density rows each,
with zero auxiliary LP calls. The pipeline independently bound all 105
published caps to original named resource rows and checked their exact
strict-capacity certificates before timing. The full proof records and
seven raw mechanism logs are retained under
[mechanism](evidence/mechanism/summary.json). This establishes actual
delivery and certificate validity, not a main-root-bound or runtime gain.

All 36 actual-configuration known-objective preflights passed: six
references for each of the six arm/seed configurations. Their summary and
every log are retained under [preflight](evidence/preflight/summary.json).
The pin evidence records executable/library SHA-256, private library
resolution, source hashes, source/build paths, commit and CMake cache.
The executable and library payloads are omitted; the small shell wrapper
is retained. Log/cache compression preserves original bytes.
The [archive manifest](evidence/archive-manifest.json) records source and
archive SHA-256 and byte counts for every copied file.

The existing pipeline owns completion, analysis and finalization. After all
42 logs finish, it will copy its standard artifacts into this result
directory; the frozen `evidence/` namespace avoids conflicts with those
copies. The subsequent independent audit must include every arm, case and
seed, all failures and regressions, final main statuses/exit codes/bounds,
reference intervals, all 105 cross-outcome pairs, and paired timing metrics
at shifts 1 and 10 with gained/lost solves. There is no seed-zero-only
conclusion or automatic activation.
