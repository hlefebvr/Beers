# Frozen density resource-price experiment

The 42-run on/off experiment completed on the immutable executable and
private-library pin
`/home/tkleinert/bench-pins/lp-density-price-bound-abb23f8bd`, source commit
`abb23f8bda5429d1f15be5f6e678a75143b149b4`. The
[independent completed-run audit](audit/README.md) retains every outcome:
density solves 21/21 against control's 20/21, pooled common-solved timing
ratios are 0.892750/0.895643 at shifts 1/10, and all reference/pair guards
pass. The five OR cases improve across seeds, while sento1 regresses on
all three. The [completed seed holdout and six-seed audit](../high7_density_price_bound_holdout/README.md)
confirms the selected OR benefit and retains all regressions: combined
OR30/30 versus26/30, common timing ratios0.80427/0.80464; all seven42/42
versus38/42. Same cases/new seeds do not establish a family-wide benefit.

The frozen cohort has seven 15-resource cases: OR30x100-0.50 variants 5,
6, 7, 9 and 10, pb6 and sento1, each with the `.dat-50` suffix. The arms
are control and `HBS_DENSITY_RESOURCE_PRICE_BOUND=1`, paired at seeds 0,
1 and 2. Each run has a 300-second limit including preparation, at most
three concurrent jobs, and one solver thread. The remaining experimental
families are disabled by the plan. There are no candidate, branch or plunge
changes. This is known rowwise continuous-knapsack dual-bound machinery;
the frozen timing pin keeps the producer default off; the separately validated final implementation uses structural automatic activation for at least three resources.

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

The pipeline completed analysis and finalized all six runs, tracking all
42 logs. Its standard artifacts are retained alongside the earlier frozen
`evidence/` namespace. The independent audit includes every arm, case and
seed, 84 native/CPLEX reference checks, all 105 cross-outcome pairs and
315 exact certificate checks from enabled timing logs. The full outcome,
load and paired timing tables retain all regressions. Original generated
logs preserve their whitespace and bytes. There is no seed-zero-only
conclusion or activation from this archive.
