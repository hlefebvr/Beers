# OR810 bound-tightening pilot: numerical repair helps bounds, no new solves

All three new configurations solve the same **5 of 22** cases and time out
on the same **17** at 300 seconds. The three matching accepted old subsets
also solve those same five cases. There are **no gained or lost solves** in
any of the 12 comparisons. All 66 new logs, 18 actual-profile known-objective
preflights, 132 old/new case records and 264 comparison-case checks are
retained, with zero correctness/status/reference flags.

The selected diagnostic cohort is the union of earlier AUTO and packing-only
SD delivery refusals, plus six unresolved four/five-resource size controls.
It was frozen before candidate timing but selected from baseline outcomes.
It establishes mechanisms and negative findings on these cases, not a
full-810 performance estimate. The
[prospective plan](../or810_bound_tightening_pilot22/README.md) remains intact.

## Complete outcome

The three new arms run sequentially on the same immutable native pin
`e51f7f84f386073d33cde653963e311486f19104`, seed zero, three single-threaded
jobs, 300 seconds including preparation:

- **expanded**: full AUTO plus forced density caps on every supported size;
  exact SD scaling and other-resource tightening off.
- **scaled**: expanded plus exact power-of-two SD row delivery scaling.
- **other**: scaled plus other-resource high-set consumption certificates,
  with a two-second per-instance shared preparation allowance.

| Configuration | Optimal / timeout | Timeout mean gap | Timeout median gap | Maximum gap |
|---|---:|---:|---:|---:|
| Old NONE | 5 / 17 | 48.53% | 29.10% | 100% |
| Old AUTO | 5 / 17 | 42.39% | 30.15% | 100% |
| Old DENSITY-ONLY | 5 / 17 | 34.67% | 29.95% | 90.33% |
| expanded | 5 / 17 | 28.02% | 29.95% | 90.49% |
| scaled | 5 / 17 | 20.14% | 28.96% | 30.76% |
| other | 5 / 17 | 20.14% | 28.92% | 30.74% |

The [per-instance CSV](per-instance.csv) contains all 132 old/new records:
status, time, final primal/dual/gap, nodes, printed root relaxation, SD
refusal/scaling, cap counts and original log hashes. The
[comparison CSV](comparisons.csv) contains every pair's gained/lost names,
common-solved timing ratios at shifts one and ten, faster/slower counts and
all flags. The [JSON summary](summary.json) retains full comparison details.
Every common-solved timing denominator is five. Old-subset comparisons use
the accepted `f408ba96e` pin and different run dates, so they do not isolate
a single code change. The three new arms share one pin.

## What improved

Expanded packing removes the five old AUTO zero-bound/100%-gap pathologies
on 500-item models, reducing their gaps to **28.96–30.76%**. This is a
bound improvement, not a solved instance. It also repairs the earlier
`OR30x250-0.25_8.dat-50` SD refusal, reducing that case's gap from 47.02%
under old AUTO to 29.95%.

However, expanded itself refuses five SD row batches and starts their root
relaxations at zero. Exact scaling repairs **all five** on the new same-pin
comparison, with exponents 5, 6 or 7. No SD batch refusals remain in scaled
or other. The root bounds below are the rounded initial LP values, distinct
from the final dual bounds in the CSV.

| Case | expanded gap | scaled gap | scaled initial root bound |
|---|---:|---:|---:|
| OR30x100-0.25_3.dat-50 | 39.68% | 28.27% | 13227.6 |
| OR30x250-0.25_10.dat-0 | 53.50% | 28.35% | 33618.9 |
| OR30x250-0.25_4.dat-50 | 42.51% | 30.18% | 34359.3 |
| OR30x250-0.25_9.dat-0 | 54.98% | 29.61% | 34276.2 |
| OR30x500-0.25_5.dat-50 | 90.49% | 30.70% | 70388.3 |

The mechanism is exact rescaling of existing rows before numerical delivery;
it is not a new inequality. The earlier conservative transactional refusal
remains in force when scaling is unavailable. Small differences on cases
without scaling are not attributed to rescaling: price-search preparation
still has wall deadlines and the campaigns have different neighbours.

## What remains weak

All six unresolved four/five-resource controls remain unresolved. Their
scaled gaps are 0.48%, 0.524%, 4.93% on resource four (100/250/500 items),
and 0.362%, 2.73%, 6.36% on resource five. These are essentially the old
AUTO gaps, so wider caps and SD delivery repair do not strengthen the
already effective vector objective bounds materially on these controls.
The stopping tolerance remains 0.01%.

Higher-resource cases still have roughly **28–31%** proof gaps after fixing
the numerical failures. Other-resource tightening publishes **313 strictly
stronger caps across all 22 cases**, in addition to the 315 original density
caps. New/old cap ratios range from 0.6391 to 0.9958, with median 0.8322.
The native producer performs 1786 auxiliary LP solves and spends 1.9701
seconds in total across the 22 cases. Despite tighter individual prices,
there is no additional solve or convincing aggregate final-gap improvement:
the 17 timeout mean changes from 20.1351% to 20.1418%.

The five common optimal cases also slow under other relative to scaled:
shift-one/shift-ten timing ratios **1.26355 / 1.29724**, zero faster,
four slower, one equal. These are small absolute runtimes on a selected,
single-seed cohort; they are not a family-wide estimate. They do establish
that this cap producer has not yet earned automatic activation. Stronger
joint objective/response bounds remain necessary. No claim that these
changes solve all 810, or that the full census should be rerun yet, follows
from this pilot.

## Integrity, exact proof and archive

[Integrity](integrity.json) and [flags](flags.json) report 66/66 completed
new logs, 18 preflight passes, 12 complete 22-case comparisons and no flags.
Historical reference rows retain their original Optimal/Time-limit status
and provenance in the sealed full analysis. Historical names lack per-input
hashes; cross-bound agreement is not an independent proof of every optimum.

The [native validation certificate](native-validation.json) records both
complete bilevel suites (default and forced scaling), ordinary HiGHS, CAPI,
MIP-LP, force-density, AUTO equivalence, other-resource cap and SD-scaling
checks. Its SHA matches the [execution freeze](execution-freeze.json).

All **313** delivered other-resource caps pass an independent exact-fraction
[native replay](other-resource-exact-replay.json), bound to the exact printed
prices/caps and original input models. The zero-cap/zero-price negative
control is rejected. This verifies those cap inequalities, not new solve
counts or stronger joint objective bounds. The replay is a separately
hash-bound supplement prepared after the original log archive; the sealed
archive remains unchanged. The reusable
[replay script](../../scripts/replay_or810_other_resource_native.py) performs
no native solves.

The copied [evidence archive](or810-bound-tightening-pilot22-evidence.tar.gz)
has SHA-256
`9ef0ce74a88c8c672b28af9b59b65b536af5587dd5e5bc54cda96f0a293b2ce9`.
An independent report pass verified all 137 original member hashes, all 138
tar members, and exactly 22 logs per arm, 66 total. All 132 selected old/new
logs were independently rehashed. The original
[archive manifest](archive-manifest.json), [postprocess completion](postprocess-complete.json)
and [report provenance](provenance.json) retain exact paths, pin/native
hashes and completion evidence. The archive contains the full analysis,
all logs/parameters/preflights, frozen native source and analysis scripts;
it excludes binaries, libraries, databases and credentials.

This report was produced without native solves, builds, database writes or
dashboard changes. Reproduce while timing is idle:

```sh
python3 -B research/lp-lp-cuts/scripts/summarize_or810_bound_tightening_pilot.py \
  --campaign /home/tkleinert/bench-campaigns/lp-response-lungo-20261023 \
  --output research/lp-lp-cuts/results/or810_bound_tightening_pilot22_results
```
