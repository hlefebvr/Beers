# Eligible-column pricing for exact node-LP cutoffs

> **Record of removed code.** The mechanism this note describes lived in the fork's
> former simplex tuning and is gone: the in-tree LP solver is pristine HiGHS 1.15.1 plus
> work counters, three correctness fixes and the bilevel/MIP functionality
> ([untuned_lp_side.md](../untuned_lp_side.md)). The tuning-specific symbols, options and
> environment knobs it names no longer exist.

The [node-LP investigation](node_lp_performance_plan.md) found a large cost
outside the pivot loop in a local dense-model pilot: exact objective-cutoff
checks repeatedly priced the whole matrix. On `xuLarge1000-1`, actual source
warm solves averaged 4.425 iterations; exact checks took about 59% of solve
time, and 284 of 300 checks did not justify pruning.

This change reuses HiGHS's existing selected-column pricing, factorization
and recovery. It is an incremental optimization of the current cutoff
calculation, not a new simplex algorithm or a claim of novelty.

## Calculation and state contract

For the unperturbed basis dual vector, basic reduced costs are zero and only
nonbasic bound contributions enter the existing exact cutoff calculation.
Basic structural columns therefore need no pricing products. A nonbasic
column fixed at exactly zero also contributes zero irrespective of its
reduced cost. Its product can be deferred until the cutoff succeeds.

The first pass prices nonbasic structural columns except those with both LP
bounds exactly zero. It retains the original accumulation order within each
selected column. Fixed columns at nonzero values remain in the pass, as do
all existing nonbasic row contributions, including pinned rows. Basic
variables and their costs remain in the basis solve; no row, constraint or
factor is removed when a multiplier is fixed.

On a successful cutoff, a second pass completes products for the deferred
zero columns before reduced costs are published. Basic reduced costs are
published as zero, following `HEkk::computeDual`. Releasing a zero column on
a later solve therefore has the same reduced-cost information and ordinary
feasibility recovery. Eligibility is recomputed from current LP bounds on
every check. An unsuccessful check publishes no partial dual state.

The internal `computeExactDualObjectiveValue` scratch products can be partial
when its bound fails the cutoff; only `reachedExactObjectiveBound` consumes
them, and only after success. Its return value retains the original bound
calculation. The diagnostic norm log excludes deferred zero columns.

## Local evidence and limits

Baseline and candidate use immutable executable/library pins from source
commits `4e2b99bf70` and `922fc8ae96`. Four sequential alternating-order replay
pairs on the same dense trace have identical outcomes and iteration counts:
80 warm solves, 355 iterations, 393 exact checks and 377 misses.

| Warm replay measurement | Baseline median | Candidate median |
| --- | ---: | ---: |
| Solve time | 0.923778 s | 0.884910 s |
| Exact-cutoff computation | 0.612388 s | 0.550484 s |

This is about 4.2% lower warm solve time and 10.1% lower exact-check time in
one local pilot, with varying machine activity. Basic-only selected pricing
showed no clear gain in a preceding four-repeat pilot. These results do not
establish a general or end-to-end speedup, nor a comparison with CPLEX or
SoPlex. Capture wall time is not a throughput measurement.

All 116 selected CTests pass, including ordinary HiGHS and bilevel cases.
Focused cutoff tests verify an actual exact check, basic reduced costs,
direct warm continuation to a known optimum, zero and nonzero fixed columns,
a row pin and a zero-column release. Six full solver pairs agree on status,
objective, bound and node count. Existing source/replay mismatches on three
other traces persist identically; those traces are not used for the timing
claim or an independent correctness claim.

All work was local. The evaluation repository retains manifests, scripts,
raw logs and the report in its `scratchpad/node-lp-pilot-20261014` directory;
no reference-machine benchmark or dashboard was changed. The remaining exact-check
cost warrants measuring dual-vector sparsity and pricing strategy before
choosing a replacement engine.
