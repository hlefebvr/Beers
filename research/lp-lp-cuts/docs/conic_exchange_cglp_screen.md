# Sparse conic-disjunction CGLP: no improvement over the unit conflict

The complete ten-point OR15 screen, 2026-10-25, finds no strengthening from
the sparse-disjunction CGLP. Each of its ten exactly repaired cuts is an
exact positive multiple of the corresponding unit conflict. After exact L1
normalization, the violation difference is exactly zero at every point.
Keep this CGLP specialization on hold; the cheaper conic selector and unit
conflict retain their separate mechanism evidence.

## Controlled comparison

Before optimization, replay verifies all 31 exact conic directions from
[the selector experiment](conic_exchange_conflicts.md). At each original
point, select one violated certificate maximizing
`clipped_violation/(number_of_donors+2)`. Break ties by increasing receiver
index and then donor-index tuple. This is the unit conflict's violation
under the same L1 coefficient normalization used by the CGLP. Selection
does not inspect the subsequent CGLP result.

For that exact direction, the union has these terms:

```
a_i-y_i <= 0
OR y_j <= 0, for some donor j in D.
```

The common domain contains all genuine leader budgets, all follower
resources, unit gates `y<=a`, and global unit boxes. There is no objective
floor, incumbent upper cutoff, radial policy, price relaxation, or native
solver modification. The direction's optimality argument uses follower
constraints only; leader budgets enter the global separation domain.

The implementation reuses `prototype_packing_maximality.model` to build
common rows and `separate` to solve the CGLP. Only the terms differ. The
same exact nonnegative-multiplier residual certificate is replayed for
every term. Thus the mechanism is sparse conic direction discovery followed
by the established improving-direction blocker CGLP specialization. No
mathematical novelty is claimed, and no stronger claim than the comparison
below follows from this experiment.

## Ordering and source verification

`collect` follows AUX follower-objective order. The prototype obtains that
order from `read_aux`, permutes profits and every follower-resource and
leader-budget row into the saved point's native `follower_names` order, and
checks all of the following before any CGLP:

- Exact equality with all saved raw profits.
- Exact multiset equality of complete `(resource_capacity, resource_row)`
  tuples, allowing genuine resource rows to appear in another order.
- Exact equality of every gate partner name, reconstructed from original MPS
  unit gate rows, with the saved native gate partner names.
- Agreement of availability with `1-x_partner` to `1e-10`.

The artifact embeds reordered data, permutations, input MPS/AUX hashes,
original source points and their provenance, selected directions, numerical
and exact cut data, and exact comparisons. The earlier source stage retains
its literal `native-origin-unasserted` label; no stronger callback provenance
is inferred. Only guidance coordinates are clipped for tiny box residuals.

## All results

Instances are `OR30x100-0.50_<id>.dat-50`, with 100 items and 15 resources.
All ten LPs return status zero. The complete screen takes 2.20 seconds;
individual CGLP calls take 0.065–0.201 seconds. The allowance was four seconds
per LP, 90 seconds globally, with one solver thread. These are Python
mechanism diagnostics, not native performance measurements.

| ID | Stage | Receiver | Donors | Terms | Unit normalized violation | Exact CGLP normalized violation | Exact difference |
|---|---|---:|---:|---:|---:|---:|---:|
| 10 | earlier | 79 | 5 | 6 | approximately 1/7 | same | 0 |
| 10 | root done | 78 | 5 | 6 | 1/7 | 1/7 | 0 |
| 5 | earlier | 6 | 3 | 4 | 1/5 | 1/5 | 0 |
| 5 | root done | 84 | 3 | 4 | 1/5 | 1/5 | 0 |
| 6 | earlier | 54 | 3 | 4 | 1/5 | 1/5 | 0 |
| 6 | root done | 21 | 4 | 5 | 1/6 | 1/6 | 0 |
| 7 | earlier | 18 | 4 | 5 | 1/6 | 1/6 | 0 |
| 7 | root done | 18 | 2 | 3 | 1/4 | 1/4 | 0 |
| 9 | earlier | 3 | 4 | 5 | 1/6 | 1/6 | 0 |
| 9 | root done | 73 | 5 | 6 | 1/7 | 1/7 | 0 |

The first point's clipped receiver slack is infinitesimally below one;
its exact fractions are stored in the artifact. The displayed numerical
differences before exact L1 renormalization range only around `3e-13`.
They arise from rounding candidate coefficients on the `2^40` grid. An
exact comparison of every coefficient and RHS proves that all ten repaired
rows are positive multiples of the unit conflict, so this is exact row
identity, not merely numerically similar violation.

Replay checks all ten accepted cuts and all 48 disjunction terms without
optimization calls. Failed-point records are supported by the prototype;
this run contains no failed or budget-exhausted point. No extra LP closure,
objective-floor follow-up, native edits, build, or timing campaign was run.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 research/lp-lp-cuts/scripts/prototype_conic_exchange_cglp.py --conic-screen research/lp-lp-cuts/results/conic_exchange_or15/root-screen.json --instance-dir /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or-high14 --output research/lp-lp-cuts/results/conic_exchange_cglp_or15/screen.json --seconds 90 --cglp-seconds 4
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 research/lp-lp-cuts/scripts/prototype_conic_exchange_cglp.py --replay research/lp-lp-cuts/results/conic_exchange_cglp_or15/screen.json
```

Replay uses embedded exact common-domain data and recomputes all term bounds,
violations, and the exact comparison to the unit conflict. It does not solve
an LP. Source collection and reordering occur during generation, with hashes
and the resulting verified data retained for review.
