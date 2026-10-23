# Completed small-instance experiments

Generated instances and constructed examples are reported separately. “Closed” means within 1e-6 absolute leader objective. At most 8 rounds and 6 heuristic splits were used; response coefficients are capped at 1000. Rejected cuts are never applied. On LP failure, the last successful bound (or HPR fallback) is retained. Timings are diagnostic, not controlled solver performance.

Rejections count events across attempted splits and rounds, not affected instances. Mean closure is rounded: 100.00% can coexist with gaps above the absolute closing tolerance. Unclassified no-candidate returns and primary-certificate fallbacks are not all counted as rejection events; LP failures refer to relaxation/bound solves.

Local domains consist of two children split at the first leader-coordinate midpoint and one central box with half the original width in every coordinate. These are predefined domain checks, separate from the spatial-tree experiment.

## Broad comparison, 60 generated instances

Source: [benchmark60.json](benchmark60.json).

Cases: 60 root and 180 local domains. Nonzero HPR gaps are counted separately.

| Method | Root gaps closed | Mean root gap closure | Local gaps closed | Mean local gap closure | Better than McCormick, root/local | Rejections | LP failures |
|---|---:|---:|---:|---:|---:|---:|---:|
| mccormick | 12/45 | 75.53% | 41/137 | 79.67% | 0/0 | 0 | 0 |
| value | 39/45 | 97.67% | 121/137 | 97.96% | 33/96 | 0 | 0 |
| response | 36/45 | 99.13% | 110/137 | 98.37% | 33/96 | 1 | 0 |
| cover | 5/45 | 40.14% | 17/137 | 42.55% | 7/20 | 0 | 0 |
| minorant | 20/45 | 63.00% | 66/137 | 67.30% | 18/47 | 84 | 0 |
| hinge | 36/45 | 99.65% | 116/137 | 98.12% | 33/96 | 26 | 0 |
| partition | 16/45 | 50.32% | 35/137 | 38.76% | 18/32 | 14 | 0 |
| combined | 43/45 | 99.84% | 129/137 | 99.08% | 33/96 | 0 | 0 |
| mc_response | 34/45 | 99.25% | 103/137 | 97.43% | 33/96 | 1 | 0 |
| mc_combined | 44/45 | 99.89% | 129/137 | 98.95% | 33/96 | 2 | 1 |

## Matched coefficient-selection comparison, 24 generated instances

Source: [regularization24.json](regularization24.json).

Cases: 24 root and 72 local domains. Nonzero HPR gaps are counted separately.

| Method | Root gaps closed | Mean root gap closure | Local gaps closed | Mean local gap closure | Better than McCormick, root/local | Rejections | LP failures |
|---|---:|---:|---:|---:|---:|---:|---:|
| mccormick | 7/17 | 83.13% | 21/53 | 83.39% | 0/0 | 0 | 0 |
| response | 16/17 | 100.00% | 49/53 | 97.10% | 10/32 | 1 | 0 |
| response_norm | 17/17 | 100.00% | 51/53 | 100.00% | 10/32 | 0 | 0 |
| partition | 10/17 | 59.55% | 14/53 | 34.76% | 7/9 | 3 | 0 |
| partition_norm | 17/17 | 100.00% | 51/53 | 100.00% | 10/32 | 0 | 0 |
| mc_response_norm | 17/17 | 100.00% | 53/53 | 100.00% | 10/32 | 0 | 0 |
| mc_partition_norm | 17/17 | 100.00% | 52/53 | 100.00% | 10/32 | 2 | 0 |

## Extended coefficient-selection check, 60 generated instances

Source: [regularized60.json](regularized60.json).

Cases: 60 root and 180 local domains. Nonzero HPR gaps are counted separately.

| Method | Root gaps closed | Mean root gap closure | Local gaps closed | Mean local gap closure | Better than McCormick, root/local | Rejections | LP failures |
|---|---:|---:|---:|---:|---:|---:|---:|
| mccormick | 12/45 | 75.53% | 41/137 | 79.67% | 0/0 | 0 | 0 |
| value | 39/45 | 97.67% | 121/137 | 97.96% | 33/96 | 0 | 0 |
| response_norm | 45/45 | 100.00% | 128/137 | 100.00% | 33/96 | 0 | 0 |
| partition_norm | 45/45 | 100.00% | 131/137 | 100.00% | 33/96 | 0 | 0 |
| mc_response_norm | 45/45 | 100.00% | 135/137 | 100.00% | 33/96 | 1 | 0 |
| mc_partition_norm | 45/45 | 100.00% | 134/137 | 100.00% | 33/96 | 16 | 0 |

## Spatial-tree demonstration

13 cases (10 generated plus 3 constructed), 150 evaluated nodes maximum, 2 cut rounds per eligible node. Incumbents are computed from genuine follower and optimistic response LPs. The search does not use the oracle optimum.

| Family | Root-only solved | Local solved | Root-only / local total nodes | Root-only / local numerical rejections |
|---|---:|---:|---:|---:|
| none | 2/13 | — | 1652 / — | 0 / — |
| value | 11/13 | 13/13 | 311 / 17 | 0 / 0 |
| response | 9/13 | 12/13 | 609 / 168 | 0 / 7 |
| minorant | 6/13 | 7/13 | 1056 / 909 | 2 / 660 |
| partition | 5/13 | 6/13 | 1205 / 1118 | 0 / 60 |

The large minorant rejection count is a negative result: near-tangent directions occur often in descendants. These counts argue against enabling the current rank-one prototype indiscriminately. The strongest policy coefficient-selection variants are not included in this tree run.

## Seven public continuous BOLIB examples

All seven source reference values match the optimal-face oracle. These are tiny examples with one leader variable, including related variants. McCormick closes all five positive root gaps and all 18 positive local gaps; the response cuts match that baseline here and provide no stronger bound.

Cases: 7 root and 21 local domains. Nonzero HPR gaps are counted separately.

| Method | Root gaps closed | Mean root gap closure | Local gaps closed | Mean local gap closure | Better than McCormick, root/local | Rejections | LP failures |
|---|---:|---:|---:|---:|---:|---:|---:|
| mccormick | 5/5 | 100.00% | 18/18 | 100.00% | 0/0 | 0 | 0 |
| value | 3/5 | 60.00% | 14/18 | 77.78% | 0/0 | 0 | 0 |
| response_norm | 5/5 | 100.00% | 18/18 | 100.00% | 0/0 | 0 | 0 |
| partition_norm | 5/5 | 100.00% | 18/18 | 100.00% | 0/0 | 0 | 0 |
| minorant | 5/5 | 100.00% | 16/18 | 90.31% | 0/0 | 2 | 0 |
| mc_response_norm | 5/5 | 100.00% | 18/18 | 100.00% | 0/0 | 0 | 0 |
| mc_partition_norm | 5/5 | 100.00% | 18/18 | 100.00% | 0/0 | 2 | 0 |

Box value envelopes are unsupported on 3 root and 5 local boxes because an enclosing-box vertex has no feasible follower. Those boxes are not silently truncated; the method retains its HPR bound. Response policies use the actual joint relaxation and still close the five positive root gaps. See [public7.json](public7.json) and [source provenance](../docs/public_benchmarks.md).

## Scope

These results establish useful subsets and numerical limitations on small cases. They do not establish publication novelty, broad benchmark superiority, or native HiGHS end-to-end speedups. See the public-instance experiment separately.
