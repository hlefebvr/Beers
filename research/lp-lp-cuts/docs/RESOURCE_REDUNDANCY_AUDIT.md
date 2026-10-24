# Exact resource-redundancy audit of the remaining OR12

The fixed population is all 14 higher-resource LUNGO OR instances minus the two four-resource models.
It contains six five-resource, five fifteen-resource, and one twenty-nine-resource instance.
This is a structural audit using 134 single-threaded LP selections, not a native timing comparison.

**All 134 follower resource rows are exactly nonredundant.** No row is unresolved. Every removed-row
LP produces a rational witness satisfying every other resource and the genuine box while strictly
violating the omitted row. The smallest violation-to-capacity ratio is 1.3966115, so the findings
are far from numerical tolerances.

## Certificate and scope

For row r, solve max F_r y subject to F_s y <= B_s for s != r and 0 <= y <= 1.
Round the approximate primal point to denominator Q=2^30, then scale it down by the exact rational
minimum of 1 and the ratios B_s Q/(F_s Y) for exceeded retained rows. The resulting common-denominator
point Y/D is checked using integer products and sums only. Saved witnesses satisfy
0 <= Y_j <= D and F_s Y <= B_s D for every retained row, but F_r Y > B_r D.
Because x=0 is leader-feasible and the unit gates then give y<=1, this is a real counterexample
at a feasible leader point. It excludes global feasibility-preserving removal of the resource using all other
resources and genuine bounds, and therefore is stronger than the earlier pairwise dominance audit.
It does not by itself exclude objective-specific optimality-preserving reductions: the violating
point need not be follower-optimal. No such stronger reduction conclusion is claimed.

Approximate LP row multipliers are also converted to nonnegative dyadics mu. The independent safe
upper certificate is U = sum_s mu_s B_s + sum_j max(0, F_rj - sum_s mu_s F_sj).
This is valid for arbitrary nonnegative mu; no numerical dual-feasibility claim is trusted.
Its exact numerator/denominator and selected multipliers are saved. No such certificate removes
any row, consistently with the strict nonredundancy witnesses.

## Rank and diagnostic structure

All F matrices have full row rank modulo prime 1000003, hence full rational row rank.
Appending the profit vector raises rank by one in every instance: profits are not an exact
linear combination of follower resource rows. Appending all leader rows also gives full rank
d+q in every instance, so no linear row dependence between those blocks reduces the dimension.
These modular tests establish the stated full-rank conclusions over the rationals; no approximate
SVD threshold is used.

The follower LP at x=0 has many positive dual coordinates in the returned numerical optimum.
That observation is diagnostic only: alternate optimal duals can have a different support.
It does not justify restricting follower prices to the observed support or dropping rows.

| Instance | Items | Leader/follower resources | Exact nonredundant rows | Minimum removed-row violation ratio | rank(F) | rank(F;p) | rank(F;W) | Numerical x=0 dual support |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| OR10x250-0.50_1.dat-50 | 250 | 5/5 | 5 | 1.481553528 | 5 | 6 | 10 | 5 |
| OR10x250-0.50_2.dat-50 | 250 | 5/5 | 5 | 1.513882673 | 5 | 6 | 10 | 5 |
| OR10x500-0.50_10.dat-50 | 500 | 5/5 | 5 | 1.522184453 | 5 | 6 | 10 | 5 |
| OR10x500-0.50_2.dat-50 | 500 | 5/5 | 5 | 1.493834020 | 5 | 6 | 10 | 5 |
| OR10x500-0.50_8.dat-50 | 500 | 5/5 | 5 | 1.507234423 | 5 | 6 | 10 | 5 |
| OR10x500-0.50_9.dat-50 | 500 | 5/5 | 5 | 1.501993264 | 5 | 6 | 10 | 5 |
| OR30x100-0.50_10.dat-50 | 100 | 15/15 | 15 | 1.412543780 | 15 | 16 | 30 | 13 |
| OR30x100-0.50_5.dat-50 | 100 | 15/15 | 15 | 1.413989855 | 15 | 16 | 30 | 13 |
| OR30x100-0.50_6.dat-50 | 100 | 15/15 | 15 | 1.436438282 | 15 | 16 | 30 | 14 |
| OR30x100-0.50_7.dat-50 | 100 | 15/15 | 15 | 1.396611506 | 15 | 16 | 30 | 13 |
| OR30x100-0.50_9.dat-50 | 100 | 15/15 | 15 | 1.397295241 | 15 | 16 | 30 | 11 |
| OR30x500-0.50_5.dat-0 | 500 | 1/29 | 29 | 1.444546545 | 29 | 30 | 30 | 26 |

All raw-input hashes, witnesses, selected multipliers and exact compensated upper certificates
are in [the audit artifact](../results/resource_redundancy/audit.json).
[Reproduction](../results/resource_redundancy/reproduce.py) imports the existing exact raw-data
parser and uses SciPy/HiGHS only to select candidate witnesses and multipliers. Run it from the
solver worktree root, optionally passing the JSON output filename. No production or test source changed.
No native solve-time benefit or new cut is established by this negative structural audit.
