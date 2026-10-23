# Continuous LP–LP bilevel cut laboratory

Research branch for developing and falsifying cutting planes for optimistic,
fully continuous linear bilevel optimization. This is an experimental project,
not a production solver. Candidate formulations are not claims of new prior art.

## Model convention

The follower minimizes `d @ y` subject to `B @ y >= b - A @ x`.
All follower bounds are encoded as rows of this system. The leader minimizes
`c @ [x,y]` subject to `C @ [x,y] <= h` and finite leader bounds.
Follower alternatives must satisfy only follower constraints; upper-level
constraints are never imposed on these alternatives.

## Dependencies and execution

Python 3.10+, NumPy, SciPy (HiGHS), and optionally Matplotlib. Tests use unittest.
Run from `research/lp-lp-cuts`:

```bash
python3 -m unittest discover -s tests -v
python3 -m experiments.benchmark --seeds 60 --rounds 8 --nodes --output results/benchmark60.json
python3 -m experiments.tree_benchmark --seeds 10 --max-nodes 150 --rounds 2
python3 -m experiments.search_map_counterexample --output results/map_counterexamples.json
python3 -m experiments.public_benchmark --output results/public7.json
python3 -m experiments.summarize_results
MPLCONFIGDIR=/tmp/lp-lp-cut-matplotlib python3 -m experiments.figures
```

Follower and upper rows are normalized at model construction. Duals refer to
stored normalized rows. Objective units are restored in follower LP results.

## Candidate families

| Family | Mechanism | Scope |
|---|---|---|
| Joint affine response maps | Certify an alternative `T(x,y)=K[x,y]+k` over the current relaxation; compare follower costs | Global at root, local over node domain |
| Concave-cost hinge maps | Two feasible affine response pieces; a nonpositive cost hinge yields two valid linear inequalities | Fixed split, same domain scope |
| Partitioned policies | Independent affine responses on covering cells with a shared affine cost cap | Generalizes the two-piece construction |
| Direction minorants | Affine lower bound on every blocking slack ratio of an improving follower direction | Compact CGLP interpretation; known disjunction |
| Box value envelopes | Upper concave envelope from follower solves at leader box vertices | Standard geometry; exponential in leader dimension |
| Lifted vertex reference | Value majorants over vertices of the joint relaxation | Exact hull reference for bounded tiny problems |
| Basis-region cuts | One optimal affine follower basis certified on an entire leader box | Cheap exact-value cuts on suitable local boxes |

The main candidate research contribution is synthesizing response comparisons
from the joint relaxation geometry, particularly partitioned policies. Generic
Farkas, robust decision-rule and intersection-cut ingredients have prior art.
See [literature review](docs/literature.md), [proofs](docs/theory_candidates.md),
and [counterexamples](docs/map_extreme_points.md). The package also implements
exhaustive dual-face validation (including follower ties), KKT triangle and
McCormick SD baselines, and a small spatial-tree demonstration.

Start with the [research report](docs/RESEARCH_REPORT.md) and
[completed result tables](results/SUMMARY.md). Seven transcribed continuous
BOLIB models have [documented sources and reference optima](docs/public_benchmarks.md).

## Practical limits

These are floating-point research prototypes. They reject unsafe numerical
certificates and record failures; they do not provide rational LP certificates.
Experiments bound response/cap coefficients by 1000 and use a small heuristic
split menu. Coefficient restrictions change the family and its containment
comparisons. The tiny-instance oracle and multiplier-cap enumeration are
exponential. Finite follower optima and finite bound assumptions are checked
where required. User-supplied partition cells must actually cover the domain.

The native HiGHS solver is unchanged. Its current global cut pool cannot accept
cuts certified only on a local node domain. Synthetic diagnostic timings do
not establish a native solver speedup.

Certificate/refinement and auxiliary bound LPs now have five-second limits.
Failed refinement retains the primary certificate; unsuccessful separation
returns no cut. Run `experiments.benchmark --resume` with the same seed count,
round limit, methods and domain settings to reuse complete checkpoint rows.
The resumer rechecks oracle status/optimum, rejects duplicate or incompatible
method rows, and never treats an unfinished domain as completed.

## Research discipline

* Prove validity, state domain restrictions, and check cuts over every enumerated
  dual-optimal face on small instances, including tied follower optima.
* Compare against the high-point relaxation and safe primal–dual relaxations.
* Report failures, redundancy, runtimes, and limited benchmark scope.
* Distinguish established construction principles from candidate refinements.
