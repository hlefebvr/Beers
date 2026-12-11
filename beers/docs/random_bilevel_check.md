# Random bilevel check

[`beers/tools/random_bilevel_check.py`](../tools/random_bilevel_check.py)
generates tiny bilevel instances from a seed, computes their exact optimistic
optimum by brute force and scores the answers of a `beers` binary against it.
Benchmark sets rarely contain instances small enough to have a known optimum
for every corner case of presolve and the tree search; a few thousand random
instances with three to eight columns per level do, and they find wrong
answers that a benchmark campaign does not see.

The tool needs Python 3 and its standard library only. All reference
arithmetic is exact (`fractions.Fraction`).

## Commands

```sh
T=beers/tools/random_bilevel_check.py
# the suite panel (what ctest runs), all four arms
python3 $T run --beers build/bin/beers --panel suite -j 6
# the release panel (RELEASING.md)
python3 $T run --beers build/bin/beers --panel release -j 6 --results release-panel.tsv
# any shapes and seeds, any arms
python3 $T run --beers build/bin/beers --shapes ub,tall --seeds 1-500 --arms mip-lp,lp-lp
# single instances by name
python3 $T run --beers build/bin/beers --instances ub02606,coup11061
# write instances and their references, without solving
python3 $T generate --shapes coup --seeds 11061 --out /tmp/rbc
# the reference of existing .mps/.aux files
python3 $T reference /tmp/rbc/coup11061
```

`run` prints one row of counts per arm and then every cell that is not
correct, with the solver's answer and the reference. Its exit status is 1 if
any cell is wrong or a crash, else 0. `--keep DIR` keeps the instances and
their `.ref` files (otherwise a temporary directory is removed);
`--results FILE` writes every cell as a tab-separated line. `-t` is the
solver's time limit per run (default 30 s), `-j` the number of runs at once.
Each solve runs with `-j 1`. The binary is run as given: a binary that finds
its HiGHS library through its build tree's run path needs no environment,
any other needs `LD_LIBRARY_PATH` set by the caller.

## Instances

An instance has integer leader columns `x` in `[0, u]` with `u` 1 or 2
(continuous ones with `u` 1 or 3 in the shape `cont`), continuous follower columns `y` with
finite lower bounds, a leader budget row `sum x <= k`, follower rows
`C x + D y (<=, >=, =) b`, and, on some instances, coupling rows: leader
rows `F x + E y <= g` that contain follower columns. The leader minimizes
`c_x x + c_y y`; the follower maximizes `d y` over its rows and bounds. All
data are small integers. The files are in the BOBILib format (`.mps` and
`.aux`), named after the shape and seed, for example `ub02606`.

| shape | what it raises |
|---|---|
| `bin` | 6 binary leaders, 5 followers, 4 follower `<=` rows |
| `mix` | the base mix: equality and `>=` follower rows, some bounded followers, binary or `{0,1,2}` leaders, degenerate followers (zero objective entries, duplicate rows, zero right-hand sides), some coupling rows |
| `lb` | as `mix`, with nonzero (also negative) follower lower bounds |
| `ub` | as `mix`, most follower columns bounded above |
| `tall` | as `mix`, more follower rows than follower columns |
| `coup` | as `mix`, always coupling rows with follower columns |
| `cont` | as `coup`, with continuous leaders (no brute force, see below) |
| `feq` | mostly follower equality rows (free follower duals), often a follower objective that is zero on most columns |
| `irow` | follower rows whose follower part presolve removes, leaving all-integer leader rows with a right-hand side off their coefficients' common factor |
| `fix` | follower columns fixed by equal bounds inside equations whose leader term spans the follower range |
| `stat` | follower columns in many equality rows: several free duals on one stationarity row |
| `big` | up to 7 leaders and 8 followers, some follower columns fixed |

A `(shape, seed)` pair always gives the same instance: every shape draws
from its own random stream, in a fixed order of calls. Changing a shape's
code changes its instances, so the suite panel's seeds (below) must be
checked again after such a change.

## Reference

For integer leaders the reference is exact. The tool reads the instance
back from the written files (so the reference describes what the solver
reads) and enumerates every leader point that satisfies the leader rows
without follower columns. At each point it solves the follower LP exactly
(dense two-phase simplex, Bland's rule, rational arithmetic), then the
leader's LP over the follower-optimal face (`d y >= phi`) and the coupling
rows. The best point is the optimistic optimum. Leader points that give the
same right-hand sides share one pair of LPs.

The reference is one of:

- `optimal V`, with `V` an exact fraction;
- `infeasible`: no leader point has a follower response that satisfies the
  coupling rows;
- `infeasible follower-unbounded`: the follower LP is unbounded. Its
  recession cone does not depend on `x`, so it is unbounded at every leader
  point where it is feasible, and no leader point has an optimal response;
- `unbounded leader-unbounded-on-face`: at some leader point the leader's
  objective is unbounded on the follower-optimal face;
- `none`: no brute force applies (continuous leaders).

## Arms

| arm | command line |
|---|---|
| `mip-lp` | `-r mip-lp` (with `BEERS_ALLOW_MIP_LP=1`, which the tool sets) |
| `mip-lp-literature` | `-r mip-lp --preset literature` |
| `lp-lp` | `-r lp-lp` |
| `lp-lp-literature` | `-r lp-lp --preset literature` |

Under `mip-lp` the leader keeps its integrality and the brute force is the
arm's exact optimum. Under `lp-lp` the leader is relaxed: the solver
computes the optimistic optimum over continuous leaders, which the brute
force does not give. Every integer leader point stays feasible with the
same follower problem, so the brute-force optimum is an exact upper bound
on the `lp-lp` optimum, and the `lp-lp` arms are scored against that bound:
an optimum above it, `Infeasible` while the integer instance is feasible,
or a finite answer while it is unbounded, is wrong. A follower-unbounded
instance stays infeasible when the leader is relaxed, so `lp-lp` must
answer `Infeasible` there.

Instances with continuous leaders (`cont`) have no brute force. Each arm is
compared with the same arm run with presolve off (`-p off`), a weaker
reference: both runs can be wrong in the same way, and the count is
reported as `agrees`, `drift` and `disagrees`, never as correct or wrong.

## Scoring

| category | meaning |
|---|---|
| `correct` | the answer matches the reference: the status, and an optimum within `1e-9 * max(1, abs(ref))` |
| `drift` | `Optimal` with a value off by more than that but within the default gap tolerance, `max(1e-6, 1e-4 * abs(ref))` (for `lp-lp`: above the bound by that much; for continuous leaders: apart from the presolve-off optimum by that much) |
| `wrong` | a decided status (`Optimal`, `Infeasible`, `Unbounded`) the reference refutes |
| `undecided` | `Unbounded relaxation` (exit code 10), or a time, memory or solution limit |
| `crash` | anything else: no status line, a signal, a status such as `Numerical trouble` or `Solve error`, or a run that does not end within the time limit plus 60 s |
| `agrees`, `disagrees` | continuous leaders: the answer against the presolve-off run |
| `unscored` | continuous leaders: the presolve-off run did not decide the instance |

## The suite panel in ctest

ctest runs the suite panel as four tests, one per arm:
`beers_random_bilevel_mip_lp`, `beers_random_bilevel_mip_lp_literature`,
`beers_random_bilevel_lp_lp` and `beers_random_bilevel_lp_lp_literature`.
Each generates its instances at test time from fixed seeds (no instance
files are committed) into `random_bilevel_<arm>/` in the build directory,
where they stay for a failing case. A test fails on any wrong answer or
crash; undecided runs and drift are printed and do not fail it.

The panel holds only instances with an exact reference, so the shape `cont`
is left out. The two `mip-lp` arms are scored exactly; the two `lp-lp`
arms against the exact bound described above. These are the relaxation the
public solver runs (`lp-lp`) and the internal one whose optimum the brute
force gives (`mip-lp`), each at the defaults and under the preset the
literature comparison uses.

The panel is seeds 1 to 20 of the eleven shapes with an exact reference
(220 instances) and twenty instances that each end in a wrong answer or
a crash on `beers-v0.5.2` through a defect fixed since, 240 instances in
all. Each test takes about 5 s on one core. On `beers-v0.5.2` all four tests
fail, and every defect is caught by at least one instance:

| defect (fixed in) | instances | arms that fail on 0.5.2 |
|---|---|---|
| implied row-dual bounds read after the last pair is released (#380) | `bin00063`, `bin00092`, `feq00015` | all four |
| a row pair's stored bound read in presolve probing after presolve moved the row (#383) | `ub00330`, `tall02578` | `mip-lp` |
| simple probing on an equation substituting with a reset implied bound (#383) | `lb00822`, `ub02606`, `ub03019` | both `mip-lp` arms |
| integral rounding of a complementarity row, ending in a violated pair (#383) | `mix00600`, `mix00674` | both `mip-lp` arms (`Solve error`, a crash) |
| a root probe pass started inside a running one (#388) | `coup11061` | `mip-lp` (segmentation fault) |
| a dual fixed at its margined bound, folded into the strong-duality rows (#382) | `lb00739`, `lb03442`, `ub03099`, `coup01004`, `feq00015` | all four |
| strong-duality root rows appended to a presolved model whose matrix then turns row-wise (#395) | `lb01997`, `lb02104`, `mix10714` (segmentation fault), `ub02086`, `ub03936` (wrong `Infeasible`) | `lp-lp` |
| a margined dual bound moved onto another column by a doubleton equation and fixed there, folded into the strong-duality row (#397) | `feq21487` | both literature arms |

`fix00009` (`mip-lp`, a wrong `Infeasible`) fails on 0.5.2 as well. The
attribution comes from builds of `develop` after each of the fixes:
an instance belongs to the fix after which it is first answered correctly.
The two-sided `lp-lp` arms catch the classes that also reach the relaxed
model (#380, #382 and #395) through the exact bound.

## The release panel

```sh
python3 beers/tools/random_bilevel_check.py run --beers build/bin/beers \
    --panel release -j 6 --results release-panel.tsv
```

Seeds 1 to 1700 of all twelve shapes, 20400 instances, all four arms; the
`cont` instances are scored against presolve off as above. On six cores it
takes a few minutes. [RELEASING.md](../../RELEASING.md) asks for no wrong
answer and no crash, and for the undecided and drift counts in the release
pull request.

On `develop` at `0eb37971ba` the release panel has no wrong answer and no
crash (about 2.5 minutes on six cores):

| arm | cells | correct | drift | undecided | agrees | unscored |
|---|---|---|---|---|---|---|
| `mip-lp` | 20400 | 18242 | 2 | 499 | 1657 | 0 |
| `mip-lp-literature` | 20400 | 18240 | 4 | 499 | 1656 | 1 |
| `lp-lp` | 20400 | 18211 | 0 | 532 | 1657 | 0 |
| `lp-lp-literature` | 20400 | 18211 | 0 | 532 | 1656 | 1 |

Every undecided cell is `Unbounded relaxation`; no run reached the time
limit. The drift cells are answers within the feasibility tolerance, for
example `mix00205` at 9.9999985 for 10 and `ub00632` at -12.0000008 for
-12. The same panel on `beers-v0.5.2` has 94, 107, 67 and 55 wrong cells
and 7 crashes in each `mip-lp` arm.
