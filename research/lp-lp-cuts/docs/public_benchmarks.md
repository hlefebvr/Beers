# Public continuous LP–LP examples

`bilevel_cuts/public_instances.py` contains seven small, fully continuous
formulations transcribed from the **value-expression branches** of the original
BOLIB version 2 MATLAB files. These are public literature examples, not integer
instances with their integrality relaxed. They supplement the generated examples;
seven tiny formulations, including related variants, do not establish performance
on large or broadly representative applications.

## Source artifact and transcription rules

- Library authors: Shenglong Zhou, Alain B. Zemkoho, and Andrey Tin,
  *BOLIB 2019: Bilevel Optimization LIBrary of test problems version 2*.
- [Primary library page](https://biopt.github.io/bolib/),
  [library paper](https://biopt.github.io/files/Paper.pdf),
  [downloaded archive](https://biopt.github.io/files/BOLIBver2.zip).
- Downloaded archive SHA-256:
  `0823535216712569270f3ae00c55c51b411487c0e3ab48940428aaeb0487927c`.
- Source formulations: `BOLIBver2/Examples/Linear/<name>.m`.
  Reference leader objective values: `BOLIBver2/Examples/InfomAllExamp.m`,
  cases 139–142, 144–145, and 155. These reference values are library metadata,
  independently matched by the exhaustive optimal-face oracle here.

The original conventions are `G(x,y) <= 0` and `g(x,y) <= 0`; both levels
minimize their objectives. An original follower row
`g = Lx*x + Ly*y + q <= 0` becomes
`A = -Lx`, `B = -Ly`, `b = q` in the laboratory convention
`A*x + B*y >= b`. All original leader and follower rows are retained. No
nonnegativity, follower bounds, upper coupling rows on competitor responses, or
objective perturbations are silently added.

The follower objective may contain a term depending only on the fixed leader
decision. Dropping that term preserves the follower's entire argmin set:
`-x` is dropped from AnandalinghamWhite1990 and `-5*x` from Bard1984a. All
leader objectives retain their original coefficients. The lower-level objective
value reported by `problem.follower` consequently omits these constants.

**Source discrepancy:** the derivative branch for the upper objective of
BenAyedBlair1990a reports a positive derivative with respect to `x`, whereas its
value expression is `-1.5*x - 6*y(1) - y(2)`. The transcription follows the
value expression, including coefficient **-1.5**; it does not use that inconsistent
derivative branch.

## Finite leader boxes

The source models do not all state finite leader bounds explicitly. The importer
minimizes and maximizes each leader coordinate over the **original high-point
relaxation**, using every original leader and follower row and free variable
bounds. It takes the floor of each finite minimum and the ceiling of each finite
maximum. This gives the redundant outer integer boxes shown below. It raises an
error if either bound cannot be obtained. This does not truncate the original
model's feasible set.

These tiny LP bound computations use floating-point HiGHS, rather than rational
certification. The reference solution and follower-feasibility checks are separate
from the box computation. The enclosing box can contain leader decisions for
which the original follower is infeasible; an envelope generator must retain its
usual finite-value checks and may return unsupported on such a box.

| Original BOLIB name | Dimensions `(x,y)` | Added redundant x box | Reference leader optimum |
|---|---:|---:|---:|
| AnandalinghamWhite1990 | (1,1) | [0,16] | -49 |
| Bard1984a | (1,1) | [0,8] | 28/9 |
| Bard1984b | (1,1) | [0,8] | -188/5 |
| Bard1991Ex2 | (1,2) | [0,1] | -1 |
| BenAyedBlair1990a | (1,2) | [0,1] | -5/2 |
| BenAyedBlair1990b | (1,1) | [0,4] | -6 |
| LiuHart1994 | (1,1) | [0,4] | -16 |

## Exact source formulations

Each list below is componentwise constrained to be nonpositive. All variables
are continuous and otherwise free except for the stated constraints. The added
boxes above are redundant consequences of these formulations.

### AnandalinghamWhite1990

Leader: minimize `-x - 3*y`, with `G = [-x]`.
Follower: minimize `-x + 3*y`, with

```text
g = [-x - 2*y + 10,
      x - 2*y - 6,
      2*x - y - 21,
      x + 2*y - 38,
     -x + 2*y - 18,
     -y].
```

Original reference: Anandalingam and White (1990), *A solution method for the
linear static Stackelberg problem using penalty functions*,
[DOI](https://doi.org/10.1109/9.58565). The spelling of the implemented name
follows the original BOLIB filename.

### Bard1984a and Bard1984b

Both have `G = [-x]` and the same follower constraint list:

```text
g = [-x - y/2 + 2,
     -x/4 + y - 2,
      x + y/2 - 8,
      x - 2*y - 4,
     -y].
```

Bard1984a: leader minimizes `x + y`; follower minimizes `-5*x - y`.
Bard1984b: leader minimizes `-5*x - y`; follower minimizes `y`.
These are distinct objective choices on a shared polyhedron and are reported as
such, rather than as independent application families.

Original reference: Bard (1984), *Optimality conditions for the bilevel
programming problem*, [DOI](https://doi.org/10.1002/nav.3800310104).

### Bard1991Ex2

Leader: minimize `-x + 10*y1 - y2`, with `G = [-x]`.
Follower: minimize `-y1 - y2`, with

```text
g = [x + y1 - 1,
     x + y2 - 1,
     y1 + y2 - 1,
     -y1,
     -y2].
```

Original reference: Bard (1991), *Some properties of the bilevel programming
problem*, [DOI](https://doi.org/10.1007/BF00941574). The oracle considers complete
follower-optimal faces, including ties; it need not return the same optimal
pair as a separate library implementation.

### BenAyedBlair1990a

Leader: minimize `-3*x/2 - 6*y1 - y2`, with `G = [-x, x - 1]`.
Follower: minimize `-y1 - 5*y2`, with

```text
g = [x + 3*y1 + y2 - 5,
     2*x + y1 + 3*y2 - 5,
     -y1,
     -y2].
```

### BenAyedBlair1990b

Leader: minimize `-x - y`, with `G = [-x]`.
Follower: minimize `y`, with

```text
g = [-4*x - 3*y + 19,
      x + 2*y - 11,
      3*x + y - 13,
     -y].
```

Original reference for both: Ben-Ayed and Blair (1990), *Computational
difficulties of bilevel linear programming*,
[DOI](https://doi.org/10.1287/opre.38.3.556).

### LiuHart1994

Leader: minimize `-x - 3*y`, with `G = [-x]`.
Follower: minimize `y`, with

```text
g = [-x + y - 3,
      x + 2*y - 12,
      4*x - y - 12,
     -y].
```

Original reference: Liu and Hart (1994), *Characterizing an optimal solution to
the linear bilevel programming problem*,
[DOI](https://doi.org/10.1016/0377-2217(94)90155-4).

## Validation and use

```sh
python3 -m unittest discover -s tests -p test_public_instances.py -v
```

The test checks all seven reference leader objective values against the
optimal-face enumeration oracle, then independently resolves the original
follower at the returned leader decision and checks primal feasibility and
follower objective agreement. The checked run passed all seven subcases.
Use `public_instances()` for fresh models or `get_public_instance(name)` to
select one by its original BOLIB name. No archive download is needed to run the
transcribed instances.
