<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="website/public/logo-dark.svg">
    <img src="website/public/logo-light.svg" alt="BEERS" width="300">
  </picture><br>
  <sub>A Bilevel Exact and Extensible Research Solver</sub>
</h1>

Beers is a solver for **linear bilevel optimization problems**. It solves the KKT
reformulation with a **complementarity branch-and-bound** — no binary indicators and no big-M
constants — supported by bilevel-specific presolve, cutting planes, and primal heuristics.

Beers derives from [HiGHS](https://github.com/ERGO-Code/HiGHS): it is a hard fork of HiGHS
1.15.1 that ports single upstream fixes ([`third_party/highs/PORTS.md`](third_party/highs/PORTS.md)).
HiGHS's presolve, its MIP framework (domain propagation, cuts, the search infrastructure) and
the IPX interior point solver run underneath Beers; they are HiGHS's work, extended for
complementarity. Beers' own are the bilevel layer in `beers/` (reformulation, bilevel presolve,
complementarity branching and cuts, heuristics) and Beers LP, its dual simplex, which solves
every simplex LP by default; the built-in HiGHS simplex is the alternative
`bilevel_simplex_solver=highs`, which the literature preset selects.

The build produces the library `libbeers` and the executable `beers`. Beers is not a general
LP or MIP solver: `beers` reads bilevel instances only.

## What it does

The leader minimizes `c'x + d'y` subject to `Ax + By ≥ a`, where `y` must be optimal for the
follower's LP

```
min { f'y : Cx + Dy ≤ b,  ly ≤ y ≤ uy }
```

Follower optimality is replaced by its KKT conditions. The resulting system is linear except
for **complementarity**: for every follower row, `λ_i · (b_i − C_i x − D_i y) = 0`.

The usual treatment linearizes that with a binary indicator and a big-M constant per row,
which makes the relaxation weak and the numerics M-dependent. Beers instead **registers
each condition as a complementarity pair on the model** and enforces it in branch-and-bound:
one child forces the primal side to zero, the other the dual side. No binaries, no big-M.

With `k` registered pairs the tree is worst-case `2^k`, so the currency of every reduction in
this solver is **pairs eliminated (Δk)** — not rows and columns removed. That shapes the whole
design: a bilevel presolve that exploits *follower optimality*, complementarity cuts and
propagation, λ-bound derivation, strong-duality root bounding, and heuristics that produce
points which are bilevel feasible by construction.

## Quick start

```shell
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release   # builds `libbeers` and `beers`
cmake --build build -j

./build/bin/beers -i path/to/instance -t 300
```

An instance is an `.mps.gz` model plus an `.aux` file (the MibS/BOBILib convention, which names
the follower's rows, columns and objective); pass the path **without** the extension. Sample
instances are vendored in [`beers/check/instances`](beers/check/instances).

`beers --help` lists the flags — instance, time limit, thread count,
branching rule, cut mode, PADM mode, presolve mode. Exit status is meaningful: `0` optimal,
`1` usage/instance/exception error, `2` infeasible, `3` time limit, `4` numerical trouble,
`7` memory limit, `8` node, solution or iteration limit, `9` objective target reached, `10` unbounded
relaxation (the bilevel problem is not decided), `11` unbounded (a model that solves as a plain LP,
proven unbounded) (`5` and `6` are reserved and not produced). `beers --version` prints the
version (from the `beers-vX.Y.Z` and `beers-vX.Y.Z-rcN` git tags, falling back to [`beers/VERSION`](beers/VERSION)).

Every feature switch is a solver option named `bilevel_<feature>`, set with `-o name=value`,
an `--options-file` or a `--preset`; they are documented with their defaults and measured
evidence in [`beers/docs/solver_options.md`](beers/docs/solver_options.md).
The solver reads 84 `BEERS_*` environment variables: 65 diagnostics and reports, 14 settings
(the determinism controls, heuristic budgets and a few search numbers and one Beers LP size bound), 4 test
hooks and `BEERS_VERBOSE`, the verbosity of a library solve (the executable takes `-V`); the
test programs read 22 more. A retired
variable stops the run with an error that names its replacement option or says it was removed,
and so does any variable under an old name (`HBS_*`, `HIGHS_COMPL_*`,
`PADM_DUAL_RESOLVE`, `PADM_SOLVER_LOG`), naming its `BEERS_` spelling; any other misspelled name is silently ignored, so check spelling against that
document when a variable appears to do nothing.

> **Note on the build:** CMake is the only build system; there is no Bazel or Meson build.

## Tests

```shell
ctest --test-dir build -R beers
```

Every bilevel case is named `beers_*`. The suite is about seventy unit-test binaries (presolve
sign conventions and rules, strong-duality certificates and their refusals, cut validity and
rounding, root aggregate delivery, complementarity branching policies, user-defined heuristics,
Beers LP, the parallel tree) plus end-to-end solves checked against
[`beers/check/reference_optima.txt`](beers/check/reference_optima.txt), which lists
an optimum per instance and relaxation: benchmark instances, whose values are regression
anchors computed by Beers itself, and hand-built synthetic ones whose optima are *derived* in
that file's and the tests' comments. Plus
malformed `.aux` files that must be *refused* rather than silently reinterpreted. Most cases
run a second arm with the reduction under test switched off, so a reduction is proven to change
no optimum rather than merely not to crash.

## Where to read next

|  |  |
|---|---|
| **How the solver works** | [`beers/docs/solver_flow.md`](beers/docs/solver_flow.md) — the flow through the solver, in the order it runs. Start here |
| **Module map and documentation index** | [`beers/README.md`](beers/README.md) — one line per module, plus the index of the design and specification documents |
| **Relation to HiGHS** | [`third_party/highs/VENDORED.md`](third_party/highs/VENDORED.md) — the base and the ports, what is bilevel-gated and what is not, every patched HiGHS file |
| **Changes below the MIP layer** | [`beers/docs/lp_groundwork.md`](beers/docs/lp_groundwork.md) — LP/simplex work that affects *every* model, bilevel or not |
| **HiGHS itself** | [`third_party/highs/README.md`](third_party/highs/README.md) — upstream's README: what HiGHS is, where its documentation lives, how to cite it |

## Repository layout

Every file Beers adds is under `beers/`, apart from the repository's meta files. Upstream HiGHS
lives in `third_party/highs/`, in upstream's own layout: verbatim files, files with a recorded patch, and
upstream's tests and instances. The HiGHS files Beers changed most are Beers code under
`beers/forked/`, with their HiGHS names, because complementarity has to be understood by the MIP
layer itself; `VENDORED.md` also says which of Beers' changes to HiGHS code are bilevel-specific.
The build is the top-level `CMakeLists.txt` with `cmake/`, `beers/CMakeLists.txt` (the library)
and `beers/app/CMakeLists.txt`.

| Path | Contents |
|---|---|
| `beers/core/`, `beers/data/`, `beers/padm/` | The bilevel solver: instance loading, KKT reformulation, bilevel presolve, λ bounds, strong-duality machinery, heuristics, PADM. Its bodies compile into `libbeers` |
| `beers/mip/` | Beers' own MIP-layer units: complementarity branching and cuts, λ-cleanup and λ-probe, the root aggregate, the root primal heuristics, the tree-search driver |
| `beers/lp/` | Beers LP, the project's own dual simplex and the default simplex solver |
| `beers/node/` | The node relaxation of the tree search |
| `beers/lp_iface/`, `beers/util/` | The solver-neutral LP interface; small utilities |
| `beers/app/` | The `beers` driver (`RunBeers.cpp`), the presets and the live terminal footer (`TerminalFooter.cpp`) |
| `beers/check/` | The bilevel test suite and its vendored instances |
| `beers/docs/` | Specifications, subsystem designs, and the research record — including measured *negative* results |
| `beers/examples/`, `beers/cmake/`, `beers/tools/` | The user-heuristic example; build helpers (version, pristine-LP reference); maintenance scripts |
| `beers/forked/mip/` | HiGHS MIP files Beers owns: complementarity propagation and branching hooks, pair remapping; the cut helpers `CutSafety` and `CutSense` |
| `beers/forked/presolve/HPresolve.cpp` | The complementarity-aware presolve routines |
| `beers/forked/lp_data/HighsLp.h` | `BilevelAnnotations` — how bilevel structure reaches the solver |
| `third_party/highs/` | Upstream HiGHS 1.15.1, verbatim or with the patches recorded in `VENDORED.md` |

## Conventions that will bite you

Four, worth knowing before reading any of the code:

- **Follower rows are internally `≤`.** The loader negates `≥` rows, so every sign test taken
  from the literature must be flipped.
- **The follower objective is stored in maximize convention.** Duality-fixing signs are the
  mirror of the papers' minimize-convention statements.
- **Bilevel presolve never shrinks the instance.** Reductions pin bounds and skip pair
  registration only, so every downstream index formula stays valid and no bilevel postsolve
  exists.
- **Leader rows never enter a follower certificate** (the regime rule). Leader variable *boxes*
  are admissible; leader *rows* are not.

The full list, with the tests that pin each one, is in
[`beers/README.md`](beers/README.md).

## Getting help

Beer gone flat? [Report an issue](https://github.com/thkleinert/Beers/issues/new/choose). For
anything that should not be public, write to cheers@beers-solver.com.

## Contributing

Contributions are welcome; [`CONTRIBUTING.md`](CONTRIBUTING.md) covers building, testing,
branches, commits and pull requests.

## Licence and attribution

MIT, as upstream HiGHS — see [`LICENSE.txt`](LICENSE.txt); [`NOTICE`](NOTICE) says which code
derives from HiGHS and where its licence is. Beers is by Thomas Kleinert,
Henri Lefebvre and Martin Schmidt ([`AUTHORS`](AUTHORS)). HiGHS is by Julian Hall,
Ivet Galabova, Qi Huangfu, Leona Gottwald, Michael Feldmeier and contributors — see
[`third_party/highs/AUTHORS`](third_party/highs/AUTHORS) and
[`third_party/highs/README.md`](third_party/highs/README.md). Parts of the bilevel solver, notably the PADM heuristic
and several instance and container types, carry Martin Schmidt as co-author in their file
headers. Upstream's licence and third-party notices are in
[`third_party/highs/LICENSE.txt`](third_party/highs/LICENSE.txt) and
[`third_party/highs/THIRD_PARTY_NOTICES.md`](third_party/highs/THIRD_PARTY_NOTICES.md).

Beers runs on HiGHS. If you use Beers in an academic context, please cite HiGHS as well as
Beers ([`CITATION.cff`](CITATION.cff)):

> Q. Huangfu and J. A. J. Hall, *Parallelizing the dual revised simplex method*,
> Mathematical Programming Computation, 10 (1), 119–142, 2018.
> DOI: [10.1007/s12532-017-0130-5](https://link.springer.com/article/10.1007/s12532-017-0130-5)
