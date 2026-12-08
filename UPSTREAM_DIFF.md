# This fork and upstream HiGHS

A fork of [HiGHS](https://github.com/ERGO-Code/HiGHS) extended into a solver for **linear
bilevel optimization**: the KKT reformulation's complementarity conditions are enforced by
native branch-and-bound rather than by big-M binaries. The solver is **Beers**. Upstream's
simplex, interior point and MIP solvers are unchanged in behaviour; the repository has no
PDLP and no QP solver, and `Highs::run` refuses a model with a quadratic objective.

Almost every file the fork adds lives under `beers/` or `website/`. The others are the
repository's own `README.md`, `AGENTS.md`, `CLAUDE.md`, `UPSTREAM_DIFF.md`,
`UPSTREAM_PORTS.md`, `CHANGELOG.md`, `RELEASING.md`, `.agents/`, `.claude/`,
`.github/workflows/ci.yml`, and the few files written for Beers that live in the vendored
block `third_party/highs/` and are listed in
[`third_party/highs/VENDORED.md`](third_party/highs/VENDORED.md).

Upstream's files live in `third_party/highs/`, in upstream's layout; `VENDORED.md` lists every
patched file with its reason and keeps one diff per patched file against the baseline. The
upstream files the fork changed most are Beers code under `beers/forked/`, with their HiGHS
names, next to the simplex interface of the solver object
(`beers/forked/lp_data/HighsSimplex.{h,cpp}` and `BeersSimplexSolver.{h,cpp}`) and the cut
helpers that vendored, forked and Beers files include (`beers/forked/mip/HighsCutSafety.{h,cpp}`
and `HighsCutSense.h`).

| | |
|---|---|
| **Upstream baseline** | `04024d701` — ERGO-Code/HiGHS, v1.15.1, merge of PR #3127 |
| **Last upstream sync** | `608932cfb` — everything after it is fork work |
| **Upstream ports** | since the hard fork, single ports; [`UPSTREAM_PORTS.md`](UPSTREAM_PORTS.md) records what was examined and ported |

```bash
git diff 04024d701 HEAD      # the fork, exactly: the baseline is an ancestor of HEAD
git log  04024d701..HEAD     # the fork's commits, none of them upstream's
```

That diff is the authoritative answer to "what changed", and it is always current. This file
does not restate it — a prose copy of a diff goes stale at every merge, and this one did.

**Where the explanations live instead**

| | |
|---|---|
| What the fork is, and how to build and run it | [`README.md`](README.md) — the repository's own README; upstream's is preserved at [`third_party/highs/README.md`](third_party/highs/README.md) |
| The flow through the solver, step by step | [`beers/docs/solver_flow.md`](beers/docs/solver_flow.md) |
| Module map, conventions, and the documentation index | [`beers/README.md`](beers/README.md) |
| The in-tree LP solver against pristine 1.15.1 | [`beers/docs/untuned_lp_side.md`](beers/docs/untuned_lp_side.md) |
| Other changes below the MIP layer, which affect *every* model | [`beers/docs/lp_groundwork.md`](beers/docs/lp_groundwork.md) |
| How bilevel structure reaches the solver | `beers/forked/lp_data/HighsLp.h` — `HighsBilevelAnnotations` |

---

## What is bilevel-specific, and what is not

Useful for reviewers, and for deciding what could go upstream.

**Bilevel-gated** — inert unless `HighsLp::bilevel_` is non-empty: everything the
`beers/` tree implements, the complementarity cut separators, λ-cleanup,
complementarity propagation and branching, the complementarity presolve routines, and the pair
remapping. Plain LP and MIP solving is unaffected at run time.

Note the *compilation* is not separate: the bodies under `beers/` link into `libhighs`,
so they are built into every program that links it — a change there can break a plain build
even though it cannot change a plain solve.

**Generally applicable, active on every model:**

| Change | Notes |
|---|---|
| Free-format MPS reader speedups | Pure win, no behaviour change |
| `-fno-semantic-interposition` (`beers/CMakeLists.txt`) | Bit-identical results, about 2 % of total time on the 434-instance set |
| LP solver: work counters, three correctness fixes, the NLA debug-level gate | Listed in `untuned_lp_side.md`; checked against pristine 1.15.1 by the LP agreement tests |
| `HighsCutPool` deferred retraction | Fixes a real cut-lifetime bug |
| `HighsCutSense` | Fixes a class of silent wrong-answer bugs |
| `HighsDebugSol` / `HighsImplications` hardening | Catches unsound global facts |
| Postsolve column-transform tracking | Generic mechanism, bilevel-motivated |
| Presolve dependent-equations search: work limit (`HPresolve.cpp`, `HFactor`) | Behaviour change on every model: the search's factorization stops after 3.2e9 matrix entries visited (a few seconds) instead of `max(1, min(0.01 x time limit, 1000))` s of wall clock, which was 1000 s without a time limit; a time limit inside the search now stops presolve. Rows removed are identical on the 19 `check/instances` models that run the search |

The LP solver differs from pristine 1.15.1 only as `untuned_lp_side.md` lists, and the LP
agreement tests `beers_untuned_lp_agreement_{run,optimizelp}` compare it with pristine 1.15.1 on
a sequence of LP solves. The MIP-layer changes in this table are argued result-preserving
in-source; no CI check compares them with upstream on non-bilevel models (see below).

---

## Before this is published

**Blocking**

1. **Licensing and attribution.** One of the 46 `beers/` headers
   (`data/env_flag.hpp`) carries neither the HiGHS MIT header nor an `@author` line. The
   substantive item is that **22 files credit Martin Schmidt** as `@author` — all of `padm/`
   and much of `data/`, including `instance_loader`, `model_builder`, `solution_handler` and
   the container types — and `padm/padm_heuristic.cpp:374` returns the string
   `"(c) Martin Schmidt, Thomas Kleinert"`, a copyright assertion rather than an authorship
   note. Publication needs sign-off covering all of that, and `AUTHORS` lists only upstream's
   five authors.
2. **The CI file misstates the project's intent for an open repo.** `.github/workflows/ci.yml`
   reads "This is a private fork … not for upstream contribution". Branches do get CI when they
   open a PR — `ci.yml`'s `pull_request:` trigger is unrestricted by branch, though
   `paths-ignore` skips documentation-only changes; only push-time coverage is limited to
   `main`.
3. **There is no contribution guidance of the fork's own.** `CONTRIBUTING.md` and
   `FEATURES.md` were deleted rather than left misleading: both were byte-identical to the
   baseline, so every link in them pointed at `ERGO-Code/HiGHS`, the PR instruction named a
   `latest` branch this repository does not have, and the policy paragraph — "open source for
   distribution rather than contribution" — was upstream's stance on upstream's code, read
   here as a refusal of contributions to the bilevel solver itself. `FEATURES.md` likewise
   documented v1.15.1's LP/QP/MIP release notes and nothing of the fork.

   What a published repo still needs, written fresh: whether outside contributions to the
   bilevel solver are wanted at all, a position on AI-generated PRs, which branch a PR targets
   (`main`; there is no `latest` or `master`), what CI runs (push builds only on `main`,
   PRs from any branch), and the fork-specific entry conditions — that `beers/` bodies
   link into `libhighs`, that `ctest -R beers` is the suite, that
   `docs/presolve_raw_index_contract.md` is required reading before `HPresolve.cpp`, that
   `docs/measured_negatives.md` and the documented negatives in `solver_options.md` must be
   read first, and that a performance claim needs a measurement.
   (`README.md` has been rewritten for the fork; upstream's text is `third_party/highs/README.md`,
   with upstream CI badges and the unsupported Meson build instructions removed.)

**Important**

4. **The environment-variable configuration surface was the main barrier to contribution.**
   Around 207 distinct `BEERS_*` / `HIGHS_*` names used to be read from the environment, not
   discoverable, not validated and not settable by a library user. Since 2026-11-19 every
   feature switch is a `HighsOptions` record named `bilevel_<feature>` (`-o`, options files,
   the C++ API), and a retired variable stops the run with an error. About eighty variables
   remain, all diagnostics, test hooks or determinism controls, documented in
   `beers/docs/solver_options.md`; a misspelled one is still silently ignored.
5. **Some docs reference a layout that no longer exists.** The bulk case is fixed: 189
   mentions across 20 docs named a bilevel module as `*.hpp` when the header-only tree became
   `.h`/`.cpp` pairs, and those are now corrected. The same staleness remains in **source
   comments** — roughly 200 further `*.hpp` mentions under `highs/`, `check/` and `app/`,
   including `beers/check/CMakeLists.txt`'s case commentary — and is a mechanical fix
   whenever it is wanted.

   What is left in the docs needs decisions, not a rename. Three cite the pre-internalization
   wrapper repo's layout — `incl/highs_bilevel/`, `incl/util/model_builder.hpp`,
   `mps_aux_problem.hpp`, `tests/reference_optima.txt` (`internal/bilevel_internalization_plan.md`,
   `intersection_cuts.md`, `presolve_paper_analysis.md`); three cite a `scripts/` directory
   that is not in this repository (`ll_presolve_spec.md`, `presolve_paper_analysis.md`,
   `solver_options.md`). Both groups are historically accurate where they describe past work,
   so the choice is to mark them as history or to vendor what they name. Three further
   references are simply dead: `docs/perf_benchmarking_playbook.md` (never in this
   repository), `beers/docs/env_knob_audit.md` and `beers/core/bilevel_fj.hpp`
   (both deleted), plus `highs/mip/HighsProductMcCormickCuts.cpp` (deleted, cited by
   `presolve_raw_index_contract.md` and `propagation_hardening.md`).
6. **The lab-notebook docs are gone, and their evidence was kept.** The publication roadmap,
   the experiment wishlist, the TODO list, the open-problems note, the two dated triage records
   and the deleted-branch index are deleted: a reader would have taken the first two for
   commitments, and the rest carried internal severity ratings and branch archaeology that mean
   nothing outside the original sessions. Their durable content — what was tried and measured
   worse, inert or unsound, the reductions that must not be re-enabled, the premises that were
   measured false, and the measurement methodology — is consolidated in
   `beers/docs/measured_negatives.md`, dateless and without severities, and the
   bilevel README now points proposers there. What remains of this item: several design docs
   still interleave normative contracts with dated measurement logs.
7. **No CI coverage for the non-bilevel MIP changes.** The LP agreement tests cover the LP
   solver; a regression job against upstream on a MIPLIB subset would turn the MIP layer's
   result-preserving argument into a check.
8. **CMake is the only build system.** There is no Bazel or Meson build and no Python
   package.

**Minor**

9. In-repo correctness coverage is seven unit-test binaries plus `reference_optima.txt` (21
    instances) over the checked-in models — enough to catch a wrong optimum, not enough to
    substantiate a performance claim. The 434-instance curated set the docs' measurements cite
    is not here, so a published reader cannot reproduce any reported aggregate.
