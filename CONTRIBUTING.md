# Contributing to Beers

Pull up a stool. Contributions are welcome, from a typo fix to a new branching rule.

## Build and test

```shell
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_BEERS=ON -DBUILD_TESTING=ON -DALL_TESTS=ON
cmake --build build -j
ctest --test-dir build -R beers
```

Run the `beers` suite before you open a pull request; a change to the shared LP, presolve or
MIP code also runs the full `ctest --test-dir build`. A test that fails is a finding: fix the
code or explain the failure, but do not weaken, skip or delete the test to make it pass.

## Performance changes

Bring numbers. A change that claims to make Beers faster or slower comes with an A/B run of the
same build with only that change switched, on a benchmark subset rather than a single instance,
and with wrong answers checked against known optima. Where trees are noisy, as on pure-pair
models, compare several seeds: a single seed can change node counts a lot. Put the ratios
and the instance set in the pull request.

## Branches, commits and pull requests

- Branch off `develop` and open the pull request against `develop`. The repository opens on
  `main`, the last release, so GitHub offers `main` as the base; a pull request opened against
  `main` is moved to `develop` automatically.
- Keep one logical change per commit. Commit subjects read `area: summary`, for example
  `presolve: keep pair bounds on column substitution`.
- Pull request titles read `type(scope): summary`, with the scope optional, for example
  `fix(presolve): preserve pair bounds` or `docs: explain the exit codes`.
- Add one line under `Unreleased` in [`CHANGELOG.md`](CHANGELOG.md), in the group that fits
  (`Added`, `Changed`, `Fixed`, `Removed`).

## Bugs, questions and private matters

Beer gone flat? [Open an issue](https://github.com/thkleinert/Beers/issues/new/choose) with the
command line, the instance (or a way to get it) and the log; the answer helps the next guest
too. For what does not belong in public, such as a security problem or a confidential instance,
write to cheers@beers-solver.com.

## Conduct

Everyone at the bar follows the [Code of Conduct](CODE_OF_CONDUCT.md).
