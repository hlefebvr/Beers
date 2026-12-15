# Releasing Beers

This is the release procedure, written as a checklist an agent can follow
from start to end. Work through the steps in order and tick them off in the
release pull request.

## Who does what

Two kinds of step belong to the owner alone:

- merging into `main`;
- creating, moving or deleting a tag (`beers-vX.Y.Z`, and the `-rc` tags of
  a quick release).

An agent does everything else. When the checklist reaches an owner step,
the agent stops, reports what is ready and asks. It does not merge into
`main`, push to `main` or touch a tag, even if it has the rights to. An
exception to the acceptance rule below is also the owner's decision.

## Branches and versions

- `main` is the stable branch and the repository's default branch, so a
  clone or a visitor gets the last release. It moves only at a release, and
  the release tags live on it. The website deploys production from `main`.
- `develop` is the integration branch and the target of every pull request
  except a release's or a hotfix's. A pull request opened against `main` is
  moved to `develop` by the `retarget-pr` workflow
  ([`.github/workflows/retarget-pr.yml`](.github/workflows/retarget-pr.yml));
  it leaves `release/*` and `hotfix/*` branches and the owner's own pull
  requests on `main`.
- `release/0.Y` is a short-lived branch cut from `develop` for one release.
  It takes fixes only; the acceptance campaign runs on it.
- Tags are named `beers-vX.Y.Z`, and release candidates `beers-vX.Y.Z-rcN`.
  `beers --version` derives the version from them and falls back to
  [`beers/VERSION`](beers/VERSION) outside git; CI fails when a tag on
  `HEAD` disagrees with `beers/VERSION`
  ([`beers/tools/check-version-tag.sh`](beers/tools/check-version-tag.sh)).
- Versions stay at `0.x.x` until the first paper submission. A regular
  release raises `Y`; a hotfix raises `Z`. The owner confirms the number.
- Paper computations run from a tag, never from a branch.

## Regular release

### 1. Prepare the release branch

- [ ] Ask the owner for the version `0.Y.0` and confirm that `develop` is
      ready to be cut.
- [ ] Fetch and cut the branch from fresh `origin/develop` in its own
      worktree:
      `git worktree add -b release/0.Y ../beers-release-0.Y origin/develop`.
- [ ] Set [`beers/VERSION`](beers/VERSION) to `0.Y.0`.
- [ ] Read the `Unreleased` section of [`CHANGELOG.md`](CHANGELOG.md)
      against `git log --first-parent --merges` since the previous tag. Add
      missing user-facing entries, drop duplicates, keep each line short.
      Leave the heading as `Unreleased` for now.
- [ ] Commit (`release: prepare 0.Y.0`), push the branch, and open a draft
      pull request from `release/0.Y` into `main` titled
      `chore(release): beers-v0.Y.0`. Its body carries this checklist.

From here on the release branch takes fixes only. A fix is a pull request
into `release/0.Y` with its own `CHANGELOG.md` line under `Unreleased`; it
reaches `develop` through the merge back in step 5.

### 2. Test

- [ ] Configure a fresh Release build of the release branch with
      `-DBUILD_BEERS=ON -DBUILD_TESTING=ON` and build it (the commands are
      in [the development skill](.agents/skills/bilevel-development/SKILL.md)).
- [ ] Run the full test suite locally (this run, not CI, is the release
      gate), `ctest --test-dir build --output-on-failure`,
      not only the `beers` selection. Confirm the `beers_*` cases were
      registered and ran. Every test must pass.
- [ ] Run the `mip-lp` checks the development skill asks for when the
      release changes model construction, relaxation or integrality.
- [ ] Run the release panel of the random bilevel check
      ([beers/docs/random_bilevel_check.md](beers/docs/random_bilevel_check.md))
      on the same build:
      `python3 beers/tools/random_bilevel_check.py run --beers build/bin/beers --panel release -j 6 --results release-panel.tsv`.
      No wrong answer and no crash on the release panel; undecided and
      drift counts recorded in the release pull request.

### 3. Acceptance campaign

The campaign compares the release branch with the previous release on the
reference machine. Launching it, reading its results and publishing them
belong to the evaluation repository; see that repository's `AGENTS.md` and
its `curated-benchmark` skill for the commands, the instance set and the
machine. Benchmark an immutable build of the release branch tip, and record
the commit you benchmarked. The reference is the previous release tag; for
the first release, ask the owner which build to compare against.

The release is accepted when all of the following hold:

- [ ] The total shifted-geomean time ratio, release over previous release,
      is at most 1.01.
- [ ] The branch-and-bound shifted-geomean time ratio is at most 1.01.
- [ ] No instance family has a ratio above 1.05. A family above 1.05 is
      judged on a seed panel instead of the single-seed campaign (see
      below); it passes if the panel puts it at or below 1.05.
- [ ] The shifted-geomean time ratio over the hard bracket is at most
      1.05, and no instance in it is more than twice as slow, times under
      1 s taken as 1 s. The hard bracket is the "≥ 10 s" row of Brewing
      history's comparison (`website/src/scripts/history.js`): the
      instances that at least one release solves and that take at least
      one release 10 s or more, an unsolved or wrong result counting as
      the time limit. A release that loses a solve there almost always
      fails the second check. If either check fails, run every instance of
      the campaign's bracket at seeds 0 to 4 (`--seed`, seed 0 rerun) in a
      seed panel. An instance's time is the mean over its seeds, an
      unsolved or wrong run counting as the time limit. The bracket passes
      if the shifted-geomean ratio of these means is at most 1.05 and no
      instance's ratio of means, times under 1 s taken as 1 s, is above 2.
- [ ] No wrong result: no claimed optimum that disagrees with a known one,
      and no infeasible claim on an instance with a known optimum.

A seed panel runs the benchmarked build of the release and the previous
release tag on the reference machine, with the campaign's options and time
limit, and only on the instances the criterion names.

If a criterion fails, the release is not accepted. Fix the cause on the
release branch and run the campaign again, or report the numbers to the
owner. Accepting a release that misses a criterion is the owner's decision.

Record the ratios, the family table, the hard bracket's ratio and its
slowest instance, any seed panel and the benchmarked commit in the release
pull request.

### 4. Finish the release branch

- [ ] Rename the `Unreleased` heading of `CHANGELOG.md` to
      `beers-v0.Y.0 - YYYY-MM-DD`, with the date you expect the tag, and
      add a new, empty `Unreleased` section above it.
- [ ] Set `version` and `date-released` in [`CITATION.cff`](CITATION.cff) to
      the release and the date you expect the tag.
- [ ] Add the benchmark data for the website: one file per instance set at
      `website/data/runs/<set>/beers-v0.Y.0.json`, in the format of
      [`website/data/README.md`](website/data/README.md). The runs must use
      the same instance sets, time limit, thread count and machine as the
      earlier releases' files. Any tool that writes that format will do;
      the README is the contract. Add any optimum that has become known
      since the last release to `website/data/optima.csv`.
- [ ] Build the website (`npm ci && npm run build` in `website/`) and check
      that Brewing history shows the new release and its notes.
- [ ] Read the website's hand-written content against the release; the
      build does not check it. The table in
      [`website/README.md`](website/README.md) names the source of every
      page.
      - How it's brewed (`src/data/brewed.js`) against
        `beers/docs/solver_flow.md`, and `solver_flow.md` against the
        release's `CHANGELOG.md` section.
      - Flags and exit codes (`src/data/site.js`) against `beers --help`.
      - The home page's quick start and the design decisions against the
        build instructions and the release's behaviour.
      - Tap list: every option the release adds has a note with a group
        in `src/data/taps.js`; the build prints how many options have one
        ("N options, M curated").
      Corrections go into a pull request into `develop` like any other
      change. If the release needs one, it needs a fix period: use the
      regular release, or fix on `develop` and ask for the next `-rc` tag.
- [ ] Draft the GitHub release text: the version, the date, the
      `CHANGELOG.md` section of the release, and the acceptance ratios.
      Put it in the release pull request.
- [ ] Check that the solver sources are unchanged since the benchmarked
      commit: `git diff --stat <benchmarked commit> -- . ':!CHANGELOG.md' ':!CITATION.cff' ':!website'`
      prints nothing. If it prints anything, test and benchmark again.
- [ ] Mark the release pull request ready for review.

### 5. Owner steps, then the merge back

**Stop here and ask the owner** to:

- merge `release/0.Y` into `main`;
- create the tag `beers-v0.Y.0` on the merge commit and push it.

After the owner confirms both:

- [ ] Check out the tag, run `beers/tools/check-version-tag.sh` and
      confirm that `beers --version` built from the tag prints `0.Y.0`.
      CI runs the same script on a tag push; the local run is the gate, so
      a release does not depend on CI being available.
- [ ] Merge back: on a branch `chore/merge-back-0.Y.0` cut from
      `origin/develop`, run `git merge origin/main`. In `CHANGELOG.md` keep
      the entries that landed on `develop` since the cut under
      `Unreleased`, above the released section. Open a pull request into
      `develop`; it may be merged after review and green tests.
- [ ] Publish the GitHub release from the drafted text against the
      existing tag:
      `gh release create beers-v0.Y.0 --verify-tag --title "Beers 0.Y.0" --notes-file <file>`.
      `--verify-tag` makes `gh` refuse rather than create a missing tag.
- [ ] Delete the `release/0.Y` branch once the merge back is in `develop`.

## Quick release

When a release needs no fix period, an `-rc` tag on `develop` takes the
place of cutting the release branch before the campaign.

- [ ] Prepare `CHANGELOG.md` and `beers/VERSION` as in step 1, in a normal
      pull request into `develop`.
- [ ] **Stop and ask the owner** to tag the resulting `develop` commit
      `beers-v0.Y.0-rc1`.
- [ ] Run steps 2 and 3 on the tagged commit.
- [ ] If the release is accepted, cut `release/0.Y` at the `-rc` tag and
      continue with step 4. If it is not, fix on `develop` and ask the owner
      for `-rc2`.

`beers --version` reports a build of the commit tagged `beers-v0.Y.0-rcN`
as `0.Y.0-rcN`, and commits after it report `0.Y.0-rcN-<n>-g<sha>`, as commits
after a final tag do. CI's version check compares the tag without its
`-rcN` suffix with `beers/VERSION`; any other suffix fails it. When the
release tag `beers-v0.Y.0` later lands on the same commit, it names the
build, and of several `-rc` tags on one commit the highest `N` does.

## Hotfix

A fix that cannot wait for the next release goes on a branch from `main`.

- [ ] Cut `hotfix/0.Y.Z` from the tag of the release it fixes, for example
      `git worktree add -b hotfix/0.3.1 ../beers-hotfix-0.3.1 beers-v0.3.0`.
- [ ] Make the fix with its `CHANGELOG.md` line under `Unreleased`, and set
      `beers/VERSION` to `0.Y.Z`.
- [ ] Open a pull request into `main` and run the same gates: step 2,
      including the release panel of the random bilevel check (no wrong
      answer and no crash on the release panel; undecided and drift counts
      recorded in the release pull request), the acceptance campaign of
      step 3 against the release it fixes, and step 4.
- [ ] **Stop and ask the owner** to merge into `main` and create the tag
      `beers-v0.Y.Z`.
- [ ] Merge back into `develop` as in step 5, and publish the GitHub release.
