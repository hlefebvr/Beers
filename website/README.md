# Beers website

The project site: what Beers is, how it works, its options, benchmark history,
measured negative results, contributors and citation. A static
[Astro](https://astro.build) site; nothing here is part of the CMake build.

## Run it locally

Needs Node.js 22.23.4 or newer (`.node-version`).

```shell
cd website
npm ci
npm run dev        # http://localhost:4321, rebuilds on save
npm run build      # writes dist/
npm run preview    # serves dist/
```

## Where the content comes from

| Page | Source |
|---|---|
| Tap list, `llms.txt` options | `beers/docs/solver_options.md` (feature-control table), parsed at build time by `scripts/prepare.mjs`; reader-facing notes in `src/data/taps.js` |
| Brewing history | `data/runs/<set>/<tag>.json`, one file per instance set and release ([format](data/README.md)); the tasting notes are the released sections of `CHANGELOG.md`, parsed at build time by `scripts/prepare.mjs` (`Unreleased` is not shown); how each set's instances were chosen in `src/data/sets.js` |
| How it's brewed | `src/data/brewed.js`, a condensed version of `beers/docs/solver_flow.md`; change both together |
| Spilled batches, flags, exit codes | `src/data/site.js` |
| Bar staff (with the citation) | `src/pages/bar-staff.astro` |

The build fails if `src/data/taps.js` has a note for an option that
`solver_options.md` no longer lists. A new option in `solver_options.md` shows up
on the tap list automatically, with the first sentence of its documentation;
add a note in `taps.js` to give it a group and a plain description.

Everything else in the table is hand-written and not checked by the build. A
release reads it against the solver; see step 4 of
[`RELEASING.md`](../RELEASING.md).

Until `data/runs/` holds real results, the build writes synthetic ones and the
Brewing history page says so.

## Deploy on Cloudflare Pages

In the Cloudflare dashboard: *Workers & Pages → Create → Pages → Connect to Git*,
pick this repository, then:

| Setting | Value |
|---|---|
| Production branch | `main` |
| Framework preset | Astro |
| Root directory | `website` |
| Build command | `npm run build` |
| Build output directory | `dist` |
| Build watch paths, include | `website/*`, `beers/docs/*`, `CHANGELOG.md`, `beers/app/presets.cpp` |
| Environment variable (production and preview) | `NODE_VERSION` = an exact version ≥ 22.23.4, e.g. `22.23.5` |

`.node-version` says only `22`; without `NODE_VERSION` the build image may pick an
older 22.x than `package.json` allows.

The build reads `beers/docs/` and `CHANGELOG.md` from outside the root directory; Cloudflare checks
out the whole repository, so this works. The watch paths keep solver-only commits
from triggering site builds. Every other branch gets a preview URL.

To keep the site private until the paper is submitted, put
a self-hosted *Zero Trust → Access → Applications* app in front of both
`<project>.pages.dev` and `*.<project>.pages.dev` (the wildcard alone leaves the
production hostname open; the bare hostname alone leaves previews open), with a
policy that allows only your group's email addresses. Remove it, and add a custom
domain, when the repository goes public.

## Adding a release to Brewing history

1. Run the release tag on the reference machine (same instance sets, limits and thread count as before).
2. Write one file per instance set to `data/runs/<set>/<tag>.json` in the [format](data/README.md).
3. Rename the `Unreleased` section of `CHANGELOG.md` to the tag and date ([RELEASING.md](../RELEASING.md)).
4. Commit them; the next build picks them up.
