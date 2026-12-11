# Benchmark results for Brewing history

One JSON file per instance set and release tag:

```
data/runs/<set>/<tag>.json      e.g. data/runs/espresso-155/beers-v0.1.0.json
```

Any tool may write these files; the format below is the only contract. All runs
of one set must use the same instances, time limit, thread count and machine;
that is what makes the plot over releases meaningful. If the machine changes,
re-run the older tags on the new one, or start a new set.

The release notes are not part of these files: Brewing history takes them from
the release's section of `CHANGELOG.md` at the repository root.

## Format (schema 2)

```json
{
  "schema": 2,
  "tag": "beers-v0.1.0",
  "date": "2027-01-15",
  "set": "espresso-155",
  "machine": {
    "cpu": "Intel Core i7-11700K, 8 cores, 3.6 GHz",
    "memory": "128 GB",
    "os": "Ubuntu 22.04",
    "compiler": "GCC 12.3, Release build",
    "notes": "three concurrent single-thread jobs"
  },
  "commit": "f5795b23fb",
  "command": "beers -i <instance> -t 300 -j 1",
  "seed": 0,
  "time_limit": 300,
  "threads": 1,
  "results": [
    {
      "instance": "interdiction/cclw/interdiction40-7",
      "family": "interdiction",
      "status": "optimal",
      "time": 12.41,
      "objective": -103.0,
      "known_optimum": -103.0,
      "primal_bound": -103.0,
      "dual_bound": -103.0
    }
  ]
}
```

Schema 2 only adds fields, all optional: a schema 1 file is still read as is,
and the page leaves out whatever a file does not have.

| Field | Meaning |
|---|---|
| `variant` | set when the run is a release under non-default settings, e.g. `"literature"` for `beers-v0.4.0-literature`: Brewing history shows it in its own colour, outside the line of releases, and never as the previous release of another |
| `machine` | the reference machine: an object with any of `cpu`, `memory`, `os`, `compiler`, `notes`, or (schema 1) one line of text |
| `commit` | the Beers commit that was benchmarked |
| `command` | the command line of one run, with `<instance>` for the instance path |
| `seed` | the random seed of the runs |
| `status` | `optimal`, `infeasible`, `time_limit`, `memory_limit`, `numerical` or `error` |
| `time` | wall seconds; required when the status is `optimal` or `infeasible`, anything otherwise (an unsolved instance counts as the time limit) |
| `objective` | the reported objective, or `null` |
| `known_optimum` | the reference optimum, `"infeasible"`, or `null`; usually left `null` and taken from `optima.csv` (below) |
| `primal_bound`, `dual_bound` | the bounds at the end of the run, or `null`; kept for gaps at the time limit |
| `family` | the group used in the per-family table |

## Known optima

`data/optima.csv` lists the known optima, one line per instance, shared by all
sets and releases:

```
instance,optimum
interdiction/assignment-interdiction/inter-assig/2AP05-1,-38.8571428571
some/infeasible/instance,infeasible
```

The instance is written exactly as the run files name it; the optimum is a number
or `infeasible`. Lines starting with `#` are comments, and the order does not
matter, so a new instance is one new line anywhere in the file. The build fills
`known_optimum` of every result from this list, for old releases too, and stops
when an instance is listed twice, an optimum is not a number, or a run file
carries a `known_optimum` that disagrees with the list. The downloads include the
filled-in values.

An instance counts as **solved** when its status is `optimal` or `infeasible` and
it is not wrong. It is **wrong** when it has a known optimum and the run
contradicts it: reports `infeasible` for an instance with an optimal value,
`optimal` for an instance known to be infeasible, or `optimal` with no objective
or one off by more than `1e-6 · max(1, |known_optimum|)`. Brewing history says how
many instances have a known optimum, since only those are checked.

**SGM(10)** is the shifted geometric mean of the solve times with a shift of
10 s, over all instances of the set; an instance that is not solved, or solved
wrongly, counts with the time limit. Taking all instances keeps a release's
value fixed when later releases are added.

The build checks that a file's `set` and `tag` match its path, that no instance
is listed twice, that every solved result has a time, and that all runs of a set
have the same instances and the same time limit; it refuses the files otherwise. Brewing history also serves every file
for download, as JSON and as CSV.
