# Benchmark results for Brewing history

One JSON file per instance set and release tag:

```
data/runs/<set>/<tag>.json      e.g. data/runs/espresso-155/beers-v0.1.0.json
```

All runs of one set must use the same instances, time limit, thread count and
machine (the build refuses a set whose time limits differ); that is what makes the plot over releases meaningful. If the machine
changes, re-run the older tags on the new one.

The release notes are not part of these files: Brewing history takes them from
the release's section of `CHANGELOG.md` at the repository root.

## Format (schema 1)

```json
{
  "schema": 1,
  "tag": "beers-v0.1.0",
  "date": "2027-01-15",
  "set": "espresso-155",
  "machine": "short description of the reference machine",
  "time_limit": 300,
  "threads": 1,
  "results": [
    {
      "instance": "interdiction/cclw/interdiction40-7",
      "family": "interdiction",
      "status": "optimal",
      "time": 12.41,
      "objective": -103.0,
      "known_optimum": -103.0
    }
  ]
}
```

| Field | Meaning |
|---|---|
| `status` | `optimal`, `infeasible`, `time_limit`, `memory_limit`, `numerical` or `error` |
| `time` | wall seconds; anything for an unsolved instance (it is drawn at the time limit) |
| `objective` | the reported objective, or `null` |
| `known_optimum` | the reference optimum, or `null` if none is known |
| `family` | the group used in the per-family chart |

An instance counts as **solved** when its status is `optimal` or `infeasible` and
it is not wrong. It is **wrong** when a known optimum exists and the run reports
`infeasible`, or reports `optimal` with no objective or one off by more than
`1e-6 · max(1, |known_optimum|)`. The shifted geometric mean uses a 10 s shift
over the instances every release of the set solves.
