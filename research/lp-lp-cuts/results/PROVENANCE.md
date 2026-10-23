# Experiment provenance and reproduction

Machine: motherbase. Python 3.10.12, NumPy 2.2.6, SciPy 1.15.3; individual JSON
files record versions and configurations. Research branch:
`feat/lp-lp-response-cuts`, based on native solver revision `237ecd43d`.
The source snapshot and generated artifacts are committed together in this
branch. The laboratory uses SciPy's bundled HiGHS, not a rebuilt native solver.

| Artifact | Population and settings | Run scope |
|---|---|---|
| benchmark60.json | 60 generated + 4 constructed; root + 3 boxes; 8 rounds; 16 methods recorded in configuration | Broad comparison before LP time limits |
| regularization24.json | 24 generated + 4 constructed; root + 3 boxes; 8 rounds; 10 methods | Matched primary-vs-smaller-norm selection comparison before LP time limits |
| regularized60.json | 60 generated + 4 constructed; root + 3 boxes; 8 rounds; 7 methods | Completed follow-up with five-second certificate/refinement LP limits |
| public7.json | 7 faithful continuous BOLIB models; root + 3 boxes; 8 rounds | All source reference objectives verified |
| tree.json | 10 generated + 3 constructed; 150 evaluated nodes; 2 cut rounds | Spatial-tree diagnostic, root-only vs descendant-local cuts |
| map_counterexamples.json | Two exact rational polytope constructions | Singleton-fiber affine-map obstruction and its combined-envelope variant |

All completed JSONs are authoritative for their recorded method sets and
settings. The current default method menu includes additional coefficient-
selection variants; pass the saved `configuration.methods` explicitly to
reproduce an older experiment's method set. The generator, seeds and domain
rules are in `experiments/benchmark.py`. Source additions after the initial
runs include optional coefficient selection, time limits, checkpoint resume,
and diagnostic fields; do not claim bit-for-bit timing reproduction.

Source provenance for public models is in `docs/public_benchmarks.md`, including
the archive URL/hash and exact source expressions. No external download is
needed to run the seven transcriptions.

The account usage limit interrupted an initial extended run. After the user's
resume instruction, restarted the follow-up; a troublesome uncapped LP
motivated explicit five-second certificate/refinement limits. The completed
`regularized60.json` contains all 256 domains, without merging partial records.
Auxiliary bound LPs subsequently also received a five-second limit. Older
completed runs are preserved and not relabeled with those newer limits.

Timing columns are diagnostic. Exploratory processes/tests overlapped, so
these are not controlled speed comparisons. JSON failure counts distinguish
explicit certificate/oracle rejection events and failed relaxation/bound LPs.
No-candidate returns and refinement-to-primary fallbacks are not completely
classified by reason; `regularized_cuts` records how many applied cuts actually
used the secondary solution. No native benchmark database or dashboard changed.

Run from this directory:

```bash
python3 -m unittest discover -s tests -v
python3 -m experiments.public_benchmark --output results/public7.json
python3 -m experiments.search_map_counterexample --output results/map_counterexamples.json
python3 -m experiments.summarize_results
MPLCONFIGDIR=/tmp/lp-lp-cut-matplotlib python3 -m experiments.figures
```

For the extended comparison:

```bash
python3 -m experiments.benchmark --seeds 60 --rounds 8 --nodes \
  --methods hpr mccormick value response_norm partition_norm mc_response_norm mc_partition_norm \
  --output results/regularized60.json
```

Resume only with the same configuration and complete `.progress.jsonl` rows;
these transient checkpoints are ignored by Git. Completed logs are retained
with trailing whitespace stripped for repository hygiene; numerical text is
otherwise unchanged. Native C++ sources/defaults were not changed, so native
CMake/`hbs_*` tests were not used as evidence for this standalone Python lab.
