# Full fifteen-resource deferred-floor comparison

Predefined cohort: every five remaining OR15 instances, seed0, 300 seconds
including preparation and delivery, jobs3/solverthreads1. Configurations
run sequentially: all research gates off, uniform radial early, then the
same uniform radial bound delivered after ordinary root processing.
No primal candidate injection or branching-policy change.

Pin: `/home/tkleinert/bench-pins/lp-or15-deferred-89b03d637`.
Source89b03d637 passed198 bilevel and116 ordinary HiGHS cases before pinning.
Executable and private library hashes are checked before each arm.
All18 actual-configuration known-objective preflights pass.
The campaign completed all15 logs with zero status/reference/all-three-pair
flags. Late delivery has a substantial `_7` speedup but loses `_5`; this
exploratory mixed result does not justify automatic activation. All three
runs are finalized in the evaluation branch; see analysis.json and full table.

Require all15 completed logs, complete status/reference/all-three-pair audit,
actual late pooled/delivered counters, and immutable pin/input hashes before
interpreting timings. Retain every instance and regression. If gains merit
continuation, run held-out paired seeds on the complete five-case cohort.
