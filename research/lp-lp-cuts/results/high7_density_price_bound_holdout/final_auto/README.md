# Final automatic-mode validation and delivery

The immutable `lp-density-auto-4b8b86f00` executable/private-library pin
records source `4b8b86f005ad15c868cfbbb3ff9316308df6f281`. After the
same-case seed holdout finished, its Release configure/build, 18 focused
tests, all 250 bilevel tests, 116 ordinary HiGHS cases with 2071 assertions,
and one C API test passed. The validation record checks unchanged native
source hashes and HConfig's final source hash. Full logs, runner scripts,
scheduling record and pin metadata are retained here; binary payloads are
omitted.

All 21 actual native captures completed: seven cases in default, force and
off modes, five seconds per capture, one thread and at most three jobs.
Every default and forced capture delivered 15 rows, and every off capture
delivered zero. All 105 default and 105 forced caps match the independently
certified timing pin's original-row/dual-column mapping, coefficients,
represented caps and reported strict-capacity enclosure exactly.

The separate read-only [identity replay](verify_saved_identity.py)
independently recomputes the strict high-item load for all 210 caps and
verifies their exact identity, the mode labels and absence of other active
experimental row families. It passes with zero LP calls. Complete results
are retained in [independent-identity.json](independent-identity.json).
These short captures prove delivery identity; they are not a second runtime
benchmark of the automatic build.

Unset/empty/`auto` enables the known bound only for a supported strict
canonical packing match with at least three follower resources; `0` disables
it and `1` forces supported resource counts. There is no filename or
item-count fit. Mathematical certificates, all-optimal-KKT validity, direct
row publication and ordinary presolve remapping are unchanged. The observed
initial root LP objective is unchanged to printed precision; no initial-LP
objective improvement is claimed.

[controller/complete.json](controller/complete.json) is the completed
automatic identity checkpoint. The earlier full-suite validation record's
`seven_case_auto_force_identity` field deliberately retains its original
"pending separate root-owned immutable-pin mechanism" value: that stage
preceded the captures, and the completed controller record follows it.
Original statuses are preserved rather than rewritten.

The [archive manifest](archive-manifest.json) records source/archive hashes
and original byte counts for 42 files, including all 21 compressed capture
logs. This checkpoint supplements the complete
[84-run audit and regression report](../README.md), which measures explicit
on/off on the earlier immutable timing pin. Same cases with held-out seeds
establish seed repeatability, not independent-family generalization. sento1's
five-of-six-seed regression remains part of the recorded evidence.
