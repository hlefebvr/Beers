# OR810 bound-tightening diagnostic pilot: 22 cases

Prospective candidate comparison on the
[frozen diagnostic cohort](selection.json): every AUTO or packing-only SD
delivery refusal, plus one unresolved case in each four/five-resource
item-size cell. All 22 names remain in every arm regardless of outcome.
Selection uses previous baseline outcomes, so this is a mechanism study,
not an unbiased estimate of full-810 performance.

The [plan](plan.json), [names](selected-instances.txt), original input hashes
and [freeze](freeze.json) are prepared before any candidate timing. No
native experiment has been launched by preparing these files.

Three configurations run sequentially on one newly validated immutable pin:

| Arm | Full AUTO with expanded density | Exact SD row scaling | Other-resource density tightening |
|---|---|---|---|
| expanded | yes | off | off |
| scaled | yes | on | off |
| other | yes | on | on, two-second shared allowance |

Each arm uses 300 seconds including preparation, seed zero, three concurrent
single-threaded jobs. All inherited `HBS_*` and `HIGHS_COMPL_*` variables are
removed before applying the frozen profile. Earlier common experimental
exclusions are retained. New gates are explicitly off except where the arm
enables them. Critical/vector/radial AUTO behavior and its cached-primal
companions remain present.

The controller requires the root native-validation certificate checks
`hbs`, `ordinary`, `capi`, `mip_lp`, `density_force` and `auto_equivalence`;
it independently verifies executable/library manifests, private library
resolution and native-source bytes. Research-only HEAD changes are allowed;
the exact native files must match the validated pinned commit. Six actual
known-objective cases run under each candidate profile before timing.

The copied physical subset must match all 44 corresponding original frozen
input hashes. Both original and copied files are ordinary files. A process
and load gate prevents overlap with other native measurements or builds.
The runtime freeze binds the pin, certificate, arm environments, inputs,
controller and parser sources before any preflight or timed native solve.

After all three arms, the controller retains 66 planned records, including
missing/parser/error statuses, checks final objectives and bounds against
all accepted historical reference rows with original proof statuses, and
compares all new pairs and matching subsets of the three old accepted arms.
The old baselines are not rerun. Those old comparisons differ in pin/date;
the new three-arm comparison uses one common pin. The root SD relaxation
and exit dual bound are recorded separately.

All quiet logs, actual parameters, preflights, flags, pin metadata, frozen
native source and scripts are archived. Any flag produces a review marker;
no case is dropped to clear it. There are no database writes, dashboard
edits, merges, subsequent campaign launches or publication actions.

From the solver worktree, first inspect metadata without launching solves:

```sh
python3 -B research/lp-lp-cuts/scripts/run_or810_bound_tightening_pilot.py
```

Root launches only after native validation and private pinning finish:

```sh
python3 -B research/lp-lp-cuts/scripts/run_or810_bound_tightening_pilot.py \
  --pin NEWPIN --validation CERT --execute
```

The campaign directory and all result names must be fresh. There is no
automatic resume that could mix changed configurations with old logs.
