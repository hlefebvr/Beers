# Corrected resource-core mechanism screen: source-only queue

The row-offset repair `e096c3bea` restores the intended consumption LP. A
tighter valid upper C_s reduces the compensating coefficient C_s-b_s and
can strengthen a reduced-core row without changing its policy floor.
The historical 63-run and 84-run studies used distorted guidance: their
independently checked certificates remain valid, but their timing findings
do not measure the corrected selector. Preserve all historical results.

The existing Python resource-core screen builds its consumption LP correctly
and reports positive saved-point violations on five OR cases. It is a useful
prior mechanism signal, not a negative corrected-native screen or runtime
evidence. This queue therefore tests actual native delivery on the complete
seven-case cohort rather than repeating that Python synthesis.

One fixed arm uses the already validated immutable density pin
`lp-density-price-bound-abb23f8bd`, with density and every other experimental
parent off. Core settings are parent1, CORES3, FULL_TRIALS0, PROBE_MODE2.
The uniform first floor costs no weighted full-resource trials; reduced
policies retain their existing eight trials. There are exactly seven native
calls, seed0, thread1, at most three simultaneous jobs, and a20s external
process deadline per case including setup. The solver gets19s, reserving1s
for final reporting and shutdown; the controller records actual wall time
and flags deadline overshoot above0.1s. Producer work shares its
existing10s/200000 direct-iteration allowance. Native probe work is separately
reported and is not bounded by that direct-iteration cap. At most four
native probes request at most0.5s each, with at most2s total requested time;
actual native elapsed time is recorded separately and charged to preparation.
No extra preflight
solves, build, tuning, branching changes or candidate injection are queued.

Only run after BOTH initial density42 and holdout42 controllers have
completed finalization and the box has no solver/runner/build processes and
load is at most1.5:

```bash
python3 research/lp-lp-cuts/scripts/screen_corrected_resource_core.py --execute
```

Without `--execute`, the controller only prints HOLD. `plan.json` freezes
both completion gates, private pin manifest, inputs, references, environment,
seven cases, and existing seed0 feature-off300s directory. The controller
does not wait silently or bypass a failed gate. The owner must sequence this
screen before any other queued computation.

Every case and failure is retained in its own log/JSON and the seven-case
summary, including launch/parser exceptions; no failure launches a replacement
solve. The controller records actual appended
core rows, resource/raw-row/dual coordinates, consumption caps and penalties,
native work, first main `Root/Relaxation` token, last main gap/status/bounds,
and checks independent reference intervals and both directions of
primal-versus-valid-dual comparisons. Existing off300s first-root/final-gap
values are descriptive context: the19s and300s solver outcomes have different
budgets, and no timing ratio or efficacy claim is computed. Printed root
tokens have limited precision. A private probe objective is never labeled
as the main root bound.

Current logs omit consumption multipliers and full source vectors. Mapping
and C_s-b_s checks are available; independent full row recertification or
evaluation at old FIRST points is not claimed. No C++ instrumentation change
is included. The root agent assesses this mechanism result before any new
performance comparison. Defaults remain off.
