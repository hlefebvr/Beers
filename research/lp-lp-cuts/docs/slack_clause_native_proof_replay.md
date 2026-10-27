# Exact replay of an exported native slack-clause cut

The independent checker is ready. Its arithmetic-only calibration passes;
replay of an actual native export remains a separate pipeline check after
central compilation. No build or solver call was performed to prepare or
calibrate this checker during the concurrent timing study.

After building the changed source, export one actual computed publisher
payload from the optional test-only path, then replay it without optimization:

```bash
build/bin/hbs-test-slack-clause-root --export-proof /tmp/slack-clause-native-proof.json
python3 research/lp-lp-cuts/scripts/audit_slack_clause_native_proof.py \
  --proof /tmp/slack-clause-native-proof.json \
  --output /tmp/slack-clause-native-proof-audit.json
```

The C++ exporter runs its mathematical CGLP/publisher test before exporting.
The Python checker never invokes a solver. It reads every number from the
export's binary64 hexadecimal strings into an exact `Fraction`, hashes the
input payload, and verifies:

- Canonical item/resource/gate dimensions, nonnegative packing coefficients,
  positive profits/capacities, bijective leader mapping and the original
  follower/resource-row partition.
- Strict positive profit and omitted-resource increase of the effective
  repaired improving direction, and nonpositive change of every retained
  resource. Cached validity flags are not inputs to this proof.
- Every common-domain row and zero-face branch against independently
  reconstructed original P. Coefficient scaling must be an exact positive
  power of two. Leader RHS enlargement is allowed; other represented RHS
  values must be exactly scaled. No disjunction term may disappear.
- For every term, all nonnegative multiplier dimensions and the exact sums
  `c_t=-mu_t*A_t`, `d_t=-mu_t*b_t`. Every represented gamma coefficient must
  be at least every corresponding c_t, and delta at most every d_t. No LP
  objective, numerical feasibility tolerance or optimization status enters
  this check.
- Original-column publication using the same represented gamma_a in both
  `-gamma_a*x_partner` and `delta-sum(gamma_a)`. Retained coefficients must
  match exactly. A positive tiny omission needs its full unit-box RHS
  compensation; a negative omission weakens the row. The published RHS
  must not exceed the exact compensated RHS.
- Positive represented separation at the supplied point. The point is
  guidance, not a proof premise. For the specifically named asymmetric,
  reversed-gate two-item fixture, all raw coefficients are independently
  checked against the known constants and the final row retains every one
  of 61 exact analytical follower optima on the permitted eighth-grid.

The audit reports exact rational safety slacks, source changes, mathematical
and final mapped violations, tiny compensation and checked term/grid counts.
A failed obligation returns nonzero and writes `passed=false`, so the pipeline
can refuse subsequent mechanism/timing work.

Calibrate the checker independently with no native executable:

```bash
python3 research/lp-lp-cuts/scripts/audit_slack_clause_native_proof.py --self-test
```

This uses an explicit hand-proved three-term Farkas certificate, not a
simulated native success. It passes the exact 61-point follower grid and
rejects ten deliberate mutations: invalid direction, negative multiplier,
missing term, strengthened gamma, strengthened delta, tightened common
leader domain, changed resource branch, wrong raw column map, strengthened
published RHS, and missing positive-tiny compensation. The latter has a
separate valid weakened-row control so the compensation instrument is live.
The calibration does not claim that an actual native certificate was exported.

For a general instance, the payload supplies canonical Data but not a complete
raw MPS/AUX or current KKT snapshot. Its mathematical proof and mapping replay
therefore remain conditional on the native binder's raw-domain correspondence
and the separately retained source/input hashes. This checker does not replace
those integration checks or prove novelty, root-bound improvement or runtime
benefit. The known tiny fixture has its raw constants checked explicitly.
