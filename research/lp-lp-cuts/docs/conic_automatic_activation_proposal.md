# Automatic conic activation: structural proposal, performance decision pending

The intended delivered behavior is useful cuts with the parent environment
variable unset. This note specifies a structural class and wiring contract;
it does **not** establish that automatic OR15 activation is performance-positive.
No native code changed. The current conic results are mixed, and the new
slack/radial configuration still needs complete paired repeat review before
the root owner selects an automatic profile.

Update, 2026-10-26: the [complete native census](../results/conic_automatic_policy/native-census-report.md)
now covers all 264 selected models. It finds 73 packing matches and **seven**
members of the proposed automatic class, including `pb6.dat-50` and
`sento1.dat-50` beyond OR15. Both need the selected profile measured; no new
item threshold should hide these additional members. The original structural
proposal is retained below, with implementation still pending root review.

## Eligible raw class

Proposed automatic admission requires all of:

- `LP_LP` mode, followed by the existing continuous-target/type/name guards.
- The existing strict original-data `vector_price_bound::detect` packing
  structure: equally many leader/follower items, exact bijective unit gates,
  genuine zero lower bounds and compatible upper bounds, positive equal
  follower/leader profits, zero-sum linear objectives, nonnegative follower
  resources and positive capacities, and genuine leader-only packing budgets.
- `1<=items<=128`, `6<=resources<=32`, `2<=leader_budgets<=64`.

These are coefficient and machine-independent size guards. They use no name,
family label, seed, objective estimate, measured gain, or runtime. The resource
guard separates the existing scalar/two/four/five-resource automatic price
classes; the multi-budget guard excludes the existing single-budget radial
class, including the 29-resource example. The upper limits are existing conic
engineering allowances, not mathematical restrictions.

Sparse follower resources are allowed by the native detector. The independent
Python price collector's extra integer/full-support requirements must not
become accidental automatic-activation requirements. Original integer types
may be relaxed by `LP_LP`; they do not alone rule out admission. `MIP_LP`
automatic activation remains refused, as required by the current producer
contract, regardless of raw structure.

Cheap dimension checks should run before any matrix scan: mode, item count,
equal leader/follower counts, leader-budget count, and tentative resource count
`ll_rows-items`. On a genuine match, the strict detector verifies that exactly
one gate per item was subtracted. These early checks can reject nonmatches
without data copies, clone construction or auxiliary work.

## Three-state parent and child semantics

Follow the presence-plus-shared-parser pattern in `packing_cut_policy.cpp`.
Only an **unset** parent means automatic; do not silently reinterpret the
literal word `auto`, an empty value or other existing parser syntax.

| Parent state | Result |
|---|---|
| Explicit `0` / recognized off value | Disable the entire conic family immediately, even if a rank/slack/effort child is set. |
| Explicit `1` / recognized on value | Preserve current manual activation, legacy effort defaults and broad producer admission/refusals; do not apply the narrower automatic class. |
| Unset | Enable the eventually approved automatic profile only on the strict structural class above. |

Use `getenv()!=nullptr` to distinguish presence, and the shared boolean helper
for its existing value/warning behavior. Explicit child settings always keep
their established parsers, caps and invalid-value fallbacks. Child seconds,
rounds, cut caps or child `1` values cannot resurrect an explicitly disabled
parent or activate an automatic structural nonmatch. Parent `1` does not
inherit new automatic child defaults: unset rank/slack children remain off
under today's manual behavior. Explicit child `0` must override a future
automatic child default of on. Zero effort retains its documented no-work
meaning.

## Policy alternatives awaiting evidence

| Candidate automatic profile | Conic units | Slack child when unset | Rank child when unset | Additional radial floor |
|---|---|---|---|---|
| A: unit-only | on | off | off | none beyond existing radial policy |
| B: combined candidate | on | on | off | uniform radial, only if that complete profile wins the paired review |

Neither row is selected for release by this note. The structural class should
be frozen before evaluating complete outcomes; no per-instance gain selector
should choose between profiles after the fact. Existing rank negatives do
not support making rank automatic. Explicit rank requests can retain their
manual meaning when a parent is active.

For profile B, preserve explicit `HBS_RADIAL_POLICY_BOUND=0`; an explicit `1`
remains an independent manual request. Parent conic `0` disables any newly
introduced conic-bundle radial activation, without changing the pre-existing
single-budget automatic radial policy or independent manual radial request.
The radial owner needs the same resolved-activation override if a bundle is
chosen. Do not broaden `radial_policy_bound::enabled_for` to all high-resource
instances merely to activate this one class.

## Constructor snapshot and producer wiring

The current `conic_exchange_cuts::enabled()` is environment-only/default false.
It is consulted in both the pre-presolve constructor snapshot condition and
the root facade; the producer repeats that gate. Changing only one site would
leave automatic work blocked or would lose the genuine raw snapshot.

Use a resolved `ConicRootPolicy` beside `PriceRootPolicy`, with fields for
effective activation, manual/automatic origin, child selections, allowances,
counts and a reason. Resolve on `data_` **before** bilevel presolve. Cache the
decision or recompute only from the preserved raw snapshot. A selected parent
contributes to `response_certificate_data_`'s constructor-copy condition.
Automatic nonmatches contribute no copy. A manual unsupported request can
still retain a snapshot so the producer emits its established detailed refusal.
`MIP_LP` returns before probes; an explicit manual request can keep its existing
mode-refusal message without requiring a raw copy solely for this family.

The root facade must consume the resolved decision rather than the old bare
`enabled()` gate. Following the vector-price Settings pattern, add an explicit
activation override for this facade; direct public producer calls retain
their legacy environment-only behavior unless an override is supplied. This
also avoids changing every independent test/API caller's activation semantics.
Re-run all target layout, backend, unit-box, continuous-type and exact direction
checks in the producer. A policy match is never a cut certificate.

Keep the existing shared five-second/three-round/20-total-row allowance,
selector/iteration limits, deadline charging, annotations and original indices.
Children share that allowance; automatic activation must not create a second
probe or independent hidden budget. Parser presence must preserve explicit
children exactly as the price policy already does.

On a conic automatic miss there is no conic raw snapshot, `Highs` clone,
probe, selector LP, callback or primal candidate. Other already-active features
may still own a snapshot; do not promise their work disappears. A dimensional
miss needs no extra conic matrix traversal. A bounded dimensional candidate
may pay strict raw detection once, without optimization. Keep ordinary misses
quiet; expose reasons through verbose diagnostics and the read-only census.

## Existing metadata and the necessary full census

The saved `native_validation_auto/structure-audit.json` covers 69 rows from
four packing families: 34 scalar KP/inter-KP/CCLW and 35 OR. Its dimensions
prequalify exactly the five 100-item/15-resource/15-budget OR cases. That
audit's strict independent/native detector was for **single-resource** price
bounds; its OR refusals are not conic refusals and must not be reused as such.

The current LUNGO CSV contains 264 rows across 20 families. The original
69-row audit left 195 uninspected. The completed native detect-only census
reads **every selected row**, without family/name filters, and discovers four
imkp matches, two of which satisfy the automatic guards. All 73 admissions
pass independent exact verification. The earlier metadata-only projection
remains archived and correctly marks native admission unknown for its scope.

Prepared sources are `scripts/census_conic_policy_raw.cpp` and
`scripts/census_conic_policy.py`. The C++ driver only loads original MPS/AUX
and calls scalar/vector structural detectors; it never constructs KKT or
calls a solve. It reports broad raw packing matches independently of the
proposed automatic size class, then reports `LP_LP` dimensional eligibility
and unconditional `MIP_LP` automatic refusal. The scalar path prevents the
vector detector's two-resource minimum from hiding one-resource packing matches.

The executed detect-only protocol, after the earlier timing finished:

1. Read the benchmark repository guidance; verify the timing machine is idle.
2. Compile the research-only driver with the reviewed task worktree's configured
   C++ flags and the same pinned private `libhighs`. Record source/binary/library
   hashes and verify actual library resolution. No solver source/CMake edit is
   needed. The actual driver used the isolated 83b321b63 header/library pin;
   its inherited MENU-test failure is preserved in the provenance and report.
3. Run it serially over all 264 CSV rows using the prepared Python wrapper.
   Preserve missing files, loader refusals and detector refusals; do not drop
   inconvenient families. Record input hashes, selection hash, detector hash,
   pin manifest and family/count summaries.
4. Require complete detector records, inspect every newly eligible family and
   validate its structural claims. This raw census does not prove target-model
   delivery or performance. Then run the selected automatic configuration's
   native correctness/preflight and complete matched performance protocol.

The lightweight stored-metadata mode was run first:

```bash
python3 -S research/lp-lp-cuts/scripts/census_conic_policy.py --selection /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/evaluation-worktree/instance-sets/lungo.csv --stored-metadata research/lp-lp-cuts/results/native_validation_auto/structure-audit.json --output research/lp-lp-cuts/results/conic_automatic_policy/stored-metadata.json
```

The completed post-timing invocation used the isolated driver and manifest
paths in place of these placeholders, with no solve/benchmark fallback:

```bash
python3 -S research/lp-lp-cuts/scripts/census_conic_policy.py --selection /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/evaluation-worktree/instance-sets/lungo.csv --instance-root /home/tkleinert/repositories/bobilib/full --detector /absolute/pinned/census-conic-policy --pin-manifest /absolute/pinned/manifest.json --output research/lp-lp-cuts/results/conic_automatic_policy/native-census.json
```

## Review gates before implementation/activation

Root review should select one complete profile using the paired repeats and
the all-selection census. Then implement all three activation sites together,
document canonical option/default semantics, and test unset/off/on parent
states, child overrides/invalid values, raw nonmatches, boundary sizes, zero
effort, missing target guards and `MIP_LP` refusal. Verify unchanged original
indices, target types/annotations and no auxiliary work on automatic misses.
Automatic final delivery is required by the user; the missing evidence cannot
be replaced by claiming mathematical detector admission is a performance win.
