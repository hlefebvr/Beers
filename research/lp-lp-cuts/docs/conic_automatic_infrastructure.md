# Automatic conic policy infrastructure: release profile remains disabled

Validation status, 2026-10-26: source `1fd2ba312` passed Release configure/build,
the focused tests, all222 registered bilevel cases,116 ordinary cases
(2071 assertions), and C API. Independent source review found no required
fixes. The before/after CLI checks retain six optimal objective pairs: hp1
in both LP-LP/MIP-LP with parent off/on, and general20 in LP-LP off/on.
An additional general20 MIP-LP baseline diagnostic hit30s and is retained,
not counted as a correctness pair. [All validation artifacts](../results/automatic_conic_infrastructure_validation/validation-summary.json)
and [mode checks](../results/automatic_conic_infrastructure_validation/mode_comparison.json)
are saved. `conic_automatic_profile()` deliberately remains `kDisabled`.
No non-disabled release profile has an end-to-end runtime validation.

The fixed structural class still contains all seven independently verified
models: the five OR15 cases plus `pb6.dat-50` and `sento1.dat-50`. No item
threshold or name exception removes the two new cases. Their completed
three-seed bundle/control ratios are approximately1.267,1.127,1.218 with all
six solves retained, so broad static activation is not justified by those
results. The better OR15 combined/control result and mixed incremental
comparisons do not override this regression. A future delivery strategy can
be evaluated without changing the mathematical detector or these guards.

## Implemented source contract

`packing_cut_policy` owns a pure resolved conic policy with three explicit
profile values: disabled, unit-only, and slack-plus-radial. Tests can pass a
profile argument; no environment variable or learned selector chooses one.

With the parent unset, an enabled profile requires LP-LP and strict original
packing structure with `1<=n<=128`, `6<=resources<=32`, and `2<=budgets<=64`.
Cheap dimensions precede a matrix scan. Disabled profiles and dimensional
misses do not inspect matrices. Explicit parent off returns before child
parsing/detection. Explicit parent on preserves manual broad producer admission,
five-second/three-round/20-row defaults, and unset rank/slack/menu children off.

Explicit children retain the established boolean and numeric parsers, including
invalid-value fallbacks and zero allowance. Children never activate a disabled
parent. Explicit radial on/off keeps its independent owner; only an unset
radial parent can receive the automatic companion. Explicit rank/menu remain
off unless requested, regardless of the bundled profile. Explicit late radial
delivery remains an override of the default early-row bundle and therefore
changes the measured configuration.

Constructor resolution occurs before bilevel presolve and contributes to the
genuine raw snapshot only when conic work exists. Root facades resolve from
that raw snapshot, following the existing price pattern, and pass explicit
Settings activation overrides. Thus automatic activation would not be blocked
by the producer's legacy default-off environment gate. Direct helper callers
retain environment behavior unless they supply the override; the existing
radial `automatic_exact` direct activation behavior is also retained.

MIP-LP conic requests retain the current facade refusal, and automatic MIP-LP
requests do no conic work. The independent manual radial relaxation-bound
path remains available for MIP-LP. No variable types, names, original indices,
annotations, core MIP interfaces, branch policy or incumbent injection changed.

## Scoped radial companion

The new `automatic_companion` mode is distinct from `automatic_exact` and
the two flags are mutually exclusive. Companion activation alone does not
turn on a public direct helper: the resolved caller supplies the activation
override. Before auxiliary work the producer checks the strict conic size
class, original target prefix/names and continuous target primal columns,
then reruns the native coefficient detector. The usual dense-positive radial
certificate requirements remain in force.

The companion computes the same globally valid uniform radial lower bound
as manual RP and defaults to an early original-primal row. It does not run
the legacy exact-gap upper seed. The existing unset single-budget automatic
path retains that gap criterion. Independent explicit manual RP remains on
its established broader path, including its integer-target preservation.

The bundled policy reproduces the existing manual units+slack+uniform-RP
configuration only when that profile is selected and relevant children are
unset. Conic children share their existing five-second/three-round/20-row
allowance; RP keeps its existing separately accounted five-second allowance.
Both remain bounded by the caller's remaining deadline. No new hidden budget
was added. A zero conic seconds/rounds/cut allowance also suppresses the bundle's
automatic RP addition, while independent RP requests/policies keep their
existing semantics.

## Executed validation controls

- Pure policy tests cover held/unit/bundled profiles, parent unset/off/on,
  child overrides and invalid values, zero effort, mode/type distinctions,
  original-data immutability, all size/resource/budget boundaries, malformed
  counts and nearby objective/gate coefficient refusals.
- Conic producer tests use an existing known infeasible donor face to prove
  explicit Settings activation delivers a certified row with the parent
  unset, and an override disable performs no probe/selector under parent on.
- A six-resource/two-budget analytic radial fixture has true follower minimum
  one but uniform radial bound nine-tenths. The companion test requires one
  early row and exactly seven branch LPs with no upper seed. A matched
  `automatic_exact` control must decline delivery. This distinguishes the
  modes by observed behavior, not only flags.
- Companion controls cover default direct-helper off, explicit disable,
  wrong class, integer target, stale name, zero work, conflicting modes,
  and preservation of original types/pair indices.

The central build and validation above used the exact checkpoint source,
separately from all previously sealed timing pins. Pure non-disabled policy
tests plus explicit producer overrides do not establish end-to-end automatic
release behavior. The default remains disabled pending a useful measured
profile and its integration checks.
