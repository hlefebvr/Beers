# Block structure of the KKT LP, and where it can be exploited

The KKT LP-LP node relaxation decomposes into two variable- and row-disjoint
blocks, coupled only extrinsically:

- **Primal block P** — leader `x`, follower `y`, follower-row/bound slacks;
  rows = UL constraints + LL primal constraints; carries the entire objective.
- **Dual block D** — follower row duals + bound duals `λ` in the stationarity
  rows (linear in `λ` only); **zero objective** (a pure feasibility system).

Absent coupling, `B = diag(B_P, B_D)` and the LP separates: the objective is
`min` over P, and D is just "is there a feasible `λ`". Complementarity branching
fixes exactly one bound in exactly one block, so it never couples them either.

## What couples the blocks

1. **Cuts.** Balas complementarity intersection cuts (the default, load-bearing
   `--cut-mode node` family) encode `s_i=0 ∨ λ_i=0`, so each spans a primal
   slack and a dual `λ`. SD cuts likewise (base form `d_l^T y − b^T λ + …` is
   already linear in both `y` and `λ`). Strategy cuts do **not** couple
   (primal-only, built on the HPR Kelley model).
2. **Model rows, on some instances.** The stationarity rows are `λ`-only *by
   construction* — but not universally. `neos-1109824` carries a KKT model row
   tying `λ` to an objective-bearing variable, so `λ=0` moves the objective with
   no cut and no domain change. **Two-block-ness is instance-dependent.**

## Node-LP decomposition — investigated, rejected

Idea: solve each node LP as two independently warm-started blocks, re-solving
only the block a branch touched (or Lagrangian/Schur variants for `k` coupling
rows). Rejected:

- Warm **dual simplex already** leaves the untouched block's basis alone, so it
  reclaims most of the benefit; a decomposition coordinator adds overhead on top.
- Coupling anti-correlates with tree hardness. Measured with `HBS_COUPLING_STATS`
  (per node LP, counts cut rows whose support hits both a `λ` and a primal
  column; present and active/binding): tree-50/-80 **86–97 % coupled** (binding
  border up to 29–32), general20-30 ~76 %, while the near-decoupled cases
  (xuLarge ~99 %) are root-solved (0–133 nodes) — no tree to exploit. The
  regime that needs the speedup is exactly the coupled one.

## Probe dual-side skip — sound, modest xuLarge win (opt-in)

LP-backed complementarity probing (`HighsMipSolverData::probePass` / `evalSide`)
re-solves the full monolith for each forced side. Measured (`HBS_PROBE_SIDE_
STATS`, splits forced solves by block): on pure two-block instances the
**dual-side (`λ=0`) forces are the expensive half** (up to ~135 iters/solve on
xuLarge, 54–83 % of probe wall) and yield **zero fixings** — the P-only
objective can't move under `λ=0`, so only D-infeasibility could refute, and it
~never does. The objective-bound bailout that makes forced solves cheap fires
only on objective-degrading (primal-side) probes, so it structurally can't
rescue the dual side.

`HBS_PROBE_SKIP_DUAL_LP` skips the dual-side LP **only when the objective is
provably frozen**:

- gate (a): no coupling row on `λ` (scan **all** rows — model and cut — via
  `HighsLpRelaxation::hasCouplingCut`), and
- gate (b): propagating `λ=0` changed no primal-block bound (checked against the
  domain-change-stack snapshot).

When frozen, forcing `λ=0` leaves the objective unchanged, so a full solve could
only return the base bound or D-infeasibility → skip. Otherwise (coupled, or
propagation bridged into P) → full solve, so an objective/cutoff refute is never
missed. Mode `1` = frozen-gated (sound), mode `2` = unconditional (ceiling
experiment, UNSOUND).

### Soundness: the neos lesson

The unconditional skip regressed `neos-1109824_0_100` **1.4s → 60s** by missing a
dual-side cutoff refute — because neos couples through a model row, and the
first coupling scan only checked *cut* rows. Fixing the scan to cover all rows
restores parity (0.9s, `kept coupled-cut=1`) while preserving the xuLarge win
(all dual forces `frozen→SKIP`).

### Results

> **Everything in this section is conditional on `-X`, and the original
> measurements below predate the `-R` static SD block becoming the default on
> 2026-08-08. Under the current default the gate never fires at all — see
> "The `-R` default masks this entirely" immediately after.**

18-instance A/B (base vs frozen-gated), measured before the `-R` default flip:

- **Parity on all 18** (identical dual bound); no regressions.
- **xuLarge ~14–16 % faster** (clean machine, 3-rep min) — the dense-LP,
  pure-two-block, probe-heavy regime.
- **general / tree / rndgraph are coupled** (73–1280 dual forces *kept* by the
  gate) → no win, no harm. Only xuLarge / interdiction / bmilplib / K* / interKP
  are pure two-block.

### The `-R` default masks this entirely

Gate (a) scans **all** rows. The `-R` static SD block adds McCormick rows whose
support is `{z, λ, x}`, and `hasCouplingCut` is a whole-LP, all-or-nothing
test — one such row makes every dual force "coupled". Since `-R` became the
default, gate (a) therefore fails on **100 %** of dual forces, on every model.
Measured on `xuLarge800-4` (`HBS_PROBE_SIDE_STATS=1`):

| arm | gate outcome |
|---|---|
| default (`-R`) | `frozen→SKIP=0    kept: coupled-cut=564` |
| `-X` | `frozen→SKIP=444  kept: coupled-cut=0` |

So **mode `1` is a measured no-op under the default** (median ratio 0.999 over
6 instances) — not because the gate is wrong, but because it is correctly
reporting that `-R`'s own rows couple the objective to `λ`.

Under `-X` the skip is worth far more than the 14–16 % above (2026-08-22,
`-t 120 -j 1`, single reps):

| instance | `-X` mode 0 | `-X` mode 1 | speedup |
|---|---|---|---|
| xuLarge800-4 | 10.72 s | **5.04 s** | 2.13× |
| xuLarge600-10 | 5.11 s | **3.02 s** | 1.69× |
| interKP-500-100-4-3 | 6.47 s | 6.44 s | flat (coupled, expected) |

Identical optimum and dual bound in every arm; `xuLarge800-4` is bit-identical
(0 nodes, 961 LP iterations both). Skipping only ever forgoes a valid fixing,
so a slightly different tree (`xuLarge600-10`: 14→15 nodes) is expected and
sound.

### Do not try to unblock the gate under `-R`

Two routes were built and measured, and both are dead. Do not re-propose either
without new evidence:

- **Objective-reachability-refined gate.** Classifying coupling rows by whether
  their non-lambda support reaches an objective-bearing column finds exactly
  **one** such row per target, and it is `lin_sd`. A sound refinement still says
  "coupled" and unlocks **zero** skips. A *direct*-reachability variant is worse
  than useless: `neos-1109824_0_100` has 760 coupled rows, none touching an
  objective column directly, yet its single dual force is a `cutoff` refute — it
  would reproduce the regression in "the neos lesson" above.
- **λ-only feasibility sub-LP.** Built as a genuine relaxation and run in shadow
  mode against every dual force: reproduced **0 of 269** monolith infeasibilities
  on `interKP-500-100-4-3` and **0 of 11** on `xuLarge800-4`; on neos the
  λ-only block is empty. The dual-side refutes *require* the primal block.

Also refuted: a per-solve iteration cap (refute and non-refute iteration
distributions coincide), a zero-objective/phase-1 solve (these are warm dual
simplex re-solves — primal feasibility *is* optimality, there is no separate
phase to drop), and a prefix/primal-yield gate (implemented, measured a no-op,
because the per-side stall abort (formerly `HBS_PROBE_ADAPT`, now unconditional) already suppresses the dual
tail).

Mode `2` (unconditional) remains as a **ceiling instrument only**. It is
genuinely unsound, not merely theoretically: `neos-1109824_0_100` goes
0.74 s → 162.56 s under it.

### Verdict

A legitimate, sound, **opt-in** optimization for two-block instances — but it
can only pay under `-X`, because `-R`'s own rows defeat gate (a) by
construction. Do **not** "auto-enable once an instance is detected pure
two-block" without also turning `-R` off for that instance: the detection would
succeed and the gate would still block.

For the record, `-X` + mode `1` did beat the `-R` default on all three
instances above (interKP-500-100-4-3 10.17→6.44, xuLarge800-4 7.33→5.04,
xuLarge600-10 5.22→3.02, single reps), roughly halving the gap to CPLEX on
each. This is recorded as an observation, not a recommendation: `-X` is
globally worse (309 vs 314 solved over the curated set) and **is not a
direction this project is pursuing** (decision, 2026-08-22), so the pairing is
not being developed and was never swept beyond those three instances.

Mode `1` is consequently inert in every configuration we actually run. It is
kept rather than deleted so that the negative result stays legible and `-X`
users keep the optimization; do not mistake its presence for an active code
path.

## Env flags (all off by default, diagnostics-only unless noted)

| flag | effect |
|---|---|
| `HBS_COUPLING_STATS` | per node-LP count of coupling cut rows (present + binding), histogram at exit |
| `HBS_PROBE_SIDE_STATS` | probe forced-solve cost split by block (dual/primal), refute vs non-refute, gate outcomes |
| `HBS_PROBE_SKIP_DUAL_LP` | `1` = frozen-gated dual-LP skip (sound); `2` = unconditional (unsound, ceiling only) |
