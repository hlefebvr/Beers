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

18-instance A/B (base vs frozen-gated):

- **Parity on all 18** (identical dual bound); no regressions.
- **xuLarge ~14–16 % faster** (clean machine, 3-rep min) — the dense-LP,
  pure-two-block, probe-heavy regime.
- **general / tree / rndgraph are coupled** (73–1280 dual forces *kept* by the
  gate) → no win, no harm. Only xuLarge / interdiction / bmilplib / K* / interKP
  are pure two-block.

### Verdict

A legitimate, sound, **opt-in** optimization for two-block instances — a
targeted lever (or auto-enable once an instance is detected pure two-block), not
a universal default. The frozen slice the gate can safely harvest is large only
on xuLarge; elsewhere the gate correctly protects the coupled dual solves.

## Env flags (all off by default, diagnostics-only unless noted)

| flag | effect |
|---|---|
| `HBS_COUPLING_STATS` | per node-LP count of coupling cut rows (present + binding), histogram at exit |
| `HBS_PROBE_SIDE_STATS` | probe forced-solve cost split by block (dual/primal), refute vs non-refute, gate outcomes |
| `HBS_PROBE_SKIP_DUAL_LP` | `1` = frozen-gated dual-LP skip (sound); `2` = unconditional (unsound, ceiling only) |
