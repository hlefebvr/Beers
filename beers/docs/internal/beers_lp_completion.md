# `feat/pin-node-lp`: audit plan status and campaign record

This report answers the owner's audit of `feat/pin-node-lp` (received
2026-10-22, audited snapshot `5c32dbef01`): what each audit item became,
what is still open, and the record of every whole-solver campaign the
branch ran. The design and contract of the engine and its adapter, with the
measured reason for each choice, are in [beers_lp.md](../beers_lp.md)
and [beers_lp_design.md](../beers_lp_design.md); this file states status
only and does not repeat mechanisms.

Labels: R*n* are the measurement rounds, M*n* the pre-audit milestones,
A*n* the audit steps; campaigns are named by the binary they ran. The round
reports and the campaign result files (`RESULTS-<id>.md`) are kept with the
evaluation repository on the benchmark machine, not in this repository; the
numbers quoted here are the record.

## 1. Current state

- **Branch.** The engine series is six commits on `feat/bilevel-landing`
  (`b7aa7b883`, with the landing cleanup and the face-LP rebuild
  signature; the landing form of PR #49 moved the series there, identical
  to the timing recovery round's tree on the 60-cell panel engine on and
  to the landing with the engine off): neutral interface, engine, adapter route, MIP integration,
  tests and tools, docs. Since 2026-11-14 the series sits on `29e33b0bf`, the
  landing after the landing knob deletions (seven off switches and the face-canon check deleted;
  the `legacy-search` preset went with them), identical to the landing form's tree
  with the engine on and to the landing with the engine off. The engine
  follow-ups (the kept-budget growth rule, the holders-only liveness
  round, the driver pruning of the MIP-side driver cost study and the kept
  cap 1024 MiB) sit on that series as ordinary
  commits (tip `34249b18b`), with the record commits of the rejected
  deep-gate study, lane primal pricing census and λ-probe shallow round
  census; the second batch (eviction-gated cap, tick scale, absolute
  infeasibility rule and λ-probe work unit) follows, with the record
  commits of the code-layout noise study and the decline-path study (tip
  `b625180db`); then the tick-clock follow-up (tick floor deleted), the
  adapter copy bundle and the root PADM clamp with the record commits of
  the ic97 probe-constant study and the tick-clock / adapter-copy
  negatives (tip `47f689d1a`); then the penalty-stall study's PADM stall
  rule, the incremental memory tally and the auxiliary-LP clock with the
  completion-budget study's record (its Completion clamp stays off the branch: the owner
  decided on 2026-11-16 to keep the root Completion as the documented
  exception to the pool, since the clamp costs square47, jarama and
  supportcase12 their only incumbent) (tip `b840ff0ce`); then the pool
  study on the honest clock (polish cap under the honest clock),
  `9a374f605`; then the auxiliary-LP clock follow-up (the
  auxiliary clock books model load and PADM's block presolve / postsolve,
  the DVS tick weight 0.23) and the PADM (alt) decoupling (PADM's alternate
  run starts from
  the main run's first-iteration state, every stalled run stops, the
  max-penalty jump deleted), the landing tip `f90c65149`. The adapter and
  engine structure refactor's restructured series (tip `165d0df4d`) is
  bitwise the tree of the squashed PR #49 review fixes on a 60-cell identity panel (every non-timing
  counter of every `BEERS_LP_*` line); it cost 0.9 % B&B on a 36-cell-seed
  timing panel (geomean 1.0088, max 1.024), from layout and cross-unit call
  paths, not from any algorithmic change. The timing recovery round recovered it bitwise
  (`-Bsymbolic-functions` on the library link, the `iterate()` steps forced
  inline): B&B 0.991 against the structure refactor on the same panel, 0.990 against the
  pre-squash engine branch tip on its 15 same-tree cells.
- **Default.** The engine answers the pair-tree node LPs with their
  separation re-solves, the root probe, and the λ-cleanup and face LPs
  (`bilevel_simplex_solver=beers-lp`, the default).
- **Last accepted campaign** `f90c65149` (2026-11-17, the landing tip:
  `9a374f605` plus the PADM (alt) decoupling and the auxiliary-LP clock
  follow-up, against `9a374f605`, idle box):
  engine off / on B&B 1.202 espresso, 1.252 lungo (total 1.214 / 1.277);
  solved 140 / 155 and 244 / 264 (l152lav-0.5 newly solved in both
  families); 0 stop-the-line; previous ON / this ON 0.999 / 0.999 with
  the solved trees identical on 138 / 140 and 238 / 244 cells. The
  campaigns before it on this branch: `9a374f605` (pool study: 1.000 / 1.000,
  every solved tree identical), `b840ff0ce` (PADM stall rule, incremental
  tally, auxiliary-LP clock: 1.003 / 1.002, trees identical 219 / 220,
  nw04 gap 0.56 -> 0.47 %), `47f689d1a` (tick floor, adapter copy bundle,
  root PADM clamp: 0.999 / 0.997, trees identical 220 / 222),
  `b625180db` (eviction-gated cap, tick scale, absolute infeasibility
  rule, λ-probe work unit: 0.997 / 1.008, OR30x100
  1.16-1.25 and sento1-50 1.107, engine declines 0.44 % -> 0.006 %,
  retained peak back to 512 MiB on the seven never-evicting cells), and
  `34249b18b` (kept-budget growth, holders-only liveness, driver pruning,
  kept cap 1024 MiB: 1.000 / 0.998).
- **Certificate contract** (the absolute infeasibility rule, owner decision
  2026-11-15). Node lanes
  claim Infeasible by the native solver's absolute rule: a ray passing the
  tolP-relaxed Farkas test claims at once; otherwise, after the artificial
  bounds are released and a fresh factor retried, the leaving variable's
  violation and the ray gap must both exceed tolP, in original and in
  scaled units. The λ-cleanup lane keeps the relaxed (certified) test, its
  Infeasible answers being subtree prunes. The ray is exported for every
  claim; its consumer re-checks it (`storeDualInfProof` builds a valid
  row for any multipliers). Cutoff claims are unchanged (L(y), every bound
  relaxed by tolP). [beers_lp.md 4.7](../beers_lp.md#47-the-infeasibility-rule).
- **Bounds.** Kept-state budget of honest bytes, grown from 32 MiB with
  the parent triggers (2026-11-14) up to a cap of 512 MiB, opened to 1024 MiB
  (2026-11-14, confirmed by campaign `34249b18b`) by the first live eviction
  (2026-11-15; campaign `b625180db` returns the seven never-evicting cells to
  512 MiB, about 3.3 GB less across the lungo run); checkpoint cache
  max(64 MiB, min(1 GiB, 256 x the largest entry)); both charged to
  `mip_max_tree_memory` through `retainedBytes()`.
- **Knobs.** 78 environment names (squashed PR #49 review fixes: 68 deleted,
  78 kept with a reason; structure refactor: none dead), listed in
  [beers_lp.md, section 7](../beers_lp.md#7-knobs).
- **Tests.** `ctest -R beers`: 178 tests (the structure refactor's 176, less the two EKK
  off-arm tests, plus the five policy-gate tests of the landing cleanup,
  less the `legacy-search` preset test deleted with the landing knob
  deletions), all passing in
  each of the default, engine-off and node-branching-point modes (then set
  suite-wide by environment; neither switch is an environment variable now)
  plus the root PADM clamp's `beers_padm_root_work_budget` and the
  auxiliary-LP clock's `beers_aux_lp_work`:
  180 tests, 180 / 180 in the default and engine-off modes and
  179 / 180 in the node-branching-point mode at `f90c65149` (the h80x wall-clock
  test, passing alone) under `-j6` on an idle box;
  `beers_padm_work_wall`, `beers_dvs_nopoint_repro` and
  `beers_lp_probe_keeps_idle_fixings_h80x6320d` are wall-clock tests that
  may need a rerun alone under a loaded box).
- **The trees of the squashed PR #49 review fixes, the structure
  refactor and the timing recovery are confirmed at scale** by campaign
  `21e4f061c` (section 6): solved cells keep their node counts except the
  memory-bound ones that the review fixes' object sizes move (ic97 seed 0 448709, the
  OR5x100 / OR30x100 lungo cells within 1 %), and nursesched-sprint02, which
  the landing base now closes at the root.

## 2. Audit plan status

| item | status | commit(s) | where the result lives |
|---|---|---|---|
| 1 reconcile with the integration branch | done | `e7708faf7` (merge of `237ecd43d`: PR #25's tail and #32-#47; 3 intentional deviations) | this section |
| 2 face canonicalization as a branching strategy | done | `e360dcef2` | [branching_policies.md](../branching_policies.md#7-branching-point-strategies) |
| 3 LP-interface boundary | done | `65bd26339` | [simplex_interface.md](../simplex_interface.md#routes-at-the-seam) |
| 4 provenance | done | `e27aef395` | [beers_lp.md, section 2.9](../beers_lp.md#29-sources) |
| 5 PADM accounting | superseded | `632b2bdf4` (pricing floor), replaced on the landing branch by the scan-work measure (2026-11-10, root probe fraction 0.4) | [determinism.md](../determinism.md) |
| 6 native certificate gates | done | `744f0fefa` | section 3 |
| 7 engine versus search policy | done, one part open | `27bb8cd58`, `6ea01765d` (`--preset legacy-search`, removed 2026-11-14) | [solver_options.md](../solver_options.md#engine-choice-vs-search-policy-audit-item-7-2026-10-23); open: section 4 |
| 8 portability and tests | done on Linux x86-64 | `87f5c7b1e`, `409a6b1fb`, `6c5b4aac2`, `78969b7ae` | [beers_lp.md, section 10](../beers_lp.md#10-invariants-and-the-tests-that-pin-them); open: section 4 |
| 9 documentation | done | the docs commits, condensed in the engine docs rewrite (2026-11-13) | this file and the documents it links |

Item 1, the three deviations kept from the reconciliation: rejected-leaf
pairs are evaluated on the LP point the original-space check judged
(`rawsol`, confirmed by A2); the feature's trailing
`.clamp_every_solve(true)` was removed so #34's node PADM clamp stands;
`replayNodeLpTrace` keeps the feature's observer argument. A1 found exactly
3 integration lines missing from the merged tree, all intentional.

The legacy arm's equivalence to `237ecd43d` (identical status, objective,
nodes and LP iterations on 12 instances, A4) held on the audited branch
only: on the landing base the preset (removed 2026-11-14) no longer reverted the PADM scan-work
measure or the 0.4 root probe fraction, so it did not reproduce
`237ecd43d` (review of the squashed PR #49, item C11; its fix list, item S3).

## 3. Native certificate gates (item 6)

Both rules are in the fork's HEkk and act on native LPs. They are
unconditional since the landing cleanup, which removed their two
kill switches with the ctests of their off arms.

**Proof-noise verification.** Node pruning trusts the HEkk Infeasible
verdict (`proofOfPrimalInfeasibility`, HApp's unscaled re-check, the
exported ray, `HighsLpRelaxation::run`, `storeDualInfProof`), so the proof
rule must refuse invalid rays. The rule:

1. Accept a ray that meets the reference criterion as passed
   (infinite-bound mass <= 1e-9 and gap > tolP).
2. Only entries on basic, non-leaving columns with an infinite bound in the
   entry's direction and |v| <= 1e-9 max(1, max|proof|) count as noise;
   finite-bound entries always count.
3. If the criterion fails only through noise, refine the ray once
   (y += B^-T (e_p - B^T y)); accept if the refined ray meets the criterion
   or fails only through basic noise of mass D <= 1e-9 x its gap G.
   Refuse otherwise.

What it certifies: any point within the bounds needs a noise column with
|x_j| >= G / D >= 1e9. The strict variant (the refined ray must pass the
unmodified criterion) refused 924 of 1030 noise-only proofs on enigma
([measured negatives](../measured_negatives.md#native-proof-noise-verification-the-strict-variant-a4-2026-10-23)).
Tests: `beers_unit_ekk_gates` builds a bare HEkk on hand-made LPs; a wrong ray on a feasible LP, an extra
non-noise entry and noise on a finite bound must be refused, noise on a free
basic column, rows scaled 1e6 / 1e-3 and two free basic columns must be
proved.

**Same-state skip.** A refuted exact objective-bound check is
not repeated while the iteration count and the updated dual objective equal
the last miss's. The memory lives in the `HEkkDual` of one solve and is
reset by `initialiseSolve()`, so every edit, restore, `setBasis` or new run
starts without it; a skip only defers a cutoff. Tested on e226 with
`simplex_update_limit=1` over fresh / warm / logical-basis restore / cost
edit / bound edit / row add / row delete, every status against an unbounded
reference.

**The engine's rule matches the proof gate (2026-11-15).** The engine's node-lane
Infeasible claim uses the same standard: a ray gap above tolP, absolute
(not scaled by the ray's norm), from a fresh factor, plus the leaving
variable's violation above tolP, in the engine's original and scaled units.
The census of the absolute infeasibility rule (46457 claims the earlier
relaxed rule declined) found native,
started from the engine's basis as on every decline, disagreeing on 4
(0.009 %), and a cold native solve on 87 (0.19 %); all are infeasible in
exact arithmetic and tolP-loosened feasible.

## 4. Open items

- **Probe policy location** (item 7): the probe checkpoint policy, the
  wall-mode route guard and the per-context hint selection live in
  `HighsLpRelaxation`, on the neutral surface; their separation from the
  engine's checkpoint mechanics is not complete.
- **Unverified configurations**: macOS ARM64 (the FMA-contraction build on
  x86-64 is the only evidence), HiPO builds, Meson,
  Bazel and MSVC builds of the series, and per-commit builds of commits 1
  and 5 (the structure refactor built commits 2-4 alone).
- **Layout**: the structure refactor's 0.9 % B&B is recovered (the timing
  recovery round); not built: aligning
  the hot kernels, the `DualSimplex` member order. The one measured layout
  loss left is in `HighsDomain` (sento1, about +0.8 %), which moves with any
  `.text` change upstream of it.
- **Behaviour changes waiting for a seed panel**: holders-only liveness of
  kept starts (moves 21 of 60 identity cells and ic97 seed 0); moving the
  status hash and edit-log epoch out of `Engine` (changes the tallied
  object sizes).
- **Kept budget**: the cap is 1024 MiB since 2026-11-14 (OR5x100 B&B 0.93 /
  0.97, h80x6320d gap better on 5 / 5 seeds; no-trigger cells unchanged
  thanks to the kept-budget growth rule, trigger cells +100-600 MB max RSS), and
  since 2026-11-15 only after a live eviction: the cells fully served at
  512 MiB (OR30x100-0.50, sento1, pb6) run their 512 MiB trees bitwise
  with 100-230 MB less max RSS, OR5x100-0.25_5 keeps its gain (1.061
  against 512 MiB). Next campaign to confirm; watch pg5_34_50_50 (0.983
  against 1024 MiB at fixed nodes, 300 s gap even) and OR5x100-0.25_5
  (0.987 against 1024 MiB).
- **Tree-memory estimate**: `HighsNodeQueue::estimatedBytes()` is a
  linked-content proxy (72 B per linked domain change plus
  `sizeof(OpenNode)` + 48 per node) that does not represent retained
  queue capacity; a recalibration must first separate predicting that
  budget from accounting for capacity.
- **ic97_potential**: a lottery tree on 81-90 % dual-degenerate node LPs
  (the ic97 parent-start study); the entry perturbation and its removal are 46
  % of its per-solve cost (the 2026-10-22 B&B anatomy).
- **eilB101**: the λ-cleanup is 54 % of its B&B (the 2026-10-22 B&B anatomy)
  and the literature
  perturbation costs it 1.50-1.69x (A3).
- **Face LP work** is not charged to the MIP's deterministic clock (as the
  λ-cleanup LP's is not).
- **`beers-lp-cleanup-replay`** does not model #41's full-widening re-check
  (trace kind `f`).
- **Engine selection** stays an internal hybrid of the `highs` backend
  (A2 decision); the option `bilevel_simplex_solver` selects it.
- **Recovery checks (2026-11-07)**: the active-row exchange repair
  (`9d69becb1`) is in; the H-only cleanup-guard diagnostic stayed
  unaccepted (it reduced native cleanup effort on supportcase6 and s250r10
  without an endpoint improvement).

## 5. Defaults changed after the audit

Seven knobs that were opt-in (or did not exist) on the audited tip are
default-on since the merges `13c8f5207` (the cleanup-lane time-limit study),
`02ab813ba` (the large-LP probe-route study), `0b0f8109e` (the λ-cleanup
residuals round), `8a561f740` (the first face-LP lane round), the panel 2 flip
of the row-pool trigger in the λ-cleanup residuals round (`e04411b34`),
`9bad86440` (the OR row-propagation census of the λ-probe) and the
perturbation-gate study's merge
(perturbation row gate); the audit's engine and policy contrasts of
section 10 were measured without them. All seven decisions rest on
five-seed panels at 300 s (`-j 1`, timing grade), reported in the
cleanup-lane time-limit study (section 5), the large-LP probe-route study (section 6), the λ-cleanup residuals round (panel sections), the first face-LP lane round, the OR row-propagation census of the λ-probe and the perturbation-gate study; no stop-the-line entry in any
(350 + 275 + 79 + 150 + 30 + 190 runs). The propagation speedups of the B&B-outside-the-node-LP anatomy (`4183e98d8`) carry no
knob decision: their deductions are bitwise the old ones.

| knob, new default | class | where it acts | seed-panel evidence |
|---|---|---|---|
| cleanup back-off on (`ccc65885a`) | b (also native cleanup LPs; a former knob, a constant since 2026-11-14) | a cleanup worker whose warm solve hit its iteration or time limit skips the cold retry and its next `2^k - 1` calls | co-100 / nursesched-medium / s250r10 / supportcase6: nodes reached 16.7x / 29.6x / 8.1x / 3.8x on every seed, cleanup seconds 210 -> 137 / 277 -> 76 / 158 -> 127 / 118 -> 42, co-100 gap better 5/5 seeds, the other three gaps equal; W2 (eilB101, air04/05, l152lav, mod010) and the controls bitwise identical at seed 0; air04_0_100 nodes 0.975x with the gap alternating between the default's own two seed values |
| probe size gate at 500000 nonzeros and 10000 rows (`80ce27442`; constants `kProbeNativeNonzeros` / `kProbeNativeRows` since 2026-11-19, knobs removed) | c-mechanics (engine route only) | a root probe pass on an LP of at least that size runs natively with the pre-feature mechanics | gate = the engine-off pass (evals, LP solves, iterations, decided sides) at 25/25 instance-seeds on square47, co-100, s250r10, supportcase6, nursesched-medium-hint03; probe time vs the engine 0.85 / 0.82 / 0.69 / 0.92 / 1.10 (the last at most 2.5 s); final gaps unchanged; the 9 controls below the gate never trigger it (decided sides 45/45, solved trees identical) |
| `BEERS_LAMBDA_CLEANUP_PV_INCR=1` (after the λ-cleanup residuals round's merge) | a (bitwise; no preset entry) | the cleanup lane's pair-value pass re-evaluates only the pairs whose clamped inputs changed since the worker's last call | sp98ic / sp97ar (10.9k / 14k pairs, dense row pairs): nodes reached 1.074x / 1.084x, more on 5/5 seeds each, cleanup 49.4 -> 35.2 / 48.9 -> 34.8 s; `_PV_CHECK=1` (full recompute, abort on any bit difference) silent; 0 stop-the-line in 275 runs; the round's other knobs (the cleanup give-up rule and the lane's epoch-extension gate) were not adopted and are removed (solver_options' Removed options; `measured_negatives.md`, pin-node-lp report on the λ-cleanup residuals); the row-pool refactor trigger became the default 16 (row below) |
| face start rule on (after the first face-LP lane round's merge; a constant since the landing cleanup, knob removed) | c-mechanics (face lane start basis; no preset entry) | a face solve after a backtrack or queue pop starts from the node LP's optimal basis with primal simplex instead of the previous face optimum with dual simplex (dives unchanged; sticky off after one 1000-iteration failure) | 79 face-fired seed runs on 17 OR cells: B&B 0.985 / 0.990, nodes 1.000, all primal bounds equal, 70/79 trees identical, 20 wins / 4 losses beyond 2 %, OR30x100-0.50_10 0.93; controls never fire the face rule (identical); neos-933966 neutral |
| row-pool refactor trigger 16 (after the λ-cleanup residuals round's panel 2; constant in `Tolerances.h`, knob removed) | c-mechanics (engine refactor trigger, every Beers LP lane; no preset entry) | the row-index pool forces a refactor at 16x (F + m) instead of 4x | the round's panel (8 inst): neos-686190 total 0.905 on 5/5 seeds, l152lav gap better 5/5; espresso campaign `a37cab53d` RP16/ON 0.987 total, time-limited gap 5 better / 1 worse; panel 2 (`r34/panel2`, 15 inst x 5 seeds, 150 runs, 0 stop-the-line, 7 primal differences all inside the 1e-4 gap): total 0.983, ic97 0.80 (4/0), enigma-0.5 0.87 (3/1), 2AP05-25 0.90 (4/0), 2AP05-18 0.93 (4/1); eilB101 1.12 (2/3, trees 550-1760 nodes), lseu 1.07 (1/3), general30 1.05 (0/2) are seed-mixed, no instance loses on 4 or more seeds |
| one-infinity pre-test on (new in the OR row-propagation census of the λ-probe, `8fd60c080`; a constant since the landing cleanup, knob removed) | a (bitwise; no preset entry) | `HighsDomain` row propagation: on a row side with exactly one infinite contribution the single candidate bound is pre-tested in double (1e-12 relative margin) before the double-double evaluation; skips only candidates the acceptance check rejects | the census's anatomy: on OR the λ-probe scans the stationarity equalities (OR30x100-0.50_10: 80.7M scans, the one-infinity side evaluated 72M times for 68k deductions); shadow 0 mismatches on 6 instances (skips 89-100 % of tested candidates); 30 seed pairs identical in status, bound, nodes, LP iterations and probe fingerprint; B&B 0.989, probe time OR 0.91-0.96; seven other bitwise rewrites of the scan and update loops neutral or slower (`measured_negatives.md`) |
| `BEERS_LP_PERTURB_MAX_ROWS=5000` (the perturbation-gate study; default of the field `Config::perturbMaxRows`, still read from the environment because a ctest sets it, was 10000) | c-mechanics (engine entry perturbation gate; no preset entry) | no entry perturbation on node LPs with 5000 or more rows (the large KKT LPs: sp97ar, sp98ic, h80x6320d, neos-686190, cmflsp50, neos-1337307 among the campaign sets; LPs below the gate and above the old one are bitwise unchanged) | node solves 33-45 % faster on sp97ar / sp98ic / h80x6320d; three five-seed panels with the arms run concurrently (15 campaign-moved instances: B&B 0.969, time-limited nodes 1.112, sp97ar 1.30, sp98ic 1.24; 6 large-LP + 3 controls: 0.945, 7 / 1; 14 other changeable instances: 0.952, 11 / 1, neos-686190 0.626 on 5 / 5 seeds, ns1688347 0.458); losses cmflsp50 (cleanup lane 1.8x iterations, nodes 0.673, gap 0.314 -> 0.308 %) and neos-1337307 (gap 0.863 -> 0.886 % on one usable seed); 0 disagreements. The two campaigns' "mixed" `PERT5K` verdict was arm-order drift (identical runs moved 2 %, correlation -0.51 between families); the large-KKT per-solve cost round's shadow duals / response reuse were removed (nothing on top of the gate: B&B 1.006) |


The rounds that removed opt-in paths without a default change (the three
pruning passes of 2026-10-25, the PR #49 review fixes and the 2026-11-12
knob deletions) are recorded with their numbers in
[measured_negatives.md](../measured_negatives.md) and solver_options'
[Removed options](../solver_options.md#removed-options).

## 6. Campaign record

Every campaign ran espresso (155 instances) and lungo (264) at 300 s,
`-j 1`, arms differing only by environment; "old ON / new ON" is the
previous campaign's ON arm against this one. Newest first:

| campaign | date | what changed | OFF / ON B&B (esp / lungo) | old ON / new ON B&B | verdict |
|---|---|---|---|---|---|
| `f90c65149` | 2026-11-17 | PADM alternate start decoupled, every stalled run stops, max-penalty jump deleted; auxiliary clock books model load and PADM block presolve / postsolve, DVS tick weight 0.23 | 1.202 / 1.252 | 0.999 / 0.999 | accepted; l152lav-0.5 newly solved in both families, landing tip |
| `9a374f605` | 2026-11-16 | root polish cap x 1.086 under the honest auxiliary clock | 1.207 / 1.253 | 1.000 / 1.000 | accepted; every solved tree identical, landing tip |
| `b840ff0ce` | 2026-11-16 | root PADM stall rule, incremental kept tally (bitwise), auxiliary-LP clock counts presolve / postsolve / scans | 1.205 / 1.253 | 1.003 / 1.002 | accepted; watch the air incumbents at the limit (the pool study on the honest clock) |
| `47f689d1a` | 2026-11-16 | engine tick floor deleted (cap a constant), adapter copy bundle (bitwise), root PADM block solves tick-clamped | 1.202 / 1.253 | 0.999 / 0.997 | accepted; search-neutral (trees identical on 220 of 222 solved cells) |
| `b625180db` | 2026-11-15 | eviction-gated kept cap, engine tick scale 0.59, absolute infeasibility rule on the node lanes, λ-probe work unit in scanned row entries (survivor threshold 700, 256-candidate rotating cap) | 1.204 / 1.255 | 0.997 / 1.008 | accepted; watch ic97 (λ-probe work unit) and the enigma-0.9 bound at 300 s (absolute infeasibility rule) |
| `34249b18b` | 2026-11-15 | engine follow-ups on the landing form: kept budget growth, holders-only liveness, driver pruning, kept cap 1024 MiB | 1.203 / 1.248 | 1.000 / 0.998 | accepted |
| `21e4f061c` | 2026-11-14 | landing form: landing cleanup to landing form (review-fix deletions, structure refactor, timing recovery's link flag, landing base `b7aa7b883`) | 1.204 / 1.249 | 1.032 / 1.020 | accepted |
| `f4b8597a8` | 2026-11-12 | epoch sleep, knob deletions (bitwise) | 1.224 / 1.260 | 0.996 / 0.998 | accepted |
| `1f54cae28` | 2026-11-11 | lean kept starts | 1.227 / 1.260 | 1.001 / 1.002 | accepted |
| `5efb511aa` | 2026-11-11 | PR #49 review fixes (honest-byte bounds) | 1.228 / 1.258 | 1.000 / 0.998 | accepted |
| `b4f11afab` | 2026-11-10 | relaxed Farkas test | 1.232 / 1.263 | 1.004 / 1.004 | accepted |
| `19e130bd7` | 2026-11-10 | parent start | 1.231 / 1.261 | 1.002 / 1.014 | accepted |
| `811832d2a` | 2026-11-01 | nearer start, artificial-box phase 1 | 1.226 / 1.243 | 0.993 / 1.013 | accepted |
| `4a2e77516` | 2026-10-31 | cutoff proofs (+ checkpoint lists, epoch pool, sortSetData, lane primal kernels, bitwise) | 1.233 / 1.228 | 1.007 / 1.011 | accepted |
| `945089d74` | 2026-10-31 | epoch extension | 1.228 / 1.217 | 1.003 / 1.008 | accepted |
| `b8f29fa7c` | 2026-10-31 | row-wise fixed export, lane cap floor | 1.232 / 1.215 | 1.004 / 0.997 | accepted |
| `54298fd40` | 2026-10-30 | mode rule, queue keys | 1.231 / 1.219 | 0.993 / 1.008 | neutral at the geomean |
| `04694e586` | 2026-10-25 | second and third pruning passes, engine iteration leftovers, second face-LP lane round | 1.238 / 1.216 | 1.005 / 0.999 | neutral |
| `fc78ff64e` | 2026-10-25 | pruned tip, perturbation row gate 5000 | 1.228 / 1.210 | 1.017 / 1.033 | row gate acts where predicted |
| `b7cc39aef` | 2026-10-25 | the 2026-10-25 overhead rounds (small-LP per-node overhead to probe apply / undo); arms `PERT5K`, `SR` | 1.226 / 1.185 | 1.010 / 1.000 | arms mixed (arm-order drift, perturbation-gate study) |
| `a6138a399` | 2026-10-25 | the 2026-10-25 overhead rounds (small-LP per-node overhead to engine per-solve fixed costs), `INF_SKIP`; arms `PERT5K`, `FIXSTALE` | 1.195 / 1.183 | 1.012 / 0.997 | `FIXSTALE` opt-in |
| `e04411b34` | 2026-10-25 | `FACE_START`, row-pool trigger 16 as defaults | 1.184 / 1.185 | 1.000 / 1.010 | confirmed |
| `a37cab53d` | 2026-10-24 | `PV_INCR` of the λ-cleanup residuals round, propagation of the B&B-outside-the-node-LP anatomy | 1.122 / 1.174 | 0.998 / 1.007 | neutral; `RP16` default |
| `177665647` | 2026-10-24 | cleanup back-off, probe size gate | 1.197 / 1.177 | 1.002 / 1.002 | confirmed |
| `64a9de5ec` | 2026-10-24 | post-audit candidate arms | total 1.202 / 1.209 | - | all four arms off |
| `e27aef395` / `977280876` | 2026-10-23 | the audit campaign (four arms) | B / A 0.839 / 0.850 | - | audited branch |

The blocks below are the campaign records as written at the time. Section
numbers inside them refer to this report's earlier layout: section 10 was
the audit campaign, section 11 the post-audit candidates, section 12 the
defaults table and this record; "the R*n* paragraph in beers_lp.md"
refers to round sections since condensed into that document's design text.

**Baseline against `origin/bilevel` 237ecd43d (2026-11-16/17; three
builds through the campaign: the bilevel tip, the landing base
`feat/bilevel-landing` 29e33b0bf (PR #54) and the engine tip `9a374f605`;
`RESULTS-landing-29e33b0bf.md` in both campaign dirs).** The landing
campaigns compared each tip with its predecessor; this is the direct
measurement against `bilevel` with the landing base built on its own.
Shifted geomeans, slower / faster (above 1 = the second build is faster):

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| bilevel / landing base | 1.051 | 1.066 | 1.108 | 1.143 |
| bilevel / landing base, solved by all | 1.062 | 1.107 | 1.121 | 1.179 |
| landing base / engine | 1.231 | 1.212 | 1.294 | 1.269 |
| landing base / engine, solved by all | 1.282 | 1.357 | 1.342 | 1.361 |
| bilevel / engine | 1.294 | 1.293 | 1.434 | 1.450 |
| bilevel / engine, solved by all | 1.362 | 1.501 | 1.504 | 1.603 |
| landing base / engine-off arm of the engine tip | 1.006 | 1.005 | 1.013 | 1.013 |
| same binary twice (bilevel, landing base) | 1.001, 0.999 | 1.000, 1.000 | 1.000, 1.001 | 1.000, 1.001 |

The engine-off arm is within 1.3 % of the landing
base build, so the heuristic and clock changes this branch runs in both
arms (root PADM clamp, PADM stall rule, auxiliary-LP clock, pool study) are
wall-neutral and the split is clean
(1.051 x 1.231 = 1.294, 1.108 x 1.294 = 1.434). Solved: bilevel
138 / 239, landing base 138 / 241 (OR10x500-0.50_10 and OR30x100-0.50_7),
engine 139 / 243 (neos-686190, OR5x100-0.25_5, OR5x100-0.25_7; 0
stop-the-line). The landing base's gain sits where its search-policy
changes act, bilevel / landing B&B interKP 1.5, OR 1.3-1.6, air 1.1-1.3,
xuLarge 1.1, bmilplib 1.1; the engine's on the pair-tree families,
landing / engine B&B interKP 1.9-2.0, enigma 1.4-2.1, general 1.6-1.8,
ns 1.6, sento 1.6, OR 1.1-1.6, air 1.1-1.4, neos 1.1-1.3, xuLarge 1.1,
bmilplib 1.1, the three tiny ex cells 0.83. Cells neither touches
(rndgraph, tree, sp, fast, n, bab) sit at 1.0. Time-limited cells: the
landing base runs 1.3-1.6x the nodes per second of bilevel, the engine
2.4-2.7x on top (3.5x bilevel).

**Campaign `f90c65149` (2026-11-17; `9a374f605` plus the auxiliary-LP clock
follow-up, the auxiliary
clock booking model load (15 ticks per entry plus 980 per call) and PADM's
own measure booking block presolve / postsolve (26 / 0.73 ticks per unit),
the DVS tick weight 0.26 -> 0.23; and the PADM (alt) decoupling, PADM's
alternate run started
from the main run's state after its first iteration, every stalled run
stopped, the max-penalty jump deleted; `RESULTS-f90c65149.md` in both
campaign dirs; archive for comparison `results-300-9a374f605`; idle
box).** ACCEPTED, the landing tip. 0 stop-the-line; one status change in
each family, both gains: l152lav-0.5 solves in 245 s (espresso) and 238 s
(lungo) where the previous tip stopped at the limit with a 0.08 % gap
(91806 nodes against 111927 / 115423). Solved 140 / 155 and 244 / 264.
Solved trees identical to the previous campaign's: engine on 138 / 140
espresso and 238 / 244 lungo, engine off 136 / 138 and 234 / 241 (the
heuristic changes act in both arms). Movers: 2AP05-16, whose root DVS now
returns the optimum (13534 -> 15253 nodes, B&B 0.79 -> 0.88 s, inside its
0.55-1.13 s seed spread); OR30x100-0.50_7 (549958 -> 601862 nodes, 120.9
-> 124.6 s, the decoupled alternate start; the engine-off arm 257.8 -> 253.5 s);
OR30x100-0.50_10, OR30x100-0.50_6, OR10x500-0.50_9, pb6-50, sento1-0 and
two interKP cells within 1 %.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.214 | 1.202 | 1.277 | 1.252 |
| previous ON / this ON | 0.996 | 0.999 | 0.999 | 0.999 |
| previous OFF / this OFF | 1.004 | 1.003 | 0.999 | 1.000 |

Where the PADM (alt) decoupling acts: nw04's root heuristics leave the tree
3-4 % more nodes
and the gap at the limit moves 0.47 -> 0.45 % (espresso) and 0.45 ->
0.43 % (lungo); OR30x250-0.25_9 at the limit 28.92 -> 28.88 %; air05-0.5
at the limit 7.12 -> 7.39 % (the alternate start's predicted lottery, worse
on 3 of 5 seeds in the decoupling's panel); neos-1337307_0_100 identical (0.85 %).
Time-limited gaps, previous better / worse / equal 1 / 2 / 12 and
3 / 3 / 14. Engine declines 491 of 7.67 M attempts (0.006 %) and 187 of
9.99 M (0.002 %), the previous 499 and 187. Watch: neos-1337307_50_50
spends 0.5 s more before B&B in both arms (5.15 -> 5.66 s, 4.85 -> 5.39
s; B&B identical), the one root-time move of the follow-up's booking.

**Campaign `9a374f605` (2026-11-16; `b840ff0ce` plus the pool study on the
honest clock, the root
polish cap rescaled by 1.086, the polish's own median ratio of honest to
old booked work; `RESULTS-9a374f605.md` in both campaign dirs; archive
for comparison `results-300-b840ff0ce`; idle box).** ACCEPTED, the
landing tip. 0 stop-the-line, no status change, the previous within-gap
differences only. Every solved tree is identical to the previous
campaign's in both arms (engine on 68 / 68 espresso and 152 / 152 lungo,
engine off 73 / 73 and 155 / 155); on them previous / this is 0.998 /
1.000 (engine on) and 0.997 / 1.001 (engine off), the same-binary floor.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.224 | 1.207 | 1.277 | 1.253 |
| previous ON / this ON | 1.001 | 1.000 | 0.999 | 1.000 |
| previous OFF / this OFF | 0.998 | 0.997 | 1.000 | 1.001 |

Where the pool study acts: irp_0_100's root polish point returns (12271.6, the
incumbent unchanged, as its 326-cell census predicted), air04_0_100's
root polish stays cut on seed 0 (it needs 5.447 effort-s against the cap's
5.43; seeds 1-4 recover it in the pool study's panel), time-limited gaps otherwise
noise (mod010 0.08 -> 0.09 %, h80x 0.53 -> 0.52 %). The air watch of the
previous campaign is closed: air05 and air03 were the penalty-stall study's
node-PADM stall stop (identical with and without the auxiliary-LP clock on 10
/ 10 runs), air04 was the
polish cap.

**Campaign `b840ff0ce` (2026-11-16; `47f689d1a` plus the penalty-stall study's
rule (root PADM runs without a point stop after three ignored penalty
updates), the
incremental kept-state tally (sealed states from running sums, bitwise),
the auxiliary-LP clock booking presolve, postsolve and pricing scans;
`RESULTS-b840ff0ce.md` in both campaign dirs; archive for comparison
`results-300-47f689d1a`; idle box).** ACCEPTED, one watch. 0
stop-the-line, no status change (solved 139 / 243, engine off 138 /
241), the previous within-gap differences only. Trees: the engine arm's
solved cells are identical to the previous campaign on 67 of 68 espresso
and 152 of 152 lungo cells (moved: neos-686190 20726 -> 21448, through
node PADM), the engine-off arm's on 73 / 73 and 154 / 155 (pb6-50 71242
-> 71169: the heuristics of the penalty-stall rule and the auxiliary-LP clock
run in both arms); on identical
trees previous / this is 1.006 espresso and 1.004 lungo (engine on), 1.002
/ 1.004 (engine off): the incremental tally shows as the gain of the memory-bound
cells (cap6000, pg5, OR5x100, lseu 0.99-1.02), the rest is the layout
floor.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.219 | 1.205 | 1.279 | 1.253 |
| previous ON / this ON | 1.004 | 1.003 | 1.004 | 1.002 |
| previous ON / this ON, solved by all | 1.005 | 1.006 | 1.005 | 1.003 |
| previous OFF / this OFF | 1.003 | 1.001 | 1.004 | 1.002 |

Where the rounds act: neos-1337307 32340 -> 35851 nodes at the limit
(the penalty-stall rule; seed 0 never stalled, the gain is node PADM's), nw04 gap 0.56 ->
0.47 % espresso and 0.55 -> 0.45 % lungo (penalty-stall rule: more node PADM runs fit
the pool), tally verification mismatches 0 on all 276 engine runs and the
retained peaks identical (incremental tally), engine declines unchanged (500 / 187).
Time-limited cells: node rate previous / this 0.997 espresso / 1.012
lungo (medians 0.979 / 1.000); gaps 2 / 2 / 12 and 5 / 3 / 13. **Watch
(auxiliary-LP clock):** three lungo air cells end with a worse incumbent at the limit
because auxiliary budgets now bind at the honest cost: air04_0_100 root
Polish loses its point (56628 -> none; the node PADM point 56709.8 is
the final primal, gap 1.93 -> 2.07 %), air05-0.5 node PADM runs 2 -> 1
(primal 27965 -> 28009, gap 7.00 -> 7.12 %), air03-0.1 node PADM run 13
385324 -> 385334 and the final primal 383375 -> 384670 (gap 5.78 ->
6.09 %); OR30x250-0.25_9 primal 48358 -> 48367 (tree lottery, 4.5 %
more nodes). The pool study on the honest clock sizes the pools under the
honest clock on these cells
(seeds 0-4) before the question is closed.

**Campaign `47f689d1a` (2026-11-16; `b625180db` plus the tick-clock follow-up (tick floor
deleted and the cap kept as constants), the adapter copy bundle (export
pool keeps only live-row buffers, Farkas ray copied without a dense
scratch, tally and epoch sleep in one walk), root PADM block solves
tick-clamped at the remaining budget; `RESULTS-47f689d1a.md` in both
campaign dirs; archive for comparison `results-300-b625180db`).**
ACCEPTED. 0 stop-the-line, no status change (solved 139 / 243, engine
off 138 / 241), the within-gap primal differences of the previous
campaign (air04, air05, eilB101, xuLarge1000-10, between the ON and OFF
arms) and no new one. The batch is search-neutral at scale: the engine
arm's trees are identical to the previous campaign's on 68 of 69 solved
espresso cells and 152 of 153 lungo cells (moved: neos-686190 20688 ->
20726 nodes, eilB101 1234 -> 1271, both through tick-reading gates the
floor's removal touched), the engine-off arm's on 73 / 73 and 155 / 155;
on the identical trees the time ratio previous / this is 1.000 espresso
and 0.995 lungo (engine on) against 1.001 / 0.998 (engine off), the
layout floor.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.218 | 1.202 | 1.278 | 1.253 |
| previous ON / this ON | 0.998 | 0.999 | 0.996 | 0.997 |
| previous ON / this ON, solved by all | 0.997 | 0.999 | 0.996 | 0.996 |
| previous OFF / this OFF | 0.998 | 1.001 | 0.998 | 0.998 |

Where the rounds act: h80x6320d gap 0.53 -> 0.52 % with 106373 -> 107162
nodes (tick-clock follow-up: the floor had doubled its tick charge; the λ-probe gates
there read the honest clock now), nursesched-medium 4374 -> 4333 nodes
at the limit, same gap (the only other clamp cell that moves; co-100 and
supportcase6 unchanged); neos-1337307 seed 0 unchanged (PADM 1.08 s in
both arms: the root PADM clamp binds only on seeds 1-2, where it cuts a 298 s
root PADM to 23 s, measured in its round); cap6000 2276141 -> 2294972
nodes at the limit, pg5 1125347 -> 1118766, nw04 gap 0.54 -> 0.55 %,
l152lav-0.5 0.04 -> 0.05 % (node-rate noise of time-limited cells:
previous / this 0.972 espresso / 1.001 lungo geomean, medians 1.001 /
1.004; gaps 2 / 0 / 14 and 3 / 2 / 16). The adapter copy bundle shows as the
identical-tree ratio on its cells (cap6000, OR5x100, lseu, sp9x, nw04,
ic97: 0.99-1.01 each), consistent with its aligned-build panel (0.9895)
sitting under the layout floor. Engine declines unchanged (493 of
7573689 espresso, 187 of 9912220 lungo). Memory unchanged: retained
peaks identical on every checked cell (OR30x100 549, sento1-50 555,
pb6-50 532, pg5 1278, neos-1337307 1974, h80x 1324 -> 1337 MB).

A first run of this campaign (archived as `results-300-47f689d1a`'s
predecessor `results-300-d4dfe1b55-loaded`, tip `d4dfe1b55` = this batch
without the root PADM clamp) ran while the clamp's panels occupied the sibling CPUs of the
campaign's L3 groups: both arms were 1.5-2.5 % slower on identical
trees (engine off 0.979 / 0.983), so it was discarded as a timing
reference and rerun on an idle box. Rule recorded: no agent panels
anywhere on CPUs 0-23 during a campaign.

**Campaign `b625180db` (2026-11-15; `34249b18b` plus the accepted rounds
of the second follow-up batch: kept cap 1024 MiB opened only by the
first live eviction, engine tick charge x `kBeersLpTickScale` 0.59 (the tick
rescale), node lanes claim Infeasible by the native absolute rule, λ-probe work
unit = scanned row entries with 7 per complementarity pair examined,
`kWorkPerTick` 0.4, survivor threshold 700, 256-candidate rotating cap on
gated evaluations; `RESULTS-b625180db.md` in both campaign dirs; archive
for comparison `results-300-34249b18b`).** ACCEPTED, with two watches.
0 stop-the-line, no status change (solved 139 / 243 as before, engine off
138 / 241), within-gap primal differences only (air04-0.1 ON 55646.72 vs
55645.27 in the other three arms, 2.6e-5; lungo OR10x500-0.50_9 6.3e-6,
OR5x500-0.50_3 2.8e-5, air05 9.6e-6, eilB101 7.3e-5, xuLarge1000-10 6.5e-5;
all Optimal within the 1e-4 gap). The batch is neutral at the geomean and
puts its gains where the rounds measured them; the two losses are tree
moves on the memory-bound ic97 cells and the enigma-0.9 bound, both
attributed by a five-arm seed panel (below).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.219 | 1.204 | 1.280 | 1.255 |
| previous ON / this ON | 0.996 | 0.997 | 1.004 | 1.008 |
| previous ON / this ON, solved by all | 0.995 | 0.995 | 1.005 | 1.010 |
| previous OFF / this OFF | 0.995 | 0.995 | 1.002 | 1.002 |

Families (previous ON / this ON, B&B): espresso OR 0.995, interKP 1.015,
xuLarge 1.001, general 0.998, bmilplib 1.000, enigma 0.994, neos 1.001,
rndgraph 0.990, air 1.345, lseu 0.690, ic 0.794; lungo OR 1.026, interKP
1.035, xuLarge 1.006, bmilplib 1.001, sento 1.137, pb 1.024, eilB 1.052,
air 1.048, neos 0.999, general 1.004, enigma 0.994, lseu 0.833, ic 0.895.
Cells: OR30x100-0.50_5 / _6 / _7 / _9 63.8 -> 55.0, 91.2 -> 73.0, 146.0 ->
121.4, 103.7 -> 89.7 s (1.160 / 1.250 / 1.203 / 1.156; the λ-probe work unit's survivor
threshold, 5 of 5 seeds in its panel), sento1-50 65.1 -> 58.8 (1.107),
sento1-0 1.183, pb6-0 1.079, eilB101 1.052, OR5x100-0.25_5 172.4 -> 169.5
(1.017), _7 0.977, OR10x500-0.50_2 1.012, interKP-500-100-4-1 2.10 -> 0.98
s (2.143; 3751 -> 1245 nodes, the root-probe lottery the tick rescale saw the other
way), air04-0.1 4.25 -> 3.16 (263 -> 170 nodes), enigma-0.5 0.985 / 0.994
(29710 -> 35793 nodes, each cheaper), h80x6320d gap 0.56 -> 0.53 % with
13 % more nodes (the work unit's cap, 5 of 5 seeds in its panel), pg5_34 gap 2.95 ->
2.96 % with 1153169 -> 1125347 nodes (the eviction gate's watch: unchanged within
noise), nw04 gap 0.54 / 0.54. Losses: ic97_potential_0_100 118.1 / 120.7
-> 147.7 / 152.1 s (0.800 / 0.794; 451731 -> 566280 nodes at the same node
rate), lseu-0.9 2.63 / 2.72 -> 3.87 / 3.94 (0.68 / 0.69; 22124 -> 36991
nodes). Time-limited cells: node rate previous ON / this ON 0.988 espresso
/ 1.017 lungo (medians 0.996 / 1.000); gaps previous better / worse /
equal 4 / 2 / 10 and 5 / 3 / 13 (worse for this ON: enigma-0.9 dual bound 6
-> 5, air03 incumbent 379306 -> 383375 at the same bound, l152lav-0.9 8.64
-> 8.91 %, mod010 0.08 -> 0.09 %, OR30x250 28.88 -> 28.91 %; better: h80x,
cmflsp 0.32 -> 0.30 %, l152lav-0.5 0.06 -> 0.04 %, cap6000). Engine
declines (ON arm): espresso 481 of 7491797 attempts (0.006 %; 30926 =
0.44 % before), lungo 187 of 9912517 (0.002 %; 3749 before): enigma-0.9
27382 -> 462, enigma-0.5 3460 -> 2, lseu-0.9 41 -> 0, ic97_0_100 24 -> 1
(absolute infeasibility rule).

Seed panel after the campaign (`cmp-b625180db/table-p1.md`; five arms
run at the same time inside one L3 group per seed, seeds 0-4, 300 s: the
`34249b18b` build, eviction gate + tick scale, the same + absolute rule,
the same + work unit, this tip):
lseu-0.9 this / previous 1.005 (3 better / 2 worse): the tree lottery, no
loss. ic97_potential_0_100 1.090 (1 better / 3 worse: 1.23, 1.10, 1.25 and
0.91; seed 1 time-limited in every arm with the gap 1.48 -> 1.45 %);
ic97_potential_50_50 1.174 (0 / 3: seed 3 38.7 -> 59.2 s, seed 4 222 s ->
time limit at gap 0.88 %, seed 2 1.08). The work-unit arm reproduces
both (1.094 and 1.118, the same seeds), the absolute-rule arm is 0.993 / 0.988, the
tick-scale arm 0.900 / 1.587 (its own seed-3 time limit on 50_50). ic97 is the
memory-bound tree with the widest known seed spread (38 s to 300 s inside
one arm), so by the ship rule (worse on 4 of 5) this is not a seed-robust
loss; it is one-directional on 3 of 5 seeds on both cells and belongs to
the λ-probe work unit's constants. The ic97 probe-constant study (same day)
traced it: with the probe off the
two arms build identical trees; the survivor skip, the explore clause and
the 256 cap never act on ic97; only the deep gate's cheap clause moves, on
the engine route, because ic97's deep work weighs 4.5x its old unit while
`kWorkPerTick` grew 4x (declined deep probes double on an identical
tree). No constant moves ic97 the same way on 4 of 5 seeds (`kWorkPerTick`
0.3 / 0.5, `kDeepExploreLps` 1.0, survivor 980, cap off: single seeds move
0.3-4.6x in both directions, identical trees differ by up to 8 % in time)
and the probe itself costs 2-4 % of B&B there for 0.004-0.06 refutations
per evaluation. The watch is closed as seed spread
(`measured_negatives.md`, the ic97 probe-constant study).
enigma-0.9 at 300 s: dual bound 6 -> 5 on seed 0 (14.29 -> 28.57 %, the
campaign's pair), 5.96 -> 5 on seed 2, equal on seeds 1, 3, 4 (3, 5, 5);
the absolute-rule arm alone reproduces it (its claims replace 25457 declines per
run and the tree runs 9-11 % more nodes in 300 s; the rule's panel at equal
nodes was 1.031). At a 750000-node cap (tick-scale arm vs absolute-rule arm, seeds 0-4,
`cmp-b625180db/table-enig.md`) the dual bound is equal on 4 of 5 seeds
(3, 2, 3, 3, 3; seed 0 3.45 vs 3) and B&B per node 0.980: the rule does
not weaken the bound per node; the 300 s difference is where the bound's
integer steps fall in a moved tree. Watch, no action.

Memory (honest retained peak, previous ON -> this ON, MB): the seven
cells that never evicted at 512 MiB return there (OR30x100 _5 / _6 / _7 /
_9 1016 / 1040 / 1062 / 1057 -> 549 / 548 / 578 / 569, sento1-50 1062 ->
555, pb6-50 799 -> 532; about 3.3 GB less across the lungo run, the B&B
gains above untouched), interKP-500-100-4-1 67 -> 48; the evicting cells
keep the 1024 MiB cap (neos-1337307 1974, OR30x250 1906 -> 1880, nexp
1546, h80x 1357 -> 1324, ic97_50_50 1227 -> 1293, pg5 1277 -> 1278,
cap6000 1135 -> 1147, OR5x100 _5 / _7 1102 / 1070 -> 1097 / 1039, ic97_0_100
1063 -> 1066); enigma-0.9 527 -> 1073 (its larger tree now crosses the
trigger count for the next budget step and evicts live states, 15667
evictions where it had 18827 at 512 MiB). No-trigger cells unchanged (nw04
616, sp97ar 267, sp98ic 167). The largest process is still 1974 MB.

**Campaign `34249b18b` (2026-11-15; the landing form `21e4f061c` on
`29e33b0bf` plus the accepted engine follow-ups: kept-state budget
growing with the parent triggers, holders-only liveness and the
status hash moved to the adapter, `pruneInfeasibleNodes` from one
node's stack with the scan resumed at the global bound (the driver cost study), kept cap
512 -> 1024 MiB; `RESULTS-34249b18b.md` in both campaign dirs; archive for
comparison `results-300-21e4f061c`).** ACCEPTED. 0 stop-the-line, no
status change (solved 139 / 243 as before, engine off 138 / 241),
within-gap primal differences only (OR5x100-0.25_7 ON 20581.52 vs previous
ON 20580.54, 4.8e-5, the reverse of the previous campaign's pair; the rest
between ON and OFF arms as before). The follow-ups are search-neutral at
the geomean; the gains and the memory move sit where the rounds put them.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.217 | 1.203 | 1.278 | 1.248 |
| previous ON / this ON | 0.998 | 1.000 | 0.998 | 0.998 |
| previous ON / this ON, solved by all | 0.998 | 1.000 | 0.997 | 0.997 |
| previous OFF / this OFF | 1.001 | 1.001 | 1.001 | 0.999 |

Families (previous ON / this ON, B&B): espresso OR 1.001, interKP 1.004,
xuLarge 0.986, general 1.002, bmilplib 1.000, enigma 0.996, lseu 0.989,
ic 0.974; lungo OR 0.995, interKP 1.003, xuLarge 0.992, bmilplib 0.996,
sento 1.007, pb 1.009, neos 1.000, air 0.999, ic 0.975. Cells: OR5x100-
0.25_5 190.2 -> 172.6 s (1.102; the 1024 MiB cap ends its 40603 live
evictions, the kept cap 1024 MiB study's 5-of-5 seed result at scale),
OR5x100-0.25_7 129.0 ->
125.3 s (1.029, evictions 4847 -> 0), OR30x100 cells 0.97-1.00 (they
evicted nothing at 512 MiB and gain nothing), ic97_potential_0_100 112.4 ->
118.4 s (0.950; 448709 -> 451731 nodes, the memory-bound tree moved again
as in the squashed PR #49 review fixes and within the holders-only liveness
round's seed spread of 5-6 %), pg5_34_50_50 791603 -> 1153169 nodes at the
limit with the gap 3.01 -> 2.95 % (the driver pruning's 1.26x per
node), h80x6320d gap 0.58 -> 0.56 %, nw04 gap 0.47 -> 0.56 % with 3 % more
nodes (its kept budget fell to 32 MiB; parent starts were never served
there, so the tree moved through the eviction order, not the LP work),
ic97_potential_50_50 gap 0.53 -> 0.70 % with 10 % more nodes (the same
kind of move). Time-limited cells: node rate previous ON / this ON 1.012
espresso / 0.989 lungo geomean (medians 0.998 / 1.000), gaps 1 better /
3 worse / 12 equal and 4 / 6 / 11.

Memory (honest retained peak from the `BEERS_LP_NODE_SPARSE_CACHE` line,
previous ON -> this ON, MB): the cells whose budget the growth rule holds at 32 MiB
because they have few parent triggers drop sharply: nursesched-hint03
1595 -> 1089, nw04 1183 -> 616, irp 996 -> 485, air05-0.5 955 -> 522,
air04 930 -> 415, sp97ar 860 -> 267, l152lav-0.5 759 -> 142, air03 729 ->
201, mod010 706 -> 137, sp98ic 703 -> 167 (their kept states were never
served as parent starts; B&B unchanged). The trigger-heavy cells grow to
the new cap: neos-1337307 1222 -> 1974, OR30x250-0.25_9 966 -> 1906, nexp
947 -> 1546, h80x6320d 814 -> 1357, pg5 646 -> 1277, ic97_50_50 649 ->
1227, cap6000 581 -> 1135, OR5x100-0.25_5 596 -> 1102, ic97_0_100 595 ->
1063, OR30x100 cells 526-573 -> 663-1062, sento1-50 548 -> 1062, pb6-50
532 -> 799. The largest process is 1974 MB (1595 before). Seven of these
cells (the five OR30x100, sento1-50, pb6-50; about 2.5 GB together)
evicted nothing at 512 MiB and gain no time from the larger cap: the kept cap study's
untested refinement, growing past 512 MiB only after a live eviction,
would spare them (open item; the eviction gate of 2026-11-15 implements it).

**Campaign `21e4f061c` (2026-11-14; the landing form of the series on
`feat/bilevel-landing` `b7aa7b883`: landing cleanup, review-fix deletions,
structure refactor, face-LP signature, engine docs rewrite, timing recovery,
rebase; `RESULTS-21e4f061c.md` in both campaign dirs; archive for
comparison `results-300-f4b8597a8`, the previous engine branch tip on the old
base).** ACCEPTED. 0 stop-the-line, no status change (solved 139 / 243
as before, engine off 138 / 241), within-gap primal differences only
(OR5x100-0.25_7 ON 20580.54 vs previous ON 20581.52, 4.8e-5, both
Optimal within the 1e-4 gap; the rest between ON and OFF arms as
before). Both arms are faster than the previous tip: the engine-off arm
by the landing base (#50-#53, the landing cleanup) and the timing recovery's
`-Bsymbolic-functions`, which binds all of libhighs; the engine arm by the
same plus its
inlined loop steps.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.221 | 1.204 | 1.279 | 1.249 |
| previous ON / this ON | 1.017 | 1.032 | 1.012 | 1.020 |
| previous ON / this ON, solved by all | 1.022 | 1.056 | 1.015 | 1.028 |
| previous OFF / this OFF | 1.028 | 1.049 | 1.018 | 1.029 |

Families (previous ON / this ON, B&B): espresso OR 1.010, interKP 1.011,
xuLarge 1.027, general 1.017, bmilplib 1.037, enigma 1.008, ic 0.947;
lungo OR 1.011, interKP 1.015, xuLarge 1.012, bmilplib 1.011, sento 1.007,
neos 1.003, air 1.003, ic 0.980, nursesched 3.584 (sprint02 250 -> 1 node
in both arms: the landing base attains the root bound and skips the
remaining root heuristics, B&B 11.5 s -> 0.01 s, engine off 78.5 s ->
0.01 s). Trees: 132 of 135 solved espresso cells and 233 of 243 lungo
cells have the previous node count. The movers are ic97_potential_0_100
(423741 -> 448709, 111 -> 118 s, the review fixes' object sizes as predicted),
neos-686190 espresso (19704 -> 20492, 74.1 -> 74.7 s), nursesched-sprint02
and seven memory-bound lungo cells within 1 % (OR30x100-0.50_5/6/7/9/10,
OR5x100-0.25_5/7, sento1.dat-50: kept-budget evictions start sooner,
OR5x100-0.25_7 kept_evicted 366 -> 4847). Nodes at the limit previous /
this 1.025 espresso, 1.015 lungo (medians 1.003 / 0.999); node rate
1.007 espresso. Gaps at the limit, previous ON vs this ON: espresso equal
13 of 14 (l152lav-0.5 0.10 -> 0.08, nw04 0.51 -> 0.47, mod010 equal);
lungo this ON better 8, worse 3, equal 10 (h80x6320d 0.59 -> 0.58,
l152lav-0.5 0.09 -> 0.06, pg5_34 3.11 -> 3.01, nw04 0.47 -> 0.45;
ic97_potential_50_50 0.35 -> 0.53 and air05-0.5 6.97 -> 6.99 worse, the
300 s lotteries of those cells). Engine declines unchanged: espresso
27896 of 7.09 M attempts (0.39 %, enigma-0.9 24350), lungo 3751 of
9.64 M (0.04 %). Memory (`BEERS_LP_NODE_SPARSE_CACHE`, lungo ON, resident
peak MB previous -> this): sento1.dat-50 233 -> 238, pb6.dat-50 226 -> 229,
OR5x100-0.25_5 563 -> 569, OR30x100-0.50_9 398 -> 424, h80x6320d 794 ->
806, pg5_34 637 -> 640, ic97 562 -> 587, air05-0.1 75 -> 77: 1-7 % more,
the capacity-counted checkpoints and the landing base's own structures,
all within the kept budget (kept peak 507-512 MB as before).

**Campaign `f4b8597a8` (2026-11-12; binary `3ed49d198`: retired
factor epochs sleep at the memory check, dead perturbation knobs
deleted, both bitwise; `f4b8597a8` adds the ic97 parent-start study's docs only;
`RESULTS-f4b8597a8.md` in both campaign dirs; archive for comparison
`results-300-1f54cae28`).** ACCEPTED, bitwise confirmed at scale. 0
stop-the-line, no status change (solved 139 / 243 as before), within-gap
primal differences only between ON and OFF arms. Every solved cell has
the old node count (ic97_potential_0_100 423741 both), nodes at the
limit old / new 1.000 in both families (median 1.000), node rate 1.003
espresso / 1.000 lungo.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.234 | 1.224 | 1.286 | 1.260 |
| old ON / new ON | 0.993 | 0.996 | 0.998 | 0.998 |
| old ON / new ON, solved by all | 0.991 | 0.993 | 0.998 | 0.998 |

Families 0.994-1.006 except xuLarge espresso 0.973 (23 sub-second
cells, 0.995 on lungo's 30): timing noise on identical trees, the
sleep / wake cost measured on the panel is 0.13-0.47 % of B&B. Gaps at
the limit: equal on every cell but l152lav-0.5 (lungo 0.06 -> 0.09 %, the
300 s incumbent lottery of that cell; espresso 0.09 -> 0.10) and nw04
0.50 -> 0.51 % espresso (rounding); h80x6320d 0.58 -> 0.59, pg5_34 3.10
-> 3.11, mod010, cap6000, enigma-0.9, sp97ar / sp98ic equal. What
changed is the memory held, read from the new `BEERS_LP_NODE_SPARSE_CACHE`
fields of the lungo ON logs (retained peak counted awake / resident
peak, MB): sento1.dat-50 555 / 233, pb6.dat-50 529 / 226,
OR30x100-0.50_9 545 / 398, h80x6320d 804 / 794, pg5_34 644 / 637,
air05-0.1 109 / 75; sento1 slept 11239 epochs and woke 6449 in 300 s
(`mem_s` 0.33 s).

The ic97_potential pair is closed by the ic97 parent-start study (section 12,
its paragraph in
`beers_lp.md`): the campaign-1f54cae28 seed check on seeds 1-5 had
run a stale library from before the PR #49 review fixes as its old arm (a
worktree checked out to
`5efb511aa` without a rebuild); clean builds on seeds 0-9 give `_0_100`
new / old 1.104 (5 worse, 2 better), `_50_50` seeds 0 and 4 Optimal ->
limit, against a same-binary perturbation control that moves single
seeds by 0.58-1.10. The node LPs are 81-90 % dual degenerate, every
start lands on another optimal vertex at the same objective, and the
trees split on 16th-digit branching-score ties; the parent start is the
cheapest start there (13.6 iterations per solve against 38-43 for
keeping the current one). The only gate that singles ic97 out (keep the
current start when at least 78 % of the nonbasic variables have zero
reduced cost) loses enigma-0.9 one unit of dual bound and is not
seed-robust on `_50_50`, so nothing shipped (`measured_negatives.md`,
ic97 parent-start entry). Accepted as a lottery tree.

**Campaign `1f54cae28` (2026-11-11; lean kept starts: over the
512 MB kept-state budget a parent state releases its factor epoch and
export buffers before any is evicted and refactors from its own basis
when claimed, count bound = budget / released size; tree-changing where
the budget binds; `RESULTS-1f54cae28.md` in both campaign dirs; archive
for comparison `results-300-5efb511aa`).** ACCEPTED. 0 stop-the-line;
one status change (ic97_potential_50_50 lungo, Optimal 230 s ->
time limit at 0.35 %, below); within-gap primal differences only
between ON and OFF arms (the OR5x100-0.25_7 ON-vs-old-ON difference of
the last two campaigns is gone).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.240 | 1.227 | 1.286 | 1.260 |
| old ON / new ON | 1.004 | 1.001 | 1.003 | 1.002 |
| old ON / new ON, solved by all | 1.005 | 1.001 | 1.003 | 1.003 |

What the campaign of `5efb511aa` had lost where the honest budget bound
is back, as the kept-state budget study's panel said: OR family 1.024
(OR30x100-0.50_7 1.20,
OR5x100-0.25_7 1.19, OR30x100-0.50_9 1.18, OR30x100-0.50_5 1.09,
OR5x100-0.25_5 1.09, sento1.dat-50 1.075, pb6.dat-50 1.066; every
parent trigger served, `kept_released` in the ON logs), xuLarge 1.026
espresso / 1.001 lungo, the other families 0.98-1.01. Gaps at the limit:
espresso (14 finite) new better 3 / worse 1 / equal 12, lungo (19) 4 /
4 / 12; h80x6320d 0.64 -> 0.58 % (861 kept states instead of 317),
nw04 0.53 -> 0.47 % (0.55 -> 0.50 espresso), air05-0.5 7.03 -> 6.97 %,
pg5_34 2.99 -> 3.10 % (the panel's tree move, 3 of 3 seeds there),
l152lav-0.5 0.03 -> 0.06 % (0.06 -> 0.09 espresso), mod010, cap6000,
enigma-0.9, sp97ar / sp98ic equal; node rate at the limit old / new
0.969 espresso / 1.012 lungo.

Watch: the ic97_potential pair. Seed 0 (both families) `_0_100`
320215 -> 423741 nodes (B&B 0.685) and `_50_50` 1122380 nodes solved ->
1541635 at the limit; served parent starts 6858 of 10183 -> 11965 of
12102 on `_0_100`, so this is the parent-vertex start steering the tree,
not overhead. Seeds 1-5 against a `5efb511aa` build
(seed check `seed97b`): `_0_100` 1.066 /
0.813 / 0.829 / 0.944 and one time-limited pair 1.15 -> 1.37 % gap;
`_50_50` 0.724 / 1.13 / 1.00 (identical tree) and two time-limited
pairs, 0.878 % equal and 0.502 -> 0.677 %. Worse on 6 of 10 pairs,
better on 2, equal on 2: a weak seed-robust lean (about 0.91 on the
solved pairs) inside a family whose seed swings reach 2.7x, taken
against the OR cells and h80x. The open question is the parent start's, not
the lean starts':
on ic97 the parent's vertex is a worse start than the cache's nearest
checkpoint, and the lean starts only serve more of them.

**Campaign `5efb511aa` (2026-11-11; the PR #49 review fixes, the #49 review fix list:
honest kept-state bytes at a 512 MB budget with dead-keep release,
dead opt-in paths and 41 knobs deleted, build-system sources, three
tests; everything but the byte accounting bitwise; `RESULTS-5efb511aa.md`
in both campaign dirs; archive for comparison `results-300-b4f11afab`).**
ACCEPTED, neutral at scale. 0 stop-the-line; no instance changed status
(139 / 138 / 139 / 138 espresso, 244 / 241 / 244 / 241 lungo);
within-gap primal differences only between ON and OFF arms plus the
same OR5x100-0.25_7 cell as before (4.8e-5 relative).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.237 | 1.228 | 1.285 | 1.258 |
| old ON / new ON | 0.999 | 1.000 | 0.998 | 0.998 |
| old ON / new ON, solved by all | 0.998 | 0.999 | 1.001 | 1.001 |

Families 0.986-1.02 everywhere that matters (OR 0.994 / 0.996, interKP
0.994 / 0.998, xuLarge 0.986 / 1.010, neos 1.012 / 1.004; satellites
1.38 / 1.11 at 0.016 s). Gaps at the limit are noise both ways:
espresso (14 finite) new better 2 / worse 2 / equal 12, lungo (19) new
better 3 / worse 5 / equal 12, geomean 1.02 / 1.05 in the new tip's
favour; h80x6320d 0.62 -> 0.64 %, pg5_34 2.93 -> 2.99 %, l152lav-0.5
0.06 -> 0.03 %, mod010 0.07 -> 0.07 / 0.08 %, enigma-0.9 14.29 % equal,
cap6000 node rate 1.000. Nodes at the limit old / new 1.045 espresso /
0.971 lungo.

What the honest bytes changed. The 512 MB budget now binds where the
old count did not: sento1.dat-50 held 6742 kept states before and 2336
now (parent-start hits 8161 of 8161 -> 2679 of 8166) at 1.73 GB -> 0.59
GB RSS and B&B 66.2 -> 70.9 s; OR30x100-0.50_9 8598 -> 7128 states,
1.14 -> 0.75 GB, 112.9 -> 119.7 s; pb6, OR5x100-0.25_7 and
OR30x100-0.50_5 the same 5-6 % at equal node counts. The honest count
charges about 220 KB per kept state on a 90-row model (1006 factor
epochs pinned at sento1's retained peak), which the kept-state budget study
sizes and repairs;
the large-LP instances hold more states than before (h80x 317 vs 230,
pg5 4706 vs 2353) with `mem_s` 0.4-4.6 s of 300. ic97_potential_50_50's
0.611 is a tree change on seed 0 (seeds 1-3: 0.92-1.00 at equal
nodes, one TL pair 0.956 vs 0.878 % gap); neos-1337307's +30 % nodes
at the limit is seed noise (seed 3: 31717 vs 29842, gap equal; seeds
1-2 never leave the root in either binary).

**Campaign `b4f11afab` (2026-11-10; relaxed Farkas test on every
lane, the trust-unproven opt-in deleted; `RESULTS-b4f11afab.md` in
both campaign dirs; archive for comparison `results-300-19e130bd7`).**
ACCEPTED. 0 stop-the-line; no instance changed status (139 / 138 / 139
/ 138 espresso, 244 / 241 / 244 / 241 lungo); within-gap primal
differences only between ON and OFF arms plus one OR5x100 cell
(4.8e-5 relative, inside the 1e-4 gap).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.242 | 1.232 | 1.289 | 1.263 |
| old ON / new ON | 1.011 | 1.004 | 1.010 | 1.004 |
| old ON / new ON, solved by all | 1.014 | 1.007 | 1.011 | 1.005 |

The only measured cost is the one the panel showed: enigma-0.5's B&B
2.86 -> 3.33 s (0.861, the unproven-decline path; every lane family
else 0.97-1.04, OR 1.005, interKP 1.011, xuLarge 1.001, general 1.03,
ex 1.04, rndgraph / tree identical trees). Gaps at the limit: espresso
(14 finite) new better 4 / worse 0 / equal 12, geomean 1.070;
enigma-0.9 28.57 -> 14.29 % (the tolerance-feasible nodes the exact
rule pruned are the ones it now keeps), mod010 0.09 -> 0.07 %,
l152lav-0.5 0.10 -> 0.09 %, co-100 equal; lungo (19 finite) new
better 4 / worse 1 / equal 15, geomean 1.025, h80x6320d 0.63 -> 0.62
%, pg5_34 2.94 -> 2.93 %, l152lav-0.5 0.10 -> 0.06 %, the one loss
below the report's display resolution. Nodes at the limit old / new
0.926 espresso / 0.980 lungo. The 32 Optimal answers to unproven
declines on the panel are now the normal case; the engine's declines
at campaign scale are in the `BEERS_LP_NODE_SPARSE_DECLINE` lines of the ON
logs.

**Campaign `19e130bd7` (2026-11-10; the h80x parent-start repair for queued node
solves replacing the OR phase-1 nearer-start study's scored nearer start, tree-changing;
`RESULTS-19e130bd7.md` in both campaign dirs; archive for comparison
`results-300-811832d2a`).** 0 stop-the-line; no instance changed
status (139 / 138 / 139 / 138 espresso, 244 / 241 / 244 / 241 lungo);
within-gap primal differences only on two OR cells (3.5e-5 relative,
inside the 1e-4 gap).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.238 | 1.231 | 1.284 | 1.261 |
| old ON / new ON | 1.005 | 1.002 | 1.008 | 1.014 |
| old ON / new ON, solved by all | 1.006 | 1.002 | 1.013 | 1.023 |

Espresso is flat (its six OR instances 1.040, nodes at the limit
1.007). Lungo carries the targets: the OR family (35) 1.082 total /
1.103 B&B, the 19 OR 0.50 cells 1.187 raw (OR5x500-0.50_10 2.05, _2
1.65, _9 1.52, _6 1.40, OR10x500-0.50_9 1.43, OR30x500-0.50_5 1.21,
OR30x100-0.50_7 1.12, OR10x500-0.50_10 0.89 and OR30x100-0.50_10 0.96
the only losses), general 1.042, xuLarge 1.015, interKP 0.997,
rndgraph / tree 1.013-1.020 (identical trees, drift band). Gaps at the
limit (19 finite): new better 4 / worse 2 / equal 14, median 0.63
against 0.73 %: h80x6320d 0.84 -> 0.63 % with 130469 -> 91721 nodes,
below the 0.66 % of `4a2e77516` (the loss of the h80x seed check is repaired at campaign
scale); pg5_34 4.01 -> 2.94 %; l152lav-0.5 0.06 -> 0.10 % (the cap
edge lottery of the second l152lav seed check); neos-1337307 and nw04 within 0.01 points.
The repair's open item on lungo's larger OR cells (fewer parents held) does
not show: OR30x100-0.50_5 1.078, _7 1.123, _9 1.011. ACCEPTED.

**Campaign `811832d2a` (2026-11-01; the OR phase-1 nearer-start study's nearer
start for queued node
solves and the artificial-box phase 1 on the node workspace,
tree-changing; the lane bookkeeping round riding along as a bitwise change;
`RESULTS-811832d2a.md` in both campaign dirs; archive for comparison
`results-300-4a2e77516`).** 0 stop-the-line; no instance changed
status (139 / 138 / 139 / 138 espresso, 244 / 241 / 244 / 241 lungo).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.224 | 1.226 | 1.270 | 1.243 |
| old ON / new ON | 0.987 | 0.993 | 1.006 | 1.013 |
| old ON / new ON, solved by all | - | 0.989 | - | 1.021 |

Espresso holds only five small OR instances, so it is flat within the
drift band. Lungo carries the nearer start's targets: the 19 OR 0.50 cells 1.235
(OR10x500-0.50_2 1.89, _8 1.73, _10 1.50, OR10x250-0.50_1 1.51, _2
1.37, OR30x100-0.50_5 1.64, _9 1.36, OR5x500 cells 1.18-1.24 with one
at 0.87), the whole OR family (35) 1.119, interKP 1.002, xu 0.984,
2AP05 1.014; pb6 1.08-1.10, general30 1.05-1.09; the lane bookkeeping's sp98ic nodes at
the limit 222479 -> 261515 and sp97ar 146883 -> 159731 (gap flat),
cmflsp50 2839 -> 3299, neos-1337307 31233 -> 39669. Gaps at the limit:
better 3 / worse 2 (espresso), better 4 / worse 2 (lungo). Watch
items: h80x6320d nodes 92831 -> 130469 but gap 0.66 -> 0.84 %: the h80x seed check (ten
seeds, old vs new with verified libraries) shows a seed-robust loss,
the new gap worse on 10 / 10 seeds by 20-34 % (0.669-0.708 vs
0.812-0.896 %) with the same incumbent, so the dual bound weakens;
node solves run 4-12 LP iterations instead of 21; handed to the h80x repair attempt of 2026-11-01 as a
repair of the nearer start, not a revert (the OR gains stay); ic97_potential 0.61 / 0.65 on moved trees (the ic97 seed check: ten
seeds, geomean 0.967 in the new binary's favour, tree noise);
lseu-0.5 0.76 against lseu-0.9 1.12 (lottery); s250r10 91 -> 62 nodes
at the same gap; enigma-0.9 gap 14.3 -> 28.6 % on espresso (its usual
lottery). ACCEPTED.

**Campaign `4a2e77516` (2026-10-31/11-01; node cutoff proofs
taking the unrefined bound first and skipping checks predicted to
fail, tree-changing; checkpoint lists and streamed copies, the
epoch pool, sortSetData and the lane primal phase-2 kernels riding
along as bitwise changes; `RESULTS-4a2e77516.md` in both campaign dirs;
archive for comparison `results-300-945089d74`).** Clean runs (only
campaign solvers on the campaign CPUs; the lane bookkeeping and nearer-start
agents on the other
L3 groups). 0 stop-the-line; solved 139 / 138 / 140 / 138 (espresso
ON / OFF / ON-OLD / OFF-OLD) and 244 / 241 / 245 / 241 (lungo).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.239 | 1.233 | 1.266 | 1.228 |
| old ON / new ON | 1.002 | 1.007 | 1.009 | 1.011 |
| old ON / new ON, solved by all | - | 1.011 | - | 1.014 |

Gaps at the time limit are never worse: better on 2 / equal 13
(espresso, 15 capped instances) and better on 4 / equal 15 (lungo,
19), median 0.69 -> 0.66 % on lungo. The cutoff proofs' target moved as its panel
predicted: h80x6320d nodes at the limit 79757 -> 92831 and gap 0.69 ->
0.66 %; nw04 nodes 19654 -> 21087 / 20672 -> 22534 with gap 0.61 ->
0.56 / 0.58 -> 0.53 %, mod010 gap 0.13 -> 0.08 %, nexp +5-9 % nodes,
cmflsp50 +4 %, sp98ic +6 %, sp97ar +5 %, cap6000 +2 % (gap flat),
lseu-0.9 1.19-1.20 on a smaller tree (47962 -> 41077 nodes), 2AP05
+1-4 %; the OR 0.50 cells 1.027-1.036. Watch item: l152lav-0.5, the
cap-edge instance, solved at 293.55 / 280.72 s before and now reaches
the cap at gap 0.10 / 0.06 % in both families. The first l152lav seed check of it
was void: it ran the bare `.real` binaries, whose RUNPATH points into
the worktree they were built in, so both arms loaded the cutoff-proof code
(near identical trees). The second l152lav seed check (seeds 0-9,
`r77/bin/base` vs `r79/bin/base` with per-arm LD_LIBRARY_PATH verified in
/proc maps, so the cutoff proofs are the
only tree-changing difference): old solves seeds 0, 3, 9 at 284-296 s,
new only seed 9 (289 s); on the seven seeds capped in both, new's gap
is larger by more than 5 % on 4 and smaller on 2; nodes per second
equal (geomean 1.009, 0.94-1.05). Not a seed-robust loss at n = 10, a
mild slowdown near the cap cannot be excluded: watch item. Nothing
else changed status. ACCEPTED; the lane bookkeeping round (bitwise, sp98ic
0.848 on its panel) is in the
tip since `ea91b726b` and rides along with the next tree-changing
merge.

**Campaign `945089d74` (2026-10-31; relative epoch extension past
the update cap with the last engine opt-in removed, the probe call
bookkeeping and anchored long-row scans riding along as bitwise
changes; `RESULTS-945089d74.md` in both campaign dirs; archive for
comparison `results-300-b8f29fa7c`).** Clean runs on both families
(only campaign solvers on the box; same-tree 71 espresso / 153 lungo
instances at 0.980 / 0.982, which is the probe rounds' work removal on
identical trees): 0 stop-the-line, solved 140 / 138 (espresso ON / OFF,
l152lav-0.5 now Optimal at 293.6 s) and 245 / 241 (lungo).

| family | OFF/ON total | OFF/ON B&B | ON-OLD/ON total | ON-OLD/ON B&B | OFF-OLD/OFF |
|---|---|---|---|---|---|
| espresso (155) | 1.237 | 1.228 | 1.010 | 1.003 | 1.015 |
| lungo (264) | 1.252 | 1.217 | 1.015 | 1.008 | 1.009 |

OFF moves too because the two probe rounds act in the native arm. At timeout
every gap is equal or better (espresso enigma 18.62 -> 14.29 %, nw04
0.71 -> 0.61 / 0.69 -> 0.58 %, irp 0.44 -> 0.40 %, l152lav-0.5 0.02 ->
0.01 %, h80x 0.74 -> 0.69 %) and the large-base node counts move as
the refactorisation-trigger study's panel predicted: h80x 62528 -> 79757,
sp98ic 164800 -> 209002,
sp97ar 113081 -> 139265, nursesched-medium 3857 -> 4261 / 3669 -> 3936,
cmflsp50 2484 -> 2717, co-100 287 -> 336, cap6000 +3 %. Watch items:
neos-1337307 nodes 35024 -> 30703 at the same gap (lungo);
nursesched-sprint02 (solved) moved from 47 to 250 nodes and B&B 6.3 ->
11.4 s in both families (seed 0 only; the epoch extension fires on its base, no seed
panel covered it; still 7x faster than OFF). ACCEPTED.

**Campaign `b8f29fa7c` (2026-10-31; row-wise fixed export, warm
cleanup-lane cap floor 5000; `RESULTS-b8f29fa7c.md` in both campaign
dirs; archive for comparison `results-300-54298fd40`).** Clean runs on
both families (espresso loads 10-17 with the probe call-bookkeeping round's
six solvers on other
cores; lungo same-tree 152 instances 1.001, espresso 73 at 0.986):
0 stop-the-line, solved 139 / 138 (espresso ON / OFF) and 245 / 241
(lungo), as before.

| family | OFF/ON total | OFF/ON B&B | ON-OLD/ON total | ON-OLD/ON B&B | OFF-OLD/OFF |
|---|---|---|---|---|---|
| espresso (155) | 1.244 | 1.232 | 1.006 | 1.004 | 1.001 |
| lungo (264) | 1.244 | 1.215 | 0.994 | 0.997 | 1.002 |

Neutral at scale on the geomeans (inside the +-2 % drift), with the
cleanup-lane cap study's
targets moving as its panel predicted at timeout: air05-0.5 nodes
2542 -> 3382 and gap 7.49 -> 6.94 %, cmflsp50 1588 -> 2484 (gap flat),
air04 497 -> 1006, air03-0.1 gap 6.17 -> 4.83 %, nursesched-medium
3575 -> 3857 (lungo) and 3047 -> 3669 (espresso), co-100 206 -> 287
(gap flat), mod010 gap 0.14 -> 0.12 / 0.13, l152lav-0.5 0.05 -> 0.02,
enigma 20.05 -> 18.62; the row-wise export's sp98ic nodes +14 %, sp97ar -12 % (gap
flat; capped big-LP node counts resolve 2-4 % only with more seeds).
Watch items: nexp-150-20-8-5 nodes 36782 -> 28248 (lungo) and
33433 -> 27423 (espresso) at gap 0.01 % in both families; eilB101
B&B 1.333 on a moved tree (1041 -> 1465 nodes; the cap study's panel had it at
0.976, 1 / 1); s250r10 91 -> 54 nodes on espresso at the same gap.
ACCEPTED; the probe call-bookkeeping round (bitwise) is in the tip since
`877c09eb4` and rides
along with the next tree-changing merge.

**Campaign `54298fd40` (2026-10-30; engine mode rule, flat node-queue keys
merged; the engine epoch-path round and the 2026-10-30 B&B anatomy bitwise or
measurement-only).** Two
arms (ON, OFF) on both families against the `04694e586` archive
(reports `RESULTS-54298fd40.md`): no stop-the-line entry; solved
espresso 139 / 138, lungo 245 / 241. The first espresso pass and the
first lungo ON arm were load-contaminated (an anatomy batch of the large-KKT
fixed-cost round sat on
8 of the 12 campaign CPUs for the ON arm's first 3.5 minutes, then its
panels ran during lungo's ON arm: same-tree instances 1.5-2x and
5-9 % slower); both were rerun on a box with at most 7 other busy CPUs
and the loaded sets are archived as `results-300-54298fd40-loaded`.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.237 | 1.231 | 1.254 | 1.219 |
| old ON / new ON | 0.987 | 0.993 | 1.004 | 1.008 |

Neutral at the geomean and inside the sequential-arm drift band
(same-tree solved instances: espresso 77 at 0.992, lungo 155 at 1.005).
The node-queue key study shows where its queue cost was: nw04 nodes at the limit 11194 ->
16695 espresso and 12039 -> 19424 lungo (gap 1.03 -> 0.77 / 0.98 ->
0.68), mod010 +6-11 %, l152lav +7-8 %, sp98ic +13 %, neos-686190 solved
in 0.87x. The engine mode rule's moved trees are a net gain on the OR family (lungo 35
instances 1.031; OR30x100-6 1.36, -7 1.21, OR10x500-2 1.23 against
OR30x100-5 0.80, OR10x500-9 0.89) and cost neos-950242 (51 -> 49 nodes,
0.87x) and nursesched-medium (nodes at the limit 3842 -> 3047 / 3911
-> 3575, gap equal; handed to the cleanup-lane cap study's census).

**Campaign `04694e586` (2026-10-25; two pruning passes, the engine iteration
leftovers round's eta index and the second face-LP lane round's six face-lane
defaults merged).** Two arms (ON, OFF) on
both families against the `fc78ff64e` archive (reports
`RESULTS-04694e586.md`): no stop-the-line entry; solved espresso
139 / 138, lungo 244 / 241.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.253 | 1.238 | 1.259 | 1.216 |
| old ON / new ON | 1.003 | 1.005 | 1.001 | 0.999 |

Neutral at scale, as the face-lane flips only act on the OR face cells
(OR30x500-0.50_5 B&B 4.03 -> 3.33 s, espresso OR family 1.024) and on
neos-933966 (83 -> 101 nodes at the limit, gap equal); time-limited
gaps espresso 4 better / 1 worse, lungo 4 / 3. Engine OFF / ON stands
at 1.25 on both families against 1.20 at the audit tip.

**Campaign `fc78ff64e` (2026-10-25; pruned tip: the 2026-10-25 rounds up to
the first pruning pass merged,
`BEERS_LP_PERTURB_MAX_ROWS=5000` default, SR / tie-break / dense inverse
and eight dead knob groups removed).** Two arms (ON, OFF) on both
families against the `b7cc39aef` archive (its clean espresso rerun;
reports `RESULTS-fc78ff64e.md`): no stop-the-line entry; solved
espresso 139 / 138, lungo 244 / 241.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.237 | 1.228 | 1.242 | 1.210 |
| old ON / new ON | 1.014 | 1.017 | 1.036 | 1.033 |

Time-limited nodes old / new 0.952 espresso (gaps 3 better / 0 worse)
and 0.868 lungo (7 better / 1 worse, median gap 0.85 -> 0.79 %). The
row gate acts where the perturbation-gate study said: neos-686190 Optimal in
108 s instead of
184 s, ns1688347 4.8 -> 3.0 s, sp97ar 70k -> 119k and sp98ic 88k ->
141k nodes at the limit, h80x6320d 46k -> 65k (gap 0.84 -> 0.73 %),
nw04 gap 1.04 -> 0.85 %; the predicted loss cmflsp50 (2472 -> 1547
nodes, gap equal) is the one worse gap pair. Everything outside the
5000-9999-row band is bitwise the b7cc39aef binary, so the rest of the
old / new contrast is the environment (about +-2 %).

**Campaign `b7cc39aef` (2026-10-25; the 2026-10-25 overhead rounds up to probe
apply / undo merged).** Four arms (ON,
OFF, `PERT5K`, `SR` = the shadow dual carried through the pivots plus the perturbation reused for 32 solves)
on both families against the `a6138a399` archive (reports
`RESULTS-b7cc39aef.md`; the first espresso run of this pin was
load-contaminated and set aside under
`archive/results-300-b7cc39aef-loaded`, the rerun below ran on an
otherwise idle box). No stop-the-line entry in any pair; solved espresso
139 / 138, lungo 244 / 240.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.250 | 1.226 | 1.219 | 1.185 |
| old ON / new ON | 1.017 | 1.010 | 0.995 | 1.000 |
| `PERT5K` / ON | 1.018 | 1.008 | 0.976 | 0.983 |
| `SR` / ON | 1.021 | 1.013 | 0.969 | 0.977 |

Time-limited nodes (new / arm): `PERT5K` 0.943 espresso, 1.059 lungo;
`SR` 0.941 espresso (l152lav gap 0.08 -> 0.21 %, nursesched 3602 ->
3141 nodes), 1.086 lungo (sp97ar 70k -> 81k, sp98ic 88k -> 95k, nw04
gap 1.04 -> 0.95 %). Both candidates win 2-3 % on lungo's large KKT
trees and lose 2 % on espresso (`SR` also on root-only runs through the
probe route: sorrell3 4.6 -> 5.9 s, sing326 9.0 -> 9.8 s), so neither is
a default; the perturbation-gate study looks for a size / route gate that
keeps the lungo gain. It then showed that verdict was arm-order drift
(identical runs moved
2 %, in opposite directions on the two families) and flipped the row
gate on concurrent-arm panels (section 12 table).

**Campaign `a6138a399` (2026-10-25; the 2026-10-25 overhead rounds up to
engine per-solve fixed costs merged, `INF_SKIP`
default).** Four arms (ON, OFF, `PERT5K` = `BEERS_LP_PERTURB_MAX_ROWS=5000`,
`FIXSTALE`) on both families against the `e04411b34` archive (reports
`RESULTS-a6138a399.md` in the campaign dirs): no stop-the-line entry in
any pair; solved espresso 139 / 138, lungo 244 / 241 (ON / OFF).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.197 | 1.195 | 1.223 | 1.183 |
| old ON / new ON | 1.010 | 1.012 | 0.993 | 0.997 |
| `PERT5K` / ON | 0.990 | 0.992 | 0.990 | 0.990 |
| `FIXSTALE` / ON | 1.047 | 1.028 | 0.990 | 0.991 |

The knob-free rounds are worth 1 % on espresso (9 % more nodes at the
time limit, gaps 5 better / 0 worse) and nothing measurable on lungo.
`PERT5K` is 1 % on both families with +18-37 % nodes on sp97ar, sp98ic
and h80x6320d at the limit (gaps 0.04 % equal, h80x6320d 0.86 -> 0.77 %)
but gives up a little progress elsewhere (espresso l152lav 0.08 ->
0.11 %, lungo 3 better / 5 worse); it stays an arm until the `SR`
alternative (the large-KKT per-solve cost round) is measured. `FIXSTALE` is a
loss on espresso and a
1 % gain on lungo (time-limited nodes 1.028, gaps 5 better / 1 worse):
opt-in.

Dropped on the same evidence: the cleanup iteration cap (code removed
in `1a02c19c7`; air04-0.1 total 1.73x slower on 5/5 seeds, l152lav gap
0.45 -> 1.75 %, and it cancels the back-off's co-100 gain because a capped
call returns before the futility check), recorded in
`measured_negatives.md`. The campaign binary that carries both defaults is
the next whole-solver measurement; only instances with huge LPs can move.

**Confirmation campaign `e04411b34` (2026-10-25; `FACE_START` and the
row-pool trigger as defaults), lungo.** Two arms against the
`a37cab53d` archive (report `RESULTS-e04411b34.md` in the lungo campaign
dir): no stop-the-line entry; solved 244 / 240 (ON / OFF) against
243 / 241 before; OFF / ON 1.225 total (solved by all 1.257), 1.185 B&B;
old ON / new ON 1.015 total, 1.010 B&B (solved by all 1.013 / 1.006);
time-limited node geomean old / new 0.997, gaps 3 better / 5 worse /
12 equal. Espresso (five arms: the archive's `RP16` arm isolates the
`FACE_START` flip): no stop-the-line entry; solved 139 / 138 as before;
OFF / ON 1.191 total (solved by all 1.238), 1.184 B&B; old ON / new ON
1.001 / 1.000; `RP16` (old) / new ON 0.982 total, 0.990 B&B, of which
satellites (five root-only runs, B&B 0.02-0.04 s) and the root-only
`ex10_50_50` are the movers while the OR, interKP and xuLarge families
are within 1 %; time-limited gaps 1.54 % (ON) vs 2.40 % (OFF) median,
old / new equal on 11 of 14. The `FACE_START` flip is therefore neutral
on espresso and worth 1.5 % on lungo, as the first face-LP lane round's panel's face-fired
cells predicted.

**Campaign `a37cab53d` (2026-10-24/25; binary `4183e98d8` = the λ-cleanup
residuals round's `PV_INCR` and the propagation defaults of the
B&B-outside-the-node-LP anatomy).** Espresso ran four arms (ON,
OFF, `RP16` = the row-pool refactor trigger at 16, `CX0` =
the lane's epoch-extension gate at 0), lungo two (ON, OFF), each compared
against the archived `177665647` arms (reports `RESULTS-a37cab53d.md` in
the two campaign dirs). No stop-the-line entry in any pair (six arms on
espresso, four on lungo); solved counts espresso 139 / 138 (ON / OFF),
lungo 243 / 241.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.124 (solved by all 1.215) | 1.122 (1.431) | 1.206 (1.240) | 1.174 (1.226) |
| old ON / new ON | 0.990 | 0.998 | 1.001 | 1.007 |
| `RP16` / ON | 0.987 | 0.994 | - | - |
| `CX0` / ON | 0.985 | 0.991 | - | - |

The two bitwise flips are neutral at campaign scale, as expected (the
lane they speed up is a few percent of the total on most trees). The
espresso OFF / ON of 1.124 against 1.213 on `177665647` is the ON arm
of this campaign being slower on `ex10_50_50` (root-only, 77 to 105 s
across identical binaries) and on the time-limited air cells; the
solved-by-all contrast is unchanged (1.215 vs 1.197 B&B before). `RP16`
is the only candidate that wins on both the campaign and a seed panel
(section 12 table, `r34/panel2`), hence the default in `e04411b34`;
`CX0` wins 1.5 % on the campaign but loses air04 on 4 / 5 seeds and
stays opt-in. The confirmation campaign of `e04411b34` (`FACE_START` and
the trigger as defaults) runs against this campaign's archive.

**Confirmation campaign (`177665647`, 2026-10-24).** Two arms (ON, OFF)
on both families, compared against the archived `64a9de5ec` arms of the
same campaign dirs (same box, same CPUs; reports
`RESULTS-177665647.md` in the two campaign dirs).
No stop-the-line entry across the four arms; solved counts unchanged
(espresso 139 / 138, lungo 243 / 240).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON (new tip) | 1.213 | 1.197 | 1.215 | 1.177 |
| old ON / new ON | 1.002 | 1.002 | 1.001 | 1.002 |
| old OFF / new OFF | 0.993 | 0.995 | 0.996 | 0.997 |

The two defaults are neutral on every solved instance (as the panels
predicted: only time-limited huge-LP trees can move). At the time limit the
new ON reaches more nodes (old / new node geomean 0.62 espresso over 14
instances, 0.74 lungo over 20, median 0.98 / 1.00, i.e. the back-off
instances) with gaps equal on 13 / 14 of them and the rest within seed
noise (espresso 3 better, lungo 4 better / 3 worse).

### Campaign `64a9de5ec` (2026-10-24): candidates measured after the audit


Six arms of the `64a9de5ec` binary (the audited branch plus the opt-in
knobs of the general-bilevel coverage study and the small-LP fixed-cost
study), espresso 155 and lungo 264 at 300 s, `-j 1`, arms
differing only by environment; results in
`RESULTS-64a9de5ec.md` in both campaign dirs.
No stop-the-line flags on any pair. The engine contrast reproduces section
10 (OFF / ON total 1.202 espresso, 1.209 lungo, i.e. ON / OFF 0.832 / 0.827).

| arm (vs ON) | knobs | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|---|
| ON-DIVE | heuristic dives on the engine (mode 2) with the work cap | 1.008 | 1.011 | 0.994 | 0.998 |
| ON-EXACT | exact cleanup-lane weights up to 500 rows | 1.006 | 1.005 | 0.995 | 0.998 |
| ON-EXACT-POOL | the same plus a cleanup basis pool of 32 | 1.008 | 1.002 | 0.992 | 0.994 |
| ON-MIPNODES | integer-tree node LPs on the engine | 0.999 | 0.995 | 0.997 | 1.000 |

Solved counts are identical to ON in every arm. None of the four moves
either family beyond 1 %, so all four stay off (code removed in the second
pruning pass, end
of section 12). Family detail: the CLNS
route costs clique interdiction 1.17 / 1.08 (sub-second instances paying
the copy load) and is neutral on mixed-integer general bilevel; the two
cleanup knobs are neutral everywhere; the MIP-node route on network
interdiction is 0.92 on espresso's 7 instances and 1.05 on lungo's 25, with
per-instance trees reseeding in both directions, so the estimate of the
2026-10-22 B&B anatomy and the general-bilevel coverage study of 0.97 was
within that noise. The follow-up rounds, the pure-integer policy-cost study
(policy cost, no change), the cleanup-lane time-limit study (cleanup lane on
time-limited trees) and the large-LP probe-route study (probe route on large
LPs), are round reports of the evaluation repository.

### Campaign `e27aef395` / `977280876` (2026-10-23): the audit campaign


Campaign of 2026-10-23 on a 48-core machine, 300 s, `-j 1`, single pinned binary
per family, arms differing only by environment. Espresso (155 instances, 12
affined slots) ran the pin of `e27aef395`; lungo (264 instances, 4 affined
slots) ran the pin of `977280876`. The five commits between the two pins are
four documentation commits and the probe-route backend gate, which only
changes behaviour on a non-HiGHS LP backend, so both pins are the audited
branch for every arm here. Results:
`RESULTS-e27aef395.md` (espresso) and `RESULTS-977280876.md` (lungo).

| arm | configuration | role |
|---|---|---|
| A `OFF` | `bilevel_simplex_solver=highs` | native LPs, current policy (pure native since `27bb8cd58`) |
| B `ON` | default | the branch as shipped |
| L0 `LEGACY-OFF` | the knobs of the former `--preset legacy-search` (removed 2026-11-14) with the engine off | the pre-feature integration (`237ecd43d`) |
| L1 `LEGACY-ON` | the knobs of the former `--preset legacy-search` | engine with the pre-feature policy |

#### 10.1 Correctness

- Stop-the-line (primal beyond another arm's proven dual bound by more than
  1e-6 relative, Infeasible against Optimal, crashes), all six arm pairs:
  **none** on either family.
- Within-gap primal differences (both arms Optimal, objectives differ, all
  below `mip_rel_gap` 1e-4): espresso 1 instance (xuLarge1000-10, 6.5e-5);
  lungo 13 instances, largest 8.5e-5 (OR10x250-0.50_1). These are different
  incumbents inside the accepted gap, not disagreements.
- Engine declines (B arm): espresso 157 of 4.78 M node LPs (144 on
  enigma-0.9); lungo 161 of 8.23 M (97 on general30-30-20-20-20-9). Every
  decline fell back to the native solver.

#### 10.2 Contrasts (shifted geometric means, all instances, time limit counted at 300 s)

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| L1 / L0 (engine only, legacy policy) | 0.860 | 0.884 | 0.867 | 0.901 |
| A / L0 (policy only, native engine) | 0.971 | 0.983 | 0.927 | 0.915 |
| B / L1 (policy only, Beers LP) | 0.942 | 0.933 | 0.881 | 0.863 |
| B / A (engine only, current policy) | 0.835 | 0.839 | 0.825 | 0.850 |
| B / L0 (whole feature vs integration) | 0.810 | 0.825 | 0.764 | 0.777 |

Solved counts (A / B / L0 / L1): espresso 138 / 139 / 138 / 139 of 155; lungo 240 / 243 / 239 / 236 of 264.

Per family, total time, shifted geometric mean ratio:

| family | n (esp/lun) | esp B/A | esp L1/L0 | esp A/L0 | lun B/A | lun L1/L0 | lun A/L0 |
|---|---|---|---|---|---|---|---|
| overall, solved by all | 138/236 | 0.802 | 0.836 | 0.965 | 0.800 | 0.840 | 0.932 |
| general-bilevel/mixed-integer | 51/82 | 0.906 | 0.904 | 0.958 | 0.882 | 0.893 | 0.960 |
| general-bilevel/pure-integer | 45/60 | 0.917 | 0.986 | 1.060 | 0.920 | 0.978 | 1.048 |
| interdiction/assignment-interdiction | 17/16 | 0.514 | 0.523 | 0.992 | 0.510 | 0.526 | 1.001 |
| interdiction/clique-interdiction | 3/5 | 0.754 | 0.830 | 1.073 | 0.762 | 0.808 | 1.034 |
| interdiction/generalized-interdiction | 3/3 | 0.755 | 0.768 | 0.999 | 0.805 | 0.813 | 0.992 |
| interdiction/knapsack-interdiction | 22/34 | 0.577 | 0.640 | 0.761 | 0.572 | 0.608 | 0.756 |
| interdiction/multidimensional-knapsack-interdiction | 7/39 | 0.802 | 0.834 | 0.890 | 0.775 | 0.916 | 0.763 |
| interdiction/network-interdiction | 7/25 | 1.006 | 1.005 | 0.999 | 1.000 | 1.000 | 0.999 |

Per family, B&B time:

| family | n (esp/lun) | esp B/A | esp L1/L0 | esp A/L0 | lun B/A | lun L1/L0 | lun A/L0 |
|---|---|---|---|---|---|---|---|
| overall, solved by all | 138/236 | 0.757 | 0.832 | 0.975 | 0.808 | 0.865 | 0.912 |
| general-bilevel/mixed-integer | 51/82 | 0.951 | 0.945 | 0.936 | 0.941 | 0.949 | 0.957 |
| general-bilevel/pure-integer | 45/60 | 0.880 | 0.992 | 1.113 | 0.891 | 0.982 | 1.088 |
| interdiction/assignment-interdiction | 17/16 | 0.488 | 0.497 | 0.990 | 0.483 | 0.499 | 1.001 |
| interdiction/clique-interdiction | 3/5 | 0.717 | 0.811 | 1.110 | 0.783 | 0.884 | 1.051 |
| interdiction/generalized-interdiction | 3/3 | 0.737 | 0.751 | 0.997 | 0.803 | 0.810 | 0.988 |
| interdiction/knapsack-interdiction | 22/34 | 0.626 | 0.715 | 0.715 | 0.614 | 0.639 | 0.692 |
| interdiction/multidimensional-knapsack-interdiction | 7/39 | 0.951 | 1.022 | 0.855 | 0.848 | 1.011 | 0.731 |
| interdiction/network-interdiction | 7/25 | 1.006 | 1.005 | 0.999 | 1.000 | 1.000 | 1.000 |

#### 10.3 Time-limited instances (limited in all four arms)

Espresso 14 instances, lungo 20. Node throughput (nodes per B&B second) and
nodes reached, ratio geometric mean:

| pair | esp node rate | esp nodes | esp gap ratio | lun node rate | lun nodes | lun gap ratio |
|---|---|---|---|---|---|---|
| B / A | 1.708 | 1.687 | 0.771 (6 better, 2 worse, 8 equal) | 1.760 | 1.762 | 0.893 (8 / 4 / 9) |
| L1 / A | 1.573 | 1.564 | 0.842 (4 / 3 / 9) | 1.649 | 1.650 | 1.110 (8 / 4 / 9) |
| L0 / A | 1.010 | 1.003 | 1.053 (2 / 2 / 12) | 0.970 | 0.969 | 1.197 (6 / 6 / 9) |

Median gap at the limit: espresso A 2.40 %, B 1.54 %, L0 1.86 %, L1 1.73 %;
lungo A 0.88 %, B 0.84 %, L0 0.97 %, L1 0.86 %.

#### 10.4 Reading

- **Engine only** (L1 / L0, same pre-feature policy, same trees up to LP
  ties): 0.86x total on both families, 0.88x / 0.90x B&B. Assignment
  interdiction halves, knapsack interdiction 0.61-0.64x, clique and
  generalized interdiction about 0.8x, mixed-integer general bilevel 0.9x.
  Pure-integer general bilevel and network interdiction are unchanged because
  the engine rarely or never runs there (no complementarity pairs, or LPs
  outside its acceptance window).
- **Policy only on the native engine** (A / L0): 0.97x espresso, 0.93x lungo.
  The policy is a net win from knapsack interdiction (0.76x) and
  multidimensional knapsack interdiction (lungo 0.76x) and costs 5-6 % on
  pure-integer general bilevel (1.05-1.06x total, 1.09-1.11x B&B). The pure-integer
  policy-cost study (2026-10-24,
  one-knob reverts on both engines, seeds 0-4) attributes that loss to one
  instance: on the native engine the PADM tick floor
  (its ticks-per-nonzero setting) makes the root PADM abort on
  nursesched-sprint02_0_100 at seed 0 (85 s and 1375 nodes against 5.4 s and
  1 node), and the effect reverses at seed 4. Without that instance the
  policy is neutral on the native engine (1.002 total) and a win on
  Beers LP; the λ-cleanup non-candidate weight is a seed-validated win on
  pure-integer (air04 1.8-2.4x worse without it). The probe-gate knobs do
  nothing on the native engine. The clique interdiction difference is
  per-seed noise on the one instance with a tree. All 11 defaults stay.
- **Policy only on Beers LP** (B / L1): 0.94x espresso, 0.88x lungo. The
  policy helps more on the new engine than on the native one; the extra
  λ-cleanup and probe work it schedules is cheaper there.
- **Engine at today's default policy** (B / A): 0.835x espresso, 0.825x lungo
  total; 0.839x / 0.850x B&B. Node throughput on the time-limited instances
  is 1.71x / 1.76x and the median gap at the limit drops on both families.
  B solves one more espresso instance and three more lungo instances than A.
- **Whole feature against the integration** (B / L0): 0.81x espresso, 0.76x
  lungo total.

**Historical numbers are not comparable.** The figures in `STATE.md` and in
earlier reports were measured on earlier revisions:

- `9dfb38f8b` and `b51999777`: espresso 0.91x, lungo 0.95x;
- `a5029c652`, `b2a2a57c7` and `efe0803e9`: ON/OFF total about 0.83 espresso
  and 0.85 lungo.

The last three were measured against a native (OFF) arm that was not the
pure native solver (the probe-route bug fixed in `27bb8cd58`). None of them
includes the reconciliation with `237ecd43d`, the PADM measure, the
refined-ray proof rule, the literature perturbation (about 1.06x on A3's
panel) or the branching-strategy and interface refactors. This section
supersedes them for any statement about the audited branch.
