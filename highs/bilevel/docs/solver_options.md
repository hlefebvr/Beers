# HBS solver options and environment hooks

Maintained reference for every CLI option and environment variable of
`highs_bilevel_solver` and the HiGHS fork.  **Keep this list updated**: any
new flag, env var, or bitmask bit lands here in the same commit that
introduces it.

## `highs_bilevel_solver` CLI

Usage: `highs_bilevel_solver -i <instance> [options]`

| Flag | Long form | Default | Meaning |
|---|---|---|---|
| `-i <path>` | `--instance` | (required) | Instance path without file extension (`.mps.gz` + `.aux`) |
| `-t <secs>` | `--time-limit` | 3600 | Time limit in seconds |
| `-r <mode>` | `--relaxation` | `lp-lp` | Relaxation mode: `lp-lp` or `mip-lp` |
| `-b <rule>` | `--branching-rule` | `max-product` | Complementarity branching rule: `max-product` (default; score = `\|s\|·\|λ\|`, the complementarity residual), `pseudocost`, `probe` (probe-seeded pseudocost), `maxminviolation` (argmax over pairs of `min(\|s\|,\|λ\|)`). **Documented negatives (2026-07-08):** `pseudocost`, `probe`, and `maxminviolation` all measured *worse* than `max-product` on the interdiction/general family (e.g. general20-20-10-20-20-4: 1172 nodes for max-product vs 14k pseudocost / 98k probe / 122k maxminviolation; ~parity on bmilplib). The product rule is the complementarity residual and discriminates finely; `maxminviolation` discards magnitude and ties coarsely, `pseudocost` (seeded or not) is a poorly-matched signal for complementarity. `probe` requires `HIGHS_COMPL_PROBE` bit 2; its seed store is built only when selected. Kept as opt-in knobs; `max-product` stays the default |
| `-R` | | off | Add linearized SD cut + initial McCormick overestimators. Cost/strength ladder: `-R -I` trivial bounds only (λ⁻=0, no OE2; 1 bound-LP/row), `-R -F` LP-computed λ⁻ (2/row), plain `-R` all four bounds (4/row). 2026-07-04/05 verdict (post warm-LP fixes): the cuts are STRONG at the root on general* (−455.8→−272.2 alone; −222→−3.86 with root ICs — real synergy) and inert on bmilplib/xuLarge/KNP, but EVERY end-to-end configuration loses to the default — full stack +R 95 vs 104 solved, minimal stack +R 67 vs 86, -C both +R 83, -C root +R 67 (0/19 on the interdiction wins: node ICs are irreplaceable). Cause: the dense lin_sd row + z-block tax every ms-scale node LP; bound strength is not the binding constraint in HBS (unlike CPLEX SOS1-KKT, where these VIs shine). Exception: the general20-30-10-* subfamily runs 2-7x faster under -C both -R — portfolio option, not a default |
| `-I` | | off | Use the trivial initial λ bounds (λ⁻=0, λ⁺=∞) instead of solving bound LPs; disables the second overestimators (vacuous at λ⁺=∞) |
| `-F` | | off | First McCormick overestimators only |
| `-N` | `--no-cuts` | off | Disable complementarity cuts entirely |
| `-C <mode>` | `--cut-mode` | `node` | Complementarity cut placement: `none`, `root`, `node`, `both` |
| `-j <N>` | `--threads` | 1 | Thread count for the HiGHS scheduler. `>1` enables: (a) the **background side-probe** (default on, opt out with `HIGHS_COMPL_PROBE_BACKGROUND=0`) — a fully independent side thread that runs the complementarity probe concurrently with the tree instead of the serial root probe blocking the root ~5s, (b) a **parallel root-PADM portfolio** (default on — runs N diversified PADM instances concurrently, sharing a global incumbent; each worker's improvement rounds cut against the portfolio-wide best), and (c) the **parallel MIP tree search** (opt in with `HBS_HIGHS_OPTS="parallel=on"` — NOT auto-enabled). Measured on ≤4 cores (2026-07-09): probing a modest win on large-pair instances (xuLarge600 ~230→1 node); tree search a net loss (node inflation ~6×) so it stays off; PADM portfolio finds a better root incumbent (tree-50 41→40) but is bound-limited on the hard family. `-j N` alone keeps the tree serial |
| `-V` | `--verbose` | off | Enable HiGHS log output (shows the "Complementarity presolve" kept/dropped tables per presolve round, MIP display lines) |
| `-P <mode>` | `--padm` | `improve` | PADM root heuristic: `off`, `first` (stop at first bilevel feasible point), `stationary` (run to a partial minimum), `improve` (objective-cut improvement rounds; falls back to `stationary` behaviour for nonlinear UL objectives) |
| `-Q <v>` | `--padm-penalty` | 0 (auto) | Initial PADM penalty parameter; 0 = scale-aware default (`64 * max(1,‖cu,du‖∞) / max(1,‖dl‖∞)`) |
| `-s <x>` | `--mip-solver` | ignored | Accepted for test-script compatibility (backend is always HiGHS) |

## `HBS_*` environment variables (solver wrapper, `incl/highs_bilevel/`)

| Variable | Values | Meaning |
|---|---|---|
| `HBS_PRESOLVE` | HiGHS presolve string (`off`, ...) | Forwarded to the HiGHS `presolve` option |
| `HBS_HIGHS_OPTS` | `opt=value,opt=value` | Sets arbitrary HiGHS options (e.g. `mip_allow_restart=false`) |
| `HBS_MIP_TIMING` | analysis-level bitmask (min 128) | HiGHS analysis clocks; 128 = MIP timing, 8 = solver time, 32 = NLA time |
| `HBS_NODE_PROFILE` | set/unset | Per-node cost breakdown to stdout at cleanup: entry FBBT propagation vs node LP resolve (ms/node, prop/lp ratio), propagation yield (bound-changes/node, % of nodes it prunes pre-LP), and the complementarity-propagate share of that. Serial only. Measured finding (2026-07-08, do not re-propose trimming): on xuLarge the entry propagation is 2–16 ms/node (up to 69% of the LP) with ~0 direct pruning yield, but an A/B skipping it is neutral-to-harmful (xuLarge600 269 vs 183 nodes) — its value is LP-relaxation tightening, not pruning, and it pays for itself. The node LP solve dominates (14–24 ms/node on xuLarge, ~0.3 ms on small general) |
| `HBS_LOAD_SOL` | file path | Load a solution (one value per line, first `NumVars` used) as a MIP start. Known gap: start acceptance can miss ROW-pair complementarity violations |
| `HBS_WRITE_SOL` | file path | Dump the full KKT-space solution (17-digit precision) after the solve |
| `HBS_WRITE_MODEL` | file path | Write the KKT model (MPS) before solving |
| `HBS_WRITE_PAIRS` | file path | Companion dump to `HBS_WRITE_MODEL`: the registered complementarity pairs in the written model's index space (`C <col_s> <col_λ>` / `R <row> <col_λ>` lines), for offline cut prototyping (`scripts/cglp_root_prototype.py`) |
| `HBS_COMPL_BREAKDOWN` | set/unset | Print the complementarity pair breakdown (row-based / var-lb / var-ub, no-slack drop-ins) |
| `HBS_VERIFY` | set/unset | Verbose complementarity violation report of the final solution |
| `HBS_SLATER` | `1` / `apply` / `row` | Slater-type dual bounds: `1` report only, `apply` tighten dual ubs, `row` also add the aggregate certificate row |
| `HBS_SLATER_ALPHA` | float | Box fallback value for the Slater LP |
| `HBS_SLATER_EXISTS` | set/unset | Assume a Slater point exists (skip the existence check) |
| `HBS_SLATER_RELAX` | float | Relaxation factor for Slater bound application |
| `HBS_PADM` | `off`/`first`/`stationary`/`improve` | Override the PADM root heuristic mode (same values as `--padm`) |
| `HBS_PADM_PENALTY` | float | Override the initial PADM penalty parameter (same as `--padm-penalty`) |
| `HBS_PADM_IPM` | `0`/`1`, default 0 | Barrier (with crossover) for each PADM model's first cold solve. Benchmarked SLOWER than cold primal simplex on xuLarge/bmilplib -- kept as a knob for other families |
| `HBS_PADM_SEED` | `primal` (default) / `dual` | Which root-point block seeds the ADM: `primal` seeds (x, y) and opens with the 2nd problem (exact LL duals for the root x first -- how standalone PADM opens; converges in fewer ADM iterations); `dual` seeds the duals and opens with the 1st problem |
| `HBS_PADM_LOCAL` | `0`/`1`/`2`, default 0 | Localize the improvement rounds. `1` = box trust region around the incumbent's x (radius 0.1 relative, expanded x10 twice then dropped on infeasibility); `2` = fix the incumbent's decisive complementarity pattern (slack row / interior var -> dual := 0 in the 2nd model; positive dual -> row sense '=' / var pinned to bound in the 1st model; near-degenerate pairs stay free; dropped on infeasibility of either model). The eps-certificate only fires once every restriction is gone. Sweep (primal seed, TL 180): both beat plain by ~5-10% wall time, box vs pattern within noise -- decide on a full-set benchmark |
| `HBS_PADM_PORTFOLIO` | `0`/`1`, default 1 (ON) | Parallel root-PADM portfolio: with `-j N` (N>1) run N diversified PADM instances concurrently (default / flip-seed / ipm-init / box-TR), sharing a global incumbent whose value drives every worker's improvement-round objective cut. Keep-best, one consolidated `[padm-root] portfolio(N)` line. `=0` reverts to the single-instance root PADM. Engages only with N>1; reported in the `[parallel]` summary. Node-level PADM stays single-config regardless. Correct (optima match serial); a root-incumbent-quality feature, not a solve-time lever on the bound-limited family |
| `HBS_PADM_NODE` | int, default 50 | Node-level PADM: re-run on the persistent instance from the LP point the fork publishes every K-th evaluated open node (0 = root only). Budgets: cumulative pool of 5% of the B&B time limit, 20-iteration cap per run, exponential backoff (x2, max 64) after two consecutive non-improving runs. The objective cut is pinned to the incumbent so every accepted point improves. Full-set sweep 2026-07-04 (`scripts/results/padm_sweep/`, 6 configs x 95 mixed-integer instances, TL 180): defaults confirmed -- xuLarge solved 33/59 (off) -> 57/59 (root PADM) -> 58/59 (node PADM), sgm-time 86s -> 55s -> 52s; depth gate and node-pattern within noise, each losing 2 TL-edge solves; node PADM with root improvement rounds OFF (root mode first/stationary) drops to 55/59 despite ~60% more node-run improvements -- node runs cannot act before their first cadence point, so the early tree pays for the weaker root cutoff (1.45% vs 0.69% mean gap) |
| `HBS_PADM_NODE_DEPTH` | int, default 0 | Minimum node depth for the node-level PADM cadence: shallower nodes neither fire nor advance the node counter (their LP points sit close to the root point and make poor re-seeds). 0 = no depth gate |
| `HBS_PADM_NODE_PATTERN` | `0`/`1`, default 0 | Node runs additionally fix the node point's decisive complementarity pattern -- stronger than the branching decisions alone, since the node vertex has also decided many unbranched pairs; default is cut-only. Node restrictions are NEVER recovered: a fixed subtree can be bilevel infeasible, which PADM cannot prove -- a restricted-infeasible run returns immediately instead of burning penalty ramps |
| `HBS_PADM_DEBUG` | set/unset | One line per node-origin user-solution query (published point size) |
| `HBS_FJ` | `0`/`1`, default 1 | Pair-aware Feasibility Jump root heuristic (`bilevel_fj.hpp`): sigma-pattern generator over the KKT model's complementarity pairs (pull-based, exact event-sweep 1-D jumps, GLS weight bumps, polish via the rounding sigma-decode). Serial (j=1): runs seeded at the best prior candidate with the objective cutoff armed. j>=2: runs as a bus lane from root-phase start, unseeded, adopting/publishing incumbents through the shared bus. Requires the rounding heuristic (`HBS_ROUND`) |
| `HBS_FJ_SECS` | float, default 2 | fj-root time cap (adaptive stall exit usually leaves earlier) |
| `HBS_FJ_STALL_SECS` | float, default 0.5 | Walk stall exit: leave a walk when no NEW sigma pattern appears for this long; a walk that stalls without any new sigma ends the run |
| `HBS_FJ_WALK_SECS` | float, default cap/4 | Per-walk cap: restart with a fresh RNG seed even while progressing (trajectory diversity is load-bearing for quality) |
| `HBS_FJ_PAR` | `0`/`1`, default 1 | `0` forces the sequential lane topology at j>=2 (no FJ bus lane; bursts become active instead) |
| `HBS_FJ_BURST` | `0`/`1`, default 1 | Option B, restructured 2026-07-16: the burst->PADM ladder on the serial path fires ONLY off an fj-root HIT. fj-root (a pre-B component, seeded at the best candidate with cutoff + stall exit) plays the role of the first burst, so a dry fj-root leaves pre-B behavior bit-for-bit — the former standalone first burst, whose dry runs taxed every easy instance ~0.5 s (+18% sgm total time) and whose nothing-to-gain dual-bound gate proved vacuous (the root bound is still unlifted when heuristics fire: 0 on interdiction/KNP), is gone. On a hit the ladder alternates: warm PADM re-solve from the FJ point under the tighter objective cut (ms-scale on the persistent bases; B+ per-pair penalty weights applied per `HBS_PADM_PW`), then a further burst from the improved basin, until either side is dry. At j>=2 the FJ bus lane is the offloaded continuous form of the same coupling |
| `HBS_FJ_BURST_FRAC` | float, default 0.02 | Root-time tax cap for the ladder's bursts: cumulative burst wall time must stay under this fraction of the remaining B&B time, so bursts only run where they are effectively free (long TLs). Replicates at TL 45: 3 s bursts improved root incumbents 13/2/9 vs pre-B (sign p~0.007) but finals were a wash — the tree search losing 7-25% of its time washed the gains out. The warm p2 re-solves are not gated (ms-scale). `<= 0` disables the gate |
| `HBS_FJ_BURST_SECS` | float, default 0.5 | Per-burst time budget; clamped into PADM's remaining root time budget (time_cap = 0.1 x TL), floor 0.25 s -- a configured burst larger than the leftover shrinks instead of silently skipping. Sweep 2026-07-16: 0.5 s bursts are too short to hit on the tree/rndgraph stuck families (FJ needs ~2-3 s there); dry bursts cost their budget (+18% sgm total time on easy instances) |
| `HBS_FJ_BURST_MAX` | int, default 4 | Max burst->re-solve rounds per root run |
| `HBS_FJ_SEED` | int, default 0 | Shifts the FJ walk-RNG base seed (x1000003). For replicate studies: FJ outcomes are otherwise only perturbed by wall-clock jitter |
| `HBS_FJ_DEBUG` | set/unset | Per-run FJ statistics + `[padm-pw]` weight-handoff lines (stderr) |
| `HBS_FJ_CHECK` | set/unset | Cross-validate every event-sweep jump against brute-force evaluation (slow; 0 mismatches expected) |
| `HBS_PADM_PW` | `0`/`1`, default 1 | B+: per-pair PADM penalty weights from FJ. When an FJ burst (serial path, `HBS_FJ_BURST`) hits, FJ's cumulative GLS pair-bump counts (how often each complementarity pair was violated at a local minimum) become per-pair penalty weights for the PADM re-solves: the strong-duality gap is expanded into its complementarity products `sum_i w_i lambda_i s_i` (a new weighted penalty mode in `PadmReformulation` -- both blocks stay LPs, warm simplex preserved; the uniform code path is untouched when no weights are set, and `w == 1` is mathematically equivalent to it). Bilevel feasibility is still decided by the TRUE unweighted gap; equality-row duals get zero weighted-objective coefficients and slacks are clamped at 0 so tolerance residuals cannot open unbounded rays. Weights normalize to mean ~1 and are cleared after the burst loop (node PADM stays uniform). `=0` restores plain option-B bursts |
| `HBS_PADM_PW_CAP` | float, default 10 | Clamp for the per-pair weights: `w_i in [1/cap, cap]` around the mean-normalized bump ratio |
| `HBS_PRODUCT_PROP` | `0`/`1`, default 0 | With `-R`: register the product links `z_p = lambda_p * (C_p x)` with HiGHS for node-local interval-product tightening of the z bounds (`HighsDomain::propagateProductTriples`; fork gate `HIGHS_PRODUCT_PROP`). Forces presolve off and restarts disabled (no index remap). MEASURED NO EFFECT on the tied-at-0 tree/rndgraph interdiction family (controlled A/B at TL 60: bounds identical within noise) -- the global dual bound is pinned by the weakest SHALLOW open node, where local products have not shrunk; deep-node tightening cannot lift it. Kept as an opt-in building block |
| `HBS_VI_TIMING` | set/unset | Per-LP wall time of the -R overestimator bound solves (count + cumulative, stderr) |
| `HBS_VF_CUTS` | REMOVED | Value-function (dual Benders) root cuts: implemented and measured in commit 0f04c7f, then removed -- the cut family NEVER fires (at every HPR optimum dl'y < phi(x): conflicting-objective bilevel relaxations cheat on the CONCAVE side of the value function, which linear (x,y)-cuts cannot validly express; that nonconvexity is what complementarity branching enumerates). Do not re-propose |
| `HBS_STRATCUTS` | `0`/`1`, default 1 | Family-structural strategy-value root cuts (`incl/highs_bilevel/strategy_cuts.hpp`) for the consensus-interdiction (KNP `tree-*`) structure: edge rows `a_i - a_j - x_g <= 0`, cap rows `a_v + y_p <= 1`, one unit gate budget row, follower owning `a` (positive MAX-convention weights) and the gates (weight 0). The HPR bound is 0 there because every row only upper-bounds `a`; LL optimality yields linear value-function minorants: for disjoint regions (one-boundary-edge subtrees at 1 gate, whole forest components at 0), `sum w_v a_v >= sum_i W(R_i)(1 - y(R_i))` at every bilevel-feasible point. Exact separation by tree DP + component knapsack (no LPs); Kelley closure on a fresh HPR LP at the root, every cut added to the B&B model. Strict structural detection, O(nnz) no-op elsewhere (verified silent on interdiction/general/T families). Root bounds 0 -> 17.9-19.8 on tree-50 (first technique to move this family off 0: CGLP closure, level-1 RLT, SD/McCormick, Slater all measured exactly 0) |
| `HBS_AUTO_R` | 0/1/2/3, default 0 (OFF) | Auto-SD probe (opt-in; skipped when `-R` is given): measure the SD block's root-LP lift on a plain-LP side copy; above `HBS_AUTO_R_LIFT` enable root intersection cuts and (1) seed the projected z-free SD cut, (2) add the full static `-R` block, or (3) lazy scaffold (lin_sd + z + product links; McCormick facets separated on demand — see `HIGHS_PRODUCT_CUTS`). Mode 3 underperforms 2 (live interval Cix bounds are far looser than static LP-computed ones → weak, churning cuts); kept as opt-in + documented negative. Default OFF by A/B measurement (2026-07-05): mode 1 lost 105 vs 107 / +51% time; mode 2 tied on solved but +53% time, 4 losses/1 win — fires reliably only on general20-30-10-* and probe overhead + xuLarge mis-fires sink the aggregate |
| `HBS_AUTO_R_LIFT` | float, default 0.75 | Probe threshold: relative root-bound lift (vs `max(1, abs(bound))`) to fire. general20-30-10-* fire at 0.82–0.95; general30-30-10 (0.40), general20-20-10 (0.16), bmilplib/xuLarge (~0) stay below |
| `HBS_AUTO_R_LOG` | set/unset | Probe diagnostics (side-LP bounds, seeded-cut size) on stderr; the one-line lift verdict always prints |
| `HIGHS_PRODUCT_CUTS` | 0/1, default 1 | Fork: enable the lazy McCormick product-link separator (active only when product links are registered, i.e. auto-SD mode 3 or `HBS_PRODUCT_PROP`) |
| `HIGHS_PRODUCT_CUT_DYN` | float, default 1e8 | Fork: reject a McCormick facet whose coefficient dynamism (max/min) exceeds this |
| `HBS_SEEDED_CUTS_LOG` | set/unset | Fork-side: pooled/dropped counts of the seeded-cut presolve mapping |
| `HBS_LAZY_SD` | int, default 1 (ON) | z-free lazy strong-duality cuts: install a projected-cut template (base form + per-link data, no z columns / lin_sd row / product links) and separate McCormick facets on demand via the fork's HighsSdProjectedCuts (`HIGHS_SD_PROJ_CUTS`, `HIGHS_SD_PROJ_NODE`, `HIGHS_SD_PROJ_DYN`, `HIGHS_SD_DRYOUT`). Default (=1/=4) is the MAPPED template: pushed through the affine postsolve map every presolve round, presolve+restarts stay ON. A/B modes: =2 root-Kelley (cuts as model rows, no in-tree re-derivation), =3 row-carried template (protected carrier rows, presolve fill-in), =5 legacy column-list (presolve off), =0 OFF. The old "presolve forced off" negative applied to the legacy mode only |
| `HIGHS_SD_DRYOUT` | int, default 12 | Fork: stop SD separation for the rest of the solve after this many cuts without a dual-bound improvement (any improvement re-arms) |
| `HIGHS_SD_REFINE` / `HIGHS_SD_REFINE_K` / `HIGHS_SD_REFINE_ITERS` | 0/1 default 1; int 32; int 2000 | Fork: gap-triggered dynamic bound refinement — when the true bilinear SD gap is violated but the box-bound cut is slack, solve warm-started bound LPs in McCormick-slack order (budget `_K` per call, simplex cap `_ITERS`). The row-channel corner chain per link: max Cix → min lambda (OE2 levers) → max lambda → min Cix (the OE1 pair; a finite lambda ub also arms the pair channel) |
| `HIGHS_SD_COL_CHANNEL` / `HIGHS_SD_PAIR_CHANNEL` | 0/1, default 1 | Fork: the second and third SD slicings, each a separate aggregated cut per call. Column channel: per leader column, u=x_j, expr=C_.j'lambda (bites via dual-form OBBT). Pair channel: per C nonzero, u=lambda_i, expr=C_ij*x_j — no bound LPs, boxes from the live domain; inert without a finite lambda ub, so it bites at nodes (branching fixes lambda_i=0) and after the uUb corner lands |
| `HIGHS_SD_OBBT_PUSH` | 0/1, default 1 | Fork: push each completed refine LP's bound into the cut pool as a globally valid fact (propagate=true): lambda bounds as single-column cuts, expr bounds as linear rows. Not counted against the SD dry-out |
| `HIGHS_SD_REFINE_BG` / `HIGHS_SD_REFINE_BG_MAX` | 0/1 default 1; int 32 | Fork: background prefetch — slack-ranked links beyond the synchronous refine budget are queued to a worker thread in the bilevel wrapper's refiner; results land in the shared persistence arrays for later separation calls |
| `HIGHS_SD_LOCAL_OBBT` | 0/1, default 0 (OFF) | Fork, experimental: at nodes, once a link's four global corner LPs are exhausted and the gap is still violated, re-solve min lambda_k with the NODE's lambda boxes imposed on the dual block (captures stationarity coupling from branching-fixed lambdas). Subtree-valid: feeds the local cut only, never persisted, re-fires per call within the refine budget |
| `HIGHS_SD_COMPL_CANDS` | 0/1, default 0 (OFF) | Fork: complementarity-substituted McCormick candidates (z_i = b_i*lambda_i - lambda_i*(D_i y) at bilevel-feasible points). **Documented negative**: cuts off the known optimum on miblp_20_20_50_0110_15_5 (row-pair reformulation); root cause open |
| `HIGHS_SD_PROVISIONAL` | 0/1, default 1 | Fork: provisional-root acceptance — root SD cuts are kept only if the next resolved root LP shows an objective lift; bound-neutral cuts (violated but cutting a degenerate alternate optimum: measured, ONE such cut inflates the tree 4-5x on assignment interdiction) are RETRACTED from pool and LP before any tree is built. Two retraction strikes latch root SD separation off; any strike also stops node SD separation (root-slack instances like hp1/K5030 never derive a root cut, so their productive node cuts cannot be affected). If the root loop ends before the verdict, the first node call judges against the global dual bound. Purely bound-response-driven — no instance/family knowledge. `[sd-provisional]` decision trace + `retracted` counter under `HIGHS_SD_PROJ_STATS` |
| `HBS_BENCH_SNAP` | dir path | `scripts/bench_simplex.py`: snapshot dir for binary+lib during benchmarks |

### PADM root heuristic

With `--padm` ≠ `off` (LP-LP mode only), the solver registers a HiGHS
user-solution callback. At the end of root-node evaluation
(`kExternalMipSolutionQueryOriginEvaluateRootNode4`) the fork publishes the
root LP point postsolved to the original KKT space; the callback warm-starts
PADM from its dual block (`warmstart_2nd`, skipping PADM's cold initial
solve and its HPR bound solve), runs it with a capped budget (10% of the
B&B time limit, 200 ADM iterations), and hands a bilevel feasible point
back as the first incumbent. The (x, y) and dual blocks map 1:1 between
the PADM models and the KKT model; explicit slack columns and `-R`'s `z`
auxiliaries are reconstructed from their defining rows. The in-tree PADM
runs with `strong_duality_error_tol = 1e-8` since `addIncumbent` tests each
pair side against the MIP feasibility tolerance and (with `-R`) the
`lin_sd` row absorbs the full strong-duality error of the injected point.
Caveat: `HBS_SLATER=apply` tightens dual column bounds as a model
restriction ("some optimal dual complies"); a PADM dual may violate them,
in which case the injection is safely rejected by the feasibility check.

## `HIGHS_*` / `HBS_*` environment variables (fork, `incl/highs_bilevel/highs/`)

All are cached on first read (one value per process).

### Reduced-cost tightening (`mip/HighsMipSolverData.cpp`)

| Variable | Values | Meaning |
|---|---|---|
| `HIGHS_COMPL_REDCOST` | bitmask, default 3 | Cutoff-driven reduced-cost bound tightening for pair members. Bit 0 = root replay (global bounds, replayed on each new incumbent), bit 1 = node-level (local domain), bit 2 = also accept *weak* inf→finite flips (rejected by default — they cost ~10ms/node dense propagation for no pruning), bit 3 = degenerate-duals pass on the root LP before the snapshot. `0` = off |
| `HIGHS_COMPL_REDCOST_LOG` | `1` | One line per triggering call (root/node, count, gap) + root snapshot max pair reduced cost + probe summaries. Costs node throughput — off for benchmarks |

### Cutoff-driven pair probing (`mip/HighsMipSolverData.cpp`)

| Variable | Values | Meaning |
|---|---|---|
| `HIGHS_COMPL_PROBE` | bitmask, default 7 | Probing on complementarity pairs against the cutoff, on a private domain copy under temporarily applied unfiltered reduced-cost caps: force one side, propagate, optionally re-solve a private LP copy (seeded from the root LP with its cuts) with the cutoff as objective limit; a refuted side applies the opposite side globally. Bit 0 = column-pair decisions, bit 1 = row-pin decisions (applied only while the tree is empty — mid-search global row pins degrade cascade-heavy instances catastrophically), bit 2 = LP-backed probes, bit 3 = also probe on incumbent improvements mid-search (opt-in), bit 4 = allow row pins mid-search (safe since the dual-proof guard baselines on the global domain; effect is instance-dependent tree-steering). `0` = off. LP-backed probing gives CPLEX-parity root closure on interKP (1 node with optimal start; N+1 nodes otherwise). Default 7 confirmed by the 2026-07-03 sweeps over benchmark-interdiction at TL 60s (`scripts/results/probe_sweep/`, post-guard-fix run): 39/69 solved vs 37 off (newly closes K5030W12.KNP and interdiction55-9), ~11% faster on the commonly solved set, 6/10 discriminating bound races won (loses interdiction40-9, 45-8, K5030W07 to root-pin tree-steering). Modes 15/31 solve fewer or run slower — both stay opt-in. Re-sweep 2026-07-05 on top of the PADM defaults (`scripts/results/probe_padm_sweep/`): every mode now solves 49/69 (up from 37-39 pre-PADM; the 20 remaining are the bound-tied-at-0 tree/rndgraph family, which probing cannot touch -- with the bound at 0 the cutoff refutes nothing), probe7 remains fastest (sgm 4.16s, nodes 1242 -> 548 vs probe0); bits 3/4 no longer hurt but still do not pay, solved sets identical |
| `HIGHS_COMPL_PROBE_TIME` | seconds, default 5 | Cumulative wall-clock budget for all probe passes of a run |
| `HIGHS_COMPL_PROBE_BACKGROUND` | 0/1, default on for `-j N` (N>1) | Background side-probe: a fully independent side thread (its own thread-local HiGHS scheduler) runs the *same* `probePass` as the serial root probe against a private root-domain + LP-copy snapshot under the latest incumbent cutoff, re-arming whenever the tree tightens the cutoff. Globally-valid fixings are queued and applied by the main thread at the sync barrier (the sole domain writer). Owns complementarity probing when on, so the serial root probe is skipped — the tree starts immediately instead of the root blocking ~5s. Trade-off vs serial: gap-optimal (within `mip_rel_gap`), not the exact optimum the serial root fixings steer onto; faster than serial-on+bg on every measured instance, beats `-j 1` on ~half (eil33 17→9 s). **Needs `-j N` with N>1** (needs a spare thread). Set `0` to force the blocking serial probe back on |
| `HIGHS_COMPL_PROBE_SERIAL` | 0/1, default 0 | Force the blocking serial root probe back on even when the background side-probe would otherwise own probing (`-j N`, N>1). Its root fixings also steer the search onto the exact optimum. Off by default |
| `HIGHS_COMPL_PROBE_STALL_FRAC` / `_MIN` | fraction (default 0.02) / count (default 80) | Yield-stall cutoff for a probe pass (shared by the serial root probe and the side-probe): stop the pass once the number of pairs probed since the last recorded decision reaches `max(_MIN, _FRAC × total_pairs)`. A yield metric (not a time budget), so it ends the dead tail of a pass that stopped finding reductions. `_FRAC ≤ 0` disables |
| `HIGHS_COMPL_PROBE_MIN_FOLLOWUP` | seconds, default `max(1, TIME/5)` | Floor on the per-pass serial-probe budget for post-restart passes (the first pass gets the full `HIGHS_COMPL_PROBE_TIME`; later passes get what remains of the cumulative limit, floored here so the load-bearing post-restart pass still runs) |

### Complementarity propagation (`mip/HighsDomain.cpp`)

| Variable | Values | Meaning |
|---|---|---|
| `HIGHS_COMPL_PROP` | bitmask, default 5 | Pair propagation rules: 1 = primal positive → dual 0, 2 = slack positive → dual 0, 4 = dual positive → pin row active. Pairwise masks (3, 5, 6) are sound with scale-aware margins; mask 7 not recommended (churns on general20-20-10-20-20-4) |
| `HIGHS_COMPL_PROP_VERBOSE` | set/unset | Propagation call/change counters (sampled) |

### Complementarity cuts (`mip/HighsComplementarityCuts.cpp`)

| Variable | Values | Meaning |
|---|---|---|
| `HIGHS_COMPL_DYN` | float, default 1e7 | Reject cuts with coefficient dynamism (max/min ratio) above this |
| `HIGHS_COMPL_PAR` | float, default 0.9 | Reject node-cut candidates with cosine similarity to an accepted cut above this (>1 disables) |
| `HIGHS_COMPL_TILT` | float, default 0.5 | Tilt fraction α for the s-side bound tilt (0 disables) |
| `HIGHS_COMPL_TILT_L` | float, default 0.5 | Candidate fraction for the λ-bound (β) tilt; best-of-both is kept (0 disables) |
| `HIGHS_COMPL_CAND_MULT` | int, default 1 | Node-cut candidate pool = this multiple of the cut limit (expanding explodes the tree — keep 1) |
| `HIGHS_COMPL_GLOBALIZE` | 0/1/2, default 2 | Shifted-apex globalization of node cuts: derive a globally valid variant of each node cut (same basis, apex moved to globally valid bounds) and add it to the global cut pool. 1 pools every built variant; 2 pools only variants of node cuts accepted by the selection (keeps pooling aligned with most-violated-pair targeting) |
| `HIGHS_COMPL_GLOBALIZE_MINREL` | float, default 0.5 | Mode-2 quality gate: pool the global variant only if its efficacy score is at least this fraction of the local cut's (a far-shifted apex leaves a weak cut) |
| `HIGHS_COMPL_GLOBALIZE_MAXDEAD` | float, default 0.2 | Adaptive regime decision: cuts built during the first 50 attempts are buffered, not pooled; if more than this fraction of attempts died at the margin check, globalization is disabled for the search phase and the buffer discarded (marks families — e.g. general* interdiction — where local cones don't transfer; pooling there replaces bound-improving branching with bound-neutral churn), else the buffer flushes and pooling goes direct |
| `HIGHS_COMPL_BPC` | 0/1, default 1 | Bound-product cuts s/s̄ + λ/λ̄ ≤ 1 for violated pairs whose BOTH sides carry finite globally valid upper bounds (dynamic: redcost tightening flips λ bounds finite on incumbents; Slater provides them statically). Row pairs expand the residual through the row. Re-emitted per pair only on >1% bound improvement. Pooling follows the globalization regime decision (buffered while probing, dropped when disabled — the ungated variant re-created the general* churn with 2 fresh TLs); with `HIGHS_COMPL_GLOBALIZE=0` pools directly |
| `HIGHS_COMPL_GLOBAL_STATS` | set/unset | Exit-time one-liner with globalization outcome counts (attempts / pooled / margin-dead / build-dead / score-dead / bpc) |
| `HIGHS_COMPL_ANALYTICS` | set/unset | One-shot pair/bound analytics at the first separation call |
| `HIGHS_COMPL_CUT_CHECK_SOL` | file path | Reference solution for cut-validity checks (each cut is tested against it; violations by global/root cuts are only flagged VIOLATED when the reference still lies inside the current global domain, else reported as excluded-by-domain) |

### Other fork hooks

| Variable | Values | Meaning |
|---|---|---|
| `HBS_BNB_TRACE` | set/unset | Node-by-node B&B trace (`mip/HighsSearch.cpp`) |
| `HBS_PRESOLVE_TIMING` | set/unset | Per-rule presolve timing to stderr after each `HPresolve::presolve` (`presolve/HPresolve.cpp`) |
| `HBS_PROBING_TRACE` | set/unset | Presolve probing trace (`presolve/HPresolve.cpp`) |
| `HIGHS_MIP_LP_NO_SCALING` | set/unset | (A/B experiment) skip the O(nnz) scale/unscale round-trip on node LP solves |
| `HIGHS_USERSOL_NODE_FREQ` | int, default 0 | Publish the node LP point (postsolved to the original space) to the user-solution callback at every K-th evaluated open node, via the fork-added `kExternalMipSolutionQueryOriginDive` origin fired from `HighsSearch::dive`. Set automatically by `setup_padm_root_heuristic` from `HBS_PADM_NODE` |
| `HIGHS_USERSOL_MIN_DEPTH` | int, default 0 | Depth gate for the node cadence: nodes shallower than this neither publish nor advance the counter. Set automatically from `HBS_PADM_NODE_DEPTH` |

## `PADM_*` environment variables (`incl/padm_heuristic/`)

| Variable | Values | Meaning |
|---|---|---|
| `PADM_DUAL_RESOLVE` | set/unset | Use dual simplex for warm re-solves (default: primal from warm basis) |
| `PADM_IPM_INIT` | set/unset | Barrier for the cold initial solves; warm re-solves stay simplex |
| `PADM_SOLVER_LOG` | set/unset | Enable solver logging in the PADM sub-solves |
| `PADM_LOCAL` | `0`/`1`/`2`, default 0 | `padm_heuristic` binary: localize the objective-cut improvement rounds (same semantics as `HBS_PADM_LOCAL`). Standalone benchmark (xuLarge600/800/1000 + bmilplib): no benefit -- pattern is trajectory-identical to plain, box mildly hurts quality on 2/5; the localizations only pay off inside the B&B |
