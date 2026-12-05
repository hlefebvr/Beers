# Upstream ports

Beers is a hard fork of HiGHS 1.15.1 since 2026-11-30 (owner decision in #158). Upstream
releases are no longer merged. An upstream change that Beers wants is ported on its own: one
upstream pull request (or one tightly coupled group) per Beers pull request, each with its own
measurement. Ports of HiGHS 1.16 land on the collection branch `feat/upstream-1.16-ports`
(#210) through their own pull requests, and reach `develop` together after an acceptance
campaign.

Ports are rewritten against the fork's sources, not cherry-picked, so git cannot tell which
upstream changes were looked at or why one was left out. This file records that.
[`UPSTREAM_DIFF.md`](UPSTREAM_DIFF.md) describes the fork's base and its own changes.

## Examined range

| | |
|---|---|
| **Base** | `04024d701`, ERGO-Code/HiGHS v1.15.1 (merge of upstream #3127) |
| **Examined up to** | `v1.16.0` (`f3f113d230`, merge of upstream #3608), examined 2026-11-30 |

To triage a later upstream release, fetch its tag and list what is new since the examined
commit:

```bash
git log --oneline --merges v1.16.0..<new tag>   # upstream's merged pull requests
git diff M^1 M                                  # one pull request, M = its merge commit
```

The 1.16 range has 267 merged pull requests (`git log --merges v1.15.1..v1.16.0`); upstream's
`master` only records four commits for it, so use `--merges`, not `--first-parent`. Then add
one row per pull request below and move the "Examined up to" line.

## Status values

| Status | Meaning |
|---|---|
| `ported` | Ported; in this branch |
| `port` | Worth porting; not started |
| `open` | Needs a measurement before deciding |
| `present` | `develop` already has the change or its own fix of the same defect |
| `not applicable` | Changes code the fork replaced or does not build, or code that only exists in 1.16 |
| `skip` | No benefit for Beers |

"Bug on develop" says, for bug fixes, whether the defect exists on `develop` (checked by reading
`develop`'s code at the time of the survey). "Pairless" means models without complementarity
pairs: plain MIPs, bilevel models whose pairs presolve removes, and sub-MIPs; upstream's
heuristics, symmetry handling and several presolve rules run only there.

## Open items of the ports branch

Measured effects of the ports as a whole that are not decided yet. Figures are 10-seed shifted geometric means of
the total time against develop, `-t 300 -j 1`.

- **general30-20-10-20-20-7 under mip-lp** is 4.35x develop on 10 seeds (#274). The MIP presolve uses the tree's
  bound range, derives the pair primals' and pair duals' bounds, and its follow-on reductions change the first tree:
  it finds a 5-unit incumbent instead of a 3-unit one, and the root CLNS reaches the optimum only from the 3-unit
  point. With that point as a start, or with the optimal cutoff, the tree has develop's size. The generalized
  interdiction family is 1.087 with it and 0.997 without it, and solves 148 of 170 against develop's 154 (#261: 157).
  The solve deficit is not this instance (10 of 10 in every arm) but general20-30-20-20-20-8 (1 of 10 against
  develop's 7) and general30-30-30-20-20-5 (1 against 2), both at the time limit with the gap at 0.03-0.09 %; with
  the optimal cutoff from the start both solve in 0.43M-0.49M nodes, no more than with #261 (0.41M-0.77M), so the
  deficit is when the optimum is found, not the bound. Knapsack interdiction 0.948, 196 against 195 solved. The
  alternative that keeps
  the NaN range of HiGHS 1.15.1 inside presolve and propagates the strong-duality box separately is in
  `beers/docs/measured_negatives.md`.
- **lseu-0.900000 under mip-lp**, measured with the NaN range inside presolve and the strong-duality box propagated
  separately (#261), is 1.16x develop on 30 seeds (95 % interval [0.90, 1.50], 29 vs 30 solved; on
  10 seeds 1.6x, one seed at the time limit). The tree changes at the tiny-coefficients merge (#3507 with #3223) and
  again at the cut and domain validity merge (#3525 among others), while each tiny-coefficients commit alone keeps
  develop's tree; without the #3525 port it is 1.27x on 10 seeds. Within seed noise on 30 seeds; not pursued
  further.
- **weish11.dat-50 under mip-lp**, measured on the same build as lseu-0.900000 above, is 1.29x develop on 30 seeds
  ([0.86, 2.05], 30 vs 30 solved; median nodes 77k against 59k, third quartile 357k against 128k): more slow seeds
  than develop, within the interval. With the presolve-derived bounds it is 1.71x on 10 seeds, the same as with the
  separate propagation (the multidimensional-knapsack family 1.045 against 1.044). Not diagnosed further.
- **interKP-500-100-3-1 under the literature preset** is 2.06x develop: the derived upper bounds of the pair primals
  (#3525) move the root LP vertex (534 instead of 563 iterations at the same value), and the tree finds its optimum
  later on six of ten seeds. Leaving those bounds out of the LP gives 1.09x on this instance, but costs the
  knapsack-interdiction trees under lp-lp, and the interKP family under literature is 0.984 with them in against
  0.995 without.

## Pull requests, one row each

Every `port`, `open`, `present` and bug-fix row is listed here. Areas: `presolve`, `postsolve`,
`domain` (bound propagation, conflicts, cliques, implications), `cuts`, `search`, `heuristics`,
`simplex` (the built-in simplex, used only under `bilevel_simplex_solver=highs` and the
literature preset), `factor` (`HFactor`), `ipx`, `lp` (LP and model infrastructure),
`scheduler`.

| Upstream | Area | What it does | Bug on develop | Status | Fork PR | Reason |
|---|---|---|---|---|---|---|
| #2962 | presolve | New rule: remove a zero-cost continuous singleton column from a ranged row | | open | | Needs a pair guard; count where it would fire first |
| #3135 | search | Keep a feasible MIP start when presolve declares the model infeasible | yes | ported | #228 | Beers passes MIP starts (KKT MIP, PADM blocks); about 40 lines in heavily patched files |
| #3139 | presolve | Singleton-list loops cannot run past a shrinking list | no | present | | Already on develop (#166) |
| #3149 | domain | Conflict analysis keeps a bound in an explanation unless the explanation stays valid without it; extended precision in several sums | yes | ported | #218 | Invalid conflicts can cut off optimal solutions, on every model; about 60 lines of the diff matter |
| #3162 | lp | Quotes in an option error message | yes | skip | | Message text only |
| #3169 | lp | Drop tiny values before the duplicate-entry test of an input matrix | yes | skip | | User-supplied matrices only |
| #3177 | cuts | Cut transformation stops using a variable bound that was just found redundant | yes | ported | #225 | Invalid cuts possible on any model with variable bounds; about 10 lines |
| #3179 | cuts | Path-aggregation cuts use the same bound substitution for a column in every aggregated row | yes | ported | #225 | Invalid path cuts possible; about 60 lines, the fork only renamed APIs there |
| #3181 | heuristics | Repair LP retries without presolve after a solve error | partly | open | | The fork rewrote the repair LP; count failed repair solves first |
| #3182 | domain | Symmetry detection rolls back its search state when a refinement aborts | yes | ported | #228 | Corrupted state or crash in symmetry detection (pairless); 12 lines |
| #3184 | domain | Activity contributions (coefficient times bound) in double-double precision during propagation | yes | ported | #231 | Rounded products on bounds near 4e18 left errors of hundreds in recomputed activities, and propagation cut off the optimum of upstream's large-int-bounds model (Optimal 1499 instead of 9). Measured on the ports branch: inter-fire trees identical, lp-lp 0.963 and mip-lp 1.000 with 8 and 12 of the runs' trees changed (3 seeds). An earlier measurement on develop had shown mip-lp 1.15 on the instances whose trees change |
| #3185 | ipx | IPX honours the time limit while building its first basis and in LU factorisation | yes | ported | #228 | IPX runs the analytic centre and the root race; the fork never changed `highs/ipm`, clean apply |
| #3186 | lp | Scale the objective offset with user cost/bound scaling | yes | skip | | Beers does not use user scaling |
| #3192 | search | Parallel MIP redesign; in `backtrackPlunge`, no longer postpone the deepest ancestor's sibling | | ported | #206, #235 | Only the plunge hunk, for solves that never had pairs: inter-fire branch-and-bound time 0.906 of develop; the worker redesign is replaced by the fork's tree |
| #3196 | domain | Conflict analysis stops at the end of a bound-change chain instead of reading position -1 | yes | ported | #218 | Out-of-bounds read or hang; about 40 lines |
| #3202 | lp | Record solve time in run data when presolve does nothing | yes | skip | | Reporting only |
| #3208 | lp | Run data and dispatch when presolve is off | yes | skip | | Reporting; the fork rewrote the dispatch |
| #3209 | domain | Keep probing implications across restarts | | open | | Pays only on models that restart; about 400 lines |
| #3212 | presolve | Two new techniques: dual fixing inside probing, generalised dual fixing | | open | | Unsound under complementarity unless gated; superseded by #3244 |
| #3213 | search | Strong-branching budget divided by four until the third restart | | ported | #215 | Measured on develop: inter-fire branch-and-bound time 0.965 (15 instances, 3 seeds), lp-lp trees unchanged, mip-lp one tree of 55 changes (mod010, mixed over seeds); 1 line |
| #3220 | domain | Fix the last free member of an equality clique before removing the clique | yes | ported | #225 | Wrong-result bug (the equality is lost) on every model with binary equality rows; about 15 lines |
| #3223 | cuts | Drop tiny coefficients from dual proofs and cuts only when coefficient times bound is negligible; double-double in clique extraction and propagation | yes | ported | #219 | Invalid proofs and cuts on columns with huge bounds, which KKT reformulations have; about 80 lines, port with #3507 |
| #3224 | presolve | Floor three scaled presolve tolerances at machine epsilon | yes | ported | #227 | Zero tolerances on huge coefficients; 8 lines |
| #3226 | simplex | Cost perturbation of a zero-cost LP when output is off | yes | skip | | Every built-in simplex solve in Beers runs with output off, so the inconsistency never shows; measured on its own branch: literature preset neutral, 30 instances with `bilevel_simplex_solver=highs` 1.044 slower and one solve lost |
| #3228 | search | Worker destructor out of the header (Xcode 26.6) | yes | ported | #228 | Build fix for macOS; 6 lines |
| #3232 | presolve | Re-check single-equation dual fixing when a column of the row changes | yes | open | #227 | Ported, then taken out: every column change walks the column, MIP presolve of bab2 4 s to 50 s with identical reductions. A port needs upstream's follow-up 16f43574c8 (no reset when no flag is set) and a remedy for the LP presolve, which stays slow with it (bab2 root LP presolve 33 s against 1.3 s) |
| #3234 | presolve | Inequality strengthening in extended precision | yes | ported | #226 | Wrong optimum upstream; same code on develop |
| #3237 | heuristics | RENS/RINS retry checks limits in parallel workers | no | not applicable | | Needs upstream's worker loop (#3124) |
| #3241 | domain | Reduced-cost lurking bounds without stalls or overflow on huge integer bounds | yes | ported | #225 | Port with #3474 and #3481 as the 1.16 function; file untouched by the fork |
| #3244 | presolve | Dual fixing embedded in presolve probing (includes #3212) | | open | | Needs a pair gate; measure on pairless models and sub-MIPs |
| #3248 | postsolve | Negate row duals too after postsolve of a maximisation LP | yes | ported | #226 | Wrong row duals after postsolve of a max LP |
| #3250 | presolve | Parallel-row detection never lets a cut absorb a model row | no | not applicable | | Needs 1.16's appended-row layout; on develop cuts are always the last rows |
| #3252 | lp | Option error messages | yes | skip | | Message text only |
| #3255 | presolve | Fourier-Motzkin elimination of continuous columns | | open | | Pair rows and members must be excluded; low priority |
| #3260 | presolve | Simple-probing substitutions use the implied bounds that justified them | yes | ported | #226 | Invalid substitutions in MIP presolve |
| #3261 | presolve | Skip a parallel-column merge that postsolve refuses | yes | ported | #227 | The merge happens unrecorded unless debug reporting is on; 5 lines |
| #3264 | presolve | Aggregate variable-bound rows whose binaries form a clique | | open | | New reduction; needs a pair gate and a count of where it fires |
| #3267 | cuts | Reject cut rows and explanations with activity above 2^52 | yes | ported | #225 | Only at huge magnitudes; about 15 lines |
| #3268 | presolve | Substituting an integer column by an implied-integer one makes the latter integer | yes | ported | #226 | Lost integrality; develop guards only the doubleton path |
| #3269 | heuristics | Feasibility jump stops instead of using an invalid index | yes | ported | #228 | Crash in release builds (pairless); port with #3310 |
| #3270 | presolve | Reset row-dual implied bounds when an inequality becomes an equation | yes | ported | #227 | Missed unboundedness in LP presolve (pairless); port the core, about 20 lines |
| #3272 | presolve | Round integer bounds and check trivial infeasibility before presolve | no | present | | Core fix on develop (#166); the reduced-to-empty status guard is an optional follow-up |
| #3275 | domain | No objective explanation when two or more contributions are infinite | yes | ported | #218 | Invalid conflicts in release builds; 3 lines |
| #3276 | presolve | Tighten to implied bounds before rounding when a column becomes implied integer | yes | ported | #226 | Wrong result upstream |
| #3284 | ipx | Keep HiPO's status if IPX refinement fails | | not applicable | | HiPO is not built by default |
| #3285 | presolve | Dominated columns ignore infinite bounds; duplicate-column postsolve rounds integers the right way | yes | ported | #226 | Wrong bounds and wrong postsolved values; port with #3290 |
| #3286 | presolve | Stronger clique extraction from rows | | open | | Rewrites rows; pair rows must be excluded |
| #3290 | presolve | Dominated-column analysis returns after fixing the column | yes | ported | #226 | Double fixing corrupts presolve |
| #3291 | lp | C API errors when no solution or basis exists | yes | skip | | C API only |
| #3306 | postsolve | Thread-safe aliases in zero-cost-singleton undo | | not applicable | | Code from #2962 |
| #3310 | heuristics | Feasibility jump: objective sign, ranges for negative coefficients, equality bounds | yes | ported | #228 | Feasibility jump pushed the objective the wrong way (pairless); about 30 lines |
| #3312 | domain | Keep the clique table consistent through presolve | | open | | Large overlap with fork patches; measure clique-heavy sub-MIPs |
| #3313 | postsolve | Dual value and basis status of a removed duplicate row; original indices for equation additions | yes | ported | #226 | Used by the reduce/expand route of Beers LP; about 25 lines |
| #3318 | presolve | Implied-bound bookkeeping on coefficient changes | no | not applicable | | Fixes code from #3270 and #3286 |
| #3319 | ipx | IPX with free rows: mapped slack indices, no read past the end | yes | ported | #228 | Wrong model handed to IPX; 3 lines |
| #3320 | domain | Round new bounds of integer columns | yes | ported | #225 | Fractional integer bounds; about 6 lines in a hot function |
| #3324 | postsolve | Sparsify records original row indices for dual postsolve | yes | skip | | Only LPs solved by IPM or PDLP without crossover, which Beers never postsolves |
| #3325 | qp | Convex QPs no longer reported non-convex | yes | skip | | Beers solves no QPs |
| #3327 | domain | Hash tree `findCommonInLeaf` misses common elements | no | present | | Backported on develop |
| #3332 | presolve | Clear implied row-dual bounds when a column bound changes | yes | ported | #226, #247 | Wrong optimum upstream (pairless); about 60 lines. It moves the satellites twins' value onto the follower in the root LP; #241 and #247 run Completion, DVS and PADM again from the leader-lifted point |
| #3336 | search | Cap a dive at 10000 nodes; faster reduction of long domain stacks | | open | | Stack part superseded by the fork; measure dive lengths first |
| #3342 | presolve | No dual fixing when an LP needs primal-dual postsolve | yes | skip | | Path Beers never takes |
| #3343 | io | LP reader rejects some invalid files | yes | skip | | Beers reads MPS only |
| #3348 | presolve | No dominated-column rule when an LP needs basis postsolve | yes | open | | Costs reductions on every LP; measure on the Beers LP reduce/expand route |
| #3349 | cuts | 64-bit hash in the cut-pool duplicate check | no | skip | | 64-bit builds only |
| #3350 | lp | Basis consistency check after LP postsolve | yes | skip | | Detection only, on a path Beers does not use |
| #3351 | simplex | Log string for the "excessive primal value" rebuild | yes | skip | | Debug builds of the built-in simplex only |
| #3352 | factor | Minimum pivot of a column is at least the absolute pivot tolerance | yes | ported | #220 | False rank deficiency in `HFactor` (presolve, basis repair, built-in simplex); port with #3354 |
| #3353 | simplex | Clear the free-variable list when the built-in dual simplex enters phase 1 | yes | ported | #220 | Stale list; 3 lines; changes the literature arm |
| #3354 | factor | Companion of #3352 in `colFixMax` and the `zeroCol` assert | yes | ported | #220 | With #3352, about 15 lines |
| #3357 | domain | With symmetry, keep redundant branching changes as reasons | yes | open | | Pairless only; no failing case upstream; measure |
| #3358 | presolve | Stop the parallel-row scan after a row addition | yes | ported | #227 | Stale row data; runs on pair models; 2 lines, with #3367 |
| #3363 | domain | Build the first relaxation and domain in place | no | not applicable | | Dangling pointer of dual-fix probing (#3244) |
| #3367 | presolve | Re-key the equation set and skip deleted candidates after a row addition | yes | ported | #227 | Port the small fixes (about 30 lines), not the singleton counter |
| #3370 | lp | Feasibility relaxation minimises violation for max models | yes | skip | | Beers never calls it |
| #3371 | domain | Set the solver pointer of dual-fix probing propagation | | not applicable | | Code from #3244 |
| #3375 | lp | Remove `HighsOptions` move constructor that leaves dangling records | yes | ported | #228 | Latent; no caller moves options today |
| #3376 | ipx | HiPO slack values of empty rows | | not applicable | | HiPO is not built by default |
| #3379 | io | LP writer checks the file can be opened | yes | skip | | LP writing only |
| #3380 | io | LP writer handles semi-integer variables | yes | skip | | No semi-variables in Beers |
| #3382 | lp | Matrix assessment independent of entry order | no | not applicable | | Order dependence came with #3169 |
| #3384 | io | Fix a merge mistake in #3379 | no | not applicable | | Repairs 1.16 code |
| #3385 | presolve | A row with an infinite side is not an implied equation | yes | ported | #227 | Assert only in release builds (pairless) |
| #3386 | lp | No partial model change when added data is rejected | yes | skip | | Error path Beers treats as fatal |
| #3390 | io | MPS writer and semi-variables with equal bounds | yes | skip | | No semi-variables |
| #3392 | presolve | Row presolve detects dual infeasibility | yes | ported | #227 | Must be gated off for pair models; about 15 lines |
| #3401 | ipx | IPX detects stalled long steps | yes | open | | Changes IPX iterations on every LP; measure analytic centre and root race |
| #3404 | presolve | Row-size caps of 1000 in column stuffing and dual-fixing substitution | | open | | Pairless only; measure presolve time on long rows |
| #3408 | domain | Analytic-centre fixings use a tighter tolerance, none with presolve off | yes | ported | #228 | Port with #3456 and #3522 |
| #3411 | presolve | Round implied and worst-case integer bounds with a scaled tolerance | yes | ported | #226 | Wrong optimum upstream (pairless) |
| #3421 | lp | Return "unbounded or infeasible" when the follow-up simplex hits a limit | no | present | | The fork fixed the same assert itself |
| #3427 | ipx | IPX gap test without the objective offset | yes | ported | #228 | Early stop on LPs with a large offset; 1 line |
| #3428 | lp | Faster opposite-format matrices; transpose counts non-zeros from the start array | yes | ported | #228 | Port only the one-line latent fix |
| #3430 | lp | Initialise three members read before they are set | yes | ported | #228 | Uninitialised reads; 3 one-word changes |
| #3435 | lp | Ray computation re-solves with simplex under an IPM option | yes | skip | | Beers uses a different ray path |
| #3437 | presolve | Ranged rows can become dual-implied free | | open | | Pairless only; measure reductions and time |
| #3439 | domain | Conflict-pool sync of an empty last conflict reads past the end | yes | ported | #218 | Used by the parallel tree at two or more threads; 1 line |
| #3442 | presolve | Initial sweep does not take an address past the matrix end | no | not applicable | | Initial sweep is 1.16 code (#3300) |
| #3443 | domain | Conflict frontier keeps the stronger of two bounds | yes | ported | #218 | Invalid conflict, wrong optimum upstream; about 30 lines |
| #3445 | heuristics | Node limit of 1000 in the RENS/RINS depth-first search | | open | | Pairless and sub-MIPs. Measured on develop: no tree changed on inter-fire or the pair-model panel (no search reached 1000 nodes); try other pairless families |
| #3448 | ipx | Small HiPO fixes | | not applicable | | HiPO is not built by default |
| #3450 | pdlp | cuPDLP-C uses the remaining time limit | yes | skip | | Beers never selects PDLP |
| #3456 | domain | Analytic-centre fixings only from a centred IPX point | yes | ported | #228 | Fixings at an uncentred point gave wrong optima upstream; applies to pair models; with #3408 and #3522 |
| #3458 | qp | QP factor resize for row-less QPs | yes | skip | | Beers solves no QPs |
| #3468 | presolve | Coefficient strengthening keeps small terms instead of dropping them | yes | ported | #226 | Invalid coefficient, wrong optimum upstream; runs on non-pair rows of pair models; about 45 lines |
| #3469 | pdlp | HiPDLP handles maximisation | yes | skip | | PDLP unused |
| #3472 | presolve | Dominated-column row check without the shared buffer a fix can overwrite | yes | ported | #227 | Memory-safety bug (pairless); about 15 lines |
| #3474 | domain | Sanitizer fixes, including lurking-bound arithmetic | yes | ported | #225 | Only the reduced-cost part, with #3241 |
| #3475 | scheduler | Binary semaphore acquire ordering | yes | ported | #228 | Data race on ARM (macOS); 8 lines |
| #3481 | domain | Lurking-bound computation robust to huge bounds | yes | ported | #225 | With #3241 |
| #3492 | search | User and heuristic solutions compared in the presolved objective space | yes | ported | #228 | Improving KKT-heuristic seeds can be rejected with an offset or a max model; about 5 lines |
| #3498 | presolve | Zero-cost-singleton rule off when dual postsolve may be needed | no | not applicable | | Code from #2962 and 1.16's rule gating; needed if #2962 is ported for LPs |
| #3504 | io | Truncated solution file returns an error | yes | skip | | Beers reads no solution files |
| #3505 | search | Debug-solution prune check accepts ties with the cutoff | yes | open | | Debug builds only; port if false alarms appear |
| #3507 | cuts | Keep small terms on big domains in the LP aggregator | yes | ported | #219 | With #3223 |
| #3513 | ipx | IPX does not claim infeasible or unbounded while residuals are small | yes | ported | #228 | False claims; port the IPX parts only (about 90 lines), not the global objective precision change |
| #3515 | simplex | Debug-level gate on a simplex check | no | present | | The fork has its own gate |
| #3520 | presolve | Parallel-row merge keeps a slightly ranged row | yes | ported | #227 | Runs on pair models; 2 lines |
| #3521 | search | Primal-dual integral bounded by the solve time | no | skip | | Reporting only |
| #3522 | domain | Analytic centre always by IPX | yes | ported | #228 | Only with `mip_ipm_solver=hipo`; with #3456 |
| #3523 | search | MIP-start objective taken from the presolved incumbent | yes | ported | #228 | Upper bound can be set below the incumbent's value; about 40 lines |
| #3525 | domain | Bound range of a column with an infinite bound is not NaN | yes | ported | #225, #247 | Rows that could bound free duals are not propagated; changes pair-model trees. #247: in the LP of a pair model, pair duals and continuous columns outside every pair keep their model-infinite sides (pair primals keep the derived bounds). #274: the MIP presolve uses the same range as the tree |
| #3529 | presolve | 64-bit signatures and a tighter filter in enumeration presolve | | open | | Same results; measure presolve time |
| #3535 | domain | Symmetry detection stops at the time limit | no | present | | The fork has its own stop check |
| #3540 | domain | Removing one of two identical two-cliques keeps the other's edge | yes | ported | #225 | Lost implications; about 60 lines |
| #3548 | presolve | Initial sweep adds an empty column's cost to the offset | no | not applicable | | Initial sweep is 1.16 code (#3300) |
| #3554 | presolve | Precision order in the column-stuffing test | yes | ported | #227 | Pairless; 2 lines |
| #3556 | lp | MIP-start completion does not fix integers outside their bounds | yes | ported | #228 | Port the 2-line check, also in the fork's copy in `beers/padm` |
| #3562 | presolve | Tighten bounds from variable bounds before aggregating implications | no | not applicable | | Code from #3264 |
| #3566 | presolve | Doubleton-equation loop continues from a copy of the key | yes | ported | #227 | Iterator used after erase; 4 lines |
| #3571 | domain | Conflict watch lists: set the list head when the list is empty | yes | ported | #216 | On develop no conflict is ever watched, so stored conflicts propagate only when added; 7 lines. Measured on develop: inter-fire time 0.998 (every tree changes), pair models' trees unchanged except three mip-lp cells that lose all pairs at a restart |
| #3574 | cuts | Cut pool age limit 0 writes past the histogram | yes | ported | #225 | 2 lines |
| #3575 | domain | Consistent rounding in redundancy and infeasibility tests | yes | open | | Count disagreements first |
| #3576 | lp | Inward integer rounding asserts allow the tolerance | yes | ported | #228 | Debug builds; 2 lines |
| #3578 | presolve | Row-wise matrix may keep small values | no | not applicable | | The assert came with #3372 |
| #3580 | postsolve | Duplicate-column basis postsolve warns instead of `assert(111 == 679)` | yes | ported | #227 | Aborts assert builds; 4 lines |
| #3591 | cuts | Machine-scheduling separator merges coefficients | | not applicable | | Separator from #2990 |
| #3592 | ipx | HiPO log output | | not applicable | | HiPO is not built by default |
| #3596 | presolve | Variable-bound cliques only for sides with an origin row | no | not applicable | | Code from #3264 |

## Pull requests, grouped

Features, refactors, logging, build, CI and documentation without a correctness fix in code
Beers uses.

| Upstream | What they do | Status | Reason |
|---|---|---|---|
| #3124, #3406 | Upstream's parallel MIP worker loop: early termination, parallel MIP on by default | not applicable | The fork has its own asynchronous tree |
| #3167, #3210, #3300, #3308, #3536, #3341 | `presolve_light` / `presolve_mode` and the presolve initial sweep | skip / not applicable | Off by default upstream at first; the follow-ups change 1.16-only code |
| #3218, #3246, #3309, #3311, #3334, #3420, #3426, #3347 | Presolve infrastructure: appended rows and columns, rule switches, helper predicates, timers, dead code | skip | Refactors; the useful parts come with the feature that needs them (#3255, #3437) |
| #3398 | Split `HPresolve.cpp` into 15 files by technique | skip | Behaviour-neutral; every later presolve port must be applied by hand, function by function, because develop keeps one `HPresolve.cpp` |
| #3455 | Zero-cost-singleton rule for implied-integer columns | not applicable | Follows #2962 (open); one line if #2962 is ported |
| #2990 | Single-machine-scheduling cut separator | skip | No such structure in bilevel benchmarks |
| #3219, #3299, #3329 | Postsolve debug logging, effective LP costs, weakly-dominated switch | skip | Developer or LP-analysis tooling |
| #3197, #3143, #3215, #3230, #3263, #3377, #3410, #3479, #3217, #3240, #3412, #3206 | `std::vector<bool>` replacement, clang-tidy, warnings, deduplication | skip / not applicable | No behaviour change; large mechanical conflicts |
| #3137, #3281, #3416, #3449 | Thread count from the affinity mask, scheduler constants, log line, scheduler docs | skip | The fork sets threads explicitly |
| #3153, #3214 | QP Hessian oracle, QP callbacks | skip | Beers solves no QPs |
| #3066, #3159, #3175, #3187, #3200, #3402, #3547 | HiPO: C interface, factorisation, parallel solves, OpenBLAS threads, extras loading | not applicable / skip | HiPO is not built by default |
| #3083, #3378, #3388 | PDLP on AMD and CUDA GPUs | skip | GPU builds; Beers never selects PDLP |
| #3355, #3446, #3283, #3340, #3431, #3321 | LP reader rewrite, file precision, solution-file contents | skip / not applicable | Beers reads MPS models and writes no HiGHS solution files |
| #3165, #3243, #3372, #3335, #3477, #3466, #3168, #3432, #3496, #3517 | Model validation messages, name hashes, integrality setter, crossover from a user point, exception wrappers, tolerance getters, log header | skip | API and logging; Beers builds its models internally |
| #3330, #3485 | Debug-only objective check; transpose without a copy | skip | No hot path in Beers |
| #3141, #3148, #3403, #3495 | C API scheduler calls, enum constants, docs | skip | Beers does not use the C API |
| #3238, #3247, #3254, #3436, #3555, #3605 | Logging, typos, option description, Windows DLL docs, version bump | skip | Text only |
| #3423, #3447, #3572, #3242, #3399, #3409, #3480, #3482, #3483, #3486, #3489, #3501, #3530, #3541, #3567, #3577 | Windows ARM64, Intel compiler, pkg-config, BLAS lookup, METIS, clang-cl, ROCm | skip | Packaging and platforms Beers does not build |
| #3085, #3130, #3136, #3158, #3161, #3222, #3229, #3337, #3338, #3502, #3526, #3527, #3532, #3533, #3534, #3539, #3542 | Upstream CI workflows, issue templates, Julia, Python and Rust tests, documentation build | not applicable | The fork deleted upstream's CI |
| #3147 | Bazel fix-up | not applicable | The fork deleted the Bazel build |
| #3211, #3277, #3488, #3503, #3598, #3142, #3506 | `CONTRIBUTING.md`, `FEATURES.md`, documentation typos | not applicable | The fork deleted these files; upstream user docs |
| #3257, #3266, #3346 | highspy improvements and tests | skip | Beers ships no Python package |
| #3231, #3415, #3425, #3441, #3484 | Upstream unit tests | skip | Tests of upstream behaviour only; port a test together with its fix |
| #3608, `b279159dd3`, `252ef77233` | Release merge into `master`, CI and `CONTRIBUTING.md` commits on `master` | not applicable | Merge bookkeeping |
| `da0ddfbe5e` (direct commit) | No missing-row-names warning for models without rows | skip | Warning text only |
