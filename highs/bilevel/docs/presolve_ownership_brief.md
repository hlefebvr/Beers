# Presolve ownership: what moved where, and why (record)

This file used to be the brief for the rework; it is now the record of what
was done.  Ten commits on top of `d56734bc25`, each measured on the 155-instance
espresso set (`bobilib/curated-espresso`) at `-t 60 -j 1` on one machine:
counts and objectives are comparable across arms, wall-clock times are not.

## The design principle

* Everything that presolves the **bilevel instance** -- uses follower-LP
  structure: UL/LL presolve C1.a-e, C1.d, the closed-form lambda bound -- runs
  before the reformulation and is handed to the model builder as **facts**
  (`data/dual_column_facts.hpp`: per dual column lb, ub, ub validity class,
  source).  `ModelBuilder::dual_lower_level` creates the dual columns with
  those bounds; no presolve phase runs on the built model in the front end.
* Everything that presolves the **reformulated model** (rows of the KKT
  model) lives in **HPresolve**.  That is now where C3 runs.
* Consumers that used to read build-time boxes read the **live / presolved**
  ones: the SD coverage gate moved to the root, and every bilevel heuristic
  builds its LPs from the presolved boxes mapped back to original space.

## The commits, with what each measured

| commit | what | measured |
|---|---|---|
| `a20690f7b0` kkt | facts table; `build_model` = HPR -> facts -> dual block -> sd_exact | built KKT model (bounds, rows, matrix, integrality, pairs) hash-identical on 155/155; `[lambda-derived]` / `[c1d-absorb]` / presolve report rows identical; status+objective 155/155, nodes 131/131 solved (10 TL node diffs identical at a 400-node limit) |
| `648d5ca2cc` sd | coverage gate at the root only; constant-factor fold; template always installed; one `SD root block` row; protection policy | see the SD census below; neos-950242_0_100 458 -> 331 nodes (newly gets a block) |
| `5b3e0a1941` sd | the same fold at install on the stored boxes (templates no longer grow: opm2 115289 -> 137938 -> 115261 links); `-R`/`add_initial_vis`/`SdPrecedence` residue removed | node counts and root verdicts identical to the previous commit |
| `7d38c76864` log | `protected`/`unprotected` on the SD template row; scratch-FBBT budget skips on the Compl. presolve row | reporting only |
| `89a71c9acc` compl-presolve | C3 moves into HPresolve: the scratch pass's finite upper bounds on the pairs' DUAL members become hard bounds (C3's margin and cap); front-end `lambda_fbbt_commit` and its switch deleted | 155/155 status+objective; registered pairs +112, exactly C3's old zero pins (neos-2746589-doon), same after-presolve count; general30-30-20-20-20-2 identical to 10000 nodes, 10457 vs 10464 at completion |
| `623484942b` heur | effective KKT bounds: presolved boxes back-mapped per original column, published through the hook; PADM builds both blocks from them | 0.94 s for 2.87M columns (supportcase19_0_100) |
| `9c526cfa40` heur | DVS, greedy (leader box only, see finding c) and the rounding polish build from them | DVS results unchanged on 85/85, greedy completion F on 95/95 |
| `a7cd3f87b9` heur | greedy dual selection | see finding (c) |
| `4bf79f8b8b` heur | only FORCED fixings are pins | see finding (a) |
| `a1f8f0fcae` heur | selection: gate-tolerance trigger, zero-objective feasibility form | 4 violating candidates, 3 selected, 1 fallback, 0.25 s of selection LPs on the 18 affected instances |

NB the per-step tightening counts in the commit bodies of `623484942b`,
`9c526cfa40` and `a7cd3f87b9` are INFLATED by the false pins of finding (a);
the HEAD numbers below supersede them.  History is not rewritten.

### C3's footprint (measured before moving it, C3 switched off vs default)

C3 fired on 9 of 155 instances, 384 bounds: atlanta-ip 23, general20-30-20-20-20-8
38, general30-30-10-20-20-2 39, general30-30-20-20-20-2 39, momentum1_0_100 24,
momentum1_50_50 23, neos-2746589-doon 112 (all mu pinned to 0), square47_0_100
43, square47_50_50 43.  Status+objective 154/155 (the exception, square47_50_50,
is Infeasible in both arms; C3 only made presolve prove it faster); root
incumbent 155/155; one protection flip.

SCOPE NOTE (RESOLVED by `d192cdd6cf`, see "Follow-up: the free duals"
below): this commit bounded the pairs' dual MEMBERS only -- narrower than the
old C3, which bounded every dual column -- so the free duals of '=' rows lost
their finite ubs.  On espresso that changed no root verdict (square47's finite
lambda corners at the SD root 43 -> 20), but the 434 sweep showed the cost:
square47_50_50 / square41_50_50 proved Infeasible about 2x slower.  The
scratch pass was skipped for budget on 0 of 155 instances.

### SD verdicts: HEAD vs the baseline's build-time gate

| n | baseline | HEAD |
|---|---|---|
| 37 | installed, EF aggregated row | protected, EF aggregated row |
| 30 | installed | protected, vacuous at the plain optimum |
| 21 | installed, EF no aggregated row | protected, EF no aggregated row |
| 8 | installed | protected, one-facet shortcut |
| 5 | installed | protected, linear (all links gone) |
| 1 | installed | protected, no root row (mas76_50_50, presolve-Infeasible) |
| 1 | installed | unprotected, no root row (square47_50_50, presolve-Infeasible; its protection came from C3's bounds) |
| 24 | build-skipped | unprotected, skipped (uncovered link) at the root |
| 15 | build-skipped | unprotected, template disabled by the remap |
| 2 | build-skipped | unprotected, EF no aggregated row |
| 2 | build-skipped | unprotected, one-facet shortcut |
| 1 | build-skipped | unprotected, vacuous |
| 1 | build-skipped | unprotected, EF aggregated row |
| 7 | no template | no template |

6 of the 45 formerly build-skipped templates now get a root block; no
formerly installed block was lost.

## The final result (HEAD `a1f8f0fcae` vs `d56734bc25`, espresso, -t 60 -j 1)

| | baseline | HEAD |
|---|---|---|
| status + objective identical | 153/155 -- exceptions mod010-0.5 and nursesched-medium-hint03_0_100, both time-limited in both arms | |
| solved | 131 | 131 |
| nodes, 131 solved in both | | 129 identical, geomean 0.997 (general30-30-20-20-20-2 10457 -> 10348, C3 moved; neos-950242_0_100 458 -> 331, new SD block) |
| root incumbent (first tree row) | | 1 changed, better: nursesched-medium-hint03 44254.53 -> 43603.87 |
| time to first incumbent, summed over 145 | 662 s | 671 s (4 earlier, 10 later, 131 the same: whole-second log granularity) |
| repair LPs | 2886 on 33 | 2877 on 33 |
| gate rejections | 5 (biella1) | 5 (biella1) |
| shipped greedy duals outside the KKT bounds | 3 columns on 2 instances | 153 on 2 (atlanta's numerical fallback, max 2.3e-5) |
| effective tightenings at HEAD | | 123 instances; 11742 primal + 62109 dual columns, 42899 of them pins |

## Findings

### (a) A back-map needs FEASIBILITY validity, not optimality -- chosen vs forced fixings

The first version of the effective bounds treated every presolve-removed
column whose postsolve recovery is a constant as a pin [v,v] of the original
model.  That holds only when the constraints FORCED the value.  It fails when
presolve CHOSE it: a retired pair's mu loses member protection, its only row
disappears, and the now EMPTY zero-cost column is fixed at its lower bound 0
(`emptyCol` -> `fixedColAtLower`).  "Any value works" in the presolved model --
but in the original model that mu can be positive at a feasible point.

Census of the constant recoveries by record kind: sing44_0_100 has 29714
removedFixedCol, 12750 fixedColAtLower, 23 AtZero and 22 composed from a
chosen column -- the last three are exactly its 12795 false dual pins (and
12750 is exactly its retired-pair count); bab2_0_100 has 1608 AtLower + 48
composed-chosen = its 1656 false pins.  Gate-accepted greedy duals violated
those pins by up to 1.58e7 (sing326), 3.1e5 (sing44), 2.8e4 (biella1).

What "presolve-valid" means for a back-map (stated at
`computeEffectiveOrigBounds`): a published box should hold at every feasible
point of the ORIGINAL model.  Valid: bound tightenings while any pair is alive
(dual reductions are then blocked) and FORCED removals (removedFixedCol, the
substitution/doubleton/slack equalities).  Not valid: CHOSEN fixings, anything
composed from one (`AffinePrimalMap::Expr::chosen`), and columns carrying an
OPTIMALITY-based fixing the postsolve stack records
(`HighsPostsolveStack::markOptimalityFix`: the C5 redundancy release's
lambda := 0, which otherwise leaves via removedFixedCol and looks forced;
added after the pre-merge review).  So the boxes are feasibility-valid EXCEPT
for known optimality-based reductions that are still published: bounds
PROPAGATED from an optimality-based fixing (the fixing is tracked, its
consequences are not), including those from parallel-column dominance
fixings of non-members, and implied-integer rounding after
convertImpliedInteger.  These are harmless for correctness -- every heuristic
candidate is re-certified against `orig_model_` -- but can cost a heuristic a
point.  The SD
template remap may still use chosen constants: it works in presolved space,
whose feasible set already contains the choice.  After the fix, 14 of the 18
affected instances no longer violate; the 4 residuals are each explained and
none is a back-map issue (step 5's own mechanism on ex9 and momentum1, the
KKT model's own pin on opm2, numerical noise on atlanta).

### (b) Known conservatism: forcing-row fixings count as chosen

A forcing row fixes its columns at bounds by a genuine feasibility argument,
but HiGHS records that as fixedColAtLower/Upper, indistinguishable from a
cost-based choice.  Anything that cannot be classified is treated as chosen,
so these lose their pins.  Nothing measurable is lost.

### (c) Greedy's dual certificate, and why dual selection is the fix

Greedy ships the reduced costs of its own follower LP as the KKT duals.
Giving that LP the effective FOLLOWER bounds put multipliers on bounds the
KKT model does not own: violating dual columns 3 -> 205, air04's greedy
polish lost its point, 464 -> 2714 nodes.  Step 4b therefore kept the model's
follower bounds; step 5 fixed the cause instead.  For a fixed leader x, any
follower-optimal y and ANY optimal dual of the ORIGINAL follower LP are
complementary, and the effective dual box contains an optimal dual by
construction, so when LP1's duals leave the box (beyond the gate's own
tolerance) greedy solves the dual LP of the original follower LP at x over
the effective box -- restricted by complementary slackness with LP1's y, zero
objective, guarded by an exact value check -- and ships the selected dual
with LP1's y.

### (d) The protection policy, measured on the 15 "template disabled by remap" instances

Forcing protection on (a temporary knob, not committed): 12 of 15 then reach
the root, 11 of those are skipped there for an uncovered link and the 12th
(momentum1_50_50) is vacuous with 0 corner rows; 3 stay remap-disabled.
Protection costs presolve reductions on 12 of 15 and lost two solves at -t 60
(atlanta-ip_0_100, nursesched-sprint02_0_100: Optimal -> time limit).  So the
policy leaves nothing measurable on the table.  CAVEAT: one run per arm, and
-t 60 outcomes move with wall time; re-check the two losses under a node limit
before citing them.

### (e) Correction: air04

An intermediate state (`a7cd3f87b9`) reported air04-0.100000 at 319 nodes /
root incumbent 55696.37.  That came from a selection fired by the false pins
of finding (a).  The honest state is unchanged vs the 4a heuristics: Optimal
55645.27 in 464 nodes.  Do not cite the 319.

## What did NOT move, and why

* **The closed form** stays in the front end.  It is a follower-structure
  certificate (singleton leader-coupled row, sign guards, free-dual guard,
  lb_j == 0, rhs over the leader box) whose value dl_j/a is box-independent
  and only REPRESENTATIVE-valid; moving it would re-derive a follower
  certificate on a transformed system for no tighter value.
* **C1.d** stays in the front end.  Its certificate is a dual shift over
  follower-LP structure (a singleton witness row, that witness's lambda free,
  the leader box), and it stands down against the capacity-bound provider.
  It is COUPLED to the closed form: whether a finite witness ub needs C1.d's
  absorption argument depends on whether that ub is representative-valid,
  which the facts table now records as a validity class stamped right after
  the closed form (`witness_ub_representative_valid`, kept for the audit's
  closed-form census as `closed_form_bound_`).
* **`apply_dual_side`'s zero pins** stay as facts: they decide which pairs
  exist at all.
* **The SD template install** stays in the solver's root-cut phase, not at
  `build_model`'s tail where the rest of the model content now lives.
  `prepare_sd_corners` SNAPSHOTS the dual columns' bounds, and their last
  writer is the Slater pipeline (when switched on, in its apply or row mode), which solves LPs
  and therefore runs after `configure()`.  Installing earlier records `+inf`
  for every dual whose only finite ub is a Slater cap; the template then
  fails `sdTemplateCoveredOnStoredBoxes`, reports `unprotected`, and loses
  both the HPresolve template veto and the root-separation rounds that key
  on it -- cost-only policies, so no wrong answer, but a silent regression
  on that path.  (Found by review when the install was briefly moved;
  the Slater pipeline in apply mode on hp1.dat-100 reports `protected` again
  with it back.)
  The general rule: **anything that snapshots dual bounds must run after
  every writer of them**, and the LP-solving writers cannot sit inside the
  build.  Pair registration, by contrast, always ran before Slater, so it
  moved into the build without consequence.

## Pre-merge review fixes

* The member-ub commit (C3's new home) skips any pair whose primal side is
  already resolved (y pinned at the reference bound, or a row pair's row
  pinned active).  When a presolve pass, not the front end, pins y, the pair
  stays registered until the release at the end of the tighten call, and a
  finite ub on its mu in that window is exactly the fast0507 / vpphard
  configuration the deleted front-end C3 exemption guarded.
* The C5 redundancy release's lambda := 0 is marked as an optimality-based
  fixing for the back-map (see finding a).

## Follow-up: the free duals (`d192cdd6cf`)

The member-only commit above left the free duals of the follower's '='
rows without finite ubs.  Measured cause of the square slowdown (Mac,
sequential runs): with C3's bounds already on the model, the old build
proved square47_50_50 Infeasible in `complInfeasiblePrescan`, before
`initialRowAndColPresolve`; after the merge, presolve ran the whole initial
sweep (~8 s) and a fast loop (~2 s) and proved it in the first tighten call.
Committing the same bounds inside the tighten call restored the corners but
saved no time -- it comes after the sweep.  So the placement is the fix:

* The front end publishes the free duals as
  `bilevel_.follower_free_duals` (original KKT column indices, row duals of
  '=' rows with facts lb = -inf, `published_num_col` stamp).  HPresolve reads
  the list from `orig_model_` and maps live columns through the cumulative
  postsolve stack -- no remap, nothing carried by `performRestart`; the copy
  on `presolvedModel` is dropped, and sub-MIPs never see it.  A column
  deletion through the Highs interface renumbers it.
* `complFreeDualUbPass` runs right before the prescan: the scratch interval
  rounds over only the rows that contain a listed column (175k nonzeros
  instead of 27.5M on square47_50_50, where the full pass is over budget;
  0.01 s), then a commit of the finite ubs with C3's margin and cap.
* No "<= eps" skip: for a member that band belongs to the lambda := 0 rule,
  which fixes the dual and retires its pair; a free dual has no pair and no
  rule owns the band.  All 43 bounds on square47_50_50 are ub = 0, so the
  member rule's skip would have dropped every one.
* The fixed-side mu (the fast0507 / vpphard false-Infeasible class) is
  excluded by construction: it is a bound dual, and the list holds row duals
  only.

| | `10faeebbc7` | `d192cdd6cf` |
|---|---|---|
| square47_50_50 (2 runs) | 25.1 / 25.0 s, Infeasible after the initial sweep | 15.8 / 16.2 s, Infeasible in the prescan |
| square41_50_50 (2 runs) | 11.5 / 11.6 s, after the initial sweep | 7.8 / 7.8 s, in the prescan |
| SD root finite lambda corners, square47_0_100 / square41_0_100 | 20 / 17 | 43 / 37 (old C3's counts) |
| fast0507_0_100 / vpphard_50_50 | Optimal 61027 / 20699 | Optimal 61027 / 20699 |

The squares match the pre-merge build `d56734bc25` on the same machine
(17.3 / 16.5 s and 8.1 / 7.9 s).  Espresso (`-t 60`): status, objective and
nodes identical on 155/155, SD root rows identical; the pass fires on 8
instances, 159 bounds (atlanta-ip_0_100 23, momentum1_0_100 24,
momentum1_50_50 23, square47_0_100 43, square47_50_50 43, one each on three
general30/20 instances).  A tighten-call variant of the same commit would
have added 0 further bounds on espresso and is not included.  The restart
path is correct by construction (original-space list, cumulative postsolve
stack) but was not exercised by any of these runs.

## Open items

* If the 434-instance set shows SD coverage loss, also commit member-style
  ubs for the SD template's link multipliers (u_col).  (The free-dual half of
  the old C3 scope is restored, see the follow-up above.)
* DVS support logic: a primal side pinned tight leaves lambda_k unconstrained
  by complementarity; the support logic does not exploit it yet (measure
  first).
* The "_50_50 Infeasible" family -- square47_50_50, neos-476283_50_50,
  mas76_50_50, supportcase19_50_50 -- is presolve-Infeasible (supportcase19
  at -t 90), predates this work, and is unverified.  Suspicious for bilevel
  instances; backlog.
* The two protection-policy losses in (d) need a node-limit re-check.
