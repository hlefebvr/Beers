# Can the SD root row be made STRUCTURALLY sparser?

The shipped `-R` default appends one dense dual-aggregated strong-duality row
plus the pure-family regime corners as PERMANENT rows of `presolvedModel`, on
the 243 of 434 curated instances where the block builds.  Those rows ride in
every node LP for the whole solve.  The node-level variant of the same row was
just measured dead on a ~1:1 density exchange — the tree shrank 3.4% while
LP iterations moved 0.998 and ticks 1.011, i.e. nodes fell exactly as much as
iterations-per-node rose (`sd_node_aggregate.md` §7).  The ROOT row pays that
same per-node tax permanently.  So: **can it be made sparser while still
holding the root bound?**

Read `sd_aggregation.md` and `sd_architecture.md` first.  Known dead end going
in: naive rhs-compensated *thinning*, measured in `sd_node_aggregate.md` §7.2 —
on `interdiction55-3` dropping 10% of nonzeros costs 95% of the violation and
at 30% the row is slack.  Any sparsification therefore has to be **algebraic**,
valid by construction, not coefficient dropping.  Three candidates were
screened; **all three are negative, two of them provably so.**

Everything below is read-only: a nonzero census plus extra side-LP screens.
Nothing was delivered into any solve, no default changed, and no performance
sweep was run.  Instrumentation: a nonzero census and a constify screen,
two environment switches, both default OFF (both since removed).

## 0. What the row actually is (from the code, not from memory)

`build_sd_base_form` + the `lin_sd` assembly in
`deriveSdBlockAndCorners` give, with the lower level normalised to the MAX
convention (`max dl'y  s.t.  Cx + Dy <=/= b, lb <= y <= ub`, stationarity
`D'lambda - mu_lb + mu_ub = dl`, `lambda, mu >= 0`):

    lin_sd:   dl'y - b'lambda + lb'mu_lb - ub'mu_ub + lambda'Cx  >=  0
              \______________ base(v) ______________/   \_ sum_p z_p _/

i.e. **primal >= dual**, the non-trivial direction of strong duality (the `<=`
direction is weak duality and is already implied by the KKT model).  So:

- **the row's sense is `>=`**, and `dl'y` and every `z_p` enter with a `+`;
- **a substitution is valid only if it OVER-estimates** an LHS term.  That is
  precisely why the facets are *upper* estimators of `z_p`
  (`z_p + G_pk'w <= R_pk`, i.e. `z_p <= OE_pk(w)`), and why "substituting any
  valid upper estimate of `z_p` keeps the row valid".

`base(v)` splits into exactly three algebraic blocks, and the instrumentation
tags them (`HighsSdTemplate::base_group`, diagnostic-only):

| group | term | columns |
|---|---|---|
| 0 | `dl'y` | follower primal columns with a nonzero follower cost |
| 1 | `-b'lambda` | row-multiplier columns |
| 2 | `lb'mu_lb - ub'mu_ub` | bound-multiplier columns |

The delivered row is `base'w - sum_p sum_k alpha_pk G_pk'w >= rhs`
(`sd_node_aggregate.md` §9), so its **support is a UNION**:

    supp(base)  ∪  per link p:  {lambda_p}  ∪  supp(C_p)   [OE1/OE2]
                                {lambda_p}  ∪  supp(D_p)   [C1/C2]

The per-link `expr` supports are rows of the *same* `C` (resp. `D`) matrix, so
they overlap heavily across links.  **Whether that union is much smaller than
the sum is the single fact that decides which lever can work** — which is why
task 0 came first.

## 1. TASK 0 — the nonzero decomposition (MEASURED, 434 instances)

The nonzero census, read-only, `-t 25`, 8-way parallel, own pinned binary
and `libhighs.so*`.  Funnel:

| | count |
|---|---|
| curated instances | 434 |
| `aggregate_root` template installed AND derivation reached | **243** |
| no template (`-R` does not build) | 164 |
| installed but census not reached inside the 25 s read-only cap | 26 |
| degenerate-linear (all links vanished under presolve) | 1 |
| of the 243: **delivered an aggregated EF row** | **134** |
| of the 243: gate VACUOUS (corners only, no EF) | 47 |

The 26 misses are the known heavy-setup tail (`opm2*`, `sorrell3*`,
`square4x*`, `neos-873061*`, `iis-*-cov`, `bab*`) — a budget artifact of the
screen, not a property of the row.  Per-instance raw table (243 rows, 62
columns): `task0_per_instance.csv` in the run scratchpad; summaries in
`census_analysis.txt`, `census_analysis2.txt`, `screenC_analysis.txt`.

### 1.1 The headline number

**The delivered aggregated row carries a median 0.685 nonzeros per presolved
column** (p10 0.342, p90 0.752, max 0.767).  Median 151 nonzeros, p90 1441.
And its composition is astonishingly uniform:

| block | median share of the row's nnz | p10 | p90 |
|---|---|---|---|
| `lambda` columns | **31.7 %** | 0.0 | 33.2 |
| `C` columns (leader `x`) | **31.4 %** | 0.0 | 33.2 |
| `D` columns (follower `y`) | **33.2 %** | 9.9 | 41.8 |
| neither (bound multipliers, `dl`-only columns) | 1.6 % | 0.1 | 89.9 |

`base(v)` itself, post-presolve: median 202 nonzeros, of which
**`dl'y` = median 50 (49.9 % of base)**, `-b'lambda` = median 56,
bound multipliers = median 0 (p90 1343).

### 1.2 The number that decides everything

> **`dl'y` is a median 34.3 % of the delivered row's nonzeros — and on the
> median instance 100 % of those columns are ALSO in the support of `D`.**

| statistic | median | p10 | p90 |
|---|---|---|---|
| `base_dy` / `agg_nnz` | 34.3 % | 32.1 % | 63.6 % |
| `dl'y` columns also in `supp(D)` | **100 %** | 20.4 % | 100 % |
| `dl'y` columns also in `supp(C)` | 0 % | 0 % | 0 % |
| `dl'y` columns in NEITHER | 0 % | 0 % | 79.6 % |

So `dl'y` is big (a third of the row) **and simultaneously free** — its columns
are already forced into the row by the complementarity-substituted facets.
That is the whole verdict on lever B's nnz side, and it is measured, not argued.

### 1.3 Per-link contributions collapse to a union

| statistic | median | p90 |
|---|---|---|
| `expr_sum / expr_union` (C-row overlap across links) | 1.000 | 167.3 |
| `expr_med` (nonzeros in one `C_p` row) | **1** | 454 |
| `expr2_sum / expr2_union` | 1.000 | 181.5 |
| `expr2_med` (nonzeros in one `D_p` row) | **1** | 235 |
| `u_union / nl` | 1.000 | 1.000 |
| `expr_union / nl` | 1.000 | 2.500 |

- **169 of 243** instances have pairwise-DISJOINT `C` rows across links;
- **163 of 243** have `expr_union == nl`: exactly one private leader column
  per link.

So on the large majority the row is literally `nl` lambda columns + `nl`
private `x` columns + the `y` block — three equal thirds, `agg_nnz ≈ 3·nl`
(measured median `agg_nnz / nl` = 2.98 in that regime).  **There is no
"sum vs union" saving to harvest: the per-link terms are already disjoint and
already minimal (one nonzero per link per block).**

### 1.4 Two regimes, and they behave oppositely

Splitting the 134 rows by whether both a lambda and a `C` column survive:

| | **L: link-driven** | **B: base-driven** |
|---|---|---|
| instances | 78 | 56 |
| `agg_nnz` median | 587 | 77 |
| `agg_nnz / ncol0` median | **0.745** | 0.405 |
| `nl` median | 200 | 20 |
| `agg_nnz / nl` median | 2.98 | 3.95 |
| % lam / % C / % D / % other | 32.9 / 32.9 / 33.5 / 0.3 | **0.0 / 0.0 / 14.3 / 85.7** |
| `base_dy / agg_nnz` median | 33.5 % | **57.1 %** |
| **OE2 armed (finite `lambda_ub`)** | **78 of 78** | **0 of 56** |
| C1 / C2 armed | 0 / 47 | 3 / 0 |
| families | interKP 35, OR 17, K 13, interdiction 7, K5030 3, weish 3 | general30 23, general20 15, normalClique 5, plusBCP 5, nexp 2, n3div/mine/reblock/sp98 1 each |

In **regime B** the lambda and `C` coefficients **cancel identically**: with no
finite `lambda_ub` only OE1 is armed, and OE1 at `lambda_lo = 0` reads
`z_p <= Eu_p·lambda_p` — no `expr` term at all — so the row's `lambda_p`
coefficient is `-b_p + Eu_p`, which vanishes whenever `Eu_p = b_p`.  The row
that gets delivered there is **essentially the base form** (`dl'y` + bound
multipliers): its density is model data, not aggregation data, and no choice of
`alpha` can touch it.

### 1.5 Per-family medians (the 134 with a delivered row)

| family | n | nl | ncol0 | agg | agg/col | %lam | %C | %D | %oth | base_dy | dy in D |
|---|---|---|---|---|---|---|---|---|---|---|---|
| interKP | 35 | 300 | 1201 | 893 | 0.740 | 33.0 | 33.0 | 33.8 | 0.1 | 300 | 100 % |
| general30 | 23 | 20 | 195 | 68 | 0.390 | 0.0 | 0.0 | 25.3 | 74.7 | 48 | 40 % |
| OR | 17 | 250 | 1002 | 751 | 0.750 | 32.9 | 32.9 | 33.3 | 0.3 | 250 | 100 % |
| general20 | 15 | 10 | 185 | 78 | 0.438 | 0.0 | 0.0 | 14.3 | 85.7 | 49 | 25 % |
| K | 13 | 20 | 81 | 61 | 0.753 | 32.8 | 32.8 | 32.8 | 1.6 | 20 | 100 % |
| interdiction | 7 | 45 | 181 | 121 | 0.729 | 32.6 | 32.6 | 34.1 | 0.8 | 45 | 100 % |
| normalClique | 5 | 857 | 4803 | 1325 | 0.274 | 0.0 | 0.0 | 0.0 | 100 | 50 | 0 % |
| plusBCP | 5 | 19 | 140 | 55 | 0.391 | 0.0 | 0.0 | 0.0 | 100 | 8 | 0 % |
| K5030 | 3 | 30 | 121 | 91 | 0.752 | 33.0 | 33.0 | 33.0 | 1.1 | 30 | 100 % |
| weish | 3 | 49 | 198 | 142 | 0.717 | 32.4 | 32.4 | 34.5 | 0.7 | 50 | 98 % |
| nexp | 2 | 1166 | 41264 | 16717 | 0.405 | 0.0 | 0.0 | 0.0 | 100 | 7822 | 0.1 % |
| n3div | 1 | 60 | 45766 | 24392 | 0.533 | 0.2 | 0.0 | 45.3 | 54.4 | 11060 | 100 % |
| sp98 | 1 | 1 | 27349 | 13386 | 0.489 | 0.0 | 0.0 | 0.0 | 100 | 6497 | 0 % |

The widest rows are exactly the regime-L flagships at `~3·nl`
(`OR10x500-0.50_6`: nl 500, agg 1509 = 500 lam + 500 C + 500 D + 9;
`interKP-500-100-1-2`: nl 500, agg 1179) and the miplib-derived regime-B
giants where `base_dy` alone is the row (`n3div36_0_100` agg 24392 with
`base_dy` 11060; `nexp-150-20-8-5_0_100` agg 16717 with `base_dy` 7822).

### 1.6 The verdict task 0 was supposed to deliver

Both readings the task anticipated are true at once, in *disjoint*
populations, and each kills the lever it was supposed to arm:

- `dl'y` **does** dominate — but on regime B (57.1 % of the row), where
  lever B's linearisation is unavailable (§3);
- per-link terms **do** dominate — but on regime L, where they are already
  one nonzero per link per block and where lever B removes exactly nothing
  because `dy ⊆ supp(D)` on 100 % of the columns.

## 2. Lever A — complementarity-based overestimators instead of box McCormick

**Verdict: already shipped; the "new" facet family does not exist, and the
complementarity facets are not sparser.**

Two findings, both from reading the code:

1. **The complementarity-substituted overestimator IS the C1/C2 family**, on
   always (the template carries the compl forms).  `HighsSdLink` states it: from row `i`
   and `lambda_i s_i = 0` at every bilevel-feasible point,
   `z_i = lambda_i(C_i x) = b_i lambda_i - lambda_i(D_i y)` *there*, and
   overestimating `z_i` means UNDER-estimating `lambda_i(D_i y)`, giving two
   extra McCormick candidates per link that `chooseEst` mixes freely with the
   classic facets.  Lever A's premise — "the complementarity structure may
   give an alternative valid overestimator" — is the description of code that
   has been the default for months.
2. **`HighsComplementarityCuts` cannot supply an EF facet at all.**  It builds
   **Balas (1971) intersection cuts**: supporting hyperplanes of the
   disjunctive set `Q = {s > 0 AND lambda > 0}` at an LP *vertex*, obtained by
   intersecting each extreme ray of the *basis cone* with the boundary of `Q`.
   They are not upper estimators of `lambda_p·expr_p(x)`, they require a basis
   inverse and a vertex, and their support is a dense pass over the nonbasic
   entities.  Nothing in that family can be used as a block row of the EF,
   which needs a valid *global* upper estimate of `z_p` computable from boxes.
   The two objects are unrelated; the only overlap is the disjunction they are
   both derived from.

The nnz comparison the task asked for, measured per link:

| | median | p90 |
|---|---|---|
| nonzeros in one `C_p` row (box-McCormick facet support) | **1** | 454 |
| nonzeros in one `D_p` row (complementarity facet support) | **1** | 235 |
| `expr_union` (C, union over links) | `= nl` on 163/243 | |
| `expr2_union` (D, union over links) | `= nl` on the same population | |

**Neither is sparser.**  On the regime-L population they are both exactly one
nonzero per link, so the choice of family changes *which* third of the row is
occupied, never how many nonzeros there are.  And the `D` third is nailed down
regardless by `base_dy` (§1.2), while the `C` third is nailed down by OE1/OE2
whenever the mixture uses them.

**The sparsity-aware `alpha` variant of lever A is also closed, in closed
form.**  For a regime-L link with OE1 and OE2 the contributions are

    OE1:  lambda coeff -Eu_p,  expr coeff -Ul_p·C_p   (= 0 when Ul_p = 0)
    OE2:  lambda coeff -El_p,  expr coeff -Uh_p·C_p

so the row's `C_p` coefficient is `(alpha_1 Ul_p + alpha_2 Uh_p)·C_p`.  With
`Ul_p >= 0`, `Uh_p > 0`, `alpha >= 0`, that vanishes **iff `alpha_2 = 0`** —
the link must sit at the pure-OE1 vertex.  And OE1-only is the measured
vacuous regime: `sd_aggregation.md`'s ablation puts interKP's root LP at 0
under first-McCormick-only, and the family-pure screen below reproduces it on
81 of 134 instances.  **The nnz-minimal and the bound-maximal member of the
family sit at OPPOSITE vertices of every link's simplex.**  There is no
sparsity-aware selection to make.

### 2.1 Family-pure members: bound vs nnz (MEASURED, 134 instances)

The constify screen also solves, per instance, one EF per fully-covered
facet family — restricting every link to that family, so the family has a
single member which *is* the regime corner.  Bound share is
`(fam EF - vacuous level) / (full EF - vacuous level)`.

| pure family | n | VACUOUS on | bound share median | p90 | nnz / agg median |
|---|---|---|---|---|---|
| OE1 | 134 | **81** | 0.000 | 1.000 | 1.000 |
| OE2 | 78 | **51** | 0.000 | 0.396 | 1.000 |
| C1 | 2 | 0 | 1.000 | 1.000 | 1.000 |
| C2 | 47 | **47** | 0.000 | 0.000 | — |

Two things to read off. First, **the sparse-looking corners are the vacuous
ones**: the census shows the *corner rows* are genuinely much sparser than the
aggregate (fam1 median 0.388× the aggregate's nnz, fam4 0.344×) — and those are
exactly the families that deliver zero bound.  Second, **where a pure family is
non-vacuous its aggregated row is not sparser at all** (nnz/agg median 1.000).
Sparsity and strength are anti-correlated across the family, and the shipped
row set already contains both extremes.

Worked example, `interKP-500-100-1-2` (nl 500, `ncol0` 2001):

| row | nnz | EF bound |
|---|---|---|
| dual-optimal aggregate | 1179 | **5747.58** |
| pure OE1 (fam-1 corner) | 501 | 0 (vacuous) |
| pure OE2 (fam-2 corner) | 1501 | 826.28 |

The sparsest row is worthless and the strongest single-family row is *wider*
than the mixture.

### 2.2 How much mixing does the dual-optimal alpha actually do?

`[sd-active]` counts block rows carrying a nonzero EF dual, per link:

| | median | p10 | p90 |
|---|---|---|---|
| share of links at a VERTEX (exactly 1 active facet) | 0.485 | 0.108 | 1.000 |
| share of links with >= 2 active facets (genuine mixing) | 0.552 | — | 0.892 |

57 of 134 instances have every link at a vertex — those are the
cone-dimension-0 regime-B instances (one facet per link), where the aggregate
IS the corner and there is nothing to select.  On regime L the mixing is
heavy: `interKP` vertex share 0.254, `OR` 0.108 — i.e. **75–89 % of links
genuinely mix two families at the dual optimum**, forcing the union of both
supports into the row.  Example: `interKP-500-100-1-2`, 293 links at a vertex
and 207 mixing.

## 3. Lever B — substitute out `dl'y` using dual feasibility

**Verdict: NEGATIVE.  Not tautological on the route the coordinator predicted,
but negative for two independent reasons — the substitution is valid only via
the complementarity IDENTITY (the inequality points the wrong way), and where
it is armable it removes ZERO nonzeros, while where it would pay it is
provably vacuous.**  All three questions the task demanded are settled below.

### 3.1 Direction / sense — the naive substitution is INVALID, not weaker

Settled from the row definition in §0.  The row is `>=` with `+dl'y` on the
LHS, so a valid substitution must **over**-estimate `dl'y`.  Stationarity is
`D'lambda - mu_lb + mu_ub = dl` with `mu >= 0`; writing the follower reduced
cost as `nu := dl - D'lambda = mu_ub - mu_lb`, for `y >= 0` with no finite
upper bound `nu >= 0`, hence

    dl'y  =  lambda'Dy + nu'y  >=  lambda'Dy .

**`lambda'Dy` UNDER-estimates `dl'y`.**  Substituting it into a `>=` row makes
the LHS smaller and the row is then NOT implied by the SD condition — it is
invalid, exactly as the task warned.  The inequality `D'lambda <= dl` is
therefore unusable here in either of its readings.

### 3.2 The only valid route, and where the circularity actually bites

The valid route is the **identity**, not the inequality — the same principle
the C1/C2 families already rest on ("`z_i = b_i lambda_i - lambda_i(D_i y)`
THERE — which is where cut validity is claimed").  Multiplying stationarity by
`y` and applying bound complementarity (`mu_lb,j(y_j - lb_j) = 0`,
`mu_ub,j(ub_j - y_j) = 0`, so `mu_lb'y = lb'mu_lb` and `mu_ub'y = ub'mu_ub`):

    (†)   dl'y  =  lambda'Dy - lb'mu_lb + ub'mu_ub      at every bilevel-feasible point.

Substituting (†) into `lin_sd` **cancels the entire bound-multiplier block**:

    lambda'Dy - lb'mu_lb + ub'mu_ub - b'lambda + lb'mu_lb - ub'mu_ub + lambda'Cx  >=  0
    ⟺   lambda'Dy - b'lambda + lambda'Cx  >=  0
    ⟺   lambda'(Cx + Dy - b)  >=  0 .                                       (B)

**This is where the coordinator's prediction is half right and half wrong, and
the distinction matters.**  (B) is *not* a tautology and it is *not* the
strong-duality equation: it is the **aggregated complementarity condition**.
Row complementarity `lambda_i(b_i - C_i x - D_i y) = 0` makes every term of
(B) vanish, so (B) holds with equality at bilevel-feasible points; and primal
feasibility (`Cx + Dy <= b` for the `<=` rows, `lambda >= 0`) gives
`lambda'(Cx+Dy-b) <= 0` at every point of the LP relaxation.  So (B) is
equivalent to `lambda'(Cx+Dy-b) = 0` — the aggregated complementarity
constraint, which the LP relaxation does NOT enforce.  **A point satisfying the
model's LP relaxation and violating (B) therefore exists generically**: any
relaxation vertex with a positive `lambda_i` on a slack row, which is exactly
the configuration `HighsComplementarityCuts` fires on.  So the route is
non-circular, and this is the interesting part of the answer.

**But `lambda'Dy` is bilinear and must itself be over-estimated**, and once it
is, the row's content is determined by which McCormick facet is available:

- **Facet (i)** `lambda_p v_p <= lambda_hi_p·v_p + v_lo_p·lambda_p - lambda_hi_p v_lo_p`
  (with `v_p := D_p y`) needs a **finite `lambda_hi`** — the same scarce
  resource OE2 needs.
- **Facet (ii)** `lambda_p v_p <= lambda_lo_p·v_p + v_hi_p·lambda_p - lambda_lo_p v_hi_p`,
  which at `lambda_lo = 0` collapses to `v_hi_p·lambda_p` — needs only a
  finite `v_hi_p = max_box D_p y`, and its support is **`{lambda_p}` alone**.

That regime split is exactly §1.4's, and it closes the lever:

**In regime L (78 of 134, `lambda_ub` finite on 78/78).**  Facet (i) is
available and the row is genuinely new — but its support is
`{lambda} ∪ supp(D)`, and §1.2 measured `dy ⊆ supp(D)` on **100 %** of the
`dl'y` columns, with the bound-multiplier block at median 0 nonzeros.  So the
substitution removes **exactly zero** nonzeros (the `y` columns stay, now
carried by the new facets instead of by `base`) and adds
`|supp(D) \ current support| >= 0`.  **Non-beneficial by construction, on the
measured support structure.**

**In regime B (56 of 134, `lambda_ub` finite on 0/56).**  This is where the
lever would pay — `base_dy` is 57.1 % of the row and only 25–40 % of it is in
`supp(D)`.  Only facet (ii) is available, so the substituted row becomes

    sum_p v_hi_p·lambda_p - b'lambda + sum_p OE_p  >=  0 ,

and in regime B `OE_p = Eu_p·lambda_p` (OE1 at `lambda_lo = 0`), leaving

    sum_p (Eu_p + v_hi_p - b_p)·lambda_p  >=  0 ,
    Eu_p = max_box C_p x ,   v_hi_p = max_box D_p y .

**This row has no `x` and no `y` at all, and it is vacuous.**  Put
`M_p := Eu_p + v_hi_p >= max_box (C_p x + D_p y)`.  Either `M_p >= b_p`, and
then every coefficient is `>= 0` so `lambda >= 0` satisfies the row trivially;
or `M_p < b_p`, in which case row `p` has slack `>= b_p - M_p > 0` over the
*whole* box, its dual is zero at every feasible point, and the link is dead —
the case LL-presolve duality fixing removes.  So on every surviving link
`M_p >= b_p` and **the regime-B lever-B row is vacuous, always.**  This is the
"with the loose domain box the overestimator collapses to `Cix_max·u`, which
weak duality dominates" mechanism `HighsSdLink` already names, arriving on a
new object.

### 3.3 nnz accounting after linearisation

| regime | n | `dl'y` nnz removable | added by linearising `lambda'Dy` | net |
|---|---|---|---|---|
| L (link-driven) | 78 | **0** (`dy ⊆ supp(D)` on 100 %) | `≥ 0` (`supp(D)` ∪ `{lambda}`) | `>= 0`, i.e. never better |
| B (base-driven) | 56 | up to 57.1 % of the row | `nl` lambda columns | irrelevant: the row is provably vacuous |

**Independent corroboration that this whole direction collapses.** The lever-C
screen (§4) measures the *fully constant-ified* block — the extreme of throwing
box constants at the bilinear terms — and finds `gap_sum == -margin` to machine
precision on **78 of 78** instances: the all-constant row sits *exactly* on the
vacuity boundary. The box-constant relaxation of these bilinears has precisely
zero strength budget, which is the same wall §3.2's facet (ii) hits.

### 3.4 Residual open item (strength, not sparsity)

In regime L the substitution is valid, non-circular, and arms a facet family
(`lambda_p·D_p y` under a finite `lambda_hi`) that the block does **not**
currently contain — C1/C2 *under*-estimate `lambda_i(D_i y)` to over-estimate
`z_i`; lever B needs an *over*-estimate of the same product, which is a
different facet.  Whether that changes the root bound was **not measured** and
is out of scope here: lever B was screened as a *sparsity* lever and it removes
zero nonzeros, so it cannot pay on this front regardless of its strength.
Recorded so it is not lost.

## 4. Lever C — per-link constant substitution

**Verdict: NEGATIVE, and the negative has a closed form.**  Replacing a link's
facets by a constant upper bound `z_p <= max_box OE_p` is sound (any valid
upper estimate of `z_p` keeps `lin_sd` valid) and contributes zero nonzeros.
The constify screen measures the trade directly on all 134 instances
with a delivered row: the per-link point gap
`min_k boxmax(OE_pk) - min_k OE_pk(x*)` at the plain-LP optimum, then, for `K`
links constant-ified in ASCENDING gap order, the EF objective (the root bound
the family delivers) and the resulting row's nnz.

### 4.1 The gap-budget identity (MEASURED, exact on 78/78)

> **`gap_sum == -margin`**, where `margin` is the closed-form vacuity-gate
> margin at the plain-LP optimum.

`|gap_sum + margin| / |margin|`: median 0, p90 0, **max 0** — exact to machine
precision on all 78 instances that have both a probe margin and a positive gap
sum (`interdiction55-3`: 2786 vs -2786; `interKP-500-100-3-1`: 30581 vs -30581;
`interKP-500-100-1-2`: 25888 vs -25888).

The consequence is a *closed-form budget*: **the total strength available for
constant-ification is exactly the gate margin.**  Constant-ifying a set `S` of
links spends `sum_{p in S} gap_p` of it, and when the budget is exhausted the
row is exactly vacuous.  This also says the all-constant row is *precisely* the
weak-duality bound the model already implies — no strength, by construction.

### 4.2 There is no free link

| | value |
|---|---|
| links across the 134 instances | 24 297 |
| links with a zero point gap ("nonzeros but no strength") | 1 229 = **5.06 %** |
| ... but concentrated in **4 instances** (`nexp`, `n3div`, `mine`, `reblock`) | 4 of 134 |
| links with **no finite constant at all** (unboundable facet) | 6 135 = **25.25 %** |
| `gap_med / (\|margin\|/nl)` — 1.0 = perfectly uniform gaps | **1.004** |

The gaps are *uniform*: every link carries the same ~`1/nl` share of the
budget.  The screening premise of lever C — "links with near-zero gap carry
nonzeros but no strength and are free to constant-ify" — is **empirically
empty** on all 130 SD-active instances.

And in regime B constant-ification is **structurally unavailable**: with no
finite `lambda_ub`, OE1's box maximum is `+inf`.  Measured on general30:
`constifiable=0 unboundable=10` on every instance of the family.

### 4.3 The bound/nnz curve

`K` chosen as a fraction of the constant-ifiable links, ascending gap order.
"bound kept" is `(EF_K - vacuous level) / (EF_0 - vacuous level)`:

| K / nl | n | bound kept (median) | went vacuous | nnz vs K=0 (median) |
|---|---|---|---|---|
| 25 % | 82 | **0.576** | 6 | **0.921** |
| 50 % | 82 | 0.000 | **59** | 0.836 |
| 75 % | 82 | 0.000 | 77 | 1.000 |
| 100 % | 82 | 0.000 | 78 | 1.000 |

**8 % of the nonzeros for 42 % of the root bound**, and past 50 % the row is
dead on 59 of 82.  Flagships, with root bound before/after:

| instance | nl | nnz | EF bound (K=0) | K=25 % | K=50 % |
|---|---|---|---|---|---|
| interdiction55-3 | 55 | 156 → 149 | **535.468** | 381.916 (K=13) | vacuous |
| interKP-500-100-3-1 | 500 | 1197 → **1366** | **2769.868** | 558.880 (K=125) | vacuous |
| interKP-500-100-1-2 | 500 | 1179 → 1152 | **5747.579** | 3790.245 (K=125) | vacuous |

Note `interKP-500-100-3-1`: constant-ifying a quarter of the links **raised**
the nonzero count from 1197 to 1366 while destroying 80 % of the bound — the
mixture shifts and the accidental cancellations at the full dual optimum stop
happening.  The lever is not even monotone in the quantity it targets.

Per family, K=25 % bound kept / vertex share: interKP 0.540 / 0.254,
OR 0.234 / 0.108, K 0.718 / 0.350, interdiction 0.597 / 0.378,
K5030 0.649 / 0.300, weish 0.836 / 0.571.  The regime-B families
(general20/30, normalClique, plusBCP) have no constant-ifiable link at all.

### 4.4 The four exceptions prove the rule

Instances where K=25 % keeps `>= 0.95` of the bound — and what it saved:

| instance | nl | K | bound kept | nnz before → after |
|---|---|---|---|---|
| mine-90-10_50_50 | 2 | 1 | 1.0000 | 820 → **820** |
| n3div36_0_100 | 60 | 15 | 1.0000 | 24392 → **24392** |
| nexp-150-20-8-5_0_100 | 1166 | 291 | 1.0000 | 16717 → **16717** |
| reblock115_50_50 | 2 | 1 | 1.0000 | 800 → **800** |

**On all four the nonzero count does not move at all.**  These are the
regime-B miplib-derived instances whose row is `base_dy` plus bound
multipliers; their links' columns are either shared or already absent from the
row, so removing the facets removes nothing.  Where constant-ification is
free it saves nothing; where it would save something it is not free.

The earlier top-K warning from `sd_aggregation.md` (partial aggregation:
non-monotone, catastrophic middle, `OR30x250-0.50_7` 2.9 s at K=25 → 221.9 s at
K=125 → 34.0 s at K=250) is consistent and was respected — selection here is by
measured per-link gap, ascending, and it still fails, at the *bound* stage,
before any delivery could be attempted.

## 5. Why sparsification cannot work here (the mechanism)

Four facts, each measured, that compose into one statement:

1. **The support is a union of minimal pieces.**  One `lambda` column and one
   private `x` column per link on 163 of 243 instances; `expr_med = 1`.  There
   is no redundancy to squeeze — `agg_nnz ≈ 3·nl` and each third is already
   irreducible.
2. **The blocks are mutually pinned.**  `dl'y` (a third of the row) sits on the
   same columns as `supp(D)` (100 % overlap), so neither `base` nor the C1/C2
   facets can be removed to free those columns; `base` enters every family
   member at multiplier `mu_0 = 1` and has no `alpha` freedom at all.
3. **Removing a nonzero requires a per-link VERTEX, and the vertices are
   vacuous.**  The `C_p` coefficient `(alpha_1 Ul_p + alpha_2 Uh_p)` vanishes
   only at `alpha_2 = 0`, the pure-OE1 vertex — measured vacuous on 81 of 134;
   pure OE2 vacuous on 51 of 78; pure C2 vacuous on 47 of 47.  Meanwhile
   75–89 % of regime-L links genuinely mix two families at the dual optimum.
4. **The strength budget for any box-constant relaxation is exactly the gate
   margin** (`gap_sum == -margin`, exact on 78/78), and it is spread uniformly
   across links (`gap_med · nl / |margin| = 1.004`).  There is no concentrated
   strength to keep while dropping the rest.

Together: **the delivered row's nonzeros are not slack, they are the row.**  It
is a joint aggregate over `nl` links and up to four facet families, and every
column carries a `1/nl`-ish share of the bound.  This is the same conclusion
the node investigation reached from thinning (95 % of the violation for 10 % of
the nonzeros), now derived from the row's algebra and confirmed on the whole
population rather than one instance — and it says the result is structural, not
a property of one delivery channel.

## 6. Recommendation

**Close the front.  Do not implement A, B or C; do not run a performance
sweep.**  The dense-carrier tax on the root row is real and is worth attacking,
but *not* by making this row sparser — that has now been shown impossible
within the family, twice (thinning, and this file's three algebraic routes).

What remains open, in the order the evidence supports:

1. **Reduce the number of delivered rows, not their width.**  The census shows
   the corners are 0.34–0.39× the aggregate's nnz and, per §2.1, mostly
   vacuous: OE1 vacuous on 81 of 134, C2 on 47 of 47.  **A vacuous corner is a
   dense permanent row that provably cannot move any bound.**  That is a
   measurable, purely subtractive change with a read-only gate already built
   (the family-pure EF), and it is the one lever this investigation found that
   is not closed.  Caveat that must be respected: `sd_aggregation.md` records
   the corners as worth `2AP` going 1.55 → 0.94 *when the aggregation is
   vacuous* (137 of 270 there), so any gate must key on the family-pure EF
   bound, not on the corner's mere presence, and must be measured on the
   47-instance gate-vacuous population separately.
2. The regime-B rows are `base_dy` + bound multipliers — model data. If those
   are worth attacking it is a *reformulation* question (does the KKT model
   need a dense `dl'y` row at all?), not an aggregation question.
3. Lever B's over-estimator of `lambda_p·D_p y` under a finite `lambda_hi`
   (§3.4) is a candidate *strength* lever the block does not currently contain.
   Unmeasured; not a sparsity lever.

## 7. What was built, and its state

Two default-off instruments, verified log-identical when off, both removed
since: the nonzero census (`[sd-nnz]` / `[sd-nnz-row]` / `[sd-active]` — the
§1 decomposition and the facet-mixing histogram; print-only) and the
constify screen (`[sd-constify]` — per-link gaps and the bound/nnz curve over
`K`; `[sd-family]` — one EF per fully-covered facet family; extra side LPs,
nothing delivered).

`HighsSdTemplate::base_group` / `census_base_group_support` (removed with the
census) were **diagnostic-only** provenance for the base form's three algebraic blocks,
filled by `setup_sd_aggregate_root_template` and pushed through the affine
presolve map group-wise by `remapSdTemplate` under the census knob.  No solver
decision keyed on either; nothing else read them.

Validation:

- `ctest` **40/40 green**.
- **Knob-off log identity** against a clean `bilevel` build (`bf8471f15`, own
  worktree + own build, binary and all `libhighs.so*` pinned): 10 instances
  across all families — `interdiction55-3`, `interKP-500-100-3-1`,
  `general30-20-10-20-20-9`, `2AP05-1`, `OR5x250-0.50_9.dat-50`,
  `lseu-0.900000`, `plusBCPIns_8_7_1`, `normalClique50-70-3`, `xuLarge900-9`,
  `K5030W09.KNP`.  **Node counts identical on 10/10** (114 / 4939 / 1283 /
  20057 / 1088 / 23948 / 1793 / 0 / 53 / 0 — the same numbers
  `sd_node_aggregate.md` §5.1 records), objectives and bounds identical; the
  only diffs in the whole logs are wall-clock seconds in the timing breakdown.
- Both screens verified read-only: the census is print-only, and the constify
  screen's extra LPs run on private `Highs` copies of the plain LP.

Reusable, regardless of this file's verdict:

- **the nonzero census** — attributes any SD row's support to
  `lambda` / `C` / `D` / base blocks over 434 instances in one read-only
  sweep, and yields the regime-L/regime-B split, which predicts the row's
  shape better than family name;
- **the `gap_sum == -margin` identity** — a closed-form, LP-free budget for
  any box-constant relaxation of the block, exact on 78/78;
- **the family-pure EF** — an O(1)-per-family read-only test of whether a
  regime corner carries any bound at all, which is exactly the gate the
  vacuous-corner lever of §6 needs;
- **the facet-mixing histogram** (`[sd-active]`) — retires any facet-selection
  idea on the 57 of 134 instances where every link is already at a vertex.
