# LUNGO target analysis for primal response cuts

Read-only inspection on 23 October 2026. No benchmark, solver build, database
ingest, dashboard edit, or mutation of the evaluation repository was performed.
The evaluation repository's `AGENTS.md`, curated-benchmark skill, run how-to,
benchmarking protocol, and measurement reference were read before analysis.

## Recommended first target

Start with the packing-interdiction subset below, adding the proposed policy
content to the **default configuration**. The first four are small enough for
cheap auxiliary packing LPs and are already materially expensive under defaults.
The last two provide hard instances on which a bound improvement could change
the solved count. All six belong to LUNGO.

```text
pb6.dat-0
pb6.dat-50
sento1.dat-0
sento1.dat-50
OR5x100-0.25_5.dat-0
OR5x100-0.25_7.dat-0
```

This is a mechanism-based candidate subset selected before observing the new
cut's timing results. It is not a representative sample of all LUNGO families.
The analysis recommends a test, not an established performance gain.

## Set and references actually available

The authoritative selection is
`/home/tkleinert/repositories/bilevel-benchmarks/instance-sets/lungo.txt`.
It contains **264 instances** and is explicitly not a subset of curated-434.
Its selection rationale, family/stratum membership, and census data are in
`lungo.md`, `lungo.csv`, and `lungo.json` in the same directory.

An existing directory holding the full selected instance pairs is
`/home/tkleinert/bench-campaigns/rejleaf-lungo-20261020/instances`.
The paths resolve into the local BOBILib collection. The earlier study's
equivalent complete directory is
`/home/tkleinert/bench-campaigns/bobilib-studies-20261011/instances-v2`.
Each benchmark uses `-r lp-lp`: original integer/binary instance variables are
relaxed to continuous variables. These should be described as the LP–LP
benchmark versions of BOBILib instances, not as originally continuous models.

The live database was opened as
`file:/home/tkleinert/repositories/bilevel-benchmarks/results/runs.db?mode=ro`.
Its newest tagged ordinary single-thread baseline is `fbbt-dualfix2-300`, dated
7 October, but that run covers curated-434 and therefore cannot be used alone
as a full-LUNGO reference. The applicable recorded studies are:

| Configuration | Recorded run | Commit | Coverage | Budget |
|---|---|---|---:|---|
| defaults | `studies-default-300` | `2d5e3a82c2fd0ee2b1556f3e607ce7c0440821c7` | 249 original v1 instances | 300 s, jobs 3, solver threads 1 |
| defaults, added hard stratum | `studies-default-300-tl` | same | 25 | same |
| literature, most recent full set | `rejleaf-base-lungo-lit-300` | `35aeacc57aa474a07249c3fae2376df76d4a59d4` | 264 | same; `--preset literature` |
| literature, issue-36 fix | `rejleaf-lungo-lit-300` | feature of the preceding reference | 264 | same |

The default reference for the current 264 is the union of the two default
studies, **filtered to the LUNGO list**: v1 had ten OR examples removed during
v2 selection, so simply pooling all their logs would yield 274, not 264.
The default studies have 239 solved / 25 time limits on LUNGO v2. The latest
literature reference has 196 solved / 68 time limits. Neither study is tagged
as the permanent `baseline`; describe them as the applicable recorded study
reference. The full-collection census used jobs 4 and was intended for selection
and classification, so its times are not the matched timing reference here.

The default pins are under `/home/tkleinert/bench-pins/studies-default-300/`
and `studies-default-300-tl/`; the literature pin is under
`/home/tkleinert/bench-pins/rejleaf-base-lungo-lit-300/`. The corresponding
database `solver_args` are `-r lp-lp -t 300 -j 1`, with the literature preset
added only for that configuration; recorded `env_knobs` are `{}`.

## Why these packing examples fit a cheap response family

Reading their original MPS/AUX files establishes the packing form

\[
 \max_y p^\top y\quad\text{s.t.}\quad
 Wy\le b,\quad 0\le y_j\le1-x_j,\quad x\in[0,1]^n,
\]

with nonnegative resource coefficients \(W\). Leader packing/budget rows are
separate. The AUX follower objective stores negative profits in the original
minimization convention; the native solver internally stores the follower
objective in maximize convention. Verify signs against that interface when
implementing the cut.

For any \(q\in[0,1]^n\) with \(Wq\le b\), the affine response

\[
 T_j(x)=q_j(1-x_j)
\]

is original-follower feasible for every leader box point: each coordinate is
between zero and its interdiction cap, and \(WT(x)\le Wq\le b\).
Consequently,

\[
 p^\top y\ge\sum_jp_jq_j(1-x_j)
\]

is a globally valid linear follower-optimality cut. At a selected LP point
\((\hat x,\hat y)\), the strongest cut in this diagonal-policy family solves
one packing LP

\[
 \max\left\{\sum_jp_j(1-\hat x_j)q_j:Wq\le b,\ 0\le q\le1\right\}.
\]

This uses only original follower resource rows and leader **boxes**, and does
not impose leader constraints on competitor responses. It is an established
interdiction-policy principle; the research question here is whether this
specific, inexpensive native separator supplies useful missing content over
the existing default relaxation.

For a node with valid leader lower bounds \(\ell\), choose
\(0\le q\le1-\ell\), \(Wq\le b\), and use
\(T_j=q_j(1-x_j)/(1-\ell_j)\) when \(\ell_j<1\), with zero response for a
coordinate fixed to one. The separation objective uses weights
\(p_j(1-\hat x_j)/(1-\ell_j)\). These are local cuts if their construction
uses node bounds. Updating this family is potentially cheaper than a full
Farkas synthesis LP with one multiplier for every follower/domain-row pair.

No optimal-face enumeration or auxiliary solve was run for this report.

### Inexpensive strengthening using original follower resource rows

The diagonal policy discards the selected response. A different primal
consequence uses an improving **exchange** between two follower coordinates.
For positive-profit items \(j\ne k\), find \(\alpha>0\) satisfying

\[
 W_{rk}\le\alpha W_{rj}\quad\text{for every follower resource row }r,
 \qquad p_k>\alpha p_j.
\]

At a follower optimum, \(y_j>0\) and
\(s_k=1-x_k-y_k>0\) cannot hold simultaneously: a sufficiently small step in
direction \(e_k-\alpha e_j\) preserves every resource row and cap while
strictly increasing follower profit. Thus

\[
 \{y_j=0\}\ \vee\ \{s_k=0\}
\]

is a valid original-follower optimality disjunction. Since both nonnegative
quantities have upper bounds one, the cover inequality

\[
 y_j+s_k\le1\quad\Longleftrightarrow\quad y_j-y_k\le x_k
\]

is valid for every bilevel-feasible point. It has only three nonzeros and needs
no auxiliary LP. It involves individual follower coordinates and may provide
different content from a follower-objective cut. The proof uses every genuine
follower resource row and original variable boxes, with no leader rows. It
does not apply to models with additional unverified follower equalities or
other rows. Strict profit improvement is essential; equal-density/tied pairs
must not be used to remove optimistic alternatives.

One can certify a pair using
\(\alpha=\max_r W_{rk}/W_{rj}\), rejecting any row with
\(W_{rj}=0<W_{rk}\). Use a conservative scaled numerical margin when checking
strict profit improvement and recheck every coefficient. A zero-resource
positive-profit coordinate is a separate singleton-blocker case.

A static scan of the actual coefficients found these numbers of strict pairs
at a relative margin of \(10^{-8}\), without solving any LP:

| Instance | Strict exchange pairs |
|---|---:|
| `pb6.dat-0` | 13 |
| `pb6.dat-50` | 31 |
| `sento1.dat-0` | 175 |
| `sento1.dat-50` | 347 |
| `OR5x100-0.25_5.dat-0` | 420 |
| `OR5x100-0.25_7.dat-0` | 483 |
| `interKP-500-100-2-2` | 124,196 |
| `interKP-500-100-4-2` | 123,489 |

For the one-resource instances the condition is the ordinary strict profit
density ordering. Sort once and separate violated pairs, with an efficacy cap
on emitted rows. Adding all approximately 124,000 rows eagerly would defeat
the inexpensive-separation goal. For multiple resource rows, precompute only
certified pairs. A local version can use tighter valid bounds \(U_j\) and
\(S_k\) in \(y_j/U_j+s_k/S_k\le1\); zero bounds make the disjunction
redundant. Cuts using local caps remain node local.

This is an established improving-direction / blocker-disjunction construction,
not a first-in-literature claim. Its potential value is a cheap native
specialization with analytically certified resource dominance. The static
pair counts show applicability; they do not show violation at actual search
points, bound improvement, or runtime benefit.

## Target sizes and recorded difficulty

Sizes below were read from MPS columns/bounds and AUX follower-row membership.
They are original, pre-presolve counts. Every listed packing leader coordinate
has an explicit finite `[0,1]` box; every leader coordinate links to its
corresponding follower cap. The MPS bound types were interpreted after relaxing
integrality.

| Instance | Leader / follower variables | Original follower rows | Default time / nodes | Default final gap |
|---|---:|---:|---:|---:|
| `pb6.dat-0` | 40 / 40 | 69 | 2.47 s / 5,075 | 0.00873% |
| `pb6.dat-50` | 40 / 40 | 55 | 31.29 s / 71,899 | 0.00907% |
| `sento1.dat-0` | 60 / 60 | 89 | 12.40 s / 24,536 | 0.00997% |
| `sento1.dat-50` | 60 / 60 | 75 | 109.20 s / 146,687 | 0.00994% |
| `OR5x100-0.25_5.dat-0` | 100 / 100 | 104 | 300 s / 673,306 | 8.18% |
| `OR5x100-0.25_7.dat-0` | 100 / 100 | 104 | 300 s / 706,547 | 4.19% |

For `pb6.dat-50` the follower rows are exactly 15 positive resource rows and
40 interdiction caps; `sento1.dat-50` has 15 resource rows and 60 caps.
The OR5 examples have four follower resource rows and 100 caps. Their linked
leader/follower matrix is sparse: the inspected OR5 model has 800 MPS entries
including the objective, versus approximately 1.46 million for the inspected
`xuLarge1000-7`. Thus packing-policy separation can have a small auxiliary LP
even when the native KKT search has hundreds of thousands of nodes.

Additional hard candidates after the first subset:

| Instance | Structure | Default / literature observations |
|---|---|---|
| `OR30x100-0.50_6.dat-50` | 100 + 100 variables; 15 follower resource rows + 100 caps | defaults TL, 4.21% gap, 405,691 nodes; literature 97.08 s, 447,162 nodes |
| `OR30x100-0.50_7.dat-50` | same dimensions | defaults TL, 1.25% gap, 406,808 nodes; literature 208.32 s, 919,910 nodes |
| `OR10x500-0.50_10.dat-50` | larger packing case | both TL; defaults 2.62% gap versus literature 4.08% |
| `interKP-500-100-2-2` | 500 + 500 variables, 501 follower rows | defaults 21.66 s / 676 nodes; literature 37.26 s / 54,853 nodes |
| `interKP-500-100-4-2` | same dimensions | defaults 12.19 s / 670 nodes; literature 43.96 s / 34,211 nodes |

The OR30 examples are useful warnings that more default machinery can hurt a
specific instance. A new cut should be evaluated on top of a chosen matched
configuration, not attributed the difference between defaults and the much
broader literature preset.

## Less attractive first targets

- **Whole-box vertex envelopes:** 40, 60, 100, 500 or 1,000 independently
  linking leader coordinates make full `2^n` enumeration infeasible. The
  inspected generalized instance `general30-30-10-20-20-2` has only ten linking
  coordinates despite 50 leader variables, so projection helps, but even 1,024
  follower LPs would be hard to justify against a 2.59 s default solve. Local
  boxes with genuinely few varying relevant coordinates are a separate case.
- **Dense Xu families:** `xuLarge1000-7` has 1,000 leader and 1,000 follower
  variables, all leader variables linking, and roughly 1.46 million MPS
  entries. `bmilplib_460_8` has 460 + 460 variables and about 309,000 entries.
  Unrestricted response-map synthesis is unlikely to pay for itself without
  substantial sparsity or block restrictions.
- **Network tree/rndgraph:** the current native source already has default-on
  gated-network strategy-value cuts, exact tree DP/Kelley closure, and cyclic
  small/near-whole candidate regions in `strategy_cuts.{h,cpp}`. Their absence
  in the literature preset explains much of the network timing difference;
  reimplementing that content would not add a new mechanism. The packing
  policy above targets a distinct structure, not the existing gated-network
  detector.
- **Assignment scaling:** `2AP05-*` has 25 + 25 variables, but follower rows
  encode equalities through paired inequalities. Multiplying an incumbent
  assignment by `1-x` destroys these equalities; the packing proof does not
  apply. Default times are only about 1–4 s.
- **`enigma-0.500000`:** small dimensions (50 + 50), all finite boxes, and
  40,141 default nodes make it superficially tempting. However, all 21 follower
  rows are equalities, no complementarity cuts were added in 3,586 calls, and
  the historical log contains many rejected heuristic points with original
  row/complementarity violations. It needs its own feasibility-preserving
  transformation and careful validation rather than the packing template.
- **Sub-second examples:** LUNGO's smallest follower models have ten variables
  but default times of 0–0.03 s. They are appropriate correctness controls,
  not credible sources of significant runtime improvement.

## Existing cut evidence and comparison discipline

The recorded default `pb6.dat-50` and `sento1.dat-50` logs show 71 and 77
complementarity cuts, respectively, delivered as root pooled intersection
cuts. They then explored 71,899 and 146,687 nodes. `OR5x100-0.25_5.dat-0`
reports 43 complementarity cuts and 9,611 separator calls. These are reasons
to test distinct value-policy content; cut counts alone do not establish
that the old cuts were useful or that more cuts will help.

The historical `rootcuts-300` experiment was negative overall and especially
on Xu families. Its comparison changed root and node separation scope at
once and used an older solver, so it is not a clean estimate of the proposed
policy family's effect. Its durable warning is that node reductions do not
pay for arbitrary separation overhead and that root-state perturbations can
change tree trajectories.

Use a pinned candidate binary and libraries, at most three concurrent
single-threaded jobs, and the same 300 s budget and selected names as the
reference. Any new on/off timing comparison should isolate the feature on
the same solver base; the older studies locate targets and provide historical
context. Current branch code and modern default behavior may differ from
`2d5e3a82c`. Keep these comparisons distinct.

Correctness precedes timing: verify original objectives and statuses against
known references / the CPLEX SOS1-KKT reference where available; inspect
primal-beats-proven-dual violations. Report both shifts 1 and 10 on the common
solved subset, plus gained/lost solves and timeout bound/gap progress. For a
claim on the selected subset, retain its full predeclared membership, including
instances that regress. Repeat close timing outcomes on an idle machine;
incumbent changes on timeout and tiny changes in elapsed time are not, by
themselves, evidence of a significant cut improvement.

## Database query recipe

Use Python's `sqlite3.connect("file:<absolute-path>?mode=ro", uri=True)` or
SQLite's read-only CLI. No ingest or dashboard export is required. Queries
used to identify references include:

```sql
SELECT id, label, dirname, date, git_commit, time_limit, jobs,
       solver_threads, instance_dir, solver_args, env_knobs, notes, tags
FROM runs
WHERE ',' || COALESCE(tags, '') || ',' LIKE '%,baseline,%'
ORDER BY date DESC;

SELECT id, label, date, git_commit, time_limit, jobs, solver_threads,
       instance_dir, solver_args, env_knobs, solver_path
FROM runs
WHERE label IN ('studies-default-300', 'studies-default-300-tl',
                'rejleaf-base-lungo-lit-300', 'rejleaf-lungo-lit-300');

SELECT r.label, i.instance, i.status, i.primal, i.dual, i.time_s,
       i.nodes, i.gap_pct, i.root_sep_rounds, i.root_sep_cuts,
       i.lp_iterations
FROM instance_results AS i
JOIN runs AS r ON r.id = i.run_id
WHERE r.label IN ('studies-default-300', 'studies-default-300-tl',
                  'rejleaf-base-lungo-lit-300')
  AND i.instance IN ('pb6.dat-0', 'pb6.dat-50',
                     'sento1.dat-0', 'sento1.dat-50',
                     'OR5x100-0.25_5.dat-0', 'OR5x100-0.25_7.dat-0')
ORDER BY i.instance, r.label;
```

For a full-set aggregation, read `lungo.txt` and filter instance membership
explicitly before combining the two default runs. The selected names are
disjoint between those two runs, but the union contains the removed v1 OR
examples as well as v2 additions.
