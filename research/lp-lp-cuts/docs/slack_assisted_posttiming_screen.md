# Slack-assisted OR15 screen and objective-face controls

After the previous native campaigns completed and source mining resumed,
the prepared one-process, no-LP screen generated 72 exactly certified
one-resource slack conflicts from the 31 saved successful full-cone supports.
They cover nine of ten original points. Two single-donor rows have exact
primal witnesses surviving all six stored full-cone units, both constant
radial floors, maximality, and the recorded incumbent cutoff.

This supports a bounded default-off native mechanism experiment. It establishes
no native root-bound or runtime gain. The preceding conic timings remain
mixed, and these Python results cannot override that evidence. No native
files, builds, LP solves, or timing configurations were changed by this task.

## Complete saved-point coverage

The input is the same five 100-item/15-resource instances, two stored points
each. The earlier source stage keeps its literal
`kRoot-kFirst-native-origin-unasserted` provenance. Directions are pooled
per instance, never between instances. Every row uses one resource residual
blocker and a smaller donor set than its successful full-cone seed.

| Instance suffix | Candidate rows | Donor supports | Earlier violated | Root-done violated |
|---|---:|---|---:|---:|
| `_10.dat-50` | 3 | 4:3 | 0 | 3 |
| `_5.dat-50` | 14 | 1:1, 2:5, 3:3, 4:5 | 7 | 7 |
| `_6.dat-50` | 23 | 1:2, 2:3, 3:6, 4:4, 5:8 | 23 | 3 |
| `_7.dat-50` | 29 | 1:1, 3:12, 4:11, 5:5 | 27 | 14 |
| `_9.dat-50` | 3 | 3:1, 4:1, 5:1 | 1 | 2 |

Support notation `d:k` means k rows have d positive donors. Totals are
four single-donor, eight two-donor, 22 three-donor, 24 four-donor and
14 five-donor rows. There are 87 positive violations above `1e-6` among
144 same-instance evaluations. All 72 directions and safe emitted rows,
every stored-point evaluation, and all saved rank-witness evaluations replay
exactly. No LP status or optimality assumption enters their certificates.

The source screen took 5.97 seconds with exact Python rational arithmetic
in one process. This includes mining and artifact preparation, and is not
a native producer-cost measurement. Every multiplied row has 101 nonzeros
(one leader and all 100 follower columns), so smaller donor support does
not make the delivered resource row sparse.

On these original, highly violated full-cone guidance points, maximum raw-row
L1-normalized slack violation is lower than maximum full-unit violation at
every point. For example, `_6` earlier gives approximately 0.11373 versus
0.2, and `_6` root-done 0.11299 versus 1/6. The new family should therefore
be judged by distinct feasible faces and actual native behavior, not larger
violation at the original points.

## Relation to the existing full-cone pool

Three of the 72 rows are dominated by an already saved successful full-unit
support for the same receiver whose donor set is a subset of the candidate's.
Such rows should be filtered before native delivery: the unit conflict plus
the global resource-residual upper bound implies the slack conflict.

For seven candidate supports, a single genuine resource proves that **no**
strict profitable full-cone direction on that identical support exists.
Indeed every covering direction costs at least

```
F_ri * min_(j in D) p_j/F_rj.
```

When this is at least p_i, a full-cone strict improvement is impossible. All
four singleton candidates pass this exact impossibility test. For the other
supports the screen makes no complete full-cone feasibility claim; no new
selector LP was solved. Witness comparisons below concern every **saved**
full-unit row, not the complete closure of every possible conic direction.

## Four fixed source-only witness controls

For each singleton candidate, freeze its receiver and donor coordinates.
Start all other follower coordinates at zero and fill them once in increasing
`p_i/F_9i` order. Every increase is the exact minimum of its gate headroom,
all resource ratios and every affected full-unit residual ratio. A monotone
exact repair first handles tiny original source residuals. There is no search,
LP or numerical optimization package. Every primal row and every saved unit
row is then rechecked exactly.

| Instance / receiver / donor / slack resource | Profit | Tight resource | Slack conflict violation | Both constant floors | Recorded cutoff |
|---|---:|---:|---:|---|---|
| `_5` / y84 / y24 / 3 | 33700.959034 | 6 | 0.040926 | pass | fail |
| `_6` / y54 / y30 / 3 | 26215.833302 | 9 | 0.250116 | pass | pass |
| `_6` / y21 / y55 / 14 | 24528.584020 | 9 | 0.367555 | pass | pass |
| `_7` / y86 / y26 / 14 | 30901.305835 | 9 | 0.136408 | pass | fail |

All four pass all original common linear constraints, every saved full-unit
row for their instance, and the maximality necessary union through the exact
listed resource equality. Raw resource indices are in the saved native order.
The two `_6` witnesses pass the exact uniform floor approximately 22991.093323,
the exact optimized weighted floor approximately 24474.335357, and the
recorded reference cutoff 26443.0020662.

Their independent strict direction certificates are:

- Receiver y54, donor y30, slack resource 3: alpha=`259/176`, profit gain
  `1673/11`. Covering all resources with this donor would require alpha at
  least `550/89`, costing `272800/89`, above receiver profit 882.
- Receiver y21, donor y55, slack resource 14: alpha=`42/37`, profit gain
  `4721/37`. Full coverage would require alpha at least `27/14`, costing
  `2295/2`, above receiver profit 803.

Thus these are concrete witnesses beyond the stored full-cone unit pool,
constant floors and maximality within the recorded objective cutoff. They
do not rely on an integer leader or follower variable.

## Pointwise-policy and overlap limits

All four fixed controls fail the complete pointwise uniform-radial response
condition. At the two `_6` availabilities, its feasible follower-response
values are approximately 32442.888444 and 31667.462092, respectively. This
does not prove strengthening beyond that complete policy-value condition,
its full cutoff union, or every prior policy/CGLP closure. The two constant
objective floors are a weaker comparison.

Conversely, none of the 23 `_6` slack rows separates the four saved conic-rank
endpoint/objective-face witnesses. At objectives 26000 and 26400 the maximum
slack violation is negative, approximately -0.24188 and -0.24804. The observed
geometries therefore do not establish dominance between these two candidate
extensions. The analytic two-item strictness control remains valid and is
replayed separately.

## Artifacts and deferred extension

`posttiming-screen.json` contains all 72 exact directions, source points,
safe binary rows, original-point and rank-face evaluations. `analysis.json`
contains classifications, all four exact fill traces, their full feasibility
checks, and source hashes. Replay:

```bash
python3 -S research/lp-lp-cuts/scripts/prototype_slack_assisted_conic.py --replay research/lp-lp-cuts/results/slack_assisted_conic/posttiming-screen.json
python3 -S research/lp-lp-cuts/scripts/analyze_slack_assisted_screen.py --replay research/lp-lp-cuts/results/slack_assisted_conic/analysis.json
```

The prepared `--include-failed-selector-supports` mode has **not** run.
Positive sparse supports from nonprofitable full selectors may also yield
slack-assisted directions after independent recertification; this is needed
for the analytic two-item case. The current census used only 31 successful
seed supports and should not be represented as evidence for that extension.

A cheap native implementation can compute the largest and second-largest
resource cover ratios once per fixed-ratio donor base; only a unique largest
ratio can correspond to a genuinely overloaded omitted resource. Retain
separate strict profit and outward coverage certificates, a bounded candidate
pool, duplicate/dominance filtering, and exact or safely weakened integer-row
delivery. Actual producer cost, objective-bound gain and end-to-end value
remain native experiments.
