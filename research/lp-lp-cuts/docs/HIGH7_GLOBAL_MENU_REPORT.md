# Seven-case global-menu and late-floor screen

The passive global menu works at positive-depth nodes, but this seed-0
screen does not support enabling it automatically. Unit-menu time is
essentially unchanged from the control; the slack-plus-radial menu is
slower. Moving the radial floor to the end of root processing recovers
most of the imkp regression, but loses an OR solve when used alone and
still gives a slower seven-case combination with the menu.

This is an exploratory delivery experiment, not a repeated-seed performance
result. The stronger prior static-bundle evidence remains mixed: see
[the repeated OR15 report](SLACK_EXCHANGE_REPEAT_REPORT.md) and
[the imkp extension](IMKP_HIGH_CONIC_REPORT.md).

## Coverage and audit

All seven coefficient-selected eligible LUNGO models were retained:
the five 15-resource `OR30x100-0.50_*.dat-50` cases and imkp
`pb6.dat-50` / `sento1.dat-50`. No family-name or item-count exclusion was
introduced to hide regressions. All runs use LP–LP, seed 0, a 300-second
instance clock including preparation, three concurrent jobs and one solver
thread. Configurations run sequentially. Branching and plunge settings are
unchanged; `HBS_PLUNGE` is absent from every recorded environment.

The immutable executable and actual private shared library are from
`552052116cbee0530115e023061b4792f3de9e11`. Independent read-only review
rechecked all pin-manifest and input-manifest SHA-256 entries, all 56 raw
logs, their raw environment headers and parameter files, final solver
statuses/times against the saved analysis, exactly one runner completion
marker per log, and all 48 actual-configuration known-optimum preflights.
The campaign audits report no status/reference/pair disagreement. There
are two ordinary timeouts, no crashes or numerical-failure statuses.

Sources:
[42-log menu screen](../results/high7_global_menu/analysis.json),
[14-log late-floor screen](../results/high7_late_menu/analysis.json), and
[independent combined audit with raw-log hashes](../results/high7_menu_independent_audit/audit.json).
The two campaigns were completed and finalized before this review.

## End-to-end comparisons

Each ratio is candidate shifted geometric mean divided by comparator,
at shifts 1 / 10, over their common solved set. Smaller is faster. Gained
and lost solves are shown separately; they are excluded from that common
set. Faster/slower counts also use the common solved set.

| Candidate / comparator | Solves | Common | Ratio 1 / 10 | Faster / slower | Gained / lost |
|---|---:|---:|---:|---:|---|
| Static unit / control | 7 / 7 | 7 | 0.997095 / 0.996748 | 5 / 2 | none |
| Static slack + early radial / control | 7 / 7 | 7 | 0.991247 / 0.982835 | 4 / 3 | none |
| Unit menu / control | 7 / 7 | 7 | 1.006377 / 1.006256 | 3 / 4 | none |
| Slack menu + early radial / control | 7 / 7 | 7 | 1.112718 / 1.104266 | 3 / 4 | none |
| Unit menu / static unit | 7 / 7 | 7 | 1.009309 / 1.009539 | 2 / 5 | none |
| Slack menu + early radial / static slack + early radial | 7 / 7 | 7 | 1.122544 / 1.123552 | 1 / 6 | none |
| Early radial / control | 6 / 7 | 6 | 1.074989 / 1.067106 | 2 / 4 | loses OR_7 |
| Late radial / control | 6 / 7 | 6 | 0.944334 / 0.942185 | 3 / 3 | loses OR_5 |
| Slack menu + late radial / control | 7 / 7 | 7 | 1.066580 / 1.066567 | 1 / 6 | none |
| Slack menu + late radial / late radial | 7 / 6 | 6 | 1.116103 / 1.118498 | 1 / 5 | gains OR_5 |

The cross-campaign comparisons use the same pin, cases and numerical
configuration. They are descriptive sequential measurements, without
alternating timing repeats. For late radial/control, including the timeout
at its 300-second cap reverses the apparent common-set improvement:
the capped-all-seven ratios are **1.062261 / 1.063252**. For late bundle/
late radial the capped ratios are 1.004066 / 1.003118; the gained solve
therefore should not be described as an aggregate runtime improvement.

The full per-case times, including all regressions, are:

| Case | Control | Static unit | Static bundle | Unit menu | Early bundle menu | Late radial | Late bundle menu |
|---|---:|---:|---:|---:|---:|---:|---:|
| OR_10 | 143.61 | 134.69 | 137.14 | 144.06 | 138.74 | 158.41 | 154.49 |
| OR_5 | 139.75 | 116.53 | 134.45 | 125.57 | 145.22 | 300 TL | 160.06 |
| OR_6 | 160.16 | 186.98 | 174.29 | 161.81 | 230.52 | 168.06 | 190.74 |
| OR_7 | 298.17 | 291.82 | 193.43 | 295.09 | 276.74 | 178.15 | 256.51 |
| OR_9 | 195.18 | 189.75 | 176.34 | 211.26 | 183.64 | 201.96 | 223.36 |
| pb6.dat-50 | 25.76 | 25.64 | 31.89 | 25.74 | 34.67 | 25.66 | 25.77 |
| sento1.dat-50 | 77.96 | 88.37 | 101.89 | 83.63 | 97.71 | 77.69 | 84.70 |

OR abbreviations denote `OR30x100-0.50_<suffix>.dat-50`.
The late-radial OR_5 timeout has a final 0.809% gap; early-radial OR_7
times out at 0.0253%. These are distinct losses.

The OR-only static bundle/control ratios remain 0.898500 / 0.897463,
while the two imkp ratios are 1.271433 / 1.268592. Early bundle-menu
is slower on both groups (OR 1.047587 / 1.047429; imkp 1.297348 /
1.288167). Late delivery is nearly neutral on imkp by itself (0.996342 /
0.996431), but OR_5 still fails. This supports investigating delivery,
not a name-based exclusion from an automatic structural policy.

## Delivery evidence and counter limitation

All nonempty menus map without refusal. Main preparation adds zero rows.
Menu preparation takes 0.016–0.123 seconds in these logs, already charged
to instance time. Every nonempty menu has an actual positive-depth LP
selection event. The unit menu has 6 nonempty cases, first selected at
depths 2–9; the early bundle has 7, depths 3–21; the late bundle has 6,
depths 2–17. `pb6` prepares zero rows without the early radial row; it is
retained as an inactive-menu case, with its preparation cost charged.
The first root LP used as guidance precedes late-floor delivery, so the
early and late bundles do not prepare identical supports or row counts.

**The `menu_first_event_rows` field (originally named `menu_node_rows`) is
a lower bound from the first logged selection event, not a total number
of node insertions.** In the frozen
source, `HighsSeparation.cpp` increments the internal selection counter
on every delivery, but prints `stage=node-selected` only when the atomic
first-depth guard succeeds. The parser sums those printed first events.
Every displayed value of 1 proves at least one actual selected row, and
does not imply that only one row was used during the solve. Full insertion,
aging/reinsertion and per-depth totals cannot be recovered from these
logs. The synthetic aging test provides separate mechanism validation;
these timings do not measure its event totals.

Post-root menu seeding explicitly records zero extra LP solves and zero
direct main-row insertions. Normal node LP reoptimization after selecting
a cut still occurs. No auxiliary separator LP is solved at nodes.

Late-floor delivery occurs once per restart epoch. Both late arms deliver
once on six cases and twice on OR_7 (a restart), rather than making two
different objective-floor certificates. The late bundle remaps its menu
in the second generation without refusal.

## Next experiment

Keep the automatic release selector disabled. Neither a broad menu default
nor a post-hoc family/item threshold is supported by these measurements.

A useful next controlled delivery experiment is to compute the verified
radial floor and conic menu in a private worker, leave the main root model
unchanged, and make the certified objective-floor row eligible through the
same passive global menu only when violated. This isolates the early or
forced-late floor insertion that correlates with the imkp regressions.
It requires its own validity/scope tests and timing campaign; it has no
performance result yet. Keep a matched worker-preparation/conic-menu arm
without transferring the radial row if the cost budget permits, so guide
changes can be separated from objective-floor delivery. Do not describe
the current delayed-floor mode as passive: it explicitly inserts and
re-evaluates the root even when the floor is weak there.
