# OR810 historical-reference curation review

The first full-census audit reported three conflicting historical reference
envelopes, affecting both new arms. Every offending lower endpoint came from
three July runs already carrying the exact `invalid` tag and explicit notes
dated September 25 saying not to use their objectives or solved counts:
`fbbt-bridge-off`, `fbbt-bridge-on-stats`, and
`row-basis-invariance-full434`. Their relaxation metadata explicitly says
LP-LP. The collector erroneously ignored their validity curation.

The correction in `264afbff4` rejects every endpoint of every exactly
invalid-tagged run, regardless of whether it agrees with the new results.
Complete original rows, endpoint values, notes, tags and database provenance
remain in the collector's rejected evidence. There is no timing/outcome-based
reference selection. It also rejects invalid-tagged evidence that caused no
conflict: the original all-810 collector accepted 246 such rows from ten labels
across its two databases.

| Instance | Original conflicting lower | Corrected historical interval |
|---|---:|---:|
| OR10x100-0.50_1.dat-50 | 26853.1163738 | [25413.4392398, 25413.4392398] |
| OR30x250-0.25_9.dat-0 | 49242.8273592 | [35793.318984, 48270.0065043] |
| OR5x100-0.50_3.dat-50 | 27763.2913953 | [27725.1412654, 27725.141265] |

The final interval's endpoints differ below reporting/tolerance precision.
Applying existing invalid curation and the unchanged previously audited
35-case supplement leaves no reference-envelope conflicts across all 810.
Both new arms' endpoints on these three cases agree with the corrected
intervals. This does **not** resolve the separate two AUTO infeasibility flips;
those remain soundness blockers. No performance conclusion or finalization
follows from this reference correction.

The read-only [review.json](review.json) records original audit-file hashes,
all invalid rows responsible for the three conflicts, new endpoints,
all-810 corrected-envelope checks and complete database-history comparisons.
The original audit directory and archive were not overwritten or rerun by
this investigation. The corrected collector's 15 synthetic controls pass,
including exact-tag boundaries and retention of rejected provenance.

The initial seven-field history check found all canonical rows preserved
(282 live labels, 508 task labels). Extending comparison to every stored
instance-result column exposed an unrelated historical parsing difference:
96 labels differ in `root_gap_pct` and/or `root_share_pct`. All other result
fields and instance membership match. The 425 root-share differences are
floating-point roundoff, at most 2.85e-14. There are 373 root-gap differences,
330 above 1e-6 across twelve labels; twelve run `eval_json` aggregates differ.

The current parser source is identical in both repositories. The task database
reflects the September 27 parser correction `a2ed4edd8`, reading NEW-format
root incumbents from the node-zero tree row rather than the earlier heuristic
table; some canonical derived statistics retain the older definition. For
example, `logstack-300` on `rndgraph-50_1-3-3_002` has old root incumbent 14,
node-zero incumbent 9.0625 and proven optimum 9, explaining 55.5556% versus
0.69444%. This is not a change in the historical solve result.

Before any export, preserve complete database backups and explicitly reconcile
these historical metrics and aggregates. Restoring the canonical historical
root/statistic fields plus `eval_json` preserves the published values while
adding only the new experiment. A historical parser refresh instead needs an
explicitly reviewed disclosure. This investigation changed neither database,
performed no solves/builds, and published no dashboard metadata.
