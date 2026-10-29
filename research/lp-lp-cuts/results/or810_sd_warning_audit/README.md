# OR810 SD delivery warning audit

The completed810-case AUTO/NONE census is **not certified for performance
conclusions**. Two AUTO runs report infeasible against feasible NONE solutions:
`OR5x100-0.75_1.dat-50` and `OR30x500-0.75_5.dat-0`. The former exercises the
two-resource vector objective row; the latter has500items and no automatic
density delivery. Both reproduce on the immutable `4b8b86f00` executable.
This archive independently checks the vector row on the former instance.
It is a diagnostic artifact, not a replacement census or a corrected timing.

The AUTO and NONE model/log snapshots were produced by root-owned diagnostic
runs on2026-10-29. The model dumps precede the root SD aggregation hook.
The exact checker launches no LP, native solver or build. Reproduce it with:

```sh
python3 -B research/lp-lp-cuts/results/or810_sd_warning_audit/verify_vector_row_exact.py
```

The NONE solution has only three fractional leader coordinates. Solving its
three binding leader-budget equations with rational arithmetic gives:

| Variable | Exact value |
| --- | --- |
| `x9` | `434366847/451154812` |
| `x30` | `192666227/451154812` |
| `x97` | `253840093/451154812` |

Set the corresponding follower values to `1-x` and retain the integer
coordinates. The resulting rational point satisfies **all206 AUTO linear
constraints and all502 variable bounds exactly**. Every follower variable is
at its gate's available upper bound `y_j=1-x_j`; with positive profits and
resource feasibility, this is a true follower optimum. An independently
constructed exact dual certificate for the leader packing LP gives the same
objective:

`2789531163159/225577406 = 12366.181580964718...`.

The delivered vector row in the exported model has lower side
`12366.1815809618`. Its exact slack at this point is positive:
`1645427273/563943515000000000 = 2.91771645428e-9`.
Thus the vector objective inequality does not exclude this exact optimum.
The MPS writer rounds floating sides; the positive margin exceeds the
exporter's final-place rounding. This certificate pertains to the exported
model. It does not assert that later generated SD rows are valid.

The checker writes the complete rational point and certificate JSONs, with
input SHA256 hashes. Root's separate diagnostics isolate the failure to SD
EF aggregation and coefficient dropping during permanent-row delivery.
The native transactional fix and its regression tests are separate work;
they remain unbuilt/unrun when this archive is prepared. No arbitrary
padding or weakening of the vector objective certificate is justified by
this evidence.
