# Single-feature mixed resource-response pilot on OR22

This prepares **one new configuration** on the same frozen 22 diagnostic
cases as the preceding bound-tightening study. It launches nothing by
default. The [plan](plan.json), [selection](selection.json),
[names](selected-instances.txt) and [freeze](freeze.json) are prospective
for the mixed feature. Selection uses older observed outcomes, so this is
a mechanism study rather than a full-810 performance estimate.

The companion environment is copied exactly from the accepted prior
**other** arm: full AUTO, forced density caps on every supported size, exact
SD row scaling, and two-second other-resource cap tightening. The sole
additional enabled feature is `HBS_PACKING_RESOURCE_RESPONSE_CUTS=1`.
No prior arm or baseline is rerun.

The matched configuration is 300 seconds including preparation, seed zero,
three concurrent single-threaded jobs. Every inherited `HBS_*` and
`HIGHS_COMPL_*` variable is removed. The private executable and libraries
must belong to a newly validated pin; the prior pin cannot be reused.
The existing native-validation helper requires the six established checks,
and current native-source bytes must match the validated pinned commit.
Six actual-profile known-objective preflights run before the 22 timed cases.

All 44 physical subset input files must match the original full-810 frozen
hashes. A process/load gate prevents overlap with other native timing or
builds. The controller freezes the pin, validation, scripts, parser, inputs
and environment before any native work.

The single new run is
`lp-or810-mixed-response-pilot22-mixed-s0-300`; its task-owned campaign is
`/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/or810-mixed-response-pilot22`.
Fresh directories are required. There is no implicit resume mixing settings.

The completed analysis retains every planned case and checks original
historical reference statuses and finite bounds. It compares the new run
against the accepted prior other arm and the matching old NONE/AUTO/
DENSITY-ONLY full-810 subsets. Those existing runs differ in native pin
and date; the comparison is not a same-new-pin isolated effect estimate.
All producer rows and SD/cap diagnostics remain in the raw logs and parsed
records, together with every status, failure and flag.

The evidence archive retains all available logs even if flags remain,
parameters, preflights, frozen native source, pin/validation metadata,
analysis and script hashes. New coefficient/cap exact replay can be added
as a separate root-reviewed supplement after timing. No database, dashboard,
merge, publication, or subsequent campaign action is performed.

Metadata-only check:

```sh
python3 -B research/lp-lp-cuts/scripts/run_or810_mixed_response_pilot.py
```

Only after root decides that the independent theory/root captures justify
measurement and native validation completes:

```sh
python3 -B research/lp-lp-cuts/scripts/run_or810_mixed_response_pilot.py \
  --pin NEWPIN --validation CERT --execute
```
