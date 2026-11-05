# Same-pin confirmation of the selected price-mixing gain

This prospective confirmation retains the single gained case
`OR5x100-0.25_10.dat-0`. Selection is post-outcome and supports no population
estimate. The newly validated `3647ab0a2` executable/library pin remains
unchanged; no native build or baseline pin change is performed.

Profiles retain full AUTO and its default cached-primal companions:

| Profile | Compact child | Work scale child | Simplex mixing child |
|---|---|---|---|
| control | unset, automatic default | unset, automatic default | 0 |
| mixing | 1 | 10 | 1 |
| compact_only | 1 | 10 | 0 |

Every inherited solver knob is sanitized. Original experimental exclusions
remain fixed; SD scaling, other-resource and mixed-response gates stay off,
and density retains AUTO admission. The two copied input files must match
their original full-810 frozen hashes. Pin/certificate/library/source checks
use the pinned commit, not later working-tree native edits.

The four primary runs use **300 seconds including preparation, jobs one,
thread one**, in order control seed0, mixing seed0, mixing seed1, control
seed1. Comparisons pair control and mixing at the same seed. Afterwards,
compact-only seeds0/1 each run at **60 seconds** as diagnostics; these are
excluded from paired timing metrics and never pooled into the 300s study.
All three profiles and both seeds receive six actual-profile known-objective
preflights at 300 seconds: **36 checks**, all preserved.

All six outcomes, original historical proof statuses, cross-bounds, parameters,
actual producer diagnostics and any failures remain in the analysis/archive.
There are no database writes, dashboard changes, new baseline campaign,
automatic wider experiment or publication actions.

Inspect metadata without launching native work:

```sh
python3 -B research/lp-lp-cuts/scripts/run_or810_price_mixing_confirm.py
```

Only after root reviews the prospective plan:

```sh
python3 -B research/lp-lp-cuts/scripts/run_or810_price_mixing_confirm.py \
  --pin /home/tkleinert/bench-pins/lp-or810-mixed-3647ab0a2 \
  --validation /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/or810-mixed-native-validation-complete.json \
  --execute
```

The campaign is `or810-price-mixing-confirm`; all six result names are fresh,
with their actual profile, seed and 300/60-second limit in the name. The
[plan](plan.json), [selection](selection.json) and [freeze](freeze.json)
are prepared before timing. There is no implicit resume mixing settings.
