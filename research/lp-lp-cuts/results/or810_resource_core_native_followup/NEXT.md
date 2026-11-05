# Continuation checkpoint

Current branch: `feat/lp-lp-response-cuts`, pushed through commit `890a93a0c`.
The quota guard is at85%; it resets at 2026-11-05 19:24:23 UTC. No solver
process is active.

## Current findings

- Response-intersection pilot: six OR10/OR30 hard cases, all timeouts; four
  unchanged, two gains under0.052%. Not a useful route so far.
- Exact singleton resource-core screen:159 cores and722 evaluations; no
  baseline/full/subset/aggregate archived root point is separated. Two rows
  cut only a weakened diagnostic point.
- Existing full resource-core floor can materially improve hard quarter-
  capacity cases: +12.4% on OR29x100 and OR9x250, and raised one previously
  zero-dual OR29x500 case to73,340 after the item ceiling was raised to500.
- Benefit is not uniform. A near-solved half-capacity OR14x250 run regressed
  despite a14,413 root-bound lift; full-only performed better than full plus
  reduced cores but still lagged the flag-off control. A near-solved OR5x250
  case gained only4.63 dual units.
- The cut is still default off and requires a manual environment flag. A
  one-budget / many-resource / low-capacity-ratio auto gate is only a proposal;
  the small one-seed cohort does not justify enabling it.

See [`README.md`](README.md) for matched data, controls and raw log links.

## Resume plan

1. Recheck quota after reset, then continue with the same GPT-6.1-Sol agent.
2. Investigate an automatic profitability gate using raw structure and
   pre-existing objective bounds; do not key on filenames.
3. Consider a second zero-dual OR29x500 sample and a same-structure repeat
   seed to measure reproducibility. The500-item change is built and exercised
   once, not broadly validated.
4. Only after matched samples, decide whether the default AUTO path should
   enable the full-only producer for a detected subset. Keep reduced cores
   optional unless they add measured bound value.
5. Continue investigating bound tightening for the remaining OR timeouts.

No merge has been performed.
