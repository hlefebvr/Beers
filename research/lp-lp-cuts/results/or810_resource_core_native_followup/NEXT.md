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
  provisional automatic path has now been implemented on this branch: an
  unset flag admits only one-budget, many-resource, low-capacity-ratio models
  and adds the full floor only. A30-second smoke confirms eligible
  activation, multi-budget exclusion and explicit0 disable. Full eligible
  on/off runs and repeat seeds remain outstanding.

See [`README.md`](README.md) for matched data, controls and raw log links.

## Resume plan

1. Recheck quota after reset, then continue with the same GPT-6.1-Sol agent.
2. Run paired 300s off/on comparisons over the full eligible structural
   class, including500-item cases; repeat seeds on the strongest cases.
3. Check the eligible OR810 inventory and one-third ratio boundary, including
   explicit disable/force controls.
4. Review whether any additional solved instances result; current evidence
   is significant bound tightening but no additional solves.
5. Continue investigating bound tightening for the remaining OR timeouts.

No merge has been performed.
