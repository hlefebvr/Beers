# Final corrected full810 three-arm audit

This source preparation starts nothing. Existing paired timing, analysis and
root-review gates remain unchanged. Root launches DENSITY-ONLY only after the
paired audit passes; the final controller cannot launch any arm.

Once that reviewed third arm has been explicitly launched, root may queue:

```bash
python3 -u research/lp-lp-cuts/scripts/finish_final_or810.py \
  --campaign /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/or810-corrected-full \
  --solver-repo /home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree \
  --validation <actual completed corrected-native-validation.json>
```

Until `density-campaign-complete.txt` says `complete`, no actual solver/runner/
build process remains, and one-minute load is at most 1.5, the controller reads
only the completion marker and process/load metadata. `--once` exits while that
gate is closed. It opens no raw timing logs, pin metadata, models or databases
before the gate. The standalone final analyzer has the same gate.

It creates a fresh `final-audit/`, never overwriting either `paired-audit/` or
an earlier final audit. Historical reference collection stays read-only and
retains every rejected row/provenance. The original quarantined full census
and all corrected-census prefixes are excluded from independent references;
existing exact invalid tags exclude their endpoints. The unchanged previously
audited 35-case supplement and all reference coverage holes remain explicit.

The unchanged paired analyzer freshly rechecks NONE/AUTO into
`final-audit/paired-check/` after the third arm. This rechecks the actual new
pin/source commit, native certificate, physical input hashes, prospective and
execution freezes, profiles, parameters, first twelve preflights, all 1,620
records and 810 pairs. The earlier root-reviewed paired audit is preserved as
review evidence rather than substituted for this fresh check.

The new final analyzer then reads all 810 DENSITY-ONLY records with the same
failure-retaining parser. It checks the exact same pin/configuration and forced
density profile, six additional actual-profile known-objective preflights,
the hashed paired root review and its chronology before third-arm launch.
DENSITY-ONLY must have zero other new-family rows and cached primal events.
Actual density delivery and all refusal diagnostics remain recorded. Missing
density delivery rejects universal replacement in `replacement-evidence.json`;
those cases remain in every timing/status/bound comparison. A normal structural
refusal is distinct from a soundness or configuration flag.

All 2,430 records remain present, including errors/timeouts/refusals. Every
instance participates in NONE/AUTO, NONE/DENSITY-ONLY and AUTO/DENSITY-ONLY
cross-bound/status checks, and every arm is checked against the same historical
endpoints. Both original SD-delivery regression cases have explicit three-arm
status/bound records. Pair roles are explicit base/candidate names; no stale
NONE/AUTO labels are reused for AUTO/DENSITY-ONLY. Reports contain gained/lost
solves, common-solved shifts 1/10, faster/slower counts and all-case time/gap
statistics, with resource/item/rho and joint strata for all three comparisons.

Source/metadata failures still trigger salvage reports retaining all planned
records and blocking a clear audit. Numerical, objective, status, parameter,
reference or unexpected producer flags require investigation. No case is
discarded to improve a statistic. Internal agreement is not independent
soundness proof; a single paired seed is descriptive performance evidence.

The final archive contains all 2,430 quiet logs **directly** under `results/`,
their params/provenance, all eighteen preflight logs, pin/source/native
validation metadata, exact native source at the recorded pin commit,
prospective/execution freezes, input hashes, the complete fresh paired/final
reports, scripts/parser and rejected-reference provenance. It also preserves
the hashed root-reviewed paired artifacts/archive and the original quarantined
failure evidence. All member hashes and the final archive SHA-256 are recorded.
The existing paired assembler is reused only as a temporary base; its 1,620-log
assembly is explicitly distinguished from the final 2,430-log archive.
Executables, libraries, databases and credentials are excluded.

`final-analysis-ready.txt` means the complete audit/archive is clear and still
requires root review. `final-REVIEW-REQUIRED.txt` retains failures and blocks
finalization. No method is deleted, no database is mutated, no dashboard is
exported, and nothing is published by this workflow. Historical database
metrics/aggregates must be reconciled separately before a future export.

Synthetic controls cover all-2,430 retention and three named comparisons,
refusal-driven rejection of universal replacement without dropping cases,
other-family/cached-primal leakage, both original regression guards, third-arm
timing protection, metadata-failure salvage, and a final archive containing all
2,430 direct quiet logs. They use no actual campaign data or native execution.
