# AUTO compact retry rescue on one OR instance

The default AUTO policy now solves `OR5x100-0.25_10.dat-0` in both tested
seeds after the original four-resource price cover is rejected by HiGHS.
The compact cover reuses the remaining 30-second preparation allowance,
closes the valid global objective gap, and gives the main MIP a cached
feasible follower point. The intersection-cut flag was left unset.

| Profile | Seed 0 | Seed 1 |
|---|---:|---:|
| Previous AUTO control | 300 s, time limit, 0.48% gap | 300 s, time limit, 0.48% gap |
| AUTO with compact retry | 22.82 s, optimal | 22.70 s, optimal |

Both runs use the same feasible objective `20685.3495252` and certified dual
bound `20683.2840492` (0.00998% relative gap at the root); the main MIP
finishes at one node. Each original cover fails at about 11.37 s, and the
compact retry closes the cover in about 11.42 s with 16,733 auxiliary LPs.
The combined work remains within the automatic work-10 ceiling and 30-second
wall allowance. Complete retry counts and input hashes are in
[summary.json](summary.json); raw outputs are retained per seed.

The earlier full OR810 census has 270 `OR5` cases: 249 optimal and 21 time
limits. Only this one case logged the eligible original auxiliary-solve
failure, so the new retry path was not entered by the other 269 cases in that
census. This bounds the expected behavior change for that tested OR family;
it does not claim a re-run of all 270 cases. The control pair comes from the
same two-seed, 300-second compact/mixing confirmation study, with its compact
and mixing settings unset. It predates the new source pin; the new retry run
uses the newly validated pin listed in `summary.json`.

The retry applies only to structurally detected automatic LP-LP four-resource
instances when compact mode is unset, and only after an auxiliary solve/status/
residual failure. Manual/API callers and explicit compact settings do not
retry. No solver default or feature flag was changed.
