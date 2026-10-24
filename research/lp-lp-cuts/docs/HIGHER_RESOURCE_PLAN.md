# Higher-resource continuation

Automatic objective-cut activation remains restricted to the previously
validated one- and two-follower-resource classes. This follow-up changes
no automatic policy. It investigates the four-resource cases first, then
uses any successful configuration on the remaining higher-resource cohort.

The price search already builds leader/follower primal candidates. The
cut-only implementation discards them. A default-off one-shot root-first
heuristic now offers the cached point through ordinary dual completion and
full KKT certification. A queued root submission is not an acceptance.
Only the main heuristic table's star and incumbent attribution establish
actual injection. No cached price duals bypass certification.

The primary cohort is both LUNGO four-resource cases, without selecting by
new outcome. Use immutable executable plus libraries, 300 seconds total
including preparation/certification, one solver thread and jobs2. Run
sequential plain, row-only, primal-only and row+primal configurations with
a 30-second root search ceiling, repeated seeds0/1/2. Plain does no price search.
All other experimental cut families are off. Verify six known optima for
each actual gate/seed configuration before timing. Pin and input hashes must
remain unchanged. No builds or extra solves overlap timing.

Separate diagnostic runs select a bounded preparation allowance before
freezing the timing configuration. Save those diagnostics as mechanism
evidence, not as paired speedup measurements. Compare converged price
search LP/split counts and witness fingerprints across ablations to
separate cut and incumbent effects. If a wall stop changes the candidate
or lower bound, do not attribute that difference solely to main-model
delivery.

Report every log/status/gap, gained/lost solves, shift1/shift10 means on
common solves, actual objective-row and injected-candidate counts, and
stored proof/feasible-reference checks. No claim of mathematical novelty:
this reuses the historical price-space relaxation and standard certified
primal delivery. Broader raw structures, higher-dimensional regressions
and insufficient certificates remain visible.

The frozen secondary screen is every14 LUNGO OR model with more than two
follower resources: two4-resource, six5-resource, five15-resource and one
29-resource instance. After the primary comparison, run fresh same-pin
plain versus both at seed0,300s/jobs3/thread1. This remains a single-seed
screen; do not merge its job-contention/times with the jobs2 primary study.
All14 remain in the report, including failures and regressions.

Primary configuration order is frozen before timing: seed0 plain,row,
primal,both; seed1 both,primal,row,plain; seed2 row,plain,both,primal.
Then secondary plain,both. The actual launch script is saved with results.
All arms explicitly set HBS_VECTOR_PRICE_SECONDS=30 (the plain arm has
neither gate enabled and does no search). The same immutable pin is used
for every arm and both cohorts;72 preflights cover4gates×3seeds×6knownoptima.
