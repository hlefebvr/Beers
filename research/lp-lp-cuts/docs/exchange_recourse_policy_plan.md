# Predeclared robust exchange-policy screen

Prepared during native timing; no real-instance optimization has run. Root
must schedule execution only in the free interval after the ongoing native
campaign, independently of CGLP mechanism/timing. No native edits, builds,
primal submissions, benchmark solves or release activation are part of it.

Run ALL seven records selected by the unchanged generic packing class in
`results/conic_automatic_policy/native-census.json`. Selection uses
`proposed_lp_lp_preeligible`, never a family/name filter. Exact MPS/AUX
revalidation checks original hash/objective/gate/box/resource/budget semantics.
Every F row and b entry come from the SAME named resource row. Every array
uses AUX follower-item order and its verified gate partners; no stored
native-order donor/witness index is imported into this donor-free screen.

Attempt exactly three distinct receivers per case, or all items if fewer:

1. highest profit p_i;
2. highest p_i/sum_s(F_si/b_s), excluding receiver1;
3. highest p_i/max_s(F_si/b_s), excluding the first two.

Ties use lexical follower name. Names only settle exact coefficient-score
ties; they do not select a family. Zero resource use sorts ahead of finite
efficiency scores, then by profit and lexical name. Directions are d=e_i, no donors, q_i=0.
All positive resource changes are included. No adaptive receiver search or
winner replacement follows results. At most21 robust LP calls are possible.

Each case has10seconds including exact parsing, setup, failed attempts,
optimization and exact certificate repair. Each robust LP receives at most
3seconds including its own setup and200000simplex iterations; stop starting
LPs when the case allowance expires. Set solver/BLAS/OpenMP threads1 and run
the seven cases sequentially. Record actual elapsed time/overruns; Python
and C-extension cleanup are not hard real-time guarantees. Persist completed
cases and every refusal, interrupted/no-guidance attempt and unattempted
receiver. Do not convert an unattempted policy into a zero floor.

Compare each certified floor with the inherited uniform radial producer's
saved result in `results/high7_global_menu/analysis.json`, checking raw-log
hashes and reporting decimal-print uncertainty. The old log exposes six
significant digits, not an exact branch proof: use a conservative interval
of one last printed unit on either side. A result above that interval is an
improvement over the logged published guarantee to its precision; it does
not certify dominance over the best possible weighted/local radial policy.
No uniform or other old row is inserted into the new master, and no hidden
bundle produces the result. Existing full/optimized-floor values may be
listed separately later; do not replace this predeclared comparator.

Save candidate q, all branch lambda/mu guidance and every exact branch bound,
the final downward binary64 floor, canonical original data, input/source
hashes, solve statuses/work and all comparison outcomes. Replay recomputes
fixed directions, feasibility and every Lagrangian branch certificate using
standard-library rational arithmetic and zero LPs. All7 cases and all21
selected receivers remain in the report. Real-instance positives require
separate current native binding/mechanism checks before any runtime claim.

Commands from the worktree (first is safe during timing):

```sh
python3 -S research/lp-lp-cuts/scripts/screen_exchange_recourse_policy.py \
  --prepare-only --output /tmp/exchange-recourse-plan.json
# AFTER root schedules the idle diagnostic:
python3 research/lp-lp-cuts/scripts/screen_exchange_recourse_policy.py \
  --solve --output research/lp-lp-cuts/results/exchange-recourse-screen.json
python3 -S research/lp-lp-cuts/scripts/screen_exchange_recourse_policy.py \
  --replay research/lp-lp-cuts/results/exchange-recourse-screen.json
```

The exact two-item analytic control has already run without numerical
packages or LPs. Its artifact is `results/exchange-recourse-analytic.json`.
The new numerical matrix-builder path remains unexecuted until scheduling.
