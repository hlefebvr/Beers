# Restart policy

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

# Staged: restart policy (from source comments)

## Pure-pair restart suppression measurements (from solver.hpp, print_config_banner())

The banner no longer has a "Restarts" row (removed 2026-09-20: restarts are
not configurable from the CLI, so the row reported state, not a knob).  What
it used to say mirrors HighsMipSolverData::restartAllowed(): for a pure-pair model the MIP core
suppresses ALL restarts, whatever the pair branching rule -- a rebuild
re-solves the root from a fresh basis, discarding the incremental basis
lineage every pair rule depends on. Measured on interKP-500-100-1-2 -R:
value-based rules 408 nodes -> timeout with any rebuild; pseudocost rules an
order of magnitude in nodes PER rebuild. The exception, which the log now
states where it actually happens instead of hedging in the banner:
HBS_SD_EXACT (default on), when its certificate fires, BINARIZES the leader
and drops the pairs -- the core model then has integer columns and restarts
run stock even though the relaxation was LP-LP.  That path prints
"Detected implied-binary leader: using the exact strong-duality formulation
(N linking vars binarized, complementarity dropped)".
# Restart policy — narratives moved from highs/mip (staging)

## Tree-restart yield gate for pure pair models (from HighsMipSolver.cpp, restart vote / huge-tree check)

A huge-tree verdict answers "is continuing hopeless?", but a restart is only
the right response when re-presolving will bake something in. For integer
MIPs that is a safe background assumption (the cut pool is appended to the
model, integer fixings accumulate from conflicts and propagation,
pseudocosts carry over), so stock HiGHS never gates on yield. For a pure
complementarity model all three legs fail at once: once the probe runs dry
the rebuild is byte-identical, and each restart just wipes the frontier and
re-arms a dry probe pass -- measured on interKP-500-100-1-2 -R as an
unbounded restart loop (8 tree restarts in 120s, dual bound pinned at the
restarted root value, 4s -> timeout). The gate uses the same >= 10%
resolved-since-last-rebuild signal the root restart uses
(percentageInactiveIntegers counts only pairs still in the CURRENT model, so
after a rebuild it measures exactly the new material). Returning kNoHugeTree
resets the vote counter and re-baselines the gap/tree trackers, so the vote
can rebuild if fixings do arrive.

## Restart dose-response on pure pair models (from HighsMipSolverData.cpp, restartAllowed)

Pure complementarity model: restarts are disabled outright, for every
pair-branching rule. Pair branching depends on the basis lineage the search
inherits from the incremental root process (solve -> cut rounds -> probe
fixings applied one warm re-solve at a time); a restart re-solves the
rebuilt model from a mapped or slack basis, lands on an arbitrary vertex of
the (massively degenerate) KKT face, and the picks degrade from there down.
Measured on interKP-500-100-1-2 -R: value-based rules (0 max-product, 3
maxminviolation) go 408 nodes / 6s without restarts to TIMEOUT at >5% gap
with ANY rebuild (even a reduction-capped, LP-content-identical one -- six
variants out of six); pseudocost rules (1, 2) survive but bleed by an order
of magnitude PER REBUILD (405 nodes at 0 restarts, 8.5k at 1, 23.6k at 2,
deterministic), the carried pseudocosts being lineage-stale. This was first
shipped conditioned on rules 0/3 under the belief that pseudocost benefits
from restarts; the dose-response measurement retired that belief. What a
restart offers a pure-pair model is otherwise redundant: fixings act through
the domain (and removeFixedIndices), and the cut pool contributed nothing
bakeable. MIP-LP models (numintegercols > 0) keep stock behavior -- integer
fixings make rebuilds genuinely productive there.

## Retired bound-pair restart quarantine (from HighsMipSolverData.cpp, restartAllowed)

The former bound-pair soundness quarantine (no restarts while bound-aware
column pairs are present) is retired. Its trigger -- an unsound stored VLB
caught by HighsDebugSol on cclw/interdiction40-7 -r mip-lp with restarts on
-- was root-caused to implication RECORDING, not to the restart machinery:
HighsImplications::computeImplications harvested ROW-bound stack entries
(complementarity row pins) as if they were column bounds, storing e.g. a pin
of row 41 under the probe x_39=1 as the false fact "col41 >= x_39".
Restarts merely surfaced it (the pin rule needs a positive global dual lower
bound, which this instance only develops by restart time).
computeImplications now filters row entries out of the harvest; the
configuration runs clean under HighsDebugSol with restarts on.

## Why row pins count in the restart yield predictor (from HighsMipSolverData.cpp, percentageInactiveIntegers)

Counting only column pairs made a probe pass that pinned mostly rows
(interKP: 171 row duals vs 6 columns) look like ~0 yield.

## Probe re-arm gating (from HighsMipSolverData.cpp, runSetup)

Unconditional re-arming let a restart loop pay ~1s of dry probing per
restart (interKP-500-100-1-2 -R: 14s of probe across 9 restarts, 5s of it
useful); re-arm only when the restart actually changed the model.

## Restart-churn guard restart_sig_stalled_ (from HighsMipSolverData.h)

The restart triggers key on percentageInactiveIntegers(), a level (not a
delta): an unchanged rebuild leaves that level exactly where it was, so the
trigger re-fires forever -- measured on cclw/interdiction45-1 -r mip-lp as 7
byte-identical restarts (same rows/cols/nz/pairs) straight into the time
limit. Once set (byte-identical rebuild signature, the same signature the
compl_probe_rearm_ decision uses), restartAllowed() returns false: a restart
that provably changed nothing has demonstrated that further rebuilds from
this state are dry. Pair-free models keep stock behavior.
