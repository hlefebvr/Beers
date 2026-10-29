# Deferred native validation for the density-only comparison

The one-resource/2000-item force extension in commit `66570c513` is source
preparation. It has not been built or run as of this recipe's creation.
The first OR810 AUTO/NONE campaign continues on its immutable `4b8b86f00`
pin. None of the commands below has been queued or run by this preparation.

The [native validation runner](../scripts/validate_phase2_density.py) uses
the [shared root review gate](../scripts/or810_review_gate.py). The first
campaign must have its complete marker, all1620 audited records/logs,
12 preflights, no audit flags, the complete hashed archive, and resolved
history/pending-directory bookkeeping. Root then reviews the full results,
coverage and regressions and records the exact shared review marker. This
is an internal research checkpoint; no additional user permission is needed.
A missing or changed marker blocks before a build, test, or output directory.
The runner neither writes this marker nor finalizes the census.

After root records review and commits all tracked source changes, first check
the gates without executing a native program:

```sh
python3 -B research/lp-lp-cuts/scripts/validate_phase2_density.py \
  --campaign /home/tkleinert/bench-campaigns/lp-response-lungo-20261023 \
  --solver-repo /home/tkleinert/Documents/Codex/2026-10-23/please-work-on-finding-new-cutting/solver-worktree \
  --root-review /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/or810-auto-census-root-review.json
```

Add `--execute` only when root is ready to run native validation. That explicit
invocation performs the following sequential work, using a fresh build named
`build-density-phase2-<HEAD9>` in this task's solver worktree:

1. Require no actual solver/benchmark/compiler/build processes and initial
   one-minute load at most1.5. Configure Release with bilevel, testing and
   `ALL_TESTS=ON`, which registers the ordinary and C API targets in a fresh
   fast build. Verify CMake's source path and build with three jobs.
2. Discover focused tests through CTest JSON, requiring the native density
   unit, all one-resource force/auto/off/mip controls and all three-resource
   automatic/force/off/mip controls. Run the focused density, resource-cap,
   resource-core and packing-policy selection. The native density unit also
   constructs actual500/2000-item KKT models with independently known caps,
   checks preserved optimal selections, large-search/exhaustive identity,
   old detector compatibility and rejected positive follower lower bounds.
3. Discover and run the full nonempty `hbs_*` suite. Run the specified ordinary
   HiGHS MIP/presolve/data/callback/scaling selection, requiring nonzero test
   cases and assertions. Discover and run the CAPI suite.
4. Check unchanged source HEAD, native source/fixture hashes, root-review
   artifact hashes and built `HConfig.h` commit. Recheck competing processes
   before each subprocess. Later stages do not gate on load left by this
   runner's own earlier build/tests.

All inherited `HBS_*` and `HIGHS_COMPL_*` overrides are removed from the
validation environment. Registered tests provide their own explicit controls.
Each subprocess gets a separate log and recorded command/exit/elapsed time.
Failure leaves a `status=failed` diagnostic file and no success certificate;
existing output/build/certificate paths stop an accidental rerun. Inspect the
failure, fix and commit any source change, then choose a new reviewed attempt.
Do not erase evidence or relax a guard merely to continue.

The success certificate is
`/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/phase2-density-validation-complete.json`.
It records `status=passed`, `source_commit`, `native_hashes`, reviewed-census
hashes, the fresh build and all stages. Six boolean checks are
`density_force`, `auto_equivalence`, `mip_lp`, `hbs`, `ordinary`, and `capi`.
Here `auto_equivalence` means the native tests confirm equal automatic/forced
three-resource caps and unchanged automatic one-resource/large-item refusal.
It does **not** claim equality of the entire new/old automatic portfolio on
all OR instances. `mip_lp` records the density refusal controls in that mode,
not a new empirical performance comparison.

After success, root must create a new immutable executable/private-library
pin from this exact build, copy the certificate's source hashes, force and
verify private library resolution, and run actual-profile preflights. Before
the frozen pilot, confirm the one-resource/known-large native controls and a
manageable old/new automatic cap-identity control on shared eligible inputs.
Capture actual packing-only admission/publication for all selected cases
from the timing logs; a separate81-case probe sweep is unnecessary. Keep
every structural refusal/zero delivery as an outcome; it can reject universal
replacement. The validation runner does not create the pin, run OR probes or
launch timing. The [frozen pilot plan](../results/phase2_density_pilot/README.md)
continues to govern the later matched NONE/AUTO/DENSITY-ONLY experiment.

The runner's pure controls execute no solver/build and can run during timing:

```sh
PYTHONDONTWRITEBYTECODE=1 python3 -B research/lp-lp-cuts/scripts/test_phase2_density_validation.py
```
