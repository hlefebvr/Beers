# OR810 bound-tightening validation

The experimental other-resource price caps and exact SD delivery scaling pass
259 bilevel tests at defaults and the same 259 with SD scaling forced on.
Ordinary HiGHS: 116 cases / 2071 assertions; C API: one test. The registered
suite includes actual LP-LP publication and MIP-LP refusal, KKT mapping/type
preservation, arithmetic refusal controls and the scaling gate/postsolve path.
The scaling negative control demonstrates that an unscaled insertion really
loses a tiny coefficient. No timing gain follows from these correctness checks.

[Validation](validation.json), [pin](pin.json), and the exact executed
[validation](validate-executed.py) / [pinning](pin-executed.py) scripts retain
commands, guarded source hashes, binary/library manifest hashes and provenance.
These executed scripts use task-local paths and are archival evidence rather
than general launch tools. The immutable pin uses native source e51f7f84f.
[Default tests](hbs.log), [scaled tests](hbs_scaled.log),
[ordinary tests](ordinary.log) and [C API](capi.log) retain complete test output.

Earlier attempts remain local failure evidence: an initial helper name collided
with a macro; an infinity-refusal unit control did not actually cross the
threshold; and an intermediate build had a stale HConfig commit label.
All were corrected before the final fresh configure/build and repeated tests.
The final HConfig, source commit and pin agree. Defaults remain unchanged.

The frozen [22-case pilot](../or810_bound_tightening_pilot22/README.md) is queued
behind the idle gate. Its three arms run sequentially with a 300 second total
limit, seed zero, jobs three and one solver thread. No performance verdict is
available at this checkpoint.
