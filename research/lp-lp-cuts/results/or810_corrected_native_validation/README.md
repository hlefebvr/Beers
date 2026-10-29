# Corrected OR810 native validation and launch

Native commit `f408ba96e0ec0f5cd60dd5718908a9388c5f1a65` passes a fresh Release build, all 255 bilevel tests, 116 ordinary HiGHS cases with 2,071 assertions, and the C API test. `ALL_TESTS=ON` registers the ordinary targets. The focused selection includes the real warning/truncated-row rollback regression and the one-resource, 500/2000-item and unchanged-auto density checks.

Both original full-census false infeasibility cases return their independently certified optima under NONE and AUTO. Real force-only cases publish all expected resource rows on a one-resource model and two 500-item models. On the sealed new pin, all 105 automatic and 105 forced cap records exactly equal the earlier independently certified caps; disabling emits zero. Completed diagnostics, parameters, native-source hashes and executable/library hashes are retained here; no binaries are committed.

The first OR810 census remains quarantined, with its original flags and full archive preserved. The new matched NONE/AUTO census has passed all twelve actual-profile known-objective preflights and started with 810 cases per arm, 300 seconds, seed zero, three single-threaded jobs. Its complete result audit is pending. The full DENSITY-ONLY arm requires a clear paired audit and the same pin. No performance conclusion or method removal follows from native validation.

Earlier failed validation attempts remain in the campaign workspace: the new callback fixture needed an explicit null owner; the nonprefix density fixture needed ordered matrix/RHS input. Those test-construction fixes preserve the intended guard cases. All final checks above use the corrected source.
