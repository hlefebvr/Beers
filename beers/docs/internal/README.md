# Internal working notes

This folder keeps the maintainers' working material: design records, briefs
and dated records of mechanisms that were measured, removed or never built.
They are not a description of the current solver. Names, knobs, line numbers
and measurements in them are those of the day they were written, and several
describe code that is not in the solver.

For the solver as it is, start from the documentation index in
[`../../README.md`](../../README.md#documentation-index); for what was tried
and measured worse, read [`../measured_negatives.md`](../measured_negatives.md).

| File | What it records |
|---|---|
| [`user_heuristics_plan.md`](user_heuristics_plan.md) | Design record of the user-defined heuristics interface (issue #3); the user guide is in `heuristics.md` |
| [`expression_pairs_design.md`](expression_pairs_design.md) | Design, not built: complementarity pairs over affine expressions, so presolve may aggregate pair members |
| [`presolve_ownership_brief.md`](presolve_ownership_brief.md) | Record of the presolve-ownership rework: what moved where, and what each commit measured |
| [`presolve_vs_cplex.md`](presolve_vs_cplex.md) | Measured presolve standing against CPLEX and the levers already rejected |
| [`block_structure_probing.md`](block_structure_probing.md) | The primal/dual block structure of the KKT LP; a rejected node-LP decomposition and a removed probe skip |
| [`sd_row_sparsification.md`](sd_row_sparsification.md) | A screen of three ways to make the SD root row sparser; all negative |
| [`misc.md`](misc.md) | Bug histories and measurements moved out of source comments (data layer, presolve, MIP) |
