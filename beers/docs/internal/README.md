# Internal working notes

This folder keeps the maintainers' working material: briefs and plans written
before a change, investigation series, reconciliation notes and dated records
of mechanisms that were measured, removed or never built. They are history,
not a description of the current solver. Names, knobs, line numbers and
measurements in them are those of the day they were written, and several
describe code that no longer exists.

For the solver as it is, start from the documentation index in
[`../../README.md`](../../README.md#documentation-index); for what was tried
and measured worse, read [`../measured_negatives.md`](../measured_negatives.md).

| File | What it records |
|---|---|
| [`agent_guidance_reconciliation.md`](agent_guidance_reconciliation.md) | Which older agent instructions were superseded by `AGENTS.md` and the development skill (2026-10-09) |
| [`bilevel_internalization_plan.md`](bilevel_internalization_plan.md) | The plan, now done, that moved the bilevel solver from the wrapper repository into this fork |
| [`user_heuristics_plan.md`](user_heuristics_plan.md) | Design record of the user-defined heuristics interface (issue #3); the user guide is in `heuristics.md` |
| [`expression_pairs_design.md`](expression_pairs_design.md) | Design, not built: complementarity pairs over affine expressions, so presolve may aggregate pair members |
| [`heuristics_rework_brief.md`](heuristics_rework_brief.md) · [`root_heuristic_pass_brief.md`](root_heuristic_pass_brief.md) | Briefs for the root heuristic reworks; `RootHeuristicPass` is what came out |
| [`presolve_ownership_brief.md`](presolve_ownership_brief.md) | Record of the presolve-ownership rework: what moved where, and what each commit measured |
| [`local_cut_rework_brief.md`](local_cut_rework_brief.md) | Brief for a node-local cut scope; superseded, the node-local cut store was deleted instead |
| [`presolve_vs_cplex.md`](presolve_vs_cplex.md) | Measured presolve standing against CPLEX and the levers already rejected |
| [`block_structure_probing.md`](block_structure_probing.md) | The primal/dual block structure of the KKT LP; a rejected node-LP decomposition and a removed probe skip |
| [`sd_lazy_modes.md`](sd_lazy_modes.md) · [`separation_model_presolve.md`](separation_model_presolve.md) | The deleted in-tree SD separator, its producers and its separation models |
| [`sd_row_sparsification.md`](sd_row_sparsification.md) | A screen of three ways to make the SD root row sparser; all negative |
| [`misc.md`](misc.md) | Bug histories and measurements moved out of source comments (data layer, presolve, MIP) |
| [`dense_kernel.md`](dense_kernel.md) | A dense small-LP re-solve kernel, measured and removed |
| [`node_lp_performance_plan.md`](node_lp_performance_plan.md) | The node-LP performance investigation inside the former tuned simplex; the entry point to the `node_lp_*` series |
| [`node_lp_trace.md`](node_lp_trace.md) · [`node_lp_reconstruction.md`](node_lp_reconstruction.md) · [`node_lp_persistence.md`](node_lp_persistence.md) · [`node_lp_fast_lanes.md`](node_lp_fast_lanes.md) | Records of removed code: capture/replay, native reconstruction, persistent factor state, the warm re-solve lane |
| [`node_lp_cutoff_pricing.md`](node_lp_cutoff_pricing.md) · [`node_lp_ordered_pricing.md`](node_lp_ordered_pricing.md) · [`node_lp_dual_row_price.md`](node_lp_dual_row_price.md) · [`node_lp_dse_ftran.md`](node_lp_dse_ftran.md) · [`node_lp_ar_position_update.md`](node_lp_ar_position_update.md) | Records of removed code: pricing, PRICE, FTRAN and row-matrix bookkeeping specializations |
| [`beers_lp_completion.md`](beers_lp_completion.md) | Status of the 2026-10-22 audit of the node-LP engine branch (done / open per item, open limitations) and the record of every whole-solver campaign of the engine; the engine itself is described in `beers_lp.md` and `beers_lp_design.md` |
