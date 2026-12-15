// "How it's brewed": the solver's flow, condensed. The full, step-by-step version
// lives in beers/docs/solver_flow.md; keep the two in agreement.
// Strings may contain inline HTML.

const repo = "https://github.com/thkleinert/Beers/blob/main/beers/docs/";
export const flowDoc = `${repo}solver_flow.md`;
const doc = (label, file, anchor = "") => [label, `${repo}${file}${anchor}`];

export const intro = [
  "The kettle is <a href=\"https://github.com/ERGO-Code/HiGHS\">HiGHS</a>: Beers is a hard fork of HiGHS 1.15.1. Its presolve, MIP search (propagation, cuts, the node queue), built-in simplex and IPX interior point solver run underneath every stage, extended for complementarity. The bilevel parts below (the reformulation and its pairs, bilevel presolve, complementarity branching and cuts, the strong-duality rows, the heuristics and Beers LP) are Beers' own.",
  "Beers replaces the follower's optimality by its KKT conditions. Everything in them is linear except complementarity, and that is not linearized: each condition becomes a pair on the model, and branch-and-bound enforces it. With k pairs the tree has up to 2<sup>k</sup> leaves, so every stage below is judged by how many pairs it settles.",
];

export const phases = [
  {
    id: "milling",
    stage: "Milling",
    real: "Front end",
    steps: [
      {
        name: "Read and check",
        gist: "Options and preset are resolved and validated, and the instance is loaded (BOBILib format).",
      },
      {
        name: "Presolve both levels",
        gist: "Bound propagation tightens the leader's boxes, and a recession LP rules out a follower that some leader choice leaves unbounded. A follower presolve then uses follower optimality, which no generic presolve can see, to pin bounds and zero duals. It never deletes anything, so no bilevel postsolve is needed.",
      },
      {
        name: "Build the KKT model",
        gist: "Primal rows with integrality relaxed, the dual block created at its derived bounds, then the pairs; a pair that is already satisfied is never created. Where the linking leader columns are binary and the duals they multiply bounded, exact strong-duality rows go in next to the pairs: one McCormick row per product of a dual and a leader column, exact at binary values. Switched on (off by default), value-function cuts are separated in a loop on the high-point relaxation of gated-network instances and added as rows. The strong-duality recipe and the heuristic hook are installed, and the model goes to the MIP solver.",
      },
    ],
    docs: [doc("Solver flow, section 1", "solver_flow.md", "#1-front-end-before-the-mip-solver"), doc("Follower presolve rules", "ll_presolve_spec.md")],
  },
  {
    id: "mashing",
    stage: "Mashing",
    real: "MIP presolve",
    steps: [
      {
        name: "Pair-aware presolve",
        gist: "The stock presolve runs with complementarity tightening interleaved, and keeps looping while pairs are being settled. Stock rules that would be unsound with pairs are switched off or made pair-aware.",
      },
      {
        name: "Strong-duality rows",
        gist: "The corner rows of the strong-duality condition are derived without an LP, and the first root LP is solved with them. Only if a test at its optimum shows that an aggregated row can add something, one more LP picks the strongest one. All rows are permanent. A model with the exact strong-duality rows skips this block.",
      },
    ],
    docs: [doc("Solver flow, section 2", "solver_flow.md", "#2-mip-presolve-and-the-root-model"), doc("Strong-duality rows", "sd_architecture.md")],
  },
  {
    id: "boiling",
    stage: "Boiling",
    real: "Root node",
    steps: [
      {
        name: "Root LP",
        gist: "Dual simplex, by default Beers LP, the project's own simplex solver, which answers every simplex solve of the run (<code>bilevel_simplex_solver</code>). From two threads up, the root's from-scratch LPs (the strong-duality block's first LP with the corner rows, then its extended formulation) race the dual simplex against the IPX interior point solver once the dual takes longer than a second. When that first LP was solved, the root LP starts warm from its basis and is raced only when a row was appended after it.",
      },
      {
        name: "Find a first solution",
        gist: "On a pair model the stock MIP heuristics cannot satisfy complementarity, so bilevel ones take over: greedy follower response, PADM and dual-vertex search. With the exact strong-duality rows, a point with an integral leader that satisfies the rows satisfies complementarity, so the stock heuristics run as well. Every candidate is re-certified.",
      },
      {
        name: "Tighten the root",
        gist: "Once a cutoff exists, a probe fixes pair sides the cutoff refutes. Rounds of complementarity intersection cuts follow until the bound stops moving; with the exact strong-duality rows the generic MIP cuts join them. Once an incumbent exists, complementarity RINS pins the pairs that the incumbent and the root LP point, taken before the cuts, decide the same way and searches the rest.",
      },
    ],
    docs: [doc("Solver flow, section 3", "solver_flow.md", "#3-root-node"), doc("Beers LP", "beers_lp.md"), doc("Heuristics", "heuristics.md"), doc("Intersection cuts", "intersection_cuts.md")],
  },
  {
    id: "fermenting",
    stage: "Fermenting",
    real: "Tree search",
    steps: [
      {
        name: "Evaluate a node",
        gist: "Propagate the pair rules, solve the node LP warm from the parent, then probe violated pairs: a refuted λ<sub>i</sub> ≤ 0 pins the primal side. A point that satisfies every pair becomes the incumbent. In the internal <code>-r mip-lp</code> mode, which keeps integer columns, a costed integer column outside every pair first moves to its cheaper bound where the rows allow.",
      },
      {
        name: "Branch",
        gist: "Fractional integer columns go first, with the stock rules. Otherwise a small cleanup LP fixes the λ values, so pairs are not scored on pivot noise. The pair with the largest |s|·|λ| is split: pin the primal side, or set λ := 0.",
      },
      {
        name: "Restart or go parallel",
        gist: "A pure-pair model restarts once the incumbent has improved by a quarter of the gap the tree started with (at most twice, serial tree only). On pair models with integer columns (the internal <code>-r mip-lp</code> mode, or exact strong-duality rows), the same trigger and a sub-MIP under a guessed cutoff can restart the tree, after an unchanged rebuild only when the incumbent's cutoff settles enough pairs. From two threads up, the search hands over to asynchronous workers once enough nodes are open; there a pure-pair model restarts only through the stock huge-tree restart.",
      },
    ],
    docs: [doc("Solver flow, section 4", "solver_flow.md", "#4-tree-search"), doc("Pair branching", "branching_policies.md"), doc("Parallel tree", "parallel_tree_search.md")],
  },
  {
    id: "bottling",
    stage: "Bottling",
    real: "Finish",
    steps: [
      {
        name: "Check and report",
        gist: "The answer is mapped back and checked against the original model; a point that fails is never reported. The exit code says what happened.",
      },
    ],
    docs: [doc("Solver flow, section 5", "solver_flow.md", "#5-finish")],
  },
];
