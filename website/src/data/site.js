// Hand-written site content that is not generated from the repository.

export const decisions = [
  ["Exact, and checked before it's served", "Each complementarity condition is branched on directly, never linearized with a binary and a guessed big-M constant, so the answer does not depend on a constant you picked. The final point is checked again against the original model; a point that fails is never reported as a solution."],
  ["Integer variables are relaxed", "Beers solves the continuous linear bilevel problem: integer variables of both levels are treated as continuous. On an instance with integers, the result is the optimum of that continuous problem, not of the integer one, and in general not a bound on it."],
  ["Serial runs repeat exactly", "Heuristic, probe and phase budgets count simplex work instead of seconds, so a one-thread run repeats exactly from its seed, however loaded the machine is. The time limit stays wall clock, and a run with two or more threads is not deterministic."],
  ["Open to extension", "The node relaxation and the primal heuristics can be replaced or extended through the C++ API (<code>bilevel_node_relaxation</code>, <code>Solver::add_heuristic</code>) without changing the solver."],
];

export const spills = [
  { t: "Pair strong branching", v: "nodes −26%, wall +21%", p: "Depth-gated strong branching over the top residual-product candidates cut nodes substantially on interdiction, but the benchmark solves in under a second and the trial LPs are pure overhead.", l: "Strong branching mostly agrees with max-product's ranking, which confirms the rule. Never merged." },
  { t: "Other branching scores", v: "worse", p: "Pseudocost, probe-seeded pseudocost and max-min violation all lost to max-product on interdiction and general instances, with rough parity on bmilplib.", l: "The literature on pair branching lands on the same product rule independently." },
  { t: "Anchored strong-branching trials", v: "nodes −26%, no wall win, 2 of 49 trees exploded", p: "Reusing an anchor basis across trials gave identical trial gains, but the per-trial cost is real simplex work, not restore cost.", l: "Any change to post-episode LP state can blow up trees on plateau-sensitive instances." },
  { t: "Re-deriving SD rows at restarts", v: "not shipped", p: "Rebuilding the strong-duality rows after a MIP restart was measured in gated, first-only and unconditional variants.", l: "None of the variants made it onto the tap list." },
  { t: "Choosing duals on the optimal face", v: "zero opportunity", p: "The idea: pick a different optimal dual to get stronger reduced costs for probing. A census on xu, bmilplib, interKP and eil33 found the relevant sides are already satisfied or basic.", l: "Measure the opportunity before building the mechanism." },
  { t: "Dual-degeneracy tie-breaks", v: "family-specific", p: "Re-picking within a tie window of the product score helps some families and hurts others.", l: "No single rule wins across families, so the default stays simple." },
];

export const exitCodes = [
  [0, "Cheers", "Proven optimal"],
  [1, "Wrong bar", "No result: usage error, missing instance, exception"],
  [2, "Empty glass", "Proven infeasible, including a follower that some leader choice leaves unbounded. A valid answer, not a failure"],
  [3, "Last call", "Time limit reached; there may be an incumbent"],
  [4, "Gone flat", "Numerical trouble or another solve error; no result is reported"],
  [7, "Overflowing", "Memory limit; there may be an incumbent"],
  [8, "Tab closed", "Node, solution or iteration limit; there may be an incumbent"],
  [9, "Round reached", "Objective target reached: the incumbent is at least as good as the target, and the bound is valid"],
  [10, "Bottomless glass", "Unbounded relaxation; the bilevel problem is not decided, bound -inf, an incumbent may exist"],
  [11, "Open tap", "Proven unbounded: a model that solves as a plain LP (lower level resolved by presolve) has a ray; bound -inf, no incumbent"],
];

export const flags = [
  ["-i <path>", "required", "Instance path without extension (.mps or .mps.gz, plus .aux)"],
  ["-t <secs>", "3600", "Time limit"],
  ["-b <rule>", "max-product", "Pair branching rule; score |s|·|λ|"],
  ["-C <mode>", "root", "Complementarity cuts: none, root, node, both"],
  ["-j <N>", "1", "Threads; at 2 or more the root probe, the root LP race and, once enough nodes are open, the tree run in parallel"],
  ["-P <mode>", "improve", "PADM stopping mode, or off"],
  ["--simplex <s>", "beers-lp", "Simplex solver: beers-lp, the project's own dual simplex, or highs, the built-in HiGHS simplex"],
  ["-o name=value", "", "Any bilevel_* option (the switches on the tap list, the others in solver_options.md), or any other solver option"],
  ["--preset <name>", "none", "A house blend, applied before your own settings"],
];

export const quickStart = `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/bin/beers -i path/to/instance -t 300`;

// The Tap list's example: the three ways to set a switch (without comments,
// for the copy button; the page shows them with comments).
export const tapQuickStart = `beers -i inst -t 300 -j 4 -o bilevel_padm_node=off
beers -i inst --options-file my-blend.opt
beers -i inst --preset literature -C root`;

// The documents worth pointing a reader or an agent at, in the order to read them.
const docs = "https://github.com/thkleinert/Beers/blob/main/";
export const repoUrl = "https://github.com/thkleinert/Beers";
export const issueUrl = `${repoUrl}/issues/new/choose`;
export const contactEmail = "cheers@beers-solver.com";
export const readingList = [
  ["AGENTS.md", `${docs}AGENTS.md`, "how to build, test and change the code"],
  ["solver_flow.md", `${docs}beers/docs/solver_flow.md`, "what runs, in order, with every rule and threshold"],
  ["solver_options.md", `${docs}beers/docs/solver_options.md`, "every option, its default and the evidence behind it"],
  ["heuristics.md", `${docs}beers/docs/heuristics.md`, "the primal heuristics, and writing your own"],
  ["node_relaxation.md", `${docs}beers/docs/node_relaxation.md`, "plugging in your own node relaxation"],
  ["determinism.md", `${docs}beers/docs/determinism.md`, "work budgets and what repeats exactly"],
  ["measured_negatives.md", `${docs}beers/docs/measured_negatives.md`, "ideas that were measured and dropped"],
];
