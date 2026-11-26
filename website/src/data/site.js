// Hand-written site content that is not generated from the repository.

export const phases = [
  {
    stage: "Milling",
    real: "Front end",
    steps: [
      ["Instance load", "custom", "Reads the .mps.gz model and the .aux file, refuses malformed .aux files instead of reinterpreting them, and normalises follower rows to ≤."],
      ["Bilevel-model presolve", "custom", "Upper- and lower-level rules that use follower optimality: duality fixing, dead rows, elastic chains, dominated bounds, and the follower-unboundedness test. Reductions pin bounds; nothing is deleted."],
      ["KKT reformulation", "custom", "Follower optimality becomes stationarity, primal and dual feasibility, and one complementarity pair per follower row, registered on the model. λ bounds are derived in closed form where possible."],
      ["Cut and heuristic setup", "custom", "Strong-duality root rows, strategy-value cuts and the root heuristic stack are prepared against the KKT model."],
    ],
  },
  {
    stage: "Mashing",
    real: "MIP presolve",
    steps: [
      ["Generic presolve rounds, pair-safe", "ext", "HiGHS presolve with the dual reductions that are unsafe under complementarity switched off, plus exemptions where they are provably safe."],
      ["Strong-duality root aggregation", "custom", "An extended formulation produces an aggregated strong-duality row and regime corner rows for the root."],
      ["Complementarity probing", "ext", "Each pair side is fixed to zero and propagated; bounds valid in both branches are kept, and an infeasible branch fixes the other side."],
    ],
  },
  {
    stage: "Boiling",
    real: "Root node",
    steps: [
      ["Pre-root heuristics", "custom", "Greedy follower completion and rounding produce bilevel-feasible starting points."],
      ["Root LP", "ext", "Dual simplex races IPX and HiPO on the first root LP; the first to finish wins."],
      ["Root heuristics", "custom", "PADM, dual-vertex search and complementarity RINS run from the root LP point."],
      ["Separation rounds", "ext", "Complementarity intersection cuts and the HiGHS separators run until the bound stalls."],
      ["Restart check", "ext", "Pure-pair models restart once the tree has closed a quarter of the gap; the stock restart triggers stay off."],
    ],
  },
  {
    stage: "Fermenting",
    real: "Tree search",
    steps: [
      ["Propagation", "ext", "Pair rules: a positive primal side forces the dual to zero and vice versa; a positive dual pins its row active."],
      ["λ-probing with pins", "custom", "At each node the dual-side child of every violated pair is probed by propagation alone; refuted sides become pins."],
      ["Node LP", "ext", "The joint LP relaxation, warm-started. The node relaxation is pluggable."],
      ["Branching", "ext", "Max-product pair branching on |s|·|λ|, with λ-cleanup choosing a canonical dual first."],
      ["Parallel search and determinism", "ext", "An asynchronous parallel tree at -j ≥ 2. Budgets count simplex ticks, so serial runs stay reproducible."],
    ],
  },
  {
    stage: "Bottling",
    real: "Finish",
    steps: [
      ["Solution extraction", "vanilla", "The incumbent is mapped back through presolve, certified as bilevel feasible, and reported with its exit code."],
    ],
  },
];

export const decisions = [
  ["Branch on pairs, never on big-M binaries", "A big-M indicator per follower row gives a weak relaxation and numerics that depend on M. Branching on the pair keeps the LP relaxation exact and the model free of guessed constants."],
  ["Presolve never shrinks the instance", "Bilevel reductions pin bounds and skip pair registration. Indices stay valid downstream, so there is no bilevel postsolve to get wrong."],
  ["Budgets in simplex ticks, not seconds", "Deterministic effort accounting makes heuristic and probe budgets reproducible across machines and loads, which matters when every release gets benchmarked."],
  ["A solver-neutral LP layer", "Auxiliary LPs go through an interface with no HiGHS names in it, so another LP solver (CPLEX today) can be plugged in for comparison."],
  ["Follower rows are internally ≤", "The loader negates ≥ rows. Every sign test taken from the literature has to be flipped."],
  ["Leader rows never enter a follower certificate", "Leader variable boxes are admissible in a follower certificate; leader rows are not. This is the regime rule."],
];

export const spills = [
  { t: "Pair strong branching", v: "nodes −26%, wall +21%", p: "Depth-gated strong branching over the top residual-product candidates cut nodes substantially on interdiction, but the benchmark solves in under a second and the trial LPs are pure overhead.", l: "Strong branching mostly agrees with max-product's ranking, which confirms the rule. Kept as opt-in." },
  { t: "Other branching scores", v: "worse", p: "Pseudocost, probe-seeded pseudocost and max-min violation all lost to max-product on interdiction and general instances, with rough parity on bmilplib.", l: "The literature on pair branching lands on the same product rule independently." },
  { t: "Anchored strong-branching trials", v: "nodes −26%, no wall win, 2 of 49 trees exploded", p: "Reusing an anchor basis across trials gave identical trial gains, but the per-trial cost is real simplex work, not restore cost.", l: "Any change to post-episode LP state can blow up trees on plateau-sensitive instances." },
  { t: "Re-deriving SD rows at restarts", v: "not shipped", p: "Rebuilding the strong-duality rows after a MIP restart was measured in gated, first-only and unconditional variants.", l: "None of the variants made it onto the tap list." },
  { t: "Choosing duals on the optimal face", v: "zero opportunity", p: "The idea: pick a different optimal dual to get stronger reduced costs for probing. A census on xu, bmilplib, interKP and eil33 found the relevant sides are already satisfied or basic.", l: "Measure the opportunity before building the mechanism." },
  { t: "Dual-degeneracy tie-breaks", v: "family-specific", p: "Re-picking within a tie window of the product score helps some families and hurts others.", l: "No single rule wins across families, so the default stays simple." },
];

export const exitCodes = [
  [0, "Cheers", "Proven optimal"],
  [2, "Empty glass", "Proven infeasible. A valid answer, not a failure"],
  [3, "Last call", "Time limit reached; there may be an incumbent"],
  [4, "Gone flat", "Numerical trouble"],
  [7, "Overflowing", "Memory limit; bounds and incumbent stay valid"],
  [1, "Wrong bar", "No result: usage error, missing instance, exception"],
];

export const flags = [
  ["-i <path>", "required", "Instance path without extension (.mps.gz + .aux)"],
  ["-t <secs>", "3600", "Time limit"],
  ["-r <mode>", "lp-lp", "Relaxation: lp-lp, or mip-lp (the leader keeps its integrality)"],
  ["-b <rule>", "max-product", "Pair branching rule; score |s|·|λ|"],
  ["-C <mode>", "root", "Complementarity cuts: none, root, node, both"],
  ["-j <N>", "1", "Threads; at 2 or more the tree search runs in parallel"],
  ["-P <mode>", "improve", "PADM stopping mode, or off"],
  ["-o name=value", "", "Any bilevel_* option from the tap list, or a HiGHS option"],
  ["--preset <name>", "none", "A house blend, applied before your own settings"],
];

export const quickStart = `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/bin/beers -i path/to/instance -t 300`;
