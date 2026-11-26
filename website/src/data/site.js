// Hand-written site content that is not generated from the repository.

export const decisions = [
  ["Branch on pairs, never on big-M binaries", "A big-M indicator per follower row gives a weak relaxation and numerics that depend on M. Branching on the pair keeps the LP relaxation exact and the model free of guessed constants."],
  ["Bilevel presolve never shrinks the instance", "Bilevel reductions pin bounds, change row senses and skip pair registration. Indices stay valid downstream, so there is no bilevel postsolve to get wrong."],
  ["Budgets in simplex ticks, not seconds", "Heuristic, probe and phase budgets count simplex work instead of wall-clock time, so a serial run reproduces from its seed on any machine and load. The overall time limit stays wall clock, and the parallel tree is not deterministic."],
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
