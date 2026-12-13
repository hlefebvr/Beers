// /llms.txt: a plain-text digest of the site for agents, from the same sources as the pages.
import options from "../generated/options.json";
import { taps } from "../data/taps.js";
import { flags, exitCodes, quickStart, readingList, repoUrl } from "../data/site.js";

export function GET() {
  const lines = [
    "# Beers",
    "",
    "> A Bilevel Exact and Extensible Research Solver. Solves linear bilevel problems through the KKT",
    "> reformulation with a complementarity branch-and-bound: each condition lambda_i * slack_i = 0 is a",
    "> pair on the model and is enforced by branching, with no binary indicators and no big-M. Derived from",
    "> HiGHS 1.15.1, whose presolve, MIP framework and interior point solver it uses; its own dual simplex,",
    "> Beers LP, solves the simplex LPs.",
    "> Both levels are treated as continuous: integer variables in an instance are relaxed, so the result",
    "> is the optimum of the continuous problem, not of the integer one.",
    "",
    "## Run",
    "",
    "```",
    quickStart,
    "```",
    "",
    "Instances: an .mps or .mps.gz model plus an .aux file (BOBILib format, https://bobilib.org) naming the follower's rows,",
    "columns and objective. Pass the path without the extension.",
    "",
    "## Flags",
    "",
    ...flags.map(([f, d, w]) => `- \`${f}\`${d ? ` (default ${d})` : ""}: ${w}`),
    "",
    "## Exit codes",
    "",
    ...exitCodes.map(([c, , m]) => `- ${c}: ${m}`),
    "",
    "## Options",
    "",
    "Set with `-o name=value`, `--options-file <path>` or `--preset <name>` (presets: `literature`).",
    "Format: name (type, default; value under --preset literature if it differs): description.",
    "",
    ...options.map((o) => {
      const lit = o.literature ? `; literature ${o.literature}` : "";
      return `- \`${o.name}\` (${o.type}, default ${o.default}${lit}): ${taps[o.name]?.what ?? o.summary}`;
    }),
    "",
    "## Read next",
    "",
    `Source: ${repoUrl}. This digest is deliberately short; for anything beyond running the solver, read these:`,
    "",
    ...readingList.map(([name, url, what]) => `- [${name}](${url}): ${what}`),
    "",
    "## Pages",
    "",
    "- /how-its-brewed/: what runs when, and the design decisions",
    "- /tap-list/: options, presets, flags, exit codes",
    "- /brewing-history/: benchmark results per release",
    "- /spilled-batches/: measured negative results",
    "- /bar-staff/: contributors, citation, how to contribute",
    "",
  ];
  return new Response(lines.join("\n"), { headers: { "Content-Type": "text/plain; charset=utf-8" } });
}
