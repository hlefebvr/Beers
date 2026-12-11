// Benchmark results: one JSON file per instance set and release tag, at
// data/runs/<set>/<tag>.json (format: data/README.md). Until real runs exist,
// scripts/prepare.mjs writes synthetic ones to src/generated/runs/ and every page
// that shows them says so.
const real = import.meta.glob("../../data/runs/*/*.json", { eager: true, import: "default" });
const synthetic = import.meta.glob("../generated/runs/*/*.json", { eager: true, import: "default" });

// Known optima shared by all runs: data/optima.csv, "instance,optimum" per line,
// the optimum a number or "infeasible"; "#" starts a comment line.
const optimaFile = Object.values(import.meta.glob("../../data/optima.csv", { eager: true, query: "?raw", import: "default" }))[0] ?? "";

export const SHIFT = 10;
const cmpTag = (a, b) => a.localeCompare(b, undefined, { numeric: true });
const same = (a, b) => (a === "infeasible" || b === "infeasible" ? a === b : Math.abs(a - b) <= 1e-6 * Math.max(1, Math.abs(b)));

function parseOptima(textIn) {
  const optima = new Map();
  let header = false;
  textIn.split(/\r?\n/).forEach((raw, k) => {
    const line = raw.trim();
    if (!line || line.startsWith("#")) return;
    const where = `data/optima.csv line ${k + 1}`;
    const cells = line.split(",").map((c) => c.trim());
    if (!header) {
      if (cells.join(",") !== "instance,optimum") throw new Error(`${where}: expected the header "instance,optimum"`);
      header = true;
      return;
    }
    if (cells.length !== 2 || !cells[0]) throw new Error(`${where}: expected "instance,optimum"`);
    const [instance, v] = cells;
    const value = v === "infeasible" ? v : v !== "" && isFinite(Number(v)) ? Number(v) : null;
    if (value == null) throw new Error(`${where}: optimum "${v}" is neither a number nor "infeasible"`);
    if (optima.has(instance)) throw new Error(`${where}: ${instance} is listed twice`);
    optima.set(instance, value);
  });
  return optima;
}
const optima = parseOptima(optimaFile);

// Fill each result's known optimum from data/optima.csv. A run file may carry its
// own, but it must agree with the list, or the build stops.
function withOptima(run) {
  return {
    ...run,
    results: run.results.map((r) => {
      const known = optima.get(r.instance);
      if (known === undefined) return r;
      if (r.known_optimum != null && !same(r.known_optimum, known))
        throw new Error(`benchmark run ${run.set}/${run.tag}: ${r.instance} has known_optimum ${r.known_optimum}, data/optima.csv says ${known}`);
      return { ...r, known_optimum: known };
    }),
  };
}

// A result is wrong when it contradicts the known optimum: it claims infeasible for a
// feasible instance, claims an optimum for an infeasible one, or reports an objective
// that is off. A claimed optimum with no objective cannot be checked, so it counts as
// wrong rather than as solved.
function isWrong(r) {
  const known = r.known_optimum;
  if (known == null) return false;
  if (known === "infeasible") return r.status === "optimal";
  if (r.status === "infeasible") return true;
  if (r.status !== "optimal") return false;
  if (r.objective == null) return true;
  return !same(r.objective, known);
}
const isSolved = (r) => (r.status === "optimal" || r.status === "infeasible") && !isWrong(r);

// Shifted geometric mean of `times`, all already capped at the time limit.
export function sgm(times, shift = SHIFT) {
  if (!times.length) return null;
  return Math.exp(times.reduce((a, t) => a + Math.log(t + shift), 0) / times.length) - shift;
}

// A run file names its set and tag twice, by its path and by its fields; they must
// agree, or a copied file lands in the wrong set. Every result needs an instance and
// every solved one a time.
function checkRun(path, run) {
  const [, set, tag] = path.match(/([^/]+)\/([^/]+)\.json$/) ?? [];
  if (run.set !== set || run.tag !== tag)
    throw new Error(`benchmark run ${set}/${tag}.json: its fields say set "${run.set}", tag "${run.tag}"`);
  const seen = new Set();
  for (const r of run.results) {
    if (!r.instance) throw new Error(`benchmark run ${set}/${tag}: a result has no instance`);
    if (seen.has(r.instance)) throw new Error(`benchmark run ${set}/${tag}: ${r.instance} is listed twice`);
    seen.add(r.instance);
    if ((r.status === "optimal" || r.status === "infeasible") && !(Number.isFinite(r.time) && r.time >= 0))
      throw new Error(`benchmark run ${set}/${tag}: ${r.instance} is ${r.status} but has no valid time (${r.time})`);
  }
  return run;
}

const runs = () => {
  const files = Object.keys(real).length ? real : synthetic;
  return {
    isSynthetic: files === synthetic,
    all: Object.entries(files).map(([path, run]) => withOptima(checkRun(path, run))),
  };
};

// The run files for the download endpoints, with the known optima of
// data/optima.csv filled in, as the page uses them: [{ set, tag, run }].
export function runFiles() {
  return runs().all.map((run) => ({ set: run.set, tag: run.tag, run }));
}

export function loadBench() {
  const { isSynthetic, all } = runs();
  const bySet = {};
  for (const run of all) (bySet[run.set] ||= []).push(run);

  const sets = Object.entries(bySet).map(([name, runs]) => {
    runs.sort((a, b) => cmpTag(a.tag, b.tag));
    const first = runs[0];

    // data/README.md: all runs of a set share one time limit and one instance list,
    // or the plot over releases compares different things.
    const limit = first.time_limit;
    const odd = runs.filter((r) => r.time_limit !== limit).map((r) => r.tag);
    if (odd.length) throw new Error(`benchmark set ${name}: ${odd.join(", ")} not run at the ${limit} s limit of ${first.tag}`);
    const instances = first.results.map((x) => x.instance).sort();
    const key = instances.join("\n");
    for (const run of runs) {
      const names = run.results.map((x) => x.instance).sort();
      if (names.join("\n") !== key) {
        const a = new Set(instances), b = new Set(names);
        const missing = instances.filter((n) => !b.has(n)), extra = names.filter((n) => !a.has(n));
        throw new Error(
          `benchmark set ${name}: ${run.tag} has a different instance list than ${first.tag}` +
            (missing.length ? `; missing ${missing.slice(0, 3).join(", ")}${missing.length > 3 ? " …" : ""}` : "") +
            (extra.length ? `; extra ${extra.slice(0, 3).join(", ")}${extra.length > 3 ? " …" : ""}` : ""),
        );
      }
    }

    const index = new Map(instances.map((n, i) => [n, i]));
    const family = Array(instances.length).fill("other");
    const times = [], solved = [], wrong = [];
    for (const run of runs) {
      const t = Array(instances.length), s = Array(instances.length), w = Array(instances.length);
      for (const r of run.results) {
        const i = index.get(r.instance);
        family[i] = r.family || family[i];
        s[i] = isSolved(r);
        w[i] = isWrong(r);
        t[i] = s[i] ? Math.min(r.time, limit) : limit;
      }
      times.push(t);
      solved.push(s);
      wrong.push(w);
    }

    const releases = runs.map((run, k) => ({
      tag: run.tag,
      // A release under non-default settings (data/README.md); not in the release line.
      variant: run.variant ?? null,
      date: run.date,
      commit: run.commit ?? null,
      command: run.command ?? null,
      seed: run.seed ?? null,
      solved: solved[k].filter(Boolean).length,
      wrong: wrong[k].filter(Boolean).length,
      sgm: sgm(times[k]),
    }));

    // The machine as the latest run describes it; schema 1 has one line of text.
    const m = runs.at(-1).machine;
    const machine = m == null ? [] : typeof m === "string" ? [["Machine", m]] : [
      ["CPU", m.cpu], ["Memory", m.memory], ["OS", m.os], ["Compiler", m.compiler], ["Notes", m.notes],
    ].filter(([, v]) => v);

    // How many instances the wrong-answer check covers (a known optimum in any run).
    const known = instances.filter((n) => runs.some((run) => run.results.some((r) => r.instance === n && r.known_optimum != null))).length;

    return {
      name,
      known,
      limit,
      threads: first.threads,
      machine,
      instances,
      family,
      families: [...new Set(family)].sort(),
      times,
      solved,
      releases,
    };
  });
  sets.sort((a, b) => a.instances.length - b.instances.length);
  return { synthetic: isSynthetic, sets, shift: SHIFT };
}
