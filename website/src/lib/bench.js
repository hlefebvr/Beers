// Benchmark results: one JSON file per instance set and release tag, at
// data/runs/<set>/<tag>.json (format: data/README.md). Until real runs exist,
// scripts/prepare.mjs writes synthetic ones to src/generated/runs/ and every page
// that shows them says so.
const real = import.meta.glob("../../data/runs/*/*.json", { eager: true, import: "default" });
const synthetic = import.meta.glob("../generated/runs/*/*.json", { eager: true, import: "default" });

export const SHIFT = 10;
const cmpTag = (a, b) => a.localeCompare(b, undefined, { numeric: true });

// A claimed optimum is wrong unless its objective matches the known one; one with no
// objective cannot be checked, so it counts as wrong rather than as solved.
function isWrong(r) {
  if (r.known_optimum == null) return false;
  if (r.status === "infeasible") return true;
  if (r.status !== "optimal") return false;
  if (r.objective == null) return true;
  return Math.abs(r.objective - r.known_optimum) > 1e-6 * Math.max(1, Math.abs(r.known_optimum));
}
const isSolved = (r) => (r.status === "optimal" || r.status === "infeasible") && !isWrong(r);

// Shifted geometric mean of `times`, all already capped at the time limit.
export function sgm(times, shift = SHIFT) {
  if (!times.length) return null;
  return Math.exp(times.reduce((a, t) => a + Math.log(t + shift), 0) / times.length) - shift;
}

// The raw run files, for the download endpoints: [{ set, tag, run }].
export function runFiles() {
  const files = Object.keys(real).length ? real : synthetic;
  return Object.values(files).map((run) => ({ set: run.set, tag: run.tag, run }));
}

export function loadBench() {
  const files = Object.keys(real).length ? real : synthetic;
  const isSynthetic = files === synthetic;
  const bySet = {};
  for (const run of Object.values(files)) (bySet[run.set] ||= []).push(run);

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
            (extra.length ? `; extra ${extra.slice(0, 3).join(", ")}${extra.length > 3 ? " …" : ""}` : "") +
            (names.length !== new Set(names).size ? "; duplicate instances" : ""),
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
        t[i] = s[i] ? Math.min(Math.max(r.time, 0), limit) : limit;
      }
      times.push(t);
      solved.push(s);
      wrong.push(w);
    }

    const releases = runs.map((run, k) => ({
      tag: run.tag,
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

    return {
      name,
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
