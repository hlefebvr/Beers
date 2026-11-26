// Benchmark results: one JSON file per instance set and release tag, at
// data/runs/<set>/<tag>.json (format: data/README.md). Until real runs exist,
// scripts/prepare.mjs writes synthetic ones to src/generated/runs/ and every page
// that shows them says so.
const real = import.meta.glob("../../data/runs/*/*.json", { eager: true, import: "default" });
const synthetic = import.meta.glob("../generated/runs/*/*.json", { eager: true, import: "default" });

const SHIFT = 10;
const cmpTag = (a, b) => a.localeCompare(b, undefined, { numeric: true });

function isWrong(r) {
  if (r.known_optimum == null) return false;
  if (r.status === "infeasible") return true;
  if (r.status !== "optimal" || r.objective == null) return false;
  return Math.abs(r.objective - r.known_optimum) > 1e-6 * Math.max(1, Math.abs(r.known_optimum));
}
const isSolved = (r) => (r.status === "optimal" || r.status === "infeasible") && !isWrong(r);

export function loadBench() {
  const files = Object.keys(real).length ? real : synthetic;
  const isSynthetic = files === synthetic;
  const bySet = {};
  for (const run of Object.values(files)) (bySet[run.set] ||= []).push(run);

  const sets = Object.entries(bySet).map(([name, runs]) => {
    runs.sort((a, b) => cmpTag(a.tag, b.tag));
    const instances = [...new Set(runs.flatMap((r) => r.results.map((x) => x.instance)))].sort();
    const index = new Map(instances.map((n, i) => [n, i]));
    const family = Array(instances.length).fill("other");
    const limit = runs[0].time_limit;
    const times = [], solved = [];
    for (const run of runs) {
      const t = Array(instances.length).fill(null), s = Array(instances.length).fill(false);
      for (const r of run.results) {
        const i = index.get(r.instance);
        family[i] = r.family || family[i];
        s[i] = isSolved(r);
        t[i] = s[i] ? r.time : run.time_limit;
      }
      times.push(t);
      solved.push(s);
    }
    const allSolved = instances.map((_, i) => solved.every((s) => s[i]));
    const families = [...new Set(family)].sort();
    const summary = runs.map((run, k) => {
      const common = instances.map((_, i) => i).filter((i) => allSolved[i]);
      const sgm = common.length
        ? Math.exp(common.reduce((a, i) => a + Math.log(times[k][i] + SHIFT), 0) / common.length) - SHIFT
        : null;
      return {
        tag: run.tag,
        date: run.date,
        solved: solved[k].filter(Boolean).length,
        wrong: run.results.filter(isWrong).length,
        n: run.results.length,
        sgm,
        families: Object.fromEntries(
          families.map((f) => {
            const idx = instances.map((_, i) => i).filter((i) => family[i] === f);
            return [f, idx.filter((i) => solved[k][i]).length / idx.length];
          }),
        ),
      };
    });
    return {
      name,
      limit,
      threads: runs[0].threads,
      machine: runs[0].machine,
      instances,
      family,
      families,
      times,
      summary,
      notes: runs.map((r) => ({ tag: r.tag, date: r.date, notes: r.notes || [] })),
    };
  });
  sets.sort((a, b) => a.instances.length - b.instances.length);
  return { synthetic: isSynthetic, sets, shift: SHIFT };
}
