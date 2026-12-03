// The benchmark run files of Brewing history as CSV: one row per instance, with
// the run's metadata left to the JSON file.
import { runFiles } from "../../../../lib/bench.js";

const COLUMNS = ["instance", "family", "status", "time", "objective", "known_optimum", "primal_bound", "dual_bound"];
const cell = (v) => {
  if (v == null) return "";
  const s = String(v);
  return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
};

export function getStaticPaths() {
  return runFiles().map(({ set, tag, run }) => ({ params: { set, tag }, props: { run } }));
}

export function GET({ props }) {
  const rows = props.run.results.map((r) => COLUMNS.map((c) => cell(r[c])).join(","));
  return new Response([COLUMNS.join(","), ...rows].join("\n") + "\n", {
    headers: { "Content-Type": "text/csv; charset=utf-8" },
  });
}
