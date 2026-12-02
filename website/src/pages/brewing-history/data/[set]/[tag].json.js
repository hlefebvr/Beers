// The benchmark run files of Brewing history, as they are in data/runs/.
import { runFiles } from "../../../../lib/bench.js";

export function getStaticPaths() {
  return runFiles().map(({ set, tag, run }) => ({ params: { set, tag }, props: { run } }));
}

export function GET({ props }) {
  return new Response(JSON.stringify(props.run, null, 2) + "\n", {
    headers: { "Content-Type": "application/json; charset=utf-8" },
  });
}
