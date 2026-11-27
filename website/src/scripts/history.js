// Charts for the Brewing history page. Hand-written SVG; all marks share one scale per axis.
const NS = "http://www.w3.org/2000/svg";
const el = (tag, attrs = {}, parent) => {
  const e = document.createElementNS(NS, tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]);
  if (parent) parent.appendChild(e);
  return e;
};
const text = (parent, attrs, s) => { const t = el("text", attrs, parent); t.textContent = s; return t; };

function niceTicks(lo, hi, n) {
  const step0 = (hi - lo) / n, mag = Math.pow(10, Math.floor(Math.log10(step0))), err = step0 / mag;
  const step = (err >= 7.5 ? 10 : err >= 3.5 ? 5 : err >= 1.5 ? 2 : 1) * mag;
  const t = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) t.push(+v.toFixed(6));
  return t;
}

export function initHistory(bench) {
  if (!bench.sets.length) return;
  const tip = document.getElementById("tip");
  const tipOn = (node, msg) => {
    node.addEventListener("mousemove", (e) => {
      tip.textContent = msg();
      tip.hidden = false;
      tip.style.left = e.clientX + 12 + "px";
      tip.style.top = e.clientY - 28 + "px";
    });
    node.addEventListener("mouseleave", () => (tip.hidden = true));
  };
  let setIdx = 0, metric = "solved";

  function lineChart(svg, W, H, labels, values, { lo, hi, fmt }) {
    svg.innerHTML = "";
    const m = { l: 52, r: 20, t: 22, b: 32 };
    const x = (i) => m.l + (W - m.l - m.r) * (values.length === 1 ? 0.5 : i / (values.length - 1));
    const y = (v) => H - m.b - ((H - m.t - m.b) * (v - lo)) / (hi - lo);
    const g = el("g", { class: "grid" }, svg), ax = el("g", { class: "axis" }, svg);
    for (const t of niceTicks(lo, hi, 4)) {
      el("line", { x1: m.l, x2: W - m.r, y1: y(t), y2: y(t) }, g);
      text(ax, { x: m.l - 8, y: y(t) + 4, "text-anchor": "end" }, t);
    }
    labels.forEach((l, i) => text(ax, { x: x(i), y: H - 10, "text-anchor": "middle" }, l));
    const pts = values.map((v, i) => [x(i), y(v)]);
    el("path", { d: `M${pts[0][0]},${y(lo)} ${pts.map((p) => `L${p[0]},${p[1]}`).join(" ")} L${pts.at(-1)[0]},${y(lo)} Z`, fill: "var(--amber)", "fill-opacity": "0.14" }, svg);
    el("path", { d: "M" + pts.map((p) => p.join(",")).join(" L"), fill: "none", stroke: "var(--amber)", "stroke-width": 2.5, "stroke-linejoin": "round" }, svg);
    pts.forEach((p, i) => {
      const last = i === pts.length - 1;
      const c = el("circle", { cx: p[0], cy: p[1], r: last ? 5.5 : 4, fill: last ? "var(--amber)" : "var(--surface)", stroke: "var(--amber)", "stroke-width": 2 }, svg);
      text(svg, { x: p[0], y: p[1] - 10, "text-anchor": last && pts.length > 1 ? "end" : "middle", fill: "var(--ink)", "font-family": "var(--f-mono)", "font-size": 12, "font-weight": 600 }, fmt(values[i]));
      tipOn(c, () => `${labels[i]}: ${fmt(values[i])}`);
    });
  }

  function renderMain() {
    const s = bench.sets[setIdx], sum = s.summary, last = sum.at(-1), labels = sum.map((r) => r.tag);
    const wrong = sum.reduce((a, r) => a + r.wrong, 0);
    const wrongText = wrong === 0 ? "No wrong answers in any batch." : `${wrong} wrong answer${wrong === 1 ? "" : "s"} across all batches.`;
    const n = last.n;
    if (metric === "solved") {
      document.getElementById("mainTitle").textContent = "Instances solved";
      document.getElementById("mainNote").textContent = `Out of ${n} instances, ${s.limit} s limit. Higher is better. ${wrongText}`;
      const vals = sum.map((r) => r.solved);
      lineChart(document.getElementById("mainChart"), 900, 300, labels, vals, { lo: Math.max(0, Math.floor((Math.min(...vals) * 0.9) / 10) * 10), hi: n, fmt: (v) => v });
    } else {
      document.getElementById("mainTitle").textContent = "Shifted geometric mean time (s)";
      document.getElementById("mainNote").textContent = `Shift ${bench.shift} s, on the instances every batch solves. Lower is better. ${wrongText}`;
      const vals = sum.map((r) => r.sgm ?? 0);
      const hi = niceTicks(0, Math.max(...vals) * 1.15, 4).at(-1) || 1;
      lineChart(document.getElementById("mainChart"), 900, 300, labels, vals, { lo: 0, hi, fmt: (v) => v.toFixed(1) + " s" });
    }
  }

  function renderFamilies() {
    const s = bench.sets[setIdx], svg = document.getElementById("famChart"), a = s.summary[0], b = s.summary.at(-1);
    svg.innerHTML = "";
    const W = 440, m = { l: 112, r: 46, t: 6 }, rowH = Math.min(44, 250 / s.families.length), bw = W - m.l - m.r;
    svg.setAttribute("viewBox", `0 0 ${W} ${m.t + rowH * s.families.length + 26}`);
    const g = el("g", { class: "grid" }, svg), ax = el("g", { class: "axis" }, svg);
    for (const t of [0, 0.5, 1]) {
      el("line", { x1: m.l + bw * t, x2: m.l + bw * t, y1: m.t, y2: m.t + rowH * s.families.length }, g);
      text(ax, { x: m.l + bw * t, y: m.t + rowH * s.families.length + 16, "text-anchor": "middle" }, t * 100 + "%");
    }
    s.families.forEach((f, i) => {
      const y0 = m.t + i * rowH + (rowH - 22) / 2, va = a.families[f], vb = b.families[f];
      text(svg, { x: m.l - 10, y: y0 + 15, "text-anchor": "end", fill: "var(--ink)", "font-size": 12, "font-family": "var(--f-body)" }, f);
      el("rect", { x: m.l, y: y0, width: bw * va, height: 22, rx: 3, fill: "var(--amber)", "fill-opacity": 0.22 }, svg);
      const r = el("rect", { x: m.l, y: y0 + 6, width: bw * vb, height: 10, rx: 2, fill: "var(--amber)" }, svg);
      text(svg, { x: m.l + bw * Math.max(va, vb) + 6, y: y0 + 15, fill: "var(--ink)", "font-family": "var(--f-mono)", "font-size": 11 }, Math.round(vb * 100) + "%");
      tipOn(r, () => `${f}: ${Math.round(va * 100)}% in ${a.tag}, ${Math.round(vb * 100)}% in ${b.tag}`);
    });
  }

  const selA = document.getElementById("selA"), selB = document.getElementById("selB");
  function fillSelects() {
    const tags = bench.sets[setIdx].summary.map((r) => r.tag);
    selA.innerHTML = tags.map((t, i) => `<option value="${i}" ${i === Math.max(0, tags.length - 3) ? "selected" : ""}>${t}</option>`).join("");
    selB.innerHTML = tags.map((t, i) => `<option value="${i}" ${i === tags.length - 1 ? "selected" : ""}>${t}</option>`).join("");
  }
  function renderScatter() {
    const s = bench.sets[setIdx], a = +selA.value, b = +selB.value, svg = document.getElementById("scatter");
    svg.innerHTML = "";
    const W = 440, H = 320, m = { l: 48, r: 14, t: 12, b: 38 }, minT = 0.05, lo = Math.log10(minT), hi = Math.log10(s.limit);
    const sx = (v) => m.l + ((W - m.l - m.r) * (Math.log10(v) - lo)) / (hi - lo);
    const sy = (v) => H - m.b - ((H - m.t - m.b) * (Math.log10(v) - lo)) / (hi - lo);
    const g = el("g", { class: "grid" }, svg), ax = el("g", { class: "axis" }, svg);
    for (const t of [0.1, 1, 10, 100, s.limit].filter((t) => t <= s.limit)) {
      el("line", { x1: sx(t), x2: sx(t), y1: m.t, y2: H - m.b }, g);
      el("line", { x1: m.l, x2: W - m.r, y1: sy(t), y2: sy(t) }, g);
      text(ax, { x: sx(t), y: H - m.b + 16, "text-anchor": "middle" }, t);
      text(ax, { x: m.l - 6, y: sy(t) + 4, "text-anchor": "end" }, t);
    }
    text(ax, { x: (m.l + W - m.r) / 2, y: H - 4, "text-anchor": "middle" }, s.summary[a].tag + " (s)");
    const cy = (m.t + H - m.b) / 2;
    text(ax, { x: 12, y: cy, "text-anchor": "middle", transform: `rotate(-90 12 ${cy})` }, s.summary[b].tag + " (s)");
    el("line", { x1: sx(minT), y1: sy(minT), x2: sx(s.limit), y2: sy(s.limit), stroke: "var(--muted)", "stroke-dasharray": "4 4" }, svg);
    let faster = 0, slower = 0;
    s.instances.forEach((name, i) => {
      const ta0 = s.times[a][i], tb0 = s.times[b][i];
      if (ta0 == null || tb0 == null) return;
      const ta = Math.max(minT, ta0), tb = Math.max(minT, tb0);
      if (tb < ta * 0.9) faster++;
      else if (tb > ta * 1.1) slower++;
      const c = el("circle", { cx: sx(ta), cy: sy(tb), r: 3.4, fill: tb <= ta ? "var(--amber)" : "var(--warn)", "fill-opacity": 0.7 }, svg);
      tipOn(c, () => `${name}: ${ta0.toFixed(2)} s → ${tb0.toFixed(2)} s`);
    });
    text(svg, { x: W - m.r - 4, y: m.t + 14, "text-anchor": "end", fill: "var(--ink)", "font-family": "var(--f-mono)", "font-size": 11 }, `${faster} faster · ${slower} slower (±10%)`);
  }

  function seg(id, set) {
    const root = document.getElementById(id);
    root.addEventListener("click", (e) => {
      const b = e.target.closest("button");
      if (!b) return;
      for (const x of root.querySelectorAll("button")) x.setAttribute("aria-pressed", String(x === b));
      set(b.dataset.v);
      renderAll();
    });
  }
  function renderAll() { renderMain(); renderFamilies(); renderScatter(); }
  seg("setSeg", (v) => { setIdx = +v; fillSelects(); });
  seg("metricSeg", (v) => (metric = v));
  selA.addEventListener("change", renderScatter);
  selB.addEventListener("change", renderScatter);
  fillSelects();
  renderAll();
}
