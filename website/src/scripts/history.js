// Charts and comparison tables for the Brewing history page. Hand-written SVG; the
// numbers follow the definitions in data/README.md (SGM over all instances, unsolved
// and wrong ones at the time limit).
const NS = "http://www.w3.org/2000/svg";
const el = (tag, attrs = {}, parent) => {
  const e = document.createElementNS(NS, tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]);
  if (parent) parent.appendChild(e);
  return e;
};
const text = (parent, attrs, s) => { const t = el("text", attrs, parent); t.textContent = s; return t; };
const html = (tag, attrs = {}, s = "") => {
  const e = document.createElement(tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]);
  e.textContent = s;
  return e;
};

function niceTicks(lo, hi, n) {
  const step0 = (hi - lo) / n, mag = Math.pow(10, Math.floor(Math.log10(step0))), err = step0 / mag;
  const step = (err >= 7.5 ? 10 : err >= 3.5 ? 5 : err >= 1.5 ? 2 : 1) * mag;
  const t = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) t.push(+v.toFixed(6));
  return t;
}
// A round axis top at or above v, from the same steps niceTicks uses.
function niceTop(v) {
  const t = niceTicks(0, v, 4);
  const step = t.length > 1 ? t[1] - t[0] : v || 1;
  return Math.ceil(v / step - 1e-9) * step || 1;
}
const short = (tag) => tag.replace(/^beers-/, "");
const fmtS = (v) => (v == null ? "–" : v < 10 ? v.toFixed(2) : v < 100 ? v.toFixed(1) : v.toFixed(0));
const fmtR = (v) => (v == null || !isFinite(v) ? "–" : v.toFixed(3));
const sgm = (ts, shift) => (ts.length ? Math.exp(ts.reduce((a, t) => a + Math.log(t + shift), 0) / ts.length) - shift : null);

// Times under one second are compared as one second, so timer noise on trivial
// instances does not count as faster or slower.
const FLOOR = 1;
const faster = (ta, tb) => Math.max(tb, FLOOR) < 0.9 * Math.max(ta, FLOOR);
const slower = (ta, tb) => Math.max(tb, FLOOR) > 1.1 * Math.max(ta, FLOOR);

export function initHistory(bench) {
  if (!bench.sets.length) return;
  const tip = document.getElementById("tip");
  const showTip = (e, msg) => {
    tip.textContent = msg;
    tip.hidden = false;
    tip.style.left = Math.min(e.clientX + 12, innerWidth - tip.offsetWidth - 8) + "px";
    tip.style.top = e.clientY - 34 + "px";
  };
  const tipOn = (node, msg) => {
    node.addEventListener("mousemove", (e) => showTip(e, msg()));
    node.addEventListener("mouseleave", () => (tip.hidden = true));
  };
  let setIdx = 0;
  const set = () => bench.sets[setIdx];

  // One value per release; `bad[i]` > 0 draws a wrong-answer marker under that point.
  // A variant (a release under other settings) is a separate point in its own
  // colour: the line joins the releases only.
  function lineChart(svg, labels, values, { lo, hi, fmt, bad, name, variant = [] }) {
    svg.innerHTML = "";
    // Release labels are slanted so long tags (v0.4.0-literature) do not collide.
    const W = 440, H = 300, m = { l: 46, r: 18, t: 24, b: 80 };
    const x = (i) => m.l + (W - m.l - m.r) * (values.length === 1 ? 0.5 : i / (values.length - 1));
    const y = (v) => H - m.b - ((H - m.t - m.b) * (v - lo)) / (hi - lo);
    const g = el("g", { class: "grid" }, svg), ax = el("g", { class: "axis" }, svg);
    for (const t of niceTicks(lo, hi, 4)) {
      el("line", { x1: m.l, x2: W - m.r, y1: y(t), y2: y(t) }, g);
      text(ax, { x: m.l - 8, y: y(t) + 4, "text-anchor": "end" }, t);
    }
    labels.forEach((l, i) => {
      const lx = x(i) + 4, ly = H - m.b + 16;
      text(ax, { x: lx, y: ly, "text-anchor": "end", transform: `rotate(-35 ${lx} ${ly})`, ...(variant[i] ? { style: "fill: var(--variant)" } : {}) }, l);
    });
    const pts = values.map((v, i) => [x(i), y(v)]);
    const line = pts.filter((_, i) => !variant[i]);
    const lastRelease = pts.findLastIndex((_, i) => !variant[i]);
    if (line.length) {
      el("path", { d: `M${line[0][0]},${y(lo)} ${line.map((p) => `L${p[0]},${p[1]}`).join(" ")} L${line.at(-1)[0]},${y(lo)} Z`, fill: "var(--amber)", "fill-opacity": "0.14" }, svg);
      el("path", { d: "M" + line.map((p) => p.join(",")).join(" L"), fill: "none", stroke: "var(--amber)", "stroke-width": 2.5, "stroke-linejoin": "round" }, svg);
    }
    pts.forEach((p, i) => {
      const last = i === lastRelease, colour = variant[i] ? "var(--variant)" : "var(--amber)";
      const anchor = pts.length > 1 && i === pts.length - 1 ? "end" : pts.length > 1 && i === 0 ? "start" : "middle";
      if (bad?.[i]) {
        el("circle", { cx: p[0], cy: p[1], r: 9, fill: "none", stroke: "var(--warn)", "stroke-width": 2 }, svg);
        text(svg, { x: p[0], y: p[1] + 24, "text-anchor": anchor, fill: "var(--warn)", "font-family": "var(--f-mono)", "font-size": 11, "font-weight": 600 }, `${bad[i]} wrong`);
      }
      const c = variant[i]
        ? el("rect", { x: p[0] - 4.5, y: p[1] - 4.5, width: 9, height: 9, transform: `rotate(45 ${p[0]} ${p[1]})`, fill: "var(--surface)", stroke: colour, "stroke-width": 2 }, svg)
        : el("circle", { cx: p[0], cy: p[1], r: last ? 5.5 : 4, fill: last ? colour : "var(--surface)", stroke: colour, "stroke-width": 2 }, svg);
      text(svg, { x: p[0], y: p[1] - 11, "text-anchor": anchor, fill: variant[i] ? "var(--variant)" : "var(--ink)", "font-family": "var(--f-mono)", "font-size": 12, "font-weight": 600 }, fmt(values[i]));
      tipOn(c, () => `${labels[i]}${variant[i] ? " (variant)" : ""}: ${name} ${fmt(values[i])}${bad?.[i] ? `, ${bad[i]} wrong` : ""}`);
    });
  }

  function renderHistory() {
    const s = set(), rel = s.releases, labels = rel.map((r) => short(r.tag)), n = s.instances.length;
    const wrong = rel.reduce((a, r) => a + r.wrong, 0);
    const sg = rel.map((r) => r.sgm), variant = rel.map((r) => !!r.variant);
    lineChart(document.getElementById("sgmChart"), labels, sg, {
      lo: 0, hi: niceTop(Math.max(...sg) * 1.15), fmt: (v) => fmtS(v) + " s", name: "SGM(10)", variant,
    });
    const sv = rel.map((r) => r.solved);
    lineChart(document.getElementById("solvedChart"), labels, sv, {
      lo: Math.max(0, Math.floor((Math.min(...sv) * 0.9) / 10) * 10), hi: n, fmt: (v) => v, bad: rel.map((r) => r.wrong), name: "solved", variant,
    });
    document.getElementById("solvedNote").textContent =
      `Out of ${n} instances. Higher is better. ` +
      (s.known ? `Checked against the known optima of ${s.known} instance${s.known === 1 ? "" : "s"}: ` +
        (wrong ? "a red ring marks a release with wrong answers, which do not count as solved." : "no release has a wrong answer.")
        : "No known optima yet, so wrong answers cannot be detected.");
  }

  // ----- A against B -----------------------------------------------------------
  const selA = document.getElementById("selA"), selB = document.getElementById("selB");
  function fillSelects() {
    const rel = set().releases, tags = rel.map((r) => r.tag);
    const opts = (k) => tags.map((t, i) => `<option value="${i}"${i === k ? " selected" : ""}>${t}${rel[i].variant ? " (variant)" : ""}</option>`).join("");
    const main = rel.map((r, i) => (r.variant ? -1 : i)).filter((i) => i >= 0);
    const b = main.at(-1) ?? tags.length - 1, a = main.at(-2) ?? Math.max(0, b - 1);
    selA.innerHTML = opts(a);
    selB.innerHTML = opts(b);
  }

  function compare(idx, a, b) {
    const s = set(), ta = idx.map((i) => s.times[a][i]), tb = idx.map((i) => s.times[b][i]);
    const sa = idx.map((i) => s.solved[a][i]), sb = idx.map((i) => s.solved[b][i]);
    const sgmA = sgm(ta, bench.shift), sgmB = sgm(tb, bench.shift);
    return {
      n: idx.length,
      solvedA: sa.filter(Boolean).length,
      solvedB: sb.filter(Boolean).length,
      sgmA, sgmB,
      ratio: sgmA >= 0.005 ? sgmB / sgmA : null,
      faster: idx.filter((_, k) => faster(ta[k], tb[k])).length,
      slower: idx.filter((_, k) => slower(ta[k], tb[k])).length,
      onlyA: idx.filter((_, k) => sa[k] && !sb[k]).length,
      onlyB: idx.filter((_, k) => sb[k] && !sa[k]).length,
    };
  }
  // Below one second of SGM, a ratio is mostly timer resolution: shown, not marked.
  const ratioClass = (c) =>
    c.ratio == null || Math.max(c.sgmA, c.sgmB) < FLOOR ? "" : c.ratio > 1.05 ? "worse" : c.ratio < 0.95 ? "better" : "";

  function row(tbody, head, c, extra = []) {
    const tr = document.createElement("tr");
    tr.append(html("th", { scope: "row" }, head));
    for (const [v, cls] of [
      [c.n], [c.solvedA], [c.solvedB], [fmtS(c.sgmA)], [fmtS(c.sgmB)], [fmtR(c.ratio), ratioClass(c)], ...extra,
    ]) tr.append(html("td", { class: "num" + (cls ? " " + cls : "") }, String(v)));
    tbody.append(tr);
  }

  function renderSummary(a, b) {
    const s = set(), tbody = document.getElementById("cmpBody");
    tbody.innerHTML = "";
    const all = s.instances.map((_, i) => i);
    const bracket = (k) => all.filter((i) => (s.solved[a][i] || s.solved[b][i]) && Math.max(s.times[a][i], s.times[b][i]) >= k);
    for (const [head, idx] of [["All", all], ["≥ 10 s", bracket(10)], ["≥ 100 s", bracket(100)]]) {
      if (head !== "All" && !idx.length) continue;
      const c = compare(idx, a, b);
      row(tbody, head, c, [[c.faster], [c.slower], [c.onlyA], [c.onlyB]]);
    }
  }

  function renderFamilies(a, b) {
    const s = set(), tbody = document.getElementById("famBody");
    tbody.innerHTML = "";
    for (const f of s.families) {
      const idx = s.instances.map((_, i) => i).filter((i) => s.family[i] === f);
      row(tbody, f, compare(idx, a, b));
    }
  }

  // Solved within t seconds, for every t up to the limit (log axis).
  function renderEcdf(a, b) {
    const s = set(), svg = document.getElementById("ecdf"), tags = s.releases.map((r) => short(r.tag));
    svg.innerHTML = "";
    const W = 440, H = 300, m = { l: 46, r: 14, t: 14, b: 38 }, minT = 0.05, n = s.instances.length;
    const lo = Math.log10(minT), hi = Math.log10(s.limit);
    const curve = (k) => s.times[k].filter((_, i) => s.solved[k][i]).map((t) => Math.max(minT, t)).sort((p, q) => p - q);
    const ca = curve(a), cb = curve(b);
    const sx = (v) => m.l + ((W - m.l - m.r) * (Math.log10(v) - lo)) / (hi - lo);
    const sy = (v) => H - m.b - ((H - m.t - m.b) * v) / n;
    const g = el("g", { class: "grid" }, svg), ax = el("g", { class: "axis" }, svg);
    for (const t of [0.1, 1, 10, 100, s.limit].filter((t) => t <= s.limit)) {
      el("line", { x1: sx(t), x2: sx(t), y1: m.t, y2: H - m.b }, g);
      text(ax, { x: sx(t), y: H - m.b + 16, "text-anchor": "middle" }, t);
    }
    for (const v of niceTicks(0, n, 4)) {
      el("line", { x1: m.l, x2: W - m.r, y1: sy(v), y2: sy(v) }, g);
      text(ax, { x: m.l - 6, y: sy(v) + 4, "text-anchor": "end" }, v);
    }
    text(ax, { x: (m.l + W - m.r) / 2, y: H - 4, "text-anchor": "middle" }, "time limit t (s)");
    const step = (c) => {
      let d = `M${sx(minT)},${sy(0)}`, k = 0;
      for (const t of c) d += ` H${sx(t)} V${sy(++k)}`;
      return d + ` H${sx(s.limit)}`;
    };
    el("path", { d: step(ca), fill: "none", stroke: "var(--muted)", "stroke-width": 2, "stroke-dasharray": "5 4" }, svg);
    el("path", { d: step(cb), fill: "none", stroke: "var(--amber)", "stroke-width": 2.5 }, svg);
    const legend = el("g", { "font-family": "var(--f-mono)", "font-size": 11 }, svg);
    el("line", { x1: m.l + 10, x2: m.l + 30, y1: m.t + 10, y2: m.t + 10, stroke: "var(--muted)", "stroke-width": 2, "stroke-dasharray": "5 4" }, legend);
    text(legend, { x: m.l + 36, y: m.t + 14, fill: "var(--ink)" }, `A ${tags[a]}: ${ca.length}`);
    el("line", { x1: m.l + 10, x2: m.l + 30, y1: m.t + 28, y2: m.t + 28, stroke: "var(--amber)", "stroke-width": 2.5 }, legend);
    text(legend, { x: m.l + 36, y: m.t + 32, fill: "var(--ink)" }, `B ${tags[b]}: ${cb.length}`);

    const cursor = el("line", { y1: m.t, y2: H - m.b, stroke: "var(--ink)", "stroke-opacity": 0.35, visibility: "hidden" }, svg);
    const hit = el("rect", { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: "transparent" }, svg);
    const count = (c, t) => { let k = 0; while (k < c.length && c[k] <= t) k++; return k; };
    hit.addEventListener("mousemove", (e) => {
      const r = svg.getBoundingClientRect(), px = ((e.clientX - r.left) / r.width) * W;
      const t = Math.pow(10, lo + ((px - m.l) / (W - m.l - m.r)) * (hi - lo));
      cursor.setAttribute("x1", px); cursor.setAttribute("x2", px); cursor.setAttribute("visibility", "visible");
      showTip(e, `within ${fmtS(t)} s: A ${count(ca, t)}, B ${count(cb, t)}`);
    });
    hit.addEventListener("mouseleave", () => { tip.hidden = true; cursor.setAttribute("visibility", "hidden"); });
  }

  function renderScatter(a, b) {
    const s = set(), svg = document.getElementById("scatter"), tags = s.releases.map((r) => short(r.tag));
    svg.innerHTML = "";
    const W = 440, H = 300, m = { l: 46, r: 14, t: 14, b: 38 }, minT = 0.05, lo = Math.log10(minT), hi = Math.log10(s.limit);
    const sx = (v) => m.l + ((W - m.l - m.r) * (Math.log10(v) - lo)) / (hi - lo);
    const sy = (v) => H - m.b - ((H - m.t - m.b) * (Math.log10(v) - lo)) / (hi - lo);
    const g = el("g", { class: "grid" }, svg), ax = el("g", { class: "axis" }, svg);
    for (const t of [0.1, 1, 10, 100, s.limit].filter((t) => t <= s.limit)) {
      el("line", { x1: sx(t), x2: sx(t), y1: m.t, y2: H - m.b }, g);
      el("line", { x1: m.l, x2: W - m.r, y1: sy(t), y2: sy(t) }, g);
      text(ax, { x: sx(t), y: H - m.b + 16, "text-anchor": "middle" }, t);
      text(ax, { x: m.l - 6, y: sy(t) + 4, "text-anchor": "end" }, t);
    }
    text(ax, { x: (m.l + W - m.r) / 2, y: H - 4, "text-anchor": "middle" }, `A ${tags[a]} (s)`);
    const cy = (m.t + H - m.b) / 2;
    text(ax, { x: 12, y: cy, "text-anchor": "middle", transform: `rotate(-90 12 ${cy})` }, `B ${tags[b]} (s)`);
    el("line", { x1: sx(minT), y1: sy(minT), x2: sx(s.limit), y2: sy(s.limit), stroke: "var(--muted)", "stroke-dasharray": "4 4" }, svg);
    s.instances.forEach((name, i) => {
      const ta0 = s.times[a][i], tb0 = s.times[b][i], ta = Math.max(minT, ta0), tb = Math.max(minT, tb0);
      const fill = slower(ta0, tb0) ? "var(--warn)" : faster(ta0, tb0) ? "var(--good)" : "var(--muted)";
      const c = el("circle", { cx: sx(ta), cy: sy(tb), r: 3.2, fill, "fill-opacity": 0.7 }, svg);
      const st = (k, t) => (s.solved[k][i] ? fmtS(t) + " s" : "unsolved");
      tipOn(c, () => `${name}: ${st(a, ta0)} → ${st(b, tb0)}`);
    });
  }

  function renderCompare() {
    const a = +selA.value, b = +selB.value;
    // Column headers name the two chosen releases instead of "A" and "B".
    const tag = (k) => short(set().releases[k].tag);
    document.querySelectorAll("th[data-h]").forEach((th) => {
      th.textContent = th.dataset.h.replace("{A}", tag(a)).replace("{B}", tag(b));
    });
    renderSummary(a, b);
    renderEcdf(a, b);
    renderScatter(a, b);
    renderFamilies(a, b);
  }

  const setSeg = document.getElementById("setSeg");
  setSeg?.addEventListener("click", (e) => {
    const btn = e.target.closest("button");
    if (!btn) return;
    for (const x of setSeg.querySelectorAll("button")) x.setAttribute("aria-pressed", String(x === btn));
    setIdx = +btn.dataset.v;
    for (const p of document.querySelectorAll("[data-set]")) p.hidden = +p.dataset.set !== setIdx;
    fillSelects();
    renderHistory();
    renderCompare();
  });
  selA.addEventListener("change", renderCompare);
  selB.addEventListener("change", renderCompare);
  fillSelects();
  renderHistory();
  renderCompare();
}
