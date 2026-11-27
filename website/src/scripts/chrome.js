// Site chrome: theme toggle (Lager / Stout) and the "On the menu" dropdown.
export function initChrome() {
  const root = document.documentElement;
  const themeBtns = document.querySelectorAll(".theme button");
  const dark = matchMedia("(prefers-color-scheme: dark)");
  const current = () => root.getAttribute("data-theme") || (dark.matches ? "dark" : "light");
  const sync = () => themeBtns.forEach((b) => b.setAttribute("aria-pressed", String(b.dataset.t === current())));
  themeBtns.forEach((b) =>
    b.addEventListener("click", () => {
      root.setAttribute("data-theme", b.dataset.t);
      try { localStorage.setItem("beers-theme", b.dataset.t); } catch (e) {}
      sync();
    }),
  );
  dark.addEventListener("change", sync);
  sync();

  const panel = document.getElementById("menupanel");
  const btn = document.getElementById("menubtn");
  let closeT = null, openedAt = 0;
  const open = () => {
    clearTimeout(closeT);
    if (panel.hidden) openedAt = Date.now();
    panel.hidden = false;
    btn.setAttribute("aria-expanded", "true");
  };
  const close = () => {
    clearTimeout(closeT);
    panel.hidden = true;
    btn.setAttribute("aria-expanded", "false");
  };
  // A hover opens it on mouse devices; a click right after that hover keeps it open.
  btn.addEventListener("click", () => (panel.hidden || Date.now() - openedAt < 600 ? open() : close()));
  if (matchMedia("(hover: hover) and (pointer: fine)").matches) {
    for (const n of [btn, panel]) {
      n.addEventListener("mouseenter", open);
      n.addEventListener("mouseleave", () => { closeT = setTimeout(close, 220); });
    }
  }
  document.addEventListener("keydown", (e) => {
    if (e.key === "Escape" && !panel.hidden) { close(); btn.focus(); }
  });
  // Tabbing out of the open panel closes it, as an outside click does. Only the panel:
  // it sits after the theme buttons in tab order, so focus leaving the button is normal.
  panel.addEventListener("focusout", (e) => {
    if (!panel.hidden && !panel.contains(e.relatedTarget) && !btn.contains(e.relatedTarget)) close();
  });
  document.addEventListener("click", (e) => {
    if (!panel.hidden && !panel.contains(e.target) && !btn.contains(e.target)) close();
  });

  for (const b of document.querySelectorAll(".copy")) {
    b.addEventListener("click", () => {
      const done = (t) => { b.textContent = t; setTimeout(() => (b.textContent = "Copy"), 1400); };
      navigator.clipboard?.writeText(b.dataset.copy).then(() => done("Copied"), () => done("Copy failed"));
    });
  }
}
