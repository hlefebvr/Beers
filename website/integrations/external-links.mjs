// Every link that leaves the site opens in a new tab, so a reader keeps their place
// here. Applied to the built HTML, so it covers links in templates and in the
// set:html content of src/data/ alike.
import { readdir, readFile, writeFile } from "node:fs/promises";
import { join } from "node:path";
import { fileURLToPath } from "node:url";

async function* htmlFiles(dir) {
  for (const entry of await readdir(dir, { withFileTypes: true })) {
    const path = join(dir, entry.name);
    if (entry.isDirectory()) yield* htmlFiles(path);
    else if (entry.name.endsWith(".html")) yield path;
  }
}

export function markExternalLinks(html, siteHost) {
  return html.replace(/<a\b[^>]*>/g, (tag) => {
    const href = tag.match(/\shref="(https?:\/\/[^"]+)"/)?.[1];
    if (!href || /\starget=/.test(tag)) return tag;
    if (siteHost && new URL(href).host === siteHost) return tag;
    const rel = /\srel="/.test(tag) ? "" : ' rel="noopener"';
    return tag.replace(/>$/, ` target="_blank"${rel}>`);
  });
}

export default function externalLinks() {
  let siteHost = null;
  return {
    name: "beers-external-links",
    hooks: {
      "astro:config:done": ({ config }) => {
        siteHost = config.site ? new URL(config.site).host : null;
      },
      "astro:build:done": async ({ dir, logger }) => {
        let files = 0;
        for await (const file of htmlFiles(fileURLToPath(dir))) {
          const html = await readFile(file, "utf8");
          const out = markExternalLinks(html, siteHost);
          if (out !== html) { await writeFile(file, out); files++; }
        }
        logger.info(`external links open in a new tab (${files} pages)`);
      },
    },
  };
}
