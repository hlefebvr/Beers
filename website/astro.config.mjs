import { defineConfig } from "astro/config";
import externalLinks from "./integrations/external-links.mjs";

// Static site; Cloudflare Pages serves `dist/`. Set `site` once the domain is known
// so canonical URLs and llms.txt links become absolute.
export default defineConfig({
  output: "static",
  trailingSlash: "ignore",
  build: { format: "directory" },
  integrations: [externalLinks()],
});
