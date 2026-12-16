import { defineConfig } from 'astro/config';
import svelte from '@astrojs/svelte';
import tailwindcss from '@tailwindcss/vite';
import relativeLinks from './src/lib/relative-links.mjs';

// The built site links every page and asset relatively (src/lib/relative-links.mjs),
// so it does not depend on the domain or the path it is served from. `site` is
// only the public address printed in the PDFs; override it with SITE_URL.
const site = process.env.SITE_URL ?? 'https://fusion.pathsim.org';

export default defineConfig({
  site,
  trailingSlash: 'always',
  integrations: [svelte(), relativeLinks()],
  vite: { plugins: [tailwindcss()] },
});
