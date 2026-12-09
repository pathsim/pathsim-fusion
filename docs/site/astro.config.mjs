import { defineConfig } from 'astro/config';
import tailwindcss from '@tailwindcss/vite';

// Where the site is served from. Defaults to GitHub Pages under the repository
// name; override at build time for another host:
//   SITE_URL=https://fusion.pathsim.org BASE_PATH=/ npm run build
const site = process.env.SITE_URL ?? 'https://pathsim.github.io';
const base = process.env.BASE_PATH ?? '/pathsim-fusion';

export default defineConfig({
  site,
  base,
  trailingSlash: 'always',
  vite: { plugins: [tailwindcss()] },
});
