// Contact sheet of every block icon with its hover motion, without the site
// build. Run from docs/site:
//
//   node scripts/icon_sheet.mjs <out-dir> [t1 t2 ...]
//
// Writes <out-dir>/icons.html, where hovering a cell runs its motion (tick
// "all" to run every icon at once), and for each time t (seconds) a frozen
// frame <out-dir>/frame-<t>.html, every icon held at that moment of its loop.
// The faint box is the 96 x 64 viewBox.
import { readFileSync, writeFileSync, readdirSync, mkdirSync } from 'node:fs';
import { resolve } from 'node:path';
import { iconSvg } from '../src/lib/icon.mjs';

const [out = 'icon-sheet', ...times] = process.argv.slice(2);
mkdirSync(out, { recursive: true });

const names = readdirSync(resolve(process.cwd(), '../../src/pathsim_fusion/icons'))
  .filter((f) => f.endsWith('.svg'))
  .map((f) => f.slice(0, -4))
  .sort();
const motion = JSON.parse(readFileSync('src/data/icon-motion.json', 'utf8'));
const css = readFileSync('src/styles/icon-motion.css', 'utf8');

const base = `
body { font: 12px/1.3 system-ui, sans-serif; margin: 16px; color: #1c1c26; background: #fff; }
.grid { display: grid; grid-template-columns: repeat(8, 180px); gap: 10px 14px; }
.cell { text-align: center; }
.block-icon { color: #808090; display: block; width: 168px; margin: 0 auto; outline: 1px solid #eef; }
.block-icon svg { display: block; width: 100%; height: auto; overflow: visible; }
.name { margin-top: 2px; }
.none { color: #c33; }
:root { --color-accent: #0070c0; }
`;

function cells() {
  return names
    .map((n) => {
      const cls = motion[n] ? 'name' : 'name none';
      return `<div class="cell"><span class="block-icon">${iconSvg(n)}</span><div class="${cls}">${n}</div></div>`;
    })
    .join('\n');
}

function page(title, style, body) {
  return `<!DOCTYPE html><html><head><meta charset="utf-8"><title>${title}</title><style>${base}\n${style}</style></head><body>${body}</body></html>\n`;
}

// live sheet: real hover, or every icon at once with "all" ticked
const live = css.replaceAll('.block-icon:hover', ':is(.block-icon:hover, .all .block-icon)');
writeFileSync(
  resolve(out, 'icons.html'),
  page(
    'Block icon motion',
    live,
    `<p><label><input type="checkbox" onchange="document.body.classList.toggle('all', this.checked)"> all</label> Hover an icon to run its motion. Red names have no entry (draw-on fallback).</p><div class="grid">${cells()}</div>`,
  ),
);

// frozen frames: hover forced on, every animation paused at time t
for (const t of times) {
  const frozen =
    css.replaceAll('.block-icon:hover', '.block-icon') +
    `\n.block-icon .m { animation-delay: calc((var(--m-phase, 0s) + ${t}s) * -1) !important; animation-play-state: paused !important; }`;
  writeFileSync(resolve(out, `frame-${t}.html`), page(`t = ${t} s`, frozen, `<p>t = ${t} s</p><div class="grid">${cells()}</div>`));
}
console.log(`${names.length} icons, ${Object.keys(motion).filter((k) => !k.startsWith('_')).length} with motion -> ${out}`);
