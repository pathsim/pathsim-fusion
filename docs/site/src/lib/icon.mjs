// The icon of a block, read from the package (src/pathsim_fusion/icons) so the
// site and PathView always show the same drawing. Each shape gets pathLength="1"
// and an index --i in document order (shapes inside a <g> are counted too).
// Icons listed in src/data/icon-motion.json get a looping hover motion that
// acts out what the component does (styles/icon-motion.css): the selected
// shapes get a class m-<motion> and the motion's parameters as custom
// properties. Icons without an entry fall back to the draw-on in global.css.
import { readFileSync, existsSync, statSync } from 'node:fs';
import { resolve } from 'node:path';

const ICONS = resolve(process.cwd(), '../../src/pathsim_fusion/icons');
const MOTION_FILE = resolve(process.cwd(), 'src/data/icon-motion.json');

// motions that swing back and forth: `dur` is the whole loop, so each leg
// takes half of it, and `reverse` starts on the return leg
const ALTERNATE = new Set(['rock', 'turn', 'bob', 'pulse', 'breathe']);

// entry key -> custom property and unit
const PARAMS = {
  cx: ['--m-cx', 'px'],
  cy: ['--m-cy', 'px'],
  a0: ['--m-a0', 'deg'],
  a1: ['--m-a1', 'deg'],
  dx: ['--m-dx', 'px'],
  dy: ['--m-dy', 'px'],
  x0: ['--m-x0', 'px'],
  y0: ['--m-y0', 'px'],
  x1: ['--m-x1', 'px'],
  y1: ['--m-y1', 'px'],
  s0: ['--m-s0', ''],
  s1: ['--m-s1', ''],
  sx: ['--m-sx', ''],
  sy: ['--m-sy', ''],
  ox: ['--m-ox', 'px'],
  oy: ['--m-oy', 'px'],
  lo: ['--m-lo', ''],
  period: ['--m-period', ''],
};

// Read again when the file changes, so the dev server follows edits.
let motionCache;
let motionStamp = -1;
function motions() {
  const stamp = existsSync(MOTION_FILE) ? statSync(MOTION_FILE).mtimeMs : 0;
  if (stamp !== motionStamp) {
    motionCache = stamp ? JSON.parse(readFileSync(MOTION_FILE, 'utf8')) : {};
    motionStamp = stamp;
  }
  return motionCache;
}

// shape index -> { motion, style } for one icon
function motionMap(name) {
  const map = new Map();
  for (const entry of motions()[name] ?? []) {
    const indices = Array.isArray(entry.i) ? entry.i : [entry.i];
    indices.forEach((index, k) => {
      const props = [];
      for (const [key, [prop, unit]] of Object.entries(PARAMS)) {
        if (entry[key] !== undefined) props.push(`${prop}:${entry[key]}${unit}`);
      }
      if (entry.a !== undefined) props.push(`--m-a0:${-entry.a}deg`, `--m-a1:${entry.a}deg`);
      if (entry.s !== undefined) props.push(`--m-sx:${entry.s}`, `--m-sy:${entry.s}`);
      if (entry.dash !== undefined) props.push(`--m-dash:${entry.dash}`);
      const alt = ALTERNATE.has(entry.m);
      const dur = (entry.dur ?? 2) * (alt ? 0.5 : 1);
      const phase = (entry.phase ?? 0) + k * (entry.stagger ?? 0);
      props.push(`--m-dur:${+dur.toFixed(3)}s`, `--m-phase:${+phase.toFixed(3)}s`);
      if (entry.reverse) props.push(`--m-dir:${alt ? 'alternate-reverse' : 'reverse'}`);
      if (entry.ease) props.push(`--m-ease:${entry.ease}`);
      map.set(index, { motion: entry.m, style: props.join(';') });
    });
  }
  return map;
}

export function iconSvg(name) {
  const file = resolve(ICONS, `${name}.svg`);
  if (!name || !existsSync(file)) return '';
  const moves = motionMap(name);
  let i = 0;
  return readFileSync(file, 'utf8')
    .replace('<svg ', moves.size ? '<svg aria-hidden="true" focusable="false" data-motion="" ' : '<svg aria-hidden="true" focusable="false" ')
    .replace(/<(path|rect|circle|ellipse|line|polyline|polygon)\b([^>]*)>/g, (_, tag, attrs) => {
      const index = i++;
      const move = moves.get(index);
      // pathLength rescales a dash pattern, so shapes drawn dashed and shapes
      // whose dashes march in drawing units keep their own length
      const ownLength = /stroke-dasharray=/.test(attrs) || move?.motion === 'march';
      const length = ownLength ? '' : ' pathLength="1"';
      if (!move) return `<${tag}${length} style="--i:${index}"${attrs}>`;
      const opacity = /opacity="([\d.]+)"/.exec(attrs)?.[1] ?? '1';
      return `<${tag}${length} class="m m-${move.motion}" style="--i:${index};--m-o:${opacity};${move.style}"${attrs}>`;
    });
}

export function iconHtml(name, size = 72) {
  const svg = iconSvg(name);
  return svg ? `<span class="block-icon" style="width:${size}px">${svg}</span>` : '';
}
