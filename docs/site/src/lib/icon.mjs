// The icon of a block, read from the package (src/pathsim_fusion/icons) so the
// site and PathView always show the same drawing. Each shape gets pathLength="1"
// and an index, which the draw-on animation in global.css uses.
import { readFileSync, existsSync } from 'node:fs';
import { resolve } from 'node:path';

const ICONS = resolve(process.cwd(), '../../src/pathsim_fusion/icons');

export function iconSvg(name) {
  const file = resolve(ICONS, `${name}.svg`);
  if (!name || !existsSync(file)) return '';
  let i = 0;
  return readFileSync(file, 'utf8')
    .replace('<svg ', '<svg aria-hidden="true" focusable="false" ')
    .replace(
      /<(path|rect|circle|ellipse|line|polyline|polygon)\b/g,
      (_, tag) => `<${tag} pathLength="1" style="--i:${i++}"`,
    );
}

export function iconHtml(name, size = 72) {
  const svg = iconSvg(name);
  return svg ? `<span class="block-icon" style="width:${size}px">${svg}</span>` : '';
}
