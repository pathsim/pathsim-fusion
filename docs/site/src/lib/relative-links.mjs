// After the build, rewrite every link written from the site root (/studies/,
// /_astro/x.css) as a link relative to the file it is in (../studies/,
// ../_astro/x.css). The built site then works wherever it is served from: at
// a domain root, under a sub-path, or opened from disk.
import { readdir, readFile, writeFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import path from 'node:path';

// A root path: a single leading slash, not a protocol-relative //host.
const isRoot = (value) => value.startsWith('/') && !value.startsWith('//');

// `target` (from the site root) relative to the directory `from`.
function relative(from, target) {
  const [, pathname, rest] = target.match(/^([^?#]*)(.*)$/);
  let result = path.posix.relative(from, pathname) || '.';
  if (pathname.endsWith('/') && !result.endsWith('/')) result += '/';
  if (!result.startsWith('.')) result = `./${result}`;
  return result + rest;
}

const rewriteUrls = (text, from) =>
  text.replace(/url\((['"]?)(\/[^'")]*)\1\)/g, (match, quote, value) =>
    isRoot(value) ? `url(${quote}${relative(from, value)}${quote})` : match,
  );

function rewriteHtml(html, from) {
  html = html.replace(/(\s(?:href|src|action|poster|data|component-url|renderer-url))=(["'])(\/[^"']*)\2/g, (match, attribute, quote, value) =>
    isRoot(value) ? `${attribute}=${quote}${relative(from, value)}${quote}` : match,
  );
  html = html.replace(/(\ssrcset)=(["'])([^"']*)\2/g, (_, attribute, quote, value) => {
    const candidates = value.split(',').map((candidate) => {
      const [address, ...descriptor] = candidate.trim().split(/\s+/);
      return [isRoot(address) ? relative(from, address) : address, ...descriptor].join(' ');
    });
    return `${attribute}=${quote}${candidates.join(', ')}${quote}`;
  });
  return rewriteUrls(html, from); // inline styles
}

async function* files(directory) {
  for (const entry of await readdir(directory, { withFileTypes: true })) {
    const file = path.join(directory, entry.name);
    if (entry.isDirectory()) yield* files(file);
    else yield file;
  }
}

export default function relativeLinks() {
  return {
    name: 'relative-links',
    hooks: {
      'astro:build:done': async ({ dir }) => {
        const root = fileURLToPath(dir);
        for await (const file of files(root)) {
          const extension = path.extname(file);
          if (extension !== '.html' && extension !== '.css') continue;
          const from = `/${path.relative(root, path.dirname(file)).split(path.sep).join('/')}`;
          const text = await readFile(file, 'utf8');
          const result = extension === '.html' ? rewriteHtml(text, from) : rewriteUrls(text, from);
          if (result !== text) await writeFile(file, result);
        }
      },
    },
  };
}
