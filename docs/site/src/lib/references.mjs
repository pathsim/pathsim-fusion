// Keep balanced parentheses in links such as 10.1016/0022-3115(78)90167-8.
// The surrounding prose can itself enclose a URL in parentheses.
export function referenceParts(value) {
  const parts = [];
  let start = 0;
  for (const match of value.matchAll(/https?:\/\/(?:[^\s()]|\([^\s()]*\))+/gi)) {
    const href = match[0].replace(/[.,;]+$/, '');
    if (match.index > start) parts.push({ text: value.slice(start, match.index) });
    const text = href.replace(/^https?:\/\/(doi\.org\/)?/i, (_, doi) => doi ? 'doi:' : '');
    parts.push({ href, text });
    start = match.index + href.length;
  }
  if (start < value.length) parts.push({ text: value.slice(start) });
  return parts;
}

export function referenceKey({ text, label }) {
  const links = referenceParts(text).filter((part) => part.href);
  const doi = links.find((part) => part.text.startsWith('doi:'));
  if (doi) return doi.text.toLowerCase();
  return links.length ? `url:${links[0].href}` : `label:${label}`;
}
