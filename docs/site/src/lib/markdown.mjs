// Renders a content page (Markdown) to HTML. One pipeline for every page, so
// the conventions below hold everywhere:
//
//   Equations    $$ ... $$ blocks are numbered in order. \label{name} inside a
//                block names it; [](#eq:name) in the text becomes "Eq. (3)".
//                \nonumber leaves a block without a number.
//   Symbols      :::where ... ::: holds a list "- $K_T$: meaning [unit]" and is
//                set as the "where" list under an equation.
//   Provenance   Every display equation says where it comes from. The line
//                ::source[Schwenzer 2024, eq. 4.7]{status=verified} directly
//                under an equation sets it. status is one of
//                  verified    read in the published paper itself
//                  unverified  attributed to a paper that was not read (an
//                              abstract, a secondary source, no copy held)
//                  own         our own construction, in no published paper
//                An equation without the line counts as unverified and is
//                flagged on the page. docs/site/VERIFICATION.md has the rules.
//   Note boxes   :::note[Title], :::caution[Title], :::discrepancy[Title],
//                :::unverified[Title].
//   Blocks       ::block{name=Plasma} prints the ports and parameters of a
//                block, read from src/data/blocks.json.
//   Citations    The page ends with "## References", one list item per source
//                starting with its [Label]. Every label in the text becomes a
//                link to that entry. A bracketed citation with no entry stops
//                the build.
//   Code         Fenced blocks are highlighted; title="..." adds a caption.

import { unified } from 'unified';
import { iconHtml } from './icon.mjs';
import { referenceParts } from './references.mjs';
import remarkParse from 'remark-parse';
import remarkGfm from 'remark-gfm';
import remarkMath from 'remark-math';
import remarkDirective from 'remark-directive';
import remarkRehype from 'remark-rehype';
import rehypeSlug from 'rehype-slug';
import rehypeStringify from 'rehype-stringify';
import { visit, SKIP } from 'unist-util-visit';
import { toString } from 'hast-util-to-string';
import katex from 'katex';
import { createHighlighter, createCssVariablesTheme } from 'shiki';
import blocks from '../data/blocks.json' with { type: 'json' };

const REPO = 'https://github.com/pathsim/pathsim-fusion';
const CALLOUTS = {
  note: 'Note',
  caution: 'Caution',
  discrepancy: 'Discrepancy',
  unverified: 'Not yet verified',
};
const PROVENANCE = {
  verified: 'Verified in the published source',
  unverified: 'Unverified equation',
  own: 'Original formulation',
};

let highlighter;
const getHighlighter = () =>
  (highlighter ??= createHighlighter({
    themes: [createCssVariablesTheme()],
    langs: ['python', 'bash', 'markdown', 'yaml', 'json'],
  }));

const escapeHtml = (s) =>
  s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
const el = (tagName, properties, children = []) => ({ type: 'element', tagName, properties, children });
const text = (value) => ({ type: 'text', value });
const raw = (value) => ({ type: 'raw', value });
const slugify = (s) =>
  s
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, '-')
    .replace(/^-|-$/g, '');

// Inline TeX inside generated HTML (block tables, symbol lists).
const inlineMath = (s) =>
  escapeHtml(s)
    .replace(/`([^`]+)`/g, '<code>$1</code>')
    .replace(/:math:`([^`]+)`/g, (_, tex) => katex.renderToString(tex, { throwOnError: false }));

// ---- directives: note boxes, symbol lists, block panels -------------------

function remarkContainers() {
  return (tree) => {
    visit(tree, (node) => {
      if (node.type === 'containerDirective' && node.name in CALLOUTS) {
        const labelled = node.children[0]?.data?.directiveLabel;
        const title = labelled ? node.children.shift().children : [{ type: 'text', value: CALLOUTS[node.name] }];
        node.children.unshift({
          type: 'paragraph',
          data: { hName: 'p', hProperties: { className: ['callout-title'] } },
          children: title,
        });
        node.data = { hName: 'aside', hProperties: { className: ['callout', `callout-${node.name}`] } };
      } else if (node.type === 'containerDirective' && node.name === 'where') {
        node.data = { hName: 'div', hProperties: { className: ['where'] } };
      } else if (node.type === 'leafDirective' && node.name === 'source') {
        const status = node.attributes?.status ?? 'unverified';
        if (!(status in PROVENANCE)) throw new Error(`::source has unknown status "${status}"`);
        // the label is the citation; brackets make it link like any other
        node.children = [{ type: 'text', value: `[${node.children.map((c) => c.value ?? '').join('')}]` }];
        node.data = { hName: 'p', hProperties: { className: ['provenance', `provenance-${status}`], dataStatus: status } };
      } else if (node.type === 'leafDirective' && node.name === 'block') {
        node.type = 'html';
        node.value = blockPanel(node.attributes?.name);
      } else if (node.type === 'textDirective') {
        // a colon in running text (for example "12:30") is not a directive
        node.type = 'text';
        node.value = `:${node.name}${node.children?.map((c) => c.value ?? '').join('') ?? ''}`;
      }
    });
  };
}

function blockPanel(name) {
  const block = blocks[name];
  if (!block) throw new Error(`::block{name=${name}} names no block of src/data/blocks.json`);
  const rows = (items, withDefault) =>
    items
      .map(
        (item) =>
          `<tr><td><code>${escapeHtml(item.name)}</code></td>${
            withDefault ? `<td class="num">${item.default === null ? 'required' : escapeHtml(item.default)}</td>` : ''
          }<td>${inlineMath(item.description)}</td></tr>`,
      )
      .join('');
  const ports = [
    ...block.inputs.map((p) => ({ ...p, name: `in: ${p.name}` })),
    ...block.outputs.map((p) => ({ ...p, name: `out: ${p.name}` })),
  ];
  return `<section class="block-panel icon-host tile elevated">
<div class="panel-header">
<span class="block-name">${block.name}</span> <span>${block.level ?? ''} block</span>
<a class="icon-btn" data-source data-tip="View source" aria-label="View ${block.name} source" href="${REPO}/blob/master/${block.source}">Source</a>
</div>
<div class="panel-body tile-body">
${iconHtml(block.name, 112)}
<div class="block-panel-body">
<p>${inlineMath(block.summary)}</p>
<details><summary>Ports and parameters</summary>
<div class="table-wrap"><table><thead><tr><th>Port</th><th>Carries</th></tr></thead><tbody>${rows(ports, false)}</tbody></table></div>
<div class="table-wrap"><table><thead><tr><th>Parameter</th><th>Default</th><th>Meaning</th></tr></thead><tbody>${rows(block.parameters, true)}</tbody></table></div>
</details>
</div>
</div>
</section>`;
}

// ---- one citation for a run of equations ---------------------------------------

// When several equations in a row come from the same source, the sentence that
// introduces each one cites it: "[Meschini 2023, Eq. 5]". Only the first keeps
// the citation; the following ones keep the locator alone, "(Eq. 5)". A heading
// or a different source starts a new run.
const LEAD_CITATION = /\[([^\];,]+? \d{4}[a-z]?), ([^\];]+)\](:?\s*)$/;

function remarkRepeatedSources() {
  return (tree) => {
    let last = null;
    tree.children.forEach((node, i) => {
      if (node.type === 'heading') last = null;
      if (node.type !== 'paragraph') return;
      let next = i + 1;
      while (tree.children[next]?.type === 'leafDirective') next += 1;
      if (tree.children[next]?.type !== 'math') return;
      const tail = node.children.at(-1);
      const match = tail?.type === 'text' && tail.value.match(LEAD_CITATION);
      if (!match) return;
      if (match[1] === last) tail.value = tail.value.replace(LEAD_CITATION, `(${match[2]})${match[3]}`);
      last = match[1];
    });
  };
}

// ---- equations ---------------------------------------------------------------

function rehypeEquations() {
  return (tree, file) => {
    const numbers = {};
    const provenance = { verified: 0, unverified: 0, own: 0 };
    file.data.provenance = provenance;
    let count = 0;
    let lastMarked = null;
    visit(tree, 'element', (node, index, parent) => {
      const code = node.tagName === 'pre' ? node.children[0] : node;
      const classes = code?.properties?.className ?? [];
      if (!classes.includes('language-math')) return;
      let tex = toString(code);
      if (node.tagName === 'pre') {
        const label = tex.match(/\\label\{([^}]+)\}/)?.[1];
        const numbered = !/\\nonumber/.test(tex);
        tex = tex.replace(/\\label\{[^}]+\}/, '').replace(/\\nonumber/, '');
        const html = katex.renderToString(tex, { displayMode: true, throwOnError: true });
        const children = [el('div', { className: ['equation-body'] }, [raw(html)])];
        const properties = { className: ['equation'] };
        if (numbered) {
          count += 1;
          properties.id = `eq-${label ?? count}`;
          if (label) numbers[label] = count;
          children.push(el('a', { className: ['equation-number'], href: `#${properties.id}` }, [text(`(${count})`)]));
        }
        // the ::source line under the equation, or a flag when there is none
        let next = index + 1;
        while (parent.children[next]?.type === 'text' && !parent.children[next].value.trim()) next += 1;
        const source = parent.children[next];
        const given = source?.properties?.className?.includes('provenance');
        // without a line, the sentence that introduces the equation decides:
        // the pages say "own construction" where an equation is ours
        let before = index - 1;
        while (parent.children[before]?.type === 'text') before -= 1;
        const prior = parent.children[before];
        const lead = prior?.tagName === 'p' && !prior.properties?.className?.includes('provenance') ? toString(prior) : '';
        const ours = /\b(own construction|my own|own derivation)\b/i.test(lead);
        const status = given ? source.properties.dataStatus : ours ? 'own' : 'unverified';
        provenance[status] += 1;
        properties.className.push(`equation-${status}`);
        const flag = el('span', { className: ['provenance-flag'] }, [text(PROVENANCE[status] + (given ? '.' : ''))]);
        // a verified equation carries no note: only what is not verified is marked
        if (given && status === 'verified') parent.children.splice(next, 1);
        else if (given) {
          // in a run of marked equations with one source, the source is named once
          const key = `${status}:${toString(source).replace(/^\[|\]$/g, '').split(',')[0]}`;
          // "[own construction, built on X]" reads "Built on X." after the flag
          const built = status === 'own' && toString(source).match(/^\[own construction(?:, )?(.*)\]$/i);
          if (key === lastMarked || (built && !built[1])) source.children = [flag];
          else if (built) source.children = [flag, text(` ${built[1][0].toUpperCase()}${built[1].slice(1)}.`)];
          else source.children.unshift(flag, text(' Source: '));
          lastMarked = key;
        }
        if (status === 'verified' || !given) lastMarked = null;
        parent.children[index] = el('div', properties, children);
        if (!given)
          parent.children.splice(index + 1, 0, el('p', { className: ['provenance', `provenance-${status}`] }, [flag]));
      } else {
        parent.children[index] = raw(katex.renderToString(tex, { throwOnError: true }));
      }
      return SKIP;
    });
    // [](#eq:name) becomes "Eq. (n)"
    visit(tree, 'element', (node) => {
      const href = node.tagName === 'a' && node.properties?.href;
      if (typeof href !== 'string' || !href.startsWith('#eq:')) return;
      const label = href.slice(4);
      if (!(label in numbers)) file.fail(`equation reference "${label}" has no \\label`);
      node.properties.href = `#eq-${label}`;
      node.properties.className = ['equation-ref'];
      node.children = [text(`Eq. (${numbers[label]})`)];
    });
  };
}

// ---- citations -----------------------------------------------------------------

const CITATION_LIKE = /\[([A-Z][^\[\]]*\b(?:19|20)\d\d[a-z]?\b[^\[\]]*)\]/g;
const NO_LINK = new Set(['code', 'pre', 'a', 'h1', 'h2', 'h3', 'h4']);
const escapeRegex = (s) => s.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');

function rehypeCitations() {
  return (tree, file) => {
    // the entries of the References section
    const entries = new Map();
    const heading = tree.children.findIndex((n) => n.tagName === 'h2' && toString(n).trim() === 'References');
    if (heading !== -1) {
      const list = tree.children.slice(heading + 1).find((n) => n.tagName === 'ul');
      if (list) {
        list.tagName = 'dl';
        list.properties.className = ['param-list'];
        const rows = [];
        for (const item of list.children.filter((n) => n.tagName === 'li')) {
          const first = item.children.find((n) => n.type === 'text' || n.type === 'element');
          const lead = first?.type === 'text' ? first : first?.children?.[0];
          const match = lead?.type === 'text' && lead.value.match(/^\s*\[([^\]]+)\]\s*/);
          if (!match) file.fail('A reference must start with a label in square brackets', item);
          const label = match[1];
          lead.value = lead.value.slice(match[0].length);
          const id = `ref-${slugify(label)}`;
          const summary = toString(item).replace(/\s+/g, ' ').trim();
          item.tagName = 'dd';
          rows.push(el('dt', { id }, [el('span', { className: ['param-name'] }, [text(label)])]), item);
          entries.set(label, { id, item, summary });
        }
        list.children = rows;
      }
    }
    file.data.references = [...entries].map(([label, { id, summary }]) => ({ label, id, text: summary }));

    const labels = [...entries.keys()].sort((a, b) => b.length - a.length);
    const pattern = labels.length
      ? new RegExp(`(?<![\\w-])(${labels.map(escapeRegex).join('|')})(?![\\w-])`, 'g')
      : null;

    const walk = (node, inside, ownEntry) => {
      if (!node.children) return;
      const next = [];
      for (const child of node.children) {
        if (child.type === 'element') {
          const entry = [...entries.values()].find((e) => e.item === child) ?? ownEntry;
          if (!NO_LINK.has(child.tagName) && !child.properties?.className?.includes?.('param-name')) {
            walk(child, inside, entry);
          }
          next.push(child);
          continue;
        }
        if (child.type !== 'text') {
          next.push(child);
          continue;
        }
        for (const bracket of child.value.matchAll(CITATION_LIKE)) {
          if (!pattern || !bracket[1].match(pattern)) {
            file.fail(`citation ${bracket[0]} names no entry of the References section`);
          }
        }
        if (!pattern) {
          next.push(child);
          continue;
        }
        let position = 0;
        for (const match of child.value.matchAll(pattern)) {
          const entry = entries.get(match[1]);
          if (entry.item === ownEntry?.item) continue;
          next.push(text(child.value.slice(position, match.index)));
          next.push(
            el('a', { className: ['cite'], href: `#${entry.id}`, title: entry.summary }, [text(match[1])]),
          );
          position = match.index + match[0].length;
        }
        next.push(text(child.value.slice(position)));
      }
      node.children = next;
    };
    walk(tree, false, null);

    // bare URLs in the entries become links
    for (const { item } of entries.values()) {
      visit(item, 'text', (node, index, parent) => {
        if (parent.tagName === 'a') return;
        const parts = referenceParts(node.value);
        if (!parts.some((part) => part.href)) return;
        const replaced = parts.map((part) => part.href
          ? el('a', { href: part.href, className: ['ref-link'] }, [text(part.text)])
          : text(part.text));
        parent.children.splice(index, 1, ...replaced);
        return [SKIP, index + replaced.length];
      });
    }
  };
}

// ---- code, tables, headings -------------------------------------------------

function rehypeCode(shiki) {
  return () => (tree) => {
    visit(tree, 'element', (node, index, parent) => {
      if (node.tagName !== 'pre') return;
      const code = node.children[0];
      const lang = code?.properties?.className?.find((c) => c.startsWith('language-'))?.slice(9) ?? 'text';
      const title = code?.data?.meta?.match(/title="([^"]+)"/)?.[1];
      const source = toString(code).replace(/\n$/, '');
      const { tokens } = shiki.codeToTokens(source, {
        lang: shiki.getLoadedLanguages().includes(lang) ? lang : 'text',
        theme: 'css-variables',
      });
      // Only tokens with a distinct colour need a wrapper. Keep literal
      // newlines between rows so textContent is the original source.
      const lines = tokens.flatMap((line, i) => {
        const children = line.map(({ content, color }) => {
          const kind = color?.match(/^var\(--shiki-token-([\w-]+)\)$/)?.[1];
          const value = text(content);
          return !kind || kind === 'punctuation' || kind === 'parameter'
            ? value
            : el('span', { className: [`tok-${kind}`] }, [value]);
        });
        const row = el('span', { className: ['line'] }, children);
        return i ? [text('\n'), row] : [row];
      });
      parent.children[index] = el('figure', { className: ['code', 'code-panel'], dataLang: lang }, [
        el('figcaption', { className: ['panel-header'] }, [
          el('span', {}, [text(title ?? (lang === 'python' ? 'Python' : lang))]),
          el('span', { dataCopy: '' }, []),
        ]),
        el('pre', { className: ['shiki'], tabIndex: 0 }, [el('code', {}, lines)]),
      ]);
      return SKIP;
    });
  };
}

function rehypeTables() {
  return (tree) => {
    visit(tree, 'element', (node, index, parent) => {
      if (node.tagName !== 'table' || parent.properties?.className?.includes('table-wrap')) return;
      parent.children[index] = el('div', { className: ['table-wrap'] }, [node]);
      return SKIP;
    });
  };
}

// Links written from the site root, such as (/studies/), get the base path.
function rehypeBaseLinks() {
  const base = (import.meta.env?.BASE_URL ?? '/').replace(/\/$/, '');
  return (tree) => {
    visit(tree, 'element', (node) => {
      const attribute = node.tagName === 'a' ? 'href' : node.tagName === 'img' ? 'src' : null;
      const value = attribute && node.properties?.[attribute];
      if (typeof value === 'string' && value.startsWith('/') && !value.startsWith('//')) {
        node.properties[attribute] = base + value;
      }
    });
  };
}

function rehypeHeadings(technologies) {
  const results = new Map(technologies.map((t) => [t.anchor, t.reported]));
  return (tree, file) => {
    const headings = [];
    visit(tree, 'element', (node, index, parent) => {
      if (!['h2', 'h3'].includes(node.tagName)) return;
      headings.push({ depth: Number(node.tagName[1]), id: node.properties.id, text: toString(node) });
      node.children = [el('a', { href: `#${node.properties.id}`, className: ['heading-link'] }, node.children)];
      const result = results.get(node.properties.id);
      if (result) parent.children.splice(index + 1, 0, el('p', { className: ['model-result'] }, [text(result)]));
      results.delete(node.properties.id);
    });
    if (results.size) throw new Error(`Missing model headings in ${file.path}: ${[...results.keys()].join(', ')}`);
    file.data.headings = headings;
  };
}

// ---- entry point ---------------------------------------------------------------

export async function renderMarkdown(source, name = 'page', technologies = []) {
  const shiki = await getHighlighter();
  const file = await unified()
    .use(remarkParse)
    .use(remarkGfm)
    .use(remarkMath)
    .use(remarkDirective)
    .use(remarkRepeatedSources)
    .use(remarkContainers)
    .use(remarkRehype, { allowDangerousHtml: true })
    .use(rehypeSlug)
    .use(rehypeEquations)
    .use(rehypeCode(shiki))
    .use(rehypeCitations)
    .use(rehypeTables)
    .use(rehypeBaseLinks)
    .use(rehypeHeadings, technologies)
    .use(rehypeStringify, { allowDangerousHtml: true })
    .process({ value: source, path: name });
  return {
    html: String(file),
    headings: file.data.headings,
    references: file.data.references,
    provenance: file.data.provenance,
  };
}
