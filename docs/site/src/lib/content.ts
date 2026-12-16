// Content pages are Markdown files in src/content/<collection>/. They are read
// raw and rendered by src/lib/markdown.mjs, so every page follows the same
// conventions for equations, citations and note boxes.
import matter from 'gray-matter';
import { renderMarkdown } from './markdown.mjs';
import blocks from '../data/blocks.json';

export interface Block {
  name: string;
  level: string | null;
  component: string | null;
  summary: string;
  source: string;
  parameters: { name: string; default: string | null; description: string }[];
  inputs: { name: string; description: string }[];
  outputs: { name: string; description: string }[];
}

export interface Page {
  collection: string;
  slug: string;
  data: Record<string, any>;
  body: string;
}

const sources = import.meta.glob('../content/**/*.md', { query: '?raw', import: 'default', eager: true });

export const pages: Page[] = Object.entries(sources).map(([path, source]) => {
  const [, collection, slug] = path.match(/content\/([^/]+)\/(.+)\.md$/)!;
  const { data, content } = matter(source as string);
  return { collection, slug, data, body: content };
});

export const collection = (name: string) =>
  pages.filter((p) => p.collection === name).sort((a, b) => (a.data.order ?? 0) - (b.data.order ?? 0));

export const fuelCycleGroups = [
  {
    title: 'Inner fuel cycle',
    from: 0,
    to: 95,
    intro: 'The inner loop handles the fuel that was injected and not burnt, which is most of it. It is pumped out of the chamber, cleaned, brought back to the right mix of deuterium and tritium, stored and injected again. Its residence times are minutes to hours, so it sets how much tritium the plant holds at any moment.',
  },
  {
    title: 'Outer fuel cycle',
    from: 95,
    to: 1000,
    intro: 'The outer loop makes new tritium and keeps it inside the plant. The blanket breeds it, the extraction system recovers it, and the detritiation systems catch what permeates into coolants, rooms and vents before it reaches the stack. Its residence times are hours to days, so it sets how fast the plant becomes self-sufficient.',
  },
];

export const page = (name: string, slug: string) => pages.find((p) => p.collection === name && p.slug === slug)!;

export const allBlocks = blocks as Record<string, Block>;

export const blocksOf = (slug: string, level?: string) =>
  Object.values(allBlocks).filter((b) => b.component === slug && (!level || b.level === level));

// A fuel cycle page without its own L0 section gets one written from the
// package: the residence time balance and the block that implements it.
const MESCHINI_2023 =
  '- [Meschini 2023] S. Meschini, S. E. Ferry, R. Delaporte-Mathurin, D. G. Whyte, "Modeling and analysis of the tritium fuel cycle for ARC- and STEP-class D-T fusion power plants", Nuclear Fusion 63, 126005 (2023). https://doi.org/10.1088/1741-4326/acf3fc (full text read)';

function withL0(p: Page) {
  if (p.collection !== 'fuel-cycle' || /^## L0/m.test(p.body)) return p.body;
  const block = blocksOf(p.slug, 'L0')[0];
  if (!block) return p.body;
  const residence = block.parameters.some((x) => x.name === 'tau');
  const args = block.parameters
    .filter((x) => ['tau', 'initial_value'].includes(x.name) && x.default !== null)
    .map((x) => `${x.name}=${x.default}`)
    .join(', ');
  const balance = residence
    ? `The inventory $I$ of the component leaves at the rate $I / \\tau$, with $\\tau$ the residence time:

$$
\\frac{dI}{dt} = \\sum_i u_i + S - (1 + \\varepsilon) \\frac{I}{\\tau} - \\lambda I
$$

::source[Meschini 2023, eq. A.1]{status=verified}

:::where
- $u_i$: the inflows [unit/s]
- $S$: a constant source inside the component [unit/s]
- $\\varepsilon$: the non-radioactive loss, as a fraction of the outflow [-]
- $\\lambda$: the decay constant [1/s]
:::
`
    : '';
  const l0 = `## L0 model

At L0 this component is the block \`${block.name}\`. ${block.summary}

${balance}
::block{name=${block.name}}

\`\`\`python
from pathsim_fusion import ${block.name}

block = ${block.name}(${args})
\`\`\`

`;
  // a function, because '$$' in a replacement string means a single '$'
  const body = p.body.replace(/^## L1 model options/m, () => l0 + '## L1 model options');
  // the balance cites its source, so the page needs the entry
  return !residence || body.includes('- [Meschini 2023]') ? body : `${body.trimEnd()}\n${MESCHINI_2023}\n`;
}

const cache = new Map<string, Awaited<ReturnType<typeof renderMarkdown>>>();
export async function render(p: Page) {
  const key = `${p.collection}/${p.slug}`;
  if (!cache.has(key)) cache.set(key, await renderMarkdown(withL0(p), `src/content/${key}.md`));
  return cache.get(key)!;
}

// The model options of a component page, read from its "Model" heads
// and the "Idea." line under each.
export async function technologies(p: Page) {
  const { headings } = await render(p);
  // the first sentence under each head, without its "Idea." lead or citations
  const ideas = new Map<string, string>();
  for (const match of p.body.matchAll(/^### (.+)\n+([^\n#][^\n]*)/gm)) {
    const first = match[2]
      .replace(/^\*\*[^*]+\*\*\s*/, '')
      .replace(/\s*\[[^\]]*\]/g, '')
      .split(/(?<=\.)\s/)[0];
    ideas.set(match[1].trim(), first);
  }
  return headings
    .filter((h: any) => h.depth === 3 && /^(Model [A-Z]|L1-[A-Z])\b/.test(h.text))
    .map((h: any) => ({
      id: h.id,
      key: h.text.match(/^(?:Model |L1-)([A-Z])/)![1],
      name: h.text.replace(/^(Model [A-Z]|L1-[A-Z])\s*[-:]\s*/, ''),
      idea: ideas.get(h.text) ?? '',
    }));
}
