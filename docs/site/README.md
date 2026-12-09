# Model documentation site

The source of the PathSim-Fusion model documentation: what each component does,
the equations behind each block and their sources, the same equations in
Python, the state of the art, and the studies the blocks are checked against.

It is separate from the API reference and notebooks on
[docs.pathsim.org/fusion](https://docs.pathsim.org/fusion), which the
`pathsim/docs` repository builds from `docs/source/`.

Built with [Astro](https://astro.build). The output is a plain static site in
`dist/`, published to GitHub Pages by the `Docs site` workflow.

## Run it locally

You need Node.js 22.23.4 or newer (Astro requires it). The repository's conda environment has it
(`environment.yml` at the root), along with the package the site scripts import.

```sh
conda activate pathsim-fusion
cd docs/site
npm install                             # first time, and when package.json changes
npm run dev
```

Open <http://localhost:4321/pathsim-fusion/>. The page reloads when a file
changes. `npm run build` writes the production site to `dist/`, and
`npm run preview` serves that folder.

## Where things are

| What | Where |
| :-- | :-- |
| Component pages | `src/content/fuel-cycle/*.md`, `src/content/balance-of-plant/*.md` |
| Studies, paper lists, code availability | `src/content/studies/`, `src/content/literature/` |
| State of the art page | `src/pages/state-of-the-art/index.astro`, papers in `src/data/papers.json` |
| Blocks, ports and parameters | `src/data/blocks.json`, written by `scripts/export_blocks.py` |
| Figures | `public/figures/`, drawn by `scripts/figures.py` |
| Design tokens and shared classes | `src/styles/global.css` |
| The Markdown conventions | `src/lib/markdown.mjs` |

## Writing a component page

Pages are Markdown with a few conventions, all implemented in
`src/lib/markdown.mjs`. `fc-11-tritium-extraction-system.md` is the pattern.

**Equations** go between `$$` lines and are numbered in order. Put
`\label{name}` inside one to name it, and write `[](#eq:name)` in the text to
get "Eq. (3)" with a link. Introduce every equation with a sentence, and
follow it with its symbols:

```markdown
The flux through the wall is linear in the concentration [Humrickhouse 2015, eq. 8]:

$$
J = K_T \, c \, \frac{\zeta}{1 + \zeta}
\label{pav-flux}
$$

:::where
- $J$: tritium flux through the wall [mol/m²/s]
- $K_T$: mass-transfer coefficient of the liquid [m/s]
:::
```

**Note boxes** mark what a reader must not miss. Use `discrepancy` wherever a
published number could not be reproduced or sources disagree:

```markdown
:::discrepancy[The reference case of the source paper does not reproduce]
What was found, and what it means for someone using the model.
:::
```

`:::note[Title]` and `:::caution[Title]` work the same way.

**References.** A page ends with `## References`, one list item per source,
starting with its label in square brackets and holding the DOI or a direct
link. Every occurrence of a label in the text, such as
`[Humrickhouse 2015, eq. 8]`, becomes a link to that entry. A bracketed
citation with no entry stops the build. The References page merges the lists
of all pages.

**Code.** Python blocks run in order in one namespace per page, so a later
block can use what an earlier one defined. `title="..."` after `python` sets
the caption. A component page shows the equations, then the same relations as
plain functions with a check against a published number, then a simplified
listing of the block.

**Blocks.** `::block{name=PermeatorAgainstVacuum}` prints the ports and
parameters of a released block, read from the package.

**Frontmatter** gives the header of the page: `summary`, `receives`, `sends`,
and the `technologies` table with a link to each section.

## Checks

From the repository root:

```sh
python docs/site/check_snippets.py           # runs every Python block of every page
python docs/site/scripts/export_blocks.py    # refreshes the block data from the package
python docs/site/scripts/figures.py          # redraws the figures (needs matplotlib)
```

## Design

Tokens and shared classes are in `src/styles/global.css`. Colour and type
follow the slide design guide: FESTIM teal `#1a4848` for heads, links and our
own results; FESTIM amber `#f7b000` as the one accent, a mark and never text;
the PathSim greys for text and hairlines; Gill Sans MT with Cabin as its web
stand-in; Consolas with Inconsolata as its stand-in.

The layout rules follow the LIBRA project site:

- Paper, rules and type carry the design. No cards, shadows, gradients, pills
  or icons. A note box is the one filled element, and it is reserved for
  things a reader must not miss.
- No small uppercase labels and no label line above a heading.
- One filled button per page; everything else outlined or a text link.
- Lists and tables are ruled rows. A number that matters goes in bold at the
  start of its sentence.
- In figures our result is a solid teal line and reference data are amber
  discs with a teal edge. Every figure has a caption that states a fact and
  names the source of the reference data.
- Copy: British English, no em dashes, no buzzwords. Anything not checked
  against its source is said to be unchecked.
