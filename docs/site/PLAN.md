# Site plan

What the site has to do, what is done, and what comes next. The design rules are in
[DESIGN.md](DESIGN.md), the equation rules in [VERIFICATION.md](VERIFICATION.md).

## What the site is for

A reader who models fusion plants today, often with a commercial process simulator, should
leave convinced of three things: the models in PathSim-Fusion are the published ones and can
be checked line by line; the package covers what their current tool covers, or says plainly
when it will; and it is open, so they can run it now.

## Done

| Item | Where |
|---|---|
| PathSim design language, no colours from other projects | `DESIGN.md`, `src/styles/global.css` |
| Highlight palette built around PathSim blue | `DESIGN.md`, Colour |
| SVG logo and favicon | `public/logo.svg`, `public/favicon.svg`, `scripts/logo.py` |
| One bundled font that is not Inter | Source Sans 3 |
| One spacing scale | `--space-*` tokens; off-scale values removed from the shared styles |
| Block icons inlined and animated on hover | `src/components/BlockIcon.astro`, section index pages |
| "Studies", not "validation" | Home and Studies pages; rule in `DESIGN.md`, Words |
| External links open in a new tab | `src/layouts/Base.astro` |
| State of the art is the first tab | `src/components/Nav.astro` |
| GitHub and light/dark icons in the header | `src/components/Nav.astro` |
| Inner and outer fuel cycle listed separately | `src/pages/fuel-cycle/index.astro` |
| Verification status on every equation, counted per page | `src/lib/markdown.mjs`, Verification page |
| List of papers to obtain | Verification page, built from the reference notes |

## Next, in this order

### 1. Verify the equations (most important)

All 447 equations start as "not yet verified" or "own construction". Per component page:

1. For each equation, open the cited paper and find the equation. Add
   `::source[...]{status=verified}` with the equation or page number, or correct the page.
2. For each "own construction" equation, search for a published equivalent. Replace it, or
   leave it marked and keep its block out of the package.
3. Remove the "(abstract only)" style note from a reference once the paper has been read.

Order: components that already have L1 blocks in the package first (FC-11, then FC-1 to
FC-18 in the order of the blocks' release), then the balance of plant.

### 2. More than one source per technology, and what exists in real life

Each technology section gets:

- **Built or operated**: the facilities where the component exists or was tested (for
  example a permeator against vacuum loop, a cryopump at a tokamak, a distillation column at
  a tritium laboratory), with a citation each. "No hardware found" is a valid entry.
- **Further reading**: three to six independent papers on the technology, beyond the one the
  equations come from.

The opening of a page stays short. The new material sits under its own headings.

### 3. Python and PathSim block for every model

FC-11 is the pattern: for each model, the equations, the same equations in plain Python, then
the block with its ports and parameters and a runnable snippet. `check_snippets.py` runs
every snippet in CI. Do the components with released L1 blocks first; a model without a
block gets the Python only.

### 4. Icons used more widely

- Component page header: the L0 icon beside the title, the L1 icons in the technology table.
- Home page fuel cycle map: icons in place of names, linked.
- Block panels (`::block`): the icon beside the class name.

### 5. Studies with saved models

Each completed study gets a saved PathView model in `public/models/` with an "Open in
PathView" link and a download link, and the notebook link beside it. Studies are grouped by
what they are compared against: another code, a published model's output, numbers printed in
a paper, measured data.

### 6. State of the art, taken further

The page should answer: where does the field stand, and what must PathSim-Fusion do to match
the commercial codes?

- **Codes by scale.** A table and chart of every code with the scale it works at (atomistic
  and material, component with spatial resolution, component lumped, system or plant, power
  plant systems code) and what it resolves in time. Codes at different scales are not
  alternatives; the page says which ones PathSim-Fusion is compared with and which it would
  be coupled to.
- **Capability matrix.** Rows are capabilities (dynamic simulation, multi-species, isotope
  separation columns, thermal hydraulics, control, optimisation, uncertainty, co-simulation,
  open source, GUI). Columns are the system-level codes, commercial ones included, with
  PathSim-Fusion as a column: has it, planned, not planned. Each cell cites a source.
- **Interaction.** Filter the paper explorer by component, method, scale and decade; click a
  component in a fuel cycle diagram to see the papers and codes for it; a timeline of codes.
- **Review the coverage.** The survey so far is built from abstracts of 80 papers on the
  tritium fuel cycle. Check it for balance of plant and plant systems codes, commercial
  simulators used in fusion, and non-tritium system studies, and extend it.
- **Roadmap at the end.** What is released, what is in progress, what is planned, tied to the
  capability matrix. No dates that are not public.

### 7. PDFs

Two downloadable PDFs built from the same content as the site, so they cannot drift:

- *PathSim-Fusion component reference*: every fuel cycle and balance-of-plant component.
- *State of the art in fusion fuel cycle and systems modelling*.

Built in CI from print pages of the site (one long page per PDF, print stylesheet with the
same tokens, headless browser to PDF), and linked from the section indexes and the footer.

### 8. Split the inner and outer fuel cycle further

The index already lists them separately. Next: a short overview and a flow diagram for each
loop, and the loop shown in the sidebar of the component pages.

## Open questions

- The exact meaning of "saved" for the studies: this plan assumes saved PathView models.
- Whether the slide decks move from Gill Sans MT to Source Sans 3 as well, or keep the logo
  face.
- Whether the plasma colour should stay as the one page mark, or blue should do that job too.
