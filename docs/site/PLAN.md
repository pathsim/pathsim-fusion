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
| SVG logo and favicon | `public/logo.svg`, `public/favicon.svg`, `scripts/logo.py` |
| One bundled font that is not Inter; one spacing scale | Source Sans 3; `--space-*` tokens, no off-scale values left |
| Block icons, animated on hover | Section indexes, component headers and technology tables, block panels, home page |
| "Studies", not "validation"; external links in a new tab | Home and Studies pages; `src/layouts/Base.astro` |
| State of the art first; GitHub and light/dark icons | `src/components/Nav.astro` |
| The whole fuel cycle as one flow diagram, inner and outer loop joined | `src/components/FuelCycleMap.astro`, fuel cycle index |
| Verification status on every equation, counted per page | `src/lib/markdown.mjs`, Verification page |
| First two verification passes over all 450 equations | Every equation has a `::source` line; see the Verification page for the count |
| A PathView model for every study and example | `public/models/`, `scripts/pathview_models.py`, `scripts/check_models.py` |
| State of the art: codes by scale, capability matrix, roadmap | `src/data/codes.json`, `CodeAtlas.astro`, `CapabilityMatrix.astro`, `Survey.astro` |
| Two PDFs printed from the site in CI | `src/pages/print/`, `scripts/pdf.sh` |
| Python, block, hardware and further reading per model, FC-1 to FC-18 | `src/content/fuel-cycle/`; snippets run by `check_snippets.py` |

## Next, in this order

### 1. Close the verification gaps (most important)

Three kinds of equation are still flagged on the pages:

- **Not yet verified, source not held.** Mostly balance of plant: equations taken from library
  source code (ThermoPower, ThermoSysPro, the Modelica Standard Library) or cited as "standard
  relation". Each needs a paper, report, standard or textbook that prints it. The Verification
  page lists the sources to obtain.
- **Own construction.** About a third of all equations: lumped balances, limits and
  combinations that we assembled and that no paper prints. For each: find a published model
  that does the same job and replace it, or keep it marked and out of the package.
- **Verified from a preprint or manuscript.** Equation numbers can differ from the journal
  version. Re-check the numbers when the journal version is in hand.

### 2. Follow-ups from the fuel cycle page completions

- Trim the pages that ran past about 200 added lines (FC-1 to FC-3 most, then FC-10, FC-13,
  FC-14).
- Replace abstract-only hardware sources with the full text where it can be obtained.
- Balance of plant pages stay bare for now.

### 3. State of the art, next steps

- Extend the paper survey beyond the tritium fuel cycle: balance of plant studies, plant
  systems codes, safety and thermal-hydraulic system codes (ten starting papers are on the page).
- Fill the "not known" cells of the capability matrix for the commercial codes from their
  documentation (several vendor sites could not be opened).
- A timeline of codes; a fuel cycle diagram whose components filter the paper explorer.

### 4. Studies

- Group the studies by what they are compared against: another code, a published model's
  output, numbers printed in a paper, measured data.
- Check the saved models in the PathView app itself (rendering, toolbox loading, run time in
  the browser). `check_models.py` rebuilds and runs them in Python only.

## Open questions

- Whether the slide decks move from Gill Sans MT to Source Sans 3 as well, or keep the logo
  face.
- Whether the plasma colour should stay as the one page mark, or blue should do that job too.
- Whether an equation verified from an accepted manuscript counts as verified, or only the
  journal version does.
