# PathSim-Fusion design guide

One design language for the website and the slide decks. PathSim-Fusion is a PathSim
package, so the core is the PathSim branding deck. Nothing here comes from another project.

The tokens live in `src/styles/global.css`. Change a value there and here together.

## Colour

### Core: the PathSim branding deck

| Token | Colour | Deck name | Used for |
|---|---|---|---|
| `accent` | `#0070c0` | `pathsim_blue` | Links, actions, our own results in figures, the logo text |
| `grey` | `#808090` | `pathsim_grey` | Icon and logo strokes. Too light for body text |
| `ink` | `#1c1c26` | `pathsim_bg_dark` | Text and headings in light mode, page background in dark mode |
| `header` (dark) | `#08080c` | `pathsim_hd_dark` | Header and bands in dark mode |
| `paper` | `#ffffff` | `pathsim_bg_light` | Page background in light mode |
| `header` (light) | `#f0f0f4` | `pathsim_hd_light` | Header, code wells and hover rows in light mode |

The deck labels `pathsim_blue` as `rgb(0, 112, 92)`. The swatch and the logos are `#0070c0`,
`rgb(0, 112, 192)`; the label is a typo.

Derived neutrals: `muted` `#5e5e6e` (the grey darkened until it reads as text, 6.4:1 on white)
and `rule` `#d5d5dc` (the grey lightened, for hairlines).

### Highlights: three colours, each with one job

| Token | Light | Dark | Job |
|---|---|---|---|
| `signal` (plasma) | `#b0307a` | `#e884c0` | The one mark on a page: the current nav item, the current entry of a sidebar, the row a link jumped to |
| `caution` (vermilion) | `#d14129`, text `#b5341f` | `#f0714f` | Not yet verified, own construction, discrepancy and caution notes |
| `verified` (green) | `#007a5a` | `#3ecf9d` | Verified counts on the Verification page. A verified equation carries no note on its page; only what is not verified is marked |

Vermilion is the deck's own second colour (the FastSim logo). Blue, vermilion, green and
plasma are the Okabe-Ito colour-blind-safe classes, which PathSim blue already sits in
(Okabe-Ito blue is `#0072b2`). The palette can be opened and adjusted at
<https://coolors.co/0070c0-1c1c26-808090-d14129-007a5a-b0307a-56b4e9>.

Data series, in this order: blue, vermilion, green, plasma, sky `#56b4e9`, grey.

### Rules

- Blue is the brand, not decoration. It marks what can be clicked and what is ours in a figure.
- A highlight colour is never used outside its job. Plasma is under 5 % of any screen.
- Red and green never carry a meaning alone: the status is always written out next to them.
- Text meets 4.5:1 against its background, large text and marks 3:1. Grey text never sits on
  a coloured surface.
- No gradients, no shadows, no glow.
- Every colour goes through a token. No hex values in components.

## Type

| Where | Face |
|---|---|
| Website, all text | Source Sans 3 (variable, bundled) |
| Website, code, class and port names, numbers in tables | Inconsolata (variable, bundled) |
| Slides | Gill Sans MT, the face of the PathSim logos, with Consolas for code and Cambria Math for equations (all ship with Office) |
| Logos | Gill Sans MT Bold, drawn as outlines in the SVG |

- The website bundles its font so it looks the same on every machine. Source Sans 3 is a
  humanist sans in the family of Gill Sans whose figures cannot be misread: a zero is never
  taken for a capital O, which matters on pages of numbers.
- Two weights, regular and bold. No italics for emphasis, no all-caps labels, no letter
  spacing.
- Mono only for things that are code or tabular numbers.
- Body 17 px, line height 1.6, measure at most 75 characters. Headings 1.15 line height.
- Headings are ink, not blue. A heading states the finding, not the category.

## Spacing and shape

- One scale: 2, 4, 8, 12, 16, 24, 40, 64, 96 px (`--space-3xs` to `--space-3xl`). Every gap,
  margin and padding is a step of it. Slides use the same idea with a 0.25 in unit.
- Container 1440 px with a gutter of 20 to 64 px.
- Square corners everywhere.
- Left-aligned.

## Emphasis without cards

In this order: whitespace, then a hairline, then type weight or size, then a tinted well.
No cards, no nested boxes, no coloured side stripes, no icon tiles above headings, no
big-number tiles, no eyebrow labels above headings. Lists are ruled rows. A note box is a
tinted well under a 2 px rule.

## Icons and logo

- `public/logo.svg` (wordmark with the atom) and `public/favicon.svg` (the atom alone) are
  written by `scripts/logo.py` from the geometry of the PathSim-Fusion logo. They use the
  deck's blue and grey in both light and dark mode.
- Every block has a line-drawn icon in `src/pathsim_fusion/icons/`. The site inlines them
  with `<BlockIcon name="..." />`, so they take the text colour. Use them wherever a block or
  component is named in a list or a header, not only its name.
- Interface icons (GitHub, light and dark) are simple line or solid SVGs, 22 px in a 40 px
  hit target, with an `aria-label`.
- No emoji, no decorative illustration.

## Motion

- Durations 120 ms (colour, hover), 220 ms, 420 ms (icon draw). Ease-out. Only `transform`,
  `opacity`, colour and stroke offset are animated.
- A block icon draws itself when its row, link or figure is hovered or focused, then its
  dots appear. This is the one playful motion on the site.
- Nothing moves on page load. Everything is off under `prefers-reduced-motion`.
- Slides: at most one click-reveal per slide, a 0.35 s fade, from a slide that already makes
  sense. No slide transitions.

## Figures

- Our result: a solid blue line. Reference data: white discs with a vermilion edge.
- Axes and grid in the greys. No top or right spine, no legend box, direct labels.
- One y-axis per plot; small multiples instead of a second axis.
- A caption states a fact and names the source of the reference data.

## Words

- **Studies, not validation.** A comparison with another code or a published model is a
  study or a code-to-code comparison. "Validation" is only used for a comparison with
  measured data, and the page then names the experiment.
- Every equation names its published source and carries its verification status. See
  [VERIFICATION.md](VERIFICATION.md).
- A component page is a reference guide, not a thesis: the summary and the first screen stay
  short, the detail sits under headings.
- Each technology cites several independent sources where they exist, not only the paper
  the equations were taken from.
- Links that leave the site (GitHub, PathView, DOIs) open in a new tab. `Base.astro` does this
  for every external link.
- Plain statements a reader can check. No "game-changing", no triads of adjectives, no
  invented numbers.

## Where the rules come from

| Source | What it gives |
|---|---|
| PathSim branding deck | The core colours, Gill Sans MT, the logo construction |
| Okabe and Ito colour-blind-safe set | The highlight and series colours |
| Hallmark (Nutlope/hallmark) and Impeccable (pbakaus/impeccable) | The restraint rules: surface ladder before cards, one accent used as a signal, contrast floors, the motion limits, the list of patterns to avoid |
