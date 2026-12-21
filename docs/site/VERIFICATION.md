# Equation verification

**Rule: every equation in PathSim-Fusion, and every equation shown on the site, comes from a
published paper and has been read in that paper.** Anything else is marked on the page until
it has.

## The three states

| Status | Meaning | Shown as |
|---|---|---|
| `verified` | Someone opened the paper the equation is attributed to and found it there. The page gives the equation, section or page number | Nothing: an equation without a mark is verified |
| `unverified` | The equation names a source that was not read: taken from an abstract, a review, another paper's citation, a web page, or a paper we do not hold | Vermilion flag under the equation |
| `own` | We assembled the equation ourselves; it is in no published paper | Vermilion flag "Own construction" |

An equation with no status is `unverified`. An equation whose lead-in sentence says "own
construction" is `own`.

## How to mark an equation

Directly under the `$$ ... $$` block:

```markdown
::source[Schwenzer 2024, eq. 4.7]{status=verified}
```

The label is the citation and must match an entry of the page's References list. Only set
`verified` after reading the equation in the paper itself, and write the equation or page
number in the label. Symbols may be renamed to the site's notation; a rearrangement or a
change of units is said in the text.

A rearrangement counts as `verified` when it is symbolically equivalent to the printed
equation: solved for another variable, written with other symbols, or a special case of it
(one node of a multi-node balance, a limit stated in the paper). The label then says so,
for example `[Doyle 1985, eq. 13 at x = R, rearranged]`. An equation that combines published
ones into a new relation, or adds a term or a closure that the paper does not print, is
`own`, built on them.

## What follows from the status

- A block is only added to the package from `verified` equations.
- An `own` equation is a gap: find a published source for it, replace it with a published
  model, or publish it. Until then it stays on the page as a marked model and out of the
  package.
- The site counts the states at build time on the [Verification page](src/pages/verification/index.astro),
  per component, so the count cannot drift from the content.

## Reading a paper

Papers are read from PDFs held locally (they are copyrighted, so neither the PDFs nor the
text taken from them are in the repository). Text is extracted once per paper and searched
from there; an equation is read from a small image crop of the page, because the text layer
of a PDF garbles subscripts, fractions and signs. Every equation read is recorded, as
printed, with its page, so that it is not read twice.

An accepted manuscript or preprint counts as the source when it is the same work. The label
then says so, because its equation numbers can differ from the journal version.

Web pages, library source code, lecture slides and encyclopaedia articles are not published
papers. An equation taken from one stays `unverified` until it is found in a paper, report
or book.

## Papers to obtain

The same page lists every cited source whose reference entry carries a note such as
"(abstract only)", "(not opened)" or "(not held)". That list is the list of papers to obtain. When a paper
is in hand: read it, mark its equations `verified` or correct them, and remove the note from
the reference entry.
