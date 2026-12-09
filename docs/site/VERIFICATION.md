# Equation verification

**Rule: every equation in PathSim-Fusion, and every equation shown on the site, comes from a
published paper and has been read in that paper.** Anything else is marked on the page until
it has.

## The three states

| Status | Meaning | Shown as |
|---|---|---|
| `verified` | Someone opened the paper the equation is attributed to and found it there. The page gives the equation, section or page number | Green line under the equation with the source |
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

## What follows from the status

- A block is only added to the package from `verified` equations.
- An `own` equation is a gap: find a published source for it, replace it with a published
  model, or publish it. Until then it stays on the page as a marked candidate and out of the
  package.
- The site counts the states at build time on the [Verification page](src/pages/verification/index.astro),
  per component, so the count cannot drift from the content.

## Papers to obtain

The same page lists every cited source whose reference entry carries a note such as
"(abstract only)" or "(not opened)". That list is the list of papers to obtain. When a paper
is in hand: read it, mark its equations `verified` or correct them, and remove the note from
the reference entry.
