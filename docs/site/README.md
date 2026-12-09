# Model documentation site

The source of the PathSim-Fusion model documentation: the equations behind each
block, their sources, the same equations in Python, and the studies the blocks
are checked against. It is separate from the API reference and notebooks on
[docs.pathsim.org/fusion](https://docs.pathsim.org/fusion), which are built from
`docs/source/` by the `pathsim/docs` repository.

## Build and view locally

From the repository root:

```bash
pip install -e ".[docs]"
sphinx-build -b html docs/site docs/site/_build/html
python -m http.server 8000 --directory docs/site/_build/html
```

Then open <http://localhost:8000>. Rebuild after an edit; only changed pages
are rebuilt.

## Checks

```bash
python docs/site/check_snippets.py                           # runs every Python block of every page
sphinx-build -W -b html docs/site docs/site/_build/html      # fails on a citation without an entry
```

Both run in the `Docs site` workflow, which publishes the site to GitHub Pages
on every push to `master`.

## Writing a page

Pages are Markdown ([MyST](https://myst-parser.readthedocs.io)). Equations go
in a `{math}` block or between dollar signs.

**References.** A page ends with a section called `References`, one list item
per source, each starting with its label in square brackets and holding the
DOI or a direct link:

```markdown
## References

- [Humrickhouse 2015] P.W. Humrickhouse, B.J. Merrill. Vacuum permeator analysis
  for extraction of tritium from DCLL blankets. Fusion Science and Technology
  68, 295-302 (2015). https://doi.org/10.13182/FST14-941
```

In the text, cite a source by its label: `[Humrickhouse 2015, eq. 8]`. Every
occurrence of a label becomes a link to the entry at the bottom of the page.
The [references page](references.md) merges the lists of all pages.

**Code.** Python blocks on a page run in order in one namespace, so a later
block can use what an earlier one defined. A component page shows the
equations, then the same relations as plain functions, then a simplified
listing of the block.

## Style

`_static/custom.css` follows the slide design guide: FESTIM teal `#1a4848` as
the primary colour, FESTIM amber `#f7b000` as the one accent, PathSim greys for
text and hairlines, square corners, no shadows and no filled cards.
