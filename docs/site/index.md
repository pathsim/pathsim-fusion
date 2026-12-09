# PathSim-Fusion models

{.psf-lead}
The physics behind the fusion fuel cycle and balance-of-plant blocks of
PathSim-Fusion: the equations each block solves, where they come from, the same
equations in Python, and the studies the blocks are checked against.

PathSim-Fusion extends the [PathSim](https://github.com/pathsim/pathsim)
block-diagram simulation framework. A plant is drawn as blocks joined by
tritium and energy flows, and each block can be swapped for a more detailed
model of the same component without rewiring the diagram.

## Model levels

Every component has models at more than one level of detail. All levels of a
component share the same ports.

| Level | What the block is | Parameters |
|---|---|---|
| L0 | A residence time, with fixed fractions splitting the outflow | Times and fractions taken from system studies |
| L1 | Lumped physics: a few states, closed-form relations or a short chain of cells | Geometry, flows and material properties |

## Where to find things

{.psf-ledger}
- **[Fuel cycle](fuel-cycle/index.md).** The eighteen components of the
  tritium fuel cycle, from the plasma to the stack. Each page gives the
  candidate models, their equations and typical values.
- **[Balance of plant](balance-of-plant/index.md).** Heat sources, exchangers,
  the steam cycle, the generator and thermal storage.
- **[Studies](studies/index.md).** Published results the blocks are used to
  reproduce, and what each comparison rests on.
- **[Literature](literature/index.md).** The most cited and the most recent
  fuel cycle modelling papers, what they model, and which codes are open.
- **[References](references.md).** Every source cited on the site, with its
  DOI or a direct link.

## Install

```bash
pip install pathsim-fusion
```

The API reference and the example notebooks are at
[docs.pathsim.org/fusion](https://docs.pathsim.org/fusion).

```{toctree}
:hidden:

fuel-cycle/index
balance-of-plant/index
studies/index
literature/index
references
```
