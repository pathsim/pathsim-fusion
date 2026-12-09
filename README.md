<p align="center">
  <img src="https://raw.githubusercontent.com/pathsim/pathsim-fusion/master/docs/source/logos/fusion_logo.png" width="300" alt="PathSim-Fusion Logo" />
</p>

<p align="center">
  <strong>Fusion fuel cycle and balance-of-plant blocks for PathSim</strong>
</p>

<p align="center">
  <a href="https://pypi.org/project/pathsim-fusion/"><img src="https://img.shields.io/pypi/v/pathsim-fusion" alt="PyPI"></a>
  <img src="https://img.shields.io/github/license/pathsim/pathsim-fusion" alt="License">
  <a href="https://codecov.io/gh/pathsim/pathsim-fusion"><img src="https://codecov.io/gh/pathsim/pathsim-fusion/branch/master/graph/badge.svg" alt="Coverage"></a>
</p>

<p align="center">
  <a href="https://pathsim.org">Homepage</a> &bull;
  <a href="https://docs.pathsim.org/fusion">Documentation</a> &bull;
  <a href="https://github.com/pathsim/pathsim-fusion">GitHub</a>
</p>

---

PathSim-Fusion is a toolbox of [PathSim](https://github.com/pathsim/pathsim) blocks for
system-level models of fusion power plants: the tritium fuel cycle, the balance of plant
and tritium instrumentation. Every block is a plain PathSim block, so it connects to the
core blocks and runs with every PathSim solver, and it can be built in the
[PathView](https://view.pathsim.org) editor.

The fuel cycle is split into its components, from the plasma and the fuelling system to
the detritiation systems and the stack. Each component exists at several levels of detail.
Level 0 is a residence time model as used in fuel cycle studies. Level 1 models take their
equations from the literature on the technology, for example a permeator against vacuum, a
cryogenic distillation column or a metal hydride bed. The aim is that blocks of any level
can be swapped and connected to each other, so that a plant model can be refined where it
matters and stays simple elsewhere.

## Structure

- `tritium/`: one folder per fuel cycle component (`fc_01_plasma` to `fc_18_stack`), with
  its level 0 block in `l0_*.py` and its level 1 blocks in `l1_*.py`, plus tritium
  measurement blocks in `measurement/`
- `power/`: balance of plant, such as the pulsed thermal power, the turbine governor and
  the generator shaft
- `properties/`: water and steam properties (IAPWS-IF97)
- `constants.py`: physical constants and nuclear data, `utils.py`: helpers shared by
  several blocks

The documentation of every block, with its equations, sources, parameters and ports, is
at [docs.pathsim.org/fusion](https://docs.pathsim.org/fusion).

## Install

```bash
pip install pathsim-fusion
```

The water and steam properties need an optional extra:

```bash
pip install pathsim-fusion[water]
```

## Example

A minimal closed tritium fuel cycle from level 0 blocks: the storage feeds the plasma, a
share of the fuel is burnt and bred again in the blanket, and the extraction system returns
the bred tritium to the storage.

```python
from pathsim import Connection, Simulation
from pathsim.blocks import Amplifier, Constant, Scope, Splitter

from pathsim_fusion import (
    BreedingBlanket,
    Plasma,
    StorageAndManagement,
    TritiumExtractionSystem,
)
from pathsim_fusion.constants import TRITIUM_DECAY_CONSTANT

# tritium [kg]: storage -> plasma -> burn -> blanket -> extraction -> storage
storage = StorageAndManagement(decay_constant=TRITIUM_DECAY_CONSTANT, initial_value=1.0)
plasma = Plasma(tau=1800.0, decay_constant=TRITIUM_DECAY_CONSTANT)
blanket = BreedingBlanket(tau=4500.0, decay_constant=TRITIUM_DECAY_CONSTANT)
extraction = TritiumExtractionSystem(tau=86400.0, efficiency=0.95)

fuelling = Constant(4.5e-5)  # injected into the plasma [kg/s]
withdrawal = Amplifier(-1.0)  # taken from the storage
burn = Splitter([0.02, 0.98])  # burnt and unburnt share of what leaves the plasma
breeding = Amplifier(1.07)  # tritium breeding ratio
scope = Scope(labels=["storage", "blanket"])

sim = Simulation(
    [storage, plasma, blanket, extraction, fuelling, withdrawal, burn, breeding, scope],
    [
        Connection(fuelling, plasma[0], withdrawal),
        Connection(withdrawal, storage[0]),
        Connection(plasma["outflow"], burn),
        Connection(burn[0], breeding),
        Connection(burn[1], storage[1]),
        Connection(breeding, blanket[0]),
        Connection(blanket["outflow"], extraction[0]),
        Connection(extraction["extracted"], storage[2]),
        Connection(extraction["residual"], blanket[1]),
        Connection(storage["inventory"], scope[0]),
        Connection(blanket["inventory"], scope[1]),
    ],
    dt=60.0,
)
sim.run(30 * 86400)
scope.plot()
```

## Development

```bash
pip install -e ".[test,lint]" mypy
ruff check .                # lint
ruff format .               # format
mypy src/pathsim_fusion     # type check
pytest tests/               # tests
```

## License

MIT
