"""Draw the figures of the site from the package and its reference data.

Run from the repository root:

    python docs/site/scripts/figures.py

Our result is a solid teal line, reference data are amber discs with a teal
edge, as in the slide design guide.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "docs" / "site" / "public" / "figures"
sys.path.insert(0, str(ROOT))

TEAL, AMBER, INK, MUTED, RULE = "#1a4848", "#f7b000", "#1c1c26", "#5e5e6e", "#d5d5dc"
DAY = 86400.0

plt.rcParams.update(
    {
        "font.family": ["Gill Sans MT", "Gill Sans", "Cabin", "DejaVu Sans"],
        "font.size": 11,
        "axes.edgecolor": MUTED,
        "axes.labelcolor": INK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": RULE,
        "grid.linewidth": 0.6,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "svg.fonttype": "none",
        "savefig.transparent": True,
    }
)


def arc_against_meschini():
    """ARC fuel cycle from the L0 blocks against the published model output."""
    from tests.tritium.test_fuel_cycle_arc import DURATION, REFERENCE, build_arc

    sim, scope, names = build_arc()
    sim.run(DURATION)
    time, data = scope.read()
    inventory = dict(zip(names, data[:-1], strict=False))
    reference = np.loadtxt(REFERENCE, delimiter=",", comments="#")

    panels = [
        (1, "BZ", "Breeding blanket"),
        (2, "TES", "Tritium extraction"),
        (3, "ISS", "Isotope separation"),
        (4, "STO", "Storage"),
    ]
    figure, axes = plt.subplots(1, 4, figsize=(11, 2.9), sharex=True)
    # one reference point every two hours, so the discs stay apart
    marks = np.searchsorted(reference[:, 0], np.arange(0, DURATION + 1, 7200.0))
    marks = np.unique(np.clip(marks, 0, len(reference) - 1))
    for axis, (column, name, title) in zip(axes, panels, strict=True):
        axis.plot(time / DAY, inventory[name], color=TEAL, linewidth=1.8, zorder=3)
        axis.plot(
            reference[marks, 0] / DAY,
            reference[marks, column],
            "o",
            markersize=4.5,
            markerfacecolor=AMBER,
            markeredgecolor=TEAL,
            markeredgewidth=0.8,
            zorder=2,
        )
        axis.set_title(title, loc="left", color=TEAL, fontweight="bold", fontsize=11)
        axis.set_xlabel("Time [days]")
        axis.set_xlim(0, DURATION / DAY)
    axes[0].set_ylabel("Tritium inventory [kg]")
    figure.tight_layout()
    figure.savefig(OUT / "arc-meschini.svg")
    plt.close(figure)

    worst = 0.0
    later = reference[:, 0] > 3600.0
    for column, name, _ in panels:
        ours = np.interp(reference[later, 0], time, inventory[name])
        worst = max(worst, np.max(np.abs(ours / reference[later, column] - 1)))
    print(
        f"arc-meschini.svg: largest relative difference after the first hour {worst:.1e}"
    )


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    arc_against_meschini()
