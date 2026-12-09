"""Write the PathView model files of the site into public/models/.

Run from the repository root:

    python docs/site/scripts/pathview_models.py

A model opens in PathView from its address:
https://view.pathsim.org/?model=<address of the .pvm file>
"""

import json
import uuid
from pathlib import Path

OUT = Path(__file__).parent.parent / "public" / "models"
NAMESPACE = uuid.UUID("6f0c1c1e-2b7e-4a51-9d0a-70617468766d")


def node(name, kind, x, y, inputs, outputs, **params):
    ident = str(uuid.uuid5(NAMESPACE, name))

    def ports(names, direction):
        return [
            {
                "id": f"{ident}-{direction}-{index}",
                "nodeId": ident,
                "name": port,
                "direction": direction,
                "index": index,
                "color": "#969696",
            }
            for index, port in enumerate(names)
        ]

    return {
        "id": ident,
        "type": kind,
        "name": name,
        "position": {"x": x, "y": y},
        "inputs": ports(inputs, "input"),
        "outputs": ports(outputs, "output"),
        "params": {key: str(value) for key, value in params.items()},
    }


def connect(nodes, source, source_port, target, target_port):
    by_name = {n["name"]: n for n in nodes}
    return {
        "id": str(uuid.uuid5(NAMESPACE, f"{source}{source_port}{target}{target_port}")),
        "sourceNodeId": by_name[source]["id"],
        "sourcePortIndex": source_port,
        "targetNodeId": by_name[target]["id"],
        "targetPortIndex": target_port,
    }


def fuel_cycle_basic():
    """The four-block fuel cycle of the example notebook fuel_cycle_basic.ipynb."""
    component = ["inventory", "outflow", "loss"]
    nodes = [
        node("Fuelling", "Constant", 200, 200, [], ["out 0"], value="fuelling_rate"),
        node("Withdrawal", "Amplifier", 340, 320, ["in 0"], ["out 0"], gain=-1.0),
        node("Plasma", "Plasma", 480, 200, ["in 0"], component, tau="0.5 * HOUR"),
        node(
            "Burn",
            "Splitter",
            640,
            200,
            ["in 0"],
            ["out 0", "out 1"],
            fractions="[burn_fraction, 1 - burn_fraction]",
        ),
        node("Breeding", "Amplifier", 780, 140, ["in 0"], ["out 0"], gain="tbr"),
        node(
            "Breeding blanket",
            "BreedingBlanket",
            920,
            140,
            ["in 0", "in 1"],
            component,
            tau="1.25 * HOUR",
        ),
        node(
            "Tritium extraction",
            "TritiumExtractionSystem",
            1100,
            140,
            ["in 0"],
            ["inventory", "extracted", "residual", "loss"],
            tau="24 * HOUR",
            efficiency=0.95,
        ),
        node(
            "Storage",
            "StorageAndManagement",
            640,
            400,
            ["in 0", "in 1", "in 2"],
            ["inventory", "loss"],
            initial_value=1.0,
        ),
        node("Inventories", "Scope", 1100, 400, ["in 0", "in 1", "in 2"], []),
    ]
    links = [
        ("Fuelling", 0, "Plasma", 0),
        ("Fuelling", 0, "Withdrawal", 0),
        ("Withdrawal", 0, "Storage", 0),
        ("Plasma", 1, "Burn", 0),
        ("Burn", 0, "Breeding", 0),
        ("Breeding", 0, "Breeding blanket", 0),
        ("Burn", 1, "Storage", 1),
        ("Breeding blanket", 1, "Tritium extraction", 0),
        ("Tritium extraction", 1, "Storage", 2),
        ("Tritium extraction", 2, "Breeding blanket", 1),
        ("Storage", 0, "Inventories", 0),
        ("Breeding blanket", 0, "Inventories", 1),
        ("Tritium extraction", 0, "Inventories", 2),
    ]
    return {
        "version": "1.0.0",
        "metadata": {
            "created": "2026-12-08T00:00:00.000Z",
            "modified": "2026-12-08T00:00:00.000Z",
            "name": "fuel-cycle-basic",
        },
        "graph": {
            "nodes": nodes,
            "connections": [connect(nodes, *link) for link in links],
            "annotations": [
                {
                    "id": str(uuid.uuid5(NAMESPACE, "note")),
                    "position": {"x": 200, "y": 40},
                    "content": (
                        "# A minimal tritium fuel cycle\n\n"
                        "Storage, plasma, breeding blanket and tritium extraction as "
                        "residence time blocks of pathsim-fusion. Inventories in kg. "
                        "The parameters are in the code editor (E)."
                    ),
                    "width": 520,
                    "height": 90,
                }
            ],
        },
        "events": [],
        "codeContext": {
            "code": (
                "HOUR = 3600.0\nDAY = 24 * HOUR\n\n"
                "fuelling_rate = 4.5e-5  # tritium injected into the plasma [kg/s]\n"
                "burn_fraction = 0.02  # fraction of the injected tritium that is burnt\n"
                "tbr = 1.07  # tritium breeding ratio"
            )
        },
        "simulationSettings": {
            "duration": "30 * DAY",
            "dt": "1.0",
            "solver": "RKCK54",
            "adaptive": True,
            "atol": "1e-10",
            "rtol": "1e-6",
            "ftol": "1e-9",
            "dt_min": None,
            "dt_max": None,
            "ghostTraces": 0,
            "plotResults": True,
        },
    }


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for name, build in {"fuel-cycle-basic": fuel_cycle_basic}.items():
        (OUT / f"{name}.pvm").write_text(json.dumps(build(), indent=2) + "\n")
        print(f"{name}.pvm written to {OUT}")
