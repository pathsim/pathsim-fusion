"""Write the PathView model files of the site into public/models/.

Run from the repository root:

    python docs/site/scripts/pathview_models.py

One .pvm file is written per example notebook of docs/source/examples. Each
holds the whole model of the notebook: the blocks with their parameters, the
connections, the parameters of the notebook as variables in the code editor,
the solver settings and a scope on what the notebook plots. A notebook that
runs two unrelated simulations gets one file per simulation.

A model is described below as data: its blocks, its links and its settings.
Positions on the canvas are computed, not written by hand.

A model opens in PathView from its address:
https://view.pathsim.org/?model=<address of the .pvm file>

check_models.py rebuilds every file the way PathView does and compares the
results with the notebook.
"""

import json
import uuid
from pathlib import Path

import numpy as np
import pathsim.blocks

import pathsim_fusion

OUT = Path(__file__).parent.parent / "public" / "models"
NAMESPACE = uuid.UUID("6f0c1c1e-2b7e-4a51-9d0a-70617468766d")

# canvas geometry of PathView [px]: nodes are 80 wide, ports 20 apart
GRID = 20
COLUMN = 220
ROW_GAP = 60

FUSION_TOOLBOX = {
    "id": "pathsim-fusion",
    "displayName": "pathsim-fusion",
    "source": {"type": "pypi", "pkg": "pathsim-fusion"},
    "importPath": "pathsim_fusion",
}


# MODEL DESCRIPTION =====================================================================


def block(name, kind, **params):
    """A block: display name, class name, parameters as Python expressions."""
    return {
        "name": name,
        "type": kind,
        "params": {
            key: value if isinstance(value, str) else repr(value)
            for key, value in params.items()
        },
    }


def fan(source, port, *targets):
    """Links from one output to several inputs; a bare name means input 0."""
    return [
        (source, port, *(target if isinstance(target, tuple) else (target, 0)))
        for target in targets
    ]


def settings(duration, solver, dt, rtol="1e-4", atol="1e-8", ftol="1e-10", dt_max=None):
    """Simulation settings; the defaults are those of pathsim."""
    return {
        "duration": duration,
        "dt": dt,
        "solver": solver,
        "adaptive": solver != "SSPRK22",
        "atol": atol,
        "rtol": rtol,
        "ftol": ftol,
        "dt_min": "1e-16",
        "dt_max": dt_max,
        "ghostTraces": 0,
        "plotResults": True,
    }


# FILE CONSTRUCTION =====================================================================


def block_class(kind):
    for module in (pathsim_fusion, pathsim.blocks):
        if hasattr(module, kind):
            return getattr(module, kind)
    raise ValueError(f"no block class named {kind}")


def instantiate(spec, context):
    """The real pathsim block of a block description."""
    params = {key: eval(value, context) for key, value in spec["params"].items()}
    return block_class(spec["type"])(**params)


def port_index(labels, port):
    return port if isinstance(port, int) else labels[port]


def port_names(labels, count, prefix):
    """Names of 'count' ports: the labels of the block where it has them."""
    names = [f"{prefix} {index}" for index in range(count)]
    for label, index in (labels or {}).items():
        names[index] = label
    return names


def resolve(model):
    """Links by port index, and the port names of every block."""
    context = {"np": np}
    exec(model["code"], context)  # noqa: S102, the code of the descriptions below
    instances = {b["name"]: instantiate(b, context) for b in model["blocks"]}
    if len(instances) != len(model["blocks"]):
        raise ValueError(f"{model['name']}: two blocks have the same name")

    links = []
    for source, source_port, target, target_port in model["links"]:
        outputs = instances[source].output_port_labels or {}
        inputs = instances[target].input_port_labels or {}
        links.append(
            (
                source,
                port_index(outputs, source_port),
                target,
                port_index(inputs, target_port),
            )
        )

    ports = {}
    for spec in model["blocks"]:
        name, instance = spec["name"], instances[spec["name"]]
        cls = type(instance)
        used_in = [link[3] for link in links if link[2] == name]
        used_out = [link[1] for link in links if link[0] == name]
        if len(set(used_in)) != len(used_in):
            raise ValueError(f"{model['name']}: an input of {name} is fed twice")

        in_labels, out_labels = cls.input_port_labels, cls.output_port_labels
        n_in = len(in_labels) if in_labels is not None else max(used_in, default=-1) + 1
        if out_labels is not None:
            n_out = len(out_labels)
        else:
            # a block without output labels sizes its outputs itself (Splitter)
            # or has as many outputs as inputs (Amplifier, Integrator)
            n_out = max(len(instance.outputs), max(used_out, default=-1) + 1)
        if max(used_in, default=-1) >= n_in or max(used_out, default=-1) >= n_out:
            raise ValueError(f"{model['name']}: a link uses a port {name} lacks")

        inputs = port_names(in_labels, n_in, "in")
        if spec["type"] == "Scope":
            inputs = list(instance.labels)
        elif spec["type"] == "Adder" and instance.operations:
            inputs = list(instance.operations)
        if len(inputs) != n_in:
            raise ValueError(f"{model['name']}: {name} has unconnected inputs")
        ports[name] = (inputs, port_names(out_labels, n_out, "out"))
    return links, ports


def layout(model, links, ports):
    """Positions for a left-to-right diagram without overlapping nodes.

    Columns follow the signal: a block is placed one column after the last
    block that feeds it, feedback links excepted. Scopes share the last
    column. In a column the blocks are ordered by where their neighbours are.
    """
    names = [b["name"] for b in model["blocks"]]
    scopes = {b["name"] for b in model["blocks"] if b["type"] == "Scope"}
    order = {name: index for index, name in enumerate(names)}

    successors = {name: [] for name in names}
    for source, _, target, _ in links:
        if target not in scopes and target not in successors[source]:
            successors[source].append(target)
    fed = {target for targets in successors.values() for target in targets}

    # depth-first search from the sources marks the feedback links
    state, feedback, finished = {}, set(), []

    def visit(name):
        state[name] = "open"
        for target in successors[name]:
            if state.get(target) == "open":
                feedback.add((name, target))
            elif target not in state:
                visit(target)
        state[name] = "done"
        finished.append(name)

    for name in sorted(names, key=lambda n: (n in fed, order[n])):
        if name not in state and name not in scopes:
            visit(name)

    column = {name: 0 for name in names}
    for name in reversed(finished):
        for target in successors[name]:
            if (name, target) not in feedback:
                column[target] = max(column[target], column[name] + 1)
    # a source sits just before the first block it feeds
    for name in names:
        if name not in fed and successors[name]:
            column[name] = min(column[target] for target in successors[name]) - 1
    last = max(column.values()) + 1
    for name in scopes:
        column[name] = last

    neighbours = {name: [] for name in names}
    for source, _, target, _ in links:
        neighbours[source].append(target)
        neighbours[target].append(source)

    height = {
        name: max(2, len(ports[name][0]), len(ports[name][1])) * GRID for name in names
    }
    y = {}

    def stack(members):
        total = sum(height[m] for m in members) + ROW_GAP * (len(members) - 1)
        top = -total / 2
        for member in members:
            y[member] = top + height[member] / 2
            top += height[member] + ROW_GAP

    columns = [[n for n in names if column[n] == c] for c in range(last + 1)]
    for members in columns:
        stack(members)
    for _ in range(4):
        for sweep in (columns, columns[::-1]):
            for members in sweep:
                members.sort(
                    key=lambda n: (
                        np.mean([y[m] for m in neighbours[n]])
                        if neighbours[n]
                        else y[n]
                    )
                )
                stack(members)

    return {
        name: {
            "x": 200 + COLUMN * column[name],
            "y": round(y[name] / GRID) * GRID,
        }
        for name in names
    }


def build(model):
    """The content of the .pvm file of a model description."""
    links, ports = resolve(model)
    position = layout(model, links, ports)
    top = min(
        position[name]["y"] - GRID * max(len(ports[name][0]), len(ports[name][1]))
        for name in position
    )
    for point in position.values():
        point["y"] += 240 - top

    def ident(*parts):
        return str(uuid.uuid5(NAMESPACE, "/".join([model["name"], *map(str, parts)])))

    def port_list(node, names, direction):
        return [
            {
                "id": f"{node}-{direction}-{index}",
                "nodeId": node,
                "name": name,
                "direction": direction,
                "index": index,
                "color": "#969696",
            }
            for index, name in enumerate(names)
        ]

    nodes = [
        {
            "id": ident(spec["name"]),
            "type": spec["type"],
            "name": spec["name"],
            "position": position[spec["name"]],
            "inputs": port_list(ident(spec["name"]), ports[spec["name"]][0], "input"),
            "outputs": port_list(ident(spec["name"]), ports[spec["name"]][1], "output"),
            "params": spec["params"],
        }
        for spec in model["blocks"]
    ]
    connections = [
        {
            "id": ident(*link),
            "sourceNodeId": ident(link[0]),
            "sourcePortIndex": link[1],
            "targetNodeId": ident(link[2]),
            "targetPortIndex": link[3],
        }
        for link in links
    ]
    return {
        "version": "1.0.0",
        "metadata": {
            "created": "2026-12-09T00:00:00.000Z",
            "modified": "2026-12-09T00:00:00.000Z",
            "name": model["name"],
            "description": model["text"],
        },
        "graph": {
            "nodes": nodes,
            "connections": connections,
            "annotations": [
                {
                    "id": ident("note"),
                    "position": {"x": 200, "y": 40},
                    "content": f"# {model['title']}\n\n{model['text']} "
                    "The parameters are in the code editor (E).",
                    "width": 640,
                    "height": 120,
                }
            ],
        },
        "events": [],
        "codeContext": {"code": model["code"].strip()},
        "simulationSettings": model["settings"],
        "requiredToolboxes": [FUSION_TOOLBOX],
    }


# FUEL CYCLE MODELS =====================================================================


def fuel_cycle_basic():
    """fuel_cycle_basic.ipynb"""
    decay = {"decay_constant": "decay_constant"}
    return {
        "name": "fuel-cycle-basic",
        "title": "A minimal tritium fuel cycle",
        "text": (
            "Storage, plasma, breeding blanket and tritium extraction as residence "
            "time blocks of pathsim-fusion. Inventories in kg, times in seconds."
        ),
        "code": """
HOUR = 3600.0
DAY = 24 * HOUR

fuelling_rate = 4.5e-5  # tritium injected into the plasma [kg/s]
burn_fraction = 0.02  # fraction of the injected tritium that is burnt [-]
tbr = 1.07  # tritium breeding ratio [-]
efficiency = 0.95  # extraction efficiency [-]

tau_plasma = 0.5 * HOUR
tau_blanket = 1.25 * HOUR
tau_extraction = 24 * HOUR

decay_constant = 1.78e-9  # tritium decay constant [1/s]
startup_inventory = 1.0  # tritium in the storage at the start [kg]
""",
        "settings": settings("30 * DAY", "RKCK54", "1.0", rtol="1e-6", atol="1e-10"),
        "blocks": [
            block("Fuelling", "Constant", value="fuelling_rate"),
            block("Withdrawal", "Amplifier", gain=-1.0),
            block(
                "Storage",
                "StorageAndManagement",
                initial_value="startup_inventory",
                **decay,
            ),
            block("Plasma", "Plasma", tau="tau_plasma", **decay),
            block("Burn", "Splitter", fractions="[burn_fraction, 1 - burn_fraction]"),
            block("Breeding", "Amplifier", gain="tbr"),
            block("Breeding blanket", "BreedingBlanket", tau="tau_blanket", **decay),
            block(
                "Tritium extraction",
                "TritiumExtractionSystem",
                tau="tau_extraction",
                efficiency="efficiency",
                **decay,
            ),
            block(
                "Inventories",
                "Scope",
                labels='["storage", "plasma", "blanket", "extraction"]',
            ),
        ],
        "links": [
            # storage -> plasma
            *fan("Fuelling", 0, "Plasma", "Withdrawal"),
            ("Withdrawal", 0, "Storage", 0),
            # plasma -> blanket (bred) and storage (unburnt)
            ("Plasma", "outflow", "Burn", 0),
            ("Burn", 0, "Breeding", 0),
            ("Breeding", 0, "Breeding blanket", 0),
            ("Burn", 1, "Storage", 1),
            # blanket -> extraction -> storage
            ("Breeding blanket", "outflow", "Tritium extraction", 0),
            ("Tritium extraction", "extracted", "Storage", 2),
            ("Tritium extraction", "residual", "Breeding blanket", 1),
            # recorded inventories
            ("Storage", "inventory", "Inventories", 0),
            ("Plasma", "inventory", "Inventories", 1),
            ("Breeding blanket", "inventory", "Inventories", 2),
            ("Tritium extraction", "inventory", "Inventories", 3),
        ],
    }


ARC_PARAMETERS = """
HOUR = 3600.0
DAY = 24 * HOUR

# residence times [s]
tau_bz = {tau_bz}  # breeding zone
tau_tes = {tau_tes}  # tritium extraction system
tau_fw = 1000.0  # first wall
tau_div = 1000.0  # divertor
tau_hx = 1000.0  # heat exchanger
tau_ds = {tau_ds}  # detritiation system
tau_vp = 600.0  # vacuum pump
tau_fc = {tau_fc}  # fuel cleanup
tau_iss = {tau_iss}  # isotope separation
tau_mem = 100.0  # membrane

decay_constant = {decay_constant}
loss_fraction = 1e-4  # non-radioactive loss fraction [-]

# flow fractions [-]
f_p_fw = 1e-4  # plasma exhaust to first wall
f_p_div = 1e-4  # plasma exhaust to divertor
f_hx_bz = 0.33  # heat exchanger to breeding zone
f_hx_fw = 0.33  # heat exchanger to first wall
f_hx_ds = 1e-4  # heat exchanger to detritiation
f_hx_div = 1 - f_hx_bz - f_hx_fw - f_hx_ds  # heat exchanger to divertor
f_iss_ds = 0.1  # isotope separation to detritiation
f_dir = {f_dir}  # direct internal recycling, vacuum pump to storage
eta_tes = {eta_tes}  # extraction efficiency

# plasma
burn_rate = 8.99e-7  # tritium burn rate [kg/s]
tbe = {tbe}  # tritium burn efficiency [-]
tbr = 1.067  # tritium breeding ratio [-]
pulse_period = 1800.0  # [s]
availability = {availability}  # fraction of each period with plasma [-]

startup_inventory = 1.14  # tritium in the storage at the start [kg]

# what returns from the heat exchanger goes to the blanket, first wall and divertor
returned = 1 - f_hx_ds
"""

# components of the ARC fuel cycle of Meschini 2023, in the order of the scope
ARC_COMPONENTS = [
    "Breeding zone",
    "Tritium extraction",
    "First wall",
    "Divertor",
    "Heat exchanger",
    "Detritiation",
    "Vacuum pump",
    "Fuel cleanup",
    "Isotope separation",
    "Membrane",
    "Storage",
]


def arc_cycle(plasma):
    """Blocks and links of the ARC fuel cycle, driven by the block 'plasma'."""
    decay = {"decay_constant": "decay_constant"}
    common = {"loss_fraction": "loss_fraction", **decay}
    blocks = [
        plasma,
        block("Fuelling", "Amplifier", gain="-burn_rate / tbe"),
        block("Breeding", "Amplifier", gain="tbr * burn_rate"),
        block("To first wall", "Amplifier", gain="f_p_fw * burn_rate / tbe"),
        block("To divertor", "Amplifier", gain="f_p_div * burn_rate / tbe"),
        block(
            "To vacuum pump",
            "Amplifier",
            gain="(1 - tbe - f_p_fw - f_p_div) * burn_rate / tbe",
        ),
        block("Breeding zone", "BreedingBlanket", tau="tau_bz", **common),
        block(
            "Tritium extraction",
            "TritiumExtractionSystem",
            tau="tau_tes",
            efficiency="eta_tes",
            **common,
        ),
        block("First wall", "PlasmaFacingComponent", tau="tau_fw", **decay),
        block("Divertor", "PlasmaFacingComponent", tau="tau_div", **decay),
        block(
            "Heat exchanger",
            "HeatExchangerPermeation",
            tau="tau_hx",
            permeation_fraction="f_hx_ds",
            **common,
        ),
        block(
            "Heat exchanger return",
            "Splitter",
            fractions="[f_hx_bz / returned, f_hx_fw / returned, f_hx_div / returned]",
        ),
        block("Detritiation", "DetritiationSystem", tau="tau_ds", **common),
        block(
            "Vacuum pump",
            "FusionChamberPump",
            tau="tau_vp",
            dir_fraction="f_dir",
            **common,
        ),
        block("Fuel cleanup", "TokamakExhaustProcessing", tau="tau_fc", **common),
        block(
            "Isotope separation",
            "IsotopeSeparationSystem",
            tau="tau_iss",
            waste_fraction="f_iss_ds",
            **common,
        ),
        block("Membrane", "FuelCycleComponent", tau="tau_mem", **common),
        block(
            "Storage",
            "StorageAndManagement",
            initial_value="startup_inventory",
            **decay,
        ),
    ]
    links = [
        *fan(
            plasma["name"],
            0,
            "Fuelling",
            "Breeding",
            "To first wall",
            "To divertor",
            "To vacuum pump",
        ),
        # plasma and breeding
        ("Breeding", 0, "Breeding zone", 0),
        ("To first wall", 0, "First wall", 0),
        ("To divertor", 0, "Divertor", 0),
        ("To vacuum pump", 0, "Vacuum pump", 0),
        ("Fuelling", 0, "Storage", 0),
        # outer fuel cycle
        ("Breeding zone", "outflow", "Tritium extraction", 0),
        ("Tritium extraction", "extracted", "Membrane", 0),
        ("Tritium extraction", "residual", "Heat exchanger", 0),
        ("Membrane", "outflow", "Storage", 1),
        ("Heat exchanger", "returned", "Heat exchanger return", 0),
        ("Heat exchanger return", 0, "Breeding zone", 1),
        ("Heat exchanger return", 1, "First wall", 1),
        ("Heat exchanger return", 2, "Divertor", 1),
        ("Heat exchanger", "permeated", "Detritiation", 0),
        ("First wall", "outflow", "Breeding zone", 2),
        ("Divertor", "outflow", "Breeding zone", 3),
        # inner fuel cycle
        ("Vacuum pump", "recycled", "Storage", 2),
        ("Vacuum pump", "exhaust", "Fuel cleanup", 0),
        ("Fuel cleanup", "outflow", "Isotope separation", 0),
        ("Detritiation", "outflow", "Isotope separation", 1),
        ("Isotope separation", "product", "Storage", 3),
        ("Isotope separation", "waste", "Detritiation", 1),
    ]
    return blocks, links


def fuel_cycle_arc():
    """fuel_cycle_arc.ipynb"""
    blocks, links = arc_cycle(
        block(
            "Plasma pulse",
            "PulseSource",
            amplitude=1.0,
            T="pulse_period",
            duty="availability",
        )
    )
    labels = [*ARC_COMPONENTS, "lost"]
    blocks += [
        block("Loss rate", "Adder"),
        block("Lost", "Integrator", initial_value=0.0),
        block("Inventories", "Scope", sampling_period=60.0, labels=json.dumps(labels)),
    ]
    links += [
        ("Loss rate", 0, "Lost", 0),
        ("Lost", 0, "Inventories", len(ARC_COMPONENTS)),
    ]
    for index, component in enumerate(ARC_COMPONENTS):
        links.append((component, "inventory", "Inventories", index))
        links.append((component, "loss", "Loss rate", index))
    return {
        "name": "fuel-cycle-arc",
        "title": "The ARC tritium fuel cycle",
        "text": (
            "The residence time model of the ARC fuel cycle of Meschini et al., "
            "Nucl. Fusion 63, 126005 (2023), from eleven L0 blocks. The losses of "
            "all components are summed and integrated. Inventories in kg."
        ),
        "code": ARC_PARAMETERS.format(
            tau_bz="1.25 * HOUR",
            tau_tes="24 * HOUR",
            tau_ds="1 * HOUR",
            tau_fc="1 * HOUR",
            tau_iss="3 * HOUR",
            decay_constant="1.73e-9  # tritium decay constant [1/s]",
            f_dir="0.3",
            eta_tes="0.95",
            tbe="0.02",
            availability="0.7",
        ),
        "settings": settings(
            "10 * DAY",
            "RKBS32",
            "1.0",
            rtol="1e-6",
            atol="1e-12",
            dt_max="pulse_period",
        ),
        "blocks": blocks,
        "links": links,
    }


def a9_fuel_cycle_arc_tmap8():
    """a9_fuel_cycle_arc_tmap8.ipynb"""
    blocks, links = arc_cycle(
        block(
            "Plasma",
            "StepSource",
            amplitude="[1.0, 0.0] * n_pulses",
            tau="switch_times",
        )
    )
    blocks.append(block("Inventories", "Scope", labels=json.dumps(ARC_COMPONENTS)))
    for index, component in enumerate(ARC_COMPONENTS):
        links.append((component, "inventory", "Inventories", index))
    code = ARC_PARAMETERS.format(
        tau_bz="4500.0",
        tau_tes="86400.0",
        tau_ds="3600.0",
        tau_fc="585.0",
        tau_iss="22815.0",
        decay_constant="np.log(2) / 388800000.0  # half-life of 4500 days [1/s]",
        f_dir="0.5",
        eta_tes="0.7",
        tbe="0.025",
        availability="0.75",
    )
    code += """
duration = 20 * DAY

# the plasma is switched on and off at the same instants as in TMAP8
n_pulses = int(duration // pulse_period)
on_time = availability * pulse_period

switch_times = []
for k in range(n_pulses):
    switch_times += [k * pulse_period, k * pulse_period + on_time]
"""
    return {
        "name": "a9-fuel-cycle-arc-tmap8",
        "title": "The ARC fuel cycle with the parameters of the TMAP8 benchmark",
        "text": (
            "The ARC fuel cycle of Meschini et al. (2023) with the values of the "
            "TMAP8 input file fuel_cycle_Meschini/fuel_cycle.i, over 20 days. "
            "The comparison with TMAP8 is in the notebook. Inventories in kg."
        ),
        "code": code,
        "settings": settings("duration", "RKBS32", "1.0", rtol="1e-6", atol="1e-12"),
        "blocks": blocks,
        "links": links,
    }


def a8_fuel_cycle_arc_glc():
    """a8_fuel_cycle_arc_glc.ipynb"""
    components = [
        "Breeding zone",
        "First wall",
        "Divertor",
        "Heat exchanger",
        "Vacuum pump",
        "Fuel cleanup",
        "Isotope separation",
        "Detritiation",
        "Membrane",
        "Storage",
    ]
    links = [
        *fan(
            "Plasma pulse",
            0,
            "Fuelling",
            "Breeding",
            "To first wall",
            "To divertor",
            "To vacuum pump",
        ),
        # plasma and breeding
        ("Breeding", 0, "Breeding zone", 0),
        ("To first wall", 0, "First wall", 0),
        ("To divertor", 0, "Divertor", 0),
        ("To vacuum pump", 0, "Vacuum pump", 0),
        ("Fuelling", 0, "Storage", 0),
        # bubble column
        ("Breeding zone", "outflow", "To concentration", 0),
        ("To concentration", 0, "Bubble column", "c_T_in"),
        ("Liquid flow", 0, "Bubble column", "flow_l"),
        ("Gas inlet", 0, "Bubble column", "y_T2_inlet"),
        ("Gas flow", 0, "Bubble column", "flow_g"),
        ("Bubble column", "n_T_out_gas", "Gas out", 0),
        ("Bubble column", "n_T_out_liquid", "Liquid out", 0),
        # outer fuel cycle
        ("Gas out", 0, "Membrane", 0),
        ("Membrane", "outflow", "Storage", 1),
        ("Liquid out", 0, "Heat exchanger", 0),
        ("Heat exchanger", "returned", "Breeding zone", 1),
        ("First wall", "outflow", "Breeding zone", 2),
        ("Divertor", "outflow", "Breeding zone", 3),
        # inner fuel cycle
        ("Vacuum pump", "recycled", "Storage", 2),
        ("Vacuum pump", "exhaust", "Fuel cleanup", 0),
        ("Fuel cleanup", "outflow", "Isotope separation", 0),
        ("Detritiation", "outflow", "Isotope separation", 1),
        ("Isotope separation", "product", "Storage", 3),
        ("Isotope separation", "waste", "Detritiation", 0),
        # extraction efficiency
        ("Bubble column", "eff", "Inventories", len(components)),
    ]
    for index, component in enumerate(components):
        links.append((component, "inventory", "Inventories", index))
    return {
        "name": "a8-fuel-cycle-arc-glc",
        "title": "The ARC fuel cycle with a bubble column",
        "text": (
            "The ARC fuel cycle with the tritium extraction replaced by the bubble "
            "column GasLiquidContactor, as in Delaporte-Mathurin et al. (2026, "
            "arXiv:2603.25751). The column solves a boundary value problem at each "
            "evaluation, so the ten days take minutes. Inventories in kg."
        ),
        "code": """
HOUR = 3600.0
DAY = 24 * HOUR

# residence times [s]
tau_bz = 1.25 * HOUR  # breeding zone
tau_fw = 1000.0  # first wall
tau_div = 1000.0  # divertor
tau_hx = 1000.0  # heat exchanger
tau_vp = 600.0  # vacuum pump
tau_fc = 0.3 * HOUR  # fuel cleanup
tau_iss = 3 * HOUR  # isotope separation
tau_ds = 1 * HOUR  # detritiation system
tau_mem = 100.0  # membrane

# flow fractions [-]
f_p_fw = 1e-4  # plasma exhaust to first wall
f_p_div = 1e-4  # plasma exhaust to divertor
f_iss_ds = 0.1  # isotope separation to detritiation
f_dir = 0.3  # direct internal recycling, vacuum pump to storage

# plasma
burn_rate = 9.3e-7  # tritium burn rate [kg/s]
tbe = 0.02  # tritium burn efficiency [-]
tbr = 1.05  # tritium breeding ratio [-]
pulse_period = 1800.0  # [s]
availability = 0.7  # fraction of each period with plasma [-]

startup_inventory = 1.14  # tritium in the storage at the start [kg]
bz_initial = 1e-4  # tritium in the breeding zone at the start [kg]

# bubble column
L = 3.0  # height [m]
D = 0.5  # diameter [m]
T = 623.0  # temperature [K]
P_in = 5e5  # gas inlet pressure [Pa]
flow_l = 560.0  # liquid flow [kg/s]
flow_g = 0.19  # purge gas flow [mol/s]
rho_l = 10.45e3 * (1 - 1.61e-4 * T)  # liquid density [kg/m3]
M_T = 3.01605e-3  # molar mass of tritium [kg/mol]

duration = 10 * DAY
""",
        "settings": settings("duration", "RKBS32", "0.02"),
        "blocks": [
            block(
                "Plasma pulse",
                "PulseSource",
                amplitude="burn_rate",
                T="pulse_period",
                duty="availability",
                t_rise="0.01 * pulse_period",
                t_fall="0.01 * pulse_period",
            ),
            block("Fuelling", "Amplifier", gain="-1 / tbe"),
            block("Breeding", "Amplifier", gain="tbr"),
            block("To first wall", "Amplifier", gain="f_p_fw / tbe"),
            block("To divertor", "Amplifier", gain="f_p_div / tbe"),
            block(
                "To vacuum pump",
                "Amplifier",
                gain="(1 - tbe - f_p_fw - f_p_div) / tbe",
            ),
            block(
                "Breeding zone",
                "BreedingBlanket",
                tau="tau_bz",
                initial_value="bz_initial",
            ),
            block("To concentration", "Amplifier", gain="rho_l / (M_T * flow_l)"),
            block("Liquid flow", "Constant", value="flow_l"),
            block("Gas inlet", "Constant", value=0.0),
            block("Gas flow", "Constant", value="flow_g"),
            block(
                "Bubble column",
                "GasLiquidContactor",
                BCs='"C-C"',
                T="T",
                D="D",
                L="L",
                P_in="P_in",
            ),
            block("Liquid out", "Amplifier", gain="M_T"),
            block("Gas out", "Amplifier", gain="M_T"),
            block("First wall", "PlasmaFacingComponent", tau="tau_fw"),
            block("Divertor", "PlasmaFacingComponent", tau="tau_div"),
            block(
                "Heat exchanger",
                "HeatExchangerPermeation",
                tau="tau_hx",
                permeation_fraction=0.0,
            ),
            block(
                "Vacuum pump", "FusionChamberPump", tau="tau_vp", dir_fraction="f_dir"
            ),
            block("Fuel cleanup", "TokamakExhaustProcessing", tau="tau_fc"),
            block(
                "Isotope separation",
                "IsotopeSeparationSystem",
                tau="tau_iss",
                waste_fraction="f_iss_ds",
            ),
            block("Detritiation", "DetritiationSystem", tau="tau_ds"),
            block("Membrane", "FuelCycleComponent", tau="tau_mem"),
            block("Storage", "StorageAndManagement", initial_value="startup_inventory"),
            block(
                "Inventories",
                "Scope",
                labels=json.dumps([*components, "extraction efficiency"]),
            ),
        ],
        "links": links,
    }


def a15_fuel_cycle_abdou():
    """a15_fuel_cycle_abdou.ipynb"""
    components = [
        "Breeding zone",
        "Tritium extraction",
        "First wall",
        "Divertor",
        "Heat exchanger",
        "Coolant purification",
        "Vacuum pump",
        "Fuel cleanup",
        "Isotope separation",
        "Detritiation",
        "Storage",
    ]
    decay = {"decay_constant": "decay_constant"}
    common = {"loss_fraction": "loss_fraction", **decay}
    links = [
        *fan(
            "Plasma",
            0,
            "Fuelling",
            "Breeding",
            "To first wall",
            "To divertor",
            "To vacuum pump",
        ),
        # plasma and breeding
        ("Breeding", 0, "Breeding zone", 0),
        ("To first wall", 0, "First wall", 0),
        ("To divertor", 0, "Divertor", 0),
        ("To vacuum pump", 0, "Vacuum pump", 0),
        ("Fuelling", 0, "Storage", 0),
        # outer fuel cycle
        ("Breeding zone", "outflow", "Breeding zone outflow", 0),
        ("Breeding zone outflow", 0, "Tritium extraction", 0),
        ("Breeding zone outflow", 1, "Heat exchanger", 0),
        ("Tritium extraction", "extracted", "Isotope separation", 0),
        ("Tritium extraction", "residual", "Breeding zone", 1),
        ("First wall", "outflow", "Heat exchanger", 1),
        ("Divertor", "outflow", "Heat exchanger", 2),
        ("Heat exchanger", "permeated", "Detritiation", 0),
        ("Heat exchanger", "returned", "Heat exchanger return", 0),
        ("Heat exchanger return", 0, "Coolant purification", 0),
        ("Heat exchanger return", 1, "First wall", 1),
        ("Heat exchanger return", 2, "Divertor", 1),
        ("Coolant purification", "outflow", "Purified coolant", 0),
        ("Purified coolant", 0, "Isotope separation", 1),
        ("Purified coolant", 1, "First wall", 2),
        ("Purified coolant", 2, "Divertor", 2),
        # inner fuel cycle
        ("Vacuum pump", "exhaust", "Fuel cleanup", 0),
        ("Fuel cleanup", "outflow", "Isotope separation", 2),
        ("Detritiation", "outflow", "Isotope separation", 3),
        ("Isotope separation", "product", "Storage", 1),
        ("Isotope separation", "waste", "Detritiation", 1),
    ]
    for index, component in enumerate(components):
        links.append((component, "inventory", "Inventories", index))
    return {
        "name": "a15-fuel-cycle-abdou",
        "title": "The fuel cycle of Abdou et al. (2021)",
        "text": (
            "The residence time model of Abdou et al., Nucl. Fusion 61, 013001 "
            "(2021), with the values of the TMAP8 input file "
            "fuel_cycle_Abdou/fuel_cycle_abdou_base.i, over 30 years. The run "
            "takes minutes. Inventories in kg."
        ),
        "code": """
DAY = 86400.0
YEAR = 365 * DAY

# residence times [s]
tau_bz = 1 * DAY  # breeding zone
tau_tes = 1 * DAY  # tritium extraction system
tau_fw = 1000.0  # first wall
tau_div = 1000.0  # divertor
tau_hx = 1000.0  # heat exchanger
tau_cps = 10 * DAY  # coolant purification system
tau_vp = 1.0  # vacuum pump
tau_fc = 1.0  # fuel cleanup
tau_iss = 4 * 3600.0  # isotope separation
tau_exo = 3600.0  # exhaust and water detritiation

decay_constant = np.log(2) / 388800000.0  # half-life of 4500 days [1/s]
loss_fraction = 1e-4  # non-radioactive loss fraction [-]

# flow fractions [-]
f_bz_hx = 1e-2  # breeding zone to heat exchanger, the rest to extraction
f_hx_exo = 1e-4  # heat exchanger to detritiation
f_hx_cps = 1e-2  # heat exchanger to coolant purification
f_hx_fw = 0.6  # rest of the heat exchanger outflow to first wall, the rest to divertor
f_cps_fw = 0.6  # unprocessed coolant to first wall, the rest to divertor
f_iss_exo = 0.1  # isotope separation to detritiation
f_p_fw = 1e-4  # plasma exhaust to first wall
f_p_div = 1e-4  # plasma exhaust to divertor
eta_tes = 0.95  # extraction efficiency
eta_cps = 0.95  # coolant purification efficiency

# plasma
burn_rate = 5.3125e-6  # tritium burn rate, 0.459 kg/day [kg/s]
burn_fraction = 0.0036  # [-]
fuelling_efficiency = 0.25  # [-]
tbr = 1.9247  # tritium breeding ratio [-]

startup_inventory = 225.4215  # tritium in the storage at the start [kg]
duration = 30 * YEAR

tbe = burn_fraction * fuelling_efficiency  # tritium burn efficiency [-]
fuel_rate = burn_rate / tbe  # tritium injected into the plasma [kg/s]
""",
        "settings": settings("duration", "ESDIRK43", "0.01", ftol="1e-7"),
        "blocks": [
            block("Plasma", "Constant", value=1.0),
            block("Fuelling", "Amplifier", gain="-fuel_rate"),
            block("Breeding", "Amplifier", gain="tbr * burn_rate"),
            block("To first wall", "Amplifier", gain="f_p_fw * fuel_rate"),
            block("To divertor", "Amplifier", gain="f_p_div * fuel_rate"),
            block(
                "To vacuum pump",
                "Amplifier",
                gain="(1 - tbe - f_p_fw - f_p_div) * fuel_rate",
            ),
            block("Breeding zone", "BreedingBlanket", tau="tau_bz", **decay),
            block(
                "Breeding zone outflow", "Splitter", fractions="[1 - f_bz_hx, f_bz_hx]"
            ),
            block(
                "Tritium extraction",
                "TritiumExtractionSystem",
                tau="tau_tes",
                efficiency="eta_tes",
                **common,
            ),
            block("First wall", "PlasmaFacingComponent", tau="tau_fw", **decay),
            block("Divertor", "PlasmaFacingComponent", tau="tau_div", **decay),
            block(
                "Heat exchanger",
                "HeatExchangerPermeation",
                tau="tau_hx",
                permeation_fraction="f_hx_exo",
                **common,
            ),
            block(
                "Heat exchanger return",
                "Splitter",
                fractions=(
                    "[f_hx_cps, (1 - f_hx_cps) * f_hx_fw, "
                    "(1 - f_hx_cps) * (1 - f_hx_fw)]"
                ),
            ),
            block(
                "Coolant purification", "CoolantPurification", tau="tau_cps", **common
            ),
            block(
                "Purified coolant",
                "Splitter",
                fractions=(
                    "[eta_cps, (1 - eta_cps) * f_cps_fw, "
                    "(1 - eta_cps) * (1 - f_cps_fw)]"
                ),
            ),
            block(
                "Vacuum pump",
                "FusionChamberPump",
                tau="tau_vp",
                dir_fraction=0.0,
                **common,
            ),
            block("Fuel cleanup", "TokamakExhaustProcessing", tau="tau_fc", **common),
            block(
                "Isotope separation",
                "IsotopeSeparationSystem",
                tau="tau_iss",
                waste_fraction="f_iss_exo",
                **common,
            ),
            block("Detritiation", "DetritiationSystem", tau="tau_exo", **common),
            block(
                "Storage",
                "StorageAndManagement",
                initial_value="startup_inventory",
                **decay,
            ),
            block("Inventories", "Scope", labels=json.dumps(components)),
        ],
        "links": links,
    }


# BALANCE OF PLANT MODELS ===============================================================


def plant_power_balance_l0():
    """plant_power_balance_l0.ipynb: its three runs side by side in one model."""
    cases = {"direct": "Direct coupling", "600": "Store 600 s", "3000": "Store 3000 s"}
    blocks = [
        block("Reactor", "PulsedPowerSource", P_pulse="Q_design", t_start=500.0),
        block("Pumps", "Constant", value="W_pump"),
        block("Heat energy", "Integrator"),
    ]
    links = [("Reactor", "P", "Heat energy", 0), ("Reactor", "P", "Heat", 0)]
    for index, (case, store) in enumerate(cases.items()):
        if case == "direct":
            blocks.append(block(store, "Amplifier", gain=1.0))
        else:
            # PT1(K=1, T=tau) of the notebook written as the state space it is,
            # which has a parameter for the initial value: the store starts
            # charged, in steady state at full power
            blocks.append(
                block(
                    store,
                    "StateSpace",
                    A=f"[[-1.0 / {case}.0]]",
                    B=f"[[1.0 / {case}.0]]",
                    C="[[1.0]]",
                    D="[[0.0]]",
                    initial_value="[Q_design]",
                )
            )
        blocks += [
            block(f"Cycle {case}", "Amplifier", gain="eta_cycle * eta_gen"),
            block(f"Net {case}", "Adder", operations='"+-"'),
            block(f"Net energy {case}", "Integrator"),
        ]
        links += [
            ("Reactor", "P", store, 0),
            *fan(store, 0, f"Cycle {case}", ("Heat", index + 1)),
            ("Cycle " + case, 0, f"Net {case}", 0),
            ("Pumps", 0, f"Net {case}", 1),
            *fan(
                f"Net {case}",
                0,
                f"Net energy {case}",
                ("Net electric", index),
            ),
            (f"Net energy {case}", 0, "Energy", index + 1),
        ]
    links.append(("Heat energy", 0, "Energy", 0))
    net = ["direct coupling", "store, tau = 600 s", "store, tau = 3000 s"]
    blocks += [
        block(
            "Heat",
            "Scope",
            labels=json.dumps(["heat", *(f"to cycle, {label}" for label in net)]),
        ),
        block("Net electric", "Scope", labels=json.dumps(net)),
        block(
            "Energy",
            "Scope",
            labels=json.dumps(["heat", *(f"net electric, {label}" for label in net)]),
        ),
    ]
    return {
        "name": "plant-power-balance-l0",
        "title": "Plant power balance at L0",
        "text": (
            "A pulsed ARC plant from gains, sums and lags: heat from the reactor, "
            "through an optional lossless thermal store to the power cycle, less "
            "the pumping power. The three cases of the notebook run side by side: "
            "direct coupling and a store of 600 s and 3000 s. Powers in W."
        ),
        "code": """
# ARC Rankine cycle (Colliva et al. 2024, Table 7)
Q_design = 645e6  # heat into the cycle [W]
eta_cycle = 311.8 / 645.0  # turbine power over heat [-]
eta_gen = 0.985  # generator efficiency [-]
W_pump = 10.1e6  # pumping power [W]

# five cycles of ramp-down, dwell, ramp-up and burn after a 500 s steady phase
period = 100.0 + 120.0 + 100.0 + 1800.0
duration = 500.0 + 5 * period
""",
        "settings": settings("duration", "RKCK54", "10.0"),
        "blocks": blocks,
        "links": links,
    }


def pulsed_power_source():
    """pulsed_power_source.ipynb"""
    return {
        "name": "pulsed-power-source",
        "title": "Pulse and dwell power schedule",
        "text": (
            "PulsedPowerSource with its defaults, the ARC-like cycle of Colliva "
            "(2025): a 500 s steady phase, then seven cycles of ramp-down, dwell, "
            "ramp-up and burn. An integrator gives the thermal energy delivered. "
            "Power in W, energy in J."
        ),
        "code": """
# seven cycles of 2120 s after the steady phase
duration = 500.0 + 7 * 2120.0
""",
        "settings": settings("duration", "RKCK54", "50.0"),
        "blocks": [
            block("Source", "PulsedPowerSource", t_start=500.0),
            block("Energy", "Integrator"),
            block("Thermal power", "Scope", labels='["thermal power"]'),
            block("Thermal energy", "Scope", labels='["thermal energy"]'),
        ],
        "links": [
            *fan("Source", "P", "Energy", "Thermal power"),
            ("Energy", 0, "Thermal energy", 0),
        ],
    }


def shaft_generator_load_rejection():
    """shaft_generator.ipynb, first simulation: its three inertias in one model."""
    inertias = [2.0, 4.0, 8.0]
    blocks = [
        block("Turbine power", "Constant", value="S_base"),
        block(
            "Electrical load",
            "Source",
            func="lambda t: S_base if t < 1.0 else P_house",
        ),
    ]
    links = []
    for index, H in enumerate(inertias):
        shaft = f"Shaft H{H:.0f}"
        blocks.append(block(shaft, "ShaftGenerator", H=H, S_base="S_base"))
        links += [
            ("Turbine power", 0, shaft, "P_m"),
            ("Electrical load", 0, shaft, "P_e"),
            (shaft, "f", "Frequency", index),
        ]
    blocks.append(
        block(
            "Frequency",
            "Scope",
            labels=json.dumps([f"H = {H:.0f} s" for H in inertias]),
        )
    )
    return {
        "name": "shaft-generator",
        "title": "Load rejection of a turbine-generator shaft",
        "text": (
            "ShaftGenerator at full turbine power. The electrical load falls to "
            "the house load at 1 s and the shaft accelerates, the faster the "
            "smaller its inertia constant H. Frequency in Hz."
        ),
        "code": """
S_base = 307.1e6  # machine rating [VA]
P_house = 10e6  # house load [W]
""",
        "settings": settings("2.0", "RKCK54", "0.01"),
        "blocks": blocks,
        "links": links,
    }


def shaft_generator_load_step():
    """shaft_generator.ipynb, second simulation."""
    return {
        "name": "shaft-generator-load-step",
        "title": "Load step on a damped turbine-generator shaft",
        "text": (
            "ShaftGenerator with damping. The electrical load is 5 % above the "
            "turbine power, and the speed approaches its new value with the time "
            "constant 2 H / D. Speed in per unit."
        ),
        "code": """
S_base = 307.1e6  # machine rating [VA]
H = 4.0  # inertia constant [s]
D = 1.0  # damping [-]
dP = 0.05  # load step in per unit of the rating [-]
""",
        "settings": settings("40.0", "RKCK54", "0.1"),
        "blocks": [
            block("Turbine power", "Constant", value="S_base"),
            block("Electrical load", "Constant", value="(1 + dP) * S_base"),
            block("Shaft", "ShaftGenerator", H="H", D="D", S_base="S_base"),
            block("Speed", "Scope", labels='["speed"]'),
        ],
        "links": [
            ("Turbine power", 0, "Shaft", "P_m"),
            ("Electrical load", 0, "Shaft", "P_e"),
            ("Shaft", "omega", "Speed", 0),
        ],
    }


def turbine_governor_reference_step():
    """turbine_governor.ipynb, first simulation."""
    return {
        "name": "turbine-governor",
        "title": "Load reference step of a steam turbine governor",
        "text": (
            "TurbineGovernor (TGOV1) at constant speed. The load reference steps "
            "from 70 % to 80 % of the rating at 2 s: the valve follows within a "
            "fraction of a second, the power over the reheater time constant. "
            "Power in W, valve position in per unit."
        ),
        "code": """
P_base = 307.1e6  # rating [W]
""",
        "settings": settings("30.0", "ESDIRK43", "0.01", dt_max="0.05"),
        "blocks": [
            block("Speed", "Constant", value=1.0),
            block(
                "Load reference",
                "Source",
                func="lambda t: 0.7 * P_base if t < 2.0 else 0.8 * P_base",
            ),
            block(
                "Governor", "TurbineGovernor", P_base="P_base", P_init="0.7 * P_base"
            ),
            block("Mechanical power", "Scope", labels='["mechanical power"]'),
            block("Valve", "Scope", labels='["valve"]'),
        ],
        "links": [
            ("Speed", 0, "Governor", "omega"),
            ("Load reference", 0, "Governor", "P_ref"),
            ("Governor", "P_m", "Mechanical power", 0),
            ("Governor", "valve", "Valve", 0),
        ],
    }


def turbine_governor_frequency_response():
    """turbine_governor.ipynb, second simulation."""
    return {
        "name": "turbine-governor-frequency-response",
        "title": "Primary frequency response of a steam turbine governor",
        "text": (
            "TurbineGovernor on a rotating mass. A load of 42 MW is added at 1 s: "
            "the shaft slows, and the droop opens the valve until the power "
            "matches the load at a lower speed. Speed in per unit."
        ),
        "code": """
S = 1132e6  # rating [W]
H = 4.0  # inertia constant [s]
f_0 = 60.0  # nominal frequency [Hz]
P_0 = 0.8 * S  # power before the step [W]
""",
        "settings": settings("60.0", "ESDIRK43", "0.01", dt_max="0.1"),
        "blocks": [
            block("Reference", "Constant", value="P_0"),
            block("Governor", "TurbineGovernor", R=0.05, P_base="S", P_init="P_0"),
            block("Load", "Source", func="lambda t: P_0 + (42e6 if t >= 1.0 else 0.0)"),
            block(
                "Shaft",
                "DynamicalSystem",
                func_dyn="lambda x, u, t: (u[0] - u[1]) / (2 * H * S)",
                func_alg="lambda x, u, t: 1.0 + x",
                initial_value=0.0,
            ),
            block("Frequency", "Scope", labels='["frequency"]'),
        ],
        "links": [
            ("Governor", "P_m", "Shaft", 0),
            ("Load", 0, "Shaft", 1),
            *fan("Shaft", 0, ("Governor", "omega"), "Frequency"),
            ("Reference", 0, "Governor", "P_ref"),
        ],
    }


# MEASUREMENT MODELS ====================================================================


def bubbler():
    """bubbler.ipynb"""
    vials = ["vial 1", "vial 2", "vial 3", "vial 4"]
    return {
        "name": "bubbler",
        "title": "Tritium sampling with a bubbler",
        "text": (
            "Bubbler4 samples a constant stream with soluble and insoluble tritium "
            "over 30 days. All vials are replaced every 10 days. An integrator "
            "accumulates the tritium that leaves the bubbler. The values are "
            "illustrative."
        ),
        "code": """
u_sol = 1.0  # soluble tritium flow of the sampled stream
u_insol = 0.5  # insoluble tritium flow of the sampled stream

alpha = 0.95  # conversion efficiency [-]
eta = 0.9  # vial efficiency [-]
""",
        "settings": settings("30", "SSPRK22", "0.05"),
        "blocks": [
            block("Soluble", "Constant", value="u_sol"),
            block("Insoluble", "Constant", value="u_insol"),
            block(
                "Bubbler",
                "Bubbler4",
                conversion_efficiency="alpha",
                vial_efficiency="eta",
                replacement_times="[10.0, 20.0]",
            ),
            block("Not retained", "Integrator"),
            block("Vials", "Scope", labels=json.dumps([*vials, "not retained"])),
        ],
        "links": [
            ("Soluble", 0, "Bubbler", "sample_in_soluble"),
            ("Insoluble", 0, "Bubbler", "sample_in_insoluble"),
            *[("Bubbler", f"vial{i + 1}", "Vials", i) for i in range(4)],
            ("Bubbler", "sample_out", "Not retained", 0),
            ("Not retained", 0, "Vials", 4),
        ],
    }


def ionisation_chamber():
    """ionisation_chamber.ipynb"""
    chambers = {
        "Ideal": {},
        "Limited": {"detection_efficiency": 0.8, "detection_threshold": 0.2},
        "Saturating": {"func_efficiency": "lambda c: 1 / (1 + c / c_sat)"},
    }
    labels = ["ideal", "efficiency 0.8, limit 0.2", "saturating"]
    links = []
    for index, chamber in enumerate(chambers):
        links += [
            ("Flux", 0, chamber, "flux_in"),
            ("Flow", 0, chamber, "flow_rate"),
            (chamber, "signal", "Signals", index),
        ]
    return {
        "name": "ionisation-chamber",
        "title": "Tritium detection with an ionisation chamber",
        "text": (
            "Three IonisationChamber blocks measure the same tritium release "
            "pulse: an ideal chamber, one with an efficiency of 0.8 and a "
            "detection limit, and one whose efficiency falls with the "
            "concentration. The values are illustrative."
        ),
        "code": """
# tritium release pulse, peak flux 'phi_0' at 't_0'
phi_0, t_0 = 2.0, 5.0

# concentration at which the saturating chamber reads half
c_sat = 1.5
""",
        "settings": settings("40", "SSPRK22", "0.05"),
        "blocks": [
            block(
                "Flux",
                "Source",
                func="lambda t: phi_0 * (t / t_0) * np.exp(1 - t / t_0)",
            ),
            block("Flow", "Constant", value=1.0),
            *[
                block(name, "IonisationChamber", **params)
                for name, params in chambers.items()
            ],
            block("Signals", "Scope", labels=json.dumps(labels)),
        ],
        "links": links,
    }


MODELS = [
    fuel_cycle_basic,
    fuel_cycle_arc,
    a8_fuel_cycle_arc_glc,
    a9_fuel_cycle_arc_tmap8,
    a15_fuel_cycle_abdou,
    plant_power_balance_l0,
    pulsed_power_source,
    shaft_generator_load_rejection,
    shaft_generator_load_step,
    turbine_governor_reference_step,
    turbine_governor_frequency_response,
    bubbler,
    ionisation_chamber,
]

if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    for describe in MODELS:
        model = describe()
        path = OUT / f"{model['name']}.pvm"
        path.write_text(json.dumps(build(model), indent=2) + "\n")
        print(
            f"{path.name}: {len(model['blocks'])} blocks, {len(model['links'])} links"
        )
