"""Check the PathView model files of public/models/ against the example notebooks.

Run from the repository root, for all models or for those named:

    python docs/site/scripts/check_models.py
    python docs/site/scripts/check_models.py fuel-cycle-basic bubbler

For every .pvm file this script

1. checks the structure of the file: the fields PathView reads, unique ids,
   links that end on existing ports, no input fed twice or left open;
2. checks every node against the real block: the class is found the way
   PathView finds it, every parameter is a parameter of the class, and the
   port names and counts are those of the block;
3. checks that no block name, turned into a variable name, hides a variable
   of the code editor or another block;
4. writes the Python code PathView generates from the file (a port of
   generatePythonCode in src/lib/pyodide/pathsimRunner.ts of pathview), runs
   it, and compares what the scopes recorded with what the scopes of the
   notebook recorded. The notebook is run from its own code cells.

The whole check takes some minutes: the model with the bubble column and the
30 years of the Abdou model are slow, and each is run twice.

Not checked here: anything that needs the PathView app, such as how the
diagram is drawn or that the released package on PyPI has every block.
"""

import ast
import contextlib
import inspect
import json
import logging
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pathsim
import pathsim.blocks
import pathsim.solvers

import pathsim_fusion

ROOT = Path(__file__).parents[3]
MODELS = ROOT / "docs" / "site" / "public" / "models"
NOTEBOOKS = ROOT / "docs" / "source" / "examples"

# toolboxes before core, as PathView resolves a class name
TOOLBOXES = {"pathsim_fusion": pathsim_fusion}
try:
    import pathsim_chem

    TOOLBOXES["pathsim_chem"] = pathsim_chem
except ImportError:
    pass

SOLVERS = ["SSPRK22", "RK4", "RKBS32", "RKCK54", "BDF2", "GEAR52A", "ESDIRK43"]
SETTINGS = ["duration", "dt", "solver", "adaptive", "atol", "rtol", "ftol"]
DEFAULTS = {
    "duration": "10.0",
    "dt": "0.01",
    "dt_min": "1e-16",
    "dt_max": None,
    "atol": "1e-08",
    "rtol": "0.0001",
    "ftol": "1e-10",
}
RESERVED = {"np", "sim", "blocks", "connections", "events", "Simulation", "Connection"}


def scope(pvm_scope, run, channels, notebook_scope=0):
    """Channels of a scope of the file against the same channels of the notebook."""
    return [
        (pvm_scope, channel, run, "scope", notebook_scope, channel)
        for channel in range(channels)
    ]


# model: (notebook, tolerance, comparisons). A comparison is
# (scope of the file, channel, run of the notebook, "scope", scope, channel) or
# (scope of the file, channel, run of the notebook, "final", integrator), the
# latter for the final value of an integrator the notebook does not record.
# The tolerance is on the largest difference relative to the largest value.
# Where the file is the model of one notebook run the time steps are the same
# and so are the results. Where it holds several runs side by side the steps
# differ and the results agree within the tolerances of the solver.
CHECKS = {
    "fuel-cycle-basic": ("fuel_cycle_basic", 1e-12, scope("Inventories", 0, 4)),
    "fuel-cycle-arc": ("fuel_cycle_arc", 1e-12, scope("Inventories", 0, 12)),
    "a8-fuel-cycle-arc-glc": (
        "a8_fuel_cycle_arc_glc",
        1e-12,
        scope("Inventories", 0, 11),
    ),
    "a9-fuel-cycle-arc-tmap8": (
        "a9_fuel_cycle_arc_tmap8",
        1e-12,
        scope("Inventories", 0, 11),
    ),
    "a15-fuel-cycle-abdou": (
        "a15_fuel_cycle_abdou",
        1e-12,
        scope("Inventories", 0, 11),
    ),
    "plant-power-balance-l0": (
        "plant_power_balance_l0",
        1e-3,
        [
            ("Heat", 0, 0, "scope", 0, 0),
            ("Energy", 0, 0, "final", 0),
            *[("Heat", run + 1, run, "scope", 0, 1) for run in range(3)],
            *[("Net electric", run, run, "scope", 0, 2) for run in range(3)],
            *[("Energy", run + 1, run, "final", 1) for run in range(3)],
        ],
    ),
    "pulsed-power-source": (
        "pulsed_power_source",
        1e-12,
        [("Thermal power", 0, 0, "scope", 0, 0), ("Thermal energy", 0, 0, "final", 0)],
    ),
    "shaft-generator": (
        "shaft_generator",
        1e-6,
        [("Frequency", run, run, "scope", 0, 0) for run in range(3)],
    ),
    "shaft-generator-load-step": ("shaft_generator", 1e-12, scope("Speed", 3, 1)),
    "turbine-governor": (
        "turbine_governor",
        1e-12,
        [
            ("Mechanical power", 0, 0, "scope", 0, 0),
            ("Valve", 0, 0, "scope", 0, 1),
        ],
    ),
    "turbine-governor-frequency-response": (
        "turbine_governor",
        1e-12,
        scope("Frequency", 1, 1),
    ),
    "bubbler": ("bubbler", 1e-12, scope("Vials", 0, 5)),
    "ionisation-chamber": ("ionisation_chamber", 1e-12, scope("Signals", 0, 3)),
}


class Failure(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Failure(message)


# PATHVIEW CODE GENERATION ==============================================================


def sanitize_name(name):
    """sanitizeName of pathview, src/lib/pyodide/codeBuilder.ts"""
    kept = "".join(
        "_" if char == " " else char
        for char in name
        if (char.isascii() and char.isalnum()) or char in "_ "
    )
    if kept and kept[0].isdigit():
        kept = "n_" + kept
    return kept.lower()


def find_class(kind):
    """Class and import path of a node type, as PathView registers them.

    A toolbox block is one defined inside the toolbox, reachable from its top
    level. Blocks a toolbox re-exports from elsewhere are not registered.
    """
    for path, module in TOOLBOXES.items():
        cls = getattr(module, kind, None)
        if inspect.isclass(cls) and cls.__module__.startswith(path):
            return cls, path
    cls = getattr(pathsim.blocks, kind, None)
    require(inspect.isclass(cls), f"no block class named {kind}")
    return cls, "pathsim.blocks"


def setting(settings, key):
    value = settings.get(key)
    return DEFAULTS[key] if value in ("", None) else value


def generate_python(pvm):
    """The code PathView runs for a file, and the variable name of every node.

    Follows generatePythonCode: imports, code context, blocks, connections by
    port key or index, simulation, run. Parameters are pasted verbatim.
    """
    nodes, settings = pvm["graph"]["nodes"], pvm["simulationSettings"]
    require(not pvm.get("events"), "events are not handled by this check")
    for node in nodes:
        require(
            node["type"] not in ("Subsystem", "Interface", "BusCreator", "BusSelector"),
            "subsystems and buses are not handled by this check",
        )

    imports = {}
    for node in nodes:
        cls, path = find_class(node["type"])
        imports.setdefault(path, set()).add(cls.__name__)

    lines = ["import numpy as np", "from pathsim import Simulation, Connection"]
    for path, classes in imports.items():
        lines.append(f"from {path} import {', '.join(sorted(classes))}")
    if "pathsim.blocks" not in imports:
        lines.append("from pathsim.blocks import *")
    lines.append(f"from pathsim.solvers import {settings['solver']}")
    lines += ["", pvm["codeContext"]["code"].strip(), ""]

    variables = {}
    for index, node in enumerate(nodes):
        cls, _ = find_class(node["type"])
        name = sanitize_name(node["name"])
        if not name or name in variables.values():
            name = f"block_{index}"
        variables[node["id"]] = name
        valid = cls.info()["parameters"]
        params = ", ".join(
            f"{key}={value}"
            for key, value in node["params"].items()
            if value not in (None, "") and not key.startswith("_") and key in valid
        )
        lines.append(f"{name} = {cls.__name__}({params})")
    lines += ["", f"blocks = [{', '.join(variables.values())}]", ""]

    by_id = {node["id"]: node for node in nodes}

    def reference(node_id, direction, index):
        port = by_id[node_id][direction][index]
        return f"{variables[node_id]}[{json.dumps(port.get('key', index))}]"

    connections = []
    for index, link in enumerate(pvm["graph"]["connections"]):
        source = reference(link["sourceNodeId"], "outputs", link["sourcePortIndex"])
        target = reference(link["targetNodeId"], "inputs", link["targetPortIndex"])
        lines.append(f"conn_{index} = Connection({source}, {target})")
        connections.append(f"conn_{index}")
    lines += ["", f"connections = [{', '.join(connections)}]", ""]

    lines += [
        "sim = Simulation(",
        "    blocks,",
        "    connections,",
        f"    Solver={settings['solver']},",
        f"    dt={setting(settings, 'dt')},",
        f"    dt_min={setting(settings, 'dt_min')},",
    ]
    if setting(settings, "dt_max"):
        lines.append(f"    dt_max={setting(settings, 'dt_max')},")
    lines += [
        f"    tolerance_lte_rel={setting(settings, 'rtol')},",
        f"    tolerance_lte_abs={setting(settings, 'atol')},",
        f"    tolerance_fpi={setting(settings, 'ftol')},",
        ")",
        "",
        f"sim.run(duration={setting(settings, 'duration')}, reset=True)",
    ]
    return "\n".join(lines), variables


# CHECKS ON THE FILE ====================================================================


def check_structure(pvm):
    for key in ("version", "metadata", "graph", "codeContext", "simulationSettings"):
        require(key in pvm, f"the file has no '{key}'")
    require(pvm["version"] == "1.0.0", "the file version is not 1.0.0")
    for key in ("created", "modified", "name"):
        require(key in pvm["metadata"], f"metadata has no '{key}'")
    settings = pvm["simulationSettings"]
    for key in SETTINGS:
        require(settings.get(key) not in ("", None), f"no setting '{key}'")
    require(settings["solver"] in SOLVERS, f"PathView has no {settings['solver']}")

    nodes, links = pvm["graph"]["nodes"], pvm["graph"]["connections"]
    ids = [node["id"] for node in nodes] + [link["id"] for link in links]
    require(len(set(ids)) == len(ids), "an id is used twice")
    names = [node["name"] for node in nodes]
    require(len(set(names)) == len(names), "two nodes have the same name")

    by_id = {node["id"]: node for node in nodes}
    for node in nodes:
        for key in ("id", "type", "name", "position", "inputs", "outputs", "params"):
            require(key in node, f"node {node.get('name')} has no '{key}'")
        for direction, key in (("input", "inputs"), ("output", "outputs")):
            for index, port in enumerate(node[key]):
                expected = {
                    "id": f"{node['id']}-{direction}-{index}",
                    "nodeId": node["id"],
                    "direction": direction,
                    "index": index,
                }
                for field, value in expected.items():
                    require(
                        port.get(field) == value,
                        f"port {index} of {node['name']}: '{field}' is wrong",
                    )
                require(port.get("name"), f"a port of {node['name']} has no name")

    fed = set()
    for link in links:
        source, target = (
            by_id.get(link["sourceNodeId"]),
            by_id.get(link["targetNodeId"]),
        )
        require(source and target, "a link ends on a node that does not exist")
        require(
            0 <= link["sourcePortIndex"] < len(source["outputs"]),
            f"a link leaves a port {source['name']} lacks",
        )
        require(
            0 <= link["targetPortIndex"] < len(target["inputs"]),
            f"a link enters a port {target['name']} lacks",
        )
        end = (target["id"], link["targetPortIndex"])
        require(end not in fed, f"an input of {target['name']} is fed twice")
        fed.add(end)
    for node in nodes:
        for index in range(len(node["inputs"])):
            require((node["id"], index) in fed, f"an input of {node['name']} is open")

    # positions: no two nodes overlap (80 px wide, 20 px per port, name below)
    boxes = []
    for node in nodes:
        height = 20 * max(2, len(node["inputs"]), len(node["outputs"])) + 20
        x, y = node["position"]["x"], node["position"]["y"]
        for other, ox, oy, other_height in boxes:
            require(
                abs(x - ox) >= 100 or abs(y - oy) >= (height + other_height) / 2,
                f"{node['name']} and {other} overlap on the canvas",
            )
        boxes.append((node["name"], x, y, height))


def check_names(pvm, variables):
    """A block variable must not hide a code editor variable, or the reverse."""
    tree = ast.parse(pvm["codeContext"]["code"])
    defined = {
        node.id
        for node in ast.walk(tree)
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store)
    }
    defined |= {
        node.name
        for node in ast.walk(tree)
        if isinstance(node, (ast.FunctionDef, ast.ClassDef))
    }
    classes = {node["type"] for node in pvm["graph"]["nodes"]}
    clash = defined & (set(variables.values()) | RESERVED | classes)
    require(not clash, f"code editor names clash with generated names: {clash}")
    for node in pvm["graph"]["nodes"]:
        name = variables[node["id"]]
        require(
            name == sanitize_name(node["name"]) and name not in RESERVED,
            f"node {node['name']} does not get a variable name of its own",
        )


def check_blocks(pvm, variables, namespace):
    """Parameters and ports of every node against the block that was built."""
    for node in pvm["graph"]["nodes"]:
        cls, _ = find_class(node["type"])
        block = namespace[variables[node["id"]]]
        unknown = set(node["params"]) - set(cls.info()["parameters"])
        require(not unknown, f"{node['name']}: {cls.__name__} has no {unknown}")

        for key, labels, register in (
            ("inputs", cls.input_port_labels, block.inputs),
            ("outputs", cls.output_port_labels, block.outputs),
        ):
            names = [port["name"] for port in node[key]]
            if labels is not None:
                # fixed ports: the names are the labels, in the order of the block
                expected = sorted(labels, key=labels.get)
                require(
                    names == expected,
                    f"{node['name']}: {key} {names}, the block has {expected}",
                )
            else:
                # variable ports: as many as the block has after the run
                require(
                    len(names) == len(register),
                    f"{node['name']}: {len(names)} {key}, "
                    f"the block has {len(register)}",
                )
        if cls.__name__ == "Scope":
            names = [port["name"] for port in node["inputs"]]
            require(names == list(block.labels), f"{node['name']}: labels differ")
        # labels a block gives its variable ports itself (Splitter)
        labels = block.output_port_labels
        if cls.output_port_labels is None and labels:
            require(
                len(labels) == len(node["outputs"]),
                f"{node['name']}: {len(node['outputs'])} outputs, "
                f"the block has {len(labels)}",
            )


# NOTEBOOK ==============================================================================


def run_notebook(name):
    """Run the code cells of a notebook up to its last simulation.

    Returns one entry per call of Simulation.run: the recordings of the scopes
    and the final output of the integrators, in the order of the block list.
    The cells after the last run are plots and comparisons with reference data
    fetched from the internet, which are not part of the model.
    """
    cells = [
        "".join(cell["source"])
        for cell in json.loads((NOTEBOOKS / f"{name}.ipynb").read_text())["cells"]
        if cell["cell_type"] == "code"
    ]
    last = max(index for index, cell in enumerate(cells) if ".run(" in cell)

    runs = []
    original = pathsim.Simulation.run

    def run(self, *args, **kwargs):
        result = original(self, *args, **kwargs)
        runs.append(
            {
                "scope": [
                    block.read()
                    for block in self.blocks
                    if isinstance(block, pathsim.blocks.Scope)
                ],
                "final": [
                    float(block.outputs[0])
                    for block in self.blocks
                    if isinstance(block, pathsim.blocks.Integrator)
                ],
            }
        )
        return result

    pathsim.Simulation.run = run
    directory = os.getcwd()
    os.chdir(NOTEBOOKS)
    try:
        namespace = {}
        with contextlib.redirect_stdout(None):
            for cell in cells[: last + 1]:
                exec(cell, namespace)  # noqa: S102, the notebooks of this repository
    finally:
        os.chdir(directory)
        pathsim.Simulation.run = original
    return runs


# COMPARISON ============================================================================


def compare(pvm, namespace, variables, runs, comparisons, tolerance):
    by_name = {node["name"]: node for node in pvm["graph"]["nodes"]}
    covered, worst, same_steps = set(), 0.0, True
    for pvm_scope, channel, run, kind, *where in comparisons:
        time, data = namespace[variables[by_name[pvm_scope]["id"]]].read()
        covered.add((pvm_scope, channel))
        if kind == "final":
            ours, reference = data[channel][-1], runs[run]["final"][where[0]]
            difference = abs(ours - reference) / abs(reference)
        else:
            notebook_time, notebook_data = runs[run]["scope"][where[0]]
            reference = notebook_data[where[1]]
            if len(time) == len(notebook_time) and np.allclose(time, notebook_time):
                ours = data[channel]
            else:
                same_steps = False
                ours = np.interp(notebook_time, time, data[channel])
            difference = np.max(np.abs(ours - reference)) / np.max(np.abs(reference))
        require(
            difference <= tolerance,
            f"{pvm_scope}[{channel}] differs from the notebook by {difference:.1e}",
        )
        worst = max(worst, difference)

    # every channel of every scope of the file is compared with something
    for node in pvm["graph"]["nodes"]:
        if node["type"] == "Scope":
            for channel in range(len(node["inputs"])):
                require(
                    (node["name"], channel) in covered,
                    f"{node['name']}[{channel}] is not compared with the notebook",
                )
    return len(comparisons), worst, same_steps


def check(name, notebook_runs):
    notebook, tolerance, comparisons = CHECKS[name]
    pvm = json.loads((MODELS / f"{name}.pvm").read_text())
    require(pvm["metadata"]["name"] == name, "the name in the file differs")

    check_structure(pvm)
    code, variables = generate_python(pvm)
    check_names(pvm, variables)

    namespace = {}
    exec(code, namespace)  # noqa: S102, code written from a file of this repository
    check_blocks(pvm, variables, namespace)

    if notebook not in notebook_runs:
        notebook_runs[notebook] = run_notebook(notebook)
    count, worst, same_steps = compare(
        pvm, namespace, variables, notebook_runs[notebook], comparisons, tolerance
    )
    nodes, links = pvm["graph"]["nodes"], pvm["graph"]["connections"]
    steps = "same time steps" if same_steps else "own time steps, interpolated"
    return (
        f"{len(nodes)} blocks, {len(links)} links, {count} signals compared with "
        f"{notebook}.ipynb, largest difference {worst:.1e} ({steps})"
    )


if __name__ == "__main__":
    logging.disable(logging.CRITICAL)
    found = sorted(path.stem for path in MODELS.glob("*.pvm"))
    unlisted = set(found) ^ set(CHECKS)
    if unlisted:
        sys.exit(f"models without a check, or checks without a model: {unlisted}")

    notebook_runs, failed = {}, []
    for name in sys.argv[1:] or found:
        try:
            print(f"ok    {name}: {check(name, notebook_runs)}", flush=True)
        except Failure as failure:
            failed.append(name)
            print(f"FAIL  {name}: {failure}", flush=True)
    sys.exit(1 if failed else 0)
