"""Write src/data/blocks.json: the blocks of pathsim_fusion, read from the package.

Run from the repository root after adding or changing a block:

    python docs/site/scripts/export_blocks.py
"""

import inspect
import json
import re
from pathlib import Path

from pathsim.blocks import Block

import pathsim_fusion

OUT = Path(__file__).parent.parent / "src" / "data" / "blocks.json"
PARAMETER = re.compile(r"^(\w+) : [^\n]+\n((?:    .+\n?)+)", re.MULTILINE)
PORT = re.compile(r"^(\w+)(?: \([^)]*\))? : (.+(?:\n    .+)*)", re.MULTILINE)
# ports are definition lists: the name on one line, the text indented under it
PORT_LIST = re.compile(r"^(\w+)\n((?:    .+\n?)+)", re.MULTILINE)


def ports(text):
    return [
        {"name": name, "description": one_line(body)}
        for name, body in PORT_LIST.findall(text) or PORT.findall(text)
    ]


def section(doc, name):
    match = re.search(
        rf"^{name}\n-+\n(.*?)(?=^\w[\w ]*\n-+\n|\Z)", doc, re.MULTILINE | re.DOTALL
    )
    return match.group(1) if match else ""


def one_line(text):
    return " ".join(text.replace("``", "`").split())


def describe(cls):
    doc = inspect.cleandoc(cls.__doc__ or "")
    descriptions = {
        name: one_line(text)
        for name, text in PARAMETER.findall(section(doc, "Parameters") + "\n")
    }
    parameters = []
    for name, parameter in inspect.signature(cls.__init__).parameters.items():
        if name == "self":
            continue
        default = (
            None
            if parameter.default is inspect.Parameter.empty
            else repr(parameter.default)
        )
        parameters.append(
            {
                "name": name,
                "default": default,
                "description": descriptions.get(name, ""),
            }
        )
    module = cls.__module__
    file_name = module.rsplit(".", 1)[-1]
    level = file_name[:2].upper() if re.match(r"l\d_", file_name) else None
    folder = re.search(r"\.(fc_\d\d_\w+?)\.", module + ".")
    return {
        "name": cls.__name__,
        "module": module,
        "source": "src/" + module.replace(".", "/") + ".py",
        "level": level,
        "component": folder.group(1).replace("_", "-") if folder else None,
        "summary": one_line(doc.split("\n\n")[0]),
        "parameters": parameters,
        "inputs": ports(section(doc, "Inputs")),
        "outputs": ports(section(doc, "Outputs")),
    }


blocks = {}
for name in sorted(dir(pathsim_fusion)):
    obj = getattr(pathsim_fusion, name)
    if not (inspect.isclass(obj) and issubclass(obj, Block)):
        continue
    if not obj.__module__.startswith("pathsim_fusion") or name == "GLC":
        continue
    blocks[name] = describe(obj)

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(json.dumps(blocks, indent=1) + "\n")
print(f"{len(blocks)} blocks written to {OUT}")
