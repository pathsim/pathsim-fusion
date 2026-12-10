########################################################################################
##
##                                  TESTS FOR
##                           the block docstrings
##
########################################################################################

# IMPORTS ==============================================================================

import inspect
import re
import unittest

from pathsim.blocks._block import Block

import pathsim_fusion

# HELPERS ==============================================================================


def documented_ports(docstring, section):
    """Names of the ports in the Inputs or Outputs section of a numpydoc docstring.

    Each port is a definition list item: its name on its own line, the
    description indented below it. The section ends at the next heading, a
    line underlined with dashes.
    """
    lines = inspect.cleandoc(docstring).split("\n") + [""]
    if section not in lines:
        return None
    names = []
    start = lines.index(section) + 2
    for line, below in zip(lines[start:], lines[start + 1 :]):
        if re.match(r"^-+$", below):
            break
        if line.strip() and not line.startswith(" "):
            names.append(line.strip())
    return names


def references(docstring):
    """Entries of the References section of a numpydoc docstring, or None.

    Each entry is a footnote that starts with ``.. [n]``, its continuation
    lines indented below it. The section ends at the next heading.
    """
    lines = inspect.cleandoc(docstring).split("\n") + [""]
    if "References" not in lines:
        return None
    entries = []
    start = lines.index("References") + 2
    for line, below in zip(lines[start:], lines[start + 1 :]):
        if re.match(r"^-+$", below):
            break
        if line.startswith(".. ["):
            entries.append(line)
        elif line.strip() and entries:
            entries[-1] += " " + line.strip()
    return entries


def blocks():
    """Name and class of every block that the package exports."""
    for name in pathsim_fusion.__all__:
        cls = getattr(pathsim_fusion, name)
        if inspect.isclass(cls) and issubclass(cls, Block):
            yield name, cls


# Blocks without a published model, their docstring states the construction
UNPUBLISHED = {"IonisationChamber"}


# TESTS ================================================================================


class TestPortDocumentation(unittest.TestCase):
    """The Inputs and Outputs sections list the ports of the block in port order."""

    def test_ports_match_labels(self):
        for name, cls in blocks():
            if not cls.__doc__:
                continue
            for section, labels in (
                ("Inputs", cls.input_port_labels),
                ("Outputs", cls.output_port_labels),
            ):
                documented = documented_ports(cls.__doc__, section)
                if documented is None or not labels:
                    continue
                with self.subTest(block=name, section=section):
                    self.assertEqual(documented, sorted(labels, key=labels.get))


class TestReferences(unittest.TestCase):
    """Every block cites the published model it implements, each reference with a link."""

    def test_every_block_has_references(self):
        for name, cls in blocks():
            doc = cls.__doc__ or ""
            if name in UNPUBLISHED or ".. deprecated::" in doc:
                continue
            with self.subTest(block=name):
                entries = references(doc)
                self.assertTrue(entries, "no References section")
                for entry in entries:
                    self.assertRegex(entry, r":doi:`|https?://", entry[:60])


if __name__ == "__main__":
    unittest.main(verbosity=2)
