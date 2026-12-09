"""Per-page bibliographies with linked inline citations.

A page lists its sources in a section called "References", one list item per
source, each starting with the label used to cite it in the text::

    ## References

    - [Humrickhouse 2015] P.W. Humrickhouse, B.J. Merrill. Vacuum permeator
      analysis ... https://doi.org/10.13182/FST14-941

Every occurrence of a label in the body of the page, for example
``[Humrickhouse 2015, eqs. 8, 9]``, becomes a link to that entry. A bracketed
citation that names no listed source raises a warning, so a build with ``-W``
fails on a citation that leads nowhere.

The ``all-references`` directive lists the entries of every page, merged.
"""

import re

from docutils import nodes
from sphinx.util import logging
from sphinx.util.docutils import SphinxDirective

logger = logging.getLogger(__name__)

SECTION_TITLE = "References"
LABEL_PREFIX = re.compile(r"^\[([^\]]+)\]\s*")
# a bracket that reads like a citation: starts with a capital, holds a year
CITATION_LIKE = re.compile(r"\[([A-Z][^\[\]]*\b(?:19|20)\d\d[a-z]?\b[^\[\]]*)\]")
DOI = re.compile(r"doi\.org/(10\.[^\s)]+)", re.IGNORECASE)
URL = re.compile(r"https?://[^\s)]+")
NO_LINK_PARENTS = (
    nodes.literal,
    nodes.literal_block,
    nodes.math,
    nodes.math_block,
    nodes.reference,
    nodes.title,
)


class all_references(nodes.General, nodes.Element):
    """Placeholder that is replaced by the merged list of entries."""


class AllReferences(SphinxDirective):
    def run(self):
        return [all_references("")]


def slug(label):
    return "ref-" + re.sub(r"[^a-z0-9]+", "-", label.lower()).strip("-")


def find_reference_section(doctree):
    for section in doctree.findall(nodes.section):
        if section.children and section[0].astext().strip() == SECTION_TITLE:
            return section
    return None


def read_entries(section):
    """Give every entry an anchor and return {label: (id, list_item)}."""
    entries = {}
    for bullet_list in section.findall(nodes.bullet_list):
        bullet_list["classes"].append("bibliography")
        for item in bullet_list.children:
            paragraph = item.next_node(nodes.paragraph)
            if paragraph is None or not isinstance(paragraph[0], nodes.Text):
                continue
            match = LABEL_PREFIX.match(paragraph[0].astext())
            if match is None:
                continue
            label = match.group(1)
            rest = paragraph[0].astext()[match.end() :]
            paragraph.replace(paragraph[0], nodes.Text(rest))
            paragraph.insert(0, nodes.inline("", label, classes=["ref-label"]))
            paragraph.insert(1, nodes.Text(" "))
            item["ids"].append(slug(label))
            entries[label] = (slug(label), item)
    return entries


def has_ancestor(node, types):
    parent = node.parent
    while parent is not None:
        if isinstance(parent, types):
            return True
        parent = parent.parent
    return False


def link_labels(doctree, entries, docname):
    """Replace every label in running text by a link to its entry."""
    labels = sorted(entries, key=len, reverse=True)
    pattern = re.compile(
        r"(?<![\w-])(" + "|".join(re.escape(label) for label in labels) + r")(?![\w-])"
    )
    for text in list(doctree.findall(nodes.Text)):
        if has_ancestor(text, NO_LINK_PARENTS):
            continue
        if isinstance(text.parent, nodes.inline) and "ref-label" in text.parent.get(
            "classes", []
        ):
            continue
        string = text.astext()

        for bracket in CITATION_LIKE.finditer(string):
            if not pattern.search(bracket.group(1)):
                logger.warning(
                    "citation %s names no entry of the References section",
                    bracket.group(0),
                    location=(docname, text.parent.line),
                    type="page_references",
                )

        pieces = []
        position = 0
        for match in pattern.finditer(string):
            label = match.group(1)
            own_entry = entries[label][1]
            if own_entry is text.parent or has_ancestor_node(text, own_entry):
                continue
            pieces.append(nodes.Text(string[position : match.start()]))
            pieces.append(
                nodes.reference(
                    "", label, refid=entries[label][0], classes=["citation-link"]
                )
            )
            position = match.end()
        if pieces:
            pieces.append(nodes.Text(string[position:]))
            text.parent.replace(text, pieces)


def has_ancestor_node(node, ancestor):
    parent = node.parent
    while parent is not None:
        if parent is ancestor:
            return True
        parent = parent.parent
    return False


def process_page(app, doctree):
    env = app.env
    docname = env.docname
    section = find_reference_section(doctree)
    if section is None:
        for text in doctree.findall(nodes.Text):
            if has_ancestor(text, NO_LINK_PARENTS):
                continue
            for bracket in CITATION_LIKE.finditer(text.astext()):
                logger.warning(
                    "citation %s on a page without a References section",
                    bracket.group(0),
                    location=(docname, text.parent.line),
                    type="page_references",
                )
        return
    entries = read_entries(section)
    if not entries:
        return
    # stored before the labels are linked, so the copies hold no local links
    env.page_references[docname] = [
        (label, anchor, item.deepcopy()) for label, (anchor, item) in entries.items()
    ]
    link_labels(doctree, entries, docname)


def entry_key(label, item):
    text = item.astext()
    doi = DOI.search(text)
    if doi:
        return "doi:" + doi.group(1).rstrip(".").lower()
    url = URL.search(text)
    if url:
        return "url:" + url.group(0).rstrip(".").lower()
    return "label:" + label.lower()


def build_all_references(app, doctree, docname):
    env = app.env
    for placeholder in list(doctree.findall(all_references)):
        merged = {}
        for page in sorted(env.page_references):
            for label, anchor, item in env.page_references[page]:
                key = entry_key(label, item)
                merged.setdefault(key, (label, item, []))[2].append((page, anchor))

        bullet_list = nodes.bullet_list(classes=["bibliography", "all-references"])
        for label, item, pages in sorted(
            merged.values(), key=lambda entry: entry[0].lower()
        ):
            entry = item.deepcopy()
            entry["ids"] = []
            cited = nodes.paragraph(classes=["cited-on"])
            cited += nodes.Text("Cited on: ")
            for index, (page, anchor) in enumerate(pages):
                if index:
                    cited += nodes.Text(", ")
                title = env.titles[page].astext()
                uri = app.builder.get_relative_uri(docname, page) + "#" + anchor
                cited += nodes.reference("", title, refuri=uri, internal=True)
            entry += cited
            bullet_list += entry
        placeholder.replace_self(bullet_list)


def init_env(app):
    if not hasattr(app.env, "page_references"):
        app.env.page_references = {}


def purge_doc(app, env, docname):
    if hasattr(env, "page_references"):
        env.page_references.pop(docname, None)


def merge_info(app, env, docnames, other):
    for docname in docnames:
        if docname in other.page_references:
            env.page_references[docname] = other.page_references[docname]


def setup(app):
    app.add_node(all_references)
    app.add_directive("all-references", AllReferences)
    app.connect("builder-inited", init_env)
    app.connect("doctree-read", process_page)
    app.connect("doctree-resolved", build_all_references)
    app.connect("env-purge-doc", purge_doc)
    app.connect("env-merge-info", merge_info)
    return {"version": "0.1", "parallel_read_safe": True, "parallel_write_safe": True}
