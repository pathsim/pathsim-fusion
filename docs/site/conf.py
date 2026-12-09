"""Sphinx configuration of the PathSim-Fusion model documentation site.

Build locally from the repository root:

    pip install -e ".[docs]"
    sphinx-build -b html docs/site docs/site/_build/html
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent / "_ext"))

project = "PathSim-Fusion"
author = "PathSim Contributors"
copyright = "PathSim Contributors"

extensions = [
    "myst_parser",
    "sphinx_copybutton",
    "page_references",
]

myst_enable_extensions = [
    "amsmath",
    "attrs_block",
    "colon_fence",
    "dollarmath",
    "linkify",
]
# only link text that starts with a scheme, so "Water.mo" stays plain text
myst_linkify_fuzzy_links = False
myst_heading_anchors = 3

exclude_patterns = ["_build", "README.md"]
templates_path = ["_templates"]

# -- HTML ---------------------------------------------------------------------

html_theme = "pydata_sphinx_theme"
html_title = "PathSim-Fusion"
html_logo = "../source/logos/fusion_logo.png"
html_static_path = ["_static"]
html_css_files = ["custom.css"]
html_show_sourcelink = False

html_theme_options = {
    "logo": {"alt_text": "PathSim-Fusion"},
    "github_url": "https://github.com/pathsim/pathsim-fusion",
    "header_links_before_dropdown": 6,
    "navbar_align": "left",
    "navigation_depth": 2,
    "show_toc_level": 2,
    "show_prev_next": False,
    "secondary_sidebar_items": ["page-toc"],
    "footer_start": ["copyright"],
    "footer_end": [],
    "pygments_light_style": "tango",
    "pygments_dark_style": "monokai",
}

html_sidebars = {
    "index": [],
    "references": [],
}

copybutton_prompt_text = r">>> |\.\.\. "
copybutton_prompt_is_regexp = True
