"""Sphinx configuration for the MTEApy documentation (Read the Docs)."""
import os
import sys

sys.path.insert(0, os.path.abspath("../src"))

project = "MTEApy"
author = "Xavier Benedicto Molina, Miguel Ponce de Leon"
copyright = "Barcelona Supercomputing Center"

# Single source of truth for the version: pyproject.toml.
try:
    import tomllib
    with open(os.path.join(os.path.dirname(__file__), "..", "pyproject.toml"), "rb") as handle:
        release = tomllib.load(handle)["project"]["version"]
except Exception:                                    # pragma: no cover - docs build on any Python
    release = "0.2.0"
version = release

extensions = ["myst_parser", "sphinx.ext.autodoc", "sphinx.ext.napoleon", "sphinx.ext.viewcode", "sphinxarg.ext"]
myst_enable_extensions = ["colon_fence"]
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
root_doc = "index"

# `agent/` holds internal notes for coding agents, not user documentation.
exclude_patterns = ["_build", "agent", "Thumbs.db", ".DS_Store"]

# The docs are built without cobra-netgraph (not on PyPI until it is released), COBRApy solvers or networkx.
autodoc_mock_imports = ["cobra", "cobra_netgraph", "networkx", "gurobipy", "cplex", "optlang", "libsbml", "boolean"]
autodoc_member_order = "bysource"
autodoc_typehints = "description"
napoleon_numpy_docstring = True

html_theme = "furo"
html_title = f"MTEApy {release}"
html_static_path = ["_static"]
