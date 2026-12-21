# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = "lcdb-wf"
copyright = "2025, Ryan Dale"
author = "Ryan Dale"
release = "2.0"

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = []

templates_path = ["_templates"]
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "env-docs", "__pycache__"]


# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = "shibuya"
html_static_path = ["_static"]
master_doc = "index"

html_theme_options = {
    "globaltoc_expand_depth": 1,
    "toctree_titles_only": False,
    "accent_color": "gold",
    "nav_links": [
        {
            "title": "Tutorials",
            "url": "tutorials/index",
        },
        {
            "title": "How To...",
            "url": "how-to/index",
        },
        {
            "title": "Reference",
            "url": "reference/index",
        },
        {
            "title": "Explanation",
            "url": "explanation/index",
        },
    ],
}
