# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

from docutils import nodes
from sphinx import addnodes
from sphinx.transforms.post_transforms import SphinxPostTransform
from sphinx.util import docname_join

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
html_css_files = ["custom.css"]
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


# -- Section badges for links --------------------------------------------------
# Adds a small label ("Reference", "How-to", ...) inside :doc: and :ref: links,
# showing which section of the docs they lead to. Styled in _static/custom.css.
#
# Which links get a badge:
#   - links to a different section than the page they are on
#   - links within the same section, but only in ``.. seealso::`` blocks, where
#     sections are typically mixed
#   - NOT links with explicit text (:doc:`text </path>`), or links to a
#     section's landing page (its index)
#
# How it works: Sphinx first inserts a placeholder node ("pending_xref") for each
# link, and later swaps it for the real link. Anything we put inside the
# placeholder is lost in the swap, so we work around it, in this order (lower
# priority numbers run first):
#   -  5: MarkSectionLinks wraps the placeholder in an outer node that has the label
#   - 10: ReferencesResolver (built into Sphinx) swaps placeholder for real link
#   - 15: AddSectionBadges moves the label into the real link, removes wrapper

# Top-level directory in docs/ -> badge text
SECTION_BADGES = {
    "tutorials": "Tutorial",
    "how-to": "How-to",
    "reference": "Reference",
    "explanation": "Explanation",
}


def in_seealso(node):
    """True if node is anywhere inside a ``.. seealso::`` block."""
    while node is not None:
        if isinstance(node, addnodes.seealso):
            return True
        node = node.parent
    return False


class MarkSectionLinks(SphinxPostTransform):
    """Wrap the placeholder of each link needing a badge in a labeled node."""

    default_priority = 5

    def run(self, **kwargs):
        labels = self.env.get_domain("std").labels
        for node in list(self.document.findall(addnodes.pending_xref)):
            # :doc: and :ref: are in Sphinx's "std" domain; refexplicit means the
            # link has its own text
            if node.get("refdomain") != "std" or node.get("refexplicit"):
                continue

            # Find the page being linked to, e.g. "how-to/deploy"
            target = node["reftarget"]
            if node["reftype"] == "doc":
                # resolve relative or absolute targets to a full name Sphinx can use
                docname = docname_join(node["refdoc"], target)
            elif node["reftype"] == "ref" and target in labels:
                docname = labels[target][0]
            else:
                continue

            section, _, page = docname.partition("/")
            # Skip landing pages, whose titles already name the section
            if section not in SECTION_BADGES or page == "index":
                continue
            # Skip links within the same section (refdoc is the page the link is on)
            if section == node["refdoc"].split("/")[0] and not in_seealso(node):
                continue

            # section_badge is our new attribute, will be read by AddSectionBadges
            wrapper = nodes.inline(section_badge=SECTION_BADGES[section])
            node.replace_self(wrapper)
            wrapper += node

# ...in practice, Sphinx's ReferencesResolver will run at this point (priority
# 10), swapping placeholders *inside* our inline node with the actual links.
# And then:

class AddSectionBadges(SphinxPostTransform):
    """Move each wrapper's label into the real link, and remove the wrapper."""

    default_priority = 15

    def run(self, **kwargs):
        for wrapper in list(self.document.findall(nodes.inline)):
            if "section_badge" not in wrapper:
                continue
            # None if Sphinx could not resolve the link (e.g., page doesn't exist)
            link = wrapper.next_node(nodes.reference)
            if link is not None:
                link["classes"].append("has-section-badge")
                badge = nodes.inline(
                    "", wrapper["section_badge"], classes=["section-badge"]
                )
                # The no-break space keeps the badge and link on the same line
                link.insert(0, [badge, nodes.Text("\N{NO-BREAK SPACE}")])
            # Replace the wrapper with what's inside it
            wrapper.replace_self(wrapper.children)


def setup(app):
    app.add_post_transform(MarkSectionLinks)
    app.add_post_transform(AddSectionBadges)
    return {"parallel_read_safe": True, "parallel_write_safe": True}
