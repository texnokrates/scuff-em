# Copyright (C) 2026 M. Nečada
#
# [[label]] wiki-style links for the SCUFF-EM web documentation.
#
# The SCUFF-EM documentation sources use Homer Reid's original double-bracket
# notation, e.g. [[scuff-scatter]] or [[gmsh]]. The upstream site rendered
# these with python-markdown's "wikilinks" extension, which produced links to
# dead /wiki/...-style URLs; this extension instead resolves the label
# against the reference-style link definitions that every documentation page
# includes from docs/Links.md via the markdown_include {!Links.md!} directive.
#
# Resolution is case-insensitive (Links.md defines [GMSH], pages write
# [[gmsh]]). Labels with no definition render as their plain text, so the
# link brackets never leak into the page. The emitted href is either an
# external URL or a site-absolute *.md path; in the latter case MkDocs'
# built-in link rewriting converts it to the target page's URL.
#
# Register this extension in mkdocs.yml as "- scuff_wikilinks". MkDocs must
# be invoked with doc/ on sys.path, e.g. "python3 -m mkdocs build" run from
# the doc/ directory.
#
# The pattern priority is set below the stock "link" pattern so that inline
# links whose text is bracketed, e.g. [[1]](scuff-neq.md#bibliography), are
# consumed by the stock pattern first.

from markdown.extensions import Extension
from markdown.inlinepatterns import InlineProcessor
from xml.etree.ElementTree import Element as etreeElement


class ScuffWikilinkInlineProcessor(InlineProcessor):

    def __init__(self, pattern, md):
        super().__init__(pattern, md)

    def handleMatch(self, m, data):
        label = m.group(1).strip()
        url = self.lookupURL(label)
        if url is None:
            # Undefined label: emit the bare label text, without brackets.
            return label, m.start(0), m.end(0)
        anchor = etreeElement("a", {"class": "wikilink", "href": url})
        anchor.text = label
        return anchor, m.start(0), m.end(0)

    def lookupURL(self, label):
        references = self.md.references
        for key in (label, label.lower()):
            # Reference definitions are stored as (url, title) pairs.
            if key in references:
                return references[key][0]
        return None


class ScuffWikilinksExtension(Extension):

    def extendMarkdown(self, md):
        # Priority 125: after the stock "link" pattern (130), before "autolink".
        md.inlinePatterns.register(
            ScuffWikilinkInlineProcessor(r"\[\[([^\]\[]+)\]\]", md),
            "scuff_wikilink",
            125,
        )


def makeExtension(**kwargs):
    return ScuffWikilinksExtension(**kwargs)
