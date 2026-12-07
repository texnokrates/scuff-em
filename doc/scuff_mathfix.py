# Copyright (C) 2026 M. Nečada
#
# $$...$$ display-math preprocessor for the SCUFF-EM web documentation.
#
# The SCUFF-EM documentation sources use Homer Reid's style of display
# math: $$-delimited blocks spanning multiple lines, frequently embedded
# in the middle of a paragraph with prose on the following lines.
# pymdownx.arithmatex cannot handle that style (multi-line blocks inside
# mixed paragraphs are left as literal text, and single-line $$x$$ spans
# followed by prose are mangled because its single-$ inline pattern pairs
# the $$ delimiters).  The historical MathJax-2 based build used
# python-markdown-math (mdx_math), whose preprocessor rewrote $$...$$
# spans over the raw text with DOTALL non-greedy pairing; this extension
# reproduces that behavior (including the pairing quirks it produced for
# the unpaired $$ in tests/MieScattering/MieScattering.md) while leaving
# fenced code blocks untouched (no $$ occurs in any of them).
#
# The rewritten blocks become raw-HTML <div class="arithmatex">\[...\]</div>
# elements, which both split the surrounding paragraph like mdx_math's
# output did and are exactly what the self-hosted MathJax 3 (tex-svg.js)
# expects for display math.  Inline $...$ math is left for
# pymdownx.arithmatex to convert at build time.
#
# Register this extension in mkdocs.yml as "- scuff_mathfix".  MkDocs must
# be invoked with doc/ on sys.path, e.g. "python3 -m mkdocs build" run from
# the doc/ directory.

import re

from markdown.extensions import Extension
from markdown.preprocessors import Preprocessor

DISPLAY_MATH_RE = re.compile(r"\$\$(.*?)\$\$", re.DOTALL)
FENCE_RE = re.compile(r"^\s*(`{3,}|~{3,})")


class ScuffMathPreprocessor(Preprocessor):

    def run(self, lines):
        text = "\n".join(lines)

        fenced = []
        open_fence = None  # (start offset, fence character, fence length)
        offset = 0
        for line in lines:
            m = FENCE_RE.match(line)
            if m:
                marker = (m.group(1)[0], len(m.group(1)))
                if open_fence is None:
                    open_fence = (offset,) + marker
                elif (
                    marker[0] == open_fence[1]
                    and marker[1] >= open_fence[2]
                ):
                    fenced.append((open_fence[0], offset))
                    open_fence = None
            offset += len(line) + 1
        if open_fence is not None:
            fenced.append((open_fence[0], len(text)))

        def inside_fenced_region(position):
            return any(start <= position < end for start, end in fenced)

        def replace(match):
            if inside_fenced_region(match.start()):
                return match.group(0)
            return '<div class="arithmatex">\\[' + match.group(1) + "\\]</div>"

        return DISPLAY_MATH_RE.sub(replace, text).split("\n")


class ScuffMathFixExtension(Extension):

    def extendMarkdown(self, md):
        md.preprocessors.register(
            ScuffMathPreprocessor(md), "scuff_mathfix", 40
        )


def makeExtension(**kwargs):
    return ScuffMathFixExtension(**kwargs)
