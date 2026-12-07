# Notes on SCUFF-EM documentation system

The SCUFF-EM documentation consists of a bunch of individual files written
in plain-text format, which are interpreted as 'markdown' language to
produce HTML syntax for the web-based documentation. To contribute to the
documentation you do not need to know anything about markdown or HTML:
just edit the plain-text files under `docs/` and rebuild (below).

There are two documentation builds, both driven by CMake and consuming the
same markdown sources in `doc/docs/`:

- **Web documentation** (target `webdocs`): the material-themed MkDocs site
  published at https://scuff-em.necada.org -- the successor of the original
  homerreid.github.io/scuff-em-documentation site.
- **API documentation** (target `docs`): Doxygen-generated HTML combining
  the API reference extracted from the library headers with the markdown
  documentation tree.
- **Technical memos** (target `memos`): the 21 LaTeX memos in
  `doc/docs/tex`, rebuilt in place via latexmk (rendered PDFs are tracked
  in git and shipped in both HTML outputs).

## Building the web documentation (MkDocs)

One-time setup (Debian package names; on other systems, the equivalent
pip packages are `mkdocs-material` and `markdown-include`):

```bash
% sudo apt install mkdocs mkdocs-material python3-markdown-include
```

Build and serve locally:

```bash
% cd doc
% python3 -m mkdocs serve     # live preview at http://127.0.0.1:8000
```

or via CMake, which builds the site into `build/doc/site/`:

```bash
% cmake -B build && cmake --build build --target webdocs
```

Deploy by uploading the contents of `build/doc/site/` (e.g. via rsync) to
the web server hosting https://scuff-em.necada.org. The site is fully
self-contained: no Google Analytics, Disqus, Google Fonts, or other
third-party services; MathJax is self-hosted under
`doc/docs/javascripts/mathjax/` (Apache-2.0, see the LICENSE file there).

Note the `python3 -m` invocation: the local markdown extensions
`scuff_mathfix.py` and `scuff_wikilinks.py` live in `doc/` and are found
via the module path that `-m` provides. The `mkdocs.yml` config controls
the site; page navigation is defined in its `nav:` section.

Non-obvious mechanics:

- The header shows a small `branch @ commit` badge for the source tree
  the documentation was built from; `doc/docs_hooks.py` collects it at
  build time and `doc/theme_overrides/partials/header.html` renders it.

- Most pages begin (conceptually) with the `{!Links.md!}` include, which
  defines the wiki-style link labels used throughout: `[text][label]`
  reference links and Homer Reid's `[[label]]` notation. The `[[label]]`
  form is converted by the `scuff_wikilinks` extension, which resolves
  labels case-insensitively against those definitions; undefined labels
  render as plain text. Internal definitions use paths relative to the
  docs root (`/applications/...md`); MkDocs rewrites them to page URLs
  because `validation.links.absolute_links: relative_to_docs` is set.
- Display math uses `$$...$$`, converted by the `scuff_mathfix`
  preprocessor (multi-line `$$` blocks inside mixed paragraphs are beyond
  what pymdownx.arithmatex handles); inline `$...$` math is converted by
  pymdownx.arithmatex at build time. Rendering at runtime is done by
  self-hosted MathJax 3 (`tex-svg.js`, no external font files needed).

## Building the API documentation and memos (CMake)

```bash
% cmake -B build && cmake --build build --target docs
```

produces the full HTML documentation -- the API reference extracted
from the library headers together with the markdown pages in
`doc/docs` -- in `build/doc/html/index.html`, with the technical-memo
PDFs copied alongside under `build/doc/html/tex/`. The

```bash
% cmake --build build --target memos
```

target rebuilds the LaTeX memos in `doc/docs/tex` in place via
latexmk. Both targets are enabled automatically when Doxygen and
latexmk are found; the `SCUFF_BUILD_DOCS`, `SCUFF_BUILD_MEMOS` and
`SCUFF_BUILD_WEBDOCS` CMake options control them explicitly.

The markdown sources in `doc/docs` are shared between the Doxygen
build and the MkDocs web documentation: the small input filter
`doc/doxygen/md-filter.py` translates the few mkdocs-specific
constructs (wikilinks, `{!...!}` include directives) when Doxygen
processes the files.

## Historical notes (original 2015 mkdocs setup)

The original web site (homerreid.github.io/scuff-em-documentation) was
built with mkdocs 0.x and a vendored copy of the old "material" theme,
which the repository carried under `doc/scuff-em-mkdocs-theme/`; it was
rendered by a separate `gh-pages`-style repository
(homerreid/scuff-em-documentation) because GitHub Pages requires the
built files at the repository root. That setup is obsolete: this fork
builds the site directly with current MkDocs as described above.
