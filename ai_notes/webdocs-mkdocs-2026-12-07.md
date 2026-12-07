# Web documentation: MkDocs rebuild for scuff-em.necada.org (2026-12-07)

## Summary

The historical mkdocs-0.x web-documentation build (`doc/mkdocs.yml`,
vendored material-2.x theme, `google_analytics` + `disqus` config,
MathJax 2 from the retired `cdn.mathjax.org`) was rebuilt on current
tooling so the fork's documentation can be published at
https://scuff-em.necada.org with **zero third-party services** (no
analytics, comments, Google Fonts, or CDN scripts).

Toolchain: mkdocs 1.6.1 + mkdocs-material 9.6.4 (Debian 13 apt packages)
plus `python3-markdown-include` (apt; installed here via
`pip install --user --break-system-packages markdown-include` because
sudo needs a password). CMake target `webdocs` (in
`cmake/ScuffDocs.cmake`, option `SCUFF_BUILD_WEBDOCS`, feature-summary
line `MkDocs webdocs:`) runs `python3 -m mkdocs build` with cwd `doc/`
into `build/doc/site/`; deploy = rsync that directory.

## Design decisions

- **`[[label]]` wikilinks** (50 files, ~550 uses): the python-markdown
  `wikilinks` extension the old config used produced broken links
  upstream (its `build_url` targets don't exist; the live
  scuff-em-documentation site's `[scuff-em]` links 404) and modern
  python-markdown no longer resolves `[[x]]` through reference
  definitions (verified empirically). New local extension
  `doc/scuff_wikilinks.py` converts `[[label]]` to
  `<a class="wikilink" href="...">` by looking the label up
  case-insensitively in `md.references` (i.e. the `{!Links.md!}`
  definitions); undefined labels render as bare text. Priority 125 =
  below the stock `link` pattern so citations written
  `[[1]](scuff-neq.md#bibliography)` are consumed by the stock pattern
  first. The `.md` hrefs it emits (and all `/docs-root/path.md` links)
  are rewritten by MkDocs thanks to `validation.links.absolute_links:
  relative_to_docs` in mkdocs.yml — without that key mkdocs 1.6 leaves
  absolute links as-is (INFO "left as is").
- **Display math `$$...$$`** (18 files, Homer-style multi-line blocks in
  mixed paragraphs): pymdownx.arithmatex cannot convert these (literal
  output; and single-line `$$x$$` + trailing prose gets mangled by its
  single-`$` pattern pairing the `$$` delimiters). New local extension
  `doc/scuff_mathfix.py` is a fence-aware preprocessor with DOTALL
  non-greedy pairing, exactly like the old python-markdown-math
  (mdx_math) pipeline — chosen deliberately so even the malformed
  `$$` in tests/MieScattering/MieScattering.md pairs identically to the
  historical site. Inline `$...$` stays with arithmatex (generic mode).
- **MathJax 3.2.2 self-hosted**: `doc/docs/javascripts/mathjax/tex-svg.js`
  (~2.1 MB, committed with the Apache-2.0 LICENSE) + new
  `doc/docs/javascripts/mathjaxconfig.js` (AMS tags, `\RR`/`\bold`
  macros mirroring the old mathjaxhelper.js). `tex-svg.js` chosen over
  `tex-chtml.js` because the CHTML build fetches woff fonts from
  `output/chtml/fonts/woff-v2/` relative paths (not embedded) — SVG has
  no font files at all. `font: false` in the theme (system fonts; the
  old site pulled Google Fonts).
- **Theme**: material 9 from pip-level config (no `custom_dir`; the old
  vendored theme directory `doc/scuff-em-mkdocs-theme/` was deleted —
  it was material-2.x-era templates, incompatible with 9.x, and
  `mkdocs.yml`'s `custom_dir` pointed at a nonexistent directory
  anyway). Old `feature: tabs` → `features: [navigation.tabs,
  navigation.top]`, palette indigo/indigo kept, logo
  `reference/scuffEMLogo.png` (exists under docs/), `extra_css:
  css/scuff-em.css` kept (its old-theme selectors are largely inert
  under material 9; pruning is future work if wanted).
- **Site metadata**: `site_url: https://scuff-em.necada.org/`,
  `repo_url` = texnokrates/scuff-em (user decision: fork, not upstream;
  `Links.md`'s `[GitHub]` def retargeted likewise), edit_uri
  `edit/oc/doc/docs/`. mkdocs.yml requires `python3 -m mkdocs` run from
  `doc/` so the two local extensions are importable (documented in
  doc/README.md and in the CMake target command).

## Content fixes made en route

- `doc/docs/Links.md`: added missing definitions — `[scuff-em]` (271
  uses, was undefined!), `gmsh` (90 uses; `[GMSH]` def existed with the
  stale geuz.org URL → https://gmsh.info), python/bash/julia/scipy/
  mathematica/GDB/libMatProp; retargeted dangling defs (`IncFieldsAPI` →
  `/API/MainFlow.md`, `AncillaryAPI` → `/API/UtilityAPI.md`,
  `scuffEMLogo` → `/reference/scuffEMLogo.png`).
- Link typos: `applications/scuff-spectrum/scuff-spectrum.md` defs had
  `...scuff-spectrum/#Anchor` (page-URL-not-.md) and `...md/#Anchor`
  (slash before hash); `index.md` linked
  `/examples/MicrostripDevices/MicrostripDevices` without `.md`.
- Broken symlinks: `doc/docs/applications/scuff-spectrum/Sphere_4107.msh`
  pointed into Homer's private machine and is referenced by nothing
  (deleted); `doc/docs/tests/FresnelScattering/Fresnel.Checklist` also
  pointed at Homer's machine — repointed relatively to
  `tests/Fresnel/Fresnel.Checklist` (linked from tests/Overview.md and
  FresnelScattering.md, so it ships in the site).
- Nav: `pages:` → `nav:`; stale `examples/index.md` entry →
  `examples/examples.md`; added
  `examples/UnexplodedOrdnance/UnexplodedOrdnance.md`. Deliberately NOT
  added: `examples/PECScreens.md` (stale duplicate of SiliconBeams under
  a misleading name), `scuff-scatter/scuffScatter{Options,Examples,Files}.md`
  + `index.md` (legacy duplicates of the integrated scuff-scatter.md),
  `scuff-static/index.md` (SSI-era relic). `exclude_docs` drops tex
  build artifacts; `not_in_nav` hides the include-only helpers.

## Verification

- `mkdocs build` exit 0; 111 WARNINGs, all pre-existing content rot
  (dead relative images/data files, missing anchors, old .shtml
  references) — same class as upstream; surfaced but not mass-fixed
  (minimal churn). Doxygen `docs` target unaffected (md-filter.py and
  markdown syntax unchanged; verified via throwaway build dir with
  SCUFF_BUILD_MEMOS=OFF).
- Output greps: no google-analytics/disqus/fonts.googleapis/cdn.mathjax/
  cdnjs strings anywhere in the built site; zero unrewritten
  `href="/....md"` links; MathJax referenced on 72 pages; one literal
  `$$` remains in MieScattering (the unpaired one, same as upstream).
- Browser-verified (served locally): home page (material tabs, logo,
  search box, repo link), reference/Geometries (small-caps wikilinks,
  7/7 inline equations rendered as MathJax SVG), scuff-neq (display
  equations incl. the previously-literal multi-line blocks, 71
  mjx-containers), wikilink hrefs resolve to real page URLs, search
  Enter-navigates to the top-matched page. Search result *rendering* in
  the dropdown didn't display under browser automation (index + worker
  load fine, Enter navigation works) — worth a human eyeball after
  deploy.

## Git version badge in the header (added later on 2026-12-07)

The header strip shows a small `branch @ shortsha` badge (e.g.
`oc @ caf6ea5`, with `*` appended when the tree has uncommitted
changes) linking to the commit on GitHub; the tooltip carries the full
SHA, the commit date, and the dirty note.  Implementation:

- `doc/docs_hooks.py` — mkdocs hook (`hooks: [docs_hooks.py]`),
  `on_config` shells out to git (cwd = doc/, timeouts, failure-tolerant)
  and sets `config.extra.scuff_git = None` on any failure, so builds
  outside a repo (tarballs) simply omit the badge.  Runs on every
  build, including `mkdocs serve` reloads; no CMake changes needed.
- `doc/theme_overrides/partials/header.html` — override of material
  9.6.4's `partials/header.html` (upstream has no `{% block %}` hooks,
  so it's a verbatim copy with a marked insertion after the title
  block; re-derive if the theme version changes).  Wired via
  `theme.custom_dir: theme_overrides`.
- Badge CSS appended to `doc/docs/css/scuff-em.css` (currentColor-based
  so it follows the primary palette; hidden below material's 76.1875em
  breakpoint like the repo widget).

## Upstream-reference sweep (2026-12-07, following 494cef7d)

After the user's `494cef7d` (fork info in root READMEs), all doc/docs
markdown was swept for references to the stale upstream (HomerReid repo,
homerreid.com, homerreid.dyndns.org, travis-ci).  Categories and
dispositions:

- **Repo/CI links** → texnokrates/scuff-em: all 41 CodeFileLinks.md
  source-file links (`.../tree/mastersrc` → `tree/mmn_master`, the
  fork's GitHub default branch), Installing.md clone commands + CI
  badge + `[GitHub]`/`[Issues]` defs, tests/Overview.md (dead Travis
  CI paragraph rewritten to GitHub Actions; autotools-era `% make
  check` → `ctest --test-dir build`), HighLevelInterface issues link,
  TopLevel.md bibtex note URL.
- **Dead homerreid.com / dyndns pages** ("earlier version" stubs in
  scuff-caspol, scuff-transmission, CubeTorus, scuff-cas3D, scuff-rf,
  NanostructureCasimirPolder, ThinFilm, YagiUda) → the *archived*
  upstream docs at homerreid.github.io/scuff-em-documentation (verified
  live, labeled "archived upstream ... unmaintained since 2018").
  The cas3D `[CubeTorus]` def now points at our own
  /examples/CubeTorus.md instead.
- **Content that exists in this repo**: `[lsInnards]` PDF links →
  /tex/lsInnards.pdf.
- **Old-site relative `.shtml` links** in API pages → in-fork pages:
  scuffEMGeometries→/reference/Geometries.md, MatrixVector→
  /API/UtilityAPI.md#MatrixVector (two spots), IncidentFields ref,
  scuffEMMaterials/scuffEMInstallation in scuffScatterExamples.
- **Content that exists nowhere** (the old homerreid.com-only pages):
  python-interface link in DielectricShell (sentence rewritten; Python
  bindings are not part of this fork), scuffEMMisc#Caching link in
  MieScattering (link dropped, prose kept), old IncField.shtml
  references (IncidentFields.md section now says the full IncField
  reference has not been ported and points at /API/libscuff.md +
  /API/MainFlow.md).  Homer's teaching-notes Clenshaw-Curtis PDF →
  Wikipedia article.  libscuff.md TOC's dangling labels ([IncFields],
  [Ancillary], [SublibraryAPI], [CXXExamples]) got Links.md
  definitions; the PythonExamples entry was replaced by a note that
  Python bindings are not part of the fork.
- **Intentionally kept**: Homer Reid as scientific author (papers,
  BibTeX, script comments); HomerReid/libGDSII (separate dependency
  library, canonical source); homerreid.github.io/SCUFFEMTutorialSymposium
  links on index.md (Homer's live tutorial material, verified 200).

Verification: build exit 0; warnings 111 → 103 (repaired links
resolve); built site greps: zero homerreid.com/dyndns/travis links,
zero github.com/HomerReid/scuff-em links; spot-checked fork source
link and archived-page URL return 200.

## Remaining work / notes

- The 111 content warnings are a ready-made cleanup backlog (missing
  anchors like `GeneralReference.md#ComplexNumbers`, dead image links
  like EFAntenna.png, ancient `.shtml` URLs); the Doxygen md-filter
  already defuses the same links for the API docs.
- `MieScattering.md` lines 74–84: truncated `$$ b^{...}=` equation with
  unpaired `$$` — pre-existing content bug that renders as broken math
  (same as upstream); a human should re-typeset it from scuffSpherical.pdf.
- `pymdownx.arithmatex` handles `\(...\)` multi-line fine (the
  LaTeXCommands.md `\def` block renders; verified on tests/libscuff).
- mkdocs strict mode stays off (warnings are info-level content rot).
- `markdown-include` needed on any doc build machine; apt
  `python3-markdown-include` on Debian, else pip `markdown-include`.
