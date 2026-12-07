// MathJax 3 configuration for the SCUFF-EM web documentation.
//
// Equations are converted at build time by pymdownx.arithmatex, so by the
// time this script runs the delimiters present in the HTML are \(...\) and
// \[...\].  Display math uses $...$$ delimiters in the markdown sources,
// again converted at build time.  AMS-style equation numbering and the
// shared \RR and \bold macros mirror the old MathJax 2 configuration in
// mathjaxhelper.js, which this file replaces.  (Page-local \def macros,
// e.g. those in LaTeXCommands.md, are processed by MathJax itself.)
//
// Rendering uses the self-hosted tex-svg.js component (no external
// requests); the global SVG font cache keeps the DOM small on
// equation-heavy pages.
window.MathJax = {
  tex: {
    inlineMath: [['\\(', '\\)']],
    displayMath: [['\\[', '\\]']],
    tags: 'ams',
    macros: {
      RR: '{\\mathbf R}',
      bold: ['\\mathbf{#1}', 1],
    },
  },
  svg: {
    fontCache: 'global',
  },
};
