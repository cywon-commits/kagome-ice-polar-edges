#!/bin/sh
# Build the manuscript. Figures are produced only by ../figures/fig*.py; this script copies the
# current PDFs next to main.tex (manuscript/figures/ is not tracked) and compiles with REVTeX 4.2.
# If REVTeX is not installed system-wide, point REVTEX_TDS at an unpacked revtex-tds folder.
set -e
cd "$(dirname "$0")"
mkdir -p figures
cp ../figures/fig*.pdf figures/
if [ -n "$REVTEX_TDS" ]; then
  export TEXINPUTS="$REVTEX_TDS/tex/latex/revtex//:$TEXINPUTS"
  export BSTINPUTS="$REVTEX_TDS/bibtex/bst/revtex//:$BSTINPUTS"
fi
latexmk -pdf -interaction=nonstopmode main.tex
