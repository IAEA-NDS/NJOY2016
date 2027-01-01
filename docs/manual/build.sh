#!/bin/bash
# Build the NJOY2016-IAEA/NDS manual (DLA, IAEA, 5 Dec 2026)
# Appendices: A output formats, B ERRORR examples, C input instructions (always last)
# Run from any directory: works in the manual folder (DLA, IAEA, 8 Dec 2026)
cd "$(dirname "$0")"
# xelatex needs a writable temporary directory
export TMPDIR="${TMPDIR:-$HOME/tmp}"
mkdir -p "$TMPDIR"
# the header file is given with its full path (pandoc runs latex in TMPDIR)
H="$(pwd)/hdr.tex"
F=$(ls md/[0-9]*.md | sort)
pandoc --resource-path=md $F -o NJOY2016-IAEA-NDS_manual.docx --reference-doc=ref_manual.docx --toc --toc-depth=2 -M toc-title="Contents"
pandoc --resource-path=md $F -o NJOY2016-IAEA-NDS_manual.pdf --pdf-engine=xelatex -H "$H" -V mainfont="DejaVu Sans" -V monofont="DejaVu Sans Mono" -V papersize=a4 -V geometry:margin=2.2cm --toc --toc-depth=2 -M toc-title="Contents"
