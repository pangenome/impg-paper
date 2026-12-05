#!/usr/bin/env bash
# Build main.pdf (pdflatex + bibtex).
set -euxo pipefail
cd "$(dirname "$0")"
python3 fig/mockups.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
echo "[$(date -Is)] done: main.pdf"
