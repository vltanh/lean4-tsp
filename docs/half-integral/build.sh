#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
for i in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error main.tex >main.build || { tail -35 main.build; exit 1; }
done
grep -E 'Overfull|Underfull|Warning|warning|Output written' main.build || true
pdftotext -layout main.pdf main.layout
