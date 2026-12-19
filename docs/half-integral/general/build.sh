#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
for pass in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$work" general.tex >"$work/build.txt" || { tail -40 "$work/build.txt"; exit 1; }
done
grep -E 'Overfull|Underfull|Warning|warning|Output written' "$work/build.txt" || true
cp "$work/general.pdf" general.pdf
