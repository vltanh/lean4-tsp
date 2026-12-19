#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/checks"
export PYTHONDONTWRITEBYTECODE=1
for f in check hierarchy outcomes wheel obstruction construction scope fractional quarters; do
  python3 "$f.py" | diff -u "$f.txt" -
  echo "$f passed"
done
