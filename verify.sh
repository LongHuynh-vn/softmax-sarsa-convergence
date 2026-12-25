#!/usr/bin/env bash
# Runs the exact checks. With --pdf it also rebuilds the paper in a temporary folder.
# Usage: ./verify.sh [--pdf]        PYTHON=/path/to/python3 selects an interpreter.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
python="${PYTHON:-python3}"
pdf=0
for arg in "$@"; do
  case "$arg" in
    --pdf) pdf=1 ;;
    *) echo "unknown option: $arg" >&2; exit 2 ;;
  esac
done

"$python" -c 'import sys; sys.exit(sys.version_info < (3, 10))' || { echo "Python 3.10 or newer is needed" >&2; exit 2; }
for program in verify.py second_check.py; do
  echo "== code/$program"
  "$python" -B -E -s "$here/code/$program"
done

if [ "$pdf" = 1 ]; then
  echo "== paper"
  tmp="$(mktemp -d)"
  trap 'rm -rf "$tmp"' EXIT
  cp "$here"/paper/*.tex "$here"/paper/refs.bib "$tmp"
  cd "$tmp"
  export SOURCE_DATE_EPOCH=1798070400 FORCE_SOURCE_DATE=1
  latex() { pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null || { tail -n 30 main.log >&2; exit 1; }; }
  latex
  bibtex main >/dev/null
  latex; latex; latex
  # shellesc only reports that shell escape is switched off, which this paper does not use
  if grep -E 'Warning|Overfull|undefined' main.log | grep -v 'Package shellesc'; then
    echo "the LaTeX log has warnings" >&2
    exit 1
  fi
  if cmp -s main.pdf "$here/paper/main.pdf"; then
    echo "rebuilt without warnings, identical to paper/main.pdf"
  else
    echo "rebuilt without warnings; the bytes differ from paper/main.pdf, which is normal for another TeX release"
  fi
fi
echo "ALL PASSED"
