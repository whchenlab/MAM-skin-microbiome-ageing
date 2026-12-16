#!/usr/bin/env bash
# With no arguments, render all five submission figures.
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
out="results/v0.20"
mkdir -p "$out"
if [[ $# == 0 ]]; then set -- 1 2 3 4 5; fi
for fig in "$@"; do
    case "$fig" in
        1|2|4)
            python scripts/render_panels.py "$fig"
            if [[ "$fig" == 4 ]]; then python scripts/Fig4/render_categories.py; fi
            python scripts/assemble.py "$fig"
            ;;
        3|5) Rscript "scripts/Fig$fig/render.R" ;;
        *) echo "Select a figure from 1 to 5" >&2; exit 2 ;;
    esac
    case "$fig" in
        1) v=8 ;; 2|3) v=4 ;; 4) v=5 ;; 5) v=6 ;;
    esac
    stem="$out/Figure_$fig"_v0."$v"
    pdftoppm -r 400 -png -singlefile "$stem.pdf" "$stem"
    printf 'Rendered %s\n' "$stem"
done
