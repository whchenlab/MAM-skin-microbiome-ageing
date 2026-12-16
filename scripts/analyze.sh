#!/usr/bin/env bash
# Run selected analyses on authorized, prepared inputs. No participant data are downloaded.
set -euo pipefail
umask 077
if [[ ! -v MAM_CONTROLLED_DIR || -z "$MAM_CONTROLLED_DIR" ]]; then echo "Set MAM_CONTROLLED_DIR to your authorized input directory" >&2; exit 2; fi
MAM_CONTROLLED_DIR="$(cd "$MAM_CONTROLLED_DIR" && pwd -P)"
export MAM_CONTROLLED_DIR
cd "$(dirname "$0")/.."
export MAM_INPUT_DIR="$MAM_CONTROLLED_DIR/models" MAM_PAIR_INPUT="$MAM_CONTROLLED_DIR/pairs"
export MAM_SORTING_INPUT="$MAM_PAIR_INPUT" MAM_DEPTH_INPUT="$MAM_CONTROLLED_DIR/depth"
export MAM_RESULTS_DIR="$PWD/results/analysis_v0.20"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 ANALYSIS_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export NUMBA_CACHE_DIR="$MAM_RESULTS_DIR/.numba"
mkdir -p "$MAM_RESULTS_DIR"
if [[ $# == 0 ]]; then set -- check; fi
python scripts/check_inputs.py
build_curveball() {
    c++ -O3 -std=c++11 -shared -fPIC scripts/Fig3/curveball.cpp -o scripts/Fig3/curveball.so
}
for step in "$@"; do
    case "$step" in
        check) ;;
        community)
            python scripts/Fig1/community.py
            for cohort in MAM SUN; do python scripts/Fig1/city_contrasts.py "$cohort"; done
            Rscript scripts/Fig1/ordination.R ;;
        species) Rscript scripts/Fig2/maaslin3_run.R
            python scripts/Fig2/classify.py ;;
        cities) Rscript scripts/Fig2/maaslin3_run.R --cities ;;
        nulls)
            python scripts/Fig3/community_null.py
            python scripts/Fig3/shared_positive.py ;;
        sorting)
            build_curveball
            python scripts/Fig3/species_null.py MAM city_depth
            python scripts/Fig3/phenotypes.py MAM
            python scripts/Fig3/summarize.py ;;
        sorting-extra)
            build_curveball
            python scripts/Fig3/species_null.py MAM city
            python scripts/Fig3/species_null.py SUN city
            python scripts/Fig3/species_null_shared.py MAM city_depth
            for mode in original standardized; do python scripts/Fig3/threshold_null.py "$mode"; done ;;
        prediction) python scripts/Fig3/prediction.py MAM ;;
        pathways) Rscript scripts/Fig4/func_maaslin3.R
            python scripts/Fig4/center.py ;;
        decompose) python scripts/Fig4/decompose.py ;;
        categories) python scripts/Fig4/categories.py ;;
        skin)
            Rscript scripts/Fig5/panel_a.R
            python scripts/Fig5/run_mediation.py
            python scripts/Fig5/summarize_mediation.py ;;
        depth)
            python scripts/Supplementary/depth_sensitivity.py
            python scripts/Supplementary/sun_depth.py ;;
        allocation) python scripts/Supplementary/community_sensitivity.py ;;
        *) printf 'Unknown analysis %s\n' "$step" >&2; exit 2 ;;
    esac
done
