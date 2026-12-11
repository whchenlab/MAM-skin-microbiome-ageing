# MAM skin microbiome ageing
Analysis code for the multi-city study of age-associated variation in the female facial skin microbiome. MAM is the discovery cohort and SUN is the external validation cohort.

## Analysis by figure

Run commands from the repository root on Linux. Each analysis requires the corresponding locally prepared inputs. Participant-level matrices, figure source tables and generated results are held separately from this code release.

| Figure | Entry point | Inputs and output |
| --- | --- | --- |
| 1 | `scripts/Fig1/city_contrasts.py MAM` (or `SUN`) | Cohort abundance arrays and metadata in `MAM_PAIR_INPUT`. Estimates within- and between-city age contrasts with participant bootstrap intervals. |
| 2 | `scripts/Fig2/maaslin3_run.R` | Species abundance, metadata and archived read-depth covariate in `MAM_INPUT_DIR`. Fits age associations in abundance and prevalence. |
| 3 | `scripts/Fig3/species_null.py MAM city_depth` and `scripts/Fig3/render.R` | Constrained null draws require prepared cohort files in `MAM_SORTING_INPUT`. The figure uses aggregate tables in `data/Fig3/`. The shared-catalogue and 0.01% cutoff scripts implement sensitivity analyses. |
| 4 | `scripts/Fig4/func_maaslin3.R` | Full and *C. acnes*-subtracted pathway matrices plus metadata in `MAM_INPUT_DIR`. Optional `--loco` repeats the fits leaving out one city at a time. |
| 5 | `scripts/Fig5/run_mediation.py`, `scripts/Fig5/summarize_mediation.py`, `scripts/Fig5/render.R` | The first two scripts fit and summarize exploratory indirect associations using `MAM_INPUT_DIR`. The renderer reads the archived ordination and display tables in `data/Fig5/`. |
| Supplementary | `scripts/Supplementary/depth_sensitivity.py`, `scripts/Supplementary/community_sensitivity.py` | Fig. S1 uses the local QC, species and cohort inputs. Fig. S2 part 1 plots the 40 MAM cutoff/pseudocount contrasts. |

For Figs. 1, 2 and 4, this release covers the analyses listed above. The complete figure renderers provided here cover Figs. 3 and 5. Outputs are written under `results/`.

## Environment and examples

The Python package versions in `environment/requirements.txt` were recorded with Python 3.12. The R renderers were checked with R 4.6.2. The environment file supplies R plotting packages and a C++ compiler. Install MaAsLin3 from the Bioconductor release matching your R installation to run the association models. A new environment has not been independently tested.

```sh
conda env create -f environment/environment.yml
conda activate mam-skin
python -m pip install -r environment/requirements.txt
Rscript -e 'BiocManager::install("maaslin3", ask=FALSE, update=FALSE)'

export MAM_PAIR_INPUT="$PWD/data/controlled/pairs"
export MAM_SORTING_INPUT="$PWD/data/controlled/sorting"
export MAM_INPUT_DIR="$PWD/data/controlled/models"
c++ -O3 -std=c++11 -shared -fPIC scripts/Fig3/curveball.cpp -o scripts/Fig3/curveball.so
Rscript scripts/Fig3/render.R
Rscript scripts/Fig5/render.R
python scripts/Supplementary/community_sensitivity.py
```

`MAM_INPUT_DIR` for Fig. 4 must contain `hbn_pathway_836x700_rel.tsv`, `hbn_pathway_836x700_rel_noC.tsv` and `hbn_pathway_meta_700.tsv`. Use `MAM_RESULTS_DIR` to select a fresh output root when repeating MaAsLin3 fits. The archived depth covariate uses log10 quality-filtered, non-human reads. The sample-linked vendor values and independently calculated post-host depths are compared in Fig. S1.

## Contact

Wei-Hua Chen · weihuachen@hust.edu.cn
