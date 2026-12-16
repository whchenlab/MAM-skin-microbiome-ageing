# MAM skin microbiome ageing

**Convergent membership and divergent composition across the age gradient of the facial microbiome**

Manuscript v0.22. The analysis and figure inputs retain their v0.20 directory names because the five main figures are unchanged. The discovery study comprises 700 cheek metagenomes from 685 women. Of these women, 670 contributed one sample and 15 contributed two. Sequencing depth is the log10 count of quality-filtered non-human read pairs, linked to all 700 libraries by sequencing sample ID. Participant IDs identify repeated samples. The common age range includes 593 MAM and 239 SUN participants.

## Reproduce the five main figures

Use the local package with its matching `data/plot_v0.20/` directory. Git ignores data and results. A checkout of the code alone requires the separately supplied plotting inputs. Run these commands at the repository root on Linux.

~~~bash
conda env create -f environment/environment.yml
conda activate mam-skin
python -m pip install -r environment/requirements.txt
sha256sum -c environment/plot_inputs.sha256
bash scripts/render.sh
python scripts/check_figures.py
~~~

Pass one or more numbers to select figures, for example `bash scripts/render.sh 2 4`. The renderer writes PDF and 400 dpi PNG files in `results/v0.20/`. It reads frozen plot inputs and leaves them unchanged. The check compares each PNG with its submission SHA-256 digest. Rendering was tested with Poppler 26.12.0, Liberation Sans and DejaVu Sans on Linux. Font substitution or different versions of graphics libraries may change the PNG bytes. The environment directory records the R package versions used for verification. The input manifest lists the figure inputs and their SHA-256 digests. The repository excludes the underlying data.

| Main figure | Submission version | Plotting inputs and rendering method |
|---|---|---|
| 1 | v0.8 | Community curves, geographical contrasts, ordination coordinates and variation estimates. The original v0.7 artwork supplies A–D. |
| 2 | v0.4 | Species estimates and group membership for C–E. The original v0.3 artwork supplies A–B and F–H. |
| 3 | v0.4 | The R renderer draws all panels from five species null estimates, the habitat definitions and the group summary. |
| 4 | v0.5 | Pathway curves, age estimates, contributions and class-level heatmaps. The original v0.3 artwork supplies A, B and E. Curves shared with Fig. 1 use the same input file. |
| 5 | v0.6 | The R renderer uses correlation matrices, ordination associations, species annotations and 86 displayed pairs. The correlation panel includes 684 women. |

The three archived vector templates are stored as `base.pdf` in their respective figure folders. For Figs. 1, 2 and 4, `scripts/assemble.py` clips the unchanged regions and adds the newly drawn panels. The original editable layers for those unchanged regions are outside this release.

## Refit the principal analyses

This workflow starts from prepared species, pathway, phenotype, distance and count matrices. Participant-level data, read files, upstream read processing and controlled model inputs are excluded from the distribution. Work on an access-controlled local copy. Model outputs can contain sample information. Use only trusted NPZ and pickle inputs.

Install MaAsLin3 and its dependencies for the species and pathway regressions. Version 1.0.2 was used here. Set the input location to the authorized directory containing the three subdirectories listed below.

~~~bash
Rscript -e 'BiocManager::install("maaslin3", ask=FALSE, update=FALSE)'
export MAM_CONTROLLED_DIR=/path/to/authorized/inputs
bash scripts/analyze.sh check
bash scripts/analyze.sh community species nulls sorting
bash scripts/analyze.sh pathways decompose categories skin
bash scripts/analyze.sh depth allocation
python scripts/check_results.py --require-all
~~~

| Input directory | Contents |
|---|---|
| models/ | Sample and participant map, measured read-pair counts, species and pathway tables, phenotypes, ordination distances and curated functional-class abundances. The optional stratified HUMAnN decomposition uses the trusted file hm.pkl. |
| pairs/ | MAM and SUN profiles, aligned metadata and skin measurements. Each participant contributes once in the common age range. |
| depth/ | Full and reprofiled counts, ordered species list and SUN read-pair counts. |

Select steps independently with `bash scripts/analyze.sh STEP`. Results go to `results/analysis_v0.20/`. MaAsLin3 requires fresh output directories. Use a separate working copy for another fit.

| Step | Computation |
|---|---|
| community | Within-city contrasts, between-city comparisons and ordination of prepared robust Aitchison distance matrices. |
| species, cities | MaAsLin3 prevalence and abundance associations. The optional cities step fits each city and leaves one city out in turn. |
| nulls | Community randomizations and log-ratio checks on jointly detected features. |
| sorting, sorting-extra, prediction | Species-level richness and prevalence constraints, skin associations, alternative catalogues and thresholds, SUN city strata, and optional held-out-city prediction. The C++ code fixes the reference MT19937 draw and shuffle rules across compiler versions. |
| pathways, decompose, categories | Pathway association models, taxonomic contribution decomposition and class-level estimates. Class summaries read the frozen membership, contribution and annotation tables. |
| skin | Ordination associations, indirect association fits in both model orders and display selection. These models are cross-sectional. |
| depth | Full, 1.5, 3, 5 and 10 million read-pair profiles for the same 287 women, plus SUN depth adjustment. |
| allocation | Four full-depth Supplementary Note contrasts, comparing free allocation with fixed C. acnes abundance in 593 and 287 women. Randomization intervals and participant-bootstrap intervals are reported separately. |

## Verification and scope

The refit checks compare 14 output tables with the plotting inputs and the Supplementary Note. Checks on a subset of outputs report missing tables. The option `--require-all` requires the complete set. Separate refits leave the frozen figure data in place.

The MaAsLin3 refits use seed 20261214. Median comparisons include simulation. In the local verification the age coefficients and all displayed classifications agreed for 334 species and 530 pathways. The largest absolute differences in adjusted P values across the three specifications were 0.00319 and 0.00297, respectively. Consult the frozen tables for the exact values plotted. Additional city fits, prediction and alternative sorting tests are optional and outside the 14 checks.

## Contact

Wei-Hua Chen · weihuachen@hust.edu.cn
