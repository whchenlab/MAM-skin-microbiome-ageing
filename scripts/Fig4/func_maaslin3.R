#!/usr/bin/env Rscript
# ==============================================================================
# FUNCTIONAL MaAsLin3 — age-associated MetaCyc pathways, city + depth controlled
# (the pathway counterpart of the taxonomic maaslin3_run.R / slide-19 E)
#
#   P   primary      pathway ~ age_dec + city + log10_reads
#                    on the full 836-pathway pool (C. acnes included)
#   N   no-C. acnes  the same model on the C. acnes-subtracted, re-closed pool
#   CA  ca-adjusted  P + log10(C. acnes functional share) as a covariate
#
# Every run returns TWO submodels per pathway (MaAsLin3's zero-inflated design):
#   abundance   where the pathway is present, does its level change with age?
#   prevalence  does the probability of detecting it at all change with age?
# Splitting them is the point of the analysis: a pathway can spread through the
# cohort without changing its per-carrier level, or intensify in the same
# carriers while staying equally common.
#
# Outputs   hbn_func_maaslin3_age.tsv           per pathway x run x submodel
#           hbn_func_maaslin3_summary.tsv       headline counts
#           hbn_func_maaslin3_loco.tsv          leave-one-city-out stability
# ==============================================================================
suppressPackageStartupMessages({ library(maaslin3); library(dplyr) })
DATA <- Sys.getenv("MAM_INPUT_DIR")
if (!nzchar(DATA) || !dir.exists(DATA)) stop("Set MAM_INPUT_DIR to the prepared model-input directory")
OUT <- file.path(Sys.getenv("MAM_RESULTS_DIR", "results"), "Fig4", "maaslin3")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
LOCO <- "--loco" %in% commandArgs(trailingOnly = TRUE)

P  <- read.delim(file.path(DATA, "hbn_pathway_836x700_rel.tsv"), check.names = FALSE)
PN <- read.delim(file.path(DATA, "hbn_pathway_836x700_rel_noC.tsv"), check.names = FALSE)
MD <- read.delim(file.path(DATA, "hbn_pathway_meta_700.tsv"))
rownames(P) <- P$pathway; P$pathway <- NULL
rownames(PN) <- PN$pathway; PN$pathway <- NULL
P <- P[, MD$sample_id]; PN <- PN[, MD$sample_id]
stopifnot(identical(rownames(P), rownames(PN)))

## 3 samples have a C. acnes functional share of exactly 0 -> log10(0) = -Inf,
## which makes MaAsLin3 drop ~91% of the features ("NA/NaN/Inf in 'x'").
## Floored at 0.05% (half of the smallest non-zero value, 0.11%).
CA_FLOOR <- 0.05
cat(sprintf("C. acnes functional share: min %.3f, %d samples floored at %.2f%%\n",
            min(MD$ca_functional_share), sum(MD$ca_functional_share < CA_FLOOR),
            CA_FLOOR))
meta <- data.frame(age_dec = MD$age_dec, city = factor(MD$city),
                   log10_reads = MD$log10_reads,
                   log10_ca = log10(pmax(MD$ca_functional_share, CA_FLOOR) / 100),
                   row.names = MD$sample_id)

run <- function(feats, formula, tag, met = meta) {
  od <- file.path(OUT, paste0("_funcmaaslin3_", tag))
  if (dir.exists(od)) stop("Output already exists: ", od, ". Use a new output directory for a fresh fit.")
  feats <- feats[, rownames(met), drop = FALSE]
  maaslin3(input_data = as.data.frame(t(feats)),
           input_metadata = met, output = od, formula = formula,
           normalization = "TSS", transform = "LOG",
           standardize = FALSE, max_significance = 1,
           min_prevalence = 0.10,
           plot_summary_plot = FALSE, plot_associations = FALSE,
           cores = 4, verbosity = "WARN")
  read.delim(file.path(od, "all_results.tsv"))
}

pick <- function(df, mdl, cols) {
  d <- df[df$metadata == "age_dec" & df$model == mdl,
          c("feature", "coef", "pval_individual", "qval_individual")]
  colnames(d) <- cols; d
}

cat("== P: full pathway pool, age + city + depth ==\n")
R_P <- run(P, "age_dec + city + log10_reads", "P")
cat("== N: C. acnes-free re-closed pool ==\n")
R_N <- run(PN, "age_dec + city + log10_reads", "N")
cat("== CA: full pool + log10 C. acnes functional share ==\n")
R_CA <- run(P, "age_dec + city + log10_reads + log10_ca", "CA")

RES <- merge(pick(R_P, "abundance", c("pathway", "ab_coef", "ab_p", "ab_q")),
             pick(R_P, "prevalence", c("pathway", "pv_coef", "pv_p", "pv_q")),
             by = "pathway", all = TRUE)
RES <- merge(RES, pick(R_N, "abundance", c("pathway", "ab_coef_noC", "ab_p_noC",
                                           "ab_q_noC")), by = "pathway", all = TRUE)
RES <- merge(RES, pick(R_N, "prevalence", c("pathway", "pv_coef_noC", "pv_p_noC",
                                            "pv_q_noC")), by = "pathway", all = TRUE)
RES <- merge(RES, pick(R_CA, "abundance", c("pathway", "ab_coef_ca", "ab_p_ca",
                                            "ab_q_ca")), by = "pathway", all = TRUE)
RES <- merge(RES, pick(R_CA, "prevalence", c("pathway", "pv_coef_ca", "pv_p_ca",
                                             "pv_q_ca")), by = "pathway", all = TRUE)

## ---- component classification (primary run, BH q < 0.05) -------------------
QSIG <- 0.05
RES$ab_sig <- RES$ab_q < QSIG & !is.na(RES$ab_q)
RES$pv_sig <- RES$pv_q < QSIG & !is.na(RES$pv_q)
RES$component <- with(RES,
  ifelse(ab_sig & pv_sig, "both",
  ifelse(pv_sig, "prevalence only",
  ifelse(ab_sig, "abundance only", "ns"))))
## direction: sign of the significant submodel(s); both must agree to be called
RES$direction <- with(RES, {
  s <- NA_character_
  s[ab_sig & pv_sig] <- ifelse(sign(ab_coef[ab_sig & pv_sig]) ==
                               sign(pv_coef[ab_sig & pv_sig]),
                               ifelse(ab_coef[ab_sig & pv_sig] > 0, "up", "down"),
                               "discordant")
  s[ab_sig & !pv_sig] <- ifelse(ab_coef[ab_sig & !pv_sig] > 0, "up", "down")
  s[!ab_sig & pv_sig] <- ifelse(pv_coef[!ab_sig & pv_sig] > 0, "up", "down")
  s
})

## ---- MetaCyc class annotation (from the Stage-B category table) ------------
CAT <- try(read.delim(file.path(DATA, "hbn_pathway_aging.tsv")), silent = TRUE)
if (!inherits(CAT, "try-error") && all(c("pathway", "category") %in% colnames(CAT))) {
  RES$category <- CAT$category[match(RES$pathway, CAT$pathway)]
}
## ---- ageing-metabolite class annotation ------------------------------------
MET <- try(read.delim(file.path(DATA, "hbn_pwage_ageing_metabolites.tsv")),
           silent = TRUE)
if (!inherits(MET, "try-error") && "ageing_class" %in% colnames(MET)) {
  RES$ageing_class <- MET$ageing_class[match(RES$pathway, MET$pathway)]
}

RES <- RES[order(-RES$pv_coef), ]
write.table(RES, file.path(OUT, "hbn_func_maaslin3_age.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

SUM <- data.frame(
  pathways_modelled      = nrow(RES),
  abundance_q05          = sum(RES$ab_sig, na.rm = TRUE),
  abundance_up           = sum(RES$ab_sig & RES$ab_coef > 0, na.rm = TRUE),
  abundance_down         = sum(RES$ab_sig & RES$ab_coef < 0, na.rm = TRUE),
  prevalence_q05         = sum(RES$pv_sig, na.rm = TRUE),
  prevalence_up          = sum(RES$pv_sig & RES$pv_coef > 0, na.rm = TRUE),
  prevalence_down        = sum(RES$pv_sig & RES$pv_coef < 0, na.rm = TRUE),
  both                   = sum(RES$component == "both", na.rm = TRUE),
  prevalence_only        = sum(RES$component == "prevalence only", na.rm = TRUE),
  abundance_only         = sum(RES$component == "abundance only", na.rm = TRUE),
  direction_up           = sum(RES$direction == "up", na.rm = TRUE),
  direction_down         = sum(RES$direction == "down", na.rm = TRUE),
  direction_discordant   = sum(RES$direction == "discordant", na.rm = TRUE),
  noC_ab_q05             = sum(RES$ab_q_noC < QSIG, na.rm = TRUE),
  noC_pv_q05             = sum(RES$pv_q_noC < QSIG, na.rm = TRUE),
  ca_adj_ab_q05          = sum(RES$ab_q_ca < QSIG, na.rm = TRUE),
  ca_adj_pv_q05          = sum(RES$pv_q_ca < QSIG, na.rm = TRUE))
write.table(SUM, file.path(OUT, "hbn_func_maaslin3_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n== SUMMARY (primary run, BH q < 0.05) ==\n")
print(t(SUM), quote = FALSE)

## ---- leave-one-city-out stability ------------------------------------------
if (LOCO) {
  cities <- levels(meta$city)
  rows <- NULL
  for (cc in cities) {
    keep <- meta$city != cc
    cat("== LOCO: drop", cc, "(n =", sum(keep), ") ==\n")
    m2 <- meta[keep, , drop = FALSE]
    m2$city <- droplevels(m2$city)
    r <- run(P, "age_dec + city + log10_reads", paste0("LOCO_", cc), met = m2)
    d <- merge(pick(r, "abundance", c("pathway", "ab_coef_loco", "ab_p_loco",
                                      "ab_q_loco")),
               pick(r, "prevalence", c("pathway", "pv_coef_loco", "pv_p_loco",
                                       "pv_q_loco")), by = "pathway", all = TRUE)
    d$city_left_out <- cc
    rows <- rbind(rows, d)
  }
  LOC <- merge(RES[, c("pathway", "ab_coef", "ab_q", "pv_coef", "pv_q",
                       "component", "direction")], rows, by = "pathway")
  ## per-pathway stability: sign agreement + still-significant across the 5 runs
  ST <- LOC |> group_by(pathway, ab_coef, ab_q, pv_coef, pv_q, component,
                        direction) |>
    summarise(n_runs = n(),
              ab_sign_agree = sum(sign(ab_coef_loco) == sign(ab_coef),
                                  na.rm = TRUE),
              ab_q05_all = sum(ab_q_loco < QSIG, na.rm = TRUE),
              pv_sign_agree = sum(sign(pv_coef_loco) == sign(pv_coef),
                                  na.rm = TRUE),
              pv_q05_all = sum(pv_q_loco < QSIG, na.rm = TRUE),
              .groups = "drop")
  ST <- ST |> mutate(
    ab_stable = ab_sign_agree == 5 & ab_q05_all == 5,
    pv_stable = pv_sign_agree == 5 & pv_q05_all == 5)
  write.table(ST, file.path(OUT, "hbn_func_maaslin3_loco.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n== LOCO stability of the q<0.05 hits ==\n")
  cat("abundance hits :", sum(ST$ab_q < QSIG, na.rm = TRUE),
      "| stable in all 5 LOCO runs:", sum(ST$ab_q < QSIG & ST$ab_stable,
                                          na.rm = TRUE), "\n")
  cat("prevalence hits:", sum(ST$pv_q < QSIG, na.rm = TRUE),
      "| stable in all 5 LOCO runs:", sum(ST$pv_q < QSIG & ST$pv_stable,
                                          na.rm = TRUE), "\n")
}
cat("done\n")
