#!/usr/bin/env Rscript
set.seed(20261214)
# Species age associations, per decade. Seed fixed for this release.
# A includes the log10 C. acnes fraction. B omits C. acnes and recloses.
# CA fits the full table without the additional C. acnes covariate.
# Pass --cities for separate city fits and leave-one-city-out analyses.
suppressPackageStartupMessages({ library(maaslin3) })
DATA <- Sys.getenv("MAM_INPUT_DIR")
if (!nzchar(DATA) || !dir.exists(DATA)) stop("Set MAM_INPUT_DIR to the prepared model-input directory")
OUT <- file.path(Sys.getenv("MAM_RESULTS_DIR", "results"), "Fig2", "maaslin3")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
CA  <- "s__Cutibacterium_acnes"

S <- read.delim(file.path(DATA, "hbn_samples_700.tsv"))
X <- read.delim(file.path(DATA, "hbn_species_335x700_renormalised.tsv"),
                check.names = FALSE)
rownames(X) <- X$species; X$species <- NULL
X <- X[, S$sample_id]
Xb <- X[rownames(X) != CA, ]
Xb <- sweep(Xb, 2, colSums(Xb), "/") * 100          # re-closed, C. acnes-free

D <- read.delim(file.path(DATA, "posthost_pairs.tsv"))
S2 <- merge(S, D, by = "sample_id", all.x = TRUE)
stopifnot(nrow(S2)==700L, !anyDuplicated(S2$sample_id), !anyDuplicated(D$sample_id),
          length(unique(S2$unified_code))==685L, all(is.finite(S2$reads)), all(S2$reads > 0))
UGEN <- c("s__Gardnerella_vaginalis", "s__Lactobacillus_crispatus",
          "s__Lactobacillus_iners", "s__Fannyhessea_vaginae",
          "s__Prevotella_bivia", "s__Prevotella_timonensis")
meta <- data.frame(
  age_dec     = S2$age / 10,
  city        = factor(S2$city),
  log10_reads = log10(S2$reads),
  log10_ca    = log10(S2$c_acnes_pct / 100),
  row.names   = S2$sample_id)

run <- function(feats, formula, tag) {
  od <- file.path(OUT, paste0("_maaslin3_", tag))
  if (dir.exists(od)) stop("Output already exists: ", od, ". Use a new output directory for a fresh fit.")
  maaslin3(input_data = as.data.frame(t(feats)),   # samples x features
           input_metadata = meta[rownames(as.data.frame(t(feats))), ],
           output = od, formula = formula,
           normalization = "TSS", transform = "LOG",
           standardize = FALSE,        # keep coefficients per unit (per decade)
           max_significance = 1,       # keep everything
           plot_summary_plot = FALSE, plot_associations = FALSE,
           cores = 4, verbosity = "WARN")
}
if ("--cities" %in% commandArgs(trailingOnly = TRUE)) {
  cc=c('北京'='Beijing','杭州'='Hangzhou','广州'='Guangzhou','济南'='Jinan','西安'='Xian')
  print(table(meta$city))
  for(c in names(cc))for(keep in c(TRUE,FALSE)){
   ix=(meta$city==c)==keep;tag=paste0(if(keep)'within_city_' else 'leave_one_city_out_',cc[c])
   if(file.exists(file.path(OUT,paste0('_maaslin3_',tag),'all_results.tsv'))) next
   invisible(run(X[,rownames(meta)[ix]],if(keep)'age_dec + log10_reads + log10_ca' else 'age_dec + city + log10_reads + log10_ca',tag))
   print(tag)
  }
  quit(save = "no")
}
cat("== A: with C. acnes + log10 ca share ==\n")
invisible(run(X,  "age_dec + city + log10_reads + log10_ca", "A"))
cat("== B: C. acnes-free re-closed ==\n")
invisible(run(Xb, "age_dec + city + log10_reads", "B"))
cat("== CA: full matrix without ca covariate (C. acnes row = unadjusted) ==\n")
invisible(run(X, "age_dec + city + log10_reads", "CA"))

# ---- tidy: age coefficients per species ------------------------------------
tidy <- function(tag) {
  read.delim(file.path(OUT, paste0("_maaslin3_", tag, "/all_results.tsv")))
}
A <- tidy("A"); B <- tidy("B"); CAr <- tidy("CA")
stopifnot(all(c("feature", "coef", "pval_individual", "qval_individual",
                "model") %in% colnames(A)))

# keep only the age term; two submodels per feature (abundance / prevalence)
sub <- function(df) df[df$metadata == "age_dec", ]
pick <- function(df, mdl, extra = NULL) {
  d <- sub(df)[sub(df)$model == mdl,
               c("feature", "coef", "pval_individual", "qval_individual")]
  colnames(d) <- extra
  d
}
AGE <- merge(pick(A, "abundance", c("feature", "ab_coef_A", "ab_p_A", "ab_q_A")),
             pick(A, "prevalence", c("feature", "pv_coef_A", "pv_p_A", "pv_q_A")),
             by = "feature", all = TRUE)
AGE <- merge(AGE, pick(B, "abundance", c("feature", "ab_coef_B", "ab_p_B", "ab_q_B")),
             by = "feature", all = TRUE)
AGE <- merge(AGE, pick(B, "prevalence", c("feature", "pv_coef_B", "pv_p_B", "pv_q_B")),
             by = "feature", all = TRUE)
AGE <- merge(AGE, pick(CAr, "abundance", c("feature", "ab_coef_CA", "ab_p_CA", "ab_q_CA")),
             by = "feature", all = TRUE)
AGE <- merge(AGE, pick(CAr, "prevalence", c("feature", "pv_coef_CA", "pv_p_CA", "pv_q_CA")),
             by = "feature", all = TRUE)
AGE$origin <- ifelse(AGE$feature == CA, "C. acnes (unadjusted)",
                     ifelse(AGE$feature %in% UGEN, "Urogenital", NA))
write.table(AGE, file.path(OUT, "hbn_maaslin3_age.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- verification: A (ca-share covariate) vs B (re-closed) ------------------
cmp <- data.frame(
  species = AGE$feature,
  ab_A = AGE$ab_coef_A, ab_B = AGE$ab_coef_B,
  pv_A = AGE$pv_coef_A, pv_B = AGE$pv_coef_B)
cmp$ab_d <- cmp$ab_A - cmp$ab_B
cmp$pv_d <- cmp$pv_A - cmp$pv_B
summ <- data.frame(
  n = sum(!is.na(cmp$ab_d) & !is.na(cmp$ab_B)),
  ab_r = cor(cmp$ab_A, cmp$ab_B, use = "complete.obs"),
  ab_med_absdiff = median(abs(cmp$ab_d), na.rm = TRUE),
  ab_max_absdiff = max(abs(cmp$ab_d), na.rm = TRUE),
  pv_r = cor(cmp$pv_A, cmp$pv_B, use = "complete.obs"),
  pv_med_absdiff = median(abs(cmp$pv_d), na.rm = TRUE),
  pv_max_absdiff = max(abs(cmp$pv_d), na.rm = TRUE))
cat("\n== VERIFICATION: age coef, A (log10 ca-share covariate) vs B (re-closed) ==\n")
print(summ, digits = 3, row.names = FALSE)
write.table(cmp, file.path(OUT, "hbn_maaslin3_ca_equiv.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summ, file.path(OUT, "hbn_maaslin3_ca_equiv_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("done\n")
