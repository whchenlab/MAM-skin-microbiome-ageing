#!/usr/bin/env Rscript
# Figure 3: species-specific age sorting beyond richness-driven convergence.
# This script renders completed server estimates only; it fits no models.
# Source CSV/TSV files travel with the figure for reproducible rendering.

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggpubr)
  library(cowplot)
  library(grid)
})
args <- commandArgs(trailingOnly = FALSE)
script <- sub('^--file=', '', args[grepl('^--file=', args)])
SCRIPT_DIR <- dirname(normalizePath(gsub('~+~',' ',script,fixed=TRUE)))
ROOT <- normalizePath(file.path(SCRIPT_DIR,'../..'))
OUT <- file.path(ROOT,'results','Fig3')
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
DATA <- file.path(ROOT,'data','Fig3')
source(file.path(SCRIPT_DIR, 'shared_style.R'))
read_table <- function(name) {
  x <- read.delim(file.path(DATA, name), check.names = FALSE)
  for (nm in intersect(c('eligible', 'preferential_increase', 'preferential_decrease'), names(x))) {
    if (is.character(x[[nm]])) x[[nm]] <- tolower(x[[nm]]) == 'true'
  }
  x
}

# Same physical width, typeface and text sizes as main Figures 1 and 2.
FIG_W <- 12
FIG_H <- 8.8
BASE_PT <- 10
TEXT_MM <- 9 * 25.4 / 72.27
BLUE <- '#3C5488'
RED <- '#E64B35'
NULL_GREY <- '#A0A0A0'
GROUPS <- c('Host-related', 'Oral', 'Environmental', 'Urogenital', 'Gut', 'Uncertain')
PAL <- GROUP_COLORS[GROUPS]
TH <- ggpubr::theme_pubr(base_size = BASE_PT, base_family = 'sans') +
  theme(axis.title = element_text(size = 10.5),
        axis.text = element_text(size = 9, colour = 'grey20'),
        legend.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.key.height = unit(.25, 'cm'),
        legend.key.width = unit(.65, 'cm'),
        legend.spacing.x = unit(.12, 'cm'),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0),
        plot.margin = margin(3, 5, 3, 5),
        plot.tag = element_text(size = 13, face = 'bold', hjust = 0,
                                margin = margin(l = 5)),
        plot.tag.position = 'topleft')

# The primary cohort contains 593 unique women, aged 22-63.
# A preferential change requires BOTH an age effect and null excess, with
# concordant signs and conjunction BH q < 0.05 across 332 eligible species.
d <- read_table('MAM_city_depth_species_null.tsv')
groups <- read_table('taxon_group_definitions.tsv')
d <- d[d$eligible, ]
d$group <- factor(groups$final_class[match(d$species, groups$species)], levels = GROUPS)
d$preferential <- d$preferential_increase | d$preferential_decrease
stopifnot(nrow(d) == 332, sum(d$preferential_increase) == 49,
          sum(d$preferential_decrease) == 7, !anyNA(d$group))
for (nm in c('observed', 'observed_lo', 'observed_hi', 'null_mean', 'null_lo', 'null_hi')) {
  d[[paste0(nm, '_pp')]] <- 100 * d[[nm]]
}

# A. Compare observed slopes with the null expectation. The diagonal is the
# null mean, not a fitted regression. Only preferential changes use group colours.
pA <- ggplot(d, aes(null_mean_pp, observed_pp)) +
  geom_abline(intercept = 0, slope = 1, colour = 'grey55', linetype = 'dashed', linewidth = .45) +
  geom_hline(yintercept = 0, colour = 'grey80', linewidth = .3) +
  geom_point(data = d[!d$preferential, ], colour = 'grey78', size = 1.65, alpha = .75) +
  geom_point(data = d[d$preferential, ], aes(colour = group), size = 2.3) +
  scale_colour_manual(values = PAL, drop = FALSE, name = NULL) +
  scale_x_continuous(breaks = seq(0, 10, 2)) +
  scale_y_continuous(breaks = seq(-10, 20, 5)) +
  coord_cartesian(xlim = c(-.5, 10.3), ylim = c(-10.5, 20.5)) +
  annotate('text', x = -.2, y = 20, hjust = 0, vjust = 1,
           label = '49 preferential increases\n7 preferential decreases',
           size = TEXT_MM, colour = 'grey20', lineheight = 1.15) +
  labs(x = 'Null-expected prevalence change\n(percentage points per decade)',
       y = 'Observed prevalence change\n(percentage points per decade)', tag = 'A') +
  TH + theme(legend.position = 'none')

# B. Representative increases across groups and two declining lactobacilli.
# Grey intervals: null quantiles. Blue intervals: observed-slope HC3 confidence
# intervals. These are different uncertainties and must not share a CI label.
selected <- c('Rothia_amarae', 'Rothia_terrae', 'Microbacterium_lacticum',
              'Neisseria_sp_oral_taxon_014', 'Prevotella_intermedia',
              'Porphyromonas_gingivalis', 'Janibacter_massiliensis',
              'Lactobacillus_crispatus', 'Lactobacillus_iners')
sp_labels <- c('R. amarae', 'R. terrae', 'M. lacticum',
               'N. sp. oral taxon 014', 'P. intermedia', 'P. gingivalis',
               'J. massiliensis', 'L. crispatus', 'L. iners')
b <- d[match(selected, d$species), ]; b$row <- rev(seq_along(selected))
bl <- rbind(data.frame(row = b$row, value = b$observed_pp,
                       low = b$observed_lo_pp, high = b$observed_hi_pp,
                       series = 'Observed slope; 95% CI'),
            data.frame(row = b$row, value = b$null_mean_pp,
                       low = b$null_lo_pp, high = b$null_hi_pp,
                       series = 'Null mean; 95% envelope'))
bl$series <- factor(bl$series, levels = c('Observed slope; 95% CI', 'Null mean; 95% envelope'))
pB <- ggplot(bl, aes(value, row, colour = series, shape = series)) +
  geom_vline(xintercept = 0, colour = 'grey70', linewidth = .35) +
  geom_segment(data = b, aes(x = null_mean_pp, xend = observed_pp, y = row, yend = row),
               inherit.aes = FALSE, colour = 'grey85', linewidth = .4) +
  geom_errorbar(aes(xmin = low, xmax = high), orientation = 'y', width = .10, linewidth = .65) +
  geom_point(size = 2.1) +
  scale_colour_manual(values = c(BLUE, NULL_GREY), name = NULL) +
  scale_shape_manual(values = c(16, 15), name = NULL) +
  scale_y_continuous(breaks = b$row, labels = sp_labels, expand = expansion(add = .6)) +
  scale_x_continuous(breaks = c(-10, 0, 10, 20)) +
  labs(x = 'Prevalence change\n(percentage points per decade)', y = NULL, tag = 'B') +
  TH + theme(axis.text.y = element_text(face = 'italic'),
             legend.position = 'top') +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE),
         shape = guide_legend(nrow = 2, byrow = TRUE))

# C. Group counts retain the eligible-species denominators. These are counts,
# not an enrichment test of ecological-group membership.
c <- read_table('Taxon_group_summary.tsv'); c <- c[c$cohort == 'MAM', ]
ord <- c('Oral', 'Environmental', 'Host-related', 'Urogenital', 'Uncertain', 'Gut')
c <- c[match(ord, c$taxon_group), ]; c$row <- rev(seq_len(nrow(c)))
cl <- rbind(data.frame(row = c$row, group = c$taxon_group, value = c$preferential_increase),
            data.frame(row = c$row, group = c$taxon_group, value = -c$preferential_decrease))
cl$group <- factor(cl$group, levels = GROUPS)
cl$label <- ifelse(cl$value == 0, '', abs(cl$value))
cl$label_x <- cl$value + ifelse(cl$value < 0, -.5, .5)
cl$hjust <- ifelse(cl$value < 0, 1, 0)
pC <- ggplot(cl, aes(value, row, fill = group)) +
  geom_col(orientation = 'y', width = .61) +
  geom_vline(xintercept = 0, colour = 'grey40', linewidth = .4) +
  geom_text(aes(x = label_x, label = label, hjust = hjust), size = TEXT_MM, colour = 'grey15') +
  geom_text(data = c[c$preferential_increase + c$preferential_decrease == 0, ],
            aes(x = .5, y = row), label = '0', inherit.aes = FALSE,
            hjust = 0, size = TEXT_MM, colour = 'grey15') +
  scale_fill_manual(values = PAL, drop = FALSE, name = NULL) +
  scale_y_continuous(breaks = c$row, labels = paste0(c$taxon_group, ' (', c$tested, ')'),
                     expand = expansion(add = .6)) +
  scale_x_continuous(limits = c(-5, 37), breaks = c(0, 10, 20, 30), labels = abs) +
  labs(x = 'Species with preferential change\nDecreases (left) | Increases (right)',
       y = 'Taxon group (species tested)', tag = 'C') +
  TH + theme(legend.position = 'none')

# D. Retention is always evaluated against the SAME original 49-species set.
# Do not mix simple age-association persistence with excess-over-null support.
cases <- data.frame(
  label = c('Primary null', 'City-only strata', 'Shared species catalogue',
            '0.01% threshold', '0.01% threshold +\nstandardized C. acnes dominance'),
  file = c('MAM_city_depth_species_null.tsv', 'MAM_city_species_null.tsv',
           'MAM_shared_city_depth_species_null.tsv',
           'MAM_threshold001_original_species_null.tsv',
           'MAM_threshold001_standardized_species_null.tsv'))
base_set <- d$species[d$preferential_increase]
cases$retained <- vapply(cases$file, function(file) {
  x <- read_table(file)
  length(intersect(base_set, x$species[x$preferential_increase]))
}, integer(1))
stopifnot(identical(cases$retained, c(49L, 48L, 49L, 26L, 21L)))
cases$row <- rev(seq_len(nrow(cases)))
# Plotmath keeps C. acnes italic without adding a markdown dependency.
d_labels <- expression('Primary null', 'City-only strata', 'Shared species catalogue',
                        '0.01% threshold',
                        atop('0.01% threshold +', 'standardized '*italic('C. acnes')*' dominance'))
pD <- ggplot(cases, aes(retained, row)) +
  geom_col(aes(fill = row == 1), orientation = 'y', width = .61) +
  geom_text(aes(label = retained), hjust = -.5, size = TEXT_MM, colour = 'grey15') +
  scale_fill_manual(values = c('FALSE' = BLUE, 'TRUE' = RED), guide = 'none') +
  scale_y_continuous(breaks = cases$row, labels = d_labels, expand = expansion(add = .6)) +
  scale_x_continuous(limits = c(0, 55), breaks = seq(0, 50, 10), expand = expansion(mult = 0)) +
  labs(x = 'Primary 49 species retaining\npreferential enrichment', y = NULL, tag = 'D') +
  TH

# One taxon-group legend, between rows, as in Figure 2. A/B top legends are
# separate from this legend; B's blue/grey encode estimates, not taxon groups.
legend_data <- data.frame(group = factor(GROUPS, levels = GROUPS), x = seq_along(GROUPS))
pLegend <- ggplot(legend_data, aes(x, 1, colour = group)) + geom_point(size = 2.4) +
  scale_colour_manual(values = PAL, drop = FALSE, name = 'Taxon group (A, C)') +
  TH + theme(legend.position = 'bottom') +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.5)))
gLegend <- cowplot::get_legend(pLegend)

# Tags occupy an identical dedicated top strip for every panel. They remain
# ggplot tags, but are unaffected by different legend or axis-label widths.
tag_strip <- function(letter) {
  ggplot() + labs(tag = letter) + theme_void(base_family = 'sans') +
    theme(plot.tag = element_text(size = 13, face = 'bold', hjust = 0, vjust = .5),
          plot.tag.position = c(.025, .5), plot.margin = margin(0, 0, 0, 0))
}
b_legend <- cowplot::get_legend(pB)
a_note <- ggplot() + annotate('text', x = .5, y = .5,
    label = '593 women; 332 species tested\nLight grey: other species', size = TEXT_MM, colour = 'grey35') +
  xlim(0, 1) + ylim(0, 1) + theme_void()
plots <- lapply(list(pA, pB, pC, pD), function(p) {
  p + labs(tag = NULL) + theme(legend.position = 'none')
})
grobs <- cowplot::align_plots(plotlist = plots, align = 'hv', axis = 'tblr')
row1 <- plot_grid(plotlist = grobs[1:2], nrow = 1, rel_widths = c(1, 1))
row2 <- plot_grid(plotlist = grobs[3:4], nrow = 1, rel_widths = c(1, 1))
fig <- plot_grid(
  plot_grid(tag_strip('A'), tag_strip('B'), nrow = 1),
  plot_grid(a_note, b_legend, nrow = 1),
  row1, gLegend,
  plot_grid(tag_strip('C'), tag_strip('D'), nrow = 1),
  row2, ncol = 1,
  rel_heights = c(.22, .38, 3.65, .4, .22, 3.93))

# The native macOS PDF device embeds font subsets and preserves vector marks.
# The PNG is a 300-dpi review copy of the same twelve-inch canvas.
embedded_pdf <- function(filename, width, height, bg = 'white', ...) {
  if (isTRUE(capabilities('aqua'))) {
    grDevices::quartz(type = 'pdf', file = filename, width = width,
                      height = height, bg = bg, family = 'Helvetica')
  } else {
    if (!isTRUE(capabilities('cairo'))) stop('An embedded-font PDF device is required.')
    grDevices::cairo_pdf(filename, width = width, height = height, bg = bg, ...)
  }
}
ggsave(file.path(OUT, 'Figure_3_v0.3.pdf'), fig, device = embedded_pdf,
       width = FIG_W, height = FIG_H, units = 'in', bg = 'white')
ggsave(file.path(OUT, 'Figure_3_v0.3.png'), fig, device = ragg::agg_png,
       width = FIG_W, height = FIG_H, units = 'in', dpi = 300, bg = 'white')
cases$label <- gsub('\\n', ' ', cases$label)
write.table(cases[, c('label', 'retained', 'file')],
            file.path(OUT, 'Figure3D_source.tsv'), sep = '\t', row.names = FALSE, quote = FALSE)
write.table(b[, c('species', 'group', 'observed_pp', 'observed_lo_pp', 'observed_hi_pp',
                  'null_mean_pp', 'null_lo_pp', 'null_hi_pp', 'q_conjunction')],
            file.path(OUT, 'Figure3B_source.tsv'), sep = '\t', row.names = FALSE, quote = FALSE)
cat('Figure 3 exported:', FIG_W, 'x', FIG_H, 'inches; 300 dpi PNG and vector PDF.\n')

write.table(d, file.path(OUT, 'Figure3A_source.tsv'), sep = '\t', row.names = FALSE, quote = FALSE)
write.table(c, file.path(OUT, 'Figure3C_source.tsv'), sep = '\t', row.names = FALSE, quote = FALSE)
