#!/usr/bin/env Rscript
# Figure 5 B/C: age-screened configurations with full-family global BH correction.
# Arrows denote fitted model ordering, not established causal direction.
# Line width uses standardized regression coefficients, shared across panels.
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(ggforce)
 library(dplyr);library(ggpubr);library(ggsci);library(cowplot);library(vegan);library(permute)})
a<-grep('^--file=',commandArgs(),value=TRUE)
OUT<-dirname(normalizePath(gsub('~+~',' ',sub('^--file=','',a[1]),fixed=TRUE)))
SCRIPT_DIR<-OUT
ROOT<-normalizePath(file.path(SCRIPT_DIR,'../..'))
DATA_DIR<-file.path(ROOT,'data','plot_v0.20','Fig5')
OUT<-file.path(ROOT,'results','v0.20')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
source(file.path(SCRIPT_DIR,'origin6.R'))
theme_set(theme_pubr(base_size=9))
FIG_W<-12;FIG_H<-11.8;PANEL_H<-9.7;LEG_H<-1.15
LAB_MM<-2.55;BAND_LWD<-.55;BAND_MM<-2.6;COL_WIDTHS<-c(1,1)
TAG<-element_text(size=13,face='bold',colour='grey8')
PH_LAB <- c(
  ph_face = "pH", hydration_face = "Hydration",
  sebum_forehead                  = "Sebum",
  visia_porphyrins_FractionalArea = "Porphyrins",
  visia_pores_FractionalArea      = "Pores",
  visia_wrinkles_FractionalArea   = "Wrinkles",
  elasticity_R2_face              = "Elasticity",
  ultrasound_intensity_face       = "Ultrasound",
  vc20_smoothness_hand            = "Smoothness",
  visia_texture_FractionalArea    = "Texture",
  tewl_face                       = "TEWL",
  erythema_face                   = "Erythema",
  visia_brown_spots_FractionalArea= "Brown spots"
)
PH_COLS <- c(
  "pH" = "#B07AA1", "Hydration" = "#59A14F", "Sebum" = "#E8590C", "Porphyrins" = "#A61E4D", "Pores" = "#F08C00",
  "Wrinkles" = "#2B8A3E", "Elasticity" = "#1971C2", "Ultrasound" = "#3B5BDB",
  "Smoothness" = "#0CA678", "Texture" = "#5F3DC4", "TEWL" = "#0B7285",
  "Erythema" = "#C92A2A", "Brown spots" = "#862E9C"
)
# Ten supported phenotype categories get distinct NPG colours.
PH_COLS[c('Sebum','Porphyrins','Pores','Wrinkles','Elasticity','Ultrasound',
          'Smoothness','Texture','TEWL','Erythema')] <-
  ggsci::pal_npg('nrc')(10)[c(1,2,6,7,5,8,3,4,9,10)]
PH_COLS['Brown spots'] <- '#666666'
trim <- function(x, n = 26) x # retain complete labels

ORIGM <- read_origin6(DATA_DIR)
DIS <- read.delim(file.path(DATA_DIR, "hbn_oral_disease3.tsv"), colClasses = "character")
FILL_COLS <- c(
  "Oral (pathogen)" = "#8C2D04", "Oral (conditional)" = "#EF8A3C",
  "Oral (commensal)" = "#FFDFB8", "Host-related" = "#9EB8FF",
  "Environmental" = "#8CE99A", "Urogenital" = "#E599F7",
  "Gut" = "#B7C9F2", "Uncertain" = "#CED4DA")
FILL_COLS[c('Host-related','Environmental','Urogenital','Gut','Uncertain')] <- c('#1C8090','#AAA315','#80328F','#3F72B5','#969696')
FILL_ALL <- c(PH_COLS, FILL_COLS)

# Match Figure 2C variant A, including taxa absent from its scatter.
AGE_TESTS <- read.delim(file.path(DATA_DIR,'hbn_maaslin3_age.tsv'))
AGE_TESTS$category <- with(AGE_TESTS,ifelse(!is.na(ab_q_A) & ab_q_A<=.05,
 ifelse(!is.na(pv_q_A) & pv_q_A<=.05,'Both','Abundance only'),
 ifelse(!is.na(pv_q_A) & pv_q_A<=.05,'Prevalence only','Neither')))
SHAPES <- c(Both=21,'Prevalence only'=21,'Abundance only'=24,Neither=22)
R<-read.delim(file.path(DATA_DIR,'display_models.tsv'))
R<-R[R$scenario=='all',]
R$underline <- tolower(as.character(R$underline))=='true'
# Keep actual support in a separate field; internal tree selection is display-only.
R$route_supported<-R$supported
R$supported<-TRUE
R$a_std<-R$a;R$b_std<-R$b;R$acme<-R$indirect
E<-list(env=R[R$direction=='skin_to_taxon' & R$supported,],
        micro=R[R$direction=='taxon_to_skin' & R$supported,])
stopifnot(nrow(E$env)+nrow(E$micro)==nrow(R))
coef_table<-bind_rows(E$env,E$micro)
write.table(coef_table,file.path(OUT,'fig4_BC_v13_supported_paths.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
short_taxon <- function(s) {
 s <- sub('^s__','',s)
 s[s=='TM7_phylum_sp_oral_taxon_348'] <- 'TM7 oral taxon 348'
 vapply(strsplit(s,'_'),function(z) {
  if(length(z)==1 || grepl('^GGB|^SGB',z[1])) return(paste(z,collapse=' '))
  prefix <- ''
  if(z[1]=='Candidatus') {prefix <- 'Ca. '; z <- z[-1]}
  z[z=='sp'] <- 'sp.'
  paste0(prefix,substr(z[1],1,1),'. ',paste(z[-1],collapse=' '))
 },character(1))
}
taxa <- unique(c(E$env$taxon, E$micro$taxon))
labels <- setNames(short_taxon(taxa), taxa)
stopifnot(!anyDuplicated(labels))
for (direction in c("env", "micro")) E[[direction]]$taxon_label <- unname(labels[E[[direction]]$taxon])
write.table(data.frame(taxon=taxa, label=unname(labels)),
 file.path(OUT,"fig4_BC_v13_taxon_labels.tsv"),sep="\t",row.names=FALSE,quote=FALSE)


## ---- stage 1: data ---------------------------------------------------------
tree_data <- function(direction) {
  D <- E[[direction]]
  S <- D[D$supported, ]
  stopifnot(nrow(S) > 0)
  S$ph <- PH_LAB[S$phenotype]
  # Split shared nodes when only some attached pairs need underlining.
  if(direction=='micro') S$ph[S$underline] <- paste0(S$ph[S$underline],' [reverse]')
  if(direction=='env') S$taxon_label[S$underline] <- paste0(S$taxon_label[S$underline],' [reverse]')
  if (direction == "env") {
    mid <- S %>% group_by(ph) %>%
      summarise(n_partner = n_distinct(taxon_label), a = mean(a), .groups = "drop") %>%
      arrange(n_partner)
    mid_pos <- stats::setNames(seq_len(nrow(mid)), mid$ph)
    prim <- S %>% group_by(taxon_label) %>%
      slice_max(abs(acme), n = 1, with_ties = FALSE) %>% ungroup() %>%
      transmute(lab = taxon_label, prim = ph, prim_acme = abs(acme),
                prim_sign = factor(ifelse(b > 0, "positive", "negative"),
                                   levels = c("negative", "positive")))
    right <- S %>% group_by(lab = taxon_label) %>%
      summarise(n_partner = n_distinct(phenotype), .groups = "drop") %>%
      left_join(prim, by = "lab") %>%
      arrange(mid_pos[prim],
              factor(prim_sign, levels = c("negative", "positive")),
              ifelse(prim_sign == "negative", -prim_acme, prim_acme)) %>%
      select(lab, n_partner)
    mid_key <- S$ph; right_key <- S$taxon_label
    mid_lab <- mid$ph; right_lab <- right$lab
    mid_italic <- FALSE; right_italic <- TRUE
  } else {
    mid <- S %>% group_by(lab = taxon_label) %>%
      summarise(n_partner = n_distinct(phenotype), acme_abs = max(abs(acme)),
                sgn = factor(ifelse(b[which.max(abs(acme))] > 0, "positive", "negative"),
                             levels = c("negative", "positive")), .groups = "drop") %>%
      arrange(sgn, ifelse(sgn == "negative", -acme_abs, acme_abs)) %>%
      select(lab, n_partner)
    right <- S %>% group_by(ph) %>%
      summarise(n_partner = n_distinct(taxon_label), .groups = "drop") %>%
      arrange(n_partner)
    mid_key <- S$taxon_label; right_key <- S$ph
    mid_lab <- mid$lab; right_lab <- right$ph
    mid_italic <- TRUE; right_italic <- FALSE
  }
  n_m <- nrow(mid); n_r <- nrow(right)
  y_of <- function(k) if (k == 1L) 0.5 else seq(0, 1, length.out = k)
  y_mid <- y_of(n_m); y_right <- y_of(n_r); y_age <- 0.5
  mi <- match(mid_key, mid_lab); ri <- match(right_key, right_lab)

  S$species <- sub("^s__", "", S$taxon)
  S$origin <- unname(ORIGM[S$species]); S$origin[is.na(S$origin)] <- "Uncertain"
  S$tier <- DIS$disease3[match(S$species, DIS$species)]
  S$fill <- ifelse(S$origin == "Oral" & !is.na(S$tier),
                   paste0("Oral (", tolower(S$tier), ")"), S$origin)
  tax_ori <- S[!duplicated(S$taxon_label), c("taxon_label", "fill")]
  ori_of <- function(labs) tax_ori$fill[match(labs, tax_ori$taxon_label)]
  with_n <- function(lab, k) paste0(trim(lab), " (", k, ifelse(k==1," species)"," species)"))
  lab_mid   <- if (direction == "env") with_n(mid_lab, mid$n_partner) else trim(mid_lab)
  lab_right <- if (direction == "env") trim(right_lab) else with_n(right_lab, right$n_partner)
  ori_mid   <- if (mid_italic)   ori_of(mid_lab)   else rep(NA_character_, nrow(mid))
  ori_right <- if (right_italic) ori_of(right_lab) else rep(NA_character_, nrow(right))

  e1 <- data.frame(group = seq_len(nrow(S)), x = 0.06, y = y_age,
                   x2 = 0.94, y2 = y_mid[mi], w = abs(S$a_std), ph = S$ph)
  e2 <- data.frame(group = seq_len(nrow(S)), x = 1.06, y = y_mid[mi],
                   x2 = 1.94, y2 = y_right[ri], w = abs(S$b_std), ph = S$ph)
  e1$lt <- ifelse(S$a > 0, "positive", "negative")
  # A taxon has one age slope; draw it once in gray, not once per phenotype.
  if(direction=="micro") e1$ph <- NA_character_
  e2$lt <- ifelse(S$b > 0, "positive", "negative")
  bez <- function(e) do.call(rbind, lapply(seq_len(nrow(e)), function(i) {
    r <- e[i, ]; dx <- r$x2 - r$x
    data.frame(group = i, x = c(r$x, r$x + 0.42 * dx, r$x + 0.58 * dx, r$x2),
               y = c(r$y, r$y, r$y2, r$y2), w = r$w, ph = r$ph, lt = r$lt)
  }))
  e1 <- unique(e1[, setdiff(names(e1), "group")]) # draw each first leg once
  e1$group <- seq_len(nrow(e1))
  e1b <- bez(e1); e2b <- bez(e2)
  e1b$ph <- factor(sub(' [reverse]','',e1b$ph,fixed=TRUE), levels = names(PH_COLS))
  e2b$ph <- factor(sub(' [reverse]','',e2b$ph,fixed=TRUE), levels = names(PH_COLS))
  nodes <- rbind(
    data.frame(x = 0, y = y_age, lab = "Age", size = NA_real_, type = "age",
               ph = NA, origin = NA, ital = FALSE),
    data.frame(x = 1, y = y_mid, lab = lab_mid, size = mid$n_partner, type = "mid",
               ph = mid_lab, origin = if (mid_italic) ori_mid else NA, ital = mid_italic),
    data.frame(x = 2, y = y_right, lab = lab_right, size = right$n_partner,
               type = "right", ph = right_lab,
               origin = if (right_italic) ori_right else NA, ital = right_italic))
  nodes$underline <- grepl(' [reverse]',nodes$lab,fixed=TRUE)
  nodes$lab <- sub(' [reverse]','',nodes$lab,fixed=TRUE)
  nodes$ph <- factor(sub(' [reverse]','',nodes$ph,fixed=TRUE), levels = names(PH_COLS))
  nodes$fillkey <- factor(ifelse(is.na(nodes$origin), as.character(nodes$ph),
                                 nodes$origin),
                          levels = c(names(FILL_COLS), names(PH_COLS)))
  tax_key <- names(labels)[match(nodes$lab,unname(labels))]
  nodes$category <- AGE_TESTS$category[match(tax_key,AGE_TESTS$feature)]
  stopifnot(all(!is.na(nodes$category[nodes$ital])))
  nodes$symbolfill <- ifelse(nodes$category=='Both',as.character(nodes$fillkey),'Open')
  gap_lab <- if (direction == "env")
    c("age -> phenotype", "phenotype -> CLR taxon")
  else c("age -> CLR taxon", "CLR taxon -> skin phenotype")
  y_band <- 1.10
  band <- data.frame(x = c(0.10, 1.10), xend = c(0.90, 1.90), y = y_band, yend = y_band)
  list(e1b = e1b, e2b = e2b, nodes = nodes, band = band,
       gap_lab = gap_lab, y_band = y_band)
}

TD_C <- tree_data("micro")
TD_B <- tree_data("env")

## ---- horizontal limits: make each tree fill its column ---------------------
SPAN  <- 1.13
LAB_W <- FIG_W * COL_WIDTHS[1] / sum(COL_WIDTHS) - 16 / 72

lab_width_in <- function(lab, size_mm, italic) {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  vapply(seq_along(lab), function(i)
    grid::convertWidth(grid::grobWidth(grid::textGrob(lab[i], gp = grid::gpar(
      fontsize = size_mm * .pt, fontface = if (isTRUE(italic[i])) 3 else 2))),
      "in", valueOnly = TRUE), numeric(1))
}
solve_xlim <- function(TD, W, fill = 0.96) {
  is_mid <- TD$nodes$type == "mid"; is_rgt <- TD$nodes$type == "right"
  wL <- max(lab_width_in(TD$nodes$lab[is_mid], LAB_MM, TD$nodes$ital[is_mid]))
  wR <- max(lab_width_in(TD$nodes$lab[is_rgt], LAB_MM, TD$nodes$ital[is_rgt]))
  pad <- 0.06                                   # in, right-edge breathing room
  s <- max((fill * W - wR - pad) / 2.135, wL / 0.865)
  xmax <- 2.055 + (wR + pad) / s
  c(xmax - W / s, xmax)
}
XLIM_C <- solve_xlim(TD_C, LAB_W)
XLIM_B <- solve_xlim(TD_B, LAB_W)
cat(sprintf("tree x-limits: C %.2f..%.2f   B %.2f..%.2f\n",
            XLIM_C[1], XLIM_C[2], XLIM_B[1], XLIM_B[2]))

## ---- shared scales ---------------------------------------------------------
# One common linear width scale for both legs and panels.
# Expanded to 0.05-3.0 mm to emphasize differences without a nonlinear transform.
WIDTH_MAX <- max(abs(c(coef_table$a_std,coef_table$b_std)))
WIDTH_BREAKS <- c(0.1,0.3,0.5)
WIDTH_BREAKS <- WIDTH_BREAKS[WIDTH_BREAKS>0 & WIDTH_BREAKS<=WIDTH_MAX]
SIZE_MAX <- max(c(TD_C$nodes$size, TD_B$nodes$size), na.rm = TRUE)
SIZE_BREAKS <- setdiff(pretty(c(0, SIZE_MAX), n = 4), 0)
PH_USE <- intersect(names(PH_COLS),
                    unique(c(as.character(TD_C$e1b$ph), as.character(TD_C$e2b$ph),
                             as.character(TD_B$e1b$ph), as.character(TD_B$e2b$ph))))

## ---- stage 2: draw ---------------------------------------------------------
draw_tree <- function(TD, tag, xlim) {
  bx <- TD$band
  bx$x[1]    <- max(bx$x[1],    xlim[1] + 0.02 * diff(xlim))
  bx$xend[2] <- min(bx$xend[2], xlim[2] - 0.02 * diff(xlim))
  under <- subset(TD$nodes,type=='right' & underline)
  if(nrow(under)) {
    under$xstart <- under$x+.055
    under$xend <- under$xstart+lab_width_in(under$lab,LAB_MM,under$ital)*diff(xlim)/LAB_W
    under$uy <- under$y-if(tag=='B') .012 else .023
  }
  p <- ggplot() +
    geom_bezier(data = TD$e1b, aes(x, y, group = factor(group), colour = ph, linetype = lt, linewidth = w), alpha = .65) +
    geom_bezier(data = TD$e2b, aes(x, y, group = factor(group), colour = ph, linetype = lt, linewidth = w), alpha = .65) +
    geom_segment(data = bx, aes(x, y, xend = xend, yend = yend),
                 colour = "grey25", linewidth = BAND_LWD,
                 arrow = arrow(length = unit(2.4, "mm"), type = "open")) +
    annotate("text", x = c(bx$x[1], bx$xend[2]), y = TD$y_band + 0.045,
             label = TD$gap_lab, hjust = c(0, 1), size = BAND_MM,
             colour = "grey20") +
    geom_point(data = subset(TD$nodes, type != "age" & !ital),
               aes(x, y, size = size, fill = fillkey), shape = 21,
               colour = "grey25", stroke = .45, show.legend = c(fill = FALSE)) +
    geom_point(data=subset(TD$nodes,ital),
      aes(x,y,size=size,colour=origin,fill=symbolfill,shape=category),
      stroke=.75,show.legend=FALSE) +
    geom_point(data=data.frame(x=NA_real_,y=NA_real_,category=factor(names(SHAPES),levels=names(SHAPES))),
      aes(x,y,shape=category),size=3,colour='grey25',na.rm=TRUE,show.legend=c(shape=TRUE,colour=FALSE,fill=FALSE,size=FALSE,linewidth=FALSE,linetype=FALSE)) +
    scale_shape_manual(values=SHAPES,breaks=names(SHAPES),name='Species age association') +
    geom_point(data = data.frame(x = rep(NA_real_, length(FILL_COLS)), y = NA_real_,
                                 fillkey = factor(names(FILL_COLS),
                                                  levels = levels(TD$nodes$fillkey))),
               aes(x, y, fill = fillkey), shape = 21, size = 3.2,
               colour = "grey25", stroke = .45, na.rm = TRUE) +
    geom_point(data = subset(TD$nodes, type == "age"), aes(x, y), shape = 21,
               size = 7.2, fill = "white", colour = "black", stroke = .8) +
    geom_text(data = subset(TD$nodes, type == "age"), aes(x, y), label = "Age",
              size = 3.1, fontface = "bold") +
    geom_label(data = subset(TD$nodes, type == "mid"),
              aes(x - .075, y, label = lab), hjust = 1, size = LAB_MM, fill = "white", linewidth = 0,
              label.padding = unit(0.04, "lines"),
              fontface = ifelse(TD$nodes$ital[TD$nodes$type == "mid"], "italic", "bold"),
              colour = "grey15") +
    geom_text(data = subset(TD$nodes, type == "right"),
              aes(x + .055, y, label = lab), hjust = 0, size = LAB_MM,
              fontface = ifelse(TD$nodes$ital[TD$nodes$type == "right"], "italic", "bold"),
              colour = "grey15") +
    scale_colour_manual(values = c(PH_COLS,FILL_COLS), na.value = "grey75", drop = FALSE,
                        breaks = PH_USE, name = "Phenotype pathway") +
    scale_fill_manual(values = c(FILL_ALL,Open="white"), na.value = "grey85", drop = FALSE,
                      breaks = names(FILL_COLS),
                      name = "Taxon group / oral annotation") +
    scale_linewidth_continuous(name="Standardized |coefficient|",
      limits=c(0,WIDTH_MAX),breaks=WIDTH_BREAKS,range=c(0.05,3.0)) +
    scale_linetype_manual(values = c(positive = "solid", negative = "longdash"),
                          breaks = c("positive", "negative"),
                          labels = c("positive", "negative"),
                          name = "Association sign") +
    scale_size(limits = c(0, SIZE_MAX), breaks = SIZE_BREAKS, range = c(1.4, 5),
               name = "Displayed partners") +
    scale_x_continuous(limits = xlim, expand = c(0, 0)) +
    scale_y_continuous(limits = c(-0.02, 1.17), expand = c(0, 0)) +
    labs(tag = tag) +
    theme_void(base_size = 9) +
    theme(plot.tag = TAG, plot.margin = margin(6, 8, 4, 8),
          legend.position = "none")
  if(nrow(under)) p <- p + geom_segment(data=under,aes(x=xstart,xend=xend,y=uy,yend=uy),linewidth=.35,colour='grey10')
  p
}

pC <- draw_tree(TD_C, "C", XLIM_C)   # column 1, bottom (auto-fitted width)
pB <- draw_tree(TD_B, "B", XLIM_B)   # column 2, full column height

## ---- shared legend strip (B + C) -------------------------------------------
LEG_BC <- cowplot::get_legend(
  pB + theme(legend.position = "bottom",
             legend.box = "horizontal",
             legend.box.just = "top",
             legend.direction = "vertical",
             legend.title = element_text(size = 8, face = "bold"),
             legend.text = element_text(size = 7.2),
             legend.key.size = unit(0.26, "cm"),
             legend.spacing.x = unit(0.30, "cm"),
             legend.spacing.y = unit(0.06, "cm"),
             legend.margin = margin(0, 0, 0, 0)) +
    guides(shape=guide_legend(order=6,title.position='top',ncol=1,
             override.aes=list(fill=c('grey35','white','white','white'),colour='grey25',size=3,stroke=.7)),
           linewidth = guide_legend(title.position="top",override.aes=list(colour="grey35",linetype="solid",alpha=1)),
           fill = guide_legend(nrow = 4, title.position = "top"),
           colour = guide_legend(nrow = 5, title.position = "top"),
           linetype = guide_legend(nrow = 1, title.position = "top"),
           size = guide_legend(title.position = "top",
                               override.aes = list(fill = "grey55",
                                                   colour = "grey25"))))



# Panel A uses robust Aitchison coordinates; B/C refitted with pH and hydration.
PH <- c("age", "shannon", "richness", "ph_face", "hydration_face",
        "sebum_forehead", "visia_porphyrins_FractionalArea",
        "visia_pores_FractionalArea", "smoothness_neck",
        "visia_brown_spots_FractionalArea", "visia_wrinkles_FractionalArea",
        "elasticity_R2_face", "ultrasound_neck",
        "visia_texture_FractionalArea", "tewl_face")
LAB <- c("Age", "Shannon", "Richness", "pH", "Hydration", "Sebum", "Porphyrins", "Pores", "Smoothness", "Brown spots", "Wrinkles", "Elasticity R2", "Ultrasound", "Texture", "TEWL")
names(LAB) <- PH

# Updated A: correlations among measured variables and robust Aitchison links.
# Complete cases among the independently validated one-sample-per-woman cohort.
read_matrix <- function(name) as.matrix(read.delim(file.path(DATA_DIR, name), row.names=1, check.names=FALSE))
M <- read_matrix("spearman_rho.tsv")
PM <- read_matrix("spearman_p.tsv")
env <- read.delim(file.path(DATA_DIR,"ordination_links.tsv"))
n <- as.integer(readLines(file.path(DATA_DIR,"complete_cases.txt"),n=1))
stopifnot(n==684L,nrow(M)==15L,identical(dim(M),dim(PM)))

NP <- length(PH)
Q <- PM
Q[upper.tri(Q)] <- p.adjust(PM[upper.tri(PM)], "BH") # all 105 unique pairs together
qbin <- function(q) cut(q, c(-Inf, 0.001, 0.01, 0.05, Inf),
                        labels = c("q<0.001", "0.001-0.01", "0.01-0.05", ">=0.05"))
QCOL <- c("q<0.001" = "#A93226", "0.001-0.01" = "#E87D1E",
          "0.01-0.05" = "#1B9E8F", ">=0.05" = "#C9C9C9")

tile <- data.frame()
for (i in seq_len(NP)) for (j in seq_len(NP)) if (i < j) {
  tile <- rbind(tile, data.frame(x = j, y = NP + 1 - i,
                                 rho = M[i, j], p = PM[i,j], q = Q[i, j]))
}
tile$star <- with(tile,ifelse(p<1e-4,'****',ifelse(p<.001,'***',ifelse(p<.01,'**',ifelse(p<.05,'*','')))))
write.table(tile,file.path(OUT,'heatmap_spearman_tests.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
tile$isz  <- 0.18 + 0.72 * abs(tile$rho)

XMIN <- -0.15; XMAX <- NP + 7.4
YMIN <- -1.8; YMAX <- NP + 4.6   # headroom above the rotated column labels:
node <- c(x = 0.15 + 0.05 * (XMAX - XMIN), y = 0.90 + 0.10 * (YMAX - YMIN))
seg <- data.frame(x = node[["x"]], y = node[["y"]],
                  xend = seq_len(NP) + 0.5, yend = NP + 1 - seq_len(NP),
                  row_idx = seq_len(NP))
seg <- cbind(seg, env[match(seg$row_idx, match(env$ph, PH)), c("R2", "q_BH")])
seg$qb <- qbin(seg$q_BH)
seg$lwd <- 0.30 + 2.2 * seg$R2 / max(seg$R2)
ROWLAB <- data.frame(x = NP + 0.75, y = NP + 1 - seq_len(NP), lab = LAB[PH])
CLAB <- c("Age", "Shannon", "Richness", "pH", "Hydration", "Sebum", "Porphyrins", "Pores", "Smoothness", "Brown spots", "Wrinkles", "Elasticity", "Ultrasound", "Texture", "TEWL")
COLLAB <- data.frame(x = seq_len(NP) + 0.1, y = NP + 0.82, lab = CLAB)

FS <- 1.01
LEGH <- c(q = "BH q", w = "Partial R2", r = "Spearman rho")
XSHIFT <- 23.0                           # move legend data x into the gutter
qdf <- data.frame(x = 0, xend = 1, y = c(13.1, 12.3, 11.5, 10.7),
                  lab = c("q<0.001", "0.001-0.01", "0.01-0.05", ">=0.05"),
                  txt = c("q < 0.001", "0.001 - 0.01", "0.01 - 0.05", ">= 0.05"))
qdf$lw <- 2.4
wvals <- sort(seg$R2)[c(1, round(length(seg$R2) / 2), length(seg$R2))]
wdf <- data.frame(x = 0, xend = 1, y = c(8.4, 7.4, 6.4),
                  lab = sprintf("R2 = %.2f", wvals))
wdf$lw <- 0.30 + 2.2 * wvals / max(seg$R2)
rbar <- data.frame(x = 0.85, y = seq(4.7, 0.9, length.out = 120),
                   rho = seq(1, -1, length.out = 120))
LEGXMAX <- XSHIFT + 5.4

pA <- ggplot() +
  geom_curve(data = seg,
             aes(x = x, y = y, xend = xend, yend = yend, colour = qb, linewidth = lwd),
             curvature = 0.16, lineend = "round") +
  geom_tile(data = tile, aes(x = x, y = y), fill = "white",
            colour = "grey80", linewidth = 0.4) +
  geom_tile(data = tile, aes(x = x, y = y, width = isz, height = isz, fill = rho),
            colour = NA) +
  geom_text(data = tile, aes(x = x, y = y, label = star), size = 2.1 * FS,
            colour = "grey15") +
  geom_point(data = seg, aes(x = xend, y = yend, colour = qb), size = 1.5) +
  geom_text(data = ROWLAB, aes(x = x, y = y, label = lab), hjust = 0,
            size = 2.9 * FS, colour = "grey25") +
  geom_text(data = COLLAB, aes(x = x, y = y, label = lab), angle = 90,
            hjust = 0, vjust = 0.5, size = 2.5 * FS, colour = "grey25") +
  geom_point(data = data.frame(x = node[["x"]], y = node[["y"]]), aes(x, y),
             shape = 21, fill = "grey35", colour = "white", size = 3.2) +
  annotate("text", x = node[["x"]] - 0.1, y = -0.75, hjust = 0,
           size = 3.05 * FS, colour = "grey35", fontface = "bold",
           lineheight = 0.9, label = "Microbiome structure\nRobust Aitchison (3 axes)") +
  geom_text(data = data.frame(x = XSHIFT - 0.1, y = 13.9, lab = LEGH[["q"]]),
            aes(x, y, label = lab), hjust = 0, size = 2.7 * FS, fontface = "bold",
            colour = "grey25") +
  geom_segment(data = qdf, aes(x = x + XSHIFT, xend = xend + XSHIFT, y = y,
                               yend = y, colour = lab),
               linewidth = 2.4, lineend = "round") +
  geom_text(data = qdf, aes(x = 1.35 + XSHIFT, y = y, label = txt), hjust = 0,
            size = 2.6 * FS, colour = "grey25") +
  geom_text(data = data.frame(x = XSHIFT - 0.1, y = 9.3, lab = LEGH[["w"]]),
            aes(x, y, label = lab), hjust = 0, size = 2.7 * FS, fontface = "bold",
            colour = "grey25") +
  geom_segment(data = wdf, aes(x = x + XSHIFT, xend = xend + XSHIFT, y = y, yend = y),
               colour = "grey45", linewidth = unique(wdf$lw), lineend = "round") +
  geom_text(data = wdf, aes(x = 1.35 + XSHIFT, y = y, label = lab), hjust = 0,
            size = 2.6 * FS, colour = "grey25") +
  geom_text(data = data.frame(x = XSHIFT - 0.1, y = 5.5, lab = LEGH[["r"]]),
            aes(x, y, label = lab), hjust = 0, size = 2.7 * FS, fontface = "bold",
            colour = "grey25") +
  geom_tile(data = rbar, aes(x = x + XSHIFT, y = y, fill = rho), width = 0.6,
            height = diff(range(rbar$y)) / 119) +
  geom_text(data = data.frame(x = 1.30 + XSHIFT, y = c(4.7, 2.8, 0.9),
                              lab = c("1", "0", "-1")),
            aes(x, y, label = lab), hjust = 0, size = 2.6 * FS, colour = "grey25") +
  annotate('text',x=XSHIFT-.1,y=-.2,label='Spearman p\n* <0.05; ** <0.01\n*** <0.001; **** <0.0001',
    hjust=0,vjust=.5,size=2.3*FS,colour='grey25') +
  scale_colour_manual(values = QCOL, drop = FALSE, guide = "none") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1), guide = "none") +
  scale_linewidth_identity() +
  scale_x_continuous(limits = c(XMIN, LEGXMAX), expand = c(0, 0)) +
  scale_y_continuous(limits = c(YMIN, YMAX), expand = c(0, 0)) +
  coord_fixed(ratio = 1) +
  labs(tag = "A") +
  theme_void(base_size = 9 * FS) +
  theme(plot.tag = TAG, plot.margin = margin(4, 4, 4, 4))


pB<-pB+labs(title=paste0('Age-phenotype-taxon display: ',nrow(E$env),' pairs'))+theme(plot.title=element_text(size=10,hjust=.5))
pC<-pC+labs(title=paste0('Age-taxon-phenotype display: ',nrow(E$micro),' pairs'))+theme(plot.title=element_text(size=10,hjust=.5))
left<-plot_grid(pA,pC,ncol=1,rel_heights=c(.52,.48))
fig<-plot_grid(plot_grid(left,pB,ncol=2),LEG_BC,ncol=1,rel_heights=c(9.2,1.15))
write.table(bind_rows(TD_B$nodes,TD_C$nodes),file.path(OUT,'node_annotation_audit.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
ggsave(file.path(OUT,'Figure_5_v0.6.pdf'),fig,device=function(filename,...) {if(capabilities('aqua')) grDevices::quartz(type='pdf',file=filename,...) else grDevices::cairo_pdf(filename=filename,...)},width=12,height=10.7,bg='white')
writeLines(capture.output(sessionInfo()),file.path(OUT,'R_sessionInfo.txt'))
