################################################################################
# SCRIPTS FOR THE AMF METABARCODING ANALYSES IN BALDUCCI ET AL. (2026)
#
#
# Article title: Sympatric palms rewire their partnership with mycorrhizal
#                fungi
#
# Authors (scripts): Marco G. Balducci
#
# Authors (manuscript): Marco G. Balducci, Soon-Jae Lee, Theodore S. Brook,
#          Kyle Macleod, Roger Butlin, Martin Bidartondo, Colin G.N. Turnbull,
#          Ian Sanders, Ian J. Hutton, Vincent Savolainen
################################################################################


################################################################################
# SCRIPT 6: H1A-H1C ANALYSES
#
# Description:
#   All analyses for hypotheses H1a-H1c, run on the final analysis workspace
#   (LSUgated_setup.RData, Stage 5i): VT/LVT feature table (134 features x 513
#   samples), split family taxonomy, md$site_clean (11 volcanic / 6 calcarenite
#   focal sites). Each section runs in its own local() scope; outputs go to
#   HYP_OUT (results/hypotheses_LSUgated).
#
#     H1a  root vs soil, per host x substrate
#          - dbRDA + PERMANOVA (lat+long, within-site permutations)   Fig. 1d-f
#          - per-VT root/soil preference (Welch t, BH); all 134 VTs   Supp. Fig. 1, Table 2
#     H1b  H. belmoreana vs H. forsteriana, volcanic roots
#          - PERMANOVA, permutations restricted within sites          Fig. 2
#          - per-VT host preference + phylogenetic signal (Cmean)     Supp. Fig. 2, Table 3
#     H1c  H. forsteriana roots, volcanic vs calcarenite
#          - site-level PERMANOVA (site means; lat+long) + dispersion Fig. 3
#          - colonisation (qPCR) and VT richness                      Supp. Fig. 3
#          - VT fate: retained / lost / gained, soil availability     Supp. Table 4
#          - phylogenetic signal in VT loss (Cmean)
#          - four-compartment LSU phylogeny                           Supp. Fig. 4
#          - retained-VT differential abundance (ALDEx2)              Supp. Fig. 5, Table 5
#
#   Software: R 4.4.2 (dplyr, ggplot2, patchwork, vegan, permute, ggrepel, readxl,
#   ape, phytools, adephylo, phylobase, ALDEx2).
#
#   The maps (Fig. 1a, Supp. Fig. 6) were drawn in QGIS and have no script.
#
# Input files required:
#   - data/LSUgated_setup.RData
#   - data/feature_tree_LSU.nwk
#   - data/root_qPCR_reads_abund.xlsx
#
# Output:
#   - results/hypotheses_LSUgated/ (figures and supplementary tables)
################################################################################


# ==============================================================================
# 1. SETUP
# ==============================================================================
# Run from the project folder: setwd("path/to/project"). Inputs (from Stage 5
# or the data deposit) in data/; outputs written to results/hypotheses_LSUgated.
WS_FILE   <- "data/LSUgated_setup.RData"        # analysis workspace (Stage 5)
TREE_FILE <- "data/feature_tree_LSU.nwk"        # feature-level LSU tree (Stage 5f)
QPCR_FILE <- "data/root_qPCR_reads_abund.xlsx"  # root qPCR (AMF and total DNA)
OUT_DIR   <- "results/hypotheses_LSUgated"

load(WS_FILE)
HYP_OUT <- OUT_DIR
dir.create(HYP_OUT, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(vegan); library(patchwork); library(permute)
})

# ==============================================================================
# 2. Shared helpers
# ==============================================================================
SITE_COL <- "site_clean"

site_of <- function(meta) {
  if (!SITE_COL %in% names(meta))
    stop(sprintf("Site column '%s' not found. Columns: %s",
                 SITE_COL, paste(names(meta), collapse = ", ")))
  s <- factor(meta[[SITE_COL]])
  if (nlevels(s) < 2) stop("SITE_COL has < 2 levels in this subset -- check the column.")
  s
}

make_ctrl <- function(site, scheme = c("within_site", "between_site"), nperm = 999) {
  scheme <- match.arg(scheme)
  site <- factor(site)
  if (scheme == "within_site")
    how(blocks = site, nperm = nperm)
  else
    how(within = Within(type = "none"),
        plots  = Plots(strata = site, type = "free"),
        nperm  = nperm)
}

# display-only: collapse the two unresolved bins into "Unresolved" in legends
fam_display <- function(x) {
  x <- as.character(x)
  x[x %in% c("Glomerales_unresolved", "AMF_unresolved", "Unassigned")] <- "Unresolved"
  x
}
make_fam_col_fig <- function(fc) {
  fc <- fc[!names(fc) %in% c("Glomerales_unresolved", "AMF_unresolved", "Unassigned")]
  c(fc, Unresolved = "grey70")
}

# figure theme (H1a, H1b and H1c ordinations)
theme_nee <- function(base = 11) theme_bw(base_size = base, base_family = "Helvetica") %+replace% theme(
  panel.grid    = element_blank(),
  panel.border  = element_rect(fill = NA, colour = "grey30", linewidth = .4),
  axis.ticks    = element_line(colour = "grey30", linewidth = .3),
  axis.text     = element_text(colour = "grey20", size = base - 1),
  axis.title    = element_text(colour = "grey15", size = base + 2),
  plot.title    = element_text(face = "bold", size = base + 2, hjust = 0, margin = margin(b = 2)),
  plot.subtitle = element_text(size = base - 1, colour = "grey30", hjust = 0, margin = margin(b = 3)),
  legend.position = "bottom", legend.title = element_blank(),
  legend.text   = element_text(size = base))

# site-level PERMANOVA: Hellinger site means, treatment +/- lat+long (H1c)
site_level_permanova <- function(m, meta, trt_col, nperm = 999, seed = 1) {
  stopifnot(all(meta$sample_otu %in% colnames(m)))
  sites <- as.character(site_of(meta))
  hel   <- vegan::decostand(t(m[, meta$sample_otu, drop = FALSE]), "hellinger")
  idx   <- split(seq_len(nrow(meta)), sites)
  um    <- t(vapply(idx, function(ii) colMeans(hel[ii, , drop = FALSE]), numeric(ncol(hel))))
  sm    <- data.frame(site = names(idx),
                      lat  = vapply(idx, function(ii) mean(meta$lat[ii]),  numeric(1)),
                      long = vapply(idx, function(ii) mean(meta$long[ii]), numeric(1)),
                      trt  = vapply(idx, function(ii) as.character(meta[[trt_col]][ii])[1], character(1)),
                      n    = lengths(idx), stringsAsFactors = FALSE)
  d_site <- vegan::vegdist(um, "bray")
  set.seed(seed); ad_cond <- vegan::adonis2(d_site ~ lat + long + trt, data = sm, by = "margin", permutations = nperm)
  set.seed(seed); ad_raw  <- vegan::adonis2(d_site ~ trt,              data = sm, by = "margin", permutations = nperm)
  list(cond = ad_cond, raw = ad_raw, sm = sm, n_sites = nrow(sm))
}


# ==============================================================================
# 3. H1a - root vs soil ordination (Fig. 1d-f)
# ==============================================================================
# Per host x substrate (Hb-vol, Hf-vol, Hf-cal): dbRDA (capscale) on
# Hellinger/Bray-Curtis VT abundances conditioned on lat+long; PERMANOVA
# (lat + long + compartment, marginal) with permutations restricted within
# sites. Output: H1a_compartment_VT_clean_LSUgated.pdf + R2/P printout.
local({
cmp_shape <- c(soil = 1, root = 16)   # root = filled circle, soil = open circle
pfc <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
use_repel <- requireNamespace("ggrepel", quietly = TRUE)
ctx <- c("Hb-vol","Hf-vol","Hf-cal")
gen_vt  <- setNames(feat_tax$genus, feat_tax$feature)
gen_asv <- setNames(amf$genus_clean, amf$ASV_ID)

# fit one context: dbRDA + within-site PERMANOVA
fit_ctx <- function(g, counts){
  meta <- md %>% filter(group_chr == g, compartment %in% c("soil","root"),
                        sample_otu %in% colnames(counts), !is.na(group_chr))
  m   <- counts[, meta$sample_otu]; m <- m[rowSums(m) > 0, , drop = FALSE]
  hel <- vegan::decostand(t(m), "hellinger")
  mod <- vegan::capscale(hel ~ compartment + Condition(lat + long),
                         data = meta, distance = "bray")
  sites <- as.data.frame(vegan::scores(mod, "sites", choices = 1:2, scaling = 2))
  names(sites) <- c("AX1","AX2")
  sites$compartment <- factor(meta$compartment, c("soil","root"))
  spc <- as.data.frame(vegan::scores(mod, "species", choices = 1:2, scaling = 2))
  names(spc) <- c("AX1","AX2")
  spc$w <- rowSums(m)[rownames(spc)]
  ctrl <- make_ctrl(site_of(meta), "within_site")
  a <- adonis2(vegan::vegdist(hel, "bray") ~ lat + long + compartment,
               data = meta, by = "margin", permutations = ctrl)
  list(sites = sites, spc = spc,
       st = c(R2 = a["compartment","R2"], P = a["compartment","Pr(>F)"]))
}

# one panel
panel_from <- function(fit, g, gen_of, overlay){
  sites <- fit$sites
  p <- ggplot() +
    geom_vline(xintercept = 0, colour = "grey88", linewidth = .3) +
    geom_hline(yintercept = 0, colour = "grey88", linewidth = .3) +
    geom_point(data = sites, aes(AX1, AX2, shape = compartment),
               colour = "black", stroke = .5, size = 1.9, alpha = .85) +
    scale_shape_manual(values = cmp_shape, name = NULL) +
    labs(title = g, x = "CAP1 (root vs soil)", y = "MDS1") + theme_nee()
  if (overlay){
    spc <- fit$spc; spc$gen <- gen_of[rownames(spc)]
    gsc <- spc %>% filter(!is.na(gen)) %>% group_by(gen) %>%
      summarise(AX1 = weighted.mean(AX1, w), AX2 = weighted.mean(AX2, w),
                tot = sum(w), .groups = "drop") %>%
      arrange(desc(tot)) %>% slice_head(n = 10)
    if (nrow(gsc) > 0){
      mult <- 0.75 * max(abs(c(sites$AX1, sites$AX2))) / max(abs(c(gsc$AX1, gsc$AX2)))
      gsc$AX1 <- gsc$AX1 * mult; gsc$AX2 <- gsc$AX2 * mult
      lab <- if (use_repel)
        ggrepel::geom_text_repel(data = gsc, aes(AX1, AX2, label = gen), size = 3.0,
                                 fontface = "italic", colour = "grey10", max.overlaps = 20,
                                 seed = 1, min.segment.length = 0)
      else geom_text(data = gsc, aes(AX1, AX2, label = gen), size = 3.0,
                     fontface = "italic", colour = "grey10")
      p <- p + lab
    }
  }
  p
}

# build both (clean + genus-overlay) figures for a table level
build_level <- function(level, counts, gen_of){
  fits <- setNames(lapply(ctx, function(g) fit_ctx(g, counts)), ctx)
  for (ov in FALSE){                       # clean figure only (no genus overlay)
    panels <- lapply(ctx, function(g) panel_from(fits[[g]], g, gen_of, ov))
    fig <- wrap_plots(panels, nrow = 1) + plot_layout(guides = "collect") +
      plot_annotation(tag_levels = "a") &
      theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 13))
    f <- file.path(HYP_OUT, sprintf("H1a_compartment_%s_%s_LSUgated.pdf",
                                    level, if (ov) "genus" else "clean"))
    ggsave(f, fig, width = 12, height = if (ov) 4.9 else 4.6)
    cat("wrote", f, "\n")
  }
  invisible(sapply(fits, function(z) z$st))
}

h1a_vt  <- build_level("VT",  vt_amf,  gen_vt)   # -> H1a_compartment_VT_clean_LSUgated.pdf

cat("\nH1a compartment R2 / P per context:\n")
print(round(h1a_vt, 4))
})


# ==============================================================================
# 4. H1a - per-VT root vs soil preference (Supp. Fig. 1, Supp. Table 2)
# ==============================================================================
# Welch t-test on log2(relative abundance + 1e-4), roots vs soils, per VT
# detected in >= 5 samples; BH within each group. Figure shows VTs significant
# in >= 1 group; H1a_VT_forest_LSUgated.csv lists all tested VTs.
# TableS2_VTs.csv lists all 134 VTs with their detections per group (parental
# groups, hybrids, non-palm soils) and the test results where tested.
local({
ctx <- c("Hb-vol", "Hf-vol", "Hf-cal"); ps <- 1e-4
MIN_NONZERO <- 5
ft <- as.data.frame(feat_tax[!duplicated(feat_tax$feature), ]); rownames(ft) <- ft$feature

# helpers (not stored in the workspace)
if (!exists("fam_display")) {
  fam_display <- function(x) { x <- as.character(x)
  x[is.na(x) | x %in% c("", "Unassigned", "AMF_unresolved", "Glomerales_unresolved")] <- "Unresolved"
  x }
}
if (!exists("make_fam_col_fig")) {
  make_fam_col_fig <- function(fc) {
    fc <- fc[!names(fc) %in% c("AMF_unresolved", "Glomerales_unresolved", "Unassigned", "")]
    c(fc, Unresolved = "grey70") }
}
fam_col_fig <- make_fam_col_fig(fam_col)

theme_nee <- function(base = 9) theme_bw(base_size = base, base_family = "Helvetica") %+replace% theme(
  panel.grid = element_blank(),
  panel.border = element_rect(fill = NA, colour = "grey30", linewidth = .4),
  axis.ticks = element_line(colour = "grey30", linewidth = .3),
  axis.text.y = element_text(colour = "grey20", size = base - 3.2, hjust = 1),
  axis.text.x = element_text(colour = "grey20"),
  strip.background = element_rect(fill = "grey95", colour = NA),
  strip.text = element_text(face = "bold", size = base),
  plot.title = element_text(face = "bold", size = base + 1, hjust = 0),
  legend.position = "bottom", legend.title = element_text(size = base - 1, face = "bold"),
  legend.text = element_text(size = base - 2),
  plot.caption = element_text(size = base - 2.6, colour = "grey40", hjust = 0))

# label ladders
# plain version (for the CSV, human-readable):
label_plain <- function(features) {
  g <- ft[features, "genus"]; fa <- ft[features, "family"]
  base <- ifelse(!is.na(g) & !g %in% c("", "Unassigned", "AMF_unresolved"), g,
                 ifelse(!is.na(fa) & !fa %in% c("", "AMF_unresolved", "Unassigned", "Glomerales_unresolved"),
                        paste0(fa, " sp."), ""))
  ifelse(base == "", paste0("Unresolved (", features, ")"), paste0(base, " (", features, ")"))
}
# plotmath version (for the axis: italic genus, upright code). Returns a string
# that parse(text=) turns into an expression. Family names are NOT italicised.
label_expr <- function(features) {
  vapply(features, function(f) {
    g  <- ft[f, "genus"]; fa <- ft[f, "family"]
    code <- paste0('"(', f, ')"')                       # upright, literal (VTX00000)
    ok_g  <- !is.na(g)  && !g  %in% c("", "Unassigned", "AMF_unresolved")
    ok_fa <- !is.na(fa) && !fa %in% c("", "AMF_unresolved", "Unassigned", "Glomerales_unresolved")
    if (ok_g)  return(paste0("italic(", g, ")~", code))          # italic genus
    if (ok_fa) return(paste0('"', fa, ' sp."~', code))           # upright family sp.
    paste0('"Unresolved"~', code)                                # upright "Unresolved (VTX..)"
  }, character(1), USE.NAMES = FALSE)
}

# forest, per context
forest <- do.call(rbind, lapply(ctx, function(g) {
  meta <- md %>% dplyr::filter(group_chr == g, compartment %in% c("soil", "root"),
                               sample_otu %in% colnames(vt_amf), !is.na(group_chr))
  m <- as.matrix(vt_amf)[, meta$sample_otu, drop = FALSE]
  m <- m[rowSums(m) > 0, , drop = FALSE]
  gr <- sweep(m, 2, colSums(m), "/")
  rs <- meta$sample_otu[meta$compartment == "root"]
  ss <- meta$sample_otu[meta$compartment == "soil"]
  do.call(rbind, lapply(rownames(gr), function(vn) {
    rv <- gr[vn, rs]; sv <- gr[vn, ss]
    if (sum(rv > 0) + sum(sv > 0) < MIN_NONZERO) return(NULL)
    tt <- tryCatch(t.test(log2(rv + ps), log2(sv + ps)), error = function(e) NULL)
    if (is.null(tt)) return(NULL)
    data.frame(context = g, feature = vn,
               root_relabund_pct = 100 * mean(rv), soil_relabund_pct = 100 * mean(sv),
               est = unname(tt$estimate[1] - tt$estimate[2]),
               lo = tt$conf.int[1], hi = tt$conf.int[2], p = tt$p.value)
  }))
}))

forest$p_adj <- ave(forest$p, forest$context, FUN = function(x) p.adjust(x, "BH"))
forest$sig   <- forest$p_adj < 0.05
forest$starx <- ifelse(forest$est >= 0, forest$hi, forest$lo) + ifelse(forest$est >= 0, .2, -.2)
forest$label_clean <- label_plain(forest$feature)     # plain, for CSV
forest$label_expr  <- label_expr(forest$feature)      # plotmath, for axis

fd  <- fam_display(ft[forest$feature, "family"])
unk <- setdiff(unique(fd), names(fam_col_fig))
if (length(unk)) fd[fd %in% unk] <- "Unresolved"
forest$family <- factor(fd, levels = names(fam_col_fig))

# keep only VTs significant in >=1 context
sig_any  <- unique(forest$feature[forest$sig])
n_tested <- length(unique(forest$feature))
forest_all <- forest
forest     <- forest[forest$feature %in% sig_any, ]
cat(sprintf("VTs tested: %d | significant in >=1 context: %d | dropped: %d\n",
            n_tested, length(sig_any), n_tested - length(sig_any)))

# order by family, then mean effect; key the y-axis on FEATURE
# We map feature -> plotmath expression via a labeller, so ordering uses a
# stable key (feature) and the italic rendering is applied at draw time.
ordf <- forest %>% dplyr::group_by(feature, family) %>%
  dplyr::summarise(m = mean(est), .groups = "drop") %>% dplyr::arrange(family, m)
forest$feature <- factor(forest$feature, levels = rev(ordf$feature))
forest$context <- factor(forest$context, ctx)
nv <- nlevels(forest$feature)

# labeller: feature level -> parsed italic-genus expression
feat_to_expr <- setNames(label_expr(levels(forest$feature)), levels(forest$feature))
y_labeller <- function(feat) parse(text = feat_to_expr[feat])

p <- ggplot(forest, aes(est, feature, colour = family)) +
  geom_vline(xintercept = 0, colour = "grey45", linewidth = .4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = .35, alpha = .85) +
  geom_point(size = 1.3) +
  geom_text(data = subset(forest, sig), aes(x = starx, y = feature, label = "*"),
            inherit.aes = FALSE, size = 3.6, vjust = .75, colour = "grey15") +
  scale_colour_manual(values = fam_col_fig, na.value = "grey70", name = "Family") +
  scale_y_discrete(labels = y_labeller) +
  facet_wrap(~ context, nrow = 1, labeller = as_labeller(
    c("Hb-vol" = "italic('H. belmoreana')",
      "Hf-vol" = "italic('H. forsteriana')~'(on volcanic soil)'",
      "Hf-cal" = "italic('H. forsteriana')~'(on calcarenite soil)'"),
    default = label_parsed)) +
  labs(x = expression("log"[2]*" fold change (root vs soil)"),
       y = "Virtual taxon",
       caption = sprintf("Virtual taxa significant (BH < 0.05) in at least one group are shown (%d of %d tested); all tested taxa are listed in the sidecar table. A missing point indicates the taxon was not testable in that group.",
                         length(sig_any), n_tested)) +
  theme_nee() + theme(legend.position = "left", legend.direction = "vertical") +
  guides(colour = guide_legend(ncol = 1))

# "soil-favoured" / "root-favoured" labels at the top of EACH facet
xr_max <- max(abs(c(forest$lo, forest$hi)), na.rm = TRUE)
side_df <- do.call(rbind, lapply(ctx, function(g) data.frame(
  context = factor(g, ctx),
  x = c(-xr_max*0.98, xr_max*0.98),
  y = nv + 0.7,
  label = c("soil-favoured", "root-favoured"),
  hjust = c(0, 1))))
p <- p +
  geom_text(data = side_df, aes(x = x, y = y, label = label, hjust = hjust),
            inherit.aes = FALSE, vjust = 0, size = 2.6, fontface = "italic",
            colour = "grey35") +
  coord_cartesian(ylim = c(1, nv + 1.6), clip = "off")

ggsave(file.path(HYP_OUT, "H1a_VT_forest_LSUgated.pdf"), p,
       width = 12, height = max(6, nv * 0.135), limitsize = FALSE)

forest_all$shown_in_figure <- forest_all$feature %in% sig_any
write.csv(forest_all %>% dplyr::mutate(dplyr::across(c(est, lo, hi, root_relabund_pct, soil_relabund_pct),
                                                     ~ round(., 3)), p_adj = signif(p_adj, 3)) %>%
            dplyr::select(context, feature, label_clean, family,
                          root_relabund_pct, soil_relabund_pct, est, lo, hi, p_adj, sig,
                          shown_in_figure),
          file.path(HYP_OUT, "H1a_VT_forest_LSUgated.csv"), row.names = FALSE)

# summaries
root_all <- forest %>% dplyr::filter(sig, est > 0) %>%
  dplyr::count(feature, label_clean) %>% dplyr::filter(n == 3)
soil_all <- forest %>% dplyr::filter(sig, est < 0) %>%
  dplyr::count(feature, label_clean) %>% dplyr::filter(n == 3)
cat(sprintf("\nForest: %d VTs plotted of %d tested.\n", nv, n_tested))
cat(sprintf("Root-enriched in ALL 3 groups (%d): %s\n", nrow(root_all),
            paste(root_all$label_clean, collapse = "; ")))
cat(sprintf("Soil-enriched in ALL 3 groups (%d): %s\n", nrow(soil_all),
            paste(soil_all$label_clean, collapse = "; ")))
cat("\nwrote H1a_VT_forest_LSUgated.pdf + H1a_VT_forest_LSUgated.csv\n")

# Supp. Table 2: every VT/LVT feature, with the root vs soil tests where tested
allf <- rownames(vt_amf)
grps <- c(ctx, "hybrid", "nopalm")
n_det <- sapply(grps, function(g) {
  s <- intersect(md$sample_otu[md$group_chr == g & !is.na(md$group_chr)], colnames(vt_amf))
  rowSums(as.matrix(vt_amf)[allf, s, drop = FALSE] > 0)
})
colnames(n_det) <- paste0("n_samples_", grps)
tab2 <- data.frame(feature = allf, label = label_plain(allf),
                   family = ft[allf, "family"], genus = ft[allf, "genus"],
                   type = ifelse(grepl("^LVT", allf), "local VT", "MaarjAM VT"),
                   n_det, check.names = FALSE, stringsAsFactors = FALSE)
tab2$in_parental_samples <- rowSums(n_det[, paste0("n_samples_", ctx), drop = FALSE]) > 0
res <- forest_all[, c("context", "feature", "est", "p_adj")]
res$est <- round(res$est, 3); res$p_adj <- signif(res$p_adj, 3)
wide <- reshape(res, idvar = "feature", timevar = "context", direction = "wide")
names(wide) <- sub("^est\\.", "log2FC_root_vs_soil_", sub("^p_adj\\.", "p_adj_", names(wide)))
tab2 <- merge(tab2, wide, by = "feature", all.x = TRUE, sort = FALSE)
tab2 <- tab2[order(tab2$family, tab2$feature), ]
write.csv(tab2, file.path(HYP_OUT, "TableS2_VTs.csv"), row.names = FALSE)
cat(sprintf("TableS2_VTs.csv: %d VTs | in parental samples %d | not in parental samples %d\n",
            nrow(tab2), sum(tab2$in_parental_samples), sum(!tab2$in_parental_samples)))
})


# ==============================================================================
# 5. H1b - species, volcanic roots (Fig. 2)
# ==============================================================================
# PERMANOVA (lat + long + species, marginal) on Hellinger/Bray-Curtis VT
# abundances, species labels permuted WITHIN sites (species co-occur at 5 of
# 11 volcanic sites). Ordination (capscale | lat+long) is display only.
# Output: H1b_species_restricted_stats.csv, H1b_species_ordination_roots_LSUgated.pdf
local({
UNIT <- "VT"; mat_all <- if (UNIT == "ASV") asv_amf else vt_amf
VOLC_GRPS <- c("Hb-vol", "Hf-vol")
sp_lab  <- c("Hb-vol" = "H. belmoreana", "Hf-vol" = "H. forsteriana")
spp_col <- c("H. belmoreana" = "#c0392bff", "H. forsteriana" = "#2e5ea8ff")
spp_shape <- c("H. belmoreana" = 21, "H. forsteriana" = 21)

keep <- md$sample_otu %in% colnames(mat_all) & !is.na(md$group_chr) &
  md$group_chr %in% VOLC_GRPS & md$compartment == "root" & !is.na(md$lat) & !is.na(md$long)
meta <- md[keep, , drop = FALSE]
m <- as.matrix(mat_all)[, meta$sample_otu, drop = FALSE]; m <- m[rowSums(m) > 0, , drop = FALSE]
meta$species <- factor(sp_lab[as.character(meta$group_chr)], levels = c("H. belmoreana", "H. forsteriana"))
meta$site_blk <- factor(meta[[SITE_COL]])

# within-site restricted PERMANOVA (the reported statistic)
hel <- vegan::decostand(t(m), "hellinger")
d   <- vegan::vegdist(hel, "bray")
ctrl <- how(blocks = meta$site_blk, nperm = 999)
set.seed(1); ad_cond <- vegan::adonis2(d ~ lat + long + species, data = meta, by = "margin", permutations = ctrl)
set.seed(1); ad_raw  <- vegan::adonis2(d ~ species,             data = meta, by = "margin", permutations = ctrl)
r2_c <- ad_cond["species","R2"]; p_c <- ad_cond["species","Pr(>F)"]
r2_r <- ad_raw ["species","R2"]; p_r <- ad_raw ["species","Pr(>F)"]

# site structure for reporting
tt <- table(meta$site_blk, meta$species)
n_sites <- nrow(tt); n_mixed <- sum(rowSums(tt > 0) > 1)
n_hb <- sum(meta$species == "H. belmoreana"); n_hf <- sum(meta$species == "H. forsteriana")

cat(sprintf("H1b within-site restricted PERMANOVA: species R2 = %.3f, P = %.3f (space-ctrl) | raw R2 = %.3f, P = %.3f\n",
            r2_c, p_c, r2_r, p_r))
cat(sprintf("  n = %d Hb + %d Hf roots across %d volcanic sites (%d containing both species)\n",
            n_hb, n_hf, n_sites, n_mixed))

write.csv(data.frame(
  test = c("within_site_restricted_space_controlled","within_site_restricted_raw"),
  unit = UNIT, R2 = c(r2_c, r2_r), P = c(p_c, p_r),
  n_belmoreana = n_hb, n_forsteriana = n_hf, n_sites = n_sites, n_sites_both_species = n_mixed),
  file.path(HYP_OUT, "H1b_species_restricted_stats.csv"), row.names = FALSE)

# ordination for the FIGURE (display only; capscale conditioned on space)
cap <- vegan::capscale(d ~ species + Condition(lat + long), data = meta)
sc <- as.data.frame(vegan::scores(cap, display = "sites", choices = c(1, 2)))
names(sc)[1:2] <- c("CAP1", "MDS1"); sc$sample_otu <- rownames(sc)
sc <- merge(sc, meta[, c("sample_otu", "species")], by = "sample_otu")
lab <- sprintf("Roots  |  species R2 = %.3f, P = %.3f (within-site restricted; n = %d, %d sites)",
               r2_c, p_c, nrow(meta), n_sites)
cap_pct <- 100 * cap$CCA$eig[1] / cap$tot.chi; mds_pct <- 100 * cap$CA$eig[1] / cap$tot.chi
xlab <- sprintf("CAP1 (between species, %.1f%%)", cap_pct); ylab <- sprintf("MDS1 (%.1f%%)", mds_pct)
xlim_c <- range(sc$CAP1) + c(-0.05, 0.05) * diff(range(sc$CAP1))

main <- ggplot(sc, aes(CAP1, MDS1, fill = species, shape = species)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey85") + geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey85") +
  geom_point(size = 2.8, colour = "grey20", stroke = 0.3, alpha = 0.9) +
  scale_fill_manual(values = spp_col, name = "Species") + scale_shape_manual(values = spp_shape, name = "Species") +
  coord_cartesian(xlim = xlim_c) + labs(x = xlab, y = ylab) +
  theme_nee() + theme(legend.text = element_text(face = "italic"))
dens <- ggplot(sc, aes(CAP1, fill = species, colour = species)) +
  geom_density(alpha = 0.4, linewidth = 0.3) + scale_fill_manual(values = spp_col) + scale_colour_manual(values = spp_col) +
  coord_cartesian(xlim = xlim_c) + theme_void() + theme(legend.position = "none")
combo <- dens / main + plot_layout(heights = c(1, 5))
pdf(file.path(HYP_OUT, "H1b_species_ordination_roots_LSUgated.pdf"), width = 5.4, height = 5.0); print(combo); dev.off()
cat("done -> H1b_species_ordination_roots_LSUgated.pdf\n")
})


# ==============================================================================
# 6. H1b - per-VT host preference and phylogenetic signal (Supp. Fig. 2, Supp. Table 3)
# ==============================================================================
# Per VT: Welch t-test of log2 relative abundance, H. forsteriana vs
# H. belmoreana (VTs detected in >= 5 roots), BH. Phylogenetic signal in the
# log2 fold change on the feature LSU tree: Abouheif Cmean (headline;
# fold changes winsorised at +/-4), Blomberg K and Pagel lambda (sensitivity);
# 20 polytomy resolutions.
local({
for (pkg in c("ape","phytools","adephylo","phylobase"))
  if (!requireNamespace(pkg, quietly = TRUE)) stop(sprintf("install.packages('%s')", pkg))
suppressPackageStartupMessages(library(ape))

if (!exists("vt_amf")) load(WS_FILE)

TREE  <- TREE_FILE
EPS   <- 1e-4
WINS  <- 4                    # winsorise |log2FC| for signal tests only
VOLC  <- c("Hb-vol", "Hf-vol")
sp_lab <- c("Hb-vol" = "H. belmoreana", "Hf-vol" = "H. forsteriana")

# text sizing
# NOTE: layout() with >=3 columns silently sets par("cex") to 0.66, so every
# cex below would render at 66% of its value. `par(cex = 1)` is set after
# layout() to defeat that -- these numbers therefore mean what they say.
LAB_CEX  <- 0.95    # tip labels: italic genus + (VT code)
AXIS_CEX <- 1.10    # bottom axis numbers (-6..6) and axis title
SPP_CEX  <- 1.25    # the two species names under the forest
LEG_CEX  <- 1.00    # family legend
PT_CEX   <- 1.05    # forest points (must not be dwarfed by the labels)
CI_LWD   <- 1.5     # forest confidence-interval lines
STAR_CEX <- 1.10    # significance asterisks
ROW_IN   <- 0.18    # inches per tip
RMAR     <- 14      # right margin (lines) to hold "Genus (VTX00000)"
# CRITICAL: the tree, colour strip and forest share one y scale (YL), so their
# BOTTOM and TOP margins must be IDENTICAL. If they differ, the same y value
# lands at a different height in each panel and the points drift off the tips.
BMAR     <- 5       # bottom margin, ALL three aligned panels
TMAR     <- 1       # top margin,    ALL three aligned panels
LEG_W    <- 0.62    # legend panel width (family names must not truncate)
TREE_W   <- 0.75    # tree panel width  (relative)
STRIP_W  <- 0.07    # family colour strip width (relative)
FOREST_W <- 1.75    # forest panel width (relative) -- raise to unsquish the axis
FIG_W    <- 14      # total canvas width (inches)
TICK_N   <- 7       # target number of x-axis ticks

MAIN_SEED    <- 1             # polytomy resolution for drawn tree + headline stats
N_SEED       <- 20            # multi2di resolutions for sensitivity
USE_EDGE_LEN <- FALSE         # FALSE = cladogram (matches topology-only Cmean)

# volcanic roots, both species
keep <- md$sample_otu %in% colnames(vt_amf) & !is.na(md$group_chr) &
  md$group_chr %in% VOLC & md$compartment == "root"
meta <- md[keep, , drop = FALSE]
sp   <- sp_lab[as.character(meta$group_chr)]
is_hf <- sp == "H. forsteriana"; is_hb <- sp == "H. belmoreana"

m   <- vt_amf[, meta$sample_otu, drop = FALSE]
rel <- sweep(m, 2, colSums(m), "/"); rel[is.na(rel)] <- 0
present <- rowSums(m) > 0
rel <- rel[present, , drop = FALSE]

# per-VT host preference: per-sample log2 diff (Hf - Hb) + 95% CI + BH
lr   <- log2(rel + EPS)
detn <- rowSums(rel > 0)
est <- lo <- hi <- pv <- rep(NA_real_, nrow(lr))
for (i in seq_len(nrow(lr))) {
  a <- lr[i, is_hf]; b <- lr[i, is_hb]
  est[i] <- mean(a) - mean(b)                 # Hf - Hb (always defined)
  if (detn[i] >= 5) {
    tt <- tryCatch(stats::t.test(a, b), error = function(e) NULL)
    if (!is.null(tt)) { lo[i] <- tt$conf.int[1]; hi[i] <- tt$conf.int[2]; pv[i] <- tt$p.value }
  }
}
padj <- p.adjust(pv, "BH")
names(est) <- names(lo) <- names(hi) <- names(pv) <- names(padj) <- names(detn) <- rownames(rel)

# taxonomy maps (split families via corrected feat_tax)
fam   <- setNames(feat_tax$family, feat_tax$feature)
genus <- setNames(feat_tax$genus,  feat_tax$feature)

# tree: prune to scored VTs, keep polytomies in tree0
tree0  <- read.tree(TREE)
common <- intersect(tree0$tip.label, names(est))
tree0  <- keep.tip(tree0, common)
tree0$edge.length[is.na(tree0$edge.length) | tree0$edge.length <= 0] <- 1e-8
stopifnot(sum(duplicated(tree0$tip.label)) == 0)   # guard: unique tip labels

resolve_tree <- function(seed) {
  set.seed(seed)
  tr <- multi2di(tree0)
  tr$edge.length[tr$edge.length <= 0] <- 1e-8
  ladderize(tr)
}
tree <- resolve_tree(MAIN_SEED)
tl   <- tree$tip.label
N    <- Ntip(tree)

# phylogenetic signal on MAIN resolution: K, lambda, Cmean
xR <- est[tl]
xW <- pmax(pmin(xR, WINS), -WINS)

sig_stats <- function(tr, x) {
  set.seed(1)
  kk <- phytools::phylosig(tr, x, method = "K",      test = TRUE, nsim = 999)
  ll <- phytools::phylosig(tr, x, method = "lambda", test = TRUE)
  td <- data.frame(trait = x[tr$tip.label]); rownames(td) <- tr$tip.label
  p4 <- suppressWarnings(phylobase::phylo4d(tr, tip.data = td))
  ab <- suppressWarnings(adephylo::abouheif.moran(p4, method = "oriAbouheif", nrepet = 999))
  data.frame(K = as.numeric(kk$K), P_K = as.numeric(kk$P),
             lambda = as.numeric(ll$lambda), P_lambda = as.numeric(ll$P),
             Cmean = as.numeric(ab$obs)[1], P_Cmean = as.numeric(ab$pvalue)[1])
}
s_raw <- sig_stats(tree, xR)
s_win <- sig_stats(tree, xW)
write.csv(rbind(cbind(trait = "raw",        s_raw, n_tips = N),
                cbind(trait = "winsor_pm4", s_win, n_tips = N)),
          file.path(HYP_OUT, "H1b_phylosignal_stats.csv"), row.names = FALSE)

# multi2di polytomy-resolution sensitivity
estW_named <- pmax(pmin(est, WINS), -WINS)
cmean_one <- function(tr) {
  x  <- estW_named[tr$tip.label]
  td <- data.frame(trait = x); rownames(td) <- tr$tip.label
  p4 <- suppressWarnings(phylobase::phylo4d(tr, tip.data = td))
  set.seed(1)
  ab <- suppressWarnings(adephylo::abouheif.moran(p4, method = "oriAbouheif", nrepet = 499))
  c(Cmean = as.numeric(ab$obs)[1], P = as.numeric(ab$pvalue)[1])
}
sens <- as.data.frame(t(vapply(seq_len(N_SEED),
                               function(s) cmean_one(resolve_tree(s)), numeric(2))))
sens$seed <- seq_len(N_SEED)
write.csv(sens[, c("seed", "Cmean", "P")],
          file.path(HYP_OUT, "H1b_phylosignal_multi2di_sensitivity.csv"), row.names = FALSE)
cm_rng <- range(sens$Cmean); p_max <- max(sens$P); frac_sig <- mean(sens$P < 0.05)
cat(sprintf("multi2di sensitivity (N=%d): Cmean %.3f-%.3f | P max %.3f | %.0f%% with P<0.05\n",
            N_SEED, cm_rng[1], cm_rng[2], p_max, 100 * frac_sig))

# per-VT export
write.csv(data.frame(feature = tl, family = fam[tl], genus = genus[tl],
                     est_Hf_minus_Hb = est[tl], ci_lo = lo[tl], ci_hi = hi[tl],
                     n_detected = detn[tl], p = pv[tl], p_adj = padj[tl],
                     sig = !is.na(padj[tl]) & padj[tl] < 0.05),
          file.path(HYP_OUT, "H1b_host_preference_byVT.csv"), row.names = FALSE)

# colours: split-family palette; collapse unresolved bins in LEGEND
fam_display <- function(x) { x <- as.character(x)
x[x %in% c("Glomerales_unresolved","AMF_unresolved","Unassigned")] <- "Unresolved"; x }
fam_col_fig <- c(fam_col[!names(fam_col) %in% c("Glomerales_unresolved","AMF_unresolved","Unassigned")],
                 Unresolved = "grey70")
fam_disp  <- fam_display(fam[tl])
cols <- fam_col_fig[fam_disp]; cols[is.na(cols)] <- "grey70"
fams_here <- sort(unique(fam_disp)); fams_here <- fams_here[!is.na(fams_here)]

# label ladder as an expression: italic genus, plain VT code
#   genus resolved -> italic(Genus) (VTX00000)
#   family only    -> Family sp. (LVT_0)     [family names are NOT italicised]
#   neither        -> (LVT_0)
lab_expr <- function(f) {
  g  <- genus[[f]]; fa <- fam[[f]]
  ok_g  <- !is.na(g)  && !g  %in% c("", "Unassigned", "AMF_unresolved")
  ok_fa <- !is.na(fa) && !fa %in% c("", "AMF_unresolved", "Unassigned", "Glomerales_unresolved")
  code <- paste0("(", f, ")")
  if (ok_g)  return(bquote(italic(.(g)) ~ .(code)))
  if (ok_fa) return(bquote(.(fa) ~ "sp." ~ .(code)))
  code
}

# figure: tree | family strip | forest | legend
est_t <- est[tl]; lo_t <- lo[tl]; hi_t <- hi[tl]; padj_t <- padj[tl]
# guard: everything plotted against tipy must be indexed by tl (tree-tip order)
stopifnot(identical(names(est_t), tl), length(cols) == N, length(fam_disp) == N)
sigi  <- which(!is.na(padj_t) & padj_t < 0.05)
xr    <- max(abs(c(est_t, lo_t, hi_t)), na.rm = TRUE) * 1.15
YL    <- c(0.5, N + 0.5)
H     <- max(6, ROW_IN * N)      # one label per sig VT -> needs vertical room
cat(sprintf("figure: %d tips, %d significant, height %.1f in\n", N, length(sigi), H))

pdf(file.path(HYP_OUT, "H1b_host_preference_phylo_LSUgated.pdf"), width = FIG_W, height = H)
layout(matrix(c(1, 2, 3, 4), 1, 4), widths = c(TREE_W, STRIP_W, FOREST_W, LEG_W))
par(oma = c(0, 0, 2.2, 0))
par(cex = 1)   # layout() drops cex to 0.66 with >=3 columns; undo it

par(mar = c(BMAR, 1, TMAR, 0))          # y-aligned panel 1/3
plot(tree, show.tip.label = FALSE, y.lim = YL, edge.width = 0.5, no.margin = FALSE,
     use.edge.length = USE_EDGE_LEN)
lastPP <- get("last_plot.phylo", envir = ape:::.PlotPhyloEnv)
tipy   <- lastPP$yy[1:N]
if (USE_EDGE_LEN) add.scale.bar(cex = 0.6)

par(mar = c(BMAR, 0, TMAR, 0))          # y-aligned panel 2/3
plot(NA, xlim = c(0, 1), ylim = YL, axes = FALSE, xlab = "", ylab = "")
rect(0, tipy - 0.5, 1, tipy + 0.5, col = cols, border = NA)

par(mar = c(BMAR, 0.5, TMAR, RMAR))    # y-aligned panel 3/3; RMAR holds labels
plot(NA, xlim = c(-xr, xr), ylim = YL, axes = FALSE, xlab = "", ylab = "")
abline(v = 0, col = "grey70", lwd = 0.8)
hasci <- !is.na(lo_t)
segments(lo_t[hasci], tipy[hasci], hi_t[hasci], tipy[hasci], col = cols[hasci], lwd = CI_LWD)
points(est_t, tipy, pch = 21, bg = cols, col = "grey25", cex = PT_CEX, lwd = 0.5)

if (length(sigi)) {
  xend <- ifelse(est_t[sigi] >= 0, hi_t[sigi], lo_t[sigi])
  text(xend + sign(est_t[sigi]) * 0.02 * xr, tipy[sigi], "*", cex = STAR_CEX, xpd = NA)
  # ONE label per significant VT (no grouping)
  bx <- xr * 1.06
  for (i in sigi)
    text(bx, tipy[i], lab_expr(tl[i]), adj = 0, cex = LAB_CEX, xpd = NA)
}

ticks <- pretty(c(-xr, xr), n = TICK_N)
ticks <- ticks[ticks >= -xr & ticks <= xr]
axis(1, at = ticks, labels = ticks, cex.axis = AXIS_CEX, mgp = c(3, 1, 0))
mtext(expression("log"[2]*" fold-change ("*italic("H. forsteriana")*" / "*italic("H. belmoreana")*")"),
      side = 1, line = 3.0, cex = AXIS_CEX)
text(-xr, YL[1] - 0.3, expression(italic("H. belmoreana")),  adj = c(0, 1), cex = SPP_CEX, xpd = NA)
text(xr,  YL[1] - 0.3, expression(italic("H. forsteriana")), adj = c(1, 1), cex = SPP_CEX, xpd = NA)

par(mar = c(4, 0, 1, 0))
plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
legend("left", legend = fams_here, fill = fam_col_fig[fams_here],
       border = NA, bty = "n", cex = LEG_CEX, title = "Family", xpd = NA)

mtext(sprintf("Phylogenetic signal in host preference: Abouheif Cmean = %.2f, P = %.3f   (%d polytomy resolutions: Cmean %.2f-%.2f, %s)",
              s_win$Cmean, s_win$P_Cmean, N_SEED, cm_rng[1], cm_rng[2],
              if (p_max < 0.05) "all P < 0.05" else sprintf("P up to %.3f", p_max)),
      side = 3, line = 0.4, outer = TRUE, cex = 0.8)
dev.off()
cat("done ->", file.path(HYP_OUT, "H1b_host_preference_phylo_LSUgated.pdf"), "\n")

cat(sprintf("[winsor +/-%g] lambda=%.3f (P=%.3f)  Cmean=%.3f (P=%.3f)  K=%.3f (P=%.3f)  n=%d\n",
            WINS, s_win$lambda, s_win$P_lambda, s_win$Cmean, s_win$P_Cmean, s_win$K, s_win$P_K, N))
cat(sprintf("[raw]         lambda=%.3f (P=%.3f)  Cmean=%.3f (P=%.3f)  K=%.3f (P=%.3f)\n",
            s_raw$lambda, s_raw$P_lambda, s_raw$Cmean, s_raw$P_Cmean, s_raw$K, s_raw$P_K))
})


# ==============================================================================
# 7. H1c - substrate, H. forsteriana roots (Fig. 3)
# ==============================================================================
# No site contains both soils, so substrate is tested on site-mean
# Hellinger VT abundances (n = 12 sites): PERMANOVA with lat+long (marginal;
# reported) and without. Multivariate dispersion (betadisper) on roots.
# Output: H1c_substrate_ordination_roots_stats_VT.csv, H1c_substrate_betadisper_VT.csv,
#         H1c_substrate_ordination_roots_VT_LSUgated.pdf
local({
UNIT <- "VT"; mat_all <- if (UNIT == "ASV") asv_amf else vt_amf
HF_GRPS <- c("Hf-vol", "Hf-cal")
sub_lab <- c("Hf-vol" = "Volcanic", "Hf-cal" = "Calcarenite")
sub_col <- c("Volcanic" = "#82a877ff", "Calcarenite" = "#c8b661ff")
sub_shape <- c("Volcanic" = 21, "Calcarenite" = 21)
keep <- md$sample_otu %in% colnames(mat_all) & !is.na(md$group_chr) &
  md$group_chr %in% HF_GRPS & md$compartment == "root" & !is.na(md$lat) & !is.na(md$long)
meta <- md[keep, , drop = FALSE]
m <- mat_all[, meta$sample_otu, drop = FALSE]; m <- m[rowSums(m) > 0, , drop = FALSE]
meta$substrate <- factor(sub_lab[as.character(meta$group_chr)], levels = c("Volcanic", "Calcarenite"))
d   <- make_bc(m)
cap <- capscale(d ~ substrate, data = meta)
sl  <- site_level_permanova(m, meta, "substrate")
r2_cond <- sl$cond["trt","R2"]; p_cond <- sl$cond["trt","Pr(>F)"]
r2_raw  <- sl$raw ["trt","R2"]; p_raw  <- sl$raw ["trt","Pr(>F)"]
set.seed(1)
bd <- betadisper(d, meta$substrate); bd_test <- permutest(bd, permutations = 999)
bd_F <- bd_test$tab[1, "F"]; bd_P <- bd_test$tab[1, "Pr(>F)"]; bd_mean <- tapply(bd$distances, meta$substrate, mean)
write.csv(data.frame(group = names(bd_mean), mean_dist_to_centroid = as.numeric(bd_mean), betadisper_F = bd_F, betadisper_P = bd_P),
          file.path(HYP_OUT, paste0("H1c_substrate_betadisper_", UNIT, ".csv")), row.names = FALSE)
n_v <- sum(meta$substrate == "Volcanic"); n_c <- sum(meta$substrate == "Calcarenite")
write.csv(data.frame(test = c("site_level_substrate_raw", "site_level_substrate_space_controlled"), unit = UNIT,
                     R2 = c(r2_raw, r2_cond), P = c(p_raw, p_cond), n_volcanic = n_v, n_calcarenite = n_c, n_sites = sl$n_sites),
          file.path(HYP_OUT, paste0("H1c_substrate_ordination_roots_stats_", UNIT, ".csv")), row.names = FALSE)
sc <- as.data.frame(scores(cap, display = "sites", choices = c(1, 2)))
names(sc)[1:2] <- c("CAP1", "MDS1"); sc$sample_otu <- rownames(sc)
sc <- merge(sc, meta[, c("sample_otu", "substrate")], by = "sample_otu")
lab <- sprintf("H. forsteriana roots  |  substrate R2 = %.3f, P = %.3f (site-level, space-ctrl; raw R2 = %.3f, P = %.3f; n = %d sites)",
               r2_cond, p_cond, r2_raw, p_raw, sl$n_sites)
cap_pct <- 100 * cap$CCA$eig[1] / cap$tot.chi; mds_pct <- 100 * cap$CA$eig[1] / cap$tot.chi
xlab <- sprintf("CAP1 (between substrates, %.1f%%)", cap_pct); ylab <- sprintf("MDS1 (%.1f%%)", mds_pct)
xlim_c <- range(sc$CAP1) + c(-0.05, 0.05) * diff(range(sc$CAP1))
main <- ggplot(sc, aes(CAP1, MDS1, fill = substrate, shape = substrate)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey85") + geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey85") +
  geom_point(size = 2.8, colour = "grey20", stroke = 0.3, alpha = 0.9) +
  scale_fill_manual(values = sub_col, name = "Substrate") + scale_shape_manual(values = sub_shape, name = "Substrate") +
  coord_cartesian(xlim = xlim_c) + labs(x = xlab, y = ylab) + theme_nee()
dens <- ggplot(sc, aes(CAP1, fill = substrate, colour = substrate)) +
  geom_density(alpha = 0.4, linewidth = 0.3) + scale_fill_manual(values = sub_col) + scale_colour_manual(values = sub_col) +
  coord_cartesian(xlim = xlim_c) + theme_void() + theme(legend.position = "none")
combo <- dens / main + plot_layout(heights = c(1, 5))
pdf(file.path(HYP_OUT, paste0("H1c_substrate_ordination_roots_", UNIT, "_LSUgated.pdf")), width = 5.4, height = 5.0); print(combo); dev.off()
cat(sprintf("H1c substrate (site-level) R2 = %.3f raw / %.3f space-ctrl, P = %.3f raw / %.3f space-ctrl  (n vol %d / cal %d, sites %d)\n",
            r2_raw, r2_cond, p_raw, p_cond, n_v, n_c, sl$n_sites))
cat(sprintf("H1c betadisper: F = %.2f, P = %.3f  (Volcanic %.3f, Calcarenite %.3f)\n",
            bd_F, bd_P, bd_mean["Volcanic"], bd_mean["Calcarenite"]))
})


# ==============================================================================
# 8. H1c - colonisation and VT richness (Supp. Fig. 3)
# ==============================================================================
# H. forsteriana roots, volcanic vs calcarenite: AMF DNA / total root DNA
# (qPCR) and VT richness per root; Wilcoxon, BH across panels.
local({
suppressPackageStartupMessages({ library(readxl); library(dplyr); library(ggplot2); library(patchwork) })
load(WS_FILE); HYP_OUT <- OUT_DIR; OUT <- HYP_OUT; set.seed(1)

GRPS    <- c("Hf-vol","Hf-cal")                       # H. forsteriana only
grp_col <- c("Hf-vol"="#82a877", "Hf-cal"="#c8b661")  # volcanic green, calcarenite gold
grp_lab <- c("Hf-vol"="H. forsteriana\nvolcanic", "Hf-cal"="H. forsteriana\ncalcarenite")
stars <- function(p) ifelse(p<0.001,"***",ifelse(p<0.01,"**",ifelse(p<0.05,"*","ns")))

# data (H. forsteriana roots only)
q <- as.data.frame(read_excel(path.expand(QPCR_FILE), sheet = 1))
sp <- tolower(as.character(q$species_collected)); so <- tolower(as.character(q$soil_type))
q$grp <- ifelse(grepl("forster",sp) & grepl("volcan",so),   "Hf-vol",
                ifelse(grepl("forster",sp) & grepl("calcaren",so), "Hf-cal", NA))
q <- q[grepl("root", tolower(as.character(q$compartment))) & !is.na(q$grp), ]
q$colonisation <- suppressWarnings(as.numeric(q[["ng AMF DNA/ng total DNA"]]))
q$grp <- factor(q$grp, levels = GRPS)

kp <- md$sample_otu %in% colnames(vt_amf) & !is.na(md$group_chr) &
  md$group_chr %in% GRPS & md$compartment == "root"
rv <- data.frame(grp = factor(md$group_chr[kp], levels = GRPS),
                 richness = colSums(vt_amf[, md$sample_otu[kp], drop = FALSE] > 0))

# panels: colonisation, richness, reads  (NO total AMF DNA)
CUR <- list(colonisation = list(df=q,  lab="Colonisation\n(AMF DNA / total root DNA)", log=FALSE),
            richness     = list(df=rv, lab="AMF diversity\n(VT richness per root)",    log=FALSE))

# stats: single Hf-vol vs Hf-cal contrast per panel, BH across panels
stat_block <- function(v) {
  d <- CUR[[v]]$df; d <- d[!is.na(d[[v]]), ]; d <- droplevels(d)
  w <- wilcox.test(d[[v]] ~ d$grp, conf.int = TRUE)
  meds <- tapply(d[[v]], d$grp, median); ns <- tapply(d[[v]], d$grp, length)
  data.frame(currency=v, median_Hf_vol=meds["Hf-vol"], median_Hf_cal=meds["Hf-cal"],
             n_Hf_vol=ns["Hf-vol"], n_Hf_cal=ns["Hf-cal"],
             P_raw=w$p.value, HL_shift=unname(w$estimate),
             CI_low=w$conf.int[1], CI_high=w$conf.int[2], row.names=NULL)
}
res <- bind_rows(lapply(names(CUR), stat_block))
res$P_BH <- p.adjust(res$P_raw, "BH")
cat("=== H1d-into-H1c statistics (Hf-vol vs Hf-cal; BH across 3 panels) ===\n")
print(res, row.names = FALSE, digits = 3)
cat("\nstars:", paste(res$currency, stars(res$P_BH)), "\n")
write.csv(res, file.path(OUT,"TableS_H1d_into_H1c_stats.csv"), row.names = FALSE)

# figure
th <- theme_classic(base_size=10, base_family="Helvetica") %+replace% theme(
  axis.text.x=element_text(size=8, colour="grey20"),
  axis.text.y=element_text(colour="grey25"),
  axis.title.y=element_text(size=9, colour="grey15", angle=90, margin=margin(r=4)),
  plot.tag=element_text(size=13, face="bold"),
  plot.margin=margin(12,12,8,8), legend.position="none")

panel <- function(v, tag) {
  info <- CUR[[v]]; d <- info$df[!is.na(info$df[[v]]), ]
  if (info$log) d <- d[d[[v]] > 0, ]
  r <- res[res$currency == v, ]; s <- stars(r$P_BH)
  ytop <- max(d[[v]]); ymin <- if (info$log) min(d[[v]])*0.7 else 0
  b1   <- if (info$log) ytop*1.35 else ytop*1.08
  ymax <- if (info$log) ytop*1.9  else ytop*1.22
  ggplot(d, aes(grp, .data[[v]])) +
    geom_jitter(aes(colour=grp), width=.11, shape=1, size=1.5, alpha=.42, stroke=.5) +
    stat_summary(aes(colour=grp), fun=median, geom="point", shape=1, size=4.4, stroke=1.9) +
    stat_summary(aes(colour=grp), fun.min=function(x) quantile(x,.25),
                 fun.max=function(x) quantile(x,.75), geom="errorbar", width=.10, linewidth=.6) +
    annotate("segment", x=1, xend=2, y=b1, yend=b1, linewidth=.4,
             colour=ifelse(s=="ns","grey55","grey15")) +
    annotate("text", x=1.5, y=b1, label=s, vjust=ifelse(s=="ns",-0.35,-0.15),
             size=ifelse(s=="ns",3,4.4), colour=ifelse(s=="ns","grey45","grey10")) +
    scale_colour_manual(values=grp_col) +
    scale_x_discrete(labels=grp_lab, expand=expansion(add=c(.6,.6))) +
    labs(x=NULL, y=info$lab, tag=tag) + th +
    { if (info$log) scale_y_log10() } +
    coord_cartesian(ylim=c(ymin, ymax), clip="off")
}

fig <- panel("colonisation","a") | panel("richness","b")
fig <- fig + plot_annotation(
  title="Within H. forsteriana, colonisation and diversity fall on calcarenite",
  theme=theme(plot.title=element_text(size=11, face="bold", hjust=0)))
ggsave(file.path(OUT,"FigS_H1d_into_H1c_LSUgated.pdf"), fig, width=6.6, height=4.2)
cat("\nwrote FigS_H1d_into_H1c_LSUgated.pdf + TableS_H1d_into_H1c_stats.csv\n")
})


# ==============================================================================
# 9. H1c - VT fate on calcarenite (Supp. Table 4) and phylogenetic signal in loss
# ==============================================================================
# Universe = VTs in >= 3 volcanic roots. Retained = also in >= 1 calcarenite
# root; lost = in no calcarenite root; gained = in >= 3 calcarenite roots and
# no volcanic root (69 / 44 / 25 / 3). Soil availability = detected in >= 3
# soil samples. Output: H1c_soil_conditioned_fate_full.csv
# Phylogenetic signal in loss: binary trait (1 = lost, 0 = detected in >= 1
# H. forsteriana root on each soil) on the feature LSU tree topology, Abouheif
# Cmean (999 permutations); VTs in only one or two volcanic roots and no
# calcarenite root, and VTs found only in calcarenite roots, are excluded
# (25 lost + 46 = 71 VTs). Headline on polytomy
# resolution 1, sensitivity across 20 resolutions.
# Output: H1c_loss_phylosignal.csv, H1c_loss_phylosignal_multi2di_sensitivity.csv
local({
suppressPackageStartupMessages({ library(dplyr) })
if (!exists("vt_amf")) load(WS_FILE)
THR <- 3

# sample sets
V <- as.matrix(vt_amf)
S <- function(g, c) md$sample_otu[md$group_chr == g & md$compartment == c &
                                    md$sample_otu %in% colnames(V) & !is.na(md$group_chr)]
vr <- S("Hf-vol","root"); cr <- S("Hf-cal","root")
vs <- S("Hf-vol","soil"); cs <- S("Hf-cal","soil")
cat(sprintf("Hf-vol: %d roots, %d soils | Hf-cal: %d roots, %d soils\n",
            length(vr), length(vs), length(cr), length(cs)))

# per-VT detection counts in each compartment
d_vr <- rowSums(V[, vr, drop=FALSE] > 0); d_cr <- rowSums(V[, cr, drop=FALSE] > 0)
d_vs <- rowSums(V[, vs, drop=FALSE] > 0); d_cs <- rowSums(V[, cs, drop=FALSE] > 0)
# mean within-compartment relative abundance (for the table; not for fate)
relm <- function(ids) { if (!length(ids)) return(setNames(rep(0, nrow(V)), rownames(V)))
  m <- V[, ids, drop=FALSE]; r <- sweep(m, 2, pmax(colSums(m), 1), "/"); rowMeans(r) * 100 }
ra_vr <- relm(vr); ra_cr <- relm(cr); ra_vs <- relm(vs); ra_cs <- relm(cs)

# presence booleans at THR
in_vr <- d_vr >= THR; in_cr <- d_cr >= THR
in_vs <- d_vs >= THR; in_cs <- d_cs >= THR

# soil-conditioned fate (THR universe)
fate <- rep(NA_character_, nrow(V)); names(fate) <- rownames(V)
fate[in_vr &  in_cr]           <- "retained"
fate[in_vr & !in_cr &  in_cs]  <- "loss_exclusion"
fate[in_vr & !in_cr & !in_cs]  <- "loss_pool"
g <- !in_vr & in_cr
fate[g &  in_cs] <- "gain_fromsoil"
fate[g & !in_cs] <- "gain_nosoil"

# manuscript-locked fate (retained if present in >=1 calcarenite root)
# universe still = volcanic-robust (>=THR vol roots); this is the fate reported
# in the paper as 69 / 44 / 25 / 3.
locked <- rep(NA_character_, nrow(V)); names(locked) <- rownames(V)
locked[in_vr & d_cr >= 1] <- "retained"
locked[in_vr & d_cr == 0] <- "lost"
locked[d_vr == 0 & in_cr] <- "gained"          # gained = ABSENT vol roots, present (>=3) cal roots

# taxonomy label
ft <- as.data.frame(feat_tax[!duplicated(feat_tax$feature), ]); rownames(ft) <- ft$feature
nlab <- function(f) { g <- ft[f,"genus"]; fa <- ft[f,"family"]
b <- ifelse(!is.na(g) & !g %in% c("","Unassigned","AMF_unresolved"), g,
            ifelse(!is.na(fa) & !fa %in% c("","AMF_unresolved","Unassigned","Glomerales_unresolved"),
                   paste0(fa," sp."), ""))
ifelse(b == "", paste0("(", f, ")"), paste0(b, " (", f, ")")) }

# FULL CSV: one row per VT in the volcanic-root universe OR gained on calcarenite
in_universe <- in_vr | (!in_vr & in_cr)          # vol-robust, plus any cal-root gains
vts <- rownames(V)[in_universe]
tab <- data.frame(
  feature        = vts,
  label          = nlab(vts),
  family         = ft[vts, "family"],
  genus          = ft[vts, "genus"],
  described_VT   = !grepl("^LVT", vts),
  # detection counts (n samples) in each compartment
  vol_root_n     = d_vr[vts], cal_root_n = d_cr[vts],
  vol_soil_n     = d_vs[vts], cal_soil_n = d_cs[vts],
  # presence flags at THR=3
  in_vol_root    = in_vr[vts], in_cal_root = in_cr[vts],
  in_vol_soil    = in_vs[vts], in_cal_soil = in_cs[vts],
  # mean within-compartment relative abundance (%)
  vol_root_relab = round(ra_vr[vts], 3), cal_root_relab = round(ra_cr[vts], 3),
  vol_soil_relab = round(ra_vs[vts], 3), cal_soil_relab = round(ra_cs[vts], 3),
  # fates
  fate_soil_conditioned = fate[vts],     # retained / loss_exclusion / loss_pool / gain_*
  fate_manuscript       = locked[vts],   # retained / lost / gained  (69/44/25/3)
  row.names = NULL, stringsAsFactors = FALSE
)
# order: retained, then losses, then gains, by descending volcanic-root occupancy
ord <- order(factor(tab$fate_manuscript, levels = c("retained","lost","gained")),
             -tab$vol_root_n)
tab <- tab[ord, ]
write.csv(tab, file.path(HYP_OUT, "H1c_soil_conditioned_fate_full.csv"), row.names = FALSE)
cat(sprintf("\nwrote H1c_soil_conditioned_fate_full.csv (%d VTs)\n", nrow(tab)))

# CONSOLE SUMMARY
cat("\n================ SOIL-CONDITIONED FATE (THR = 3, uniform) ================\n")
sc <- table(factor(fate, levels = c("retained","loss_exclusion","loss_pool",
                                    "gain_fromsoil","gain_nosoil")))
uni <- sum(in_vr)
cat(sprintf("volcanic-root universe (>=3 vol roots): %d VTs\n", uni))
cat(sprintf("  retained        %2d\n  loss_exclusion  %2d   (absent cal roots, PRESENT cal soil)\n  loss_pool       %2d   (absent cal roots AND cal soil)\n  gain_fromsoil   %2d\n  gain_nosoil     %2d\n",
            sc["retained"], sc["loss_exclusion"], sc["loss_pool"], sc["gain_fromsoil"], sc["gain_nosoil"]))
lost_sc <- sc["loss_exclusion"] + sc["loss_pool"]
if (lost_sc > 0) cat(sprintf("  -> of %d lost, %.0f%% pool-depletion / %.0f%% root-exclusion\n",
                             lost_sc, 100*sc["loss_pool"]/lost_sc, 100*sc["loss_exclusion"]/lost_sc))

cat("\n================ MANUSCRIPT-LOCKED FATE (retained = >=1 cal root) =========\n")
lk <- table(factor(locked, levels = c("retained","lost","gained")))
cat(sprintf("  retained %2d | lost %2d | gained %2d  (universe %d)\n",
            lk["retained"], lk["lost"], lk["gained"], lk["retained"]+lk["lost"]))

cat("\n---- soil availability of retained vs lost (locked universe) ----\n")
ret <- names(locked)[!is.na(locked) & locked=="retained"]
los <- names(locked)[!is.na(locked) & locked=="lost"]
cat(sprintf("  retained in calcarenite soil (>=3): %d/%d (%.0f%%)\n",
            sum(d_cs[ret]>=3), length(ret), 100*mean(d_cs[ret]>=3)))
cat(sprintf("  lost     in calcarenite soil (>=3): %d/%d (%.0f%%)\n",
            sum(d_cs[los]>=3), length(los), 100*mean(d_cs[los]>=3)))
cat("\n=> Loss tracks the soil pool: retained VTs are present in calcarenite soil,\n")
cat("   lost VTs are absent from it. The turnover is soil-pool depletion, not\n")
cat("   root-level exclusion of available fungi, nor a new set of AMF (H1c refuted).\n")

# phylogenetic signal in loss
for (pkg in c("ape","adephylo","phylobase"))
  if (!requireNamespace(pkg, quietly = TRUE)) stop(sprintf("install.packages('%s')", pkg))
N_SEED <- 20
kept   <- rownames(V)[d_vr >= 1 & d_cr >= 1]
x_loss <- c(setNames(rep(1, length(los)),  los),
            setNames(rep(0, length(kept)), kept))
tree0 <- ape::read.tree(TREE_FILE)
tree0 <- ape::keep.tip(tree0, intersect(tree0$tip.label, names(x_loss)))
tree0$edge.length[is.na(tree0$edge.length) | tree0$edge.length <= 0] <- 1e-8
cat(sprintf("\nloss signal: %d lost + %d on both soils = %d VTs (%d tips in tree)\n",
            length(los), length(kept), length(x_loss), ape::Ntip(tree0)))
resolve_tree <- function(seed) {
  set.seed(seed)
  tr <- ape::multi2di(tree0)
  tr$edge.length[tr$edge.length <= 0] <- 1e-8
  ape::ladderize(tr)
}
cmean_loss <- function(tr) {
  td <- data.frame(trait = x_loss[tr$tip.label]); rownames(td) <- tr$tip.label
  p4 <- suppressWarnings(phylobase::phylo4d(tr, tip.data = td))
  set.seed(1)
  ab <- suppressWarnings(adephylo::abouheif.moran(p4, method = "oriAbouheif", nrepet = 999))
  c(Cmean = as.numeric(ab$obs)[1], P = as.numeric(ab$pvalue)[1])
}
sens <- as.data.frame(t(vapply(seq_len(N_SEED), function(s) cmean_loss(resolve_tree(s)), numeric(2))))
sens$seed <- seq_len(N_SEED)
write.csv(data.frame(trait = "lost_on_calcarenite", n_lost = length(los), n_kept = length(kept),
                     Cmean = sens$Cmean[1], P = sens$P[1]),
          file.path(HYP_OUT, "H1c_loss_phylosignal.csv"), row.names = FALSE)
write.csv(sens[, c("seed", "Cmean", "P")],
          file.path(HYP_OUT, "H1c_loss_phylosignal_multi2di_sensitivity.csv"), row.names = FALSE)
cat(sprintf("loss signal: Cmean = %.3f, P = %.3f | %d resolutions: Cmean %.3f-%.3f, P %.3f-%.3f\n",
            sens$Cmean[1], sens$P[1], N_SEED, min(sens$Cmean), max(sens$Cmean),
            min(sens$P), max(sens$P)))
})


# ==============================================================================
# 10. H1c - four-compartment LSU phylogeny (Supp. Fig. 4)
# ==============================================================================
# Feature LSU tree of the fate universe with mean relative abundance in
# volcanic soil, volcanic root, calcarenite soil and calcarenite root.
local({
for (p in c("ape","dplyr")) if (!requireNamespace(p, quietly=TRUE)) stop("install ", p)
suppressPackageStartupMessages({ library(ape); library(dplyr) })

TREE    <- TREE_FILE
MIN_ROB <- 3
set.seed(1)

# compartment palette (root darker, soil lighter; vol orange, cal purple)
# manuscript palette: Volcanic green #82a877, Calcarenite gold #c8b661.
# SOIL = solid fill (darker) ; ROOT = white fill with the substrate-coloured
# outline. So within a substrate, soil is the filled bar and root is the hollow
# bar in the same hue.
vol_full <- "#82a877"; cal_full <- "#c8b661"
# fill colours (soil solid, root white); border colours (root uses substrate hue)
fill_cols   <- c(vol_full, "white",   cal_full, "white")     # vs, vr, cs, cr
border_cols <- c(vol_full, vol_full,  cal_full, cal_full)    # root gets a coloured outline
comp_cols   <- fill_cols                                     # legend uses fills
comp_labs   <- c("vol.\nsoil","vol.\nroot","cal.\nsoil","cal.\nroot")

# sample sets
V <- as.matrix(vt_amf)
S <- function(g,c) md$sample_otu[md$group_chr==g & md$compartment==c &
                                   md$sample_otu %in% colnames(V) & !is.na(md$group_chr)]
sets <- list(vs=S("Hf-vol","soil"), vr=S("Hf-vol","root"),
             cs=S("Hf-cal","soil"), cr=S("Hf-cal","root"))
cat(sprintf("Hf samples: vol soil %d, vol root %d, cal soil %d, cal root %d\n",
            length(sets$vs), length(sets$vr), length(sets$cs), length(sets$cr)))

det <- sapply(sets, function(s) rowSums(V[, s, drop=FALSE] > 0))     # VT x 4 detections
ra  <- sapply(sets, function(s){ m <- V[, s, drop=FALSE]
r <- sweep(m,2,pmax(colSums(m),1),"/"); rowMeans(r)*100 })  # mean rel-ab %
rownames(det) <- rownames(ra) <- rownames(V)

# tips = the H1c FATE UNIVERSE (matches the reported 44 retained / 25 lost /
# 3 gained = 72 VTs): volcanic-root robust, PLUS gains (>=3 cal roots and
# absent from volcanic roots). Soil-only robust VTs are excluded so the figure
# corresponds tip-for-tip to the H1c fate counts.
vol_root_robust <- det[,"vr"] >= MIN_ROB
gained_vt       <- det[,"cr"] >= MIN_ROB & det[,"vr"] == 0
in_universe     <- vol_root_robust | gained_vt
robust_any      <- in_universe            # reuse downstream name
cat(sprintf("H1c fate universe: %d VTs (vol-root robust %d + gained %d)\n",
            sum(in_universe), sum(vol_root_robust), sum(gained_vt)))

ft <- as.data.frame(feat_tax[!duplicated(feat_tax$feature),]); rownames(ft) <- ft$feature
nice <- function(f){ g<-ft[f,"genus"]; fa<-ft[f,"family"]
ifelse(!is.na(g)&!g%in%c("","Unassigned","AMF_unresolved"), g,
       ifelse(!is.na(fa)&!fa%in%c("","AMF_unresolved","Unassigned","Glomerales_unresolved"),
              paste0(fa," sp."), f)) }

# tree
tr <- ape::read.tree(path.expand(TREE))
inb <- intersect(tr$tip.label, rownames(V)[robust_any])
tr  <- ape::keep.tip(tr, inb)
tr  <- ape::ladderize(ape::multi2di(tr, random=FALSE))
tips <- tr$tip.label; N <- length(tips)
cat(sprintf("figure tree: %d tips\n", N))

RA  <- ra[tips, , drop=FALSE]        # N x 4, ordered as tree tips
DET <- det[tips, , drop=FALSE]
# label as an expression list: italic(genus) (VTcode); family names not italic
lab_expr <- lapply(tips, function(f){
  g <- ft[f,"genus"]; fa <- ft[f,"family"]; code <- paste0("(", f, ")")
  ok_g  <- !is.na(g)  && !g  %in% c("","Unassigned","AMF_unresolved")
  ok_fa <- !is.na(fa) && !fa %in% c("","AMF_unresolved","Unassigned","Glomerales_unresolved")
  if (ok_g)  return(bquote(italic(.(g)) ~ .(code)))
  if (ok_fa) return(bquote(.(fa) ~ "sp." ~ .(code)))
  bquote("Unresolved" ~ .(code)) })      # never a bare code: "Unresolved (VTX...)"

# shared log10 scale for bar length
ra_all  <- RA[RA > 0]
ra_floor <- max(min(ra_all), 0.01); ra_max <- max(ra_all)
frac <- function(x){ f <- (log10(pmax(x, ra_floor)) - log10(ra_floor)) /
  (log10(ra_max) - log10(ra_floor))
ifelse(x <= 0, NA, pmax(0.02, pmin(1, f))) }   # NA -> absent, no bar
FR <- apply(RA, 2, frac)
cat(sprintf("abundance scale: %.3f%% - %.1f%% (log10)\n", ra_floor, ra_max))

# FIGURE: tree | 4 abundance-bar columns | labels
pdf(file.path(HYP_OUT,"H1c_fourcompartment_phylogeny_LSUgated.pdf"),
    width=11, height=max(6, 0.16*N))
# Two panels sharing the y-axis: narrow tree (left), wide data (right).
layout(matrix(c(1,2), 1, 2), widths=c(0.26, 0.74))
YL <- c(0.5, N+0.5)

# PANEL 1: tree (compact, left)
par(mar=c(5,1,4,0), xpd=NA)
plot(tr, show.tip.label=FALSE, edge.width=0.6, edge.color="grey45",
     use.edge.length=FALSE, no.margin=FALSE, y.lim=YL)
pp <- get("last_plot.phylo", envir=ape:::.PlotPhyloEnv)
yt <- pp$yy[1:N]

# PANEL 2: four abundance columns + labels (wide, right)
par(mar=c(5,0,4,0.5), xpd=NA)
# build a clean coordinate space: columns 1..4 then a label zone
COLW <- 1.6; COLGAP <- 0.45; LABZONE <- 5.0
x0    <- 0.3                       # first abundance column
xcol  <- x0 + (0:3)*(COLW + COLGAP)
xlab  <- xcol[4] + COLW + 0.4
XMAX  <- xlab + LABZONE
plot(NA, xlim=c(0, XMAX), ylim=YL, axes=FALSE, xlab="", ylab="")
wbar <- COLW

# faint baselines + bars (soil solid, root hollow outline)
for (j in 1:4) {
  segments(xcol[j], 0.5, xcol[j], N+0.5, col="grey90", lwd=.5)
  fr <- FR[, j]; ok <- !is.na(fr)
  rect(xcol[j], yt[ok]-0.42, xcol[j] + wbar*fr[ok], yt[ok]+0.42,
       col=fill_cols[j], border=border_cols[j], lwd=1.6)
}

# column headers
text(xcol + wbar/2, N+2.2, comp_labs, cex=0.9, font=2, col="grey20")
# tip labels (italic genus + code)
for (i in seq_len(N)) text(xlab, yt[i], lab_expr[[i]], adj=0, cex=0.62, col="black")

# shared log axis beneath the four columns -- BIGGER
ticks <- c(0.01,0.1,1,10,100); ticks <- ticks[ticks>=ra_floor & ticks<=ra_max]
tf <- (log10(ticks)-log10(ra_floor))/(log10(ra_max)-log10(ra_floor))
for (j in 1:4) {
  segments(xcol[j], -0.6, xcol[j]+wbar, -0.6, col="grey50", lwd=.6)
  segments(xcol[j]+wbar*tf, -0.6, xcol[j]+wbar*tf, -1.3, col="grey50", lwd=.6)
  text(xcol[j]+wbar*tf, -2.1, formatC(ticks,format="fg",drop0trailing=TRUE),
       cex=0.8, col="grey30")
}
text(mean(xcol[c(1,4)])+wbar/2, -4.2,
     "mean relative abundance in roots / soil (%, shared log scale)",
     cex=0.92, col="grey30")

mtext("H. forsteriana AMF across substrates", side=3, adj=0, line=1.6,
      font=2, cex=1.0, outer=TRUE, at=0.02)
mtext(sprintf("%d virtual taxa (H1c fate universe); soil = filled bar, root = outlined bar; missing bar = absent from that compartment",
              N), side=3, adj=0, line=0.3, cex=0.62, col="grey40", outer=TRUE, at=0.02)
dev.off()
cat("wrote H1c_fourcompartment_phylogeny_LSUgated.pdf\n")

# export the plotted matrix
lab_str <- paste0(nice(tips), " (", tips, ")")
out <- data.frame(feature=tips, label=lab_str,
                  vol_soil_relab=round(RA[,1],3), vol_root_relab=round(RA[,2],3),
                  cal_soil_relab=round(RA[,3],3), cal_root_relab=round(RA[,4],3),
                  vol_soil_n=DET[,1], vol_root_n=DET[,2],
                  cal_soil_n=DET[,3], cal_root_n=DET[,4], row.names=NULL)
write.csv(out, file.path(HYP_OUT,"H1c_fourcompartment_data.csv"), row.names=FALSE)
cat(sprintf("wrote H1c_fourcompartment_data.csv (%d VTs)\n", nrow(out)))
})


# ==============================================================================
# 11. H1c - retained-VT differential abundance (Supp. Fig. 5, Supp. Table 5)
# ==============================================================================
# ALDEx2 (CLR, iqlr denominator, Wilcoxon, BH) on the 44 retained VTs only;
# direction from raw relative abundance among retained VTs.
local({
suppressPackageStartupMessages({ library(dplyr) })
if (!requireNamespace("ALDEx2", quietly=TRUE)) stop("install ALDEx2 (Bioconductor)")
if (!exists("vt_amf")) load(WS_FILE)
MIN_ROB <- 3

V <- as.matrix(vt_amf)
S <- function(g,c) md$sample_otu[md$group_chr==g & md$compartment==c &
                                   md$sample_otu %in% colnames(V) & !is.na(md$group_chr)]
vr <- S("Hf-vol","root"); cr <- S("Hf-cal","root")
cat(sprintf("Hf roots: volcanic %d, calcarenite %d\n", length(vr), length(cr)))

# define the 44 retained VTs (locked rule)
d_vr <- rowSums(V[, vr, drop=FALSE] > 0); d_cr <- rowSums(V[, cr, drop=FALSE] > 0)
retained <- names(d_vr)[d_vr >= MIN_ROB & d_cr >= 1]
cat(sprintf("retained VTs: %d\n", length(retained)))

# count matrix: retained VTs x (vol+cal roots)
roots <- c(vr, cr)
grp   <- factor(ifelse(roots %in% vr, "volcanic", "calcarenite"),
                levels = c("volcanic","calcarenite"))
M <- V[retained, roots, drop=FALSE]
# drop roots with zero retained-VT reads (ALDEx2 needs non-empty libraries)
keep <- colSums(M) > 0
M <- M[, keep, drop=FALSE]; grp <- droplevels(grp[keep])
cat(sprintf("roots used: %d volcanic, %d calcarenite (after dropping empties)\n",
            sum(grp=="volcanic"), sum(grp=="calcarenite")))

# ALDEx2 (iqlr, Wilcoxon)
set.seed(1)
ax <- ALDEx2::aldex(as.data.frame(M), as.character(grp),
                    mc.samples = 128, test = "t", denom = "iqlr", verbose = FALSE)
# effect = median CLR difference; we.eBH / wi.eBH = BH-corrected p; use wi.eBH
ax$feature <- rownames(ax)

# direction from RAW relative abundance (not CLR sign)
rel <- sweep(M, 2, colSums(M), "/") * 100
ra_vol <- rowMeans(rel[, grp=="volcanic",   drop=FALSE])
ra_cal <- rowMeans(rel[, grp=="calcarenite",drop=FALSE])
ax$relab_volcanic   <- ra_vol[ax$feature]
ax$relab_calcarenite<- ra_cal[ax$feature]
ax$higher_on <- ifelse(ra_cal[ax$feature] > ra_vol[ax$feature], "calcarenite", "volcanic")

# taxonomy label
ft <- as.data.frame(feat_tax[!duplicated(feat_tax$feature),]); rownames(ft) <- ft$feature
nlab <- function(f){g<-ft[f,"genus"];fa<-ft[f,"family"]
b<-ifelse(!is.na(g)&!g%in%c("","Unassigned","AMF_unresolved"),g,
          ifelse(!is.na(fa)&!fa%in%c("","AMF_unresolved","Unassigned","Glomerales_unresolved"),paste0(fa," sp."),"Unresolved"))
paste0(b," (",f,")")}
ax$label <- nlab(ax$feature)

# results
sig <- ax[ax$wi.eBH < 0.05, ]
sig <- sig[order(-abs(sig$effect)), ]
cat(sprintf("\n=== retained-VT differential abundance (ALDEx2, iqlr, Wilcoxon BH) ===\n"))
cat(sprintf("tested %d retained VTs | significant (q<0.05): %d\n", nrow(ax), nrow(sig)))
if (nrow(sig)) {
  cat(sprintf("  higher on calcarenite: %d | higher on volcanic: %d\n",
              sum(sig$higher_on=="calcarenite"), sum(sig$higher_on=="volcanic")))
  print(sig[, c("label","relab_volcanic","relab_calcarenite","higher_on","effect","wi.eBH")],
        row.names = FALSE, digits = 3)
}
out <- ax[order(ax$wi.eBH),
          c("feature","label","relab_volcanic","relab_calcarenite","higher_on",
            "effect","we.eBH","wi.eBH")]
write.csv(out, file.path(HYP_OUT,"H1c_retained_DA.csv"), row.names = FALSE)
cat("\nwrote H1c_retained_DA.csv\n")




# H1c_retained_DA_figure_FINAL.R  (Fig. S4)
# Differential abundance of the 44 RETAINED VTs between H. forsteriana roots on
# volcanic vs calcarenite soil. Reads H1c_retained_DA.csv (from
# H1c_retained_DA_FINAL.R). Effect (median CLR difference) on x, -log10(q) on y;
# significant VTs (q<0.05) coloured by substrate and labelled.
#
# Direction: x < 0 = higher on calcarenite (ALDEx2 CLR sign), but we LABEL by
# higher_on (derived from raw relative abundance) to avoid CLR sign confusion.
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
if (!exists("HYP_OUT")) HYP_OUT <- OUT_DIR
da <- read.csv(file.path(HYP_OUT, "H1c_retained_DA.csv"), stringsAsFactors = FALSE)

# manuscript palette
col_vol <- "#82a877"; col_cal <- "#c8b661"
da$sig  <- da$wi.eBH < 0.05
da$neglog <- -log10(da$wi.eBH)
# x-axis: signed so calcarenite-enriched are on one side. Use effect but flip so
# that "higher on calcarenite" points right (more intuitive with the gold side).
da$x <- -da$effect   # ALDEx2 effect was negative for calcarenite-higher; flip -> right
da$fill <- ifelse(!da$sig, "grey70",
                  ifelse(da$higher_on=="calcarenite", col_cal, col_vol))

theme_nee <- function(b=11) theme_bw(base_size=b, base_family="Helvetica") %+replace%
  theme(panel.grid.minor=element_blank(),
        panel.border=element_rect(fill=NA, colour="grey30", linewidth=.4),
        axis.ticks=element_line(colour="grey30", linewidth=.3),
        legend.position="none")

lab_df <- da[da$sig, ]
p <- ggplot(da, aes(x, neglog)) +
  geom_hline(yintercept = -log10(0.05), linetype=2, colour="grey60", linewidth=.4) +
  geom_vline(xintercept = 0, colour="grey80", linewidth=.3) +
  geom_point(aes(fill = fill), shape=21, colour="grey25", size=3, stroke=.3) +
  scale_fill_identity() +
  ggrepel::geom_text_repel(data = lab_df, aes(label = label),
                           size = 2.7, fontface = "italic", max.overlaps = 20, seed = 1,
                           min.segment.length = 0, segment.size = .3, box.padding = .5) +
  annotate("text", x =  max(da$x)*0.9, y = -0.4, label = "higher on calcarenite",
           hjust = 1, size = 3, colour = "#8a7c3a") +
  annotate("text", x =  min(da$x)*0.9, y = -0.4, label = "higher on volcanic",
           hjust = 0, size = 3, colour = "#4a6a44") +
  labs(x = "effect size (median CLR difference)",
       y = expression(-log[10]~"(BH-adjusted "*italic(P)*")"),
       title = "Retained VTs: abundance shift between roots on the two soils") +
  theme_nee()

ggsave(file.path(HYP_OUT, "H1c_retained_DA_volcano_LSUgated.pdf"), p,
       width = 7, height = 5.2)
cat(sprintf("wrote H1c_retained_DA_volcano_LSUgated.pdf | %d VTs, %d significant (%d cal, %d vol)\n",
            nrow(da), sum(da$sig), sum(da$sig & da$higher_on=="calcarenite"),
            sum(da$sig & da$higher_on=="volcanic")))
})
