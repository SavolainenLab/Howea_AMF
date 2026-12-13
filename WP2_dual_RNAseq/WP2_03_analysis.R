################################################################################
# SCRIPTS FOR THE DUAL RNA-SEQ ANALYSES IN BALDUCCI ET AL. (2026)
#
#
# Article title: The role of mycorrhizal fungi in sympatric speciation in
#                plants
#
# Authors (scripts): Marco G. Balducci
#
# Authors (manuscript): Marco G. Balducci, Soon-Jae Lee, Theodore S. Brook,
#          Kyle Macleod, Roger Butlin, Martin Bidartondo, Colin G.N. Turnbull,
#          Ian Sanders, Ian J. Hutton, Vincent Savolainen
################################################################################


################################################################################
# SCRIPT 3: ANALYSES
#
# Description:
#   All analyses reported in the paper, from the count matrices built in
#   Stage 2 (WP2_02_count_matrices.sh). Sections follow the manuscript:
#     DIFFERENTIAL EXPRESSION
#     H2a: SYMBIOSIS TOOLKIT
#     H2a: FUNCTIONAL COMPOSITION
#     H2a: PALM ORDINATION
#     H2b: AMF COMMUNITY AND TAXONOMY
#     H2c: PALM-AMF CORRELATION
#     H3: HYBRIDS
#     LIBRARY TABLE
#
#   Every path is relative to ROOT, the project working directory. Each step
#   writes to its own output folder, named as run on the HPC, because later
#   steps read from those folders.
#
#   All analyses ran on the Imperial College London HPC (PBS Pro) in R 4.4.2
#   with Bioconductor 3.20 (R-bundle-Bioconductor/3.20-foss-2024a-R-4.4.2).
#
#   Packages: data.table, DESeq2, BiocParallel, ggplot2, ggrepel, patchwork,
#   matrixStats, vegan, reshape2, vcfR, readxl, dplyr
#
#   Order of execution
#     22  DESeq2 differential expression, palm and AMF, species and soil
#     23  permutation null for the DE counts (random splits of the libraries)
#     24  permutation summary and figure
#     25  palm orthologues of the Mateus et al. 2019 AM-induced gene set
#     26  palm orthologues of the Delaux et al. 2013 symbiosis toolkit
#     27  toolkit orthologues in the species contrast; MA plot (Supplementary Fig. 4)
#     28  toolkit genes tested at gene level, species contrast
#     29  toolkit genes tested at gene level, soil contrast
#     30  COG composition of the species-DE palm transcripts (Supplementary Table 12)
#     31  COG composition figure, four panels (Supplementary Fig. 3)
#     32  palm ordination and PERMANOVA (Fig. 4)
#     33  shared inputs for H2b and H2c
#     34  union accession set (H2b)
#     35  AMF ordination and PERMANOVA (Supplementary Fig. 5)
#     36  DE within AMF genera, with permutation null
#     37  DE within AMF families, with permutation null
#     38  Wilcoxon intervals for the per-taxon shifts
#     39  forest plot of the per-taxon shifts (Supplementary Fig. 12)
#     40  AMF reads, accessions and orthologous groups per palm transcript
#         (Supplementary Fig. 13)
#     41  correlation matrices per group (H2c)
#     42  per-pair Pearson correlation with BH; the 306 pairs
#     43  the pairs in each parent group
#     43b test of the number of pairs against library re-pairings
#     43c the 206 x 176 block in H. belmoreana against random sets
#     43d all-pairs |r| distributions, H. forsteriana vs H. belmoreana
#         (Supplementary Fig. 19)
#     44  per-group correlations of the 306 pairs
#     45  correlograms of the 306 pairs (not in the paper)
#     46  supplementary table of the pairs (Supplementary Table 7)
#     47  COG composition of the correlated palm transcripts (Supplementary Fig. 20)
#     48  hybrid genotypes from RNA-seq SNPs (Supplementary Table 8)
#     49  triangle plot of the hybrids (Supplementary Fig. 6)
#     50  colonisation and VT richness of hybrid roots (Supplementary Fig. 7)
#     51  AMF measures per palm transcript in hybrids (Supplementary Fig. 14)
#     52  palm transgressive expression in hybrids (Supplementary Table 1;
#         Supplementary Figs 8 and 9a,b)
#     52a transgressive transcripts: backcrosses against F1 hybrids; per-tree
#         counts outside the parental range
#     52b bootstrap over libraries of the transgressive proportions (PBS array)
#     52c bootstrap summary
#     52d randomisation test of the transgressive proportions (PBS array)
#     52e randomisation summary (Supplementary Table 1)
#     53  symbiosis-gene transcripts in hybrids by pathway position (figure not
#         in the paper)
#     54  AMF transgressive expression in hybrids (Supplementary Fig. 9c,d)
#     55  palm and AMF ordination of parents and hybrids (not in the paper)
#     56  palm counts for all 30 libraries (for the library table)
#     57  library table (Supplementary Table 5)
#
#   Colours. Figures that show the sample groups use one scheme throughout the
#   paper: H. belmoreana "#2f6fb3" (blue), H. forsteriana on volcanic
#   soil "#82a877" (green), H. forsteriana on calcarenite "#c8b661" (gold),
#   hybrids "#8a63a8" (purple) and, where hybrid classes are separated, F1
#   hybrids "#d46a9f" (pink) and backcrosses "#8a63a8". Points are filled
#   circles with a black outline.
#
#   Script names below are the release names; the name each script ran under
#   on the HPC is given beneath it.
#
# Input files required:
#   - sample_metadata.tsv (library, species, soil, group, flag)
#   - 23_host_DE/dds_wald.rds (Stage 2, step 13)
#   - 09_count_matrix/amf_count_matrix.tsv (Stage 2, step 09)
#   - 273a_toolkit_diamond/, 275a_delaux_diamond/ (Stage 2, step 14)
#   - 21_host_annotation/host_eggnog.emapper.annotations (Stage 2, step 16)
#   - 171_og_map/amf_acc_og.tsv (Stage 2, step 21)
#   - amf_acc_annotation.tsv (AMF accession -> genus, species, organism,
#     protein name, gene names; 599,732 UniProt Glomeromycota entries)
#   - 22_host_counts/host_transcript_counts.tsv (Stage 2, step 12)
#   - variant_sites_stringent.vcf.gz (SNP calls for the hybrid genotyping)
#   - root_qPCR_reads_abund.xlsx, confirm.csv, LSUgated_setup.RData (WP1 qPCR
#     and metabarcoding data, for step 50)
#   - 01_merged/raw_read_counts.tsv (raw read pairs per library, lane merging)
#   - 04_star_align_howea_transcriptome/, 07b_tx_decoy2_AMF_hits/,
#     17_salmon_quant/ (Stages 1 and 2, for the library table)
#
# Output:
#   - 136_DE_canonical/ (DE tables, DESeq2 objects, summary.tsv)
#   - 222_de_permutation/ (per-chunk permutation tables)
#   - 223_de_perm_summary/ (permutation summary and figure)
#   - 274_toolkit_figure/, 275_delaux_figure/ (orthologue calls and tables)
#   - 304_volcano_toolkit/ (toolkit in the species contrast; MA plot)
#   - 322_toolkit_gene_level/, 351_toolkit_soil_gene_level/
#   - 321_palm_de_cog/ (COG composition tables and figures)
#   - 326_cog_four_panels/ (COG composition figure and tests)
#   - 172_inputs/ (shared inputs), 271_amf_share/
#   - 320_palm_pca_h2a/
#   - 197_matrices_t25/, 199_perpair_t25/, 200_nested_subset/, 256_pair_figures/,
#     364_roger_published_rule/, 367_roger_block_in_hb/, 363_distributions_exact/,
#     282_correlogram_three/, 346_supp_table/, 312_cog_fisher/
#   - 292_rna_genotypes/, 326_triangle_hybrids/, 295_amf_share_hybrids/,
#     329_h3b_inheritance/, 359_h3b_roger_tests/, 358_h3b_bootstrap/,
#     360_h3b_bootstrap_summary/, 361_h3b_label_permutation/,
#     362_h3b_permutation_summary/, 319_toolkit_hybrids/, 330_h3b_amf_outside_parents/,
#     293_pca_two_versions/, H3a_colonisation_richness/
#   - 316_host_counts_rebuilt/, 348_sample_table/ (Supplementary Table 5)
#   - 204_union_t25/, 324_amf_pca_h2b/, 331_genus_union/, 332_family_union/,
#     334_union_intervals/, 333_forest_union/
################################################################################

ROOT <- "."   # project working directory
setwd(ROOT)


################################################################################
# DIFFERENTIAL EXPRESSION
################################################################################

# The 19 parent libraries (flag == "ok"; for_cal 7, for_vol 6, bel_vol 6) are
# used throughout. Species contrast: bel_vol vs for_vol. Soil contrast:
# for_vol vs for_cal. Positive log2 fold change is higher in the second-named
# group of each pair in the code (B). AMF size factors use "poscounts" because
# the AMF matrix is sparse; palm uses the DESeq2 default.


# ==============================================================================
# 22_de_canonical.R
# (HPC: 136_DE_canonical.R)
# ==============================================================================
# DESeq2 on every feature with a non-zero total in the contrast; no pre-filter,
# so low counts are handled by DESeq2 independent filtering only. Significance
# at padj < 0.05. Writes one table and one DESeq2 object per organism x
# contrast, plus summary.tsv (features entered, independent-filter threshold,
# features in the BH family, DE count). Also fits an omnibus LRT across the
# three parent groups for the palm.

# Canonical DE for WP2: NO pre-filter.
# Low-count handling is DESeq2 independent filtering only.
suppressPackageStartupMessages({
  library(DESeq2); library(data.table); library(BiocParallel)
})
OUT <- "136_DE_canonical"; dir.create(OUT, showWarnings = FALSE)
NC <- as.integer(Sys.getenv("NCPUS", "32"))
register(MulticoreParam(NC)); cat("cores:", NC, "\n")

meta  <- fread("sample_metadata.tsv")
par19 <- meta[flag == "ok" & group %in% c("for_cal","for_vol","bel_vol")]
cat("parents:", nrow(par19), "\n"); print(table(par19$group))

CN <- list(species = c("for_vol","bel_vol"), soil = c("for_vol","for_cal"))
summ <- list()

run <- function(M, tag, feat, poscounts) {
  storage.mode(M) <- "integer"
  cat("\n########", tag, "|", nrow(M), feat, "in matrix ########\n")
  for (k in names(CN)) {
    B <- CN[[k]][1]; A <- CN[[k]][2]
    s  <- c(par19[group == A, sample], par19[group == B, sample])
    Ms <- M[, s, drop = FALSE]
    Ms <- Ms[rowSums(Ms) > 0, , drop = FALSE]      # no data at all, not a filter
    cd <- data.frame(group = factor(par19[match(s, sample), group],
                                    levels = c(A, B)), row.names = s)
    d <- DESeqDataSetFromMatrix(Ms, cd, ~ group)
    d <- if (poscounts) estimateSizeFactors(d, type = "poscounts") else estimateSizeFactors(d)
    d <- suppressMessages(DESeq(d, quiet = TRUE, parallel = TRUE))
    r <- results(d, contrast = c("group", B, A), alpha = 0.05, parallel = TRUE)
    sig <- which(!is.na(r$padj) & r$padj < 0.05)

    NCn <- counts(d, normalized = TRUE); g <- as.character(cd$group)
    hi  <- ifelse(r$log2FoldChange[sig] > 0, B, A)
    dom <- if (length(sig)) sapply(seq_along(sig), function(i) {
             v <- NCn[sig[i], g == hi[i]]; max(v)/sum(v) }) else numeric(0)

    cat(sprintf("\n-- %s (%s %d vs %s %d) --\n", k, A, sum(g==A), B, sum(g==B)))
    cat(sprintf("  entered model      : %d\n", nrow(Ms)))
    cat(sprintf("  independent filter : baseMean >= %.2f (quantile %s)\n",
                metadata(r)$filterThreshold, names(metadata(r)$filterThreshold)))
    cat(sprintf("  in BH family       : %d\n", sum(!is.na(r$padj))))
    cat(sprintf("  DE (padj < 0.05)   : %d\n", length(sig)))
    cat(sprintf("  >50%% one sample    : %d of %d\n", sum(dom > 0.5), length(sig)))

    summ[[paste(tag,k)]] <<- data.table(
      organism = tag, contrast = k, n_samples = length(s),
      entered = nrow(Ms), filt_thr = round(metadata(r)$filterThreshold, 2),
      in_BH = sum(!is.na(r$padj)), DE = length(sig), dom50 = sum(dom > 0.5))

    fwrite(as.data.table(as.data.frame(r), keep.rownames = "feature")[order(padj)],
           file.path(OUT, sprintf("DE_%s_%s.tsv", tag, k)), sep = "\t")
    saveRDS(d, file.path(OUT, sprintf("dds_%s_%s.rds", tag, k)))
  }
}

pm <- counts(readRDS("23_host_DE/dds_wald.rds"))[, par19$sample]
run(pm, "palm", "transcripts", FALSE)

am <- as.matrix(fread("09_count_matrix/amf_count_matrix.tsv"), rownames = 1)
run(am[, par19$sample], "amf", "accessions", TRUE)

# omnibus LRT across the three parent groups (palm)
Mp <- pm[rowSums(pm) > 0, ]
cdp <- data.frame(group = factor(par19$group, levels = c("for_cal","for_vol","bel_vol")),
                  row.names = par19$sample)
dl <- suppressMessages(DESeq(DESeqDataSetFromMatrix(Mp, cdp, ~ group),
                             test = "LRT", reduced = ~ 1, quiet = TRUE, parallel = TRUE))
rl <- results(dl, alpha = 0.05, parallel = TRUE)
cat(sprintf("\npalm omnibus LRT (3 groups): %d of %d in BH family\n",
            sum(!is.na(rl$padj) & rl$padj < 0.05), sum(!is.na(rl$padj))))
fwrite(as.data.table(as.data.frame(rl), keep.rownames = "gene")[order(padj)],
       file.path(OUT, "LRT_palm_3group.tsv"), sep = "\t")
saveRDS(dl, file.path(OUT, "dds_palm_LRT.rds"))

cat("\n================ CANONICAL SUMMARY ================\n")
S <- rbindlist(summ); print(S)
fwrite(S, file.path(OUT, "summary.tsv"), sep = "\t")
cat("\nwritten to", OUT, "\n")


# ==============================================================================
# 23_de_permutation.R
# (HPC: 222_de_permutation.R)
# ==============================================================================
# Tests whether the observed number of DE features exceeds what random
# groupings of the same libraries produce. Within each contrast the group
# labels are reshuffled (group sizes kept) and the whole DE analysis rerun, so
# the only thing that changes is which libraries are called which group.
# Splits equal to the true grouping or its exact inverse are excluded.
# NPERM = 200 splits per contrast, drawn with a fixed seed. Each split is
# analysed exactly as in 22: DESeq2 on every feature with a non-zero total,
# padj < 0.05.
#
# Ran as a PBS array of 20 chunks (PBS_ARRAY_INDEX 0-19), each taking every
# 20th split. To run all splits in one process, set N_CHUNK=1.

suppressMessages({
  library(data.table)
  library(DESeq2)
})

NPERM   <- as.integer(Sys.getenv("NPERM", "200"))
N_CHUNK <- as.integer(Sys.getenv("N_CHUNK", "20"))
CHUNK   <- as.integer(Sys.getenv("PBS_ARRAY_INDEX", "0"))
ALPHA   <- 0.05
OUT     <- "222_de_permutation"
dir.create(OUT, showWarnings = FALSE)

say <- function(...) cat(sprintf(...), "\n", sep = "")

meta  <- fread("sample_metadata.tsv")
par19 <- meta[flag == "ok" & group %in% c("for_cal", "for_vol", "bel_vol")]

pm <- counts(readRDS("23_host_DE/dds_wald.rds"), normalized = FALSE)[, par19$sample]
am <- as.matrix(fread("09_count_matrix/amf_count_matrix.tsv"), rownames = 1)[, par19$sample]
say("palm %d x %d, AMF %d x %d", nrow(pm), ncol(pm), nrow(am), ncol(am))

contrasts <- list(
  amf_species  = list(M = "am", g = c("bel_vol", "for_vol"), pos = TRUE),
  amf_soil     = list(M = "am", g = c("for_vol", "for_cal"), pos = TRUE),
  palm_species = list(M = "pm", g = c("bel_vol", "for_vol"), pos = FALSE),
  palm_soil    = list(M = "pm", g = c("for_vol", "for_cal"), pos = FALSE)
)

## ---------------------------------------------------------------- the test
de_counts <- function(X, grp, pos) {
  if (!nrow(X)) return(c(tested = 0, de = 0))
  cd <- data.frame(group = factor(grp, levels = c("A", "B")), row.names = colnames(X))
  d  <- DESeqDataSetFromMatrix(X, cd, ~ group)
  d  <- if (pos) estimateSizeFactors(d, type = "poscounts") else estimateSizeFactors(d)
  d  <- suppressMessages(DESeq(d, quiet = TRUE))
  r  <- results(d, contrast = c("group", "B", "A"), alpha = ALPHA)
  c(tested = sum(!is.na(r$padj)), de = sum(!is.na(r$padj) & r$padj < ALPHA))
}

## --------------------------------------------------------------- run
res <- list()

for (nm in names(contrasts)) {

  cf <- contrasts[[nm]]; M <- get(cf$M)
  s  <- par19[group %in% cf$g, sample]
  true_grp <- ifelse(par19[match(s, sample), group] == cf$g[1], "A", "B")
  n1 <- sum(true_grp == "A"); n2 <- length(s) - n1

  X0 <- M[, s, drop = FALSE]
  X0 <- X0[rowSums(X0) > 0, , drop = FALSE]

  set.seed(1L)
  splits <- vector("list", NPERM); i <- 0L; tries <- 0L
  while (i < NPERM && tries < NPERM * 100L) {
    tries <- tries + 1L
    g <- rep("B", length(s)); g[sample.int(length(s), n1)] <- "A"
    if (all(g == true_grp) || all(g != true_grp)) next
    i <- i + 1L; splits[[i]] <- g
  }
  if (i < NPERM) stop("could not draw enough splits for ", nm)

  mine <- which(seq_len(NPERM) %% N_CHUNK == CHUNK)
  say(""); say("==> %s: %d v %d, %d features, %d replicates here",
               nm, n1, n2, nrow(X0), length(mine))

  for (k in mine) {
    g <- splits[[k]]
    a1 <- de_counts(X0, g, cf$pos)
    res[[length(res) + 1L]] <- data.table(
      contrast = nm, replicate = k, method = "counts_all",
      tested = a1["tested"], de = a1["de"])
    if (k %% 10 == 0) say("    replicate %3d: %d DE", k, a1["de"])
  }
  rm(X0); invisible(gc())
}

rd <- rbindlist(res)
fwrite(rd, file.path(OUT, sprintf("perm_chunk_%02d.tsv", CHUNK)), sep = "\t")
say(""); say("Wrote %s/perm_chunk_%02d.tsv (%d rows)", OUT, CHUNK, nrow(rd))


# ==============================================================================
# 24_de_permutation_summary.R
# (HPC: 223_de_permutation_summary.R)
# ==============================================================================
# Per contrast: is the observed DE count above the 95th percentile of the
# random splits? Permutation P = (k + 1)/(N + 1), where k is the number of
# splits with at least as many DE features as observed (upper tail). For the
# palm soil contrast, where only two transcripts are DE, the lower tail is
# reported as well. The observed values are the DE counts from 22 (64, 125,
# 7,632 and 2).

suppressMessages({
  library(data.table)
  library(ggplot2)
})

PERM <- "222_de_permutation"
OUT  <- "223_de_perm_summary"
dir.create(OUT, showWarnings = FALSE)

ALPHA <- 0.05
say <- function(...) cat(sprintf(...), "\n", sep = "")

f <- Sys.glob(file.path(PERM, "perm_chunk_*.tsv"))
if (!length(f)) stop("no permutation chunks found")
say("chunk files: %d", length(f))
d <- rbindlist(lapply(f, fread))
say("rows: %d, replicates per contrast/method: %s", nrow(d),
    paste(unique(d[, .N, by = .(contrast, method)]$N), collapse = ", "))

## ------------------------------------------------------- the observed counts
obs <- data.table(
  contrast = rep(c("amf_species", "amf_soil", "palm_species", "palm_soil"), each = 1),
  method = "counts_all",
  observed = c(64, 125, 7632, 2))

fwrite(obs, file.path(OUT, "observed_counts.tsv"), sep = "\t")
say(""); print(obs)

## ----------------------------------------------------------------- the test
d <- merge(d, obs, by = c("contrast", "method"))

res <- d[, {
  o <- observed[1]
  .(n_rep = .N, observed = o,
    null_min = min(de), null_median = as.numeric(median(de)),
    null_q95 = as.numeric(quantile(de, 0.95)), null_max = max(de),
    p_upper = (sum(de >= o) + 1) / (.N + 1),
    p_lower = (sum(de <= o) + 1) / (.N + 1))
}, by = .(contrast, method)]
res[, beyond_95th := observed > null_q95]
setorder(res, contrast, method)
fwrite(res, file.path(OUT, "permutation_summary.tsv"), sep = "\t")

say(""); say("=== Permutation test ===")
print(res[, .(contrast, n_rep, observed, null_median, null_q95, null_max,
              beyond_95th, p_upper = round(p_upper, 4), p_lower = round(p_lower, 4))])

say("")
for (i in seq_len(nrow(res))) {
  r <- res[i]
  say("%-13s observed %6d, null median %6.0f, 95th %6.0f  %s",
      r$contrast, r$observed, r$null_median, r$null_q95,
      if (r$beyond_95th) "BEYOND" else "not beyond")
}

say("")
say("Palm soil contrast, lower tail (is 2 suspiciously low?):")
print(res[contrast == "palm_soil", .(observed, null_median, null_min,
                                     p_lower = round(p_lower, 4))])

## ------------------------------------------------------------------ figure
lab <- c(amf_species = "AMF, species", amf_soil = "AMF, soil",
         palm_species = "palm, species", palm_soil = "palm, soil")
d[, contrast_label := factor(lab[contrast], levels = lab)]
res[, contrast_label := factor(lab[contrast], levels = lab)]

p <- ggplot(d, aes(de)) +
  geom_histogram(bins = 35, fill = "grey78", colour = "grey45", linewidth = 0.2) +
  geom_vline(data = res, aes(xintercept = null_q95), colour = "grey30",
             linetype = "22", linewidth = 0.4) +
  geom_vline(data = res, aes(xintercept = observed), colour = "#B2182B",
             linewidth = 0.7) +
  facet_wrap(~ contrast_label, nrow = 1, scales = "free") +
  labs(x = "differentially expressed features per random split", y = "replicates",
       title = "Is the observed DE count more than chance?",
       subtitle = paste("Group labels reshuffled and the analysis rerun.",
                        "Red is observed, dashed is the 95th percentile\nof the",
                        "random splits.")) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(size = 8),
        plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8.5, colour = "grey30", lineheight = 1.15))

ggsave(file.path(OUT, "de_permutation.pdf"), p, width = 10, height = 3.2, device = pdf)
fwrite(d, file.path(OUT, "permutation_raw.tsv"), sep = "\t")

say(""); say("Wrote %s/", OUT)


################################################################################
# H2a: SYMBIOSIS TOOLKIT
################################################################################

# Two published gene sets, mapped to palm transcripts through Medicago
# truncatula (Stage 2, step 14):
#   - the AM-induced set of Mateus et al. 2019 (13 Medicago accessions), chosen
#     there from Hogekamp & Kuster 2013 (BMC Genomics 14, 306)
#   - the symbiosis toolkit of Delaux et al. 2013 (16 genes)
# PT4, RAM2 and VAPYRIN are in both sets, giving 26 distinct genes. A palm
# transcript is an orthologue if its best Medicago hit (highest bitscore) is a
# toolkit entry. The resulting 27 transcripts represent 20 tested genes; they
# are tested at gene level (transcripts summed) in 28 and 29.


# ==============================================================================
# 25_toolkit_orthologs_mateus.R
# (HPC: 274_toolkit_figure.R)
# ==============================================================================
# Orthologue calls for the Mateus et al. 2019 set, the orthologue table
# (one row per toolkit entry, cf. Mateus et al. 2019 Suppl. Table 3) and the
# expression of each orthologue in the species contrast (from 22).

suppressMessages({ library(data.table) })
OUT <- "274_toolkit_figure"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

HITS   <- "273a_toolkit_diamond/palm_vs_medicago.tsv"
TKMAP  <- "273a_toolkit_diamond/toolkit12_vs_proteome.tsv"
DE     <- "136_DE_canonical/DE_palm_species.tsv"

## --- 1. ortholog calls --------------------------------------------------
# the Mateus et al. 2019 set: 13 Medicago accessions (Suppl. Table 3, NCBI)
tk <- data.table(
  gene = c("MtPT4", "MtLec5", "MtLec7", "MtGST1", "MtGlp1", "MtDxs2", "MtHa1",
           "MtVapyrin", "MtScp1", "MtFlot4", "MtCbf1", "MtBCP1", "MtRAM2"),
  acc  = c("AY116210", "DQ314207", "DQ314209", "AY134608", "AY184807", "AJ430048",
           "AJ132892", "GQ423209", "AY308957", "GU224281", "XM_013597110",
           "XM_003624619", "JN572684"))
# each accession -> best proteome entry
tm <- fread(TKMAP, header = FALSE, colClasses = list(character = 1:2),
            col.names = c("qseqid", "medtr_prot", "pident", "length", "evalue", "bitscore", "qcov", "scov"))
tm <- tm[order(qseqid, -bitscore)][!duplicated(qseqid)]
# NCBI fasta_cds_aa headers look like lcl|AY116210.1_prot_AAM76744.1_1 ; find which accession each carries
tm[, acc := sapply(qseqid, function(q) { h <- tk$acc[sapply(tk$acc, function(a) grepl(a, q, fixed = TRUE))]; if (length(h)) h[1] else NA_character_ })]
stopifnot(!anyNA(tm$acc))
tk <- merge(tk, tm[, .(acc, medtr = sub("\\.[0-9]+$", "", medtr_prot), map_pident = pident)], by = "acc", all.x = TRUE)
say("toolkit accessions mapped to proteome: %d of %d", sum(!is.na(tk$medtr)), nrow(tk))
print(tk)
fwrite(tk, file.path(OUT, "00_toolkit12_proteome_map.tsv"), sep = "\t")
tk <- tk[!is.na(medtr)]
tk <- tk[, .(gene = paste(unique(gene), collapse = "/")), by = medtr]   # Lec5/Lec7 may share one entry
hits <- fread(HITS, header = FALSE, colClasses = list(character = 1:2),
              col.names = c("palm", "medtr_prot", "pident", "length", "evalue",
                            "bitscore", "qcov", "scov"))
hits[, palm := regmatches(palm, regexpr("[0-9]{5}", palm))]
hits[, medtr := sub("\\.[0-9]+$", "", medtr_prot)]
# best Medicago hit per transcript; ties at the top bitscore are all kept and flagged
hits[, maxbit := max(bitscore), by = palm]
best <- hits[bitscore == maxbit]
best[, tie := .N > 1, by = palm]
orth <- merge(best, tk, by = "medtr")
orth <- orth[order(gene, -bitscore)]
say("tied best hits among toolkit calls: %d", sum(orth$tie))
say("palm transcripts with a Medicago best hit: %d", nrow(best))
say("of which best hit is a toolkit gene: %d, covering %d of %d toolkit entries",
    nrow(orth), uniqueN(orth$gene), nrow(tk))
fwrite(orth, file.path(OUT, "A_toolkit_orthologs.tsv"), sep = "\t")
missing <- setdiff(tk$gene, orth$gene)

# ortholog table (cf. Mateus et al. 2019 Suppl. Table 3): one row per toolkit entry
n_any <- hits[medtr %in% tk$medtr, .(palm_transcripts_hitting = uniqueN(palm)), by = medtr]
ortab <- merge(tk, n_any, by = "medtr", all.x = TRUE)
ortab[is.na(palm_transcripts_hitting), palm_transcripts_hitting := 0L]
ortab <- merge(ortab, orth[, .(palm_transcript = paste(palm, collapse = ";"),
                               pident = paste(round(pident, 1), collapse = ";"),
                               evalue = paste(format(evalue, digits = 2), collapse = ";"),
                               bitscore = paste(round(bitscore), collapse = ";"),
                               tied = any(tie)), by = medtr], by = "medtr", all.x = TRUE)
ortab[, call := fcase(is.na(palm_transcript), "not detected (no palm transcript has this gene as best hit)",
                      tied == TRUE, "family-level match (tied best hit)",
                      default = "unique best hit")]
ortab <- ortab[order(match(gene, tk$gene)),
               .(gene, medicago_accession = acc, medicago_proteome_entry = medtr, map_pident,
                 palm_transcripts_hitting, palm_transcript, pident, evalue, bitscore, call)]
fwrite(ortab, file.path(OUT, "F_ortholog_table.tsv"), sep = "\t")
cat("\nOrtholog table:\n"); print(ortab[, .(gene, palm_transcript, pident, palm_transcripts_hitting, call)])
if (length(missing)) say("no palm transcript for: %s", paste(missing, collapse = ", "))

## --- 2. expression -------------------------------------------------------
de <- fread(DE, colClasses = list(character = 1))
setnames(de, 1, "palm")
de[, palm := regmatches(palm, regexpr("[0-9]{5}", palm))]
pct <- ecdf(de$baseMean)

tab <- merge(orth[, .(gene, palm, medtr, pident, evalue, tie)],
             de[, .(palm, baseMean, log2FoldChange, padj)], by = "palm", all.x = TRUE)
tab[, baseMean_percentile := round(100 * pct(baseMean), 1)]
tab[, species_DE := !is.na(padj) & padj < 0.05]
tab <- tab[order(gene, -baseMean)]
fwrite(tab, file.path(OUT, "B_toolkit_expression.tsv"), sep = "\t")
say("\n%s", paste(capture.output(print(tab[, .(gene, palm, baseMean = round(baseMean),
     pctile = baseMean_percentile, lfc = round(log2FoldChange, 2), padj = signif(padj, 2))])), collapse = "\n"))
say("Wrote %s/", OUT)


# ==============================================================================
# 26_toolkit_orthologs_delaux.R
# (HPC: 275_delaux_figure.R)
# ==============================================================================
# As 25, for the 16-gene symbiosis toolkit of Delaux et al. 2013. The FASTA
# headers of the 16 Medicago proteins begin "GENE|", and the list below carries
# the same prefix. Medicago gene symbols, where they differ: SYMRK = DMI2,
# POLLUX = DMI1, CCaMK = DMI3, CYCLOPS = IPD3, VAPYRIN = VPY.

suppressMessages({ library(data.table) })
OUT <- "275_delaux_figure"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

HITS   <- "275a_delaux_diamond/palm_vs_medicago.tsv"
TKMAP  <- "275a_delaux_diamond/delaux_vs_proteome.tsv"
DE     <- "136_DE_canonical/DE_palm_species.tsv"

## --- 1. ortholog calls --------------------------------------------------
# the Delaux et al. 2013 toolkit: 16 genes
tk <- data.table(
  gene = c("SYMRK", "CASTOR", "POLLUX", "CCaMK", "CYCLOPS", "NSP1", "NSP2", "RAM1",
           "RAM2", "STR2", "VAPYRIN", "PT4", "NUP85", "NUP133", "NENA", "STR"))
tk[, acc := paste0(gene, "|")]
stopifnot(!anyNA(tk$acc), all(grepl("\\|$", tk$acc)))
tm <- fread(TKMAP, header = FALSE, colClasses = list(character = 1:2),
            col.names = c("qseqid", "medtr_prot", "pident", "length", "evalue", "bitscore", "qcov", "scov"))
tm <- tm[order(qseqid, -bitscore)][!duplicated(qseqid)]
# headers are GENE|... ; the list carries the GENE| prefix
tm[, acc := sub("\\|.*$", "|", qseqid)]           # exact prefix "GENE|"
if (anyNA(match(tm$acc, tk$acc)) || !all(tk$acc %in% tm$acc))
  stop(sprintf("list/FASTA mismatch. In FASTA hits not in list: %s. In list not in hits: %s",
               paste(setdiff(tm$acc, tk$acc), collapse = ","), paste(setdiff(tk$acc, tm$acc), collapse = ",")))
tk <- merge(tk, tm[, .(acc, medtr = sub("\\.[0-9]+$", "", medtr_prot), map_pident = pident)], by = "acc", all.x = TRUE)
say("toolkit accessions mapped to proteome: %d of %d", sum(!is.na(tk$medtr)), nrow(tk))
print(tk)
fwrite(tk, file.path(OUT, "00_toolkit12_proteome_map.tsv"), sep = "\t")
tk <- tk[!is.na(medtr)]
tk <- tk[, .(gene = paste(unique(gene), collapse = "/")), by = medtr]
hits <- fread(HITS, header = FALSE, colClasses = list(character = 1:2),
              col.names = c("palm", "medtr_prot", "pident", "length", "evalue",
                            "bitscore", "qcov", "scov"))
hits[, palm := regmatches(palm, regexpr("[0-9]{5}", palm))]
hits[, medtr := sub("\\.[0-9]+$", "", medtr_prot)]
# best Medicago hit per transcript; ties at the top bitscore are all kept and flagged
hits[, maxbit := max(bitscore), by = palm]
best <- hits[bitscore == maxbit]
best[, tie := .N > 1, by = palm]
orth <- merge(best, tk, by = "medtr")
orth <- orth[order(gene, -bitscore)]
say("tied best hits among toolkit calls: %d", sum(orth$tie))
say("palm transcripts with a Medicago best hit: %d", nrow(best))
say("of which best hit is a toolkit gene: %d, covering %d of %d toolkit entries",
    nrow(orth), uniqueN(orth$gene), nrow(tk))
fwrite(orth, file.path(OUT, "A_toolkit_orthologs.tsv"), sep = "\t")
missing <- setdiff(tk$gene, orth$gene)

# ortholog table (cf. Mateus et al. 2019 Suppl. Table 3): one row per toolkit entry
n_any <- hits[medtr %in% tk$medtr, .(palm_transcripts_hitting = uniqueN(palm)), by = medtr]
ortab <- merge(tk, n_any, by = "medtr", all.x = TRUE)
ortab[is.na(palm_transcripts_hitting), palm_transcripts_hitting := 0L]
ortab <- merge(ortab, orth[, .(palm_transcript = paste(palm, collapse = ";"),
                               pident = paste(round(pident, 1), collapse = ";"),
                               evalue = paste(format(evalue, digits = 2), collapse = ";"),
                               bitscore = paste(round(bitscore), collapse = ";"),
                               tied = any(tie)), by = medtr], by = "medtr", all.x = TRUE)
ortab[, call := fcase(is.na(palm_transcript), "not detected (no palm transcript has this gene as best hit)",
                      tied == TRUE, "family-level match (tied best hit)",
                      default = "unique best hit")]
ortab <- ortab[order(match(gene, tk$gene)),
               .(gene, medicago_accession = acc, medicago_proteome_entry = medtr, map_pident,
                 palm_transcripts_hitting, palm_transcript, pident, evalue, bitscore, call)]
fwrite(ortab, file.path(OUT, "F_ortholog_table.tsv"), sep = "\t")
cat("\nOrtholog table:\n"); print(ortab[, .(gene, palm_transcript, pident, palm_transcripts_hitting, call)])
if (length(missing)) say("no palm transcript for: %s", paste(missing, collapse = ", "))

## --- 2. expression -------------------------------------------------------
de <- fread(DE, colClasses = list(character = 1))
setnames(de, 1, "palm")
de[, palm := regmatches(palm, regexpr("[0-9]{5}", palm))]
pct <- ecdf(de$baseMean)

tab <- merge(orth[, .(gene, palm, medtr, pident, evalue, tie)],
             de[, .(palm, baseMean, log2FoldChange, padj)], by = "palm", all.x = TRUE)
tab[, baseMean_percentile := round(100 * pct(baseMean), 1)]
tab[, species_DE := !is.na(padj) & padj < 0.05]
tab <- tab[order(gene, -baseMean)]
fwrite(tab, file.path(OUT, "B_toolkit_expression.tsv"), sep = "\t")
say("\n%s", paste(capture.output(print(tab[, .(gene, palm, baseMean = round(baseMean),
     pctile = baseMean_percentile, lfc = round(log2FoldChange, 2), padj = signif(padj, 2))])), collapse = "\n"))
say("Wrote %s/", OUT)


# ==============================================================================
# 27_toolkit_MA.R
# (HPC: 304_volcano_toolkit.R)
# ==============================================================================
# The palm species contrast with the toolkit orthologues from 25 and 26 marked.
# Writes the per-transcript table of toolkit orthologues in the species
# contrast (read by 28) and the MA plot: every palm transcript as a point,
# log10 mean expression on x, species log2 fold change on y (positive = higher
# in H. forsteriana). Grey: not differentially expressed. Black: the 7,632 at
# BH < 0.05. Red: toolkit orthologues, filled where differentially expressed,
# open where not, labelled where differentially expressed.

suppressMessages({ library(data.table); library(DESeq2); library(ggplot2); library(ggrepel) })
OUT <- "304_volcano_toolkit"
dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
ALPHA <- 0.05

ds <- readRDS("136_DE_canonical/dds_palm_species.rds")
r  <- as.data.table(results(ds, alpha = ALPHA), keep.rownames = "gene")
say("%d transcripts tested; %d at BH < %.2f", sum(!is.na(r$padj)), sum(r$padj < ALPHA, na.rm = TRUE), ALPHA)
say("contrast: %s", paste(resultsNames(ds), collapse = " | "))

tk <- rbindlist(list(
  fread("275_delaux_figure/A_toolkit_orthologs.tsv", colClasses = list(character = "palm"))[, .(gene = palm, toolkit = gene, set = "Delaux")],
  fread("274_toolkit_figure/A_toolkit_orthologs.tsv", colClasses = list(character = "palm"))[, .(gene = palm, toolkit = gene, set = "Mateus")]))
tk <- tk[!duplicated(gene)]
r <- merge(r, tk, by = "gene", all.x = TRUE)
r[, de := !is.na(padj) & padj < ALPHA]
r[, kind := fifelse(!is.na(toolkit), fifelse(de, "toolkit, DE", "toolkit, not DE"),
                    fifelse(de, "DE", "not DE"))]
r[, kind := factor(kind, levels = c("not DE", "DE", "toolkit, not DE", "toolkit, DE"))]
r[, y := pmin(-log10(pmax(padj, 1e-300)), 200)]
r[is.na(padj), y := 0]
fwrite(r[!is.na(toolkit)][order(padj)], file.path(OUT, "toolkit_in_species_contrast.tsv"), sep = "\t")

say(""); say("=== toolkit orthologs in the species contrast ===")
print(r[!is.na(toolkit)][order(padj), .(toolkit, gene, log2FC = round(log2FoldChange, 2),
                                         padj = signif(padj, 3), de)])
say(""); say("toolkit DE: %d of %d", sum(r[!is.na(toolkit), de]), sum(!is.na(r$toolkit)))
say("all DE:     %d of %d (%.1f%%)", sum(r$de), sum(!is.na(r$padj)), 100 * mean(r$de[!is.na(r$padj)]))
ft <- fisher.test(matrix(c(sum(r[!is.na(toolkit), de]), sum(r[!is.na(toolkit), !de]),
                           sum(r[is.na(toolkit), de]),  sum(r[is.na(toolkit) & !is.na(padj), !de])), 2))
say("Fisher, toolkit vs the rest: OR = %.2f, p = %.3f", ft$estimate, ft$p.value)

## MA plot: where the toolkit genes sit in expression level
r[, ma_x := log10(baseMean + 1)]
lab <- r[!is.na(toolkit) & de == TRUE]; lab[, txt := toolkit]
q <- quantile(r[!is.na(padj), ma_x], c(0.5, 0.9))
say(""); say("expression level: median log10 baseMean %.2f, 90th %.2f; toolkit orthologs:", q[1], q[2])
print(r[!is.na(toolkit)][order(-baseMean), .(toolkit, baseMean = round(baseMean),
      pct_rank = round(100 * ecdf(r[!is.na(padj), baseMean])(baseMean)), de)])
pm <- ggplot() +
  geom_point(data = r[kind == "not DE"], aes(ma_x, log2FoldChange), colour = "grey82", size = 0.6, alpha = 0.6) +
  geom_point(data = r[kind == "DE"], aes(ma_x, log2FoldChange), colour = "grey15", size = 0.7, alpha = 0.7) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
  geom_point(data = r[kind == "toolkit, not DE"], aes(ma_x, log2FoldChange), shape = 21, size = 2.8,
             colour = "#B2182B", fill = "white", stroke = 0.9) +
  geom_point(data = r[kind == "toolkit, DE"], aes(ma_x, log2FoldChange), shape = 21, size = 2.8,
             colour = "#B2182B", fill = "#B2182B", stroke = 0.9) +
  geom_text_repel(data = lab[log2FoldChange > 0], aes(ma_x, log2FoldChange, label = txt),
                  size = 2.6, colour = "#7a1020",
                  ylim = c(max(r$log2FoldChange, na.rm = TRUE) * 0.55, NA),
                  max.overlaps = Inf, box.padding = 0.5, point.padding = 0.4, force = 8,
                  segment.size = 0.3, segment.colour = "#7a1020", min.segment.length = 0,
                  direction = "x", seed = 1) +
  geom_text_repel(data = lab[log2FoldChange < 0], aes(ma_x, log2FoldChange, label = txt),
                  size = 2.6, colour = "#7a1020",
                  ylim = c(NA, min(r$log2FoldChange, na.rm = TRUE) * 0.55),
                  max.overlaps = Inf, box.padding = 0.5, point.padding = 0.4, force = 8,
                  segment.size = 0.3, segment.colour = "#7a1020", min.segment.length = 0,
                  direction = "x", seed = 1) +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.5, size = 3, colour = "grey30",
           label = "higher in H. forsteriana", fontface = "italic") +
  annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -0.8, size = 3, colour = "grey30",
           label = "higher in H. belmoreana", fontface = "italic") +
  labs(x = expression(log[10]~"mean expression"), y = expression(log[2]~"fold change")) +
  theme_bw(base_size = 10) +
  theme(aspect.ratio = 1, panel.grid = element_blank(),
        panel.border = element_rect(colour = "grey20", fill = NA, linewidth = 0.5))
ggsave(file.path(OUT, "B_MA_toolkit.pdf"), pm, width = 8, height = 6.5, device = pdf)
say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 28_toolkit_gene_level.R
# (HPC: 322_toolkit_gene_level.R)
# ==============================================================================
# The symbiosis toolkit tested at gene level, species contrast.
#
# The 27 palm orthologs are transcripts, not genes: they represent 20 genes, and
# four of those carry two or three transcripts. At transcript level, two genes
# have transcripts differing in opposite directions between the species (NUP85,
# MtDxs2), and in two others the differing transcript is the minor copy while
# the abundant one does not differ (RAM1, STR2). Those are isoform-level
# statements. This sums counts across the transcripts of each toolkit gene and
# reruns the species contrast, so the question is whether the gene's total
# expression differs.
#
# The non-toolkit background is left at transcript level, since summing requires
# a transcript-to-gene map that exists only for the toolkit orthologs; the
# enrichment comparison is therefore reported at transcript level, as before,
# and this script addresses only the direction and identity of the toolkit hits.

suppressMessages({ library(data.table); library(DESeq2) })
OUT <- "322_toolkit_gene_level"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
ALPHA <- 0.05

tk <- rbindlist(list(
  fread("275_delaux_figure/A_toolkit_orthologs.tsv", colClasses = list(character = "palm"))[, .(transcript = palm, gene = gene)],
  fread("274_toolkit_figure/A_toolkit_orthologs.tsv", colClasses = list(character = "palm"))[, .(transcript = palm, gene = gene)]))
tk <- tk[!duplicated(transcript)]
say("%d transcripts, %d genes", nrow(tk), uniqueN(tk$gene))
print(tk[, .N, by = gene][N > 1][order(-N)])

dds <- readRDS("136_DE_canonical/dds_palm_species.rds")
cnt <- counts(dds, normalized = FALSE); cd <- as.data.frame(colData(dds))
say(""); say("contrast: %d libraries, %s", ncol(cnt), paste(names(table(cd$group)), table(cd$group), collapse = " / "))

tk <- tk[transcript %in% rownames(cnt)]
summed <- rowsum(cnt[tk$transcript, , drop = FALSE], group = tk$gene)
other  <- cnt[setdiff(rownames(cnt), tk$transcript), , drop = FALSE]
M <- rbind(summed, other)
say("gene-level matrix: %d rows (%d toolkit genes + %d other transcripts)", nrow(M), nrow(summed), nrow(other))

d <- DESeqDataSetFromMatrix(M, cd, design = ~ group)
d <- suppressMessages(DESeq(d, quiet = TRUE))
r <- as.data.table(results(d, contrast = c("group", "for_vol", "bel_vol"), alpha = ALPHA), keep.rownames = "id")
r[, de := !is.na(padj) & padj < ALPHA]
say(""); say("transcriptome-wide: %d of %d differentially expressed (%.1f%%)",
    sum(r$de), sum(!is.na(r$padj)), 100 * mean(r$de[!is.na(r$padj)]))

t_res <- r[id %in% rownames(summed)][order(padj)]
say(""); say("=== toolkit genes, summed across transcripts ===")
print(t_res[, .(gene = id, baseMean = round(baseMean), log2FC = round(log2FoldChange, 2),
                padj = signif(padj, 3), de)], nrows = 30)
say(""); say("toolkit genes DE at gene level: %d of %d", sum(t_res$de), nrow(t_res))

a <- sum(t_res$de); b <- nrow(t_res) - a
c2 <- sum(r[!id %in% rownames(summed), de]); d2 <- sum(r[!id %in% rownames(summed) & !is.na(padj), !de])
f <- fisher.test(matrix(c(a, b, c2, d2), 2))
say("background: %d of %d (%.1f%%); toolkit %d of %d (%.1f%%); OR = %.2f, P = %.2f",
    c2, c2 + d2, 100*c2/(c2+d2), a, a + b, 100*a/(a+b), f$estimate, f$p.value)

## the same genes at transcript level, for comparison
old <- fread("304_volcano_toolkit/toolkit_in_species_contrast.tsv", colClasses = list(character = "gene"))
cmp <- merge(t_res[, .(gene = id, gene_log2FC = round(log2FoldChange, 2), gene_padj = signif(padj, 3), gene_de = de)],
             old[, .(gene = toolkit, transcript = gene, tx_log2FC = round(log2FoldChange, 2), tx_de = de)],
             by = "gene", all = TRUE)
setorder(cmp, gene)
say(""); say("=== gene level against transcript level ==="); print(cmp, nrows = 40)
fwrite(t_res, file.path(OUT, "toolkit_gene_level.tsv"), sep = "\t")
fwrite(cmp, file.path(OUT, "gene_vs_transcript.tsv"), sep = "\t")
say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 29_toolkit_soil_gene_level.R
# (HPC: 351_toolkit_soil_gene_level.R)
# ==============================================================================
# 28 applied to the soil contrast: H. forsteriana volcanic vs calcarenite.
# Same toolkit transcripts, same summing, same DESeq2 object family.

suppressMessages({ library(data.table); library(DESeq2) })
OUT <- "351_toolkit_soil_gene_level"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
ALPHA <- 0.05

tk <- rbindlist(list(
  fread("275_delaux_figure/A_toolkit_orthologs.tsv",
        colClasses = list(character = "palm"))[, .(transcript = palm, gene = gene)],
  fread("274_toolkit_figure/A_toolkit_orthologs.tsv",
        colClasses = list(character = "palm"))[, .(transcript = palm, gene = gene)]))
tk <- tk[!duplicated(transcript)]
say("%d transcripts, %d genes", nrow(tk), uniqueN(tk$gene))

dds <- readRDS("136_DE_canonical/dds_palm_soil.rds")
cnt <- counts(dds, normalized = FALSE); cd <- as.data.frame(colData(dds))
say("contrast: %d libraries | %s", ncol(cnt),
    paste(names(table(cd$group)), table(cd$group), collapse = " / "))

tk <- tk[transcript %in% rownames(cnt)]
say("toolkit transcripts present: %d (%d genes)", nrow(tk), uniqueN(tk$gene))

# detection per group, before summing
nc <- counts(dds, normalized = TRUE)[tk$transcript, , drop = FALSE]
g  <- as.character(cd$group)
det <- data.table(transcript = tk$transcript, gene = tk$gene)
for (grp in unique(g)) {
  det[[paste0("mean_", grp)]] <- round(rowMeans(nc[, g == grp, drop = FALSE]), 1)
  det[[paste0("nlibs_", grp)]] <- rowSums(nc[, g == grp, drop = FALSE] > 0)
}
say(""); say("=== detection by soil, per transcript ==="); print(det, nrows = 40)
fwrite(det, file.path(OUT, "detection_by_soil.tsv"), sep = "\t")

summed <- rowsum(cnt[tk$transcript, , drop = FALSE], group = tk$gene)
other  <- cnt[setdiff(rownames(cnt), tk$transcript), , drop = FALSE]
M <- rbind(summed, other)
say(""); say("gene-level matrix: %d rows (%d toolkit genes + %d other)",
             nrow(M), nrow(summed), nrow(other))

d <- DESeqDataSetFromMatrix(M, cd, design = ~ group)
d <- suppressMessages(DESeq(d, quiet = TRUE))
lv <- levels(cd$group)
r <- as.data.table(results(d, contrast = c("group", lv[2], lv[1]), alpha = ALPHA),
                   keep.rownames = "id")
r[, de := !is.na(padj) & padj < ALPHA]
say(""); say("contrast %s vs %s", lv[2], lv[1])
say("transcriptome-wide: %d of %d DE", sum(r$de), sum(!is.na(r$padj)))

t_res <- r[id %in% rownames(summed)][order(padj)]
say(""); say("=== toolkit genes, summed, soil contrast ===")
print(t_res[, .(gene = id, baseMean = round(baseMean),
                log2FC = round(log2FoldChange, 2),
                padj = signif(padj, 3), de)], nrows = 30)
say(""); say("toolkit genes DE between soils: %d of %d", sum(t_res$de), nrow(t_res))
fwrite(t_res, file.path(OUT, "toolkit_gene_level_soil.tsv"), sep = "\t")
say(""); say("Wrote %s/", OUT)


################################################################################
# H2a: FUNCTIONAL COMPOSITION
################################################################################


# ==============================================================================
# 30_palm_de_cog.R
# (HPC: 321_palm_de_cog.R)
# ==============================================================================
# Functional composition of the species-DE palm transcripts. Compares the COG
# composition (eggNOG-mapper) of the 7,632 species-DE transcripts with all
# transcripts tested in that contrast (from 22), asking whether the genes that
# differ between the species are functionally distinctive or a cross-section
# of the transcriptome.
#
# Function unknown (COG S) and transcripts with no orthologous group are
# excluded from the test and shown separately. A transcript whose group spans
# several COG categories is counted in each; counting each transcript once
# (single-letter categories only) is reported as a sensitivity check.
# Categories with fewer than 10 assignments in total are dropped (this removes
# cell motility). Overall test: Fisher's exact test with Monte Carlo P
# (1e5 replicates); then per-category Fisher's exact tests with BH correction.

suppressMessages({ library(data.table); library(DESeq2); library(ggplot2); library(patchwork) })
OUT <- "321_palm_de_cog"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
ALPHA <- 0.05

COG <- c(A="RNA processing", B="Chromatin", C="Energy production", D="Cell cycle",
         E="Amino acid metabolism", F="Nucleotide metabolism", G="Carbohydrate metabolism",
         H="Coenzyme metabolism", I="Lipid metabolism", J="Translation", K="Transcription",
         L="Replication and repair", M="Cell wall and membrane", N="Cell motility",
         O="Protein turnover and chaperones", P="Inorganic ion transport", Q="Secondary metabolites",
         T="Signal transduction", U="Intracellular trafficking", V="Defence",
         W="Extracellular structures", Y="Nuclear structure", Z="Cytoskeleton")

r <- as.data.table(results(readRDS("136_DE_canonical/dds_palm_species.rds"), alpha = ALPHA), keep.rownames = "gene")
r <- r[!is.na(padj)]
r[, de := padj < ALPHA]
say("tested %d transcripts; %d differentially expressed (%.1f%%)", nrow(r), sum(r$de), 100*mean(r$de))

em <- fread("21_host_annotation/host_eggnog.emapper.annotations", skip = "#query", sep = "\t", quote = "", fill = TRUE)
setnames(em, 1, "query"); em <- em[, .(gene = sub("\\..*$", "", query), cog = COG_category)][!duplicated(gene)]
d <- merge(r[, .(gene, de)], em, by = "gene", all.x = TRUE)
d[, set := fifelse(de, "Species-DE", "Not DE")]
d[, bin := fifelse(is.na(cog) | cog %in% c("", "-"), "Not annotated",
           fifelse(cog == "S", "Function unknown", "named"))]
say(""); say("=== annotation status ===")
print(dcast(d[, .N, by = .(set, bin)], bin ~ set, value.var = "N", fill = 0))

## main: split multi-letter genes across categories
sp <- d[bin == "named", .(letter = strsplit(cog, "")[[1]]), by = .(gene, set)][letter %in% names(COG)]
sp[, category := COG[letter]]
tab <- dcast(sp[, .N, by = .(category, set)], category ~ set, value.var = "N", fill = 0)
M <- as.matrix(tab[, -1]); rownames(M) <- tab$category
say("dropping categories with <10 assignments: %s", paste(rownames(M)[rowSums(M) < 10], collapse = ", "))
M <- M[rowSums(M) >= 10, , drop = FALSE]
set.seed(1L); ft <- fisher.test(M, simulate.p.value = TRUE, B = 1e5)
say(""); say("MAIN: Fisher's exact, %d categories, %d assignments: p = %.4f", nrow(M), sum(M), ft$p.value)

## sensitivity: each gene once, multi-letter excluded
one <- d[bin == "named" & nchar(cog) == 1 & cog %in% names(COG)]
one[, category := COG[cog]]
M2 <- as.matrix(dcast(one[, .N, by = .(category, set)], category ~ set, value.var = "N", fill = 0)[, -1])
M2 <- M2[rowSums(M2) >= 10, , drop = FALSE]
set.seed(1L)
say("SENSITIVITY: each gene once, %d genes: p = %.4f", sum(M2), fisher.test(M2, simulate.p.value = TRUE, B = 1e5)$p.value)

per <- rbindlist(lapply(rownames(M), function(cc) {
  a <- M[cc, "Species-DE"]; b <- M[cc, "Not DE"]
  f <- fisher.test(matrix(c(a, sum(M[, "Species-DE"]) - a, b, sum(M[, "Not DE"]) - b), 2))
  data.table(category = cc, de = a, not_de = b,
             pct_de = round(100*a/sum(M[, "Species-DE"]), 1), pct_not = round(100*b/sum(M[, "Not DE"]), 1),
             odds_ratio = round(unname(f$estimate), 2), p = f$p.value)
}))
per[, p_bh := p.adjust(p, "BH")]
setorder(per, p)
say(""); print(per[, .(category, de, not_de, pct_de, pct_not, odds_ratio, p = signif(p,3), p_bh = signif(p_bh,3))])
fwrite(per, file.path(OUT, "per_category.tsv"), sep = "\t")

FILL <- c(`Species-DE` = "#0F7BA2", `Not DE` = "grey75")
bars <- function(dt, cap) ggplot(dt, aes(pct, category, fill = set)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = "grey25", linewidth = 0.2) +
  scale_fill_manual(values = FILL, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Per cent of genes", y = NULL, caption = cap) +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom", plot.caption = element_text(size = 7.5, colour = "grey30", hjust = 0))

ab <- d[, .N, by = .(set, category = fifelse(bin == "named", "named", bin))]
ab <- rbind(sp[, .N, by = .(set, category)], ab[category != "named"])
ab[, pct := 100*N/sum(N), by = set]
ord <- ab[set == "Not DE"][order(pct), category]
ab[, category := factor(category, levels = unique(c(setdiff(ord, c("Function unknown","Not annotated")), "Not annotated", "Function unknown")))]
pA <- bars(ab, "All transcripts tested. Genes in several categories are counted in each.")

pl <- melt(per[, .(category, `Species-DE` = pct_de, `Not DE` = pct_not)], id.vars = "category",
           variable.name = "set", value.name = "pct")
pl[, category := factor(category, levels = per[order(pct_not), category])]
pB <- bars(pl, sprintf("Named COG categories only. Fisher's exact test, %d categories: p = %.2f.", nrow(M), ft$p.value))

ggsave(file.path(OUT, "A_all_bins.pdf"), pA, width = 7, height = 7, device = pdf)
ggsave(file.path(OUT, "B_named_only.pdf"), pB, width = 7, height = 6, device = pdf)
ggsave(file.path(OUT, "C_combined.pdf"), wrap_plots(pA, pB, ncol = 2) + plot_annotation(tag_levels = "a"),
       width = 13, height = 7, device = pdf)
say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 31_cog_four_panels.R
# (HPC: 326_cog_four_panels.R)
# ==============================================================================
# The COG composition figure, four panels:
#   a  differentially expressed against not, every bin including function
#      unknown and unannotated
#   b  the same, named COG categories only
#   c  among the differentially expressed, those higher in each species, every
#      bin
#   d  the same, named categories only
#
# Panels a and b ask whether the transcripts that differ between the species are
# functionally distinctive (the test in 30). Panels c and d ask whether the two
# species differ in which functions they express more highly. Transcripts whose
# orthologous group spans several COG categories are counted in each. Cell
# motility is omitted throughout (four transcripts). Fisher's exact test with
# Monte Carlo P, 100,000 replicates, on each panel; per-category Fisher's exact
# tests with BH correction give the asterisks.

suppressMessages({ library(data.table); library(DESeq2); library(ggplot2); library(patchwork) })
OUT <- "326_cog_four_panels"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
ALPHA <- 0.05

# Cell motility (N) is dropped: four transcripts in total, too few to test, and
# it gives a non-estimable odds ratio in the between-species comparison.
COG <- c(A="RNA processing", B="Chromatin", C="Energy production", D="Cell cycle",
         E="Amino acid metabolism", F="Nucleotide metabolism", G="Carbohydrate metabolism",
         H="Coenzyme metabolism", I="Lipid metabolism", J="Translation", K="Transcription",
         L="Replication and repair", M="Cell wall and membrane",
         O="Protein turnover and chaperones", P="Inorganic ion transport", Q="Secondary metabolites",
         T="Signal transduction", U="Intracellular trafficking", V="Defence",
         W="Extracellular structures", Y="Nuclear structure", Z="Cytoskeleton")
EXTRA <- c("Function unknown", "Not annotated")

r <- as.data.table(results(readRDS("136_DE_canonical/dds_palm_species.rds"), alpha = ALPHA), keep.rownames = "gene")
r <- r[!is.na(padj)]
r[, de := padj < ALPHA]
em <- fread("21_host_annotation/host_eggnog.emapper.annotations", skip = "#query", sep = "\t", quote = "", fill = TRUE)
setnames(em, 1, "query"); em <- em[, .(gene = sub("\\..*$", "", query), cog = COG_category)][!duplicated(gene)]
d <- merge(r[, .(gene, de, log2FoldChange)], em, by = "gene", all.x = TRUE)
say("%d transcripts tested, %d differentially expressed", nrow(d), sum(d$de))

expand <- function(dt, grp) {
  named <- dt[!is.na(cog) & !cog %in% c("", "-", "S"),
              .(category = COG[strsplit(cog, "")[[1]]]), by = c("gene", grp)][!is.na(category)]
  other <- dt[is.na(cog) | cog %in% c("", "-", "S"),
              .(category = fifelse(!is.na(cog) & cog == "S", "Function unknown", "Not annotated")),
              by = c("gene", grp)]
  rbind(named, other)
}
# per-category Fisher with BH, for the asterisks
per_cat <- function(long, grp) {
  x <- long[!category %in% EXTRA]
  tb <- dcast(x[, .N, by = c("category", grp)], as.formula(paste("category ~", grp)), value.var = "N", fill = 0)
  M <- as.matrix(tb[, -1]); rownames(M) <- tb$category
  r <- rbindlist(lapply(rownames(M), function(cc) {
    f <- fisher.test(matrix(c(M[cc,1], sum(M[,1]) - M[cc,1], M[cc,2], sum(M[,2]) - M[cc,2]), 2))
    data.table(category = cc, odds_ratio = unname(f$estimate), p = f$p.value)
  }))
  r[, p_bh := p.adjust(p, "BH")]
  r[, star := fifelse(p_bh < 0.001, "***", fifelse(p_bh < 0.01, "**", fifelse(p_bh < 0.05, "*", "")))]
  r[]
}

fish <- function(long, grp, named_only) {
  x <- if (named_only) long[!category %in% EXTRA] else long
  tb <- dcast(x[, .N, by = c("category", grp)], as.formula(paste("category ~", grp)), value.var = "N", fill = 0)
  M <- as.matrix(tb[, -1]); rownames(M) <- tb$category
  set.seed(1L); p <- fisher.test(M, simulate.p.value = TRUE, B = 1e5)$p.value
  pc <- sweep(M, 2, colSums(M), "/") * 100
  list(p = p, n_cat = nrow(M),
       pl = melt(as.data.table(pc, keep.rownames = "category"), id.vars = "category",
                 variable.name = "set", value.name = "pct"))
}

d[, set_de := fifelse(de, "Differentially expressed", "Not differentially expressed")]
long_de <- expand(d, "set_de"); setnames(long_de, "set_de", "set")
dd <- d[de == TRUE][, set_dir := fifelse(log2FoldChange > 0, "Higher in H. forsteriana", "Higher in H. belmoreana")]
long_dir <- expand(dd, "set_dir"); setnames(long_dir, "set_dir", "set")

A <- fish(long_de, "set", FALSE); B <- fish(long_de, "set", TRUE)
star_de <- per_cat(long_de, "set"); star_dir <- per_cat(long_dir, "set")
say(""); say("=== categories significant after BH, DE vs not ==="); print(star_de[star != "", .(category, odds_ratio = round(odds_ratio,2), p_bh = signif(p_bh,3), star)])
say(""); say("=== categories significant after BH, by direction ==="); print(star_dir[star != "", .(category, odds_ratio = round(odds_ratio,2), p_bh = signif(p_bh,3), star)])
fwrite(star_de, file.path(OUT, "per_category_de.tsv"), sep = "\t"); fwrite(star_dir, file.path(OUT, "per_category_direction.tsv"), sep = "\t")
C <- fish(long_dir, "set", FALSE); D <- fish(long_dir, "set", TRUE)
for (n in c("A","B","C","D")) { x <- get(n); say("panel %s: %d categories, P = %.4f", n, x$n_cat, x$p) }

## colours: grey for differentially expressed vs not; green and blue for the species
FILL_DE  <- c(`Differentially expressed` = "grey35", `Not differentially expressed` = "grey85")
FILL_DIR <- c(`Higher in H. forsteriana` = "#82a877", `Higher in H. belmoreana` = "#2f6fb3")
LAB_DIR  <- c(`Higher in H. forsteriana` = expression("Higher in" ~ italic("H. forsteriana")),
              `Higher in H. belmoreana`  = expression("Higher in" ~ italic("H. belmoreana")))
bars <- function(x, fill, ref, sub_txt, stars = NULL, labels = waiver()) {
  pl <- copy(x$pl)
  ord <- pl[set == ref][order(pct), category]
  lv <- unique(c(setdiff(ord, EXTRA), intersect(EXTRA, ord)))
  pl[, category := factor(category, levels = lv)]
  lab <- if (is.null(stars)) NULL else merge(pl[, .(pct = max(pct)), by = category], stars[star != ""], by = "category")
  ggplot(pl, aes(pct, category, fill = set)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = "black", linewidth = 0.25) +
    { if (!is.null(lab) && nrow(lab)) geom_text(data = lab, aes(x = pct + 0.6, y = category, label = star),
        inherit.aes = FALSE, size = 3.4, hjust = 0, vjust = 0.75, colour = "grey15") } +
    scale_fill_manual(values = fill, labels = labels, name = NULL) +
    scale_x_continuous(limits = c(0, 25), breaks = seq(0, 25, 5), expand = expansion(mult = c(0, 0.02)), oob = scales::squish) +
    labs(x = "Per cent of transcripts", y = NULL, subtitle = sub_txt, caption = "* BH-adjusted P < 0.05, ** < 0.01, *** < 0.001, per category") +
    theme_classic(base_size = 9) +
    theme(legend.position = "bottom", legend.text = element_text(size = 7.5), legend.text.align = 0,
          plot.subtitle = element_text(size = 8, colour = "grey25"))
}
pfmt <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))
sub_de  <- sprintf("Fisher's exact test on named categories, %d categories: P = %s", B$n_cat, pfmt(B$p))
sub_dir <- sprintf("Fisher's exact test on named categories, %d categories: P = %s", D$n_cat, pfmt(D$p))
p <- (bars(A, FILL_DE, "Not differentially expressed", sub_de) |
      bars(B, FILL_DE, "Not differentially expressed", sub_de, star_de)) /
     (bars(C, FILL_DIR, "Higher in H. belmoreana", sub_dir, labels = LAB_DIR) |
      bars(D, FILL_DIR, "Higher in H. belmoreana", sub_dir, labels = LAB_DIR)) +
     plot_annotation(tag_levels = "a")
ggsave(file.path(OUT, "A_cog_four_panels.pdf"), p, width = 12, height = 11, device = pdf)

fwrite(data.table(panel = c("a","b","c","d"),
                  comparison = c("DE vs not, all bins", "DE vs not, named only",
                                 "direction, all bins", "direction, named only"),
                  categories = c(A$n_cat, B$n_cat, C$n_cat, D$n_cat),
                  P = c(A$p, B$p, C$p, D$p)), file.path(OUT, "fisher_tests.tsv"), sep = "\t")
say(""); say("Wrote %s/", OUT)


################################################################################
# H2a: PALM ORDINATION
################################################################################

# ==============================================================================
# 32_palm_pca.R
# (HPC: 320_palm_pca_h2a.R)
# ==============================================================================
# Fig. 4. Palm ordination, three panels, each computed on its own libraries:
#   a  all 19 parent libraries, three groups
#   b  volcanic soil only, the two palm species
#   c  H. forsteriana only, the two soils
# Salmon counts (Stage 2, step 12), VST (blind), every transcript that varies,
# PCA with prcomp. PERMANOVA (adonis2) on Euclidean distances with a dispersion
# test (betadisper), 999 permutations each.

suppressMessages({ library(data.table); library(matrixStats); library(DESeq2)
                   library(vegan); library(ggplot2); library(patchwork) })
OUT <- "320_palm_pca_h2a"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
BIOL <- c("for_vol", "for_cal", "bel_vol")
SHOW <- c("bel_vol", "for_vol", "for_cal")          # legend order
COL <- c(bel_vol = "#2f6fb3", for_vol = "#82a877", for_cal = "#c8b661")
LAB <- c(bel_vol = expression(italic("H. belmoreana")~", volcanic"),
         for_vol = expression(italic("H. forsteriana")~", volcanic"),
         for_cal = expression(italic("H. forsteriana")~", calcarenite"))

md <- fread("sample_metadata.tsv")[flag == "ok" & group %in% BIOL]
hp <- fread("22_host_counts/host_transcript_counts.tsv", colClasses = list(character = "transcript"))
PC <- as.matrix(hp[, -1]); rownames(PC) <- hp$transcript; storage.mode(PC) <- "integer"

pca_of <- function(s, tag) {
  d <- DESeqDataSetFromMatrix(PC[, s], data.frame(row.names = s, x = factor(rep("a", length(s)))), ~ 1)
  V <- assay(varianceStabilizingTransformation(estimateSizeFactors(d), blind = TRUE))
  V <- V[rowSds(V) > 0, ]
  p <- prcomp(t(V)); ve <- 100 * p$sdev^2 / sum(p$sdev^2)
  g <- factor(md[match(s, sample), group], levels = BIOL)
  set.seed(1L)
  a <- adonis2(dist(t(V)) ~ g, permutations = 999)
  b <- permutest(betadisper(dist(t(V)), droplevels(g)), permutations = 999)
  say("%s: %d libraries, %s transcripts; PC1 %.1f%%, PC2 %.1f%%; R2 = %.3f, p = %.3f (dispersion p = %.3f)",
      tag, length(s), format(nrow(V), big.mark = ","), ve[1], ve[2], a$R2[1], a$`Pr(>F)`[1], b$tab$`Pr(>F)`[1])
  list(co = data.table(sample = rownames(p$x), PC1 = p$x[,1], PC2 = p$x[,2],
                       group = md[match(rownames(p$x), sample), group]),
       ve = ve, R2 = a$R2[1], p = a$`Pr(>F)`[1], disp = b$tab$`Pr(>F)`[1], n_feat = nrow(V))
}
A <- pca_of(md$sample, "all 19, three groups")
B <- pca_of(md[group %in% c("for_vol", "bel_vol"), sample], "volcanic only, two species")
C <- pca_of(md[group %in% c("for_vol", "for_cal"), sample], "H. forsteriana only, two soils")
fwrite(rbindlist(list(A$co[, panel := "a"], B$co[, panel := "b"], C$co[, panel := "c"])), file.path(OUT, "coords.tsv"), sep = "\t")
fwrite(data.table(panel = c("a","b","c"), libraries = c(nrow(A$co), nrow(B$co), nrow(C$co)),
                  transcripts = c(A$n_feat, B$n_feat, C$n_feat), R2 = c(A$R2, B$R2, C$R2),
                  p = c(A$p, B$p, C$p), dispersion_p = c(A$disp, B$disp, C$disp)),
       file.path(OUT, "stats.tsv"), sep = "\t")

draw <- function(r) {
  r$co[, group := factor(group, levels = SHOW)]
  ggplot(r$co, aes(PC1, PC2)) +
    geom_hline(yintercept = 0, colour = "grey92", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey92", linewidth = 0.3) +
    geom_point(aes(fill = group), shape = 21, size = 3.2, colour = "black", stroke = 0.4) +
    scale_fill_manual(values = COL, labels = LAB, name = NULL, drop = TRUE) +
    labs(x = sprintf("PC1 (%.0f%%)", r$ve[1]), y = sprintf("PC2 (%.0f%%)", r$ve[2]),
         subtitle = sprintf("PERMANOVA R\u00b2 = %.2f, P = %.3f", r$R2, r$p)) +
    theme_bw(base_size = 10) +
    theme(aspect.ratio = 1,
          panel.grid = element_blank(),
          panel.border = element_rect(colour = "grey20", fill = NA, linewidth = 0.5),
          legend.position = "bottom", legend.text = element_text(size = 8.5),
          plot.subtitle = element_text(size = 8.5, colour = "grey25", lineheight = 1.2))
}
p <- (draw(A) | draw(B) | draw(C)) + plot_annotation(tag_levels = "a")
ggsave(file.path(OUT, "A_palm_pca.pdf"), p, width = 13, height = 4.8, device = pdf)
say(""); say("Wrote %s/", OUT)


################################################################################
# H2b: AMF COMMUNITY AND TAXONOMY
################################################################################

# H2b asks whether the AMF community expresses different genes depending on the
# palm species and soil. It is tested on the union accession set (34): every
# accession with more than 25 reads in every library of at least one of the
# three parent groups (8,060 accessions). The 176 accessions coupled to palm
# expression (H2c) are not used here, because they were selected by their
# correlation with palm expression and would make the H2b tests circular.


# ==============================================================================
# 33_inputs.R
# (HPC: 172_inputs.R)
# ==============================================================================
# Assembles and checks the inputs shared by the H2b and H2c analyses, saved as
# 172_inputs/inputs.rds:
#   sample_sets  the three parent groups: bel_vol (6), for_vol (6), for_cal (7)
#   palm_de      the 7,632 species-DE palm transcripts (padj < 0.05, from 22)
#   amf          the AMF accession count matrix, as it is (no filter)
#   og_map       accession -> orthologous group (eggNOG, Fungi level, 4751;
#                Stage 2, step 21)
suppressMessages({
  library(data.table)
  library(DESeq2)
})

OUT <- "172_inputs"
dir.create(OUT, showWarnings = FALSE)

META    <- "sample_metadata.tsv"
COUNTS  <- "09_count_matrix/amf_count_matrix.tsv"
OGMAP   <- "171_og_map/amf_acc_og.tsv"
DDS_SP  <- "136_DE_canonical/dds_palm_species.rds"

N_PALM_DE_CANONICAL <- 7632L
ARMS <- c(bel_vol = 6L, for_vol = 6L, for_cal = 7L)

say <- function(...) cat(sprintf(...), "\n", sep = "")

## ---------------------------------------------------------------- metadata
say("==> Sample metadata")
md <- fread(META, colClasses = "character")

need <- c("sample", "species", "soil", "group", "flag")
stopifnot(all(need %in% names(md)))

md <- md[flag == "ok" & group %in% names(ARMS)]
sample_sets <- split(md$sample, md$group)[names(ARMS)]

for (g in names(ARMS)) {
  n <- length(sample_sets[[g]])
  say("    %-8s n = %d", g, n)
  if (n != ARMS[[g]]) stop(sprintf("%s has %d samples, expected %d", g, n, ARMS[[g]]))
}

## ------------------------------------------------------------- palm DE set
say("==> Palm species DE reference set")
dds_sp <- readRDS(DDS_SP)
res    <- results(dds_sp)

cand <- list(
  padj05            = rownames(res)[which(res$padj < 0.05)],
  padj05_lfc1       = rownames(res)[which(res$padj < 0.05 & abs(res$log2FoldChange) > 1)],
  padj01            = rownames(res)[which(res$padj < 0.01)],
  padj01_lfc1       = rownames(res)[which(res$padj < 0.01 & abs(res$log2FoldChange) > 1)]
)
for (k in names(cand)) say("    %-14s %d genes", k, length(cand[[k]]))

hit <- names(cand)[vapply(cand, length, 1L) == N_PALM_DE_CANONICAL]
if (length(hit) != 1L) {
  stop(sprintf(
    "No single criterion reproduces the canonical %d palm DE genes. Check script 136 for the criteria used.",
    N_PALM_DE_CANONICAL))
}
palm_de <- cand[[hit]]
say("    using: %s  (%d genes)", hit, length(palm_de))

if (!is.character(palm_de)) stop("palm gene IDs are not character - zero padding may be lost")

## ------------------------------------------------------------- AMF counts
say("==> AMF count matrix (as it is)")
amf_dt <- fread(COUNTS, colClasses = list(character = 1))
acc    <- amf_dt[[1]]
amf    <- as.matrix(amf_dt[, -1, with = FALSE])
rownames(amf) <- acc
rm(amf_dt); invisible(gc())

say("    %d accessions x %d libraries", nrow(amf), ncol(amf))
if (nrow(amf) != 314245L) stop("unexpected accession count")

for (g in names(ARMS)) {
  miss <- setdiff(sample_sets[[g]], colnames(amf))
  if (length(miss)) stop(sprintf("%s: samples absent from count matrix: %s", g, paste(miss, collapse = ", ")))
}

## ---------------------------------------------------------------- OG map
say("==> Orthologous group map (eggNOG, level 4751 Fungi)")
og <- fread(OGMAP, colClasses = "character")
stopifnot(identical(names(og), c("accession", "og")))

if (anyDuplicated(og$accession)) stop("OG map is not many-to-one")
say("    %d accessions -> %d OG units", nrow(og), uniqueN(og$og))

og <- og[accession %in% rownames(amf)]
say("    %d of %d matrix accessions carry an OG (%.1f%%)",
    nrow(og), nrow(amf), 100 * nrow(og) / nrow(amf))

## ------------------------------------------------------------------ save
inputs <- list(
  sample_sets   = sample_sets,
  palm_de       = palm_de,
  palm_de_rule  = hit,
  amf           = amf,
  og_map        = og,
  built         = Sys.time()
)
saveRDS(inputs, file.path(OUT, "inputs.rds"))

summ <- data.table(
  metric = c("arms", paste0("n_", names(ARMS)), "palm_de_genes", "palm_de_rule",
             "amf_accessions", "og_units", "accessions_with_og"),
  value  = c(length(ARMS), unlist(lapply(sample_sets, length)), length(palm_de), hit,
             nrow(amf), uniqueN(og$og), nrow(og))
)
fwrite(summ, file.path(OUT, "input_summary.tsv"), sep = "\t")

say("")
say("Wrote %s/inputs.rds", OUT)
print(summ)


# ==============================================================================
# 34_union_filter.R
# (HPC: 204_union_filter.R)
# ==============================================================================
# Defines the union accession set. Within each of the three parent groups
# (bel_vol, for_vol, for_cal), an accession is kept if its count is strictly
# greater than 25 in every library of that group; the three surviving sets are
# unioned into one list (8,060 accessions), used for every group so that all are
# analysed on identical features. Features with no variation
# within a group are dropped from that group's matrix. AMF values are centred
# log-ratios (pseudocount 0.5); palm values are VST within the group, subset to
# the species-DE transcripts.
suppressMessages({
  library(data.table)
  library(DESeq2)
  library(matrixStats)
})

THRESH   <- as.integer(Sys.getenv("THRESH", "25"))
INP      <- "172_inputs/inputs.rds"
PALM_DDS <- "136_DE_canonical/dds_palm_LRT.rds"
OUT      <- sprintf("204_union_t%02d", THRESH)
dir.create(OUT, showWarnings = FALSE)

PSEUDO   <- 0.5
BIOL     <- c("bel_vol", "for_vol", "for_cal")

say <- function(...) cat(sprintf(...), "\n", sep = "")
say("Threshold: count > %d in every replicate. Union over %s.",
    THRESH, paste(BIOL, collapse = ", "))

inp     <- readRDS(INP)
amf     <- inp$amf
palm_de <- inp$palm_de
ss      <- inp$sample_sets

clr <- function(M, d = PSEUDO) { L <- log(M + d); sweep(L, 2, colMeans(L), "-") }

## ------------------------------------------- step 1-3: the union accession set
per_group <- lapply(BIOL, function(g) {
  A <- amf[, ss[[g]], drop = FALSE]
  rownames(A)[rowMins(A) > THRESH]
})
names(per_group) <- BIOL

union_acc <- sort(unique(unlist(per_group, use.names = FALSE)))

say("")
say("Accessions passing each group's own filter:")
for (g in BIOL) say("  %-8s (n=%d) : %6d", g, length(ss[[g]]), length(per_group[[g]]))
say("  union             : %6d", length(union_acc))

# how the union is composed - directly relevant to the rarefaction question
memb <- data.table(accession = union_acc)
for (g in BIOL) memb[, (g) := accession %in% per_group[[g]]]
memb[, n_groups := rowSums(.SD), .SDcols = BIOL]
say("")
say("Union membership - how many of the three filters each accession passes:")
print(memb[, .N, by = n_groups][order(n_groups)])
say("")
say("Passing exactly one filter, by group:")
for (g in BIOL) say("  only %-8s : %6d", g, memb[n_groups == 1 & get(g) == TRUE, .N])
say("  all three      : %6d", memb[n_groups == 3, .N])

fwrite(memb, file.path(OUT, "union_membership.tsv"), sep = "\t")
writeLines(union_acc, file.path(OUT, "union_accessions.txt"))

## --------------------------------------------------------- build the matrices
pools <- list(species_pooled = c("bel_vol", "for_vol"),
              soil_pooled    = c("for_vol", "for_cal"))
groups <- c(ss[BIOL], lapply(pools, function(g) unlist(ss[g], use.names = FALSE)))

dds_full <- readRDS(PALM_DDS)
palm_cnt <- counts(dds_full, normalized = FALSE)
palm_cd  <- as.data.frame(colData(dds_full))

report <- list()

for (g in names(groups)) {

  s <- groups[[g]]
  say(""); say("==> %s  (n = %d)", g, length(s))

  ## palm, unchanged: VST within the group, then subset to the DE reference
  cnt_g <- palm_cnt[, s, drop = FALSE]
  dg <- DESeqDataSetFromMatrix(cnt_g, colData = palm_cd[s, , drop = FALSE], design = ~ 1)
  vg <- varianceStabilizingTransformation(estimateSizeFactors(dg), blind = TRUE)
  sub_p  <- cnt_g[palm_de, , drop = FALSE]
  keep_p <- rowMaxs(sub_p) > rowMins(sub_p)
  palm_g <- assay(vg)[palm_de[keep_p], , drop = FALSE]

  ## AMF accession unit: the union set, this group's samples
  A <- amf[union_acc, s, drop = FALSE]
  va <- rowMaxs(A) > rowMins(A)
  acc_g <- clr(A[va, , drop = FALSE])

  say("    palm    : %6d genes      (%d constant)", nrow(palm_g), sum(!keep_p))
  say("    amf_acc : %6d accessions (%d of %d constant in this group)",
      nrow(acc_g), sum(!va), length(union_acc))

  stopifnot(identical(colnames(palm_g), s), identical(colnames(acc_g), s))

  saveRDS(list(arm = g, samples = s, threshold = THRESH,
               filter = "union of the three biological groups",
               palm = palm_g, amf_acc = acc_g),
          file.path(OUT, sprintf("matrices_%s.rds", g)))

  report[[g]] <- data.table(
    threshold = THRESH, arm = g, n = length(s), palm_genes = nrow(palm_g),
    union_accessions = length(union_acc), accessions_used = nrow(acc_g),
    tests_acc = as.numeric(nrow(palm_g)) * nrow(acc_g))
}

r <- rbindlist(report)
fwrite(r, file.path(OUT, "matrix_summary.tsv"), sep = "\t")
say(""); print(r)
say(""); say("Wrote %s/", OUT)

# ==============================================================================
# 35_amf_pca.R
# (HPC: 324_amf_pca_h2b.R)
# ==============================================================================
# AMF ordination for H2b, computed separately for each comparison so the
# variance percentages differ between panels:
#   all 19 parent libraries, three groups (statistics only, not drawn)
#   a  volcanic soil only, the two palm species
#   b  H. forsteriana only, the two soils
# Union accessions (34), centred log-ratio (pseudocount 0.5), PCA with prcomp.
# PERMANOVA (adonis2) on Euclidean distances with a dispersion test
# (betadisper), 999 permutations each.
suppressMessages({ library(data.table); library(matrixStats); library(vegan)
                   library(ggplot2); library(patchwork) })
MATRIX <- "original"
OUT <- "324_amf_pca_h2b"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
BIOL <- c("for_vol", "for_cal", "bel_vol")
SHOW <- c("bel_vol", "for_vol", "for_cal")          # legend order
COL <- c(bel_vol = "#2f6fb3", for_vol = "#82a877", for_cal = "#c8b661")
LAB <- c(bel_vol = expression(italic("H. belmoreana")~", volcanic"),
         for_vol = expression(italic("H. forsteriana")~", volcanic"),
         for_cal = expression(italic("H. forsteriana")~", calcarenite"))

md <- fread("sample_metadata.tsv")[flag == "ok" & group %in% BIOL]
A <- readRDS("172_inputs/inputs.rds")$amf
u <- readLines("204_union_t25/union_accessions.txt")
u <- intersect(u, rownames(A))
say("matrix: %s; %d accessions in the union; %d libraries", MATRIX, length(u), nrow(md))

clr <- function(M) { L <- log(M + 0.5); sweep(L, 2, colMeans(L), "-") }
pca_of <- function(s, tag) {
  s <- intersect(s, colnames(A))
  X <- clr(A[u, s, drop = FALSE]); X <- X[rowSds(X) > 0, , drop = FALSE]
  p <- prcomp(t(X)); ve <- 100 * p$sdev^2 / sum(p$sdev^2)
  g <- droplevels(factor(md[match(s, sample), group], levels = BIOL))
  D <- dist(t(X)); set.seed(1L)
  a <- adonis2(D ~ g, permutations = 999)
  b <- permutest(betadisper(D, g), permutations = 999)
  say("%s: %d libraries, %d accessions; PC1 %.1f%%, PC2 %.1f%%; R2 = %.3f, p = %.3f (dispersion p = %.3f)",
      tag, length(s), nrow(X), ve[1], ve[2], a$R2[1], a$`Pr(>F)`[1], b$tab$`Pr(>F)`[1])
  list(co = data.table(sample = rownames(p$x), PC1 = p$x[,1], PC2 = p$x[,2],
                       group = md[match(rownames(p$x), sample), group]),
       ve = ve, R2 = a$R2[1], p = a$`Pr(>F)`[1], disp = b$tab$`Pr(>F)`[1], n_feat = nrow(X))
}
A1 <- pca_of(md$sample, "all 19, three groups")
B1 <- pca_of(md[group %in% c("for_vol", "bel_vol"), sample], "volcanic only, two species")
C1 <- pca_of(md[group %in% c("for_vol", "for_cal"), sample], "H. forsteriana only, two soils")

fwrite(rbindlist(list(A1$co[, panel := "a"], B1$co[, panel := "b"], C1$co[, panel := "c"])),
       file.path(OUT, sprintf("coords_%s.tsv", MATRIX)), sep = "\t")
fwrite(data.table(panel = c("a","b","c"), matrix = MATRIX,
                  libraries = c(nrow(A1$co), nrow(B1$co), nrow(C1$co)),
                  accessions = c(A1$n_feat, B1$n_feat, C1$n_feat),
                  R2 = c(A1$R2, B1$R2, C1$R2), p = c(A1$p, B1$p, C1$p),
                  dispersion_p = c(A1$disp, B1$disp, C1$disp)),
       file.path(OUT, sprintf("stats_%s.tsv", MATRIX)), sep = "\t")

draw <- function(r) {
  r$co[, group := factor(group, levels = SHOW)]
  ggplot(r$co, aes(PC1, PC2)) +
    geom_hline(yintercept = 0, colour = "grey92", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey92", linewidth = 0.3) +
    geom_point(aes(fill = group), shape = 21, size = 3.2, colour = "black", stroke = 0.4) +
    scale_fill_manual(values = COL, labels = LAB, name = NULL, drop = TRUE) +
    labs(x = sprintf("PC1 (%.0f%%)", r$ve[1]), y = sprintf("PC2 (%.0f%%)", r$ve[2])) +
    theme_bw(base_size = 10) +
    theme(aspect.ratio = 1, panel.grid = element_blank(),
          panel.border = element_rect(colour = "grey20", fill = NA, linewidth = 0.5),
          legend.position = "bottom", legend.text = element_text(size = 8.5))
}
# panel a (all 19, three groups) is dropped: with no separation in any
# comparison it adds nothing that b and c do not show against their own tests.
p <- (draw(B1) | draw(C1)) + plot_annotation(tag_levels = "a")
ggsave(file.path(OUT, sprintf("A_amf_pca_%s.pdf", MATRIX)), p, width = 9, height = 4.8, device = pdf)
say(""); say("Wrote %s/", OUT)

# ==============================================================================
# 36_genus_union.R
# (HPC: 331_genus_union.R)
# ==============================================================================
# Differential expression within each AMF genus, union accession set, for the
# species contrast (bel_vol vs for_vol) and the soil contrast (for_vol vs
# for_cal). Genera with fewer than 5 accessions (MIN_N) are not tested. Per
# genus: DESeq2 with poscounts size factors, BH within the genus; the smallest
# p per genus is BH-corrected across genera; and a one-sample Wilcoxon test of
# the genus's log2 fold changes against zero asks whether the genus is shifted
# as a whole (Hodges-Lehmann estimate saved for 39). The whole procedure is
# repeated on 200 random divisions of the same libraries (NPERM), excluding the
# true grouping and its inverse; permutation P = (k + 1)/(N + 1).
# The column and file names say "genus" because the same code is reused at
# family level in 37.
suppressMessages({
  library(data.table)
  library(DESeq2)
  library(ggplot2)
})

NPERM  <- as.integer(Sys.getenv("NPERM", "200"))
ALPHA  <- 0.05
MIN_N  <- as.integer(Sys.getenv("MIN_N", "5"))   # genera smaller than this cannot be tested
NESTED <- "200_nested_subset"
ANN    <- "amf_acc_annotation.tsv"
OUT <- "331_genus_union"
dir.create(OUT, showWarnings = FALSE)

say <- function(...) cat(sprintf(...), "\n", sep = "")

# H2b asks whether the AMF community as a whole expresses different genes
# depending on the palm partner, so this runs on the union accession set (34),
# not the 176 coupled accessions. The coupled set was selected by its
# correlation with palm expression, which is an H2c criterion and would make the
# taxon test circular for H2b.
coupled <- sort(unique(readLines("204_union_t25/union_accessions.txt")))
ann <- fread(ANN, header = FALSE, colClasses = "character", select = c(1, 2),
             col.names = c("accession", "genus"))
gm <- ann[accession %in% coupled]
say("union accessions: %d, with a genus: %d", length(coupled), nrow(gm))
say("")
print(gm[, .N, by = genus][order(-N)])

md <- fread("sample_metadata.tsv")[flag == "ok" &
        group %in% c("for_vol", "for_cal", "bel_vol")]
inp <- readRDS("172_inputs/inputs.rds")

## ------------------------------------- DE within one genus, one contrast
de_one <- function(accs, s, grp) {
  M <- as.matrix(inp$amf[intersect(accs, rownames(inp$amf)), s, drop = FALSE])
  M <- M[rowSums(M) > 0, , drop = FALSE]
  if (nrow(M) < MIN_N) return(NULL)
  cd <- data.frame(group = factor(grp, levels = c("A", "B")), row.names = s)
  d  <- DESeqDataSetFromMatrix(M, cd, ~ group)
  d  <- estimateSizeFactors(d, type = "poscounts")
  d  <- suppressMessages(DESeq(d, quiet = TRUE))
  r  <- results(d, contrast = c("group", "B", "A"), alpha = ALPHA)
  lfc <- r$log2FoldChange[!is.na(r$log2FoldChange)]
  list(tested = sum(!is.na(r$padj)),
       n_de   = sum(!is.na(r$padj) & r$padj < ALPHA),
       min_p  = suppressWarnings(min(r$pvalue, na.rm = TRUE)),
       mean_lfc   = mean(lfc),
       median_lfc = median(lfc),
       pct_up     = 100 * mean(lfc > 0),
       # is this genus shifted as a whole, whether or not any single accession
       # passes? a one-sample test of its fold changes against zero
       shift_p    = if (length(lfc) >= 3) wilcox.test(lfc)$p.value else NA_real_,
       # Hodges-Lehmann estimate, so the null band uses the same statistic as
       # the point and interval drawn in 39
       shift_hl   = if (length(lfc) >= 3) median(outer(lfc, lfc, "+")[lower.tri(diag(length(lfc)), diag = TRUE)] / 2) else NA_real_,
       hits   = rownames(r)[!is.na(r$padj) & r$padj < ALPHA])
}

## the whole procedure, for one grouping of the samples
by_genus <- function(s, grp, tag, verbose = TRUE) {
  out <- rbindlist(lapply(sort(unique(gm$genus)), function(g) {
    a <- gm[genus == g, accession]
    if (length(a) < MIN_N) return(NULL)
    r <- de_one(a, s, grp)
    if (is.null(r)) return(NULL)
    data.table(genus = g, accessions = length(a), tested = r$tested,
               n_de = r$n_de, min_p = r$min_p,
               mean_lfc = r$mean_lfc, median_lfc = r$median_lfc,
               pct_up = r$pct_up, shift_p = r$shift_p, shift_hl = r$shift_hl,
               hits = paste(r$hits, collapse = ","))
  }))
  if (!nrow(out)) return(out)
  out[, padj_across := p.adjust(min_p, "BH")]
  out[, shift_padj := p.adjust(shift_p, "BH")]
  if (verbose) {
    say(""); say("=== %s ===", tag)
    print(out[order(min_p), .(genus, accessions, tested, n_de,
                              min_p = signif(min_p, 3),
                              padj_across = signif(padj_across, 3),
                              mean_lfc = round(mean_lfc, 3),
                              pct_up = round(pct_up),
                              shift_padj = signif(shift_padj, 3))])
  }
  out[]
}

run_contrast <- function(groups, tag) {
  s   <- md[group %in% groups, sample]
  grp <- ifelse(md[match(s, sample), group] == groups[1], "A", "B")
  obs <- by_genus(s, grp, tag)
  if (!nrow(obs)) { say("nothing testable for %s", tag); return(NULL) }

  n_genera_hit <- sum(obs$n_de > 0)
  total_de     <- sum(obs$n_de)
  say("")
  say("%s: %d genera return at least one DE accession, %d in total",
      tag, n_genera_hit, total_de)

  ## a community-level null could hide genera moving in opposite
  ## directions, which would cancel when pooled. So: do the genus mean
  ## fold changes disagree in sign more than chance allows, and is any genus
  ## shifted as a whole even where no single accession passes?
  n_up <- sum(obs$mean_lfc > 0); n_dn <- sum(obs$mean_lfc < 0)
  bt <- binom.test(max(n_up, n_dn), n_up + n_dn, 0.5)
  say("")
  say("genus mean fold changes: %d up, %d down (binomial p = %.3f)",
      n_up, n_dn, bt$p.value)
  say("spread of genus means: %.3f to %.3f, sd %.3f",
      min(obs$mean_lfc), max(obs$mean_lfc), sd(obs$mean_lfc))
  shifted <- obs[!is.na(shift_padj) & shift_padj < ALPHA]
  if (nrow(shifted)) {
    say("genera shifted as a whole at BH < %.2f: %d", ALPHA, nrow(shifted))
    print(shifted[, .(genus, accessions, mean_lfc = round(mean_lfc, 3),
                      pct_up = round(pct_up), shift_padj = signif(shift_padj, 3))])
  } else say("no genus is shifted as a whole at BH < %.2f", ALPHA)

  ## the same procedure on random divisions of the same samples
  n1 <- sum(grp == "A")
  set.seed(1L)
  null_genera <- integer(NPERM); null_total <- integer(NPERM)
  null_shifted <- integer(NPERM); null_min_shift <- numeric(NPERM); null_max_lfc <- numeric(NPERM)
  null_lfc <- vector("list", NPERM)
  for (i in seq_len(NPERM)) {
    repeat {
      gg <- rep("B", length(s)); gg[sample.int(length(s), n1)] <- "A"
      if (!identical(gg, grp) && !identical(gg, ifelse(grp == "A", "B", "A"))) break
    }
    nn <- by_genus(s, gg, "", verbose = FALSE)
    null_genera[i] <- if (nrow(nn)) sum(nn$n_de > 0) else 0L
    null_total[i]  <- if (nrow(nn)) sum(nn$n_de) else 0L
    null_shifted[i]   <- if (nrow(nn)) sum(!is.na(nn$shift_padj) & nn$shift_padj < ALPHA) else 0L
    null_min_shift[i] <- if (nrow(nn)) min(nn$shift_padj, na.rm = TRUE) else NA_real_
    null_max_lfc[i]   <- if (nrow(nn)) max(abs(nn$mean_lfc), na.rm = TRUE) else NA_real_
    if (nrow(nn)) null_lfc[[i]] <- data.table(replicate = i, taxon = nn[[1]],
                                              mean_lfc = nn$mean_lfc, hl_lfc = nn$shift_hl)
    if (i %% 50 == 0) say("   permutation %3d: %d genera, %d accessions",
                          i, null_genera[i], null_total[i])
  }
  n_shift <- nrow(shifted)
  obs_min <- if (nrow(obs)) min(obs$shift_padj, na.rm = TRUE) else NA_real_
  obs_maxl <- max(abs(obs$mean_lfc), na.rm = TRUE)
  say("")
  say("genera shifted:     observed %d, null median %.0f, 95th %.0f, p = %.3f",
      n_shift, median(null_shifted), quantile(null_shifted, .95), (sum(null_shifted >= n_shift) + 1) / (NPERM + 1))
  say("smallest shift p:   observed %.4g, null median %.3g, p = %.3f",
      obs_min, median(null_min_shift, na.rm = TRUE), (sum(null_min_shift <= obs_min, na.rm = TRUE) + 1) / (NPERM + 1))
  say("largest |mean LFC|: observed %.3f, null median %.3f, 95th %.3f, p = %.3f",
      obs_maxl, median(null_max_lfc, na.rm = TRUE), quantile(null_max_lfc, .95, na.rm = TRUE),
      (sum(null_max_lfc >= obs_maxl, na.rm = TRUE) + 1) / (NPERM + 1))
  p_gen <- (sum(null_genera >= n_genera_hit) + 1) / (NPERM + 1)
  p_tot <- (sum(null_total  >= total_de)     + 1) / (NPERM + 1)
  say("")
  say("genera with a hit: observed %d, null median %.0f, 95th %.0f, p = %.3f",
      n_genera_hit, median(null_genera), quantile(null_genera, 0.95), p_gen)
  say("accessions total:  observed %d, null median %.0f, 95th %.0f, p = %.3f",
      total_de, median(null_total), quantile(null_total, 0.95), p_tot)

  fwrite(obs, file.path(OUT, sprintf("%s_by_genus.tsv",
         gsub("[^a-z]", "_", tolower(tag)))), sep = "\t")
  fwrite(data.table(replicate = seq_len(NPERM), genera = null_genera,
                    accessions = null_total),
         file.path(OUT, sprintf("%s_null.tsv",
         gsub("[^a-z]", "_", tolower(tag)))), sep = "\t")
  fwrite(rbindlist(null_lfc), file.path(OUT, sprintf("%s_null_shifts.tsv",
         gsub("[^a-z]", "_", tolower(tag)))), sep = "\t")
  data.table(contrast = tag, genera_tested = nrow(obs),
             genera_with_hit = n_genera_hit, accessions_de = total_de,
             genera_up = n_up, genera_down = n_dn, sign_p = bt$p.value,
             genera_shifted = nrow(shifted),
             lfc_spread = max(obs$mean_lfc) - min(obs$mean_lfc),
             null_genera_median = median(null_genera),
             null_genera_q95 = quantile(null_genera, 0.95), p_genera = p_gen,
             null_total_median = median(null_total),
             null_total_q95 = quantile(null_total, 0.95), p_total = p_tot)
}

say(""); say("MIN_N = %d accessions for a genus to be testable", MIN_N)
res <- rbindlist(list(
  run_contrast(c("for_vol", "for_cal"), "soil, within H. forsteriana"),
  run_contrast(c("bel_vol", "for_vol"), "species, on volcanic")))
fwrite(res, file.path(OUT, "summary.tsv"), sep = "\t")
say(""); print(res)

## the genus fold changes, so the direction question is visible
fs <- Sys.glob(file.path(OUT, "*_by_genus.tsv"))
if (length(fs)) {
  pl <- rbindlist(lapply(fs, function(f) {
    d <- fread(f); d[, contrast := sub("_by_genus.tsv$", "", basename(f))][]
  }), fill = TRUE)
  pl[, contrast := gsub("_", " ", contrast)]
  g <- ggplot(pl, aes(reorder(genus, mean_lfc), mean_lfc)) +
    geom_hline(yintercept = 0, colour = "grey55", linetype = "22") +
    geom_point(aes(size = accessions,
                   fill = !is.na(shift_padj) & shift_padj < ALPHA),
               shape = 21, colour = "grey20", stroke = 0.3) +
    coord_flip() + facet_wrap(~ contrast, scales = "free_x") +
    scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey78"),
                      labels = c(`TRUE` = "shifted (BH < 0.05)",
                                 `FALSE` = "not shifted"), name = NULL) +
    scale_size_continuous(range = c(1.5, 5), name = "accessions") +
    labs(x = NULL,
         y = "mean log2 fold change  (soil: + = higher on calcarenite;  species: + = higher in H. forsteriana)",
         title = "Do the AMF genera move in opposite directions?",
         subtitle = paste("A community-level null could hide genera shifting",
                          "opposite ways and cancelling.
Each point is one",
                          "genus among the union accession set.")) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom",
          axis.text.y = element_text(face = "italic", size = 8),
          strip.background = element_rect(fill = "grey95", colour = NA),
          plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 8, colour = "grey30",
                                       lineheight = 1.15))
  ggsave(file.path(OUT, "A_genus_fold_changes.pdf"), g,
         width = 8.5, height = 5, device = pdf)
}
say(""); say("Wrote %s/", OUT)

# ==============================================================================
# 37_family_union.R
# (HPC: 332_family_union.R)
# ==============================================================================
# As 36, with accessions grouped by family instead of genus (NCBI Taxonomy;
# Glomeraceae in the broad sense). The family label is written into the column
# named "genus" so the code of 36 runs unchanged.
suppressMessages({
  library(data.table)
  library(DESeq2)
  library(ggplot2)
})

NPERM  <- as.integer(Sys.getenv("NPERM", "200"))
ALPHA  <- 0.05
MIN_N  <- as.integer(Sys.getenv("MIN_N", "5"))   # genera smaller than this cannot be tested
NESTED <- "200_nested_subset"
ANN    <- "amf_acc_annotation.tsv"
OUT <- "332_family_union"
dir.create(OUT, showWarnings = FALSE)

say <- function(...) cat(sprintf(...), "\n", sep = "")

# H2b asks whether the AMF community as a whole expresses different genes
# depending on the palm partner, so this runs on the union accession set (34),
# not the 176 coupled accessions. The coupled set was selected by its
# correlation with palm expression, which is an H2c criterion and would make the
# taxon test circular for H2b.
coupled <- sort(unique(readLines("204_union_t25/union_accessions.txt")))
ann <- fread(ANN, header = FALSE, colClasses = "character", select = c(1, 2),
             col.names = c("accession", "genus"))
gm <- ann[accession %in% coupled]

# Genus-to-family assignment, NCBI Taxonomy. Genera not listed are dropped.
FAM <- c(Ambispora     = "Ambisporaceae",
         Funneliformis = "Glomeraceae",
         Diversispora  = "Diversisporaceae",
         Dentiscutata  = "Gigasporaceae",
         Gigaspora     = "Gigasporaceae",
         Acaulospora   = "Acaulosporaceae",
         Racocetra     = "Gigasporaceae",
         Rhizophagus   = "Glomeraceae",
         Paraglomus    = "Paraglomeraceae",
         Glomus        = "Glomeraceae",
         Cetraspora    = "Gigasporaceae",
         Oehlia        = "Glomeraceae")
say(""); say("genera not in the mapping, dropped: %s",
             paste(setdiff(unique(gm$genus), names(FAM)), collapse = ", "))
gm <- gm[genus %in% names(FAM)]
gm[, genus := FAM[genus]]          # the column keeps its name; contents are families
say("families: %d, from %d accessions", uniqueN(gm$genus), nrow(gm))
say("union accessions: %d, with a genus: %d", length(coupled), nrow(gm))
say("")
print(gm[, .N, by = genus][order(-N)])

md <- fread("sample_metadata.tsv")[flag == "ok" &
        group %in% c("for_vol", "for_cal", "bel_vol")]
inp <- readRDS("172_inputs/inputs.rds")

## ------------------------------------- DE within one genus, one contrast
de_one <- function(accs, s, grp) {
  M <- as.matrix(inp$amf[intersect(accs, rownames(inp$amf)), s, drop = FALSE])
  M <- M[rowSums(M) > 0, , drop = FALSE]
  if (nrow(M) < MIN_N) return(NULL)
  cd <- data.frame(group = factor(grp, levels = c("A", "B")), row.names = s)
  d  <- DESeqDataSetFromMatrix(M, cd, ~ group)
  d  <- estimateSizeFactors(d, type = "poscounts")
  d  <- suppressMessages(DESeq(d, quiet = TRUE))
  r  <- results(d, contrast = c("group", "B", "A"), alpha = ALPHA)
  lfc <- r$log2FoldChange[!is.na(r$log2FoldChange)]
  list(tested = sum(!is.na(r$padj)),
       n_de   = sum(!is.na(r$padj) & r$padj < ALPHA),
       min_p  = suppressWarnings(min(r$pvalue, na.rm = TRUE)),
       mean_lfc   = mean(lfc),
       median_lfc = median(lfc),
       pct_up     = 100 * mean(lfc > 0),
       # is this genus shifted as a whole, whether or not any single accession
       # passes? a one-sample test of its fold changes against zero
       shift_p    = if (length(lfc) >= 3) wilcox.test(lfc)$p.value else NA_real_,
       # Hodges-Lehmann estimate, so the null band uses the same statistic as
       # the point and interval drawn in 39
       shift_hl   = if (length(lfc) >= 3) median(outer(lfc, lfc, "+")[lower.tri(diag(length(lfc)), diag = TRUE)] / 2) else NA_real_,
       hits   = rownames(r)[!is.na(r$padj) & r$padj < ALPHA])
}

## the whole procedure, for one grouping of the samples
by_genus <- function(s, grp, tag, verbose = TRUE) {
  out <- rbindlist(lapply(sort(unique(gm$genus)), function(g) {
    a <- gm[genus == g, accession]
    if (length(a) < MIN_N) return(NULL)
    r <- de_one(a, s, grp)
    if (is.null(r)) return(NULL)
    data.table(genus = g, accessions = length(a), tested = r$tested,
               n_de = r$n_de, min_p = r$min_p,
               mean_lfc = r$mean_lfc, median_lfc = r$median_lfc,
               pct_up = r$pct_up, shift_p = r$shift_p, shift_hl = r$shift_hl,
               hits = paste(r$hits, collapse = ","))
  }))
  if (!nrow(out)) return(out)
  out[, padj_across := p.adjust(min_p, "BH")]
  out[, shift_padj := p.adjust(shift_p, "BH")]
  if (verbose) {
    say(""); say("=== %s ===", tag)
    print(out[order(min_p), .(genus, accessions, tested, n_de,
                              min_p = signif(min_p, 3),
                              padj_across = signif(padj_across, 3),
                              mean_lfc = round(mean_lfc, 3),
                              pct_up = round(pct_up),
                              shift_padj = signif(shift_padj, 3))])
  }
  out[]
}

run_contrast <- function(groups, tag) {
  s   <- md[group %in% groups, sample]
  grp <- ifelse(md[match(s, sample), group] == groups[1], "A", "B")
  obs <- by_genus(s, grp, tag)
  if (!nrow(obs)) { say("nothing testable for %s", tag); return(NULL) }

  n_genera_hit <- sum(obs$n_de > 0)
  total_de     <- sum(obs$n_de)
  say("")
  say("%s: %d genera return at least one DE accession, %d in total",
      tag, n_genera_hit, total_de)

  ## a community-level null could hide genera moving in opposite
  ## directions, which would cancel when pooled. So: do the genus mean
  ## fold changes disagree in sign more than chance allows, and is any genus
  ## shifted as a whole even where no single accession passes?
  n_up <- sum(obs$mean_lfc > 0); n_dn <- sum(obs$mean_lfc < 0)
  bt <- binom.test(max(n_up, n_dn), n_up + n_dn, 0.5)
  say("")
  say("genus mean fold changes: %d up, %d down (binomial p = %.3f)",
      n_up, n_dn, bt$p.value)
  say("spread of genus means: %.3f to %.3f, sd %.3f",
      min(obs$mean_lfc), max(obs$mean_lfc), sd(obs$mean_lfc))
  shifted <- obs[!is.na(shift_padj) & shift_padj < ALPHA]
  if (nrow(shifted)) {
    say("genera shifted as a whole at BH < %.2f: %d", ALPHA, nrow(shifted))
    print(shifted[, .(genus, accessions, mean_lfc = round(mean_lfc, 3),
                      pct_up = round(pct_up), shift_padj = signif(shift_padj, 3))])
  } else say("no genus is shifted as a whole at BH < %.2f", ALPHA)

  ## the same procedure on random divisions of the same samples
  n1 <- sum(grp == "A")
  set.seed(1L)
  null_genera <- integer(NPERM); null_total <- integer(NPERM)
  null_lfc <- vector("list", NPERM)
  null_shifted <- integer(NPERM); null_min_shift <- numeric(NPERM)
  null_max_lfc <- numeric(NPERM)
  for (i in seq_len(NPERM)) {
    repeat {
      gg <- rep("B", length(s)); gg[sample.int(length(s), n1)] <- "A"
      if (!identical(gg, grp) && !identical(gg, ifelse(grp == "A", "B", "A"))) break
    }
    nn <- by_genus(s, gg, "", verbose = FALSE)
    null_genera[i] <- if (nrow(nn)) sum(nn$n_de > 0) else 0L
    null_total[i]  <- if (nrow(nn)) sum(nn$n_de) else 0L
    # the shift test needs its own null: how often does a random division make
    # some taxon move coherently, and how far?
    null_shifted[i]  <- if (nrow(nn)) sum(!is.na(nn$shift_padj) & nn$shift_padj < ALPHA) else 0L
    null_min_shift[i] <- if (nrow(nn)) min(nn$shift_padj, na.rm = TRUE) else NA_real_
    null_max_lfc[i]   <- if (nrow(nn)) max(abs(nn$mean_lfc), na.rm = TRUE) else NA_real_
    if (nrow(nn)) null_lfc[[i]] <- data.table(replicate = i, taxon = nn[[1]],
                                              mean_lfc = nn$mean_lfc, hl_lfc = nn$shift_hl)
    if (i %% 50 == 0) say("   permutation %3d: %d genera, %d accessions",
                          i, null_genera[i], null_total[i])
  }
  n_shift  <- nrow(shifted)
  obs_min  <- if (nrow(obs)) min(obs$shift_padj, na.rm = TRUE) else NA_real_
  obs_maxl <- max(abs(obs$mean_lfc), na.rm = TRUE)
  p_shift  <- (sum(null_shifted >= n_shift) + 1) / (NPERM + 1)
  p_minsh  <- (sum(null_min_shift <= obs_min, na.rm = TRUE) + 1) / (NPERM + 1)
  p_maxl   <- (sum(null_max_lfc >= obs_maxl, na.rm = TRUE) + 1) / (NPERM + 1)
  say("")
  say("taxa shifted:   observed %d, null median %.0f, 95th %.0f, p = %.3f",
      n_shift, median(null_shifted), quantile(null_shifted, 0.95), p_shift)
  say("smallest shift p: observed %.4g, null median %.3g, p = %.3f",
      obs_min, median(null_min_shift, na.rm = TRUE), p_minsh)
  say("largest |mean LFC|: observed %.3f, null median %.3f, 95th %.3f, p = %.3f",
      obs_maxl, median(null_max_lfc, na.rm = TRUE),
      quantile(null_max_lfc, 0.95, na.rm = TRUE), p_maxl)
  p_gen <- (sum(null_genera >= n_genera_hit) + 1) / (NPERM + 1)
  p_tot <- (sum(null_total  >= total_de)     + 1) / (NPERM + 1)
  say("")
  say("genera with a hit: observed %d, null median %.0f, 95th %.0f, p = %.3f",
      n_genera_hit, median(null_genera), quantile(null_genera, 0.95), p_gen)
  say("accessions total:  observed %d, null median %.0f, 95th %.0f, p = %.3f",
      total_de, median(null_total), quantile(null_total, 0.95), p_tot)

  fwrite(obs, file.path(OUT, sprintf("%s_by_genus.tsv",
         gsub("[^a-z]", "_", tolower(tag)))), sep = "\t")
  fwrite(data.table(replicate = seq_len(NPERM), genera = null_genera,
                    accessions = null_total),
         file.path(OUT, sprintf("%s_null.tsv",
         gsub("[^a-z]", "_", tolower(tag)))), sep = "\t")
  fwrite(rbindlist(null_lfc), file.path(OUT, sprintf("%s_null_shifts.tsv",
         gsub("[^a-z]", "_", tolower(tag)))), sep = "\t")
  data.table(contrast = tag, genera_tested = nrow(obs),
             genera_with_hit = n_genera_hit, accessions_de = total_de,
             genera_up = n_up, genera_down = n_dn, sign_p = bt$p.value,
             genera_shifted = n_shift,
             null_shifted_median = median(null_shifted),
             p_shifted = p_shift, p_min_shift = p_minsh,
             obs_max_lfc = obs_maxl, p_max_lfc = p_maxl,
             lfc_spread = max(obs$mean_lfc) - min(obs$mean_lfc),
             null_genera_median = median(null_genera),
             null_genera_q95 = quantile(null_genera, 0.95), p_genera = p_gen,
             null_total_median = median(null_total),
             null_total_q95 = quantile(null_total, 0.95), p_total = p_tot)
}

say(""); say("MIN_N = %d accessions for a genus to be testable", MIN_N)
res <- rbindlist(list(
  run_contrast(c("for_vol", "for_cal"), "soil, within H. forsteriana"),
  run_contrast(c("bel_vol", "for_vol"), "species, on volcanic")))
fwrite(res, file.path(OUT, "summary.tsv"), sep = "\t")
say(""); print(res)

## the genus fold changes, so the direction question is visible
fs <- Sys.glob(file.path(OUT, "*_by_genus.tsv"))
if (length(fs)) {
  pl <- rbindlist(lapply(fs, function(f) {
    d <- fread(f); d[, contrast := sub("_by_genus.tsv$", "", basename(f))][]
  }), fill = TRUE)
  pl[, contrast := gsub("_", " ", contrast)]
  g <- ggplot(pl, aes(reorder(genus, mean_lfc), mean_lfc)) +
    geom_hline(yintercept = 0, colour = "grey55", linetype = "22") +
    geom_point(aes(size = accessions,
                   fill = !is.na(shift_padj) & shift_padj < ALPHA),
               shape = 21, colour = "grey20", stroke = 0.3) +
    coord_flip() + facet_wrap(~ contrast, scales = "free_x") +
    scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey78"),
                      labels = c(`TRUE` = "shifted (BH < 0.05)",
                                 `FALSE` = "not shifted"), name = NULL) +
    scale_size_continuous(range = c(1.5, 5), name = "accessions") +
    labs(x = NULL,
         y = "mean log2 fold change  (soil: + = higher on calcarenite;  species: + = higher in H. forsteriana)",
         title = "Do the AMF genera move in opposite directions?",
         subtitle = paste("A community-level null could hide genera shifting",
                          "opposite ways and cancelling.
Each point is one",
                          "genus among the union accession set.")) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom",
          axis.text.y = element_text(face = "italic", size = 8),
          strip.background = element_rect(fill = "grey95", colour = NA),
          plot.title = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(size = 8, colour = "grey30",
                                       lineheight = 1.15))
  ggsave(file.path(OUT, "A_genus_fold_changes.pdf"), g,
         width = 8.5, height = 5, device = pdf)
}
say(""); say("Wrote %s/", OUT)

# ==============================================================================
# 38_union_intervals.R
# (HPC: 334_union_intervals.R)
# ==============================================================================
# Wilcoxon confidence intervals for the per-taxon shifts in 36 and 37. Those
# steps save only the one-sample Wilcoxon p-value, not its interval, so the
# observed pass is recomputed here (one DESeq2 fit per taxon per contrast).
# Uses the same genus-to-family map as 37.
suppressMessages({ library(data.table); library(DESeq2) })
OUT <- "334_union_intervals"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
MIN_N <- 5

inp <- readRDS("172_inputs/inputs.rds")
md  <- fread("sample_metadata.tsv")[flag == "ok" & group %in% c("for_vol","for_cal","bel_vol")]
acc <- sort(unique(readLines("204_union_t25/union_accessions.txt")))
# the annotation file has genus and species, not family; the genus-to-family
# lookup is the one used in 37, so the two analyses agree by construction
FAM <- c(Ambispora = "Ambisporaceae", Funneliformis = "Glomeraceae",
         Diversispora = "Diversisporaceae", Dentiscutata = "Gigasporaceae",
         Gigaspora = "Gigasporaceae", Acaulospora = "Acaulosporaceae",
         Racocetra = "Gigasporaceae", Rhizophagus = "Glomeraceae",
         Paraglomus = "Paraglomeraceae", Glomus = "Glomeraceae",
         Cetraspora = "Gigasporaceae", Oehlia = "Glomeraceae")
ann <- fread("amf_acc_annotation.tsv", header = FALSE, colClasses = "character", select = c(1,2),
             col.names = c("accession","genus"))
ann <- ann[genus %in% names(FAM)]
ann[, family := FAM[genus]]
ann <- ann[accession %in% acc]
say("union accessions with a taxon: %d", nrow(ann))

lfc_of <- function(a, s, grp) {
  M <- as.matrix(inp$amf[intersect(a, rownames(inp$amf)), s, drop = FALSE])
  M <- M[rowSums(M) > 0, , drop = FALSE]
  if (!nrow(M)) return(NULL)
  cd <- data.frame(group = factor(grp, levels = c("A","B")), row.names = colnames(M))
  d <- estimateSizeFactors(DESeqDataSetFromMatrix(M, cd, ~ group), type = "poscounts")
  r <- results(suppressMessages(DESeq(d, quiet = TRUE)), contrast = c("group","B","A"))
  r$log2FoldChange[!is.na(r$log2FoldChange)]
}

res <- rbindlist(lapply(list(
    list(cmp = "species", g = c("for_vol","bel_vol")),
    list(cmp = "soil",    g = c("for_vol","for_cal"))), function(cf) {
  s <- md[group %in% cf$g, sample]
  grp <- ifelse(md[match(s, sample), group] == cf$g[1], "A", "B")
  rbindlist(lapply(c("genus","family"), function(rk) {
    taxa <- ann[, .N, by = c(rk)][N >= MIN_N][[rk]]
    rbindlist(lapply(taxa, function(tx) {
      a <- ann[get(rk) == tx, accession]
      lfc <- lfc_of(a, s, grp)
      if (is.null(lfc) || length(lfc) < 3) return(NULL)
      w <- suppressWarnings(wilcox.test(lfc, conf.int = TRUE))
      data.table(taxon = tx, rank = fifelse(rk == "genus", "Genus", "Family"),
                 contrast = cf$cmp, n = length(a), estimate = unname(w$estimate),
                 lo = w$conf.int[1], hi = w$conf.int[2], p = w$p.value)
    }))
  }))
}))
say("rows: %d", nrow(res))
print(res[order(p)][1:6, .(taxon, rank, contrast, n, estimate = round(estimate,3),
                           lo = round(lo,3), hi = round(hi,3), p = signif(p,3))])
fwrite(res, file.path(OUT, "intervals.tsv"), sep = "\t")
say(""); say("Wrote %s/", OUT)

# ==============================================================================
# 39_forest_union.R
# (HPC: 333_forest_union.R)
# ==============================================================================
# Forest plot of the per-taxon expression shifts, union accession set, every
# genus and family with at least 5 accessions, both contrasts. Point and
# interval: Hodges-Lehmann estimate and Wilcoxon confidence interval (38). Grey
# band: 2.5th-97.5th percentile of that taxon's Hodges-Lehmann estimate across
# the 200 random divisions of the same libraries (36, 37).
suppressMessages({ library(data.table); library(ggplot2) })
OUT <- "333_forest_union"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

grab <- function(dir, rank) rbindlist(lapply(
  c(species = "species__on_volcanic", soil = "soil__within_h__forsteriana"), function(cmp) {
    o <- fread(sprintf("%s/%s_by_genus.tsv", dir, cmp))
    n <- fread(sprintf("%s/%s_null_shifts.tsv", dir, cmp))
    # band from the Hodges-Lehmann estimate, matching the point and the interval
    b <- n[, .(null_lo = quantile(hl_lfc, .025, na.rm = TRUE),
               null_hi = quantile(hl_lfc, .975, na.rm = TRUE)), by = taxon]
    merge(o[, .(taxon = genus, n = accessions, estimate = mean_lfc)], b, by = "taxon")
  }), idcol = "contrast")[, rank := rank][]

d <- rbind(grab("331_genus_union", "Genus"), grab("332_family_union", "Family"))
# point and interval must come from the same estimator: wilcox.test returns the
# Hodges-Lehmann estimate, so plot that rather than the arithmetic mean, which
# can fall outside an interval built around the median of pairwise averages
ci <- fread("334_union_intervals/intervals.tsv")[, .(taxon, rank, contrast, hl = estimate, lo, hi)]
d <- merge(d, ci, by = c("taxon", "rank", "contrast"), all.x = TRUE)
d[, estimate_mean := estimate][, estimate := hl]
d[, inside := estimate >= null_lo & estimate <= null_hi]
say("taxa: %d rows; inside their null band: %d", nrow(d), sum(d$inside))
print(d[order(-abs(estimate)), .(taxon, rank, contrast, n, estimate = round(estimate, 3),
                                 null_lo = round(null_lo, 3), null_hi = round(null_hi, 3), inside)][1:6])
fwrite(d, file.path(OUT, "estimates_with_null.tsv"), sep = "\t")

d[, label_taxon := sprintf("italic('%s')~'(%d)'", taxon, n)]
d[, rank := factor(rank, levels = c("Genus", "Family"))]
d[, contrast := factor(contrast, levels = c("species", "soil"),
                       labels = c("Between~palm~species*','~volcanic~soil",
                                  "Between~soils*','~italic('H. forsteriana')"))]
setorder(d, rank, -estimate)
d[, label_taxon := factor(label_taxon, levels = rev(unique(label_taxon)))]

p <- ggplot(d, aes(estimate, label_taxon)) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.35) +
  geom_linerange(aes(xmin = null_lo, xmax = null_hi, y = label_taxon),
                 colour = "grey93", linewidth = 3.4, lineend = "butt") +
  geom_linerange(aes(xmin = null_lo, xmax = null_lo, y = label_taxon),
                 colour = "grey78", linewidth = 3.4, lineend = "butt") +
  geom_linerange(aes(xmin = null_hi, xmax = null_hi, y = label_taxon),
                 colour = "grey78", linewidth = 3.4, lineend = "butt") +
  geom_linerange(aes(xmin = lo, xmax = hi, y = label_taxon),
                 colour = "grey25", linewidth = 0.6, lineend = "round") +
  geom_point(shape = 21, size = 2.6, fill = "white", colour = "grey15", stroke = 0.6) +
  facet_grid(rank ~ contrast, scales = "free_y", space = "free_y", labeller = label_parsed) +
  scale_y_discrete(labels = function(x) parse(text = x)) +
  labs(x = expression(log[2]~"fold change"), y = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_blank(), strip.background = element_blank(),
        strip.text = element_text(size = 8.5, face = "bold"), legend.position = "none")
ggsave(file.path(OUT, "A_forest_union.pdf"), p, width = 9, height = 6.5, device = pdf)
say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 40_amf_share.R
# (HPC: 271_amf_share.R)
# ==============================================================================
# Sampling check for H2b: does the amount or breadth of AMF expression differ
# between the palm species or soils? Per library, from raw counts before any
# filtering: AMF reads per palm read, AMF accessions detected per palm
# transcript detected, and AMF orthologous groups detected per palm transcript
# detected (accessions summed into Fungi-level groups, Stage 2, step 21). Many
# accessions are near-identical proteins from different AMF species, so the
# orthologous group is the gene-level unit. Two-sided Mann-Whitney U tests
# (wilcox.test) for species on volcanic soil and for soil within
# H. forsteriana; Kruskal-Wallis across the three groups. Union-filtered read
# and detection counts (34) are written alongside but not tested.
suppressMessages({
  library(data.table)
  library(ggplot2)
})

UNION <- "204_union_t25/union_accessions.txt"
OUT   <- "271_amf_share"
dir.create(OUT, showWarnings = FALSE)

GRP <- data.table(
  group  = c("bel_vol", "for_vol", "for_cal"),
  label  = c("H. belmoreana\nvolcanic", "H. forsteriana\nvolcanic",
             "H. forsteriana\ncalcarenite"),
  colour = c("#2f6fb3", "#82a877", "#c8b661"))
cols <- setNames(GRP$colour, GRP$label)

say <- function(...) cat(sprintf(...), "\n", sep = "")

md <- fread("sample_metadata.tsv")[flag == "ok" & group %in% GRP$group]
md <- merge(md[, .(sample, group)], GRP, by = "group")
md[, label := factor(label, levels = GRP$label)]
md[, species := ifelse(group == "bel_vol", "H. belmoreana", "H. forsteriana")]
md[, soil := ifelse(group == "for_cal", "calcarenite", "volcanic")]

inp  <- readRDS("172_inputs/inputs.rds")
A    <- inp$amf[, md$sample, drop = FALSE]
suppressMessages(library(DESeq2))
P <- counts(readRDS("136_DE_canonical/dds_palm_LRT.rds"),
            normalized = FALSE)[, md$sample, drop = FALSE]
say("AMF %d accessions, palm %d genes, %d samples", nrow(A), nrow(P), ncol(A))

u  <- readLines(UNION)
Au <- A[intersect(u, rownames(A)), , drop = FALSE]
say("union-filtered AMF: %d accessions", nrow(Au))

# An accession is not a gene. The AMF database holds 314,245 accessions but many
# are near-identical proteins from different species, so counting accessions
# against palm genes compares unlike units and inflates the AMF side several
# fold. The orthologous group is the gene-level unit - 7,338 groups - so the
# ratio is also given that way.
ogm <- inp$og_map
setnames(ogm, 1:2, c("accession", "og"))
ogm <- ogm[accession %in% rownames(A)]
Aog <- rowsum(A[ogm$accession, , drop = FALSE], group = ogm$og, reorder = TRUE)
say("AMF collapsed to orthologous groups: %d units (%d of %d accessions mapped)",
    nrow(Aog), nrow(ogm), nrow(A))

d <- data.table(
  sample        = md$sample,
  group         = md$group,
  label         = md$label,
  species       = md$species,
  soil          = md$soil,
  amf_reads     = colSums(A),
  palm_reads    = colSums(P),
  amf_detected  = colSums(A > 0),
  palm_detected = colSums(P > 0),
  amf_reads_union = colSums(Au),
  amf_detected_union = colSums(Au > 0),
  amf_og_detected = colSums(Aog > 0))
d[, read_ratio        := amf_reads / palm_reads]
d[, detected_ratio    := amf_detected / palm_detected]
d[, read_ratio_union  := amf_reads_union / palm_reads]
d[, pct_amf_of_total  := 100 * amf_reads / (amf_reads + palm_reads)]
d[, og_detected_ratio := amf_og_detected / palm_detected]
# label carries a newline for the figure strips; flatten before writing or
# fwrite quotes it and the rows split when the file is read back
fwrite(copy(d)[, label := gsub("\n", " ", label)],
       file.path(OUT, "per_sample.tsv"), sep = "\t")

say("")
print(d[, .(sample, group, amf_reads, palm_reads,
            read_ratio = round(read_ratio, 4),
            pct_amf = round(pct_amf_of_total, 2),
            detected_ratio = round(detected_ratio, 3))][order(group)])

## ------------------------------------------------------------------ tests
MEASURES <- c(read_ratio = "AMF reads / palm reads",
              detected_ratio = "AMF accessions detected / palm transcripts detected",
              og_detected_ratio = "AMF orthologous groups detected / palm transcripts detected")

res <- rbindlist(lapply(names(MEASURES), function(v) {
  x <- d[[v]]
  kw <- kruskal.test(x ~ factor(d$group))
  i  <- d$group %in% c("bel_vol", "for_vol")           # species, volcanic only
  sp <- wilcox.test(x[i] ~ d$species[i])
  j  <- d$group %in% c("for_vol", "for_cal")           # soil, forsteriana only
  so <- wilcox.test(x[j] ~ d$soil[j])
  data.table(measure = MEASURES[[v]], variable = v,
             for_vol = mean(x[d$group == "for_vol"]),
             for_cal = mean(x[d$group == "for_cal"]),
             bel_vol = mean(x[d$group == "bel_vol"]),
             kruskal_p = kw$p.value,
             species_p = sp$p.value,
             soil_p    = so$p.value)
}))
fwrite(res, file.path(OUT, "tests.tsv"), sep = "\t")

say(""); say("=== group means and tests ===")
print(res[, .(variable,
              for_vol = signif(for_vol, 3), for_cal = signif(for_cal, 3),
              bel_vol = signif(bel_vol, 3),
              kruskal_p = round(kruskal_p, 3),
              species_p = round(species_p, 3),
              soil_p    = round(soil_p, 3))])

## ------------------------------------------------------------------ figure
pl <- melt(d[, c("sample", "label", names(MEASURES)), with = FALSE],
           id.vars = c("sample", "label"), variable.name = "variable",
           value.name = "value")
pl <- merge(pl, res[, .(variable, measure, kruskal_p)], by = "variable")
UNITS <- c(og_detected_ratio = "AM fungal orthologous groups per palm transcript",
           detected_ratio    = "AM fungal accessions per palm transcript",
           read_ratio        = "AM fungal reads per palm read",
           pct_amf_of_total  = "per cent")
pl[, panel := sprintf("%s\nKruskal-Wallis p = %.2f", measure, kruskal_p)]
pl[, ylab := UNITS[as.character(variable)]]

panels <- lapply(names(MEASURES), function(v) {
  x <- pl[variable == v]
  kp <- res[variable == v, kruskal_p]
  ggplot(x, aes(label, value, fill = label)) +
    geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.3,
                 colour = "grey30", linewidth = 0.4) +
    geom_point(shape = 21, size = 2.2, colour = "black", stroke = 0.3,
               position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    scale_fill_manual(values = cols, guide = "none") +
    scale_x_discrete(labels = function(z) parse(text = sprintf(
      "atop(italic('%s'), '(%s)')",
      sub("H. belmoreana", "H. b", sub("H. forsteriana", "H. f", sub("\n.*$", "", z))),
      sub("^volcanic$", "vol.", sub("^calcarenite$", "cal.", sub("^.*\n", "", z)))))) +
    scale_y_continuous(expand = expansion(mult = 0.12)) +
    labs(x = NULL, y = UNITS[[v]]) +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(size = 11, lineheight = 0.95, colour = "grey15"),
          axis.text.y = element_text(size = 10, colour = "grey15"),
          axis.title.y = element_text(size = 11),
          plot.subtitle = element_text(size = 8, colour = "grey25",
                                       lineheight = 1.1))
})

suppressMessages(library(patchwork))
names(panels) <- names(MEASURES)
for (v in names(panels))
  ggsave(file.path(OUT, sprintf("%s.pdf", v)), panels[[v]],
         width = 3.6, height = 4.2, device = pdf)

comb <- wrap_plots(panels, nrow = 1) +
  plot_annotation(tag_levels = "a", theme = theme())
ggsave(file.path(OUT, "A_amf_share.pdf"), comb, width = 10.5, height = 4.8,
       device = pdf)

say(""); say("Wrote %s/", OUT)


################################################################################
# H2c: PALM-AMF CORRELATION
################################################################################

# Pearson correlations between palm and AMF expression across the 13
# H. forsteriana libraries (both soils combined): variance-stabilised counts of
# the 7,621 species-DE palm transcripts whose counts vary among the 13 libraries against
# centred log-ratio counts (pseudocount 0.5) of the 1,954 AMF accessions with
# more than 25 reads in all 13 libraries; 14,891,434 pairs, BH correction,
# adjusted P < 0.05 (|r| >= 0.946): 306 pairs of 206 palm transcripts and 176
# AMF accessions. The pairs are then followed into each parent group.


# ==============================================================================
# 41_correlation_matrices.R
# (HPC: 197_matrices_accfirst.R)
# ==============================================================================
# Builds the palm and AMF matrices for the correlations, one per group: the
# three parent groups and the two pooled sets (species: bel_vol + for_vol;
# soil: for_vol + for_cal, i.e. the 13 H. forsteriana libraries, used for
# selection in 42). Palm: VST within the group (blind), subset to the species-DE
# transcripts that vary within it. AMF: accessions with a count strictly
# greater than 25 in every library of the group, centred log-ratio
# (pseudocount 0.5), dropping any that do not vary.

suppressMessages({
  library(data.table)
  library(DESeq2)
  library(matrixStats)
})

THRESH   <- as.integer(Sys.getenv("THRESH", "25"))
INP      <- "172_inputs/inputs.rds"
PALM_DDS <- "136_DE_canonical/dds_palm_LRT.rds"
OUT      <- sprintf("197_matrices_t%02d", THRESH)
dir.create(OUT, showWarnings = FALSE)

PSEUDO <- 0.5

say <- function(...) cat(sprintf(...), "\n", sep = "")
say("Threshold: count > %d in every sample.", THRESH)

inp     <- readRDS(INP)
amf     <- inp$amf
palm_de <- inp$palm_de
ss      <- inp$sample_sets

pools  <- list(species_pooled = c("bel_vol", "for_vol"),
               soil_pooled    = c("for_vol", "for_cal"))
groups <- c(ss, lapply(pools, function(g) unlist(ss[g], use.names = FALSE)))

clr <- function(M, d = PSEUDO) { L <- log(M + d); sweep(L, 2, colMeans(L), "-") }

dds_full <- readRDS(PALM_DDS)
palm_cnt <- counts(dds_full, normalized = FALSE)
palm_cd  <- as.data.frame(colData(dds_full))

report <- list()

for (g in names(groups)) {

  s <- groups[[g]]
  say(""); say("==> %s  (n = %d)", g, length(s))

  ## palm, unchanged
  cnt_g <- palm_cnt[, s, drop = FALSE]
  dds_g <- DESeqDataSetFromMatrix(cnt_g, colData = palm_cd[s, , drop = FALSE], design = ~ 1)
  dds_g <- estimateSizeFactors(dds_g)
  vsd_g <- varianceStabilizingTransformation(dds_g, blind = TRUE)
  sub_p  <- cnt_g[palm_de, , drop = FALSE]
  keep_p <- rowMaxs(sub_p) > rowMins(sub_p)
  palm_g <- assay(vsd_g)[palm_de[keep_p], , drop = FALSE]

  A <- amf[, s, drop = FALSE]

  ## accession unit
  ka <- rowMins(A) > THRESH
  Af <- A[ka, , drop = FALSE]
  va <- rowMaxs(Af) > rowMins(Af)
  acc_g <- clr(Af[va, , drop = FALSE])

  say("    palm    : %6d genes", nrow(palm_g))
  say("    amf_acc : %6d accessions", nrow(acc_g))

  stopifnot(identical(colnames(palm_g), s), identical(colnames(acc_g), s))

  saveRDS(list(arm = g, samples = s, threshold = THRESH,
               palm = palm_g, amf_acc = acc_g),
          file.path(OUT, sprintf("matrices_%s.rds", g)))

  report[[g]] <- data.table(
    threshold = THRESH, arm = g, n = length(s), palm_genes = nrow(palm_g),
    accessions = nrow(acc_g))
}

r <- rbindlist(report)
fwrite(r, file.path(OUT, "matrix_summary.tsv"), sep = "\t")
say(""); print(r)
say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 42_pair_selection.R
# (HPC: 194_perpair_fdr.R)
# ==============================================================================
# Pearson correlation of every palm transcript with every AMF accession, per
# group, with Benjamini-Hochberg correction across all pairs (alpha 0.05).
# Rows are z-scored (sd with n - 1) and r = Pz Qz' / (n - 1). Because p is a
# strictly decreasing function of |r| at fixed n, the BH decision reduces to a
# critical |r|: one blocked pass builds a fine histogram of |r| (resolution
# 5e-6), the critical value is solved from it, and a second pass extracts the
# surviving pairs, so the full set of pairs is never held in memory. The paper
# uses the soil-pooled group (13 H. forsteriana libraries): 7,621 x 1,954 =
# 14,891,434 tests, critical |r| 0.946, 306 pairs.

suppressMessages({
  library(data.table)
  library(matrixStats)
})

THRESH <- as.integer(Sys.getenv("THRESH", "25"))
MAT <- Sys.getenv("MATDIR", sprintf("197_matrices_t%02d", THRESH))
OUT <- Sys.getenv("OUTDIR", sprintf("199_perpair_t%02d", THRESH))
dir.create(OUT, showWarnings = FALSE)

ALPHA <- 0.05
BLOCK <- 500L
NBIN  <- 200000L          # |r| resolution 5e-6

say <- function(...) cat(sprintf(...), "\n", sep = "")

zrows <- function(M) {
  mu <- rowMeans(M); sd <- rowSds(M); sd[sd == 0] <- NA_real_
  (M - mu) / sd
}
p_from_r <- function(r, n) {
  r <- pmin(pmax(r, -0.9999999), 0.9999999)
  2 * pt(abs(r * sqrt((n - 2) / (1 - r^2))), df = n - 2, lower.tail = FALSE)
}

arms <- sub("^matrices_(.*)\\.rds$", "\\1",
            basename(Sys.glob(file.path(MAT, "matrices_*.rds"))))
say("Threshold %d, arms: %s", THRESH, paste(arms, collapse = ", "))

summ <- list()

for (arm in arms) {
  m <- readRDS(file.path(MAT, sprintf("matrices_%s.rds", arm)))
  n <- length(m$samples); denom <- n - 1

  Pz <- zrows(m$palm); Pz <- Pz[!is.na(Pz[, 1]), , drop = FALSE]

  for (unit in c("amf_acc")) {
    Qz <- zrows(m[[unit]]); Qz <- Qz[!is.na(Qz[, 1]), , drop = FALSE]
    mtot <- as.numeric(nrow(Pz)) * nrow(Qz)

    ## pass 1: histogram of |r|
    h <- numeric(NBIN)
    for (s in seq(1L, nrow(Pz), by = BLOCK)) {
      e <- min(s + BLOCK - 1L, nrow(Pz))
      R <- abs(tcrossprod(Pz[s:e, , drop = FALSE], Qz) / denom)
      R[!is.finite(R)] <- NA_real_
      idx <- as.integer(pmin(floor(R * NBIN) + 1L, NBIN))
      h <- h + tabulate(idx[!is.na(idx)], nbins = NBIN)
      rm(R, idx)
    }

    ## solve for the critical |r|: largest k with p(r_(k)) <= k*alpha/m
    cum   <- rev(cumsum(rev(h)))                 # cum[i] = pairs with |r| >= edge i
    edges <- (seq_len(NBIN) - 1L) / NBIN
    pe    <- p_from_r(edges, n)
    ok    <- which(pe <= cum * ALPHA / mtot)
    crit  <- if (length(ok)) edges[min(ok)] else Inf
    n_sig_est <- if (is.finite(crit)) cum[min(ok)] else 0

    say("")
    say("==> %s / %s   n = %d   %s tests", arm, unit, n, format(mtot, big.mark = ","))
    say("    BH floor for the smallest p : %.3e", ALPHA / mtot)
    say("    critical |r| at BH < %.2f   : %s", ALPHA,
        if (is.finite(crit)) sprintf("%.6f", crit) else "not reached")
    say("    pairs surviving             : %d", n_sig_est)

    ## pass 2: extract the survivors
    if (is.finite(crit) && n_sig_est > 0 && n_sig_est <= 5e6) {
      out <- list()
      for (s in seq(1L, nrow(Pz), by = BLOCK)) {
        e <- min(s + BLOCK - 1L, nrow(Pz))
        R <- tcrossprod(Pz[s:e, , drop = FALSE], Qz) / denom
        w <- which(abs(R) >= crit)
        if (length(w)) {
          rr <- ((w - 1L) %% nrow(R)) + 1L
          cc <- ((w - 1L) %/% nrow(R)) + 1L
          out[[length(out) + 1L]] <- data.table(
            palm = rownames(Pz)[s:e][rr], amf = rownames(Qz)[cc], r = R[w])
        }
        rm(R)
      }
      sig <- rbindlist(out)
      sig[, p := p_from_r(r, n)]
      sig[, padj := pmin(1, p * mtot / rank(p, ties.method = "max"))]
      sig <- sig[order(p, -abs(r))]
      fwrite(sig, file.path(OUT, sprintf("perpair_sig_%s_%s.tsv.gz", arm, unit)), sep = "\t")
      say("    top pairs:")
      print(head(sig[, .(palm, amf, r = round(r, 4), p = signif(p, 3), padj = signif(padj, 3))], 10))
    }

    summ[[length(summ) + 1L]] <- data.table(
      threshold = THRESH, arm = arm, unit = unit, n = n,
      palm_genes = nrow(Pz), amf_units = nrow(Qz), tests = mtot,
      bh_floor = ALPHA / mtot,
      crit_r = crit, n_sig = n_sig_est)

    rm(Qz); invisible(gc(FALSE))
  }
  rm(m, Pz); invisible(gc())
}

s <- rbindlist(summ)
fwrite(s, file.path(OUT, "perpair_summary.tsv"), sep = "\t")
say(""); print(s)
say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 43_pairs_across_groups.R
# (HPC: 200_nested_subset.R)
# ==============================================================================
# Follows the 306 pairs from 42 into each parent group: VST palm and CLR AMF
# values computed within the group, Pearson r per pair, median |r| per group.
# The pairs were selected in H. forsteriana, so any H. forsteriana vs
# H. belmoreana difference is partly expected from selection alone. The
# re-pairing null at the end of this step (1,000 sets of 306 pairs formed by
# randomly re-pairing the same 206 palm transcripts and 176 AMF accessions;
# selection_gap_null.tsv) is not reported in the paper; the tests reported
# are in 43b-43d. Writes subset_across_groups.tsv, read by 43b, 43c, 44, 47
# and the H3 analyses.

suppressMessages({
  library(data.table)
  library(matrixStats)
  library(DESeq2)
})

THRESH <- as.integer(Sys.getenv("THRESH", "25"))
PERPAIR <- Sys.getenv("PERPAIR", sprintf("199_perpair_t%02d", THRESH))
MATDIR  <- Sys.getenv("MATDIR",  sprintf("197_matrices_t%02d", THRESH))
INP     <- "172_inputs/inputs.rds"
PALM    <- "136_DE_canonical/dds_palm_LRT.rds"
ANN     <- "amf_acc_annotation.tsv"
OUT     <- "200_nested_subset"
dir.create(OUT, showWarnings = FALSE)

GROUPS <- c("for_vol", "for_cal", "bel_vol")
NPERM  <- 1000L
PSEUDO <- 0.5

say <- function(...) cat(sprintf(...), "\n", sep = "")

clr <- function(M, d = PSEUDO) { L <- log(M + d); sweep(L, 2, colMeans(L), "-") }

## ------------------------------------------------------------- the subset
f <- file.path(PERPAIR, sprintf("perpair_sig_soil_pooled_%s.tsv.gz", "amf_acc"))
if (!file.exists(f)) stop("no significant pairs file at ", f)
sub <- fread(f, colClasses = list(character = c("palm", "amf")))
say("Subset: %d pairs from soil pooled at >%d", nrow(sub), THRESH)
say("        %d palm genes, %d AMF accessions", uniqueN(sub$palm), uniqueN(sub$amf))

## ------------------------------------------------- matrices for each group
inp <- readRDS(INP)
amf <- inp$amf
ss  <- inp$sample_sets

dds <- readRDS(PALM)
palm_cnt <- counts(dds, normalized = FALSE)

palm_cd <- as.data.frame(colData(dds))

# correlations are computed on each group's own data, restricted to the subset
# features. No further filtering: the features were already selected as
# reliably detected, and re-filtering would drop pairs from the comparison.
grp_r <- list(); coverage <- list()

for (g in GROUPS) {
  s <- ss[[g]]; n <- length(s)

  d <- DESeqDataSetFromMatrix(palm_cnt[, s, drop = FALSE],
                              colData = palm_cd[s, , drop = FALSE], design = ~ 1)
  d <- estimateSizeFactors(d)
  P <- assay(varianceStabilizingTransformation(d, blind = TRUE))

  A <- amf[, s, drop = FALSE]
  Q <- clr(A)

  have_p <- sub$palm %in% rownames(P)
  have_a <- sub$amf  %in% rownames(Q)
  ok <- have_p & have_a

  r <- rep(NA_real_, nrow(sub))
  detected <- rep(NA_integer_, nrow(sub))
  for (i in which(ok)) {
    x <- P[sub$palm[i], ]; y <- Q[sub$amf[i], ]
    if (sd(x) > 0 && sd(y) > 0) r[i] <- cor(x, y)
    detected[i] <- sum(A[sub$amf[i], ] > 0)
  }

  grp_r[[g]] <- r
  coverage[[g]] <- data.table(
    group = g, n = n, pairs_computable = sum(!is.na(r)),
    amf_detected_all = sum(detected == n, na.rm = TRUE),
    median_abs_r = median(abs(r), na.rm = TRUE))
  say("  %-8s n=%d  %d of %d pairs computable, median |r| = %.3f",
      g, n, sum(!is.na(r)), nrow(sub), median(abs(r), na.rm = TRUE))
}

cov <- rbindlist(coverage)
fwrite(cov, file.path(OUT, "coverage.tsv"), sep = "\t")

res <- cbind(sub[, .(palm, amf, r_pooled = r, padj_pooled = padj)],
             as.data.table(grp_r))
setnames(res, GROUPS, paste0("r_", GROUPS))

ann <- fread(ANN, header = FALSE, colClasses = "character",
             select = c(1, 2, 5), col.names = c("amf", "genus", "protein"))
res <- merge(res, ann, by = "amf", all.x = TRUE)
setcolorder(res, c("palm", "amf", "genus", "protein"))
setorder(res, padj_pooled)
fwrite(res, file.path(OUT, "subset_across_groups.tsv"), sep = "\t")

## ------------------------------------------- how much is selection alone?
say("")
say("Median |r| by group:")
print(cov[, .(group, n, median_abs_r = round(median_abs_r, 3))])

set.seed(1L)
gap_obs <- median(abs(res$r_for_vol), na.rm = TRUE) - median(abs(res$r_bel_vol), na.rm = TRUE)

# matched random pairs: same palm genes and AMF accessions, paired at random
pool_p <- unique(res$palm); pool_a <- unique(res$amf)
gaps <- numeric(NPERM)
{
  s1 <- ss[["for_vol"]]; s2 <- ss[["bel_vol"]]
  d1 <- DESeqDataSetFromMatrix(palm_cnt[, s1, drop = FALSE],
                               colData = palm_cd[s1, , drop = FALSE], design = ~ 1)
  P1 <- assay(varianceStabilizingTransformation(estimateSizeFactors(d1), blind = TRUE))
  d2 <- DESeqDataSetFromMatrix(palm_cnt[, s2, drop = FALSE],
                               colData = palm_cd[s2, , drop = FALSE], design = ~ 1)
  P2 <- assay(varianceStabilizingTransformation(estimateSizeFactors(d2), blind = TRUE))
  Q1 <- clr(amf[, s1, drop = FALSE]); Q2 <- clr(amf[, s2, drop = FALSE])

  for (k in seq_len(NPERM)) {
    pp <- sample(pool_p, nrow(res), replace = TRUE)
    aa <- sample(pool_a, nrow(res), replace = TRUE)
    r1 <- vapply(seq_len(nrow(res)), function(i)
      suppressWarnings(cor(P1[pp[i], ], Q1[aa[i], ])), numeric(1))
    r2 <- vapply(seq_len(nrow(res)), function(i)
      suppressWarnings(cor(P2[pp[i], ], Q2[aa[i], ])), numeric(1))
    gaps[k] <- median(abs(r1), na.rm = TRUE) - median(abs(r2), na.rm = TRUE)
  }
}
say("")
say("forsteriana volcanic minus belmoreana volcanic, median |r|:")
say("  observed in the subset      : %+.4f", gap_obs)
say("  random matched pairs, median: %+.4f  (2.5-97.5%%: %+.4f to %+.4f)",
    median(gaps), quantile(gaps, 0.025), quantile(gaps, 0.975))
say("  p (observed exceeds random) : %.4f", (sum(gaps >= gap_obs) + 1) / (NPERM + 1))
fwrite(data.table(observed = gap_obs, null = gaps),
       file.path(OUT, "selection_gap_null.tsv"), sep = "\t")

## --------------------------------------------------------------- figures
if (capabilities("cairo")) {
  M <- as.matrix(res[, .(r_for_vol, r_for_cal, r_bel_vol)])
  rownames(M) <- paste(res$palm, res$amf, sep = " / ")
  M <- M[complete.cases(M), , drop = FALSE]
  ord <- hclust(dist(M))$order

  pdf(file.path(OUT, "subset_heatmap.pdf"), width = 6, height = 9)
  op <- par(mar = c(6, 1, 3, 4))
  pal <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(101)
  image(x = 1:3, y = 1:nrow(M), z = t(M[ord, ]), col = pal, zlim = c(-1, 1),
        axes = FALSE, xlab = "", ylab = "",
        main = sprintf("%d pairs from soil pooled (>%d)", nrow(M), THRESH))
  axis(1, at = 1:3, labels = c("for_vol", "for_cal", "bel_vol"), las = 2)
  mtext("correlation", side = 4, line = 2, cex = 0.8)
  par(op); dev.off()

  ## NMDS of samples on the subset AMF accessions
  s_all <- unlist(ss[GROUPS], use.names = FALSE)
  sub_a <- intersect(unique(res$amf), rownames(amf))
  X <- t(clr(amf[sub_a, s_all, drop = FALSE]))
  D <- dist(X)
  ok_nmds <- requireNamespace("vegan", quietly = TRUE)
  pts <- if (ok_nmds) vegan::metaMDS(D, k = 2, trace = 0)$points else cmdscale(D, k = 2)
  gcol <- setNames(seq_along(GROUPS), GROUPS)
  gof  <- rep(NA_character_, length(s_all))
  for (g in GROUPS) gof[s_all %in% ss[[g]]] <- g

  pdf(file.path(OUT, "subset_ordination.pdf"), width = 6, height = 6)
  plot(pts, col = gcol[gof], pch = 16, cex = 1.5,
       xlab = "axis 1", ylab = "axis 2",
       main = sprintf("%s on %d subset accessions",
                      if (ok_nmds) "NMDS" else "PCoA", length(sub_a)))
  legend("topright", legend = GROUPS, col = gcol, pch = 16, bty = "n")
  dev.off()
  fwrite(data.table(sample = s_all, group = gof, axis1 = pts[, 1], axis2 = pts[, 2]),
         file.path(OUT, "ordination_coords.tsv"), sep = "\t")
  say(""); say("Wrote heatmap and ordination")
}

## --------------------------------------------------------------- taxonomy
tx <- res[, .(pairs = .N, accessions = uniqueN(amf),
              med_for_vol = median(abs(r_for_vol), na.rm = TRUE),
              med_for_cal = median(abs(r_for_cal), na.rm = TRUE),
              med_bel_vol = median(abs(r_bel_vol), na.rm = TRUE)),
          by = genus][order(-accessions)]
fwrite(tx, file.path(OUT, "genus_across_groups.tsv"), sep = "\t")
say(""); say("Genus makeup and median |r| per group:")
print(tx)

say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 43b_coexpression_count_test.R
# (HPC: 364_roger_published_rule.R)
# ==============================================================================
# Are 306 pairs more than expected by chance? The selection in 42 is repeated
# on the 13 H. forsteriana libraries after randomly re-pairing the AMF
# libraries with the palm libraries, 1,000 times (same matrices, same
# z-scores, same BH rule, applied through a histogram of |r| with 200,000
# bins). The observed selection is run through the same code first and
# returns the same 306 pairs. P = (k + 1)/(N + 1), k = permutations with at
# least as many significant pairs as observed. Result: 945 of 1,000
# permutations returned no significant pair, the maximum was six, P = 0.001.
# Each permuted set is also followed into H. belmoreana (VST and CLR within
# that group, as in 43); those comparisons are written out but not reported.

suppressMessages({
  library(data.table)
  library(matrixStats)
  library(DESeq2)
})

OUT <- "364_roger_published_rule"; dir.create(OUT, showWarnings = FALSE)
NPERM <- as.integer(Sys.getenv("NPERM", "1000"))
ALPHA <- 0.05
NBIN  <- 200000L

say <- function(...) cat(sprintf(...), "\n", sep = "")
clr <- function(M, d = 0.5) { L <- log(M + d); sweep(L, 2, colMeans(L), "-") }

inp <- readRDS("172_inputs/inputs.rds")
amf <- inp$amf; ss <- inp$sample_sets
dds <- readRDS("136_DE_canonical/dds_palm_LRT.rds")
palm_cnt <- counts(dds, normalized = FALSE)
palm_cd  <- as.data.frame(colData(dds))
res <- fread("200_nested_subset/subset_across_groups.tsv",
             colClasses = list(character = c("palm", "amf")))

set.seed(1L)

zrows <- function(M) {
  mu <- rowMeans(M); sd <- rowSds(M); sd[sd == 0] <- NA_real_
  (M - mu) / sd
}
p_from_r <- function(r, n) {
  r <- pmin(pmax(r, -0.9999999), 0.9999999)
  2 * pt(abs(r * sqrt((n - 2) / (1 - r^2))), df = n - 2, lower.tail = FALSE)
}

m <- readRDS("197_matrices_t25/matrices_soil_pooled.rds")
n <- length(m$samples); denom <- n - 1
Pz <- zrows(m$palm);    Pz <- Pz[!is.na(Pz[, 1]), , drop = FALSE]
Qz <- zrows(m$amf_acc); Qz <- Qz[!is.na(Qz[, 1]), , drop = FALSE]
mtot <- as.numeric(nrow(Pz)) * nrow(Qz)
say(""); say("selection matrices: %d palm x %d AMF = %s tests | n = %d",
             nrow(Pz), nrow(Qz), format(mtot, big.mark = ","), n)

edges <- (seq_len(NBIN) - 1L) / NBIN
pe    <- p_from_r(edges, n)

## the rule of 42: histogram of |r|, lowest edge with p(edge) <= count * alpha / m
select_pairs <- function(Q) {
  R <- tcrossprod(Pz, Q) / denom
  a <- abs(R); a[!is.finite(a)] <- NA_real_
  idx <- as.integer(pmin(floor(a * NBIN) + 1L, NBIN))
  h <- tabulate(idx[!is.na(idx)], nbins = NBIN)
  rm(idx)
  cum <- rev(cumsum(rev(h)))
  ok  <- which(pe <= cum * ALPHA / mtot)
  if (!length(ok)) return(list(crit = Inf, pairs = NULL))
  crit <- edges[min(ok)]
  w <- which(a >= crit)
  list(crit = crit,
       pairs = data.table(palm = rownames(Pz)[((w - 1L) %% nrow(R)) + 1L],
                          amf  = rownames(Q)[((w - 1L) %/% nrow(R)) + 1L],
                          r    = R[w]))
}

## H. belmoreana values, built as in 43
s_bv <- ss[["bel_vol"]]
d2 <- DESeqDataSetFromMatrix(palm_cnt[, s_bv, drop = FALSE],
                             colData = palm_cd[s_bv, , drop = FALSE], design = ~ 1)
P_bv <- assay(varianceStabilizingTransformation(estimateSizeFactors(d2), blind = TRUE))
Q_bv <- clr(amf[, s_bv, drop = FALSE])

med_bv <- function(pairs) {
  r <- vapply(seq_len(nrow(pairs)), function(i) {
    p <- pairs$palm[i]; a <- pairs$amf[i]
    if (!(p %in% rownames(P_bv)) || !(a %in% rownames(Q_bv))) return(NA_real_)
    x <- P_bv[p, ]; y <- Q_bv[a, ]
    if (sd(x) == 0 || sd(y) == 0) return(NA_real_)
    suppressWarnings(cor(x, y))
  }, numeric(1))
  median(abs(r), na.rm = TRUE)
}

## ---- observed, through the same code path ---------------------------------
obs <- select_pairs(Qz)
n_obs <- nrow(obs$pairs)
same <- nrow(merge(obs$pairs[, .(palm = as.character(palm), amf)],
                   res[, .(palm = as.character(palm), amf)], by = c("palm", "amf")))
say(""); say("OBSERVED: %d significant pairs, critical |r| = %.6f  [published: 306]",
             n_obs, obs$crit)
say("  of these, %d are among the published 306", same)
obs_hf <- median(abs(obs$pairs$r)); obs_bv <- med_bv(obs$pairs)
say("  median |r|: selection %.3f | H. belmoreana %.3f | gap %+.3f",
    obs_hf, obs_bv, obs_hf - obs_bv)

## ---- permutations ----------------------------------------------------------
perm <- rbindlist(lapply(seq_len(NPERM), function(k) {
  Qp <- Qz[, sample(ncol(Qz)), drop = FALSE]
  s <- select_pairs(Qp)
  if (is.null(s$pairs) || !nrow(s$pairs))
    return(data.table(perm = k, n_sig = 0L, crit = NA_real_,
                      med_sel = NA_real_, med_bv = NA_real_))
  data.table(perm = k, n_sig = nrow(s$pairs), crit = s$crit,
             med_sel = median(abs(s$pairs$r)), med_bv = med_bv(s$pairs))
}))
perm[, gap := med_sel - med_bv]
ok <- perm[n_sig > 0]

say(""); say("=== %d permutations ===", NPERM)
say("  permutations with no significant pair : %d of %d",
    sum(perm$n_sig == 0), NPERM)
say("  significant pairs per permutation     : median %.0f | 95th %.0f | max %.0f",
    median(perm$n_sig), quantile(perm$n_sig, .95), max(perm$n_sig))
say("  p (observed count exceeds permuted)   : %.4f",
    (sum(perm$n_sig >= n_obs) + 1) / (NPERM + 1))
if (nrow(ok)) {
  say("  permutations with a set to follow     : %d", nrow(ok))
  say("  their median |r| in H. belmoreana     : %.3f (range %.3f to %.3f)",
      median(ok$med_bv, na.rm = TRUE), min(ok$med_bv, na.rm = TRUE),
      max(ok$med_bv, na.rm = TRUE))
  say("  their gap                             : %+.3f", median(ok$gap, na.rm = TRUE))
  say("  p (observed gap exceeds permuted)     : %.4f",
      (sum(ok$gap >= (obs_hf - obs_bv), na.rm = TRUE) + 1) / (nrow(ok) + 1))
  say("  p (observed Hb median below permuted) : %.4f",
      (sum(ok$med_bv <= obs_bv, na.rm = TRUE) + 1) / (nrow(ok) + 1))
}
fwrite(perm, file.path(OUT, "permutation_results.tsv"), sep = "\t")
fwrite(obs$pairs, file.path(OUT, "observed_pairs.tsv"), sep = "\t")
say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 43c_coexpression_block_in_hb.R
# (HPC: 367_roger_block_in_hb.R)
# ==============================================================================
# Are the same transcripts and accessions also co-expressed in H. belmoreana?
# Observed: mean |r| in the six H. belmoreana volcanic libraries over all
# 206 x 176 = 36,256 pairs between the 206 palm transcripts and 176 AMF
# accessions of the 306 pairs. Expected: 1,000 random sets of 206 palm
# transcripts and 176 AMF accessions drawn from those tested in
# H. forsteriana (the selection matrices of 42), mean |r| over each full block
# in H. belmoreana. One-tailed, P = (k + 1)/(N + 1). Result: observed 0.411;
# random sets mean 0.399 (2.5th-97.5th percentile 0.387-0.412); 28 of 1,000
# at or above the observed value, P = 0.029. The mean of each random set is
# written to random_sets.tsv.

suppressMessages({
  library(data.table)
  library(matrixStats)
  library(DESeq2)
})

OUT <- "367_roger_block_in_hb"; dir.create(OUT, showWarnings = FALSE)
NSET <- 1000L

say <- function(...) cat(sprintf(...), "\n", sep = "")
clr <- function(M, d = 0.5) { L <- log(M + d); sweep(L, 2, colMeans(L), "-") }

inp <- readRDS("172_inputs/inputs.rds")
amf <- inp$amf; ss <- inp$sample_sets
dds <- readRDS("136_DE_canonical/dds_palm_LRT.rds")
palm_cnt <- counts(dds, normalized = FALSE)
palm_cd  <- as.data.frame(colData(dds))
res <- fread("200_nested_subset/subset_across_groups.tsv",
             colClasses = list(character = c("palm", "amf")))

set.seed(1L)

m <- readRDS("197_matrices_t25/matrices_soil_pooled.rds")
varying <- function(M) { s <- rowSds(M); rownames(M)[!is.na(s) & s > 0] }
pool_p <- varying(m$palm); pool_a <- varying(m$amf_acc)
nP <- length(pool_p); nA <- length(pool_a)
say(""); say("pool: %d palm x %d AMF", nP, nA)

s_bv <- ss[["bel_vol"]]
d2 <- DESeqDataSetFromMatrix(palm_cnt[, s_bv, drop = FALSE],
                             colData = palm_cd[s_bv, , drop = FALSE], design = ~ 1)
P_bv <- assay(varianceStabilizingTransformation(estimateSizeFactors(d2), blind = TRUE))
Q_bv <- clr(amf[, s_bv, drop = FALSE])
zfull <- function(M, ids) {
  Z <- matrix(NA_real_, length(ids), ncol(M), dimnames = list(ids, colnames(M)))
  ok <- ids %in% rownames(M)
  X <- as.matrix(M[ids[ok], , drop = FALSE])
  mu <- rowMeans(X); sd <- rowSds(X); sd[sd == 0] <- NA_real_
  Z[ok, ] <- (X - mu) / sd
  Z
}
A <- abs(tcrossprod(zfull(P_bv, pool_p), zfull(Q_bv, pool_a)) / (length(s_bv) - 1))
say("H. belmoreana libraries: %d", length(s_bv))
say("all pairs in the pool, H. belmoreana: mean |r| %.4f", mean(A, na.rm = TRUE))

## ---- observed: the 206 x 176 block ------------------------------------------
up <- unique(as.character(res$palm)); ua <- unique(as.character(res$amf))
ip <- match(up, pool_p); ja <- match(ua, pool_a)
say(""); say("OBSERVED: %d palm genes x %d AM accessions = %s pairs",
             length(up), length(ua), format(length(up) * length(ua), big.mark = ","))
say("  found in the pool: %d palm, %d AM", sum(!is.na(ip)), sum(!is.na(ja)))
blk <- A[ip, ja]
o_mean <- mean(blk, na.rm = TRUE)
say("  pairs with a value in H. belmoreana: %s", format(sum(!is.na(blk)), big.mark = ","))
say("  mean |r| in H. belmoreana: %.4f", o_mean)

## ---- expected: 1,000 random sets of 206 palm genes and 176 AM accessions ----
null <- vapply(seq_len(NSET), function(k)
  mean(A[sample.int(nP, length(up)), sample.int(nA, length(ua))], na.rm = TRUE),
  numeric(1))

say(""); say("=== %d random sets of %d palm genes and %d AM accessions ===",
             NSET, length(up), length(ua))
say("  random sets, mean |r| in H. belmoreana: mean %.4f | median %.4f",
    mean(null), median(null))
say("  random sets, range: 2.5th %.4f | 95th %.4f | 97.5th %.4f | min %.4f | max %.4f",
    quantile(null, .025), quantile(null, .95), quantile(null, .975),
    min(null), max(null))
say("  observed mean |r|: %.4f", o_mean)
say("  random sets >= observed: %d of %d", sum(null >= o_mean), NSET)
say("  P (observed greater than expected by chance) = %.4f",
    (sum(null >= o_mean) + 1) / (NSET + 1))

fwrite(data.table(set = seq_len(NSET), mean_abs_r_bel_vol = null),
       file.path(OUT, "random_sets.tsv"), sep = "\t")
say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 43d_coexpression_distributions.R
# (HPC: 363_distributions_exact.R)
# ==============================================================================
# Correlations calculated in H. forsteriana and in H. belmoreana on volcanic
# soil (six libraries each) for every pair between the species-DE palm
# transcripts and the AMF accessions with more than 25 reads in every library
# of both species, the same features in both. The two distributions of |r|
# are compared by their quantiles and a Kolmogorov-Smirnov test. Result:
# median |r| 0.391 and 0.377, 95th percentiles 0.850 and 0.834,
# D = 0.019 (significant only because of the very large number of pairs).
# Writes quantiles.tsv, tail_fractions.tsv and distributions.pdf (cumulative
# curves and the upper tail).

suppressMessages({
  library(data.table)
  library(matrixStats)
  library(DESeq2)
})

OUT <- "363_distributions_exact"; dir.create(OUT, showWarnings = FALSE)

say <- function(...) cat(sprintf(...), "\n", sep = "")
clr <- function(M, d = 0.5) { L <- log(M + d); sweep(L, 2, colMeans(L), "-") }

inp <- readRDS("172_inputs/inputs.rds")
amf <- inp$amf; ss <- inp$sample_sets
dds <- readRDS("136_DE_canonical/dds_palm_LRT.rds")
palm_cnt <- counts(dds, normalized = FALSE)
palm_cd  <- as.data.frame(colData(dds))

s_fv <- ss[["for_vol"]]; s_bv <- ss[["bel_vol"]]
say(""); say("H. forsteriana volcanic: %d libraries | H. belmoreana volcanic: %d",
             length(s_fv), length(s_bv))

## one feature set, applied identically to both species
palm_de <- inp$palm_de
vary <- function(s) { m <- palm_cnt[palm_de, s, drop = FALSE]
                      palm_de[rowMaxs(m) > rowMins(m)] }
amf_ok <- function(s) { A <- amf[, s, drop = FALSE]
                        rownames(A)[rowMins(A) > 25 & rowMaxs(A) > rowMins(A)] }
palm_keep <- intersect(vary(s_fv), vary(s_bv))
amf_keep  <- intersect(amf_ok(s_fv), amf_ok(s_bv))

vst_of <- function(s) {
  d <- DESeqDataSetFromMatrix(palm_cnt[, s, drop = FALSE],
                              colData = palm_cd[s, , drop = FALSE], design = ~ 1)
  assay(varianceStabilizingTransformation(estimateSizeFactors(d), blind = TRUE))
}
zrow <- function(M) { Z <- t(scale(t(M))); Z[!is.na(Z[, 1]), , drop = FALSE] }

all_r <- function(s) {
  P <- vst_of(s); Q <- clr(amf[, s, drop = FALSE])
  pk <- intersect(palm_keep, rownames(P)); ak <- intersect(amf_keep, rownames(Q))
  as.numeric(tcrossprod(zrow(P[pk, , drop = FALSE]),
                        zrow(Q[ak, , drop = FALSE])) / (length(s) - 1))
}
r_fv <- all_r(s_fv); r_bv <- all_r(s_bv)
say("pairs compared: %s in each species",
    format(length(r_fv), big.mark = ","))

qs <- c(.5, .75, .9, .95, .99, .999, .9999, 1)
say(""); say("=== distribution of |r| ===")
say("  quantile   H. forsteriana   H. belmoreana")
for (i in seq_along(qs))
  say("  %-8s   %14.4f   %13.4f", sprintf("%.4g", qs[i]),
      quantile(abs(r_fv), qs[i]), quantile(abs(r_bv), qs[i]))
say("")
say("  mean |r|   %14.4f   %13.4f", mean(abs(r_fv)), mean(abs(r_bv)))
say("  median |r| %14.4f   %13.4f", median(abs(r_fv)), median(abs(r_bv)))
say("")
TH <- c(0.8, 0.9, 0.95, 0.99, 0.999)
for (t in TH)
  say("  fraction |r| >= %-5.3f  %12.3e   %12.3e", t,
      mean(abs(r_fv) >= t), mean(abs(r_bv) >= t))

say(""); say("=== Kolmogorov-Smirnov test on the two distributions ===")
kt <- suppressWarnings(ks.test(abs(r_fv), abs(r_bv)))
say("  D = %.4f, p = %.3g", kt$statistic, kt$p.value)

fwrite(data.table(quantile = qs,
                  H_forsteriana = quantile(abs(r_fv), qs),
                  H_belmoreana  = quantile(abs(r_bv), qs)),
       file.path(OUT, "quantiles.tsv"), sep = "\t")
fwrite(data.table(threshold = TH,
                  frac_H_forsteriana = vapply(TH, function(t) mean(abs(r_fv) >= t), 0),
                  frac_H_belmoreana  = vapply(TH, function(t) mean(abs(r_bv) >= t), 0)),
       file.path(OUT, "tail_fractions.tsv"), sep = "\t")

## ---- figure: cumulative curves, and the upper tail enlarged ----------------
br  <- seq(0, 1, length.out = 1001)
cdf <- function(r) cumsum(hist(pmin(abs(r), 1), breaks = br,
                               plot = FALSE)$counts) / length(r)
c_fv <- cdf(r_fv); c_bv <- cdf(r_bv)
xu <- br[-1]; xl <- br[-length(br)]
sv_fv <- 1 - c(0, c_fv[-length(c_fv)])
sv_bv <- 1 - c(0, c_bv[-length(c_bv)])
q95 <- c(quantile(abs(r_fv), .95), quantile(abs(r_bv), .95))
col_f <- "#82a877"; col_b <- "#2f6fb3"      # H. forsteriana green, H. belmoreana blue

LWD <- 2.4
leg <- as.expression(c(
  bquote(italic("H. forsteriana") ~ "(median" ~ .(sprintf("%.2f", median(abs(r_fv)))) * ", 95th" ~ .(sprintf("%.2f", q95[1])) * ")"),
  bquote(italic("H. belmoreana")  ~ "(median" ~ .(sprintf("%.2f", median(abs(r_bv)))) * ", 95th" ~ .(sprintf("%.2f", q95[2])) * ")")))
draw <- function() {
  par(mfrow = c(1, 2), mar = c(5, 5.8, 2.6, 1), las = 1)
  plot(xu, c_fv, type = "l", lwd = LWD, col = col_f, xlim = c(0, 1), ylim = c(0, 1),
       xlab = "Absolute correlation |r|", ylab = "Cumulative proportion of pairs")
  title("a", adj = 0)
  lines(xu, c_bv, lwd = LWD, col = col_b)
  abline(h = 0.95, lty = 3, col = "grey50")
  segments(q95, 0, q95, 0.95, lty = 3, col = "grey50")
  text(0.02, 0.97, "95th percentile", adj = 0, cex = 0.8, col = "grey30")
  legend("bottomright", bty = "n", lwd = LWD, col = c(col_f, col_b), cex = 0.85, seg.len = 3,
         legend = leg)
  ok <- xl >= 0.8 & sv_fv > 0 & sv_bv > 0
  plot(xl[ok], sv_fv[ok], type = "l", lwd = LWD, col = col_f, log = "y",
       ylim = range(c(sv_fv[ok], sv_bv[ok])), yaxt = "n",
       xlab = "Absolute correlation |r|", ylab = "")
  at <- 10^(-1:-6); at <- at[at >= min(c(sv_fv[ok], sv_bv[ok]))]
  axis(2, at = at, labels = parse(text = sprintf("10^%d", round(log10(at)))))
  title("b", adj = 0)
  title(ylab = "Proportion of pairs at or above |r|", line = 4.2)
  lines(xl[ok], sv_bv[ok], lwd = LWD, col = col_b)
  legend("bottomleft", bty = "n", cex = 0.85,
         legend = sprintf("Kolmogorov-Smirnov D = %.3f", kt$statistic))
}
pdf(file.path(OUT, "distributions.pdf"), width = 10, height = 4.8); draw(); dev.off()

say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 44_pair_correlations.R
# (HPC: 256_pair_figures.R)
# ==============================================================================
# Pearson r of each of the 306 pairs within each parent group (median |r|:
# for_vol 0.949, for_cal 0.960, bel_vol 0.398), written to
# pair_correlations.tsv (read by 46), with summary figures.

suppressMessages({
  library(data.table)
  library(matrixStats)
  library(DESeq2)
  library(ggplot2)
})

NESTED <- "200_nested_subset"
OUT    <- "256_pair_figures"
dir.create(OUT, showWarnings = FALSE)

GRP <- data.table(
  group  = c("for_vol", "for_cal", "bel_vol"),
  short  = c("H. forsteriana\nvolcanic", "H. forsteriana\ncalcarenite",
             "H. belmoreana\nvolcanic"),
  colour = c("#0F7BA2", "#E8A33D", "#8C2155"))
cols <- setNames(GRP$colour, GRP$short)

say <- function(...) cat(sprintf(...), "\n", sep = "")

sub <- fread(file.path(NESTED, "subset_across_groups.tsv"),
             colClasses = list(character = c("palm", "amf")))
say("%d pairs, %d palm genes, %d AMF accessions",
    nrow(sub), uniqueN(sub$palm), uniqueN(sub$amf))

meta <- fread("sample_metadata.tsv")[flag == "ok" & group %in% GRP$group]
inp  <- readRDS("172_inputs/inputs.rds")
dds  <- readRDS("136_DE_canonical/dds_palm_LRT.rds")
cnt  <- counts(dds, normalized = FALSE); cd <- as.data.frame(colData(dds))

mats <- lapply(GRP$group, function(g) {
  s <- meta[group == g, sample]
  d <- DESeqDataSetFromMatrix(cnt[, s, drop = FALSE],
                              colData = cd[s, , drop = FALSE], design = ~ 1)
  P <- assay(varianceStabilizingTransformation(estimateSizeFactors(d), blind = TRUE))
  A <- inp$amf[, s, drop = FALSE]
  L <- log(A + 0.5); Q <- sweep(L, 2, colMeans(L), "-")
  list(P = P, Q = Q, samples = s)
})
names(mats) <- GRP$group

## ------------------------------------------------- r for every pair, per group
rr <- rbindlist(lapply(GRP$group, function(g) {
  m <- mats[[g]]
  v <- vapply(seq_len(nrow(sub)), function(i) {
    p <- sub$palm[i]; a <- sub$amf[i]
    if (!(p %in% rownames(m$P)) || !(a %in% rownames(m$Q))) return(NA_real_)
    x <- m$P[p, ]; y <- m$Q[a, ]
    if (sd(x) == 0 || sd(y) == 0) return(NA_real_)
    cor(x, y)
  }, numeric(1))
  data.table(group = g, pair = seq_len(nrow(sub)),
             palm = sub$palm, amf = sub$amf, r = v)
}))
rr <- merge(rr, GRP[, .(group, short)], by = "group")
rr[, short := factor(short, levels = GRP$short)]
fwrite(rr, file.path(OUT, "pair_correlations.tsv"), sep = "\t")

say("")
print(rr[, .(pairs = sum(!is.na(r)), median_abs_r = round(median(abs(r), na.rm = TRUE), 3),
             pct_above_0.8 = round(100 * mean(abs(r) > 0.8, na.rm = TRUE), 1)),
         by = short])

## ------------------------------------------------------------------ A: heatmap
w <- dcast(rr, pair ~ group, value.var = "r")
w[, gap := (abs(for_vol) + abs(for_cal)) / 2 - abs(bel_vol)]
setorder(w, -gap)
w[, ord := .I]
hm <- melt(w[, .(ord, for_vol, for_cal, bel_vol)], id.vars = "ord",
           variable.name = "group", value.name = "r")
hm <- merge(hm, GRP[, .(group, short)], by = "group")
hm[, short := factor(short, levels = GRP$short)]
hm[, abs_r := abs(r)]
fwrite(w, file.path(OUT, "pair_gap.tsv"), sep = "\t")

pA <- ggplot(hm, aes(short, ord, fill = abs_r)) +
  geom_raster() +
  scale_fill_gradientn(colours = c("#F7F7F7", "#D1E5F0", "#4393C3", "#2166AC",
                                   "#08306B"),
                       limits = c(0, 1), name = "|r|",
                       na.value = "grey92") +
  scale_y_reverse(expand = c(0, 0)) +
  scale_x_discrete(expand = c(0, 0), position = "top") +
  labs(x = NULL, y = sprintf("the %d pairs, ordered by the species difference", nrow(sub)),
       title = "The same pairs, measured in each group",
       subtitle = paste("Pairs were identified in H. forsteriana pooled across soils,",
                        "so they are expected to be stronger\nthere. Correcting for that,",
                        "the observed gap of 0.553 exceeds the 0.311 expected from\nselection",
                        "alone (p = 0.001).")) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(size = 8.5, lineheight = 0.95),
        axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        legend.position = "right", legend.key.height = unit(1.1, "cm"),
        plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8, colour = "grey30", lineheight = 1.15))
ggsave(file.path(OUT, "A_heatmap.pdf"), pA, width = 5.6, height = 6.4, device = pdf)

## ------------------------------------------------------------- B: distributions
pB <- ggplot(rr[!is.na(r)], aes(short, abs(r), fill = short)) +
  geom_violin(colour = NA, alpha = 0.35, scale = "width", width = 0.85) +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", linewidth = 0.35) +
  scale_fill_manual(values = cols, guide = "none") +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = NULL, y = "|r| for the same palm-AMF pair",
       title = sprintf("The %d pairs, measured in each group", nrow(sub)),
       subtitle = "Medians 0.95, 0.96 and 0.40. Pairs were selected in H. forsteriana; the gap exceeds\nwhat selection alone produces (p = 0.001).") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(size = 8.5, lineheight = 0.95),
        plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8, colour = "grey30", lineheight = 1.15))
ggsave(file.path(OUT, "B_distributions.pdf"), pB, width = 5.4, height = 4.8, device = pdf)

## ---------------------------------------------------------- C: example pairs
pick <- w[!is.na(gap)][order(-gap)][1:6]
pick <- merge(pick[, .(pair, gap)], unique(rr[, .(pair, palm, amf)]), by = "pair")
say(""); say("the six pairs with the largest species difference:")
print(merge(pick, dcast(rr[pair %in% pick$pair], pair ~ group, value.var = "r"),
            by = "pair")[, .(palm, amf, for_vol = round(for_vol, 2),
                             for_cal = round(for_cal, 2), bel_vol = round(bel_vol, 2))])

pts <- rbindlist(lapply(seq_len(nrow(pick)), function(k) {
  rbindlist(lapply(GRP$group, function(g) {
    m <- mats[[g]]; p <- pick$palm[k]; a <- pick$amf[k]
    if (!(p %in% rownames(m$P)) || !(a %in% rownames(m$Q))) return(NULL)
    data.table(pair = sprintf("palm %s / %s", p, a), group = g,
               palm_expr = m$P[p, ], amf_expr = m$Q[a, ])
  }))
}))
pts <- merge(pts, GRP[, .(group, short)], by = "group")
pts[, short := factor(short, levels = GRP$short)]
fwrite(pts, file.path(OUT, "C_example_points.tsv"), sep = "\t")

pC <- ggplot(pts, aes(amf_expr, palm_expr, fill = short)) +
  geom_smooth(aes(colour = short), method = "lm", formula = y ~ x, se = FALSE,
              linewidth = 0.45) +
  geom_point(shape = 21, size = 2.2, colour = "grey20", stroke = 0.3) +
  facet_wrap(~ pair, scales = "free", ncol = 3) +
  scale_fill_manual(values = cols, name = NULL) +
  scale_colour_manual(values = cols, guide = "none") +
  labs(x = "AMF expression (CLR)", y = "palm expression (VST)",
       title = "The six pairs with the largest difference between the species",
       subtitle = "Each point is one root sample. Chosen as the six of 306 where H. forsteriana and H. belmoreana differ most.") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "grey95", colour = NA),
        strip.text = element_text(size = 7.5),
        plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 8, colour = "grey30"))
ggsave(file.path(OUT, "C_example_pairs.pdf"), pC, width = 9, height = 6, device = pdf)

say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 45_correlogram.R
# (HPC: 282_correlogram_three.R)
# ==============================================================================
# Not in the paper. Correlograms of the 176 AMF accessions against the 206 palm
# transcripts of the 306 pairs, one panel per parent group (Pearson r; VST palm,
# CLR AMF, within the group). Rows and columns are clustered once, on
# H. forsteriana volcanic (average linkage on 1 - r), and that order is held in
# every panel so a gene sits in the same place throughout. Requires reshape2.

suppressMessages({
  library(data.table)
  library(matrixStats)
  library(DESeq2)
  library(ggplot2)
})

# the whole matrix is drawn; nothing is sampled and nothing is aggregated
CELL_IN <- 0.044          # inches per cell
OUT     <- "282_correlogram_three"
dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

GRP <- data.table(
  group = c("for_vol", "for_cal", "bel_vol"),
  label = c("italic('H. forsteriana')~'(volcanic)'",
            "italic('H. forsteriana')~'(calcarenite)'",
            "italic('H. belmoreana')~'(volcanic)'"))

per  <- fread("199_perpair_t25/perpair_sig_soil_pooled_amf_acc.tsv.gz",
              colClasses = list(character = c("palm", "amf")))
amfs <- sort(unique(per$amf)); palms <- sort(unique(per$palm))
say("drawing all %d AMF accessions against all %d palm transcripts", length(amfs), length(palms))

meta <- fread("sample_metadata.tsv")[flag == "ok" & group %in% GRP$group]
inp  <- readRDS("172_inputs/inputs.rds")
dds  <- readRDS("136_DE_canonical/dds_palm_LRT.rds")
cnt  <- counts(dds, normalized = FALSE); cd <- as.data.frame(colData(dds))

cormat <- function(s) {
  d <- DESeqDataSetFromMatrix(cnt[, s, drop = FALSE],
                              colData = cd[s, , drop = FALSE], design = ~ 1)
  P <- assay(varianceStabilizingTransformation(estimateSizeFactors(d), blind = TRUE))
  A <- inp$amf[, s, drop = FALSE]
  L <- log(A + 0.5); Q <- sweep(L, 2, colMeans(L), "-")
  P <- P[intersect(palms, rownames(P)), , drop = FALSE]; P <- P[rowSds(P) > 0, ]
  Q <- Q[intersect(amfs,  rownames(Q)), , drop = FALSE]; Q <- Q[rowSds(Q) > 0, ]
  cor(t(Q), t(P))
}
# one matrix per group, then one ordering applied to all three, so a gene sits in
# the same place in every panel. Without that the panels cannot be compared at
# all - two figures clustered separately will look unrelated even when the
# underlying correlations are identical.
M <- lapply(GRP$group, function(g) cormat(meta[group == g, sample]))
names(M) <- GRP$group
cr <- Reduce(intersect, lapply(M, rownames))
cc <- Reduce(intersect, lapply(M, colnames))
M  <- lapply(M, function(x) x[cr, cc, drop = FALSE])
say("in all three: %d AMF, %d palm", length(cr), length(cc))

ref <- M[["for_vol"]]
o_r <- rownames(ref)[hclust(as.dist(1 - cor(t(ref))), method = "average")$order]
o_c <- colnames(ref)[hclust(as.dist(1 - cor(ref)),    method = "average")$order]

d <- rbindlist(lapply(GRP$group, function(g) {
  m <- as.data.table(reshape2::melt(M[[g]][o_r, o_c]))
  setnames(m, c("amf", "palm", "r")); m[, group := g][]
}))
d[, amf := as.character(amf)]; d[, palm := as.character(palm)]
d <- merge(d, GRP, by = "group")
d[, label := factor(label, levels = GRP$label)]
d[, amf  := factor(amf,  levels = rev(o_r))]
d[, palm := factor(palm, levels = o_c)]
fwrite(d, file.path(OUT, "source.tsv.gz"), sep = "\t")

say("")
say("agreement between panels, over all %s cells:", format(length(cr)*length(cc), big.mark=","))
for (a in seq_along(GRP$group)) for (b in seq_along(GRP$group)) if (a < b)
  say("  %-11s vs %-11s r = %+.3f", GRP$group[a], GRP$group[b],
      cor(as.vector(M[[a]]), as.vector(M[[b]])))
ra <- cr; ca <- cc


# the figure: all three groups from the one ordering
FIGS <- list(
  all_three = list(
    groups = c("for_vol", "for_cal", "bel_vol"),
    title  = "All three groups",
    sub    = "Clustered on H. forsteriana volcanic and held across every panel.")
)

for (k in names(FIGS)) {
  f  <- FIGS[[k]]
  dd <- d[group %in% f$groups]
  dd[, label := factor(as.character(label),
                       levels = GRP[group %in% f$groups, label])]
  g <- ggplot(dd, aes(palm, amf, fill = r)) +
    geom_tile(colour = "white", linewidth = 0.06) +
    facet_wrap(~ label, nrow = 1, labeller = label_parsed) +
    scale_fill_gradientn(colours = c("#2166AC", "#92C5DE", "#F7F7F7",
                                     "#F4A582", "#B2182B"),
                         limits = c(-1, 1), name = "Pearson r") +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    coord_equal() +
    labs(x = sprintf("%d palm transcripts", length(ca)),
         y = sprintf("%d AMF accessions", length(ra)),
         title = NULL, subtitle = NULL) +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank(), panel.spacing = unit(0.8, "lines"),
          axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_text(size = 13),
          strip.background = element_blank(),
          strip.text = element_text(size = 14, margin = margin(t = 2, b = 8)),
          legend.position = "right",
          legend.key.height = unit(3, "cm"), legend.key.width = unit(0.7, "cm"),
          legend.title = element_text(size = 13),
          legend.text  = element_text(size = 11),
          plot.margin = margin(6, 6, 6, 6))
  w <- length(f$groups) * length(ca) * CELL_IN + 3.2
  h <- length(ra) * CELL_IN + 1.4
  say("  %-10s %d panels, %.1f x %.1f in", k, length(f$groups), w, h)
  ggsave(file.path(OUT, sprintf("%s.pdf", k)), g, width = w, height = h,
         limitsize = FALSE, device = pdf)
}

say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 46_supp_table_pairs.R
# (HPC: 346_supp_table_pairs.R)
# ==============================================================================
# Supplementary table of the 306 coupled pairs: both partners identified, the
# AMF accession's genus, species, protein and locus, the annotation of its
# orthologous group, and the correlation in each parent group. Also prints the numbers quoted in the text: pairs
# negatively correlated in H. forsteriana (155), and the correlated AMF
# accessions annotated through their orthologous group (114, from 12 genera,
# 91 distinct annotations).

suppressPackageStartupMessages({ library(data.table) })

PAIRS <- "256_pair_figures/pair_correlations.tsv"
ANN   <- "amf_acc_annotation.tsv"     # accession, genus, (description?)
OUT   <- "346_supp_table"; dir.create(OUT, showWarnings = FALSE)

long <- fread(PAIRS)
long[, palm := as.character(palm)]; long[, amf := as.character(amf)]

wide <- dcast(long, palm + amf ~ group, value.var = "r")
setnames(wide, c("for_vol","for_cal","bel_vol"),
         c("r_Hf_volcanic","r_Hf_calcarenite","r_Hb_volcanic"),
         skip_absent = TRUE)

ann <- fread(ANN, header = FALSE, colClasses = "character")
setnames(ann, 1:6, c("amf","genus","amf_species","dup_species",
                     "amf_protein","amf_locus"))
ann[, dup_species := NULL]
ann[amf_protein == "" | is.na(amf_protein), amf_protein := NA_character_]

wide <- merge(wide, ann, by = "amf", all.x = TRUE)
wide[, n_palm_partners := .N, by = amf]
wide[, n_amf_partners  := .N, by = palm]

setcolorder(wide, c("palm", "amf", "genus",
                    "amf_species", "amf_protein", "amf_locus",
                    "r_Hf_volcanic", "r_Hf_calcarenite", "r_Hb_volcanic",
                    "n_palm_partners", "n_amf_partners"))
setorder(wide, -r_Hf_volcanic)

fwrite(wide, file.path(OUT, "TableSx_coupled_pairs.tsv"), sep = "\t")
cat("rows:", nrow(wide), " accessions:", uniqueN(wide$amf),
    " palm transcripts:", uniqueN(wide$palm), "\n")
cat("Wrote:", file.path(OUT, "TableSx_coupled_pairs.tsv"), "\n")

## numbers quoted in the text
sub_pairs <- fread("200_nested_subset/subset_across_groups.tsv",
                   colClasses = list(character = c("palm", "amf")))
cat("pairs negatively correlated in H. forsteriana (pooled r < 0):",
    sum(sub_pairs$r_pooled < 0), "of", nrow(sub_pairs), "\n")
# annotation of the correlated AMF accessions by orthologous group: each group
# is named by the commonest UniProt protein name among all its accessions,
# ignoring "Uncharacterized" and "_t:CDS:" names (two yeast-specific names are
# generalised); an accession is annotated if its group has a name
ogm <- fread("171_og_map/amf_acc_og.tsv", colClasses = "character")
setnames(ogm, 1:2, c("accession", "og"))
ann2 <- fread("amf_acc_annotation.tsv", header = FALSE, colClasses = "character",
              select = c(1, 2, 5), col.names = c("accession", "genus", "protein"))
ogn <- merge(ogm, ann2[, .(accession, protein)], by = "accession")
ogn[, ok := protein != "" & !grepl("^Uncharacterized|_t:CDS:", protein)]
ognames <- ogn[ok == TRUE, .N, by = .(og, protein)][order(og, -N)][
  , .SD[1], by = og][, .(og, amf_fn = protein)]
GENERALISE <- c("Ydj1p" = "DnaJ chaperone",
                "Golgi apparatus membrane protein tvp38" = "Golgi membrane protein")
ognames[amf_fn %in% names(GENERALISE), amf_fn := GENERALISE[amf_fn]]
lab <- merge(data.table(amf = unique(sub_pairs$amf)), ogm[, .(amf = accession, og)],
             by = "amf", all.x = TRUE)
lab <- merge(lab, ognames, by = "og", all.x = TRUE)
lab <- merge(lab, ann2[, .(amf = accession, genus)], by = "amf", all.x = TRUE)
named <- lab[!is.na(amf_fn)]
cat(sprintf("correlated AMF accessions: %d (%d genera); with an orthologous group: %d; annotated: %d, from %d genera, %d distinct annotations\n",
            nrow(lab), uniqueN(lab$genus), sum(!is.na(lab$og)), nrow(named),
            uniqueN(named$genus), uniqueN(named$amf_fn)))
fwrite(lab, file.path(OUT, "amf_annotation_by_og.tsv"), sep = "\t")

# add the orthologous-group annotation to the supplementary table, so the
# numbers above can be counted from it
wide <- merge(wide, lab[, .(amf, amf_function_og = amf_fn)], by = "amf", all.x = TRUE)
setcolorder(wide, c("palm", "amf", "genus", "amf_species", "amf_protein",
                    "amf_function_og"))
setorder(wide, -r_Hf_volcanic)
fwrite(wide, file.path(OUT, "TableSx_coupled_pairs.tsv"), sep = "\t")
cat(sprintf("table rewritten with amf_function_og: %d accessions annotated, %d distinct\n",
            uniqueN(wide[!is.na(amf_function_og), amf]),
            uniqueN(wide$amf_function_og, na.rm = TRUE)))


# ==============================================================================
# 47_coupled_cog.R
# (HPC: 312_cog_fisher.R)
# ==============================================================================
# COG composition of the 206 correlated palm transcripts against the other
# species-DE transcripts (7,426). Function unknown (COG S), not annotated and
# multi-letter transcripts are excluded from the each-transcript-once test; in
# the main test, transcripts in several COG categories are counted in each.
# Fisher's exact test across 22 categories with Monte Carlo P (1e5 replicates;
# P = 0.71), then per-category Fisher's exact tests with BH.

suppressMessages({ library(data.table); library(ggplot2) })
OUT <- "312_cog_fisher"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

COG <- c(A="RNA processing", B="chromatin", C="energy production", D="cell cycle",
         E="amino acid metabolism", F="nucleotide metabolism", G="carbohydrate metabolism",
         H="coenzyme metabolism", I="lipid metabolism", J="translation", K="transcription",
         L="replication and repair", M="cell wall and membrane",
         O="protein turnover and chaperones", P="inorganic ion transport", Q="secondary metabolites",
         T="signal transduction", U="intracellular trafficking", V="defence", W="extracellular structures",
         Y="nuclear structure", Z="cytoskeleton")

em <- fread("21_host_annotation/host_eggnog.emapper.annotations", skip = "#query", sep = "\t", quote = "")
setnames(em, 1, "query"); em <- em[, .(gene = sub("\\..*$", "", query), cog = COG_category)]
em <- em[!duplicated(gene)]

sub <- fread("200_nested_subset/subset_across_groups.tsv", colClasses = list(character = c("palm","amf")))
de  <- readRDS("172_inputs/inputs.rds")$palm_de
cpl <- unique(sub$palm)
d <- data.table(gene = de, set = fifelse(de %in% cpl, "coupled", "DE, not coupled"))
d <- merge(d, em, by = "gene", all.x = TRUE)
d[, bin := fifelse(is.na(cog) | cog %in% c("", "-"), "not annotated",
           fifelse(cog == "S", "function unknown",
           fifelse(nchar(cog) > 1, "multiple COG letters", cog)))]

say("=== what is removed ===")
print(dcast(d[, .N, by = .(set, removed = fifelse(bin %in% c("not annotated","function unknown","multiple COG letters"), bin, "kept"))],
            removed ~ set, value.var = "N", fill = 0))

## sensitivity: split multi-letter genes into each letter (counts assignments, not genes)
sp <- d[bin == "multiple COG letters", .(bin = unlist(strsplit(cog, ""))), by = .(gene, set)]
sp <- rbind(d[!bin %in% c("not annotated","function unknown","multiple COG letters"), .(gene, set, bin)], sp)
sp <- sp[bin %in% names(COG)]
ts <- dcast(sp[, .N, by = .(bin, set)], bin ~ set, value.var = "N", fill = 0)
Ms <- as.matrix(ts[, -1]); set.seed(1L)
p_split <- fisher.test(Ms, simulate.p.value = TRUE, B = 1e5)$p.value
say("sensitivity, multi-letter genes split into each letter: Fisher p = %.4f (%d assignments)", p_split, sum(Ms))
k <- d[!bin %in% c("not annotated","function unknown","multiple COG letters")]
k[, category := COG[bin]]
tab <- dcast(k[, .N, by = .(category, set)], category ~ set, value.var = "N", fill = 0)
M <- as.matrix(tab[, -1]); rownames(M) <- tab$category
set.seed(1L)
ft <- fisher.test(M, simulate.p.value = TRUE, B = 1e5)
say(""); say("Fisher's exact, %d categories x 2 sets: p = %.4f (Monte Carlo, 1e5)", nrow(M), ft$p.value)
say("genes tested: %d coupled, %d DE-not-coupled", sum(M[, "coupled"]), sum(M[, "DE, not coupled"]))
## main analysis: genes with several COG letters counted in each
ft_excl <- ft
M <- Ms; rownames(M) <- COG[ts$bin]
set.seed(1L); ft <- fisher.test(M, simulate.p.value = TRUE, B = 1e5)
say("MAIN (multi-letter genes split): p = %.4f; sensitivity (each gene once, multi-letter excluded): p = %.4f",
    ft$p.value, ft_excl$p.value)

per <- rbindlist(lapply(rownames(M), function(cc) {
  a <- M[cc, "coupled"]; b <- M[cc, "DE, not coupled"]
  f <- fisher.test(matrix(c(a, sum(M[, "coupled"]) - a, b, sum(M[, "DE, not coupled"]) - b), 2))
  data.table(category = cc, coupled = a, de_not_coupled = b,
             pct_coupled = round(100 * a / sum(M[, "coupled"]), 1),
             pct_de = round(100 * b / sum(M[, "DE, not coupled"]), 1),
             odds_ratio = round(unname(f$estimate), 2), p = f$p.value)
}))
per[, p_bh := p.adjust(p, "BH")]
setorder(per, p)
say(""); print(per[, .(category, coupled, de_not_coupled, pct_coupled, pct_de, odds_ratio,
                       p = signif(p, 3), p_bh = signif(p_bh, 3))])
fwrite(per, file.path(OUT, "per_category.tsv"), sep = "\t")

cap <- function(x) paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
FILL <- c(`Coupled transcripts` = "#0F7BA2", `Rest of DE set` = "grey75")
bars <- function(dt, cap_txt) {
  ggplot(dt, aes(pct, category, fill = set)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = "grey25", linewidth = 0.2) +
    scale_fill_manual(values = FILL, name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Per cent of transcripts", y = NULL, caption = cap_txt) +
    theme_classic(base_size = 10) +
    theme(legend.position = "bottom", plot.caption = element_text(size = 7.5, colour = "grey30", hjust = 0))
}

## A: every bin, multi-letter genes split
all_bins <- d[, .(letter = if (is.na(cog) || cog %in% c("", "-")) "NA" else strsplit(cog, "")[[1]]), by = .(gene, set)]
all_bins[, category := fifelse(letter == "NA", "not annotated", fifelse(letter == "S", "function unknown", COG[letter]))]
all_bins <- all_bins[!is.na(category)]
all_bins[, category := cap(category)]
ta <- all_bins[, .N, by = .(category, set)][, pct := 100 * N / sum(N), by = set]
ta[, set := fifelse(set == "coupled", "Coupled transcripts", "Rest of DE set")]
ord_a <- ta[set == "Rest of DE set"][order(pct), category]
ta[, category := factor(category, levels = unique(c(setdiff(ord_a, c("Function unknown", "Not annotated")),
                                                     "Not annotated", "Function unknown")))]
pA <- bars(ta, paste("All genes. Function unknown: orthologous group with no characterised function (COG S).",
                     "
Not annotated: no orthologous group. Transcripts in several categories are counted in each."))

## B: named categories only
pl <- melt(per[, .(category = cap(category), `Coupled transcripts` = pct_coupled, `Rest of DE set` = pct_de)],
           id.vars = "category", variable.name = "set", value.name = "pct")
pl[, category := factor(category, levels = cap(per[order(pct_de), category]))]
pB <- bars(pl, sprintf("Named COG categories only; transcripts in several categories counted in each.
Fisher's exact test, %d categories: p = %.2f (p = %.2f counting each transcript once).",
                        nrow(M), ft$p.value, ft_excl$p.value))

ggsave(file.path(OUT, "A_cog_all_bins.pdf"),   pA, width = 7, height = 7, device = pdf)
ggsave(file.path(OUT, "B_cog_named_only.pdf"), pB, width = 7, height = 6, device = pdf)
suppressMessages(library(patchwork))
ggsave(file.path(OUT, "C_cog_combined.pdf"),
       wrap_plots(pA, pB, ncol = 2) + plot_annotation(tag_levels = "a"),
       width = 13, height = 7, device = pdf)
file.remove(file.path(OUT, "A_cog_named_only.pdf"))
say(""); say("Wrote %s/", OUT)


################################################################################
# H3: HYBRIDS
################################################################################

# Hybrid palms genotyped from their own root RNA-seq reads, so genotype and
# expression come from the same roots. Six hybrids are analysed: three F1
# (Samples 21, 27, 28) and three backcrosses to H. belmoreana (23, 25, 26).
# Excluded: Samples 24 and 29 (genotype as H. forsteriana), 22 (not
# genotyped; too few palm reads) and 30 (F2-like, too few palm reads).


# ==============================================================================
# 48_rna_genotypes.R
# (HPC: 292_rna_genotypes.R)
# ==============================================================================
# Hybrid index and interclass heterozygosity of every library from the SNP
# calls (variant_sites_stringent.vcf.gz; see Methods). Ancestry-informative
# markers: sites whose allele frequency differs by at least 0.9 between the
# H. forsteriana (13) and H. belmoreana (6) parents (403 sites), oriented so the
# counted allele is the H. forsteriana one. Hybrid index = proportion of
# H. forsteriana alleles; heterozygosity = proportion of markers with one allele
# from each parent. Writes rna_genotypes.tsv (Supplementary Table 8), read by
# every step below.

suppressMessages({ library(vcfR); library(data.table) })

VCF <- Sys.getenv("VCF", "variant_sites_stringent.vcf.gz")
OUT <- "292_rna_genotypes"
DIFF <- 0.9
dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

md <- fread("sample_metadata.tsv")
v  <- read.vcfR(VCF, verbose = FALSE)
gt <- extract.gt(v, element = "GT")
colnames(gt) <- sub("-.*", "", colnames(gt))
say("VCF: %d sites, %d libraries", nrow(gt), ncol(gt))

alt <- function(x) ifelse(is.na(x), NA_integer_,
         ifelse(x %in% c("0/0", "0|0"), 0L, ifelse(x %in% c("1/1", "1|1"), 2L, 1L)))
G <- apply(gt, 2, alt); rownames(G) <- rownames(gt)

f <- md[flag == "ok" & group %in% c("for_vol", "for_cal"), sample]
b <- md[flag == "ok" & group == "bel_vol", sample]
f <- intersect(f, colnames(G)); b <- intersect(b, colnames(G))
say("panels: %d H. forsteriana, %d H. belmoreana", length(f), length(b))

pf <- rowMeans(G[, f], na.rm = TRUE) / 2
pb <- rowMeans(G[, b], na.rm = TRUE) / 2
aim <- which(!is.na(pf) & !is.na(pb) & abs(pf - pb) >= DIFF)
say("ancestry-informative at |difference| >= %.1f: %d sites", DIFF, length(aim))
fwrite(data.table(site = rownames(G)[aim], p_forsteriana = pf[aim], p_belmoreana = pb[aim]),
       file.path(OUT, "aim_sites.tsv"), sep = "\t")

Ga <- G[aim, ]; flip <- pf[aim] < pb[aim]; Ga[flip, ] <- 2L - Ga[flip, ]
out <- data.table(sample = colnames(Ga),
                  hybrid_index   = colMeans(Ga, na.rm = TRUE) / 2,
                  heterozygosity = colMeans(Ga == 1L, na.rm = TRUE),
                  n_called       = colSums(!is.na(Ga)))
out <- merge(out, md[, .(sample, group)], by = "sample", all.x = TRUE)
out[, class := fifelse(group %in% c("for_vol", "for_cal"), "H. forsteriana",
              fifelse(group == "bel_vol", "H. belmoreana",
              fifelse(is.na(hybrid_index), "no calls",
              fifelse(heterozygosity > 0.7, "F1",
              fifelse(heterozygosity > 0.35, "F2 / BC1",
              fifelse(hybrid_index > 0.9, "genotypes as H. forsteriana",
              fifelse(hybrid_index < 0.1, "genotypes as H. belmoreana", "later generation")))))))]
setorder(out, group, -heterozygosity)
fwrite(out, file.path(OUT, "rna_genotypes.tsv"), sep = "\t")

say(""); say("=== hybrids ===")
print(out[group == "hybrid", .(sample, hybrid_index = round(hybrid_index, 3),
                               heterozygosity = round(heterozygosity, 3), n_called, class)])
say(""); say("=== parents: index should be near 1 or 0, heterozygosity near 0 ===")
print(out[group != "hybrid", .(sample, group, hybrid_index = round(hybrid_index, 3),
                               heterozygosity = round(heterozygosity, 3))])

say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 49_triangle.R
# (HPC: 326_triangle_hybrids.R)
# ==============================================================================
# Supplementary Fig. 6. Triangle plot of hybrid index against interclass
# heterozygosity for the nine genotyped hybrid trees, coloured by how each is
# used.

suppressMessages({ library(data.table); library(ggplot2) })
OUT <- "326_triangle_hybrids"; dir.create(OUT, showWarnings = FALSE)

rn <- fread("292_rna_genotypes/rna_genotypes.tsv")
d <- rn[group == "hybrid" & !is.na(hybrid_index), .(sample, hybrid_index, heterozygosity)]
d[, id := sub("^Sample_", "", sample)]
d[, cls := fcase(sample %in% c("Sample_21", "Sample_27", "Sample_28"), "F1",
                 sample %in% c("Sample_23", "Sample_25", "Sample_26"), "BC1",
                 sample %in% c("Sample_24", "Sample_29"), "forsteriana",
                 sample == "Sample_30", "excluded",
                 default = NA_character_)]
if (d[, anyNA(cls)]) { print(d); stop("Unexpected hybrid sample in 292 genotypes") }
if (nrow(d) != 9) { print(d); stop("Expected 9 genotyped hybrid trees") }
LEV <- c("F1", "BC1", "forsteriana", "excluded")
d[, cls := factor(cls, levels = LEV)]
fwrite(d[order(cls, sample)], file.path(OUT, "A_triangle_hybrids.tsv"), sep = "\t")
print(d[order(cls, sample)])

COL <- c(F1 = "#d46a9f", BC1 = "#8a63a8", forsteriana = "#82a877", excluded = "grey75")
LAB <- c(F1 = expression(F[1] ~ "hybrid"),
         BC1 = expression("Backcross to" ~ italic("H. belmoreana")),
         forsteriana = expression("Genotyped as" ~ italic("H. forsteriana") ~ "(excluded)"),
         excluded = expression(F[2] * "-like, too few palm reads (excluded)"))

tri <- data.table(x = c(0, 0.5, 1, 0), y = c(0, 1, 0, 0))
p <- ggplot(d, aes(hybrid_index, heterozygosity)) +
  geom_polygon(data = tri, aes(x, y), fill = NA, colour = "grey78", linewidth = 0.4) +
  annotate("text", x = 0.5,  y = 1.05, label = "F[1]",  parse = TRUE, size = 3, colour = "grey45") +
  annotate("text", x = 0.5,  y = 0.44, label = "F[2]",  parse = TRUE, size = 3, colour = "grey45") +
  annotate("text", x = 0.19, y = 0.53, label = "BC[1]", parse = TRUE, size = 3, colour = "grey45") +
  annotate("text", x = 0.81, y = 0.53, label = "BC[1]", parse = TRUE, size = 3, colour = "grey45") +
  geom_point(aes(fill = cls), shape = 21, size = 3.6, colour = "black", stroke = 0.4) +
  geom_text(aes(label = id), size = 2.5, colour = "grey25", nudge_x = 0.035, hjust = 0) +
  coord_fixed(ratio = 1) +
  scale_fill_manual(values = COL, labels = LAB, limits = LEV, name = NULL) +
  scale_x_continuous(limits = c(-0.04, 1.12), breaks = c(0, 0.5, 1),
                     labels = c(expression(italic("H. belmoreana")), "0.5",
                                expression(italic("H. forsteriana")))) +
  scale_y_continuous(limits = c(-0.02, 1.1), breaks = c(0, 0.5, 1)) +
  labs(x = "Hybrid index", y = "Interclass heterozygosity") +
  theme_classic(base_size = 10) +
  theme(axis.text = element_text(colour = "black"),
        legend.position = "right", legend.text.align = 0) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 3.6)))
ggsave(file.path(OUT, "A_triangle_hybrids.pdf"), p, width = 8, height = 4.6, device = pdf)
cat("Wrote", OUT, "\n")



# ==============================================================================
# 50_colonisation_richness.R
# (source: FINAL_h3_code_13Oct2026.R / H4_colrich_2panel_FINAL.R)
# ==============================================================================
# H3a, Supplementary Fig. 7: (a) AMF colonisation of the roots by qPCR
# (pg AMF DNA per ug root DNA, log10(x + 1) axis) and (b) AMF virtual-taxon (VT) richness per root
# from the WP1 metabarcoding, hybrids against each of the three parental
# groups; two-sided Wilcoxon rank-sum tests.
# Inputs (WP1 data, in the project directory):
#   root_qPCR_reads_abund.xlsx  qPCR results, one row per sample; columns used:
#                               sample_name, compartment, species_collected,
#                               soil_type, "ng AMF DNA/ng template DNA"
#   confirm.csv                 sample sheet; columns used: sample_otu,
#                               analysis_set, compartment
#   LSUgated_setup.RData        WP1 metabarcoding workspace; provides vt_amf
#                               (VT x sample table) and md (sample metadata:
#                               sample_otu, group_chr, compartment)
# Hybrid trees (field codes): H3, MH1, MH3, MH4, MH5, MH6, i.e. the six hybrids
# classified by RNA genotyping (48; Supplementary Table 8). H4, MH7 and MH8 are
# excluded; MH9 (sample MH2_MH9 in the metabarcoding) is not one of the six.
# No read floor is applied to the hybrid set.
# MH6_pHFV_SOIL is labelled as root in confirm.csv and is reset to soil below.
# Requires readxl and patchwork.

HYB_KEEP <- c("H3","MH1","MH3","MH4","MH5","MH6")

suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(readxl); library(patchwork) })

QPCR_FILE <- "root_qPCR_reads_abund.xlsx"
CONFIRM   <- "confirm.csv"
WS        <- "LSUgated_setup.RData"

ws <- new.env(); load(path.expand(WS), envir = ws)   # WP1 workspace kept apart from later steps
vt_amf <- ws$vt_amf; md <- ws$md
OUT <- "H3a_colonisation_richness"; dir.create(OUT, showWarnings = FALSE); set.seed(1)
V <- as.matrix(vt_amf); pdf.options(useDingbats=FALSE)
confirm <- read.csv(path.expand(CONFIRM), stringsAsFactors=FALSE)
confirm$compartment[confirm$sample_otu=="MH6_pHFV_SOIL"] <- "soil"

## ---- GROUPS

## hybrid roots = the explicit list, root compartment, present in the VT table
hy <- confirm[confirm$analysis_set == "hybrid" & confirm$compartment == "root", ]
hyb_root <- unique(hy$sample_otu[sub("_.*", "", hy$sample_otu) %in% HYB_KEEP])
hyb_root <- hyb_root[hyb_root %in% colnames(V) & grepl("_ROOT$", hyb_root)]
cat("hybrid roots:", length(hyb_root), "|", paste(hyb_root, collapse = ", "), "\n")

grp_levels <- c("Hb-vol", "Hf-vol", "Hf-cal", "hybrid")
grp_fill   <- c("Hb-vol" = "#2f6fb3", "Hf-vol" = "#82a877", "Hf-cal" = "#c8b661", "hybrid" = "#8a63a8")
x_labs <- c(expression(atop(italic("H. b"), "(vol.)")),      # vol., volcanic soil; cal., calcarenite
            expression(atop(italic("H. f"), "(vol.)")),
            expression(atop(italic("H. f"), "(cal.)")),
            expression(atop("Hybrids", "(vol.)")))

## ---- PLOTTING FUNCTIONS

theme_nee <- function(base = 11) theme_bw(base_size = base, base_family = "Helvetica") %+replace% theme(
  panel.grid = element_blank(), panel.border = element_rect(fill = NA, colour = "grey30", linewidth = .4),
  axis.ticks = element_line(colour = "grey30", linewidth = .3),
  axis.text = element_text(colour = "grey20", size = base - 1),
  axis.text.x = element_text(colour = "grey15", size = base, lineheight = 0.95),
  axis.title = element_text(colour = "grey15", size = base),
  plot.tag = element_text(face = "bold", size = base + 3), legend.position = "none")
star <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "ns")))

# qPCR axes: pg AM fungal DNA per ug DNA on a log10(x + 1) scale, which starts at
# 0 (a plain log axis cannot). Ticks at 0, 10, 100, ...; no tick at 1, which sits
# too close to 0. extra = 1 adds a tick above the power of ten at or above the
# largest value; extra = -1 stops one below it.
qpcr_trans <- scales::trans_new("qpcr_trans", function(x) log10(x + 1), function(y) 10^y - 1)
qpcr_plain   <- function(b) sapply(b, function(z) format(z, scientific = FALSE, drop0trailing = TRUE, trim = TRUE))
qpcr_hi <- function(v) ceiling(log10(max(v)))
qpcr_ticks   <- function(v, extra = 0) c(0, 10^(1:(max(1, qpcr_hi(v)) + extra)))
# a height above `top` (default: the top tick), as a fraction f of the axis length
qpcr_up <- function(v, f, top = 10^qpcr_hi(v)) 10^(log10(top + 1) * (1 + f)) - 1
qpcr_y  <- function(v, extra = 0) scale_y_continuous(trans = qpcr_trans, breaks = qpcr_ticks(v, extra), labels = qpcr_plain,
                                                     expand = expansion(mult = c(.06, 0)))

## boxes with the individual roots; brackets compare hybrids with each parental
## group (two-sided Wilcoxon rank-sum tests, uncorrected)
panel <- function(d, ylab, tag, log = FALSE) {
  d <- d[is.finite(d$val), ]; d$group <- factor(d$group, grp_levels)
  hyv <- d$val[d$group == "hybrid"]
  pv <- sapply(grp_levels[1:3], function(g) wilcox.test(hyv, d$val[d$group == g])$p.value)
  cat(sprintf("panel %s | n: %s | medians: %s | P vs hybrids: %s\n", tag,
              paste(table(d$group), collapse = ", "),
              paste(signif(tapply(d$val, d$group, median), 3), collapse = ", "),
              paste(signif(pv, 3), collapse = ", ")))
  ytop <- max(d$val); span <- diff(range(d$val))
  yb <- if (log) qpcr_up(d$val, c(.06, .17, .28)) else ytop + span * c(.08, .19, .30)   # bracket heights
  g <- ggplot(d, aes(group, val, fill = group)) +
    geom_boxplot(width = .55, outlier.shape = NA, alpha = .3, colour = "grey30", linewidth = .4) +
    geom_jitter(shape = 21, colour = "black", stroke = .3, size = 1.8, width = .14, height = 0) +
    scale_fill_manual(values = grp_fill) +
    scale_x_discrete(labels = x_labs) +
    labs(x = NULL, y = ylab, tag = tag) + theme_nee()
  for (i in 1:3) g <- g +
    annotate("segment", x = i, xend = 4, y = yb[i], yend = yb[i], colour = "grey30", linewidth = .35) +
    annotate("text", x = (i + 4) / 2, y = yb[i], label = star(pv[i]), vjust = -.25, size = 3.4, colour = "grey10")
  if (log) g + qpcr_y(d$val, extra = 1) + coord_cartesian(ylim = c(0, qpcr_up(d$val, .38)))
  else     g + coord_cartesian(ylim = c(0, ytop + span * .40))
}

## ---- (a) COLONISATION (qPCR)

q <- as.data.frame(read_excel(path.expand(QPCR_FILE), sheet = 1)); names(q) <- trimws(names(q))
q <- q[grepl("root", tolower(q$compartment)), ]
sp <- tolower(q$species_collected); so <- tolower(q$soil_type)
q$group <- ifelse(grepl("hybrid", sp) & toupper(trimws(q$sample_name)) %in% toupper(HYB_KEEP), "hybrid",
           ifelse(grepl("belmo", sp)   & grepl("volcan", so),   "Hb-vol",
           ifelse(grepl("forster", sp) & grepl("volcan", so),   "Hf-vol",
           ifelse(grepl("forster", sp) & grepl("calcaren", so), "Hf-cal", NA))))
d_col <- data.frame(group = q$group,                                         # pg per ug root DNA
                    val = suppressWarnings(as.numeric(q[["ng AMF DNA/ng template DNA"]])) * 1e6)
d_col <- d_col[!is.na(d_col$group), ]

## ---- (b) VT RICHNESS

S <- function(g) md$sample_otu[md$group_chr == g & md$compartment == "root" &
                                 md$sample_otu %in% colnames(V) & !is.na(md$group_chr)]
sets <- list("Hb-vol" = S("Hb-vol"), "Hf-vol" = S("Hf-vol"), "Hf-cal" = S("Hf-cal"), "hybrid" = hyb_root)
d_rich <- do.call(rbind, lapply(names(sets), function(g)
  data.frame(group = g, val = colSums(V[, sets[[g]], drop = FALSE] > 0))))

## ---- OUTPUT

pa <- panel(d_col,  expression(atop("Colonisation (pg AM fungal DNA", "per " * mu * "g root DNA)")), "a", log = TRUE)
pb <- panel(d_rich, "VT richness per root", "b")
ggsave(file.path(OUT, "SuppFig7_H3a_colonisation_richness.pdf"), pa | pb, width = 9, height = 4.8)
cat("wrote SuppFig7_H3a_colonisation_richness.pdf\n")


# ==============================================================================
# 51_amf_share_hybrids.R
# (HPC: 295_amf_share_hybrids.R)
# ==============================================================================
# Supplementary Fig. 14. The three per-library measures of the H2b sampling
# check (AMF orthologous groups and AMF accessions detected per palm transcript
# detected, AMF reads per palm read) for parents and hybrid classes; each hybrid
# class compared with the 19 parents by two-sided Mann-Whitney U tests
# (wilcox.test).

suppressMessages({ library(data.table); library(ggplot2); library(patchwork) })
OUT <- "295_amf_share_hybrids"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

md <- fread("sample_metadata.tsv")
g  <- fread("292_rna_genotypes/rna_genotypes.tsv")
s  <- merge(md[, .(sample, group, flag)], g[, .(sample, class)], by = "sample", all.x = TRUE)
s[, cls := fifelse(group == "for_vol", "H. forsteriana, volcanic",
          fifelse(group == "for_cal", "H. forsteriana, calcarenite",
          fifelse(group == "bel_vol", "H. belmoreana, volcanic",
          fifelse(class == "F2 / BC1", "BC1", class))))]
EXCL <- c("Sample_22", "Sample_30")
s <- s[(flag == "ok" & group != "hybrid") | (group == "hybrid" & !sample %in% EXCL)]
CLS <- c("H. belmoreana, volcanic", "H. forsteriana, volcanic", "H. forsteriana, calcarenite",
         "F1", "BC1", "genotypes as H. forsteriana")
SHOWN <- CLS[1:5]     # the two trees that genotype as H. forsteriana are not drawn
COL <- c(`H. belmoreana, volcanic` = "#2f6fb3", `H. forsteriana, volcanic` = "#82a877",
         `H. forsteriana, calcarenite` = "#c8b661", F1 = "#d46a9f", BC1 = "#8a63a8")
# short labels, defined in the figure legend: vol., volcanic soil; cal.,
# calcarenite; F1, F1 hybrids; BC1, backcrosses
X_LAB <- c(expression(atop(italic("H. b"), "(vol.)")),
           expression(atop(italic("H. f"), "(vol.)")),
           expression(atop(italic("H. f"), "(cal.)")),
           expression(atop(F[1], "(vol.)")),
           expression(atop(BC[1], "(vol.)")))
s[, cls := factor(cls, levels = CLS)]

hp <- fread("22_host_counts/host_transcript_counts.tsv", colClasses = list(character = "transcript"))
P  <- as.matrix(hp[, -1]); rownames(P) <- hp$transcript
inp <- readRDS("172_inputs/inputs.rds"); A <- inp$amf
libs <- intersect(s$sample, intersect(colnames(P), colnames(A)))
s <- s[sample %in% libs]
ogm <- inp$og_map; setnames(ogm, 1:2, c("accession", "og")); ogm <- ogm[accession %in% rownames(A)]
Aog <- rowsum(A[ogm$accession, libs], group = ogm$og)

d <- data.table(sample = libs,
                og_detected_ratio = colSums(Aog > 0) / colSums(P[, libs] > 0),
                detected_ratio    = colSums(A[, libs] > 0) / colSums(P[, libs] > 0),
                read_ratio        = colSums(A[, libs]) / colSums(P[, libs]))
d <- merge(d, s[, .(sample, cls, group)], by = "sample")
fwrite(d, file.path(OUT, "per_sample.tsv"), sep = "\t")

MEAS <- c(read_ratio        = "AMF reads / palm reads",
          detected_ratio    = "AMF accessions / palm transcripts detected",
          og_detected_ratio = "AMF orthologous groups / palm transcripts detected")
UNITS <- c(read_ratio        = "AM fungal reads per palm read",
           detected_ratio    = "AM fungal accessions per palm transcript",
           og_detected_ratio = "AM fungal orthologous groups per palm transcript")

say("=== class means ===")
print(d[, lapply(.SD, function(x) signif(mean(x), 3)), by = cls, .SDcols = names(MEAS)][order(cls)])
say("")
for (v in names(MEAS)) {
  kw <- kruskal.test(d[[v]] ~ d$cls)$p.value
  pf <- wilcox.test(d[cls == "F1"][[v]], d[group != "hybrid"][[v]])$p.value
  pb <- wilcox.test(d[cls == "BC1"][[v]], d[group != "hybrid"][[v]])$p.value
  say("%-46s Kruskal p = %.3f; F1 vs parents p = %.3f; BC1 vs parents p = %.3f", MEAS[[v]], kw, pf, pb)
}

# p against the pooled parents, Wilcoxon, for each hybrid class
sig <- rbindlist(lapply(names(MEAS), function(v) rbindlist(lapply(c("F1", "BC1"), function(k) {
  p <- wilcox.test(d[cls == k][[v]], d[group != "hybrid"][[v]])$p.value
  data.table(variable = v, cls = factor(k, levels = CLS),
             y = max(d[[v]]) * 1.08,
             label = fifelse(p < 0.001, "***", fifelse(p < 0.01, "**", fifelse(p < 0.05, "*", "n.s."))))
}))))
fwrite(sig, file.path(OUT, "significance.tsv"), sep = "\t")

dp <- d[cls %in% SHOWN]; dp[, cls := factor(as.character(cls), levels = SHOWN)]
sig_p <- copy(sig)[, cls := factor(as.character(cls), levels = SHOWN)]
panels <- lapply(names(MEAS), function(v) {
  set.seed(1)
  ggplot(dp, aes(cls, get(v), fill = cls)) +
    geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.3, colour = "grey30", linewidth = 0.4) +
    geom_jitter(shape = 21, colour = "black", stroke = 0.3, size = 2.2, width = 0.12, height = 0) +
    geom_text(data = sig_p[variable == v], aes(x = cls, y = y, label = label),
              inherit.aes = FALSE, size = 3.6, colour = "grey15") +
    scale_fill_manual(values = COL, guide = "none") +
    scale_x_discrete(labels = X_LAB, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.12))) +
    labs(x = NULL, y = UNITS[[v]]) +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(size = 11, lineheight = 0.95, colour = "grey15"),
          axis.text.y = element_text(size = 10, colour = "grey15"),
          axis.title.y = element_text(size = 11))
})
ggsave(file.path(OUT, "A_amf_share_hybrids.pdf"),
       wrap_plots(panels, nrow = 1) + plot_annotation(tag_levels = "a"),
       width = 11, height = 4.8, device = pdf)
for (i in seq_along(MEAS))
  ggsave(file.path(OUT, sprintf("%s.pdf", names(MEAS)[i])), panels[[i]], width = 5, height = 4.4, device = pdf)
say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 52_palm_inheritance.R
# (HPC: 329_h3b_inheritance.R)
# ==============================================================================
# H3b, palm. One DESeq2 model with four groups: H. forsteriana (13, both soils),
# H. belmoreana (6), F1 (3), backcross (3). Each hybrid class is compared with
# each parent species by Wald tests (BH, no fold-change threshold); a transcript
# is transgressive when the hybrid class differs from both parents in the same
# direction (adjusted P < 0.05). Transcripts removed by independent filtering in
# either contrast are not classified. Counts in each class for the correlated
# transcripts (206), the symbiosis-gene transcripts (27) and the rest; Fisher's
# exact tests, with Cochran-Mantel-Haenszel by expression decile as a check.
# Supplementary Table 1; Supplementary Fig. 9a,b (the correlated transcripts)
# and Supplementary Fig. 8 (the symbiosis-gene transcripts). The per-transcript
# calls are read by the next step.

suppressMessages({ library(data.table); library(DESeq2); library(ggplot2); library(ggrepel) })
OUT <- "329_h3b_inheritance"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
ALPHA <- 0.05

## ---- samples -------------------------------------------------------------------
md <- fread("sample_metadata.tsv")
g  <- fread("292_rna_genotypes/rna_genotypes.tsv")
EXCL  <- c("Sample_22", "Sample_30", "Sample_24", "Sample_29")
par_f <- md[flag == "ok" & group %in% c("for_vol", "for_cal"), sample]
par_b <- md[flag == "ok" & group == "bel_vol", sample]
F1s   <- g[class == "F1" & !sample %in% EXCL, sample]
BC1s  <- g[class == "F2 / BC1" & !sample %in% EXCL, sample]
stopifnot(length(par_f) == 13, length(par_b) == 6, length(F1s) == 3, length(BC1s) == 3)
cd <- data.frame(row.names = c(par_f, par_b, F1s, BC1s),
                 grp = factor(rep(c("for", "bel", "F1", "BC1"), c(13, 6, 3, 3)),
                              levels = c("for", "bel", "F1", "BC1")))

## ---- DESeq2 --------------------------------------------------------------------
hp <- fread("22_host_counts/host_transcript_counts.tsv", colClasses = list(character = "transcript"))
PC <- as.matrix(hp[, -1]); rownames(PC) <- hp$transcript; storage.mode(PC) <- "integer"
stopifnot(all(rownames(cd) %in% colnames(PC)))
dds <- DESeq(DESeqDataSetFromMatrix(PC[, rownames(cd)], cd, ~ grp), quiet = TRUE)
rc <- function(a, b) {
  r <- results(dds, contrast = c("grp", a, b), alpha = ALPHA)
  data.table(id = rownames(r), lfc = r$log2FoldChange, padj = r$padj, baseMean = r$baseMean)
}

## ---- gene sets -----------------------------------------------------------------
keep136 <- rownames(readRDS("136_DE_canonical/dds_palm_species.rds"))
inp <- readRDS("172_inputs/inputs.rds")
sub <- fread("200_nested_subset/subset_across_groups.tsv", colClasses = list(character = c("palm", "amf")))
tk  <- rbindlist(list(
  fread("275_delaux_figure/A_toolkit_orthologs.tsv", colClasses = list(character = "palm"))[, .(gene, palm)],
  fread("274_toolkit_figure/A_toolkit_orthologs.tsv", colClasses = list(character = "palm"))[, .(gene, palm)]))
tk <- tk[!duplicated(palm) & palm %in% keep136]
tk[, label := if (.N > 1) sprintf("%s-%d", gene, seq_len(.N)) else gene, by = gene]

## ---- classify, per hybrid class ------------------------------------------------
classify <- function(k) {
  vf <- rc(k, "for"); vb <- rc(k, "bel")
  d <- merge(vf[, .(id, lfc_for = lfc, padj_for = padj, baseMean)],
             vb[, .(id, lfc_bel = lfc, padj_bel = padj)], by = "id")
  d <- d[id %in% keep136 & !is.na(padj_for) & !is.na(padj_bel)]   # testable against both parents
  d[, `:=`(sf = padj_for < ALPHA, sb = padj_bel < ALPHA, uf = lfc_for > 0, ub = lfc_bel > 0)]
  d[, inheritance := fcase(sf & sb & uf & ub,   "transgressive up",
                           sf & sb & !uf & !ub, "transgressive down",
                           sf & sb,             "additive",
                           !sf & sb,            "forsteriana-like",
                           sf & !sb,            "belmoreana-like",
                           default =            "no difference")]
  d[, transgressive := inheritance %in% c("transgressive up", "transgressive down")]
  d[, class := k]
  d[]
}
D <- rbindlist(lapply(c("F1", "BC1"), classify))
D[, coupled := id %in% unique(sub$palm)]
D[, toolkit := id %in% tk$palm]
D[, species_de := id %in% inp$palm_de]
D[, toolkit_label := tk$label[match(id, tk$palm)]]
fwrite(D[, .(class, id, baseMean, lfc_for, padj_for, lfc_bel, padj_bel, inheritance,
             coupled, toolkit, toolkit_label, species_de)],
       file.path(OUT, "per_transcript.tsv"), sep = "\t")

say("Testable transcripts: F1 %d, BC1 %d", D[class == "F1", .N], D[class == "BC1", .N])
say("Coupled testable: F1 %d, BC1 %d; symbiosis-gene transcripts testable: F1 %d, BC1 %d",
    D[class == "F1" & coupled == TRUE, .N], D[class == "BC1" & coupled == TRUE, .N],
    D[class == "F1" & toolkit == TRUE, .N], D[class == "BC1" & toolkit == TRUE, .N])

## ---- category counts -----------------------------------------------------------
LEV <- c("transgressive up", "transgressive down", "additive", "forsteriana-like",
         "belmoreana-like", "no difference")
cat_tab <- rbindlist(list(
  D[coupled == TRUE, .N, by = .(class, inheritance)][, set := "coupled"],
  D[toolkit == TRUE, .N, by = .(class, inheritance)][, set := "symbiosis genes"],
  D[species_de == TRUE & coupled == FALSE, .N, by = .(class, inheritance)][, set := "other species-DE"],
  D[coupled == FALSE & toolkit == FALSE, .N, by = .(class, inheritance)][, set := "all other"]))
cat_tab[, pct := 100 * N / sum(N), by = .(class, set)]
cat_tab[, inheritance := factor(inheritance, levels = LEV)]
setorder(cat_tab, class, set, inheritance)
fwrite(cat_tab, file.path(OUT, "inheritance_counts.tsv"), sep = "\t")

## ---- over-representation tests ---------------------------------------------------
ora <- function(k, set_col, bg_filter, set_name, bg_name) {
  d <- D[class == k]
  d <- d[d[[set_col]] | bg_filter(d)]
  inset <- d[[set_col]]
  tab <- table(factor(inset, c(TRUE, FALSE)), factor(d$transgressive, c(TRUE, FALSE)))
  ft <- fisher.test(tab)
  br <- unique(quantile(log1p(d$baseMean), 0:10 / 10))
  dec <- cut(log1p(d$baseMean), br, include.lowest = TRUE)
  p_cmh <- tryCatch(mantelhaen.test(factor(inset), factor(d$transgressive), dec)$p.value,
                    error = function(e) NA_real_)
  data.table(class = k, set = set_name, background = bg_name,
             n_set = sum(inset), set_transgressive = tab[1, 1],
             set_up = d[inset & inheritance == "transgressive up", .N],
             set_down = d[inset & inheritance == "transgressive down", .N],
             pct_set = 100 * tab[1, 1] / sum(inset),
             n_background = sum(!inset), background_transgressive = tab[2, 1],
             pct_background = 100 * tab[2, 1] / sum(!inset),
             odds_ratio = unname(ft$estimate), p_fisher = ft$p.value, p_cmh_expression = p_cmh)
}
TESTS <- rbindlist(lapply(c("F1", "BC1"), function(k) rbindlist(list(
  ora(k, "coupled", function(x) x$species_de & !x$coupled, "coupled", "other species-DE"),
  ora(k, "coupled", function(x) !x$coupled, "coupled", "all other"),
  ora(k, "toolkit", function(x) !x$toolkit, "symbiosis genes", "all other")))))
fwrite(TESTS, file.path(OUT, "over_representation.tsv"), sep = "\t")
say(""); say("=== transgressive transcripts: set vs background ===")
print(TESTS[, .(class, set, background, n_set, set_transgressive, set_up, set_down,
                pct_set = round(pct_set, 1), pct_background = round(pct_background, 1),
                odds_ratio = round(odds_ratio, 2), p_fisher = signif(p_fisher, 2),
                p_cmh_expression = signif(p_cmh_expression, 2))])

## ---- figure: coupled palm transcripts only ------------------------------------
LIM <- 11
sq <- function(x) pmax(pmin(x, LIM), -LIM)
bg <- D[, .(class, x = sq(lfc_for), y = sq(lfc_bel))]
hl <- copy(D[coupled == TRUE])[, `:=`(x = sq(lfc_for), y = sq(lfc_bel))]
hl[, fillc := factor(fcase(inheritance == "transgressive up", "up",
                           inheritance == "transgressive down", "down", default = "not"),
                     levels = c("up", "down", "not"))]
hl <- hl[order(-as.integer(fillc))]
an <- copy(TESTS[set == "coupled" & background == "other species-DE"])
an[, label := sprintf("Transgressive: %d of %d (%.1f%%)\nOther species-DE transcripts: %.1f%%\nFisher P = %s",
                      set_transgressive, n_set, pct_set, pct_background,
                      formatC(p_fisher, digits = 2, format = "g"))]
for (x in list(bg, hl, an)) x[, class := factor(class, levels = c("F1", "BC1"))]

p <- ggplot(bg, aes(x, y)) +
  geom_point(colour = "grey82", size = 0.25, alpha = 0.4, stroke = 0) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_point(data = hl, aes(fill = fillc), shape = 21, size = 2, colour = "grey15", stroke = 0.3) +
  geom_text(data = an, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.04, vjust = 1.15, size = 2.6, lineheight = 0.95, colour = "grey15") +
  facet_grid(. ~ class, labeller = labeller(class = c(F1 = "F1", BC1 = "Backcross"))) +
  coord_fixed(xlim = c(-LIM, LIM), ylim = c(-LIM, LIM)) +
  scale_fill_manual(values = c(up = "#B2182B", down = "#E69F00", not = "white"),
                    labels = c(up = "Significantly above both parents",
                               down = "Significantly below both parents",
                               not = "Not transgressive"), name = NULL, drop = FALSE) +
  labs(x = expression(log[2] ~ "fold change, hybrid vs" ~ italic("H. forsteriana")),
       y = expression(log[2] ~ "fold change, hybrid vs" ~ italic("H. belmoreana")),
       caption = paste("Points: the 206 palm transcripts coupled to AMF expression. Grey: all palm transcripts tested.",
                       "\nTransgressive: DESeq2, hybrid class differs from both parent species in the same direction",
                       "(BH-adjusted P < 0.05).")) +
  theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.text.x = element_text(size = 10, face = "bold"),
        axis.text = element_text(colour = "black"), legend.position = "bottom",
        plot.caption = element_text(size = 7.5, colour = "grey30", hjust = 0)) +
  guides(fill = guide_legend(override.aes = list(size = 3)))
ggsave(file.path(OUT, "A_inheritance_coupled.pdf"), p, width = 9.5, height = 5.6, device = pdf)
say(""); say("Wrote %s/", OUT)

## ---- figure: palm symbiosis-gene transcripts (same definition, own axis range) ------
LIM2 <- 14
sq2 <- function(x) pmax(pmin(x, LIM2), -LIM2)
bg2 <- D[, .(class, x = sq2(lfc_for), y = sq2(lfc_bel))]
hl2 <- copy(D[toolkit == TRUE])[, `:=`(x = sq2(lfc_for), y = sq2(lfc_bel))]
hl2[, fillc := factor(fcase(inheritance == "transgressive up", "up",
                            inheritance == "transgressive down", "down", default = "not"),
                      levels = c("up", "down", "not"))]
hl2 <- hl2[order(-as.integer(fillc))]
lab2 <- hl2[transgressive == TRUE]
an2 <- copy(TESTS[set == "symbiosis genes"])
an2[, label := sprintf("Transgressive: %d of %d (%.1f%%)\nAll other transcripts: %.1f%%\nFisher P = %s",
                       set_transgressive, n_set, pct_set, pct_background,
                       formatC(p_fisher, digits = 2, format = "g"))]
for (x in list(bg2, hl2, lab2, an2)) x[, class := factor(class, levels = c("F1", "BC1"))]

p2 <- ggplot(bg2, aes(x, y)) +
  geom_point(colour = "grey82", size = 0.25, alpha = 0.4, stroke = 0) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_point(data = hl2, aes(fill = fillc), shape = 21, size = 2.2, colour = "grey15", stroke = 0.3) +
  geom_text_repel(data = lab2, aes(label = toolkit_label), size = 2.5, colour = "grey15",
                  max.overlaps = Inf, min.segment.length = 0, segment.size = 0.2,
                  box.padding = 0.45, seed = 1) +
  geom_text(data = an2, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.04, vjust = 1.15, size = 2.6, lineheight = 0.95, colour = "grey15") +
  facet_grid(. ~ class, labeller = labeller(class = c(F1 = "F1", BC1 = "Backcross"))) +
  coord_fixed(xlim = c(-LIM2, LIM2), ylim = c(-LIM2, LIM2)) +
  scale_fill_manual(values = c(up = "#B2182B", down = "#E69F00", not = "white"),
                    labels = c(up = "Significantly above both parents",
                               down = "Significantly below both parents",
                               not = "Not transgressive"), name = NULL, drop = FALSE) +
  labs(x = expression(log[2] ~ "fold change, hybrid vs" ~ italic("H. forsteriana")),
       y = expression(log[2] ~ "fold change, hybrid vs" ~ italic("H. belmoreana")),
       caption = paste("Points: the 27 transcripts of the 20 palm symbiosis genes (H2a). Grey: all palm transcripts tested.",
                       "\nTransgressive: DESeq2, hybrid class differs from both parent species in the same direction",
                       "(BH-adjusted P < 0.05).")) +
  theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.text.x = element_text(size = 10, face = "bold"),
        axis.text = element_text(colour = "black"), legend.position = "bottom",
        plot.caption = element_text(size = 7.5, colour = "grey30", hjust = 0)) +
  guides(fill = guide_legend(override.aes = list(size = 3)))
ggsave(file.path(OUT, "A_inheritance_symbiosis.pdf"), p2, width = 9.5, height = 5.8, device = pdf)
say("Wrote %s/A_inheritance_symbiosis.pdf", OUT)


# ==============================================================================
# 52a_transgressive_tests.R
# (HPC: 359_h3b_roger_tests.R)
# ==============================================================================
# H3b, palm. Refits the step-52 DESeq2 model unchanged and checks that it gives
# 993 (F1) and 6,141 (BC1) transgressive transcripts. Then (1) tests whether the
# backcross proportion is greater than the F1 proportion (one-sided Fisher's
# exact test) and (2) counts, for each hybrid tree, the transcripts above the
# highest or below the lowest of the 19 parental libraries, on DESeq2-normalised
# counts and on VST (blind). Results: 24.7% vs 4.0%, odds ratio 7.89; per tree
# 24.5-25.7% (BC1) and 12.0-15.0% (F1). Writes observed.tsv, read by 52c and 52e.

suppressMessages({ library(data.table); library(DESeq2); library(matrixStats) })
OUT <- "359_h3b_roger_tests"; dir.create(OUT, showWarnings = FALSE)
ALPHA <- 0.05

md <- fread("sample_metadata.tsv")
g  <- fread("292_rna_genotypes/rna_genotypes.tsv")
EXCL  <- c("Sample_22", "Sample_30", "Sample_24", "Sample_29")
par_f <- md[flag == "ok" & group %in% c("for_vol", "for_cal"), sample]
par_b <- md[flag == "ok" & group == "bel_vol", sample]
F1s   <- g[class == "F1" & !sample %in% EXCL, sample]
BC1s  <- g[class == "F2 / BC1" & !sample %in% EXCL, sample]
stopifnot(length(par_f) == 13, length(par_b) == 6, length(F1s) == 3, length(BC1s) == 3)
cd <- data.frame(row.names = c(par_f, par_b, F1s, BC1s),
                 grp = factor(rep(c("for", "bel", "F1", "BC1"), c(13, 6, 3, 3)),
                              levels = c("for", "bel", "F1", "BC1")))

hp <- fread("22_host_counts/host_transcript_counts.tsv", colClasses = list(character = "transcript"))
PC <- as.matrix(hp[, -1]); rownames(PC) <- hp$transcript; storage.mode(PC) <- "integer"
dds <- DESeq(DESeqDataSetFromMatrix(PC[, rownames(cd)], cd, ~ grp), quiet = TRUE)
keep136 <- rownames(readRDS("136_DE_canonical/dds_palm_species.rds"))

rc <- function(a, b) {
  r <- results(dds, contrast = c("grp", a, b), alpha = ALPHA)
  data.table(id = rownames(r), lfc = r$log2FoldChange, padj = r$padj)
}
classify <- function(k) {
  vf <- rc(k, "for"); vb <- rc(k, "bel")
  d <- merge(vf[, .(id, lfc_for = lfc, padj_for = padj)],
             vb[, .(id, lfc_bel = lfc, padj_bel = padj)], by = "id")
  d <- d[id %in% keep136 & !is.na(padj_for) & !is.na(padj_bel)]
  d[, `:=`(sf = padj_for < ALPHA, sb = padj_bel < ALPHA, uf = lfc_for > 0, ub = lfc_bel > 0)]
  d[, transgressive := (sf & sb & uf & ub) | (sf & sb & !uf & !ub)]
  d[, class := k]; d[]
}
D <- rbindlist(lapply(c("F1", "BC1"), classify))
obs <- D[, .(n_classified = .N, n_transgressive = sum(transgressive)), by = class]
obs[, pct := 100 * n_transgressive / n_classified]
print(obs)
stopifnot(obs[class == "F1", n_transgressive] == 993, obs[class == "BC1", n_transgressive] == 6141)
fwrite(obs, file.path(OUT, "observed.tsv"), sep = "\t")

## (1) is the BC1 proportion greater than the F1 proportion?
b <- obs[class == "BC1"]; f <- obs[class == "F1"]
tab <- matrix(c(b$n_transgressive, b$n_classified - b$n_transgressive,
                f$n_transgressive, f$n_classified - f$n_transgressive), 2, byrow = TRUE,
              dimnames = list(c("BC1", "F1"), c("transgressive", "not")))
ft <- fisher.test(tab, alternative = "greater")
print(tab); print(ft)
fwrite(data.table(test = "Fisher exact, one-sided (BC1 > F1)",
                  pct_BC1 = b$pct, pct_F1 = f$pct, odds_ratio = unname(ft$estimate),
                  ci_low = ft$conf.int[1], p = ft$p.value),
       file.path(OUT, "bc1_vs_f1.tsv"), sep = "\t")

## (2) per tree, transcripts outside the range of all 19 parental libraries
par <- c(par_f, par_b)
SC <- list("normalised counts" = counts(dds, normalized = TRUE),
           "VST" = assay(vst(dds, blind = TRUE)))
pt <- rbindlist(lapply(names(SC), function(s) {
  X <- SC[[s]]
  rbindlist(lapply(c(F1s, BC1s), function(tr) {
    k   <- if (tr %in% F1s) "F1" else "BC1"
    ids <- D[class == k, id]
    hi  <- rowMaxs(X[ids, par, drop = FALSE]); lo <- rowMins(X[ids, par, drop = FALSE])
    x   <- X[ids, tr]
    data.table(scale = s, tree = tr, class = k, n_transcripts = length(ids),
               n_above = sum(x > hi), n_below = sum(x < lo))
  }))
}))
pt[, n_outside := n_above + n_below][, pct_outside := 100 * n_outside / n_transcripts]
print(pt)
fwrite(pt, file.path(OUT, "per_tree_outside_parental_range.tsv"), sep = "\t")


# ==============================================================================
# 52b_transgressive_bootstrap.R
# (HPC: 358_h3b_bootstrap.R)
# ==============================================================================
# Bootstrap over individuals: libraries resampled with replacement within each
# of the four groups (13 for, 6 bel, 3 F1, 3 BC1), the step-52 DESeq2 model
# refitted and transcripts reclassified. 1,000 replicates, run as a 50-job PBS
# array (#PBS -J 1-50), 20 replicates per job; the job index is read from
# PBS_ARRAY_INDEX. Writes one boot_NN.tsv per job.

suppressMessages({ library(data.table); library(DESeq2) })
OUT <- "358_h3b_bootstrap"; dir.create(OUT, showWarnings = FALSE)
ALPHA <- 0.05; B <- 1000; NJOB <- 50
job  <- as.integer(Sys.getenv("PBS_ARRAY_INDEX"))
reps <- seq(job, B, by = NJOB)

md <- fread("sample_metadata.tsv")
g  <- fread("292_rna_genotypes/rna_genotypes.tsv")
EXCL  <- c("Sample_22", "Sample_30", "Sample_24", "Sample_29")
par_f <- md[flag == "ok" & group %in% c("for_vol", "for_cal"), sample]
par_b <- md[flag == "ok" & group == "bel_vol", sample]
F1s   <- g[class == "F1" & !sample %in% EXCL, sample]
BC1s  <- g[class == "F2 / BC1" & !sample %in% EXCL, sample]
stopifnot(length(par_f) == 13, length(par_b) == 6, length(F1s) == 3, length(BC1s) == 3)
grp_of <- list("for" = par_f, bel = par_b, F1 = F1s, BC1 = BC1s)

hp <- fread("22_host_counts/host_transcript_counts.tsv", colClasses = list(character = "transcript"))
PC <- as.matrix(hp[, -1]); rownames(PC) <- hp$transcript; storage.mode(PC) <- "integer"
keep136 <- rownames(readRDS("136_DE_canonical/dds_palm_species.rds"))

rc <- function(dds, a, b) {
  r <- results(dds, contrast = c("grp", a, b), alpha = ALPHA)
  data.table(id = rownames(r), lfc = r$log2FoldChange, padj = r$padj)
}
classify <- function(dds, k) {
  vf <- rc(dds, k, "for"); vb <- rc(dds, k, "bel")
  d <- merge(vf[, .(id, lfc_for = lfc, padj_for = padj)],
             vb[, .(id, lfc_bel = lfc, padj_bel = padj)], by = "id")
  d <- d[id %in% keep136 & !is.na(padj_for) & !is.na(padj_bel)]
  d[, `:=`(sf = padj_for < ALPHA, sb = padj_bel < ALPHA, uf = lfc_for > 0, ub = lfc_bel > 0)]
  up <- d[sf & sb & uf & ub, .N]; down <- d[sf & sb & !uf & !ub, .N]
  data.table(class = k, n_classified = nrow(d), n_up = up, n_down = down,
             n_transgressive = up + down, pct = 100 * (up + down) / nrow(d))
}

res <- rbindlist(lapply(reps, function(r) {
  set.seed(358000 + r)
  draw <- lapply(grp_of, function(s) sample(s, length(s), replace = TRUE))
  lib  <- unlist(draw, use.names = FALSE)
  cd <- data.frame(row.names = paste0(lib, "_b", seq_along(lib)),
                   grp = factor(rep(names(grp_of), lengths(draw)), levels = c("for", "bel", "F1", "BC1")))
  M <- PC[, lib]; colnames(M) <- rownames(cd)
  dds <- DESeq(DESeqDataSetFromMatrix(M, cd, ~ grp), quiet = TRUE)
  out <- rbindlist(lapply(c("F1", "BC1"), function(k) classify(dds, k)))
  out[, `:=`(rep = r, libraries = paste(lib, collapse = ","))]
  cat("replicate", r, "done\n")
  out
}))
fwrite(res, file.path(OUT, sprintf("boot_%02d.tsv", job)), sep = "\t")


# ==============================================================================
# 52c_bootstrap_summary.R
# (HPC: 360_h3b_bootstrap_summary.R)
# ==============================================================================
# Distribution of the proportion of transgressive transcripts across the 1,000
# bootstrap replicates (52b), with the observed values (52a). 95% intervals:
# 24.4-34.7% (BC1), 4.5-19.7% (F1).

suppressMessages({ library(data.table); library(ggplot2) })
OUT <- "360_h3b_bootstrap_summary"; dir.create(OUT, showWarnings = FALSE)
R <- rbindlist(lapply(list.files("358_h3b_bootstrap", "^boot_.*\\.tsv$", full.names = TRUE), fread))
cat("replicates:", uniqueN(R$rep), "\n"); stopifnot(uniqueN(R$rep) == 1000)
obs <- fread("359_h3b_roger_tests/observed.tsv")
S <- R[, .(replicates = .N, median = median(pct), mean = mean(pct),
           q2.5 = quantile(pct, 0.025), q97.5 = quantile(pct, 0.975),
           min = min(pct), max = max(pct)), by = class]
S <- merge(S, obs[, .(class, observed = pct)], by = "class")
print(S)
fwrite(S, file.path(OUT, "bootstrap_summary.tsv"), sep = "\t")
fwrite(R, file.path(OUT, "bootstrap_replicates.tsv"), sep = "\t")
R[, class := factor(class, c("F1", "BC1"))]; obs[, class := factor(class, c("F1", "BC1"))]
p <- ggplot(R, aes(pct, fill = class)) +
  geom_histogram(bins = 60, alpha = 0.7, position = "identity") +
  geom_vline(data = obs, aes(xintercept = pct, colour = class), linetype = "dashed", linewidth = 0.5) +
  scale_fill_manual(values = c(F1 = "#d46a9f", BC1 = "#8a63a8"), labels = c(F1 = "F1 hybrids", BC1 = "Backcrosses"), name = NULL) +
  scale_colour_manual(values = c(F1 = "#d46a9f", BC1 = "#8a63a8"), guide = "none") +
  labs(x = "Transgressive transcripts (%)", y = "Bootstrap replicates") +
  theme_classic(base_size = 9) + theme(legend.position = "top")
ggsave(file.path(OUT, "bootstrap_transgressive.pdf"), p, width = 4.5, height = 3.2, device = pdf)


# ==============================================================================
# 52d_transgressive_permutation.R
# (HPC: 361_h3b_label_permutation.R)
# ==============================================================================
# Randomisation test: the 25 libraries shuffled among the four groups, keeping
# group sizes (13, 6, 3, 3), the step-52 DESeq2 model refitted and the permuted
# F1 and BC1 classes reclassified. 1,000 permutations, run as a 50-job PBS
# array (#PBS -J 1-50), 20 per job; the job index is read from PBS_ARRAY_INDEX.

suppressMessages({ library(data.table); library(DESeq2) })
OUT <- "361_h3b_label_permutation"; dir.create(OUT, showWarnings = FALSE)
ALPHA <- 0.05; NPERM <- 1000; NJOB <- 50
job   <- as.integer(Sys.getenv("PBS_ARRAY_INDEX"))
perms <- seq(job, NPERM, by = NJOB)

md <- fread("sample_metadata.tsv")
g  <- fread("292_rna_genotypes/rna_genotypes.tsv")
EXCL  <- c("Sample_22", "Sample_30", "Sample_24", "Sample_29")
par_f <- md[flag == "ok" & group %in% c("for_vol", "for_cal"), sample]
par_b <- md[flag == "ok" & group == "bel_vol", sample]
F1s   <- g[class == "F1" & !sample %in% EXCL, sample]
BC1s  <- g[class == "F2 / BC1" & !sample %in% EXCL, sample]
stopifnot(length(par_f) == 13, length(par_b) == 6, length(F1s) == 3, length(BC1s) == 3)
libs <- c(par_f, par_b, F1s, BC1s)
labs <- rep(c("for", "bel", "F1", "BC1"), c(13, 6, 3, 3))

hp <- fread("22_host_counts/host_transcript_counts.tsv", colClasses = list(character = "transcript"))
PC <- as.matrix(hp[, -1]); rownames(PC) <- hp$transcript; storage.mode(PC) <- "integer"
PC <- PC[, libs]
keep136 <- rownames(readRDS("136_DE_canonical/dds_palm_species.rds"))

rc <- function(dds, a, b) {
  r <- results(dds, contrast = c("grp", a, b), alpha = ALPHA)
  data.table(id = rownames(r), lfc = r$log2FoldChange, padj = r$padj)
}
classify <- function(dds, k) {
  vf <- rc(dds, k, "for"); vb <- rc(dds, k, "bel")
  d <- merge(vf[, .(id, lfc_for = lfc, padj_for = padj)],
             vb[, .(id, lfc_bel = lfc, padj_bel = padj)], by = "id")
  d <- d[id %in% keep136 & !is.na(padj_for) & !is.na(padj_bel)]
  d[, `:=`(sf = padj_for < ALPHA, sb = padj_bel < ALPHA, uf = lfc_for > 0, ub = lfc_bel > 0)]
  up <- d[sf & sb & uf & ub, .N]; down <- d[sf & sb & !uf & !ub, .N]
  data.table(class = k, n_classified = nrow(d), n_up = up, n_down = down,
             n_transgressive = up + down, pct = 100 * (up + down) / nrow(d))
}

res <- rbindlist(lapply(perms, function(p) {
  set.seed(361000 + p)
  lp <- sample(labs)
  cd <- data.frame(row.names = libs, grp = factor(lp, levels = c("for", "bel", "F1", "BC1")))
  dds <- DESeq(DESeqDataSetFromMatrix(PC, cd, ~ grp), quiet = TRUE)
  out <- rbindlist(lapply(c("F1", "BC1"), function(k) classify(dds, k)))
  out[, `:=`(perm = p, labels = paste(lp, collapse = ","))]
  cat("permutation", p, "done\n")
  out
}))
fwrite(res, file.path(OUT, sprintf("perm_%02d.tsv", job)), sep = "\t")


# ==============================================================================
# 52e_permutation_summary.R
# (HPC: 362_h3b_permutation_summary.R)
# ==============================================================================
# Permutation null for the proportion of transgressive transcripts (52d)
# against the observed values (52a). One-sided P = (k + 1) / (N + 1), k being
# the permutations at or above the observed proportion. Results: null median
# 0.02% in both classes; P = 0.007 (F1, k = 6) and P = 0.002 (BC1, k = 1).

suppressMessages({ library(data.table); library(ggplot2) })
OUT <- "362_h3b_permutation_summary"; dir.create(OUT, showWarnings = FALSE)
R <- rbindlist(lapply(list.files("361_h3b_label_permutation", "^perm_.*\\.tsv$", full.names = TRUE), fread))
cat("permutations:", uniqueN(R$perm), "\n"); stopifnot(uniqueN(R$perm) == 1000)
obs <- fread("359_h3b_roger_tests/observed.tsv")
S <- merge(R[, .(permutations = .N, median = median(pct), q2.5 = quantile(pct, 0.025),
                 q97.5 = quantile(pct, 0.975), max = max(pct)), by = class],
           obs[, .(class, observed = pct)], by = "class")
S[, k_at_or_above := sapply(seq_len(.N), function(i) R[class == S$class[i], sum(pct >= S$observed[i])])]
S[, p := (k_at_or_above + 1) / (permutations + 1)]
print(S)
fwrite(S, file.path(OUT, "permutation_summary.tsv"), sep = "\t")
fwrite(R, file.path(OUT, "permutation_replicates.tsv"), sep = "\t")
R[, class := factor(class, c("F1", "BC1"))]; obs[, class := factor(class, c("F1", "BC1"))]
p <- ggplot(R, aes(pct, fill = class)) +
  geom_histogram(bins = 60, alpha = 0.7, position = "identity") +
  geom_vline(data = obs, aes(xintercept = pct, colour = class), linetype = "dashed", linewidth = 0.5) +
  scale_fill_manual(values = c(F1 = "#d46a9f", BC1 = "#8a63a8"), labels = c(F1 = "F1 hybrids", BC1 = "Backcrosses"), name = NULL) +
  scale_colour_manual(values = c(F1 = "#d46a9f", BC1 = "#8a63a8"), guide = "none") +
  labs(x = "Transgressive transcripts (%)", y = "Permutations") +
  theme_classic(base_size = 9) + theme(legend.position = "top")
ggsave(file.path(OUT, "permutation_transgressive.pdf"), p, width = 4.5, height = 3.2, device = pdf)


# ==============================================================================
# 53_toolkit_hybrids.R
# (HPC: 319_toolkit_hybrids.R)
# ==============================================================================
# Figure not in the paper (Supplementary Fig. 8 is drawn in 52). The 27
# symbiosis-gene transcripts in F1 and backcross
# hybrids, ordered by pathway position (Delaux et al. 2013; Pimprikar & Gutjahr
# 2018): parent-species means (VST, 25 libraries) with the hybrid class mean,
# filled where the previous step calls the transcript transgressive.

suppressMessages({ library(data.table); library(matrixStats); library(DESeq2); library(ggplot2) })
OUT <- "319_toolkit_hybrids"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

STAGE <- list(
  perception    = c("SYMRK"),
  signalling    = c("CASTOR", "POLLUX", "NUP85", "NUP133", "NENA", "CCaMK", "CYCLOPS"),
  transcription = c("NSP1", "NSP2", "RAM1"),
  arbuscule     = c("VAPYRIN", "STR", "STR2", "PT4", "MtVapyrin", "MtPT4", "MtBCP1",
                    "MtGST1", "MtGlp1", "MtHa1", "MtScp1", "MtDxs2"))
STAGE_LEVELS <- c(names(STAGE), "other")
STAGE_LAB <- c(perception = "Perception", signalling = "Signalling",
               transcription = "Transcription\nfactors",
               arbuscule = "Arbuscule\ndevelopment\nand function", other = "Other")
stage_of <- function(g) { for (k in names(STAGE)) if (g %in% STAGE[[k]]) return(k); "other" }

## ---- samples ----------------------------------------------------------
md <- fread("sample_metadata.tsv")
g  <- fread("292_rna_genotypes/rna_genotypes.tsv")
pf <- md[flag == "ok" & group %in% c("for_vol", "for_cal"), sample]
pb <- md[flag == "ok" & group == "bel_vol", sample]
par <- c(pf, pb)
EXCL <- c("Sample_22", "Sample_30", "Sample_24", "Sample_29")
hyb <- g[class %in% c("F1", "F2 / BC1") & !sample %in% EXCL,
         .(sample, class = fifelse(class == "F1", "F1", "BC1"))]
F1s <- hyb[class == "F1", sample]; BC1s <- hyb[class == "BC1", sample]
say("Parents: %d (%d forsteriana, %d belmoreana); F1: %s; BC1: %s",
    length(par), length(pf), length(pb), paste(F1s, collapse = ", "), paste(BC1s, collapse = ", "))
if (length(par) != 19) stop("Expected 19 parent libraries, found ", length(par))
if (length(F1s) != 3 || length(BC1s) != 3) stop("Expected 3 F1 and 3 BC1")

## ---- toolkit ----------------------------------------------------------
tk <- rbindlist(list(
  fread("275_delaux_figure/A_toolkit_orthologs.tsv", colClasses = list(character = "palm"))[, .(gene, palm, set = "Delaux")],
  fread("274_toolkit_figure/A_toolkit_orthologs.tsv", colClasses = list(character = "palm"))[, .(gene, palm, set = "Mateus")]))
tk <- tk[!duplicated(palm)]                       # PT4 is in both; keep one row
tk[, stage := factor(vapply(gene, stage_of, character(1)), levels = STAGE_LEVELS)]
if (tk[stage == "other", .N] > 0)
  say("Toolkit genes not in the pathway lists (panel 'other'): %s",
      paste(sort(unique(tk[stage == "other", gene])), collapse = ", "))

## ---- VST on parents + hybrids --------------------------------------------
hp <- fread("22_host_counts/host_transcript_counts.tsv", colClasses = list(character = "transcript"))
PC <- as.matrix(hp[, -1]); rownames(PC) <- hp$transcript; storage.mode(PC) <- "integer"
keep <- intersect(c(par, hyb$sample), colnames(PC))
if (length(keep) != 25) stop("Expected 25 libraries in the count matrix, found ", length(keep))
d <- DESeqDataSetFromMatrix(PC[, keep], data.frame(row.names = keep, x = factor(rep("a", length(keep)))), ~ 1)
V <- assay(varianceStabilizingTransformation(estimateSizeFactors(d), blind = TRUE))

## same transcript set as H2a: transcripts in the canonical species DESeq2 object
keep136 <- rownames(readRDS("136_DE_canonical/dds_palm_species.rds"))
say("Toolkit transcripts not in the 136 object (dropped, as in H2a): %s",
    paste(tk[!palm %in% keep136, sprintf("%s %s", gene, palm)], collapse = ", "))
tk <- tk[palm %in% rownames(V) & palm %in% keep136]
tk[, label := if (.N > 1) sprintf("%s-%d", gene, seq_len(.N)) else gene, by = gene]
tk <- tk[order(stage, gene, palm)]
tk[, label := make.unique(label)]
tk[, label := factor(label, levels = rev(label))]
say("%d toolkit transcripts, %d genes", nrow(tk), uniqueN(tk$gene))

## ---- toolkit tables -------------------------------------------------------
Vt <- V[tk$palm, keep, drop = FALSE]
long <- data.table(palm   = rep(rownames(Vt), times = ncol(Vt)),
                   sample = rep(colnames(Vt), each = nrow(Vt)),
                   vst    = as.vector(Vt))
long <- merge(long, tk[, .(palm, gene, stage, label)], by = "palm")
cls_dt <- rbindlist(list(data.table(sample = pf, cls = "H. forsteriana"),
                         data.table(sample = pb, cls = "H. belmoreana"),
                         hyb[, .(sample, cls = class)]))
long <- merge(long, cls_dt, by = "sample")
fwrite(long[order(label, cls, sample)], file.path(OUT, "per_library.tsv"), sep = "\t")

## ---- figure: DESeq2 calls from the palm inheritance step -----------------------
dq <- fread("329_h3b_inheritance/per_transcript.tsv", colClasses = list(character = "id"))
dq <- dq[toolkit == TRUE, .(palm = id, cls = class, inheritance)]
pm <- data.table(palm = rownames(V), mF = rowMeans(V[, pf]), mB = rowMeans(V[, pb]))[palm %in% tk$palm]
pm <- merge(pm, tk[, .(palm, stage, label)], by = "palm")
hm2 <- rbindlist(lapply(c("F1", "BC1"), function(k) {
  cols <- if (k == "F1") F1s else BC1s
  data.table(palm = rownames(V), cls = k, mean = rowMeans(V[, cols]))[palm %in% tk$palm]
}))
hm2 <- merge(hm2, pm, by = "palm")
hm2 <- merge(hm2, dq, by = c("palm", "cls"), all.x = TRUE)
hm2[is.na(inheritance), inheritance := "not testable"]
hm2[, transgressive := inheritance %in% c("transgressive up", "transgressive down")]
hm2[, key := factor(fifelse(transgressive, paste(cls, "transgressive"), "not transgressive"),
                    levels = c("F1 transgressive", "BC1 transgressive", "not transgressive"))]
hm2[, cls := factor(cls, levels = c("F1", "BC1"))]
hm2[, label := factor(label, levels = levels(tk$label))]
fwrite(hm2[order(cls, label)], file.path(OUT, "hybrid_means_deseq.tsv"), sep = "\t")
cat("\nTransgressive (DESeq2, 329) by class:\n"); print(hm2[, .(n = .N, transgressive = sum(transgressive)), by = cls])

par_pts <- rbind(pm[, .(palm, stage, label, value = mF, who = "H. forsteriana mean")],
                 pm[, .(palm, stage, label, value = mB, who = "H. belmoreana mean")])
par_pts <- rbind(copy(par_pts)[, cls := "F1"], copy(par_pts)[, cls := "BC1"])
par_pts[, cls := factor(cls, levels = c("F1", "BC1"))]
par_pts[, label := factor(label, levels = levels(tk$label))]
bar <- rbind(copy(pm)[, cls := "F1"], copy(pm)[, cls := "BC1"])
bar[, `:=`(lo = pmin(mF, mB), hi = pmax(mF, mB))]
bar[, cls := factor(cls, levels = c("F1", "BC1"))]
bar[, label := factor(label, levels = levels(tk$label))]
hm2[, outline := as.character(cls)]

p <- ggplot() +
  geom_linerange(data = bar, aes(y = label, xmin = lo, xmax = hi), colour = "grey82", linewidth = 4.5) +
  geom_point(data = par_pts, aes(x = value, y = label, colour = who), shape = 124, size = 3.2) +
  geom_point(data = hm2, aes(x = mean, y = label, fill = key, colour = outline),
             shape = 23, size = 3.2, stroke = 0.9) +
  facet_grid(stage ~ cls, scales = "free_y", space = "free_y", switch = "y",
             labeller = labeller(stage = STAGE_LAB, cls = c(F1 = "F1", BC1 = "Backcross"))) +
  scale_fill_manual(values = c(`F1 transgressive` = "#1B9E77", `BC1 transgressive` = "#7570B3",
                               `not transgressive` = "white"),
                    labels = c(`F1 transgressive` = "F1, transgressive",
                               `BC1 transgressive` = "Backcross, transgressive",
                               `not transgressive` = "Not transgressive"), name = NULL, drop = FALSE) +
  scale_colour_manual(values = c(`H. forsteriana mean` = "#0F7BA2", `H. belmoreana mean` = "#8C2155",
                                 F1 = "#1B9E77", BC1 = "#7570B3"),
                      breaks = c("H. forsteriana mean", "H. belmoreana mean"),
                      labels = c(expression(italic("H. forsteriana") ~ "mean"),
                                 expression(italic("H. belmoreana") ~ "mean")), name = NULL) +
  labs(x = "Expression (VST)", y = NULL,
       caption = paste("Grey bar: between the means of the two parent species. Diamond: hybrid class mean,",
                       "filled where DESeq2 finds the hybrid class significantly different\nfrom both parent species",
                       "in the same direction (BH-adjusted P < 0.05).")) +
  theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.placement = "outside",
        strip.text.x = element_text(size = 10, face = "bold"),
        strip.text.y.left = element_text(size = 8.5, face = "bold", angle = 0, hjust = 1,
                                         margin = margin(r = 6)),
        axis.text = element_text(colour = "black"), axis.text.y = element_text(size = 8),
        legend.position = "bottom",
        plot.caption = element_text(size = 7.5, colour = "grey30", hjust = 0),
        panel.spacing.x = unit(1.2, "lines"), panel.spacing.y = unit(0.7, "lines")) +
  guides(fill = guide_legend(order = 1, nrow = 1, override.aes = list(shape = 23, size = 3.2, colour = "grey30")),
         colour = guide_legend(order = 2, nrow = 1, override.aes = list(shape = 124, size = 4)))
ggsave(file.path(OUT, "A_toolkit_hybrids_deseq.pdf"), p,
       width = 8.5, height = 2.4 + 0.2 * nrow(tk), device = pdf)
say(""); say("Wrote %s/A_toolkit_hybrids_deseq.pdf", OUT)


# ==============================================================================
# 54_amf_inheritance.R
# (HPC: 330_h3b_amf_outside_parents.R)
# ==============================================================================
# H3b, AMF. The 176 correlated AMF accessions in hybrids, tested as for the
# palm in the four-group model (poscounts size factors). Compared with the other
# accessions passing the same selection filter (more than 25 reads in all 13
# H. forsteriana libraries) and with all other testable accessions.
# Supplementary Fig. 9c,d.

suppressMessages({ library(data.table); library(DESeq2); library(ggplot2) })
OUT <- "330_h3b_amf_outside_parents"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
ALPHA <- 0.05

## ---- samples -------------------------------------------------------------------
md <- fread("sample_metadata.tsv")
g  <- fread("292_rna_genotypes/rna_genotypes.tsv")
EXCL  <- c("Sample_22", "Sample_30", "Sample_24", "Sample_29")
par_f <- md[flag == "ok" & group %in% c("for_vol", "for_cal"), sample]
par_b <- md[flag == "ok" & group == "bel_vol", sample]
F1s   <- g[class == "F1" & !sample %in% EXCL, sample]
BC1s  <- g[class == "F2 / BC1" & !sample %in% EXCL, sample]
stopifnot(length(par_f) == 13, length(par_b) == 6, length(F1s) == 3, length(BC1s) == 3)
cd <- data.frame(row.names = c(par_f, par_b, F1s, BC1s),
                 grp = factor(rep(c("for", "bel", "F1", "BC1"), c(13, 6, 3, 3)),
                              levels = c("for", "bel", "F1", "BC1")))

## ---- AMF counts, as in the canonical DE ---------------------------------------------
am <- as.matrix(fread("09_count_matrix/amf_count_matrix.tsv"), rownames = 1)
miss <- setdiff(rownames(cd), colnames(am))
if (length(miss)) stop("Not in 09 AMF matrix: ", paste(miss, collapse = ", "))
am <- am[, rownames(cd)]
storage.mode(am) <- "integer"
am <- am[rowSums(am) > 0, ]
sub <- fread("200_nested_subset/subset_across_groups.tsv", colClasses = list(character = c("palm", "amf")))
coupled <- unique(sub$amf)
say("Coupled accessions: %d; present in the 09 matrix: %d", length(coupled), sum(coupled %in% rownames(am)))
## the coupled-set selection filter: > 25 reads in all 13 H. forsteriana libraries
## use the H2c accession set verbatim, so H2 and H3 test the same accessions
filt <- rownames(readRDS("197_matrices_t25/matrices_soil_pooled.rds")$amf_acc)
say("Accessions passing the selection filter: %d (coupled among them: %d)",
    length(filt), sum(coupled %in% filt))

dds <- DESeqDataSetFromMatrix(am, cd, ~ grp)
dds <- estimateSizeFactors(dds, type = "poscounts")
dds <- DESeq(dds, quiet = TRUE)
rc <- function(a, b) {
  r <- results(dds, contrast = c("grp", a, b), alpha = ALPHA)
  data.table(id = rownames(r), lfc = r$log2FoldChange, padj = r$padj, baseMean = r$baseMean)
}

## ---- classify ------------------------------------------------------------------------
classify <- function(k) {
  vf <- rc(k, "for"); vb <- rc(k, "bel")
  d <- merge(vf[, .(id, lfc_for = lfc, padj_for = padj, baseMean)],
             vb[, .(id, lfc_bel = lfc, padj_bel = padj)], by = "id")
  d <- d[!is.na(padj_for) & !is.na(padj_bel)]
  d[, `:=`(sf = padj_for < ALPHA, sb = padj_bel < ALPHA, uf = lfc_for > 0, ub = lfc_bel > 0)]
  d[, pattern := fcase(sf & sb & uf & ub,   "above both parents",
                       sf & sb & !uf & !ub, "below both parents",
                       sf & sb,             "intermediate",
                       !sf & sb,            "forsteriana-like",
                       sf & !sb,            "belmoreana-like",
                       default =            "no difference")]
  d[, outside := pattern %in% c("above both parents", "below both parents")]
  d[, class := k]
  d[]
}
D <- rbindlist(lapply(c("F1", "BC1"), classify))
D[, coupled := id %in% coupled]
D[, passes_filter := id %in% filt]
fwrite(D[, .(class, id, baseMean, lfc_for, padj_for, lfc_bel, padj_bel, pattern, coupled, passes_filter)],
       file.path(OUT, "per_accession.tsv"), sep = "\t")
say("Testable accessions: F1 %d, BC1 %d; coupled testable: F1 %d, BC1 %d",
    D[class == "F1", .N], D[class == "BC1", .N],
    D[class == "F1" & coupled == TRUE, .N], D[class == "BC1" & coupled == TRUE, .N])

LEV <- c("above both parents", "below both parents", "intermediate", "forsteriana-like",
         "belmoreana-like", "no difference")
cnt <- rbindlist(list(
  D[coupled == TRUE, .N, by = .(class, pattern)][, set := "coupled"],
  D[passes_filter == TRUE & coupled == FALSE, .N, by = .(class, pattern)][, set := "other, same filter"],
  D[coupled == FALSE, .N, by = .(class, pattern)][, set := "all other"]))
cnt[, pct := 100 * N / sum(N), by = .(class, set)]
cnt[, pattern := factor(pattern, levels = LEV)]
setorder(cnt, class, set, pattern)
fwrite(cnt, file.path(OUT, "pattern_counts.tsv"), sep = "\t")

## ---- over-representation ---------------------------------------------------------------
ora <- function(k, bg_filter, bg_name) {
  d <- D[class == k]
  d <- d[d$coupled | bg_filter(d)]
  inset <- d$coupled
  tab <- table(factor(inset, c(TRUE, FALSE)), factor(d$outside, c(TRUE, FALSE)))
  ft <- fisher.test(tab)
  br <- unique(quantile(log1p(d$baseMean), 0:10 / 10))
  dec <- cut(log1p(d$baseMean), br, include.lowest = TRUE)
  p_cmh <- tryCatch(mantelhaen.test(factor(inset), factor(d$outside), dec)$p.value,
                    error = function(e) NA_real_)
  data.table(class = k, background = bg_name,
             n_set = sum(inset), set_outside = tab[1, 1],
             set_above = d[inset & pattern == "above both parents", .N],
             set_below = d[inset & pattern == "below both parents", .N],
             pct_set = 100 * tab[1, 1] / sum(inset),
             n_background = sum(!inset), background_outside = tab[2, 1],
             pct_background = 100 * tab[2, 1] / sum(!inset),
             odds_ratio = unname(ft$estimate), p_fisher = ft$p.value, p_cmh_expression = p_cmh)
}
TESTS <- rbindlist(lapply(c("F1", "BC1"), function(k) rbindlist(list(
  ora(k, function(x) x$passes_filter & !x$coupled, "other, same filter"),
  ora(k, function(x) !x$coupled, "all other")))))
fwrite(TESTS, file.path(OUT, "over_representation.tsv"), sep = "\t")
say(""); say("=== coupled AMF accessions outside both parents: set vs background ===")
print(TESTS[, .(class, background, n_set, set_outside, set_above, set_below,
                pct_set = round(pct_set, 1), pct_background = round(pct_background, 1),
                odds_ratio = round(odds_ratio, 2), p_fisher = signif(p_fisher, 2),
                p_cmh_expression = signif(p_cmh_expression, 2))])

## ---- figure ------------------------------------------------------------------------------
LIM <- 11
sq <- function(x) pmax(pmin(x, LIM), -LIM)
bg <- D[, .(class, x = sq(lfc_for), y = sq(lfc_bel))]
hl <- copy(D[coupled == TRUE])[, `:=`(x = sq(lfc_for), y = sq(lfc_bel))]
hl[, fillc := factor(fcase(pattern == "above both parents", "up",
                           pattern == "below both parents", "down", default = "not"),
                     levels = c("up", "down", "not"))]
hl <- hl[order(-as.integer(fillc))]
an <- copy(TESTS[background == "other, same filter"])
an[, label := sprintf("Outside both parents: %d of %d (%.1f%%)\nOther accessions, same filter: %.1f%%\nFisher P = %s",
                      set_outside, n_set, pct_set, pct_background,
                      formatC(p_fisher, digits = 2, format = "g"))]
for (x in list(bg, hl, an)) x[, class := factor(class, levels = c("F1", "BC1"))]

p <- ggplot(bg, aes(x, y)) +
  geom_point(colour = "grey82", size = 0.25, alpha = 0.4, stroke = 0) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey55", linewidth = 0.3) +
  geom_point(data = hl, aes(fill = fillc), shape = 21, size = 2, colour = "grey15", stroke = 0.3) +
  geom_text(data = an, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.04, vjust = 1.15, size = 2.6, lineheight = 0.95, colour = "grey15") +
  facet_grid(. ~ class, labeller = labeller(class = c(F1 = "F1", BC1 = "Backcross"))) +
  coord_fixed(xlim = c(-LIM, LIM), ylim = c(-LIM, LIM)) +
  scale_fill_manual(values = c(up = "#B2182B", down = "#E69F00", not = "white"),
                    labels = c(up = "Significantly above both parents",
                               down = "Significantly below both parents",
                               not = "Not outside both parents"), name = NULL, drop = FALSE) +
  labs(x = expression(log[2] ~ "fold change, hybrid vs" ~ italic("H. forsteriana")),
       y = expression(log[2] ~ "fold change, hybrid vs" ~ italic("H. belmoreana")),
       caption = paste("Points: the 176 AMF accessions coupled to palm expression. Grey: all AMF accessions tested.",
                       "\nDESeq2 (poscounts size factors, as for H2b); outside both parents: hybrid class differs",
                       "from both parent species in the same direction (BH-adjusted P < 0.05).")) +
  theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.text.x = element_text(size = 10, face = "bold"),
        axis.text = element_text(colour = "black"), legend.position = "bottom",
        plot.caption = element_text(size = 7.5, colour = "grey30", hjust = 0)) +
  guides(fill = guide_legend(override.aes = list(size = 3)))
ggsave(file.path(OUT, "A_amf_coupled.pdf"), p, width = 9.5, height = 5.6, device = pdf)
say(""); say("Wrote %s/", OUT)


# ==============================================================================
# 55_pca_with_hybrids.R
# (HPC: 293_pca_two_versions.R)
# ==============================================================================
# Not in the paper. Palm and AMF ordinations of the 19 parents and the six
# hybrids together, as in the parental ordinations: palm, every transcript that
# varies after VST (26,610); AMF, union accessions that vary after CLR (8,060).

suppressMessages({ library(data.table); library(matrixStats); library(DESeq2); library(ggplot2); library(patchwork) })
OUT <- "293_pca_two_versions"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

md <- fread("sample_metadata.tsv")
g  <- fread("292_rna_genotypes/rna_genotypes.tsv")
s  <- merge(md[, .(sample, group, flag)], g[, .(sample, hybrid_index, heterozygosity, class)],
            by = "sample", all.x = TRUE)
s[, cls := fifelse(group == "for_vol", "H. forsteriana, volcanic",
          fifelse(group == "for_cal", "H. forsteriana, calcarenite",
          fifelse(group == "bel_vol", "H. belmoreana, volcanic",
          fifelse(is.na(class) | class == "no calls", "hybrid, no genotype",
          fifelse(class == "F2 / BC1", "BC1", class)))))]
EXCL <- c("Sample_22", "Sample_30", "Sample_24", "Sample_29")
s[, excluded := sample %in% EXCL]
CLS <- c("H. forsteriana, volcanic", "H. forsteriana, calcarenite", "H. belmoreana, volcanic",
         "F1", "BC1", "genotypes as H. forsteriana", "hybrid, no genotype")
COL <- c(`H. forsteriana, volcanic` = "#0F7BA2", `H. forsteriana, calcarenite` = "#E8A33D",
         `H. belmoreana, volcanic` = "#8C2155", F1 = "#1B9E77", `BC1` = "#7570B3",
         `genotypes as H. forsteriana` = "grey55", `hybrid, no genotype` = "grey85")
SHP <- setNames(c(21, 21, 21, 24, 24, 24, 24), CLS)   # parents circles, hybrids triangles

hp <- fread("22_host_counts/host_transcript_counts.tsv", colClasses = list(character = "transcript"))
PC <- as.matrix(hp[, -1]); rownames(PC) <- hp$transcript; storage.mode(PC) <- "integer"
AM <- readRDS("172_inputs/inputs.rds")$amf
u  <- readLines("204_union_t25/union_accessions.txt")

pca_pair <- function(libs, tag) {
  kp <- intersect(libs, colnames(PC)); ka <- intersect(libs, colnames(AM))
  d <- DESeqDataSetFromMatrix(PC[, kp], data.frame(row.names = kp, x = factor(rep("a", length(kp)))), ~ 1)
  V <- assay(varianceStabilizingTransformation(estimateSizeFactors(d), blind = TRUE)); V <- V[rowSds(V) > 0, ]
  pp <- prcomp(t(V)); vp <- 100 * pp$sdev^2 / sum(pp$sdev^2)
  A <- AM[intersect(u, rownames(AM)), ka]; L <- log(A + 0.5); C <- sweep(L, 2, colMeans(L), "-"); C <- C[rowSds(C) > 0, ]
  pa <- prcomp(t(C)); va <- 100 * pa$sdev^2 / sum(pa$sdev^2)
  pl <- rbindlist(list(
    data.table(sample = rownames(pp$x), PC1 = pp$x[, 1], PC2 = pp$x[, 2], side = "palm"),
    data.table(sample = rownames(pa$x), PC1 = pa$x[, 1], PC2 = pa$x[, 2], side = "amf")))
  pl <- merge(pl, s, by = "sample")
  pl[, cls := factor(cls, levels = CLS)]
  ve <- data.table(side = c("palm", "amf"), n_features = c(nrow(V), nrow(C)),
                   pc1_pct = c(vp[1], va[1]), pc2_pct = c(vp[2], va[2]))
  fwrite(pl, file.path(OUT, sprintf("%s_coords.tsv", tag)), sep = "\t")
  fwrite(ve, file.path(OUT, sprintf("%s_variance.tsv", tag)), sep = "\t")
  say("%s: palm %d, AMF %d", tag, length(kp), length(ka))

  present <- CLS[CLS %in% as.character(pl$cls)]
  one <- function(sd, title, tg) {
    dd <- pl[side == sd]; v <- ve[side == sd]
    ggplot(dd, aes(PC1, PC2)) +
      geom_hline(yintercept = 0, colour = "grey90", linewidth = 0.3) +
      geom_vline(xintercept = 0, colour = "grey90", linewidth = 0.3) +
      geom_point(aes(fill = cls, shape = cls), size = 3, colour = "grey20", stroke = 0.35) +
      geom_text(data = dd[group == "hybrid"], aes(label = sub("^Sample_", "", sample)),
                size = 2.2, colour = "grey30", hjust = -0.6) +
      scale_fill_manual(values = COL, name = NULL, limits = present) +
      scale_shape_manual(values = SHP, name = NULL, limits = present) +
      labs(title = title, tag = tg,
           x = sprintf("PC1 (%.0f%%)", v$pc1_pct), y = sprintf("PC2 (%.0f%%)", v$pc2_pct)) +
      theme_classic(base_size = 10) +
      theme(legend.text = element_text(size = 8),
            plot.title  = element_text(size = 9),
            plot.tag    = element_text(size = 11, face = "bold")) +
      guides(fill = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
  }
  p <- wrap_plots(
    one("palm", sprintf("Palm, %s transcripts", format(nrow(V), big.mark = ",")), "a"),
    one("amf",  sprintf("AMF, %s accessions",   format(nrow(C), big.mark = ",")), "b"),
    guide_area(),
    design = "AB\nCC", heights = c(1, 0.2), guides = "collect")
  ggsave(file.path(OUT, sprintf("%s.pdf", tag)), p, width = 9.5, height = 5.4, device = pdf)
}

all_libs <- s[flag == "ok" | group == "hybrid", sample]
pca_pair(setdiff(all_libs, EXCL), "B_parents_and_included_hybrids")
say(""); say("Wrote %s/", OUT)


################################################################################
# LIBRARY TABLE
################################################################################


# ==============================================================================
# 56_palm_counts_all_libraries.R
# (HPC: 316_rebuild_host_counts.R)
# ==============================================================================
# Palm transcript counts for all 30 libraries, imported from the Salmon output
# (Stage 2, step 11) with tximport exactly as in Stage 2, step 12, but without
# excluding the three host-mapping failures, so that every library can be
# described in the library table (57). Not used by any analysis.

suppressMessages({ library(data.table); library(tximport) })
OUT <- "316_host_counts_rebuilt"; dir.create(OUT, showWarnings = FALSE)
say <- function(...) cat(sprintf(...), "\n", sep = "")

samples <- list.dirs("17_salmon_quant", recursive = FALSE, full.names = FALSE)
samples <- samples[order(as.integer(sub("^Sample_", "", samples)))]
files <- file.path("17_salmon_quant", samples, "quant.sf")
names(files) <- samples
say("Salmon directories: %d; quant.sf present: %d", length(files), sum(file.exists(files)))
files <- files[file.exists(files)]

txi <- tximport(files, type = "salmon", txOut = TRUE)
cnt <- data.table(transcript = rownames(txi$counts))
cnt <- cbind(cnt, as.data.table(round(txi$counts)))
tpm <- data.table(transcript = rownames(txi$abundance))
tpm <- cbind(tpm, as.data.table(txi$abundance))
fwrite(cnt, file.path(OUT, "host_transcript_counts.tsv"), sep = "\t")
fwrite(tpm, file.path(OUT, "host_transcript_tpm.tsv"), sep = "\t")
saveRDS(txi, file.path(OUT, "host_txi.rds"))
say("palm counts, all libraries: %d transcripts x %d samples", nrow(cnt), ncol(cnt) - 1)
say("Wrote %s/", OUT)


# ==============================================================================
# 57_library_table.R
# (HPC: 348_sample_table.R)
# ==============================================================================
# Supplementary Table 5: one row per library. Raw read pairs (counted at lane
# merging), reads entering STAR after trimming, palm reads (Salmon mapped and
# STAR uniquely mapped), palm transcripts detected (56), non-palm reads, reads
# assigned to AMF (one line per read in the AMF hit tables of Stage 1, step 07)
# and union AMF accessions detected (34). Prints the summaries quoted in the
# text for the 19 parents (median 261 million raw read pairs, range 191-350
# million; 17.9-46.7% uniquely mapped to the palm transcriptome).

suppressPackageStartupMessages({ library(data.table) })

OUT <- "348_sample_table"; dir.create(OUT, showWarnings = FALSE)

md  <- fread("sample_metadata.tsv")
# raw read pairs per library, counted at lane merging
raw <- fread("01_merged/raw_read_counts.tsv")
setnames(raw, c("sample", "total_reads"))
# reads assigned to AMF: one line per read in the step-07 AMF hit tables
amf_cache <- data.table(sample = md$sample)
amf_cache[, amf_hit_reads := vapply(sample, function(s) {
  f <- sprintf("07b_tx_decoy2_AMF_hits/%s.AMF.top_hits.with_taxid.tsv", s)
  if (!file.exists(f)) return(NA_real_)
  as.numeric(sub("\\s.*$", "", system(sprintf("wc -l < %s", shQuote(f)), intern = TRUE)))
}, numeric(1))]

grab <- function(path, pattern) {
  if (is.na(path) || !file.exists(path)) return(NA_real_)
  l <- grep(pattern, readLines(path, warn = FALSE), value = TRUE)[1]
  if (is.na(l)) return(NA_real_)
  as.numeric(gsub("[^0-9.]", "", sub(".*\\|\\s*", "", l)))
}

star <- rbindlist(lapply(md$sample, function(s) {
  p <- sprintf("04_star_align_howea_transcriptome/%s/Log.final.out", s)
  data.table(sample = s,
             qc_reads   = grab(p, "Number of input reads"),
             star_uniq  = grab(p, "Uniquely mapped reads number"),
             star_multi = grab(p, "Number of reads mapped to multiple loci"))
}))

salmon <- rbindlist(lapply(md$sample, function(s) {
  p <- sprintf("17_salmon_quant/%s/aux_info/meta_info.json", s)
  if (!file.exists(p)) return(data.table(sample = s, howea_reads = NA_real_))
  j <- paste(readLines(p, warn = FALSE), collapse = " ")
  m <- regmatches(j, regexpr('"num_mapped":\\s*[0-9.]+', j))
  data.table(sample = s,
             howea_reads = if (!length(m)) NA_real_ else as.numeric(gsub("[^0-9.]", "", m)))
}))

cnt <- fread("316_host_counts_rebuilt/host_transcript_counts.tsv")
tx  <- data.table(sample = names(cnt)[-1],
                  howea_transcripts = sapply(cnt[, -1, with = FALSE], function(x) sum(x > 0)))

amf_mat <- readRDS("172_inputs/inputs.rds")$amf
u   <- intersect(readLines("204_union_t25/union_accessions.txt"), rownames(amf_mat))
acc <- data.table(sample = colnames(amf_mat),
                  amf_accessions = colSums(amf_mat[u, , drop = FALSE] > 0))
cat("union accessions:", length(u), "\n")

d <- Reduce(function(a, b) merge(a, b, by = "sample", all.x = TRUE, sort = FALSE),
            list(md[, .(sample, species, soil, group, flag)],
                 raw, star, salmon, tx, amf_cache, acc))

d[, pct_qc            := round(100 * qc_reads / total_reads, 1)]
d[, pct_howea         := round(100 * howea_reads / qc_reads, 1)]
d[, pct_howea_unique  := round(100 * star_uniq / qc_reads, 2)]
d[, nonhowea_reads    := qc_reads - star_uniq - star_multi]
d[, pct_amf_of_qc     := round(100 * amf_hit_reads / qc_reads, 1)]
d[, pct_amf_of_nonhowea := round(100 * amf_hit_reads / nonhowea_reads, 1)]

final <- d[, .(sample, species, soil, group, flag,
               total_reads, qc_reads, pct_qc,
               howea_reads, pct_howea,
               howea_unique = star_uniq, pct_howea_unique,
               howea_transcripts,
               nonhowea_reads,
               amf_reads = amf_hit_reads, pct_amf_of_qc,
               pct_amf_of_nonhowea, amf_accessions)]
final[, .ord := as.integer(sub("^Sample_", "", sample))]
setorder(final, .ord)
final[, .ord := NULL]
print(final)
fwrite(final, file.path(OUT, "TableSx_samples.tsv"), sep = "\t")

p <- final[flag == "ok" & species != "hybrid"]
cat("\n--- 19 parents ---\n")
cat(sprintf("total reads   median %.0fM  range %.0f-%.0fM\n",
            median(p$total_reads)/1e6, min(p$total_reads)/1e6, max(p$total_reads)/1e6))
cat(sprintf("%% surviving QC median %.1f  range %.1f-%.1f\n",
            median(p$pct_qc), min(p$pct_qc), max(p$pct_qc)))
cat(sprintf("%% Howea       median %.1f  range %.1f-%.1f\n",
            median(p$pct_howea), min(p$pct_howea), max(p$pct_howea)))
cat(sprintf("%% AMF of QC   median %.1f  range %.1f-%.1f\n",
            median(p$pct_amf_of_qc), min(p$pct_amf_of_qc), max(p$pct_amf_of_qc)))
cat(sprintf("accessions    range %d-%d\n", min(p$amf_accessions), max(p$amf_accessions)))
cat("\nWrote:", file.path(OUT, "TableSx_samples.tsv"), "\n")
