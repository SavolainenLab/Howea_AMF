#!/bin/bash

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
# SCRIPT 5: AMF FEATURE TABLE AND ANALYSIS WORKSPACE
#
# Description:
#   Turns the HPC outputs of Stages 2-4 into the analysis workspace
#   (LSUgated_setup.RData) loaded by every downstream analysis: applies the LSU
#   AMF filter, assigns MaarjAM virtual taxa (VTs; >= 97% identity over
#   >= 400 bp), clusters AMF ASVs without a VT into local virtual taxa (LVTs;
#   97%, V4-V5 span), sums ASVs into VT/LVT features (134), builds the
#   feature-level LSU tree, applies a 100-read sample floor, splits
#   Sclerocystaceae/Kamienskiaceae by genus, and removes one artefact sample.
#   Final workspace: 8,645 AMF ASVs and 134 features x 513 samples.
#
#   Steps alternate between R on a local machine (run from the project folder,
#   with data/ and results/) and the HPC ($HOME/WP1/analysis);
#   R steps are given as Rscript blocks. Files move between the two with scp, as
#   noted at the end of each step (<hpc> = your cluster login).
#
#   Software
#     Mac: R 4.4.2 (dplyr, tidyr, readr, tibble, stringr, ggplot2, vegan, patchwork)
#     HPC (~/miniforge3, env amf_lsu): BLAST+ 2.17.0, VSEARCH 2.31.0,
#     MAFFT 7.526, FastTree 2.2.0, Python 3
#
#   Input ASV table: the Stage 2 output with MH9 added (08_otutable/asv_table_final.txt).
#   Sample names in the ASV table follow the Stage 1 step 03 rule ('.', '-' and
#   '?' replaced by '_'); 05d applies the same rule to the metadata sample IDs so
#   every sample matches (558 of 558).
#
#   Order of execution
#     05a  [Mac] LSU AMF filter + master taxonomy (section2_LSUgated.R)
#     05b  [Mac] export AMF ASVs without a VT (3,192)
#     05c  [HPC] cluster no-VT ASVs into LVTs
#     05d  [Mac] VT rule, LVTs, feature tables -> LSUgated_setup.RData
#     05e  [Mac] one representative ASV per feature
#     05f  [HPC] feature-level LSU tree (134 tips)
#     05g  [Mac] 100-read sample floor; Supp. Table 6 sample status
#     05h  [Mac] Sclerocystaceae/Kamienskiaceae family split
#     05i  [Mac] remove artefact sample, site_clean, final save; Supp. Table 1
#
# Input files required:
#   - asv_table.txt
#   - asv_vt_besthit.tsv
#   - lsu_placement_taxonomy.tsv
#   - metadata_with_latlong_clean.tsv
#   - asvs.SSU.fasta, asvs.LSU.full_and_partial.fasta
#
# Output:
#   - results/LSUgated_setup.RData (134 features x 513 samples)
#   - results/feature_tree_LSU.nwk
#   - results/hypotheses_LSUgated/TableS6_sample_status.csv
#   - results/hypotheses_LSUgated/TableS1_ASVs.csv
################################################################################


# ==============================================================================
# 05a_lsu_gate_join.R  [Mac, R]
# ==============================================================================
#
# Joins the LSU placement classification (Stage 4, lsu_placement_taxonomy.tsv)
# and the MaarjAM best hits (Stage 3, asv_vt_besthit.tsv) onto every ASV in the
# ASV table (Stage 2), prints the VT-vs-LSU concordance tables, and adopts the
# LSU placement as the AMF filter: an ASV is AMF if it was placed within
# Glomeromycota; its family and genus are those of the LSU clade (family
# "AMF_unresolved" if placed in Glomeromycota but outside all family clades).
#
# Run on the Mac (R 4.4.2). Inputs in data/:
#   asv_table.txt, asv_vt_besthit.tsv, lsu_placement_taxonomy.tsv
# Output: results/asv_analysis/ASV_master_taxonomy_LSUgated.tsv
#         (14,219 ASVs; 9,169 AMF)

Rscript - <<'REOF'
library(dplyr); library(readr); library(stringr); library(tibble)

DATA     <- "data"
ASV_TBL  <- file.path(DATA, "asv_table.txt")
VT_FILE  <- file.path(DATA, "asv_vt_besthit.tsv")          # MaarjAM VT best hit
LSU_FILE <- file.path(DATA, "lsu_placement_taxonomy.tsv")  # Stage 4 output
ASV_OUT  <- "results/asv_analysis"
dir.create(ASV_OUT, showWarnings = FALSE, recursive = TRUE)

stopifnot("asv_table.txt not found"        = file.exists(ASV_TBL))
stopifnot("lsu_placement_taxonomy.tsv not found" = file.exists(LSU_FILE))

# 1. ASV count table (IDs only)
asv_mat <- read_tsv(ASV_TBL, show_col_types = FALSE) %>%
  column_to_rownames("#OTU ID") %>% as.matrix()
all_asv_ids <- rownames(asv_mat) %>% str_remove(";size=.*")
cat("ASV count table:", nrow(asv_mat), "ASVs x", ncol(asv_mat), "samples\n")

# 2. MaarjAM VT best hit (provisional family backbone)
blast_cols <- c("ASV_ID","subject","pident","length","qcovs","evalue","bitscore","stitle")
if (file.exists(VT_FILE)) {
  vt <- read_tsv(VT_FILE, col_names = blast_cols, show_col_types = FALSE) %>%
    transmute(ASV_ID    = str_remove(ASV_ID, ";size=.*"),
              family_vt = str_extract(stitle, "^\\S+"),
              genus_vt  = word(stitle, 2),
              VTX       = str_extract(stitle, "VTX\\d+"),
              pident_vt = pident) %>%
    distinct(ASV_ID, .keep_all = TRUE)
  cat("VT best hits:", nrow(vt), "\n")
} else {
  vt <- tibble(ASV_ID = character(), family_vt = character(),
               genus_vt = character(), VTX = character(), pident_vt = double())
  cat("** VT file not found:", VT_FILE, "\n")
}

# 3. Provisional master taxonomy (VT only)
asv_master_tax <- tibble(ASV_ID = all_asv_ids) %>%
  left_join(vt, by = "ASV_ID") %>%
  mutate(family_final = ifelse(!is.na(family_vt), family_vt, "Unassigned"),
         genus_final  = ifelse(!is.na(genus_vt),  genus_vt,  "Unknown"),
         is_amf       = !is.na(family_vt))          # provisional VT-based call

# 4. LSU phylogenetic-placement classification
lsu <- read_tsv(LSU_FILE, show_col_types = FALSE) %>%
  transmute(ASV_ID = ASV_id, amf_lsu = amf,
            family_lsu = family, genus_lsu = genus)
asv_master_tax <- asv_master_tax %>% left_join(lsu, by = "ASV_ID")
cat("\nLSU calls joined:", sum(!is.na(asv_master_tax$amf_lsu)),
    "of", nrow(asv_master_tax), "ASVs\n")

# 5. Concordance: two markers, same ASVs
cat("\n== AMF call: VT (rows) vs LSU placement (cols) ==\n")
print(table(VT = asv_master_tax$is_amf, LSU = asv_master_tax$amf_lsu, useNA = "ifany"))
cat("\n== Family: MaarjAM VT (rows) vs LSU placement (cols) ==\n")
print(table(VT = asv_master_tax$family_vt, LSU = asv_master_tax$family_lsu, useNA = "ifany"))

# 6. Adopt the LSU placement as the AMF filter
asv_master_tax <- asv_master_tax %>%
  mutate(is_amf       = amf_lsu %in% TRUE,
         family_final = case_when(is_amf & !is.na(family_lsu) ~ family_lsu,
                                  is_amf & is.na(family_lsu)  ~ "AMF_unresolved",
                                  TRUE                        ~ family_final),
         genus_final  = case_when(is_amf & !is.na(genus_lsu)  ~ genus_lsu,
                                  TRUE                        ~ genus_final))

glom_asvs <- asv_master_tax %>% filter(is_amf) %>% pull(ASV_ID)
cat("\nAMF ASVs (LSU placement):", length(glom_asvs), "\n")
cat("Family distribution (AMF only):\n")
print(sort(table(asv_master_tax$family_final[asv_master_tax$is_amf]), decreasing = TRUE))

write_tsv(asv_master_tax, file.path(ASV_OUT, "ASV_master_taxonomy_LSUgated.tsv"))
cat("\nWrote", file.path(ASV_OUT, "ASV_master_taxonomy_LSUgated.tsv"), "\n")
REOF


# ==============================================================================
# 05b_export_noVT_ids.R  [Mac, R]
# ==============================================================================
#
# Lists the AMF ASVs (5a) that do not meet the VT rule (MaarjAM best hit with a
# VTX at >= 97% identity over an alignment of >= 400 bp). These are clustered
# into local virtual taxa (LVTs) on the HPC in 5c.
#
# Run on the Mac (R 4.4.2). Output: data/noVT_ids.txt (3,192 ASV IDs), copied
# to the HPC folder WP1/analysis/12_regions_tax/.

Rscript - <<'REOF'
suppressPackageStartupMessages({ library(dplyr); library(readr); library(stringr) })

DATA    <- "data"
ASV_OUT <- "results/asv_analysis"
VT_PID  <- 97; VT_ALN <- 400

gate <- read_tsv(file.path(ASV_OUT, "ASV_master_taxonomy_LSUgated.tsv"), show_col_types = FALSE) %>%
  filter(is_amf) %>% select(ASV_ID)

blast_cols <- c("ASV_ID","subject","pident","length","qcovs","evalue","bitscore","stitle")
vt <- read_tsv(file.path(DATA, "asv_vt_besthit.tsv"), col_names = blast_cols,
               show_col_types = FALSE) %>%
  mutate(ASV_ID = str_remove(ASV_ID, ";size=.*")) %>%
  group_by(ASV_ID) %>% slice_max(bitscore, n = 1, with_ties = FALSE) %>% ungroup() %>%
  transmute(ASV_ID,
            vt_ok = !is.na(str_extract(stitle, "VTX\\d+")) & pident >= VT_PID & length >= VT_ALN)

noVT <- gate %>% left_join(vt, by = "ASV_ID") %>% filter(!(vt_ok %in% TRUE)) %>% pull(ASV_ID)
writeLines(noVT, file.path(DATA, "noVT_ids.txt"))
cat("AMF ASVs without a VT:", length(noVT), "-> data/noVT_ids.txt\n")
cat("copy to HPC:  scp data/noVT_ids.txt",
    "<hpc>:WP1/analysis/12_regions_tax/\n")
REOF


# ==============================================================================
# 05c_lvt_clustering.sh  [HPC, interactive]
# ==============================================================================
#
# Clusters the AMF ASVs that have no MaarjAM VT (noVT_ids.txt, from 5b) into
# local virtual taxa on the same footing as MaarjAM VTs: each ASV's ITSx SSU
# partition is trimmed to the span homologous to its best MaarjAM hit (the
# V4-V5 VT region; ASVs with no hit are kept full length), and the trimmed
# sequences are clustered at 97% identity. The cluster file
# (noVT_V4V5_clusters.uc) is read by 5d, which names clusters LVT_<n>.
#
# Run interactively on the Imperial College London HPC (16 June 2026), in
# $HOME/WP1/analysis/12_regions_tax.
#
# Software (~/miniforge3, env amf_lsu): BLAST+ 2.17.0, VSEARCH 2.31.0, Python 3
# Reference: MaarjAM SSU type sequences (as Stage 3).

source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate amf_lsu
cd $HOME/WP1/analysis/12_regions_tax

# 1. SSU partitions of the no-VT AMF ASVs
wc -l noVT_ids.txt                                    # 3192
awk 'BEGIN{while((getline l<"noVT_ids.txt")>0)w[l]=1}
     /^>/{id=substr($1,2);sub(/;size=.*/,"",id);k=(id in w)}k' \
     asvs.SSU.fasta > noVT_SSU.fasta
grep -c "^>" noVT_SSU.fasta                           # should match noVT_ids.txt

# 2. MaarjAM SSU type database
MAARJAM=$(find ~/WP1 -iname "maarjam*SSU*TYPE*.fasta" 2>/dev/null | head -1)
makeblastdb -in "$MAARJAM" -dbtype nucl -out maarjam_db

# 3. BLAST the no-VT SSU partitions against MaarjAM, keeping query coordinates
blastn -query noVT_SSU.fasta -db maarjam_db \
  -strand both -evalue 1e-10 -max_target_seqs 5 -max_hsps 1 -num_threads 8 \
  -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' \
  > noVT_vs_maarjam_coords.tsv
wc -l noVT_vs_maarjam_coords.tsv

# 4. Trim each SSU partition to its best-hit span (no-hit sequences kept full)
python3 - << 'PY'
coords = {}
for line in open("noVT_vs_maarjam_coords.tsv"):
    f = line.rstrip("\n").split("\t")
    q = f[0].split(";")[0]; bit = float(f[9]); qs, qe = int(f[4]), int(f[5])
    if q not in coords or bit > coords[q][2]:
        coords[q] = (min(qs, qe), max(qs, qe), bit)

def reader(fn):
    name = None; seq = []
    for l in open(fn):
        if l.startswith(">"):
            if name: yield name, "".join(seq)
            name = l[1:].split()[0].split(";")[0]; seq = []
        else: seq.append(l.strip())
    if name: yield name, "".join(seq)

out = open("noVT_V4V5.fasta", "w"); nt = nf = 0
for name, seq in reader("noVT_SSU.fasta"):
    if name in coords:
        s, e, _ = coords[name]; sub = seq[s-1:e]; nt += 1
    else:
        sub = seq; nf += 1
    out.write(">%s\n%s\n" % (name, sub))
out.close()
print("trimmed to V4-V5:", nt, " | kept full (no hit):", nf)
PY

# 5. Cluster at 97% identity -> local virtual taxa
vsearch --cluster_size noVT_V4V5.fasta --id 0.97 --strand both \
        --uc noVT_V4V5_clusters.uc --centroids noVT_V4V5_centroids.fasta
grep -c "^>" noVT_V4V5_centroids.fasta                # number of LVTs

# copy to Mac:  scp <hpc>:WP1/analysis/12_regions_tax/noVT_V4V5_clusters.uc data/


# ==============================================================================
# 05d_setup_LSUgated.R  [Mac, R]
# ==============================================================================
#
# Builds the analysis workspace from the AMF-filtered taxonomy (5a), the
# MaarjAM best hits (Stage 3) and the LVT clusters (5c):
#   - VT rule: an AMF ASV is assigned its MaarjAM VT if the best hit has a VTX
#     at >= 97% identity over an alignment of >= 400 bp; otherwise its LVT
#   - genus_clean: LSU genus, set to NA where missing or a family name
#   - asv_amf : AMF ASV x sample counts (samples with zero AMF reads dropped)
#   - vt_amf  : VT/LVT feature x sample counts (ASVs summed per feature; 134)
#   - feat_tax: per feature, family of the most abundant ASV and the most
#               abundant resolved genus
#   - per-compartment rarefied matrices, palettes and helpers
# and saves LSUgated_setup.RData. Later steps (5g-5i) apply the read floor,
# the family split and the final sample/site edits to this workspace.
#
# Run on the Mac (R 4.4.2). Inputs in data/:
#   asv_table.txt, metadata_with_latlong_clean.tsv, asv_vt_besthit.tsv,
#   noVT_V4V5_clusters.uc; and results/asv_analysis/ASV_master_taxonomy_LSUgated.tsv
# Verified (9 Nov 2026) to reproduce the pre-floor workspace exactly:
#   asv_amf 9,169 x 532, vt_amf 134 x 532, identical counts and feature calls.

Rscript - <<'REOF'
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(tibble)
  library(stringr); library(ggplot2); library(vegan); library(patchwork)
})

DATA    <- "data"
OUT     <- "results"
ASV_OUT <- file.path(OUT, "asv_analysis")
HYP_OUT <- file.path(OUT, "hypotheses_LSUgated")
dir.create(HYP_OUT, showWarnings = FALSE, recursive = TRUE)

VT_PID <- 97; VT_ALN <- 400
DEPTH_ROOT <- 750; DEPTH_SOIL <- 250; MIN_ASVS <- 5
OUTLIERS <- c("BH_V_F_2_pHFV_ROOT", "C5_pHVC_SOIL")
FOCAL <- c("Hb-vol", "Hf-vol", "Hf-cal"); SEED <- 42
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", paste0("p = ", round(p, 3)))
is_resolved_genus <- function(g) !(is.na(g) | g == "" | grepl("aceae$", g))

# counts
asv_mat <- read_tsv(file.path(DATA, "asv_table.txt"), show_col_types = FALSE) %>%
  column_to_rownames("#OTU ID") %>% as.matrix()
rownames(asv_mat) <- str_remove(rownames(asv_mat), ";size=.*")

# metadata
md <- read.table(file.path(DATA, "metadata_with_latlong_clean.tsv"),
                 sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                 na.strings = c("", "NA")) %>%
  mutate(sample_otu  = gsub("[-.?]", "_", sample.id),      # same rule as step 03
         group_chr   = ifelse(is.na(group), "hybrid", group),
         compartment = tolower(compartment),
         site        = factor(site),
         base_id     = sub("(?i)_(root|soil)$", "", sample_otu))

# LSU AMF filter + taxonomy (5a)
gate <- read_tsv(file.path(ASV_OUT, "ASV_master_taxonomy_LSUgated.tsv"),
                 show_col_types = FALSE) %>%
  transmute(ASV_ID, is_amf, family_lsu = family_final, genus_lsu = genus_final)
glom_asvs <- gate %>% filter(is_amf) %>% pull(ASV_ID)

# VT layer (known VT + local VT)
blast_cols <- c("ASV_ID","subject","pident","length","qcovs","evalue","bitscore","stitle")
vt <- read_tsv(file.path(DATA, "asv_vt_besthit.tsv"),
               col_names = blast_cols, show_col_types = FALSE) %>%
  mutate(ASV_ID = str_remove(ASV_ID, ";size=.*")) %>%
  group_by(ASV_ID) %>% slice_max(bitscore, n = 1, with_ties = FALSE) %>% ungroup() %>%
  transmute(ASV_ID, VTX = str_extract(stitle, "VTX\\d+"),
            pident_vt = pident, alnlen = length,
            vt_ok = !is.na(str_extract(stitle, "VTX\\d+")) & pident >= VT_PID & length >= VT_ALN)
uc  <- read_tsv(file.path(DATA, "noVT_V4V5_clusters.uc"), col_names = FALSE,
                show_col_types = FALSE)
lvt <- uc %>% filter(X1 %in% c("S","H")) %>%
  transmute(ASV_ID = str_remove(X9, ";size=.*"), lvt = paste0("LVT_", X2)) %>%
  distinct(ASV_ID, .keep_all = TRUE)

amf <- gate %>% filter(is_amf) %>%
  left_join(vt, by = "ASV_ID") %>% left_join(lvt, by = "ASV_ID") %>%
  mutate(VT = ifelse(vt_ok %in% TRUE, VTX, NA_character_),
         feature = case_when(!is.na(VT) ~ VT, !is.na(lvt) ~ lvt,
                             TRUE ~ paste0("noVT_", ASV_ID)),
         genus_clean = ifelse(is_resolved_genus(genus_lsu), genus_lsu, NA_character_))
amf$asv_reads <- rowSums(asv_mat)[amf$ASV_ID]

# ASV-level taxonomy table (legacy column names)
asv_master_tax <- amf %>%
  transmute(ASV_ID, family_final = family_lsu, genus_final = genus_lsu,
            genus_clean, VTX = VT, feature)

# AMF count matrices
amf_ids  <- intersect(rownames(asv_mat), glom_asvs)
amf_cols <- intersect(colnames(asv_mat), md$sample_otu)
asv_amf  <- asv_mat[amf_ids, amf_cols, drop = FALSE]
asv_amf  <- asv_amf[, colSums(asv_amf) > 0, drop = FALSE]      # drop zero-AMF samples
asv_rel  <- sweep(asv_amf, 2, colSums(asv_amf), "/") * 100

feat_map <- amf$feature; names(feat_map) <- amf$ASV_ID
vt_amf   <- rowsum(asv_amf, group = feat_map[rownames(asv_amf)])

# feature taxonomy: family = dominant ASV's family; genus = most-abundant resolved genus
feat_tax <- amf %>% group_by(feature) %>%
  summarise(known  = any(!is.na(VT)),
            VT     = VT[!is.na(VT)][1],
            family = family_lsu[which.max(asv_reads)],
            genus  = { ok <- !is.na(genus_clean)
                       if (any(ok)) genus_clean[ok][which.max(asv_reads[ok])] else NA_character_ },
            .groups = "drop") %>%
  mutate(unit_type = ifelse(known, "known_VT", "local_VT"))

# per-compartment rarefied matrices (focal 3)
prep <- function(mat_full, comp, depth) {
  m <- md %>% filter(compartment == comp, group_chr %in% FOCAL,
                     !sample_otu %in% OUTLIERS, sample_otu %in% colnames(mat_full))
  x <- mat_full[, m$sample_otu, drop = FALSE]; x <- x[, colSums(x) >= depth, drop = FALSE]
  rr <- specnumber(t(x)); x <- x[, names(rr[rr >= MIN_ASVS]), drop = FALSE]
  set.seed(SEED); r <- t(rrarefy(t(x), sample = depth)); r <- r[rowSums(r) > 0, ]
  m <- m %>% filter(sample_otu %in% colnames(r)) %>% arrange(match(sample_otu, colnames(r)))
  list(mat = r, met = m)
}
asv_root <- prep(asv_amf, "root", DEPTH_ROOT); asv_soil <- prep(asv_amf, "soil", DEPTH_SOIL)
vt_root  <- prep(vt_amf,  "root", DEPTH_ROOT); vt_soil  <- prep(vt_amf,  "soil", DEPTH_SOIL)

# palettes
fam_col <- c("Glomeraceae"="#1B9E77","Dominikiaceae"="#D95F02",
             "Sclerocystaceae/Kamienskiaceae"="#7570B3","Septoglomeraceae"="#E7298A",
             "Gigasporaceae"="#66A61E","Acaulosporaceae"="#E6AB02",
             "Diversisporaceae"="#A6761D","Entrophosporaceae"="#666666",
             "Paraglomeraceae"="#1F78B4","Archaeosporaceae"="#B2DF8A",
             "Ambisporaceae"="#FB9A99","Pervetustaceae"="#CAB2D6",
             "Polonosporaceae"="#FDBF6F","AMF_unresolved"="grey70","Other"="grey85")
grp_col <- c("Hb-vol"="#D95F02","Hf-vol"="#7570B3","Hf-cal"="#1B9E77","hybrid"="#E7298A")
sp_col  <- c("H.belmoreana"="#C0392B","H.forsteriana"="#2E5EA8")
soil_col<- c("volcanic"="#5BA049","calcarenite"="#dbbc21")

# helpers
make_bc <- function(mat) vegdist(decostand(t(mat), "hellinger"), "bray")

cat("setup_LSUgated ready: ", length(glom_asvs), " AMF ASVs | ",
    nrow(vt_amf), " VT/LVT features\n", sep = "")
cat("genus-resolved features:", sum(!is.na(feat_tax$genus)), "/", nrow(feat_tax), "\n")
cat("root focal:", ncol(asv_root$mat), "samples | soil focal:", ncol(asv_soil$mat), "\n")
save.image(file.path(OUT, "LSUgated_setup.RData"))
cat("Saved LSUgated_setup.RData\n")
REOF


# ==============================================================================
# 05e_feature_representatives.R  [Mac, R]
# ==============================================================================
#
# Picks one representative ASV per VT/LVT feature (the most abundant ASV) for
# the feature-level LSU tree built on the HPC in 5f.
#
# Run on the Mac (R 4.4.2) after 5d. Output: results/feature_representatives.tsv
# (feature, ASV_ID, family, n_reads; 134 features), copied to the HPC folder
# WP1/analysis/12_regions_tax/.

Rscript - <<'REOF'
load("results/LSUgated_setup.RData")
suppressPackageStartupMessages(library(dplyr))
rep_tab <- amf %>% group_by(feature) %>% slice_max(asv_reads, n = 1, with_ties = FALSE) %>%
  ungroup() %>% transmute(feature, ASV_ID, family = family_lsu, n_reads = asv_reads)
write.table(rep_tab, file.path(OUT, "feature_representatives.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", nrow(rep_tab), "feature representatives ->", file.path(OUT, "feature_representatives.tsv"), "\n")
REOF


# ==============================================================================
# 05f_feature_tree.sh  [HPC, interactive]
# ==============================================================================
#
# Extracts the ITSx LSU partition of each feature's representative ASV (5e),
# renames it to the feature ID, aligns with MAFFT (--auto) and infers a
# maximum-likelihood tree with FastTree (-nt -gtr). The tree
# (feature_tree_LSU.nwk, 134 tips) is used for the phylogenetic analyses and
# figures.
#
# Run interactively on the Imperial College London HPC (16 June 2026), in
# $HOME/WP1/analysis/12_regions_tax.
#
# Software (~/miniforge3, env amf_lsu): MAFFT 7.526, FastTree 2.2.0

set -euo pipefail
cd $HOME/WP1/analysis/12_regions_tax

LSU=asvs.LSU.full_and_partial.fasta
REP=feature_representatives.tsv

echo "== header check =="; head -1 "$LSU"; head -3 "$REP"

# ASV_ID (col2) -> feature (col1) map
tail -n +2 "$REP" | awk -F'\t' '{print $2"\t"$1}' > id2feat.tsv
echo "features requested : $(wc -l < id2feat.tsv)"
echo "LSU sequences      : $(grep -c '^>' "$LSU")"

# keep representatives and rename headers to feature IDs
# (FASTA ids normalised by stripping ';size=...' and anything after whitespace)
awk 'NR==FNR{f[$1]=$2; next}
     /^>/{id=substr($0,2); sub(/;.*/,"",id); sub(/[ \t].*/,"",id);
          if(id in f){keep=1; print ">"f[id]} else keep=0; next}
     {if(keep) print}' id2feat.tsv "$LSU" > reps.feat.fasta
echo "reps found in LSU  : $(grep -c '^>' reps.feat.fasta)"

command -v mafft >/dev/null || { echo "ERROR mafft missing"; exit 1; }
FT=$(command -v FastTree || command -v fasttree || command -v FastTreeMP || true)
[ -n "$FT" ] || { echo "ERROR FastTree missing"; exit 1; }

mafft --auto --thread 4 reps.feat.fasta > reps.feat.aln
"$FT" -nt -gtr reps.feat.aln > feature_tree_LSU.nwk

echo "== done =="
echo "tips in tree       : $(( $(grep -o ',' feature_tree_LSU.nwk | wc -l) + 1 ))"

# copy to Mac:  scp <hpc>:WP1/analysis/12_regions_tax/feature_tree_LSU.nwk results/


# ==============================================================================
# 05g_read_floor.R  [Mac, R]
# ==============================================================================
#
# Applies a total-read QC floor (100 reads, counted on the full ASV table
# before the AMF filter) and classifies every sequenced sample:
#   retained : >= 100 total reads AND >= 1 AMF read -> in all count matrices
#   zero_amf : >= 100 total reads AND    0 AMF reads -> true zeros (kept as 0
#              for richness/occupancy; excluded from ordination)
#   qc_fail  : < 100 total reads                     -> excluded everywhere
# Rebuilds asv_amf, asv_rel and vt_amf on the retained samples, writes the
# sample-status table (Supp. Table 6 source), and makes the floored workspace the
# canonical LSUgated_setup.RData (the pre-floor version is kept as a backup).
#
# Run on the Mac (R 4.4.2) after 5d (28 June 2026).

Rscript - <<'REOF'
suppressPackageStartupMessages({ library(readr); library(tibble); library(dplyr) })

WS_IN   <- "results/LSUgated_setup.RData"
WS_OUT  <- "results/LSUgated_setup_floored.RData"
ASV_TAB <- "data/asv_table.txt"   # full ASV x sample table (before AMF filter)
FLOOR   <- 100
FOCAL   <- c("Hb-vol","Hf-vol","Hf-cal")

load(path.expand(WS_IN))

# total reads per sample (before AMF filter)
asv_mat_raw <- as.matrix(column_to_rownames(
  read_tsv(path.expand(ASV_TAB), show_col_types = FALSE), "#OTU ID"))
tot <- colSums(asv_mat_raw)

# AMF ASV rows + feature map (from workspace `amf`)
amf_ids  <- intersect(rownames(asv_mat_raw), amf$ASV_ID)
stopifnot(length(amf_ids) > 0)
feat_map <- setNames(amf$feature, amf$ASV_ID)
amf_reads <- colSums(asv_mat_raw[amf_ids, , drop = FALSE])

# classify every sequenced sample
status <- ifelse(tot < FLOOR, "qc_fail",
                 ifelse(amf_reads > 0, "retained", "zero_amf"))
names(status) <- names(tot)

# retained samples: above the floor AND AMF present
keep_cols <- intersect(names(status)[status == "retained"], md$sample_otu)

# rebuild AMF count matrices
asv_amf <- asv_mat_raw[amf_ids, keep_cols, drop = FALSE]
asv_amf <- asv_amf[rowSums(asv_amf) > 0, , drop = FALSE]      # drop now-absent ASVs
asv_rel <- sweep(asv_amf, 2, colSums(asv_amf), "/") * 100
vt_amf  <- rowsum(asv_amf, group = feat_map[rownames(asv_amf)])

# structural zeros: focal samples sequenced but with no AMF
zero_amf <- names(status)[status == "zero_amf" &
                            names(status) %in% md$sample_otu[md$group_chr %in% FOCAL]]

# sample-status table (Supp. Table 6 source)
sample_status <- md %>%
  transmute(sample_otu, group_chr, compartment) %>%
  filter(sample_otu %in% names(tot)) %>%
  mutate(total_reads = tot[sample_otu],
         amf_reads   = amf_reads[sample_otu],
         status      = status[sample_otu])

# VT richness including structural zeros
rich_vt <- c(colSums(vt_amf > 0),
             setNames(rep(0L, length(zero_amf)), zero_amf))

# report
cat("FLOOR =", FLOOR, "total reads\n\n== focal status ==\n")
print(with(subset(sample_status, group_chr %in% FOCAL),
           table(group_chr, compartment, status)))
cat("\n== structural zeros (kept as 0) ==\n")
print(sample_status[sample_status$sample_otu %in% zero_amf,
                    c("sample_otu","group_chr","compartment","total_reads")], row.names = FALSE)
cat("\nasv_amf:", paste(dim(asv_amf), collapse=" x "),
    "| vt_amf:", paste(dim(vt_amf), collapse=" x "), "\n")

# save floored workspace
rm(asv_mat_raw)
save.image(path.expand(WS_OUT))
cat("\nsaved ->", WS_OUT, "\n")

# check: H1c VT turnover counts on the floored workspace
load("results/LSUgated_setup_floored.RData")
meta <- md[md$group_chr %in% c("Hf-vol","Hf-cal") & md$compartment=="root" &
             md$sample_otu %in% colnames(vt_amf), ]
sv <- meta$sample_otu[meta$group_chr=="Hf-vol"]; sc <- meta$sample_otu[meta$group_chr=="Hf-cal"]
M <- vt_amf[, c(sv,sc)]; M <- M[rowSums(M)>0, ]
dv <- rowSums(M[,sv]>0); dc <- rowSums(M[,sc]>0)
cat("vol-only>=3:", sum(dv>=3 & dc==0), " cal-only>=3:", sum(dc>=3 & dv==0),
    " shared:", sum(dv>0 & dc>0), " | n_vol:", length(sv), " n_cal:", length(sc), "\n")

# make the floored workspace canonical (pre-floor copy kept)
file.copy("results/LSUgated_setup.RData",
          "results/LSUgated_setup_PREFLOOR_backup.RData")
file.copy("results/LSUgated_setup_floored.RData",
          "results/LSUgated_setup.RData", overwrite = TRUE)

load("results/LSUgated_setup.RData")
write.csv(sample_status, file.path(HYP_OUT, "TableS6_sample_status.csv"), row.names = FALSE)
REOF


# ==============================================================================
# 05h_family_split.R  [Mac, R]
# ==============================================================================
#
# The V18 classifier (Stage 4) reports one merged clade,
# Sclerocystaceae/Kamienskiaceae. This step re-derives family from genus
# (V18 / Blaszkowski et al. 2024 genus-to-family scheme) for both the feature
# taxonomy (feat_tax$family) and the ASV taxonomy (amf$family_lsu), so the two
# families are reported separately. ASVs/features in the merged clade without
# a resolved genus are placed in an order-level bin, "Glomerales_unresolved";
# anything still blank becomes "AMF_unresolved". The family colour palette is
# replaced to cover the split scheme, and the eight canonical objects are
# re-saved.
#
# Run on the Mac (R 4.4.2) after 5g (8 July 2026).

Rscript - <<'REOF'
WS <- "results/LSUgated_setup.RData"
load(path.expand(WS))

# genus -> family (V18 / Blaszkowski 2024)
gen2fam <- c(
  Glomus="Glomeraceae", Complexispora="Glomeraceae", Sclerocarpum="Glomeraceae", Simiglomus="Glomeraceae",
  Dominikia="Dominikiaceae", Macrodominikia="Dominikiaceae", Microdominikia="Dominikiaceae",
  Nanoglomus="Dominikiaceae", Orientoglomus="Dominikiaceae",
  Sclerocystis="Sclerocystaceae", Halonatospora="Sclerocystaceae", Rhizophagus="Sclerocystaceae",
  Rhizoglomus="Sclerocystaceae", Oehlia="Sclerocystaceae", Parvocarpum="Sclerocystaceae", Silvaspora="Sclerocystaceae",
  Kamienskia="Kamienskiaceae", Microkamienskia="Kamienskiaceae", Epigeocarpum="Kamienskiaceae",
  Septoglomus="Septoglomeraceae", Funneliformis="Septoglomeraceae", Funneliglomus="Septoglomeraceae",
  Blaszkowskia="Septoglomeraceae", Viscospora="Septoglomeraceae",
  Entrophospora="Entrophosporaceae", Claroideoglomus="Entrophosporaceae",
  Acaulospora="Acaulosporaceae", Diversispora="Diversisporaceae", Redeckera="Diversisporaceae",
  Gigaspora="Gigasporaceae", Scutellospora="Gigasporaceae", Dentiscutata="Gigasporaceae",
  Cetraspora="Gigasporaceae", Racocetra="Gigasporaceae", Pacispora="Pacisporaceae", Sacculospora="Sacculosporaceae",
  Archaeospora="Archaeosporaceae", Ambispora="Ambisporaceae", Geosiphon="Geosiphonaceae",
  Pervetustus="Pervetustaceae",
  Paraglomus="Paraglomeraceae", Polonospora="Polonosporaceae"
)

# rebuild a family column from a genus column
remap_family <- function(genus_vec, old_family) {
  g <- as.character(genus_vec)
  known <- !(is.na(g) | g == "" | g == "Unassigned" | g == "AMF_unresolved")
  newf  <- unname(gen2fam[g])
  out   <- ifelse(known & !is.na(newf), newf, as.character(old_family))
  # residual merged clade (genus blank) -> order-level bin
  out[out %in% c("Sclerocystaceae/Kamienskiaceae", "Sclerocystaceae_Kamienskiaceae")] <- "Glomerales_unresolved"
  out[is.na(out) | out == ""] <- "AMF_unresolved"
  out
}

# 1. feature taxonomy
feat_tax <- as.data.frame(feat_tax, stringsAsFactors = FALSE)
feat_tax$family <- remap_family(feat_tax$genus, feat_tax$family)

# 2. ASV taxonomy
stopifnot(all(c("genus_clean", "family_lsu") %in% names(amf)))
amf$family_lsu <- remap_family(amf$genus_clean, amf$family_lsu)

# 3. family palette for the split scheme (unresolved bins in grey)
fam_col <- c(
  Glomeraceae          = "#E69F00",
  Dominikiaceae        = "#0072B2",
  Sclerocystaceae      = "#009E73",
  Kamienskiaceae       = "#56B4E9",
  Septoglomeraceae     = "#CC79A7",
  Gigasporaceae        = "#D55E00",
  Acaulosporaceae      = "#F0E442",
  Diversisporaceae     = "#999933",
  Entrophosporaceae    = "#661100",
  Claroideoglomeraceae = "#882255",
  Paraglomeraceae      = "#332288",
  Archaeosporaceae     = "#AA4499",
  Ambisporaceae        = "#88CCEE",
  Pervetustaceae       = "#44AA99",
  Polonosporaceae      = "#117733",
  Pacisporaceae        = "#6699CC",
  Sacculosporaceae     = "#DDCC77",
  Geosiphonaceae       = "#000000",
  Glomerales_unresolved = "grey55",
  AMF_unresolved        = "grey78",
  Unassigned            = "grey85"
)

# every family present must have a colour
present_fams <- sort(unique(c(as.character(feat_tax$family), as.character(amf$family_lsu))))
present_fams <- setdiff(present_fams, c(NA, ""))
missing_col  <- setdiff(present_fams, names(fam_col))
cat("families present:", length(present_fams), "\n")
cat("families WITHOUT a colour:", if (length(missing_col)) paste(missing_col, collapse = ", ") else "none", "\n")
print(sort(table(feat_tax$family), decreasing = TRUE))

# 4. re-save the canonical objects
save(vt_amf, asv_amf, amf, feat_tax, fam_col, make_bc, md, HYP_OUT,
     file = path.expand(WS))
cat("\nre-saved:", WS, "\n")
REOF


# ==============================================================================
# 05i_finalize_workspace.R  [Mac, R]
# ==============================================================================
#
# Final consolidating save of the analysis workspace:
#   1. checks that the family split (5h) is present
#   2. removes root sample IH_V_B_2_pHB_ROOT (a single-VT jackpot artefact)
#      from the count matrices and flags it in md$qc_status
#   3. builds md$site_clean: North_Beach_Track samples on calcarenite (Hf) are
#      merged into North_Beach (same host, same substrate, ~400 m apart); the
#      volcanic North_Beach_Track samples (Hb) stay a separate site. Every
#      focal site is single-substrate (11 volcanic, 6 calcarenite).
#   4. saves the eight canonical objects to LSUgated_setup.RData
#   5. marks the artefact sample in Supp. Table 6 (status "artefact_removed")
#   6. prints the numbers given in the text for the retained root and soil
#      samples of the three parental groups (AMF reads, ASVs, VTs, families)
#      and writes Supp. Table 1 (TableS1_ASVs.csv): one row per AMF ASV in
#      those samples, with its VT/LVT and the ASV- and VT-level family and genus
# Final workspace: asv_amf 8,645 ASVs x 513 samples; vt_amf 134 features x 513.
#
# Run on the Mac (R 4.4.2) after 5h (8 July 2026). Idempotent.

Rscript - <<'REOF'
WS <- "results/LSUgated_setup.RData"
load(path.expand(WS))

# check 1: family split present
fams <- unique(as.character(feat_tax$family))
if (any(grepl("Sclerocystaceae/Kamienskiaceae|Sclerocystaceae_Kamienskiaceae", fams)))
  stop("feat_tax still MERGED -- run the family split (5h) first.")
stopifnot(all(c("Sclerocystaceae","Kamienskiaceae") %in% fams))
if (is.null(names(fam_col)) || !("Kamienskiaceae" %in% names(fam_col)))
  stop("fam_col missing split-family colours -- run the family split (5h).")
cat("[ok] taxonomy split present in feat_tax + fam_col.\n")

# check 2: IH_V_B_2 jackpot artefact excluded
ARTIFACT <- "IH_V_B_2_pHB_ROOT"
if (ARTIFACT %in% colnames(vt_amf)) {
  vt_amf  <- vt_amf[,  colnames(vt_amf)  != ARTIFACT]
  asv_amf <- asv_amf[, colnames(asv_amf) != ARTIFACT]
  cat("[fix] removed", ARTIFACT, "from vt_amf/asv_amf.\n")
} else cat("[ok] artifact already absent from count tables.\n")
if (!"qc_status" %in% names(md)) md$qc_status <- "retained"
md$qc_status[md$sample_otu == ARTIFACT] <- "single_VT_jackpot_artifact"

# Supp. Table 6 (written in 5g, before this removal): mark the artefact sample
s6f <- file.path(HYP_OUT, "TableS6_sample_status.csv")
if (file.exists(s6f)) {
  s6 <- read.csv(s6f, stringsAsFactors = FALSE)
  s6$status[s6$sample_otu == ARTIFACT] <- "artefact_removed"
  write.csv(s6, s6f, row.names = FALSE)
  cat("Supp. Table 6 status:\n"); print(table(s6$status))
}

# site_clean: North Beach merge (host- and substrate-aware)
# The labels North_Beach / North_Beach_Track are used for two real sites:
#   - North_Beach_Track, Hb-vol, VOLCANIC (18 samples, 9R/9S) -> own volcanic site
#   - North_Beach + North_Beach_Track, Hf-cal, CALCARENITE     -> one merged site
md$site_clean <- as.character(md$site)
md$site_clean[md$site == "North_Beach_Track" & md$soil_type == "volcanic"]    <- "North_Beach_Track"
md$site_clean[md$site == "North_Beach_Track" & md$soil_type == "calcarenite"] <- "North_Beach"

# verify: every focal site single-substrate
foc <- md$group_chr %in% c("Hb-vol","Hf-vol","Hf-cal") & !is.na(md$group_chr)
chk <- table(md$site_clean[foc], md$soil_type[foc])
mixed <- rownames(chk)[rowSums(chk > 0) > 1]
if (length(mixed))
  stop("mixed-substrate site(s): ", paste(mixed, collapse=", "),
       "\n  (a merged site spans substrates -- do NOT merge across substrate)")
cat("[ok] site_clean: no mixed-substrate focal sites.\n")
ss <- unique(data.frame(site = md$site_clean[foc], soil = md$soil_type[foc]))
print(table(ss$soil)); cat("total focal sites:", nrow(ss), "\n")

# site counts per hypothesis subset
sub_sites <- function(groups) {
  k <- md$group_chr %in% groups & !is.na(md$group_chr) & md$compartment == "root" &
    md$sample_otu %in% colnames(vt_amf)
  length(unique(md$site_clean[k]))
}
cat(sprintf("H1b sites (Hb-vol+Hf-vol roots): %d\n", sub_sites(c("Hb-vol","Hf-vol"))))
cat(sprintf("H1c sites (Hf-vol+Hf-cal roots): %d\n", sub_sites(c("Hf-vol","Hf-cal"))))

# final focal tally
focsamp <- intersect(md$sample_otu[foc], colnames(vt_amf))
cat("focal samples retained:", length(focsamp), "\n")
print(table(md$compartment[match(focsamp, md$sample_otu)]))

# save canonical 8
save(vt_amf, asv_amf, amf, feat_tax, fam_col, make_bc, md, HYP_OUT,
     file = path.expand(WS))
cat("\n[done] finalized workspace saved:", WS, "\n")

# numbers in the text (parental samples) and Supp. Table 1
a   <- asv_amf[, focsamp, drop = FALSE]
a   <- a[rowSums(a) > 0, , drop = FALSE]
fv  <- vt_amf[, focsamp, drop = FALSE]
fv  <- fv[rowSums(fv) > 0, , drop = FALSE]
UNRES <- c("Glomerales_unresolved", "AMF_unresolved", "Unassigned")
ft  <- as.data.frame(feat_tax[!duplicated(feat_tax$feature), ]); rownames(ft) <- ft$feature
fams <- setdiff(unique(ft[rownames(fv), "family"]), c(UNRES, NA, ""))
cat(sprintf("\nAMF reads, parental samples: %s total, median %s per sample (n = %d)\n",
            format(sum(a), big.mark = ","), format(median(colSums(a)), big.mark = ","), ncol(a)))
cat(sprintf("AMF ASVs: %s | VTs: %d (of %d in all samples) | families: %d\n",
            format(nrow(a), big.mark = ","), nrow(fv), nrow(vt_amf), length(fams)))

am <- as.data.frame(amf)[match(rownames(a), amf$ASV_ID), ]
s1 <- data.frame(ASV_ID      = rownames(a),
                 VT          = am$feature,
                 VT_type     = ifelse(grepl("^LVT", am$feature), "local VT", "MaarjAM VT"),
                 VT_family   = ft[am$feature, "family"],
                 VT_genus    = ft[am$feature, "genus"],
                 ASV_family  = am$family_lsu,
                 ASV_genus   = am$genus_clean,
                 reads       = rowSums(a),
                 n_samples   = rowSums(a > 0),
                 stringsAsFactors = FALSE)
s1 <- s1[order(s1$VT, -s1$reads), ]
write.csv(s1, file.path(HYP_OUT, "TableS1_ASVs.csv"), row.names = FALSE)
cat("wrote", file.path(HYP_OUT, "TableS1_ASVs.csv"), "\n")
REOF
