#!/bin/bash

################################################################################
# SCRIPTS FOR THE DUAL RNA-SEQ ANALYSES IN BALDUCCI ET AL. (2026)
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
# SCRIPT 2: COUNT MATRICES
#
# Description:
#   Builds the AMF and palm count matrices from the Stage 1 outputs
#   (WP2_01_upstream_pipeline.sh). AMF: one count per read for the UniProt
#   accession of its best AMF hit. Palm: Salmon quantification of the trimmed
#   reads against the reference transcriptome, imported with tximport, then
#   filtered with edgeR's filterByExpr into the DESeqDataSet from which all
#   palm differential expression reads its counts.
#
#   All jobs ran on the Imperial College London HPC (PBS Pro). $PBS_O_WORKDIR
#   is the project working directory.
#
#   Software (HPC modules): Salmon 1.9.0 (Salmon/1.9.0-GCC-11.3.0);
#   DIAMOND 2.1.8 (DIAMOND/2.1.8-GCC-12.3.0); TransDecoder 5.7.1 (local
#   install, tools/transdecoder-5.7.1); eggNOG-mapper 2.1.12
#   (eggnog-mapper/2.1.12-foss-2023a);
#   R 4.4.2 with Bioconductor 3.20 (R-bundle-Bioconductor/3.20-foss-2024a-R-4.4.2):
#   data.table, tximport, DESeq2, edgeR
#
#   Order of execution
#     09  AMF accession count matrix from the annotated hits
#     10  decoy-aware Salmon index (transcriptome + genome as decoys)
#     11  Salmon quantification of all 30 libraries
#     12  tximport of the Salmon output -> palm count matrix (27 libraries)
#     13  filtered DESeqDataSet (filterByExpr) used by all palm DE
#     14  DIAMOND orthologue search for the symbiosis toolkit genes (H2a)
#     15  TransDecoder coding-region prediction for the palm transcripts
#     16  eggNOG-mapper functional annotation of the palm proteins
#     17-21  AMF orthologous-group map: eggNOG-mapper on every AMF accession
#            in two batches, merged at the Fungi level
#
#   Script names below are the release names; the name each script ran under
#   on the HPC is given beneath it. Output directory names are as run, because
#   the analyses (WP2_03_analysis.R) read from them.
#
# Input files required:
#   - 08b_tx_decoy2_annotated/Sample_<n>.annotated.tsv (Stage 1, step 08)
#   - 03_trimmed/Sample_<n>_R{1,2}_paired.fastq.gz (Stage 1, step 01)
#   - samples_01_merged.txt
#   - sample_metadata.tsv (library, species, soil, group, flag)
#   - transcriptome_MBE/final_transcriptome.fasta (H. forsteriana reference
#     transcriptome; external, see README)
#   - transcriptome_MBE/howea_forsteriana.min500.fasta.masked (H. forsteriana
#     draft genome, used as Salmon decoy; external, see README)
#   - meta_plant_genome/Mtruncatula_proteins.fasta (M. truncatula proteome,
#     MtrunA17r5.0)
#   - meta_plant_genome/toolkit12_proteins.fasta (Mateus et al. 2019 AM-induced
#     set, 13 Medicago proteins from NCBI)
#   - meta_plant_genome/toolkit_delaux_proteins.fasta (Delaux et al. 2013
#     symbiosis toolkit, 16 Medicago proteins)
#   - meta_plant_genome/eggnog_db/ (eggNOG database 5.0.2)
#   - meta_plant_genome/uniprot_glomeromycota.fasta (the 599,732 UniProt
#     Glomeromycota proteins)
#
# Output:
#   - 09_count_matrix/amf_count_matrix.tsv (314,245 accessions x 30 libraries)
#   - 22_host_counts/host_txi.rds (26,972 transcripts x 27 libraries)
#   - 23_host_DE/dds_wald.rds (24,918 transcripts after filterByExpr)
#   - 273a_toolkit_diamond/, 275a_delaux_diamond/ (toolkit orthologue hits)
#   - 21_host_annotation/host_eggnog.emapper.annotations (palm COG annotation)
#   - 171_og_map/amf_acc_og.tsv (AMF accession -> orthologous group)
################################################################################


# ==============================================================================
# 09_amf_count_matrix.pbs
# (HPC: Sandbox/0607_amf_count_matrix.pbs)
# ==============================================================================
# Assembles the AMF count matrix from the annotated DIAMOND hits: one read
# contributes one count to the UniProt accession of its best AMF hit.
# Accessions with zero counts in every library are dropped. Also writes
# library sizes.

#!/bin/bash
#PBS -N amf_count_matrix
#PBS -l select=1:ncpus=4:mem=64gb
#PBS -l walltime=04:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

module load tools/prod
module load R-bundle-Bioconductor/3.20-foss-2024a-R-4.4.2

IN_DIR="$PBS_O_WORKDIR/08b_tx_decoy2_annotated"
OUT_DIR="$PBS_O_WORKDIR/09_count_matrix"
mkdir -p "$OUT_DIR"

Rscript - <<'RSCRIPT'
suppressMessages(library(data.table))

in_dir  <- "09_count_matrix/../08b_tx_decoy2_annotated"
out_dir <- "09_count_matrix"
samples <- sprintf("Sample_%d", 1:30)

# --- per-sample accession counts (fragment-level; one row = one read) ---
agg <- rbindlist(lapply(samples, function(s){
  f <- file.path(in_dir, paste0(s, ".annotated.tsv"))
  stopifnot(file.exists(f))
  dt <- fread(f, header = FALSE, sep = "\t", select = 1L, col.names = "acc")
  out <- dt[, .(count = .N), by = acc]
  out[, sample := s]
  cat(sprintf("%s: %d reads, %d accessions\n", s, nrow(dt), nrow(out)))
  out[]
}))

# --- wide matrix: accession x 30 samples, missing = 0 ---
mat <- dcast(agg, acc ~ sample, value.var = "count", fill = 0L)
setcolorder(mat, c("acc", samples))

# drop rows that are zero across ALL samples (safe: never testable)
rs <- rowSums(as.matrix(mat[, ..samples]))
mat <- mat[rs > 0]

fwrite(mat, file.path(out_dir, "amf_count_matrix.tsv"), sep = "\t")
cat(sprintf("\nMatrix: %d accessions x %d samples\n", nrow(mat), length(samples)))

# --- library sizes for QC ---
lib <- data.table(sample = samples,
                  lib_size = colSums(as.matrix(mat[, ..samples])))
fwrite(lib, file.path(out_dir, "library_sizes.tsv"), sep = "\t")
RSCRIPT

echo "Done. Outputs in $OUT_DIR"


# ==============================================================================
# 10_salmon_index.pbs
# (HPC: Sandbox/16_salmon_index_decoy.pbs)
# ==============================================================================
# Builds a decoy-aware Salmon index. The gentrome is the reference
# transcriptome followed by the genome, with every genome sequence name
# listed as a decoy, so reads of genomic origin are not forced onto
# transcripts. --keepDuplicates retains identical transcript sequences.

#!/bin/bash
#PBS -N salmon_index_decoy
#PBS -l select=1:ncpus=16:mem=96gb
#PBS -l walltime=08:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

module load tools/prod
module load Salmon/1.9.0-GCC-11.3.0

REF_DIR="$PBS_O_WORKDIR/transcriptome_MBE"
TRANSCRIPTOME="$REF_DIR/final_transcriptome.fasta"
GENOME="$REF_DIR/howea_forsteriana.min500.fasta.masked"

BUILD_DIR="$PBS_O_WORKDIR/16_salmon_index"
INDEX_DIR="$BUILD_DIR/howea_decoy_index"
mkdir -p "$BUILD_DIR"

GENTROME="$BUILD_DIR/gentrome.fasta"
DECOYS="$BUILD_DIR/decoys.txt"

echo "Transcriptome: $TRANSCRIPTOME"
echo "Genome (decoy): $GENOME"
[[ -s "$TRANSCRIPTOME" ]] || { echo "ERROR: missing transcriptome: $TRANSCRIPTOME"; exit 1; }
[[ -s "$GENOME" ]]        || { echo "ERROR: missing genome: $GENOME"; exit 1; }

# --- decoys.txt = names of all genome sequences (the decoy set) ---
if [[ ! -s "$DECOYS" ]]; then
    echo "==> Extracting genome sequence names as decoys..."
    grep '^>' "$GENOME" | sed 's/^>//; s/[[:space:]].*//' > "$DECOYS"
fi
echo "Decoy sequences: $(wc -l < "$DECOYS")"

# --- gentrome = transcriptome followed by genome (order matters: txome first) ---
if [[ ! -s "$GENTROME" ]]; then
    echo "==> Concatenating transcriptome + genome -> gentrome..."
    cat "$TRANSCRIPTOME" "$GENOME" > "$GENTROME"
fi
echo "Gentrome size: $(du -h "$GENTROME" | cut -f1)"

# --- build index ---
echo "==> Building decoy-aware Salmon index..."
salmon index \
  --threads 16 \
  --transcripts "$GENTROME" \
  --decoys "$DECOYS" \
  --index "$INDEX_DIR" \
  --keepDuplicates

echo "Salmon decoy-aware index built at: $INDEX_DIR"


# ==============================================================================
# 11_salmon_quant.pbs
# (HPC: Sandbox/17_salmon_quant.pbs)
# ==============================================================================
# Array job quantifying all 30 trimmed libraries against the decoy-aware index.
# Selective alignment with automatic library-type detection, and GC and
# sequence bias correction.

#!/bin/bash
#PBS -N salmon_quant_host
#PBS -J 0-29
#PBS -l select=1:ncpus=16:mem=48gb
#PBS -l walltime=08:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

module load tools/prod
module load Salmon/1.9.0-GCC-11.3.0

INDEX_DIR="$PBS_O_WORKDIR/16_salmon_index/howea_decoy_index"
SAMPLE_LIST="$PBS_O_WORKDIR/samples_01_merged.txt"
TRIM_DIR="$PBS_O_WORKDIR/03_trimmed"
OUT_BASE="$PBS_O_WORKDIR/17_salmon_quant"
mkdir -p "$OUT_BASE"

[[ -d "$INDEX_DIR" ]]   || { echo "ERROR: missing index: $INDEX_DIR (run 10 first)"; exit 1; }
[[ -s "$SAMPLE_LIST" ]] || { echo "ERROR: missing sample list: $SAMPLE_LIST"; exit 1; }

sample=$(sed -n "$((PBS_ARRAY_INDEX+1))p" "$SAMPLE_LIST")
[[ -n "${sample:-}" ]] || { echo "ERROR: no sample for index $PBS_ARRAY_INDEX"; exit 1; }

R1="$TRIM_DIR/${sample}_R1_paired.fastq.gz"
R2="$TRIM_DIR/${sample}_R2_paired.fastq.gz"
OUTDIR="$OUT_BASE/${sample}"

[[ -s "$R1" ]] || { echo "ERROR: missing R1: $R1"; exit 1; }
[[ -s "$R2" ]] || { echo "ERROR: missing R2: $R2"; exit 1; }

echo "=============================="
echo "Sample : $sample  (array $PBS_ARRAY_INDEX)"
echo "R1     : $R1"
echo "R2     : $R2"
echo "Index  : $INDEX_DIR"
echo "Out    : $OUTDIR"
echo "=============================="

# --validateMappings: selective alignment (accuracy); -l A: auto-detect library type
# --gcBias / --seqBias: correct common technical biases
salmon quant \
  --index "$INDEX_DIR" \
  --libType A \
  --mates1 "$R1" \
  --mates2 "$R2" \
  --threads 16 \
  --validateMappings \
  --gcBias \
  --seqBias \
  --output "$OUTDIR"

echo "Mapping rate for $sample:"
grep -i "mapping rate" "$OUTDIR/logs/salmon_quant.log" || true
echo "Done: $sample"


# ==============================================================================
# 12_palm_tximport.pbs
# (HPC: Sandbox/22_host_tximport.pbs)
# ==============================================================================
# Imports the Salmon output at transcript level with tximport and writes the
# palm count matrix. Three libraries are excluded as host-mapping failures:
# Sample_20 (0.26% host mapping), Sample_22 (0.35%) and Sample_30 (3.1%),
# leaving 27 libraries. The saved txi object carries the transcript length
# offsets used by DESeq2 downstream.

#!/bin/bash
#PBS -N host_tximport
#PBS -l select=1:ncpus=4:mem=32gb
#PBS -l walltime=02:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

module load tools/prod
module load R-bundle-Bioconductor/3.20-foss-2024a-R-4.4.2

QUANT_DIR="$PBS_O_WORKDIR/17_salmon_quant"
META="$PBS_O_WORKDIR/sample_metadata.tsv"
OUT_DIR="$PBS_O_WORKDIR/22_host_counts"
mkdir -p "$OUT_DIR"

Rscript - <<'RSCRIPT'
suppressMessages({ library(tximport) })

quant_dir <- file.path(getwd(), "17_salmon_quant")
meta_file <- file.path(getwd(), "sample_metadata.tsv")
out_dir   <- file.path(getwd(), "22_host_counts")

meta <- read.delim(meta_file, check.names = FALSE)
rownames(meta) <- meta$sample

# --- host-mapping QC gate: exclude libraries with near-zero host signal ---
# (from Salmon mapping rates: Sample_20 0.26%, Sample_22 0.35%, Sample_30 3.1%)
failed <- c("Sample_20", "Sample_22", "Sample_30")
cat("Excluding failed host libraries (<10% host mapping):\n")
print(failed)

all_samples  <- meta$sample
keep_samples <- setdiff(all_samples, failed)
cat(sprintf("Keeping %d of %d samples\n", length(keep_samples), length(all_samples)))

# --- locate quant.sf files ---
files <- file.path(quant_dir, keep_samples, "quant.sf")
names(files) <- keep_samples
missing <- files[!file.exists(files)]
if (length(missing) > 0) {
  cat("WARNING: missing quant.sf for:\n"); print(names(missing))
  files <- files[file.exists(files)]
  keep_samples <- names(files)
}
cat(sprintf("Importing %d quant.sf files\n", length(files)))

# --- transcript-level import (assembly is near-unique; no gene collapse needed) ---
txi <- tximport(files, type = "salmon", txOut = TRUE)

cat(sprintf("Imported: %d transcripts x %d samples\n",
            nrow(txi$counts), ncol(txi$counts)))

# --- save txi (for DESeqDataSetFromTximport, uses length offset) ---
saveRDS(txi, file.path(out_dir, "host_txi.rds"))

# --- also write a plain count matrix + TPM for inspection ---
cnt <- data.frame(transcript = rownames(txi$counts),
                  round(txi$counts), check.names = FALSE)
write.table(cnt, file.path(out_dir, "host_transcript_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

tpm <- data.frame(transcript = rownames(txi$abundance),
                  round(txi$abundance, 3), check.names = FALSE)
write.table(tpm, file.path(out_dir, "host_transcript_tpm.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# --- QC summary ---
libsize <- colSums(txi$counts)
detected <- colSums(txi$counts >= 1)
qc <- data.frame(sample = names(libsize),
                 lib_size = round(libsize),
                 transcripts_detected = detected,
                 group = meta[names(libsize), "group"])
qc <- qc[order(qc$lib_size), ]
write.table(qc, file.path(out_dir, "host_qc_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n=== Per-sample QC (sorted by library size) ===\n")
print(qc, row.names = FALSE)

# how many transcripts are non-trivially expressed?
rs <- rowSums(txi$counts)
cat(sprintf("\nTranscripts with rowsum >=10: %d / %d\n",
            sum(rs >= 10), length(rs)))
cat(sprintf("Transcripts all-zero across kept samples: %d\n", sum(rs == 0)))

cat("\nWrote host_txi.rds, counts, tpm, qc to 22_host_counts/\n")
RSCRIPT

echo "Done."


# ==============================================================================
# 13_palm_filter.pbs
# (HPC: Sandbox/23_host_DE.pbs)
# ==============================================================================
# Builds the DESeqDataSet from the tximport object and applies edgeR's
# group-aware expression filter (filterByExpr), which retains 24,918 of 26,972
# transcripts. The saved dds_wald.rds is the object that all palm analyses
# read counts from (WP2_03_analysis.R, from step 22 on), so this filter
# defines the transcript set underlying every palm result.

#!/bin/bash
#PBS -N host_filter
#PBS -l select=1:ncpus=4:mem=48gb
#PBS -l walltime=03:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

module load tools/prod
module load R-bundle-Bioconductor/3.20-foss-2024a-R-4.4.2

OUT_DIR="$PBS_O_WORKDIR/23_host_DE"
mkdir -p "$OUT_DIR"

Rscript - <<'RSCRIPT'
suppressMessages({
  library(DESeq2)
  library(tximport)
  library(edgeR)
})

txi_file  <- file.path(getwd(), "22_host_counts", "host_txi.rds")
meta_file <- file.path(getwd(), "sample_metadata.tsv")
out_dir   <- file.path(getwd(), "23_host_DE")

stopifnot(file.exists(txi_file), file.exists(meta_file))
txi <- readRDS(txi_file)

meta <- read.delim(meta_file, check.names = FALSE)
rownames(meta) <- meta$sample

# align metadata to txi column order
samples <- colnames(txi$counts)
cd <- meta[samples, , drop = FALSE]
stopifnot(all(rownames(cd) == samples))
cd$group <- factor(cd$group, levels = c("for_cal", "for_vol", "bel_vol", "hybrid"))
cat("Group sizes in fit:\n"); print(table(cd$group))

# --- build DESeqDataSet from tximport (uses transcript-length offset) ---
dds <- DESeqDataSetFromTximport(txi, colData = cd, design = ~ group)

# --- group-aware expression filter ---
keep <- filterByExpr(counts(dds), group = cd$group)
dds  <- dds[keep, ]
cat(sprintf("Testable transcripts after filterByExpr: %d / %d\n",
            nrow(dds), length(keep)))

# --- build normalizationFactors from tximport transcript lengths, then disperse ---
dds <- estimateSizeFactors(dds)   # for tximport objects this sets the length-based offset
dds <- estimateDispersions(dds)

# --- Wald fit against shared dispersion ---
ddw <- nbinomWaldTest(dds)

# --- save fitted object for downstream ---
saveRDS(ddw, file.path(out_dir, "dds_wald.rds"))

cat("\nWrote dds_wald.rds to 23_host_DE/\n")
RSCRIPT

echo "Done."


# ==============================================================================
# 14_toolkit_diamond.pbs
# (HPC: 273a_toolkit_diamond.pbs and 275a_delaux_diamond.pbs)
# ==============================================================================
# Orthologue search for the two symbiosis gene sets (H2a). (1) Each set of
# Medicago truncatula toolkit proteins is mapped onto the M. truncatula
# proteome (MtrunA17r5.0) by blastp: the 12 AM-induced genes of Mateus et al.
# 2019 (13 accessions; Lec5 and Lec7 separately) and the 16-gene symbiosis
# toolkit of Delaux et al. 2013. (2) The palm transcriptome is searched against
# the same proteome by blastx. Step 25 (WP2_03_analysis.R) then calls a palm transcript a toolkit
# orthologue if its best Medicago hit is one of the toolkit entries. The two
# sets share the proteome and the palm search, so the blastx output is linked
# into the second set's folder rather than recomputed.

#!/bin/bash
#PBS -N toolkit_diamond
#PBS -l select=1:ncpus=16:mem=32gb
#PBS -l walltime=04:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"
module load tools/prod
module load DIAMOND/2.1.8-GCC-12.3.0

OUT1=273a_toolkit_diamond; mkdir -p "$OUT1/tmp"     # Mateus set + palm blastx
OUT2=275a_delaux_diamond;  mkdir -p "$OUT2/tmp"     # Delaux set
QUERY=transcriptome_MBE/final_transcriptome.fasta
PROT=meta_plant_genome/Mtruncatula_proteins.fasta
TK_MATEUS=meta_plant_genome/toolkit12_proteins.fasta
TK_DELAUX=meta_plant_genome/toolkit_delaux_proteins.fasta
DB=$OUT1/Mtruncatula_proteins

for f in "$QUERY" "$PROT" "$TK_MATEUS" "$TK_DELAUX"; do [[ -s "$f" ]] || { echo "Missing $f"; exit 1; }; done
echo "Mateus proteins: $(grep -c '^>' $TK_MATEUS)  (expect 13: 12 genes, Lec5+Lec7)"
echo "Delaux proteins: $(grep -c '^>' $TK_DELAUX)  (expect 16)"
echo "proteome:        $(grep -c '^>' $PROT)"

[[ -s "$DB.dmnd" ]] || diamond makedb --in "$PROT" --db "$DB" --threads 16

# (1) which proteome entry is each toolkit protein
diamond blastp --db "$DB" --query "$TK_MATEUS" --out "$OUT1/toolkit12_vs_proteome.tsv" \
  --outfmt 6 qseqid sseqid pident length evalue bitscore qcovhsp scovhsp \
  --max-target-seqs 5 --evalue 1e-10 --sensitive --threads 16 --tmpdir "$OUT1/tmp"

diamond blastp --db "$DB" --query "$TK_DELAUX" --out "$OUT2/delaux_vs_proteome.tsv" \
  --outfmt 6 qseqid sseqid pident length evalue bitscore qcovhsp scovhsp \
  --max-target-seqs 5 --evalue 1e-10 --sensitive --threads 16 --tmpdir "$OUT2/tmp"

# (2) palm transcripts vs proteome, shared by both sets
diamond blastx --db "$DB" --query "$QUERY" --out "$OUT1/palm_vs_medicago.tsv" \
  --outfmt 6 qseqid sseqid pident length evalue bitscore qcovhsp scovhsp \
  --max-target-seqs 5 --evalue 1e-10 --sensitive --threads 16 --tmpdir "$OUT1/tmp"
ln -sf "$PBS_O_WORKDIR/$OUT1/palm_vs_medicago.tsv" "$OUT2/palm_vs_medicago.tsv"

echo "Mateus->proteome hits: $(wc -l < $OUT1/toolkit12_vs_proteome.tsv)"
echo "Delaux->proteome hits: $(wc -l < $OUT2/delaux_vs_proteome.tsv)"
echo "palm->proteome hits:   $(wc -l < $OUT1/palm_vs_medicago.tsv)"
echo "Done"


# ==============================================================================
# 15_transdecoder.pbs
# (HPC: run interactively; commands reconstructed from TransDecoder's own logs
#  in 21_host_annotation/final_transcriptome.fasta.transdecoder_dir/
#  __checkpoints_*/pipeliner.*.cmds)
# ==============================================================================
# Predicts the coding region of each palm transcript with TransDecoder 5.7.1
# (local install in tools/), as input to eggNOG-mapper (16). No homology
# evidence (Pfam or BLAST) was used. --single_best_only keeps one ORF per
# transcript: 26,833 ORFs from 26,833 transcripts.

#!/bin/bash
#PBS -N transdecoder
#PBS -l select=1:ncpus=1:mem=16gb
#PBS -l walltime=08:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

TD="$PBS_O_WORKDIR/tools/transdecoder-5.7.1"
mkdir -p 21_host_annotation
cp transcriptome_MBE/final_transcriptome.fasta 21_host_annotation/
cd 21_host_annotation

"$TD/TransDecoder.LongOrfs" -t final_transcriptome.fasta
"$TD/TransDecoder.Predict"  -t final_transcriptome.fasta --single_best_only

echo "ORFs: $(grep -c '^>' final_transcriptome.fasta.transdecoder.pep)"


# ==============================================================================
# 16_eggnog_mapper.pbs
# (HPC: command as recorded by eggNOG-mapper in the header of
#  21_host_annotation/host_eggnog.emapper.annotations)
# ==============================================================================
# Functional annotation of the palm proteins from 15 with eggNOG-mapper 2.1.12
# against the eggNOG 5.0.2 database (DIAMOND search mode, automatic taxonomic
# scope). The COG categories in the
# output are used in the functional-composition analyses (WP2_03_analysis.R).

#!/bin/bash
#PBS -N eggnog_host
#PBS -l select=1:ncpus=32:mem=64gb
#PBS -l walltime=24:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

module load tools/prod
module load eggnog-mapper/2.1.12-foss-2023a

emapper.py --cpu 32 \
  -i 21_host_annotation/final_transcriptome.fasta.transdecoder.pep \
  --itype proteins \
  -o host_eggnog \
  --output_dir 21_host_annotation \
  --data_dir meta_plant_genome/eggnog_db \
  --override \
  --tax_scope auto


# ==============================================================================
# 17_amf_eggnog_prep_expressed.sh
# (HPC: 68_prep_amf_chunks.sh)
# ==============================================================================
# AMF orthologous groups, part 1 of 5. Run on the login node. eggNOG-mapper
# annotated every AMF accession in the count matrix (314,245) in two batches;
# this first batch takes the accessions with at least 10 reads in at least 4
# libraries, a split that only sets the order of annotation (the second batch,
# 19, takes all the rest). Extracts their protein sequences from the UniProt
# Glomeromycota FASTA and splits them into 10 chunks.

#!/bin/bash
set -euo pipefail

module load tools/prod
module load R-bundle-Bioconductor/3.20-foss-2024a-R-4.4.2

OUT="$(pwd)/68_amf_eggnog_full"
NCHUNK=10
mkdir -p "$OUT/chunks"

echo "==> Collecting expressed AMF accessions (>=10 counts in >=4 samples, any group)..."
Rscript - "$OUT" <<'RS'
suppressMessages(library(data.table))
OUT <- commandArgs(TRUE)[1]
dt  <- fread("09_count_matrix/amf_count_matrix.tsv")
acc <- dt[[1]]; m <- as.matrix(dt[,-1,with=FALSE]); rownames(m) <- acc
keep <- rownames(m)[rowSums(m >= 10) >= 4]
writeLines(keep, file.path(OUT, "expressed_accessions.txt"))
cat(sprintf("Expressed accessions: %d of %d\n", length(keep), nrow(m)))
RS

echo "==> Extracting protein sequences..."
Rscript - "$OUT" <<'RS'
OUT <- commandArgs(TRUE)[1]
acc <- readLines(file.path(OUT, "expressed_accessions.txt"))
fa  <- readLines("meta_plant_genome/uniprot_glomeromycota.fasta")
hdr <- grep("^>", fa)
ids <- sub("^>(sp|tr)\\|([^|]+)\\|.*", "\\2", fa[hdr])
plain <- ids == fa[hdr]
ids[plain] <- sub("^>([^ ]+).*", "\\1", fa[hdr][plain])
starts <- hdr; ends <- c(hdr[-1]-1, length(fa))
sel <- which(ids %in% acc)
con <- file(file.path(OUT, "amf_all_proteins.faa"), "w")
for (i in sel) writeLines(c(paste0(">", ids[i]), fa[(starts[i]+1):ends[i]]), con)
close(con)
cat(sprintf("Extracted %d of %d accessions\n", length(sel), length(acc)))
RS

N=$(grep -c '^>' "$OUT/amf_all_proteins.faa")
echo "Total proteins: $N"

echo "==> Splitting into $NCHUNK chunks..."
awk -v out="$OUT/chunks" -v n="$NCHUNK" -v total="$N" '
  /^>/ { c++; chunk = int((c-1) * n / total); file = sprintf("%s/chunk_%02d.faa", out, chunk) }
  { print > file }
' "$OUT/amf_all_proteins.faa"

ls -la "$OUT/chunks"
echo
echo "Now submit:  qsub 68_amf_eggnog_full.pbs"


# ==============================================================================
# 18_amf_eggnog_expressed.pbs
# (HPC: 68_amf_eggnog_full.pbs)
# ==============================================================================
# AMF orthologous groups, part 2 of 5. eggNOG-mapper 2.1.12 (eggNOG 5.0.2) on
# the 10 chunks from 17, as a PBS array.

#!/bin/bash
#PBS -N amf_eggnog_full
#PBS -J 0-9
#PBS -l select=1:ncpus=8:mem=16gb
#PBS -l walltime=04:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

module load tools/prod
module load eggnog-mapper/2.1.12-foss-2023a

EGGDB="$PBS_O_WORKDIR/meta_plant_genome/eggnog_db"
DIR="$PBS_O_WORKDIR/68_amf_eggnog_full"
CHUNK=$(printf "chunk_%02d" "$PBS_ARRAY_INDEX")
IN="$DIR/chunks/${CHUNK}.faa"
OUTD="$DIR/out_${CHUNK}"
mkdir -p "$OUTD"

[[ -s "$IN" ]] || { echo "ERROR: missing $IN (run 68_prep_amf_chunks.sh first)"; exit 1; }
echo "Chunk $CHUNK : $(grep -c '^>' "$IN") proteins"
echo "Started = $(date)"

emapper.py \
  -i "$IN" \
  --itype proteins \
  --data_dir "$EGGDB" \
  -o "$CHUNK" \
  --output_dir "$OUTD" \
  --cpu 8 \
  --override

echo "Finished = $(date)"
echo "Done: $CHUNK -> $OUTD/${CHUNK}.emapper.annotations"


# ==============================================================================
# 19_amf_eggnog_prep_remainder.sh
# (HPC: 170_prep_eggnog_remainder.sh)
# ==============================================================================
# AMF orthologous groups, part 3 of 5. Run on the login node. Extracts every
# matrix accession not annotated in 18 and splits them into 20 chunks. No
# expression threshold: orthologous-group membership is a property of the
# protein, not of its read count.

#!/bin/bash
set -euo pipefail

DIR="$(pwd)/170_eggnog_remainder"
FASTA="meta_plant_genome/uniprot_glomeromycota.fasta"
MATRIX="09_count_matrix/amf_count_matrix.tsv"
PREV="68_amf_eggnog_full/expressed_accessions.txt"
NCHUNK=20

mkdir -p "$DIR/chunks"

[[ -s "$FASTA"  ]] || { echo "ERROR: missing $FASTA";  exit 1; }
[[ -s "$MATRIX" ]] || { echo "ERROR: missing $MATRIX"; exit 1; }
[[ -s "$PREV"   ]] || { echo "ERROR: missing $PREV";   exit 1; }

echo "==> Deriving remainder accessions..."
cut -f1 "$MATRIX" | tail -n +2 | LC_ALL=C sort -u > "$DIR/all_accessions.txt"
LC_ALL=C sort -u "$PREV" > "$DIR/prev_accessions.txt"
LC_ALL=C comm -23 "$DIR/all_accessions.txt" "$DIR/prev_accessions.txt" \
  > "$DIR/remainder_accessions.txt"

N_ALL=$(wc -l < "$DIR/all_accessions.txt")
N_PREV=$(wc -l < "$DIR/prev_accessions.txt")
N_REM=$(wc -l < "$DIR/remainder_accessions.txt")
echo "    matrix accessions : $N_ALL"
echo "    already annotated : $N_PREV"
echo "    remainder         : $N_REM"

if (( N_PREV + N_REM != N_ALL )); then
    echo "ERROR: $N_PREV + $N_REM != $N_ALL — the 68 set is not a subset of the matrix"
    exit 1
fi

echo "==> Extracting protein sequences (single awk pass)..."
awk -v want_file="$DIR/remainder_accessions.txt" '
BEGIN {
    while ((getline line < want_file) > 0) if (line != "") want[line] = 1
}
/^>/ {
    h = substr($0, 2)
    if (h ~ /^(sp|tr)\|/) { split(h, a, "|"); id = a[2] }
    else                  { split(h, a, " "); id = a[1] }
    keep = (id in want)
    if (keep) { print ">" id; n++ }
    next
}
keep { print }
END { printf "    extracted %d sequences\n", n > "/dev/stderr" }
' "$FASTA" > "$DIR/amf_remainder_proteins.faa"

N_FA=$(grep -c '^>' "$DIR/amf_remainder_proteins.faa")
echo "    fasta records     : $N_FA"

if (( N_FA != N_REM )); then
    echo "ERROR: extracted $N_FA of $N_REM requested accessions."
    echo "       Missing accessions are not in $FASTA — investigate before proceeding."
    awk '/^>/{print substr($0,2)}' "$DIR/amf_remainder_proteins.faa" \
      | LC_ALL=C sort -u > "$DIR/extracted_ids.txt"
    LC_ALL=C comm -23 "$DIR/remainder_accessions.txt" "$DIR/extracted_ids.txt" \
      > "$DIR/missing_from_fasta.txt"
    echo "       Wrote $DIR/missing_from_fasta.txt"
    exit 1
fi

echo "==> Splitting into $NCHUNK chunks (~$((N_FA / NCHUNK)) proteins each)..."
awk -v out="$DIR/chunks" -v n="$NCHUNK" -v total="$N_FA" '
  /^>/ { c++; chunk = int((c-1) * n / total)
         file = sprintf("%s/chunk_%02d.faa", out, chunk) }
  { print > file }
' "$DIR/amf_remainder_proteins.faa"

echo
grep -c '^>' "$DIR"/chunks/*.faa
echo
echo "Now submit:  qsub 170_eggnog_remainder.pbs"


# ==============================================================================
# 20_amf_eggnog_remainder.pbs
# (HPC: 170_eggnog_remainder.pbs)
# ==============================================================================
# AMF orthologous groups, part 4 of 5. The same eggNOG-mapper call as 18, on
# the 20 chunks from 19.

#!/bin/bash
#PBS -N amf_eggnog_rem
#PBS -J 0-19
#PBS -l select=1:ncpus=8:mem=16gb
#PBS -l walltime=08:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

module load tools/prod
module load eggnog-mapper/2.1.12-foss-2023a

EGGDB="$PBS_O_WORKDIR/meta_plant_genome/eggnog_db"
DIR="$PBS_O_WORKDIR/170_eggnog_remainder"
CHUNK=$(printf "chunk_%02d" "$PBS_ARRAY_INDEX")
IN="$DIR/chunks/${CHUNK}.faa"
OUTD="$DIR/out_${CHUNK}"
mkdir -p "$OUTD"

[[ -s "$IN" ]] || { echo "ERROR: missing $IN (run 170_prep_eggnog_remainder.sh first)"; exit 1; }
[[ -d "$EGGDB" ]] || { echo "ERROR: missing eggNOG db: $EGGDB"; exit 1; }

echo "Chunk $CHUNK : $(grep -c '^>' "$IN") proteins"
echo "Started = $(date)"

emapper.py \
  -i "$IN" \
  --itype proteins \
  --data_dir "$EGGDB" \
  -o "$CHUNK" \
  --output_dir "$OUTD" \
  --cpu 8 \
  --override

echo "Finished = $(date)"
echo "Done: $CHUNK -> $OUTD/${CHUNK}.emapper.annotations"


# ==============================================================================
# 21_amf_og_map.sh
# (HPC: 171_build_og_map.sh)
# ==============================================================================
# AMF orthologous groups, part 5 of 5. Run on the login node (~1 min). Merges
# the annotations from 18 and 20 into one accession -> orthologous group map,
# taking the group at a fixed taxonomic level (4751, Fungi) so that units are
# comparable across proteins (the narrowest annotated level, max_annot_lvl,
# differs between proteins). Stops if any chunk is missing or if an accession
# maps to more than one group.

#!/bin/bash
set -euo pipefail
shopt -s nullglob

OUT="$(pwd)/171_og_map"
LEVEL_ID=4751
LEVEL_NAME=Fungi
MATRIX="09_count_matrix/amf_count_matrix.tsv"

N_EXPECT_68=10
N_EXPECT_170=20

mkdir -p "$OUT"

ANN_68=(68_amf_eggnog_full/out_chunk_*/*.emapper.annotations)
ANN_170=(170_eggnog_remainder/out_chunk_*/*.emapper.annotations)

echo "==> Annotation files"
printf '    68  (expressed set) : %d of %d\n' "${#ANN_68[@]}"  "$N_EXPECT_68"
printf '    170 (remainder)     : %d of %d\n' "${#ANN_170[@]}" "$N_EXPECT_170"

if (( ${#ANN_68[@]} != N_EXPECT_68 || ${#ANN_170[@]} != N_EXPECT_170 )); then
    echo
    echo "STOP: not all chunks have finished. Building the map now would define"
    echo "      the OG universe from a partial annotation set."
    echo
    echo "      Check with:  qstat -t <jobid>"
    echo "      Chunks still missing from 170:"
    for i in $(seq -w 0 $((N_EXPECT_170 - 1))); do
        f="170_eggnog_remainder/out_chunk_${i}/chunk_${i}.emapper.annotations"
        [[ -s "$f" ]] || echo "        chunk_${i}"
    done
    exit 1
fi

ANN=("${ANN_68[@]}" "${ANN_170[@]}")

echo "==> Checking each file terminated cleanly..."
BAD=0
for f in "${ANN[@]}"; do
    # emapper writes a '## Total time' trailer on clean exit
    if ! tail -5 "$f" | grep -q '^##'; then
        echo "    WARNING: no trailer in $f — may be truncated"
        BAD=$((BAD + 1))
    fi
done
(( BAD == 0 )) && echo "    all ${#ANN[@]} files have a trailer"

echo "==> Extracting accession -> OG at ${LEVEL_ID}|${LEVEL_NAME}..."
{
  printf 'accession\tog\n'
  cat "${ANN[@]}" \
  | awk -F'\t' -v lvl="@${LEVEL_ID}|${LEVEL_NAME}" '
      /^#/ { next }
      NF < 5 { next }
      {
        n = split($5, a, ",")
        for (i = 1; i <= n; i++) {
          if (substr(a[i], length(a[i]) - length(lvl) + 1) == lvl) {
            split(a[i], b, "@")
            print $1 "\t" b[1]
            next
          }
        }
      }
    ' \
  | LC_ALL=C sort -u
} > "$OUT/amf_acc_og.tsv"

echo "==> Checking the mapping is many-to-one..."
DUP=$(tail -n +2 "$OUT/amf_acc_og.tsv" | cut -f1 | LC_ALL=C uniq -d | wc -l)
if (( DUP != 0 )); then
    echo "ERROR: $DUP accessions carry more than one ${LEVEL_NAME}-level OG."
    echo "       Summing counts per OG assumes disjoint units."
    tail -n +2 "$OUT/amf_acc_og.tsv" | cut -f1 | LC_ALL=C uniq -d \
      > "$OUT/accessions_with_multiple_og.txt"
    echo "       Wrote $OUT/accessions_with_multiple_og.txt"
    exit 1
fi
echo "    0 accessions with >1 OG — units are disjoint"

echo "==> Coverage report..."
cut -f1 "$MATRIX" | tail -n +2 | LC_ALL=C sort -u > "$OUT/.all_acc"
tail -n +2 "$OUT/amf_acc_og.tsv" | cut -f1 | LC_ALL=C sort -u > "$OUT/.og_acc"

N_ALL=$(wc -l < "$OUT/.all_acc")
N_OG=$(wc -l < "$OUT/.og_acc")
N_UNITS=$(tail -n +2 "$OUT/amf_acc_og.tsv" | cut -f2 | LC_ALL=C sort -u | wc -l)
LC_ALL=C comm -23 "$OUT/.all_acc" "$OUT/.og_acc" > "$OUT/accessions_without_og.txt"
N_NONE=$(wc -l < "$OUT/accessions_without_og.txt")

{
  printf 'metric\tvalue\n'
  printf 'accessions_in_count_matrix\t%s\n' "$N_ALL"
  printf 'accessions_with_%s_OG\t%s\n' "$LEVEL_NAME" "$N_OG"
  printf 'accessions_without_OG\t%s\n' "$N_NONE"
  printf 'coverage_fraction\t%.4f\n' "$(awk -v a="$N_OG" -v b="$N_ALL" 'BEGIN{print a/b}')"
  printf 'distinct_OG_units\t%s\n' "$N_UNITS"
  printf 'median_accessions_per_OG\t%s\n' \
    "$(tail -n +2 "$OUT/amf_acc_og.tsv" | cut -f2 | LC_ALL=C sort | uniq -c \
       | awk '{print $1}' | LC_ALL=C sort -n \
       | awk '{v[NR]=$1} END{print (NR%2) ? v[(NR+1)/2] : (v[NR/2]+v[NR/2+1])/2}')"
} > "$OUT/og_coverage.tsv"

rm -f "$OUT/.all_acc" "$OUT/.og_acc"

echo
column -t -s $'\t' "$OUT/og_coverage.tsv"
echo
echo "Map      : $OUT/amf_acc_og.tsv"
echo "Coverage : $OUT/og_coverage.tsv"
echo "Unmapped : $OUT/accessions_without_og.txt"
