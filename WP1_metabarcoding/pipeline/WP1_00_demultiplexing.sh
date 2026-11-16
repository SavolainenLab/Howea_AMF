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
# SCRIPT 0: DEMULTIPLEXING
#
# Description:
#   Demultiplexes the PacBio HiFi amplicon reads (partial SSU-ITS-partial LSU,
#   ~2.5-3.0 kb; primers NS31_Glo3 / LSUmBr) first by sample (pool barcodes) and
#   then by compartment (root/soil barcodes), and converts the result to one
#   FASTQ per sample x compartment. The output, analysis/00_raw (556 FASTQs),
#   is the input to Stage 1 (WP1_01_qc_denoising.sh).
#
#   All jobs ran on the Imperial College London HPC (PBS Pro). Paths are relative
#   to the project directory, $HOME/WP1.
#
#   Sequencing: PacBio Sequel IIe, three barcoded pools, one SMRT Cell each.
#   HiFi (CCS) reads were generated on-instrument; the input to this pipeline is
#   the per-cell *.hifi_reads.bam.
#     Pool 1  m64157e_240123_205551
#     Pool 2  m64157e_240125_060443
#     Pool 3  m64157e_240126_151619
#
#   Software (~/anaconda3, env base): lima 2.13.0, samtools 1.6
#
#   Order of execution
#     00a  lima demultiplexing, pool 1
#     00b  lima demultiplexing, pool 2
#     00c  lima demultiplexing, pool 3
#     00d  rename per-sample BAMs and collect all pools into combined/bam
#     00e  strip carriage returns from the collected file names
#     00f  lima demultiplexing of each sample BAM into ROOT and SOIL
#     00g  per-sample ROOT/SOIL BAM to FASTQ (564 files)
#     00h  link the sample FASTQs into analysis/00_raw (556 files)
#
# Input files required:
#   - PacBio HiFi reads, one per SMRT Cell (*.hifi_reads.bam; pools 1-3)
#   - config/barcodes_pool1.fasta, barcodes_pool2.fasta, barcodes_pool3.fasta
#   - config/pool1_samples.csv, pool2_samples.csv, pool3_samples.csv
#   - config/barcodes_root-soil.fa
#
# Output:
#   - analysis/00_raw/*.fastq (556 sample x compartment FASTQs)
################################################################################


# ==============================================================================
# 00a_run_lima_pool1.pbs
# ==============================================================================
# Demultiplexes the pool 1 HiFi reads by asymmetric barcode pair with lima.
# Output BAMs are named by sample from the biosample CSV (--split-named);
# reads without a barcode are kept separately (--store-unbarcoded); clipped
# barcode sequences are written out (--dump-clips); and the BioSample UUIDs
# from the CSV are carried into the output BAM headers (-U,
# --reuse-biosample-uuids, which requires output splitting).

#!/bin/bash
#PBS -N lima_pool1
#PBS -lselect=1:ncpus=16:mem=64gb
#PBS -lwalltime=08:00:00

# Load conda
eval "$(~/anaconda3/bin/conda shell.bash hook)"
conda activate base

# --- INPUTS ---
POOL_DIR=$HOME/WP1/1
INPUT_BAM=$POOL_DIR/m64157e_240123_205551.hifi_reads.bam
BARCODES=$HOME/WP1/barcodes_pool1.fasta
SAMPLE_CSV=$POOL_DIR/pool1_samples.csv

# --- OUTPUT DIR ---
OUTDIR=$POOL_DIR/split
mkdir -p $OUTDIR

cd $OUTDIR

echo "Running LIMA for Pool 1..."
lima \
    "$INPUT_BAM" \
    "$BARCODES" \
    pool1_demux.bam \
    --biosample-csv "$SAMPLE_CSV" \
    --dump-clips \
    --store-unbarcoded \
    --hifi-preset ASYMMETRIC \
    --split-named \
    -U

echo "LIMA Pool 1 completed."


# ==============================================================================
# 00b_run_lima_pool2.pbs
# ==============================================================================
# As 00a, for pool 2.

#!/bin/bash
#PBS -N lima_pool2
#PBS -lselect=1:ncpus=16:mem=64gb
#PBS -lwalltime=08:00:00

# Load conda
eval "$(~/anaconda3/bin/conda shell.bash hook)"
conda activate base

# --- INPUTS ---
POOL_DIR=$HOME/WP1/2
INPUT_BAM=$POOL_DIR/m64157e_240125_060443.hifi_reads.bam
BARCODES=$HOME/WP1/barcodes_pool2.fasta
SAMPLE_CSV=$POOL_DIR/pool2_samples.csv

# --- OUTPUT DIR ---
OUTDIR=$POOL_DIR/split
mkdir -p $OUTDIR

cd $OUTDIR

echo "Running LIMA for Pool 2..."
lima \
    "$INPUT_BAM" \
    "$BARCODES" \
    pool2_demux.bam \
    --biosample-csv "$SAMPLE_CSV" \
    --dump-clips \
    --store-unbarcoded \
    --hifi-preset ASYMMETRIC \
    --split-named \
    -U

echo "LIMA Pool 2 completed."


# ==============================================================================
# 00c_run_lima_pool3.pbs
# ==============================================================================
# As 00a, for pool 3.

#!/bin/bash
#PBS -N lima_pool3
#PBS -lselect=1:ncpus=16:mem=64gb
#PBS -lwalltime=08:00:00

# Load conda
eval "$(~/anaconda3/bin/conda shell.bash hook)"
conda activate base

# --- INPUTS ---
POOL_DIR=$HOME/WP1/3
INPUT_BAM=$POOL_DIR/m64157e_240126_151619.hifi_reads.bam
BARCODES=$HOME/WP1/barcodes_pool3.fasta
SAMPLE_CSV=$POOL_DIR/pool3_samples.csv

# --- OUTPUT DIR ---
OUTDIR=$POOL_DIR/split
mkdir -p $OUTDIR

cd $OUTDIR

echo "Running LIMA for Pool 3..."
lima \
    "$INPUT_BAM" \
    "$BARCODES" \
    pool3_demux.bam \
    --biosample-csv "$SAMPLE_CSV" \
    --dump-clips \
    --store-unbarcoded \
    --hifi-preset ASYMMETRIC \
    --split-named \
    -U

echo "LIMA Pool 3 completed."


# ==============================================================================
# 00d_rename_pools.pbs
# ==============================================================================
# Renames each per-barcode BAM from 00a-00c to its sample name, using the
# barcode-to-sample table in poolN_samples.csv, adds a pool tag (.pHB, .pHFV,
# .pHVC for pools 1-3), and moves all BAMs from the three pools into one
# folder, combined/bam.

#!/bin/bash
#PBS -N rename_pools
#PBS -lselect=1:ncpus=1:mem=4gb
#PBS -lwalltime=02:00:00

eval "$(~/anaconda3/bin/conda shell.bash hook)"
conda activate base

COMBINED=$HOME/WP1/combined/bam
mkdir -p $COMBINED

# --- POOL 1 ---
POOL1=$HOME/WP1/1
cd $POOL1/split

echo "Renaming Pool 1..."
tail -n +2 $POOL1/pool1_samples.csv | \
while IFS=',' read BARCODE SAMPLE; do
    mv "pool1_demux.${BARCODE}.bam" "${SAMPLE}.pHB.bam"
done

mv *.bam $COMBINED


# --- POOL 2 ---
POOL2=$HOME/WP1/2
cd $POOL2/split

echo "Renaming Pool 2..."
tail -n +2 $POOL2/pool2_samples.csv | \
while IFS=',' read BARCODE SAMPLE; do
    mv "pool2_demux.${BARCODE}.bam" "${SAMPLE}.pHFV.bam"
done

mv *.bam $COMBINED


# --- POOL 3 ---
POOL3=$HOME/WP1/3
cd $POOL3/split

echo "Renaming Pool 3..."
tail -n +2 $POOL3/pool3_samples.csv | \
while IFS=',' read BARCODE SAMPLE; do
    mv "pool3_demux.${BARCODE}.bam" "${SAMPLE}.pHVC.bam"
done

mv *.bam $COMBINED

echo "All pools renamed and collected."


# ==============================================================================
# 00e_fix_filenames.pbs
# ==============================================================================
# The sample CSVs had Windows (CRLF) line endings, so the names written by 00d
# carried a trailing carriage return. This removes it from every file name in
# combined/bam.

#!/bin/bash
#PBS -N fix_filenames
#PBS -lselect=1:ncpus=1:mem=2gb
#PBS -lwalltime=00:30:00

eval "$(~/anaconda3/bin/conda shell.bash hook)"
conda activate base

DIR=$HOME/WP1/combined/bam

cd $DIR

echo "Fixing filenames in $DIR ..."

for f in *$'\r'*; do
    clean=$(echo "$f" | tr -d '\r')
    echo "Renaming: '$f' → '$clean'"
    mv "$f" "$clean"
done

echo "Filenames cleaned."


# ==============================================================================
# 00f_root_soil_demux.pbs
# ==============================================================================
# Second lima pass. Each per-sample BAM in combined/bam (from 00d-00e) is split into ROOT and SOIL reads using the compartment
# barcodes in barcodes_root-soil.fa. Barcodes are matched in --same mode with
# --single-end, and are not clipped from the reads (--no-clip); they are
# removed later with everything 5' of the forward primer in 01_orient. Reads
# shorter than 1,250 bp (-l, --min-length) or longer than 3,750 bp at input
# (-L, --max-input-length) are discarded. Output is one subfolder per sample
# with ROOT--ROOT and SOIL--SOIL BAMs (--split-subdirs).

#!/bin/bash
#PBS -N root_soil_demux
#PBS -lselect=1:ncpus=16:mem=64gb
#PBS -lwalltime=08:00:00

eval "$(~/anaconda3/bin/conda shell.bash hook)"
conda activate base

COMBINED=$HOME/WP1/combined/bam
BARCODES=$HOME/WP1/barcodes_root-soil.fa
OUT=$HOME/WP1/rootsoil_demux

mkdir -p $OUT
cd $COMBINED

echo "Starting ROOT/SOIL demultiplexing..."

for BAM in *.bam
do
    SAMPLE=${BAM%.bam}
    echo "Processing $SAMPLE"

    # Output goes into a subfolder named after the sample
    mkdir -p $OUT/$SAMPLE

    lima \
        "$BAM" \
        "$BARCODES" \
        "$OUT/$SAMPLE/${SAMPLE}.RS.bam" \
        --dump-clips \
        --store-unbarcoded \
        --split-named \
        --split-subdirs \
        --same \
        --single-end \
        --no-clip \
        -l 1250 -L 3750
done

echo "ROOT/SOIL demultiplexing complete."


# ==============================================================================
# 00g_rs_bam_to_fastq.pbs
# ==============================================================================
# Converts the per-sample, per-compartment BAMs written by root_soil_demux
# (one ROOT--ROOT and one SOIL--SOIL subfolder per sample) to FASTQ with
# samtools fastq. Output files are named <sample>.ROOT.fastq and
# <sample>.SOIL.fastq.

#!/bin/bash
#PBS -N rs_bam_to_fastq
#PBS -lselect=1:ncpus=8:mem=32gb
#PBS -lwalltime=04:00:00

eval "$(~/anaconda3/bin/conda shell.bash hook)"
conda activate base

RS=$HOME/WP1/rootsoil_demux
OUT=$HOME/WP1/rootsoil_fastq

mkdir -p "$OUT"

echo "Converting ROOT/SOIL BAM → FASTQ..."

for SAMPLE_DIR in "$RS"/*
do
    [ -d "$SAMPLE_DIR" ] || continue

    SAMPLE_ID=$(basename "$SAMPLE_DIR")

    # ROOT
    ROOT_BAM=$(ls "$SAMPLE_DIR"/ROOT--ROOT/*.bam 2>/dev/null)
    if [ -f "$ROOT_BAM" ]; then
        echo "ROOT → $SAMPLE_ID"
        samtools fastq "$ROOT_BAM" > "$OUT/${SAMPLE_ID}.ROOT.fastq"
    fi

    # SOIL
    SOIL_BAM=$(ls "$SAMPLE_DIR"/SOIL--SOIL/*.bam 2>/dev/null)
    if [ -f "$SOIL_BAM" ]; then
        echo "SOIL → $SAMPLE_ID"
        samtools fastq "$SOIL_BAM" > "$OUT/${SAMPLE_ID}.SOIL.fastq"
    fi

done

echo "ROOT/SOIL FASTQ conversion complete."


# ==============================================================================
# 00h_link_raw.sh
# ==============================================================================
# Run interactively (no PBS job); command reconstructed from the symlinks in
# analysis/00_raw. Links only the named sample FASTQs (pool tag .pHB, .pHFV or
# .pHVC) into the Stage 1 input folder. The six unbarcoded FASTQs
# (poolN_demux.unbarcoded.ROOT/SOIL) and the two FASTQs for the unrenamed
# pool 2 barcode pair M13_bc1016_F--M13_bc1060_R (tree MH9; its tube label
# "MH2/MH9" contained a "/", which blocked renaming in 00d) are not linked,
# leaving 556 of the 564 files in rootsoil_fastq. MH9 is added to the ASV
# table in Stage 2 (08c).

mkdir -p $HOME/WP1/analysis/00_raw
cd $HOME/WP1/analysis/00_raw

for FQ in $HOME/WP1/rootsoil_fastq/*.pH*.fastq
do
    ln -s "$FQ" .
done

ls | wc -l   # 556
