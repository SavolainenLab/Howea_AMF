#!/bin/bash

################################################################################
# SCRIPTS FOR THE AMF METABARCODING ANALYSES IN BALDUCCI ET AL. (2026)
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
# SCRIPT 1: QUALITY CONTROL AND DENOISING
#
# Description:
#   Primer trimming and orientation, quality filtering, dereplication, UNOISE3
#   denoising and chimera removal for the 556 sample x compartment FASTQs from
#   Stage 0 (analysis/00_raw). The output, 06b_chimera_asv/asvs_nochim.fasta,
#   is the ASV reference used to build the ASV x sample table.
#
#   All jobs ran on the Imperial College London HPC (PBS Pro). Paths are relative
#   to the working directory, $HOME/WP1/analysis; submit jobs from there.
#
#   Software (~/miniforge3, env amf_pipeline): cutadapt 5.2, VSEARCH 2.29.1
#
#   Order of execution
#     01   primer search, orientation and length trimming (cutadapt)
#     02   expected-error quality filter (vsearch)
#     03   per-sample dereplication with sample-labelled headers
#     04   pooling and global dereplication; global singletons removed
#     05b  denoising to ASVs (UNOISE3)
#     06   de novo chimera removal
#
# Input files required:
#   - analysis/00_raw/*.fastq
#
# Output:
#   - 04_pooled/all_samples_pooled.fasta
#   - 06b_chimera_asv/asvs_nochim.fasta (14,219 ASVs)
################################################################################


# ==============================================================================
# 01_orient.pbs
# ==============================================================================
# Array job (one task per FASTQ in 00_raw). cutadapt searches for the forward
# primer NS31_Glo3 and for a conserved LSU sequence (REV below), reverse-
# complements reads that are in the opposite orientation (--revcomp), and keeps
# only reads in which one of the two was found (--discard-untrimmed) and whose
# trimmed length is 2,000-3,000 bp. Maximum error rate 0.2.
#
# cutadapt removes one match per read. In almost all reads this is the forward
# primer, which is removed with everything 5' of it (including the unclipped
# root/soil barcodes from 00f). The reverse primer LSUmBr is not trimmed and
# remains at the 3' end of the reads and of the ASVs. In a few reads the match
# removed is the LSU sequence instead: these reads are cut about 350 bp into
# the LSU and keep the barcode and forward primer (39 ASVs).

#!/bin/bash
#PBS -l walltime=06:00:00
#PBS -l select=1:ncpus=8:mem=32gb
#PBS -N orient_reads
#PBS -o logs/orient_${PBS_ARRAY_INDEX}.out
#PBS -e logs/orient_${PBS_ARRAY_INDEX}.err
#PBS -J 1-556

set -euo pipefail

BASE=$HOME/WP1/analysis
INDIR=$BASE/00_raw
OUTDIR=$BASE/01_orient

mkdir -p $OUTDIR

source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate amf_pipeline

# Forward primer NS31_Glo3 (Kolarikova et al. 2021)
FWD="TTGYTGCRGTTAAAAAGCTCG"
# Conserved LSU sequence about 350 bp into the LSU, given to cutadapt -a. It is
# not the reverse primer LSUmBr (Kruger et al. 2009), which lies about 500 bp
# further 3' and is left on the reads (see above).
REV="AACAAGTACCGTGAGGGAAAG"

# Get file for this array index
FASTQ=$(ls $INDIR/*.fastq | sed -n "${PBS_ARRAY_INDEX}p")
SAMPLE=$(basename $FASTQ .fastq)

echo "[$(date)] Processing: $SAMPLE"
echo "Input reads: $(grep -c '^@' $FASTQ)"

cutadapt \
    -g $FWD \
    -a $REV \
    --revcomp \
    --discard-untrimmed \
    --minimum-length 2000 \
    --maximum-length 3000 \
    -e 0.2 \
    --cores 8 \
    -o $OUTDIR/${SAMPLE}.oriented.fastq \
    $FASTQ \
    > $BASE/logs/cutadapt_${SAMPLE}.log 2>&1

OUT_COUNT=$(grep -c '^@' $OUTDIR/${SAMPLE}.oriented.fastq 2>/dev/null || echo 0)
echo "[$(date)] Done: $SAMPLE | Output reads: $OUT_COUNT"


# ==============================================================================
# 02_filter.pbs
# ==============================================================================
# Array job (one task per oriented FASTQ). vsearch quality filter: reads with
# more than 2.0 expected errors, or outside 2,000-3,000 bp, are removed.
# --fastq_qmax 93 accepts the full range of PacBio HiFi quality scores.
# Output is FASTA.

#!/bin/bash
#PBS -l walltime=04:00:00
#PBS -l select=1:ncpus=4:mem=16gb
#PBS -N qc_filter
#PBS -o logs/filter_${PBS_ARRAY_INDEX}.out
#PBS -e logs/filter_${PBS_ARRAY_INDEX}.err
#PBS -J 1-556

set -euo pipefail

BASE=$HOME/WP1/analysis
INDIR=$BASE/01_orient
OUTDIR=$BASE/02_filter

mkdir -p $OUTDIR

source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate amf_pipeline

FASTQ=$(ls $INDIR/*.oriented.fastq | sed -n "${PBS_ARRAY_INDEX}p")
SAMPLE=$(basename $FASTQ .oriented.fastq)

echo "[$(date)] Filtering: $SAMPLE"
echo "Input reads: $(grep -c '^@' $FASTQ)"

vsearch \
    --fastq_filter $FASTQ \
    --fastq_qmax 93 \
    --fastq_minlen 2000 \
    --fastq_maxlen 3000 \
    --fastq_maxee 2.0 \
    --fastaout $OUTDIR/${SAMPLE}.filtered.fasta \
    --log $BASE/logs/filter_${SAMPLE}.log \
    --threads 4

PASSED=$(grep -c '>' $OUTDIR/${SAMPLE}.filtered.fasta 2>/dev/null || echo 0)
echo "[$(date)] Done: $SAMPLE | Passed filter: $PASSED"


# ==============================================================================
# 03_derep_final.pbs
# ==============================================================================
# Array job (one task per filtered FASTA). Full-length dereplication within
# each sample. Reads are relabelled <sample>.<n> with '.', '-' and '?' in the
# sample name replaced by '_', so that the sample can be recovered from each
# read label when the ASV table is built (08b).

#!/bin/bash
#PBS -l walltime=02:00:00
#PBS -l select=1:ncpus=4:mem=16gb
#PBS -N derep_final
#PBS -o logs/derep_final_${PBS_ARRAY_INDEX}.out
#PBS -e logs/derep_final_${PBS_ARRAY_INDEX}.err
#PBS -J 1-556

set -euo pipefail

BASE=$HOME/WP1/analysis
INDIR=$BASE/02_filter
OUTDIR=$BASE/03_derep_persample

mkdir -p $OUTDIR

source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate amf_pipeline

FASTA=$(ls $INDIR/*.filtered.fasta | sed -n "${PBS_ARRAY_INDEX}p")
SAMPLE=$(basename $FASTA .filtered.fasta)

# Replace ALL special characters with underscores for the sample name
# Then use . as the separator between sample name and sequence number
# This gives headers like: >BB_C_F_10_pHVC_ROOT.1;size=1
# vsearch splits on . to extract sample name BB_C_F_10_pHVC_ROOT
SAFE_SAMPLE=$(echo $SAMPLE | tr '.\-?' '_')

echo "[$(date)] Dereplicating: $SAMPLE (label: ${SAFE_SAMPLE}.)"

vsearch \
    --derep_fulllength $FASTA \
    --strand plus \
    --output $OUTDIR/${SAMPLE}.derep.fasta \
    --uc $OUTDIR/${SAMPLE}.derep.uc \
    --relabel "${SAFE_SAMPLE}." \
    --sizeout \
    --minuniquesize 1

echo "[$(date)] Done: $SAMPLE"
echo "Unique seqs: $(grep -c '>' $OUTDIR/${SAMPLE}.derep.fasta)"


# ==============================================================================
# 04_pool_and_derep.pbs
# ==============================================================================
# Concatenates the per-sample dereplicated FASTAs into one file (also the query
# for 08b) and dereplicates globally, summing abundances (--sizein --sizeout).
# Unique sequences seen only once across the whole dataset are discarded
# (--minuniquesize 2).

#!/bin/bash
#PBS -l walltime=02:00:00
#PBS -l select=1:ncpus=8:mem=64gb
#PBS -N pool_derep
#PBS -o logs/pool_derep.out
#PBS -e logs/pool_derep.err

set -euo pipefail

BASE=$HOME/WP1/analysis
INDIR=$BASE/03_derep_persample
OUTDIR=$BASE/04_pooled

mkdir -p $OUTDIR

source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate amf_pipeline

echo "[$(date)] Pooling all per-sample dereplicated fastas..."
cat $INDIR/*.derep.fasta > $OUTDIR/all_samples_pooled.fasta
echo "Total sequences pooled: $(grep -c '>' $OUTDIR/all_samples_pooled.fasta)"

echo "[$(date)] Global dereplication..."
vsearch \
    --derep_fulllength $OUTDIR/all_samples_pooled.fasta \
    --strand plus \
    --output $OUTDIR/all_samples_global_derep.fasta \
    --uc $OUTDIR/all_samples_global_derep.uc \
    --sizein \
    --sizeout \
    --minuniquesize 2 \
    --threads 8

echo "[$(date)] Done"
echo "Unique seqs after global derep: $(grep -c '>' $OUTDIR/all_samples_global_derep.fasta)"


# ==============================================================================
# 05b_cluster_asv.pbs
# ==============================================================================
# Denoises the globally dereplicated sequences into ASVs with the UNOISE3
# algorithm in vsearch (--cluster_unoise; default alpha). The minimum
# abundance for a sequence to be considered is lowered from the vsearch
# default of 8 to 2 (--minsize 2). ASVs are relabelled ASV_1, ASV_2, ...

#!/bin/bash
#PBS -l walltime=04:00:00
#PBS -l select=1:ncpus=16:mem=64gb
#PBS -N cluster_asv
#PBS -o logs/cluster_asv.out
#PBS -e logs/cluster_asv.err

set -euo pipefail

BASE=$HOME/WP1/analysis
INDIR=$BASE/04_pooled
OUTDIR=$BASE/05b_asv

mkdir -p $OUTDIR

source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate amf_pipeline

echo "[$(date)] Denoising with UNOISE3 (ASVs)..."

vsearch \
    --cluster_unoise $INDIR/all_samples_global_derep.fasta \
    --sizein \
    --sizeout \
    --relabel ASV_ \
    --centroids $OUTDIR/asvs.fasta \
    --uc $OUTDIR/asvs.uc \
    --minsize 2 \
    --threads 16

echo "[$(date)] Done"
echo "ASVs generated: $(grep -c '>' $OUTDIR/asvs.fasta)"


# ==============================================================================
# 06_chimera.pbs
# ==============================================================================
# De novo chimera detection on the ASVs (vsearch --uchime_denovo), using ASV
# abundances. Non-chimeric ASVs (asvs_nochim.fasta) are the reference for the
# ASV x sample table.

#!/bin/bash
#PBS -l walltime=04:00:00
#PBS -l select=1:ncpus=8:mem=32gb
#PBS -N chimera_check
#PBS -o logs/chimera.out
#PBS -e logs/chimera.err

set -euo pipefail

BASE=$HOME/WP1/analysis

source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate amf_pipeline

INFILE=$BASE/05b_asv/asvs.fasta
OUTDIR=$BASE/06b_chimera_asv
PREFIX="asvs"

mkdir -p $OUTDIR

echo "[$(date)] De novo chimera check: ASVs"

vsearch \
    --uchime_denovo $INFILE \
    --sizein \
    --sizeout \
    --nonchimeras $OUTDIR/${PREFIX}_nochim.fasta \
    --chimeras $OUTDIR/${PREFIX}_chimeras.fasta \
    --uchimeout $OUTDIR/${PREFIX}_uchime.txt \
    --threads 8

echo "[$(date)] ASV non-chimeric: $(grep -c '>' $OUTDIR/${PREFIX}_nochim.fasta)"
echo "[$(date)] ASV chimeric:     $(grep -c '>' $OUTDIR/${PREFIX}_chimeras.fasta)"

