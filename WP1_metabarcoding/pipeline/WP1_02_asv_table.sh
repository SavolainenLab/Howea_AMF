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
# SCRIPT 2: ASV TABLE
#
# Description:
#   Builds the ASV x sample count table by mapping every dereplicated read from
#   every sample (Stage 1, 04_pooled/all_samples_pooled.fasta) back to the
#   non-chimeric ASVs (Stage 1, 06b_chimera_asv/asvs_nochim.fasta). The table
#   (asv_table.txt / asv_table.biom) is the input to taxonomic assignment and
#   the AMF filter (Stage 3). The MH9 sample, which was not renamed in Stage 0,
#   is then run through the Stage 1 per-sample steps and mapped to the same ASVs
#   (08c), and its two columns are added to the table (no re-denoising; ASV
#   names unchanged).
#
#   All jobs ran on the Imperial College London HPC (PBS Pro). Paths are relative
#   to the working directory, $HOME/WP1/analysis; submit jobs from there.
#
#   Software (~/miniforge3, env amf_pipeline): VSEARCH 2.29.1
#
#   Order of execution
#     08b  map reads to ASVs at 97% identity and count reads per ASV per sample
#     08c  add the MH9 root and soil sample (Stage 1 steps 01-03, then as 08b)
#
# Input files required:
#   - 04_pooled/all_samples_pooled.fasta
#   - 06b_chimera_asv/asvs_nochim.fasta
#   - rootsoil_fastq/pool2_demux.M13_bc1016_F--M13_bc1060_R.{ROOT,SOIL}.fastq (MH9)
#
# Output:
#   - 08_otutable/asv_table.txt (ASV x sample counts, 556 samples)
#   - 08_otutable/asv_table_final.txt (558 samples, with MH9; the deposited table)
################################################################################


# ==============================================================================
# 08b_otutable_asv.pbs
# ==============================================================================
# Maps every dereplicated read from every sample (04_pooled/all_samples_pooled
# .fasta, with per-sample abundances) back to the non-chimeric ASVs at 97%
# identity, and counts reads per ASV per sample. The sample is taken from the
# read label set in 03. Output: ASV x sample table (TSV and BIOM), written to
# 08_otutable/.

#!/bin/bash
#PBS -l walltime=24:00:00
#PBS -l select=1:ncpus=16:mem=64gb
#PBS -N otu_table_asv
#PBS -o logs/otutable_asv.out
#PBS -e logs/otutable_asv.err

set -euo pipefail

BASE=$HOME/WP1/analysis
OUTDIR=$BASE/08_otutable
mkdir -p $OUTDIR

source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate amf_pipeline

echo "[$(date)] Mapping reads to ASV representatives..."

vsearch \
    --usearch_global $BASE/04_pooled/all_samples_pooled.fasta \
    --db $BASE/06b_chimera_asv/asvs_nochim.fasta \
    --id 0.97 \
    --strand plus \
    --sizein \
    --otutabout $OUTDIR/asv_table.txt \
    --biomout $OUTDIR/asv_table.biom \
    --threads 16

echo "[$(date)] Done"
echo "ASV table rows: $(wc -l < $OUTDIR/asv_table.txt)"
echo "ASV table samples: $(head -1 $OUTDIR/asv_table.txt | tr '\t' '\n' | wc -l)"


# ==============================================================================
# 08c_add_MH9.pbs
# ==============================================================================
# The MH9 root and soil FASTQs were not linked into analysis/00_raw in Stage 0
# (00h). They are run through the same per-sample Stage 1 steps (01 orient,
# 02 filter, 03 dereplication, same settings) and mapped to the existing ASVs
# exactly as in 08b. The two columns are then added to the 08b table; ASVs with
# no MH9 reads get 0. No re-denoising: ASV names are unchanged.

#PBS -l walltime=02:00:00
#PBS -l select=1:ncpus=8:mem=16gb
#PBS -N add_MH9
#PBS -o logs/add_MH9.out
#PBS -e logs/add_MH9.err

set -euo pipefail
source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate amf_pipeline

BASE=$HOME/WP1/analysis
SRC=$HOME/WP1/rootsoil_fastq
BC=pool2_demux.M13_bc1016_F--M13_bc1060_R
NAME=MH9.pHFV
OUT=$BASE/addon_MH
mkdir -p $OUT/00_raw $OUT/01_orient $OUT/02_filter $OUT/03_derep $OUT/logs

FWD="TTGYTGCRGTTAAAAAGCTCG"            # NS31_Glo3
REV="AACAAGTACCGTGAGGGAAAG"            # conserved LSU sequence, not LSUmBr (see WP1_01, step 01)

for C in ROOT SOIL; do
  S=${NAME}.${C}
  cp $SRC/${BC}.${C}.fastq $OUT/00_raw/${S}.fastq
  cutadapt -g $FWD -a $REV --revcomp --discard-untrimmed \
    --minimum-length 2000 --maximum-length 3000 -e 0.2 --cores 8 \
    -o $OUT/01_orient/${S}.oriented.fastq $OUT/00_raw/${S}.fastq \
    > $OUT/logs/cutadapt_${S}.log 2>&1
  vsearch --fastq_filter $OUT/01_orient/${S}.oriented.fastq --fastq_qmax 93 \
    --fastq_minlen 2000 --fastq_maxlen 3000 --fastq_maxee 2.0 \
    --fastaout $OUT/02_filter/${S}.filtered.fasta \
    --log $OUT/logs/filter_${S}.log --threads 4
  SAFE=$(echo $S | tr '.\-?' '_')
  vsearch --derep_fulllength $OUT/02_filter/${S}.filtered.fasta --strand plus \
    --output $OUT/03_derep/${S}.derep.fasta --relabel "${SAFE}." \
    --sizeout --minuniquesize 1
done

cat $OUT/03_derep/*.derep.fasta > $OUT/addon_pooled.fasta
vsearch --usearch_global $OUT/addon_pooled.fasta \
  --db $BASE/06b_chimera_asv/asvs_nochim.fasta \
  --id 0.97 --strand plus --sizein \
  --otutabout $OUT/asv_table_addon_MH9.txt --threads 8

# add the two MH9 columns to the 08b table (header row included)
awk -F'\t' -v OFS='\t' \
  'NR==FNR { a[$1] = $2 OFS $3; next }
   { print $0, (($1 in a) ? a[$1] : 0 OFS 0) }' \
  $OUT/asv_table_addon_MH9.txt $BASE/08_otutable/asv_table.txt \
  > $BASE/08_otutable/asv_table_final.txt
echo "samples in final table: $(( $(head -1 $BASE/08_otutable/asv_table_final.txt | tr '\t' '\n' | wc -l) - 1 ))"   # 558

