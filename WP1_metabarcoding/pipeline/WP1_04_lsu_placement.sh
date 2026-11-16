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
# SCRIPT 4: LSU PLACEMENT AND AMF CLASSIFICATION
#
# Description:
#   Places the LSU partition of every ASV (Stage 3, 12_regions_tax/asvs.LSU.fasta)
#   onto the V18 AMF LSU reference backbone (Delavaux et al. 2024) with EPA-ng,
#   and classifies each ASV as AMF / non-AMF, with family and genus, from the
#   clade it falls in. The per-ASV table (lsu_placement_taxonomy.tsv) is the
#   AMF filter and the family/genus assignment used downstream.
#
#   All jobs ran on the Imperial College London HPC (PBS Pro). Paths are relative
#   to the working directory, $HOME/WP1/analysis/lsu_placement; submit jobs from there.
#
#   Reference: V18 LSU database and rooted backbone tree (495 sequences;
#   V18_LSUDB_052025.fasta, Root_V18_LSUDB_052025.newick) from the
#   AMF-LSU-Database-and-Pipeline repository, 2024_AMFPipeline_ASV, commit
#   f4a0014336f49be6aea48e8374dae052360a88bd (2 July 2025)
#   (Delavaux et al. 2024, Mycorrhiza).
#
#   Software (~/miniforge3, env amf_lsu): MAFFT 7.526, RAxML-NG 2.0.2,
#   BLAST+ 2.17.0, EPA-ng 0.3.8, gappa 0.9.0, R 4.5.3 (ape 5.8-1, TreeTools 2.4.0)
#
#   The classifier for lsu_04 is the companion R script WP1_04_lsu_classify.R
#   (run on the HPC as lsu_classify.R).
#
#   Order of execution
#     v18_01  align the 495 reference sequences; optimise branch lengths and
#             GTR+G parameters on the fixed backbone
#     lsu_02  clean ASV labels; BLAST screen against V18
#     lsu_03  align queries into the reference MSA; EPA-ng placement; graft
#     lsu_04  classify placements into AMF / family / genus by clade
#
# Input files required:
#   - 12_regions_tax/asvs.LSU.fasta
#   - V18_LSUDB_052025.fasta, Root_V18_LSUDB_052025.newick
#
# Output:
#   - lsu_placement_taxonomy.tsv (AMF / non-AMF, family, genus per ASV)
################################################################################


# ==============================================================================
# v18_01_refprep.pbs
# ==============================================================================
# Aligns the 495 V18 reference sequences with MAFFT L-INS-i, then re-optimises
# branch lengths and GTR+G model parameters on the fixed V18 backbone topology
# with raxml-ng --evaluate. The reference MSA, tree and model are the inputs to
# EPA-ng. Carriage returns and trailing spaces are removed from the reference
# labels so that MSA and tree tip names match exactly.

#!/bin/bash
#PBS -lselect=1:ncpus=8:mem=16gb
#PBS -lwalltime=02:00:00
#PBS -N v18_refprep

set -euo pipefail

CONDA_SH=$HOME/miniforge3/etc/profile.d/conda.sh
ENV=amf_lsu
REPO=$HOME/WP1/AMF-LSU-Database-and-Pipeline2/2024_AMFPipeline/2024_AMFPipeline_ASV
WORK=$HOME/WP1/analysis/lsu_placement
THREADS=8

source "$CONDA_SH"
conda activate "$ENV"

REF_RAW="$REPO/V18_LSUDB_052025.fasta"
BACKBONE="$REPO/Root_V18_LSUDB_052025.newick"

for f in "$REF_RAW" "$BACKBONE"; do
  [ -s "$f" ] || { echo "ERROR: missing or empty: $f"; exit 1; }
done

mkdir -p "$WORK/ref"
cd "$WORK/ref"

NREF=$(grep -c '>' "$REF_RAW")
echo "[1/2] MAFFT L-INS-i aligning $NREF reference sequences..."
mafft --thread $THREADS --maxiterate 1000 --localpair "$REF_RAW" > V18_ref_aln.fasta
echo "      -> V18_ref_aln.fasta written ($(grep -c '>' V18_ref_aln.fasta) seqs)"

echo "[2/2] raxml-ng --evaluate: optimising branch lengths + GTR+G on the backbone..."
rm -f v18eval.raxml.*
raxml-ng --evaluate \
    --msa V18_ref_aln.fasta \
    --tree "$BACKBONE" \
    --model GTR+G \
    --prefix v18eval \
    --threads auto{$THREADS}

# normalise reference labels (CR and trailing whitespace) so MSA and tree match
sed -i 's/\r$//' V18_ref_aln.fasta
sed -i '/^>/ s/[[:space:]]\{1,\}$//' V18_ref_aln.fasta
sed -i 's/\r//g' v18eval.raxml.bestTree

echo "DONE."
echo "  ref MSA : $WORK/ref/V18_ref_aln.fasta"
echo "  tree    : $WORK/ref/v18eval.raxml.bestTree"
echo "  model   : $WORK/ref/v18eval.raxml.bestModel"


# ==============================================================================
# lsu_02_queryprep.pbs
# ==============================================================================
# Strips ;size= annotations from the ASV LSU partitions (semicolons are not
# allowed in Newick labels), then BLASTs them against the V18 database
# (e-value <= 1e-10) and keeps ASVs with a hit. This is a coarse screen for
# sequences that are not fungal LSU; AMF membership is decided by placement
# (lsu_03, lsu_04). All 14,170 ASVs passed.

#!/bin/bash
#PBS -lselect=1:ncpus=8:mem=8gb
#PBS -lwalltime=01:00:00
#PBS -N lsu_queryprep

set -euo pipefail

CONDA_SH=$HOME/miniforge3/etc/profile.d/conda.sh
ENV=amf_lsu
REPO=$HOME/WP1/AMF-LSU-Database-and-Pipeline2/2024_AMFPipeline/2024_AMFPipeline_ASV
WORK=$HOME/WP1/analysis/lsu_placement
LSU_RAW=$HOME/WP1/analysis/12_regions_tax/asvs.LSU.fasta
EVALUE=1e-10
THREADS=8

source "$CONDA_SH"
conda activate "$ENV"

V18="$REPO/V18_LSUDB_052025.fasta"
for f in "$LSU_RAW" "$V18"; do
  [ -s "$f" ] || { echo "ERROR: missing or empty: $f"; exit 1; }
done

mkdir -p "$WORK/query"
cd "$WORK/query"

echo "[1/3] Cleaning headers (strip ;size= and trailing annotation)..."
awk '/^>/{ sub(/[;[:space:]].*/, ""); print; next } { print }' "$LSU_RAW" > asvs.LSU.clean.fasta
echo "      input ASVs: $(grep -c '>' asvs.LSU.clean.fasta)"

echo "[2/3] Building V18 BLAST db + screening..."
mkdir -p v18db
makeblastdb -in "$V18" -dbtype nucl -out v18db/v18 >/dev/null
blastn -query asvs.LSU.clean.fasta -db v18db/v18 \
    -evalue $EVALUE -max_target_seqs 1 \
    -outfmt '6 qseqid sseqid pident length evalue bitscore' \
    -num_threads $THREADS > lsu_vs_v18.blast.tsv

echo "[3/3] Subsetting to ASVs with a hit..."
cut -f1 lsu_vs_v18.blast.tsv | sort -u > kept_ids.txt
awk 'NR==FNR{keep[">"$1]=1; next} /^>/{k=keep[$1]} k' kept_ids.txt asvs.LSU.clean.fasta > asvs.LSU.screened.fasta

echo "DONE."
echo "  input ASVs     : $(grep -c '>' asvs.LSU.clean.fasta)"
echo "  passed screen  : $(grep -c '>' asvs.LSU.screened.fasta)"
echo "  dropped        : $(( $(grep -c '>' asvs.LSU.clean.fasta) - $(grep -c '>' asvs.LSU.screened.fasta) ))"


# ==============================================================================
# lsu_03_place.pbs
# ==============================================================================
# Aligns the screened queries into the reference MSA with mafft --add
# --keeplength (only reference columns are kept), splits query and reference
# alignments with epa-ng --split, places each query on the optimised backbone
# with EPA-ng using the raxml-ng model, and grafts the placements into the
# tree as tips with gappa examine graft (--fully-resolve). Output:
# epa_result.jplace and epa_result.newick (495 reference + 14,170 ASV tips).

#!/bin/bash
#PBS -lselect=1:ncpus=8:mem=32gb
#PBS -lwalltime=06:00:00
#PBS -N lsu_place

set -euo pipefail

CONDA_SH=$HOME/miniforge3/etc/profile.d/conda.sh
ENV=amf_lsu
WORK=$HOME/WP1/analysis/lsu_placement
THREADS=8

source "$CONDA_SH"
conda activate "$ENV"

REF_ALN="$WORK/ref/V18_ref_aln.fasta"
REF_TREE="$WORK/ref/v18eval.raxml.bestTree"
REF_MODEL="$WORK/ref/v18eval.raxml.bestModel"
QUERY="$WORK/query/asvs.LSU.screened.fasta"
for f in "$REF_ALN" "$REF_TREE" "$REF_MODEL" "$QUERY"; do
  [ -s "$f" ] || { echo "ERROR: missing or empty: $f"; exit 1; }
done

mkdir -p "$WORK/place"
cd "$WORK/place"

if [ -s combined_aln.fasta ]; then
  echo "[1/4] combined_aln.fasta already present - skipping mafft --add"
else
  echo "[1/4] mafft --add: aligning $(grep -c '>' "$QUERY") queries into the reference MSA..."
  mafft --thread $THREADS --keeplength --add "$QUERY" "$REF_ALN" > combined_aln.fasta
fi

if [ -s query.fasta ]; then
  echo "[2/4] query.fasta already present - skipping epa-ng --split"
else
  echo "[2/4] epa-ng --split: separating reference and query alignments..."
  epa-ng --redo --split "$REF_ALN" combined_aln.fasta --out-dir .
fi

echo "[3/4] epa-ng: placing queries onto the backbone..."
epa-ng --redo \
    --tree "$REF_TREE" \
    --ref-msa "$REF_ALN" \
    --query query.fasta \
    --model "$REF_MODEL" \
    --out-dir .

echo "[4/4] gappa examine graft: grafting placements as tips..."
gappa examine graft \
    --jplace-path epa_result.jplace \
    --out-dir . \
    --fully-resolve \
    --allow-file-overwriting

echo "DONE."
echo "  jplace  : $WORK/place/epa_result.jplace"
echo "  grafted : $WORK/place/epa_result.newick"
echo "  approx tips in grafted tree: $(( $(grep -o ',' epa_result.newick | wc -l) + 1 ))"


# ==============================================================================
# lsu_04_classify.pbs
# ==============================================================================
# Runs lsu_classify.R (WP1_04_lsu_classify.R) on the grafted tree. The tree is
# rooted on the rice outgroup; an ASV is AMF if it falls in the Glomeromycota
# clade (MRCA of Geosiphon pyriformis and Paraglomus laccatum), and receives
# the family and genus of the V18 reference clade it falls in (clade
# definitions from AMFcladesExtract.R, Delavaux et al. 2024). Output:
# lsu_placement_taxonomy.tsv (ASV_id, amf, family, genus). Of 14,170 placed
# ASVs, 9,169 were AMF and 5,001 non-AMF.

#!/bin/bash
#PBS -lselect=1:ncpus=4:mem=32gb
#PBS -lwalltime=02:00:00
#PBS -N lsu_classify

set -euo pipefail

CONDA_SH=$HOME/miniforge3/etc/profile.d/conda.sh
ENV=amf_lsu
WORK=$HOME/WP1/analysis/lsu_placement
RSCRIPT="$WORK/lsu_classify.R"

source "$CONDA_SH"
conda activate "$ENV"

[ -s "$RSCRIPT" ] || { echo "ERROR: missing $RSCRIPT"; exit 1; }
[ -s "$WORK/place/epa_result.newick" ] || { echo "ERROR: missing grafted tree (run lsu_03 first)"; exit 1; }

cd "$WORK"
Rscript "$RSCRIPT"
