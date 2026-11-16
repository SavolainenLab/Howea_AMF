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
# SCRIPT 3: REGION PARTITION AND VIRTUAL TAXA
#
# Description:
#   Splits every non-chimeric ASV (Stage 1, 06b_chimera_asv/asvs_nochim.fasta)
#   into its rRNA regions with ITSx, then assigns MaarjAM virtual taxa (VTs) by
#   BLAST of the SSU partition against the MaarjAM SSU type sequences. The LSU
#   partition (asvs.LSU.fasta) is the input to the LSU-based AMF filter and
#   phylogeny (Stage 4). Final VT acceptance thresholds are applied in R.
#
#   All jobs ran on the Imperial College London HPC (PBS Pro). Paths are relative
#   to the working directory, $HOME/WP1/analysis; submit jobs from there. The MaarjAM reference was held in scratch
#   ($EPHEMERAL/WP1_db).
#
#   Reference: MaarjAM virtual-taxon type sequences, SSU
#   (maarjam_database_SSU_TYPE.fasta, 383 sequences; https://maarjam.ut.ee,
#   downloaded 18 March 2026; Opik et al. 2010, New Phytologist 188:223-241).
#
#   Software (~/miniforge3, env amf_pipeline): ITSx 1.1.3, BLAST+ 2.16.0
#
#   Order of execution
#     12   ITSx partition into SSU, ITS1, 5.8S, ITS2 and LSU
#     12c  BLAST of the SSU partition against MaarjAM; best hit per ASV
#
# Input files required:
#   - 06b_chimera_asv/asvs_nochim.fasta
#   - maarjam_database_SSU_TYPE.fasta
#
# Output:
#   - 12_regions_tax/asvs.SSU.fasta, asvs.LSU.fasta
#   - asv_vt_besthit.tsv
################################################################################


# ==============================================================================
# 12_regions_and_taxonomy.pbs
# ==============================================================================
# ITSx extracts the SSU, ITS1, 5.8S, ITS2 and LSU regions of each ASV. All
# ITSx organism profiles are searched (-t all) so that non-fungal sequences
# are still partitioned; partial regions of at least 50 bp are kept
# (--partial 50); the original ASV_n;size= headers are preserved.

#!/bin/bash
#PBS -l walltime=12:00:00
#PBS -l select=1:ncpus=16:mem=64gb
#PBS -N regions_tax
#PBS -o logs/regions_tax.out
#PBS -e logs/regions_tax.err

set -euo pipefail

BASE=$HOME/WP1/analysis
OUT=$BASE/12_regions_tax
mkdir -p "$OUT" "$BASE/logs"

source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate amf_pipeline

ASV=$BASE/06b_chimera_asv/asvs_nochim.fasta
echo "Input rep seqs: $(grep -c '^>' "$ASV")"

ITSx \
  -i "$ASV" \
  -o "$OUT/asvs" \
  --save_regions "SSU,ITS1,5.8S,ITS2,LSU" \
  --complement T \
  --preserve T \
  --partial 50 \
  -t all \
  --cpu 16 \
  --graphical F

echo "---- ITSx region yields ----"
for r in SSU ITS1 5_8S ITS2 LSU; do
  echo "$r: $(grep -c '^>' "$OUT/asvs.$r.fasta" 2>/dev/null || echo 0)"
done
echo "no_detections: $(grep -c '^>' "$OUT/asvs_no_detections.fasta" 2>/dev/null || echo 0)"


# ==============================================================================
# 12c_vt_blast.pbs
# ==============================================================================
# Builds a BLAST database from the MaarjAM SSU type sequences and searches the
# ITSx SSU partition of every ASV against it (identity >= 70%, up to 10
# targets). The best hit per ASV by bitscore is kept (asv_vt_besthit.tsv);
# identity and query-coverage thresholds for accepting a VT are applied in R.

#!/bin/bash
#PBS -l walltime=02:00:00
#PBS -l select=1:ncpus=16:mem=32gb
#PBS -N vt_blast
#PBS -o logs/vt_blast.out
#PBS -e logs/vt_blast.err

set -euo pipefail

BASE=$HOME/WP1/analysis
DB=$EPHEMERAL/WP1_db/blast_db
MAARJAM_SSU_FA=$EPHEMERAL/WP1_db/maarjam_database_SSU_TYPE.fasta
OUT=$BASE/12_regions_tax

source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate amf_pipeline

for f in "$OUT/asvs.SSU.fasta" "$MAARJAM_SSU_FA"; do
  [ -e "$f" ] || { echo "MISSING: $f"; exit 1; }
done
mkdir -p "$DB"

if [ ! -f "$DB/maarjam_SSU.nhr" ]; then
  makeblastdb -in "$MAARJAM_SSU_FA" -dbtype nucl -out "$DB/maarjam_SSU" -title "MaarjAM_SSU_TYPE"
fi

blastn -query "$OUT/asvs.SSU.fasta" -db "$DB/maarjam_SSU" \
  -outfmt "6 qseqid sseqid pident length qcovs evalue bitscore stitle" \
  -perc_identity 70 -max_target_seqs 10 -num_threads 16 \
  -out "$OUT/asv_vs_maarjam_SSU.raw.txt"

# best hit per ASV by bitscore (tab-aware sort: stitle contains spaces)
sort -t$'\t' -k1,1 -k7,7nr "$OUT/asv_vs_maarjam_SSU.raw.txt" \
  | awk -F'\t' '!seen[$1]++' > "$OUT/asv_vt_besthit.tsv"

echo "ASVs with MaarjAM SSU hit: $(wc -l < "$OUT/asv_vt_besthit.tsv")"
