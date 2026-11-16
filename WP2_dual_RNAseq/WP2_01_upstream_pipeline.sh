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
# SCRIPT 1: UPSTREAM PIPELINE
#
# Description:
#   Trims the 30 root RNA-seq libraries, separates palm from non-palm reads by
#   alignment to the Howea forsteriana reference transcriptome, and assigns the
#   non-palm reads to AMF by DIAMOND blastx against UniProt Glomeromycota
#   proteins with fungal decoys. The outputs are the trimmed reads (input to
#   Salmon, Stage 2) and the per-library annotated AMF hit tables (input to the
#   AMF count matrix, Stage 2; WP2_02_count_matrices.sh).
#
#   All jobs ran on the Imperial College London HPC (PBS Pro). $PBS_O_WORKDIR
#   is the project working directory; $SCRATCH is the user's ephemeral scratch
#   space, used where outputs exceeded the project disk quota.
#
#   Sequencing: Illumina NovaSeq X Plus, 2 x 150 bp, two lanes per library.
#   Before Stage 1, the two lanes of each library were concatenated into one R1
#   and one R2 file in 01_merged/ (Sample_<n>_R1.fastq.gz,
#   Sample_<n>_R2.fastq.gz); this was run interactively and no script
#   survives. samples_01_merged.txt lists the 30 library names (Sample_1 ...
#   Sample_30), one per line, and drives every array job below.
#
#   Software (HPC modules): Trimmomatic 0.39 (Trimmomatic/0.39-Java-11),
#   STAR 2.7.10b (STAR), DIAMOND 2.1.8 (DIAMOND/2.1.8-GCC-12.3.0)
#
#   Order of execution
#     01  Trimmomatic adapter and quality trimming of all 30 libraries
#     02  DIAMOND database: UniProt Glomeromycota + UniRef90 decoys, with NCBI
#         taxonomy
#     03  STAR index, Howea reference transcriptome
#     04  STAR alignment of all 30 libraries to the transcriptome; unmapped
#         reads written out
#     05  DIAMOND blastx of the unmapped reads against the database from 02
#     06  single best hit per read
#     07  retain best hits assigned to AMF taxa
#     08  join UniProt annotations
#
#   Script names below are the release names; the name each script ran under
#   on the HPC is given beneath it. Output directory names are as run, because
#   Stage 2 reads from them.
#
# Input files required:
#   - 01_merged/Sample_<n>_R1.fastq.gz, Sample_<n>_R2.fastq.gz (30 libraries)
#   - samples_01_merged.txt
#   - adapters_clean.fasta (Illumina adapter sequences)
#   - transcriptome_MBE/final_transcriptome.fasta (H. forsteriana reference
#     transcriptome; external, see README)
#   - meta_plant_genome/For_Diamond/:
#       Uniprot_AMF_with_decoy2.fasta  599,732 UniProt Glomeromycota proteins
#                                      plus 13,488,456 UniRef90 clusters as
#                                      decoys (13.33 M non-AMF fungi, 94,859
#                                      Glomeromycota, 62,233 unresolved, 2,972
#                                      other eukaryotes)
#       uniprot_acc2taxid.map          accession -> NCBI taxid
#       nodes.dmp, names.dmp           NCBI taxdump, downloaded 3 March 2026
#       AMF_union_descendants.txt      1,896 NCBI taxids of the Glomeromycota
#                                      subtree (AMF whitelist used by 07)
#     The FASTA concatenation and the whitelist were built interactively and
#     no script survives.
#   - meta_plant_genome/For_Diamond/Full_Fungi/
#     uniprot_glomeromycota_annotations.tsv (UniProt annotation table)
#
# Output:
#   - 03_trimmed/*_paired.fastq.gz (trimmed reads, input to Salmon)
#   - 08b_tx_decoy2_annotated/Sample_<n>.annotated.tsv (annotated AMF hits,
#     input to the AMF count matrix)
################################################################################


# ==============================================================================
# 01_trim_array.pbs
# (HPC: Sandbox/02_trim_array.pbs)
# ==============================================================================
# Array job trimming all 30 merged libraries with Trimmomatic: Illumina
# adapter clipping (adapters_clean.fasta, 2:30:10), a 4-base sliding window at
# mean quality 20, and a 50 bp minimum length. Only the _paired outputs are
# used downstream.

#!/bin/bash
#PBS -N trim_01merged
#PBS -J 0-29
#PBS -l select=1:ncpus=64:mem=128gb
#PBS -l walltime=06:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

module load tools/prod
module load Trimmomatic/0.39-Java-11

# Inputs
IN_DIR="$PBS_O_WORKDIR/01_merged"
SAMPLE_LIST="$PBS_O_WORKDIR/samples_01_merged.txt"

# Adapters (you have adapters_clean.fasta; use that unless you truly have adapters.fasta)
ADAPTERS="$PBS_O_WORKDIR/adapters_clean.fasta"

# Outputs
OUT_DIR="$PBS_O_WORKDIR/03_trimmed"
mkdir -p "$OUT_DIR"

[[ -d "$IN_DIR" ]] || { echo "Missing input dir: $IN_DIR"; exit 1; }
[[ -s "$SAMPLE_LIST" ]] || { echo "Missing sample list: $SAMPLE_LIST"; exit 1; }
[[ -s "$ADAPTERS" ]] || { echo "Missing adapters fasta: $ADAPTERS"; exit 1; }

# Grab sample name for this array index (0-based)
n=$(sed -n "$((PBS_ARRAY_INDEX+1))p" "$SAMPLE_LIST")

[[ -n "${n:-}" ]] || { echo "Could not read sample for PBS_ARRAY_INDEX=$PBS_ARRAY_INDEX"; exit 1; }

R1="$IN_DIR/${n}_R1.fastq.gz"
R2="$IN_DIR/${n}_R2.fastq.gz"

echo "PBS_ARRAY_INDEX=$PBS_ARRAY_INDEX  sample=$n"
echo "R1=$R1"
echo "R2=$R2"
echo "Adapters=$ADAPTERS"
echo "OUT_DIR=$OUT_DIR"

[[ -s "$R1" ]] || { echo "Missing R1: $R1"; exit 1; }
[[ -s "$R2" ]] || { echo "Missing R2: $R2"; exit 1; }

trimmomatic PE \
  -threads 64 \
  -phred33 \
  "$R1" "$R2" \
  "$OUT_DIR/${n}_R1_paired.fastq.gz" "$OUT_DIR/${n}_R1_unpaired.fastq.gz" \
  "$OUT_DIR/${n}_R2_paired.fastq.gz" "$OUT_DIR/${n}_R2_unpaired.fastq.gz" \
  ILLUMINACLIP:"$ADAPTERS":2:30:10 \
  SLIDINGWINDOW:4:20 \
  MINLEN:50

echo "Finished sample $n"


# ==============================================================================
# 02_diamond_makedb.pbs
# (HPC: Sandbox/diamond_makedb_decoy2_tax.pbs)
# ==============================================================================
# Builds the taxonomy-aware DIAMOND database searched by 05, so that blastx
# output carries NCBI taxids (staxids). Assignment to AMF in 07 depends only
# on the taxid of the best hit, not on which part of the database the hit came
# from, so the Glomeromycota clusters inside the decoy count as AMF.

#!/bin/bash
#PBS -N diamond_makedb_decoy2_tax
#PBS -l select=1:ncpus=16:mem=64gb
#PBS -l walltime=02:00:00
#PBS -j oe

set -euo pipefail

cd "$PBS_O_WORKDIR"

module load tools/prod
module load DIAMOND/2.1.8-GCC-12.3.0

DIR="$PBS_O_WORKDIR/meta_plant_genome/For_Diamond"

FASTA="$DIR/Uniprot_AMF_with_decoy2.fasta"
DB="$DIR/Uniprot_AMF_with_decoy2_tax"
TAXONMAP="$DIR/uniprot_acc2taxid.map"
NODES="$DIR/nodes.dmp"
NAMES="$DIR/names.dmp"

[[ -s "$FASTA" ]]    || { echo "ERROR: Missing FASTA: $FASTA"; exit 1; }
[[ -s "$TAXONMAP" ]] || { echo "ERROR: Missing taxon map: $TAXONMAP"; exit 1; }
[[ -s "$NODES" ]]    || { echo "ERROR: Missing nodes.dmp: $NODES"; exit 1; }
[[ -s "$NAMES" ]]    || { echo "ERROR: Missing names.dmp: $NAMES"; exit 1; }

echo "Starting DIAMOND makedb with taxonomy support"
echo "FASTA      : $FASTA"
echo "DB output  : ${DB}.dmnd"
echo "Taxon map  : $TAXONMAP"

diamond makedb \
  --in "$FASTA" \
  --db "$DB" \
  --taxonmap "$TAXONMAP" \
  --taxonnodes "$NODES" \
  --taxonnames "$NAMES"

echo "DIAMOND taxonomy-enabled DB created: ${DB}.dmnd"


# ==============================================================================
# 03_star_index_transcriptome.pbs
# (HPC: Scripts_transcriptome/01b_STAR_index_howea_transcriptome.pbs)
# ==============================================================================
# Builds a STAR index for the Howea reference transcriptome, which is the
# reference used to separate palm from non-palm reads.

#!/bin/bash
#PBS -N STAR_index_Howea_tx
#PBS -l select=1:ncpus=16:mem=64gb
#PBS -l walltime=04:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

module load tools/prod
module load STAR

REF_DIR="$PBS_O_WORKDIR/transcriptome_MBE"

TRANSCRIPTOME_FA="$REF_DIR/final_transcriptome.fasta"

INDEX_DIR="$REF_DIR/01_star_index_howea_transcriptome"
mkdir -p "$INDEX_DIR"

[[ -s "$TRANSCRIPTOME_FA" ]] || { echo "Missing transcriptome FASTA: $TRANSCRIPTOME_FA"; exit 1; }

# Count sequences to estimate index size
N_SEQS=$(grep -c "^>" "$TRANSCRIPTOME_FA")
echo "Number of transcripts: $N_SEQS"
echo "Transcriptome FASTA: $TRANSCRIPTOME_FA"
echo "STAR index dir: $INDEX_DIR"

# genomeSAindexNbases: rule of thumb = min(14, log2(total_bases)/2 - 1)
# For a typical palm transcriptome (~100 Mb) this lands around 11-12.
# Adjust if STAR warns about it.
GENOME_SA_INDEX_NBASES=11

STAR \
  --runMode genomeGenerate \
  --runThreadN 16 \
  --genomeDir "$INDEX_DIR" \
  --genomeFastaFiles "$TRANSCRIPTOME_FA" \
  --genomeSAindexNbases "$GENOME_SA_INDEX_NBASES"

echo "STAR transcriptome indexing completed successfully."
echo "Index dir: $INDEX_DIR"


# ==============================================================================
# 04_star_align_transcriptome.pbs
# (HPC: Scripts_transcriptome/03b_STAR_align_howea_transcriptome_all30.pbs
#  and 03b_retry_sample30.pbs)
# ==============================================================================
# Array job aligning all 30 trimmed libraries to the Howea transcriptome.
# Unmapped reads are written out as FASTQ and become the input to the AMF side.
# --alignIntronMax 1 and --alignEndsType EndToEnd are set because the reference
# is a transcriptome, not a genome. Sample_30 failed in the array run and was
# rerun alone with identical parameters (equivalent to qsub -J 29-29 here).
# Step 05 reads the unmapped reads from a copy of this directory on $SCRATCH
# (disk quota); the logs used for the library table stay here.

#!/bin/bash
#PBS -N STAR_align_howea_tx
#PBS -J 0-29
#PBS -l select=1:ncpus=48:mem=100gb
#PBS -l walltime=12:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

module load tools/prod
module load STAR

INDEX_DIR="$PBS_O_WORKDIR/transcriptome_MBE/01_star_index_howea_transcriptome"
SAMPLE_LIST="$PBS_O_WORKDIR/samples_01_merged.txt"
TRIM_DIR="$PBS_O_WORKDIR/03_trimmed"

OUT_BASE="$PBS_O_WORKDIR/04_star_align_howea_transcriptome"
mkdir -p "$OUT_BASE"

n=$(sed -n "$((PBS_ARRAY_INDEX+1))p" "$SAMPLE_LIST")
[[ -n "${n:-}" ]] || { echo "Could not read sample for PBS_ARRAY_INDEX=$PBS_ARRAY_INDEX from $SAMPLE_LIST"; exit 1; }

R1="$TRIM_DIR/${n}_R1_paired.fastq.gz"
R2="$TRIM_DIR/${n}_R2_paired.fastq.gz"

OUTDIR="$OUT_BASE/${n}"
mkdir -p "$OUTDIR"

BAMSORT_RAM=60000000000   # 60 GB

echo "PBS_ARRAY_INDEX=$PBS_ARRAY_INDEX  sample=$n"
echo "INDEX_DIR=$INDEX_DIR"
echo "SAMPLE_LIST=$SAMPLE_LIST"
echo "R1=$R1"
echo "R2=$R2"
echo "OUTDIR=$OUTDIR"
echo "limitBAMsortRAM=$BAMSORT_RAM bytes"

[[ -d "$INDEX_DIR" ]] || { echo "Missing STAR index dir: $INDEX_DIR"; exit 1; }
[[ -s "$SAMPLE_LIST" ]] || { echo "Missing sample list: $SAMPLE_LIST"; exit 1; }
[[ -s "$R1" ]] || { echo "Missing R1: $R1"; exit 1; }
[[ -s "$R2" ]] || { echo "Missing R2: $R2"; exit 1; }

STAR \
  --runThreadN 48 \
  --genomeDir "$INDEX_DIR" \
  --readFilesIn "$R1" "$R2" \
  --readFilesCommand zcat \
  --outFileNamePrefix "${OUTDIR}/" \
  --outSAMtype BAM SortedByCoordinate \
  --limitBAMsortRAM "$BAMSORT_RAM" \
  --outReadsUnmapped Fastx \
  --alignIntronMax 1 \
  --alignEndsType EndToEnd \
  --outFilterMultimapNmax 20 \
  --outFilterMismatchNoverLmax 0.1 \
  --outSAMattributes NH HI AS nM

echo "Finished STAR transcriptome alignment for sample $n"
echo "Host BAM: ${OUTDIR}/Aligned.sortedByCoord.out.bam"
echo "Unmapped mate1: ${OUTDIR}/Unmapped.out.mate1"
echo "Unmapped mate2: ${OUTDIR}/Unmapped.out.mate2"


# ==============================================================================
# 05_diamond_blastx.pbs
# (HPC: Scripts_transcriptome/05b_diamond_decoy2_from_transcriptome_unmapped.pbs
#  and 05b_diamond_decoy2_tx_retry.pbs)
# ==============================================================================
# Array job running DIAMOND blastx on the reads that did not map to the Howea
# transcriptome, against the database from 02. Mates are concatenated because
# DIAMOND takes a single read stream. NCBI taxon ids are carried in the output
# (staxids). The first run wrote to the project directory and five libraries
# (Samples 22, 27, 28, 29, 30) failed when it filled; they were rerun with
# identical parameters and all paths on $SCRATCH, as given here. All 30 hit
# tables are read from $SCRATCH by 06.

#!/bin/bash
#PBS -N diamond_decoy2_tx
#PBS -J 0-29
#PBS -l select=1:ncpus=48:mem=192gb
#PBS -l walltime=72:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

module load tools/prod
module load DIAMOND/2.1.8-GCC-12.3.0

SCRATCH="/rds/general/user/$USER/ephemeral"

SAMPLE_LIST="$PBS_O_WORKDIR/samples_01_merged.txt"
STAR_DIR="$SCRATCH/04_star_align_howea_transcriptome"
MERGE_DIR="$SCRATCH/05b_tx_nonHowea_merged_fastq_decoy2"
OUT_DIR="$SCRATCH/05c_tx_decoy2_direct_allhits"

mkdir -p "$MERGE_DIR" "$OUT_DIR"

DB="$PBS_O_WORKDIR/meta_plant_genome/For_Diamond/Uniprot_AMF_with_decoy2_tax"

sample=$(sed -n "$((PBS_ARRAY_INDEX+1))p" "$SAMPLE_LIST")
[[ -n "${sample:-}" ]] || { echo "ERROR: No sample for PBS_ARRAY_INDEX=$PBS_ARRAY_INDEX"; exit 1; }

R1="$STAR_DIR/${sample}/Unmapped.out.mate1"
R2="$STAR_DIR/${sample}/Unmapped.out.mate2"

[[ -s "$R1" ]] || { echo "ERROR: Missing R1: $R1"; exit 1; }
[[ -s "$R2" ]] || { echo "ERROR: Missing R2: $R2"; exit 1; }
[[ -s "${DB}.dmnd" ]] || { echo "ERROR: Missing DIAMOND DB: ${DB}.dmnd"; exit 1; }

MERGED="$MERGE_DIR/${sample}.nonHowea.fastq.gz"
OUTTSV="$OUT_DIR/${sample}.allhits.with_taxid.tsv"
TMPDIR="$OUT_DIR/tmp_${sample}"

mkdir -p "$TMPDIR"

echo "=============================="
echo "PBS_ARRAY_INDEX=$PBS_ARRAY_INDEX"
echo "Sample : $sample"
echo "R1     : $R1"
echo "R2     : $R2"
echo "Merged : $MERGED"
echo "DB     : ${DB}.dmnd"
echo "Output : $OUTTSV"
echo "Tmp    : $TMPDIR"
echo "=============================="

# Merge mates because DIAMOND uses single read stream
if [[ ! -s "$MERGED" ]]; then
    cat "$R1" "$R2" | gzip -c > "$MERGED"
fi

diamond blastx \
  --db "$DB" \
  --query "$MERGED" \
  --out "$OUTTSV" \
  --outfmt 6 qseqid sseqid pident length evalue bitscore staxids \
  --max-target-seqs 25 \
  --evalue 1e-5 \
  --sensitive \
  --threads 48 \
  --tmpdir "$TMPDIR"

echo "Done: $sample"


# ==============================================================================
# 06_top_hit.pbs
# (HPC: Scripts_transcriptome/06b_decoy2_tx_tophit_array.pbs)
# ==============================================================================
# Reduces the DIAMOND output to a single best hit per read, sorting by e-value,
# then bitscore, then percent identity, then alignment length.

#!/bin/bash
#PBS -N decoy2_tx_tophit_retry
#PBS -J 0-29
#PBS -l select=1:ncpus=1:mem=32gb
#PBS -l walltime=08:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

SCRATCH="/rds/general/user/$USER/ephemeral"

SAMPLE_LIST="$PBS_O_WORKDIR/samples_01_merged.txt"
IN_DIR="$SCRATCH/05c_tx_decoy2_direct_allhits"
OUT_DIR="$PBS_O_WORKDIR/06b_tx_decoy2_direct_tophits"
SORT_TMP="$PBS_O_WORKDIR/tmp_sort"

mkdir -p "$OUT_DIR" "$SORT_TMP"

sample=$(sed -n "$((PBS_ARRAY_INDEX+1))p" "$SAMPLE_LIST")
[[ -n "${sample:-}" ]] || { echo "ERROR: No sample for PBS_ARRAY_INDEX=$PBS_ARRAY_INDEX"; exit 1; }

INPUT="$IN_DIR/${sample}.allhits.with_taxid.tsv"
OUTPUT="$OUT_DIR/${sample}.top_hits.with_taxid.tsv"

[[ -s "$INPUT" ]] || { echo "ERROR: Missing input: $INPUT"; exit 1; }

echo "=============================="
echo "Sample : $sample"
echo "Input  : $INPUT"
echo "Output : $OUTPUT"
echo "=============================="

LC_ALL=C sort -T "$SORT_TMP" \
  -t $'\t' -k1,1 -k5,5g -k6,6gr -k3,3gr -k4,4gr "$INPUT" | \
awk -F'\t' '!seen[$1]++' > "$OUTPUT"

echo "Done: $sample"


# ==============================================================================
# 07_amf_filter.pbs
# (HPC: Scripts_transcriptome/07b_decoy2_tx_amf_filter.pbs)
# ==============================================================================
# Retains only those best hits whose NCBI taxon id falls within the AMF
# (Glomeromycota) subtree, listed in AMF_union_descendants.txt. Hits to decoy
# sequences outside Glomeromycota are discarded here.

#!/bin/bash
#PBS -N decoy2_tx_amf_filter
#PBS -J 0-29
#PBS -l select=1:ncpus=1:mem=8gb
#PBS -l walltime=04:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

SAMPLE_LIST="$PBS_O_WORKDIR/samples_01_merged.txt"
IN_DIR="$PBS_O_WORKDIR/06b_tx_decoy2_direct_tophits"
OUT_DIR="$PBS_O_WORKDIR/07b_tx_decoy2_AMF_hits"
WHITELIST="$PBS_O_WORKDIR/meta_plant_genome/For_Diamond/AMF_union_descendants.txt"

mkdir -p "$OUT_DIR"

sample=$(sed -n "$((PBS_ARRAY_INDEX+1))p" "$SAMPLE_LIST")
[[ -n "${sample:-}" ]] || { echo "ERROR: No sample for PBS_ARRAY_INDEX=$PBS_ARRAY_INDEX"; exit 1; }

INPUT="$IN_DIR/${sample}.top_hits.with_taxid.tsv"
OUTPUT="$OUT_DIR/${sample}.AMF.top_hits.with_taxid.tsv"

[[ -s "$INPUT" ]] || { echo "ERROR: Missing input: $INPUT"; exit 1; }
[[ -s "$WHITELIST" ]] || { echo "ERROR: Missing whitelist: $WHITELIST"; exit 1; }

echo "=============================="
echo "Sample   : $sample"
echo "Input    : $INPUT"
echo "Output   : $OUTPUT"
echo "Whitelist: $WHITELIST"
echo "=============================="

awk -F'\t' '
BEGIN { OFS="\t" }
FNR==NR {
    gsub(/\r/, "", $1)
    if ($1 != "") keep[$1]=1
    next
}
{
    n = split($7, taxa, /[;,|]/)
    for (i=1; i<=n; i++) {
        gsub(/^ +| +$/, "", taxa[i])
        if (taxa[i] in keep) {
            print
            next
        }
    }
}
' "$WHITELIST" "$INPUT" > "$OUTPUT"

echo "Lines out: $(wc -l < "$OUTPUT")"
echo "Done: $sample"


# ==============================================================================
# 08_join_annotations.pbs
# (HPC: Scripts_transcriptome/08b_decoy2_tx_join_annotations.pbs)
# ==============================================================================
# Extracts the UniProt accession from the subject id and left-joins the UniProt
# Glomeromycota annotation table (genus, species, organism, protein name, gene
# names). The result is the per-library annotated AMF hit table from which the
# AMF count matrix is built (Stage 2).

#!/bin/bash
#PBS -N decoy2_tx_join_ann
#PBS -J 0-29
#PBS -l select=1:ncpus=1:mem=16gb
#PBS -l walltime=06:00:00
#PBS -j oe

set -euo pipefail
cd "$PBS_O_WORKDIR"

SAMPLE_LIST="$PBS_O_WORKDIR/samples_01_merged.txt"

IN_DIR="$PBS_O_WORKDIR/07b_tx_decoy2_AMF_hits"
OUT_DIR="$PBS_O_WORKDIR/08b_tx_decoy2_annotated"
mkdir -p "$OUT_DIR"

ANN="$PBS_O_WORKDIR/meta_plant_genome/For_Diamond/Full_Fungi/uniprot_glomeromycota_annotations.tsv"
ANN_SORTED="$OUT_DIR/uniprot_glomeromycota_annotations.sorted.tsv"

[[ -s "$ANN" ]] || { echo "ERROR: Missing annotation TSV: $ANN"; exit 1; }

if [[ ! -s "$ANN_SORTED" ]]; then
    tmp="${ANN_SORTED}.tmp.$$"
    LC_ALL=C sort -t $'\t' -k1,1 "$ANN" > "$tmp"
    mv "$tmp" "$ANN_SORTED"
fi

sample=$(sed -n "$((PBS_ARRAY_INDEX+1))p" "$SAMPLE_LIST")
[[ -n "${sample:-}" ]] || { echo "ERROR: No sample for PBS_ARRAY_INDEX=$PBS_ARRAY_INDEX"; exit 1; }

INPUT="$IN_DIR/${sample}.AMF.top_hits.with_taxid.tsv"
WITH_ACC="$OUT_DIR/${sample}.AMF.with_acc.tsv"
WITH_ACC_SORTED="$OUT_DIR/${sample}.AMF.with_acc.sorted.tsv"
OUTPUT="$OUT_DIR/${sample}.annotated.tsv"

[[ -s "$INPUT" ]] || { echo "ERROR: Missing input AMF file: $INPUT"; exit 1; }

echo "=============================="
echo "Sample : $sample"
echo "Input  : $INPUT"
echo "Ann    : $ANN_SORTED"
echo "Output : $OUTPUT"
echo "=============================="

awk -F $'\t' 'BEGIN{OFS="\t"}{
    split($2,a,"|")
    acc=a[2]
    print $1, acc, $2, $3, $4, $5, $6, $7
}' "$INPUT" > "$WITH_ACC"

LC_ALL=C sort -t $'\t' -k2,2 "$WITH_ACC" > "$WITH_ACC_SORTED"

join -t $'\t' -a 1 -e NA -o auto -1 2 -2 1 \
    "$WITH_ACC_SORTED" \
    "$ANN_SORTED" \
> "$OUTPUT"

echo "Joined lines: $(wc -l < "$OUTPUT")"
echo "Done: $sample"
