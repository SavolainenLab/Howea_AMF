# WP2: dual RNA-seq of palm roots and their AMF

Code for the dual RNA-seq analyses (palm and arbuscular mycorrhizal fungi, AMF). For the paper, licence and citation, see the [repository README](../README.md); the metabarcoding (WP1) is in [`../WP1_metabarcoding`](../WP1_metabarcoding).

## Contents

| File | Steps | What it does |
|---|---|---|
| `WP2_01_upstream_pipeline.sh` | 01–08 | Read trimming, alignment to the *Howea forsteriana* transcriptome, DIAMOND assignment of the non-palm reads to AMF |
| `WP2_02_count_matrices.sh` | 09–21 | AMF and palm count matrices, the filtered palm DESeq2 object, symbiosis-toolkit orthologue search, palm and AMF eggNOG annotation, AMF orthologous-group map |
| `WP2_03_analysis.R` | 22–57 (with 43b–43d and 52a–52e) | Every analysis, figure and table in the paper |
| `data/` | | Small input files (see below) |

Run everything from a project directory on the HPC; the paths below are relative to it.

Steps are numbered in the order they ran, and each step reads only the outputs of earlier steps. Under each script heading, `(HPC: ...)` gives the name the script ran under on the Imperial College London HPC. Output folders keep those names, because later steps read from them.

All jobs ran on the Imperial College London HPC (PBS Pro). Shell steps are PBS job scripts. `WP2_03_analysis.R` is one R file divided into sections; set `ROOT` at the top to the project directory. Step 23 ran as a PBS array of 20 chunks; set `N_CHUNK=1` to run it in one process. Steps 52b and 52d each ran as a PBS array of 50 jobs (`#PBS -J 1-50`), 20 replicates per job, with the job index read from `PBS_ARRAY_INDEX`.

## Manuscript items

| Item | Step |
|---|---|
| Fig. 4 — palm ordination | 32 |
| Supplementary Fig. 3 — COG composition, four panels | 31 |
| Supplementary Fig. 4 — symbiosis genes in the species contrast | 27 |
| Supplementary Fig. 5 — AMF ordination | 35 |
| Supplementary Fig. 6 — hybrid genotypes (triangle plot) | 48–49 |
| Supplementary Fig. 7 — colonisation and VT richness of hybrid roots | 50 |
| Supplementary Fig. 8 — transgressive expression of the symbiosis genes | 52 |
| Supplementary Fig. 9 — transgressive expression of the correlated palm transcripts (a, b) and AMF accessions (c, d) | 52, 54 |
| Supplementary Fig. 12 — per-taxon AMF expression shifts | 36–39 |
| Supplementary Fig. 13 — AMF reads, accessions and orthologous groups per palm transcript | 40 |
| Supplementary Fig. 14 — the same measures in hybrids | 51 |
| Supplementary Fig. 19 — all-pairs correlation distributions in the two species | 43d |
| Supplementary Fig. 20 — COG composition of the correlated palm transcripts | 47 |
| Supplementary Table 1 — transgressive expression | 52, 52a–52e |
| Supplementary Table 5 — libraries | 56–57 |
| Supplementary Table 7 — the 306 palm–AMF pairs | 46 |
| Supplementary Table 8 — hybrid genotypes | 48 |
| Supplementary Table 12 — COG categories of the species-DE transcripts | 30 |
| Differential expression, palm and AMF; permutation null | 22–24 |
| Symbiosis toolkit, gene level (species, soil) | 25–29 |
| Palm–AMF correlations | 41–44 |
| Transgressive expression against chance: backcrosses against F1 hybrids, per-tree counts, bootstrap and randomisation test | 52a–52e |
| Co-expression tests against chance (Supplementary Note 9): number of pairs, the 206 × 176 block in *H. belmoreana*, all-pairs distributions | 43b–43d |

Three steps produce figures that are not in the paper: 45 (correlograms of the 306 pairs), 53 (symbiosis-gene transcripts ordered by pathway position) and 55 (ordination of parents and hybrids). The re-pairing null at the end of step 43 is also not reported; the tests reported are steps 43b–43d.

Figures that show the sample groups use the colour scheme given in the [repository README](../README.md#3-instructions-for-use).

## Input data

### In this repository (`data/`, plus two WP1 files)

Place each file in the project directory as shown, decompressing `.gz` files where indicated.

| File | Place at |
|---|---|
| `sample_metadata.tsv` | `./` |
| `samples_01_merged.txt` | `./` |
| `adapters_clean.fasta` | `./` |
| `amf_acc_annotation.tsv.gz` | `./amf_acc_annotation.tsv` (gunzip) |
| `variant_sites_stringent.vcf.gz` | `./` |
| `AMF_union_descendants.txt` | `meta_plant_genome/For_Diamond/` |
| `uniprot_glomeromycota_annotations.tsv.gz` | `meta_plant_genome/For_Diamond/Full_Fungi/uniprot_glomeromycota_annotations.tsv` (gunzip) |
| `Mtruncatula_proteins.fasta` | `meta_plant_genome/` |
| `toolkit12_proteins.fasta` | `meta_plant_genome/` |
| `toolkit_delaux_proteins.fasta` | `meta_plant_genome/` |
| `../WP1_metabarcoding/data/root_qPCR_reads_abund.xlsx` | `./` |
| `confirm.csv` | `./` |
| `../WP1_metabarcoding/data/LSUgated_setup.RData` | `./` |

`sample_metadata.tsv` gives, for each of the 30 libraries, the palm species, soil, group and a flag (`ok`, or `watch` for the three libraries with almost no palm reads: Samples 20, 22 and 30). `AMF_union_descendants.txt` lists the NCBI taxon IDs of the Glomeromycota subtree used to assign hits to AMF. `amf_acc_annotation.tsv` gives the genus, species, organism, protein name and gene names of each UniProt Glomeromycota accession. `Mtruncatula_proteins.fasta` is the *Medicago truncatula* proteome (MtrunA17r5.0); the two toolkit files hold the Medicago proteins of the Mateus et al. (2019) AM-induced gene set and the Delaux et al. (2013) symbiosis toolkit. `confirm.csv` is the WP1 sample sheet (one row per metabarcoding sample). It is used only for Supplementary Fig. 7 (step 50), together with two files kept with WP1: the root qPCR results and the metabarcoding workspace.

### From Zenodo (https://doi.org/10.5281/zenodo.24277619)

| File | Place at |
|---|---|
| `uniprot_glomeromycota.fasta.gz` | `meta_plant_genome/uniprot_glomeromycota.fasta` (gunzip) |

The 599,732 UniProt Glomeromycota protein sequences (used in steps 17 and 19).

### Not distributed here

- **Raw reads**: NCBI BioProject [PRJNA1562722](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1562722).
- **Reference transcriptome** (`transcriptome_MBE/final_transcriptome.fasta`) and **draft genome** (`transcriptome_MBE/howea_forsteriana.min500.fasta.masked`, used only as the Salmon decoy): [citation].
- **DIAMOND database** (step 02): `Uniprot_AMF_with_decoy2.fasta`, 599,732 UniProt Glomeromycota proteins plus 13,488,456 UniRef90 clusters as decoys, with `uniprot_acc2taxid.map` and the NCBI Taxonomy dump (`nodes.dmp`, `names.dmp`) downloaded on 3 March 2026. UniProt/UniRef release: [release].
- **eggNOG database** 5.0.2 (`meta_plant_genome/eggnog_db/`).
- **TransDecoder** 5.7.1, installed locally at `tools/transdecoder-5.7.1`.

## Steps without a script

- **Lane merging** (before step 01): the two lanes of each library were concatenated into `01_merged/Sample_<n>_R{1,2}.fastq.gz`, with raw read pairs per library in `01_merged/raw_read_counts.tsv`.
- **DIAMOND database FASTA and AMF taxon list**: `Uniprot_AMF_with_decoy2.fasta` and `AMF_union_descendants.txt` were assembled interactively (contents described above).
- **TransDecoder** (step 15): the commands are reconstructed from TransDecoder's own logs.

## Software

Trimmomatic 0.39; STAR 2.7.10b; DIAMOND 2.1.8; Salmon 1.9.0; TransDecoder 5.7.1; eggNOG-mapper 2.1.12 (eggNOG 5.0.2); R 4.4.2 with Bioconductor 3.20: data.table, DESeq2, edgeR, tximport, BiocParallel, matrixStats, vegan, vcfR, ggplot2, ggrepel, patchwork, reshape2, readxl, dplyr.

## Citation

See the [repository README](../README.md).
