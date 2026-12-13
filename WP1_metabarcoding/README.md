# WP1: metabarcoding of root and soil AMF

Bioinformatic pipeline and R analysis for the metabarcoding of arbuscular mycorrhizal fungi (AMF) in palm roots and soil. For the paper, licence and citation, see the [repository README](../README.md); the dual RNA-seq (WP2) is in [`../WP2_dual_RNAseq`](../WP2_dual_RNAseq).

## 1. System requirements

**Operating systems**

- Pipeline (Stages 0–5): Linux HPC with PBS Pro (Imperial College London).
- Analysis (Stages 6–7): macOS, R 4.4.2. Also runs on Linux and Windows.

**Software dependencies**

- Pipeline: three conda environments, provided in `envs/`.
  - `env_lima_base.yml`: lima 2.13.0, samtools 1.6
  - `env_amf_pipeline.yml`: cutadapt 5.2, VSEARCH 2.29.1, ITSx 1.1.3, BLAST+ 2.16.0
  - `env_amf_lsu.yml`: MAFFT 7.526, RAxML-NG 2.0.2, EPA-ng 0.3.8, gappa 0.9.0, VSEARCH 2.31.0, FastTree 2.2.0
- Analysis (R): dplyr, tidyr, readr, tibble, stringr, ggplot2, patchwork, ggrepel, readxl, vegan, permute, ape, phytools, adephylo, phylobase, ALDEx2; for the site map also sf, terra and geodata.

**Reference databases**

- MaarjAM SSU virtual-taxon type sequences (https://maarjam.ut.ee; downloaded 18 March 2026).
- V18 AMF LSU database and backbone tree (Delavaux et al. 2024), AMF-LSU-Database-and-Pipeline repository, commit `f4a0014`.

**Non-standard hardware**

- Stages 0–4 need an HPC cluster.
- Stages 5–7 run on a standard laptop. Stage 7 needs an internet connection.

## 2. Installation guide

Clone the repository:

```
git clone https://github.com/SavolainenLab/Howea_AMF.git
cd Howea_AMF/WP1_metabarcoding
```

Create the conda environments (pipeline only):

```
conda env create -f envs/env_lima_base.yml
conda env create -f envs/env_amf_pipeline.yml
conda env create -f envs/env_amf_lsu.yml
```

Install the R packages:

```r
install.packages(c("dplyr", "tidyr", "readr", "tibble", "stringr", "ggplot2",
                   "patchwork", "ggrepel", "readxl", "vegan", "permute",
                   "ape", "phytools", "adephylo", "phylobase", "sf", "terra", "geodata",
                   "BiocManager"))
BiocManager::install("ALDEx2")
```

Typical install time is under 30 minutes.

## 3. Instructions for use

**Data**

- Raw HiFi reads: NCBI BioProject [PRJNA1562722](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1562722).
- Processed inputs and the final analysis workspace (`LSUgated_setup.RData`): in `data/`.
- qPCR measurements: `data/root_qPCR_reads_abund.xlsx` (roots) and `data/soil_qPCR.xlsx` (soils).
- Samples not analysed in the paper: the raw reads, the ASV table and `data/metadata_with_latlong_clean.tsv` also include soil from 15 sites without palms (samples C1–C8 and V1–V7; group `nopalm`). No roots were collected at these sites, so their root-tagged files contain only stray reads.

**Pipeline** (`pipeline/`; run in order; HPC paths are relative to `$HOME/WP1`)

| Stage | Script | Description |
|---|---|---|
| 0 | `WP1_00_demultiplexing.sh` | Demultiplexing by pool and root/soil barcodes |
| 1 | `WP1_01_qc_denoising.sh` | Primer trimming, quality filtering, UNOISE3 denoising, chimera removal |
| 2 | `WP1_02_asv_table.sh` | ASV × sample table |
| 3 | `WP1_03_taxonomy.sh` | Region extraction (ITSx); MaarjAM virtual-taxon assignment |
| 4 | `WP1_04_lsu_placement.sh`, `WP1_04_lsu_classify.R` | LSU phylogenetic placement; AMF family and genus |
| 5 | `WP1_05_feature_table_workspace.sh` | VT/LVT feature table, feature tree and analysis workspace; ASV rows of Supplementary Table 4 |

**Analysis** (`analysis/`)

| Manuscript section | Script | Outputs |
|---|---|---|
| H1a–H1c; soils; sequencing depth | `WP1_06_H1a_H1c_analyses.R` | Figs 1d–f, 2 and 3; Supplementary Figs 1, 2 and 15–18; Supplementary Tables 6 and 9–11; VT columns of Supplementary Table 4 |
| Sampling sites | `WP1_07_site_map.R` | Supplementary Fig. 11 |

Set the working directory to this folder (`setwd("path/to/Howea_AMF/WP1_metabarcoding")`) and run the script; it reads its inputs from `data/`. It runs in a few minutes on a laptop.

`WP1_07_site_map.R` downloads the surface geology (NSW Seamless Geology, Geological Survey of New South Wales, CC BY) and a coastline (GADM 4.1) when it runs, so it needs an internet connection.

Hybrid colonisation and VT richness (Supplementary Fig. 7) use the data in this folder but are drawn in the WP2 analysis (step 50).

## 4. Citation and licence

See the [repository README](../README.md).
