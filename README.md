# Sympatric palms rewire their partnership with mycorrhizal fungi

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24277188.svg)](https://doi.org/10.5281/zenodo.24277188)

This repository contains the bioinformatic pipelines, R analysis scripts and processed data supporting the manuscript:

> Balducci, M. G., Lee, S.-J., Brook, T. S., Macleod, K., Butlin, R., Bidartondo, M., Turnbull, C. G. N., Sanders, I., Hutton, I. J. & Savolainen, V. (2026). Sympatric palms rewire their partnership with mycorrhizal fungi. [journal, volume, DOI]

Scripts by Marco G. Balducci.

The study has two parts, each in its own folder with its own README giving the full step-by-step detail:

| Folder | Data | Hypotheses |
|---|---|---|
| [`WP1_metabarcoding/`](WP1_metabarcoding) | PacBio HiFi metabarcoding of arbuscular mycorrhizal fungi (AMF) in palm roots and soil | H1a–H1c |
| [`WP2_dual_RNAseq/`](WP2_dual_RNAseq) | Dual RNA-seq of palm roots and their AMF | H2a–H2c, H3 |

```
WP1_metabarcoding/
├── pipeline/   Stages 0–5: demultiplexing to the analysis workspace
├── analysis/   Stage 6: H1a–H1c statistics and figures
├── config/     pool barcodes and sample sheets
├── envs/       conda environments
└── data/       processed inputs and the analysis workspace
WP2_dual_RNAseq/
├── WP2_01_upstream_pipeline.sh   steps 01–08
├── WP2_02_count_matrices.sh      steps 09–21
├── WP2_03_analysis.R             steps 22–57
└── data/       small input files
```

## 1. System requirements

**Operating systems**

- Pipelines (WP1 Stages 0–4; WP2 steps 01–21): Linux HPC with PBS Pro (Imperial College London).
- Analyses: WP1 Stages 5–6 on macOS with R 4.4.2 (also run on Linux and Windows); WP2 steps 22–57 on the HPC with R 4.4.2 and Bioconductor 3.20.

**Software dependencies**

- WP1: three conda environments in `WP1_metabarcoding/envs/` (lima 2.13.0, samtools 1.6, cutadapt 5.2, VSEARCH 2.29.1/2.31.0, ITSx 1.1.3, BLAST+ 2.16.0, MAFFT 7.526, RAxML-NG 2.0.2, EPA-ng 0.3.8, gappa 0.9.0, FastTree 2.2.0).
- WP2: Trimmomatic 0.39, STAR 2.7.10b, DIAMOND 2.1.8, Salmon 1.9.0, TransDecoder 5.7.1, eggNOG-mapper 2.1.12 (eggNOG 5.0.2).
- R packages, WP1: dplyr, tidyr, readr, tibble, stringr, ggplot2, patchwork, ggrepel, readxl, vegan, permute, ape, phytools, adephylo, phylobase, ALDEx2.
- R packages, WP2: data.table, DESeq2, edgeR, tximport, BiocParallel, matrixStats, vegan, vcfR, ggplot2, ggrepel, patchwork, reshape2, readxl, dplyr.

**Reference databases**

- MaarjAM SSU virtual-taxon type sequences (downloaded 18 March 2026); V18 AMF LSU database and backbone tree (Delavaux et al. 2024, commit `f4a0014`).
- UniProt Glomeromycota proteins with UniRef90 decoys and the NCBI Taxonomy dump (3 March 2026); eggNOG 5.0.2; the *Howea forsteriana* reference transcriptome [citation].

**Non-standard hardware**

- The pipelines and the WP2 analyses need an HPC cluster. The WP1 analysis runs on a standard laptop.

## 2. Installation guide

```
git clone https://github.com/SavolainenLab/Howea_AMF.git
cd Howea_AMF
```

WP1 conda environments (pipeline only):

```
conda env create -f WP1_metabarcoding/envs/env_lima_base.yml
conda env create -f WP1_metabarcoding/envs/env_amf_pipeline.yml
conda env create -f WP1_metabarcoding/envs/env_amf_lsu.yml
```

R packages (both parts):

```r
install.packages(c("dplyr", "tidyr", "readr", "tibble", "stringr", "ggplot2",
                   "patchwork", "ggrepel", "readxl", "vegan", "permute", "ape",
                   "phytools", "adephylo", "phylobase", "data.table", "matrixStats",
                   "vcfR", "reshape2", "BiocManager"))
BiocManager::install(c("ALDEx2", "DESeq2", "edgeR", "tximport", "BiocParallel"))
```

The WP2 command-line tools were run as HPC modules; versions are listed above. Typical install time is under 30 minutes.

## 3. Instructions for use

**Data**

- Raw reads (WP1 metabarcoding and WP2 RNA-seq): NCBI BioProject [PRJNA1562722](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1562722).
- Processed data: in each part's `data/` folder.
- `uniprot_glomeromycota.fasta.gz` (UniProt Glomeromycota proteins used by WP2) is too large for GitHub and is archived separately on Zenodo: https://doi.org/10.5281/zenodo.24277619.
- The WP2 hybrid analysis (step 50) also uses two WP1 files, `WP1_metabarcoding/data/root_qPCR_reads_abund.xlsx` and `WP1_metabarcoding/data/LSUgated_setup.RData`; they are kept once, in WP1.

**Running the code**

- WP1: run the `pipeline/` stages in order on the HPC, then set the working directory to `WP1_metabarcoding/` and run `analysis/WP1_06_H1a_H1c_analyses.R`, which reads its inputs from `data/` and runs in a few minutes on a laptop. See [`WP1_metabarcoding/README.md`](WP1_metabarcoding/README.md).
- WP2: steps are numbered in the order they ran, and each reads only the outputs of earlier steps. Run the two shell scripts as PBS jobs, then `WP2_03_analysis.R`, from one project directory with the input files placed as listed in [`WP2_dual_RNAseq/README.md`](WP2_dual_RNAseq/README.md). The permutation null (step 23) ran as a PBS array of 20 chunks.

**Manuscript items**

| Item | Script |
|---|---|
| Fig. 1a and Suppl. Fig. 6 (maps) | drawn in QGIS; no script |
| Figs 1d–f, 2 and 3; Suppl. Figs 1–5; Suppl. Tables 2–5 | `WP1_metabarcoding/analysis/WP1_06_H1a_H1c_analyses.R` |
| Suppl. Tables 1 and 6 | `WP1_metabarcoding/pipeline/WP1_05_feature_table_workspace.sh` (steps 05i and 05g) |
| Suppl. Table 7 (PCR tags) | `WP1_metabarcoding/config/` |
| Figs 4 and 5; Suppl. Figs 7–18; Suppl. Tables 8–12 | `WP2_dual_RNAseq/WP2_03_analysis.R` (the step for each item is listed in the [WP2 README](WP2_dual_RNAseq/README.md#manuscript-items)) |

## 4. Citation and licence

**Citation:** if you use the code or data in this repository, please cite the paper above and the archived release: Balducci, M. G. et al. (2026). Code and data for: Sympatric palms rewire their partnership with mycorrhizal fungi. Zenodo. https://doi.org/10.5281/zenodo.24277188

**Licence:** code, MIT Licence (see [`LICENSE`](LICENSE)); data, CC-BY 4.0.
