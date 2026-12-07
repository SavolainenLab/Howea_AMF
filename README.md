# The role of mycorrhizal fungi in sympatric speciation in plants

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24277188.svg)](https://doi.org/10.5281/zenodo.24277188)

This repository contains the bioinformatic pipelines, R analysis scripts and processed data supporting the manuscript:

> Balducci, M. G., Lee, S.-J., Brook, T. S., Macleod, K., Butlin, R., Bidartondo, M., Turnbull, C. G. N., Sanders, I., Hutton, I. J. & Savolainen, V. (2026). The role of mycorrhizal fungi in sympatric speciation in plants. [journal, volume, DOI]

Scripts by Marco G. Balducci.

The study has three parts, each in its own folder with its own README giving the full step-by-step detail:

| Folder | Data | Hypotheses |
|---|---|---|
| [`WP1_metabarcoding/`](WP1_metabarcoding) | PacBio HiFi metabarcoding of arbuscular mycorrhizal fungi (AMF) in palm roots and soil | H1a–H1c |
| [`WP2_dual_RNAseq/`](WP2_dual_RNAseq) | Dual RNA-seq of palm roots and their AMF | H2a–H2c, H3 |
| [`WP3_seedling_survival/`](WP3_seedling_survival) | Survival of seedlings from hybrid and parental trees in a common garden | H3 |

```
WP1_metabarcoding/
├── pipeline/   Stages 0–5: demultiplexing to the analysis workspace
├── analysis/   Stage 6: H1a–H1c statistics and figures; Stage 7: site map
├── config/     pool barcodes and sample sheets
├── envs/       conda environments
└── data/       processed inputs and the analysis workspace
WP2_dual_RNAseq/
├── WP2_01_upstream_pipeline.sh   steps 01–08
├── WP2_02_count_matrices.sh      steps 09–21
├── WP2_03_analysis.R             steps 22–57
└── data/       small input files
WP3_seedling_survival/
├── WP3_01_seedling_survival.R    survival model and figure
└── data/       seedling heights
```

## 1. System requirements

**Operating systems**

- Pipelines (WP1 Stages 0–4; WP2 steps 01–21): Linux HPC with PBS Pro (Imperial College London).
- Analyses: WP1 Stages 5–7 and WP3 on macOS with R 4.4.2 (also run on Linux and Windows); WP2 steps 22–57 on the HPC with R 4.4.2 and Bioconductor 3.20.

**Software dependencies**

- WP1: three conda environments in `WP1_metabarcoding/envs/` (lima 2.13.0, samtools 1.6, cutadapt 5.2, VSEARCH 2.29.1/2.31.0, ITSx 1.1.3, BLAST+ 2.16.0, MAFFT 7.526, RAxML-NG 2.0.2, EPA-ng 0.3.8, gappa 0.9.0, FastTree 2.2.0).
- WP2: Trimmomatic 0.39, STAR 2.7.10b, DIAMOND 2.1.8, Salmon 1.9.0, TransDecoder 5.7.1, eggNOG-mapper 2.1.12 (eggNOG 5.0.2).
- R packages, WP1: dplyr, tidyr, readr, tibble, stringr, ggplot2, patchwork, ggrepel, readxl, vegan, permute, ape, phytools, adephylo, phylobase, ALDEx2; for the site map (Stage 7) also sf, terra and geodata.
- R packages, WP2: data.table, DESeq2, edgeR, tximport, BiocParallel, matrixStats, vegan, vcfR, ggplot2, ggrepel, patchwork, reshape2, readxl, dplyr.
- R packages, WP3: readxl, ggplot2, emmeans.

**Reference databases**

- MaarjAM SSU virtual-taxon type sequences (downloaded 18 March 2026); V18 AMF LSU database and backbone tree (Delavaux et al. 2024, commit `f4a0014`).
- UniProt Glomeromycota proteins with UniRef90 decoys and the NCBI Taxonomy dump (3 March 2026); eggNOG 5.0.2; the *Howea forsteriana* reference transcriptome (Osborne et al. 2019, *Molecular Biology and Evolution* 36, 2682–2697).

**Non-standard hardware**

- The pipelines and the WP2 analyses need an HPC cluster. The WP1 and WP3 analyses run on a standard laptop.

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

R packages (all parts):

```r
install.packages(c("dplyr", "tidyr", "readr", "tibble", "stringr", "ggplot2",
                   "patchwork", "ggrepel", "readxl", "vegan", "permute", "ape",
                   "phytools", "adephylo", "phylobase", "data.table", "matrixStats",
                   "vcfR", "reshape2", "emmeans", "sf", "terra", "geodata", "BiocManager"))
BiocManager::install(c("ALDEx2", "DESeq2", "edgeR", "tximport", "BiocParallel"))
```

The WP2 command-line tools were run as HPC modules; versions are listed above. Typical install time is under 30 minutes.

## 3. Demo

The processed data in each part's `data/` folder are the demo dataset; no raw reads or HPC are needed.

**Instructions**

```r
setwd("path/to/Howea_AMF/WP3_seedling_survival")
source("WP3_01_seedling_survival.R")

setwd("path/to/Howea_AMF/WP1_metabarcoding")
source("analysis/WP1_06_H1a_H1c_analyses.R")
```

**Expected output**

- WP3: the likelihood-ratio tests are printed to the console (seed source: χ² = 223.8, df = 1, P < 0.001) and `results/FigS10_seedling_survival.pdf` is written (Supplementary Fig. 10).
- WP1: the PERMANOVA results are printed to the console (for example, the two palm species on volcanic soil: R² = 0.023, P = 0.001) and the figures and tables are written to `results/hypotheses_LSUgated/` (for example `Fig2_species_ordination.pdf`).

**Expected run time** on a standard laptop: WP3, a few seconds; WP1, a few minutes.

## 4. Instructions for use

**Data**

- Raw reads (WP1 metabarcoding and WP2 RNA-seq): NCBI BioProject [PRJNA1562722](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1562722).
- Processed data: in each part's `data/` folder, including the root and soil qPCR measurements (`WP1_metabarcoding/data/root_qPCR_reads_abund.xlsx`, `soil_qPCR.xlsx`) and the seedling heights (`WP3_seedling_survival/data/seedling_heights.xlsx`).
- `uniprot_glomeromycota.fasta.gz` (UniProt Glomeromycota proteins used by WP2) is too large for GitHub and is archived separately on Zenodo: https://doi.org/10.5281/zenodo.24277619.
- The WP2 hybrid analysis (step 50) also uses two WP1 files, `WP1_metabarcoding/data/root_qPCR_reads_abund.xlsx` and `WP1_metabarcoding/data/LSUgated_setup.RData`; they are kept once, in WP1.

**Running the code**

- WP1: run the `pipeline/` stages in order on the HPC, then set the working directory to `WP1_metabarcoding/` and run `analysis/WP1_06_H1a_H1c_analyses.R`, which reads its inputs from `data/` and runs in a few minutes on a laptop. `analysis/WP1_07_site_map.R` draws the site map and needs an internet connection. See [`WP1_metabarcoding/README.md`](WP1_metabarcoding/README.md).
- WP2: steps are numbered in the order they ran, and each reads only the outputs of earlier steps. Run the two shell scripts as PBS jobs, then `WP2_03_analysis.R`, from one project directory with the input files placed as listed in [`WP2_dual_RNAseq/README.md`](WP2_dual_RNAseq/README.md). The permutation null (step 23) ran as a PBS array of 20 chunks.
- WP3: set the working directory to `WP3_seedling_survival/` and run `WP3_01_seedling_survival.R`. See [`WP3_seedling_survival/README.md`](WP3_seedling_survival/README.md).

**Manuscript items**

| Item | Script |
|---|---|
| Fig. 1a–c | photographs (Ian Hutton); no script |
| Figs 1d–f, 2 and 3; Supplementary Figs 1, 2 and 15–18; Supplementary Tables 6 and 9–11 | `WP1_metabarcoding/analysis/WP1_06_H1a_H1c_analyses.R` |
| Supplementary Fig. 11 (site map) | `WP1_metabarcoding/analysis/WP1_07_site_map.R` |
| Supplementary Table 4 (ASVs and virtual taxa) | ASV rows: `WP1_metabarcoding/pipeline/WP1_05_feature_table_workspace.sh` (step 05i); VT columns: `WP1_06_H1a_H1c_analyses.R` (section 4) |
| Supplementary Tables 2 and 3 (sites, primers) | compiled by hand; no script (the sample barcodes and sample sheets are in `WP1_metabarcoding/config/`) |
| Fig. 4; Supplementary Figs 3–9, 12–14, 19 and 20; Supplementary Tables 1, 5, 7, 8 and 12 | `WP2_dual_RNAseq/WP2_03_analysis.R` (the step for each item is listed in the [WP2 README](WP2_dual_RNAseq/README.md#manuscript-items)) |
| Supplementary Fig. 10 (seedling survival) | `WP3_seedling_survival/WP3_01_seedling_survival.R` |

Figures that show the sample groups use one colour scheme: *H. belmoreana* blue (`#2f6fb3`), *H. forsteriana* on volcanic soil green (`#82a877`), *H. forsteriana* on calcarenite gold (`#c8b661`), hybrids purple (`#8a63a8`) and, where hybrid classes are separated, F1 hybrids pink (`#d46a9f`).

## 5. Citation and licence

**Citation:** if you use the code or data in this repository, please cite the paper above and the archived release: Balducci, M. G. et al. (2026). Code and data for: The role of mycorrhizal fungi in sympatric speciation in plants. Zenodo. https://doi.org/10.5281/zenodo.24277188

**Licence:** code, MIT Licence (see [`LICENSE`](LICENSE)); data, CC-BY 4.0.
