# Sympatric palms rewire their partnership with mycorrhizal fungi

Code and processed data for:

> Balducci, M. G., Lee, S.-J., Brook, T. S., Macleod, K., Butlin, R., Bidartondo, M., Turnbull, C. G. N., Sanders, I., Hutton, I. J. & Savolainen, V. (2026). Sympatric palms rewire their partnership with mycorrhizal fungi. [journal, volume, DOI]

Scripts by Marco G. Balducci.

The study has two parts, each in its own folder with its own README:

| Folder | Data | Manuscript |
|---|---|---|
| [`WP1_metabarcoding/`](WP1_metabarcoding) | PacBio HiFi metabarcoding of AMF in palm roots and soil | H1a–H1c |
| [`WP2_dual_RNAseq/`](WP2_dual_RNAseq) | Dual RNA-seq of palm roots and their AMF | H2a–H2c, H3 |

## Repository layout

```
WP1_metabarcoding/
├── README.md
├── pipeline/   Stages 0–5: demultiplexing to the analysis workspace (HPC, PBS Pro)
├── analysis/   Stage 6: H1a–H1c statistics and figures (R)
├── config/     pool barcodes and sample sheets
├── envs/       conda environments
└── data/       processed inputs and the analysis workspace
WP2_dual_RNAseq/
├── README.md
├── WP2_01_upstream_pipeline.sh   steps 01–08 (HPC, PBS Pro)
├── WP2_02_count_matrices.sh      steps 09–21 (HPC, PBS Pro)
├── WP2_03_analysis.R             steps 22–57 (R)
└── data/       small input files
```

## Where each manuscript item comes from

| Item | Script |
|---|---|
| Fig. 1a and Suppl. Fig. 6 (maps) | drawn in QGIS; no script |
| Fig. 1d–f, Figs 2 and 3 | `WP1_metabarcoding/analysis/WP1_06_H1a_H1c_analyses.R` |
| Suppl. Figs 1–5; Suppl. Tables 2–5 | `WP1_metabarcoding/analysis/WP1_06_H1a_H1c_analyses.R` |
| Suppl. Tables 1 and 6 | `WP1_metabarcoding/pipeline/WP1_05_feature_table_workspace.sh` (step 05i, 05g) |
| Suppl. Table 7 (PCR tags) | `WP1_metabarcoding/config/` |
| Figs 4 and 5; Suppl. Figs 7–18; Suppl. Tables 8–12 | `WP2_dual_RNAseq/WP2_03_analysis.R` (step for each item in the [WP2 README](WP2_dual_RNAseq/README.md#manuscript-items)) |

## Data availability

- **Raw reads:** metabarcoding (WP1), [SRA/ENA accession]; RNA-seq (WP2), [SRA/ENA accession].
- **Processed data:** in each part's `data/` folder.
- **Archived release:** [Zenodo DOI]. The Zenodo record also holds `uniprot_glomeromycota.fasta.gz` (UniProt Glomeromycota proteins used by WP2), which is too large for GitHub.

The WP2 hybrid analysis (step 50) reuses two WP1 files, `WP1_metabarcoding/data/root_qPCR_reads_abund.xlsx` and `WP1_metabarcoding/data/LSUgated_setup.RData`; they are kept once, in WP1.

## Requirements

- Pipelines (WP1 Stages 0–4, WP2 steps 01–21): Linux HPC with PBS Pro. Software and versions are listed in each README.
- Analyses (WP1 Stage 5–6, WP2 steps 22–57): R 4.4.2; a laptop is enough for WP1, the WP2 analyses ran on the HPC.

## Licence

Code: MIT Licence (see [`LICENSE`](LICENSE)). Data: CC-BY 4.0.

## Citation

If you use this code or data, please cite the paper above and the archived release ([Zenodo DOI]).
