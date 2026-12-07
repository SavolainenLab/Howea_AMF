# WP3: survival of seedlings from hybrid and parental trees

R analysis of the common-garden seedling experiment. For the paper, licence and citation, see the [repository README](../README.md).

## 1. System requirements

- macOS, R 4.4.2 (also runs on Linux and Windows); a standard laptop.
- R packages: readxl, ggplot2, emmeans.

## 2. Installation guide

```r
install.packages(c("readxl", "ggplot2", "emmeans"))
```

## 3. Instructions for use

**Data**

`data/seedling_heights.xlsx`: one row per seedling (1,360 seedlings).

| Column | Content |
|---|---|
| `id` | seedling number |
| `height_1`, `height_2`, `height_3` | height one, two and seven months after planting; 0 records a dead seedling |
| `plant` | seed source: `hb` (*H. belmoreana*), `hf_vol` and `hf_cal` (*H. forsteriana* from volcanic soil and from calcarenite), `hybrid` (hybrid trees) |
| `fungi` | inoculum: `no amf` (sterilised, uninoculated), `hb`, `hf vol`, `hf cal` (sterilised and inoculated with AM fungi from roots of that group), `local amf` (unsterilised) |
| `soil` | `vol` (volcanic) or `cal` (calcarenite) |

**Analysis**

| Manuscript section | Script | Output |
|---|---|---|
| Hybrid seedling survival (H3) | `WP3_01_seedling_survival.R` | Supplementary Fig. 10 |

Set the working directory to this folder (`setwd("path/to/Howea_AMF/WP3_seedling_survival")`) and run the script. It fits a binomial generalised linear model of survival at seven months (seed source + inoculum + soil), tests each term by a likelihood-ratio test and draws the figure. It runs in a few seconds.

## 4. Citation and licence

See the [repository README](../README.md).
