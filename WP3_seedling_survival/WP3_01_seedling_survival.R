################################################################################
# SCRIPTS FOR THE SEEDLING SURVIVAL ANALYSIS IN BALDUCCI ET AL. (2026)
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
# SCRIPT 1: SURVIVAL OF SEEDLINGS FROM HYBRID AND PARENTAL TREES
#
# Description:
#   Common-garden experiment: seedlings from parental trees (H. belmoreana, and
#   H. forsteriana from volcanic soil and from calcarenite) and from hybrid
#   trees, grown in two soils under five AM fungal inoculum treatments (1,360
#   seedlings; one row per seedling). A seedling survived if it was alive at
#   the final census, seven months after planting (height_3 > 0; a height of 0
#   records a dead seedling). Parental sources are combined.
#
#   Binomial generalised linear model: survived ~ seed source (parental or
#   hybrid tree) + inoculum + soil; each term tested by a likelihood-ratio
#   test. Survival per seed source is estimated from the model, averaged over
#   inoculum and soil, with 95% confidence intervals (emmeans).
#   Supplementary Fig. 10.
#
#   Software: R 4.4.2 (readxl, ggplot2, emmeans).
#
# Input files required:
#   - data/seedling_heights.xlsx (id; height_1, height_2, height_3: heights at
#     one, two and seven months; plant: seed source; fungi: inoculum; soil)
#
# Output:
#   - results/FigS10_seedling_survival.pdf and the model summaries printed
################################################################################

# Run from this folder: setwd("path/to/Howea_AMF/WP3_seedling_survival")
library(readxl)
library(ggplot2)
library(emmeans)

IN_FILE <- "data/seedling_heights.xlsx"
OUT_DIR <- "results"
dir.create(OUT_DIR, showWarnings = FALSE)

# ==============================================================================
# 1. Data
# ==============================================================================
d <- as.data.frame(read_excel(IN_FILE))
d$survived <- as.integer(d$height_3 > 0)
d$type  <- factor(ifelse(d$plant == "hybrid", "Hybrids", "Parents"),
                  levels = c("Parents", "Hybrids"))
d$fungi <- factor(d$fungi, levels = c("no amf", "local amf", "hb", "hf cal", "hf vol"))
d$soil  <- factor(d$soil, levels = c("cal", "vol"))

cat("\nSurvivors / total\n")
print(with(d, cbind(survived = tapply(survived, type, sum), n = table(type),
                    prop = round(tapply(survived, type, mean), 3))))

# ==============================================================================
# 2. Model
# ==============================================================================
m <- glm(survived ~ type + fungi + soil, family = binomial, data = d)
print(summary(m))

cat("\nLikelihood-ratio tests\n")
lrt <- drop1(m, test = "Chisq")
print(lrt)

cat("\nOdds ratios (95% Wald CI)\n")
print(round(exp(cbind(OR = coef(m), confint.default(m))), 3))

# estimated survival per seed source (averaged over inoculum and soil)
emm <- emmeans(m, ~ type, type = "response")
print(emm)
cat("\nHybrids vs parents (odds ratio)\n")
print(summary(contrast(emm, method = "revpairwise"), infer = TRUE))

# ==============================================================================
# 3. Figure (Supplementary Fig. 10)
# ==============================================================================
p_val <- lrt["type", "Pr(>Chi)"]
stars <- if (p_val < 0.001) "***" else if (p_val < 0.01) "**" else if (p_val < 0.05) "*" else "n.s."

pe  <- as.data.frame(emm)
raw <- aggregate(survived ~ type, d, function(x) c(s = sum(x), n = length(x)))
pe$lab <- paste0(raw$survived[, "s"], "/", raw$survived[, "n"])

top <- max(pe$asymp.UCL) + 0.04      # height of the significance bracket

p <- ggplot(pe, aes(type, prob, fill = type)) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.12, colour = "black") +
  geom_point(shape = 21, size = 5, colour = "black", stroke = 0.4) +
  geom_text(aes(y = 0.03, label = lab), size = 3.2, colour = "grey30") +
  annotate("segment", x = 1, xend = 2, y = top, yend = top) +
  annotate("segment", x = c(1, 2), xend = c(1, 2), y = top, yend = top - 0.02) +
  annotate("text", x = 1.5, y = top + 0.015, label = stars, size = 5) +
  scale_fill_manual(values = c(Parents = "black", Hybrids = "#7B3294"), guide = "none") +
  scale_y_continuous(limits = c(0, 1.08), breaks = seq(0, 1, 0.25),
                     labels = function(x) paste0(x * 100, "%"),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Seedling survival (model estimate, 95% CI)") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(colour = "black", size = 12))

ggsave(file.path(OUT_DIR, "FigS10_seedling_survival.pdf"), p, width = 3.5, height = 4.5)
cat("wrote", file.path(OUT_DIR, "FigS10_seedling_survival.pdf"), "\n")
