#!/usr/bin/env Rscript

################################################################################
# SCRIPTS FOR THE AMF METABARCODING ANALYSES IN BALDUCCI ET AL. (2026)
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
# SCRIPT 4 (CLASSIFIER): LSU CLADE CLASSIFICATION
#
# Description:
#   Classifies EPA-ng placements into AMF / non-AMF, family and genus, using the
#   V18 clade definitions of AMFcladesExtract.R (Delavaux et al. 2024), applied
#   to the gappa-grafted tree from lsu_03_place.pbs. Run by lsu_04_classify.pbs.
#
#   Input : place/epa_result.newick (495 V18 reference tips + ASV_* tips)
#   Output: lsu_placement_taxonomy.tsv (ASV_id, amf, family, genus)
#
#   Method: the tree is rooted on the rice outgroup (Oryza sativa). For each
#   clade defined by a pair of boundary reference tips, the MRCA of the pair is
#   found, the clade extracted, and every ASV tip within it collected. An ASV
#   is AMF if it falls in the Glomeromycota clade; non-AMF ASVs carry no family
#   or genus.
#
#   Software: R 4.5.3, ape 5.8-1, TreeTools 2.4.0 (env amf_lsu)
#
# Input files required:
#   - place/epa_result.newick
#
# Output:
#   - lsu_placement_taxonomy.tsv
################################################################################

suppressMessages({ library(ape); library(TreeTools) })

WORK    <- "~/WP1/analysis/lsu_placement"
TREE    <- file.path(WORK, "place", "epa_result.newick")
OUTFILE <- file.path(WORK, "lsu_placement_taxonomy.tsv")
OUTGROUP  <- "M11585.1_Oryza_sativa"
AMF_START <- "FM876840_Geosiphon_pyriformis"
AMF_STOP  <- "FR750083.1_Paraglomeraceae_Paraglomus_laccatum"

stopifnot(file.exists(TREE))

# family-level clade definitions (boundary tip pairs)
familyDefs <- list(
  POL = c("MZ359659.1_Polonosporaceae_Polonospora_polonica", "MZ359658.1_Polonosporaceae_Polonospora_polonica"),
  AMB = c("MT832166.1_Ambisporaceae_Ambispora_leptoticha", "FN547539.1_Ambisporaceae_Ambispora_fennica"),
  ARC = c("MT832161.1_Archaeosporaceae_Archaeospora_trappei", "HG977202.1_Archaeosporaceae_Archaeospora_spainiae"),
  ENT = c("AJ972466.1_Entrophosporaceae_Entrophospora_Albahypha_drummondi", "MT722022.1_Entrophosporaceae_Entrophospora_argentinensis"),
  GLO = c("MK036783.1_Glomeraceae_Sclerocarpum_amazonicum", "PP753776.1_Glomeraceae_Glomus_mongioiense"),
  SEP = c("FN547496.1_Septoglomeraceae_Funneliformis_caledonium", "HF674439.1_Septoglomeraceae_Septoglomus_altomontanum"),
  DOM = c("MK875637.1_Dominikiaceae_Nanoglomus_plukenetiae", "KJ564165.2_Dominikiaceae_Dominikia_minuta"),
  SCL_KAM = c("MT832183.1_Sclerocystaceae_Oehlia_diaphana", "MN130956.1_Sclerocystaceae_Rhizophagus_maiae"),
  GIG = c("HQ871519.1_Gigasporaceae_Scutellospora_pernambucana", "OP205496.1_Gigasporaceae_Gigaspora_polymorphira"),
  PAC = c("FM876832.1_Pacisporaceae_Pacispora_scintillans", "FM876831.1_Pacisporaceae_Pacispora_scintillans"),
  SAC = c("KX345943.1_Sacculosporaceae_Sacculospora_felinovii", "KX355820.1_Sacculosporaceae_Sacculospora_baltica"),
  DIV = c("KF154769.1_Diversisporaceae_Desertispora_omaniana", "AY639236.1_Diversisporaceae_Diversispora_celata"),
  ACA = c("MT832197.1_Acaulosporaceae_Acaulospora_colombiana", "OK356207.1_Acaulosporaceae_Acaulospora_excavata"),
  PER = c("KY630236.1_Pervetustaceae_Pervetustus_simplex", "MT832159.1_Pervetustaceae_Pervetustus_simplex"),
  PAR = c("KY630232.1_Paraglomeraceae_Innospora_majewskii", "FR750083.1_Paraglomeraceae_Paraglomus_laccatum")
)
familyName <- c(POL="Polonosporaceae", AMB="Ambisporaceae", ARC="Archaeosporaceae",
                ENT="Entrophosporaceae", GLO="Glomeraceae", SEP="Septoglomeraceae",
                DOM="Dominikiaceae", SCL_KAM="Sclerocystaceae/Kamienskiaceae",
                GIG="Gigasporaceae", PAC="Pacisporaceae", SAC="Sacculosporaceae",
                DIV="Diversisporaceae", ACA="Acaulosporaceae", PER="Pervetustaceae",
                PAR="Paraglomeraceae")

# genus-level clade definitions
genusDefs <- list(
  POL_POL = c("MZ359659.1_Polonosporaceae_Polonospora_polonica", "MZ359658.1_Polonosporaceae_Polonospora_polonica"),
  AMB_AMB = c("MT832166.1_Ambisporaceae_Ambispora_leptoticha", "FN547539.1_Ambisporaceae_Ambispora_fennica"),
  ARC_ARC = c("MT832161.1_Archaeosporaceae_Archaeospora_trappei", "HG977202.1_Archaeosporaceae_Archaeospora_spainiae"),
  ENT_ENT = c("AJ972466.1_Entrophosporaceae_Entrophospora_Albahypha_drummondi", "MT722022.1_Entrophosporaceae_Entrophospora_argentinensis"),
  GLO_SCL = c("MK036783.1_Glomeraceae_Sclerocarpum_amazonicum", "MK036781.1_Glomeraceae_Sclerocarpum_amazonicum"),
  GLO_COM = c("OQ437305.1_Glomeraceae_Complexispora_mediterranea", "OQ437299.1_Glomeraceae_Complexispora_multistratosa"),
  GLO_GLO = c("MH560608.1_Glomeraceae_Glomus_bareae", "PP753776.1_Glomeraceae_Glomus_mongioiense"),
  SEP_SEP = c("JQ312667.1_Septoglomeraceae_Septoglomus_titan", "HF674439.1_Septoglomeraceae_Septoglomus_altomontanum"),
  SEP_FUNG = c("MK348930.1_Septoglomeraceae_Funneliglomus_sanmartinense", "MK348935.1_Septoglomeraceae_Funneliglomus_sanmartinense"),
  SEP_FUNF = c("FN547496.1_Septoglomeraceae_Funneliformis_caledonium", "FJ461828.1_Septoglomeraceae_Funneliformis_coronatus"),
  DOM_NAN = c("MK875637.1_Dominikiaceae_Nanoglomus_plukenetiae", "MK875635.1_Dominikiaceae_Nanoglomus_plukenetiae"),
  DOM_ORI = c("KY555051.1_Dominikiaceae_Orientoglomus_emiratium", "KY555052.1_Dominikiaceae_Orientoglomus_emiratium"),
  DOM_MIC = c("MG710519.1_Dominikiaceae_Microdominikia_litorea", "MG710518.1_Dominikiaceae_Microdominikia_litorea"),
  DOM_MAC = c("HG798897.1_Dominikiaceae_Macrodominikia_compressa", "HG798898.1_Dominikiaceae_Macrodominikia_compressa"),
  DOM_DOM = c("KM056664.1_Dominikiaceae_Dominikia_aurea", "KJ564165.2_Dominikiaceae_Dominikia_minuta"),
  SCL_KAM_OEH = c("MT832183.1_Sclerocystaceae_Oehlia_diaphana", "MT832184.1_Sclerocystaceae_Oehlia_diaphana"),
  SCL_KAM_KAM = c("KJ564133.1_Kamienskiaceae_Kamienskia_bistrata", "KJ564137.1_Kamienskiaceae_Kamienskia_bistrata"),
  SCL_KAM_EPI = c("OQ437315.1_Kamienskiaceae_Epigeocarpum_japonicum", "MW507156.1_Kamienskiaceae_Epigeocarpum_crypticum"),
  SCL_KAM_HAL = c("MH560602.1_Sclerocystaceae_Halonatospora_pansihalos", "MH560604.1_Sclerocystaceae_Halonatospora_pansihalos"),
  SCL_KAM_MIC = c("KX758123.1_Kamienskiaceae_Microkamienskia_divaricata", "KJ564144.1_Kamienskiaceae_Microkamienskia_perpusilla"),
  SCL_KAM_SCL = c("MT832185.1_Sclerocystaceae_Sclerocystis_sinuosa", "MT832186.1_Sclerocystaceae_Sclerocystis_sinuosa"),
  SCL_KAM_SIL = c("KY362438.1_Sclerocystaceae_Silvaspora_neocaledonica", "KY362436.1_Sclerocystaceae_Silvaspora_neocaledonica"),
  SCL_KAM_RHI = c("HG964396.1_Sclerocystaceae_Rhizophagus_melanus", "MN130956.1_Sclerocystaceae_Rhizophagus_maiae"),
  GIG_SCU = c("HQ871519.1_Gigasporaceae_Scutellospora_pernambucana", "OR669037.1_Gigasporaceae_Scutellospora_intraundulata"),
  GIG_BUL = c("KJ944325.1_Gigasporaceae_Bulbospora_minima", "KJ944323.1_Gigasporaceae_Bulbospora_minima"),
  GIG_CET = c("MT832222.1_Gigasporaceae_Cetraspora_pellucida", "OP004059.1_Gigasporaceae_Cetraspora_huaxica"),
  GIG_RAC = c("FR750135.1_Gigasporaceae_Racocetra_weresubiae", "MT967288.1_Gigasporaceae_Racocetra_gregaria"),
  GIG_DEN = c("MT832225.1_Gigasporaceae_Dentiscutata_nigra", "JN971066.1_Gigasporaceae_Dentiscutata_Fuscutata_aurea"),
  GIG_INT = c("JN971072.1_Gigasporaceae_Intraornatospora_intraornata", "JN971073.1_Gigasporaceae_Intraornatospora_intraornata"),
  GIG_PAR = c("JN971081.1_Gigasporaceae_Paradentiscutata_maritima", "JN971070.1_Gigasporaceae_Paradentiscutata_baiana"),
  GIG_GIG = c("OQ680684.1_Gigasporaceae_Gigaspora_siqueirae", "OP205496.1_Gigasporaceae_Gigaspora_polymorphira"),
  PAC_PAC = c("FM876832.1_Pacisporaceae_Pacispora_scintillans", "FM876831.1_Pacisporaceae_Pacispora_scintillans"),
  SAC_SAC = c("KX345943.1_Sacculosporaceae_Sacculospora_felinovii", "KX355820.1_Sacculosporaceae_Sacculospora_baltica"),
  DIV_DES = c("KF154769.1_Diversisporaceae_Desertispora_omaniana", "MG459208.1_Diversisporaceae_Desertispora_omaniana"),
  DIV_PAR = c("FJ461836.1_Diversisporaceae_Paracorymbiglomus_globiferum", "HG532012.1_Diversisporaceae_Paracorymbiglomus_pacificum"),
  DIV_COR = c("KF060296.1_Diversisporaceae_Corymbiglomus_corymbiforme", "KF060295.1_Diversisporaceae_Corymbiglomus_corymbiforme"),
  DIV_RED = c("HG518628.1_Diversisporaceae_Redeckera_megalocarpum", "MT832215.1_Diversisporaceae_Redeckera_megalocarpum"),
  DIV_DIV = c("KJ850201.1_Diversisporaceae_Diversispora_gibbosa", "AY639236.1_Diversisporaceae_Diversispora_celata"),
  ACA_ACA = c("MT832197.1_Acaulosporaceae_Acaulospora_colombiana", "OK356207.1_Acaulosporaceae_Acaulospora_excavata"),
  PER_PER = c("KY630236.1_Pervetustaceae_Pervetustus_simplex", "MT832159.1_Pervetustaceae_Pervetustus_simplex"),
  PAR_INN = c("KY630232.1_Paraglomeraceae_Innospora_majewskii", "JN131593.1_Paraglomeraceae_Innospora_majewskii"),
  PAR_PAR = c("FR750049.1_Paraglomeraceae_Paraglomus_brasilianum", "FR750083.1_Paraglomeraceae_Paraglomus_laccatum")
)

# read, root and preorder the tree once
cat("Reading grafted tree...\n")
tr <- read.tree(TREE)
cat("  total tips:", ape::Ntip(tr), "\n")
stopifnot(OUTGROUP %in% tr$tip.label)
tr <- Preorder(RootTree(tr, OUTGROUP))
anc   <- AllAncestors(parent = tr$edge[,1], child = tr$edge[,2])
labs  <- TipLabels(tr)
tipNo <- setNames(seq_along(labs), labs)   # tip label -> tip index

# helper: ASV tips inside the clade bounded by tipA..tipB
cladeASVs <- function(tipA, tipB) {
  a <- tipNo[[tipA]]; b <- tipNo[[tipB]]
  if (is.null(a) || is.null(b)) { warning("missing boundary tip: ", tipA, " / ", tipB); return(character(0)) }
  node <- MRCA(a, b, anc)
  cl <- extract.clade(tr, node)
  grep("ASV", cl$tip.label, value = TRUE)
}

# AMF clade
cat("Extracting AMF clade...\n")
amf_asvs <- cladeASVs(AMF_START, AMF_STOP)
cat("  AMF ASVs:", length(amf_asvs), "\n")

# families
cat("Assigning families...\n")
asv_family <- character(0)
for (f in names(familyDefs)) {
  hits <- cladeASVs(familyDefs[[f]][1], familyDefs[[f]][2])
  if (length(hits)) asv_family[hits] <- unname(familyName[f])
}

# genera (genus name = 3rd underscore-token of the first boundary tip)
cat("Assigning genera...\n")
asv_genus <- character(0)
for (g in names(genusDefs)) {
  gname <- strsplit(genusDefs[[g]][1], "_")[[1]][3]
  hits  <- cladeASVs(genusDefs[[g]][1], genusDefs[[g]][2])
  if (length(hits)) asv_genus[hits] <- gname
}

# per-ASV table over all query tips
all_asvs <- grep("ASV", tr$tip.label, value = TRUE)
out <- data.frame(
  ASV_id = all_asvs,
  amf    = all_asvs %in% amf_asvs,
  family = unname(asv_family[all_asvs]),
  genus  = unname(asv_genus[all_asvs]),
  stringsAsFactors = FALSE
)
out$family[!out$amf] <- NA   # non-AMF placements carry no AMF family/genus
out$genus[!out$amf]  <- NA

write.table(out, OUTFILE, sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nDONE.\n")
cat("  placed query ASVs:", nrow(out), "\n")
cat("  AMF:", sum(out$amf), " | non-AMF:", sum(!out$amf), "\n")
cat("  family breakdown (AMF only):\n")
print(table(out$family[out$amf], useNA = "ifany"))
cat("  ->", OUTFILE, "\n")
