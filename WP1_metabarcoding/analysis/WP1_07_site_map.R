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
# SCRIPT 7: MAP OF THE SAMPLING SITES
#
# Description:
#   Supplementary Fig. 11. Sampling sites on Lord Howe Island over the mapped
#   surface geology. Each point is the mean coordinate of the samples of one
#   palm group at one site (23 species-site combinations and the hybrid
#   trees); where two groups were sampled at one site the points are offset by
#   about 50 m so that both show.
#
#   Surface geology: NSW Seamless Geology (Geological Survey of New South
#   Wales, CC BY), read from its web feature service. The igneous rock units
#   (layer rock_units_cip) are drawn as volcanic; sedimentary units
#   (rock_units_csp) are drawn as calcarenite where the unit name or
#   description names calcarenite or eolianite (Neds Beach and Searles Point
#   Formations), and as other sediments otherwise. The geology layers extend
#   over the lagoon and the sediments overlie the basalt, so the units are
#   clipped to the coastline and the sediments are drawn on top.
#   Coastline: GADM 4.1 (https://gadm.org), downloaded with geodata.
#
#   Needs an internet connection. Also writes, for each site and group, the
#   mapped unit at its mean coordinate (sites_vs_geology.csv).
#
#   Software: R 4.4.2 (sf, terra, geodata, ggplot2, ggrepel).
#
# Input files required:
#   - data/metadata_with_latlong_clean.tsv
#
# Output:
#   - results/hypotheses_LSUgated/FigS11_sites_geology.pdf
#   - results/hypotheses_LSUgated/sites_vs_geology.csv
################################################################################

# Run from the project folder: setwd("path/to/Howea_AMF/WP1_metabarcoding")
suppressPackageStartupMessages({library(sf); library(ggplot2); library(ggrepel)})
sf_use_s2(FALSE)
META    <- "data/metadata_with_latlong_clean.tsv"
OUT_DIR <- "results/hypotheses_LSUgated"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
WFS     <- "https://gs-seamless.geoscience.nsw.gov.au/geoserver/ows"
bb      <- c(159.030, -31.605, 159.125, -31.495)          # xmin, ymin, xmax, ymax

# ==============================================================================
# 1. Geology and coastline
# ==============================================================================
get_layer <- function(l) {
  u <- paste0(WFS, "?service=WFS&version=2.0.0&request=GetFeature&typeNames=", l,
              "&bbox=", paste(bb, collapse = ","), ",EPSG:4326&outputFormat=application/json")
  suppressWarnings(st_make_valid(st_transform(st_read(u, quiet = TRUE), 4326)))
}
ign <- get_layer("geology:rock_units_cip")      # igneous: the basalts
sed <- get_layer("geology:rock_units_csp")      # sedimentary: calcarenite, sand, alluvium
ign$class <- "Volcanic (basalt)"
txt <- paste(sed$unit_name, sed$descriptn, sed$dominant_lithology, sed$all_stratigraphy)
sed$class <- ifelse(grepl("calcarenite|eolianite|aeolianite|Neds Beach|Searles Point", txt, ignore.case = TRUE),
                    "Calcarenite", "Other sediments")
geo <- rbind(ign[, c("unit_name", "class")], sed[, c("unit_name", "class")])

aus  <- geodata::gadm("AUS", level = 0, path = tempdir())
land <- st_make_valid(st_transform(st_as_sf(terra::crop(aus, terra::ext(bb[1], bb[3], bb[2], bb[4]))), 4326))
geo_land <- suppressWarnings(suppressMessages(st_intersection(geo, st_geometry(land))))
geo_land <- geo_land[st_geometry_type(geo_land) %in% c("POLYGON", "MULTIPOLYGON"), ]

cat("\nsedimentary units and the class each was given\n")
t1 <- unique(st_drop_geometry(sed)[, c("unit_name", "dominant_lithology", "class")])
print(t1[order(t1$class, t1$unit_name), ], row.names = FALSE)

# ==============================================================================
# 2. Sites: mean coordinate per site and group
# ==============================================================================
md <- read.delim(META, stringsAsFactors = FALSE)
md <- md[md$group %in% c("Hb-vol", "Hf-vol", "Hf-cal", "hybrid"), ]
s  <- aggregate(cbind(lat, long) ~ site + group, data = md, FUN = mean)
s$site <- gsub("_", " ", s$site)
grp_levels <- c("Hb-vol", "Hf-vol", "Hf-cal", "hybrid")
s$group <- factor(s$group, grp_levels)

# mapped unit at each mean coordinate (sediments take priority over the basalt beneath)
pts <- st_as_sf(s, coords = c("long", "lat"), crs = 4326, remove = FALSE)
hit <- function(layer) { i <- suppressMessages(st_intersects(pts, layer)); sapply(i, function(k) if (length(k)) k[1] else NA) }
hs <- hit(sed); hi <- hit(ign)
s$mapped_class <- ifelse(!is.na(hs), sed$class[hs], ifelse(!is.na(hi), "Volcanic (basalt)", "outside mapped units"))
s$mapped_unit  <- ifelse(!is.na(hs), sed$unit_name[hs], ifelse(!is.na(hi), ign$unit_name[hi], NA))
write.csv(s[order(s$group, s$site), c("site", "group", "lat", "long", "mapped_class", "mapped_unit")],
          file.path(OUT_DIR, "sites_vs_geology.csv"), row.names = FALSE)

# ==============================================================================
# 3. Map (Supplementary Fig. 11)
# ==============================================================================
s$x <- s$long + c("Hb-vol" = -0.0006, "Hf-vol" = 0.0006, "Hf-cal" = 0.0006, "hybrid" = 0)[as.character(s$group)]
s$y <- s$lat                                      # shared sites offset about 50 m
lab <- aggregate(cbind(x, y) ~ site, data = s, FUN = mean)

draw_fill <- c("Volcanic (basalt)" = "#dfe9da", "Other sediments" = "grey90", "Calcarenite" = "#f0e7bf")  # drawing order
geo_fill  <- draw_fill[c("Volcanic (basalt)", "Calcarenite", "Other sediments")]                           # legend order
grp_fill <- c("Hb-vol" = "#2f6fb3", "Hf-vol" = "#82a877", "Hf-cal" = "#c8b661", "hybrid" = "#8a63a8")
grp_lab  <- c(expression(italic("H. belmoreana") ~ "(volcanic)"),
              expression(italic("H. forsteriana") ~ "(volcanic)"),
              expression(italic("H. forsteriana") ~ "(calcarenite)"),
              "Hybrids")

# scale bar (2 km) and north arrow, bottom right
km_lon <- 1 / (111.32 * cos(-31.59 * pi / 180))  # degrees of longitude per km at this latitude
sb_x <- 159.095; sb_y <- -31.598; sb_len <- 2 * km_lon
na_x <- 159.118; na_y <- -31.585

p <- ggplot() +
  lapply(names(draw_fill), function(k)
    geom_sf(data = geo_land[geo_land$class == k, ], fill = draw_fill[[k]], colour = NA)) +
  geom_sf(data = land, fill = NA, colour = "grey35", linewidth = 0.4) +
  geom_point(data = data.frame(k = factor(names(geo_fill), names(geo_fill)), x = NA_real_, y = NA_real_),
             aes(x, y, colour = k), shape = 15, size = 5, na.rm = TRUE) +
  scale_colour_manual(values = geo_fill, name = "Surface geology", drop = FALSE) +
  geom_point(data = s, aes(x, y, fill = group), shape = 21, size = 3.2, colour = "black", stroke = 0.35) +
  geom_text_repel(data = lab, aes(x, y, label = site), size = 2.8, colour = "grey15",
                  min.segment.length = 0, segment.size = 0.2, segment.colour = "grey50",
                  box.padding = 0.5, max.overlaps = Inf, seed = 1) +
  annotate("segment", x = sb_x, xend = sb_x + sb_len, y = sb_y, yend = sb_y, colour = "black", linewidth = 0.8) +
  annotate("segment", x = c(sb_x, sb_x + sb_len), xend = c(sb_x, sb_x + sb_len),
           y = sb_y - 0.0007, yend = sb_y + 0.0007, colour = "black", linewidth = 0.8) +
  annotate("text", x = sb_x + sb_len / 2, y = sb_y + 0.0022, label = "2 km", size = 3) +
  annotate("segment", x = na_x, xend = na_x, y = na_y, yend = na_y + 0.008, colour = "black", linewidth = 0.6,
           arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  annotate("text", x = na_x, y = na_y + 0.0105, label = "N", size = 3.4) +
  scale_fill_manual(values = grp_fill, breaks = grp_levels, labels = grp_lab, name = "Palms") +
  guides(fill = guide_legend(order = 1, override.aes = list(size = 3.5)), colour = guide_legend(order = 2)) +
  coord_sf(xlim = bb[c(1, 3)], ylim = bb[c(2, 4)], expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), legend.position = "right", legend.text.align = 0,
        axis.text = element_text(colour = "grey30", size = 7))
ggsave(file.path(OUT_DIR, "FigS11_sites_geology.pdf"), p, width = 8.5, height = 8)
cat("\nwrote", file.path(OUT_DIR, "FigS11_sites_geology.pdf"), "and sites_vs_geology.csv\n")
