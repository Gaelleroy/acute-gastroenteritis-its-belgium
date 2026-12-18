# 05b_maps.R
#
# Choropleth and LISA cluster maps of provincial statistics.
#
# ===================================================================
# Shapefile source
# ===================================================================
#
# Belgian province geometry comes from `rnaturalearth::ne_states`
# which ships 11 province polygons (10 regular + Brussels) with no
# download step. Returned in WGS84 lon/lat; for a small country like
# Belgium the visual distortion is negligible, so we do not project.
#
# Province-name harmonisation. The data in this repo uses Dutch /
# French short names (West-Vlaanderen, Brabant-Wallon, Liege, ...).
# Natural Earth uses English (West Flanders, Walloon Brabant, ...).
# We do the mapping explicitly below. If the naming shifts in a
# future natural earth release, the lookup is the single point of
# maintenance.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# Canonical lookup between our panel's province names and the
# English natural-earth name. We also list a couple of common
# alternates for defensive matching.
# `province`   matches the panel's province column exactly (no
#              hyphens for the Dutch names; see data/synthetic/
#              panel_long.csv).
# `ne_name`    is the Natural Earth English name as of 2026.
# `ne_alt{1,2}` are resilient fallbacks across future NE releases
#              and alternative spellings.
PROVINCE_NAME_LOOKUP <- tibble::tibble(
  province = c("WestVlaanderen", "OostVlaanderen", "Antwerpen",
               "VlaamsBrabant", "Limburg", "Brussels",
               "BrabantWallon", "Hainaut", "Namur", "Liege",
               "Luxembourg"),
  ne_name  = c("West Flanders", "East Flanders", "Antwerp",
               "Flemish Brabant", "Limburg", "Brussels Capital",
               "Walloon Brabant", "Hainaut", "Namur", "Liège",
               "Luxembourg"),
  ne_alt1  = c("West-Vlaanderen", "Oost-Vlaanderen", "Antwerpen",
               "Vlaams Brabant", "Limburg (BE)",
               "Brussels Capital Region",
               "Brabant Wallon", "Hainaut", "Namur", "Liege",
               "Luxembourg (BE)"),
  ne_alt2  = c("West-Vlaanderen", "Oost-Vlaanderen", "Antwerpen",
               "Vlaams-Brabant", "Limburg", "Brussels",
               "Brabant-Wallon", "Hainaut", "Namur", "Liege",
               "Luxembourg")
)

# Load and harmonise Belgian province geometry.
# Returns an sf with columns: province (canonical), geometry.
load_belgium_provinces <- function() {
  if (!requireNamespace("rnaturalearth", quietly = TRUE) ||
      !requireNamespace("sf", quietly = TRUE)) {
    stop("Install rnaturalearth, rnaturalearthdata, and sf to render maps.")
  }

  be <- rnaturalearth::ne_states(country = "Belgium",
                                 returnclass = "sf")

  # Pick whichever name column is present. ne_states has evolved
  # across versions; `name` is typically there.
  name_col <- intersect(c("name_en", "name", "gn_name", "woe_name"),
                        names(be))[1]
  if (is.na(name_col)) {
    stop("No recognisable name column in ne_states output. ",
         "Available columns: ", paste(names(be), collapse = ", "))
  }
  be$ne_name_raw <- be[[name_col]]

  # Match to canonical name by trying primary then alternate labels.
  ne_to_canonical <- c(
    setNames(PROVINCE_NAME_LOOKUP$province, PROVINCE_NAME_LOOKUP$ne_name),
    setNames(PROVINCE_NAME_LOOKUP$province, PROVINCE_NAME_LOOKUP$ne_alt1),
    setNames(PROVINCE_NAME_LOOKUP$province, PROVINCE_NAME_LOOKUP$ne_alt2)
  )
  be$province <- ne_to_canonical[be$ne_name_raw]

  unmatched <- be$ne_name_raw[is.na(be$province)]
  if (length(unmatched) > 0) {
    warning("Unmatched province names from natural earth: ",
            paste(unique(unmatched), collapse = ", "),
            ". Edit PROVINCE_NAME_LOOKUP in R/05b_maps.R.")
  }

  be[!is.na(be$province), c("province", "geometry")]
}

# Join a per-province statistic (e.g. an SIR table or LISA output)
# onto the province sf.
join_province_stat <- function(province_sf, stat_tbl,
                               province_col = "province") {
  stat_tbl[[province_col]] <- as.character(stat_tbl[[province_col]])
  dplyr::left_join(province_sf, stat_tbl, by = province_col)
}

# Choropleth of a continuous statistic (e.g. SIR).
# `fill_col` is the name of the column to map onto fill.
plot_choropleth <- function(province_sf, fill_col = "estimate",
                            title = NULL, subtitle = NULL,
                            legend = "SIR") {
  ggplot2::ggplot(province_sf) +
    ggplot2::geom_sf(ggplot2::aes(fill = .data[[fill_col]]),
                     colour = "grey30", linewidth = 0.2) +
    ggplot2::scale_fill_gradient2(
      midpoint = 1,
      low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
      name = legend
    ) +
    ggplot2::labs(title = title, subtitle = subtitle) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(legend.position = "right",
                   plot.title = ggplot2::element_text(hjust = 0.5),
                   plot.subtitle = ggplot2::element_text(hjust = 0.5))
}

# LISA cluster map: one discrete colour per cluster category.
plot_lisa_map <- function(province_sf, cluster_col = "cluster",
                          title = NULL, subtitle = NULL) {
  cluster_colours <- c(
    "high-high" = "#B2182B",
    "low-low"   = "#2166AC",
    "high-low"  = "#F4A582",
    "low-high"  = "#92C5DE",
    "ns"        = "grey85"
  )
  ggplot2::ggplot(province_sf) +
    ggplot2::geom_sf(ggplot2::aes(fill = .data[[cluster_col]]),
                     colour = "grey30", linewidth = 0.2) +
    ggplot2::scale_fill_manual(values = cluster_colours,
                               name = "LISA cluster") +
    ggplot2::labs(title = title, subtitle = subtitle) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(legend.position = "right",
                   plot.title = ggplot2::element_text(hjust = 0.5),
                   plot.subtitle = ggplot2::element_text(hjust = 0.5))
}
