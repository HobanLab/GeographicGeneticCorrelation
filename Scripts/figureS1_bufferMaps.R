# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# %%% FIGURE S1: SDM AND TOTAL BUFFER APPROACHES, Q. LOBATA DATASET %%%
# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# Static, two panel version of the leaflet maps built in generateFigures.R (SDM approach on the
# left, Total buffer approach on the right). Reads the layers that script exports
# (Datasets/QULO_sdm.gpkg and Datasets/QULO_totalBuffer.gpkg), so run generateFigures.R first if
# the points, selected samples or buffer sizes change. Symbology matches the leaflet maps.

pacman::p_load(sf, dplyr, ggplot2, tidyterra, maptiles, patchwork)

# INPUTS ----
# Read every layer of a geopackage into a named list, in the Web Mercator CRS of the basemap tiles
readLayers <- function(gpkg){
  layers <- sf::st_layers(gpkg)$name
  lapply(setNames(layers, layers), function(l){
    sf::st_read(gpkg, layer = l, quiet = TRUE) |> sf::st_transform(3857)
  })
}
sdm <- readLayers("Datasets/QULO_sdm.gpkg")
buff <- readLayers("Datasets/QULO_totalBuffer.gpkg")

# SYMBOLOGY ----
# Polygon layers, in drawing order (the names are the geopackage layer names)
polyLabels <- c(all50km = "All samples, 50 km buffer",
                selected50km = "Selected samples, 50 km buffer",
                selected25km = "Selected samples, 25 km buffer",
                selected5km = "Selected samples, 5 km buffer")
# Selected sample buffers go from dark (5 km) to light (50 km) purple
polyColors <- setNames(c(scales::alpha("#31a354", 0.8), "#bcbddc", "#807dba", "#3f007d"),
                       polyLabels)
# Orange markers stand out against the purple buffers; selected samples in yellow to separate them
pointColors <- c("All samples" = "#fe9929", "Selected samples" = "#ffff33")
pointSizes <- c("All samples" = 0.5, "Selected samples" = 1.4)

# BASEMAP ----
# Both panels share the extent of the larger (Total buffer) area, padded by 4 percent
bb <- sf::st_bbox(buff$all50km)
pad <- 0.04 * c(bb["xmax"] - bb["xmin"], bb["ymax"] - bb["ymin"])
bb[c("xmin", "xmax")] <- bb[c("xmin", "xmax")] + c(-1, 1) * pad[1]
bb[c("ymin", "ymax")] <- bb[c("ymin", "ymax")] + c(-1, 1) * pad[2]
# Esri shaded relief: terrain with no place names, so the buffers read clearly
provider <- "Esri.WorldShadedRelief"
tiles <- maptiles::get_tiles(x = sf::st_as_sfc(bb), provider = provider, zoom = 7, crop = TRUE)

# PLOTTING ----
# Build one panel. showSitePoints = FALSE drops the markers of the selected samples (and of any
# other sample inside their 5 km buffers), so that the 5 km buffers are not covered.
panelMap <- function(layers, title, showSitePoints = TRUE){
  polys <- lapply(names(polyLabels), function(l){
    sf::st_sf(layer = unname(polyLabels[l]), geometry = sf::st_geometry(layers[[l]]))
  }) |>
    dplyr::bind_rows() |>
    dplyr::mutate(layer = factor(layer, levels = polyLabels))
  allPoints <- layers$allPoints |> dplyr::mutate(layer = "All samples")
  selPoints <- layers$selectedPoints |> dplyr::mutate(layer = "Selected samples")
  if(!showSitePoints){
    # the Total buffer version of the 5 km buffers, so the same samples are dropped in both panels
    inSite <- lengths(sf::st_intersects(allPoints, buff$selected5km)) > 0
    allPoints <- allPoints[!inSite, ]
    selPoints <- selPoints[0, ]
  }
  points <- dplyr::bind_rows(allPoints, selPoints) |>
    dplyr::mutate(layer = factor(layer, levels = names(pointColors)))

  ggplot() +
    tidyterra::geom_spatraster_rgb(data = tiles, maxcell = Inf) +
    geom_sf(data = polys, aes(fill = layer), color = NA) +
    geom_sf(data = points, aes(color = layer, size = layer), key_glyph = "point") +
    scale_fill_manual(values = polyColors, name = NULL, drop = FALSE) +
    scale_color_manual(values = pointColors, name = NULL, drop = !showSitePoints) +
    scale_size_manual(values = pointSizes, name = NULL, drop = !showSitePoints) +
    guides(fill = guide_legend(order = 1, nrow = 2),
           color = guide_legend(order = 2, nrow = 2, override.aes = list(size = 2)),
           size = "none") +
    coord_sf(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")],
             expand = FALSE, crs = 3857) +
    scale_x_continuous(breaks = seq(-124, -118, 2)) +
    scale_y_continuous(breaks = seq(34, 40, 2)) +
    labs(title = title) +
    theme_bw(base_size = 9) +
    theme(panel.grid = element_blank(),
          axis.title = element_blank(),
          axis.text = element_text(color = "grey40", size = 6.5),
          axis.ticks = element_line(color = "grey40", linewidth = 0.25),
          plot.title = element_text(face = "bold", size = 10),
          legend.key.size = unit(0.35, "cm"))
}

# Combine the two panels: SDM on the left, Total buffer on the right, shared legend below
buildFigure <- function(showSitePoints = TRUE){
  panelMap(sdm, "SDM approach", showSitePoints) +
    panelMap(buff, "Total buffer approach", showSitePoints) +
    patchwork::plot_layout(guides = "collect", axes = "collect") +
    patchwork::plot_annotation(tag_levels = "A", caption = maptiles::get_credit(provider),
                               theme = theme(plot.caption = element_text(size = 5.5,
                                                                         color = "grey40"))) &
    theme(legend.position = "bottom", legend.box = "horizontal",
          legend.margin = margin(0, 8, 0, 8), plot.tag = element_text(face = "bold", size = 10))
}

# Write images to disc: with the sample markers at the selected sites, and without
figWidth <- 7.5; figHeight <- 6.6; figDpi <- 600
ggsave("Datasets/figureS1/figureS1_QULO_bufferMaps.png",
       buildFigure(showSitePoints = TRUE),
       width = figWidth, height = figHeight, dpi = figDpi, bg = "white")
ggsave("Datasets/figureS1/figureS1_QULO_bufferMaps_noSitePoints.png",
       buildFigure(showSitePoints = FALSE),
       width = figWidth, height = figHeight, dpi = figDpi, bg = "white")
