##
# figure for publicaiton 

pacman::p_load(sf, dplyr, tmap,terra, leaflet, tigris)
tmap_mode("view")

# 1. Crop the buffers on the right side, such that buffers don't extend past the SDM area,
# 2. Include a representation of other buffer sizes. Maybe these could just be 
# wider circles of different colors
# 3. Values on the bottom, representing the actual geographic coverage values 
# for different approaches/buffer sizes. I think this point is less crucial, but could be nice.



# use QULO
r1 <- terra::rast("Datasets/QULO/Geographic/QULO_436inds_rast_Carver.tif")
# subset distribution 
r2 <- terra::subst(r1, 0, NA)
## querqus lobata 
p1 <- read.csv("Datasets/QULO/Geographic/QULO_coordinates.csv") |>
  dplyr::filter(!is.na(decimalLongitude))|>
  st_as_sf(coords = c("decimalLongitude", "decimalLatitude"))|>
  terra::vect()|>
  terra::set.crs(terra::crs(r1))
# select 5 random locations for selected points 
selected <- p1[sample(nrow(p1), 5), ]
# standard selection 
selected <- p1[p1$sampleID %in% c("MER8","CR62","ROV4","CTW2","OKG5"),]


# get country data to crop 
states <- tigris::nation() |>
  terra::vect() |> 
  terra::project(terra::crs(r1))


# produce buffer objects 
bufferCrop <- function(p1, dist, crop){
  terra::buffer(p1, dist)|>
    terra::aggregate()|> 
    terra::crop(crop)
}

# crop all points buffer to state 
km5 <- bufferCrop(p1 = p1, dist = 5000, crop = states)
km25 <-  bufferCrop(p1 = p1, dist = 25000, crop = states)
km50 <-  bufferCrop(p1 = p1, dist = 50000, crop = states)
km200 <-  bufferCrop(p1 = p1, dist = 200000, crop = states)
# areas measures 
k50 <- terra::expanse(x = km50, unit = "km")

# crop to selected points to state cropped buffer 
s5 <- bufferCrop(p1 = selected, dist = 5000, crop = km5)
s25 <- bufferCrop(p1 = selected, dist = 25000, crop = km25)
s50 <- bufferCrop(p1 = selected, dist = 50000, crop = km50)
s200 <- bufferCrop(p1 = selected, dist = 200000, crop = km200)

# areas measures 
sr5 <- terra::expanse(x = s5, unit = "km")
sr25 <- terra::expanse(x = s25, unit = "km")
sr50 <- terra::expanse(x = s50, unit = "km")

# initialize map area map 
m <- leaflet() |>
  addTiles() 

# try buffer options first 
addBuffer <- function(map, object, color, fillOpacity = 1){
  map2 <- map |>
    addPolygons(data = object,
                color = color,
                fillColor = color,
                fillOpacity = fillOpacity,
                stroke = FALSE
                )
}
addPoint <- function(map, object, color){

}

# export location for the map elements
outDir <- "Datasets"
if(!dir.exists(outDir)){dir.create(outDir, recursive = TRUE)}

# write the leaflet map as html, and as png when webshot2 is installed
exportMap <- function(map, name){
  html <- file.path(normalizePath(outDir), paste0(name, ".html"))
  htmlwidgets::saveWidget(widget = map, file = html, selfcontained = TRUE)
  if(requireNamespace("webshot2", quietly = TRUE)){
    webshot2::webshot(url = html,
                      file = file.path(outDir, paste0(name, ".png")),
                      vwidth = 1200, vheight = 1400, zoom = 2, delay = 2)
  }
}
# write the spatial objects used in a map as layers of a single geopackage
exportLayers <- function(layers, name){
  gpkg <- file.path(outDir, paste0(name, ".gpkg"))
  for(i in seq_along(layers)){
    terra::writeVector(x = layers[[i]], filename = gpkg, layer = names(layers)[i],
                       overwrite = i == 1, insert = i > 1)
  }
}



mb <- m |> 
  # addBuffer(object = km200, color = "Green")|>
  addBuffer(object = km50, color = "#31a354", fillOpacity = 0.8)
  # addBuffer(object = km25, color = "Green")|>
  # addBuffer(object = km5, color = "Green") |>


# add the selected areas buffers 
mba <- mb |>
  addBuffer(object = s50, color =  "#54278f")|>
  addBuffer(object = s25, color = "#bcbddc")|>
  addBuffer(object = s5, color = "#dadaeb")

bufferMap <- mba |>
  addCircles(data = p1,
             color =  "#253494",
             fillColor = "black",
             opacity =1,
             stroke = 0.5,
             weight = 3)|>
  addCircles(data = selected, color =  "#fe9929")
bufferMap

# write out the total buffer map and its layers
exportMap(map = bufferMap, name = "QULO_totalBuffer")
exportLayers(layers = list(allPoints = p1, selectedPoints = selected,
                           all50km = km50,
                           selected5km = s5, selected25km = s25, selected50km = s50),
             name = "QULO_totalBuffer")



# SDM method  -------------------------------------------------------------
## crop buffers to the sdm 
poly1 <- as.polygons(r1, aggregate=TRUE, values=TRUE, na.rm=TRUE)
poly2 <- poly1[poly1$Threshold == 1, ]

# crop all points buffer to sdm  
r5 <- bufferCrop(p1 = p1, dist = 5000, crop = poly2)
r25 <-  bufferCrop(p1 = p1, dist = 25000, crop = poly2)
r50 <-  bufferCrop(p1 = p1, dist = 50000, crop = poly2)
r200 <-  bufferCrop(p1 = p1, dist = 200000, crop = poly2)

# areas measures 
a50 <- terra::expanse(x = r50, unit = "km")


# crop to selected points to state cropped buffer 
sr5 <- bufferCrop(p1 = selected, dist = 5000, crop = r5)
sr25 <- bufferCrop(p1 = selected, dist = 25000, crop = r25)
sr50 <- bufferCrop(p1 = selected, dist = 50000, crop = r50)
sr200 <- bufferCrop(p1 = selected, dist = 200000, crop = r200)
# areas measures 
ar5 <- terra::expanse(x = sr5, unit = "km")
ar25 <- terra::expanse(x = sr25, unit = "km")
ar50 <- terra::expanse(x = sr50, unit = "km")



mb <- m |> 
  addPolygons(data = r50,
              color = "#31a354",
              stroke = FALSE,
              fillOpacity = 0.8
  )
  # addBuffer(object = km200, color = "Green")|>
  # addBuffer(object = r50, color = "Green")
# addBuffer(object = km25, color = "Green")|>
# addBuffer(object = km5, color = "Green") |>


# add the selected areas buffers 
mba<- mb |>
  addBuffer(object = sr50, color = "#54278f")|>
  addBuffer(object = sr25, color = "#bcbddc")|>
  addBuffer(object = sr5, color = "#dadaeb")

sdmMap <- mba |>
  addCircles(data = p1,
             color =  "#253494",
             fillColor = "black",
             opacity = 1,
             stroke = 0.5,
             weight = 3)|>
  addCircles(data = selected, color =  "#fe9929")
sdmMap

# write out the sdm map and its layers
exportMap(map = sdmMap, name = "QULO_sdm")
exportLayers(layers = list(allPoints = p1, selectedPoints = selected,
                           sdm = poly2, all50km = r50,
                           selected5km = sr5, selected25km = sr25, selected50km = sr50),
             name = "QULO_sdm")

### todo 
# both buffer and the sdm map 
# all points 
## sample are bold 
## others are light 
## match color scheme 








