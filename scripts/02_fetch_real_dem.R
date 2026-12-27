## Descarga un DEM real (AWS Terrain Tiles, via elevatr) alrededor de la
## ubicacion donde se tomo photos/IMG_20261226_174158.jpg (un puente cerca
## de 18 05'40.1"N 102 47'26.8"W, Michoacan), lo reproyecta a UTM 13N
## (coordenadas metricas, como requieren las funciones de monoplotr) y
## reporta la posicion de camara en esas mismas coordenadas para llenar en
## la app Shiny.

library(sf)
library(terra)
library(elevatr)

lat <- 18 + 5 / 60 + 40.1 / 3600
lon <- -(102 + 47 / 60 + 26.8 / 3600)
cat(sprintf("Camara (WGS84): lat=%.6f  lon=%.6f\n", lat, lon))

utm_crs <- "EPSG:32613"   # UTM zone 13N -- cubre esta longitud (ver conversion previa)

## caja de 3x3 km centrada en la camara, para tener terreno de sobra
## alrededor (primer plano del puente y fondo visible en la foto)
buffer_m <- 1500
cam_sf <- sf::st_sfc(sf::st_point(c(lon, lat)), crs = 4326)
cam_utm <- sf::st_transform(cam_sf, utm_crs)
cam_utm_xy <- sf::st_coordinates(cam_utm)[1, ]
cat(sprintf("Camara (UTM 13N): X=%.2f  Y=%.2f\n", cam_utm_xy[1], cam_utm_xy[2]))

bbox_utm <- sf::st_buffer(cam_utm, dist = buffer_m)
bbox_poly <- sf::st_transform(bbox_utm, 4326)

dem_raw <- get_aws_terrain(bbox_poly, z = 14, prj = "EPSG:4326")
dem_utm <- terra::project(dem_raw, utm_crs, method = "bilinear")
dem_utm <- terra::crop(dem_utm, terra::vect(bbox_utm))

cat(sprintf("DEM: %d x %d celdas, resolucion ~%.1f x %.1f m\n",
            terra::ncol(dem_utm), terra::nrow(dem_utm), terra::res(dem_utm)[1], terra::res(dem_utm)[2]))

## El mosaico de AWS Terrain Tiles trae, en algunas zonas (tipicamente el
## cauce de rios/cuerpos de agua), celdas con valores absurdos (aqui,
## ~-4000 m en pleno valle costero) -- un artefacto conocido del dataset
## gratuito, no un error de descarga. Se marcan como NA y se rellenan por
## interpolacion focal desde las celdas vecinas validas.
elev_range_plausible <- c(-50, 1000)
v <- terra::values(dem_utm)
bad <- v < elev_range_plausible[1] | v > elev_range_plausible[2]
cat(sprintf("Celdas con elevacion no plausible (posible artefacto sobre el rio): %d de %d\n",
            sum(bad, na.rm = TRUE), length(v)))
v[bad] <- NA
terra::values(dem_utm) <- v
for (i in 1:3) {
  dem_utm <- terra::focal(dem_utm, w = 9, fun = "mean", na.rm = TRUE, na.policy = "only")
}

ground_z <- as.numeric(terra::extract(dem_utm, matrix(cam_utm_xy, 1))[, 1])
cat(sprintf("Elevacion del DEM en el punto de la camara: %.1f m\n", ground_z))

out_dir <- "data"
dir.create(out_dir, showWarnings = FALSE)
terra::writeRaster(dem_utm, file.path(out_dir, "dem_puente_michoacan.tif"), overwrite = TRUE)
cat(sprintf("\nDEM guardado en %s\n", file.path(out_dir, "dem_puente_michoacan.tif")))

cat("\n--- Para la app Shiny ---\n")
cat(sprintf("X = %.2f\n", cam_utm_xy[1]))
cat(sprintf("Y = %.2f\n", cam_utm_xy[2]))
cat(sprintf("Altura del terreno en ese punto (segun el DEM): %.1f m -- sumale la altura del puente/trípode sobre el nivel del agua o terreno\n", ground_z))
