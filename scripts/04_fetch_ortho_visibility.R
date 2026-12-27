## Re-descarga la ortofoto del puente usando visibility_extent() en vez de
## un buffer fijo arbitrario: el area de descarga es justo lo que la
## camara puede ver (mas un margen), ni mas ni menos.

library(terra)
library(maptiles)

devtools::load_all(quiet = TRUE)

dem <- rast("data/dem_inegi_puente_michoacan.tif")
cam_xy <- c(733796.28, 2002038.05)
ground_z <- as.numeric(extract(dem, matrix(cam_xy, 1))[, 1])
cam_pos <- c(cam_xy, ground_z + 1.5)

v <- visibility_extent(cam_pos, dem, buffer = 200)
cat(sprintf("Extent visible (+200m): xmin=%.0f xmax=%.0f ymin=%.0f ymax=%.0f\n",
            v$ext[1], v$ext[2], v$ext[3], v$ext[4]))

dem_crop <- crop(dem, v$ext)
ortho <- get_tiles(dem_crop, provider = "Esri.WorldImagery", zoom = 17,
                    crop = TRUE, project = TRUE, verbose = TRUE)
print(ortho)

writeRaster(ortho, "data/ortho_puente_michoacan.tif", overwrite = TRUE)
cat("ortofoto guardada en data/ortho_puente_michoacan.tif\n")

png("/tmp/ortho_visibility_check.png", width = 900, height = 900)
terra::plotRGB(ortho)
terra::plot(v$polygon, border = "red", lwd = 2, add = TRUE)
graphics::points(cam_pos[1], cam_pos[2], col = "yellow", pch = 17, cex = 2)
dev.off()
