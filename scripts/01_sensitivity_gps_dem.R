## Sensibilidad del pipeline (resect_camera + ray_dem_intersect) a dos
## fuentes de error que SI son realistas en campo (a diferencia del
## ruido de clic, que ya se valido en 00_synthetic_validation.R):
##
##   1) Error de GPS en la posicion de camara (se asume conocida pero en
##      realidad el GPS del celular/dron/receptor tiene un error).
##   2) Calidad del DEM: resolucion (celda) y error vertical (ruido).
##
## Para cada combinacion se usa UN solo DEM "producto" (degradado una vez
## a partir de un DEM "verdad" fino), y se repite el experimento con
## varios sorteos de error de GPS + ruido de clic, para separar el sesgo
## sistematico del ruido aleatorio.

library(terra)
library(minpack.lm)

devtools::load_all(quiet = TRUE)

set.seed(42)

## ---------------------------------------------------------------------
## DEM "verdad" (fino) y escena de camara, igual que en la validacion
## sintetica original
## ---------------------------------------------------------------------

nxy <- 500   # ~2 m/celda sobre 1000x1000 m
dem_true <- rast(nrows = nxy, ncols = nxy, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000)
xy <- xyFromCell(dem_true, 1:ncell(dem_true))
hill <- function(x, y, cx, cy, amp, sigma) amp * exp(-((x - cx)^2 + (y - cy)^2) / (2 * sigma^2))
elev <- 40 +
  hill(xy[, 1], xy[, 2], 650, 650, 180, 180) +
  hill(xy[, 1], xy[, 2], 400, 750, 60, 90) +
  0.01 * xy[, 2]
values(dem_true) <- elev
names(dem_true) <- "elevacion"

img_w <- 4000; img_h <- 3000
px_int <- focal_mm_to_px(focal_mm = 35, sensor_width_mm = 23.5, image_width_px = img_w)
fx <- px_int$fx; fy <- px_int$fy
cx0 <- img_w / 2; cy0 <- img_h / 2

cam_xy <- c(120, 60)
cam_z_true <- as.numeric(extract(dem_true, matrix(cam_xy, 1))[, 1]) + 8
cam_true <- c(cam_xy, cam_z_true)

target_xy <- c(650, 650)
target_z <- as.numeric(extract(dem_true, matrix(target_xy, 1))[, 1]) + 20
R_true <- {
  forward <- c(target_xy, target_z) - cam_true
  forward <- forward / sqrt(sum(forward^2))
  up <- c(0, 0, 1)
  right <- c(forward[2]*up[3]-forward[3]*up[2], forward[3]*up[1]-forward[1]*up[3], forward[1]*up[2]-forward[2]*up[1])
  right <- right / sqrt(sum(right^2))
  down <- c(forward[2]*right[3]-forward[3]*right[2], forward[3]*right[1]-forward[1]*right[3], forward[1]*right[2]-forward[2]*right[1])
  rbind(right, down, forward)
}

## GCPs fijos (ubicacion XY), repartidos y con variacion de profundidad
gcp_xy <- as.matrix(expand.grid(x = seq(350, 950, length.out = 4),
                                 y = seq(350, 950, length.out = 4))[c(1,3,6,8,9,11,14,16), ])

## Punto de prueba (verificado visible por construccion: ladera cercana,
## delante de la cresta, igual criterio que en 00_synthetic_validation.R)
test_xy <- c(500, 500)
test_z_true <- as.numeric(extract(dem_true, matrix(test_xy, 1))[, 1])
test_point_true <- c(test_xy, test_z_true)
test_pixel_true <- world_to_pixel(test_point_true, cam_true, R_true, fx, fy, cx0, cy0)

## ---------------------------------------------------------------------
## Escenarios
## ---------------------------------------------------------------------

gps_error_levels <- c(0, 1, 5, 15)   # m (RTK, GPS bueno, celular tipico, GPS pobre)
dem_levels <- list(
  fino   = list(fact = 1,  vert_noise_sd = 0),
  medio  = list(fact = 5,  vert_noise_sd = 1),
  grueso = list(fact = 15, vert_noise_sd = 5)
)
n_reps <- 30
px_noise_sd <- 0.75

build_product_dem <- function(fact, vert_noise_sd) {
  d <- if (fact > 1) aggregate(dem_true, fact = fact, fun = mean) else dem_true
  if (vert_noise_sd > 0) values(d) <- values(d) + rnorm(ncell(d), 0, vert_noise_sd)
  d
}

results <- list()
k <- 1
for (dem_name in names(dem_levels)) {
  dl <- dem_levels[[dem_name]]
  dem_prod <- build_product_dem(dl$fact, dl$vert_noise_sd)
  gcp_z_prod <- as.numeric(extract(dem_prod, gcp_xy)[, 1])
  gcp_world_prod <- cbind(gcp_xy, z = gcp_z_prod)

  gcp_z_true <- as.numeric(extract(dem_true, gcp_xy)[, 1])
  obs_true <- world_to_pixel(cbind(gcp_xy, z = gcp_z_true), cam_true, R_true, fx, fy, cx0, cy0)

  for (gps_sd in gps_error_levels) {
    for (rep in seq_len(n_reps)) {
      cam_used <- cam_true + if (gps_sd > 0) rnorm(3, 0, gps_sd) else c(0, 0, 0)
      obs_noisy <- obs_true + matrix(rnorm(length(obs_true), sd = px_noise_sd), ncol = 2)

      fit <- tryCatch(
        resect_camera(gcp_world_prod, obs_noisy, cam_used, fx, fy, cx0, cy0),
        error = function(e) NULL
      )
      if (is.null(fit)) next

      recovered <- ray_dem_intersect(test_pixel_true[1], test_pixel_true[2], cam_used, fit$R,
                                      fx, fy, cx0, cy0, dem_prod)
      if (is.null(recovered)) next

      horiz_err <- sqrt(sum((recovered[1:2] - test_point_true[1:2])^2))
      vert_err <- recovered[3] - test_point_true[3]

      results[[k]] <- data.frame(dem = dem_name, gps_sd = gps_sd, rep = rep,
                                  rmse_px = fit$rmse, horiz_err = horiz_err, vert_err = vert_err)
      k <- k + 1
    }
  }
}

res <- do.call(rbind, results)
res$dem <- factor(res$dem, levels = names(dem_levels))

summary_tab <- aggregate(cbind(horiz_err, vert_err, rmse_px) ~ dem + gps_sd, data = res,
                          FUN = function(x) c(mean = mean(x), sd = sd(x)))
summary_tab <- do.call(data.frame, summary_tab)
names(summary_tab) <- gsub("\\.1$", "_sd", gsub("\\.mean$", "_mean", names(summary_tab)))
print(summary_tab, row.names = FALSE)

saveRDS(res, "scripts/sensitivity_results.rds")

## ---------------------------------------------------------------------
## Grafico
## ---------------------------------------------------------------------

png("scripts/sensitivity_plot.png", width = 1000, height = 500, res = 120)
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
cols <- c(fino = "#1b9e77", medio = "#d95f02", grueso = "#7570b3")

plot(NULL, xlim = range(gps_error_levels), ylim = c(0, max(summary_tab$horiz_err_mean) * 1.2),
     xlab = "Error de GPS (m, sd)", ylab = "Error horizontal (m)", main = "Error horizontal recuperado")
for (d in names(dem_levels)) {
  sub <- summary_tab[summary_tab$dem == d, ]
  sub <- sub[order(sub$gps_sd), ]
  lines(sub$gps_sd, sub$horiz_err_mean, col = cols[d], lwd = 2, type = "b", pch = 19)
}
legend("topleft", legend = names(dem_levels), col = cols, lwd = 2, pch = 19, title = "DEM", bty = "n")

plot(NULL, xlim = range(gps_error_levels), ylim = range(summary_tab$vert_err_mean) * 1.3,
     xlab = "Error de GPS (m, sd)", ylab = "Sesgo vertical (m)", main = "Sesgo vertical recuperado")
abline(h = 0, lty = 2, col = "grey60")
for (d in names(dem_levels)) {
  sub <- summary_tab[summary_tab$dem == d, ]
  sub <- sub[order(sub$gps_sd), ]
  lines(sub$gps_sd, sub$vert_err_mean, col = cols[d], lwd = 2, type = "b", pch = 19)
}
legend("topleft", legend = names(dem_levels), col = cols, lwd = 2, pch = 19, title = "DEM", bty = "n")
dev.off()

cat("\nGrafico guardado en scripts/sensitivity_plot.png\n")
