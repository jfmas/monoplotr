## Validación sintética del nucleo matemático:
##   1) proyección pinhole (colinealidad) foto <- mundo, con pose conocida
##   2) resección espacial: recuperar orientación (omega,phi,kappa) a partir
##      de GCPs, con posición de cámara y focal CONOCIDOS (sin orientación)
##   3) intersección rayo-DEM: para un pixel nuevo, recuperar su coordenada
##      3D sobre el terreno usando la pose estimada en (2)
##
## No usa datos reales todavia -- solo para validar que la matematica converge
## y que los errores de recuperacion son del orden esperado (ruido de pixel).

library(terra)
library(minpack.lm)

set.seed(1)

## ---------------------------------------------------------------------
## 1. Modelo de cámara: rotación y proyección pinhole (convención CV:
##    X derecha, Y abajo, Z adelante; camera_coords = R %*% (P - cam_pos))
## ---------------------------------------------------------------------

Rx <- function(a) matrix(c(1,0,0, 0,cos(a),-sin(a), 0,sin(a),cos(a)), 3, 3, byrow = TRUE)
Ry <- function(a) matrix(c(cos(a),0,sin(a), 0,1,0, -sin(a),0,cos(a)), 3, 3, byrow = TRUE)
Rz <- function(a) matrix(c(cos(a),-sin(a),0, sin(a),cos(a),0, 0,0,1), 3, 3, byrow = TRUE)

rot_mat <- function(omega, phi, kappa) Rx(omega) %*% Ry(phi) %*% Rz(kappa)

## construye una rotación "look-at" (mundo -> cámara) sin pasar por Euler,
## para generar una pose "verdadera" realista (cámara mirando hacia target)
look_at_matrix <- function(eye, target, world_up = c(0, 0, 1)) {
  forward <- target - eye
  forward <- forward / sqrt(sum(forward^2))
  right <- cross3(forward, world_up)
  right <- right / sqrt(sum(right^2))
  down <- cross3(forward, right)
  R <- rbind(right, down, forward)
  if (det(R) < 0) R[1, ] <- -R[1, ]   # asegurar rotación propia (det = 1)
  R
}
cross3 <- function(a, b) c(a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1])

## rota la pose alrededor de su propio eje óptico (simula roll del horizonte)
add_roll <- function(R, roll) Rz(roll) %*% R

project_point <- function(Pw, cam_pos, R, fx, fy, cx, cy) {
  Pc <- R %*% (Pw - cam_pos)
  if (Pc[3] <= 0) return(c(NA_real_, NA_real_))   # detrás de la cámara
  c(cx + fx * Pc[1] / Pc[3], cy + fy * Pc[2] / Pc[3])
}

## ---------------------------------------------------------------------
## 2. DEM sintético (sin CRS real -- coordenadas planas en metros)
## ---------------------------------------------------------------------

nxy <- 200
dem <- rast(nrows = nxy, ncols = nxy, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000)
xy <- xyFromCell(dem, 1:ncell(dem))
hill <- function(x, y, cx, cy, amp, sigma) amp * exp(-((x - cx)^2 + (y - cy)^2) / (2 * sigma^2))
elev <- 40 +
  hill(xy[, 1], xy[, 2], 650, 650, 180, 180) +
  hill(xy[, 1], xy[, 2], 400, 750, 60, 90) +
  0.01 * xy[, 2]                           # ligera pendiente de fondo
values(dem) <- elev
names(dem) <- "elevacion"

## ---------------------------------------------------------------------
## 3. Cámara "real": posición conocida, orientación DESCONOCIDA, focal
##    conocida (cámara ya calibrada -> sin distorsión en esta prueba)
## ---------------------------------------------------------------------

img_w <- 4000; img_h <- 3000
sensor_w_mm <- 23.5; focal_mm <- 35
fx <- fy <- focal_mm / sensor_w_mm * img_w
cx0 <- img_w / 2; cy0 <- img_h / 2

cam_xy <- c(120, 60)
cam_z <- as.numeric(extract(dem, matrix(cam_xy, 1))[, 1]) + 8   # +8 m de trípode/altura de ojo
cam_pos <- c(cam_xy, cam_z)

target_xy <- c(650, 650)
target_z <- as.numeric(extract(dem, matrix(target_xy, 1))[, 1]) + 20
target <- c(target_xy, target_z)

R_true <- look_at_matrix(cam_pos, target)
R_true <- add_roll(R_true, roll = 3 * pi / 180)   # 3 grados de inclinacion lateral

cat(sprintf("Camara: pos=(%.1f,%.1f,%.1f)  focal=%.1fmm -> fx=fy=%.1f px\n",
            cam_pos[1], cam_pos[2], cam_pos[3], focal_mm, fx))

## ---------------------------------------------------------------------
## 4. Generar GCPs sintéticos: puntos sobre el DEM, proyectados con la
##    pose VERDADERA + ruido de click (~0.75 px, tipico de un click manual)
## ---------------------------------------------------------------------

gcp_xy <- expand.grid(x = seq(350, 950, length.out = 4),
                       y = seq(350, 950, length.out = 4))
gcp_xy <- gcp_xy[sample(nrow(gcp_xy)), ][1:10, ]   # 10 puntos repartidos
gcp_z <- as.numeric(extract(dem, as.matrix(gcp_xy))[, 1])
gcp_world <- cbind(gcp_xy, z = gcp_z)

px_noise_sd <- 0.75
obs <- t(apply(gcp_world, 1, function(P) project_point(as.numeric(P), cam_pos, R_true, fx, fy, cx0, cy0)))
visible <- complete.cases(obs) & obs[,1] > 0 & obs[,1] < img_w & obs[,2] > 0 & obs[,2] < img_h
gcp_world <- gcp_world[visible, ]
obs <- obs[visible, , drop = FALSE]
obs_noisy <- obs + matrix(rnorm(length(obs), sd = px_noise_sd), ncol = 2)

cat(sprintf("GCPs utilizables (visibles en el cuadro): %d\n", nrow(gcp_world)))

## ---------------------------------------------------------------------
## 5. Resección: recuperar (omega,phi,kappa) SIN conocer la orientación,
##    a partir de los GCPs. Posición de cámara y focal son conocidos.
## ---------------------------------------------------------------------

residual_fun <- function(par) {
  R <- rot_mat(par[1], par[2], par[3])
  pred <- t(apply(gcp_world, 1, function(P) project_point(as.numeric(P), cam_pos, R, fx, fy, cx0, cy0)))
  as.vector(pred - obs_noisy)
}

fit <- nls.lm(par = c(0, 0, 0), fn = residual_fun,
              control = nls.lm.control(maxiter = 200))

R_hat <- rot_mat(fit$par[1], fit$par[2], fit$par[3])

ang_err_rad <- acos(pmin(1, pmax(-1, (sum(diag(t(R_true) %*% R_hat)) - 1) / 2)))
rmse_px <- sqrt(mean(residual_fun(fit$par)^2))

cat(sprintf("\n--- Resección ---\n"))
cat(sprintf("RMSE de reproyección en GCPs: %.3f px (ruido inyectado: %.2f px)\n", rmse_px, px_noise_sd))
cat(sprintf("Error angular de la rotación recuperada vs verdadera: %.4f grados\n", ang_err_rad * 180 / pi))

## ---------------------------------------------------------------------
## 6. Intersección rayo-DEM: con la pose ESTIMADA, invertir un pixel
##    nuevo (no usado como GCP) y comparar contra su coordenada 3D real
## ---------------------------------------------------------------------

ray_dem_intersect <- function(px, py, cam_pos, R, fx, fy, cx, cy, dem,
                               max_dist = 2000, step = 2) {
  dir_cam <- c((px - cx) / fx, (py - cy) / fy, 1)
  dir_world <- as.numeric(t(R) %*% dir_cam)
  dir_world <- dir_world / sqrt(sum(dir_world^2))

  ts <- seq(0, max_dist, by = step)
  pts <- outer(ts, dir_world) + matrix(cam_pos, length(ts), 3, byrow = TRUE)
  dem_z <- as.numeric(extract(dem, pts[, 1:2])[, 1])
  diff <- pts[, 3] - dem_z   # >0: rayo aun por encima del terreno

  valid <- !is.na(dem_z)
  sign_change <- which(diff[valid][-1] <= 0 & diff[valid][-length(diff[valid])] > 0)
  if (length(sign_change) == 0) return(NULL)

  idx <- which(valid)[sign_change[1]]
  t_lo <- ts[idx]; t_hi <- ts[idx + 1]
  for (k in 1:30) {                      # refinar por bisección
    t_mid <- (t_lo + t_hi) / 2
    p_mid <- cam_pos + t_mid * dir_world
    z_dem_mid <- as.numeric(extract(dem, matrix(p_mid[1:2], 1))[, 1])
    if ((p_mid[3] - z_dem_mid) > 0) t_lo <- t_mid else t_hi <- t_mid
  }
  cam_pos + ((t_lo + t_hi) / 2) * dir_world
}

## Un punto de la superficie del DEM solo es una prueba valida si es
## REALMENTE VISIBLE desde la camara (si no, el rayo intersecta antes,
## en una ladera mas cercana -- eso no es un bug, es oclusion real).
## Se verifica con la propia pose verdadera antes de usar la estimada.
pick_visible_point <- function(candidates_xy) {
  for (i in seq_len(nrow(candidates_xy))) {
    xy <- as.numeric(candidates_xy[i, ])
    z <- as.numeric(extract(dem, matrix(xy, 1))[, 1])
    P <- c(xy, z)
    pix <- project_point(P, cam_pos, R_true, fx, fy, cx0, cy0)
    if (anyNA(pix) || pix[1] < 0 || pix[1] > img_w || pix[2] < 0 || pix[2] > img_h) next
    self_check <- ray_dem_intersect(pix[1], pix[2], cam_pos, R_true, fx, fy, cx0, cy0, dem)
    if (is.null(self_check)) next
    if (sqrt(sum((self_check - P)^2)) < 2 * res(dem)[1]) return(list(P = P, pixel = pix))
  }
  NULL
}

candidates <- rbind(c(500, 500), c(560, 600), c(600, 500), c(450, 600), c(560, 820))
chosen <- pick_visible_point(as.data.frame(candidates))
test_point_true <- chosen$P
test_pixel <- chosen$pixel

recovered <- ray_dem_intersect(test_pixel[1], test_pixel[2], cam_pos, R_hat, fx, fy, cx0, cy0, dem)

cat(sprintf("\n--- Intersección rayo-DEM (pixel no usado en la resección, punto verificado visible) ---\n"))
cat(sprintf("Punto real:      X=%.2f Y=%.2f Z=%.2f\n", test_point_true[1], test_point_true[2], test_point_true[3]))
cat(sprintf("Punto recuperado: X=%.2f Y=%.2f Z=%.2f\n", recovered[1], recovered[2], recovered[3]))
err_horiz <- sqrt(sum((recovered[1:2] - test_point_true[1:2])^2))
err_vert <- abs(recovered[3] - test_point_true[3])
cat(sprintf("Error horizontal: %.2f m   Error vertical: %.2f m   (resolucion DEM: %.1f m/celda)\n",
            err_horiz, err_vert, res(dem)[1]))
