# Helpers to build a synthetic DEM + camera scene for tests. These are
# test-only utilities for generating a known ground truth; they are not
# part of the package's public API (a real orientation is unknown and
# estimated with resect_camera(), never built with a look-at helper).

synthetic_cross3 <- function(a, b) {
  c(a[2] * b[3] - a[3] * b[2],
    a[3] * b[1] - a[1] * b[3],
    a[1] * b[2] - a[2] * b[1])
}

synthetic_look_at <- function(eye, target, world_up = c(0, 0, 1)) {
  forward <- target - eye
  forward <- forward / sqrt(sum(forward^2))
  right <- synthetic_cross3(forward, world_up)
  right <- right / sqrt(sum(right^2))
  down <- synthetic_cross3(forward, right)
  R <- rbind(right, down, forward)
  if (det(R) < 0) R[1, ] <- -R[1, ]
  R
}

synthetic_add_roll <- function(R, roll) {
  rz <- matrix(c(cos(roll), -sin(roll), 0,
                 sin(roll), cos(roll), 0,
                 0, 0, 1), 3, 3, byrow = TRUE)
  rz %*% R
}

#' Build a reproducible synthetic DEM + camera scene for tests
#' @noRd
build_synthetic_scene <- function() {
  nxy <- 200
  dem <- terra::rast(nrows = nxy, ncols = nxy, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000)
  xy <- terra::xyFromCell(dem, 1:terra::ncell(dem))
  hill <- function(x, y, cx, cy, amp, sigma) amp * exp(-((x - cx)^2 + (y - cy)^2) / (2 * sigma^2))
  elev <- 40 +
    hill(xy[, 1], xy[, 2], 650, 650, 180, 180) +
    hill(xy[, 1], xy[, 2], 400, 750, 60, 90) +
    0.01 * xy[, 2]
  terra::values(dem) <- elev
  names(dem) <- "elevacion"

  img_w <- 4000; img_h <- 3000
  px <- focal_mm_to_px(focal_mm = 35, sensor_width_mm = 23.5, image_width_px = img_w)
  cx0 <- img_w / 2; cy0 <- img_h / 2

  cam_xy <- c(120, 60)
  cam_z <- as.numeric(terra::extract(dem, matrix(cam_xy, 1))[, 1]) + 8
  cam_pos <- c(cam_xy, cam_z)

  target_xy <- c(650, 650)
  target_z <- as.numeric(terra::extract(dem, matrix(target_xy, 1))[, 1]) + 20
  target <- c(target_xy, target_z)

  R_true <- synthetic_look_at(cam_pos, target)
  R_true <- synthetic_add_roll(R_true, roll = 3 * pi / 180)

  list(dem = dem, img_w = img_w, img_h = img_h, fx = px$fx, fy = px$fy,
       cx = cx0, cy = cy0, cam_pos = cam_pos, R_true = R_true)
}
