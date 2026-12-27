test_that("dem_horizon returns a plausible 360-degree profile", {
  s <- build_synthetic_scene()
  hp <- dem_horizon(s$cam_pos, s$dem, azimuth_step_deg = 2)

  expect_s3_class(hp, "data.frame")
  expect_equal(nrow(hp), 180)
  expect_true(mean(!is.na(hp$elevation_deg)) > 0.5)
})

test_that("horizon_elevation_at interpolates and wraps across the 0/360 boundary", {
  s <- build_synthetic_scene()
  hp <- dem_horizon(s$cam_pos, s$dem, azimuth_step_deg = 2)

  v <- horizon_elevation_at(hp, c(0, 358, 360, -2))
  expect_length(v, 4)
  expect_equal(v[3], v[1])   # 360 wraps to exactly the 0 deg grid point
  expect_equal(v[4], v[2])   # -2 wraps to exactly the 358 deg grid point
})

test_that("resect_camera recovers orientation from skyline points alone", {
  s <- build_synthetic_scene()
  hp <- dem_horizon(s$cam_pos, s$dem, azimuth_step_deg = 1)

  # Sample azimuths from within the camera's own (narrow) field of view --
  # a single photo only ever shows a slice of the 360-degree horizon.
  center_az <- .dir_to_az_elev(s$R_true[3, ])["azimuth_deg"]
  half_fov_deg <- atan2(s$cx, s$fx) * 180 / pi
  azimuths <- center_az + seq(-0.7, 0.7, length.out = 9) * half_fov_deg
  elevs <- horizon_elevation_at(hp, azimuths)
  keep <- !is.na(elevs)
  azimuths <- azimuths[keep]; elevs <- elevs[keep]

  pix <- t(mapply(function(az, el) {
    dir_world <- .az_elev_to_dir(az, el)
    cam_coords <- as.numeric(s$R_true %*% dir_world)
    if (cam_coords[3] <= 0) return(c(NA, NA))
    c(s$cx + s$fx * cam_coords[1] / cam_coords[3], s$cy + s$fy * cam_coords[2] / cam_coords[3])
  }, azimuths, elevs))

  visible <- stats::complete.cases(pix) & pix[, 1] > 0 & pix[, 1] < s$img_w & pix[, 2] > 0 & pix[, 2] < s$img_h
  pix <- pix[visible, , drop = FALSE]
  expect_gte(nrow(pix), 3)

  # Skyline-only resection has a narrow basin of attraction (a few degrees)
  # around the true orientation -- unlike GCPs, which anchor absolute
  # position and converge fine from a blind grid search. A rough heading
  # hint (here deliberately off by 15/5 degrees, like a real compass
  # reading would be) is what makes this practical; see resect_camera()'s
  # docs for init_heading_deg.
  true_dir <- .dir_to_az_elev(s$R_true[3, ])
  fit <- resect_camera(cam_pos = s$cam_pos, fx = s$fx, fy = s$fy, cx = s$cx, cy = s$cy,
                        skyline_pixel = pix, horizon_profile = hp,
                        init_heading_deg = true_dir["azimuth_deg"] + 15,
                        init_tilt_deg = true_dir["elevation_deg"] + 5)

  expect_null(fit$residuals)
  expect_equal(nrow(fit$skyline_residuals), nrow(pix))

  ang_err_deg <- acos(pmin(1, pmax(-1, (sum(diag(t(s$R_true) %*% fit$R)) - 1) / 2))) * 180 / pi
  expect_lt(ang_err_deg, 1)
})

test_that("resect_camera combines GCP and skyline residuals in one fit", {
  s <- build_synthetic_scene()
  hp <- dem_horizon(s$cam_pos, s$dem, azimuth_step_deg = 1)

  gcp_xy <- matrix(c(450, 400, 700, 450, 600, 750), ncol = 2, byrow = TRUE)
  gcp_z <- as.numeric(terra::extract(s$dem, gcp_xy)[, 1])
  gcp_world <- cbind(gcp_xy, z = gcp_z)
  gcp_pixel <- world_to_pixel(gcp_world, s$cam_pos, s$R_true, s$fx, s$fy, s$cx, s$cy)

  center_az <- .dir_to_az_elev(s$R_true[3, ])["azimuth_deg"]
  half_fov_deg <- atan2(s$cx, s$fx) * 180 / pi
  azimuths <- center_az + seq(-0.7, 0.7, length.out = 9) * half_fov_deg
  elevs <- horizon_elevation_at(hp, azimuths)
  keep <- !is.na(elevs)
  sky_pixel <- t(mapply(function(az, el) {
    dir_world <- .az_elev_to_dir(az, el)
    cam_coords <- as.numeric(s$R_true %*% dir_world)
    if (cam_coords[3] <= 0) return(c(NA, NA))
    c(s$cx + s$fx * cam_coords[1] / cam_coords[3], s$cy + s$fy * cam_coords[2] / cam_coords[3])
  }, azimuths[keep], elevs[keep]))
  visible <- stats::complete.cases(sky_pixel) & sky_pixel[, 1] > 0 & sky_pixel[, 1] < s$img_w &
    sky_pixel[, 2] > 0 & sky_pixel[, 2] < s$img_h
  sky_pixel <- sky_pixel[visible, , drop = FALSE]

  fit <- resect_camera(gcp_world, gcp_pixel, s$cam_pos, s$fx, s$fy, s$cx, s$cy,
                        skyline_pixel = sky_pixel, horizon_profile = hp)

  expect_equal(nrow(fit$residuals), nrow(gcp_world))
  expect_equal(nrow(fit$skyline_residuals), nrow(sky_pixel))
  expect_lt(fit$rmse, 1)
})
