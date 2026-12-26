test_that("resect_camera recovers a known orientation from noisy GCPs", {
  set.seed(1)
  s <- build_synthetic_scene()

  gcp_xy <- expand.grid(x = seq(350, 950, length.out = 4),
                         y = seq(350, 950, length.out = 4))
  gcp_xy <- gcp_xy[sample(nrow(gcp_xy)), ][1:10, ]
  gcp_z <- as.numeric(terra::extract(s$dem, as.matrix(gcp_xy))[, 1])
  gcp_world <- cbind(gcp_xy, z = gcp_z)

  obs <- world_to_pixel(as.matrix(gcp_world), s$cam_pos, s$R_true, s$fx, s$fy, s$cx, s$cy)
  visible <- stats::complete.cases(obs) &
    obs[, 1] > 0 & obs[, 1] < s$img_w & obs[, 2] > 0 & obs[, 2] < s$img_h
  gcp_world <- as.matrix(gcp_world[visible, ])
  obs <- obs[visible, , drop = FALSE]

  expect_gte(nrow(gcp_world), 5)

  px_noise_sd <- 0.75
  obs_noisy <- obs + matrix(rnorm(length(obs), sd = px_noise_sd), ncol = 2)

  fit <- resect_camera(gcp_world, obs_noisy, s$cam_pos, s$fx, s$fy, s$cx, s$cy)

  ang_err_deg <- acos(pmin(1, pmax(-1,
    (sum(diag(t(s$R_true) %*% fit$R)) - 1) / 2))) * 180 / pi

  expect_lt(fit$rmse, 2 * px_noise_sd)
  expect_lt(ang_err_deg, 0.1)
})

test_that("resect_camera errors informatively on mismatched inputs", {
  expect_error(
    resect_camera(matrix(1:6, ncol = 3), matrix(1:2, ncol = 2),
                   cam_pos = c(0, 0, 0), fx = 1000, cx = 0, cy = 0)
  )
})
