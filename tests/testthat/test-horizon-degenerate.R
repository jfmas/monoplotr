test_that("skyline residual penalizes a degenerate (empty-curve) rotation instead of reporting 0", {
  s <- build_synthetic_scene()
  sky_pixel <- matrix(c(200, 1500, 1000, 1400, 2000, 1550, 3000, 1650, 3800, 1700), ncol = 2, byrow = TRUE)

  # Force predicted_skyline_curve() to come back (almost) empty, regardless
  # of R, by giving it a horizon profile with no usable elevations -- this
  # is the exact code path that used to silently return a zero residual
  # (a fake "perfect fit") instead of a real penalty. Found by testing on
  # a real photo: a blind search converged to a camera "facing straight
  # down" with a reported reprojection RMSE of 0 px.
  degenerate_hp <- data.frame(azimuth_deg = c(0, 180), elevation_deg = c(NA_real_, NA_real_))
  R <- camera_rotation(0, 0, 0)

  resid <- monoplotr:::.skyline_residual(sky_pixel, R, s$fx, s$fy, s$cx, s$cy, degenerate_hp)
  expect_true(all(is.finite(resid[, "y"])))
  expect_true(all(abs(resid[, "y"]) > 100))   # a real penalty, not a fake-perfect 0
})
