test_that("render_synthetic_view places a known world feature where world_to_pixel predicts", {
  s <- build_synthetic_scene()

  feature_xy <- c(500, 500)   # known visible from cam_pos, see test-raydem.R

  ortho_nxy <- 200
  ortho <- terra::rast(nrows = ortho_nxy, ncols = ortho_nxy, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000, nlyrs = 3)
  oxy <- terra::xyFromCell(ortho, 1:terra::ncell(ortho))
  is_feature <- sqrt((oxy[, 1] - feature_xy[1])^2 + (oxy[, 2] - feature_xy[2])^2) < 20
  col <- matrix(c(34, 139, 34), terra::ncell(ortho), 3, byrow = TRUE)
  col[is_feature, ] <- matrix(c(255, 0, 0), sum(is_feature), 3, byrow = TRUE)
  terra::values(ortho) <- col

  scale <- 0.02
  width <- round(s$img_w * scale)
  height <- round(s$img_h * scale)

  view <- render_synthetic_view(s$cam_pos, s$R_true, s$fx * scale, s$fy * scale,
                                 s$cx * scale, s$cy * scale, width, height, s$dem, ortho,
                                 max_dist = 1500, step = 4)

  expect_s4_class(view, "SpatRaster")
  expect_equal(c(terra::ncol(view), terra::nrow(view)), c(width, height))

  feature_z <- as.numeric(terra::extract(s$dem, matrix(feature_xy, 1))[, 1])
  expected_pixel <- world_to_pixel(c(feature_xy, feature_z), s$cam_pos, s$R_true,
                                    s$fx * scale, s$fy * scale, s$cx * scale, s$cy * scale)

  arr <- terra::as.array(view)   # [row, col, band], row 1 = top = py = 0
  is_red <- arr[, , 1] > 150 & arr[, , 2] < 100
  expect_true(any(is_red))
  red_cells <- which(is_red, arr.ind = TRUE)
  red_px <- mean(red_cells[, "col"]) - 0.5
  red_py <- mean(red_cells[, "row"]) - 0.5

  expect_lt(abs(red_px - expected_pixel[1]), 3)
  expect_lt(abs(red_py - expected_pixel[2]), 3)
})

test_that("render_synthetic_view falls back to sky_color when a ray never meets the terrain", {
  s <- build_synthetic_scene()
  ortho <- s$dem   # single-band stand-in; just needs to exist for sampling
  sky <- c(10, 20, 30)

  # a pixel near the very top of the frame points well above the horizon
  view <- render_synthetic_view(s$cam_pos, s$R_true, s$fx * 0.02, s$fy * 0.02,
                                 s$cx * 0.02, s$cy * 0.02, width = 20, height = 15,
                                 dem = s$dem, ortho = ortho, max_dist = 1500, step = 4,
                                 sky_color = sky)
  arr <- terra::as.array(view)
  top_row <- arr[1, , ]
  expect_true(any(apply(top_row, 1, function(px) all(px == sky))))
})
