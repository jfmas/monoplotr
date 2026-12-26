test_that("ray_dem_intersect recovers a known, visible point exactly (true pose)", {
  s <- build_synthetic_scene()

  xy <- c(500, 500)
  z <- as.numeric(terra::extract(s$dem, matrix(xy, 1))[, 1])
  truth <- c(xy, z)
  pixel <- world_to_pixel(truth, s$cam_pos, s$R_true, s$fx, s$fy, s$cx, s$cy)

  recovered <- ray_dem_intersect(pixel[1], pixel[2], s$cam_pos, s$R_true,
                                  s$fx, s$fy, s$cx, s$cy, s$dem)

  expect_false(is.null(recovered))
  expect_lt(sqrt(sum((recovered[1:2] - truth[1:2])^2)), 1)   # metres, << DEM cell size
  expect_lt(abs(recovered[3] - truth[3]), 1)
})

test_that("ray_dem_intersect returns the nearer, visible crossing when the true point is occluded", {
  s <- build_synthetic_scene()

  # a point on the far side of the ridge from the camera's point of view
  xy <- c(560, 820)
  z <- as.numeric(terra::extract(s$dem, matrix(xy, 1))[, 1])
  occluded_point <- c(xy, z)
  pixel <- world_to_pixel(occluded_point, s$cam_pos, s$R_true, s$fx, s$fy, s$cx, s$cy)

  recovered <- ray_dem_intersect(pixel[1], pixel[2], s$cam_pos, s$R_true,
                                  s$fx, s$fy, s$cx, s$cy, s$dem)

  expect_false(is.null(recovered))
  # the recovered point must NOT be the occluded point: it has to be closer
  # to the camera along the ray than the (invisible) point behind the ridge
  dist_to_cam <- function(p) sqrt(sum((p - s$cam_pos)^2))
  expect_lt(dist_to_cam(recovered), dist_to_cam(occluded_point))
})

test_that("ray_dem_intersect returns NULL for a ray pointing above the terrain", {
  s <- build_synthetic_scene()

  sky_pixel <- c(s$cx, s$cy - 0.49 * s$img_h)  # near the top of the frame
  recovered <- ray_dem_intersect(sky_pixel[1], sky_pixel[2], s$cam_pos, s$R_true,
                                  s$fx, s$fy, s$cx, s$cy, s$dem, max_dist = 2000)

  expect_true(is.null(recovered))
})
