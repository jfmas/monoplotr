test_that("visibility_extent returns a sensible bounding box and footprint", {
  s <- build_synthetic_scene()
  v <- visibility_extent(s$cam_pos, s$dem)

  expect_s4_class(v$ext, "SpatExtent")
  expect_s4_class(v$polygon, "SpatVector")
  expect_gt(v$max_dist_m, 0)

  # a point already confirmed visible from this camera (see test-raydem.R)
  # must fall inside both the bounding box and the exact polygon
  pt <- c(500, 500)
  expect_true(pt[1] >= v$ext[1] && pt[1] <= v$ext[2] && pt[2] >= v$ext[3] && pt[2] <= v$ext[4])
  pt_vect <- terra::vect(matrix(pt, 1), crs = "")
  expect_true(terra::is.related(pt_vect, v$polygon, "intersects"))
})

test_that("visibility_extent's buffer only grows the bounding box, not the polygon", {
  s <- build_synthetic_scene()
  v0 <- visibility_extent(s$cam_pos, s$dem, buffer = 0)
  v50 <- visibility_extent(s$cam_pos, s$dem, buffer = 50)

  expect_equal(as.vector(v50$ext), as.vector(v0$ext) + c(-50, 50, -50, 50))
  expect_equal(suppressWarnings(terra::expanse(v50$polygon)),
               suppressWarnings(terra::expanse(v0$polygon)))
})
