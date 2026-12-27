#' Render a synthetic view of a DEM + orthophoto from a camera pose
#'
#' The visual-QC counterpart to [ray_dem_intersect()]: instead of inverting
#' one clicked pixel into a world point, it casts a ray through *every*
#' pixel of an output image, finds where each ray meets the terrain, and
#' paints that pixel with the color sampled from `ortho` (a satellite
#' image, orthophoto, or any georeferenced color raster) at that world
#' point. The result is what the camera *should* see if the estimated pose
#' is correct -- put it side by side with the real photograph (or blend
#' the two) and a good pose will have matching skylines, ridgelines and
#' field boundaries.
#'
#' All rays are marched together (vectorized over pixels), so this is much
#' faster than calling [ray_dem_intersect()] once per pixel, but it also
#' trades precision for speed: the terrain crossing is located by linear
#' interpolation between the last two marching steps rather than by
#' bisection, which is appropriate for a picture but not for picking
#' precise ground control points.
#'
#' @param cam_pos Numeric vector of length 3: camera position.
#' @param R 3x3 world-to-camera rotation matrix, e.g. from
#'   [resect_camera()] or [camera_rotation()].
#' @param fx,fy Focal length in pixels.
#' @param cx,cy Principal point in pixels.
#' @param width,height Size, in pixels, of the rendered image. Larger
#'   images are slower: cost scales with `width * height`.
#' @param dem A `terra::SpatRaster` with the elevation of the study area.
#' @param ortho A `terra::SpatRaster` (one band or three RGB bands) with
#'   the color to sample at each terrain hit, e.g. a satellite image or
#'   scanned map, in the same coordinate system as `dem`.
#' @param max_dist Maximum distance (in the DEM's units) to search along
#'   each ray. Defaults to `2000`.
#' @param step Step size (in the DEM's units) for the ray march. Defaults
#'   to `5`; a finer step is slower but follows sharp terrain features
#'   (ridgelines) more faithfully.
#' @param sky_color RGB color (0-255) used for pixels whose ray never
#'   meets the terrain within `max_dist` (i.e. they point at the sky).
#'   Defaults to a light blue, `c(135, 206, 235)`.
#'
#' @return A 3-layer `terra::SpatRaster`, `width` x `height`, with RGB
#'   values in `0-255`, in the same pixel convention as a photograph read
#'   with `terra::rast()` (so it can be compared with
#'   `terra::plotRGB()` next to the real photo).
#' @export
render_synthetic_view <- function(cam_pos, R, fx, fy = fx, cx, cy,
                                   width, height, dem, ortho,
                                   max_dist = 2000, step = 5,
                                   sky_color = c(135, 206, 235)) {
  grid <- expand.grid(px = seq_len(width) - 0.5, py = seq_len(height) - 0.5)
  dir_cam <- cbind((grid$px - cx) / fx, (grid$py - cy) / fy, 1)
  dir_world <- dir_cam %*% R
  dir_world <- dir_world / sqrt(rowSums(dir_world^2))

  n <- nrow(grid)
  hit_xyz <- matrix(NA_real_, n, 3)
  active <- rep(TRUE, n)
  t_prev <- rep(0, n)
  above_prev <- rep(TRUE, n)

  t <- 0
  while (t < max_dist && any(active)) {
    t <- t + step
    idx <- which(active)
    pts_xy <- matrix(cam_pos[1:2], length(idx), 2, byrow = TRUE) + t * dir_world[idx, 1:2, drop = FALSE]
    pts_z <- cam_pos[3] + t * dir_world[idx, 3]
    dem_z <- as.numeric(terra::extract(dem, pts_xy)[, 1])

    above <- pts_z > dem_z
    above[is.na(above)] <- TRUE   # outside the DEM: keep marching, no hit yet
    crossed <- which(above_prev[idx] & !above)
    if (length(crossed) > 0) {
      ci <- idx[crossed]
      above_val_hi <- pts_z[crossed] - dem_z[crossed]            # <= 0, current step
      above_val_lo <- {                                          # previous step's margin
        pts_xy_prev <- matrix(cam_pos[1:2], length(ci), 2, byrow = TRUE) + t_prev[ci] * dir_world[ci, 1:2, drop = FALSE]
        pts_z_prev <- cam_pos[3] + t_prev[ci] * dir_world[ci, 3]
        dem_z_prev <- as.numeric(terra::extract(dem, pts_xy_prev)[, 1])
        pts_z_prev - dem_z_prev
      }
      frac <- above_val_lo / (above_val_lo - above_val_hi)
      frac[!is.finite(frac)] <- 1
      t_hit <- t_prev[ci] + frac * (t - t_prev[ci])
      hit_xyz[ci, ] <- matrix(cam_pos, length(ci), 3, byrow = TRUE) + t_hit * dir_world[ci, , drop = FALSE]
      active[ci] <- FALSE
    }
    above_prev[idx] <- above
    t_prev[idx] <- t
  }

  resolved <- which(!is.na(hit_xyz[, 1]))
  col <- matrix(rep(sky_color, each = n), n, 3)
  if (length(resolved) > 0) {
    sampled <- as.matrix(terra::extract(ortho, hit_xyz[resolved, 1:2, drop = FALSE]))
    if (ncol(sampled) == 1) sampled <- sampled[, c(1, 1, 1), drop = FALSE]
    no_color <- !stats::complete.cases(sampled)   # terrain hit, but outside the ortho's own extent
    if (any(no_color)) sampled[no_color, ] <- matrix(sky_color, sum(no_color), 3, byrow = TRUE)
    col[resolved, ] <- sampled
  }

  out <- terra::rast(nrows = height, ncols = width, xmin = 0, xmax = width, ymin = 0, ymax = height, nlyrs = 3)
  terra::values(out) <- col
  names(out) <- c("red", "green", "blue")
  out
}
