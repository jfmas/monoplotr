#' Intersect a camera ray with a digital elevation model
#'
#' Given a pixel in a photograph and a known camera pose and intrinsics,
#' casts the corresponding 3D ray from the camera through that pixel and
#' finds where it first crosses the terrain surface described by `dem`.
#' This is the core "monoplotting" step: it inverts [world_to_pixel()] by
#' using the DEM to resolve the otherwise-missing depth of the pixel.
#'
#' The ray is sampled at increments of `step` out to `max_dist`, looking
#' for the first point where the ray height drops to or below the DEM
#' elevation (i.e. it is not above the ground anymore); that bracket is
#' then refined by bisection. A point on the DEM is only recoverable this
#' way if it is actually visible from `cam_pos` along a clear line of
#' sight -- if the true point of interest lies behind a closer ridge, the
#' function (correctly) returns the closer, visible intersection instead.
#' Consider checking visibility with [terra::viewshed()] beforehand when
#' picking ground control points or points of interest.
#'
#' @param px,py Pixel coordinates (x, y) of the point to geolocate.
#' @param cam_pos Numeric vector of length 3: known camera position.
#' @param R 3x3 world-to-camera rotation matrix, e.g. the `R` component
#'   returned by [resect_camera()].
#' @param fx,fy Focal length in pixels.
#' @param cx,cy Principal point in pixels.
#' @param dem A `terra::SpatRaster` with the elevation of the study area,
#'   in the same coordinate system/units as `cam_pos`.
#' @param max_dist Maximum distance (in the DEM's units) to search along
#'   the ray before giving up. Defaults to `2000`.
#' @param step Step size (in the DEM's units) for the initial coarse
#'   search along the ray. Should be smaller than the smallest terrain
#'   feature you need to resolve; a step much smaller than the DEM cell
#'   size brings little extra precision. Defaults to `2`. The bracket
#'   found at this resolution is then refined by 30 bisection iterations,
#'   which is already far below typical DEM vertical precision.
#'
#' @return A numeric vector of length 3 (X, Y, Z) with the world
#'   coordinates of the first intersection, or `NULL` if the ray does not
#'   cross the DEM within `max_dist` (e.g. it points at the sky).
#' @export
#'
#' @examples
#' # see scripts/00_synthetic_validation.R for a full worked example
ray_dem_intersect <- function(px, py, cam_pos, R, fx, fy = fx, cx, cy, dem,
                               max_dist = 2000, step = 2) {
  dir_cam <- c((px - cx) / fx, (py - cy) / fy, 1)
  dir_world <- as.numeric(t(R) %*% dir_cam)
  dir_world <- dir_world / sqrt(sum(dir_world^2))

  ts <- seq(0, max_dist, by = step)
  pts <- outer(ts, dir_world) + matrix(cam_pos, length(ts), 3, byrow = TRUE)
  dem_z <- terra::extract(dem, pts[, 1:2, drop = FALSE])[, 1]
  above <- pts[, 3] - dem_z   # > 0: ray still above the terrain

  valid <- !is.na(dem_z)
  n_valid <- which(valid)
  crossing <- which(above[n_valid][-1] <= 0 & above[n_valid][-length(n_valid)] > 0)
  if (length(crossing) == 0) return(NULL)

  idx <- n_valid[crossing[1]]
  t_lo <- ts[idx]
  t_hi <- ts[idx + 1]
  for (k in 1:30) {
    t_mid <- (t_lo + t_hi) / 2
    p_mid <- cam_pos + t_mid * dir_world
    z_dem_mid <- terra::extract(dem, matrix(p_mid[1:2], 1))[, 1]
    if ((p_mid[3] - z_dem_mid) > 0) t_lo <- t_mid else t_hi <- t_mid
  }
  cam_pos + ((t_lo + t_hi) / 2) * dir_world
}
