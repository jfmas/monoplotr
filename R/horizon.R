## Internal direction <-> azimuth/elevation helpers shared by dem_horizon()
## and resect_camera()'s skyline residual. Azimuth convention: 0 deg = +Y,
## 90 deg = +X (compass-style, clockwise), matching a typical projected
## CRS where Y is "north". Elevation: angle above the horizontal plane.

.dir_to_az_elev <- function(dir_world) {
  az <- atan2(dir_world[1], dir_world[2]) * 180 / pi
  az <- az %% 360
  elev <- atan2(dir_world[3], sqrt(dir_world[1]^2 + dir_world[2]^2)) * 180 / pi
  c(azimuth_deg = az, elevation_deg = elev)
}

.az_elev_to_dir <- function(azimuth_deg, elevation_deg) {
  az <- azimuth_deg * pi / 180
  el <- elevation_deg * pi / 180
  horiz <- cos(el)
  c(horiz * sin(az), horiz * cos(az), sin(el))
}

#' Compute the terrain horizon (skyline) profile seen from a point
#'
#' For a set of azimuth directions around `cam_pos`, finds the maximum
#' elevation angle to visible terrain in the DEM -- i.e. the angular
#' profile of the skyline as it would appear in a full 360-degree
#' panorama from that point. Used by [resect_camera()] to orient a
#' photograph from its skyline instead of (or in addition to) ground
#' control points, which is especially useful when precise point
#' correspondences are hard to pick (e.g. no usable orthophoto) but the
#' scene has a clear ridge line against the sky.
#'
#' @param cam_pos Numeric vector of length 3: camera position.
#' @param dem A `terra::SpatRaster` with the elevation of the study area.
#' @param azimuth_step_deg Spacing, in degrees, between sampled azimuths.
#'   Defaults to `1`. Finer steps are slower but resolve sharp skyline
#'   features more precisely.
#' @param max_dist Maximum distance (in the DEM's units) to search along
#'   each azimuth. Defaults to 1.2x the DEM's own diagonal, i.e. far
#'   enough to reach the horizon from anywhere inside it.
#' @param step Step size (in the DEM's units) for the search along each
#'   azimuth. Defaults to the DEM's cell size.
#'
#' @return A data frame with columns `azimuth_deg` (0-360) and
#'   `elevation_deg` (the skyline's angle above the horizontal at that
#'   azimuth; `NA` where no terrain was found, e.g. a direction that
#'   immediately leaves the DEM).
#' @export
#'
#' @examples
#' # see scripts/ for a full worked example with a synthetic DEM
dem_horizon <- function(cam_pos, dem, azimuth_step_deg = 1, max_dist = NULL, step = NULL) {
  if (is.null(max_dist)) {
    e <- terra::ext(dem)
    max_dist <- 1.2 * sqrt((e[2] - e[1])^2 + (e[4] - e[3])^2)
  }
  if (is.null(step)) step <- max(terra::res(dem)[1], 1)

  az_deg <- seq(0, 360 - azimuth_step_deg, by = azimuth_step_deg)
  az_rad <- az_deg * pi / 180
  dir_x <- sin(az_rad)
  dir_y <- cos(az_rad)

  max_elev <- rep(-Inf, length(az_deg))
  for (t in seq(step, max_dist, by = step)) {
    pts <- cbind(cam_pos[1] + t * dir_x, cam_pos[2] + t * dir_y)
    z <- as.numeric(terra::extract(dem, pts)[, 1])
    valid <- which(!is.na(z))
    if (length(valid) == 0) next
    elev_angle <- atan2(z[valid] - cam_pos[3], t) * 180 / pi
    max_elev[valid] <- pmax(max_elev[valid], elev_angle)
  }
  max_elev[!is.finite(max_elev)] <- NA_real_

  data.frame(azimuth_deg = az_deg, elevation_deg = max_elev)
}

#' Look up the horizon's elevation angle at a given azimuth
#'
#' Linearly interpolates a horizon profile from [dem_horizon()] at
#' arbitrary azimuths, wrapping correctly around the 0/360 degree
#' boundary.
#'
#' @param horizon_profile A data frame as returned by [dem_horizon()].
#' @param azimuth_deg Numeric vector of azimuths (degrees; any value, will
#'   be wrapped into `[0, 360)`).
#'
#' @return A numeric vector of interpolated elevation angles (degrees),
#'   the same length as `azimuth_deg`.
#' @export
horizon_elevation_at <- function(horizon_profile, azimuth_deg) {
  hp <- horizon_profile[stats::complete.cases(horizon_profile), ]
  az_wrapped <- azimuth_deg %% 360
  extended <- rbind(hp, data.frame(azimuth_deg = hp$azimuth_deg[1] + 360,
                                    elevation_deg = hp$elevation_deg[1]))
  stats::approx(extended$azimuth_deg, extended$elevation_deg, xout = az_wrapped, rule = 2)$y
}
