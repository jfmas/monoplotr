#' Find the area actually visible from a camera position
#'
#' Runs a DEM viewshed from `cam_pos` and summarizes the visible area as a
#' bounding box and an exact polygon footprint. Meant to answer "how far
#' does the view reach, and in what directions" *before* you go fetch an
#' orthophoto/satellite image to use as a GCP-picking basemap or for
#' [render_synthetic_view()] -- downloading a fixed-radius square around
#' the camera is wasteful in open terrain (the view can reach much
#' farther) and insufficient in some directions when a nearby ridge blocks
#' most of it but a gap lets the view extend far beyond a naive radius.
#'
#' Note that the search is only ever limited by `dem`'s own extent --
#' `terra::viewshed()` has no separate search-radius argument -- so a
#' tighter `dem` (e.g. cropped to a plausible radius beforehand) is the
#' only way to cap how far this looks.
#'
#' @param cam_pos Numeric vector of length 3: camera position.
#' @param dem A `terra::SpatRaster` with the elevation of the study area.
#' @param buffer Extra margin (in the DEM's units) added around the
#'   visible area's bounding box, e.g. to leave room for GCPs just past
#'   the computed limit. Defaults to `0`.
#'
#' @return A list with components:
#'   \item{ext}{A `terra::SpatExtent` bounding box of the visible area
#'     (plus `buffer`), directly usable as a download/crop extent.}
#'   \item{polygon}{A `terra::SpatVector` polygon with the exact visible
#'     footprint (no buffer applied), for precise clipping or plotting.}
#'   \item{max_dist_m}{The farthest distance, in the DEM's units, at
#'     which any cell was found visible.}
#'   \item{viewshed}{The underlying binary visibility `terra::SpatRaster`
#'     from `terra::viewshed()` (1 = visible, 0 = not), for reuse (e.g.
#'     the app's existing viewshed overlay) without recomputing it.}
#' @export
#'
#' @examples
#' # see scripts/ for a full worked example with a synthetic DEM
visibility_extent <- function(cam_pos, dem, buffer = 0) {
  loc <- matrix(cam_pos[1:2], 1)
  obs_h <- cam_pos[3] - as.numeric(terra::extract(dem, loc)[, 1])
  vs <- terra::viewshed(dem, loc, observer = obs_h)   # binary: terra only offers yes/no, sea, land

  visible <- vs
  visible[visible == 0] <- NA
  n_visible <- as.numeric(terra::global(visible, "sum", na.rm = TRUE)[1, 1])
  if (is.na(n_visible) || n_visible == 0) {
    return(list(ext = NULL, polygon = NULL, max_dist_m = 0, viewshed = vs))
  }

  cells <- which(!is.na(terra::values(visible)))
  xy <- terra::xyFromCell(visible, cells)
  max_dist_m <- max(sqrt((xy[, 1] - cam_pos[1])^2 + (xy[, 2] - cam_pos[2])^2))

  trimmed <- terra::trim(visible)
  e <- terra::ext(trimmed)
  if (buffer > 0) e <- e + buffer

  polygon <- terra::as.polygons(visible, dissolve = TRUE)

  list(ext = e, polygon = polygon, max_dist_m = max_dist_m, viewshed = vs)
}
