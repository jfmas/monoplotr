#' Launch the interactive ground control point (GCP) selector app
#'
#' Opens a Shiny app with two linked panels: the oblique photograph (click
#' to mark a pixel) and the DEM (click to mark the matching world point,
#' with elevation sampled automatically). Pending pixel/world picks are
#' combined into GCP rows; the camera orientation is re-estimated with
#' [resect_camera()] every time the GCP table changes, so the reprojection
#' RMSE and per-point residuals update live as points are added or removed.
#'
#' Once at least 3 GCPs are present, switching the app's click mode to
#' "Ubicar un punto nuevo" lets you click anywhere else on the photo and
#' see the corresponding world coordinates, computed with
#' [ray_dem_intersect()] using the currently estimated pose.
#'
#' Requires the `shiny` and `DT` packages, which are not hard dependencies
#' of monoplotr.
#'
#' @param ... Additional arguments passed on to [shiny::runApp()] (e.g.
#'   `launch.browser`, `port`).
#'
#' @return Does not return; runs the Shiny app until stopped.
#' @export
run_gcp_app <- function(...) {
  if (!requireNamespace("shiny", quietly = TRUE) || !requireNamespace("DT", quietly = TRUE)) {
    stop("Packages 'shiny' and 'DT' are required to run this app. ",
         "Install them with install.packages(c('shiny', 'DT')).", call. = FALSE)
  }
  app_dir <- system.file("shiny", "gcp_selector", package = "monoplotr")
  shiny::runApp(app_dir, ...)
}
