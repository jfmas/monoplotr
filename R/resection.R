#' Estimate camera orientation from ground control points and/or a skyline
#'
#' Recovers the unknown orientation of a camera given a known camera
#' position and known intrinsics (focal length, principal point), using
#' one or both of two independent sources of constraint:
#'
#' - **Ground control points (GCPs)**: pixel coordinates in the photograph
#'   paired with their known world coordinates (e.g. picked on a
#'   georeferenced image/DEM). This is the inverse of [world_to_pixel()]:
#'   it finds the rotation that minimizes the GCPs' reprojection error.
#' - **Skyline (horizon)**: pixel coordinates picked along the visible
#'   ridge line against the sky, matched against a terrain horizon
#'   profile from [dem_horizon()] computed at the (known) camera position.
#'   Useful when the scene has a clear skyline but few or no precise point
#'   correspondences are available (e.g. no usable orthophoto).
#'
#' Supplying both at once combines their residuals (all in pixel units)
#' into a single fit, which can stabilize the result when neither source
#' alone has quite enough well-distributed points.
#'
#' At least 3 points in total (GCPs plus skyline points) are required; in
#' practice more, spread across the frame/across depth (for GCPs) or
#' across azimuth (for skyline points), are recommended for a stable and
#' well-conditioned fit.
#'
#' @param gcp_world An n x 3 matrix/data frame of GCP world coordinates
#'   (X, Y, Z). `NULL` (the default) to orient from the skyline alone.
#' @param gcp_pixel An n x 2 matrix/data frame of the corresponding pixel
#'   coordinates (x, y) picked on the photograph. `NULL` (the default) to
#'   orient from the skyline alone.
#' @param cam_pos Numeric vector of length 3: known camera position.
#' @param fx,fy Known focal length in pixels (see [focal_mm_to_px()]).
#' @param cx,cy Known principal point in pixels.
#' @param skyline_pixel An m x 2 matrix/data frame of pixel coordinates
#'   (x, y) picked along the photo's skyline. `NULL` (the default) to
#'   orient from GCPs alone.
#' @param horizon_profile A horizon profile from [dem_horizon()], required
#'   when `skyline_pixel` is supplied.
#' @param init Numeric vector of length 3 with starting values for
#'   `c(omega, phi, kappa)`, in radians. Defaults to `c(0, 0, 0)`.
#' @param init_heading_deg Optional rough compass heading the camera was
#'   facing (degrees, see [camera_rotation_from_heading()]), used to seed
#'   the search near the true orientation. Strongly recommended for
#'   skyline-only resection: unlike a GCP set, a skyline profile alone
#'   has a narrow (a few degrees wide) basin of attraction around the
#'   true orientation, so an unseeded search can converge to a
#'   plausible-looking but wrong pose.
#' @param init_tilt_deg,init_roll_deg Optional rough tilt/roll to go with
#'   `init_heading_deg` (degrees). Both default to `0` (level, no roll).
#'
#' @return A list with components:
#'   \item{R}{The estimated 3x3 world-to-camera rotation matrix.}
#'   \item{omega, phi, kappa}{The estimated Euler angles, in radians.}
#'   \item{rmse}{Root-mean-square reprojection error, in pixels, across
#'     every point used (GCPs and/or skyline).}
#'   \item{residuals}{Per-GCP pixel residuals (x and y), as an n x 2
#'     matrix, or `NULL` if no GCPs were used.}
#'   \item{skyline_residuals}{Per-skyline-point pixel residuals (x and
#'     y), as an m x 2 matrix, or `NULL` if no skyline points were used.}
#'   \item{fit}{The underlying [minpack.lm::nls.lm()] fit object.}
#' @export
#'
#' @examples
#' # see the package vignette / scripts/00_synthetic_validation.R for a
#' # full worked example with a synthetic DEM and camera
resect_camera <- function(gcp_world = NULL, gcp_pixel = NULL, cam_pos, fx, fy = fx, cx, cy,
                           skyline_pixel = NULL, horizon_profile = NULL,
                           init = c(0, 0, 0),
                           init_heading_deg = NULL, init_tilt_deg = 0, init_roll_deg = 0) {
  has_gcp <- !is.null(gcp_world) && !is.null(gcp_pixel)
  if (has_gcp) {
    gcp_world <- as.matrix(gcp_world)
    gcp_pixel <- as.matrix(gcp_pixel)
    stopifnot(nrow(gcp_world) == nrow(gcp_pixel))
  }
  has_skyline <- !is.null(skyline_pixel)
  if (has_skyline) {
    stopifnot(!is.null(horizon_profile))
    skyline_pixel <- as.matrix(skyline_pixel)
  }
  n_gcp <- if (has_gcp) nrow(gcp_world) else 0
  n_sky <- if (has_skyline) nrow(skyline_pixel) else 0
  stopifnot(n_gcp + n_sky >= 3)

  residual_fun <- function(par) {
    R <- camera_rotation(par[1], par[2], par[3])
    out <- numeric(0)
    if (has_gcp) {
      pred <- world_to_pixel(gcp_world, cam_pos, R, fx, fy, cx, cy)
      out <- c(out, as.vector(pred - gcp_pixel))
    }
    if (has_skyline) {
      out <- c(out, as.vector(.skyline_residual(skyline_pixel, R, fx, fy, cx, cy, horizon_profile)))
    }
    out
  }

  # A gradient-based search from a single fixed init (e.g. all zeros) can
  # land in a bad local optimum, especially with skyline-only data (fewer,
  # less-distributed constraints than a GCP set). Coarsely scan omega/phi
  # first -- kappa (roll) rarely needs a large initial correction -- and
  # refine nls.lm from whichever start has the lowest sum of squares.
  grid <- expand.grid(omega = seq(-pi, pi, length.out = 7)[-7],
                       phi = seq(-pi, pi, length.out = 7)[-7],
                       kappa = 0)
  grid <- rbind(grid, data.frame(omega = init[1], phi = init[2], kappa = init[3]))
  # A rough compass heading (e.g. from a phone compass, or just "I was
  # facing roughly north-east") seeds the search right next to the true
  # orientation instead of relying on the blind grid above -- important
  # for skyline-only resection, whose cost landscape has a narrow basin
  # of attraction (a few degrees wide) around the true solution.
  if (!is.null(init_heading_deg)) {
    R_hint <- camera_rotation_from_heading(init_heading_deg, init_tilt_deg, init_roll_deg)
    hint_par <- .euler_from_rotation(R_hint)
    grid <- rbind(grid, data.frame(omega = hint_par[1], phi = hint_par[2], kappa = hint_par[3]))
  }
  costs <- apply(grid, 1, function(p) {
    r <- tryCatch(residual_fun(p), error = function(e) NA)
    if (any(!is.finite(r))) Inf else sum(r^2)
  })
  init <- as.numeric(grid[which.min(costs), ])

  fit <- minpack.lm::nls.lm(
    par = init, fn = residual_fun,
    control = minpack.lm::nls.lm.control(maxiter = 200)
  )

  R <- camera_rotation(fit$par[1], fit$par[2], fit$par[3])

  resid_gcp <- NULL
  if (has_gcp) {
    resid_gcp <- matrix(world_to_pixel(gcp_world, cam_pos, R, fx, fy, cx, cy) - gcp_pixel, ncol = 2)
    colnames(resid_gcp) <- c("x", "y")
  }
  resid_sky <- NULL
  if (has_skyline) {
    resid_sky <- .skyline_residual(skyline_pixel, R, fx, fy, cx, cy, horizon_profile)
    colnames(resid_sky) <- c("x", "y")
  }

  list(
    R = R,
    omega = fit$par[1], phi = fit$par[2], kappa = fit$par[3],
    rmse = sqrt(mean(rbind(resid_gcp, resid_sky)^2, na.rm = TRUE)),
    residuals = resid_gcp,
    skyline_residuals = resid_sky,
    fit = fit
  )
}

#' Predict where the DEM horizon profile would render in the image
#'
#' Projects the whole horizon profile (every azimuth with a known
#' elevation) through a candidate pose, producing the predicted skyline
#' *curve* in image space -- independent of any observed pixel. This is
#' what [resect_camera()] matches observed skyline clicks against (by
#' image column), and what the GCP app overlays on the photo as a visual
#' check of the current pose.
#'
#' @param R 3x3 world-to-camera rotation matrix, e.g. from
#'   [resect_camera()] or [camera_rotation()].
#' @param fx,fy Focal length in pixels.
#' @param cx,cy Principal point in pixels.
#' @param horizon_profile A horizon profile from [dem_horizon()].
#' @return A two-column matrix of predicted `(x, y)` pixel coordinates,
#'   one row per azimuth with a finite elevation and a projection in
#'   front of the camera, ordered by `x`.
#' @export
predicted_skyline_curve <- function(R, fx, fy, cx, cy, horizon_profile) {
  az <- horizon_profile$azimuth_deg
  elev <- horizon_profile$elevation_deg
  keep <- !is.na(elev)
  az <- az[keep]; elev <- elev[keep]
  if (length(az) == 0) return(matrix(numeric(0), 0, 2, dimnames = list(NULL, c("x", "y"))))

  dirs <- t(mapply(.az_elev_to_dir, az, elev))
  cam_coords <- dirs %*% t(R)
  in_front <- cam_coords[, 3] > 0
  x <- cx + fx * cam_coords[in_front, 1] / cam_coords[in_front, 3]
  y <- cy + fy * cam_coords[in_front, 2] / cam_coords[in_front, 3]

  ord <- order(x)
  cbind(x = x[ord], y = y[ord])
}

#' @noRd
.skyline_residual <- function(skyline_pixel, R, fx, fy, cx, cy, horizon_profile) {
  curve <- predicted_skyline_curve(R, fx, fy, cx, cy, horizon_profile)
  if (nrow(curve) < 2) {
    # A candidate rotation that puts (almost) the whole horizon behind the
    # camera (e.g. pointing straight down/up) has no useful curve to
    # compare against. This MUST be a large, finite penalty, not zero: a
    # zero residual here previously looked like a perfect fit to the
    # optimizer, which is exactly the degenerate "camera facing straight
    # down" rotation it then converged to on real photo data (RMSE
    # reported as 0 px for a nonsense pose). Large-but-finite keeps
    # nls.lm's Jacobian well-behaved while clearly marking this as bad.
    return(matrix(1e4, nrow(skyline_pixel), 2, dimnames = list(NULL, c("x", "y"))))
  }
  pred_y <- stats::approx(curve[, "x"], curve[, "y"], xout = skyline_pixel[, 1], rule = 2)$y
  cbind(x = 0, y = pred_y - skyline_pixel[, 2])
}
