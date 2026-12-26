#' Estimate camera orientation from ground control points (space resection)
#'
#' Recovers the unknown orientation of a camera from a set of ground
#' control points (GCPs) whose world coordinates and corresponding pixel
#' coordinates in the photograph are both known, given a known camera
#' position and known intrinsics (focal length, principal point). This is
#' the inverse of [world_to_pixel()]: it finds the rotation matrix that
#' minimizes the reprojection error of the GCPs.
#'
#' At least 3 non-collinear GCPs are required; in practice 5 or more,
#' spread across the frame and across depth, are recommended for a stable
#' and well-conditioned fit.
#'
#' @param gcp_world An n x 3 matrix/data frame of GCP world coordinates
#'   (X, Y, Z), e.g. picked on a georeferenced image/DEM.
#' @param gcp_pixel An n x 2 matrix/data frame of the corresponding pixel
#'   coordinates (x, y) picked on the photograph.
#' @param cam_pos Numeric vector of length 3: known camera position.
#' @param fx,fy Known focal length in pixels (see [focal_mm_to_px()]).
#' @param cx,cy Known principal point in pixels.
#' @param init Numeric vector of length 3 with starting values for
#'   `c(omega, phi, kappa)`, in radians. Defaults to `c(0, 0, 0)`.
#'
#' @return A list with components:
#'   \item{R}{The estimated 3x3 world-to-camera rotation matrix.}
#'   \item{omega, phi, kappa}{The estimated Euler angles, in radians.}
#'   \item{rmse}{Root-mean-square reprojection error, in pixels.}
#'   \item{residuals}{Per-GCP pixel residuals (x and y), as an n x 2
#'     matrix.}
#'   \item{fit}{The underlying [minpack.lm::nls.lm()] fit object.}
#' @export
#'
#' @examples
#' # see the package vignette / scripts/00_synthetic_validation.R for a
#' # full worked example with a synthetic DEM and camera
resect_camera <- function(gcp_world, gcp_pixel, cam_pos, fx, fy = fx, cx, cy,
                           init = c(0, 0, 0)) {
  gcp_world <- as.matrix(gcp_world)
  gcp_pixel <- as.matrix(gcp_pixel)
  stopifnot(nrow(gcp_world) == nrow(gcp_pixel), nrow(gcp_world) >= 3)

  residual_fun <- function(par) {
    R <- camera_rotation(par[1], par[2], par[3])
    pred <- world_to_pixel(gcp_world, cam_pos, R, fx, fy, cx, cy)
    as.vector(pred - gcp_pixel)
  }

  fit <- minpack.lm::nls.lm(
    par = init, fn = residual_fun,
    control = minpack.lm::nls.lm.control(maxiter = 200)
  )

  R <- camera_rotation(fit$par[1], fit$par[2], fit$par[3])
  resid <- matrix(residual_fun(fit$par), ncol = 2)
  colnames(resid) <- c("x", "y")

  list(
    R = R,
    omega = fit$par[1], phi = fit$par[2], kappa = fit$par[3],
    rmse = sqrt(mean(resid^2)),
    residuals = resid,
    fit = fit
  )
}
