#' Build a world-to-camera rotation matrix
#'
#' Constructs the 3x3 rotation matrix that maps a vector expressed in world
#' coordinates into the camera's own reference frame, following the
#' computer-vision convention: camera X points right, Y points down, and Z
#' points forward (into the scene). The matrix is built as the composition
#' `Rx(omega) %*% Ry(phi) %*% Rz(kappa)`, which is a valid (if arbitrary)
#' parametrization of the full rotation group and is used as the unknown in
#' [resect_camera()].
#'
#' @param omega Rotation around the X axis, in radians.
#' @param phi Rotation around the Y axis, in radians.
#' @param kappa Rotation around the Z axis, in radians.
#'
#' @return A 3x3 numeric rotation matrix `R` such that, for a world point
#'   `P` and camera position `cam_pos`, the point expressed in camera
#'   coordinates is `R %*% (P - cam_pos)`.
#' @export
#'
#' @examples
#' camera_rotation(0, 0, 0)
#' camera_rotation(omega = 0.1, phi = -0.2, kappa = 0.05)
camera_rotation <- function(omega, phi, kappa) {
  rx <- matrix(c(1, 0, 0,
                 0, cos(omega), -sin(omega),
                 0, sin(omega), cos(omega)), 3, 3, byrow = TRUE)
  ry <- matrix(c(cos(phi), 0, sin(phi),
                 0, 1, 0,
                 -sin(phi), 0, cos(phi)), 3, 3, byrow = TRUE)
  rz <- matrix(c(cos(kappa), -sin(kappa), 0,
                 sin(kappa), cos(kappa), 0,
                 0, 0, 1), 3, 3, byrow = TRUE)
  rx %*% ry %*% rz
}

#' Build a rotation matrix from a compass heading, tilt and roll
#'
#' An alternative, human-friendly way to specify (or guess) a camera
#' orientation, instead of the abstract Euler angles used internally by
#' [camera_rotation()]. Mainly useful as a starting guess for
#' [resect_camera()]'s skyline-only mode (via its `init_heading_deg`
#' argument), where the optimizer can otherwise land far from the true
#' orientation unless seeded close to it -- e.g. from a compass reading,
#' GPS track bearing, or just "I was facing roughly north-east".
#'
#' @param azimuth_deg Compass heading the camera was facing, in degrees
#'   (0 = the world's +Y axis / "north", 90 = +X / "east", clockwise),
#'   matching the azimuth convention used by [dem_horizon()].
#' @param tilt_deg Tilt of the camera above (positive) or below (negative)
#'   the horizontal plane, in degrees. Defaults to `0` (level).
#' @param roll_deg Rotation of the camera around its own viewing axis
#'   (0 = horizon level in the image), in degrees. Defaults to `0`.
#'
#' @return A 3x3 world-to-camera rotation matrix, in the same convention
#'   as [camera_rotation()].
#' @export
#'
#' @examples
#' camera_rotation_from_heading(azimuth_deg = 45)
#' camera_rotation_from_heading(azimuth_deg = 200, tilt_deg = 10, roll_deg = -2)
camera_rotation_from_heading <- function(azimuth_deg, tilt_deg = 0, roll_deg = 0) {
  forward <- .az_elev_to_dir(azimuth_deg, tilt_deg)
  up <- c(0, 0, 1)
  right <- c(forward[2] * up[3] - forward[3] * up[2],
             forward[3] * up[1] - forward[1] * up[3],
             forward[1] * up[2] - forward[2] * up[1])
  right <- right / sqrt(sum(right^2))
  down <- c(forward[2] * right[3] - forward[3] * right[2],
            forward[3] * right[1] - forward[1] * right[3],
            forward[1] * right[2] - forward[2] * right[1])
  R <- rbind(right, down, forward)
  if (det(R) < 0) R[1, ] <- -R[1, ]

  if (roll_deg != 0) {
    rk <- roll_deg * pi / 180
    roll_mat <- matrix(c(cos(rk), -sin(rk), 0, sin(rk), cos(rk), 0, 0, 0, 1), 3, 3, byrow = TRUE)
    R <- roll_mat %*% R
  }
  dimnames(R) <- NULL
  R
}

#' @noRd
.euler_from_rotation <- function(R, init = c(0, 0, 0)) {
  obj <- function(p) sum((camera_rotation(p[1], p[2], p[3]) - R)^2)
  stats::optim(init, obj, method = "L-BFGS-B")$par
}

#' Project world coordinates onto the image plane (pinhole camera model)
#'
#' Applies the collinearity equations to project one or more 3D world
#' points onto pixel coordinates, given a camera pose and intrinsics. This
#' is the forward model used to simulate observations and to compute
#' reprojection residuals during [resect_camera()]; its inverse (recovering
#' a world point from a pixel) is [ray_dem_intersect()].
#'
#' Points that fall behind the camera (non-positive depth) or that are not
#' finite are returned as `NA`.
#'
#' @param xyz A numeric vector of length 3, or an n x 3 matrix/data frame,
#'   of world coordinates (X, Y, Z).
#' @param cam_pos Numeric vector of length 3: camera position (X, Y, Z) in
#'   the same coordinate system as `xyz`.
#' @param R 3x3 world-to-camera rotation matrix, e.g. from
#'   [camera_rotation()].
#' @param fx,fy Focal length in pixels along X and Y. See
#'   [focal_mm_to_px()] to derive these from focal length and sensor size.
#' @param cx,cy Principal point in pixels (typically image width/2 and
#'   height/2).
#'
#' @return A two-column numeric matrix with pixel coordinates `x`, `y`, one
#'   row per input point.
#' @export
#'
#' @examples
#' R <- camera_rotation(0, 0, 0)
#' world_to_pixel(c(0, 0, 10), cam_pos = c(0, 0, 0), R = R,
#'                fx = 1000, fy = 1000, cx = 500, cy = 375)
world_to_pixel <- function(xyz, cam_pos, R, fx, fy = fx, cx, cy) {
  xyz <- as.matrix(xyz)
  if (ncol(xyz) != 3 && length(xyz) == 3) xyz <- matrix(xyz, nrow = 1)
  stopifnot(ncol(xyz) == 3)

  d <- sweep(xyz, 2, cam_pos, "-")
  cam_coords <- d %*% t(R)
  z <- cam_coords[, 3]

  px <- cx + fx * cam_coords[, 1] / z
  py <- cy + fy * cam_coords[, 2] / z

  behind <- !is.finite(z) | z <= 0
  px[behind] <- NA_real_
  py[behind] <- NA_real_

  cbind(x = px, y = py)
}

#' Convert a focal length in millimetres to pixels
#'
#' Converts a lens focal length (as reported by a camera/EXIF, in mm) into
#' the `fx`/`fy` intrinsics (in pixels) used by [world_to_pixel()] and
#' [ray_dem_intersect()], given the physical sensor size and the image
#' dimensions in pixels. Assumes the lens is already calibrated/corrected
#' for distortion (see package overview).
#'
#' @param focal_mm Focal length, in millimetres.
#' @param sensor_width_mm Physical sensor width, in millimetres.
#' @param image_width_px Image width, in pixels.
#' @param sensor_height_mm Physical sensor height, in millimetres. Defaults
#'   to `sensor_width_mm` (square sensor) when not supplied.
#' @param image_height_px Image height, in pixels. Defaults to
#'   `image_width_px` when not supplied.
#'
#' @return A list with components `fx` and `fy`, in pixels.
#' @export
#'
#' @examples
#' # APS-C DSLR, 35 mm lens, 4000x3000 px image
#' focal_mm_to_px(35, sensor_width_mm = 23.5, image_width_px = 4000,
#'                sensor_height_mm = 15.6, image_height_px = 3000)
focal_mm_to_px <- function(focal_mm, sensor_width_mm, image_width_px,
                            sensor_height_mm = sensor_width_mm,
                            image_height_px = image_width_px) {
  list(
    fx = focal_mm / sensor_width_mm * image_width_px,
    fy = focal_mm / sensor_height_mm * image_height_px
  )
}
