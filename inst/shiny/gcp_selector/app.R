# Shiny app: interactive GCP (ground control point) picking for monoplotr.
#
# Left panel: the oblique photograph (click to mark a pixel).
# Right panel: the DEM (click to mark the matching world point; elevation is
# sampled from the DEM automatically).
# A pending pixel + a pending world point are combined into one GCP row.
# The camera orientation is re-fitted (resect_camera()) every time the GCP
# table changes, so RMSE / per-point residuals update live -- add or remove
# points and watch the fit improve or degrade, the same "master/slave" style
# workflow used for classic geometric image correction.
#
# Run with monoplotr::run_gcp_app().

library(shiny)

# Shiny's default upload cap is 5 MB -- real orthophotos, DEMs and
# full-resolution camera photos routinely exceed that. 500 MB covers a
# generous single-scene raster; raise further if your orthophoto is bigger.
options(shiny.maxRequestSize = 500 * 1024^2)

# RMSE above this (pixels) is treated as a sign of a poorly conditioned
# resection (e.g. GCPs clustered/collinear, a wrong click, or -- per the
# GPS/DEM sensitivity analysis -- a camera position or DEM elevation that's
# off by more than the pixel scale can absorb). It is not a hard limit, just
# a prompt to double-check the GCPs rather than trust the fit silently.
RMSE_WARN_PX <- 3

ui <- fluidPage(
  titlePanel("monoplotr - selector de puntos de control (GCP)"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      fileInput("photo", "Foto oblicua", accept = c(".jpg", ".jpeg", ".png", ".tif", ".tiff")),
      fileInput("dem", "DEM (raster georreferenciado)", accept = c(".tif", ".tiff", ".asc")),
      fileInput("ortho", "Ortofoto / imagen de satelite (raster RGB) -- subela: sin ella no hay forma de reconocer el sitio para elegir los GCP",
                accept = c(".tif", ".tiff")),
      tags$hr(),
      tags$b("Posicion de la camara (conocida)"),
      numericInput("cam_x", "X", value = NA),
      numericInput("cam_y", "Y", value = NA),
      numericInput("cam_z", "Z (altura absoluta)", value = NA),
      numericInput("eye_height", "Altura de ojo/tripode sobre el DEM (m)", value = 1.5, step = 0.1),
      actionButton("use_dem_z", "Calcular Z desde el DEM + altura", width = "100%"),
      tags$hr(),
      tags$b("Intrinsecos de camara (lente ya calibrado, sin distorsion)"),
      numericInput("focal_mm", "Focal (mm)", value = 35),
      numericInput("sensor_w_mm", "Ancho de sensor (mm)", value = 23.5),
      numericInput("sensor_h_mm", "Alto de sensor (mm)", value = 15.6),
      tags$hr(),
      checkboxInput("show_viewshed", "Sombrear zonas no visibles desde la camara (viewshed)", value = FALSE),
      radioButtons("click_mode", "Modo de clic en la foto",
                   choices = c("Agregar GCP" = "gcp",
                               "Agregar punto de horizonte" = "horizon",
                               "Ubicar un punto nuevo" = "locate")),
      tags$hr(),
      tags$b("Metodo de orientacion"),
      radioButtons("orient_method", NULL,
                   choices = c("Solo GCP" = "gcp", "Solo horizonte" = "horizon", "Ambos" = "both")),
      numericInput("horizon_az_step", "Paso de azimut del horizonte (grados)", value = 1, min = 0.2, max = 5, step = 0.2),
      actionButton("compute_horizon", "Calcular horizonte desde el DEM", width = "100%"),
      tags$small("El horizonte solo necesita puntos en la foto (sin segundo clic en el mapa): marca puntos a lo largo de la silueta cielo/montana."),
      tags$br(), tags$br(),
      tags$small("Rumbo aproximado (muy recomendado para el metodo de horizonte: sin el, el ajuste puede converger a una orientacion incorrecta)"),
      numericInput("init_heading_deg", "Rumbo aproximado (grados, 0=Norte/+Y, sentido horario)", value = NA),
      numericInput("init_tilt_deg", "Inclinacion aproximada (grados, 0=horizontal)", value = 0),
      tags$hr(),
      downloadButton("download_gcps", "Descargar GCPs (CSV)", width = "100%"),
      tags$br(), tags$br(),
      fileInput("upload_gcps", "Cargar GCPs (CSV)", accept = ".csv"),
      tags$hr(),
      tags$b("Comparacion visual (control de calidad de la pose)"),
      numericInput("render_width", "Ancho de la vista sintetica (px)", value = 400, min = 100, max = 1200, step = 50),
      actionButton("compare_btn", "Comparar foto real vs. vista sintetica", width = "100%")
    ),
    mainPanel(
      width = 9,
      fluidRow(
        column(6, h4("Foto"),
               tags$small("Doble clic en un punto para centrar el zoom ahi. Ajusta el zoom y navega con los botones (todo a clics, sin arrastrar, sirve con trackpad)."),
               plotOutput("photo_plot", click = "photo_click", dblclick = "photo_dblclick", height = "450px"),
               tags$span("Zoom:", style = "margin-right: 6px;"),
               numericInput("photo_zoom_level", NULL, value = 1, min = 1, max = 30, step = 1, width = "80px"),
               actionButton("photo_zoom_reset", "Restablecer zoom"),
               tags$div(style = "margin-top: 6px;",
                        actionButton("photo_pan_left", "◀"),
                        actionButton("photo_pan_up", "▲"),
                        actionButton("photo_pan_down", "▼"),
                        actionButton("photo_pan_right", "▶")),
               verbatimTextOutput("pixel_pend")),
        column(6, h4("Mapa (ortofoto si la subiste; si no, el DEM)"),
               tags$small("Doble clic en un punto para centrar el zoom ahi. Ajusta el zoom y navega con los botones (todo a clics, sin arrastrar, sirve con trackpad)."),
               plotOutput("dem_plot", click = "dem_click", dblclick = "map_dblclick", height = "450px"),
               tags$span("Zoom:", style = "margin-right: 6px;"),
               numericInput("map_zoom_level", NULL, value = 1, min = 1, max = 30, step = 1, width = "80px"),
               actionButton("map_zoom_reset", "Restablecer zoom"),
               tags$div(style = "margin-top: 6px;",
                        actionButton("map_pan_left", "◀"),
                        actionButton("map_pan_up", "▲"),
                        actionButton("map_pan_down", "▼"),
                        actionButton("map_pan_right", "▶")),
               verbatimTextOutput("world_pend"))
      ),
      fluidRow(
        column(12,
               actionButton("add_gcp", "Agregar par GCP pendiente"),
               actionButton("remove_gcp", "Eliminar fila(s) seleccionada(s)"),
               tags$hr(),
               h5("Puntos de control (GCP)"),
               DT::DTOutput("gcp_table"),
               tags$hr(),
               h5("Puntos de horizonte"),
               actionButton("remove_skyline", "Eliminar fila(s) seleccionada(s)"),
               DT::DTOutput("skyline_table"),
               tags$hr(),
               verbatimTextOutput("fit_status")
        )
      ),
      fluidRow(
        column(12,
               tags$hr(),
               h4("Comparacion: foto real vs. vista sintetica (DEM + ortofoto, pose estimada)"),
               plotOutput("synthetic_view_plot", height = "450px")
        )
      )
    )
  )
)

server <- function(input, output, session) {

  photo_r <- reactive({
    req(input$photo)
    terra::rast(input$photo$datapath)
  })
  img_w <- reactive(terra::ncol(photo_r()))
  img_h <- reactive(terra::nrow(photo_r()))

  dem_r <- reactive({
    req(input$dem)
    terra::rast(input$dem$datapath)
  })

  cam_pos <- reactive({
    req(is.finite(input$cam_x), is.finite(input$cam_y), is.finite(input$cam_z))
    c(input$cam_x, input$cam_y, input$cam_z)
  })

  # Like cam_pos(), but returns NULL instead of aborting the caller when the
  # camera position isn't set yet -- req()'s silent-stop would otherwise
  # propagate and blank out any renderPlot/render that merely calls cam_pos()
  # to decide whether to draw an optional marker.
  cam_pos_safe <- reactive({
    if (isTRUE(is.finite(input$cam_x)) && isTRUE(is.finite(input$cam_y)) &&
        isTRUE(is.finite(input$cam_z))) {
      c(input$cam_x, input$cam_y, input$cam_z)
    } else {
      NULL
    }
  })

  observeEvent(input$use_dem_z, {
    req(input$dem, is.finite(input$cam_x), is.finite(input$cam_y))
    ground_z <- as.numeric(terra::extract(dem_r(), matrix(c(input$cam_x, input$cam_y), 1))[, 1])
    if (is.na(ground_z)) {
      showNotification("Las coordenadas X,Y caen fuera del DEM.", type = "error")
      return(invisible())
    }
    updateNumericInput(session, "cam_z", value = ground_z + input$eye_height)
  })

  intrinsics <- reactive({
    req(input$photo)
    px <- monoplotr::focal_mm_to_px(
      focal_mm = input$focal_mm, sensor_width_mm = input$sensor_w_mm,
      image_width_px = img_w(), sensor_height_mm = input$sensor_h_mm,
      image_height_px = img_h()
    )
    c(px, list(cx = img_w() / 2, cy = img_h() / 2))
  })

  empty_gcps <- data.frame(px = numeric(0), py = numeric(0),
                            wx = numeric(0), wy = numeric(0), wz = numeric(0))
  gcps <- reactiveVal(empty_gcps)

  empty_skyline <- data.frame(px = numeric(0), py = numeric(0))
  skyline_pts <- reactiveVal(empty_skyline)

  pending_pixel <- reactiveVal(NULL)
  pending_world <- reactiveVal(NULL)
  located_point <- reactiveVal(NULL)

  # Computed on demand (azimuth_step_deg finer than ~0.5 deg over a large
  # DEM can take a few seconds), not on every reactive change.
  # A plain observeEvent (not the lazy eventReactive below) so the user
  # always gets told what's missing the moment they click the button --
  # eventReactive() only actually runs its body when something currently
  # reads its value, which isn't the case until the photo and camera
  # position are already set (fit() returns early before ever touching
  # horizon_profile() otherwise), so a check placed only inside it could
  # silently never fire.
  observeEvent(input$compute_horizon, {
    if (is.null(input$dem)) {
      showNotification("Sube un DEM antes de calcular el horizonte.", type = "error")
    } else if (is.null(cam_pos_safe())) {
      showNotification("Completa la posicion de camara (X, Y, Z) antes de calcular el horizonte.", type = "error")
    }
  })

  horizon_profile <- eventReactive(input$compute_horizon, {
    req(input$dem)
    cp <- cam_pos_safe()
    req(cp)
    monoplotr::dem_horizon(cp, dem_r(), azimuth_step_deg = input$horizon_az_step)
  })
  # Like cam_pos_safe(): calling an eventReactive before its button has ever
  # fired raises req()'s silent-stop, which would otherwise propagate out of
  # fit()/photo_plot (same hazard as cam_pos() vs cam_pos_safe() above).
  horizon_profile_safe <- reactive({
    if (is.null(input$compute_horizon) || input$compute_horizon == 0) return(NULL)
    # If the button was clicked before the DEM/camera position were ready,
    # horizon_profile()'s internal req() leaves it permanently "aborted"
    # until clicked again -- every subsequent read re-signals that silent
    # stop. Catching it here (not just guarding on the click count above)
    # is what actually stops it from blanking photo_plot/dem_plot.
    tryCatch(horizon_profile(), error = function(e) NULL)
  })

  # Zoom per panel: double-click sets the CENTER (no drag needed -- a brush
  # selection requires holding a mouse button while moving, which is
  # awkward to impossible on a trackpad with no separate button); the
  # numeric zoom level is a plain click-the-arrows input, also drag-free.
  # Center is NULL until the first double-click (full extent, zoom level
  # is then irrelevant).
  photo_center <- reactiveVal(NULL)
  map_center <- reactiveVal(NULL)

  observeEvent(input$photo_dblclick, {
    photo_center(c(input$photo_dblclick$x, input$photo_dblclick$y))
  })
  observeEvent(input$photo_zoom_reset, {
    photo_center(NULL)
    updateNumericInput(session, "photo_zoom_level", value = 1)
  })

  observeEvent(input$map_dblclick, {
    map_center(c(input$map_dblclick$x, input$map_dblclick$y))
  })
  observeEvent(input$map_zoom_reset, {
    map_center(NULL)
    updateNumericInput(session, "map_zoom_level", value = 1)
  })

  # Pan buttons: move the zoom center by a fraction of the CURRENT visible
  # span (so a click pans a similar relative amount regardless of zoom
  # level), with plain clicks only -- the drag-based "hand tool" would hit
  # the same trackpad limitation that ruled out brush-to-zoom.
  PAN_STEP_FRACTION <- 0.3

  pan_photo <- function(dx_sign, dy_sign) {
    z <- input$photo_zoom_level
    if (is.null(z) || !is.finite(z) || z < 1) z <- 1
    ctr <- photo_center()
    if (is.null(ctr)) ctr <- c(img_w() / 2, img_h() / 2)
    photo_center(c(ctr[1] + dx_sign * (img_w() / z) * PAN_STEP_FRACTION,
                   ctr[2] + dy_sign * (img_h() / z) * PAN_STEP_FRACTION))
  }
  observeEvent(input$photo_pan_left,  pan_photo(-1, 0))
  observeEvent(input$photo_pan_right, pan_photo(1, 0))
  observeEvent(input$photo_pan_up,    pan_photo(0, 1))
  observeEvent(input$photo_pan_down,  pan_photo(0, -1))

  pan_map <- function(dx_sign, dy_sign) {
    req(input$dem)
    z <- input$map_zoom_level
    if (is.null(z) || !is.finite(z) || z < 1) z <- 1
    e <- terra::ext(dem_r())
    ctr <- map_center()
    if (is.null(ctr)) ctr <- c((e[1] + e[2]) / 2, (e[3] + e[4]) / 2)
    map_center(c(ctr[1] + dx_sign * ((e[2] - e[1]) / z) * PAN_STEP_FRACTION,
                 ctr[2] + dy_sign * ((e[4] - e[3]) / z) * PAN_STEP_FRACTION))
  }
  observeEvent(input$map_pan_left,  pan_map(-1, 0))
  observeEvent(input$map_pan_right, pan_map(1, 0))
  observeEvent(input$map_pan_up,    pan_map(0, 1))
  observeEvent(input$map_pan_down,  pan_map(0, -1))

  photo_zoom <- reactive({
    z <- input$photo_zoom_level
    ctr <- photo_center()
    if (is.null(ctr) || is.null(z) || !is.finite(z) || z <= 1) return(list(x = NULL, y = NULL))
    list(x = ctr[1] + c(-1, 1) * img_w() / (2 * z),
         y = ctr[2] + c(-1, 1) * img_h() / (2 * z))
  })

  map_zoom <- reactive({
    z <- input$map_zoom_level
    ctr <- map_center()
    if (is.null(ctr) || is.null(z) || !is.finite(z) || z <= 1 || is.null(input$dem)) return(list(x = NULL, y = NULL))
    e <- terra::ext(dem_r())
    list(x = ctr[1] + c(-1, 1) * (e[2] - e[1]) / (2 * z),
         y = ctr[2] + c(-1, 1) * (e[4] - e[3]) / (2 * z))
  })

  observeEvent(input$photo_click, {
    req(input$photo)
    px <- input$photo_click$x
    py <- img_h() - input$photo_click$y

    if (identical(input$click_mode, "gcp")) {
      pending_pixel(c(x = px, y = py))
    } else if (identical(input$click_mode, "horizon")) {
      skyline_pts(rbind(skyline_pts(), data.frame(px = px, py = py)))
    } else {
      fr <- fit()
      if (is.null(fr)) {
        showNotification("Se necesitan al menos 3 GCP para estimar la pose antes de ubicar puntos.", type = "warning")
        return(invisible())
      }
      if (fr$rmse > RMSE_WARN_PX) {
        showNotification(sprintf("RMSE de reproyeccion alto (%.1f px): el punto ubicado puede no ser confiable.", fr$rmse),
                          type = "warning")
      }
      req(input$dem)
      k <- intrinsics()
      pt <- monoplotr::ray_dem_intersect(px, py, cam_pos(), fr$R, k$fx, k$fy,
                                          k$cx, k$cy, dem_r())
      located_point(pt)
    }
  })

  observeEvent(input$dem_click, {
    req(input$dem)
    wx <- input$dem_click$x
    wy <- input$dem_click$y
    wz <- as.numeric(terra::extract(dem_r(), matrix(c(wx, wy), 1))[, 1])
    if (is.na(wz)) {
      showNotification("Ese punto cae fuera del DEM.", type = "error")
      return(invisible())
    }
    pending_world(c(x = wx, y = wy, z = wz))
  })

  observeEvent(input$add_gcp, {
    pp <- pending_pixel(); pw <- pending_world()
    if (is.null(pp) || is.null(pw)) {
      showNotification("Falta marcar el pixel en la foto y/o el punto en el DEM.", type = "warning")
      return(invisible())
    }
    gcps(rbind(gcps(), data.frame(px = pp["x"], py = pp["y"],
                                   wx = pw["x"], wy = pw["y"], wz = pw["z"])))
    pending_pixel(NULL); pending_world(NULL)
  })

  observeEvent(input$remove_gcp, {
    sel <- input$gcp_table_rows_selected
    if (length(sel) == 0) return(invisible())
    gcps(gcps()[-sel, , drop = FALSE])
  })

  observeEvent(input$remove_skyline, {
    sel <- input$skyline_table_rows_selected
    if (length(sel) == 0) return(invisible())
    skyline_pts(skyline_pts()[-sel, , drop = FALSE])
  })

  observeEvent(input$upload_gcps, {
    req(input$upload_gcps)
    df <- utils::read.csv(input$upload_gcps$datapath)
    req(all(c("px", "py", "wx", "wy", "wz") %in% names(df)))
    gcps(df[, c("px", "py", "wx", "wy", "wz")])
  })

  output$download_gcps <- downloadHandler(
    filename = function() "gcps.csv",
    content = function(file) utils::write.csv(gcps(), file, row.names = FALSE)
  )

  fit <- reactive({
    cp <- cam_pos_safe()
    if (is.null(cp) || is.null(input$photo)) return(NULL)

    method <- input$orient_method
    use_gcp <- method %in% c("gcp", "both")
    use_horizon <- method %in% c("horizon", "both")

    g <- gcps()
    gcp_world_arg <- NULL; gcp_pixel_arg <- NULL
    if (use_gcp && nrow(g) > 0) {
      gcp_world_arg <- as.matrix(g[, c("wx", "wy", "wz")])
      gcp_pixel_arg <- as.matrix(g[, c("px", "py")])
    }

    sk <- skyline_pts()
    hp <- if (use_horizon) horizon_profile_safe() else NULL
    sky_arg <- if (use_horizon && !is.null(hp) && nrow(sk) > 0) as.matrix(sk) else NULL

    n_gcp <- if (!is.null(gcp_world_arg)) nrow(gcp_world_arg) else 0
    n_sky <- if (!is.null(sky_arg)) nrow(sky_arg) else 0
    if (n_gcp + n_sky < 3) return(NULL)

    k <- intrinsics()
    heading <- if (use_horizon && isTRUE(is.finite(input$init_heading_deg))) input$init_heading_deg else NULL
    tilt <- if (isTRUE(is.finite(input$init_tilt_deg))) input$init_tilt_deg else 0

    res <- tryCatch(
      monoplotr::resect_camera(gcp_world_arg, gcp_pixel_arg, cp, k$fx, k$fy, k$cx, k$cy,
                                skyline_pixel = sky_arg, horizon_profile = hp,
                                init_heading_deg = heading, init_tilt_deg = tilt),
      error = function(e) NULL
    )
    # extremely degenerate points (e.g. collinear GCPs, or a bad CSV) can
    # make nls.lm converge to a non-finite RMSE without throwing an R
    # error; treat that the same as "did not converge" rather than letting
    # NaN leak into comparisons like `fr$rmse > RMSE_WARN_PX` downstream
    if (!is.null(res) && !is.finite(res$rmse)) return(NULL)
    res
  })

  ortho_r <- reactive({
    req(input$ortho)
    terra::rast(input$ortho$datapath)
  })

  # Rendered only on button click (not on every reactive change): a full
  # ray-marched render is much heavier than the other outputs, so it
  # shouldn't re-fire on every GCP tweak -- the user asks for it when ready
  # to check the current pose.
  synthetic_view <- eventReactive(input$compare_btn, {
    req(input$photo, input$dem, input$ortho)
    fr <- fit()
    if (is.null(fr)) return(NULL)
    k <- intrinsics()
    scale <- input$render_width / img_w()
    width <- max(1, round(img_w() * scale))
    height <- max(1, round(img_h() * scale))
    ext_d <- terra::ext(dem_r())
    max_dist <- 1.2 * sqrt((ext_d[2] - ext_d[1])^2 + (ext_d[4] - ext_d[3])^2)
    step <- max(terra::res(dem_r())[1], 1)
    tryCatch(
      monoplotr::render_synthetic_view(cam_pos_safe(), fr$R, k$fx * scale, k$fy * scale,
                                        k$cx * scale, k$cy * scale, width, height,
                                        dem_r(), ortho_r(), max_dist = max_dist, step = step),
      error = function(e) NULL
    )
  })

  output$synthetic_view_plot <- renderPlot({
    validate(need(input$compare_btn > 0, "Pulsa \"Comparar foto real vs. vista sintetica\" para generarla."))
    validate(need(input$ortho, "Sube una ortofoto/imagen de satelite para poder comparar."))
    validate(need(!is.null(fit()), "Necesitas al menos 3 GCP con un ajuste valido (ver RMSE arriba) antes de comparar."))
    view <- synthetic_view()
    validate(need(!is.null(view), "No se pudo generar la vista sintetica (revisa DEM/ortofoto/pose)."))
    terra::plotRGB(view)
  })

  viewshed_r <- reactive({
    cp <- cam_pos_safe()
    if (!isTRUE(input$show_viewshed) || is.null(cp) || is.null(input$dem)) return(NULL)
    loc <- matrix(cp[1:2], 1)
    obs_h <- cp[3] - as.numeric(terra::extract(dem_r(), loc)[, 1])
    tryCatch(terra::viewshed(dem_r(), loc, observer = obs_h), error = function(e) NULL)
  })

  output$pixel_pend <- renderText({
    pp <- pending_pixel()
    if (is.null(pp)) "Pixel pendiente: (ninguno)"
    else sprintf("Pixel pendiente: x=%.1f  y=%.1f", pp["x"], pp["y"])
  })

  output$world_pend <- renderText({
    pw <- pending_world()
    if (is.null(pw)) "Punto pendiente: (ninguno)"
    else sprintf("Punto pendiente: X=%.2f  Y=%.2f  Z=%.2f", pw["x"], pw["y"], pw["z"])
  })

  output$photo_plot <- renderPlot({
    validate(need(input$photo, "Sube una foto para comenzar."))
    validate(need(terra::nlyr(photo_r()) >= 3,
                  "La foto debe ser a color (RGB); esta imagen tiene una sola banda."))
    zz <- photo_zoom()
    terra::plotRGB(photo_r(), xlim = zz$x, ylim = zz$y)
    g <- gcps()
    if (nrow(g) > 0) points(g$px, img_h() - g$py, col = "yellow", pch = 19, cex = 1.3)
    sk <- skyline_pts()
    if (nrow(sk) > 0) points(sk$px, img_h() - sk$py, col = "orange", pch = 17, cex = 1.3)
    pp <- pending_pixel()
    if (!is.null(pp)) points(pp["x"], img_h() - pp["y"], col = "cyan", pch = 4, lwd = 3, cex = 1.6)

    # Visual QC: the DEM's predicted skyline under the current pose, so you
    # can see at a glance whether it tracks the real ridge line in the photo.
    fr <- fit()
    hp <- horizon_profile_safe()
    if (!is.null(fr) && !is.null(hp) && input$orient_method %in% c("horizon", "both")) {
      k <- intrinsics()
      curve <- monoplotr::predicted_skyline_curve(fr$R, k$fx, k$fy, k$cx, k$cy, hp)
      if (nrow(curve) > 1) lines(curve[, "x"], img_h() - curve[, "y"], col = "orange", lwd = 2)
    }
  })

  output$dem_plot <- renderPlot({
    validate(need(input$dem, "Sube un DEM para comenzar."))
    # Pick a GCP by matching what you SEE: an elevation-colored DEM has no
    # recognizable landmarks, so the orthophoto/satellite image (when
    # uploaded) is the basemap here -- the DEM itself is only sampled
    # in the background for the Z value, never shown on its own once a
    # real-world image is available.
    zz <- map_zoom()
    if (!is.null(input$ortho)) {
      terra::plotRGB(ortho_r(), xlim = zz$x, ylim = zz$y)
    } else {
      terra::plot(dem_r(), xlim = zz$x, ylim = zz$y)
    }
    vs <- viewshed_r()
    if (!is.null(vs)) {
      terra::plot(vs, col = c(grDevices::adjustcolor("black", alpha.f = 0.45), NA),
                  legend = FALSE, add = TRUE)
    }
    cp <- cam_pos_safe()
    if (!is.null(cp)) points(cp[1], cp[2], col = "blue", pch = 17, cex = 1.6)
    g <- gcps()
    if (nrow(g) > 0) points(g$wx, g$wy, col = "yellow", pch = 19, cex = 1.3)
    pw <- pending_world()
    if (!is.null(pw)) points(pw["x"], pw["y"], col = "cyan", pch = 4, lwd = 3, cex = 1.6)
    lp <- located_point()
    if (!is.null(lp)) points(lp[1], lp[2], col = "red", pch = 8, lwd = 3, cex = 1.8)
  })

  output$gcp_table <- DT::renderDT({
    g <- gcps()
    fr <- fit()
    if (nrow(g) == 0) {
      g$resid_px <- numeric(0)
    } else if (!is.null(fr) && !is.null(fr$residuals) && nrow(g) == nrow(fr$residuals)) {
      g$resid_px <- sqrt(rowSums(fr$residuals^2))
    } else {
      g$resid_px <- rep(NA_real_, nrow(g))
    }
    # flag individual GCPs whose residual alone is already high, so the user
    # knows which point(s) to re-check or remove first -- a flat threshold
    # (not scaled to the overall RMSE) so that a uniformly bad fit still
    # highlights every point, instead of hiding the problem behind its own
    # average
    DT::datatable(g, selection = "multiple", rownames = FALSE) |>
      DT::formatRound(columns = c("px", "py", "wx", "wy", "wz", "resid_px"), digits = 2) |>
      DT::formatStyle("resid_px",
                       backgroundColor = DT::styleInterval(RMSE_WARN_PX, c("white", "#f8d7da")))
  })

  output$skyline_table <- DT::renderDT({
    sk <- skyline_pts()
    fr <- fit()
    if (nrow(sk) == 0) {
      sk$resid_px <- numeric(0)
    } else if (!is.null(fr) && !is.null(fr$skyline_residuals) && nrow(sk) == nrow(fr$skyline_residuals)) {
      sk$resid_px <- sqrt(rowSums(fr$skyline_residuals^2))
    } else {
      sk$resid_px <- rep(NA_real_, nrow(sk))
    }
    DT::datatable(sk, selection = "multiple", rownames = FALSE) |>
      DT::formatRound(columns = c("px", "py", "resid_px"), digits = 2) |>
      DT::formatStyle("resid_px",
                       backgroundColor = DT::styleInterval(RMSE_WARN_PX, c("white", "#f8d7da")))
  })

  output$fit_status <- renderText({
    method <- input$orient_method
    n_gcp <- nrow(gcps())
    n_sky <- nrow(skyline_pts())
    n_used <- (if (method %in% c("gcp", "both")) n_gcp else 0) +
      (if (method %in% c("horizon", "both")) n_sky else 0)
    fr <- fit()

    counts_txt <- sprintf("GCPs: %d   Puntos de horizonte: %d   (metodo activo: %s)", n_gcp, n_sky, method)

    if (n_used < 3) {
      sprintf("%s\n(se necesitan al menos 3 puntos en total, segun el metodo elegido, para estimar la orientacion)", counts_txt)
    } else if (is.null(fr)) {
      if (method %in% c("horizon", "both") && is.null(horizon_profile_safe())) {
        sprintf("%s\nFalta calcular el horizonte: pulsa \"Calcular horizonte desde el DEM\" (revisa que el DEM este cargado y la posicion de camara X,Y,Z completa -- si falta algo, te avisara al pulsar el boton).", counts_txt)
      } else {
        sprintf("%s\nEl ajuste no convergio.", counts_txt)
      }
    } else {
      lp <- located_point()
      loc_txt <- if (is.null(lp)) "" else sprintf("\nUltimo punto ubicado: X=%.2f Y=%.2f Z=%.2f", lp[1], lp[2], lp[3])
      warn_txt <- if (fr$rmse > RMSE_WARN_PX) {
        "\n⚠ RMSE alto: la pose puede estar mal condicionada. Revisa los puntos resaltados en rojo (agrupados, colineales, o mal ubicados), agrega mas puntos, o -- en modo horizonte -- da un rumbo aproximado mas preciso."
      } else ""
      # "Ambos" silently falls back to whichever single source is actually
      # ready (e.g. GCPs only, if the horizon hasn't been computed yet) --
      # make that explicit instead of showing an RMSE that looks combined
      # but isn't.
      partial_txt <- ""
      if (method == "both") {
        gcp_active <- !is.null(fr$residuals)
        sky_active <- !is.null(fr$skyline_residuals)
        if (gcp_active && !sky_active) {
          partial_txt <- "\n(nota: \"Ambos\" esta usando solo los GCP por ahora -- agrega puntos de horizonte y pulsa \"Calcular horizonte desde el DEM\" para combinarlos)"
        } else if (sky_active && !gcp_active) {
          partial_txt <- "\n(nota: \"Ambos\" esta usando solo el horizonte por ahora -- agrega GCP para combinarlos)"
        }
      }
      sprintf("%s\nRMSE de reproyeccion: %.2f px%s%s%s", counts_txt, fr$rmse, loc_txt, warn_txt, partial_txt)
    }
  })
}

shinyApp(ui, server)
