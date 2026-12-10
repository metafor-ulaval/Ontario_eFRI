# 🟡🟡 Load libraries🟡🟡 ----
library(shiny)
library(shinyjs)
library(shinyBS)
library(leaflet)
library(dplyr)
library(sf)
library(terra)
library(mapedit)
library(callr)
# pak::pak("metafor-ulaval/eFRItools")
library(eFRItools)





# 🟡🟡 Functions 🟡🟡 ----
# 🌐 Memory given to OTB and GDAL, based on the memory available on the computer 🌐
memory_budget <- function(fraction = 0.6) {
  avail_mb <- ps::ps_system_memory()$avail / 1024^2
  ram_mb <- max(floor(avail_mb * fraction), 1024)

  list(ram_mb = ram_mb,
       gdal_cache_mb = floor(ram_mb / 4))
}

# 🌐 Find OTB in the softwares folder of the app 🌐
find_otb_dir <- function(app_dir) {
  head(Filter(dir.exists, paste0(app_dir, "/softwares/OTB-9.1.0-Win64/bin")), 1)
}

# 🌐 Show the message of the first failed check : TRUE when all checks pass 🌐
check_inputs <- function(checks) {
  failed <- names(checks)[vapply(checks, isTRUE, logical(1))]
  if (length(failed) != 0) showNotification(failed[1], type = "message", duration = 15)
  length(failed) == 0
}





# 🟡🟡 Parameters 🟡🟡 ----
# The app folder is the folder of this file (shiny::runApp sets it as working directory)
app_dir <- normalizePath(getwd(), winslash = "/")

# The app is self-contained, everything is in its folder :
#   data/          input data, read only : metrics/<forest>, shapefiles/<forest>, imputation (results_<forest>_*.csv)
#   segmentation/  segmentations created by the app : <forest>/automated_<name>
#   softwares/     OTB
#   logs/          one log file per launch of the app
data_dir <- paste0(app_dir, "/data")
if (!all(dir.exists(paste0(data_dir, c("/metrics", "/shapefiles"))))) data_dir <- NULL
segmentation_dir <- paste0(app_dir, "/segmentation")

# When launched with the launcher, closing the browser stops the app
desktop_mode <- Sys.getenv("EFRI_DESKTOP") == "1"

n_steps <- 7

# One log file per launch of the app, in app/logs
log_dir <- paste0(app_dir, "/logs")
dir.create(log_dir, showWarnings = FALSE)
app_log_file <- paste0(log_dir, "/eFRI_", format(Sys.time(), "%Y-%m-%d_%H-%M-%S"), ".log")

write_log <- function(...) {
  cat(paste0(format(Sys.time(), "%H:%M:%S"), " ", paste0(...), "\n"), file = app_log_file, append = TRUE)
}

# Run an action, writing any error and its call stack in the log instead of stopping the app
run_logged <- function(action_name, session, expr, on_error = NULL) {
  tryCatch(
    withCallingHandlers(expr, error = function(e) {
      if (inherits(e, "shiny.silent.error")) return() # req() stops silently, it is not an error
      write_log("ERROR in ", action_name, " : ", conditionMessage(e), "\nCall stack :\n",
                paste0("  ", vapply(sys.calls(), function(x) paste(deparse(x, nlines = 1), collapse = ""), character(1)), collapse = "\n"))
    }),
    error = function(e) {
      if (inherits(e, "shiny.silent.error")) stop(e)
      if (!is.null(on_error)) on_error()
      showNotification(paste0("Unexpected error in ", action_name, " : ", conditionMessage(e), " See the log in ", app_log_file, "."),
                       type = "error", duration = NULL, session = session)
      NULL
    })
}

write_log("App started | R ", R.version$major, ".", R.version$minor, " | app folder : ", app_dir, " | data folder : ", if (is.null(data_dir)) "none" else data_dir)





# 🟡🟡 Shiny App 🟡🟡 ----
ui <- fluidPage(
  useShinyjs(),  # pour gérer l'interactivité
  titlePanel("Enhanced Forest Resources Inventory"),
  sidebarLayout(

    # 🔵 Barre latérale 🔵
    sidebarPanel(
      bsCollapse(
        open = "Create new segmentation",
        bsCollapsePanel("Create new segmentation",
                        div(class = "sidebar-panel",
                            # Data folder
                            verbatimTextOutput("selected_wd"),
                            uiOutput("forest_list"),
                            # Parameters
                            uiOutput("segmentation_metrics_list"),
                            uiOutput("summary_metrics_list"),
                            uiOutput("masks_list"),
                            strong("Choose generic region merging parameters :"),
                            numericInput("grm_thresh", "Threshold (0-100)", 50, min = 0, max = 100, step = 1),
                            numericInput("grm_spec", "Weight of spectral homogeneity (0-1)", 0.5, min = 0, max = 1, step = 0.1),
                            numericInput("grm_spat", "Weight of spatial homogeneity (0-1)", 0.5, min = 0, max = 1, step = 0.1),
                            # Action button to show plots and compute statistics
                            textInput("name", "Choose output name :", ""),
                            actionButton("run", "Compute enhanced forest resources inventory polygons"),
                            hidden(actionButton("cancel", "Cancel computation", class = "btn-danger")),
                            hidden(verbatimTextOutput("run_log")),
                            actionButton("add_segmentation", "Add enhanced forest resources inventory polygons to map")))
      )
    ),

    # 🔵🔵🔵🔵🔵🔵🔵🔵🔵🔵🔵🔵

    # 🔵 Interface principale 🔵
    shiny::mainPanel(
        div(class = "sidebar-panel",
            # Parameters
            editModUI(id = "map_draw_module", height = "90vh", width = "80vw"))
    )

    # 🔵🔵🔵🔵🔵🔵🔵🔵🔵🔵🔵🔵

  )
)





# 🟡🟡 Server 🟡🟡 ----
server <- function(input, output, session) {

  # 🟢 = Steps
  # 🟠 = Reactive components
  # 🟣 = Action button components

  # 🟠 Data folder displayed in text 🟠
  output$selected_wd <- renderText({
    if (is.null(data_dir)) paste0("Data not found : metrics/ and shapefiles/ must be in ", app_dir, "/data") else data_dir
  })

  # 🟠 Output folder of the segmentation 🟠
  segmentation_wd_reactive <- reactive({
    paste0(segmentation_dir, "/", input$forest, "/automated_", input$name)
  })

  # 🟠 Checks shared by the compute and add to map buttons 🟠
  common_checks <- function() {
    list("Data not found : metrics/ and shapefiles/ must be in the data folder of the app." = is.null(data_dir),
         "Choose forest." = is.null(input$forest),
         "Choose output name." = !isTruthy(input$name))
  }

  # 🟢 Map initialisation 🟢
  # Only polygons and rectangles can be drawn (they are the subset area)
  callModule(mapedit::editMod,
             id = "map_draw_module",
             leafmap = leaflet() %>% addProviderTiles("Esri.WorldImagery", group = "Satellite"),
             editorOptions = list(toolbarOptions = list(drawMarker = FALSE, drawPolyline = FALSE, drawCircle = FALSE, cutPolygon = FALSE)),
             sf = TRUE,
             record = FALSE)

  # 🟠 Subset area : the polygons drawn on the map 🟠
  # Kept here from the events of the draw toolbar, by id of the drawn polygon, instead of the value returned by editMod,
  # which does not follow the edits and keeps failing ("should be of type 'Feature'") after some deletions
  drawn_features <- reactiveVal(list())

  set_drawn_feature <- function(feature, new) {
    features <- drawn_features()
    id <- as.character(feature$properties$`_leaflet_id`)
    if (new || id %in% names(features)) features[[id]] <- feature # An edit only replaces a drawn polygon
    drawn_features(features)
  }

  observeEvent(input[["map_draw_module-map_draw_new_feature"]], set_drawn_feature(input[["map_draw_module-map_draw_new_feature"]], new = TRUE))
  observeEvent(input[["map_draw_module-map_draw_edited_features"]], set_drawn_feature(input[["map_draw_module-map_draw_edited_features"]], new = FALSE))

  observeEvent(input[["map_draw_module-map_draw_deleted_features"]], {
    features <- drawn_features()
    features[[as.character(input[["map_draw_module-map_draw_deleted_features"]]$properties$`_leaflet_id`)]] <- NULL
    drawn_features(features)
  })

  drawn_area_reactive <- reactive({
    if (length(drawn_features()) == 0) return(NULL)
    st_read(jsonlite::toJSON(list(type = "FeatureCollection", features = unname(drawn_features())), auto_unbox = TRUE, digits = NA), quiet = TRUE)
  })

  # 🟣 Forest list 🟣
  output$forest_list <- renderUI({
    req(data_dir)
    radioButtons(
      inputId = "forest",
      label = "Choose the forest where to peform segmentation :",
      choices = list.files(paste0(data_dir, "/metrics")),
      selected = character(0),
      width = "100%",
    )
  })

  # 🟠 Reactive ctg 🟠
  ctg_reactive <- reactive({
    req(input$forest, data_dir)

    st_read(paste0(data_dir, "/shapefiles/", input$forest, "/ctg.shp"), quiet = TRUE)
  })

  # 🟠 Update ctg 🟠
  observe({
    req(ctg_reactive())

    ctg_reactive()%>%
      st_buffer(1) %>%
      st_union() %>%
      st_transform(4326) -> ctg_clean

    bbox <- st_bbox(ctg_clean)

    leafletProxy("map_draw_module-map") %>%
      fitBounds(bbox[["xmin"]], bbox[["ymin"]], bbox[["xmax"]], bbox[["ymax"]]) %>%
      addPolygons(data = ctg_clean,
                  layerId = "ctg", # Replaces the ctg of the previous forest
                  color = "white",
                  weight = 2,
                  fillOpacity = 0,
                  options = pathOptions(pmIgnore = TRUE)) # Not editable with the draw toolbar

  })

  # 🟠 Read metrics informations 🟠
  metrics_infos_reactive <- reactive({
    req(input$forest, data_dir)
    list.files(paste0(data_dir, "/metrics/", input$forest), full.names = TRUE) %>%
      read_metrics()
  })

  # 🟠 Metrics available for segmentation and summary 🟠
  metric_choices_reactive <- reactive({
    metrics_infos_reactive() %>%
      dplyr::filter(resolution == 20, type %in% c("lidar", "dendro", "sentinel2")) %>%
      dplyr::pull(name)
  })

  # 🟣 Metric list 🟣
  output$segmentation_metrics_list <- renderUI({
    selectizeInput(
      inputId = "segmentation_metrics",
      label = "Choose 3 to 8 metrics to peform segmentation :",
      choices = metric_choices_reactive(),
      selected = c("z_p95", "z_above2", "z_skew"),
      multiple = TRUE,
      width = "100%",
      options = list(
        plugins = list('remove_button'),
        create = TRUE,
        persist = TRUE,
        maxItems = 8
      )
    )
  })

  # 🟣 Summary metrics list 🟣
  output$summary_metrics_list <- renderUI({
    selectizeInput(
      inputId = "summary_metrics",
      label = "Choose summary metrics :",
      choices = metric_choices_reactive(),
      selected = c("vmerch_ha", "qmdbh", "dens", "ba_ha"),
      multiple = TRUE,
      width = "100%",
      options = list(
        'plugins' = list('remove_button'),
        'create' = TRUE,
        'persist' = TRUE
      )
    )
  })

  # 🟣 Mask list 🟣
  output$masks_list <- renderUI({
    req(input$forest, data_dir)

    possibles_masks <- c("roads.shp", "waterbodies.shp")
    shp_lists <- list.files(paste0(data_dir, "/shapefiles/", input$forest))
    masks_available <- shp_lists[shp_lists %in% possibles_masks]
    masks_available <- sub(".shp", "", masks_available)

    checkboxGroupInput("masks",
                       "Choose the masks to peform segmentation :",
                       choices = setNames(masks_available, tools::toTitleCase(masks_available)),
                       selected = c("roads", "waterbodies"))
  })

  # 🟠 Background computation state 🟠
  run_state <- reactiveValues(process = NULL,
                              progress = NULL,
                              segmentation_wd = NULL,
                              name = NULL)

  stop_run <- function() {
    if (!is.null(run_state$progress)) run_state$progress$close()
    run_state$process <- NULL
    run_state$progress <- NULL
    shinyjs::enable("run")
    shinyjs::hide("cancel")
    shinyjs::hide("run_log")
  }

  # 🟠 Compute enhanced forest resources inventory polygons 🟠
  observeEvent(input$run, run_logged("Compute", session, on_error = function() {
    # Remove the output folder if nothing was written in it, and reset the buttons
    segmentation_wd <- isolate(segmentation_wd_reactive())
    if (dir.exists(segmentation_wd) && length(list.files(segmentation_wd)) == 0) unlink(segmentation_wd, recursive = TRUE)
    if (!is.null(isolate(run_state$process)) && isolate(run_state$process)$is_alive()) isolate(run_state$process)$kill_tree()
    stop_run()
  }, {

    write_log("Compute clicked | forest : ", input$forest, " | name : ", input$name,
              " | segmentation metrics : ", paste(input$segmentation_metrics, collapse = ", "),
              " | summary metrics : ", paste(input$summary_metrics, collapse = ", "),
              " | masks : ", paste(input$masks, collapse = ", "),
              " | thresh / spec / spat : ", input$grm_thresh, " / ", input$grm_spec, " / ", input$grm_spat,
              " | subset area drawn : ", !is.null(drawn_area_reactive()))

    segmentation_wd <- segmentation_wd_reactive()
    otb_dir <- find_otb_dir(app_dir)

    # 🟢 Conditions 🟢
    if (!check_inputs(c(common_checks(), list(
      "Output name can only contain letters (without accents), numbers, '-' and '_'." = !grepl("^[A-Za-z0-9_-]+$", input$name),
      "This segmentation already exist." = file.exists(paste0(segmentation_wd, "/data.gpkg")),
      "Choose at least 3 segmentation metrics." = length(input$segmentation_metrics) < 3,
      "Threshold must be greater than 0 and lower or equal to 100." = !isTruthy(input$grm_thresh) || input$grm_thresh <= 0 || input$grm_thresh > 100,
      "Weight of spectral homogeneity must be greater than 0 and lower or equal to 1." = !isTruthy(input$grm_spec) || input$grm_spec <= 0 || input$grm_spec > 1,
      "Weight of spatial homogeneity must be greater than 0 and lower or equal to 1." = !isTruthy(input$grm_spat) || input$grm_spat <= 0 || input$grm_spat > 1,
      "Orfeo ToolBox (OTB-9.1.0-Win64) was not found in the softwares folder of the app." = length(otb_dir) == 0)))) return()

    # 🟢 Get epsg from dem 🟢
    metrics_infos_reactive() %>%
      filter(name == "dem") %>%
      pull(path) %>%
      rast() %>%
      st_crs() -> epsg

    # 🟢 Subset area 🟢
    extraction_area <- NULL
    if(!is.null(drawn_area_reactive())){
      drawn_area_reactive() %>%
        st_transform(epsg) -> extraction_area

      ctg_reactive() %>%
        st_transform(epsg) -> ctg

      if(!any(st_intersects(ctg, extraction_area, sparse = FALSE))){
        showNotification("Subset area is outside of catalog, please place area within catalog or remove it.", type = "message", duration = 15, session = session)
        return()
      }

      write_log("Subset area | features : ", nrow(extraction_area), " | bbox : ", paste(round(sf::st_bbox(extraction_area)), collapse = ", "),
                " | columns : ", paste(names(extraction_area), collapse = ", "))
    } else {
      showNotification("No subset area selected, the whole forest management unit will be processed. This can take a long time.", type = "warning", duration = 30, session = session)
    }

    # 🟢 Create wd 🟢
    dir.create(segmentation_wd, recursive = TRUE)
    write_log("Output folder created : ", segmentation_wd)

    # 🟢 Launch computation in background 🟢
    memory <- memory_budget()
    write_log("Memory (MB) | OTB : ", memory$ram_mb, " | GDAL cache : ", memory$gdal_cache_mb)

    params <- list(data_dir = data_dir,
                   forest = input$forest,
                   segmentation_wd = segmentation_wd,
                   segmentation_metrics = input$segmentation_metrics,
                   summary_metrics = input$summary_metrics,
                   masks = input$masks,
                   thresh = input$grm_thresh,
                   spec = input$grm_spec,
                   spat = input$grm_spat,
                   extraction_area = extraction_area,
                   otb_dir = otb_dir,
                   ram_mb = memory$ram_mb,
                   gdal_cache_mb = memory$gdal_cache_mb)

    run_state$process <- callr::r_bg(function(app_dir, p) {
                                       source(paste0(app_dir, "/R/pipeline.R"))
                                       run_efri_pipeline(p)
                                     },
                                     args = list(app_dir = app_dir, p = params),
                                     stdout = paste0(segmentation_wd, "/log.txt"),
                                     stderr = "2>&1",
                                     supervise = TRUE)
    write_log("Background computation started | pid : ", run_state$process$get_pid())

    run_state$segmentation_wd <- segmentation_wd
    run_state$name <- input$name
    run_state$progress <- shiny::Progress$new(session, min = 0, max = n_steps)
    run_state$progress$set(value = 0, message = "Starting computation")

    shinyjs::disable("run")
    shinyjs::show("cancel")
    shinyjs::show("run_log")
  }))

  # 🟠 Follow background computation 🟠
  observe(run_logged("Follow computation", session, on_error = stop_run, {
    req(run_state$process)
    invalidateLater(1000)

    # Last step written in the log file of the segmentation (==== Step 1/7 : Read metrics ====)
    log_file <- paste0(run_state$segmentation_wd, "/log.txt")
    if(file.exists(log_file)){
      steps <- grep("^==== Step [0-9]+/[0-9]+ : .* ====$", readLines(log_file, warn = FALSE), value = TRUE)
      if(length(steps) != 0){
        step <- as.numeric(sub("^==== Step ([0-9]+)/.*$", "\\1", tail(steps, 1)))
        run_state$progress$set(value = step - 0.5,
                               message = gsub("^==== | ====$", "", tail(steps, 1)))
      }
    }

    if(run_state$process$is_alive()) return()

    result <- tryCatch(run_state$process$get_result(), error = function(e) e)

    if(inherits(result, "error")){
      message <- if (!is.null(result$parent)) conditionMessage(result$parent) else conditionMessage(result)
      cat(c("Failed : ", message),
          file = paste0(run_state$segmentation_wd, "/metadata.txt"),
          append = TRUE,
          sep = "\n")
      write_log("Computation failed : ", message)
      showNotification(paste0("The computation failed : ", message, " See log.txt in the output folder for details."),
                       type = "error", duration = NULL, session = session)
    } else {
      write_log("Computation done | polygons : ", result$n_polygons, " | elapsed time : ", result$elapsed_time)
      showNotification(paste0("Done after ", result$elapsed_time, ". A total of ", result$n_polygons, " polygons created for segmentation named ", run_state$name, "."),
                       type = "message", duration = NULL, session = session)
    }

    stop_run()
  }))

  # 🟠 Last lines of the log 🟠
  output$run_log <- renderText({
    req(run_state$process)
    invalidateLater(1000)

    log_file <- paste0(run_state$segmentation_wd, "/log.txt")
    if(!file.exists(log_file)) return("")
    paste(tail(readLines(log_file, warn = FALSE), 8), collapse = "\n")
  })

  # 🟣 Cancel computation 🟣
  observeEvent(input$cancel, {
    req(run_state$process)

    run_state$process$kill_tree()
    unlink(run_state$segmentation_wd, recursive = TRUE)
    write_log("Computation cancelled : ", run_state$segmentation_wd)
    showNotification(paste0("Computation of segmentation named ", run_state$name, " cancelled."), type = "message", duration = 15, session = session)

    stop_run()
  })

  # 🟠 Stop computation (and app in desktop mode) when the browser is closed 🟠
  session$onSessionEnded(function() {
    process <- isolate(run_state$process)
    if (!is.null(process) && process$is_alive()) process$kill_tree()
    if (desktop_mode) stopApp()
  })

  # 🟠 Add Segmentation to map 🟠
  segmentation_ids <- reactiveVal(character(0)) # layerId of the segmentation polygons on the map

  observeEvent(input$add_segmentation, {

    data_file <- paste0(segmentation_wd_reactive(), "/data.gpkg")

    # 🟢 Conditions 🟢 (a failed computation never writes the segmentation_data_imputed layer)
    if (!check_inputs(c(common_checks(), list(
      "This segmentation doesn't exist." = !dir.exists(segmentation_wd_reactive()),
      "This segmentation is not completed." = !file.exists(data_file) || !"segmentation_data_imputed" %in% st_layers(data_file)$name)))) return()

    st_read(dsn = data_file,
            layer = "segmentation_data_imputed",
            quiet = T) %>%
      st_transform(4326) -> segmentation

    # Popup : "colname: value<br>" for each column
    attrs <- sf::st_drop_geometry(segmentation)
    popup_text <- do.call(paste0, Map(function(name, value) paste0("<b>", name, ":</b> ", value, "<br>"), names(attrs), attrs))

    bbox <- st_bbox(segmentation)

    # The polygons get a layerId, not a group : the draw toolbar can delete the polygons of a group, even with pmIgnore
    ids <- paste0("segmentation_", seq_len(nrow(segmentation)))

    leafletProxy("map_draw_module-map") %>%
      fitBounds(bbox[["xmin"]], bbox[["ymin"]], bbox[["xmax"]], bbox[["ymax"]]) %>%
      removeShape(segmentation_ids()) %>% # Segmentation added before
      addPolygons(data = segmentation,
                  layerId = ids,
                  fillOpacity = 0.05,
                  color = "red",
                  weight = 1,
                  popup = popup_text,
                  options = pathOptions(pmIgnore = TRUE)) # Not editable with the draw toolbar

    segmentation_ids(ids)
  })
}

# Run the application
shinyApp(ui = ui, server = server)
