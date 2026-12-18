#' Generate spatial plots of study data
#'
#' @description
#' Generates point, surface or hexagon plots of spatial study data
#' using statistics calculated on the DataSHIELD server.
#'
#' @param D Character string specifying the server-side distance matrix.
#' @param study Character string specifying the server-side study data.
#' @param mapping Character string specifying the cell-to-matrix row mapping.
#' @param pos Character string specifying the spatial coordinates object.
#' @param basemap Character string specifying the basemap object.
#' @param area Character string specifying the geographical area.
#'   Default is "east".
#' @param case_var Character string specifying the binary case indicator,
#'   where 1 represents cases and 0 represents negative observations.
#'   Default is "case".
#' @param h Gaussian kernel bandwidth in metres. Default is 400.
#' @param statistic Character string specifying the statistic to display.
#'   Available options by plot shape are:
#'   \itemize{
#'     \item Point: "status", "count".
#'     \item Surface: "risk", "intensity", "prevalence".
#'     \item Hexagon: "count", "prevalence".
#'   }
#'   Default is "risk".
#' @param shape Character string specifying the plot type:
#'   "point", "surface" or "hexagon". Default is "surface".
#' @param min_count Minimum number of relevant observations within
#'   the bandwidth distance for retaining a surface grid point.
#'   Default is 5.
#' @param xmin Minimum x coordinate of the study window.
#' @param ymin Minimum y coordinate of the study window.
#' @param xmax Maximum x coordinate of the study window.
#' @param ymax Maximum y coordinate of the study window.
#' @param do.checks Logical value indicating whether input object
#'   checks are performed. Default is TRUE.
#' @param datasources A list of DataSHIELD connection objects.
#'
#' @details
#' Spatial coordinates are expressed in metres (EPSG:27700).
#' The displayed area extends 1 km beyond the study window.
#' Surface statistics are calculated using Gaussian kernel smoothing
#' on a 50 m grid.
#'
#' @return A ggplot object generated using the results from the
#'   first DataSHIELD server.
#'
#' @note The function requires further disclosure-control assessment
#'   before use with confidential participant data.
#'
#' @examples
#' \dontrun{
#' ds.spatialPlot(
#'   "D_object",
#'   "study1_object",
#'   "mapping_object",
#'   "pos_object",
#'   "basemap_object",
#'   area = "east",
#'   case_var = "case",
#'   h = 800,
#'   statistic = "risk",
#'   shape = "surface",
#'   min_count = 5,
#'   xmin = 334000,
#'   ymin = 388500,
#'   xmax = 339000,
#'   ymax = 393500,
#'   datasources = conns
#' )
#' }
#'
#' @export
#' 
#' 
ds.spatialPlot <- function(    
    D,
    study,
    mapping,
    pos,
    basemap,
    area = "east",
    case_var = "case",
    h = 400,
    statistic = "risk",
    shape = "surface",
    min_count = 5,
    xmin = 334000, 
    ymin = 388500, 
    xmax = 339000, 
    ymax = 393500, 
    do.checks = TRUE,
    datasources){

  if(is.null(datasources)){
    datasources <- datashield.connections_find()
  }
  
  # ensure datasources is a list of DSConnection-class
  if(!(is.list(datasources) && all(unlist(lapply(datasources, function(d) {methods::is(d,"DSConnection")}))))){
    stop("The 'datasources' were expected to be a list of DSConnection-class objects", call.=FALSE)
  }
  
  if(is.null(D)){
    stop("Please provide the input vector 'D'!", call.=FALSE)
  }
  
  if(is.null(study)){
    stop("Please provide the input vector 'study'!", call.=FALSE)
  }
  
  if(is.null(mapping)){
    stop("Please provide the input vector 'study'!", call.=FALSE)
  }
  
  
  if(is.null(pos)){
    stop("Please provide the input vector 'study'!", call.=FALSE)
  }
  
  if(is.null(basemap)){
    stop("Please provide the input vector 'study'!", call.=FALSE)
  }
  
  if(do.checks){
    
    # check if the input objects are defined in all the studies
    isDefined(datasources, D)
    isDefined(datasources, study)
    isDefined(datasources, mapping)
    isDefined(datasources, pos)
    isDefined(datasources, basemap)
   
    
    # call the internal function that checks the input object is of the same class in all studies.
    typ1 <- checkClass(datasources, D)
    typ2 <- checkClass(datasources, study)
    typ3 <- checkClass(datasources, mapping)
    typ4 <- checkClass(datasources, pos)
    typ5 <- checkClass(datasources, basemap)
  }
  
  if (!all(vapply(list(h, min_count, xmin, xmax, ymin, ymax),
                  is.numeric, logical(1)))) {
    stop("h, min_count, xmin, xmax, ymin and ymax must be numeric.")
  }
  
  
  # Set the study window in map coordinates (EPSG:27700 metres) and keep rows
  # displayed within 1 km of it. The view must lie inside the basemap.
  window <- c(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax)
  view <- window + c(-1000, -1000, 1000, 1000)
  
  

  calltext <- paste0(
    "spatialPlotDS(", D, ",", study, ",", mapping, ",", pos, ",",
    basemap, ",",
    encodeString(area, quote = '"'), ",",
    encodeString(case_var, quote = '"'), ",",
    h, ",",
    encodeString(statistic, quote = '"'), ",",
    min_count, ",",
    xmin, ",",
    ymin, ",",
    xmax, ",",
    ymax, ")"
  )
  
  output <- DSI::datashield.aggregate(datasources, as.symbol(calltext))
  
  basemap <- output[[1]]$basemap
  cases <- output[[1]]$cases
  negatives <- output[[1]]$negatives
  by_row <- output[[1]]$by_row
  surface <- output[[1]]$surface
  
  
  blues <- c("#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b")
  diverging <- c("#104281", "#3987e5", "#f0efec", "#e34948", "#8f1d1d")
  map_base <- function() {
    bar_x <- view[["xmin"]] + 300
    bar_y <- view[["ymin"]] + 300
    ggplot() +
      annotation_raster(basemap$img, basemap$xmin, basemap$xmax, basemap$ymin, basemap$ymax) +
      annotate("rect", xmin = window[["xmin"]], xmax = window[["xmax"]],
               ymin = window[["ymin"]], ymax = window[["ymax"]],
               fill = NA, colour = "grey55", linetype = "dashed", linewidth = 0.3) +
      annotate("segment", x = bar_x, xend = bar_x + 1000, y = bar_y, yend = bar_y, linewidth = 0.8) +
      annotate("text", x = bar_x + 500, y = bar_y + 110, label = "1 km", size = 3) +
      coord_equal(xlim = view[c("xmin", "xmax")], ylim = view[c("ymin", "ymax")], expand = FALSE) +
      theme_void()
  }
  
  # Plots 
  
  if (shape == "point") {
    
    if (statistic %in% c("status","risk") ) {
      
  p <- map_base() +
    geom_point(data = cases, aes(x, y, colour = "case"), shape = 17, size = 2.2) +
    scale_colour_manual(values = c(case = "#eb6834", negative = "#2a78d6"), name = NULL) + 
    geom_point(data = negatives, aes(x, y, colour = "negative"), size = 1.4) 
    
    } else if (statistic == "count") {
      
  p <-  map_base() +
    geom_point(data = by_row[cases == 0], aes(x, y), colour = "#2a78d6", size = 0.5) +
    geom_point(data = by_row[cases > 0], aes(x, y, size = cases), colour = "#eb6834", alpha = 0.75) +
    scale_size_area(max_size = 4, breaks = c(1, 10, 100), name = "cases")
  
    } else {
      stop("Invalid statistic for point plot")
    }
    
  } else if (shape == "surface") {
  
  
  # Common surface plot
  p <- map_base() +
    geom_raster(data = surface, aes(x, y, fill = value),
                alpha = 0.5)
  
  if (statistic == "risk") {
    
    p <- p + scale_fill_gradientn(
      colours = diverging,
      limits = c(-log(4), log(4)),
      oob = scales::squish,
      name = "log relative risk"
    )
    
  } else if (statistic == "intensity") {
    
    p <- p + scale_fill_gradientn(
      colours = blues,
      name = "cases per km²"
    )
    
  } else if (statistic == "prevalence") {
    
    p <- p + scale_fill_gradientn(
      colours = blues,
      limits = c(0.15, 0.45),
      oob = scales::squish,
      name = "prevalence"
    )
    
  } else {
    stop("Invalid statistic for surface plot")
  }
  
  } else if (shape == "hexagon") {
    
    if (statistic == "count") {
  p <- map_base() +
    stat_summary_hex(data = cases, aes(x, y, z = 1), fun = sum, binwidth = 500,
                     alpha = 0.55, colour = "white") +
    stat_summary_hex(data = cases, aes(x, y, z = 1, label = after_stat(value)), fun = sum,
                     binwidth = 500, geom = "text", size = 2.4) +
    scale_fill_gradientn(colours = blues, name = "cases")
  
  
  p <- map_base() +
    stat_summary_hex(
      data = cases,
      aes(x, y, z = 1),
      fun = sum,
      binwidth = 500,
      alpha = 0.55,
      colour = "white"
    ) +
    scale_fill_gradientn(colours = blues, name = "cases")
  
    } else if (statistic == "prevalence") {
      
      study <- rbind(cases, negatives)
      
      p <- map_base() +
        stat_summary_hex(
          data = study,
          aes(x, y, z = case),
          fun = mean,
          binwidth = 250,
          alpha = 0.55,
          colour = "white"
        ) +
        scale_fill_gradientn(
          colours = blues,
          limits = c(0.15, 0.45),
          oob = scales::squish,
          name = "prevalence"
        )
      
    } else {
      stop("Invalid statistic for hexagon plot")
    }
    
  } else {
    stop("Invalid plot shape")
  }

  return(p)
  
}
