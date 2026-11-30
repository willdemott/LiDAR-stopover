# Stopover intensity vs LiDAR-derived forest structure: STATION MODELS (run after stopover_lidar_covariates.R)
# One VIR GAM per season for each of the most-sampled radar stations, fitted to that station's cells only (the cells whose VIR comes from that radar)
# Product: two plotly figures (spring, autumn) of predicted VIR vs each covariate, each with a dropdown to choose the station
# Model cells, covariates, and formula as in stopover_lidar_model.R, without the station random effect (one station per model)

###################################################################
# Load Packages
{
  library(mgcv)
  library(tidyverse)
  library(plotly)
}



##################################################################
# SETUP: folder, stations, season colors, covariates, and the model formula
{
  # Folder with the stacked raster (stack_300m.tif)
  out_dir <- "C:/Users/willd/Desktop/Everything/WLFW Project/LiDAR-stopover/"
  
  # Stations with their own models: every radar in the stack, and the fewest model cells a station needs (11 smooths with k = 20 need well over 1,000 cells)
  stations <- c("KAKQ", "KBGM", "KBOX", "KCCX", "KCXX", "KDIX", "KENX", "KFCX", "KGYX", "KJKL", "KLWX", "KOKX", "KPBZ", "KRLX", "KTYX")
  min_station_cells <- 1000  
  cols <- c(spring = "#1b9e77", autumn = "#d95f02")
  
  # Covariates: column name = panel label
  covs <- c(p95 = "Canopy height p95 (m)", 
            rumple = "Rumple index",
            fhd = "Vertical diversity FHD (point density-adjusted)", 
            sdfhd = "SD of FHD (point density-adjusted)",
            nrd = "Shrub layer NRD (share of 0-2 m returns at 1-2 m)",
            ftdiv = "Forest-type Diversity",
            chili = "Heat load, CHILI (cool to warm)",
            waterdist = "Distance to water (m)", 
            edgedist = "Distance to forest edge (m)",
            beamagl = "Radar beam height above ground (m)", 
            elev = "Elevation (m)")
  
  # Formula: habitat class + one smooth per covariate (k = 20) + canopy height x vertical diversity (as in stopover_lidar_model.R, without s(station))
  fml <- as.formula(paste("vir ~ ftype +", paste0("s(", names(covs), ", k = 20)", collapse = " + "), "+ ti(p95, fhd)"))
}



##################################################################
# LOAD DATA: VIR model cells of each season (as in stopover_lidar_model.R), listed stations only
{
  # Point density adjustment (as in stopover_lidar_model.R): the part of y predicted by point density removed and the mean added back
  adj_pd <- function(y, pd) y - fitted(bam(y ~ s(pd))) + mean(y)
  
  # Stacked raster (stopover_lidar_covariates.R): 300 m covariates and responses; habitat class and station as labeled classes
  stk <- terra::rast(paste0(out_dir, "stack_300m.tif"))
  
  # One table per season: cells with every covariate and response (suffix _<season> dropped), FHD and SD of FHD adjusted over all cells (as in the main models), then VIR > 0 cells of the listed stations
  dat <- lapply(c(spring = "spring", autumn = "autumn"), function(s) {
    terra::as.data.frame(stk[[c(names(covs), "pd", "ftype", "station", paste0(c("vir_", "hot_", "nyr_"), s))]], na.rm = T) %>%
      rename_with(function(n) sub(paste0("_", s, "$"), "", n)) %>%
      mutate(fhd = adj_pd(fhd, pd), sdfhd = adj_pd(sdfhd, pd)) %>%
      filter(vir > 0, station %in% stations)
  })
  
  # Check: model cells per station and season
  bind_rows(dat, .id = "season") %>% count(station, season) %>% print()
}



##################################################################
# MODELS: one GAM per station and season (Gamma, log link; fREML, discrete), named e.g. "KBGM spring"
{
  # One run per station and season with at least min_station_cells cells; stations = the stations that got a model (used by the figures below)
  runs <- expand.grid(season = names(dat), station = stations, stringsAsFactors = F) %>%
    mutate(model = paste(station, season),
           cells = mapply(function(s, st) sum(dat[[s]]$station == st), season, station)) %>%
    filter(cells >= min_station_cells)
  print(runs)
  stations <- unique(runs$station)
  mods <- lapply(1:nrow(runs), function(i) {
    bam(fml, family = Gamma(link = "log"), data = filter(dat[[runs$season[i]]], station == runs$station[i]), method = "fREML", discrete = T)
  }) %>%
    setNames(runs$model)
}



##################################################################
# FOREST TYPE CONTRASTS: VIR ratio of each habitat class vs 801 within each station model (two otherwise identical cells at the station's covariate means), saved for the station consistency figures of stopover_lidar_model.R
# Classes with fewer than min_cells model cells at a station (and stations without enough 801 cells) are left out: too few cells for a stable estimate
{
  min_cells <- 100
  ftc_st <- lapply(names(mods), function(mn) {
    m <- mods[[mn]]
    n <- table(m$model$ftype)
    base <- grep("^801 ", names(n), value = T)
    lv <- setdiff(names(n)[n >= min_cells], base)
    if (length(base) == 0 || n[[base]] < min_cells || length(lv) == 0) return(NULL)
    # Row 1 = 801, then one row per other class; every covariate at the station's mean
    nd <- m$model[rep(1, length(lv) + 1), ]
    for (u in names(covs)) nd[[u]] <- mean(m$model[[u]])
    nd$ftype <- factor(c(base, lv), levels = levels(m$model$ftype))
    # Each class minus 801 on the link scale, its SE, back-transformed with exp
    X <- predict(m, nd, type = "lpmatrix")
    X <- sweep(X[-1, , drop = F], 2, X[1, ])
    est <- drop(X %*% coef(m))
    se <- sqrt(rowSums((X %*% vcov(m)) * X))
    data.frame(station = word(mn, 1), season = word(mn, 2), term = lv, est = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))
  }) %>%
    bind_rows()
  write.csv(ftc_st, paste0(out_dir, "station_types.csv"), row.names = F)
}



##################################################################
# CURVES: predicted VIR vs each covariate, one curve per model and covariate
# Each curve: the covariate over its 5th-95th percentile, every other covariate at its mean, the most common habitat class (all from that model's cells); band = 95% CI of the predicted mean VIR
{
  grid <- expand.grid(covariate = names(covs), model = names(mods), stringsAsFactors = F)
  eff <- lapply(1:nrow(grid), function(i) {
    m <- mods[[grid$model[i]]]
    v <- grid$covariate[i]
    # Typical cell (every covariate at its mean, the most common habitat class) repeated 100 times, then v over its 5th-95th percentile
    nd <- m$model %>%
      summarise(across(all_of(names(covs)), mean), ftype = factor(names(which.max(table(ftype))), levels(ftype))) %>%
      slice(rep(1, 100))
    nd[[v]] <- seq(quantile(m$model[[v]], 0.05), quantile(m$model[[v]], 0.95), length.out = 100)
    # Prediction and its SE on the log scale, back-transformed to VIR (exp)
    p <- predict(m, nd, se.fit = T)
    data.frame(model = grid$model[i], covariate = v, x = nd[[v]], est = exp(p$fit), lo = exp(p$fit - 1.96 * p$se.fit), hi = exp(p$fit + 1.96 * p$se.fit))
  }) %>%
    bind_rows() %>%
    mutate(season = word(model, 2))
  
  # Station curves saved for the station overlay and effect size figures of stopover_lidar_model.R
  write.csv(eff, paste0(out_dir, "station_curves.csv"), row.names = F)
}

mapviewOptions(basemaps = c("Esri.WorldGrayCanvas", "OpenStreetMap", "Esri.WorldImagery", "OpenTopoMap"))

##################################################################
# FIGURES, one per season: predicted VIR vs each covariate (one panel per covariate) for the station chosen in the dropdown,
# and a map (bottom right panel) of the full sampling area that colors the chosen station's cells
{
  # Map points: every cell of the stack with a station, thinned to one point per 10 km (cell centers rounded to 10 km) to keep the small map light,
  # then converted to longitude/latitude (the map needs degrees)
  stmap <- terra::as.data.frame(stk[["station"]], xy = T, na.rm = T) %>%
    distinct(x = round(x, -4), y = round(y, -4), station = as.character(station))
  stmap[c("lon", "lat")] <- terra::project(cbind(stmap$x, stmap$y), from = terra::crs(stk), to = "EPSG:4326")
  
  for (s in names(cols)) {
    # Map: all cells in grey (full sampling area, always shown) and each listed station's cells in the season's color (trace name = station, shown with its button),
    # on Esri's World Light Gray Canvas tiles (= Esri.WorldGrayCanvas in mapview; no API key) drawn below the points;
    # domain and subplot are set so subplot() moves the map into its panel; zoom: higher = closer
    map <- plot_ly(stmap, lon = ~lon, lat = ~lat, type = "scattermapbox", subplot = "mapbox", mode = "markers", name = "All stations",
                   marker = list(color = "grey", size = 4), showlegend = F) %>%
      add_trace(data = filter(stmap, station %in% stations), name = ~station, marker = list(color = cols[[s]], size = 4)) %>%
      layout(mapbox = list(domain = list(x = c(0, 1), y = c(0, 1)), style = "white-bg", zoom = 4,
                           center = list(lon = mean(range(stmap$lon)), lat = mean(range(stmap$lat))),
                           layers = list(list(below = "traces", sourcetype = "raster",
                                              source = list("https://server.arcgisonline.com/ArcGIS/rest/services/Canvas/World_Light_Gray_Base/MapServer/tile/{z}/{y}/{x}")))))
    # One panel per covariate: a curve and its 95% CI band per station (trace name = model, e.g. "KBGM spring"), in the season's color; the map as the 12th panel (bottom right)
    fig <- lapply(names(covs), function(v) {
      filter(eff, covariate == v, season == s) %>%
        plot_ly(x = ~x, name = ~model, color = I(cols[[s]]), showlegend = F) %>%
        add_ribbons(ymin = ~lo, ymax = ~hi, alpha = 0.2, line = list(width = 0)) %>%
        add_lines(y = ~est) %>%
        layout(xaxis = list(title = list(text = covs[[v]])))
    }) %>%
      c(list(map)) %>%
      subplot(nrows = 3, titleX = T, margin = c(0.03, 0.03, 0.03, 0.09))
    
    # Name of each trace (model, station, or "All stations"), used to show one station's traces at a time
    nm <- sapply(plotly_build(fig)$x$data, function(t) t$name)
    
    # First station shown at the start; dropdown = one button per station (shows that station's curves and map cells, hides the rest; the grey map layer stays on)
    fig %>%
      style(visible = F, traces = which(!startsWith(nm, stations[1]) & nm != "All stations")) %>%
      layout(title = list(text = paste0(s, ": predicted VIR (typical cell of the station; band = 95% CI)")),
             updatemenus = list(list(x = 0, y = 1.08, xanchor = "left", buttons = lapply(stations, function(st) {
               list(label = st, method = "restyle", args = list("visible", startsWith(nm, st) | nm == "All stations"))
             })))) %>%
      print()
  }
}
