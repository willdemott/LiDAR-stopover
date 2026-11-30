# Stopover intensity vs LiDAR-derived forest structure: MODELING (run order 5 of 5)
# Fits GAMs to the spring and autumn model cells of stack_300m.tif (from stopover_lidar_covariates.R), then makes the effect, interaction, and forest type figures and the model stats
# vir = mean VIR (Gamma, log link); hot = 1 if hot in all 3 years of the LiDAR year +-1 (binomial); both with habitat class (ftype: FIA forest type or Shrub), one smooth per covariate, ti(p95, fhd), and a station random effect
# Yearly VIR above 7000 was already removed in stopover_lidar_covariates.R (vir_cap), before the hot cutoffs, the hot test, and the mean VIR
# Covariates are listed once (covs, in SETUP): the formulas, figures, and stats follow that list
# Pipes (%>%) read left to right: take a table, do one step, pass the result to the next step

###################################################################
# Load Packages
{
  library(mgcv)
  library(tidyverse)
  library(mapview)
}



##################################################################
# SETUP: folder, covariates, formulas, model runs, and figure settings
{
  # Folder with the stacked raster (stack_300m.tif); the model stats are written here too
  out_dir <- "C:/Users/willd/Desktop/Everything/WLFW Project/LiDAR-stopover/"
  
  mapviewOptions(basemaps = c("Esri.WorldGrayCanvas", "OpenStreetMap", "Esri.WorldImagery", "OpenTopoMap"))
  
  # Covariates: column name, axis label, and whether it is a forest-structure covariate (structure covariates get per-forest-type curves)
  covs <- tribble(
    ~name,       ~label,                                              ~structure,
    "p95",       "Canopy height\np95 (m)",                            TRUE,
    "rumple",    "Rumple index (canopy\nsurface / flat area)",        TRUE,
    "fhd",       "Vertical diversity\nFHD (point density-adjusted)",  TRUE,
    "sdfhd",     "SD of FHD\n(point density-adjusted)",               TRUE,
    "nrd",       "Shrub layer NRD: share of\n0-2 m returns at 1-2 m", TRUE,
    "chili",     "Heat load, CHILI\n(cool to warm)",                  FALSE,
    "ftdiv",     "Forest type diversity",                             FALSE,
    "waterdist", "Distance to\nwater (m)",                            FALSE,
    "edgedist",  "Distance to\nforest edge (m)",                      FALSE,
    "beamagl",   "Radar beam height\nabove ground (m)",               FALSE,
    "elev",      "Elevation (m)",                                     FALSE)
  
  # Formulas: habitat class (fixed effect) + one smooth per covariate (k = 20) + canopy height x vertical diversity interaction + station random effect
  rhs <- paste("ftype +", paste0("s(", covs$name, ", k = 20)", collapse = " + "), "+ ti(p95, fhd) + s(station, bs = 're')")
  fml <- list(vir = as.formula(paste("vir ~", rhs)), hot = as.formula(paste("hot ~", rhs)))
  fam <- list(vir = Gamma(link = "log"), hot = binomial())
  print(fml)
  
  # Model runs: one row per season and response; model name = "season response"
  runs <- expand.grid(response = c("vir", "hot"), season = c("spring", "autumn"), stringsAsFactors = F) %>%
    mutate(model = paste(season, response))
  
  # Habitat classes (first word of the class label: FIA forest type code, or Shrub): base class of the figures, and the classes with their own curves in the forest type curves
  base_code <- "801"
  type_codes <- c("801", "503", "515", "Shrub")
  
  # Response labels, and season colors (colorblind-friendly)
  ylab <- c(vir = "Predicted VIR", hot = "P(hot all 3 years)")
  cols <- c(spring = "#1b9e77", autumn = "#d95f02")
  
  # Covariates of the station overlay figures (all to start; narrow to the strongest after the effect size figure, e.g. c("edgedist", "p95", "nrd"))
  key_covs <- covs$name
  # Forest types of the forest-type overlay figures (codes as in forest_curves.csv; 26 lines in one panel is unreadable, so keep a few)
  key_types <- c("801", "503", "515", "502", "702", "167", "Shrub")
}



##################################################################
# LOAD DATA: model dataframes from the stacked raster (ftype and station read as factors), FHD and SD of FHD adjusted for point density, and the forest type groups of the per-type curves
{
  # Point density adjustment: the part of y predicted by point density (a smooth fit across the model cells) removed and the mean added back, so a value says how a cell compares with cells of the same point density (pd itself is not a model covariate)
  adj_pd <- function(y, pd) y - fitted(bam(y ~ s(pd))) + mean(y)
  
  # Stacked raster (stopover_lidar_covariates.R): 300 m covariates and the responses vir_<season>, hot_<season>, nyr_<season>; forest type and station as labeled classes
  stk <- terra::rast(paste0(out_dir, "stack_300m.tif"))
  
  # Model dataframes, one per season = cells with every model covariate, point density, forest type, station, and that season's responses
  # ft3 = listed class or Other (first word of the label: e.g. "800", "Shrub"), ordered with Other first (s(v, by = ft3) then adds one difference curve per listed class to the shared curve)
  dat <- lapply(c(spring = "spring", autumn = "autumn"), function(s) {
    terra::as.data.frame(stk[[c(covs$name, "pd", "raddist", "year", "ftype", "station", paste0(c("vir_", "hot_", "nyr_"), s))]], xy = T, na.rm = T) %>%
      rename_with(function(n) sub(paste0("_", s, "$"), "", n)) %>%
      mutate(fhd = adj_pd(fhd, pd),
             sdfhd = adj_pd(sdfhd, pd),
             ft3 = ordered(if_else(sub(" .*", "", ftype) %in% type_codes, sub(" .*", "", ftype), "Other"), levels = c("Other", type_codes)))  
  })
  
  # Full label of the base class, e.g. "801 Sugar maple/beech/yellow birch"
  base_type <- grep(paste0("^", base_code, " "), levels(dat$spring$ftype), value = T)
  
  # Model data of season s and response k: VIR models use cells with VIR > 0 (Gamma needs positive values; VIR is already at most 7000); hot models use cells with all 3 years tested
  model_data <- function(s, k) if (k == "vir") filter(dat[[s]], vir > 0) else filter(dat[[s]], nyr == 3)
  
  # Check: cells per season and model, hot cells, and correlations of the adjusted FHD and SD of FHD with point density (near 0)
  bind_rows(dat, .id = "season") %>%
    group_by(season) %>%
    summarise(cells = n(), vir_model = sum(vir > 0), hot_model = sum(nyr == 3), hot_1 = sum(hot[nyr == 3]),
              cor_fhd_pd = cor(fhd, pd), cor_sdfhd_pd = cor(sdfhd, pd)) %>%
    print()
  #plot(dat$spring$pd, dat$spring$fhd, pch = ".", xlab = "Point density (returns per m2)", ylab = "FHD (point density-adjusted)")
}



##################################################################
# POINT DENSITY CHECK: percentiles of the adjusted SD of FHD per point density class (should no longer shift with point density), and its map (spring)
{
  # Mapview basemap options, getting rid of watermarks
  mapviewOptions(basemaps = c("Esri.WorldGrayCanvas", "OpenStreetMap", "Esri.WorldImagery", "OpenTopoMap"))
  
  dat$spring %>%
    mutate(pd_class = cut(pd, c(0, 5, 10, 20, 30, 40, Inf))) %>%
    group_by(pd_class) %>%
    summarise(cells = n(), q05 = quantile(sdfhd, 0.05), q50 = quantile(sdfhd, 0.5), q95 = quantile(sdfhd, 0.95)) %>%
    print()
  
  # Map with decile colors, to compare with the raw map across LiDAR collection boundaries
  #sd_adj <- terra::rast(dat$spring[, c("x", "y", "sdfhd")], type = "xyz", crs = "EPSG:6350")
  #print(mapview::mapview(sd_adj, col.regions = viridisLite::turbo, at = unique(quantile(dat$spring$sdfhd, seq(0, 1, 0.1))), layer.name = "SD of FHD (point density-adjusted)", na.color = "transparent"))
}



##################################################################
# MODELS: one GAM per run (fREML, discrete), named "spring vir", "spring hot", "autumn vir", "autumn hot"
{
  mods <- lapply(1:nrow(runs), function(i) {
    bam(fml[[runs$response[i]]], family = fam[[runs$response[i]]], data = model_data(runs$season[i], runs$response[i]), method = "fREML", discrete = T)
  }) %>%
    setNames(runs$model)
  
  # Summaries (also used by MODEL STATS) and concurvity (GAM version of collinearity: near 1 = a smooth is largely explained by the other terms)
  sums <- lapply(mods, summary)
  for (m in names(mods)) {
    cat("\n=====", m, "=====\n")
    print(sums[[m]])
    print(round(concurvity(mods[[m]], full = T)["worst", ], 2))
  }
  
  # Concurvity between each pair of terms ("estimate" measure): row term explained by column term; values near 1 = the two overlap
  round(concurvity(mods[["spring vir"]], full = F)$estimate, 2)
}


##################################################################
# RESIDUAL CHECKS: which variables the residuals (the part of each cell's response the model does not explain) still follow, per model
# Spearman correlation of the residuals with every model covariate (near 0 expected, since the model already fits them; a clear value = that curve is too stiff)
# and with variables not in the model: distance to radar, direction from the radar (east-west and north-south parts), point density, LiDAR year
# Radar sector R2: share of the residual variation explained by 15-degree direction sectors of each radar (high = streaks along radials, e.g. beam blockage)
{
  # Station locations in the stack's CRS (stations.csv from stopover_lidar_gee_prep.R)
  sxy <- terra::vect(read.csv(paste0(out_dir, "stations.csv")), geom = c("lon", "lat"), crs = "EPSG:4326") %>% terra::project("EPSG:6350")
  sta <- data.frame(station = sxy$icao, sx = terra::crds(sxy)[, 1], sy = terra::crds(sxy)[, 2])
  
  # Variables not in the model
  extra <- c("raddist", "az_ew", "az_ns", "pd", "year")
  
  rc <- lapply(1:nrow(runs), function(i) {
    m <- mods[[runs$model[i]]]
    # Residuals, the cell's station location, direction from the radar (az in radians; az_ew = 1 due east, az_ns = 1 due north), and its 15-degree sector of that radar
    d <- model_data(runs$season[i], runs$response[i]) %>%
      mutate(res = residuals(m, type = "deviance"), station = as.character(station)) %>%
      left_join(sta, by = "station") %>%
      mutate(az = atan2(x - sx, y - sy),
             az_ew = sin(az),
             az_ns = cos(az),
             sector = paste(station, floor((az * 180 / pi + 180) / 15)))
    # One row per variable: Spearman correlation with the residuals; last row: R2 of the radar sectors
    data.frame(model = runs$model[i],
               variable = c(covs$name, extra, "radar sector (R2)"),
               value = c(sapply(c(covs$name, extra), function(v) cor(d$res, d[[v]], method = "spearman")),
                         summary(lm(res ~ sector, data = d))$r.squared))
  }) %>%
    bind_rows()
  
  # Table: variables (rows) x models (columns)
  rc %>% mutate(value = round(value, 3)) %>% pivot_wider(names_from = model, values_from = value) %>% print()
}


##################################################################
# RESIDUAL PLOTS: standard mgcv checks of each VIR model (QQ plot, residuals vs linear predictor, residual histogram, observed vs fitted), k check printout, and map
{
  for (mn in runs$model[runs$response == "vir"]) {
    par(mfrow = c(2, 2), oma = c(0, 0, 2, 0))                              # 2 x 2 panels, room for a title
    gam.check(mods[[mn]], pch = ".", col = adjustcolor("black", 0.2))      # deviance residuals; semi-transparent points
    mtext(mn, outer = T, font = 2)                                         # model name above the panels
  }
  par(mfrow = c(1, 1), oma = c(0, 0, 0, 0))                                # reset the plot layout
}

# Residual map of one model: thinned cells on their 900 m lattice as a raster (type = "xyz"), decile colors; blue = model too high, red = model too low
res_map <- model_data("autumn", "vir") %>%
  transmute(x, y, res = residuals(mods[["autumn vir"]], type = "deviance")) %>%
  terra::rast(type = "xyz", crs = "EPSG:6350")
print(mapview::mapview(res_map, col.regions = hcl.colors(10, "Blue-Red 3"), at = quantile(terra::values(res_map), seq(0, 1, 0.1), na.rm = T), layer.name = "Autumn VIR residual", na.color = "transparent"))




##################################################################
# PREDICTION HELPERS (used by the figures)
{
  # n rows of a typical cell of model m: every covariate at its mean, forest type 'type' (the base type unless given)
  typical <- function(m, n, type = base_type) {
    nd <- m$model[rep(1, n), ]
    for (u in covs$name) nd[[u]] <- mean(m$model[[u]])
    nd$ftype[] <- type
    nd
  }
  
  # Prediction for the rows of nd, with a 95% CI of the curve's shape: link scale without s(station) (= an average station),
  # SE from the smooths that use the covariates in 'terms' only (as plot.gam with seWithMean = FALSE), back-transformed (exp for VIR, inverse logit for hot)
  shape_ci <- function(m, nd, terms) {
    p <- predict(m, nd, exclude = "s(station)")
    X <- predict(m, nd, type = "lpmatrix")
    X[, -unlist(lapply(m$smooth, function(sm) if (any(sm$term %in% terms)) sm$first.para:sm$last.para))] <- 0
    se <- sqrt(rowSums((X %*% vcov(m)) * X))
    data.frame(est = m$family$linkinv(p), lo = m$family$linkinv(p - 1.96 * se), hi = m$family$linkinv(p + 1.96 * se))
  }
  
  # Panel labels: response and covariate labels as factors (panel order = covs order)
  lab <- function(d) d %>% mutate(response = factor(ylab[response], levels = ylab), covariate = factor(covariate, levels = covs$name, labels = covs$label))
}



#################################################################
# EFFECT FIGURES, one per season: predicted VIR (rows 1-2) and P(hot all 3 years) (rows 3-4) vs each covariate
# Each line: the covariate over its 5th-95th percentile, every other covariate at its mean, the base forest type, an average station; band = 95% CI of the curve's shape; rug = observed values
# Color = response (orange = predicted VIR, red = P(hot all 3 years)); panel header = covariate only; top right = p-value of the covariate's smooth, s(covariate), from the model summary
{
  # One curve per model and covariate; p = p-value of s(covariate) in the model summary (sums, from MODELS); p_lab = its panel label
  eff_grid <- expand.grid(model = names(mods), covariate = covs$name, stringsAsFactors = F) %>%
    left_join(runs, by = "model") %>%
    mutate(p = mapply(function(mn, v) sums[[mn]]$s.table[paste0("s(", v, ")"), "p-value"], model, covariate),
           p_lab = ifelse(p < 0.001, "p < 0.001", paste("p =", round(p, 3))))
  eff <- lapply(1:nrow(eff_grid), function(i) {
    m <- mods[[eff_grid$model[i]]]
    v <- eff_grid$covariate[i]
    nd <- typical(m, 100)
    nd[[v]] <- seq(quantile(m$model[[v]], 0.1), quantile(m$model[[v]], 0.90), length.out = 100)
    shape_ci(m, nd, v) %>% mutate(season = eff_grid$season[i], response = eff_grid$response[i], covariate = v, x = nd[[v]])
  }) %>%
    bind_rows()
  
  # Rug: observed values of each covariate in each model, every 0.1% from the 5th to 95th percentile
  rug <- lapply(1:nrow(eff_grid), function(i) {
    data.frame(season = eff_grid$season[i], response = eff_grid$response[i], covariate = eff_grid$covariate[i],
               x = quantile(mods[[eff_grid$model[i]]]$model[[eff_grid$covariate[i]]], seq(0.1, 0.9, 0.001)))
  }) %>%
    bind_rows()
  
  # Panel layout (ggh4x::facet_manual): 6 columns, 2 rows per response; VIR panels (1 to ncov) fill rows 1-2, P(hot) panels (ncov + 1 to 2 x ncov) fill rows 3-4; NA = empty slot
  ncov <- nrow(covs)
  design <- matrix(c(1:ncov, rep(NA, 12 - ncov), ncov + 1:ncov, rep(NA, 12 - ncov)), ncol = 6, byrow = T)
  
  # One figure per season: header = covariate label only (labeller keeps the covariate, drops the response); p-value at the top right of each panel,
  # with 20% extra space at the top of each panel so the label does not sit on the curve
  for (s in c("spring", "autumn")) {
    g <- ggplot(lab(filter(eff, season == s)), aes(x = x, y = est)) +
      geom_ribbon(aes(ymin = lo, ymax = hi, fill = response), alpha = 0.2) +
      geom_line(aes(colour = response), linewidth = 0.8) +
      geom_rug(data = lab(filter(rug, season == s)), aes(x = x, colour = response), inherit.aes = F, sides = "b", alpha = 0.1) +
      geom_text(data = lab(filter(eff_grid, season == s)), aes(x = Inf, y = Inf, label = p_lab), inherit.aes = F, hjust = 1.1, vjust = 1.5, size = 3) +
      ggh4x::facet_manual(vars(response, covariate), design = design, scales = "free", labeller = function(d) list(as.character(d$covariate))) +
      scale_colour_manual(values = if (s == "autumn") c("darkorange", "red3") else c("#086E47", "darkgreen"), aesthetics = c("colour", "fill"), name = NULL) +
      scale_x_continuous(n.breaks = 4) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
      labs(x = NULL, y = NULL, title = paste0(s, ": predicted VIR (rows 1-2) and P(hot all 3 years) (rows 3-4)")) +
      theme(legend.position = "top")
    print(g)
  }
}



##################################################################
# INTERACTION FIGURES, one per season: predicted VIR (top) and P(hot all 3 years) (bottom) vs FHD at low, median, and high canopy height
# Canopy heights = 10th, 50th, and 90th percentile of p95 (both seasons pooled); FHD over its 5th-95th percentile; everything else as in the effect figures; band = shape CI of s(p95), s(fhd), and ti(p95, fhd)
{
  pq <- quantile(c(dat$spring$p95, dat$autumn$p95), c(0.1, 0.5, 0.9), names = F)
  
  # 100 FHD values at each of the 3 canopy heights, per model
  int <- lapply(1:nrow(runs), function(i) {
    m <- mods[[runs$model[i]]]
    nd <- typical(m, 300)
    nd$p95 <- rep(pq, each = 100)
    nd$fhd <- rep(seq(quantile(m$model$fhd, 0.05), quantile(m$model$fhd, 0.95), length.out = 100), 3)
    shape_ci(m, nd, c("p95", "fhd")) %>%
      mutate(season = runs$season[i], response = runs$response[i], x = nd$fhd,
             h = factor(paste0("p95 = ", round(nd$p95, 1), " m"), levels = paste0("p95 = ", round(pq, 1), " m")))
  }) %>%
    bind_rows()
  
  for (s in c("spring", "autumn")) {
    g <- int %>%
      filter(season == s) %>%
      mutate(response = factor(ylab[response], levels = ylab)) %>%
      ggplot(aes(x = x, y = est)) +
      geom_ribbon(aes(ymin = lo, ymax = hi), fill = cols[[s]], alpha = 0.2) +
      geom_line(colour = cols[[s]], linewidth = 0.8) +
      facet_grid(response ~ h, scales = "free_y") +
      labs(x = covs$label[covs$name == "fhd"], y = NULL, title = paste0(s, ": canopy height x vertical diversity"))
    print(g)
  }
}



##################################################################
# FOREST TYPE FIGURE: each forest type class vs the base type, by season
# Two otherwise identical cells (covariates at their means, same station) that differ only in forest type: ratio of predicted VIR (left) and odds ratio of hot in all 3 years (right); bars = 95% CIs; 1 = no difference
{
  ftc <- lapply(1:nrow(runs), function(i) {
    m <- mods[[runs$model[i]]]
    # Every other class; in the hot models only classes with at least one hot cell (a class with none has no usable odds ratio: its CI runs to infinity)
    lv <- setdiff(levels(m$model$ftype), base_type)
    if (runs$response[i] == "hot") lv <- intersect(lv, unique(m$model$ftype[m$model$hot == 1]))
    nd <- typical(m, length(lv) + 1)
    nd$ftype[] <- c(base_type, lv)                                 # row 1 = base type, then one row per other class
    X <- predict(m, nd, type = "lpmatrix")
    X <- sweep(X[-1, , drop = F], 2, X[1, ])                       # each class minus the base type (link scale)
    est <- drop(X %*% coef(m))
    se <- sqrt(rowSums((X %*% vcov(m)) * X))
    data.frame(season = runs$season[i], response = runs$response[i], term = lv, est = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))
  }) %>%
    bind_rows()
  
  # Class order: mean VIR ratio over both seasons (highest at the top)
  ord <- ftc %>% filter(response == "vir") %>% group_by(term) %>% summarise(r = mean(est)) %>% arrange(r) %>% pull(term)
  
  g <- ftc %>%
    mutate(term = factor(term, levels = ord),
           response = factor(response, levels = c("vir", "hot"), labels = paste0(c("VIR ratio", "Odds ratio, hot all 3 years"), " (vs ", base_code, ")"))) %>%
    ggplot(aes(x = est, y = term, colour = season)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.5)) +
    facet_wrap(~ response, scales = "free_x") +
    scale_colour_manual(values = cols) +
    labs(x = NULL, y = NULL, colour = "Season")
  print(g)
}



##################################################################
# STATION CONSISTENCY FIGURES: does each forest relationship hold within every radar station? Heatmap and dot plot, one panel per season
# Self-contained: needs only mods, covs, cols, base_type and out_dir
# Forest structure rows: VIR at the 90th vs the 10th percentile of the covariate (all model cells), from the main model (All stations) and each station model's line (station_curves.csv)
# Forest type rows: VIR ratio of each class vs 801, from the main model and each station model (station_types.csv); blank = no cells at that station
# 1 = no change; a row of one color (or a tight cluster of dots) = the relationship holds across stations
{
  # Main models: VIR ratio from the 10th to the 90th percentile of each structure covariate (link-scale difference of two typical cells, back-transformed with exp)
  sg <- expand.grid(season = names(cols), covariate = covs$name[covs$structure], stringsAsFactors = F)
  str_pool <- lapply(1:nrow(sg), function(i) {
    m <- mods[[paste(sg$season[i], "vir")]]
    v <- sg$covariate[i]
    # Two rows of a typical cell: every covariate at its mean, the base forest type
    nd <- m$model[rep(1, 2), ]
    for (u in covs$name) nd[[u]] <- mean(m$model[[u]])
    nd$ftype[] <- base_type
    nd[[v]] <- quantile(m$model[[v]], c(0.1, 0.9))
    X <- predict(m, nd, type = "lpmatrix")
    d <- X[2, ] - X[1, ]
    est <- sum(d * coef(m))
    se <- sqrt(drop(d %*% vcov(m) %*% d))
    data.frame(season = sg$season[i], covariate = v, x_lo = nd[[v]][1], x_hi = nd[[v]][2], est = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))
  }) %>%
    bind_rows()
  
  # Main models: VIR ratio of each habitat class vs the base type (two otherwise identical cells, covariates at their means; link-scale difference back-transformed with exp)
  ftc_pool <- lapply(names(cols), function(s) {
    m <- mods[[paste(s, "vir")]]
    lv <- setdiff(levels(m$model$ftype), base_type)
    nd <- m$model[rep(1, length(lv) + 1), ]
    for (u in covs$name) nd[[u]] <- mean(m$model[[u]])
    nd$ftype[] <- c(base_type, lv)
    X <- predict(m, nd, type = "lpmatrix")
    X <- sweep(X[-1, , drop = F], 2, X[1, ])
    est <- drop(X %*% coef(m))
    se <- sqrt(rowSums((X %*% vcov(m)) * X))
    data.frame(season = s, term = lv, est = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))
  }) %>%
    bind_rows()
  
  # Station models: each station line's VIR at the same 90th percentile divided by its VIR at the same 10th percentile (NA = the line does not reach both values)
  str_sta <- read.csv(paste0(out_dir, "station_curves.csv")) %>%
    inner_join(select(str_pool, season, covariate, x_lo, x_hi), by = c("season", "covariate")) %>%
    group_by(model, season, covariate) %>%
    summarise(est = approx(x, est, x_hi[1])$y / approx(x, est, x_lo[1])$y, .groups = "drop") %>%
    mutate(station = word(model, 1))
  
  # Sample sizes from the main VIR models' cells: cells of each habitat class at each station, per season
  nn <- lapply(names(cols), function(s) {
    count(mods[[paste(s, "vir")]]$model, station, ftype) %>% mutate(season = s, station = as.character(station), ftype = as.character(ftype))
  }) %>%
    bind_rows()
  
  # One table: structure rows (term = covariate label; n = the station's cells) and forest type rows (term = class; n = the class's cells at the station), main model = "All stations"
  cons <- bind_rows(mutate(str_pool, station = "All stations"),
                    left_join(str_sta, nn %>% group_by(season, station) %>% summarise(n = sum(n), .groups = "drop"), by = c("season", "station"))) %>%
    mutate(set = "Forest structure", term = gsub("\n", " ", covs$label[match(covariate, covs$name)])) %>%
    bind_rows(mutate(ftc_pool, station = "All stations"),
              read.csv(paste0(out_dir, "station_types.csv")) %>% left_join(nn, by = c("season", "station", "term" = "ftype"))) %>%
    mutate(set = ifelse(is.na(set), "Forest type (vs 801)", set)) %>%
    select(set, season, term, station, est, lo, hi, n)
  
  # Each station's share of ALL the row's cells in the main model (every station, including those without a station model): structure rows = share of all cells, forest type rows = share of all cells of that class
  cons <- cons %>%
    left_join(nn %>% group_by(season, ftype) %>% summarise(tot_type = sum(n), .groups = "drop"), by = c("season", "term" = "ftype")) %>%
    left_join(nn %>% group_by(season) %>% summarise(tot_all = sum(n), .groups = "drop"), by = "season") %>%
    mutate(share = n / ifelse(set == "Forest structure", tot_all, tot_type))
  
  # Row order: main-model ratio averaged over both seasons (highest at the top); columns: All stations first, then the stations (must come after every join, which would undo the order)
  ord <- cons %>% filter(station == "All stations") %>% group_by(term) %>% summarise(r = mean(log(est))) %>% arrange(r) %>% pull(term)
  cons <- cons %>%
    mutate(term = factor(term, levels = ord),
           station = factor(station, levels = c("All stations", sort(setdiff(unique(station), "All stations")))),
           season = factor(season, levels = names(cols)))
  
  # Heatmap: color = VIR ratio on a log scale (blue = higher, red = lower; capped at 0.5 and 2), number = the ratio; grey = the station line does not reach both values
  g <- ggplot(cons, aes(x = station, y = term, fill = log2(est))) +
    geom_tile(colour = "white") +
    geom_text(aes(label = round(est, 2)), size = 2.5) +
    facet_grid(set ~ season, scales = "free_y", space = "free_y") +
    scale_fill_gradient2(low = "#e34948", mid = "white", high = "#2a78d6", limits = c(-1, 1), oob = scales::squish, na.value = "grey85",
                         breaks = log2(c(0.5, 0.71, 1, 1.41, 2)), labels = function(b) round(2^b, 2)) +
    labs(x = NULL, y = NULL, fill = "VIR ratio", title = "VIR ratio in each station: forest structure (high vs low value) and forest type (vs 801)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  print(g)
  
  # Dot plot: colored dots = stations (size = the station's share of all the row's cells), black = all stations (bar = 95% CI, too narrow because neighboring cells are not independent); x on a log scale
  g <- cons %>%
    filter(!is.na(est)) %>%
    ggplot(aes(x = est, y = term)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey40") +
    geom_point(data = function(d) filter(d, station != "All stations"), aes(colour = station, size = share), alpha = 0.7) +
    geom_pointrange(data = function(d) filter(d, station == "All stations"), aes(xmin = lo, xmax = hi), colour = "black", size = 0.3) +
    facet_grid(set ~ season, scales = "free_y", space = "free_y") +
    scale_x_log10() +
    scale_size(range = c(1, 6), limits = c(0, 1), labels = scales::percent) +   # smallest share still visible
    scale_colour_manual(values = c(KAKQ = "#F3C300", KBGM = "#875692", KBOX = "#F38400", KCCX = "#A1CAF1", KCXX = "#BE0032",
                                   KDIX = "#C2B280", KENX = "#008856", KFCX = "#E68FAC", KGYX = "#0067A5", KJKL = "#F99379",
                                   KLWX = "#604E97", KOKX = "#8DB600", KPBZ = "#882D17", KRLX = "#2B3D26", KTYX = "#B3446C")) +
    labs(x = "VIR ratio (log scale); 1 = no change", y = NULL, colour = "Station", size = "Share of all\nthe row's cells", title = "Forest relationships by station: black = all stations, colors = single-station models")
  print(g)
}



##################################################################
# MODEL STATS (saved to out_dir)
# fit = one row per model (cells, % deviance explained, adjusted R2); trm = one row per smooth term (edf, test statistic, p; the statistic is F for the VIR models and Chi.sq for the hot models)
{
  fit <- lapply(names(sums), function(mn) {
    data.frame(model = mn, n = sums[[mn]]$n, dev_expl = round(100 * sums[[mn]]$dev.expl, 1), r2_adj = round(sums[[mn]]$r.sq, 3))
  }) %>%
    bind_rows()
  
  trm <- lapply(names(sums), function(mn) {
    st <- sums[[mn]]$s.table
    data.frame(model = mn, term = rownames(st), edf = round(st[, 1], 2), stat = round(st[, 3], 1), p = signif(st[, 4], 3), row.names = NULL)
  }) %>%
    bind_rows()
  
  print(fit)
  print(trm)
  write.csv(fit, paste0(out_dir, "model_fit_stats.csv"), row.names = F)
  write.csv(trm, paste0(out_dir, "model_term_stats.csv"), row.names = F)
}
