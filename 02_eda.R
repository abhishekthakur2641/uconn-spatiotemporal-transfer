# ============================================================
# HF RADAR EDA: WINTER NA100
# Transfer learning for spatio-temporal ocean-current forecasting
# Input: hf_radar_winter_NA100.csv (same working directory)
# ============================================================

library(data.table)
library(ggplot2)
library(maps)
library(lubridate)
library(xtable)
library(tseries)

input_file <- 'hf_radar_winter_NA100.csv'
out_dir <- '02_eda'
plot_dir <- file.path(out_dir, 'plots')
table_dir <- file.path(out_dir, 'tables')
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# Exploratory choices: change after inspecting data
lag_orders <- c(12L, 24L, 48L)
forecast_horizons <- 1:12
acf_max_lag <- 72L
max_adf_locations <- Inf  # Change to e.g. 100 for a quick trial

save_table <- function(x, name, caption = NULL, digits = 3) {
  fwrite(x, file.path(table_dir, paste0(name, '.csv')), na = '')
  if (!is.null(caption)) {
    z <- as.data.frame(x)
    # xtable is most reliable with short, flat summaries
    if (nrow(z) && ncol(z) <= 12) {
      tab <- xtable(z, caption = caption, label = paste0('tab:', name), digits = digits)
      print(tab, file = file.path(table_dir, paste0(name, '.tex')),
            include.rownames = FALSE, floating = TRUE,
            sanitize.text.function = identity)
    }
  }
}

safe_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
safe_sd <- function(x) if (sum(!is.na(x)) < 2L) NA_real_ else sd(x, na.rm = TRUE)
safe_quantile <- function(x, p) if (all(is.na(x))) NA_real_ else as.numeric(quantile(x, p, na.rm = TRUE))
safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  cor(x[ok], y[ok])
}

# ------------------------------------------------------------
# 1. Read and validate original winter NA100 dataset
# ------------------------------------------------------------
winter <- fread(input_file)
required <- c('lat', 'lon', 'time', 'u', 'v')
stopifnot(all(required %in% names(winter)))
winter[, `:=`(lat = as.numeric(lat), lon = as.numeric(lon),
               u = as.numeric(u), v = as.numeric(v))]
stopifnot(!anyNA(winter$lat), !anyNA(winter$lon))
winter[, time := as.POSIXct(time, tz = 'UTC', tryFormats = c(
  '%Y-%m-%d %H:%M:%OS', '%Y-%m-%dT%H:%M:%OS',
  '%Y-%m-%dT%H:%M:%OSZ', '%Y-%m-%d'))]
stopifnot(!anyNA(winter$time))
if (winter[, anyDuplicated(.SD), .SDcols = c('lat', 'lon', 'time')] > 0L) {
  stop('Duplicate (lat, lon, time) records found. Resolve before proceeding.')
}
setorder(winter, lat, lon, time)
winter[, location_id := .GRP, by = .(lat, lon)]

# Important: use the full hourly calendar, not just observed rows.
# If the dataset spans a longer period than intended, subset dates first.
all_hours <- seq(min(winter$time), max(winter$time), by = 'hour')
if (any(as.numeric(winter$time) %% 3600 != 0)) {
  warning('Some timestamps are not on whole UTC hours; inspect sampling frequency.')
}
if (length(all_hours) > 1L && any(as.numeric(diff(sort(unique(winter$time))), units = 'secs') %% 3600 != 0)) {
  warning('Some observed timestamp gaps are not multiples of one hour.')
}
locations <- unique(winter[, .(location_id, lat, lon)])
N_hours <- length(all_hours)
cat('Winter NA100: ', nrow(winter), ' input rows; ', nrow(locations),
    ' locations; ', N_hours, ' expected hourly timestamps\n', sep = '')
cat('Time coverage:', format(min(all_hours), tz = 'UTC'), 'to',
    format(max(all_hours), tz = 'UTC'), 'UTC\n')

# ------------------------------------------------------------
# 2. Dataset overview and descriptive statistics
# ------------------------------------------------------------
overview <- data.table(
  dataset = 'Winter NA100',
  start_utc = format(min(all_hours), '%Y-%m-%d %H:%M', tz = 'UTC'),
  end_utc = format(max(all_hours), '%Y-%m-%d %H:%M', tz = 'UTC'),
  expected_hours = N_hours, observed_timestamps = uniqueN(winter$time),
  locations = nrow(locations), input_rows = nrow(winter),
  observed_u = sum(!is.na(winter$u)), observed_v = sum(!is.na(winter$v))
)
save_table(overview, 'eda_dataset_overview', 'Overview of the winter NA100 dataset.')

long_uv <- melt(winter[, .(time, lat, lon, u, v)],
                id.vars = c('time', 'lat', 'lon'),
                measure.vars = c('u', 'v'),
                variable.name = 'component', value.name = 'value')
long_uv[, component := factor(component, levels = c('u', 'v'),
                              labels = c('Eastward (u)', 'Northward (v)'))]
descriptive <- long_uv[, .(
  N = sum(!is.na(value)), Mean = safe_mean(value), SD = safe_sd(value),
  Min = safe_quantile(value, 0), Q1 = safe_quantile(value, .25),
  Median = safe_quantile(value, .5), Q3 = safe_quantile(value, .75),
  Max = safe_quantile(value, 1)), by = component]
save_table(descriptive, 'eda_descriptive_statistics',
           'Descriptive statistics for winter surface-current components.')

p_density <- ggplot(long_uv[is.finite(value)], aes(value)) +
  geom_density(linewidth = .8) +
  facet_wrap(~ component, scales = 'free_x', ncol = 1) +
  labs(x = 'Velocity (original data units)', y = 'Density',
       title = 'Winter NA100: surface-current distributions') +
  theme_minimal(base_size = 12)
ggsave(file.path(plot_dir, 'eda_uv_density_winter.png'), p_density,
       width = 8, height = 7, dpi = 250)

# ------------------------------------------------------------
# 3. Domain-average hourly time series
# ------------------------------------------------------------
domain_ts <- winter[, .(mean_u = safe_mean(u), mean_v = safe_mean(v),
                         available_u = sum(!is.na(u)),
                         available_v = sum(!is.na(v))), by = time]
domain_ts <- merge(data.table(time = all_hours), domain_ts, by = 'time', all.x = TRUE)
setorder(domain_ts, time)
save_table(domain_ts, 'eda_domain_average_time_series')
domain_long <- melt(domain_ts[, .(time, mean_u, mean_v)], id.vars = 'time',
                    variable.name = 'component', value.name = 'value')
p_domain <- ggplot(domain_long, aes(time, value)) +
  geom_line(linewidth = .3, na.rm = TRUE) +
  facet_wrap(~ component, ncol = 1, scales = 'free_y') +
  labs(x = 'Time (UTC)', y = 'Domain-average velocity (original data units)',
       title = 'Winter NA100: domain-average surface currents') +
  theme_minimal(base_size = 11)
ggsave(file.path(plot_dir, 'eda_domain_average_uv_time_series.png'),
       p_domain, width = 11, height = 6.5, dpi = 250)

# ------------------------------------------------------------
# 4. Spatial summaries and u-v correlation (original EDA)
# ------------------------------------------------------------
spatial <- winter[, .(mean_u = safe_mean(u), mean_v = safe_mean(v),
                       sd_u = safe_sd(u), sd_v = safe_sd(v),
                       correlation_uv = safe_cor(u, v)),
                  by = .(location_id, lat, lon)]
save_table(spatial, 'eda_spatial_summary_by_location')
world_map <- map_data('world')
lon_limits <- range(locations$lon) + c(-.5, .5)
lat_limits <- range(locations$lat) + c(-.5, .5)
base_spatial <- function() {
  list(geom_polygon(data = world_map,
                    aes(x = long, y = lat, group = group),
                    inherit.aes = FALSE, fill = 'grey90',
                    color = 'grey55', linewidth = .2),
       coord_quickmap(xlim = lon_limits, ylim = lat_limits, expand = FALSE),
       labs(x = 'Longitude', y = 'Latitude'),
       theme_minimal(base_size = 11),
       theme(panel.grid.minor = element_blank()))
}
mean_long <- melt(spatial[, .(lat, lon, mean_u, mean_v)],
                  id.vars = c('lat', 'lon'),
                  variable.name = 'component', value.name = 'mean_velocity')
p_mean <- ggplot() + base_spatial() +
  geom_tile(data = mean_long, aes(lon, lat, fill = mean_velocity)) +
  facet_wrap(~ component, ncol = 1) +
  scale_fill_viridis_c(na.value = 'grey80', name = 'Mean velocity') +
  labs(title = 'Winter NA100: spatial mean current velocity')
ggsave(file.path(plot_dir, 'eda_spatial_mean_uv_heatmap.png'),
       p_mean, width = 10, height = 9, dpi = 250)

cor_summary <- spatial[, .(
  N = sum(is.finite(correlation_uv)),
  Mean = safe_mean(correlation_uv), SD = safe_sd(correlation_uv),
  Min = safe_quantile(correlation_uv, 0),
  Q1 = safe_quantile(correlation_uv, .25),
  Median = safe_quantile(correlation_uv, .5),
  Q3 = safe_quantile(correlation_uv, .75),
  Max = safe_quantile(correlation_uv, 1))]
save_table(spatial[, .(location_id, lat, lon, correlation_uv)],
           'eda_uv_correlation_by_location')
save_table(cor_summary, 'eda_uv_correlation_summary',
           'Summary of winter location-wise u-v correlations.')
p_cor <- ggplot() + base_spatial() +
  geom_tile(data = spatial, aes(lon, lat, fill = correlation_uv)) +
  scale_fill_gradient2(low = '#2166ac', mid = 'white', high = '#b2182b',
                       midpoint = 0, limits = c(-1, 1),
                       na.value = 'grey80', name = 'Correlation') +
  labs(title = 'Winter NA100: within-location u-v correlation')
ggsave(file.path(plot_dir, 'eda_uv_correlation_by_location.png'),
       p_cor, width = 10, height = 6, dpi = 250)

# ------------------------------------------------------------
# 5. Missingness and candidate target/auxiliary classification
# ------------------------------------------------------------
# Denominator = full winter hourly calendar for EACH location.
# A location with no row at a particular hour is missing at that hour.
missingness <- winter[, .(
  rows_present = .N, n_u = sum(!is.na(u)), n_v = sum(!is.na(v)),
  n_both = sum(!is.na(u) & !is.na(v))),
  by = .(location_id, lat, lon)]
missingness[, `:=`(
  expected_hours = N_hours,
  missing_u = 1 - n_u / N_hours,
  missing_v = 1 - n_v / N_hours,
  missing_both = 1 - n_both / N_hours)]
# Our initial forecasting response is u; v is retained for EDA.
missingness[, category := fifelse(missing_u > .75, 'Exclude (>75% missing)',
                           fifelse(missing_u > .50,
                                   'Target candidate (50-75% missing)',
                                   'Auxiliary candidate (<=50% missing)'))]
missingness[, category := factor(category, levels = c(
  'Auxiliary candidate (<=50% missing)',
  'Target candidate (50-75% missing)',
  'Exclude (>75% missing)'))]
save_table(missingness, 'eda_location_missingness_and_categories')
category_summary <- missingness[, .(locations = .N), by = category]
save_table(category_summary, 'eda_missingness_category_counts',
           'Winter NA100 locations classified by missingness in u.', digits = 0)

p_missing <- ggplot() + base_spatial() +
  geom_tile(data = missingness, aes(lon, lat, fill = 100 * missing_u)) +
  scale_fill_viridis_c(limits = c(0, 100), na.value = 'grey80',
                       name = 'Missing u (%)') +
  labs(title = 'Winter NA100: missingness of eastward current')
ggsave(file.path(plot_dir, 'eda_missingness_u_map.png'),
       p_missing, width = 10, height = 6, dpi = 250)

p_category <- ggplot() + base_spatial() +
  geom_point(data = missingness, aes(lon, lat, color = category), size = .75) +
  scale_color_manual(values = c('#238b45', '#d95f02', '#777777'),
                     name = 'Eligibility') +
  labs(title = 'Winter NA100: target and auxiliary candidates')
ggsave(file.path(plot_dir, 'eda_target_auxiliary_candidates.png'),
       p_category, width = 11, height = 6, dpi = 250)

# ------------------------------------------------------------
# 6. Lag-window availability for target forecasting
# ------------------------------------------------------------
# A usable pair (p,h) requires u at times t-1,...,t-p and u at t+h.
# t is a forecast origin. All lags are on a complete hourly grid;
# never compress the time series by deleting missing observations.
# Calculate for every location without constructing a huge location x time table.
count_windows <- function(observed_idx, n_time, p, h) {
  if (n_time <= p + h) return(0L)
  ok <- rep(FALSE, n_time)
  ok[observed_idx] <- TRUE
  origins <- seq.int(p + 1L, n_time - h)
  good <- ok[origins + h]
  for (lag in seq_len(p)) good <- good & ok[origins - lag]
  sum(good)
}
# Numeric UTC epoch matches are exact at whole-hour resolution.
hour_index <- match(winter$time, all_hours)
if (anyNA(hour_index)) stop('Input timestamps do not align with the hourly grid.')
winter[, hour_index := hour_index]
observed_indices <- winter[!is.na(u), .(idx = list(hour_index)), by = location_id]
lag_grid <- CJ(p = lag_orders, h = forecast_horizons)
lag_results <- vector('list', nrow(locations))
for (i in seq_len(nrow(locations))) {
  id <- locations$location_id[i]
  idx <- observed_indices[location_id == id, idx]
  if (!length(idx)) idx <- list(integer())
  vals <- vapply(seq_len(nrow(lag_grid)), function(j)
    count_windows(idx[[1]], N_hours, lag_grid$p[j], lag_grid$h[j]), integer(1))
  lag_results[[i]] <- data.table(location_id = id,
                                 p = lag_grid$p, h = lag_grid$h,
                                 usable_windows = vals)
}
lag_availability <- rbindlist(lag_results)
lag_availability <- merge(lag_availability,
  missingness[, .(location_id, lat, lon, missing_u, category)],
  by = 'location_id', all.x = TRUE)
save_table(lag_availability, 'eda_ar_lag_window_availability')
lag_summary <- lag_availability[, .(
  locations = .N,
  median_windows = as.numeric(median(usable_windows)),
  mean_windows = as.numeric(mean(usable_windows)),
  zero_window_locations = sum(usable_windows == 0)
), by = .(category, p, h)]
save_table(lag_summary, 'eda_ar_lag_window_summary')
p_windows <- ggplot(lag_availability[h %in% c(1L, 12L)],
                    aes(x = factor(p), y = usable_windows)) +
  geom_boxplot(outlier.alpha = .15) +
  facet_grid(category ~ h, scales = 'free_y') +
  labs(x = 'AR lag order p', y = 'Complete forecasting windows',
       title = 'Winter NA100: usable AR forecasting samples') +
  theme_minimal(base_size = 11)
ggsave(file.path(plot_dir, 'eda_ar_lag_window_availability.png'),
       p_windows, width = 11, height = 8, dpi = 250)

# ------------------------------------------------------------
# 7. ACF and ADF diagnostics (exploratory, not model selection)
# ------------------------------------------------------------
# Domain-average ACF is only descriptive; its changing spatial coverage
# can affect the series. acf(..., na.action=na.pass) retains hourly lags.
for (component in c('mean_u', 'mean_v')) {
  x <- domain_ts[[component]]
  if (sum(is.finite(x)) > acf_max_lag + 2L) {
    png(file.path(plot_dir, paste0('eda_acf_winter_', component, '.png')),
        width = 1800, height = 1200, res = 200)
    acf(x, lag.max = acf_max_lag, na.action = na.pass,
        main = paste('Winter NA100 ACF:', component), xlab = 'Lag (hours)')
    dev.off()
  }
}

# ADF on observed-only sequences does NOT respect irregular observation gaps.
# Restrict ADF to each location's longest contiguous hourly observed run;
# report the run length so results can be interpreted appropriately.
longest_run <- function(x) {
  z <- rle(is.finite(x))
  if (!any(z$values)) return(numeric())
  ends <- cumsum(z$lengths)
  k <- which.max(ifelse(z$values, z$lengths, 0L))
  x[seq.int(ends[k] - z$lengths[k] + 1L, ends[k])]
}
safe_adf <- function(x) {
  x <- longest_run(x)
  if (length(x) < 20L || !is.finite(sd(x)) || sd(x) == 0)
    return(c(run_length = length(x), statistic = NA_real_, p_value = NA_real_))
  ans <- tryCatch(suppressWarnings(adf.test(x)), error = function(e) NULL)
  if (is.null(ans))
    return(c(run_length = length(x), statistic = NA_real_, p_value = NA_real_))
  c(run_length = length(x), statistic = unname(ans$statistic), p_value = ans$p.value)
}
# ADF at every NA100 location can be expensive. Cap for quick exploratory runs.
adf_ids <- locations$location_id
if (is.finite(max_adf_locations)) adf_ids <- head(adf_ids, max_adf_locations)
adf_rows <- vector('list', length(adf_ids))
for (i in seq_along(adf_ids)) {
  id <- adf_ids[i]
  loc <- winter[location_id == id, .(time, u, v)]
  z <- merge(data.table(time = all_hours), loc, by = 'time', all.x = TRUE, sort = TRUE)
  au <- safe_adf(z$u)
  av <- safe_adf(z$v)
  adf_rows[[i]] <- data.table(location_id = id,
    u_run_hours = au['run_length'], adf_u_statistic = au['statistic'],
    adf_u_p_value = au['p_value'],
    v_run_hours = av['run_length'], adf_v_statistic = av['statistic'],
    adf_v_p_value = av['p_value'])
}
adf_by_location <- merge(rbindlist(adf_rows), locations, by = 'location_id')
adf_by_location[, u_adf_result := fifelse(is.na(adf_u_p_value), 'Unavailable',
                                  fifelse(adf_u_p_value <= .05,
                                          'Reject unit-root null', 'Do not reject'))]
adf_by_location[, v_adf_result := fifelse(is.na(adf_v_p_value), 'Unavailable',
                                  fifelse(adf_v_p_value <= .05,
                                          'Reject unit-root null', 'Do not reject'))]
save_table(adf_by_location, 'eda_adf_by_location')
save_table(adf_by_location[u_adf_result == 'Do not reject'],
           'eda_adf_nonrejection_locations_u')
save_table(adf_by_location[v_adf_result == 'Do not reject'],
           'eda_adf_nonrejection_locations_v')

cat('\nEDA complete.\n')
print(category_summary)
cat('Plots:', plot_dir, '\nTables:', table_dir, '\n')
cat('Review missingness and lag availability before selecting target locations.\n')
