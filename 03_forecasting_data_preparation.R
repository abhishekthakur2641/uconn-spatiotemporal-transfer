# STAT 5845: training-only eligibility and direct ARX sample availability
library(data.table)
input_file <- 'hf_radar_winter_NA100.csv'
out_dir <- '03_forecasting_data_preparation'
p_values <- c(6L,12L,24L,48L)
horizons <- 1:12
parts <- c('train','validation','test')
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
save_csv <- function(z,name) fwrite(z,file.path(out_dir,paste0(name,'.csv')))
x <- fread(input_file,select=c('lat','lon','time','u','v'))
x[, `:=`(lat=as.numeric(lat),lon=as.numeric(lon),u=as.numeric(u),v=as.numeric(v))]
x[,time:=as.POSIXct(time,tz='UTC',tryFormats=c('%Y-%m-%d %H:%M:%OS','%Y-%m-%dT%H:%M:%OSZ','%Y-%m-%dT%H:%M:%OS'))]
stopifnot(all(is.finite(x$lat)),all(is.finite(x$lon)),!anyNA(x$time))
if (anyDuplicated(x,by=c('lat','lon','time'))) stop('Duplicate location/time records.')
setorder(x,lat,lon,time)
x[,location_id:=.GRP,by=.(lat,lon)]
locations <- unique(x[,.(location_id,lat,lon)])
hours <- seq(min(x$time),max(x$time),by='hour')
N <- length(hours)
stopifnot(N==1583L,nrow(locations)==6322L)
x[,hour_idx:=match(time,hours)]
stopifnot(!anyNA(x$hour_idx))
n_train <- floor(.6*N); n_val <- floor((N-n_train)/2); cutoff <- n_train+n_val
split <- rep(parts,c(n_train,n_val,N-cutoff))
calendar <- data.table(hour_idx=seq_len(N),time=hours,split=split)
save_csv(calendar,'calendar_splits')
save_csv(calendar[,.(start=min(time),end=max(time),hours=.N),by=split],'partition_summary')
# Missing rows are also missing observations. Matrix columns follow location IDs.
U <- V <- matrix(FALSE,N,nrow(locations))
U[cbind(x$hour_idx,x$location_id)] <- is.finite(x$u)
V[cbind(x$hour_idx,x$location_id)] <- is.finite(x$v)
B <- U & V
cat('Discordant u/v observation indicators:',sum(U!=V),'\n')
train <- seq_len(n_train)
locations[, `:=`(missing_train_u_pct=100*(1-colMeans(U[train,,drop=FALSE])),
 missing_train_v_pct=100*(1-colMeans(V[train,,drop=FALSE])),
 missing_train_both_pct=100*(1-colMeans(B[train,,drop=FALSE])))]
# Preserve original u-based eligibility; joint predictor availability counted below.
locations[,category:=fifelse(missing_train_u_pct<=50,'Auxiliary',fifelse(missing_train_u_pct<=75,'Target','Excluded'))]
save_csv(locations,'training_location_classification')
save_csv(locations[,.(n_locations=.N),by=category],'training_category_counts')
print(locations[, .N,by=category])
save_csv(locations[category=='Target'],'target_candidates_train')
save_csv(locations[category=='Auxiliary'],'auxiliary_candidates_train')
save_csv(locations[category=='Excluded'],'excluded_locations_train')
# Cumulative sum across time for each location; row k+1 contains sum through k.
CS <- rbind(0,apply(B,2,cumsum))
rows <- list(); k <- 0L
for (p in p_values) for (h in horizons) {
  origin <- seq.int(p,N-h); response <- origin+h
  pred <- (CS[origin+1L,,drop=FALSE]-CS[origin-p+1L,,drop=FALSE])==p
  for (part in parts) {
    # Validation models use training only; test model may use validation for tuning.
    # Require origin >= last timestamp available at the relevant fitting/tuning cutoff.
    lower <- switch(part,train=0L,validation=n_train,test=cutoff)
    keep <- split[response]==part & origin>=lower
    P <- pred[keep,,drop=FALSE]; r <- response[keep]
    k <- k+1L
    rows[[k]] <- data.table(location_id=locations$location_id,p=p,h=h,split=part,
      possible_windows=length(r),forecastable_windows=colSums(P),
      usable_u=colSums(P & U[r,,drop=FALSE]),
      usable_v=colSums(P & V[r,,drop=FALSE]),
      usable_both=colSums(P & B[r,,drop=FALSE]))
  }
}
counts <- rbindlist(rows)
counts[locations,on='location_id',category:=i.category]
stopifnot(all(counts$usable_both<=counts$usable_u),all(counts$usable_both<=counts$usable_v),all(counts$usable_u<=counts$forecastable_windows),all(counts$usable_v<=counts$forecastable_windows),all(counts$forecastable_windows<=counts$possible_windows))
# Test diagnostics are deliberately stored separately, not used for screening.
save_csv(counts[split!='test'],'arx_window_availability_train_validation')
save_csv(counts[split=='test'],'arx_window_availability_test_diagnostic')
summary <- counts[,.(n_locations=.N,mean_windows=mean(usable_both),median_windows=median(usable_both),zero_windows=sum(usable_both==0),at_least_50=sum(usable_both>=50),at_least_100=sum(usable_both>=100),at_least_150=sum(usable_both>=150),at_least_200=sum(usable_both>=200)),by=.(category,p,h,split)]
save_csv(summary[split!='test'],'arx_window_summary_train_validation')
save_csv(summary[split=='test'],'arx_window_summary_test_diagnostic')
# No automatic selection thresholds: show worst-horizon coverage for each p.
feas <- counts[category=='Target' & split!='test',.(min_usable_u=min(usable_u),min_usable_v=min(usable_v),min_usable_both=min(usable_both),h1_usable_both=usable_both[h==1L],h12_usable_both=usable_both[h==12L]),by=.(location_id,p,split)]
feas <- dcast(feas,location_id+p~split,value.var=c('min_usable_u','min_usable_v','min_usable_both','h1_usable_both','h12_usable_both'))
feas <- merge(feas,locations[,.(location_id,lat,lon,missing_train_u_pct)],by='location_id')
setorder(feas,p,-min_usable_both_train,-min_usable_both_validation,location_id)
save_csv(feas,'target_feasibility_train_validation')
print(summary[category=='Target' & split=='train' & h %in% c(1L,12L)])
cat('Preparation complete. No model fitted or target selected.\n')

# Additional Plot
library(data.table)
library(ggplot2)
library(maps)

out_dir <- "03_forecasting_data_preparation"

locations <- fread(file.path(out_dir, "training_location_classification.csv"))

stopifnot(nrow(locations) == 6322L)
stopifnot(uniqueN(locations$location_id) == 6322L)
stopifnot(sum(locations$category == "Auxiliary") == 4278L)
stopifnot(sum(locations$category == "Target") == 1009L)
stopifnot(sum(locations$category == "Excluded") == 1035L)

locations[, category := factor(category, levels = c("Auxiliary", "Target", "Excluded"))]

world <- map_data("world")

p <- ggplot() +
  geom_polygon(data = world, aes(x = long, y = lat, group = group), fill = "grey92", color = "grey45", linewidth = 0.25) +
  geom_point(data = locations, aes(x = lon, y = lat, color = category), size = 0.75) +
  scale_color_manual(
    values = c("Auxiliary" = "#1b9e77", "Target" = "#d95f02", "Excluded" = "#888888"),
    labels = c("Auxiliary (4,278)", "Target (1,009)", "Excluded (1,035)"),
    name = NULL
  ) +
  coord_quickmap(xlim = c(-78, -67.5), ylim = c(34, 43), expand = FALSE) +
  labs(x = "Longitude", y = "Latitude") +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid = element_blank(),
    legend.text = element_text(size = 10)
  )

ggsave(file.path(out_dir, "training_target_auxiliary_map.png"), plot = p, width = 7, height = 6, dpi = 350, bg = "white")

print(p)
