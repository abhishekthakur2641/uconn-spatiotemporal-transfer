# STAT 5845: training-mean imputation with uniform random perturbation
library(data.table)
input_file <- 'hf_radar_winter_NA100.csv'
prep_dir <- '03_forecasting_data_preparation'
out_dir <- '04_temporal_imputation'
alpha <- 0.1
set.seed(20261127)
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

# 1. Read original data and authoritative partitions/location IDs.
parse_time <- function(z) as.POSIXct(z, tz='UTC',
  tryFormats=c('%Y-%m-%d %H:%M:%OS','%Y-%m-%dT%H:%M:%OSZ','%Y-%m-%dT%H:%M:%OS'))
x <- fread(input_file, select=c('lat','lon','time','u','v','imputation'))
x[, time := parse_time(time)]
x[, `:=`(lat=as.numeric(lat), lon=as.numeric(lon), u=as.numeric(u), v=as.numeric(v))]
stopifnot(!anyNA(x$time), all(is.finite(x$lat)), all(is.finite(x$lon)),
          all(x$imputation %in% c(0,1)), !anyDuplicated(x,by=c('lat','lon','time')))
loc <- fread(file.path(prep_dir,'training_location_classification.csv'))
loc <- loc[category %in% c('Target','Auxiliary')]
setorder(loc,location_id)
cal <- fread(file.path(prep_dir,'calendar_splits.csv'))
cal[, time := parse_time(time)]
setorder(cal,hour_idx)
stopifnot(nrow(loc)==5287L, sum(loc$category=='Target')==1009L,
          sum(loc$category=='Auxiliary')==4278L, nrow(cal)==1583L,
          identical(as.integer(cal$hour_idx),seq_len(nrow(cal))),
          identical(as.character(cal$split),rep(c('train','validation','test'),c(949L,317L,317L))),
          !anyNA(cal$time), !anyDuplicated(cal$time))
# Reproduce Step 03 IDs on the FULL dataset before filtering.
setorder(x,lat,lon,time)
x[,location_id:=.GRP,by=.(lat,lon)]
stopifnot(uniqueN(x$location_id)==6322L)
raw_loc <- unique(x[,.(location_id,lat,lon)])
check_loc <- merge(loc[,.(location_id,lat,lon)],raw_loc,by='location_id',
                   suffixes=c('_saved','_raw'),all.x=TRUE)
stopifnot(nrow(check_loc)==5287L,
          all(abs(check_loc$lat_saved-check_loc$lat_raw)<1e-6),
          all(abs(check_loc$lon_saved-check_loc$lon_raw)<1e-6))
x <- x[location_id %in% loc$location_id]
stopifnot(uniqueN(x$location_id)==5287L)
cat('Matched eligible locations:',uniqueN(x$location_id),'\n')
x[, hour_idx := match(time,cal$time)]
stopifnot(!anyNA(x$hour_idx))
# A flag of zero must denote two finite genuine observations.
if (x[imputation==0, any(!is.finite(u) | !is.finite(v))])
  stop('Found imputation=0 with missing/nonfinite u or v. Check input flags.')
# Flagged finite values may be placeholders or previously filled values.
cat('Flagged rows containing finite u or v:',x[imputation==1,sum(is.finite(u)|is.finite(v))],'\n')

# 2. Complete the hourly grid; absent rows are treated as missing.
grid <- CJ(location_id=loc$location_id,hour_idx=cal$hour_idx)
z <- merge(grid,x[,.(location_id,hour_idx,u,v,imputation)],
           by=c('location_id','hour_idx'),all.x=TRUE,sort=FALSE)
cat('Absent location-hour rows:',sum(is.na(z$imputation)),'\n')
z[is.na(imputation),imputation:=1L]
z[,imputation:=as.integer(imputation)]
z[cal,on='hour_idx',`:=`(time=i.time,split=i.split)]
z[loc,on='location_id',`:=`(lat=i.lat,lon=i.lon,category=i.category)]
setorder(z,location_id,hour_idx)
stopifnot(nrow(z)==5287L*1583L)
# Original response columns contain genuine observations only.
# Never use finite placeholders from flagged rows as responses.
z[imputation==1L,`:=`(u=NA_real_,v=NA_real_)]

# 3. Fit location-specific statistics using observed training rows only.
stats <- z[split=='train' & imputation==0L,
  .(n_observed=.N,mean_u=mean(u),sd_u=sd(u),mean_v=mean(v),sd_v=sd(v)),
  by=location_id]
stats <- merge(loc[,.(location_id,lat,lon,category,missing_train_u_pct)],stats,
               by='location_id',all.x=TRUE)
stopifnot(!anyNA(stats$n_observed),all(stats$n_observed>=238L),all(is.finite(stats$mean_u)),
          all(is.finite(stats$mean_v)),all(is.finite(stats$sd_u)),all(is.finite(stats$sd_v)))
stats[,missing_train_flag_pct:=100*(1-n_observed/949)]
# Do not silently change the classification if the original flags disagree.
if(any(abs(stats$missing_train_flag_pct-stats$missing_train_u_pct)>1e-6))
  stop('Flag-based training missingness differs from Step 03. Reconcile before imputation.')
fwrite(stats,file.path(out_dir,'training_imputation_statistics.csv'))

# 4. Impute predictors only, using fixed training statistics in every partition.
z[,`:=`(u_predictor=u,v_predictor=v)]
z[stats,on='location_id',`:=`(mean_u=i.mean_u,sd_u=i.sd_u,mean_v=i.mean_v,sd_v=i.sd_v)]
z[imputation==1L, u_predictor:=mean_u+runif(.N,-alpha,alpha)*sd_u]
z[imputation==1L, v_predictor:=mean_v+runif(.N,-alpha,alpha)*sd_v]
stopifnot(all(is.finite(z$u_predictor)),all(is.finite(z$v_predictor)),
          z[imputation==0L,all(u==u_predictor & v==v_predictor)],
          z[imputation==1L,all(is.na(u)&is.na(v))],
          z[imputation==1L,all(abs(u_predictor-mean_u)<=alpha*sd_u+1e-12 &
                              abs(v_predictor-mean_v)<=alpha*sd_v+1e-12)])
z[,c('mean_u','sd_u','mean_v','sd_v'):=NULL]
setcolorder(z,c('location_id','lat','lon','hour_idx','time','split','category',
                'imputation','u','v','u_predictor','v_predictor'))
fwrite(z,file.path(out_dir,'imputed_predictors.csv'))

# 5. Diagnostics: count observed responses and imputed predictor timestamps.
diag <- z[,.(n_hours=.N,n_observed=sum(imputation==0L),
             n_imputed=sum(imputation==1L),imputed_pct=100*mean(imputation==1L)),
          by=.(location_id,category,split)]
fwrite(diag,file.path(out_dir,'imputation_diagnostics.csv'))
summary <- diag[,.(n_locations=.N,n_hours=sum(n_hours),n_observed=sum(n_observed),
                   n_imputed=sum(n_imputed),imputed_pct=100*sum(n_imputed)/sum(n_hours)),
                by=.(category,split)]
fwrite(summary,file.path(out_dir,'imputation_summary.csv'))
print(summary)
cat('Completed predictor imputation. No forecasting model fitted.\n')
# In the next script, for an origin t and lag p, the proportion of imputed
# predictors is mean(imputation[(t-p+1):t]) because the flag applies to both u and v.
# Responses must always come from u/v, never u_predictor/v_predictor.
