# STAT 5845: independent test evaluation; no model fitting or selection.
library(data.table)
out <- '12_forecast_evaluation'; dir.create(out,showWarnings=FALSE)
loc <- fread('03_forecasting_data_preparation/target_candidates_train.csv')
cal <- fread('03_forecasting_data_preparation/calendar_splits.csv')
ids <- sort(unique(loc$location_id)); H <- 1:12
V0 <- max(cal[split!='test',hour_idx]); N <- max(cal$hour_idx)
stopifnot(length(ids)==1009L,N-V0==317L)
keys <- c('location_id','h','response','origin_idx')
cols <- c(keys,'response_idx','observed','forecast','imputed_fraction')
models <- c('TO','PL_EW','PL_TD','TL_EW','TL_TD')
# Keep one reference table and read one additional forecast file at a time.
ref <- fread('09_target_only_lasso/test_forecasts.csv',select=cols)
setorderv(ref,keys)
stopifnot(!anyDuplicated(ref,by=keys),setequal(ref$location_id,ids),setequal(ref$h,H),setequal(ref$response,c('u','v')),all(ref$response_idx==ref$origin_idx+ref$h),all(ref$origin_idx>=V0 & ref$response_idx<=N),all(is.finite(ref$forecast)),all(is.finite(ref$imputed_fraction)),all(ref$imputed_fraction>=0 & ref$imputed_fraction<=1))
stopifnot(nrow(ref)==length(ids)*2L*sum(N-V0-H+1L))
stopifnot(all(ref[,.N,by=.(location_id,h,response)]$N==N-V0-ref[,.N,by=.(location_id,h,response)]$h+1L))
ref[, valid:=is.finite(observed)]
metric <- function(pred,model) {
  stopifnot(length(pred)==nrow(ref),all(is.finite(pred)))
  ref[,err_tmp:=pred-observed]
  z <- ref[,.(n_possible=.N,n_test=sum(valid),coverage=mean(valid),mean_imputed_fraction=if(any(valid)) mean(imputed_fraction[valid]) else NA_real_,SSE=sum(err_tmp[valid]^2),SAE=sum(abs(err_tmp[valid]))),by=.(location_id,h,response)]
  ref[,err_tmp:=NULL]
  z[,`:=`(model=model,RMSE=ifelse(n_test>0,sqrt(SSE/n_test),NA_real_),MAE=ifelse(n_test>0,SAE/n_test,NA_real_))]; z
}
res <- list(metric(ref$forecast,'TO'))
for(stage in c('PL','TL')) {
  path <- if(stage=='PL') '10_pooled_lasso/test_forecasts.csv' else '11_transfer_lasso/test_forecasts.csv'
  x <- fread(path,select=c(cols,'strategy','K'))
  stopifnot(nrow(x)==2L*nrow(ref),all(x$K==1L),setequal(x$strategy,c('equal_weight','temporal_dominant')))
  for(s in c('equal_weight','temporal_dominant')) {
    a <- x[strategy==s]; setorderv(a,keys)
    stopifnot(nrow(a)==nrow(ref),!anyDuplicated(a,by=keys))
    for(nm in c(keys,'response_idx')) stopifnot(identical(a[[nm]],ref[[nm]]))
    stopifnot(identical(is.finite(a$observed),ref$valid),isTRUE(all.equal(a$observed,ref$observed,tolerance=1e-12)),isTRUE(all.equal(a$imputed_fraction,ref$imputed_fraction,tolerance=1e-12)))
    name <- paste0(stage,if(s=='equal_weight') '_EW' else '_TD')
    res[[length(res)+1L]] <- metric(a$forecast,name)
    rm(a); gc(); cat('Evaluated:',name,'\n')
  }
  rm(x); gc()
}
rm(ref); gc()
m <- rbindlist(res); stopifnot(nrow(m)==121080L,!anyDuplicated(m,by=c('location_id','h','response','model')))
m <- merge(m,loc[,.(location_id,lat,lon,missing_train_both_pct)],by='location_id')
b <- m[model=='TO',.(location_id,h,response,RMSE_TO=RMSE,MAE_TO=MAE)]
m <- merge(m,b,by=c('location_id','h','response'))
m[,RI_RMSE:=ifelse(RMSE_TO>0,100*(1-RMSE/RMSE_TO),NA_real_)]
m[,RI_MAE:=ifelse(MAE_TO>0,100*(1-MAE/MAE_TO),NA_real_)]
# Common population: both components and every horizon satisfy coverage.
cov <- m[model=='TO',.(location_id,h,response,n_test,n_possible,coverage)]
pops <- list(broad=cov[,.(ok=all(n_test>0)),by=location_id][ok==TRUE,location_id],primary=cov[,.(ok=all(coverage>=.25)),by=location_id][ok==TRUE,location_id],sensitivity=cov[,.(ok=all(coverage>=.50)),by=location_id][ok==TRUE,location_id])
print(lengths(pops)); stopifnot(identical(as.integer(lengths(pops)),c(740L,636L,93L)))
mem <- rbindlist(lapply(names(pops),function(nm) data.table(population=nm,location_id=pops[[nm]])))
fwrite(mem,file.path(out,'evaluation_populations.csv')); fwrite(cov,file.path(out,'test_coverage.csv')); fwrite(m,file.path(out,'location_metrics.csv'))
e <- merge(m,mem,by='location_id',allow.cartesian=TRUE)
# Equal target weights for primary summaries; observation-weighted metrics also reported.
agg <- function(z,by) z[,.(n_specs=.N,n_locations=uniqueN(location_id),n_observations=sum(n_test),mean_RMSE=mean(RMSE),mean_MAE=mean(MAE),pooled_RMSE=sqrt(sum(SSE)/sum(n_test)),pooled_MAE=sum(SAE)/sum(n_test),mean_RI_RMSE=if(any(is.finite(RI_RMSE))) mean(RI_RMSE,na.rm=TRUE) else NA_real_),by=by]
fwrite(agg(e,c('population','model','h','response')),file.path(out,'horizon_summary.csv'))
fwrite(agg(e,c('population','model','response')),file.path(out,'component_summary.csv'))
fwrite(agg(e,c('population','model')),file.path(out,'overall_summary.csv'))
# Paired comparisons. Positive/negative based on RMSE, tolerance in relative percent.
pairs <- list(c('PL_EW','TO'),c('PL_TD','TO'),c('TL_EW','TO'),c('TL_TD','TO'),c('TL_EW','PL_EW'),c('TL_TD','PL_TD'),c('PL_TD','PL_EW'),c('TL_TD','TL_EW'))
ck <- c('population','location_id','h','response')
p <- rbindlist(lapply(pairs,function(pair) {
  a <- e[model==pair[1],c(ck,'RMSE','MAE'),with=FALSE]; b <- e[model==pair[2],c(ck,'RMSE','MAE'),with=FALSE]
  z <- merge(a,b,by=ck,suffixes=c('_model','_base')); z[,`:=`(model=pair[1],benchmark=pair[2])]
  z[,RI:=ifelse(RMSE_base>0,100*(1-RMSE_model/RMSE_base),NA_real_)]; z[,RI_MAE:=ifelse(MAE_base>0,100*(1-MAE_model/MAE_base),NA_real_)]; z
}))
tol <- 1e-8
p[,outcome:=fcase(!is.finite(RI),'undefined',RI>tol,'positive',RI< -tol,'negative',default='unchanged')]
transfer_summary <- function(z,by) z[,.(n_total=.N,n_defined=sum(is.finite(RI)),n_positive=sum(outcome=='positive'),n_negative=sum(outcome=='negative'),n_unchanged=sum(outcome=='unchanged'),mean_RI=if(any(is.finite(RI))) mean(RI,na.rm=TRUE) else NA_real_,median_RI=if(any(is.finite(RI))) median(RI,na.rm=TRUE) else NA_real_),by=by][,`:=`(positive_pct=100*n_positive/n_defined,negative_pct=100*n_negative/n_defined,unchanged_pct=100*n_unchanged/n_defined)]
fwrite(p,file.path(out,'paired_comparisons.csv')); fwrite(transfer_summary(p,c('population','model','benchmark','h','response')),file.path(out,'paired_horizon_summary.csv')); fwrite(transfer_summary(p,c('population','model','benchmark')),file.path(out,'paired_overall_summary.csv'))
# Spatial summaries: average location-specific relative improvements over horizons/components.
sp <- e[,.(mean_RMSE=mean(RMSE),mean_MAE=mean(MAE),mean_RI=if(any(is.finite(RI_RMSE))) mean(RI_RMSE,na.rm=TRUE) else NA_real_,mean_imputed_fraction=mean(mean_imputed_fraction),mean_coverage=mean(coverage)),by=.(population,model,location_id,lat,lon,missing_train_both_pct)]
fwrite(sp,file.path(out,'spatial_summary.csv'))
# Fixed descriptive bins, not selected using test errors.
e[,missingness_bin:=cut(missing_train_both_pct,c(50,55,60,65,70,75),include.lowest=TRUE)]
e[,imputation_bin:=cut(mean_imputed_fraction,c(0,.25,.5,.75,1),include.lowest=TRUE)]
fwrite(agg(e,c('population','model','missingness_bin')),file.path(out,'missingness_summary.csv'))
fwrite(agg(e,c('population','model','imputation_bin')),file.path(out,'imputation_summary.csv'))
print(agg(e,c('population','model'))[population=='primary']); cat('Complete. Independent test evaluation only.\n')
