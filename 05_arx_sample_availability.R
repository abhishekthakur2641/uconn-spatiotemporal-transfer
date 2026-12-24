# STAT 5845: post-imputation direct ARX sample availability
library(data.table)
prep <- '03_forecasting_data_preparation'
imp <- '04_temporal_imputation'
out <- '05_arx_sample_availability'
dir.create(out,showWarnings=FALSE,recursive=TRUE)
save_csv <- function(x,n) fwrite(x,file.path(out,paste0(n,'.csv')))
loc <- fread(file.path(prep,'training_location_classification.csv'))[category %in% c('Target','Auxiliary')]
setorder(loc,location_id)
cal <- fread(file.path(prep,'calendar_splits.csv')); setorder(cal,hour_idx)
N <- nrow(cal); L <- nrow(loc)
stopifnot(N==1583L,L==5287L,sum(loc$category=='Target')==1009L,
 identical(cal$split,rep(c('train','validation','test'),c(949L,317L,317L))))
z <- fread(file.path(imp,'imputed_predictors.csv'),select=c('location_id','hour_idx','imputation','u','v','u_predictor','v_predictor'))
setorder(z,location_id,hour_idx)
stopifnot(nrow(z)==N*L, identical(as.integer(z$location_id),rep(as.integer(loc$location_id),each=N)),
 identical(as.integer(z$hour_idx),rep(seq_len(N),L)),all(z$imputation %in% 0:1),
 all(is.finite(z$u_predictor)),all(is.finite(z$v_predictor)),
 all(is.finite(z$u)==(z$imputation==0L)),all(is.finite(z$v)==(z$imputation==0L)))
I <- matrix(z$imputation,N,L); rm(z); gc()
CS <- rbind(0,apply(I,2,cumsum))
rows <- list(); k <- 0L
for(p in c(6L,12L,24L,48L)) {
 for(h in 1:12) {
  origin <- seq.int(p,N-h); response <- origin+h
  for(part in c('train','validation','test')) {
   lower <- switch(part,train=0L,validation=949L,test=1266L)
   keep <- cal$split[response]==part & origin>=lower
   t <- origin[keep]; r <- response[keep]
   q <- (CS[t+1L,,drop=FALSE]-CS[t-p+1L,,drop=FALSE])/p
   obs <- I[r,,drop=FALSE]==0L
   n <- colSums(obs); m <- length(r)
   avg <- colSums(q*obs)/pmax(n,1L); avg[n==0L] <- NA_real_
   k <- k+1L
   rows[[k]] <- data.table(location_id=loc$location_id,category=loc$category,p=p,h=h,split=part,
    possible_windows=m,forecastable_windows=m,usable_both=n,usable_u=n,usable_v=n,
    mean_imputed_fraction_all=colMeans(q),mean_imputed_fraction_usable=avg,
    fully_imputed_usable=colSums(q==1 & obs),complete_predictor_usable=colSums(q==0 & obs))
  }
 }
}
a <- rbindlist(rows); rm(rows,CS,I); gc()
keys <- c('location_id','p','h','split')
pre <- rbindlist(lapply(c('arx_window_availability_train_validation.csv','arx_window_availability_test_diagnostic.csv'),function(f) fread(file.path(prep,f),select=c(keys,'possible_windows','forecastable_windows','usable_both'))))
pre <- pre[location_id %in% loc$location_id]
setnames(pre,c('possible_windows','forecastable_windows','usable_both'),c('pre_possible','pre_forecastable','pre_usable'))
stopifnot(!anyDuplicated(pre,by=keys),nrow(pre)==nrow(a))
a <- merge(a,pre,by=keys,all.x=TRUE)
stopifnot(!anyNA(a$pre_usable),all(a$pre_possible==a$possible_windows),all(a$pre_usable==a$complete_predictor_usable),all(a$usable_both>=a$pre_usable))
a[,gain:=usable_both-pre_usable]
save_csv(a[split!='test'],'availability_train_validation')
save_csv(a[split=='test'],'availability_test_diagnostic')
s <- a[,.(n_locations=.N,mean_pre=mean(pre_usable),mean_post=mean(usable_both),median_post=median(usable_both),zero_post=sum(usable_both==0),at_least_50=sum(usable_both>=50),at_least_100=sum(usable_both>=100),at_least_150=sum(usable_both>=150),at_least_200=sum(usable_both>=200),total_gain=sum(gain),mean_imputed_fraction=mean(mean_imputed_fraction_all),pooled_usable_imputed_fraction=if(sum(usable_both)>0) sum(mean_imputed_fraction_usable*usable_both,na.rm=TRUE)/sum(usable_both) else NA_real_),by=.(category,p,h,split)]
save_csv(s[split!='test'],'summary_train_validation'); save_csv(s[split=='test'],'summary_test_diagnostic')
f <- a[category=='Target' & split!='test',.(min_usable=min(usable_both),median_usable=median(usable_both),mean_imputed_fraction=mean(mean_imputed_fraction_all)),by=.(location_id,p,split)]
save_csv(dcast(f,location_id+p~split,value.var=c('min_usable','median_usable','mean_imputed_fraction')),'target_feasibility_train_validation')
# Test response eligibility is independent of p under complete predictors.
e <- a[category=='Target' & split=='test' & p==6L,.(location_id,h,possible_windows,usable_both)]
e[,`:=`(broad=usable_both>=1L,primary=usable_both>=ceiling(.25*possible_windows),sensitivity=usable_both>=ceiling(.50*possible_windows))]
save_csv(e,'target_test_eligibility')
es <- e[,.(n_targets=.N,broad=sum(broad),primary=sum(primary),sensitivity=sum(sensitivity)),by=h]; setorder(es,h)
save_csv(es,'target_test_coverage_by_horizon')
common <- e[,.(broad=all(broad),primary=all(primary),sensitivity=all(sensitivity)),by=location_id]
save_csv(common,'target_test_common_horizons')
print(s[category=='Target' & split!='test' & h %in% c(1L,12L)])
print(es); print(common[,.(broad=sum(broad),primary=sum(primary),sensitivity=sum(sensitivity))])
cat('Complete. Test eligibility is for evaluation only; no lag selected or model fitted.\n')
