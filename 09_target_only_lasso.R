# STAT 5845: fixed training-only target LASSO, direct forecasts
library(data.table)
library(glmnet)
out <- '09_target_only_lasso'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
T0 <- 949L; V0 <- 1266L; N <- 1583L
rho <- exp(seq(0,log(1e-4),length.out=100L))
p <- fread('06_lag_order_selection/selected_lag.csv')$p_selected
stopifnot(length(p)==1L,p==48L)
a <- fread('06_lag_order_selection/selected_lambdas.csv')
loc <- fread('03_forecasting_data_preparation/target_candidates_train.csv')
cal <- fread('03_forecasting_data_preparation/calendar_splits.csv'); setorder(cal,hour_idx)
ids <- sort(loc$location_id)
stopifnot(length(ids)==1009L,nrow(a)==length(ids)*24L,all(a$p==p),setequal(a$location_id,ids),!anyDuplicated(a,by=c('location_id','h','response')),all(a$h %in% 1:12),all(a$response %in% c('u','v')),all(is.finite(a$lambda)),all(a$lambda>=0),identical(as.integer(cal$hour_idx),seq_len(N)),identical(cal$split,rep(c('train','validation','test'),c(T0,V0-T0,N-V0))))
z <- fread('04_temporal_imputation/imputed_predictors.csv',select=c('location_id','hour_idx','imputation','u','v','u_predictor','v_predictor'))
z <- z[location_id %in% ids]; setkey(z,location_id,hour_idx); setkey(a,location_id)
stopifnot(nrow(z)==length(ids)*N,!anyDuplicated(z,by=c('location_id','hour_idx')),all(z$imputation %in% 0:1),all(is.finite(z$u_predictor)),all(is.finite(z$v_predictor)),all(is.finite(z$u)==(z$imputation==0)),all(is.finite(z$v)==(z$imputation==0)))
pn <- c(paste0('u_lag',0:(p-1L)),paste0('v_lag',0:(p-1L)))
# Reproduce the full Step 06 path rather than fitting a single lambda.
path <- function(X,y) {
 if(sd(y)==0 || all(apply(X,2,sd)==0)) return(list(fit=NULL,lambda=rep(0,length(rho)),mu=mean(y)))
 f <- glmnet(X,y,alpha=1,family='gaussian',standardize=TRUE,intercept=TRUE,nlambda=100)
 lam <- max(f$lambda)*rho
 if(!is.finite(max(lam)) || max(lam)<=0) return(list(fit=NULL,lambda=rep(0,length(rho)),mu=mean(y)))
 list(fit=glmnet(X,y,alpha=1,family='gaussian',standardize=TRUE,intercept=TRUE,lambda=lam),lambda=lam,mu=mean(y))
}
F <- C <- M <- vector('list',length(ids))
for(i in seq_along(ids)) {
 id <- ids[i]; d <- z[.(id)]; aa <- a[.(id)]
 stopifnot(identical(as.integer(d$hour_idx),seq_len(N)),nrow(aa)==24L)
 t <- seq.int(p,N)
 X <- cbind(sapply(0:(p-1L),function(j) d$u_predictor[t-j]),sapply(0:(p-1L),function(j) d$v_predictor[t-j])); colnames(X) <- pn
 cs <- c(0,cumsum(d$imputation)); frac <- (cs[t+1L]-cs[t-p+1L])/p
 ff <- cc <- mm <- vector('list',24L)
 for(j in seq_len(nrow(aa))) {
  q <- aa[j]; h <- q$h; comp <- q$response; y <- d[[comp]]
  tr <- seq.int(p,T0-h); tr <- tr[is.finite(y[tr+h])]
  va <- seq.int(T0,V0-h); va_obs <- va[is.finite(y[va+h])]
  te <- seq.int(V0,N-h)
  stopifnot(length(tr)==q$n_train,length(va_obs)==q$n_validation)
  f <- path(X[tr-p+1L,,drop=FALSE],y[tr+h])
  best <- which.min(abs(log(rho)-log(q$lambda_fraction)))
  stopifnot(abs(rho[best]-q$lambda_fraction)<1e-10,abs(f$lambda[best]-q$lambda)<=1e-9*max(1,abs(q$lambda)))
  lam <- f$lambda[best]
  if(is.null(f$fit)) b <- c(f$mu,rep(0,2*p)) else b <- as.numeric(coef(f$fit,s=lam))
  pred <- function(o) if(is.null(f$fit)) rep(f$mu,length(o)) else as.numeric(predict(f$fit,newx=X[o-p+1L,,drop=FALSE],s=lam))
  pv <- pred(va); pt <- pred(te)
  vm <- if(length(va_obs)) mean((pv[match(va_obs,va)]-y[va_obs+h])^2) else NA_real_
  if(q$method=='holdout') stopifnot(isTRUE(all.equal(vm,q$validation_mse,tolerance=1e-7)))
  stopifnot(all(is.finite(c(b,pv,pt))))
  o <- c(va,te); r <- o+h
  ff[[j]] <- data.table(location_id=id,h=h,response=comp,split=rep(c('validation','test'),c(length(va),length(te))),origin_idx=o,response_idx=r,origin_time=cal$time[o],response_time=cal$time[r],observed=y[r],forecast=c(pv,pt),imputed_fraction=frac[o-p+1L])
  cc[[j]] <- data.table(location_id=id,h=h,response=comp,predictor=c('(Intercept)',pn),estimate=b)
  mm[[j]] <- data.table(location_id=id,h=h,response=comp,p=p,lambda=lam,lambda_fraction=q$lambda_fraction,method=q$method,n_train=length(tr),n_validation=length(va_obs),validation_mse=vm,nonzero=sum(b[-1L]!=0),intercept_only=all(b[-1L]==0))
 }
 F[[i]] <- rbindlist(ff); C[[i]] <- rbindlist(cc); M[[i]] <- rbindlist(mm)
 if(i%%25L==0L) cat('Completed',i,'of',length(ids),'targets\n')
}
f <- rbindlist(F); b <- rbindlist(C); m <- rbindlist(M)
stopifnot(nrow(m)==24216L,nrow(b)==24216L*97L,nrow(f)==length(ids)*2L*2L*sum(318L-(1:12)),!anyDuplicated(f,by=c('location_id','h','response','split','origin_idx')))
e <- fread('05_arx_sample_availability/target_test_eligibility.csv')
check <- f[split=='test',.(n=sum(is.finite(observed))),by=.(location_id,h,response)]
check <- merge(check,e[,.(location_id,h,usable_both)],by=c('location_id','h'))
stopifnot(nrow(check)==24216L,all(check$n==check$usable_both))
fwrite(f[split=='validation'],file.path(out,'validation_forecasts.csv'))
fwrite(f[split=='test'],file.path(out,'test_forecasts.csv'))
fwrite(b,file.path(out,'coefficients.csv')); fwrite(m,file.path(out,'model_diagnostics.csv'))
s <- m[,.(n_models=.N,mean_nonzero=mean(nonzero),median_nonzero=median(nonzero),intercept_only=sum(intercept_only),mean_n_train=mean(n_train)),by=.(response,h)]
fwrite(s,file.path(out,'model_summary.csv'))
print(m[,.(n_models=.N,intercept_only=sum(intercept_only)),by=method]); print(s)
cat('Complete. Test forecasts saved; no test accuracy used for selection.\n')
