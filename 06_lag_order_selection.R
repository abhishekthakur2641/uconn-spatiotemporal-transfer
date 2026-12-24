# STAT 5845: chronological LASSO tuning and common lag selection
library(data.table)
library(glmnet)
out <- '06_lag_order_selection'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
set.seed(20261127)
p_values <- c(6L,12L,24L,48L); H <- 1:12
T0 <- 949L; V0 <- 1266L; min_val <- 50L
rho <- exp(seq(0,log(1e-4),length.out=100L))
loc <- fread('03_forecasting_data_preparation/target_candidates_train.csv')
z <- fread('04_temporal_imputation/imputed_predictors.csv',select=c('location_id','hour_idx','u','v','u_predictor','v_predictor'))
z <- z[location_id %in% loc$location_id & hour_idx<=V0]
setorder(z,location_id,hour_idx)
stopifnot(nrow(loc)==1009L,nrow(z)==1009L*V0,!anyDuplicated(z,by=c('location_id','hour_idx')),all(is.finite(z$u_predictor)),all(is.finite(z$v_predictor)))
# Design indexed by forecast origin; never compress the hourly grid.
design <- function(u,v,p) {
 t <- seq.int(p,length(u)); X <- cbind(sapply(0:(p-1L),function(j) u[t-j]),sapply(0:(p-1L),function(j) v[t-j]))
 colnames(X) <- c(paste0('u_lag',0:(p-1L)),paste0('v_lag',0:(p-1L)))
 X
}
# Relative lambda grid permits comparison across fold-specific scales.
path <- function(X,y) {
 stopifnot(nrow(X)>=3L,all(is.finite(y)))
 if(sd(y)==0 || all(apply(X,2,sd)==0)) return(list(fit=NULL,lambda=rep(0,length(rho)),mu=mean(y)))
 f <- glmnet(X,y,alpha=1,family='gaussian',standardize=TRUE,intercept=TRUE,nlambda=100)
 lam <- max(f$lambda)*rho
 if(!is.finite(max(lam)) || max(lam)<=0) return(list(fit=NULL,lambda=rep(0,length(rho)),mu=mean(y)))
 list(fit=glmnet(X,y,alpha=1,family='gaussian',standardize=TRUE,intercept=TRUE,lambda=lam),lambda=lam,mu=mean(y))
}
predict_path <- function(f,X) {
 if(is.null(f$fit)) return(matrix(f$mu,nrow(X),length(rho)))
 as.matrix(predict(f$fit,newx=X,s=f$lambda))
}
# Fold boundaries in clock hours, not observed-row indices.
bounds <- floor(seq(floor(T0/2),T0,length.out=6L))
fill <- function(y,end) {
 obs <- y[seq_len(end)]; obs <- obs[is.finite(obs)]
 if(length(obs)<2L) return(NULL)
 y[!is.finite(y)] <- mean(obs)+runif(sum(!is.finite(y)),-.1,.1)*sd(obs)
 y
}
rows <- vector('list',nrow(loc)); ids <- sort(loc$location_id)
for(i in seq_along(ids)) {
 id <- ids[i]; d <- z[location_id==id]; stopifnot(identical(as.integer(d$hour_idx),seq_len(V0)))
 # Shared fold imputations for every p, h and component at this location.
 fold_data <- lapply(seq_len(5L),function(k) {
  end <- bounds[k]; last <- bounds[k+1L]
  u <- fill(d$u[seq_len(last)],end); v <- fill(d$v[seq_len(last)],end)
  if(is.null(u)||is.null(v)) return(NULL)
  list(u=u,v=v,end=end,last=last)
 })
 rr <- list(); j <- 0L
 for(p in p_values) {
  X <- design(d$u_predictor,d$v_predictor,p)
  FX <- lapply(fold_data,function(f) if(is.null(f)) NULL else design(f$u,f$v,p))
  for(h in H) for(c in c('u','v')) {
   y <- d[[c]]
   tr <- seq.int(p,T0-h); tr <- tr[is.finite(y[tr+h])]
   va <- seq.int(T0,V0-h); va <- va[is.finite(y[va+h])]
   f <- path(X[tr-p+1L,,drop=FALSE],y[tr+h])
   cv_n <- 0L; cv_folds <- 0L; val_mse <- NA_real_; cv_mse <- NA_real_
   if(length(va)>=min_val) {
    err <- colMeans(sweep(predict_path(f,X[va-p+1L,,drop=FALSE]),1,y[va+h],'-')^2)
    best <- which.min(err); val_mse <- err[best]; method <- 'holdout'
   } else {
    sse <- numeric(length(rho))
    for(k in seq_len(5L)) {
     fd <- fold_data[[k]]; if(is.null(fd)) next
     a <- seq.int(p,fd$end-h); a <- a[is.finite(y[a+h])]
     b <- seq.int(fd$end,fd$last-h); b <- b[is.finite(y[b+h])]
     if(length(a)<3L || !length(b)) next
     ff <- path(FX[[k]][a-p+1L,,drop=FALSE],y[a+h])
     sse <- sse+colSums(sweep(predict_path(ff,FX[[k]][b-p+1L,,drop=FALSE]),1,y[b+h],'-')^2)
     cv_n <- cv_n+length(b); cv_folds <- cv_folds+1L
    }
    if(cv_n>0L) {best <- which.min(sse/cv_n); cv_mse <- sse[best]/cv_n; method <- 'forward_cv'}
    else {best <- 1L; method <- 'no_cv_intercept_fallback'}
   }
   j <- j+1L; rr[[j]] <- data.table(location_id=id,p=p,h=h,response=c,n_train=length(tr),n_validation=length(va),method=method,lambda=f$lambda[best],lambda_fraction=rho[best],validation_mse=val_mse,cv_mse=cv_mse,cv_n=cv_n,cv_folds=cv_folds,grid_boundary=best %in% c(1L,length(rho)))
  }
 }
 rows[[i]] <- rbindlist(rr)
 if(i%%25L==0L) cat('Completed',i,'of',length(ids),'targets\n')
}
a <- rbindlist(rows); stopifnot(nrow(a)==1009L*4L*12L*2L)
common <- a[,.(eligible=all(n_validation>=min_val)),by=location_id][eligible==TRUE,location_id]
stopifnot(length(common)>0L)
s <- a[location_id %in% common,.(n_locations=uniqueN(location_id),n_models=.N,mean_validation_mse=mean(validation_mse)),by=p]
setorder(s,mean_validation_mse,p); p_star <- s$p[1L]
fwrite(a,file.path(out,'lambda_tuning_all_lags.csv'))
fwrite(s,file.path(out,'lag_selection_summary.csv'))
fwrite(a[p==p_star],file.path(out,'selected_lambdas.csv'))
fwrite(data.table(p_selected=p_star,n_common_validation_targets=length(common)),file.path(out,'selected_lag.csv'))
fwrite(a[, .N,by=.(p,method)],file.path(out,'tuning_method_summary.csv'))
print(s); print(a[p==p_star,.N,by=method]); cat('Selected lag:',p_star,'\n')
