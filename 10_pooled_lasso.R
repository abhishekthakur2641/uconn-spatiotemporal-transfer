# STAT 5845: pooled LASSO; global K selection, target-only validation
library(data.table)
library(glmnet)
out <- '10_pooled_lasso'; dir.create(out,recursive=TRUE,showWarnings=FALSE)
T0 <- 949L; V0 <- 1266L; N <- 1583L; p <- 48L; H <- 1:12; Kgrid <- c(1L,3L,5L,10L)
rho <- exp(seq(0,log(1e-4),length.out=100L)); tol <- 1e-10
strategies <- c('equal_weight','temporal_dominant')
a <- fread('08_auxiliary_source_selection/auxiliary_sets.csv',select=c('target_id','auxiliary_id','strategy','K','rank'))
stopifnot(setequal(a$strategy,strategies),nrow(a)==38342L,!anyDuplicated(a,by=c('target_id','strategy','K','auxiliary_id')))
setkey(a,target_id,strategy,K,rank)
ids <- sort(unique(a$target_id)); stopifnot(length(ids)==1009L,all(a[, .N,by=.(target_id,strategy,K)]$N==a[, .N,by=.(target_id,strategy,K)]$K))
q <- fread('06_lag_order_selection/selected_lambdas.csv'); stopifnot(all(q$p==p),nrow(q)==24216L,setequal(q$location_id,ids))
common <- q[,.(ok=all(n_validation>=50L)),by=location_id][ok==TRUE,location_id]; stopifnot(length(common)==928L)
cal <- fread('03_forecasting_data_preparation/calendar_splits.csv'); setorder(cal,hour_idx)
stopifnot(identical(as.integer(cal$hour_idx),seq_len(N)),identical(cal$split,rep(c('train','validation','test'),c(T0,V0-T0,N-V0))))
z <- fread('04_temporal_imputation/imputed_predictors.csv',select=c('location_id','hour_idx','imputation','u','v','u_predictor','v_predictor'))
needed <- sort(unique(c(ids,a$auxiliary_id))); z <- z[location_id %in% needed]; setkey(z,location_id,hour_idx)
stopifnot(nrow(z)==length(needed)*N,!anyDuplicated(z,by=c('location_id','hour_idx')),all(is.finite(z$u_predictor)),all(is.finite(z$v_predictor)),all(is.finite(z$u)==(z$imputation==0L)),all(is.finite(z$v)==(z$imputation==0L)))
pn <- c(paste0('u_lag',0:47),paste0('v_lag',0:47))
design <- function(u,v) { t <- seq.int(p,length(u)); X <- cbind(sapply(0:47,function(j) u[t-j]),sapply(0:47,function(j) v[t-j])); colnames(X) <- pn; X }
load_loc <- function(id,last=N) { d <- z[.(id)][hour_idx<=last]; stopifnot(identical(as.integer(d$hour_idx),seq_len(last))); list(d=d,X=design(d$u_predictor,d$v_predictor)) }
path <- function(X,y) {
 if(sd(y)==0 || all(apply(X,2,sd)==0)) return(list(fit=NULL,lambda=rep(0,length(rho)),mu=mean(y)))
 f <- glmnet(X,y,alpha=1,family='gaussian',standardize=TRUE,intercept=TRUE,nlambda=100)
 lam <- max(f$lambda)*rho
 if(!is.finite(max(lam)) || max(lam)<=0) return(list(fit=NULL,lambda=rep(0,length(rho)),mu=mean(y)))
 list(fit=glmnet(X,y,alpha=1,family='gaussian',standardize=TRUE,intercept=TRUE,lambda=lam),lambda=lam,mu=mean(y))
}
predict_path <- function(f,X) if(is.null(f$fit)) matrix(f$mu,nrow(X),length(rho)) else as.matrix(predict(f$fit,newx=X,s=f$lambda))
block <- function(d,h,comp,end) { o <- seq.int(p,end-h); y <- d$d[[comp]]; o <- o[is.finite(y[o+h])]; list(X=d$X[o-p+1L,,drop=FALSE],y=y[o+h]) }
pool <- function(ds,h,comp,end) { b <- lapply(ds,block,h=h,comp=comp,end=end); list(X=do.call(rbind,lapply(b,`[[`,'X')),y=unlist(lapply(b,`[[`,'y'),use.names=FALSE),n=lengths(lapply(b,`[[`,'y'))) }
source_ids <- function(id,w,k) a[.(id,w,k),auxiliary_id]
get_cache <- function(id,last=N) { ii <- unique(c(id,a[.(id),auxiliary_id])); setNames(lapply(ii,load_loc,last=last),as.character(ii)) }
# Phase A: select global K using the same 928 targets as lag selection.
# No test predictors or responses are accessed in this phase.
R <- vector('list',length(common))
for(i in seq_along(common)) {
 id <- common[i]; cache <- get_cache(id,V0); d <- cache[[as.character(id)]]; rr <- list(); j <- 0L
 for(w in strategies) for(k in Kgrid) {
  ds <- cache[as.character(c(id,source_ids(id,w,k)))]; stopifnot(length(ds)==k+1L,!any(vapply(ds,is.null,logical(1))))
  for(h in H) for(comp in c('u','v')) {
   b <- pool(ds,h,comp,T0); f <- path(b$X,b$y); y <- d$d[[comp]]; va <- seq.int(T0,V0-h); va <- va[is.finite(y[va+h])]; stopifnot(length(va)>=50L)
   err <- colMeans(sweep(predict_path(f,d$X[va-p+1L,,drop=FALSE]),1,y[va+h],'-')^2); best <- which.min(err)
   j <- j+1L; rr[[j]] <- data.table(location_id=id,strategy=w,K=k,h=h,response=comp,n_train=sum(b$n),n_target_train=b$n[1],n_validation=length(va),lambda=f$lambda[best],lambda_fraction=rho[best],validation_mse=err[best])
  }
 }
 R[[i]] <- rbindlist(rr); if(i%%10L==0L) cat('K tuning:',i,'/',length(common),'\n')
}
r <- rbindlist(R); rm(R); stopifnot(nrow(r)==178176L,all(is.finite(r$validation_mse)))
s <- r[,.(n_locations=uniqueN(location_id),n_models=.N,mean_validation_mse=mean(validation_mse)),by=.(strategy,K)]; setorder(s,strategy,mean_validation_mse,K)
ks <- s[, .SD[1L],by=strategy]; print(s); print(ks)
fwrite(r,file.path(out,'K_tuning.csv')); fwrite(s,file.path(out,'K_selection_summary.csv')); fwrite(ks,file.path(out,'selected_K.csv'))
r <- merge(r,ks[,.(strategy,K)],by=c('strategy','K')); setkey(r,location_id,strategy,h,response)
# Phase B: final selected K, tune remaining targets; conditional CV with fixed source sets.
bounds <- floor(seq(floor(T0/2),T0,length.out=6L))
fold_loc <- function(d,id,k) {
 end <- bounds[k]; last <- bounds[k+1L]; set.seed(20261127L+id*10L+k)
 fill <- function(y) { y <- y[seq_len(last)]; obs <- y[seq_len(end)]; obs <- obs[is.finite(obs)]; if(length(obs)<2L) return(NULL); miss <- !is.finite(y); y[miss] <- mean(obs)+runif(sum(miss),-.1,.1)*sd(obs); y }
 u <- fill(d$d$u); v <- fill(d$d$v); if(is.null(u)||is.null(v)) return(NULL)
 list(d=d$d[seq_len(last)],X=design(u,v))
}
# Stream outputs by target, avoiding multi-gigabyte forecast objects in RAM.
files <- c('validation_forecasts','test_forecasts','coefficients','model_diagnostics'); unlink(file.path(out,paste0(files,'.csv')))
write_part <- function(x,n) { f <- file.path(out,paste0(n,'.csv')); fwrite(x,f,append=file.exists(f),col.names=!file.exists(f)) }
M <- vector('list',length(ids))
for(i in seq_along(ids)) {
  id <- ids[i]; cache <- get_cache(id); d <- cache[[as.character(id)]]; cs <- c(0,cumsum(d$d$imputation)); ff <- cc <- mm <- list(); j <- 0L
  need_cv <- any(q[location_id==id,n_validation]<50L)
  for(w in strategies) {
    k <- ks[strategy==w,K]; ii <- c(id,source_ids(id,w,k)); ds <- cache[as.character(ii)]
    folds <- if(need_cv) lapply(1:5,function(l) Map(function(dd,jj) fold_loc(dd,jj,l),ds,ii)) else NULL
    for(h in H) for(comp in c('u','v')) {
      b <- pool(ds,h,comp,T0); f <- path(b$X,b$y); y <- d$d[[comp]]; va <- seq.int(T0,V0-h); vo <- va[is.finite(y[va+h])]; te <- seq.int(V0,N-h)
      cv_n <- cv_folds <- 0L; cv_mse <- NA_real_
      if(id %in% common) {
        lookup_key <- list(id,w,h,comp)
        old <- r[lookup_key]
        stopifnot(nrow(old)==1L)
        best <- which.min(abs(log(rho)-log(old$lambda_fraction)))
        stopifnot(abs(f$lambda[best]-old$lambda)<1e-9*max(1,abs(old$lambda)))
        method <- 'holdout'
      }
      else if(length(vo)>=50L) {
        err <- colMeans(sweep(predict_path(f,d$X[vo-p+1L,,drop=FALSE]),1,y[vo+h],'-')^2)
        best <- which.min(err); method <- 'holdout'
      }
      else {
        sse <- numeric(length(rho))
        for(l in 1:5) {
          fd <- folds[[l]]; if(any(vapply(fd,is.null,logical(1)))) next
          o <- seq.int(bounds[l],bounds[l+1L]-h); o <- o[is.finite(y[o+h])]; if(!length(o)) next
          fb <- pool(fd,h,comp,bounds[l]); if(length(fb$y)<3L) next
          pf <- path(fb$X,fb$y); sse <- sse+colSums(sweep(predict_path(pf,fd[[1]]$X[o-p+1L,,drop=FALSE]),1,y[o+h],'-')^2); cv_n <- cv_n+length(o); cv_folds <- cv_folds+1L
        }
        if(cv_n>0L) {
          best <- which.min(sse); cv_mse <- sse[best]/cv_n; method <- 'forward_cv'
        } else {
          best <- 1L; method <- 'no_cv_intercept_fallback'
        }
      }
      lam <- f$lambda[best]; beta <- if(is.null(f$fit)||method=='no_cv_intercept_fallback') c(mean(b$y),rep(0,2*p)) else as.numeric(coef(f$fit,s=lam))
      o <- c(va,te); pred <- as.numeric(beta[1]+d$X[o-p+1L,,drop=FALSE]%*%beta[-1]); vm <- if(length(vo)) mean((pred[match(vo,o)]-y[vo+h])^2) else NA_real_
      if(id %in% common) stopifnot(isTRUE(all.equal(vm,old$validation_mse,tolerance=1e-7)))
      stopifnot(all(is.finite(c(beta,pred))),length(vo)==q$n_validation[q$location_id==id & q$h==h & q$response==comp])
      j <- j+1L; ff[[j]] <- data.table(location_id=id,strategy=w,K=k,h=h,response=comp,split=rep(c('validation','test'),c(length(va),length(te))),origin_idx=o,response_idx=o+h,origin_time=cal$time[o],response_time=cal$time[o+h],observed=y[o+h],forecast=pred,imputed_fraction=(cs[o+1L]-cs[o-p+1L])/p)
      cc[[j]] <- data.table(location_id=id,strategy=w,K=k,h=h,response=comp,predictor=c('(Intercept)',pn),estimate=beta)
      mm[[j]] <- data.table(location_id=id,strategy=w,K=k,h=h,response=comp,p=p,lambda=lam,lambda_fraction=rho[best],method=method,n_train=sum(b$n),n_target_train=b$n[1],n_validation=length(vo),validation_mse=vm,cv_mse=cv_mse,cv_n=cv_n,cv_folds=cv_folds,nonzero=sum(abs(beta[-1])>tol),intercept_only=all(abs(beta[-1])<=tol))
    }
  }
  f <- rbindlist(ff); m <- rbindlist(mm); bb <- rbindlist(cc)
  stopifnot(nrow(m)==48L,nrow(bb)==48L*97L,nrow(f)==2L*2L*2L*sum(318L-H),!anyDuplicated(f,by=c('strategy','h','response','split','origin_idx')))
  write_part(f[split=='validation'],'validation_forecasts'); write_part(f[split=='test'],'test_forecasts'); write_part(bb,'coefficients'); write_part(m,'model_diagnostics'); M[[i]] <- m
  if(i%%10L==0L) cat('Final fits:',i,'/',length(ids),'\n')
}
m <- rbindlist(M); stopifnot(nrow(m)==48432L)
sum_m <- m[,.(n_models=.N,mean_nonzero=mean(nonzero),intercept_only=sum(intercept_only),mean_n_train=mean(n_train),mean_n_target_train=mean(n_target_train)),by=.(strategy,K,h,response)]
fwrite(sum_m,file.path(out,'model_summary.csv')); print(m[, .N,by=.(strategy,method)]); print(ks); cat('Complete. No test accuracy used for selection.\n')
