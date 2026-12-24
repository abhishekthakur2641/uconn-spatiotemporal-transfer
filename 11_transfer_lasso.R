# STAT 5845: transfer LASSO with optional zero correction
library(data.table)
library(glmnet)
out <- '11_transfer_lasso'; dir.create(out,recursive=TRUE,showWarnings=FALSE)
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
source_ids <- function(id,w,k) { kk <- list(id,w,k); a[kk,auxiliary_id] }

bounds <- floor(seq(floor(T0/2),T0,length.out=6L))
fold_loc <- function(d,id,k) {
 end <- bounds[k]; last <- bounds[k+1L]; set.seed(20261127L+id*10L+k)
 fill <- function(y) { y <- y[seq_len(last)]; obs <- y[seq_len(end)]; obs <- obs[is.finite(obs)]; if(length(obs)<2L) return(NULL); miss <- !is.finite(y); y[miss] <- mean(obs)+runif(sum(miss),-.1,.1)*sd(obs); y }
 u <- fill(d$d$u); v <- fill(d$d$v); if(is.null(u)||is.null(v)) return(NULL)
 list(d=d$d[seq_len(last)],X=design(u,v))
}
# Read completed Step 10 outputs; never modify them.
ks <- fread('10_pooled_lasso/selected_K.csv'); stopifnot(nrow(ks)==2L,setequal(ks$strategy,strategies),all(ks$K==1L))
pl <- fread('10_pooled_lasso/model_diagnostics.csv')
pc <- fread('10_pooled_lasso/coefficients.csv')
keys <- c('location_id','strategy','h','response')
stopifnot(nrow(pl)==48432L,nrow(pc)==4697904L,!anyDuplicated(pl,by=keys),!anyDuplicated(pc,by=c(keys,'predictor')),all(pl$K==1L),all(pc$K==1L),all(pl$p==p),setequal(pl$location_id,ids),all(is.finite(pc$estimate)))
setkeyv(pl,keys); setkeyv(pc,keys)
# First candidate is exactly zero correction, followed by decreasing lambdas.
# A degenerate residual path still permits an intercept-only correction.
cor_path <- function(X,y) {
 if(length(y)<3L || !all(is.finite(y))) stop('Invalid correction training sample')
 path(X,y)
}
coef_at <- function(f,j) if(is.null(f$fit)) c(f$mu,rep(0,2*p)) else as.numeric(coef(f$fit,s=f$lambda[j]))
linpred <- function(X,b) as.numeric(b[1L]+X%*%b[-1L])
choose <- function(sse) { stopifnot(all(is.finite(sse))); which.min(sse) }
files <- c('validation_forecasts','test_forecasts','coefficients','correction_coefficients','model_diagnostics','model_summary')
# Refuse to append to a previous run accidentally.
if(any(file.exists(file.path(out,paste0(files,'.csv'))))) stop('Existing Step 11 outputs: archive or rename the output directory before a fresh run.')
write_part <- function(x,n) { f <- file.path(out,paste0(n,'.csv')); fwrite(x,f,append=file.exists(f),col.names=!file.exists(f)) }
M <- vector('list',length(ids)); start <- Sys.time()
for(i in seq_along(ids)) {
 id <- ids[i]; ii_all <- unique(c(id,unlist(lapply(strategies,function(w) source_ids(id,w,1L))))); cache <- setNames(lapply(ii_all,load_loc),as.character(ii_all)); d <- cache[[as.character(id)]]; cs <- c(0,cumsum(d$d$imputation))
 ff <- cc <- dd <- mm <- list(); j <- 0L
 for(w in strategies) {
  k <- 1L; ii <- c(id,source_ids(id,w,k)); stopifnot(length(ii)==2L); ds <- cache[as.character(ii)]
  need_cv <- any(pl[list(id,w),method]=='forward_cv')
  folds <- if(need_cv) lapply(1:5,function(l) Map(function(dat,jj) fold_loc(dat,jj,l),ds,ii)) else NULL
  for(h in H) for(comp in c('u','v')) {
   lookup <- list(id,w,h,comp); old <- pl[lookup]; co <- pc[lookup]; stopifnot(nrow(old)==1L,nrow(co)==97L,setequal(co$predictor,c('(Intercept)',pn)))
   beta <- co$estimate[match(c('(Intercept)',pn),co$predictor)]
   b <- block(d,h,comp,T0); y <- d$d[[comp]]; va <- seq.int(T0,V0-h); vo <- va[is.finite(y[va+h])]; te <- seq.int(V0,N-h)
   stopifnot(length(b$y)==old$n_target_train,length(vo)==old$n_validation)
   res <- b$y-linpred(b$X,beta); cv_n <- cv_folds <- 0L; cv_mse <- cv_pooled_mse <- NA_real_; best <- 1L; cf <- NULL
   if(old$method=='holdout') {
    cf <- cor_path(b$X,res); Xv <- d$X[vo-p+1L,,drop=FALSE]; base <- linpred(Xv,beta); e <- y[vo+h]-base
    best <- choose(c(sum(e^2),colSums(sweep(predict_path(cf,Xv),1,e,'-')^2))); method <- 'holdout'
   } else if(old$method=='forward_cv') {
    sse <- numeric(length(rho)+1L)
    for(l in 1:5) {
     fd <- folds[[l]]; if(any(vapply(fd,is.null,logical(1)))) next
     o <- seq.int(bounds[l],bounds[l+1L]-h); o <- o[is.finite(y[o+h])]; if(!length(o)) next
     fb <- pool(fd,h,comp,bounds[l]); tb <- block(fd[[1L]],h,comp,bounds[l]); if(length(fb$y)<3L || length(tb$y)<3L) next
     pf <- path(fb$X,fb$y); pj <- which.min(abs(log(rho)-log(old$lambda_fraction))); pb <- coef_at(pf,pj)
     cp <- cor_path(tb$X,tb$y-linpred(tb$X,pb)); Xv <- fd[[1L]]$X[o-p+1L,,drop=FALSE]; e <- y[o+h]-linpred(Xv,pb)
     sse <- sse+c(sum(e^2),colSums(sweep(predict_path(cp,Xv),1,e,'-')^2)); cv_n <- cv_n+length(o); cv_folds <- cv_folds+1L
    }
    if(cv_n>0L) { best <- choose(sse); cv_mse <- sse[best]/cv_n; cv_pooled_mse <- sse[1L]/cv_n; method <- 'forward_cv'; if(best>1L) cf <- cor_path(b$X,res) } else method <- 'no_cv_zero_correction'
   } else { stopifnot(old$method=='no_cv_intercept_fallback'); method <- 'no_cv_zero_correction' }
   delta <- if(best==1L) rep(0,2*p+1L) else coef_at(cf,best-1L)
   lam <- if(best==1L) NA_real_ else cf$lambda[best-1L]; frac <- if(best==1L) NA_real_ else rho[best-1L]
   final <- beta+delta; o <- c(va,te); Xo <- d$X[o-p+1L,,drop=FALSE]; pp <- linpred(Xo,beta); pred <- linpred(Xo,final)
   vm <- if(length(vo)) mean((pred[match(vo,o)]-y[vo+h])^2) else NA_real_; pm <- if(length(vo)) mean((pp[match(vo,o)]-y[vo+h])^2) else NA_real_
   stopifnot(isTRUE(all.equal(pm,old$validation_mse,tolerance=1e-7)),all(is.finite(c(final,delta,pred))))
   if(method=='holdout') stopifnot(vm<=pm+1e-9*max(1,pm))
   if(best==1L) stopifnot(identical(pred,pp))
   nc <- sum(abs(delta[-1L])>tol); nf <- sum(abs(final[-1L])>tol); typ <- if(best==1L) 'no_correction' else if(nc==0L) 'intercept_only' else 'sparse_correction'
   j <- j+1L
   ff[[j]] <- data.table(location_id=id,strategy=w,K=k,h=h,response=comp,split=rep(c('validation','test'),c(length(va),length(te))),origin_idx=o,response_idx=o+h,origin_time=cal$time[o],response_time=cal$time[o+h],observed=y[o+h],forecast=pred,imputed_fraction=(cs[o+1L]-cs[o-p+1L])/p)
   cc[[j]] <- data.table(location_id=id,strategy=w,K=k,h=h,response=comp,predictor=c('(Intercept)',pn),estimate=final)
   dd[[j]] <- data.table(location_id=id,strategy=w,K=k,h=h,response=comp,predictor=c('(Intercept)',pn),estimate=delta)
   mm[[j]] <- data.table(location_id=id,strategy=w,K=k,h=h,response=comp,p=p,pooled_lambda=old$lambda,pooled_lambda_fraction=old$lambda_fraction,correction_lambda=lam,correction_lambda_fraction=frac,method=method,correction_type=typ,n_train=old$n_train,n_target_train=length(b$y),n_validation=length(vo),pooled_validation_mse=pm,validation_mse=vm,cv_mse=cv_mse,cv_pooled_mse=cv_pooled_mse,cv_n=cv_n,cv_folds=cv_folds,correction_nonzero=nc,nonzero=nf,intercept_only=nf==0L,intercept_correction=delta[1L])
  }
 }
 f <- rbindlist(ff); m <- rbindlist(mm); cb <- rbindlist(cc); db <- rbindlist(dd)
 stopifnot(nrow(m)==48L,nrow(cb)==4656L,nrow(db)==4656L,nrow(f)==29904L,!anyDuplicated(f,by=c('strategy','h','response','split','origin_idx')))
 write_part(f[split=='validation'],'validation_forecasts'); write_part(f[split=='test'],'test_forecasts'); write_part(cb,'coefficients'); write_part(db,'correction_coefficients'); write_part(m,'model_diagnostics'); M[[i]] <- m
 if(i%%10L==0L || i==1L || i==length(ids)) cat('Transfer fits:',i,'/',length(ids),'Elapsed minutes:',round(as.numeric(difftime(Sys.time(),start,units='mins')),2),'\n')
}
m <- rbindlist(M); stopifnot(nrow(m)==48432L,!anyDuplicated(m,by=keys))
sum_m <- m[,.(n_models=.N,mean_nonzero=mean(nonzero),intercept_only=sum(intercept_only),mean_correction_nonzero=mean(correction_nonzero),no_correction=sum(correction_type=='no_correction'),intercept_only_correction=sum(correction_type=='intercept_only'),sparse_correction=sum(correction_type=='sparse_correction'),mean_n_train=mean(n_train),mean_n_target_train=mean(n_target_train),mean_pooled_validation_mse=mean(pooled_validation_mse,na.rm=TRUE),mean_validation_mse=mean(validation_mse,na.rm=TRUE)),by=.(strategy,K,h,response)]
stopifnot(nrow(sum_m)==48L); fwrite(sum_m,file.path(out,'model_summary.csv'))
print(m[,.N,by=.(strategy,method)]); print(m[,.N,by=.(strategy,correction_type)]); cat('Complete. No test accuracy used for selection.\n')
