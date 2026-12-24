# STAT 5845: training-only informative auxiliary-source rankings
library(data.table)
library(ggplot2)
out <- '08_auxiliary_source_selection'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'plots'),showWarnings=FALSE)
save_csv <- function(x,n) fwrite(x,file.path(out,paste0(n,'.csv')))
x <- fread('07_location_characteristics/location_characteristics_combined.csv')
setorder(x,location_id)
groups <- list(coastal='coast_distance_km',tidal=c('tidal_r2_uv','amplitude_u_M2','amplitude_v_M2'),temporal=c(paste0('acf_u_',c(1,6,24,48)),paste0('acf_v_',c(1,6,24,48))),distributional=c('mean_u','mean_v','sd_u','sd_v','cor_uv'))
f <- unlist(groups,use.names=FALSE)
stopifnot(nrow(x)==5287L,!anyDuplicated(x$location_id),all(x$category %in% c('Target','Auxiliary')),all(is.finite(as.matrix(x[,c('lat','lon',f),with=FALSE]))))
t <- x[category=='Target']; a <- x[category=='Auxiliary']
stopifnot(nrow(t)==1009L,nrow(a)==4278L)
mu <- colMeans(as.matrix(a[,..f])); sig <- apply(as.matrix(a[,..f]),2,sd)
stopifnot(all(is.finite(sig)),all(sig>0))
standardize <- function(d) sweep(sweep(as.matrix(d[,..f]),2,mu,'-'),2,sig,'/')
zt <- standardize(t); za <- standardize(a)
save_csv(data.table(feature=f,group=rep(names(groups),lengths(groups)),auxiliary_mean=mu,auxiliary_sd=sig),'feature_scaling')
rad <- pi/180
rows <- vector('list',nrow(t))
for(i in seq_len(nrow(t))) {
  q <- sin((a$lat-t$lat[i])*rad/2)^2+cos(t$lat[i]*rad)*cos(a$lat*rad)*sin((a$lon-t$lon[i])*rad/2)^2
  d <- 2*6371.0088*asin(sqrt(pmin(1,pmax(0,q))))
  j <- order(d,a$location_id)[1:50]
  r <- data.table(target_id=t$location_id[i],auxiliary_id=a$location_id[j],geographic_rank=1:50,distance_km=d[j],auxiliary_missing_pct=a$missing_train_u_pct[j],D_geographic=d[j]^2)
  for(g in names(groups)) {
    cols <- groups[[g]]
    r[[paste0('D_',g)]] <- rowMeans(sweep(za[j,cols,drop=FALSE],2,zt[i,cols],'-')^2)
  }
  rows[[i]] <- r
}
pairs <- rbindlist(rows)
g <- c('geographic',names(groups)); raw <- paste0('D_',g); norm <- paste0('N_',g)
s <- vapply(pairs[,..raw],median,numeric(1))
stopifnot(nrow(pairs)==50450L,!anyDuplicated(pairs,by=c('target_id','auxiliary_id')),all(is.finite(s)),all(s>0))
for(j in seq_along(g)) pairs[[norm[j]]] <- pairs[[raw[j]]]/s[j]
save_csv(data.table(group=g,median_raw_distance=unname(s)),'group_normalization')
W <- rbind(equal_weight=rep(.2,5),temporal_dominant=c(.1,.1,.15,.5,.15)); colnames(W)<-g
save_csv(data.table(strategy=rownames(W),as.data.table(W)),'strategy_weights')
rankings <- rbindlist(lapply(seq_len(nrow(W)),function(j){
  r <- copy(pairs); r[,strategy:=rownames(W)[j]]
  r[,score:=as.numeric(as.matrix(r[,..norm]) %*% W[j,])]
  setorder(r,target_id,score,geographic_rank,auxiliary_id)
  r[,rank:=seq_len(.N),by=target_id]; r
}))
stopifnot(nrow(rankings)==100900L,all(is.finite(rankings$score)))
save_csv(rankings,'auxiliary_rankings')
K <- c(1L,3L,5L,10L)
sets <- rbindlist(lapply(K,function(k) {r<-rankings[rank<=k]; r[,K:=k]; r}))
stopifnot(nrow(sets)==38342L,all(sets[,.N,by=.(target_id,strategy,K)][,N==K]))
save_csv(sets,'auxiliary_sets')
summary <- sets[,.(n_targets=uniqueN(target_id),n_pairs=.N,mean_distance_km=mean(distance_km),median_distance_km=median(distance_km),max_distance_km=max(distance_km),mean_auxiliary_missing_pct=mean(auxiliary_missing_pct),mean_geographic_rank=mean(geographic_rank)),by=.(strategy,K)]
save_csv(summary,'selection_summary')
# Compare membership of temporal-dominant sets with equal-weight sets.
eq <- sets[strategy=='equal_weight',.(target_id,K,auxiliary_id,equal=TRUE)]
ov <- merge(sets[strategy=='temporal_dominant',.(target_id,K,auxiliary_id)],eq,by=c('target_id','K','auxiliary_id'),all.x=TRUE)
ov <- ov[,.(overlap_equal=sum(!is.na(equal))),by=.(target_id,K)]
ov[,fraction_equal:=overlap_equal/K]
stopifnot(nrow(ov)==4036L,all(ov$fraction_equal>=0 & ov$fraction_equal<=1))
save_csv(ov,'selection_overlap_by_target')
save_csv(ov[,.(mean_overlap_equal=mean(fraction_equal)),by=K],'selection_overlap_summary')
# Realized contributions, not nominal weights.
contrib <- rbindlist(lapply(seq_len(nrow(W)),function(j){r<-sets[strategy==rownames(W)[j]]; rbindlist(lapply(seq_along(g),function(k) r[,.(group=g[k],mean_weighted_distance=mean(get(norm[k])*W[j,k])),by=.(strategy,K)]))}))
contrib[,fraction:=if(sum(mean_weighted_distance)>0) mean_weighted_distance/sum(mean_weighted_distance) else NA_real_,by=.(strategy,K)]
save_csv(contrib,'group_contributions')
for(v in c('distance_km','geographic_rank','auxiliary_missing_pct')) {
  p <- ggplot(sets,aes(x=factor(K),y=.data[[v]],fill=strategy))+geom_boxplot(outlier.size=.25)+theme_bw()+labs(x='Number of sources',y=v,fill='Strategy')
  ggsave(file.path(out,'plots',paste0(v,'.png')),p,width=9,height=5,dpi=200)
}
p <- ggplot(ov,aes(x=factor(K),y=fraction_equal))+geom_boxplot()+theme_bw()+labs(x='Number of sources',y='Fraction shared with equal-weight')
ggsave(file.path(out,'plots','overlap_equal.png'),p,width=9,height=5,dpi=200)
print(data.table(group=g,median_raw_distance=unname(s))); print(summary); print(contrib)
cat('Step 08 complete. Rankings only; K not selected and no forecasting model fitted.\n')
