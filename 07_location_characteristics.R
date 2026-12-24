# STAT 5845: observed training-only location characteristics
library(data.table)
library(sf)
library(rnaturalearth)
library(ggplot2)
out <- '07_location_characteristics'; dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'plots'),showWarnings=FALSE)
save <- function(x,n) fwrite(x,file.path(out,paste0(n,'.csv')))
loc <- fread('03_forecasting_data_preparation/training_location_classification.csv')[category %in% c('Target','Auxiliary')]
setorder(loc,location_id)
z <- fread('04_temporal_imputation/imputed_predictors.csv',select=c('location_id','hour_idx','split','imputation','u','v'))[split=='train']
setorder(z,location_id,hour_idx)
stopifnot(nrow(loc)==5287L,nrow(z)==5287L*949L,identical(as.integer(z$location_id),rep(as.integer(loc$location_id),each=949L)),identical(as.integer(z$hour_idx),rep(1:949,5287L)),all(z$imputation %in% 0:1),all(is.finite(z$u)==(z$imputation==0L)),all(is.finite(z$v)==(z$imputation==0L)))
# Natural Earth coastline; distance to mapped shoreline, not bathymetry.
coast <- rnaturalearth::ne_coastline(scale=50,returnclass='sf')
pts <- st_as_sf(loc,coords=c('lon','lat'),crs=4326)
old_s2 <- sf_use_s2(); sf_use_s2(TRUE)
near <- st_nearest_feature(pts,coast)
dist_km <- as.numeric(st_distance(pts,coast[near,],by_element=TRUE))/1000
sf_use_s2(old_s2)
geo <- loc[,.(location_id,lat,lon,category,missing_train_u_pct)]
geo[,coast_distance_km:=dist_km]; save(geo,'location_geographic_characteristics')
# Standard constituent angular speeds in degrees per hour; common epoch hour_idx=1.
speed <- c(M2=28.9841042,K1=15.0410686,S2=30,N2=28.4397295,O1=13.9430356,M4=57.9682084)
phase <- outer(0:948,unname(speed)*pi/180)
D <- cbind(1,cos(phase),sin(phase)); M <- length(speed)
lags <- c(1L,6L,12L,24L,48L)
min_pairs <- 30L
safe_cor <- function(a,b) {ok <- is.finite(a)&is.finite(b); n <- sum(ok); r <- if(n>=min_pairs && sd(a[ok])>0 && sd(b[ok])>0) cor(a[ok],b[ok]) else NA_real_; c(r=r,n=n)}
stat <- tide <- coef_rows <- diag <- vector('list',nrow(loc))
for(i in seq_len(nrow(loc))) {
  id <- loc$location_id[i]; ix <- (i-1L)*949L+1:949
  u <- z$u[ix]; v <- z$v[ix]; ok <- is.finite(u)&is.finite(v); n <- sum(ok)
  stopifnot(n>=238L,abs(100*(1-n/949)-loc$missing_train_u_pct[i])<1e-6)
  s <- data.table(location_id=id,n_observed=n,mean_u=mean(u[ok]),mean_v=mean(v[ok]),sd_u=sd(u[ok]),sd_v=sd(v[ok]),cor_uv=safe_cor(u,v)[1])
  for(cmp in c('u','v')) { y <- if(cmp=='u') u else v
    for(k in lags) { a <- safe_cor(y[1:(949-k)],y[(k+1):949]); s[[paste0('acf_',cmp,'_',k)]] <- a[1]; s[[paste0('n_pairs_',cmp,'_',k)]] <- as.integer(a[2]) }
  }
  stat[[i]] <- s
  X <- D[ok,,drop=FALSE]; Y <- cbind(u[ok],v[ok]); fit <- lm.fit(X,Y)
  cond <- kappa(X,exact=TRUE); valid <- fit$rank==ncol(X) && is.finite(cond) && cond<=1e6
  B <- if(valid) fit$coefficients else matrix(NA_real_,ncol(X),2)
  sst <- colSums(sweep(Y,2,colMeans(Y),'-')^2)
  sse <- if(valid) colSums(fit$residuals^2) else c(NA_real_,NA_real_)
  ratio <- ifelse(sst>0,1-sse/sst,NA_real_)
  tide[[i]] <- data.table(location_id=id,tidal_r2_u=ratio[1],tidal_r2_v=ratio[2],tidal_r2_uv=if(sum(sst)>0) 1-sum(sse)/sum(sst) else NA_real_,tidal_mean_u=B[1,1],tidal_mean_v=B[1,2])
  coef_rows[[i]] <- rbindlist(lapply(1:2,function(j) {a <- B[1+seq_len(M),j]; b <- B[1+M+seq_len(M),j]; amp <- sqrt(a^2+b^2); data.table(location_id=id,component=c('u','v')[j],constituent=names(speed),cos_coef=a,sin_coef=b,amplitude=amp,phase_rad=ifelse(amp>0,atan2(b,a),NA_real_))}))
  diag[[i]] <- data.table(location_id=id,n_observed=n,harmonic_rank=fit$rank,condition_number=cond,harmonic_valid=valid,zero_variance_u=sst[1]==0,zero_variance_v=sst[2]==0,n_unavailable_acf=sum(is.na(unlist(s[,grep('^acf_',names(s)),with=FALSE]))))
}
s <- rbindlist(stat); t <- rbindlist(tide); cf <- rbindlist(coef_rows); d <- rbindlist(diag)
stopifnot(nrow(cf)==5287L*12L,all(is.finite(geo$coast_distance_km)))
combined <- Reduce(function(a,b) merge(a,b,by='location_id',all.x=TRUE),list(geo,s,t))
# Add constituent features in wide form, preserving circular phase via sine/cosine coefficients.
w <- dcast(cf,location_id~component+constituent,value.var=c('cos_coef','sin_coef','amplitude','phase_rad'))
combined <- merge(combined,w,by='location_id',all.x=TRUE)
save(s,'location_statistical_characteristics'); save(t,'location_tidal_characteristics'); save(cf,'location_tidal_coefficients'); save(d,'location_characteristics_diagnostics'); save(combined,'location_characteristics_combined')
# Maps use the same coastline as the distance calculation.
region <- suppressWarnings(st_crop(coast,xmin=min(loc$lon)-1,xmax=max(loc$lon)+1,ymin=min(loc$lat)-1,ymax=max(loc$lat)+1))
for(f in c('coast_distance_km','tidal_r2_u','tidal_r2_v','tidal_r2_uv','amplitude_u_M2','amplitude_v_M2','acf_u_12','acf_v_12','acf_u_48','acf_v_48')) {
  g <- ggplot()+geom_sf(data=region,colour='grey45',linewidth=.25)+geom_point(data=combined,aes(x=lon,y=lat,colour=.data[[f]]),size=.65)+scale_colour_viridis_c(na.value='grey80')+coord_sf(xlim=range(loc$lon),ylim=range(loc$lat),expand=FALSE)+facet_wrap(~category)+labs(x='Longitude',y='Latitude',colour=f,title=f)+theme_bw()
  ggsave(file.path(out,'plots',paste0(f,'.png')),g,width=10,height=5,dpi=200)
}
print(merge(d,geo[,.(location_id,category)],by='location_id')[,.(n=.N,invalid_harmonics=sum(!harmonic_valid),locations_missing_acf=sum(n_unavailable_acf>0),max_condition=max(condition_number)),by=category])
print(combined[,.(n=.N,median_coast_km=median(coast_distance_km),median_tidal_r2=median(tidal_r2_uv,na.rm=TRUE)),by=category])
cat('Step 07 complete. No sources selected.\n')
