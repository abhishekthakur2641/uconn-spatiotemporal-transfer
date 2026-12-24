library(data.table)
library(ggplot2)
library(maps)
library(patchwork)
indir <- '12_forecast_evaluation'
outdir <- '13_spatial_analysis_visualization'
dir.create(outdir,showWarnings=FALSE)
read <- function(f) fread(file.path(indir,paste0(f,'.csv')))
H <- read('horizon_summary'); P <- read('paired_horizon_summary'); O <- read('overall_summary'); S <- read('spatial_summary'); M <- read('missingness_summary'); I <- read('imputation_summary')
models <- c('TO','PL_EW','PL_TD','TL_EW','TL_TD')
cols <- setNames(c('#222222','#0072B2','#009E73','#D55E00','#CC79A7'),models)
for(z in list(H,P,O,S,M,I)) {stopifnot(all(z$model %in% models)); z[,model:=factor(model,levels=models)]}
stopifnot(nrow(H)==360L,nrow(P)==576L,nrow(O)==15L,nrow(S)==7345L,uniqueN(S[population=='primary',location_id])==636L)
base <- theme_bw(base_size=11)+theme(legend.position='bottom',legend.box='vertical',panel.grid.minor=element_blank(),strip.background=element_rect(fill='grey95'),plot.title=element_text(face='bold'))
sc <- scale_color_manual(values=cols)
save <- function(p,n,w=8,h=4.5) {ggsave(file.path(outdir,paste0(n,'.png')),p,width=w,height=h,dpi=300,bg='white'); ggsave(file.path(outdir,paste0(n,'.pdf')),p,width=w,height=h,bg='white'); cat('Saved:',n,'\n')}
lineplot <- function(z,y,ylab,zero=FALSE) {p <- ggplot(z,aes(x=h,y=.data[[y]],colour=model,group=model))+geom_line(linewidth=.7)+geom_point(size=1.3)+facet_wrap(~response,labeller=as_labeller(c(u='Eastward (u)',v='Northward (v)')))+scale_x_continuous(breaks=1:12)+sc+labs(x='Forecast horizon (hours)',y=ylab,colour='Model')+base; if(zero) p <- p+geom_hline(yintercept=0,linetype=2); p}
h <- H[population=='primary']; p <- P[population=='primary']; s <- S[population=='primary' & model!='TO']
save(lineplot(h,'mean_RMSE','Mean RMSE (m/s)'),'01_rmse_horizon')
save(lineplot(h,'mean_MAE','Mean MAE (m/s)'),'02_mae_horizon')
save(lineplot(h[model!='TO'],'mean_RI_RMSE','Mean relative RMSE improvement (%)',TRUE),'03_relative_improvement_horizon')
coast <- map_data('world',region=c('USA','Canada'))
lim <- 5; stopifnot(all(is.finite(s$mean_RI)))
map <- ggplot()+geom_polygon(data=coast,aes(long,lat,group=group),fill='grey90',colour='grey65',linewidth=.2)+geom_point(data=s,aes(lon,lat,colour=mean_RI),size=1.1)+facet_wrap(~model,ncol=2)+scale_colour_gradient2(low='#B2182B',mid='white',high='#2166AC',midpoint=0,limits=c(-lim,lim),oob=scales::squish,breaks=c(-5,-2.5,0,2.5,5),labels=c('<= -5','-2.5','0','2.5','>= 5'))+coord_quickmap(xlim=range(s$lon)+c(-.4,.4),ylim=range(s$lat)+c(-.4,.4),expand=FALSE)+labs(x='Longitude (degrees)',y='Latitude (degrees)',colour='Mean RI (%)',caption='Colors saturated at +/-5%; numerical values unchanged.')+base
save(map,'04_spatial_improvement',8,7)
save(lineplot(p[benchmark=='TO'],'negative_pct','Negative transfer (%)'),'05_negative_transfer_horizon')
save(lineplot(p[benchmark=='TO'],'positive_pct','Positive transfer (%)'),'05b_positive_transfer_horizon')
q <- p[(model=='TL_EW' & benchmark=='PL_EW') | (model=='TL_TD' & benchmark=='PL_TD')]
save(lineplot(q,'mean_RI','Incremental correction improvement (%)',TRUE),'06_correction_horizon')
strat <- function(z,b,lab) {z <- copy(z[population=='primary' & model!='TO']); lev <- if(b=='missingness_bin') c('[50,55]','(55,60]','(60,65]','(65,70]','(70,75]') else c('[0,0.25]','(0.25,0.5]','(0.5,0.75]','(0.75,1]'); stopifnot(all(z[[b]] %in% lev)); z[,bin:=factor(get(b),levels=lev)]; counts <- unique(z[,.(bin,n_specs)]); stopifnot(!anyDuplicated(counts$bin)); axis_labels <- setNames(paste0(counts$bin,'\n(n=',counts$n_specs,')'),as.character(counts$bin)); ggplot(z,aes(bin,mean_RI_RMSE,colour=model,group=model))+geom_hline(yintercept=0,linetype=2)+geom_line()+geom_point(size=2)+scale_x_discrete(labels=axis_labels,drop=FALSE)+sc+labs(x=lab,y='Mean relative RMSE improvement (%)',colour='Model')+base}
save(strat(M,'missingness_bin','Training missingness (%)'),'07_training_missingness')
save(strat(I,'imputation_bin','Mean imputed predictor fraction'),'08_predictor_imputation')
O[,population:=factor(population,levels=c('broad','primary','sensitivity'))]
save(ggplot(O[model!='TO'],aes(population,mean_RI_RMSE,fill=model))+geom_col(position='dodge')+geom_hline(yintercept=0)+scale_fill_manual(values=cols)+labs(x='Evaluation population',y='Mean relative RMSE improvement (%)',fill='Model')+base,'09_population_sensitivity')
save(ggplot(s,aes(model,mean_RI,fill=model))+geom_hline(yintercept=0,linetype=2)+geom_boxplot(outlier.size=.8)+scale_fill_manual(values=cols)+labs(x='Model',y='Location-average relative improvement (%)')+base+theme(legend.position='none'),'10_location_improvement_distribution')
# Consolidated manuscript figures (individual figures are retained).
a <- lineplot(h,'mean_RMSE','Mean RMSE (m/s)') / lineplot(h[model!='TO'],'mean_RI_RMSE','Mean relative RMSE improvement (%)',TRUE)
save(a,'Manuscript_A_forecast_performance',8,8)
save(map,'Manuscript_B_spatial_improvement',8,7)
cplot <- lineplot(p[benchmark=='TO'],'negative_pct','Negative transfer (%)') / lineplot(q,'mean_RI','Incremental correction improvement (%)',TRUE)
save(cplot,'Manuscript_C_transfer_reliability',8,8)
dplot <- strat(M,'missingness_bin','Training missingness (%)') / (ggplot(O[model!='TO'],aes(population,mean_RI_RMSE,fill=model))+geom_col(position='dodge')+geom_hline(yintercept=0)+scale_fill_manual(values=cols)+labs(x='Evaluation population',y='Mean relative RMSE improvement (%)',fill='Model')+base)
save(dplot,'Manuscript_D_missingness_robustness',8,8)
cat('Complete. No model fitting or test-based selection.\n')
