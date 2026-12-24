# ============================================================
# WINTER NA100: ORIGINAL MISSINGNESS AND SOURCE ELIGIBILITY
# Input CSV and this script are in the R working directory.
# No imputation. Classification is based on observed u only.
# ============================================================
library(data.table)
library(ggplot2)
library(maps)

input_file <- 'hf_radar_winter_NA100.csv'
out_dir <- '01_missingness'
plot_dir <- file.path(out_dir, 'plots')
table_dir <- file.path(out_dir, 'tables')
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

x <- fread(input_file)
stopifnot(all(c('lat','lon','time','u','v') %in% names(x)))
x[, `:=`(lat=as.numeric(lat), lon=as.numeric(lon),
          u=as.numeric(u), v=as.numeric(v))]
stopifnot(!anyNA(x$lat), !anyNA(x$lon))
x[, time := as.POSIXct(time, tz='UTC', tryFormats=c(
  '%Y-%m-%d %H:%M:%OS','%Y-%m-%dT%H:%M:%OS',
  '%Y-%m-%dT%H:%M:%OSZ','%Y-%m-%d'))]
stopifnot(!anyNA(x$time))
if (anyDuplicated(x, by=c('lat','lon','time'))) {
  stop('Duplicate (lat,lon,time) records; resolve before analysis.')
}
all_hours <- seq(min(x$time), max(x$time), by='hour')
if (anyNA(match(x$time, all_hours))) stop('Input times are not aligned to an hourly grid.')
N <- length(all_hours)
x[, location_id := .GRP, by=.(lat,lon)]
loc <- unique(x[, .(location_id,lat,lon)])
# Missingness denominator is all N hours, even if a row is absent.
by_location <- x[, .(rows_present=.N, observed_u=sum(is.finite(u)),
                     observed_v=sum(is.finite(v)),
                     observed_both=sum(is.finite(u)&is.finite(v))),
                 by=.(location_id,lat,lon)]
by_location[, `:=`(expected_hours=N,
  missing_u_pct=100*(1-observed_u/N),
  missing_v_pct=100*(1-observed_v/N),
  missing_both_pct=100*(1-observed_both/N))]
by_location[, category := fifelse(missing_u_pct > 75, 'Excluded (>75%)',
                          fifelse(missing_u_pct > 50, 'Target (>50%-75%)',
                                  'Auxiliary (<=50%)'))]
setorder(by_location, location_id)
fwrite(by_location, file.path(table_dir,'missingness_by_location.csv'))
fwrite(by_location[category=='Target (>50%-75%)'],
       file.path(table_dir,'target_candidates.csv'))
fwrite(by_location[category=='Auxiliary (<=50%)'],
       file.path(table_dir,'auxiliary_candidates.csv'))
counts <- by_location[, .(locations=.N), by=category]
fwrite(counts, file.path(table_dir,'location_category_counts.csv'))

# Timestamp-wise denominator is ALL locations, including absent rows.
by_time <- x[, .(observed_u=sum(is.finite(u)),
                 observed_v=sum(is.finite(v))), by=time]
by_time <- merge(data.table(time=all_hours), by_time, by='time', all.x=TRUE)
by_time[is.na(observed_u), observed_u:=0L]
by_time[is.na(observed_v), observed_v:=0L]
by_time[, `:=`(n_locations=nrow(loc),
  missing_u_pct=100*(1-observed_u/nrow(loc)),
  missing_v_pct=100*(1-observed_v/nrow(loc)))]
fwrite(by_time, file.path(table_dir,'missingness_by_time.csv'))

# Bins match the original missingness study, refined at 75%.
breaks <- c(-0.001,0,10,20,30,40,50,75,100)
labels <- c('0%','>0-10%','>10-20%','>20-30%',
            '>30-40%','>40-50%','>50-75%','>75-100%')
bin_rows <- rbindlist(lapply(c('u','v'), function(comp) {
  z <- by_location[, .(location_id)]
  z[, `:=`(component=comp,
    bin=cut(by_location[[paste0('missing_',comp,'_pct')]],
            breaks=breaks,labels=labels,include.lowest=TRUE))]
  z[, .(locations=.N), by=.(component,bin)]
}))
fwrite(bin_rows, file.path(table_dir,'missingness_bins_by_location.csv'))
hour_pattern <- by_time[, .(hour=as.integer(format(time,'%H',tz='UTC')),
                           missing_u_pct,missing_v_pct)]
hour_pattern <- hour_pattern[, .(mean_missing_u_pct=mean(missing_u_pct),
                                 mean_missing_v_pct=mean(missing_v_pct)),by=hour]
fwrite(hour_pattern, file.path(table_dir,'missingness_by_hour_of_day.csv'))

world <- map_data('world')
xlim <- range(loc$lon)+c(-.5,.5)
ylim <- range(loc$lat)+c(-.5,.5)
map_base <- function() list(
  geom_polygon(data=world,aes(long,lat,group=group),
               fill='grey90',color='grey55',linewidth=.2),
  coord_quickmap(xlim=xlim,ylim=ylim,expand=FALSE),
  labs(x='Longitude',y='Latitude'),
  theme_minimal(base_size=11),theme(panel.grid.minor=element_blank()))
spatial_long <- melt(by_location[, .(lat,lon,missing_u_pct,missing_v_pct)],
  id.vars=c('lat','lon'),variable.name='component',value.name='missing_pct')
p1 <- ggplot()+map_base()+
  geom_tile(data=spatial_long,aes(lon,lat,fill=missing_pct))+
  facet_wrap(~component,ncol=1)+
  scale_fill_viridis_c(limits=c(0,100),name='Missing (%)')+
  labs(title='Winter NA100: original location-wise missingness')
ggsave(file.path(plot_dir,'missingness_spatial_uv.png'),p1,
       width=10,height=9,dpi=250)
p2 <- ggplot()+map_base()+
  geom_point(data=by_location,aes(lon,lat,color=category),size=.75)+
  labs(title='Winter NA100: target and auxiliary eligibility',color='Category')
ggsave(file.path(plot_dir,'target_auxiliary_map.png'),p2,
       width=10,height=6,dpi=250)
time_long <- melt(by_time[,.(time,missing_u_pct,missing_v_pct)],
  id.vars='time',variable.name='component',value.name='missing_pct')
p3 <- ggplot(time_long,aes(time,missing_pct,color=component))+
  geom_line(linewidth=.3)+labs(x='Time (UTC)',y='Missing locations (%)',
  title='Winter NA100: hourly missingness')+theme_minimal()
ggsave(file.path(plot_dir,'missingness_over_time.png'),p3,
       width=11,height=5,dpi=250)
hour_long <- melt(hour_pattern,id.vars='hour',variable.name='component',
                  value.name='mean_missing_pct')
p4 <- ggplot(hour_long,aes(hour,mean_missing_pct,color=component))+
  geom_line(linewidth=.8)+geom_point(size=1)+
  scale_x_continuous(breaks=seq(0,23,3))+
  labs(x='Hour of day (UTC)',y='Mean missing (%)',
       title='Winter NA100: missingness by hour of day')+theme_minimal()
ggsave(file.path(plot_dir,'missingness_hour_of_day.png'),p4,
       width=9,height=5,dpi=250)

# Original missingness periodogram, no imputation.
png(file.path(plot_dir,'missingness_periodogram.png'),
    width=1800,height=850,res=180)
par(mfrow=c(1,2))
for (comp in c('u','v')) {
  z <- by_time[[paste0('missing_',comp,'_pct')]]
  if (length(z)>10 && sd(z)>0)
    spectrum(z,spans=3,taper=0,log='no',main=paste('Winter',comp,'missingness'),
             xlab='Frequency (cycles/hour)')
  else plot.new()
}
dev.off()
cat('Missingness analysis complete.\n')
print(counts)
cat('Outputs:',out_dir,'\n')
