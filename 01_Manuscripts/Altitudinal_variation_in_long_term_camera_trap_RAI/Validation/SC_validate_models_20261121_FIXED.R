# Scientific Reports revision - independent validation, 2026-11-21
# Run as a NEW script. This does not modify scripts 01-04 or v3 outputs.
# Inputs: three existing station-year CSVs from script 02.
# Results are written to model_outputs_v3/SC_validation_20261121/.
# R and emmeans results are authoritative for manuscript; previous Python
# sensitivity results are only an independent numerical cross-check.

# CRITICAL FIX (2026-11-21): rbibutils was missing in the original run.
# All 30 model fits failed during package namespace loading; the data QC succeeded.
# Stop before any modelling/output if package dependencies are still incomplete.
options(repos = c(CRAN = 'https://cloud.r-project.org'))
pkgs <- c('rbibutils', 'readr', 'dplyr', 'tidyr', 'purrr', 'tibble',
          'stringr', 'lme4', 'lmerTest', 'emmeans', 'ggplot2')
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  message('Installing missing R packages: ', paste(missing, collapse = ', '))
  install.packages(missing)
}
still_missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(still_missing)) {
  stop('REQUIRED R PACKAGE(S) MISSING: ', paste(still_missing, collapse = ', '),
       '. Fix installation and restart R before running this script.', call. = FALSE)
}
invisible(lapply(pkgs, library, character.only = TRUE))
message('Preflight passed: all required packages can be loaded.')

base_dir <- 'G:/My Drive/R/R_2023-thesis/herbOI2015-2024'
annual_dir <- file.path(base_dir,'animal_RAI_v3_from_raw_xlsx','annual_station_year_outputs_v3')
output_dir <- file.path(base_dir,'animal_RAI_v3_from_raw_xlsx','model_outputs_v3','SC_validation_20261121')
# If the CSVs are in the current RStudio working directory, fallback works automatically.
locate <- function(filename) {
  candidates <- c(file.path(annual_dir,filename),file.path(getwd(),filename))
  found <- candidates[file.exists(candidates)]
  if (!length(found)) stop('Input not found: ',filename,'\nChecked: ',paste(candidates,collapse='; '),
                           '\nSet base_dir or place all three original CSVs in the working directory.')
  found[1]
}
files <- c(
 main='animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m9_v3.csv',
 m6='animal_RAI_2015_2024_annual_station_year_main5_speciesEffort_m6_v3.csv',
 total='animal_RAI_2015_2024_annual_station_year_main5_totalEffort_m9_v3.csv'
)
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
read_and_check <- function(path) {
 d <- readr::read_csv(path,show_col_types=FALSE)
 required <- c('CID','species','year','Zone','annual_RAI','months_obs')
 absent <- setdiff(required,names(d))
 if(length(absent)) stop('Missing columns in ',path,': ',paste(absent,collapse=', '))
 d %>% mutate(CID=as.character(CID),species=as.character(species),year=as.integer(year),
              Zone=as.character(Zone),annual_RAI=as.numeric(annual_RAI),months_obs=as.numeric(months_obs))
}
all_data <- lapply(files, function(f) read_and_check(locate(f)))
species_order <- c('Sambar','Muntjac','Serow','Macaque','WildBoar')
zone_order <- paste0('E',1:5)
main <- all_data$main %>% filter(year>=2016,year<=2023,species %in% species_order)
m6_same <- all_data$m6 %>% filter(year>=2016,year<=2023,species %in% species_order)
m6_ext <- all_data$m6 %>% filter(year>=2016,year<=2024,species %in% species_order)
total <- all_data$total %>% filter(year>=2016,year<=2023,species %in% species_order)
# Station monitoring-year count is determined in the main completeness data.
station_years <- main %>% distinct(CID,year) %>% count(CID,name='n_years')
repeated <- function(k) main %>% semi_join(station_years %>% filter(n_years>=k),by='CID')
settings <- list(main_m9_2016_2023=main,
                 repeat_ge4_2016_2023=repeated(4),
                 repeat_ge5_2016_2023=repeated(5),
                 m6_matched_2016_2023=m6_same,
                 m6_extended_2016_2024=m6_ext,
                 total_m9_2016_2023=total)
qc <- purrr::imap_dfr(settings,function(d,s) tibble(setting=s,rows=nrow(d),stations=n_distinct(d$CID),
                                                  n_year=n_distinct(d$year),first_year=min(d$year),last_year=max(d$year)))
write_csv(qc,file.path(output_dir,'01_dataset_coverage.csv'))
zone_station <- purrr::imap_dfr(settings,function(d,s) d %>% distinct(CID,Zone) %>% count(Zone,name='stations') %>% mutate(setting=s))
write_csv(zone_station,file.path(output_dir,'02_stations_by_zone.csv'))
print(qc)

# Fit exactly the same main fixed/random effect structure as v3 model 03.
ctrl <- lme4::lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=200000),check.conv.singular='ignore')
emmeans::emm_options(lmerTest.limit=10000,pbkrtest.limit=10000)
interactions <- list();slopes <- list();diagnostics <- list();outliers <- list();failures <- list()
for(s in names(settings)) for(sp in species_order) {
 d <- settings[[s]] %>% filter(species==sp,is.finite(annual_RAI),annual_RAI>=0,
                                !is.na(year),!is.na(CID),Zone %in% zone_order) %>%
   mutate(CID=factor(CID),Zone=factor(Zone,levels=zone_order),
          year_c=year-min(year),y=log1p(annual_RAI)) %>% droplevels()
 id <- paste(s,sp,sep='__')
 if(n_distinct(d$Zone)<2 || n_distinct(d$CID)<10) {failures[[id]]<-tibble(setting=s,species=sp,reason='insufficient groups/stations');next}
 warnings <- character()
 f <- function(form) withCallingHandlers(lmerTest::lmer(form,data=d,REML=FALSE,control=ctrl),
          warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
 fit <- tryCatch(f(y ~ year_c * Zone + (1|CID)),error=function(e)e)
 add <- tryCatch(f(y ~ year_c + Zone + (1|CID)),error=function(e)e)
 if(inherits(fit,'error') || inherits(add,'error')) {
   failures[[id]]<-tibble(setting=s,species=sp,reason=paste('model fit:',if(inherits(fit,'error')) conditionMessage(fit) else 'ok',
                         if(inherits(add,'error')) conditionMessage(add) else 'ok'));next}
 saveRDS(fit,file.path(output_dir,paste0('model_',id,'.rds')))
 an <- tryCatch(as.data.frame(lmerTest::anova(fit,type=3)),error=function(e)NULL)
 interaction_p <- NA_real_; Fval<-NA_real_;numdf<-NA_real_;dendf<-NA_real_
 if(!is.null(an)){
  nm <- grep('year_c:Zone|Zone:year_c',rownames(an),value=TRUE)
  if(length(nm)) {z<-an[nm[1],,drop=FALSE];Fval<-z[['F value']];numdf<-z[['NumDF']];dendf<-z[['DenDF']];interaction_p<-z[['Pr(>F)']]}
 }
 lrt <- tryCatch(as.data.frame(anova(add,fit,refit=FALSE)),error=function(e)NULL)
 chisq <- if(!is.null(lrt)) lrt[['Chisq']][2] else NA_real_
 lrt_p <- if(!is.null(lrt)) lrt[['Pr(>Chisq)']][2] else NA_real_
 interactions[[id]]<-tibble(setting=s,species=sp,stations=n_distinct(d$CID),observations=nrow(d),
                            n_zones=n_distinct(d$Zone),F_value=Fval,NumDF=numdf,DenDF=dendf,
                            TypeIII_p=interaction_p,LRT_Chisq=chisq,LRT_p=lrt_p,
                            singular=lme4::isSingular(fit),warning=paste(unique(warnings),collapse=' | '))
 et <- tryCatch(emmeans::emtrends(fit,~Zone,var='year_c'),error=function(e)e)
 if(!inherits(et,'error')) {
   tt <- as.data.frame(summary(et,infer=c(TRUE,TRUE),level=.95))
   # The R-version-dependent CI field names are normalized here.
   lo <- intersect(c('lower.CL','asymp.LCL'),names(tt))[1]
   hi <- intersect(c('upper.CL','asymp.UCL'),names(tt))[1]
   pcol <- intersect(c('p.value'),names(tt))[1]
   slopes[[id]]<-tibble(setting=s,species=sp,Zone=as.character(tt$Zone),
                        slope_beta=tt[['year_c.trend']],SE=tt[['SE']],
                        df=if('df'%in%names(tt)) tt[['df']] else NA_real_,
                        CI_low=tt[[lo]],CI_high=tt[[hi]],p_value=tt[[pcol]],
                        RAIplus1_change_pct=100*expm1(tt[['year_c.trend']]))
 } else failures[[paste0(id,'_emmeans')]]<-tibble(setting=s,species=sp,reason=conditionMessage(et))
 rr <- d %>% mutate(fitted=as.numeric(fitted(fit)),resid=as.numeric(residuals(fit)),
                    std_resid=resid/sigma(fit)) %>% arrange(CID,year) %>% group_by(CID) %>%
   mutate(previous_year=lag(year),previous_resid=lag(resid)) %>% ungroup()
 pair <- rr %>% filter(year-previous_year==1,is.finite(previous_resid))
 corlag <- if(nrow(pair)>10) cor(pair$resid,pair$previous_resid) else NA_real_
 sdyear <- rr %>% group_by(year) %>% summarise(sdv=sd(resid),.groups='drop')
 diagnostics[[id]] <- tibble(setting=s,species=sp,converged=(is.null(fit@optinfo$conv$lme4$messages) &&
                                        (is.null(fit@optinfo$conv$opt) || identical(fit@optinfo$conv$opt,0L))),
                             singular=lme4::isSingular(fit),residual_sd=sigma(fit),
                             residual_skew=mean((rr$resid-mean(rr$resid))^3)/sd(rr$resid)^3,
                             residual_excess_kurt=mean((rr$resid-mean(rr$resid))^4)/sd(rr$resid)^4-3,
                             year_resid_sd_ratio=max(sdyear$sdv)/min(sdyear$sdv),
                             adjacent_year_residual_corr=corlag,n_adjacent_pairs=nrow(pair),
                             pct_abs_resid_over3=mean(abs(rr$std_resid)>3)*100)
 outliers[[id]] <- rr %>% arrange(desc(abs(std_resid))) %>% slice_head(n=10) %>%
   transmute(setting=s,species=sp,CID=as.character(CID),year,Zone=as.character(Zone),
             annual_RAI,standardized_resid=std_resid)
 if(s=='main_m9_2016_2023') {
  p<-ggplot(rr,aes(x=fitted,y=resid))+geom_point(alpha=.25,size=.8)+geom_hline(yintercept=0,linetype=2)+
      labs(title=paste(sp,'conditional residuals vs fitted'),x='Fitted log(RAI + 1)',y='Conditional residual')+theme_bw()
  ggsave(file.path(output_dir,paste0('diagnostic_',sp,'_residuals.png')),p,width=6,height=4,dpi=250)
  p2<-ggplot(rr,aes(sample=resid))+stat_qq(alpha=.28)+stat_qq_line()+
       labs(title=paste(sp,'conditional residual Q-Q'))+theme_bw()
  ggsave(file.path(output_dir,paste0('diagnostic_',sp,'_QQ.png')),p2,width=5,height=5,dpi=250)
 }
 message(id,'  ',round(interaction_p,5),'  lag=',round(corlag,3),'  singular=',lme4::isSingular(fit))
}
# Prevent a misleading 'Finished' message if every model has failed.
if (length(interactions) == 0L) {
  write_csv(bind_rows(failures), file.path(output_dir, '07_model_failures.csv'))
  stop('All model fits failed: 03-06 cannot be verified. Check 07_model_failures.csv.',
       call. = FALSE)
}
message('Successful model fits: ', length(interactions), ' / ',
        length(settings) * length(species_order))
write_csv(bind_rows(interactions),file.path(output_dir,'03_interaction_tests.csv'))
all_slopes<-bind_rows(slopes)
write_csv(all_slopes,file.path(output_dir,'04_zone_slopes.csv'))
write_csv(bind_rows(diagnostics),file.path(output_dir,'05_model_diagnostics.csv'))
write_csv(bind_rows(outliers),file.path(output_dir,'06_top_residuals_for_review.csv'))
write_csv(bind_rows(failures),file.path(output_dir,'07_model_failures.csv'))
if(nrow(all_slopes)){
 p<-all_slopes %>% filter(setting=='main_m9_2016_2023') %>%
  ggplot(aes(x=slope_beta,y=Zone))+
  geom_vline(xintercept=0,linetype=2,color='grey45')+
  geom_errorbarh(aes(xmin=CI_low,xmax=CI_high),height=.15)+geom_point(size=2.2)+
  facet_wrap(~species,scales='free_x',ncol=2)+
  scale_y_discrete(limits=rev(zone_order))+
  labs(title='Species-specific temporal slopes by elevation',
       subtitle='Original v3 model specification; 2016–2023',
       x='Annual slope beta on log(RAI + 1) scale',y='Elevation zone')+theme_bw(base_size=11)
 ggsave(file.path(output_dir,'Figure_forest_R_verified.png'),p,width=10,height=8,dpi=300)
}
if (length(failures) > 0L) {
  warning('Some fits/extractions failed; see 07_model_failures.csv before using results.',
          call. = FALSE)
} else {
  message('Validation completed: no model failures recorded.')
}
message('Results saved separately: ', output_dir)
