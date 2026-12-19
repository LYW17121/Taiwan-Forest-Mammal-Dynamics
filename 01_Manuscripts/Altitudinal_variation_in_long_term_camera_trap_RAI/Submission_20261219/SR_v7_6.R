# Public workflow for Scientific Reports manuscript v7.6 (analysis v7).
# Set SR_V7_BASE to the directory containing both authorized workbooks.
# No station map is distributed. Figures 2-4 and all models are unchanged.
local({
base_dir <- Sys.getenv("SR_V7_BASE", unset = "")
if (!nzchar(base_dir)) stop("Set SR_V7_BASE to the authorized workbook directory.")
root <- file.path(base_dir,"animal_RAI_v3_from_raw_xlsx","Ch2_R_Audit")
prefix <- "2015年9月-2024年7月野生動物長期監測計畫315相機"
hf <- file.path(base_dir,paste0(prefix,"工作時數20241020更新.xlsx"))
of <- file.path(base_dir,paste0(prefix,"樣點動物OI20241020更新.xlsx"))
pk <- c("readxl","dplyr","lme4","lmerTest","emmeans","glmmTMB","ggplot2","patchwork")
need <- pk[!vapply(pk,requireNamespace,logical(1),quietly=TRUE)]
if(length(need)) stop('請先執行 install.packages(c("',paste(need,collapse='","'),'"))')
if(!all(file.exists(c(hf,of)))) stop("Check input files:\n",hf,"\n",of)
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
dir.create(root,recursive=TRUE,showWarnings=FALSE)
out <- tempfile(paste0("SR_v7_",format(Sys.time(),"%Y%m%d_%H%M%S"),"_"),tmpdir=root)
stopifnot(dir.create(out))
main_dir <- file.path(out,"01_Main")
si <- file.path(out,"02_Supplement")
qc <- file.path(out,"03_QC_internal")
for(folder in c(main_dir,si,qc)) stopifnot(dir.create(folder))
message("Output: ",out)
csv <- function(x,name,folder=qc) write.csv(x,file.path(folder,paste0(name,".csv")),row.names=FALSE,na="")
writeLines(c("RUNNING - incomplete until DONE or REVIEW"),file.path(out,"STATUS.txt"))
writeLines(c(paste(basename(c(hf,of)),tools::md5sum(c(hf,of))),capture.output(sessionInfo())),file.path(qc,"session.txt"))
spp <- c("Sambar","Muntjac","Serow","Macaque","WildBoar")
zones <- paste0("E",1:5)
cols <- c("水鹿","山羌","山羊","獼猴","野豬")
tol <- 1e-6
B_FIG2 <- 2500L
B <- 1000L
nsim <- 2000L
seeds <- c(20261210L,20261211L,20261212L,20261213L,20261939L)
bind <- function(x) { y <- do.call(rbind,unname(x)); rownames(y) <- NULL; y }
# 1. 與 12/18 複核相同的欄位和相機代碼，2015-09 到 2024-07
block <- function(book,sheet,start,first){
  b <- readxl::read_excel(book,sheet=sheet,range=readxl::cell_limits(c(start,1),c(start+314,first+106)),
                           col_names=FALSE,col_types="text",.name_repair="minimal")
  id <- trimws(sub("[[:space:]]*\\(.*\\)$","",trimws(b[[3]])))
  stopifnot(!anyNA(id),all(nzchar(id)),!anyDuplicated(id))
  num <- function(x) suppressWarnings(as.numeric(x))
  list(id=id,alt=num(b[[6]]),v=do.call(cbind,lapply(first:(first+106),function(j)num(b[[j]]))))
}
h <- block(hf,"相機運作時數",2,5)
elev <- block(of,cols[1],3,8)
alt <- elev$alt[match(h$id,elev$id)]
stopifnot(length(alt)==315L,all(is.finite(alt)))
dates <- seq(as.Date("2015-09-01"),by="month",length.out=107)
m <- bind(lapply(seq_along(spp),function(i){
  o <- block(of,cols[i],3,8)
  stopifnot(setequal(o$id,h$id))
  data.frame(species=spp[i],CID=rep(h$id,107),
    year=rep(as.integer(format(dates,"%Y")),each=315),
    month=rep(as.integer(format(dates,"%m")),each=315),
    H=c(h$v),OI=c(o$v[match(h$id,o$id),]))
}))
# 2. 用原始海拔帶先限制期間。Q5 包含部分 E4，不能整帶截短。
zone <- as.character(cut(alt,c(-Inf,300,800,1200,2000,Inf),right=FALSE,labels=zones))
quint <- paste0("Q",ceiling(rank(alt,ties.method="first")/63))
meta <- data.frame(CID=h$id,alt=alt,Zone=zone,Q=quint)
qdef <- bind(lapply(split(meta,meta$Q),function(g)
  data.frame(Q=g$Q[1],stations=nrow(g),min_m=min(g$alt),max_m=max(g$alt),median_m=median(g$alt))))
stopifnot(all(qdef$stations==63),max(abs(qdef$min_m-c(10.5,241.28,520.41,1303.47,1756.41)))<.01)
m$Zone <- zone[match(m$CID,h$id)]
stopifnot(!anyNA(m$Zone),!any(m$OI<0,na.rm=TRUE),!any(m$H<0,na.rm=TRUE))
m <- subset(m,year>=2016 & H>0 & (Zone!="E5" | year>=2020))
annual <- function(a){
  a$D <- ifelse(is.na(a$OI),0,a$OI*a$H/1000)
  a$bad <- as.integer(abs(a$D-round(a$D))>tol)
  a$events <- round(a$D)
  a$monthRAI <- ifelse(is.na(a$OI),0,2.4*a$OI)
  a$nmonth <- 1L
  d <- aggregate(cbind(H,D,bad,events,monthRAI,nmonth)~species+CID+Zone+year,data=a,FUN=sum)
  d$annual_RAI <- 2400*d$D/d$H
  d$monthRAI <- d$monthRAI/d$nmonth
  d
}
a <- annual(subset(m,!is.na(OI)))
primary <- subset(a,nmonth>=9 & year<=2023)
grid0 <- unique(primary[c("CID","Zone","year")])
stopifnot(nrow(grid0)==1438L,nrow(primary)==7190L,!anyDuplicated(primary[c("species","CID","year")]))
yrs <- table(grid0$CID)
main9 <- primary
Q <- primary
Q$Zone <- quint[match(Q$CID,h$id)]
avg <- primary
avg$annual_RAI <- avg$monthRAI
strict <- subset(primary,bad==0)
strict$annual_RAI <- 2400*strict$events/strict$H
sets <- list(main=main9,ge3=subset(primary,CID %in% names(yrs)[yrs>=3]),
             ge4=subset(primary,CID %in% names(yrs)[yrs>=4]),
             m6=subset(a,nmonth>=6 & year<=2023),extended6=subset(a,nmonth>=6),
             total9=subset(annual(m),nmonth>=9 & year<=2023),
             monthly=avg,quintile=Q,randomSlope=main9,matched=strict)
sizes <- bind(lapply(names(sets),function(k)bind(lapply(spp,function(s){
  d <- sets[[k]][sets[[k]]$species==s,]
  data.frame(setting=k,species=s,sites=length(unique(d$CID)),N=nrow(d))
}))))
csv(sizes,"sample_sizes")
stopifnot(all(sizes$sites[sizes$setting=="main"]==297),all(sizes$sites[sizes$setting=="ge3"]==238),
          all(sizes$sites[sizes$setting=="ge4"]==197))
zone_sizes <- bind(lapply(c("main","ge3","ge4"),function(k){
  g <- subset(sets[[k]],species=="Sambar")
  bind(lapply(split(g,g$Zone),function(y)data.frame(setting=k,zone=y$Zone[1],sites=length(unique(y$CID)),N=nrow(y))))
}))
csv(zone_sizes,"station_coverage")
expected <- c(main=1438,ge3=1344,ge4=1221,m6=1650,extended6=1878,total9=1469,monthly=1438,quintile=1438,randomSlope=1438)
check <- subset(sizes,setting!="matched")
stopifnot(all(check$N==expected[check$setting]),all(subset(sizes,setting=="matched")$N==c(1434,1406,1428,1415,1429)))
csv(qdef,"S4c_quintiles",si)
# No original station IDs in exported tables.
anon <- function(d){d$CID <- sprintf("C%03d",match(d$CID,h$id));d}
csv(anon(primary),"annual_private")
csv(anon(subset(m,!is.na(OI) & abs(OI*H/1000-round(OI*H/1000))>tol)),"month_flags_all_windows")
covg <- expand.grid(Zone=zones,year=2016:2023,stringsAsFactors=FALSE)
covg$stations <- as.integer(table(factor(grid0$Zone,levels=zones),factor(grid0$year,levels=2016:2023)))
covg$included <- with(covg,Zone!="E5"|year>=2020)
covg$stations[!covg$included] <- NA_integer_
stopifnot(identical(as.integer(na.omit(covg$stations[covg$Zone=="E5"])),c(20L,30L,39L,27L)))
csv(covg,"Figure3_coverage",main_dir)
message("Annual data OK. Main N = 1438 per species.")
# 3. LMM / ML, Satterthwaite F and pointwise 95% CIs
ctrl <- lme4::lmerControl(optimizer="bobyqa",optCtrl=list(maxfun=200000))
fit_lmm <- function(k,s){
  d <- sets[[k]]
  d <- d[d$species==s,]
  d <- d[order(d$CID,d$year),]
  d$CID <- factor(d$CID)
  lv <- if(k=="quintile") paste0("Q",1:5) else zones
  d$Zone <- factor(d$Zone,levels=lv)
  contrasts(d$Zone) <- contr.sum(5)
  d$year_c <- d$year-2016
  d$mid <- d$year-2019.5
  d$y <- log1p(d$annual_RAI)
  form <- if(k=="randomSlope") y~year_c*Zone+(1+mid|CID) else y~year_c*Zone+(1|CID)
  fit <- lmerTest::lmer(form,data=d,REML=FALSE,control=ctrl)
  stopifnot(nobs(fit)==nrow(d),length(lme4::fixef(fit))==10)
  term <- stats::anova(fit,type=3,ddf="Satterthwaite")["year_c:Zone",,drop=FALSE]
  tt <- as.data.frame(summary(emmeans::emtrends(fit,~Zone,var="year_c",data=d,lmer.df="satterthwaite"),
                              infer=c(TRUE,TRUE),level=.95,adjust="none"))
  stopifnot(identical(as.character(tt$Zone),lv),is.finite(term[["Pr(>F)"]]),all(is.finite(tt$lower.CL)))
  sing <- lme4::isSingular(fit)
  converged <- isTRUE(fit@optinfo$conv$opt==0) && is.null(fit@optinfo$conv$lme4$messages)
  r <- residuals(fit)
  pairs <- which(diff(d$year)==1 & diff(as.integer(d$CID))==0)
  z <- data.frame(setting=k,species=s,stations=nlevels(d$CID),N=nrow(d),
     F_stat=term[["F value"]],df1=term[["NumDF"]],df2=term[["DenDF"]],p=term[["Pr(>F)"]],
     AIC=AIC(fit),logLik=as.numeric(logLik(fit)),lag1=cor(r[pairs],r[pairs+1L]),
     pairs=length(pairs),singular=sing,converged=converged,fit_ok=converged&&!sing)
  sl <- data.frame(setting=k,species=s,zone=lv,stations=as.integer(tapply(d$CID,d$Zone,function(x)length(unique(x)))),
    N=as.integer(table(d$Zone)),beta=tt$year_c.trend,SE=tt$SE,df=tt$df,low=tt$lower.CL,high=tt$upper.CL,
    p=tt$p.value,pct_RAIplus1=100*expm1(tt$year_c.trend),fit_ok=z$fit_ok)
  if(k %in% c("main","randomSlope")){
    pdf(file.path(qc,paste0(k,"_",s,"_residuals.pdf")),width=9,height=4.6)
    tryCatch({
      par(mfrow=c(1,2))
      plot(fitted(fit),r,pch=16,cex=.45,col="#23614E77",xlab="Fitted",ylab="Conditional residual",main=s)
      abline(h=0,lty=2)
      qqnorm(r,pch=16,cex=.45,col="#23614E77");qqline(r)
    },finally=dev.off())
  }
  list(test=z,slopes=sl)
}
fits <- list()
for(k in names(sets)) for(s in spp){
  message("LMM ",k," / ",s)
  fits[[paste(k,s)]] <- fit_lmm(k,s)
}
tests <- bind(lapply(fits,"[[","test"))
slopes <- bind(lapply(fits,"[[","slopes"))
csv(tests,"all_LMM_interactions");csv(slopes,"all_LMM_slopes")
T1 <- subset(tests,setting=="main")
T2 <- subset(slopes,setting=="main")
csv(T1,"Table1_interactions",main_dir);csv(T2,"Table2_slopes",main_dir)
S1 <- subset(tests,setting %in% c("main","ge3","ge4","m6","extended6","total9"))
S2 <- subset(slopes,setting %in% c("main","ge3","ge4"))
S3 <- subset(slopes,setting %in% c("main","m6","extended6","total9"))
S4a <- subset(tests,setting %in% c("monthly","quintile"))
S4b <- subset(slopes,setting %in% c("monthly","quintile"))
S5a <- subset(tests,setting %in% c("main","randomSlope"))
S5b <- subset(slopes,setting %in% c("main","randomSlope"))
for(n in c("S1","S2","S3","S4a","S4b","S5a","S5b")) csv(get(n),n,si)
print(T1[,c("species","N","F_stat","p","fit_ok")])
# 4. Figures 2-4. Figure 1 is restored from the v5 manuscript at the end.
raw <- primary[order(primary$species,primary$CID,primary$year),]
zone_order <- zones
species_order <- spp
out_dir <- main_dir
FIG2_POINT_RANGE_MM <- c(2.6,4.8)
RUN_FIGURE_2 <- TRUE
if (RUN_FIGURE_2) {
  message("\n===== PART 2 / FIGURE 2A =====")
  set.seed(20261211L)
  grouped <- dplyr::group_by(raw, species, Zone, year)
  fig2 <- dplyr::group_modify(grouped, ~ {
    x <- as.numeric(.x$annual_RAI)
    n <- length(x)
    if (n < 2L) stop("Figure 2 cell has fewer than 2 stations")
    # Rebuild CIs independently; NEVER read Python-precomputed Fig 2 data.
    boot_matrix <- matrix(sample(x, size = n * B_FIG2, replace = TRUE),
                          nrow = n, ncol = B_FIG2)
    means <- colMeans(boot_matrix)
    qs <- as.numeric(stats::quantile(means, probs = c(0.025, 0.975),
                                    names = FALSE))
    tibble::tibble(
      n_station = n, mean_annual_RAI = mean(x),
      ci95_low_RAI = qs[1], ci95_high_RAI = qs[2],
      log1p_mean_RAI = log1p(mean(x)),
      log1p_ci95_low = log1p(qs[1]), log1p_ci95_high = log1p(qs[2]))
  })
  fig2 <- dplyr::ungroup(fig2)
  if (nrow(fig2) != 180L) stop("Fig2 expected 180 cells, got ", nrow(fig2))
  if (any(!is.finite(fig2$log1p_mean_RAI))) stop("Fig2 invalid means")
  utils::write.csv(fig2, file.path(out_dir, "Figure2_A_recomputed_R.csv"),row.names=FALSE)

  fig2$species <- factor(fig2$species, levels = species_order)
  fig2$Zone <- factor(fig2$Zone, levels = zone_order)
  fig2$year <- as.integer(fig2$year)

  labels_sp <- c(Sambar = "Sambar deer", Muntjac = "Reeves's muntjac",
                 Serow = "Formosan serow", Macaque = "Formosan macaque",
                 WildBoar = "Wild boar")
  labels_zone <- c(E1 = "E1  <300 m", E2 = "E2  300–<800 m",
                   E3 = "E3  800–<1,200 m", E4 = "E4  1,200–<2,000 m",
                   E5 = "E5  ≥2,000 m")
  greens <- c(E1 = "#A8D8A2", E2 = "#76B97C", E3 = "#43955E",
              E4 = "#216C48", E5 = "#0C3B2E")
  grays <- c(E1 = "#C4C4C4", E2 = "#A4A4A4", E3 = "#7F7F7F",
             E4 = "#595959", E5 = "#303030")

  plot_theme <- function() {
    ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major = ggplot2::element_line(colour = "#E8E9E8", linewidth = .3),
        plot.title = ggplot2::element_text(size = 11, face = "bold", hjust = .5,
                                           margin = ggplot2::margin(b = 10)),
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
        axis.text.y = ggplot2::element_text(size = 9),
        axis.title = ggplot2::element_blank(), legend.position = "none",
        plot.margin = ggplot2::margin(8, 12, 8, 8))
  }
  one_panel <- function(sp, palette) {
    d <- dplyr::filter(fig2, species == sp)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = year, y = log1p_mean_RAI,
                                       group = Zone, colour = Zone)) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = log1p_ci95_low,
                                         ymax = log1p_ci95_high),
                             linewidth = .32, width = .07, alpha = .32) +
      ggplot2::geom_line(linewidth = .68) +
      ggplot2::geom_point(ggplot2::aes(size = n_station), alpha = .60) +
      ggplot2::scale_colour_manual(values = palette, drop = FALSE) +
      ggplot2::scale_size_area(max_size = 5.0,
                                     limits = c(0, 80)) +
      ggplot2::scale_x_continuous(breaks = 2016:2023,
                                  limits = c(2015.65, 2023.35)) +
      ggplot2::labs(title = labels_sp[[sp]]) + plot_theme()
    if (sp %in% c("Sambar", "WildBoar")) p <- p + ggplot2::expand_limits(y = 0)
    p
  }
  one_legend <- function(palette) {
    leg_z <- tibble::tibble(Zone = factor(zone_order, levels = zone_order),
                            y = seq(.79, .41, by = -.095),
                            label = unname(labels_zone[zone_order]))
    leg_n <- tibble::tibble(x = c(.11, .34, .57, .80),
                            n = c(5, 20, 50, 75), y = .19)
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = .04, y = .91, label = "Elevation band",
                        hjust = 0, fontface = "bold", size = 4) +
      ggplot2::geom_segment(data = leg_z, ggplot2::aes(x = .055, xend = .155,
                         y = y, yend = y, colour = Zone), linewidth = 1) +
      ggplot2::geom_point(data = leg_z, ggplot2::aes(x = .105, y = y,
                         colour = Zone), size = 3, alpha = .60) +
      ggplot2::geom_text(data = leg_z,
                         ggplot2::aes(x = .21, y = y, label = label),
                         hjust = 0, size = 3.1) +
      ggplot2::annotate("text", x = .04, y = .31, label = "Valid camera stations",
                        hjust = 0, fontface = "bold", size = 3.8) +
      ggplot2::geom_point(data = leg_n, ggplot2::aes(x = x, y = y, size = n),
                          colour = "#718575", alpha = .55) +
      ggplot2::geom_text(data = leg_n,
                         ggplot2::aes(x = x, y = .075, label = n), size = 2.9) +
      ggplot2::annotate("text", x = .04, y = .01,
                        label = "Whiskers: 95% station-bootstrap CI",
                        hjust = 0, size = 2.9, colour = "#555555") +
      ggplot2::scale_colour_manual(values = palette) +
      ggplot2::scale_size_area(max_size = 5.0,
                                     limits = c(0, 80)) +
      ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
      ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
      ggplot2::theme_void() +
      ggplot2::theme(legend.position = "none",
                     plot.margin = ggplot2::margin(8, 12, 8, 8))
  }
  save_fig2 <- function(palette, label) {
    p_list <- lapply(species_order, one_panel, palette = palette)
    p_list[[6]] <- one_legend(palette)
    plot <- patchwork::wrap_plots(p_list, ncol = 2) +
      patchwork::plot_annotation(
        caption = "Vertical axis: log(zonal mean annual RAI + 1). E5 observations begin in 2020.",
        theme = ggplot2::theme(plot.caption = ggplot2::element_text(
          size = 8, colour = "#555555", hjust = .5)))
    ggplot2::ggsave(file.path(out_dir, paste0("Figure2_A_", label, "_R.png")),
                    plot, width = 12, height = 11, units = "in", dpi = 300,
                    bg = "white")
    ggplot2::ggsave(file.path(out_dir, paste0("Figure2_A_", label, "_R.pdf")),
                    plot, width = 12, height = 11, units = "in",
                    device = if (capabilities("cairo")) grDevices::cairo_pdf else "pdf",
                    bg = "white")
  }
  save_fig2(greens, "color")
  save_fig2(grays, "grayscale")
  message("Figure 2A outputs written (color and grayscale PNG/PDF + CSV).")
}

save_graph <- function(p,file,w,h){
  ggsave(file.path(main_dir,paste0(file,".png")),p,width=w,height=h,dpi=450,bg="white")
  ggsave(file.path(main_dir,paste0(file,".pdf")),p,width=w,height=h,bg="white",
         device=if(capabilities("cairo")) grDevices::cairo_pdf else "pdf")
}
covg$Zone <- factor(covg$Zone,levels=rev(zones))
p3 <- ggplot(covg,aes(year,Zone))+
  geom_tile(aes(fill=stations),colour="white",linewidth=1.1)+
  geom_text(aes(label=ifelse(included,stations,"-"),colour=ifelse(included & stations>=42,"white","#18332C")),size=4.6)+
  scale_colour_identity()+scale_fill_gradient(low="#E4F4DF",high="#0B5543",na.value="#ECEEEE",guide="none")+
  scale_x_continuous(breaks=2016:2023,expand=c(0,0))+scale_y_discrete(expand=c(0,0))+
  labs(x=NULL,y=NULL,caption="Eligible camera stations per year. Dashes indicate years outside the E5 analysis window.")+
  theme_minimal(base_size=12)+theme(panel.grid=element_blank(),plot.caption=element_text(hjust=0,margin=margin(t=10)))
save_graph(p3,"Figure3_coverage",9,4.5)
panel4 <- function(s){
  x <- T2[T2$species==s,]
  x$zone <- factor(x$zone,levels=rev(zones))
  ggplot(x,aes(beta,zone))+
    geom_vline(xintercept=0,colour="#858B92",linetype=2,linewidth=.45)+
    geom_segment(aes(x=low,xend=high,yend=zone),colour="#2179AD",linewidth=.7)+
    geom_point(colour="#126B9F",size=2.4)+
    scale_x_continuous(breaks=function(x)pretty(x,n=4),expand=expansion(mult=.09))+
    labs(title=labels_sp[[s]],x=NULL,y=NULL)+theme_bw(base_size=10)+
    theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
          plot.title=element_text(hjust=.5,face="bold",size=11),axis.text.x=element_text(size=8),
          plot.margin=margin(12,12,10,10))
}
p4 <- patchwork::wrap_plots(lapply(spp,panel4),ncol=3)+patchwork::plot_annotation(
   caption="Annual slope on the log(RAI + 1) scale with pointwise 95% CI. Horizontal scales vary by species.",
   theme=theme(plot.caption=element_text(hjust=.5,size=10)))
save_graph(p4,"Figure4_slopes",12,6.8)
# 5. S7. Matched strict reconstructed counts only. NB2 and LMM have different estimands.
nb_fit <- function(s){
  d <- strict[strict$species==s,]
  d <- d[order(d$CID,d$year),]
  d$CID <- factor(d$CID)
  d$Zone <- factor(d$Zone,levels=zones)
  contrasts(d$Zone) <- contr.sum(5)
  d$year_c <- d$year-2019.5
  fit <- glmmTMB::glmmTMB(events~year_c*Zone+offset(log(H/2400))+(1|CID),
     family=glmmTMB::nbinom2(link="log"),data=d,
     control=glmmTMB::glmmTMBControl(optCtrl=list(iter.max=2000,eval.max=3000)))
  ok <- isTRUE(fit$sdr$pdHess)&&isTRUE(fit$fit$convergence==0)
  if(!ok) stop("NB2 fit failed: ",s)
  X <- function(t) model.matrix(~year_c*Zone,data.frame(year_c=rep(t,5),Zone=factor(zones,levels=zones)),
                                  contrasts.arg=list(Zone=contr.sum(5)))
  co <- lme4::fixef(fit)$cond
  A <- (X(1)-X(0))[,names(co),drop=FALSE]
  b <- drop(A%*%co)
  V <- A%*%as.matrix(vcov(fit)$cond)[names(co),names(co)]%*%t(A)
  se <- sqrt(diag(V))
  C <- diff(diag(5)); u <- C%*%b
  W <- drop(crossprod(u,solve(C%*%V%*%t(C),u)))
  z <- subset(tests,setting=="matched" & species==s)
  L <- subset(slopes,setting=="matched" & species==s)
  stopifnot(identical(L$zone,zones),all(L$N==as.integer(table(d$Zone))),nobs(fit)==nrow(d))
  test <- data.frame(species=s,N=nrow(d),excluded=1438-nrow(d),LMM_F=z$F_stat,LMM_df1=4,LMM_df2=z$df2,
         LMM_p=z$p,NB2_chisq=W,NB2_df=4,NB2_p=pchisq(W,4,lower.tail=FALSE),NB2_ok=ok,LMM_ok=z$fit_ok)
  est <- data.frame(species=s,zone=zones,N=L$N,LMM=L$beta,L_low=L$low,L_high=L$high,
                    NB2=b,NB_low=b-qnorm(.975)*se,NB_high=b+qnorm(.975)*se,same_sign=sign(b)==sign(L$beta))
  metric <- function(x)c(zeros=sum(x==0),maximum=max(x),total=sum(x))
  sim <- vapply(simulate(fit,nsim=nsim),metric,numeric(3))
  diagtab <- data.frame(species=s,metric=rownames(sim),observed=metric(d$events),
    low=apply(sim,1,quantile,.025),median=apply(sim,1,median),high=apply(sim,1,quantile,.975))
  list(test=test,est=est,diag=diagtab)
}
set.seed(1218)
nb <- lapply(spp,function(s){message("NB2 ",s);nb_fit(s)})
S7a <- bind(lapply(nb,"[[","test")); S7b <- bind(lapply(nb,"[[","est")); S7c <- bind(lapply(nb,"[[","diag"))
csv(S7a,"S7a_matched_tests",si);csv(S7b,"S7b_matched_slopes",si);csv(S7c,"S7c_simulation",si)
# 6. S6. Stratified bootstrap of complete station histories, unique ID for each draw.
boot_one <- function(i){
  s <- spp[i]
  d <- subset(primary,species==s)
  d <- d[order(d$CID,d$year),]
  d$year_c <- d$year-2016
  d$y <- log1p(d$annual_RAI)
  d$Zone <- factor(d$Zone,levels=zones)
  contrasts(d$Zone) <- contr.treatment(zones)
  rows <- split(seq_len(nrow(d)),d$CID)
  ids <- lapply(zones,function(z)sort(unique(d$CID[d$Zone==z])))
  set.seed(seeds[i])
  ctl <- lme4::lmerControl(optimizer="bobyqa",optCtrl=list(maxfun=100000))
  draw <- function(){
    keys <- unlist(lapply(ids,function(x)sample(x,length(x),replace=TRUE)),use.names=FALSE)
    each <- rows[keys]
    z <- d[unlist(each,use.names=FALSE),c("year_c","Zone","y")]
    z$id <- factor(rep(seq_along(keys),lengths(each)))
    contrasts(z$Zone) <- contr.treatment(zones)
    f <- lme4::lmer(y~year_c*Zone+(1|id),data=z,REML=FALSE,control=ctl)
    v <- lme4::fixef(f)
    stopifnot(length(v)==10,isTRUE(f@optinfo$conv$opt==0))
    if(length(f@optinfo$conv$lme4$messages)&&!lme4::isSingular(f)) stop("Convergence message")
    beta <- unname(v["year_c"]+c(0,v[paste0("year_c:Zone",zones[-1])]))
    stopifnot(all(is.finite(beta)))
    c(beta,as.integer(lme4::isSingular(f)))
  }
  mat <- matrix(NA_real_,B,6,dimnames=list(NULL,c(zones,"singular")))
  errors <- character(B)
  for(j in seq_len(B)){
    r <- tryCatch(draw(),error=function(e)conditionMessage(e))
    if(is.character(r)) errors[j] <- r else mat[j,] <- r
    if(j%%100==0) message("S6 ",s," ",j," / ",B)
  }
  csv(data.frame(replicate=seq_len(B),mat,error=errors),paste0("bootstrap_",s))
  good <- complete.cases(mat)
  if(!any(good)) stop("No valid draws: ",s," / ",errors[1])
  v <- mat[good,1:5,drop=FALSE]
  comb <- combn(5,2)
  delta <- v[,comb[2,],drop=FALSE]-v[,comb[1,],drop=FALSE]
  colnames(delta) <- paste(zones[comb[2,]],"minus",zones[comb[1,]],sep="_")
  summary6 <- function(x) data.frame(species=s,term=colnames(x),success=nrow(x),requested=B,
     median=apply(x,2,median),mean=colMeans(x),low=apply(x,2,quantile,.025),
     high=apply(x,2,quantile,.975),frac_positive=colMeans(x>0))
  list(a=summary6(v),b=summary6(delta),qc=data.frame(species=s,success=sum(good),failed=sum(!good),
       singular=sum(mat[good,6]),seed=seeds[i]))
}
boots <- if(.Platform$OS.type=="unix" && !interactive()) {
  parallel::mclapply(seq_along(spp),boot_one,mc.cores=5L)
} else lapply(seq_along(spp),boot_one)
S6a <- bind(lapply(boots,"[[","a")); S6b <- bind(lapply(boots,"[[","b")); bootqc <- bind(lapply(boots,"[[","qc"))
csv(S6a,"S6a_station_bootstrap",si);csv(S6b,"S6b_contrasts",si);csv(bootqc,"bootstrap_QC")
# 7. Printable tables. All values from this run. No hard-coded inferential text.
stopifnot(nrow(T1)==5,nrow(T2)==25,nrow(S6a)==25,nrow(S6b)==50,nrow(S7b)==25,nrow(fig2)==180)
fmt <- function(x)formatC(x,format="f",digits=4)
ci <- function(b,l,u)paste0(fmt(b)," [",fmt(l),", ",fmt(u),"]")
fp <- function(x)format.pval(x,digits=3,eps=1e-6)
foot <- "Station-years are the analytical units. Confidence intervals are pointwise unless labelled as bootstrap intervals."
print_table <- function(title,sub,d,note=foot,nmax=26){
  parts <- split(seq_len(nrow(d)),ceiling(seq_len(nrow(d))/nmax))
  for(j in seq_along(parts)){
    mat <- as.matrix(d[parts[[j]],,drop=FALSE])
    txt <- function(x,y,v,sz=9,col="#173B36",bold=FALSE){
      grid::grid.text(v,x=x,y=y,just="left",gp=grid::gpar(fontsize=sz,col=col,fontface=if(bold)"bold" else "plain"))
    }
    grid::grid.newpage()
    txt(.04,.953,"FOREST MAMMAL DETECTIONS   /   TAIWAN     2016-2023",9,"#246F5A",TRUE)
    txt(.04,.898,paste0(title,if(length(parts)>1) paste0("  (",j,"/",length(parts),")") else ""),16,bold=TRUE)
    txt(.04,.849,sub,9.2)
    wid <- apply(rbind(colnames(mat),mat),2,function(v)max(nchar(trimws(v)),na.rm=TRUE)+3)
    xpos <- .04+.92*c(0,head(cumsum(wid),-1))/sum(wid)
    sz <- min(9.4,1080/sum(wid))
    dy <- min(.045,.68/nrow(mat))
    grid::grid.rect(x=.5,y=.798,width=.93,height=.036,gp=grid::gpar(fill="#164B43",col=NA))
    for(k in seq_along(xpos))txt(xpos[k],.798,colnames(mat)[k],sz,"white",TRUE)
    for(i in seq_len(nrow(mat))){
      y <- .777-dy*(i-.5)
      if(i%%2==0)grid::grid.rect(x=.5,y=y,width=.93,height=dy,gp=grid::gpar(fill="#ECF4F1",col=NA))
      for(k in seq_along(xpos))txt(xpos[k],y,trimws(mat[i,k]),sz)
    }
    txt(.04,.053,paste(strwrap(note,150),collapse="\n"),8.5,"#435C55")
  }
}
ftab <- function(d)data.frame(Setting=d$setting,Species=d$species,Stations=d$stations,N=d$N,
  F=fmt(d$F_stat),df1=d$df1,df2=round(d$df2,1),P=fp(d$p),QC=ifelse(d$fit_ok,"OK","Review"))
stab <- function(d)data.frame(Setting=d$setting,Species=d$species,Zone=d$zone,N=d$N,
 Beta=fmt(d$beta),SE=fmt(d$SE),Lower=fmt(d$low),Upper=fmt(d$high),P=fp(d$p))
summary_wide <- function(d){
  key <- unique(d[c("species","zone")])
  for(k in unique(d$setting)){
    x <- d[d$setting==k,]
    idx <- match(paste(key$species,key$zone),paste(x$species,x$zone))
    stopifnot(!anyNA(idx))
    key[[k]] <- ci(x$beta,x$low,x$high)[idx]
  }
  key
}
table_pdf <- function(supp=FALSE){
  file <- if(supp)file.path(si,"SR_v7_Supplementary_Information.pdf") else file.path(main_dir,"SR_v7_Main_Tables.pdf")
  pdf(file,width=11.69,height=8.27,paper="special",useDingbats=FALSE)
  on.exit(dev.off())
  modeltext <- "ML mixed models of log(annual RAI + 1). E1-E4 span 2016-2023 and E5 spans 2020-2023. Each eligible year has at least nine valid months."
  if(!supp){
    pos <- vapply(T1$species,function(s)paste(T2$zone[T2$species==s & T2$low>0],collapse=", "),character(1))
    print_table("Table 1. Year by elevation interaction tests",modeltext,
      data.frame(ftab(T1)[c("Species","Stations","N","F","df1","df2","P")],Positive_zones=pos),
      "Type III F-tests with Satterthwaite denominator degrees of freedom. Positive zones have annual slope intervals entirely above zero. N denotes eligible station-years.")
    print_table("Table 2. Annual slopes within elevation zones",modeltext,stab(T2),
      "Beta denotes the annual slope on the log(RAI + 1) scale. Lower and upper limits are pointwise 95% confidence limits. P values are two-sided.")
    return(invisible(NULL))
  }
  print_table("Table S1. Year by elevation tests across sampling designs",
    "Primary, repeated-station, six-month and total-effort analyses. All settings exclude E5 before 2020.",ftab(S1),
    "ge3 and ge4 require at least three or four eligible years after the E5 restriction. m6 covers 2016-2023. extended6 includes 2024. total9 includes all months with positive effort.",nmax=15)
  print_table("Table S2. Repeated-station sensitivity",modeltext,summary_wide(S2),
    "Annual beta [95% CI]. ge3 and ge4 require distinct eligible years that need not be consecutive.")
  print_table("Table S3. Observation months and effort definitions",
    "Annual beta [95% CI]. The primary analysis uses species-specific effort.",summary_wide(S3),
    "m6 requires six valid months. extended6 also includes 2024. total9 treats missing species observations in operating months as zero detections.")
  print_table("Table S4a. Alternative aggregation and elevation groups",modeltext,ftab(S4a),
    "Monthly uses the unweighted mean of valid monthly RAI values. Quintile uses equal-count groups derived from 315 stations before annual filters.")
  print_table("Table S4b. Slopes under alternative definitions",
    "Monthly refers to mean monthly RAI. Quintile refers to alternative elevation groupings.",stab(S4b),nmax=25)
  print_table("Table S4c. Elevation quintiles in the original network",
    "Station elevation in metres. Quintiles are held fixed across species and years.",transform(qdef,min_m=round(min_m,2),max_m=round(max_m,2),median_m=round(median_m,2)),
    "The E5 date rule applies to stations at or above 2,000 m before assigning the alternative group label.")
  print_table("Table S5a. Station-specific random slopes",modeltext,data.frame(ftab(S5a),AIC=round(S5a$AIC,1),Lag1=round(S5a$lag1,3)),
    "Main models include random station intercepts. Random-slope models also allow correlated station-specific slopes with time centred at 2019.5.")
  print_table("Table S5b. Annual slopes under alternative random effects",
    "Annual beta [95% CI] from random-intercept and random-intercept-plus-slope models.",summary_wide(S5b))
  bt <- function(d)data.frame(Species=d$species,Term=d$term,Successful=d$success,Requested=d$requested,
    Median=fmt(d$median),Mean=fmt(d$mean),Lower=fmt(d$low),Upper=fmt(d$high),Positive=fmt(d$frac_positive))
  print_table("Table S6a. Station bootstrap of annual slopes",
    "Complete station histories were resampled with replacement within each elevation band.",bt(S6a),
    "Limits are percentile 95% intervals. Positive is the fraction of successful replicates with positive estimates.")
  print_table("Table S6b. Station bootstrap of slope differences",
    "Paired contrasts are computed within each station bootstrap replicate.",bt(S6b),
    "E2_minus_E1 denotes the slope in E2 minus the slope in E1. Limits are pointwise percentile 95% intervals.",25)
  print_table("Table S7a. Matched-sample count sensitivity",
    "Matched log(RAI + 1) LMM and negative binomial mixed models with log(camera-hours / 2400) as offset.",
    data.frame(Species=S7a$species,N=S7a$N,Excluded=S7a$excluded,F=fmt(S7a$LMM_F),df2=round(S7a$LMM_df2,1),
    LMM_P=fp(S7a$LMM_p),Wald=fmt(S7a$NB2_chisq),NB2_P=fp(S7a$NB2_p)),
    "Counts reconstructed from monthly OI and hours must be within 1e-6 of an integer in every valid month. Both models use the same station-years. F numerator df and Wald chi-square df are four.")
  print_table("Table S7b. Matched slopes by elevation band",
    "Annual beta [pointwise 95% CI]. The coefficients describe different response scales.",
    data.frame(Species=S7b$species,Zone=S7b$zone,N=S7b$N,LMM=ci(S7b$LMM,S7b$L_low,S7b$L_high),
      NB2=ci(S7b$NB2,S7b$NB_low,S7b$NB_high)),
    "LMM slopes describe log(RAI + 1). NB2 slopes describe log expected event counts at fixed effort. The two effect sizes are not interchangeable.")
  print_table("Table S7c. Count-model simulation checks",
    "Observed statistics and the central 95% range of 2,000 unconditional simulations per species.",
    data.frame(Species=S7c$species,Statistic=S7c$metric,Observed=S7c$observed,Lower=round(S7c$low,1),
      Median=round(S7c$median,1),Upper=round(S7c$high,1),Outside=ifelse(S7c$observed<S7c$low|S7c$observed>S7c$high,"Yes","No")),
    "Station intercepts were redrawn for each simulation. Discrepancies in totals, maxima or zero frequencies limit interpretation of the count model as independent support.")
}
table_pdf(FALSE);table_pdf(TRUE)
writeLines(c(
"SR v7 | 2016-2023 | E5 starts in 2020 | 297 stations | 1,438 station-years per species",
"Figure 1 is omitted from the public workflow.",
"Figure 2. Descriptive log(zonal arithmetic mean annual RAI + 1). Point area represents the number of stations. Whiskers show 95% percentile limits from 2,500 within-cell bootstrap samples.",
"Figure 3. Counts of eligible stations. E5 before 2020 is outside the analysis window.",
"Figure 4. Annual slopes and pointwise 95% confidence intervals for log(annual RAI + 1). Each panel uses its own horizontal scale.",
"RAI is expressed as estimated independent detections per 100 camera-trap days. It does not measure population density.",
"See 03_QC_internal for audit files and residual plots. Review diagnostics before publication. Do not upload the internal directory."
),file.path(out,"README.txt"))
flag <- any(!tests$fit_ok) || any(bootqc$failed>0) || any(bootqc$singular>0)
status <- if(flag)"REVIEW" else "DONE"
compare <- data.frame(species=T1$species,full_LMM_p=T1$p,matched_LMM_p=S7a$LMM_p,matched_NB2_p=S7a$NB2_p)
csv(compare,"matched_vs_primary")
writeLines(c(status,"Review NB2 simulations and residuals before use.",capture.output(print(compare)),
     capture.output(print(subset(tests,!fit_ok))),capture.output(print(bootqc))),file.path(out,"STATUS.txt"))
message(status," | ",normalizePath(out,winslash="/"))
})
