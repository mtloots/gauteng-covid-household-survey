# Age and sex adjustment and cut-date checks

suppressMessages({library(dplyr); library(bnlearn); library(INLA)})
set.seed(20260808)
W0 <- read.csv("network_frame.csv", stringsAsFactors = FALSE)
W0$VisitDate <- as.Date(W0$VisitDate)

build <- function(cut) {
  W <- W0
  W$Period <- factor(ifelse(W$VisitDate < as.Date(cut), "Early", "Late"), c("Early","Late"))
  W$VisitDate <- NULL
  V <- W %>% mutate(across(everything(), ~factor(as.character(.x))))
  droplevels(V[complete.cases(V), ])
}
cat("=== (a) CUT-DATE SENSITIVITY: Markov blanket and period arc across the boundary sweep ===\n")
BOOT_R <- 500L
BOOT_SEED <- 20260808L
CUTS <- c("2021-06-15" = "jun15", "2021-07-01" = "jul01", "2021-07-15" = "jul15",
          "2021-08-01" = "aug01", "2021-08-15" = "aug15", "2021-09-01" = "sep01",
          "2021-10-01" = "oct01")
CLAB <- c(jun15 = "15 June 2021",      jul01 = "1 July 2021 (main text)", jul15 = "15 July 2021",
          aug01 = "1 August 2021",     aug15 = "15 August 2021",          sep01 = "1 September 2021",
          oct01 = "1 October 2021")
CD <- list()
for (cut in names(CUTS)) {
  V <- build(cut)
  exo <- c("Site","Sex","Age","Period")
  BL <- rbind(expand.grid(from=setdiff(names(V), exo), to=exo, stringsAsFactors=FALSE),
              data.frame(from="Serostatus", to=setdiff(names(V), c("Serostatus", exo))))
  set.seed(BOOT_SEED)
  bs <- boot.strength(V, R=BOOT_R, algorithm="hc", algorithm.args=list(blacklist=BL, restart=10, perturb=5))
  thr <- attr(bs, "threshold")
  avg <- cextend(averaged.network(bs, threshold=thr), strict=FALSE)
  pe <- bs[bs$from=="Period" & bs$to=="Serostatus","strength"]
  si <- bs[bs$from=="Site" & bs$to=="Serostatus","strength"]
  nlate <- sum(V$Period == "Late")
  cat(sprintf("  cut %s   n=%3d   Early/Late %3d/%3d   MB(Serostatus) = {%s}   Period->Sero %.3f   Site->Sero %.3f   threshold %.3f\n",
      cut, nrow(V), nrow(V) - nlate, nlate,
      paste(mb(avg,"Serostatus"), collapse=", "), pe, si, thr))
  tag <- CUTS[[cut]]
  CD[[paste0(tag, "_mb")]] <- paste(mb(avg, "Serostatus"), collapse = ", ")
  CD[[paste0(tag, "_p")]]  <- pe
  CD[[paste0(tag, "_s")]]  <- si
  CD[[paste0(tag, "_n")]]  <- nrow(V)
  CD[[paste0(tag, "_late")]] <- nlate
  CD[[paste0(tag, "_thr")]] <- thr
}
CD$tags   <- unname(CUTS)
CD$labels <- unname(CLAB[unname(CUTS)])
CD$n_july <- local({
  W <- W0
  W$Period <- factor(ifelse(W$VisitDate < as.Date("2021-07-01"), "Early", "Late"), c("Early","Late"))
  dts <- W$VisitDate
  W$VisitDate <- NULL
  V <- W %>% mutate(across(everything(), ~factor(as.character(.x))))
  sum(format(dts[complete.cases(V)], "%Y-%m") == "2021-07")
})
cat(sprintf("  complete-case visits in July 2021: %d\n", CD$n_july))
CD$R <- BOOT_R
CD$mcse <- max(sapply(unlist(CD[c(paste0(CD$tags, "_p"), paste0(CD$tags, "_s"))]),
                      function(p) sqrt(p*(1-p)/BOOT_R)))
CD$provenance <- paste0("sensitivity_checks.R on network_frame.csv, one run, R=", BOOT_R,
                        " per boundary from seed ", BOOT_SEED, ", ", format(Sys.Date()))
saveRDS(CD, "cutdate.rds")
cat(sprintf("  Monte Carlo standard error of a strength at R=%d: %.4f\n", BOOT_R, CD$mcse))
cat("\n=== (b) AGE/SEX-ADJUSTED SITE CONTRASTS (INLA, shared time trend) ===\n")
d <- read.csv("sero_time.csv"); d$VisitDate <- as.Date(d$VisitDate)
d$week <- as.integer(floor(as.numeric(d$VisitDate - min(d$VisitDate))/7)) + 1L
d$Site <- factor(d$Site, levels=c("Melusi","Atteridgeville","Hillbrow"))
d$AgeB <- cut(d$Age, c(0,30,45,60,120), labels=c("18-30","31-45","46-60","60+"))
da <- d[!is.na(d$AgeB) & d$Sex %in% c("Male","Female"), ]
cat("  respondents with age and sex:", nrow(da), "of", nrow(d), "\n")
PC <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)))
da$dwell <- as.integer(factor(da$DwellingID))
m3a <- inla(Positive ~ Site + Sex + AgeB + f(week, model="rw1", hyper=PC, scale.model=TRUE) +
              f(dwell, model="iid", hyper=PC), family="binomial", Ntrials=1,
            data=da, control.compute=list(dic=TRUE))
m3p <- inla(Positive ~ Site + f(week, model="rw1", hyper=PC, scale.model=TRUE) +
              f(dwell, model="iid", hyper=PC), family="binomial", Ntrials=1,
            data=da, control.compute=list(dic=TRUE))
g <- function(m,s){f<-m$summary.fixed[paste0("Site",s),]
  sprintf("%.2f [%.2f, %.2f]", exp(f$mean), exp(f$`0.025quant`), exp(f$`0.975quant`))}
cat("  Hillbrow:       unadjusted-for-demographics", g(m3p,"Hillbrow"), "  with age+sex", g(m3a,"Hillbrow"), "\n")
cat("  Atteridgeville: unadjusted-for-demographics", g(m3p,"Atteridgeville"), "  with age+sex", g(m3a,"Atteridgeville"), "\n")
saveRDS(list(m3a=m3a), "agesex_adjust.rds")
