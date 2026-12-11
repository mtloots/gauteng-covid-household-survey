# Collects the results quoted in the manuscript

suppressMessages(suppressWarnings(try(library(INLA), silent = TRUE)))
S   <- readRDS("inla_time.rds")
B   <- readRDS("bn_period_node.rds")
L   <- readRDS("lulu_curve.rds")
d   <- read.csv("sero_time.csv", stringsAsFactors = FALSE)
d$VisitDate <- as.Date(d$VisitDate)
d$Period <- factor(ifelse(d$VisitDate < as.Date("2021-07-01"), "MarJun", "JulOct"),
                   levels = c("MarJun","JulOct"))
d$Site <- factor(d$Site, levels = c("Melusi","Atteridgeville","Hillbrow"))

n_tested <- nrow(d); n_frame <- nrow(B$V)
tab_n <- table(d$Site, d$Period)
tab_p <- 100*prop.table(table(d$Site, d$Period, d$Positive), c(1,2))[,, "1"]
rise  <- tab_p[,"JulOct"] - tab_p[,"MarJun"]

orr <- function(m, s) { f <- m$summary.fixed[paste0("Site", s), ]
  sprintf("%.2f (95%% CrI %.2f to %.2f)", exp(f$mean), exp(f$`0.025quant`), exp(f$`0.975quant`)) }
dic <- function(m) sprintf("%.1f", m$dic$dic)
share_timing <- round(100*(1 - S$m3$summary.fixed["SiteHillbrow","mean"] /
                              S$m1$summary.fixed["SiteHillbrow","mean"]))
share_timing_marg <- round(100*(1 - S$m3n$summary.fixed["SiteHillbrow","mean"] /
                                   S$m1n$summary.fixed["SiteHillbrow","mean"]))
stopifnot(abs(share_timing - share_timing_marg) <= 1)

dwell_sd <- local({
  hp <- S$m3$summary.hyperpar["Precision for dwell", c("0.5quant", "0.975quant", "0.025quant")]
  q <- 1/sqrt(unlist(hp))
  sprintf("%.2f (95%% CrI %.2f to %.2f)", q[1], q[2], q[3]) })

ci_site <- local({
  V <- B$V
  y  <- as.integer(V$Serostatus == levels(factor(V$Serostatus))[2])
  a  <- anova(glm(y ~ Period, binomial, V), glm(y ~ Period + Site, binomial, V), test = "LRT")
  tb <- table(V$Site, V$Period)
  cv <- suppressWarnings(sqrt(chisq.test(tb)$statistic /
        (sum(tb) * (min(dim(tb)) - 1))))
  list(p = sprintf("%.3f", a[["Pr(>Chi)"]][2]),
       dev = sprintf("%.1f", a$Deviance[2]), df = a$Df[2],
       cramer = sprintf("%.2f", cv)) })

PROTO <- local({
  pd <- as.Date("2020-08-31")
  wd <- c("one","two","three","four","five","six","seven","eight","nine","ten","eleven","twelve")
  list(date = format(pd, "%d %B %Y"),
       gap  = wd[round(as.numeric(min(d$VisitDate) - pd) / (365.25/12))]) })

PP <- local({
  m <- readRDS("mono_posterior.rds")
  pk <- as.Date("2021-06-27")
  dd <- d
  dd$week <- as.integer(floor(as.numeric(dd$VisitDate - min(dd$VisitDate))/7)) + 1L
  dd$wkdate <- min(dd$VisitDate) + (dd$week - 1) * 7
  i <- which.min(abs(m$dates - pk))
  tot <- max(m$fit) - min(m$fit); aft <- m$fit[length(m$fit)] - m$fit[i]
  comp <- table(factor(dd$Site[dd$wkdate > pk],
                       levels = c("Melusi", "Atteridgeville", "Hillbrow")))
  list(tot = sprintf("%.0f", tot), aft = sprintf("%.0f", aft),
       pct = round(100 * aft / tot), hill = round(100 * comp[["Hillbrow"]] / sum(comp))) })

gap_ratio <- sprintf("%.0f", exp(S$m1$summary.fixed["SiteHillbrow","mean"]) /
                             exp(S$m3$summary.fixed["SiteHillbrow","mean"]))

cdt <- readRDS("cutdate.rds")
mb_period <- cdt$jul01_p
mb_site   <- cdt$jul01_s
mb_thresh <- cdt$jul01_thr
stopifnot(isTRUE(all.equal(mb_period, B$bs[B$bs$from=="Period" & B$bs$to=="Serostatus", "strength"])),
          isTRUE(all.equal(mb_site,   B$bs[B$bs$from=="Site"   & B$bs$to=="Serostatus", "strength"])),
          isTRUE(all.equal(mb_thresh, unname(attr(B$bs, "threshold")))))

a <- subset(d, Site=="Atteridgeville" & Period=="MarJun")

or_within <- function(s) {
  a <- subset(d, Site==s & Period=="MarJun"); b <- subset(d, Site==s & Period=="JulOct")
  ft <- fisher.test(matrix(c(sum(b$Positive), nrow(b)-sum(b$Positive),
                             sum(a$Positive), nrow(a)-sum(a$Positive)), 2, byrow=TRUE))
  sprintf("%.2f (95%% CI %.2f to %.2f)", ft$estimate, ft$conf.int[1], ft$conf.int[2])
}
or_within_bare <- function(s) {
  a <- subset(d, Site==s & Period=="MarJun"); b <- subset(d, Site==s & Period=="JulOct")
  ft <- fisher.test(matrix(c(sum(b$Positive), nrow(b)-sum(b$Positive),
                             sum(a$Positive), nrow(a)-sum(a$Positive)), 2, byrow=TRUE))
  sprintf("%.2f (%.2f to %.2f)", ft$estimate, ft$conf.int[1], ft$conf.int[2])
}
n_late <- function(s) sum(d$Site==s & d$Period=="JulOct")
n_early<- function(s) sum(d$Site==s & d$Period=="MarJun")
sh <- readRDS("share_timing.rds")$share
share_lo <- round(quantile(sh, .025)); share_hi <- round(quantile(sh, .975))
arcs <- B$bs[B$bs$strength > attr(B$bs,"threshold") & B$bs$direction >= 0.5, ]
arcs <- arcs[order(-arcs$strength), c("from","to","strength")]

fmt <- function(x, d = 1) sprintf(paste0("%.", d, "f"), x)

DD <- local({
  r <- function(m) round(m$dic$dic, 1)
  list(time_to_site = fmt(r(S$m1) - r(S$m3)),
       site_to_time = fmt(r(S$m2) - r(S$m3)),
       sst          = fmt(r(S$m3) - r(S$m4)))
})

da <- d[!is.na(d$Age) & d$Sex %in% c("Male","Female") & d$Site=="Atteridgeville", ]
da$AgeB <- cut(da$Age, c(0,30,45,60,120), labels=c("18-30","31-45","46-60","60+"))
gor <- function(m){ci <- suppressMessages(confint(m, "PeriodJulOct"))
  sprintf("%.2f (95%% CI %.2f to %.2f)", exp(coef(m)["PeriodJulOct"]), exp(ci[1]), exp(ci[2]))}
comp_crude <- gor(glm(Positive ~ Period, binomial, da))
comp_adj   <- gor(glm(Positive ~ Period + AgeB + Sex, binomial, da))
age_med_early <- median(da$Age[da$Period=="MarJun"]); age_med_late <- median(da$Age[da$Period=="JulOct"])
d$week <- as.integer(floor(as.numeric(d$VisitDate - min(d$VisitDate))/7)) + 1L
MP <- readRDS("mono_posterior.rds")
fig_dates <- MP$dates; fig_mono <- MP$fit; fig_lo <- MP$lo; fig_hi <- MP$hi
pp <- function(v) sprintf("%.1f (95%% CrI %.1f to %.1f)", v[1], v[2], v[3])
MP_pflank <- sprintf("%.3f", floor(1000 * min(MP$p_win_gt_pre, MP$p_win_gt_pos)) / 1000)
MP_flank_txt <- if (min(MP$p_win_gt_pre, MP$p_win_gt_pos) == 1) sprintf("in all %d posterior draws", MP$N) else
  sprintf("with posterior probability at least %s", MP_pflank)
obs_site <- aggregate(cbind(p = Positive) ~ Site + week, d, mean)
obs_site$n <- aggregate(Positive ~ Site + week, d, length)$Positive
obs_site$date <- min(d$VisitDate) + (obs_site$week - 1)*7
asx <- readRDS("agesex_adjust.rds")$m3a$summary.fixed
asx_or <- function(s) sprintf("%.2f (95%% CrI %.2f to %.2f)", exp(asx[paste0("Site",s),"mean"]),
  exp(asx[paste0("Site",s),"0.025quant"]), exp(asx[paste0("Site",s),"0.975quant"]))

d$hasReg <- !is.na(d$Region) & d$Region != ""
reg_tab <- function(s) { a <- subset(d, Site==s); tb <- table(a$Period, a$hasReg)
  list(pe = 100*tb["MarJun","TRUE"]/sum(tb["MarJun",]),
       pl = 100*tb["JulOct","TRUE"]/sum(tb["JulOct",]),
       p  = fisher.test(tb)$p.value) }
reg_att <- reg_tab("Atteridgeville")
gor2 <- function(m){ci <- suppressMessages(confint(m,"PeriodJulOct"))
  sprintf("%.2f (95%% CI %.2f to %.2f)", exp(coef(m)["PeriodJulOct"]), exp(ci[1]), exp(ci[2]))}
reg_sub <- local({
  a <- subset(d, Site=="Atteridgeville" & hasReg); a$Region <- factor(a$Region)
  tb <- table(a$Region, a$Period); both <- rownames(tb)[tb[,"MarJun"]>=5 & tb[,"JulOct"]>=5]
  b <- droplevels(subset(a, Region %in% both))
  list(nzero = sum(tb[,"JulOct"]==0), nboth = length(both),
       nany = sum(tb[,"MarJun"] >= 1 & tb[,"JulOct"] >= 1), n = nrow(b),
       or = gor2(glm(Positive ~ Period + Region, binomial, b))) })
waic <- function(m) sprintf("%.1f", m$waic$waic)
or_inf <- local({
  a <- subset(d, Site=="Atteridgeville" & Period=="MarJun")
  i <- subset(a, DwellingType=="Informal"); f <- subset(a, DwellingType=="Formal")
  ft <- fisher.test(matrix(c(sum(i$Positive), nrow(i)-sum(i$Positive),
                             sum(f$Positive), nrow(f)-sum(f$Positive)), 2, byrow=TRUE))
  list(n = nrow(i), pct = sprintf("%.1f", 100*mean(i$Positive)),
       or = sprintf("%.2f (95%% CI %.2f to %.2f)", ft$estimate, ft$conf.int[1], ft$conf.int[2]))
})

FL <- readRDS("flow.rds")
NR <- readRDS("nonresponse.rds")
NRC <- local({
  pre <- 100 * tapply(d$VisitDate < NR$date_lo, d$Site, mean)
  list(pre_mel = sprintf("%.0f", pre[["Melusi"]]),
       pre_att = sprintf("%.0f", pre[["Atteridgeville"]]),
       aft_att = sprintf("%.0f", 100 * NR$after_last_by_site[["Atteridgeville"]] /
                                       NR$by_site_win[["Atteridgeville"]]),
       att_last = sub("^0", "", format(NR$last_enrol[["Atteridgeville"]], "%d %B %Y")))
})
fl_gap <- FL$consent_blood - FL$determinate - FL$sample_err
stopifnot(FL$determinate - FL$minors == n_tested, FL$no_dated == 0, nrow(B$V) == FL$frame)
VAC <- list(phase2 = as.Date("2021-05-17"))
VAC$tsh_pre <- round(100 * mean(d$VisitDate[d$Site != "Hillbrow"] < VAC$phase2))
DS <- readRDS("design.rds")
ds_pct <- function(g, st="Sample") sprintf("%.1f", DS$prev_samp[g])

FM <- local({
  a <- subset(d, Site == "Atteridgeville" & Period == "MarJun")
  g <- function(ty) subset(a, DwellingType == ty)
  f <- g("Formal"); b <- g("Backyard"); i <- g("Informal")
  ft <- fisher.test(matrix(c(sum(f$Positive), nrow(f) - sum(f$Positive),
                             sum(b$Positive), nrow(b) - sum(b$Positive)), 2, byrow = TRUE))
  cnt <- function(x) sprintf("%d / %d", sum(x$Positive), nrow(x))
  list(counts = c(cnt(f), cnt(b), cnt(i)),
       pct = round(100 * c(mean(f$Positive), mean(b$Positive), mean(i$Positive)), 1),
       or = sprintf("%.2f", ft$estimate),
       ci = sprintf("%.2f to %.2f", ft$conf.int[1], ft$conf.int[2]),
       lo = ft$conf.int[1], hi = ft$conf.int[2],
       n = nrow(f) + nrow(b),
       med_f = format(median(f$VisitDate), "%d %B"), med_b = format(median(b$VisitDate), "%d %B"))
})

OV <- local({
  dd <- d[!is.na(d$VisitDate), ]
  tb <- table(dd$Site, dd$week)
  all3 <- sum(colSums(tb > 0) == 3)
  common <- function(a, b) {
    w <- colnames(tb)[tb[a, ] > 0 & tb[b, ] > 0]
    c(k = length(w), nb = sum(tb[b, w]), pb = 100 * sum(tb[b, w]) / sum(tb[b, ]))
  }
  mh <- common("Melusi", "Hillbrow"); ah <- common("Atteridgeville", "Hillbrow")
  list(weeks = ncol(tb), all3 = all3,
       pct_resp = round(100 * sum(tb[, colSums(tb > 0) == 3]) / sum(tb)),
       mh_weeks = unname(mh["k"]), mh_hill = unname(mh["nb"]),
       mh_hill_pct = sprintf("%.1f", unname(mh["pb"])),
       ah_weeks = unname(ah["k"]), ah_hill = unname(ah["nb"]),
       ah_hill_pct = sprintf("%.1f", unname(ah["pb"])))
})

DWW <- local({
  wid <- function(m, s, scale = c("logodds","odds")) {
    f <- m$summary.fixed[paste0("Site", s), ]
    if (match.arg(scale) == "logodds") f$`0.975quant` - f$`0.025quant`
    else exp(f$`0.975quant`) - exp(f$`0.025quant`) }
  r <- function(s, sc) wid(S$m3, s, sc) / wid(S$m3n, s, sc)
  fac <- c(r("Atteridgeville","logodds"), r("Hillbrow","logodds"),
           r("Atteridgeville","odds"),    r("Hillbrow","odds"))
  list(max_pct = round(100 * (max(fac) - 1)), fac = fac,
       txt = sprintf("%.2f to %.2f", min(fac), max(fac)))
})

ALT <- local({
  share <- function(m) round(100 * (1 - m$summary.fixed["SiteHillbrow","mean"] /
                                        S$m1$summary.fixed["SiteHillbrow","mean"]))
  Wt <- readRDS("weighted_results.rds")
  alt_shares <- c(week = share(S$m5), month = Wt$share_mon, fortnight = Wt$share_fn)
  list(wkfac    = orr(S$m5,  "Hillbrow"),
       sub_un   = orr(S$m1s, "Hillbrow"),
       sub_ad   = orr(S$m3s, "Hillbrow"),
       n_wk2    = S$n_wk2, n_sub = S$n_sub,
       share_wk = unname(alt_shares[["week"]]),
       share_alt_lo = min(alt_shares), share_alt_hi = max(alt_shares),
       wk_max = local({ f <- S$m5$summary.fixed[grepl("^weekf", rownames(S$m5$summary.fixed)), ]
         i <- which.max(f$mean)
         sprintf("%.2f (95%% CrI %.2f to %.2f)", f$mean[i], f$`0.025quant`[i], f$`0.975quant`[i]) }))
})

FR <- local({
  V <- B$V
  pc <- function(tb, s) 100 * tb[[s]] / sum(tb)
  tf <- table(V$Site); td <- table(d$Site)
  list(hill_f = sprintf("%.0f", pc(tf, "Hillbrow")), hill_d = sprintf("%.0f", pc(td, "Hillbrow")),
       mel_f  = sprintf("%.0f", pc(tf, "Melusi")),   mel_d  = sprintf("%.0f", pc(td, "Melusi")),
       late_mel = sum(V$Site == "Melusi" & V$Period == "JulOct"))
})

SC <- list(short = sprintf("%.1f", L$sh_short), long = sprintf("%.1f", L$sh_long))

LW <- list(N = L$lw_N, min = L$lw_min, max = L$lw_max, fail = L$lw_fail)
stopifnot(LW$min >= 1L, LW$max <= L$lw_maxw, LW$N > 0L)

MPS <- readRDS("mono_posterior.rds")
stopifnot(identical(MPS$seed, L$lw_seed), identical(MPS$threads, L$lw_threads))
REPRO <- list(seed = format(MPS$seed, scientific = FALSE), threads = MPS$threads,
              lulu = as.character(utils::packageVersion("lulustat")))
stopifnot(utils::compareVersion(REPRO$lulu, "0.1.1") >= 0)

WK <- local({
  dd <- d[!is.na(d$VisitDate), ]
  dd$week <- floor(as.numeric(as.Date(dd$VisitDate) - min(as.Date(dd$VisitDate))) / 7) + 1L
  ag <- aggregate(Positive ~ week, dd, function(z) c(p = mean(z), n = length(z)))
  p <- ag$Positive[ag$Positive[, "n"] >= 20, "p"]
  list(steps = length(p) - 1L, dec = sum(diff(p) < 0))
})

WS <- readRDS("within_site.rds")
if (!exists("W")) W <- readRDS("weighted_results.rds")
CP <- readRDS("cross_projection.rds")
CPQ <- S$m3$summary.fixed["SiteHillbrow", ]
stopifnot(CP$tsh$or_pt > exp(CPQ$`0.025quant`), CP$tsh$or_pt < exp(CPQ$`0.975quant`))
stopifnot(isTRUE(CP$tsh$inside_all))
pq <- function(p) if (grepl("^\\s*<", p)) paste0("p ", trimws(p)) else paste0("p = ", p)
stopifnot(isTRUE(WS$all_above_one))

nz <- function(x) rapply(x, function(s) gsub("(^|[^0-9])0([1-9] [A-Z][a-z]+)", "\\1\\2", s),
                         classes = "character", how = "replace")
DS <- nz(DS); CP <- nz(CP); PROTO <- nz(PROTO)

stopifnot(as.numeric(DD$time_to_site) > as.numeric(DD$site_to_time),
          DS$or_roche$or > 5, DS$or_unvroche$or > 5,
          abs(log(as.numeric(sub(" .*", "", comp_adj)) / as.numeric(sub(" .*", "", comp_crude)))) < log(1.25))

clus_or <- function(y, x, cl) {
  m <- glm(y ~ x, binomial); X <- model.matrix(m); r <- y - fitted(m); w <- fitted(m) * (1 - fitted(m))
  br <- solve(t(X) %*% (X * w)); sc <- rowsum(X * r, cl); V <- br %*% (t(sc) %*% sc) %*% br
  b <- unname(coef(m)[2]); se <- sqrt(V[2, 2])
  list(or = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
       txt = sprintf("%.2f to %.2f", exp(b - 1.96 * se), exp(b + 1.96 * se))) }
CLW <- lapply(setNames(levels(d$Site), levels(d$Site)), function(s) { a <- d[d$Site == s, ]
  clus_or(a$Positive, as.integer(a$Period == "JulOct"), a$DwellingID) })
stopifnot(all(sapply(CLW, function(z) z$lo > 1)))
FMc <- local({ a <- subset(d, Site == "Atteridgeville" & Period == "MarJun" & DwellingType %in% c("Formal", "Backyard"))
  clus_or(a$Positive, as.integer(a$DwellingType == "Formal"), a$DwellingID) })
stopifnot(FMc$lo < 1, FMc$hi > 1, FMc$hi < 2)
fl_noblood <- FL$enumerated - FL$consent_blood
stopifnot(fl_noblood + fl_gap == FL$no_lab)
AW <- read.csv("analysis_weighted.csv", stringsAsFactors = FALSE)
AW <- AW[!is.na(AW$w1), ]
inf_in_F <- sum(AW$site4 == "Atteridgeville_F" & AW$DwellingType == "Informal")
stopifnot(inf_in_F == sum(d$Site == "Atteridgeville" & d$DwellingType == "Informal"),
          sum(AW$site4 == "Atteridgeville_BY" & AW$DwellingType != "Backyard") == 0)
hill_flats_an <- sum(d$Site == "Hillbrow" & d$DwellingType == "Flats")
stopifnot(hill_flats_an + DS$rec_hill_nonflat == sum(d$Site == "Hillbrow"),
          DS$rec_alt_n[["Hillbrow"]] - hill_flats_an == FL$minors)
PRI <- local({ h <- S$m3$all.hyper$random[[1]]$hyper$theta; cf <- S$m3$.args$control.fixed
  list(U = h$param[1], alpha = h$param[2], prior = h$prior, prec = cf$prec, prec_int = cf$prec.intercept) })
stopifnot(PRI$prior == "pc.prec", identical(S$m3$all.hyper$random[[2]]$hyper$theta$param, S$m3$all.hyper$random[[1]]$hyper$theta$param))
n_pairs <- length(sh)
M4C <- local({ r <- S$m4$summary.random$week; k <- nrow(r) / 3
  list(k = k, sums = sapply(1:3, function(j) sum(r$mean[((j - 1) * k + 1):(j * k)]))) })
stopifnot(M4C$k == length(unique(d$week)), all(abs(M4C$sums) < 0.01))
stopifnot(ALT$share_wk == min(ALT$share_alt_lo, ALT$share_wk), W$share_fn == ALT$share_alt_hi)
stopifnot(all(sapply(B$V, is.factor)), identical(levels(B$V$Age), c("18-30", "31-45", "46-60", "60+")))
