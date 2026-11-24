# Design-weighted estimates

suppressPackageStartupMessages({library(survey); library(splines)})
options(survey.lonely.psu="adjust")
d <- read.csv("analysis_weighted.csv", stringsAsFactors=FALSE)
d$VisitDate <- as.Date(d$VisitDate)
d <- d[!is.na(d$w1) & !is.na(d$Positive),]
d$days  <- as.numeric(d$VisitDate - as.Date("2021-03-01"))
d$site4 <- factor(d$site4, levels=c("Melusi","Atteridgeville_BY","Atteridgeville_F","Hillbrow"))
d$Site  <- factor(d$Site,  levels=c("Melusi","Atteridgeville","Hillbrow"))
des <- svydesign(ids=~DwellingID, strata=~site4, weights=~w1, data=d, nest=TRUE)

prev <- svyby(~Positive, ~site4, des, svyciprop, vartype="ci", method="logit")
m_un <- svyglm(Positive ~ Site,        design=des, family=quasibinomial())
m_ad  <- svyglm(Positive ~ Site + ns(days, 4), design=des, family=quasibinomial())
m_lin <- svyglm(Positive ~ Site + days,        design=des, family=quasibinomial())
lin_p <- tryCatch(anova(m_lin, m_ad)$p, error=function(e) NA)
sub  <- subset(des, Site=="Atteridgeville" & VisitDate < as.Date("2021-07-01"))
m_if <- svyglm(Positive ~ site4,       design=sub, family=quasibinomial())
syst <- subset(des, selection %in% c("Sample","Oversample"))
m_pr <- svyglm(Positive ~ Site + ns(days, 4), design=syst, family=quasibinomial())

alt <- sapply(2:10, function(k) {
  f <- as.formula(sprintf("Positive ~ Site + ns(days, %d)", k))
  unname(exp(coef(svyglm(f, design = des, family = quasibinomial()))["SiteHillbrow"])) })
names(alt) <- paste0("ns", 2:10)
d$month <- factor(format(d$VisitDate, "%Y-%m"))
d$fortnight <- factor(floor(as.numeric(d$VisitDate - min(d$VisitDate)) / 14))
des2 <- svydesign(ids=~DwellingID, strata=~site4, weights=~w1, data=d, nest=TRUE)
m_mon <- svyglm(Positive ~ Site + month,     design=des2, family=quasibinomial())
m_fn  <- svyglm(Positive ~ Site + fortnight, design=des2, family=quasibinomial())

nresp   <- table(d$DwellingID)
d$w1c   <- d$w1 / as.numeric(nresp[as.character(d$DwellingID)])
desc    <- svydesign(ids=~DwellingID, strata=~site4, weights=~w1c, data=d, nest=TRUE)
mc_un   <- svyglm(Positive ~ Site,               design=desc, family=quasibinomial())
mc_ad   <- svyglm(Positive ~ Site + ns(days, 4), design=desc, family=quasibinomial())
subc    <- subset(desc, Site=="Atteridgeville" & VisitDate < as.Date("2021-07-01"))
mc_if   <- svyglm(Positive ~ site4,              design=subc, family=quasibinomial())
dwl <- unique(data.frame(DwellingID = d$DwellingID, site4 = d$site4))
dwl$k <- as.numeric(nresp[as.character(dwl$DwellingID)])
resp_per_dwell <- local({ v <- sprintf("%.2f", tapply(dwl$k, dwl$site4, mean))
                          names(v) <- levels(dwl$site4); v })

orci <- function(m, term) {
  o <- exp(coef(m)[term]); ci <- exp(confint(m)[term,])
  sprintf("%.1f (95%% CI %.1f to %.1f)", o, ci[1], ci[2])
}
W <- list(
  n        = nrow(d),
  dwell    = length(unique(d$DwellingID)),
  pop      = round(sum(d$w1)),
  prev     = prev,
  or_un    = orci(m_un, "SiteHillbrow"),
  or_ad    = orci(m_ad, "SiteHillbrow"),
  or_if    = sprintf("%.2f (95%% CI %.2f to %.2f)", exp(coef(m_if)[2]),
                     exp(confint(m_if)[2,1]), exp(confint(m_if)[2,2])),
  n_if     = nrow(sub$variables),
  or_lin   = orci(m_lin, "SiteHillbrow"),
  lin_p    = if (is.na(lin_p)) NA else sprintf("%.4f", lin_p),
  or_pr    = orci(m_pr, "SiteHillbrow"),
  pr_n     = nrow(syst$variables),
  pr_hill  = sum(syst$variables$Site=="Hillbrow"),
  drop     = nrow(read.csv("sero_time.csv")) - nrow(d),
  addl_pct = round(100*mean(d$selection=="Additional 100", na.rm=TRUE)),
  n_sample = sum(d$selection=="Sample", na.rm=TRUE),
  n_over   = sum(d$selection=="Oversample", na.rm=TRUE),
  hill_addl= round(100*mean(d$selection[d$Site=="Hillbrow"]=="Additional 100", na.rm=TRUE)),
  shrink   = round(100*(1 - coef(m_ad)["SiteHillbrow"]/coef(m_un)["SiteHillbrow"])),
  ns_rng   = sprintf("%.1f to %.1f", min(alt), max(alt)),
  or_month = orci(m_mon, "SiteHillbrow"),
  or_fn    = orci(m_fn,  "SiteHillbrow"),
  share_mon= round(100*(1 - coef(m_mon)["SiteHillbrow"]/coef(m_un)["SiteHillbrow"])),
  share_fn = round(100*(1 - coef(m_fn)["SiteHillbrow"]/coef(m_un)["SiteHillbrow"])),
  realised = table(d$site4),
  target   = 750L,
  pop_c    = round(sum(d$w1c)),
  or_un_c  = orci(mc_un, "SiteHillbrow"),
  or_ad_c  = orci(mc_ad, "SiteHillbrow"),
  or_if_c  = sprintf("%.2f (95%% CI %.2f to %.2f)", exp(coef(mc_if)[2]),
                     exp(confint(mc_if)[2,1]), exp(confint(mc_if)[2,2])),
  resp_per_dwell = resp_per_dwell
)
saveRDS(W, "weighted_results.rds")
cat("saved weighted_results.rds\n")
cat("unadj:", W$or_un, "\nadj (spline):", W$or_ad, "\nadj (linear, sensitivity):", W$or_lin,
    "\nlinearity p:", W$lin_p, "\nshrink:", W$shrink, "%\n")
cat("alt time terms: ns2-10", W$ns_rng, "| month", W$or_month, "| fortnight", W$or_fn,
    "| shares", W$share_mon, W$share_fn, "\n")
cat("realised per stratum:", paste(names(W$realised), W$realised, collapse=" "), "\n")
cat("informality (matched window, n =", W$n_if, "):", W$or_if, "\nAdditional 100 =", W$addl_pct, "% overall,", W$hill_addl, "% of Hillbrow\n")
cat("per-dwelling weight correction: weights sum to", W$pop_c, "| unadjusted", W$or_un_c,
    "| spline-adjusted", W$or_ad_c, "| within-township formality", W$or_if_c, "\n")
cat("respondents per dwelling by stratum:", paste(names(W$resp_per_dwell), W$resp_per_dwell,
    collapse=" "), "\n")
