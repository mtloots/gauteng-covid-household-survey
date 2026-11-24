# Seroprevalence as a smooth function of calendar time (INLA), with and without site

suppressMessages({library(INLA)})
PC <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)))
d <- read.csv("sero_time.csv", stringsAsFactors = FALSE)
d$VisitDate <- as.Date(d$VisitDate)
d$week <- as.integer(floor(as.numeric(d$VisitDate - min(d$VisitDate))/7)) + 1L
d$Site <- factor(d$Site, levels = c("Melusi","Atteridgeville","Hillbrow"))
d$site_i <- as.integer(d$Site)
d$dwell  <- as.integer(factor(d$DwellingID))
cat("n =", nrow(d), " weeks:", max(d$week), " (", format(min(d$VisitDate)), "to", format(max(d$VisitDate)), ")\n\n")
cat("respondents per site per week (blank = no data that week):\n")
print(table(d$Site, d$week))

ctl <- list(dic = TRUE, waic = TRUE, config = TRUE)
fit <- function(f, lab) {
  m <- inla(f, family = "binomial", Ntrials = 1, data = d,
            control.compute = ctl, control.predictor = list(compute = TRUE))
  cat(sprintf("%-42s DIC %8.1f   WAIC %8.1f   pD %6.1f\n", lab, m$dic$dic, m$waic$waic, m$dic$p.eff))
  m
}
cat("\n=== MODEL COMPARISON ===\n")
DW <- quote(f(dwell, model="iid", hyper=PC))
m0 <- fit(Positive ~ 1 + f(dwell, model="iid", hyper=PC),            "M0  intercept only")
m1 <- fit(Positive ~ Site + f(dwell, model="iid", hyper=PC),         "M1  site only (the paper's model)")
m2 <- fit(Positive ~ f(week, model="rw1", hyper=PC, scale.model=TRUE) +
                     f(dwell, model="iid", hyper=PC),                "M2  time only, shared smooth")
m3 <- fit(Positive ~ Site + f(week, model="rw1", hyper=PC, scale.model=TRUE) +
                     f(dwell, model="iid", hyper=PC),                "M3  site + shared time smooth")
m4 <- fit(Positive ~ Site + f(week, model="rw1", hyper=PC, scale.model=TRUE, replicate=site_i) +
                     f(dwell, model="iid", hyper=PC),                "M4  site + site-specific smooths")

m1n <- fit(Positive ~ Site,                                                   "M1n site only, no dwelling")
m3n <- fit(Positive ~ Site + f(week, model="rw1", hyper=PC, scale.model=TRUE), "M3n site + time, no dwelling")

fit_fx <- function(f, lab) {
  m <- inla(f, family = "binomial", Ntrials = 1, data = d,
            control.compute = ctl, control.predictor = list(compute = TRUE),
            control.fixed = list(prec = 1/4, prec.intercept = 1/25))
  cat(sprintf("%-42s DIC %8.1f   WAIC %8.1f   pD %6.1f\n", lab, m$dic$dic, m$waic$waic, m$dic$p.eff))
  m
}
d$weekf <- factor(d$week)
m5 <- fit_fx(Positive ~ Site + weekf + f(dwell, model="iid", hyper=PC), "M5  site + week as a fixed factor")
wkc <- m5$summary.fixed[grepl("^weekf", rownames(m5$summary.fixed)), ]
cat(sprintf("   largest weekly coefficient %.2f [%.2f, %.2f] at %s\n",
    max(wkc$mean), wkc$`0.025quant`[which.max(wkc$mean)], wkc$`0.975quant`[which.max(wkc$mean)],
    rownames(wkc)[which.max(wkc$mean)]))
tw   <- table(d$week, d$Site)
wk2  <- as.integer(rownames(tw))[rowSums(tw > 0) >= 2]
ds   <- d[d$week %in% wk2, ]
cat("\nweeks carrying at least two sites:", length(wk2), " respondents:", nrow(ds), "\n")
fits <- function(f, lab) { m <- inla(f, family="binomial", Ntrials=1, data=ds,
    control.compute=ctl, control.predictor=list(compute=TRUE))
  cat(sprintf("%-42s DIC %8.1f\n", lab, m$dic$dic)); m }
m1s <- fits(Positive ~ Site + f(dwell, model="iid", hyper=PC),                "M1s site only, >=2-site weeks")
m3s <- fits(Positive ~ Site + f(week, model="rw1", hyper=PC, scale.model=TRUE) +
                      f(dwell, model="iid", hyper=PC),                        "M3s site + time, >=2-site weeks")

cat("\n=== SITE EFFECTS, log-odds relative to Melusi ===\n")
show <- function(m, lab) {
  f <- m$summary.fixed
  r <- rownames(f)[grepl("^Site", rownames(f))]
  cat("--", lab, "\n")
  for (i in r) cat(sprintf("   %-24s %7.3f  [%7.3f, %7.3f]\n", i, f[i,"mean"], f[i,"0.025quant"], f[i,"0.975quant"]))
}
show(m1, "M1, no time adjustment  (what the raw comparison says)")
show(m3, "M3, adjusted for a shared time smooth")
show(m4, "M4, adjusted for site-specific time smooths")
cat("\n=== DWELLING-LEVEL VARIATION, now that it is allowed to exist ===\n")
for (nm in c("m1","m3")) { m <- get(nm)
  sdm <- inla.tmarginal(function(x) 1/sqrt(x), m$marginals.hyperpar[["Precision for dwell"]])
  q <- inla.qmarginal(c(0.5, 0.025, 0.975), sdm)
  cat(sprintf("   %s dwelling SD %.3f  [%.3f, %.3f]\n", nm, q[1], q[2], q[3])) }
saveRDS(list(d=d, m0=m0, m1=m1, m2=m2, m3=m3, m4=m4,
             m1n=m1n, m3n=m3n, m5=m5, m1s=m1s, m3s=m3s,
             n_wk2=length(wk2), n_sub=nrow(ds)), "inla_time.rds")
