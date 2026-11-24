# Dwelling random effect models

suppressMessages({library(INLA)})
d <- read.csv("sero_time.csv", stringsAsFactors=FALSE)
d$VisitDate <- as.Date(d$VisitDate)
d$week <- as.integer(floor(as.numeric(d$VisitDate - min(d$VisitDate))/7)) + 1L
d$Site <- factor(d$Site, levels=c("Melusi","Atteridgeville","Hillbrow"))
d$site_i <- as.integer(d$Site)
d$dwell <- as.integer(factor(d$DwellingID))
cat("n =", nrow(d), " dwellings =", max(d$dwell), " mean per dwelling =",
    round(nrow(d)/max(d$dwell),2), "\n\n")
ctl <- list(dic=TRUE, waic=TRUE)
fit <- function(f, lab) { m <- inla(f, family="binomial", Ntrials=1, data=d, control.compute=ctl)
  cat(sprintf("%-46s DIC %8.1f  WAIC %8.1f\n", lab, m$dic$dic, m$waic$waic)); m }
cat("=== WITHOUT the dwelling effect (what I reported before) ===\n")
a1 <- fit(Positive ~ Site, "site only")
a3 <- fit(Positive ~ Site + f(week, model="rw1"), "site + shared time smooth")
cat("\n=== WITH a dwelling random effect ===\n")
b1 <- fit(Positive ~ Site + f(dwell, model="iid"), "site only + dwelling")
b3 <- fit(Positive ~ Site + f(week, model="rw1") + f(dwell, model="iid"), "site + time + dwelling")
b4 <- fit(Positive ~ Site + f(week, model="rw1", replicate=site_i) + f(dwell, model="iid"),
          "site + site-specific time + dwelling")
cat("\n=== ODDS RATIOS vs MELUSI: how much did the intervals widen? ===\n")
sh <- function(m, lab) { f <- m$summary.fixed
  for (s in c("SiteAtteridgeville","SiteHillbrow"))
    cat(sprintf("  %-34s %-16s OR %5.2f  [%5.2f, %5.2f]  width %.2f\n", lab, sub("Site","",s),
        exp(f[s,"mean"]), exp(f[s,"0.025quant"]), exp(f[s,"0.975quant"]),
        exp(f[s,"0.975quant"])-exp(f[s,"0.025quant"]))) }
sh(a3, "time, NO dwelling effect"); sh(b3, "time + dwelling effect")
sh(b4, "site-specific time + dwelling")
cat("\n=== dwelling-level variance ===\n")
h <- b3$summary.hyperpar
print(round(h[grep("dwell", rownames(h)), c("mean","0.025quant","0.975quant")], 3))
cat("implied dwelling SD on the log-odds scale:",
    round(1/sqrt(h[grep("dwell", rownames(h)),"mean"]), 3), "\n")
saveRDS(list(d=d,b1=b1,b3=b3,b4=b4), "inla_dwelling.rds")
