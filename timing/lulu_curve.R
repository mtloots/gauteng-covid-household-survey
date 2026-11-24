# Smoothness check of the temporal curve

suppressMessages({library(lulustat)})
stopifnot(utils::compareVersion(as.character(utils::packageVersion("lulustat")), "0.1.1") >= 0)
d <- read.csv("sero_time.csv", stringsAsFactors=FALSE)
d$VisitDate <- as.Date(d$VisitDate)
d$week <- as.integer(floor(as.numeric(d$VisitDate - min(d$VisitDate))/7)) + 1L
agg <- aggregate(Positive ~ week, d, function(z) c(p=mean(z), n=length(z)))
obs <- data.frame(week=agg$week, pct=100*agg$Positive[,"p"], n=agg$Positive[,"n"])
obs <- obs[obs$n >= 20, ]
x <- obs$pct
mono <- function(v) all(diff(v) >= -1e-9)
cat("RAW weekly seroprevalence,", nrow(obs), "weeks with n>=20\n")
cat("  decreasing steps:", sum(diff(x) < 0), "of", length(x)-1,
    "-- impossible for a cumulative quantity, so this is sampling noise\n\n")

cat("=== 1. DISCRETE PULSE TRANSFORM of the raw series: variation by scale ===\n")
DD <- dpt(x, nmax = length(x)-1)
D <- DD$D
en <- colSums(abs(D)); tot <- sum(en)
for (i in which(en > 0))
  cat(sprintf("   scale %-3d  pulse mass %8.2f  %5.1f%%\n", i, en[i], 100*en[i]/tot))
cat(sprintf("   residual (trend) mass %8.2f\n", sum(abs(DD$rem))))
cat(sprintf("\n   scales 1-2 (week-to-week wobble): %.1f%% of all variation\n",
    100*sum(en[1:2])/tot))
cat(sprintf("   scales >=5 (epidemic-scale signal): %.1f%%\n",
    100*sum(en[5:length(en)], na.rm=TRUE)/tot))

cat("\n=== 2. LULU on the RAW series ===\n")
for (n in 1:6) { lu <- Un(Ln(x,n),n)
  cat(sprintf("   n=%d  monotone %-5s  max change %6.2f pts\n", n, mono(lu), max(abs(lu-x)))) }
nraw <- min(which(sapply(1:12, function(n) mono(Un(Ln(x,n),n)))))
lu_raw <- Un(Ln(x,nraw),nraw)
cat("   smallest monotone level: n =", nraw, "\n")

cat("\n=== 3. LULU on the INLA fitted curve (the pairing worth using) ===\n")
S <- readRDS("inla_time.rds"); rw <- S$m3$summary.random$week; fx <- S$m3$summary.fixed
fit <- 100/(1+exp(-(fx["(Intercept)","mean"] + rw$mean)))
cat("   INLA fit: decreasing steps", sum(diff(fit) < 0), "of", length(fit)-1, "\n")
for (n in 1:4) { lu <- Un(Ln(fit,n),n)
  cat(sprintf("   n=%d  monotone %-5s  max change %6.2f pts\n", n, mono(lu), max(abs(lu-fit)))) }
nfit <- min(which(sapply(1:12, function(n) mono(Un(Ln(fit,n),n)))))
lu_fit <- Un(Ln(fit,nfit),nfit)
cat("   smallest monotone level: n =", nfit, "  max change", sprintf("%.2f", max(abs(lu_fit-fit))), "points\n")
iso <- isoreg(seq_along(fit), fit)$yf
cat("   isotonic, for comparison:      max change", sprintf("%.2f", max(abs(iso-fit))), "points\n")
cat("\n   monotone INLA+LULU curve:\n   ", paste(sprintf("%.1f", lu_fit), collapse=" "), "\n")
cat("\n=== 4. PER-DRAW LULU WIDTH, on the posterior the monotone curve is built from ===\n")
LW_N <- 2000L
LW_MAXW <- length(fit) - 1L
suppressMessages(library(INLA))
LW_SEED <- 20260901L
set.seed(LW_SEED)
smp <- inla.posterior.sample(LW_N, S$m3, seed = LW_SEED, num.threads = "1:1", verbose = FALSE)
nm <- rownames(smp[[1]]$latent)
iw <- grep("^week:", nm); ib <- grep("^\\(Intercept\\)", nm)
stopifnot(length(iw) == nrow(S$m3$summary.random$week), length(ib) == 1)
dr <- vapply(smp, function(s) 100 * plogis(s$latent[ib] + s$latent[iw]), numeric(length(iw)))
wneed <- apply(dr, 2, function(v) {
  ok <- which(vapply(1:LW_MAXW, function(n) mono(Un(Ln(v, n), n)), logical(1)))
  if (length(ok)) min(ok) else NA_integer_
})
lw_counts <- as.integer(table(factor(wneed, levels = 1:LW_MAXW)))
lw_fail <- sum(is.na(wneed))
cat(sprintf("   %d draws; widths searched 1 to %d; width needed runs %d to %d; draws with no such width: %d\n",
            LW_N, LW_MAXW, min(wneed, na.rm = TRUE), max(wneed, na.rm = TRUE), lw_fail))
cat("   count by width:",
    paste(sprintf("%d:%d", 1:LW_MAXW, lw_counts)[lw_counts > 0], collapse = " "), "\n")

saveRDS(list(obs=obs, dpt=D, lu_raw=lu_raw, nraw=nraw, fit=fit, lu_fit=lu_fit, nfit=nfit, iso=iso,
             sh_short = 100*sum(en[1:2])/tot,
             sh_long  = 100*sum(en[5:length(en)], na.rm=TRUE)/tot,
             dec = sum(diff(x) < 0), steps = length(x)-1L, nweeks = nrow(obs),
             lw_N = LW_N, lw_maxw = LW_MAXW, lw_min = min(wneed, na.rm = TRUE),
             lw_max = max(wneed, na.rm = TRUE), lw_fail = lw_fail, lw_counts = lw_counts,
             lw_seed = LW_SEED, lw_threads = "1:1"),
        "lulu_curve.rds")
