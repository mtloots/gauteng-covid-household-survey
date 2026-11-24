# Posterior summaries of the temporal curve

suppressMessages({library(INLA); library(lulustat)})
S <- readRDS("inla_time.rds")
d <- read.csv("sero_time.csv", stringsAsFactors = FALSE)
d$VisitDate <- as.Date(d$VisitDate)

N <- 2000
SEED <- 20260901L

set.seed(SEED)
cat("drawing", N, "samples from the joint posterior ...\n")
smp <- inla.posterior.sample(N, S$m3, seed = SEED, num.threads = "1:1", verbose = FALSE)

nm  <- rownames(smp[[1]]$latent)
iw  <- grep("^week:", nm)
ib  <- grep("^\\(Intercept\\)", nm)
stopifnot(length(iw) == nrow(S$m3$summary.random$week), length(ib) == 1)

draws <- vapply(smp, function(s) {
  100 * plogis(s$latent[ib] + s$latent[iw])
}, numeric(length(iw)))

proj <- apply(draws, 2, function(v) as.numeric(isoreg(v)$yf))
stopifnot(all(apply(proj, 2, function(v) all(diff(v) >= -1e-9))))

dt <- min(d$VisitDate) + (S$m3$summary.random$week$ID - 1) * 7
seg <- function(a, b) {
  i <- which.min(abs(dt - as.Date(a))); j <- which.min(abs(dt - as.Date(b))); proj[j, ] - proj[i, ]
}
pre <- seg("2021-03-24", "2021-05-26"); win <- seg("2021-05-26", "2021-09-15")
pos <- seg("2021-09-15", "2021-10-20"); tot <- seg("2021-03-24", "2021-10-20")
arg <- dt[apply(proj, 2, function(v) which.max(diff(v)))]
tb  <- sort(table(arg), decreasing = TRUE)

mono <- list(
  dates = dt,
  fit   = apply(proj, 1, median),
  lo    = apply(proj, 1, quantile, 0.025),
  hi    = apply(proj, 1, quantile, 0.975),
  N     = N,
  seed  = SEED,
  threads = "1:1",
  frac_already = mean(apply(draws, 2, function(v) all(diff(v) >= -1e-9))),
  pre = c(mean(pre), quantile(pre, c(.025, .975))),
  win = c(mean(win), quantile(win, c(.025, .975))),
  pos = c(mean(pos), quantile(pos, c(.025, .975))),
  tot = c(mean(tot), quantile(tot, c(.025, .975))),
  p_win_gt_pre = mean(win > pre), p_win_gt_pos = mean(win > pos),
  argmode = as.Date(names(tb)[1]), argmode_p = as.numeric(tb[1]) / N,
  arg_in_peak = mean(arg >= as.Date("2021-06-16") & arg <= as.Date("2021-07-14"))
)
saveRDS(mono, "mono_posterior.rds")
cat(sprintf("\n  draws already monotone before projection: %.1f%%\n", 100*mono$frac_already))
cat(sprintf("  band width at the steepest week: %.1f points (was %.1f on the unconstrained effect)\n",
    max(mono$hi - mono$lo),
    max(100*plogis(S$m3$summary.fixed["(Intercept)","mean"] + S$m3$summary.random$week$`0.975quant`) -
        100*plogis(S$m3$summary.fixed["(Intercept)","mean"] + S$m3$summary.random$week$`0.025quant`))))
cat(sprintf("  curve runs %.1f%% to %.1f%%, monotone: %s\n", min(mono$fit), max(mono$fit),
            all(diff(mono$fit) >= -1e-9)))
