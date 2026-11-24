# Null-model fit for the time models

suppressMessages(library(INLA))
S <- readRDS("inla_time.rds")
if (is.null(S$m0)) {
  S$m0 <- inla(Positive ~ 1, family="binomial", Ntrials=1, data=S$d,
               control.compute=list(dic=TRUE, waic=TRUE))
  saveRDS(S, "inla_time.rds")
}
cat("intercept-only DIC:", sprintf("%.1f", S$m0$dic$dic),
    " WAIC:", sprintf("%.1f", S$m0$waic$waic), "\n")
