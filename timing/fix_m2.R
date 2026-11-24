# Share of the gradient accounted for by calendar time

suppressMessages(library(INLA))
S <- readRDS("inla_time.rds")
stopifnot(!is.null(S$m2))

SEED <- 20260827L
set.seed(SEED)
s1 <- inla.posterior.sample(2000, S$m1, seed = SEED, num.threads = "1:1")
set.seed(SEED)
s3 <- inla.posterior.sample(2000, S$m3, seed = SEED, num.threads = "1:1")
g <- function(s, nm) sapply(s, function(z) z$latent[grep(paste0("^", nm), rownames(z$latent)), ])
b1 <- g(s1, "SiteHillbrow"); b3 <- g(s3, "SiteHillbrow")
sh <- 100*(1 - b3/b1)
cat(sprintf("share of the log-odds gap attributable to timing: %.0f%% (range %.0f to %.0f)\n",
            median(sh), quantile(sh, .025), quantile(sh, .975)))
saveRDS(list(share=sh), "share_timing.rds")
