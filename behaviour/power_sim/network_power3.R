# Power simulation for the network

suppressMessages(library(exactcond))
set.seed(20260902)
sites <- c("Melusi", "Atteridgeville", "Hillbrow"); n_site <- c(303L, 625L, 414L)
n_obs <- c(14L, 22L, 16L); m <- 9L; target <- 5L
cut1 <- 1.1; cut2 <- 2.0
beta <- 1.0; tau <- 0.25

gen <- function(D, tau = 0.25, which = target) {
  site <- rep(sites, n_site); n <- length(site)
  fw <- unlist(lapply(seq_along(sites), function(i)
    paste(sites[i], sample(rep(seq_len(n_obs[i]), length.out = n_site[i])))))
  u <- setNames(rnorm(length(unique(fw)), 0, tau), unique(fw))[fw]
  z <- rnorm(n)
  X <- sapply(seq_len(m), function(j) {
    lat <- 0.15 * j + beta * z + u + rnorm(n)
    if (j %in% which && D > 0) lat[site == "Hillbrow"] <- lat[site == "Hillbrow"] - D
    as.integer(lat > cut1) + as.integer(lat > cut2) })
  list(X = X, site = site, fw = fw)
}
kw <- function(X, site, j) suppressWarnings(kruskal.test(X[, j], factor(site))$p.value)
one <- function(g, seed, B = 999) {
  pr <- ec_multi_test(g$X, g$site, stat = "dispersion", B = B, seed = seed)
  pp <- ec_multi_test(g$X, g$site, stat = "pearson", B = B, seed = seed)
  pc <- ec_multi_test(g$X, g$site, cluster = g$fw, stat = "dispersion", B = B, seed = seed)
  ks <- sapply(seq_len(m), function(j) kw(g$X, g$site, j))
  c(kw_target = ks[target] < 0.05, kw_bonf = min(ks) < 0.05 / m,
    disp_sum = pr$sum$p.value < 0.05, disp_max = pr$max$p.value < 0.05,
    pear_sum = pp$sum$p.value < 0.05, pear_max = pp$max$p.value < 0.05,
    clus_sum = pc$sum$p.value < 0.05, clus_max = pc$max$p.value < 0.05,
    closed = pc$max$p.value < 0.05 && pc$items$p.value[target] < 0.05)
}
run <- function(label, D, tau, which, reps = 300) {
  t0 <- Sys.time()
  r <- colMeans(t(sapply(seq_len(reps), function(i) one(gen(D, tau, which), seed = i))))
  cat(sprintf("%-14s D %.2f tau %.2f | %s [%.1f min]\n", label, D, tau,
              paste(sprintf("%s %.2f", names(r), r), collapse = " "),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  list(label = label, D = D, tau = tau, which = which, r = r, reps = reps)
}
res <- list()
for (D in c(0, 0.2, 0.4)) { res[[paste0("one", D)]] <- run("one item", D, 0.25, target); saveRDS(res, "network_power3.rds") }
for (D in c(0.1, 0.2))    { res[[paste0("all", D)]] <- run("all nine", D, 0.25, seq_len(m)); saveRDS(res, "network_power3.rds") }
res[["clus"]] <- run("no effect", 0, 1.2, target); saveRDS(res, "network_power3.rds")
cat("done\n")
