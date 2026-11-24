# Power simulation for the network

suppressMessages(library(exactcond))
set.seed(20260902)
sites <- c("Melusi", "Atteridgeville", "Hillbrow"); n_site <- c(303L, 625L, 414L)
m <- 9L; target <- 5L; cut1 <- 1.1; cut2 <- 2.0; beta <- 1.0
gen <- function(D, which = target) {
  site <- rep(sites, n_site); n <- length(site); z <- rnorm(n)
  X <- sapply(seq_len(m), function(j) {
    lat <- 0.15 * j + beta * z + rnorm(n)
    if (j %in% which && D > 0) lat[site == "Hillbrow"] <- lat[site == "Hillbrow"] - D
    as.integer(lat > cut1) + as.integer(lat > cut2) })
  list(X = X, site = site)
}
one <- function(g, seed, B = 999) {
  pd <- ec_multi_test(g$X, g$site, stat = "dispersion", B = B, seed = seed)
  pp <- ec_multi_test(g$X, g$site, stat = "pearson", B = B, seed = seed)
  ks <- sapply(seq_len(m), function(j) suppressWarnings(kruskal.test(g$X[, j], factor(g$site))$p.value))
  c(kw_target = ks[target] < 0.05, kw_bonf = min(ks) < 0.05 / m,
    disp_sum = pd$sum$p.value < 0.05, disp_max = pd$max$p.value < 0.05,
    pear_sum = pp$sum$p.value < 0.05, pear_max = pp$max$p.value < 0.05,
    closed = pd$max$p.value < 0.05 && pd$items$p.value[target] < 0.05)
}
res <- list()
for (D in c(0, 0.15, 0.3, 0.45)) {
  t0 <- Sys.time()
  r <- colMeans(t(sapply(seq_len(300), function(i) one(gen(D), seed = i))))
  cat(sprintf("one item  D %.2f | %s [%.1f min]\n", D, paste(sprintf("%s %.2f", names(r), r), collapse = " "),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  res[[paste0("one", D)]] <- list(D = D, which = "one", r = r); saveRDS(res, "network_power3b.rds") }
for (D in c(0.08, 0.15)) {
  t0 <- Sys.time()
  r <- colMeans(t(sapply(seq_len(300), function(i) one(gen(D, seq_len(m)), seed = i))))
  cat(sprintf("all nine  D %.2f | %s [%.1f min]\n", D, paste(sprintf("%s %.2f", names(r), r), collapse = " "),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  res[[paste0("all", D)]] <- list(D = D, which = "all", r = r); saveRDS(res, "network_power3b.rds") }
cat("done\n")
