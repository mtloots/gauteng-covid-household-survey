# Power simulation for the network

suppressMessages({library(bnlearn); library(exactcond)})
set.seed(20260902)
d <- readRDS("../wash.rds"); k <- d[d$in_kap & !is.na(d$mask_observed) & !is.na(d$p_mask_yes), ]
sites <- c("Melusi", "Atteridgeville", "Hillbrow"); n_site <- as.integer(table(k$Site)[sites])
n_obs  <- c(14L, 22L, 16L)
items  <- c("p_wash","p_mask","p_dist","p_face","p_home","p_cough","p_shake","p_sick","p_isolate")
rate   <- sapply(items, function(v) mean(k[[paste0(v, "_yes")]], na.rm = TRUE))
mask_rate <- sapply(sites, function(s) mean(k$mask_observed[k$Site == s]))
target <- "p_home"; beta <- 1.5
alpha_for <- function(p, beta, tau) {
  f <- function(a) mean(plogis(a + beta * qnorm(ppoints(2000)) + tau * rep(qnorm(ppoints(50)), each = 40))) - p
  uniroot(f, c(-10, 15))$root }

gen <- function(D, tau = 0.25, which = target) {
  alpha <- sapply(rate, alpha_for, beta = beta, tau = tau)
  site <- rep(sites, n_site); n <- length(site)
  fw <- unlist(lapply(seq_along(sites), function(i) paste(sites[i], sample(rep(seq_len(n_obs[i]), length.out = n_site[i])))))
  u <- setNames(rnorm(length(unique(fw)), 0, tau), unique(fw))[fw]
  z <- rnorm(n)
  X <- sapply(items, function(j) {
    a <- alpha[[j]] + beta * z + u
    if (j %in% which && D > 0) {
      shift <- uniroot(function(s) mean(plogis(a[site == "Hillbrow"] + s)) - (rate[[j]] - D / 100), c(-10, 0))$root
      a[site == "Hillbrow"] <- a[site == "Hillbrow"] + shift }
    rbinom(n, 1, plogis(a)) })
  W <- data.frame(Site = factor(site, sites), MaskObserved = factor(ifelse(rbinom(n, 1, mask_rate[site]) == 1, "Yes", "No")),
                  as.data.frame(lapply(as.data.frame(X), function(x) factor(ifelse(x == 1, "Yes", "No"), levels = c("No", "Yes")))))
  list(W = W, X = X, site = site, fw = fw)
}
fisher_p <- function(W, j) fisher.test(table(W$Site, W[[j]]))$p.value
bn_any <- function(W, R = 60) {
  bl <- data.frame(from = setdiff(names(W), "Site"), to = "Site")
  bs <- boot.strength(W, R = R, algorithm = "hc", algorithm.args = list(blacklist = bl, score = "bic"))
  thr <- attr(bs, "threshold"); a <- bs[bs$from == "Site" & bs$to %in% items, ]
  c(any = as.integer(any(a$strength >= thr)), target = as.integer(a$strength[a$to == target] >= thr)) }
tests <- function(g, seed, B = 999) {
  X <- g$X; s <- g$site; fw <- g$fw
  pr <- ec_multi_test(X, s, stat = "pearson", B = B, seed = seed)
  pc <- ec_multi_test(X, s, cluster = fw, stat = "pearson", B = B, seed = seed)
  pd <- ec_multi_test(X, s, cluster = fw, stat = "dispersion", B = B, seed = seed)
  fb <- min(sapply(items, function(j) fisher_p(g$W, j)))
  c(fisher_target = fisher_p(g$W, target) < 0.05, bonf_any = fb < 0.05 / 9,
    resp_sum = pr$sum$p.value < 0.05, resp_max = pr$max$p.value < 0.05,
    clus_sum = pc$sum$p.value < 0.05, clus_max = pc$max$p.value < 0.05,
    clus_disp_sum = pd$sum$p.value < 0.05, clus_disp_max = pd$max$p.value < 0.05,
    closed_target = pc$max$p.value < 0.05 && pc$items$p.value[items == target] < 0.05)
}
run <- function(label, D, tau, which, reps = 300, reps_bn = 0) {
  t0 <- Sys.time()
  fast <- t(sapply(seq_len(reps), function(i) tests(gen(D, tau, which), seed = i)))
  bn <- if (reps_bn > 0) t(sapply(seq_len(reps_bn), function(i) bn_any(gen(D, tau, which)$W))) else NULL
  r <- list(label = label, D = D, tau = tau, which = which, fast = colMeans(fast),
            bn = if (!is.null(bn)) colMeans(bn) else NULL, reps = reps, reps_bn = reps_bn)
  cat(sprintf("%-12s D %4.1f tau %.2f | %s | BN %s [%.1f min]\n", label, D, tau,
              paste(sprintf("%s %.2f", names(r$fast), r$fast), collapse = " "),
              if (is.null(bn)) "-" else paste(sprintf("%s %.2f", names(r$bn), r$bn), collapse = " "),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  r
}
res <- list()
for (D in c(0, 2.5, 5))  { res[[paste0("A", D)]] <- run("A one item", D, 0.25, target); saveRDS(res, "network_power2.rds") }
for (D in c(1, 2, 3))    { res[[paste0("B", D)]] <- run("B all nine", D, 0.25, items, reps_bn = 60); saveRDS(res, "network_power2.rds") }
for (tau in c(0.9, 1.5)) { res[[paste0("C", tau)]] <- run("C no effect", 0, tau, target); saveRDS(res, "network_power2.rds") }
cat("done\n")
