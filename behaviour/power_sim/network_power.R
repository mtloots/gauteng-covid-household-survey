# Power simulation for the network

suppressMessages(library(bnlearn))
set.seed(20260902)
d <- readRDS("../wash.rds"); k <- d[d$in_kap & !is.na(d$mask_observed) & !is.na(d$p_mask_yes), ]
sites <- c("Melusi", "Atteridgeville", "Hillbrow"); n_site <- as.integer(table(k$Site)[sites])
n_obs  <- c(14L, 22L, 16L)
items  <- c("p_wash","p_mask","p_dist","p_face","p_home","p_cough","p_shake","p_sick","p_isolate")
rate   <- sapply(items, function(v) mean(k[[paste0(v, "_yes")]], na.rm = TRUE))
mask_rate <- sapply(sites, function(s) mean(k$mask_observed[k$Site == s]))
target <- "p_home"
beta <- 1.5; tau <- 0.25
alpha_for <- function(p, beta, tau) {
  f <- function(a) mean(plogis(a + beta * qnorm(ppoints(2000)) + tau * rep(qnorm(ppoints(50)), each = 40))) - p
  uniroot(f, c(-10, 15))$root }
alpha <- sapply(rate, alpha_for, beta = beta, tau = tau)

gen <- function(D) {
  site <- rep(sites, n_site); n <- length(site)
  fw <- unlist(lapply(seq_along(sites), function(i) paste(sites[i], sample(rep(seq_len(n_obs[i]), length.out = n_site[i])))))
  u <- setNames(rnorm(length(unique(fw)), 0, tau), unique(fw))[fw]
  z <- rnorm(n)
  X <- sapply(items, function(j) {
    a <- alpha[[j]] + beta * z + u
    if (j == target && D > 0) {
      shift <- uniroot(function(s) mean(plogis(a[site == "Hillbrow"] + s)) - (rate[[j]] - D / 100), c(-10, 0))$root
      a[site == "Hillbrow"] <- a[site == "Hillbrow"] + shift }
    rbinom(n, 1, plogis(a)) })
  W <- data.frame(Site = factor(site, sites), MaskObserved = factor(ifelse(rbinom(n, 1, mask_rate[site]) == 1, "Yes", "No")),
                  as.data.frame(lapply(as.data.frame(X), function(x) factor(ifelse(x == 1, "Yes", "No"), levels = c("No", "Yes")))))
  list(W = W, fw = fw)
}
chisq_p <- function(W, j) suppressWarnings(chisq.test(table(W$Site, W[[j]]))$p.value)
fisher_p <- function(W, j) fisher.test(table(W$Site, W[[j]]))$p.value
dyn.load("omni_perm.so")
omni <- function(W, B = 999) {
  x <- sapply(items, function(j) as.integer(W[[j]] == "Yes")); g <- as.integer(W$Site) - 1L
  o <- .C("omni_perm", as.integer(nrow(W)), as.integer(length(items)), 3L, g, as.integer(x), as.integer(B), double(6))[[7]]
  c(sum = o[3], max = o[4]) }
bn_arc <- function(W, fw = NULL, R = 60) {
  bl <- data.frame(from = setdiff(names(W), "Site"), to = "Site")
  if (is.null(fw)) {
    bs <- boot.strength(W, R = R, algorithm = "hc", algorithm.args = list(blacklist = bl, score = "bic"))
  } else {
    cl <- split(seq_len(nrow(W)), fw); K <- length(cl)
    nets <- lapply(seq_len(R), function(r) { idx <- unlist(cl[sample(K, K, replace = TRUE)]); hc(W[idx, ], blacklist = bl, score = "bic") })
    bs <- custom.strength(nets, nodes = names(W)) }
  thr <- attr(bs, "threshold"); a <- bs[bs$from == "Site" & bs$to == target, ]
  c(ind = as.integer(a$strength >= thr), str = a$strength, thr = thr) }

run <- function(D, reps_fast = 300, reps_bn = 60) {
  fast <- t(replicate(reps_fast, { g <- gen(D); W <- g$W; o <- omni(W)
    c(chisq = chisq_p(W, target) < 0.05, fisher = fisher_p(W, target) < 0.05,
      bonf = fisher_p(W, target) < 0.05 / 9, omni_sum = o[["sum"]] < 0.05, omni_max = o[["max"]] < 0.05,
      omni_fu = o[["sum"]] < 0.05 && fisher_p(W, target) < 0.05) }))
  bn <- t(replicate(reps_bn, { g <- gen(D)
    c(bn_ind = bn_arc(g$W)[["ind"]], bn_clu = bn_arc(g$W, g$fw)[["ind"]],
      str_ind = bn_arc(g$W)[["str"]]) }))
  list(D = D, fast = colMeans(fast), bn = colMeans(bn[, 1:2]), str_mean = mean(bn[, "str_ind"]), n_fast = reps_fast, n_bn = reps_bn)
}
Ds <- c(0, 2.5, 5, 10); res <- list()
for (D in Ds) { t0 <- Sys.time(); res[[as.character(D)]] <- run(D)
  cat(sprintf("D = %4.1f  %s  |  BN %s  mean strength %.2f  [%.1f min]\n", D,
              paste(sprintf("%s %.2f", names(res[[as.character(D)]]$fast), res[[as.character(D)]]$fast), collapse = "  "),
              paste(sprintf("%s %.2f", names(res[[as.character(D)]]$bn), res[[as.character(D)]]$bn), collapse = "  "),
              res[[as.character(D)]]$str_mean, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  saveRDS(res, "network_power.rds") }
cat("done\n")
