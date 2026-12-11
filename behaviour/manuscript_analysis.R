# Analyses computed in the manuscript

knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE, cache = FALSE)
options(tinytex.clean = FALSE)
d <- readRDS("wash.rds")
minor_i <- which(!is.na(d$age_filled) & d$age_filled < 18); n_minor <- length(minor_i); n_minor_k <- sum(d$in_kap[minor_i])
if (n_minor) d <- d[-minor_i, ]
d$dw <- trimws(as.character(d$DwellingID))
k <- d[d$in_kap, ]
b <- k[!is.na(k$mask_observed) & !is.na(k$p_mask_yes), ]
pc  <- function(x) sprintf("%.1f", 100 * mean(x, na.rm = TRUE))
bys <- function(v, dat = k) sapply(levels(d$Site), function(s) pc(dat[[v]][dat$Site == s]))
n_kap <- nrow(k); n_obs <- sum(!is.na(d$mask_observed)); n_both <- nrow(b)
sl <- levels(d$Site)

suppressMessages(library(openxlsx))
od <- read.xlsx("covid_odb_frozen_2026-09-04.xlsx", 1, startRow = 4)
if (n_minor) od <- od[-which(!is.na(od$Repeat.Instrument) & od$Repeat.Instrument == "Individual Survey")[minor_i], ]
n_records <- nrow(d)
ind_o  <- !is.na(od$Repeat.Instrument) & od$Repeat.Instrument == "Individual Survey"
cons_a <- trimws(as.character(od[["1..Consent.obtained.from.Adult?"]]))
cons_o <- ifelse(ind_o, cons_a, NA_character_)
mask_o <- trimws(as.character(od[["3..Is.respondent.wearing.a.face.mask?"]]))
batt_o <- !is.na(od[["44c..Wearing.a.face.mask.or.scarf.when.outside"]])
n_agree   <- sum(cons_o == "Agree",          na.rm = TRUE)
n_decline <- sum(cons_o == "Decline",        na.rm = TRUE)
n_na      <- sum(cons_o == "Not applicable", na.rm = TRUE)
n_blank   <- n_records - n_agree - n_decline - n_na
stopifnot(sum(ind_o) == n_records,
          all(which(!is.na(cons_a) & cons_a != "") %in% which(ind_o)),
          sum(cons_a %in% c("Agree", "Decline", "Not applicable")) <= n_records,
          n_agree + n_decline + n_na + n_blank == n_records,
          all(b$consent == "Agree"),
          sum(cons_o == "Decline" & (!is.na(mask_o) & mask_o != ""), na.rm = TRUE) == 0,
          sum(cons_o == "Decline" & batt_o, na.rm = TRUE) == 0,
          sum(!is.na(mask_o) & mask_o != "") == n_obs)

inst <- local({
  its  <- grep("^44[a-i]\\.", names(od), value = TRUE)
  batt <- rowSums(!is.na(od[its])) > 0
  mh   <- !is.na(od[[grep("^58a", names(od), value = TRUE)[1]]]) |
          !is.na(od[[grep("^58b", names(od), value = TRUE)[1]]])
  dwi  <- trimws(as.character(od[[grep("Dwelling.ID", names(od))[1]]]))
  st   <- c("1" = "Hillbrow", "2" = "Atteridgeville", "3" = "Melusi")[substr(dwi, 1, 1)]
  pop <- function(rows, cc) { v <- trimws(as.character(od[rows, cc]))
    nz <- v[!is.na(v) & v != ""]
    if (length(nz) && all(nz %in% c("Checked", "Unchecked"))) mean(!is.na(v) & v == "Checked")
    else mean(!is.na(v) & v != "") }
  f_l  <- sapply(names(od), function(cc) pop(ind_o & !batt, cc))
  f_b  <- sapply(names(od), function(cc) pop(ind_o &  batt, cc))
  q21  <- grep("^21\\.", names(od), value = TRUE)
  ck21 <- function(rows) sum(apply(od[rows, q21, drop = FALSE], 1,
                                   function(r) any(trimws(as.character(r)) == "Checked", na.rm = TRUE)))
  old_sh <- names(od)[sapply(names(od), function(cc) mean(!is.na(od[ind_o & !batt, cc]))) > 0.5]
  is_cb  <- sapply(old_sh, function(cc) { v <- trimws(as.character(od[ind_o, cc]))
    nz <- v[!is.na(v) & v != ""]; length(nz) && all(nz %in% c("Checked", "Unchecked")) })
  list(n_long = sum(batt), n_mh = sum(mh), n_short = sum(ind_o & !batt),
       by_site = table(st[batt]), mh_by_site = table(st[mh]),
       n_disagree = sum(batt != mh),
       n_long_only = sum(f_b > 0.5 & f_l < 0.05), n_shared = sum(f_l > 0.5),
       n_cb = sum(is_cb), n_cb_long = sum(f_l[old_sh[is_cb]] <= 0.5), n_q21 = length(q21),
       q21_long = ck21(ind_o & batt), q21_short = ck21(ind_o & !batt),
       obs_on_long = mean(!is.na(mask_o[batt]) & mask_o[batt] != ""),
       obs_on_short = mean(!is.na(mask_o[ind_o & !batt]) & mask_o[ind_o & !batt] != "")) })
stopifnot(inst$n_long == n_kap, inst$n_mh == n_kap,
          inst$by_site[["Melusi"]] == 302L, inst$by_site[["Atteridgeville"]] == 628L,
          inst$by_site[["Hillbrow"]] == 412L,
          identical(as.vector(inst$by_site), as.vector(inst$mh_by_site)),
          inst$n_disagree == 2L,
          inst$n_short == n_records - n_kap,
          inst$n_long_only > 100L, inst$n_shared == 51L,
          inst$n_cb == 19L, inst$n_cb_long == 18L, inst$n_q21 == 13L,
          inst$q21_short < 5L, inst$q21_long > 1300L,
          inst$obs_on_long > 0.99, inst$obs_on_short > 0.9)

items <- local({
  nm  <- grep("^44[a-i]\\.", names(od), value = TRUE)
  lab <- gsub("\\.", " ", sub("^44[a-i]\\.\\.", "", nm))
  approved <- c("Avoiding touching your eyes, nose, and mouth with unwashed hands",
                "Avoiding contact with someone who is sick",
                "Wearing a face mask or scarf when outside", "Maintaining social distance",
                "Staying at home unless I need food or medicine",
                "Washing my hands with soap and water",
                "Covering my cough or sneeze with a tissue and immediately throwing away the tissue",
                "Not shake hands with people", "Staying at home alone for 2 weeks if I get sick")
  low <- paste0(tolower(substr(lab, 1, 1)), substr(lab, 2, nchar(lab)))
  list(lab = lab, low = low, n = length(lab),
       n_I    = sum(grepl("\\bI\\b", lab)),
       n_your = sum(grepl("\\byour\\b", tolower(lab))),
       n_none = sum(!grepl("\\bI\\b", lab) & !grepl("\\byour\\b", tolower(lab))),
       mask = low[[3]], home = low[[5]], isolate = low[[9]], wash = low[[6]],
       n_amend = sum(approved != lab), which_amend = which(approved != lab))
})
stopifnot(items$n == 9, items$n_I + items$n_your + items$n_none == 9,
          grepl("mask", items$mask), items$n_amend == 3L,
          identical(as.integer(items$which_amend), c(6L, 7L, 9L)),
          grepl("your hands", items$wash), grepl("10 days", items$isolate))

n_obs_hh      <- length(unique(na.omit(d$dw[!is.na(d$mask_observed)])))
n_obs_undated <- sum(!is.na(d$mask_observed) & is.na(d$VisitDate))

dk <- local({
  its <- grep("^44[a-i]\\.", names(od), value = TRUE)
  n <- sapply(its, function(x) sum(trimws(as.character(od[[x]])) == "Don't Know", na.rm = TRUE))
  lab <- c("not touching the face", "avoiding the sick", "wearing a mask", "distancing",
           "staying at home", "washing hands", "covering a cough", "not shaking hands", "isolating")
  list(n = n, max = max(n), which = lab[which.max(n)], mask = n[[3]], wash = n[[6]])
})

library(exactcond)
Bex <- 200000L
p_obs  <- fisher.test(table(b$Site, b$mask_observed))$p.value
p_self <- fisher.test(table(b$Site, b$p_mask_yes))$p.value

obs_all   <- sapply(sl, function(s) pc(d$mask_observed[d$Site %in% s]))
n_obs_all <- sapply(sl, function(s) sum(!is.na(d$mask_observed) & d$Site %in% s))
gap_all   <- sapply(sl, function(s) sprintf("%.1f", 100 * (mean(b$p_mask_yes[b$Site == s]) -
                                                        mean(d$mask_observed[d$Site %in% s], na.rm = TRUE))))

wilson_ci <- function(x, n, z = 1.959964) {
  ph <- x / n; den <- 1 + z^2 / n
  c(((ph + z^2/(2*n)) - z*sqrt(ph*(1-ph)/n + z^2/(4*n^2))) / den,
    ((ph + z^2/(2*n)) + z*sqrt(ph*(1-ph)/n + z^2/(4*n^2))) / den)
}
newcombe_ci <- function(x1, n1, x2, n2) {
  p1 <- x1/n1; p2 <- x2/n2; a <- wilson_ci(x1, n1); bb <- wilson_ci(x2, n2)
  c((p1-p2) - sqrt((p1-a[1])^2 + (bb[2]-p2)^2),
    (p1-p2) + sqrt((a[2]-p1)^2 + (p2-bb[1])^2))
}

pair <- do.call(rbind, lapply(list(c(1,2), c(1,3), c(2,3)), function(ij) {
  x1 <- sum(b$p_mask_yes[b$Site == sl[ij[1]]]); n1 <- sum(b$Site == sl[ij[1]])
  x2 <- sum(b$p_mask_yes[b$Site == sl[ij[2]]]); n2 <- sum(b$Site == sl[ij[2]])
  p1 <- x1 / n1; p2 <- x2 / n2
  ci <- newcombe_ci(x1, n1, x2, n2)
  data.frame(a = sl[ij[1]], bb = sl[ij[2]], diff = 100 * (p1 - p2),
             lo = 100 * ci[1], hi = 100 * ci[2]) }))
self_max  <- max(abs(pair$diff))
self_bound <- max(abs(c(pair$lo, pair$hi)))

b$disc <- as.integer(b$p_mask_yes) - as.integer(b$mask_observed)
dtab <- table(b$Site, factor(b$disc, levels = c(-1, 0, 1)))
ex <- ec_rc_test(dtab, stat = "dispersion", v = c(-1, 0, 1), B = Bex, seed = 4207)
gaps <- ex$row_means

crse <- function(f, cl) {
  X <- model.matrix(f); e <- resid(f); G <- length(unique(cl))
  Xu <- rowsum(X * e, cl); B <- solve(crossprod(X))
  sqrt(diag(B %*% crossprod(Xu) %*% B * G / (G - 1))) }
b$clus <- paste(b$Site, b$Observer)
icc <- function(y, g) { g <- factor(g); a <- anova(lm(y ~ g)); msb <- a[1, 3]; msw <- a[2, 3]
  k <- nlevels(g); n0 <- (length(y) - sum(table(g)^2) / length(y)) / (k - 1)
  (msb - msw) / (msb + (n0 - 1) * msw) }
clus_tab <- local({
  out <- do.call(rbind, lapply(sl, function(s) {
    ss <- b[b$Site == s, ]; m <- mean(ss$disc)
    cm <- tapply(ss$disc - m, ss$clus, sum); K <- length(cm)
    r <- ss[!is.na(ss$Region), ]
    fw_rate <- 100 * tapply(as.numeric(ss$mask_observed), ss$clus, mean)
    data.frame(site = s, mean = m, n = nrow(ss), observers = K,
               se_naive = sd(ss$disc) / sqrt(nrow(ss)),
               se_clus  = sqrt(sum(cm^2)) / nrow(ss) * sqrt(K / (K - 1)),
               icc_obs  = icc(ss$disc, ss$clus),
               icc_item_obs = icc(as.numeric(ss$mask_observed), ss$clus),
               icc_item_rep = icc(as.numeric(ss$p_mask_yes), ss$clus),
               fw_lo = min(fw_rate), fw_hi = max(fw_rate),
               icc_reg  = if (nrow(r) > 30) icc(r$disc, r$Region) else NA,
               icc_fw_same = if (nrow(r) > 30) icc(r$disc, r$clus) else NA,
               recorded = nrow(r))
  }))
  out$deff <- (out$se_clus / out$se_naive)^2
  out
})
icc_txt <- sprintf("%.2f, %.2f and %.2f", clus_tab$icc_obs[1], clus_tab$icc_obs[2], clus_tab$icc_obs[3])
deff_txt <- sprintf("%.0f, %.0f and %.0f", clus_tab$deff[1], clus_tab$deff[2], clus_tab$deff[3])
obs_per_site <- sprintf("%d, %d and %d", clus_tab$observers[1], clus_tab$observers[2], clus_tab$observers[3])
team_n <- tapply(d$Observer, d$Site, function(x) length(unique(na.omit(x))))
team_per_site <- sprintf("%d, %d and %d", team_n[["Melusi"]], team_n[["Atteridgeville"]], team_n[["Hillbrow"]])
team_multi <- sum(rowSums(table(d$Observer, d$Site) > 0) > 1)
stopifnot(length(team_n) == 3L, all(team_n >= clus_tab$observers))
icc3 <- function(x) sprintf("%.2f, %.2f and %.2f", pmax(0, x[1]), pmax(0, x[2]), pmax(0, x[3]))
icc_item_obs_txt <- icc3(clus_tab$icc_item_obs); icc_item_rep_txt <- icc3(clus_tab$icc_item_rep)
fw_wide <- which.max(clus_tab$fw_hi - clus_tab$fw_lo)
fw_range_txt <- sprintf("%.0f to %.0f", clus_tab$fw_lo[fw_wide], clus_tab$fw_hi[fw_wide])
fw_wide_name <- c("informal settlement", "township", "high-rise district")[fw_wide]

pt_ci <- function(f, se, k, G) { est <- coef(f)[[k]]; s <- se[[k]]; q <- qt(0.975, G - 1)
  list(est = 100 * est, lo = 100 * (est - q * s), hi = 100 * (est + q * s),
       p = 2 * pt(-abs(est / s), G - 1), G = G,
       txt = sprintf("%.1f (95%% CI %.1f to %.1f)", 100 * est, 100 * (est - q * s), 100 * (est + q * s))) }
two_site <- function(ref, other, y = "disc", dat = b) {
  z <- dat[dat$Site %in% c(ref, other), ]; z$S <- relevel(factor(z$Site), ref)
  g <- lm(as.formula(paste(y, "~ S")), z)
  pt_ci(g, crse(g, z$clus), paste0("S", other), length(unique(z$clus))) }
b$SiteA <- relevel(b$Site, "Atteridgeville")
clus_pair <- list(AH = two_site("Atteridgeville", "Hillbrow"),
                  AM = two_site("Atteridgeville", "Melusi"),
                  MH = two_site("Melusi", "Hillbrow"),
                  obs_AH = two_site("Atteridgeville", "Hillbrow", "as.numeric(mask_observed)"),
                  obs_AM = two_site("Atteridgeville", "Melusi",   "as.numeric(mask_observed)"))
perm_AH <- local({
  z <- b[b$Site %in% c("Atteridgeville", "Hillbrow"), ]; cs <- unique(z$clus)
  lab <- sapply(cs, function(cc) as.character(z$Site[z$clus == cc][1]))
  csum <- tapply(z$disc, z$clus, sum)[cs]; cn <- as.numeric(table(z$clus)[cs])
  stat <- function(l) { h <- l == "Hillbrow"; sum(csum[h]) / sum(cn[h]) - sum(csum[!h]) / sum(cn[!h]) }
  obs <- stat(lab); Bp <- 20000L; set.seed(4209)
  pm <- replicate(Bp, stat(sample(lab)))
  list(p = (sum(abs(pm) >= abs(obs)) + 1) / (Bp + 1), B = Bp, G = length(cs))
})
age_fit <- local({
  z <- b[b$Site %in% c("Atteridgeville", "Hillbrow") & !is.na(b$age_filled), ]
  z$S <- relevel(factor(z$Site), "Atteridgeville")
  z$ab <- cut(z$age_filled, c(-Inf, 30, 40, 50, 60, Inf), right = FALSE)
  G <- length(unique(z$clus))
  f0 <- lm(disc ~ S, z); f1 <- lm(disc ~ S + ab, z); f2 <- lm(disc ~ S + age_filled, z)
  zm <- b[!is.na(b$age_filled) & !is.na(b$VisitDate), ]
  zm$ab <- cut(zm$age_filled, c(-Inf, 30, 40, 50, 60, Inf), right = FALSE); zm$mon <- factor(format(zm$VisitDate, "%m"))
  Gm <- length(unique(zm$clus)); fm <- lm(disc ~ SiteA + ab + mon, zm)
  list(n = nrow(z), G = G, mon = pt_ci(fm, crse(fm, zm$clus), "SiteAHillbrow", Gm), n_mon = nrow(zm), G_mon = Gm,
       un = pt_ci(f0, crse(f0, z$clus), "SHillbrow", G),
       band = pt_ci(f1, crse(f1, z$clus), "SHillbrow", G), lin = pt_ci(f2, crse(f2, z$clus), "SHillbrow", G),
       mean = tapply(b$age_filled, b$Site, mean, na.rm = TRUE),
       n_age_b = sum(!is.na(b$age_filled)), n_age_h = sum(!is.na(b$age_filled[b$Site == "Hillbrow"])),
       n_age_k = sum(!is.na(k$age_filled)),
       by_set_b = tapply(!is.na(b$age_filled), b$Site, sum),
       n_minor_b = sum(b$age_filled < 18, na.rm = TRUE), n_minor_o = sum(d$age_filled < 18 & !is.na(d$mask_observed), na.rm = TRUE))
})
age_others <- sprintf("%.0f", sort(age_fit$mean[c("Melusi", "Hillbrow")]))
stopifnot(identical(as.integer(age_fit$by_set_b), c(297L, 617L, 411L)), age_fit$n_age_k == 1327,
          age_fit$n == 1028, sprintf("%.1f", age_fit$band$est) == "18.7",
          sprintf("%.1f", age_fit$band$lo) == "2.9", sprintf("%.1f", age_fit$band$hi) == "34.5",
          sprintf("%.1f", age_fit$un$est) == "20.9", sprintf("%.1f", age_fit$un$lo) == "4.8")
rep_deff <- sapply(sl, function(s) { ss <- b[b$Site == s, ]; y <- as.numeric(ss$p_mask_yes)
  m <- mean(y); cm <- tapply(y - m, ss$clus, sum); K <- length(cm)
  max(1, (sqrt(sum(cm^2)) / nrow(ss) * sqrt(K / (K - 1)) / sqrt(m * (1 - m) / nrow(ss)))^2) })
rep_deff_max <- sprintf("%.1f", max(rep_deff))
self_bound_cl <- max(abs(unlist(lapply(list(c(1,2), c(1,3), c(2,3)), function(ij) {
  s1 <- sl[ij[1]]; s2 <- sl[ij[2]]
  n1 <- sum(b$Site == s1) / rep_deff[[s1]]; x1 <- sum(b$p_mask_yes[b$Site == s1]) / rep_deff[[s1]]
  n2 <- sum(b$Site == s2) / rep_deff[[s2]]; x2 <- sum(b$p_mask_yes[b$Site == s2]) / rep_deff[[s2]]
  100 * newcombe_ci(x1, n1, x2, n2) }))))

timing <- local({
  bb <- b[!is.na(b$VisitDate), ]
  bb$days <- as.numeric(bb$VisitDate - min(bb$VisitDate))
  bb$mon  <- factor(format(bb$VisitDate, "%m")); bb$per <- ifelse(bb$VisitDate < as.Date("2021-07-01"), "MarJun", "JulOct")
  G <- length(unique(bb$clus))
  f1 <- lm(disc ~ SiteA + days, bb); s1 <- crse(f1, bb$clus)
  f2 <- lm(disc ~ SiteA + mon, bb);  s2 <- crse(f2, bb$clus)
  mm <- function(s, m) 100 * mean(bb$mask_observed[bb$Site == s & bb$mon == m])
  gm <- function(s, m) 100 * mean(bb$disc[bb$Site == s & bb$mon == m])
  per_tab <- round(100 * tapply(bb$disc, list(bb$Site, bb$per), mean))
  per_n   <- table(bb$Site, bb$per)
  mel <- bb[bb$Site == "Melusi", ]; att <- bb[bb$Site == "Atteridgeville", ]
  list(n = nrow(bb), G = G,
       AH_lin = pt_ci(f1, s1, "SiteAHillbrow", G), AH_mon = pt_ci(f2, s2, "SiteAHillbrow", G),
       AM_lin = pt_ci(f1, s1, "SiteAMelusi", G),   AM_mon = pt_ci(f2, s2, "SiteAMelusi", G),
       mel_apr = mm("Melusi", "04"), mel_aug = mm("Melusi", "08"),
       mel_n_apr = sum(bb$Site == "Melusi" & bb$mon == "04"), mel_n_aug = sum(bb$Site == "Melusi" & bb$mon == "08"),
       rep_mel_apr = 100 * mean(bb$p_mask_yes[bb$Site == "Melusi" & bb$mon == "04"]),
       rep_mel_aug = 100 * mean(bb$p_mask_yes[bb$Site == "Melusi" & bb$mon == "08"]),
       jun = sprintf("%.0f, %.0f and %.0f", gm("Melusi", "06"), gm("Atteridgeville", "06"), gm("Hillbrow", "06")),
       aug = sprintf("%.0f, %.0f and %.0f", gm("Melusi", "08"), gm("Atteridgeville", "08"), gm("Hillbrow", "08")),
       per_tab = per_tab, per_n = per_n,
       overlap_tsh = sum(bb$Site != "Hillbrow" & bb$per == "JulOct"),
       overlap_hil = sum(bb$Site == "Hillbrow" & bb$per == "MarJun"),
       july = sum(bb$mon == "07"), oct_hil = sum(bb$Site == "Hillbrow" & bb$mon == "10"),
       oct_other = sum(bb$Site != "Hillbrow" & bb$mon == "10"),
       n_hil = sum(bb$Site == "Hillbrow"),
       mel_fw_month_p = anova(lm(disc ~ factor(Observer) + mon, mel))[2, 5],
       mel_rep_mon = range(100 * tapply(mel$p_mask_yes, droplevels(mel$mon), mean)),
       att_rep_aug = 100 * mean(bb$p_mask_yes[bb$Site == "Atteridgeville" & bb$mon == "08"]),
       att_gap_month_p = anova(lm(disc ~ factor(Observer) + mon, att))[2, 5],
       att_obs_month_p = anova(lm(as.numeric(mask_observed) ~ factor(Observer) + mon, att))[2, 5])
})
G_range <- range(c(clus_pair$AH$G, clus_pair$AM$G, clus_pair$MH$G, timing$G))

omni <- local({
  cs   <- unique(b$clus)
  lab  <- sapply(cs, function(cc) as.character(b$Site[b$clus == cc][1]))
  csum <- tapply(b$disc, b$clus, sum)[cs]
  cn   <- as.numeric(table(b$clus)[cs])
  grand <- sum(csum) / sum(cn)
  disp <- function(l) { m <- tapply(csum, l, sum) / tapply(cn, l, sum)
    sum(tapply(cn, l, sum) * (m - grand)^2) }
  rng  <- function(l) { m <- tapply(csum, l, sum) / tapply(cn, l, sum); diff(range(m)) }
  obs_d <- disp(lab); obs_r <- rng(lab)
  Bo <- 200000L; seed <- 4207L
  set.seed(seed)
  hd <- 0L; hr <- 0L
  for (i in seq_len(Bo)) { l <- sample(lab)
    if (disp(l) >= obs_d) hd <- hd + 1L
    if (rng(l)  >= obs_r) hr <- hr + 1L }
  p_disp <- (hd + 1) / (Bo + 1); p_rng <- (hr + 1) / (Bo + 1)
  m  <- tapply(b$disc, b$Site, mean)
  v2 <- sapply(sl, function(s) { ss <- b$Site == s
    cm <- tapply(b$disc[ss] - m[[s]], b$clus[ss], sum); K <- length(cm)
    sum(cm^2) / sum(ss)^2 * K / (K - 1) })
  C <- rbind(c(1, -1, 0), c(0, 1, -1)); dm <- C %*% m[sl]; V <- C %*% diag(v2) %*% t(C)
  W <- as.numeric(t(dm) %*% solve(V) %*% dm); G <- length(cs)
  list(B = Bo, seed = seed, G = G, stat = obs_d, range = 100 * obs_r,
       p_disp = p_disp, p_rng = p_rng, W = W,
       se_disp = sqrt(p_disp * (1 - p_disp) / Bo), se_rng = sqrt(p_rng * (1 - p_rng) / Bo),
       p_chi = pchisq(W, 2, lower.tail = FALSE), p_F = pf(W / 2, 2, G - 2, lower.tail = FALSE)) })
stopifnot(abs(omni$stat - ex$statistic) < 1e-8, omni$G == timing$G)

obs_perm <- local({
  y  <- as.numeric(b$mask_observed)
  cs <- unique(b$clus)
  lab  <- sapply(cs, function(cc) as.character(b$Site[b$clus == cc][1]))
  csum <- tapply(y, b$clus, sum)[cs]; cn <- as.numeric(table(b$clus)[cs])
  grand <- sum(csum) / sum(cn)
  disp <- function(l) { m <- tapply(csum, l, sum) / tapply(cn, l, sum)
    sum(tapply(cn, l, sum) * (m - grand)^2) }
  obs <- disp(lab); B <- 200000L; seed <- 4211L
  set.seed(seed); h <- 0L
  for (i in seq_len(B)) if (disp(sample(lab)) >= obs) h <- h + 1L
  p <- (h + 1) / (B + 1)
  m  <- tapply(y, b$Site, mean)
  v2 <- sapply(sl, function(s) { ss <- b$Site == s
    cm <- tapply(y[ss] - m[[s]], b$clus[ss], sum); K <- length(cm)
    sum(cm^2) / sum(ss)^2 * K / (K - 1) })
  C <- rbind(c(1, -1, 0), c(0, 1, -1)); dm <- C %*% m[sl]; V <- C %*% diag(v2) %*% t(C)
  W <- as.numeric(t(dm) %*% solve(V) %*% dm); G <- length(cs)
  list(B = B, seed = seed, p = p, se = sqrt(p * (1 - p) / B), W = W,
       p_chi = pchisq(W, 2, lower.tail = FALSE),
       p_F = pf(W / 2, 2, G - 2, lower.tail = FALSE)) })

refus <- readRDS("refusals_frozen_2026-09-04.rds")
refus$dw <- trimws(as.character(refus$DwellingID))
stopifnot(sum(refus$outcome == "Participated") -
            length(unique(refus$dw[refus$outcome == "Participated"])) == 1,
          length(unique(refus$dw[duplicated(refus$dw)])) == 1)
partic <- local({
  t <- table(refus$Site, refus$outcome)[c("Melusi", "Atteridgeville", "Hillbrow"), ]
  data.frame(site = rownames(t), approached = rowSums(t), participated = t[, "Participated"],
             refused = t[, "Refused"], not_converted = t[, "Not converted"],
             rate = round(100 * t[, "Participated"] / rowSums(t)))
})
stream <- local({
  h <- refus[refus$Site == "Hillbrow", ]
  qh <- unique(k$dw[k$Site == "Hillbrow"])
  st <- table(h$Stream[h$dw %in% qh])
  list(q_hh = length(qh), q_repl = as.integer(st[["Additional 100"]]),
       rate_repl = round(100 * mean(h$participated[h$Stream == "Additional 100"])),
       rate_orig = round(100 * mean(h$participated[h$Stream == "Sample"])))
})

proto <- list(min_twn = 250L, min_dt = 125L, min_other = 125L, sero = 750L)
flow <- local({
  q_hh <- sapply(sl, function(s) length(unique(k$dw[k$Site == s])))
  cov <- round(100 * q_hh / partic$participated)
  dd <- d[!is.na(d$VisitDate), ]; dd$mon <- format(dd$VisitDate, "%m")
  may <- dd[dd$Site %in% "Melusi" & dd$mon == "05", ]
  jun <- dd[dd$Site %in% "Melusi" & dd$mon == "06", ]
  fw <- d[!is.na(d$Observer) & d$Site %in% "Melusi", ]
  hh <- tapply(fw$dw, fw$Observer, function(x) length(unique(x)))
  qh <- tapply(fw$dw[fw$in_kap], factor(fw$Observer[fw$in_kap], levels = names(hh)),
               function(x) length(unique(x))); qh[is.na(qh)] <- 0
  sh <- 100 * qh / hh; keep <- hh >= 10
  list(q_hh = q_hh, cov = cov, n_part = sum(partic$participated),
       may_hh = length(unique(may$dw)), may_q = length(unique(may$dw[may$in_kap])),
       may_ind = sum(!is.na(may$mask_observed)), may_obs = 100 * mean(may$mask_observed, na.rm = TRUE),
       jun_hh = length(unique(jun$dw)), jun_q = length(unique(jun$dw[jun$in_kap])),
       fw_min = min(sh[keep]), fw_max = max(sh[keep]))
})
qmon <- local({
  dd <- d[!is.na(d$VisitDate) & d$Site %in% sl & !is.na(d$dw), ]
  dd$mon <- format(dd$VisitDate, "%m")
  cm <- do.call(rbind, lapply(sl, function(s) { z <- dd[dd$Site == s, ]
    do.call(rbind, lapply(sort(unique(z$mon)), function(m) { w <- z[z$mon == m, ]
      data.frame(s = s, m = m, hh = length(unique(w$dw)), q = length(unique(w$dw[w$in_kap])),
                 stringsAsFactors = FALSE) })) }))
  cm$cov <- 100 * cm$q / cm$hh
  min_hh <- 50L; big <- cm[cm$hh >= min_hh, ]
  pre <- function(z) { a <- tapply(z$VisitDate, z$dw, min); 100 * mean(a < as.Date("2021-07-01")) }
  list(min_hh = min_hh, lo = big[which.min(big$cov), ], hi = big[which.max(big$cov), ],
       oct = cm[cm$s == "Hillbrow" & cm$m == "10", ],
       pre_all = sapply(sl, function(s) pre(dd[dd$Site == s, ])),
       pre_q   = sapply(sl, function(s) pre(dd[dd$Site == s & dd$in_kap, ])))
})
stopifnot(qmon$lo$s == "Melusi", qmon$lo$m == "05", qmon$hi$s == "Melusi", qmon$hi$m == "06",
          qmon$lo$q == flow$may_q, qmon$lo$hh == flow$may_hh, qmon$hi$q == flow$jun_q)

qpd <- local({
  tw  <- table(k$dw[k$Site == "Atteridgeville"])
  all_dw <- table(k$dw)
  ratio <- c(sum(k$Site == "Melusi") / proto$min_other,
             sum(k$Site == "Atteridgeville") / proto$min_twn,
             sum(k$Site == "Hillbrow") / proto$min_other)
  list(n_twn_dw = length(tw), n_one = sum(all_dw == 1L), n_dw = length(all_dw),
       lo = floor(min(ratio)), hi = floor(max(ratio)))
})
stopifnot(qpd$n_twn_dw == sum(k$Site == "Atteridgeville"),
          qpd$n_one == qpd$n_dw - 1L, qpd$n_dw == sum(flow$q_hh),
          flow$jun_q == flow$jun_hh, qpd$lo == 2L, qpd$hi == 3L)

item_spread <- local({
  vs <- c("p_wash","p_mask","p_dist","p_face","p_home","p_cough","p_shake","p_sick","p_isolate")
  m <- sapply(vs, function(v) sapply(levels(d$Site), function(s)
        100 * mean(k[[paste0(v, "_yes")]][k$Site == s], na.rm = TRUE)))
  lab <- c(p_wash="washing hands", p_mask="wearing a mask", p_dist="distancing",
           p_face="not touching the face", p_home="staying at home", p_cough="covering a cough",
           p_shake="not shaking hands", p_sick="avoiding the sick", p_isolate="isolating")
  sp <- apply(m, 2, function(x) max(x) - min(x))
  list(max = max(sp), which = unname(lab[names(which.max(sp))]),
       mask = sp[["p_mask"]], lo = min(m), hi = max(m))
})

numw <- function(n) c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine",
                     "ten", "eleven", "twelve", "thirteen", "fourteen", "fifteen", "sixteen",
                     "seventeen", "eighteen", "nineteen", "twenty")[n]
ordw <- function(n) c("half", "third", "quarter", "fifth", "sixth", "seventh", "eighth", "ninth",
                      "tenth", "eleventh", "twelfth", "thirteenth", "fourteenth", "fifteenth",
                      "sixteenth", "seventeenth", "eighteenth", "nineteenth", "twentieth")[round(n) - 1]
item_site <- local({
  vs <- c("p_wash","p_mask","p_dist","p_face","p_home","p_cough","p_shake","p_sick","p_isolate")
  lab <- c(p_wash="washing hands", p_mask="wearing a mask", p_dist="distancing",
           p_face="not touching the face", p_home="staying at home", p_cough="covering a cough",
           p_shake="not shaking hands", p_sick="avoiding the sick", p_isolate="isolating")
  ps <- sapply(vs, function(v) {
    x <- k[[paste0(v, "_yes")]]; ok <- !is.na(x)
    suppressWarnings(chisq.test(table(k$Site[ok], x[ok]))$p.value) })
  kc <- k[!is.na(k$Observer), ]; kc$clus <- paste(kc$Site, kc$Observer)
  ps_cl <- sapply(vs, function(v) {
    y <- kc[[paste0(v, "_yes")]]; ok <- !is.na(y); dd <- kc[ok, ]; y <- as.numeric(y[ok])
    m <- tapply(y, dd$Site, mean)
    v2 <- sapply(levels(dd$Site), function(s) { ss <- dd$Site == s
      cm <- tapply(y[ss] - m[[s]], dd$clus[ss], sum); K <- length(cm); sum(cm^2) / sum(ss)^2 * K / (K - 1) })
    C <- rbind(c(1, -1, 0), c(0, 1, -1)); dm <- C %*% m; V <- C %*% diag(v2) %*% t(C)
    pchisq(as.numeric(t(dm) %*% solve(V) %*% dm), 2, lower.tail = FALSE) })
  ob <- sapply(levels(d$Site), function(x) 100 * mean(b$mask_observed[b$Site == x]))
  obs_sp <- max(ob) - min(ob)
  rep_sp <- item_spread$max
  list(n_sig = sum(ps < 0.05), n_001 = sum(ps < 0.001),
       n_sig_cl = sum(ps_cl < 0.05), n_001_cl = sum(ps_cl < 0.001),
       pmin_cl = sprintf("%.3f", min(ps_cl)),
       worst_cl = unname(lab[names(which.min(ps_cl))]),
       worst = unname(lab[names(which.min(ps))]),
       pmin_txt = format.pval(min(ps), digits = 1, eps = 1e-4),
       obs_sp = sprintf("%.0f", obs_sp), rep_sp = sprintf("%.1f", rep_sp),
       mask_sp = sprintf("%.1f", item_spread$mask),
       fold = ordw(obs_sp / rep_sp), fold_mask = ordw(obs_sp / item_spread$mask))
})

b$obs_lenient <- b$mask_observed | b$mask_improper
gaps_len <- sapply(sl, function(x)
  mean(as.integer(b$p_mask_yes[b$Site == x]) - as.integer(b$obs_lenient[b$Site == x])))
n_improper <- sum(b$mask_improper)
ratio_strict  <- max(gaps) / min(gaps)
ratio_lenient <- max(gaps_len) / min(gaps_len)
gap <- sapply(levels(d$Site), function(s) {
  ss <- b[b$Site == s, ]; sprintf("%.1f", 100 * (mean(ss$p_mask_yes) - mean(ss$mask_observed))) })

san_n <- sapply(sl, function(s) sum(k$san_answered[k$Site == s]))
san_missing <- sapply(sl, function(s) sum(!k$san_answered[k$Site == s]))
san_none <- sapply(sl, function(s) sum(k$san_none[k$Site == s]))
stopifnot(identical(as.integer(san_n + san_missing), as.integer(table(k$Site))))
hw_n <- sapply(sl, function(s) sum(!is.na(k$hw_nearby[k$Site == s])))
hw_missing <- sapply(sl, function(s) sum(is.na(k$hw_nearby[k$Site == s])))
kit_missing <- sapply(sl, function(s) sum(is.na(k$excl_kitchen[k$Site == s])))
toi_missing <- sapply(sl, function(s) sum(is.na(k$excl_toilet[k$Site == s])))
stopifnot(identical(as.integer(kit_missing), c(1L, 0L, 0L)), identical(as.integer(toi_missing), c(0L, 1L, 0L)))
n_drop_noobs <- sum(is.na(k$mask_observed)); n_drop_noend <- sum(!is.na(k$mask_observed) & is.na(k$p_mask_yes))
stopifnot(n_drop_noobs == 2L, n_drop_noend == 1L, n_kap - n_both == 3L,
          all(k$Site[is.na(k$mask_observed) | is.na(k$p_mask_yes)] == "Atteridgeville"))

wt <- read.csv("analysis_weighted_frozen_2026-09-04.csv", stringsAsFactors = FALSE)
wt <- aggregate(w2 ~ DwellingID, wt, mean)
b$DwellingID <- trimws(as.character(b$DwellingID))
wt$DwellingID <- trimws(as.character(wt$DwellingID))
bw <- merge(b, wt, by = "DwellingID", all.x = TRUE)
n_wt <- sum(!is.na(bw$w2))
obs_full <- sapply(levels(d$Site), function(s) 100 * mean(bw$mask_observed[bw$Site == s]))
obs_sub  <- sapply(levels(d$Site), function(s)
  100 * mean(bw$mask_observed[bw$Site == s & !is.na(bw$w2)]))
obs_shift <- max(abs(obs_full - obs_sub))
shift_site <- levels(d$Site)[which.max(abs(obs_full - obs_sub))]
wtinfo <- local({
  z <- bw[!is.na(bw$w2), ]
  gap_unw <- sapply(sl, function(s) 100 * mean(z$disc[z$Site == s]))
  gap_w   <- sapply(sl, function(s) 100 * weighted.mean(z$disc[z$Site == s], z$w2[z$Site == s]))
  mel <- z[z$Site == "Melusi", ]
  list(mel_vals = sort(unique(sprintf("%.1f", mel$w2))), n_mel_vals = length(unique(round(mel$w2, 3))),
       max_move = max(abs(gap_w - gap_unw)),
       mel_before_july = 100 * mean(mel$VisitDate < as.Date("2021-07-01")))
})

chk <- function(label, got, want) {
  if (!isTRUE(all.equal(as.character(got), as.character(want))))
    stop(sprintf("ABSTRACT IS STALE: %s is now %s, abstract says %s", label, got, want))
}
chk("piped water, Melusi",        bys("piped_in_dwelling")[1], "2.3")
chk("piped water, Hillbrow",      bys("piped_in_dwelling")[3], "92.7")
chk("pit latrine, any mention, Melusi", bys("san_pit")[1],         "88.0")
chk("pit latrine, any mention, all",    paste(bys("san_pit"), collapse = ","), "88.0,13.5,0.2")
chk("flush to a public sewer, any mention", paste(bys("san_flush"), collapse = ","), "0.7,97.0,97.3")
chk("piped water in the dwelling or the yard", paste(bys("piped_yard_or_dwelling"), collapse = ","), "9.9,99.7,99.3")
chk("handwashing reported",       paste(bys("p_wash_yes"), collapse=","), "98.0,98.1,97.8")
chk("handwashing endorsed, rounded",
    paste(sprintf("%.0f", as.numeric(bys("p_wash_yes"))), collapse=","), "98,98,98")
chk("observed mask, Melusi",      pc(b$mask_observed[b$Site == "Melusi"]),         "76.2")
chk("observed mask, Atteridge",   pc(b$mask_observed[b$Site == "Atteridgeville"]), "89.3")
chk("observed mask, Hillbrow",    pc(b$mask_observed[b$Site == "Hillbrow"]),       "67.2")
chk("observed item cluster permutation p", sprintf("%.3f", obs_perm$p), "0.037")
chk("observed mask, all, Melusi",     obs_all[[1]], "89.1")
chk("observed mask, all, Atteridge",  obs_all[[2]], "90.6")
chk("observed mask, all, Hillbrow",   obs_all[[3]], "67.7")
chk("individuals observed",       n_obs, "3791")
chk("observed with a setting",    sum(n_obs_all), "3786")
chk("gap, Atteridgeville",        gap[2], "9.1")
chk("endorsed item by month, informal, lowest",  sprintf("%.0f", timing$mel_rep_mon[1]), "98")
chk("endorsed item by month, informal, highest", sprintf("%.0f", timing$mel_rep_mon[2]), "100")
chk("observed spread between settings",   item_site$obs_sp, "22")
chk("widest endorsed spread, rounded",    sprintf("%.0f", item_spread$max), "5")
chk("gap, Hillbrow",              gap[3], "30.1")
chk("largest reported difference", sprintf("%.1f", self_max),   "1.7")
chk("bound on reported difference", sprintf("%.1f", self_bound), "3.8")
chk("discordance statistic",        sprintf("%.2f", ex$statistic), "11.61")
chk("weight-linked respondents", n_wt, 809)
chk("weight-linked by setting",
    paste(sapply(sl, function(s) sum(bw$Site == s & !is.na(bw$w2))), collapse = ","),
    "161,392,256")
chk("weighting moves no gap by more than", sprintf("%.1f", wtinfo$max_move), "0.6")
chk("observed-mask shift, linked subset", sprintf("%.1f", obs_shift), "8.3")
chk("high-rise gap excess, clustered", sprintf("%.1f", clus_pair$AH$est), "21.0")
chk("its lower limit",               sprintf("%.1f", clus_pair$AH$lo),  "4.9")
chk("its upper limit",               sprintf("%.1f", clus_pair$AH$hi),  "37.1")
chk("its p, t reference",            sprintf("%.3f", clus_pair$AH$p),   "0.012")
chk("its permutation p",             sprintf("%.3f", perm_AH$p),        "0.020")
chk("month-adjusted high-rise excess", sprintf("%.1f", timing$AH_mon$est), "14.6")
chk("its lower limit, month-adjusted", sprintf("%.1f", timing$AH_mon$lo), "-5.3")
chk("its upper limit, month-adjusted", sprintf("%.1f", timing$AH_mon$hi), "34.6")
stopifnot(p_obs < 1e-10, ex$p.value <= 1 / (Bex + 1),
          timing$july == 0, timing$oct_other == 0, timing$oct_hil > 0)


tab <- data.frame(
  Measure = c("Piped water inside the dwelling", "Flush toilet to a public sewer",
              "Pit latrine", "Exclusive use of a kitchen", "Exclusive use of a toilet",
              "Nearby place for handwashing"),
  Melusi = c(bys("piped_in_dwelling")[1], bys("san_flush")[1], bys("san_pit")[1],
             pc(k$excl_kitchen[k$Site == "Melusi"] == "Yes"),
             pc(k$excl_toilet[k$Site == "Melusi"] == "Yes"), bys("hw_nearby")[1]),
  Atteridgeville = c(bys("piped_in_dwelling")[2], bys("san_flush")[2], bys("san_pit")[2],
             pc(k$excl_kitchen[k$Site == "Atteridgeville"] == "Yes"),
             pc(k$excl_toilet[k$Site == "Atteridgeville"] == "Yes"), bys("hw_nearby")[2]),
  Hillbrow = c(bys("piped_in_dwelling")[3], bys("san_flush")[3], bys("san_pit")[3],
             pc(k$excl_kitchen[k$Site == "Hillbrow"] == "Yes"),
             pc(k$excl_toilet[k$Site == "Hillbrow"] == "Yes"), bys("hw_nearby")[3]),
  check.names = FALSE)
knitr::kable(tab, booktabs = TRUE, caption = sprintf(
  "Household infrastructure by setting, per cent of questionnaire respondents (n = %d, %d and %d); the two sanitation rows are of the %d, %d and %d respondents answering the toilet question (%d, %d and %d missing; %d, %d and %d answered None), which allowed more than one facility, a facility counting wherever it was named; the two exclusive-use rows are of those answering each (%d, %d and %d missing for the kitchen, %d, %d and %d for the toilet); the last row is of the %d, %d and %d answering the question on a nearby place for handwashing (%d, %d and %d missing).",
  sum(k$Site == "Melusi"), sum(k$Site == "Atteridgeville"), sum(k$Site == "Hillbrow"),
  san_n[[1]], san_n[[2]], san_n[[3]], san_missing[[1]], san_missing[[2]], san_missing[[3]],
  san_none[[1]], san_none[[2]], san_none[[3]],
  kit_missing[[1]], kit_missing[[2]], kit_missing[[3]], toi_missing[[1]], toi_missing[[2]], toi_missing[[3]],
  hw_n[[1]], hw_n[[2]], hw_n[[3]],
  hw_missing[[1]], hw_missing[[2]], hw_missing[[3]]))

its <- c(p_wash = "Washing hands with soap and water", p_mask = "Wearing a mask outside",
         p_dist = "Maintaining social distance", p_face = "Not touching the face",
         p_home = "Staying at home", p_cough = "Covering a cough",
         p_shake = "Not shaking hands", p_sick = "Avoiding people who are sick",
         p_isolate = "Isolating for ten days if sick")
pt <- data.frame(Practice = unname(its),
  Melusi = sapply(names(its), function(v) bys(paste0(v, "_yes"))[1]),
  Atteridgeville = sapply(names(its), function(v) bys(paste0(v, "_yes"))[2]),
  Hillbrow = sapply(names(its), function(v) bys(paste0(v, "_yes"))[3]),
  row.names = NULL, check.names = FALSE)
knitr::kable(pt, booktabs = TRUE, caption = sprintf(
  "Prevention measures endorsed as helping, per cent answering yes among the %d, %d and %d questionnaire respondents in each setting; each item's denominator is smaller by that item's missing count, and %d, %d and %d of these respondents carry both the endorsed and the observed mask item and form the analysis frame of Tables 3 and 4 (of the other %s, all in Atteridgeville, %s carry no observation and %s no endorsed mask item). Row labels are abbreviated; each item's fielded wording, read from the survey database's own column names, is given in Supplementary Table S1.",
  sum(k$Site == "Melusi"), sum(k$Site == "Atteridgeville"), sum(k$Site == "Hillbrow"),
  sum(b$Site == "Melusi"), sum(b$Site == "Atteridgeville"), sum(b$Site == "Hillbrow"),
  numw(n_kap - n_both), numw(n_drop_noobs), numw(n_drop_noend)))

mt <- data.frame(Setting = levels(d$Site),
  `Endorsed` = sapply(levels(d$Site), function(s) pc(b$p_mask_yes[b$Site == s])),
  `Observed` = sapply(levels(d$Site), function(s) pc(b$mask_observed[b$Site == s])),
  `Gap` = unname(gap),
  n = sapply(levels(d$Site), function(s) sum(b$Site == s)),
  `Observed, all` = unname(obs_all),
  `n, all` = unname(n_obs_all),
  row.names = NULL, check.names = FALSE)
knitr::kable(mt, booktabs = TRUE, caption = sprintf(
  "Mask wearing endorsed and observed in the same questionnaire respondents, per cent, with their number and the endorsement-minus-observation gap in points; the last two columns give observed wearing among all individuals observed in the setting, questionnaire respondents included, and their number. The last column totals %d rather than %d, because %s observed individuals carry no dwelling identifier and hence no setting.",
  sum(n_obs_all), n_obs, numw(n_obs - sum(n_obs_all))))

dt <- t(sapply(levels(d$Site), function(s) { bb <- b[b$Site == s, ]
  c(sum(!bb$p_mask_yes & !bb$mask_observed), sum(!bb$p_mask_yes & bb$mask_observed),
    sum(bb$p_mask_yes & !bb$mask_observed), sum(bb$p_mask_yes & bb$mask_observed)) }))
dimnames(dt)[[2]] <- c("Neither", "Observed only", "Endorsed only", "Both")
knitr::kable(dt, booktabs = TRUE, caption =
  "Endorsed against observed mask wearing in the same respondents: neither, observed but not endorsed, endorsed but not observed, both.")
