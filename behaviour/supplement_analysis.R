# Analyses computed in the supplement

knitr::opts_chunk$set(echo = FALSE, message = FALSE, warning = FALSE)
options(tinytex.clean = FALSE)
d <- readRDS("wash.rds")
minor_i <- which(!is.na(d$age_filled) & d$age_filled < 18); n_minor <- length(minor_i); n_minor_k <- sum(d$in_kap[minor_i])
if (n_minor) d <- d[-minor_i, ]
d$dw <- trimws(as.character(d$DwellingID))
k <- d[d$in_kap, ]
b <- k[!is.na(k$mask_observed) & !is.na(k$p_mask_yes), ]
sl <- levels(d$Site)
b$disc <- as.integer(b$p_mask_yes) - as.integer(b$mask_observed)
b$obs_lenient <- b$mask_observed | b$mask_improper
b$clus <- paste(b$Site, b$Observer)
b$SiteA <- relevel(b$Site, "Atteridgeville")
gaps <- sapply(sl, function(x) mean(b$disc[b$Site == x]))
gaps_len <- sapply(sl, function(x)
  mean(as.integer(b$p_mask_yes[b$Site == x]) - as.integer(b$obs_lenient[b$Site == x])))
n_improper <- sum(b$mask_improper)
wt <- read.csv("analysis_weighted_frozen_2026-09-04.csv", stringsAsFactors = FALSE)
wt <- aggregate(w2 ~ DwellingID, wt, mean)
b$DwellingID <- trimws(as.character(b$DwellingID))
wt$DwellingID <- trimws(as.character(wt$DwellingID))
bw <- merge(b, wt, by = "DwellingID", all.x = TRUE)
n_wt <- sum(!is.na(bw$w2))
obs_full <- sapply(sl, function(s) 100 * mean(bw$mask_observed[bw$Site == s]))
obs_sub  <- sapply(sl, function(s) 100 * mean(bw$mask_observed[bw$Site == s & !is.na(bw$w2)]))
NW <- readRDS("network.rds")
agex <- local({
  yn <- function(x) factor(ifelse(is.na(x), NA, ifelse(x, "Yes", "No")), levels = c("No", "Yes"))
  band <- function(x, br, lb) factor(cut(x, br, labels = lb, include.lowest = TRUE), levels = lb)
  W <- data.frame(Site = factor(k$Site),
    Sex = factor(ifelse(tolower(trimws(k$gender)) == "male", "Male",
          ifelse(tolower(trimws(k$gender)) == "female", "Female", NA)), levels = c("Female", "Male")),
    Age = factor(cut(k$age_filled, c(-Inf, 30, 40, 50, 60, Inf), labels = c("<30", "30s", "40s", "50s", "60+"),
                     right = FALSE), levels = c("<30", "30s", "40s", "50s", "60+")),
    PipedWater = yn(k$piped_in_dwelling), FlushSewer = yn(k$flush_sewer),
    OwnToilet = yn(k$excl_toilet == "Yes"), OwnKitchen = yn(k$excl_kitchen == "Yes"),
    Rooms = band(suppressWarnings(as.numeric(k$rooms)), c(0, 1, 2, 3, 100), c("1", "2", "3", "4+")),
    MaskObserved = yn(k$mask_observed),
    RepMask = yn(k$p_mask_yes), RepWash = yn(k$p_wash_yes), RepDist = yn(k$p_dist_yes),
    RepFace = yn(k$p_face_yes), RepHome = yn(k$p_home_yes), RepCough = yn(k$p_cough_yes),
    RepShake = yn(k$p_shake_yes), RepSick = yn(k$p_sick_yes), RepIsolate = yn(k$p_isolate_yes))
  cc <- complete.cases(W)
  ab <- NW$bs[NW$bs$from == "Age" | NW$bs$to == "Age", ]
  list(n_kap = nrow(k), n_age = sum(!is.na(k$age_filled)), n_cc = sum(cc),
       max_miss = max(100 * colMeans(is.na(W[setdiff(names(W), "Age")]))),
       age_max = max(ab$strength), age_arcs = sum(NW$keep$from == "Age" | NW$keep$to == "Age"),
       site_obs = NW$bs$strength[NW$bs$from == "Site" & NW$bs$to == "MaskObserved"]) })
NW$npairs <- nrow(unique(t(apply(NW$keep[, c("from", "to")], 1, sort))))
stopifnot(agex$n_cc == NW$n, agex$n_age == 1327, agex$age_arcs == 0, NW$npairs == 20, nrow(NW$keep) == 20)
crse <- function(f, cl) {
  X <- model.matrix(f); e <- resid(f); G <- length(unique(cl))
  Xu <- rowsum(X * e, cl); B <- solve(crossprod(X))
  sqrt(diag(B %*% crossprod(Xu) %*% B * G / (G - 1))) }
icc <- function(y, g) { g <- factor(g); a <- anova(lm(y ~ g)); msb <- a[1, 3]; msw <- a[2, 3]
  kk <- nlevels(g); n0 <- (length(y) - sum(table(g)^2) / length(y)) / (kk - 1)
  (msb - msw) / (msb + (n0 - 1) * msw) }
fit <- function(k) { k2 <- sub("\\begin{tabular}", "\\resizebox{\\textwidth}{!}{\\begin{tabular}", k, fixed = TRUE)
  k2 <- sub("\\end{tabular}", "\\end{tabular}}", k2, fixed = TRUE)
  structure(k2, format = "latex", class = "knitr_kable") }
ci_txt <- function(f, se, key, G) { est <- coef(f)[[key]]; s <- se[[key]]; q <- qt(0.975, G - 1)
  sprintf("%.1f (%.1f to %.1f)", 100 * est, 100 * (est - q * s), 100 * (est + q * s)) }
pp <- function(f, se, key, G) { est <- coef(f)[[key]]; s <- se[[key]]
  sprintf("%.3f", 2 * stats::pt(-abs(est / s), G - 1)) }
agadj <- local({
  z0 <- b[b$Site %in% c("Atteridgeville", "Hillbrow"), ]; z <- z0[!is.na(z0$age_filled), ]
  z$S <- relevel(factor(z$Site), "Atteridgeville")
  z$ab <- cut(z$age_filled, c(-Inf, 30, 40, 50, 60, Inf), right = FALSE)
  f0 <- lm(disc ~ S, z); f1 <- lm(disc ~ S + ab, z); G <- length(unique(z$clus))
  zm <- b[!is.na(b$age_filled) & !is.na(b$VisitDate), ]
  zm$ab <- cut(zm$age_filled, c(-Inf, 30, 40, 50, 60, Inf), right = FALSE); zm$mon <- factor(format(zm$VisitDate, "%m"))
  fm <- lm(disc ~ SiteA + ab + mon, zm); Gm <- length(unique(zm$clus))
  ci <- function(f, se, key, G) { q <- qt(0.975, G - 1); e <- coef(f)[[key]]
    sprintf("%.1f points (95%% CI %.1f to %.1f)", 100 * e, 100 * (e - q * se[[key]]), 100 * (e + q * se[[key]])) }
  list(n_two = nrow(z0), n = nrow(z), G = G, un = ci(f0, crse(f0, z$clus), "SHillbrow", G),
       band = ci(f1, crse(f1, z$clus), "SHillbrow", G), mon = ci(fm, crse(fm, zm$clus), "SiteAHillbrow", Gm),
       n_m = nrow(zm), G_m = Gm) })
two_site <- function(ref, other, y = "disc", dat = b) {
  z <- dat[dat$Site %in% c(ref, other), ]; z$S <- relevel(factor(z$Site), ref)
  g <- lm(as.formula(paste(y, "~ S")), z); se <- crse(g, z$clus); G <- length(unique(z$clus))
  key <- paste0("S", other)
  list(txt = ci_txt(g, se, key, G), p = pp(g, se, key, G), G = G) }
perm_p <- function(ref, other, B = 20000L, seed = 4209, weight = c("respondent", "fieldworker")) {
  weight <- match.arg(weight)
  z <- b[b$Site %in% c(ref, other), ]; cs <- unique(z$clus)
  lab <- sapply(cs, function(cc) as.character(z$Site[z$clus == cc][1]))
  csum <- tapply(z$disc, z$clus, sum)[cs]; cn <- as.numeric(table(z$clus)[cs])
  stat <- if (weight == "respondent")
    function(l) { h <- l == other; sum(csum[h]) / sum(cn[h]) - sum(csum[!h]) / sum(cn[!h]) } else
    function(l) { h <- l == other; mean((csum / cn)[h]) - mean((csum / cn)[!h]) }
  obs <- stat(lab); set.seed(seed); pm <- replicate(B, stat(sample(lab)))
  (sum(abs(pm) >= abs(obs)) + 1) / (B + 1) }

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

p_obs <- fisher.test(table(b$Site, b$mask_observed))$p.value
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

suppressMessages(library(openxlsx))
od <- read.xlsx("covid_odb_frozen_2026-09-04.xlsx", 1, startRow = 4)
if (n_minor) od <- od[-which(!is.na(od$Repeat.Instrument) & od$Repeat.Instrument == "Individual Survey")[minor_i], ]
items <- local({
  nm  <- grep("^44[a-i]\\.", names(od), value = TRUE)
  lab <- gsub("\\.", " ", sub("^44[a-i]\\.\\.", "", nm))
  low <- tolower(lab)
  list(nm = nm, lab = lab, n_I = sum(grepl("\\bI\\b", lab)),
       n_your = sum(grepl("\\byour\\b", low)),
       n_none = sum(!grepl("\\bI\\b", lab) & !grepl("\\byour\\b", low)),
       mask = low[[3]])
})
stopifnot(length(items$lab) == 9, items$n_I + items$n_your + items$n_none == 9,
          grepl("immediately", items$lab[[7]]))

inst <- local({
  ind  <- !is.na(od$Repeat.Instrument) & od$Repeat.Instrument == "Individual Survey"
  its  <- items$nm
  batt <- rowSums(!is.na(od[its])) > 0
  mh   <- !is.na(od[[grep("^58a", names(od), value = TRUE)[1]]]) |
          !is.na(od[[grep("^58b", names(od), value = TRUE)[1]]])
  dwi  <- trimws(as.character(od[[grep("Dwelling.ID", names(od))[1]]]))
  st   <- c("1" = "Hillbrow", "2" = "Atteridgeville", "3" = "Melusi")[substr(dwi, 1, 1)]
  mk   <- trimws(as.character(od[["3..Is.respondent.wearing.a.face.mask?"]]))
  pop <- function(rows, cc) { v <- trimws(as.character(od[rows, cc]))
    nz <- v[!is.na(v) & v != ""]
    if (length(nz) && all(nz %in% c("Checked", "Unchecked"))) mean(!is.na(v) & v == "Checked")
    else mean(!is.na(v) & v != "") }
  f_l  <- sapply(names(od), function(cc) pop(ind & !batt, cc))
  f_b  <- sapply(names(od), function(cc) pop(ind &  batt, cc))
  q21  <- grep("^21\\.", names(od), value = TRUE)
  ck21 <- function(rows) sum(apply(od[rows, q21, drop = FALSE], 1,
                                   function(r) any(trimws(as.character(r)) == "Checked", na.rm = TRUE)))
  old_sh <- names(od)[sapply(names(od), function(cc) mean(!is.na(od[ind & !batt, cc]))) > 0.5]
  is_cb  <- sapply(old_sh, function(cc) { v <- trimws(as.character(od[ind, cc]))
    nz <- v[!is.na(v) & v != ""]; length(nz) && all(nz %in% c("Checked", "Unchecked")) })
  list(n_ind = sum(ind), n_long = sum(batt), n_mh = sum(mh), n_short = sum(ind & !batt),
       by_site = table(st[batt]), mh_by_site = table(st[mh]),
       n_disagree = sum(batt != mh),
       n_long_only = sum(f_b > 0.5 & f_l < 0.05), n_shared = sum(f_l > 0.5),
       n_cb = sum(is_cb), n_cb_long = sum(f_l[old_sh[is_cb]] <= 0.5), n_q21 = length(q21),
       q21_long = ck21(ind & batt), q21_short = ck21(ind & !batt),
       obs_on_long  = mean(!is.na(mk[batt]) & mk[batt] != ""),
       obs_on_short = mean(!is.na(mk[ind & !batt]) & mk[ind & !batt] != "")) })
stopifnot(inst$n_ind == nrow(d), inst$n_long == sum(d$in_kap), inst$n_mh == sum(d$in_kap),
          inst$by_site[["Melusi"]] == 302L, inst$by_site[["Atteridgeville"]] == 628L,
          inst$by_site[["Hillbrow"]] == 412L,
          identical(as.vector(inst$by_site), as.vector(inst$mh_by_site)),
          inst$n_disagree == 2L, inst$n_short == nrow(d) - sum(d$in_kap),
          inst$n_long_only > 100L, inst$n_shared == 51L,
          inst$n_cb == 19L, inst$n_cb_long == 18L, inst$n_q21 == 13L,
          inst$q21_short < 5L, inst$q21_long > 1300L,
          inst$obs_on_long > 0.99, inst$obs_on_short > 0.9)
dk_tab <- local({
  its <- items$nm
  cnt <- function(v) sapply(its, function(i) sum(trimws(as.character(od[[i]])) == v, na.rm = TRUE))
  data.frame(`Item, as it stands in the survey database` = items$lab, Yes = cnt("Yes"), No = cnt("No"),
             `Don't know` = cnt("Don't Know"), check.names = FALSE, row.names = NULL)
})
numw <- function(n) c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine",
                     "ten", "eleven", "twelve", "thirteen", "fourteen", "fifteen", "sixteen",
                     "seventeen", "eighteen", "nineteen", "twenty")[n]
n_obs         <- sum(!is.na(d$mask_observed))
n_obs_undated <- sum(!is.na(d$mask_observed) & is.na(d$VisitDate))
team_n <- tapply(d$Observer, d$Site, function(x) length(unique(na.omit(x))))
team_per_site <- sprintf("%d, %d and %d", team_n[["Melusi"]], team_n[["Atteridgeville"]], team_n[["Hillbrow"]])
team_multi <- sum(rowSums(table(d$Observer, d$Site) > 0) > 1)
zero_fw <- local({ z <- !is.na(d$Observer) & !grepl("[A-Za-z]", d$Observer)
  list(n = sum(z), val = unique(d$Observer[z]), site = unique(as.character(d$Site[z]))) })
q_per_dw <- local({ tb <- table(d$dw[d$in_kap])
  tw <- table(d$dw[d$in_kap & d$Site == "Atteridgeville"])
  list(n_dw = length(tb), n_hh = sum(tb == 1L), n_two = sum(tb >= 2L),
       n_twn = sum(d$in_kap & d$Site == "Atteridgeville"), n_twn_dw = length(tw),
       min_twn = 250L, min_dt = 125L, min_other = 125L, sero = 750L) })
stopifnot(q_per_dw$n_twn_dw == q_per_dw$n_twn)
stopifnot(length(team_n) == 3L, zero_fw$n == 1L, identical(zero_fw$site, "Melusi"))
mel_nest <- local({ mm <- b[b$Site == "Melusi", ]
  list(n = nrow(mm), n_reg = sum(!is.na(mm$Region))) })
att_nest <- local({
  att <- b[b$Site == "Atteridgeville" & !is.na(b$Region), ]
  list(fw_given_reg = anova(lm(disc ~ factor(Region) + factor(Observer), att))[2, 5],
       reg_given_fw = anova(lm(disc ~ factor(Observer) + factor(Region), att))[2, 5],
       med = median(tapply(att$Region, att$Observer, function(z) length(unique(z)))))
})

fit(knitr::kable(dk_tab, booktabs = TRUE, row.names = FALSE, caption =
  "The nine prevention items put under the stem ``Which of the following can help you and others not to catch the covid-19 virus?'', in the wording the survey database carries, with the number of questionnaire respondents answering yes, no and don't know. Don't know is analysed as no."))

knitr::kable(data.frame(
  Setting = sl,
  `Improper, n` = as.integer(table(b$Site, b$mask_improper)[, "TRUE"]),
  `Gap, improper counted as NOT worn` = sprintf("%.3f", gaps),
  `Gap, improper counted as worn` = sprintf("%.3f", gaps_len),
  check.names = FALSE, row.names = NULL), booktabs = TRUE,
  caption = "Endorsement-minus-observation gap under both codings of improper mask wearing.")

z <- bw[!is.na(bw$w2), ]
wrow <- do.call(rbind, lapply(sl, function(s) { zz <- z[z$Site == s, ]
  data.frame(Setting = s, `Linked, n` = nrow(zz),
             `Weight range` = sprintf("%.1f to %.1f", min(zz$w2), max(zz$w2)),
             `Weight IQR` = sprintf("%.1f to %.1f", quantile(zz$w2, 0.25), quantile(zz$w2, 0.75)),
             `Gap, unweighted` = sprintf("%.1f", 100 * mean(zz$disc)),
             `Gap, weighted` = sprintf("%.1f", 100 * weighted.mean(zz$disc, zz$w2)),
             `Seen before July (%)` = sprintf("%.0f", 100 * mean(zz$VisitDate < as.Date("2021-07-01"), na.rm = TRUE)),
             check.names = FALSE) }))
fit(knitr::kable(wrow, booktabs = TRUE, row.names = FALSE,
  caption = sprintf("The design weights inside the linked subset: their range and interquartile range, the endorsement-minus-observation gap in points with and without them, and the share of linked respondents seen before July. In Melusi the weights take %s distinct values, so the range and the interquartile range coincide.",
    numw(length(unique(round(z$w2[z$Site == "Melusi"], 3)))))))

knitr::kable(data.frame(
  Setting = sl,
  `Observed mask, full frame (%)` = sprintf("%.1f", obs_full),
  `Observed mask, linked subset (%)` = sprintf("%.1f", obs_sub),
  `Shift (points)` = sprintf("%+.1f", obs_sub - obs_full),
  check.names = FALSE, row.names = NULL), booktabs = TRUE,
  caption = "Observed mask wearing in the full analysis frame and in the subset carrying design weights.")

it <- do.call(rbind, lapply(sl, function(s) { ss <- b[b$Site == s, ]
  rt <- 100 * tapply(as.numeric(ss$mask_observed), ss$clus, mean); nn <- table(ss$clus)
  data.frame(Setting = s, Fieldworkers = length(nn),
             `n per fieldworker` = sprintf("%d to %d", min(nn), max(nn)),
             `ICC observed` = sprintf("%.3f", icc(as.numeric(ss$mask_observed), ss$clus)),
             `ICC endorsed` = sprintf("%.3f", icc(as.numeric(ss$p_mask_yes), ss$clus)),
             `ICC discordance` = sprintf("%.3f", icc(ss$disc, ss$clus)),
             `Observed rate range (%)` = sprintf("%.0f to %.0f", min(rt), max(rt)),
             check.names = FALSE) }))
fit(knitr::kable(it, booktabs = TRUE, row.names = FALSE, caption =
  "Intraclass correlation within fieldworker of the observed mask item, the endorsed mask item and their discordance, by setting, with the number of respondents per fieldworker and the range of the observed rate across the fieldworkers of each setting. A negative analysis-of-variance estimate is shown as computed."))

ct <- do.call(rbind, lapply(sl, function(s) {
  ss <- b[b$Site == s, ]; m <- mean(ss$disc)
  cm <- tapply(ss$disc - m, ss$clus, sum); K <- length(cm)
  se_cl <- sqrt(sum(cm^2)) / nrow(ss) * sqrt(K / (K - 1)); se_nv <- sd(ss$disc) / sqrt(nrow(ss))
  r <- ss[!is.na(ss$Region), ]
  data.frame(Setting = s, n = nrow(ss), Fieldworkers = K,
             `ICC fieldworker, all rows` = sprintf("%.3f", icc(ss$disc, ss$clus)),
             `Rows with a sub-area` = if (nrow(r) > 30) sprintf("%d in %d sub-areas", nrow(r), length(unique(r$Region))) else "none",
             `ICC fieldworker, same rows` = if (nrow(r) > 30) sprintf("%.3f", icc(r$disc, r$clus)) else "",
             `ICC sub-area, same rows` = if (nrow(r) > 30) sprintf("%.3f", icc(r$disc, r$Region)) else "",
             `SE naive` = sprintf("%.4f", se_nv), `SE clustered` = sprintf("%.4f", se_cl),
             `Design effect` = sprintf("%.1f", (se_cl / se_nv)^2), check.names = FALSE) }))
fit(knitr::kable(ct[, 1:7], booktabs = TRUE, row.names = FALSE, caption =
  "Clustering of the endorsement-minus-observation discordance within fieldworkers, by setting, and the fieldworker against the sub-area on the rows where a sub-area was recorded."))

knitr::kable(ct[, c(1, 8:10)], booktabs = TRUE, row.names = FALSE, caption =
  "Standard error of the site mean discordance with and without the fieldworker clustering, and the design effect.")

mfw <- local({ tb <- table(b$Observer, b$Site); ta <- table(d$Observer, d$Site)
  m <- rownames(ta)[rowSums(ta > 0) > 1]; tm <- tb[m, , drop = FALSE]
  list(n = length(m), max_second = max(apply(tm, 1, function(r) sort(r, decreasing = TRUE)[2])),
       hil = sum(ta[m, "Hillbrow"])) })
stopifnot(mfw$n == 3L, mfw$max_second == 1L, mfw$hil == 0L)
mel <- b[b$Site == "Melusi" & !is.na(b$Region), ]
a1 <- anova(lm(disc ~ factor(Region) + factor(Observer), mel)); a2 <- anova(lm(disc ~ factor(Observer) + factor(Region), mel))
att <- b[b$Site == "Atteridgeville" & !is.na(b$Region), ]
a3 <- anova(lm(disc ~ factor(Region) + factor(Observer), att)); a4 <- anova(lm(disc ~ factor(Observer) + factor(Region), att))
nest <- data.frame(Setting = c("Melusi", "Atteridgeville"),
  `Fieldworker given sub-area` = c(format.pval(a1[2, 5], digits = 2, eps = 1e-4), format.pval(a3[2, 5], digits = 2, eps = 1e-4)),
  `Sub-area given fieldworker` = c(format.pval(a2[2, 5], digits = 2, eps = 1e-4), format.pval(a4[2, 5], digits = 2, eps = 1e-4)),
  `Sub-areas per fieldworker` = c(median(tapply(mel$Region, mel$Observer, function(z) length(unique(z)))),
                                  median(tapply(att$Region, att$Observer, function(z) length(unique(z))))),
  check.names = FALSE)
knitr::kable(nest, booktabs = TRUE, row.names = FALSE, caption =
  "Fieldworker against sub-area as the source of the clustering, where both are recorded: p-values from sequential analysis-of-variance tests of each after the other, and the median number of sub-areas a fieldworker covered.")

AH <- two_site("Atteridgeville", "Hillbrow"); AM <- two_site("Atteridgeville", "Melusi"); MH <- two_site("Melusi", "Hillbrow")
oAH <- two_site("Atteridgeville", "Hillbrow", "as.numeric(mask_observed)"); oAM <- two_site("Atteridgeville", "Melusi", "as.numeric(mask_observed)")
oMH <- two_site("Melusi", "Hillbrow", "as.numeric(mask_observed)")
pw <- data.frame(
  Contrast = c("High-rise minus township", "Informal settlement minus township", "High-rise minus informal settlement"),
  Clusters = c(AH$G, AM$G, MH$G),
  `Gap difference` = c(AH$txt, AM$txt, MH$txt),
  `p (t)` = c(AH$p, AM$p, MH$p),
  `p (permutation)` = c(sprintf("%.3f", perm_p("Atteridgeville", "Hillbrow")), "", ""),
  `Observed mask difference` = c(oAH$txt, oAM$txt, oMH$txt),
  check.names = FALSE)
fit(knitr::kable(pw, booktabs = TRUE, row.names = FALSE, caption =
  "Pairwise between-setting contrasts in percentage points, with 95 per cent intervals and p-values from standard errors clustered on the fieldworker and a t reference on the number of clusters less one, and the permutation p-value for the headline contrast."))

bb <- b[!is.na(b$VisitDate), ]; bb$mon <- format(bb$VisitDate, "%Y-%m")
mt <- do.call(rbind, lapply(sl, function(s) { z <- bb[bb$Site == s, ]
  do.call(rbind, lapply(sort(unique(z$mon)), function(m) { w <- z[z$mon == m, ]
    data.frame(Setting = s, Month = m, n = nrow(w), `Endorsed (%)` = sprintf("%.0f", 100 * mean(w$p_mask_yes)),
               `Observed (%)` = sprintf("%.0f", 100 * mean(w$mask_observed)), `Gap (points)` = sprintf("%.0f", 100 * mean(w$disc)),
               check.names = FALSE) })) }))
knitr::kable(mt, booktabs = TRUE, row.names = FALSE, caption =
  "Endorsed and observed mask wearing and the endorsement-minus-observation gap, by setting and month of visit.")
big <- mt[mt$n >= 10, ]; rep_big <- as.numeric(big[["Endorsed (%)"]]); lo_big <- big[which.min(rep_big), ]
rep_all <- as.numeric(mt[["Endorsed (%)"]]); lo_all <- mt[which.min(rep_all), ]
lab <- c(Melusi = "informal settlement", Atteridgeville = "township", Hillbrow = "high-rise district")

bb$monf <- factor(format(bb$VisitDate, "%m"))
fm <- do.call(rbind, lapply(sl, function(s) { z <- bb[bb$Site == s, ]
  a <- anova(lm(disc ~ factor(Observer) + monf, z)); a2 <- anova(lm(as.numeric(mask_observed) ~ factor(Observer) + monf, z))
  data.frame(Setting = s, `Months` = nlevels(droplevels(z$monf)), Fieldworkers = length(unique(z$Observer)),
             `Gap: month after fieldworker` = format.pval(a[2, 5], digits = 2, eps = 1e-4),
             `Observed item: month after fieldworker` = format.pval(a2[2, 5], digits = 2, eps = 1e-4),
             check.names = FALSE) }))
fit(knitr::kable(fm, booktabs = TRUE, row.names = FALSE, caption =
  "Whether the within-setting movement over calendar months survives the fieldworker: p-values for month entered after fieldworker in a sequential analysis of variance, for the gap and for the observed item."))

bb$days <- as.numeric(bb$VisitDate - min(bb$VisitDate))
G <- length(unique(bb$clus))
f0 <- lm(disc ~ SiteA, bb); s0 <- crse(f0, bb$clus)
f1 <- lm(disc ~ SiteA + days, bb); s1 <- crse(f1, bb$clus)
f2 <- lm(disc ~ SiteA + monf, bb); s2 <- crse(f2, bb$clus)
ta <- data.frame(Adjustment = c("None", "Linear in date", "Month indicators"),
  `High-rise minus township` = c(ci_txt(f0, s0, "SiteAHillbrow", G), ci_txt(f1, s1, "SiteAHillbrow", G), ci_txt(f2, s2, "SiteAHillbrow", G)),
  `Informal minus township` = c(ci_txt(f0, s0, "SiteAMelusi", G), ci_txt(f1, s1, "SiteAMelusi", G), ci_txt(f2, s2, "SiteAMelusi", G)),
  check.names = FALSE)
knitr::kable(ta, booktabs = TRUE, row.names = FALSE, caption =
  sprintf("Between-setting differences in the gap, in percentage points with 95 per cent intervals from standard errors clustered on the fieldworker (t reference on %d clusters less one), before and after adjustment for calendar time. The three-setting fit is used here so that the time terms are shared. Its unadjusted row has the same estimates as the two-setting contrasts above, and its limits differ from theirs slightly because the small-sample factor and the t reference are taken over all %d clusters, not over the clusters of the two settings compared.", G, G))

jul1 <- as.numeric(as.Date("2021-07-01") - min(bb$VisitDate))
bb$per <- ifelse(bb$days < jul1, "MarJun", "JulOct")
per_tab <- round(100 * tapply(bb$disc, list(bb$Site, bb$per), mean))

r <- readRDS("refusals_frozen_2026-09-04.rds")
t <- table(r$Site, r$outcome)[sl, ]
rr <- r[r$refused %in% c(TRUE, 1), ]
pt_tab <- data.frame(Setting = sl, Approached = as.integer(rowSums(t)), Participated = as.integer(t[, "Participated"]),
  Refused = as.integer(t[, "Refused"]), `Not converted` = as.integer(t[, "Not converted"]),
  `Rate (%)` = sprintf("%.0f", 100 * t[, "Participated"] / rowSums(t)),
  `No interest (%)` = sprintf("%.0f", 100 * tapply(rr$r_no_interest %in% c(TRUE, 1), factor(rr$Site, sl), mean)),
  `No time (%)` = sprintf("%.0f", 100 * tapply(rr$r_no_time %in% c(TRUE, 1), factor(rr$Site, sl), mean)),
  `Strangers (%)` = sprintf("%.0f", 100 * tapply(rr$r_strangers %in% c(TRUE, 1), factor(rr$Site, sl), mean)),
  `COVID risk (%)` = sprintf("%.0f", 100 * tapply(rr$r_covid_risk %in% c(TRUE, 1), factor(rr$Site, sl), mean)),
  `Other (%)` = sprintf("%.0f", 100 * tapply(rr$r_other %in% c(TRUE, 1), factor(rr$Site, sl), mean)),
  check.names = FALSE, row.names = NULL)
knitr::kable(pt_tab[, 1:6], booktabs = TRUE, row.names = FALSE, caption =
  "Household participation by setting, from the study team's outcome file.")

n_ref_flag <- as.integer(tapply(rep(1L, nrow(rr)), factor(rr$Site, sl), sum))
n_ref_out  <- as.integer(t[sl, "Refused"])
knitr::kable(pt_tab[, c(1, 7:11)], booktabs = TRUE, row.names = FALSE, caption =
  sprintf("Reasons refusers gave, all five the outcome file records, as per cent of the %d, %d and %d dwellings carrying a recorded refusal in each setting; more than one reason could be given. The base is every dwelling with a recorded refusal, which exceeds the %d, %d and %d whose final outcome is a refusal in Table \\ref{tab:partic}, because %s dwellings that refused at one visit participated at a later one.",
    n_ref_flag[1], n_ref_flag[2], n_ref_flag[3], n_ref_out[1], n_ref_out[2], n_ref_out[3],
    numw(sum(n_ref_flag) - sum(n_ref_out))))

r$dw <- trimws(as.character(r$DwellingID)); k$dw <- trimws(as.character(k$DwellingID))
st <- do.call(rbind, lapply(sl, function(s) { z <- r[r$Site == s, ]; qh <- unique(k$dw[k$Site == s])
  do.call(rbind, lapply(levels(r$Stream), function(sm) { w <- z[z$Stream == sm, ]
    if (nrow(w) == 0) return(NULL)
    data.frame(Setting = s, Stream = sm, Approached = nrow(w), Participated = sum(w$participated),
               `Rate (%)` = sprintf("%.0f", 100 * mean(w$participated)),
               `Questionnaire households` = sum(unique(w$dw) %in% qh), check.names = FALSE) })) }))
knitr::kable(st, booktabs = TRUE, row.names = FALSE, caption =
  "Dwellings approached, participating and holding a questionnaire respondent, by setting and sampling stream.")

dd <- d[!is.na(d$VisitDate), ]; dd$mon <- format(dd$VisitDate, "%Y-%m")
qm <- do.call(rbind, lapply(sl, function(s) { z <- dd[dd$Site %in% s, ]
  do.call(rbind, lapply(sort(unique(z$mon)), function(m) { w <- z[z$mon == m, ]
    data.frame(Setting = s, Month = m, `Households visited` = length(unique(na.omit(w$dw))),
               `With a questionnaire` = length(unique(na.omit(w$dw[w$in_kap]))),
               `Individuals observed` = sum(!is.na(w$mask_observed)),
               `Observed masking, all (%)` = sprintf("%.0f", 100 * mean(w$mask_observed, na.rm = TRUE)),
               check.names = FALSE) })) }))
fit(knitr::kable(qm, booktabs = TRUE, row.names = FALSE, caption =
  sprintf("Households visited and households receiving the questionnaire, with the individuals observed and observed mask wearing among all of them, by setting and month; dated rows only. A household visited in two months is counted in each (%d households), so the column of households visited sums to %s, more than the %s distinct dated households (%s by setting).",
    sum(tapply(dd$mon[dd$Site %in% sl & !is.na(dd$dw)], dd$dw[dd$Site %in% sl & !is.na(dd$dw)], function(x) length(unique(x))) > 1),
    format(sum(qm[["Households visited"]]), big.mark = ","),
    format(length(unique(dd$dw[dd$Site %in% sl & !is.na(dd$dw)])), big.mark = ","),
    paste(sapply(sl, function(s) length(unique(dd$dw[dd$Site %in% s & !is.na(dd$dw)]))), collapse = ", "))))

dm <- d[!is.na(d$VisitDate) & d$Site %in% "Melusi" & format(d$VisitDate, "%m") == "05", ]
ao <- sapply(sl, function(s) c(n = sum(!is.na(d$mask_observed) & d$Site %in% s), obs = 100 * mean(d$mask_observed[d$Site %in% s], na.rm = TRUE),
  gap = 100 * (mean(b$p_mask_yes[b$Site == s]) - mean(d$mask_observed[d$Site %in% s], na.rm = TRUE))))
gap_q <- 100 * gaps

kp <- NW$keep
knitr::kable(data.frame(From = kp$from, To = kp$to,
                        Strength = sprintf("%.3f", kp$strength),
                        Direction = sprintf("%.3f", kp$direction)),
  booktabs = TRUE, row.names = FALSE, caption =
  "All arcs retained by bootstrap model averaging over 500 resamples, with arc strength and direction confidence. The first block is setting, circumstance and the observed behaviour; the second is the nine endorsed items, which connect only to each other.")

ps <- readRDS("power_sim/network_power.rds")
pw <- do.call(rbind, lapply(ps, function(r) data.frame(
  Shift = r$D,
  `Chi-square` = sprintf("%.2f", r$fast[["chisq"]]),
  Bonferroni = sprintf("%.2f", r$fast[["bonf"]]),
  `Omnibus sum` = sprintf("%.2f", r$fast[["omni_sum"]]),
  `Omnibus max` = sprintf("%.2f", r$fast[["omni_max"]]),
  `Gate, then item` = sprintf("%.2f", r$fast[["omni_fu"]]),
  `Respondent bootstrap` = sprintf("%.2f", r$bn[["bn_ind"]]),
  `Fieldworker bootstrap` = sprintf("%.2f", r$bn[["bn_clu"]]),
  check.names = FALSE)))
knitr::kable(pw[, 1:6], booktabs = TRUE, row.names = FALSE, caption =
  sprintf("Rejection rate at the 5 per cent level over %d simulated surveys per row of shift in percentage points: the chi-square on the shifted item alone; Fisher on that item with Bonferroni over the nine; the single omnibus permutation test with the sum and with the maximum statistic; and the omnibus as a gate followed by the unadjusted test on the item. The first row is the size.", ps[[1]]$n_fast))

knitr::kable(pw[, c(1, 7, 8)], booktabs = TRUE, row.names = FALSE, caption =
  sprintf("Proportion of %d simulated surveys per row in which the network retained the arc from setting to the shifted item, with the bootstrap over respondents as above and over fieldworkers. The first row is the false-retention rate.", ps[[1]]$n_bn))

ps2 <- readRDS("power_sim/network_power2.rds")
rows <- c("B1", "B2", "B3", "C0.9", "C1.5")
p2 <- do.call(rbind, lapply(rows, function(r) { z <- ps2[[r]]
  data.frame(Scenario = if (substr(r, 1, 1) == "B") sprintf("Nine items, %s point%s", z$D, if (z$D == 1) "" else "s") else sprintf("No effect, cluster SD %.1f", z$tau),
             Bonferroni = sprintf("%.2f", z$fast[["bonf_any"]]),
             `Sum, resp.` = sprintf("%.2f", z$fast[["resp_sum"]]),
             `Max, resp.` = sprintf("%.2f", z$fast[["resp_max"]]),
             `Sum, field.` = sprintf("%.2f", z$fast[["clus_sum"]]),
             `Max, field.` = sprintf("%.2f", z$fast[["clus_max"]]),
             Network = if (is.null(z$bn)) "" else sprintf("%.2f", z$bn[["any"]]),
             check.names = FALSE) }))
knitr::kable(p2, booktabs = TRUE, row.names = FALSE, caption =
  sprintf("Rejection rate at the 5 per cent level over %d simulated surveys when all nine items shift together in the high-rise district, and when there is no setting effect but a fieldworker effect (the last two rows are sizes): Fisher on each item with Bonferroni over nine; the omnibus with the sum and the maximum statistic under a permutation of respondents and under a permutation of fieldworkers; and, where fitted, over %d surveys, the network retaining any arc from setting to an endorsed item.",
    ps2[["B1"]]$reps, ps2[["B1"]]$reps_bn))
