# Change in seroprevalence within each site


suppressMessages({library(sandwich); library(lmtest)})

d <- read.csv("sero_time.csv", stringsAsFactors = FALSE)
d$VisitDate <- as.Date(d$VisitDate)
d <- d[!is.na(d$Positive) & !is.na(d$VisitDate), ]
SITES <- c("Melusi", "Atteridgeville", "Hillbrow")
stopifnot(setequal(unique(d$Site), SITES))

wsrc <- read.csv("analysis_weighted.csv", stringsAsFactors = FALSE)
wsrc$VisitDate <- as.Date(wsrc$VisitDate)
key <- function(x) paste(x$Site, x$VisitDate, x$DwellingID, x$Sex, x$Age, sep = "|")
mi <- match(key(d), key(wsrc))
d$w1 <- wsrc$w1[mi]
stopifnot(sum(is.na(mi)) == nrow(d) - nrow(wsrc))
local({
  kw <- key(wsrc); dup <- unique(kw[duplicated(kw)])
  spread <- vapply(dup, function(k) diff(range(wsrc$w1[kw == k])), numeric(1))
  stopifnot(all(spread == 0))
})

fit1 <- function(x, form, wt = NULL, per = 4) {
  x$t <- as.numeric(x$VisitDate - min(x$VisitDate)) / 7
  if (is.null(wt)) {
    m <- glm(form, binomial, data = x)
  } else {
    x <- x[!is.na(x[[wt]]), ]
    x$t <- as.numeric(x$VisitDate - min(x$VisitDate)) / 7
    x$.w <- x[[wt]]
    m <- suppressWarnings(glm(form, binomial, data = x, weights = .w))
  }
  ct <- coeftest(m, vcov = vcovCL(m, cluster = x$DwellingID, type = "HC0"))
  b <- ct["t", 1]; se <- ct["t", 2]; p <- ct["t", 4]
  list(b = b, se = se, p = p, n = nrow(x), n_fit = nrow(m$model), span = max(x$t),
       nd = length(unique(x$DwellingID)),
       or = exp(per * b), lo = exp(per * (b - 1.96 * se)), hi = exp(per * (b + 1.96 * se)))
}

run <- function(form, wt = NULL) {
  setNames(lapply(SITES, function(s) fit1(d[d$Site == s, ], form, wt)), SITES)
}

crude <- run(Positive ~ t)
adj   <- run(Positive ~ t + Age + Sex)
wtd   <- run(Positive ~ t, "w1")

d$t <- ave(as.numeric(d$VisitDate), d$Site,
           FUN = function(v) (v - min(v)) / 7)
m_common <- glm(Positive ~ Site + t, binomial, d)
m_inter  <- glm(Positive ~ Site * t, binomial, d)
het <- lmtest::waldtest(m_common, m_inter,
                        vcov = vcovCL(m_inter, cluster = d$DwellingID, type = "HC0"),
                        test = "Chisq")
ct_common <- coeftest(m_common, vcov = vcovCL(m_common, cluster = d$DwellingID, type = "HC0"))

m_int <- glm(Positive ~ Site * t, binomial, d)
V_int <- vcovCL(m_int, cluster = d$DwellingID, type = "HC0")
ratio <- function(term) {
  b <- coef(m_int)[[term]]; se <- sqrt(V_int[term, term])
  sprintf("%.2f (95%% CI %.2f to %.2f)", exp(4 * b),
          exp(4 * (b - 1.96 * se)), exp(4 * (b + 1.96 * se)))
}

quadp <- function(s) {
  x <- d[d$Site == s, ]; x$t <- as.numeric(x$VisitDate - min(x$VisitDate)) / 7
  m <- glm(Positive ~ t + I(t^2), binomial, x)
  p <- coeftest(m, vcov = vcovCL(m, cluster = x$DwellingID, type = "HC0"))["I(t^2)", 4]
  if (p < 0.001) "< 0.001" else sprintf("%.3f", p)
}
thirds <- function(s) {
  x <- d[d$Site == s, ]; x$t <- as.numeric(x$VisitDate - min(x$VisitDate)) / 7
  q <- quantile(x$t, c(1/3, 2/3))
  x$g <- ifelse(x$t <= q[1], "first", ifelse(x$t >= q[2], "last", NA))
  y <- x[!is.na(x$g), ]; y$g <- factor(y$g, c("first", "last"))
  m <- glm(Positive ~ g, binomial, y)
  ct <- coeftest(m, vcov = vcovCL(m, cluster = y$DwellingID, type = "HC0"))
  sprintf("%.2f (95%% CI %.2f to %.2f)", exp(ct[2, 1]),
          exp(ct[2, 1] - 1.96 * ct[2, 2]), exp(ct[2, 1] + 1.96 * ct[2, 2]))
}

fmt <- function(f) sprintf("%.2f (95%% CI %.2f to %.2f)", f$or, f$lo, f$hi)
pv  <- function(p) if (p < 0.001) "< 0.001" else sprintf("%.3f", p)

WS <- list(
  crude = crude, adj = adj, wtd = wtd,
  txt   = setNames(lapply(crude, fmt), SITES),
  txt_adj = setNames(lapply(adj, fmt), SITES),
  txt_wtd = setNames(lapply(wtd, fmt), SITES),
  p     = setNames(lapply(crude, function(f) pv(f$p)), SITES),
  n     = setNames(lapply(crude, function(f) f$n), SITES),
  nd    = setNames(lapply(crude, function(f) f$nd), SITES),
  span  = setNames(lapply(crude, function(f) sprintf("%.0f", f$span)), SITES),
  het_p = pv(het$`Pr(>Chisq)`[2]),
  common_or = sprintf("%.2f", exp(4 * ct_common["t", 1])),
  common_lo = sprintf("%.2f", exp(4 * (ct_common["t", 1] - 1.96 * ct_common["t", 2]))),
  common_hi = sprintf("%.2f", exp(4 * (ct_common["t", 1] + 1.96 * ct_common["t", 2]))),
  n_adj  = setNames(lapply(adj, function(f) f$n_fit), SITES),
  n_wtd  = setNames(lapply(wtd, function(f) f$n_fit), SITES),
  rat_hill = ratio("SiteHillbrow:t"),
  rat_mel  = ratio("SiteMelusi:t"),
  q  = setNames(lapply(SITES, quadp), SITES),
  t3 = setNames(lapply(SITES, thirds), SITES),
  all_above_one = all(vapply(crude, function(f) f$lo > 1, logical(1))))
stopifnot(all(vapply(WS$t3, function(z) as.numeric(sub(" .*", "", z)) > 1, logical(1))))

saveRDS(WS, "within_site.rds")

cat("WITHIN-SITE TIME TRENDS, odds ratio per 4 weeks, cluster-robust on dwelling\n\n")
for (s in SITES)
  cat(sprintf("  %-16s n=%4d dwellings=%4d span=%2s wk   crude %s  p %s\n",
              s, WS$n[[s]], WS$nd[[s]], WS$span[[s]], WS$txt[[s]], WS$p[[s]]))
cat("\n  adjusted for age and sex\n")
for (s in SITES) cat(sprintf("  %-16s %s\n", s, WS$txt_adj[[s]]))
cat("\n  design-weighted\n")
for (s in SITES) cat(sprintf("  %-16s %s\n", s, WS$txt_wtd[[s]]))
cat(sprintf("\n  common within-site slope   %s (95%% CI %s to %s) per 4 weeks\n",
            WS$common_or, WS$common_lo, WS$common_hi))
cat(sprintf("  heterogeneity across sites p = %s\n", WS$het_p))
cat(sprintf("  every site's interval excludes 1: %s\n", WS$all_above_one))

SUB <- local({
  r <- d[!is.na(d$Region) & d$Region != "", ]
  out <- list(n_rec = nrow(r), n_tot = nrow(d),
              hill_rec = sum(r$Site == "Hillbrow"))
  for (s in c("Melusi", "Atteridgeville")) {
    x <- r[r$Site == s, ]
    x$t <- as.numeric(x$VisitDate - min(x$VisitDate)) / 7
    x$Region <- factor(x$Region)
    keep <- names(which(tapply(x$t, x$Region, function(v) diff(range(v))) >= 4))
    y <- x[x$Region %in% keep, ]; y$Region <- droplevels(y$Region)
    g <- function(f) {
      m <- glm(f, binomial, data = y)
      ct <- coeftest(m, vcov = vcovCL(m, cluster = y$DwellingID, type = "HC0"))
      list(or = exp(4 * ct["t", 1]),
           lo = exp(4 * (ct["t", 1] - 1.96 * ct["t", 2])),
           hi = exp(4 * (ct["t", 1] + 1.96 * ct["t", 2])), p = ct["t", 4])
    }
    out[[s]] <- list(n = nrow(y), areas = nlevels(y$Region),
                     plain = g(Positive ~ t), fe = g(Positive ~ t + Region))
  }
  out
})
fmt2 <- function(g) sprintf("%.2f (95%% CI %.2f to %.2f)", g$or, g$lo, g$hi)
WS$sub <- SUB
WS$sub_txt <- list(
  Melusi         = fmt2(SUB$Melusi$plain),
  Atteridgeville = fmt2(SUB$Atteridgeville$plain),
  Melusi_fe         = fmt2(SUB$Melusi$fe),
  Atteridgeville_fe = fmt2(SUB$Atteridgeville$fe))
stopifnot(SUB$hill_rec == 0)
saveRDS(WS, "within_site.rds")

cat("\nSUB-AREA SUBSET, the alternative the supplement already names\n")
cat(sprintf("  sub-area recorded for %d of %d respondents, and for %d in the high-rise district\n",
            SUB$n_rec, SUB$n_tot, SUB$hill_rec))
for (s in c("Melusi", "Atteridgeville"))
  cat(sprintf("  %-16s n=%4d areas=%2d   plain %s   with sub-area terms %s\n",
              s, SUB[[s]]$n, SUB[[s]]$areas, fmt2(SUB[[s]]$plain), fmt2(SUB[[s]]$fe)))
