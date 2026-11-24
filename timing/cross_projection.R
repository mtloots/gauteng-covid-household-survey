# Cross-projection of the site and time effects


suppressMessages({library(sandwich); library(lmtest)})

d <- read.csv("sero_time.csv", stringsAsFactors = FALSE)
d$VisitDate <- as.Date(d$VisitDate)
d <- d[!is.na(d$Positive) & !is.na(d$VisitDate), ]
SITES <- c("Melusi", "Atteridgeville", "Hillbrow")
LAB   <- c(Melusi = "informal settlement", Atteridgeville = "formal township",
           Hillbrow = "high-rise district")
OUT <- character(0)
say <- function(...) { s <- sprintf(...); cat(s, "\n"); OUT <<- c(OUT, s) }

ORIGIN <- min(d$VisitDate)
d$t <- as.numeric(d$VisitDate - ORIGIN) / 7
fits <- lapply(SITES, function(s) {
  x <- d[d$Site == s, ]
  m <- glm(Positive ~ t, binomial, x)
  V <- vcovCL(m, cluster = x$DwellingID, type = "HC0")
  list(site = s, m = m, V = V, lo = min(x$t), hi = max(x$t), n = nrow(x),
       d0 = min(x$VisitDate), d1 = max(x$VisitDate))
})
names(fits) <- SITES

say("CROSS-PROJECTION OF THE WITHIN-SITE TRENDS")
say("")
say("Each site's own logistic trend in calendar time, dwelling-clustered, then read at a common date.")
say("Origin %s. Windows:", format(ORIGIN))
for (f in fits)
  say("  %-20s %s to %s  (weeks %.0f to %.0f, n = %d)",
      LAB[[f$site]], format(f$d0), format(f$d1), f$lo, f$hi, f$n)

pred <- function(f, tt) {
  b <- unname(coef(f$m)); p <- b[1] + b[2] * tt
  se <- sqrt(f$V[1,1] + tt^2 * f$V[2,2] + 2 * tt * f$V[1,2])
  unname(c(fit = p, lo = p - 1.96 * se, hi = p + 1.96 * se))
}
inv <- function(z) 100 / (1 + exp(-z))

med <- sapply(SITES, function(s) median(d$t[d$Site == s]))
t_tsh <- mean(c(med[["Melusi"]], med[["Atteridgeville"]]))
t_hil <- med[["Hillbrow"]]
say("")
say("Median visit week by site (this is where each site's respondents actually sit in time):")
for (s in SITES) say("  %-20s week %.1f  (%s)", LAB[[s]], med[[s]], format(ORIGIN + med[[s]] * 7))
for (nm in c("Tshwane sites' median visit date", "high-rise district's median visit date")) {
  tt <- if (grepl("Tshwane", nm)) t_tsh else t_hil
  say("")
  say("=== all three sites read at the %s, %s ===", nm, format(ORIGIN + tt * 7))
  say("  site                  seroprevalence (95%% CI)      projection")
  for (s in SITES) {
    f <- fits[[s]]; p <- pred(f, tt)
    q <- quantile(d$t[d$Site == s], c(0.05, 0.95))
    dist <- if (tt < q[1]) sprintf("%.0f wk before its middle 90%%", q[1] - tt)
            else if (tt > q[2]) sprintf("%.0f wk after its middle 90%%", tt - q[2])
            else "within its middle 90%"
    say("  %-20s  %5.1f%%  (%4.1f to %5.1f)      %s",
        LAB[[s]], inv(p[1]), inv(p[2]), inv(p[3]), dist)
  }
  fh <- fits$Hillbrow; fm <- fits$Melusi
  ph <- pred(fh, tt); pm <- pred(fm, tt)
  lor <- ph[1] - pm[1]
  se  <- sqrt((fh$V[1,1] + tt^2*fh$V[2,2] + 2*tt*fh$V[1,2]) +
              (fm$V[1,1] + tt^2*fm$V[2,2] + 2*tt*fm$V[1,2]))
  say("  high-rise against informal settlement at this date: odds ratio %.2f (95%% CI %.2f to %.2f)",
      exp(lor), exp(lor - 1.96*se), exp(lor + 1.96*se))
}

say("")
say("=== for comparison, as measured, each site at its own window ===")
ph <- mean(d$Positive[d$Site == "Hillbrow"]); pm <- mean(d$Positive[d$Site == "Melusi"])
say("  crude high-rise %.1f%% against informal settlement %.1f%%, odds ratio %.2f",
    100*ph, 100*pm, (ph/(1-ph))/(pm/(1-pm)))
say("")
say("The gap between the crude odds ratio and the common-time one is the timing effect, arrived at")
say("from the opposite direction to the paper's shared-trend adjustment: this uses each site's OWN")
say("slope and no shared trend at all.")

CP <- list()
for (nm in c("tsh", "hil")) {
  tt <- if (nm == "tsh") t_tsh else t_hil
  fh <- fits$Hillbrow; fm <- fits$Melusi
  ph <- pred(fh, tt); pm <- pred(fm, tt)
  lor <- ph[1] - pm[1]
  se  <- sqrt((fh$V[1,1] + tt^2*fh$V[2,2] + 2*tt*fh$V[1,2]) +
              (fm$V[1,1] + tt^2*fm$V[2,2] + 2*tt*fm$V[1,2]))
  CP[[nm]] <- list(
    date = format(ORIGIN + tt * 7, "%d %B"),
    or   = sprintf("%.2f (95%% CI %.2f to %.2f)", exp(lor), exp(lor - 1.96*se), exp(lor + 1.96*se)),
    or_pt = exp(lor),
    prev = setNames(lapply(SITES, function(s) sprintf("%.0f", inv(pred(fits[[s]], tt)[1]))), SITES),
    carried = setNames(lapply(SITES, function(s) {
      q <- quantile(d$t[d$Site == s], c(0.05, 0.95))
      if (tt < q[1]) sprintf("%.0f", q[1] - tt) else if (tt > q[2]) sprintf("%.0f", tt - q[2]) else "0"
    }), SITES))
}
for (nm in c("tsh", "hil")) {
  tt <- if (nm == "tsh") t_tsh else t_hil
  CP[[nm]]$past_last  <- setNames(lapply(SITES, function(s) sprintf("%.0f", max(0, tt - fits[[s]]$hi))), SITES)
  CP[[nm]]$last       <- setNames(lapply(SITES, function(s) format(fits[[s]]$d1, "%d %B")), SITES)
  CP[[nm]]$inside_all <- all(vapply(SITES, function(s) tt >= fits[[s]]$lo && tt <= fits[[s]]$hi, logical(1)))
}
CP$tsh$n_hill           <- fits$Hillbrow$n
CP$tsh$n_hill_before    <- sum(d$t[d$Site == "Hillbrow"] < t_tsh)
CP$tsh$hill_last_before <- format(max(d$VisitDate[d$Site == "Hillbrow" & d$t < t_tsh]), "%d %B")

qf <- lapply(SITES, function(s) glm(Positive ~ t + I(t^2), binomial, d[d$Site == s, ]))
names(qf) <- SITES
CP$quad <- list(
  tsh_or = sprintf("%.2f", exp(unname(predict(qf$Hillbrow, data.frame(t = t_tsh)) -
                                      predict(qf$Melusi,   data.frame(t = t_tsh))))),
  hil_or = sprintf("%.2f", exp(unname(predict(qf$Hillbrow, data.frame(t = t_hil)) -
                                      predict(qf$Melusi,   data.frame(t = t_hil))))))

CP$med <- setNames(lapply(SITES, function(s) format(ORIGIN + med[[s]] * 7, "%d %B")), SITES)
CP$mid <- setNames(lapply(SITES, function(s)
  format(fits[[s]]$d0 + (fits[[s]]$d1 - fits[[s]]$d0) / 2, "%d %B")), SITES)
CP$tsh$pooled <- format(median(d$VisitDate[d$Site %in% c("Melusi", "Atteridgeville")]), "%d %B")

CP$crude <- sprintf("%.2f", (mean(d$Positive[d$Site=="Hillbrow"])/(1-mean(d$Positive[d$Site=="Hillbrow"]))) /
                            (mean(d$Positive[d$Site=="Melusi"])/(1-mean(d$Positive[d$Site=="Melusi"]))))
saveRDS(CP, "cross_projection.rds")
