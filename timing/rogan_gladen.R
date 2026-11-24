# Adjustment for test performance

suppressPackageStartupMessages(library(survey)); options(survey.lonely.psu = "adjust")

d <- read.csv("analysis_weighted.csv", stringsAsFactors = FALSE)
d <- d[!is.na(d$w1) & !is.na(d$Positive), ]
d$Site  <- factor(d$Site,  levels = c("Melusi", "Atteridgeville", "Hillbrow"))
d$site4 <- factor(d$site4, levels = c("Melusi","Atteridgeville_BY","Atteridgeville_F","Hillbrow"))
des <- svydesign(ids = ~DwellingID, strata = ~site4, weights = ~w1, data = d, nest = TRUE)

ap <- svyby(~Positive, ~Site, des, svymean)[, "Positive"]
names(ap) <- levels(d$Site)

rg <- function(p, sens, spec) (p + spec - 1) / (sens + spec - 1)
odds <- function(p) p / (1 - p)

grid <- expand.grid(sens = c(0.90, 0.93, 0.99, 0.995), spec = c(0.985, 0.99, 0.998, 1.0))
grid <- grid[grid$sens + grid$spec > 1, ]

res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  s <- grid$sens[i]; k <- grid$spec[i]
  adj <- pmin(pmax(rg(ap, s, k), 0), 1)
  data.frame(sens = s, spec = k,
             mel = adj[["Melusi"]], att = adj[["Atteridgeville"]], hil = adj[["Hillbrow"]],
             or_hil = odds(adj[["Hillbrow"]]) / odds(adj[["Melusi"]]),
             or_att = odds(adj[["Atteridgeville"]]) / odds(adj[["Melusi"]]),
             ordered_ok = adj[["Melusi"]] < adj[["Atteridgeville"]] &&
                          adj[["Atteridgeville"]] < adj[["Hillbrow"]])
}))

or_ap_hil <- odds(ap[["Hillbrow"]]) / odds(ap[["Melusi"]])
or_ap_att <- odds(ap[["Atteridgeville"]]) / odds(ap[["Melusi"]])

SENS_W <- 0.99; SPEC_W <- 0.99; SENS_R <- 0.995; SPEC_R <- 0.998
adm <- res$sens >= max(SENS_W, SENS_R) - 1e-12 & res$spec <= min(SPEC_W, SPEC_R) + 1e-12
low_sens <- res$sens <  max(SENS_W, SENS_R) - 1e-12
hi_spec  <- res$spec >  min(SPEC_W, SPEC_R) + 1e-12

RG <- list(
  ap        = round(100 * ap, 1),
  mel_rng   = sprintf("%.1f%% to %.1f%%", 100*min(res$mel), 100*max(res$mel)),
  att_rng   = sprintf("%.1f%% to %.1f%%", 100*min(res$att), 100*max(res$att)),
  hil_rng   = sprintf("%.1f%% to %.1f%%", 100*min(res$hil), 100*max(res$hil)),
  or_hil_ap = sprintf("%.1f", or_ap_hil),
  or_hil_rng= sprintf("%.1f to %.1f", min(res$or_hil), max(res$or_hil)),
  or_hil_lo = sprintf("%.1f", min(res$or_hil)),
  or_hil_hi = sprintf("%.1f", max(res$or_hil)),
  or_att_ap = sprintf("%.2f", or_ap_att),
  or_att_rng= sprintf("%.2f to %.2f", min(res$or_att), max(res$or_att)),
  all_ordered = all(res$ordered_ok),
  n_grid    = nrow(res),
  comp_sens_lo = sprintf("%.3f", max(SENS_W, SENS_R)),
  comp_spec_lo = sprintf("%.3f", max(0, SPEC_W + SPEC_R - 1)),
  comp_spec_hi = sprintf("%.3f", min(SPEC_W, SPEC_R)),
  spec_floor   = sprintf("%.3f", min(res$spec)),
  se_infl_adm  = paste(sprintf("%.3f", 1 / (res$sens[adm][order(res$spec[adm])] +
                                            res$spec[adm][order(res$spec[adm])] - 1)),
                       collapse = " and "),
  se_infl_max  = sprintf("%.3f", max(1 / (res$sens + res$spec - 1))),
  n_adm        = sum(adm),
  or_hil_adm_lo = sprintf("%.1f", min(res$or_hil[adm])),
  or_hil_adm_hi = sprintf("%.1f", max(res$or_hil[adm])),
  hil_adm_rng  = sprintf("%.1f to %.1f", 100*min(res$hil[adm]), 100*max(res$hil[adm])),
  or_hil_inadm_hi = sprintf("%.1f", max(res$or_hil[!adm])),
  n_low_sens     = sum(low_sens),
  n_hi_spec      = sum(hi_spec),
  or_hil_lowsens_hi = sprintf("%.1f", max(res$or_hil[low_sens])),
  or_hil_hispec_hi  = sprintf("%.1f", max(res$or_hil[hi_spec])),
  sens_inadm_rng = sprintf("%.0f to %.0f", 100*min(res$sens[low_sens]), 100*max(res$sens[low_sens])),
  spec_inadm_rng = sprintf("%.1f to %.0f", 100*min(res$spec[hi_spec]), 100*max(res$spec[hi_spec])),
  sens_rng  = sprintf("%.0f to %.1f", 100*min(res$sens), 100*max(res$sens)),
  spec_rng  = sprintf("%.1f to %.0f", 100*min(res$spec), 100*max(res$spec)),
  or_hil_worst = sprintf("%.1f", res$or_hil[which.min(res$sens + res$spec)]),
  grid      = res)
saveRDS(RG, "rogan_gladen.rds")

cat("apparent prevalence:", paste(names(RG$ap), RG$ap, collapse="  "), "\n")
cat("adjusted ranges over", RG$n_grid, "sens/spec combinations:\n")
cat("  Melusi        ", RG$mel_rng, "\n  Atteridgeville", RG$att_rng, "\n  Hillbrow      ", RG$hil_rng, "\n")
cat("headline OR apparent", RG$or_hil_ap, "-> adjusted", RG$or_hil_rng, "(all cells)\n")
cat("  composite bounds: sensitivity at least", RG$comp_sens_lo, " specificity", RG$comp_spec_lo,
    "to", RG$comp_spec_hi, "; grid floor", RG$spec_floor, "\n")
cat("  admissible cells:", RG$n_adm, "of", RG$n_grid, "-> OR", RG$or_hil_adm_lo, "to",
    RG$or_hil_adm_hi, "; high-rise level", RG$hil_adm_rng, "per cent\n")
cat("  cells below the sensitivity bound (", RG$sens_inadm_rng, " per cent), ", RG$n_low_sens,
    " of them, reach OR ", RG$or_hil_lowsens_hi, "\n", sep = "")
cat("  cells above the specificity bound (", RG$spec_inadm_rng, " per cent), ", RG$n_hi_spec,
    " of them, reach OR ", RG$or_hil_hispec_hi, "\n", sep = "")
cat("township OR apparent", RG$or_att_ap, "-> adjusted", RG$or_att_rng, "\n")
cat("ordering preserved in every cell:", RG$all_ordered, "\n")
