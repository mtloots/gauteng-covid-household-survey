# Builds the analysis frame

d <- read.csv("wash_analysis_sited.csv", stringsAsFactors = FALSE, na.strings = c("", "NA", "None"))
d$Site <- factor(d$Site, levels = c("Melusi", "Atteridgeville", "Hillbrow"))
d$mask_observed <- ifelse(is.na(d$obs_mask), NA, tolower(trimws(d$obs_mask)) == "yes")
d$mask_improper <- ifelse(is.na(d$obs_mask), NA, grepl("not wearing properly", d$obs_mask, fixed = TRUE))
yesno <- function(x) ifelse(is.na(x), NA, x == "Yes")
for (v in c("p_wash","p_face","p_mask","p_dist","p_home","p_cough","p_shake","p_sick","p_isolate"))
  d[[paste0(v, "_yes")]] <- yesno(d[[v]])
d$piped_in_dwelling <- ifelse(is.na(d$water_source), NA,
                              d$water_source == "Piped (tap) water in the dwelling/house")
d$flush_sewer <- ifelse(is.na(d$toilet), NA,
                        grepl("^Flush toilet connected to a public", d$toilet))
d$pit_latrine <- ifelse(is.na(d$toilet), NA, grepl("^Pit latrine", d$toilet))
d$in_kap <- !is.na(d$p_wash)
saveRDS(d, "wash.rds")
cat("rows", nrow(d), "| questionnaire respondents", sum(d$in_kap),
    "| with observed mask", sum(!is.na(d$mask_observed)), "\n")
print(table(d$Site, d$in_kap, dnn = c("site", "answered the battery")))
