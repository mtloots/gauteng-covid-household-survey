# Refusal and non-contact at dwelling level


suppressPackageStartupMessages(library(openxlsx))

src <- "bs_refused.xlsx"
stopifnot(file.exists(src))

d <- read.xlsx(src, 1, detectDates = TRUE)

FIELD_START <- as.Date("2021-03-24")
FIELD_END   <- as.Date("2021-10-22")

dt  <- as.Date(d$bs_visit_date)
lat <- suppressWarnings(as.numeric(d$gps_coordinates__Latitude))
pre <- toupper(substr(d$gti_id_1, 1, 1))

code_tab <- table(pre, d$bs_site)
lat_mean <- tapply(lat, d$bs_site, mean, na.rm = TRUE)
map <- c("100" = "Atteridgeville", "110" = "Hillbrow", "120" = "Melusi")
site <- unname(map[as.character(d$bs_site)])

inwin <- !is.na(dt) & dt >= FIELD_START & dt <= FIELD_END

sero       <- read.csv("sero_time.csv", stringsAsFactors = FALSE)
last_enrol <- tapply(as.Date(sero$VisitDate), sero$Site, max)
after_last <- inwin & !is.na(site) & as.numeric(dt) > last_enrol[site]

NR <- list(
  src            = basename(src),
  visits_all     = nrow(d),
  dwell_all      = length(unique(d$dwelling_id)),
  date_lo        = min(dt, na.rm = TRUE),
  date_hi        = max(dt, na.rm = TRUE),
  n_after        = sum(!is.na(dt) & dt > FIELD_END),
  n_nodate       = sum(is.na(dt)),
  visits_win     = sum(inwin),
  dwell_win      = length(unique(d$dwelling_id[inwin])),
  by_site_win    = table(factor(site[inwin], levels = c("Atteridgeville", "Melusi", "Hillbrow"))),
  last_enrol         = as.Date(last_enrol, origin = "1970-01-01"),
  after_last_by_site = table(factor(site[after_last],
                                    levels = c("Atteridgeville", "Melusi", "Hillbrow"))),
  by_site_all    = table(factor(site, levels = c("Atteridgeville", "Melusi", "Hillbrow"))),
  code_prefix    = code_tab,
  lat_mean       = round(lat_mean, 3),
  months         = table(format(dt, "%Y-%m"))
)

saveRDS(NR, "nonresponse.rds")

sink("nonresponse_log.txt")
cat("source file:", NR$src, "\n")
cat("visits:", NR$visits_all, " dwellings:", NR$dwell_all, "\n")
cat("visit dates:", format(NR$date_lo), "to", format(NR$date_hi), "\n")
cat("after", format(FIELD_END), ":", NR$n_after, "  no date:", NR$n_nodate, "\n")
cat("inside", format(FIELD_START), "to", format(FIELD_END), ":", NR$visits_win,
    "visits at", NR$dwell_win, "dwellings\n")
cat("by site, inside the window:\n"); print(NR$by_site_win)
cat("by site, whole file:\n"); print(NR$by_site_all)
cat("dwelling-identifier prefix by bs_site code:\n"); print(NR$code_prefix)
cat("mean GPS latitude by bs_site code:\n"); print(NR$lat_mean)
cat("visits by calendar month:\n"); print(NR$months)
sink()
