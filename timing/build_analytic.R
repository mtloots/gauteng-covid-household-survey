# Derives the analytic files from the study database (not included)

suppressPackageStartupMessages({library(openxlsx); library(dplyr)})

ODB <- "covid_odb.xlsx"
WTS <- "weights/Sample selection-weighting-results.xlsx"
SITES <- c("Melusi", "Atteridgeville", "Hillbrow")

d  <- read.xlsx(ODB, 1, startRow = 4)
nm <- names(d)
tv <- function(x) trimws(as.character(x))
blank <- function(x) { x[is.na(x) | x == "" | x == "0"] <- NA; x }

wa <- toupper(tv(d[["wantaiResult"]])); ro <- toupper(tv(d[["rocheResult"]]))
pos <- grepl("^POS", wa) | grepl("^POS", ro)
neg <- grepl("^NEG", wa) | grepl("^NEG", ro)
sero <- ifelse(pos, 1L, ifelse(neg, 0L, NA_integer_))

raw  <- d[["Visit.Date"]]
date <- as.Date(suppressWarnings(as.numeric(raw)), origin = "1899-12-30")
alt  <- as.Date(as.character(raw), format = "%d/%m/%Y")
date[is.na(date)] <- alt[is.na(date)]

site <- tv(d[[grep("^Site", nm)[1]]])
dwid <- blank(tv(d[["Dwelling.ID:"]]))
xy   <- paste(tv(d[["Latitude"]]), tv(d[["Longitude"]]))
one  <- tapply(dwid, xy, function(z) { u <- unique(na.omit(z)); if (length(u) == 1L) u else NA_character_ })
dwid <- ifelse(is.na(dwid), unname(one[xy]), dwid)

dwty <- blank(tv(d[["Dwelling.Type"]]))
sex  <- blank(tv(d[["8..Respondent.gender"]]))
reg  <- blank(tv(d[["Region.No"]]))
strm <- blank(tv(d[["Sample.Selection"]]))
ag   <- grep("^9\\(ii\\)", nm)
a1   <- suppressWarnings(as.numeric(d[[ag[1]]])); a2 <- suppressWarnings(as.numeric(d[[ag[2]]]))
age  <- ifelse(!is.na(a1) & a1 > 0, a1, ifelse(!is.na(a2) & a2 > 0, a2, NA_real_))

minor <- !is.na(age) & age < 18

determinate <- !is.na(sero) & site %in% SITES
enumerated  <- !is.na(date) | !is.na(wa) | !is.na(ro)
cadult <- blank(tv(d[[grep("Consent.obtained.from.Adult", nm)[1]]]))
cblood <- blank(tv(d[[grep("consent.to.a.blood.draw", nm)[1]]]))
FLOW <- list(
  enumerated  = sum(enumerated & (site %in% SITES | !is.na(sero))),
  n_dated     = sum(!is.na(date) & site %in% SITES),
  determinate = sum(determinate),
  positive    = sum(sero[determinate] == 1L),
  negative    = sum(sero[determinate] == 0L),
  sample_err  = sum(grepl("^Sample error", tv(d[["Sero_Result"]]))),
  consent_adult = NA_integer_,
  consent_blood = NA_integer_)
FLOW$consent_adult <- sum(enumerated & (site %in% SITES | !is.na(sero)) & cadult == "Agree", na.rm = TRUE)
FLOW$consent_blood <- sum(enumerated & (site %in% SITES | !is.na(sero)) & cblood == "Yes", na.rm = TRUE)

S <- data.frame(
  Site = site, VisitDate = date, Positive = sero, DwellingID = dwid,
  DwellingType = dwty, Sex = sex, Age = age, Region = reg, Stream = strm,
  stringsAsFactors = FALSE)[determinate & !minor, ]
FLOW$no_dated <- sum(is.na(S$VisitDate))
FLOW$minors     <- sum(determinate & !is.na(date) & minor)
FLOW$minor_rows <- which(minor)
S <- S[!is.na(S$VisitDate), ]
S <- S[order(S$DwellingID, S$VisitDate), ]
rownames(S) <- NULL
write.csv(S[, c("Site","VisitDate","Positive","DwellingID","DwellingType","Sex","Age","Region")],
          "sero_time.csv", row.names = FALSE, quote = FALSE, na = "")

wt <- read.xlsx(WTS, sheet = "Blood weighted")
wt$DU_ID <- trimws(wt$DU_ID)
du <- unique(wt[, c("DU_ID", "site4", "Blood_PP_Wgt1", "Blood_PP_Wgt2")])
stopifnot(!anyDuplicated(du$DU_ID))
A <- merge(S, du, by.x = "DwellingID", by.y = "DU_ID", all.x = FALSE)
names(A)[names(A) == "Blood_PP_Wgt1"] <- "w1"
names(A)[names(A) == "Blood_PP_Wgt2"] <- "w2"
names(A)[names(A) == "Stream"] <- "selection"
A <- A[order(A$DwellingID, A$VisitDate), ]
write.csv(A[, c("Site","VisitDate","Positive","DwellingID","DwellingType","Sex","Age","Region",
                "site4","selection","w1","w2")],
          "analysis_weighted.csv", row.names = FALSE, quote = FALSE, na = "")

qcol <- c(FaceMask = 107, Rooms = 141, OwnKitchen = 143, OwnToilet = 144, Electricity = 161,
          WaterSource = 162, Education = 166, Earning = 168, Grant = 173, CHWvisit = 185,
          Handwash = 227, Finances = 292)
N <- data.frame(Site = site, Serostatus = ifelse(sero == 1L, "Positive", "Negative"),
                Sex = sex, Age = age, VisitDate = date, stringsAsFactors = FALSE)
for (v in names(qcol)) N[[v]] <- tv(d[[qcol[[v]]]])
N <- N[determinate & !is.na(date) & !minor, ]
N$Age   <- cut(N$Age, c(0, 30, 45, 60, 120), labels = c("18-30", "31-45", "46-60", "60+"))
N$Rooms <- cut(suppressWarnings(as.numeric(N$Rooms)), c(0, 1, 2, 3, Inf),
               labels = c("1", "2", "3", "4+"))
yn <- function(x) ifelse(grepl("^yes", x, ignore.case = TRUE), "Yes",
                  ifelse(grepl("^no",  x, ignore.case = TRUE), "No", NA))
for (v in c("FaceMask","OwnKitchen","OwnToilet","Electricity","Earning","Grant","CHWvisit","Handwash"))
  N[[v]] <- yn(N[[v]])
N$WaterSource <- ifelse(grepl("dwelling|house", N$WaterSource, ignore.case = TRUE),
                        "PipedInDwelling", "SharedOrOther")
N$Education <- with(N, ifelse(grepl("Degree|Diploma after|Honours|Master|Doctor", Education, ignore.case = TRUE), "PostMatric",
                       ifelse(grepl("matric|NTC 3", Education, ignore.case = TRUE), "Matric",
                       ifelse(is.na(Education) | Education == "", NA, "BelowMatric"))))
N$Finances <- with(N, ifelse(grepl("comfortably|Nothing to worry", Finances), "Comfortable",
                      ifelse(grepl("Just getting", Finances), "JustGettingBy",
                      ifelse(grepl("poor|Poor", Finances), "Poor", NA))))
vd <- N$VisitDate; N$VisitDate <- NULL
N <- N %>% mutate(across(everything(), ~ factor(as.character(.x))))
keep <- complete.cases(N)
N <- droplevels(N[keep, ]); N$VisitDate <- vd[keep]
write.csv(N, "network_frame.csv", row.names = FALSE, quote = FALSE)

FLOW$no_lab   <- FLOW$enumerated - FLOW$determinate - FLOW$sample_err
FLOW$no_result <- NULL
FLOW$analytic  <- nrow(S)
FLOW$weighted  <- nrow(A)
FLOW$dwellings <- length(unique(A$DwellingID))
FLOW$frame     <- nrow(N)
saveRDS(FLOW, "flow.rds")

cat("=== participant flow, from", ODB, "===\n")
cat(sprintf("  respondents enumerated (a visit date or a laboratory record) : %d\n", FLOW$enumerated))
cat(sprintf("  of whom adult consent \"Agree\" / blood-draw consent \"Yes\"       : %d / %d\n",
            FLOW$consent_adult, FLOW$consent_blood))
cat(sprintf("  determinate serological result under the either-positive rule: %d (%d positive, %d negative)\n",
            FLOW$determinate, FLOW$positive, FLOW$negative))
cat(sprintf("  draws flagged as sample errors in the laboratory field       : %d\n", FLOW$sample_err))
cat(sprintf("  enumerated with no laboratory record                         : %d\n",
            FLOW$enumerated - FLOW$determinate - FLOW$sample_err))
cat(sprintf("  determinate but with no visit date                           : %d\n", FLOW$no_dated))
cat(sprintf("  determinate and dated, recorded age under 18 (excluded)      : %d\n", FLOW$minors))
cat(sprintf("  ANALYTIC SAMPLE (determinate result and a visit date, 18+)   : %d\n", nrow(S)))
cat(sprintf("  design-based frame (a dwelling weight)                       : %d in %d dwellings\n",
            nrow(A), length(unique(A$DwellingID))))
cat(sprintf("  complete-case network frame                                  : %d\n", nrow(N)))
cat("\nselection streams, distinct dwellings by stratum:\n")
kk <- determinate | TRUE
sdw <- unique(data.frame(dw = dwid, st = strm, si = site,
                         ty = dwty, stringsAsFactors = FALSE))
sdw <- sdw[!is.na(sdw$dw) & !is.na(sdw$st) & sdw$si %in% SITES, ]
sdw$stratum <- ifelse(sdw$si != "Atteridgeville", sdw$si,
                      ifelse(sdw$ty == "Backyard", "Atteridgeville_BY", "Atteridgeville_F"))
print(table(sdw$stratum, sdw$st))
cat("\nserology realised per stratum (the protocol's target was 750 each):\n")
A$stratum <- A$site4
print(table(A$site4))

