# Adds dwelling type to the analysis frame

suppressMessages(library(openxlsx))
od <- read.xlsx("covid_odb_frozen_2026-09-04.xlsx", 1, startRow = 4); nm <- names(od)
clean <- function(x) ifelse(is.na(x), "", trimws(as.character(x)))
O <- data.frame(
  dw   = clean(od[[grep("Dwelling.ID", nm)[1]]]),
  g    = clean(od[[grep("Respondent.gender", nm)[1]]]),
  q3   = clean(od[["3..Is.respondent.wearing.a.face.mask?"]]),
  kap  = !is.na(od[["44c..Wearing.a.face.mask.or.scarf.when.outside"]]),
  age  = suppressWarnings(as.numeric(od[[grep("^9\\(ii\\)", nm)[1]]])),
  obs  = clean(od[["dwelling.Username"]]),
  date = as.Date(suppressWarnings(as.numeric(od[["Visit.Date"]])), origin = "1899-12-30"),
  cons = clean(od[["1..Consent.obtained.from.Adult?"]]),
  stringsAsFactors = FALSE)
O$obs[O$obs == ""] <- NA
O$cons[O$cons == ""] <- NA

d <- readRDS("wash.rds")
d$Observer_key <- NA_character_; d$VisitDate_key <- as.Date(NA); d$consent_key <- NA_character_
key_d <- paste(clean(d$DwellingID), clean(d$gender), clean(d$obs_mask))
key_o <- paste(O$dw, O$g, O$q3)

kap_rows <- which(O$kap); used <- logical(nrow(O))
for (i in which(d$in_kap)) {
  j <- kap_rows[O$dw[kap_rows] == clean(d$DwellingID[i]) & !used[kap_rows]]
  if (length(j) > 1) j <- j[key_o[j] == key_d[i]]
  if (length(j) > 1) j <- j[1]
  if (length(j) == 1) { d$Observer_key[i] <- O$obs[j]; d$VisitDate_key[i] <- O$date[j]
                       d$consent_key[i] <- O$cons[j]; used[j] <- TRUE }
}
n_k <- sum(d$in_kap); m_k <- sum(d$in_kap & !is.na(d$VisitDate_key))
cat("questionnaire respondents key-matched:", m_k, "of", n_k, "\n")
stopifnot(all(!is.na(d$VisitDate_key[d$in_kap & !is.na(d$mask_observed) & !is.na(d$p_mask_yes)])))

oth <- which(!d$in_kap & !is.na(d$mask_observed))
key_d2 <- paste(key_d, ifelse(is.na(d$age), "", d$age)); key_o2 <- paste(key_o, ifelse(is.na(O$age), "", O$age))
uo <- names(which(table(key_o2[!O$kap & O$q3 != ""]) == 1)); ud <- names(which(table(key_d2[oth]) == 1))
for (i in oth) if (key_d2[i] %in% ud && key_d2[i] %in% uo) {
  j <- which(key_o2 == key_d2[i] & !O$kap & O$q3 != "")
  d$Observer_key[i] <- O$obs[j]; d$VisitDate_key[i] <- O$date[j]; d$consent_key[i] <- O$cons[j]
}
cat("other observed rows key-matched:", sum(!is.na(d$VisitDate_key[oth])), "of", length(oth), "\n")

Oi <- od[!is.na(od$Repeat.Instrument) & od$Repeat.Instrument == "Individual Survey", ]
stopifnot(nrow(Oi) == nrow(d),
          identical(clean(d$DwellingID), clean(Oi[["Dwelling.ID:"]])),
          identical(clean(d$obs_mask),   clean(Oi[["3..Is.respondent.wearing.a.face.mask?"]])),
          identical(clean(d$gender),     clean(Oi[[grep("Respondent.gender", nm)[1]]])))
d$Observer  <- ifelse(clean(Oi[["dwelling.Username"]]) == "", NA_character_,
                      clean(Oi[["dwelling.Username"]]))
d$VisitDate <- as.Date(suppressWarnings(as.numeric(Oi[["Visit.Date"]])), origin = "1899-12-30")
d$consent   <- ifelse(clean(Oi[["1..Consent.obtained.from.Adult?"]]) == "", NA_character_,
                      clean(Oi[["1..Consent.obtained.from.Adult?"]]))
ag <- function(a, b) { k <- !is.na(a); sum(k & (is.na(b) | a != b)) }
n_mis <- c(observer = ag(d$Observer_key, d$Observer),
           date     = ag(d$VisitDate_key, d$VisitDate),
           consent  = ag(d$consent_key, d$consent))
cat("key-matched rows disagreeing with the positional read:\n"); print(n_mis)
if (any(n_mis > 0)) stop("the key match and the positional read disagree")
cat(sprintf("key match resolved %d rows, all in agreement; positional read resolves %d dates and %d fieldworkers\n",
            sum(!is.na(d$VisitDate_key)), sum(!is.na(d$VisitDate)), sum(!is.na(d$Observer))))
d$Observer[is.na(d$Observer)]   <- d$Observer_key[is.na(d$Observer)]
d$VisitDate[is.na(d$VisitDate)] <- d$VisitDate_key[is.na(d$VisitDate)]
d$consent[is.na(d$consent)]     <- d$consent_key[is.na(d$consent)]
d$Observer_key <- NULL; d$VisitDate_key <- NULL; d$consent_key <- NULL
cat("observed individuals left undated:", sum(!is.na(d$mask_observed) & is.na(d$VisitDate)), "\n")

fr <- d$in_kap & !is.na(d$mask_observed) & !is.na(d$p_mask_yes)
stopifnot(all(!is.na(d$VisitDate[fr])))
if (!all(d$consent[fr] == "Agree"))
  stop(sprintf("analysis frame carries %d non-agreeing consent entries",
               sum(d$consent[fr] != "Agree")))
cat("analysis-frame respondents on an agreeing consent row:", sum(fr), "\n")
print(tapply(d$Observer[d$in_kap], d$Site[d$in_kap], function(x) length(unique(na.omit(x)))))
cat("fieldworkers over all records, by setting:\n")
print(tapply(d$Observer, d$Site, function(x) length(unique(na.omit(x)))))
cat("consent values among rows with an observed mask:\n")
print(table(d$consent[!is.na(d$mask_observed)], useNA = "ifany"))
cat("observed rows recording a decline:",
    sum(!is.na(d$mask_observed) & !is.na(d$consent) & d$consent == "Decline"), "\n")

agecol <- grep("^9\\(ii\\)", nm)
stopifnot(length(agecol) == 2)
a1 <- suppressWarnings(as.numeric(Oi[[agecol[1]]])); a2 <- suppressWarnings(as.numeric(Oi[[agecol[2]]]))
dob <- as.Date(suppressWarnings(as.numeric(Oi[["9(i)..Date.of.Birth"]])), origin = "1899-12-30")
stopifnot(all(a1[!is.na(a1) & !is.na(a2)] == a2[!is.na(a1) & !is.na(a2)]), all(is.na(a2) <= is.na(a1)))
yrs <- as.numeric(d$VisitDate - dob) / 365.25; kk <- !is.na(yrs) & !is.na(a2)
stopifnot(sum(kk) > 2000, all(abs(yrs[kk] - a2[kk]) < 1))
stopifnot(identical(suppressWarnings(as.numeric(d$age)), a1))
d$age_filled <- a2
cat("age_filled recorded on", sum(!is.na(d$age_filled)), "rows;", sum(!is.na(d$age_filled) & is.na(d$age)),
    "of them from the date of birth\n")
q21 <- grep("^21\\.\\.What", nm); stopifnot(length(q21) == 13)
ck <- sapply(q21, function(i) !is.na(Oi[[i]]) & trimws(as.character(Oi[[i]])) == "Checked")
colnames(ck) <- sub("\\)$", "", sub(".*choice=", "", nm[q21]))
iF <- grep("^Flush.toilet.connected.to.a.public", colnames(ck)); iP <- grep("^Pit.latrine", colnames(ck))
iN <- which(colnames(ck) == "None"); stopifnot(length(iF) == 1, length(iP) == 2, length(iN) == 1)
d$san_answered <- rowSums(ck) > 0
d$san_none  <- ck[, iN]
d$san_flush <- ifelse(d$san_answered, ck[, iF], NA)
d$san_pit   <- ifelse(d$san_answered, rowSums(ck[, iP, drop = FALSE]) > 0, NA)
wcol <- grep("^25\\.", nm); stopifnot(length(wcol) == 1)
w25 <- trimws(as.character(Oi[[wcol]])); w25[w25 == ""] <- NA
d$piped_yard_or_dwelling <- ifelse(is.na(w25), NA, w25 %in% c("Piped (tap) water in the dwelling/house", "Piped (tap) water in yard"))
stopifnot(identical(d$piped_in_dwelling, ifelse(is.na(w25), NA, w25 == "Piped (tap) water in the dwelling/house")))
hcol <- grep("^47\\.\\.Is.there.a.nearby", nm); stopifnot(length(hcol) == 1)
h47 <- trimws(as.character(Oi[[hcol]])); h47[h47 == ""] <- NA
d$hw_nearby <- ifelse(is.na(h47), NA, h47 == "Yes")
saveRDS(d, "wash.rds")
cat("wash.rds rewritten with Observer, VisitDate, age_filled, sanitation, water and handwashing-place columns\n")
