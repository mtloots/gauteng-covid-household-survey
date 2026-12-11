# Design analysis of the sampling streams

suppressMessages(library(openxlsx))
d  <- read.xlsx("covid_odb.xlsx", 1, startRow = 4); nm <- names(d)
adult_ok <- !(seq_len(nrow(d)) %in% readRDS("flow.rds")$minor_rows)
site <- d[[grep("^Site", nm)[1]]]; ss <- d[["Sample.Selection"]]
W  <- grepl("^POS", toupper(trimws(as.character(d[["wantaiResult"]]))))
Rr <- grepl("^POS", toupper(trimws(as.character(d[["rocheResult"]]))))
Wn <- grepl("^NEG", toupper(trimws(as.character(d[["wantaiResult"]]))))
Rn <- grepl("^NEG", toupper(trimws(as.character(d[["rocheResult"]]))))
sero <- ifelse(W | Rr, "Positive", ifelse(Wn | Rn, "Negative", NA))
date <- as.Date(suppressWarnings(as.numeric(d[["Visit.Date"]])), origin = "1899-12-30")
date_alt <- as.Date(as.character(d[["Visit.Date"]]), format = "%d/%m/%Y")
date[is.na(date)] <- date_alt[is.na(date)]
dw <- d[[grep("Dwelling.ID", nm)[1]]]; ea <- d[["EA.Code"]]
k <- sero %in% c("Positive","Negative") & site %in% c("Atteridgeville","Melusi","Hillbrow") &
     !is.na(ss) & !is.na(date) & ss %in% c("Sample","Oversample","Additional 100") & adult_ok
D <- data.frame(site = factor(site[k], c("Melusi","Atteridgeville","Hillbrow")),
                pos = as.integer(sero[k] == "Positive"),
                ss  = factor(ss[k], c("Sample","Oversample","Additional 100")),
                date = date[k], dw = dw[k], ea = ea[k])
res <- list(n = nrow(D), tab = table(D$site, D$ss),
            med = tapply(D$date, D$ss, median),
            med_txt = sapply(split(D$date, D$ss), function(x) format(median(x), "%d %B")),
            n_dw_sample = length(unique(D$dw[D$ss == "Sample"])), n_dw = length(unique(D$dw)),
            prev_all  = 100*tapply(D$pos, D$site, mean),
            prev_samp = 100*tapply(D$pos[D$ss=="Sample"], D$site[D$ss=="Sample"], mean),
            n_samp = table(D$site[D$ss=="Sample"]))
blank <- function(x) { x[is.na(x) | x == "" | x == "0"] <- NA; x }
dwa <- blank(as.character(dw)); ssa <- blank(as.character(ss))
sia <- blank(as.character(site)); tya <- blank(as.character(d[["Dwelling.Type"]]))
kd  <- !is.na(dwa) & !is.na(ssa)
first1 <- function(v) tapply(v[kd], dwa[kd], function(z) { u <- unique(na.omit(z)); if (length(u)) u[1] else NA })
Sd <- first1(ssa); Si <- first1(sia); Ti <- first1(tya)
st4 <- ifelse(is.na(Si), NA, ifelse(Si != "Atteridgeville", Si,
       ifelse(!is.na(Ti) & Ti == "Backyard", "Atteridgeville_BY", "Atteridgeville_F")))
res$dw_stream  <- table(Sd)
res$dw_str4    <- table(st4, Sd)
res$dw_sample_per_stratum <- sort(unique(res$dw_str4[, "Sample"]))
res$dw_hill_addl <- unname(res$dw_str4["Hillbrow", "Additional 100"])
res$dw_over_hill <- unname(res$dw_str4["Hillbrow", "Oversample"])
kr <- sero %in% c("Positive","Negative") & site %in% c("Atteridgeville","Melusi","Hillbrow") & !is.na(date) &
      adult_ok
str4r <- ifelse(site[kr] != "Atteridgeville", site[kr],
         ifelse(!is.na(tya[kr]) & tya[kr] == "Backyard", "Atteridgeville_BY", "Atteridgeville_F"))
res$realised <- table(factor(str4r, c("Melusi","Atteridgeville_BY","Atteridgeville_F","Hillbrow")))
res$target   <- 750L
res$hill_addl_db <- round(100 * mean(ssa[kr & site == "Hillbrow"] == "Additional 100", na.rm = TRUE))
res$addl_pct_db  <- round(100 * mean(ssa[kr] == "Additional 100", na.rm = TRUE))

or_ci <- function(m, i) { ci <- suppressMessages(confint(m, parm = i))
  sprintf("%.2f (95%% CI %.2f to %.2f)", exp(coef(m)[i]), exp(ci[1]), exp(ci[2])) }
res$or_pooled <- or_ci(glm(pos ~ site, binomial, D), "siteHillbrow")
P <- D[D$ss == "Sample", ]
res$or_sample <- or_ci(glm(pos ~ site, binomial, P), "siteHillbrow")
Q <- P[P$site != "Hillbrow", ]; Q$site <- droplevels(Q$site)
mC <- glm(pos ~ site, binomial, Q)
res$or_clean <- or_ci(mC, "siteAtteridgeville"); res$n_clean <- nrow(Q)
res$dates_clean <- sapply(split(Q$date, Q$site), function(x) format(median(x), "%d %B"))
X <- model.matrix(mC); r <- Q$pos - fitted(mC); w <- fitted(mC)*(1-fitted(mC))
bread <- solve(t(X) %*% (X * w))
sc <- rowsum(X * r, Q$dw)
meat <- t(sc) %*% sc
Vc <- bread %*% meat %*% bread
b <- coef(mC)[2]; se <- sqrt(Vc[2,2])
res$or_clean_dw <- sprintf("%.2f (95%% CI %.2f to %.2f)", exp(b), exp(b-1.96*se), exp(b+1.96*se))
res$n_dw_clean <- length(unique(Q$dw))
res$ks_clean_p <- suppressWarnings(ks.test(as.numeric(Q$date[Q$site == "Melusi"]),
                                           as.numeric(Q$date[Q$site == "Atteridgeville"]))$p.value)
Q$wk <- factor(format(Q$date, "%G-W%V"))
mCw <- glm(pos ~ site + wk, binomial, Q)
res$or_clean_wk <- or_ci(mCw, "siteAtteridgeville")
a <- glm(pos ~ site + date, binomial, D); b2 <- glm(pos ~ site + date + ss, binomial, D)
an <- anova(a, b2, test = "Chisq")
res$str_dev <- an$Deviance[2]; res$str_p <- an$`Pr(>Chi)`[2]
D$dnum <- as.numeric(D$date)
af <- glm(pos ~ site + splines::ns(dnum, 4), binomial, D)
bf <- glm(pos ~ site + splines::ns(dnum, 4) + ss, binomial, D)
anf <- anova(af, bf, test = "Chisq")
res$str_dev_ns <- anf$Deviance[2]; res$str_p_ns <- anf$`Pr(>Chi)`[2]
D$wk <- factor(format(D$date, "%G-W%V"))
aw <- glm(pos ~ site + wk, binomial, D); bw <- glm(pos ~ site + wk + ss, binomial, D)
anw <- anova(aw, bw, test = "Chisq")
res$str_dev_wk <- anw$Deviance[2]; res$str_p_wk <- anw$`Pr(>Chi)`[2]
res$ea_n <- sum(!is.na(D$ea)); res$ea_k <- length(unique(na.omit(D$ea)))
saveRDS(res, "design.rds")
cat("n", res$n, "| pooled OR", res$or_pooled, "| sample-only OR", res$or_sample, "\n")
cat("clean contrast", res$or_clean, "| dwelling-clustered", res$or_clean_dw,
    "| dwellings", res$n_dw_clean, "\n")
cat("stream after date: dev", round(res$str_dev,1), "p", signif(res$str_p,2), "\n")
vac <- d[[grep("Have.you.previously.received", nm)[1]]]
W <- ifelse(grepl("^POS", toupper(trimws(as.character(d[["wantaiResult"]])))), 1L,
     ifelse(grepl("^NEG", toupper(trimws(as.character(d[["wantaiResult"]])))), 0L, NA))
Rr <- ifelse(grepl("^POS", toupper(trimws(as.character(d[["rocheResult"]])))), 1L,
     ifelse(grepl("^NEG", toupper(trimws(as.character(d[["rocheResult"]])))), 0L, NA))
Sv <- ifelse(sero=="Positive",1L, ifelse(sero=="Negative",0L,NA))
sitef <- factor(site, c("Melusi","Atteridgeville","Hillbrow"))
orH <- function(y) { k <- !is.na(y) & !is.na(sitef) & adult_ok
  m <- glm(y[k] ~ sitef[k], binomial); ci <- suppressMessages(confint(m, parm="sitef[k]Hillbrow"))
  list(txt = sprintf("%.2f (95%% CI %.2f to %.2f)", exp(coef(m)["sitef[k]Hillbrow"]), exp(ci[1]), exp(ci[2])),
       or = exp(unname(coef(m)["sitef[k]Hillbrow"])), n = sum(k),
       n_hill = sum(k & sitef == "Hillbrow")) }
an <- sero %in% c("Positive","Negative") & site %in% c("Melusi","Atteridgeville","Hillbrow") & !is.na(date) &
      adult_ok
res$vac_pct <- sapply(c("Melusi","Atteridgeville","Hillbrow"), function(s)
  sprintf("%.1f", 100*mean(vac[an & site==s]=="Yes", na.rm=TRUE)))
res$vac_n <- sapply(c("Melusi","Atteridgeville","Hillbrow"), function(s)
  sum(an & site==s & !is.na(vac)))
res$disc <- sapply(c("Melusi","Atteridgeville","Hillbrow"), function(s) {
  k <- an & !is.na(W) & !is.na(Rr) & site==s; sprintf("%.1f", 100*mean(W[k]==1 & Rr[k]==0)) })
adv <- suppressWarnings(as.numeric(d[[grep("are.18.years.and.above", nm)[1]]]))
res$adult_n <- sum(an & !is.na(adv))
res$adult_pct <- round(100*res$adult_n/sum(an))
res$adult_by_site <- sapply(c("Melusi","Atteridgeville","Hillbrow"),
  function(s) sum(an & site==s & !is.na(adv)))
res$or_pub   <- orH(Sv)
res$or_roche <- orH(Rr)
unv <- !is.na(vac) & vac=="No"
res$or_unvroche <- orH(ifelse(unv, Rr, NA))
kk <- unv & !is.na(ss) & ss=="Sample" & site %in% c("Melusi","Atteridgeville","Hillbrow")
res$or_strict <- orH(ifelse(kk, Rr, NA))
res$unv_hill_prev <- sprintf("%.1f", 100*mean(Rr[unv & site=="Hillbrow" & !is.na(Rr) & adult_ok]))
res$n_assay <- res$or_pub$n
saveRDS(res, "design.rds")
cat("vaccination", paste(res$vac_pct, collapse="/"), "| discordance", paste(res$disc, collapse="/"), "\n")
cat("ladder:", res$or_pub$txt, "->", res$or_roche$txt, "->", res$or_unvroche$txt, "->", res$or_strict$txt, "\n")
sex <- d[[grep("Respondent.gender", nm)[1]]]
dob <- as.Date(suppressWarnings(as.numeric(d[[grep("Date.of.Birth$", nm)[1]]])), origin="1899-12-30")
agec <- grep("^9\\(ii\\)", nm)
a1 <- suppressWarnings(as.numeric(d[[agec[1]]]))
a2 <- if (length(agec)>1) suppressWarnings(as.numeric(d[[agec[2]]])) else rep(NA_real_, nrow(d))
age_dob <- as.numeric(difftime(date, dob, units="days"))/365.25
agev <- ifelse(!is.na(age_dob) & age_dob>0 & age_dob<110, age_dob,
        ifelse(!is.na(a1) & a1>0 & a1<110, a1,
        ifelse(!is.na(a2) & a2>0 & a2<110, a2, NA)))
kq <- sero %in% c("Positive","Negative") & !is.na(site) & !is.na(ss) & ss=="Sample" &
      site %in% c("Melusi","Atteridgeville") & !is.na(agev) & sex %in% c("Male","Female") & adult_ok
Q <- data.frame(site=factor(site[kq], c("Melusi","Atteridgeville")),
                pos=as.integer(sero[kq]=="Positive"), age=agev[kq], sex=sex[kq], dw=dw[kq])
res$age_mean <- round(tapply(Q$age, Q$site, mean), 1)
mA <- glm(pos ~ site + splines::ns(age,4) + sex, binomial, Q)
X <- model.matrix(mA); r <- Q$pos-fitted(mA); w <- fitted(mA)*(1-fitted(mA))
br <- solve(t(X)%*%(X*w)); sc <- rowsum(X*r, Q$dw); V <- br%*%(t(sc)%*%sc)%*%br
b <- unname(coef(mA)["siteAtteridgeville"]); se <- sqrt(V["siteAtteridgeville","siteAtteridgeville"])
res$or_clean_adj <- sprintf("%.2f (95%% CI %.2f to %.2f)", exp(b), exp(b-1.96*se), exp(b+1.96*se))
res$n_clean_adj <- nrow(Q)
Q$date2 <- date[kq]; Q$wk <- factor(format(Q$date2, "%G-W%V"))
mAw <- glm(pos ~ site + splines::ns(age,4) + sex + wk, binomial, Q)
Xw <- model.matrix(mAw); rw <- Q$pos-fitted(mAw); ww <- fitted(mAw)*(1-fitted(mAw))
brw <- solve(t(Xw)%*%(Xw*ww)); scw <- rowsum(Xw*rw, Q$dw); Vw <- brw%*%(t(scw)%*%scw)%*%brw
bw2 <- unname(coef(mAw)["siteAtteridgeville"]); sew <- sqrt(Vw["siteAtteridgeville","siteAtteridgeville"])
res$or_clean_adj_wk <- sprintf("%.2f (95%% CI %.2f to %.2f)", exp(bw2), exp(bw2-1.96*sew), exp(bw2+1.96*sew))
Q$band <- cut(Q$age, c(0,25,35,45,55,65,110), right=FALSE)
std <- prop.table(table(Q$band, Q$sex))
astd <- function(s) {
  p <- tapply(Q$pos[Q$site==s], list(Q$band[Q$site==s], Q$sex[Q$site==s]), mean)
  100*sum(std*p, na.rm=TRUE)/sum(std[!is.na(p)]) }
res$std_prev <- sapply(c("Melusi","Atteridgeville"), astd)

inst <- blank(as.character(d[["Institution"]]))
res$inst_n <- sum(an & !is.na(inst))
it <- table(site[an & !is.na(inst)], inst[an & !is.na(inst)])
res$inst_tab <- it
res$inst_cramer <- sprintf("%.3f", suppressWarnings(sqrt(chisq.test(it)$statistic /
                     (sum(it) * (min(dim(it)) - 1)))))
res$inst_hill <- unname(it["Hillbrow", grep("Witwatersrand", colnames(it))])
res$inst_tsh  <- sum(it[c("Melusi","Atteridgeville"), grep("Pretoria", colnames(it))])
res$inst_cross <- sum(it) - res$inst_hill - res$inst_tsh
fw <- blank(as.character(d[["dwelling.Username"]]))
kf <- an & !is.na(fw)
ft <- table(site[kf], fw[kf]); ft <- ft[, colSums(ft) > 0, drop = FALSE]
res$fw_k     <- ncol(ft)
res$fw_multi <- sum(colSums(ft > 0) > 1)
res$fw_cramer <- sprintf("%.3f", suppressWarnings(sqrt(chisq.test(ft)$statistic /
                     (sum(ft) * (min(dim(ft)) - 1)))))

srb <- ifelse(grepl("^POS", toupper(trimws(as.character(d[["Sero_Result"]])))), 1L,
       ifelse(grepl("^NEG", toupper(trimws(as.character(d[["Sero_Result"]])))), 0L, NA_integer_))
dif <- an & (is.na(srb) | srb != Sv)
res$sr_dif      <- sum(dif)
res$sr_dif_site <- table(factor(site[dif], c("Melusi","Atteridgeville","Hillbrow")))
res$sr_dif_hill <- unname(res$sr_dif_site[["Hillbrow"]])
res$sr_dif_roche_pos <- sum(dif & !is.na(Rr) & Rr == 1L)
res$sr_dif_wantai_na <- sum(dif & is.na(W))
crude <- function(y) { o <- orH(ifelse(an, y, NA)); list(txt = o$txt, or = sprintf("%.2f", o$or), n = o$n) }
res$crude_comp   <- crude(Sv)
res$crude_sero   <- crude(srb)
res$crude_wantai <- crude(W)
res$crude_roche  <- crude(Rr)
saveRDS(res, "design.rds")
cat("institution: ", res$inst_n, " records, Cramer V ", res$inst_cramer,
    "; Wits high-rise ", res$inst_hill, ", Pretoria Tshwane ", res$inst_tsh,
    ", crossing ", res$inst_cross, "\n", sep = "")
cat("fieldworkers: ", res$fw_k, " identities, ", res$fw_multi,
    " at more than one site, Cramer V ", res$fw_cramer, "\n", sep = "")
cat("composite against Sero_Result: ", res$sr_dif, " records differ (",
    paste(names(res$sr_dif_site), res$sr_dif_site, collapse = ", "), ")\n", sep = "")
cat("crude high-rise contrasts: composite ", res$crude_comp$txt, " | Sero_Result ",
    res$crude_sero$txt, " | Wantai ", res$crude_wantai$txt, " | Elecsys ",
    res$crude_roche$txt, "\n", sep = "")
saveRDS(res, "design.rds")
cat("age means", paste(res$age_mean, collapse="/"), "| adjusted OR", res$or_clean_adj, "\n")
cat("age-sex standardised prevalence:", paste(sprintf("%.1f", res$std_prev), collapse=" / "), "\n")

wa_txt <- toupper(trimws(as.character(d[["wantaiResult"]])))
ro_txt <- toupper(trimws(as.character(d[["rocheResult"]])))
wa_read <- !is.na(wa_txt) & wa_txt != ""
ro_read <- !is.na(ro_txt) & ro_txt != ""
wa_neg  <- grepl("^NEG", wa_txt)
ro_pos  <- grepl("^POS", ro_txt)
res$both_read     <- sum(an & wa_read & ro_read)
res$wneg_ro_read  <- sum(an & wa_neg & ro_read)
res$wneg_ro_pos   <- sum(an & wa_neg & ro_pos)

srv <- ifelse(grepl("^POS", toupper(trimws(as.character(d[["Sero_Result"]])))), 1L,
       ifelse(grepl("^NEG", toupper(trimws(as.character(d[["Sero_Result"]])))), 0L, NA_integer_))
ty  <- trimws(as.character(d[["Dwelling.Type"]]))
fld <- !is.na(srv) & site %in% c("Melusi","Atteridgeville","Hillbrow") & !is.na(date)
char_ty <- (site == "Melusi" & ty == "Informal") |
           (site == "Atteridgeville" & ty %in% c("Formal","Backyard")) |
           (site == "Hillbrow" & ty == "Flats")
sitef <- function(m) table(factor(site[m], c("Atteridgeville","Melusi","Hillbrow")))
posf  <- function(m, y) tapply(y[m], factor(site[m], c("Atteridgeville","Melusi","Hillbrow")), sum)
res$rec_this_n   <- sitef(an)
res$rec_this_pos <- posf(an, Sv)
pct1 <- function(x) { v <- sprintf("%.1f", x); names(v) <- names(x); v }
res$rec_this_pct <- pct1(100 * res$rec_this_pos / res$rec_this_n)
res$rec_alt_n    <- sitef(fld & char_ty)
res$rec_alt_pos  <- posf(fld & char_ty, srv)
res$rec_alt_pct  <- pct1(100 * res$rec_alt_pos / res$rec_alt_n)
res$rec_att_informal <- sum(an & site == "Atteridgeville" & ty == "Informal")
res$rec_hill_nonflat <- sum(an & site == "Hillbrow" & ty != "Flats")
res$pub_n   <- c(Atteridgeville = 1525L, Melusi = 781L, Hillbrow = 747L)
res$pub_pos <- c(Atteridgeville = 701L,  Melusi = 274L, Hillbrow = 637L)
res$pub_pct <- pct1(100 * res$pub_pos / res$pub_n)
res$rec_dif_n <- res$rec_this_n[names(res$pub_n)] - res$pub_n
saveRDS(res, "design.rds")
cat("assays read in parallel: both on ", res$both_read, "; Elecsys read on ", res$wneg_ro_read,
    " Wantai-negative records, ", res$wneg_ro_pos, " of them Elecsys positive\n", sep = "")
cat("this analysis:  ", paste(names(res$rec_this_n), res$rec_this_n, res$rec_this_pos,
    res$rec_this_pct, collapse = " | "), "\n")
cat("published:      ", paste(names(res$pub_n), res$pub_n, res$pub_pos, res$pub_pct,
    collapse = " | "), "\n")
cat("field rule on the characteristic dwelling type: ",
    paste(names(res$rec_alt_n), res$rec_alt_n, res$rec_alt_pos, res$rec_alt_pct,
    collapse = " | "), "\n")
cat("township informal structures set aside: ", res$rec_att_informal,
    "; high-rise non-flat records: ", res$rec_hill_nonflat, "\n", sep = "")
