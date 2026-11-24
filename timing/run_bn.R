# Bootstrap-averaged Bayesian network

suppressMessages({library(dplyr); library(bnlearn)})
set.seed(20260808)
W <- readRDS("frame_raw.rds")

W$Education <- {
  e <- as.character(W$Education)
  ifelse(grepl("Degree|Diploma after|Honours|Master|Doctor", e, ignore.case=TRUE), "PostMatric",
  ifelse(grepl("matric|NTC 3", e, ignore.case=TRUE), "Matric",
  ifelse(is.na(e)|e=="", NA, "BelowMatric")))
}
W$Finances <- {
  f <- as.character(W$Finances)
  ifelse(grepl("comfortably|Nothing to worry", f), "Comfortable",
  ifelse(grepl("Just getting", f), "JustGettingBy",
  ifelse(grepl("poor|Poor", f), "Poor", NA)))
}
V <- W %>% mutate(across(everything(), ~factor(as.character(.x))))
V <- droplevels(V[complete.cases(V), ])
cat("model frame:", nrow(V), "households x", ncol(V), "variables\n")
cat("serostatus in frame:\n"); print(round(100*prop.table(table(V$Site, V$Serostatus),1),1))

exo <- c("Site","Sex","Age")
bl  <- expand.grid(from=setdiff(names(V), exo), to=exo, stringsAsFactors=FALSE)
bl2 <- data.frame(from="Serostatus", to=setdiff(names(V), c("Serostatus", exo)))
BL  <- rbind(bl, bl2)

bs  <- boot.strength(V, R=500, algorithm="hc",
                     algorithm.args=list(blacklist=BL, restart=10, perturb=5))
thr <- attr(bs, "threshold")
avg <- averaged.network(bs, threshold=thr)
avg <- cextend(avg, strict=FALSE)
cat("\nthreshold:", round(thr,3), "\n== robust arcs (strength >= threshold) ==\n")
rob <- bs[bs$strength >= thr & bs$direction >= 0.5, ]
print(rob[order(-rob$strength), ], row.names=FALSE)
cat("\nMarkov blanket of Serostatus:", mb(avg, "Serostatus"), "\n")
fit <- bn.fit(avg, V)
saveRDS(list(V=V, bs=bs, avg=avg, fit=fit, thr=thr, BL=BL), "bn_results.rds")

q <- function(ev) cpquery(fit, event=(Serostatus=="Positive"), evidence=ev, method="lw", n=5e5)
cat("\n== headline conditionals (likelihood weighting, n=5e5) ==\n")
for(s in levels(V$Site)) cat(sprintf("  P(positive | %s) = %.3f\n", s, q(list(Site=s))))
