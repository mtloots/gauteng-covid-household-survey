# Bayesian network with sampling period as a node

suppressMessages({library(dplyr); library(bnlearn)})
set.seed(20260808)
W <- read.csv("network_frame.csv", stringsAsFactors = FALSE)
W$VisitDate <- as.Date(W$VisitDate)
W$Period <- factor(ifelse(W$VisitDate < as.Date("2021-07-01"), "MarJun", "JulOct"),
                   levels = c("MarJun", "JulOct"))
W$VisitDate <- NULL
cat("all sites, all dates:", nrow(W), "tested respondents\n")
cat("\n*** SITE x PERIOD, the confounding itself ***\n"); print(table(W$Site, W$Period))

V <- W %>% mutate(across(everything(), ~factor(as.character(.x))))
V <- droplevels(V[complete.cases(V), ])
cat("\nMODEL FRAME:", nrow(V), "households x", ncol(V), "variables\n")
print(table(V$Site))
cat("\nseroprevalence in frame (pct positive):\n")
print(round(100*prop.table(table(V$Site, V$Serostatus),1),2))

exo <- c("Site","Sex","Age","Period")
BL <- rbind(expand.grid(from=setdiff(names(V), exo), to=exo, stringsAsFactors=FALSE),
            data.frame(from="Serostatus", to=setdiff(names(V), c("Serostatus", exo))))
bs <- boot.strength(V, R=500, algorithm="hc", algorithm.args=list(blacklist=BL, restart=10, perturb=5))
thr <- attr(bs, "threshold")
avg <- cextend(averaged.network(bs, threshold=thr), strict=FALSE)
cat("\nthreshold:", round(thr,3), "\n== robust arcs ==\n")
rob <- bs[bs$strength > thr & bs$direction >= 0.5, ]
print(rob[order(-rob$strength), ], row.names=FALSE)
cat("\n*** MARKOV BLANKET OF SEROSTATUS:", paste(mb(avg,"Serostatus"), collapse=", "), "***\n")
cat("\n== arcs into Serostatus, by strength ==\n")
si <- bs[bs$to=="Serostatus" & bs$strength > 0.02, c("from","strength","direction")]
print(si[order(-si$strength),], row.names=FALSE)
cat("\nseroprevalence by site and period:\n")
print(round(100*prop.table(table(V$Site, V$Period, V$Serostatus), c(1,2))[,,"Positive"], 2))
cat("cell sizes:\n"); print(table(V$Site, V$Period))
saveRDS(list(V=V, bs=bs, avg=avg, thr=thr), "bn_period_node.rds")

cat("\n== within-site Fisher exact tests, Holm-adjusted ==\n")
vars <- setdiff(names(V), c("Site","Serostatus"))
res <- do.call(rbind, lapply(levels(V$Site), function(s){
  d <- V[V$Site==s,]
  do.call(rbind, lapply(vars, function(v){
    tb <- table(d[[v]], d$Serostatus)
    if (nrow(tb)<2 || ncol(tb)<2) return(NULL)
    data.frame(site=s, var=v, p=fisher.test(tb, simulate.p.value=TRUE, B=1e5)$p.value)
  }))
}))
res$holm <- p.adjust(res$p, "holm")
res <- res[order(res$p),]
print(head(res, 8), row.names=FALSE)
cat("\nsurviving Holm at 0.05:", sum(res$holm < 0.05), "of", nrow(res), "tests\n")
