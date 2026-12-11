# Bayesian network of the reported and observed items

suppressMessages(library(bnlearn))
d <- readRDS("wash.rds")
d <- d[is.na(d$age_filled) | d$age_filled >= 18, ]
k <- d[d$in_kap, ]
yn <- function(x) factor(ifelse(is.na(x), NA, ifelse(x, "Yes", "No")), levels = c("No","Yes"))
band <- function(x, br, lab) factor(cut(x, br, labels = lab, include.lowest = TRUE), levels = lab)

W <- data.frame(
  Site        = factor(k$Site),
  Sex         = factor(ifelse(tolower(trimws(k$gender)) == "male", "Male",
                       ifelse(tolower(trimws(k$gender)) == "female", "Female", NA)),
                       levels = c("Female","Male")),
  PipedWater  = yn(k$piped_in_dwelling),
  FlushSewer  = yn(k$flush_sewer),
  OwnToilet   = yn(k$excl_toilet == "Yes"),
  OwnKitchen  = yn(k$excl_kitchen == "Yes"),
  Age         = factor(cut(k$age_filled, c(-Inf,30,40,50,60,Inf), labels = c("<30","30s","40s","50s","60+"), right = FALSE),
                       levels = c("<30","30s","40s","50s","60+")),
  Rooms       = band(suppressWarnings(as.numeric(k$rooms)), c(0,1,2,3,100), c("1","2","3","4+")),
  MaskObserved   = yn(k$mask_observed),
  RepMask     = yn(k$p_mask_yes),    RepWash  = yn(k$p_wash_yes),
  RepDist     = yn(k$p_dist_yes),    RepFace  = yn(k$p_face_yes),
  RepHome     = yn(k$p_home_yes),    RepCough = yn(k$p_cough_yes),
  RepShake    = yn(k$p_shake_yes),   RepSick  = yn(k$p_sick_yes),
  RepIsolate  = yn(k$p_isolate_yes))
W <- W[complete.cases(W), ]
cat("complete-case frame for the network:", nrow(W), "of", nrow(k), "\n")
cat("nodes:", ncol(W), "\n\n")

nodes <- names(W)
bl <- do.call(rbind, lapply(c("Site","Sex","Age"), function(t)
  data.frame(from = setdiff(nodes, t), to = t)))
set.seed(20260901)
bs <- boot.strength(W, R = 500, algorithm = "hc",
                    algorithm.args = list(blacklist = bl, score = "bic"))
thr <- attr(bs, "threshold")
keep <- bs[bs$strength >= thr & bs$direction >= 0.5, ]
keep <- keep[order(-keep$strength, -keep$direction), ]
cat(sprintf("retention threshold %.3f; %d arcs retained\n\n", thr, nrow(keep)))
print(head(keep, 25), row.names = FALSE)

rep_nodes <- grep("^Rep", nodes, value = TRUE)
into_rep <- keep[keep$to %in% rep_nodes, ]
site_arcs <- keep[keep$from == "Site", ]
cat("\n--- ARCS FROM SITE ---\n"); print(site_arcs, row.names = FALSE)
cat("\n--- ARCS INTO ANY REPORTED ITEM ---\n")
if (nrow(into_rep) == 0) cat("  none retained\n") else print(into_rep, row.names = FALSE)
cat("\n--- site to each reported item, strength BELOW threshold shown too ---\n")
for (r in rep_nodes) { s <- bs[bs$from == "Site" & bs$to == r, ]
  cat(sprintf("  Site -> %-11s strength %.3f  direction %.3f\n", r, s$strength, s$direction)) }
cat(sprintf("\n  Site -> MaskObserved strength %.3f\n",
    bs[bs$from=="Site" & bs$to=="MaskObserved","strength"]))
saveRDS(list(bs = bs, keep = keep, thr = thr, n = nrow(W),
             site_arcs = site_arcs, into_rep = into_rep, rep_nodes = rep_nodes), "network.rds")

comp <- local({
  nodes <- unique(c(keep$from, keep$to))
  parent <- setNames(nodes, nodes)
  find <- function(x) { while (parent[[x]] != x) x <- parent[[x]]; x }
  for (i in seq_len(nrow(keep))) {
    a <- find(keep$from[i]); b <- find(keep$to[i]); if (a != b) parent[[a]] <- b }
  split(nodes, vapply(nodes, find, ""))
})
cat("\n--- CONNECTED COMPONENTS OF THE RETAINED GRAPH ---\n")
for (i in seq_along(comp)) cat(sprintf("  component %d (%d nodes): %s\n", i, length(comp[[i]]),
    paste(sort(comp[[i]]), collapse = ", ")))
cross <- keep[(grepl("^Rep", keep$from)) != (grepl("^Rep", keep$to)), ]
cat(sprintf("\narcs joining a reported item to anything that is not one: %d\n", nrow(cross)))
max_site_rep <- max(bs$strength[bs$from == "Site" & bs$to %in% rep_nodes])
cat(sprintf("strongest setting-to-reported-item arc anywhere: %.3f (threshold %.3f)\n",
            max_site_rep, thr))
saveRDS(list(bs = bs, keep = keep, thr = thr, n = nrow(W), comp = comp,
             ncross = nrow(cross), max_site_rep = max_site_rep,
             site_arcs = site_arcs, rep_nodes = rep_nodes), "network.rds")
