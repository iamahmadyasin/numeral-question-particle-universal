# Title: Bayesian version of Verkerk et al.'s spatial-phylogenetic model
# Description: Refits the single-tree spatial-phylogenetic brms model of Verkerk
#   et al. (2025) for one universal.
# Inputs: Command-line arguments: universal directory (BT_data.txt,
#   pruned_tree.tree), Glottolog languages file, output directory, number of
#   iterations.
# Outputs: fixed.csv and random_sd.csv in the output directory.
# Dependencies: R, brms, ape
# Author: Ahmad Yasin
# License: MIT

suppressMessages({
  library(brms)
  library(ape)
})
a <- commandArgs(TRUE)
udir <- a[1]
glot <- a[2]
out <- a[3]
iter <- as.integer(a[4])
dir.create(out, showWarnings = FALSE, recursive = TRUE)
set.seed(123)
g <- read.csv(glot)
d <- read.table(file.path(udir, "BT_data.txt"))
tree <- read.nexus(file.path(udir, "pruned_tree.tree"))
d$ID2 <- d$V1
d$Longitude <- g$longitude[match(d$V1, g$glottocode)]
d$Latitude <- g$latitude[match(d$V1, g$glottocode)]
d$macroarea <- g$macroarea[match(d$V1, g$glottocode)]
d <- d[!is.na(d$Longitude) & !is.na(d$Latitude), ]
tree <- drop.tip(tree, setdiff(tree$tip.label, d$V1))
P <- ape::vcv(tree)
P <- P / max(P)
dup <- duplicated(d[, c("Longitude", "Latitude")]) | duplicated(d[, c("Longitude", "Latitude")], fromLast = TRUE)
d$Latitude[dup] <- jitter(d$Latitude[dup], factor = 1)
d$Longitude[dup] <- jitter(d$Longitude[dup], factor = 1)
D <- as.matrix(dist(d[, c("Longitude", "Latitude")]))
S <- ifelse(D == 0, 1, D * besselK(D, 1))
dimnames(S) <- list(d$ID2, d$ID2)
S <- S / max(S)
pr <- c(set_prior("student_t(3, 0, 2.5)", class = "b"), set_prior("exponential(1)", class = "sd"))
t0 <- Sys.time()
m <- brm(V2 ~ V3 + (1 | gr(V1, cov = P)) + (1 | gr(ID2, cov = S)) + (1 + V3 | macroarea),
  data = d, data2 = list(P = P, S = S), prior = pr, family = "bernoulli",
  control = list(adapt_delta = 0.99), iter = iter, chains = 4, cores = 4, seed = 123, refresh = 0
)
el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
f <- as.data.frame(summary(m)$fixed)
write.csv(f, file.path(out, "fixed.csv"))
r <- summary(m)$random
sds <- rbind(phylo = r$V1, spatial = r$ID2)
write.csv(sds, file.path(out, "random_sd.csv"))
cat(
  sprintf(
    "n=%d minutes=%.1f maxRhat=%.3f divergent=%d\n", nrow(d), el,
    max(rhat(m), na.rm = TRUE), sum(nuts_params(m)$Value[nuts_params(m)$Parameter == "divergent__"])
  ),
  file = file.path(out, "run_info.txt")
)
