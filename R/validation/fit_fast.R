# Title: Fast version of Verkerk et al.'s models
# Description: Fits the descriptive, family or spatial-phylogenetic model of
#   Verkerk et al. (2025) to one universal with a Laplace approximation in lme4.
# Inputs: Command-line arguments: universal directory (BT_data.txt,
#   pruned_tree.tree), Glottolog languages file, output file, model (spphylo,
#   naive or family).
# Outputs: The output CSV file.
# Dependencies: R, lme4, ape, Matrix
# Author: Ahmad Yasin
# License: MIT

suppressMessages({
  library(lme4)
  library(ape)
  library(Matrix)
})
a <- commandArgs(TRUE)
udir <- a[1]
glot <- a[2]
out <- a[3]
model <- a[4]
set.seed(123)
g <- read.csv(glot)
d <- read.table(file.path(udir, "BT_data.txt"))
d$Longitude <- g$longitude[match(d$V1, g$glottocode)]
d$Latitude <- g$latitude[match(d$V1, g$glottocode)]
d$macroarea <- factor(g$macroarea[match(d$V1, g$glottocode)])
d$family <- g$Family_name[match(d$V1, g$glottocode)]
d <- d[!is.na(d$Longitude) & !is.na(d$Latitude), ]
t0 <- Sys.time()
spec <- model
res <- function(m, n) {
  cf <- summary(m)$coefficients
  est <- cf["V3", "Estimate"]
  se <- cf["V3", "Std. Error"]
  data.frame(
    universal = basename(udir), model = model, n = n, spec = spec, est = est, se = se, lo = est - 1.96 * se, hi = est + 1.96 * se,
    singular = if (inherits(m, "merMod")) isSingular(m) else NA,
    minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))
  )
}
if (model == "naive") {
  m <- glm(V2 ~ V3, data = d, family = binomial)
  write.csv(res(m, nrow(d)), out, row.names = FALSE)
  quit()
}
if (model == "family") {
  d <- d[!is.na(d$family) & d$family != "" & d$family != "Isolate", ]
  tab <- table(d$family)
  d <- d[d$family %in% names(tab)[tab >= 5], ]
  m <- glmer(V2 ~ V3 + (1 + V3 | family) + (1 + V3 | macroarea),
    data = d, family = binomial,
    control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))
  )
  write.csv(res(m, nrow(d)), out, row.names = FALSE)
  quit()
}
tree <- read.nexus(file.path(udir, "pruned_tree.tree"))
d <- d[d$V1 %in% tree$tip.label, ]
tree <- drop.tip(tree, setdiff(tree$tip.label, d$V1))
d <- d[match(tree$tip.label, d$V1), ]
n <- nrow(d)
bl <- tree$edge.length / max(node.depth.edgelength(tree)[1:n])
E <- nrow(tree$edge)
ii <- integer(0)
jj <- integer(0)
anc_edge <- match(1:max(tree$edge), tree$edge[, 2])
for (tip in 1:n) {
  node <- tip
  repeat {
    e <- anc_edge[node]
    if (is.na(e)) break
    ii <- c(ii, tip)
    jj <- c(jj, e)
    node <- tree$edge[e, 1]
  }
}
ZP <- sparseMatrix(i = ii, j = jj, x = sqrt(bl[jj]), dims = c(n, E))
dup <- duplicated(d[, c("Longitude", "Latitude")]) | duplicated(d[, c("Longitude", "Latitude")], fromLast = TRUE)
d$Latitude[dup] <- jitter(d$Latitude[dup], factor = 1)
d$Longitude[dup] <- jitter(d$Longitude[dup], factor = 1)
D <- as.matrix(dist(d[, c("Longitude", "Latitude")]))
S <- ifelse(D == 0, 1, D * besselK(D, 1))
S <- S / max(S)
LS <- t(chol(S + diag(1e-6, n)))
LS[abs(LS) < 1e-6] <- 0
LS <- Matrix(LS, sparse = TRUE)
d$ph <- factor(paste0("e", rep_len(1:E, n)), levels = paste0("e", 1:E))
d$sp <- factor(d$V1, levels = d$V1)
run <- function(form) {
  lf <- glFormula(form, data = d, family = binomial, control = glmerControl(
    check.nlev.gtr.1 = "ignore",
    check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore"
  ))
  lf$fr$ph <- factor(as.character(lf$fr$ph), levels = paste0("e", 1:E))
  lf$reTrms <- mkReTrms(findbars(form), lf$fr, drop.unused.levels = FALSE)
  nm <- names(lf$reTrms$Ztlist)
  for (k in seq_along(nm)) {
    if (grepl("\\| ph$", nm[k])) lf$reTrms$Ztlist[[k]] <- t(ZP)
    if (grepl("\\| sp$", nm[k])) lf$reTrms$Ztlist[[k]] <- t(LS) %*% lf$reTrms$Ztlist[[k]]
  }
  lf$reTrms$Zt <- do.call(rbind, lf$reTrms$Ztlist)
  dev <- do.call(mkGlmerDevfun, lf)
  o <- optimizeGlmer(dev)
  dev <- updateGlmerDevfun(dev, lf$reTrms)
  o <- optimizeGlmer(dev, stage = 2)
  mkMerMod(environment(dev), o, lf$reTrms, fr = lf$fr)
}
m <- tryCatch(run(V2 ~ V3 + (1 | ph) + (1 | sp) + (1 + V3 | macroarea)), error = function(e) {
  message(e$message)
  NULL
})
if (is.null(m)) {
  write.csv(data.frame(universal = basename(udir), model = model, spec = "failed"), out, row.names = FALSE)
  quit()
}
r <- res(m, n)
vc <- as.data.frame(VarCorr(m))
r$sd_phylo <- vc$sdcor[vc$grp == "ph"][1]
r$sd_spatial <- vc$sdcor[vc$grp == "sp"][1]
write.csv(r, out, row.names = FALSE)
