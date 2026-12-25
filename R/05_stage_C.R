# Title: Screen stage C: spatial-phylogenetic model
# Description: Fits the spatial-phylogenetic model (phylogenetic effect on the
#   global tree, Matern spatial effect with a 1-degree range, macroarea random
#   intercept and slope) to each shortlisted pair.
# Inputs: Command-line arguments: shortlist file, part, number of parts, set
#   (discovery or holdout), output prefix. WORK/gbi.rds, DATA/global_tree.nex.
# Outputs: <output prefix>_<set>_partNN.tsv
# Dependencies: R, lme4, ape, Matrix
# Author: Ahmad Yasin
# License: MIT

WORK <- Sys.getenv("WORK", "work")
DATA <- Sys.getenv("DATA", "data")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
suppressMessages({
  library(lme4)
  library(ape)
  library(Matrix)
})
a <- commandArgs(TRUE)
sl <- read.delim(a[1])
part <- as.integer(a[2])
np <- as.integer(a[3])
set <- a[4]
outf <- sprintf("%s_%s_part%02d.tsv", a[5], set, part)
w <- readRDS(file.path(WORK, "gbi.rds"))
gtree <- read.nexus(file.path(DATA, "global_tree.nex"))
keep <- if (set == "holdout") w$lg$holdout else !w$lg$holdout
M <- w$M[keep, ]
lg <- w$lg[keep, ]
done <- if (file.exists(outf)) read.delim(outf)$cid else character()
fitone <- function(c0) {
  set.seed(123)
  d <- data.frame(
    V1 = lg$glottocode, V3 = as.integer(M[, c0$X] == c0$x_val), V2 = as.integer(M[, c0$Y] == c0$y_val),
    Longitude = lg$lon, Latitude = lg$lat, macroarea = factor(lg$macroarea)
  )
  d <- d[complete.cases(d) & d$V1 %in% gtree$tip.label, ]
  tree <- drop.tip(gtree, setdiff(gtree$tip.label, d$V1))
  d <- d[match(tree$tip.label, d$V1), ]
  n <- nrow(d)
  bl <- tree$edge.length / max(node.depth.edgelength(tree)[1:n])
  E <- nrow(tree$edge)
  ii <- jj <- integer(0)
  anc <- match(1:max(tree$edge), tree$edge[, 2])
  for (tip in 1:n) {
    node <- tip
    repeat {
      e <- anc[node]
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
  form <- V2 ~ V3 + (1 | ph) + (1 | sp) + (1 + V3 | macroarea)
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
  m <- mkMerMod(environment(dev), o, lf$reTrms, fr = lf$fr)
  cf <- summary(m)$coefficients
  vc <- as.data.frame(VarCorr(m))
  list(
    n = n, est = cf["V3", 1], se = cf["V3", 2], sing = isSingular(m), sdp = vc$sdcor[vc$grp == "ph"][1], sds = vc$sdcor[vc$grp == "sp"][1],
    n11 = sum(d$V3 == 1 & d$V2 == 1), n10 = sum(d$V3 == 1 & d$V2 == 0)
  )
}
idx <- seq_len(nrow(sl))
idx <- idx[(idx %% np) == (part %% np)]
for (r in idx) {
  c0 <- sl[r, ]
  if (c0$cid %in% done) next
  t0 <- Sys.time()
  msg <- ""
  f <- tryCatch(fitone(c0), error = function(e) {
    msg <<- conditionMessage(e)
    NULL
  })
  o <- data.frame(
    cid = c0$cid, set = set, n = NA, est = NA, se = NA, lo = NA, hi = NA, singular = NA, sd_phylo = NA, sd_spatial = NA,
    n_ant_cons = NA, n_exc = NA, minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), err = substr(gsub("\t|\n", " ", msg), 1, 80)
  )
  if (!is.null(f)) {
    o$n <- f$n
    o$est <- f$est
    o$se <- f$se
    o$lo <- f$est - 1.96 * f$se
    o$hi <- f$est + 1.96 * f$se
    o$singular <- f$sing
    o$sd_phylo <- f$sdp
    o$sd_spatial <- f$sds
    o$n_ant_cons <- f$n11
    o$n_exc <- f$n10
  }
  write.table(o, outf, sep = "\t", quote = FALSE, row.names = FALSE, col.names = !file.exists(outf), append = file.exists(outf))
}
