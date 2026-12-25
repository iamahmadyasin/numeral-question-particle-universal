# Title: Shared model functions
# Description: Defines the descriptive 2x2 summary, the family-and-macroarea
#   models and the spatial-phylogenetic model used by the analysis scripts.
# Inputs: A data frame with columns gc, xx, yy, lon, lat, macroarea, family and
#   any covariates.
# Outputs: Named vectors of estimates, intervals and fit statistics.
# Dependencies: R, lme4, ape, Matrix
# Author: Ahmad Yasin
# License: MIT

suppressMessages({
  library(lme4)
  library(ape)
  library(Matrix)
})
naive <- function(d) {
  tb <- table(factor(d$xx, 0:1), factor(d$yy, 0:1))
  e <- outer(rowSums(tb), colSums(tb)) / sum(tb)
  c(
    n = nrow(d), n_fam = length(unique(d$family)), n11 = tb[2, 2], n10 = tb[2, 1], n01 = tb[1, 2], n00 = tb[1, 1],
    p_cons = tb[2, 2] / sum(tb[2, ]), base = mean(d$yy), exc_oe = tb[2, 1] / e[2, 1],
    lor = log(((tb[2, 2] + .5) * (tb[1, 1] + .5)) / ((tb[2, 1] + .5) * (tb[1, 2] + .5)))
  )
}
famfit <- function(d, covs = character()) {
  d$family <- factor(d$family)
  d$area <- factor(d$macroarea)
  rhs <- paste(c("xx", covs), collapse = " + ")
  g <- function(f, ctl) {
    m <- tryCatch(suppressMessages(suppressWarnings(glmer(as.formula(f), d, binomial, control = ctl))), error = function(e) NULL)
    if (is.null(m)) c(NA, NA) else summary(m)$coefficients["xx", 1:2]
  }
  a <- g(paste("yy ~", rhs, "+ (1+xx|family) + (1+xx|area)"), glmerControl(optimizer = "bobyqa", calc.derivs = FALSE))
  b <- g(paste("yy ~", rhs, "+ (1|family) + (1|area)"), glmerControl(optimizer = "bobyqa"))
  c(
    slope_est = a[[1]], slope_lo = a[[1]] - 1.96 * a[[2]], slope_hi = a[[1]] + 1.96 * a[[2]],
    int_est = b[[1]], int_lo = b[[1]] - 1.96 * b[[2]], int_hi = b[[1]] + 1.96 * b[[2]]
  )
}
spfit <- function(d0, gtree, covs = character(), range_deg = 1, optimizer = "Nelder_Mead") {
  set.seed(123)
  d <- data.frame(V1 = d0$gc, V3 = d0$xx, V2 = d0$yy, Longitude = d0$lon, Latitude = d0$lat, macroarea = factor(d0$macroarea))
  for (cv in covs) d[[cv]] <- d0[[cv]]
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
  D <- as.matrix(dist(d[, c("Longitude", "Latitude")])) / range_deg
  S <- ifelse(D == 0, 1, D * besselK(D, 1))
  S <- S / max(S)
  LS <- t(chol(S + diag(1e-6, n)))
  LS[abs(LS) < 1e-6] <- 0
  LS <- Matrix(LS, sparse = TRUE)
  d$ph <- factor(paste0("e", rep_len(1:E, n)), levels = paste0("e", 1:E))
  d$sp <- factor(d$V1, levels = d$V1)
  form <- as.formula(paste("V2 ~", paste(c("V3", covs), collapse = " + "), "+ (1|ph) + (1|sp) + (1+V3|macroarea)"))
  lf <- glFormula(form, data = d, family = binomial, control = glmerControl(check.nlev.gtr.1 = "ignore", check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore"))
  lf$fr$ph <- factor(as.character(lf$fr$ph), levels = paste0("e", 1:E))
  lf$reTrms <- mkReTrms(findbars(form), lf$fr, drop.unused.levels = FALSE)
  nm <- names(lf$reTrms$Ztlist)
  for (k in seq_along(nm)) {
    if (grepl("\\| ph$", nm[k])) lf$reTrms$Ztlist[[k]] <- t(ZP)
    if (grepl("\\| sp$", nm[k])) lf$reTrms$Ztlist[[k]] <- t(LS) %*% lf$reTrms$Ztlist[[k]]
  }
  lf$reTrms$Zt <- do.call(rbind, lf$reTrms$Ztlist)
  dev <- do.call(mkGlmerDevfun, lf)
  o <- optimizeGlmer(dev, optimizer = optimizer)
  dev <- updateGlmerDevfun(dev, lf$reTrms)
  o <- optimizeGlmer(dev, optimizer = optimizer, stage = 2)
  m <- mkMerMod(environment(dev), o, lf$reTrms, fr = lf$fr)
  cf <- summary(m)$coefficients
  vc <- as.data.frame(VarCorr(m))
  c(
    sp_n = n, sp_est = cf["V3", 1], sp_se = cf["V3", 2], sp_lo = cf["V3", 1] - 1.96 * cf["V3", 2], sp_hi = cf["V3", 1] + 1.96 * cf["V3", 2],
    sp_singular = isSingular(m), sd_phylo = vc$sdcor[vc$grp == "ph"][1], sd_spatial = vc$sdcor[vc$grp == "sp"][1], sp_loglik = as.numeric(logLik(m))
  )
}
spfit_safe <- function(d0, gtree, covs = character(), range_deg = 1) {
  r <- tryCatch(spfit(d0, gtree, covs, range_deg), error = function(e) NULL)
  bad <- is.null(r) || !is.finite(r[["sp_est"]]) || (r[["sp_hi"]] - r[["sp_lo"]]) < 0.01
  if (bad) {
    r2 <- tryCatch(spfit(d0, gtree, covs, range_deg, optimizer = "bobyqa"), error = function(e) NULL)
    if (!is.null(r2)) {
      return(c(r2, sp_bobyqa = 1))
    }
  }
  if (is.null(r)) stop("spatial-phylogenetic fit failed")
  c(r, sp_bobyqa = 0)
}
