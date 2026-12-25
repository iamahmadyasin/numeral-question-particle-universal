# Title: Additional checks for the focal implication
# Description: Fits the focal implication with noun-demonstrative and noun-
#   adjective order as covariates, the reverse orientation, the spatial-
#   phylogenetic model at 1, 5 and 20 degrees, and ten alternative hold-out
#   draws.
# Inputs: Command-line arguments: part, number of parts. Environment variable
#   SPATIAL_RANGE (default 20). WORK/gbi.rds, DATA/global_tree.nex,
#   R/functions.R.
# Outputs: WORK/extra_checks_partNN.tsv
# Dependencies: R, lme4, ape, Matrix
# Author: Ahmad Yasin
# License: MIT

WORK <- Sys.getenv("WORK", "work")
DATA <- Sys.getenv("DATA", "data")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
source(file.path(Sys.getenv("CODE", "R"), "functions.R"))
MAIN_RANGE <- as.numeric(Sys.getenv("SPATIAL_RANGE", "20"))
a <- commandArgs(TRUE)
part <- as.integer(a[1])
np <- as.integer(a[2])
g <- readRDS(file.path(WORK, "gbi.rds"))
gtree <- read.nexus(file.path(DATA, "global_tree.nex"))
M <- g$M
lg <- g$lg
D <- data.frame(
  gc = lg$glottocode, xx = as.integer(M[, "GB024e"] == 0), yy = as.integer(M[, "GB263c"] == 1), lon = lg$lon, lat = lg$lat,
  macroarea = lg$macroarea, family = lg$family, dem = M[, "GB025e"], adj = M[, "GB193e"]
)
D <- D[!is.na(D$xx) & !is.na(D$yy) & !is.na(D$macroarea), ]
draw <- function(seed) {
  set.seed(seed)
  fam <- aggregate(lg$macroarea, list(family = lg$family), function(z) names(sort(table(z), decreasing = TRUE))[1])
  names(fam)[2] <- "area"
  fam$n <- as.vector(table(lg$family)[fam$family])
  fam$size <- cut(fam$n, c(0, 1, 4, 19, Inf), labels = c("1", "2-4", "5-19", "20+"))
  fam <- fam[order(fam$size, fam$area, fam$family), ]
  pick <- unlist(lapply(split(fam, list(fam$size, fam$area), drop = TRUE), function(x) x$family[sample(nrow(x), round(0.2 * nrow(x)))]))
  lg$family %in% pick
}
specs <- list(
  list(id = "modifiers_none", label = "Same languages, no covariates", f = function(d) d[!is.na(d$dem) & !is.na(d$adj), ], covs = character()),
  list(id = "modifiers", label = "+ noun-demonstrative and noun-adjective order", f = function(d) d[!is.na(d$dem) & !is.na(d$adj), ], covs = c("dem", "adj")),
  list(id = "reverse", label = "Antecedent as response", f = function(d) {
    z <- d$xx
    d$xx <- d$yy
    d$yy <- z
    d
  }, covs = character()),
  list(id = "range1", label = "Spatial range 1 degree", f = function(d) d, covs = character(), range = 1),
  list(id = "range5", label = "Spatial range 5 degrees", f = function(d) d, covs = character(), range = 5),
  list(id = "range20", label = "Spatial range 20 degrees", f = function(d) d, covs = character(), range = 20)
)
for (sd in 2027:2036) {
  specs[[length(specs) + 1]] <- list(
    id = paste0("holdout_seed", sd), label = paste("Held-out families, seed", sd),
    f = local({
      h <- draw(sd)
      hg <- lg$glottocode[h]
      function(d) d[d$gc %in% hg, ]
    }), covs = character()
  )
}
ids <- Sys.getenv("EXTRA_IDS", "")
if (nzchar(ids)) specs <- specs[sapply(specs, function(z) z$id %in% strsplit(ids, ",")[[1]])]
for (i in seq_along(specs)) {
  if (i %% np != part %% np) next
  s <- specs[[i]]
  d <- s$f(D)
  rg <- if (is.null(s$range)) MAIN_RANGE else s$range
  sp <- tryCatch(spfit_safe(d, gtree, s$covs, rg), error = function(e) c(sp_n = NA, sp_est = NA, sp_se = NA, sp_lo = NA, sp_hi = NA, sp_singular = NA, sd_phylo = NA, sd_spatial = NA, sp_loglik = NA, sp_bobyqa = NA))
  r <- data.frame(id = s$id, label = s$label, t(round(c(naive(d), famfit(d, s$covs), sp), 4)))
  if (s$id == "modifiers") {
    m <- tryCatch(suppressMessages(glmer(yy ~ xx + dem + adj + (1 | family) + (1 | macroarea), d, binomial, control = glmerControl(optimizer = "bobyqa"))), error = function(e) NULL)
    if (!is.null(m)) {
      cf <- summary(m)$coefficients
      r$dem_int <- sprintf("%.2f [%.2f, %.2f]", cf["dem", 1], cf["dem", 1] - 1.96 * cf["dem", 2], cf["dem", 1] + 1.96 * cf["dem", 2])
      r$adj_int <- sprintf("%.2f [%.2f, %.2f]", cf["adj", 1], cf["adj", 1] - 1.96 * cf["adj", 2], cf["adj", 1] + 1.96 * cf["adj", 2])
    }
  }
  f <- file.path(WORK, sprintf("extra_checks_part%02d.tsv", part))
  old <- if (file.exists(f)) read.delim(f) else NULL
  write.table(if (is.null(old)) r else merge(old, r, all = TRUE), f, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(s$id, "done\n")
}
