# Title: Robustness checks for the focal implication
# Description: Fits the focal implication, noun before numeral (GB024e = 0)
#   implies a clause-final polar question particle (GB263c = 1), under each
#   sample, covariate, region and spatial-range specification.
# Inputs: Command-line arguments: part, number of parts. Environment variable
#   SPATIAL_RANGE (default 20). WORK/gbi.rds, DATA/global_tree.nex,
#   R/functions.R.
# Outputs: WORK/c017_robust_partNN.tsv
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
numclf <- ifelse(M[, "GB552m"] == 0, 0L, M[, "GB057c"])
D <- data.frame(
  gc = lg$glottocode, xx = as.integer(M[, "GB024e"] == 0), yy = as.integer(M[, "GB263c"] == 1), lon = lg$lon, lat = lg$lat,
  macroarea = lg$macroarea, family = lg$family, holdout = lg$holdout, ov = M[, "GB133"], numclf = numclf
)
D <- D[!is.na(D$xx) & !is.na(D$yy) & !is.na(D$macroarea), ]
msea <- with(D, macroarea == "Eurasia" & lat > 5 & lat < 30 & lon > 90 & lon < 112)
specs <- list(
  list(id = "all", label = "All languages", f = function(d) d, covs = character()),
  list(id = "discovery", label = "Discovery families only", f = function(d) d[!d$holdout, ], covs = character()),
  list(id = "holdout", label = "Held-out families only", f = function(d) d[d$holdout, ], covs = character()),
  list(id = "ov", label = "All, + verb-final covariate", f = function(d) d[!is.na(d$ov), ], covs = "ov"),
  list(id = "numclf", label = "All, + numeral classifier covariate", f = function(d) d[!is.na(d$numclf), ], covs = "numclf"),
  list(id = "ov_numclf", label = "All, + both covariates", f = function(d) d[!is.na(d$ov) & !is.na(d$numclf), ], covs = c("ov", "numclf")),
  list(id = "no_africa", label = "Without Africa", f = function(d) d[d$macroarea != "Africa", ], covs = character()),
  list(id = "no_msea", label = "Without mainland Southeast Asia", f = function(d) d[!msea[match(d$gc, D$gc)], ], covs = character()),
  list(id = "no_africa_msea", label = "Without Africa and mainland Southeast Asia", f = function(d) d[d$macroarea != "Africa" & !msea[match(d$gc, D$gc)], ], covs = character())
)
for (ma in sort(unique(D$macroarea))) {
  specs[[length(specs) + 1]] <- list(
    id = paste0("no_", gsub(" ", "_", tolower(ma))),
    label = paste("Without", ma), f = local({
      m <- ma
      function(d) d[d$macroarea != m, ]
    }), covs = character()
  )
}
specs[[length(specs) + 1]] <- list(id = "range1", label = "All, spatial range 1 degree", f = function(d) d, covs = character(), range = 1)
specs[[length(specs) + 1]] <- list(id = "range5", label = "All, spatial range 5 degrees", f = function(d) d, covs = character(), range = 5)
specs <- specs[!duplicated(sapply(specs, `[[`, "id"))]
for (i in seq_along(specs)) {
  if (i %% np != part %% np) next
  s <- specs[[i]]
  d <- s$f(D)
  t0 <- Sys.time()
  sp <- tryCatch(spfit_safe(d, gtree, s$covs, if (is.null(s$range)) MAIN_RANGE else s$range), error = function(e) c(sp_n = NA, sp_est = NA, sp_se = NA, sp_lo = NA, sp_hi = NA, sp_singular = NA, sd_phylo = NA, sd_spatial = NA, sp_loglik = NA, sp_bobyqa = NA))
  r <- data.frame(
    id = s$id, label = s$label, t(round(c(naive(d), famfit(d, s$covs), sp), 3)),
    minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  )
  f <- file.path(WORK, sprintf("c017_robust_part%02d.tsv", part))
  write.table(r, f, sep = "\t", quote = FALSE, row.names = FALSE, col.names = !file.exists(f), append = file.exists(f))
  cat(s$id, "done\n")
}
