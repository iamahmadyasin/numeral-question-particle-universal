# Title: Compare noun-first orders
# Description: Fits each of five noun-first orders alone as the antecedent of a
#   clause-final polar question particle, and the numeral and 'all' orders
#   together.
# Inputs: Command-line arguments: part, number of parts. Environment variable
#   SPATIAL_RANGE (default 20). WORK/gbi.rds, DATA/global_tree.nex,
#   R/functions.R.
# Outputs: WORK/noun_first_partNN.tsv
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
nf <- function(f, v = 0) as.integer(M[, f] == v)
base <- data.frame(
  gc = lg$glottocode, yy = as.integer(M[, "GB263c"] == 1), lon = lg$lon, lat = lg$lat, macroarea = lg$macroarea, family = lg$family,
  num = nf("GB024e"), all = nf("GB203e"), adj = nf("GB193e"), dem = nf("GB025e"), gen = nf("GB065e")
)
specs <- list(
  list(id = "alone_numeral", label = "Noun before numeral (GB024e)", x = "num", covs = character()),
  list(id = "alone_all", label = "Noun before 'all' (GB203e)", x = "all", covs = character()),
  list(id = "alone_adjective", label = "Noun before adjective (GB193e)", x = "adj", covs = character()),
  list(id = "alone_demonstrative", label = "Noun before demonstrative (GB025e)", x = "dem", covs = character()),
  list(id = "alone_possessor", label = "Possessed noun before possessor (GB065e)", x = "gen", covs = character()),
  list(id = "numeral_all_none", label = "Noun before numeral, languages coded for 'all'", x = "num", covs = character(), need = "all"),
  list(id = "numeral_plus_all", label = "Noun before numeral, + noun before 'all'", x = "num", covs = "all"),
  list(id = "all_plus_numeral", label = "Noun before 'all', + noun before numeral", x = "all", covs = "num")
)
for (i in seq_along(specs)) {
  if (i %% np != part %% np) next
  s <- specs[[i]]
  d <- base
  d$xx <- d[[s$x]]
  need <- c("xx", "yy", "macroarea", s$covs, s$need)
  d <- d[complete.cases(d[, need]), ]
  sp <- tryCatch(spfit_safe(d, gtree, s$covs, MAIN_RANGE), error = function(e) c(sp_n = NA, sp_est = NA, sp_se = NA, sp_lo = NA, sp_hi = NA, sp_singular = NA, sd_phylo = NA, sd_spatial = NA, sp_loglik = NA, sp_bobyqa = NA))
  r <- data.frame(id = s$id, label = s$label, t(round(c(naive(d), famfit(d, s$covs), sp), 4)))
  f <- file.path(WORK, sprintf("noun_first_part%02d.tsv", part))
  write.table(r, f, sep = "\t", quote = FALSE, row.names = FALSE, col.names = !file.exists(f), append = file.exists(f))
  cat(s$id, "done\n")
}
