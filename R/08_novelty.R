# Title: Flag shortlisted pairs already tested
# Description: Marks each shortlisted pair whose features, traced back to their
#   Grambank sources, match a pair tested by Verkerk et al. (2025).
# Inputs: WORK/gbi.rds, WORK/verkerk_known_pairs.tsv, WORK/shortlist.tsv
# Outputs: WORK/shortlist_novelty.tsv
# Dependencies: R, readr, dplyr
# Author: Ahmad Yasin
# License: MIT

WORK <- Sys.getenv("WORK", "work")
DATA <- Sys.getenv("DATA", "data")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
suppressMessages({
  library(readr)
  library(dplyr)
})
w <- readRDS(file.path(WORK, "gbi.rds"))
k <- read.delim(file.path(WORK, "verkerk_known_pairs.tsv"))
s <- read.delim(file.path(WORK, "shortlist.tsv"))
gb <- function(f) unique(sub("^(GB[0-9]+).*$", "\\1", grep("^GB[0-9]+$", w$S[[f]], value = TRUE)))
s$verkerk <- sapply(seq_len(nrow(s)), function(i) {
  a <- gb(s$X[i])
  b <- gb(s$Y[i])
  h <- k[(k$if_gb %in% a & k$then_gb %in% b) | (k$if_gb %in% b & k$then_gb %in% a), ]
  if (nrow(h) == 0) "" else paste(unique(paste0(h$code, " (", h$short, ")")), collapse = "; ")
})
s$X_desc <- w$desc[s$X]
s$Y_desc <- w$desc[s$Y]
write_tsv(s, file.path(WORK, "shortlist_novelty.tsv"))
cat("already tested by Verkerk et al.:", sum(s$verkerk != ""), "of", nrow(s), "\n")
