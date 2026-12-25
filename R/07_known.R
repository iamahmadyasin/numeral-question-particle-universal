# Title: List pairs tested by Verkerk et al.
# Description: Extracts the Grambank feature pairs that Verkerk et al. (2025)
#   tested, from their formal formulas.
# Inputs: DATA/verkerk_results.txt
# Outputs: WORK/verkerk_known_pairs.tsv
# Dependencies: R, readr
# Author: Ahmad Yasin
# License: MIT

WORK <- Sys.getenv("WORK", "work")
DATA <- Sys.getenv("DATA", "data")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
suppressMessages(library(readr))
r <- read_tsv(file.path(DATA, "verkerk_results.txt"), show_col_types = FALSE, quote = "")
k <- do.call(rbind, lapply(seq_len(nrow(r)), function(i) {
  f <- r$formal.formula[i]
  if (is.na(f)) {
    return(NULL)
  }
  parts <- strsplit(f, ">")[[1]]
  if (length(parts) < 2) {
    return(NULL)
  }
  ifs <- unique(regmatches(parts[1], gregexpr("GB[0-9]+", parts[1]))[[1]])
  thens <- unique(regmatches(parts[2], gregexpr("GB[0-9]+", parts[2]))[[1]])
  expand.grid(if_gb = ifs, then_gb = thens, code = r$code[i], short = r$Universal.shorter[i], supported = r$supported[i], stringsAsFactors = FALSE)
}))
write_tsv(k, file.path(WORK, "verkerk_known_pairs.tsv"))
cat(nrow(k), "GB pairs from", length(unique(k$code)), "universals\n")
