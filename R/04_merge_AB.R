# Title: Merge screen stages A and B
# Description: Joins the stage A tables for pairs with |z| > 3 with the stage B
#   model estimates.
# Inputs: WORK/stageA.tsv, WORK/stageB_part*.tsv
# Outputs: WORK/stageAB.tsv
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
A <- read.delim(file.path(WORK, "stageA.tsv"))
A <- A[abs(A$z) > 3, ]
A$row <- seq_len(nrow(A))
B <- bind_rows(lapply(Sys.glob(file.path(WORK, "stageB_part*.tsv")), read.delim)) %>%
  distinct(row, .keep_all = TRUE) %>%
  select(row, n_fam = n, fam_est, fam_lo, fam_hi, singular, err)
x <- left_join(A, B, by = "row") %>% mutate(fam_sig = !is.na(fam_lo) & fam_lo > 0)
write_tsv(x, file.path(WORK, "stageAB.tsv"))
cat("pairs with |z|>3:", nrow(x), "; family model fitted:", sum(!is.na(x$fam_est)), "; family CI above 0:", sum(x$fam_sig), "\n")
