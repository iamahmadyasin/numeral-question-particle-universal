# Title: Pick the benchmark universals
# Description: Selects ten benchmark universals from Verkerk et al. (2025),
#   stratified by domain, with seed 2026.
# Inputs: /home/user/work/verkerk_posterior_by_universal.tsv,
#   /home/user/dl/verkerk/repo/results
# Outputs: /home/user/work/picked10.tsv
# Dependencies: R, dplyr, readr
# Author: Ahmad Yasin
# License: MIT

suppressMessages({
  library(dplyr)
  library(readr)
})
s <- read_tsv("/home/user/work/verkerk_posterior_by_universal.tsv", show_col_types = FALSE)
R <- "/home/user/dl/verkerk/repo/results"
s <- s %>% filter(dir.exists(file.path(R, universal_code, "brms_spphylo.single")), dir.exists(file.path(R, universal_code, "brms.single")))
set.seed(2026)
quota <- c("narrow word order" = 3, "broad word order" = 3, "hierarchy" = 2, "other" = 2)
pick <- bind_rows(lapply(names(quota), function(k) {
  s %>%
    filter(Domain_general == k) %>%
    slice_sample(n = quota[[k]])
}))
write_tsv(pick, "/home/user/work/picked10.tsv")
print(pick %>% select(universal_code, Domain_general, Universal.shorter, share_supported, n), width = 200)
