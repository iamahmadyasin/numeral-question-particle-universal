# Title: Summarize Verkerk et al.'s posterior estimates
# Description: Summarizes the per-tree posterior estimates of Verkerk et al.
#   (2025) for each universal.
# Inputs: Command-line arguments: posterior estimates file, sample sizes file.
# Outputs: /home/user/work/verkerk_posterior_by_universal.tsv
# Dependencies: R, dplyr, readr
# Author: Ahmad Yasin
# License: MIT

suppressMessages({
  library(dplyr)
  library(readr)
})
d <- read_tsv(commandArgs(TRUE)[1], show_col_types = FALSE)
n <- read_csv(commandArgs(TRUE)[2], show_col_types = FALSE)
s <- d %>%
  filter(term == "fixed_V3") %>%
  group_by(universal_code, Domain_general, Universal.shorter) %>%
  summarise(trees = n(), share_supported = mean(!crosszero), med_est = median(Estimate), .groups = "drop") %>%
  left_join(n %>% select(universal_code = Universal, n = uncontrolled_spatfphylo_n), by = "universal_code")
write_tsv(s, "/home/user/work/verkerk_posterior_by_universal.tsv")
print(table(s$Domain_general, s$share_supported > 0.5))
print(summary(s$n))
