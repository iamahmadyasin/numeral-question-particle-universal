# Title: Compare the fast models with Verkerk et al.
# Description: Compares the fast refits of the benchmark universals with the
#   published estimates of Verkerk et al. (2025).
# Inputs: /home/user/work/verkerk_pub11.tsv,
#   /home/user/work/verkerk_posterior_by_universal.tsv,
#   /home/user/work/fast/*_naive.csv, *_family.csv and *_spphylo.csv
# Outputs: /home/user/work/comparison.tsv
# Dependencies: R, readr, dplyr
# Author: Ahmad Yasin
# License: MIT

suppressMessages({
  library(readr)
  library(dplyr)
})
pub <- read_tsv("/home/user/work/verkerk_pub11.tsv", show_col_types = FALSE)
post <- read_tsv("/home/user/work/verkerk_posterior_by_universal.tsv", show_col_types = FALSE)
fs <- list.files("/home/user/work/fast", pattern = "_(naive|family|spphylo)\\.csv$", full.names = TRUE)
me <- bind_rows(lapply(fs, function(f) read_csv(f, show_col_types = FALSE, col_types = cols(.default = "c"))))
me <- me %>% mutate(across(c(n, est, lo, hi, minutes), as.numeric))
sig <- function(lo, hi) ifelse(is.na(lo), NA, ifelse(lo > 0 | hi < 0, "yes", "no"))
w <- function(m) {
  me %>%
    filter(model == m) %>%
    transmute(code = universal, !!paste0(m, "_n") := n, !!paste0(m, "_est") := round(est, 2), !!paste0(m, "_ci") := sprintf("%.2f to %.2f", lo, hi), !!paste0(m, "_sig") := sig(lo, hi), !!paste0(m, "_min") := round(minutes, 1))
}
out <- pub %>%
  left_join(w("naive")) %>%
  left_join(w("family")) %>%
  left_join(w("spphylo")) %>%
  left_join(post %>% select(code = universal_code, share_supported), by = "code") %>%
  mutate(
    pub_naive_sig = sig(UNCON_low_95_CI, UNCON_upp_95_CI), pub_fam_sig = sig(FAM_low_95_CI, FAM_upp_95_CI),
    pub_sp_sig = ifelse(share_supported > 0.5, "yes", "no")
  )
print(as.data.frame(out %>% select(code, main_n, naive_n, UNCON_Estimate, naive_est, pub_naive_sig, naive_sig, fam_n, family_n, FAM_Estimate, family_est, pub_fam_sig, family_sig, SPAPHY_median_Estimate, spphylo_est, spphylo_ci, share_supported, pub_sp_sig, spphylo_sig, spphylo_min, supported)))
write_tsv(out, "/home/user/work/comparison.tsv")
