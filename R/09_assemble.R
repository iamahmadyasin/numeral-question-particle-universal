# Title: Assemble the candidate table
# Description: Joins the shortlist with the stage C estimates and assigns each
#   candidate a tier.
# Inputs: WORK/shortlist_novelty.tsv, WORK/stageC_discovery_part*.tsv,
#   WORK/stageCb_discovery_part*.tsv
# Outputs: WORK/final_candidates.tsv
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
s <- read.delim(file.path(WORK, "shortlist_novelty.tsv"))
C <- bind_rows(lapply(c(Sys.glob(file.path(WORK, "stageC_discovery_part*.tsv")), Sys.glob(file.path(WORK, "stageCb_discovery_part*.tsv"))), read.delim)) %>%
  distinct(cid, .keep_all = TRUE) %>%
  select(cid, sp_n = n, sp_est = est, sp_se = se, sp_lo = lo, sp_hi = hi, sp_singular = singular, sd_phylo, sd_spatial, sp_minutes = minutes, sp_err = err)
x <- left_join(s, C, by = "cid") %>% mutate(
  sp_ok = !is.na(sp_se) & sp_se > 0.05,
  sp_support = sp_ok & sp_lo > 0,
  holdout = case_when(
    ho_lor_lo > 0 & ho_p_cons >= 0.8 ~ "replicated",
    ho_lor > 0 & ho_p_cons >= 0.8 ~ "same direction, too few languages",
    TRUE ~ "not replicated"
  ),
  known = ifelse(verkerk != "", "tested by Verkerk", "not in Verkerk's 191"),
  tier = case_when(
    sp_support & holdout == "replicated" ~ "A",
    sp_support & holdout == "same direction, too few languages" ~ "B",
    sp_support ~ "C", TRUE ~ "dropped"
  )
)
write_tsv(x, file.path(WORK, "final_candidates.tsv"))
cat("fitted", sum(!is.na(x$sp_est)), "of", nrow(x), "; degenerate fits", sum(!is.na(x$sp_est) & !x$sp_ok), "\n")
print(table(x$tier, x$known))
