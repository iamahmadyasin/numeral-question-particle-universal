# Title: Test the shortlist on held-out families
# Description: Selects the shortlist from the screen and fits each shortlisted
#   implication on the 63 families held out from screening.
# Inputs: WORK/gbi.rds, WORK/stageAB.tsv
# Outputs: WORK/shortlist.tsv
# Dependencies: R, lme4, readr, dplyr
# Author: Ahmad Yasin
# License: MIT

WORK <- Sys.getenv("WORK", "work")
DATA <- Sys.getenv("DATA", "data")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
suppressMessages({
  library(lme4)
  library(readr)
  library(dplyr)
})
w <- readRDS(file.path(WORK, "gbi.rds"))
M <- w$M[w$lg$holdout, ]
lg <- w$lg[w$lg$holdout, ]
x <- read.delim(file.path(WORK, "stageAB.tsv"))
sl <- x %>%
  filter(fam_lo > 0, exc_oe < 0.6, p_cons_given_ant >= 0.85, fam_ant_cons >= 10) %>%
  mutate(cid = sprintf("C%03d", row_number()))
out <- bind_rows(lapply(seq_len(nrow(sl)), function(r) {
  c0 <- sl[r, ]
  d <- data.frame(xx = as.integer(M[, c0$X] == c0$x_val), yy = as.integer(M[, c0$Y] == c0$y_val), family = lg$family, area = lg$macroarea)
  d <- d[complete.cases(d), ]
  t <- table(factor(d$xx, 0:1), factor(d$yy, 0:1))
  E <- outer(rowSums(t), colSums(t)) / sum(t)
  exc <- t["1", "0"]
  oe <- exc / E["1", "0"]
  lor <- log((t[2, 2] + .5) * (t[1, 1] + .5) / ((t[2, 1] + .5) * (t[1, 2] + .5)))
  se <- sqrt(sum(1 / (t + .5)))
  fe <- fl <- NA
  f <- tryCatch(suppressMessages(suppressWarnings(glmer(yy ~ xx + (1 + xx | family) + (1 + xx | area),
    data = d, family = binomial,
    control = glmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
  ))), error = function(e) NULL)
  if (!is.null(f)) {
    cf <- summary(f)$coefficients
    fe <- cf["xx", 1]
    fl <- cf["xx", 1] - 1.96 * cf["xx", 2]
  }
  data.frame(
    cid = c0$cid, ho_n = nrow(d), ho_n_ant = sum(d$xx == 1), ho_exc = exc, ho_exc_oe = oe, ho_p_cons = mean(d$yy[d$xx == 1]),
    ho_lor = lor, ho_lor_lo = lor - 1.96 * se, ho_fam_est = fe, ho_fam_lo = fl,
    ho_fam_with_ant = length(unique(d$family[d$xx == 1]))
  )
}))
sl <- left_join(sl, out, by = "cid") %>% mutate(ho_rep = ho_lor_lo > 0 & ho_p_cons >= 0.8)
write_tsv(sl, file.path(WORK, "shortlist.tsv"))
cat(
  "shortlist", nrow(sl), "; replicate in held-out families (naive CI>0 and P(cons|ant)>=0.8):", sum(sl$ho_rep, na.rm = TRUE),
  "; also family model CI>0 there:", sum(sl$ho_rep & sl$ho_fam_lo > 0, na.rm = TRUE), "\n"
)
