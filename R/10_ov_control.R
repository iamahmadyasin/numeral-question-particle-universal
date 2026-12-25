# Title: Control for verb-final order
# Description: Refits each tier A and B candidate with verb-final order (GB133)
#   as a covariate in the family-and-macroarea model, on the discovery
#   languages.
# Inputs: WORK/gbi.rds, WORK/final_candidates.tsv
# Outputs: WORK/ov_control.tsv
# Dependencies: R, lme4, readr
# Author: Ahmad Yasin
# License: MIT

WORK <- Sys.getenv("WORK", "work")
DATA <- Sys.getenv("DATA", "data")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
suppressMessages({
  library(lme4)
  library(readr)
})
w <- readRDS(file.path(WORK, "gbi.rds"))
keep <- !w$lg$holdout
M <- w$M[keep, ]
lg <- w$lg[keep, ]
x <- read.delim(file.path(WORK, "final_candidates.tsv"))
x <- x[x$tier %in% c("A", "B"), ]
out <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) {
  c0 <- x[i, ]
  d <- data.frame(xx = as.integer(M[, c0$X] == c0$x_val), yy = as.integer(M[, c0$Y] == c0$y_val), ov = M[, "GB133"], family = lg$family, area = lg$macroarea)
  d <- d[complete.cases(d), ]
  f <- function(fm) {
    m <- tryCatch(suppressMessages(suppressWarnings(glmer(fm,
      data = d, family = binomial,
      control = glmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
    ))), error = function(e) NULL)
    if (is.null(m)) {
      return(c(NA, NA))
    }
    cf <- summary(m)$coefficients
    c(cf["xx", 1], cf["xx", 2])
  }
  a <- f(yy ~ xx + (1 + xx | family) + (1 + xx | area))
  b <- f(yy ~ xx + ov + (1 + xx | family) + (1 + xx | area))
  data.frame(
    cid = c0$cid, n = nrow(d), est = round(a[1], 2), lo = round(a[1] - 1.96 * a[2], 2), est_ov = round(b[1], 2), lo_ov = round(b[1] - 1.96 * b[2], 2),
    p_ov_given_ant = round(mean(d$ov[d$xx == 1]), 2), p_ov_all = round(mean(d$ov), 2)
  )
}))
print(out)
write_tsv(out, file.path(WORK, "ov_control.tsv"))
