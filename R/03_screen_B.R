# Title: Screen stage B: family-and-macroarea model
# Description: Fits the consequent on the antecedent with family and macroarea
#   random intercepts and slopes, for each pair with |z| > 3 in stage A, on the
#   discovery languages.
# Inputs: Command-line arguments: part, number of parts. WORK/gbi.rds,
#   WORK/stageA.tsv.
# Outputs: WORK/stageB_partNN.tsv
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
args <- commandArgs(TRUE)
part <- as.integer(args[1])
nparts <- as.integer(args[2])
w <- readRDS(file.path(WORK, "gbi.rds"))
keep <- !w$lg$holdout
M <- w$M[keep, ]
lg <- w$lg[keep, ]
A <- read.delim(file.path(WORK, "stageA.tsv"))
A <- A[abs(A$z) > 3, ]
idx <- seq_len(nrow(A))
idx <- idx[(idx %% nparts) == (part %% nparts)]
outf <- sprintf(file.path(WORK, "stageB_part%02d.tsv"), part)
done <- if (file.exists(outf)) read.delim(outf)$row else integer()
for (r in setdiff(idx, done)) {
  a <- A[r, ]
  d <- data.frame(
    xx = as.integer(M[, a$X] == a$x_val), yy = as.integer(M[, a$Y] == a$y_val),
    family = lg$family, area = lg$macroarea
  )
  d <- d[complete.cases(d), ]
  t0 <- Sys.time()
  est <- se <- NA
  sing <- NA
  msg <- ""
  fit <- tryCatch(suppressMessages(suppressWarnings(glmer(yy ~ xx + (1 + xx | family) + (1 + xx | area),
    data = d, family = binomial,
    control = glmerControl(optimizer = "bobyqa", calc.derivs = FALSE)
  ))), error = function(e) {
    msg <<- conditionMessage(e)
    NULL
  })
  if (!is.null(fit)) {
    cf <- summary(fit)$coefficients
    est <- cf["xx", 1]
    se <- cf["xx", 2]
    sing <- isSingular(fit)
  }
  o <- data.frame(
    row = r, X = a$X, Y = a$Y, x_val = a$x_val, y_val = a$y_val, n = nrow(d), fam_est = est, fam_se = se,
    fam_lo = est - 1.96 * se, fam_hi = est + 1.96 * se, singular = sing,
    secs = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), err = substr(msg, 1, 80)
  )
  write.table(o, outf, sep = "\t", quote = FALSE, row.names = FALSE, col.names = !file.exists(outf), append = file.exists(outf))
}
