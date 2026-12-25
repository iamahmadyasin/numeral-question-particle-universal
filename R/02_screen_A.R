# Title: Screen stage A: contingency tables
# Description: Computes a 2x2 table for every pair of non-dependent features on
#   the discovery languages and reads the implication off the cell with the
#   lowest observed-to-expected ratio.
# Inputs: WORK/gbi.rds
# Outputs: WORK/stageA.tsv
# Dependencies: R, dplyr, readr
# Author: Ahmad Yasin
# License: MIT

WORK <- Sys.getenv("WORK", "work")
DATA <- Sys.getenv("DATA", "data")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
suppressMessages({
  library(dplyr)
  library(readr)
})
w <- readRDS(file.path(WORK, "gbi.rds"))
M <- w$M[!w$lg$holdout, ]
fam <- w$lg$family[!w$lg$holdout]
f <- colnames(M)
res <- vector("list", choose(length(f), 2))
k <- 0
for (i in 1:(length(f) - 1)) {
  for (j in (i + 1):length(f)) {
    if (w$dep[i, j]) next
    a <- M[, i]
    b <- M[, j]
    ok <- !is.na(a) & !is.na(b)
    n <- sum(ok)
    if (n < 200) next
    a <- a[ok]
    b <- b[ok]
    fm <- fam[ok]
    t <- c(n00 = sum(a == 0 & b == 0), n01 = sum(a == 0 & b == 1), n10 = sum(a == 1 & b == 0), n11 = sum(a == 1 & b == 1))
    ra <- c(sum(a == 0), sum(a == 1))
    rb <- c(sum(b == 0), sum(b == 1))
    if (min(ra, rb) < 20) next
    E <- c(ra[1] * rb[1], ra[1] * rb[2], ra[2] * rb[1], ra[2] * rb[2]) / n
    oe <- t / E
    cmin <- which.min(oe)
    lor <- log((t["n11"] + .5) * (t["n00"] + .5) / ((t["n10"] + .5) * (t["n01"] + .5)))
    se <- sqrt(sum(1 / (t + .5)))
    xa <- c(0, 0, 1, 1)[cmin]
    yb <- c(0, 1, 0, 1)[cmin]
    ant <- a == xa
    cons <- b == (1 - yb)
    k <- k + 1
    res[[k]] <- data.frame(
      X = f[i], Y = f[j], x_val = xa, y_val = 1 - yb, n = n,
      n00 = t[1], n01 = t[2], n10 = t[3], n11 = t[4], lor = unname(lor), z = unname(lor / se),
      exc = t[cmin], exc_oe = oe[cmin], p_cons_given_ant = mean(cons[ant]), base_cons = mean(cons),
      n_ant = sum(ant), fam_ant_cons = length(unique(fm[ant & cons])), fam_exc = length(unique(fm[ant & !cons])),
      fam_total = length(unique(fm))
    )
  }
}
r <- bind_rows(res[1:k])
rownames(r) <- NULL
write_tsv(r, file.path(WORK, "stageA.tsv"))
cat("pairs tested", nrow(r), "\n")
cat(
  "|z|>3:", sum(abs(r$z) > 3), "  and exception O/E<0.5:", sum(abs(r$z) > 3 & r$exc_oe < 0.5),
  "  and >=30 with antecedent and >=10 families:", sum(abs(r$z) > 3 & r$exc_oe < 0.5 & r$n_ant >= 30 & r$fam_ant_cons >= 10), "\n"
)
