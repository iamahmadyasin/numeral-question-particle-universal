# Title: Replication in WALS
# Description: Recodes the relevant WALS features and fits four candidate
#   implications, including the focal one, with both models; also reports coding
#   agreement with Grambank and the focal implication on WALS languages outside
#   the Grambank sample.
# Inputs: DATA/crossling-curated/raw_data/wals/values.csv and languages.csv,
#   WORK/gbi.rds, DATA/global_tree.nex, R/functions.R.
# Outputs: WORK/wals_check.tsv, WORK/wals_agreement.tsv,
#   WORK/wals_new_languages.tsv
# Dependencies: R, lme4, ape, Matrix
# Author: Ahmad Yasin
# License: MIT

WORK <- Sys.getenv("WORK", "work")
DATA <- Sys.getenv("DATA", "data")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
suppressMessages({
  library(lme4)
  library(ape)
  library(Matrix)
})
W <- file.path(DATA, "crossling-curated", "raw_data", "wals")
val <- read.csv(file.path(W, "values.csv"), stringsAsFactors = FALSE)
wl <- read.csv(file.path(W, "languages.csv"), stringsAsFactors = FALSE)
g <- readRDS(file.path(WORK, "gbi.rds"))
gtree <- read.nexus(file.path(DATA, "global_tree.nex"))
wl <- wl[wl$Glottocode != "" & !is.na(wl$Glottocode), ]
getw <- function(p) {
  v <- val[val$Parameter_ID == p, c("Language_ID", "Value")]
  v$gc <- wl$Glottocode[match(v$Language_ID, wl$ID)]
  v <- v[!is.na(v$gc), ]
  agg <- tapply(as.integer(v$Value), v$gc, function(z) if (length(unique(z)) == 1) z[1] else NA)
  agg
}
getg <- function(f, x) {
  z <- as.integer(g$M[, f] == x)
  names(z) <- rownames(g$M)
  z
}
gcs <- unique(c(rownames(g$M), wl$Glottocode))
L <- data.frame(gc = gcs, stringsAsFactors = FALSE)
i <- match(L$gc, g$lg$glottocode)
j <- match(L$gc, wl$Glottocode)
L$family <- ifelse(!is.na(i), g$lg$family[i], paste0("W_", wl$Family[j]))
L$macroarea <- ifelse(!is.na(i), g$lg$macroarea[i], wl$Macroarea[j])
L$lat <- ifelse(!is.na(i), g$lg$lat[i], wl$Latitude[j])
L$lon <- ifelse(!is.na(i), g$lg$lon[i], wl$Longitude[j])
L$holdout <- ifelse(!is.na(i), g$lg$holdout[i], NA)
L$in_gbi <- !is.na(i)
w89 <- getw("89A")
n89 <- ifelse(w89 == 2, 1L, ifelse(w89 == 1, 0L, NA))
w92 <- getw("92A")
f92 <- setNames(ifelse(w92 == 2, 1L, ifelse(w92 %in% c(1, 3, 4), 0L, NA)), names(w92))
f92b <- setNames(ifelse(w92 %in% c(2, 5), 1L, ifelse(w92 %in% c(1, 3, 4), 0L, NA)), names(w92))
w69 <- getw("69A")
t69 <- setNames(ifelse(w69 %in% 1:4, 1L, ifelse(w69 == 5, 0L, NA)), names(w69))
w90 <- getw("90A")
w90b <- getw("90B")
ih <- setNames(rep(NA_integer_, length(w90)), names(w90))
ih[] <- ifelse(w90 == 3, 1L, ifelse(!is.na(w90), 0L, NA))
nb <- names(w90b)[w90b == 3]
ih[intersect(nb, names(ih))] <- 1L
ih0 <- 1L - ih
w94 <- getw("94A")
s94 <- ifelse(w94 == 2, 1L, ifelse(w94 == 1, 0L, NA))
tests <- list(
  list(id = "C017", kind = "WALS both sides", X = n89, Y = f92, xl = "Noun-Numeral (89A)", yl = "final polar Q particle (92A)"),
  list(id = "C017s", kind = "WALS both sides, 'either position' = final", X = n89, Y = f92b, xl = "Noun-Numeral (89A)", yl = "final or either-position Q particle (92A)"),
  list(id = "C017g", kind = "Grambank antecedent, WALS consequent", X = getg("GB024e", 0), Y = f92, xl = "N-Num (GB024e)", yl = "final polar Q particle (92A)"),
  list(id = "C074", kind = "Grambank antecedent, WALS consequent", X = getg("GB039c", 1), Y = t69, xl = "noun-number allomorphy (GB039c)", yl = "tense-aspect inflection on verb (69A)"),
  list(id = "C004", kind = "Grambank antecedent, WALS consequent", X = getg("GB022c", 1), Y = ih0, xl = "prenominal articles (GB022c)", yl = "no internally headed RC (90A/90B)"),
  list(id = "C008", kind = "Grambank antecedent, WALS weak proxy", X = getg("GB023c", 0), Y = 1L - s94, xl = "no postnominal articles (GB023c)", yl = "initial (not final) adverbial subordinator (94A)")
)
mk <- function(t) {
  d <- L
  d$xx <- t$X[d$gc]
  d$yy <- t$Y[d$gc]
  d[!is.na(d$xx) & !is.na(d$yy) & !is.na(d$macroarea) & d$macroarea != "", ]
}
naive <- function(d) {
  tb <- table(factor(d$xx, 0:1), factor(d$yy, 0:1))
  e <- outer(rowSums(tb), colSums(tb)) / sum(tb)
  c(
    n = nrow(d), n_fam = length(unique(d$family)), n11 = tb[2, 2], n10 = tb[2, 1], n01 = tb[1, 2], n00 = tb[1, 1],
    p_cons = tb[2, 2] / sum(tb[2, ]), base = mean(d$yy), exc_oe = tb[2, 1] / e[2, 1], lor = log(((tb[2, 2] + .5) * (tb[1, 1] + .5)) / ((tb[2, 1] + .5) * (tb[1, 2] + .5)))
  )
}
famfit <- function(d) {
  d$family <- factor(d$family)
  d$area <- factor(d$macroarea)
  m <- tryCatch(glmer(yy ~ xx + (1 + xx | family) + (1 + xx | area), d, binomial, control = glmerControl(optimizer = "bobyqa", calc.derivs = FALSE)), error = function(e) NULL)
  if (is.null(m)) {
    return(c(fam_est = NA, fam_lo = NA, fam_hi = NA, int_est = NA, int_lo = NA, int_hi = NA))
  }
  cf <- summary(m)$coefficients["xx", ]
  m2 <- tryCatch(glmer(yy ~ xx + (1 | family) + (1 | area), d, binomial, control = glmerControl(optimizer = "bobyqa")), error = function(e) NULL)
  c2 <- if (is.null(m2)) c(NA, NA) else summary(m2)$coefficients["xx", 1:2]
  c(fam_est = cf[[1]], fam_lo = cf[[1]] - 1.96 * cf[[2]], fam_hi = cf[[1]] + 1.96 * cf[[2]], int_est = c2[[1]], int_lo = c2[[1]] - 1.96 * c2[[2]], int_hi = c2[[1]] + 1.96 * c2[[2]])
}
MAIN_RANGE <- as.numeric(Sys.getenv("SPATIAL_RANGE", "20"))
FN <- new.env()
sys.source(file.path(Sys.getenv("CODE", "R"), "functions.R"), envir = FN)
spfit <- function(d0) FN$spfit_safe(d0, gtree, range_deg = MAIN_RANGE)[c("sp_n", "sp_est", "sp_lo", "sp_hi", "sp_singular")]
out <- list()
for (t in tests) {
  for (sub in c("all", "holdout")) {
    d <- mk(t)
    if (sub == "holdout") d <- d[!is.na(d$holdout) & d$holdout, ]
    r <- c(naive(d), famfit(d))
    sp <- if (sub == "all") tryCatch(spfit(d), error = function(e) c(sp_n = NA, sp_est = NA, sp_lo = NA, sp_hi = NA, sp_singular = NA)) else c(sp_n = NA, sp_est = NA, sp_lo = NA, sp_hi = NA, sp_singular = NA)
    out[[length(out) + 1]] <- data.frame(id = t$id, sample = sub, kind = t$kind, antecedent = t$xl, consequent = t$yl, t(round(c(r, sp), 3)), n_not_in_gbi = sum(!d$in_gbi))
    cat(t$id, sub, "done\n")
  }
}
res <- do.call(rbind, out)
write.table(res, file.path(WORK, "wals_check.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
ag <- function(a, b) {
  k <- intersect(names(a)[!is.na(a)], names(b)[!is.na(b)])
  c(n = length(k), agree = round(mean(a[k] == b[k]), 3))
}
agr <- rbind(
  c(wals = "89A Noun-Numeral", grambank = "GB024e = 0", ag(n89, getg("GB024e", 0))),
  c(wals = "92A final particle", grambank = "GB263c = 1", ag(f92, getg("GB263c", 1))),
  c(wals = "69A tense-aspect inflection", grambank = "GB777drm = 1", ag(t69, getg("GB777drm", 1))),
  c(wals = "90A/90B internally headed RC", grambank = "GB606m = 1", ag(ih, getg("GB606m", 1)))
)
write.table(agr, file.path(WORK, "wals_agreement.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(agr)
d <- mk(tests[[1]])
d <- d[!d$in_gbi, ]
nw <- data.frame(
  id = "C017", sample = "WALS languages not in Grambank GBI", t(round(c(naive(d), famfit(d)), 3)),
  macroareas = paste(names(table(d$macroarea)), table(d$macroarea), sep = ":", collapse = "; ")
)
write.table(nw, file.path(WORK, "wals_new_languages.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(nw)
