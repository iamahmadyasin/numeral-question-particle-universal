# Title: Build the language-by-feature matrix
# Description: Builds the binary language-by-feature matrix from logically
#   curated Grambank (GBI), the source sets used to exclude logically dependent
#   feature pairs, and a fixed hold-out of about 20% of families stratified by
#   family size and macroarea.
# Inputs: Command-line arguments: GBI directory, output directory. Reads
#   logicalGBI.csv, cldf/languages.csv and cldf/parameters.csv from the GBI
#   directory.
# Outputs: gbi.rds in the output directory.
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
args <- commandArgs(TRUE)
gbi <- args[1]
out <- args[2]
x <- read_csv(file.path(gbi, "logicalGBI.csv"), show_col_types = FALSE, col_types = cols(.default = "c"))[, -1]
lg <- read_csv(file.path(gbi, "cldf/languages.csv"), show_col_types = FALSE)
p <- read_csv(file.path(gbi, "cldf/parameters.csv"), show_col_types = FALSE)
feats <- setdiff(names(x), "glottocode")
lg <- lg %>%
  filter(level == "language") %>%
  transmute(glottocode, name, macroarea = glottolog.macroarea, lat = latitude, lon = longitude, family = ifelse(is.na(level1), glottocode, level1))
x <- x %>% inner_join(lg %>% select(glottocode), by = "glottocode")
multi <- feats[sapply(feats, function(k) any(x[[k]] == "2", na.rm = TRUE))]
M <- sapply(feats, function(k) {
  v <- x[[k]]
  r <- rep(NA_integer_, length(v))
  if (k %in% multi) {
    r[v == "1"] <- 1L
    r[v == "2"] <- 0L
  } else {
    r[v == "1"] <- 1L
    r[v == "0"] <- 0L
  }
  r
})
rownames(M) <- x$glottocode
src0 <- setNames(strsplit(gsub("\\s", "", p$original.names), "&"), p$new.name)
cond <- setNames(sub("\\s*==.*$", "", p$condition.if.feature.conditioned), p$new.name)
srcs <- function(f, seen = character()) {
  if (f %in% seen) {
    return(character())
  }
  s <- src0[[f]]
  c0 <- cond[[f]]
  if (!is.na(c0) && c0 %in% names(src0)) s <- c(s, c0, srcs(c0, c(seen, f)))
  unique(c(f, s))
}
S <- lapply(setNames(feats, feats), srcs)
dep <- outer(feats, feats, Vectorize(function(a, b) length(intersect(S[[a]], S[[b]])) > 0))
dimnames(dep) <- list(feats, feats)
set.seed(2026)
fam <- lg %>%
  filter(glottocode %in% x$glottocode) %>%
  group_by(family) %>%
  summarise(n = n(), area = names(sort(table(macroarea), decreasing = TRUE))[1], .groups = "drop") %>%
  mutate(size = cut(n, c(0, 1, 4, 19, Inf), labels = c("1", "2-4", "5-19", "20+")))
hold <- fam %>%
  group_by(size, area) %>%
  group_modify(~ .x[sample(nrow(.x), round(0.2 * nrow(.x))), ]) %>%
  ungroup()
lg <- lg %>%
  filter(glottocode %in% x$glottocode) %>%
  mutate(holdout = family %in% hold$family)
saveRDS(list(
  M = M, lg = lg[match(rownames(M), lg$glottocode), ], dep = dep, S = S, multi = multi,
  desc = setNames(p$description, p$new.name)
), file.path(out, "gbi.rds"))
cat("languages", nrow(M), " features", ncol(M), " multistate", length(multi), "\n")
cat("families", nrow(fam), " held-out families", nrow(hold), " held-out languages", sum(lg$holdout), "\n")
cat("unordered pairs", choose(ncol(M), 2), " logically dependent", sum(dep[upper.tri(dep)]), "\n")
