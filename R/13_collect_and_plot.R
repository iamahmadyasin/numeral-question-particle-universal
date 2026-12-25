# Title: Collect results and draw the figures
# Description: Collects the result tables into results/ and draws the map
#   (Figure 1) and the estimates plot (Figure 2).
# Inputs: WORK/c017_robust_part*.tsv, WORK/extra_checks_part*.tsv,
#   WORK/noun_first_part*.tsv, WORK/wals_check.tsv, WORK/gbi.rds
# Outputs: results/*.tsv, figures/fig1_map.pdf and .png,
#   figures/fig2_estimates.pdf and .png
# Dependencies: R, ggplot2, maps, sf
# Author: Ahmad Yasin
# License: MIT

WORK <- Sys.getenv("WORK", "work")
DATA <- Sys.getenv("DATA", "data")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
suppressMessages({
  library(ggplot2)
  library(maps)
  library(sf)
})
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)
rob <- do.call(rbind, lapply(Sys.glob(file.path(WORK, "c017_robust_part*.tsv")), read.delim))
ord <- c(
  "all", "discovery", "holdout", "ov", "numclf", "ov_numclf", "no_africa", "no_msea", "no_africa_msea", "no_australia", "no_eurasia",
  "no_north_america", "no_papunesia", "no_south_america", "range1", "range5"
)
rob <- rob[order(match(rob$id, ord, nomatch = 99), rob$id), ]
write.table(rob, "results/c017_robustness.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
ex <- Sys.glob(file.path(WORK, "extra_checks_part*.tsv"))
if (length(ex)) {
  X <- do.call(rbind, lapply(ex, function(f) {
    d <- read.delim(f)
    for (k in c("dem_int", "adj_int")) if (!k %in% names(d)) d[[k]] <- NA
    d[, sort(names(d))]
  }))
  write.table(X[order(X$id), ], "results/extra_checks.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
}
nfp <- Sys.glob(file.path(WORK, "noun_first_part*.tsv"))
if (length(nfp)) {
  NF <- do.call(rbind, lapply(nfp, read.delim))
  write.table(NF[order(NF$id), ], "results/noun_first_orders.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
}
wals <- read.delim(file.path(WORK, "wals_check.tsv"))
write.table(wals, "results/wals_check.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
for (f in c("stageA.tsv", "stageAB.tsv", "shortlist_novelty.tsv", "wals_agreement.tsv", "wals_new_languages.tsv")) file.copy(file.path(WORK, f), file.path("results", f), overwrite = TRUE)
g <- readRDS(file.path(WORK, "gbi.rds"))
M <- g$M
lg <- g$lg
fam <- unique(lg$family)
write.table(
  data.frame(
    languages = nrow(M), features = ncol(M), dependent_pairs = sum(g$dep[upper.tri(g$dep)]), families = length(fam),
    heldout_families = length(unique(lg$family[lg$holdout])), heldout_languages = sum(lg$holdout)
  ),
  "results/data_summary.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)
L <- data.frame(
  glottocode = lg$glottocode, name = lg$name, family = lg$family, macroarea = lg$macroarea, latitude = lg$lat, longitude = lg$lon,
  heldout_family = lg$holdout, GB024e = M[, "GB024e"], GB263c = M[, "GB263c"], GB133 = M[, "GB133"]
)
L <- L[!is.na(L$GB024e) & !is.na(L$GB263c), ]
write.table(L, "results/c017_languages.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

crs <- "+proj=eqearth +lon_0=10 +datum=WGS84"
sf_use_s2(FALSE)
w <- st_as_sf(maps::map("world", fill = TRUE, plot = FALSE))
w <- w[w$ID != "Antarctica", ]
w <- suppressWarnings(suppressMessages(st_make_valid(w)))
w <- suppressWarnings(suppressMessages(st_break_antimeridian(w, lon_0 = 10)))
w <- suppressWarnings(st_transform(w, crs))
grat <- st_transform(st_graticule(lon = seq(-180, 180, 60), lat = seq(-60, 60, 30)), crs)
P <- L[!is.na(L$latitude) & !is.na(L$longitude), ]
P$order <- factor(ifelse(P$GB024e == 0, "Noun\u2013Numeral", "Numeral\u2013Noun"), levels = c("Noun\u2013Numeral", "Numeral\u2013Noun"))
cnt <- table(P$order, P$GB263c)
lev <- sprintf("(%s) %s languages: %d, of which %d%% have a clause-final particle", c("a", "b"), levels(P$order), rowSums(cnt), round(100 * cnt[, "1"] / rowSums(cnt)))
P$panel <- factor(lev[as.integer(P$order)], levels = lev)
P$particle <- factor(ifelse(P$GB263c == 1, "Clause-final particle", "Particle not clause-final"), levels = c("Clause-final particle", "Particle not clause-final"))
P <- st_transform(st_as_sf(P, coords = c("longitude", "latitude"), crs = 4326), crs)
P <- P[order(P$particle == "Particle not clause-final"), ]
p1 <- ggplot() +
  geom_sf(data = grat, colour = "grey85", linewidth = 0.2) +
  geom_sf(data = w, fill = "grey90", colour = "grey70", linewidth = 0.1) +
  geom_sf(data = P, aes(colour = particle, shape = particle, fill = particle), size = 1.3, stroke = 0.4) +
  scale_colour_manual(values = c("#0072B2", "#D55E00"), name = NULL) +
  scale_fill_manual(values = c("#0072B2", "#D55E00"), name = NULL) +
  scale_shape_manual(values = c(21, 24), name = NULL) +
  facet_wrap(~panel, ncol = 1) +
  coord_sf(crs = crs, expand = FALSE, ylim = c(-6.2e6, 8.2e6)) +
  theme_void(base_size = 10) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold", margin = margin(b = 3)), panel.spacing = unit(6, "pt"))
ggsave("figures/fig1_map.pdf", p1, width = 7, height = 7.6, device = cairo_pdf)
ggsave("figures/fig1_map.png", p1, width = 7, height = 7.6, dpi = 250, bg = "white")

grp <- c(
  all = "Sample", discovery = "Sample", holdout = "Sample", ov = "Covariates", numclf = "Covariates", ov_numclf = "Covariates",
  no_africa = "Regions left out", no_msea = "Regions left out", no_africa_msea = "Regions left out", no_australia = "Regions left out",
  no_eurasia = "Regions left out", no_north_america = "Regions left out", no_papunesia = "Regions left out", no_south_america = "Regions left out",
  range1 = "Spatial range", range5 = "Spatial range"
)
lab <- c(
  all = "All languages", discovery = "Discovery families", holdout = "Held-out families", ov = "+ verb-final order (GB133)",
  numclf = "+ numeral classifiers", ov_numclf = "+ both covariates", no_africa = "Africa", no_msea = "Mainland Southeast Asia",
  no_africa_msea = "Africa and mainland SE Asia", no_australia = "Australia", no_eurasia = "Eurasia", no_north_america = "North America",
  no_papunesia = "Papunesia", no_south_america = "South America", range1 = "1 degree", range5 = "5 degrees"
)
F <- rbind(
  data.frame(group = grp[rob$id], spec = lab[rob$id], model = "Spatial-phylogenetic", est = rob$sp_est, lo = rob$sp_lo, hi = rob$sp_hi, n = rob$sp_n),
  data.frame(group = grp[rob$id], spec = lab[rob$id], model = "Family and macroarea", est = rob$int_est, lo = rob$int_lo, hi = rob$int_hi, n = rob$n)
)
wa <- wals[wals$id %in% c("C017", "C017s", "C017g") & wals$sample == "all", ]
wl <- c(C017 = "89A and 92A", C017s = "89A and 92A, 'either' = final", C017g = "GB024e and 92A")
F <- rbind(
  F, data.frame(group = "WALS", spec = wl[wa$id], model = "Spatial-phylogenetic", est = wa$sp_est, lo = wa$sp_lo, hi = wa$sp_hi, n = wa$sp_n),
  data.frame(group = "WALS", spec = wl[wa$id], model = "Family and macroarea", est = wa$int_est, lo = wa$int_lo, hi = wa$int_hi, n = wa$n)
)
F <- F[is.finite(F$est) & is.finite(F$lo) & abs(F$est) < 10 & (F$hi - F$lo) > 0.01, ]
F$group <- factor(F$group, levels = c("Sample", "Covariates", "Regions left out", "Spatial range", "WALS"))
F$spec <- factor(F$spec, levels = rev(unique(F$spec)))
F$model <- factor(F$model, levels = c("Spatial-phylogenetic", "Family and macroarea"))
p2 <- ggplot(F, aes(est, spec, shape = model)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey40", linewidth = 0.3) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), linewidth = 0.4) +
  geom_point(position = position_dodge(width = 0.6), size = 1.8, fill = "white") +
  scale_shape_manual(values = c(16, 22), name = NULL) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = "Effect of Noun\u2013Numeral order (log-odds, 95% CI)", y = NULL) +
  theme_classic(base_size = 9) +
  theme(
    legend.position = "bottom", strip.placement = "outside", strip.background = element_blank(),
    strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1, vjust = 1), panel.grid.major.x = element_line(colour = "grey92")
  )
ggsave("figures/fig2_estimates.pdf", p2, width = 6.5, height = 5.4, device = cairo_pdf)
ggsave("figures/fig2_estimates.png", p2, width = 6.5, height = 5.4, dpi = 250, bg = "white")
cat("wrote results/ and figures/\n")
