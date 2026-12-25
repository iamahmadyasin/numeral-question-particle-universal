# Noun–numeral order and clause-final polar question particles: a candidate implicational universal from a screen of Grambank

[![License: MIT](https://img.shields.io/badge/Code%20License-MIT-green.svg)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/Derived%20Data-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![R ≥ 4.3](https://img.shields.io/badge/R-%E2%89%A5%204.3-276DC3.svg)](https://www.r-project.org/)

Code, result tables, and literature-search logs accompanying:

> **Ahmad Yasin** (2026). *Noun–numeral order and clause-final polar question particles: a candidate implicational universal from a screen of Grambank.*  
> ORCID: [0009-0003-2304-6730](https://orcid.org/0009-0003-2304-6730) · Email: `iamahmadyasinedu@gmail.com`

---

## Overview

This repository implements an exhaustive, out-of-sample typological screen of curated Grambank (GBI) to test whether a systematic machine search can identify implicational universals that survive phylogenetic and spatial control, family-level hold-out validation, and independent replication in WALS.

After excluding logically dependent pairs and pairs with insufficient coverage, we screened **17,896** pairs of binary features across **2,390** languages (**317** families, **203** features), setting aside **63** families (**534** languages; seed `2026`) before any screening began. From this screen, **3,872** pairs had $|z| > 3$ in $2 \times 2$ tables, **1,780** held up in a family-and-macroarea model, **365** made the shortlist, **173** replicated in the held-out families, **86** of those also had a family-model interval above zero, and **55** were not among the universals tested by Verkerk et al. (2025).

The candidate implication documented here (working ID **`C017`** in the result tables) is one of those 55:

> *If a language places the numeral after the noun (`GB024e = 0`), its polar question particle—if it has one—tends to be clause-final (`GB263c = 1`).*

*(Note: in the regression models, the predictor is coded `1` for Noun–Numeral order and the response is coded `1` for a clause-final particle; positive log-odds therefore support the implication.)*

---

## Summary of Main Results

### Raw Counts (Grambank, 814 languages with a polar question particle; 139 families)

| Numeral order | Clause-final particle | Non-final particle | Total | % clause-final |
| :--- | :---: | :---: | :---: | :---: |
| Noun–Numeral | 407 | 61 | 468 | 87% |
| Numeral–Noun | 177 | 169 | 346 | 51% |
| **Total** | **584** | **230** | **814** | **72%** |

Observed exceptions (Noun–Numeral languages with non-final particles): **61**, compared with **132.2** expected under independence (ratio **0.46**).

### Grambank Spatial-Phylogenetic Model (log-odds, 95% Wald CI)

Main specification uses spatial range $\rho = 20^\circ$ (best log-likelihood among $1^\circ$, $5^\circ$, and $20^\circ$). Parentheses indicate languages present on the phylogenetic tree. **14 of 16** specifications exclude zero (the two that include zero are *discovery families only* and *without Papunesia*). For comparison, the family-and-macroarea model on all 814 languages gives **1.85 [1.35, 2.36]**.

| Specification | Languages on tree | Estimate [95% CI] |
| :--- | :---: | :---: |
| All languages | 767 | 1.91 [0.45, 3.36] |
| Discovery families only | 584 | 1.67 [−0.10, 3.43] |
| Held-out families only (seed `2026`) | 183 | 1.37 [0.17, 2.58] |
| + verb-final covariate | 755 | 1.86 [0.44, 3.28] |
| + numeral-classifier covariate | 714 | 2.05 [0.47, 3.64] |
| + both covariates | 703 | 1.99 [0.45, 3.53] |
| Without Africa | 555 | 2.29 [0.53, 4.05] |
| Without mainland Southeast Asia | 641 | 1.89 [0.17, 3.60] |
| Without Africa and mainland Southeast Asia | 429 | 2.21 [0.08, 4.34] |
| Without Australia | 762 | 1.48 [0.30, 2.67] |
| Without Eurasia | 508 | 2.22 [0.26, 4.18] |
| Without North America | 692 | 1.18 [0.34, 2.03] |
| Without Papunesia | 592 | 2.34 [−0.05, 4.74] |
| Without South America | 726 | 2.36 [0.52, 4.20] |
| Spatial range $1^\circ$ | 767 | 1.92 [0.82, 3.03] |
| Spatial range $5^\circ$ | 767 | 1.83 [0.53, 3.12] |

### WALS Replication (`89A` and `92A`)

* **Family-and-macroarea model** (385 languages): **2.79 [2.06, 3.51]**
* **Spatial-phylogenetic model** (260 languages on tree): **2.53 [0.21, 4.86]**
* **WALS languages absent from Grambank** (118 languages, family-and-macroarea): **2.80 [1.82, 3.78]**
* **Grambank–WALS coding agreement:** **97.3%** for numeral order (637 languages); **91.2%** for final polar question particle (216 languages).

### Other Noun-First Orders & Extra Checks

* **Spatial-phylogenetic (each antecedent alone):** noun before ‘all’ (608): **1.71 [0.93, 2.49]**; noun before adjective (708): **0.68 [−0.01, 1.36]**; noun before demonstrative (772): **0.61 [−0.28, 1.51]**; possessed noun before possessor (747): **−0.43 [−1.62, 0.77]**.
* **Numeral and ‘all’ together** (548 languages on tree): numeral **1.10 [0.01, 2.19]** (controlling for ‘all’); ‘all’ **1.48 [0.40, 2.57]** (controlling for numeral).
* **With noun–demonstrative and noun–adjective covariates** (557 languages on tree): **1.17 [0.23, 2.11]**.
* **Ten alternative held-out draws:** all 10 family-model estimates positive; 95% intervals exclude zero in **7 of 10**.
* **Model benchmark:** the fast frequentist spatial-phylogenetic model matched Verkerk et al.’s verdict on all **11 of 11** refitted universals (`results/verkerk_reproduction.tsv`).

---

## Repository Layout

```text
numeral-question-particle-universal/
├── README.md                 # Project documentation (this file)
├── LICENSE                   # MIT license (code)
├── CITATION.cff              # Machine-readable citation metadata
├── .gitignore                # Ignores data/, work/, and R output files
├── run_all.sh                # End-to-end pipeline script run from repository root
├── R/
│   ├── 00_get_data.sh        # Downloads upstream inputs at pinned commits into data/
│   ├── 01_build.R            # Builds matrix, logical-dependency table, & family hold-out
│   ├── 02_screen_A.R         # Stage A: 2×2 tables on discovery languages
│   ├── 03_screen_B.R         # Stage B: family-and-macroarea random-slopes models (|z| > 3)
│   ├── 04_merge_AB.R         # Joins stages A and B
│   ├── 05_stage_C.R          # Optional (FULL_STAGE_C=1): Stage C for all 365 shortlisted pairs
│   ├── 06_holdout.R          # Selects shortlist & tests on the 63 held-out families
│   ├── 07_known.R            # Lists Grambank pairs tested by Verkerk et al. (2025)
│   ├── 08_novelty.R          # Flags shortlisted pairs already tested by Verkerk et al.
│   ├── 09_assemble.R         # Joins shortlist with Stage C estimates and assigns tiers
│   ├── 10_ov_control.R       # Refits candidates with verb-final order as covariate
│   ├── 11_c017_robustness.R  # All 16 Grambank robustness specifications for C017
│   ├── 12_wals.R             # WALS recoding, agreement, replication, & WALS-only subset
│   ├── 13_collect_and_plot.R # Copies tables to results/ and draws Figures 1 & 2 into figures/
│   ├── 15_extra_checks.R     # Dem/Adj covariates, reverse orientation, ρ fit, 10 hold-out draws
│   ├── 16_noun_first_orders.R # Other noun-first orders & numeral + 'all' joint models
│   ├── functions.R           # Shared model helpers used by scripts 11, 12, 15, and 16
│   └── validation/           # One-off scripts benchmarking the fast model vs. Verkerk et al.
├── results/                  # Output TSV tables (see guide below)
├── figures/                  # Figure 1 (map) and Figure 2 (estimates), PDF and PNG
├── literature/
│   ├── ua_log.md             # Konstanz Universals Archive audit (2,029 entries checked)
│   └── search_log.md         # OpenAlex/web queries, forward citations, and areal surveys
├── data/                     # Created by run_all.sh (not tracked in Git)
└── work/                     # Created by run_all.sh (not tracked in Git)
```

> **Note on `R/validation/`:** These scripts are preserved as originally run and are not invoked by `run_all.sh`. They contain hardcoded local paths (`/home/user/work`, `/home/user/dl`) that must be edited before rerunning, and `R/validation/fit_spphylo.R` additionally requires `brms`.  
> **Note on the manuscript:** The manuscript is not included in this repository. Every number it reports comes from the files in `results/`, and its figures are the ones in `figures/`.

---

## Scripts in Run Order

| Script | Purpose |
| :--- | :--- |
| `R/00_get_data.sh` | Downloads curated Grambank/WALS and Verkerk et al.’s global tree (2,226 tips) and results table at pinned commits into `data/`. Prints the tree’s MD5 for verification. |
| `R/01_build.R` | Constructs the language-by-feature matrix, table of logically dependent pairs (431 excluded), and stratified family hold-out (~20% of families; seed `2026`). Writes `work/gbi.rds`. |
| `R/02_screen_A.R` | Computes $2 \times 2$ tables for all 17,896 non-dependent discovery pairs; reads each implication from the cell with the lowest observed/expected ratio. |
| `R/03_screen_B.R` | Fits family-and-macroarea `lme4` models (random intercepts and slopes) for pairs with $\|z\| > 3$ (parallelized). |
| `R/04_merge_AB.R` | Joins stages A and B. |
| `R/06_holdout.R` | Selects the 365-pair shortlist and tests each implication on the 63 held-out families. |
| `R/07_known.R` | Extracts the Grambank pairs tested by Verkerk et al. (2025). |
| `R/08_novelty.R` | Flags shortlisted implications already tested by Verkerk et al. |
| `R/05_stage_C.R` | *(Optional, `FULL_STAGE_C=1`; slow)* Fits the spatial-phylogenetic model to all 365 shortlisted pairs. |
| `R/09_assemble.R` | Joins the shortlist with Stage C estimates and assigns tiers. |
| `R/10_ov_control.R` | Refits candidates with verb-final order as a covariate. |
| `R/11_c017_robustness.R` | Fits all 16 Grambank specifications for `C017` (sample splits, OV & classifier covariates, leave-one-region-out, Africa + MSEA excluded, $\rho \in \{1^\circ, 5^\circ, 20^\circ\}$). |
| `R/12_wals.R` | Recodes WALS `89A`/`92A` (and features for three other candidates), computes Grambank–WALS agreement, fits both models, and tests WALS languages absent from Grambank. |
| `R/15_extra_checks.R` | Fits noun–demonstrative and noun–adjective covariates, reversed orientation, log-likelihoods at three spatial ranges, and ten alternative hold-out draws. |
| `R/16_noun_first_orders.R` | Tests other noun-first orders (‘all’, adjective, demonstrative, possessor) as antecedents, plus numeral and ‘all’ together. |
| `R/13_collect_and_plot.R` | Copies final TSV tables into `results/` and draws Figure 1 (map) and Figure 2 (estimates) into `figures/`. |

Scripts `03`, `05`, `11`, `15`, and `16` accept `part` and `number_of_parts` arguments for parallel execution (`run_all.sh` launches `NCORES` copies). Scripts `11`, `12`, `15`, and `16` read `SPATIAL_RANGE` (default: `20` degrees).

---

## Results Files & Column Guide

| File | Contents |
| :--- | :--- |
| `results/c017_robustness.tsv` | All 16 Grambank specifications for `C017` |
| `results/wals_check.tsv` | WALS replication (`C017` and three other candidates) |
| `results/wals_agreement.tsv` | Grambank–WALS coding agreement |
| `results/wals_new_languages.tsv` | `C017` on the 118 WALS languages not in Grambank |
| `results/extra_checks.tsv` | Extra checks (covariates, reverse orientation, range fits, 10 hold-out draws) |
| `results/noun_first_orders.tsv` | Other noun-first orders and joint numeral + ‘all’ models |
| `results/c017_languages.tsv` | Language-level data for the two focal features (814 languages, with family, macroarea, coordinates, and verb-final order; **CC BY 4.0**) |
| `results/heldout_families.tsv` | List of the 63 held-out families (seed `2026`) |
| `results/stageA.tsv` | Full Stage A screen (17,896 pairs) |
| `results/stageAB.tsv` | Merged Stages A & B (3,872 pairs with $\|z\| > 3$) |
| `results/shortlist_novelty.tsv` | All 365 shortlisted pairs with novelty flags |
| `results/verkerk_reproduction.tsv` | 11-universal benchmark against Verkerk et al. (2025) |
| `results/data_summary.tsv` | Summary counts of languages, features, and families |

**Key column prefixes:** `n11`, `n10`, `n01`, `n00` = $2 \times 2$ cell counts (antecedent, consequent) · `exc_oe` = observed/expected exceptions · `int_*` = family-and-macroarea model (random intercepts) · `slope_*` = family-and-macroarea model (with random slopes) · `sp_*` = spatial-phylogenetic model (`sp_n` = languages on tree).

---

## Requirements

* **R:** `4.3` or later (original run used **R 4.3.3**).
* **R packages:** `lme4` (`1.1.35.1`), `ape` (`5.7.1`), `Matrix` (`1.6.5`), `ggplot2` (`3.4.4`), `readr`, `dplyr`, `maps`, `sf`.  
  *(Versions in parentheses are from the original run. `R/validation/fit_spphylo.R` additionally requires `brms`.)*
* **System tools:** `bash`, `git` (or `curl` and `tar`), `md5sum`. On Linux, `sf` requires the `GDAL`, `GEOS`, and `PROJ` system libraries.

---

## Running the Pipeline

From the repository root:

```bash
bash run_all.sh
```

**Environment variables (with defaults):**

| Variable | Default | Description |
| :--- | :--- | :--- |
| `DATA` | `data` | Directory for downloaded upstream inputs |
| `WORK` | `work` | Directory for intermediate `.rds` and stage outputs |
| `CODE` | `R` | Directory containing analysis scripts |
| `NCORES` | `4` | Number of parallel worker processes |
| `FULL_STAGE_C` | `0` | Set to `1` to run the spatial-phylogenetic model on all 365 shortlisted pairs |

**Runtime:** A few hours on 4 cores. Script `11` alone (16 spatial-phylogenetic fits) required roughly **205 CPU-minutes** (~1 hour on 4 cores). Enabling `FULL_STAGE_C=1` adds the full model for all 365 shortlisted pairs and takes substantially longer.

**Reproducibility checks completed:**
* **17 Dec 2026:** A clean copy reproduced the input data, Stage A, shortlist, robustness fits, and WALS replication exactly.
* **22 Dec 2026:** An independent audit reran the full pipeline and obtained identical numbers.
* **25 Dec 2026:** Rerunning the result-collection and figure script (`13`) after code restyling produced identical results files and figures.

---

## Upstream Data Sources (Pinned Commits)

Upstream datasets are downloaded by `R/00_get_data.sh` and **not redistributed** here:

* **Curated Grambank (GBI) and WALS** — Graff et al. (2025), [`github.com/annagraff/crossling-curated`](https://github.com/annagraff/crossling-curated), commit **`255632bc62ce05674f1af195b88efea5aef7afce`** (`255632b`), CC BY 4.0. Underlying sources: Grambank (Skirgård et al., 2023) and WALS (Dryer & Haspelmath, 2013), both CC BY 4.0.
* **Global language phylogeny & tested universals table** — Verkerk et al. (2025), [`github.com/SimonGreenhill/TestingLinguisticUniversals`](https://github.com/SimonGreenhill/TestingLinguisticUniversals), commit **`43da16f0a3d6eb905656f6e0bc87ecf5a363e2f2`** (`43da16f`).
  * `results/0116KA/pruned_tree.tree` — expected MD5: **`d518871504bf731fab0dc7cc8ac9b9c0`**
  * `SI Data 1/results.txt`

---

## Literature Search Status

Logs in `literature/` document the search for any prior statement of the implication:
* `literature/ua_log.md`: entry-by-entry audit of the **2,029** entries in the Universals Archive (University of Konstanz).
* `literature/search_log.md`: OpenAlex and web queries, forward citations of Dryer (1992), and regional areal surveys.

No general statement of the implication was found. The closest earlier observation is a tentative generalization by Luo (2013: 288) from 80 ergative languages: languages with sentence-initial polar question particles have Numeral–Noun order. The six works that were at first unavailable were later read in full (listed in `search_log.md`). The implication has not yet been reviewed by a typologist.

---

## Licence & Citation

* **Code:** [MIT License](LICENSE), © 2026 Ahmad Yasin.
* **Derived data (`results/c017_languages.tsv`):** Derived from curated Grambank (GBI) and retains its **[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)** licence. Upstream datasets retain their respective licences (CC BY 4.0 for Grambank/GBI and WALS).
* **Citation:** Full machine-readable citation metadata is provided in [`CITATION.cff`](CITATION.cff) (version `0.2.0`, released `2026-12-22`). When using these materials, please cite both this work and the upstream data sources (Graff et al., 2025; Skirgård et al., 2023; Verkerk et al., 2025; Dryer & Haspelmath, 2013).

```bibtex
@misc{yasin2026numeral,
  author = {Yasin, Ahmad},
  title  = {Noun--numeral order and clause-final polar question particles:
            a candidate implicational universal from a screen of Grambank},
  year   = {2026},
  url    = {https://github.com/iamahmadyasin/numeral-question-particle-universal}
}
```

---

## Author & Contact

**Ahmad Yasin**  
ORCID: [0009-0003-2304-6730](https://orcid.org/0009-0003-2304-6730)  
Email: `iamahmadyasinedu@gmail.com`  
Repository: [github.com/iamahmadyasin/numeral-question-particle-universal](https://github.com/iamahmadyasin/numeral-question-particle-universal)

Please feel free to open an issue or send an email regarding bugs, replication questions, earlier statements in the descriptive/typological literature, or coding scrutiny.
