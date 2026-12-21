#!/usr/bin/env Rscript
# study_known_truth.R -- score a heldout_deconv test against an external truth
#   Rscript study_known_truth.R --params params.json --bundle bundle --upstream dir --out dir
# Estimates and single-cell truth are both mapped to the external truth's
# states (truth_map in the bundle). Per unit: R2 against the external truth and
# against single-cell truth; paired test of the two per method and target; and
# how far the single-cell truth itself is from the external truth.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source(c("40_study_io.R", "42_study_score.R"))
suppressPackageStartupMessages(library(ggplot2))

p <- PARAMS; t <- p$test; tp <- t$params; out <- getarg("--out")
b <- bundle_read(getarg("--bundle"), counts = FALSE)
ud <- list.dirs(getarg("--upstream"), recursive = FALSE)
est <- dplyr::bind_rows(lapply(file.path(ud, "estimates.csv"), readr::read_csv, show_col_types = FALSE, col_types = readr::cols(unit = "c"))) |> collapse_draws() |>
  dplyr::filter(level == tp$level, reference == (tp$reference %||% "heldout"))
map <- b$truth_map[[tp$truth]][[tp$level]]
ext <- dplyr::mutate(b$truth[[tp$truth]], level = tp$level)
scm <- map_states(dplyr::rename(sc_truth(b$meta, tp$level), est = prop), map, value = "est", by = "unit") |>
  dplyr::transmute(unit, level = tp$level, state, prop = est)
em <- map_states(est, map, value = "est", by = c("unit", "level", "reference", "target", "method", "sample"))
keys <- c("unit", "level", "reference", "target", "method", "sample")
sc <- dplyr::bind_rows(
  dplyr::mutate(unit_scores(em, ext, keys), truth = tp$truth),
  dplyr::mutate(unit_scores(em, scm, keys), truth = "single_cell")
) |> dplyr::filter(unit %in% ext$unit)
sn_vs_ext <- unit_scores(dplyr::transmute(scm, unit, level, state, est = prop, sample = unit), ext, c("unit", "level", "sample"))
readr::write_csv(sc, file.path(out, "scores.csv"))
readr::write_csv(sn_vs_ext, file.path(out, "single_cell_vs_external.csv"))
med <- sc |> dplyr::group_by(truth, target, method) |> dplyr::summarise(dplyr::across(c(r2, rmse, r), stats::median), n_units = dplyr::n(), .groups = "drop")
readr::write_csv(med, file.path(out, "medians.csv"))
tests <- paired_tests(sc, "truth", "single_cell", c("target", "method"), c("r2", "rmse"), "rmse")
readr::write_csv(tests, file.path(out, "tests.csv"))
g <- ggplot(sc, aes(method, r2, fill = truth)) + geom_boxplot(outlier.size = 0.6) + facet_wrap(~target) +
  labs(x = NULL, y = "per-unit R2", title = paste0(t$id, ": ", tp$truth, " vs single-cell truth")) +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave(file.path(out, "figure.png"), g, width = 10, height = 6, dpi = 200)
writeLines(c(paste0("# ", t$id), "", paste0("Section: ", t$section %||% ""), "", "## Medians", "", md_table(med),
             "", "## External truth vs single-cell truth (paired over units)", "", md_table(tests),
             "", "## Single-cell proportions scored against the external truth", "",
             md_table(dplyr::summarise(sn_vs_ext, dplyr::across(c(r2, rmse, r), stats::median), n_units = dplyr::n()))),
           file.path(out, "summary.md"))
say("known_truth: ", length(unique(sc$unit)), " units scored")
