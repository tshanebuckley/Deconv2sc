#!/usr/bin/env Rscript
# study_calibration.R -- per-cell-type correction of a heldout_deconv test
#   Rscript study_calibration.R --params params.json --bundle bundle --upstream dir --out dir
# For one level / method / reference / target: each unit's estimate (mean over
# its bulk samples) and truth (single-cell, or an external table mapped to its
# states). factor_k = mean truth_k / mean estimate_k over the training units;
# corrected = estimate x factor, renormalised. In-sample: factors from every
# unit. Rotated: factors from the other units (leave_out units held out).
# Writes factors.csv, estimates.csv (unit, state, est, est_insample, est_rotated,
# truth), scores.csv, medians.csv, tests.csv, summary.md, figure.png.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source(c("40_study_io.R", "42_study_score.R"))
suppressPackageStartupMessages(library(ggplot2))

p <- PARAMS; t <- p$test; tp <- t$params; out <- getarg("--out")
b <- bundle_read(getarg("--bundle"), counts = FALSE)
ud <- list.dirs(getarg("--upstream"), recursive = FALSE)
est <- dplyr::bind_rows(lapply(file.path(ud, "estimates.csv"), readr::read_csv, show_col_types = FALSE, col_types = readr::cols(unit = "c"))) |> collapse_draws()
target <- tp$target %||% names(b$bulk)[1]
e <- est |> dplyr::filter(level == tp$level, method == tp$method, reference == tp$reference, target == !!target) |>
  dplyr::group_by(unit, state) |> dplyr::summarise(est = mean(est), .groups = "drop") |>
  dplyr::group_by(unit) |> dplyr::mutate(est = est / sum(est)) |> dplyr::ungroup()
if (!nrow(e)) stop("calibration: no estimates for ", tp$level, "/", tp$method, "/", tp$reference, "/", target)
truth_name <- tp$truth %||% "single_cell"
if (truth_name == "single_cell") {
  tr <- dplyr::select(sc_truth(b$meta, tp$level), unit, state, prop)
} else {
  tr <- b$truth[[truth_name]]
  e <- map_states(e, b$truth_map[[truth_name]][[tp$level]], value = "est", by = "unit")
}
units <- sort(intersect(unique(e$unit), unique(tr$unit)))
grid <- tidyr::expand_grid(unit = units, state = sort(union(e$state, tr$state))) |>
  dplyr::left_join(e, by = c("unit", "state")) |> dplyr::left_join(tr, by = c("unit", "state")) |>
  dplyr::mutate(est = tidyr::replace_na(est, 0), prop = tidyr::replace_na(prop, 0))

factors <- function(train) grid |> dplyr::filter(unit %in% train) |> dplyr::group_by(state) |>
  dplyr::summarise(f = mean(prop) / max(mean(est), 1e-9), .groups = "drop")
apply_f <- function(d, f) d |> dplyr::left_join(f, by = "state") |> dplyr::mutate(v = est * tidyr::replace_na(f, 1)) |>
  dplyr::group_by(unit) |> dplyr::mutate(v = v / max(sum(v), 1e-12)) |> dplyr::ungroup() |> dplyr::pull(v)
f_all <- factors(units)
grid$est_insample <- apply_f(grid, f_all)
set.seed(1)
lo <- as.integer(tp$leave_out %||% 1)
grid$est_rotated <- NA_real_
folds <- split(units, ceiling(seq_along(units) / lo))
for (fd in folds) {
  i <- grid$unit %in% fd
  grid$est_rotated[i] <- apply_f(grid[i, ], factors(setdiff(units, fd)))
}
readr::write_csv(dplyr::rename(f_all, factor = f), file.path(out, "factors.csv"))
readr::write_csv(dplyr::rename(grid, truth = prop), file.path(out, "estimates.csv"))

sc <- dplyr::bind_rows(lapply(c(uncorrected = "est", in_sample = "est_insample", rotated = "est_rotated"), function(col) {
  grid |> dplyr::group_by(unit) |> dplyr::summarise(prop_metrics(prop, .data[[col]]), .groups = "drop")
}), .id = "version") |> dplyr::mutate(level = tp$level)
readr::write_csv(sc, file.path(out, "scores.csv"))
med <- sc |> dplyr::group_by(version) |> dplyr::summarise(dplyr::across(c(r2, rmse, r), stats::median), n_units = dplyr::n())
readr::write_csv(med, file.path(out, "medians.csv"))
tests <- paired_tests(sc, "version", "uncorrected", "level", c("r2", "rmse", "r"), "rmse")
readr::write_csv(tests, file.path(out, "tests.csv"))
g <- ggplot(dplyr::filter(sc, version != "in_sample"), aes(version, r2, group = unit)) + geom_line(colour = "grey70") + geom_point() +
  labs(x = NULL, y = "per-unit R2", title = paste0(t$id, ": uncorrected vs rotated correction (", truth_name, " truth)")) + theme_bw(base_size = 9)
ggsave(file.path(out, "figure.png"), g, width = 5, height = 4, dpi = 200)
writeLines(c(paste0("# ", t$id), "", paste0("Section: ", t$section %||% ""), paste0("Truth: ", truth_name, "; level ", tp$level,
             "; method ", tp$method, "; target ", target, "; units ", length(units)), "", "## Medians", "", md_table(med),
             "", "## Paired tests against uncorrected", "", md_table(tests), "", "## Factors (all units)", "", md_table(f_all)),
           file.path(out, "summary.md"))
say("calibration: ", length(units), " units; median R2 ", paste(sprintf("%s %.2f", med$version, med$r2), collapse = ", "))
