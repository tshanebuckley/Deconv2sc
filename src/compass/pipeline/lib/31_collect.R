# ---------------------------------------------------------------------------
# 31_collect.R -- score a context's fits, write tables, draw figures
#
# A port of the benchmark's collect stage (R/Deconv2sc/benchmark/
# run_benchmark.R) with the config lookups turned into arguments, so the
# pipeline scores exactly the way the simulation benchmark does: the same
# missing-state policy (reconcile_states), the pooled "All" row plus one row
# per lineage, cellGeometry SE coverage, and the same figures.
# ---------------------------------------------------------------------------

#' @param fits           fit objects or paths to fit RDS files
#' @param truth          named list of states x samples matrices, by resolution
#' @param out_dir        where tables and figures go
#' @param scoring        the scoring block (scale, missing_states, coverage_level, ...)
#' @param abundance_kind named list, method -> "cell" | "mrna"
#' @param libs           named list of per-state mean library sizes, by resolution
#' @param compartments   lineage prefixes for the per-lineage rows (e.g. CD4, CD8)
#' @return invisibly, the pooled metrics table
collect_benchmark <- function(fits, truth, out_dir, scoring, abundance_kind = list(),
                              libs = list(), compartments = NULL, seed = 43L) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  sc_scale <- scoring$scale %||% 100
  level <- scoring$coverage_level %||% 0.95
  pooled <- list()
  persamp <- list()
  perstate <- list()
  longp <- list()
  setbl <- list()
  cov_all <- list()
  cov_state <- list()
  cov_cells <- list()

  .to_cell <- function(p, m, lb) {
    kind <- abundance_kind[[m]] %||% "cell"
    if (identical(kind, "mrna") && isTRUE(scoring$convert_mrna_to_cell)) {
      if (is.null(lb)) {
        say("  ", m, ": no per-state library sizes -- scoring unconverted")
        return(p)
      }
      mrna_to_cell_fraction(p, lb)
    } else {
      p
    }
  }

  for (f in fits) {
    fit <- if (is.character(f)) readRDS(f) else f
    m <- fit$method
    res <- fit$resolution
    tr0 <- truth[[res]]
    if (is.null(tr0)) {
      say("  skip ", m, " -- no truth for '", res, "'")
      next
    }
    lb <- libs[[res]]
    fit$props <- .to_cell(fit$props, m, lb)
    rc <- reconcile_states(fit$props, tr0, scoring$missing_states %||% "zero",
      label = sprintf("%s[%s]", m, res)
    )
    fit$props <- rc$est
    tr <- rc$truth
    s <- score_proportions(fit$props, tr, scale = sc_scale)
    tag <- function(d) dplyr::mutate(d, method = m, resolution = res)
    mci <- if (!is.null(fit$se)) {
      metric_ci_from_se(fit$props, fit$se, tr,
        rdf = fit$rdf %||% Inf, level = level,
        n_draws = scoring$metric_ci_draws %||% 2000L,
        scale = sc_scale, seed = seed
      )
    } else {
      NULL
    }
    pl <- score_by_lineage(fit$props, tr, compartments = compartments, scale = sc_scale)
    if (!is.null(mci)) {
      pl <- dplyr::bind_rows(
        dplyr::bind_cols(dplyr::filter(pl, .data$lineage == "All"), mci),
        dplyr::filter(pl, .data$lineage != "All")
      )
    }
    pooled[[length(pooled) + 1]] <- tag(pl)
    persamp[[length(persamp) + 1]] <- tag(s$per_sample)
    perstate[[length(perstate) + 1]] <- tag(s$per_state)
    longp[[length(longp) + 1]] <- tag(tidy_proportions(fit$props, tr, sc_scale))
    say(sprintf(
      "  %-11s[%s] R2=%+.3f  RMSE=%.2f pp%s", m, res, s$pooled$r2, s$pooled$rmse,
      if (is.null(mci)) "" else sprintf("   R2 CI [%+.3f, %+.3f]", mci$r2_lo, mci$r2_hi)
    ))

    if (!is.null(fit$se)) {
      k <- intersect(rownames(fit$se), rownames(tr))
      setbl[[length(setbl) + 1]] <- tibble::tibble(
        state = k,
        mean_est = rowMeans(fit$props[k, , drop = FALSE]) * sc_scale,
        mean_se = rowMeans(fit$se[k, , drop = FALSE], na.rm = TRUE) * sc_scale,
        mean_lower = if (is.null(fit$lower)) {
          NA_real_
        } else {
          rowMeans(fit$lower[k, , drop = FALSE], na.rm = TRUE) * sc_scale
        },
        mean_upper = if (is.null(fit$upper)) {
          NA_real_
        } else {
          rowMeans(fit$upper[k, , drop = FALSE], na.rm = TRUE) * sc_scale
        },
        mean_truth = rowMeans(tr[k, , drop = FALSE]) * sc_scale,
        se_type = fit$se_type %||% NA_character_,
        method = m, resolution = res
      )
      cv <- if (!is.null(fit$lower)) {
        coverage_from_ci(fit$lower, fit$upper, tr, level = level, scale = sc_scale)
      } else {
        coverage_from_se(fit$props, fit$se, tr,
          level = level, scale = sc_scale,
          rdf = fit$rdf %||% Inf
        )
      }
      say(sprintf(
        "  %-11s[%s] coverage=%.1f%% at mean width %.2f pp",
        m, res, 100 * cv$overall$coverage, cv$overall$mean_width
      ))
      cov_all[[length(cov_all) + 1]] <- tag(cv$overall)
      cov_state[[length(cov_state) + 1]] <- tag(cv$by_state)
      cov_cells[[length(cov_cells) + 1]] <- tag(cv$cells)
    }
  }

  O <- out_dir
  wr <- function(x, f) {
    if (length(x)) {
      d <- dplyr::bind_rows(x)
      readr::write_csv(d, file.path(O, f))
      say("wrote ", f, " (", nrow(d), " rows)")
      d
    } else {
      NULL
    }
  }
  pooled_tbl <- wr(pooled, "metrics_pooled.csv")
  wr(persamp, "metrics_per_sample.csv")
  wr(perstate, "metrics_per_state.csv")
  long_tbl <- wr(longp, "proportions_long.csv")
  se_tbl <- wr(setbl, "compass_se.csv")
  wr(cov_all, "coverage_overall.csv")
  wr(cov_state, "coverage_by_state.csv")
  wr(cov_cells, "coverage_cells.csv")

  if (!is.null(pooled_tbl)) {
    plot_metrics_bars(pooled_tbl,
      level = level, split_by_lineage = FALSE,
      ci_style = scoring$ci_style %||% "none",
      file = file.path(O, "fig_metrics_bars.png")
    )
    if (isTRUE(scoring$split_by_lineage)) {
      plot_metrics_bars(pooled_tbl,
        level = level, split_by_lineage = TRUE,
        ci_style = scoring$ci_style %||% "none",
        file = file.path(O, "fig_metrics_bars_by_lineage.png")
      )
    }
  }
  if (!is.null(se_tbl)) {
    plot_compass_se(se_tbl,
      bars = scoring$se_bars %||% "ci", level = level,
      file = file.path(O, "fig_compass_se.png")
    )
  }
  if (!is.null(long_tbl)) plot_scatter(long_tbl, file = file.path(O, "fig_scatter.png"))
  say("done -> ", O)
  invisible(pooled_tbl)
}
