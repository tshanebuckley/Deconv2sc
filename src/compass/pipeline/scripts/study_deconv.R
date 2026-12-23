#!/usr/bin/env Rscript
# study_deconv.R -- heldout_deconv for one held-out unit
#   Rscript study_deconv.R --params params.json --bundle bundle --unit U --upstream dir --out dir
# For each level x reference x target (bulk kinds, pseudo-bulk) x method:
#   reference cells (states >= min_cells, <= max_per_state each), then the method.
# reference_draws: draw 1 runs every method; draws 2..n run only draw_methods (cellGeometry).
# cohort_methods (Bisque): standardise genes across bulk samples, so they get the whole cohort,
#   every unit's samples of that bulk kind (pseudo-bulk: one per unit), with the same held-out
#   reference; only the held-out unit's rows are kept. Marked bulk_input = "cohort" (else "unit").
# Writes: estimates.csv (unit, level, reference, draw, target, sample, method, state, est, est_cells, seconds)
#         truth.csv     (unit, level, state, prop) -- single-cell proportions of this unit
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source(c("14_compass.R", "22_coverage.R", "40_study_io.R", "41_study_methods.R"))

p <- PARAMS; tp <- p$test$params; u <- getarg("--unit"); out <- getarg("--out")
use_caches(p$caches %||% list())
b <- bundle_read(getarg("--bundle"))
meta <- b$meta
if ("cellGeometry" %in% unlist(tp$methods)) compass_load_deconv2sc(p$deconv2sc_src)
methods_run <- setdiff(unlist(tp$methods), "cibersortx")
targets <- unlist(tp$targets %||% c(names(b$bulk), "pseudobulk"))
say("deconv: unit ", u, " | levels ", paste(unlist(tp$levels), collapse = ","), " | targets ",
    paste(targets, collapse = ","), " | methods ", paste(unlist(tp$methods), collapse = ","))

cohort_m <- unlist(tp$cohort_methods %||% "bisque")
rows <- list(); truth <- list()
for (lv in unlist(tp$levels)) {
  # pseudo-bulk of every unit at this level, for cohort methods
  pb_all <- NULL
  if (any(cohort_m %in% methods_run) && "pseudobulk" %in% targets) {
    lab <- !is.na(meta[[lv]])
    pb_all <- sapply(sort(unique(meta$unit[lab])), function(v) Matrix::rowSums(b$X[, meta$cell[lab & meta$unit == v], drop = FALSE]))
    rownames(pb_all) <- rownames(b$X)
  }
  truth[[lv]] <- dplyr::mutate(dplyr::filter(sc_truth(meta, lv), unit == u), level = lv)
  ucells <- meta$cell[meta$unit == u & !is.na(meta[[lv]])]
  for (rf in unlist(tp$references)) for (dr in seq_len(tp$reference_draws %||% 1)) {
    rc <- reference_cells(meta, lv, u, rf, tp$min_cells, tp$max_per_state, tp$seed, draw = dr)
    mdraw <- if (dr == 1) methods_run else intersect(methods_run, unlist(tp$draw_methods %||% "cellGeometry"))
    if (!length(mdraw)) next
    if (length(unique(rc$state)) < 2) { say("deconv: ", lv, "/", rf, ": fewer than 2 states, skipped"); next }
    ref <- list(X = b$X[, rc$cell], state = rc$state, subject = ref_subjects(rc, rf, tp$seed))
    for (tg in targets) {
      if (tg == "pseudobulk") {
        bulk <- matrix(Matrix::rowSums(b$X[, ucells, drop = FALSE]), dimnames = list(rownames(b$X), "pseudobulk"))
        bulk_type <- "pseudo"
      } else {
        s <- b$bulk_samples$sample[b$bulk_samples$unit == u & b$bulk_samples$kind == tg]
        if (!length(s)) next
        bulk <- b$bulk[[tg]][, s, drop = FALSE]; bulk_type <- "real"
      }
      for (m in mdraw) {
        cohort <- m %in% cohort_m
        mbulk <- bulk
        if (cohort) {   # every unit's samples; the held-out unit's are renamed back after
          mbulk <- if (tg == "pseudobulk") { x <- pb_all; colnames(x)[colnames(x) == u] <- "pseudobulk"; x } else
            b$bulk[[tg]][, b$bulk_samples$sample[b$bulk_samples$kind == tg], drop = FALSE]
        }
        e <- run_method(m, ref, mbulk, bulk_type, list(
          compass_method = p$compass_method, compass_settings = tp$compass_settings %||% list(),
          work_dir = file.path(tempdir(), paste(lv, rf, dr, tg, m, sep = "_")),
          method_settings = tp$method_settings %||% list(), cpus = p$test$resources$unit$cpus %||% 1))
        if (!is.null(e) && cohort) e <- dplyr::filter(e, sample %in% colnames(bulk))
        if (!is.null(e)) rows[[length(rows) + 1]] <- dplyr::mutate(e, unit = u, level = lv, reference = rf, draw = dr, target = tg, method = m,
                                                                bulk_input = if (cohort) "cohort" else "unit")
        say(sprintf("deconv: %s %s draw %d %s %s %s", lv, rf, dr, tg, m, if (is.null(e)) "FAILED" else sprintf("%.0f s", e$seconds[1])))
      }
      if (dr == 1 && "cibersortx" %in% unlist(tp$methods)) {
        e <- read_cibersortx(p$test$cibersortx, u, lv, rf, tg)
        if (!is.null(e)) rows[[length(rows) + 1]] <- dplyr::mutate(e, seconds = NA_real_, unit = u, level = lv, reference = rf, draw = 1L, target = tg,
                                                                method = "cibersortx", bulk_input = "unit")
      }
    }
  }
}
est <- dplyr::bind_rows(rows)
if (nrow(est) && !"est_cells" %in% names(est)) est$est_cells <- NA_real_
if (nrow(est) && !"bulk_input" %in% names(est)) est$bulk_input <- "unit"
readr::write_csv(est, file.path(out, "estimates.csv"))
readr::write_csv(dplyr::bind_rows(truth), file.path(out, "truth.csv"))
say("deconv: unit ", u, " wrote ", nrow(est), " estimates")
