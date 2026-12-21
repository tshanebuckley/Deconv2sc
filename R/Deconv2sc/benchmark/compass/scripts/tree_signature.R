# ---------------------------------------------------------------------------
# tree_signature.R -- a COMPASS signature chosen from a resolution tree
#
#   1. Cluster a cancer's TCM tumour cells per lineage at several resolutions
#      (get_resolution_grid), track cell flow (compute_tree_edges) and resolve
#      a strictly nested tree (add_resolved_hierarchy_columns).
#   2. One leaf-level cellMarkers; any cut's signature is the exact merge of
#      its leaves (collapse_to_cut). TCM pseudo-bulk (Dirichlet + sparse
#      samples, no held-out cells) gives truth at every node.
#   3. Start = the middle of an odd number of resolutions (each level's R^2
#      is still computed and saved for reference).
#   4. Splits, highest mean cosine similarity first, each node once: kept if
#      every child reaches r2_min and the cut, with the children summed back,
#      does not lose pooled R^2. Then prunes among nodes never split, lowest
#      mean similarity first: collapse into the parent if the coarser cut's
#      pooled R^2 improves.
#
# Needs census_benchmark.R, source_pipeline(), R/resolution.R and
# prototypes/auto_resolution.R (collapse_to_cut, deconv_cut, cut_matrix).
# ---------------------------------------------------------------------------

TREE_RES <- c(0.1, 0.2, 0.4, 0.8, 1.2)

#' Cluster one lineage; returns per-cell resolved nodes, raw edges and a raw
#' node table (depth1 counts per cluster) for the clustree figure.
tree_cluster_lineage <- function(obj, lineage, resolutions = TREE_RES, prefix = "state_res.") {
  obj <- get_resolution_grid(obj, resolutions = resolutions, prefix = prefix)
  edges <- compute_tree_edges(obj, prefix = prefix, base_col = "lineage", base_resolution = 0)
  obj <- add_resolved_hierarchy_columns(obj, prefix = prefix, new_prefix = "core.", label_with = "node_id")
  md <- obj[[]]
  rl <- resolution_label(resolutions)
  fin <- strsplit(md[[paste0("core.", rl[length(rl)])]], "/", fixed = TRUE)
  if (any(lengths(fin) != length(rl))) stop(lineage, ": resolved paths do not span every resolution")
  lev <- do.call(rbind, fin)
  lev[] <- paste0(lineage, ":", lev)
  colnames(lev) <- rl
  cells <- data.frame(cell = colnames(obj), lineage = lineage, depth1 = md$depth1_label, lev, check.names = FALSE)
  raw_cols <- c("lineage", paste0(prefix, rl)); raw_res <- c(0, resolutions)
  nodes <- purrr::map2(raw_cols, raw_res, \(cl, r) {
    tibble::tibble(cluster = as.character(md[[cl]]), d1 = md$depth1_label) |>
      dplyr::count(cluster, d1) |>
      tidyr::pivot_wider(names_from = d1, values_from = n, values_fill = 0, names_prefix = "depth1_label_") |>
      dplyr::mutate(resolution = r, node_id = paste0(resolution_label(r), "_", cluster),
                    node_type = if (r == 0) "annotation" else "cluster", .before = 1)
  }) |> dplyr::bind_rows() |> dplyr::mutate(dplyr::across(dplyr::starts_with("depth1_label_"), \(x) tidyr::replace_na(x, 0)))
  nodes$n_cells <- rowSums(nodes[, grepl("^depth1_label_", names(nodes))])
  list(cells = cells, edges = edges, nodes = nodes)
}

#' Leaf tree: rows = leaves, columns = resolutions (node at each level).
tree_from_cells <- function(cells, rl) {
  leaf <- rl[length(rl)]
  tr <- unique(cells[, rl, drop = FALSE])
  if (anyDuplicated(tr[[leaf]])) stop("a leaf has two ancestries")
  rownames(tr) <- tr[[leaf]]
  tr
}

level_cut <- function(tr, r) split(rownames(tr), tr[[r]])
node_leaves <- function(tr, node) { for (r in colnames(tr)) { h <- rownames(tr)[tr[[r]] == node]; if (length(h)) return(h) }; character(0) }
node_level <- function(tr, node) { for (r in colnames(tr)) if (node %in% tr[[r]]) return(r); NA_character_ }
#' Children of a node: its nodes at the first finer level where it divides
#' (a level where it has one child only is passed through).
children_of <- function(tr, node) { r <- node_level(tr, node); i <- match(r, colnames(tr))
  while (i < ncol(tr)) {
    ch <- unique(tr[[i + 1]][rownames(tr) %in% node_leaves(tr, node)])
    if (length(ch) > 1) return(setNames(lapply(ch, \(c) rownames(tr)[tr[[i + 1]] == c]), ch))
    i <- i + 1
  }
  NULL }
#' Parent of a node: its ancestor at the first coarser level where it joins
#' other nodes (a parent with this node as its only child is passed through).
parent_of <- function(tr, node) { r <- node_level(tr, node); i <- match(r, colnames(tr)); nl <- node_leaves(tr, node)
  while (i > 1) {
    p <- unique(tr[[i - 1]][rownames(tr) %in% nl])
    if (length(node_leaves(tr, p)) > length(nl)) return(p)
    i <- i - 1
  }
  NA_character_ }

#' TCM pseudo-bulk with leaf truth: n_dense Dirichlet samples, then n_sparse
#' with a random (1 - keep) share of leaves set to zero. Leaves under
#' min_sample cells are never sampled (sample() on one cell id misbehaves).
tree_pseudobulk <- function(counts, leaf, mk, n_dense = 25, n_sparse = 25, keep = 0.5, times = 3,
                            min_sample = 10, seed = 1) {
  set.seed(seed)
  sc <- cellGeometry::generate_samples(mk, n_dense + n_sparse)
  small <- names(mk$subclass_table)[mk$subclass_table < min_sample]
  sc[, intersect(colnames(sc), small)] <- 0
  for (i in n_dense + seq_len(n_sparse)) {
    z <- sample(ncol(sc), floor(ncol(sc) * (1 - keep))); sc[i, z] <- 0
  }
  bulk <- cellGeometry::simulate_bulk(counts, samples = sc, subclass = leaf, times = times, method = "dirichlet", alpha = 1)
  truth <- t(sc); truth <- sweep(truth, 2, pmax(colSums(truth), 1), "/")
  colnames(truth) <- colnames(bulk) <- paste0("P", seq_len(ncol(bulk)))
  list(bulk = as.matrix(bulk), truth = truth, cells = t(sc))
}

cut_truth <- function(cut, truth) t(vapply(cut, \(l) colSums(truth[l, , drop = FALSE]), numeric(ncol(truth))))
r2_vec <- function(t, e) { v <- sum((t - mean(t))^2); if (v == 0) NA_real_ else 1 - sum((t - e)^2) / v }
fit_cut <- function(mk, cut, pb) tryCatch(suppressWarnings(deconv_cut(mk, cut, mk$geneset, pb$bulk)), error = function(e) NULL)
node_r2 <- function(est, cut, truth) { tc <- cut_truth(cut, truth); vapply(names(cut), \(n) r2_vec(tc[n, ], est[n, ]), 0) }
pooled_r2 <- function(est, cut, truth) { if (is.null(est)) return(NA_real_); r2_vec(as.vector(cut_truth(cut, truth)), as.vector(est[names(cut), ])) }
#' Sum a finer cut's estimate onto a coarser partition.
coarsen <- function(est, fine, coarse) t(vapply(coarse, \(l) colSums(est[names(fine)[vapply(fine, \(f) all(f %in% l), TRUE)], , drop = FALSE]), numeric(ncol(est))))

mean_cos <- function(mk, cut) {
  X <- cut_matrix(mk, cut); nn <- sqrt(colSums(X^2)); C <- crossprod(X) / outer(nn, nn); diag(C) <- NA
  colMeans(C, na.rm = TRUE)
}

#' The search. Returns list(start, level_table, cut, decisions).
tree_search <- function(mk, tr, pb, r2_min = 0.5, min_cells = 20) {
  size <- \(l) sum(mk$subclass_table[l])
  lv <- lapply(setNames(colnames(tr), colnames(tr)), \(r) {
    cut <- level_cut(tr, r); est <- fit_cut(mk, cut, pb)
    r2 <- if (is.null(est)) rep(NA_real_, length(cut)) else node_r2(est, cut, pb$truth)
    sz <- vapply(cut, size, 0)
    tibble::tibble(resolution = r, nodes = length(cut), passing = sum(r2 >= r2_min & sz >= min_cells, na.rm = TRUE),
                   pooled_r2 = pooled_r2(est, cut, pb$truth))
  }) |> dplyr::bind_rows()
  if (ncol(tr) %% 2 == 0) stop("use an odd number of resolutions: the search starts at the middle one")
  start <- colnames(tr)[(ncol(tr) + 1) / 2]                # middle resolution; lv is reported only
  cut <- level_cut(tr, start); est <- fit_cut(mk, cut, pb)
  log <- list(); split_done <- character(0); tried <- character(0)
  # ---- splits: highest mean cosine similarity first, each node once ----
  repeat {
    cand <- setdiff(names(cut), tried); cand <- cand[!vapply(cand, \(n) is.null(children_of(tr, n)) || length(children_of(tr, n)) < 2, TRUE)]
    if (!length(cand)) break
    mc <- mean_cos(mk, cut); n <- cand[which.max(mc[cand])]; tried <- c(tried, n)
    ch <- children_of(tr, n); new <- c(cut[setdiff(names(cut), n)], ch)
    before <- pooled_r2(est, cut, pb$truth); est2 <- fit_cut(mk, new, pb)
    after <- if (is.null(est2)) NA_real_ else r2_vec(as.vector(cut_truth(cut, pb$truth)), as.vector(coarsen(est2, new, cut)[names(cut), ]))
    cr2 <- if (is.null(est2)) NA_real_ else node_r2(est2, new, pb$truth)[names(ch)]
    csz <- vapply(ch, size, 0)
    keep <- !is.na(after) && all(cr2 >= r2_min, na.rm = FALSE) && all(csz >= min_cells) && after >= before
    log[[length(log) + 1]] <- tibble::tibble(phase = "split", node = n, mean_cos = mc[n], candidates = paste(names(ch), collapse = " "),
      r2_before = before, r2_after = after, min_child_r2 = suppressWarnings(min(cr2)), min_child_cells = min(csz), kept = keep)
    if (keep) { cut <- new; est <- est2; split_done <- c(split_done, n) }
  }
  # ---- prunes: nodes never split, lowest mean cosine similarity first, each once;
  #      a kept merge adds its parent, so pruning climbs until a check fails ----
  pq <- setdiff(names(cut), split_done); ptried <- character(0)
  repeat {
    cand <- setdiff(intersect(pq, names(cut)), ptried); if (!length(cand)) break
    mc <- mean_cos(mk, cut); n <- cand[which.min(mc[cand])]; ptried <- c(ptried, n)
    p <- parent_of(tr, n)
    if (is.na(p) || p %in% split_done) { log[[length(log) + 1]] <- tibble::tibble(phase = "prune", node = n, mean_cos = mc[n],
        candidates = NA_character_, r2_before = NA, r2_after = NA, min_child_r2 = NA, min_child_cells = NA, kept = FALSE); next }
    pl <- node_leaves(tr, p); mem <- names(cut)[vapply(cut, \(l) all(l %in% pl), TRUE)]
    ok <- setequal(unlist(cut[mem]), pl) && length(mem) > 1   # one member: same partition, nothing to test
    new <- c(cut[setdiff(names(cut), mem)], setNames(list(pl), p))
    est2 <- if (ok) fit_cut(mk, new, pb) else NULL
    before <- if (ok) r2_vec(as.vector(cut_truth(new, pb$truth)), as.vector(coarsen(est, cut, new)[names(new), ])) else NA_real_
    after <- pooled_r2(est2, new, pb$truth)
    keep <- ok && !is.na(after) && after > before + 1e-6       # a real gain, not rounding
    log[[length(log) + 1]] <- tibble::tibble(phase = "prune", node = n, mean_cos = mc[n], candidates = paste0(p, " <- ", paste(mem, collapse = " ")),
      r2_before = before, r2_after = after, min_child_r2 = NA, min_child_cells = NA, kept = keep)
    if (keep) { cut <- new; est <- est2; pq <- c(pq, p) }   # the merged parent may merge again, upward
  }
  list(start = start, level_table = lv, cut = cut, est = est, decisions = dplyr::bind_rows(log))
}

#' Whole run for one cancer: clustering, search, then relabel CELLxGENE cells
#' onto the chosen nodes, pseudo-bulk and the COMPASS fit.
tree_cancer <- function(atlas, cancer, pull_dir, out_dir, lt_opt, method_opt, scoring,
                        resolutions = TREE_RES, r2_min = 0.5, min_cells = 20, sample_col = "dataset_id") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  rl <- resolution_label(resolutions)
  cl <- lapply(c(CD4 = "CD4", CD8 = "CD8"), \(L) tree_cluster_lineage(subset(atlas, cells = colnames(atlas)[atlas$lineage == L]), L, resolutions))
  for (L in names(cl)) { readr::write_csv(cl[[L]]$edges, file.path(out_dir, paste0("tree_edges_", L, ".csv")))
                         readr::write_csv(cl[[L]]$nodes, file.path(out_dir, paste0("node_table_", L, ".csv"))) }
  cells <- dplyr::bind_rows(lapply(cl, `[[`, "cells"))
  tr <- tree_from_cells(cells, rl)
  atlas$tree_leaf <- cells[[rl[length(rl)]]][match(colnames(atlas), cells$cell)]
  fy <- file.path(out_dir, "filters_leaf.yaml"); yaml::write_yaml(list(lineage = c("CD4", "CD8")), fy)
  mk <- do.call(build_cell_markers, c(list(sobj.file = atlas, label = "tree_leaf", filters.file = fy), method_opt$markers))
  saveRDS(mk, file.path(out_dir, "markers_leaf.rds"))
  pb <- tree_pseudobulk(SeuratObject::LayerData(atlas, layer = "counts"), atlas$tree_leaf, mk)
  sr <- tree_search(mk, tr, pb, r2_min = r2_min, min_cells = min_cells)
  readr::write_csv(sr$level_table, file.path(out_dir, "start_levels.csv"))
  writeLines(sr$start, file.path(out_dir, "start.txt"))
  readr::write_csv(sr$decisions, file.path(out_dir, "tree_decisions.csv"))
  final <- tibble::tibble(node = rep(names(sr$cut), lengths(sr$cut)), leaf = unlist(sr$cut, use.names = FALSE))
  readr::write_csv(final, file.path(out_dir, "final_cut.csv"))
  saveRDS(list(tree = tr, start = sr$start, cut = sr$cut, pb_truth = pb$truth), file.path(out_dir, "tree_search.rds"))
  atlas$tree_label <- final$node[match(atlas$tree_leaf, final$leaf)]
  maj <- cells |> dplyr::mutate(node = final$node[match(cells[[rl[length(rl)]]], final$leaf)]) |>
    dplyr::count(node, depth1) |> dplyr::group_by(node) |> dplyr::slice_max(n, n = 1, with_ties = FALSE) |>
    dplyr::select(node, depth1_majority = depth1)
  readr::write_csv(maj, file.path(out_dir, "node_depth1_majority.csv"))
  # relabel + pseudo-bulk + fit, with the tree labels as the "depth2" states
  ld <- file.path(out_dir, "label"); pd <- file.path(out_dir, "pseudobulk"); fd <- file.path(out_dir, "fit")
  tryCatch(label_cancer(atlas, cancer, pull_dir, ld, lt_opt, res_col = "tree_label", sample_col = sample_col),
    error = function(e) {   # STACAS can find no anchors between TCM batches at fine states
      # STACAS can fail at fine states: no anchors, or an Rcpp error inside its integration
      if (identical(lt_opt$reference$integration, "none")) stop(e)   # nothing left to fall back to
      message("reference integration failed (", conditionMessage(e), "); retrying without integration")
      lt2 <- lt_opt; lt2$reference$integration <- "none"
      writeLines(paste("reference built without batch integration:", conditionMessage(e)), file.path(out_dir, "NOTE_integration.txt"))
      label_cancer(atlas, cancer, pull_dir, ld, lt2, res_col = "tree_label", sample_col = sample_col)
    })
  pseudobulk_cancer(cancer, pull_dir, ld, pd)
  dir.create(fd, showWarnings = FALSE)
  states <- readLines(file.path(ld, "states_depth2.txt"))
  fy2 <- file.path(fd, "filters.yaml"); yaml::write_yaml(list(tree_label = states), fy2)
  mk2 <- do.call(build_cell_markers, c(list(sobj.file = atlas, label = "tree_label", filters.file = fy2), method_opt$markers))
  mrds <- file.path(fd, "markers_raw.rds"); saveRDS(mk2, mrds)
  fit <- run_compass_fit(readRDS(file.path(pd, "pseudobulk.rds"))$bulk, mrds, method_opt, "pseudobulk", scoring, fd, resolution = "tree")
  fit$fit <- NULL; saveRDS(fit, file.path(fd, "fit.rds"))
  invisible(list(start = sr$start, n_nodes = length(sr$cut), decisions = sr$decisions))
}
