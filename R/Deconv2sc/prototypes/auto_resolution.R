# ---------------------------------------------------------------------------
# auto_resolution.R -- PROTOTYPE: choose a deconvolution resolution from a
# cell-state hierarchy using signature angles
#
# Input: one cellMarkers object at the FINEST level (the leaves), and a tree
# giving every leaf's ancestor at each coarser level -- e.g. depth1_label ->
# depth2_label, or the resolved lineage columns that
# add_resolved_hierarchy_columns() writes (depth.0.1 -> depth.0.2 -> ...).
#
# A "cut" is a set of nodes that together cover every leaf exactly once; each
# node's signature is the exact cell-weighted merge of its leaves' means (see
# cut_matrix()). Angles are measured in the matrix deconvolute() regresses on
# (arithmetic means, count space, rows scaled to unit length).
#
#   1. START   For each level, run the merge phase below and count the nodes
#              that survive. Start from the level that keeps the most
#              identifiable nodes (ties -> the coarser level), or a given one.
#   2. MERGE   While any two nodes are closer than `angle_cutoff`, merge the
#              closest pair first. A merge that covers all of a tree node's
#              leaves IS that node, so repeated merges walk up toward the root;
#              pairs with no common parent (e.g. CD4/CD8 twins) become an
#              explicit union.
#   3. SPLIT   Every node the merge phase did not touch is offered its
#              children at the next level. The split is kept only if every
#              child is at least `angle_cutoff` from its siblings and from
#              every other node; accepted children are offered their own
#              children, down to the leaves.
#
# Result: the final cut, a leaf -> node map, every merge and split decision
# with its angle, per-level statistics, and a cellMarkers object for
# deconvolve() (collapse_to_cut()).
# ---------------------------------------------------------------------------

#' Tree from cell metadata: one row per leaf, one column per level
#' (coarse -> fine); each leaf's ancestor is its majority label at that level.
#' @param meta  data.frame of cell metadata (cells x columns)
#' @param levels metadata columns, coarse -> fine; the last one is the leaf
#' @param root  optional label for a level above all of them (e.g. "CD4")
build_leaf_tree <- function(meta, levels, root = NULL, purity_warn = 0.95) {
  leaf <- levels[length(levels)]
  leaves <- sort(unique(as.character(meta[[leaf]])))
  tree <- data.frame(row.names = leaves)
  if (!is.null(root)) tree$lineage <- root
  for (lv in levels[-length(levels)]) {
    tb <- table(as.character(meta[[leaf]]), as.character(meta[[lv]]))[leaves, , drop = FALSE]
    tree[[lv]] <- colnames(tb)[max.col(tb, ties.method = "first")]
    pur <- apply(tb, 1, max) / rowSums(tb)
    if (any(pur < purity_warn))
      message(sprintf("tree: %d %s type(s) span several %s types (majority used): %s",
                      sum(pur < purity_warn), leaf, lv,
                      paste(names(pur)[pur < purity_warn], collapse = ", ")))
  }
  tree[[leaf]] <- leaves
  tree
}

#' Nodes of one level as a named list of leaf vectors. Labels that repeat
#' across lineages or levels (e.g. Leiden cluster "0") are prefixed by their
#' ancestors so every node name is unique.
level_nodes <- function(tree, level) {
  lv <- match(level, colnames(tree))
  key <- do.call(paste, c(lapply(seq_len(lv), function(i) tree[[i]]), sep = "/"))
  nodes <- split(rownames(tree), key)
  lab <- vapply(names(nodes), function(k) tail(strsplit(k, "/", fixed = TRUE)[[1]], 1), "")
  dup <- lab %in% lab[duplicated(lab)]
  names(nodes) <- ifelse(dup, names(nodes), lab)
  for (i in seq_along(nodes)) attr(nodes[[i]], "level") <- level
  nodes
}

#' Signature matrix of a cut: genes x nodes, as deconvolute() sees it.
cut_matrix <- function(mk, cut, genes = mk$geneset) {
  leaves <- unique(unlist(cut))
  ar <- if (!is.null(mk$genemeans_ar)) mk$genemeans_ar else mk$genemeans
  M  <- 2^ar[genes, leaves, drop = FALSE] - 1                 # linear mean counts
  n  <- as.numeric(mk$subclass_table[leaves]); names(n) <- leaves
  W  <- vapply(cut, function(l) { w <- setNames(numeric(length(leaves)), leaves)
                                  w[l] <- n[l] / sum(n[l]); w }, numeric(length(leaves)))
  X  <- M %*% W
  r  <- sqrt(rowSums(X^2)); X <- X[r > 0, , drop = FALSE] / r[r > 0]   # "equal" weights
  colnames(X) <- names(cut)
  X
}

cut_angles <- function(X) {
  nn <- sqrt(colSums(X^2)); cs <- crossprod(X) / outer(nn, nn)
  A <- acos(pmin(pmax(cs, -1), 1)) * 180 / pi; diag(A) <- Inf; A
}

# name a union of leaves: the tree node it equals, or "a + b"
.node_name <- function(leaves, a, b, tree) {
  for (lv in rev(colnames(tree))) {
    nodes <- level_nodes(tree, lv)
    hit <- which(vapply(nodes, function(l) setequal(l, leaves), logical(1)))
    if (length(hit)) return(list(name = names(nodes)[hit[1]], level = lv))
  }
  list(name = paste(a, b, sep = " + "), level = NA_character_)
}

#' Merge phase: closest pair first until every pair is >= angle_cutoff.
merge_phase <- function(mk, tree, cut, angle_cutoff, genes = mk$geneset) {
  steps <- list(); touched <- character(0)
  repeat {
    if (length(cut) < 2) break
    A <- cut_angles(cut_matrix(mk, cut, genes))
    if (min(A) >= angle_cutoff) break
    ij <- which(A == min(A), arr.ind = TRUE)[1, ]
    a <- names(cut)[ij[1]]; b <- names(cut)[ij[2]]
    nm <- .node_name(c(cut[[a]], cut[[b]]), a, b, tree)
    new <- c(cut[[a]], cut[[b]]); attr(new, "level") <- nm$level
    cut <- c(cut[setdiff(names(cut), c(a, b))], setNames(list(new), nm$name))
    touched <- c(setdiff(touched, c(a, b)), nm$name)
    steps[[length(steps) + 1]] <- data.frame(phase = "merge", node = nm$name, from = paste(a, b, sep = " | "),
                                             angle = round(min(A), 1), accepted = TRUE)
  }
  list(cut = cut, touched = touched, steps = steps)
}

#' Split phase: offer untouched tree nodes their children, recursively.
split_phase <- function(mk, tree, cut, touched, angle_cutoff, genes = mk$geneset) {
  lvls <- colnames(tree); steps <- list()
  queue <- setdiff(names(cut), touched)
  while (length(queue)) {
    nm <- queue[1]; queue <- queue[-1]
    lv <- attr(cut[[nm]], "level")
    if (is.null(lv) || is.na(lv)) next
    i <- match(lv, lvls)
    if (i >= length(lvls)) next
    kids <- Filter(function(l) all(l %in% cut[[nm]]), level_nodes(tree, lvls[i + 1]))
    if (length(kids) < 2) {                      # one child: same cells, go one level down
      if (length(kids) == 1) {
        k <- kids[[1]]; attr(k, "level") <- lvls[i + 1]
        cut <- c(cut[names(cut) != nm], setNames(list(k), names(kids)))
        queue <- c(queue, names(kids))
      }
      next
    }
    cand <- c(cut[names(cut) != nm], kids)
    A <- cut_angles(cut_matrix(mk, cand, genes))
    worst <- min(A[names(kids), , drop = FALSE])
    ok <- worst >= angle_cutoff
    steps[[length(steps) + 1]] <- data.frame(phase = "split", node = nm,
                                             from = paste(names(kids), collapse = " | "),
                                             angle = round(worst, 1), accepted = ok)
    if (ok) { cut <- cand; queue <- c(queue, names(kids)) }
  }
  list(cut = cut, steps = steps)
}

#' Choose a cut. `start` = "auto" or a level name.
auto_resolution <- function(mk, tree, angle_cutoff = 25, start = "auto",
                            genes = mk$geneset, verbose = TRUE) {
  genes <- intersect(genes, rownames(mk$genemeans))
  lv_tab <- do.call(rbind, lapply(colnames(tree), function(lv) {
    cut0 <- level_nodes(tree, lv)
    A <- if (length(cut0) > 1) cut_angles(cut_matrix(mk, cut0, genes)) else matrix(Inf)
    m <- merge_phase(mk, tree, cut0, angle_cutoff, genes)
    data.frame(level = lv, nodes = length(cut0),
               min_angle = round(min(A), 1),
               pairs_below_cutoff = sum(A[upper.tri(A)] < angle_cutoff),
               nodes_after_merge = length(m$cut))
  }))
  if (identical(start, "auto")) start <- lv_tab$level[which.max(lv_tab$nodes_after_merge)]
  if (verbose) message("auto_resolution: start at ", start, " (cutoff ", angle_cutoff, " deg)")
  m <- merge_phase(mk, tree, level_nodes(tree, start), angle_cutoff, genes)
  s <- split_phase(mk, tree, m$cut, m$touched, angle_cutoff, genes)
  cut <- s$cut
  map <- setNames(rep(NA_character_, nrow(tree)), rownames(tree))
  for (nm in names(cut)) map[cut[[nm]]] <- nm
  A <- cut_angles(cut_matrix(mk, cut, genes))
  if (verbose) message(sprintf("auto_resolution: %d nodes, min angle %.1f deg", length(cut), min(A)))
  list(cut = cut, map = map, start = start, levels = lv_tab,
       steps = do.call(rbind, c(m$steps, s$steps)), angles = A, genes = genes)
}

#' cellMarkers object whose subclasses are the nodes of a cut (for
#' deconvolve()). Log means: cell-weighted mean; arithmetic means: weighted on
#' the linear scale; both exact. Filtered matrices: same formulas
#' (approximate, reduceNoise() is not linear). Each node takes the cell group
#' of its largest leaf.
collapse_to_cut <- function(mk, cut, genes = mk$geneset) {
  leaves <- unique(unlist(cut))
  n <- as.numeric(mk$subclass_table[leaves]); names(n) <- leaves
  W <- vapply(cut, function(l) { w <- setNames(numeric(length(leaves)), leaves)
                                 w[l] <- n[l] / sum(n[l]); w }, numeric(length(leaves)))
  logm  <- function(M) if (is.null(M)) NULL else { k <- intersect(leaves, colnames(M))
             X <- M[, k, drop = FALSE] %*% W[k, , drop = FALSE]; colnames(X) <- names(cut); X }
  arith <- function(M) if (is.null(M)) NULL else { k <- intersect(leaves, colnames(M))
             X <- log2((2^M[, k, drop = FALSE] - 1) %*% W[k, , drop = FALSE] + 1); colnames(X) <- names(cut); X }
  out <- mk
  out$genemeans             <- logm(mk$genemeans)
  out$genemeans_filtered    <- logm(mk$genemeans_filtered)
  out$genemeans_ar          <- arith(mk$genemeans_ar)
  out$genemeans_filtered_ar <- arith(mk$genemeans_filtered_ar)
  out$subclass_table <- as.table(vapply(cut, function(l) sum(n[l]), numeric(1)))
  if (!is.null(mk$cell_table)) {
    grp <- vapply(cut, function(l) as.character(mk$cell_table[l[which.max(n[l])]]), "")
    out$cell_table <- factor(setNames(grp, names(cut)), levels = levels(mk$cell_table))
  }
  # every geneset gene must exist in the filtered matrix deconvolute() may use
  g <- intersect(genes, rownames(out$genemeans))
  if (!is.null(out$genemeans_filtered)) g <- intersect(g, rownames(out$genemeans_filtered))
  out$geneset <- g
  out$best_angle <- NULL; out$spillover <- NULL
  out
}


# ===========================================================================
# DECONVOLUTION-TESTED SEARCH
#
# Angles still decide what to TRY (closest neighbour first for merges, most
# separable children first for splits); a deconvolution run on pseudo-bulk
# with known leaf-level proportions decides whether to KEEP it.
#
# Pseudo-bulk: cellGeometry::generate_samples() + simulate_bulk() on the atlas
# cells, the same calls Deconv2sc::generate_pseudo_bulk() makes. Each sample
# records how many cells of every LEAF it holds, so the truth for any set of
# nodes is the sum of its leaves -- ground truth at every level of the tree,
# not just the one a simulation happened to be made at.
#
# Caveat: the pseudo-bulk is drawn from the same cells the markers were built
# from, so absolute accuracy is optimistic; it is the comparison between
# candidate sets that the search uses.
# ===========================================================================

#' Hold out cells so the test is out-of-sample.
#'
#' Without this, the pseudo-bulk is made from the same cells as the signature
#' means, so each type's sampling noise appears in both and even two halves of
#' one population look separable (a fake split passes the test). Each leaf's
#' cells are split: the signature means (genemeans: mean log2(x+1); genemeans_ar:
#' log2(mean x + 1), as cellGeometry computes them) are recomputed from the
#' TRAIN half, and the pseudo-bulk is drawn from the TEST half.
#' @return list(mk = mk with train-half means, counts, leaf = test-half cells)
holdout_split <- function(counts, leaf, mk, genes = mk$geneset, test_frac = 0.5, seed = 1) {
  set.seed(seed)
  leaf <- as.character(leaf)
  test <- unlist(lapply(split(seq_along(leaf), leaf), function(i)
    if (length(i) < 2) integer(0) else sample(i, max(1, round(length(i) * test_frac)))))
  train <- setdiff(seq_along(leaf), test)
  g <- intersect(union(genes, rownames(mk$genemeans_filtered %||% NULL)), rownames(counts))
  X <- counts[g, train, drop = FALSE]; lab <- leaf[train]
  types <- colnames(mk$genemeans)
  lm <- sapply(types, function(t) { i <- which(lab == t); if (!length(i)) return(rep(NA_real_, length(g)))
    Matrix::rowMeans(log1p(X[, i, drop = FALSE]) / log(2)) })
  am <- sapply(types, function(t) { i <- which(lab == t); if (!length(i)) return(rep(NA_real_, length(g)))
    log2(Matrix::rowMeans(X[, i, drop = FALSE]) + 1) })
  rownames(lm) <- rownames(am) <- g
  out <- mk
  out$genemeans <- lm; out$genemeans_ar <- am
  if (!is.null(mk$genemeans_filtered)) {
    fg <- intersect(rownames(mk$genemeans_filtered), g)
    out$genemeans_filtered <- lm[fg, , drop = FALSE]; out$genemeans_filtered_ar <- am[fg, , drop = FALSE]
  }
  out$subclass_table <- as.table(table(factor(lab, levels = types)))
  out$geneset <- intersect(mk$geneset, g)
  list(mk = out, counts = counts[, test, drop = FALSE], leaf = leaf[test])
}

#' Pseudo-bulk with leaf-level truth.
#' @param counts genes x cells count matrix (dgCMatrix fine)
#' @param leaf   leaf label for every cell (columns of counts)
#' @param mk     the leaf-level cellMarkers (its subclass_table sets sampling)
#' @return list(bulk = genes x samples, truth = leaves x samples proportions)
leaf_pseudobulk <- function(counts, leaf, mk, n_samples = 50, times = 3,
                            method = "dirichlet", alpha = 1, seed = 1) {
  set.seed(seed)
  sc <- cellGeometry::generate_samples(mk, n_samples)             # samples x leaves
  bulk <- cellGeometry::simulate_bulk(counts, samples = sc, subclass = leaf,
                                      times = times, method = method, alpha = alpha)
  truth <- t(sc); truth <- sweep(truth, 2, colSums(truth), "/")
  colnames(truth) <- colnames(bulk) <- paste0("P", seq_len(ncol(bulk)))
  list(bulk = as.matrix(bulk), truth = truth)
}

#' Deconvolve a cut with the benchmark's pseudo-bulk settings (those of
#' Deconv2sc::deconvolve() with use_filter = FALSE, arith_mean = TRUE).
#' @return nodes x samples proportions
deconv_cut <- function(mk, cut, genes, bulk, settings = list()) {
  m <- collapse_to_cut(mk, cut, genes)
  m$geneset <- intersect(m$geneset, rownames(bulk))
  if (!is.null(m$group_geneset)) m$group_geneset <- intersect(m$group_geneset, rownames(bulk))
  s <- utils::modifyList(list(comp_amount = 1, group_comp_amount = 0, count_space = TRUE,
                              weight_method = "equal", use_filter = FALSE, arith_mean = TRUE,
                              adjust_comp = TRUE, convert_bulk = "none", check_comp = TRUE,
                              npass = 1, outlier_method = "cooks", outlier_cutoff = 1,
                              outlier_quantile = 0.9, verbose = FALSE), settings)
  fit <- suppressMessages(do.call(cellGeometry::deconvolute, c(list(mk = m, test = bulk), s)))
  p <- t(as.matrix(fit$subclass$output)); p <- sweep(p, 2, colSums(p), "/")
  p[names(cut), , drop = FALSE]
}

#' Per-node accuracy of a cut on the pseudo-bulk. A deconvolution that fails
#' (e.g. a cut too small to fit) scores NA, i.e. the candidate is rejected.
cut_scores <- function(est, cut, truth_leaf) {
  if (is.null(est)) return(data.frame(node = names(cut), r2 = NA_real_, rmse_pp = NA_real_, row.names = names(cut)))
  tc <- t(vapply(cut, function(l) colSums(truth_leaf[l, , drop = FALSE]), numeric(ncol(truth_leaf))))
  r2 <- function(t, e) { v <- sum((t - mean(t))^2); if (v == 0) NA_real_ else 1 - sum((t - e)^2) / v }
  data.frame(node = names(cut),
             r2 = vapply(names(cut), function(n) r2(tc[n, ], est[n, ]), 0),
             rmse_pp = vapply(names(cut), function(n) sqrt(mean((tc[n, ] - est[n, ])^2)) * 100, 0),
             row.names = names(cut))
}

.merge_nodes <- function(cut, a, b, tree) {
  nm <- .node_name(c(cut[[a]], cut[[b]]), a, b, tree)
  new <- c(cut[[a]], cut[[b]]); attr(new, "level") <- nm$level
  list(cut = c(cut[setdiff(names(cut), c(a, b))], setNames(list(new), nm$name)), name = nm$name)
}

# how closely two sets of leaves are related: index of the deepest tree level
# at which all of them share one label (0 = nothing in common, not even lineage)
.lca_depth <- function(leaves, tree) {
  for (i in rev(seq_len(ncol(tree) - 1)))
    if (length(unique(tree[leaves, i])) == 1) return(i)
  0L
}

#' Merge phase, deconvolution-tested.
#'
#' Each poorly estimated node (per-node R^2 < r2_min) is offered merges with
#' nodes within `angle_max` degrees, closest relatives in the tree first
#' (siblings before cousins before other lineages) and by angle within that.
#' A merge is kept only if the merged node itself reaches r2_min; if no
#' candidate does, the node is left as it is and reported as unresolved.
merge_phase_dc <- function(mk, tree, cut, genes, pb, r2_min, angle_max = 35,
                           settings = list()) {
  steps <- list(); touched <- character(0); unresolved <- character(0)
  score <- function(cc) cut_scores(tryCatch(deconv_cut(mk, cc, genes, pb$bulk, settings),
                                            error = function(e) NULL), cc, pb$truth)
  sc <- score(cut)
  repeat {
    bad <- sc$node[!is.na(sc$r2) & sc$r2 < r2_min]
    bad <- setdiff(bad, unresolved)
    if (!length(bad) || length(cut) < 3) break
    A <- cut_angles(cut_matrix(mk, cut, genes))
    b <- bad[which.min(sc[bad, "r2"])]                       # worst node first
    nb <- colnames(A)[A[b, ] < angle_max]
    if (!length(nb)) { unresolved <- c(unresolved, b); next }
    rel <- vapply(nb, function(x) .lca_depth(c(cut[[b]], cut[[x]]), tree), 0L)
    nb <- nb[order(-rel, A[b, nb])]                         # tree first, then angle
    accepted <- FALSE
    for (x in nb) {
      mg <- .merge_nodes(cut, b, x, tree)
      sc2 <- score(mg$cut)
      after <- sc2[mg$name, "r2"]
      ok <- !is.na(after) && after >= r2_min
      steps[[length(steps) + 1]] <- data.frame(phase = "merge", node = mg$name,
        from = paste(b, x, sep = " | "), angle = round(A[b, x], 1),
        r2_before = round(min(sc[c(b, x), "r2"], na.rm = TRUE), 3), r2_after = round(after, 3),
        accepted = ok)
      if (ok) {
        cut <- mg$cut; sc <- sc2
        touched <- c(setdiff(touched, c(b, x)), mg$name)
        accepted <- TRUE; break
      }
    }
    if (!accepted) unresolved <- c(unresolved, b)
  }
  list(cut = cut, touched = touched, steps = steps, scores = sc, unresolved = unresolved)
}

#' Split phase, deconvolution-tested.
split_phase_dc <- function(mk, tree, cut, touched, genes, pb, r2_min, settings = list()) {
  lvls <- colnames(tree); steps <- list()
  score <- function(cc) cut_scores(tryCatch(deconv_cut(mk, cc, genes, pb$bulk, settings),
                                            error = function(e) NULL), cc, pb$truth)
  sc <- score(cut)
  queue <- setdiff(names(cut), touched)
  rejected <- character(0)
  # A split is judged in the context of the current cut, so one refused while
  # its neighbours were still unsplit can pass once they have split: every
  # accepted split puts the refused ones back in the queue (until nothing
  # changes).
  while (length(queue)) {
    # angle decides the order: the node whose children are most separable goes first
    offers <- lapply(queue, function(nm) {
      lv <- attr(cut[[nm]], "level"); i <- match(lv, lvls)
      if (is.null(lv) || is.na(lv) || i >= length(lvls)) return(NULL)
      kids <- Filter(function(l) all(l %in% cut[[nm]]), level_nodes(tree, lvls[i + 1]))
      if (!length(kids)) return(NULL)
      sep <- if (length(kids) > 1) min(cut_angles(cut_matrix(mk, kids, genes))) else Inf
      list(node = nm, kids = kids, sep = sep)
    })
    names(offers) <- queue
    offers <- Filter(Negate(is.null), offers)
    if (!length(offers)) break
    best <- offers[[which.max(vapply(offers, `[[`, 0, "sep"))]]
    queue <- setdiff(queue, best$node)
    if (length(best$kids) == 1) {                       # one child: same cells, one level down
      cut <- c(cut[names(cut) != best$node], best$kids); sc <- score(cut)   # same cells, finer label
      queue <- c(queue, names(best$kids)); next
    }
    cand <- c(cut[names(cut) != best$node], best$kids)
    sc2 <- score(cand)
    kid_r2 <- sc2[names(best$kids), "r2"]
    others <- setdiff(names(cut), best$node)
    newly_bad <- others[!is.na(sc2[others, "r2"]) & sc2[others, "r2"] < r2_min &
                        !(is.na(sc[others, "r2"]) | sc[others, "r2"] < r2_min)]
    ok <- all(!is.na(kid_r2) & kid_r2 >= r2_min) && !length(newly_bad)
    steps[[length(steps) + 1]] <- data.frame(phase = "split", node = best$node,
      from = paste(names(best$kids), collapse = " | "),
      angle = round(best$sep, 1), r2_before = round(sc[best$node, "r2"], 3),
      r2_after = round(min(kid_r2), 3), accepted = ok)
    if (ok) {
      cut <- cand; sc <- sc2
      queue <- unique(c(queue, names(best$kids), intersect(rejected, names(cut))))
      rejected <- character(0)
    } else rejected <- c(rejected, best$node)
  }
  list(cut = cut, steps = steps, scores = sc)
}

#' Deconvolution-tested resolution search.
#' @param pb leaf_pseudobulk() output
#' @param r2_min a node must be estimated at least this well (per-node R^2
#'   across pseudo-bulk samples) to be kept as its own type
auto_resolution_dc <- function(mk, tree, pb, r2_min = 0.5, angle_max = 35, start = "auto",
                               genes = mk$geneset, settings = list(), verbose = TRUE) {
  genes <- intersect(intersect(genes, rownames(mk$genemeans)), rownames(pb$bulk))
  # a start level needs at least 3 types to deconvolve (the lineage root does not)
  start_levels <- Filter(function(lv) length(level_nodes(tree, lv)) >= 3, colnames(tree))
  per_level <- lapply(start_levels, function(lv) {
    if (verbose) message("auto_resolution_dc: merge phase from ", lv)
    m <- merge_phase_dc(mk, tree, level_nodes(tree, lv), genes, pb, r2_min, angle_max, settings = settings)
    list(level = lv, m = m)
  })
  lv_tab <- do.call(rbind, lapply(per_level, function(x) {
    cut0 <- level_nodes(tree, x$level)
    s0 <- cut_scores(tryCatch(deconv_cut(mk, cut0, genes, pb$bulk, settings), error = function(e) NULL),
                     cut0, pb$truth)
    data.frame(level = x$level, nodes = length(cut0),
               nodes_below_r2_min = sum(s0$r2 < r2_min, na.rm = TRUE),
               median_node_r2 = round(stats::median(s0$r2, na.rm = TRUE), 3),
               nodes_after_merge = length(x$m$cut),
               still_below_r2_min = sum(x$m$scores$r2 < r2_min, na.rm = TRUE))
  }))
  if (identical(start, "auto")) {
    ok <- lv_tab$nodes_after_merge - lv_tab$still_below_r2_min       # well-estimated nodes
    start <- lv_tab$level[which.max(ok)]
  }
  if (!start %in% start_levels) stop("start level '", start, "' has fewer than 3 types")
  m <- per_level[[match(start, start_levels)]]$m
  if (verbose) message("auto_resolution_dc: start at ", start, "; split phase")
  s <- split_phase_dc(mk, tree, m$cut, m$touched, genes, pb, r2_min, settings)
  cut <- s$cut
  map <- setNames(rep(NA_character_, nrow(tree)), rownames(tree))
  for (nm in names(cut)) map[cut[[nm]]] <- nm
  if (verbose) message(sprintf("auto_resolution_dc: %d nodes, %d below r2_min", length(cut),
                               sum(s$scores$r2 < r2_min, na.rm = TRUE)))
  list(cut = cut, map = map, start = start, levels = lv_tab, unresolved = m$unresolved,
       steps = do.call(rbind, c(m$steps, s$steps)), scores = s$scores,
       angles = cut_angles(cut_matrix(mk, cut, genes)), genes = genes)
}
