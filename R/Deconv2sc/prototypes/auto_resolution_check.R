#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# auto_resolution_check.R -- choose a deconvolution resolution automatically
# (prototypes/auto_resolution.R) and score it, on the cluster.
#
#   Rscript auto_resolution_check.R \
#     --cd4 /ix/hpark/bulk2SC/data/atlas/CD4_with_depth2.rds \
#     --cd8 /ix/hpark/bulk2SC/data/atlas/CD8_with_depth2.rds \
#     --sim-cd4 /ix/.../sigNATURE_simulation_results_CD4.rds \
#     --sim-cd8 /ix/.../sigNATURE_simulation_results_CD8.rds \
#     --out /ix/hpark/bulk2SC/outputs/auto_resolution \
#     [--levels depth1_label,depth2_label] [--score-level depth1_label] \
#     [--test deconvolution] [--r2-min 0.5] [--angle-max 35] [--cutoff 25]
#     [--start auto] [--context /path/filters.yaml] [--n-pseudo 50]
#     [--max-cells-per-leaf 2000] [--holdout 0.5]
#
# --test deconvolution (default): angles decide which merge or split to TRY;
#   a deconvolution on held-out pseudo-bulk built from the atlas cells (leaf-
#   level truth, so truth exists at every level) decides whether to KEEP it.
#   Half of each leaf's cells (--holdout) make the pseudo-bulk, the other half
#   the signature means, so a split cannot pass on sampling noise.
#   --r2-min: a node must reach this per-node R^2 to stay its own type.
#   --angle-max: only pairs closer than this are considered for merging.
# --test angle: the earlier angle-only search; --cutoff is its threshold.
#
# --levels: metadata columns, coarse -> fine, present in BOTH atlases. Any
#   nested labelling works: depth1_label,depth2_label, or the resolved lineage
#   columns from add_resolved_hierarchy_columns() (e.g. depth.0.1,depth.0.2,...)
#   if they are saved on the objects. The lineage (CD4 / CD8) is added as the
#   root automatically.
# --score-level: the level the pseudo-bulk truth exists at. Every signature is
#   scored there: each node's estimate goes to its parent at that level; nodes
#   that span several parents score those parents together as one group.
#
# Paths absolute or relative to where you run it; no environment variables.
# Builds cellMarkers once per level per lineage, so budget roughly
# (number of levels) x parameters/build_TCM.sh.
#
# Writes to --out:
#   levels.csv        per level: nodes, closest pair, pairs below the cutoff,
#                     nodes left after merging
#   steps.csv         every merge and split decision with its angle
#   final_cut.csv     chosen nodes: level, leaves, parent group, nearest angle,
#                     and (deconvolution test) R^2 on the held-out pseudo-bulk
#   summary.csv       R2 / RMSE at --score-level: each level as-is vs the
#                     automatic cut
#   per_group.csv     the same per parent group
#   comparison.png
# ---------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default = NULL) { i <- which(args == flag); if (!length(i)) default else args[i[1] + 1] }
need <- c("--cd4", "--cd8", "--sim-cd4", "--sim-cd8", "--out")
miss <- need[vapply(need, function(f) is.null(arg(f)), logical(1))]
if (length(miss)) stop("missing argument(s): ", paste(miss, collapse = ", "))
full <- function(p) if (is.null(p)) NULL else normalizePath(path.expand(p), winslash = "/", mustWork = FALSE)
cd4 <- full(arg("--cd4")); cd8 <- full(arg("--cd8")); sim4 <- full(arg("--sim-cd4")); sim8 <- full(arg("--sim-cd8"))
out <- full(arg("--out")); ctx <- full(arg("--context"))
levels      <- strsplit(arg("--levels", "depth1_label,depth2_label"), ",")[[1]]
score_level <- arg("--score-level", levels[1])
cutoff      <- as.numeric(arg("--cutoff", "25"))
start       <- arg("--start", "auto")
test        <- arg("--test", "deconvolution")
r2_min      <- as.numeric(arg("--r2-min", "0.5"))
angle_max   <- as.numeric(arg("--angle-max", "35"))
n_pseudo    <- as.integer(arg("--n-pseudo", "50"))
max_cells   <- as.integer(arg("--max-cells-per-leaf", "2000"))
holdout     <- as.numeric(arg("--holdout", "0.5"))
if (!test %in% c("deconvolution", "angle")) stop("--test must be 'deconvolution' or 'angle'")
for (f in c(cd4, cd8, sim4, sim8, ctx)) if (!file.exists(f)) stop("not found: ", f)
if (!score_level %in% levels) stop("--score-level must be one of --levels")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

a <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", a[startsWith(a, "--file=")])[1]))
src  <- full(arg("--deconv2sc", file.path(here, "..", "R")))
say  <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
suppressPackageStartupMessages({ library(tidyverse); library(Seurat); library(cellGeometry) })
for (f in c("utils.R", "markers.R", "deconv.R")) source(file.path(src, f))
source(file.path(here, "auto_resolution.R"))

# ---- metadata (for the tree) and, for the deconvolution test, a capped
#      sample of each leaf's cells -- from the cells build_cell_markers() uses
read_atlas <- function(file, want_counts) {
  obj <- readRDS(file); md <- obj@meta.data
  miss <- setdiff(levels, names(md)); if (length(miss)) stop(basename(file), " lacks column(s): ", paste(miss, collapse = ", "))
  keep <- rep(TRUE, nrow(md))
  if (!is.null(ctx)) { flt <- yaml::read_yaml(ctx); for (k in names(flt)) keep <- keep & md[[k]] %in% flt[[k]] }
  md <- md[keep, levels, drop = FALSE]
  counts <- NULL
  if (want_counts) {
    set.seed(1)
    leaf <- as.character(md[[tail(levels, 1)]])
    idx <- unlist(lapply(split(seq_along(leaf), leaf), function(i) if (length(i) > max_cells) sample(i, max_cells) else i))
    obj <- tryCatch(SeuratObject::JoinLayers(obj), error = function(e) obj)
    counts <- SeuratObject::LayerData(obj, layer = "counts")[, rownames(md)[idx], drop = FALSE]
    counts <- list(counts = counts, leaf = leaf[idx])
  }
  rm(obj); gc(verbose = FALSE)
  list(meta = md, cells = counts)
}
say("reading atlases: ", paste(levels, collapse = " > "))
at4 <- read_atlas(cd4, test == "deconvolution"); at8 <- read_atlas(cd8, test == "deconvolution")
tree <- rbind(build_leaf_tree(at4$meta, levels, root = "CD4"),
              build_leaf_tree(at8$meta, levels, root = "CD8"))
if (anyDuplicated(rownames(tree))) stop("leaf labels repeat across CD4 and CD8; make them unique")
write.csv(cbind(leaf = rownames(tree), tree), file.path(out, "tree.csv"), row.names = FALSE)

# ---- cellMarkers at every level, per lineage, merged
mk <- list()
for (lv in levels) {
  say("build_cell_markers at ", lv)
  m4 <- build_cell_markers(cd4, label = lv, filters.file = ctx %||% NA)
  m8 <- build_cell_markers(cd8, label = lv, filters.file = ctx %||% NA)
  mk[[lv]] <- cellGeometry::mergeMarkers(mk1 = m4, mk2 = m8, transform = "none")
  rm(m4, m8); gc(verbose = FALSE)
}
saveRDS(mk, file.path(out, "markers_by_level.rds"))
leaf_mk <- mk[[tail(levels, 1)]]
genes   <- Reduce(union, lapply(mk, `[[`, "geneset"))     # markers chosen at any level
say(length(genes), " marker genes across levels")

# ---- automatic resolution
if (test == "angle") {
  ar <- auto_resolution(leaf_mk, tree, angle_cutoff = cutoff, start = start, genes = genes)
} else {
  keep_g <- intersect(union(union(genes, leaf_mk$group_geneset), rownames(leaf_mk$genemeans_filtered)),
                      intersect(rownames(at4$cells$counts), rownames(at8$cells$counts)))
  counts <- cbind(at4$cells$counts[keep_g, ], at8$cells$counts[keep_g, ])
  leaf   <- c(at4$cells$leaf, at8$cells$leaf); rm(at4, at8); gc(verbose = FALSE)
  say("held-out pseudo-bulk: ", ncol(counts), " cells, ", n_pseudo, " samples, holdout ", holdout)
  ho <- holdout_split(counts, leaf, leaf_mk, genes = genes, test_frac = holdout)
  pb <- leaf_pseudobulk(ho$counts, ho$leaf, ho$mk, n_samples = n_pseudo)
  rm(counts); gc(verbose = FALSE)
  ar <- auto_resolution_dc(ho$mk, tree, pb, r2_min = r2_min, angle_max = angle_max, start = start, genes = genes)
  write.csv(cbind(node = rownames(ar$scores), ar$scores[, -1]), file.path(out, "final_cut_pseudobulk_scores.csv"), row.names = FALSE)
}
write.csv(ar$levels, file.path(out, "levels.csv"), row.names = FALSE)
if (!is.null(ar$steps)) write.csv(ar$steps, file.path(out, "steps.csv"), row.names = FALSE)
if (length(ar$unresolved)) {
  say("WARNING ", length(ar$unresolved), " node(s) below --r2-min that no merge fixed: ", paste(ar$unresolved, collapse = ", "))
  write.csv(data.frame(node = ar$unresolved), file.path(out, "unresolved.csv"), row.names = FALSE)
}

# ---- pseudo-bulk, truth at score_level, deconvolve
s4 <- readRDS(sim4); s8 <- readRDS(sim8)
bulk  <- s4$sim_bulk + s8$sim_bulk[rownames(s4$sim_bulk), colnames(s4$sim_bulk)]
truth <- t(cbind(s4$sim_counts, s8$sim_counts)); truth <- sweep(truth, 2, colSums(truth), "/")
rm(s4, s8); gc(verbose = FALSE)
bdir <- file.path(out, "bulk"); dir.create(bdir, showWarnings = FALSE); save_bulk_rnaseq(as.data.frame(bulk), dir = bdir)
run_deconvolve <- function(m, tag) {
  f <- file.path(out, paste0("markers_", tag, ".rds")); saveRDS(m, f)
  fit <- deconvolve(cell_markers = f, bulk_data_dir = bdir, path = file.path(out, paste0("fit_", tag)),
                    count_space = TRUE, weight_method = "equal", use_filter = FALSE, arith_mean = TRUE, verbose = FALSE)
  p <- t(as.matrix(fit$subclass$output)); sweep(p, 2, colSums(p), "/")
}

r2   <- function(t, e) 1 - sum((t - e)^2) / sum((t - mean(t))^2)
rmse <- function(t, e) sqrt(mean((t - e)^2)) * 100
leaf_parent <- setNames(tree[[score_level]], rownames(tree))
score_cut <- function(est, cut, tag) {
  parents <- intersect(unique(leaf_parent), rownames(truth))
  grp <- setNames(parents, parents)
  for (l in cut) { ps <- intersect(unique(leaf_parent[l]), parents)
    if (length(ps) > 1) { g <- paste(sort(unique(grp[ps])), collapse = " + "); grp[grp %in% grp[ps]] <- g } }
  t_g <- rowsum(truth[parents, , drop = FALSE], grp[parents])
  node_grp <- vapply(names(cut), function(n) grp[leaf_parent[cut[[n]][1]]], "")
  e_g <- rowsum(est[names(cut), , drop = FALSE], node_grp)
  e_g <- e_g[match(rownames(t_g), rownames(e_g)), , drop = FALSE]; e_g[is.na(e_g)] <- 0; rownames(e_g) <- rownames(t_g)
  list(overall = data.frame(signature = tag, nodes = length(cut), scored_groups = nrow(t_g),
                            r2 = r2(as.vector(t_g), as.vector(e_g)), rmse_pp = rmse(as.vector(t_g), as.vector(e_g))),
       per_group = data.frame(signature = tag, group = rownames(t_g),
                              r2 = vapply(rownames(t_g), function(g) r2(t_g[g, ], e_g[g, ]), 0),
                              rmse_pp = vapply(rownames(t_g), function(g) rmse(t_g[g, ], e_g[g, ]), 0),
                              mean_truth_pct = rowMeans(t_g) * 100, mean_est_pct = rowMeans(e_g) * 100))
}

results <- list()
for (lv in levels) {                       # each level as-is, all types, no pipeline
  say("deconvolve: ", lv, " as-is")
  cut <- level_nodes(tree, lv)
  results[[lv]] <- score_cut(run_deconvolve(collapse_to_cut(leaf_mk, cut, genes), lv), cut,
                             sprintf("%s as-is", lv))
}
say("deconvolve: automatic cut")
results$auto <- score_cut(run_deconvolve(collapse_to_cut(leaf_mk, ar$cut, genes), "auto"), ar$cut,
                          if (test == "angle") sprintf("automatic, angle (start %s, %g deg)", ar$start, cutoff)
                          else sprintf("automatic, deconvolution (start %s, R2 >= %g)", ar$start, r2_min))

fc <- data.frame(node = names(ar$cut),
                 level = vapply(ar$cut, function(l) attr(l, "level") %||% NA_character_, ""),
                 n_leaves = lengths(ar$cut),
                 leaves = vapply(ar$cut, paste, "", collapse = "; "),
                 parent = vapply(ar$cut, function(l) paste(unique(leaf_parent[l]), collapse = " + "), ""),
                 nearest_angle = round(apply(ar$angles, 1, min), 1),
                 pseudobulk_r2 = if (!is.null(ar$scores)) round(ar$scores[names(ar$cut), "r2"], 3) else NA)
write.csv(fc, file.path(out, "final_cut.csv"), row.names = FALSE)
summ <- do.call(rbind, lapply(results, `[[`, "overall"))
write.csv(summ, file.path(out, "summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(results, `[[`, "per_group")), file.path(out, "per_group.csv"), row.names = FALSE)
print(ar$levels, row.names = FALSE); print(summ, row.names = FALSE, digits = 3)

d <- summ |> mutate(label = factor(sprintf("%s\n(%d nodes)", signature, nodes), levels = sprintf("%s\n(%d nodes)", signature, nodes))) |>
  select(label, `R^2` = r2, `RMSE (pp)` = rmse_pp) |> pivot_longer(-label, names_to = "metric")
p <- ggplot(d, aes(label, value)) +
  geom_col(width = 0.65, fill = "#4C72B0", colour = "grey20", linewidth = 0.25) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", value), vjust = ifelse(value >= 0, -0.4, 1.3)), size = 3.4) +
  facet_wrap(~ metric, ncol = 1, scales = "free_y") + scale_y_continuous(expand = expansion(mult = 0.15)) +
  labs(x = NULL, y = NULL, title = sprintf("COMPASS: fixed levels vs automatic resolution, scored at %s", score_level)) +
  theme_bw(base_size = 12) + theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank())
ggsave(file.path(out, "comparison.png"), p, width = 10, height = 7, dpi = 200)
say("done -> ", out)
