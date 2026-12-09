#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# depth2_angle_check.R -- compare marker_pipeline() (Otsu) with the angle
# prototype at a finer resolution, on the cluster.
#
#   Rscript depth2_angle_check.R \
#     --cd4 /ix/hpark/bulk2SC/data/atlas/CD4_with_depth2.rds \
#     --cd8 /ix/hpark/bulk2SC/data/atlas/CD8_with_depth2.rds \
#     --sim-cd4 /ix/.../sigNATURE_simulation_results_CD4.rds \
#     --sim-cd8 /ix/.../sigNATURE_simulation_results_CD8.rds \
#     --out /ix/hpark/bulk2SC/outputs/depth2_angle_check \
#     [--context /ix/hpark/bulk2SC/params/skcm_primary_tumor.yaml] \
#     [--label depth2_label] [--parent depth1_label] [--cutoffs 20,25,30]
#
# Paths may be absolute or relative to the directory you run from. No
# environment variables. Needs ~ the resources of parameters/build_TCM.sh.
#
# WHAT IT MEASURES. The pseudo-bulk has ground truth only at depth1, so depth2
# estimates are SUMMED UP TO THEIR depth1 PARENT and scored there. That tests
# whether the finer signature still apportions cells correctly at the level
# that can be verified; it cannot test the split between sibling depth2 types
# inside one parent. Where a merge joins types with different parents, those
# parents are scored together as one group. Types marker_pipeline() drops
# contribute 0 to their parent.
#
# Writes to --out:
#   summary.csv           one row per signature: types, merges/drops, R2, RMSE
#   steps.csv             every angle merge (cutoff, pair, angle)
#   otsu_dropped.csv      depth2 types the Otsu pipeline drops, with parent
#   per_parent.csv        R2 / RMSE per depth1 parent (group), per signature
#   closest_pairs.csv     the 30 closest depth2 pairs in the regression matrix
#   comparison.png        R2 / RMSE bars
# ---------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default = NULL) {
  i <- which(args == flag); if (!length(i)) return(default); args[i[1] + 1]
}
need <- c("--cd4", "--cd8", "--sim-cd4", "--sim-cd8", "--out")
miss <- need[vapply(need, function(f) is.null(arg(f)), logical(1))]
if (length(miss)) stop("missing argument(s): ", paste(miss, collapse = ", "))
full <- function(p) if (is.null(p)) NULL else normalizePath(path.expand(p), winslash = "/", mustWork = FALSE)
cd4 <- full(arg("--cd4")); cd8 <- full(arg("--cd8"))
sim4 <- full(arg("--sim-cd4")); sim8 <- full(arg("--sim-cd8"))
out <- full(arg("--out")); ctx <- full(arg("--context"))
label   <- arg("--label", "depth2_label")
parent  <- arg("--parent", "depth1_label")
cutoffs <- as.numeric(strsplit(arg("--cutoffs", "20,25,30"), ",")[[1]])
for (f in c(cd4, cd8, sim4, sim8, ctx)) if (!file.exists(f)) stop("not found: ", f)
dir.create(out, showWarnings = FALSE, recursive = TRUE)

a <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", a[startsWith(a, "--file=")])[1]))
src  <- full(arg("--deconv2sc", file.path(here, "..", "R")))
say  <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

suppressPackageStartupMessages({ library(tidyverse); library(Seurat); library(cellGeometry) })
for (f in c("utils.R", "markers.R", "deconv.R")) source(file.path(src, f))
source(file.path(here, "marker_pipeline_angle.R"))

# ---- parent map: each depth2 type -> its depth1 type, from the atlas metadata
parent_map <- function(file) {
  md <- readRDS(file)@meta.data
  if (!all(c(label, parent) %in% names(md))) stop(basename(file), ": needs columns ", label, " and ", parent)
  if (!is.null(ctx)) {                       # the same cells build_cell_markers keeps
    flt <- yaml::read_yaml(ctx)
    for (k in names(flt)) md <- md[md[[k]] %in% flt[[k]], , drop = FALSE]
  }
  tb <- table(md[[label]], md[[parent]])
  pm <- setNames(colnames(tb)[max.col(tb, ties.method = "first")], rownames(tb))
  impure <- rownames(tb)[apply(tb, 1, max) / rowSums(tb) < 0.95]
  if (length(impure)) say("WARNING ", length(impure), " ", label, " type(s) span several ", parent,
                          " types; using the majority parent: ", paste(impure, collapse = ", "))
  pm
}
say("parent map from atlas metadata")
pmap <- c(parent_map(cd4), parent_map(cd8)); gc(verbose = FALSE)

# ---- markers at the finer label, as build_TCM.R does
say("build_cell_markers CD4 / CD8 at ", label)
mk4 <- build_cell_markers(cd4, label = label, filters.file = ctx %||% NA)
mk8 <- build_cell_markers(cd8, label = label, filters.file = ctx %||% NA)
tcm <- cellGeometry::mergeMarkers(mk1 = mk4, mk2 = mk8, transform = "none")
rm(mk4, mk8); gc(verbose = FALSE)
saveRDS(tcm, file.path(out, "tcm_markers_merged.rds"))
say(ncol(tcm$genemeans), " ", label, " types, ", length(tcm$geneset), " marker genes")

# ---- pseudo-bulk and depth1 truth
s4 <- readRDS(sim4); s8 <- readRDS(sim8)
bulk  <- s4$sim_bulk + s8$sim_bulk[rownames(s4$sim_bulk), colnames(s4$sim_bulk)]
truth <- t(cbind(s4$sim_counts, s8$sim_counts)); truth <- sweep(truth, 2, colSums(truth), "/")
rm(s4, s8); gc(verbose = FALSE)
unknown <- setdiff(unique(pmap), rownames(truth))
if (length(unknown)) say("WARNING parents not in the depth1 truth: ", paste(unknown, collapse = ", "))

bdir <- file.path(out, "bulk"); dir.create(bdir, showWarnings = FALSE)
save_bulk_rnaseq(as.data.frame(bulk), dir = bdir)
run_deconvolve <- function(mk, tag) {
  f <- file.path(out, paste0("markers_", tag, ".rds")); saveRDS(mk, f)
  fit <- deconvolve(cell_markers = f, bulk_data_dir = bdir, path = file.path(out, paste0("fit_", tag)),
                    count_space = TRUE, weight_method = "equal", use_filter = FALSE, arith_mean = TRUE,
                    verbose = FALSE)
  p <- t(as.matrix(fit$subclass$output)); sweep(p, 2, colSums(p), "/")
}

# ---- score: sum final types up to depth1 parents; merges across parents
#      join those parents into one scoring group
r2   <- function(t, e) 1 - sum((t - e)^2) / sum((t - mean(t))^2)
rmse <- function(t, e) sqrt(mean((t - e)^2)) * 100
score_parent <- function(est, final_map, tag) {
  # final_map: depth2 type -> final type (NA = dropped)
  parents <- intersect(unique(pmap), rownames(truth))
  grp <- setNames(parents, parents)                       # parent -> scoring group
  for (ft in unique(na.omit(final_map))) {                # union parents joined by a merge
    ps <- unique(pmap[names(final_map)[which(final_map == ft)]])
    ps <- intersect(ps, parents)
    if (length(ps) > 1) { g <- paste(sort(unique(grp[ps])), collapse = " + "); grp[grp %in% grp[ps]] <- g }
  }
  t_g <- rowsum(truth[parents, , drop = FALSE], grp[parents])
  # each final type's estimate goes to the group of its (first) depth2 member's parent
  ft_parent <- vapply(rownames(est), function(ft) {
    m <- names(final_map)[which(final_map == ft)]; grp[pmap[m[1]]] }, "")
  e_g <- rowsum(est, ft_parent)
  e_g <- e_g[match(rownames(t_g), rownames(e_g)), , drop = FALSE]; e_g[is.na(e_g)] <- 0
  rownames(e_g) <- rownames(t_g)
  list(overall = data.frame(signature = tag, final_types = nrow(est), scored_groups = nrow(t_g),
                            r2 = r2(as.vector(t_g), as.vector(e_g)), rmse_pp = rmse(as.vector(t_g), as.vector(e_g))),
       per_group = data.frame(signature = tag, group = rownames(t_g),
                              r2 = vapply(rownames(t_g), function(g) r2(t_g[g, ], e_g[g, ]), 0),
                              rmse_pp = vapply(rownames(t_g), function(g) rmse(t_g[g, ], e_g[g, ]), 0),
                              mean_truth_pct = rowMeans(t_g) * 100, mean_est_pct = rowMeans(e_g) * 100))
}

types <- colnames(tcm$genemeans)
ident <- setNames(types, types)
results <- list(); steps <- list()

say("signature: all types, no pipeline")
results$none <- score_parent(run_deconvolve(tcm, "none"), ident, sprintf("all %d types (no pipeline)", length(types)))

say("signature: marker_pipeline (Otsu)")
mp <- marker_pipeline(tcm, out_dir = file.path(out, "marker_pipeline_plots"), format = "png")
om <- ident; om[mp$dropped] <- NA
results$otsu <- score_parent(run_deconvolve(mp$mk_deconv, "otsu"), om,
                             sprintf("marker_pipeline (Otsu), %d dropped", length(mp$dropped)))
write.csv(data.frame(type = mp$dropped, parent = pmap[mp$dropped]), file.path(out, "otsu_dropped.csv"), row.names = FALSE)

for (cut in cutoffs) {
  say("signature: angle merge < ", cut, " deg")
  pa <- marker_pipeline_angle(tcm, angle_cutoff = cut, verbose = FALSE)
  results[[paste0("a", cut)]] <- score_parent(run_deconvolve(pa$mk_deconv, paste0("angle", cut)), pa$map,
                                              sprintf("angle merge < %g deg, %d merges", cut, NROW(pa$steps)))
  if (!is.null(pa$steps)) steps[[as.character(cut)]] <- cbind(cutoff = cut, pa$steps)
}

A <- signature_angles(signature_matrix(tcm))
cp <- which(upper.tri(A), arr.ind = TRUE)
cp <- data.frame(a = rownames(A)[cp[, 1]], b = colnames(A)[cp[, 2]], angle = A[cp])
cp <- head(cp[order(cp$angle), ], 30)
cp$parent_a <- pmap[cp$a]; cp$parent_b <- pmap[cp$b]
write.csv(cp, file.path(out, "closest_pairs.csv"), row.names = FALSE)

summ <- do.call(rbind, lapply(results, `[[`, "overall"))
write.csv(summ, file.path(out, "summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(results, `[[`, "per_group")), file.path(out, "per_parent.csv"), row.names = FALSE)
if (length(steps)) write.csv(do.call(rbind, steps), file.path(out, "steps.csv"), row.names = FALSE)
print(summ, row.names = FALSE, digits = 3)

d <- summ |> mutate(label = factor(sprintf("%s\n(%d types)", signature, final_types), levels = sprintf("%s\n(%d types)", signature, final_types))) |>
  select(label, `R^2` = r2, `RMSE (pp)` = rmse_pp) |> pivot_longer(-label, names_to = "metric")
p <- ggplot(d, aes(label, value)) +
  geom_col(width = 0.7, fill = "#4C72B0", colour = "grey20", linewidth = 0.25) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", value), vjust = ifelse(value >= 0, -0.4, 1.3)), size = 3.4) +
  facet_wrap(~ metric, ncol = 1, scales = "free_y") + scale_y_continuous(expand = expansion(mult = 0.15)) +
  labs(x = NULL, y = NULL, title = sprintf("COMPASS at %s, scored at %s", label, parent),
       subtitle = "estimates summed to the parent type; merges across parents score those parents together") +
  theme_bw(base_size = 12) + theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank())
ggsave(file.path(out, "comparison.png"), p, width = 11, height = 7.5, dpi = 200)
say("done -> ", out)
