# Copied from the original source code: https://github.com/myles-lewis/cellGeometry/blob/main/R/plot_comp.R#L34
# A few lines are added/modified to allow labeling of lines (representing cell type).
plot_comp_with_labels <- function(x, overlay = TRUE, type = c("counts", "percent"),
                                  mfrow = NULL, ...) {
  if (!inherits(x, "deconv")) stop("not a 'deconv' class object")
  if (is.null(x$comp_check)) stop("missing comp_check analysis")
  type <- match.arg(type)
  
  ylab <- "min output"
  mat <- x$comp_check$mat  # sample, comp, subclass
  if (type == "percent") {
    mat <- compmat_percent(mat)
    ylab <- "min output (%)"
  }
  n <- dim(mat)[3]
  comp <- x$comp_check$comp
  # LINE MODIFIED TO INCLUDE EXPLICIT CALL TO "colMins" from "MatrixGenerics"
  minx <- lapply(1:n, function(i) MatrixGenerics::colMins(mat[, , i]))
  names(minx) <- dimnames(mat)[[3]] 
  new.args <- list(...)
  
  if (overlay) {
    yr <- range(minx)
    # LINE MODIFIED TO INCLUDE EXPLICIT CALL TO "hue_pal" from "scales"
    scheme <- scales::hue_pal(h = c(0, 270), c = 120)(n)
    args <- list(x = NA, las = 1, xlim = c(0, 1), ylim = yr,
                 xlab = "Compensation", ylab = ylab)
    if (length(new.args)) args[names(new.args)] <- new.args
    
    # LINE ADDED TO ENSURE WE DRAW THE LEGEND OUTSIDE OF THE PLOT
    op <- par(mar = c(5, 4, 4, 8) + 0.1)
    on.exit(par(op))
    
    do.call(plot, args)
    abline(h = 0)
    for (i in seq_len(n)) {
      lines(comp, minx[[i]], col = scheme[i])
    }
    # LINE ADDED TO LABEL LINES
    legend(x = par("usr")[2], y = mean(par("usr")[3:4]),
           legend = names(minx), col = scheme, lty = 1,
           bty = "n", cex = 0.8, xjust = 0, yjust = 0.5, xpd = NA)
  } else {
    nr1 <- ceiling(sqrt(n))
    nr2 <- ceiling(n / nr1)
    if (is.null(mfrow)) mfrow <- c(nr1, nr2)
    op <- par(bty = "l", mgp = c(2.2, 0.6, 0), tcl = -0.3,
              mar = c(3.7, 4.5, 1.5, 1.1), mfrow = mfrow)
    on.exit(par(op))
    for (i in seq_len(n)) {
      ylim <- range(minx[[i]])
      if (ylim[1] > 0) ylim[1] <- 0
      if (ylim[2] < 0) ylim[2] <- 0
      plot(comp, minx[[i]], type = "l", ylim = ylim, las = 1,
           xlab = paste(names(minx)[i], "comp"), ylab = "")
      abline(h = 0, col = "darkgrey")
      comp_i <- x$subclass$comp_amount[i]
      abline(v = comp_i, col = "red", lty = 2)
      text(comp_i, ylim[2], format(comp_i, digits = 2, nsmall = 1),
           col = "red", adj = c(0.5, -0.5), xpd = NA)
    }
  }
}

# This function uses the actual underlying QQ-mapping from cellGeometry.
# NOTE:
# cellGeometry's QQ merge operates on the distribution of gene-level mean
# expression values, not on the pooled distribution of all individual
# cell × gene expression values.
# Also:
# Uses genemeans from the single-cell data. The package describes scmean() as
# calculating mean log gene expression across cell types, and the quantile_map()
# documentation explicitly describes its cellMarkers mode as mapping the
# distribution of mean log2+1 gene expression.
# So:
# quantile_map() is taking the distribution of the values in that matrix—not
# simply: rowMeans(expression_matrix) across all cells.
prep_qq_data <- function(
    ref.file, query.file,
    title = "QQ Plot: Gene-by-Celltype Mean log2+1 Expression Distributions",
    xlab  = "Reference Quantiles",
    ylab  = "Query Quantiles"
) {
  ref = readRDS(ref.file)
  query = readRDS(query.file)
  qq.data = cellGeometry::quantile_map(tcm, tme)
  probs <- seq(0, 1, length.out = nrow(qq.data$quantiles))
  
  # To calculate the summary statistics
  get_stats = function(ref, query, probs) {
    
    qq <- tibble::tibble(
      prob = probs,
      reference = ref,
      query = query
    )
    
    # Overall scaling (lambda)
    lambda_fit <- stats::lm(
      query ~ 0 + reference,
      data = qq
    )
    
    lambda <- unname(stats::coef(lambda_fit)[1])
    
    # RMSE
    rmse <- sqrt(mean((qq$query - qq$reference)^2))
    
    # Spearman correlation
    pear <- stats::cor(
      qq$reference,
      qq$query,
      method = "pearson"
    )
    
    # Kolmogorov-Smirnov statistic
    ks <- stats::ks.test(
      qq$reference,
      qq$query
    )
    
    stats <- list(
      lambda = lambda,
      rmse = rmse,
      pearson = pear,
      ks = unname(ks$statistic),
      ks_p = ks$p.value
    )
  }
  
  data.qq = data.frame(
    reference = qq.data$quantiles$qx,
    query     = qq.data$quantiles$qy,
    prob      = probs
  )
  
  stats.qq = get_stats(
    ref = qq.data$quantiles$qx,
    query     = qq.data$quantiles$qy,
    prob      = probs
  )
  
  return(
    list(
      data  = data.qq,
      stats = stats.qq,
      title = title,
      xlab  = xlab,
      ylab  = ylab
    )
  )
  
}

## ------------------------------------------------------------
## 1b. Vector variant, for a custom metric already reduced to
##     one value per cell or per gene (e.g. per-gene variance,
##     detected-gene count per cell). Same log1p / n = NULL
##     behavior, but takes plain numeric vectors since there's no
##     gene-matrix left to merge on. Returns a single
##     data/title/xlab/ylab list, not the bundled trio above.
## ------------------------------------------------------------

make_qq_data_vec <- function(x, y, n = NULL, log_transform = TRUE,
                             title = "QQ Plot: Reference vs Query",
                             xlab = "Reference quantiles",
                             ylab = "Query quantiles") {
  if (log_transform) {
    x <- log1p(x)
    y <- log1p(y)
  }
  if (is.null(n)) n <- length(x)
  probs <- seq(0, 1, length.out = n)
  list(
    data = data.frame(
      reference = as.numeric(quantile(x, probs = probs, na.rm = TRUE)),
      query     = as.numeric(quantile(y, probs = probs, na.rm = TRUE)),
      prob      = probs
    ),
    title = title, xlab = xlab, ylab = ylab
  )
}

## ------------------------------------------------------------
## 2. Plotting function
## ------------------------------------------------------------
## Takes one element of the list returned by make_qq_data() /
## make_qq_data_vec() (i.e. something with $data, $title, $xlab,
## $ylab). title/xlab/ylab can be overridden if desired.

plot_qq <- function(qq, title = qq$title, xlab = qq$xlab, ylab = qq$ylab) {
  
  lims <- range(c(qq$data$reference, qq$data$query), na.rm = TRUE)
  
  label <- sprintf(
    paste(
      "lambda = %.3f\n",
      "RMSE = %.3f\n",
      "Pearson r = %.3f\n",
      "KS = %.3f",
      sep = ""
    ),
    qq$stats$lambda,
    qq$stats$rmse,
    qq$stats$pearson,
    qq$stats$ks
  )
  
  # label <- paste0(
  #   "lambda == ", sprintf("%.3f\n", qq$stats$lambda),
  #   "\nKS~D == ", sprintf("%.3f\n", qq$stats$ks),
  #   "\nRMSE == ", sprintf("%.3f\n", qq$stats$rmse),
  #   "\nPearson~r == ", sprintf("%.3f", qq$stats$pearson)
  # )
  
  ggplot(qq$data, aes(x = reference, y = query)) +
    geom_point(aes(color = prob), alpha = 0.6, size = 1.2) +
    geom_abline(
      slope = 1,
      intercept = 0,
      color = "red",
      linetype = "dashed",
      linewidth = 0.6
    ) +
    coord_equal(xlim = lims, ylim = lims, expand = FALSE) +
    scale_color_viridis_c(name = "Quantile", option = "plasma") +
    labs(title = title, x = xlab, y = ylab) +
    theme_minimal(base_size = 13) +
    theme(plot.title = element_text(face = "bold")) +
    annotate(
      "label",
      x = Inf,
      y = -Inf,
      label = label,
      # parse = TRUE,
      hjust = 1.02,
      vjust = -0.2,
      size = 3
    )
}

plot_signature_umap <- function(signature_matrix,
                                merged_cells,
                                merged_compartment,
                                reference_compartment = "immune",
                                reference_label = "Reference",
                                merged_label = "Merged",
                                n_neighbors = 5,
                                min_dist = 0.3,
                                metric = "cosine",
                                show_clusters = TRUE,
                                dbscan_minPts = 2,
                                title = "Signature Matrix UMAP") {
  
  # Validate signature matrix
  if (is.null(colnames(signature_matrix))) {
    stop("signature_matrix must have cell type names as column names.")
  }
  
  all_cells <- colnames(signature_matrix)
  
  # if (!all(merged_cells %in% all_cells)) {
  #   stop(
  #     "The following merged_cells were not found in signature_matrix: ",
  #     paste(setdiff(merged_cells, all_cells), collapse = ", ")
  #   )
  # }
  
  # Determine reference cells automatically
  reference_cells <- setdiff(all_cells, merged_cells)
  
  # Helper function for compartment maps
  build_compartment_map <- function(cells, compartment) {
    
    if (length(compartment) == 1) {
      
      setNames(
        rep(compartment, length(cells)),
        cells
      )
      
    } else {
      
      if (is.null(names(compartment))) {
        stop(
          "Compartment assignments must be either a single string or a named character vector."
        )
      }
      
      missing <- setdiff(cells, names(compartment))
      
      # if (length(missing) > 0) {
      #   stop(
      #     "Missing compartment assignments for: ",
      #     paste(missing, collapse = ", ")
      #   )
      # }
      
      compartment[cells]
    }
  }
  
  # Build compartment maps
  reference_compartment_map <- build_compartment_map(
    reference_cells,
    reference_compartment
  )
  
  merged_compartment_map <- build_compartment_map(
    merged_cells,
    merged_compartment
  )
  
  compartment_map <- c(
    reference_compartment_map,
    merged_compartment_map
  )
  
  # Run UMAP
  
  set.seed(123)
  
  umap_input <- t(signature_matrix)
  
  umap_result <- uwot::umap(
    umap_input,
    n_neighbors = n_neighbors,
    min_dist = min_dist,
    metric = metric
  )
  
  umap_df <- as.data.frame(umap_result)
  colnames(umap_df) <- c("UMAP1", "UMAP2")
  
  # Explicitly preserve cell-type names
  umap_df$cell_type <- rownames(umap_input)
  
  # Put cell_type first
  umap_df <- umap_df %>%
    dplyr::relocate(cell_type) %>%
    dplyr::mutate(
      dataset = dplyr::if_else(
        cell_type %in% reference_cells,
        reference_label,
        merged_label
      ),
      compartment = unname(compartment_map[cell_type])
    )
  
  if (nrow(umap_df) != length(all_cells)) {
    stop(
      "UMAP returned ", nrow(umap_df),
      " observations, but signature matrix contains ",
      length(all_cells),
      " cell types."
    )
  }
  
  if (!setequal(umap_df$cell_type, all_cells)) {
    stop(
      "Cell types in UMAP do not match signature matrix."
    )
  }
  
  message(
    "Signature matrix cell types: ", length(all_cells),
    "\nUMAP observations: ", nrow(umap_df)
  )
  
  # DBSCAN clustering on UMAP coordinates
  if (show_clusters) {
    
    knn_dist <- dbscan::kNNdist(
      umap_df[, c("UMAP1", "UMAP2")],
      k = dbscan_minPts
    )
    
    eps <- stats::quantile(
      knn_dist,
      probs = 0.90,
      names = FALSE
    )
    
    db <- dbscan::dbscan(
      umap_df[, c("UMAP1", "UMAP2")],
      eps = eps,
      minPts = dbscan_minPts
    )
    
    umap_df$cluster <- factor(db$cluster)
    
  }
  
  # Plot limits
  x_range <- range(umap_df$UMAP1)
  y_range <- range(umap_df$UMAP2)
  
  x_pad <- max(diff(x_range) * 0.25, 1e-6)
  y_pad <- max(diff(y_range) * 0.25, 1e-6)
  
  # Base plot
  p <- ggplot2::ggplot(
    umap_df,
    ggplot2::aes(
      x = UMAP1,
      y = UMAP2,
      color = compartment,
      shape = dataset
    )
  )
  
  # Add DBSCAN cluster clouds
  if (show_clusters) {
    
    p <- p +
      ggforce::geom_mark_ellipse(
        data = umap_df,
        ggplot2::aes(
          x = UMAP1,
          y = UMAP2,
          group = cluster
        ),
        inherit.aes = FALSE,
        fill = "grey70",
        alpha = 0.15,
        color = NA,
        show.legend = FALSE
      )
    
  }
  
  # Add points
  p <- p +
    ggplot2::geom_point(
      size = 4
    ) +
    
    ggrepel::geom_label_repel(
      ggplot2::aes(label = cell_type),
      size = 3,
      max.overlaps = Inf,
      box.padding = 0.6,
      point.padding = 0.4,
      force = 2,
      label.size = 0,
      fill = scales::alpha("white", 0.75)
    ) +
    
    ggplot2::scale_shape_manual(
      values = stats::setNames(
        c(16, 17),
        c(reference_label, merged_label)
      )
    ) +
    
    ggplot2::coord_cartesian(
      xlim = x_range + c(-x_pad, x_pad),
      ylim = y_range + c(-y_pad, y_pad)
    ) +
    
    ggplot2::labs(
      title = title,
      x = "UMAP 1",
      y = "UMAP 2",
      color = "Compartment",
      shape = "Dataset"
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold")
    ) +
    guides(
      color = guide_legend(
        override.aes = list(
          shape = 16,
          size = 4,
          fill = NA
        )
      ),
      shape = guide_legend(
        override.aes = list(
          size = 4
        )
      )
    )
  
  # Return plot with underlying data attached
  attr(p, "umap_data") <- umap_df
  
  return(p)
}

# Marker gene pipeline for cellGeometry 'cellMarkers' objects
#
#   trim_coexp()       drop genes co-expressed in another cell type
#   marker_heatmap()   signature_heatmap() + gene counts, signature expression
#                      and the low-expression cutoff line
#   drop_low_expr()    remove cell types whose signature is weakly expressed
#   marker_pipeline()  runs: plot -> trim -> plot -> drop -> plot,
#                      optionally saving each figure to out_dir
#
# Requires cellGeometry and ComplexHeatmap.

library(cellGeometry)
library(ComplexHeatmap)


# ---- helpers ---------------------------------------------------------------

.means <- function(mk, type) {
  if (type == "subclass") mk$genemeans else mk$groupmeans
}

# Otsu's method on values in [0, 1]: the cutoff that maximises the
# between-class variance of the two resulting groups.
otsu_cut <- function(x, nbins = 100) {
  x <- x[is.finite(x)]
  if (length(x) < 2 || length(unique(x)) < 2) return(1)
  h  <- hist(x, breaks = seq(0, 1, length.out = nbins + 1), plot = FALSE)
  p  <- h$counts / sum(h$counts)
  m  <- h$mids
  w0 <- cumsum(p)
  w1 <- 1 - w0
  mu0 <- cumsum(p * m) / w0
  mu1 <- (sum(p * m) - cumsum(p * m)) / w1
  bv  <- w0 * w1 * (mu0 - mu1)^2
  h$breaks[which.max(bv) + 1]
}

#' Per-cell-type signature summary
#'
#' Number of markers and mean own expression (unfiltered mean log2(counts+1))
#' for each cell type in mk. A signature is flagged low when its mean is below
#' low_expr; by default low_expr is half the median across cell types. Cell
#' types with no markers are always flagged.
signature_summary <- function(mk, markers, type = c("subclass", "group"),
                              low_expr = NULL) {
  type <- match.arg(type)
  gm  <- .means(mk, type)
  cts <- colnames(gm)
  n_genes <- vapply(cts, function(ct) length(markers[[ct]]), integer(1))
  mean_expr <- vapply(cts, function(ct) {
    g <- intersect(markers[[ct]], rownames(gm))
    if (length(g)) mean(gm[g, ct]) else NA_real_
  }, numeric(1))
  if (is.null(low_expr)) low_expr <- 0.5 * median(mean_expr, na.rm = TRUE)
  out <- data.frame(celltype = cts, n_genes = n_genes, mean_expr = mean_expr,
                    low = is.na(mean_expr) | mean_expr < low_expr,
                    row.names = NULL)
  attr(out, "cutoff") <- low_expr
  out
}


#' Set a cellMarkers object's gene set to exactly the genes in `markers`
#'
#' updateMarkers() builds its gene set as cellGeometry's own top genes plus
#' add_gene minus remove_gene, so adding the markers and removing every other
#' gene leaves exactly the marker list. The result is what deconvolute() and
#' signature_heatmap() use. A later updateMarkers(x, bulkdata = ...) keeps this
#' selection apart from genes missing in the bulk data.
apply_marker_set <- function(mk, markers, type = c("subclass", "group")) {
  type <- match.arg(type)
  kept <- unique(unlist(markers, use.names = FALSE))
  if (type == "subclass") {
    updateMarkers(mk, add_gene = kept, verbose = FALSE,
                  remove_gene = setdiff(rownames(mk$genemeans), kept))
  } else {
    updateMarkers(mk, add_groupgene = kept, verbose = FALSE,
                  remove_groupgene = setdiff(rownames(mk$groupmeans), kept))
  }
}


# ---- 1. trim by co-expression ------------------------------------------------

#' Trim marker genes by co-expression
#'
#' Each candidate gene is assigned to the cell type with its highest unfiltered
#' mean expression and scored as coexp = next-highest / own (0 = specific,
#' 1 = equally expressed elsewhere). Genes with coexp >= threshold are dropped.
#'
#' @param pool "geneset" (genes shown by signature_heatmap()) or "expressed"
#'   (all genes with own expression > min_expr).
#' @param threshold "otsu" (data-driven) or a number between 0 and 1.
#' @returns Named list cell type -> kept genes (most specific first), with
#'   attributes "candidates" (pre-trim list), "scores" and "threshold".
trim_coexp <- function(mk,
                       type = c("subclass", "group"),
                       pool = c("geneset", "expressed"),
                       min_expr = mk$opt$expfilter,
                       threshold = "otsu",
                       nbins = 100) {
  type <- match.arg(type)
  pool <- match.arg(pool)
  if (is.null(min_expr)) min_expr <- 0
  if (!is.numeric(threshold) && !identical(threshold, "otsu")) {
    stop("threshold must be \"otsu\" or a number between 0 and 1")
  }
  
  gm <- .means(mk, type)
  if (pool == "geneset") {
    gset <- if (type == "subclass") mk$geneset else mk$group_geneset
    gm <- gm[gset, , drop = FALSE]
  }
  
  rows    <- seq_len(nrow(gm))
  own_idx <- max.col(gm, ties.method = "first")
  own     <- gm[cbind(rows, own_idx)]
  tmp     <- gm
  tmp[cbind(rows, own_idx)] <- -Inf
  oth_idx <- max.col(tmp, ties.method = "first")
  other   <- tmp[cbind(rows, oth_idx)]
  
  ok <- own > max(min_expr, 0)
  scores <- data.frame(
    gene           = rownames(gm),
    celltype       = factor(colnames(gm)[own_idx], levels = colnames(gm)),
    own            = own,
    other          = other,
    other_celltype = colnames(gm)[oth_idx],
    coexp          = pmin(pmax(other, 0) / own, 1),
    stringsAsFactors = FALSE
  )[ok, , drop = FALSE]
  
  thr <- if (is.numeric(threshold)) threshold[1] else otsu_cut(scores$coexp, nbins)
  
  scores$keep <- scores$coexp < thr
  scores <- scores[order(scores$celltype, scores$coexp, -scores$own), ]
  rownames(scores) <- NULL
  
  kept <- scores[scores$keep, ]
  out <- split(kept$gene, kept$celltype)
  attr(out, "candidates") <- split(scores$gene, scores$celltype)
  attr(out, "scores") <- scores
  attr(out, "threshold") <- thr
  out
}


# ---- 2. heatmap ----------------------------------------------------------------

#' Signature heatmap of a marker list with per-cell-type annotations
#'
#' Draws cellGeometry::signature_heatmap() for exactly the genes in `markers`,
#' with two annotation rows above the columns: number of marker genes, and
#' mean signature expression (red = below the low-expression cutoff). A dashed
#' horizontal line marks the cutoff on the expression bars.
#'
#' @param mk 'cellMarkers' object (its columns define the heatmap columns).
#' @param markers Named list cell type -> genes.
#' @param low_expr Low-expression cutoff; NULL = half the median (see
#'   signature_summary()).
#' @param title Optional title drawn above the heatmap.
#' @param out_dir Directory to save into (created if needed). NULL draws to
#'   the current device instead.
#' @param filename File name; ".pdf" or ".png" picks the format (".pdf" is
#'   added if there is no extension).
#' @param width,height Figure size in inches. NULL sizes from the number of
#'   cell types (columns) and genes (rows).
#' @param res Resolution for PNG output.
#' @param ... Passed to signature_heatmap() (not `subset` or `top_annotation`).
#' @returns Invisibly, the drawn HeatmapList with attributes "summary" and,
#'   when saved, "file".
marker_heatmap <- function(mk, markers, type = c("subclass", "group"),
                           use_filter = TRUE, low_expr = NULL,
                           title = NULL,
                           out_dir = NULL, filename = "signature_heatmap.pdf",
                           width = NULL, height = NULL, res = 300,
                           ...) {
  type <- match.arg(type)
  mk2  <- apply_marker_set(mk, markers, type)
  kept <- unique(unlist(markers, use.names = FALSE))
  
  summ   <- signature_summary(mk2, markers, type, low_expr)
  cutoff <- attr(summ, "cutoff")
  expr   <- ifelse(is.na(summ$mean_expr), 0, summ$mean_expr)
  
  ha <- HeatmapAnnotation(
    genes = anno_barplot(
      summ$n_genes, add_numbers = TRUE, height = unit(1.2, "cm"),
      gp = gpar(fill = "grey60", col = NA),
      numbers_gp = gpar(fontsize = 6)),
    expr = anno_barplot(
      expr, height = unit(1.2, "cm"),
      ylim = c(0, max(c(expr, cutoff), na.rm = TRUE) * 1.1),
      gp = gpar(fill = ifelse(summ$low, "firebrick", "grey60"), col = NA)),
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 7)
  )
  
  hm <- signature_heatmap(mk2, type = type, use_filter = use_filter,
                          top_annotation = ha, ...)
  
  # open a file device if saving
  path <- NULL
  if (!is.null(out_dir)) {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    if (!grepl("\\.(pdf|png)$", filename, ignore.case = TRUE)) {
      filename <- paste0(filename, ".pdf")
    }
    path <- file.path(out_dir, filename)
    # ~0.09 in per gene row (6 pt font), ~0.22 in per cell type column, plus
    # room for annotations, labels, title and legend
    if (is.null(width))  width  <- min(max(4 + 0.22 * nrow(summ), 6), 30)
    if (is.null(height)) height <- min(max(3.5 + 0.09 * length(kept), 5), 60)
    if (grepl("\\.png$", path, ignore.case = TRUE)) {
      png(path, width = width, height = height, units = "in", res = res)
    } else {
      pdf(path, width = width, height = height)
    }
    on.exit(dev.off(), add = TRUE)
  }
  
  ht <- draw(hm, column_title = title,
             column_title_gp = gpar(fontsize = 10, fontface = "bold"))
  
  # cutoff line across every column slice, label on the first slice
  co <- column_order(ht)
  nslice <- if (is.list(co)) length(co) else 1L
  for (s in seq_len(nslice)) {
    decorate_annotation("expr", slice = s, {
      grid.lines(x = unit(c(0, 1), "npc"), y = unit(c(cutoff, cutoff), "native"),
                 gp = gpar(col = "firebrick", lty = 2, lwd = 1))
      if (s == 1L) {
        grid.text(sprintf("low expr cutoff = %.2f", cutoff),
                  x = unit(1, "mm"), y = unit(cutoff, "native") + unit(1, "mm"),
                  just = c("left", "bottom"),
                  gp = gpar(fontsize = 6, col = "firebrick"))
      }
    })
  }
  
  if (!is.null(path)) message("Saved ", path)
  attr(ht, "summary") <- summ
  attr(ht, "file") <- path
  invisible(ht)
}


# ---- 3. drop low-expression cell types -----------------------------------------

#' Remove cell types whose marker signature is weakly expressed
#'
#' @returns List with the reduced 'cellMarkers' object (mk), the reduced marker
#'   list (markers), the dropped cell types, the summary and the cutoff used.
drop_low_expr <- function(mk, markers, type = c("subclass", "group"),
                          low_expr = NULL) {
  type <- match.arg(type)
  summ <- signature_summary(mk, markers, type, low_expr)
  to_drop <- as.character(summ$celltype[summ$low])
  
  mk2 <- mk
  if (length(to_drop)) {
    mk2 <- if (type == "subclass") {
      # updateMarkers() calls droplevels() on mk$cell_table when removing
      # subclasses, which fails if mk was built without `cellgroup`. Give this
      # local copy a placeholder table; with no groupmeans, updateMarkers()
      # sets cell_table back to NULL in its output.
      if (is.null(mk$cell_table)) {
        mk$cell_table <- factor(setNames(rep("all", ncol(mk$genemeans)),
                                         colnames(mk$genemeans)))
      }
      updateMarkers(mk, remove_subclass = to_drop, verbose = FALSE)
    } else {
      updateMarkers(mk, remove_group = to_drop, verbose = FALSE)
    }
  }
  markers2 <- markers[setdiff(names(markers), to_drop)]
  attr(markers2, "threshold") <- attr(markers, "threshold")
  
  list(mk = mk2, markers = markers2, dropped = to_drop,
       summary = summ, cutoff = attr(summ, "cutoff"))
}

single_marker_heatmap = function(
    mk,
    type = c("subclass", "group"),
    pool = c("geneset", "expressed"),
    min_expr = mk$opt$expfilter,
    threshold = "otsu",
    low_expr = NULL,
    out_dir = NULL,
    title = NULL,
    file.name = "signature_heatmap.pdf",
    prefix = "markers",
    format = c("pdf", "png"),
    width = NULL, height = NULL,
    ...
) {
  type   <- match.arg(type)
  pool   <- match.arg(pool)
  format <- match.arg(format)
  fname  <- function(step) paste0(prefix, "_", step, ".", format)
  
  trimmed   <- trim_coexp(mk, type, pool, min_expr, threshold)
  candidates  <- attr(trimmed, "candidates")
  if (is.null(low_expr)) {
    low_expr <- attr(signature_summary(mk, trimmed, type), "cutoff")
  }
  
  hm <- marker_heatmap(
    mk, 
    candidates, 
    type, 
    low_expr = low_expr,
    title = title,
    out_dir = out_dir,
    filename = fname(file.name)
  )
  
  return(
    hm
  )
  
}

# ---- pipeline --------------------------------------------------------------------

#' Run the marker pipeline
#'
#' 1. plot pre-trim  2. trim  3. plot pre-drop  4. drop  5. plot final
#'
#' The low-expression cutoff is fixed once (from the trimmed markers, unless
#' given) and the same value is drawn on all three heatmaps.
#'
#' @param out_dir Directory for the three figures. NULL draws to screen.
#' @param prefix File name prefix: <prefix>_1_pre_trim, _2_pre_drop, _3_final.
#' @param format "pdf" or "png".
#' @param width,height Size in inches of the final figure. NULL = automatic.
#'   The two intermediate figures are always sized automatically.
#' @param ... Passed to signature_heatmap() for every plot, e.g. scale = "max".
#' @returns Invisibly, a list with the final markers, the reduced cellMarkers
#'   object (mk), the deconvolution-ready object whose gene set is exactly the
#'   final markers (mk_deconv), every intermediate result and the file paths.
marker_pipeline <- function(mk,
                            type = c("subclass", "group"),
                            pool = c("geneset", "expressed"),
                            min_expr = mk$opt$expfilter,
                            threshold = "otsu",
                            low_expr = NULL,
                            out_dir = NULL,
                            prefix = "markers",
                            format = c("pdf", "png"),
                            width = NULL, height = NULL,
                            ...) {
  type   <- match.arg(type)
  pool   <- match.arg(pool)
  format <- match.arg(format)
  fname  <- function(step) paste0(prefix, "_", step, ".", format)
  
  trimmed   <- trim_coexp(mk, type, pool, min_expr, threshold)
  pre_trim  <- attr(trimmed, "candidates")
  coexp_thr <- attr(trimmed, "threshold")
  if (is.null(low_expr)) {
    low_expr <- attr(signature_summary(mk, trimmed, type), "cutoff")
  }
  
  # 1. pre-trim
  p1 <- marker_heatmap(mk, pre_trim, type, low_expr = low_expr,
                       title = sprintf("1. Before co-expression trim (%d genes)",
                                       length(unlist(pre_trim))),
                       out_dir = out_dir, filename = fname("1_pre_trim"), ...)
  
  # 2. trim (done above) / 3. pre-drop
  p2 <- marker_heatmap(mk, trimmed, type, low_expr = low_expr,
                       title = sprintf("2. After trim, coexp < %.2f (%d genes)",
                                       coexp_thr, length(unlist(trimmed))),
                       out_dir = out_dir, filename = fname("2_pre_drop"), ...)
  
  # 4. drop
  dropped <- drop_low_expr(mk, trimmed, type, low_expr)
  
  # 5. final
  p3 <- marker_heatmap(dropped$mk, dropped$markers, type, low_expr = low_expr,
                       title = sprintf("3. Final: %d cell types dropped (%d genes)",
                                       length(dropped$dropped),
                                       length(unlist(dropped$markers))),
                       out_dir = out_dir, filename = fname("3_final"),
                       width = width, height = height, ...)
  
  invisible(list(
    markers         = dropped$markers,
    mk              = dropped$mk,
    mk_deconv       = apply_marker_set(dropped$mk, dropped$markers, type),
    dropped         = dropped$dropped,
    trimmed         = trimmed,
    pre_trim        = pre_trim,
    scores          = attr(trimmed, "scores"),
    summary         = dropped$summary,
    coexp_threshold = coexp_thr,
    low_expr_cutoff = low_expr,
    files           = c(attr(p1, "file"), attr(p2, "file"), attr(p3, "file"))
  ))
}