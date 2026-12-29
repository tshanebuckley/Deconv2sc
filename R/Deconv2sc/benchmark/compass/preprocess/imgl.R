#!/usr/bin/env Rscript
# imgl.R -- iPSC-derived microglia (iMGL): GEO downloads -> processed inputs
#   Rscript imgl.R --data-dir crc/data/imgl
# Downloads expected in --data-dir (GEO "RAW.tar" of each series):
#   GSE226077_RAW.tar  single-cell, 25 samples x (barcodes, features, matrix)
#   GSE226076_RAW.tar  bulk TPM, 35 samples, one two-column table (Gene, TPM) each
# Writes
#   imgl_seurat.rds    cells with >= min_features genes and < max_mt % mitochondrial
#                      counts; condition = sample without its replicate; clusterings at
#                      three resolutions as depth1 / depth2 / depth3 ("d1_<cluster>" ...)
#   imgl_bulk_tpm.tsv  genes x samples TPM (genes missing from a sample = 0)
# Settings (flags; defaults = the thesis values):
#   --min-features 500  --max-mt 15  --npcs 30  --dims 20  --resolutions 0.2,0.4,0.8  --seed 42
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_common.R"))
min_features <- num("min-features", 500); max_mt <- num("max-mt", 15)
npcs <- num("npcs", 30); dims <- num("dims", 20)
res <- as.numeric(strsplit(arg("resolutions", "0.2,0.4,0.8"), ",")[[1]])
if (length(res) != 3) stop("--resolutions needs three values (depth1, depth2, depth3)")

# ---- single cell ----------------------------------------------------------
sc_dir <- untar_once(file.path(DATA_DIR, "GSE226077_RAW.tar"), file.path(DATA_DIR, "sc-raw"))
mtx <- sort(list.files(sc_dir, pattern = "_matrix\\.mtx\\.gz$", full.names = TRUE))
samples <- sub("^GSM[0-9]+_SC_iMGL_(.*)_matrix\\.mtx\\.gz$", "\\1", basename(mtx))
say("imgl: ", length(mtx), " single-cell samples")
objs <- lapply(seq_along(mtx), function(i) read_sample(
  mtx[i], sub("_matrix\\.mtx\\.gz$", "_barcodes.tsv.gz", mtx[i]), sub("_matrix\\.mtx\\.gz$", "_features.tsv.gz", mtx[i]), samples[i]))
o <- merge_samples(objs); rm(objs); invisible(gc())
o$sample <- as.character(o$orig.ident)
o$condition <- sub("_rep[0-9]+$", "", o$sample)
o$percent.mt <- PercentageFeatureSet(o, pattern = "^MT-")
n0 <- ncol(o)
o <- subset(o, subset = nFeature_RNA >= min_features & percent.mt < max_mt)
say("imgl: kept ", ncol(o), " of ", n0, " cells (>= ", min_features, " genes, < ", max_mt, "% mitochondrial)")
o <- cluster_cells(o, dims = dims, resolutions = res, npcs = npcs, umap = TRUE)
for (k in 1:3) o[[paste0("depth", k)]] <- paste0("d", k, "_", as.character(o[[paste0("RNA_snn_res.", res[k])]][, 1]))
say("imgl: clusters per depth: ", paste(vapply(1:3, function(k) length(unique(o[[paste0("depth", k)]][, 1])), 1L), collapse = ", "))
saveRDS(o, file.path(DATA_DIR, "imgl_seurat.rds"))
say("wrote ", file.path(DATA_DIR, "imgl_seurat.rds"))

# ---- bulk -----------------------------------------------------------------
bulk_dir <- untar_once(file.path(DATA_DIR, "GSE226076_RAW.tar"), file.path(DATA_DIR, "bulk-raw"))
f <- sort(list.files(bulk_dir, pattern = "_TPM\\.tsv\\.gz$", full.names = TRUE))
nm <- sub("^GSM[0-9]+_Bulk_iMGL_(.*)_TPM\\.tsv\\.gz$", "\\1", basename(f))
tabs <- Map(function(x, n) setNames(readr::read_tsv(x, show_col_types = FALSE), c("gene", n)), f, nm)
bulk <- Reduce(function(a, b) full_join(a, b, by = "gene"), tabs) |> mutate(across(-gene, ~ tidyr::replace_na(.x, 0)))
write_bulk(bulk, "gene", file.path(DATA_DIR, "imgl_bulk_tpm.tsv"))
