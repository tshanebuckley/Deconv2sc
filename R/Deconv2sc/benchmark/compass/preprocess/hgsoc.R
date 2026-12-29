#!/usr/bin/env Rscript
# hgsoc.R -- ovarian cancer (GSE217517): GEO download -> processed inputs
#   Rscript hgsoc.R --data-dir crc/data/hgsoc
# Download expected in --data-dir:
#   GSE217517_RAW.tar   per tumour: single-cell (barcodes, features, matrix) and three
#                       bulk STAR gene-count files; also two pooled single-cell runs (not used)
# Writes
#   raw/                    the unpacked archive (datasets/hgsoc.yml reads the bulk STAR files here)
#   hgsoc_sc_clustered.rds  per tumour, genes seen in >= min_cells cells; cells with
#                           >= min_features genes and < max_mt % mitochondrial counts;
#                           one clustering (seurat_clusters), which datasets/hgsoc.yml
#                           maps to cell types
# Settings (flags; defaults = the thesis values):
#   --min-cells 3  --min-features 200  --max-mt 20  --npcs 30  --dims 25  --resolution 0.3  --seed 42
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_common.R"))
min_cells <- num("min-cells", 3); min_features <- num("min-features", 200); max_mt <- num("max-mt", 20)
npcs <- num("npcs", 30); dims <- num("dims", 25); res <- num("resolution", 0.3)

raw <- untar_once(file.path(DATA_DIR, "GSE217517_RAW.tar"), file.path(DATA_DIR, "raw"))
mtx <- sort(list.files(raw, pattern = "_single_cell_matrix_[0-9]+\\.mtx\\.gz$", full.names = TRUE))
mtx <- mtx[!grepl("pooled", basename(mtx))]
ids <- sub("^.*_single_cell_matrix_([0-9]+)\\.mtx\\.gz$", "\\1", basename(mtx))
say("hgsoc: ", length(mtx), " tumours: ", paste(ids, collapse = ", "))
objs <- lapply(seq_along(mtx), function(i) read_sample(
  mtx[i], sub("_matrix_", "_barcodes_", sub("\\.mtx\\.gz$", ".tsv.gz", mtx[i])), sub("_matrix_", "_features_", sub("\\.mtx\\.gz$", ".tsv.gz", mtx[i])),
  ids[i], min_cells = min_cells))
o <- merge_samples(objs); rm(objs); invisible(gc())
o$tumour <- as.character(o$orig.ident)
o$percent.mt <- PercentageFeatureSet(o, pattern = "^MT-")
n0 <- ncol(o)
o <- subset(o, subset = nFeature_RNA >= min_features & percent.mt < max_mt)
say("hgsoc: kept ", ncol(o), " of ", n0, " cells, ", nrow(o), " genes")
o <- cluster_cells(o, dims = dims, resolutions = res, npcs = npcs)
say("hgsoc: ", length(unique(o$seurat_clusters)), " clusters")
saveRDS(o, file.path(DATA_DIR, "hgsoc_sc_clustered.rds"))
say("wrote ", file.path(DATA_DIR, "hgsoc_sc_clustered.rds"))
