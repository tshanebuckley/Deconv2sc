#!/usr/bin/env Rscript
# brca14.R -- breast cancer (Wu et al. 2021, GSE176078): GEO downloads -> processed inputs
#   Rscript brca14.R --data-dir crc/data/brca14
# Downloads expected in --data-dir:
#   GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz            counts (mtx, genes, barcodes) + metadata.csv
#   GSE176078_Wu_etal_2021_bulkRNAseq_raw_counts.txt.gz    genes x 24 tumours (a tar.gz despite the name)
# Writes
#   brca_seurat.rds        the authors' counts and annotation as published (no extra
#                          filtering or clustering); patient = orig.ident
#   brca_bulk_counts.tsv   the bulk table, genes in C-locale order
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_common.R"))

sc_dir <- file.path(untar_once(file.path(DATA_DIR, "GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz"), file.path(DATA_DIR, "sc-raw")),
                    "Wu_etal_2021_BRCA_scRNASeq")
m <- Seurat::ReadMtx(mtx = file.path(sc_dir, "count_matrix_sparse.mtx"), cells = file.path(sc_dir, "count_matrix_barcodes.tsv"),
                     features = file.path(sc_dir, "count_matrix_genes.tsv"), feature.column = 1)
md <- read.csv(file.path(sc_dir, "metadata.csv"), row.names = 1, check.names = FALSE)
if (!setequal(rownames(md), colnames(m))) stop("brca14: metadata.csv and the count matrix name different cells")
md <- md[colnames(m), , drop = FALSE]
md$patient <- md$orig.ident
o <- CreateSeuratObject(m, meta.data = md, project = "brca")
o$orig.ident <- md$orig.ident; o$nCount_RNA <- md$nCount_RNA; o$nFeature_RNA <- md$nFeature_RNA   # as published
say("brca14: ", ncol(o), " cells, ", nrow(o), " genes, ", length(unique(o$patient)), " tumours")
saveRDS(o, file.path(DATA_DIR, "brca_seurat.rds"))
say("wrote ", file.path(DATA_DIR, "brca_seurat.rds"))

# despite its name the bulk download is a gzipped tar archive holding one table
bulk_dir <- untar_once(file.path(DATA_DIR, "GSE176078_Wu_etal_2021_bulkRNAseq_raw_counts.txt.gz"), file.path(DATA_DIR, "bulk-raw"))
bulk <- readr::read_tsv(file.path(bulk_dir, "GSE176078_Wu_etal_2021_bulkRNAseq_raw_counts.txt"), show_col_types = FALSE)
write_bulk(bulk, names(bulk)[1], file.path(DATA_DIR, "brca_bulk_counts.tsv"))
