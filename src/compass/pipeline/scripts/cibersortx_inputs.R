#!/usr/bin/env Rscript
# cibersortx_inputs.R -- CIBERSORTx input files for a heldout_deconv test, outside the study run
#   Rscript cibersortx_inputs.R --params params.json --bundle bundle --out dir
# Run by `compass study cibersortx-inputs`. For every unit x level x reference it writes the
# single-cell reference sample file, drawn with the same seed as every other method
# (reference_cells), and for every target its mixture file:
#   <out>/<unit>/<level>/<reference>/reference.txt          genes x cells, column names = states
#   <out>/<unit>/<level>/<reference>/<target>/mixture.txt   genes x samples
# plus run_cibersortx.sh and README.md. Running CIBERSORTx writes CIBERSORTx_Results.txt
# (or CIBERSORTx_Adjusted.txt with S-mode) into each <target>/ folder, which is the layout
# the dataset YAML's external.cibersortx points to.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source(c("40_study_io.R", "41_study_methods.R"))

p <- PARAMS; tp <- p$test$params; out <- getarg("--out")
min_frac <- as.numeric(tp$cibersortx_min_detect %||% 0.01)   # keep genes detected in >= 1% of reference cells
b <- bundle_read(getarg("--bundle")); meta <- b$meta
targets <- setdiff(unlist(tp$targets %||% c(names(b$bulk), "pseudobulk")), character(0))

write_mat <- function(m, path, header) {
  d <- data.frame(GeneSymbol = rownames(m), as.matrix(m), check.names = FALSE)
  names(d) <- c("GeneSymbol", header)
  data.table::fwrite(d, path, sep = "\t", quote = FALSE)
}
cpm <- function(m) { m <- as(m, "CsparseMatrix"); m %*% Matrix::Diagonal(x = 1e6 / pmax(Matrix::colSums(m), 1)) }

n <- 0
for (u in b$units) for (lv in unlist(tp$levels)) for (rf in unlist(tp$references)) {
  rc <- reference_cells(meta, lv, u, rf, tp$min_cells, tp$max_per_state, tp$seed)
  if (length(unique(rc$state)) < 2) next
  d <- file.path(out, u, lv, rf); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  X <- b$X[, rc$cell]
  keep <- Matrix::rowSums(X > 0) >= max(1, ceiling(min_frac * ncol(X)))
  R <- cpm(X)[keep, , drop = FALSE]; rownames(R) <- rownames(X)[keep]
  write_mat(round(R, 3), file.path(d, "reference.txt"), rc$state)
  for (tg in targets) {
    if (tg == "pseudobulk") {
      uc <- meta$cell[meta$unit == u & !is.na(meta[[lv]])]
      M <- matrix(Matrix::rowSums(b$X[, uc, drop = FALSE]), dimnames = list(rownames(b$X), "pseudobulk"))
    } else {
      s <- b$bulk_samples$sample[b$bulk_samples$unit == u & b$bulk_samples$kind == tg]
      if (!length(s)) next
      M <- as.matrix(b$bulk[[tg]][, s, drop = FALSE])
    }
    dir.create(file.path(d, tg), showWarnings = FALSE)
    write_mat(M, file.path(d, tg, "mixture.txt"), colnames(M))
    n <- n + 1
  }
  say("cibersortx: ", u, " ", lv, " ", rf, ": ", ncol(R), " cells, ", nrow(R), " genes, ", length(unique(rc$state)), " states")
}

sh <- c(
  "#!/bin/bash",
  "# Run CIBERSORTx fractions on every folder that holds a mixture.txt.",
  "#   bash run_cibersortx.sh <username> <token-file> [docker|apptainer]",
  "# <token-file>: a file holding only your CIBERSORTx token (https://cibersortx.stanford.edu, 'Download').",
  "# S-mode batch correction is on, as CIBERSORTx recommends for a single-cell reference against bulk.",
  "set -euo pipefail",
  "user=\"$1\"; token=\"$(cat \"$2\")\"; engine=\"${3:-apptainer}\"",
  "root=\"$(cd \"$(dirname \"$0\")\" && pwd)\"",
  "find \"$root\" -name mixture.txt | sort | while read -r mix; do",
  "  t=\"$(dirname \"$mix\")\"; r=\"$(dirname \"$t\")\"",
  "  [ -s \"$t/CIBERSORTx_Results.txt\" ] || [ -s \"$t/CIBERSORTx_Adjusted.txt\" ] && continue",
  "  args=(--username \"$user\" --token \"$token\" --single_cell TRUE --refsample reference.txt",
  "        --mixture \"$(basename \"$t\")/mixture.txt\" --rmbatchSmode TRUE --perm 0 --QN FALSE)",
  "  if [ \"$engine\" = docker ]; then",
  "    docker run --rm -v \"$r\":/src/data -v \"$t\":/src/outdir cibersortx/fractions \"${args[@]}\"",
  "  else",
  "    apptainer exec --bind \"$r\":/src/data --bind \"$t\":/src/outdir docker://cibersortx/fractions \\",
  "      bash -c 'cd /src && exec /src/CIBERSORTxFractions \"$@\"' _ \"${args[@]}\"",
  "  fi",
  "done")
writeLines(sh, file.path(out, "run_cibersortx.sh")); Sys.chmod(file.path(out, "run_cibersortx.sh"), "755")
writeLines(c(
  "# CIBERSORTx inputs",
  "",
  sprintf("Test `%s`, dataset `%s`: %d mixture files.", p$test$id, p$test$dataset, n),
  "",
  "Reference cells are the ones every other method in the study uses (same seed, at most",
  sprintf("%s per state, states under %s cells dropped), as CPM; genes detected in under %s%% of",
          tp$max_per_state, tp$min_cells, 100 * min_frac),
  "reference cells are left out. Mixtures are the bulk values as the dataset gives them.",
  "",
  "1. Get a token at https://cibersortx.stanford.edu (Menu > Download) and save it alone in a file.",
  "2. On a compute node: `bash run_cibersortx.sh <username> <token-file> apptainer` (or `docker`).",
  "   It skips folders that already hold results, so it can be rerun after a time-out.",
  "3. Put this folder's absolute path (or its path relative to the dataset YAML) under",
  "   `external.cibersortx:` in the dataset YAML, add `cibersortx` to the test's methods,",
  "   and rerun the test: the run only reads `<unit>/<level>/<reference>/<target>/CIBERSORTx_*.txt`."),
  file.path(out, "README.md"))
say("cibersortx: wrote ", n, " mixture files under ", out)
