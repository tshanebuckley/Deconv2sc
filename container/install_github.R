# install_github.R -- the GitHub-only R packages listed in r_github.tsv, at their pinned commits,
# into the active R library (the pixi `r` environment). Dependencies come from conda first;
# anything still missing comes from CRAN/Bioconductor. Fails if a package does not load.
#   pixi run -e r install-github
tsv <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "r_github.tsv")
pk <- utils::read.delim(tsv, comment.char = "#", colClasses = "character")
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 3600)
for (i in seq_len(nrow(pk))) {
  x <- pk[i, ]
  have <- tryCatch(utils::packageDescription(x$package)$RemoteSha, error = function(e) NULL)
  if (identical(have, x$commit)) next
  remotes::install_github(x$repo, ref = x$commit, subdir = if (nzchar(x$subdir)) x$subdir else NULL,
                          upgrade = "never", dependencies = TRUE, repos = BiocManager::repositories())
}
bad <- pk$package[!vapply(pk$package, requireNamespace, logical(1), quietly = TRUE)]
if (length(bad)) stop("failed to install: ", paste(bad, collapse = ", "))
cat("GitHub R packages OK:", paste(pk$package, collapse = ", "), "\n")
