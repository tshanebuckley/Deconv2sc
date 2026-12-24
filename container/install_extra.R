# install_extra.R -- R packages that conda does not carry, listed in r_extra.tsv, into the
# active R library (the pixi `r` environment). Their dependencies come from conda first;
# anything still missing comes from CRAN/Bioconductor. Fails if a package does not load.
#   pixi run -e r install-extra
tsv <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "r_extra.tsv")
pk <- utils::read.delim(tsv, comment.char = "#", colClasses = "character", na.strings = character())
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 3600)
repos <- BiocManager::repositories()
# the installed package's DESCRIPTION, or NULL if it is not installed (packageDescription()
# returns NA with a warning, not an error, for a missing package)
have <- function(p) if (nzchar(system.file(package = p))) utils::packageDescription(p) else NULL
for (i in seq_len(nrow(pk))) {
  x <- pk[i, ]; d <- have(x$package)
  if (x$source == "cran") {
    if (!is.null(d) && identical(d$Version, x$ref)) next
    remotes::install_version(x$package, version = x$ref, upgrade = "never", dependencies = TRUE, repos = repos)
  } else if (x$source == "bioc") {
    if (!is.null(d)) next
    BiocManager::install(x$package, ask = FALSE, update = FALSE)
  } else if (x$source == "github") {
    if (!is.null(d) && identical(d$RemoteSha, x$ref)) next
    remotes::install_github(x$repo, ref = x$ref, subdir = if (nzchar(x$subdir)) x$subdir else NULL,
                            upgrade = "never", dependencies = TRUE, repos = repos)
  } else stop("unknown source ", x$source, " for ", x$package)
}
bad <- pk$package[!vapply(pk$package, requireNamespace, logical(1), quietly = TRUE)]
if (length(bad)) stop("failed to install: ", paste(bad, collapse = ", "))
cat("extra R packages OK:", paste(pk$package, collapse = ", "), "\n")
