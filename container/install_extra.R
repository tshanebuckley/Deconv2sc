# install_extra.R -- R packages that conda does not carry, listed in r_extra.tsv, into the
# active R library (the pixi `r` environment). Their dependencies must already be in that
# environment (pixi.toml): nothing else is installed, and it stops at the first package
# that is missing a dependency or fails to load.
#   pixi run -e r install-extra
#   CRAN    the exact version's source tarball (current, else the CRAN archive)
#   GitHub  the commit's source archive from codeload.github.com, installed with R's own
#           installer (no GitHub API: unauthenticated API calls are rate-limited in CI)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
pk <- utils::read.delim(file.path(here, "r_extra.tsv"), comment.char = "#", colClasses = "character", na.strings = character())
options(timeout = 3600)
cran <- "https://cloud.r-project.org"
tmp <- tempfile("extra"); dir.create(tmp)
installed <- function(p) nzchar(system.file(package = p))
deps_of <- function(dir) {
  x <- read.dcf(file.path(dir, "DESCRIPTION"), fields = c("Depends", "Imports", "LinkingTo"))
  x <- trimws(sub("\\(.*", "", unlist(strsplit(paste(stats::na.omit(as.vector(x)), collapse = ","), ","))))
  setdiff(x[nzchar(x)], "R")
}
fetch <- function(url, dest) {
  ok <- tryCatch(utils::download.file(url, dest, mode = "wb", quiet = TRUE) == 0, error = function(e) FALSE, warning = function(w) FALSE)
  ok && file.exists(dest) && file.size(dest) > 0
}
for (i in seq_len(nrow(pk))) {
  x <- pk[i, ]
  if (installed(x$package)) {
    d <- utils::packageDescription(x$package)
    if ((x$source == "cran" && identical(d$Version, x$ref)) || (x$source == "github" && identical(d$RemoteSha, x$ref))) next
  }
  tgz <- file.path(tmp, paste0(x$package, ".tar.gz"))
  if (x$source == "cran") {
    f <- paste0(x$package, "_", x$ref, ".tar.gz")
    if (!fetch(paste0(cran, "/src/contrib/", f), tgz) && !fetch(paste0(cran, "/src/contrib/Archive/", x$package, "/", f), tgz)) {
      stop("could not download ", x$package, " ", x$ref, " from CRAN")
    }
  } else if (x$source == "github") {
    if (!fetch(paste0("https://codeload.github.com/", x$repo, "/tar.gz/", x$ref), tgz)) stop("could not download ", x$repo, "@", x$ref)
  } else stop("unknown source ", x$source, " for ", x$package)
  ex <- file.path(tmp, x$package); dir.create(ex); utils::untar(tgz, exdir = ex)
  top <- list.dirs(ex, recursive = FALSE)[1]
  dir <- if (nzchar(x$subdir)) file.path(top, x$subdir) else top
  miss <- deps_of(dir)[!vapply(deps_of(dir), installed, logical(1))]
  if (length(miss)) stop(x$package, " needs ", paste(miss, collapse = ", "), ": add them to the r environment in pixi.toml")
  if (x$source == "github") {   # record the commit, as remotes would
    dcf <- read.dcf(file.path(dir, "DESCRIPTION"))
    dcf <- cbind(dcf, RemoteType = "github", RemoteRepo = basename(x$repo), RemoteUsername = dirname(x$repo), RemoteSha = x$ref)
    write.dcf(dcf, file.path(dir, "DESCRIPTION"))
  }
  utils::install.packages(dir, repos = NULL, type = "source")
  if (!requireNamespace(x$package, quietly = TRUE)) stop(x$package, " did not install or does not load")
  cat("installed", x$package, x$ref, "\n")
}
cat("extra R packages OK:", paste(pk$package, collapse = ", "), "\n")
