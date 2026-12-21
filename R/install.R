#!/usr/bin/env Rscript
# Optional install from CRAN into .r-library in this directory.
# Existing R libraries are left unchanged.
lib <- ".r-library"
if (!dir.exists(lib)) dir.create(lib)
lib <- normalizePath(lib)
.libPaths(c(lib, .libPaths()))
required <- c("Rcpp", "lars")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  install.packages(missing, lib = lib, repos = "https://cloud.r-project.org")
}
for (pkg in required) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Installation failed for ", pkg)
  message(pkg, " ", packageVersion(pkg))
}
