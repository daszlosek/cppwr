# One-time build/install for the cppwr package.
# Run this from the package root directory.

# 1. Generate the Rcpp glue (src/RcppExports.cpp and R/RcppExports.R) from the
#    // [[Rcpp::export]] attributes in src/cppwr.cpp. REQUIRED before install.
Rcpp::compileAttributes()

# 2. (Optional) regenerate man/*.Rd and NAMESPACE from the roxygen comments.
#    Skip if you don't have roxygen2; a hand-written NAMESPACE is already present.
if (requireNamespace("roxygen2", quietly = TRUE)) {
  roxygen2::roxygenise()
}

# 3. Build the package (this also builds the vignette), then install it.
#    Needs a C++ compiler, plus the Rcpp and BH packages.
#    install.packages(c("Rcpp","BH"))  # if not already installed
#    The vignette needs pandoc, which comes with RStudio. Without it, or without
#    the packages the vignette uses, the vignette is skipped.
#    R CMD build leaves out the unoptimized objects made by roxygenise(), so the
#    installed package is compiled with full optimization.
has_vignette_tools <- all(vapply(c("knitr", "rmarkdown", "dplyr", "ggplot2", "scales", "pwr"),
                                 requireNamespace, logical(1), quietly = TRUE)) &&
  rmarkdown::pandoc_available("2.0")
pkg <- normalizePath(".", winslash = "/")
build_dir <- tempfile("build")
dir.create(build_dir)
old_dir <- setwd(build_dir)
status <- tools::Rcmd(c("build", if (!has_vignette_tools) "--no-build-vignettes", shQuote(pkg)))
setwd(old_dir)
if (status != 0) stop("R CMD build failed")
# roxygenise() leaves cppwr loaded, and R will not install over a loaded package
if ("cppwr" %in% loadedNamespaces()) unloadNamespace("cppwr")
install.packages(list.files(build_dir, "^cppwr_.*\\.tar\\.gz$", full.names = TRUE),
                 repos = NULL, type = "source")

# 4. Quick smoke test
library(cppwr)
print(cppwr_t_test(d = 0.5, power = 0.8, type = "two.sample"))
