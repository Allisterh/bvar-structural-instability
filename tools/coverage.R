# Line coverage of the modules that run.R loads, measured over tests/. Run from the repository root:
#   Rscript tools/coverage.R
# Writes the rounded percentage to coverage-pct.txt.
source("src/bootstrap.R")
source("config/default.R")
src <- file.path("src", paste0(c("data", "breaks", "models", "scoring", "evaluate"), ".R"))
src <- normalizePath(src)
tests <- normalizePath(list.files("tests", "^test.*[.]R$", full.names = TRUE))
# The tests use paths relative to tests/, as under testthat::test_dir().
old <- setwd("tests")
cov <- covr::file_coverage(src, tests, parent_env = globalenv())
setwd(old)
pct <- covr::percent_coverage(cov)
cat(sprintf("Coverage: %.1f%%\n", pct))
writeLines(as.character(round(pct)), "coverage-pct.txt")
