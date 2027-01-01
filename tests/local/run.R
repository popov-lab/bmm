# Runs the local tests (ADR 0004) from the package root:
#   Rscript tests/local/run.R
# Parallel workers are off: the package sets Config/testthat/parallel for
# tests/testthat, and the sampling tests here are better off one at a time.
# testthat ends a run after 10 failures; a stanli release that breaks the
# models would reach that and keep the files after it from running.
Sys.setenv(NOT_CRAN = "true", TESTTHAT_PARALLEL = "false", TESTTHAT_MAX_FAILS = "Inf")
devtools::load_all(quiet = TRUE)
testthat::test_dir("tests/local", stop_on_failure = TRUE)
