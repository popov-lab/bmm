# Tier gates (ADR 0004). A new test that compiles a Stan program (a parity or
# gradient check, the bmm_setup() smoke test) opens with
# skip_unless_stan_tests(). The Windows and macOS pull-request jobs
# set BMM_TEST_STAN=false and ship no CmdStan; the Ubuntu jobs and every push
# run them. A new test that needs a stored fit loads it through
# load_fixture_fit(); one that needs only the assets folder opens with
# skip_unless_fixtures(). Tests that sample live in tests/local and need no
# gate here. The CRAN tier (ADR 0004, R10): the three cross-model contract
# files open with a file-level skip_on_cran(), and a test that takes more than
# 0.4 s in CRAN mode on a developer machine (about 2 s on CRAN's Windows
# machine) opens with skip_on_cran(); CRAN runs the rest, which the
# cran-budget script keeps under its cap.
skip_unless_stan_tests <- function() {
  skip_if(
    identical(Sys.getenv("BMM_TEST_STAN"), "false"),
    "Stan compile tests are off on this job (BMM_TEST_STAN=false)"
  )
  skip_if_not_installed("cmdstanr")
  skip_if(
    is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)),
    "CmdStan is not installed"
  )
}

# cmdstanr 1.0 removed cmdstan_model(compile = FALSE); check_syntax_stan_file()
# exists from the development version 0.9.0.9006 on, the version brms checks.
# stanc only, no C++ build; the calling test opens with skip_unless_stan_tests()
stan_syntax_ok <- function(code) {
  file <- cmdstanr::write_stan_file(code)
  if (utils::packageVersion("cmdstanr") >= "0.9.0.9006") {
    return(cmdstanr::check_syntax_stan_file(file, quiet = TRUE))
  }
  cmdstanr::cmdstan_model(file, compile = FALSE)$check_syntax(quiet = TRUE)
}

skip_unless_fixtures <- function() {
  skip_if_not(
    dir.exists(test_path("assets")),
    "fixtures are not in the built package (tests/testthat/assets is build-ignored)"
  )
}
