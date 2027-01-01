# Fits on the experimental stanli backend: bmm() and update() on one model, then
# every `simulate` case of the model-cases registry (tests/testthat/
# helper-model-cases.R). tests/testthat mocks brms::brm(), because stanli is not
# a dependency of bmm; here the sampler says which settings it ran with. stanli
# promises no identical draws across its versions, so nothing compares draws or
# estimates

# all helpers, not only the providers, which call builders of other helper files
registry <- new.env(parent = environment(bmm))
for (helper in list.files(file.path("..", "testthat"), "^helper-.*\\.R$", full.names = TRUE)) {
  sys.source(helper, envir = registry)
}
simulate_cases <- registry$model_test_cases("simulate")

# a registry case with data simulated from it
stanli_case <- function(name) {
  case <- simulate_cases[[name]]
  case$data <- withr::with_seed(1, simulate_data(case$model, case$pars, case$design, formula = case$formula))
  case
}

fit_stanli <- function(case, iter = 400, warmup = 200, ...) {
  SM(bmm(
    case$formula, case$data, case$model,
    backend = "stanli", chains = 1, iter = iter, warmup = warmup, seed = 1, refresh = 0, ...
  ))
}

sampled_control <- function(fit) attr(fit$fit@sim$samples[[1]], "args")$control

test_that("a stanli fit starts from bmm's step size and update() keeps its control", {
  skip_if_not_installed("stanli")
  skip_if_not_installed("brms", "2.24.0")
  case <- stanli_case("mixture2p")
  expect_no_warning(fit <- fit_stanli(case), message = "ignored by backend")

  expect_equal(fit$backend, "stanli")
  expect_equal(sampled_control(fit)$stepsize, 0.01)

  expect_no_warning(
    up <- SM(update(fit, iter = 800, warmup = 200, refresh = 0)),
    message = "ignored by backend"
  )
  expect_s3_class(up, "bmmfit")
  expect_equal(brms::ndraws(up), 600)
  expect_equal(sampled_control(up), sampled_control(fit))
  expect_true(all(is.finite(brms::fixef(up))))
})

test_that("a step size of the user reaches stanli under either spelling", {
  skip_if_not_installed("stanli")
  skip_if_not_installed("brms", "2.24.0")
  case <- stanli_case("mixture2p")
  for (control in list(list(step_size = 0.05), list(stepsize = 0.05))) {
    expect_no_warning(fit <- fit_stanli(case, control = control), message = "ignored by backend")
    expect_equal(sampled_control(fit)$stepsize, 0.05)
  }
})

# bmm() stops for this version on stanli; the last test of this file fails when
# it no longer does, and the version then belongs in the loop
# (https://github.com/seantalts/stanli/issues/1010)
refused <- vapply(simulate_cases, function(case) inherits(case$model, "cswald_simple"), logical(1))

# One test per case, so that a model that fails leaves the others to run. The
# density of the sdt_cdp cases is inexact far in the tail, on cmdstanr too
# (#779), which does not keep them from sampling. The loop took 429 s with
# stanli 0.46.0 on an M-series Mac: 400 s for the nine variable-precision cases,
# 234 s of them for mixture3p_slot_averaging_vp
for (name in names(simulate_cases)[!refused]) {
  test_that(paste("stanli samples the simulate case", name), {
    skip_if_not_installed("stanli")
    skip_if_not_installed("brms", "2.24.0")
    withr::local_seed(20270101)
    case <- stanli_case(name)
    # divergent transitions are no failure at 150 warmup iterations
    SW(expect_no_warning(fit <- fit_stanli(case, iter = 300, warmup = 150), message = "control"))

    draws <- as.matrix(fit)
    expect_equal(nrow(draws), 150)
    expect_true(all(is.finite(draws)))
    # lp__, because the coefficient of a fixed parameter is constant in any fit
    expect_gt(length(unique(draws[, "lp__"])), 1)

    # the coefficients a mock fit of the case has in its design matrices
    design <- brms::standata(registry$stored_frame_fit(case))
    design <- design[grepl("^X(_|$)", names(design))]
    coefs <- unlist(lapply(names(design), function(x) {
      if (ncol(design[[x]])) paste0(sub("^X", "b", x), "_", colnames(design[[x]]))
    }))
    expect_setequal(grep("^b_", colnames(draws), value = TRUE), coefs)
  })
}

test_that("the simple cswald is refused on stanli", {
  skip_if_not_installed("stanli")
  skip_if_not_installed("brms", "2.24.0")
  for (name in names(simulate_cases)[refused]) {
    expect_error(fit_stanli(stanli_case(name)), "cannot be fitted with the stanli backend")
  }
})
