# bmm() and update() on the experimental stanli backend. tests/testthat mocks
# brms::brm(), because stanli is not a dependency of bmm; here the sampler says
# which settings it ran with. stanli promises no identical draws across its
# versions, so nothing compares draws or estimates

# the registry's mixture2p case, with data simulated from it
stanli_case <- function() {
  registry <- new.env(parent = environment(bmm))
  for (helper in c("helper-model-data.R", "helper-model-mixture2p.R")) {
    sys.source(file.path("..", "testthat", helper), envir = registry)
  }
  case <- registry$model_cases_mixture2p()$simulate$mixture2p
  case$data <- withr::with_seed(1, simulate_data(case$model, case$pars, case$design, formula = case$formula))
  case
}

fit_stanli <- function(case, ...) {
  SM(bmm(
    case$formula, case$data, case$model,
    backend = "stanli", chains = 1, iter = 400, warmup = 200, seed = 1, refresh = 0, ...
  ))
}

sampled_control <- function(fit) attr(fit$fit@sim$samples[[1]], "args")$control

test_that("a stanli fit starts from bmm's step size and update() keeps its control", {
  skip_if_not_installed("stanli")
  skip_if_not_installed("brms", "2.24.0")
  case <- stanli_case()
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
  case <- stanli_case()
  for (control in list(list(step_size = 0.05), list(stepsize = 0.05))) {
    expect_no_warning(fit <- fit_stanli(case, control = control), message = "ignored by backend")
    expect_equal(sampled_control(fit)$stepsize, 0.05)
  }
})
