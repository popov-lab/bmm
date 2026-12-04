# The stanvars a user gives bmm() are kept by every refit built on update():
# update() itself, add_chains(), and the folds of brms::kfold() and brms::reloo()
# (#693). Mock fits throughout; each fit costs a mock bmm() or update() call, so
# the file skips on CRAN like the update() tests it sits beside (ADR 0004, R10)

# a mock fit cannot be reused, so update() takes the recompile path, and brms
# then reads the sampler settings of the fit it updates
stub_stanfit <- function() {
  methods::new("stanfit", sim = list(
    iter = 10L, warmup = 5L, chains = 1L, thin = 1L,
    samples = list(structure(list(), args = list(control = list())))
  ))
}

user_stanvars <- function() {
  brms::stanvar(scode = "real one() { return 1; }", block = "functions") +
    brms::stanvar(x = 2.5, name = "my_scale")
}

stanvars_fit <- function(stanvars = user_stanvars()) {
  withr::local_seed(693)
  suppressMessages(bmm(bmf(c ~ 1, kappa ~ 1), data.frame(y = rsdm(60, kappa = 5)), sdm("y"),
    stanvars = stanvars, backend = "mock", mock_fit = stub_stanfit(), rename = FALSE
  ))
}

stub_update <- function(fit, ...) {
  suppressMessages(update(fit, ...,
    backend = "mock", mock_fit = stub_stanfit(), rename = FALSE, recompile = TRUE
  ))
}

definitions_of_one <- function(fit) {
  lengths(regmatches(brms::stancode(fit), gregexpr("real one()", brms::stancode(fit), fixed = TRUE)))
}

test_that("bmm() stores the stanvars the user gave it, and none when given none (#693)", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  expect_identical(stanvars_fit()$bmm$user_stanvars, user_stanvars())
  expect_null(stanvars_fit(stanvars = NULL)$bmm$user_stanvars)
})

test_that("update() keeps the user's stanvars, on new data and in a chained update (#693)", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  fit <- stanvars_fit()
  withr::local_seed(694)
  new_fit <- stub_update(fit, newdata = data.frame(y = rsdm(80, kappa = 8)))
  expect_equal(definitions_of_one(new_fit), 1)
  # a data stanvar keeps the value it was given for the old data
  expect_equal(brms::standata(new_fit)$my_scale, 2.5)
  expect_equal(brms::standata(new_fit)$N, 80)

  chained <- stub_update(new_fit)
  expect_equal(definitions_of_one(chained), 1)
  expect_equal(brms::standata(chained)$my_scale, 2.5)
  expect_identical(chained$bmm$user_stanvars, user_stanvars())
})

test_that("stanvars given to update() replace the user's stored ones (#693)", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  fit <- stanvars_fit()

  again <- stub_update(fit, stanvars = user_stanvars())
  expect_equal(definitions_of_one(again), 1)
  expect_identical(again$bmm$user_stanvars, user_stanvars())

  other <- brms::stanvar(x = 7, name = "other_value")
  replaced <- stub_update(stub_update(fit, stanvars = other))
  expect_equal(definitions_of_one(replaced), 0)
  expect_false("my_scale" %in% names(brms::standata(replaced)))
  expect_equal(brms::standata(replaced)$other_value, 7)

  dropped <- stub_update(stub_update(fit, stanvars = NULL))
  expect_equal(definitions_of_one(dropped), 0)
  expect_false("my_scale" %in% names(brms::standata(dropped)))
  expect_true("sdm_run_count" %in% names(brms::standata(dropped)))
})

test_that("the refit of a kfold() or reloo() fold keeps the user's stanvars and the fit's program (#693)", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  fit <- stanvars_fit()
  # the arguments brms::kfold() and brms::reloo() hand update(): a slice of the
  # model frame, data2 and refresh, but neither stanvars nor recompile
  fold <- stub_update(fit, newdata = fit$data[-(1:6), , drop = FALSE], data2 = fit$data2, refresh = 0)
  expect_equal(brms::standata(fold)$my_scale, 2.5)
  # brms recompiles a fold whenever its Stan code differs from the fit's
  without_header <- function(code) sub("^[^\n]*\n", "", code)
  expect_identical(without_header(brms::stancode(fold)), without_header(brms::stancode(fit)))
})

test_that("add_chains() samples the new chains with the user's stanvars (#693)", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  # a sampled fixture provides chains that brms::combine_models() can join
  sampled <- load_fixture_fit("bmmfit_example1.rds")$fit
  withr::local_seed(693)
  data <- data.frame(y = rsdm(200, kappa = 5), set_size = factor(rep(1:4, 50)))
  fit <- suppressMessages(bmm(bmf(c ~ 0 + set_size, kappa ~ 1), data, sdm("y"),
    stanvars = user_stanvars(), backend = "mock", mock_fit = sampled, rename = FALSE
  ))
  fit$backend <- "rstan"
  generic_update <- stats::update
  local_mocked_bindings(
    update = function(object, ...) {
      seed <- list(...)$seed
      new <- suppressMessages(generic_update(object, ...,
        backend = "mock", mock_fit = sampled, rename = FALSE, recompile = TRUE
      ))
      new$fit@stan_args <- lapply(new$fit@stan_args, function(args) {
        args$seed <- seed
        args
      })
      new
    },
    .package = "stats"
  )

  # before #693 the refit lost the user's stanvars, and add_chains() stopped
  # because the new chains came from another Stan program
  expect_equal(brms::nchains(add_chains(fit, seed = 99)), 2)
})

test_that("a fit saved before bmm stored the user's stanvars refits without them until given (#693)", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  old <- stanvars_fit()
  old$bmm$user_stanvars <- NULL

  expect_equal(definitions_of_one(stub_update(old)), 0)
  expect_false("my_scale" %in% names(brms::standata(stub_update(old))))

  given_once <- stub_update(stub_update(old, stanvars = user_stanvars()))
  expect_equal(definitions_of_one(given_once), 1)
  expect_equal(brms::standata(given_once)$my_scale, 2.5)
})
