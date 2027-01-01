# insight reads a bmm fit through the bmmfit methods of R/easystats-insight.R,
# and parameters, bayestestR and modelbased read it through insight. The
# fixture tests run on every stored fit of the model-cases registry.
# insight stops on a fit with group-level terms without reformulas, and
# marginaleffects on any brms fit without collapse. Each only suggests the
# package it needs, so a test that reaches one of them is gated on it.

fixture_fits <- function() {
  lapply(model_test_cases("fixture"), function(case) load_fixture_fit(case$file))
}

# the population-level predictors of the parameters the user wrote formulas for
user_predictors <- function(fit) {
  uf <- fit$bmm$user_formula
  pars <- names(fit$bmm$model$parameters)
  setdiff(unique(unlist(.population_vars(uf[intersect(names(uf), pars)]))), pars)
}

fit_label <- function(fit) paste(class(fit$bmm$model)[-1], collapse = "/")

technical_parameters <- function(fit) {
  setdiff(names(fit$bmm$model$fixed_parameters), names(fit$bmm$model$parameters))
}

test_that("find_formula() gives one formula per model parameter and the user's predictors", {
  skip_if_not_installed("insight")
  skip_if_not_installed("reformulas")
  for (fit in fixture_fits()) {
    f <- insight::find_formula(fit)
    label <- fit_label(fit)
    expect_s3_class(f, "insight_formula")
    expect_identical(names(f)[1], "conditional")
    expect_true(all(setdiff(names(f), "conditional") %in%
                      c(names(fit$bmm$model$parameters), paste0(names(fit$bmm$model$parameters), "_random"))),
                info = label)
    expect_setequal(insight::find_predictors(fit, flatten = TRUE) %||% character(0), user_predictors(fit))
    expect_identical(insight::is_nullmodel(fit), length(user_predictors(fit)) == 0, info = label)
    expect_setequal(insight::find_random(fit, flatten = TRUE) %||% character(0),
                    re_group_vars(fit$bmm$user_formula))
    expect_identical(insight::is_mixed_model(fit), length(re_group_vars(fit$bmm$user_formula)) > 0,
                     info = label)
  }
})

test_that("find_response() names the response columns of the data", {
  skip_if_not_installed("insight")
  expected <- list(
    "bmmfit_example1.rds" = "dev_rad",
    "bmmfit_ddm_ppcheck.rds" = c("rt", "response"),
    "bmmfit_cswald_ppcheck.rds" = c("rt", "response"),
    "bmmfit_ezdm3_ppcheck.rds" = c("mean_rt", "var_rt", "n_upper"),
    "bmmfit_ezdm4_ppcheck.rds" = c("mean_rt_upper", "mean_rt_lower", "var_rt_upper", "var_rt_lower", "n_upper"),
    "bmmfit_m3_ppcheck.rds" = c("corr", "other", "dist", "npl"),
    "bmmfit_mpt_ppcheck.rds" = c("old", "new")
  )
  for (file in names(expected)) {
    expect_identical(insight::find_response(load_fixture_fit(file)), expected[[file]], info = file)
  }
})

test_that("find_formula() names the predictors on the sdm and m3 fixtures", {
  skip_if_not_installed("insight")
  skip_if_not_installed("reformulas")
  sdm_fit <- load_fixture_fit("bmmfit_example1.rds")
  expect_identical(insight::find_predictors(sdm_fit, flatten = TRUE), "set_size")
  expect_identical(names(insight::find_formula(sdm_fit)), c("conditional", "mu", "c", "kappa"))

  m3_fit <- load_fixture_fit("bmmfit_m3_ppcheck.rds")
  expect_identical(insight::find_predictors(m3_fit, flatten = TRUE), "cond")
  expect_identical(insight::find_predictors(m3_fit, effects = "random", flatten = TRUE), "ID")
  expect_identical(names(insight::find_random(m3_fit)), c("a_random", "c_random", "d_random"))
})

test_that("find_predictors() returns the user's variables for every effects and component", {
  skip_if_not_installed("insight")
  skip_if_not_installed("reformulas")
  expected <- list(
    "bmmfit_m3_ppcheck.rds" = list(fixed = "cond", random = "ID", all = c("cond", "ID")),
    "bmmfit_mpt_ppcheck.rds" = list(fixed = NULL, random = "id", all = "id")
  )
  for (file in names(expected)) {
    fit <- load_fixture_fit(file)
    for (component in c("all", "conditional", "location", "distributional", "auxiliary")) {
      for (effects in names(expected[[file]])) {
        expect_identical(
          insight::find_predictors(fit, effects = effects, component = component, flatten = TRUE),
          expected[[file]][[effects]],
          info = paste(file, component, effects)
        )
      }
    }
  }
})

test_that("find_formula() keeps the group-level terms of a parameter apart", {
  skip_on_cran()
  skip_if_not_installed("insight")
  skip_if_not_installed("reformulas")
  case <- model_test_cases("sd_default")$sdm
  fit <- suppressWarnings(suppressMessages(
    bmm(case$formula, case$data, case$model, backend = "mock", mock_fit = 1, rename = FALSE)
  ))
  f <- insight::find_formula(fit)
  expect_identical(all.vars(f$kappa), character(0))
  expect_identical(all.vars(f$kappa_random), "ID")
  expect_true(insight::is_mixed_model(fit))
  expect_identical(insight::find_random(fit, flatten = TRUE), "ID")
})

# formulas the registry does not cover: group-level terms that brms expands
# before insight reads them, and non-linear formulas with helper parameters
formula_cases <- function() {
  data <- small_data()
  data$ssn <- as.numeric(data$set_size)
  data$x <- as.numeric(data$session)
  list(
    nested_groups = list(formula = bmf(c ~ 1 + (1 | ID/session), kappa ~ 1)),
    interaction_group = list(formula = bmf(c ~ 1 + (1 | ID:session), kappa ~ 1)),
    transformed_predictor = list(formula = bmf(c ~ 1 + log(ssn), kappa ~ 1)),
    helper_parameters = list(formula = bmf(c ~ c0 + c1 * ssn, c0 ~ 1 + (1 | ID), c1 ~ 1, kappa ~ 1)),
    helper_difference = list(formula = bmf(c ~ c0 - c1 * ssn, c0 ~ 1 + (1 | ID), c1 ~ 1, kappa ~ 1)),
    helper_of_helper = list(
      formula = bmf(c ~ c0 + c1 * ssn, c0 ~ a0 * x, a0 ~ 1 + (1 | ID), c1 ~ 1, kappa ~ 1)
    ),
    helper_function = list(
      formula = bmf(c ~ en + (st - en) * exp(-R * ssn), st ~ 1 + (1 | ID), en ~ 1, R ~ 1, kappa ~ 1)
    )
  ) |>
    lapply(function(case) c(case, list(data = data, model = sdm("dev_rad"))))
}

# fitted once and shared by the tests that read them
mock_formula_cases <- local({
  fits <- NULL
  function() {
    if (is.null(fits)) {
      fits <<- lapply(formula_cases(), function(case) suppressWarnings(suppressMessages(
        bmm(case$formula, case$data, case$model, backend = "mock", mock_fit = 1, rename = FALSE)
      )))
    }
    fits
  }
})

# the stored-frame case of every model, the default-prior case of the model
# versions that have no stored-frame case, and the formula cases
draw_free_cases <- local({
  cases <- NULL
  function() {
    if (is.null(cases)) {
      stored <- model_test_cases("stored_frame")
      defaults <- model_test_cases("sd_default")
      version <- function(case) class(case$model)[length(class(case$model))]
      cases <<- c(stored, defaults[!vapply(defaults, version, "") %in% vapply(stored, version, "")],
                  formula_cases())
    }
    cases
  }
})

for (case_name in names(draw_free_cases())) {
  test_that(paste0("the methods that need no draws read the model (", case_name, ")"), {
    skip_on_cran()
    skip_if_not_installed("insight")
    skip_if_not_installed("reformulas")
    case <- draw_free_cases()[[case_name]]
    fit <- suppressWarnings(suppressMessages(
      bmm(case$formula, case$data, case$model, backend = "mock", mock_fit = 1, rename = FALSE)
    ))
    response <- insight::find_response(fit)
    columns <- names(insight::get_data(fit))
    expect_true(length(response) > 0 && all(response %in% columns))
    # the user's response columns lead the trial rows; the cells of an
    # aggregated model such as ezdm() keep the order of the brms frame
    if (model_spec(fit)$trial_level) {
      expect_identical(utils::head(columns, length(response)), response)
    }
    expect_true(all(insight::find_predictors(fit, effects = "all", flatten = TRUE) %in% columns))
    expect_identical(length(insight::find_formula(fit)$conditional), 3L)
    expect_no_error(insight::model_info(fit))
    expect_no_error(insight::get_response(fit))
    # parameters and report read this matrix; expected are the intercept, one
    # column per numeric predictor and one per level after the first of any
    # other predictor
    predictors <- insight::get_data(fit)[insight::find_predictors(fit, flatten = TRUE)]
    expect_identical(
      dim(insight::get_modelmatrix(fit)),
      c(nrow(predictors), 1L + sum(vapply(predictors, function(v) {
        if (is.numeric(v)) 1L else nlevels(factor(v)) - 1L
      }, integer(1))))
    )
  })
}

test_that("find_random() reads nested and interaction grouping terms as brms does", {
  skip_on_cran()
  skip_if_not_installed("insight")
  skip_if_not_installed("reformulas")
  fits <- mock_formula_cases()
  expect_identical(insight::find_random(fits$nested_groups), list(c_random = c("ID", "ID:session")))
  expect_identical(insight::find_random(fits$nested_groups, split_nested = TRUE, flatten = TRUE),
                   c("ID", "session"))
  expect_identical(insight::find_random(fits$interaction_group), list(c_random = "ID:session"))
  expect_identical(names(insight::get_data(fits$nested_groups, effects = "random")), c("ID", "session"))
})

test_that("get_data() leaves out the columns brms computes from the formula", {
  skip_on_cran()
  skip_if_not_installed("insight")
  skip_if_not_installed("reformulas")
  fits <- mock_formula_cases()
  expect_identical(names(insight::get_data(fits$nested_groups)), c("dev_rad", "ID", "session"))
  expect_identical(names(insight::get_data(fits$nested_groups, effects = "fixed")), "dev_rad")
  expect_identical(names(insight::get_data(fits$interaction_group)), c("dev_rad", "ID", "session"))
  expect_identical(names(insight::get_data(fits$transformed_predictor)), c("dev_rad", "ssn"))
})

test_that("the helper parameters of a non-linear formula are parameters, not predictors", {
  skip_on_cran()
  skip_if_not_installed("insight")
  skip_if_not_installed("reformulas")
  fits <- mock_formula_cases()
  helpers <- fits$helper_parameters
  expect_identical(names(insight::find_formula(helpers)),
                   c("conditional", "mu", "c", "kappa", "c0", "c1", "c0_random"))
  expect_identical(insight::find_predictors(helpers, flatten = TRUE), "ssn")
  expect_identical(insight::find_predictors(helpers, effects = "all", flatten = TRUE), c("ssn", "ID"))
  expect_identical(insight::find_random(helpers), list(c0_random = "ID"))
  expect_true(insight::is_mixed_model(helpers))
  expect_identical(names(insight::get_data(helpers)), c("dev_rad", "ssn", "ID"))
  expect_identical(deparse1(insight::find_formula(helpers)$c), "~c0 + c1 * ssn")
  expect_identical(deparse1(insight::find_formula(helpers)$conditional), "dev_rad ~ ssn")

  difference <- fits$helper_difference
  expect_identical(deparse1(insight::find_formula(difference)$c), "~c0 - c1 * ssn")
  expect_identical(insight::find_predictors(difference, effects = "all", flatten = TRUE), c("ssn", "ID"))

  nested_helpers <- fits$helper_of_helper
  expect_identical(insight::find_predictors(nested_helpers, flatten = TRUE), c("ssn", "x"))
  expect_identical(insight::find_random(nested_helpers), list(a0_random = "ID"))
  expect_true(insight::is_mixed_model(nested_helpers))

  function_of_helpers <- fits$helper_function
  expect_identical(insight::find_predictors(function_of_helpers, effects = "all", flatten = TRUE),
                   c("ssn", "ID"))
  expect_identical(insight::find_random(function_of_helpers), list(st_random = "ID"))
})

test_that("find_response() names the count columns of sdt_cdp(), whatever their prefix", {
  skip_on_cran()
  skip_if_not_installed("insight")
  case <- model_test_cases("sd_default")$sdt_cdp
  fit <- suppressWarnings(suppressMessages(
    bmm(case$formula, case$data, case$model, backend = "mock", mock_fit = 1, rename = FALSE)
  ))
  expect_identical(insight::find_response(fit), paste0("cdp", 1:6))
})

# the multinomial models fit trial rows to a one-hot matrix; the user passed
# one rating, one rank, or a judgment and a confidence per trial
trial_level_fits <- local({
  fits <- NULL
  function() {
    if (is.null(fits)) {
      mock <- function(formula, data, model) suppressWarnings(suppressMessages(
        bmm(formula, data, model, backend = "mock", mock_fit = 1, rename = FALSE)
      ))
      data <- list(
        rating = data.frame(id = rep(1:2, each = 6), stimulus = rep(rep(0:1, each = 3), 2),
                            rating = c(1, 2, 4, 3, 4, 2, 2, 1, 1, 4, 3, 4)),
        ranking = data.frame(id = rep(1:2, each = 4), set_size = rep(c(3, 4), 4),
                             rank = c(1, 2, 3, 4, 2, 1, 1, 3)),
        cdp = data.frame(id = rep(1:2, each = 4), stimulus = rep(rep(0:1, each = 2), 2),
                         judgment = c("new", "know", "remember", "new", "new", "new", "know", "remember"),
                         confidence = c(1, 3, 4, 2, 2, 1, 4, 3))
      )
      fits <<- list(
        rating = mock(bmf(d ~ 1 + (1 | id), criterion ~ 1, spacing ~ 1), data$rating,
                      sdt_rating("rating", "stimulus", n_ratings = 4)),
        ranking = mock(bmf(d ~ 1 + (1 | id)), data$ranking, sdt_ranking("rank", m = "set_size")),
        cdp = mock(bmf(dfam ~ 1 + (1 | id), drec ~ 1, criterion ~ 1, spacing ~ 1, rcrit ~ 1), data$cdp,
                   sdt_cdp(stimulus = "stimulus", n_new = 2, n_old = 2,
                           judgment = "judgment", confidence = "confidence"))
      )
      attr(fits, "data") <- data
    }
    fits
  }
})

test_that("find_response() and get_data() give trial rows the user's response columns", {
  skip_on_cran()
  skip_if_not_installed("insight")
  skip_if_not_installed("reformulas")
  fits <- trial_level_fits()
  data <- attr(fits, "data")
  expect_identical(insight::find_response(fits$rating), "rating")
  expect_identical(insight::find_response(fits$ranking), "rank")
  expect_identical(insight::find_response(fits$cdp), c("judgment", "confidence"))
  expect_identical(names(insight::get_data(fits$rating)), c("rating", "stimulus", "id"))
  # brms drops a set-size column no formula names; it comes back from max_rank
  expect_identical(names(insight::get_data(fits$ranking)), c("rank", "id", "set_size"))
  expect_identical(names(insight::get_data(fits$cdp)), c("judgment", "confidence", "stimulus", "id"))
  expect_equal(insight::get_data(fits$rating)$rating, data$rating$rating)
  expect_equal(insight::get_data(fits$ranking)[c("rank", "set_size")], data$ranking[c("rank", "set_size")])
  expect_equal(insight::get_data(fits$cdp)[c("judgment", "confidence")], data$cdp[c("judgment", "confidence")])
  expect_identical(names(insight::get_data(fits$cdp, effects = "fixed")), c("judgment", "confidence", "stimulus"))
  expect_identical(deparse1(insight::find_formula(fits$cdp)$conditional), "judgment + confidence ~ 1")
  expect_equal(insight::get_response(fits$rating), data$rating$rating)
})

# get_predicted() passes get_data() to the model as newdata
test_that("get_data() of trial rows goes back into the model as newdata", {
  skip_on_cran()
  skip_if_not_installed("insight")
  skip_if_not_installed("reformulas")
  for (fit in trial_level_fits()) {
    newdata <- brms::standata(fit, newdata = insight::get_data(fit))
    expect_identical(unclass(newdata$Y), unclass(brms::standata(fit)$Y), info = fit_label(fit))
  }
})

test_that("model_info() describes a bmm model as nonlinear without a dispersion parameter", {
  skip_if_not_installed("insight")
  skip_if_not_installed("reformulas")
  for (fit in fixture_fits()) {
    info <- insight::model_info(fit)
    label <- fit_label(fit)
    expect_false(info$is_linear, label = label)
    expect_false(info$is_dispersion, label = label)
    expect_true(info$is_bayesian, label = label)
    expect_identical(info$is_mixed, length(re_group_vars(fit$bmm$user_formula)) > 0, info = label)
  }
})

test_that("get_parameters() returns every draw of the model parameters and no technical parameter", {
  skip_if_not_installed("insight")
  for (fit in fixture_fits()) {
    label <- fit_label(fit)
    draws <- insight::get_parameters(fit)
    expect_equal(nrow(draws), brms::ndraws(fit), info = label)
    pars <- insight::find_parameters(fit, effects = "full", flatten = TRUE)
    cleaned <- insight::clean_parameters(fit)
    # the main dpar's intercept is b_Intercept: a parameter only where the model declares mu
    expect_identical("b_Intercept" %in% pars, "mu" %in% names(fit$bmm$model$parameters), info = label)
    expect_identical("b_Intercept" %in% cleaned$Parameter, "mu" %in% names(fit$bmm$model$parameters),
                     info = label)
    for (tp in technical_parameters(fit)) {
      expect_false(any(grepl(paste0("^b_", tp, "_"), pars)), info = paste(label, tp))
    }
    expect_true(all(cleaned$Component %in% names(fit$bmm$model$parameters)), info = label)
  }
})

test_that("find_parameters() has one component per model parameter", {
  skip_if_not_installed("insight")
  for (fit in fixture_fits()) {
    expected <- intersect(names(fit$bmm$model$parameters), names(fit$formula$pforms))
    expect_identical(names(insight::find_parameters(fit, effects = "fixed")), expected,
                     info = fit_label(fit))
    expect_identical(names(insight::find_parameters(fit, effects = "fixed", component = "conditional")),
                     expected, info = fit_label(fit))
  }
  expect_identical(names(insight::find_parameters(load_fixture_fit("bmmfit_cswald_ppcheck.rds"))),
                   c("drift", "bound", "ndt", "s"))
})

test_that("find_parameters() honours effects, component, parameters and flatten", {
  skip_if_not_installed("insight")
  fit <- load_fixture_fit("bmmfit_m3_ppcheck.rds")
  all_pars <- insight::find_parameters(fit)
  expect_type(all_pars, "list")
  expect_identical(insight::find_parameters(fit, flatten = TRUE), unlist(all_pars, use.names = FALSE))
  expect_identical(names(insight::find_parameters(fit, effects = "random")),
                   c("a_random", "c_random", "d_random"))
  random <- unlist(insight::find_parameters(fit, effects = "random"), use.names = FALSE)
  expect_true(all(grepl("^(sd|r)_ID__", random)))
  expect_true(any(startsWith(random, "r_")))
  expect_false(any(startsWith(insight::find_parameters(fit, effects = "random_variance", flatten = TRUE), "r_")))
  expect_true(all(startsWith(insight::find_parameters(fit, effects = "grouplevel", flatten = TRUE), "r_")))
  expect_identical(insight::find_parameters(fit, effects = "fixed", component = "c"),
                   list(c = c("b_c_Intercept", "b_c_condoldreordered", "b_c_condoldsame")))
  expect_identical(insight::find_parameters(fit, effects = "fixed", parameters = "Intercept$", flatten = TRUE),
                   c("b_b_Intercept", "b_a_Intercept", "b_c_Intercept", "b_d_Intercept"))
  expect_null(insight::find_parameters(fit, component = "zi", flatten = TRUE))
})

test_that("get_priors() gives the prior of every coefficient, constants with their value", {
  skip_if_not_installed("insight")
  sdm_priors <- insight::get_priors(load_fixture_fit("bmmfit_example1.rds"))
  expect_identical(sdm_priors, data.frame(
    Parameter = c("b_Intercept", paste0("b_c_set_size", 1:4), "b_kappa_Intercept"),
    Distribution = c("constant", rep("student_t", 5)),
    Location = c(0, rep(2, 4), 1.75),
    Scale = c(NA, rep(0.75, 5)),
    df = c(NA, rep(5, 5))
  ))

  m3_priors <- insight::get_priors(load_fixture_fit("bmmfit_m3_ppcheck.rds"))
  prior_of <- function(variable) {
    as.list(m3_priors[m3_priors$Parameter == variable, c("Distribution", "Location", "Scale")])
  }
  expect_identical(prior_of("b_a_Intercept"), list(Distribution = "normal", Location = 1, Scale = 1))
  expect_identical(prior_of("b_a_condoldsame"), list(Distribution = "normal", Location = 0, Scale = 0.5))
  expect_identical(prior_of("b_b_Intercept"), list(Distribution = "constant", Location = 0.1, Scale = NA_real_))
  expect_identical(prior_of("sd_ID__d_Intercept")$Distribution, "exponential")
})

test_that("get_priors() reads the main parameter of mixture2p, with the prefix a brms mixture gives it", {
  skip_on_cran()
  skip_if_not_installed("insight")
  case <- model_test_cases("stored_frame")$mixture2p
  fit <- suppressWarnings(suppressMessages(
    bmm(case$formula, case$data, case$model, backend = "mock", mock_fit = 1, rename = FALSE)
  ))
  # brms names the coefficients of a brms mixture's first component, mu1, with
  # the prefix and those of a custom family's mu without it; any other main
  # parameter is a change this test has to learn about
  main <- names(brms::brmsterms(fit$formula)$dpars)[1]
  intercept <- switch(main, mu1 = "b_mu1_Intercept", mu = "b_Intercept", stop("main parameter ", main))
  technical <- switch(main, mu1 = c("b_mu2_Intercept", "b_kappa2_Intercept", "Intercept_mu1"), mu = character(0))
  # the draws a sampled mixture2p fit of this formula has
  local_mocked_bindings(
    variables = function(x, ...) {
      c(intercept, technical, "b_kappa_Intercept", "b_thetat_Intercept", "lprior", "lp__")
    },
    .package = "brms"
  )
  expect_identical(insight::get_priors(fit), data.frame(
    Parameter = c(intercept, "b_kappa_Intercept", "b_thetat_Intercept"),
    Distribution = c("constant", "normal", "logistic"),
    Location = c(0, 2, 0),
    Scale = c(NA, 1, 1),
    df = NA_real_
  ))
})

test_that("a coefficient of mu whose predictor starts with another parameter's name belongs to mu", {
  skip_on_cran()
  skip_if_not_installed("insight")
  data <- small_data()[1:200, ]
  data$c_load <- as.numeric(data$set_size)
  prior <- brms::set_prior("normal(0, 0.3)", class = "b") +
    brms::set_prior("normal(0, 2)", class = "b", dpar = "c")
  fit <- suppressWarnings(suppressMessages(
    bmm(bmf(mu ~ 1 + c_load, c ~ 1 + c_load, kappa ~ 1), data, sdm("dev_rad"),
        prior = prior, backend = "mock", mock_fit = 1, rename = FALSE)
  ))
  # brms names mu's slope b_c_load and c's slope b_c_c_load
  local_mocked_bindings(
    variables = function(x, ...) {
      c("b_Intercept", "b_c_load", "b_c_Intercept", "b_c_c_load", "b_kappa_Intercept", "lprior", "lp__")
    },
    .package = "brms"
  )
  expect_identical(insight::find_parameters(fit), list(
    mu = c("b_Intercept", "b_c_load"),
    c = c("b_c_Intercept", "b_c_c_load"),
    kappa = "b_kappa_Intercept"
  ))
  priors <- insight::get_priors(fit)
  slopes <- priors[match(c("b_c_load", "b_c_c_load"), priors$Parameter), ]
  expect_identical(slopes$Scale, c(0.3, 2))
})

test_that("get_priors() leaves a prior argument written as arithmetic unread", {
  skip_on_cran()
  skip_if_not_installed("insight")
  # Stan divides integers as integers, so 1/2 is 0 there: a value read in R
  # would differ from the one the model used
  fit <- suppressWarnings(suppressMessages(
    bmm(bmf(c ~ 1, kappa ~ 1), small_data(), sdm("dev_rad"),
        prior = brms::set_prior("normal(1/2, 2)", class = "Intercept", dpar = "c"),
        backend = "mock", mock_fit = 1, rename = FALSE)
  ))
  local_mocked_bindings(
    variables = function(x, ...) c("b_c_Intercept", "b_kappa_Intercept", "lprior", "lp__"),
    .package = "brms"
  )
  priors <- insight::get_priors(fit)
  expect_identical(as.list(priors[priors$Parameter == "b_c_Intercept", c("Distribution", "Location", "Scale")]),
                   list(Distribution = "normal", Location = NA_real_, Scale = 2))
})

test_that("get_priors() gives the eta of an lkj prior as its location", {
  skip_on_cran()
  skip_if_not_installed("insight")
  fit <- suppressWarnings(suppressMessages(
    bmm(bmf(kappa ~ 1 + (1 | p | ID), c ~ 1 + (1 | p | ID)), small_data(), sdm("dev_rad"),
        prior = brms::set_prior("lkj(4)", class = "cor", group = "ID"),
        backend = "mock", mock_fit = 1, rename = FALSE)
  ))
  local_mocked_bindings(
    variables = function(x, ...) {
      c("b_c_Intercept", "b_kappa_Intercept", "sd_ID__c_Intercept", "sd_ID__kappa_Intercept",
        "cor_ID__c_Intercept__kappa_Intercept", "lprior", "lp__")
    },
    .package = "brms"
  )
  priors <- insight::get_priors(fit)
  expect_identical(
    as.list(priors[priors$Parameter == "cor_ID__c_Intercept__kappa_Intercept", c("Distribution", "Location", "Scale")]),
    list(Distribution = "lkj", Location = 4, Scale = NA_real_)
  )
})

test_that("get_data() returns the data the user passed, response categories as columns", {
  skip_if_not_installed("insight")
  skip_if_not_installed("reformulas")
  for (fit in fixture_fits()) {
    label <- fit_label(fit)
    data <- insight::get_data(fit)
    expect_identical(nrow(data), nrow(fit$data), info = label)
    expect_true(all(insight::find_response(fit) %in% names(data)), info = label)
    expect_true(all(insight::find_predictors(fit, effects = "all", flatten = TRUE) %in% names(data)),
                info = label)
  }

  expect_identical(names(insight::get_data(load_fixture_fit("bmmfit_example1.rds"))), c("dev_rad", "set_size"))
  expect_identical(names(insight::get_data(load_fixture_fit("bmmfit_mpt_ppcheck.rds"))), c("old", "new", "id"))
  m3_fit <- load_fixture_fit("bmmfit_m3_ppcheck.rds")
  data <- insight::get_data(m3_fit)
  expect_identical(names(data), c("corr", "other", "dist", "npl", "n_corr", "n_other", "n_dist", "n_npl",
                                  "cond", "ID"))
  counts <- data[c("corr", "other", "dist", "npl")]
  expect_equal(unname(as.matrix(counts[1:3, ])), rbind(c(78, 11, 8, 3), c(73, 23, 0, 4), c(95, 4, 0, 1)))
  expect_equal(colSums(counts), c(corr = 1755, other = 905, dist = 230, npl = 110))
  expect_identical(names(insight::get_data(m3_fit, effects = "random")), "ID")
  expect_false("ID" %in% names(insight::get_data(m3_fit, effects = "fixed")))
  expect_identical(names(insight::get_response(m3_fit)), c("corr", "other", "dist", "npl"))
})

test_that("link_function() and link_inverse() use the first parameter's link of every model", {
  skip_if_not_installed("insight")
  # the inverse at 0.3 of every link bmm supports, written out: a model with
  # a new link adds it here, a new model with a known link adds nothing
  expected <- c(
    identity = 0.3, log = 1.349858807576003, softplus = 0.854355244468527,
    log1p = 0.349858807576003, logm1 = 2.349858807576003, inverse = 3.333333333333333,
    sqrt = 0.09, logit = 0.574442516811659, probit = 0.617911422188953,
    tan_half = 0.582913588955734, loglog = 0.259276865990828, cloglog = 0.740723134009172
  )
  cases <- model_test_cases("links")
  expect_gt(length(cases), 0)
  for (case in cases) {
    fit <- structure(list(bmm = list(model = case$model)), class = c("bmmfit", "brmsfit"))
    link <- case$model$links[[1]]
    label <- paste(class(case$model)[length(class(case$model))], link)
    expect_equal(insight::link_inverse(fit)(0.3), unname(expected[link]), tolerance = 1e-12, info = label)
    expect_equal(insight::link_function(fit)(unname(expected[link])), 0.3, tolerance = 1e-12, info = label)
  }
  fit <- structure(list(bmm = list(model = sdm("dev_rad"))), class = c("bmmfit", "brmsfit"))
  expect_identical(insight::link_inverse(fit)(0.3), 2 * atan(0.3))
})

test_that("parameters and bayestestR summarise every model parameter on its own", {
  # about 5 s: model_parameters() and describe_posterior() summarise every
  # draw of each of the seven fixtures, the end-user path this file is for
  skip_if_not_installed("insight")
  skip_if_not_installed("parameters")
  skip_if_not_installed("bayestestR")
  skip_if_not_installed("reformulas")
  for (fit in fixture_fits()) {
    label <- fit_label(fit)
    mp <- suppressWarnings(suppressMessages(parameters::model_parameters(fit)))
    expect_identical(unique(mp$Component),
                     intersect(names(fit$bmm$model$parameters), names(fit$formula$pforms)),
                     info = label)
    dp <- suppressWarnings(suppressMessages(bayestestR::describe_posterior(fit)))
    draws <- insight::get_parameters(fit)
    varying <- names(draws)[vapply(draws, function(d) stats::sd(d) > 0, logical(1))]
    expect_true(all(varying %in% dp$Parameter), info = label)
  }
})

test_that("every model parameter is a distributional parameter, an empty selection is NULL", {
  skip_if_not_installed("insight")
  skip_if_not_installed("parameters")
  skip_if_not_installed("bayestestR")
  fit <- load_fixture_fit("bmmfit_example1.rds")
  expected <- c("b_Intercept", paste0("b_c_set_size", 1:4), "b_kappa_Intercept")
  for (component in c("distributional", "auxiliary")) {
    expect_identical(insight::find_parameters(fit, component = component, flatten = TRUE), expected,
                     info = component)
  }
  mp <- suppressWarnings(suppressMessages(parameters::model_parameters(fit, component = "distributional")))
  expect_identical(mp$Parameter, expected)
  dp <- suppressWarnings(suppressMessages(bayestestR::describe_posterior(fit, component = "distributional")))
  expect_identical(dp$Parameter, expected)
  expect_null(insight::find_parameters(fit, component = "zi"))
  expect_null(insight::find_parameters(fit, effects = "random"))
  expect_null(insight::find_predictors(fit, effects = "random"))
})

test_that("estimate_means() returns a model parameter on its native scale", {
  skip_if_not_installed("insight")
  skip_if_not_installed("modelbased")
  skip_if_not_installed("collapse")
  fit <- load_fixture_fit("bmmfit_example1.rds")
  means <- suppressWarnings(suppressMessages(
    modelbased::estimate_means(fit, by = "set_size", predict = "c")
  ))
  expect_identical(as.character(means$set_size), c("1", "2", "3", "4"))
  expect_identical(fit$bmm$model$links$c, "log")
  draws <- as.data.frame(fit, variable = paste0("b_c_set_size", 1:4))
  expect_equal(means$Median, unname(vapply(draws, function(d) stats::median(exp(d)), numeric(1))),
               tolerance = 1e-6)
})
