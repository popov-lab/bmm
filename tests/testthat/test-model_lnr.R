# =============================================================================
# Tests for lnr model (model-specific tests)
# Distribution function tests are in test-distributions.R
# =============================================================================

# -----------------------------------------------------------------------------
# Model construction tests
# -----------------------------------------------------------------------------

test_that("lnr() creates simple model with correct structure", {
  model <- lnr(rt = "rt", response = "response", n_choices = 2)

  expect_s3_class(model, "bmmodel")
  expect_s3_class(model, "lnr")
  expect_s3_class(model, "lnr_simple")
  expect_equal(model$resp_vars$rt, "rt")
  expect_equal(model$resp_vars$response, "response")
  expect_equal(model$other_vars$n_choices, 2L)
  expect_equal(model$version, "simple")
})

test_that("lnr simple version has correct parameters", {
  model <- lnr(rt = "rt", response = "response", n_choices = 4)

  expect_true(all(c("correct", "error", "ndt", "s") %in%
                    names(model$parameters)))
  expect_equal(model$other_vars$n_choices, 4L)
})

test_that("lnr accepts custom links", {
  model <- lnr(rt = "rt", response = "response", n_choices = 2,
               links = list(correct = "log"))
  expect_equal(model$links$correct, "log")
  expect_equal(model$links$error, "identity")
})

test_that("lnr refuses a link target it does not have", {
  expect_error(
    lnr(rt = "rt", response = "response", n_choices = 2,
        links = list(typo = "log")),
    "Unrecognized link target"
  )
  # the custom version's accumulators are named by the formula, so no link
  # target can be refused at construction
  model <- lnr(rt = "rt", response = "resp", version = "custom",
               links = list(target = "log"))
  expect_equal(model$links$target, "log")
})

test_that("prior_info() does not report the technical mu of the lnr family", {
  skip_on_cran()

  dat <- rlnr(n = 100, m = c(-1, 0), s = c(1, 1), ndt = 0.2)
  fit <- bmm(
    bmf(correct ~ 1, error ~ 1, ndt ~ 1, s ~ 1), dat,
    lnr(rt = "rt", response = "response", n_choices = 2),
    backend = "mock", mock_fit = 1, rename = FALSE
  )

  out <- prior_info(fit)
  expect_false("mu" %in% out$parameter)
  expect_true(all(c("correct", "error", "ndt") %in% out$parameter))
})

test_that("lnr errors on invalid n_choices", {
  expect_error(lnr(rt = "rt", response = "response", n_choices = 1))
  expect_error(lnr(rt = "rt", response = "response", n_choices = 2.5))
})

test_that("lnr errors on missing required arguments", {
  expect_error(lnr(response = "response", n_choices = 2))
  expect_error(lnr(rt = "rt", n_choices = 2))
})

test_that("lnr() creates custom model with correct structure", {
  model <- lnr(rt = "rt", response = "resp", version = "custom")

  expect_s3_class(model, "lnr_custom")
  expect_equal(model$version, "custom")
  expect_null(model$other_vars$n_choices)
})

test_that("lnr custom accepts accumulators", {
  model <- lnr(rt = "rt", response = "resp", version = "custom",
               accumulators = c(target = 1, lure = 3))
  expect_equal(model$other_vars$accumulators, c(target = 1, lure = 3))
})

test_that("lnr errors on version-specific alternative arguments", {
  expect_error(
    lnr(rt = "rt", response = "response", n_choices = 2,
        accumulators = c(correct = 1, error = 1)),
    "only supported for version 'custom'"
  )
  expect_error(
    lnr(rt = "rt", response = "resp", version = "custom", n_choices = 2),
    "only supported for version 'simple'"
  )
})

# -----------------------------------------------------------------------------
# Data validation tests (check_data — simple version)
# -----------------------------------------------------------------------------

test_that("check_data.lnr errors when required variables missing", {
  model <- lnr(rt = "rt", response = "response", n_choices = 2)

  expect_error(
    check_data(model, data.frame(x = 1), bmf(correct ~ 1)),
    "RT variable 'rt' is not present"
  )

  expect_error(
    check_data(model, data.frame(rt = 1), bmf(correct ~ 1)),
    "response variable 'response' is not present"
  )
})

test_that("check_data.lnr errors when RT contains NA", {
  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  dat <- data.frame(rt = c(0.5, NA, 0.8), response = c(1, 1, 2))

  expect_error(
    check_data(model, dat, bmf(correct ~ 1)),
    "RT variable 'rt' contains.*NA"
  )
})

test_that("check_data.lnr errors when response contains NA", {
  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  dat <- data.frame(rt = c(0.5, 0.6, 0.8), response = c(1, NA, 2))

  expect_error(
    check_data(model, dat, bmf(correct ~ 1)),
    "response variable 'response' contains.*NA"
  )
})

test_that("check_data.lnr errors when RT contains negative values", {
  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  dat <- data.frame(rt = c(-0.5, 0.6, 0.8), response = c(1, 1, 2))

  expect_error(
    check_data(model, dat, bmf(correct ~ 1)),
    "reaction times are zero or negative"
  )
})

test_that("check_data.lnr rejects a response time of exactly zero", {
  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  dat <- data.frame(rt = c(0, 0.6, 0.8), response = c(1, 1, 2))

  expect_error(
    check_data(model, dat, bmf(correct ~ 1)),
    "reaction times are zero or negative"
  )
})

test_that("check_data.lnr_simple names a non-numeric response label", {
  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  dat <- data.frame(
    rt = c(0.5, 0.6, 0.8),
    response = factor(c("correct", "error", "correct"))
  )

  expect_error(
    check_data(model, dat, bmf(correct ~ 1)),
    "non-numeric label\\(s\\) 'correct', 'error'"
  )
})

test_that("check_data.lnr_simple warns about a response option nobody chose", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "response", n_choices = 3)
  dat <- data.frame(rt = runif(20, 0.4, 1.5), response = rep(c(1L, 2L), 10))

  expect_warning(
    check_data(model, dat, bmf(correct ~ 1)),
    "Response option.*never occur"
  )
})

test_that("check_data.lnr warns when RT > 10 seconds", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  dat <- data.frame(
    rt = c(runif(99, 0.4, 1.5), 15),
    response = rep(c(1L, 2L), 50)
  )

  expect_warning(
    check_data(model, dat, bmf(correct ~ 1)),
    "larger than 10 seconds"
  )
})

test_that("check_data.lnr warns when RT < 0.1 seconds", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  dat <- data.frame(
    rt = c(0.05, runif(99, 0.4, 1.5)),
    response = rep(c(1L, 2L), 50)
  )

  expect_warning(
    check_data(model, dat, bmf(correct ~ 1)),
    "smaller than 0.100 seconds"
  )
})

test_that("check_data.lnr_simple errors on response out of range", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "response", n_choices = 2)

  dat <- data.frame(
    rt = runif(10, 0.4, 1.5), response = c(rep(1, 5), rep(3, 5))
  )
  expect_error(check_data(model, dat, bmf(correct ~ 1)), "integers in 1:2")

  dat <- data.frame(
    rt = runif(10, 0.4, 1.5), response = c(rep(0, 5), rep(1, 5))
  )
  expect_error(check_data(model, dat, bmf(correct ~ 1)), "integers in 1:2")
})

test_that("check_data.lnr_simple creates category mapping columns", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "response", n_choices = 4)
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = sample(1:4, 100, replace = TRUE)
  )

  result <- check_data(model, dat, bmf(correct ~ 1))
  expect_true(".lnr_cat" %in% names(result))
  expect_true(".lnr_n1" %in% names(result))
  expect_true(".lnr_n2" %in% names(result))
  expect_true(all(result$.lnr_n1 == 1L))
  expect_true(all(result$.lnr_n2 == 3L))
  expect_true(all(result$.lnr_cat[result$response == 1] == 1L))
  expect_true(all(result$.lnr_cat[result$response > 1] == 2L))
})

test_that("check_data.lnr_simple handles factor responses", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "response", n_choices = 3)
  dat <- data.frame(
    rt = runif(90, 0.4, 1.5),
    response = factor(rep(c("1", "2", "3"), 30))
  )

  result <- check_data(model, dat, bmf(correct ~ 1))
  expect_true(is.integer(result$response))
})

# the declaration lets standata() route user-layout newdata through check_data()
# and keeps the coding columns out of pp_check(group = ) (#550, #552)
test_that("built_data_columns() declares the coding columns of both lnr versions", {
  expect_setequal(
    built_data_columns(lnr(rt = "rt", response = "response", n_choices = 4)),
    c(".lnr_cat", ".lnr_n1", ".lnr_n2")
  )
  custom <- check_model(
    lnr(rt = "rt", response = "label", version = "custom"),
    formula = bmf(correct ~ 1, similar ~ 1, other ~ 1)
  )
  expect_setequal(
    built_data_columns(custom),
    c(".lnr_cat", ".lnr_n1", ".lnr_n2", ".lnr_n3")
  )
})

test_that("check_data.lnr returns a data.frame", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5), response = rep(c(1, 2), 50)
  )

  result <- check_data(model, dat, bmf(correct ~ 1))
  expect_s3_class(result, "data.frame")
})

# -----------------------------------------------------------------------------
# Data validation tests (check_data — custom version)
# -----------------------------------------------------------------------------

test_that("check_data.lnr_custom maps character responses to integers", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "resp", version = "custom")
  model$other_vars$resp_cats <- c("target", "lure")
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    resp = rep(c("target", "lure"), 50)
  )

  result <- check_data(model, dat, bmf(target ~ 1, lure ~ 1, ndt ~ 1))
  expect_true(all(result$.lnr_cat[result$resp == "target"] == 1L))
  expect_true(all(result$.lnr_cat[result$resp == "lure"] == 2L))
  expect_true(all(result$.lnr_n1 == 1L))
  expect_true(all(result$.lnr_n2 == 1L))
})

test_that("check_data.lnr_custom handles accumulators (integer)", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "resp", version = "custom",
               accumulators = c(correct = 1, other = 3, npl = 5))
  model$other_vars$resp_cats <- c("correct", "other", "npl")
  dat <- data.frame(
    rt = runif(90, 0.4, 1.5),
    resp = rep(c("correct", "other", "npl"), 30)
  )

  result <- check_data(model, dat, bmf(
    correct ~ 1, other ~ 1, npl ~ 1, ndt ~ 1
  ))
  expect_true(all(result$.lnr_n1 == 1L))
  expect_true(all(result$.lnr_n2 == 3L))
  expect_true(all(result$.lnr_n3 == 5L))
})

test_that("check_data.lnr_custom handles accumulators (column names)", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "resp", version = "custom",
               accumulators = c(target = "n_tgt", lure = "n_lure"))
  model$other_vars$resp_cats <- c("target", "lure")
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    resp = rep(c("target", "lure"), 50),
    n_tgt = 1L,
    n_lure = rep(c(3L, 5L), 50)
  )

  result <- check_data(model, dat, bmf(target ~ 1, lure ~ 1, ndt ~ 1))
  expect_true(all(result$.lnr_n1 == 1L))
  expect_equal(result$.lnr_n2, dat$n_lure)
})

test_that("check_data.lnr_custom requires exact accumulators names", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "resp", version = "custom",
               accumulators = c(target = 1, extra = 3))
  model$other_vars$resp_cats <- c("target", "lure")
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    resp = rep(c("target", "lure"), 50)
  )

  expect_error(
    check_data(model, dat, bmf(target ~ 1, lure ~ 1, ndt ~ 1)),
    "exactly the formula categories"
  )
})

test_that("check_data.lnr_custom errors on invalid accumulators counts", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "resp", version = "custom",
               accumulators = c(target = 1, lure = 0))
  model$other_vars$resp_cats <- c("target", "lure")
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    resp = rep(c("target", "lure"), 50)
  )

  expect_error(
    check_data(model, dat, bmf(target ~ 1, lure ~ 1, ndt ~ 1)),
    "a positive integer for each formula category"
  )

  model$other_vars$accumulators <- c(target = 1, lure = Inf)
  expect_error(
    check_data(model, dat, bmf(target ~ 1, lure ~ 1, ndt ~ 1)),
    "a positive integer for each formula category"
  )
})

test_that("check_data.lnr_custom validates accumulators columns", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "resp", version = "custom",
               accumulators = c(target = "n_tgt", lure = "n_lure"))
  model$other_vars$resp_cats <- c("target", "lure")
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    resp = rep(c("target", "lure"), 50),
    n_tgt = 1L,
    n_lure = c(rep(3L, 99), NA_integer_)
  )

  expect_error(
    check_data(model, dat, bmf(target ~ 1, lure ~ 1, ndt ~ 1)),
    "contains NA or non-finite values"
  )

  dat$n_lure <- c(rep(3, 99), 2.5)
  expect_error(
    check_data(model, dat, bmf(target ~ 1, lure ~ 1, ndt ~ 1)),
    "integers >= 0"
  )

  # a category may sit out a trial it does not win, but not one it wins
  dat$n_lure <- rep(c(0L, 3L), 50)
  expect_s3_class(check_data(model, dat, bmf(target ~ 1, lure ~ 1, ndt ~ 1)), "data.frame")
  dat$n_lure <- rep(c(3L, 0L), 50)
  expect_error(
    check_data(model, dat, bmf(target ~ 1, lure ~ 1, ndt ~ 1)),
    "Category 'lure' wins on trials"
  )
})

test_that("check_data.lnr_custom errors on unsupported accumulators types", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "resp", version = "custom",
               accumulators = list(target = 1, lure = 3))
  model$other_vars$resp_cats <- c("target", "lure")
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    resp = rep(c("target", "lure"), 50)
  )

  expect_error(
    check_data(model, dat, bmf(target ~ 1, lure ~ 1, ndt ~ 1)),
    "must be NULL, a named numeric vector"
  )
})

test_that("check_data.lnr_custom errors on mismatched response levels", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "resp", version = "custom")
  model$other_vars$resp_cats <- c("target", "lure")
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    resp = rep(c("target", "unknown"), 50)
  )

  expect_error(
    check_data(model, dat, bmf(target ~ 1, lure ~ 1, ndt ~ 1)),
    "not specified in the formula"
  )
})

test_that("check_data.lnr_custom errors on non-character responses", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "resp", version = "custom")
  model$other_vars$resp_cats <- c("target", "lure")
  dat <- data.frame(rt = runif(10, 0.4, 1.5), resp = rep(c(1, 2), 5))

  expect_error(
    check_data(model, dat, bmf(target ~ 1, lure ~ 1, ndt ~ 1)),
    "character labels"
  )
})

test_that("check_data.lnr_custom errors on reserved internal response levels", {
  withr::local_seed(445)
  model <- lnr(rt = "rt", response = "resp", version = "custom")
  model$other_vars$resp_cats <- c("target", "lure")
  dat <- data.frame(
    rt = runif(10, 0.4, 1.5),
    resp = rep(c("target", "ndt"), 5)
  )

  expect_error(
    check_data(model, dat, bmf(target ~ 1, lure ~ 1, ndt ~ 1)),
    "reserved internal parameter names"
  )
})

# -----------------------------------------------------------------------------
# check_model tests (custom version)
# -----------------------------------------------------------------------------

test_that("check_model.lnr_custom discovers category params from formula", {
  model <- lnr(rt = "rt", response = "resp", version = "custom")
  formula <- bmf(old ~ 1, new ~ 1, ndt ~ 1)

  updated <- check_model(model, formula = formula)
  expect_true("old" %in% names(updated$parameters))
  expect_true("new" %in% names(updated$parameters))
  expect_equal(updated$other_vars$resp_cats, c("old", "new"))
  expect_equal(updated$links$old, "identity")
  expect_equal(updated$links$new, "identity")
})

test_that("check_model.lnr_custom errors on Stan reserved words", {
  model <- lnr(rt = "rt", response = "resp", version = "custom")
  formula <- bmf(target ~ 1, ndt ~ 1)

  # "target" is a Stan reserved word
  expect_error(
    check_model(model, formula = formula),
    "Stan reserved words"
  )
})

test_that("check_model.lnr_custom errors on reserved internal parameter names", {
  model <- lnr(rt = "rt", response = "resp", version = "custom")
  formula <- bmf(mu ~ 1, ndt ~ 1)

  expect_error(
    check_model(model, formula = formula),
    "reserved internal parameter names"
  )
})

test_that("check_model.lnr_custom errors on category names ending in numbers", {
  model <- lnr(rt = "rt", response = "resp", version = "custom")
  formula <- bmf(correct ~ 1, error1 ~ 1, ndt ~ 1)

  expect_error(
    check_model(model, formula = formula),
    "cannot end in a number"
  )
})

test_that("check_model.lnr_custom errors on category names containing underscores", {
  model <- lnr(rt = "rt", response = "resp", version = "custom")
  formula <- bmf(correct ~ 1, error_a ~ 1, ndt ~ 1)

  expect_error(
    check_model(model, formula = formula),
    "cannot contain underscores"
  )
})

# -----------------------------------------------------------------------------
# Formula conversion tests
# -----------------------------------------------------------------------------

test_that("bmf2bf.lnr_simple creates correct brms formula", {
  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  formula <- bmf(correct ~ 1, error ~ 1, ndt ~ 1)

  bf <- bmf2bf(model, formula)

  expect_s3_class(bf, "brmsformula")
  expect_true(grepl("vint", deparse(bf$formula)))
})

test_that("bmf2bf.lnr_custom creates correct brms formula", {
  model <- lnr(rt = "rt", response = "resp", version = "custom")
  model$other_vars$resp_cats <- c("fast", "slow", "guess")
  formula <- bmf(fast ~ 1, slow ~ 1, guess ~ 1, ndt ~ 1)

  bf <- bmf2bf(model, formula)
  bf_str <- deparse(bf$formula)

  expect_s3_class(bf, "brmsformula")
  expect_true(grepl("vint", bf_str))
  expect_true(grepl(".lnr_cat", bf_str))
  expect_true(grepl(".lnr_n1", bf_str))
  expect_true(grepl(".lnr_n3", bf_str))
})

# -----------------------------------------------------------------------------
# Stan code generation tests
# -----------------------------------------------------------------------------

test_that(".lnr_stan_code generates valid Stan for 2 categories", {
  code <- bmm:::.lnr_stan_code("lnr_simple", c("correct", "error"))

  expect_true(grepl("lnr_simple_lpdf", code))
  expect_true(grepl("vector correct", code))
  expect_true(grepl("vector error", code))
  expect_true(grepl("array\\[\\] int n1", code))
  expect_true(grepl("array\\[\\] int n2", code))
  # single-pass race combination shared with lba/rdm
  expect_true(grepl("log\\(lnr_cnt\\[lnr_win\\]\\)", code))
  expect_true(grepl("lnr_reps", code))
})

test_that(".lnr_stan_code generates valid Stan for 4 categories", {
  cats <- c("target", "similar", "other", "guess")
  code <- bmm:::.lnr_stan_code("lnr_custom", cats)

  expect_true(grepl("lnr_custom_lpdf", code))
  for (cat in cats) expect_true(grepl(paste0("vector ", cat), code))
  expect_true(grepl("array\\[\\] int n4", code))
  expect_true(grepl("array\\[4\\] real lnr_m;", code))
  expect_true(grepl("array\\[4\\] int lnr_cnt;", code))
})

test_that("LNR generated Stan code uses vectorized custom likelihoods", {
  # unseeded, 20 draws sometimes held no error and check_data() warned
  withr::local_seed(352)
  dat <- rlnr(n = 20, m = c(-1, 0), s = c(1, 1), ndt = 0.2)
  simple_model <- lnr(rt = "rt", response = "response", n_choices = 2)
  simple_formula <- bmf(correct ~ 1, error ~ 1, ndt ~ 1)
  simple_code <- stancode(simple_formula, data = dat, model = simple_model,
                          backend = "cmdstanr")

  expect_true(grepl(
    "target \\+= lnr_simple_lpdf\\(Y \\| mu, correct, error, ndt, s, vint1, vint2, vint3\\);",
    simple_code
  ))
  expect_false(grepl(
    "for \\(n in 1:N\\) \\{\\s+target \\+= lnr_simple_lpdf",
    simple_code,
    perl = TRUE
  ))

  dat$response <- ifelse(dat$response == 1, "corr", "wrong")
  custom_model <- lnr(rt = "rt", response = "response", version = "custom")
  custom_formula <- bmf(corr ~ 1, wrong ~ 1, ndt ~ 1)
  custom_code <- stancode(custom_formula, data = dat, model = custom_model,
                          backend = "cmdstanr")

  expect_true(grepl("target \\+= lnr_custom_lpdf\\(Y \\|", custom_code))
  expect_false(grepl(
    "for \\(n in 1:N\\) \\{\\s+target \\+= lnr_custom_lpdf",
    custom_code,
    perl = TRUE
  ))
})

test_that("a threading request switches the vectorized family to sliced vars", {
  skip_on_cran()
  withr::local_seed(445)

  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = sample(c(1L, 2L), 100, replace = TRUE)
  )

  # reduce_sum slices Y but passes vars through whole, so the vectorized
  # family must slice the vint columns itself when threading is requested
  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  formula <- bmf(correct ~ 1, error ~ 1, ndt ~ 1)
  dat <- check_data(model, dat, formula)

  config <- configure_model(model, dat, formula)
  expect_equal(config$formula$family$vars, c("vint1", "vint2", "vint3"))

  withr::with_options(list(brms.threads = brms::threading(2)), {
    expect_equal(
      configure_model(model, dat, formula)$formula$family$vars,
      c("vint1[start:end]", "vint2[start:end]", "vint3[start:end]")
    )
  })

  # force = TRUE tells brms to compile with threading but leave the generated
  # code alone, so start/end are never defined and slicing would not compile
  withr::with_options(list(brms.threads = brms::threading(2, force = TRUE)), {
    expect_equal(
      configure_model(model, dat, formula)$formula$family$vars,
      c("vint1", "vint2", "vint3")
    )
  })

  # brms accepts a bare number for the option
  withr::with_options(list(brms.threads = 2), {
    expect_equal(
      configure_model(model, dat, formula)$formula$family$vars,
      c("vint1[start:end]", "vint2[start:end]", "vint3[start:end]")
    )
  })
})

test_that("the custom version slices every vint column when threading", {
  skip_on_cran()
  withr::local_seed(445)

  model <- lnr(rt = "rt", response = "resp", version = "custom",
               accumulators = c(fast = 1, mid = 2, slow = 3))
  formula <- bmf(fast ~ 1, mid ~ 1, slow ~ 1, ndt ~ 1)
  dat <- data.frame(
    rt = runif(99, 0.4, 1.5),
    resp = rep(c("fast", "mid", "slow"), 33)
  )
  model <- check_model(model, dat, formula)
  dat <- check_data(model, dat, formula)

  expect_equal(
    configure_model(model, dat, formula)$formula$family$vars,
    paste0("vint", 1:4)
  )

  withr::with_options(list(brms.threads = brms::threading(2)), {
    expect_equal(
      configure_model(model, dat, formula)$formula$family$vars,
      paste0("vint", 1:4, "[start:end]")
    )
  })
})

test_that("stancode emits thread-safe slicing when threads is passed", {
  skip_on_cran()

  dat <- rlnr(n = 100, m = c(-1, 0), s = c(1, 1), ndt = 0.2)
  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  formula <- bmf(correct ~ 1, error ~ 1, ndt ~ 1)

  sc <- stancode(formula, dat, model = model, backend = "cmdstanr")
  expect_true(grepl(
    "lnr_simple_lpdf(Y | mu, correct, error, ndt, s, vint1, vint2, vint3);",
    sc, fixed = TRUE
  ))

  sc_threaded <- stancode(formula, dat, model = model, backend = "cmdstanr",
                          threads = brms::threading(2))
  expect_true(grepl(
    paste0("lnr_simple_lpdf(Y[start:end] | mu, correct, error, ndt, s, ",
           "vint1[start:end], vint2[start:end], vint3[start:end]);"),
    sc_threaded, fixed = TRUE
  ))
  expect_true(grepl("reduce_sum", sc_threaded))

  # force = TRUE compiles with threads but keeps the serial likelihood, so the
  # sliced form would reference a start/end that the program never declares
  sc_forced <- stancode(formula, dat, model = model, backend = "cmdstanr",
                        threads = brms::threading(2, force = TRUE))
  expect_true(grepl(
    "lnr_simple_lpdf(Y | mu, correct, error, ndt, s, vint1, vint2, vint3);",
    sc_forced, fixed = TRUE
  ))
})

# -----------------------------------------------------------------------------
# Model configuration tests
# -----------------------------------------------------------------------------

test_that("configure_model.lnr_simple returns correct components", {
  skip_on_cran()
  withr::local_seed(445)

  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = sample(c(1L, 2L), 100, replace = TRUE)
  )
  dat <- check_data(model, dat, bmf(correct ~ 1))
  formula <- bmf(correct ~ 1, error ~ 1, ndt ~ 1)

  config <- configure_model(model, dat, formula)

  expect_true(all(c("formula", "data", "stanvars") %in% names(config)))
  expect_s3_class(config$formula, "brmsformula")
  expect_s3_class(config$formula$family, "customfamily")
  expect_equal(config$formula$family$name, "lnr_simple")
  expect_true("correct" %in% config$formula$family$dpars)
  expect_true("error" %in% config$formula$family$dpars)
})

test_that("configure_model.lnr_custom returns correct components", {
  skip_on_cran()
  withr::local_seed(445)

  model <- lnr(rt = "rt", response = "resp", version = "custom",
               accumulators = c(fast = 1, slow = 3))
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    resp = rep(c("fast", "slow"), 50)
  )
  formula <- bmf(fast ~ 1, slow ~ 1, ndt ~ 1)

  model <- check_model(model, formula = formula)
  dat <- check_data(model, dat, formula)
  config <- configure_model(model, dat, formula)

  expect_true(all(c("formula", "data", "stanvars") %in% names(config)))
  expect_s3_class(config$formula, "brmsformula")
  expect_s3_class(config$formula$family, "customfamily")
  expect_equal(config$formula$family$name, "lnr_custom")
  expect_equal(config$formula$family$dpars, c("mu", "fast", "slow", "ndt", "s"))
})

test_that("log_lik_lnr_simple matches dlnr for a 2-choice observation", {
  prep <- structure(
    list(
      data = list(
        Y = c(0.8, 0.9),
        vint1 = c(1L, 2L),
        vint2 = c(1L, 1L),
        vint3 = c(1L, 1L)
      ),
      dpars = list(
        correct = matrix(c(-1, -1), nrow = 1),
        error = matrix(c(0, 0), nrow = 1),
        ndt = matrix(c(0.2, 0.2), nrow = 1),
        s = matrix(c(1, 1), nrow = 1)
      ),
      family = list(dpars = c("mu", "correct", "error", "ndt", "s"))
    ),
    class = "brmsprep"
  )

  expect_equal(
    log_lik_lnr_simple(1, prep),
    dlnr(0.8, 1, m = c(-1, 0), s = 1, ndt = 0.2, log = TRUE)
  )
  expect_equal(
    log_lik_lnr_simple(2, prep),
    dlnr(0.9, 2, m = c(-1, 0), s = 1, ndt = 0.2, log = TRUE)
  )
})

# -----------------------------------------------------------------------------
# Integration tests with mock backend
# -----------------------------------------------------------------------------

test_that("lnr simple version runs with mock backend (2-choice)", {
  skip_on_cran()

  dat <- rlnr(n = 100, m = c(-1, 0), s = c(1, 1), ndt = 0.2)
  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  formula <- bmf(correct ~ 1, error ~ 1, ndt ~ 1)

  # s is estimated by default, so bmm() reports the intercept-only formula it
  # adds for it; any other output would still fail the expectation
  expect_message(
    bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE),
    "No formula for parameter s"
  )
})

test_that("lnr simple version runs with mock backend (4-choice)", {
  skip_on_cran()

  dat <- rlnr(n = 200, m = c(-1, 0, 0, 0), s = c(1, 1, 1, 1), ndt = 0.2)
  model <- lnr(rt = "rt", response = "response", n_choices = 4)
  formula <- bmf(correct ~ 1, error ~ 1, ndt ~ 1)

  # s is estimated by default, so bmm() reports the intercept-only formula it
  # adds for it; any other output would still fail the expectation
  expect_message(
    bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE),
    "No formula for parameter s"
  )
})

test_that("lnr simple with predictors runs with mock backend", {
  skip_on_cran()

  dat <- rlnr(n = 200, m = c(-1, 0), s = c(1, 1), ndt = 0.2)
  dat$condition <- rep(c("A", "B"), each = 100)
  model <- lnr(rt = "rt", response = "response", n_choices = 2)
  formula <- bmf(correct ~ condition, error ~ 1, ndt ~ 1)

  # s is estimated by default, so bmm() reports the intercept-only formula it
  # adds for it; any other output would still fail the expectation
  expect_message(
    bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE),
    "No formula for parameter s"
  )
})

test_that("lnr custom version runs with mock backend", {
  skip_on_cran()
  withr::local_seed(445)

  dat <- data.frame(
    rt = runif(150, 0.3, 2.0),
    resp = rep(c("fast", "medium", "slow"), 50)
  )
  model <- lnr(rt = "rt", response = "resp", version = "custom")
  formula <- bmf(fast ~ 1, medium ~ 1, slow ~ 1, ndt ~ 1)

  # s is estimated by default, so bmm() reports the intercept-only formula it
  # adds for it; any other output would still fail the expectation
  expect_message(
    bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE),
    "No formula for parameter s"
  )
})

test_that("lnr custom with accumulators runs with mock backend", {
  skip_on_cran()
  withr::local_seed(445)

  dat <- data.frame(
    rt = runif(100, 0.3, 2.0),
    resp = rep(c("correct", "other", "npl"), length.out = 100)
  )
  model <- lnr(rt = "rt", response = "resp", version = "custom",
               accumulators = c(correct = 1, other = 3, npl = 5))
  formula <- bmf(correct ~ 1, other ~ 1, npl ~ 1, ndt ~ 1)

  # s is estimated by default, so bmm() reports the intercept-only formula it
  # adds for it; any other output would still fail the expectation
  expect_message(
    bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE),
    "No formula for parameter s"
  )
})

test_that("lnr custom with predictors runs with mock backend", {
  skip_on_cran()
  withr::local_seed(445)

  dat <- data.frame(
    rt = runif(200, 0.3, 2.0),
    resp = rep(c("old", "new"), 100),
    condition = rep(c("easy", "hard"), each = 100)
  )
  model <- lnr(rt = "rt", response = "resp", version = "custom")
  formula <- bmf(old ~ condition, new ~ 1, ndt ~ 1)

  # s is estimated by default, so bmm() reports the intercept-only formula it
  # adds for it; any other output would still fail the expectation
  expect_message(
    bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE),
    "No formula for parameter s"
  )
})

# posterior_epred (#475) ------------------------------------------------------

test_that("posterior_epred_lnr_simple() is the mean RT posterior_predict_lnr_simple() simulates", {
  skip_on_cran()
  withr::local_seed(475)
  sets <- data.frame(
    correct = c(-1, -0.5, 0, -1.5),
    error = c(0, -0.2, 0.5, -1),
    ndt = c(0.3, 0.2, 0.25, 0.15),
    s = c(0.5, 1, 0.8, 1.3)
  )
  # one correct accumulator and K - 1 = 1, 3, 2, 5 error accumulators
  data <- list(vint1 = rep(1L, 4), vint2 = rep(1L, 4), vint3 = c(1L, 3L, 2L, 5L))
  res <- epred_vs_predict(sets, posterior_epred_lnr_simple,
                          posterior_predict_lnr_simple, data = data)
  expect_lt(max(abs(res[, "rel_error"])), 0.02)
})

test_that("posterior_epred_lnr_custom() is the mean RT posterior_predict_lnr_custom() simulates", {
  skip_on_cran()
  withr::local_seed(475)
  with_family <- function(fun) {
    function(...) {
      args <- list(...)
      prep <- args[[length(args)]]
      prep$family <- list(dpars = c("mu", "correct", "similar", "other", "ndt", "s"))
      args[[length(args)]] <- prep
      do.call(fun, args)
    }
  }
  sets <- data.frame(
    correct = c(-1, -0.5, 0),
    similar = c(-0.5, 0, 0.3),
    other = c(0, 0.5, -0.4),
    ndt = c(0.3, 0.2, 0.25),
    s = c(0.6, 1, 0.8)
  )
  # a category with zero accumulators takes no part in the race
  data <- list(vint1 = rep(1L, 3), vint2 = c(1L, 1L, 2L),
               vint3 = c(3L, 0L, 1L), vint4 = c(5L, 2L, 0L))
  res <- epred_vs_predict(sets, with_family(posterior_epred_lnr_custom),
                          with_family(posterior_predict_lnr_custom), data = data)
  expect_lt(max(abs(res[, "rel_error"])), 0.02)
})

# expect_epred_by_cell() asks for exact agreement, but the integration grid of
# an observation is bracketed by the extreme quantiles over all of its draws, so
# a cell evaluated alone integrates on a narrower grid and differs by ~1e-7
test_that("lnr posterior_epred returns one column per observation", {
  dpars <- list(correct = matrix(c(-1, -0.5, 0, -1.5), 2),
                error = matrix(c(0, -0.2, 0.5, -1), 2),
                ndt = matrix(c(0.3, 0.2, 0.25, 0.15), 2),
                s = matrix(c(0.5, 1, 0.8, 1.3), 2))
  data <- list(vint1 = c(1L, 2L), vint2 = c(1L, 1L), vint3 = c(1L, 3L))
  out <- posterior_epred_lnr_simple(epred_prep(dpars, data))
  expect_equal(dim(out), c(2L, 2L))
  by_cell <- matrix(NA_real_, 2, 2)
  for (s in 1:2) {
    for (i in 1:2) {
      cell <- lapply(dpars, function(x) x[s, i, drop = FALSE])
      by_cell[s, i] <- posterior_epred_lnr_simple(
        epred_prep(cell, lapply(data, `[`, i))
      )[1, 1]
    }
  }
  expect_equal(unname(out), by_cell, tolerance = 1e-6)
})

test_that("both lnr versions store their posterior_epred in the family", {
  skip_on_cran()
  dat <- rlnr(n = 100, m = c(-1, 0), s = c(1, 1), ndt = 0.2)
  fit <- bmm(bmf(correct ~ 1, error ~ 1, ndt ~ 1, s ~ 1), dat,
             lnr(rt = "rt", response = "response", n_choices = 2),
             backend = "mock", mock_fit = 1, rename = FALSE)
  expect_identical(fit$formula$family$posterior_epred, posterior_epred_lnr_simple)

  dat$label <- c("correct", "other")[dat$response]
  fit <- bmm(bmf(correct ~ 1, other ~ 1, ndt ~ 1, s ~ 1), dat,
             lnr(rt = "rt", response = "label", version = "custom"),
             backend = "mock", mock_fit = 1, rename = FALSE)
  expect_identical(fit$formula$family$posterior_epred, posterior_epred_lnr_custom)
})

test_that("posterior_epred() works on an lnr fit saved without the function", {
  skip_on_cran()
  fit <- load_fixture_fit("bmmfit_lnr_ppcheck.rds")
  fit$formula$family$posterior_epred <- NULL
  fit$family$posterior_epred <- NULL
  # under load_all() brms would also find the function by name on the search
  # path, so the stored function is what shows that restructure() added it
  expect_identical(restructure(fit)$formula$family$posterior_epred,
                   posterior_epred_lnr_simple)
  epred <- brms::posterior_epred(fit, ndraws = 20)
  expect_equal(dim(epred), c(20L, nrow(fit$data)))
  expect_true(all(is.finite(epred)))
})

# =============================================================================
# DEFAULT PRIORS, STORED FRAMES AND POSTERIOR CHECKS
# =============================================================================

test_that("lnr ships an sd default on the link scale of each parameter", {
  # a meanlog and the log-link ndt and sdlog get the same rate, the one ndt and
  # s have in the other response-time models; the custom version's categories
  # inherit the meanlog rate
  lnr_data <- data.frame(rt = rep(c(0.6, 0.8, 1.1, 0.7), 5), response = rep(1:2, 10),
                         id = factor(rep(1:5, each = 4)))
  pr <- default_prior(
    bmf(correct ~ 1 + (1 | id), error ~ 1 + (1 | id), ndt ~ 1 + (1 | id), s ~ 1 + (1 | id)),
    lnr_data, lnr("rt", "response", n_choices = 2)
  )
  for (par in c("correct", "error")) expect_equal(sd_default(pr, par), "exponential(2)")
  for (par in c("ndt", "s")) expect_equal(sd_default(pr, par), "exponential(2)")
  lnr_data$label <- c("correct", "other")[lnr_data$response]
  pr <- default_prior(
    bmf(correct ~ 1 + (1 | id), other ~ 1 + (1 | id), ndt ~ 1 + (1 | id), s ~ 1 + (1 | id)),
    lnr_data, lnr("rt", "label", version = "custom")
  )
  for (par in c("correct", "other")) expect_equal(sd_default(pr, par), "exponential(2)")
  for (par in c("ndt", "s")) expect_equal(sd_default(pr, par), "exponential(2)")
})

test_that("an lnr response and accumulator columns rebuilt for check_data() stay out of the model frame", {
  skip_on_cran()
  for (case_name in c("lnr", "lnr_custom")) {
    case <- model_cases_lnr()$stored_frame[[case_name]]
    fit <- stored_frame_fit(case)
    rebuilt <- c("choice", "label", "n_similar")
    expect_false(any(rebuilt %in% colnames(fit$data)))
    expect_no_warning(
      data <- check_stored_data(case$model, fit$data, fit$bmm$user_formula)
    )
    expect_false(any(rebuilt %in% colnames(data)))
    expect_null(attr(data, "lnr_errors_pooled"))
  }
})

test_that("pp_check(resp_var) works for the lnr model", {
  withr::local_seed(445)
  fit <- load_fixture_fit("bmmfit_lnr_ppcheck.rds")

  expect_equal(pp_check_vars(fit)$resp_var, c("rt", "response"))
  expect_equal(pp_check_vars(fit)$default_type, c("dens_overlay", "bars"))
  expect_true(pp_check_vars(fit)$default[1])

  p <- pp_check(fit, resp_var = "rt", ndraws = 5)
  expect_s3_class(p, "ggplot")
  expect_equal(p$data$value[p$data$is_y_label == "italic(y)"], fit$data$rt)

  expect_s3_class(pp_check(fit, resp_var = "response", type = "bars",
                           ndraws = 5), "ggplot")
  expect_s3_class(pp_check(fit, resp_var = "all", group = "cond", ndraws = 5),
                  "bayesplot_grid")
})

# the winner and the finishing time come out of one race, so simulating them
# separately would keep both margins and destroy their dependence. Every draw
# is the same posterior draw, so the simulated pairs are i.i.d. from one
# parameter set and can be compared with the defective CDF plnr() computes
test_that("pp_simulate.lnr draws the response time and the winner jointly", {
  fit <- load_fixture_fit("bmmfit_lnr_ppcheck.rds")
  prep <- brms::prepare_predictions(fit, draw_ids = rep(1L, 200L))
  sims <- pp_simulate(fit$bmm$model, prep)

  expect_identical(dim(sims$rt), c(200L, nrow(fit$data)))
  expect_identical(dim(sims$response), c(200L, nrow(fit$data)))
  expect_true(all(sims$response %in% 1:2))

  easy <- which(fit$data$cond == "easy")
  m <- c(brms::get_dpar(prep, "correct", i = easy[1])[1],
         brms::get_dpar(prep, "error", i = easy[1])[1])
  sdlog <- brms::get_dpar(prep, "s", i = easy[1])[1]
  ndt <- brms::get_dpar(prep, "ndt", i = easy[1])[1]
  # vint3 error accumulators share the error meanlog, so the race is over
  # 1 correct and n_error identical error accumulators
  n_error <- prep$data$vint3[easy[1]]
  race_m <- c(m[1], rep(m[2], n_error))

  rt <- as.vector(sims$rt[, easy])
  response <- as.vector(sims$response[, easy])
  n <- length(rt)
  q <- stats::median(rt)

  joint <- mean(response == 1 & rt <= q)
  expected <- plnr(q, response = 1, m = race_m, s = sdlog, ndt = ndt)
  expect_lt(abs(joint - expected), 4 * sqrt(0.25 / n))

  # the independent mutant keeps both margins but not the pair
  independent <- mean(response == 1) * mean(rt <= q)
  expect_gt(abs(independent - expected), 8 * sqrt(0.25 / n))
})

test_that("posterior_epred.lnr is deterministic and equals the race mean", {
  fit <- load_fixture_fit("bmmfit_lnr_ppcheck.rds")
  ids <- 1:20

  epred <- brms::posterior_epred(fit, draw_ids = ids)
  expect_identical(epred, brms::posterior_epred(fit, draw_ids = ids))

  prep <- brms::prepare_predictions(fit, draw_ids = rep(1L, 4000L))
  sims <- pp_simulate(fit$bmm$model, prep)
  one <- brms::posterior_epred(fit, draw_ids = 1L)[1, ]
  for (i in c(1L, nrow(fit$data))) {
    expect_lt(abs(one[i] - mean(sims$rt[, i])),
              4 * stats::sd(sims$rt[, i]) / sqrt(4000))
  }
})

# a category becomes an argument of the generated likelihood, so one named after
# a variable that likelihood declares would make stanc refuse the program
test_that("lnr refuses a category named after an identifier of its Stan code", {
  expect_error(
    check_model(lnr(rt = "rt", response = "resp", version = "custom"), NULL, bmf(rt ~ 1, other ~ 1, ndt ~ 1)),
    "Stan code uses"
  )
})

test_that("lnr refuses each identifier of the Stan program as a category, but not other names", {
  refused <- c("rt", "response")
  for (nm in refused) {
    expect_error(
      check_model(lnr(rt = "rt", response = "resp", version = "custom"), NULL,
                  bmf(stats::as.formula(paste(nm, "~ 1")), other ~ 1, ndt ~ 1)),
      "Stan code uses",
      info = nm
    )
  }
  # the race core refuses the identifiers brms declares, for every race model
  for (nm in c("n", "start", "end", "seq", "ptarget", "nn")) {
    expect_error(
      check_model(lnr(rt = "rt", response = "resp", version = "custom"), NULL,
                  bmf(stats::as.formula(paste(nm, "~ 1")), other ~ 1, ndt ~ 1)),
      "Stan reserved words",
      info = nm
    )
  }
  expect_no_error(
    check_model(lnr(rt = "rt", response = "resp", version = "custom"), NULL,
                bmf(alpha ~ 1, other ~ 1, ndt ~ 1))
  )
})

# the likelihood's locals carry the lnr_ prefix, so the short names they used to
# have are free for categories
test_that("lnr accepts the names the likelihood's locals used to have as categories", {
  for (nm in c("t", "m", "i", "j", "win", "lp", "reps")) {
    expect_no_error(
      check_model(lnr(rt = "rt", response = "resp", version = "custom"), NULL,
                  bmf(stats::as.formula(paste(nm, "~ 1")), other ~ 1, ndt ~ 1))
    )
  }
})

test_that("log_lik_lnr_custom is finite and matches the reference with zero-count losers", {
  withr::local_seed(11)
  nd <- 5L
  no <- 6L
  dp <- list(mu = 0, aa = rnorm(nd * no, -1, .3), bb = rnorm(nd * no, 0, .3),
             cc = rnorm(nd * no, .2, .3), ndt = runif(nd * no, .1, .2),
             s = runif(nd * no, .4, .9))
  # trials 1-3: only the winner has a nonzero count; trials 4-6 are mixed
  data <- list(Y = c(0.9, 1.2, 0.8, 1.5, 1.1, 0.7),
               vint1 = c(1L, 2L, 3L, 1L, 2L, 3L),
               vint2 = c(2L, 0L, 0L, 3L, 1L, 0L),
               vint3 = c(0L, 3L, 0L, 0L, 2L, 1L),
               vint4 = c(0L, 0L, 1L, 2L, 0L, 4L))
  prep <- fake_prep(nd, no, dp, data)
  prep$family <- list(dpars = names(dp), name = "lnr_custom")

  ll <- vapply(seq_len(no), function(i) log_lik_lnr_custom(i, prep), numeric(nd))
  expect_true(all(is.finite(ll)))

  ref <- vapply(seq_len(no), function(i) vapply(seq_len(nd), function(d) {
    idx <- (i - 1) * nd + d
    m <- c(dp$aa[idx], dp$bb[idx], dp$cc[idx])
    n <- c(data$vint2[i], data$vint3[i], data$vint4[i])
    w <- data$vint1[i]
    t <- data$Y[i] - dp$ndt[idx]
    sd <- dp$s[idx]
    losers <- setdiff(which(n > 0), w)
    log(n[w]) + dlnorm(t, m[w], sd, log = TRUE) +
      (n[w] - 1) * plnorm(t, m[w], sd, lower.tail = FALSE, log.p = TRUE) +
      sum(n[losers] * plnorm(t, m[losers], sd, lower.tail = FALSE, log.p = TRUE))
  }, numeric(1)), numeric(nd))
  expect_equal(ll, ref, tolerance = 1e-12)
})

# -----------------------------------------------------------------------------
# Initial values
# -----------------------------------------------------------------------------

# 40 trials whose fastest response is `fastest` seconds, the next 0.005 s slower;
# all others take at least 0.1 s longer
lnr_fast_data <- function(fastest) {
  data.frame(
    rt = c(fastest, fastest + 0.005, fastest + rep(c(0.1, 0.3, 0.5, 0.8), length.out = 38)),
    response = rep(c(1, 2, 1, 1), length.out = 40),
    label = rep(c("correct", "lure", "correct", "correct"), length.out = 40)
  )
}

test_that("the initial ndt of lnr is drawn from 0.4 to 0.6 times the fastest response", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(501)
  cases <- list(
    simple = list(model = lnr("rt", "response", n_choices = 2),
                  formula = bmf(correct ~ 1, error ~ 1, ndt ~ 1, s ~ 1)),
    custom = list(model = lnr("rt", "label", version = "custom"),
                  formula = bmf(correct ~ 1, lure ~ 1, ndt ~ 1, s ~ 1))
  )

  # the range is written out for each fastest response, not computed from it
  expected <- list(`0.03` = c(0.012, 0.018), `0.5` = c(0.2, 0.3))
  for (version in names(cases)) {
    for (fastest in names(expected)) {
      data <- lnr_fast_data(as.numeric(fastest))
      # check_data() warns about responses below 0.1 s
      init <- suppressWarnings(configured_initfun(cases[[version]]$model, cases[[version]]$formula, data))
      ndt <- exp(replicate(500, init()$Intercept_ndt))
      bounds <- expected[[fastest]]
      label <- paste(version, "fastest", fastest)
      expect_gte(min(ndt), bounds[1] - 1e-9, label = label)
      expect_lte(max(ndt), bounds[2] + 1e-9, label = label)
      # the draws cover the range instead of sitting on one value
      expect_lt(min(ndt), bounds[1] + 0.05 * diff(bounds), label = label)
      expect_gt(max(ndt), bounds[2] - 0.05 * diff(bounds), label = label)
    }
  }
})

test_that("simulate_data() draws a single lnr trial", {
  withr::local_seed(501)
  simple <- simulate_data(lnr("rt", "response", n_choices = 3),
                          list(correct = -0.5, error = 0, ndt = 2, s = 0), n_trials = 1)
  custom <- simulate_data(
    lnr("rt", "label", version = "custom", accumulators = c(a = "n_a", b = "n_b")),
    list(a = -0.5, b = 0, ndt = 2, s = 0), design = data.frame(n_a = 1, n_b = 2),
    formula = bmf(a ~ 1, b ~ 1, ndt ~ 1, s ~ 1)
  )
  expect_true(simple$response %in% 1:3)
  expect_true(custom$label %in% c("a", "b"))
  expect_gt(min(simple$rt, custom$rt), exp(2))
})

# x is one TRUE or FALSE per independent race, so its mean is a binomial share
expect_race_share <- function(x, p, label) {
  expect_lt(abs(mean(x) - p), 4 * sqrt(p * (1 - p) / length(x)), label = label)
}

# Two parameter sets on random rows, so a row that takes the other set's values
# misses the shares of its own. plnr() and qlnr() do not use the sampler.
test_that("simulate_data() of lnr draws each row from that row's race", {
  withr::local_seed(501)
  easy <- sample(rep(c(TRUE, FALSE), 2000))
  sets <- list(
    easy = list(correct = -0.5, error = 0.2, ndt = 0.8, s = 0.4),
    hard = list(correct = 0.3, error = 0, ndt = 0.2, s = 0.7)
  )
  pars <- Map(function(a, b) ifelse(easy, a, b), sets$easy, sets$hard)
  data <- simulate_data(lnr("rt", "response", n_choices = 3), pars,
                        design = data.frame(easy), scale = "native")

  for (set in names(sets)) {
    p <- sets[[set]]
    m <- c(p$correct, p$error, p$error)
    p_correct <- plnr(1e6, response = 1, m = m, s = p$s, ndt = p$ndt)
    rows <- data[data$easy == (set == "easy"), ]
    expect_race_share(rows$response == 1, p_correct, paste(set, "correct"))
    expect_race_share(rows$response == 2, (1 - p_correct) / 2, paste(set, "first error"))
    expect_race_share(rows$rt <= qlnr(0.5, m = m, s = p$s, ndt = p$ndt), 0.5, paste(set, "median"))
  }
})

# with equal meanlogs every accumulator is as likely to win, so a category wins
# with its share of the accumulators
test_that("simulate_data() of lnr races the accumulators of each category", {
  withr::local_seed(501)
  formula <- bmf(a ~ 1, b ~ 1, ndt ~ 1, s ~ 1)
  pars <- list(a = 0, b = 0, ndt = 0, s = 0)
  constant <- simulate_data(lnr("rt", "label", version = "custom", accumulators = c(b = 3, a = 1)),
                            pars, n_trials = 2000, formula = formula)
  expect_race_share(constant$label == "a", 1 / 4, "constant counts")

  counts <- data.frame(n_a = c(3, 1, 0), n_b = c(1, 3, 2))
  design <- counts[sample(rep(1:3, 2000)), ]
  varying <- simulate_data(lnr("rt", "label", version = "custom", accumulators = c(a = "n_a", b = "n_b")),
                           pars, design = design, formula = formula)
  expect_race_share(varying$label[design$n_a == 3] == "a", 3 / 4, "three against one")
  expect_race_share(varying$label[design$n_a == 1] == "a", 1 / 4, "one against three")
  expect_false("a" %in% varying$label[design$n_a == 0])
})

test_that("simulate_data() of lnr refuses accumulator counts that cannot race", {
  simulate <- function(accumulators, ...) {
    simulate_data(lnr("rt", "label", version = "custom", accumulators = accumulators),
                  list(a = 0, b = 0, ndt = 0, s = 0), ..., formula = bmf(a ~ 1, b ~ 1, ndt ~ 1, s ~ 1))
  }
  columns <- c(a = "n_a", b = "n_b")
  expect_error(simulate(columns, design = data.frame(n_a = c(1.5, -1), n_b = 1)),
               "column(s) 'n_a' hold counts: they must be whole numbers of 0 or more", fixed = TRUE)
  expect_error(simulate(columns, design = data.frame(n_a = c(1, 0), n_b = c(1, 0))),
               "Row(s) 2 of the design give no category an accumulator", fixed = TRUE)
  expect_error(simulate(c(a = 0, b = 1.5), n_trials = 2),
               "positive integer for each formula category. Invalid value(s): 'a = 0', 'b = 1.5'", fixed = TRUE)
  for (accumulators in list(c(a = 1), c(a = 1, a = 2, b = 1), c(a = "n_a", z = "n_b"))) {
    expect_error(simulate(accumulators, design = data.frame(n_a = 1, n_b = 1)),
                 "accumulators must have exactly the formula categories: 'a', 'b'", fixed = TRUE)
  }
})
