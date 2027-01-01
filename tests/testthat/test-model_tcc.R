# Target confusability competition model: constructor, check_data(), dtcc() and
# rtcc(), the generated Stan code, and the Stan table against R

# exponential stand-in for a measured colour similarity, f(0) = 1, f(180 deg) = 0
tcc_test_similarity <- function(n_options = 360) {
  delta <- seq(0, 180, length.out = n_options / 2 + 1)
  (exp(-delta / 20) - exp(-9)) / (1 - exp(-9))
}

tcc_test_model <- function(n_options = 360, ...) {
  tcc("err", similarity = tcc_test_similarity(n_options), n_options = n_options, ...)
}

# log P(option at distance k) by adaptive quadrature over all n options of the
# wheel, written without the package's quadrature or its distance bookkeeping
ref_tcc_logp <- function(d, k, similarity) {
  n <- 2 * (length(similarity) - 1)
  offsets <- 0:(n - 1)
  f_all <- similarity[pmin(offsets, n - offsets) + 1]
  own <- k + 1
  logint <- function(x) {
    dnorm(x - d * f_all[own], log = TRUE) +
      rowSums(pnorm(outer(x, d * f_all[-own], "-"), log.p = TRUE))
  }
  grid <- seq(min(0, d) - 12, max(0, d) + 12, by = 0.05)
  peak <- max(logint(grid))
  res <- integrate(function(x) exp(logint(x) - peak), -Inf, Inf,
                   rel.tol = 1e-12, abs.tol = 0, subdivisions = 2000L)
  peak + log(res$value)
}

############################################################################# !
# CONSTRUCTOR                                                            ####
############################################################################# !

test_that("tcc() builds an independent model with d on the log link", {
  model <- tcc_test_model()
  expect_s3_class(model, "tcc")
  expect_false(inherits(model, "circular"))
  expect_named(model$parameters, "d")
  expect_equal(model$links$d, "log")
  expect_equal(model$other_vars$n_options, 360)
  expect_equal(model$other_vars$units, "radians")
  expect_equal(model$other_vars$d_max, 30)
  expect_equal(tcc_test_model(180, units = "bins")$other_vars$units, "bins")
})

test_that("tcc() refuses a similarity vector the model cannot read", {
  f <- tcc_test_similarity(360)
  expect_error(tcc("err", similarity = f[-1]), "181 values")
  expect_error(tcc("err", similarity = f, n_options = 180), "91 values")
  expect_error(tcc("err", similarity = c(0.9, f[-1])), "1 at distance 0")
  expect_error(tcc("err", similarity = c(1, f[-c(1, 2)], 1.2)), "between 0 and 1")
  expect_error(tcc("err", similarity = replace(f, 5, NA)), "between 0 and 1")
  expect_error(tcc("err", similarity = replace(f, 5, -0.1)), "between 0 and 1")
  expect_error(tcc("err", similarity = as.character(f)), "numeric")
  expect_error(tcc("err", similarity = "vonmises"), "tcc_similarity\\(\\).*sdm\\(\\)")
  expect_error(tcc("err"), "missing.*similarity")
})

test_that("tcc_similarity() scales the Laplace and von Mises shapes to 1 at the target and 0 opposite", {
  delta <- (0:180) * pi / 180
  laplace <- exp(-2.5 * delta)
  vonmises <- exp(4 * (cos(delta) - 1))
  expect_equal(tcc_similarity("laplace", kappa = 2.5),
               (laplace - laplace[181]) / (1 - laplace[181]), tolerance = 1e-14)
  expect_equal(tcc_similarity("vonmises", kappa = 4),
               (vonmises - vonmises[181]) / (1 - vonmises[181]), tolerance = 1e-14)
  expect_equal(tcc_similarity("laplace", kappa = 1 / deg2rad(20)), tcc_test_similarity(),
               tolerance = 1e-14)
  expect_length(tcc_similarity("vonmises", kappa = 4, n_options = 180), 91)
  # four options lie at 0, pi / 2 and pi from the target
  expect_equal(tcc_similarity("laplace", kappa = 1, n_options = 4),
               c(1, (exp(-pi / 2) - exp(-pi)) / (1 - exp(-pi)), 0), tolerance = 1e-14)
})

test_that("tcc_similarity() stays exact where the scaled shapes approach a line or a cosine", {
  delta <- (0:180) * pi / 180
  expect_equal(tcc_similarity("laplace", kappa = 1e-9), 1 - delta / pi, tolerance = 1e-8)
  expect_equal(tcc_similarity("vonmises", kappa = 1e-9), (1 + cos(delta)) / 2, tolerance = 1e-8)
  sharp <- tcc_similarity("vonmises", kappa = 1e4)
  expect_equal(sharp[c(1, 181)], c(1, 0))
  expect_true(all(is.finite(sharp)) && all(sharp >= 0))
})

test_that("a vector from tcc_similarity() is accepted by tcc()", {
  expect_s3_class(tcc("err", similarity = tcc_similarity("vonmises", kappa = 8)), "tcc")
})

test_that("tcc_similarity() refuses an unknown shape, a non-positive kappa and an odd option count", {
  expect_error(tcc_similarity("gaussian", kappa = 1), "should be one of")
  expect_error(tcc_similarity("laplace", kappa = 0), "single positive finite number")
  expect_error(tcc_similarity("laplace", kappa = c(1, 2)), "single positive finite number")
  expect_error(tcc_similarity("laplace", kappa = Inf), "single positive finite number")
  expect_error(tcc_similarity("laplace", kappa = 1, n_options = 361), "even number")
  expect_error(tcc_similarity("laplace", kappa = 1, n_options = Inf), "even number")
  expect_error(tcc_similarity("laplace"), "missing.*kappa")
})

test_that("tcc() refuses odd or tiny option counts and a d_max that is not positive and finite", {
  f <- tcc_test_similarity(360)
  expect_error(tcc("err", similarity = f[1:3], n_options = 5), "even number")
  expect_error(tcc("err", similarity = 1, n_options = 0), "even number")
  expect_error(tcc("err", similarity = c(1, 0), n_options = 2), "even number")
  expect_error(tcc("err", similarity = f, d_max = 0), "positive finite number")
  expect_error(tcc("err", similarity = f, d_max = c(6, 12)), "positive finite number")
  expect_error(tcc("err", similarity = f, d_max = Inf), "positive finite number")
  expect_error(tcc("err", similarity = f, units = "degrees"), "should be one of")
})

test_that("a printed tcc model names the unit of the response", {
  expect_output(print(tcc_test_model()), "radians in [-pi, pi]", fixed = TRUE)
  expect_output(print(tcc_test_model(180, units = "bins")), "option steps", fixed = TRUE)
})

############################################################################# !
# CHECK_DATA                                                             ####
############################################################################# !

test_that("check_data() bins radians to the nearest option, with both edges at +-pi in one bin", {
  w <- 2 * pi / 360
  dat <- data.frame(err = c(0, pi, -pi, 10 * w, -10 * w, 0.4999 * w, 0.5001 * w,
                            -0.5001 * w, 3 * pi / 2, NA))
  out <- check_data(tcc_test_model(), dat, bmf(d ~ 1))
  expect_identical(out$tcc_bin, c(0L, 180L, 180L, 10L, -10L, 0L, 1L, -1L, -90L, NA))

  w180 <- 2 * pi / 180
  out <- check_data(tcc_test_model(180), data.frame(err = c(pi, -pi, 0.51 * w180)), bmf(d ~ 1))
  expect_identical(out$tcc_bin, c(90L, 90L, 1L))
})

test_that("check_data() reduces integer bins modulo n_options", {
  dat <- data.frame(err = c(0, 1, -1, 180, -180, 359, 360, 541))
  out <- check_data(tcc_test_model(units = "bins"), dat, bmf(d ~ 1))
  expect_identical(out$tcc_bin, c(0L, 1L, -1L, 180L, 180L, -1L, 0L, -179L))
})

test_that("check_data() refuses responses it cannot bin", {
  expect_error(check_data(tcc_test_model(), data.frame(x = 1), bmf(d ~ 1)),
               "'err' is not present")
  expect_error(check_data(tcc_test_model(), data.frame(err = c(0, 45)), bmf(d ~ 1)),
               "radians")
  expect_error(check_data(tcc_test_model(), data.frame(err = c(NA, 0.1, 100)), bmf(d ~ 1)),
               "radians")
  expect_error(check_data(tcc_test_model(units = "bins"), data.frame(err = c(1, 2.5)), bmf(d ~ 1)),
               "whole numbers")
  expect_error(check_data(tcc_test_model(), data.frame(err = c("a", "b")), bmf(d ~ 1)),
               "must be numeric")
  expect_warning(
    check_data(tcc_test_model(), data.frame(err = 0, tcc_bin = 3), bmf(d ~ 1)),
    "reserved"
  )
})

test_that("check_data() offers to sort rows that are not ordered by the predictors of d", {
  withr::local_options(bmm.sort_data = "check")
  dat <- data.frame(err = c(0, 0.1, -0.2, 1), cond = c("a", "b", "a", "b"))
  suppressMessages(
    expect_message(check_data(tcc_test_model(), dat, bmf(d ~ cond)), "not ordered")
  )
})

############################################################################# !
# dtcc() AND rtcc()                                                      ####
############################################################################# !

test_that("dtcc() matches adaptive quadrature where the error peaks", {
  skip_on_cran()
  # the largest d of the default table and the least likely options, plus
  # negative d (repulsion) at the low end of the table
  cells <- rbind(
    expand.grid(n = 360, d = c(-1.5, 0, 0.37, 12, 29.97, 30), k = c(0, 1, 179, 180)),
    expand.grid(n = 180, d = c(0.37, 30), k = c(0, 1, 89, 90))
  )
  cells$sharp <- FALSE
  # a far option under a 1-degree similarity peaks halfway between its own
  # mean and the target's, below the window's former lower end
  cells <- rbind(cells, data.frame(n = 360, d = c(12, 30), k = rep(c(0, 1, 5, 90, 180), each = 2),
                                   sharp = TRUE))
  for (i in seq_len(nrow(cells))) {
    cl <- cells[i, ]
    f <- tcc_test_similarity(cl$n)
    if (cl$sharp) f <- exp(-(0:180)) - exp(-180)
    x <- 2 * pi * cl$k / cl$n
    # absolute: testthat's tolerance is relative; at d = 30 the farthest option
    # (log P about -357) is off by 3.4e-7, a relative error in P
    logp <- dtcc(x, d = cl$d, similarity = f, n_options = cl$n, log = TRUE)
    error <- logp - ref_tcc_logp(cl$d, cl$k, f)
    expect_lt(abs(error), if (logp > -100) 1e-7 else 1e-6,
              label = paste("n =", cl$n, "d =", cl$d, "k =", cl$k, "sharp =", cl$sharp))
  }
})

test_that("dtcc() is a probability mass function over the options", {
  f <- tcc_test_similarity(360)
  x <- 2 * pi * (-179:180) / 360
  for (d in c(-2, 0, 1.3, 12, 20)) {
    expect_equal(sum(dtcc(x, d = d, similarity = f)), 1, tolerance = 1e-7, info = paste("d =", d))
  }
  expect_equal(dtcc(x, d = 0, similarity = f), rep(1 / 360, 360))
  # symmetric, vectorised over x and d, and the same anywhere inside a bin
  expect_equal(dtcc(-x, d = 2, similarity = f), dtcc(x, d = 2, similarity = f))
  expect_equal(dtcc(c(0.1, 0.1), d = c(1, 3), similarity = f),
               c(dtcc(0.1, 1, f), dtcc(0.1, 3, f)))
  expect_equal(dtcc(0.4 * 2 * pi / 360, 2, f), dtcc(0, 2, f))
})

test_that("dtcc() and rtcc() keep the length of empty input and return NA for a missing d", {
  f <- tcc_test_similarity(360)
  expect_length(dtcc(numeric(0), 2, f), 0)
  expect_equal(is.na(dtcc(c(0, 0.1), c(2, NA), f)), c(FALSE, TRUE))
  withr::local_seed(566)
  expect_equal(is.na(rtcc(3, c(1, NA, 2), f)), c(FALSE, TRUE, FALSE))
})

test_that("rtcc() matches the argmax of independent Gaussian memory-match signals", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(566)
  n <- 20000
  d <- 1.6
  f <- tcc_test_similarity(360)
  offsets <- -179:180
  means <- d * f[abs(offsets) + 1]
  signals <- matrix(stats::rnorm(n * 360), n) + rep(means, each = n)
  direct <- abs(offsets[max.col(signals, ties.method = "first")])

  sim <- rtcc(n, d = d, similarity = f)
  expect_true(all(sim > -pi & sim <= pi))
  sim_dist <- abs(round(sim * 360 / (2 * pi)))
  # coarse distance classes, compared by a two-sample chi-square test
  breaks <- c(-1, 0, 2, 5, 10, 20, 45, 90, 180)
  counts <- rbind(table(cut(direct, breaks)), table(cut(sim_dist, breaks)))
  expect_gt(stats::chisq.test(counts)$p.value, 0.001)
})

############################################################################# !
# CONFIGURE_MODEL AND STAN CODE                                          ####
############################################################################# !

tcc_mock_fit <- function(model = tcc_test_model(), formula = bmf(d ~ 1), ...) {
  dat <- data.frame(err = c(0, 0.1, -0.2, 1, 3, -2), cond = rep(c("a", "b"), 3))
  suppressMessages(bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE, ...))
}

# #566 design decision (2026-10-15): the similarity argument selects the
# similarity function, the formula never does
test_that("a formula for lambda or kappa is refused when the similarity is a vector", {
  expect_error(tcc_mock_fit(formula = bmf(d ~ 1, lambda ~ 1)),
               "Unrecognized model parameters: 'lambda'")
  expect_error(tcc_mock_fit(formula = bmf(d ~ cond, kappa ~ cond)),
               "Unrecognized model parameters: 'kappa'")
})

test_that("d reaches the likelihood through exp() of its linear predictor", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  code <- brms::stancode(tcc_mock_fit(formula = bmf(d ~ cond)))
  expect_match(code, "d = exp(d);", fixed = TRUE)
  expect_match(code, "target += tcc_lpmf(Y | mu, d, tcc_tab, tcc_grid_lo, tcc_grid_step);",
               fixed = TRUE)
})

test_that("the Stan table is built in transformed data and read by the lpmf", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  code <- brms::stancode(tcc_mock_fit(formula = bmf(d ~ cond)))
  expect_match(code, "matrix[tcc_grid_rows, rows(tcc_similarity)] tcc_tab;", fixed = TRUE)
  expect_match(code, "target += tcc_lpmf(Y | mu, d, tcc_tab, tcc_grid_lo, tcc_grid_step);",
               fixed = TRUE)
  sdata <- brms::standata(tcc_mock_fit())
  expect_equal(sdata$tcc_grid_lo, 0)
  expect_equal(sdata$tcc_grid_step, 0.02)
  expect_equal(sdata$tcc_grid_rows, 1504)
  # d can be negative only under a link that allows it
  identity_fit <- suppressWarnings(tcc_mock_fit(model = tcc_test_model(links = list(d = "identity"))))
  expect_equal(brms::standata(identity_fit)$tcc_grid_lo, -2)
  expect_equal(sdata$tcc_similarity, tcc_test_similarity(360), ignore_attr = TRUE)
})

test_that("a link set on d reaches the brms family", {
  fit <- suppressWarnings(tcc_mock_fit(model = tcc_test_model(links = list(d = "identity"))))
  expect_identical(fit$formula$family$link_d, "identity")
})

test_that("a table from R reaches the same lpmf as data and skips the build", {
  skip_on_cran()
  model <- tcc_test_model(d_max = 6)
  model$other_vars$table <- "r"
  fit <- tcc_mock_fit(model)
  code <- brms::stancode(fit)
  expect_match(code, "matrix[304, 181] tcc_tab;", fixed = TRUE)
  expect_false(grepl("tcc_tab[g] = tcc_logp_by_distance(", code, fixed = TRUE))
  expect_match(code, "target += tcc_lpmf(Y | mu, d, tcc_tab, tcc_grid_lo, tcc_grid_step);",
               fixed = TRUE)
  expect_equal(dim(brms::standata(fit)$tcc_tab), c(304, 181))
})

test_that("threading passes the table to the sliced likelihood as data", {
  code <- brms::stancode(tcc_mock_fit(threads = brms::threading(2)))
  expect_match(code, "data matrix tcc_tab", fixed = TRUE)
  expect_match(code, "tcc_lpmf(Y[start:end] | mu, d, tcc_tab, tcc_grid_lo, tcc_grid_step)",
               fixed = TRUE)
})

test_that("draws of d beyond the end of the table are reported after the fit", {
  model <- tcc_test_model(d_max = 6)
  # draws x observations; d of draws 3 and 4 passes d_max in one observation
  inside <- epred_prep(list(d = cbind(c(1, 5.9, 2, 3), c(2, 2, 2, 2))))
  beyond <- epred_prep(list(d = cbind(c(1, 5.9, 7.2, 2), c(2, 2, 2, 6.5))))
  expect_silent(.tcc_check_grid(model, inside))
  expect_warning(.tcc_check_grid(model, beyond),
                 "In 2 of 4 posterior draws, d passes.*0 to 6.*Refit with d_max = 12")
})

test_that("bmm() warns after the fit when draws of d leave either end of the table", {
  skip_if_not_installed("rstan")
  stub <- methods::new("stanfit", sim = list(samples = list(list(b_d_Intercept = c(1, 2)))))
  warn_after_fit <- function(model, d) {
    local_mocked_bindings(prepare_predictions = function(...) epred_prep(list(d = d)), .package = "brms")
    dat <- data.frame(err = c(0, 0.1, -0.2, 1, 3, -2))
    suppressMessages(bmm(bmf(d ~ 1), dat, model, backend = "mock", mock_fit = stub, rename = FALSE))
  }
  expect_warning(warn_after_fit(tcc_test_model(d_max = 6), cbind(c(1, 7.2), c(2, 2))),
                 "In 1 of 2 posterior draws, d passes.*0 to 6")
  # only a link that allows a negative d can reach the lower end
  identity_model <- suppressWarnings(tcc_test_model(d_max = 6, links = list(d = "identity")))
  expect_warning(warn_after_fit(identity_model, cbind(c(1, -2.5, -3), c(2, 2, 2))),
                 "In 2 of 3 posterior draws, d passes.*-2 to 6")
})

test_that("a fit without draws is not checked against the table", {
  expect_silent(postprocess_brm(tcc_test_model(), tcc_mock_fit()))
})

############################################################################# !
# LOG_LIK, POSTERIOR_PREDICT AND PP_CHECK                                ####
############################################################################# !

# the two response conventions the stored-frame cases of test-update.R cover:
# radians on 360 options with the table built in Stan, whole option steps on
# 180 options with the table passed from R
tcc_postprocess_cases <- function() {
  bins_model <- tcc("err", similarity = tcc_test_similarity(180), n_options = 180,
                    units = "bins", d_max = 6)
  bins_model$other_vars$table <- "r"
  list(
    radians = list(model = tcc_test_model(d_max = 6), n = 360),
    bins = list(model = bins_model, n = 180,
                data = data.frame(err = c(0, 3, -7, 90, 181, 12), cond = rep(c("a", "b"), 3)))
  )
}

tcc_case_prep <- function(case, d) {
  dat <- case$data %||% data.frame(err = c(0, 0.1, -0.2, 1, 3, -2), cond = rep(c("a", "b"), 3))
  fit <- suppressMessages(bmm(bmf(d ~ 1), dat, case$model, backend = "mock", mock_fit = 1,
                              rename = FALSE))
  sdata <- brms::standata(fit)
  epred_prep(list(d = matrix(d, length(d), sdata$N)), sdata)
}

test_that("log_lik_tcc() reads the table the fit used, for either response convention", {
  skip_on_cran()
  d <- c(1.234, 0.011, 2.345, 5.987)
  for (case in tcc_postprocess_cases()) {
    prep <- tcc_case_prep(case, d)
    f <- tcc_test_similarity(case$n)
    for (i in seq_len(prep$nobs)) {
      exact <- dtcc(2 * pi * prep$data$Y[i] / case$n, d, f, n_options = case$n, log = TRUE)
      expect_lt(max(abs(log_lik_tcc(i, prep) - exact)), 1e-6)
    }
  }
})

test_that("beyond the table log_lik() never rises with d", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  prep <- tcc_case_prep(tcc_postprocess_cases()$radians, c(6.02, 11))
  log_lik <- vapply(seq_len(prep$nobs), log_lik_tcc, numeric(2), prep = prep)
  expect_lt(max(log_lik[2, ] - log_lik[1, ]), 1e-9)
})

test_that("posterior_predict_tcc() draws signed offsets from the model's pmf", {
  skip_on_cran()
  withr::local_seed(567)
  n <- 20000
  for (case in tcc_postprocess_cases()) {
    half <- case$n / 2
    sims <- posterior_predict_tcc(1, tcc_case_prep(case, rep(1.6, n)))
    expect_true(all(sims > -half & sims <= half & sims == round(sims)))
    p_dist <- dtcc(2 * pi * (0:half) / case$n, 1.6, tcc_test_similarity(case$n),
                   n_options = case$n) * c(1, rep(2, half - 1), 1)
    breaks <- c(-1, 0, 1, 2, 5, 10, 20, half / 2, half)
    expected <- tapply(p_dist, cut(0:half, breaks), sum)
    observed <- table(cut(abs(sims), breaks))
    expect_gt(stats::chisq.test(observed, p = expected / sum(expected))$p.value, 0.001)
    off_axis <- sims[sims != 0 & sims != half]
    expect_equal(mean(off_axis > 0), 0.5, tolerance = 0.05)
  }
})

test_that("pp_simulate.tcc() draws each observation from its own d", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(568)
  case <- tcc_postprocess_cases()$radians
  prep <- tcc_case_prep(case, rep(0, 40))
  prep$dpars$d[, 1:3] <- 8
  prep$dpars$d[, 4:6] <- -1.5
  sims <- pp_simulate(case$model, prep)$error
  expect_identical(dim(sims), c(40L, 6L))
  expect_lt(max(colMeans(abs(sims[, 1:3]))), 3)
  expect_gt(min(colMeans(abs(sims[, 4:6]))), 60)
})

test_that("the pp_check views put the response error on the user's scale", {
  offsets <- c(0, 45, -90, 180)
  checks <- pp_observables(tcc_test_model())$checks
  expect_equal(checks$error$compute(list(error = offsets)), c(0, pi / 4, -pi / 2, pi))
  expect_equal(checks$abs_error$compute(list(error = offsets)), c(0, pi / 4, pi / 2, pi))
  expect_match(checks$error$label, "radians")
  checks <- pp_observables(tcc_postprocess_cases()$bins$model)$checks
  expect_equal(checks$error$compute(list(error = offsets)), offsets)
  expect_match(checks$abs_error$label, "options")
})

test_that("a tcc fit stores its post-processing functions and has no expected response", {
  family <- tcc_mock_fit()$formula$family
  expect_identical(family$log_lik, log_lik_tcc)
  expect_identical(family$posterior_predict, posterior_predict_tcc)
  expect_error(family$posterior_epred(NULL), "not defined for the tcc model")
})

# the kernels run in a fixed_param program over the stanvars bmm generates, as
# the other parity tests do (expose_functions() fails inside the suite)
tcc_stan_lp <- function(model, rows) {
  stanvars <- bmm:::.tcc_stanvars(model, table = "stan")
  r_table <- bmm:::.tcc_table(bmm:::.tcc_similarity(model), bmm:::.tcc_grid(model))
  data_decl <- paste(vapply(stanvars, function(s) if (s$block == "data") s$scode else "", ""),
                     collapse = "\n")
  tdata <- paste(vapply(stanvars, function(s) if (s$block == "tdata") s$scode else "", ""),
                 collapse = "\n")
  funs <- paste(vapply(stanvars, function(s) if (s$block == "functions") s$scode else "", ""),
                collapse = "\n")
  program <- paste0(
    "functions {\n", funs, "\n}\n",
    "data {\n", data_decl, "\n  int<lower=1> N;\n  array[N] int y;\n  vector[N] d;\n",
    "  matrix[tcc_grid_rows, rows(tcc_similarity)] r_tab;\n}\n",
    "transformed data {\n", tdata, "\n}\n",
    "generated quantities {\n",
    "  real table_diff = max(abs(tcc_tab - r_tab));\n",
    "  real lp_runs = tcc_lpmf(y | rep_vector(0, N), d, tcc_tab, tcc_grid_lo, tcc_grid_step);\n",
    "  real lp_runs_r = tcc_lpmf(y | rep_vector(0, N), d, r_tab, tcc_grid_lo, tcc_grid_step);\n",
    "  vector[N] lp;\n",
    "  for (i in 1:N) lp[i] = tcc_lpmf({y[i]} | rep_vector(0, 1), rep_vector(d[i], 1), tcc_tab,\n",
    "                                  tcc_grid_lo, tcc_grid_step);\n",
    "}\n"
  )
  sdata <- lapply(stanvars, function(s) s$sdata)
  sdata <- sdata[!vapply(sdata, is.null, TRUE)]
  fit <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(program))$sample(
    data = c(sdata, list(N = nrow(rows), y = rows$y, d = rows$d, r_tab = r_table)),
    fixed_param = TRUE, chains = 1, iter_sampling = 1, iter_warmup = 0, refresh = 0,
    show_messages = FALSE, sig_figs = 17
  )
  csv <- utils::read.csv(fit$output_files()[1], comment.char = "#", check.names = FALSE)
  # log_lik_tcc() on the same rows, the R twin of the Stan lookup
  prep <- epred_prep(list(d = matrix(rows$d, 1)), c(sdata, list(Y = rows$y)))
  list(table_diff = csv$table_diff, lp_runs = csv$lp_runs, lp_runs_r = csv$lp_runs_r,
       lp = as.numeric(csv[1, paste0("lp.", seq_len(nrow(rows)))]),
       log_lik = vapply(seq_len(nrow(rows)), log_lik_tcc, numeric(1), prep = prep))
}

test_that("the Stan likelihood matches dtcc() on and off the d grid, from either table", {
  skip_on_cran()
  skip_unless_stan_tests()
  # takes several seconds because it compiles a Stan program (ADR 0004, R6)
  model <- tcc_test_model(d_max = 6)
  f <- tcc_test_similarity(360)
  # runs of equal d (the per-cell path) and single rows (the per-trial path)
  rows <- data.frame(
    d = c(rep(1.234, 3), rep(0.011, 2), 2, 2.345, rep(5.987, 4), 4.4, 6),
    y = c(0L, 7L, -180L, 3L, -3L, 0L, 45L, 0L, 1L, -2L, 180L, -90L, 179L)
  )
  out <- tcc_stan_lp(model, rows)
  expect_lt(out$table_diff, 1e-10)
  expect_equal(out$lp_runs, out$lp_runs_r, tolerance = 1e-10)
  expect_equal(out$lp_runs, sum(out$lp), tolerance = 1e-10)
  expect_lt(max(abs(out$lp - dtcc(2 * pi * rows$y / 360, rows$d, f, log = TRUE))), 1e-6)
  expect_lt(max(abs(out$log_lik - out$lp)), 1e-9)
})

test_that("the Stan table stays finite where Phi() underflows, past d = 63", {
  skip_on_cran()
  skip_unless_stan_tests()
  # takes several seconds because it compiles a Stan program and builds the
  # table up to d = 70 in Stan and in R (ADR 0004, R6)
  model <- tcc_test_model(d_max = 70)
  f <- tcc_test_similarity(360)
  rows <- data.frame(d = c(62.9, 63.5, 69.9), y = c(0L, 0L, 3L))
  out <- tcc_stan_lp(model, rows)
  expect_lt(out$table_diff, 1e-9)
  expect_lt(max(abs(out$lp - dtcc(2 * pi * rows$y / 360, rows$d, f, log = TRUE))), 1e-6)
})

test_that("beyond the d grid the Stan likelihood extends the table linearly, never rising above it", {
  skip_on_cran()
  skip_unless_stan_tests()
  model <- tcc_test_model(d_max = 6)
  f <- tcc_test_similarity(360)
  # the target's log P rises with d, the opposite option's falls
  rows <- data.frame(d = c(-0.5, 7.5, 7.5), y = c(0L, 0L, 180L))
  out <- tcc_stan_lp(model, rows)
  h <- 0.02
  val <- function(x, y) dtcc(2 * pi * y / 360, x, f, log = TRUE)
  edge <- function(at, d, y) val(at, y) + (d - at) * (val(at + h, y) - val(at - h, y)) / (2 * h)
  # the last node is d_max + h
  expected <- c(edge(0, -0.5, 0), val(6 + h, 0), edge(6 + h, 7.5, 180))
  expect_lt(max(abs(out$lp - expected)), 1e-9)
  expect_lt(max(abs(out$log_lik - out$lp)), 1e-9)
})
