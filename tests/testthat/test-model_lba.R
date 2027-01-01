# =============================================================================
# Tests for lba model (model-specific tests)
# Distribution function tests are in test-distributions.R
# =============================================================================

# -----------------------------------------------------------------------------
# Model construction tests
# -----------------------------------------------------------------------------

test_that("lba() creates simple model with correct structure", {
  model <- lba(rt = "rt", response = "response", n_choices = 2)

  expect_s3_class(model, "bmmodel")
  expect_s3_class(model, "lba")
  expect_s3_class(model, "lba_simple")
  expect_equal(model$resp_vars$rt, "rt")
  expect_equal(model$resp_vars$response, "response")
  expect_equal(model$other_vars$n_choices, 2L)
  expect_equal(model$version, "simple")
  expect_equal(model$other_vars$distribution, "normal")
})

test_that("lba simple version has correct parameters", {
  model <- lba(rt = "rt", response = "response", n_choices = 4)

  expect_true(all(c("driftc", "drifte", "gap", "sp", "ndt", "s") %in%
                    names(model$parameters)))
  expect_equal(model$other_vars$n_choices, 4L)
})

test_that("lba gamma distribution uses consistent drift parameter names", {
  model <- lba(rt = "rt", response = "response", n_choices = 2,
               distribution = "gamma")

  expect_true(all(c("driftc", "drifte", "gap", "sp", "ndt", "s") %in%
                    names(model$parameters)))
  expect_equal(model$other_vars$distribution, "gamma")
  expect_equal(model$links$driftc, "log")
})

test_that("lba has correct link functions for gap and sp", {
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  expect_equal(model$links$gap, "log")
  expect_equal(model$links$sp, "log")
})

test_that("lba accepts custom links", {
  model <- lba(rt = "rt", response = "response", n_choices = 2,
               links = list(driftc = "log"))
  expect_equal(model$links$driftc, "log")
  expect_equal(model$links$drifte, "identity")
})

test_that("lba refuses a link for a parameter it does not have", {
  expect_error(
    lba(rt = "rt", response = "response", n_choices = 2,
        links = list(typo = "log")),
    "Unrecognized link target\\(s\\): 'typo'"
  )
  expect_warning(
    model <- lba(rt = "rt", response = "response", n_choices = 2,
                 links = list(drifc = "log")),
    "'drifc' read as 'driftc'"
  )
  expect_equal(model$links$driftc, "log")
  expect_false("drifc" %in% names(model$links))
})

test_that("the custom version validates link targets once the formula names them", {
  model <- lba(rt = "rt", response = "response", version = "custom",
               links = list(fast = "log"))
  formula <- bmf(fast ~ 1, slow ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  model <- check_model(model, data = NULL, formula = formula)
  expect_equal(model$links$fast, "log")
  expect_equal(model$links$slow, "identity")
  # a second pass over the checked model must accept the category links
  expect_equal(check_model(model, data = NULL, formula = formula)$links, model$links)

  model <- lba(rt = "rt", response = "response", version = "custom",
               links = list(typo = "log"))
  expect_error(
    check_model(model, data = NULL, formula = formula),
    "Unrecognized link target\\(s\\): 'typo'"
  )
})

test_that("lba errors on invalid n_choices", {
  expect_error(lba(rt = "rt", response = "response", n_choices = 1))
  expect_error(lba(rt = "rt", response = "response", n_choices = 2.5))
})

test_that("lba errors on missing required arguments", {
  expect_error(lba(response = "response", n_choices = 2))
  expect_error(lba(rt = "rt", n_choices = 2))
})

test_that("lba() creates custom model with correct structure", {
  model <- lba(rt = "rt", response = "resp", version = "custom")

  expect_s3_class(model, "lba_custom")
  expect_equal(model$version, "custom")
  expect_null(model$other_vars$n_choices)
})

test_that("lba custom accepts accumulators", {
  model <- lba(rt = "rt", response = "resp", version = "custom",
               accumulators = c(correct = 1, lure = 3))
  expect_equal(model$other_vars$accumulators, c(correct = 1, lure = 3))
})


# -----------------------------------------------------------------------------
# Data validation tests — simple version
# -----------------------------------------------------------------------------

test_that("check_data.lba errors on missing RT variable", {
  dat <- data.frame(response = 1:10)
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  expect_error(check_data(model, dat, bmf(driftc ~ 1)))
})

test_that("check_data.lba errors on NA RT values", {
  dat <- data.frame(rt = c(0.5, NA, 0.6), response = c(1L, 2L, 1L))
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  expect_error(check_data(model, dat, bmf(driftc ~ 1)))
})

test_that("check_data.lba errors on negative RT", {
  dat <- data.frame(rt = c(0.5, -0.1, 0.6), response = c(1L, 2L, 1L))
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  expect_error(check_data(model, dat, bmf(driftc ~ 1)))
})

test_that("check_data.lba warns on RT > 10s", {
  dat <- data.frame(rt = c(0.5, 15, 0.6), response = c(1L, 2L, 1L))
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  expect_warning(check_data(model, dat, bmf(driftc ~ 1)))
})

test_that("check_data.lba_simple errors on out-of-range response", {
  dat <- data.frame(rt = c(0.5, 0.6, 0.7), response = c(1L, 3L, 1L))
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  expect_error(check_data(model, dat, bmf(driftc ~ 1)))
})

test_that("check_data.lba_simple converts factor responses", {
  dat <- data.frame(rt = c(0.5, 0.6, 0.7), response = factor(c(1, 2, 1)))
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  dat2 <- check_data(model, dat, bmf(driftc ~ 1))
  expect_true(is.integer(dat2$response))
})

test_that("check_data.lba_simple creates category columns", {
  dat <- data.frame(rt = c(0.5, 0.6, 0.7, 0.8),
                    response = c(1L, 2L, 3L, 1L))
  model <- lba(rt = "rt", response = "response", n_choices = 3)
  dat2 <- check_data(model, dat, bmf(driftc ~ 1))

  expect_true(".lba_cat" %in% names(dat2))
  expect_true(".lba_n1" %in% names(dat2))
  expect_true(".lba_n2" %in% names(dat2))
  expect_equal(dat2$.lba_cat[1], 1L)
  expect_equal(dat2$.lba_cat[2], 2L)
  expect_equal(dat2$.lba_n1[1], 1L)
  expect_equal(dat2$.lba_n2[1], 2L)
})


# -----------------------------------------------------------------------------
# Data validation tests — custom version
# -----------------------------------------------------------------------------

test_that("check_data.lba_custom maps character responses", {
  dat <- data.frame(rt = c(0.5, 0.6, 0.7),
                    response = c("correct", "wrong", "correct"))
  model <- lba(rt = "rt", response = "response", version = "custom")
  model$other_vars$resp_cats <- c("correct", "wrong")
  dat2 <- check_data(model, dat, bmf(correct ~ 1))
  expect_equal(dat2$.lba_cat[1], 1L)
  expect_equal(dat2$.lba_cat[2], 2L)
})

test_that("check_data.lba_custom errors on missing formula category", {
  dat <- data.frame(rt = c(0.5, 0.6), response = c("correct", "unknown"))
  model <- lba(rt = "rt", response = "response", version = "custom")
  model$other_vars$resp_cats <- c("correct", "wrong")
  expect_error(check_data(model, dat, bmf(correct ~ 1)))
})


# -----------------------------------------------------------------------------
# check_model tests — custom version
# -----------------------------------------------------------------------------

test_that("check_model.lba_custom discovers category params from formula", {
  model <- lba(rt = "rt", response = "response", version = "custom")
  formula <- bmf(fast ~ 1, slow ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  model <- check_model(model, data = NULL, formula = formula)

  expect_equal(model$other_vars$resp_cats, c("fast", "slow"))
  expect_true("fast" %in% names(model$parameters))
  expect_true("slow" %in% names(model$parameters))
})

test_that("check_model.lba_custom errors on Stan reserved words", {
  model <- lba(rt = "rt", response = "response", version = "custom")
  formula <- bmf(void ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  expect_error(check_model(model, data = NULL, formula = formula))
})

test_that("check_model.lba_custom errors on category names ending in numbers", {
  model <- lba(rt = "rt", response = "response", version = "custom")
  formula <- bmf(correct ~ 1, error1 ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)

  expect_error(
    check_model(model, data = NULL, formula = formula),
    "cannot end in a number"
  )
})

test_that("check_model.lba_custom errors on category names containing underscores", {
  model <- lba(rt = "rt", response = "response", version = "custom")
  formula <- bmf(correct ~ 1, error_a ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)

  expect_error(
    check_model(model, data = NULL, formula = formula),
    "cannot contain underscores"
  )
})


# -----------------------------------------------------------------------------
# Formula conversion tests
# -----------------------------------------------------------------------------

test_that("bmf2bf.lba_simple creates correct formula", {
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  bf <- bmf2bf(model, bmf(driftc ~ 1))
  expect_true(grepl("vint\\(.lba_cat, .lba_n1, .lba_n2\\)", deparse(bf$formula)))
})

test_that("bmf2bf.lba_custom creates correct formula", {
  model <- lba(rt = "rt", response = "response", version = "custom")
  model$other_vars$resp_cats <- c("a", "b", "c")
  bf <- bmf2bf(model, bmf(a ~ 1))
  expect_true(grepl("vint\\(.lba_cat, .lba_n1, .lba_n2, .lba_n3\\)",
                    deparse(bf$formula)))
})


# -----------------------------------------------------------------------------
# Stan code generation tests
# -----------------------------------------------------------------------------

test_that("Stan code for normal LBA contains expected elements", {
  code <- bmm:::.lba_stan_code("lba_normal_simple", c("driftc", "drifte"), "normal")
  expect_true(grepl("lba_normal_single_lpdf", code))
  expect_true(grepl("lba_normal_single_lccdf", code))
  expect_true(grepl("lba_log_clip", code))
  # single-pass race replaces the lba_race_loglik helper
  expect_false(grepl("lba_race_loglik", code))
  expect_true(grepl("lba_reps", code))
  expect_false(grepl("Phi_approx", code))
  # its Stan gradient is an approximation whose error the density magnifies
  expect_false(grepl("std_normal_lcdf", code))
})

test_that("Stan code for gamma LBA contains expected elements", {
  code <- bmm:::.lba_stan_code("lba_gamma_simple", c("driftc", "drifte"), "gamma")
  dat <- rlba(10, drift = c(2, 3), gap = 0.5, sp = 0.5, ndt = 0.2,
              distribution = "gamma")
  config <- configure_model(
    lba(rt = "rt", response = "response", n_choices = 2,
        distribution = "gamma"),
    dat,
    bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  )
  expect_true(grepl("lba_gamma_single_lpdf", code))
  expect_true(grepl("gamma_lcdf", code))
  expect_false(config$formula$family$loop)
})

test_that("Stan code for lognormal LBA contains expected elements", {
  code <- bmm:::.lba_stan_code("lba_lognormal_simple", c("driftc", "drifte"), "lognormal")
  expect_true(grepl("lba_lognormal_single_lpdf", code))
  # as for the normal drifts, its Stan gradient is an approximation
  expect_false(grepl("std_normal_lcdf", code))
  expect_true(grepl("log_diff_exp", code))
  expect_false(grepl("Phi_approx", code))
})

test_that("LBA generated Stan code uses vectorized custom likelihoods", {
  # unseeded, one draw in fifty (P = 0.82^20) has no error response and the custom
  # version then warns that 'wrong' is not in the data
  withr::local_seed(1)
  dat <- rlba(n = 20, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
  simple_model <- lba(rt = "rt", response = "response", n_choices = 2)
  simple_formula <- bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  simple_code <- stancode(simple_formula, data = dat, model = simple_model,
                          backend = "cmdstanr")

  expect_true(grepl(
    "target \\+= lba_normal_simple_lpdf\\(Y \\| mu, driftc, drifte, gap, sp, ndt, s, vint1, vint2, vint3\\);",
    simple_code
  ))
  expect_false(grepl(
    "for \\(n in 1:N\\) \\{\\s+target \\+= lba_normal_simple_lpdf",
    simple_code,
    perl = TRUE
  ))

  dat$response <- ifelse(dat$response == 1, "correct", "wrong")
  custom_model <- lba(rt = "rt", response = "response", version = "custom")
  custom_formula <- bmf(correct ~ 1, wrong ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  custom_code <- stancode(custom_formula, data = dat, model = custom_model,
                          backend = "cmdstanr")

  expect_true(grepl("target \\+= lba_normal_custom_lpdf\\(Y \\|", custom_code))
  expect_false(grepl(
    "for \\(n in 1:N\\) \\{\\s+target \\+= lba_normal_custom_lpdf",
    custom_code,
    perl = TRUE
  ))
})

test_that("the vectorized family slices its vars only where brms really threads", {
  dat <- rlba(n = 20, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  formula <- bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  model <- check_model(model, dat, formula)
  dat <- check_data(model, dat, formula)
  family_vars <- function() configure_model(model, dat, formula)$formula$family$vars

  expect_equal(family_vars(), c("vint1", "vint2", "vint3"))

  withr::with_options(list(brms.threads = brms::threading(2)), {
    expect_equal(family_vars(), paste0("vint", 1:3, "[start:end]"))
  })
  # brms compiles threading(force = TRUE) with threads but emits the serial
  # likelihood, where start/end do not exist
  withr::with_options(list(brms.threads = brms::threading(2, force = TRUE)), {
    expect_equal(family_vars(), c("vint1", "vint2", "vint3"))
  })
  withr::with_options(list(brms.threads = brms::threading(NULL)), {
    expect_equal(family_vars(), c("vint1", "vint2", "vint3"))
  })
})

test_that("the custom version slices every vint column when threading", {
  dat <- rlba(n = 99, drift = c(3, 2, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
  dat$response <- c("fast", "mid", "slow")[dat$response]
  model <- lba(rt = "rt", response = "response", version = "custom",
               accumulators = c(fast = 1, mid = 2, slow = 3))
  formula <- bmf(fast ~ 1, mid ~ 1, slow ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  model <- check_model(model, dat, formula)
  dat <- check_data(model, dat, formula)

  withr::local_options(brms.threads = brms::threading(2))
  config <- configure_model(model, dat, formula)
  expect_equal(config$formula$family$vars, paste0("vint", 1:4, "[start:end]"))
})

test_that("stancode emits thread-safe slicing when threads is passed", {
  skip_on_cran()

  dat <- rlba(n = 100, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  formula <- bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  serial_call <- paste0(
    "lba_normal_simple_lpdf(Y | mu, driftc, drifte, gap, sp, ndt, ",
    "s, vint1, vint2, vint3);"
  )

  code <- stancode(formula, dat, model = model, backend = "cmdstanr")
  expect_true(grepl(serial_call, code, fixed = TRUE))

  threaded <- stancode(formula, dat, model = model, backend = "cmdstanr",
                       threads = brms::threading(2))
  expect_true(grepl(
    paste0("lba_normal_simple_lpdf(Y[start:end] | mu, driftc, drifte, gap, ",
           "sp, ndt, s, vint1[start:end], vint2[start:end], ",
           "vint3[start:end]);"),
    threaded, fixed = TRUE
  ))
  expect_true(grepl("reduce_sum", threaded))

  # force = TRUE: brms keeps the serial likelihood, so sliced vars would
  # reference an undefined start/end and the model would not compile
  forced <- stancode(formula, dat, model = model, backend = "cmdstanr",
                     threads = brms::threading(2, force = TRUE))
  expect_true(grepl(serial_call, forced, fixed = TRUE))
  expect_false(grepl("start:end", forced, fixed = TRUE))

  # an explicit threads = NULL overrides a global option, as in brms
  withr::local_options(brms.threads = brms::threading(2))
  unthreaded <- stancode(formula, dat, model = model, backend = "cmdstanr",
                         threads = NULL)
  expect_true(grepl(serial_call, unthreaded, fixed = TRUE))
})


# -----------------------------------------------------------------------------
# Mock integration tests
# -----------------------------------------------------------------------------

test_that("lba normal simple version runs with mock backend (2-choice)", {
  dat <- rlba(n = 100, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  formula <- bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  expect_silent(
    bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE)
  )
})

test_that("lba normal simple version runs with mock backend (4-choice)", {
  dat <- rlba(n = 100, drift = c(3, 1.5, 1, 0.8), gap = 0.5, sp = 0.5, ndt = 0.2)
  model <- lba(rt = "rt", response = "response", n_choices = 4)
  formula <- bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  expect_silent(
    bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE)
  )
})

test_that("lba gamma simple version runs with mock backend", {
  skip_on_cran() # at the 0.4 s line in CRAN mode (ADR 0004, R10)
  dat <- rlba(n = 100, drift = c(2, 3), gap = 0.5, sp = 0.5, ndt = 0.2,
              distribution = "gamma")
  model <- lba(rt = "rt", response = "response", n_choices = 2,
               distribution = "gamma")
  formula <- bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  expect_silent(
    bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE)
  )
})

test_that("lba lognormal simple version runs with mock backend", {
  skip_on_cran() # at the 0.4 s line in CRAN mode (ADR 0004, R10)
  dat <- rlba(n = 100, drift = c(0.5, 0.3), gap = 0.5, sp = 0.5, ndt = 0.2,
              distribution = "lognormal")
  model <- lba(rt = "rt", response = "response", n_choices = 2,
               distribution = "lognormal")
  formula <- bmf(driftc ~ 1, drifte ~ 1, gap = -0.5, sp ~ 1, ndt ~ 1)
  expect_silent(
    bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE)
  )
})

test_that("lba custom version runs with mock backend", {
  dat <- rlba(n = 100, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
  dat$response <- ifelse(dat$response == 1, "correct", "wrong")
  model <- lba(rt = "rt", response = "response", version = "custom")
  formula <- bmf(correct ~ 1, wrong ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  expect_silent(
    bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE)
  )
})

test_that("lba simple with predictor runs with mock backend", {
  dat <- rlba(n = 200, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
  dat$cond <- rep(c("a", "b"), each = 100)
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  formula <- bmf(driftc ~ cond, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  expect_no_error(
    suppressWarnings(
      bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE)
    )
  )
})

test_that("prior_info() omits the technical mu of the LBA family", {
  dat <- rlba(n = 60, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  formula <- bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  fit <- bmm(formula, dat, model, backend = "mock", mock_fit = 1, rename = FALSE)

  out <- prior_info(fit)
  expect_false("mu" %in% out$parameter)
  expect_true(all(c("driftc", "drifte", "gap", "sp", "ndt") %in% out$parameter))
})


# -----------------------------------------------------------------------------
# Posterior methods (brms contract: every draw of one observation in one call)
# -----------------------------------------------------------------------------

# A brmsprep with ndraws draws for one 2-choice observation whose starting
# point sits on both sides of the A ~ 0 branch of every kernel
lba_fake_prep <- function(distribution, driftc, drifte, sp, rt = 0.6,
                          response = 2L, gap = 0.5, ndt = 0.2, s = 1) {
  ndraws <- length(sp)
  structure(
    list(
      ndraws = ndraws, nobs = 1L,
      dpars = list(
        driftc = matrix(driftc, ndraws, 1), drifte = matrix(drifte, ndraws, 1),
        gap = matrix(gap, ndraws, 1), sp = matrix(sp, ndraws, 1),
        ndt = matrix(ndt, ndraws, 1), s = matrix(s, ndraws, 1)
      ),
      data = list(Y = rt, vint1 = response, vint2 = 1L, vint3 = 1L),
      family = list(name = paste0("lba_", distribution, "_simple"),
                    dpars = c("mu", "driftc", "drifte", "gap", "sp", "ndt", "s"))
    ),
    class = "brmsprep"
  )
}

test_that("log_lik evaluates all draws of an observation in one call", {
  drifts <- list(normal = c(3, 1.5), gamma = c(2, 3), lognormal = c(0.5, 0.3))
  sp <- c(1e-12, 0.3, 0.5)
  for (dist in names(drifts)) {
    d <- drifts[[dist]]
    prep <- lba_fake_prep(dist, driftc = d[1] + c(0, 0.2, -0.2),
                          drifte = d[2] + c(0, 0.1, -0.1), sp = sp)
    ll <- log_lik_lba_simple(1L, prep)
    expect_length(ll, 3)
    one_at_a_time <- vapply(1:3, function(k) {
      dlba(0.6, 2L, drift = c(d[1] + c(0, 0.2, -0.2)[k], d[2] + c(0, 0.1, -0.1)[k]),
           gap = 0.5, sp = sp[k], ndt = 0.2, distribution = dist, log = TRUE)
    }, numeric(1))
    expect_equal(ll, one_at_a_time, tolerance = 1e-10, info = dist)
  }
})

test_that("log_lik returns -Inf for draws whose ndt exceeds the response time", {
  prep <- lba_fake_prep("normal", driftc = 3, drifte = 1.5, sp = c(0.3, 0.3),
                        ndt = c(0.2, 0.7))
  ll <- log_lik_lba_simple(1L, prep)
  expect_true(is.finite(ll[1]))
  expect_equal(ll[2], -Inf)
})


# -----------------------------------------------------------------------------
# Distribution function tests (dlba/rlba/plba use gap+sp interface)
# -----------------------------------------------------------------------------

test_that("dlba returns positive densities for valid inputs", {
  d <- dlba(c(0.5, 0.6), c(1, 2), drift = c(3, 1.5),
            gap = 0.5, sp = 0.5, ndt = 0.2)
  expect_true(all(d > 0))
})

test_that("rlba returns valid data.frame", {
  dat <- rlba(100, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
  expect_s3_class(dat, "data.frame")
  expect_true(all(c("rt", "response") %in% names(dat)))
  expect_true(all(dat$rt > 0.2))
  expect_true(all(dat$response %in% 1:2))
})

test_that("plba is monotonically increasing", {
  rts <- seq(0.3, 1, by = 0.1)
  p <- plba(rts, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
  expect_true(all(diff(p) >= 0))
})

test_that("dlba matches rtdists for normal distribution", {
  skip_if_not_installed("rtdists")
  withr::local_seed(42)
  # rtdists: A = 0.5, b = 1 -> sp = A = 0.5, gap = b - A = 0.5
  ref <- rtdists::rLBA(5, A = 0.5, b = 1, t0 = 0.3,
                       mean_v = c(3, 1.5), sd_v = c(1, 1),
                       distribution = "norm")
  bmm_d <- dlba(ref$rt, ref$response, drift = c(3, 1.5),
                gap = 0.5, sp = 0.5, ndt = 0.3, distribution = "normal")
  rtd_d <- rtdists::dLBA(ref$rt, ref$response, A = 0.5, b = 1, t0 = 0.3,
                         mean_v = c(3, 1.5), sd_v = c(1, 1),
                         distribution = "norm", silent = TRUE)
  expect_equal(bmm_d, rtd_d, tolerance = 1e-10)
})

test_that("dlba matches rtdists for gamma distribution", {
  skip_if_not_installed("rtdists")
  withr::local_seed(42)
  ref <- rtdists::rLBA(5, A = 0.5, b = 1, t0 = 0.3,
                       shape_v = c(2, 3), rate_v = c(1, 1),
                       distribution = "gamma")
  bmm_d <- dlba(ref$rt, ref$response, drift = c(2, 3),
                gap = 0.5, sp = 0.5, ndt = 0.3, s = 1,
                distribution = "gamma")
  rtd_d <- rtdists::dLBA(ref$rt, ref$response, A = 0.5, b = 1, t0 = 0.3,
                         shape_v = c(2, 3), rate_v = c(1, 1),
                         distribution = "gamma", silent = TRUE)
  expect_equal(bmm_d, rtd_d, tolerance = 1e-10)
})

test_that("dlba matches rtdists for lognormal distribution", {
  skip_if_not_installed("rtdists")
  withr::local_seed(42)
  ref <- rtdists::rLBA(5, A = 0.5, b = 1, t0 = 0.3,
                       meanlog_v = c(0.5, 0.3), sdlog_v = c(1, 1),
                       distribution = "lnorm")
  bmm_d <- dlba(ref$rt, ref$response, drift = c(0.5, 0.3),
                gap = 0.5, sp = 0.5, ndt = 0.3, s = 1,
                distribution = "lognormal")
  rtd_d <- rtdists::dLBA(ref$rt, ref$response, A = 0.5, b = 1, t0 = 0.3,
                         meanlog_v = c(0.5, 0.3), sdlog_v = c(1, 1),
                         distribution = "lnorm", silent = TRUE)
  expect_equal(bmm_d, rtd_d, tolerance = 1e-10)
})

test_that(".check_lba_args catches invalid inputs", {
  expect_error(dlba(0.5, 1, drift = c(3, 1.5), gap = -1, sp = 0.3,
                    ndt = 0.2))
  expect_error(dlba(0.5, 1, drift = c(3, 1.5), gap = 0.5, sp = -0.1,
                    ndt = 0.2))
  expect_error(dlba(0.5, 1, drift = c(3, 1.5), gap = 0.5, sp = 0.3,
                    ndt = -1))
  expect_error(dlba(0.5, 1, drift = c(3, 1.5), gap = 0.5, sp = 0.3,
                    ndt = 0.2, s = 0))
})


# -----------------------------------------------------------------------------
# Density / rlba / pp_simulate joint-distribution consistency (Stage 3)
# -----------------------------------------------------------------------------

test_that("dlba integrates to 1 over rt and responses for every distribution", {
  gap <- 0.5; sp <- 0.3; ndt <- 0.2
  cases <- list(
    list(distribution = "normal", drift = c(3, 1.5)),
    list(distribution = "normal", drift = c(-0.5, 2)),
    list(distribution = "gamma", drift = c(2, 3)),
    list(distribution = "lognormal", drift = c(0.5, 0.3)),
    list(distribution = "lognormal", drift = c(-0.5, 0.3))
  )
  for (case in cases) {
    K <- length(case$drift)
    total <- sum(vapply(seq_len(K), function(resp) {
      stats::integrate(function(rt) {
        dlba(rt, resp, drift = case$drift, gap = gap, sp = sp, ndt = ndt,
             distribution = case$distribution)
      }, lower = ndt, upper = Inf, rel.tol = 1e-9, subdivisions = 500L)$value
    }, numeric(1)))
    expect_equal(total, 1, tolerance = 1e-6, label = case$distribution)
  }
})

test_that("rlba reproduces its own choice probability", {
  withr::local_seed(123)
  n <- 20000
  drift <- c(3, 1.5); gap <- 0.5; sp <- 0.5; ndt <- 0.2
  dat <- rlba(n, drift = drift, gap = gap, sp = sp, ndt = ndt)
  p_hat <- mean(dat$response == 2)
  p_true <- stats::integrate(
    function(rt) dlba(rt, 2, drift = drift, gap = gap, sp = sp, ndt = ndt),
    lower = ndt, upper = Inf, rel.tol = 1e-10
  )$value
  se <- sqrt(p_true * (1 - p_true) / n)
  expect_lt(abs(p_hat - p_true), 4 * se)
})

test_that("rlba() follows dlba() and plba() when the mean drifts are far below zero", {
  # a sampler that redraws until the drift is positive hangs here; fail the test instead
  withr::local_seed(349)
  setTimeLimit(elapsed = 20, transient = TRUE)
  withr::defer(setTimeLimit(elapsed = Inf))
  n <- 20000
  drift <- c(-8, -6); gap <- 0.5; sp <- 0.5; ndt <- 0.2
  dat <- rlba(n, drift = drift, gap = gap, sp = sp, ndt = ndt)
  expect_true(all(is.finite(dat$rt) & dat$rt > ndt))

  p_true <- stats::integrate(
    function(rt) dlba(rt, 2, drift = drift, gap = gap, sp = sp, ndt = ndt),
    lower = ndt, upper = Inf, rel.tol = 1e-10
  )$value
  expect_lt(abs(mean(dat$response == 2) - p_true), 4 * sqrt(p_true * (1 - p_true) / n))

  q <- c(2, 4, 10)
  cdf <- plba(q, drift = drift, gap = gap, sp = sp, ndt = ndt)
  expect_true(all(abs(vapply(q, function(x) mean(dat$rt <= x), numeric(1)) - cdf) <
                    4 * sqrt(cdf * (1 - cdf) / n)))
})

# Phi(v / s) nears the smallest double at 37 SDs below zero. The reference is the
# mean over the start point k of P(d < (b - k) / t | d > 0), from log tails
test_that("plba() follows its definition when the mean drift is 30 to 60 SDs below zero", {
  survivor <- function(t, v, gap, sp, s) {
    stats::integrate(function(k) {
      -expm1(stats::pnorm(((gap + sp - k) / t - v) / s, lower.tail = FALSE, log.p = TRUE) -
               stats::pnorm(v / s, log.p = TRUE))
    }, 0, sp, rel.tol = 1e-10)$value / sp
  }
  cases <- expand.grid(t = c(30, 300), v = c(-15.5, -18.45, -20, -30), sp = c(1e-8, 1e-3, 0.4))
  for (i in seq_len(nrow(cases))) {
    x <- cases[i, ]
    expect_equal(
      plba(x$t, drift = x$v, gap = 0.01, sp = x$sp, ndt = 0, s = 0.5, lower.tail = FALSE),
      survivor(x$t, x$v, gap = 0.01, sp = x$sp, s = 0.5),
      tolerance = 1e-8, info = paste(x, collapse = " ")
    )
  }
})

test_that("rlba() draws the drift rates with the SD s", {
  withr::local_seed(349)
  n <- 20000
  dat <- rlba(n, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2, s = 2)
  q <- c(0.35, 0.5, 0.8)
  cdf <- plba(q, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2, s = 2)
  expect_true(all(abs(vapply(q, function(x) mean(dat$rt <= x), numeric(1)) - cdf) <
                    4 * sqrt(cdf * (1 - cdf) / n)))
})

test_that("pp_simulate() draws rt and response jointly for the simple version", {
  withr::local_seed(11)
  n_draws <- 20000
  driftc <- 3; drifte <- 1.5; gap <- 0.5; sp <- 0.5; ndt <- 0.2
  prep <- lba_fake_prep("normal", driftc = driftc, drifte = drifte,
                        sp = rep(sp, n_draws), gap = gap, ndt = ndt)
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  sims <- pp_simulate(model, prep)

  drift <- c(driftc, drifte)
  p_resp2 <- mean(sims$response == 2)
  p_fast <- mean(sims$rt < 0.5)
  p_joint <- mean(sims$response == 2 & sims$rt < 0.5)

  int_resp2 <- stats::integrate(
    function(rt) dlba(rt, 2, drift = drift, gap = gap, sp = sp, ndt = ndt),
    ndt, Inf, rel.tol = 1e-10
  )$value
  int_fast <- sum(vapply(1:2, function(r) {
    stats::integrate(
      function(rt) dlba(rt, r, drift = drift, gap = gap, sp = sp, ndt = ndt),
      ndt, 0.5, rel.tol = 1e-10
    )$value
  }, numeric(1)))
  int_joint <- stats::integrate(
    function(rt) dlba(rt, 2, drift = drift, gap = gap, sp = sp, ndt = ndt),
    ndt, 0.5, rel.tol = 1e-10
  )$value

  se <- function(p) sqrt(p * (1 - p) / n_draws)
  expect_lt(abs(p_resp2 - int_resp2), 4 * se(int_resp2))
  expect_lt(abs(p_fast - int_fast), 4 * se(int_fast))
  expect_lt(abs(p_joint - int_joint), 4 * se(int_joint))
})

test_that("pp_simulate() draws rt and response jointly for the custom version", {
  withr::local_seed(12)
  n_draws <- 20000
  va <- 2; vb <- 1.2; gap <- 0.5; sp <- 0.5; ndt <- 0.2
  model <- check_model(
    lba(rt = "rt", response = "response", version = "custom",
        accumulators = c(a = 1, z = 2)),
    NULL, bmf(a ~ 1, z ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  )
  prep <- structure(
    list(
      ndraws = n_draws, nobs = 1L,
      dpars = list(
        a = matrix(va, n_draws, 1), z = matrix(vb, n_draws, 1),
        gap = matrix(gap, n_draws, 1), sp = matrix(sp, n_draws, 1),
        ndt = matrix(ndt, n_draws, 1), s = matrix(1, n_draws, 1)
      ),
      data = list(vint2 = 1L, vint3 = 2L)
    ),
    class = "brmsprep"
  )
  sims <- pp_simulate(model, prep)
  p_b <- mean(sims$response == 2)

  drift <- c(va, vb, vb)
  int_b <- sum(vapply(2:3, function(r) {
    stats::integrate(
      function(rt) dlba(rt, r, drift = drift, gap = gap, sp = sp, ndt = ndt),
      ndt, Inf, rel.tol = 1e-10
    )$value
  }, numeric(1)))
  se <- sqrt(int_b * (1 - int_b) / n_draws)
  expect_lt(abs(p_b - int_b), 4 * se)
})


# -----------------------------------------------------------------------------
# posterior_epred (#475 contract: the mean of what posterior_predict simulates)
# -----------------------------------------------------------------------------

# the lognormal and gamma races have a finite RT variance, so a Monte-Carlo
# mean settles; the K = 2 normal race does not (see .lba_posterior_epred())
test_that("posterior_epred_lba_simple() is the mean RT posterior_predict_lba_simple() simulates", {
  withr::local_seed(475)
  n_draws <- 40000
  cases <- list(
    list(dist = "lognormal", driftc = 0.8, drifte = 0.2),
    list(dist = "gamma", driftc = 6, drifte = 4)
  )
  for (case in cases) {
    one <- lba_fake_prep(case$dist, case$driftc, case$drifte, sp = 0.4)
    many <- lba_fake_prep(case$dist, case$driftc, case$drifte, sp = rep(0.4, n_draws))
    epred <- posterior_epred_lba_simple(one)[1, 1]
    mc <- mean(posterior_predict_lba_simple(1, many))
    expect_lt(abs(mc / epred - 1), 0.01, label = case$dist)
  }
})

test_that("posterior_epred_lba_custom() is the mean RT of its race", {
  withr::local_seed(476)
  n_draws <- 40000
  prep <- function(n) {
    structure(
      list(
        ndraws = n, nobs = 1L,
        dpars = list(
          a = matrix(0.8, n, 1), b = matrix(0.3, n, 1),
          gap = matrix(0.5, n, 1), sp = matrix(0.4, n, 1),
          ndt = matrix(0.2, n, 1), s = matrix(1, n, 1)
        ),
        data = list(Y = 0.7, vint1 = 1L, vint2 = 1L, vint3 = 2L),
        family = list(name = "lba_lognormal_custom",
                      dpars = c("mu", "a", "b", "gap", "sp", "ndt", "s"))
      ),
      class = "brmsprep"
    )
  }
  epred <- posterior_epred_lba_custom(prep(1))[1, 1]
  mc <- mean(posterior_predict_lba_custom(1, prep(n_draws)))
  expect_lt(abs(mc / epred - 1), 0.01)
})

test_that("posterior_epred_lba_simple() returns one column per observation", {
  ndraws <- 3
  nobs <- 2
  dpars <- list(
    driftc = matrix(c(2.5, 3, 3.5, 2, 2.2, 4), ndraws, nobs),
    drifte = matrix(c(1, 1.5, 0.5, 1.2, 0.8, 1), ndraws, nobs),
    gap = matrix(c(0.5, 0.6, 0.4, 0.5, 0.7, 0.45), ndraws, nobs),
    sp = matrix(c(0.4, 0.3, 0.5, 0.35, 0.4, 0.6), ndraws, nobs),
    ndt = matrix(c(0.2, 0.25, 0.15, 0.3, 0.2, 0.22), ndraws, nobs),
    s = matrix(1, ndraws, nobs)
  )
  family <- list(name = "lba_normal_simple",
                 dpars = c("mu", "driftc", "drifte", "gap", "sp", "ndt", "s"))
  data <- list(Y = c(0.6, 0.8), vint1 = c(1L, 2L), vint2 = c(1L, 1L), vint3 = c(1L, 3L))
  make_prep <- function(dpars, data, ndraws, nobs) {
    structure(list(ndraws = ndraws, nobs = nobs, dpars = dpars, data = data, family = family),
              class = "brmsprep")
  }
  out <- posterior_epred_lba_simple(make_prep(dpars, data, ndraws, nobs))
  expect_equal(dim(out), c(ndraws, nobs))
  by_cell <- matrix(NA_real_, ndraws, nobs)
  for (d in seq_len(ndraws)) {
    for (i in seq_len(nobs)) {
      cell <- lapply(dpars, function(x) x[d, i, drop = FALSE])
      by_cell[d, i] <- posterior_epred_lba_simple(
        make_prep(cell, lapply(data, `[`, i), 1L, 1L)
      )[1, 1]
    }
  }
  # the survivor integral stops once every draw's integrand is below 1e-7, so
  # a cell evaluated alongside slower draws may run one decade further
  expect_equal(out, by_cell, tolerance = 1e-6)
})

test_that("both lba versions store their posterior_epred in the family", {
  dat <- rlba(n = 20, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
  fit <- bmm(bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1), dat,
             lba(rt = "rt", response = "response", n_choices = 2),
             backend = "mock", mock_fit = 1, rename = FALSE)
  expect_identical(fit$formula$family$posterior_epred, posterior_epred_lba_simple)

  dat$response <- ifelse(dat$response == 1, "hit", "miss")
  fit <- bmm(bmf(hit ~ 1, miss ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1), dat,
             lba(rt = "rt", response = "response", version = "custom"),
             backend = "mock", mock_fit = 1, rename = FALSE)
  expect_identical(fit$formula$family$posterior_epred, posterior_epred_lba_custom)
})


# -----------------------------------------------------------------------------
# posterior_epred integral (race_expected_time() over race_time_range())
# -----------------------------------------------------------------------------

# the normal race decays like 1/t^2, so its mean rests on a long tail that the
# searched range has to reach
test_that("the posterior_epred integral matches quadrature for every drift distribution", {
  drifts <- list(normal = c(3, 1.5), gamma = c(2, 3), lognormal = c(0.5, 0.3))
  for (dist in names(drifts)) {
    drift <- drifts[[dist]]
    log_surv <- function(t) {
      matrix(.lba_lsurv_single(t, drift[1], 1, 0.5, 1, dist) +
               .lba_lsurv_single(t, drift[2], 1, 0.5, 1, dist), nrow = 1)
    }
    range <- race_time_range(log_surv)
    reference <- range[1] + stats::integrate(
      function(u) exp(as.vector(log_surv(exp(u))) + u), log(range[1]), log(range[2]),
      rel.tol = 1e-12, abs.tol = 0, subdivisions = 5000L
    )$value
    expect_equal(race_expected_time(log_surv, range[1], range[2]), reference,
                 tolerance = 1e-5, label = dist)
  }
})

# a slow normal race (drift 0.5 each, gap 1) keeps so much mass beyond 10 s that
# a fixed search range of c(1e-3, 10) would be off by about 2 %
test_that("posterior_epred_lba_simple() reaches the tail of a slow race", {
  prep <- structure(list(
    ndraws = 1L, nobs = 1L,
    dpars = list(driftc = matrix(0.5, 1, 1), drifte = matrix(0.5, 1, 1),
                 gap = matrix(1, 1, 1), sp = matrix(0.1, 1, 1),
                 ndt = matrix(0.2, 1, 1), s = matrix(1, 1, 1)),
    data = list(Y = 1, vint1 = 1L, vint2 = 1L, vint3 = 1L),
    family = list(dpars = c("mu", "driftc", "drifte", "gap", "sp", "ndt", "s"),
                  name = "lba_normal_simple")
  ), class = "brmsprep")
  log_surv <- function(t) {
    matrix(.lba_lsurv_single(t, 0.5, 1.1, 0.1, 1, "normal") +
             .lba_lsurv_single(t, 0.5, 1.1, 0.1, 1, "normal"), nrow = 1)
  }
  reference <- 0.2 + stats::integrate(
    function(u) exp(as.vector(log_surv(exp(u))) + u), log(1e-6), log(1e8),
    rel.tol = 1e-10, abs.tol = 0, subdivisions = 5000L
  )$value
  expect_equal(posterior_epred_lba_simple(prep)[1, 1], reference, tolerance = 1e-4)
})

lba_custom_epred_prep <- function(n_left, n_right) {
  nobs <- length(n_left)
  cell <- function(x) matrix(x, 2, nobs)
  structure(list(
    ndraws = 2L, nobs = nobs,
    dpars = list(left = cell(3), right = cell(1.5), gap = cell(0.5), sp = cell(0.5),
                 ndt = cell(0.2), s = cell(1)),
    data = list(Y = rep(0.6, nobs), vint1 = rep(1L, nobs), vint2 = n_left, vint3 = n_right),
    family = list(dpars = c("mu", "left", "right", "gap", "sp", "ndt", "s"),
                  name = "lba_normal_custom")
  ), class = "brmsprep")
}

# a single normal-drift accumulator has no finite mean, so its expected
# response time is Inf in every draw
test_that("posterior_epred_lba_custom() returns Inf and warns once for a lone accumulator", {
  prep <- lba_custom_epred_prep(n_left = c(1L, 1L, 1L), n_right = c(0L, 1L, 0L))
  warnings <- testthat::capture_warnings(out <- posterior_epred_lba_custom(prep))
  expect_length(warnings, 1)
  expect_match(warnings, "2 observation(s)", fixed = TRUE)
  expect_match(warnings, "posterior_predict()", fixed = TRUE)
  expect_equal(out[, c(1, 3)], matrix(Inf, 2, 2))
  expect_true(all(is.finite(out[, 2])))
  finite_only <- lba_custom_epred_prep(n_left = 1L, n_right = 1L)
  expect_identical(out[, 2], posterior_epred_lba_custom(finite_only)[, 1])
  # a fixed s may reach the prep as one number
  prep$dpars$s <- 1
  expect_identical(suppressWarnings(posterior_epred_lba_custom(prep)), out)
})

# the survivor of a gamma race decays like t^-k for k the sum of its shapes, so
# its mean is infinite for k <= 1: the two draws have k = 1 and 1.2 on the first
# observation, and 2 * 0.4 + 0.1 and 2 * 0.6 + 0.1 on the second
test_that("posterior_epred_lba_custom() returns Inf for the draws whose gamma shapes sum to at most 1", {
  prep <- lba_custom_epred_prep(n_left = c(1L, 2L), n_right = c(0L, 1L))
  prep$family$name <- "lba_gamma_custom"
  prep$dpars$left <- matrix(c(1, 1.2, 0.4, 0.6), 2, 2)
  prep$dpars$right[] <- 0.1
  warnings <- testthat::capture_warnings(out <- posterior_epred_lba_custom(prep))
  expect_length(warnings, 1)
  expect_match(warnings, "2 observation(s)", fixed = TRUE)
  expect_identical(is.infinite(out), matrix(c(TRUE, FALSE, TRUE, FALSE), 2, 2))
})

# a lone accumulator finishes at ndt + (b - k) / d, so its mean is ndt plus
# gap + sp / 2 times E[1 / d]. A gamma shape of 1.2 puts 4 % of it beyond 1e7 s
test_that("posterior_epred_lba_custom() is the closed-form mean of a lone accumulator", {
  cases <- list(
    gamma = list(drift = c(1.2, 3), mean_inverse = 2 / (c(1.2, 3) - 1)),
    lognormal = list(drift = c(-1, 0.5), mean_inverse = exp(-c(-1, 0.5) + 2^2 / 2))
  )
  for (dist in names(cases)) {
    prep <- lba_custom_epred_prep(n_left = 1L, n_right = 0L)
    prep$family$name <- paste0("lba_", dist, "_custom")
    prep$dpars$left <- matrix(cases[[dist]]$drift, 2, 1)
    prep$dpars$s[] <- 2
    expect_no_warning(out <- posterior_epred_lba_custom(prep))
    expect_equal(out[, 1], 0.2 + (0.5 + 0.5 / 2) * cases[[dist]]$mean_inverse, tolerance = 1e-5, label = dist)
  }
})

# with a high mean drift the 1/t tail sits below any numerical tolerance, but
# the mean is still infinite, and one draw must not decide for the others
test_that("posterior_epred_lba_custom() returns Inf for a lone accumulator whatever its drift", {
  prep <- lba_custom_epred_prep(n_left = 1L, n_right = 0L)
  prep$dpars$left <- matrix(c(10, 20), 2, 1)
  expect_warning(out <- posterior_epred_lba_custom(prep), "1 observation(s)", fixed = TRUE)
  expect_equal(out, matrix(Inf, 2, 1))
})

# race_time_range() marks these brackets truncated too: a two-accumulator normal
# race decays like 1/t^2, too slowly for its tolerance, but leaves out < 1e-8 s
test_that("posterior_epred_lba_custom() does not warn for a race with a finite mean", {
  prep <- lba_custom_epred_prep(n_left = c(1L, 2L), n_right = c(1L, 1L))
  expect_no_warning(posterior_epred_lba_custom(prep))
})


# -----------------------------------------------------------------------------
# log_lik category-level convention (log(n[win]) for an error response)
# -----------------------------------------------------------------------------

test_that("log_lik_lba_simple adds log(n_win) for a category with several accumulators", {
  prep <- lba_fake_prep("normal", driftc = 3, drifte = 1.5, sp = 0.5,
                        rt = 0.6, response = 2L)
  prep$data$vint3 <- 2L

  ll <- log_lik_lba_simple(1L, prep)
  ref <- dlba(0.6, 2, drift = c(3, 1.5, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2,
             log = TRUE) + log(2)
  expect_equal(ll, ref, tolerance = 1e-10)
})

test_that("log_lik_lba_simple carries no log(n) term for a correct response", {
  prep <- lba_fake_prep("normal", driftc = 3, drifte = 1.5, sp = 0.5,
                        rt = 0.6, response = 1L)
  prep$data$vint3 <- 2L

  ll <- log_lik_lba_simple(1L, prep)
  ref <- dlba(0.6, 1, drift = c(3, 1.5, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2,
             log = TRUE)
  expect_equal(ll, ref, tolerance = 1e-10)
})


# -----------------------------------------------------------------------------
# check_data error messages (Stage 3)
# -----------------------------------------------------------------------------

test_that("check_data.lba_simple names the integer-coded convention on factor labels", {
  dat <- data.frame(rt = c(0.5, 0.6, 0.7),
                    response = factor(c("correct", "error", "correct")))
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  expect_error(check_data(model, dat, bmf(driftc ~ 1)), "integer-coded")
})

test_that("check_data.lba_custom errors when a response category has zero accumulators on a trial", {
  dat <- data.frame(rt = c(0.5, 0.6, 0.7), response = c("z", "a", "z"),
                    n_a = c(1L, 1L, 1L), n_z = c(0L, 1L, 1L))
  model <- lba(rt = "rt", response = "response", version = "custom",
               accumulators = c(a = "n_a", z = "n_z"))
  formula <- bmf(a ~ 1, z ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  model <- check_model(model, dat, formula)
  expect_error(check_data(model, dat, formula), "no accumulator")
})


# -----------------------------------------------------------------------------
# The unit of evidence: s, or gap, sp or a drift parameter for a lognormal drift
# -----------------------------------------------------------------------------

test_that("check_model.lba warns iff the formula estimates s", {
  model <- lba(rt = "rt", response = "response", n_choices = 2)
  free_s <- bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1, s ~ 1)
  fixed_s <- bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1, s = 1)
  no_s <- bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)

  expect_warning(check_model(model, NULL, free_s), "cannot identify")
  expect_no_warning(check_model(model, NULL, fixed_s))
  expect_no_warning(check_model(model, NULL, no_s))
  # s is the sdlog of a lognormal drift, which has no unit
  lognormal <- lba(rt = "rt", response = "response", n_choices = 2, distribution = "lognormal")
  expect_no_warning(check_model(lognormal, NULL, bmf(driftc ~ 1, drifte ~ 1, gap = -0.5, sp ~ 1, ndt ~ 1, s ~ 1)))
})

# the reason for the rule tested below
test_that("rescaling a lognormal drift with gap and sp leaves dlba() unchanged", {
  lp <- function(drift_by, gap_by, sp_by) {
    dlba(c(0.35, 0.5, 0.9, 2), c(1, 2, 2, 1), drift = c(0.5, 0.1) + log(drift_by), gap = 0.6 * gap_by,
         sp = 0.4 * sp_by, ndt = 0.2, distribution = "lognormal", log = TRUE)
  }
  for (by in c(0.5, 2, 5)) {
    expect_lt(max(abs(lp(by, by, by) - lp(1, 1, 1))), 1e-12, label = by)
    expect_gt(min(abs(lp(by, by, 1) - lp(1, 1, 1))), 1e-3, label = by)
  }
})

test_that("a lognormal drift needs gap, sp or a drift parameter fixed in the formula", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  versions <- list(
    simple = list(args = list(n_choices = 2), response = c(1, 2), drift = bmf(driftc ~ 1, drifte ~ 1),
                  one_fixed = bmf(driftc ~ 1, drifte = 0.3)),
    custom = list(args = list(version = "custom"), response = c("hit", "miss"), drift = bmf(hit ~ 1, miss ~ 1),
                  one_fixed = bmf(hit ~ 1, miss = 0.3))
  )
  for (version in names(versions)) {
    v <- versions[[version]]
    data <- data.frame(rt = c(0.6, 0.8), response = v$response)
    model <- function(distribution) do.call("lba", c(list("rt", "response", distribution = distribution), v$args))
    fit <- function(formula) bmm(formula, data, model("lognormal"), backend = "mock", mock_fit = 1, rename = FALSE)
    free <- bmf(gap ~ 1, sp ~ 1, ndt ~ 1)
    # bmm() estimates a parameter the formula leaves out, and ndt and s have no
    # part in the unit
    for (shared in list(free, bmf(ndt ~ 1), bmf(gap ~ 1, ndt ~ 1), bmf(sp ~ 1, ndt ~ 1),
                        bmf(gap ~ 1, sp ~ 1, ndt = -1.5, s = 0.1))) {
      expect_error(fit(v$drift + shared), "cannot all be estimated.*`gap = .*`sp = ", label = version)
    }
    for (distribution in c("normal", "gamma")) {
      expect_no_error(check_model(model(distribution), data, v$drift + free))
    }
    for (fixed in list(bmf(gap = -0.5, sp ~ 1), bmf(gap ~ 1, sp = -1), bmf(gap = -0.5))) {
      expect_no_error(check_model(model("lognormal"), data, v$drift + fixed))
    }
    priors <- fit(v$one_fixed + free)$prior
    constants <- priors$dpar[grepl("^constant", priors$prior)]
    expect_identical(setdiff(constants, c("", "s")), names(v$one_fixed)[2])
  }
  # simulate_data() estimates nothing, so nothing has to be fixed; with meanlogs
  # 40 apart the same category wins every race
  data <- simulate_data(
    lba("rt", "choice", version = "custom", distribution = "lognormal"),
    list(hit = 20, miss = -20, gap = 0.5, sp = 0.3, ndt = 0.2), n_trials = 5, scale = "native",
    formula = bmf(hit ~ 1, miss ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  )
  expect_identical(data$choice, rep("hit", 5))
})


# -----------------------------------------------------------------------------
# dlba() input validation
# -----------------------------------------------------------------------------

test_that("dlba errors when response indexes an accumulator that does not exist", {
  expect_error(
    dlba(0.5, 3, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2),
    "index the accumulators"
  )
})

test_that("dlba returns NA for an NA response time and a finite value elsewhere", {
  d <- dlba(c(0.5, NA), 1, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
  expect_true(is.finite(d[1]))
  expect_true(is.na(d[2]))
})

test_that("dlba accepts an unrestricted lognormal meanlog and rejects a non-positive gamma shape", {
  expect_gt(
    dlba(0.5, 1, drift = c(-0.5, 0.3), gap = 0.5, sp = 0.5, ndt = 0.2,
         distribution = "lognormal"),
    0
  )
  expect_error(
    dlba(0.5, 1, drift = c(-1, 2), gap = 0.5, sp = 0.5, ndt = 0.2,
         distribution = "gamma"),
    "positive"
  )
})

# =============================================================================
# DEFAULT PRIORS, LINKS AND INITIAL VALUES
# =============================================================================

test_that("lba ships an sd default on the link scale of each parameter", {
  lba_data <- data.frame(rt = rep(c(0.6, 0.8, 1.1, 0.7), 5), response = rep(c(1, 2), 10),
                         id = factor(rep(1:5, each = 4)))
  lba_formula <- bmf(driftc ~ 1 + (1 | id), drifte ~ 1 + (1 | id), gap ~ 1 + (1 | id),
                     sp ~ 1 + (1 | id), ndt ~ 1 + (1 | id))
  pr <- default_prior(lba_formula, lba_data, lba("rt", "response", n_choices = 2))
  for (par in c("driftc", "drifte")) expect_equal(sd_default(pr, par), "exponential(1)")
  for (par in c("gap", "sp", "ndt")) expect_equal(sd_default(pr, par), "exponential(2)")
  lba_data$response <- ifelse(lba_data$response == 1, "hit", "miss")
  pr <- default_prior(
    bmf(hit ~ 1 + (1 | id), miss ~ 1 + (1 | id), gap ~ 1, sp ~ 1, ndt ~ 1), lba_data,
    lba("rt", "response", version = "custom")
  )
  for (par in c("hit", "miss")) expect_equal(sd_default(pr, par), "exponential(1)")
})

test_that("the links lba applies are exactly the settable ones", {
  expect_equal(
    settable_links(lba(rt = "rt", response = "resp", n_choices = 2)),
    names(lba(rt = "rt", response = "resp", n_choices = 2)$links)
  )
  # the custom version learns its categories from the formula and validates
  # the links in check_model.lba_custom()
  expect_null(settable_links(lba(rt = "rt", response = "resp", version = "custom")))
})

test_that("a custom link set on an lba model reaches the brms family", {
  dat <- data.frame(rt = c(0.6, 0.8), response = c(1, 2))
  ff <- bmmformula(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  model <- lba("rt", "response", n_choices = 2, links = list(ndt = "softplus"))
  family <- configure_model(model, check_data(model, dat, ff), ff)$formula$family
  expect_equal(family$link_ndt, "softplus")
})

# Every Stan parameter of an LBA model gets a finite start inside the model's
# init_ranges on the sampling scale, for both versions. ndt starts from the
# data, not from init_ranges; its own test is below
test_that("initfun starts every LBA parameter inside its init range", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(349)
  lba_inits <- function(model, dat, ff) {
    model <- check_model(model, data = dat, formula = ff)
    list(model = model, inits = configured_initfun(model, ff, dat)())
  }
  expect_in_range <- function(model, inits, pars) {
    for (par in pars) {
      range <- model$init_ranges[[par]]
      if (model$links[[par]] == "log") range <- log(range)
      value <- inits[[paste0("Intercept_", par)]]
      expect_true(is.finite(value) && value >= range[1] && value <= range[2],
                  info = paste(model$other_vars$distribution, model$version, par))
    }
  }
  drifts <- list(normal = c(3, 1.5), gamma = c(2, 3), lognormal = c(0.5, 0.3))

  for (dist in names(drifts)) {
    dat <- rlba(n = 120, drift = drifts[[dist]], gap = 0.5, sp = 0.5, ndt = 0.2,
                distribution = dist)
    # the model of a lognormal drift needs a fixed parameter, which has no start
    shared <- bmf(gap ~ 1, sp ~ 1, ndt ~ 1)
    if (dist == "lognormal") shared <- bmf(gap = -0.5, sp ~ 1, ndt ~ 1)
    started <- setdiff(c("gap", "sp"), names(shared)[is_constant(shared)])
    simple <- lba_inits(
      lba(rt = "rt", response = "response", n_choices = 2, distribution = dist),
      dat, bmf(driftc ~ 1, drifte ~ 1) + shared
    )
    expect_setequal(
      names(simple$inits),
      paste0("Intercept_", c("driftc", "drifte", started, "ndt"))
    )
    expect_in_range(simple$model, simple$inits, c("driftc", "drifte", started))

    dat$response <- ifelse(dat$response == 1, "correct", "wrong")
    dat$condition <- factor(rep(c("A", "B"), length.out = nrow(dat)))
    custom <- lba_inits(
      lba(rt = "rt", response = "response", version = "custom", distribution = dist),
      dat, bmf(correct ~ condition, wrong ~ 1) + shared
    )
    expect_true(all(vapply(custom$inits, function(x) all(is.finite(x)), logical(1))))
    expect_in_range(custom$model, custom$inits, c("correct", "wrong", started))
    expect_length(custom$inits$b_correct, 1)
    expect_lte(abs(custom$inits$b_correct), 0.1)
  }
})

test_that("the custom version refuses a formula with a single category", {
  model <- lba(rt = "rt", response = "resp", version = "custom")
  expect_error(
    check_model(model, NULL, bmf(left ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)),
    "at least two response categories"
  )
  expect_no_error(check_model(model, NULL, bmf(left ~ 1, right ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)))
})

# a category becomes an argument of the generated likelihood, so one named after
# a variable that likelihood declares would make stanc refuse the program
test_that("lba refuses a category named after an identifier of its Stan code", {
  model <- lba(rt = "rt", response = "resp", version = "custom")
  # spelled out here so that dropping a name from .lba_stan_names is caught
  for (nm in c("rt", "response")) {
    f <- bmf(stats::as.formula(paste(nm, "~ 1")), other ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
    expect_error(check_model(model, NULL, f), "Stan code uses", label = nm)
  }
})

# the likelihood's own locals carry an lba_ prefix, so short category names
# that once collided with them are free
test_that("lba accepts categories named like the likelihood's former locals", {
  model <- lba(rt = "rt", response = "resp", version = "custom")
  for (nm in c("b", "A", "t")) {
    f <- bmf(stats::as.formula(paste(nm, "~ 1")), other ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
    expect_no_error(check_model(model, NULL, f))
  }
  code <- .lba_stan_code("lba_normal_custom", c("b", "A", "t"), "normal")
  expect_match(code, "real lba_thr = gap[lba_i] + sp[lba_i];", fixed = TRUE)
  expect_match(code, "lba_normal_single_lpdf(lba_dt | b[lba_i], lba_thr, sp[lba_i], s[lba_i])", fixed = TRUE)
  expect_no_match(code, "real b =", fixed = TRUE)
})

# a hand-built prep may store a fixed dpar as a single number (a real fit fixes
# constants through a constant() prior on an intercept, and brms::get_dpar()
# then returns one value per draw), so the drift draws have to recycle it. The
# mean drifts are those of responses that are almost never given, where a
# redraw until the drift is positive does not return
test_that("posterior_predict_lba_simple() returns with a fixed s and mean drifts far below zero", {
  setTimeLimit(elapsed = 20, transient = TRUE)
  withr::defer(setTimeLimit(elapsed = Inf))
  n_draws <- 200
  prep <- structure(list(
    ndraws = n_draws, nobs = 1L,
    dpars = list(driftc = matrix(-6, n_draws, 1), drifte = matrix(-8, n_draws, 1),
                 gap = matrix(0.5, n_draws, 1), sp = matrix(0.5, n_draws, 1),
                 ndt = matrix(0.2, n_draws, 1), s = 1),
    data = list(Y = 0.6, vint1 = 1L, vint2 = 1L, vint3 = 1L),
    family = list(dpars = c("mu", "driftc", "drifte", "gap", "sp", "ndt", "s"),
                  name = "lba_normal_simple")
  ), class = "brmsprep")
  rt <- withr::with_seed(1, posterior_predict_lba_simple(1L, prep))
  expect_length(rt, n_draws)
  expect_true(all(rt > 0.2))
})

test_that("posterior_predict_lba_simple() keeps one start-point draw per posterior draw when ndt is a scalar", {
  n_draws <- 200
  prep <- structure(list(
    ndraws = n_draws, nobs = 1L,
    dpars = list(driftc = matrix(3, n_draws, 1), drifte = matrix(1.5, n_draws, 1),
                 gap = matrix(0.5, n_draws, 1), sp = matrix(0.5, n_draws, 1),
                 ndt = 0.2, s = 0.01),
    data = list(Y = 0.6, vint1 = 1L, vint2 = 1L, vint3 = 1L),
    family = list(dpars = c("mu", "driftc", "drifte", "gap", "sp", "ndt", "s"),
                  name = "lba_normal_simple")
  ), class = "brmsprep")
  rt <- withr::with_seed(1, posterior_predict_lba_simple(1L, prep))
  expect_length(rt, n_draws)
  expect_gt(sd(rt), 0.01)
})


test_that("dlba() and plba() return 0 or NA at and below the non-decision time for every distribution", {
  drifts <- list(normal = c(3, 1.5), gamma = c(2, 3), lognormal = c(0.5, 0.3))
  for (dist in names(drifts)) {
    drift <- drifts[[dist]]
    args <- list(drift = drift, gap = 0.5, sp = 0.3, ndt = 0.2, distribution = dist)
    d <- do.call(dlba, c(list(c(0.1, 0.2, 0.3), 1L), args))
    expect_equal(d[1:2], c(0, 0), label = dist)
    expect_true(is.finite(d[3]) && d[3] > 0, label = dist)
    d <- do.call(dlba, c(list(c(0.5, 0.5), c(1L, NA)), args))
    expect_true(is.finite(d[1]) && is.na(d[2]), label = dist)
    d <- do.call(dlba, c(list(c(NA, 0.5), 1L), args))
    expect_true(is.na(d[1]) && is.finite(d[2]), label = dist)
    p <- do.call(plba, c(list(c(0.1, 0.2, 0.3)), args))
    expect_equal(p[1:2], c(0, 0), label = dist)
    expect_true(p[3] > 0 && p[3] < 1, label = dist)
    expect_equal(do.call(qlba, c(list(0), args)), 0.2 + 1e-6, tolerance = 1e-5, label = dist)
  }
})

test_that("qlba() returns NA for an NA probability and Inf for 1", {
  q <- qlba(c(0.5, NA, 1), drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
  expect_true(is.finite(q[1]))
  expect_identical(q[2:3], c(NA, Inf))
})

# a shape of 0.001 puts half the gamma draws below the smallest double
test_that("a gamma drift too close to zero for a double still gives a finite race with a winner", {
  withr::local_seed(565)
  dat <- rlba(200, drift = c(0.001, 0.001), gap = 0.5, sp = 0.5, ndt = 0.2, distribution = "gamma")
  expect_true(all(is.finite(dat$rt)))
  dat <- simulate_data(lba("rt", "response", n_choices = 2, distribution = "gamma"),
                       list(driftc = 0.001, drifte = 0.001, gap = 0.5, sp = 0.5, ndt = 0.2),
                       n_trials = 200, scale = "native")
  expect_true(all(is.finite(dat$rt)))
  expect_false(anyNA(dat$response))
})

test_that("the lba distribution functions refuse sp = 0", {
  expect_error(dlba(0.5, 1, drift = c(3, 1), gap = 0.5, sp = 0, ndt = 0.2), "must be positive")
  expect_error(rlba(5, drift = c(3, 1), gap = 0.5, sp = 0, ndt = 0.2), "must be positive")
  expect_error(plba(0.5, drift = c(3, 1), gap = 0.5, sp = 0, ndt = 0.2), "must be positive")
})

# -----------------------------------------------------------------------------
# Initial values of ndt
# -----------------------------------------------------------------------------

# 40 trials whose fastest response is `fastest` seconds, the next 0.005 s slower;
# all others take at least 0.1 s longer
lba_fast_data <- function(fastest) {
  data.frame(
    rt = c(fastest, fastest + 0.005, fastest + rep(c(0.1, 0.3, 0.5, 0.8), length.out = 38)),
    response = rep(c(1, 2, 1, 1), length.out = 40),
    label = rep(c("correct", "lure", "correct", "correct"), length.out = 40)
  )
}

test_that("the initial ndt of lba is drawn from 0.4 to 0.6 times the fastest response", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(500)
  cases <- list(
    simple = list(model = lba("rt", "response", n_choices = 2),
                  formula = bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)),
    custom = list(model = lba("rt", "label", version = "custom"),
                  formula = bmf(correct ~ 1, lure ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1))
  )

  # the range is written out for each fastest response, not computed from it
  expected <- list(`0.03` = c(0.012, 0.018), `0.5` = c(0.2, 0.3))
  for (version in names(cases)) {
    for (fastest in names(expected)) {
      data <- lba_fast_data(as.numeric(fastest))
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

# -----------------------------------------------------------------------------
# simulate_data(): every row its own race
# -----------------------------------------------------------------------------

# Two parameter sets far apart, placed on random rows: a near threshold with
# drifts that favour the correct accumulator, and a far threshold with a wide
# start range and drifts that favour the error. ndt is the same, so a draw
# paired with the other row's threshold or start range crosses 0.49 s, and one
# paired with the other row's drifts picks the other accumulator. Each
# distribution draws its drifts in its own code, so each gets its own pair of
# drift sets
test_that("simulate_data() of lba draws each row from that row's parameters", {
  cases <- list(
    normal = list(near = c(4, 0.5), far = c(0.5, 4), rt = 0.95, p1 = c(0.9, 0.1)),
    gamma = list(near = c(8, 1), far = c(0.5, 3), rt = 0.95, p1 = c(0.9, 0.1)),
    lognormal = list(near = c(2.5, -1.5), far = c(-2, 0), rt = 0.95, p1 = c(0.9, 0.15))
  )
  withr::local_seed(500)
  n <- 2000
  for (dist in names(cases)) {
    case <- cases[[dist]]
    near <- sample(rep(c(TRUE, FALSE), n / 2))
    design <- data.frame(row = seq_len(n), cond = ifelse(near, "a", "b"))
    pars <- list(driftc = ifelse(near, case$near[1], case$far[1]),
                 drifte = ifelse(near, case$near[2], case$far[2]),
                 gap = ifelse(near, 0.3, 2), sp = ifelse(near, 0.2, 1), ndt = 0.2)
    data <- simulate_data(lba("rt", "response", n_choices = 2, distribution = dist), pars,
                          design = design, scale = "native")

    expect_identical(nrow(data), 2000L, label = dist)
    expect_identical(data[c("row", "cond")], design, label = dist)
    expect_gt(mean(data$rt[near] < 0.49), case$rt, label = dist)
    expect_gt(mean(data$rt[!near] > 0.49), case$rt, label = dist)
    expect_gt(mean(data$response[near] == 1), case$p1[1], label = dist)
    expect_lt(mean(data$response[!near] == 1), case$p1[2], label = dist)
  }
})

test_that("simulate_data() of lba races n_choices accumulators in the simple version", {
  withr::local_seed(500)
  n <- 4000
  data <- simulate_data(lba("rt", "response", n_choices = 3),
                        list(driftc = 2, drifte = 2, gap = 0.5, sp = 0.3, ndt = 0.2),
                        n_trials = n, scale = "native")
  # equal drifts give every accumulator a third of the trials, with a binomial
  # sd of 0.0075
  expect_true(all(abs(tabulate(data$response, 3) / n - 1 / 3) < 0.03))
})

# With equal drifts every accumulator is as likely to win, so a category wins
# with its share of the accumulators on that row: 3 of 4 on the rows drawn for
# more left accumulators, 1 of 4 on the others. A drift of 2 is a valid mean,
# shape and meanlog, so one value serves every distribution
test_that("simulate_data() of lba races each row's own accumulator counts", {
  withr::local_seed(500)
  n <- 4000
  formula <- bmf(left ~ 1, right ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  for (dist in c("normal", "gamma", "lognormal")) {
    more_left <- sample(rep(c(TRUE, FALSE), n / 2))
    design <- data.frame(n_left = ifelse(more_left, 3L, 1L), n_right = ifelse(more_left, 1L, 3L))
    model <- lba("rt", "choice", version = "custom", distribution = dist,
                 accumulators = c(left = "n_left", right = "n_right"))
    data <- simulate_data(model, list(left = 2, right = 2, gap = 0.5, sp = 0.3, ndt = 0.2),
                          design = design, scale = "native", formula = formula)

    expect_identical(nrow(data), 4000L, label = dist)
    expect_identical(data[c("n_left", "n_right")], design, label = dist)
    # 2000 rows each: the binomial sd of a share of 3/4 is 0.0097
    expect_equal(mean(data$choice[more_left] == "left"), 0.75, tolerance = 0.04 / 0.75, label = dist)
    expect_equal(mean(data$choice[!more_left] == "left"), 0.25, tolerance = 0.04 / 0.25, label = dist)
  }
})

test_that("simulate_data() of lba refuses native values the race does not take", {
  draw <- function(...) {
    pars <- utils::modifyList(list(driftc = 2, drifte = 1, gap = 0.5, sp = 0.5, ndt = 0.2), list(...))
    simulate_data(lba("rt", "response", n_choices = 2, distribution = "gamma"), pars, n_trials = 2, scale = "native")
  }
  expect_error(draw(gap = 0), "gap (threshold gap) must be positive", fixed = TRUE)
  expect_error(draw(driftc = 0), "drift must be positive")
  expect_identical(nrow(draw(ndt = 0)), 2L)
})

test_that("simulate_data() of lba refuses a design row where no category has an accumulator", {
  model <- lba("rt", "choice", version = "custom", accumulators = c(left = "n_left", right = "n_right"))
  expect_error(
    simulate_data(model, list(left = 2, right = 2, gap = 0.5, sp = 0.3, ndt = 0.2),
                  design = data.frame(n_left = c(1, 0, 2, 0), n_right = c(1, 0, 0, 3)),
                  scale = "native", formula = bmf(left ~ 1, right ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)),
    "Row(s) 2 of the design give no category an accumulator", fixed = TRUE
  )
})
