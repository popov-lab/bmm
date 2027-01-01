# =============================================================================
# Tests for cswald model (model-specific tests)
# Distribution function tests are in test-distributions.R
# =============================================================================

# -----------------------------------------------------------------------------
# Model construction tests
# -----------------------------------------------------------------------------

test_that("cswald() creates model with correct structure", {
  model <- cswald(rt = "rt", response = "response", version = "simple")

  expect_s3_class(model, "bmmodel")
  expect_s3_class(model, "cswald")
  expect_s3_class(model, "cswald_simple")
  expect_equal(model$resp_vars$rt, "rt")
  expect_equal(model$resp_vars$response, "response")
  expect_equal(model$version, "simple")
})

test_that("cswald() creates crisk version correctly", {
  model <- cswald(rt = "rt", response = "response", version = "crisk")

  expect_s3_class(model, "cswald_crisk")
  expect_equal(model$version, "crisk")
  expect_true("zr" %in% names(model$parameters))
})

test_that("cswald simple version has correct parameters", {
  model <- cswald(rt = "rt", response = "response", version = "simple")

  expect_true(all(c("drift", "bound", "ndt", "s") %in% names(model$parameters)))
  expect_false("zr" %in% names(model$parameters))
})

test_that("cswald crisk version has correct parameters", {
  model <- cswald(rt = "rt", response = "response", version = "crisk")

  expect_true(all(c("drift", "bound", "ndt", "zr", "s") %in% names(model$parameters)))
})

test_that("cswald accepts custom links", {
  expect_warning(
    model <- cswald(rt = "rt", response = "response",
                    links = list(drift = "identity"), version = "simple"),
    "allow values that the model's default"
  )
  expect_equal(model$links$drift, "identity")

  expect_silent(
    model <- cswald(rt = "rt", response = "response",
                    links = list(drift = "softplus"), version = "simple")
  )
  expect_equal(model$links$drift, "softplus")
})

# -----------------------------------------------------------------------------
# Data validation tests (check_data.cswald)
# -----------------------------------------------------------------------------

test_that("check_data.cswald errors when required variables missing", {
  model <- cswald(rt = "rt", response = "response")

  expect_error(
    check_data(model, data.frame(x = 1), bmf(drift ~ 1)),
    "RT variable 'rt' is not present"
  )

  expect_error(
    check_data(model, data.frame(rt = 1), bmf(drift ~ 1)),
    "response variable 'response' is not present"
  )
})

test_that("check_data.cswald errors when RT contains negative values", {
  model <- cswald(rt = "rt", response = "response")
  dat <- data.frame(rt = c(-0.5, 0.6, 0.8), response = c(1, 1, 0))

  expect_error(
    check_data(model, dat, bmf(drift ~ 1)),
    "reaction times are zero or negative"
  )
})

test_that("check_data.cswald warns when RT > 10 seconds", {
  # Use crisk version and large dataset to avoid other warnings
  withr::local_seed(445)
  model <- cswald(rt = "rt", response = "response", version = "crisk")
  dat <- data.frame(
    rt = c(runif(99, 0.4, 1.5), 15),
    response = rep(c(1, 0), 50)
  )

  expect_warning(
    check_data(model, dat, bmf(drift ~ 1)),
    "larger than 10 seconds"
  )
})

test_that("check_data.cswald warns when RT < 0.1 seconds", {
  # Use crisk version and large dataset to avoid other warnings
  withr::local_seed(445)
  model <- cswald(rt = "rt", response = "response", version = "crisk")
  dat <- data.frame(
    rt = c(0.05, runif(99, 0.4, 1.5)),
    response = rep(c(1, 0), 50)
  )

  expect_warning(
    check_data(model, dat, bmf(drift ~ 1)),
    "smaller than 0.100 seconds"
  )
})

test_that("check_data.cswald handles different response formats", {
  # Use crisk version to avoid error rate warning, and use larger datasets
  withr::local_seed(445)
  model <- cswald(rt = "rt", response = "response", version = "crisk")

  # integer 0/1 - should work silently
  dat_int <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = rep(c(1L, 0L), 50)
  )
  expect_silent(check_data(model, dat_int, bmf(drift ~ 1)))

  # logical - should warn and convert
  dat_logical <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = rep(c(TRUE, FALSE), 50)
  )
  expect_warning(
    check_data(model, dat_logical, bmf(drift ~ 1)),
    "boolean"
  )

  # character upper/lower - should warn and convert
  dat_char <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = rep(c("upper", "lower"), 50)
  )
  expect_warning(
    check_data(model, dat_char, bmf(drift ~ 1)),
    "character"
  )

  # factor - should warn and convert
  dat_factor <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = factor(rep(c("upper", "lower"), 50))
  )
  expect_warning(
    check_data(model, dat_factor, bmf(drift ~ 1)),
    "character"
  )
})

test_that("check_data.cswald errors on invalid response values", {
  # Use crisk version to avoid error rate warning
  withr::local_seed(445)
  model <- cswald(rt = "rt", response = "response", version = "crisk")

  # invalid integer values
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = c(rep(1, 50), rep(2, 50))
  )
  expect_error(
    check_data(model, dat, bmf(drift ~ 1)),
    "values other than 0 and 1"
  )

  # invalid character values
  dat_char <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = c(rep("upper", 50), rep("invalid", 50))
  )
  expect_error(
    check_data(model, dat_char, bmf(drift ~ 1)),
    "invalid character values"
  )
})

test_that("check_data.cswald warns about high error rate for simple version", {
  withr::local_seed(445)
  model <- cswald(rt = "rt", response = "response", version = "simple")

  # 30% error rate
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = c(rep(0, 30), rep(1, 70))
  )

  expect_warning(
    check_data(model, dat, bmf(drift ~ 1)),
    "error rate"
  )
})

test_that("check_data.cswald does not warn about error rate for crisk version", {
  withr::local_seed(445)
  model <- cswald(rt = "rt", response = "response", version = "crisk")

  # 30% error rate - no warning for crisk
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = c(rep(0, 30), rep(1, 70))
  )

  expect_silent(check_data(model, dat, bmf(drift ~ 1)))
})

test_that("check_data.cswald returns a data.frame", {
  # Use crisk version to avoid error rate warning
  withr::local_seed(445)
  model <- cswald(rt = "rt", response = "response", version = "crisk")
  dat <- data.frame(rt = runif(100, 0.4, 1.5), response = rep(c(0, 1), 50))

  result <- check_data(model, dat, bmf(drift ~ 1))
  expect_s3_class(result, "data.frame")
})

# -----------------------------------------------------------------------------
# Formula conversion tests (bmf2bf.cswald)
# -----------------------------------------------------------------------------

test_that("bmf2bf.cswald creates correct brms formula", {
  model <- cswald(rt = "rt", response = "response")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)

  bf <- bmf2bf(model, formula)

  expect_s3_class(bf, "brmsformula")
  # check that response includes dec() term
  expect_true(grepl("dec", deparse(bf$formula)))
})

# -----------------------------------------------------------------------------
# Model configuration tests
# -----------------------------------------------------------------------------

test_that("configure_model.cswald_simple returns correct components", {
  skip_on_cran()
  withr::local_seed(445)

  model <- cswald(rt = "rt", response = "response", version = "simple")
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = sample(c(0, 1), 100, replace = TRUE)
  )
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)

  config <- configure_model(model, dat, formula)

  expect_true(all(c("formula", "data", "stanvars") %in% names(config)))
  expect_s3_class(config$formula, "brmsformula")
  expect_s3_class(config$formula$family, "customfamily")
  expect_equal(config$formula$family$name, "cswald")
})

test_that("configure_model.cswald_crisk returns correct components", {
  skip_on_cran()
  withr::local_seed(445)

  model <- cswald(rt = "rt", response = "response", version = "crisk")
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = sample(c(0, 1), 100, replace = TRUE)
  )
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1, zr ~ 1)

  config <- configure_model(model, dat, formula)

  expect_true(all(c("formula", "data", "stanvars") %in% names(config)))
  expect_s3_class(config$formula, "brmsformula")
  expect_s3_class(config$formula$family, "customfamily")
  expect_equal(config$formula$family$name, "cswald_crisk")
})

cswald_data <- function(n = 100) {
  data.frame(
    rt = runif(n, 0.4, 1.5),
    response = sample(c(0, 1), n, replace = TRUE)
  )
}

test_that("cswald slices its decision variable exactly when brms slices the data", {
  skip_on_cran()

  dat <- cswald_data()
  model <- cswald(rt = "rt", response = "response", version = "simple")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)

  expect_equal(configure_model(model, dat, formula)$formula$family$vars, "dec")

  withr::with_options(list(brms.threads = brms::threading(2)), {
    expect_equal(
      configure_model(model, dat, formula)$formula$family$vars,
      "dec[start:end]"
    )
  })

  # force = TRUE tells brms to compile with threading but leave the generated
  # code alone, so start/end are never defined and slicing would not compile
  withr::with_options(list(brms.threads = brms::threading(2, force = TRUE)), {
    expect_equal(configure_model(model, dat, formula)$formula$family$vars, "dec")
  })

  # brms accepts a bare number for the option
  withr::with_options(list(brms.threads = 2), {
    expect_equal(
      configure_model(model, dat, formula)$formula$family$vars,
      "dec[start:end]"
    )
  })
})

# stanc accepts a call with two vector dpars swapped, and the parity test builds
# its own call, so the whole generated call is pinned here for both versions
cswald_generated_calls <- list(
  simple = c(
    serial = "cswald_lpdf(Y | mu, drift, bound, ndt, s, sndt, dec)",
    threaded = "cswald_lpdf(Y[start:end] | mu, drift, bound, ndt, s, sndt, dec[start:end])"
  ),
  crisk = c(
    serial = "cswald_crisk_lpdf(Y | mu, drift, bound, ndt, zr, s, sndt, dec)",
    threaded = "cswald_crisk_lpdf(Y[start:end] | mu, drift, bound, ndt, zr, s, sndt, dec[start:end])"
  )
)

test_that("the generated cswald call pairs the sliced response with the sliced decisions", {
  skip_on_cran()

  dat <- cswald_data()
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)

  for (version in names(cswald_generated_calls)) {
    model <- cswald(rt = "rt", response = "response", version = version)
    expect_match(
      suppressWarnings(stancode(formula, dat, model)),
      cswald_generated_calls[[version]][["serial"]],
      fixed = TRUE
    )
    expect_match(
      suppressWarnings(stancode(formula, dat, model, threads = brms::threading(2))),
      cswald_generated_calls[[version]][["threaded"]],
      fixed = TRUE
    )
  }
})

test_that("an explicit threads = NULL beats a global threading option", {
  skip_on_cran()

  dat <- cswald_data()
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)

  # brms reads threads = NULL as "threading off" and generates serial code, so
  # the family must not slice its decisions even though the option is set
  withr::local_options(brms.threads = brms::threading(2))
  for (version in names(cswald_generated_calls)) {
    code <- suppressWarnings(stancode(
      formula, dat, cswald(rt = "rt", response = "response", version = version),
      threads = NULL
    ))
    expect_match(code, cswald_generated_calls[[version]][["serial"]], fixed = TRUE)
    expect_false(grepl("start:end", code, fixed = TRUE))
  }
})

test_that("threading a non-zero sndt indexes the decisions with the sliced row", {
  skip_on_cran()

  dat <- cswald_data()
  # a non-zero sndt drops the family back to loop = TRUE and vars = "dec[n]";
  # brms rewrites that n to the nn it also indexes Y with, so the two stay paired
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1, sndt ~ 1)

  for (version in names(cswald_generated_calls)) {
    code <- suppressWarnings(stancode(
      formula, dat, cswald(rt = "rt", response = "response", version = version),
      threads = brms::threading(2)
    ))
    expect_match(code, "Y[nn] | mu[n]", fixed = TRUE)
    expect_match(code, "dec[nn]);", fixed = TRUE)
    expect_false(grepl("dec[n])", code, fixed = TRUE))
  }
})

# -----------------------------------------------------------------------------
# Initial values (#548)
# -----------------------------------------------------------------------------

# 40 trials whose fastest response is `fastest` seconds, the next 0.005 s slower;
# all others take at least 0.1 s longer
cswald_fast_data <- function(fastest = 0.03) {
  data.frame(
    rt = c(fastest, fastest + 0.005, fastest + rep(c(0.1, 0.3, 0.5, 0.8), length.out = 38)),
    response = rep(c(1, 1, 1, 0), length.out = 40),
    id = factor(rep(1:5, length.out = 40)),
    cond = factor(rep(c("a", "b"), length.out = 40))
  )
}

# What bmm() hands to brm(): the init function and the Stan data it was built for
cswald_init_case <- function(formula, data, version = "simple", links = NULL) {
  model <- cswald("rt", "response", version = version, links = links)
  # the 0.100 s warning of check_data() is tested above
  cfg <- suppressWarnings(configure_fit(formula, data, model))
  list(
    init = cfg$config_args$init,
    sdata = brms::standata(
      cfg$config_args$formula, cfg$config_args$data, cfg$config_args$formula$family,
      prior = cfg$prior
    )
  )
}

# ndt in seconds on every row at one draw of the init function, built as the
# Stan program builds it for ndt ~ cond + (1 | id) on the log link: intercept,
# centred fixed effects, and the random intercept sd * z of the row's group
cswald_row_ndt <- function(inits, sdata) {
  centred <- scale(sdata$X_ndt[, -1, drop = FALSE], scale = FALSE)
  random <- inits$sd_1[1] * inits$z_1[1, sdata$J_1] * sdata$Z_1_ndt_1
  exp(inits$Intercept_ndt + drop(centred %*% inits$b_ndt) + random)
}

test_that("the initial ndt of cswald starts below the fastest response on every row (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(548)
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ cond + (1 | id))

  for (version in c("simple", "crisk")) {
    case <- cswald_init_case(formula, cswald_fast_data(0.03), version)
    # the bound is deterministic, so 200 draws test what 2000 would
    ndt <- replicate(200, cswald_row_ndt(case$init(), case$sdata))
    expect_true(all(is.finite(ndt)), info = version)
    expect_lt(max(ndt), 0.03, label = paste("largest initial ndt,", version))
  }
})

test_that("the initial ndt of cswald is drawn from 0.4 to 0.6 times the fastest response (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(548)
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)

  # the range is written out for each fastest response, not computed from it
  expected <- list(`0.03` = c(0.012, 0.018), `0.5` = c(0.2, 0.3))
  for (version in c("simple", "crisk")) {
    for (fastest in names(expected)) {
      case <- cswald_init_case(formula, cswald_fast_data(as.numeric(fastest)), version)
      ndt <- exp(replicate(500, case$init()$Intercept_ndt))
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

test_that("the initial ndt of cswald follows a link the user sets (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(548)
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)
  data <- cswald_fast_data(0.03)
  natural <- list(
    identity = function(x) x,
    softplus = function(x) log1p(exp(x))
  )

  for (link in names(natural)) {
    # identity on a positive parameter is allowed with a warning
    case <- suppressWarnings(cswald_init_case(formula, data, links = list(ndt = link)))
    ndt <- natural[[link]](replicate(200, case$init()$Intercept_ndt))
    expect_gte(min(ndt), 0.012 - 1e-9, label = link)
    expect_lte(max(ndt), 0.018 + 1e-9, label = link)
  }
})

test_that("the initial ndt of cswald is set from the data of bmm() and of update() (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  skip_if_not_installed("rstan")
  withr::local_seed(548)
  stub <- methods::new("stanfit", sim = list(
    iter = 10L, warmup = 5L, chains = 1L, thin = 1L,
    samples = list(structure(list(), args = list(control = list())))
  ))
  mock <- function(fun, ...) {
    suppressWarnings(suppressMessages(
      fun(..., backend = "mock", mock_fit = stub, rename = FALSE)
    ))
  }
  ndt_range <- function(fit) {
    range(exp(replicate(500, fit$stan_args$init()$Intercept_ndt)))
  }
  model <- cswald("rt", "response")
  fit <- mock(bmm, bmf(drift ~ 1, bound ~ 1, ndt ~ 1), cswald_fast_data(0.03), model)
  expect_gte(ndt_range(fit)[1], 0.012 - 1e-9)
  expect_lte(ndt_range(fit)[2], 0.018 + 1e-9)

  # a mock fit cannot be reused, so update() takes the recompile path
  slower <- mock(update, fit, newdata = cswald_fast_data(0.5), recompile = TRUE)
  expect_gte(ndt_range(slower)[1], 0.2 - 1e-9)
  expect_lte(ndt_range(slower)[2], 0.3 + 1e-9)
  same <- mock(update, fit, recompile = TRUE)
  expect_lte(ndt_range(same)[2], 0.018 + 1e-9)
})

test_that("the initial ndt of cswald ignores a response at rt = 0 (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(548)
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)
  data <- cswald_fast_data(0.03)
  zero <- data.frame(rt = 0, response = 0, id = factor(1), cond = factor("a"))

  # check_data() refuses an RT of 0, so the init function is built on the data
  # it would get from a caller that skips the check
  for (version in c("simple", "crisk")) {
    model <- cswald("rt", "response", version = version)
    cfg <- suppressWarnings(configure_fit(formula, data, model))
    # the warning about the ndt prior is tested below
    init <- suppressWarnings(
      create_initfun(model, rbind(data, zero), cfg$config_args$formula, cfg$prior)
    )
    ndt <- exp(replicate(200, init()$Intercept_ndt))
    expect_gte(min(ndt), 0.012 - 1e-9, label = version)
    expect_lte(max(ndt), 0.018 + 1e-9, label = version)
  }
})

test_that("the init function of cswald carries neither the calling frame nor unused data", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(445)
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)
  data <- cswald_fast_data(0.03)
  model <- cswald("rt", "response")
  init_beside <- function(n, data) {
    ballast <- runif(n)
    suppressWarnings(configure_fit(formula, data, model))$config_args$init
  }
  size <- function(init) length(serialize(init, NULL))

  expect_equal(size(init_beside(1e6, data)), size(init_beside(1, data)))
  wide <- cbind(data, matrix(0, nrow(data), 500))
  expect_equal(size(init_beside(1, wide)), size(init_beside(1, data)))
})

# -----------------------------------------------------------------------------
# The ndt prior against the fastest response (#548)
# -----------------------------------------------------------------------------

# The warnings about the ndt prior from the steps of bmm() up to the init
# function; the others (0.100 s, error rate, identity link) are tested elsewhere
ndt_prior_warnings <- function(data, formula = bmf(drift ~ 1, bound ~ 1, ndt ~ 1),
                               prior = NULL, version = "simple", links = NULL) {
  model <- suppressWarnings(cswald("rt", "response", version = version, links = links))
  warnings <- collect_warnings(suppressMessages(configure_fit(formula, data, model, prior)))$warnings
  grep("prior for `ndt`", warnings, value = TRUE, fixed = TRUE)
}

# Every warning of the steps of bmm() up to the init function
all_warnings <- function(data, formula = bmf(drift ~ 1, bound ~ 1, ndt ~ 1), prior = NULL,
                         version = "simple", links = NULL) {
  model <- suppressWarnings(cswald("rt", "response", version = version, links = links))
  collect_warnings(suppressMessages(configure_fit(formula, data, model, prior)))$warnings
}

# The warnings of the check itself, called on the brms formula and checked data
# of bmm() without the cost of the prior
ndt_check_warnings <- function(prior, data, links = NULL,
                               formula = bmf(drift ~ 1, bound ~ 1, ndt ~ 1)) {
  model <- suppressWarnings(cswald("rt", "response", links = links))
  cfg <- suppressWarnings(configure_fit(formula, data, model, until = "model"))
  collect_warnings(
    .warn_ndt_prior_conflict(model, cfg$config_args$data, cfg$config_args$formula, prior)
  )$warnings
}

# bmm() or update() with the mock backend and the ndt prior warnings it gives
ndt_prior_mock <- function(fun, ...) {
  skip_if_not_installed("rstan")
  stub <- methods::new("stanfit", sim = list(
    iter = 10L, warmup = 5L, chains = 1L, thin = 1L,
    samples = list(structure(list(), args = list(control = list())))
  ))
  out <- collect_warnings(suppressMessages(
    fun(..., backend = "mock", mock_fit = stub, rename = FALSE)
  ))
  list(fit = out$value, warnings = grep("prior for `ndt`", out$warnings, value = TRUE, fixed = TRUE))
}

# The prior after adding (or replacing) the row the warning suggests, applied verbatim
ndt_apply_suggestion <- function(prior, warning) {
  call <- regmatches(
    warning,
    regexpr("set_prior\\(\"[^\"]+\", class = \"b\"(, coef = \"[^\"]+\")?, dpar = \"ndt\"\\)", warning)
  )
  suggested <- eval(parse(text = paste0("brms::", call)))
  keep <- !(prior$class == suggested$class & prior$coef == suggested$coef)
  c(prior[keep, ], suggested)
}

# The warning of the default prior when the fastest response is 0.13 s; the
# default normal(-2,0.3) has its median at exp(-2) = 0.135 s
ndt_prior_warning_013 <- function(kind = "correct response") {
  paste0(
    "The prior for `ndt` puts most of its mass at or above the fastest ", kind,
    " time, but `ndt` must stay below it:\n",
    "  Intercept: normal(-2,0.3) puts 55% of its mass at or above 0.13 s\n",
    "Sampling can fail to start, and the data pull `ndt` below that response ",
    "against the prior. Give `ndt` a prior with a lower location, for example\n",
    "  set_prior(\"normal(-2.65, 0.3)\", class = \"Intercept\", dpar = \"ndt\")\n",
    "or filter out anticipations, responses faster than the task allows."
  )
}

test_that("cswald warns when the default ndt prior lies above the fastest response (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  expect_identical(ndt_prior_warnings(cswald_fast_data(0.13)), ndt_prior_warning_013())
  expect_identical(
    ndt_prior_warnings(cswald_fast_data(0.13), version = "crisk"),
    ndt_prior_warning_013("response")
  )
  # the default's median is 0.135 s and its upper 2.5% point 0.244 s
  expect_identical(ndt_prior_warnings(cswald_fast_data(0.14)), character())
  expect_identical(ndt_prior_warnings(cswald_fast_data(0.3)), character())
})

test_that("the ndt prior check reads the user's prior, not the default (#548)", {
  user <- brms::set_prior("normal(-3,0.3)", class = "Intercept", dpar = "ndt")
  expect_identical(ndt_prior_warnings(cswald_fast_data(0.13), prior = user), character())
})

test_that("the ndt prior check compares each cell with its own fastest response (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + cond)
  data <- cswald_fast_data(0.13)
  # cell a keeps the fastest response at 0.13 s, cell b starts at 0.305 s
  data$rt[data$cond == "b"] <- data$rt[data$cond == "b"] + 0.17

  warning <- ndt_prior_warnings(data, formula)
  expect_length(warning, 1)
  expect_match(warning, "conda: normal(-2,0.3) puts 55% of its mass at or above 0.13 s", fixed = TRUE)
  expect_match(warning, "fastest correct response time in its cell", fixed = TRUE)
  expect_match(
    warning,
    "set_prior(\"normal(-2.65, 0.3)\", class = \"b\", coef = \"conda\", dpar = \"ndt\")",
    fixed = TRUE
  )
  expect_no_match(warning, "condb")

  user <- brms::set_prior("normal(-3,0.3)", class = "b", coef = "conda", dpar = "ndt")
  expect_identical(ndt_prior_warnings(data, formula, prior = user), character())
})

test_that("the ndt prior check ignores censored errors in cswald simple only (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  # the fastest response, 0.05 s, is an error; the fastest correct one 0.3 s
  data <- cswald_fast_data(0.3)
  data$rt[4] <- 0.05
  expect_identical(ndt_prior_warnings(data), character())
  expect_length(ndt_prior_warnings(data, version = "crisk"), 1)
})

test_that("the ndt prior check of update() reads the new data and prior (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  slow <- ndt_prior_mock(bmm, bmf(drift ~ 1, bound ~ 1, ndt ~ 1), cswald_fast_data(0.3), cswald("rt", "response"))
  expect_identical(slow$warnings, character())

  # a mock fit cannot be reused, so update() takes the recompile path
  fast <- ndt_prior_mock(update, slow$fit, newdata = cswald_fast_data(0.13), recompile = TRUE)
  expect_identical(fast$warnings, ndt_prior_warning_013())
  user <- brms::set_prior("normal(-3,0.3)", class = "Intercept", dpar = "ndt")
  fixed <- ndt_prior_mock(update, slow$fit, newdata = cswald_fast_data(0.13), prior = user, recompile = TRUE)
  expect_identical(fixed$warnings, character())
})

test_that("the ndt prior check reads normal() and student_t() on the scale of the link (#548)", {
  data <- cswald_fast_data(0.13)

  t_warning <- ndt_check_warnings(brms::set_prior("student_t(3, -1.9, 0.3)", class = "Intercept", dpar = "ndt"), data)
  expect_length(t_warning, 1)
  expect_match(t_warning, "student_t(3, -1.9, 0.3) puts 66% of its mass", fixed = TRUE)
  expect_match(t_warning, "set_prior(\"student_t(3, -2.65, 0.3)\"", fixed = TRUE)

  # other distributions are not read
  gamma <- brms::set_prior("gamma(2, 10)", class = "Intercept", dpar = "ndt")
  expect_identical(ndt_check_warnings(gamma, data), character())

  # on the identity link the default prior lies below zero, and a prior on the
  # natural scale is compared with the fastest response itself
  default <- brms::set_prior("normal(-2,0.3)", class = "Intercept", dpar = "ndt")
  expect_identical(ndt_check_warnings(default, data, links = list(ndt = "identity")), character())
  natural <- brms::set_prior("normal(0.2, 0.05)", class = "Intercept", dpar = "ndt")
  identity_warning <- ndt_check_warnings(natural, cswald_fast_data(0.15), links = list(ndt = "identity"))
  expect_length(identity_warning, 1)
  expect_match(identity_warning, "normal(0.2, 0.05) puts 84% of its mass at or above 0.15 s", fixed = TRUE)
  expect_match(identity_warning, "set_prior(\"normal(0.05, 0.05)\"", fixed = TRUE)
})

test_that("the ndt prior check does not stop a fit with ndt ~ 0 + Intercept (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + Intercept)
  for (version in c("simple", "crisk")) {
    expect_no_error(slow <- ndt_prior_warnings(cswald_fast_data(0.5), formula, version = version))
    expect_identical(slow, character(), label = version)

    expect_no_error(fast <- ndt_prior_warnings(cswald_fast_data(0.13), formula, version = version))
    expect_length(fast, 1)
    expect_match(fast, "Intercept: normal(-2,0.3) puts 55% of its mass at or above 0.13 s", fixed = TRUE)
    expect_match(fast, "class = \"b\", coef = \"Intercept\", dpar = \"ndt\")", fixed = TRUE)
  }

  # a design the check cannot read as cells is left alone
  expect_no_error(
    mixed <- ndt_prior_warnings(cswald_fast_data(0.13), bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + Intercept + cond))
  )
  expect_identical(mixed, character())
})

test_that("the ndt prior check returns silently when it cannot build the design (#548)", {
  data <- cswald_fast_data(0.13)
  model <- suppressWarnings(cswald("rt", "response"))
  cfg <- suppressWarnings(
    configure_fit(bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + cond), data, model, until = "model")
  )
  prior <- brms::set_prior("normal(-2,0.3)", class = "b", dpar = "ndt")
  without_cond <- cfg$config_args$data[c("rt", "response")]
  expect_no_error(
    result <- .warn_ndt_prior_conflict(model, without_cond, cfg$config_args$formula, prior)
  )
  expect_null(result)
})

test_that("the ndt prior check lists at most five cells (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + cond)
  cells_data <- function(n, name = "c") {
    levels <- paste0(name, seq_len(n))
    data.frame(
      rt = 0.12 + rep(c(0, 0.2, 0.4, 0.6), times = n),
      response = 1,
      cond = factor(rep(levels, each = 4), levels = levels)
    )
  }

  many <- ndt_prior_warnings(cells_data(40), formula)
  expect_length(many, 1)
  expect_lt(nchar(many), 1000)
  expect_match(many, "  condc5: normal(-2,0.3) puts 66% of its mass at or above 0.12 s\n  ... and 35 more\n", fixed = TRUE)
  expect_no_match(many, "condc6: ", fixed = TRUE)
  expect_match(many, "set_prior(\"normal(-2.73, 0.3)\", class = \"b\", dpar = \"ndt\")", fixed = TRUE)

  five <- ndt_prior_warnings(cells_data(5), formula)
  expect_match(five, "  condc5: normal(-2,0.3) puts 66% of its mass at or above 0.12 s\nSampling", fixed = TRUE)
  expect_no_match(five, "more", fixed = TRUE)

  # cells with long names stop the list early, so that the suggestion survives
  long <- ndt_prior_warnings(cells_data(5, strrep("x", 99)), formula)
  expect_lt(nchar(long), 1000)
  expect_match(long, "\n  ... and 3 more\nSampling", fixed = TRUE)
  expect_match(long, "set_prior(\"normal(-2.73, 0.3)\", class = \"b\", dpar = \"ndt\")", fixed = TRUE)
})

test_that("the ndt prior check skips a decreasing link and reads the increasing ones (#548)", {
  data <- cswald_fast_data(0.13)
  # with ndt = 1 / eta, the prior mass above the fastest response lies below its transform
  for (prior in c("normal(5, 1)", "normal(10, 1)")) {
    inverse <- brms::set_prior(prior, class = "Intercept", dpar = "ndt")
    expect_identical(ndt_check_warnings(inverse, data, links = list(ndt = "inverse")), character(), label = prior)
  }

  # the same fastest response lies at -2.04 on the log, -1.97 on the softplus and
  # 0.36 on the sqrt scale
  priors <- c(log = "normal(-2, 0.3)", softplus = "normal(-1.9, 0.3)", sqrt = "normal(0.5, 0.1)")
  percent <- c(log = 55, softplus = 60, sqrt = 92)
  for (link in names(priors)) {
    prior <- brms::set_prior(priors[[link]], class = "Intercept", dpar = "ndt")
    warning <- ndt_check_warnings(prior, data, links = list(ndt = link))
    expect_length(warning, 1)
    expect_match(
      warning,
      paste0("  Intercept: ", priors[[link]], " puts ", percent[[link]], "% of its mass at or above 0.13 s"),
      fixed = TRUE
    )
  }
})

test_that("the ndt prior check does not suggest a negative location on the identity link (#548)", {
  prior <- brms::set_prior("normal(0.1, 0.05)", class = "Intercept", dpar = "ndt")
  expect_identical(
    ndt_check_warnings(prior, cswald_fast_data(0.05), links = list(ndt = "identity")),
    paste0(
      "The prior for `ndt` puts most of its mass at or above the fastest correct response time, ",
      "but `ndt` must stay below it:\n",
      "  Intercept: normal(0.1, 0.05) puts 84% of its mass at or above 0.05 s\n",
      "Sampling can fail to start, and the data pull `ndt` below that response against the prior. ",
      "The fastest response is less than two scales above zero, so the prior needs a smaller ",
      "scale as well as a lower location. You can also filter out anticipations, responses ",
      "faster than the task allows."
    )
  )
})

test_that("a row without a prior string inherits the row of its class (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + cond)
  data <- cswald_fast_data(0.13)
  data$rt[data$cond == "b"] <- data$rt[data$cond == "b"] + 0.17
  class_b <- function(prior) brms::set_prior(prior, class = "b", dpar = "ndt")
  empty <- brms::set_prior("", class = "b", coef = "conda", dpar = "ndt")

  warning <- ndt_prior_warnings(data, formula, prior = c(class_b("normal(-2,0.3)"), empty))
  expect_length(warning, 1)
  expect_match(warning, "conda: normal(-2,0.3) puts 55% of its mass at or above 0.13 s", fixed = TRUE)
  expect_identical(
    ndt_prior_warnings(data, formula, prior = c(class_b("normal(-3,0.3)"), empty)),
    character()
  )

  # the same rows carried from a fit through update()
  for (case in list(list(prior = "normal(-2,0.3)", n = 1), list(prior = "normal(-3,0.3)", n = 0))) {
    model <- cswald("rt", "response")
    slow <- cswald_fast_data(0.3)
    fit <- ndt_prior_mock(bmm, formula, slow, model, prior = c(class_b(case$prior), empty))
    expect_identical(fit$warnings, character())
    updated <- ndt_prior_mock(update, fit$fit, newdata = data, recompile = TRUE)
    expect_length(updated$warnings, case$n)
  }
})

test_that("the ndt prior check leaves a numeric predictor without an intercept alone (#548)", {
  data <- cswald_fast_data(0.13)
  data$trial <- seq_len(nrow(data))
  expect_identical(
    ndt_prior_warnings(data, bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + trial)),
    character()
  )
})

test_that("the ndt prior check does not stop a fit or warn on the logm1 link (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  data <- cswald_fast_data(0.13)
  data$response <- 1
  for (version in c("simple", "crisk")) {
    expect_no_error(warnings <- all_warnings(data, version = version, links = list(ndt = "logm1")))
    expect_identical(warnings, character(), label = version)
  }
})

test_that("the ndt prior check ignores rows with a missing predictor and checks the other cells (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + cond)
  # cell a starts at 0.3 s except for a 0.1 s row whose cell is missing, as are two more rows
  data <- data.frame(rt = rep(c(0.3, 0.5), 20), response = 1, cond = factor(rep(c("a", "b"), 20)))
  data$rt[1] <- 0.1
  data$cond[1:3] <- NA
  brms_na <- "Rows containing NAs were excluded from the model."

  expect_identical(setdiff(all_warnings(data, formula, version = "crisk"), brms_na), character())

  data$rt[data$cond == "b" & !is.na(data$cond)][1] <- 0.13
  warnings <- setdiff(all_warnings(data, formula, version = "crisk"), brms_na)
  expect_length(warnings, 1)
  expect_match(warnings, "  condb: normal(-2,0.3) puts 55% of its mass at or above 0.13 s\nSampling", fixed = TRUE)
})

test_that("the ndt prior check does not read a truncated prior as untruncated (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  prior <- function(...) brms::set_prior("normal(-2,0.3)", dpar = "ndt", ...)
  expect_length(ndt_prior_warnings(cswald_fast_data(0.13), prior = prior(class = "Intercept")), 1)
  expect_identical(
    ndt_prior_warnings(cswald_fast_data(0.13), prior = prior(class = "Intercept", ub = -2.1)),
    character()
  )

  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + cond)
  data <- cswald_fast_data(0.13)
  data$rt[data$cond == "b"] <- data$rt[data$cond == "b"] + 0.17
  expect_length(ndt_prior_warnings(data, formula, prior = prior(class = "b")), 1)
  expect_identical(ndt_prior_warnings(data, formula, prior = prior(class = "b", ub = -2.1)), character())
  expect_identical(ndt_prior_warnings(data, formula, prior = prior(class = "b", lb = -3)), character())
})

test_that("the ndt prior check skips a cell without fitted responses silently (#548)", {
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + cond)
  data <- cswald_fast_data(0.13)
  data$rt[data$cond == "b"] <- data$rt[data$cond == "b"] + 0.17
  data$response <- 1
  # cell c has errors only, which cswald simple censors
  errors <- data.frame(rt = c(0.5, 0.6), response = 0, id = factor(1), cond = factor("c"))
  data <- rbind(data, errors)

  warnings <- all_warnings(data, formula)
  expect_length(warnings, 1)
  expect_match(warnings, "  conda: normal(-2,0.3) puts 55% of its mass at or above 0.13 s\nSampling", fixed = TRUE)
})

test_that("the ndt prior check does not round a mass just above one half down to 50% (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  # the default prior has its median at 0.13534 s
  expect_match(
    ndt_prior_warnings(cswald_fast_data(0.135)),
    "Intercept: normal(-2,0.3) puts 50.3% of its mass at or above 0.135 s",
    fixed = TRUE
  )
  expect_match(
    ndt_prior_warnings(cswald_fast_data(0.1353)),
    "Intercept: normal(-2,0.3) puts just over 50% of its mass at or above 0.135 s",
    fixed = TRUE
  )
})

test_that("the ndt prior check ignores a fastest response that brms drops for a missing value (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  data <- cswald_fast_data(0.3)
  data$rt[1] <- 0.12
  data$x <- seq_len(nrow(data))

  # the control: the 0.12 s response is fitted
  expect_length(ndt_prior_warnings(data, bmf(drift ~ x, bound ~ 1, ndt ~ 1)), 1)
  # a missing value in another term of the model removes the row
  data$x[1] <- NA
  expect_identical(ndt_prior_warnings(data, bmf(drift ~ x, bound ~ 1, ndt ~ 1)), character())

  data$x <- NULL
  data$cond[1] <- NA
  expect_identical(ndt_prior_warnings(data, bmf(drift ~ 1, bound ~ 1, ndt ~ 1 + cond)), character())
})

test_that("the ndt prior check suggests one row on the class when several cells conflict (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + cond)
  data <- data.frame(
    rt = 0.12 + rep(c(0, 0.2, 0.4, 0.6), times = 3),
    response = 1,
    cond = factor(rep(c("a", "b", "c"), each = 4))
  )
  data$rt[data$cond == "b"] <- data$rt[data$cond == "b"] - 0.01

  warning <- ndt_prior_warnings(data, formula)
  expect_length(warning, 1)
  expect_lt(nchar(warning), 1000)
  expect_match(warning, "  condb: normal(-2,0.3) puts 76% of its mass at or above 0.11 s\n", fixed = TRUE)
  # the lowest fastest response, 0.11 s, sets the location for all three cells
  call <- "set_prior(\"normal(-2.81, 0.3)\", class = \"b\", dpar = \"ndt\")"
  expect_match(warning, call, fixed = TRUE)
  expect_no_match(warning, "coef", fixed = TRUE)

  suggested <- eval(parse(text = paste0("brms::", call)))
  expect_identical(ndt_prior_warnings(data, formula, prior = suggested), character())

  # a single conflicting cell keeps a row of its own
  data$rt[data$cond != "a"] <- data$rt[data$cond != "a"] + 0.3
  expect_match(
    ndt_prior_warnings(data, formula),
    "set_prior(\"normal(-2.73, 0.3)\", class = \"b\", coef = \"conda\", dpar = \"ndt\")",
    fixed = TRUE
  )
})

test_that("the ndt prior check names a cell with a row of its own, which beats the class row (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + cond)
  data <- data.frame(
    rt = rep(c(0.12, 0.11, 0.13), each = 4) + rep(c(0, 0.2, 0.4, 0.6), times = 3),
    response = 1,
    cond = factor(rep(c("a", "b", "c"), each = 4))
  )
  prior <- function(class_location, coefs) {
    rows <- lapply(coefs, function(coef) {
      brms::set_prior("normal(-1.9,0.3)", class = "b", coef = coef, dpar = "ndt")
    })
    do.call(c, c(list(brms::set_prior(class_location, class = "b", dpar = "ndt")), rows))
  }
  # a class row cannot clear a cell that has a row of its own, so applying the
  # suggestion makes progress one cell at a time until the cells inherit
  rounds_to_clear <- function(prior) {
    rounds <- 0
    while (length(warning <- ndt_prior_warnings(data, formula, prior = prior)) && rounds < 3) {
      prior <- ndt_apply_suggestion(prior, warning)
      rounds <- rounds + 1
    }
    rounds
  }

  # the class row is fine, the rows of conda and condb are not
  both <- prior("normal(-3,0.3)", c("conda", "condb"))
  expect_match(
    ndt_prior_warnings(data, formula, prior = both),
    "set_prior(\"normal(-2.73, 0.3)\", class = \"b\", coef = \"conda\", dpar = \"ndt\")",
    fixed = TRUE
  )
  expect_identical(rounds_to_clear(both), 2)

  # all three conflict, condb through a row of its own, conda and condc through the class row
  mixed <- prior("normal(-2,0.3)", "condb")
  expect_match(
    ndt_prior_warnings(data, formula, prior = mixed),
    "set_prior(\"normal(-2.81, 0.3)\", class = \"b\", coef = \"condb\", dpar = \"ndt\")",
    fixed = TRUE
  )
  expect_identical(rounds_to_clear(mixed), 2)
})

test_that("the ndt prior check leaves a non-linear formula for ndt alone (#548)", {
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ a * cond, a ~ 1)
  expect_no_error(warnings <- ndt_prior_warnings(cswald_fast_data(0.13), formula))
  expect_identical(warnings, character())
})

test_that("the ndt prior check lists a cell whose name is longer than the whole budget (#548)", {
  # the suggestion names the cell too, so a message for such a name passes the
  # 1000 characters R prints; the cell is still the one it is about
  name <- strrep("x", 450)
  data <- cswald_fast_data(0.12)
  data$cond <- factor(ifelse(data$cond == "a", name, "b"))
  data$rt[data$cond == "b"] <- data$rt[data$cond == "b"] + 0.3
  warning <- ndt_prior_warnings(data, bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + cond))
  expect_match(warning, paste0("\n  cond", name, ": normal(-2,0.3) puts 66% of its mass"), fixed = TRUE)
  expect_no_match(warning, "more", fixed = TRUE)
})

test_that("the ndt prior check skips a student_t prior with no degrees of freedom silently (#548)", {
  prior <- brms::set_prior("student_t(0, -2, 0.3)", class = "Intercept", dpar = "ndt")
  expect_identical(ndt_check_warnings(prior, cswald_fast_data(0.13)), character())
})

test_that("the ndt prior check reads the intercept row, not the class row, of ndt ~ 1 + cond (#548)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1 + cond)
  data <- cswald_fast_data(0.13)
  user <- c(
    brms::set_prior("normal(-3,0.3)", class = "Intercept", dpar = "ndt"),
    brms::set_prior("normal(0,0.3)", class = "b", dpar = "ndt")
  )
  expect_identical(ndt_prior_warnings(data, formula, prior = user), character())

  effect <- brms::set_prior("normal(-5,0.3)", class = "b", dpar = "ndt")
  warning <- ndt_prior_warnings(data, formula, prior = effect)
  expect_length(warning, 1)
  expect_match(warning, "Intercept: normal(-2,0.3) puts 55% of its mass at or above 0.13 s", fixed = TRUE)
})

test_that("the ndt prior check suggests no negative location on the log1p link either (#548)", {
  prior <- brms::set_prior("normal(0.1, 0.05)", class = "Intercept", dpar = "ndt")
  warning <- ndt_check_warnings(prior, cswald_fast_data(0.05), links = list(ndt = "log1p"))
  expect_length(warning, 1)
  expect_match(warning, "Intercept: normal(0.1, 0.05) puts 85% of its mass at or above 0.05 s", fixed = TRUE)
  expect_match(warning, "The fastest response is less than two scales above zero", fixed = TRUE)
  expect_no_match(warning, "set_prior(", fixed = TRUE)
})

# -----------------------------------------------------------------------------
# Integration tests with mock backend
# -----------------------------------------------------------------------------

test_that("cswald simple version runs with mock backend", {
  skip_on_cran()
  withr::local_seed(445)

  dat <- rcswald(n = 100, drift = 2, bound = 1.5, ndt = 0.3)
  model <- cswald(rt = "rt", response = "response", version = "simple")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)

  expect_silent(
    bmm(formula, dat, model, backend = "mock", mock = 1, rename = FALSE)
  )
})

test_that("cswald refuses a negative fixed sndt", {
  skip_on_cran()
  withr::local_seed(445)

  dat <- rcswald(n = 100, drift = 2, bound = 1.5, ndt = 0.3)
  model <- cswald(rt = "rt", response = "response")

  expect_error(
    bmm(bmf(drift ~ 1, bound ~ 1, ndt ~ 1, sndt = -0.1), dat, model,
      backend = "mock", mock = 1, rename = FALSE
    ),
    "cannot be fixed to a negative"
  )
  expect_silent(
    bmm(bmf(drift ~ 1, bound ~ 1, ndt ~ 1, sndt = 0.1), dat, model,
      backend = "mock", mock = 1, rename = FALSE
    )
  )
})

test_that("cswald crisk version runs with mock backend", {
  skip_on_cran()
  withr::local_seed(445)

  dat <- rcswald(n = 100, drift = 2, bound = 1.5, ndt = 0.3, zr = 0.5)
  model <- cswald(rt = "rt", response = "response", version = "crisk")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1, zr ~ 1)

  expect_silent(
    bmm(formula, dat, model, backend = "mock", mock = 1, rename = FALSE)
  )
})

test_that("cswald simple is refused on stanli, however the backend is chosen", {
  local_mocked_bindings(brm = function(...) stop("brms was reached"), .package = "brms")
  fit_on <- function(...) {
    bmm(bmf(drift ~ 1, bound ~ 1, ndt ~ 1), toy_rt_data(), cswald("rt", "response"), ...)
  }
  refusal <- "cswald(version = \"simple\") cannot be fitted with the stanli backend"

  err <- expect_error(fit_on(backend = "stanli"), refusal, fixed = TRUE)
  expect_match(conditionMessage(err), "https://github.com/seantalts/stanli/issues/1010", fixed = TRUE)
  expect_match(conditionMessage(err), '"cmdstanr" or backend = "rstan"', fixed = TRUE)
  # brms::brm() completes the name
  expect_error(fit_on(backend = "stan"), refusal, fixed = TRUE)
  withr::local_options(brms.backend = "stanli")
  expect_error(fit_on(), refusal, fixed = TRUE)
})

test_that("update() refuses cswald simple on stanli", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  fit <- suppressWarnings(bmm(
    bmf(drift ~ 1, bound ~ 1, ndt ~ 1), toy_rt_data(), cswald("rt", "response"),
    backend = "mock", mock_fit = 1, rename = FALSE
  ))
  refusal <- "cswald(version = \"simple\") cannot be fitted with the stanli backend"
  expect_error(suppressWarnings(update(fit, backend = "stanli")), refusal, fixed = TRUE)
  fit$backend <- "stanli"
  expect_error(suppressWarnings(update(fit)), refusal, fixed = TRUE)
})

test_that("cswald crisk is not refused on stanli", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  real_brm <- brms::brm
  received <- NULL
  # brms refuses the backend where stanli is not installed
  local_mocked_bindings(
    brm = function(..., backend) {
      received <<- backend
      real_brm(..., backend = "mock", mock_fit = 1)
    },
    .package = "brms"
  )
  fit <- bmm(
    bmf(drift ~ 1, bound ~ 1, ndt ~ 1), toy_rt_data(), cswald("rt", "response", version = "crisk"),
    backend = "stanli", rename = FALSE
  )
  expect_s3_class(fit, "bmmfit")
  expect_equal(received, "stanli")
})

test_that("cswald simple version with predictors runs with mock backend", {
  skip_on_cran()
  withr::local_seed(445)

  dat <- rcswald(n = 200, drift = 2, bound = 1.5, ndt = 0.3)
  dat$condition <- rep(c("A", "B"), each = 100)
  model <- cswald(rt = "rt", response = "response", version = "simple")
  formula <- bmf(drift ~ condition, bound ~ 1, ndt ~ 1)

  expect_silent(
    bmm(formula, dat, model, backend = "mock", mock = 1, rename = FALSE)
  )
})

test_that("cswald crisk version allows negative drift (more lower responses)", {
  skip_on_cran()
  withr::local_seed(445)

  # Generate data with negative drift (biased toward lower boundary)
  dat <- rcswald(n = 100, drift = -1.5, bound = 1.5, ndt = 0.3, zr = 0.5)

  # Most responses should be lower (0) with negative drift
  expect_true(mean(dat$response == 0) > 0.5)

  model <- cswald(rt = "rt", response = "response", version = "crisk")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1, zr ~ 1)

  # Model should run without error
  expect_silent(
    bmm(formula, dat, model, backend = "mock", mock = 1, rename = FALSE)
  )
})

test_that("cswald handles all-correct responses", {
  skip_on_cran()
  withr::local_seed(445)

  # Data with all correct responses
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = rep(1, 100)
  )

  model <- cswald(rt = "rt", response = "response", version = "simple")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)

  # Should run without error (though may warn about 0% error rate)
  expect_silent(
    bmm(formula, dat, model, backend = "mock", mock = 1, rename = FALSE)
  )
})

test_that("cswald handles high error rate data with crisk version", {
  skip_on_cran()
  withr::local_seed(445)

  # Data with 50% error rate
  dat <- data.frame(
    rt = runif(100, 0.4, 1.5),
    response = rep(c(0, 1), 50)
  )

  model <- cswald(rt = "rt", response = "response", version = "crisk")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1, zr ~ 1)

  expect_silent(
    bmm(formula, dat, model, backend = "mock", mock = 1, rename = FALSE)
  )
})

# -----------------------------------------------------------------------------
# R <-> Stan parity of the likelihood
# -----------------------------------------------------------------------------

# Builds a standalone Stan program exposing both overloads of the cswald
# likelihood as generated quantities, so the vectorized (loop = FALSE) form that
# brms actually compiles can be compared against the scalar form and against the
# R implementation used by log_lik() and posterior_predict()
compile_cswald_parity_model <- function(version) {
  sc_path <- system.file("stan_chunks", package = "bmm")
  chunk <- function(f) read_lines2(file.path(sc_path, f))
  crisk <- version == "crisk"
  lpdf <- if (crisk) "cswald_crisk_lpdf" else "cswald_lpdf"
  scalar_args <- if (crisk) {
    "mu[n], drift[n], bound[n], ndt[n], zr[n], s[n], sndt[n], dec[n]"
  } else {
    "mu[n], drift[n], bound[n], ndt[n], s[n], sndt[n], dec[n]"
  }
  vector_args <- if (crisk) {
    "mu, drift, bound, ndt, zr, s, sndt, dec"
  } else {
    "mu, drift, bound, ndt, s, sndt, dec"
  }
  code <- glue(
    "functions {{\n{chunk('cswald_helper_functions.stan')}\n",
    "{chunk(paste0('cswald_', version, '_functions.stan'))}\n}}\n",
    "data {{\n  int N;\n  vector[N] rt;\n  array[N] int dec;\n  vector[N] mu;\n",
    "  vector[N] drift;\n  vector[N] bound;\n  vector[N] ndt;\n  vector[N] s;\n",
    "  vector<lower=0,upper=1>[N] zr;\n  vector<lower=0>[N] sndt;\n}}\n",
    "generated quantities {{\n",
    "  real lp_vector = {lpdf}(rt | {vector_args});\n",
    "  vector[N] lp_scalar;\n",
    "  for (n in 1:N) lp_scalar[n] = {lpdf}(rt[n] | {scalar_args});\n}}\n"
  )
  file <- file.path(tempdir(), glue("bmm_cswald_parity_{version}.stan"))
  writeLines(code, file)
  cmdstanr::cmdstan_model(file)
}

# Random parameters and observations for the parity test, plus 30 censored
# observations in the two regimes where the survivor leaves its vectorized
# probability-space path: 2*bound*drift/s^2 in the hundreds, and the deep tail
# where Phi(-z1) underflows to 0
cswald_parity_data <- function(n = 200, sndt = 0) {
  drift <- runif(n, 0.5, 4)
  bound <- runif(n, 0.5, 2)
  ndt <- runif(n, 0.05, 0.2)
  rt <- ndt + runif(n, 0.05, 2.5)

  drift_ext <- c(runif(15, 15, 25), runif(15, 20, 30))
  bound_ext <- c(runif(15, 15, 25), runif(15, 0.3, 0.6))
  ndt_ext <- runif(30, 0.05, 0.2)
  rt_ext <- ndt_ext + c(
    bound_ext[1:15] / drift_ext[1:15] * runif(15, 0.8, 1.2),
    runif(15, 2, 3)
  )

  list(
    N = n + 30,
    rt = c(rt, rt_ext),
    dec = c(sample(c(0L, 1L), n, replace = TRUE), rep(0L, 30)),
    mu = rep(0, n + 30),
    drift = c(drift, drift_ext),
    bound = c(bound, bound_ext),
    ndt = c(ndt, ndt_ext),
    s = c(runif(n, 0.7, 1.3), runif(30, 0.9, 1.1)),
    zr = c(runif(n, 0.2, 0.8), runif(30, 0.3, 0.7)),
    sndt = rep(sndt, n + 30)
  )
}

test_that("the vectorized cswald likelihood matches the scalar and R versions", {
  skip_unless_stan_tests()
  skip_on_cran()

  # seeded so a failure reproduces. Under this seed the log-space fallback,
  # with both clamp conditions firing, takes 23 survivor terms for simple and 7
  # for crisk. Over seeds 1-200 the floor was 13 for simple and 6 for crisk
  # (below 13 in 170 of 200 seeds); neither version dropped to 0. Re-measuring
  # needs this loop's draw order, not two cswald_parity_data() calls in a row:
  # $sample() consumes two uniforms, so crisk draws from a shifted stream
  withr::local_seed(20260921)

  for (version in c("simple", "crisk")) {
    model <- compile_cswald_parity_model(version)
    # sndt = 0 is the closed form the vectorized overload evaluates; sndt > 0
    # exercises the convolution, including the strip where rt - ndt < sndt
    for (sndt in c(0, 0.1, 0.3)) {
      sdata <- cswald_parity_data(sndt = sndt)
      fit <- model$sample(
        data = sdata, chains = 1, iter_sampling = 1, fixed_param = TRUE,
        refresh = 0, show_messages = FALSE, sig_figs = 18, seed = 1
      )
      lp_vector <- as.numeric(fit$draws("lp_vector", format = "draws_matrix")[1, 1])
      lp_scalar <- as.numeric(fit$draws("lp_scalar", format = "draws_matrix")[1, ])
      lp_r <- with(sdata, .dcswald(rt, dec, drift, bound, ndt, zr, s, sndt,
        version = version, log = TRUE
      ))

      # the scalar overload is what brms compiles once sndt is in play; it must
      # match the R mirror used by log_lik()
      expect_equal(lp_scalar, lp_r, tolerance = 1e-8)
      # expect_equal() averages the relative difference over the differing
      # elements, so one bad element next to 229 good ones passes. The floor at
      # sndt = 0 is Stan's Phi(), accurate to ~1e-10 absolute against a 60-digit
      # reference. With sndt > 0 the censored terms are a difference quotient
      # of integrated survivors that swald_sndt_lccdf takes down to a relative
      # difference of 1e-8, so rounding in G is amplified up to 1e8: 1.1e-8
      # under this seed, 9.1e-8 over 60 seeds, all on censored deep-tail terms
      expect_lt(max(abs(lp_scalar - lp_r)), if (sndt == 0) 1e-8 else 1e-7)
      # the vectorized overload is what brms compiles at sndt = 0; it must
      # reproduce the scalar likelihood it replaced
      if (sndt == 0) expect_equal(lp_vector, sum(lp_scalar), tolerance = 1e-10)
    }

    # rt at and below ndt, for both responses (#453). Kept apart from the data
    # above because a single -Inf would hide every other element of lp_vector;
    # the preserved seed keeps the draw order the comment above measures
    for (sndt in c(0, 0.2)) {
      edge <- list(
        N = 4, rt = rep(1.6, 4), dec = c(0L, 1L, 0L, 1L), mu = rep(0, 4),
        drift = rep(2, 4), bound = rep(1.5, 4), ndt = c(1.6, 1.6, 1.7, 1.7),
        s = rep(1, 4), zr = rep(0.5, 4), sndt = rep(sndt, 4)
      )
      # the preserved seed repeats cmdstanr's random file name, and the fit this
      # loop replaces would delete the CSV of a later fit under that name
      edge_fit <- withr::with_preserve_seed(model$sample(
        data = edge, chains = 1, iter_sampling = 1, fixed_param = TRUE,
        refresh = 0, show_messages = FALSE, seed = 1,
        output_basename = paste0("bmm_cswald_edge_", version, "_", sndt)
      ))
      lp_edge_r <- with(edge, .dcswald(rt, dec, drift, bound, ndt, zr, s, sndt,
        version = version, log = TRUE
      ))
      expect_identical(
        as.numeric(edge_fit$draws("lp_scalar", format = "draws_matrix")[1, ]),
        lp_edge_r
      )
      # brms compiles the vectorized (loop = FALSE) overload at sndt = 0, so its
      # total needs its own check at this boundary
      if (sndt == 0) {
        expect_equal(
          as.numeric(edge_fit$draws("lp_vector", format = "draws_matrix")[1, 1]),
          sum(lp_edge_r),
          tolerance = 1e-10
        )
      }
    }

    # a bound of zero or below has neither density nor survival: -Inf for both
    # responses, never the NaN that log(bound) would give for the negative one
    # (#548). The vectorized overload is what fits compile, so its total needs
    # the check too; the last element keeps a valid bound. The density guards
    # make every element here -Inf already, so the survivor guards are pinned
    # by the separate data below. The last five rows lie 0.1 after ndt, inside
    # the strip of sndt = 0.2, where the log-CDF that gives the density there is
    # finite at such a bound. sndt = 5e-4 compares the valid rows in the narrow
    # windows that the random data above leave out
    valid <- c(5, 10)
    for (sndt in c(0, 5e-4, 0.2)) {
      guard <- list(
        N = 10, rt = rep(c(1, 0.3), each = 5), dec = rep(c(0L, 1L, 0L, 1L, 1L), 2),
        mu = rep(0, 10), drift = rep(2, 10), bound = rep(c(0, 0, -0.5, -0.5, 1.5), 2),
        ndt = rep(0.2, 10), s = rep(1, 10), zr = rep(0.5, 10), sndt = rep(sndt, 10)
      )
      guard_fit <- withr::with_preserve_seed(model$sample(
        data = guard, chains = 1, iter_sampling = 1, fixed_param = TRUE,
        refresh = 0, show_messages = FALSE, sig_figs = 18, seed = 1,
        output_basename = paste0("bmm_cswald_guard_", version, "_", sndt)
      ))
      lp_guard <- as.numeric(guard_fit$draws("lp_scalar", format = "draws_matrix")[1, ])
      # silent: without the bound placeholder the Wald terms warn about log(bound)
      lp_guard_r <- expect_silent(with(guard, .dcswald(rt, dec, drift, bound, ndt, zr, s,
        sndt = sndt, version = version, log = TRUE
      )))
      expect_identical(lp_guard[-valid], rep(-Inf, 8))
      expect_identical(lp_guard_r[-valid], rep(-Inf, 8))
      # a window of 5e-4 makes the density a difference of nearly equal survivors,
      # where one rounding unit already shows at 2e-11
      expect_equal(lp_guard[valid], lp_guard_r[valid], tolerance = if (sndt == 0) 1e-10 else 1e-8)
      if (sndt == 0) {
        expect_identical(
          as.numeric(guard_fit$draws("lp_vector", format = "draws_matrix")[1, 1]),
          -Inf
        )
      }
    }

    # the survivor alone, at a bound of exactly 0 with drift * (rt - ndt) large:
    # there it is finite (about -49.9 for drift 5, rt - ndt 1) unless the guards
    # in swald_lccdf and swald_log_surv_vec return -Inf. A bound below 0 already
    # gives -Inf without them. Row 1 reaches the survivor as the censored trial
    # (simple) or as the losing accumulator (crisk, zr = 1 puts the upper bound
    # at 0 while the lower one wins); row 2 is valid, so the vectorized total is
    # -Inf only through row 1's survivor. With sndt = 0.2, rt = 1.2 lies beyond
    # the strip and rt = 0.3 inside it
    for (case in list(c(sndt = 0, rt = 1.2), c(sndt = 0.2, rt = 1.2), c(sndt = 0.2, rt = 0.3))) {
      surv <- list(
        N = 2, rt = rep(case[["rt"]], 2), dec = c(0L, 1L), mu = rep(0, 2),
        drift = rep(5, 2), bound = c(if (version == "simple") 0 else 1.5, 1.5),
        ndt = rep(0.2, 2), s = rep(1, 2), zr = c(1, 0.5), sndt = rep(case[["sndt"]], 2)
      )
      surv_fit <- withr::with_preserve_seed(model$sample(
        data = surv, chains = 1, iter_sampling = 1, fixed_param = TRUE,
        refresh = 0, show_messages = FALSE, sig_figs = 18, seed = 1,
        output_basename = paste0("bmm_cswald_surv_", version, "_", paste(case, collapse = "_"))
      ))
      lp_surv <- as.numeric(surv_fit$draws("lp_scalar", format = "draws_matrix")[1, ])
      expect_identical(lp_surv[1], -Inf)
      expect_true(is.finite(lp_surv[2]))
      if (case[["sndt"]] == 0) {
        expect_identical(
          as.numeric(surv_fit$draws("lp_vector", format = "draws_matrix")[1, 1]),
          -Inf
        )
      }
    }
  }
})

test_that("the R cswald likelihood keeps the recycled length of its arguments at bound <= 0 (#548)", {
  # one rt against several bounds: the result has one value per bound, as the
  # Wald terms recycle (the three values per version are the unguarded results)
  expect_equal(
    dcswald(rt = 1, response = 1, drift = 2, bound = c(1, 1.5, 2), ndt = 0.2, log = TRUE),
    c(-0.809223206, -0.185008098, 0.008923974),
    tolerance = 1e-8
  )
  expect_equal(
    dcswald(
      rt = 1, response = 1, drift = 2, bound = c(1, 1.5, 2), ndt = 0.2,
      version = "crisk", log = TRUE
    ),
    c(-2.1728514, -1.3701162, -0.8248858),
    tolerance = 1e-8
  )

  # -Inf exactly where the bound is at or below 0, finite elsewhere
  for (version in c("simple", "crisk")) {
    ll <- expect_silent(.dcswald(
      rt = rep(1, 5), response = c(1, 0, 1, 0, 1), drift = 2,
      bound = c(1.5, 0, 1.5, -0.5, 2), ndt = 0.2, zr = 0.5, s = 1,
      version = version, log = TRUE
    ))
    expect_identical(is.finite(ll), c(TRUE, FALSE, TRUE, FALSE, TRUE))
    expect_identical(ll[c(2, 4)], c(-Inf, -Inf))
  }
})

test_that("the R cswald likelihood is 0 or -Inf where rt <= ndt, not NaN (#453)", {
  # held-out data in kfold() or loo::elpd() can place ndt draws at or above an
  # RT that the fit never saw; the first draw keeps rt inside the support
  lik <- function(version, response, sndt, ndt = c(1.0, 1.6, 1.7)) {
    .dcswald(
      rt = 1.6, response = response, drift = 2, bound = 1.5,
      ndt = ndt, zr = 0.5, s = 1, sndt = sndt, version = version, log = TRUE
    )
  }

  for (version in c("simple", "crisk")) {
    for (response in 0:1) {
      for (sndt in c(0, 0.2)) {
        ll <- expect_silent(lik(version, response, sndt))
        expect_equal(ll[1], lik(version, response, sndt, ndt = 1.0))
        # a censored simple-version error only says the correct response had not
        # arrived by rt, which is certain before ndt: survival 1, as in swald_lccdf
        expect_identical(
          ll[2:3],
          rep(if (version == "simple" && response == 0) 0 else -Inf, 2)
        )
      }
    }
  }
})

test_that("log_lik() for cswald keeps a draw without a valid accumulator to itself with sndt", {
  # draw 2 has no drift, draw 3 no bound, draw 4 no s, and in draw 5 zr has
  # rounded to 1, which leaves the upper accumulator a distance of 0
  draws <- list(drift = c(2, NaN, 2, 2, 2, 2), bound = c(1, 1, NaN, 1, 1, 1), ndt = rep(0.3, 6),
                zr = c(0.5, 0.5, 0.5, 0.5, 1, 0.5), s = c(1, 1, 1, NaN, 1, 1))
  for (version in c("simple", "crisk")) {
    for (response in 0:1) {
      ll <- function(sndt) {
        prep <- fake_prep(6L, 1L, c(draws, list(sndt = sndt)), data = list(Y = 0.8, dec = response))
        do.call(paste0("log_lik_cswald_", version), list(1L, prep))
      }
      without <- ll(rep(0, 6))
      # rt lies beyond the strip of sndt = 0.2 and inside that of sndt = 1
      for (sndt in c(0.2, 1)) {
        with_sndt <- expect_silent(ll(rep(sndt, 6)))
        expect_identical(is.na(with_sndt), is.na(without))
        expect_identical(with_sndt %in% -Inf, without %in% -Inf)
        expect_identical(with_sndt[6], with_sndt[1])
        expect_identical(is.na(ll(c(sndt, sndt, sndt, sndt, NaN, sndt)))[c(1, 5, 6)], c(FALSE, TRUE, FALSE))
      }
    }
  }
})

# -----------------------------------------------------------------------------
# sndt: link resolution and family selection
# -----------------------------------------------------------------------------

test_that("cswald reports the link sndt is actually fixed on, and restores it", {
  model <- cswald(rt = "rt", response = "response")

  # a fixed value is a constant() on the link scale, so sndt = 0 is only
  # sndt = 0 under an identity link (s = 0 under its log link means s = 1)
  expect_equal(model$fixed_parameters$sndt, 0)
  expect_equal(model$links$sndt, "identity")
  expect_equal(model$links$s, "log")

  freed <- update_model_fixed_parameters(
    model, bmf(drift ~ 1, bound ~ 1, ndt ~ 1, sndt ~ 1)
  )
  expect_null(freed$fixed_parameters$sndt)
  expect_equal(freed$links$sndt, "log")

  refixed <- update_model_fixed_parameters(
    freed, bmf(drift ~ 1, bound ~ 1, ndt ~ 1, sndt = 0)
  )
  expect_equal(refixed$links$sndt, "identity")
})

test_that("a fixed sndt reaches the likelihood on the natural scale", {
  dat <- cswald_data()
  model <- cswald(rt = "rt", response = "response")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1, sndt = 0.15)

  model <- check_model(model, dat, formula)
  config <- configure_model(model, dat, check_formula(model, dat, formula))
  prior <- configure_prior(model, dat, config$formula, NULL)

  # constant(0.15), not constant(log(0.15)) and not exp(0.15)
  expect_true(any(grepl("constant(0.15)", prior$prior, fixed = TRUE)))
  expect_equal(config$formula$family$link_sndt, "identity")
})

test_that("the vectorized family is chosen by the value of sndt, not its fixedness", {
  dat <- cswald_data()
  model <- cswald(rt = "rt", response = "response")
  configure <- function(f) {
    m <- check_model(model, dat, f)
    configure_model(m, dat, check_formula(m, dat, f))$formula$family
  }

  # only sndt == 0 collapses the likelihood to the closed form the vectorized
  # overload evaluates; a non-zero constant is still a convolution
  expect_false(configure(bmf(drift ~ 1, bound ~ 1, ndt ~ 1))$loop)
  expect_true(configure(bmf(drift ~ 1, bound ~ 1, ndt ~ 1, sndt = 0.15))$loop)
  expect_true(configure(bmf(drift ~ 1, bound ~ 1, ndt ~ 1, sndt ~ 1))$loop)
})

test_that("the cswald survivor and the sndt terms keep a finite gradient at their branch switches", {
  skip_unless_stan_tests()
  skip_on_cran()

  sc_path <- system.file("stan_chunks", package = "bmm")
  file <- file.path(tempdir(), "bmm_cswald_surv_grad.stan")
  writeLines(c(
    "functions {", read_lines2(file.path(sc_path, "cswald_helper_functions.stan")), "}",
    "data { int N; vector[N] t; vector[N] drift0; vector[N] bound; vector[N] s;",
    "  int M; vector[M] x; matrix[M, 5] par; array[M] int dens; }",
    "parameters { real shift; matrix[M, 5] e; }",
    "model {",
    "  target += sum(swald_log_surv_vec(t, drift0 + shift, bound, s));",
    "  for (m in 1:M) {",
    "    row_vector[5] p = par[m] + e[m];",
    "    target += dens[m] ? swald_sndt_lpdf(x[m] | p[1], p[2], p[3], p[4], p[5])",
    "                      : swald_sndt_lccdf(x[m] | p[1], p[2], p[3], p[4], p[5]);",
    "  }",
    "}"
  ), file)
  model <- cmdstanr::cmdstan_model(file)

  # Phi(-z1) sits just above its underflow at -37.5: 1 / Phi(z2) overflows in the
  # first case, and the survivor difference is subnormal in the second. Both go
  # through the recompute loop, so a shared parameter inherits their gradient
  sdata <- list(
    N = 3, t = c(2.7870782702230001, 0.5, 1),
    drift0 = c(22.120998953469002, 54.447222151364002, 2),
    bound = c(0.44479261357337002, 0.70710678118655002, 1),
    s = c(0.99227269766852, 1, 1)
  )
  # the sndt terms choose their form by value; one row per form, each with its
  # own parameters, so that a NaN that one of them leaves behind is seen
  rows <- data.frame(
    x = c(0.1, 0.6, 0.021, 2.2, 12, 0.6, 1.7, 0.6, 0.6, 0.5, 0.5, 0.2 + 1e-12, 0.2 + 1e-12),
    drift = c(2, 2, 2, -3.5, -2, 2, 3, 0.05, 0, 2, 2, 2, 2),
    bound = c(1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
    ndt = 0,
    sndt = c(0.2, 0.2, 0.02, 0.3, 0.1, 0.2, 0.1, 0.2, 0.2, 2e-8, 2e-8, 0.2, 0.2),
    s = c(1, 1, 1, 1, 1, 1, 0.4, 1, 1, 1, 1, 1, 1),
    # strip, survivor difference, CDF difference (twice), Simpson; integrated
    # survivors, Simpson, drift near 0 and at it; sndt just above the cut-off and
    # rt just beyond the strip, for both terms
    dens = c(1L, 1L, 1L, 1L, 1L, 0L, 0L, 0L, 0L, 1L, 0L, 1L, 0L)
  )
  pars <- c("drift", "bound", "ndt", "sndt", "s")
  sdata <- c(sdata, list(M = nrow(rows), x = rows$x, par = as.matrix(rows[pars]), dens = rows$dens))
  # CmdStan rejects a point with a non-finite gradient, which makes cmdstanr
  # error; the huge `error` threshold keeps finite-difference noise in this deep
  # tail from failing the run on its own, and the small `epsilon` keeps its
  # finite differences from making the smallest sndt negative
  grad <- model$diagnose(
    data = sdata, init = list(list(shift = 0, e = matrix(0, nrow(rows), 5))),
    epsilon = 1e-10, error = 1e6, seed = 1
  )$gradients()$model
  expect_true(all(is.finite(grad)))

  # row 9 is left out: Stan's zero-drift limit has no drift term, so its partial in
  # drift is finite but wrong there; rows 10 to 13 lie at a switch of the form
  smooth <- 1:8
  by_difference <- vapply(pars, function(p) {
    h <- pmin(1e-5, rows$sndt[smooth] * 1e-4)
    log_lik <- function(step) {
      r <- rows[smooth, ]
      r[[p]] <- r[[p]] + step
      with(r, ifelse(dens == 1, .dwald_sndt(x - ndt, drift, bound, s, sndt), .pwald_sndt(x - ndt, drift, bound, s, sndt)))
    }
    (log_lik(h) - log_lik(-h)) / (2 * h)
  }, numeric(length(smooth)))
  expect_lt(max(abs(matrix(grad[-1], nrow(rows))[smooth, ] / by_difference - 1)), 1e-3)
})

test_that("swald_log_Phi keeps a finite gradient on its own where Phi() nears underflow", {
  skip_unless_stan_tests()
  skip_on_cran() # compiles a Stan program

  sc_path <- system.file("stan_chunks", package = "bmm")
  file <- file.path(tempdir(), "bmm_cswald_log_phi_grad.stan")
  writeLines(c(
    "functions {", read_lines2(file.path(sc_path, "cswald_helper_functions.stan")), "}",
    "data { real z0; real weight; }",
    "parameters { real shift; }",
    "model { target += weight * swald_log_Phi(z0 + shift); }"
  ), file)
  model <- cmdstanr::cmdstan_model(file)

  # swald_log_surv redirects these points before swald_log_Phi sees them, so
  # the test above cannot tell whether swald_log_Phi's own crossover holds; the
  # callers that #406 adds are not behind that guard. Stan's Phi(-37.3) is
  # 8.2e-305, below the 1e-300 crossover and above the -37.5 cutoff where Phi()
  # returns 0. The weight stands in for the adjoint the callers pass down,
  # which swald_log_surv scales by up to 1 / 1e-300: with a unit adjoint,
  # 1 / Phi(z) still fits in a double and log(Phi(z)) would pass here. The
  # multiplier that overflows scales with Phi(z), so this z is a mild case:
  # 1.5e4 here against about 8 for a caller landing at the -37.5 cutoff
  grad <- model$diagnose(
    data = list(z0 = -37.3, weight = 1e6), # adjoint stand-in
    init = list(list(shift = 0)),
    error = 1e6, # finite-difference tolerance, unrelated to the weight
    seed = 1
  )$gradients()

  expect_true(all(is.finite(grad$model)))
})

# posterior_epred (#475) ------------------------------------------------------

test_that("posterior_epred_cswald() is the mean RT posterior_predict_cswald_simple() simulates", {
  skip_on_cran()
  withr::local_seed(475)
  sets <- data.frame(
    drift = c(2, 0.5, 4, 1),
    bound = c(0.75, 1, 0.5, 1.2),
    ndt = c(0.3, 0.2, 0.25, 0.15),
    s = c(1, 1, 0.8, 1.3),
    sndt = c(0, 0.2, 0.1, 0.3)
  )
  res <- epred_vs_predict(sets, posterior_epred_cswald, posterior_predict_cswald_simple)
  expect_lt(max(abs(res[, "rel_error"])), 0.02)
})

test_that("posterior_epred_cswald_crisk() is the mean RT posterior_predict_cswald_crisk() simulates", {
  skip_on_cran()
  withr::local_seed(475)
  sets <- data.frame(
    drift = c(2, -1, 0, 3),
    bound = c(1.5, 2, 1, 1.2),
    ndt = c(0.3, 0.2, 0.25, 0.15),
    zr = c(0.5, 0.7, 0.4, 0.35),
    s = c(1, 1, 0.8, 1.3),
    sndt = c(0, 0.2, 0.1, 0.3)
  )
  res <- epred_vs_predict(sets, posterior_epred_cswald_crisk, posterior_predict_cswald_crisk)
  expect_lt(max(abs(res[, "rel_error"])), 0.02)
})

test_that("cswald posterior_epred returns one column per observation", {
  dpars <- list(drift = matrix(c(2, 0.5, 4, 1), 2), bound = matrix(c(0.75, 1, 0.5, 1.2), 2),
                ndt = matrix(c(0.3, 0.2, 0.25, 0.15), 2), s = matrix(c(1, 1, 0.8, 1.3), 2),
                sndt = matrix(c(0, 0.2, 0.1, 0.3), 2))
  expect_epred_by_cell(posterior_epred_cswald, dpars)
  dpars$zr <- matrix(c(0.5, 0.7, 0.4, 0.35), 2)
  expect_epred_by_cell(posterior_epred_cswald_crisk, dpars)
})

test_that("both cswald versions store their posterior_epred in the family", {
  skip_on_cran()
  withr::local_seed(445)
  dat <- rcswald(n = 100, drift = 2, bound = 1.5, ndt = 0.3)
  fit <- bmm(bmf(drift ~ 1, bound ~ 1, ndt ~ 1), dat,
             cswald(rt = "rt", response = "response", version = "simple"),
             backend = "mock", mock = 1, rename = FALSE)
  expect_identical(fit$formula$family$posterior_epred, posterior_epred_cswald)
  fit <- bmm(bmf(drift ~ 1, bound ~ 1, ndt ~ 1, zr ~ 1), dat,
             cswald(rt = "rt", response = "response", version = "crisk"),
             backend = "mock", mock = 1, rename = FALSE)
  expect_identical(fit$formula$family$posterior_epred, posterior_epred_cswald_crisk)
})

test_that("posterior_epred() works on a cswald fit saved without the function", {
  skip_on_cran()
  fit <- load_fixture_fit("bmmfit_cswald_ppcheck.rds")
  # under load_all() brms would also find the function by name on the search
  # path, so the stored function is what shows that restructure() added it
  expect_true(is.function(restructure(fit)$formula$family$posterior_epred))
  epred <- brms::posterior_epred(fit, ndraws = 20)
  expect_equal(dim(epred), c(20L, nrow(fit$data)))
  expect_true(all(is.finite(epred)))
})

test_that("log_lik() of a cswald fit is the density of each observation under each draw", {
  # two draws (rows) of two observations (columns), every value different, so
  # an observation or a parameter read from the wrong place shows
  dpars <- list(
    drift = matrix(c(1.5, 2, 2.5, 3), 2, 2), bound = matrix(c(1, 1.2, 0.9, 1.1), 2, 2),
    ndt = matrix(c(0.2, 0.25, 0.22, 0.18), 2, 2), s = matrix(c(1, 1.1, 0.9, 1.2), 2, 2),
    zr = matrix(c(0.4, 0.6, 0.5, 0.55), 2, 2)
  )
  data <- list(Y = c(0.6, 0.9), dec = c(1, 0))
  prep <- epred_prep(dpars, data)
  for (i in 1:2) {
    density <- function(...) {
      dcswald(data$Y[i], data$dec[i], dpars$drift[, i], dpars$bound[, i], dpars$ndt[, i],
              s = dpars$s[, i], ..., log = TRUE)
    }
    expect_equal(log_lik_cswald_simple(i, prep), density(version = "simple"))
    expect_equal(log_lik_cswald_crisk(i, prep), density(zr = dpars$zr[, i], version = "crisk"))
  }
})

test_that("cswald check_data refuses RTs and responses it cannot read", {
  model <- cswald("rt", "response")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)
  expect_error(
    check_data(model, data.frame(rt = c("0.5", "0.6"), response = c(1, 0)), formula),
    "The RT variable 'rt' needs to be of type double or integer"
  )
  expect_error(
    check_data(model, data.frame(rt = c(0.5, 0.6), response = as.complex(c(1, 0))), formula),
    "is of type 'complex'"
  )
})
