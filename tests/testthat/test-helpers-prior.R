test_that("default_prior() works with bmmformula", {
  ff <- bmmformula(kappa ~ 1, thetat ~ 1, thetant ~ 1)
  prior <- default_prior(ff, small_data(), mixture3p(
    resp_error = "dev_rad",
    nt_features = "col_nt",
    set_size = "set_size",
    regex = T
  ))
  expect_equal(class(prior)[1], "brmsprior")
})

test_that("combine prior returns a brmsprior object", {
  prior1 <- brms::prior(normal(0, 1), class = "sd", dpar = "c")
  prior2 <- brms::prior(normal(0, 1), class = "sd", dpar = "kappa")

  # combine the prior
  prior <- combine_prior(prior1, prior2)
  expect_equal(class(prior)[1], "brmsprior")
})

test_that("in combine prior, prior2 overwrites only shared components with prior1", {
  prior1 <- brms::prior(normal(0, 1), class = "sd", dpar = "c1") +
    brms::prior(normal(0, 1), class = "sd", dpar = "c2") +
    brms::prior(normal(0, 1), class = "sd", dpar = "c3")
  prior2 <- brms::prior(normal(0, 1), class = "sd", dpar = "kappa") +
    brms::prior(normal(0, 2), class = "sd", dpar = "c2")

  # combine the prior
  prior <- combine_prior(prior1, prior2)
  expect_equal(nrow(prior), 4)
  expect_equal(dplyr::filter(prior, dpar == "c1"), dplyr::filter(prior1, dpar == "c1"))
  expect_equal(dplyr::filter(prior, dpar == "c2"), dplyr::filter(prior2, dpar == "c2"))
  expect_equal(dplyr::filter(prior, dpar == "c3"), dplyr::filter(prior1, dpar == "c3"))
  expect_equal(dplyr::filter(prior, dpar == "kappa"), dplyr::filter(prior2, dpar == "kappa"))
})

test_that("combine_prior() handles empty priors", {
  empty <- brms::empty_prior()
  expect_equal(nrow(combine_prior(empty, empty)), 0)

  prior <- brms::prior(normal(0, 1), class = "sd", dpar = "c")
  expect_equal(nrow(combine_prior(empty, prior)), 1)
  expect_equal(nrow(combine_prior(prior, empty)), 1)
})

test_that("combine_prior() lets a prior on a whole nlpar replace its intercept prior", {
  default <- brms::prior_("normal(2, 1)", class = "b", coef = "Intercept", nlpar = "kappa") +
    brms::prior_("normal(0, 1)", class = "b", nlpar = "kappa") +
    brms::prior_("logistic(0, 1)", class = "b", coef = "Intercept", nlpar = "thetat")
  user <- brms::prior_("normal(0, 2)", class = "b", nlpar = "kappa")

  out <- as.data.frame(combine_prior(default, user))
  expect_equal(out$prior[out$nlpar == "kappa"], "normal(0, 2)")
  expect_equal(out$prior[out$nlpar == "thetat"], "logistic(0, 1)")

  # a user prior that names the intercept keeps it next to the nlpar-wide one
  user_both <- user + brms::prior_("normal(5, 1)", class = "b", coef = "Intercept", nlpar = "kappa")
  out <- as.data.frame(combine_prior(default, user_both))
  expect_setequal(out$prior[out$nlpar == "kappa"], c("normal(0, 2)", "normal(5, 1)"))

  # a dpar intercept is its own class, so a class "b" prior leaves it alone
  dpar_default <- brms::prior_("normal(2, 1)", class = "Intercept", dpar = "kappa")
  dpar_user <- brms::prior_("normal(0, 2)", class = "b", dpar = "kappa")
  expect_equal(nrow(combine_prior(dpar_default, dpar_user)), 2)
})

test_that("a user intercept prior on a distributional parameter replaces the default (#526)", {
  skip_on_cran()
  # mixture2p's parameters are dpars, whose intercept is its own class; the
  # nlpar case of #526 is the mpt test below
  withr::local_seed(445)
  dat <- data.frame(y = rmixture2p(n = 100), cond = rep(c("a", "b"), 50))
  user <- brms::set_prior("normal(0, 2)", class = "Intercept", dpar = "kappa")

  for (formula in list(bmf(kappa ~ 1, thetat ~ 1), bmf(kappa ~ 1 + cond, thetat ~ 1))) {
    code <- suppressMessages(stancode(formula, dat, mixture2p(resp_error = "y"), prior = user))
    expect_match(code, "normal_lpdf(Intercept_kappa | 0, 2)", fixed = TRUE)
    expect_no_match(code, "normal_lpdf(Intercept_kappa | 2, 1)", fixed = TRUE)
  }

  expect_no_warning(suppressMessages(
    bmm(bmf(kappa ~ 1 + cond, thetat ~ 1), dat, mixture2p(resp_error = "y"),
      prior = user, backend = "mock", mock_fit = 1, rename = FALSE
    )
  ))
})

test_that("a user prior on an mpt parameter reaches its intercept (#526)", {
  skip_on_cran()
  withr::local_seed(526)
  model <- mpt(mpt_2htm_trees(), tree_id = "item_type")
  user <- brms::set_prior("normal(0, 2)", class = "b", nlpar = "D")

  code <- suppressMessages(stancode(bmf(D ~ 1, g ~ 1), mpt_2htm_data(), model, prior = user))
  expect_match(code, "normal_lpdf(b_D | 0, 2)", fixed = TRUE)
  expect_no_match(code, "logistic_lpdf(b_D[1] | 0, 1)", fixed = TRUE)
  expect_match(code, "logistic_lpdf(b_g[1] | 0, 1)", fixed = TRUE)
})

test_that("validate_default_priors() accepts a formula without parameter formulas", {
  model <- list(default_priors = list())
  expect_equal(validate_default_priors(model, brms::bf(y ~ 1)), list())
})

test_that("combine_prior() passes through a NULL side from either argument", {
  prior <- brms::prior(normal(0, 1), class = "sd", dpar = "kappa")

  # set_default_prior() returns NULL when bmm.default_priors is FALSE, and
  # configure_prior.bmmodel() passes that as the first argument
  expect_equal(combine_prior(NULL, prior), prior)
  expect_equal(combine_prior(prior, NULL), prior)
})

test_that("combine_prior() treats the classes 'cor' and 'L' as the same prior", {
  # a prior table names the correlation prior "cor", a fitted object "L"; brms
  # maps one onto the other and rejects the pair as duplicated
  default <- brms::prior_("lkj(2)", class = "cor")
  stored <- brms::prior_("lkj_corr_cholesky(1)", class = "L")

  expect_equal(combine_prior(default, stored)$prior, "lkj_corr_cholesky(1)")
  expect_equal(combine_prior(stored, default)$prior, "lkj(2)")

  # a group-specific row is a different prior and survives
  by_group <- brms::prior_("lkj_corr_cholesky(3)", class = "L", group = "ID")
  expect_equal(nrow(combine_prior(default, by_group)), 2)
})

test_that("bmm() honours bmm.default_priors = FALSE and prior_info() flags the result as flat", {
  skip_on_cran()
  withr::local_options(bmm.default_priors = FALSE)
  fit <- bmm(
    bmf(c ~ 1, kappa ~ 1), small_data(), sdm(resp_error = "dev_rad"),
    backend = "mock", mock = 1, rename = FALSE
  )

  out <- prior_info(fit)
  # c gets no prior at all; kappa falls back to the brms default for the
  # family, which must not be attributed to the user just because the
  # reconstruction (run with defaults forced on) expects the bmm value there
  expect_equal(out$source[out$parameter == "c"], "flat")
  expect_equal(out$source[out$parameter == "kappa"], "brms default")
})

test_that("fixed_pars_priors errors clearly when a fixed parameter is absent from the formula", {
  model <- list(fixed_parameters = list(sdratio = 0))
  formula <- brms::bf(y ~ 1)
  expect_error(
    fixed_pars_priors(model, formula),
    "sdratio.*not part of the model formula"
  )
})

test_that("the fixed-parameter guard fires through the full default_prior pipeline", {
  # a fixed parameter that no configure_model wires into the formula survives
  # check_model/check_formula reconciliation and must be caught before brms
  withr::local_seed(445)
  model <- sdm(resp_error = "y")
  model$fixed_parameters$sdratio <- 0
  dat <- data.frame(y = rsdm(30, mu = 0, c = 3, kappa = 4))
  expect_error(
    default_prior(bmf(c ~ 1, kappa ~ 1), dat, model),
    "sdratio.*not part of the model formula"
  )
})

test_that("fixed_pars_priors builds constant priors for dpar and nlpar fixed parameters", {
  dpar_prior <- fixed_pars_priors(
    list(fixed_parameters = list(sigma = 1)),
    brms::bf(y ~ 1, sigma ~ 1)
  )
  expect_equal(dpar_prior$prior, "constant(1)")
  expect_equal(dpar_prior$dpar, "sigma")

  nlpar_prior <- fixed_pars_priors(
    list(fixed_parameters = list(b = 0)),
    brms::bf(y ~ a + b, a ~ 1, b ~ 1, nl = TRUE)
  )
  expect_equal(nlpar_prior$prior, "constant(0)")
  expect_equal(nlpar_prior$nlpar, "b")
})

test_that("no check for sort_data with default_priors function", {
  withr::local_options("bmm.sort_data" = "check")
  res <- capture_messages(default_prior(
    bmf(kappa ~ set_size, c ~ set_size),
    small_data(),
    sdm("dev_rad")
  ))
  expect_false(any(grepl("sort", res)))
})

prior_row <- function(prior = "", class = "b", coef = "", group = "", resp = "",
                      dpar = "", nlpar = "", source = "user") {
  out <- brms::empty_prior()
  out[1, c("prior", "class", "coef", "group", "resp", "dpar", "nlpar", "source")] <-
    list(prior, class, coef, group, resp, dpar, nlpar, source)
  out
}

test_that("resolve_effective_prior() resolves coef -> group -> class inheritance", {
  prior <- rbind(
    prior_row("student_t(3, 0, 2.5)", class = "sd", dpar = "kappa"),
    prior_row(class = "sd", dpar = "kappa", group = "ID"),
    prior_row(class = "sd", dpar = "kappa", group = "ID", coef = "Intercept"),
    prior_row("normal(0, 1)", class = "b", nlpar = "c"),
    prior_row(class = "b", nlpar = "c", coef = "x1"),
    prior_row(class = "b", dpar = "a"),
    prior_row(class = "b", dpar = "a", coef = "x1")
  )
  expect_equal(
    resolve_effective_prior(prior),
    c(
      "student_t(3, 0, 2.5)", "student_t(3, 0, 2.5)", "student_t(3, 0, 2.5)",
      "normal(0, 1)", "normal(0, 1)", "", ""
    )
  )
})

test_that("classify_priors() distinguishes bmm defaults, brms defaults, user and flat", {
  defaults <- rbind(
    prior_row("normal(0, 1)", class = "b", nlpar = "a"),
    prior_row("student_t(5, 2, 0.75)", class = "Intercept", dpar = "k"),
    prior_row("student_t(3, 0, 2.5)", class = "sd", dpar = "k", source = "default"),
    prior_row(class = "b", dpar = "k", source = "default")
  )
  fit_prior <- rbind(
    prior_row("normal(0, 1)", class = "b", nlpar = "a"),
    prior_row("normal(2, 1)", class = "Intercept", dpar = "k"),
    prior_row("student_t(3, 0, 2.5)", class = "sd", dpar = "k"),
    prior_row(class = "b", dpar = "k", source = "default"),
    prior_row("exponential(1)", class = "sds", dpar = "a")
  )
  res <- classify_priors(fit_prior, defaults, links = list(a = "log", k = "logit"))
  expect_s3_class(res, "data.frame")
  expect_equal(
    res$source,
    c("bmm default", "user", "brms default", "flat", "user")
  )
  expect_equal(res$prior, c("normal(0, 1)", "normal(2, 1)", "student_t(3, 0, 2.5)", "", "exponential(1)"))
})

test_that("classify_priors() drops rows that inherit from a parent row in the table", {
  defaults <- rbind(
    prior_row("normal(0, 1)", class = "b", nlpar = "a"),
    prior_row("student_t(3, 0, 2.5)", class = "sd", nlpar = "a", source = "default")
  )
  fit_prior <- rbind(
    prior_row("normal(0, 1)", class = "b", nlpar = "a"),
    prior_row(class = "b", nlpar = "a", coef = "x1", source = "default"),
    prior_row(class = "b", nlpar = "a", coef = "x2", source = "default"),
    prior_row("student_t(3, 0, 2.5)", class = "sd", nlpar = "a", source = "default"),
    prior_row(class = "sd", nlpar = "a", group = "ID", source = "default"),
    prior_row(class = "sd", nlpar = "a", group = "ID", coef = "Intercept", source = "default"),
    prior_row(class = "b", dpar = "k", source = "default"),
    prior_row(class = "b", dpar = "k", coef = "x1", source = "default")
  )
  res <- classify_priors(fit_prior, defaults, links = list(a = "log"))
  expect_equal(nrow(res), 3)
  expect_equal(res$class, c("b", "sd", "b"))
  expect_equal(res$source, c("bmm default", "brms default", "flat"))
  # coef rows without any class-level parent are kept individually
  orphan <- prior_row("normal(0, 2)", class = "b", coef = "x1", nlpar = "a")
  res_orphan <- classify_priors(orphan, defaults, links = list(a = "log"))
  expect_equal(nrow(res_orphan), 1)
  expect_equal(res_orphan$source, "user")
})

test_that("classify_priors() drops vacuous flat class rows", {
  fit_prior <- rbind(
    prior_row(class = "b", nlpar = "d", source = "default"),
    prior_row("normal(1, 1)", class = "b", nlpar = "d", coef = "Intercept")
  )
  res <- classify_priors(fit_prior, brms::empty_prior(), links = list(d = "log"))
  expect_equal(nrow(res), 1)
  expect_equal(res$coef, "Intercept")
})

test_that("classify_priors() maps prior rows to model parameters and links", {
  fit_prior <- rbind(
    prior_row("normal(0, 1)", class = "b", nlpar = "a"),
    prior_row("normal(0, 1)", class = "Intercept", dpar = "k"),
    prior_row("constant(0)", class = "Intercept"),
    prior_row("student_t(3, 0, 2.5)", class = "sd"),
    prior_row("lkj(1)", class = "cor"),
    prior_row("normal(0, 1)", class = "b", dpar = "z")
  )
  res <- classify_priors(fit_prior, brms::empty_prior(), links = list(a = "log", k = "logit"))
  expect_equal(res$parameter, c("a", "k", "mu", NA, NA, "z"))
  # a parameter the model does not declare has no known sampling scale; it must
  # not be reported as "identity", which would claim the prior is on the
  # native value
  expect_equal(res$link, c("log", "logit", NA, NA, NA, NA))
})

test_that("classify_priors() reports an all-flat fit as flat against non-empty defaults", {
  # the bmm.default_priors = FALSE case at the level prior_info() sees it:
  # the fit carries no priors, the reconstruction carries the bmm defaults
  fit_prior <- rbind(
    prior_row("", class = "b", nlpar = "a"),
    prior_row("", class = "b", nlpar = "k")
  )
  defaults <- rbind(
    prior_row("normal(0, 1)", class = "b", nlpar = "a"),
    prior_row("student_t(5, 2, 0.75)", class = "b", nlpar = "k")
  )
  res <- classify_priors(fit_prior, defaults, links = list(a = "log", k = "logit"))
  expect_equal(res$source, c("flat", "flat"))
})

test_that("classify_priors() trusts the fit's own brms 'default' stamp over the reconstruction", {
  # bmm never passed this row, so brms supplied it, whatever the
  # reconstruction would have put there
  fit_prior <- prior_row("normal(5, 0.8)", class = "Intercept", dpar = "kappa", source = "default")
  defaults <- prior_row("student_t(5, 1.75, 0.75)", class = "Intercept", dpar = "kappa")

  res <- classify_priors(fit_prior, defaults, links = list(kappa = "log"))
  expect_equal(res$source, "brms default")
})

test_that("classify_priors() is robust to schema differences across brms versions", {
  defaults <- prior_row("normal(0, 1)", class = "b", nlpar = "a")
  fit_prior <- prior_row("normal(0, 1)", class = "b", nlpar = "a")
  fit_prior$tag <- NULL
  fit_prior$lb <- ""
  fit_prior$ub <- ""
  res <- classify_priors(fit_prior, defaults, links = list(a = "log"))
  expect_equal(res$source, "bmm default")
})

test_that("prior_info() validates its input", {
  expect_error(prior_info(1), "bmmfit")
})

test_that("prior_info() rejects fits without prior information", {
  skip_on_cran()
  expect_error(prior_info(load_fixture_fit("mock_bmmfit_mixture2p.rds")), "no prior information")
})

test_that("prior_info() handles models whose data pipeline transforms the response (m3)", {
  skip_on_cran()
  fit <- load_fixture_fit("bmmfit_m3_ppcheck.rds")

  out <- prior_info(fit)
  expect_s3_class(out, "bmm_prior_info")
  # a & c: effects + intercept; d: intercept; b: fixed constant; sd: a, c, d
  expect_equal(nrow(out), 9)
  expect_setequal(out$parameter, c("a", "b", "c", "d"))
  expect_equal(sum(out$source == "bmm default"), 9)
  expect_equal(sum(out$class == "sd"), 3)
  expect_equal(out$prior[out$parameter == "b"], "constant(0.1)")
  expect_false(any(out$source == "flat"))
})

test_that("prior_info() classifies the fixture fit correctly", {
  skip_on_cran()
  fit <- load_fixture_fit("bmmfit_example1.rds")

  expect_error(prior_info(fit, format = "foo"), "'arg'")
  expect_silent(out <- prior_info(fit))
  expect_s3_class(out, "bmm_prior_info")
  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 3)
  expect_setequal(out$parameter, c("c", "kappa", "mu"))
  expect_equal(out$link[match(c("c", "kappa", "mu"), out$parameter)], c("log", "log", "tan_half"))
  expect_true(all(out$source == "bmm default"))
  expect_equal(out$prior[out$parameter == "c"], "student_t(5, 2, 0.75)")
  expect_equal(out$prior[out$parameter == "kappa"], "student_t(5, 1.75, 0.75)")
  expect_equal(out$prior[out$parameter == "mu"], "constant(0)")
})

test_that("constant_native_value() translates constants to the native scale", {
  expect_equal(constant_native_value("constant(0)", "log"), 1)
  expect_equal(constant_native_value("constant(0)", "logit"), 0.5)
  # unchanged values, non-constants, and non-invertible links carry no information
  expect_true(is.na(constant_native_value("constant(0)", "identity")))
  expect_true(is.na(constant_native_value("constant(0)", "tan_half")))
  expect_true(is.na(constant_native_value("constant(0)", "softmax")))
  expect_true(is.na(constant_native_value("constant(0)", NA_character_)))
  expect_true(is.na(constant_native_value("normal(0, 1)", "log")))
})

test_that("printed reports annotate constants with their native-scale value", {
  skip_on_cran()
  out <- prior_info(load_fixture_fit("bmmfit_example1.rds"))

  # sampling-scale footnote is always present when links are non-identity
  expect_true(any(grepl("sampling scale", capture.output(print(out)), fixed = TRUE)))

  # log-link constant: table shows the native value, text names both scales
  out$link[out$parameter == "mu"] <- "log"
  printed <- capture.output(print(out))
  expect_true(any(grepl("constant(0) [native: 1]", printed, fixed = TRUE)))
  attr(out, "format") <- "text"
  printed_text <- paste(capture.output(print(out)), collapse = " ")
  expect_match(printed_text, "log \\(sampling\\) scale")
  expect_match(printed_text, "1 on the native scale")
})

test_that("prior_info() omits a fixed mu that is not a model parameter", {
  skip_on_cran()
  fit <- load_fixture_fit("bmmfit_example1.rds")

  expect_true("mu" %in% prior_info(fit)$parameter)

  fit$bmm$model$parameters$mu <- NULL
  out <- prior_info(fit)
  expect_setequal(out$parameter, c("c", "kappa"))
})

test_that("drop_technical_parameters() keeps declared parameters and drops family machinery", {
  model <- list(
    parameters = list(mu1 = "", kappa = "", thetat = ""),
    fixed_parameters = list(mu1 = 0, mu2 = 0, kappa2 = -100)
  )
  out <- data.frame(
    parameter = c("kappa", "thetat", "kappa2", "mu1", "mu2", NA),
    class = c("b", "b", "Intercept", "Intercept", "Intercept", "theta2"),
    stringsAsFactors = FALSE
  )

  res <- drop_technical_parameters(out, model)
  # mu1 is fixed by default but declared, so the user can estimate it
  expect_equal(res$parameter, c("kappa", "thetat", "mu1"))
  expect_equal(row.names(res), c("1", "2", "3"))
})

test_that("prior_info() omits the technical parameters of mixture families", {
  skip_on_cran()
  fit <- bmm(
    bmf(kappa ~ 1, thetat ~ 1), small_data(), mixture2p(resp_error = "dev_rad"),
    backend = "mock", mock = 1, rename = FALSE
  )

  out <- prior_info(fit)
  # mu2/kappa2 are the second brms::mixture() component, theta2 the softmax
  # reference the sampler holds at zero; none of them is a model parameter
  expect_false(any(c("mu2", "kappa2") %in% out$parameter))
  expect_false(any(grepl("^theta[0-9]+$", out$class)))
  expect_setequal(out$parameter, c("kappa", "thetat", "mu"))

  text <- paste(capture.output(print(prior_info(fit, format = "text"))), collapse = " ")
  expect_false(grepl("kappa2|mu2|theta2", text))
})

test_that("prior_info() omits the forced mu of a response-time custom family", {
  skip_on_cran()
  # few errors: the simple version warns above a 20% error rate
  dat <- data.frame(
    rt = rep(c(0.5, 0.7, 0.9, 1.1), 25),
    choice = rep(c(1, 1, 1, 1, 1, 1, 1, 1, 1, 0), 10),
    ID = rep(1:5, each = 20)
  )
  fit <- bmm(
    bmf(drift ~ 1, bound ~ 1, ndt ~ 1), dat,
    cswald(rt = "rt", response = "choice", version = "simple"),
    backend = "mock", mock = 1, rename = FALSE
  )

  out <- prior_info(fit)
  expect_false("mu" %in% out$parameter)
  expect_true(all(c("drift", "bound", "ndt") %in% out$parameter))
})

test_that("prior_info() collapses group-level effects into a single sd row", {
  skip_on_cran()
  fit <- bmm(
    bmf(c ~ 1 + (1 | ID), kappa ~ 1), small_data(), sdm(resp_error = "dev_rad"),
    backend = "mock", mock = 1, rename = FALSE
  )

  out <- prior_info(fit)
  sd_rows <- out[out$class == "sd", ]
  # one blanket sd prior is applied at the class level; the per-group and
  # per-coefficient rows below it are empty and inherit from it, so the report
  # shows the row that is actually in force rather than one row per coefficient
  expect_equal(nrow(sd_rows), 1)
  expect_equal(sd_rows$parameter, "c")
  expect_equal(sd_rows$group, "")
  expect_equal(sd_rows$prior, "exponential(1)")
  expect_equal(sd_rows$source, "bmm default")
})

test_that("classify_priors() recognises a fit's stored correlation prior", {
  # a fit stores the prior on group-level correlations as class "L" with the
  # Cholesky density; the reconstructed defaults name it as a prior table does
  stored <- function(prior, source) prior_row(prior, class = "L", source = source)
  bmm_default <- prior_row("lkj(2)", class = "cor", source = "user")
  brms_default <- prior_row("lkj(1)", class = "cor", source = "default")

  res <- classify_priors(stored("lkj_corr_cholesky(2)", "user"), bmm_default)
  expect_equal(res$source, "bmm default")
  expect_equal(res$class, "cor")
  expect_equal(res$prior, "lkj(2)")

  expect_equal(classify_priors(stored("lkj_corr_cholesky(1)", "default"), brms_default)$source, "brms default")
  expect_equal(classify_priors(stored("lkj_corr_cholesky(4)", "user"), bmm_default)$source, "user")
})

test_that("as_prior_table() maps every correlation class brms stores internally", {
  # the pairs brms::check_prior_content() accepts, internal name first
  pairs <- c(L = "cor", Lrescor = "rescor", Lme = "corme", Llncor = "lncor", Lcortime = "cortime")
  stored <- do.call(rbind, lapply(
    names(pairs), function(cl) prior_row("lkj_corr_cholesky(2)", class = cl)
  ))
  out <- as_prior_table(stored)

  expect_equal(out$class, unname(pairs))
  expect_true(all(out$prior == "lkj(2)"))
  # a class brms does not rename passes through
  expect_equal(as_prior_table(prior_row("exponential(1)", class = "sd"))$class, "sd")
})

test_that("prior_info() attributes the correlation prior to bmm", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  formula <- bmf(kappa ~ set_size + (set_size | ID), thetat ~ 1)
  fit <- bmm(formula, small_data(), mixture2p("dev_rad"),
    backend = "mock", mock_fit = 1, rename = FALSE
  )
  cor_row <- prior_info(fit)[prior_info(fit)$class == "cor", ]
  expect_equal(nrow(cor_row), 1)
  expect_equal(cor_row$prior, "lkj(2)")
  expect_equal(cor_row$source, "bmm default")

  fit <- bmm(formula, small_data(), mixture2p("dev_rad"),
    prior = brms::prior_("lkj(4)", class = "cor"),
    backend = "mock", mock_fit = 1, rename = FALSE
  )
  cor_row <- prior_info(fit)[prior_info(fit)$class == "cor", ]
  expect_equal(cor_row$prior, "lkj(4)")
  expect_equal(cor_row$source, "user")
})

test_that("prior_info() reconstructs the defaults of a fit that needs data2", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  dat <- small_data()
  ids <- levels(factor(dat$ID))
  A <- diag(length(ids))
  dimnames(A) <- list(ids, ids)
  formula <- bmf(kappa ~ 1 + (1 | gr(ID, cov = A)), thetat ~ 1)
  fit <- bmm(formula, dat, mixture2p("dev_rad"),
    data2 = list(A = A), backend = "mock", mock_fit = 1, rename = FALSE
  )
  report <- prior_info(fit)
  expect_equal(report$source[report$class == "sd"], "bmm default")
})

test_that("prior_info() still reports a fit whose stored frame fails check_data()", {
  fit <- suppressWarnings(suppressMessages(bmm(
    bmf(kappa ~ 1, thetat ~ 1), oberauer_lin_2017[oberauer_lin_2017$ID %in% 1:2, ],
    mixture2p("dev_rad"), backend = "mock", mock_fit = 1, rename = FALSE
  )))
  # which stored frames fail the check changes as update() learns to rebuild
  # them, so the failure is forced rather than taken from one model
  local_mocked_bindings(check_stored_data = function(...) stop2("frame not rebuilt"))
  expect_warning(prior_info(fit), "could not be checked again")
})

test_that("prior_info() re-checks a fit whose largest set size has no response (#459)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  lin <- oberauer_lin_2017[oberauer_lin_2017$ID %in% 1:2, ]
  lin$dev_rad[lin$set_size == "8"] <- NA
  fit <- suppressWarnings(suppressMessages(bmm(
    bmf(kappa ~ 1, thetat ~ 1, thetant ~ 1), lin,
    mixture3p("dev_rad", nt_features = paste0("col_nt", 1:7), set_size = "set_size"),
    backend = "mock", mock_fit = 1, rename = FALSE
  )))
  expect_no_warning(prior_info(fit))
})

test_that("subsetting a report returns a plain data.frame that still prints", {
  skip_on_cran()
  out <- prior_info(load_fixture_fit("bmmfit_example1.rds"))

  sub <- out[, c("parameter", "prior", "source")]
  expect_s3_class(sub, "data.frame")
  expect_false(inherits(sub, "bmm_prior_info"))
  expect_silent(printed <- capture.output(print(sub)))
  expect_true(any(grepl("bmm default", printed, fixed = TRUE)))

  # row subsetting drops the class too, so the report printer never sees a
  # table missing the columns it reads
  expect_false(inherits(out[1, ], "bmm_prior_info"))
})

test_that("prior_info() detects user-modified priors without refitting", {
  skip_on_cran()
  fit <- load_fixture_fit("bmmfit_example1.rds")

  kappa_row <- fit$prior$dpar == "kappa" & fit$prior$class == "Intercept"
  fit$prior$prior[kappa_row] <- "normal(0, 1)"
  out <- prior_info(fit)
  expect_equal(out$source[out$parameter == "kappa"], "user")
  expect_true(all(out$source[out$parameter != "kappa"] == "bmm default"))
})

test_that("print.bmm_prior_info() renders table and text formats", {
  skip_on_cran()
  fit <- load_fixture_fit("bmmfit_example1.rds")

  out <- prior_info(fit)
  printed <- capture.output(print(out))
  expect_true(any(grepl("bmm default", printed, fixed = TRUE)))
  expect_true(any(grepl("tan_half", printed, fixed = TRUE)))
  expect_false(any(grepl("coef", printed, fixed = TRUE)))

  text_out <- prior_info(fit, format = "text")
  printed_text <- capture.output(print(text_out))
  expect_true(any(grepl("log link", printed_text, fixed = TRUE)))
  expect_true(any(grepl("fixed to 0", printed_text, fixed = TRUE)))
  expect_true(any(grepl("sampling \\(link\\) scale", printed_text)))
})

test_that("a non-linear formula warns only on a parameter that has a default prior", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_options(bmm.silent = 2)
  model <- mpt(
    mpt_tree("t", list(A = "gA", B = "gB", C = "gC")),
    simplex = c("gA", "gB", "gC")
  )
  expect_no_warning(
    bmm(bmf(), data.frame(A = 5, B = 5, C = 5), model,
      backend = "mock", mock_fit = 1, rename = FALSE
    )
  )

  expect_warning(
    default_prior(
      object = bmmformula(c ~ exp(nlc), nlc ~ 1),
      data = small_data(),
      model = sdm(resp_error = "dev_rad")
    ),
    "without a prior, which get flat priors: 'nlc'.", fixed = TRUE
  )

  # m3's b is fixed by default and has no default prior to drop, so freeing it
  # through a non-linear formula is as silent as freeing it through b ~ 1
  m3_model <- m3(
    resp_cats = c("corr", "other", "npl"),
    num_options = c("n_corr", "n_other", "n_npl"), version = "ss"
  )
  for (formula in list(bmf(c ~ 1, a ~ 1, b ~ 1), bmf(c ~ 1, a ~ 1, b ~ exp(lb), lb ~ 1))) {
    expect_no_warning(
      default_prior(formula, data = oberauer_lewandowsky_2019_e1, model = m3_model)
    )
  }
})

test_that("the flat-prior warning names only the non-linear parameters without a prior (#761)", {
  skip_on_cran()
  withr::local_options(bmm.silent = 2)
  dat <- data.frame(
    y = seq(-3, 3, length.out = 200), ss = rep(1:4, 50), cond = rep(c("x", "y"), 100),
    x = rep(c(-1, 0, 1, 2, 0.5), 40), id = rep(1:10, each = 20)
  )
  mock_fit <- function(formula, prior) {
    bmm(formula, dat, sdm("y"), prior = prior, backend = "mock", mock_fit = 1, rename = FALSE)
  }
  f <- bmf(c ~ 1, kappa ~ a - b * log(ss), a ~ 1, b ~ 1)
  prior_a <- brms::prior(normal(1, 1), nlpar = "a")
  prior_b <- brms::prior(normal(0, 1), nlpar = "b")

  expect_no_warning(mock_fit(f, prior_a + prior_b))
  expect_warning(mock_fit(f, prior_a), "without a prior, which get flat priors: 'b'.", fixed = TRUE)
  expect_warning(mock_fit(f, NULL), "without a prior, which get flat priors: 'a', 'b'.", fixed = TRUE)
  # a constant is a prior, and a bound without a prior string is none
  expect_warning(
    mock_fit(f, brms::prior(constant(1), nlpar = "a") + brms::set_prior("", nlpar = "b", lb = 0)),
    "without a prior, which get flat priors: 'b'.", fixed = TRUE
  )
  # brms puts no prior on the intercept of a when only the slope has one
  f_cond <- bmf(c ~ 1, kappa ~ a - b * log(ss), a ~ 1 + cond, b ~ 1)
  expect_no_warning(mock_fit(f_cond, prior_a + prior_b))
  # a parameter is named once however many of its coefficients lack a prior
  expect_warning(mock_fit(f_cond, NULL), "without a prior, which get flat priors: 'a', 'b'.", fixed = TRUE)
  expect_warning(
    mock_fit(f_cond, brms::prior(normal(0, 1), nlpar = "a", coef = "condy") + prior_b),
    "without a prior, which get flat priors: 'a'.", fixed = TRUE
  )
  expect_no_warning(mock_fit(
    f_cond,
    brms::prior(normal(0, 1), nlpar = "a", coef = "Intercept") +
      brms::prior(normal(0, 2), nlpar = "a", coef = "condy") + prior_b
  ))
  # a group-level sd is no coefficient: a prior on it leaves a flat, and the
  # sd of a slope needs none for a to count as covered
  expect_warning(
    mock_fit(bmf(c ~ 1, kappa ~ a - b * log(ss), a ~ 1 + (1 | id), b ~ 1),
             brms::prior(exponential(1), class = "sd", nlpar = "a") + prior_b),
    "without a prior, which get flat priors: 'a'.", fixed = TRUE
  )
  expect_no_warning(mock_fit(
    bmf(c ~ 1, kappa ~ a - b * log(ss), a ~ 1 + (1 + x | id), b ~ 1),
    brms::prior(normal(0, 1), nlpar = "a", coef = "Intercept") + prior_b
  ))
  # without bmm's default priors no default is dropped, so nothing is announced,
  # and the priors of the call still reach the fit
  withr::with_options(list(bmm.default_priors = FALSE), {
    expect_no_warning(mock_fit(f, NULL))
    expect_identical(
      subset(brms::prior_summary(mock_fit(f, prior_a)), nlpar == "a" & coef == "")$prior,
      "normal(1, 1)"
    )
  })
  # the coefficients of a nested non-linear parameter belong to its own parameters
  f_nested <- bmf(c ~ 1, kappa ~ a - b * log(ss), a ~ exp(d), d ~ 1, b ~ 1)
  expect_no_warning(mock_fit(f_nested, brms::prior(normal(0, 1), nlpar = "d") + prior_b))
  expect_warning(mock_fit(f_nested, prior_b), "without a prior, which get flat priors: 'd'.", fixed = TRUE)
})

test_that("the flat-prior warning counts the priors bmm sets and reaches only the dropped formula (#761)", {
  skip_on_cran()
  withr::local_options(bmm.silent = 2)
  m3_fit <- function(formula) {
    bmm(formula, oberauer_lewandowsky_2019_e1[1:60, ], m3(
      resp_cats = c("corr", "other", "npl"),
      num_options = c("n_corr", "n_other", "n_npl"), version = "ss"
    ), prior = brms::prior(normal(0, 1), nlpar = "lc"), backend = "mock", mock_fit = 1, rename = FALSE)
  }
  # b is fixed by a constant and a has bmm's default prior
  expect_no_warning(m3_fit(bmf(c ~ exp(lc) + b, lc ~ 1, a ~ 1)))
  expect_no_warning(m3_fit(bmf(c ~ exp(lc) + a, lc ~ 1, a ~ 1 + cond)))
  # lb belongs to b, which has no default prior to drop
  expect_no_warning(m3_fit(bmf(c ~ exp(lc), lc ~ 1, a ~ 1, b ~ exp(lb), lb ~ 1)))
})

displacement_messages <- function(expr) {
  msgs <- capture_messages(expr)
  msgs[grepl("constraint of the model", msgs, fixed = TRUE)]
}

test_that("a constraint from a model's own configure_prior method replaces a user prior with a message (#549)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_options(bmm.silent = 1)
  # a test-only model class with its own method, so the test does not depend on
  # which shipped model sets constraints; local_mocked_s3_method() registers the
  # method for this test only, which local_mocked_bindings() cannot do for a
  # class that has no method yet
  local_mocked_s3_method(
    "configure_prior", "constraint_test",
    function(model, data, formula, user_prior, ...) {
      brms::prior_("constant(5)", class = "Intercept", dpar = "kappa")
    }
  )
  model <- sdm("dev_rad")
  class(model) <- c(class(model), "constraint_test")
  fit_with <- function(prior) {
    bmm(bmf(c ~ 1, kappa ~ 1), small_data(n = 1), model,
      prior = prior, backend = "mock", mock_fit = 1, rename = FALSE
    )
  }

  user <- brms::prior_("normal(2, 1)", class = "Intercept", dpar = "kappa") +
    brms::prior_("normal(1, 1)", class = "Intercept", dpar = "c")
  msgs <- displacement_messages(fit <- fit_with(user))
  expect_length(msgs, 1)
  expect_match(
    msgs,
    "A constraint of the model, or a fixed parameter, replaces the prior you set on these coefficients, so it is not used:",
    fixed = TRUE
  )
  expect_match(msgs, 'dpar = "kappa", class = "Intercept": normal(2, 1) replaced by constant(5)', fixed = TRUE)
  # kappa is estimated, so the row carries no fixed value
  expect_no_match(msgs, "fixed at", fixed = TRUE)
  expect_no_match(msgs, 'dpar = "c"', fixed = TRUE)
  expect_equal(fit$prior$prior[fit$prior$dpar == "kappa"], "constant(5)")
  expect_equal(fit$prior$prior[fit$prior$dpar == "c"], "normal(1, 1)")

  # the bmm default on kappa's intercept is replaced too, but the user set none
  expect_length(displacement_messages(fit_with(NULL)), 0)
  restated <- brms::prior_("constant(5)", class = "Intercept", dpar = "kappa")
  expect_length(displacement_messages(fit_with(restated)), 0)
})

test_that("mpt says when the constant of a fixed parameter replaces a user prior (#549)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(445)
  withr::local_options(bmm.silent = 1)
  model <- mpt(mpt_2htm_trees(), tree_id = "item_type")
  fit_with <- function(prior) {
    bmm(bmf(D ~ 1, g = 0.5), mpt_2htm_data(), model,
      prior = prior, backend = "mock", mock_fit = 1, rename = FALSE
    )
  }

  user <- brms::set_prior("normal(0, 1)", class = "b", coef = "Intercept", nlpar = "g")
  msgs <- displacement_messages(fit <- fit_with(user))
  expect_length(msgs, 1)
  # the constant is logit(0.5); the row names the value the user wrote
  expect_match(
    msgs,
    'nlpar = "g", class = "b", coef = "Intercept": normal(0, 1) replaced by constant(0) (g fixed at 0.5)',
    fixed = TRUE
  )
  expect_equal(fit$prior$prior[fit$prior$nlpar == "g" & fit$prior$coef == "Intercept"], "constant(0)")

  # configure_prior.mpt() also replaces the constant fixed_pars_priors() builds,
  # which is bmm's own row
  expect_length(displacement_messages(fit_with(NULL)), 0)
  on_d <- brms::set_prior("normal(0, 1)", class = "b", coef = "Intercept", nlpar = "D")
  expect_length(displacement_messages(fit_with(on_d)), 0)
})

test_that("the constraint message fires exactly for the user rows combine_prior() drops (#549)", {
  withr::local_options(bmm.silent = 1)
  constraint <- brms::prior_("constant(0)", class = "b", coef = "x1", nlpar = "a") +
    brms::prior_("constant(1e-8)", class = "sd", coef = "x1", group = "id", nlpar = "a") +
    brms::prior_("constant(-3)", class = "b", nlpar = "w")
  # each user row with whether combine_prior() drops it, written out rather than
  # derived from combine_prior(), and whether the message names it
  cases <- list(
    list(brms::prior_("normal(0, 1)", class = "b", coef = "x1", nlpar = "a"), TRUE, TRUE),
    list(brms::prior_("normal(0, 1)", class = "sd", coef = "x1", group = "id", nlpar = "a"), TRUE, TRUE),
    # brms stores an nlpar's intercept as coef "Intercept" of class "b", which
    # a prior on the whole nlpar replaces
    list(brms::prior_("normal(0, 1)", class = "b", coef = "Intercept", nlpar = "w"), TRUE, TRUE),
    list(brms::prior_("normal(0, 1)", class = "b", nlpar = "a"), FALSE, FALSE),
    list(brms::prior_("normal(0, 1)", class = "b", coef = "Intercept", nlpar = "a"), FALSE, FALSE),
    list(brms::prior_("normal(0, 1)", class = "sd", nlpar = "a"), FALSE, FALSE),
    list(brms::prior_("normal(0, 1)", class = "b", coef = "x1", dpar = "a"), FALSE, FALSE),
    list(brms::prior_("constant(0)", class = "b", coef = "x1", nlpar = "a"), TRUE, FALSE),
    list(brms::prior_("", class = "b", coef = "x1", nlpar = "a"), TRUE, FALSE)
  )
  for (case in cases) {
    user <- case[[1]]
    label <- paste(user$prior, user$class, user$coef, user$dpar, user$nlpar)
    combined <- combine_prior(user, constraint)
    expect_equal(nrow(combined) == nrow(constraint), case[[2]], info = label)
    msgs <- displacement_messages(message_displaced_priors(user, constraint))
    expect_equal(length(msgs) == 1, case[[3]], info = label)
  }

  expect_length(displacement_messages(message_displaced_priors(NULL, constraint)), 0)
  expect_length(displacement_messages(message_displaced_priors(constraint, NULL)), 0)

  # each row names its own location, group included, and the constraint that
  # replaced it, not the first constraint
  sd_row <- brms::prior_("normal(0, 1)", class = "sd", coef = "x1", group = "id", nlpar = "a")
  expect_match(
    displacement_messages(message_displaced_priors(sd_row, constraint)),
    'nlpar = "a", class = "sd", coef = "x1", group = "id": normal(0, 1) replaced by constant(1e-8)',
    fixed = TRUE
  )

  # a row on a fixed parameter names the fixed value, whoever fixed it
  user <- brms::prior_("normal(0, 1)", class = "b", coef = "x1", nlpar = "a")
  expect_match(
    displacement_messages(message_displaced_priors(user, constraint, fixed = list(a = 0))),
    'nlpar = "a", class = "b", coef = "x1": normal(0, 1) replaced by constant(0) (a fixed at 0)',
    fixed = TRUE
  )
  expect_no_match(
    displacement_messages(message_displaced_priors(user, constraint, fixed = list(w = -3))),
    "fixed at", fixed = TRUE
  )
})

test_that("a parameter fixed in the formula keeps its constant over a user prior on its intercept (#549)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_options(bmm.silent = 1)
  # sdm has no configure_prior method of its own, so the constant comes from
  # fixed_pars_priors() alone; bmm writes the fixed value as given, onto the
  # link-scale intercept
  fit_with <- function(prior) {
    bmm(bmf(c ~ 1, kappa = 3), small_data(), sdm("dev_rad"),
      prior = prior, backend = "mock", mock_fit = 1, rename = FALSE
    )
  }

  on_kappa <- brms::set_prior("normal(2, 1)", class = "Intercept", dpar = "kappa")
  msgs <- displacement_messages(fit <- fit_with(on_kappa))
  expect_length(msgs, 1)
  expect_match(msgs, 'dpar = "kappa", class = "Intercept": normal(2, 1) replaced by constant(3)', fixed = TRUE)
  expect_equal(fit$prior$prior[fit$prior$dpar == "kappa"], "constant(3)")

  on_c <- brms::set_prior("normal(1, 1)", class = "Intercept", dpar = "c")
  expect_length(displacement_messages(fit <- fit_with(on_c)), 0)
  expect_equal(fit$prior$prior[fit$prior$dpar == "c"], "normal(1, 1)")
  expect_equal(fit$prior$prior[fit$prior$dpar == "kappa"], "constant(3)")
})

test_that("a user prior on a parameter mpt fixes on the link scale is messaged once (#549)", {
  withr::local_seed(445)
  withr::local_options(bmm.silent = 1)
  # the probability-scale constant of fixed_pars_priors() and the link-scale
  # one of configure_prior.mpt() both replace the user's row, which is one
  # displaced prior, not two
  user <- brms::set_prior("normal(0, 1)", class = "b", coef = "Intercept", nlpar = "g")
  msgs <- displacement_messages(
    fit <- bmm(bmf(D ~ 1, g = 0.5), mpt_2htm_data(), mpt(mpt_2htm_trees(), tree_id = "item_type"),
      prior = user, backend = "mock", mock_fit = 1, rename = FALSE
    )
  )
  expect_length(msgs, 1)
  expect_match(msgs, 'nlpar = "g", class = "b", coef = "Intercept": normal(0, 1) replaced by constant(0)',
    fixed = TRUE
  )
  expect_equal(fit$prior$prior[fit$prior$nlpar == "g" & fit$prior$coef == "Intercept"], "constant(0)")
})

test_that("the displaced-prior message names the main parameter, which brms stores unlabelled (#549)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_options(bmm.silent = 1)
  # brms::set_prior(dpar = "mu") stores dpar as "", so without the main
  # parameter's name the row would read `class = "Intercept"` alone
  on_mu <- brms::set_prior("normal(0, 0.3)", class = "Intercept", dpar = "mu")
  msgs <- displacement_messages(
    fit <- bmm(bmf(c ~ 1, kappa ~ 1), small_data(), sdm("dev_rad"),
      prior = on_mu, backend = "mock", mock_fit = 1, rename = FALSE
    )
  )
  expect_length(msgs, 1)
  expect_match(
    msgs, 'dpar = "mu", class = "Intercept": normal(0, 0.3) replaced by constant(0) (mu fixed at 0)',
    fixed = TRUE
  )
  expect_equal(fit$prior$prior[fit$prior$class == "Intercept" & fit$prior$dpar == ""], "constant(0)")

  # with bare lists: an unlabelled row is the main parameter's, a cor row is nobody's
  unlabelled <- brms::prior_("normal(0, 1)", class = "Intercept")
  expect_match(
    displacement_messages(message_displaced_priors(
      unlabelled, brms::prior_("constant(0)", class = "Intercept"), fixed = list(mu = 0), main_dpar = "mu"
    )),
    'dpar = "mu", class = "Intercept": normal(0, 1) replaced by constant(0) (mu fixed at 0)',
    fixed = TRUE
  )
  expect_match(
    displacement_messages(message_displaced_priors(
      brms::prior_("lkj(2)", class = "cor"), brms::prior_("lkj(1)", class = "cor"), main_dpar = "mu"
    )),
    '\n  class = "cor": lkj(2) replaced by lkj(1)',
    fixed = TRUE
  )
})

# sdt_rating()'s parameters are nlpars on aggregated rows and dpars on trial
# rows, where the threshold deltas stay nlpars; a prior written for either
# layout moves to the column the formula uses
test_that(".align_prior_parameters() moves a prior to the parameter type of the formula", {
  skip_on_cran()
  trials <- data.frame(stimulus = rep(0:1, 6), rating = rep(1:4, 3))
  cells <- data.frame(stimulus = 0:1, r1 = 1, r2 = 2, r3 = 3, r4 = 1)
  formula <- bmf(d ~ 1, criterion ~ 1, delta1 ~ 1, delta2 ~ 1)
  mock <- function(data, model) suppressMessages(
    bmm(formula, data, model, backend = "mock", mock_fit = 1, rename = FALSE)
  )
  trial_formula <- mock(trials, sdt_rating("rating", "stimulus", n_ratings = 4,
                                           threshold_type = "log_distance"))$formula
  cell_formula <- mock(cells, sdt_rating(paste0("r", 1:4), "stimulus",
                                         threshold_type = "log_distance"))$formula

  written_for_cells <- brms::set_prior("normal(1, 1)", nlpar = "d") +
    brms::set_prior("exponential(3)", nlpar = "d", class = "sd") +
    brms::set_prior("normal(0, 2)", nlpar = "delta1")
  on_trials <- as.data.frame(.align_prior_parameters(written_for_cells, trial_formula))
  expect_identical(on_trials$dpar, c("d", "d", ""))
  expect_identical(on_trials$nlpar, c("", "", "delta1"))
  expect_identical(on_trials$class, c("b", "sd", "b"))
  expect_identical(on_trials$lb, as.data.frame(written_for_cells)$lb)

  written_for_trials <- brms::set_prior("normal(1, 1)", dpar = "d", class = "Intercept")
  on_cells <- as.data.frame(.align_prior_parameters(written_for_trials, cell_formula))
  expect_identical(unlist(on_cells[c("class", "coef", "dpar", "nlpar")]),
                   c(class = "b", coef = "Intercept", dpar = "", nlpar = "d"))
  expect_identical(.align_prior_parameters(written_for_cells, cell_formula), written_for_cells)

  # an intercept written as class "Intercept" in the column the formula uses
  # is the coefficient too, as brms keeps no class "Intercept" there
  where <- c("class", "coef", "dpar", "nlpar")
  on_trials <- as.data.frame(.align_prior_parameters(written_for_trials, trial_formula))
  expect_identical(unlist(on_trials[where]), c(class = "b", coef = "Intercept", dpar = "d", nlpar = ""))
  on_cells <- as.data.frame(.align_prior_parameters(
    brms::set_prior("normal(1, 1)", nlpar = "d", class = "Intercept"), cell_formula
  ))
  expect_identical(unlist(on_cells[where]), c(class = "b", coef = "Intercept", dpar = "", nlpar = "d"))
  # a centred dpar keeps its class "Intercept"
  centred <- brms::set_prior("normal(0, 1)", dpar = "sigma", class = "Intercept")
  expect_identical(.align_prior_parameters(centred, brms::bf(y ~ x, sigma ~ x)), centred)
})

test_that("a class = 'Intercept' prior on a trial-row sdt_rating() dpar reaches its intercept", {
  skip_on_cran()
  trials <- data.frame(stimulus = rep(0:1, 6), rating = rep(1:4, 3), cond = factor(rep(c("a", "b"), each = 6)))
  fit <- suppressMessages(bmm(
    bmf(d ~ 1 + cond, criterion ~ 1, spacing ~ 1), trials, sdt_rating("rating", "stimulus", n_ratings = 4),
    prior = brms::set_prior("normal(2, 0.3)", dpar = "d", class = "Intercept"),
    backend = "mock", mock_fit = 1, rename = FALSE
  ))
  expect_match(brms::stancode(fit), "lprior += normal_lpdf(b_d[1] | 2, 0.3);", fixed = TRUE)
})

# sdt_rating() moves a prior between nlpar and dpar (.align_prior_parameters());
# the message names the parameter as the user wrote it
test_that("the displaced-prior message labels a moved prior as the user wrote it", {
  skip_on_cran()
  withr::local_options(bmm.silent = 1)
  trials <- data.frame(stimulus = rep(0:1, 6), rating = rep(1:4, 3))
  msgs <- displacement_messages(bmm(
    bmf(d ~ 1, criterion ~ 1, spacing ~ 1), trials, sdt_rating("rating", "stimulus", n_ratings = 4),
    prior = brms::set_prior("normal(0, 1)", nlpar = "sdratio", coef = "Intercept"),
    backend = "mock", mock_fit = 1, rename = FALSE
  ))
  expect_length(msgs, 1)
  expect_match(msgs, 'nlpar = "sdratio", class = "b", coef = "Intercept": normal(0, 1) replaced by constant(0) (sdratio fixed at 0)',
               fixed = TRUE)
})
