skip_on_cran() # cross-model contract file, skipped on CRAN as a whole (ADR 0004, R10)

# mixture2p's parameters are distributional parameters of a custom family, so
# their priors are addressed by dpar rather than by nlpar, and an intercept
# prior carries the Intercept class instead of being stored as class "b" with
# coef "Intercept". Look priors up by parameter rather than by row order.
prior_for <- function(pr, dpar, class, coef = "") {
  pr$prior[pr$dpar == dpar & pr$class == class & pr$coef == coef]
}

test_that("default priors are set correctly with fixed effects only", {
  data <- small_data()
  model <- mixture2p("dev_rad")

  # Intercept only
  formula <- bmf(kappa ~ 1, thetat ~ 1)
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "Intercept"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "Intercept"), "logistic(0, 1)")
  # an intercept-only formula has no population-level coefficients to put an
  # effects prior on, so there is no b row at all
  expect_equal(prior_for(pr, "kappa", "b"), character(0))
  expect_equal(prior_for(pr, "thetat", "b"), character(0))
  # the location parameter is fixed, and brms writes the response parameter's
  # own priors with an empty dpar
  expect_equal(prior_for(pr, "", "Intercept"), "constant(0)")

  # 1 fixed effect + intercept
  formula <- bmf(kappa ~ set_size, thetat ~ set_size)
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "b"), "normal(0, 1)")
  expect_equal(prior_for(pr, "thetat", "b"), "normal(0, 2.5)")
  expect_equal(prior_for(pr, "kappa", "Intercept"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "Intercept"), "logistic(0, 1)")
  expect_equal(prior_for(pr, "", "Intercept"), "constant(0)")

  # 1 fixed effect intercept suppressed
  formula <- bmf(kappa ~ 0 + set_size, thetat ~ 0 + set_size)
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "b"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "b"), "logistic(0, 1)")
  expect_equal(prior_for(pr, "kappa", "Intercept"), character(0))
  expect_equal(prior_for(pr, "", "Intercept"), "constant(0)")

  # 2 fixed effects + intercept
  formula <- bmf(kappa ~ set_size + session, thetat ~ set_size + session)
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "Intercept"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "Intercept"), "logistic(0, 1)")
  expect_equal(prior_for(pr, "kappa", "b"), "normal(0, 1)")
  expect_equal(prior_for(pr, "thetat", "b"), "normal(0, 2.5)")

  # 2 fixed effects + intercept suppressed
  formula <- bmf(kappa ~ 0 + set_size + session, thetat ~ 0 + set_size + session)
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "Intercept"), character(0))
  expect_equal(prior_for(pr, "kappa", "b"), "normal(0, 1)")
  expect_equal(prior_for(pr, "thetat", "b"), "normal(0, 2.5)")
  expect_equal(prior_for(pr, "kappa", "b", "set_size1"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "b", "set_size1"), "logistic(0, 1)")
  expect_equal(prior_for(pr, "kappa", "b", "session2"), "")

  # 2 fixed effects + interaction + intercept
  formula <- bmf(kappa ~ set_size * session, thetat ~ set_size * session)
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "Intercept"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "Intercept"), "logistic(0, 1)")
  expect_equal(prior_for(pr, "kappa", "b"), "normal(0, 1)")

  # 2 fixed effects + interaction + intercept suppressed
  formula <- bmf(kappa ~ 0 + set_size * session, thetat ~ 0 + set_size * session)
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "Intercept"), character(0))
  expect_equal(prior_for(pr, "kappa", "b", "set_size1"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "b", "set_size1"), "logistic(0, 1)")
  expect_equal(prior_for(pr, "kappa", "b", "session2"), "")
  expect_equal(prior_for(pr, "kappa", "b", "set_size2:session2"), "")

  # interaction only between 2 fixed effects
  formula <- bmf(kappa ~ 0 + set_size:session, thetat ~ 0 + set_size:session)
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "Intercept"), character(0))
  expect_equal(prior_for(pr, "kappa", "b"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "b"), "logistic(0, 1)")
})

test_that("without an intercept, interactions after the first one take the effects prior", {
  data <- toy_ezdm_data()
  data$group <- factor(rep(c("old", "young"), each = 10))
  data$domain <- factor(rep(c("color", "color", "shape", "shape"), 5))
  data$cue <- factor(rep(c("no", "retro"), 10))
  model <- ezdm("mean_rt", "var_rt", "n_upper", "n_trials")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + group:domain + group:domain:cue)

  # with brms's Intercept keyword inside the interactions the first term's
  # columns cannot be told apart, and such a formula keeps the rows it had
  pr <- default_prior(bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + Intercept:group + group:cue), data, model)
  expect_equal(prior_for(pr, "ndt", "b"), "normal(-1.5,0.5)")
  expect_equal(pr$prior[pr$dpar == "ndt" & pr$class == "b" & pr$coef != ""], rep("", 4))

  # brms still reads the deprecated lowercase spelling, and warns about it
  pr <- suppressWarnings(default_prior(bmf(drift ~ 1, bound ~ 1, ndt ~ 0 + intercept:group + group:cue), data, model))
  expect_equal(prior_for(pr, "ndt", "b"), "normal(-1.5,0.5)")

  # sum coding renames the cue coefficients and halves what they measure, but
  # they stay differences between the cells of group:domain
  for (contrasts in list(c("contr.treatment", "contr.poly"), c("contr.sum", "contr.poly"))) {
    withr::local_options(contrasts = contrasts)
    pr <- default_prior(formula, data, model)
    expect_setequal(
      pr$coef[pr$dpar == "ndt" & pr$class == "b" & pr$prior == "normal(-1.5,0.5)"],
      c("groupold:domaincolor", "groupold:domainshape", "groupyoung:domaincolor", "groupyoung:domainshape")
    )
    expect_equal(prior_for(pr, "ndt", "b"), "normal(0,0.3)")

    # the prior column of a fit's prior table is empty for a coefficient that
    # inherits the class-level row, so the prior each coefficient is sampled
    # with is read from the Stan code
    fit <- bmm(formula, data, model, backend = "mock", mock_fit = 1, rename = FALSE)
    expect_identical(
      grep("normal_lpdf(b_ndt", strsplit(brms::stancode(fit), "\n")[[1]], fixed = TRUE, value = TRUE),
      paste0("  lprior += normal_lpdf(b_ndt[", 1:8, "] | ", rep(c("-1.5,0.5", "0,0.3"), each = 4), ");")
    )
  }
})


test_that("default priors are set correctly with random effects", {
  data <- small_data()
  model <- mixture2p("dev_rad")

  # Intercept only
  formula <- bmf(kappa ~ 1 + (1 | ID), thetat ~ 1 + (1 | ID))
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "Intercept"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "Intercept"), "logistic(0, 1)")
  expect_equal(prior_for(pr, "kappa", "b"), character(0))
  expect_equal(unique(pr[pr$class == "sd", ]$prior), c("", "exponential(1)"))

  # 1 fixed effect + intercept
  formula <- bmf(kappa ~ set_size + (1 | ID), thetat ~ set_size + (1 | ID))
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "b"), "normal(0, 1)")
  expect_equal(prior_for(pr, "thetat", "b"), "normal(0, 2.5)")
  expect_equal(prior_for(pr, "kappa", "Intercept"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "Intercept"), "logistic(0, 1)")
  expect_equal(prior_for(pr, "", "Intercept"), "constant(0)")
  expect_equal(unique(pr[pr$class == "sd", ]$prior), c("", "exponential(1)"))

  # 1 fixed effect intercept suppressed
  formula <- bmf(kappa ~ 0 + set_size + (1 | ID), thetat ~ 0 + set_size + (1 | ID))
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "b"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "b"), "logistic(0, 1)")
  expect_equal(prior_for(pr, "kappa", "Intercept"), character(0))
  expect_equal(prior_for(pr, "", "Intercept"), "constant(0)")
  expect_equal(unique(pr[pr$class == "sd", ]$prior), c("", "exponential(1)"))

  # 2 fixed effects + intercept
  formula <- bmf(kappa ~ set_size + session + (1 | ID), thetat ~ set_size + session + (1 | ID))
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "Intercept"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "Intercept"), "logistic(0, 1)")
  expect_equal(prior_for(pr, "kappa", "b"), "normal(0, 1)")
  expect_equal(unique(pr[pr$class == "sd", ]$prior), c("", "exponential(1)"))

  # 2 fixed effects + intercept suppressed
  formula <- bmf(kappa ~ 0 + set_size + session + (1 | ID), thetat ~ 0 + set_size + session + (1 | ID))
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "Intercept"), character(0))
  expect_equal(prior_for(pr, "kappa", "b"), "normal(0, 1)")
  expect_equal(prior_for(pr, "kappa", "b", "set_size1"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "b", "set_size1"), "logistic(0, 1)")
  expect_equal(prior_for(pr, "kappa", "b", "session2"), "")
  expect_equal(unique(pr[pr$class == "sd", ]$prior), c("", "exponential(1)"))

  # 2 fixed effects + interaction + intercept
  formula <- bmf(kappa ~ set_size * session + (1 | ID), thetat ~ set_size * session + (1 | ID))
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "Intercept"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "Intercept"), "logistic(0, 1)")
  expect_equal(prior_for(pr, "kappa", "b"), "normal(0, 1)")
  expect_equal(unique(pr[pr$class == "sd", ]$prior), c("", "exponential(1)"))

  # 2 fixed effects + interaction + intercept suppressed
  formula <- bmf(kappa ~ 0 + set_size * session + (1 | ID), thetat ~ 0 + set_size * session + (1 | ID))
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "Intercept"), character(0))
  expect_equal(prior_for(pr, "kappa", "b", "set_size1"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "b", "set_size1"), "logistic(0, 1)")
  expect_equal(prior_for(pr, "kappa", "b", "session2"), "")
  expect_equal(prior_for(pr, "kappa", "b", "set_size2:session2"), "")
  expect_equal(unique(pr[pr$class == "sd", ]$prior), c("", "exponential(1)"))

  # interaction only between 2 fixed effects
  formula <- bmf(kappa ~ 0 + set_size:session + (1 | ID), thetat ~ 0 + set_size:session + (1 | ID))
  pr <- default_prior(formula, data, model)
  expect_equal(prior_for(pr, "kappa", "Intercept"), character(0))
  expect_equal(prior_for(pr, "kappa", "b"), "normal(2, 1)")
  expect_equal(prior_for(pr, "thetat", "b"), "logistic(0, 1)")
  expect_equal(unique(pr[pr$class == "sd", ]$prior), c("", "exponential(1)"))
})


test_that("mixture3p mixing weights get an effects prior on the softmax scale", {
  data <- small_data()
  model <- mixture3p("dev_rad", nt_features = paste0("col_nt", 1:7), set_size = "set_size")

  # set_size as predictor requires a suppressed intercept in this model
  formula <- bmf(kappa ~ 1, thetat ~ session, thetant ~ 0 + set_size)
  pr <- suppressWarnings(default_prior(formula, data, model))
  b_rows <- pr[pr$coef == "" & pr$class == "b", ]
  expect_equal(b_rows[b_rows$dpar == "thetat", ]$prior, "normal(0, 2.5)")
  expect_equal(b_rows[b_rows$dpar == "thetant", ]$prior, "logistic(0, 1)")
  # the likelihood has no non-target component at set size 1, so nothing pins it
  expect_false(any(grepl("constant", pr[pr$dpar == "thetant", ]$prior)))

  formula <- bmf(kappa ~ 1, thetat ~ 1, thetant ~ 0 + set_size + session)
  pr <- suppressWarnings(default_prior(formula, data, model))
  b_rows <- pr[pr$coef == "" & pr$class == "b", ]
  expect_equal(b_rows[b_rows$dpar == "thetant", ]$prior, "normal(0, 2.5)")
})

test_that("default priors are set correctly with fixed effects only and sdm model", {
  data <- small_data()
  model <- sdm("dev_rad")

  # Intercept only
  formula <- bmf(kappa ~ 1, c ~ 1)
  pr <- default_prior(formula, data, model)
  expect_equal(pr[pr$class == "Intercept", ]$prior, c("student_t(5, 2, 0.75)", "student_t(5, 1.75, 0.75)", "constant(0)"))
  expect_equal(pr[pr$coef == "" & pr$class == "b", ]$prior, character(0))

  # 1 fixed effect + intercept
  formula <- bmf(kappa ~ set_size, c ~ set_size)
  pr <- default_prior(formula, data, model)
  expect_equal(pr[pr$coef == "" & pr$class == "b", ]$prior, c("normal(0, 1)", "normal(0, 1)"))
  expect_equal(pr[pr$class == "Intercept", ]$prior, c("student_t(5, 2, 0.75)", "student_t(5, 1.75, 0.75)", "constant(0)"))

  # 1 fixed effect intercept suppressed
  formula <- bmf(kappa ~ 0 + set_size, c ~ 0 + set_size)
  pr <- default_prior(formula, data, model)
  expect_equal(pr[pr$coef == "" & pr$class == "b", ]$prior, c("student_t(5, 2, 0.75)", "student_t(5, 1.75, 0.75)"))
  expect_equal(pr[pr$class == "Intercept", ]$prior, c("constant(0)"))

  # 2 fixed effects + intercept
  formula <- bmf(kappa ~ set_size + session, c ~ set_size + session)
  pr <- default_prior(formula, data, model)
  expect_equal(pr[pr$class == "Intercept", ]$prior, c("student_t(5, 2, 0.75)", "student_t(5, 1.75, 0.75)", "constant(0)"))
  expect_equal(pr[pr$coef == "" & pr$class == "b", ]$prior, c("normal(0, 1)", "normal(0, 1)"))

  # 2 fixed effects + intercept suppressed
  formula <- bmf(kappa ~ 0 + set_size + session, c ~ 0 + set_size + session)
  pr <- default_prior(formula, data, model)
  expect_equal(pr[pr$class == "Intercept", ]$prior, "constant(0)")
  expect_equal(pr[pr$coef == "" & pr$class == "b", ]$prior, c("normal(0, 1)", "normal(0, 1)"))
  expect_equal(pr[pr$coef == "set_size1" & pr$class == "b", ]$prior, c("student_t(5, 2, 0.75)", "student_t(5, 1.75, 0.75)"))
  expect_equal(pr[pr$coef == "session2" & pr$class == "b", ]$prior, c("", ""))

  # 2 fixed effects + interaction + intercept
  formula <- bmf(kappa ~ set_size * session, c ~ set_size * session)
  pr <- default_prior(formula, data, model)
  expect_equal(pr[pr$class == "Intercept", ]$prior, c("student_t(5, 2, 0.75)", "student_t(5, 1.75, 0.75)", "constant(0)"))
  expect_equal(pr[pr$coef == "" & pr$class == "b", ]$prior, c("normal(0, 1)", "normal(0, 1)"))

  # 2 fixed effects + interaction + intercept suppressed
  formula <- bmf(kappa ~ 0 + set_size * session, c ~ 0 + set_size * session)
  pr <- default_prior(formula, data, model)
  expect_equal(pr[pr$class == "Intercept", ]$prior, c("constant(0)"))
  expect_equal(pr[pr$coef == "" & pr$class == "b", ]$prior, c("normal(0, 1)", "normal(0, 1)"))
  expect_equal(pr[pr$coef == "set_size1" & pr$class == "b", ]$prior, c("student_t(5, 2, 0.75)", "student_t(5, 1.75, 0.75)"))
  expect_equal(pr[pr$coef == "session2" & pr$class == "b", ]$prior, c("", ""))
  expect_equal(pr[pr$coef == "set_size2:session2" & pr$class == "b", ]$prior, c("", ""))

  # interaction only between 2 fixed effects
  formula <- bmf(kappa ~ 0 + set_size:session, c ~ 0 + set_size:session)
  pr <- default_prior(formula, data, model)
  expect_equal(pr[pr$class == "Intercept", ]$prior, "constant(0)")
  expect_equal(pr[pr$coef == "" & pr$class == "b", ]$prior, c("student_t(5, 2, 0.75)", "student_t(5, 1.75, 0.75)"))
})

test_that("the main prior reaches every coefficient of a first predictor of any type (#760)", {
  data <- data.frame(
    y = seq(-3, 3, length.out = 40),
    cond = rep(c("A", "B"), each = 20),
    session = factor(rep(rep(c("s1", "s2"), each = 10), 2)),
    ss = rep(c(2L, 4L), each = 20)
  )
  data$cond_lgl <- data$cond == "A"
  data$cond_unused <- factor(data$cond, levels = c("A", "B", "C"))
  data$cond_punct <- factor(ifelse(data$cond == "A", "set size 2", "a-b"))
  # brms names a coefficient after the values that occur, drops spaces and
  # writes "-" as "M"
  expected <- list(
    "0 + cond + session" = c("condA", "condB"),
    "0 + cond_lgl + session" = c("cond_lglFALSE", "cond_lglTRUE"),
    "0 + cond_unused + session" = c("cond_unusedA", "cond_unusedB"),
    "0 + cond_punct + session" = c("cond_punctaMb", "cond_punctsetsize2"),
    "0 + factor(ss) + session" = c("factorss2", "factorss4"),
    "0 + cond + session + cond:session" = c("condA", "condB")
  )
  for (rhs in names(expected)) {
    pr <- default_prior(bmf(stats::as.formula(paste("c ~", rhs)), kappa ~ 1), data, sdm("y"))
    main <- pr[pr$dpar == "c" & pr$class == "b" & pr$prior == "student_t(5, 2, 0.75)", ]
    expect_equal(sort(main$coef), expected[[rhs]], info = rhs)
  }

  # brm()'s drop_unused_levels = FALSE keeps the unused level as a coefficient,
  # and the main prior has to follow it
  pr <- default_prior(bmf(c ~ 0 + cond_unused + session, kappa ~ 1), data, sdm("y"), drop_unused_levels = FALSE)
  main <- pr[pr$dpar == "c" & pr$class == "b" & pr$prior == "student_t(5, 2, 0.75)", ]
  expect_equal(sort(main$coef), c("cond_unusedA", "cond_unusedB", "cond_unusedC"))
})

test_that("a freed mu and brms's Intercept keyword keep the main prior with several predictors (#760)", {
  data <- data.frame(
    y = seq(-3, 3, length.out = 40),
    cond = rep(c("A", "B"), each = 20),
    session = factor(rep(rep(c("s1", "s2"), each = 10), 2)),
    x = seq(0, 1, length.out = 40)
  )
  data$cond_fct <- factor(data$cond)
  # mu is the family's own parameter, which brms addresses without a prefix
  for (first in c("cond", "cond_fct")) {
    formula <- bmf(stats::as.formula(paste("mu ~ 0 +", first, "+ session")), c ~ 1, kappa ~ 1)
    pr <- default_prior(formula, data, sdm("y"))
    main <- pr[pr$dpar == "" & pr$class == "b" & pr$prior == "normal(0, 0.5)", ]
    expect_equal(sort(main$coef), paste0(first, c("A", "B")), info = first)
  }

  # brms's Intercept keyword gives an intercept column instead of the levels
  pr <- default_prior(bmf(c ~ 0 + Intercept + cond + session, kappa ~ 1), data, sdm("y"))
  main <- pr[pr$dpar == "c" & pr$class == "b" & pr$prior == "student_t(5, 2, 0.75)", ]
  expect_equal(main$coef, "Intercept")
  pr <- default_prior(bmf(c ~ 0 + x + Intercept + session, kappa ~ 1), data, sdm("y"))
  main <- pr[pr$dpar == "c" & pr$class == "b" & pr$prior == "student_t(5, 2, 0.75)", ]
  expect_equal(main$coef, "x")
  # a later Intercept takes the main prior when the first predictor's columns
  # are not named like its term, even behind a numeric that is
  for (rhs in c("0 + cond + session + Intercept", "0 + cond + x + Intercept")) {
    pr <- default_prior(bmf(stats::as.formula(paste("c ~", rhs)), kappa ~ 1), data, sdm("y"))
    main <- pr[pr$dpar == "c" & pr$class == "b" & pr$prior == "student_t(5, 2, 0.75)", ]
    expect_equal(main$coef, "Intercept", info = rhs)
  }
  # a call as first term keeps the main prior on its own column, which brms
  # names apart from the term (IxE2)
  pr <- default_prior(bmf(c ~ 0 + I(x^2) + x + Intercept:session, kappa ~ 1), data, sdm("y"))
  main <- pr[pr$dpar == "c" & pr$class == "b" & pr$prior == "student_t(5, 2, 0.75)", ]
  expect_equal(main$coef, "IxE2")
})

test_that("brms's Intercept keyword only inside an interaction stops with the way out", {
  data <- data.frame(
    y = seq(-3, 3, length.out = 40),
    cond = rep(c("A", "B"), each = 20),
    session = factor(rep(rep(c("s1", "s2"), each = 10), 2)),
    x = seq(0, 1, length.out = 40)
  )
  # x's column is named like its term, but x is not the first predictor
  for (rhs in c("0 + cond + Intercept:session", "0 + Intercept:cond + session",
                "0 + cond + Intercept:session + x")) {
    expect_error(
      default_prior(bmf(stats::as.formula(paste("c ~", rhs)), kappa ~ 1), data, sdm("y")),
      "Write `Intercept` as a term of its own (c ~ 0 + Intercept + ...)",
      fixed = TRUE, info = rhs
    )
  }
})

test_that("bmm() fits a no-intercept formula led by a character column (#760)", {
  data <- data.frame(
    y = seq(-3, 3, length.out = 40),
    cond = rep(c("A", "B"), each = 20),
    session = factor(rep(rep(c("s1", "s2"), each = 10), 2)),
    id = factor(rep(c("p1", "p2"), 20)),
    mean_rt = 0.7, var_rt = 0.04, n_upper = 70L, n_trials = 100L
  )
  m3_data <- small_data(oberauer_lewandowsky_2019_e1)
  m3_data$cond <- rep(c("A", "B"), length.out = nrow(m3_data))
  m3_data$session <- factor(rep(c("s1", "s1", "s2", "s2"), length.out = nrow(m3_data)))
  # m3's c is a brms nlpar, the others dpars: a prior row carries the two
  # kinds in different columns
  cases <- list(
    list(bmf(c ~ 0 + cond + session + (0 + cond | id), kappa ~ 1), sdm("y"), data, "student_t(5, 2, 0.75)"),
    list(bmf(kappa ~ 0 + cond + session, thetat ~ 1), mixture2p("y"), data, "normal(2, 1)"),
    list(bmf(drift ~ 0 + cond + session, bound ~ 1, ndt ~ 1),
         ezdm("mean_rt", "var_rt", "n_upper", "n_trials"), data, "normal(0,2)"),
    list(bmf(c ~ 0 + cond + session, a ~ 1),
         m3(resp_cats = c("corr", "other", "npl"), num_options = c("n_corr", "n_other", "n_npl"),
            choice_rule = "simple", version = "ss"), m3_data, "normal(3,1)")
  )
  for (case in cases) {
    par <- names(case[[1]])[1]
    fit <- suppressMessages(bmm(case[[1]], case[[3]], case[[2]], backend = "mock", mock_fit = 1, rename = FALSE))
    ps <- brms::prior_summary(fit)
    main <- ps[(ps$dpar == par | ps$nlpar == par) & ps$class == "b" & ps$prior == case[[4]], ]
    expect_equal(sort(main$coef), c("condA", "condB"), info = par)
  }
})


test_that("default priors work when there are no fixed parameters", {
  formula <- bmf(
    mu ~ 1,
    c ~ 1,
    kappa ~ 1
  )

  pr <- default_prior(formula, small_data(), sdm("dev_rad"))
  expect_s3_class(pr, "brmsprior")
})

sd_rows <- function(pr) {
  pr[pr$class == "sd" & pr$coef == "" & pr$group == "" & pr$prior != "", ]
}

test_that("an sd default becomes one blanket prior per parameter with random effects", {
  data <- small_data()
  model <- mixture2p("dev_rad")
  model$default_priors$kappa$sd <- "exponential(1)"
  model$default_priors$thetat$sd <- "exponential(2)"

  # random intercepts on both parameters
  pr <- default_prior(bmf(kappa ~ 1 + (1 | ID), thetat ~ 1 + (1 | ID)), data, model)
  sd_pr <- sd_rows(pr)
  expect_equal(nrow(sd_pr), 2)
  expect_equal(sd_pr[sd_pr$dpar == "kappa", ]$prior, "exponential(1)")
  expect_equal(sd_pr[sd_pr$dpar == "thetat", ]$prior, "exponential(2)")

  # random intercept + slope: still a single blanket row
  pr <- default_prior(bmf(kappa ~ set_size + (set_size | ID), thetat ~ 1), data, model)
  sd_pr <- sd_rows(pr)
  expect_equal(nrow(sd_pr), 1)
  expect_equal(sd_pr$dpar, "kappa")
  expect_false(any(pr$class == "sd" & pr$dpar == "thetat"))

  # random slope without random intercept
  pr <- default_prior(bmf(kappa ~ set_size + (0 + set_size | ID), thetat ~ 1), data, model)
  expect_equal(sd_rows(pr)$prior, "exponential(1)")

  # crossed grouping factors share the one blanket row
  pr <- default_prior(bmf(kappa ~ 1 + (1 | ID) + (1 | session), thetat ~ 1), data, model)
  expect_equal(nrow(sd_rows(pr)), 1)
  expect_setequal(unique(pr[pr$class == "sd" & pr$dpar == "kappa", ]$group), c("", "ID", "session"))
})

test_that("no sd prior is emitted for a parameter without random effects", {
  data <- small_data()
  model <- mixture2p("dev_rad")
  model$default_priors$kappa$sd <- "exponential(1)"

  pr <- default_prior(bmf(kappa ~ 1, thetat ~ 1), data, model)
  expect_false(any(pr$class == "sd"))

  # brms rejects priors on non-existent parameters only when the model is built
  fit <- bmm(bmf(kappa ~ 1, thetat ~ 1), data, model,
    backend = "mock", mock_fit = 1, rename = FALSE
  )
  expect_false(any(fit$prior$class == "sd"))
})

test_that("sd defaults are set for distributional parameters", {
  data <- small_data()
  model <- sdm("dev_rad")
  model$default_priors$c$sd <- "exponential(3)"
  model$default_priors$kappa$sd <- NULL

  pr <- default_prior(bmf(c ~ 1 + (1 | ID), kappa ~ 1 + (1 | ID)), data, model)
  sd_pr <- sd_rows(pr)
  expect_equal(sd_pr[sd_pr$dpar == "c", ]$prior, "exponential(3)")
  # brms keeps its own dpar-level default where bmm sets none
  expect_equal(sd_pr[sd_pr$dpar == "kappa", ]$prior, "student_t(3, 0, 2.5)")
})

test_that("user sd priors take precedence over the sd default", {
  data <- small_data()
  model <- mixture2p("dev_rad")
  model$default_priors$kappa$sd <- "exponential(1)"
  formula <- bmf(kappa ~ 1 + (1 | ID), thetat ~ 1)

  # same key as the default: the default row is replaced
  fit <- bmm(formula, data, model,
    prior = brms::prior_("normal(0, 0.5)", class = "sd", dpar = "kappa"),
    backend = "mock", mock_fit = 1, rename = FALSE
  )
  expect_equal(sd_rows(fit$prior)$prior, "normal(0, 0.5)")
  expect_false("exponential(1)" %in% fit$prior$prior)

  # more specific key: both rows survive and brms applies the user's
  fit <- bmm(formula, data, model,
    prior = brms::prior_("normal(0, 0.5)", class = "sd", group = "ID", dpar = "kappa"),
    backend = "mock", mock_fit = 1, rename = FALSE
  )
  expect_true("exponential(1)" %in% fit$prior$prior)
  expect_match(brms::stancode(fit), "normal_lpdf(sd_1 | 0, 0.5)", fixed = TRUE)
  expect_no_match(brms::stancode(fit), "exponential_lpdf(sd_1", fixed = TRUE)
})

test_that("bmm.default_priors = FALSE also disables the sd defaults", {
  withr::local_options(bmm.default_priors = FALSE)
  model <- mixture2p("dev_rad")
  model$default_priors$kappa$sd <- "exponential(1)"

  pr <- default_prior(bmf(kappa ~ 1 + (1 | ID), thetat ~ 1), small_data(), model)
  expect_false("exponential(1)" %in% pr$prior)
})

cor_default <- function(pr) {
  pr[pr$class == "cor" & pr$group == "", ]$prior
}

test_that("correlated random effects get an lkj(2) default on their correlations", {
  data <- small_data()
  model <- mixture2p("dev_rad")

  pr <- default_prior(bmf(kappa ~ set_size + (set_size | ID), thetat ~ 1), data, model)
  expect_equal(cor_default(pr), "lkj(2)")

  pr <- default_prior(bmf(kappa ~ 0 + set_size + (0 + set_size | ID), thetat ~ 1), data, model)
  expect_equal(cor_default(pr), "lkj(2)")

  # an ID shared across parameters builds one correlation matrix out of two intercepts
  pr <- default_prior(bmf(kappa ~ 1 + (1 | q | ID), thetat ~ 1 + (1 | q | ID)), data, model)
  expect_equal(cor_default(pr), "lkj(2)")
})

test_that("no cor prior is emitted for a model without a correlation matrix", {
  data <- small_data()
  model <- mixture2p("dev_rad")
  no_cor <- list(
    intercept_only = bmf(kappa ~ 1 + (1 | ID), thetat ~ 1),
    uncorrelated = bmf(kappa ~ set_size + (set_size || ID), thetat ~ 1),
    separate_parameters = bmf(kappa ~ 1 + (1 | ID), thetat ~ 1 + (1 | ID)),
    no_ranef = bmf(kappa ~ 1, thetat ~ 1)
  )

  for (formula in no_cor) {
    expect_false(any(default_prior(formula, data, model)$class == "cor"))
  }

  # brms rejects priors on non-existent parameters only when the model is built
  for (formula in no_cor[c("intercept_only", "uncorrelated")]) {
    expect_no_error(bmm(formula, data, model, backend = "mock", mock_fit = 1, rename = FALSE))
  }
})

test_that("the lkj default reaches the Stan code and yields to a user prior", {
  data <- small_data()
  model <- mixture2p("dev_rad")
  formula <- bmf(kappa ~ set_size + (set_size | ID), thetat ~ 1)

  fit <- bmm(formula, data, model, backend = "mock", mock_fit = 1, rename = FALSE)
  expect_match(brms::stancode(fit), "lkj_corr_cholesky_lpdf(L_1 | 2)", fixed = TRUE)

  fit <- bmm(formula, data, model,
    prior = brms::prior_("lkj(4)", class = "cor"),
    backend = "mock", mock_fit = 1, rename = FALSE
  )
  # a fitted object stores the row as class "L", so the Stan code is the evidence
  expect_match(brms::stancode(fit), "lkj_corr_cholesky_lpdf(L_1 | 4)", fixed = TRUE)
  expect_no_match(brms::stancode(fit), "lkj_corr_cholesky_lpdf(L_1 | 2)", fixed = TRUE)
})

test_that("a fit's stored correlation prior replaces the cor default on a refit", {
  data <- small_data()
  model <- mixture2p("dev_rad")
  formula <- bmf(kappa ~ set_size + (set_size | ID), thetat ~ 1)
  fit <- bmm(formula, data, model,
    prior = brms::prior_("lkj(4)", class = "cor"),
    backend = "mock", mock_fit = 1, rename = FALSE
  )

  # update() feeds the stored prior back as the user prior, and a fit stores the
  # row as class "L": next to a "cor" default brms sees a duplicated prior
  expect_true("L" %in% fit$prior$class)
  refit <- bmm(formula, data, model,
    prior = fit$prior,
    backend = "mock", mock_fit = 1, rename = FALSE
  )
  expect_match(brms::stancode(refit), "lkj_corr_cholesky_lpdf(L_1 | 4)", fixed = TRUE)
})

test_that("bmm.default_priors = FALSE also disables the cor default", {
  withr::local_options(bmm.default_priors = FALSE)
  pr <- default_prior(
    bmf(kappa ~ set_size + (set_size | ID), thetat ~ 1), small_data(), mixture2p("dev_rad")
  )
  expect_equal(cor_default(pr), "lkj(1)")
})

sd_default <- function(pr, par) {
  rows <- sd_rows(pr)
  rows[rows$nlpar == par | rows$dpar == par, ]$prior
}

test_that("every model ships an sd default on the link scale of each parameter", {
  # the rates are one per parameter meaning: 1 for the parameters that carry
  # the between-subject spread, 2 for the scale-like ones (see each provider)
  withr::local_options(bmm.silent = 2)
  for (name in names(cases <- model_test_cases("sd_default"))) {
    case <- cases[[name]]
    # the toy RT data have a 50% error rate, which cswald "simple" warns about
    pr <- suppressWarnings(default_prior(case$formula, case$data, case$model))
    rows <- sd_rows(pr)
    expect_setequal(c(rows$nlpar, rows$dpar)[c(rows$nlpar, rows$dpar) != ""], names(case$sd))
    for (par in names(case$sd)) {
      expect_equal(sd_default(pr, par), case$sd[[par]], label = paste(name, par))
    }
  }
})

test_that("a freed mu gets regularizing main, effects and sd priors on the tan_half scale", {
  data <- small_data()

  pr <- default_prior(bmf(mu ~ 1 + set_size + (1 | ID), c ~ 1, kappa ~ 1), data, sdm("dev_rad"))
  expect_equal(pr[pr$class == "Intercept" & pr$dpar == "", ]$prior, "normal(0, 0.5)")
  expect_equal(pr[pr$class == "b" & pr$coef == "" & pr$dpar == "", ]$prior, "normal(0, 0.25)")
  # brms treats mu as its own parameter, so its sd row is the global one
  expect_equal(pr[pr$class == "sd" & pr$coef == "" & pr$group == "" & pr$dpar == "" & pr$nlpar == "", ]$prior, "exponential(4)")

  pr <- default_prior(bmf(mu ~ 0 + session + (1 | ID), kappa ~ 1, thetat ~ 1), data, mixture2p("dev_rad"))
  expect_equal(pr[pr$class == "b" & pr$coef == "" & pr$dpar == "", ]$prior, "normal(0, 0.5)")
  expect_equal(pr[pr$class == "sd" & pr$coef == "" & pr$group == "" & pr$dpar == "" & pr$nlpar == "", ]$prior, "exponential(4)")
})

test_that("mock fits carry class-level b and sd priors for every formula shape and contrast coding", {
  withr::local_options(bmm.sort_data = FALSE)
  expect_defaults_applied <- function(fit, pars, re_pars) {
    pr <- fit$prior
    class_rows <- pr[pr$coef == "" & pr$group == "" & (pr$nlpar %in% pars | pr$dpar %in% pars), ]
    b_rows <- class_rows[class_rows$class == "b", ]
    expect_true(all(!b_rows$prior %in% c("", "(flat)")), label = "class-level b priors are not flat")
    sd_rows <- class_rows[class_rows$class == "sd", ]
    expect_setequal(c(sd_rows$nlpar, sd_rows$dpar)[c(sd_rows$nlpar, sd_rows$dpar) != ""], re_pars)
    expect_true(all(grepl("^exponential", sd_rows$prior)))
  }

  data <- small_data()
  model <- mixture2p("dev_rad")
  formulas <- list(
    bmf(kappa ~ set_size + (1 | ID), thetat ~ session + (1 | ID)),
    bmf(kappa ~ 0 + set_size + (0 + set_size || ID), thetat ~ 0 + set_size + session),
    bmf(kappa ~ set_size * session + (1 | ID), thetat ~ session)
  )
  re_pars <- list(c("kappa", "thetat"), "kappa", "kappa")
  for (contrasts in list(c("contr.treatment", "contr.poly"), c("contr.sum", "contr.poly"))) {
    withr::local_options(contrasts = contrasts)
    for (i in seq_along(formulas)) {
      fit <- bmm(formulas[[i]], data, model, backend = "mock", mock_fit = 1, rename = FALSE)
      expect_defaults_applied(fit, c("kappa", "thetat"), re_pars[[i]])
    }
  }

  fit <- bmm(bmf(kappa ~ set_size + (1 | ID), c ~ 0 + set_size + (0 + set_size || ID)), data, sdm("dev_rad"),
    backend = "mock", mock_fit = 1, rename = FALSE)
  expect_defaults_applied(fit, c("kappa", "c"), c("kappa", "c"))

  model <- m3(resp_cats = c("corr", "other", "npl"), num_options = c("n_corr", "n_other", "n_npl"),
    choice_rule = "softmax", version = "ss")
  fit <- bmm(bmf(c ~ 1 + cond + (1 + cond || ID), a ~ 1 + cond + (1 | ID)), oberauer_lewandowsky_2019_e1, model,
    backend = "mock", mock_fit = 1, rename = FALSE)
  expect_defaults_applied(fit, c("c", "a"), c("c", "a"))

  withr::local_seed(255)
  dat <- mpt_2htm_data(n_id = 2)
  dat$cond <- rep(c("x", "y"), 2)
  fit <- bmm(bmf(D ~ 1 + cond + (1 | id), g ~ 1 + cond), dat, mpt(mpt_2htm_trees(), "item_type"),
    backend = "mock", mock_fit = 1, rename = FALSE)
  expect_defaults_applied(fit, c("D", "g"), "D")
})

test_that("default priors work when there are non-linear transformations of default parameters", {
  withr::local_options(bmm.silent = 2)
  expect_warning(
    dp <- default_prior(
      object = bmmformula(c ~ exp(nlc), nlc ~ 1),
      data = small_data(),
      model = sdm(resp_error = "dev_rad")
    ),
    "without a prior, which get flat priors: 'nlc'.", fixed = TRUE
  )
  expect_true(!("c" %in% dp$dpar))
  expect_true("nlc" %in% dp$nlpar)
})

test_that("sdt_yn emits an sd prior only for parameters with random effects", {
  data <- broeder_schuetz_2009_e3
  model <- sdt_yn(response = "n_old", stimulus = "stimulus", n_trials = "n_trials")

  # default_prior() alone does not validate a prior against the model, so the
  # no-random-effects case is only provable through a fit
  formula_fixed <- bmf(d ~ 1, criterion ~ 0 + condition, sdratio ~ 1)
  fit <- bmm(formula_fixed, data, model, backend = "mock", mock_fit = 1, rename = FALSE)
  expect_false(any(fit$prior$class == "sd"))
})

test_that("an offset-only formula gets no default main prior on a distributional parameter (#689)", {
  data <- small_data()
  data$log_kappa <- log(5)
  model <- mixture2p("dev_rad")

  pr <- default_prior(bmf(kappa ~ 0 + offset(log_kappa), thetat ~ 1), data, model)
  expect_false(any(pr$dpar == "kappa" & pr$class %in% c("b", "Intercept") & pr$source == "user"))
  expect_false(any(pr$coef == "NA"))
  expect_match(stancode(bmf(kappa ~ 0 + offset(log_kappa), thetat ~ 1), data, model), "offsets_kappa")
})

test_that("a parameter formula with no terms gets no default prior (#689)", {
  data <- small_data()
  model <- mixture2p("dev_rad")

  pr <- default_prior(bmf(kappa ~ 1, thetat ~ 0), data, model)
  expect_false(any(pr$dpar == "thetat" & pr$source == "user"))
  # brms initialises every linear predictor at zero, so only the absence of an
  # added term separates thetat ~ 0 from thetat ~ 1
  sc <- stancode(bmf(kappa ~ 1, thetat ~ 0), data, model)
  expect_match(sc, "thetat = inv_logit\\(thetat\\);")
  expect_no_match(sc, "thetat \\+=")
})

test_that("an offset-only formula with group-level terms keeps its default sd prior (#689)", {
  data <- small_data()
  data$log_kappa <- log(5)
  model <- mixture2p("dev_rad")

  pr <- default_prior(bmf(kappa ~ 0 + offset(log_kappa) + (1 | ID), thetat ~ 1), data, model)
  expect_equal(sd_rows(pr)$dpar, "kappa")
  expect_false(any(pr$coef == "NA"))
})

test_that("an offset-only formula gets no default main prior on a non-linear parameter (#689)", {
  withr::local_seed(255)
  dat <- mpt_2htm_data(n_id = 2)
  dat$logit_D <- 0.5
  model <- mpt(mpt_2htm_trees(), "item_type")
  formula <- bmf(D ~ 0 + offset(logit_D), g ~ 1)

  pr <- default_prior(formula, dat, model)
  expect_false(any(pr$nlpar == "D" & pr$class == "b" & pr$source == "user"))
  expect_false(any(pr$coef == "NA"))
  expect_match(stancode(formula, dat, model), "offsets_D")
})

test_that("mixture3p fixes K per observation through an offset (#689)", {
  data <- small_data()
  data$log_K <- log(3)
  model <- mixture3p("dev_rad", nt_features = paste0("col_nt", 1:7), set_size = "set_size",
                     version = "slot_averaging")
  expect_match(stancode(bmf(kappa ~ 1, K ~ 0 + offset(log_K), ptarget ~ 1), data, model), "offsets_K")
})
