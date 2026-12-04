nt_model <- function(...) {
  mixture3p("dev_rad", nt_features = "col_nt", set_size = "set_size", regex = TRUE, ...)
}

test_that("mixture3p() and dmixture3p() default to 81 quadrature nodes", {
  # 41 nodes hold the log likelihood to about 1e-3 and step by as much where
  # the gamma shape crosses 2; 81 hold it to 4e-7 for kappa up to 1000 (#695)
  expect_equal(nt_model(variable_precision = TRUE)$vp_nodes, 81L)
  expect_equal(formals(mixture3p)$vp_nodes, 81L)
  expect_equal(formals(dmixture3p)$vp_nodes, 81L)
})

test_that("mixture3p() exposes the parameters each version implies", {
  expect_equal(names(nt_model()$parameters), c("mu", "kappa", "thetat", "thetant"))
  expect_equal(
    names(nt_model(version = "slot")$parameters), c("mu", "kappa", "K", "ptarget")
  )
  expect_equal(
    names(nt_model(variable_precision = TRUE)$parameters),
    c("mu", "kappa", "tau", "thetat", "thetant")
  )
  expect_equal(
    class(nt_model(version = "slot_averaging")),
    c("bmmodel", "circular", "non_targets", "mixture3p", "mixture3p_slot_averaging")
  )
  expect_error(nt_model(version = "slots"), "should be one of")
  expect_error(nt_model(vp_nodes = 21), "at least 41")
})

test_that("the capacity versions put effects priors on K and ptarget", {
  for (version in c("slot", "slot_averaging")) {
    pr <- default_prior(
      bmf(kappa ~ 1, K ~ 1 + session, ptarget ~ 1 + session), small_data(),
      mixture3p("dev_rad", nt_features = paste0("col_nt", 1:7), set_size = "set_size",
                version = version)
    )
    expect_equal(pr[pr$class == "b" & pr$coef == "" & pr$dpar == "K", ]$prior, "normal(0, 0.3)")
    expect_equal(pr[pr$class == "b" & pr$coef == "" & pr$dpar == "ptarget", ]$prior, "normal(0, 0.5)")
    # ptarget = 1 - the swap probability it replaced, so its intercept prior is the mirror image
    expect_equal(pr[pr$class == "Intercept" & pr$dpar == "ptarget", ]$prior, "logistic(1, 1)")
  }
})

# The previous implementation was a brms mixture whose weights were a softmax
# over the target, the active non-targets and guessing, with a -100 sentinel
# switching off the components a trial's set size did not have. That is what
# .mixture3p_softmax_weights() has to reproduce.
test_that("the simple version reproduces the softmax weights it replaces", {
  previous <- function(thetat, thetant, set_size, max_set_size) {
    theta <- c(thetat, rep(-100, max_set_size - 1), 0)
    active <- seq_len(set_size - 1)
    theta[1 + active] <- thetant + log(1 / (set_size - 1))
    exp(theta - matrixStats::logSumExp(theta))
  }
  for (set_size in c(1, 2, 4, 8)) {
    weights <- .mixture3p_softmax_weights(0.7, -0.4, set_size)
    expect_equal(
      c(exp(weights$logw), exp(weights$logw_guess)),
      previous(0.7, -0.4, set_size, 8)[c(seq_len(set_size), 9)],
      tolerance = 1e-12
    )
  }
})

test_that("dmixture3p() reproduces the mixture it replaces", {
  x <- seq(-pi, pi, length.out = 40)
  mu <- c(0, 2, -1.5)
  previous <- function(x, mu, kappa, p_mem, p_nt) {
    components <- vapply(mu, function(m) {
      brms::dvon_mises(x, mu = m, kappa = kappa, log = TRUE)
    }, numeric(length(x)))
    probs <- c(p_mem, rep(p_nt / (length(mu) - 1), length(mu) - 1))
    matrixStats::rowLogSumExps(cbind(
      sweep(components, 2, log(probs), `+`),
      log(1 - p_mem - p_nt) + stats::dunif(x, -pi, pi, log = TRUE)
    ))
  }
  for (kappa in c(1, 6, 30)) {
    expect_equal(
      dmixture3p(x, mu = mu, kappa = kappa, p_mem = 0.6, p_nt = 0.2, log = TRUE),
      previous(x, mu, kappa, 0.6, 0.2),
      tolerance = 1e-12
    )
  }
})

test_that("dmixture3p() is a normalised density", {
  total <- stats::integrate(
    function(x) dmixture3p(x, mu = c(0, 2, -1.5), kappa = 6, p_mem = 0.6, p_nt = 0.2),
    -pi, pi
  )
  expect_equal(total$value, 1, tolerance = 1e-6)
  varying <- stats::integrate(
    function(x) {
      dmixture3p(x, mu = c(0, 2, -1.5), kappa = 6, p_mem = 0.6, p_nt = 0.2, tau = 1.5)
    },
    -pi, pi
  )
  expect_equal(varying$value, 1, tolerance = 1e-6)
})

test_that("dmixture3p() refuses node counts the model refuses", {
  # 21 nodes miss the log density by about 1e-2 at a gamma shape near 3
  expect_error(
    dmixture3p(0.1, kappa = 4, tau = 1.5, vp_nodes = 21),
    "odd number of at least 41"
  )
  expect_error(dmixture3p(0.1, tau = 1, vp_nodes = 42), "odd number of at least 41")
  # a fractional or vector count built a grid that recycled with a warning
  expect_error(dmixture3p(0.1, tau = 1, vp_nodes = 41.5), "odd number of at least 41")
  expect_error(dmixture3p(0.1, tau = 1, vp_nodes = c(41, 43)), "odd number of at least 41")
})

test_that("rmixture3p() draws from dmixture3p()", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(445)
  compare <- function(n = 2e5, n_bins = 20, ...) {
    draws <- rmixture3p(n, ...)
    breaks <- seq(-pi, pi, length.out = n_bins + 1)
    observed <- as.numeric(table(cut(draws, breaks))) / n
    expected <- vapply(seq_len(n_bins), function(i) {
      stats::integrate(function(x) dmixture3p(x, ...), breaks[i], breaks[i + 1])$value
    }, numeric(1))
    expect_lt(max(abs(observed - expected)), 0.005)
  }
  compare(mu = c(0, 2, -1.5), kappa = 6, p_mem = 0.6, p_nt = 0.2)
  compare(mu = c(0, 2, -1.5), kappa = 6, p_mem = 0.6, p_nt = 0.2, tau = 1.5)
  # each capacity version below and above the set size of 3: above it every
  # item is stored, below it the slot-averaging sampler guesses
  compare(mu = c(0, 2, -1.5), kappa = 6, K = 2, ptarget = 0.7, version = "slot")
  compare(mu = c(0, 2, -1.5), kappa = 6, K = 4.5, ptarget = 0.7, version = "slot")
  compare(mu = c(0, 2, -1.5), kappa = 6, K = 2, ptarget = 0.7, version = "slot_averaging")
  compare(mu = c(0, 2, -1.5), kappa = 6, K = 4.5, ptarget = 0.7, version = "slot_averaging")
})

test_that("rmixture3p() is exact at high precision", {
  # the grid-based sampler this replaces bounded the density on a grid and
  # missed the peak between grid points: an SD of 0.01067 at this mu (#434)
  # 1e-4 is about six Monte Carlo standard errors of the SD at 2e5 draws
  withr::local_seed(434)
  draws <- rmixture3p(2e5, mu = 0.0087, kappa = 1e4, p_mem = 1, p_nt = 0)
  expect_lt(abs(sd(draws) - 0.01), 1e-4)
  draws <- rmixture3p(2e5, mu = c(0.0087, 2, -1.5), kappa = 1e4, p_mem = 1, p_nt = 0)
  expect_lt(abs(sd(draws) - 0.01), 1e-4)
})

test_that("posterior_predict() samples the density log_lik() evaluates, for every version", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(398)
  n <- 2e5
  nt <- c(2, -1.5)
  # K / set_size = 1.5: the slot version stores every item, slot averaging
  # gives the reported item one or two slots
  pars <- list(mu = 0, kappa = 6, thetat = 0.6, thetant = -0.4, K = 4.5, ptarget = 0.3)
  density <- function(x, version, tau) {
    exp(switch(version,
      simple = .dmixture3p_simple(x, 0, 6, 0.6, -0.4, 3, nt, tau, 41L),
      slot = .dmixture3p_slot(x, 0, 6, 4.5, 0.3, 3, nt, tau, 41L),
      slot_averaging = .dmixture3p_slot_averaging(x, 0, 6, 4.5, 0.3, 3, nt, tau, 41L)
    ))
  }
  breaks <- seq(-pi, pi, length.out = 21)
  for (tau in c(0, 1)) {
    dpars <- lapply(c(pars, if (tau > 0) list(tau = tau)), function(x) matrix(x, n, 1))
    prep <- structure(
      list(
        dpars = dpars, data = list(Y = 0, vint1 = 3L, vreal1 = nt[1], vreal2 = nt[2]),
        ndraws = n, family = list(vp_nodes = 41L)
      ),
      class = "brmsprep"
    )
    for (version in c("simple", "slot", "slot_averaging")) {
      draws <- .mixture3p_posterior_predict(version)(1, prep)
      observed <- as.numeric(table(cut(draws, breaks))) / n
      expected <- vapply(seq_len(20), function(i) {
        stats::integrate(density, breaks[i], breaks[i + 1], version = version, tau = tau)$value
      }, numeric(1))
      expect_lt(max(abs(observed - expected)), 0.005)
    }
  }
})

test_that("the capacity versions separate storage from swapping", {
  x <- seq(-pi, pi, length.out = 30)
  nt <- c(2, -1.5, 1, 0.5, -2, 2.5, -0.7)
  # below capacity nothing is guessed, so the density is the target and the
  # non-targets only, in the proportions ptarget implies
  expect_equal(
    .dmixture3p_slot(x, 0, 6, K = 6, p_target = 0.75, set_size = 3, nt = nt, tau = 0, nodes = 41L),
    .dmixture3p_slot(x, 0, 6, K = 99, p_target = 0.75, set_size = 3, nt = nt, tau = 0, nodes = 41L),
    tolerance = 1e-12
  )
  # with ptarget = 1 and full capacity it collapses to a plain von Mises
  expect_equal(
    .dmixture3p_slot(x, 0, 6, K = 6, p_target = 1, set_size = 3, nt = nt, tau = 0, nodes = 41L),
    brms::dvon_mises(x, mu = 0, kappa = 6, log = TRUE),
    tolerance = 1e-12
  )
})

test_that("ptarget is the probability that a remembered response reports the target", {
  x <- seq(-pi, pi, length.out = 30)
  nt <- c(2, -1.5)
  vm <- function(mu) brms::dvon_mises(x, mu = mu, kappa = 6)
  # K far above the set size: every response comes from memory, the target
  # with 0.75 and each of the two non-targets with half of the remaining 0.25
  expected <- log(0.75 * vm(0) + 0.125 * vm(2) + 0.125 * vm(-1.5))
  expect_equal(
    .dmixture3p_slot(x, 0, 6, K = 99, p_target = 0.75, set_size = 3, nt = nt, tau = 0, nodes = 41L),
    expected,
    tolerance = 1e-12
  )
  expect_equal(
    .dmixture3p_slot_averaging(x, 0, 6, K = 3, p_target = 0.75, set_size = 3, nt = nt, tau = 0, nodes = 41L),
    expected,
    tolerance = 1e-8
  )
})

test_that("a set size of one leaves no room for a swap", {
  x <- seq(-pi, pi, length.out = 30)
  nt <- c(2, -1.5)
  # whatever the swap parameter says, a single item cannot be confused with
  # another, so the density matches the two-parameter model
  for (p_target in c(1, 0.7, 0.1)) {
    expect_equal(
      .dmixture3p_slot(x, 0, 6, K = 0.5, p_target = p_target, set_size = 1, nt = nt, tau = 0, nodes = 41L),
      dmixture2p(x, mu = 0, kappa = 6, p_mem = 0.5, log = TRUE),
      tolerance = 1e-12
    )
  }
})

test_that("configure_model() drops the set-size sentinel machinery", {
  code <- stancode(
    bmf(kappa ~ 1, thetat ~ 1, thetant ~ 1), oberauer_lin_2017, nt_model()
  )
  expect_match(code, "mixture3p_simple_lpdf")
  expect_false(grepl("LureIdx", code, fixed = TRUE))
  expect_false(grepl("-100", code, fixed = TRUE))
  expect_false(grepl("inv_ss", code, fixed = TRUE))
  expect_match(code, "array[N] int vint1", fixed = TRUE)
  expect_match(code, "array[N] real vreal7", fixed = TRUE)
})

test_that("set_size may now be used with an intercept", {
  # the restriction existed so that the set-size-1 coefficient could be pinned
  # by a constant prior; with a ragged likelihood there is nothing to pin
  expect_silent(
    bmm(bmf(kappa ~ 1 + set_size, thetat ~ 1, thetant ~ 1), oberauer_lin_2017,
      nt_model(),
      backend = "mock", mock_fit = 1, rename = FALSE
    )
  )
})

test_that("the swap parameter is flagged as prior-only at set size 1", {
  expect_warning(
    bmm(bmf(kappa ~ 1, thetat ~ 1, thetant ~ 0 + set_size), oberauer_lin_2017,
      nt_model(),
      backend = "mock", mock_fit = 1, rename = FALSE
    ),
    "do not determine 'b_thetant_set_size1' in the formula for 'thetant'"
  )
})

test_that("a missing set size leaves the set-size-1 check to the complete rows", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  # the check read the rows complete in the formula's variables only, so one
  # NA set size reached svd() and stopped every fit with set-size-1 trials
  dat <- oberauer_lin_2017
  dat$set_size[5] <- NA
  fit_mock <- function(formula, version = "simple") {
    withCallingHandlers(
      bmm(formula, dat, nt_model(version = version),
        backend = "mock", mock_fit = 1, rename = FALSE
      ),
      # brms dropping the row is the expected outcome; any other warning shows
      warning = function(w) {
        if (grepl("Rows containing NAs were excluded", conditionMessage(w))) {
          invokeRestart("muffleWarning")
        }
      }
    )
  }
  expect_s3_class(fit_mock(bmf(kappa ~ 1, thetat ~ 1, thetant ~ 1)), "bmmfit")
  expect_s3_class(fit_mock(bmf(kappa ~ 1, K ~ 1, ptarget ~ 1), "slot"), "bmmfit")
})

test_that("the set-size-1 warning names exactly the coefficients no other trial informs", {
  dat <- oberauer_lin_2017
  dat$ss_numeric <- as.numeric(as.character(dat$set_size))
  dat$ss_num <- dat$ss_numeric
  dat$single <- factor(ifelse(dat$ss_numeric == 1, "single", "multi"))
  named <- function(rhs, data = dat, version = "slot") {
    par <- if (version == "simple") "thetant" else "ptarget"
    ff <- bmf(kappa ~ 1) + bmf(stats::as.formula(paste(par, rhs)))
    msg <- NULL
    withCallingHandlers(
      .mixture3p_warn_set_size_one(nt_model(version = version), data, ff),
      warning = function(w) {
        msg <<- conditionMessage(w)
        invokeRestart("muffleWarning")
      }
    )
    if (is.null(msg)) {
      return(character(0))
    }
    gsub("'", "", unlist(regmatches(msg, gregexpr("'(b|sd)_[^']+'", msg))))
  }
  levels_2_to_8 <- paste0("set_size", 2:8)

  # every coefficient is informed by the trials with non-targets
  expect_equal(named("~ 1"), character(0))
  expect_equal(named("~ 1 + (1 | ID)"), character(0))
  expect_equal(named("~ 0 + set_size", droplevels(dat[dat$ss_numeric > 1, ])), character(0))
  # a numeric set size is a line, fixed by set sizes 2 to 8
  expect_equal(named("~ 1 + ss_num"), character(0))
  expect_equal(named("~ 0 + ss_num"), character(0))

  expect_equal(named("~ 0 + set_size"), "b_ptarget_set_size1")
  expect_equal(named("~ 0 + set_size", version = "simple"), "b_thetant_set_size1")
  # with set size 1 as the reference, every coefficient is a contrast with it
  expect_equal(named("~ 1 + set_size"), paste0("b_ptarget_", c("Intercept", levels_2_to_8)))
  expect_equal(
    named("~ set_size + (set_size | ID)"),
    c(
      paste0("b_ptarget_", c("Intercept", levels_2_to_8)),
      paste0("sd_ID__ptarget_", c("Intercept", levels_2_to_8))
    )
  )
  expect_equal(
    named("~ 0 + set_size + (0 + set_size || ID)"),
    c("b_ptarget_set_size1", "sd_ID__ptarget_set_size1")
  )
  # a predictor that only varies at set size 1 is just as uninformed
  expect_equal(named("~ 0 + single"), "b_ptarget_singlesingle")
  # two set sizes, one of them 1: the line through them has one point left
  expect_equal(
    named("~ 1 + ss_num", droplevels(dat[dat$ss_numeric %in% c(1, 4), ])),
    c("b_ptarget_Intercept", "b_ptarget_ss_num")
  )
  # a variable missing from the data is left to brms, which names it
  expect_equal(named("~ 0 + typo"), character(0))
  expect_error(
    bmm(bmf(kappa ~ 1, K ~ 1, ptarget ~ 0 + typo), oberauer_lin_2017, nt_model(version = "slot"),
      backend = "mock", mock_fit = 1, rename = FALSE
    ),
    "can neither be found in 'data'"
  )
})

test_that("mixture3p and imm end their set-size-1 warnings with the same sentence", {
  dat <- oberauer_lin_2017
  last_sentence <- function(model, formula) {
    model <- check_model(model, dat, formula)
    messages <- character(0)
    withCallingHandlers(
      check_formula(model, check_data(model, dat, formula), formula),
      warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_length(messages, 1)
    sub(".*\\. ([^.]+\\.)$", "\\1", gsub("\\s+", " ", messages))
  }
  imm_bsc <- imm(
    "dev_rad", nt_features = "col_nt", nt_distances = "dist_nt",
    set_size = "set_size", regex = TRUE, version = "bsc"
  )
  from_mixture3p <- last_sentence(
    nt_model(), bmf(kappa ~ 1, thetat ~ 1, thetant ~ 0 + set_size)
  )
  from_imm <- last_sentence(imm_bsc, bmf(kappa ~ 1, c ~ 1, s ~ 0 + set_size))
  expect_equal(from_mixture3p, from_imm)
  expect_equal(
    from_mixture3p,
    paste(
      "Give set size 1 a level of its own in a factor, so that only the",
      "set-size-1 coefficients depend on their priors."
    )
  )
})

# #722: before, set_size = 2.5 stopped in bmm() with a message about the number
# of nt_features columns, c(2, 3) with two messages run together, and a regex
# other than TRUE or FALSE was accepted
set_size_message <- function(given) {
  paste0("`set_size` must be the name of one data column or one whole number of at least 1, not ", given, ".")
}
regex_message <- function(given) paste0("`regex` must be TRUE or FALSE, not ", given, ".")

test_that("mixture3p() refuses a set_size that is not a whole number", {
  expect_error(mixture3p("y", "nt", set_size = 2.5), set_size_message("2.5"), fixed = TRUE)
  expect_error(mixture3p("y", "nt", set_size = 2.7), set_size_message("2.7"), fixed = TRUE)
})

test_that("mixture3p() refuses more than one set_size", {
  expect_error(mixture3p("y", "nt", set_size = c(2, 3)), set_size_message("c(2, 3)"), fixed = TRUE)
})

test_that("mixture3p() refuses a set_size that is not finite", {
  expect_error(mixture3p("y", "nt", set_size = Inf), set_size_message("Inf"), fixed = TRUE)
})

test_that("mixture3p() refuses a set_size below 1, missing or not a number", {
  expect_error(mixture3p("y", "nt", set_size = 0), set_size_message("0"), fixed = TRUE)
  expect_error(mixture3p("y", "nt", set_size = NA), set_size_message("NA"), fixed = TRUE)
  expect_error(mixture3p("y", "nt", set_size = TRUE), set_size_message("TRUE"), fixed = TRUE)
  expect_error(mixture3p("y", "nt", set_size = list(3)), set_size_message("list(3)"), fixed = TRUE)
})

test_that("mixture3p() names a long set_size or regex by its class and size", {
  dat <- data.frame(ss = rep(3, 40))
  expect_error(
    mixture3p("y", "nt", set_size = dat$ss), set_size_message("an object of class numeric and length 40"),
    fixed = TRUE
  )
  expect_error(
    mixture3p("y", "nt", set_size = dat["ss"]), set_size_message("an object of class data.frame and dimensions 40 x 1"),
    fixed = TRUE
  )
  expect_error(
    mixture3p("y", "nt", set_size = 3, regex = dat["ss"]),
    regex_message("an object of class data.frame and dimensions 40 x 1"),
    fixed = TRUE
  )
})

test_that("mixture3p() takes a whole set_size up to rounding error, without a warning", {
  expect_no_condition(mixture3p("y", "nt", set_size = 0.1 * 3 * 10))
  expect_no_condition(mixture3p("y", "nt", set_size = 1e20))
  expect_no_condition(mixture3p("y", "nt", set_size = 49 * (1 / 49)))
})

test_that("a set_size just below a whole number is fitted as that number", {
  dat <- data.frame(y = c(-1, 0, 1, 2), nt1 = c(1, 2, -2, 0), nt2 = c(-1, 3, 0, 2))
  fit <- bmm(bmf(kappa ~ 1, thetat ~ 1, thetant ~ 1), dat, mixture3p("y", c("nt1", "nt2"), set_size = 1.2 / 0.4),
    backend = "mock", mock_fit = 1, rename = FALSE
  )
  expect_equal(unique(as.vector(brms::standata(fit)$vint1)), 3)
})

test_that("mixture3p() refuses a missing regex", {
  expect_error(mixture3p("y", "nt", set_size = 2, regex = NA), regex_message("NA"), fixed = TRUE)
})

test_that("mixture3p() refuses more than one regex", {
  expect_error(
    mixture3p("y", "nt", set_size = 2, regex = c(TRUE, FALSE)), regex_message("c(TRUE, FALSE)"), fixed = TRUE
  )
})

test_that("mixture3p() refuses a regex that is not logical", {
  expect_error(mixture3p("y", "nt", set_size = 2, regex = "yes"), regex_message('"yes"'), fixed = TRUE)
})

test_that("every version runs through the bmm() pipeline", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  dat <- oberauer_lin_2017
  expect_silent(bmm(
    bmf(kappa ~ 1, thetat ~ 1, thetant ~ 1), dat, nt_model(),
    backend = "mock", mock_fit = 1, rename = FALSE
  ))
  expect_silent(bmm(
    bmf(kappa ~ 1, tau ~ 1, thetat ~ 1, thetant ~ 1), dat,
    nt_model(variable_precision = TRUE),
    backend = "mock", mock_fit = 1, rename = FALSE
  ))
  expect_silent(bmm(
    bmf(kappa ~ 1, K ~ 1, ptarget ~ 1), dat, nt_model(version = "slot_averaging"),
    backend = "mock", mock_fit = 1, rename = FALSE
  ))
})

test_that("the capacity versions refuse threads, the simple version threads (#720)", {
  skip_on_cran() # the mock backend parses each program
  dat <- small_data()
  for (version in c("slot", "slot_averaging")) {
    expect_error(
      bmm(bmf(kappa ~ 1, K ~ 1, ptarget ~ 1), dat, nt_model(version = version),
        backend = "mock", mock_fit = 1, rename = FALSE, threads = brms::threading(2)
      ),
      glue("mixture3p(version = \"{version}\") cannot be fitted with `threads`"),
      fixed = TRUE
    )
    expect_silent(bmm(
      bmf(kappa ~ 1, K ~ 1, ptarget ~ 1), dat, nt_model(version = version),
      backend = "mock", mock_fit = 1, rename = FALSE
    ))
  }
  expect_silent(bmm(
    bmf(kappa ~ 1, thetat ~ 1, thetant ~ 1), dat, nt_model(),
    backend = "mock", mock_fit = 1, rename = FALSE, threads = brms::threading(2)
  ))
})

test_that("every version's family refuses the expected response by name", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  dat <- oberauer_lin_2017
  formulas <- list(
    simple = bmf(kappa ~ 1, thetat ~ 1, thetant ~ 1),
    slot = bmf(kappa ~ 1, K ~ 1, ptarget ~ 1),
    slot_averaging = bmf(kappa ~ 1, K ~ 1, ptarget ~ 1)
  )
  for (version in names(formulas)) {
    fit <- bmm(formulas[[version]], dat, nt_model(version = version),
      backend = "mock", mock_fit = 1, rename = FALSE
    )
    family <- fit$formula$family
    expect_identical(
      family$posterior_epred,
      get(paste0("posterior_epred_mixture3p_", version), envir = asNamespace("bmm"))
    )
    expect_error(brms::posterior_epred(fit), "not defined for the mixture3p model")
    # a fit saved without the function gets it back by family name
    fit$formula$family$posterior_epred <- NULL
    expect_identical(add_posterior_epred(fit)$formula$family$posterior_epred, family$posterior_epred)
  }
})

test_that("the capacity versions cite the slot model, variable precision its source", {
  expect_length(model_citation(nt_model()), 1)
  expect_match(model_citation(nt_model(version = "slot"))[2], "Zhang, W., & Luck")
  vp <- model_citation(nt_model(version = "slot", variable_precision = TRUE))
  expect_length(vp, 3)
  expect_identical(vp[3], model_citation(mixture2p("y", variable_precision = TRUE))[2])
})

test_that("a formula for mu1 still reaches mu, with a warning", {
  expect_warning(
    fit <- bmm(bmf(kappa ~ 1, thetat ~ 1, thetant ~ 1, mu1 ~ 1), oberauer_lin_2017,
      nt_model(), backend = "mock", mock_fit = 1, rename = FALSE
    ),
    "Use `bmf\\(mu ~ 1\\)` instead"
  )
  # mu is fixed to 0 unless a formula frees it, so a default intercept prior
  # on the location shows that the mu1 formula reached it
  mu_rows <- fit$prior[fit$prior$class == "Intercept" & fit$prior$dpar == "", ]
  expect_equal(mu_rows$prior, "normal(0, 0.5)")
  expect_false("mu" %in% names(fit$bmm$model$fixed_parameters))
})

test_that("the Stan and R likelihoods agree for every version", {
  skip_unless_stan_tests()
  skip_on_cran()

  tab <- .circmix_kappa_table()
  code <- paste0(
    "functions {\n",
    read_lines2(system.file("stan_chunks", "circmix_functions.stan", package = "bmm")),
    "\n",
    read_lines2(system.file("stan_chunks", "mixture3p_functions.stan", package = "bmm")),
    "\n}\n",
    "data {
      int NK; vector[NK] logk; vector[NK] dlogk; real logJ_min; real dlogJ;
      int N; int NT; vector[N] y; vector[N] kappa; vector[N] tau;
      vector[N] thetat; vector[N] thetant; vector[N] K; vector[N] ptarget;
      array[N] int ss; matrix[N, NT] nt;
    }
    generated quantities {
      vector[N] out_simple; vector[N] out_slot; vector[N] out_sa;
      for (i in 1:N) {
        out_simple[i] = mixture3p_simple_core(y[i], 0.0, kappa[i], tau[i],
                          thetat[i], thetant[i], ss[i], to_vector(nt[i]), 41,
                          logk, dlogk, logJ_min, dlogJ);
        out_slot[i] = mixture3p_slot_core(y[i], 0.0, kappa[i], tau[i], K[i],
                        ptarget[i], ss[i], to_vector(nt[i]), 41, logk, dlogk,
                        logJ_min, dlogJ);
        out_sa[i] = mixture3p_slot_averaging_core(y[i], 0.0, kappa[i], tau[i],
                      K[i], ptarget[i], ss[i], to_vector(nt[i]), 41, logk, dlogk,
                      logJ_min, dlogJ);
      }
    }"
  )

  # the last row has gamma shape J(6) / 20 = 0.27, below the switch to the
  # analytic tail at 2, so Stan's tail grid is checked at 41 nodes
  y <- c(-2.5, -0.8, 0, 0.4, 1.9, 3.0, 1.2)
  kappa <- c(0.5, 2, 6, 6, 20, 80, 6)
  tau <- c(0, 0, 0, 1, 0.5, 2, 20)
  thetat <- c(-1, 0, 0.8, 1.5, 2, 0.3, 1)
  thetant <- c(-2, -1, -0.5, 0, 0.5, -1.5, -0.5)
  K <- c(1.2, 2.5, 3, 3.5, 6, 8, 2)
  ptarget <- c(0.95, 0.85, 0.75, 0.6, 0.9, 0.5, 0.8)
  ss <- c(1L, 2L, 3L, 4L, 6L, 8L, 3L)
  nt <- rbind(matrix(seq(-3, 3, length.out = 6 * 7), nrow = 6), seq(-2.7, 2.7, length.out = 7))

  model <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code))
  fit <- model$sample(
    data = list(
      NK = length(tab$logkappa), logk = tab$logkappa, dlogk = tab$dlogkappa,
      logJ_min = tab$logJ_min, dlogJ = tab$dlogJ, N = length(y), NT = ncol(nt),
      y = y, kappa = kappa, tau = tau, thetat = thetat, thetant = thetant,
      K = K, ptarget = ptarget, ss = ss, nt = nt
    ),
    fixed_param = TRUE, iter_sampling = 1, chains = 1, refresh = 0,
    show_messages = FALSE, sig_figs = 18
  )
  stan <- function(variable) as.numeric(fit$draws(variable))

  # the R side takes one observation at a time, because the non-target
  # locations differ per row
  expect_equal(
    stan("out_simple"),
    vapply(seq_along(y), function(i) {
      .dmixture3p_simple(y[i], 0, kappa[i], thetat[i], thetant[i], ss[i],
        nt[i, ], tau[i], 41L)
    }, numeric(1)),
    tolerance = 1e-12
  )
  expect_equal(
    stan("out_slot"),
    vapply(seq_along(y), function(i) {
      .dmixture3p_slot(y[i], 0, kappa[i], K[i], ptarget[i], ss[i], nt[i, ], tau[i], 41L)
    }, numeric(1)),
    tolerance = 1e-12
  )
  expect_equal(
    stan("out_sa"),
    vapply(seq_along(y), function(i) {
      .dmixture3p_slot_averaging(y[i], 0, kappa[i], K[i], ptarget[i], ss[i],
        nt[i, ], tau[i], 41L)
    }, numeric(1)),
    tolerance = 1e-12
  )
})

test_that("the generated likelihood passes each parameter to its place in the core", {
  skip_unless_stan_tests()
  skip_on_cran()
  # the cores are checked against R above; this checks the generated wrappers
  # that brms calls, whose argument order is built from the version tables
  dat <- oberauer_lin_2017
  cases <- list(
    simple = list(
      version = "simple", formula = bmf(kappa ~ 1, thetat ~ 1, thetant ~ 1)
    ),
    simple_vp = list(
      version = "simple", variable_precision = TRUE,
      formula = bmf(kappa ~ 1, tau ~ 1, thetat ~ 1, thetant ~ 1)
    ),
    slot = list(version = "slot", formula = bmf(kappa ~ 1, K ~ 1, ptarget ~ 1)),
    slot_averaging = list(
      version = "slot_averaging", formula = bmf(kappa ~ 1, K ~ 1, ptarget ~ 1)
    )
  )
  values <- c(
    y = 0.7, mu = 0.1, kappa = 6, tau = 0.8, thetat = 0.9, thetant = -0.4,
    K = 4.5, ptarget = 0.3, ss = 5,
    setNames(c(2, -1.5, 1, -0.4, 2.8, 0.3, -2), paste0("nt", 1:7))
  )
  wrappers <- character(0)
  calls <- character(0)
  for (name in names(cases)) {
    case <- cases[[name]]
    model <- check_model(
      nt_model(version = case$version, variable_precision = isTRUE(case$variable_precision)),
      dat, case$formula
    )
    data <- check_data(model, dat, case$formula)
    family <- paste0("mixture3p_", case$version)
    code <- configure_model(model, data, case$formula)$stanvars[[paste0(family, "_lpdf")]]$scode
    code <- gsub(paste0(family, "_lpdf"), paste0("w_", name, "_lpdf"), code, fixed = TRUE)
    wrappers <- c(wrappers, code)
    signature <- sub(".*_lpdf\\((.*?)\\).*", "\\1",
                     grep("_lpdf(", strsplit(code, "\n")[[1]], fixed = TRUE, value = TRUE))
    arg_names <- sub(".* ", "", strsplit(signature, ", ")[[1]])
    arg_values <- ifelse(arg_names %in% names(values),
      format(values[arg_names], digits = 17), arg_names
    )
    arg_values[arg_names == "ss"] <- as.character(as.integer(values[["ss"]]))
    calls <- c(calls, glue::glue(
      "out[{length(calls) + 1}] = w_{name}_lpdf({arg_values[1]} | ",
      "{paste(arg_values[-1], collapse = ', ')});"
    ))
  }
  program <- paste0(
    "functions {\n",
    read_lines2(system.file("stan_chunks", "circmix_functions.stan", package = "bmm")), "\n",
    read_lines2(system.file("stan_chunks", "mixture3p_functions.stan", package = "bmm")), "\n",
    paste(wrappers, collapse = "\n"), "}\n",
    "data { int NK; vector[NK] circmix_logk; vector[NK] circmix_dlogk;",
    " real circmix_logJ_min; real circmix_dlogJ; }\n",
    "generated quantities { vector[", length(calls), "] out;\n",
    paste(calls, collapse = "\n"), "\n}\n"
  )
  tab <- .circmix_kappa_table()
  fit <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(program))$sample(
    data = list(
      NK = length(tab$logkappa), circmix_logk = tab$logkappa,
      circmix_dlogk = tab$dlogkappa, circmix_logJ_min = tab$logJ_min,
      circmix_dlogJ = tab$dlogJ
    ),
    fixed_param = TRUE, iter_sampling = 1, chains = 1, refresh = 0,
    show_messages = FALSE, sig_figs = 18
  )
  nt <- values[paste0("nt", seq_len(values[["ss"]] - 1))]
  r_side <- c(
    simple = .dmixture3p_simple(
      values[["y"]], values[["mu"]], values[["kappa"]], values[["thetat"]],
      values[["thetant"]], values[["ss"]], nt, 0, 81L
    ),
    simple_vp = .dmixture3p_simple(
      values[["y"]], values[["mu"]], values[["kappa"]], values[["thetat"]],
      values[["thetant"]], values[["ss"]], nt, values[["tau"]], 81L
    ),
    slot = .dmixture3p_slot(
      values[["y"]], values[["mu"]], values[["kappa"]], values[["K"]],
      values[["ptarget"]], values[["ss"]], nt, 0, 81L
    ),
    slot_averaging = .dmixture3p_slot_averaging(
      values[["y"]], values[["mu"]], values[["kappa"]], values[["K"]],
      values[["ptarget"]], values[["ss"]], nt, 0, 81L
    )
  )
  expect_equal(as.numeric(fit$draws("out")), unname(r_side), tolerance = 1e-10)
})

test_that("the capacity versions warn when the set size does not vary", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  one_size <- droplevels(oberauer_lin_2017[oberauer_lin_2017$set_size == 4, ])
  capacity_model <- function(version) {
    mixture3p("dev_rad", nt_features = paste0("col_nt", 1:3), set_size = "set_size", version = version)
  }
  for (version in c("slot", "slot_averaging")) {
    expect_warning(
      stancode(bmf(kappa ~ 1, K ~ 1, ptarget ~ 1), one_size, capacity_model(version)),
      "K is estimated from the responses at set size 4"
    )
  }
  expect_no_warning(
    stancode(bmf(kappa ~ 1, thetat ~ 1, thetant ~ 1), one_size, capacity_model("simple"))
  )
  expect_no_warning(
    stancode(bmf(kappa ~ 1, K ~ 1, ptarget ~ 1), oberauer_lin_2017, mixture3p(
      "dev_rad", nt_features = paste0("col_nt", 1:7), set_size = "set_size", version = "slot"
    ))
  )
})

test_that("a refit from the fit's frame keeps the single-set-size warning, a prediction does not", {
  skip_on_cran()
  one_size <- subset(oberauer_lin_2017, set_size == 4 & ID %in% 1:2)
  formula <- bmf(kappa ~ 1, K ~ 1, ptarget ~ 1)
  fit <- suppressWarnings(suppressMessages(bmm(
    formula, one_size,
    mixture3p("dev_rad", nt_features = paste0("col_nt", 1:3), set_size = "set_size", version = "slot"),
    backend = "mock", mock_fit = 1, rename = FALSE
  )))
  # update() checks the stored frame so, and estimates K from it again
  expect_warning(
    check_stored_data(fit$bmm$model, fit$data, formula),
    "K is estimated from the responses at set size 4"
  )
  expect_no_warning(check_newdata(fit, one_size))
})

test_that("newdata for a prediction may not miss a non-target inside the set size (#721)", {
  skip_on_cran()
  data <- subset(oberauer_lin_2017, set_size %in% 1:4 & ID %in% 1:2)
  fit <- suppressWarnings(suppressMessages(bmm(
    bmf(kappa ~ 1, thetat ~ 1, thetant ~ 1), data,
    mixture3p("dev_rad", nt_features = paste0("col_nt", 1:3), set_size = "set_size"),
    backend = "mock", mock_fit = 1, rename = FALSE
  )))
  newdata <- data[data$set_size == 4, ][1:3, ]
  expect_s3_class(check_newdata(fit, newdata), "data.frame")
  newdata$col_nt3[2] <- NA
  expect_error(check_newdata(fit, newdata),
               "'col_nt3' contain NA within the set size in 1 trial\\(s\\), row\\(s\\) 2:")
})
