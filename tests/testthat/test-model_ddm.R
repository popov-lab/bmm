# Test DDM model specification and integration

test_that("ddm model can be created", {
  expect_silent(ddm("rt", "response"))
})

test_that("ddm model has correct class structure", {
  model <- ddm("rt", "response")
  expect_s3_class(model, "bmmodel")
  expect_s3_class(model, "ddm")
})

test_that("ddm model parameters are correctly defined", {
  model <- ddm("rt", "response")
  expect_true("drift" %in% names(model$parameters))
  expect_true("bound" %in% names(model$parameters))
  expect_true("ndt" %in% names(model$parameters))
  expect_true("zr" %in% names(model$parameters))
  expect_equal(model$fixed_parameters$zr, 0)
})

test_that("ddm model has correct link functions", {
  model <- ddm("rt", "response")
  expect_equal(model$links$drift, "identity")
  expect_equal(model$links$bound, "log")
  expect_equal(model$links$ndt, "log")
  expect_equal(model$links$zr, "logit")
})

test_that("ddm model accepts custom links", {
  custom_links <- list(drift = "log")
  model <- ddm("rt", "response", links = custom_links)
  expect_equal(model$links$drift, "log")
})

test_that("ddm fixed parameters are updated by formula", {
  model <- ddm("rt", "response")
  expect_equal(model$fixed_parameters$zr, 0)

  formula_free_zr <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1, zr ~ 1)
  updated <- update_model_fixed_parameters(model, formula_free_zr)
  expect_false("zr" %in% names(updated$fixed_parameters))
})

test_that("ddm check_data validates rt variable", {
  model <- ddm("rt", "response")
  
  # Valid data
  valid_data <- data.frame(rt = c(0.5, 0.6, 0.7), response = c(1, 1, 0))
  expect_silent(check_data(model, valid_data, bmf(drift ~ 1, bound ~ 1, ndt ~ 1)))
  
  # Negative RTs should error
  invalid_data <- data.frame(rt = c(-0.5, 0.6), response = c(1, 0))
  expect_error(
    check_data(model, invalid_data, bmf(drift ~ 1, bound ~ 1, ndt ~ 1)),
    "zero or negative"
  )
})

test_that("ddm check_data validates response variable", {
  model <- ddm("rt", "response")
  
  # Invalid response codes
  invalid_data <- data.frame(rt = c(0.5, 0.6), response = c(2, 3))
  expect_error(
    check_data(model, invalid_data, bmf(drift ~ 1, bound ~ 1, ndt ~ 1)),
    "contains values other than 0 and 1"
  )
})

test_that("ddm check_data handles missing values", {
  model <- ddm("rt", "response")
  
  # Missing values produce a warning and are removed, not an error
  data_with_na <- data.frame(rt = c(0.5, NA, 0.7), response = c(1, 1, 0))
  expect_warning(
    check_data(model, data_with_na, bmf(drift ~ 1, bound ~ 1, ndt ~ 1)),
    "were NA"
  )
})

test_that("ddm check_data drops rows with an NA response and says so", {
  model <- ddm("rt", "response")
  dat <- data.frame(rt = c(0.5, 0.6, 0.7), response = c(1, NA, 0))
  expect_warning(out <- check_data(model, dat, bmf(drift ~ 1, bound ~ 1, ndt ~ 1)),
                 "Some values in response were NA")
  expect_equal(nrow(out), 2)
})

test_that("ddm check_data recodes logical and upper/lower responses to 1 and 0", {
  model <- ddm("rt", "response")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)
  logical <- data.frame(rt = c(0.5, 0.6), response = c(TRUE, FALSE))
  expect_warning(out <- check_data(model, logical, formula), "response variable is boolean")
  expect_equal(out$response, c(1, 0))
  # case does not matter
  character <- data.frame(rt = c(0.5, 0.6, 0.7), response = c("Upper", "lower", "UPPER"))
  expect_warning(out <- check_data(model, character, formula), "is a character variable")
  expect_equal(out$response, c(1, 0, 1))
})

test_that("ddm check_data refuses RTs and responses it cannot read", {
  model <- ddm("rt", "response")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)
  expect_error(
    check_data(model, data.frame(rt = c("0.5", "0.6"), response = c(1, 0)), formula),
    "The RT variable 'rt' needs to be of type double or integer"
  )
  expect_error(
    check_data(model, data.frame(rt = c(0.5, 0.6), response = c("upper", "up")), formula),
    "contains invalid character values"
  )
  expect_error(
    check_data(model, data.frame(rt = c(0.5, 0.6), response = as.complex(c(1, 0))), formula),
    "is of type 'complex'"
  )
})

test_that("ddm works with mock backend - fixed zr", {
  skip_on_cran()
  withr::local_seed(445)
  sim_data <- rddm(50, drift = 2, bound = 1.5, ndt = 0.3)
  model <- ddm("rt", "response")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)

  expect_silent(bmm(formula, sim_data, model, backend = "mock", mock = 1, rename = FALSE))
})

test_that("ddm works with mock backend - free zr", {
  skip_on_cran()
  withr::local_seed(445)
  sim_data <- rddm(50, drift = 2, bound = 1.5, ndt = 0.3, zr = 0.5)
  model <- ddm("rt", "response")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1, zr ~ 1)

  expect_silent(bmm(formula, sim_data, model, backend = "mock", mock = 1, rename = FALSE))
})

test_that("ddm formula conversion works correctly", {
  skip_on_cran()
  withr::local_seed(445)
  
  sim_data <- rddm(50, drift = 2, bound = 1.5, ndt = 0.3)
  model <- ddm("rt", "response")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)
  
  fit <- bmm(formula, sim_data, model, backend = "mock", mock = 1, rename = FALSE)
  
  # Check that formula was converted properly
  expect_s3_class(fit$formula, "brmsformula")
})

test_that("ddm with condition effects works", {
  skip_on_cran()
  withr::local_seed(445)
  
  # Simulate data with condition effects
  n_per_cond <- 25
  data_a <- rddm(n_per_cond, drift = 2.5, bound = 1.5, ndt = 0.3)
  data_a$condition <- "A"
  data_b <- rddm(n_per_cond, drift = 1.5, bound = 1.5, ndt = 0.3)
  data_b$condition <- "B"
  sim_data <- rbind(data_a, data_b)
  sim_data$condition <- factor(sim_data$condition)
  
  model <- ddm("rt", "response")
  formula <- bmf(drift ~ 0 + condition, bound ~ 1, ndt ~ 1)
  
  expect_silent(bmm(formula, sim_data, model, backend = "mock", mock = 1, rename = FALSE))
})

test_that("ddm with hierarchical structure works", {
  skip_on_cran()
  withr::local_seed(445)
  
  # Simulate hierarchical data
  n_subjects <- 3
  n_per_subject <- 20
  
  data_list <- lapply(1:n_subjects, function(i) {
    d <- rddm(n_per_subject, drift = rnorm(1, 2, 0.3), bound = 1.5, ndt = 0.3)
    d$id <- paste0("S", i)
    d
  })
  sim_data <- do.call(rbind, data_list)
  sim_data$id <- factor(sim_data$id)
  
  model <- ddm("rt", "response")
  formula <- bmf(drift ~ 1 + (1 | id), bound ~ 1, ndt ~ 1)
  
  expect_silent(bmm(formula, sim_data, model, backend = "mock", mock = 1, rename = FALSE))
})

test_that("ddm allows missing parameters with message", {
  skip_on_cran()
  withr::local_seed(445)
  
  sim_data <- rddm(50, drift = 2, bound = 1.5, ndt = 0.3)
  model <- ddm("rt", "response")
  
  # Missing ndt parameter should work with message (not error)
  formula_incomplete <- bmf(drift ~ 1, bound ~ 1)
  expect_message(
    bmm(formula_incomplete, sim_data, model, backend = "mock", mock = 1, rename = FALSE),
    "No formula for parameter ndt"
  )
})

test_that("ddm default priors are correctly set", {
  skip_on_cran()
  withr::local_seed(445)
  
  sim_data <- rddm(50, drift = 2, bound = 1.5, ndt = 0.3)
  model <- ddm("rt", "response")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)
  
  fit <- bmm(formula, sim_data, model, backend = "mock", mock = 1, rename = FALSE)
  prior_summary <- brms::prior_summary(fit)
  
  # Check that priors are set for main parameters (in dpar column, not nlpar)
  expect_true(any(grepl("drift", prior_summary$dpar)))
  expect_true(any(grepl("bound", prior_summary$dpar)))
  expect_true(any(grepl("ndt", prior_summary$dpar)))
})

# posterior_epred (#475) ------------------------------------------------------

ddm_epred_sets <- data.frame(
  drift = c(1.5, -0.8, 0, 3),
  bound = c(1.2, 1.8, 1, 2),
  ndt = c(0.3, 0.2, 0.25, 0.4),
  zr = c(0.5, 0.65, 0.3, 0.4)
)

test_that("posterior_epred_ddm() is the mean RT posterior_predict_ddm() simulates", {
  skip_on_cran()
  withr::local_seed(475)
  res <- epred_vs_predict(ddm_epred_sets, posterior_epred_ddm, posterior_predict_ddm)
  # the Monte-Carlo SE of each mean is below 0.5% of it at 20000 draws
  expect_lt(max(abs(res[, "rel_error"])), 0.02)
})

test_that("posterior_epred_ddm() returns one column per observation", {
  dpars <- lapply(ddm_epred_sets, matrix, nrow = 2)
  expect_epred_by_cell(posterior_epred_ddm, dpars)
})

test_that("a ddm fit stores posterior_epred_ddm() in its family", {
  skip_on_cran()
  withr::local_seed(445)
  sim_data <- rddm(50, drift = 2, bound = 1.5, ndt = 0.3)
  fit <- bmm(bmf(drift ~ 1, bound ~ 1, ndt ~ 1), sim_data, ddm("rt", "response"),
             backend = "mock", mock = 1, rename = FALSE)
  expect_identical(fit$formula$family$posterior_epred, posterior_epred_ddm)
})

test_that("posterior_epred() works on a ddm fit saved without the function", {
  skip_on_cran()
  fit <- load_fixture_fit("bmmfit_ddm_ppcheck.rds")
  # under load_all() brms would also find the function by name on the search
  # path, so the stored function is what shows that restructure() added it
  expect_true(is.function(restructure(fit)$formula$family$posterior_epred))
  epred <- brms::posterior_epred(fit, ndraws = 20)
  expect_equal(dim(epred), c(20L, nrow(fit$data)))
  expect_true(all(is.finite(epred)))
})

test_that("log_lik() of a ddm fit is the density of each observation under each draw", {
  # two draws (rows) of two observations (columns), every value different
  dpars <- list(
    drift = matrix(c(1.5, 2, -0.5, 1), 2, 2), bound = matrix(c(1, 1.2, 0.9, 1.1), 2, 2),
    ndt = matrix(c(0.2, 0.25, 0.22, 0.18), 2, 2), zr = matrix(c(0.4, 0.6, 0.5, 0.55), 2, 2)
  )
  prep <- epred_prep(dpars, list(Y = c(0.6, 0.9), dec = c(1, 0)))
  for (i in 1:2) {
    expect_equal(log_lik_ddm(i, prep),
                 dddm(prep$data$Y[i], prep$data$dec[i], dpars$drift[, i], dpars$bound[, i],
                      dpars$ndt[, i], zr = dpars$zr[, i], log = TRUE))
  }
})

test_that("the initial ndt of ddm is drawn from 0.4 to 0.6 times the fastest response (#621)", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  withr::local_seed(621)
  data <- data.frame(
    rt = c(0.03, 0.035, 0.03 + rep(c(0.1, 0.3, 0.5, 0.8), length.out = 38)),
    response = rep(c(1, 1, 1, 0), length.out = 40)
  )
  # check_data() warns about responses below 0.1 s
  cfg <- suppressWarnings(configure_fit(bmf(drift ~ 1, bound ~ 1, ndt ~ 1), data, ddm("rt", "response")))
  ndt <- exp(replicate(200, cfg$config_args$init()$Intercept_ndt))
  expect_gte(min(ndt), 0.012 - 1e-9)
  expect_lte(max(ndt), 0.018 + 1e-9)
})

# The Stan likelihood ----------------------------------------------------------

# Each argument varies from point to point. Points 1-8 fall below the switch
# between the two series at u = (rt - ndt) / bound^2 = 0.4, 9-16 above it;
# 17-19 sit just below, at and just above it; 20-21 have u = 0.49 with the start
# 0.02 from the boundary reached, where a switch at 0.5 is off by about 3e-9;
# 22-33 are corners of the checked range (decision times 2 ms to 10 s, bound
# 0.35 to 4.6, zr 0.02 to 0.98, drift -6 to 6). `ref` is the log density from
# both classical series with 200 terms each, which agree with each other and
# with an 80-digit evaluation to 1.2e-12 here
ddm_stan_points <- data.frame(
  rt = c(0.512, 0.433, 0.6375, 0.3825, 0.7125, 0.298, 0.845, 0.5215, 1.874, 2.635, 1.4125, 3.218, 0.9925,
         4.761, 1.2875, 2.0525, 0.87499, 0.875, 0.87501, 0.69, 0.69, 0.302, 9.85, 0.1825, 0.3315, 6.405, 0.258,
         1.0035, 0.40125, 0.9475, 2.1375, 0.703, 0.4865),
  dec = c(1L, 0L, 1L, 0L, 0L, 1L, 0L, 1L, 1L, 0L, 0L, 1L, 1L, 0L, 1L, 0L, 1L, 0L, 1L, 0L, 1L, 1L, 0L, 0L, 1L,
          1L, 0L, 1L, 0L, 1L, 0L, 0L, 1L),
  drift = c(1.3, -0.7, 2.1, 0.45, -1.85, 3.2, 0.15, -2.6, 0.9, -1.15, 1.75, 0.35, -0.55, 2.45, -3.05, 1.05,
            1.6, -0.85, 0.65, 2.25, -1.4, 5.5, -5.8, 4.1, -3.7, 0.25, -4.9, 5.95, -0.05, 3.35, -2.15, 1.95, -0.95),
  bound = c(1.15, 0.85, 1.6, 0.95, 2.05, 0.7, 2.4, 1.35, 0.65, 1.05, 0.55, 1.45, 0.8, 1.9, 0.9, 1.2, 1.25,
            1.25, 1.25, 1, 1, 0.35, 0.4, 4.6, 2.8, 0.38, 3.9, 0.6, 0.45, 1.65, 2.2, 0.75, 3.3),
  ndt = c(0.21, 0.18, 0.305, 0.255, 0.33, 0.195, 0.27, 0.235, 0.32, 0.185, 0.29, 0.225, 0.265, 0.205, 0.345,
          0.215, 0.25, 0.25, 0.25, 0.2, 0.2, 0.3, 0.15, 0.18, 0.325, 0.205, 0.256, 0.335, 0.275, 0.3175, 0.245,
          0.285, 0.2265),
  zr = c(0.5, 0.62, 0.37, 0.71, 0.44, 0.28, 0.83, 0.56, 0.47, 0.66, 0.33, 0.58, 0.21, 0.74, 0.41, 0.52, 0.45,
         0.6, 0.35, 0.98, 0.02, 0.03, 0.97, 0.65, 0.12, 0.88, 0.04, 0.96, 0.5, 0.08, 0.92, 0.25, 0.79),
  ref = c(0.2302625882047783, -0.032451768295063022, 0.58910296682253416, -0.35422036335109541,
          0.37005682905432924, 1.5255610363378831, -3.2033765046277418, -2.6961872966676479,
          -16.468200288514158, -10.874229212750137, -18.157796355347564, -6.6253945166438326,
          -4.965641710662525, -23.801463924233939, -10.430456726389803, -7.1870235499981296,
          -0.98950100570733379, -0.91726014052129989, -0.99970070091790619, -7.4894141544465382,
          -5.8963016544465381, -19.682656536132008, -459.46198094914246, -1791.1364808251385,
          -468.64728456518134, -209.98387494437634, 1.201464342696021, -20.764537242637871,
          -0.32379847412215956, -0.97375706464454304, -3.7876751367087387, -3.4538862297257733,
          -0.96428411027776129)
)

# slices of unequal length, as reduce_sum() hands them to the likelihood
ddm_stan_slice_ends <- c(1L, 7L, 8L, 19L, 26L, 33L)

# start points on, just outside and far outside the bounds of (0, 1), each put
# into one row of a four-row call whose other rows are valid: points 1-4 lie
# below the switch, 9-12 above it, and the changed row is the first of the four
# (decision 1) or the second (decision 0). Far outside, the series repeat and
# would give a finite value
ddm_stan_zr_edges <- expand.grid(zr = c(0, 1, -1e-3, 1 + 1e-3, -1.5, 2.5), row = 1:2, first = c(1L, 9L))

# Runs the installed ddm chunk inside generated quantities: each point as a
# one-row call, all points in one call, the points slice by slice, two
# four-row calls in which one row has rt below ndt (row 3) or equal to it
# (row 2), and the four-row calls of ddm_stan_zr_edges. One program serves
# every test that reads it
ddm_stan_values <- function() {
  chunk <- read_lines2(system.file("stan_chunks", "ddm_functions.stan", package = "bmm"))
  args <- function(rows) glue("mu[{rows}], drift[{rows}], bound[{rows}], ndt[{rows}], zr[{rows}], dec[{rows}]")
  edge <- function(ndt) glue("ddm_lpdf(rt[1:4] | mu[1:4], drift[1:4], bound[1:4], {ndt}, zr[1:4], dec[1:4])")
  program <- paste0(
    "functions {\n", chunk, "\n}\n",
    "data {\n",
    "  int<lower=1> N; vector[N] rt; array[N] int dec; vector[N] drift; vector[N] bound; vector[N] ndt;\n",
    "  vector[N] zr; int<lower=1> S; array[S] int slice_end; vector[4] ndt_below; vector[4] ndt_equal;\n",
    "  int<lower=1> E; array[E] int edge_first; array[E] int edge_row; vector[E] edge_zr;\n",
    "}\n",
    "transformed data {\n  vector[N] mu = rep_vector(0, N);\n}\n",
    "generated quantities {\n",
    "  vector[N] lp_row;\n",
    "  vector[E] lp_zr;\n",
    "  real lp_all = ddm_lpdf(rt | mu, drift, bound, ndt, zr, dec);\n",
    "  real lp_sliced = 0;\n",
    "  real lp_below = ", edge("ndt_below"), ";\n",
    "  real lp_equal = ", edge("ndt_equal"), ";\n",
    "  for (n in 1:N) lp_row[n] = ddm_lpdf(rt[n:n] | ", args("n:n"), ");\n",
    "  for (s in 1:S) {\n",
    "    int first = s == 1 ? 1 : slice_end[s - 1] + 1;\n",
    "    lp_sliced += ddm_lpdf(rt[first:slice_end[s]] | ", args("first:slice_end[s]"), ");\n",
    "  }\n",
    "  for (e in 1:E) {\n",
    "    int f = edge_first[e];\n",
    "    vector[4] z = zr[f:(f + 3)];\n",
    "    z[edge_row[e]] = edge_zr[e];\n",
    "    lp_zr[e] = ddm_lpdf(rt[f:(f + 3)] | mu[f:(f + 3)], drift[f:(f + 3)], bound[f:(f + 3)], ndt[f:(f + 3)], z,\n",
    "                        dec[f:(f + 3)]);\n",
    "  }\n",
    "}\n"
  )
  p <- ddm_stan_points
  data <- list(
    N = nrow(p), rt = p$rt, dec = p$dec, drift = p$drift, bound = p$bound, ndt = p$ndt, zr = p$zr,
    S = length(ddm_stan_slice_ends), slice_end = ddm_stan_slice_ends,
    ndt_below = c(p$ndt[1:2], p$rt[3] + 0.01, p$ndt[4]), ndt_equal = c(p$ndt[1], p$rt[2], p$ndt[3:4]),
    E = nrow(ddm_stan_zr_edges), edge_first = ddm_stan_zr_edges$first, edge_row = ddm_stan_zr_edges$row,
    edge_zr = ddm_stan_zr_edges$zr
  )
  dir <- withr::local_tempdir()
  fit <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(program, dir = dir), quiet = TRUE)$sample(
    data = data, fixed_param = TRUE, chains = 1, iter_sampling = 1, iter_warmup = 0,
    refresh = 0, show_messages = FALSE, sig_figs = 18, output_dir = dir
  )
  # base-R read: cmdstanr's reader misparses long plain-decimal numbers
  csv <- utils::read.csv(fit$output_files()[1], comment.char = "#", check.names = FALSE,
                         colClasses = "character")
  read <- function(names) as.numeric(unlist(csv[1, names]))
  list(
    row = read(paste0("lp_row.", seq_len(nrow(p)))), all = read("lp_all"), sliced = read("lp_sliced"),
    below = read("lp_below"), equal = read("lp_equal"),
    zr_edge = read(paste0("lp_zr.", seq_len(nrow(ddm_stan_zr_edges))))
  )
}

ddm_stan_cached <- local({
  values <- NULL
  function() {
    if (is.null(values)) values <<- ddm_stan_values()
    values
  }
})

test_that("the Stan likelihood of ddm() matches the series reference at every point", {
  skip_unless_stan_tests()
  skip_on_cran()

  # about 15 s: the first call compiles the program the tests below read
  stan <- ddm_stan_cached()
  p <- ddm_stan_points
  # the series' measured worst over the checked range is 4.5e-12
  for (i in seq_len(nrow(p))) {
    expect_lt(abs(stan$row[i] - p$ref[i]), 1e-10,
      label = glue("|Stan - reference| at point {i} (u = {signif((p$rt[i] - p$ndt[i]) / p$bound[i]^2, 6)})")
    )
  }
  expect_lt(abs(stan$all - sum(p$ref)), 1e-9)
})

test_that("the Stan likelihood of ddm() matches dddm(), which log_lik() uses", {
  skip_unless_stan_tests()
  skip_on_cran()

  # point 24 (log density -1791) is left out: dddm() computes it through rtdists,
  # which loses that far tail, so what it returns there says nothing about bmm;
  # at the other points it is within 2.3e-8 of the reference
  expect_lt(
    max(abs(ddm_stan_cached()$row[-24] -
      with(ddm_stan_points[-24, ], dddm(rt, dec, drift, bound, ndt, zr, log = TRUE)))),
    1e-7
  )
})

test_that("the Stan likelihood of ddm() is the same over all rows at once and slice by slice", {
  skip_unless_stan_tests()
  skip_on_cran()

  stan <- ddm_stan_cached()
  expect_lt(abs(stan$sliced - stan$all), 1e-9)
  expect_lt(abs(stan$all - sum(stan$row)), 1e-9)
})

test_that("a response time at or below ndt in one row makes the ddm likelihood -Inf, never NaN", {
  skip_unless_stan_tests()
  skip_on_cran()

  stan <- ddm_stan_cached()
  expect_identical(stan$below, -Inf)
  expect_identical(stan$equal, -Inf)
})

test_that("a start point on or outside the bounds of (0, 1) in one row makes the ddm likelihood -Inf", {
  skip_unless_stan_tests()
  skip_on_cran()

  expect_identical(ddm_stan_cached()$zr_edge, rep(-Inf, nrow(ddm_stan_zr_edges)))
})

test_that("ddm sums its likelihood over all rows and slices its decisions exactly when brms slices the data", {
  skip_on_cran()
  withr::local_seed(445)
  dat <- rddm(40, drift = 1, bound = 1.2, ndt = 0.3, zr = 0.55)
  model <- ddm("rt", "response")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1)
  family <- function() configure_model(model, check_data(model, dat, formula), formula)$formula$family

  expect_false(family()$loop)
  expect_identical(family()$vars, "dec")
  withr::with_options(list(brms.threads = brms::threading(2)), {
    expect_identical(family()$vars, "dec[start:end]")
  })
  # brms compiles threading(force = TRUE) with threads but generates serial
  # code, where start and end do not exist
  withr::with_options(list(brms.threads = brms::threading(2, force = TRUE)), {
    expect_identical(family()$vars, "dec")
  })
  withr::with_options(list(brms.threads = 2), {
    expect_identical(family()$vars, "dec[start:end]")
  })
})

test_that("the generated ddm call pairs the sliced response with the sliced decisions", {
  skip_on_cran()
  withr::local_seed(445)
  dat <- rddm(40, drift = 1, bound = 1.2, ndt = 0.3, zr = 0.55)
  model <- ddm("rt", "response")
  formula <- bmf(drift ~ 1, bound ~ 1, ndt ~ 1, zr ~ 1)

  # stanc accepts a call with two vector dpars swapped, and the compiled tests
  # build their own call, so the whole generated call is pinned here
  expect_match(stancode(formula, dat, model), "target += ddm_lpdf(Y | mu, drift, bound, ndt, zr, dec);",
               fixed = TRUE)
  expect_match(
    stancode(formula, dat, model, threads = brms::threading(2)),
    "ptarget += ddm_lpdf(Y[start:end] | mu, drift, bound, ndt, zr, dec[start:end]);",
    fixed = TRUE
  )
})
