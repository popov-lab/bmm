# Recovery plan for tcc() (independent normal noise). The generators run the
# observer forward and share no code with bmm: on every trial each of the 360
# options on the wheel gets a normal memory-match signal with mean d * f and
# SD 1, where f is read from the similarity vector at the option's distance
# from the target in whole degrees, and the observer reports the option with
# the largest signal. bmm computes the probability of each response instead,
# by quadrature over the winning signal (dtcc() in R, a table over d in Stan),
# so an error in dtcc(), rtcc() or the Stan table does not cancel.

# Laplace similarity that falls by a factor e over 20 degrees, scaled to 1 at
# the target and 0 opposite, written out here
tcc_f <- (exp(-(0:180) / 20) - exp(-9)) / (1 - exp(-9))
tcc_offsets <- -179:180

# reported errors in radians, one d per trial; the signals of a trial are one
# row of the matrix, so the winner is that row's largest
tcc_respond <- function(d) {
  f <- tcc_f[abs(tcc_offsets) + 1]
  signal <- matrix(stats::rnorm(length(d) * 360L), ncol = 360L) + outer(d, f)
  tcc_offsets[max.col(signal, ties.method = "first")] * pi / 180
}

# one subject's trials, for the recovery grid
tcc_generator <- function(pars, n_trials, model) {
  out <- data.frame(tcc_respond(rep(pars$d, n_trials)))
  names(out) <- model$resp_vars$resp_error
  out
}

# the calibration's data sets: bmmtools hands over one prior draw under the
# fit's names (d on the log scale) and the design data; the responses are
# drawn again from the subject values of that draw
tcc_sbc_generator <- function(draws, data) {
  subject <- draws[sprintf("r_id__d[%s,Intercept]", as.character(data$id))]
  data$y <- tcc_respond(exp(draws[["b_d_Intercept"]] + unname(subject)))
  data
}

# The prior-predictive row counts simulated subjects, not trials, from the
# response offsets in degrees that bmm's predictions return. ceiling = every
# response on the target option; floor = mean resultant length of the errors
# below its 95 % quantile under uniform responding (the Rayleigh test cannot
# tell the subject from guessing); near_dmax = a share of responses on the
# target of at least 0.747, the target's probability at d = 30, where the
# likelihood table ends (the summary does not see the draws of d themselves).
tcc_prior_summary <- function(yrep, data) {
  per_subject <- do.call(rbind, lapply(split(seq_len(nrow(data)), data$id), function(rows) {
    k <- yrep[, rows, drop = FALSE]
    theta <- k * pi / 180
    rbar <- sqrt(rowMeans(cos(theta))^2 + rowMeans(sin(theta))^2)
    on_target <- rowMeans(k == 0)
    data.frame(
      ceiling = on_target == 1,
      floor = rbar < sqrt(-log(0.05) / length(rows)),
      near_dmax = on_target >= 0.747,
      rbar = rbar
    )
  }))
  data.frame(
    response = "per subject",
    statistic = c("floor_rate", "ceiling_rate", "near_dmax_rate", "rbar_q05", "rbar_q50", "rbar_q95"),
    value = c(
      mean(per_subject$floor), mean(per_subject$ceiling), mean(per_subject$near_dmax),
      stats::quantile(per_subject$rbar, c(0.05, 0.5, 0.95), names = FALSE)
    )
  )
}

bmmtools::validation_plan(
  bmm::tcc(resp_error = "y", similarity = tcc_f),
  # d on the log scale: e^0 = 1 lies inside the range of 0.6 to 2.0 that tcc()
  # estimates for set sizes 1 to 8 of oberauer_lin_2017 with this similarity
  # (?tcc), and half a prior SD below the centre of the default prior (0.5,
  # d = 1.65)
  pars = c(d = 0),
  # keeps 95 % of the subjects between d = 0.56 and 1.80; below the median of
  # the default exponential(1) prior on the SD (0.69)
  sds = c(d = 0.3),
  # bmmtools' default grid without its cells of 30 trials
  grid = expand.grid(n_subjects = c(20L, 50L), n_trials = c(100L, 300L)),
  generator = tcc_generator,
  sbc = list(
    generator = tcc_sbc_generator, cores_per_fit = 4L,
    sampler = list(chains = 4L, iter = 1000L, warmup = 500L, control = list(adapt_delta = 0.95)),
    prior = brms::prior("normal(0.5, 0.5)", class = "Intercept", dpar = "d") +
      brms::prior("normal(0, 0.5)", class = "sd", dpar = "d"),
    prior_reason = paste(
      "Under bmm's default priors (log d intercept normal(0.5, 1), between-subject SD exponential(1)), 23.8 % of",
      "simulated data sets of 20 subjects hold a subject with d above 30, where the likelihood table ends: beyond",
      "it the probability of a response on the target no longer rises with d while the responses simulated from",
      "that subject keep sharpening, so the model cannot describe that subject; 15.5 % hold a subject with all 50",
      "responses on the target and 48.7 % one with d below 0.37, where responses are close to uniform. The",
      "calibration uses an intercept normal(0.5, 0.5) and a half-normal(0, 0.5) SD, which keeps the prior's centre",
      "and cuts these shares to 1.3 %, 0.2 % and 16.1 %. Calibration is shown for that region only; it does not",
      "speak for fits under bmm's default priors."
    )
  ),
  prior_check = list(
    summary = tcc_prior_summary, range = c(NA, NA),
    range_reason = paste(
      "Rates per simulated subject (draw x subject), not per trial: ceiling = every",
      "response on the target option; floor = mean resultant length of the errors",
      "below its 95 % quantile under uniform responding. Reported beside them:",
      "near_dmax_rate (at least 74.7 % of responses on the target, the target's",
      "probability at d = 30, where the likelihood table ends) and quantiles of",
      "the mean resultant length."
    )
  ),
  seed = 2026
)
