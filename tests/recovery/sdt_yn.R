# Recovery plan for sdt_yn() on one row per trial (ADR 0006). The generators
# run the observer forward and share no code with bmm: each trial draws one
# normal evidence value (mean 0 on noise trials, mean d on signal trials, SD 1,
# the equal-variance default) and the observer says "old" (1) when the evidence
# exceeds the criterion. bmm computes P(old) = 1 - pnorm(criterion - d * stimulus)
# instead, so an error in dsdt_yn(), rsdt_yn() or the Stan likelihood does not
# cancel.

# 1 = "old"; one d and criterion per trial, so a subject's values recycle
sdt_yn_respond <- function(stimulus, d, criterion) {
  evidence <- stats::rnorm(length(stimulus), mean = d * stimulus, sd = 1)
  as.integer(evidence > criterion)
}

# one subject's trials, for the recovery grid; the stimulus alternates so that
# noise and signal trials are balanced (the stimulus is a design variable and
# is part of the generated data)
sdt_yn_generator <- function(pars, n_trials, model) {
  stimulus <- rep_len(c(0L, 1L), n_trials)
  out <- data.frame(stimulus, sdt_yn_respond(stimulus, pars$d, pars$criterion))
  names(out) <- c(model$other_vars$stimulus, model$resp_vars$response)
  out
}

# the calibration's data sets: bmmtools hands over one prior draw under the
# fit's names and the design data (from sdt_yn_generator), and the responses are
# drawn again from the subject values of that draw
sdt_yn_sbc_generator <- function(draws, data) {
  subject <- function(par) {
    unname(draws[sprintf("r_id__%s[%s,Intercept]", par, as.character(data$id))])
  }
  d <- draws[["b_d_Intercept"]] + subject("d")
  criterion <- draws[["b_criterion_Intercept"]] + subject("criterion")
  data$response <- sdt_yn_respond(data$stimulus, d, criterion)
  data
}

# The prior-predictive row counts simulated subjects, not trials: on one row per
# trial every response sits at a bound of its own range, so per-trial floor and
# ceiling rates describe the row format rather than the prior. A (draw, subject)
# pair counts at the ceiling when every signal trial is "old" and every noise
# trial "new", and at the floor when one response is given on every trial. The
# index is hit rate minus false-alarm rate; it is below chance when it lies
# under its 2.5 % quantile for a subject at chance.
sdt_yn_prior_summary <- function(yrep, data) {
  # the 2.5 % quantile of hit rate minus false-alarm rate when both rates are
  # one p; p = 0.5 gives the widest spread, so no p flags more than 2.5 %
  chance_q <- function(n_old, n_new) {
    diff <- outer(0:n_old / n_old, 0:n_new / n_new, "-")
    p <- outer(stats::dbinom(0:n_old, n_old, 0.5), stats::dbinom(0:n_new, n_new, 0.5))
    o <- order(diff)
    diff[o][which(cumsum(p[o]) >= 0.025)[1]]
  }
  pairs <- do.call(rbind, lapply(split(seq_len(nrow(data)), data$id), function(rows) {
    signal <- rows[data$stimulus[rows] == 1]
    noise <- rows[data$stimulus[rows] == 0]
    hit <- rowMeans(yrep[, signal, drop = FALSE])
    fa <- rowMeans(yrep[, noise, drop = FALSE])
    data.frame(
      ceiling = hit == 1 & fa == 0,
      floor = hit == fa & hit %in% c(0, 1),
      # a hit or false-alarm rate of 0 or 1 alone already leaves the subject's
      # z-transformed rates unbounded; reported beside the stricter ceiling
      extreme = hit %in% c(0, 1) | fa %in% c(0, 1),
      index = hit - fa,
      below = hit - fa < chance_q(length(signal), length(noise))
    )
  }))
  data.frame(
    response = "per subject",
    statistic = c(
      "floor_rate", "ceiling_rate", "bound_rate_any", "extreme_cell_rate",
      "index_q05", "index_q50", "index_q95", "below_chance_rate"
    ),
    value = c(
      mean(pairs$floor), mean(pairs$ceiling), mean(pairs$floor | pairs$ceiling),
      mean(pairs$extreme),
      stats::quantile(pairs$index, c(0.05, 0.5, 0.95), names = FALSE),
      mean(pairs$below)
    )
  )
}

bmmtools::validation_plan(
  bmm::sdt_yn(response = "response", stimulus = "stimulus"),
  # d = 1.8 sits 0.8 prior SDs above the prior centre (1); criterion = 1.2 is
  # 0.5 SDs above its centre (0.5, SD 1.5) and conservative, since the unbiased
  # observer sits at d / 2 = 0.9. The default criterion member of the
  # criterion / bias group is estimated; bias is not named.
  pars = c(d = 1.8, criterion = 1.2),
  # both below the prior's mean SD (exponential(1) has mean 1)
  sds = c(d = 0.4, criterion = 0.3),
  # bmmtools' default grid: a trial row is cheap, and 30 trials (15 per
  # stimulus class) still pin d and criterion once subjects share a population
  grid = expand.grid(n_subjects = c(20L, 50L), n_trials = c(30L, 100L, 300L)),
  generator = sdt_yn_generator,
  # cores per fit, one per chain; sampler budget as the tcc_cd plan (#593)
  # needed it
  sbc = list(
    generator = sdt_yn_sbc_generator, cores_per_fit = 4L,
    sampler = list(chains = 4L, iter = 1000L, warmup = 500L, control = list(adapt_delta = 0.95))
  ),
  # floor and ceiling per simulated subject (see the summary above); bmmtools
  # knows no range for a trial row, and the reason is printed on the card
  prior_check = list(
    summary = sdt_yn_prior_summary, range = c(NA, NA),
    range_reason = paste(
      "Rates per simulated subject (draw x subject), not per trial: ceiling =",
      "every signal trial \"old\" and every noise trial \"new\"; floor = one",
      "response on every trial. Reported beside them: extreme_cell_rate (a",
      "hit or false-alarm rate of 0 or 1), quantiles of hit minus false-alarm",
      "rate, and below_chance_rate (under its 2.5 % chance quantile)."
    )
  ),
  seed = 2026
)
