# Recovery plan for ezcdm() (the EZ circular diffusion model), three-parameter
# version: the drift angle is 0 because responses are coded as deviations from
# the target.
#
# The generator runs the model forward and shares no code with bmm. Each
# trial is a two-dimensional Wiener process with noise 1 per dimension that
# starts at the centre of a disk, drifts with speed `drift` towards angle 0
# and stops at the first step outside the circle of radius `bound`; the
# response angle is the angle of the exit point and the decision time is the
# time of the step. The non-decision time is added to the decision time. The
# trials of a cell are then summarised the way ezcdm() defines its data: the
# circular mean and the circular variance (1 - mean resultant length) of the
# angles, and the mean and the variance (denominator n - 1) of the response
# times, as ezcdm_summary_stats(method = "simple") returns them. bmm
# evaluates the closed-form moments of the same process (a / v) * I1 / I0 and
# a von Mises concentration a * v, plus a Gamma/normal approximation to the
# sampling distribution of the RT statistics, so an error in dezcdm(),
# rezcdm() or the Stan function does not cancel.
#
# Euler steps: dt is 0.001 s at the truth below, smaller when the drift is
# large and larger (up to 0.1 s) when the boundary is large, so that one step
# stays a small fraction of the boundary at any prior draw of the calibration.
# A path observed at discrete steps crosses the circle later than the
# continuous path; the boundary is therefore moved inward by 0.5826 * sqrt(dt)
# (the Broadie-Glasserman-Kou continuity correction, which holds for any
# diffusion with unit noise at the boundary).
#
# The calibration refuses some simulated data sets (`sbc$accept`, below).
# That needs bmmtools 0.3.1.9000 or later (the development version on
# GitHub). bmmtools 0.3.1 would build this plan without an error and apply
# the rule nowhere, so its calibration would include the data sets the rule
# refuses; the plan therefore stops under it.
if (!"accept" %in% names(formals(bmmtools::sbc))) stop("This plan needs bmmtools 0.3.1.9000 or later (sbc(accept =)).")

ezcdm_euler <- function(drift, bound) {
  n <- length(drift)
  dt <- pmin(1e-3 * pmin(pmax(bound^2, 1), 100), 0.02 * bound / pmax(drift, 1e-3))
  reach <- bound - 0.5826 * sqrt(dt)
  x <- y <- elapsed <- numeric(n)
  angle <- time <- numeric(n)
  active <- seq_len(n)
  while (length(active) > 0) {
    m <- length(active)
    step <- sqrt(dt[active])
    x[active] <- x[active] + drift[active] * dt[active] + step * stats::rnorm(m)
    y[active] <- y[active] + step * stats::rnorm(m)
    elapsed[active] <- elapsed[active] + dt[active]
    out <- x[active]^2 + y[active]^2 >= reach[active]^2
    done <- active[out]
    angle[done] <- atan2(y[done], x[done])
    time[done] <- elapsed[done]
    active <- active[!out]
  }
  list(angle = angle, time = time)
}

# `group` numbers the cells, `n_per_cell` is the number of trials of each
ezcdm_cells <- function(drift, bound, ndt, n_per_cell) {
  group <- rep(seq_along(drift), n_per_cell)
  path <- ezcdm_euler(drift[group], bound[group])
  rt <- ndt[group] + path$time
  n <- as.vector(rowsum(rep(1, length(group)), group))
  mean_cos <- as.vector(rowsum(cos(path$angle), group)) / n
  mean_sin <- as.vector(rowsum(sin(path$angle), group)) / n
  mean_rt <- as.vector(rowsum(rt, group)) / n
  data.frame(
    mean_angle = atan2(mean_sin, mean_cos),
    var_angle = 1 - sqrt(mean_cos^2 + mean_sin^2),
    mean_rt = mean_rt,
    var_rt = as.vector(rowsum((rt - mean_rt[group])^2, group)) / (n - 1),
    n_trials = n_per_cell
  )
}

# one subject's row, for the recovery grid
ezcdm_generator <- function(pars, n_trials, model) {
  out <- ezcdm_cells(pars$drift, pars$bound, pars$ndt, n_trials)
  names(out) <- c(unlist(model$resp_vars), model$other_vars$n_trials)
  out
}

# the calibration's data sets: bmmtools hands over one prior draw under the
# fit's names (log links on drift, bound and ndt) and the design data, one row
# per subject; the statistics are drawn again from the subject values
ezcdm_sbc_generator <- function(draws, data) {
  subject <- function(par) {
    exp(draws[[sprintf("b_%s_Intercept", par)]] +
          unname(draws[sprintf("r_id__%s[%s,Intercept]", par, as.character(data$id))]))
  }
  out <- ezcdm_cells(subject("drift"), subject("bound"), subject("ndt"), data$n_trials)
  data[c("mean_angle", "var_angle", "mean_rt", "var_rt")] <-
    out[c("mean_angle", "var_angle", "mean_rt", "var_rt")]
  data
}

bmmtools::validation_plan(
  bmm::ezcdm(
    mean_angle = "mean_angle", var_angle = "var_angle",
    mean_rt = "mean_rt", var_rt = "var_rt", n_trials = "n_trials"
  ),
  # on the link scale (all three are logs). Default priors: drift
  # normal(0.5, 1), bound normal(0.5, 1), ndt normal(-1.5, 0.5). Drift 3.5
  # (log 1.25) is 0.75 SD above the prior centre, bound 1 (log 0) is 0.5 SD
  # below it, ndt 0.35 s (log -1.05) is 0.9 SD above it; the concentration
  # a * v = 3.5 gives a mean decision time of 0.24 s, so the RT statistics
  # carry real information on the three parameters
  pars = c(drift = log(3.5), bound = log(1), ndt = log(0.35)),
  # the SDs of the ezdm entry for drift and bound, a little less on ndt
  # because the RT variance gives it the least information
  sds = c(drift = 0.3, bound = 0.2, ndt = 0.15),
  # one row per subject (the statistics are per subject), so the grid's
  # n_trials is the number of trials summarised in each row; the default grid
  # (30, 100, 300) covers the range where the Gamma/normal approximation of
  # the RT statistics is worst (30) and good (300)
  generator = ezcdm_generator,
  sbc = list(
    generator = ezcdm_sbc_generator, cores_per_fit = 4L,
    # longer chains for margin, not as a repair: a diagnosis of the stuck fits
    # found none that needed them; thinning by 40 keeps the maximum rank at
    # 199, as 1000 iterations gave it, so the per-fit bar and the band read on
    # one scale
    sampler = list(chains = 4L, iter = 3000L, warmup = 1000L, control = list(adapt_delta = 0.95)),
    thin_ranks = 40L,
    # a data set with a row whose RT SD is under 5% of its mean RT is refused
    # together with its prior draw; the rule reads the simulated data only and
    # calls no helper, because the stage key reads the function's own text
    accept = function(data) all(sqrt(data$var_rt) / data$mean_rt >= 0.05),
    accept_reason = paste(
      "A data set is refused when one of its rows has a standard deviation of the response times below 5% of their",
      "mean, at the 50 trials per row of this calibration. The model reads such a row as a decision of a few",
      "milliseconds and fixes that subject's non-decision time almost exactly; with a random effect on the",
      "non-decision time the sampler then often runs at its maximum tree depth for most transitions (called stuck",
      "below), and some of these fits fail the convergence check. This comes from how brms writes subject effects,",
      "as an intercept plus an offset; no defect was found in the likelihood.",
      "The rule reads the simulated data only, so the ranks of a correct implementation stay uniform on the data",
      "sets it keeps (Modrák et al., 2025, Bayesian Analysis 20(2), section 3.2). It is close to necessary, not",
      "sufficient: in two runs it was not read off, it caught 24 of 25 and 28 of 34 stuck fits, but only 24 of 39",
      "and 28 of 36 of the data sets it would refuse got stuck, and 8 and 15 of them failed the convergence check.",
      "It would have refused 36 and 39 of 200 data sets in two earlier runs under this prior, and 36 of 100 under",
      "bmm's default priors. The kept draws are therefore not",
      "distributed as the prior, and the calibration speaks for the region the rule keeps. bmm() warns about such",
      "rows when it fits an ezcdm() model: below 5% up to 200 trials, rising to 8% at 512; rows of fewer than 30",
      "trials are not checked."
    ),
    # in an earlier calibration under bmm's default priors a third of the fits
    # got stuck on subjects with boundaries far below any published fit; this
    # prior was chosen from the literature and the design before any
    # calibration ran under it, and the card prints the reason
    prior = brms::prior("normal(0.5, 0.5)", class = "Intercept", dpar = "bound") +
      brms::prior("normal(0, 0.5)", class = "sd", dpar = "drift") +
      brms::prior("normal(0, 0.5)", class = "sd", dpar = "bound") +
      brms::prior("normal(0, 0.5)", class = "sd", dpar = "ndt"),
    prior_reason = paste(
      "Published circular diffusion fits (noise 1) put the boundary between 1.6 and 4.1 (Smith et al., 2020;",
      "Qarehdaghi & Amani Rad, 2024) and imply a between-participant SD near 0.25 to 0.45 on the log scale,",
      "derived from the ranges of four participants. bmm's default priors (bound intercept normal(0.5, 1),",
      "between-subject SDs exponential(2)) put a fifth of simulated data sets at two or more subjects with",
      "boundaries below 0.3, where responses are near uniform and decisions take under 50 ms; most such fits in",
      "an earlier run did not converge. The calibration uses a bound intercept normal(0.5, 0.5) and",
      "half-normal(0, 0.5) SDs, fixed before any calibration ran under them; the drift and non-decision time",
      "intercepts keep bmm's priors. Calibration is shown for that region only."
    )
  ),
  # the prior draws hold the circular mean only (posterior_predict returns
  # rezcdm()$mean_angle), so no floor or ceiling can be judged; the card prints
  # the reason
  prior_check = list(
    range = c(NA, NA),
    range_reason = paste(
      "Not judged: the prior-predictive draws hold the circular mean only,",
      "which has no floor or ceiling; the RT moments and the circular variance",
      "need bmmtools to draw through bmm::pp_simulate()."
    )
  ),
  seed = 2026
)
