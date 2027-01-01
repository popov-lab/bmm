# Recovery plan for lba() in its version "simple": one correct and two error
# accumulators race, and the responses are 1 = correct, 2 and 3 = the errors.
#
# The generator is the race written out. Every accumulator of a trial draws its
# own start point and its own drift rate, rises in a straight line, and the
# first at the threshold gives the response. The drift rates are drawn by
# rejection, bmm's own samplers invert the normal distribution function, and
# the likelihood is a closed form of the density and the survivor. Neither
# rlba() nor simulate_data() is called here, so an error they share with the
# density, such as a wrong threshold or a wrong truncation, does not cancel.
#
# A within-person factor, easy and hard trials, acts on the drift rate of the
# correct response, the comparison the model is used for. It enters as an
# effect in the formula. `pars` names model parameters only, so bmmtools has no
# true value for b_driftc_condhard: the calibration ranks the effect and every
# recovery fit estimates it, but the recovery stage does not score it. The plan
# for the custom version (lba_custom.R) scores both conditions.
lba_choices <- 3L

# evidence for the correct response comes in more slowly on hard trials
lba_effect <- -0.8

lba_design <- function(n_trials) {
  data.frame(cond = factor(rep(c("easy", "hard"), length.out = n_trials)))
}

# One drift rate per element of `mean`: normal with SD 1, the value at which
# lba() fixes `s`, given that it is positive. Above 0 a draw is repeated until
# it is positive. Below 0 that would take too long for the persons a prior draw
# can hold, so an exponential is proposed there and thinned to the normal tail
lba_drift <- function(mean) {
  drift <- rep(NA_real_, length(mean))
  while (length(open <- which(is.na(drift))) > 0) {
    m <- mean[open]
    rate <- (sqrt(m^2 + 4) - m) / 2
    proposal <- ifelse(m > 0, stats::rnorm(length(m), m), stats::rexp(length(m), rate))
    keep <- ifelse(
      m > 0, proposal > 0,
      stats::runif(length(m)) < exp(-(proposal - m - rate)^2 / 2)
    )
    drift[open[keep]] <- proposal[keep]
  }
  drift
}

# one trial per element of `driftc`; the other arguments have one value per
# trial or a single one
lba_respond <- function(driftc, drifte, gap, sp, ndt) {
  n <- length(driftc)
  mean <- cbind(driftc, matrix(drifte, n, lba_choices - 1L))
  start <- sp * matrix(stats::runif(length(mean)), n)
  time <- (gap + sp - start) / matrix(lba_drift(as.vector(mean)), n)
  winner <- apply(time, 1, which.min)
  data.frame(rt = ndt + time[cbind(seq_len(n), winner)], response = winner)
}

# one subject's trials, for the recovery grid; `driftc` is the mean drift on
# the easy trials, and gap, sp and ndt arrive on their natural scale
lba_generator <- function(pars, n_trials, model, trial_design) {
  out <- lba_respond(
    driftc = pars$driftc + lba_effect * (trial_design$cond == "hard"),
    drifte = pars$drifte, gap = pars$gap, sp = pars$sp, ndt = pars$ndt
  )
  stats::setNames(out, c(model$resp_vars$rt, model$resp_vars$response))
}

# the calibration's data sets: one prior draw under the fit's names (the drift
# rates on the identity link, gap, sp and ndt on the log link) and the design
# data; the responses are drawn again from the subject values of that draw
lba_sbc_generator <- function(draws, data) {
  subject <- function(par) {
    unname(draws[[sprintf("b_%s_Intercept", par)]] +
      draws[sprintf("r_id__%s[%s,Intercept]", par, as.character(data$id))])
  }
  data[c("rt", "response")] <- lba_respond(
    driftc = subject("driftc") + draws[["b_driftc_condhard"]] * (data$cond == "hard"),
    drifte = subject("drifte"),
    gap = exp(subject("gap")), sp = exp(subject("sp")), ndt = exp(subject("ndt"))
  )
  data
}

bmmtools::validation_plan(
  bmm::lba(rt = "rt", response = "response", n_choices = lba_choices),
  # each away from the centre of its default prior, so that the prior alone
  # does not recover it: driftc 3.5 is 0.5 prior SDs above the centre of
  # normal(3, 1), drifte 1.5 is 0.5 above that of normal(1, 1), gap 0.5 and
  # sp 0.3 are 0.4 below those of normal(-0.5, 0.5) and normal(-1, 0.5), and
  # ndt 0.3 s is 0.6 above that of normal(-1.5, 0.5). 84 % of the easy and 66 %
  # of the hard trials are correct
  pars = c(driftc = 3.5, drifte = 1.5, gap = log(0.5), sp = log(0.3), ndt = log(0.3)),
  # below the prior means, 1 for the drift rates and 0.5 for the others
  sds = c(driftc = 0.5, drifte = 0.3, gap = 0.2, sp = 0.2, ndt = 0.2),
  # 60 trials are 30 per condition, of which about 5 easy and 10 hard ones are
  # errors
  grid = expand.grid(n_subjects = c(20L, 50L), n_trials = c(60L, 160L, 300L)),
  formula = bmm::bmf(
    driftc ~ 1 + cond + (1 | p | id), drifte ~ 1 + (1 | p | id),
    gap ~ 1 + (1 | p | id), sp ~ 1 + (1 | p | id), ndt ~ 1 + (1 | p | id)
  ),
  trial_design = lba_design,
  generator = lba_generator,
  # as in the calibration: gap, sp and ndt can stand in for each other in part
  sampler = list(control = list(adapt_delta = 0.95)),
  sbc = list(
    n_trials = 100L, generator = lba_sbc_generator, cores_per_fit = 4L,
    sampler = list(chains = 4L, iter = 1000L, warmup = 500L, control = list(adapt_delta = 0.95))
  ),
  # bmmtools knows no range for the response times of a race model
  prior_check = list(
    range = c(0.15, 5),
    range_reason = paste(
      "Single response times are judged against a plausibility range of 0.15 to",
      "5 s, the range bmmtools uses for the mean response times of ezdm, not a",
      "bound of the response. The choices are not judged."
    )
  ),
  seed = 2026
)
