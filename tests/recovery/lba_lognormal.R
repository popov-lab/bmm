# Recovery plan for lba() with a lognormal drift, in its version "simple": one
# correct and two error accumulators race, and the responses are 1 = correct,
# 2 and 3 = the errors.
#
# The generator is the race written out. Every accumulator of a trial draws its
# own start point and its own drift rate, the exponential of a normal variable,
# rises in a straight line, and the first at the threshold gives the response.
# Neither rlba() nor simulate_data() is called here, so an error they share with
# the density, such as a wrong threshold or a wrong scale of the meanlog, does
# not cancel.
#
# `gap` is fixed: multiplying gap and sp by a constant and adding its logarithm
# to both meanlogs leaves the likelihood unchanged, so bmm() refuses a formula
# that fixes none of them (see ?lba). The formula and the plan's model fix it at
# the same value, and the plan neither varies it over subjects nor scores it.
#
# A within-person factor, easy and hard trials, acts on the meanlog of the
# correct response. It enters as an effect in the formula. `pars` names model
# parameters only, so bmmtools has no true value for b_driftc_condhard: the
# calibration ranks the effect and every recovery fit estimates it, but the
# recovery stage does not score it.
lbal_choices <- 3L

# on the log link: the centre of bmm's default prior of gap, as ?lba advises
lbal_gap <- -0.5

# evidence for the correct response comes in more slowly on hard trials
lbal_effect <- -0.4

lbal_design <- function(n_trials) {
  data.frame(cond = factor(rep(c("easy", "hard"), length.out = n_trials)))
}

# one trial per element of `driftc`, the meanlog for the correct response; the
# other arguments have one value per trial or a single one. The sdlog is 1, the
# value at which lba() fixes `s`
lbal_respond <- function(driftc, drifte, gap, sp, ndt) {
  n <- length(driftc)
  meanlog <- cbind(driftc, matrix(drifte, n, lbal_choices - 1L))
  start <- sp * matrix(stats::runif(length(meanlog)), n)
  time <- (gap + sp - start) / exp(meanlog + matrix(stats::rnorm(length(meanlog)), n))
  winner <- apply(time, 1, which.min)
  data.frame(rt = ndt + time[cbind(seq_len(n), winner)], response = winner)
}

# one subject's trials, for the recovery grid; `driftc` is the meanlog on the
# easy trials, and gap, sp and ndt arrive on their natural scale
lbal_generator <- function(pars, n_trials, model, trial_design) {
  out <- lbal_respond(
    driftc = pars$driftc + lbal_effect * (trial_design$cond == "hard"),
    drifte = pars$drifte, gap = pars$gap, sp = pars$sp, ndt = pars$ndt
  )
  stats::setNames(out, c(model$resp_vars$rt, model$resp_vars$response))
}

# the calibration's data sets: one prior draw under the fit's names (the
# meanlogs on the identity link, sp and ndt on the log link) and the design
# data; the responses are drawn again from the subject values of that draw
lbal_sbc_generator <- function(draws, data) {
  subject <- function(par) {
    unname(draws[[sprintf("b_%s_Intercept", par)]] +
      draws[sprintf("r_id__%s[%s,Intercept]", par, as.character(data$id))])
  }
  data[c("rt", "response")] <- lbal_respond(
    driftc = subject("driftc") + draws[["b_driftc_condhard"]] * (data$cond == "hard"),
    drifte = subject("drifte"),
    gap = exp(lbal_gap), sp = exp(subject("sp")), ndt = exp(subject("ndt"))
  )
  data
}

lbal_model <- bmm::lba(rt = "rt", response = "response", n_choices = lbal_choices, distribution = "lognormal")
# bmmtools reads the parameters without a true value in `pars` off the model
lbal_model$fixed_parameters$gap <- lbal_gap

bmmtools::validation_plan(
  lbal_model,
  # each away from the centre of its default prior, so that the prior alone
  # does not recover it: driftc 1 is 1 prior SD above the centre of
  # normal(0.5, 0.5) and drifte -0.25 is 0.5 below that of normal(0, 0.5). sp
  # and ndt are those of lba.R. With gap fixed the data say little about sp, so
  # its posterior stays close to its prior. 70 % of the easy and 59 % of the
  # hard trials are correct
  pars = c(driftc = 1, drifte = -0.25, sp = log(0.3), ndt = log(0.3)),
  # below the prior means of 0.5
  sds = c(driftc = 0.3, drifte = 0.25, sp = 0.2, ndt = 0.2),
  # 60 trials are 30 per condition, of which about 9 easy and 12 hard ones are
  # errors
  grid = expand.grid(n_subjects = c(20L, 50L), n_trials = c(60L, 160L, 300L)),
  formula = bmm::bmf(
    driftc ~ 1 + cond + (1 | p | id), drifte ~ 1 + (1 | p | id),
    gap = lbal_gap, sp ~ 1 + (1 | p | id), ndt ~ 1 + (1 | p | id)
  ),
  trial_design = lbal_design,
  generator = lbal_generator,
  # as in the calibration: sp and ndt can stand in for each other in part
  sampler = list(control = list(adapt_delta = 0.95)),
  sbc = list(
    n_trials = 100L, generator = lbal_sbc_generator, cores_per_fit = 4L,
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
