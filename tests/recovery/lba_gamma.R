# Recovery plan for lba() with a gamma drift, in its version "simple": one
# correct and two error accumulators race, and the responses are 1 = correct,
# 2 and 3 = the errors.
#
# The generator is the race written out. Every accumulator of a trial draws its
# own start point and its own drift rate, rises in a straight line, and the
# first at the threshold gives the response. A gamma drift rate with shape v
# and rate 1, the value at which lba() fixes `s`, is half a chi-square variable
# with 2v degrees of freedom; bmm's own samplers draw it from the shape and the
# rate. Neither rlba() nor simulate_data() is called here, so an error they
# share with the density, such as a wrong threshold or a scale in place of the
# rate, does not cancel.
#
# A within-person factor, easy and hard trials, acts on the shape of the
# correct response. It enters as an effect in the formula. `pars` names model
# parameters only, so bmmtools has no true value for b_driftc_condhard: the
# calibration ranks the effect and every recovery fit estimates it, but the
# recovery stage does not score it.
lbag_choices <- 3L

# evidence for the correct response comes in more slowly on hard trials; the
# effect is on the log of the shape
lbag_effect <- -0.4

lbag_design <- function(n_trials) {
  data.frame(cond = factor(rep(c("easy", "hard"), length.out = n_trials)))
}

# one trial per element of `driftc`, the shape for the correct response; the
# other arguments have one value per trial or a single one
lbag_respond <- function(driftc, drifte, gap, sp, ndt) {
  n <- length(driftc)
  shape <- cbind(driftc, matrix(drifte, n, lbag_choices - 1L))
  start <- sp * matrix(stats::runif(length(shape)), n)
  # a shape near zero, which a prior draw of the calibration can hold, gives
  # drift rates that round to zero, and then no accumulator would finish
  drift <- pmax(stats::rchisq(length(shape), 2 * shape) / 2, .Machine$double.xmin)
  time <- (gap + sp - start) / matrix(drift, n)
  winner <- apply(time, 1, which.min)
  data.frame(rt = ndt + time[cbind(seq_len(n), winner)], response = winner)
}

# one subject's trials, for the recovery grid; `driftc` is the shape on the easy
# trials, and every parameter arrives on its natural scale
lbag_generator <- function(pars, n_trials, model, trial_design) {
  out <- lbag_respond(
    driftc = pars$driftc * exp(lbag_effect * (trial_design$cond == "hard")),
    drifte = pars$drifte, gap = pars$gap, sp = pars$sp, ndt = pars$ndt
  )
  stats::setNames(out, c(model$resp_vars$rt, model$resp_vars$response))
}

# the calibration's data sets: one prior draw under the fit's names, every
# parameter on the log link, and the design data; the responses are drawn again
# from the subject values of that draw
lbag_sbc_generator <- function(draws, data) {
  subject <- function(par) {
    unname(draws[[sprintf("b_%s_Intercept", par)]] +
      draws[sprintf("r_id__%s[%s,Intercept]", par, as.character(data$id))])
  }
  data[c("rt", "response")] <- lbag_respond(
    driftc = exp(subject("driftc") + draws[["b_driftc_condhard"]] * (data$cond == "hard")),
    drifte = exp(subject("drifte")),
    gap = exp(subject("gap")), sp = exp(subject("sp")), ndt = exp(subject("ndt"))
  )
  data
}

bmmtools::validation_plan(
  bmm::lba(rt = "rt", response = "response", n_choices = lbag_choices, distribution = "gamma"),
  # log shapes, each away from the centre of its default prior, so that the
  # prior alone does not recover it: driftc 1.5 is 1 prior SD above the centre of
  # normal(1, 0.5) and drifte 0.25 is 0.5 below that of normal(0.5, 0.5). gap,
  # sp and ndt are those of lba.R. 87 % of the easy and 71 % of the hard trials
  # are correct
  pars = c(driftc = 1.5, drifte = 0.25, gap = log(0.5), sp = log(0.3), ndt = log(0.3)),
  # below the prior means of 0.5
  sds = c(driftc = 0.3, drifte = 0.25, gap = 0.2, sp = 0.2, ndt = 0.2),
  # 60 trials are 30 per condition, of which about 4 easy and 9 hard ones are
  # errors
  grid = expand.grid(n_subjects = c(20L, 50L), n_trials = c(60L, 160L, 300L)),
  formula = bmm::bmf(
    driftc ~ 1 + cond + (1 | p | id), drifte ~ 1 + (1 | p | id),
    gap ~ 1 + (1 | p | id), sp ~ 1 + (1 | p | id), ndt ~ 1 + (1 | p | id)
  ),
  trial_design = lbag_design,
  generator = lbag_generator,
  # as in the calibration: gap, sp and ndt can stand in for each other in part
  sampler = list(control = list(adapt_delta = 0.95)),
  sbc = list(
    n_trials = 100L, generator = lbag_sbc_generator, cores_per_fit = 4L,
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
