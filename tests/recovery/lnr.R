# Recovery plan for lnr() in its version "simple": one correct and three error
# accumulators race, and the responses are 1 = correct, 2 to 4 = the errors.
#
# The generator is the race written out. Every accumulator of a trial draws its
# own log finishing time from a normal distribution, the smallest wins, and the
# response time is ndt plus the winner's finishing time. simulate_data() of
# this version does not draw the error accumulators one by one: it inverts the
# survivor of their minimum with one uniform, and the likelihood is the
# winner's log-normal density times the losers' survivors. Neither is called
# here, and neither is rlnr(), so an error in one, such as a wrong number of
# error accumulators, does not cancel.
#
# A within-person factor, easy and hard trials, acts on the meanlog of the
# correct response, the comparison the model is used for. It enters as an
# effect in the formula. `pars` names model parameters only, so bmmtools has no
# true value for b_correct_condhard: the calibration ranks the effect and every
# recovery fit estimates it, but the recovery stage does not score it. The plan
# for the custom version (lnr_custom.R) scores both conditions.
lnr_choices <- 4L

# hard trials are slower: the effect on the meanlog of the correct response
lnr_effect <- 0.4

lnr_design <- function(n_trials) {
  data.frame(cond = factor(rep(c("easy", "hard"), length.out = n_trials)))
}

# one trial per element of `correct`; the other arguments have one value per
# trial or a single one
lnr_respond <- function(correct, error, sdlog, ndt) {
  n <- length(correct)
  meanlog <- cbind(correct, matrix(error, n, lnr_choices - 1L))
  log_time <- matrix(stats::rnorm(length(meanlog), meanlog, sdlog), n)
  winner <- apply(log_time, 1, which.min)
  data.frame(rt = ndt + exp(log_time[cbind(seq_len(n), winner)]), response = winner)
}

# one subject's trials, for the recovery grid; `correct` is the meanlog on the
# easy trials, and ndt and s arrive on their natural scale
lnr_generator <- function(pars, n_trials, model, trial_design) {
  out <- lnr_respond(
    correct = pars$correct + lnr_effect * (trial_design$cond == "hard"),
    error = pars$error, sdlog = pars$s, ndt = pars$ndt
  )
  stats::setNames(out, c(model$resp_vars$rt, model$resp_vars$response))
}

# the calibration's data sets: one prior draw under the fit's names (the
# meanlogs on the identity link, ndt and s on the log link) and the design
# data; the responses are drawn again from the subject values of that draw
lnr_sbc_generator <- function(draws, data) {
  subject <- function(par) {
    unname(draws[[sprintf("b_%s_Intercept", par)]] +
      draws[sprintf("r_id__%s[%s,Intercept]", par, as.character(data$id))])
  }
  data[c("rt", "response")] <- lnr_respond(
    correct = subject("correct") + draws[["b_correct_condhard"]] * (data$cond == "hard"),
    error = subject("error"), sdlog = exp(subject("s")), ndt = exp(subject("ndt"))
  )
  data
}

bmmtools::validation_plan(
  bmm::lnr(rt = "rt", response = "response", n_choices = lnr_choices),
  # each away from the centre of its default prior, so that the prior alone
  # does not recover it: correct -0.8 is 0.4 prior SDs above the centre of
  # normal(-1, 0.5), error 0.5 is 1 above that of normal(0, 0.5), ndt 0.3 s is
  # 0.6 above that of normal(-1.5, 0.5), and the sdlog 0.6 is 1 below that of
  # normal(0, 0.5). 85 % of the easy and 70 % of the hard trials are correct
  pars = c(correct = -0.8, error = 0.5, ndt = log(0.3), s = log(0.6)),
  # below the mean 0.5 of the exponential(2) priors
  sds = c(correct = 0.3, error = 0.3, ndt = 0.2, s = 0.15),
  # 60 trials are 30 per condition, of which about 4 easy and 9 hard ones are
  # errors
  grid = expand.grid(n_subjects = c(20L, 50L), n_trials = c(60L, 160L, 300L)),
  formula = bmm::bmf(
    correct ~ 1 + cond + (1 | p | id), error ~ 1 + (1 | p | id),
    ndt ~ 1 + (1 | p | id), s ~ 1 + (1 | p | id)
  ),
  trial_design = lnr_design,
  generator = lnr_generator,
  # at the default adapt_delta of 0.8 the small fit behind bmm's pp_check()
  # tests of lnr() had divergent transitions, at 0.95 none
  sampler = list(control = list(adapt_delta = 0.95)),
  sbc = list(
    n_trials = 100L, generator = lnr_sbc_generator, cores_per_fit = 4L,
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
