# Recovery plan for rdm() in its version "simple": one correct and three error
# accumulators race, and the responses are 1 = correct, 2 to 4 = the errors.
# The start range sp keeps its default of 0; rdm_custom.R estimates it.
#
# The generator is the race written out from Brownian motion. Every accumulator
# of a trial draws its own first-passage time, the smallest wins, and the
# response time is ndt plus the winner's time. Without drift, the first time a
# Brownian motion reaches the distance d is (d / Z)^2 with Z standard normal.
# A drift v reweights that time t by exp(-v^2 t / 2) up to a constant, which is
# rejection sampling. The distance is cut into steps, because the path starts
# anew at each and a whole distance would be accepted with probability
# exp(-v d) only. bmm draws from the inverse Gaussian by a transformation
# (rrdm(), simulate_data()), and its likelihood is the closed form of the Wald
# density and survivor. None of them is called here and no density is written
# down, so an error in one, such as a wrong number of error accumulators, does
# not cancel.
#
# A within-person factor, easy and hard trials, acts on the drift rate of the
# correct response, the comparison the model is used for. It enters as an
# effect in the formula. `pars` names model parameters only, so bmmtools has no
# true value for b_driftc_condhard: the calibration ranks the effect and every
# recovery fit estimates it, but the recovery stage does not score it. The plan
# for the custom version scores both conditions.
rdm_choices <- 4L

# the effect of hard trials on the log drift rate of the correct response
rdm_effect <- -0.3

rdm_design <- function(n_trials) {
  data.frame(cond = factor(rep(c("easy", "hard"), length.out = n_trials)))
}

# first-passage times of Brownian motions with unit diffusion, one per element
# of the drift rates v and the distances d. Each round proposes one step for
# every motion that has not arrived; a step is accepted with probability
# exp(-1) or more
rdm_first_passage <- function(v, d) {
  left <- pmax(ceiling(v * d), 1)
  step <- d / left
  time <- numeric(length(v))
  while (length(open <- which(left > 0)) > 0L) {
    t <- (step[open] / stats::rnorm(length(open)))^2
    keep <- stats::runif(length(open)) < exp(-v[open]^2 * t / 2)
    time[open[keep]] <- time[open[keep]] + t[keep]
    left[open[keep]] <- left[open[keep]] - 1
  }
  time
}

# one trial per element of `driftc`; the other arguments have one value per
# trial or a single one
rdm_respond <- function(driftc, drifte, gap, ndt) {
  n <- length(driftc)
  drift <- cbind(driftc, matrix(drifte, n, rdm_choices - 1L))
  time <- matrix(rdm_first_passage(c(drift), rep_len(gap, length(drift))), n)
  winner <- apply(time, 1, which.min)
  data.frame(rt = ndt + time[cbind(seq_len(n), winner)], response = winner)
}

# one subject's trials, for the recovery grid; the parameters arrive on their
# natural scale, driftc as the drift rate on the easy trials
rdm_generator <- function(pars, n_trials, model, trial_design) {
  out <- rdm_respond(
    driftc = pars$driftc * exp(rdm_effect * (trial_design$cond == "hard")),
    drifte = pars$drifte, gap = pars$gap, ndt = pars$ndt
  )
  stats::setNames(out, c(model$resp_vars$rt, model$resp_vars$response))
}

# the calibration's data sets: one prior draw under the fit's names (every
# parameter on the log link) and the design data; the responses are drawn again
# from the subject values of that draw
rdm_sbc_generator <- function(draws, data) {
  subject <- function(par) {
    unname(draws[[sprintf("b_%s_Intercept", par)]] +
      draws[sprintf("r_id__%s[%s,Intercept]", par, as.character(data$id))])
  }
  data[c("rt", "response")] <- rdm_respond(
    driftc = exp(subject("driftc") + draws[["b_driftc_condhard"]] * (data$cond == "hard")),
    drifte = exp(subject("drifte")), gap = exp(subject("gap")), ndt = exp(subject("ndt"))
  )
  data
}

bmmtools::validation_plan(
  bmm::rdm(rt = "rt", response = "response", n_choices = rdm_choices),
  # each away from the centre of its default prior, so that the prior alone
  # does not recover it: driftc 4 is 0.8 prior SDs above the centre of
  # normal(1, 0.5), drifte 1.2 is 0.6 below that of normal(0.5, 0.5), gap 1.3
  # is 0.9 above that of normal(0, 0.3), and ndt 0.3 s is 0.6 above that of
  # normal(-1.5, 0.5). 75 % of the easy and 59 % of the hard trials are correct
  pars = c(driftc = log(4), drifte = log(1.2), gap = log(1.3), ndt = log(0.3)),
  # below the mean 0.5 of the exponential(2) priors
  sds = c(driftc = 0.25, drifte = 0.25, gap = 0.2, ndt = 0.2),
  # at 60 trials one person's log drift rate of the errors has a standard error
  # of 0.53, twice the between-person SD; at 300 trials it is 0.24
  grid = expand.grid(n_subjects = c(20L, 50L), n_trials = c(60L, 160L, 300L)),
  formula = bmm::bmf(
    driftc ~ 1 + cond + (1 | p | id), drifte ~ 1 + (1 | p | id),
    gap ~ 1 + (1 | p | id), ndt ~ 1 + (1 | p | id)
  ),
  trial_design = rdm_design,
  generator = rdm_generator,
  # as in the calibration, so that both stages sample alike
  sampler = list(control = list(adapt_delta = 0.95)),
  sbc = list(
    n_trials = 100L, generator = rdm_sbc_generator, cores_per_fit = 4L,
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
