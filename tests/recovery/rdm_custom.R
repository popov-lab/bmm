# Recovery plan for rdm() in its version "custom": named response categories,
# each with its own drift rate and a number of accumulators that varies over the
# trials, and an estimated start range sp. The task is a choice among the
# target, two similar lures, and one or three items that were not presented
# (npl).
#
# The generator is the race written out from Brownian motion. Every accumulator
# of a trial draws its own start point, uniform on 0 to sp, and its own
# first-passage time over the distance that is left to the threshold gap + sp;
# the smallest time wins, and the response time is ndt plus the winner's time.
# Without drift, the first time a Brownian motion reaches the distance d is
# (d / Z)^2 with Z standard normal. A drift v reweights that time t by
# exp(-v^2 t / 2) up to a constant, which is rejection sampling. The distance is
# cut into steps, because the path starts anew at each and a whole distance
# would be accepted with probability exp(-v d) only. bmm draws from the inverse
# Gaussian by a transformation (rrdm(), simulate_data()), and its likelihood is
# the closed form of the density and survivor averaged over the start point,
# each survivor raised to its count. None of them is called here and no density
# is written down, so an error in how sp or a count enters does not cancel.
#
# A within-person factor, easy and hard trials, acts on the drift rate of the
# target, the comparison the model is used for. It is coded in the accumulator
# counts: the target on easy and on hard trials are two categories, and each has
# one accumulator on its own trials and none on the others. Both drift rates are
# then parameters of the model, which the recovery stage scores.

# the category names and the columns that hold their counts
rdmc_counts <- c(targeteasy = "n_easy", targethard = "n_hard", lure = "n_lure", npl = "n_npl")

# the two conditions crossed with one or three items not presented
rdmc_design <- function(n_trials) {
  cell <- rep(1:4, length.out = n_trials)
  data.frame(
    n_easy = as.integer(cell %in% 1:2), n_hard = as.integer(cell %in% 3:4),
    n_lure = 2L, n_npl = ifelse(cell %in% c(1L, 3L), 1L, 3L)
  )
}

# first-passage times of Brownian motions with unit diffusion, one per element
# of the drift rates v and the distances d. Each round proposes one step for
# every motion that has not arrived; a step is accepted with probability
# exp(-1) or more
rdmc_first_passage <- function(v, d) {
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

# One trial per row of `drift` and `design`. `drift` has one column per
# category; the other parameters have one value per trial or a single one
rdmc_respond <- function(drift, design, gap, sp, ndt) {
  n <- nrow(drift)
  counts <- as.matrix(design[rdmc_counts])
  # one column per accumulator: its category and its place within it
  copies <- apply(counts, 2, max)
  category <- rep(seq_along(copies), copies)
  copy <- rep(sequence(copies), each = n)
  start <- stats::runif(length(copy), 0, sp)
  time <- matrix(rdmc_first_passage(c(drift[, category]), gap + sp - start), n)
  # an accumulator beyond the trial's count never finishes
  time[counts[, category] < copy] <- Inf
  winner <- apply(time, 1, which.min)
  data.frame(
    rt = ndt + time[cbind(seq_len(n), winner)],
    label = names(rdmc_counts)[category[winner]]
  )
}

# one subject's trials, for the recovery grid; the parameters arrive on their
# natural scale
rdmc_generator <- function(pars, n_trials, model, trial_design) {
  drift <- matrix(unlist(pars[names(rdmc_counts)]), n_trials, length(rdmc_counts), byrow = TRUE)
  out <- rdmc_respond(drift, trial_design, gap = pars$gap, sp = pars$sp, ndt = pars$ndt)
  stats::setNames(out, c(model$resp_vars$rt, model$resp_vars$response))
}

# the calibration's data sets: one prior draw under the fit's names (every
# parameter on the log link) and the design data; the responses are drawn again
# from the subject values of that draw. sp has no subject values
rdmc_sbc_generator <- function(draws, data) {
  subject <- function(par) {
    unname(draws[[sprintf("b_%s_Intercept", par)]] +
      draws[sprintf("r_id__%s[%s,Intercept]", par, as.character(data$id))])
  }
  data[c("rt", "label")] <- rdmc_respond(
    exp(vapply(names(rdmc_counts), subject, numeric(nrow(data)))), data,
    gap = exp(subject("gap")), sp = exp(draws[["b_sp_Intercept"]]), ndt = exp(subject("ndt"))
  )
  data
}

# One sp for everybody. At 300 trials the log of one person's sp has a standard
# error of 0.62, more than its prior SD of 0.5, because it trades off against
# gap, so person estimates would only return the prior. Over 20 people the
# standard error is 0.31 at 60 trials each and 0.14 at 300
rdmc_formula <- bmm::bmf(
  targeteasy ~ 1 + (1 | p | id), targethard ~ 1 + (1 | p | id),
  lure ~ 1 + (1 | p | id), npl ~ 1 + (1 | p | id),
  gap ~ 1 + (1 | p | id), ndt ~ 1 + (1 | p | id), sp ~ 1
)

bmmtools::validation_plan(
  # bmmtools reads the parameters from the model, and only bmm's internal check
  # adds the formula's categories to it and frees sp
  bmm:::check_model(
    bmm::rdm(rt = "rt", response = "label", version = "custom", accumulators = rdmc_counts),
    formula = rdmc_formula
  ),
  # each away from the centre of its default prior, so that the prior alone
  # does not recover it. Every drift rate has the prior normal(0.5, 0.5): the
  # target sits 1.8 (easy) and 1.2 (hard) prior SDs above its centre, the lures
  # 0.3 and npl 0.8 below. gap 0.7 is 1.2 below the centre of normal(0, 0.3),
  # ndt 0.3 s is 0.6 above that of normal(-1.5, 0.5), and sp 0.7 is 1.3 above
  # that of normal(-1, 0.5). The target wins 52 to 63 % of the easy and 39 to
  # 50 % of the hard trials
  pars = c(
    targeteasy = log(4), targethard = log(3), lure = log(1.4), npl = log(1.1),
    gap = log(0.7), ndt = log(0.3), sp = log(0.7)
  ),
  # below the mean 0.5 of the exponential(2) priors
  sds = c(
    targeteasy = 0.25, targethard = 0.25, lure = 0.25, npl = 0.25, gap = 0.2, ndt = 0.2
  ),
  # multiples of 4, the number of design cells
  grid = expand.grid(n_subjects = c(20L, 50L), n_trials = c(60L, 160L, 300L)),
  formula = rdmc_formula,
  trial_design = rdmc_design,
  generator = rdmc_generator,
  # as in the calibration, so that both stages sample alike
  sampler = list(control = list(adapt_delta = 0.95)),
  sbc = list(
    n_trials = 100L, generator = rdmc_sbc_generator, cores_per_fit = 4L,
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
