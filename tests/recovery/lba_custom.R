# Recovery plan for lba() in its version "custom": named response categories,
# each with its own drift rate and a number of accumulators that varies over
# the trials. The task is cued recall: the studied item, one similar lure, and
# one or three unrelated lures compete.
#
# The generator is the race written out. Every accumulator of a trial draws its
# own start point and its own drift rate, rises in a straight line, and the
# first at the threshold gives the response. The drift rates are drawn by
# rejection, bmm's own samplers invert the normal distribution function, and
# the likelihood is the winner's density times the losers' survivors, each
# raised to its count. Neither rlba() nor simulate_data() is called here, so an
# error in how a count enters does not cancel.
#
# A within-person factor, easy and hard trials, acts on the drift rate of
# recall, the comparison the model is used for. It is coded in the accumulator
# counts: recall on easy and on hard trials are two categories, and each has
# one accumulator on its own trials and none on the others. Both drift rates
# are then parameters of the model, which the recovery stage scores.

# the category names and the columns that hold their counts
lbac_counts <- c(
  recalleasy = "n_easy", recallhard = "n_hard", similar = "n_similar", other = "n_other"
)

# the two conditions crossed with one or three unrelated lures
lbac_design <- function(n_trials) {
  cell <- rep(1:4, length.out = n_trials)
  data.frame(
    n_easy = as.integer(cell %in% 1:2), n_hard = as.integer(cell %in% 3:4),
    n_similar = 1L, n_other = ifelse(cell %in% c(1L, 3L), 1L, 3L)
  )
}

# One drift rate per element of `mean`: normal with SD 1, the value at which
# lba() fixes `s`, given that it is positive. Above 0 a draw is repeated until
# it is positive. Below 0 that would take too long for the persons a prior draw
# can hold, so an exponential is proposed there and thinned to the normal tail
lbac_drift <- function(mean) {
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

# One trial per row of `drift` and `design`. `drift` has one column per
# category; gap, sp and ndt have one value per trial or a single one
lbac_respond <- function(drift, design, gap, sp, ndt) {
  n <- nrow(drift)
  counts <- as.matrix(design[lbac_counts])
  # one column per accumulator: its category and its place within it
  copies <- apply(counts, 2, max)
  category <- rep(seq_along(copies), copies)
  copy <- rep(sequence(copies), each = n)
  start <- sp * matrix(stats::runif(length(copy)), n)
  time <- (gap + sp - start) / matrix(lbac_drift(as.vector(drift[, category])), n)
  # an accumulator beyond the trial's count never finishes
  time[counts[, category] < copy] <- Inf
  winner <- apply(time, 1, which.min)
  data.frame(
    rt = ndt + time[cbind(seq_len(n), winner)],
    label = names(lbac_counts)[category[winner]]
  )
}

# one subject's trials, for the recovery grid; gap, sp and ndt arrive on their
# natural scale
lbac_generator <- function(pars, n_trials, model, trial_design) {
  drift <- matrix(unlist(pars[names(lbac_counts)]), n_trials, length(lbac_counts), byrow = TRUE)
  out <- lbac_respond(drift, trial_design, gap = pars$gap, sp = pars$sp, ndt = pars$ndt)
  stats::setNames(out, c(model$resp_vars$rt, model$resp_vars$response))
}

# the calibration's data sets: one prior draw under the fit's names (the drift
# rates on the identity link, gap, sp and ndt on the log link) and the design
# data; the responses are drawn again from the subject values of that draw
lbac_sbc_generator <- function(draws, data) {
  subject <- function(par) {
    unname(draws[[sprintf("b_%s_Intercept", par)]] +
      draws[sprintf("r_id__%s[%s,Intercept]", par, as.character(data$id))])
  }
  data[c("rt", "label")] <- lbac_respond(
    vapply(names(lbac_counts), subject, numeric(nrow(data))), data,
    gap = exp(subject("gap")), sp = exp(subject("sp")), ndt = exp(subject("ndt"))
  )
  data
}

bmmtools::validation_plan(
  # bmmtools reads the parameters from the model, and only bmm's internal check adds the formula's categories to it
  bmm:::check_model(
    bmm::lba(rt = "rt", response = "label", version = "custom", accumulators = lbac_counts),
    formula = bmm::bmf(recalleasy ~ 1, recallhard ~ 1, similar ~ 1, other ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  ),
  # Every category has the prior normal(3, 1), which ?lba calls possibly too
  # high for errors. The plan keeps it, because the recovery stage judges the
  # defaults: the lures sit 1.5 and 2 prior SDs below its centre, recall 0.5
  # above (easy) and 0.3 below (hard). gap 0.5 and sp 0.3 are 0.4 below the
  # centres of normal(-0.5, 0.5) and normal(-1, 0.5), and ndt 0.3 s is 0.6 above
  # that of normal(-1.5, 0.5). Recall wins 81 to 87 % of the easy and 62 to 71 %
  # of the hard trials
  pars = c(
    recalleasy = 3.5, recallhard = 2.7, similar = 1.5, other = 1,
    gap = log(0.5), sp = log(0.3), ndt = log(0.3)
  ),
  # below the prior means, 1 for the drift rates and 0.5 for the others
  sds = c(
    recalleasy = 0.5, recallhard = 0.5, similar = 0.3, other = 0.3,
    gap = 0.2, sp = 0.2, ndt = 0.2
  ),
  # multiples of 4, the number of design cells
  grid = expand.grid(n_subjects = c(20L, 50L), n_trials = c(60L, 160L, 300L)),
  trial_design = lbac_design,
  generator = lbac_generator,
  # as in the calibration: gap, sp and ndt can stand in for each other in part
  sampler = list(control = list(adapt_delta = 0.95)),
  sbc = list(
    n_trials = 100L, generator = lbac_sbc_generator, cores_per_fit = 4L,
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
