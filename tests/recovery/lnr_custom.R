# Recovery plan for lnr() in its version "custom": named response categories,
# each with its own meanlog and a number of accumulators that varies over the
# trials. The task is cued recall: the studied item, one similar lure, and one
# or three unrelated lures compete.
#
# The generator is the race written out. Every accumulator of a trial draws its
# own log finishing time from a normal distribution, the smallest wins, and the
# response time is ndt plus the winner's finishing time. bmm never draws the
# accumulators one by one: simulate_data() inverts the survivor of the minimum
# of a category's accumulators with one uniform, and the likelihood is the
# winner's log-normal density times the losers' survivors, each raised to its
# count. Neither is called here, so an error in how a count enters does not
# cancel.
#
# A within-person factor, easy and hard trials, acts on the meanlog of recall,
# the comparison the model is used for. It is coded in the accumulator counts:
# recall on easy and on hard trials are two categories, and each has one
# accumulator on its own trials and none on the others. Both meanlogs are then
# parameters of the model, which the recovery stage scores.

# the category names and the columns that hold their counts
lnrc_counts <- c(
  recalleasy = "n_easy", recallhard = "n_hard", similar = "n_similar", other = "n_other"
)

# the two conditions crossed with one or three unrelated lures
lnrc_design <- function(n_trials) {
  cell <- rep(1:4, length.out = n_trials)
  data.frame(
    n_easy = as.integer(cell %in% 1:2), n_hard = as.integer(cell %in% 3:4),
    n_similar = 1L, n_other = ifelse(cell %in% c(1L, 3L), 1L, 3L)
  )
}

# One trial per row of `meanlog` and `design`. `meanlog` has one column per
# category; sdlog and ndt have one value per trial or a single one
lnrc_respond <- function(meanlog, design, sdlog, ndt) {
  n <- nrow(meanlog)
  counts <- as.matrix(design[lnrc_counts])
  # one column per accumulator: its category and its place within it
  copies <- apply(counts, 2, max)
  category <- rep(seq_along(copies), copies)
  copy <- rep(sequence(copies), each = n)
  log_time <- matrix(stats::rnorm(length(copy), meanlog[, category], sdlog), n)
  # an accumulator beyond the trial's count never finishes
  log_time[counts[, category] < copy] <- Inf
  winner <- apply(log_time, 1, which.min)
  data.frame(
    rt = ndt + exp(log_time[cbind(seq_len(n), winner)]),
    label = names(lnrc_counts)[category[winner]]
  )
}

# one subject's trials, for the recovery grid; ndt and s arrive on their
# natural scale
lnrc_generator <- function(pars, n_trials, model, trial_design) {
  meanlog <- matrix(unlist(pars[names(lnrc_counts)]), n_trials, length(lnrc_counts), byrow = TRUE)
  out <- lnrc_respond(meanlog, trial_design, sdlog = pars$s, ndt = pars$ndt)
  stats::setNames(out, c(model$resp_vars$rt, model$resp_vars$response))
}

# the calibration's data sets: one prior draw under the fit's names (the
# meanlogs on the identity link, ndt and s on the log link) and the design
# data; the responses are drawn again from the subject values of that draw
lnrc_sbc_generator <- function(draws, data) {
  subject <- function(par) {
    unname(draws[[sprintf("b_%s_Intercept", par)]] +
      draws[sprintf("r_id__%s[%s,Intercept]", par, as.character(data$id))])
  }
  data[c("rt", "label")] <- lnrc_respond(
    vapply(names(lnrc_counts), subject, numeric(nrow(data))), data,
    sdlog = exp(subject("s")), ndt = exp(subject("ndt"))
  )
  data
}

bmmtools::validation_plan(
  # bmmtools reads the parameters from the model, and only bmm's internal check adds the formula's categories to it
  bmm:::check_model(
    bmm::lnr(rt = "rt", response = "label", version = "custom", accumulators = lnrc_counts),
    formula = bmm::bmf(recalleasy ~ 1, recallhard ~ 1, similar ~ 1, other ~ 1, ndt ~ 1, s ~ 1)
  ),
  # each away from the centre of its default prior, so that the prior alone
  # does not recover it. Every category has the prior normal(0, 0.5): the recall
  # meanlogs sit 1.6 (easy) and 0.8 (hard) prior SDs below its centre, the lures
  # 0.4 and 1.2 above. ndt 0.3 s is 0.6 above the centre of normal(-1.5, 0.5),
  # and the sdlog 0.6 is 1 below that of normal(0, 0.5). Recall wins 81 to 85 %
  # of the easy and 63 to 71 % of the hard trials
  pars = c(
    recalleasy = -0.8, recallhard = -0.4, similar = 0.2, other = 0.6,
    ndt = log(0.3), s = log(0.6)
  ),
  # below the mean 0.5 of the exponential(2) priors
  sds = c(
    recalleasy = 0.3, recallhard = 0.3, similar = 0.3, other = 0.3, ndt = 0.2, s = 0.15
  ),
  # multiples of 4, the number of design cells
  grid = expand.grid(n_subjects = c(20L, 50L), n_trials = c(60L, 160L, 300L)),
  trial_design = lnrc_design,
  generator = lnrc_generator,
  # at the default adapt_delta of 0.8 the small fit behind bmm's pp_check()
  # tests of lnr() had divergent transitions, at 0.95 none
  sampler = list(control = list(adapt_delta = 0.95)),
  sbc = list(
    n_trials = 100L, generator = lnrc_sbc_generator, cores_per_fit = 4L,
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
