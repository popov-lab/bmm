# Recovery plan for sdt_ranking() with the gumbel_min default on one row per
# trial (ADR 0006). The generators run the observer forward and share no code
# with bmm: on each trial the target's evidence is d plus a smallest-extreme-value
# draw, each of the m - 1 lures' evidence is such a draw, the items are ranked
# from the largest evidence (rank 1 = most likely target), and the response is
# the target's rank. The draw is the inverse CDF of F(x) = 1 - exp(-exp(x)),
# x = log(-log(1 - u)) with u uniform. bmm computes the rank probabilities in
# closed form from gamma-function ratios, so an error in dsdt_ranking(),
# rsdt_ranking() or the Stan likelihood does not cancel.
sdt_ranking_m <- 4L

gumbel_min_draw <- function(n) {
  log(-log(1 - stats::runif(n)))
}

# the target's rank (1 to m); one d per trial
sdt_ranking_respond <- function(d, m = sdt_ranking_m) {
  n <- length(d)
  target <- d + gumbel_min_draw(n)
  lures <- matrix(gumbel_min_draw(n * (m - 1L)), nrow = n)
  1L + as.integer(rowSums(lures > target))
}

# one subject's trials; no design variable (each trial ranks one target among
# m - 1 lures, and m is constant)
sdt_ranking_generator <- function(pars, n_trials, model) {
  out <- data.frame(sdt_ranking_respond(rep(pars$d, n_trials), model$other_vars$m))
  names(out) <- model$resp_vars$response
  out
}

# the calibration's data sets: one prior draw under the fit's names, the
# ranks drawn again from the subject values of that draw
sdt_ranking_sbc_generator <- function(draws, data) {
  d <- draws[["b_d_Intercept"]] +
    unname(draws[sprintf("r_id__d[%s,Intercept]", as.character(data$id))])
  data$rank <- sdt_ranking_respond(d)
  data
}

# The prior-predictive row counts simulated subjects, not trials: on one row per
# trial every response sits at a bound of its own range, so per-trial floor and
# ceiling rates describe the row format rather than the prior. A (draw, subject)
# pair counts at the ceiling when the target is ranked first on every trial, and
# at the floor when the target is ranked last on every trial. The index is the
# share of trials with the target ranked first; it is below chance when it lies
# under its 2.5 % quantile for a subject at chance (1/m).
sdt_ranking_prior_summary <- function(yrep, data) {
  # the draws hold one 0/1 slice per rank; the target's rank on each trial
  rank <- Reduce(`+`, lapply(seq_len(dim(yrep)[3]), function(k) yrep[, , k] * k))
  last <- dim(yrep)[3]
  pairs <- do.call(rbind, lapply(split(seq_len(nrow(data)), data$id), function(rows) {
    first <- rowMeans(rank[, rows, drop = FALSE] == 1)
    data.frame(
      ceiling = first == 1,
      floor = rowMeans(rank[, rows, drop = FALSE] == last) == 1,
      index = first,
      below = first < stats::qbinom(0.025, length(rows), 1 / last) / length(rows)
    )
  }))
  data.frame(
    response = "per subject",
    statistic = c(
      "floor_rate", "ceiling_rate", "bound_rate_any",
      "index_q05", "index_q50", "index_q95", "below_chance_rate"
    ),
    value = c(
      mean(pairs$floor), mean(pairs$ceiling), mean(pairs$floor | pairs$ceiling),
      stats::quantile(pairs$index, c(0.05, 0.5, 0.95), names = FALSE),
      mean(pairs$below)
    )
  )
}

bmmtools::validation_plan(
  bmm::sdt_ranking(response = "rank", m = sdt_ranking_m, dist = "gumbel_min"),
  # d = 1.6 sits 0.6 prior SDs above the prior centre (1); m = 4 so that the
  # rank carries more than the correct / incorrect bit that m = 2 would
  pars = c(d = 1.6),
  # below the prior's mean SD (exponential(1) has mean 1)
  sds = c(d = 0.4),
  # bmmtools' default grid
  grid = expand.grid(n_subjects = c(20L, 50L), n_trials = c(30L, 100L, 300L)),
  generator = sdt_ranking_generator,
  sbc = list(
    generator = sdt_ranking_sbc_generator, cores_per_fit = 4L,
    sampler = list(chains = 4L, iter = 1000L, warmup = 500L, control = list(adapt_delta = 0.95))
  ),
  # floor and ceiling per simulated subject (see the summary above); bmmtools
  # knows no range for a trial row, and the reason is printed on the card
  prior_check = list(
    summary = sdt_ranking_prior_summary, range = c(NA, NA),
    range_reason = paste(
      "Rates per simulated subject (draw x subject), not per (trial, rank)",
      "cell: ceiling = target ranked first on every trial; floor = target",
      "ranked last on every trial. Reported beside them: quantiles of the",
      "share of trials at rank 1, and below_chance_rate (under its 2.5 %",
      "binomial quantile at 1/m)."
    )
  ),
  seed = 2026
)
