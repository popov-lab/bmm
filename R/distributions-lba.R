############################################################################# !
# LBA Distribution Functions                                             ####
############################################################################# !

#' @title LBA Distribution
#' @name lba_dist
#' @keywords distribution
#' @inheritSection bmm_distributions Vector arguments
#'
#' @description Density, distribution function, quantile function, and random
#'   generation for the Linear Ballistic Accumulator (LBA) model with multiple
#'   drift rate distributions. `dlba()` is the joint density of the response
#'   time and the winning accumulator. `plba()` and `qlba()` describe the
#'   distribution of the race's first finishing time, regardless of which
#'   accumulator wins.
#'
#' @param rt Numeric vector of response times in seconds.
#' @param n Integer. Number of samples to generate.
#' @param response Integer vector indicating the winning accumulator
#'   (1, 2, ..., K). May contain `NA`; the corresponding density is `NA`.
#' @param drift Numeric vector of drift rate parameters, one per accumulator.
#'   The vector is one race, which every observation (or draw) shares; for a
#'   race per observation, pass a matrix or data frame with one row per
#'   observation and one column per accumulator.
#'   Interpretation depends on `distribution`: the mean before truncation at
#'   zero for `"normal"`, shape for `"gamma"` and `"frechet"`, meanlog for
#'   `"lognormal"`. The normal mean and the lognormal meanlog may take any real
#'   value, unlike the gamma and Frechet shapes, which must be positive. A
#'   negative normal mean belongs to an accumulator whose drift rates lie
#'   close to zero; see the section on negative mean drift rates in [lba()].
#' @param gap Numeric. Threshold gap (> 0). The distance between the maximum
#'   starting point and the decision threshold. The total threshold is computed
#'   as `b = gap + sp`, ensuring `b > sp` structurally.
#' @param sp Numeric. Maximum starting point (`sp > 0`). Starting evidence is
#'   uniformly distributed on `[0, sp]`.
#' @param ndt Numeric. Non-decision time in seconds (>= 0).
#' @param s Numeric. Scale parameter (> 0, default = 1). Interpretation depends
#'   on `distribution`: drift SD for `"normal"`, rate for `"gamma"`, scale for
#'   `"frechet"`, sdlog for `"lognormal"`. Typically fixed to 1; see the
#'   section on identifiability in [lba()].
#' @param distribution Character. The drift rate distribution. One of
#'   `"normal"` (default), `"gamma"`, `"frechet"`, or `"lognormal"`.
#' @param log Logical. If `TRUE`, return log-densities. Default `FALSE`.
#' @param q Numeric vector of quantiles (response times).
#' @param p Numeric vector of probabilities.
#' @param lower.tail Logical. If `TRUE` (default), probabilities are
#'   `P(RT <= q)`.
#' @param log.p Logical. If `TRUE`, probabilities are on the log scale.
#'
#' @return
#'   - `dlba()` returns a numeric vector of (log-)densities.
#'   - `rlba()` returns a data.frame with columns `rt` and `response`.
#'   - `plba()` returns a numeric vector of (log-)probabilities.
#'   - `qlba()` returns a numeric vector of quantiles (response times).
#'
#'   `plba()` and `qlba()` recycle `q` or `p`, the parameters and the rows of
#'   `drift` as `dlba()` does.
#'
#' @references Brown, S. D., & Heathcote, A. (2008). The simplest complete
#'   model of choice response time: Linear ballistic accumulation. *Cognitive
#'   Psychology*, 57(3), 153-178.
#'
#' @examples
#' dat <- rlba(n = 1000, drift = c(3, 1.5), gap = 0.5, sp = 0.3, ndt = 0.3)
#' head(dat)
#' dlba(dat$rt[1:5], dat$response[1:5], drift = c(3, 1.5),
#'      gap = 0.5, sp = 0.3, ndt = 0.3)
#'
#' @export
dlba <- function(rt, response, drift, gap, sp, ndt, s = 1,
                 distribution = c("normal", "gamma", "frechet", "lognormal"),
                 log = FALSE) {
  distribution <- match.arg(distribution)
  .check_lba_args(drift, gap, sp, ndt, s, distribution)
  args <- .recycle_lba_args(drift, gap, sp, ndt, s, obs = list(rt = rt, response = response))
  stopif(
    !is.null(rt) && !is.numeric(rt) || !is.null(response) && !is.numeric(response),
    "rt and response must be numeric vectors."
  )
  stopif(
    !all(response[!is.na(response)] %in% seq_len(ncol(args$drift))),
    "response must index the accumulators, i.e. take values in 1:{ncol(args$drift)}."
  )
  if (args$n == 0L) return(numeric(0))
  .dlba(args$rt, args$response, args$drift, args$gap + args$sp, args$sp, args$ndt, args$s, distribution, log)
}

#' @rdname lba_dist
#' @export
rlba <- function(n, drift, gap, sp, ndt, s = 1,
                 distribution = c("normal", "gamma", "frechet", "lognormal")) {
  distribution <- match.arg(distribution)
  .check_lba_args(drift, gap, sp, ndt, s, distribution)
  n <- .n_draws(n)
  args <- .recycle_lba_args(drift, gap, sp, ndt, s, n = n)
  .rlba(n, args$drift, args$gap + args$sp, args$sp, args$ndt, args$s, distribution)
}

#' @rdname lba_dist
#' @export
plba <- function(q, drift, gap, sp, ndt, s = 1,
                 distribution = c("normal", "gamma", "frechet", "lognormal"),
                 lower.tail = TRUE, log.p = FALSE) {
  distribution <- match.arg(distribution)
  .check_lba_args(drift, gap, sp, ndt, s, distribution)
  args <- .recycle_lba_args(drift, gap, sp, ndt, s, obs = list(q = q))
  if (args$n == 0L) return(numeric(0))
  t <- args$q - args$ndt
  # the gamma and Frechet kernels error on t <= 0; those probabilities are 0 below
  t_kernel <- t
  t_kernel[!is.na(t) & t <= 0] <- NA_real_
  log_surv <- Reduce(`+`, lapply(seq_len(ncol(args$drift)), function(j) {
    .lba_lsurv_single(t_kernel, args$drift[, j], args$gap + args$sp, args$sp, args$s, distribution)
  }))
  p_total <- -expm1(log_surv)
  p_total[!is.na(t) & t <= 0] <- 0

  if (!lower.tail) p_total <- 1 - p_total
  if (log.p) p_total <- log(p_total)
  p_total
}

#' @rdname lba_dist
#' @export
qlba <- function(p, drift, gap, sp, ndt, s = 1,
                 distribution = c("normal", "gamma", "frechet", "lognormal"),
                 lower.tail = TRUE, log.p = FALSE) {
  distribution <- match.arg(distribution)
  .check_lba_args(drift, gap, sp, ndt, s, distribution)
  args <- .recycle_lba_args(drift, gap, sp, ndt, s, obs = list(p = p))

  p <- args$p
  if (log.p) p <- exp(p)
  if (!lower.tail) p <- 1 - p

  vapply(seq_len(args$n), function(i) {
    ndt <- args$ndt[i]
    if (is.na(p[i]) || is.na(ndt)) return(NA_real_)
    # a Frechet p(ndt + 1e-6) is already above 0, so the root search would extend
    # into the flat region below ndt and stop anywhere in it
    if (p[i] <= 0) return(ndt)
    # the search would stop where plba() rounds to 1
    if (p[i] == 1) return(Inf)
    stats::uniroot(
      function(q) {
        plba(q, drift = args$drift[i, ], gap = args$gap[i], sp = args$sp[i], ndt = ndt, s = args$s[i],
             distribution = distribution) - p[i]
      },
      interval = c(ndt + 1e-6, ndt + 20),
      extendInt = "upX",
      tol = 1e-8
    )$root
  }, numeric(1))
}


.dlba <- function(rt, response, drift, b, A, ndt, s, distribution, log) {
  t <- rt - ndt
  # the gamma and Frechet kernels error on t <= 0, so those times never reach them
  masked <- (!is.na(t) & t <= 0) | is.na(response)
  t_kernel <- t
  t_kernel[masked] <- NA_real_
  out <- .lba_lpdf_single(t_kernel, drift[cbind(seq_along(t), response)], b, A, s, distribution)
  out[is.na(response)] <- NA_real_
  for (j in seq_len(ncol(drift))) {
    i <- which(response != j)
    out[i] <- out[i] + .lba_lsurv_single(t_kernel[i], drift[i, j], b[i], A[i], s[i], distribution)
  }
  out[!is.na(t) & t <= 0] <- -Inf
  if (log) out else exp(out)
}

# Trial-to-trial drift rates of one accumulator, shared by rlba(), pp_check()
# and posterior_predict(). The normal drift is truncated at zero by inverting
# its upper tail: a redraw until positive does not end for a mean far below zero
.rlba_drift <- function(distribution, mean, s) {
  d <- switch(distribution,
    normal = mean + s * stats::qnorm(
      log(stats::runif(length(mean))) +
        stats::pnorm(0, mean, s, lower.tail = FALSE, log.p = TRUE),
      lower.tail = FALSE, log.p = TRUE
    ),
    gamma = stats::rgamma(length(mean), shape = mean, rate = s),
    frechet = .rfrechet(length(mean), shape = mean, scale = s),
    lognormal = stats::rlnorm(length(mean), meanlog = mean, sdlog = s)
  )
  # a drift that rounds to zero never finishes and leaves a race without a
  # winner: a normal mean some 1e6 SDs below zero, a gamma shape below 0.01
  d <- pmax(d, .Machine$double.xmin)
  if (is.matrix(mean)) dim(d) <- dim(mean)
  d
}

.rlba <- function(n, drift, b, A, ndt, s, distribution) {
  K <- ncol(drift)

  ft <- matrix(NA_real_, nrow = n, ncol = K)
  for (j in seq_len(K)) {
    start <- stats::runif(n, min = 0, max = A)
    d <- .rlba_drift(distribution, drift[, j], s)
    ft[, j] <- (b - start) / d
  }

  data.frame(
    rt = matrixStats::rowMins(ft) + ndt,
    response = max.col(-ft, ties.method = "first")
  )
}


############################################################################# !
# Single-accumulator kernels, in log space                                ####
############################################################################# !
# Twins of inst/stan_chunks/lba_*_functions.stan. One accumulator with
# threshold b, start point k ~ U(0, A) and drift d finishes at (b - k) / d, so
# at decision time t the drifts that finish exactly then are u = (b - k) / t
# in (lo, hi) = ((b - A) / t, b / t). The density is M / A with
# M = int_{lo}^{hi} u f(u) du, and the survivor is (u_num - t M) / A with
# u_num = b F(hi) - (b - A) F(lo) = A F(lo) + b (F(hi) - F(lo)), the second
# form being a sum of positive terms and the one used on both sides.
#
# The differences of CDFs are taken from the tail where both terms are small,
# and where an interval is too narrow for a difference to carry digits the
# integral is replaced by the midpoint rule with its second-order term. No
# Stan branch evaluates an expression that can return -Inf with an infinite
# partial: Stan keeps the adjoint of a discarded branch, so log_diff_exp(x, x)
# or log(0) poison the gradient of the whole trial even when the value is not
# used. cogmod 0.3.2 (Makowski) exposed the Phi saturation and the -690 floor
# of the previous normal-drift kernel; the layouts were derived independently.
#
# The floor log(1e-300) is a last resort for a numerator that has rounded to
# zero or below. On the verification grid (t - ndt down to 1 ms, |z| to 40, A
# from 1e-8 to 2, gap from 1e-3 to 1.5) no branch reaches it; it is left for
# parameter values beyond that range (v / s below -37, or a decision time so
# long that the truncated survivor falls under 1e-300).
#
# Every kernel takes equal-length vectors (one call per observation over all
# posterior draws, the brms log_lik contract), selects its branches by mask,
# returns NA for an undefined decision time and floors a numerator that has
# rounded to zero at log(1e-300) as the Stan side does.

.lba_lpdf_single <- function(t, v, b, A, s, distribution) {
  args <- recycle_args(t = t, v = v, b = b, A = A, s = s)
  kernel <- switch(distribution,
    normal = .lba_normal_lpdf,
    gamma = .lba_gamma_lpdf,
    frechet = .lba_frechet_lpdf,
    lognormal = .lba_lognormal_lpdf
  )
  do.call(kernel, unname(args))
}

.lba_lsurv_single <- function(t, v, b, A, s, distribution) {
  args <- recycle_args(t = t, v = v, b = b, A = A, s = s)
  kernel <- switch(distribution,
    normal = .lba_normal_lsurv,
    gamma = .lba_gamma_lsurv,
    frechet = .lba_frechet_lsurv,
    lognormal = .lba_lognormal_lsurv
  )
  pmin(do.call(kernel, unname(args)), 0)
}

.dlba_single <- function(t, v, b, A, s, distribution, log = FALSE) {
  lp <- .lba_lpdf_single(t, v, b, A, s, distribution)
  if (log) lp else exp(lp)
}

.plba_single <- function(t, v, b, A, s, distribution) {
  pmax(-expm1(.lba_lsurv_single(t, v, b, A, s, distribution)), 0)
}

.lba_log_floor <- log(1e-300)

# int_{z_lo}^{z_hi} phi(z) dz for a narrow interval: midpoint rule with its
# second-order term (relative error O((dz max(|z|, 1))^4 / 1920))
.lba_log_phi_int_narrow <- function(z_lo, z_hi) {
  dz <- z_hi - z_lo
  z_m <- 0.5 * (z_lo + z_hi)
  log(dz) + stats::dnorm(z_m, log = TRUE) + log1p(dz^2 / 24 * (z_m^2 - 1))
}


# --- normal drift, truncated at zero -----------------------------------------

# Normal drift d ~ N(v, s^2) conditional on d > 0 (the posdrift convention of
# rtdists). In z-units, z = (u - v) / s, with delta = z_hi - z_lo = A / (t s):
#   M = int_{z_lo}^{z_hi} (v + s z) phi(z) dz = v [Phi(z_hi) - Phi(z_lo)] + s [phi(z_lo) - phi(z_hi)]
#   S - q = (1/delta) int_{z_lo}^{z_hi} [Phi(z) - Phi(-v/s)] dz,  q = Phi(-v/s)
# and the truncated density and survivor are M / (A Phi(v/s)) and
# (S - q) / Phi(v/s). Both Phi differences vanish with delta and both phi
# differences vanish with delta (z_lo + z_hi); the sum for M can also be a
# difference of two terms of the same size (v < 0, or v > 0 with the interval
# left of v). .lba_normal_log_M() therefore assembles every piece in log space
# from a signed term, or by the midpoint rule below delta = 1e-4, where the
# direct form has lost four digits and the expansion has ~1e-12 left; the
# density uses it where the forms below do not apply. In the midpoint branch
# u_m = v + s z_m is the midpoint of (lo, hi), written without the
# cancellation of v + s z_m. phi(near) - phi(far) = phi(near) (1 - exp(-x));
# the term is exactly zero when z_lo = -z_hi. With v < 0, z_lo > 0, so the
# phi term is positive and the larger one.
#
# The Stan twins (inst/stan_chunks/lba_normal_functions.stan and
# lba_shared_functions.stan) follow the same derivation and differ where the
# gradient asks for it:
# - No branch returns -Inf with an infinite partial, because Stan keeps the
#   adjoint of a branch whose value is discarded: a numerator that has rounded
#   to zero is floored at log(1e-300), and x = 0 never reaches log1m_exp(),
#   whose partial there is +Inf.
# - log Phi(z) is spelled with erfc down to z = -37 for its exact derivative
#   (std_normal_lcdf's is approximate), with the upper tail through log1m so
#   that expm1() of the result keeps 1 - Phi(z) at full relative precision.
.lba_normal_log_M <- function(t, v, b, A, s) {
  z_lo <- ((b - A) / t - v) / s
  z_hi <- (b / t - v) / s
  delta <- A / (t * s)
  out <- rep(NA_real_, length(t))
  ok <- !is.na(t)

  i <- ok & delta < 1e-4
  if (any(i)) {
    z_m <- 0.5 * (z_lo[i] + z_hi[i])
    u_m <- (b[i] - 0.5 * A[i]) / t[i]
    bracket <- u_m + delta[i]^2 / 24 * (u_m * (z_m^2 - 1) - 2 * s[i] * z_m)
    out[i] <- ifelse(bracket > 0,
                     log(delta[i]) + stats::dnorm(z_m, log = TRUE) + log(pmax(bracket, 1e-300)),
                     .lba_log_floor)
  }

  i <- ok & delta >= 1e-4
  if (any(i)) {
    zl <- z_lo[i]
    zh <- z_hi[i]
    vv <- v[i]
    sum_z <- zl + zh
    x <- 0.5 * delta[i] * abs(sum_z)
    log_dPhi <- log_Phi_diff(zl, zh)
    log_dphi <- ifelse(x > 0,
                       log(s[i]) + stats::dnorm(ifelse(sum_z >= 0, zl, zh), log = TRUE) + log1m_exp(-x),
                       -Inf)
    l1 <- log(abs(vv)) + log_dPhi
    out[i] <- ifelse(vv > 0,
      ifelse(sum_z >= 0, log_sum_exp(l1, log_dphi), log_diff_exp_floored(l1, log_dphi, .lba_log_floor)),
      ifelse(vv < 0, log_diff_exp_floored(log_dphi, l1, .lba_log_floor), log_dphi)
    )
  }
  out
}

# The density takes M from one of three forms (twins of lba_normal_M_lin,
# lba_normal_log_M_series and lba_normal_single_lpdf; the Stan lines carry no
# derivation):
#
# * Linear path. With u_lo = (b - A) / t >= 0,
#     M = int_{z_lo}^{z_hi} (u_lo + s (z - z_lo)) phi(z) dz = u_lo dPhi + s (dphi - z_lo dPhi),
#   two non-negative terms, so no signed terms cancel. dPhi comes from the
#   tail away from 1, dphi = phi(z_lo) - phi(z_hi) through expm1 from the
#   nearer end over the same rounded interval. Its rounding error grows as the
#   interval narrows against its distance from zero, 1.5 to
#   2 eps (|z| + 1)^2 / delta^2 with |z| the distance of (z_lo, z_hi) from 0,
#   so the series takes over where |z| + 1 > 2000 delta: at C = 2000 that
#   envelope is 1.3e-9 to 1.8e-9, a factor 7 inside a 1e-8 tolerance. Where
#   the series does not converge fast enough (r >= 0.3, below) the linear
#   path runs beyond that line all the same, with a margin of 1.7 to 1e-8. A
#   simulation of the rule on 656,039 points with |z_m| <= 37 found none
#   worse than the log-space form by more than 1e-8 (bmm#349, December 2026).
# * Series. With u_m = (b - A / 2) / t, h = delta / 2 and the Hermite
#   expansion of phi(z_m + y),
#     M = delta phi(z_m) [u_m sum_k He_2k(z_m) h^2k / (2k + 1)!
#                         - s h^2 sum_k He_2k+1(z_m) h^2k / ((2k + 3) (2k + 1)!)],
#   whose first two terms are the midpoint rule of .lba_normal_log_M(). The
#   series returns log(M / delta); log(delta) - log(A) = -log(t s). With
#   r = delta (|z_m| + 3) and |He_n(z)| <= (|z| + 3)^n for n <= 23, five
#   terms per sum leave at most (r / 2)^10 / 11! = 1.4e-16 relative for
#   r < 0.3, and three terms leave (r / 2)^6 / 7! = 8.1e-19 for r < 8e-3. A
#   two-term tier would need r < 2e-4, which cannot occur: the series is
#   called only for delta >= 1e-4, so r >= 3e-4.
# * Log space. .lba_normal_log_M() above, used where delta < 1e-4 (its
#   midpoint branch; there the values are those of the kernel before the
#   series, which costs more where every start-point range is that small) and
#   where the linear M falls to 1e-280, some 28 orders above the smallest
#   normal double, before its erfc and phi terms reach the subnormal range
#   and lose relative precision.
#
# Branch rule: delta < 1e-4 goes to log space; below delta = 2 / 4001,
# w = 2000 delta - 1 is negative and the interval (width delta) is narrower
# than 2 |w|, so every density with r < 0.3 takes the series without the test
# on z_lo and z_hi; up to delta = 0.1 the series is taken where
# z_lo > w or z_hi < -w and r < 0.3 (r >= 3 delta, so the series cannot apply
# from 0.1 on); everything else takes the linear path, then log space.

.lba_normal_M_lin <- function(z_lo, z_hi, u_lo, s) {
  sum_z <- z_lo + z_hi
  dz <- z_hi - z_lo
  upper <- sum_z >= 0
  dPhi <- ifelse(upper,
                 stats::pnorm(z_lo, lower.tail = FALSE) - stats::pnorm(z_hi, lower.tail = FALSE),
                 stats::pnorm(z_hi) - stats::pnorm(z_lo))
  dphi <- ifelse(upper,
                 -stats::dnorm(z_lo) * expm1(-0.5 * dz * sum_z),
                 stats::dnorm(z_hi) * expm1(0.5 * dz * sum_z))
  u_lo * dPhi + s * (dphi - z_lo * dPhi)
}

.lba_normal_log_M_series <- function(z_m, h, u_m, s, r) {
  h2 <- h^2
  he <- list(z_m, z_m^2 - 1)
  for (n in 3:9) he[[n]] <- z_m * he[[n - 1]] - (n - 1) * he[[n - 2]]
  bracket <- ifelse(
    r < 8e-3,
    u_m * (1 + h2 * (he[[2]] / 6 + h2 * he[[4]] / 120)) -
      s * h2 * (he[[1]] / 3 + h2 * (he[[3]] / 30 + h2 * he[[5]] / 840)),
    u_m * (1 + h2 * (he[[2]] / 6 + h2 * (he[[4]] / 120 + h2 * (he[[6]] / 5040 + h2 * he[[8]] / 362880)))) -
      s * h2 * (he[[1]] / 3 +
                  h2 * (he[[3]] / 30 + h2 * (he[[5]] / 840 + h2 * (he[[7]] / 45360 + h2 * he[[9]] / 3991680))))
  )
  ifelse(bracket > 0, stats::dnorm(z_m, log = TRUE) + log(pmax(bracket, 1e-300)), .lba_log_floor)
}

.lba_normal_lpdf <- function(t, v, b, A, s) {
  delta <- A / (t * s)
  log_trunc <- stats::pnorm(v / s, log.p = TRUE)
  u_lo <- (b - A) / t
  z_lo <- (u_lo - v) / s
  z_hi <- (b / t - v) / s
  u_m <- (b - 0.5 * A) / t
  z_m <- (u_m - v) / s
  r <- delta * (abs(z_m) + 3)
  w <- 2000 * delta - 1
  ok <- !is.na(t)
  out <- rep(NA_real_, length(t))

  i <- which(ok & delta >= 1e-4 & r < 0.3 & (delta < 2 / 4001 | (delta < 0.1 & (z_lo > w | z_hi < -w))))
  out[i] <- .lba_normal_log_M_series(z_m[i], 0.5 * delta[i], u_m[i], s[i], r[i]) -
    log(t[i] * s[i]) - log_trunc[i]

  i <- which(ok & delta >= 1e-4 & is.na(out))
  M <- .lba_normal_M_lin(z_lo[i], z_hi[i], u_lo[i], s[i])
  keep <- which(M > 1e-280)
  out[i[keep]] <- log(M[keep]) - log(A[i[keep]]) - log_trunc[i[keep]]

  i <- which(ok & is.na(out))
  out[i] <- .lba_normal_log_M(t[i], v[i], b[i], A[i], s[i]) - log(A[i]) - log_trunc[i]
  out
}

# S - q is formed in probability space from the exact-gradient Phi(): from the
# lower tails through g(z) = z Phi(z) + phi(z) when v >= 0 (q < 1/2 is the
# small term), from the upper tails through h(z) = z Phi(-z) - phi(z) when
# v < 0 (1 - q and F are the small terms). The remaining cancellation is
# intrinsic to the closed form and bounded by (S - q) / S, which stays above
# 1e-5 for any decision time under 30 s with gap >= 1e-3.
.lba_normal_lsurv <- function(t, v, b, A, s) {
  z_lo <- ((b - A) / t - v) / s
  z_hi <- (b / t - v) / s
  delta <- A / (t * s)
  log_denom <- stats::pnorm(v / s, log.p = TRUE)
  g <- function(z) z * stats::pnorm(z) + stats::dnorm(z)
  h <- function(z) z * stats::pnorm(-z) - stats::dnorm(z)
  num <- rep(NA_real_, length(t))
  ok <- !is.na(t)

  i <- ok & delta < 1e-4
  if (any(i)) {
    z_m <- 0.5 * (z_lo[i] + z_hi[i])
    corr <- delta[i]^2 / 24 * z_m * stats::dnorm(z_m)
    num[i] <- ifelse(v[i] >= 0,
                     stats::pnorm(z_m) + expm1(log_denom[i]),
                     exp(log_denom[i]) - stats::pnorm(-z_m)) - corr
  }
  i <- ok & delta >= 1e-4 & v >= 0
  if (any(i)) {
    num[i] <- (g(z_hi[i]) - g(z_lo[i])) / delta[i] + expm1(log_denom[i])
  }
  i <- ok & delta >= 1e-4 & v < 0
  if (any(i)) {
    num[i] <- exp(log_denom[i]) - (h(z_hi[i]) - h(z_lo[i])) / delta[i]
  }
  log(pmax(num, 1e-300)) - log_denom
}


# --- gamma drift -------------------------------------------------------------

# Gamma drift d ~ Gamma(shape v, rate s). M = (v / s) [F(hi; v + 1) - F(lo; v + 1)].
#
# Two facts about Stan Math's gamma CDFs bind the Stan twin (stan-dev/math
# #3408, measured on 5.3.0 and 5.4.0): gamma_lcdf rounds to 0 once log Q < -37,
# so a difference of two lcdf values is -Inf for every fast response with
# b / t >= 10, and its shape partial is off by 2.5e-3 at shape 5, by 0.1 to
# 50 % for shape >= 10 in the lower tail, NaN once P saturates (shape >= 12,
# s b / t above ~1e3) and an exception above 5e4. gamma_lccdf is finite far
# beyond exp underflow. So the difference is taken from the upper tail
# (lccdf pair) beyond the mean, from the lower tail (lcdf pair) below it, and
# where the interval is narrow the midpoint rule through gamma_lpdf (exact
# partials) replaces both; the midpoint test uses the rule's expansion
# parameter, du |d log f / du| at the midpoint. The shape is v + 1 with v an
# autodiff parameter, and s b / t grows without bound as ndt approaches the
# fastest response: the gamma drift is the least robust of the four there.
.lba_gamma_log_dF <- function(lo, hi, alpha, beta) {
  du <- hi - lo
  u_m <- 0.5 * (lo + hi)
  out <- rep(NA_real_, length(lo))
  ok <- !is.na(lo)

  i <- ok & du * (abs(alpha - 1) / u_m + beta) < 1e-3
  if (any(i)) {
    r <- (alpha[i] - 1) / u_m[i] - beta[i]
    out[i] <- log(du[i]) + stats::dgamma(u_m[i], shape = alpha[i], rate = beta[i], log = TRUE) +
      log1p(du[i]^2 / 24 * (r^2 - (alpha[i] - 1) / u_m[i]^2))
  }
  i <- ok & is.na(out) & lo * beta > alpha
  if (any(i)) {
    out[i] <- log_diff_exp(
      stats::pgamma(lo[i], shape = alpha[i], rate = beta[i], lower.tail = FALSE, log.p = TRUE),
      stats::pgamma(hi[i], shape = alpha[i], rate = beta[i], lower.tail = FALSE, log.p = TRUE)
    )
  }
  i <- ok & is.na(out)
  if (any(i)) {
    out[i] <- log_diff_exp(
      stats::pgamma(hi[i], shape = alpha[i], rate = beta[i], log.p = TRUE),
      stats::pgamma(lo[i], shape = alpha[i], rate = beta[i], log.p = TRUE)
    )
  }
  out
}

.lba_gamma_lpdf <- function(t, v, b, A, s) {
  log(v) - log(s) + .lba_gamma_log_dF((b - A) / t, b / t, v + 1, s) - log(A)
}

# u_num - t M = t int_{lo}^{hi} F(u) du > 0; the difference loses digits only
# where the survivor itself is negligible
.lba_gamma_lsurv <- function(t, v, b, A, s) {
  lo <- (b - A) / t
  hi <- b / t
  log_tM <- log(t) + log(v) - log(s) + .lba_gamma_log_dF(lo, hi, v + 1, s)
  log_u <- log_sum_exp(
    log(A) + stats::pgamma(lo, shape = v, rate = s, log.p = TRUE),
    log(b) + .lba_gamma_log_dF(lo, hi, v, s)
  )
  log_diff_exp_floored(log_u, log_tM, .lba_log_floor) - log(A)
}


# --- lognormal drift ---------------------------------------------------------

# Lognormal drift d ~ LN(v, s), so z = (log u - v) / s and F(u) = Phi(z). The
# width of the interval in z-units is dz = log(b / (b - A)) / s, taken from
# log1m(A / b) rather than as a difference of two logs so that a tiny A keeps
# its digits. M = exp(v + s^2 / 2) [Phi(z_hi - s) - Phi(z_lo - s)].
.lba_lognormal_log_dPhi <- function(z_lo, z_hi, dz) {
  narrow <- !is.na(dz) & dz < 1e-4
  out <- log_Phi_diff(z_lo, z_hi)
  out[narrow] <- .lba_log_phi_int_narrow(z_lo[narrow], z_hi[narrow])
  out
}

.lba_lognormal_lpdf <- function(t, v, b, A, s) {
  z_hi <- (log(b / t) - v) / s
  dz <- -log1p(-A / b) / s
  v + 0.5 * s^2 + .lba_lognormal_log_dPhi(z_hi - dz - s, z_hi - s, dz) - log(A)
}

.lba_lognormal_lsurv <- function(t, v, b, A, s) {
  z_hi <- (log(b / t) - v) / s
  dz <- -log1p(-A / b) / s
  z_lo <- z_hi - dz
  log_tM <- log(t) + v + 0.5 * s^2 + .lba_lognormal_log_dPhi(z_lo - s, z_hi - s, dz)
  log_u <- log_sum_exp(
    log(A) + stats::pnorm(z_lo, log.p = TRUE),
    log(b) + .lba_lognormal_log_dPhi(z_lo, z_hi, dz)
  )
  log_diff_exp_floored(log_u, log_tM, .lba_log_floor) - log(A)
}


# --- Frechet drift -----------------------------------------------------------

.rfrechet <- function(n, shape, scale) {
  scale * (-log(stats::runif(n)))^(-1 / shape)
}

.lba_frechet_log_F <- function(x, shape, scale) {
  -(x / scale)^(-shape)
}

# Frechet drift d ~ Frechet(shape v, scale s), log F(u) = -(u / s)^-v. The
# survivor is spelled through this closed form and log1m_exp, from the upper
# tail once F(lo) > 1/2, never through Stan's frechet_lccdf, whose
# log1m(exp(.)) form is -Inf with an infinite partial once (s / u)^v < 5e-17
# (u / s = 113 at shape 8).
.lba_frechet_log_dF <- function(lo, hi, shape, scale) {
  lF_lo <- .lba_frechet_log_F(lo, shape, scale)
  lF_hi <- .lba_frechet_log_F(hi, shape, scale)
  upper <- !is.na(lF_lo) & lF_lo > -log(2)
  out <- log_diff_exp(lF_hi, lF_lo)
  out[upper] <- log_diff_exp(log1m_exp(lF_lo[upper]), log1m_exp(lF_hi[upper]))
  out
}

# The truncated first moment of a Frechet drift has no closed form: each
# element is integrated adaptively over the part of (lo, hi) where the
# integrand u f(u) is within exp(-80) of its peak (at u = scale, or the nearer
# end point), scaled by that peak. Without the window a fast or slow response
# concentrates the integrand in a sliver that integrate() cannot see. This is
# the independent reference for the 16-point rule of the Stan chunk.
#
# The Stan chunk integrates M by 16-point Gauss-Legendre in log space.
# Measured against this adaptive quadrature: within 1e-6 nats for
# A / gap <= 6, 6e-5 at A / gap = 10, 8.7e-3 at 40, 0.84 nats at gap = 1e-3
# with A = 2; the default priors put A / gap near 0.6. The survivor inherits
# that error multiplied by (u / s)^-2v, so for slow responses (b / t well
# below s) it is off by whole nats where its value is already below -100.
.lba_frechet_log_M <- function(t, shape, b, A, scale) {
  log_integrand <- function(u, shape, scale) {
    log(shape) - shape * log(u / scale) - (u / scale)^(-shape)
  }
  window_edge <- function(from, to, shape, scale, floor) {
    if (log_integrand(from, shape, scale) >= floor) return(from)
    stats::uniroot(function(u) log_integrand(u, shape, scale) - floor, c(from, to), tol = 1e-12)$root
  }
  out <- rep(NA_real_, length(t))
  ok <- !is.na(t)
  if (!any(ok)) return(out)
  out[ok] <- mapply(function(lo, hi, shape, scale) {
    peak <- min(max(scale, lo), hi)
    m <- log_integrand(peak, shape, scale)
    lo <- window_edge(lo, peak, shape, scale, m - 80)
    hi <- window_edge(hi, peak, shape, scale, m - 80)
    m + log(stats::integrate(
      function(u) exp(log_integrand(u, shape, scale) - m),
      lower = lo, upper = hi
    )$value)
  }, (b[ok] - A[ok]) / t[ok], b[ok] / t[ok], shape[ok], scale[ok])
  out
}

.lba_frechet_lpdf <- function(t, v, b, A, s) {
  .lba_frechet_log_M(t, v, b, A, s) - log(A)
}

.lba_frechet_lsurv <- function(t, v, b, A, s) {
  lo <- (b - A) / t
  hi <- b / t
  log_tM <- log(t) + .lba_frechet_log_M(t, v, b, A, s)
  log_u <- log_sum_exp(
    log(A) + .lba_frechet_log_F(lo, v, s),
    log(b) + .lba_frechet_log_dF(lo, hi, v, s)
  )
  log_diff_exp_floored(log_u, log_tM, .lba_log_floor) - log(A)
}


.check_lba_args <- function(drift, gap, sp, ndt, s, distribution) {
  stopif(any(gap <= 0, na.rm = TRUE), "gap (threshold gap) must be positive.")
  stopif(any(sp <= 0, na.rm = TRUE), "sp (maximum starting point) must be positive.")
  stopif(any(ndt < 0, na.rm = TRUE), "ndt (non-decision time) must be non-negative.")
  stopif(any(s <= 0, na.rm = TRUE), "s (scale parameter) must be positive.")
  # a matrix without rows is no observation, not a race without accumulators
  stopif(length(drift) == 0 && !is.matrix(drift), "drift must hold one value per accumulator.")
  # the normal drift is a mean and the lognormal a meanlog, both unrestricted;
  # the gamma and Frechet drifts are shape parameters
  if (distribution %in% c("gamma", "frechet")) {
    stopif(any(drift <= 0, na.rm = TRUE),
           "drift must be positive for distribution '{distribution}'.")
  }
}

# The arguments of an exported LBA function, one element per observation, and
# drift as a matrix with one race per row: a vector of drifts is one race that
# every observation shares. An NA in a parameter reaches the kernels as an
# undefined time, which they return as NA. Without n, the longest argument sets
# the number of observations (contract in ?bmm_distributions)
.recycle_lba_args <- function(drift, gap, sp, ndt, s, obs = list(), n = NULL) {
  drift <- if (is.data.frame(drift)) as.matrix(drift) else rbind(drift)
  args <- c(obs, list(gap = gap, sp = sp, ndt = ndt, s = s))
  n <- n %||% do.call(.obs_length, c(args, list(rows = list(drift))))
  args <- lapply(args, rep_len, length.out = n)
  args$drift <- unname(.recycle_obs(drift, n))
  args$ndt[is.na(args$gap + args$sp + args$s + rowSums(args$drift))] <- NA_real_
  args$n <- n
  args
}
