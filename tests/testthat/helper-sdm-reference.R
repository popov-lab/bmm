# log Z of an sdm() cell less its peak c*, from integrate(), independent of the rules in
# R/helpers-sdm.R and the Stan chunks (#558). The integrand is
# exp(c* expm1(log s(u))), the density over its peak with the subtraction
# done without cancellation, broken at multiples of the widths of the spike
# at u = 0. von Mises: where the activation falls to about 1, and the SD of
# exp(eta) near the peak (#615). Laplace, in v = kappa u: multiples of 1 / c*,
# over which exp(eta) falls by e near the top, and log c* plus a few units,
# past which the integrand over its floor is exp(exp(-(v - log c*))).
# A panel whose left end times its width is below 1e-20 of the running total
# is skipped: the integrand falls with u, and integrate() calls a long panel
# that underflows divergent
sdm_log_z_less_peak_integrate <- function(log_cstar, kappa, activation) {
  peak <- exp(log_cstar)
  cuts <- if (activation == "vonmises") {
    width <- sqrt(2 * max(log_cstar, 1) / kappa)
    sd_peak <- 1 / sqrt(peak * kappa)
    c(width * c(0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 16),
      sd_peak * c(0.5, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 64))
  } else {
    v0 <- max(log_cstar, 1)
    c(c(0.25, 0.5, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 64, 128) / peak,
      v0 * c(0.125, 0.25, 0.5), v0 + c(0, 1, 2, 4, 6, 10, 15, 20, 30, 40)) / kappa
  }
  breaks <- sort(unique(c(0, pmin(cuts, pi), pi)))
  log_s <- if (activation == "vonmises") {
    function(u) -2 * kappa * sin(u / 2)^2
  } else {
    function(u) -kappa * u
  }
  f <- function(u) exp(peak * expm1(log_s(u)))
  total <- 0
  for (i in seq_len(length(breaks) - 1)) {
    if (f(breaks[i]) * (breaks[i + 1] - breaks[i]) < 1e-20 * total) next
    total <- total + stats::integrate(f, breaks[i], breaks[i + 1],
      rel.tol = 1e-13, abs.tol = .Machine$double.xmin, subdivisions = 5000L
    )$value
  }
  log(2) + log(total)
}

# log Z itself, for densities written as c* s(x) - log Z at peaks small enough
# that the sum keeps its digits
sdm_log_z_integrate <- function(log_cstar, kappa, activation) {
  exp(log_cstar) + sdm_log_z_less_peak_integrate(log_cstar, kappa, activation)
}

# c*, the peak of the activation, written out per cell from the definitions
# in ?sdm rather than taken from bmm
sdm_cstar_by_hand <- function(c, kappa, activation, scaling) {
  integral_of_s <- if (activation == "vonmises") {
    sqrt(2 * pi / kappa)
  } else {
    2 * (1 - exp(-kappa * pi)) / kappa
  }
  s_opposite <- if (activation == "vonmises") exp(-2 * kappa) else exp(-kappa * pi)
  switch(scaling,
    density = c / integral_of_s,
    peak = c,
    range = c / (1 - s_opposite)
  )
}

# every non-default cell, and the default
sdm_cells <- expand.grid(
  activation = c("vonmises", "laplace"),
  scaling = c("density", "peak", "range"),
  stringsAsFactors = FALSE
)

# One participant far out on the ridge along which a growing c and a shrinking
# kappa leave the density nearly unchanged: kappa is exp(-29), and log c puts
# the peak c* near exp(30) in every cell. The log likelihood is of order 10
# there, while c* times the activation and log Z are both near 1e13 per
# response. The values are from mpmath at 60 digits: the exponential-integral
# form of Z for Laplace, and for von Mises a quadrature that agrees with the
# Bessel series at small peaks
sdm_ridge <- list(
  y = c(-pi, -2, -1, -0.3, -0.05, -0.01, 0, 0.004, 0.02, 0.1, 0.6, 2.5),
  log_kappa = -29,
  cells = data.frame(
    activation = rep(c("vonmises", "laplace"), each = 3),
    scaling = rep(c("density", "peak", "range"), 2),
    lc = c(45, 30, 1.7, 32, 30, 2),
    log_lik = c(
      -19.312441080922654, -21.803920329966622, -21.866622934732315,
      -25.461692431399967, -22.752321211823267, -20.921794100594972
    )
  )
)

# The same responses a millionth as far from the target, in the default cell
# at log c 30 and kappa 5 (log c* 29.89): c* kappa is large here, the density
# is a spike of width 1e-7, and cos(y - mu) - 1 keeps only a few digits. The
# value is from the same mpmath referee
sdm_near_target <- list(y = 1e-6 * sdm_ridge$y, lc = 30, kappa = 5, log_lik = -336.42367262853827)

# Discrete response options at a peak near exp(30) (#558): three designs on a
# wheel of 360 options. `lc` puts log c* within 0.02 of 30 in every cell
# (columns: von Mises density, peak and range, then Laplace) at each kappa,
# and a run adds its shift. `full` is the full wheel: at kappa 1e-10, c* kappa
# is about 1000 and the normaliser is the sum over the options, folded at
# mu = 0 and unfolded otherwise; at kappa 1e-12 the von Mises cells take the
# continuous normaliser. `sets` offers 2 to 8 options per row. `near` has each
# response within 1e-5 of mu at kappa 4 and 0.5: no other option has any
# weight, so every row is log(360 / (2 pi)). `log_lik` is the log-likelihood
# of the design per cell (rows von Mises and Laplace, columns density, peak
# and range), the sum over the offered options from mpmath at 70 digits
sdm_grid_peak <- local({
  lc <- list(
    `1e-10` = c(42.43, 30, 7.67, 31.84, 30, 8.12), `1e-12` = c(44.75, 30, 3.06, 31.84, 30, 3.51),
    `4` = c(30.23, 30, 30, 29.31, 30, 30), `0.5` = c(31.27, 30, 29.54, 31.15, 30, 29.77)
  )
  # steps holds the responses of each run and options the offsets each row
  # offers, both in steps from the target
  design <- function(kappa, shift, mu, steps, log_lik, options = NULL) {
    rows <- rep(seq_along(kappa), lengths(steps))
    dat <- data.frame(run = letters[rows], kappa = kappa[rows], mu = mu[rows], y = unlist(steps) * pi / 180)
    for (j in seq_len(max(0, lengths(options)))) {
      dat[[paste0("o", j)]] <- vapply(options, function(o) o[j], numeric(1)) * pi / 180
    }
    list(
      dat = dat, steps = as.integer(unlist(steps)), options = options,
      lc = unname(do.call(rbind, lc[as.character(kappa[rows])])) + shift[rows],
      log_lik = matrix(log_lik, 2, 3, byrow = TRUE)
    )
  }
  list(
    full = design(
      kappa = c(1e-10, 1e-10, 1e-12, 1e-12, 1e-10), shift = c(0, 0.5, -0.75, 0.25, -0.5),
      mu = c(0, 0.25, 0, -1.5, -0.004),
      steps = list(c(0, 1, -3, 9, 40), c(14, 15, 10, 0, -20), c(0, 2, -50, 180), c(-86, -80, 0, 120), c(0, -1, 5)),
      log_lik = c(
        -649.80423040838583, -650.24222398315746, -651.84299373984321,
        -2682.2445570723041, -2676.4375907830512, -2679.1582161553881
      )
    ),
    sets = design(
      kappa = c(1e-10, 1e-12, 1e-10), shift = c(0, 0.5, -0.25), mu = c(0, 0.1, -0.03),
      steps = list(c(3, 0, 1, -5), c(6, 0, 16), c(-2, 0)),
      log_lik = c(
        24.914319616750979, 24.906657429017586, 24.893594273255432,
        -156.53012387720734, -156.12479466997487, -156.32913512659857
      ),
      options = list(
        c(0, 3, -7, 50), c(0, -2, 11), c(0, 1), c(0, 5, -5, 30, 180, -90),
        c(0, 6, -40, 100), c(0, 120, -120), c(0, 2, 4, 8, 16, 32, 64, 128),
        c(0, -2, 9), c(0, 1, -1, 2, -2)
      )
    ),
    near = design(
      kappa = c(4, 4, 0.5), shift = c(0, 0.5, -0.5), mu = c(2e-6, -7e-6, 9e-6), steps = list(0, 0, 0),
      log_lik = rep(12.144680895122431, 6)
    )
  )
})
