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
