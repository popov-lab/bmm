#' @title Vector arguments of the distribution functions
#'
#' @description The density (`d*()`) and random generation (`r*()`) functions
#'   of the sdm, ddm, ezdm, ezcdm and tcc models, of the circular mixture models
#'   (`mixture2p`, `mixture3p` and `imm`), of the signal detection models
#'   (`sdt_yn`, `sdt_mafc`, `sdt_rating`, `sdt_dpsdt`, `sdt_metad`,
#'   `sdt_ranking` and `sdt_cdp`) and of the psychometric function take their
#'   per-observation arguments as vectors, or as matrices with one row per
#'   observation, and recycle them as [stats::dnorm()] and [stats::rnorm()]
#'   do. This page states the rules; the help page of each of these
#'   distributions repeats them under "Vector arguments".
#'
#'   The other distribution functions do not follow these rules yet:
#'   [dcswald()] and [rcswald()], [dm3()] and [rm3()], and [dmpt()] and
#'   [rmpt()].
#'
#' @section Vector arguments:
#' - `r*(n, ...)` returns exactly `n` draws: a vector, or a data frame or matrix
#'   with `n` rows. Every per-observation argument (a parameter, a stimulus, a
#'   number of trials) is recycled to length `n` with [rep_len()], as in
#'   [stats::rnorm()]: draw `i` uses element `i`, and a matrix is read element
#'   by element; only a set of values per draw, such as `thresholds`, takes
#'   row `i` of a matrix (see below). A shorter vector is
#'   repeated, also when `n` is not a multiple of its length. Until bmm 1.6.0
#'   at the earliest, [rddm()] with `n = 1` and parameter vectors still
#'   returns one draw per element, with a deprecation warning.
#' - `n` is a single number of at least 0. A fraction is truncated, as in
#'   [stats::rnorm()], and `n = 0` gives an empty vector, or a matrix or data
#'   frame with zero rows and the usual columns. Unlike [stats::rnorm()],
#'   which takes the length of a vector `n`, these functions stop on one;
#'   [rddm()] still takes its length, with a deprecation warning.
#' - `d*(x, ...)` returns one value per observation: as many as the longest of
#'   `x` (its rows, when the observations are rows of counts) and the
#'   per-observation arguments, the others recycled to that length. Value `i`
#'   is what the call on the `i`-th elements alone returns. A matrix in an
#'   argument that takes one number per observation, such as `x` or `d`, holds
#'   one observation per element, as in [stats::dnorm()]. When `x` or any
#'   per-observation argument is empty, the result is empty, as in
#'   [stats::dnorm()]. A `NULL` argument, such as a misspelt column of a data
#'   frame, counts as empty, except where the default is `NULL`, as for
#'   `criterion` or `kcrit`: there it means that the argument is not given.
#'   Where an observation is a vector of counts
#'   (`dsdt_rating()`, `dsdt_dpsdt()`, `dsdt_metad()`, `dsdt_ranking()` and
#'   `dsdt_cdp()`), or the pair of `mean_rt` or `var_rt` values of
#'   `dezdm(version = "4par")`, a vector is always one observation: pass a
#'   matrix with zero rows for none, as an empty vector stops. An empty
#'   `kcrit` of `dsdt_cdp()` and `rsdt_cdp()` stops as well; `kcrit = NULL`
#'   gives the R/K model. Counts in a data frame, a tibble included, are read
#'   as the matrix of its rows, and so are `mean_rt` and `var_rt` of
#'   `dezdm(version = "4par")`. [dsdm()] with a data frame `x` is the
#'   exception: it returns a data frame of the same shape, one density per
#'   cell, and cuts longer parameters to the number of cells.
#' - A set of values that describes one observation, such as the `thresholds`
#'   of the rating models or the item locations `mu` (and `dist`) of
#'   [dmixture3p()] and [dimm()], is a vector when every observation shares it
#'   and a matrix with one row per observation otherwise: row `i` belongs to
#'   observation `i`, or to draw `i`. Item locations are padded with `NA` past
#'   each row's set size, and a data frame of them is read as the matrix of its
#'   rows. As for counts, an empty vector of them stops: pass a matrix with
#'   zero rows for no observations.
#' - Configuration arguments such as `version`, `dist` of the ranking models,
#'   `log`, `parametrization` and `n_new` are single values and are never
#'   recycled.
#'   An argument that a version does not use, such as `zr` of
#'   `dezdm(version = "3par")`, is ignored.
#'
#' @section Missing values:
#' [rmixture2p()], [rmixture3p()] and [rimm()] return `NA` for a draw whose
#' parameters include an `NA` or `NaN`, and warn "NAs produced" once per call,
#' as [stats::rnorm()] does. The other draws follow the parameters as usual,
#' though a seed need not give them the values it gives when no parameter is
#' missing. [dmixture2p()], [dmixture3p()] and [dimm()] return `NA` for such
#' an observation. An `NA` in the item locations `mu` or the distances `dist`
#' of [dmixture3p()], [dimm()] and their `r*()` functions is padding past a
#' row's set size, not a missing value: it shortens that row's item set (see
#' "Vector arguments"), and an `NA` in the target column or before a row's
#' last location stops.
#'
#' @name bmm_distributions
#' @keywords distribution
NULL

#' @title Deprecated: rejection sampling
#'
#' @description `rejection_sampling()` is deprecated since bmm 1.5.0 and will
#'   be removed in bmm 1.6.0 at the earliest. It was the sampler behind
#'   [rsdm()], which no longer needs the export; nothing replaces it. It still
#'   performs rejection sampling from a target distribution, with a warning.
#'   Each draw can come from its own target: draw `i` is sampled from `f`
#'   evaluated at the `i`-th element of every per-draw argument in `...`, under
#'   the envelope `max_f[i]`.
#'
#' @param n Integer. The number of samples to generate.
#' @param f Function. The target density divided by the proposal density, up to
#'   a constant; with a uniform proposal, the target density itself. Its first
#'   argument takes a vector of proposals, generally not of length `n`; `f` must
#'   be vectorized over it and over the per-draw arguments in `...`.
#' @param max_f Numeric. A finite upper bound of `f`, either a single value or
#'   one value per draw (length `n`). A bound below the maximum of `f` biases
#'   the draws without a warning.
#' @param proposal_fun Function. A function that generates samples from the proposal distribution.
#' @param ... Additional arguments to be passed to the target density function
#'   `f`. With `n > 1`, arguments of length `n` are taken per draw, so draw `i`
#'   uses their `i`-th elements. Arguments of any other length are passed whole
#'   to every call of `f`; recycle them with `rep_len(x, n)` to use them per
#'   draw. Pass constants whose length may equal `n`, such as a lookup table,
#'   through the closure of `f` instead of `...`.
#'
#' @return A numeric vector of length `n` containing samples from the target distribution.
#' @export
#' @keywords distribution deprecated
#'
#' @examples
#' target_density <- function(x) brms::dvon_mises(x, mu = 0, kappa = 10)
#' proposal <- function(n) runif(n, min = -pi, max = pi)
#' samples <- rejection_sampling(1000, target_density, max_f = target_density(0), proposal)
rejection_sampling <- function(n, f, max_f, proposal_fun, ...) {
  stopif(
    !is.numeric(n) || length(n) != 1 || !isTRUE(n >= 1 && n %% 1 == 0),
    "n must be a single positive whole number."
  )
  stopif(
    !is.numeric(max_f) || !length(max_f) %in% c(1, n) || !all(is.finite(max_f) & max_f > 0),
    "max_f must be finite and positive, with one value or one value per draw."
  )
  warn_deprecated("rejection_sampling()", NULL, since = "1.5.0")
  .rejection_sampling(n, f, max_f, proposal_fun, ...)
}

# Draw i is sampled from f at the i-th element of every length-n argument in
# ..., under the envelope max_f[i]; arguments of any other length are passed
# whole to f (the callers recycle what they want per draw). f takes a vector
# of proposals, generally not of length n, and must be vectorized over it and
# over the per-draw arguments. max_f has one value or one per draw, and a
# bound below the maximum of f biases the draws without a warning.
.rejection_sampling <- function(n, f, max_f, proposal_fun, ...) {
  dots <- list(...)
  per_draw <- n > 1 & lengths(dots) == n
  max_f <- rep_len(max_f, n)
  out <- rep(NA_real_, n)
  pending <- seq_len(n)
  misses <- 0
  while (length(pending) > 0) {
    # several proposals per pending draw keep the number of rounds, each with
    # its fixed R overhead, low when n is small or only a few draws remain
    idx <- rep(pending, each = ceiling(max(n, 256) / length(pending)))
    x <- proposal_fun(length(idx))
    fx <- do.call(f, c(list(x), replace(dots, per_draw, lapply(dots[per_draw], `[`, idx))))
    stopif(anyNA(x) || anyNA(fx), "The proposals or the target density contain NA; check the parameter values.")
    hit <- which(stats::runif(length(idx)) * max_f[idx] < fx)
    first <- hit[!duplicated(idx[hit])]
    out[idx[first]] <- x[first]
    pending <- which(is.na(out))
    # a draw that no proposal can reach, e.g. where f is 0, would loop forever;
    # 1e7 proposals without an acceptance mean a rate too low to be usable
    misses <- if (length(first) > 0) 0 else misses + length(idx)
    stopif(misses > 1e7, "No proposal was accepted in 1e7 tries; check f, max_f and proposal_fun.")
  }
  out
}

# a single value is passed to .rejection_sampling() whole rather than repeated
# for every draw, so that f computes what depends on it (e.g. besselI) once
.recycle_draws <- function(x, n) if (length(x) == 1) x else rep_len(x, n)

# The common length of a d*() call's per-observation arguments (contract in
# ?bmm_distributions): the longest, or 0 when one of them is empty, as in
# dnorm(). NULL is empty too, such as a misspelt data column, except in
# `optional`, which holds the arguments whose NULL means not given or not read
# (criterion, bias, the kcrit of the R/K model); those drop out when NULL. An
# argument in `...` holds one number per observation, so a matrix there counts
# every element, as dnorm() reads it; only the arguments whose observation is
# a row (counts, thresholds, the dezdm() 4par pairs) go in `rows` and count
# rows. .recycle_obs() then gives observation i row i of those.
.obs_length <- function(..., rows = list(), optional = list()) {
  lens <- c(
    lengths(list(...)), lengths(Filter(Negate(is.null), optional)),
    vapply(rows, NROW, integer(1))
  )
  if (any(lens == 0L)) 0L else max(lens)
}

# a result of length n with the attributes (dim, names, a ts or other class)
# of the first argument of that length that has any, as dnorm() keeps those of
# x, and `out[] <- values` keeps them. dsdm() and dsdt_yn() returned such
# attributes before bmm 1.5.0 (other d*() functions did not); each caller
# passes only the arguments whose attributes it returned then. A factor is
# skipped: its class does not fit a numeric result
.obs_template <- function(n, ...) {
  src <- Find(function(a) length(a) == n && !is.null(attributes(a)) && !is.factor(a), list(...))
  out <- numeric(n)
  attributes(out) <- attributes(src)
  out
}

.recycle_obs <- function(x, n) {
  if (is.matrix(x)) x[rep_len(seq_len(nrow(x)), n), , drop = FALSE] else rep_len(x, n)
}

# the n of the exported r*() samplers, read as rnorm() reads it: one value
# that coerces to a number >= 0, with a fraction truncated
.n_draws <- function(n) {
  n_num <- if (length(n) == 1 && (is.numeric(n) || is.logical(n) || is.character(n))) {
    suppressWarnings(as.numeric(n))
  }
  stopif(
    !isTRUE(is.finite(n_num) && n_num >= 0),
    "n, the number of draws, must be a single number >= 0."
  )
  trunc(n_num)
}

# the counts of the multinomial d*() functions as a matrix with one row per
# observation; a vector is one observation, so an empty vector is refused. A
# data frame, such as count columns taken from the data, is read row by row as
# a matrix (dsdt_ranking() accepted one before bmm 1.5.0)
.counts_rows <- function(counts) {
  stopif(
    !is.matrix(counts) && length(counts) == 0,
    "counts is an empty vector, but a vector of counts is one observation. \\
    For no observations, pass a matrix with zero rows and one column per \\
    response category."
  )
  if (!is.data.frame(counts)) return(rbind(counts))
  non_numeric <- names(counts)[!vapply(counts, is.numeric, logical(1))]
  stopif(
    length(non_numeric) > 0,
    "counts must be numbers; the data frame has non-numeric columns: \\
    {collapse_comma(non_numeric)}"
  )
  as.matrix(counts)
}

# the result of the multinomial r*() samplers before the draws fill it
.count_matrix <- function(n, cols) matrix(0L, n, length(cols), dimnames = list(NULL, cols))

#' @title Distribution functions for the Signal Discrimination Model (SDM)
#'
#' @description Density, distribution function, and random generation for the
#'   Signal Discrimination Model (SDM) Distribution with location `mu`,
#'   memory strength `c`, and precision `kappa`. Currently only a
#'   single activation source is supported.
#'
#' @name SDMdist
#' @inheritSection bmm_distributions Vector arguments
#'
#' @param x Vector of quantiles, or a data frame of them. For a data frame,
#'   `dsdm()` returns a data frame of the same shape with one density per
#'   cell, its cells taken column by column; parameters longer than the
#'   number of cells are cut to it, and an empty parameter gives the data
#'   frame with no rows.
#' @param q Vector of quantiles
#' @param p Vector of probabilities
#' @param n Number of observations to sample
#' @param mu Vector of location values in radians
#' @param c Vector of memory strength values
#' @param kappa Vector of precision values
#' @param log Logical; if `TRUE`, values are returned on the log scale.
#' @param parametrization Deprecated since bmm 1.5.0; use `scaling`
#'   instead. `"sqrtexp"` is `scaling = "density"`; for `"bessel"`, convert `c`
#'   with [c_bessel2sqrtexp()] and use `scaling = "density"`.
#' @param activation Character; the activation kernel of the SDM,
#'   `"vonmises"` (default) or `"laplace"`. See [sdm()].
#' @param scaling Character; what `c` measures: `"density"`, `"peak"` or
#'   `"range"`. `NULL` (default) means `"density"` for the von Mises and
#'   `"peak"` for the Laplace activation. See [sdm()].
#' @param log.p Logical; if `TRUE`, probabilities are returned on the log
#'   scale.
#' @param lower.bound Numeric; Lower bound of integration for the cumulative
#'   distribution
#' @param lower.tail Logical; If `TRUE` (default), return P(X <= x). Else,
#'   return P(X > x)
#' @keywords distribution
#'
#' @references Oberauer, K. (2023). Measurement models for visual working
#'   memory - A factorial model comparison. Psychological Review, 130(3), 841–852
#'
#' @return `dsdm` gives the density, `psdm` gives the distribution
#'   function, `qsdm` gives the quantile function, and `rsdm` generates
#'   random deviates.
#'
#' @details **Activation and scaling**
#'
#' The density is \eqn{\exp(c^* s(x - \mu)) / Z}, where \eqn{s} is the
#' activation function with \eqn{s(0) = 1}, \eqn{c^*} its peak, and \eqn{Z}
#' normalises the density over the circle. `scaling` says how `c` translates
#' into \eqn{c^*}; the sections "Activation functions", "Scaling of the
#' activation" and "What `c` means" in [sdm()] give the formulas. The
#' default, the von Mises activation with `scaling = "density"`, is what
#' these functions computed before `activation` and `scaling` existed (the
#' sqrtexp parametrization). Oberauer (2023) wrote the von Mises SDM with the
#' exact density of the von Mises distribution instead (the bessel
#' parametrization); `c_bessel2sqrtexp()` and `c_sqrtexp2bessel()` convert
#' between the two. For the Laplace activation with `scaling = "density"`,
#' `c_laplace_circle2line()` and `c_laplace_line2circle()` convert between
#' `bmm`'s `c` and that of Oberauer (2023, eq. 2). See [the online article](https://venpopov.com/bmm/articles/bmm_sdm_simple.html).
#' At exactly `kappa = 0` the range scaling is undefined, because target and
#' opposite have the same activation: `dsdm`, `psdm` and `qsdm` return `NaN`
#' and `rsdm` stops with an error. Fits
#' never reach it, since `kappa` has a log link.
#'
#' **The cumulative distribution function**
#'
#' Since responses are on the circle, the cumulative distribution function
#' requires you to choose a lower bound of integration. The default is
#' \eqn{-\pi}, as for the brms::pvon_mises() function but you can choose any
#' value in the argument `lower.bound` of `psdm` and `qsdm`. Another useful
#' choice is the mean of the response distribution minus \eqn{\pi}, e.g.
#' `lower.bound = mu-pi`. This is the default in
#' `circular::pvonmises()`, and it ensures that 50% of the cumulative
#' probability mass is below the mean of the response distribution.
#'
#' `psdm` is 0 at `lower.bound` and 1 at `lower.bound + 2 * pi`; a `q` outside
#' this range is wrapped around the circle. `qsdm` inverts `psdm` by root
#' finding and returns values between `lower.bound` and `lower.bound + 2 * pi`.
#' Values of `p` outside \[0, 1\] give `NaN` with a warning. Missing values
#' give `NA`; `NaN`, infinite values and positions (`q`, `mu`, `lower.bound`)
#' beyond 1e8 in absolute value give `NaN`, as does the bessel
#' parametrization for `kappa` above 1e5.
#'
#' @export
#'
#' @examples
#' # plot the density of the SDM distribution
#' x <- seq(-pi, pi, length.out = 10000)
#' plot(x, dsdm(x, 0, 2, 3),
#'   type = "l", xlim = c(-pi, pi), ylim = c(0, 1),
#'   xlab = "Angle error (radians)",
#'   ylab = "density",
#'   main = "SDM density"
#' )
#' lines(x, dsdm(x, 0, 9, 1), col = "red")
#' lines(x, dsdm(x, 0, 2, 8), col = "green")
#' lines(x, dsdm(x, 0, 4, 3, activation = "laplace"), col = "blue")
#' legend("topright", c(
#'   "c=2, kappa=3.0, mu=0",
#'   "c=9, kappa=1.0, mu=0",
#'   "c=2, kappa=8, mu=1",
#'   "Laplace, c=4, kappa=3"
#' ),
#' col = c("black", "red", "green", "blue"), lty = 1, cex = 0.8
#' )
#'
#' # plot the cumulative distribution function of the SDM distribution
#' p <- psdm(x, mu = 0, c = 3.1, kappa = 5)
#' plot(x, p, type = "l")
#'
#' # generate random deviates from the SDM distribution and overlay the density
#' r <- rsdm(10000, mu = 0, c = 3.1, kappa = 5)
#' d <- dsdm(x, mu = 0, c = 3.1, kappa = 5)
#' hist(r, breaks = 60, freq = FALSE)
#' lines(x, d, type = "l", col = "red")
dsdm <- function(x, mu = 0, c = 3, kappa = 3.5, log = FALSE,
                 parametrization = NULL, activation = c("vonmises", "laplace"),
                 scaling = NULL) {
  activation <- match.arg(activation)
  .check_sdm_args(c, kappa, parametrization, activation, scaling)

  # arithmetic on a data frame x returned a data frame of densities before bmm
  # 1.5.0, its elements, column by column, paired with the parameters, and
  # parameters longer than x cut to its size
  if (is.data.frame(x)) {
    # the frame arithmetic of bmm 1.4 keeps its outcomes and its shape: a matrix
    # column spreads into one column per cell, a factor column gives NA with
    # base R's warning, a character or list column stops, and a date column,
    # which survives the subtraction, stops as cos() refused it
    out <- as.data.frame(x) - 0
    stopif(!all(vapply(out, function(col) is.numeric(col) || is.logical(col) || is.complex(col),
                       logical(1))),
           "The columns of a data frame x must be numeric.")
    values <- unlist(out, use.names = FALSE)
    dens <- dsdm(values, mu, c, kappa, log, parametrization, activation = activation, scaling = scaling)
    # an empty parameter gives no values, as for an empty x: the frame with no rows
    if (!length(values) || length(dens) < length(values)) return(out[0, , drop = FALSE])
    # filled column by column, so that a matrix column kept by I() keeps its cells
    dens <- split(dens[seq_along(values)], rep(seq_along(out), lengths(out)))
    for (j in seq_along(out)) out[[j]][] <- dens[[j]]
    return(out)
  }
  n <- .obs_length(x, mu, c, kappa)
  if (n == 0L) return(numeric(0))
  out <- .obs_template(n, x, mu, c, kappa)
  x <- rep_len(x, n)
  mu <- rep_len(mu, n)
  # one normaliser per distinct parameter set: a long x over a short parameter
  # vector pays for the sets it cycles through, not for every element. Z
  # depends on log c* and kappa only, not on mu. Sets repeat only when x or mu
  # is longer than c and kappa; with as many parameter values as observations,
  # as in log_lik(), the key costs and saves nothing
  n_par <- max(lengths(list(c, kappa)))
  if (n_par > 1) {
    c <- rep_len(c, n)
    kappa <- rep_len(kappa, n)
  }
  log_cstar <- .sdm_dist_log_cstar(c, kappa, activation, scaling, parametrization)
  log_z_less_peak <- if (n_par > 1 && n_par < n) {
    # 17 significant digits round-trip a double, so two sets share a key
    # only if their values are identical
    set <- paste(format(log_cstar, digits = 17), format(kappa, digits = 17))
    first <- !duplicated(set)
    .sdm_log_z_less_peak(log_cstar[first], kappa[first], activation)[match(set, set[first])]
  } else {
    .sdm_log_z_less_peak(log_cstar, kappa, activation)
  }
  log_dens <- exp(log_cstar) * .sdm_expm1(.sdm_log_s(x - mu, kappa, activation)) - log_z_less_peak
  out[] <- if (log) log_dens else exp(log_dens)
  out
}

#' @rdname SDMdist
#' @export
psdm <- function(q, mu = 0, c = 3, kappa = 3.5, lower.tail = TRUE, log.p = FALSE,
                 lower.bound = -pi, parametrization = NULL,
                 activation = c("vonmises", "laplace"), scaling = NULL) {
  activation <- match.arg(activation)
  .check_sdm_args(c, kappa, parametrization, activation, scaling)
  # c* pairs c and kappa per observation, so both are recycled before it is formed
  n <- .obs_length(q, mu, c, kappa, lower.bound)
  c <- rep_len(c, n)
  kappa <- rep_len(kappa, n)
  amp <- exp(.sdm_dist_log_cstar(c, kappa, activation, scaling, parametrization))
  # mapply() refuses a zero-length q next to scalar parameters
  out <- if (length(q) == 0) {
    numeric(0)
  } else {
    as.numeric(mapply(.psdm_one, rep_len(q, n), rep_len(mu, n), amp, kappa, rep_len(lower.bound, n),
      MoreArgs = list(activation = activation)
    ))
  }

  if (!lower.tail) {
    out <- 1 - out
  }
  if (log.p) {
    out <- log(out)
  }
  out
}

#' @rdname SDMdist
#' @export
qsdm <- function(p, mu = 0, c = 3, kappa = 3.5, lower.tail = TRUE, log.p = FALSE,
                 lower.bound = -pi, parametrization = NULL,
                 activation = c("vonmises", "laplace"), scaling = NULL) {
  activation <- match.arg(activation)
  .check_sdm_args(c, kappa, parametrization, activation, scaling)
  # c* pairs c and kappa per observation, so both are recycled before it is formed
  n <- .obs_length(p, mu, c, kappa, lower.bound)
  c <- rep_len(c, n)
  kappa <- rep_len(kappa, n)
  amp <- exp(.sdm_dist_log_cstar(c, kappa, activation, scaling, parametrization))
  if (length(p) == 0) {
    numeric(0)
  } else {
    p <- if (log.p) exp(p) else p
    p <- if (lower.tail) p else 1 - p
    warnif(any(p < 0 | p > 1, na.rm = TRUE), "NaNs produced")
    as.numeric(mapply(.qsdm_root, rep_len(p, n), rep_len(mu, n), amp, kappa, rep_len(lower.bound, n),
      MoreArgs = list(activation = activation)
    ))
  }
}

#' @rdname SDMdist
#' @export
rsdm <- function(n, mu = 0, c = 3, kappa = 3.5, parametrization = NULL,
                 activation = c("vonmises", "laplace"), scaling = NULL) {
  activation <- match.arg(activation)
  .check_sdm_args(c, kappa, parametrization, activation, scaling)
  n <- .n_draws(n)
  # c* pairs c and kappa draw by draw, so both are recycled before it is formed
  if (max(length(c), length(kappa)) > 1) {
    c <- rep_len(c, n)
    kappa <- rep_len(kappa, n)
  }
  amp <- .recycle_draws(exp(.sdm_dist_log_cstar(c, kappa, activation, scaling, parametrization)), n)
  mu <- .recycle_draws(mu, n)
  kappa <- .recycle_draws(kappa, n)
  # i is either a subset of the draws or all of them, in order
  pick <- function(x, i) if (length(x) %in% c(1, length(i))) x else x[i]
  uniform <- function(i) {
    # the density over its value at the peak, on the log scale: the
    # unnormalized density itself overflows for large c and kappa
    .rejection_sampling(
      n = length(i),
      f = function(x, mu, amp, kappa) exp(amp * expm1(.sdm_log_s(x - mu, kappa, activation))),
      max_f = 1,
      proposal_fun = function(n) stats::runif(n, -pi, pi),
      mu = pick(mu, i), amp = pick(amp, i), kappa = pick(kappa, i)
    )
  }

  # a uniform proposal hits the peak with probability about 1 / (pi c* kappa)
  # (Laplace) or 1 / sqrt(2 pi c* kappa) (von Mises), and at least exp(-c*).
  # Below 1e-3 a draw takes an envelope that follows the peak (#732); split by
  # this threshold, a call without such draws keeps its random number stream
  narrow <- which(rep_len(
    (if (activation == "laplace") pi * amp * kappa else sqrt(2 * pi * amp * kappa)) > 1e3 & amp > log(1e3), n
  ))
  if (length(narrow) == 0) {
    return(uniform(seq_len(n)))
  }
  # the envelope adds mu only after sampling, so a missing or infinite mu
  # would pass there unnoticed instead of stopping as it does in the target
  stopif(!all(is.finite(pick(mu, narrow))), "The proposals or the target density contain NA; check the parameter values.")
  out <- numeric(n)
  if (length(narrow) < n) {
    out[-narrow] <- uniform(seq_len(n)[-narrow])
  }
  env <- .sdm_envelope(pick(amp, narrow), pick(kappa, narrow), activation)
  # .rejection_sampling() draws proposals without the per-draw parameters,
  # so it draws y in (-1, 1), which f maps onto the draw's own envelope
  out[narrow] <- (pick(mu, narrow) + .sdm_envelope_offset(
    .rejection_sampling(
      n = length(narrow),
      f = function(y, amp, kappa, d1, rate, log_f1, peak, flat) {
        d <- abs(.sdm_envelope_offset(y, nlist(d1, rate, peak, flat), activation))
        exp(amp * expm1(.sdm_log_s(d, kappa, activation)) -
          .log_add_exp(-rate * (if (activation == "laplace") d else d^2), ifelse(d > d1, log_f1, -Inf)))
      },
      max_f = 1,
      proposal_fun = function(n) stats::runif(n, -1, 1),
      amp = pick(amp, narrow), kappa = pick(kappa, narrow),
      d1 = env$d1, rate = env$rate, log_f1 = env$log_f1, peak = env$peak, flat = env$flat
    ),
    env, activation
  ) + pi) %% (2 * pi) - pi
  out
}

# An envelope over rsdm()'s target exp(c* expm1(log s(d))), d the distance to
# mu, for peaks too narrow for a uniform proposal. Up to a cut d1 the drop
# 1 - s lies above its chord, being concave in d (Laplace) or in
# w = sin(d / 2)^2 (von Mises), so the target is below exp(-rate d), or below
# exp(-rate w) and, as sin(d / 2) / d falls, below exp(-rate d^2); beyond d1
# the target falls, so log_f1, its value at d1, bounds it. The pieces have
# masses peak and flat on [0, pi]. A single chord over the circle (d1 = pi)
# accepts only about 1 / (pi kappa) of the proposals at large kappa, so d1 is
# the candidate of least mass
.sdm_envelope <- function(amp, kappa, activation) {
  best <- NULL
  for (reach in c(2^seq(-6, 10, 0.5), Inf)) {
    if (activation == "laplace") {
      d1 <- pmin(reach / kappa, pi)
      drop <- -expm1(-kappa * d1)
      rate <- amp * drop / d1
    } else {
      w1 <- pmin(reach / (2 * kappa), 1)
      d1 <- 2 * asin(sqrt(w1))
      drop <- -expm1(-2 * kappa * w1)
      rate <- amp * drop / w1 * (sin(d1 / 2) / d1)^2
    }
    cand <- list(
      d1 = d1, rate = rate, log_f1 = -amp * drop, flat = (pi - d1) * exp(-amp * drop),
      peak = if (activation == "laplace") {
        -expm1(-rate * pi) / rate
      } else {
        sqrt(pi / rate) * (stats::pnorm(pi * sqrt(2 * rate)) - 0.5)
      }
    )
    if (!is.null(best)) {
      cand <- Map(
        function(new, old) ifelse(cand$peak + cand$flat < best$peak + best$flat, new, old),
        cand, best
      )
    }
    best <- cand
  }
  best
}

# the signed distance from mu of an envelope proposal y in (-1, 1): |y| is the
# share of the envelope's mass below the distance, the peak piece first, and
# the sign of y the side of mu
.sdm_envelope_offset <- function(y, env, activation) {
  mass <- abs(y) * (env$peak + env$flat)
  share <- pmin(mass / env$peak, 1)
  sign(y) * ifelse(
    mass < env$peak,
    if (activation == "laplace") {
      -log1p(share * expm1(-env$rate * pi)) / env$rate
    } else {
      stats::qnorm(0.5 + share * (stats::pnorm(pi * sqrt(2 * env$rate)) - 0.5)) / sqrt(2 * env$rate)
    },
    env$d1 + (mass - env$peak) / env$flat * (pi - env$d1)
  )
}

# log c* of a d/p/q/r call. The deprecated parametrization = "bessel" takes c
# of the exact von Mises density, whose peak is c / (2 pi I0(kappa) e^-kappa)
.sdm_dist_log_cstar <- function(c, kappa, activation, scaling, parametrization) {
  if (identical(parametrization, "sqrtexp")) {
    warn_deprecated('parametrization = "sqrtexp"', with = 'scaling = "density"', since = "1.5.0")
  } else if (identical(parametrization, "bessel")) {
    warn_deprecated('parametrization = "bessel"', with = NULL, since = "1.5.0",
      details = 'Convert c with `c_bessel2sqrtexp(c, kappa)` and use `scaling = "density"`.'
    )
    return(log(c) - log(2 * pi * besselI(kappa, 0, expon.scaled = TRUE)))
  }
  if (is.null(scaling)) {
    scaling <- .sdm_default_scaling(activation)
  }
  .sdm_log_cstar(log(c), kappa, activation, scaling)
}

.psdm_one <- function(q, mu, amp, kappa, lower.bound, activation) {
  undefined <- .sdm_undefined(c(q, mu, amp, kappa, lower.bound), positions = c(q, mu, lower.bound))
  if (!is.null(undefined)) {
    undefined
  } else {
    .sdm_cdf(q, mu, lower.bound, .sdm_kernel(amp, kappa, activation))
  }
}

.qsdm_root <- function(p, mu, amp, kappa, lower.bound, activation) {
  undefined <- .sdm_undefined(c(p, mu, amp, kappa, lower.bound), positions = c(mu, lower.bound))
  if (!is.null(undefined)) {
    undefined
  } else if (p < 0 || p > 1) {
    NaN
  } else if (p == 0) {
    lower.bound
  } else if (p == 1) {
    lower.bound + 2 * pi
  } else {
    kernel <- .sdm_kernel(amp, kappa, activation)
    base <- .sdm_mass_below(lower.bound, mu, kernel)
    # f.lower and f.upper are the CDF at the ends by definition, so the
    # bracket holds however the CDF rounds next to them
    stats::uniroot(
      function(x) .sdm_cdf(x, mu, lower.bound, kernel, base) - p,
      interval = c(lower.bound, lower.bound + 2 * pi),
      f.lower = -p, f.upper = 1 - p, tol = 1e-12
    )$root
  }
}

# NULL for usable arguments. Otherwise NA for a missing value, and NaN for NaN,
# an infinite value or a position beyond 1e8 (where an ulp is about 1.5e-8
# radians). The peak `amp` is among the values: with the bessel
# parametrization it is infinite for kappa above 1e5, where R's besselI()
# returns 0
.sdm_undefined <- function(values, positions) {
  if (anyNA(values) && !any(is.nan(values))) {
    NA_real_
  } else if (!all(is.finite(values)) || any(abs(positions) > 1e8)) {
    NaN
  }
}

# The density over its peak in u = x - mu, in the expm1() form that keeps its
# digits near the peak at large c and kappa. It is below exp(-50) past `end`,
# where amp * expm1(log s(u)) = -50; the breaks, at multiples of the width of
# the peak, keep integrate() from missing a peak that is far narrower than the
# range it integrates over
.sdm_kernel <- function(amp, kappa, activation) {
  depth <- if (amp > 50) -log1p(-50 / amp) else Inf
  if (activation == "vonmises") {
    depth <- depth / (2 * kappa)
    end <- if (depth < 1) 2 * asin(sqrt(depth)) else pi
    width <- sqrt(kappa * max(amp, 1))
  } else {
    end <- min(depth / kappa, pi)
    width <- kappa * max(amp, 1)
  }
  breaks <- 64^seq_len(8) / width
  kernel <- list(
    f = function(u) exp(amp * expm1(.sdm_log_s(u, kappa, activation))),
    ends = c(breaks[breaks < end], end)
  )
  kernel$norm <- 2 * .sdm_beyond(kernel, 0)
  kernel
}

.sdm_beyond <- function(kernel, from) {
  upper <- kernel$ends[kernel$ends > from]
  lower <- c(from, upper[-length(upper)])
  sum(vapply(seq_along(upper), function(i) {
    # integrate() stops with "roundoff error" on an interval a few ulps wide
    # (|q - mu| next to `end`); there the midpoint rule is exact enough
    if (upper[i] - lower[i] < 1e-12) {
      (upper[i] - lower[i]) * kernel$f((lower[i] + upper[i]) / 2)
    } else {
      stats::integrate(kernel$f, lower[i], upper[i],
        rel.tol = 1e-10, abs.tol = .Machine$double.xmin
      )$value
    }
  }, numeric(1)))
}

# Mass from the antimode mu - pi up to x, from the mass between x reflected
# onto [mu, mu + pi] and the antimode: the peak is only ever at the end of an
# interval, and flat parts of the CDF come from small tail integrals
.sdm_mass_below <- function(x, mu, kernel) {
  turns <- floor((x - mu + pi) / (2 * pi))
  r <- x - mu - 2 * pi * turns
  beyond <- .sdm_beyond(kernel, abs(r))
  turns * kernel$norm + if (r < 0) beyond else kernel$norm - beyond
}

.sdm_cdf <- function(q, mu, lower.bound, kernel,
                     base = .sdm_mass_below(lower.bound, mu, kernel)) {
  offset <- .sdm_circle_offset(q, lower.bound)
  if (offset == 2 * pi) {
    1
  } else if (offset == 0) {
    0
  } else {
    # rounding can put the difference just outside [0, 1] where the CDF is flat
    min(max(
      (.sdm_mass_below(lower.bound + offset, mu, kernel) - base) / kernel$norm,
      0
    ), 1)
  }
}

# at the upper end q - lower.bound can miss 2 * pi by a few ulps (q = 1.8 +
# 2 * pi with lower.bound = 1.8), and wrapping would turn it into the lower end
.sdm_circle_offset <- function(q, lower.bound) {
  circle <- 2 * pi
  offset <- q - lower.bound
  tol <- 8 * .Machine$double.eps * max(1, abs(q), abs(lower.bound))
  if (abs(offset - circle) <= tol) {
    circle
  } else if (abs(offset) <= tol) {
    0
  } else if (offset > 0 && offset < circle) {
    offset
  } else {
    offset %% circle
  }
}

.check_sdm_args <- function(c, kappa, parametrization, activation, scaling) {
  stopif(isTRUE(any(kappa < 0)), "kappa must be non-negative")
  stopif(isTRUE(any(c < 0)), "c must be non-negative")
  stopif(
    !is.null(parametrization) && (!is.character(parametrization) || length(parametrization) != 1 ||
      !parametrization %in% c("bessel", "sqrtexp")),
    "Parametrization must be one of 'bessel' or 'sqrtexp'"
  )
  stopif(
    !is.null(scaling) && (!is.character(scaling) || length(scaling) != 1 || !scaling %in% .sdm_scalings),
    "scaling must be one of 'density', 'peak' or 'range'"
  )
  stopif(
    !is.null(parametrization) && (activation != "vonmises" || !is.null(scaling)),
    "`parametrization` is deprecated and applies only to the von Mises activation without `scaling`."
  )
}


#' @title Distribution functions for the two-parameter mixture model (mixture2p)
#'
#' @description Density, distribution, and random generation functions for the
#'   two-parameter mixture model with the location of `mu`, precision of memory
#'   representations `kappa` and probability of recalling items from memory
#'   `p_mem`.
#'
#' @name mixture2p_dist
#' @inheritSection bmm_distributions Vector arguments
#'
#' @param x Vector of observed responses
#' @param n Number of observations to generate data for
#' @param mu Vector of target locations, one per observation. Unlike `mu` of
#'   [dmixture3p()] and [dimm()], it holds no non-targets.
#' @param kappa Vector of precision values. With `tau > 0` this is the
#'   concentration of the average trial, whose Fisher information `J(kappa)` is
#'   the mean of `J`.
#' @param p_mem Vector of probabilities for memory recall, i.e. `thetat` of
#'   [mixture2p()] on its native scale. Used by the `"simple"` version; the
#'   other versions derive it from `K` and `set_size`, and warn if `p_mem` is
#'   given.
#' @param tau Vector of scales for trial-to-trial variability in precision. The
#'   Fisher information `J` of a memory representation is drawn from
#'   `gamma(mean = J(kappa), scale = tau)`. `tau = 0`, the default, is constant
#'   precision.
#' @param K Vector of memory capacities. Used by the `"slot"` and
#'   `"slot_averaging"` versions; `"simple"` ignores it and warns if it is
#'   given.
#' @param set_size Vector of set sizes. Required by the `"slot"` and
#'   `"slot_averaging"` versions, which stop without it; `"simple"` ignores it
#'   and warns if it is given.
#' @param version A character string selecting the storage model: `"simple"`,
#'   `"slot"` or `"slot_averaging"`. See [mixture2p()].
#' @param vp_nodes Number of quadrature nodes used when `tau > 0`; must be an
#'   odd number of at least 41. See [mixture2p()]. The random generation
#'   function needs no nodes: it draws `J` from its gamma distribution and then
#'   the response, which is exact.
#' @param log Logical; if `TRUE`, values are returned on the log scale. Pass
#'   it by name: in bmm 1.4 it was the fifth argument, which is now `tau`.
#'   Until bmm 1.6.0 a logical value in that position is still read as `log`,
#'   with a warning.
#'
#' @keywords distribution
#'
#' @references Zhang, W., & Luck, S. J. (2008). Discrete fixed-resolution
#'   representations in visual working memory. Nature, 453(7192), 233-235.
#'
#'   van den Berg, R., Shin, H., Chou, W.-C., George, R., & Ma, W. J. (2012).
#'   Variability in encoding precision accounts for visual short-term memory
#'   limitations. PNAS, 109(22), 8780-8785.
#'
#' @return `dmixture2p` gives the density of the two-parameter mixture model,
#'   and `rmixture2p` gives the random generation function for the
#'   two-parameter mixture model.
#'
#' @export
#'
#' @examples
#' # generate random samples from the mixture2p model and overlay the density
#' r <- rmixture2p(10000, mu = 0, kappa = 4, p_mem = 0.8)
#' x <- seq(-pi, pi, length.out = 10000)
#' d <- dmixture2p(x, mu = 0, kappa = 4, p_mem = 0.8)
#' hist(r, breaks = 60, freq = FALSE)
#' lines(x, d, type = "l", col = "red")
#'
dmixture2p <- function(x, mu = 0, kappa = 5, p_mem = 0.6, tau = 0, K = 3,
                       set_size = NULL, version = "simple", vp_nodes = 81L,
                       log = FALSE) {
  if (isTRUE(tau) || isFALSE(tau)) {
    .warn_positional_log("dmixture2p", "x, mu, kappa, p_mem", tau)
    log <- tau
    tau <- 0
  }
  version <- match.arg(version, names(.mixture2p_version_table))
  .check_mixture2p_args(kappa, p_mem, tau, K, set_size, version)
  .circmix_check_variable_precision(FALSE, vp_nodes)
  .check_mixture2p_version_args(version, set_size, c(
    p_mem = !missing(p_mem), K = !missing(K), set_size = !is.null(set_size)
  ))
  n <- if (version == "simple") {
    .obs_length(x, mu, kappa, p_mem, tau)
  } else {
    .obs_length(x, mu, kappa, K, set_size, tau)
  }
  if (n == 0) {
    return(numeric(0))
  }

  density <- switch(version,
    simple = .dmixture2p_simple(x, mu, kappa, p_mem, tau, vp_nodes),
    slot = .dmixture2p_slot(x, mu, kappa, K, set_size, tau, vp_nodes),
    slot_averaging = .dmixture2p_slot_averaging(x, mu, kappa, K, set_size, tau, vp_nodes)
  )

  if (!log) {
    return(exp(density))
  }

  density
}

.check_mixture2p_args <- function(kappa, p_mem, tau, K, set_size, version) {
  stopif(isTRUE(any(kappa < 0)), "kappa must be non-negative")
  stopif(isTRUE(any(tau < 0)), "tau must be non-negative")
  if (version == "simple") {
    stopif(isTRUE(any(p_mem < 0)), "p_mem must be larger than zero.")
    stopif(isTRUE(any(p_mem > 1)), "p_mem must be smaller than one.")
    return(invisible())
  }
  stopif(isTRUE(any(K <= 0)), "K must be positive.")
  stopif(
    isTRUE(any(set_size < 1 | set_size %% 1 != 0)),
    "set_size must contain positive whole numbers."
  )
}

# set_size has no default: at a set size of 1 every capacity version remembers
# everything, whatever K is, so a forgotten set size would go unnoticed
.check_mixture2p_version_args <- function(version, set_size, supplied) {
  needs_set_size <- .mixture2p_version_table[[version]]$needs_set_size
  stopif(
    needs_set_size && is.null(set_size),
    "The '{version}' version of mixture2p predicts the probability of a memory \\
    response from the set size, so the set_size argument is required."
  )
  unused <- if (needs_set_size) "p_mem" else c("K", "set_size")
  ignored <- intersect(unused, names(supplied)[supplied])
  warnif(
    length(ignored) > 0,
    "The '{version}' version of mixture2p ignores {collapse_comma(ignored)}."
  )
}

# 1.4 took log where tau now is, so a logical there is a 1.4 call; the form
# stays readable until 1.6.0
.warn_positional_log <- function(fun, before, log) {
  warn_deprecated(
    what = glue("{fun}({before}, {log})"),
    with = glue("{fun}({before}, log = {log})"),
    since = "1.5.0",
    details = "That position now holds `tau`, so pass `log` by name."
  )
}

# R twin of mixture2p_simple_logw(): the target, then guessing
.mixture2p_weights <- function(p_mem) {
  list(logw = matrix(log(p_mem)), logw_guess = log1p(-p_mem))
}

.dmixture2p_simple <- function(x, mu, kappa, p_mem, tau, nodes) {
  args <- .circmix_recycle(x = x, mu = mu, kappa = kappa, p_mem = p_mem, tau = tau)
  weights <- .mixture2p_weights(args$p_mem)
  .circmix_vp_ld(
    matrix(cos(args$x - args$mu)), weights$logw, weights$logw_guess,
    args$kappa, args$tau, nodes
  )
}

# R twin of mixture2p_slot_core(). Below capacity nothing is guessed, and that
# boundary value p_mem = 1 is what a softmax over mixture weights cannot reach,
# which is why the slot model needs its own family rather than brms::mixture()
.dmixture2p_slot <- function(x, mu, kappa, K, set_size, tau, nodes) {
  args <- .circmix_recycle(x = x, K = K, set_size = set_size)
  .dmixture2p_simple(
    args$x, mu, kappa, pmin(1, args$K / args$set_size), tau, nodes
  )
}

.dmixture2p_slot_averaging <- function(x, mu, kappa, K, set_size, tau, nodes) {
  args <- .circmix_recycle(
    x = x, mu = mu, kappa = kappa, K = K, set_size = set_size, tau = tau
  )
  .circmix_slot_averaging_ld(
    matrix(cos(args$x - args$mu)), matrix(0, nrow = length(args$x), ncol = 1),
    args$K, args$set_size, args$kappa, args$tau, nodes
  )
}

.rmixture2p_simple <- function(mu, kappa, p_mem, tau) {
  args <- .circmix_recycle(mu = mu, kappa = kappa, p_mem = p_mem, tau = tau)
  weights <- .mixture2p_weights(args$p_mem)
  .rcircmix(
    matrix(args$mu), weights$logw, weights$logw_guess, args$kappa, args$tau
  )
}

.rmixture2p_slot_averaging <- function(mu, kappa, K, set_size, tau) {
  args <- .circmix_recycle(
    mu = mu, kappa = kappa, K = K, set_size = set_size, tau = tau
  )
  .rcircmix_slot_averaging(
    matrix(args$mu), matrix(0, nrow = length(args$mu), ncol = 1),
    args$K, args$set_size, args$kappa, args$tau
  )
}

#' @rdname mixture2p_dist
#' @export
rmixture2p <- function(n, mu = 0, kappa = 5, p_mem = 0.6, tau = 0, K = 3,
                       set_size = NULL, version = "simple") {
  version <- match.arg(version, names(.mixture2p_version_table))
  .check_mixture2p_args(kappa, p_mem, tau, K, set_size, version)
  .check_mixture2p_version_args(version, set_size, c(
    p_mem = !missing(p_mem), K = !missing(K), set_size = !is.null(set_size)
  ))
  n <- .n_draws(n)

  recycle <- function(x) rep_len(x, n)
  switch(version,
    simple = .rmixture2p_simple(
      recycle(mu), recycle(kappa), recycle(p_mem), recycle(tau)
    ),
    slot = .rmixture2p_simple(
      recycle(mu), recycle(kappa),
      pmin(1, recycle(K) / recycle(set_size)), recycle(tau)
    ),
    slot_averaging = .rmixture2p_slot_averaging(
      recycle(mu), recycle(kappa), recycle(K), recycle(set_size), recycle(tau)
    )
  )
}

#' @title Distribution functions for the three-parameter mixture model (mixture3p)
#'
#' @description Density, distribution, and random generation functions for the
#'   three-parameter mixture model with the location of `mu`, precision of
#'   memory representations `kappa`, probability of a target response `p_mem`,
#'   and probability of a non-target response `p_nt`. The capacity versions
#'   (`version = "slot"` and `"slot_averaging"`) replace `p_mem` and `p_nt` by
#'   the capacity `K` and `ptarget`, as [mixture3p()] does.
#'
#' @name mixture3p_dist
#' @inheritSection bmm_distributions Vector arguments
#'
#' @param x Vector of observed responses
#' @param n Number of observations to generate data for
#' @param mu Item locations in radians. A vector is one item set shared by
#'   every observation: the target first, then the non-targets. A matrix or
#'   data frame holds one item set per observation in each row: the target in
#'   the first column, then the row's non-targets, and `NA` past its set size,
#'   so rows can differ in set size. The rows are recycled to the number of
#'   observations. The random generation function draws the rows of one set
#'   size at a time, so with a fixed seed, moving a row can change which draw
#'   it gets. Before bmm 1.5.0 a matrix was read as one long item set. The
#'   number of locations of a row, or of a vector, before any `NA` padding is
#'   the set size the `"slot"` and `"slot_averaging"` versions use, so pass the
#'   target and every non-target of the trial: for a trial of a fitted model,
#'   the target followed by the first `set_size - 1` columns of `nt_features`.
#' @param kappa Vector of precision values. With `tau > 0` this is the
#'   concentration of the average trial, whose Fisher information `J(kappa)` is
#'   the mean of `J`. Under `"slot_averaging"` it is the precision of an item
#'   held in a single slot.
#' @param p_mem Vector of probabilities of a target response, i.e. `thetat` of
#'   a [mixture3p()] fit with `version = "simple"` on its native scale (see
#'   [native_parameters()]). Used by the `"simple"` version; the other versions
#'   derive the probability of a response from memory from `K` and the set size,
#'   and warn if `p_mem` is given.
#' @param p_nt Vector of probabilities of a non-target response, summed over
#'   the non-targets, which share it equally: `thetant` of a `"simple"` fit on
#'   its native scale. Unlike `ptarget`, `p_mem` and `p_nt` are not conditional
#'   on a response from memory. Used by the `"simple"` version, like `p_mem`.
#' @param tau Vector of scales for trial-to-trial variability in precision. The
#'   Fisher information `J` of a memory representation is drawn from
#'   `gamma(mean = J(kappa), scale = tau)`. `tau = 0`, the default, is constant
#'   precision. See [mixture3p()].
#' @param K Vector of memory capacities. Used by the `"slot"` and
#'   `"slot_averaging"` versions, which read each observation's set size as
#'   the number of locations in its item set in `mu` (the row's locations
#'   before the `NA` padding); `"simple"` ignores `K` and warns if it is given.
#' @param ptarget Vector of probabilities that a response from memory reports
#'   the target rather than a non-target. Used by the `"slot"` and
#'   `"slot_averaging"` versions; `"simple"` ignores it and warns if it is
#'   given.
#' @param version A character string selecting the storage model: `"simple"`,
#'   `"slot"` or `"slot_averaging"`. See [mixture3p()].
#' @param vp_nodes Number of quadrature nodes used when `tau > 0`; must be an
#'   odd number of at least 41. See [mixture2p()]. The random generation
#'   function needs no nodes: it draws `J` from its gamma distribution and then
#'   the response, which is exact.
#' @param log Logical; if `TRUE`, values are returned on the log scale. Pass
#'   it by name: in bmm 1.4 it was the sixth argument, which is now `tau`.
#'   Until bmm 1.6.0 a logical value in that position is still read as `log`,
#'   with a warning.
#'
#' @keywords distribution
#'
#' @references Bays, P. M., Catalao, R. F. G., & Husain, M. (2009). The
#'   precision of visual working memory is set by allocation of a shared
#'   resource. Journal of Vision, 9(10), Article 7.
#'
#'   van den Berg, R., Shin, H., Chou, W.-C., George, R., & Ma, W. J. (2012).
#'   Variability in encoding precision accounts for visual short-term memory
#'   limitations. PNAS, 109(22), 8780-8785.
#'
#'   Zhang, W., & Luck, S. J. (2008). Discrete fixed-resolution
#'   representations in visual working memory. Nature, 453(7192), 233-235.
#'
#' @return `dmixture3p` gives the density of the three-parameter mixture model,
#'   and `rmixture3p` gives the random generation function for the
#'   three-parameter mixture model.
#'
#' @export
#'
#' @examples
#' # generate random samples from the mixture3p model and overlay the density
#' r <- rmixture3p(10000, mu = c(0, 2, -1.5), kappa = 4, p_mem = 0.6, p_nt = 0.2)
#' x <- seq(-pi, pi, length.out = 10000)
#' d <- dmixture3p(x, mu = c(0, 2, -1.5), kappa = 4, p_mem = 0.6, p_nt = 0.2)
#' hist(r, breaks = 60, freq = FALSE, ylim = c(0, 0.9))
#' lines(x, d, type = "l", col = "red")
#'
#' # slot averaging: with 6 slots for 3 items each item holds two slots
#' d6 <- dmixture3p(x, mu = c(0, 2, -1.5), kappa = 4, K = 6, ptarget = 0.8,
#'                  version = "slot_averaging")
#' lines(x, d6, col = "blue")
#'
#' # item locations per trial: one row per trial, NA past its set size
#' locations <- rbind(c(0, 2, -1.5), c(1, -2, NA), c(-0.5, NA, NA))
#' y <- rmixture3p(3, mu = locations, kappa = 4, p_mem = 0.6, p_nt = 0.2)
#' dmixture3p(y, mu = locations, kappa = 4, p_mem = 0.6, p_nt = 0.2)
#'
dmixture3p <- function(x, mu = c(0, 2, -1.5), kappa = 5, p_mem = 0.6, p_nt = 0.2,
                       tau = 0, K = 3, ptarget = 0.75, version = "simple",
                       vp_nodes = 81L, log = FALSE) {
  if (isTRUE(tau) || isFALSE(tau)) {
    .warn_positional_log("dmixture3p", "x, mu, kappa, p_mem, p_nt", tau)
    log <- tau
    tau <- 0
  }
  version <- match.arg(version, names(.mixture3p_version_table))
  .check_mixture3p_args(kappa, p_mem, p_nt, tau, K, ptarget, version)
  .circmix_check_variable_precision(FALSE, vp_nodes)
  .check_mixture3p_version_args(version, c(
    p_mem = !missing(p_mem), p_nt = !missing(p_nt),
    K = !missing(K), ptarget = !missing(ptarget)
  ))
  items <- .circmix_item_rows(mu)
  # only the weights the version reads count towards the observations, as in
  # dmixture2p()
  args <- c(
    list(x = x, kappa = kappa, tau = tau),
    if (version == "simple") list(p_mem = p_mem, p_nt = p_nt) else list(K = K, ptarget = ptarget)
  )
  n <- do.call(.obs_length, c(args, list(rows = if (items$per_row) list(items$locations))))
  if (n == 0) {
    return(numeric(0))
  }

  args <- lapply(args, rep_len, n)
  density <- .circmix_by_set_size(items, n, function(idx, locations, dist) {
    set_size <- ncol(locations)
    cosd <- cos(args$x[idx] - locations)
    if (version == "slot_averaging") {
      return(.circmix_slot_averaging_ld(
        cosd, .mixture3p_swap_weights(args$ptarget[idx], set_size),
        args$K[idx], set_size, args$kappa[idx], args$tau[idx], vp_nodes
      ))
    }
    weights <- .mixture3p_row_weights(version, args, idx, set_size)
    .circmix_vp_ld(
      cosd, weights$logw, weights$logw_guess, args$kappa[idx], args$tau[idx], vp_nodes
    )
  })

  if (!log) {
    return(exp(density))
  }

  density
}

# the weights of the "simple" and "slot" versions for the observations idx,
# whose item sets all have set_size items
.mixture3p_row_weights <- function(version, args, idx, set_size) {
  if (version == "simple") {
    return(.mixture3p_marginal_weights(args$p_mem[idx], args$p_nt[idx], set_size, length(idx)))
  }
  .mixture3p_nested_weights(pmin(1, args$K[idx] / set_size), args$ptarget[idx], set_size)
}

.check_mixture3p_args <- function(kappa, p_mem, p_nt, tau, K, ptarget, version) {
  stopif(isTRUE(any(kappa < 0)), "kappa must be non-negative")
  stopif(isTRUE(any(tau < 0)), "tau must be non-negative")
  if (version == "simple") {
    stopif(isTRUE(any(p_mem < 0)), "p_mem must be larger than zero.")
    stopif(isTRUE(any(p_nt < 0)), "p_nt must be larger than zero.")
    stopif(isTRUE(any(p_mem + p_nt > 1)), "The sum of p_mem and p_nt must be smaller than one.")
    return(invisible())
  }
  stopif(isTRUE(any(K <= 0)), "K must be positive.")
  stopif(isTRUE(any(ptarget < 0 | ptarget > 1)), "ptarget must be between 0 and 1.")
}

.check_mixture3p_version_args <- function(version, supplied) {
  unused <- if (version == "simple") c("K", "ptarget") else c("p_mem", "p_nt")
  ignored <- intersect(unused, names(supplied)[supplied])
  warnif(
    length(ignored) > 0,
    "The '{version}' version of mixture3p ignores {collapse_comma(ignored)}."
  )
}

# the weights the exported functions take: marginal probabilities of a target
# and of a non-target response, with guessing taking the rest
.mixture3p_marginal_weights <- function(p_mem, p_nt, set_size, n) {
  p_mem <- rep_len(p_mem, n)
  p_nt <- rep_len(p_nt, n)
  logw <- matrix(log(p_mem), nrow = n)
  if (set_size > 1) {
    logw <- cbind(logw, matrix(log(p_nt) - log(set_size - 1), nrow = n, ncol = set_size - 1))
  }
  list(logw = logw, logw_guess = log1p(-p_mem - p_nt))
}

# the "simple" version fits a softmax over the components a trial actually has,
# with guessing as the reference category
.mixture3p_softmax_weights <- function(thetat, thetant, set_size) {
  n <- length(thetat)
  logw <- matrix(thetat, nrow = n)
  if (set_size > 1) {
    logw <- cbind(logw, matrix(thetant - log(set_size - 1), nrow = n, ncol = set_size - 1))
  }
  total <- matrixStats::rowLogSumExps(cbind(logw, 0))
  list(logw = logw - total, logw_guess = -total)
}

# which stored item is reported: the target with p_target and each non-target
# with an equal share of 1 - p_target; at set size 1 there is nothing to swap to
.mixture3p_swap_weights <- function(p_target, set_size) {
  n <- length(p_target)
  if (set_size == 1) {
    return(matrix(0, nrow = n, ncol = 1))
  }
  cbind(
    log(p_target),
    matrix(log1p(-p_target) - log(set_size - 1), nrow = n, ncol = set_size - 1)
  )
}

# the capacity versions separate storage from swapping: p_mem says how often a
# response comes from memory and p_target how often that memory is the target
.mixture3p_nested_weights <- function(p_mem, p_target, set_size) {
  list(
    logw = log(p_mem) + .mixture3p_swap_weights(p_target, set_size),
    logw_guess = log1p(-p_mem)
  )
}

# R twins of the mixture3p_*_core functions in mixture3p_functions.stan. nt holds the
# non-target locations padded to max_set_size - 1 and only the first
# set_size - 1 are read, so a trial never pays for components its set size does
# not have. At set size 1 there is no non-target component, which is why no
# constant prior has to pin the non-target weight there.
.dmixture3p_simple <- function(x, mu, kappa, thetat, thetant, set_size, nt, tau, nodes) {
  args <- .circmix_recycle(
    x = x, mu = mu, kappa = kappa, thetat = thetat, thetant = thetant, tau = tau
  )
  weights <- .mixture3p_softmax_weights(args$thetat, args$thetant, set_size)
  .circmix_vp_ld(
    .circmix_cos(args$x, args$mu, nt, set_size),
    weights$logw, weights$logw_guess, args$kappa, args$tau, nodes
  )
}

.dmixture3p_slot <- function(x, mu, kappa, K, p_target, set_size, nt, tau, nodes) {
  args <- .circmix_recycle(
    x = x, mu = mu, kappa = kappa, K = K, p_target = p_target, tau = tau
  )
  weights <- .mixture3p_nested_weights(
    pmin(1, args$K / set_size), args$p_target, set_size
  )
  .circmix_vp_ld(
    .circmix_cos(args$x, args$mu, nt, set_size),
    weights$logw, weights$logw_guess, args$kappa, args$tau, nodes
  )
}

# Which item is reported and how many slots it holds are independent, so the
# swap weights serve both slot counts and only the concentration differs.
.dmixture3p_slot_averaging <- function(x, mu, kappa, K, p_target, set_size, nt, tau, nodes) {
  args <- .circmix_recycle(
    x = x, mu = mu, kappa = kappa, K = K, p_target = p_target, tau = tau
  )
  .circmix_slot_averaging_ld(
    .circmix_cos(args$x, args$mu, nt, set_size),
    .mixture3p_swap_weights(args$p_target, set_size),
    args$K, set_size, args$kappa, args$tau, nodes
  )
}

.rmixture3p <- function(mu, nt, set_size, weights, kappa, tau) {
  .rcircmix(
    .circmix_locations(mu, nt, set_size), weights$logw, weights$logw_guess,
    kappa, tau
  )
}

.rmixture3p_slot_averaging <- function(mu, nt, set_size, kappa, K, p_target, tau) {
  args <- .circmix_recycle(mu = mu, kappa = kappa, K = K, p_target = p_target, tau = tau)
  .rcircmix_slot_averaging(
    .circmix_locations(args$mu, nt, set_size),
    .mixture3p_swap_weights(args$p_target, set_size),
    args$K, set_size, args$kappa, args$tau
  )
}

#' @rdname mixture3p_dist
#' @export
rmixture3p <- function(n, mu = c(0, 2, -1.5), kappa = 5, p_mem = 0.6, p_nt = 0.2,
                       tau = 0, K = 3, ptarget = 0.75, version = "simple") {
  version <- match.arg(version, names(.mixture3p_version_table))
  .check_mixture3p_args(kappa, p_mem, p_nt, tau, K, ptarget, version)
  .check_mixture3p_version_args(version, c(
    p_mem = !missing(p_mem), p_nt = !missing(p_nt),
    K = !missing(K), ptarget = !missing(ptarget)
  ))
  n <- .n_draws(n)
  items <- .circmix_item_rows(mu)

  args <- lapply(c(
    list(kappa = kappa, tau = tau),
    if (version == "simple") list(p_mem = p_mem, p_nt = p_nt) else list(K = K, ptarget = ptarget)
  ), rep_len, n)
  .circmix_by_set_size(items, n, function(idx, locations, dist) {
    set_size <- ncol(locations)
    if (version == "slot_averaging") {
      return(.rcircmix_slot_averaging(
        locations, .mixture3p_swap_weights(args$ptarget[idx], set_size),
        args$K[idx], set_size, args$kappa[idx], args$tau[idx]
      ))
    }
    weights <- .mixture3p_row_weights(version, args, idx, set_size)
    .rcircmix(locations, weights$logw, weights$logw_guess, args$kappa[idx], args$tau[idx])
  })
}

#' @title Distribution functions for the Interference Measurement Model (IMM)
#'
#' @description Density, distribution, and random generation functions for the
#'   interference measurement model with the location of `mu`, strength of cue-
#'   dependent activation `c`, strength of cue-independent activation `a`, the
#'   generalization gradient `s`, and the precision of memory representations
#'   `kappa`.
#'
#' @name IMMdist
#' @inheritSection bmm_distributions Vector arguments
#'
#' @param x Vector of observed responses
#' @param n Number of observations to generate data for
#' @param mu Item locations in radians. A vector is one item set shared by
#'   every observation: the target first, then the non-targets. A matrix or
#'   data frame holds one item set per observation in each row: the target in
#'   the first column, then the row's non-targets, and `NA` past its set size,
#'   so rows can differ in set size. The rows are recycled to the number of
#'   observations. The random generation function draws the rows of one set
#'   size at a time, so with a fixed seed, moving a row can change which draw
#'   it gets. Before bmm 1.5.0 a matrix was read as one long item set.
#' @param dist Distances of the items to the cued location, in the layout of
#'   `mu`: a vector for every observation, or a matrix or data frame of the
#'   shape of `mu` with `NA` in the same places. A vector beside a matrix `mu`
#'   holds for every row, so every row's set size must equal its length.
#' @param kappa Vector of precision values. With `tau > 0` this is the
#'   concentration of the average trial, whose Fisher information `J(kappa)` is
#'   the mean of `J`.
#' @param c Vector of strengths for cue-dependent activation
#' @param a Vector of strengths for cue-independent activation
#' @param s Vector of generalization gradients
#' @param b Vector of baseline activation
#' @param tau Vector of scales for trial-to-trial variability in precision. The
#'   Fisher information `J` of a memory representation is drawn from
#'   `gamma(mean = J(kappa), scale = tau)`. `tau = 0`, the default, is constant
#'   precision. See [imm()].
#' @param vp_nodes Number of quadrature nodes used when `tau > 0`; must be an
#'   odd number of at least 41. See [mixture2p()]. The random generation
#'   function needs no nodes: it draws `J` from its gamma distribution and then
#'   the response, which is exact.
#' @param log Logical; if `TRUE`, values are returned on the log scale. Pass
#'   it by name: in bmm 1.4 it was the ninth argument, which is now `tau`.
#'   Until bmm 1.6.0 a logical value in that position is still read as `log`,
#'   with a warning.
#'
#' @keywords distribution
#'
#' @references Oberauer, K., Stoneking, C., Wabersich, D., & Lin, H.-Y. (2017).
#'   Hierarchical Bayesian measurement models for continuous reproduction of
#'   visual features from working memory. Journal of Vision, 17(5), 11.
#'
#'   van den Berg, R., Shin, H., Chou, W.-C., George, R., & Ma, W. J. (2012).
#'   Variability in encoding precision accounts for visual short-term memory
#'   limitations. PNAS, 109(22), 8780-8785.
#'
#' @return `dimm` gives the density of the interference measurement model,
#'   and `rimm` gives the random generation function for the interference
#'   measurement model.
#'
#' @export
#'
#' @examples
#' # generate random samples from the imm and overlay the density
#' r <- rimm(10000,
#'   mu = c(0, 2, -1.5), dist = c(0, 0.5, 2),
#'   c = 5, a = 2, s = 2, b = 1, kappa = 4
#' )
#' x <- seq(-pi, pi, length.out = 10000)
#' d <- dimm(x,
#'   mu = c(0, 2, -1.5), dist = c(0, 0.5, 2),
#'   c = 5, a = 2, s = 2, b = 1, kappa = 4
#' )
#' hist(r, breaks = 60, freq = FALSE)
#' lines(x, d, type = "l", col = "red")
#'
dimm <- function(x, mu = c(0, 2, -1.5), dist = c(0, 0.5, 2),
                 c = 5, a = 2, b = 1, s = 2, kappa = 5, tau = 0,
                 vp_nodes = 81L, log = FALSE) {
  if (isTRUE(tau) || isFALSE(tau)) {
    .warn_positional_log("dimm", "x, mu, dist, c, a, b, s, kappa", tau)
    log <- tau
    tau <- 0
  }
  .check_imm_args(kappa, s, dist, tau)
  .circmix_check_variable_precision(FALSE, vp_nodes)
  items <- .circmix_item_dist(.circmix_item_rows(mu), dist)
  n <- .obs_length(x, c, a, b, s, kappa, tau, rows = if (items$per_row) list(items$locations))
  if (n == 0) {
    return(numeric(0))
  }

  args <- lapply(list(x = x, c = c, a = a, s = s, b = b, kappa = kappa, tau = tau), rep_len, n)
  density <- .circmix_by_set_size(items, n, function(idx, locations, dist) {
    weights <- .imm_item_weights(args$c[idx], args$a[idx], args$s[idx], args$b[idx], dist)
    .circmix_vp_ld(
      cos(args$x[idx] - locations), weights$logw, weights$logw_guess,
      args$kappa[idx], args$tau[idx], vp_nodes
    )
  })

  if (!log) {
    return(exp(density))
  }

  density
}

.check_imm_args <- function(kappa, s, dist, tau) {
  stopif(isTRUE(any(kappa < 0)), "kappa must be non-negative")
  stopif(isTRUE(any(s < 0)), "s must be non-negative")
  stopif(isTRUE(any(dist < 0)), "all distances have to be positive.")
  stopif(isTRUE(any(tau < 0)), "tau must be non-negative")
}

.log_sum2 <- function(x, y) {
  pmax(x, y) + log1p(exp(-abs(x - y)))
}

# Activation of every item, including the target at distance zero, weighed
# against the background; dist has one row of item distances per observation.
# Assembled on the log scale, which is the same quantity as
# c * exp(-s * d) + a without the intermediate exponentials.
.imm_item_weights <- function(c, a, s, b, dist) {
  logw <- .log_sum2(log(c) - s * dist, log(a))
  total <- matrixStats::rowLogSumExps(cbind(logw, log(b)))
  list(logw = logw - total, logw_guess = log(b) - total)
}

# As .imm_item_weights(), but for the reduced versions and with the non-target
# distances padded to max_set_size - 1. "abc" has no distance gradient at all,
# and "bsc" no cue-independent activation. Twin of the imm_*_core() functions in
# inst/stan_chunks/imm_functions.stan. The weights are a Luce choice over the
# activations of the target, the set_size - 1 active non-targets and the
# background b; that choice rule is the theory rather than a link, so the
# versions keep it and gain only variable precision. c, a, s and b reach the
# Stan likelihood on their natural scale, because brms applies the inverse link
# before calling it.
.imm_log_weights <- function(c, a, s, b, set_size, dist, version) {
  n <- length(c)
  log_c <- log(c)
  log_a <- log(a)

  logw <- matrix(
    if (version == "bsc") log_c else .log_sum2(log_c, log_a),
    nrow = n
  )
  for (j in seq_len(set_size - 1)) {
    logw <- cbind(logw, switch(version,
      abc = log_a,
      bsc = log_c - s * dist[j],
      .log_sum2(log_c - s * dist[j], log_a)
    ))
  }

  total <- matrixStats::rowLogSumExps(cbind(logw, log(b)))
  list(logw = logw - total, logw_guess = log(b) - total)
}

.dimm_version <- function(x, mu, kappa, c, a, s, b, set_size, nt, dist, tau,
                          nodes, version) {
  args <- .circmix_recycle(
    x = x, mu = mu, kappa = kappa, c = c, a = a %||% 1, s = s %||% 0,
    b = b, tau = tau
  )
  weights <- .imm_log_weights(
    args$c, args$a, args$s, args$b, set_size, dist, version
  )
  .circmix_vp_ld(
    .circmix_cos(args$x, args$mu, nt, set_size),
    weights$logw, weights$logw_guess, args$kappa, args$tau, nodes
  )
}

.rimm_version <- function(mu, kappa, c, a, s, b, set_size, nt, dist, tau,
                          version) {
  args <- .circmix_recycle(
    mu = mu, kappa = kappa, c = c, a = a %||% 1, s = s %||% 0, b = b, tau = tau
  )
  weights <- .imm_log_weights(
    args$c, args$a, args$s, args$b, set_size, dist, version
  )
  .rcircmix(
    .circmix_locations(args$mu, nt, set_size), weights$logw, weights$logw_guess,
    args$kappa, args$tau
  )
}

#' @rdname IMMdist
#' @export
rimm <- function(n, mu = c(0, 2, -1.5), dist = c(0, 0.5, 2),
                 c = 1, a = 0.2, b = 1, s = 2, kappa = 5, tau = 0) {
  .check_imm_args(kappa, s, dist, tau)
  n <- .n_draws(n)
  items <- .circmix_item_dist(.circmix_item_rows(mu), dist)

  args <- lapply(list(c = c, a = a, s = s, b = b, kappa = kappa, tau = tau), rep_len, n)
  .circmix_by_set_size(items, n, function(idx, locations, dist) {
    weights <- .imm_item_weights(args$c[idx], args$a[idx], args$s[idx], args$b[idx], dist)
    .rcircmix(locations, weights$logw, weights$logw_guess, args$kappa[idx], args$tau[idx])
  })
}

#' @title Distribution functions for the Memory Measurement Model (M3)
#'
#' @description Density and random generation functions for the memory
#'   measurement model. Please note that these functions are currently not
#'   vectorized.
#'
#' @name m3dist
#'
#' @param x Integer vector of length `K` where K is the number of response categories
#'   and each value is the number of observed responses per category
#' @param n Integer. Number of observations to generate data for
#' @param size The total number of observations in all categories
#' @param pars A named vector of parameters of the memory measurement model.
#'   Note: The fixed parameter `b` does not need to be provided - it will be
#'   automatically added from the model specification if missing.
#' @param m3_model A `bmmodel` object specifying the m3 model that densities or
#'   random samples should be generated for
#' @param act_funs A `bmmformula` object specifying the activation functions for
#'   the different response categories. This can be either:
#'   (1) Just the activation formulas (one for each response category), or
#'   (2) A full bmmformula including both activation formulas and other parameters.
#'   If a full formula is provided, only the formulas matching response categories
#'   will be extracted. The default will attempt to construct the standard
#'   activation functions for the "ss" and "cs" model version. For a custom m3
#'   model you need to specify the act_funs argument manually.
#' @param log Logical; if `TRUE` (default until bmm 1.6.0), values are returned on
#'   the log scale. From bmm 1.6.0 on the default is `FALSE`, as in base R
#'   and the other density functions of bmm. Pass `log` to get the same
#'   result in every version.
#' @param unpack Logical; if `TRUE` and `n = 1`, returns a named vector instead of
#'   a matrix. This allows automatic unpacking of response categories into separate
#'   columns when used with `dplyr::reframe()`. Default is `FALSE` for backward
#'   compatibility.
#' @param ... can be used to pass additional variables that are used in the
#'   activation functions, but not parameters of the model
#'
#' @keywords distribution
#'
#' @references Oberauer, K., & Lewandowsky, S. (2019). Simple measurement models
#'   for complex working-memory tasks. Psychological Review, 126(6), 880–932.
#'   https://doi.org/10.1037/rev0000159
#'
#' @return `dm3` gives the density of the memory measurement model, and `rm3`
#'   gives the random generation function for the memory measurement model.
#'
#' @examples
#' # Basic usage - b parameter is added automatically
#' model <- m3(
#'   resp_cats = c("corr", "other", "npl"),
#'   num_options = c(1, 4, 5),
#'   choice_rule = "simple",
#'   version = "ss"
#' )
#'
#' # No need to provide b parameter
#' dm3(x = c(20, 10, 10), pars = c(a = 1, c = 2), m3_model = model, log = TRUE)
#' rm3(n = 10, size = 100, pars = c(a = 1, c = 2), m3_model = model)
#'
#' # Can also use full formula (activation formulas are extracted automatically)
#' full_formula <- bmf(
#'   corr ~ b + a + c,
#'   other ~ b + a,
#'   npl ~ b,
#'   a ~ 1,
#'   c ~ 1
#' )
#' rm3(
#'   n = 10, size = 100, pars = c(a = 1, c = 2),
#'   m3_model = model, act_funs = full_formula
#' )
#'
#' \dontrun{
#' # Use with dplyr::reframe() for automatic unpacking into columns
#' library(dplyr)
#' library(tibble)
#' param_grid <- expand.grid(a = c(0.5, 1, 1.5), c = c(1, 2, 3))
#' 
#' simulated_data <- param_grid |>
#'   rowwise() |>
#'   reframe(
#'     a = a,
#'     c = c,
#'     # unpack=TRUE returns named vector; wrap in as_tibble_row for auto-unpacking
#'     as_tibble_row(rm3(
#'       n = 1, size = 100, pars = c(a = a, c = c),
#'       m3_model = model, unpack = TRUE
#'     ))
#'   )
#' # Result has columns: a, c, corr, other, npl
#' }
#' @export
dm3 <- function(x, pars, m3_model, act_funs = NULL,
                log = TRUE, ...) {
  probs <- .compute_m3_probability_vector(pars, m3_model, act_funs, ...)
  dmultinom(x, prob = probs, log = log)
}

#' @rdname m3dist
#' @export
rm3 <- function(n, size, pars, m3_model, act_funs = NULL, unpack = FALSE,
                ...) {
  probs <- .compute_m3_probability_vector(pars, m3_model, act_funs, ...)
  result <- t(rmultinom(n, size = size, prob = probs))

  # If unpack=TRUE and n=1, return named vector for automatic unpacking
  if (unpack && n == 1) {
    result_vec <- as.vector(result[1, ])
    names(result_vec) <- colnames(result)
    return(result_vec)
  }

  result
}

.compute_m3_probability_vector <-
  function(pars, m3_model, act_funs = NULL, ...) {
    pars <- c(pars, unlist(list(...)))

    # If act_funs is NULL, construct default activation functions
    if (is.null(act_funs)) {
      act_funs <- construct_m3_act_funs(m3_model, warnings = FALSE)
    }

    # Extract activation functions if full formula is provided
    if (inherits(act_funs, "bmmformula")) {
      resp_cats <- m3_model$resp_vars$resp_cats
      # Keep only formulas that match response categories
      act_funs_filtered <- act_funs[names(act_funs) %in% resp_cats]
      stopif(
        length(act_funs_filtered) == 0,
        "No activation formulas found in the provided formula. Expected formulas for: {collapse_comma(resp_cats)}"
      )
      act_funs <- act_funs_filtered
    }

    stopif(
      is_try_error(try(act_funs, silent = TRUE)),
      'No activation functions for version "custom" provided.
      Please pass activation functions for the different response categories
      using the "act_funs" argument.'
    )

    # Get required parameters from activation functions
    required_pars <- rhs_vars(act_funs)

    # Add fixed b parameter if not provided
    if ("b" %in% required_pars && !("b" %in% names(pars))) {
      b_value <- m3_model$fixed_parameters$b
      if (!is.null(b_value)) {
        pars <- c(pars, b = b_value)
      }
    }

    stopif(
      !identical(sort(required_pars), sort(names(pars))),
      'The names or number of parameters used in the activation functions mismatch the names or number
      of parameters ("pars") and additional arguments (i.e. ...) passed to the function.
      Required parameters: {collapse_comma(required_pars)}
      Provided parameters: {collapse_comma(names(pars))}'
    )

    acts <- sapply(act_funs, function(pform) eval(pform[[length(pform)]], envir = as.list(pars)))
    # act_funs come in the order of the formula, but num_options and the counts
    # in x follow resp_cats, and the arithmetic below matches them by position
    resp_cats <- m3_model$resp_vars$resp_cats
    missing_cats <- setdiff(resp_cats, names(acts))
    stopif(
      length(missing_cats) > 0,
      "No activation formula found for the response categories: {collapse_comma(missing_cats)}"
    )
    acts <- acts[resp_cats]

    num_options <- m3_num_options(m3_model)
    choice_rule <- tolower(m3_model$other_vars$choice_rule)
    if (choice_rule == "gaussian") {
      return(vapply(seq_along(acts), function(k) {
        exp(.m3_gauss_logp_r(k, as.list(acts), as.list(unname(num_options))))
      }, numeric(1)))
    }
    if (choice_rule == "softmax") acts <- exp(acts)
    acts <- acts * num_options
    acts / sum(acts)
  }

# Gaussian (Thurstonian) choice rule of m3: every option of category j draws
# evidence A_j + N(0, 1) and the largest wins, so with n_j options per category
#   P(k) = n_k E_z[ Phi(z)^(n_k - 1) prod_{j != k} Phi(z + A_k - A_j)^n_j ],
# z ~ N(0, 1), by Gauss-Hermite quadrature. Mirrors m3_gauss_logp_vec() in
# inst/stan_chunks/m3_gaussian_functions.stan. 40 nodes: against an integrate()
# reference |delta log P| is below 2e-5 where log P > -5 for categories with
# fewer than 30 options and 1.5e-4 with 30 options, and below 2e-5 down to
# log P = -20 (nothing measured below); maximum-likelihood estimates on pooled
# oberauer_lewandowsky_2019_e1 move by 2e-4 standard errors relative to 72
# nodes (|delta log P| <= 1e-6), at 40/72 of
# the cost per gradient. log Phi at the nodes is tabulated for the
# n_k - 1 competitors inside the chosen category, which sit at difference 0.
.m3_gauss_rule <- function() {
  gh <- .gh_rule(40L)
  list(nodes = gh$nodes, log_w = log(gh$weights),
       log_Phi = stats::pnorm(gh$nodes, log.p = TRUE))
}

# k: category index; A, n: lists of K equal-length vectors (activations and
# option counts). A category without options carries n = 0.0001 from
# check_data, so counts below 0.5 mean "absent", as in the Stan kernel; its
# own value is -100, which the formula multiplies by its zero indicator
.m3_gauss_logp_r <- function(k, A, n) {
  gh <- .m3_gauss_rule()
  Q <- length(gh$nodes)
  len <- length(A[[k]])
  out <- rep(-100, len)
  has <- which(n[[k]] >= 0.5)
  # one quadrature term per element and node; chunked so that draws x N x Q fits in memory
  for (idx in split(has, ceiling(seq_along(has) / 20000))) {
    terms <- matrix(gh$log_w, length(idx), Q, byrow = TRUE) + outer(n[[k]][idx] - 1, gh$log_Phi)
    for (j in setdiff(seq_along(A), k)) {
      act <- n[[j]][idx] >= 0.5
      if (!any(act)) next
      terms[act, ] <- terms[act, ] + n[[j]][idx][act] *
        stats::pnorm(outer(A[[k]][idx][act] - A[[j]][idx][act], gh$nodes, "+"), log.p = TRUE)
    }
    out[idx] <- log(n[[k]][idx]) + matrixStats::rowLogSumExps(terms)
  }
  out
}


#' @title Distribution functions for Multinomial Processing Tree (MPT) models
#'
#' @description Density and random generation functions for multinomial
#'   processing tree models specified with [mpt()]. Please note that these
#'   functions are currently not vectorized.
#'
#' @name mptdist
#'
#' @param x Integer vector of length `K`, where `K` is the number of response
#'   categories, giving the number of observed responses per category. If
#'   `x` is a named vector, its names are matched to the response categories
#'   and the vector is reordered accordingly; an unnamed vector is read in
#'   the order of the model's response categories,
#'   `mpt_model$resp_vars$resp_cats`, which is the order of the first tree
#'   given to [mpt()] ([mpt()] stores the branches of every tree in that
#'   order, whatever order they were written in). `rmpt()` returns its
#'   columns in the same order.
#' @param n Integer. Number of observations to generate data for.
#' @param size The total number of observations across all response categories.
#' @param pars A named vector or list with the values of at least the latent
#'   parameters appearing in the branch expressions of the selected tree, on
#'   the probability scale and strictly between 0 and 1, as for fixed
#'   parameters in [bmm()]. Values for parameters the tree does not use are
#'   ignored, so one vector can serve every tree of the model. Parameters of a
#'   simplex group must sum to 1.
#' @param mpt_model A `bmmodel` object created with [mpt()] specifying the
#'   model that densities or random samples should be generated for.
#' @param tree Character. For models with multiple trees, the name of the tree
#'   to compute probabilities for. Can be omitted for single-tree models.
#' @param covariates A named vector or list with the values of all covariates
#'   declared in the model that appear in the branch expressions of the
#'   selected tree.
#' @param log Logical; if `TRUE` (default until bmm 1.6.0), densities are returned
#'   on the log scale. From bmm 1.6.0 on the default is `FALSE`, as in base R
#'   and the other density functions of bmm. Pass `log` to get the same
#'   result in every version.
#' @param unpack Logical; if `TRUE` and `n = 1`, returns a named vector instead
#'   of a matrix. This allows automatic unpacking of response categories into
#'   separate columns when used with `dplyr::reframe()`. Default is `FALSE`.
#' @param ... can be used to pass additional values used in the branch
#'   expressions, as an alternative to the `covariates` argument.
#'
#' @note Unlike the densities of the circular models in this package (`dsdm()`,
#'   `dmixture2p()`, `dmixture3p()`, `dimm()`) and unlike [stats::dmultinom()],
#'   `dmpt()` returns the log density by default, as [dm3()] does. The default
#'   becomes `FALSE` in bmm 1.6.0, which matches them.
#'
#' @keywords distribution
#'
#' @references Batchelder, W. H., & Riefer, D. M. (1999). Theoretical and
#'   empirical review of multinomial process tree modeling. Psychonomic
#'   Bulletin & Review, 6(1), 57-86. https://doi.org/10.3758/BF03210812
#'
#' @return `dmpt` gives the multinomial density of a vector of response counts,
#'   and `rmpt` generates random response counts for the response categories.
#'
#' @examples
#' tree_target <- mpt_tree("target", list(
#'   old = "D + (1 - D) * g",
#'   new = "(1 - D) * (1 - g)"
#' ))
#' tree_lure <- mpt_tree("lure", list(
#'   old = "(1 - D) * g",
#'   new = "D + (1 - D) * (1 - g)"
#' ))
#' model <- mpt(list(tree_target, tree_lure), tree_id = "item_type")
#'
#' dmpt(
#'   x = c(35, 15), pars = c(D = 0.7, g = 0.5),
#'   mpt_model = model, tree = "target", log = TRUE
#' )
#' rmpt(
#'   n = 10, size = 50, pars = c(D = 0.7, g = 0.5),
#'   mpt_model = model, tree = "lure"
#' )
#' @export
dmpt <- function(x, pars, mpt_model, tree = NULL, log = TRUE,
                 covariates = NULL, ...) {
  probs <- .mpt_probability_vector(pars, mpt_model, tree, covariates, ...)

  if (!is.null(names(x))) {
    expected_cats <- names(probs)
    stopif(
      !identical(sort(names(x)), sort(expected_cats)),
      "The names of x must match the response categories. \\
      Expected categories: {collapse_comma(expected_cats)}"
    )
    x <- x[expected_cats]
  }

  dmultinom(x, prob = probs, log = log)
}

#' @rdname mptdist
#' @export
rmpt <- function(n, size, pars, mpt_model, tree = NULL, unpack = FALSE,
                 covariates = NULL, ...) {
  probs <- .mpt_probability_vector(pars, mpt_model, tree, covariates, ...)
  result <- t(rmultinom(n, size = size, prob = probs))
  colnames(result) <- names(probs)
  if (unpack && n == 1) result[1, ] else result
}

.mpt_probability_vector <- function(pars, mpt_model, tree = NULL,
                                    covariates = NULL, ...) {
  stopif(
    !inherits(mpt_model, "mpt"),
    "The mpt_model argument must be a bmmodel object created with mpt()."
  )
  trees <- mpt_model$other_vars$trees
  if (is.null(tree)) {
    stopif(
      length(trees) > 1,
      "The model has multiple trees ({collapse_comma(names(trees))}).
      Please select one with the tree argument."
    )
    tree <- names(trees)[1]
  }
  stopif(
    !tree %in% names(trees),
    "Unknown tree '{tree}'. The model contains: {collapse_comma(names(trees))}"
  )
  values <- c(as.list(pars), as.list(covariates), list(...))
  value_names <- names(values)[nzchar(names(values))]
  duplicated_names <- unique(value_names[duplicated(value_names)])
  stopif(
    length(duplicated_names) > 0,
    "The value(s) of {collapse_comma(duplicated_names)} are given more than \\
    once across pars, covariates and the further arguments. Please give each \\
    value once."
  )
  required <- .mpt_expr_vars(trees[[tree]])
  missing <- setdiff(required, names(values))
  stopif(
    length(missing) > 0,
    "The provided values do not cover the symbols used in the branch \\
    expressions of tree '{tree}'.
    Missing: {collapse_comma(missing)}
    Required: {collapse_comma(required)}
    Provided: {collapse_comma(names(values))}"
  )
  values <- values[required]

  par_values <- unlist(values[intersect(names(values), names(mpt_model$parameters))])
  outside <- par_values[par_values <= 0 | par_values >= 1]
  stopif(
    length(outside) > 0,
    "Parameter values must be probabilities strictly between 0 and 1. \\
    Provided: {paste(names(outside), '=', outside, collapse = ', ')}"
  )

  probs <- .mpt_eval_branches(trees[[tree]], values)
  warnif(
    abs(sum(probs) - 1) > 1e-6,
    "The branch probabilities of tree '{tree}' sum to {signif(sum(probs), 6)} \\
    instead of 1 for the provided values. Check the parameter values (e.g., \\
    simplex constraints) and covariates."
  )

  resp_cats <- mpt_model$resp_vars$resp_cats
  full_probs <- setNames(numeric(length(resp_cats)), resp_cats)
  full_probs[names(probs)] <- probs
  full_probs
}


#' @title Distribution function for the Diffusion Decision Model (`ddm`)
#'
#' @description
#'   Density and random generation function for the Diffusion Decision Model.
#'
#' @name ddm_dist
#'
#' @inheritSection bmm_distributions Vector arguments
#' @param rt Vector of response times for which the density should be returned
#' @param response Vector of responses for which the density should be returned
#' @param n Number of random samples to generate. Until bmm 1.6.0 at the
#'   earliest, `n = 1` with parameter vectors still gives one draw per
#'   element, and an `n` of length above 1 gives `length(n)` draws, each with
#'   a deprecation warning; pass the number of draws.
#' @param drift Drift rates of the ddm
#' @param bound Boundary separation of the ddm
#' @param ndt Non-decision time of the ddm
#' @param zr relative starting point of the ddm
#' @param log Logical; if `TRUE` (default until bmm 1.6.0), log-densities are
#'   returned. From bmm 1.6.0 on the default is `FALSE`, as in base R
#'   and the other density functions of bmm. Pass `log` to get the same
#'   result in every version.
#'
#' @keywords distribution
#'
#' @export
dddm <- function(rt, response, drift, bound, ndt, zr = 0.5, log = TRUE) {
  stopif(
    any(rt < 0),
    "Negative RTs are not allowed. Please check your rt variable."
  )

  if (!is.character(response)) {
    stopif(
      any(!response %in% c(0, 1)),
      "Invalid numeric responses. Numeric responses must be 0 (lower) or 1 (upper)."
    )
    response <- ifelse(response == 1, "upper", "lower")
  }

  stopif(
    any(!response %in% c("upper", "lower")),
    "Invalid responses. Pass a numeric vector with 0/1, or a character \\
    vector with 'upper' and 'lower'."
  )

  n <- .obs_length(rt, response, drift, bound, ndt, zr)
  if (n == 0L) return(numeric(0))
  bound <- rep_len(bound, n)
  zr <- rep_len(zr, n)
  out <- rtdists::ddiffusion(
    rt = rep_len(rt, n),
    response = rep_len(response, n),
    a = bound,
    v = rep_len(drift, n),
    t0 = rep_len(ndt, n),
    z = zr * bound
  )

  if (log) log(out) else out
}

#' @name ddm_dist
#' @export
rddm <- function(n, drift, bound, ndt, zr = 0.5) {
  # before bmm 1.5.0 rtdists read an n of length above 1 as its length, as
  # rnorm() does; the other samplers stopped on it
  if (length(n) > 1) {
    warn_deprecated(
      what = glue("rddm({.call_text(substitute(n), n)}, ...)"),
      with = glue("rddm({length(n)}, ...)"),
      since = "1.5.0",
      details = "`n` is the number of draws, a single number."
    )
    n <- length(n)
  }
  n_draws <- .n_draws(n)
  max_len <- max(lengths(list(drift, bound, ndt, zr)))
  # until 1.6.0, an n given as exactly 1 with parameter vectors still means one
  # draw per element, as before 1.5.0; a fraction such as 1.5 stopped then, so
  # it is read as rnorm() reads it, one draw
  if (n == 1 && max_len > 1) {
    # the warning quotes the call with the vector arguments as they were typed
    exprs <- list(drift = substitute(drift), bound = substitute(bound),
                  ndt = substitute(ndt), zr = substitute(zr))
    vectors <- lengths(list(drift, bound, ndt, zr)) > 1
    texts <- mapply(.call_text, exprs[vectors], list(drift, bound, ndt, zr)[vectors])
    args <- paste0(names(exprs)[vectors], " = ", texts, collapse = ", ")
    warn_deprecated(
      what = glue("rddm({.call_text(substitute(n), n)}, {args}, ...)"),
      with = glue("rddm({max_len}, {args}, ...)"),
      since = "1.5.0",
      details = "`n` is the number of draws; the parameters are recycled to it."
    )
    n_draws <- max_len
  }
  # rtdists::rdiffusion() cannot draw zero samples
  if (n_draws == 0) {
    return(data.frame(rt = numeric(0), response = numeric(0)))
  }

  bound <- rep_len(bound, n_draws)
  sim_data <- rtdists::rdiffusion(
    n = n_draws, a = bound, v = rep_len(drift, n_draws), t0 = rep_len(ndt, n_draws),
    z = rep_len(zr, n_draws) * bound
  )
  sim_data$response <- ifelse(sim_data$response == "upper", 1, 0)
  sim_data
}

# an argument as typed, for a deprecation warning: a long value passed
# literally, as do.call() passes it, is shown by its length, since its deparse
# can run to thousands of characters and warning.length would cut the
# suggestion off; typed code stays as typed, so the suggestion still runs
.call_text <- function(expr, value) {
  text <- gsub("\\s+", " ", deparse1(expr))
  if (!is.language(expr) && nchar(text) > 60) glue("<{length(value)} values>") else text
}

#' @title Distribution functions for the censored shifted Wald model (`cswald`)
#'
#' @name cswald_dist
#'
#' @description
#'   These functions provide the density, distribution, quantile, and random
#'   generation functions for the censored shifted Wald model: `cswald`.
#'   The random generation (`rcswald`) and distribution functions (`pcswald`,
#'   `qcswald`) use [rtdists::rdiffusion()], [rtdists::pdiffusion()], and
#'   [rtdists::qdiffusion()] internally for the `"crisk"` version, which is
#'   theoretically consistent since the censored shifted Wald model is an
#'   approximation to the Wiener diffusion model for tasks with high accuracy
#'   (few errors).
#'
#' @param rt A vector of response times in seconds for which the likelihood
#'   should be evaluated
#' @param response A vector of responses coded numerically: 0 = lower response,
#'   1 = upper response
#' @param n The number of random samples that should be generated
#' @param drift The drift rate
#' @param bound The boundary separation
#' @param ndt The non-decision time
#' @param zr The relative starting point (proportion of boundary separation).
#'   Default is `0.5` (unbiased). Values must be between 0 and 1.
#' @param s The diffusion constant - the standard deviation of the noise in the
#'   evidence accumulation process. Default is `s = 1`
#' @param version A character string specifying the version of the `cswald` for
#'   which the likelihood should be returned. Available versions are "simple"
#'   and "crisk", the default is "simple."
#' @param log A single logical value indicating if log-likelihoods should be
#'   returned. The default is `TRUE` until bmm 1.6.0 and `FALSE` from then on,
#'   as in base R and the other density functions of bmm. Pass `log` to get the
#'   same result in every version.
#'
#' @return
#'   - `dcswald()` returns a numeric vector of (log-)likelihoods.
#'   - `rcswald()` returns a data.frame with columns `rt` (response times) and
#'     `response` (1 = upper, 0 = lower).
#'   - `pcswald()` returns a numeric vector of (log-)probabilities.
#'   - `qcswald()` returns a numeric vector of quantiles (response times).
#'
#' @seealso [rtdists::rdiffusion()], [rtdists::pdiffusion()],
#'   [rtdists::qdiffusion()] for the underlying functions
#'
#' @keywords distribution
#'
#' @examples
#' dat <- rcswald(n = 1000, drift = 2, bound = 1, ndt = 0.3)
#' head(dat)
#' hist(dat$rt)
#' @export
dcswald <- function(rt, response, drift, bound, ndt, zr = 0.5, s = 1,
                    version = c("simple", "crisk"), log = TRUE) {
  .check_cswald_args(drift, bound, ndt, zr, s)
  version <- match.arg(version)

  stopif(
    any(rt - ndt <= 0),
    "Some reaction times are smaller than the non-decision time. \\
    You need to specify a non-decision time 'ndt' smaller than \\
    the shortest reaction time."
  )

  .dcswald(rt, response, drift, bound, ndt, zr, s, version, log)
}

.dcswald <- function(rt, response, drift, bound, ndt, zr, s, version, log) {
  rt_shifted <- rt - ndt
  # log_lik() on held-out data can meet ndt draws at or above rt. The Wald terms
  # return NaN there, so they are evaluated at a placeholder and overwritten
  started <- rt_shifted > 0
  rt_shifted[!started] <- 1
  # a bound at or below 0 has neither density nor survival; the Wald terms would
  # warn about log(bound) there, so they get a placeholder like rt does
  has_bound <- bound > 0
  bound[!has_bound] <- 1

  if (version == "simple") {
    log_ll <- .pwald(rt_shifted, drift = drift, bound = bound, s = s, lower.tail = FALSE, log.p = TRUE)
    ll1 <- .dwald(rt_shifted, drift = drift, bound = bound, s = s, log = TRUE)
  } else {
    log_ll <- .dwald(rt_shifted, drift = -drift, bound = bound * zr, s = s, log = TRUE) +
      .pwald(rt_shifted, drift = drift, bound = bound - bound * zr, s = s, lower.tail = FALSE, log.p = TRUE)
    ll1 <- .dwald(rt_shifted, drift = drift, bound = bound - bound * zr, s = s, log = TRUE) +
      .pwald(rt_shifted, drift = -drift, bound = bound * zr, s = s, lower.tail = FALSE, log.p = TRUE)
  }

  log_ll[response == 1] <- ll1[response == 1]

  # mirrors swald_lpdf and swald_lccdf: no density before ndt, but a censored
  # simple-version error there is certain, since no response can have arrived
  log_ll[!started] <- -Inf
  if (version == "simple") log_ll[!started & response == 0] <- 0
  log_ll[started & !has_bound] <- -Inf

  if (log) log_ll else exp(log_ll)
}

#' @rdname cswald_dist
#' @export
rcswald <- function(n, drift, bound, ndt, zr = 0.5, s = 1) {
  .check_cswald_args(drift, bound, ndt, zr, s)
  .rcswald(n, drift, bound, ndt, zr, s)
}

.rcswald <- function(n, drift, bound, ndt, zr, s) {
  out <- rtdists::rdiffusion(n = n, a = bound, v = drift, t0 = ndt, z = zr * bound, s = s)
  data.frame(rt = out$rt, response = as.numeric(out$response == "upper"))
}

#' @rdname cswald_dist
#' @param q A vector of quantiles (response times) at which to evaluate the CDF
#' @param lower.tail Logical; if `TRUE` (default), probabilities are P(RT <= q),
#'   otherwise P(RT > q)
#' @param log.p Logical; if `TRUE`, probabilities are returned on the log scale.
#'   Default is `FALSE`
#' @details
#'   **Cumulative Distribution Function (`pcswald`)**
#'
#'   For the `"simple"` version, the CDF is only defined for `response = 1`
#'   (correct responses), as errors are treated as censored observations. The
#'   CDF returns the probability that a correct response occurs by time `q`.
#'   For `response = 0`, `NA` is returned with a warning.
#'
#'   For the `"crisk"` version (competing risks), the CDF computes the defective
#'   cumulative distribution P(RT <= q, response = r), which is the probability
#'   of responding with the specified response by time `q`. This uses
#'
#'   [rtdists::pdiffusion()] internally for accurate computation.
#'
#'   **Quantile Function (`qcswald`)**
#'
#'   The quantile function returns the response time `q` such that
#'   P(RT <= q) = p. Similar to the CDF, for the `"simple"` version this is only

#'   defined for `response = 1`. For the `"crisk"` version, this uses
#'   [rtdists::qdiffusion()] internally.
#' @export
pcswald <- function(q, response, drift, bound, ndt, zr = 0.5, s = 1,
                    version = "simple", lower.tail = TRUE, log.p = FALSE) {
  .check_cswald_args(drift, bound, ndt, zr, s)
  q_shifted <- q - ndt
  p <- numeric(length(q))

  if (version == "simple") {
    warnif(
      any(response == 0),
      "CDF for response=0 is not well-defined in the 'simple' version. \\
        The simple version treats errors as censored observations. \\
        Returning NA for these values."
    )

    idx1 <- response == 1 & q_shifted > 0
    if (any(idx1)) {
      p[idx1] <- .pwald(q_shifted,
        drift = drift,
        bound = bound, s = s,
        lower.tail = TRUE, log.p = FALSE
      )[idx1]
    }

    p[response == 0] <- NA
  } else if (version == "crisk") {
    idx_valid <- q_shifted > 0
    if (any(idx_valid)) {
      p[idx_valid] <- rtdists::pdiffusion(
        q,
        response = ifelse(response == 1, "upper", "lower"),
        a = bound,
        v = drift,
        t0 = ndt,
        z = zr * bound,
        s = s
      )[idx_valid]
    }
  } else {
    stop2(
      "The version you specified is not valid. ",
      "Please choose between version = \"simple\" or \"crisk\"."
    )
  }

  if (!lower.tail) {
    p <- 1 - p
  }

  if (log.p) {
    p <- log(p)
  }

  p
}

#' @rdname cswald_dist
#' @param p A vector of probabilities for which to compute quantiles
#' @export
qcswald <- function(p, response, drift, bound, ndt, zr = 0.5, s = 1,
                    version = "simple", lower.tail = TRUE, log.p = FALSE) {
  .check_cswald_args(drift, bound, ndt, zr, s)

  if (log.p) {
    p <- exp(p)
  }

  if (!lower.tail) {
    p <- 1 - p
  }

  stopif(any(p < 0 | p > 1, na.rm = TRUE), "Probabilities must be between 0 and 1.")
  n <- length(p)
  ndt <- rep(ndt, length.out = n)
  drift <- rep(drift, length.out = n)
  bound <- rep(bound, length.out = n)
  s <- rep(s, length.out = n)
  response <- rep(response, length.out = n)
  q <- ndt # default


  if (version == "simple") {
    warnif(
      any(response == 0),
      "Quantile for response=0 is not well-defined in the 'simple' version. \\
      The simple version treats errors as censored observations. \\
      Returning NA for these values."
    )

    q[p >= 1] <- Inf
    # adaptive upper bound based on expected RT (mean of Wald ~ bound/drift)
    # use 20x the expected RT as upper bound, with minimum of 10 seconds
    expected_rt <- bound / max(abs(drift), 0.01)
    upper_bound <- ndt + max(10, 20 * expected_rt)

    idx1 <- which(response == 1)
    for (i in idx1) {
      q[i] <- stats::uniroot(
        function(x) {
          .pwald(x - ndt[i], drift[i], bound[i], s[i],
            lower.tail = TRUE, log.p = FALSE
          ) - p[i]
        },
        interval = c(ndt[i] + 1e-10, upper_bound[i]),
        extendInt = "upX"
      )$root
    }

    q[response == 0] <- NA
  } else if (version == "crisk") {
    q <- rtdists::qdiffusion(
      p,
      response = ifelse(response == 1, "upper", "lower"),
      a = bound,
      v = drift,
      t0 = ndt,
      z = zr * bound,
      s = s
    )
  } else {
    stop2(
      "The version you specified is not valid. ",
      "Please choose between version = \"simple\" or \"crisk\"."
    )
  }

  q
}

.check_cswald_args <- function(drift, bound, ndt, zr, s) {
  stopif(
    any(bound <= 0),
    "Values for the boundary separation 'bound' must be positive."
  )
  stopif(
    any(ndt <= 0),
    "Values for the non-decision time 'ndt' must be positive."
  )
  stopif(
    any(zr <= 0) || any(zr >= 1),
    "Values for the relative starting point 'zr' must be between 0 and 1"
  )
  stopif(
    any(s <= 0),
    "Values for diffusion constant 's' must be positive."
  )
}


# NaN (or NA, for rt < 0) here; .dcswald() guards by substituting a
# placeholder rt before calling in and overwriting the result by
# version/response afterward, rather than guarding rt <= 0 in here directly
.dwald <- function(rt, drift, bound, s, log = TRUE) {
  log_d <- log(bound) - 0.5 * log(2 * pi * rt^3) - log(s) -
    (bound - drift * rt)^2 / (2 * s^2 * rt)
  if (log) log_d else exp(log_d)
}

# Stable log-space helpers mirroring the Stan functions of the same name. The
# naive forms log(1 - exp(x)) and log(exp(a) - exp(b)) cancel catastrophically
# near their boundaries, returning NaN/-Inf where the stable forms stay finite.
log1m_exp <- function(x) {
  ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x)))
}

log_diff_exp <- function(a, b) {
  a + log1m_exp(b - a)
}

# elementwise over two vectors; two -Inf terms give -Inf, not the NaN of
# -Inf - -Inf
log_sum_exp <- function(a, b) {
  m <- pmax(a, b)
  ifelse(m == -Inf, -Inf, m + log1p(exp(-abs(a - b))))
}

# count * log_prob, treating a zero count as contributing nothing even when the
# log probability is -Inf. The R counterpart of the `if (y > 0)` guards Stan
# likelihoods use to keep 0 * -Inf from becoming NaN. Both arguments are
# recycled first because ifelse() returns the length of its test, which would
# otherwise collapse a vector of posterior draws to a scalar count's length.
times_nonzero <- function(count, log_prob) {
  n <- max(length(count), length(log_prob))
  count <- rep_len(count, n)
  ifelse(count == 0, 0, count * rep_len(log_prob, n))
}

# NaN (or NA, for rt < 0) here; .dcswald() guards by substituting a
# placeholder rt before calling in and overwriting the result by
# version/response afterward, rather than guarding rt <= 0 in here directly
.pwald <- function(rt, drift, bound, s, lower.tail = TRUE, log.p = TRUE) {
  z1 <- (drift * rt - bound) / (s * sqrt(rt))
  z2 <- -(drift * rt + bound) / (s * sqrt(rt))
  logE <- (2 * drift * bound) / (s^2)

  a2 <- logE + pnorm(z2, log.p = TRUE)

  if (lower.tail) {
    a1 <- pnorm(z1, log.p = TRUE)
    log_p <- apply(cbind(a1, a2), 1, matrixStats::logSumExp)
  } else {
    # log-survival via log_diff_exp mirrors Stan's swald_lccdf, staying finite in
    # the upper tail where log(1 - exp(cdf)) would cancel to NaN/-Inf
    log_p <- log_diff_exp(pnorm(z1, lower.tail = FALSE, log.p = TRUE), a2)
  }

  if (log.p) log_p else exp(log_p)
}

# The Stan survivor (cswald_helper_functions.stan) differs from .pwald() for the
# gradient. It works in probability space, because Phi's derivative is the
# normal density, whereas std_normal_lcdf's gradient is an approximation with
# relative error up to ~1e-4. exp(log_c) * Phi(z2) <= Phi(-z1) <= 1, so the exp
# cannot overflow. Below 1e-300 (z < ~-37.0) it switches to the log-space
# lcdf, because the reverse pass multiplies an adjoint by 1 / p, which
# overflows once p nears 1e-308. In swald_log_surv_vec() the fmax/fmin clamps
# are required: without them a log(0) or exp(Inf) in an element the loop
# recomputes still injects NaN adjoints into the shared parameters.


# Sampling distribution of the two RT summaries of n trials.
# W = k4 / n + 2 VRT^2 / (n - 1); mean_rt given var_rt is normal with mean
# MRT + slope * (var_rt - VRT) and sd, so that Var(mean_rt) = VRT / n and
# Cov(mean_rt, var_rt) = k3 / n are exact. k3 = k4 = 0 (normal RTs) gives the
# independent normal and scaled chi-square terms.
.ez_rt_terms <- function(VRT, k3, k4, n_trials) {
  W <- k4 / n_trials + 2 * VRT^2 / (n_trials - 1)
  shape <- VRT^2 / W
  cov_mean_var <- k3 / n_trials
  list(
    shape = shape,
    rate = shape / VRT,
    slope = cov_mean_var / W,
    sd = sqrt(VRT / n_trials - cov_mean_var^2 / W)
  )
}


#' @title Distribution functions for the EZ-Diffusion Model (ezdm)
#'
#' @description Density and random generation functions for the EZ-Diffusion
#'   Model. The model operates on aggregated data: mean
#'   reaction time, variance of reaction time, and number of responses to the
#'   upper boundary.
#'
#' @name ezdm_dist
#' @inheritSection bmm_distributions Vector arguments
#'
#' @param mean_rt Observed mean reaction time(s) in seconds. For version
#'   "3par", a numeric vector or single value. For version "4par", either a
#'   vector of length 2, `c(mean_rt_upper, mean_rt_lower)`, for one
#'   observation, or a matrix with 2 columns and one row per observation. A
#'   vector is recycled as one observation, also when `var_rt` is a matrix. A
#'   data frame is read as the matrix of its rows. For no observations, pass
#'   a matrix with zero rows and 2 columns; an empty vector stops.
#' @param var_rt Observed variance of reaction times in seconds^2. For version
#'   "3par", a numeric vector or single value. For version "4par", either a
#'   vector of length 2, `c(var_rt_upper, var_rt_lower)`, for one observation,
#'   or a matrix with 2 columns and one row per observation. A vector is
#'   recycled as one observation, also when `mean_rt` is a matrix. A data
#'   frame is read as the matrix of its rows. For no observations, pass a
#'   matrix with zero rows and 2 columns; an empty vector stops.
#' @param n_upper Number of responses to the upper boundary
#' @param n_trials Total number of trials
#' @param drift Drift rate (evidence accumulation rate; can be positive or negative
#'   for below-chance performance).
#' @param bound Boundary separation (distance between decision thresholds).
#' @param ndt Non-decision time (seconds).
#' @param zr Relative starting point (0 to 1). Only used for version "4par".
#' @param s Diffusion constant (standard deviation of noise), default = 1.
#' @param version Character; either "3par" (default) or "4par"
#' @param n Number of samples to generate
#' @param log Logical; if `TRUE` (default until bmm 1.6.0), values are returned on
#'   the log scale. From bmm 1.6.0 on the default is `FALSE`, as in base R
#'   and the other density functions of bmm. Pass `log` to get the same
#'   result in every version.
#'
#' @keywords distribution
#'
#' @references
#' Wagenmakers, E.-J., Van Der Maas, H. L. J., & Grasman, R. P. P. P. (2007).
#'   An EZ-diffusion model for response time and accuracy. Psychonomic Bulletin
#'   & Review, 14(1), 3-22.
#'
#' Chávez De la Peña, A. F., & Vandekerckhove, J. (2025). An EZ Bayesian
#'   hierarchical drift diffusion model for response time and accuracy.
#'   Psychonomic Bulletin & Review.
#'
#' @details The number of upper-boundary responses is binomial. The two RT
#'   summaries follow the joint sampling distribution of the mean and the
#'   variance of `n` independent decision times, matched to the exact first four
#'   cumulants of the first-passage time. Writing \eqn{\mathrm{MDT}} and
#'   \eqn{\mathrm{VRT}} for its mean and variance and \eqn{\kappa_3},
#'   \eqn{\kappa_4} for its third and fourth cumulants, and
#'   \eqn{W = \kappa_4 / n + 2\,\mathrm{VRT}^2 / (n - 1)} for the exact variance
#'   of the sample variance,
#'   \deqn{\mathrm{var\_rt} \sim \mathrm{Gamma}(\mathrm{VRT}^2 / W, \mathrm{VRT} / W),}
#'   \deqn{\mathrm{mean\_rt} \mid \mathrm{var\_rt} \sim N\left(\mathrm{ndt} + \mathrm{MDT} + \frac{\kappa_3 / n}{W}(\mathrm{var\_rt} - \mathrm{VRT}),\ \sqrt{\mathrm{VRT} / n - (\kappa_3 / n)^2 / W}\right),}
#'   so that \eqn{\mathrm{Var}(\mathrm{mean\_rt}) = \mathrm{VRT} / n} and
#'   \eqn{\mathrm{Cov}(\mathrm{mean\_rt}, \mathrm{var\_rt}) = \kappa_3 / n} are
#'   exact. Decision times are right-skewed (with a symmetric start point their
#'   kurtosis is 8.8 at zero drift and falls towards 3 as drift grows), so the
#'   older form that assumes normal reaction times — independent normal and
#'   scaled chi-square
#'   \eqn{\mathrm{Gamma}((n - 1)/2, (n - 1)/(2\,\mathrm{VRT}))} terms —
#'   understates the sampling variance of `var_rt` by a factor of
#'   \eqn{1 + (\mathrm{kurtosis} - 3)(n - 1)/(2n)}: about 3.8 with 100 trials
#'   per cell and 3.5 to 3.6 with 10, less at accuracies above .95. With an
#'   asymmetric start point in version `"4par"` it is more at the boundary
#'   nearer the start point (up to 5.7 for `zr` between .3 and .7) and less at
#'   the other. It also ignores a correlation of about 0.7 between the
#'   two statistics, making posteriors too narrow. The terms above reduce to it when \eqn{\kappa_3 = \kappa_4 = 0}.
#'
#'   For version `"3par"` the start point is symmetric, so the decision time is
#'   independent of which boundary is hit and all `n_trials` responses inform
#'   one set of cumulants. For version `"4par"` the two boundaries have
#'   different decision-time distributions, so each is given its own summaries
#'   and its own response count. A boundary reached fewer than twice has no
#'   sample variance, and one whose summaries are `NA` has nothing to evaluate;
#'   `dezdm()` lets either contribute only through the binomial term.
#'   `rezdm()` and `ezdm_summary_stats()` code such summaries as `NA`, and
#'   `bmm()` keeps these cells: it replaces the summaries of such a boundary
#'   with a placeholder that the likelihood never reads, so the response
#'   counts still inform the fit. The per-boundary formulas condition on the
#'   realised counts, which are themselves random.
#'
#'   The two additional cumulants cost sampling time. In two simulated designs
#'   (30 subjects with 200 or 250 trials, 3 seeds each, one machine) a gradient
#'   of the whole model took 1.3 times as long as with the older form for
#'   version `"3par"` and 1.9 times for version `"4par"`. The likelihood alone
#'   took 1.5 to 2.0 and 1.7 to 2.5 times as long, most where accuracy is near
#'   chance, so the ratio grows with the number of cells.
#'
#'   Simulated `mean_rt` is not truncated at `ndt`. When a summary rests on few
#'   responses (a handful of trials in version `"3par"`, or a rarely reached
#'   boundary in version `"4par"`, whatever `n_trials` is), `rezdm()` can
#'   return `mean_rt` below `ndt` or even `mean_rt <= 0`. `bmm()` rejects
#'   only the non-positive mean RTs; drop those rows before fitting. Values
#'   below `ndt` are valid draws.
#'
#' @return `dezdm` gives the log-density of the observed summary statistics
#'   under the EZDM, and `rezdm` generates random summary statistics from the
#'   implied sampling distributions.
#'
#' @export
#'
#' @examples
#' # 3-parameter version (single observation)
#' dezdm(
#'   mean_rt = 0.5, var_rt = 0.02, n_upper = 80, n_trials = 100,
#'   drift = 2, bound = 1.5, ndt = 0.3, log = TRUE
#' )
#'
#' # 3-parameter version (vectorized)
#' dezdm(
#'   mean_rt = c(0.5, 0.55), var_rt = c(0.02, 0.025),
#'   n_upper = c(80, 75), n_trials = c(100, 100),
#'   drift = 2, bound = 1.5, ndt = 0.3, log = TRUE
#' )
#'
#' # 4-parameter version (single observation)
#' dezdm(
#'   mean_rt = c(0.45, 0.55), var_rt = c(0.018, 0.025),
#'   n_upper = 80, n_trials = 100,
#'   drift = 2, bound = 1.5, ndt = 0.3, zr = 0.55, version = "4par", log = TRUE
#' )
#'
#' # generate random summary statistics
#' rezdm(n = 100, n_trials = 100, drift = 2, bound = 1.5, ndt = 0.3)
#' rezdm(
#'   n = 100, n_trials = 100, drift = 2, bound = 1.5, ndt = 0.3,
#'   zr = 0.55, version = "4par"
#' )
#'
dezdm <- function(mean_rt, var_rt, n_upper, n_trials,
                  drift, bound, ndt, zr = 0.5, s = 1,
                  version = c("3par", "4par"), log = TRUE) {
  version <- match.arg(version)

  .check_ezdm_args(bound, ndt, s, zr, n_trials, version)

  if (version == "4par") {
    # a data frame is read as the matrix of its rows, as counts are; a
    # data-frame var_rt beside a matrix mean_rt ran so before bmm 1.5.0
    if (is.data.frame(mean_rt)) mean_rt <- as.matrix(mean_rt)
    if (is.data.frame(var_rt)) var_rt <- as.matrix(var_rt)
    empty_vector <- function(x) !is.matrix(x) && length(x) == 0
    stopif(
      empty_vector(mean_rt) || empty_vector(var_rt),
      "mean_rt or var_rt is an empty vector, but a vector of the upper and lower \\
      summaries is one observation. For no observations, pass matrices with zero \\
      rows and 2 columns."
    )
    # any other object of length 2 is one observation; a 2 x 1 var_rt beside
    # a vector mean_rt ran so before bmm 1.5.0
    is_pair <- function(x) (is.matrix(x) && ncol(x) == 2) || length(x) == 2
    stopif(
      !is_pair(mean_rt) || !is_pair(var_rt),
      "mean_rt and var_rt must be length 2 (one observation) or matrices with 2 columns"
    )
    # a vector holds the upper and lower summaries of one observation, so it
    # recycles as one row beside a matrix
    mean_rt <- matrix(mean_rt, ncol = 2)
    var_rt <- matrix(var_rt, ncol = 2)
  } else {
    # one mean_rt and one var_rt per observation: a matrix is read element by
    # element and the result is a plain vector, as before bmm 1.5.0
    mean_rt <- as.vector(mean_rt)
    var_rt <- as.vector(var_rt)
  }

  # zr is not a parameter of version "3par", so it does not set the length there
  n <- if (version == "4par") {
    .obs_length(n_upper, n_trials, drift, bound, ndt, s, zr, rows = list(mean_rt, var_rt))
  } else {
    .obs_length(n_upper, n_trials, drift, bound, ndt, s, rows = list(mean_rt, var_rt))
  }
  if (n == 0L) {
    return(numeric(0))
  }

  # the count checks compare recycled vectors, so that lengths that are not
  # multiples of each other recycle silently, as the contract requires
  n_upper <- rep_len(n_upper, n)
  n_trials <- rep_len(n_trials, n)
  stopif(isTRUE(any(n_upper < 0)), "n_upper cannot be negative")
  stopif(isTRUE(any(n_upper > n_trials)), "n_upper cannot exceed n_trials")
  stopif(
    isTRUE(any(n_upper != round(n_upper) | n_trials != round(n_trials))),
    "n_upper and n_trials must be whole numbers"
  )

  mean_rt <- .recycle_obs(mean_rt, n)
  var_rt <- .recycle_obs(var_rt, n)
  drift <- rep_len(drift, n)
  bound <- rep_len(bound, n)
  ndt <- rep_len(ndt, n)
  s <- rep_len(s, n)
  ll <- if (version == "4par") {
    .dezdm_4par(mean_rt, var_rt, n_upper, n_trials, drift, bound, ndt, rep_len(zr, n), s)
  } else {
    .dezdm_3par(mean_rt, var_rt, n_upper, n_trials, drift, bound, ndt, s)
  }

  if (!log) {
    return(exp(ll))
  }
  ll
}

#' @rdname ezdm_dist
#' @export
rezdm <- function(n, n_trials, drift, bound, ndt, zr = 0.5, s = 1,
                  version = c("3par", "4par")) {
  version <- match.arg(version)

  .check_ezdm_args(bound, ndt, s, zr, n_trials, version)
  n <- .n_draws(n)

  if (version == "4par") {
    .rezdm_4par(n, n_trials, drift, bound, ndt, zr, s)
  } else {
    .rezdm_3par(n, n_trials, drift, bound, ndt, s)
  }
}

.check_ezdm_args <- function(bound, ndt, s, zr, n_trials, version) {
  stopif(isTRUE(any(bound <= 0)), "bound must be positive")
  stopif(isTRUE(any(ndt <= 0)), "ndt must be positive")
  stopif(isTRUE(any(s <= 0)), "s must be positive")
  stopif(isTRUE(any(n_trials <= 2)), "n_trials must be larger than 2")
  stopif(
    version == "4par" && isTRUE(any(zr <= 0 | zr >= 1)),
    "zr must be between 0 and 1"
  )
}

# Internal: 3par density; dezdm() has recycled every argument to one length
.dezdm_3par <- function(mean_rt, var_rt, n_upper, n_trials,
                        drift, bound, ndt, s) {
  # a symmetric start point makes the decision time independent of the boundary
  # hit, so all n_trials responses inform one set of cumulants
  moments <- .ezdm_moments_3par(drift, bound, s)
  rt <- .ez_rt_terms(moments$VRT, moments$k3, moments$k4, n_trials)

  # with a symmetric start point logit(pC) = drift * bound / s^2 exactly
  .ez_binomial_logit(n_upper, n_trials, drift * bound / s^2) +
    stats::dgamma(var_rt, shape = rt$shape, rate = rt$rate, log = TRUE) +
    stats::dnorm(mean_rt,
      mean = ndt + moments$MDT + rt$slope * (var_rt - moments$VRT),
      sd = rt$sd, log = TRUE
    )
}

# Internal: 4par density; dezdm() has recycled every argument to one length,
# mean_rt and var_rt to matrices with the upper and lower summaries as columns
.dezdm_4par <- function(mean_rt, var_rt, n_upper, n_trials,
                        drift, bound, ndt, zr, s) {
  mean_rt_upper <- mean_rt[, 1]
  mean_rt_lower <- mean_rt[, 2]
  var_rt_upper <- var_rt[, 1]
  var_rt_lower <- var_rt[, 2]

  n_lower <- n_trials - n_upper
  moments <- .ezdm_moments_4par(drift, bound, zr, s)
  ll <- .ez_binomial_logit(
    n_upper, n_trials,
    .ezdm_logit_pc(zr * bound, (1 - zr) * bound, drift / s^2)
  )

  # a boundary with fewer than two responses has no sample variance, and one
  # with NA summaries has nothing to evaluate; either contributes only through
  # the binomial term
  boundary_ll <- function(valid, mean_rt, var_rt, n_boundary, MDT, VRT, k3, k4) {
    rt <- .ez_rt_terms(VRT[valid], k3[valid], k4[valid], n_boundary[valid])
    stats::dgamma(var_rt[valid], shape = rt$shape, rate = rt$rate, log = TRUE) +
      stats::dnorm(mean_rt[valid],
        mean = ndt[valid] + MDT[valid] + rt$slope * (var_rt[valid] - VRT[valid]),
        sd = rt$sd, log = TRUE
      )
  }

  upper_valid <- n_upper >= 2 & !is.na(mean_rt_upper) & !is.na(var_rt_upper)
  if (any(upper_valid)) {
    ll[upper_valid] <- ll[upper_valid] + boundary_ll(
      upper_valid, mean_rt_upper, var_rt_upper, n_upper,
      moments$mdt_upper, moments$vrt_upper, moments$k3_upper, moments$k4_upper
    )
  }

  lower_valid <- n_lower >= 2 & !is.na(mean_rt_lower) & !is.na(var_rt_lower)
  if (any(lower_valid)) {
    ll[lower_valid] <- ll[lower_valid] + boundary_ll(
      lower_valid, mean_rt_lower, var_rt_lower, n_lower,
      moments$mdt_lower, moments$vrt_lower, moments$k3_lower, moments$k4_lower
    )
  }

  ll
}


# Internal: 3par random generation. Draws from the same sampling distribution
# dezdm() evaluates: var_rt from the moment-matched Gamma, then mean_rt from the
# normal conditional on it. mean_rt is not truncated at ndt -- values below it
# occur only at the smallest trial counts, and truncating would sample from
# something the density does not evaluate.
.rezdm_3par <- function(n, n_trials, drift, bound, ndt, s) {
  # recycle arguments to common size for vectorization
  n_trials <- rep_len(n_trials, n)
  drift <- rep_len(drift, n)
  bound <- rep_len(bound, n)
  ndt <- rep_len(ndt, n)
  s <- rep_len(s, n)

  moments <- .ezdm_moments_3par(drift, bound, s)
  rt <- .ez_rt_terms(moments$VRT, moments$k3, moments$k4, n_trials)

  var_rt <- stats::rgamma(n, shape = rt$shape, rate = rt$rate)
  mean_rt <- stats::rnorm(n,
    mean = ndt + moments$MDT + rt$slope * (var_rt - moments$VRT),
    sd = rt$sd
  )

  data.frame(
    mean_rt = mean_rt,
    var_rt = var_rt,
    n_upper = stats::rbinom(n, size = n_trials, prob = moments$pC),
    n_trials = n_trials
  )
}

# Internal: 4par random generation
.rezdm_4par <- function(n, n_trials, drift, bound, ndt, zr, s) {
  # recycle arguments to common size for vectorization
  n_trials <- rep_len(n_trials, n)
  drift <- rep_len(drift, n)
  bound <- rep_len(bound, n)
  ndt <- rep_len(ndt, n)
  zr <- rep_len(zr, n)
  s <- rep_len(s, n)

  moments <- .ezdm_moments_4par(drift, bound, zr, s)

  n_upper <- stats::rbinom(n, size = n_trials, prob = moments$pC)
  upper <- .rezdm_boundary_stats(
    n_upper, moments$mdt_upper, moments$vrt_upper,
    moments$k3_upper, moments$k4_upper, ndt
  )
  lower <- .rezdm_boundary_stats(
    n_trials - n_upper, moments$mdt_lower, moments$vrt_lower,
    moments$k3_lower, moments$k4_lower, ndt
  )

  data.frame(
    mean_rt_upper = upper$mean_rt,
    mean_rt_lower = lower$mean_rt,
    var_rt_upper = upper$var_rt,
    var_rt_lower = lower$var_rt,
    n_upper = n_upper,
    n_trials = n_trials
  )
}

# Binomial log density on the logit scale, which keeps log(1 - pC) where pC
# itself rounds to 1; matches binomial_logit_lpmf in the Stan likelihoods
.ez_binomial_logit <- function(n_upper, n_trials, logit_pc) {
  lchoose(n_trials, n_upper) +
    n_upper * stats::plogis(logit_pc, log.p = TRUE) +
    (n_trials - n_upper) * stats::plogis(-logit_pc, log.p = TRUE)
}

# Sample mean and variance of one boundary's RTs; both are undefined (NA)
# where fewer than 2 responses reached that boundary
.rezdm_boundary_stats <- function(n_k, mdt, vrt, k3, k4, ndt) {
  mean_rt <- var_rt <- rep(NA_real_, length(n_k))
  ok <- n_k >= 2
  if (any(ok)) {
    rt <- .ez_rt_terms(vrt[ok], k3[ok], k4[ok], n_k[ok])
    var_rt[ok] <- stats::rgamma(sum(ok), shape = rt$shape, rate = rt$rate)
    mean_rt[ok] <- stats::rnorm(sum(ok),
      mean = ndt[ok] + mdt[ok] + rt$slope * (var_rt[ok] - vrt[ok]),
      sd = rt$sd
    )
  }
  nlist(mean_rt, var_rt)
}

# Series coefficients of log(sinh(x) / x) = sum_j a_j x^(2j), generated
# symbolically (sympy series expansion) rather than copied: published tables of
# these are easy to mistranscribe past j = 8, and a wrong coefficient makes the
# truncated series diverge instead of failing loudly. The literals of
# inst/stan_chunks/ezdm_series.stan are generated from the same a_j, and a test
# compares the two. There, G(x) = log(sinh(sqrt x) / sqrt x) = sum_j a_j x^j and
# C(y) = log cosh(sqrt y) = sum_j a_j (4^j - 1) y^j, and their n-th derivatives
# are Horner polynomials of the 16 terms a_j j! / (j - n)!, formed in exact
# rational arithmetic and rounded once. At x <= 0.49 the truncation error is
# below 1e-13.
.EZDM_LOG_SINHC_COEF <- c(
  1 / 6,
  -1 / 180,
  1 / 2835,
  -1 / 37800,
  1 / 467775,
  -691 / 3831077250,
  2 / 127702575,
  -3617 / 2605132530000,
  43867 / 350813659321125,
  -174611 / 15313294652906250,
  155366 / 147926426347074375,
  -236364091 / 2423034863565078262500,
  1315862 / 144228265688397515625,
  -3392780147 / 3952575621190533915703125,
  6892673020804 / 84913182070036240111050234375,
  -7709321041217 / 999843529136357459316262500000
)

# Cumulants of the decision time conditional on hitting a boundary.
#
# For X_t = x0 + v t + s W_t absorbing at +-z, the boundary-conditional cumulant
# generating function is K(lambda) = log sinh(q b) - log sinh(q b0) up to a
# constant, with q = sqrt(v^2 + 2 lambda s^2) / s^2, b0 = 2z = bound, and b the
# distance from the starting point to the far boundary: b = zr * bound for the
# upper boundary and (1 - zr) * bound for the lower one. The lower boundary is
# the upper boundary at x0 -> -x0, so this one function covers both, and both
# ezdm versions: 3par is zr = 1/2.
#
# q^2 = w + 2 lambda / s^2 is linear in lambda, so with w = drift^2 / s^4 the
# cumulants k_n = (-1)^n d^n K / d lambda^n are (-1)^n (2 / s^2)^n f^(n)(w) for
# f(w) = log sinh(b sqrt(w)) - log sinh(b0 sqrt(w)). Drift therefore enters only
# through w: every expression below is even in drift, which is why the model
# needs neither a soft absolute value nor a zero-drift special case.
#
# The Stan code in inst/stan_chunks/ezdm_cumulants.stan maps onto R as follows:
#   ezdm_summaries_lpdf                        .ez_rt_terms()
#   ezdm_boundary_lpdf, ezdm_symmetric_lpdf    .ezdm_cumulants()
#   ezdm_logit_pc                              .ezdm_logit_pc()
# Its seam t = b0 sqrt(w) = 0.7 appears as x < 0.49 for x = b0^2 w and as
# y < 0.1225 for y = (b0 / 2)^2 w. Its closed forms are polynomials in
# p = t coth(t) and q = t^2 csch(t)^2: D1 = p, D2 = -p - q,
# D3 = 3p + 3q + 2pq, D4 = -(15p + 15q + 12pq + 2q(2t^2 + 3q)), with
# k_n = (-1)^n (D_n(b) - D_n(b0)) / (s^2 w)^n. It is scalar on purpose: a
# vector built inside a per-row function is a heap allocation per call, and
# returning the cumulants as vectors cost ~1.5 times as much per gradient,
# which is also why the four b0 terms travel as four arguments.
#
# R has no counterpart of ezdm_symmetric_lpdf, which takes 3par at b = b0 / 2.
# There log sinh(t / 2) - log sinh(t) = -log(2 cosh(t / 2)), so
# f(w) = -C(y) - log 2 with C(y) = log cosh(sqrt y) and y = b^2 w. The closed
# forms are the ones above with p = u tanh(u), q = u^2 sech(u)^2 and the sign
# of q reversed. With u = bound drift / (2 s^2) the first two are the EZ
# equations MDT = bound / (2 drift) tanh(u) and
# VRT = bound s^2 / (2 drift^3) (tanh(u) - u sech(u)^2). Calling
# ezdm_boundary_lpdf at b = bound / 2 instead took ~1.6 times as long per
# gradient.
.ezdm_cumulants <- function(b, b0, w, s) {
  n <- max(length(b), length(b0), length(w), length(s))
  b <- rep_len(b, n)
  b0 <- rep_len(b0, n)
  w <- rep_len(w, n)
  s <- rep_len(s, n)

  # regimes must match inst/stan_chunks/ezdm_cumulants.stan. The closed forms
  # differ two bounded functions whose leading terms cancel to order t^(2n), so
  # below t = 0.7 they lose k4 outright (relative error 1e-4 at t = 0.1) and the
  # series takes over. At the seam the two agree in k4 to 1e-11 for
  # b / b0 <= 0.5 but only to 3e-9 at b / b0 = 0.999, where the closed forms
  # carry the roundoff; that is the worst error of the branch in use in R. The
  # Stan closed forms are arranged differently and lose up to ten times more
  # for b / b0 <= 0.2 just above the seam, 5e-10 nats in the log density.
  series <- !is.na(w) & b0 * sqrt(w) < 0.7

  out <- list(MDT = numeric(n), VRT = numeric(n), k3 = numeric(n), k4 = numeric(n))
  assign_branch <- function(out, take, cumulants) {
    for (moment in names(out)) out[[moment]][take] <- cumulants[[moment]]
    out
  }

  if (any(series)) {
    out <- assign_branch(out, series, .ezdm_cumulants_series(
      b[series], b0[series], w[series], s[series]
    ))
  }
  if (any(!series)) {
    out <- assign_branch(out, !series, .ezdm_cumulants_closed(
      b[!series], b0[!series], w[!series], s[!series]
    ))
  }
  out
}

# k_n = (-1)^n (2/s^2)^n sum_{j >= n} a_j (b^2j - b0^2j) j!/(j-n)! w^(j-n),
# evaluated by Horner. The coefficient differences are formed analytically, so
# the cancellation that defeats the closed forms at small drift never happens.
# Exact at w = 0, which is what replaces the old zero-drift branch.
.ezdm_cumulants_series <- function(b, b0, w, s) {
  j_max <- length(.EZDM_LOG_SINHC_COEF)
  b_sq <- b^2
  b0_sq <- b0^2
  power_b <- b_sq
  power_b0 <- b0_sq
  coef_diff <- vector("list", j_max)
  for (j in seq_len(j_max)) {
    coef_diff[[j]] <- .EZDM_LOG_SINHC_COEF[j] * (power_b - power_b0)
    power_b <- power_b * b_sq
    power_b0 <- power_b0 * b0_sq
  }

  cumulant <- function(n) {
    acc <- coef_diff[[j_max]] * (factorial(j_max) / factorial(j_max - n))
    for (j in seq(j_max - 1, n)) {
      acc <- acc * w + coef_diff[[j]] * (factorial(j) / factorial(j - n))
    }
    (-1)^n * (2 / s^2)^n * acc
  }

  list(MDT = cumulant(1), VRT = cumulant(2), k3 = cumulant(3), k4 = cumulant(4))
}

.ezdm_cumulants_closed <- function(b, b0, w, s) {
  root_w <- sqrt(w)
  at_b <- .ezdm_cgf_derivatives(b * root_w)
  at_b0 <- .ezdm_cgf_derivatives(b0 * root_w)
  list(
    MDT = (at_b0$P - at_b$P) / (s^2 * w),
    VRT = (at_b$Q - at_b0$Q) / (s^4 * w^2),
    k3 = (at_b0$R - at_b$R) / (s^6 * w^3),
    k4 = (at_b$S - at_b0$S) / (s^8 * w^4)
  )
}

# The w-derivatives of log sinh(b sqrt(w)) with their powers of w stripped out.
# Each is a sum of same-sign terms, so nothing cancels here; only the difference
# the caller takes does. Above t = 30 the csch^2 terms are below 1e-26 and are
# dropped rather than evaluated, because t^4 * csch^2(t) becomes Inf * 0 = NaN
# once t^4 overflows.
.ezdm_cgf_derivatives <- function(t) {
  P <- Q <- R <- S <- numeric(length(t))
  saturated <- !is.na(t) & t > 30

  if (any(saturated)) {
    big <- t[saturated]
    P[saturated] <- big
    Q[saturated] <- -big
    R[saturated] <- 3 * big
    S[saturated] <- -15 * big
  }

  if (any(!saturated)) {
    small <- t[!saturated]
    # coth as 1 / tanh: cosh(t) / sinh(t) is Inf / Inf = NaN above t = 710
    coth <- 1 / tanh(small)
    csch_sq <- 1 / sinh(small)^2
    t_sq <- small^2
    t_cubed <- t_sq * small
    p <- small * coth
    P[!saturated] <- p
    Q[!saturated] <- -p - t_sq * csch_sq
    R[!saturated] <- 3 * p + 3 * t_sq * csch_sq + 2 * t_cubed * coth * csch_sq
    S[!saturated] <- -(15 * p + 15 * t_sq * csch_sq + 12 * t_cubed * coth * csch_sq +
      2 * t_sq * t_sq * csch_sq * (2 + 3 * csch_sq))
  }

  nlist(P, Q, R, S)
}

# P(hit the upper boundary) = expm1(-2 k b) / expm1(-2 k b0), the lambda = 0
# value of the same transform, with k = drift / s^2 signed. Both expm1 calls
# overflow when k < 0, so the identity expm1(u) = -exp(u) expm1(-u) moves the
# evaluation to the finite side; the old exp(2 k z) form returned NaN from
# |drift| * bound / s^2 ~ 710 at negative drift.
#
# Near k = 0 the ratio is 0 / 0. It is taken from expm1(x) / x =
# 1 + x / 2 + x^2 / 6 + x^3 / 24 (relative error below 1e-18 for |x| < 1e-4)
# rather than set to its limit b / b0, so that it keeps its slope in drift
# through zero. The densities use .ezdm_logit_pc() instead; this one serves
# rezdm() and the moments.
.ezdm_pc <- function(b, b0, k) {
  u <- -2 * k * b
  u0 <- -2 * k * b0
  flip <- !is.na(u0) & u0 > 0
  no_drift <- !is.na(u0) & abs(u0) < 1e-4
  expm1_ratio <- function(x) 1 + x * (1 / 2 + x * (1 / 6 + x / 24))

  pC <- numeric(length(u0))
  pC[no_drift] <- (b / b0 * expm1_ratio(u) / expm1_ratio(u0))[no_drift]
  direct <- !flip & !no_drift
  flip <- flip & !no_drift
  pC[direct] <- expm1(u[direct]) / expm1(u0[direct])
  pC[flip] <- exp(u[flip] - u0[flip]) * expm1(-u[flip]) / expm1(-u0[flip])
  pC
}

# logit of .ezdm_pc() for the binomial, with up = 2 k b_upper and
# lo = 2 k b_lower: logit(pC) = up + log(1 - exp(-up)) - log(1 - exp(-lo)). The
# bound terms of pC and 1 - pC cancel, no log is taken of a probability that has
# rounded to 0 or 1, and mirroring drift and start point flips the sign exactly.
# Must match ezdm_logit_pc() in inst/stan_chunks/ezdm_cumulants.stan.
.ezdm_logit_pc <- function(b_upper, b_lower, k) {
  up <- 2 * k * b_upper
  lo <- 2 * k * b_lower
  no_drift <- !is.na(k) & abs(up + lo) < 1e-4
  rising <- !is.na(k) & k > 0 & !no_drift
  falling <- !is.na(k) & k < 0 & !no_drift
  log_expm1_ratio <- function(x) log1p(x * (1 / 2 + x * (1 / 6 + x / 24)))
  log1m_exp <- function(x) ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x)))

  out <- rep_len(NA_real_, length(up))
  out[no_drift] <- (log(b_upper / b_lower) + up)[no_drift] +
    log_expm1_ratio(-up[no_drift]) - log_expm1_ratio(-lo[no_drift])
  out[rising] <- up[rising] + log1m_exp(-up[rising]) - log1m_exp(-lo[rising])
  out[falling] <- lo[falling] + log1m_exp(up[falling]) - log1m_exp(lo[falling])
  out
}

# Internal: compute 3par moments (zr = 0.5) - vectorized
.ezdm_moments_3par <- function(drift, bound, s) {
  n <- max(length(drift), length(bound), length(s))
  drift <- rep_len(drift, n)
  bound <- rep_len(bound, n)
  s <- rep_len(s, n)

  pC <- .ezdm_pc(bound / 2, bound, drift / s^2)
  c(nlist(pC), .ezdm_cumulants(bound / 2, bound, drift^2 / s^4, s))
}

# Internal: compute 4par moments - vectorized. b is the distance from the
# starting point to the boundary it is measured away from, so the upper boundary
# sees zr * bound and the lower one (1 - zr) * bound.
.ezdm_moments_4par <- function(drift, bound, zr, s) {
  n <- max(length(drift), length(bound), length(zr), length(s))
  drift <- rep_len(drift, n)
  bound <- rep_len(bound, n)
  zr <- rep_len(zr, n)
  s <- rep_len(s, n)

  b_upper <- zr * bound
  b_lower <- bound - b_upper
  w <- drift^2 / s^4
  upper <- .ezdm_cumulants(b_upper, bound, w, s)
  lower <- .ezdm_cumulants(b_lower, bound, w, s)

  list(
    pC = .ezdm_pc(b_upper, bound, drift / s^2),
    mdt_upper = upper$MDT,
    mdt_lower = lower$MDT,
    vrt_upper = upper$VRT,
    vrt_lower = lower$VRT,
    k3_upper = upper$k3,
    k3_lower = lower$k3,
    k4_upper = upper$k4,
    k4_lower = lower$k4
  )
}


# Mean RT of the Wiener diffusion process, averaged over both responses: the
# non-decision time plus each boundary's mean decision time, weighted by the
# probability of reaching that boundary. bound is the boundary separation and
# zr the relative starting point, as in rtdists::rdiffusion(), from which the
# ddm and cswald posterior_predict functions simulate.
.diffusion_mean_rt <- function(drift, bound, ndt, zr, s) {
  moments <- .ezdm_moments_4par(drift, bound, zr, s)
  ndt + moments$pC * moments$mdt_upper + (1 - moments$pC) * moments$mdt_lower
}


#' @title Distribution functions for the EZ Circular Diffusion Model (ezcdm)
#'
#' @description Density and random generation functions for the EZ circular
#'   diffusion model. The model operates on aggregated continuous-report data:
#'   the circular mean and circular variance of the response angles, and the
#'   mean and variance of the reaction times, computed over `n_trials` trials
#'   (see [ezcdm_summary_stats()]).
#'
#' @name ezcdm_dist
#'
#' @inheritSection bmm_distributions Vector arguments
#'
#' @param mean_angle Observed circular mean of the response angles, in radians.
#' @param var_angle Observed circular variance of the response angles (one
#'   minus the mean resultant length), in \eqn{[0, 1]}.
#' @param mean_rt Observed mean reaction time in seconds.
#' @param var_rt Observed variance of the reaction times in seconds^2
#'   (denominator `n_trials - 1`).
#' @param n_trials Number of trials the summary statistics were computed from,
#'   a whole number larger than 2.
#' @param drift Drift rate, the length of the drift vector (positive).
#' @param bound Boundary, the radius of the circular decision boundary
#'   (positive).
#' @param ndt Non-decision time in seconds (positive).
#' @param driftangle Drift angle, the direction of the drift vector in radians
#'   (default 0).
#' @param n Number of sets of summary statistics to generate.
#' @param log Logical; if `TRUE`, values are returned on the log scale.
#'   `log = FALSE` can overflow to `Inf` for cells with many trials or
#'   concentrated angles, because the angle term is an unnormalised likelihood
#'   (see Details); use `log = TRUE` for those.
#'
#' @details The model is the circular diffusion model of Smith (2016) without
#'   across-trial variability, with the within-trial noise fixed at
#'   \eqn{\sigma = 1}, as in Qarehdaghi and Amani Rad (2024); `drift` and
#'   `bound` are in units of that noise. In their notation, \eqn{v} is
#'   `drift`, \eqn{a} is `bound`, \eqn{\theta_v} is `driftangle` and
#'   \eqn{t_0} is `ndt`.
#'
#'   The response angle is independent of the decision time and follows a von
#'   Mises distribution with mean \eqn{\theta_v} and concentration
#'   \eqn{\kappa = a v}. The mean cosine and mean sine of the angles are
#'   therefore sufficient statistics, and the angle term of `dezcdm()` is the
#'   exact log-likelihood of the `n_trials` angles expressed through them,
#'   \deqn{n \kappa (1 - \mathrm{var\_angle}) \cos(\mathrm{mean\_angle} - \theta_v) - n \log I_0(\kappa),}
#'   up to the parameter-free constant \eqn{-n \log(2\pi)}. This holds for
#'   unweighted angle summaries, as [ezcdm_summary_stats()] computes them with
#'   `method = "simple"` or `"robust"`. With `method = "mixture"`, the angle
#'   summaries are weighted by the mixture responsibilities and `n_trials` is
#'   an effective count, so the term is a weighted pseudo-likelihood. It is the
#'   likelihood at the sufficient statistic, not a normalised density of
#'   `(mean_angle, var_angle)`: it is valid for posterior inference and for
#'   comparing `ezcdm` fits to the same data, but not for comparisons with
#'   models of other data.
#'
#'   The reaction-time terms use the closed-form moments of the EZ approach: with
#'   \eqn{R = I_1(\kappa) / I_0(\kappa)}, the mean decision time is
#'   \eqn{(a / v) R} and the variance is
#'   \eqn{(a / v)^2 (R^2 - 1 + 2R/\kappa)}; MRT is `ndt` plus the mean decision
#'   time. The observed variance follows a Gamma distribution matched to the
#'   exact mean and variance of the sample variance of `n_trials` decision
#'   times, VRT and \eqn{W = \kappa_4 / n + 2\,\mathrm{VRT}^2 / (n - 1)}, that is
#'   \eqn{\mathrm{Gamma}(\mathrm{VRT}^2 / W, \mathrm{VRT} / W)}. Given the
#'   observed variance, the observed mean reaction time is normal,
#'   \deqn{\mathrm{mean\_rt} \mid \mathrm{var\_rt} \sim
#'   N\left(\mathrm{MRT} + \frac{\kappa_3 / n}{W} (\mathrm{var\_rt} - \mathrm{VRT}),
#'   \sqrt{\mathrm{VRT} / n - (\kappa_3 / n)^2 / W}\right),}
#'   so that the variance VRT / `n_trials` of the mean and its covariance
#'   \eqn{\kappa_3 / n} with the sample variance are exact. \eqn{\kappa_3} and
#'   \eqn{\kappa_4} are the third and fourth cumulants of the decision time,
#'   \deqn{\kappa_3 = (a / v)^3 \left(2R^3 + \frac{6R^2}{\kappa} +
#'   R\left(\frac{8}{\kappa^2} - 2\right) - \frac{4}{\kappa}\right),}
#'   \deqn{\kappa_4 = (a / v)^4 \left(6R^4 + \frac{24R^3}{\kappa} +
#'   R^2\left(\frac{44}{\kappa^2} - 8\right) +
#'   R\left(\frac{48}{\kappa^3} - \frac{20}{\kappa}\right) + 2 -
#'   \frac{24}{\kappa^2}\right).}
#'   Decision times are right-skewed (kurtosis 3 + \eqn{\kappa_4 / \mathrm{VRT}^2}
#'   lies between 3 and 8.5), so the EZ form that assumes normal reaction
#'   times (Chávez De la Peña & Vandekerckhove, 2025), independent normal and
#'   scaled chi-square
#'   \eqn{\mathrm{Gamma}((n - 1)/2, (n - 1)/(2\,\mathrm{VRT}))} terms,
#'   understates the sampling variance of `var_rt` by a factor of up to 3.75
#'   and ignores the correlation of the two statistics (up to about 0.69); the
#'   terms above reduce to it when \eqn{\kappa_3 = \kappa_4 = 0}.
#'
#'   `rezcdm()` draws `n_trials` exact von Mises angles per replicate and
#'   summarises them, draws `var_rt` from the moment-matched Gamma distribution
#'   and then `mean_rt` from the conditional normal, so it simulates the same
#'   distribution that `dezcdm()` evaluates. Simulated `mean_rt` is not
#'   truncated at `ndt`; values below it occur only at the smallest trial
#'   counts, in at most about 0.2% of replicates at `n_trials = 3`. That
#'   share is largest at small \eqn{\kappa} and falls to zero by
#'   \eqn{\kappa = 5}.
#'
#' @keywords distribution
#'
#' @references
#' Chávez De la Peña, A. F., & Vandekerckhove, J. (2025). An EZ Bayesian
#'   hierarchical drift diffusion model for response time and accuracy.
#'   Psychonomic Bulletin & Review, 32(6), 3067-3087.
#'   https://doi.org/10.3758/s13423-025-02729-y
#'
#' Qarehdaghi, H., & Amani Rad, J. (2024). EZ-CDM: Fast, simple, robust, and
#'   accurate estimation of circular diffusion model parameters. Psychonomic
#'   Bulletin & Review, 31(5), 2058-2091. https://doi.org/10.3758/s13423-024-02483-7
#'
#' Smith, P. L. (2016). Diffusion theory of decision making in continuous
#'   report. Psychological Review, 123(4), 425-451.
#'   https://doi.org/10.1037/rev0000023
#'
#' @return `dezcdm` gives the likelihood (or, with `log = TRUE`, the
#'   log-likelihood) of the observed
#'   summary statistics, and `rezcdm` returns a `data.frame` with `n` rows and
#'   columns `mean_angle`, `var_angle`, `mean_rt`, `var_rt` and `n_trials`.
#'
#' @export
#'
#' @examples
#' dezcdm(
#'   mean_angle = 0.1, var_angle = 0.2, mean_rt = 0.9, var_rt = 0.1,
#'   n_trials = 100, drift = 2, bound = 1.5, ndt = 0.3, log = TRUE
#' )
#'
#' # vectorised over observations
#' dezcdm(
#'   mean_angle = c(0.1, -0.2), var_angle = c(0.2, 0.3),
#'   mean_rt = c(0.9, 1), var_rt = c(0.1, 0.12), n_trials = 100,
#'   drift = 2, bound = 1.5, ndt = 0.3, driftangle = 0.1, log = TRUE
#' )
#'
#' # generate random summary statistics
#' rezcdm(n = 5, n_trials = 100, drift = 2, bound = 1.5, ndt = 0.3)
#'
dezcdm <- function(mean_angle, var_angle, mean_rt, var_rt, n_trials,
                   drift, bound, ndt, driftangle = 0, log = FALSE) {
  .check_ezcdm_args(drift, bound, ndt, n_trials)
  stopif(isTRUE(any(var_angle < 0 | var_angle > 1)), "var_angle must be between 0 and 1")
  stopif(isTRUE(any(var_rt <= 0)), "var_rt must be positive")

  n <- .obs_length(mean_angle, var_angle, mean_rt, var_rt, n_trials, drift, bound, ndt, driftangle)
  if (n == 0L) return(numeric(0))
  mean_angle <- rep_len(mean_angle, n)
  var_angle <- rep_len(var_angle, n)
  mean_rt <- rep_len(mean_rt, n)
  var_rt <- rep_len(var_rt, n)
  n_trials <- rep_len(n_trials, n)
  driftangle <- rep_len(driftangle, n)

  moments <- .ezcdm_moments(
    rep_len(drift, n), rep_len(bound, n), rep_len(ndt, n)
  )

  rt <- .ez_rt_terms(moments$VRT, moments$k3, moments$k4, n_trials)

  ll <- n_trials * (moments$kappa * (1 - var_angle) * cos(mean_angle - driftangle) - moments$log_I0) +
    stats::dgamma(var_rt, shape = rt$shape, rate = rt$rate, log = TRUE) +
    stats::dnorm(mean_rt, mean = moments$MRT + rt$slope * (var_rt - moments$VRT), sd = rt$sd, log = TRUE)

  if (log) ll else exp(ll)
}

#' @rdname ezcdm_dist
#' @export
rezcdm <- function(n, n_trials, drift, bound, ndt, driftangle = 0) {
  .check_ezcdm_args(drift, bound, ndt, n_trials)
  n <- .n_draws(n)
  stopif(anyNA(n_trials), "n_trials must not contain missing values")

  n_trials <- rep_len(n_trials, n)
  driftangle <- rep_len(driftangle, n)
  ndt <- rep_len(ndt, n)
  moments <- .ezcdm_moments(rep_len(drift, n), rep_len(bound, n), ndt)

  kappa <- rep(moments$kappa, n_trials)
  angles <- brms::rvon_mises(sum(n_trials), mu = rep(driftangle, n_trials), kappa = kappa)
  # brms::rvon_mises() returns an angle for an NA kappa
  angles[is.na(kappa)] <- NA
  rt <- .ez_rt_terms(moments$VRT, moments$k3, moments$k4, n_trials)
  var_rt <- stats::rgamma(n, shape = rt$shape, rate = rt$rate)
  mean_rt <- stats::rnorm(n, mean = moments$MRT + rt$slope * (var_rt - moments$VRT), sd = rt$sd)

  data.frame(
    .circular_summary(angles, rep(seq_len(n), n_trials)),
    mean_rt = mean_rt,
    var_rt = var_rt,
    n_trials = n_trials
  )
}

# Parameter checks shared by dezcdm() and rezcdm(). isTRUE(any()) lets NA
# parameters through, as in dezdm(); they propagate as NA.
.check_ezcdm_args <- function(drift, bound, ndt, n_trials) {
  stopif(isTRUE(any(drift <= 0)), "drift must be positive")
  stopif(isTRUE(any(bound <= 0)), "bound must be positive")
  stopif(isTRUE(any(ndt <= 0)), "ndt must be positive")
  stopif(isTRUE(any(n_trials <= 2)), "n_trials must be larger than 2")
  stopif(isTRUE(any(n_trials %% 1 != 0)), "n_trials must be whole numbers")
}

# Internal: moments of the EZ circular diffusion model with sigma = 1, as in
# Qarehdaghi & Amani Rad (2024) - vectorized, inputs
# recycled as in bound * drift. Returns the von Mises concentration,
# log I0(kappa), the mean resultant length R = I1/I0, and the mean, variance,
# third and fourth cumulant of the response time.
.ezcdm_moments <- function(drift, bound, ndt) {
  kappa <- bound * drift
  bound <- rep_len(bound, length(kappa))
  k2 <- kappa^2
  u <- 1 / kappa

  # regimes and polynomials must match inst/stan_chunks/ezcdm_functions.stan;
  # an NA kappa takes the Bessel path, which returns NA
  known <- !is.na(kappa)
  tiny <- known & kappa < 1e-2
  series <- known & kappa < 0.25
  asymptotic <- known & kappa > 100
  # besselI() returns 0 above kappa = 1e5, while the four-term asymptotic
  # expansion agrees with 50-digit references to double precision from
  # kappa = 1000; Stan switches R to the same expansion there
  huge <- known & kappa > 1000

  log_I0 <- R <- numeric(length(kappa))
  uh <- u[huge]
  s0 <- uh * (1 / 8 + uh * (9 / 128 + uh * (75 / 1024 + uh * 11025 / 98304)))
  s1 <- -uh * (3 / 8 + uh * (15 / 128 + uh * (105 / 1024 + uh * 14175 / 98304)))
  log_I0[huge] <- kappa[huge] - 0.5 * log(2 * pi * kappa[huge]) + log1p(s0)
  R[huge] <- (1 + s1) / (1 + s0)
  I0_scaled <- besselI(kappa[!huge], 0, expon.scaled = TRUE)
  log_I0[!huge] <- kappa[!huge] + log(I0_scaled)
  R[!huge] <- besselI(kappa[!huge], 1, expon.scaled = TRUE) / I0_scaled

  # The decision-time moments are written as MRT = ndt + L r, VRT = L^2 v,
  # k3 = L^3 c3 and k4 = L^4 c4. The length scale is L = tau = bound / drift,
  # except below kappa = 0.01, where L = bound^2 and r, v, c3, c4 are the
  # series divided by powers of kappa: there R^2 - 1 + 2R/kappa cancels, and
  # tau overflows when drift underflows, which would give VRT = Inf * 0.
  L <- bound / drift
  L[tiny] <- bound[tiny]^2
  r <- R
  v <- R^2 - 1 + 2 * R * u
  kt <- k2[tiny]
  r[tiny] <- 0.5 - kt / 16 + kt^2 / 96
  v[tiny] <- 1 / 8 - kt / 24 + 11 * kt^2 / 1024
  R[tiny] <- kappa[tiny] * r[tiny]

  # The closed forms of c3 and c4 in R cancel catastrophically at both ends
  # (k4: relative error 2e-2 at kappa = 0.01 and 3e-5 at kappa = 5000; k3: 6e-7
  # and 2e-8), so the power series of log I0 and the asymptotic series of
  # I1/I0 take over outside [0.25, 100].
  c3 <- R^2 * (2 * R + 6 * u) + R * (8 * u^2 - 2) - 4 * u
  c4 <- R^2 * (6 * R^2 + 24 * R * u + 44 * u^2 - 8) + R * u * (48 * u^2 - 20) + 2 - 24 * u^2
  ua <- u[asymptotic]
  c3[asymptotic] <- ua^2 * (3 - ua * (4 + ua * (15 / 8 + ua * (3 + ua * (875 / 128 +
    ua * (39 / 2 + ua * (67599 / 1024 + ua * 515 / 2)))))))
  c4[asymptotic] <- ua^3 * (15 - ua * (24 + ua * (105 / 8 + ua * (24 + ua * (7875 / 128 +
    ua * (195 + ua * 743589 / 1024))))))
  ks <- k2[series]
  c3[series] <- ifelse(tiny[series], 1, kappa[series] * ks) *
    (1 / 12 - ks * (11 / 256 - ks * (19 / 1280 - ks * (473 / 110592 -
      ks * (1145 / 1032192 - ks * (101369 / 377487360 - ks * 946523 / 15288238080))))))
  c4[series] <- ifelse(tiny[series], 1, ks^2) *
    (11 / 128 - ks * (19 / 320 - ks * (473 / 18432 - ks * (1145 / 129024 -
      ks * (101369 / 37748736 - ks * 946523 / 1274019840)))))

  nlist(
    kappa, log_I0, R,
    MRT = ndt + L * r,
    VRT = L^2 * v,
    k3 = L^3 * c3,
    k4 = L^4 * c4
  )
}


############################################################################# !
# SIGNAL DETECTION THEORY (SDT) — SHARED NUMERICS                        ####
############################################################################# !

# SDT distribution registry: single source of truth for all CDF/quantile logic
# Each entry: cdf, qf (quantile function), pdf (density, the derivative of cdf),
# lcdf/lccdf (log CDF and log complementary CDF), and qf_label (axis label of
# the ROC's quantile scale). The lcdf/lccdf entries mirror the Stan
# dispatchers in inst/stan_chunks/sdt_dist_functions.stan branch for branch, so the
# two implementations can be read side by side.
#
# The list position defines the integer dist_type code passed to Stan --
# reordering entries changes the R <-> Stan contract.
#
# Stan's normal log complementary CDF is std_normal_lcdf(-eta), not
# std_normal_lccdf(eta): the lccdf passes 1e-6 of error from eta ~ 7 and
# underflows to -Inf from eta ~ 8.3, which makes the likelihood log(0) for any
# cell with y < trials. lcdf(-eta) stays exact to 1e-12 out to eta = 45.
#
# gumbel_min / gumbel_max follow the extreme-value convention: gumbel_min is
# the smallest-extreme-value distribution (cloglog link), gumbel_max the largest
# (loglog link, i.e. evd::pgumbel). Taking the max of gumbel_max variates is what
# yields the m-AFC softmax; the ranking Gamma-ratio kernel is the gumbel_min
# result. Swapping these labels silently fits the mirror model.
#
# The ROC's quantile scale applies -qf(1 - p), not qf(p), so that the model ROC
# is straight for the asymmetric Gumbels too. For gumbel_min that transform is
# -log(-log(p)), the loglog, so each Gumbel's qf_label is the other's link name.
.sdt_dists <- list(
  normal = list(
    cdf = pnorm,
    qf = qnorm,
    pdf = dnorm,
    lcdf = function(x) pnorm(x, log.p = TRUE),
    lccdf = function(x) pnorm(x, lower.tail = FALSE, log.p = TRUE),
    qf_label = "z"
  ),
  gumbel_min = list(
    cdf = function(x) 1 - exp(-exp(x)),
    qf = function(p) log(-log(1 - p)),
    pdf = function(x) exp(x - exp(x)),
    lcdf = function(x) log1m_exp(-exp(x)),
    lccdf = function(x) -exp(x),
    qf_label = "loglog"
  ),
  gumbel_max = list(
    cdf = function(x) exp(-exp(-x)),
    qf = function(p) -log(-log(p)),
    pdf = function(x) exp(-x - exp(-x)),
    lcdf = function(x) -exp(-x),
    lccdf = function(x) log1m_exp(-exp(-x)),
    qf_label = "cloglog"
  ),
  logistic = list(
    cdf = plogis,
    qf = qlogis,
    pdf = dlogis,
    lcdf = function(x) plogis(x, log.p = TRUE),
    lccdf = function(x) plogis(x, lower.tail = FALSE, log.p = TRUE),
    qf_label = "logit"
  )
)

# Internal CDF helpers for SDT distributions. All vectorized over eta.
# Prefer the log-scale pair inside likelihoods: the probability scale
# underflows to 0 or 1 in the tails, where Stan stays finite.
.sdt_cdf <- function(eta, dist) {
  .sdt_dists[[dist]]$cdf(eta)
}

.sdt_log_cdf <- function(eta, dist) {
  .sdt_dists[[dist]]$lcdf(eta)
}

.sdt_log_ccdf <- function(eta, dist) {
  .sdt_dists[[dist]]$lccdf(eta)
}


# Probability of responding "old"/"signal" under the SDT decision rule: the
# evidence exceeds the criterion. `dist` names the distribution of the evidence
# itself, so this is its survival function; .sdt_eta() returns the distance from
# the distribution to the criterion, hence the sign flip. For symmetric
# distributions S(-eta) == F(eta) and the flip is invisible, which is why it
# only bites for the extreme-value distributions.
.sdt_log_p_old <- function(eta, dist) {
  .sdt_log_ccdf(-eta, dist)
}

.sdt_log_p_new <- function(eta, dist) {
  .sdt_log_cdf(-eta, dist)
}


# Internal: root-mean-square of the noise and signal scales, in noise units.
# Sensitivity is reported as d_a = separation / this factor, which weights the
# two distributions equally instead of privileging the noise distribution. The
# factor is 1 whenever sdratio is 1, so everything below is a no-op for an
# equal-variance fit. sdratio arrives on the natural scale (the model uses a log
# link, so brms and get_dpar() have already applied the inverse link).
.sdt_rms_scale <- function(sdratio) {
  sqrt((1 + sdratio^2) / 2)
}


# Internal: compute SDT decision variable (eta)
# Shared by density, random generation, and log_lik across versions
# `d` is the balanced sensitivity index d_a; the separation between the
# distributions in noise units is d * .sdt_rms_scale(sdratio), which is d itself
# for EV-SDT (sdratio = 1). The evidence axis has its origin at the noise mean
# and noise-SD units, so the noise distribution sits at 0, the signal
# distribution at the separation, and `criterion` is measured from the noise
# mean. All arguments are vectorized (recycled to common length)
.sdt_eta <- function(d, criterion, stimulus, sdratio = 1) {
  shift <- d * .sdt_rms_scale(sdratio) * stimulus
  # sdratio^(stimulus == 1) scales the signal by sdratio and the noise by 1,
  # broadcasting whether stimulus is a per-observation vector (likelihood) or a
  # scalar with sdratio a vector of draws (ROC points) -- unlike ifelse(), whose
  # result length follows the scalar condition, so the length-1 scale recycles
  # and silently applies sdratio[1] to every draw rather than shortening eta.
  scale <- sdratio^(stimulus == 1)
  (shift - criterion) / scale
}


# `bias` is the criterion measured from the midpoint between the two means
# instead of from the noise mean, so the two differ by half the separation.
.sdt_bias_to_criterion <- function(bias, d, sdratio = 1) {
  bias + d * .sdt_rms_scale(sdratio) / 2
}

.sdt_criterion_to_bias <- function(criterion, d, sdratio = 1) {
  criterion - d * .sdt_rms_scale(sdratio) / 2
}

# the d/r functions take the criterion in either parameterization, as the model
# formula does, and work with the noise-anchored one
.sdt_resolve_criterion <- function(criterion, bias, d, sdratio) {
  stopif(is.null(criterion) == is.null(bias),
         "Give exactly one of 'criterion' (measured from the noise mean) or \\
         'bias' (measured from the midpoint between the noise and signal means)")
  criterion %||% .sdt_bias_to_criterion(bias, d, sdratio)
}


.validate_sdt_rates <- function(hit_rate, fa_rate) {
  stopif(anyNA(hit_rate) || anyNA(fa_rate),
         "hit_rate and fa_rate must not contain missing values")
  stopif(any(hit_rate <= 0 | hit_rate >= 1),
         "hit_rate must be between 0 and 1 (exclusive)")
  stopif(any(fa_rate <= 0 | fa_rate >= 1),
         "fa_rate must be between 0 and 1 (exclusive)")
}


#' @title Utility functions for Signal Detection Theory
#'
#' @description Compute sensitivity, criterion and bias from hit and false
#'   alarm rates for different SDT distribution families. A single (hit, false
#'   alarm) pair cannot identify the signal-to-noise SD ratio, so all three are
#'   the equal-variance values; see [sdt_yn()] for the unequal-variance
#'   model.
#'
#' @name SDTdist
#'
#' @param hit_rate Numeric. Proportion of hits (P("old" | signal)).
#' @param fa_rate Numeric. Proportion of false alarms (P("old" | noise)).
#' @param dist Character. The distribution assumed for the latent evidence,
#'   given here by its cumulative distribution function:
#'   \itemize{
#'     \item "normal" (default): Gaussian, \eqn{\Phi(x)}
#'     \item "gumbel_min": smallest extreme value, \eqn{1 - \exp(-\exp(x))}{1 - exp(-exp(x))}
#'       (the complementary log-log distribution)
#'     \item "gumbel_max": largest extreme value, \eqn{\exp(-\exp(-x))}{exp(-exp(-x))}
#'       (the log-log distribution, as in \code{evd::pgumbel})
#'     \item "logistic": \eqn{1 / (1 + \exp(-x))}{1 / (1 + exp(-x))}
#'   }
#'
#' @seealso [sdt_yn()], whose `d`, `criterion` and `bias` parameters these
#'   functions compute in closed form from observed rates: `sdt_d()`,
#'   `sdt_criterion()` and `sdt_bias()` return the same quantities as the
#'   parameters of the same name whenever `sdratio` is at its default.
#'
#' @references
#' Green, D. M., & Swets, J. A. (1966). \emph{Signal detection theory and
#'   psychophysics}. Wiley.
#'
#' @keywords distribution
NULL


#' @rdname SDTdist
#' @return `sdt_d` returns the distance between the signal and noise
#'   distributions on the latent evidence axis, obtained by inverting the
#'   decision rule "respond old when the evidence exceeds the criterion":
#'   \eqn{Q(1 - FA) - Q(1 - H)}, where \eqn{Q} is the quantile function of
#'   `dist`. For `dist = "normal"` this reduces to the familiar
#'   \eqn{d' = \Phi^{-1}(H) - \Phi^{-1}(FA)}{d' = Phi^-1(H) - Phi^-1(FA)}. Because one operating point implies
#'   equal variance, this matches the `d` parameter of [sdt_yn()] whenever
#'   `sdratio` is at its default.
#' @export
#' @examples
#' # Compute d from hit and false alarm rates (Gaussian SDT)
#' sdt_d(hit_rate = 0.8, fa_rate = 0.2, dist = "normal")
#'
#' # The extreme-value analogue
#' sdt_d(hit_rate = 0.75, fa_rate = 0.25, dist = "gumbel_min")
sdt_d <- function(hit_rate, fa_rate,
                  dist = c("normal", "gumbel_min", "gumbel_max",
                           "logistic")) {
  dist <- match.arg(dist)
  .validate_sdt_rates(hit_rate, fa_rate)
  qf <- .sdt_dists[[dist]]$qf
  qf(1 - fa_rate) - qf(1 - hit_rate)
}


#' @rdname SDTdist
#' @return `sdt_criterion` returns the location of the decision criterion
#'   measured from the mean of the noise distribution, in noise-SD units, as
#'   the `criterion` parameter of [sdt_yn()] is: \eqn{Q(1 - FA)}. It depends on
#'   the false-alarm rate alone. For `dist = "normal"` this is
#'   \eqn{-\Phi^{-1}(FA)}{-Phi^-1(FA)}.
#' @export
#' @examples
#' # Compute criterion from hit and false alarm rates
#' sdt_criterion(hit_rate = 0.8, fa_rate = 0.2, dist = "normal")
sdt_criterion <- function(hit_rate, fa_rate,
                          dist = c("normal", "gumbel_min", "gumbel_max",
                                   "logistic")) {
  dist <- match.arg(dist)
  .validate_sdt_rates(hit_rate, fa_rate)
  .sdt_dists[[dist]]$qf(1 - fa_rate)
}


#' @rdname SDTdist
#' @return `sdt_bias` returns the criterion measured from the midpoint between
#'   the noise and signal means instead, as the `bias` parameter of [sdt_yn()]
#'   is: \eqn{(Q(1 - FA) + Q(1 - H)) / 2}, which is `sdt_criterion() - sdt_d()
#'   / 2`. For `dist = "normal"` this is the familiar
#'   \eqn{c = -(\Phi^{-1}(H) + \Phi^{-1}(FA)) / 2}{c = -(Phi^-1(H) + Phi^-1(FA)) / 2}.
#'   Positive values are a conservative bias, toward "new"/"noise" responses.
#' @export
#' @examples
#' # Compute the bias relative to the midpoint
#' sdt_bias(hit_rate = 0.8, fa_rate = 0.2, dist = "normal")
sdt_bias <- function(hit_rate, fa_rate,
                     dist = c("normal", "gumbel_min", "gumbel_max",
                              "logistic")) {
  dist <- match.arg(dist)
  .validate_sdt_rates(hit_rate, fa_rate)
  qf <- .sdt_dists[[dist]]$qf
  (qf(1 - fa_rate) + qf(1 - hit_rate)) / 2
}


############################################################################# !
# BINARY SDT DISTRIBUTION FUNCTIONS                                       ####
############################################################################# !

#' @title Distribution functions for Yes/No SDT
#'
#' @description Density and random generation for the yes/no signal detection
#'   theory model, where the response is the number of "old"/"signal" responses
#'   out of a fixed number of trials (a binomial likelihood).
#'
#' @name sdt_yn_dist
#' @inheritSection bmm_distributions Vector arguments
#'
#' @param n_old Integer vector. Number of "old"/"signal" responses.
#' @param n_trials Integer vector. Total number of trials per cell.
#' @param stimulus Numeric or logical vector (0/1). Stimulus type: 0 = noise, 1 = signal.
#' @param d Numeric. Sensitivity: \eqn{d'} when `sdratio` is 1, and otherwise
#'   the balanced index \eqn{d_a}, the separation between the two distributions
#'   divided by the root-mean-square of their SDs (see [sdt_yn()]). The
#'   separation in noise units is `d * sqrt((1 + sdratio^2) / 2)`.
#' @param criterion Numeric. Location of the decision criterion, measured from
#'   the mean of the noise distribution in units of its SD. Give either
#'   `criterion` or `bias`, not both.
#' @param bias Numeric. Location of the decision criterion measured from the
#'   midpoint between the noise and signal means instead, in noise-SD units:
#'   `criterion - d * sqrt((1 + sdratio^2) / 2) / 2`. 0 is the neutral point,
#'   positive values a bias toward "new"/"noise".
#' @param sdratio Numeric. Ratio of signal to noise standard deviations
#'   (default 1, i.e., equal variance). Must be positive, and is on the
#'   **natural** scale — see the section below before reusing a fitted value.
#' @inheritParams SDTdist
#' @param log Logical. If `TRUE`, returns log-density (default `FALSE`).
#' @param n Integer. Number of observations to generate. `n_trials`,
#'   `stimulus`, and the model parameters are recycled to this length.
#'
#' @return `dsdt_yn` returns the (log-)density (binomial probability).
#'   `rsdt_yn` returns an integer vector with the number of "old"/"signal"
#'   responses per observation.
#'
#' @section Parameter scales:
#' As everywhere in `bmm`, these functions take their arguments on the
#' **natural** scale, while the parameters [sdt_yn()] *estimates* are on their
#' link scale. `d` and `criterion` have identity links and carry across
#' unchanged, but `sdratio` has a log link: a fitted `sdratio` of 0.375 is a
#' ratio of `exp(0.375) = 1.455`, and passing `0.375` here instead asks for a
#' signal distribution 2.7 times narrower than the noise. That is a legal
#' value and raises no error, so exponentiate first.
#'
#' @references
#' Green, D. M., & Swets, J. A. (1966). \emph{Signal detection theory and
#'   psychophysics}. Wiley.
#'
#' @keywords distribution
#' @export
#' @examples
#' # Density of yes/no SDT data
#' dsdt_yn(n_old = 80, n_trials = 100, stimulus = 1,
#'         d = 1.5, criterion = 0.9)
#'
#' # The same observer, with the criterion given relative to the midpoint
#' dsdt_yn(n_old = 80, n_trials = 100, stimulus = 1,
#'         d = 1.5, bias = 0.15)
#'
#' # Vectorized over observations
#' dsdt_yn(n_old = c(30, 80), n_trials = c(100, 100),
#'         stimulus = c(0, 1), d = 1.5, criterion = 0.9,
#'         log = TRUE)
#'
#' # Unequal variance from a fitted model: sdt_yn() reports sdratio on its log
#' # link, so exponentiate before passing it here
#' dsdt_yn(n_old = 80, n_trials = 100, stimulus = 1,
#'         d = 1.5, criterion = 0.9, sdratio = exp(0.375))
dsdt_yn <- function(n_old, n_trials, stimulus, d, criterion = NULL,
                    bias = NULL, sdratio = 1,
                    dist = c("normal", "gumbel_min", "gumbel_max", "logistic"),
                    log = FALSE) {
  dist <- match.arg(dist)
  stopif(anyNA(n_old), "n_old must not contain NA")
  stopif(anyNA(n_trials), "n_trials must not contain NA")
  stopif(any(n_old < 0), "n_old must be non-negative")
  stopif(any(n_trials < 1), "n_trials must be positive")
  # %in% compares a factor as character, so the value check below passes and the
  # arithmetic in .sdt_eta() then returns a silent NA; NULL is an empty argument
  stopif(!is.null(stimulus) && !is.numeric(stimulus) && !is.logical(stimulus),
         "stimulus must be numeric or logical, coded 0 (noise) or 1 (signal); \\
         found {class(stimulus)[1]}")
  stopif(any(!stimulus %in% c(0L, 1L)),
         "stimulus must be 0 (noise) or 1 (signal)")
  stopif(any(sdratio <= 0), "sdratio must be positive")
  n <- .obs_length(n_old, n_trials, stimulus, d, sdratio, optional = list(criterion, bias))
  if (n == 0L) return(numeric(0))
  # the counts carry the shape, the parameters do not: lchoose(n_trials, n_old)
  # gave the result those of n_trials, or of n_old when it was longer, before
  # bmm 1.5.0
  shape <- .obs_template(n, n_trials, if (length(n_old) > length(n_trials)) n_old)
  n_old <- rep_len(n_old, n)
  n_trials <- rep_len(n_trials, n)
  stopif(any(n_old > n_trials), "n_old must not exceed n_trials")
  stimulus <- rep_len(stimulus, n)
  d <- rep_len(d, n)
  sdratio <- rep_len(sdratio, n)
  if (!is.null(criterion)) criterion <- rep_len(criterion, n)
  if (!is.null(bias)) bias <- rep_len(bias, n)
  criterion <- .sdt_resolve_criterion(criterion, bias, d, sdratio)

  eta <- .sdt_eta(d, criterion, stimulus, sdratio)
  # assembled on the log scale to match sdt_yn_lpmf: the probability scale
  # underflows to 0 or 1 in the tails, which would return -Inf here while Stan
  # stays finite, silently poisoning log_lik() and loo()
  out <- lchoose(n_trials, n_old) +
    times_nonzero(n_old, .sdt_log_p_old(eta, dist)) +
    times_nonzero(n_trials - n_old, .sdt_log_p_new(eta, dist))
  shape[] <- if (log) out else exp(out)
  shape
}


#' @rdname sdt_yn_dist
#' @export
#' @examples
#' # Generate yes/no SDT data for a design
#' dat <- expand.grid(id = 1:20, stimulus = c(0L, 1L))
#' dat$n_trials <- 100L
#' dat$n_old <- rsdt_yn(nrow(dat), dat$n_trials, dat$stimulus,
#'                      d = 1.5, criterion = 0.9)
#' head(dat)
rsdt_yn <- function(n, n_trials, stimulus, d, criterion = NULL,
                    bias = NULL, sdratio = 1,
                    dist = c("normal", "gumbel_min", "gumbel_max", "logistic")) {
  dist <- match.arg(dist)
  n <- .n_draws(n)
  stopif(any(n_trials < 1), "n_trials must be positive")
  stopif(!is.numeric(stimulus) && !is.logical(stimulus),
         "stimulus must be numeric or logical, coded 0 (noise) or 1 (signal); \\
         found {class(stimulus)[1]}")
  stopif(any(!stimulus %in% c(0L, 1L)),
         "stimulus must be 0 (noise) or 1 (signal)")
  stopif(any(sdratio <= 0), "sdratio must be positive")
  # a NULL d or sdratio gave NA draws before bmm 1.5.0, as an empty one does;
  # rep_len() keeps a factor a factor, so that it still gives NA draws
  d <- rep_len(if (is.null(d)) NA_real_ else d, n)
  sdratio <- rep_len(if (is.null(sdratio)) NA_real_ else sdratio, n)
  if (!is.null(criterion)) criterion <- rep_len(criterion, n)
  if (!is.null(bias)) bias <- rep_len(bias, n)
  criterion <- .sdt_resolve_criterion(criterion, bias, d, sdratio)

  eta <- .sdt_eta(d, criterion, rep_len(stimulus, n), sdratio)
  stats::rbinom(n, rep_len(n_trials, n), exp(.sdt_log_p_old(eta, dist)))
}


############################################################################# !
# M-AFC SDT DISTRIBUTION FUNCTIONS                                        ####
############################################################################# !

# Quadrature tables for .mafc_pc_r, mirroring the Stan tables in
# inst/stan_chunks/sdt_mafc_functions.stan: 40-point Gauss-Hermite (normal) and
# 64-point Gauss-Legendre on [0, 1] (logistic)
.mafc_gh_nodes <- c(
  -1.14533778415487379e+01, -1.04815605346742640e+01, -9.67355636693402765e+00, -8.94950454385556249e+00,
  -8.27894062365948535e+00, -7.64616376454146440e+00, -7.04173840645382576e+00, -6.45942337758375906e+00,
  -5.89480567537201416e+00, -5.34460544572008622e+00, -4.80628719209386723e+00, -4.27782615636274777e+00,
  -3.75755977616898207e+00, -3.24408873299986844e+00, -2.73620834046542960e+00, -2.23285921863486791e+00,
  -1.73309059063171489e+00, -1.23603200479915287e+00, -7.40870725285924792e-01, -2.46832896022723958e-01,
   2.46832896022727510e-01,  7.40870725285931897e-01,  1.23603200479916175e+00,  1.73309059063172377e+00,
   2.23285921863487502e+00,  2.73620834046543315e+00,  3.24408873299987022e+00,  3.75755977616898384e+00,
   4.27782615636274954e+00,  4.80628719209387523e+00,  5.34460544572008622e+00,  5.89480567537201683e+00,
   6.45942337758376706e+00,  7.04173840645382842e+00,  7.64616376454145907e+00,  8.27894062365947647e+00,
   8.94950454385555538e+00,  9.67355636693403120e+00,  1.04815605346742657e+01,  1.14533778415487308e+01
)
.mafc_gh_weights <- c(
   1.46183987386930516e-29,  4.82046794020072741e-25,  1.44860943155167746e-21,  1.12227520682703716e-18,
   3.38985344324777725e-16,  4.96808852919722085e-14,  4.03763858169491567e-12,  1.98911852602780986e-10,
   6.32589718854883025e-09,  1.36034242157482606e-07,  2.04889743608149897e-06,  2.22117714324753619e-05,
   1.77072928799239520e-04,  1.05587901690180051e-03,  4.77354488182319455e-03,  1.65378441425691192e-02,
   4.42745552022761890e-02,  9.21765791700618065e-02,  1.49921111763569481e-01,  1.91059009661991935e-01,
   1.91059009661987633e-01,  1.49921111763571979e-01,  9.21765791700600856e-02,  4.42745552022768551e-02,
   1.65378441425699553e-02,  4.77354488182340705e-03,  1.05587901690182349e-03,  1.77072928799244128e-04,
   2.22117714324759446e-05,  2.04889743608150575e-06,  1.36034242157490811e-07,  6.32589718854897914e-09,
   1.98911852602780831e-10,  4.03763858169524929e-12,  4.96808852919782859e-14,  3.38985344324820570e-16,
   1.12227520682709321e-18,  1.44860943155158925e-21,  4.82046794020079904e-25,  1.46183987386941726e-29
)
.mafc_gl_nodes <- c(
  3.47479132114081324e-04, 1.82994161402261213e-03, 4.49331426162824510e-03, 8.33187305768723352e-03,
  1.33365861050445123e-02, 1.94956001739736706e-02, 2.67943125707985619e-02, 3.52154139340299377e-02,
  4.47389314607484767e-02, 5.53422770024430966e-02, 6.70003009229536151e-02, 7.96853518737098421e-02,
  9.33673424386013417e-02, 1.08013820528329307e-01, 1.23590046369734252e-01, 1.40059074914194670e-01,
  1.57381843472883531e-01, 1.75517264372671455e-01, 1.94422322413803195e-01, 2.14052176898682944e-01,
  2.34360267990052940e-01, 2.55298427146473550e-01, 2.76816991373267984e-01, 2.98864921018004326e-01,
  3.21389920831166132e-01, 3.44338564004894487e-01, 3.67656418895616288e-01, 3.91288178129996389e-01,
  4.15177789788003682e-01, 4.39268590351939658e-01, 4.63503439106100479e-01, 4.87824853668287650e-01,
  5.12175146331712128e-01, 5.36496560893899632e-01, 5.60731409648060231e-01, 5.84822210211996207e-01,
  6.08711821870003611e-01, 6.32343581104383823e-01, 6.55661435995105624e-01, 6.78610079168834091e-01,
  7.01135078981995896e-01, 7.23183008626732016e-01, 7.44701572853526450e-01, 7.65639732009947283e-01,
  7.85947823101317056e-01, 8.05577677586196583e-01, 8.24482735627328656e-01, 8.42618156527116580e-01,
  8.59940925085805441e-01, 8.76409953630265970e-01, 8.91986179471670804e-01, 9.06632657561398769e-01,
  9.20314648126290269e-01, 9.32999699077046385e-01, 9.44657722997557014e-01, 9.55261068539251412e-01,
  9.64784586065969840e-01, 9.73205687429201438e-01, 9.80504399826026884e-01, 9.86663413894955488e-01,
  9.91668126942312989e-01, 9.95506685738372088e-01, 9.98170058385977610e-01, 9.99652520867886141e-01
)
.mafc_gl_weights <- c(
  8.91640360848292403e-04, 2.07351663028077990e-03, 3.25222898448934228e-03, 4.42337991318164214e-03,
  5.58406973006490056e-03, 6.73152394835961187e-03, 7.86301523801327153e-03, 8.97585788784879823e-03,
  1.00674115767644488e-02, 1.11350869041918748e-02, 1.21763512843553277e-02, 1.31887348575272928e-02,
  1.41698363071303297e-02, 1.51173285362008816e-02, 1.60289641774256156e-02, 1.69025809185709350e-02,
  1.77361066284417446e-02, 1.85275642701207242e-02, 1.92750765893085693e-02, 1.99768705663597619e-02,
  2.06312816213114793e-02, 2.12367575618269550e-02, 2.17918622646615483e-02, 2.22952790818779396e-02,
  2.27458139637090571e-02, 2.31423982906572012e-02, 2.34840914081049928e-02, 2.37700828574146442e-02,
  2.39996942982292662e-02, 2.41723811174017686e-02, 2.42877337207512492e-02, 2.43454785045694837e-02,
  2.43454785045695184e-02, 2.42877337207515927e-02, 2.41723811174016194e-02, 2.39996942982290164e-02,
  2.37700828574152270e-02, 2.34840914081047535e-02, 2.31423982906576141e-02, 2.27458139637086477e-02,
  2.22952790818782449e-02, 2.17918622646617877e-02, 2.12367575618269445e-02, 2.06312816213118297e-02,
  1.99768705663600533e-02, 1.92750765893081426e-02, 1.85275642701202004e-02, 1.77361066284411686e-02,
  1.69025809185707407e-02, 1.60289641774257301e-02, 1.51173285362012598e-02, 1.41698363071297347e-02,
  1.31887348575274056e-02, 1.21763512843555601e-02, 1.11350869041916285e-02, 1.00674115767651357e-02,
  8.97585788784880864e-03, 7.86301523801245968e-03, 6.73152394835926579e-03, 5.58406973006549817e-03,
  4.42337991318194831e-03, 3.25222898448917618e-03, 2.07351663028124350e-03, 8.91640360848207835e-04
)

# R-side probability correct for m-AFC, mirroring the Stan mafc_pc function.
# Taking the max of gumbel_max variates is what yields the softmax, so that is
# the branch with the closed form; gumbel_min gives the closed-form Gamma ratio.
# normal uses 40-point Gauss-Hermite quadrature (closed form Phi(d'/sqrt(2))
# at m = 2), logistic uses 64-point Gauss-Legendre on the probability scale.
# Vectorized over d and m (recycled to a common length). The rep(each =)
# factor aligns the per-observation exponent m - 1 with the column-major
# layout of the nodes-by-observations matrix from outer().
.mafc_pc_r <- function(d, m, dist = "normal") {
  if (dist == "gumbel_max") {
    return(1 / (1 + (m - 1) * exp(-d)))
  }
  if (dist == "gumbel_min") {
    return(exp(lgamma(1 + exp(-d)) + lgamma(m) - lgamma(m + exp(-d))))
  }

  n <- max(length(d), length(m))
  d <- rep_len(d, n)
  m <- rep_len(m, n)

  if (dist == "normal") {
    out <- stats::pnorm(d / sqrt(2))
    quad <- m != 2L
    if (any(quad)) {
      log_cdf <- stats::pnorm(outer(.mafc_gh_nodes, d[quad], "+"),
                              log.p = TRUE)
      log_terms <- log(.mafc_gh_weights) +
        log_cdf * rep(m[quad] - 1, each = length(.mafc_gh_nodes))
      out[quad] <- exp(matrixStats::colLogSumExps(log_terms))
    }
    return(out)
  }

  cdf_mat <- .sdt_dists[[dist]]$cdf(
    outer(.sdt_dists[[dist]]$qf(.mafc_gl_nodes), d, "+")
  )
  colSums(.mafc_gl_weights * cdf_mat^rep(m - 1, each = length(.mafc_gl_nodes)))
}


# R-side logit P(correct) for m-AFC, mirroring the Stan mafc_logit_pc function.
# The binomial is taken on the logit scale because P(correct) rounds to 1 once
# its complement falls under the double epsilon, at which point the density
# stops responding to d'. Each branch therefore reads log P(correct) and
# log(1 - P(correct)) off whichever side still resolves it and subtracts.
#
# The range that buys is not the range it responds over. Against adaptive
# integration of log(1 - P(correct)) at m = 4, the Stan normal branch's logit is
# accurate to about d' = 20 (relative error 4.9e-07; 3.2e-04 at 22, 1.0e-02 at
# 25, 5.8e-02 at 30, 2.7e-01 at 48), and it is Inf from d' = 48.25. Past 20 its
# slope is too steep (1.24 times the true slope at 30, 1.52 at 47.5) but keeps
# the right sign. That is still the better trade: the probability scale it
# replaced had a flat plateau from d' = 12 with no gradient at all, which a
# sampler random-walks through instead of rejecting.
.mafc_logit_pc_r <- function(d, m, dist = "normal") {
  if (dist == "gumbel_max") {
    return(d - log(m - 1))
  }

  n <- max(length(d), length(m))
  d <- rep_len(d, n)
  m <- rep_len(m, n)

  if (dist == "gumbel_min") {
    # Gamma(1 + e) Gamma(m) / Gamma(m + e) telescopes to prod(k / (k + e)), and
    # log1p still resolves the tiny e = exp(-d') at which the difference of
    # lgammas has cancelled to zero. Off the telescoped form this branch dies
    # at the same d' as the probability scale it was meant to rescue.
    k <- seq_len(max(m) - 1)
    terms <- log1p(outer(1 / k, exp(-d)))
    # e = exp(-d') overflows below d' = -709.78, so a masked cell multiplied by
    # zero would be NaN and would poison its column. Its unmasked neighbours
    # keep the Inf, so the column comes out -Inf, as it does in Stan.
    terms[outer(k, m, ">=")] <- 0
    log_pc <- -colSums(terms)
    return(log_pc - log(-expm1(log_pc)))
  }

  if (dist == "normal") {
    # 2-AFC has the closed form Phi(d'/sqrt(2)), whose logit is exact at any d'
    out <- .sdt_log_cdf(d / sqrt(2), dist) - .sdt_log_cdf(-d / sqrt(2), dist)
    quad <- m != 2L
    if (any(quad)) {
      out[quad] <- .mafc_logit_quad(d[quad], m[quad], dist,
                                    .mafc_gh_nodes, .mafc_gh_weights)
    }
    return(out)
  }

  .mafc_logit_quad(d, m, dist, .sdt_dists[[dist]]$qf(.mafc_gl_nodes),
                   .mafc_gl_weights)
}


# One sweep of the quadrature nodes yields both sides of the logit: the
# log-sum-exp keeps its relative precision as P(correct) -> 0, the sum of
# complements -- every term positive, so nothing cancels -- as P(correct) -> 1.
# Reading either side off the other is what loses the far tail.
.mafc_logit_quad <- function(d, m, dist, nodes, weights) {
  log_cdf <- .sdt_log_cdf(outer(nodes, d, "+"), dist) *
    rep(m - 1, each = length(nodes))
  # the weights sum to 1 only to rounding, so the complement can land above it
  matrixStats::colLogSumExps(log(weights) + log_cdf) -
    log(pmin(colSums(weights * -expm1(log_cdf)), 1))
}


# Binomial log-density from the logit of the success probability. A cell with no
# successes (or no failures) contributes nothing even where the corresponding
# log-probability underflows, but 0 * -Inf is NaN, so those terms are dropped.
.dbinom_logit <- function(n_correct, n_trials, logit_p) {
  lchoose(n_trials, n_correct) -
    ifelse(n_correct == 0, 0, n_correct * .log1p_exp(-logit_p)) -
    ifelse(n_correct == n_trials, 0, (n_trials - n_correct) * .log1p_exp(logit_p))
}


#' @title Distribution functions for dual-process SDT (DPSDT)
#'
#' @description Density and random generation for the dual-process signal
#'   detection model (Yonelinas, 1994), with recall-to-reject of new items
#'   (`Rn`; as in Yonelinas, 2024). Extends rating SDT with recollection
#'   probabilities `Ro` (old items recollected as old) and `Rn` (new items
#'   recall-rejected) that add mass to the most-confident rating category. These
#'   are the simulation counterparts of the `dpsdt` version of [sdt_rating()];
#'   here `Ro`/`Rn` are supplied directly as probabilities in `[0, 1]`.
#'
#' @name sdt_dpsdt_dist
#' @inheritSection bmm_distributions Vector arguments
#'
#' @inheritParams sdt_rating_dist
#' @param Ro Numeric vector in `[0, 1]`. Recollection probability for old
#'   (signal) items.
#' @param Rn Numeric vector in `[0, 1]`. Recall-to-reject probability for new
#'   (noise) items. Defaults to 0, the classic one-sided model, as the
#'   `dpsdt` version fixes it off unless `Rn` is in the formula.
#'
#' @return `dsdt_dpsdt` returns the (log-)density (multinomial probability).
#'   `rsdt_dpsdt` returns an integer matrix with one row per observation and
#'   one rating-count column per category (`r1` ... `rK`).
#'
#' @references
#' Yonelinas, A. P. (1994). Receiver-operating characteristics in recognition
#'   memory: Evidence for a dual-process model. \emph{Journal of Experimental
#'   Psychology: Learning, Memory, and Cognition}, \emph{20}(6), 1341--1354.
#'   \doi{10.1037/0278-7393.20.6.1341}
#'
#' Yonelinas, A. P. (2024). The role of recollection and familiarity in visual
#'   working memory: A mixture of threshold and signal detection processes.
#'   \emph{Psychological Review}, \emph{131}(2), 321--348.
#'   \doi{10.1037/rev0000432}
#'
#' @keywords distribution
#' @export
#' @examples
#' # Density for a single observation (K=4) with recollection of old items;
#' # Rn defaults to 0 (no recall-to-reject), the one-sided model
#' dsdt_dpsdt(counts = c(2, 8, 20, 70), stimulus = 1,
#'            d = 1.5, thresholds = c(0.25, 0.75, 1.25), Ro = 0.3)
dsdt_dpsdt <- function(counts, stimulus, d, thresholds, Ro, Rn = 0,
                       sdratio = 1,
                       dist = c("normal", "gumbel_min", "gumbel_max",
                                "logistic"),
                       log = FALSE) {
  dist <- match.arg(dist)
  stopif(any(sdratio <= 0), "sdratio must be positive")
  counts <- .counts_rows(counts)
  dimnames(counts) <- NULL
  K <- ncol(counts)
  thr <- rbind(thresholds)
  stopif(ncol(thr) != K - 1,
         "thresholds must have length K - 1 = {K - 1}")
  stopif(anyNA(counts), "counts must not contain NA")
  stopif(any(counts < 0), "counts must be non-negative")
  stopif(any(Ro < 0 | Ro > 1), "Ro must be a probability in [0, 1]")
  stopif(any(Rn < 0 | Rn > 1), "Rn must be a probability in [0, 1]")

  n <- .obs_length(stimulus, d, sdratio, Ro, Rn, rows = list(counts, thr))
  if (n == 0L) return(numeric(0))
  counts <- .recycle_obs(counts, n)
  stimulus <- rep_len(stimulus, n)
  stopif(any(!stimulus %in% c(0L, 1L)),
         "stimulus must be 0 (noise) or 1 (signal)")

  log_probs <- rbind(.sdt_dpsdt_category_log_probs(
    thr, rep_len(d, n), rep_len(sdratio, n), stimulus, dist,
    stats::qlogis(rep_len(Ro, n)), stats::qlogis(rep_len(Rn, n))
  ))
  log_dens <- lgamma(rowSums(counts) + 1) - rowSums(lgamma(counts + 1)) +
    rowSums(ifelse(counts == 0, 0, counts * log_probs))
  if (log) log_dens else exp(log_dens)
}


#' @rdname sdt_dpsdt_dist
#' @export
#' @examples
#' # Generate DPSDT rating data (K=4) for 10 subjects and both stimulus types
#' dat <- expand.grid(id = 1:10, stimulus = c(0L, 1L))
#' dat <- cbind(dat, rsdt_dpsdt(nrow(dat), 100, dat$stimulus, d = 1.5,
#'                              thresholds = c(0.25, 0.75, 1.25),
#'                              Ro = 0.3, Rn = 0.1))
#' head(dat)
rsdt_dpsdt <- function(n, n_trials, stimulus, d, thresholds, Ro, Rn = 0,
                       sdratio = 1,
                       dist = c("normal", "gumbel_min", "gumbel_max",
                                "logistic")) {
  dist <- match.arg(dist)
  n <- .n_draws(n)
  stopif(any(n_trials < 1), "n_trials must be positive")
  stopif(any(!stimulus %in% c(0L, 1L)),
         "stimulus must be 0 (noise) or 1 (signal)")
  stopif(any(Ro < 0 | Ro > 1), "Ro must be a probability in [0, 1]")
  stopif(any(Rn < 0 | Rn > 1), "Rn must be a probability in [0, 1]")
  stopif(any(sdratio <= 0), "sdratio must be positive")

  counts <- .count_matrix(n, paste0("r", seq_len(ncol(rbind(thresholds)) + 1L)))
  if (n == 0) {
    return(counts)
  }
  n_trials <- rep_len(as.integer(n_trials), n)
  probs <- rbind(.sdt_dpsdt_category_probs(rbind(thresholds),
                                           rep_len(d, n),
                                           rep_len(sdratio, n),
                                           rep_len(stimulus, n), dist,
                                           stats::qlogis(rep_len(Ro, n)),
                                           stats::qlogis(rep_len(Rn, n))))

  for (i in seq_len(n)) {
    counts[i, ] <- as.integer(stats::rmultinom(1, n_trials[i], probs[i, ]))
  }
  counts
}


#' @title Distribution functions for meta-d' SDT
#'
#' @description Density and random generation for the meta-d' model
#'   (Maniscalco & Lau, 2012). Confidence thresholds are placed using the
#'   metacognitive sensitivity `metad`, then rescaled so the total "old"/"new"
#'   response rates match what type-1 `d` predicts. These are the simulation
#'   counterparts of the `metad` version of [sdt_rating()]. The old/new
#'   boundary is the middle threshold, so the number of rating categories must
#'   be even (an odd number of `thresholds`).
#'
#' @name sdt_metad_dist
#' @inheritSection bmm_distributions Vector arguments
#'
#' @inheritParams sdt_rating_dist
#' @param metad Numeric vector. Metacognitive sensitivity (type-2 sensitivity),
#'   on the same scale as `d` (\eqn{d'}, or \eqn{d_a} when `sdratio` is not
#'   1), so the M-ratio `metad / d` is
#'   unaffected by `sdratio`. `metad = d` corresponds to ideal metacognition
#'   (recovers rating SDT).
#'
#' @return `dsdt_metad` returns the (log-)density (multinomial probability).
#'   `rsdt_metad` returns an integer matrix with one row per observation and
#'   one rating-count column per category (`r1` ... `rK`).
#'
#' @references
#' Maniscalco, B., & Lau, H. (2012). A signal detection theoretic approach for
#'   estimating metacognitive sensitivity from confidence ratings.
#'   \emph{Consciousness and Cognition}, \emph{21}(1), 422--430.
#'   \doi{10.1016/j.concog.2011.09.021}
#'
#' @keywords distribution
#' @export
#' @examples
#' # Density for a single observation (K=4) with imperfect metacognition
#' dsdt_metad(counts = c(5, 15, 25, 55), stimulus = 1,
#'            d = 1.5, thresholds = c(0.25, 0.75, 1.25), metad = 1.0)
dsdt_metad <- function(counts, stimulus, d, thresholds, metad,
                       sdratio = 1,
                       dist = c("normal", "gumbel_min", "gumbel_max",
                                "logistic"),
                       log = FALSE) {
  dist <- match.arg(dist)
  stopif(any(sdratio <= 0), "sdratio must be positive")
  counts <- .counts_rows(counts)
  dimnames(counts) <- NULL
  K <- ncol(counts)
  thr <- rbind(thresholds)
  stopif(ncol(thr) != K - 1,
         "thresholds must have length K - 1 = {K - 1}")
  stopif(K %% 2L != 0L,
         "meta-d' needs an even number of rating categories, one old/new \\
         boundary with confidence levels on either side; counts has {K}")
  stopif(anyNA(counts), "counts must not contain NA")
  stopif(any(counts < 0), "counts must be non-negative")

  n <- .obs_length(stimulus, d, metad, sdratio, rows = list(counts, thr))
  if (n == 0L) return(numeric(0))
  counts <- .recycle_obs(counts, n)
  stimulus <- rep_len(stimulus, n)
  stopif(any(!stimulus %in% c(0L, 1L)),
         "stimulus must be 0 (noise) or 1 (signal)")

  log_probs <- rbind(.sdt_metad_category_log_probs(
    thr, rep_len(d, n), rep_len(sdratio, n), stimulus, dist, rep_len(metad, n)
  ))
  log_dens <- lgamma(rowSums(counts) + 1) - rowSums(lgamma(counts + 1)) +
    rowSums(ifelse(counts == 0, 0, counts * log_probs))
  if (log) log_dens else exp(log_dens)
}


#' @rdname sdt_metad_dist
#' @export
#' @examples
#' # Generate meta-d' rating data (K=4) for 10 subjects and both stimulus types
#' dat <- expand.grid(id = 1:10, stimulus = c(0L, 1L))
#' dat <- cbind(dat, rsdt_metad(nrow(dat), 100, dat$stimulus, d = 1.5,
#'                              thresholds = c(0.25, 0.75, 1.25), metad = 1.0))
#' head(dat)
rsdt_metad <- function(n, n_trials, stimulus, d, thresholds, metad,
                       sdratio = 1,
                       dist = c("normal", "gumbel_min", "gumbel_max",
                                "logistic")) {
  dist <- match.arg(dist)
  n <- .n_draws(n)
  stopif(any(n_trials < 1), "n_trials must be positive")
  stopif(any(!stimulus %in% c(0L, 1L)),
         "stimulus must be 0 (noise) or 1 (signal)")
  stopif(any(sdratio <= 0), "sdratio must be positive")
  stopif(ncol(rbind(thresholds)) %% 2L != 1L,
         "meta-d' needs an even number of rating categories, one old/new \\
         boundary with confidence levels on either side, so an odd number \\
         of thresholds")

  counts <- .count_matrix(n, paste0("r", seq_len(ncol(rbind(thresholds)) + 1L)))
  if (n == 0) {
    return(counts)
  }
  n_trials <- rep_len(as.integer(n_trials), n)
  probs <- rbind(.sdt_metad_category_probs(rbind(thresholds),
                                           rep_len(d, n),
                                           rep_len(sdratio, n),
                                           rep_len(stimulus, n), dist,
                                           rep_len(metad, n)))

  for (i in seq_len(n)) {
    counts[i, ] <- as.integer(stats::rmultinom(1, n_trials[i], probs[i, ]))
  }
  counts
}


#' @title Distribution functions for m-AFC SDT
#'
#' @description Density and random generation for m-alternative forced choice
#'   signal detection theory (DeCarlo, 2012). Models accuracy in tasks where
#'   one of `m` alternatives contains the signal. Only the `d` parameter
#'   is estimated (no criterion). All arguments are recycled to the length of
#'   the longest one, so passing vectors of `d`, `m`, or `n_trials`
#'   generates (or evaluates) one observation per element.
#'
#' @name sdt_mafc_dist
#' @inheritSection bmm_distributions Vector arguments
#'
#' @param n_correct Integer vector. Number of correct responses.
#' @param n_trials Integer vector. Total number of trials per observation.
#' @param m Integer vector. Number of alternatives per observation. Must be
#'   at least 2.
#' @param d Numeric vector. Sensitivity \eqn{d'}: the distance between the
#'   signal and distractor distributions in SD units. m-AFC assumes a common
#'   scale for the two distributions, so this is also the balanced index
#'   \eqn{d_a} that [sdt_yn()] reports.
#' @inheritParams SDTdist
#' @param log Logical. If `TRUE`, returns log-density (default `FALSE`).
#' @param n Integer. Number of observations to generate. `n_trials`, `m`, and
#'   `d` are recycled to this length.
#'
#' @return `dsdt_mafc` returns the (log-)density (binomial probability).
#'   `rsdt_mafc` returns an integer vector with the number of correct
#'   responses per observation.
#'
#' @references
#' DeCarlo, L. T. (2012). On a signal detection approach to m-alternative
#'   forced choice with bias, with maximum likelihood and Bayesian approaches
#'   to estimation. \emph{Journal of Mathematical Psychology}, \emph{56}(3),
#'   196--207. \doi{10.1016/j.jmp.2012.02.004}
#'
#' @keywords distribution
#' @export
#' @examples
#' # 4-AFC density
#' dsdt_mafc(n_correct = 80, n_trials = 100, m = 4, d = 1.5)
dsdt_mafc <- function(n_correct, n_trials, m, d,
                      dist = c("normal", "gumbel_min", "gumbel_max",
                               "logistic"),
                      log = FALSE) {
  dist <- match.arg(dist)
  stopif(anyNA(m), "m must not contain NA")
  stopif(anyNA(n_correct), "n_correct must not contain NA")
  stopif(anyNA(n_trials), "n_trials must not contain NA")
  stopif(any(m < 2), "m must be an integer >= 2")

  n <- .obs_length(n_correct, n_trials, m, d)
  if (n == 0L) return(numeric(0))
  n_correct <- rep_len(n_correct, n)
  n_trials <- rep_len(n_trials, n)

  stopif(any(n_correct < 0), "n_correct must be non-negative")
  stopif(any(n_correct > n_trials), "n_correct must not exceed n_trials")

  out <- .dbinom_logit(n_correct, n_trials,
                       .mafc_logit_pc_r(rep_len(d, n),
                                        rep_len(as.integer(m), n), dist))
  if (log) out else exp(out)
}


#' @rdname sdt_mafc_dist
#' @export
#' @examples
#' # Generate 4-AFC data for 20 subjects with varying sensitivity
#' dat <- data.frame(id = 1:20, n_trials = 200L)
#' dat$n_correct <- rsdt_mafc(nrow(dat), dat$n_trials, m = 4,
#'                            d = rnorm(20, 1.5, 0.4))
#' head(dat)
rsdt_mafc <- function(n, n_trials, m, d,
                      dist = c("normal", "gumbel_min", "gumbel_max",
                               "logistic")) {
  dist <- match.arg(dist)
  n <- .n_draws(n)
  stopif(any(m < 2), "m must be an integer >= 2")
  stopif(any(n_trials < 1), "n_trials must be positive")
  # the gumbel_min logit takes max(m) of the recycled m, which is empty here
  if (n == 0) {
    return(integer(0))
  }

  # the logit is the scale dsdt_mafc() evaluates on, and plogis() cannot leave
  # [0, 1]; .mafc_pc_r() can, and does -- its gumbel_min lgamma difference has
  # cancelled by d' = -34, returning 7.9e13 at -36.4 (rbinom gives NA) and
  # exactly 1 from -40, where the model puts P(correct) near 4e-18
  stats::rbinom(n, n_trials,
                stats::plogis(.mafc_logit_pc_r(rep_len(d, n),
                                               rep_len(as.integer(m), n),
                                               dist)))
}


# Gauss-Hermite rule for the probabilists' weight (the standard normal density),
# built by Golub-Welsch on the Hermite Jacobi matrix so that any node count is
# available without shipping hand-copied constants. Cached, because the
# eigendecomposition is far too slow to repeat inside a likelihood.
.gh_cache <- new.env(parent = emptyenv())

.gh_rule <- function(n) {
  key <- as.character(n)
  cached <- .gh_cache[[key]]
  if (!is.null(cached)) return(cached)
  out <- .golub_welsch(sqrt(seq_len(n - 1L)), mass = 1)
  .gh_cache[[key]] <- out
  out
}

# Gauss-Legendre rule on [-1, 1], the same way. Eigenvalues come out symmetric
# only to rounding; they are symmetrized so that a node's mirror is exactly its
# negative, which lets the ranking kernel read Phi(-x) off the mirrored node.
.gl_cache <- new.env(parent = emptyenv())

.gl_rule <- function(n) {
  key <- as.character(n)
  cached <- .gl_cache[[key]]
  if (!is.null(cached)) return(cached)
  i <- seq_len(n - 1L)
  rule <- .golub_welsch(i / sqrt(4 * i^2 - 1), mass = 2)
  out <- list(nodes = (rule$nodes - rev(rule$nodes)) / 2,
              weights = (rule$weights + rev(rule$weights)) / 2)
  .gl_cache[[key]] <- out
  out
}

# nodes and weights of the Gauss rule whose symmetric Jacobi matrix has a zero
# diagonal and the given off-diagonal; `mass` is the weight function's integral
.golub_welsch <- function(offdiag, mass) {
  n <- length(offdiag) + 1L
  i <- seq_along(offdiag)
  jacobi <- matrix(0, n, n)
  jacobi[cbind(i, i + 1L)] <- offdiag
  jacobi[cbind(i + 1L, i)] <- offdiag
  e <- eigen(jacobi, symmetric = TRUE)
  ord <- order(e$values)
  list(nodes = e$values[ord], weights = mass * (e$vectors[1, ord])^2)
}

# Gaussian ranking integrates the lure terms Phi(x)^(m-r) Phi(-x)^(r-1) against
# the target density, and which rule does that well depends on which of the two
# is narrower. The lure terms change on a scale of one noise SD. For sdratio <=
# 1 the target density is the narrower one, and Gauss-Hermite weighted by it
# sees the lure terms as smooth (the .ranking_gh_n() ladders). For sdratio > 1
# the lure terms are the narrower ones -- 1/sdratio in Hermite node units -- and
# a fixed Hermite rule under-resolves them: the free ladder was off by 2e-4 at a
# ratio of 3 and 3e-2 at 8. That branch therefore integrates on the noise axis
# instead (.ranking_gl_rule()).
#
# How many Hermite nodes the sdratio <= 1 branch needs. The set size makes the
# integrand harder (the CDF power concentrates the mass in a tail), and
# Gauss-Hermite converges fast but NON-uniformly, so a single fixed count is
# either wasteful or wrong. Measured against adaptive quadrature over d_a in
# [-1, 4] and sdratio in [0.05, 1]: the equal-variance ladder, which Stan
# compiles when sdratio is fixed, holds max error below 6e-9 through m = 20;
# the free ladder, which R always uses and Stan compiles when sdratio is
# estimated, below 6e-10.
.ranking_gh_n <- function(max_m, free_sdratio) {
  if (free_sdratio) {
    counts <- c(32L, 48L, 64L, 80L, 96L, 128L)
    breaks <- c(2, 3, 4, 5, 6)
  } else {
    counts <- c(20L, 24L, 32L, 40L, 48L, 64L, 80L, 96L, 128L)
    breaks <- c(2, 3, 4, 6, 8, 10, 12, 16)
  }
  counts[findInterval(max_m, breaks, left.open = TRUE) + 1L]
}

# The sdratio > 1 rule: Gauss-Legendre on x in [-half_width, half_width] of the
# noise axis, with the target density evaluated at each node. Past the nodes the
# lure terms are 1 for one rank and 0 for the others (rank 1 above, rank m
# below), so the target mass out there is added in closed form; what that drops
# is at most (m - 1) * Phi(-6) per rank, 6.9e-9 at m = 8. That bound is
# absolute: for rank 2 (and m - 1) the integrand peaks near d / 2 just above
# sdratio = 1, so the dropped part is a growing share of a small probability;
# log p is off by 1e-6 at |d| = 5.5, 6e-6 at |d| = 6 and 0.06 at |d| = 10, and
# steps by as much at sdratio = 1. Measured against adaptive quadrature over
# d_a in [-1, 4] and sdratio in (1, 8]: 48 nodes hold max error below 2.4e-10
# through m = 8 and 7e-7 at m = 16, and 64 nodes 4.2e-9 through m = 20 (on a
# coarser grid); the two rules meet at sdratio = 1 within 1.5e-10. The weights
# carry the half width and the normal density's 1 / sqrt(2 pi), and `cdf` holds
# Phi at the nodes, so the kernel needs no Phi of a parameter inside the sum.
.ranking_gl_rule <- function(max_m) {
  half_width <- 6
  gl <- .gl_rule(if (max_m <= 8) 48L else 64L)
  nodes <- half_width * gl$nodes
  list(nodes = nodes,
       weights = half_width * gl$weights / sqrt(2 * pi),
       cdf = stats::pnorm(nodes),
       half_width = half_width)
}

# Rank probability P(target rank = rank_pos | set size m). Mirrors the Stan
# sdt_ranking_logp / sdt_ranking_uv_logp kernels; shared by the density,
# generator, and the sdt_ranking_logmu R companion. Vectorized over d and
# sdratio (log SD ratio) for a scalar rank_pos and m; the rep(each =) factor
# aligns per-draw d with the column-major nodes-by-draws matrix.
#
# The Stan gumbel_min kernel keeps the four lgamma calls rather than this
# telescoped form, because the loop costs O(m) per rank. Its lgamma difference
# cancels once exp(-d) is large: measured on the compiled kernel, log p is off
# by up to 2.8e-6 at d = -20 and 0.11 at d = -30 (m <= 8; R's lgamma gives
# 5e-2 there), which the default prior never reaches. The Stan normal kernel
# takes the upper tail as Phi(-eta), because 1 - Phi(eta) loses its relative
# precision long before Phi rounds to 1 (log p off by 1.8e-5 at d = 10 for
# sigma = 0.5, m = 2; 2.3e-6 at sigma = 1).
.ranking_prob_r <- function(d, rank_pos, m, dist = "gumbel_min",
                            sdratio = 0) {
  if (dist == "gumbel_min") {
    # the gamma ratio of sdt_ranking_logp() telescoped into
    # -d + lgamma(m) - lgamma(k) - sum_{j = k-1}^{m-1} log(j + exp(-d)), whose
    # j = 0 term cancels the -d; as a difference of lgammas it sums to m, not
    # 1, at d = -40. log(j + exp(-d)) is taken off whichever term dominates, so
    # it survives d < -709, where exp(-d) overflows
    log_p <- lgamma(m) - lgamma(rank_pos) - if (rank_pos > 1) d else 0
    for (j in seq(max(rank_pos - 1, 1), length.out = m - max(rank_pos - 1, 1))) {
      log_p <- log_p - (pmax(log(j), -d) + log1p(exp(-abs(log(j) + d))))
    }
    exp(log_p)
  } else {
    n <- max(length(d), length(sdratio))
    sigma <- rep_len(exp(sdratio), n)
    # `d` is d_a; the separation in noise-SD units is d * the RMS scale, so the
    # equal-variance case (sigma = 1) leaves eta untouched.
    delta <- rep_len(d, n) * .sdt_rms_scale(sigma)
    narrow <- sigma <= 1
    p <- numeric(n)
    if (any(narrow)) {
      p[narrow] <- .ranking_prob_gh(delta[narrow], sigma[narrow], rank_pos, m)
    }
    if (!all(narrow)) {
      p[!narrow] <- .ranking_prob_gl(delta[!narrow], sigma[!narrow], rank_pos, m)
    }
    p
  }
}

# Deliberately the free-sdratio ladder regardless of the sdratio values: this
# kernel serves log_lik/posterior_epred and the d*/r* functions, where accuracy
# matters and speed does not, and a count inferred from the values would make
# the result depend on how calls are batched (a vector holding one exact zero
# would quadrature differently from that element alone). configure_model() may
# compile Stan with the cheaper equal-variance ladder; both sit inside the
# measured tolerance, so the two agree to ~1e-8.
.ranking_prob_gh <- function(delta, sigma, rank_pos, m) {
  gh <- .gh_rule(.ranking_gh_n(m, free_sdratio = TRUE))
  eta <- outer(gh$nodes, sigma) + rep(delta, each = length(gh$nodes))
  log_terms <- log(gh$weights) +
    (m - rank_pos) * stats::pnorm(eta, log.p = TRUE) +
    (rank_pos - 1) * stats::pnorm(eta, lower.tail = FALSE, log.p = TRUE)
  exp(lchoose(m - 1, rank_pos - 1) + matrixStats::colLogSumExps(log_terms))
}

# The binomial coefficient is 1 for the two ranks that receive a tail, so the
# tails can join the sum before it is scaled, as they do in Stan.
.ranking_prob_gl <- function(delta, sigma, rank_pos, m) {
  gl <- .ranking_gl_rule(m)
  lure <- gl$cdf^(m - rank_pos) * rev(gl$cdf)^(rank_pos - 1)
  z <- outer(gl$nodes, delta, "-") / rep(sigma, each = length(gl$nodes))
  body <- colSums(gl$weights * lure * exp(-0.5 * z^2)) / sigma
  tails <- (rank_pos == 1) * stats::pnorm((delta - gl$half_width) / sigma) +
    (rank_pos == m) * stats::pnorm((-gl$half_width - delta) / sigma)
  choose(m - 1, rank_pos - 1) * body + tails
}

# All rank probabilities (ranks 1..m), normalized. Returns a length-m vector
# for scalar input and an observations-by-m matrix for vectorized input.
.ranking_all_probs_r <- function(d, m, dist = "gumbel_min",
                                 sdratio = 0) {
  n <- max(length(d), length(sdratio))
  probs <- vapply(seq_len(m), function(r) {
    .ranking_prob_r(rep_len(d, n), r, m, dist, rep_len(sdratio, n))
  }, numeric(n))
  if (n == 1) probs / sum(probs) else probs / rowSums(probs)
}


#' @title Distribution functions for Ranking SDT
#'
#' @description Density and random generation for ranking signal detection
#'   theory (Meyer-Grant et al., 2026). Models rank ordering of m items by
#'   perceived strength. Only `d` is estimated (no criterion or stimulus
#'   column). Supports Gumbel-min (closed form) and Gaussian UV-SDT
#'   (numerical integration).
#'
#' @name sdt_ranking_dist
#' @inheritSection bmm_distributions Vector arguments
#'
#' @param counts Integer matrix with one row per observation and one rank-count
#'   column per rank position (1 = most likely target), or a vector for a
#'   single observation. A data frame is read as the matrix of its rows.
#'   Columns beyond a row's set size `m` must be 0.
#' @param d Numeric vector. Sensitivity: the distance between the target and
#'   lure distributions. It is \eqn{d'} when `sdratio` is 1 and, for
#'   `dist = "gumbel_min"`, the \eqn{g'} of Meyer-Grant et al. (2026). With
#'   another `sdratio` it is the balanced index \eqn{d_a} that [sdt_yn()]
#'   reports (in root-mean-square SD units).
#' @param m Integer vector. Number of ranked items per observation. Must be
#'   at least 2 and no larger than the number of count columns.
#' @param sdratio Numeric vector. Ratio of signal to noise standard deviations
#'   (default 1, i.e., equal variance). Must be positive. Read only with
#'   `dist = "normal"`; with `dist = "gumbel_min"` any value other than 1
#'   stops.
#' @param dist Character. The distribution assumed for the latent evidence:
#'   "gumbel_min" (default), the smallest extreme value distribution with
#'   cumulative distribution function \eqn{1 - \exp(-\exp(x))}, evaluated in
#'   closed form; or "normal", Gaussian UV-SDT by numerical integration.
#' @param log Logical. If `TRUE`, returns log-density (default `FALSE`).
#' @param n Integer. Number of observations to generate. `n_trials`, `m`,
#'   `d`, and `sdratio` are recycled to this length.
#' @param n_trials Integer vector. Number of ranking trials per observation.
#'
#' @return `dsdt_ranking` returns the (log-)density (multinomial probability).
#'   `rsdt_ranking` returns an integer matrix with one row per observation and
#'   one rank-count column per rank position, `rank1` to `rank<M>`, where `M`
#'   is the largest `m` of the draws; with `n = 0` it is the largest of all
#'   `m` given. Rows with a smaller set size have structural zeros in the
#'   surplus columns, matching the wide format [sdt_ranking()] expects.
#'
#' @section Parameter scales:
#' These functions take `sdratio` as the ratio itself, while [sdt_ranking()]
#' estimates its logarithm (0 = equal variance): a fitted `sdratio` of 0.375 is
#' a ratio of `exp(0.375) = 1.455`, and passing `0.375` here instead asks for a
#' signal distribution 2.7 times narrower than the noise. That is a legal
#' value and raises no error, so exponentiate first. `d` carries across
#' unchanged.
#'
#' @references
#' Meyer-Grant, C. G., Kellen, D., Harding, S. M., & Singmann, H. (2026).
#'   Extreme-value signal detection theory for recognition memory: The
#'   parametric road not taken. \emph{Psychological Review}. Advance online
#'   publication. \doi{10.1037/rev0000615}
#'
#' @keywords distribution
#' @export
#' @examples
#' # Gumbel-min ranking density
#' dsdt_ranking(counts = c(40, 30, 20, 10), m = 4, d = 1.0)
dsdt_ranking <- function(counts, m, d, sdratio = 1,
                         dist = c("gumbel_min", "normal"),
                         log = FALSE) {
  dist <- match.arg(dist)
  stopif(any(sdratio <= 0), "sdratio must be positive")
  stopif(dist == "gumbel_min" && any(sdratio != 1),
         "sdratio is read only with dist = \"normal\"; with dist = \"gumbel_min\" \\
         it must be 1. Use dist = \"normal\" for unequal-variance ranking.")
  counts <- .counts_rows(counts)
  n <- .obs_length(m, d, sdratio, rows = list(counts))
  if (n == 0L) return(numeric(0))
  counts <- .recycle_obs(counts, n)
  stopif(anyNA(m), "m must not contain NA")
  m <- rep_len(as.integer(m), n)
  d <- rep_len(d, n)
  sdratio <- rep_len(sdratio, n)

  stopif(any(m < 2), "m must be an integer >= 2")
  stopif(any(m > ncol(counts)),
         "m must not exceed the number of count columns")
  stopif(anyNA(counts), "counts must not contain NA")
  stopif(any(counts < 0), "counts must be non-negative")
  stopif(any(counts[col(counts) > m] != 0),
         "Count columns beyond the row's set size (m) must be 0")

  log_dens <- numeric(n)
  for (m_i in unique(m)) {
    idx <- which(m == m_i)
    probs <- rbind(.ranking_all_probs_r(d[idx], m_i, dist,
                                        log(sdratio[idx])))
    cnt <- counts[idx, seq_len(m_i), drop = FALSE]
    log_dens[idx] <- lgamma(rowSums(cnt) + 1) - rowSums(lgamma(cnt + 1)) +
      rowSums(cnt * log(probs))
  }
  if (log) log_dens else exp(log_dens)
}


#' @rdname sdt_ranking_dist
#' @export
#' @examples
#' # Generate ranking data (m=4, Gumbel-min) for 10 subjects
#' dat <- data.frame(id = 1:10, set_size = 4L)
#' dat <- cbind(dat, rsdt_ranking(10, 100, m = 4, d = 1.0))
#' head(dat)
rsdt_ranking <- function(n, n_trials, m, d, sdratio = 1,
                         dist = c("gumbel_min", "normal")) {
  dist <- match.arg(dist)
  n <- .n_draws(n)
  stopif(any(n_trials < 1), "n_trials must be positive")
  stopif(any(m < 2), "m must be an integer >= 2")
  stopif(any(sdratio <= 0), "sdratio must be positive")
  stopif(dist == "gumbel_min" && any(sdratio != 1),
         "sdratio is read only with dist = \"normal\"; with dist = \"gumbel_min\" \\
         it must be 1. Use dist = \"normal\" for unequal-variance ranking.")

  # with no draws the columns follow the largest set size given
  if (n == 0) {
    return(.count_matrix(0, paste0("rank", seq_len(max(m)))))
  }
  n_trials <- rep_len(as.integer(n_trials), n)
  m <- rep_len(as.integer(m), n)
  d <- rep_len(d, n)
  sdratio <- rep_len(sdratio, n)

  counts <- .count_matrix(n, paste0("rank", seq_len(max(m))))
  for (m_i in unique(m)) {
    idx <- which(m == m_i)
    probs <- rbind(.ranking_all_probs_r(d[idx], m_i, dist,
                                        log(sdratio[idx])))
    for (k in seq_along(idx)) {
      counts[idx[k], seq_len(m_i)] <-
        as.integer(stats::rmultinom(1, n_trials[idx[k]], probs[k, ]))
    }
  }
  counts
}


# Category log-probabilities from thresholds: the noise cdf differenced into K
# interval masses. `d` is d_a, so the separation in noise units is
# d * .sdt_rms_scale(sdratio); the thresholds are NOT rescaled, they stay on the
# noise-standardized axis, measured from the noise mean. sdratio is the signal/noise SD ratio on the natural
# scale, and the unequal-variance scaling of signal trials lives here alone (the
# Stan counterpart is sdt_rating_logmu_cat). Vectorized over observations:
# thresholds may be an n-by-(K-1) matrix (or a vector, recycled across rows)
# and d/sdratio/stimulus vectors. Returns an n-by-K matrix, or a length-K
# vector when all inputs describe a single observation.
#
# An interval above 0 is taken as the difference of two upper tails and one
# below it as the difference of two lower tails, as in Stan: on the other side
# both cdf values round to the same number, which returned -Inf, or a clamped
# probability, for a category that still has mass.
.sdt_category_log_probs <- function(thresholds, d, sdratio, stimulus, dist) {
  thr <- rbind(thresholds)
  dimnames(thr) <- NULL
  n <- max(nrow(thr), length(d), length(sdratio), length(stimulus))
  if (nrow(thr) != n) thr <- thr[rep_len(seq_len(nrow(thr)), n), , drop = FALSE]
  stimulus <- rep_len(stimulus, n)
  sdratio <- rep_len(sdratio, n)

  shift <- rep_len(d, n) * .sdt_rms_scale(sdratio) * stimulus
  scale <- ifelse(stimulus == 1, sdratio, 1)
  eta <- (thr - shift) / scale
  lower <- cbind(-Inf, eta)
  upper <- cbind(eta, Inf)

  out <- matrix(NA_real_, n, ncol(lower))
  above <- lower > 0
  out[above] <- log_diff_exp(.sdt_log_ccdf(lower[above], dist),
                             .sdt_log_ccdf(upper[above], dist))
  out[!above] <- log_diff_exp(.sdt_log_cdf(upper[!above], dist),
                              .sdt_log_cdf(lower[!above], dist))
  # -Inf minus -Inf: an interval so far out that both bounds underflow
  out[is.nan(out)] <- -Inf
  if (n == 1L && !is.matrix(thresholds)) out[1L, ] else out
}

.sdt_category_probs <- function(thresholds, d, sdratio, stimulus, dist) {
  exp(.sdt_category_log_probs(thresholds, d, sdratio, stimulus, dist))
}


# Dual-process category log-probabilities (Yonelinas, 1994; recall-to-reject of
# new items after Yonelinas, 2024): recollection adds mass to the most-confident
# category -- old items recollected as old (Ro) load the top category, new
# items recall-rejected (Rn) the bottom one -- on top of
# the familiarity SDT probabilities. Ro/Rn are on the logit scale, as in the
# model and in sdt_dpsdt_logmu_cat(), so a recollection probability near 1
# keeps its complement; the model's default of -100 is numerically 0. `d` is the
# familiarity distributions' d_a: recollection is a separate threshold process,
# so the d_a scaling belongs to the familiarity process alone. Vectorized like
# .sdt_category_log_probs().
.sdt_dpsdt_category_log_probs <- function(thresholds, d, sdratio, stimulus,
                                          dist, Ro, Rn) {
  out <- rbind(.sdt_category_log_probs(thresholds, d, sdratio, stimulus, dist))
  n <- nrow(out)
  stimulus <- rep_len(stimulus, n)
  rec <- ifelse(stimulus == 1, rep_len(Ro, n), rep_len(Rn, n))

  out <- out + stats::plogis(rec, lower.tail = FALSE, log.p = TRUE)
  loaded <- cbind(seq_len(n), ifelse(stimulus == 1, ncol(out), 1L))
  out[loaded] <- log_sum_exp(out[loaded], stats::plogis(rec, log.p = TRUE))
  if (n == 1L && !is.matrix(thresholds)) out[1L, ] else out
}

.sdt_dpsdt_category_probs <- function(thresholds, d, sdratio, stimulus, dist,
                                      Ro, Rn) {
  exp(.sdt_dpsdt_category_log_probs(thresholds, d, sdratio, stimulus, dist,
                                    Ro, Rn))
}


# Meta-d' category log-probabilities (Maniscalco & Lau, 2012): the confidence
# thresholds are read off the metacognitive sensitivity metad, then each side of
# the criterion is rescaled so its summed mass matches what the type-1 d
# implies. The criterion is threshold K/2, the old/new boundary, which only an
# even K has; sdt_rating() refuses the metad version at odd K. Each side's
# normaliser is a ratio of two lower tails ("new" side) or two upper tails
# ("old" side), taken in log space as in sdt_metad_logmu_cat(). Both d and metad
# are d_a indices converted by the same root-mean-square factor, which leaves
# the M-ratio metad/d unchanged and keeps the metad = d reduction to standard
# rating SDT exact under unequal variance. What the two spaces share is each
# threshold's distance from the midpoint between the means, so the thresholds,
# given from the noise mean of the type-1 space, move by half the difference
# between the two separations on the way into the meta-d' space. Vectorized
# like .sdt_category_log_probs().
.sdt_metad_category_log_probs <- function(thresholds, d, sdratio, stimulus,
                                          dist, metad) {
  thr <- rbind(thresholds)
  dimnames(thr) <- NULL
  n <- max(nrow(thr), length(d), length(metad), length(sdratio),
           length(stimulus))
  if (nrow(thr) != n) thr <- thr[rep_len(seq_len(nrow(thr)), n), , drop = FALSE]
  K <- ncol(thr) + 1L
  mid <- K %/% 2L
  stimulus <- rep_len(stimulus, n)
  sdratio <- rep_len(sdratio, n)
  metad <- rep_len(metad, n)

  sep_d <- rep_len(d, n) * .sdt_rms_scale(sdratio)
  sep_metad <- metad * .sdt_rms_scale(sdratio)
  thr_metad <- thr - (sep_d - sep_metad) / 2
  scale <- ifelse(stimulus == 1, sdratio, 1)
  eta_d <- (thr[, mid] - sep_d * stimulus) / scale
  eta_metad <- (thr_metad[, mid] - sep_metad * stimulus) / scale
  log_norm <- cbind(
    matrix(.sdt_log_cdf(eta_d, dist) - .sdt_log_cdf(eta_metad, dist), n, mid),
    matrix(.sdt_log_ccdf(eta_d, dist) - .sdt_log_ccdf(eta_metad, dist), n,
           K - mid)
  )

  out <- rbind(.sdt_category_log_probs(thr_metad, metad, sdratio, stimulus,
                                       dist)) +
    log_norm
  if (n == 1L && !is.matrix(thresholds)) out[1L, ] else out
}

.sdt_metad_category_probs <- function(thresholds, d, sdratio, stimulus, dist,
                                      metad) {
  exp(.sdt_metad_category_log_probs(thresholds, d, sdratio, stimulus, dist,
                                    metad))
}


# Place K - 1 ordered thresholds from their K - 2 adjacent interval widths:
# inc[, j] is the width of the interval between threshold j and threshold
# j + 1. With an even number of categories the criterion is the middle
# threshold (the old/new boundary). With an odd number there is no such
# boundary -- the middle category straddles it -- so the criterion is the
# centre of that category and the two thresholds around it sit half an
# interval away. Returns an n-by-(K - 1) matrix. The Stan counterpart is
# sdt_place_thresholds_rating() in sdt_rating_functions.stan.
.sdt_assemble_thresholds <- function(criterion, inc, n_ratings) {
  K1 <- n_ratings - 1L
  thr <- matrix(0, length(criterion), K1)
  if (n_ratings %% 2L == 0L) {
    lo <- hi <- n_ratings %/% 2L
    thr[, lo] <- criterion
  } else {
    lo <- (n_ratings - 1L) %/% 2L
    hi <- lo + 1L
    thr[, lo] <- criterion - inc[, lo] / 2
    thr[, hi] <- criterion + inc[, lo] / 2
  }
  if (hi < K1) {
    thr[, (hi + 1L):K1] <- thr[, hi] +
      matrixStats::rowCumsums(inc[, hi:(K1 - 1L), drop = FALSE])
  }
  if (lo > 1L) {
    thr[, (lo - 1L):1L] <- thr[, lo] -
      matrixStats::rowCumsums(inc[, (lo - 1L):1L, drop = FALSE])
  }
  thr
}

# Interval widths of the log_ratio parameterization (Paulewicz & Blaut, 2022,
# for even K; the odd-K form is bmm's). One interval is the spread, exp(delta):
# for even K the one just above the middle threshold, for odd K the middle
# category itself. The first interval on the other side (even K) or on each
# side (odd K) is a ratio times the spread, and every further interval is a
# ratio times the first interval on its side, so the deltas are not
# exchangeable. deltas is an n-by-(K - 2) matrix.
.sdt_log_ratio_widths <- function(deltas, n_ratings) {
  G <- n_ratings - 2L
  inc <- exp(deltas)
  if (n_ratings %% 2L == 0L) {
    m <- n_ratings %/% 2L
    inc[, m - 1L] <- inc[, m - 1L] * inc[, m]
    if (m + 1L <= G) inc[, (m + 1L):G] <- inc[, (m + 1L):G, drop = FALSE] * inc[, m]
    if (m - 2L >= 1L) inc[, 1L:(m - 2L)] <- inc[, 1L:(m - 2L), drop = FALSE] * inc[, m - 1L]
  } else {
    g <- (n_ratings - 1L) %/% 2L
    inc[, g + 1L] <- inc[, g + 1L] * inc[, g]
    inc[, g - 1L] <- inc[, g - 1L] * inc[, g]
    if (g + 2L <= G) inc[, (g + 2L):G] <- inc[, (g + 2L):G, drop = FALSE] * inc[, g + 1L]
    if (g - 2L >= 1L) inc[, 1L:(g - 2L)] <- inc[, 1L:(g - 2L), drop = FALSE] * inc[, g - 1L]
  }
  inc
}

# Build K-1 ordered thresholds from criterion plus a parameterization-specific
# canonical spread. parsimonious/equidistant use exp(spacing) steps; the log_*
# and softmax types place thresholds from positive interval widths so the
# ordering is guaranteed. Vectorized over draws: criterion/spacing may be
# vectors and deltas an n-by-nd matrix (a vector describes a single draw).
# Returns an n-by-(K-1) matrix, or a length-(K-1) vector for a single draw.
# Where the criterion sits is the same for every type and is decided by
# .sdt_assemble_thresholds(); the two closed forms below agree with it.
.sdt_make_thresholds <- function(criterion, n_ratings, threshold_type,
                                 spacing = NULL, deltas = NULL) {
  K1 <- n_ratings - 1L

  n <- max(length(criterion), length(spacing),
           if (is.matrix(deltas)) nrow(deltas) else 0L)
  criterion <- rep_len(criterion, n)
  if (!is.null(spacing)) spacing <- rep_len(spacing, n)
  if (!is.null(deltas)) {
    if (!is.matrix(deltas)) deltas <- matrix(deltas, n, length(deltas),
                                             byrow = TRUE)
    if (nrow(deltas) != n) {
      deltas <- deltas[rep_len(seq_len(nrow(deltas)), n), , drop = FALSE]
    }
  }

  if (threshold_type %in% c("equidistant", "parsimonious")) {
    stopif(is.null(spacing), "spacing is required for {threshold_type} thresholds")
    canonical <- if (threshold_type == "equidistant") {
      seq_len(K1) - n_ratings / 2
    } else {
      log(seq_len(K1) / (n_ratings - seq_len(K1)))
    }
    thr <- criterion + exp(spacing) %o% canonical
  } else if (threshold_type == "softmax") {
    stopif(is.null(spacing), "spacing is required for softmax thresholds")
    n_deltas <- max(0L, n_ratings - 3L)
    if (n_deltas > 0L) {
      stopif(is.null(deltas), "deltas is required for softmax thresholds")
      stopif(ncol(deltas) != n_deltas,
             "deltas must have length n_ratings - 3 = {n_deltas}")
    } else {
      deltas <- matrix(0, n, 0L)
    }

    expl <- cbind(exp(deltas), 1)
    inc <- expl / rowSums(expl) * (n_ratings - 2L) * exp(spacing)
    thr <- .sdt_assemble_thresholds(criterion, inc, n_ratings)
  } else if (threshold_type == "log_ratio") {
    stopif(is.null(deltas), "deltas is required for log_ratio thresholds")
    n_deltas <- n_ratings - 2L
    stopif(ncol(deltas) != n_deltas,
           "deltas must have length n_ratings - 2 = {n_deltas}")
    stopif(n_ratings < 4L, "log_ratio thresholds require n_ratings >= 4")

    thr <- .sdt_assemble_thresholds(criterion, .sdt_log_ratio_widths(deltas, n_ratings),
                                    n_ratings)
  } else {
    stopif(is.null(deltas), "deltas is required for log_distance thresholds")
    n_deltas <- n_ratings - 2L
    stopif(ncol(deltas) != n_deltas,
           "deltas must have length n_ratings - 2 = {n_deltas}")

    thr <- .sdt_assemble_thresholds(criterion, exp(deltas), n_ratings)
  }

  if (n == 1L) thr[1L, ] else thr
}


#' @title Distribution functions for Confidence Rating SDT
#'
#' @description Density and random generation for confidence rating signal
#'   detection theory models. The response is a vector of counts across K
#'   ordered rating categories (multinomial likelihood).
#'
#' @name sdt_rating_dist
#' @inheritSection bmm_distributions Vector arguments
#'
#' @param counts Integer matrix with one row per observation and one column
#'   per rating category, ordered from "definitely noise" (1) to "definitely
#'   signal" (K), or a vector for a single observation. A data frame is read
#'   as the matrix of its rows.
#' @param stimulus Integer vector (0/1). Stimulus type: 0 = noise, 1 = signal.
#' @param d Numeric vector. Sensitivity: \eqn{d'} when `sdratio` is 1, and
#'   otherwise the balanced index \eqn{d_a} (see [sdt_yn()]). The separation
#'   between the distributions in noise units is `d * sqrt((1 + sdratio^2) / 2)`.
#' @param thresholds Numeric vector of length K-1 with the ordered decision
#'   thresholds, or an n-by-(K-1) matrix with one row per observation. The
#'   thresholds are positions on the noise-standardized axis, measured from
#'   the mean of the noise distribution (the signal mean sits at
#'   `d * sqrt((1 + sdratio^2) / 2)`), and are not rescaled by `sdratio`.
#' @param sdratio Numeric vector. Ratio of signal to noise standard deviations
#'   (default 1, i.e., equal variance). Must be positive. Note that this is the
#'   natural scale: the `sdratio` parameter of [sdt_rating()] is sampled on the
#'   log scale, so it corresponds to `log(sdratio)` here.
#' @param dist Character. Noise distribution: "normal" (default), "logistic",
#'   "gumbel_min", or "gumbel_max".
#' @param log Logical. If `TRUE`, returns log-density (default `FALSE`).
#' @param n Integer. Number of observations to generate. `n_trials`,
#'   `stimulus`, `thresholds`, and the model parameters are recycled to this
#'   length.
#' @param n_trials Integer vector. Number of trials per observation.
#'
#' @return `dsdt_rating` returns the (log-)density (multinomial probability).
#'   `rsdt_rating` returns an integer matrix with one row per observation and
#'   one rating-count column per category (`r1` ... `rK`).
#'
#' @references
#' Green, D. M., & Swets, J. A. (1966). \emph{Signal detection theory and
#'   psychophysics}. Wiley.
#'
#' Selker, R., van den Bergh, D., Criss, A. H., & Wagenmakers, E.-J. (2019).
#'   Parsimonious estimation of signal detection models from confidence ratings.
#'   \emph{Behavior Research Methods}, \emph{51}(5), 1953--1967.
#'   \doi{10.3758/s13428-019-01231-3}
#'
#' @keywords distribution
#' @export
#' @examples
#' # Density for a single observation (K=4)
#' dsdt_rating(counts = c(5, 15, 25, 55), stimulus = 1,
#'             d = 1.5, thresholds = c(0.25, 0.75, 1.25))
dsdt_rating <- function(counts, stimulus, d, thresholds,
                        sdratio = 1,
                        dist = c("normal", "gumbel_min", "gumbel_max",
                                 "logistic"),
                        log = FALSE) {
  dist <- match.arg(dist)
  stopif(any(sdratio <= 0), "sdratio must be positive")
  counts <- .counts_rows(counts)
  dimnames(counts) <- NULL
  K <- ncol(counts)
  thr <- rbind(thresholds)
  stopif(ncol(thr) != K - 1,
         "thresholds must have length K - 1 = {K - 1}")
  stopif(anyNA(counts), "counts must not contain NA")
  stopif(any(counts < 0), "counts must be non-negative")

  n <- .obs_length(stimulus, d, sdratio, rows = list(counts, thr))
  if (n == 0L) return(numeric(0))
  counts <- .recycle_obs(counts, n)
  stimulus <- rep_len(stimulus, n)
  stopif(any(!stimulus %in% c(0L, 1L)),
         "stimulus must be 0 (noise) or 1 (signal)")

  log_probs <- rbind(.sdt_category_log_probs(thr, rep_len(d, n),
                                             rep_len(sdratio, n), stimulus,
                                             dist))
  log_dens <- lgamma(rowSums(counts) + 1) - rowSums(lgamma(counts + 1)) +
    rowSums(ifelse(counts == 0, 0, counts * log_probs))
  if (log) log_dens else exp(log_dens)
}


#' @rdname sdt_rating_dist
#' @export
#' @examples
#' # Generate rating data (K=4) for 10 subjects and both stimulus types
#' dat <- expand.grid(id = 1:10, stimulus = c(0L, 1L))
#' dat <- cbind(dat, rsdt_rating(nrow(dat), 100, dat$stimulus,
#'                               d = 1.5, thresholds = c(0.25, 0.75, 1.25)))
#' head(dat)
rsdt_rating <- function(n, n_trials, stimulus, d, thresholds,
                        sdratio = 1,
                        dist = c("normal", "gumbel_min", "gumbel_max",
                                 "logistic")) {
  dist <- match.arg(dist)
  n <- .n_draws(n)
  stopif(any(n_trials < 1), "n_trials must be positive")
  stopif(any(!stimulus %in% c(0L, 1L)),
         "stimulus must be 0 (noise) or 1 (signal)")
  stopif(any(sdratio <= 0), "sdratio must be positive")

  counts <- .count_matrix(n, paste0("r", seq_len(ncol(rbind(thresholds)) + 1L)))
  if (n == 0) {
    return(counts)
  }
  n_trials <- rep_len(as.integer(n_trials), n)
  probs <- rbind(.sdt_category_probs(rbind(thresholds), rep_len(d, n),
                                     rep_len(sdratio, n),
                                     rep_len(stimulus, n), dist))

  for (i in seq_len(n)) {
    counts[i, ] <- as.integer(stats::rmultinom(1, n_trials[i], probs[i, ]))
  }
  counts
}


############################################################################# !
# CONTINUOUS DUAL-PROCESS (CDP) SDT                                       ####
############################################################################# !

# 20-point Gauss-Legendre nodes/weights on [-1, 1], shared by the R-side CDP
# helpers so they reproduce the Stan quadrature exactly.
.cdp_gl20_nodes <- c(
  -9.9312859918509492e-01, -9.6397192727791379e-01,
  -9.1223442825132591e-01, -8.3911697182221882e-01,
  -7.4633190646015087e-01, -6.3605368072651512e-01,
  -5.1086700195082709e-01, -3.7370608871541956e-01,
  -2.2778585114164508e-01, -7.6526521133497324e-02,
   7.6526521133497338e-02,  2.2778585114164508e-01,
   3.7370608871541956e-01,  5.1086700195082709e-01,
   6.3605368072651512e-01,  7.4633190646015087e-01,
   8.3911697182221882e-01,  9.1223442825132591e-01,
   9.6397192727791379e-01,  9.9312859918509492e-01
)
.cdp_gl20_weights <- c(
  1.7614007139152118e-02, 4.0601429800386941e-02,
  6.2672048334109064e-02, 8.3276741576704749e-02,
  1.0193011981724044e-01, 1.1819453196151842e-01,
  1.3168863844917664e-01, 1.4209610931838205e-01,
  1.4917298647260360e-01, 1.5275338713072585e-01,
  1.5275338713072585e-01, 1.4917298647260360e-01,
  1.4209610931838205e-01, 1.3168863844917664e-01,
  1.1819453196151842e-01, 1.0193011981724044e-01,
  8.3276741576704749e-02, 6.2672048334109064e-02,
  4.0601429800386941e-02, 1.7614007139152118e-02
)

# Bivariate standard-normal CDF P(Z1 <= z1, Z2 <= z2) with correlation rho.
# Below |rho| = 0.9 it is Genz's (2004) asin transform on 20 Gauss-Legendre
# nodes, vectorized: on the #372 review's 109,080-cell reference grid the
# split kernel matches the TVPACK-only one band for band (2.6e-5 in log p in
# (-30, -15], 7.0e-5 in (-15, -5], 6.4e-6 above), at a fraction of the cost
# (85% of a TVPACK call is mvtnorm's argument checking). From |rho| = 0.9 up,
# where the strength-recollection correlation lives once sigmar is large,
# the quadrature loses accuracy (8e-3 at |rho| = 0.9485, hundreds of nats
# near 0.99) and each value comes from mvtnorm's TVPACK instead. Neither
# shares code with the Stan side's Owen's T, so the R companion is also an
# independent check of the Stan kernel. Infinite bounds reduce to closed forms.
#
# The Stan cdp_Phi2() uses Owen's T (Owen, 1956), which is exact and
# differentiable, and that is why sdt_cdp supports normal noise only. On an
# axis the Owen's T argument k / h is a limit, not a value:
# P(Z1 <= 0, Z2 <= k) = Phi(k) / 2 + T(k, r / denom), and the first-order term
# h phi(0) Phi(k / denom) carries the gradient a constant stand-in for h would
# lose (the value error is O(h^2), below 1e-20).
.cdp_phi2 <- function(z1, z2, rho) {
  n <- max(length(z1), length(z2), length(rho))
  z1 <- rep_len(z1, n)
  z2 <- rep_len(z2, n)
  rho <- rep_len(rho, n)
  out <- numeric(n)
  fin <- is.finite(z1) & is.finite(z2)
  genz <- fin & abs(rho) < 0.9
  if (any(genz)) {
    asr <- asin(rho[genz])
    sn <- sin(outer(asr / 2, .cdp_gl20_nodes + 1))
    a <- z1[genz]
    b <- z2[genz]
    vals <- exp((a * b * sn - (a * a + b * b) / 2) / (1 - sn * sn))
    out[genz] <- stats::pnorm(a) * stats::pnorm(b) +
      as.vector(vals %*% .cdp_gl20_weights) * asr / (4 * pi)
  }
  tvpack <- fin & !genz
  out[tvpack] <- vapply(which(tvpack), function(i) {
    as.numeric(mvtnorm::pmvnorm(
      upper = c(z1[i], z2[i]), corr = matrix(c(1, rho[i], rho[i], 1), 2),
      algorithm = mvtnorm::TVPACK()
    ))
  }, numeric(1))
  i2 <- is.infinite(z2)
  out[i2] <- ifelse(z2[i2] < 0, 0, stats::pnorm(z1[i2]))
  i1 <- is.infinite(z1)
  out[i1] <- ifelse(z1[i1] < 0, 0, stats::pnorm(z2[i1]))
  out
}

# Place K - 1 thresholds from their K - 2 interval widths (inc[, j] lies
# between thresholds j and j + 1) with the criterion on threshold n_new. The
# criterion is the old/new boundary, which is a threshold for every n_new --
# unlike sdt_rating's odd-K middle category, so .sdt_assemble_thresholds() does
# not apply. The Stan counterpart is cdp_make_thresholds().
.cdp_assemble_thresholds <- function(criterion, inc, n_new, K1) {
  thr <- matrix(0, length(criterion), K1)
  thr[, n_new] <- criterion
  if (n_new < K1) {
    thr[, (n_new + 1L):K1] <- criterion +
      matrixStats::rowCumsums(inc[, n_new:(K1 - 1L), drop = FALSE])
  }
  if (n_new > 1L) {
    thr[, (n_new - 1L):1L] <- criterion -
      matrixStats::rowCumsums(inc[, (n_new - 1L):1L, drop = FALSE])
  }
  thr
}

# Confidence thresholds on the strength axis S = F + R, anchored so the old/new
# boundary (between bin n_new and n_new + 1) sits at `criterion`. Mirrors the
# Stan cdp_make_thresholds; reduces to symmetric centring when n_new == n_old.
# Vectorized over draws like .sdt_make_thresholds: criterion/spacing may be
# vectors and deltas an n-by-(K-2) matrix (a vector describes a single draw).
# Returns an n-by-(K-1) matrix, or a length-(K-1) vector for a single draw.
# For log_distance the deltas are the log widths of the K - 2 intervals in
# interval order, as in sdt_rating, but the thresholds are anchored on the
# old/new boundary n_new rather than on sdt_rating's middle of the scale.
.cdp_make_thresholds <- function(criterion, spacing, n_new, n_old,
                                 threshold_type = "parsimonious",
                                 deltas = NULL) {
  K_full <- n_new + n_old
  K1 <- K_full - 1L
  n <- max(length(criterion), length(spacing),
           if (is.matrix(deltas)) nrow(deltas) else 0L, 1L)
  criterion <- rep_len(criterion, n)

  thr <- if (threshold_type == "log_distance") {
    if (!is.matrix(deltas)) {
      deltas <- matrix(deltas, n, length(deltas), byrow = TRUE)
    }
    if (nrow(deltas) != n) {
      deltas <- deltas[rep_len(seq_len(nrow(deltas)), n), , drop = FALSE]
    }
    .cdp_assemble_thresholds(criterion, exp(deltas), n_new, K1)
  } else {
    k <- seq_len(K1)
    canonical <- if (threshold_type == "equidistant") {
      k - n_new
    } else {
      log(k / (K_full - k)) - log(n_new / (K_full - n_new))
    }
    criterion + exp(rep_len(spacing, n)) %o% canonical
  }
  if (n == 1L) thr[1L, ] else thr
}

# P(lo < Z < hi) for a standard normal Z, from the tail the interval lies in.
# Mirrors Stan cdp_Phi_interval; keeps the dimensions of lo.
.cdp_Phi_interval <- function(lo, hi) {
  out <- ifelse(lo > 0, stats::pnorm(-lo) - stats::pnorm(-hi),
                stats::pnorm(hi) - stats::pnorm(lo))
  out[hi <= lo] <- 0
  out
}

# P(a < X < b, Y < k), or Y > k when upper, for a standard bivariate normal
# with correlation r, evaluated on the small side of both axes. Mirrors Stan
# cdp_rect.
.cdp_rect <- function(a, b, k, r, upper) {
  if (upper) {
    k <- -k
    r <- -r
  }
  flip <- a > 0
  lo <- ifelse(flip, -b, a)
  hi <- ifelse(flip, -a, b)
  r <- ifelse(flip, -r, r)
  .cdp_phi2(hi, k, r) - .cdp_phi2(lo, k, r)
}

# Guess (guess = TRUE) or Know-not-Guess mass inside the strength bin
# (c_lo, c_hi), integrated over the strength on the bin with R | S normal.
# Mirrors Stan cdp_region_mass: the same clipping, breakpoints and pieces of at
# most one strength SD on 20 Gauss-Legendre nodes, vectorized over observations
# by looping over piece indices. With R | S = s normal (mean
# mu_R + beta * (s - mu_S), SD sd_c), Guess is s - kcrit < R < rcrit (R < rcrit
# and F < kcrit) and Know-not-Guess is R < min(rcrit, s - kcrit); Guess needs
# S < rcrit + kcrit, so its range is finite. The breakpoints are where the
# conditional probability steps: its conditional mean crosses rcrit or
# s - kcrit, and rcrit + kcrit. In Stan a zero-length piece between coincident
# breakpoints adds no mass, but its two edges move with different parameters,
# so it carries the boundary term f(e) (e_b' - e_a') of the gradient; R needs
# no gradient and skips it.
.cdp_region_mass_r <- function(guess, c_lo, c_hi, mu_S, sigma_S, mu_R, beta,
                               sd_c, rcrit, kcrit) {
  hi <- if (guess) pmin(c_hi, rcrit + kcrit) else c_hi
  hi <- pmin(hi, pmax(mu_S + 12 * sigma_S, c_lo + 4 * sigma_S))
  lo <- pmax(c_lo, pmin(mu_S - 12 * sigma_S, hi - 4 * sigma_S))

  cand <- cbind(ifelse(beta != 0, mu_S + (rcrit - mu_R) / beta, hi),
                ifelse(beta != 1, (mu_R - beta * mu_S + kcrit) / (1 - beta), hi),
                rcrit + kcrit)
  cand[!(cand > lo & cand < hi)] <- rep(hi, 3)[!(cand > lo & cand < hi)]
  c_min <- pmin(cand[, 1], cand[, 2], cand[, 3])
  c_max <- pmax(cand[, 1], cand[, 2], cand[, 3])
  c_mid <- pmax(pmin(cand[, 1], cand[, 2]), pmin(pmax(cand[, 1], cand[, 2]), cand[, 3]))
  edges <- cbind(lo, c_min, c_mid, c_max, hi)

  total <- numeric(length(lo))
  for (e in 1:4) {
    len <- edges[, e + 1] - edges[, e]
    len[!(len > 0)] <- 0
    np <- pmax(1, ceiling(len / sigma_S))
    for (j in seq_len(max(np))) {
      act <- which(j <= np & len > 0)
      if (!length(act)) next
      half <- 0.5 * len[act] / np[act]
      s <- edges[act, e] + (2 * j - 1) * half + outer(half, .cdp_gl20_nodes)
      m <- mu_R[act] + beta[act] * (s - mu_S[act])
      pc <- if (guess) {
        .cdp_Phi_interval((s - kcrit[act] - m) / sd_c[act], (rcrit[act] - m) / sd_c[act])
      } else {
        stats::pnorm((pmin(s - kcrit[act], rcrit[act]) - m) / sd_c[act])
      }
      dens <- stats::dnorm(s, mu_S[act], sigma_S[act])
      total[act] <- total[act] + half * as.vector((dens * pc) %*% .cdp_gl20_weights)
    }
  }
  total[!(hi > lo)] <- 0
  total
}

# CDP probability of a single response category, vectorized over observations.
# Mirrors Stan cdp_category_prob (same branching, same 1e-300 floor, no
# normalization -- softmax absorbs the shared constant): for a fixed
# category the judgment type and strength bin are constants, so all n
# observations vectorize. thresholds is an n-by-(K-1) matrix (or a vector for
# a shared single draw); the parameters are recycled to n.
.sdt_cdp_category_prob <- function(cat, thresholds, dfam, drec, sigmar,
                                   rho, rcrit, kcrit, stimulus, n_new, n_old,
                                   has_guess) {
  thr <- rbind(thresholds)
  dimnames(thr) <- NULL
  n <- max(nrow(thr), length(dfam), length(drec), length(sigmar),
           length(rho), length(rcrit), length(stimulus))
  if (nrow(thr) != n) thr <- thr[rep_len(seq_len(nrow(thr)), n), , drop = FALSE]
  K_full <- n_new + n_old

  if (cat <= n_new) {
    type <- 1L
    conf <- cat
  } else {
    r <- cat - n_new
    block <- (r - 1L) %/% n_old
    type <- if (has_guess) block + 2L else block + 3L
    conf <- r - block * n_old
  }
  global_k <- if (type == 1L) conf else n_new + conf

  old <- rep_len(stimulus, n) == 1
  mu_F <- ifelse(old, rep_len(dfam, n), 0)
  mu_R <- ifelse(old, rep_len(drec, n), 0)
  sd_R <- ifelse(old, exp(rep_len(sigmar, n)), 1)
  corr <- tanh(rep_len(rho, n))
  mu_S <- mu_F + mu_R
  sigma_S <- sqrt((sd_R + corr)^2 + (1 - corr^2))

  c_lo <- if (global_k == 1L) rep(-Inf, n) else thr[, global_k - 1L]
  c_hi <- if (global_k == K_full) rep(Inf, n) else thr[, global_k]
  z_lo <- (c_lo - mu_S) / sigma_S
  z_hi <- (c_hi - mu_S) / sigma_S

  p <- if (type == 1L) {
    .cdp_Phi_interval(z_lo, z_hi)
  } else if (type == 4L || !has_guess) {
    rho_RS <- (sd_R + corr) / sigma_S
    hcrit <- (rep_len(rcrit, n) - mu_R) / sd_R
    rem <- .cdp_rect(z_lo, z_hi, hcrit, rho_RS, TRUE)
    kn <- .cdp_rect(z_lo, z_hi, hcrit, rho_RS, FALSE)
    p_bin <- .cdp_Phi_interval(z_lo, z_hi)
    if (type == 4L) ifelse(rem <= kn, rem, p_bin - kn) else ifelse(rem <= kn, p_bin - rem, kn)
  } else {
    .cdp_region_mass_r(type == 2L, c_lo, c_hi, mu_S, sigma_S, mu_R,
                       sd_R * (corr + sd_R) / sigma_S^2,
                       sd_R * sqrt(pmax(1 - corr^2, 1e-12)) / sigma_S,
                       rep_len(rcrit, n), rep_len(kcrit, n))
  }
  pmax(p, 1e-300)
}

# CDP category probabilities in the canonical order
#   new(1..n_new), [guess(1..n_old)], know(1..n_old), remember(1..n_old),
# normalized to a proper pmf. Normal noise only: Remember/Know masses are exact
# bivariate-normal CDFs (.cdp_phi2); Guess and Know-not-Guess masses come from
# the 20-node band quadrature in .cdp_region_mass_r (within 1e-4 in log p
# above log p = -30: 7e-5 on the #372 review's grid). `rho` is
# the F-R correlation on the unconstrained scale (tanh applied internally);
# default 0 = independent CDP. Vectorized over observations like
# .sdt_category_probs: returns an n-by-K matrix, or a length-K vector when all
# inputs describe a single observation.
.sdt_cdp_category_probs <- function(thresholds, dfam, drec, sigmar,
                                    rcrit, kcrit, stimulus, n_new, n_old = NULL,
                                    dist = "normal", rho = 0) {
  if (is.null(n_old)) n_old <- n_new
  has_guess <- !is.null(kcrit) && all(is.finite(kcrit))
  K_cat <- n_new + (if (has_guess) 3L else 2L) * n_old

  thr <- rbind(thresholds)
  n <- max(nrow(thr), length(dfam), length(drec), length(sigmar),
           length(rho), length(rcrit), length(stimulus))
  probs <- matrix(0, n, K_cat)
  for (cat in seq_len(K_cat)) {
    probs[, cat] <- .sdt_cdp_category_prob(cat, thr, dfam, drec, sigmar,
                                           rho, rcrit, kcrit, stimulus,
                                           n_new, n_old, has_guess)
  }
  probs <- probs / rowSums(probs)
  if (n == 1L && !is.matrix(thresholds)) probs[1L, ] else probs
}


# kcrit switches the Know/Guess split, and with it the number of response
# categories, for the whole call
.cdp_has_guess <- function(kcrit) {
  if (is.null(kcrit)) {
    return(FALSE)
  }
  stopif(
    length(kcrit) == 0,
    "kcrit is empty. Pass kcrit = NULL for the R/K model, or one value per \\
    observation (or one for all) for the R/K/G model."
  )
  all(is.finite(kcrit))
}

# A kcrit with any non-finite element gave R/K without a word before bmm 1.5.0,
# also an element past the n observations; it still does, with a warning. The
# warning needs an observation that asks for the split, one whose own kcrit is
# finite, but the split is decided from every element, read or not
.warn_cdp_kcrit_mixed <- function(kcrit, has_guess, n) {
  if (!is.null(kcrit) && !has_guess && any(is.finite(rep_len(kcrit, n)))) {
    warning2(
      "Some kcrit values are not finite, so the Know/Guess split is off for \\
      the whole call: every observation uses the remember/know (R/K) model, \\
      also those whose kcrit is finite. Values past the last observation \\
      count as well. Pass only finite kcrit values for R/K/G, or kcrit = NULL \\
      for R/K."
    )
  }
}


#' @title Distribution functions for Continuous Dual-Process SDT (CDP)
#' @description Density and random generation for the continuous dual-process
#'   signal detection theory model (Wixted & Mickes, 2010). Two correlated
#'   continuous dimensions, Familiarity (F) and Recollection (R), generate the
#'   aggregate strength S = F + R that drives old/new confidence; Remember/Know
#'   judgments split "old" responses on R, and an optional Know/Guess split uses
#'   F. The response is a vector of counts across the response categories
#'   (multinomial likelihood), in the same format [sdt_cdp()] is fit to. See
#'   [sdt_cdp()] for the model and [sdt_rating()] when no R/K split is
#'   available.
#' @name sdt_cdp_dist
#' @inheritSection bmm_distributions Vector arguments
#' @param counts Integer matrix with one row per observation and one column per
#'   response category in the canonical order `new`, `[guess]`, `know`,
#'   `remember` (each block ordered by confidence; see [sdt_cdp()]), or a
#'   vector for a single observation. A data frame is read as the matrix of
#'   its rows. `n_new + 2 * n_old` columns (R/K) or `n_new + 3 * n_old`
#'   (R/K/G).
#' @param stimulus Integer vector (0/1). Stimulus type: 0 = new/lure,
#'   1 = old/target.
#' @param dfam,drec Numeric vectors. Familiarity and recollection
#'   sensitivities: the target means on the F and R axes, each in units of the
#'   corresponding lure SD (both lure SDs are 1). They are component means of a
#'   bivariate latent space, not the balanced \eqn{d_a} that the other SDT
#'   models report as `d` -- the old/new decision here is read off the aggregate
#'   strength S = F + R, so the model's discriminability is a derived quantity
#'   rather than either of these.
#' @param thresholds Numeric vector of `n_new + n_old - 1` ordered confidence
#'   thresholds on the aggregate F+R axis, or a matrix with one row per
#'   observation.
#' @param rcrit Numeric vector. Remember criterion on the recollection axis.
#' @param kcrit Know criterion on the familiarity axis. `NULL` (default), or
#'   a non-finite value for every observation, gives the R/K model; finite
#'   values for every observation give the R/K/G model. A `kcrit` with any
#'   non-finite element gives the R/K model for the whole call, also for the
#'   observations whose `kcrit` is finite, and warns when there are such
#'   observations. Every element counts, also one past the last observation:
#'   with one draw, `kcrit = c(0.2, Inf)` gives R/K and a warning. The length
#'   of `kcrit` sets the number of observations only when
#'   every element is finite (the R/K/G model): with one row of `counts`,
#'   `kcrit = c(0.2, 0.3)` gives two values and `kcrit = c(0.2, Inf)` one.
#' @param sigmar Numeric vector. Log SD of the recollection target
#'   distribution (0 = SD 1).
#' @param rho Numeric vector. F-R correlation on the unconstrained scale;
#'   `tanh(rho)` is the correlation. 0 (default) = independent processes
#'   (classic CDP).
#' @param n_new Integer number of "new" confidence levels. Defaults to half
#'   the number of confidence levels, rounded down (so 3 of 7); the number of
#'   "old" levels follows as `length(thresholds) + 1 - n_new`.
#' @param dist Noise distribution. Only `"normal"` is currently supported.
#' @param log Logical; if `TRUE` return the log-density (default `FALSE`).
#' @param n Integer. Number of observations to generate. `n_trials`,
#'   `stimulus`, `thresholds`, and the model parameters are recycled to this
#'   length.
#' @param n_trials Integer vector. Number of trials per observation.
#' @return `dsdt_cdp` returns the (log-)density (multinomial probability).
#'   `rsdt_cdp` returns an integer matrix with one row per observation and the
#'   canonical response count columns (`new1`, ..., `remember<K>`) that
#'   [sdt_cdp()] expects -- `cbind()` it to a design data frame for a
#'   ready-to-fit data set.
#' @references
#' Wixted, J. T., & Mickes, L. (2010). A continuous dual-process model of
#'   remember/know judgments. \emph{Psychological Review}, \emph{117}(4),
#'   1025--1054. \doi{10.1037/a0020874}
#' @keywords distribution
#' @export
#' @examples
#' # CDP density (R/K, 1 new + 3 old levels: 3 thresholds, 7 count columns)
#' dsdt_cdp(
#'   counts = c(40, 5, 12, 30, 10, 18, 60), stimulus = 1,
#'   dfam = 0.8, drec = 1.0,
#'   thresholds = c(-0.5, 0.3, 1.0),
#'   rcrit = 0.7, n_new = 1
#' )
dsdt_cdp <- function(counts, stimulus, dfam, drec, thresholds,
                     rcrit, kcrit = NULL, sigmar = 0, rho = 0,
                     n_new = NULL, dist = "normal", log = FALSE) {
  dist <- match.arg(dist)
  counts <- .counts_rows(counts)
  dimnames(counts) <- NULL
  thr <- rbind(thresholds)
  K_full <- ncol(thr) + 1L
  if (is.null(n_new)) n_new <- K_full %/% 2L
  n_old <- K_full - n_new
  has_guess <- .cdp_has_guess(kcrit)
  expected <- n_new + (if (has_guess) 3L else 2L) * n_old
  stopif(ncol(counts) != expected, "counts must have {expected} columns")
  stopif(anyNA(counts), "counts must not contain NA")
  stopif(any(counts < 0), "counts must be non-negative")

  # a kcrit that leaves the Know/Guess split off is not read
  n <- .obs_length(stimulus, dfam, drec, sigmar, rho, rcrit,
                   rows = list(counts, thr), optional = list(if (has_guess) kcrit))
  if (n == 0L) return(numeric(0))
  counts <- .recycle_obs(counts, n)
  stimulus <- rep_len(stimulus, n)
  stopif(any(!stimulus %in% c(0L, 1L)),
         "stimulus must be 0 (noise) or 1 (signal)")
  .warn_cdp_kcrit_mixed(kcrit, has_guess, n)

  probs <- rbind(.sdt_cdp_category_probs(thr, rep_len(dfam, n),
                                         rep_len(drec, n),
                                         rep_len(sigmar, n), rep_len(rcrit, n),
                                         kcrit, stimulus, n_new, n_old, dist,
                                         rep_len(rho, n)))
  # the 1e-300 floor in .sdt_cdp_category_prob keeps log(probs) finite, so a
  # zero count adds 0 without a guard
  log_dens <- lgamma(rowSums(counts) + 1) - rowSums(lgamma(counts + 1)) +
    rowSums(counts * log(probs))
  if (log) log_dens else exp(log_dens)
}


#' @rdname sdt_cdp_dist
#' @export
#' @examples
#' # Generate CDP count data (R/K, 3 new + 3 old levels) for 10 subjects
#' dat <- expand.grid(id = 1:10, stimulus = c(0L, 1L))
#' dat <- cbind(dat, rsdt_cdp(nrow(dat), 100, dat$stimulus,
#'                            dfam = 0.8, drec = 1.0,
#'                            thresholds = c(-1.1, -0.5, 0, 0.6, 1.3),
#'                            rcrit = 0.5, n_new = 3))
#' head(dat)
rsdt_cdp <- function(n, n_trials, stimulus, dfam, drec, thresholds,
                     rcrit, kcrit = NULL, sigmar = 0, rho = 0,
                     n_new = NULL, dist = "normal") {
  dist <- match.arg(dist)
  n <- .n_draws(n)
  stopif(any(n_trials < 1), "n_trials must be positive")
  stopif(any(!stimulus %in% c(0L, 1L)),
         "stimulus must be 0 (noise) or 1 (signal)")

  thr <- rbind(thresholds)
  K_full <- ncol(thr) + 1L
  if (is.null(n_new)) n_new <- K_full %/% 2L
  n_old <- K_full - n_new
  has_guess <- .cdp_has_guess(kcrit)
  counts <- .count_matrix(n, .sdt_cdp_response_cols(n_new, n_old, has_guess))
  if (n == 0) {
    return(counts)
  }
  .warn_cdp_kcrit_mixed(kcrit, has_guess, n)

  n_trials <- rep_len(as.integer(n_trials), n)
  probs <- rbind(.sdt_cdp_category_probs(thr, rep_len(dfam, n),
                                         rep_len(drec, n),
                                         rep_len(sigmar, n), rep_len(rcrit, n),
                                         kcrit, rep_len(stimulus, n),
                                         n_new, n_old, dist, rep_len(rho, n)))
  for (i in seq_len(n)) {
    counts[i, ] <- as.integer(stats::rmultinom(1, n_trials[i], probs[i, ]))
  }
  counts
}


############################################################################# !
# PSYCHOMETRIC FUNCTION DISTRIBUTION FUNCTIONS                            ####
############################################################################# !

# Each sigmoid is a standard CDF from .sdt_dists read on the linear or on the
# log stimulus axis; weibull is gumbel_min on log intensity, as in MATLAB
# psignifit 4 (Python psignifit's weibull is its gumbel on the linear axis and
# leaves the log transform of the intensities to the user).
# The order is the order of the `sigmoid` argument, normal first as its default.
.psychometric_sigmoids <- list(
  normal      = list(dist = "normal",     log_x = FALSE),
  logistic    = list(dist = "logistic",   log_x = FALSE),
  gumbel_min  = list(dist = "gumbel_min", log_x = FALSE),
  gumbel_max  = list(dist = "gumbel_max", log_x = FALSE),
  weibull     = list(dist = "gumbel_min", log_x = TRUE),
  lognormal   = list(dist = "normal",     log_x = TRUE),
  loglogistic = list(dist = "logistic",   log_x = TRUE)
)

# Standard-axis location of the midpoint (F = 0.5) and the standard-axis span
# from F = 0.05 to F = 0.95, which `width` covers on the stimulus axis
.psychometric_z_constants <- function(sigmoid) {
  qf <- .sdt_dists[[.psychometric_sigmoids[[sigmoid]]$dist]]$qf
  c(zmid = qf(0.5), zspan = qf(0.95) - qf(0.05))
}

.psychometric_z <- function(intensity, midpoint, width, sigmoid) {
  k <- .psychometric_z_constants(sigmoid)
  dx <- if (.psychometric_sigmoids[[sigmoid]]$log_x) {
    log(intensity) - log(midpoint)
  } else {
    intensity - midpoint
  }
  k[["zmid"]] + k[["zspan"]] * dx / width
}

# Stimulus intensity at which the sigmoid F reaches f, the inverse of
# .psychometric_z() followed by F
.psychometric_x_at <- function(f, midpoint, width, sigmoid) {
  k <- .psychometric_z_constants(sigmoid)
  qf <- .sdt_dists[[.psychometric_sigmoids[[sigmoid]]$dist]]$qf
  dx <- (qf(f) - k[["zmid"]]) * width / k[["zspan"]]
  if (.psychometric_sigmoids[[sigmoid]]$log_x) midpoint * exp(dx) else midpoint + dx
}

# log P(1) and log P(0) on the log scale, as in psychometric_function_log_lik() in
# inst/stan_chunks/psychometric_function_functions.stan:
#   psi     = guess + (1 - guess) (1 - lapse) F(z)
#   1 - psi = (1 - guess) (lapse + (1 - lapse) (1 - F(z)))
# The probability scale rounds psi to 0 or 1 in the tails, where Stan stays
# finite, and a guess or lapse of exactly 0 must give log(0) = -Inf, not NaN.
.psychometric_log_probs <- function(intensity, midpoint, width, guess, lapse,
                                    sigmoid) {
  dist <- .sdt_dists[[.psychometric_sigmoids[[sigmoid]]$dist]]
  z <- .psychometric_z(intensity, midpoint, width, sigmoid)
  list(
    one = log_sum_exp(log(guess), log1p(-guess) + log1p(-lapse) + dist$lcdf(z)),
    zero = log1p(-guess) + log_sum_exp(log(lapse), log1p(-lapse) + dist$lccdf(z))
  )
}

.psychometric_check_pars <- function(intensity, midpoint, width, guess, lapse,
                                     sigmoid) {
  stopif(anyNA(c(intensity, midpoint, width, guess, lapse)),
         "intensity, midpoint, width, guess and lapse must not contain NA")
  stopif(any(width <= 0), "width must be positive")
  stopif(any(guess < 0 | guess >= 1), "guess must be in [0, 1)")
  stopif(any(lapse < 0 | lapse >= 1), "lapse must be in [0, 1)")
  if (.psychometric_sigmoids[[sigmoid]]$log_x) {
    stopif(any(intensity <= 0),
           "intensity must be positive for sigmoid = '{sigmoid}', which reads \\
           it on the log scale")
    stopif(any(midpoint <= 0),
           "midpoint must be positive for sigmoid = '{sigmoid}'")
  }
}

#' @title Distribution functions for the psychometric function model
#'
#' @description Density and random generation for the [psychometric_function()] model:
#'   the number of positive responses ("yes", "correct", "longer") out of
#'   `n_trials` at a stimulus intensity, a binomial with probability
#'   \deqn{\psi(x) = \gamma + (1 - \gamma)(1 - \lambda) F(x),}{psi(x) = guess + (1 - guess) * (1 - lapse) * F(x),}
#'   where \eqn{F} is the sigmoid with its midpoint and width.
#'
#' @name psychometric_function_dist
#' @inheritSection bmm_distributions Vector arguments
#'
#' @param x Integer vector. Number of positive responses, between 0 and
#'   `n_trials`.
#' @param intensity Numeric vector. Stimulus intensity. Must be positive for the
#'   sigmoids that read it on the log scale (`"weibull"`, `"lognormal"`,
#'   `"loglogistic"`).
#' @param midpoint Numeric. Intensity at which the sigmoid \eqn{F} is 0.5, in
#'   the units of `intensity`. Positive for the log-scale sigmoids.
#' @param width Numeric, positive. Distance on the intensity axis between the
#'   points where \eqn{F} is 0.05 and 0.95; for the log-scale sigmoids, in log
#'   units of intensity.
#' @param guess Numeric in \[0, 1). Guess rate, the lower asymptote: 0.5 in
#'   2AFC, `1 / m` in m-AFC.
#' @param lapse Numeric in \[0, 1). Proportion of trials on which the observer
#'   does not attend and responds at the guess rate. The upper asymptote is
#'   `1 - lapse * (1 - guess)`.
#' @param n_trials Integer vector. Number of trials per observation (default
#'   1, a single binary response).
#' @param sigmoid The sigmoid \eqn{F}; see [psychometric_function()].
#' @param log Logical. If `TRUE`, returns the log-density (default `FALSE`).
#' @param n Integer. Number of observations to generate. `intensity`,
#'   `n_trials` and the parameters are recycled to this length. As in
#'   [stats::rnorm()], a fraction is truncated and `n = 0` gives an empty
#'   vector; unlike [stats::rnorm()], a vector `n` stops.
#'
#' @return `dpsychometric_function()` returns the (log-)density, a binomial probability.
#'   `rpsychometric_function()` returns an integer vector with the number of positive
#'   responses per observation.
#'
#' @section Parameter scales:
#' These functions take every argument on the **natural** scale, while
#' [psychometric_function()] *estimates* `width` on the log scale and `guess` and `lapse`
#' on the logit scale (and `midpoint` on the log scale for the log-scale
#' sigmoids). Transform a fitted value back before passing it here.
#'
#' @references
#' Schütt, H. H., Harmeling, S., Macke, J. H., & Wichmann, F. A. (2016).
#'   Painfree and accurate Bayesian estimation of psychometric functions for
#'   (potentially) overdispersed data. \emph{Vision Research}, \emph{122},
#'   105--123. \doi{10.1016/j.visres.2016.02.002}
#'
#' Wichmann, F. A., & Hill, N. J. (2001). The psychometric function: I.
#'   Fitting, sampling, and goodness of fit. \emph{Perception & Psychophysics},
#'   \emph{63}(8), 1293--1313. \doi{10.3758/BF03194544}
#'
#' @keywords distribution
#' @export
#' @examples
#' # Probability of 7 correct out of 10 2AFC trials at the midpoint
#' dpsychometric_function(7, intensity = 1, midpoint = 1, width = 2, guess = 0.5,
#'                        n_trials = 10)
#'
#' # Simulate a method-of-constant-stimuli experiment with a Weibull observer
#' dat <- data.frame(contrast = rep(c(0.01, 0.02, 0.04, 0.08, 0.16), 4))
#' dat$n_correct <- rpsychometric_function(nrow(dat), dat$contrast, midpoint = 0.04,
#'                                         width = 2, guess = 0.5, lapse = 0.02,
#'                                         n_trials = 40, sigmoid = "weibull")
#' head(dat)
dpsychometric_function <- function(x, intensity, midpoint, width, guess = 0, lapse = 0,
                                   n_trials = 1,
                                   sigmoid = c("normal", "logistic", "gumbel_min",
                                               "gumbel_max", "weibull", "lognormal",
                                               "loglogistic"),
                                   log = FALSE) {
  sigmoid <- match.arg(sigmoid)
  stopif(anyNA(x), "x must not contain NA")
  stopif(anyNA(n_trials), "n_trials must not contain NA")
  stopif(any(x < 0), "x must be non-negative")
  stopif(any(n_trials < 1), "n_trials must be positive")
  .psychometric_check_pars(intensity, midpoint, width, guess, lapse, sigmoid)
  n <- .obs_length(x, intensity, midpoint, width, guess, lapse, n_trials)
  if (n == 0L) return(numeric(0))
  x <- rep_len(x, n)
  n_trials <- rep_len(n_trials, n)
  stopif(any(x > n_trials), "x must not exceed n_trials")

  lp <- .psychometric_log_probs(
    rep_len(intensity, n), rep_len(midpoint, n), rep_len(width, n),
    rep_len(guess, n), rep_len(lapse, n), sigmoid
  )
  out <- lchoose(n_trials, x) +
    times_nonzero(x, lp$one) +
    times_nonzero(n_trials - x, lp$zero)
  if (log) out else exp(out)
}


#' @rdname psychometric_function_dist
#' @export
rpsychometric_function <- function(n, intensity, midpoint, width, guess = 0, lapse = 0,
                                   n_trials = 1,
                                   sigmoid = c("normal", "logistic", "gumbel_min",
                                               "gumbel_max", "weibull", "lognormal",
                                               "loglogistic")) {
  sigmoid <- match.arg(sigmoid)
  n <- .n_draws(n)
  stopif(anyNA(n_trials), "n_trials must not contain NA")
  stopif(any(n_trials < 1), "n_trials must be positive")
  .psychometric_check_pars(intensity, midpoint, width, guess, lapse, sigmoid)

  lp <- .psychometric_log_probs(
    rep_len(intensity, n), rep_len(midpoint, n), rep_len(width, n),
    rep_len(guess, n), rep_len(lapse, n), sigmoid
  )
  stats::rbinom(n, rep_len(n_trials, n), exp(lp$one))
}

#' @title Distribution functions for the target confusability competition model
#'
#' @description Probability mass and random generation for the response error
#'   under [tcc()]: each of `n_options` options produces a memory-match signal
#'   with mean `d * f(x)` plus independent noise, and the response is the
#'   option with the strongest signal. The noise is normal with unit variance
#'   or, with `noise = "gumbel"`, standard Gumbel, which makes the probability
#'   of an option the softmax of `d * f(x)` over all options.
#'
#' @name tcc_dist
#'
#' @inheritSection bmm_distributions Vector arguments
#'
#' @param x Vector of response errors in radians; each is binned to the
#'   nearest option, as [tcc()] does with `units = "radians"`.
#' @param n Number of observations to generate.
#' @param d Memory strength, the mean signal of the target (recycled).
#' @param similarity Similarity of an option to the target at each distance
#'   0, 1, ..., `n_options / 2` options, starting with 1 (see [tcc()]).
#' @param n_options Number of response options, an even number.
#' @param noise The noise on each option's signal, `"gaussian"` or `"gumbel"`
#'   (see the section Noise of [tcc()]).
#' @param log Logical; if `TRUE`, the log probability is returned.
#'
#' @return `dtcc()` returns the probability of the option each `x` falls on (a
#'   probability mass, not a density: divide by `2 * pi / n_options` for the
#'   density in radians). `rtcc()` returns response errors in radians at the
#'   option centres, in (-pi, pi].
#'
#' @references `r paste(.model_tcc(noise = "gumbel")$citation, collapse = "\n\n")`
#'
#' @keywords distribution
#'
#' @examples
#' f <- tcc_similarity("laplace", kappa = 1 / deg2rad(20))
#' x <- 2 * pi * (-179:180) / 360
#' plot(x, dtcc(x, d = 2, similarity = f), type = "h")
#' hist(rtcc(2000, d = 2, similarity = f), breaks = 60)
#' # Gumbel noise: the softmax of d * f(x)
#' plot(x, dtcc(x, d = 5, similarity = f, noise = "gumbel"), type = "h")
#' @export
dtcc <- function(x, d, similarity, n_options = 360, log = FALSE,
                 noise = c("gaussian", "gumbel")) {
  noise <- match.arg(noise)
  .check_tcc_args(similarity, n_options)
  logp <- .tcc_noise_logp(noise)
  dist <- abs(.tcc_bin(x, n_options, "radians")) + 1
  n <- if (length(x) && length(d)) max(length(x), length(d)) else 0L
  dist <- rep_len(dist, n)
  d <- rep_len(d, n)
  out <- rep(NA_real_, n)
  for (value in unique(d[!is.na(d)])) {
    rows <- which(d == value)
    out[rows] <- logp(value, similarity)[dist[rows]]
  }
  if (log) out else exp(out)
}

#' @rdname tcc_dist
#' @export
rtcc <- function(n, d, similarity, n_options = 360, noise = c("gaussian", "gumbel")) {
  noise <- match.arg(noise)
  .check_tcc_args(similarity, n_options)
  n <- .n_draws(n)
  logp <- .tcc_noise_logp(noise)
  d <- rep_len(d, n)
  offsets <- seq(-n_options / 2 + 1, n_options / 2)
  out <- rep(NA_real_, n)
  for (value in unique(d[!is.na(d)])) {
    rows <- which(d == value)
    prob <- exp(logp(value, similarity))[abs(offsets) + 1]
    out[rows] <- sample(offsets, length(rows), replace = TRUE, prob = prob)
  }
  2 * pi * out / n_options
}

.tcc_noise_logp <- function(noise) {
  if (noise == "gumbel") .tcc_gumbel_logp else .tcc_logp
}
