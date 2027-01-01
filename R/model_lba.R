# Per-distribution spec: everything that differs between the four drift-rate
# distributions. `drift` describes the driftc/drifte accumulator parameters; the
# gap/sp/ndt/s block lives in .lba_shared (identical across all distributions).
.lba_dist_specs <- list(
  normal = list(
    s_desc = "drift rate SD (fixed to 1 by default, i.e. `s = 0` on the log scale)",
    drift = list(
      desc = "mean drift rate (before truncation at zero)",
      link = "identity",
      priors = list(
        driftc = list(main = "normal(3, 1)", effects = "normal(0, 0.5)", sd = "exponential(1)"),
        drifte = list(main = "normal(1, 1)", effects = "normal(0, 0.5)", sd = "exponential(1)")
      ),
      inits = list(driftc = c(2, 4), drifte = c(0.5, 2))
    )
  ),
  gamma = list(
    s_desc = "rate parameter (fixed to 1 by default, i.e. `s = 0` on the log scale)",
    drift = list(
      desc = "drift rate (gamma shape)",
      link = "log",
      priors = list(
        driftc = list(main = "normal(1, 0.5)", effects = "normal(0, 0.3)", sd = "exponential(2)"),
        drifte = list(main = "normal(0.5, 0.5)", effects = "normal(0, 0.3)", sd = "exponential(2)")
      ),
      inits = list(driftc = c(1.5, 3), drifte = c(0.8, 2))
    )
  ),
  frechet = list(
    s_desc = "scale parameter (fixed to 1 by default, i.e. `s = 0` on the log scale)",
    drift = list(
      desc = "drift rate (Frechet shape)",
      link = "log",
      priors = list(
        driftc = list(main = "normal(1, 0.5)", effects = "normal(0, 0.3)", sd = "exponential(2)"),
        drifte = list(main = "normal(0.5, 0.5)", effects = "normal(0, 0.3)", sd = "exponential(2)")
      ),
      inits = list(driftc = c(1.5, 3), drifte = c(0.8, 2))
    )
  ),
  lognormal = list(
    s_desc = "sdlog parameter (fixed to 1 by default, i.e. `s = 0` on the log scale)",
    drift = list(
      desc = "drift rate (meanlog)",
      link = "identity",
      priors = list(
        driftc = list(main = "normal(0.5, 0.5)", effects = "normal(0, 0.3)", sd = "exponential(2)"),
        drifte = list(main = "normal(0, 0.5)", effects = "normal(0, 0.3)", sd = "exponential(2)")
      ),
      inits = list(driftc = c(0.2, 0.8), drifte = c(-0.3, 0.3))
    )
  )
)

# The gap/sp/ndt/s block, shared by all distributions and both versions. `s` has
# a shared link but a per-distribution description (added from .lba_dist_specs).
.lba_shared <- list(
  parameters = list(
    gap = "threshold gap: the threshold is b = gap + sp",
    sp = "maximum starting point (uniform on 0 to sp)",
    ndt = "non-decision time"
  ),
  links = list(gap = "log", sp = "log", ndt = "log", s = "log"),
  priors = list(
    gap = list(main = "normal(-0.5, 0.5)", effects = "normal(0, 0.3)", sd = "exponential(2)"),
    sp = list(main = "normal(-1, 0.5)", effects = "normal(0, 0.3)", sd = "exponential(2)"),
    ndt = list(main = "normal(-1.5, 0.5)", effects = "normal(0, 0.3)", sd = "exponential(2)"),
    s = list(main = "normal(0, 0.3)", effects = "normal(0, 0.2)", sd = "exponential(2)")
  ),
  inits = list(
    mu = c(-0.5, 0.5), gap = c(0.3, 0.8), sp = c(0.2, 0.5),
    ndt = c(0.025, 0.05), s = c(0.8, 1.2)
  )
)

# Compose the spec for one (distribution, version). Drift parameters precede the
# shared block: downstream code recovers accumulator names via
# setdiff(names(parameters), c("gap", "sp", "ndt", "s")), which relies on order.
.lba_model_spec <- function(distribution, version) {
  ds <- .lba_dist_specs[[distribution]]
  shared_params <- c(.lba_shared$parameters, list(s = ds$s_desc))
  fixed_parameters <- list(mu = 0, s = 0)

  if (version == "custom") {
    return(nlist(
      parameters = shared_params,
      links = .lba_shared$links,
      fixed_parameters,
      priors = .lba_shared$priors,
      init_ranges = .lba_shared$inits
    ))
  }

  nlist(
    parameters = c(
      list(
        driftc = paste(ds$drift$desc, "for correct accumulator"),
        drifte = paste(ds$drift$desc, "for error accumulators")
      ),
      shared_params
    ),
    links = c(list(driftc = ds$drift$link, drifte = ds$drift$link), .lba_shared$links),
    fixed_parameters,
    priors = c(ds$drift$priors, .lba_shared$priors),
    init_ranges = c(.lba_shared$inits, ds$drift$inits)
  )
}

# the parameters every version has, which a custom version's response
# categories cannot be named after (see race_reserved_names())
.lba_shared_pars <- c("gap", "sp", "ndt", "s")

# the identifiers of .lba_stan_code()'s likelihood that a category could
# shadow (stanc refuses the program). Its locals carry an lba_ prefix, which a
# category cannot have because brms refuses underscores in dpar names, and N
# is reserved for every model (.stan_reserved)
.lba_stan_names <- c("rt", "response")

.model_lba <- function(
    rt = NULL,
    response = NULL,
    n_choices = NULL,
    accumulators = NULL,
    links = NULL,
    version = "simple",
    distribution = "normal",
    call = NULL,
    ...) {
  vt <- .lba_model_spec(distribution, version)
  out <- structure(
    list(
      resp_vars = nlist(rt, response),
      other_vars = nlist(n_choices, accumulators, distribution),
      domain = "Decision making",
      task = "Choices and response times",
      name = "Linear Ballistic Accumulator",
      citation = glue(
        "Brown, S. D., & Heathcote, A. (2008). The simplest complete model of \\
        choice response time: Linear ballistic accumulation. Cognitive \\
        Psychology, 57(3), 153-178. https://doi.org/10.1016/j.cogpsych.2007.12.002"
      ),
      version = version,
      requirements = glue(
        "- Response times should be passed in seconds", "\n",
        "- For version 'simple': response variable should be integer-coded ",
        "(1 = correct, 2:K = errors)", "\n",
        "- For version 'custom': response variable should contain character ",
        "labels matching the response categories named in the formula"
      ),
      parameters = vt[["parameters"]],
      links = vt[["links"]],
      fixed_parameters = vt[["fixed_parameters"]],
      default_priors = vt[["priors"]],
      init_ranges = vt[["init_ranges"]],
      trial_level = TRUE,
      functions = list(density = "dlba", generator = "rlba")
    ),
    class = c("bmmodel", "lba", paste0("lba_", version)),
    call = call
  )

  set_links(out, links)
}

# The custom version learns its accumulator names from the formula, so at
# construction there is no vocabulary to validate a links argument against;
# check_model.lba_custom does it once the categories are known
#' @exportS3Method
settable_links.lba_custom <- function(model) {
  NULL
}

#' @title `r .model_lba()$name`
#' @name lba
#' @details `r model_docs(.model_lba())`
#' @param rt The name of the variable in the dataset containing the response
#'   times. Response times should be coded in seconds (not milliseconds).
#' @param response The name of the variable in the dataset containing the
#'   response. For the `"simple"` version, responses should be
#'   integer-coded: 1 = correct response, 2 through K = error responses, where
#'   K is the total number of response categories (`n_choices`).
#'   Factor and character-digit responses are accepted and converted
#'   automatically. For the `"custom"` version, responses should be character
#'   or factor labels matching the response categories named in the formula.
#' @param n_choices An integer specifying K, the total number of response
#'   categories: the correct one and K - 1 errors (K >= 2). Required for
#'   `version = "simple"`. Not used for `version = "custom"` (inferred from
#'   the formula).
#' @param version A character string specifying which version of the LBA model
#'   to use. Options are:
#'   \itemize{
#'     \item `"simple"` (default): Two drift parameters, `driftc` for the
#'       correct accumulator (response = 1) and `drifte` for all error
#'       accumulators. Every one of the `n_choices - 1` error accumulators runs
#'       with the same `drifte`, and which error was given is not used by the
#'       likelihood (only correct vs. error). The scale parameter `s` is shared
#'       and fixed to 1 by default (`s = 0` on the log scale). This covers the
#'       common case where interest is in the speed of correct vs. error
#'       processing. To estimate a drift parameter for each error category, use
#'       the `"custom"` version.
#'     \item `"custom"`: One drift parameter per response category, which has
#'       the name of the category. The categories are defined by the formula
#'       LHS names (e.g., `left ~ 1, right ~ 1`), at least two of them.
#'       The response column must contain character labels matching these names.
#'       Supports per-category `accumulators`.
#'   }
#' @param distribution A character string specifying the trial-to-trial drift
#'   rate distribution. All distributions use `driftc`/`drifte` as drift
#'   parameters (for the simple version), but their interpretation and link
#'   function differ:
#'   \itemize{
#'     \item `"normal"` (default): Drift rates drawn from a normal distribution
#'       truncated at zero. `driftc`/`drifte` = its mean before the truncation
#'       (identity link), `s` = its SD (fixed=1). See the section on negative
#'       mean drift rates.
#'     \item `"gamma"`: Drift rates drawn from a gamma distribution.
#'       `driftc`/`drifte` = shape parameter (log link), `s` = rate (fixed=1).
#'     \item `"frechet"`: Drift rates drawn from a Frechet distribution.
#'       `driftc`/`drifte` = shape parameter (log link), `s` = scale (fixed=1).
#'     \item `"lognormal"`: Drift rates drawn from a lognormal distribution.
#'       `driftc`/`drifte` = meanlog parameter, which may take any real value
#'       (identity link), `s` = sdlog (fixed=1). The formula has to fix `gap` or
#'       `sp` as well; see the section on identifiability.
#'   }
#' @param accumulators For `version = "custom"` only. A named vector
#'   specifying the number of racing accumulators per response category.
#'   Can be a named integer vector for constant counts or a named character
#'   vector of column names for trial-varying counts. If omitted, defaults to
#'   1 accumulator per category.
#' @param links A named list of link functions for the model parameters.
#' @param ... Additional arguments passed internally (for testing purposes).
#' @section Default priors: The `ndt` intercept prior is `normal(-1.5, 0.5)`
#'   on the log scale (median 0.22 s), the same as `ddm()`'s. An earlier
#'   `normal(-2, 0.3)` (median 0.135 s, 2% of its mass above 0.25 s) pulled
#'   `ndt` down and drift rates/thresholds up on a 400-trial recovery.
#'
#'   Random-effects SDs get `exponential(1)` for the identity-linked normal
#'   mean drift and `exponential(2)` for the log-linked shape drifts (gamma,
#'   Frechet), the lognormal meanlog (a log-scale quantity), and for `gap`,
#'   `sp`, `ndt` and `s`. For the normal drift and the shared parameters these
#'   are the rates `ddm()` and `ezdm()` use: rate 1 for an identity-linked
#'   drift rate and rate 2 for log-linked, boundary, non-decision-time and
#'   start-point parameters. These rates are anchored on the hierarchical
#'   simulation design used for the LBA recovery (between-subject SDs
#'   0.30-0.60 for `driftc`, 0.20-0.50 for `drifte`, and 0.10-0.25 on the log
#'   scale for `gap`, `sp`, `ndt`): `exponential(1)` puts 36% of its mass
#'   below 0.45, `exponential(2)` puts 29% below 0.17.
#'
#'   For `version = "custom"`, the model does not know which response category
#'   is correct, so the drift parameter of every category gets the default
#'   priors of `driftc`, with `normal(3, 1)` on the intercept of a normal
#'   drift. That can be too high for a category that holds errors or is rarely
#'   chosen. The defaults of `drifte` differ only in the intercept prior, which
#'   is `normal(1, 1)` for the normal, `normal(0.5, 0.5)` for the gamma and
#'   Frechet and `normal(0, 0.5)` for the lognormal drift: pass it for such a
#'   category, here for one named `lure` with the formula `lure ~ 1` and a
#'   normal drift:
#'
#'   ```r
#'   bmm(formula, data, model,
#'       prior = brms::set_prior("normal(1, 1)", class = "Intercept", dpar = "lure"))
#'   ```
#' @section Threshold `b`: The model estimates the threshold as its distance
#'   `gap` from the largest starting point `sp`, so that it lies above every
#'   starting point: `b = gap + sp`. In the rtdists package, `b` has the same
#'   name and `sp` is called `A`. With the default links, `summary(fit)` shows
#'   `gap` and `sp` on the log scale, where their sum is not the threshold. To
#'   report `b`, add the two on their native scale for each posterior draw:
#'
#'   ```r
#'   np <- native_parameters(fit, pars = c("gap", "sp"), re_formula = NA)
#'   b <- np$value[np$parameter == "gap"] + np$value[np$parameter == "sp"]
#'   quantile(b, c(0.025, 0.5, 0.975))
#'   ```
#'
#'   `re_formula = NA` leaves out the group-level effects. If the formula has
#'   predictors, `np` has one column per predictor and one row per draw for
#'   every observed combination of their values: summarise `b` within each
#'   combination.
#' @section Numerical notes: For `distribution = "gamma"`, the drift's shape
#'   is `driftc`/`drifte` (internally the likelihood evaluates the gamma CDF
#'   at shape `driftc`/`drifte` + 1), and `s * b / t` grows without bound as
#'   `ndt` approaches the fastest response time. Stan Math's gamma CDF has an
#'   approximate shape partial at every shape (worst above shape 10 and in
#'   the far tails) and an undefined one once the
#'   CDF saturates (stan-dev/math #3408), making the gamma drift the slowest
#'   and least robust of the four distributions near the fastest response
#'   times; the default gamma prior keeps shape away from this region.
#'
#'   For `distribution = "frechet"`, the accumulator's moment integral has no
#'   closed form and is evaluated by a 16-point Gauss-Legendre rule, accurate
#'   to 1e-6 nats for `sp / gap <= 6`, 6e-5 nats at 10, and 8.7e-3 nats at 40;
#'   the default priors put `sp / gap` near 0.6.
#' @section Negative mean drift rates: With `distribution = "normal"`, the
#'   drift parameters (`driftc` and
#'   `drifte`, or one per category for `version = "custom"`) are the mean of
#'   the normal distribution before it is truncated at zero, the `posdrift`
#'   convention of the rtdists package. They can be negative, and often are
#'   for a response that is rarely given. Such an accumulator still has a
#'   positive drift rate on every trial, and a negative estimate says that
#'   these rates lie close to zero. For an estimate `v`, the mean drift rate
#'   after truncation is `v + s * dnorm(v / s) / pnorm(v / s)`: with `s = 1`
#'   that is 3.004 for `v = 3`, 0.525 for `v = -1` and 0.226 for `v = -4`.
#'   Apply the formula to the posterior draws to report drift rates on that
#'   scale, here for a `drifte` without predictors and the default `s = 1`:
#'
#'   ```r
#'   v <- posterior::as_draws_df(fit)$b_drifte_Intercept
#'   mean(v + dnorm(v) / pnorm(v))
#'   ```
#' @section Identifiability of `s`, `gap` and `sp`: The unit of the evidence is
#'   arbitrary: multiplying every drift rate, `gap` and `sp` by the same
#'   constant changes no response time. One parameter has to be fixed to set
#'   the unit, and which one depends on `distribution`.
#'
#'   For `"normal"`, `"gamma"` and `"frechet"` it is `s`, fixed to 1 by
#'   convention (`0` on the log scale). [bmm()] warns if the formula frees `s`;
#'   free it only with `gap` or `sp` fixed in its place.
#'
#'   For `"lognormal"`, `s` is the sdlog, which does not depend on the unit:
#'   doubling `gap` and `sp` and adding `log(2)` to every drift parameter leaves
#'   the likelihood unchanged, although `s` is fixed. [bmm()] therefore stops
#'   unless the formula fixes `gap` or `sp`:
#'
#'   ```r
#'   bmf(driftc ~ 1, drifte ~ 1, gap = -0.5, sp ~ 1, ndt ~ 1)
#'   ```
#'
#'   A fixed value is on the scale of the parameter's link, as in
#'   `summary(fit)`. With the default log link, `gap = -0.5` is a threshold gap
#'   of `exp(-0.5)`, about 0.61. It is the centre of the default prior of
#'   `gap`, so the default priors of the other parameters fit it; the drift
#'   parameters and `sp` are estimated relative to it. A formula with
#'   predictors on `gap` needs `sp` fixed instead, for example at the centre of
#'   its default prior, `sp = -1`. Where there is a choice, fix `gap`: with `sp`
#'   fixed at a value below `gap`, as in the default priors, a higher threshold
#'   and higher drift rates predict almost the same data, so the priors largely
#'   decide between them.
#' @section Responses at or below `ndt`: No accumulator can finish before the
#'   non-decision time has passed, so a response time at or below `ndt` has
#'   likelihood zero. One such response sets the log likelihood of the whole
#'   data set to `-Inf`: `ndt` has to stay below every response time it
#'   applies to, and a single anticipation pulls it down for all trials.
#'   Sampling starts from an intercept of `ndt` between 0.4 and 0.6 times the
#'   fastest response, where the likelihood is finite. Remove anticipations
#'   and other fast guesses before the fit, trial by trial, for example with a
#'   lower cut-off on the response times of each participant.
#' @section log_lik and posterior predictions: `log_lik()`/`loo()` use the
#'   category-level likelihood: for `version = "simple"`, an error trial with
#'   `K` response categories contributes `log(K - 1)` more than a
#'   per-response likelihood would, i.e. the likelihood of "some error"
#'   rather than of the specific error observed. Because of that constant,
#'   `loo()` values of a `"simple"` fit are not comparable with those of a
#'   `"custom"` fit of the same data.
#'
#'   `posterior_epred()` returns the expected response time (`ndt` plus the
#'   integral of the race survivor); it is deterministic, not
#'   simulation-based. It integrates the race for every draw and observation,
#'   at about half a millisecond each for the normal drift (some 30 minutes
#'   for 4000 draws of 1000 observations); `posterior_epred(fit, ndraws = )`
#'   limits the cost. The mean is infinite for a race in which only one
#'   normal-drift accumulator runs (an `accumulators` column that leaves one
#'   category with one accumulator on a trial), and for a race of gamma-drift
#'   accumulators whose shapes sum to at most 1; with Frechet and lognormal
#'   drifts it is always finite. `posterior_epred()` returns `Inf` for the
#'   draws concerned, because that is their mean, and warns once per call with
#'   the number of observations affected. The median or other quantiles of
#'   `posterior_predict()` describe such trials instead.
#'
#'   `pp_check(fit, resp_var = "rt")` checks the response times and
#'   `pp_check(fit, resp_var = "response")` checks the response category
#'   (1 = correct, 2 = error for `version = "simple"`; category order for
#'   `version = "custom"`). `pp_check_vars(fit)` lists the available checks.
#' @return An object of class `bmmodel`
#' @note Both versions describe the same response type (a categorical winner in
#'   a choice-RT race), so they live in one constructor rather than separate
#'   model functions: `"simple"` is an accuracy-coded convenience layer (correct
#'   vs. error) over the general per-accumulator case handled by `"custom"`.
#' @export
#' @keywords bmmodel
#' @seealso [dlba()], [plba()], [qlba()] and [rlba()] for the density,
#'   distribution, quantile and random generation functions.
#' @examplesIf isTRUE(Sys.getenv("BMM_EXAMPLES"))
#' # simple version with 2 response categories
#' dat <- rlba(n = 500, drift = c(3, 1.5), gap = 0.5, sp = 0.5, ndt = 0.2)
#' model <- lba(rt = "rt", response = "response", n_choices = 2)
#' formula <- bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
#' fit <- bmm(formula, dat, model, cores = 4, backend = "cmdstanr")
lba <- function(rt, response, n_choices = NULL,
                version = c("simple", "custom"),
                distribution = c("normal", "gamma", "frechet", "lognormal"),
                accumulators = NULL, links = NULL, ...) {
  call <- match.call()
  .check_constructor_dots(list(...))
  stop_missing_args()
  version <- match.arg(version)
  distribution <- match.arg(distribution)
  if (version == "simple") {
    stopif(
      is.null(n_choices) || !is.numeric(n_choices) ||
        n_choices < 2 || n_choices != round(n_choices),
      "n_choices must be an integer >= 2 for version 'simple'."
    )
    n_choices <- as.integer(n_choices)
  } else {
    n_choices <- NULL
  }
  .model_lba(
    rt = rt,
    response = response,
    n_choices = n_choices,
    accumulators = accumulators,
    links = links,
    version = version,
    distribution = distribution,
    call = call
  )
}

# Measuring the evidence in another unit changes no response time, so one
# parameter has to set that unit. For a normal, gamma or Frechet drift it is s,
# fixed to 1 by default; the user may fix gap or sp in its place, so freeing s
# is a warning rather than an error. The s of a lognormal drift is an sdlog,
# which has no unit: a change of unit moves the meanlogs, gap and sp, and none
# of them is fixed by default
#' @export
check_model.lba <- function(model, data = NULL, formula = NULL) {
  constants <- names(formula)[is_constant(formula)]
  lognormal <- model$other_vars$distribution == "lognormal"
  stopif(
    lognormal && is_bmmformula(formula) && !any(c("gap", "sp") %in% constants),
    "With a lognormal drift, `gap` and `sp` cannot both be estimated: \\
    multiplying them by a constant and adding its logarithm to every drift \\
    parameter leaves the likelihood unchanged. Fix one of them in the formula, \\
    on the scale of its link: `gap = -0.5` usually locates the drift \\
    parameters better, `sp = -1` is for a `gap` with predictors. See ?lba."
  )
  warnif(
    !lognormal && "s" %in% setdiff(names(formula), constants),
    "The formula estimates `s`, which sets the unit of the evidence. The LBA \\
    likelihood cannot identify that unit: measuring the evidence in another \\
    one changes `s`, `gap`, `sp` and the mean of a normal drift, but not the \\
    likelihood. `s` is fixed to 1 by convention; free it only with `gap` or \\
    `sp` fixed in its place. See ?lba."
  )
  NextMethod("check_model")
}

#' @export
check_model.lba_custom <- function(model, data = NULL, formula = NULL) {
  if (!is.null(formula)) {
    cat_pars <- race_category_names(formula, .lba_shared_pars, .lba_stan_names)
    # a one-horse race has no choice to model, and a single normal-drift
    # accumulator has no finite mean response time
    stopif(
      length(cat_pars) < 2,
      "The custom version of lba() needs at least two response categories in \\
      the formula, but it names only {collapse_comma(cat_pars)}. A single \\
      category leaves no choice to model."
    )

    known <- c(cat_pars, .lba_shared_pars)
    unknown <- setdiff(names(model$links), known)
    stopif(
      length(unknown) > 0,
      "Unrecognized link target(s): {collapse_comma(unknown)}. \\
      lba() takes links for {collapse_comma(known)}"
    )

    drift <- .lba_dist_specs[[model$other_vars$distribution]]$drift
    for (p in cat_pars) {
      model$parameters[[p]] <- paste0(drift$desc, " for '", p, "' accumulator")
      if (is.null(model$links[[p]])) model$links[[p]] <- drift$link
      if (is.null(model$default_priors[[p]])) {
        model$default_priors[[p]] <- drift$priors$driftc
      }
      if (is.null(model$init_ranges[[p]])) {
        model$init_ranges[[p]] <- drift$inits$driftc
      }
    }

    model$other_vars$resp_cats <- cat_pars
  }

  NextMethod("check_model")
}

# The simple version pools the errors into one accumulator column next to the
# correct one; the custom version has one per formula category, which
# check_model() reads from the formula
#' @exportS3Method
built_data_columns.lba <- function(model) {
  n_cats <- if (model$version == "simple") 2 else length(model$other_vars$resp_cats)
  c(
    race_cat_column("lba"), race_count_columns("lba", n_cats),
    NextMethod("built_data_columns")
  )
}

#' @export
check_data.lba <- function(model, data, formula) {
  race_check_data(model, data)
  NextMethod("check_data")
}

#' @export
check_data.lba_simple <- function(model, data, formula) {
  data <- race_code_simple_response(model, data, "lba")
  NextMethod("check_data")
}

#' @export
check_data.lba_custom <- function(model, data, formula) {
  data <- race_code_custom_response(model, data, "lba", .lba_shared_pars)
  model$other_vars$n_choices <- length(model$other_vars$resp_cats)
  NextMethod("check_data")
}

#' @export
create_initfun.lba <- function(model, data, formula, prior = NULL, ...) {
  model$init_ranges$ndt <- .ndt_init_range(data[[model$resp_vars$rt]])
  NextMethod()
}

#' @export
bmf2bf.lba_simple <- function(model, formula) {
  race_bf(model, "lba", 2)
}

#' @export
bmf2bf.lba_custom <- function(model, formula) {
  race_bf(model, "lba", length(model$other_vars$resp_cats))
}

# The family is written out per category, without per-trial arrays of drifts
# and counts: for the normal drift that is 4 to 11 % less per gradient, with
# the same lp and gradients (bmm#349, December 2026)
.lba_stan_code <- function(family_name, cat_names, distribution) {
  n_cats <- length(cat_names)
  j <- seq_len(n_cats)
  prefix <- paste0("lba_", distribution)
  kernel_args <- glue("(lba_dt | {cat_names}[lba_i], lba_thr, sp[lba_i], s[lba_i])")
  sc_path <- system.file("stan_chunks", package = "bmm")

  paste(
    c(
      read_lines2(file.path(sc_path, "lba_shared_functions.stan")),
      read_lines2(file.path(sc_path, paste0(prefix, "_functions.stan"))),
      "// log likelihood of all trials: the winner's density times the survivors of the accumulators it beat",
      glue(
        "real {family_name}_lpdf(vector rt, vector mu, ",
        "{paste(paste0('vector ', cat_names), collapse = ', ')}, ",
        "vector gap, vector sp, vector ndt, vector s, array[] int response, ",
        "{paste(paste0('array[] int n', j), collapse = ', ')}) {{"
      ),
      "  int N = num_elements(rt);",
      "  real log_lik = 0;",
      "  for (lba_i in 1:N) {",
      "    real lba_thr = gap[lba_i] + sp[lba_i];",
      "    real lba_dt = rt[lba_i] - ndt[lba_i];",
      "    real lba_lp;",
      "    if (lba_dt <= 0) return negative_infinity();",
      glue("    int lba_reps{j} = (response[lba_i] == {j}) ? n{j}[lba_i] - 1 : n{j}[lba_i];"),
      glue(
        "    {ifelse(j == n_cats, 'else', paste0(ifelse(j == 1, 'if', 'else if'), ' (response[lba_i] == ', j, ')'))} ",
        "lba_lp = log(n{j}[lba_i]) + {prefix}_single_lpdf{kernel_args};"
      ),
      glue("    if (lba_reps{j} > 0) lba_lp += lba_reps{j} * {prefix}_single_lccdf{kernel_args};"),
      "    log_lik += lba_lp;",
      "  }",
      "  return log_lik;",
      "}"
    ),
    collapse = "\n"
  )
}

#' @export
configure_model.lba_simple <- function(model, data, formula) {
  links <- model$links
  dist <- model$other_vars$distribution
  cat_names <- c("driftc", "drifte")
  formula <- bmf2bf(model, formula)

  dpars <- c("mu", cat_names, "gap", "sp", "ndt", "s")
  link_vec <- c(
    "identity",
    vapply(cat_names, function(p) links[[p]], character(1)),
    links$gap, links$sp, links$ndt,
    if (is.null(links$s)) "log" else links$s
  )

  family_name <- paste0("lba_", dist, "_simple")
  formula$family <- brms::custom_family(
    family_name,
    dpars = dpars,
    links = link_vec,
    ub = rep(NA, length(dpars)),
    lb = rep(NA, length(dpars)),
    type = "real",
    vars = race_family_vars(length(cat_names)),
    loop = FALSE,
    log_lik = log_lik_lba_simple,
    posterior_predict = posterior_predict_lba_simple,
    posterior_epred = posterior_epred_lba_simple
  )

  stan_code <- .lba_stan_code(family_name, cat_names, dist)
  stanvars <- brms::stanvar(scode = stan_code, block = "functions")

  nlist(formula, data, stanvars)
}

#' @export
configure_model.lba_custom <- function(model, data, formula) {
  links <- model$links
  dist <- model$other_vars$distribution
  cat_names <- model$other_vars$resp_cats
  n_cats <- length(cat_names)
  formula <- bmf2bf(model, formula)

  dpars <- c("mu", cat_names, "gap", "sp", "ndt", "s")
  link_vec <- c(
    "identity",
    vapply(cat_names, function(p) links[[p]], character(1)),
    links$gap, links$sp, links$ndt,
    if (is.null(links$s)) "log" else links$s
  )

  family_name <- paste0("lba_", dist, "_custom")

  formula$family <- brms::custom_family(
    family_name,
    dpars = dpars,
    links = link_vec,
    ub = rep(NA, length(dpars)),
    lb = rep(NA, length(dpars)),
    type = "real",
    vars = race_family_vars(n_cats),
    loop = FALSE,
    log_lik = log_lik_lba_custom,
    posterior_predict = posterior_predict_lba_custom,
    posterior_epred = posterior_epred_lba_custom
  )

  stan_code <- .lba_stan_code(family_name, cat_names, dist)
  stanvars <- brms::stanvar(scode = stan_code, block = "functions")

  nlist(formula, data, stanvars)
}

.lba_log_lik <- function(i, prep, cat_names, n_cats) {
  rt <- prep$data$Y[i]
  response <- prep$data$vint1[i]
  gap <- brms::get_dpar(prep, "gap", i = i)
  sp <- brms::get_dpar(prep, "sp", i = i)
  ndt <- brms::get_dpar(prep, "ndt", i = i)
  s <- brms::get_dpar(prep, "s", i = i)

  dist <- .lba_dist_from_family(prep$family$name)

  t <- rt - ndt
  t[t <= 0] <- NA
  b <- gap + sp
  A <- sp

  n_cat <- race_counts(prep, i, n_cats)

  drift_win <- brms::get_dpar(prep, cat_names[response], i = i)
  log_lik <- log(n_cat[response]) + .lba_lpdf_single(t, drift_win, b, A, s, dist)
  if (n_cat[response] > 1) {
    log_lik <- log_lik + (n_cat[response] - 1) * .lba_lsurv_single(t, drift_win, b, A, s, dist)
  }
  for (j in seq_len(n_cats)) {
    if (j == response || n_cat[j] == 0) next
    drift_j <- brms::get_dpar(prep, cat_names[j], i = i)
    log_lik <- log_lik + n_cat[j] * .lba_lsurv_single(t, drift_j, b, A, s, dist)
  }

  log_lik[is.na(log_lik)] <- -Inf
  log_lik
}

.lba_posterior_predict <- function(i, prep, cat_names, n_cats, ...) {
  gap <- brms::get_dpar(prep, "gap", i = i)
  sp <- brms::get_dpar(prep, "sp", i = i)
  ndt <- brms::get_dpar(prep, "ndt", i = i)
  s <- brms::get_dpar(prep, "s", i = i)
  dist <- .lba_dist_from_family(prep$family$name)
  n_draws <- prep$ndraws
  drift <- lapply(cat_names, function(p) brms::get_dpar(prep, p, i = i))
  n_cat <- race_counts(prep, i, n_cats)

  b <- gap + sp
  min_ft <- rep(Inf, n_draws)
  for (j in seq_len(n_cats)) {
    if (n_cat[j] == 0) next
    for (k in seq_len(n_cat[j])) {
      start <- stats::runif(n_draws, 0, sp)
      dv <- .rlba_drift(dist, drift[[j]], s)
      min_ft <- pmin(min_ft, (b - start) / dv)
    }
  }
  min_ft + ndt
}

# E[RT] = ndt + int_0^inf S_race(t) dt, with S_race = prod_j S_j(t)^n_j the
# probability that no accumulator has finished by decision time t. The drift
# distributions have no closed-form quantile of the race, so race_time_range()
# searches the range over which to integrate (the K = 2 normal race decays like
# 1/t^2: a finite mean with an infinite variance, so a Monte-Carlo mean of the
# draws never settles)
.lba_posterior_epred <- function(prep, cat_names, n_cats, ...) {
  n_obs <- prep$nobs
  n_draws <- prep$ndraws
  dist <- .lba_dist_from_family(prep$family$name)

  epred <- matrix(NA_real_, nrow = n_draws, ncol = n_obs)
  infinite_obs <- logical(n_obs)
  for (i in seq_len(n_obs)) {
    n_cat <- race_counts(prep, i, n_cats)
    drift <- lapply(cat_names, function(p) brms::get_dpar(prep, p, i = i))
    # slow finishing times come from drifts near 0, and the race's survivor
    # decays like t^-k: k is the number of racers for a normal drift, whose
    # truncated density is positive at 0, and the sum of their shapes for a
    # gamma drift. Lognormal and Frechet drifts decay faster than any power.
    # The mean is finite only for k > 1, decided from k because a numerical
    # tail test misses high drifts
    k <- switch(dist,
      normal = rep(sum(n_cat), n_draws),
      gamma = rep_len(Reduce(`+`, Map(`*`, drift, n_cat)), n_draws),
      rep(Inf, n_draws)
    )
    infinite_obs[i] <- any(k <= 1)
    if (all(k <= 1)) {
      epred[, i] <- Inf
      next
    }
    gap <- brms::get_dpar(prep, "gap", i = i)
    sp <- brms::get_dpar(prep, "sp", i = i)
    ndt <- brms::get_dpar(prep, "ndt", i = i)
    s <- brms::get_dpar(prep, "s", i = i)
    b <- gap + sp
    log_surv <- function(t) {
      t_all <- rep(t, each = n_draws)
      matrix(Reduce(`+`, lapply(which(n_cat > 0), function(j) {
        n_cat[j] * .lba_lsurv_single(t_all, drift[[j]], b, sp, s, dist)
      })), nrow = n_draws)
    }
    range <- race_time_range(log_surv)
    # beyond the range the survivor is its power t^-k, whose integral is known;
    # for k close to 1 that tail holds most of the mean
    epred[, i] <- ifelse(
      k > 1,
      rep_len(ndt, n_draws) + race_expected_time(log_surv, range[1], range[2]) +
        exp(log_surv(range[2])[, 1]) * range[2] / (k - 1),
      Inf
    )
  }
  warnif(
    any(infinite_obs),
    "posterior_epred(): on {sum(infinite_obs)} observation(s) the mean response \\
    time of at least one draw is infinite, because a single normal-drift \\
    accumulator races or the shapes of the racing gamma drifts sum to at most \\
    1. Those draws return Inf. Summarise posterior_predict() by its median or \\
    other quantiles instead. See ?lba."
  )
  epred
}

############################################################################# !
# PP_CHECK OBSERVABLES                                                    ####
############################################################################# !

#' @export
pp_observables.lba <- function(model) {
  race_pp_observables(model)
}

# One race per draw x observation, with the per-observation category counts
# of the custom version's accumulators columns
.lba_pp_simulate <- function(model, prep) {
  cat_names <- setdiff(names(model$parameters), c("gap", "sp", "ndt", "s"))
  n <- prep$ndraws * prep$nobs
  sp <- .pp_dpar_vector(prep, "sp")
  race <- .lba_race(
    drift = matrix(vapply(cat_names, .pp_dpar_vector, numeric(n), prep = prep), nrow = n),
    b = .pp_dpar_vector(prep, "gap") + sp, A = sp, s = .pp_dpar_vector(prep, "s"),
    counts = matrix(vapply(seq_along(cat_names), function(j) {
      as.vector(.pp_expand_data(prep$data[[paste0("vint", j + 1)]], prep$ndraws))
    }, numeric(n)), nrow = n),
    distribution = model$other_vars$distribution
  )
  list(
    rt = matrix(race$rt + .pp_dpar_vector(prep, "ndt"), nrow = prep$ndraws),
    response = matrix(race$response, nrow = prep$ndraws)
  )
}

# Counts vary by row, so the inner loop runs to the largest count and masks the
# rows that have fewer accumulators; a tie goes to the earlier category
.lba_race <- function(drift, b, A, s, counts, distribution) {
  min_ft <- rep(Inf, nrow(drift))
  winner <- rep(NA_integer_, nrow(drift))
  for (j in seq_len(ncol(drift))) {
    for (k in seq_len(max(counts[, j]))) {
      active <- which(counts[, j] >= k)
      ft <- (b[active] - stats::runif(length(active), 0, A[active])) /
        .rlba_drift(distribution, drift[active, j], s[active])
      faster <- ft < min_ft[active]
      min_ft[active[faster]] <- ft[faster]
      winner[active[faster]] <- j
    }
  }
  list(rt = min_ft, response = winner)
}

#' @export
pp_simulate.lba_simple <- function(model, prep) {
  .lba_pp_simulate(model, prep)
}

#' @export
pp_simulate.lba_custom <- function(model, prep) {
  .lba_pp_simulate(model, prep)
}

# The simple version races one accumulator per choice, the correct one against
# n_choices - 1 errors with a shared drift, and reports the winner as the
# response. The custom version takes its categories from `formula`, whose
# parameters exist only there, and races the accumulators the model gives each
# category (columns of the design when `accumulators` names columns)
#' @export
simulate_data.lba <- function(model, pars, design = NULL, scale = c("link", "native"), ...) {
  formula <- list(...)[["formula"]]
  custom <- model$version == "custom"
  stopif(
    custom && is.null(formula),
    "The custom version of lba() has parameters only in its formula: pass it as \\
    `formula =`. See ?simulate_data."
  )
  accumulators <- model$other_vars$accumulators
  design <- .design_or_n(
    model, design, ...,
    counts = if (is.character(accumulators)) unname(accumulators)
  )
  # check_model() gives the custom model the categories of the formula
  if (custom) {
    model <- check_model(model, formula = formula)
  }
  sim <- .simulate_pars(model, pars, design, scale)
  p <- sim$native
  n <- nrow(design)

  if (custom) {
    cats <- model$other_vars$resp_cats
    drift <- do.call(cbind, p[cats])
    counts <- if (is.null(accumulators)) {
      matrix(1L, n, length(cats))
    } else if (is.character(accumulators)) {
      as.matrix(design[unname(accumulators[cats])])
    } else {
      matrix(accumulators[cats], n, length(cats), byrow = TRUE)
    }
  } else {
    cats <- seq_len(model$other_vars$n_choices)
    drift <- do.call(cbind, p[c("driftc", rep("drifte", length(cats) - 1))])
    counts <- matrix(1L, n, length(cats))
  }
  .check_lba_args(drift, p$gap, p$sp, p$ndt, p$s, model$other_vars$distribution)
  empty <- which(rowSums(counts) == 0)
  stopif(
    length(empty) > 0,
    "Row(s) {paste(utils::head(empty, 5), collapse = ', ')} of the design give no category \\
    an accumulator, so nothing can finish the race there."
  )

  race <- .lba_race(drift, p$gap + p$sp, p$sp, p$s, counts, model$other_vars$distribution)
  .simulate_result(
    design,
    stats::setNames(list(race$rt + p$ndt, cats[race$response]),
                    c(model$resp_vars$rt, model$resp_vars$response)),
    sim
  )
}

.lba_dist_from_family <- function(family_name) {
  sub("^lba_(.+)_(simple|custom)$", "\\1", family_name)
}

log_lik_lba_simple <- function(i, prep) {
  cat_names <- setdiff(prep$family$dpars, c("mu", "gap", "sp", "ndt", "s"))
  .lba_log_lik(i, prep, cat_names = cat_names, n_cats = length(cat_names))
}

posterior_predict_lba_simple <- function(i, prep, ...) {
  cat_names <- setdiff(prep$family$dpars, c("mu", "gap", "sp", "ndt", "s"))
  .lba_posterior_predict(i, prep, cat_names = cat_names,
                         n_cats = length(cat_names), ...)
}

log_lik_lba_custom <- function(i, prep) {
  cat_names <- setdiff(
    prep$family$dpars, c("mu", "gap", "sp", "ndt", "s")
  )
  .lba_log_lik(i, prep, cat_names = cat_names, n_cats = length(cat_names))
}

posterior_predict_lba_custom <- function(i, prep, ...) {
  cat_names <- setdiff(
    prep$family$dpars, c("mu", "gap", "sp", "ndt", "s")
  )
  .lba_posterior_predict(i, prep, cat_names = cat_names,
                         n_cats = length(cat_names), ...)
}

posterior_epred_lba_simple <- function(prep, ...) {
  cat_names <- setdiff(prep$family$dpars, c("mu", "gap", "sp", "ndt", "s"))
  .lba_posterior_epred(prep, cat_names = cat_names,
                       n_cats = length(cat_names), ...)
}

posterior_epred_lba_custom <- function(prep, ...) {
  cat_names <- setdiff(
    prep$family$dpars, c("mu", "gap", "sp", "ndt", "s")
  )
  .lba_posterior_epred(prep, cat_names = cat_names,
                       n_cats = length(cat_names), ...)
}

#' @exportS3Method
revert_check_data.lba <- function(model, data) {
  data <- race_revert_check_data(model, data, "lba")
  NextMethod("revert_check_data")
}

#' @exportS3Method
response_annotations.lba <- function(model) {
  list(
    rt = "seconds",
    response = if (inherits(model, "lba_custom")) "category labels" else "1 = correct, 2 to K = errors"
  )
}

#' @exportS3Method
model_column_roles.lba <- function(model) {
  if (model$version == "custom") {
    return(c(
      rt = "response time in seconds",
      response = "label of the chosen response category, matching the formula's category names",
      accumulators = "number of accumulators per category (columns, or one number per category)"
    ))
  }
  c(
    rt = "response time in seconds",
    response = "choice, 1 = correct and 2 to `n_choices` = errors",
    n_choices = NA
  )
}
