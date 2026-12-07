############################################################################# !
# MODELS                                                                 ####
############################################################################# !

.imm_parameters <- list(
  mu = glue(
    "Location of the von Mises distribution of memory responses (in radians). \\
    Fixed internally to 0 by default."
  ),
  kappa = "Concentration of the von Mises distribution of memory responses",
  a = "General activation of memory items",
  c = "Context activation",
  s = "Spatial similarity gradient",
  b = glue(
    "Background activation, the reference against which the activations of \\
    the target and the non-targets are weighed. Fixed internally to 0 on its \\
    log scale, i.e. to an activation of 1; freeing it leaves the remaining \\
    activations unidentified, since only their ratio to the background enters \\
    the likelihood."
  )
)

.imm_priors <- list(
  mu = list(main = "normal(0, 0.5)", effects = "normal(0, 0.25)", sd = "exponential(4)"),
  kappa = list(main = "normal(2, 1)", effects = "normal(0, 1)", sd = "exponential(1)"),
  a = list(main = "normal(0, 1)", effects = "normal(0, 1)", sd = "exponential(1)"),
  c = list(main = "normal(0, 1)", effects = "normal(0, 1)", sd = "exponential(1)"),
  s = list(main = "normal(0, 1)", effects = "normal(0, 1)", sd = "exponential(1)"),
  b = list(main = "normal(0, 1)", effects = "normal(0, 1)", sd = "exponential(1)")
)

.imm_links <- list(
  mu = "tan_half", kappa = "log", a = "log", c = "log", s = "log", b = "log"
)

# central 50% of the main default prior on the native scale
.imm_init_ranges <- list(
  mu = c(-0.65, 0.65), kappa = c(3.8, 15), a = c(0.51, 2), c = c(0.51, 2),
  s = c(0.51, 2), b = c(0.51, 2)
)

.imm_version_spec <- function(version) {
  kept <- switch(version,
    full = c("mu", "kappa", "a", "c", "s", "b"),
    bsc = c("mu", "kappa", "c", "s", "b"),
    abc = c("mu", "kappa", "a", "c", "b")
  )
  list(
    weight_parameters = switch(version,
      full = c("c", "a", "s", "b"),
      bsc = c("c", "s", "b"),
      abc = c("c", "a", "b")
    ),
    needs_distances = version %in% c("full", "bsc"),
    parameters = .imm_parameters[kept],
    links = .imm_links[kept],
    priors = .imm_priors[kept],
    init_ranges = .imm_init_ranges[kept]
  )
}

.model_imm <- function(resp_error = NULL, nt_features = NULL, nt_distances = NULL,
                       set_size = NULL, regex = FALSE, version = "full", links = NULL,
                       variable_precision = FALSE, vp_nodes = 81L,
                       call = NULL, ...) {
  spec <- .imm_version_spec(version)
  if (variable_precision) {
    spec <- .circmix_add_variable_precision(spec)
  }

  out <- structure(
    list(
      resp_vars = nlist(resp_error),
      other_vars = nlist(nt_features, nt_distances, set_size),
      domain = "Working memory",
      task = "Continuous reproduction",
      name = "Interference Measurement Model",
      citation = c(
        glue(
          "Oberauer, K., & Lin, H.-Y. (2017). An interference model \\
          of visual working memory. Psychological Review, 124(1), 21-59. \\
          https://doi.org/10.1037/rev0000044"
        ),
        if (variable_precision) .circmix_vp_citation
      ),
      version = version,
      # paste0() rather than glue(), which would trim the indent that keeps
      # the requirements in one list
      requirements = paste0(
        "- The response variable should be in radians and represent the ",
        "angular error relative to the target\n",
        "  - The non-target features should be in radians and be centered ",
        "relative to the target"
      ),
      parameters = spec$parameters,
      links = spec$links,
      fixed_parameters = list(mu = 0, b = 0),
      default_priors = spec$priors,
      init_ranges = spec$init_ranges,
      trial_level = TRUE,
      functions = list(density = "dimm", generator = "rimm"),
      deprecated_parameters = list(mu1 = "mu"),
      dpar_since = "1.5.0",
      variable_precision = variable_precision,
      vp_nodes = as.integer(vp_nodes)
    ),
    # attributes
    regex = regex,
    regex_vars = if (version == "abc") "nt_features" else c("nt_features", "nt_distances"),
    class = c("bmmodel", "circular", "non_targets", "imm", paste0("imm_", version)),
    call = call
  )

  out <- set_links(out, links)
  out
}

# b is fixed to 0 on its log link, the background of 1 that the other
# activations are weighed against; on another link that fixed value would be
# another background, so its link stays
#' @exportS3Method
settable_links.imm <- function(model) {
  setdiff(names(model$links), "b")
}

# user facing alias

#' @title `r .model_imm()$name`
#' @description Three versions of the `r .model_imm()$name` - the full, bsc, and abc.
#' `IMMfull()`, `IMMbsc()`, and `IMMabc()` are deprecated and will be removed in the future.
#' Please use `imm(version = 'full')`, `imm(version = 'bsc')`, or `imm(version = 'abc')` instead.
#'
#' @name imm
#' @details `r model_docs(.model_imm(), components =c('domain', 'task', 'name', 'citation'))`
#' #### Version: `full`
#' `r model_docs(.model_imm(version = "full"), components = c('requirements', 'parameters', 'fixed_parameters', 'links', 'prior'))`
#' #### Version: `bsc`
#' `r model_docs(.model_imm(version = "bsc"), components = c('requirements', 'parameters', 'fixed_parameters', 'links', 'prior'))`
#' #### Version: `abc`
#' `r model_docs(.model_imm(version = "abc"), components =c('requirements', 'parameters', 'fixed_parameters', 'links', 'prior'))`
#'
#' @section Priors from bmm 1.4:
#' `r .circmix_prior_migration_doc()`
#' @param resp_error The name of the variable in the provided dataset containing
#'   the response error. The response Error should code the response relative to
#'   the to-be-recalled target in radians. You can transform the response error
#'   in degrees to radian using the `deg2rad` function.
#' @param nt_features A character vector with the names of the non-target
#'   variables. The non_target variables should be in radians and be centered
#'   relative to the target. Alternatively, if regex=TRUE, a regular
#'   expression can be used to match the non-target feature columns in the
#'   dataset. A trial's first `set_size - 1` columns hold its non-targets and
#'   must not be `NA`; the columns past them may be `NA`.
#' @param nt_distances A vector of names of the columns containing the distances
#'   of non-target items to the target item. Alternatively, if regex=TRUE, a regular
#'   expression can be used to match the non-target distances columns in the
#'   dataset. Only necessary for the `bsc` and `full` versions. As for
#'   `nt_features`, a trial's first `set_size - 1` columns must not be `NA`.
#' @param set_size Name of the column containing the set size variable (if
#'   set_size varies) or a numeric value for the set_size, if the set_size is
#'   fixed.
#' @param regex Logical. If TRUE, the `nt_features` and `nt_distances` arguments
#'   are interpreted as a regular expression to match the non-target feature
#'   columns in the dataset.
#' @param version Character. The version of the IMM model to use. Can be one of
#'  `full`, `bsc`, or `abc`. The default is `full`.
#' @param variable_precision Logical; if `TRUE`, the precision of memory varies
#'   from trial to trial (van den Berg et al., 2012). This adds the parameter
#'   `tau`, and `kappa` then describes the average trial: it is the
#'   concentration whose Fisher information `J(kappa)` is the mean of `J`; see
#'   [mixture2p()] for the parameterisation. The capacity models of Zhang and
#'   Luck (2008) do not apply to the IMM, which has no discrete slots -- its
#'   bottleneck is the ratio of context to general activation -- so variable
#'   precision is the only extension offered here. bmm 1.5.0 has no
#'   simulation-based calibration or parameter-recovery study of this version;
#'   see [mixture2p()] for what has been checked instead.
#' @param vp_nodes Number of quadrature nodes used when
#'   `variable_precision = TRUE`; must be an odd number of at least 41, default
#'   81. See [mixture2p()] for the accuracy this gives.
#' @param links A named list of link functions for the model parameters.
#' @param ... used internally for testing, ignore it
#' @return An object of class `bmmodel`
#' @keywords bmmodel
#' @references Oberauer, K., & Lin, H.-Y. (2017). An interference model of
#'   visual working memory. Psychological Review, 124(1), 21-59.
#'
#'   van den Berg, R., Shin, H., Chou, W.-C., George, R., & Ma, W. J. (2012).
#'   Variability in encoding precision accounts for visual short-term memory
#'   limitations. PNAS, 109(22), 8780-8785.
#'
#'   Zhang, W., & Luck, S. J. (2008). Discrete fixed-resolution representations
#'   in visual working memory. Nature, 453(7192), 233-235.
#' @examplesIf identical(Sys.getenv("BMM_EXAMPLES"), "true")
#' # load data
#' data <- oberauer_lin_2017
#'
#' # define formula
#' ff <- bmmformula(
#'   kappa ~ 0 + set_size,
#'   c ~ 0 + set_size,
#'   a ~ 0 + set_size,
#'   s ~ 0 + set_size
#' )
#'
#' # specify the full IMM model with explicit column names for non-target features and distances
#' # by default this fits the full version of the model
#' model1 <- imm(
#'   resp_error = "dev_rad",
#'   nt_features = paste0("col_nt", 1:7),
#'   nt_distances = paste0("dist_nt", 1:7),
#'   set_size = "set_size"
#' )
#'
#' # fit the model
#' fit <- bmm(
#'   formula = ff,
#'   data = data,
#'   model = model1,
#'   cores = 4,
#'   backend = "cmdstanr"
#' )
#'
#' # alternatively specify the IMM model with a regular expression to match non-target features
#' # this is equivalent to the previous call, but more concise
#' model2 <- imm(
#'   resp_error = "dev_rad",
#'   nt_features = "col_nt",
#'   nt_distances = "dist_nt",
#'   set_size = "set_size",
#'   regex = TRUE
#' )
#'
#' # fit the model
#' fit <- bmm(
#'   formula = ff,
#'   data = data,
#'   model = model2,
#'   cores = 4,
#'   backend = "cmdstanr"
#' )
#'
#' # you can also specify the `bsc` or `abc` versions of the model to fit a reduced version
#' model3 <- imm(
#'   resp_error = "dev_rad",
#'   nt_features = "col_nt",
#'   set_size = "set_size",
#'   regex = TRUE,
#'   version = "abc"
#' )
#' fit <- bmm(
#'   formula = ff,
#'   data = data,
#'   model = model3,
#'   cores = 4,
#'   backend = "cmdstanr"
#' )
#' @export
imm <- function(resp_error, nt_features, nt_distances, set_size, regex = FALSE,
                version = c("full", "bsc", "abc"), variable_precision = FALSE, vp_nodes = 81L,
                links = NULL, ...) {
  call <- match.call()
  .check_constructor_dots(list(...), deprecated = "setsize")
  version <- match.arg(version)
  dots <- list(...)
  if ("setsize" %in% names(dots)) {
    set_size <- dots$setsize
    warning2("The argument 'setsize' is deprecated. Please use 'set_size' instead.")
  }
  if (version == "abc") nt_distances <- NULL
  stop_missing_args()
  .circmix_check_variable_precision(variable_precision, vp_nodes)

  .model_imm(
    resp_error = resp_error, nt_features = nt_features,
    nt_distances = nt_distances, set_size = set_size, regex = regex,
    version = version, variable_precision = variable_precision,
    vp_nodes = vp_nodes, links = links, call = call, ...
  )
}

############################################################################# !
# CHECK_DATA S3 methods                                                  ####
############################################################################# !
# A check_data.* function should be defined for each class of the model.
# If a model shares methods with other models, the shared methods should be
# defined in data-helpers.R. Put here only the methods that are specific to
# the model. See ?check_data for details

#' @export
check_data.imm_bsc <- function(model, data, formula) {
  data <- .check_data_imm_dist(model, data, formula)
  NextMethod("check_data")
}

#' @export
check_data.imm_full <- function(model, data, formula) {
  data <- .check_data_imm_dist(model, data, formula)
  NextMethod("check_data")
}

.check_data_imm_dist <- function(model, data, formula) {
  nt_distances <- model$other_vars$nt_distances
  max_set_size <- attr(data, "max_set_size")

  stopif(
    !isTRUE(all.equal(length(nt_distances), max_set_size - 1)),
    "The number of columns for non-target distances in the argument \\
    'nt_distances' should equal max(set_size)-1})"
  )

  .check_nt_na(data, nt_distances, data$ss_numeric, "data")
  # what is left is the padding past a trial's set size, which the likelihood
  # never reads; 999 would also give it no weight through the distance formula
  data[, nt_distances][is.na(data[, nt_distances])] <- 999

  stopif(
    any(data[, nt_distances] < 0),
    "All non-target distances to the target need to be postive."
  )

  data
}

############################################################################# !
# CHECK_FORMULA METHODS                                                  ####
############################################################################# !

#' @export
check_formula.imm <- function(model, data, formula) {
  .imm_warn_set_size_one(model, data, formula)
  NextMethod("check_formula")
}

# A trial with one item has no non-target, so s is absent from its likelihood
# and a enters only through the target's activation c + a. The previous mixture
# implementation hid this by pinning the set-size-1 levels of a and s to a
# constant, which it had to do anyway to switch off the sentinel weight.
.imm_warn_set_size_one <- function(model, data, formula) {
  if (!isTRUE(any(data[["ss_numeric"]] == 1))) {
    return(invisible())
  }
  pars <- names(model$parameters)
  if ("s" %in% pars) {
    .warn_set_size_one(
      .set_size_one_undetermined("s", formula, data), "s",
      reason = "say nothing about 's'"
    )
  }
  if ("a" %in% pars) {
    .warn_set_size_one(
      .set_size_one_undetermined(c("a", "c"), formula, data, summed = TRUE), c("a", "c"),
      reason = "inform 'a' and 'c' only through their sum"
    )
  }
}

############################################################################# !
# CONFIGURE_MODEL METHODS                                                ####
############################################################################# !
# Each model should have a corresponding configure_model.* function. See
# ?configure_model for more information.

#' @export
bmf2bf.imm <- function(model, formula) {
  spec <- .imm_version_spec(model$version)
  covariates <- model$other_vars$nt_features
  if (spec$needs_distances) {
    covariates <- c(covariates, model$other_vars$nt_distances)
  }
  brms::bf(.circmix_aterm(
    model$resp_vars$resp_error,
    vint = "ss_numeric", vreal = covariates
  ))
}

#' @export
configure_model.imm <- function(model, data, formula) {
  spec <- .imm_version_spec(model$version)
  n_nt <- attr(data, "max_set_size") - 1
  groups <- if (spec$needs_distances) list(nt = n_nt, dist = n_nt) else list(nt = n_nt)

  formula <- bmf2bf(model, formula)
  formula$family <- .circmix_custom_family(
    model,
    family = paste0("imm_", model$version),
    weight_parameters = spec$weight_parameters,
    vint = TRUE, n_vreal = sum(unlist(groups)),
    log_lik = .imm_log_lik(model$version),
    posterior_predict = .imm_posterior_predict(model$version),
    posterior_epred = .imm_posterior_epred(model$version)
  )

  nlist(
    formula, data,
    stanvars = .circmix_model_stanvars(model, formula$family, "imm_functions.stan",
      vint = "ss", vreal = groups
    )
  )
}

############################################################################# !
# POSTPROCESS METHODS                                                    ####
############################################################################# !

.imm_log_lik <- function(version) {
  switch(version,
    full = log_lik_imm_full, bsc = log_lik_imm_bsc, abc = log_lik_imm_abc
  )
}

.imm_posterior_predict <- function(version) {
  switch(version,
    full = posterior_predict_imm_full, bsc = posterior_predict_imm_bsc,
    abc = posterior_predict_imm_abc
  )
}

.imm_posterior_epred <- function(version) {
  switch(version,
    full = posterior_epred_imm_full, bsc = posterior_epred_imm_bsc,
    abc = posterior_epred_imm_abc
  )
}

# add_posterior_epred() looks these up by family name for fits saved without
# them
posterior_epred_imm_full <- posterior_epred_undefined("imm")
posterior_epred_imm_bsc <- posterior_epred_undefined("imm")
posterior_epred_imm_abc <- posterior_epred_undefined("imm")

# the non-target features come first in the vreal block, the distances after
.imm_covariates <- function(prep, i, with_distances) {
  covariates <- .circmix_prep_nt(prep, i)
  if (!with_distances) {
    return(list(nt = covariates, dist = NULL))
  }
  half <- length(covariates) / 2
  list(nt = covariates[seq_len(half)], dist = covariates[half + seq_len(half)])
}

# the density takes the response and the node count on top of what the
# sampler needs
.imm_args <- function(i, prep, version, density = TRUE) {
  covariates <- .imm_covariates(prep, i, version %in% c("full", "bsc"))
  c(
    if (density) list(x = prep$data$Y[i]),
    list(
      mu = brms::get_dpar(prep, "mu", i = i),
      kappa = brms::get_dpar(prep, "kappa", i = i),
      c = brms::get_dpar(prep, "c", i = i),
      a = if (version != "bsc") brms::get_dpar(prep, "a", i = i),
      s = if (version != "abc") brms::get_dpar(prep, "s", i = i),
      b = brms::get_dpar(prep, "b", i = i),
      set_size = prep$data$vint1[i], nt = covariates$nt, dist = covariates$dist,
      tau = .circmix_prep_tau(prep, i), version = version
    ),
    if (density) list(nodes = .circmix_prep_nodes(prep))
  )
}

log_lik_imm_full <- function(i, prep) {
  brms::do_call(.dimm_version, .imm_args(i, prep, "full"))
}

log_lik_imm_bsc <- function(i, prep) {
  brms::do_call(.dimm_version, .imm_args(i, prep, "bsc"))
}

log_lik_imm_abc <- function(i, prep) {
  brms::do_call(.dimm_version, .imm_args(i, prep, "abc"))
}

posterior_predict_imm_full <- function(i, prep, ...) {
  brms::do_call(.rimm_version, .imm_args(i, prep, "full", density = FALSE))
}

posterior_predict_imm_bsc <- function(i, prep, ...) {
  brms::do_call(.rimm_version, .imm_args(i, prep, "bsc", density = FALSE))
}

posterior_predict_imm_abc <- function(i, prep, ...) {
  brms::do_call(.rimm_version, .imm_args(i, prep, "abc", density = FALSE))
}

# ---- deprecated calls for specific versions ----

#' @rdname imm
#' @keywords deprecated
#' @export
IMMfull <- function(resp_error, nt_features, nt_distances, set_size, regex = FALSE, ...) {
  call <- match.call()
  .check_constructor_dots(list(...), known = c("links", "variable_precision", "vp_nodes"), deprecated = "setsize")
  dots <- list(...)
  warning2("The function `IMMfull()` is deprecated. Please use `imm(version = 'full')` instead.")
  if ("setsize" %in% names(dots)) {
    set_size <- dots$setsize
    warning2("The argument 'setsize' is deprecated. Please use 'set_size' instead.")
  }
  stop_missing_args()
  .model_imm(
    resp_error = resp_error, nt_features = nt_features,
    nt_distances = nt_distances, set_size = set_size, regex = regex,
    version = "full", call = call, ...
  )
}

#' @rdname imm
#' @keywords deprecated
#' @export
IMMbsc <- function(resp_error, nt_features, nt_distances, set_size, regex = FALSE, ...) {
  call <- match.call()
  .check_constructor_dots(list(...), known = c("links", "variable_precision", "vp_nodes"), deprecated = "setsize")
  dots <- list(...)
  warning2("The function `IMMbsc()` is deprecated. Please use `imm(version = 'bsc')` instead.")
  if ("setsize" %in% names(dots)) {
    set_size <- dots$setsize
    warning2("The argument 'setsize' is deprecated. Please use 'set_size' instead.")
  }
  stop_missing_args()
  .model_imm(
    resp_error = resp_error, nt_features = nt_features,
    nt_distances = nt_distances, set_size = set_size, regex = regex,
    version = "bsc", call = call, ...
  )
}

#' @rdname imm
#' @keywords deprecated
#' @export
IMMabc <- function(resp_error, nt_features, set_size, regex = FALSE, ...) {
  call <- match.call()
  .check_constructor_dots(list(...), known = c("nt_distances", "links", "variable_precision", "vp_nodes"),
                          deprecated = "setsize")
  dots <- list(...)
  warning2("The function `IMMabc()` is deprecated. Please use `imm(version = 'abc')` instead.")
  if ("setsize" %in% names(dots)) {
    set_size <- dots$setsize
    warning2("The argument 'setsize' is deprecated. Please use 'set_size' instead.")
  }
  stop_missing_args()
  .model_imm(
    resp_error = resp_error, nt_features = nt_features, set_size = set_size,
    regex = regex, version = "abc", call = call, ...
  )
}

############################################################################# !
# SIMULATE_DATA S3 METHODS                                               ####
############################################################################# !

# The trial-wise generator of posterior_predict() takes one display per call
# and each row's own values, so rows are drawn in groups of identical set size,
# non-target locations and distances. The fixed background b comes from the
# model as in the fit; a version without a or s gets NULL for it, as there,
# and .rimm_version() fills in a value that version's weights never read.
#' @export
simulate_data.imm <- function(model, pars, design = NULL, scale = c("link", "native"), ...) {
  .circmix_refuse_1_4_model(model)
  vars <- model$other_vars
  design <- .design_or_n(model, design, .set_size_column(model),
                         ragged = c(vars$nt_features, vars$nt_distances))
  sim <- .simulate_pars(model, pars, design, scale)
  p <- sim$native
  tau <- p$tau %||% rep(0, nrow(design))
  set_size <- check_var_set_size(vars$set_size, design)$ss_numeric
  .check_nt_na(design, vars$nt_features, set_size, "design")
  .check_nt_na(design, vars$nt_distances, set_size, "design")
  nt <- unname(as.matrix(design[vars$nt_features]))
  dist <- if (length(vars$nt_distances)) unname(as.matrix(design[vars$nt_distances]))
  y <- numeric(nrow(design))
  for (idx in .row_groups(as.data.frame(cbind(set_size, nt, dist)))) {
    y[idx] <- .rimm_version(
      p$mu[idx], p$kappa[idx], p$c[idx], p$a[idx], p$s[idx], p$b[idx],
      set_size[idx[1]], nt[idx[1], ], dist[idx[1], ], tau[idx], model$version
    )
  }
  .simulate_result(design, stats::setNames(list(y), model$resp_vars$resp_error), sim)
}
