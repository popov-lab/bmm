############################################################################# !
# MODELS                                                                 ####
############################################################################# !

.mixture2p_location <- glue(
  "Location of the von Mises distribution of memory responses (in radians). \\
  Fixed internally to 0 by default."
)

.mixture2p_concentration <- "Concentration of the von Mises distribution of memory responses"

.mixture2p_priors <- list(
  mu = list(main = "normal(0, 0.5)", effects = "normal(0, 0.25)", sd = "exponential(4)"),
  kappa = list(main = "normal(2, 1)", effects = "normal(0, 1)", sd = "exponential(1)")
)

# central 50% of the main default prior on the native scale
.mixture2p_init_ranges <- list(mu = c(-0.65, 0.65), kappa = c(3.8, 15))

# K is log-linked like a log-linked drift: an sd of 1 would let individual
# capacities vary by a factor of e around the group value, so the rate is 2.
.mixture2p_capacity_prior <- list(
  main = "normal(1, 0.5)", effects = "normal(0, 0.3)", sd = "exponential(2)"
)

.mixture2p_version_table <- list(
  simple = list(
    weight_parameter = "thetat",
    needs_set_size = FALSE,
    parameters = list(
      mu = .mixture2p_location,
      kappa = .mixture2p_concentration,
      thetat = glue(
        "Mixture weight for target responses, i.e. the probability that a \\
        response comes from memory rather than from guessing."
      )
    ),
    links = list(mu = "tan_half", kappa = "log", thetat = "logit"),
    fixed_parameters = list(mu = 0),
    priors = c(.mixture2p_priors, list(
      # two cells with logistic(0, 1) priors differ by SD pi * sqrt(2 / 3) = 2.57;
      # narrower effects priors shrink set-size effects from a reference near
      # ceiling, so 1 + set_size and 0 + set_size disagree (#466)
      thetat = list(main = "logistic(0, 1)", effects = "normal(0, 2.5)", sd = "exponential(1)")
    )),
    init_ranges = c(.mixture2p_init_ranges, list(thetat = c(0.25, 0.75)))
  ),
  slot = list(
    weight_parameter = "K",
    needs_set_size = TRUE,
    parameters = list(
      mu = .mixture2p_location,
      kappa = .mixture2p_concentration,
      K = glue(
        "Capacity: the number of items that can be held in memory. An item is \\
        either held at full precision or not held at all, so the probability \\
        of a memory response is min(1, K / set_size)."
      )
    ),
    links = list(mu = "tan_half", kappa = "log", K = "log"),
    fixed_parameters = list(mu = 0),
    priors = c(.mixture2p_priors, list(K = .mixture2p_capacity_prior)),
    init_ranges = c(.mixture2p_init_ranges, list(K = c(1.9, 3.8)))
  ),
  slot_averaging = list(
    weight_parameter = "K",
    needs_set_size = TRUE,
    parameters = list(
      mu = .mixture2p_location,
      kappa = glue(
        "Concentration of the von Mises distribution for an item held in a \\
        single slot. An item holding several slots is more precise, because \\
        averaging independent samples adds their Fisher information."
      ),
      K = glue(
        "Capacity: the number of memory slots distributed over the items in \\
        the array. An item receives floor(K / set_size) or one more slot, and \\
        an item that receives none is guessed."
      )
    ),
    links = list(mu = "tan_half", kappa = "log", K = "log"),
    fixed_parameters = list(mu = 0),
    priors = c(.mixture2p_priors, list(K = .mixture2p_capacity_prior)),
    init_ranges = c(.mixture2p_init_ranges, list(K = c(1.9, 3.8)))
  )
)

.model_mixture2p <- function(resp_error = NULL, set_size = NULL, links = NULL,
                             version = "simple", variable_precision = FALSE,
                             vp_nodes = 81L, call = NULL, ...) {
  spec <- .mixture2p_version_table[[version]]
  if (variable_precision) {
    spec <- .circmix_add_variable_precision(spec, per_slot = version == "slot_averaging")
  }

  out <- structure(
    list(
      resp_vars = nlist(resp_error),
      other_vars = nlist(set_size),
      domain = "Working memory",
      task = "Continuous reproduction",
      name = "Two-Parameter Mixture Model",
      citation = c(
        glue(
          "Zhang, W., & Luck, S. J. (2008). Discrete fixed-resolution \\
          representations in visual working memory. Nature, 453(7192), 233-235. \\
          https://doi.org/10.1038/nature06860"
        ),
        if (variable_precision) .circmix_vp_citation
      ),
      version = version,
      # paste0() rather than glue(), which would trim the indent that keeps
      # the second requirement in the same list
      requirements = paste0(
        "- The response variable should be in radians and represent the ",
        "angular error relative to the target\n",
        "  - The 'slot' and 'slot_averaging' versions additionally require a ",
        "set_size variable, which should vary for the capacity rule to be testable"
      ),
      parameters = spec$parameters,
      links = spec$links,
      fixed_parameters = spec$fixed_parameters,
      default_priors = spec$priors,
      init_ranges = spec$init_ranges,
      trial_level = TRUE,
      functions = list(density = "dmixture2p", generator = "rmixture2p"),
      deprecated_parameters = list(mu1 = "mu"),
      dpar_since = "1.5.0",
      variable_precision = variable_precision,
      vp_nodes = as.integer(vp_nodes)
    ),
    class = c("bmmodel", "circular", "mixture2p", paste0("mixture2p_", version)),
    call = call
  )
  out <- set_links(out, links)
  out
}

# user facing alias

#' @title `r .model_mixture2p()$name`
#' @details `r model_docs(.model_mixture2p(variable_precision = TRUE), components = c('domain', 'task', 'name', 'citation', 'requirements'))`
#' #### Version: `simple`
#' `r model_docs(.model_mixture2p(version = "simple"), components = c('parameters', 'fixed_parameters', 'links', 'prior'))`
#' #### Version: `slot`
#' `r model_docs(.model_mixture2p(version = "slot"), components = c('parameters', 'fixed_parameters', 'links', 'prior'))`
#' #### Version: `slot_averaging`
#' `r model_docs(.model_mixture2p(version = "slot_averaging"), components = c('parameters', 'fixed_parameters', 'links', 'prior'))`
#' #### Variable precision
#' With `variable_precision = TRUE` every version gains `tau`, and `kappa`
#' becomes the precision of the average trial. Shown for `"simple"`:
#' `r model_docs(.model_mixture2p(variable_precision = TRUE), components = c('parameters', 'links', 'prior'))`
#' @section Priors from bmm 1.4:
#' `r .circmix_prior_migration_doc()`
#' @param resp_error The name of the variable in the provided dataset containing
#'   the response error. The response Error should code the response relative to
#'   the to-be-recalled target in radians. You can transform the response error
#'   in degrees to radian using the `deg2rad` function.
#' @param set_size Name of the variable in the dataset containing the set size,
#'   or a single number if the set size is constant. Required by the `"slot"`
#'   and `"slot_averaging"` versions and ignored by `"simple"`. With a single
#'   set size the capacity rule cannot be tested: `K` is then estimated from the
#'   responses at that set size, and only below it.
#' @param version A character string specifying which version of the model to
#'   use. Options are:
#'   \itemize{
#'     \item `"simple"` (default): the standard two-parameter mixture model, in
#'       which the probability of a memory response (`thetat`) and the precision
#'       of memory (`kappa`) are free parameters.
#'     \item `"slot"`: the fixed-resolution slot model of Zhang and Luck (2008).
#'       An item is either held at full precision or not held at all, so the
#'       probability of a memory response is `min(1, K / set_size)` and `kappa`
#'       does not vary with set size. Note that `K` is not identified above
#'       `max(set_size)`, where every item is remembered whatever `K` is, and
#'       that the cap introduces a kink in the gradient at `K = set_size`.
#'     \item `"slot_averaging"`: the slots-plus-averaging model of Zhang and
#'       Luck (2008). `K` slots are distributed over the items, an item
#'       receives `floor(K / set_size)` or one more, and precision grows with
#'       the number of slots because averaging independent samples adds their
#'       Fisher information.
#'   }
#' @param variable_precision Logical; if `TRUE`, the precision of memory varies
#'   from trial to trial rather than being constant (van den Berg et al., 2012;
#'   Fougnie et al., 2012). This adds the parameter `tau`, and the likelihood
#'   integrates the Fisher information `J` of a memory representation over
#'   `gamma(mean = J(kappa), scale = tau)`. `kappa` then describes the average
#'   trial: it is the concentration whose Fisher information `J(kappa)` is the
#'   mean of `J`, and `tau -> 0` recovers the constant-precision model.
#'   Under `version = "slot_averaging"`, the precision of an item held in `j`
#'   slots is the sum of `j` independent slot draws,
#'   `gamma(shape = j * J(kappa) / tau, scale = tau)`, so its variance grows
#'   with `j`. The integral is evaluated by quadrature, which costs about ten times as
#'   much per gradient at the default `vp_nodes`; expect a larger factor in wall
#'   time, since the posterior geometry also needs more leapfrog steps. `tau` is
#'   the parameter that needs the most data, and is often only weakly identified
#'   in small designs.
#'
#'   bmm 1.5.0 has no simulation-based calibration or parameter-recovery study
#'   of the variable-precision versions of `mixture2p()`, `mixture3p()` and
#'   `imm()`: at the quadrature's cost, such a study does not fit this release.
#'   What has been checked: the accuracy of the quadrature against a
#'   high-resolution reference (see `vp_nodes`) and, on the data of van den
#'   Berg, Awh and Ma (2014), the variable-precision versions of `mixture3p()`.
#'   Their log likelihood agreed with an independent implementation of the
#'   model to within 4e-4, and maximum-likelihood fits at the default 81 nodes
#'   agreed with fits at up to 601 nodes to within 1e-4.
#' @param vp_nodes Number of quadrature nodes used when
#'   `variable_precision = TRUE`; must be an odd number of at least 41. With the
#'   default of 81, the log likelihood of an observation holds to about 1e-7
#'   for `kappa` up to 200 and to 4e-7 at `kappa = 1000`, at every implied
#'   gamma shape `J(kappa) / tau`, small or large; 41 nodes hold it to about
#'   1e-3 (2.5e-3 at `kappa = 1000`), and 121 nodes add nothing a fit would
#'   notice. At 41 nodes the log likelihood also steps by up to about 1e-3 per
#'   observation (2.5e-3 at `kappa = 1000`) where the implied shape crosses 2,
#'   so fit with 81 nodes or more.
#' @param links A named list of link functions for the model parameters, e.g.
#'   `list(kappa = "softplus")`. Defaults are `"log"` for `kappa`, `K` and
#'   `tau`, and `"logit"` for `thetat`.
#' @param ... used internally for testing, ignore it
#' @return An object of class `bmmodel`
#' @keywords bmmodel
#' @references Zhang, W., & Luck, S. J. (2008). Discrete fixed-resolution
#'   representations in visual working memory. Nature, 453(7192), 233-235.
#'
#'   van den Berg, R., Shin, H., Chou, W.-C., George, R., & Ma, W. J. (2012).
#'   Variability in encoding precision accounts for visual short-term memory
#'   limitations. PNAS, 109(22), 8780-8785.
#'
#'   Fougnie, D., Suchow, J. W., & Alvarez, G. A. (2012). Variability in the
#'   quality of visual working memory. Nature Communications, 3(1), 1229.
#'
#'   van den Berg, R., Awh, E., & Ma, W. J. (2014). Factorial comparison of
#'   working memory models. Psychological Review, 121(1), 124-149.
#' @examplesIf identical(Sys.getenv("BMM_EXAMPLES"), "true")
#' # generate artificial data
#' dat <- data.frame(y = rmixture2p(n = 2000))
#'
#' # define formula
#' ff <- bmmformula(kappa ~ 1, thetat ~ 1)
#'
#' model <- mixture2p(resp_error = "y")
#'
#' # fit the model
#' fit <- bmm(
#'   formula = ff,
#'   data = dat,
#'   model = model,
#'   cores = 4,
#'   iter = 500,
#'   backend = "cmdstanr"
#' )
#' @export
mixture2p <- function(resp_error, set_size = NULL,
                      version = c("simple", "slot", "slot_averaging"),
                      variable_precision = FALSE, vp_nodes = 81L, links = NULL,
                      ...) {
  call <- match.call()
  .check_constructor_dots(list(...))
  stop_missing_args()
  version <- match.arg(version)

  stopif(
    .mixture2p_version_table[[version]]$needs_set_size && is.null(set_size),
    "The '{version}' version of mixture2p predicts the probability of a memory \\
    response from the set size, so the set_size argument is required."
  )
  .circmix_check_variable_precision(variable_precision, vp_nodes)

  .model_mixture2p(
    resp_error = resp_error, set_size = set_size, version = version,
    variable_precision = variable_precision, vp_nodes = vp_nodes,
    links = links, call = call, ...
  )
}

############################################################################# !
# CHECK_DATA METHODS                                                     ####
############################################################################# !

#' @export
check_data.mixture2p <- function(model, data, formula) {
  # newdata for a prediction may hold one set size; the warning below is about
  # the data K is estimated from, which a refit from the fit's frame still is
  for_prediction <- isTRUE(attr(data, "prediction_newdata"))
  # a model saved by bmm 1.4 has no version, and its single version needs no set
  # size; prior_info() checks the data of such fits again
  if (!isTRUE(.mixture2p_version_table[[model$version]]$needs_set_size)) {
    return(NextMethod("check_data"))
  }

  ss <- check_var_set_size(model$other_vars$set_size, data)
  warnif(
    !for_prediction && length(unique(ss$ss_numeric)) == 1,
    "The set size does not vary, so the data cannot test the capacity rule of \\
    the '{model$version}' version. K is estimated from the responses at set \\
    size {ss$max_set_size}, and reflects only its prior where it reaches \\
    {ss$max_set_size}."
  )
  data$ss_numeric <- ss$ss_numeric
  attr(data, "max_set_size") <- ss$max_set_size

  NextMethod("check_data")
}

#' @exportS3Method
built_data_columns.mixture2p <- function(model) {
  c(
    if (isTRUE(.mixture2p_version_table[[model$version]]$needs_set_size)) "ss_numeric",
    NextMethod("built_data_columns")
  )
}

############################################################################# !
# CONFIGURE_MODEL METHODS                                                ####
############################################################################# !

#' @export
bmf2bf.mixture2p <- function(model, formula) {
  if (!.mixture2p_version_table[[model$version]]$needs_set_size) {
    return(NULL)
  }
  brms::bf(.circmix_aterm(model$resp_vars$resp_error, vint = "ss_numeric"))
}

#' @export
configure_model.mixture2p <- function(model, data, formula) {
  spec <- .mixture2p_version_table[[model$version]]

  formula <- bmf2bf(model, formula)
  formula$family <- .circmix_custom_family(
    model,
    family = paste0("mixture2p_", model$version),
    weight_parameters = spec$weight_parameter,
    vint = spec$needs_set_size,
    log_lik = .mixture2p_log_lik(model$version),
    posterior_predict = .mixture2p_posterior_predict(model$version),
    posterior_epred = .mixture2p_posterior_epred(model$version)
  )

  nlist(
    formula, data,
    stanvars = .circmix_model_stanvars(
      model, formula$family, "mixture2p_functions.stan",
      vint = if (spec$needs_set_size) "ss" else NULL
    )
  )
}

############################################################################# !
# POSTPROCESS METHODS                                                    ####
############################################################################# !

.mixture2p_log_lik <- function(version) {
  switch(version,
    simple = log_lik_mixture2p_simple,
    slot = log_lik_mixture2p_slot,
    slot_averaging = log_lik_mixture2p_slot_averaging
  )
}

.mixture2p_posterior_predict <- function(version) {
  switch(version,
    simple = posterior_predict_mixture2p_simple,
    slot = posterior_predict_mixture2p_slot,
    slot_averaging = posterior_predict_mixture2p_slot_averaging
  )
}

.mixture2p_posterior_epred <- function(version) {
  switch(version,
    simple = posterior_epred_mixture2p_simple,
    slot = posterior_epred_mixture2p_slot,
    slot_averaging = posterior_epred_mixture2p_slot_averaging
  )
}

posterior_epred_mixture2p_simple <- posterior_epred_undefined("mixture2p")
posterior_epred_mixture2p_slot <- posterior_epred_undefined("mixture2p")
posterior_epred_mixture2p_slot_averaging <- posterior_epred_undefined("mixture2p")

log_lik_mixture2p_simple <- function(i, prep) {
  .dmixture2p_simple(
    prep$data$Y[i],
    mu = brms::get_dpar(prep, "mu", i = i),
    kappa = brms::get_dpar(prep, "kappa", i = i),
    p_mem = brms::get_dpar(prep, "thetat", i = i),
    tau = .circmix_prep_tau(prep, i),
    nodes = .circmix_prep_nodes(prep)
  )
}

log_lik_mixture2p_slot <- function(i, prep) {
  .dmixture2p_slot(
    prep$data$Y[i],
    mu = brms::get_dpar(prep, "mu", i = i),
    kappa = brms::get_dpar(prep, "kappa", i = i),
    K = brms::get_dpar(prep, "K", i = i),
    set_size = prep$data$vint1[i],
    tau = .circmix_prep_tau(prep, i),
    nodes = .circmix_prep_nodes(prep)
  )
}

log_lik_mixture2p_slot_averaging <- function(i, prep) {
  .dmixture2p_slot_averaging(
    prep$data$Y[i],
    mu = brms::get_dpar(prep, "mu", i = i),
    kappa = brms::get_dpar(prep, "kappa", i = i),
    K = brms::get_dpar(prep, "K", i = i),
    set_size = prep$data$vint1[i],
    tau = .circmix_prep_tau(prep, i),
    nodes = .circmix_prep_nodes(prep)
  )
}

posterior_predict_mixture2p_simple <- function(i, prep, ...) {
  .rmixture2p_simple(
    mu = brms::get_dpar(prep, "mu", i = i),
    kappa = brms::get_dpar(prep, "kappa", i = i),
    p_mem = brms::get_dpar(prep, "thetat", i = i),
    tau = .circmix_prep_tau(prep, i)
  )
}

posterior_predict_mixture2p_slot <- function(i, prep, ...) {
  K <- brms::get_dpar(prep, "K", i = i)
  .rmixture2p_simple(
    mu = brms::get_dpar(prep, "mu", i = i),
    kappa = brms::get_dpar(prep, "kappa", i = i),
    p_mem = pmin(1, K / prep$data$vint1[i]),
    tau = .circmix_prep_tau(prep, i)
  )
}

posterior_predict_mixture2p_slot_averaging <- function(i, prep, ...) {
  .rmixture2p_slot_averaging(
    mu = brms::get_dpar(prep, "mu", i = i),
    kappa = brms::get_dpar(prep, "kappa", i = i),
    K = brms::get_dpar(prep, "K", i = i),
    set_size = prep$data$vint1[i],
    tau = .circmix_prep_tau(prep, i)
  )
}

############################################################################# !
# SIMULATE_DATA S3 METHODS                                               ####
############################################################################# !

#' @export
simulate_data.mixture2p <- function(model, pars, design = NULL, scale = c("link", "native"), ...) {
  .circmix_refuse_1_4_model(model)
  needs_set_size <- .mixture2p_version_table[[model$version]]$needs_set_size
  design <- .design_or_n(model, design, if (needs_set_size) .set_size_column(model), ...)
  sim <- .simulate_pars(model, pars, design, scale)
  p <- sim$native
  args <- list(n = nrow(design), mu = p$mu, kappa = p$kappa, tau = p$tau %||% 0,
               version = model$version)
  args <- if (needs_set_size) {
    c(args, list(K = p$K, set_size = check_var_set_size(model$other_vars$set_size, design)$ss_numeric))
  } else {
    c(args, list(p_mem = p$thetat))
  }
  y <- do.call(rmixture2p, args)
  .simulate_result(design, stats::setNames(list(y), model$resp_vars$resp_error), sim)
}
