#' @title Get Default priors for Measurement Models specified in BMM
#' @description Obtain the default priors for a Bayesian multilevel measurement
#'   model, as well as information for which parameters priors can be specified.
#'   Given the `model`, the `data` and the `formula` for the model, this
#'   function will return the default priors that would be used to estimate the
#'   model. Additionally, it will return all model parameters that have no prior
#'   specified (flat priors). This can help to get an idea about which priors
#'   need to be specified and also know which priors were used if no
#'   user-specified priors were passed to the [bmm()] function.
#'
#'   The default priors in `bmm` tend to be more informative than the default
#'   priors in `brms`, as we use domain knowledge to specify the priors.
#'
#'   Each model parameter carries three default priors, listed in the
#'   documentation of the model: `main` for the intercept (or for all levels of
#'   a factor when the intercept is suppressed), `effects` for the remaining
#'   regression coefficients, and `sd` for the standard deviations of its random
#'   effects. When a formula without an intercept has several terms, the
#'   coefficients of its first term take `main` and all others `effects` (R
#'   puts single predictors before interactions), so write the term that
#'   holds the cells first, as in `kappa ~ 0 + group:cond + group:cond:session`.
#'   Where such a formula uses brms's `Intercept`, the placement can differ:
#'   check the output of `default_prior()`.
#'   The `sd` prior is applied as a blanket prior to every random-effects
#'   standard deviation of that parameter (all grouping factors, intercepts and
#'   slopes alike) and replaces the `student_t(3, 0, 2.5)` default of `brms`. To
#'   override it, address the parameter with `dpar` or `nlpar` in
#'   [brms::set_prior()], e.g. `set_prior("exponential(2)", class = "sd",
#'   dpar = "kappa")`.
#'
#'   Correlations among random effects belong to a grouping factor rather than to
#'   one parameter, so they get a single default for the whole model: `lkj(2)`
#'   instead of the `lkj(1)` of `brms`, set whenever the model estimates a
#'   correlation matrix. To override it, use e.g. `set_prior("lkj(1)",
#'   class = "cor")`.
#'
#' @inheritParams bmm
#' @aliases default_prior
#' @param object A `bmmformula` object
#' @param ... Further arguments passed to [brms::default_prior()]
#'
#' @return A data.frame with columns specifying the `prior`, the `class`, the
#'   `coef` and `group` for each of the priors specified. Separate rows contain
#'   the information on the parameters (or parameter classes) for which priors
#'   can be specified.
#'
#' @seealso [bmm_models()], [brms::default_prior()]
#'
#' @keywords extract_info
#'
#' @examples
#' default_prior(bmf(c ~ 1, kappa ~ 1),
#'   data = oberauer_lin_2017,
#'   model = sdm(resp_error = "dev_rad")
#' )
#' @export
default_prior.bmmformula <- function(object, data, model, formula = object, ...) {
  withr::local_options(bmm.sort_data = FALSE)
  dots <- list(...)
  cfg <- configure_fit(object, data, model, until = "prior", frame_args = brms_frame_args(dots))
  combine_prior(call_brms_extractor(brms::default_prior, cfg, dots), cfg$prior)
}

#' @title Priors of a fitted bmm model and where they came from
#' @description Lists the priors a fitted bmm model was actually sampled
#'   with and where each one came from: a bmm default, a brms default, or a
#'   user-specified prior. Each row also gives the link function of the
#'   parameter, because the prior applies on that sampling scale. Parameters
#'   without a proper prior are flagged as flat.
#' @param fit A `bmmfit` object returned by [bmm()]
#' @param format Character. `"table"` (default) prints the report as a table;
#'   `"text"` prints sentences ready for a methods section.
#' @details All priors and constants apply on the sampling scale set by each
#'   parameter's link function: a prior for a log-link parameter describes the
#'   log of that parameter, and a constant fixes the parameter on that scale
#'   (e.g. `constant(0)` with a log link fixes the parameter to 1 on the
#'   native scale). Constants are therefore printed together with their exact
#'   native-scale value whenever the two differ.
#'
#'   The provenance of each prior is determined by re-deriving the
#'   default priors from the model, formula and data stored in the fit. A
#'   user-specified prior that is identical to the bmm default is therefore
#'   reported as a default. Coefficients that inherit their prior from a more
#'   general class are collapsed into the row of the prior they inherit from.
#'
#'   The one exception is a parameter fixed to a constant in the formula: bmm
#'   folds such a constant into the model object at fit time, overwriting the
#'   default it replaced, so the original default is no longer recoverable
#'   from the fit. Constants named in the formula are therefore always
#'   reported as `"user"`, even when the value restates the bmm default.
#'
#'   Re-derivation uses the `default_priors` stored inside the fit, so later
#'   changes to a model's default *values* do not affect the report of an
#'   older fit. It does use the currently installed code that turns those
#'   values into prior rows, so if that construction changes between versions,
#'   the reported provenance of a fit made with an earlier version may differ
#'   from what was actually applied. No check against `fit$version$bmm` is
#'   performed.
#'
#'   Flat priors are flagged because they are improper: Bayes factors via
#'   bridge sampling are undefined when any parameter has an improper prior.
#'
#'   Parameters that exist only because the family machinery requires them are
#'   omitted: a fixed parameter the model does not declare (the `mu` brms
#'   forces on the custom families of the response-time models, or, in fits
#'   saved before bmm 1.5.0, the `mu2` and `kappa2` of a two-component
#'   `brms::mixture()` family), and the mixture-weight reference component
#'   `theta2` of those fits, which brms lists with a default prior although the
#'   sampler holds it at zero. Fixed parameters the model does declare are
#'   reported, since the user can estimate them: `mu` for `sdm()` and the
#'   circular mixture models, `zr` for `ddm()`.
#' @return A `data.frame` of class `bmm_prior_info` with columns
#'   `parameter`, `link`, `class`, `coef`, `group`, `prior` and `source`.
#'   Subsetting the report with `[` returns a plain `data.frame`, as the
#'   report-specific printing depends on columns and attributes that
#'   subsetting drops.
#' @seealso [default_prior()], [parameter_info()]
#' @keywords extract_info
#' @examplesIf identical(Sys.getenv("BMM_EXAMPLES"), "true")
#' fit <- bmm(
#'   bmf(c ~ 0 + set_size, kappa ~ 1),
#'   data = oberauer_lin_2017,
#'   model = sdm(resp_error = "dev_rad")
#' )
#' prior_info(fit)
#' prior_info(fit, format = "text")
#' @export
prior_info <- function(fit, format = "table") {
  stopif(!inherits(fit, "bmmfit"), "The fit argument must be a bmmfit object returned by bmm()")
  stopif(is.null(fit$prior), "The fit object contains no prior information")
  format <- match.arg(format, c("table", "text"))
  fit <- restructure(fit)
  structure(
    prior_provenance(fit),
    class = c("bmm_prior_info", "data.frame"),
    model_name = fit$bmm$model$name,
    par_labels = unlist(fit$bmm$model$parameters),
    format = format
  )
}

# the report is documented as a data.frame, so subsetting it yields one: the
# report attributes and the link column that print.bmm_prior_info() needs
# do not survive `[`, and keeping the class would dispatch the report printer
# onto an object that no longer supports it
#' @export
"[.bmm_prior_info" <- function(x, ...) {
  as.data.frame(NextMethod())
}

#' @export
print.bmm_prior_info <- function(x, ...) {
  if (identical(attr(x, "format"), "text")) {
    cat(strwrap(prior_report_text(x), width = 80), sep = "\n")
    return(invisible(x))
  }

  model_name <- attr(x, "model_name")
  if (!is.null(model_name) && nzchar(model_name)) {
    cat(style("purple1")("Model: "), model_name, "\n\n")
  }

  print_df <- as.data.frame(x)
  print_df$prior[x$source == "flat"] <- "(flat)"
  for (i in seq_len(nrow(x))) {
    native <- constant_native_value(x$prior[i], x$link[i])
    if (!is.na(native)) {
      print_df$prior[i] <- glue("{x$prior[i]} [native: {format(signif(native, 3))}]")
    }
  }
  all_empty <- vapply(print_df, function(col) all(is.na(col) | !nzchar(col)), logical(1))
  print_df <- print_df[, !all_empty, drop = FALSE]
  for (col in names(print_df)) {
    print_df[[col]][is.na(print_df[[col]]) | !nzchar(print_df[[col]])] <- "--"
  }
  print.data.frame(print_df, right = FALSE, row.names = FALSE)

  if (any(!is.na(x$link) & x$link != "identity")) {
    scale_note <- "Priors and constants apply on the sampling scale set by each
      parameter's link function."
    cat("\n")
    cat(strwrap(gsub("\\s+", " ", scale_note), width = 80), sep = "\n")
  }
  if (any(x$source == "flat")) {
    flat_note <- "Flat priors are improper: Bayes factors via bridge sampling are
      undefined unless you specify proper priors for these coefficients."
    cat("\n")
    cat(strwrap(gsub("\\s+", " ", flat_note), width = 80), sep = "\n")
  }
  invisible(x)
}

# fit -> tidy classified prior table; the shared extraction layer for #194
prior_provenance <- function(fit) {
  # force defaults on so reconstruction is deterministic regardless of session
  # options; a fit made with bmm.default_priors = FALSE still classifies
  # correctly because its flat rows can never match a non-empty default
  withr::local_options(bmm.default_priors = TRUE)
  model <- fit$bmm$model
  # the stored frame has to be turned back into data check_data() accepts, which
  # also restores helper columns model-specific configure_prior methods inspect
  # (ss_numeric). It lacks the rows brms dropped for missing values, so a check
  # over the whole data can fail on it for a fit that sampled, and that must not
  # stop the report
  data <- tryCatch(
    suppressWarnings(suppressMessages(check_stored_data(model, fit$data, fit$bmm$user_formula))),
    error = function(e) {
      warning2(
        "The data of this fit could not be checked again, so priors that bmm \\
        sets from the data may be reported as user priors: {conditionMessage(e)}"
      )
      fit$data
    }
  )
  defaults <- suppressWarnings(suppressMessages({
    # reconstruct from the post-pipeline formula and model frame stored on the
    # fit instead of re-running the data pipeline
    frame_args <- fit_frame_args(fit)
    combine_prior(
      brms::do_call(brms::default_prior, c(list(fit$formula, data = fit$data), frame_args)),
      brms::do_call(configure_prior, c(list(model, data, fit$formula, user_prior = NULL), frame_args))
    )
  }))
  out <- classify_priors(fit$prior, defaults, links = model$links)
  # constants the user set in the formula are folded into the model object by
  # check_model, so the reconstruction reports them as defaults
  user_fixed <- names(fit$bmm$user_formula)[is_constant(fit$bmm$user_formula)]
  out$source[out$parameter %in% user_fixed & out$source == "bmm default"] <- "user"
  drop_technical_parameters(out, model)
}

# rows that exist only because the family machinery requires them, not because
# the model has such a parameter:
#   - fixed parameters the model never declares: the mu that brms forces on
#     every custom family (the response-time models), and the second-component
#     mu2/kappa2 of a brms::mixture() family. Fixed parameters the model does
#     declare (sdm's and mixture2p's mu) are real and stay.
#   - the mixture-weight reference component: brms reports a default prior for
#     the theta<k> it did not linearly predict, but the generated Stan code
#     sets it to rep_vector(0.0, N) as the softmax reference, so the prior is
#     never applied. bmm's own weight parameters (thetat, thetant) are mapped
#     onto theta1 by nlf() and are reported under their own names.
drop_technical_parameters <- function(out, model) {
  declared <- names(model$parameters)
  technical <- setdiff(names(model$fixed_parameters), declared)
  mixture_ref <- grepl("^theta[0-9]+$", out$class) & !(out$class %in% declared)
  out <- out[!(out$parameter %in% technical) & !mixture_ref, , drop = FALSE]
  row.names(out) <- NULL
  out
}

# compare the prior table of a fit against a freshly reconstructed default
# prior table to determine the provenance of each prior; bmm passes its
# defaults through brm(prior = ...), which brms stamps as "user" exactly like
# a genuine user prior, so the reconstruction is what separates those two.
# The converse is unambiguous: a row brms still marks "default" is one bmm
# never passed, so it is a brms default whatever the reconstruction says. That
# matters for fits made with bmm.default_priors = FALSE, where brms supplies
# its own default for a parameter bmm would otherwise have claimed.
classify_priors <- function(prior, defaults, links = list()) {
  key_cols <- c("class", "dpar", "nlpar", "coef", "group", "resp")
  prior <- as_prior_table(prior)
  eff <- resolve_effective_prior(prior)
  keys <- do.call(paste, prior[key_cols])
  def_keys <- do.call(paste, defaults[key_cols])
  def_eff <- resolve_effective_prior(defaults)[match(keys, def_keys)]
  def_eff[is.na(def_eff)] <- ""
  from_bmm <- keys %in% def_keys[defaults$source == "user"]
  from_brms <- (prior$source %||% rep("", nrow(prior))) == "default"

  source <- ifelse(
    !nzchar(eff), "flat",
    ifelse(eff == def_eff & from_bmm & !from_brms, "bmm default",
      ifelse(eff == def_eff | from_brms, "brms default", "user")
    )
  )

  parameter <- ifelse(
    nzchar(prior$nlpar), prior$nlpar,
    ifelse(nzchar(prior$dpar), prior$dpar,
      ifelse(prior$class %in% c("b", "Intercept"), "mu", NA)
    )
  )
  # an undeclared parameter has no known sampling scale; reporting "identity"
  # would claim the prior applies to the native value, which for a technical
  # dpar of a custom family (e.g. a mixture's kappa2, on kappa's log link) is
  # wrong by orders of magnitude
  link <- vapply(parameter, function(p) {
    if (is.na(p)) NA_character_ else links[[p]] %||% NA_character_
  }, character(1), USE.NAMES = FALSE)

  out <- data.frame(
    parameter, link,
    class = prior$class, coef = prior$coef, group = prior$group,
    prior = prior$prior, source,
    stringsAsFactors = FALSE
  )
  keep <- nzchar(prior$prior) | (!has_parent_prior(prior) & !vacuous_flat_prior(prior, eff))
  out <- out[keep, , drop = FALSE]
  row.names(out) <- NULL
  out
}

# A fitted object stores a correlation prior under the internal class of its
# Cholesky factor, a prior table under the class set_prior() accepts; brms's own
# check_prior_content() lists the pairs
as_prior_table <- function(prior) {
  internal <- c(
    L = "cor", Lrescor = "rescor", Lme = "corme", Llncor = "lncor", Lcortime = "cortime"
  )
  is_internal <- prior$class %in% names(internal)
  prior$class[is_internal] <- internal[prior$class[is_internal]]
  prior$prior[is_internal] <- sub("^lkj_corr_cholesky\\(", "lkj(", prior$prior[is_internal])
  prior
}

# brms semantics: an empty prior string inherits from the row with the same
# class/dpar/nlpar/resp at coef = "" (first within the same group, then at
# group = ""); a row that stays empty after resolution has a flat prior
resolve_effective_prior <- function(prior) {
  base <- paste(prior$class, prior$dpar, prior$nlpar, prior$resp)
  eff <- prior$prior
  parent_prior <- function(i, group) {
    hit <- which(base == base[i] & prior$group == group & !nzchar(prior$coef) & nzchar(prior$prior))
    if (length(hit)) prior$prior[hit[1]] else ""
  }
  for (i in which(!nzchar(eff))) {
    eff[i] <- parent_prior(i, prior$group[i])
    if (!nzchar(eff[i])) eff[i] <- parent_prior(i, "")
  }
  eff
}

# rows that inherit from a parent row shown in the report are redundant
has_parent_prior <- function(prior) {
  base <- paste(prior$class, prior$dpar, prior$nlpar, prior$resp)
  vapply(seq_len(nrow(prior)), function(i) {
    parents <- base == base[i] & !nzchar(prior$coef) &
      (prior$group == prior$group[i] | !nzchar(prior$group))
    parents[i] <- FALSE
    any(parents)
  }, logical(1))
}

# exact native-scale value of a constant() prior; NA when the row is not a
# numeric constant, the link cannot be inverted here (e.g. softmax), or the
# value is unchanged by the transformation (nothing worth reporting)
constant_native_value <- function(prior, link) {
  if (!grepl("^constant\\(", prior) || is.na(link) || link == "identity") {
    return(NA_real_)
  }
  value <- suppressWarnings(as.numeric(sub("^constant\\((.*)\\)$", "\\1", prior)))
  if (is.na(value)) {
    return(NA_real_)
  }
  native <- tryCatch(link_transform(value, link, inverse = TRUE), error = function(e) NA_real_)
  if (isTRUE(all.equal(native, value))) NA_real_ else native
}

# a flat class- or group-level row is vacuous when every row that could
# inherit from it resolved to its own prior (brms emits a class-level b row
# even when the only coefficient below it has an explicit prior)
vacuous_flat_prior <- function(prior, eff) {
  base <- paste(prior$class, prior$dpar, prior$nlpar, prior$resp)
  vapply(seq_len(nrow(prior)), function(i) {
    if (nzchar(eff[i]) || nzchar(prior$coef[i])) {
      return(FALSE)
    }
    children <- base == base[i] &
      (prior$group == prior$group[i] | !nzchar(prior$group[i]))
    children[i] <- FALSE
    any(children) && all(nzchar(eff[children]))
  }, logical(1))
}

prior_report_text <- function(x) {
  par_labels <- attr(x, "par_labels")
  in_par <- !is.na(x$parameter)
  sentences <- unlist(lapply(unique(x$parameter[in_par]), function(par) {
    parameter_prior_sentences(x[in_par & x$parameter == par, ], par_labels)
  }))
  standalone <- vapply(which(!in_par), function(i) {
    scope <- prior_scope_phrase(x[i, ])
    if (!nzchar(x$prior[i])) {
      glue("No prior was specified for {scope}; an improper flat prior was used.")
    } else {
      glue("{upfirst(scope)} received a {x$prior[i]} prior ({x$source[i]}).")
    }
  }, character(1))
  lead <- "Priors were specified on the sampling (link) scale of each parameter."
  if (any(!is.na(x$link) & x$link != "identity")) {
    lead <- paste(
      lead,
      "For parameters with a non-identity link, priors therefore apply to the transformed parameter."
    )
  }
  paste(c(lead, sentences, standalone), collapse = " ")
}

parameter_prior_sentences <- function(rows, par_labels) {
  subject <- prior_subject_phrase(rows$parameter[1], par_labels)
  is_const <- grepl("^constant\\(", rows$prior)
  sentences <- character(0)
  if (any(is_const)) {
    value <- sub("^constant\\((.*)\\)$", "\\1", rows$prior[is_const])
    native <- vapply(which(is_const), function(i) {
      constant_native_value(rows$prior[i], rows$link[i])
    }, numeric(1))
    scale_note <- ifelse(
      is.na(native), "",
      glue(
        " on the {rows$link[is_const]} (sampling) scale,",
        " i.e. {format(signif(native, 3))} on the native scale"
      )
    )
    sentences <- glue("{upfirst(subject)} was fixed to {value}{scale_note}.")
  }
  rest <- rows[!is_const, , drop = FALSE]
  if (nrow(rest) > 0) {
    clauses <- vapply(seq_len(nrow(rest)), function(i) {
      scope <- prior_scope_phrase(rest[i, ])
      if (!nzchar(rest$prior[i])) {
        glue("{scope} received no prior (improper flat prior)")
      } else {
        glue("{scope} received a {rest$prior[i]} prior ({rest$source[i]})")
      }
    }, character(1))
    scale <- if (is.na(rest$link[1])) "" else glue(" ({rest$link[1]} link)")
    sentences <- c(
      sentences,
      glue("For {subject}{scale}, {collapse_and(clauses)}.")
    )
  }
  sentences
}

# use the model's parameter description only when it names the parameter in
# the form "<label> parameter ..."; descriptions vary too much across models
# to be quoted whole
prior_subject_phrase <- function(par, par_labels) {
  desc <- if (par %in% names(par_labels)) par_labels[[par]] else ""
  label <- trimws(sub("\\s*[Pp]arameter.*$", "", desc))
  if (identical(label, trimws(desc)) || !nzchar(label) ||
    nchar(label) > 40 || tolower(label) == tolower(par)) {
    return(glue("parameter {par}"))
  }
  glue("the {tolower(label)} parameter {par}")
}

collapse_and <- function(x) {
  if (length(x) < 3) {
    return(paste(x, collapse = " and "))
  }
  paste0(paste(x[-length(x)], collapse = ", "), ", and ", x[length(x)])
}

prior_scope_phrase <- function(row) {
  grouping <- if (nzchar(row$group)) glue(" (grouping: {row$group})") else ""
  if (row$class == "b" && row$coef == "Intercept") {
    "the intercept"
  } else if (row$class == "b" && nzchar(row$coef)) {
    glue("the coefficient {row$coef}")
  } else if (row$class == "b") {
    "all population-level coefficients"
  } else if (row$class == "Intercept") {
    "the intercept"
  } else if (row$class == "sd") {
    glue("the group-level standard deviations{grouping}")
  } else if (row$class %in% c("cor", "L")) {
    glue("the correlations among group-level effects{grouping}")
  } else {
    glue("the {row$class} parameters")
  }
}

upfirst <- function(x) {
  paste0(toupper(substr(x, 1, 1)), substring(x, 2))
}

#' Generic S3 method for configuring the default prior for a bmmodel
#'
#' Called by bmm() to automatically construct the priors for a given
#' model, data and formula, and combine it with the prior given by the user. The
#' first method executed is configure_prior.bmmodel, which will build the prior
#' based on information from the model object such as fixed_parameters,
#' default_priors, etc. Thus it is important to define these values in the model
#' object. The function will also recognize if the user has specified that some
#' parameters should be fixed to a constant and put the appropriate constant
#' priors. Any additional priors that a developer wants to specify, which are
#' not based on information in the model object, can be defined in the
#' configure_prior.* method for the model, as `mpt` does; the example shows
#' the form such a method takes.
#' @param model A `bmmodel` object
#' @param data A data.frame containing the data used in the model
#' @param formula A `brmsformula` object returned from configure_model()
#' @param user_prior A `brmsprior` object given by the user as an argument to
#'  bmm()
#' @param ... Additional arguments passed to the method
#'
#' @return A `brmsprior` object containing the default priors for the model
#'
#' @export
#'
#' @examplesIf identical(Sys.getenv("BMM_EXAMPLES"), "true")
#' configure_prior.mymodel <- function(model, data, formula, user_prior, ...) {
#'   # a prior that depends on the data, which the model object cannot declare
#'   if (!"condition" %in% names(data)) {
#'     return(NULL)
#'   }
#'   brms::prior_("normal(0, 0.5)", class = "b", dpar = "kappa")
#' }
#'
#' @keywords internal developer
configure_prior <- function(model, data, formula, user_prior, ...) {
  UseMethod("configure_prior")
}

#' @export
configure_prior.default <- function(model, data, formula, user_prior, ...) {
  NULL
}

#' @export
configure_prior.bmmodel <- function(model, data, formula, user_prior = NULL, ...) {
  aligned_prior <- .align_prior_parameters(user_prior, formula)
  prior <- combine_prior(set_default_prior(model, data, formula, ...), aligned_prior)
  # a parameter fixed in the formula is a constraint like the rows of the
  # model's own method, so its constant() is combined after the user prior, or
  # a user prior on its intercept would free it (#549); the model's rows come
  # last because mpt restates such a constant on the link scale
  constraints <- combine_prior(fixed_pars_priors(model, formula), NextMethod("configure_prior"))
  message_displaced_priors(
    aligned_prior, constraints,
    fixed = model$fixed_parameters, main_dpar = names(brms::brmsterms(formula)$dpars)[1],
    as_written = user_prior
  )
  prior <- combine_prior(prior, constraints)
  # a default prior dropped for a non-linear formula leaves its parameters flat
  # unless this prior covers each coefficient, on its own row or its class b
  # row as brms reads them; a bound without a prior string covers none (#761)
  if (isFALSE(getOption("bmm.default_priors", TRUE))) {
    return(prior)
  }
  nlpars <- setdiff(names(model$default_priors), names(validate_default_priors(model, formula)))
  # a nested non-linear parameter has no coefficients of its own
  repeat {
    reached <- union(nlpars, intersect(
      unlist(lapply(formula$pforms[nlpars], rhs_vars)), names(formula$pforms)
    ))
    if (length(reached) == length(nlpars)) break
    nlpars <- reached
  }
  if (length(nlpars) == 0) {
    return(prior)
  }
  coefs <- brms::default_prior(formula, data = data, ...)
  coefs <- coefs[coefs$class == "b" & coefs$nlpar %in% nlpars & nzchar(coefs$coef), ]
  set <- prior[prior$class == "b" & nzchar(prior$nlpar) & nzchar(prior$prior), ]
  flat <- unique(coefs$nlpar[!(
    paste(coefs$nlpar, coefs$coef) %in% paste(set$nlpar, set$coef) |
      coefs$nlpar %in% set$nlpar[!nzchar(set$coef)]
  )])
  warnif(
    length(flat) > 0,
    "These non-linear parameters have coefficients without a prior, which get \\
    flat priors: {collapse_comma(flat)}.
    Consider setting priors for them, one row per parameter with `nlpar = \"<name>\"`."
  )
  prior
}

# The model-specific priors are constraints the model needs, so they replace a
# user prior on the same coefficient; the user is told, because the fit then
# differs from the priors they asked for (#549). A user row without a prior
# string (rows update() carries over from a fit) states no prior to lose. A row
# on a fixed parameter also names the fixed value, because the constant is on
# the link scale and can differ from the value the user or the model fixed
# (constant(0) for mpt's g = 0.5). brms stores a row on the main parameter
# without a dpar label (set_prior(dpar = "mu") keeps ""), so the caller passes
# that parameter's name for the row to read `dpar = "mu"` and find its fixed
# value; a cor row belongs to no parameter and keeps no label. A row is
# labelled as the user wrote it (`as_written`, row for row), not as
# .align_prior_parameters() moved it
message_displaced_priors <- function(user_prior, model_prior, fixed = list(), main_dpar = "",
                                     as_written = user_prior) {
  if (NROW(user_prior) == 0 || NROW(model_prior) == 0) {
    return(invisible())
  }
  by <- replacing_row(user_prior, model_prior)
  squish <- function(x) gsub("\\s", "", x)
  displaced <- which(
    !is.na(by) & nzchar(user_prior$prior) &
      squish(user_prior$prior) != squish(model_prior$prior[by])
  )
  if (length(displaced) == 0) {
    return(invisible())
  }
  rows <- paste(vapply(displaced, function(i) {
    row <- as_written[i, ]
    if (!nzchar(row$dpar) && !nzchar(row$nlpar) && row$class != "cor") {
      row$dpar <- main_dpar
    }
    fields <- c("dpar", "nlpar", "class", "coef", "group", "resp")
    named <- fields[nzchar(unlist(row[fields]))]
    where <- paste0(named, ' = "', unlist(row[named]), '"', collapse = ", ")
    par <- intersect(c(row$nlpar, row$dpar), names(fixed))
    fixed_at <- if (length(par)) glue(" ({par} fixed at {fixed[[par]]})") else ""
    glue("  {where}: {row$prior} replaced by {model_prior$prior[by[i]]}{fixed_at}")
  }, character(1)), collapse = "\n")
  message2(
    "A constraint of the model, or a fixed parameter, replaces the prior you \\
    set on these coefficients, so it is not used:
    {rows}"
  )
}

#' @title Construct constant priors for fixed model parameters
#' @param model a `bmmodel` object
#' @param formula a `brmsformula` object
#' @param additional_pars a list of name=value pairs to fix additional
#'   parameters where the name is the parameter name and the value is the fixed
#'   value
#'
#' @return an object of class brmsprior of the form prior("constant(value)",
#'   class="Intercept", dpar=parameter_name) for all fixed parameters in the
#'   model
#' @noRd
fixed_pars_priors <- function(model, formula, additional_pars = list()) {
  fix_pars <- model$fixed_parameters
  if (length(fix_pars) == 0) {
    return(brms::empty_prior())
  }

  # construct parameter names and prior values
  par_list <- c(model$fixed_parameters, additional_pars)
  pars <- names(par_list)
  values <- unlist(par_list)
  priors <- glue("constant({values})")

  # determine type of parameters
  bterms <- brms::brmsterms(formula)
  dpars <- names(bterms$dpars)
  nlpars <- names(bterms$nlpars)

  # internal consistency check: a fixed parameter that configure_model never
  # wires into the formula would collapse to a malformed b_Intercept prior
  missing_pars <- pars[!pars %in% c(dpars, nlpars)]
  stopif(
    length(missing_pars) > 0,
    "Fixed parameter(s) {collapse_comma(missing_pars)} are not part of the model \\
    formula (neither a distributional nor a non-linear parameter). This is a \\
    model-definition error: configure_model() must wire every fixed parameter \\
    into the formula."
  )

  # flexibly set the variables for set_prior
  as_coef <- vapply(pars, .intercept_is_coef, logical(1), bterms = bterms)
  classes <- ifelse(as_coef, "b", "Intercept")
  coefs <- ifelse(as_coef, "Intercept", "")
  dpars <- ifelse(pars %in% dpars, pars, "")
  nlpars <- ifelse(pars %in% nlpars, pars, "")
  brms::set_prior(priors, class = classes, coef = coefs, dpar = dpars, nlpar = nlpars)
}

#' Set default priors for a bmmodel
#'
#' Specify default priors flexibly regardless of the formula the user has supplied.
#' The function will automatically recognize when intercepts are present or suppressed,
#' and will set the default priors accordingly. You can specify priors of intercepts/main
#' levels of a predictor with suppressed intercept, and priors on the effects of the
#' predictors relative to the intercept.
#'
#' @param model A `bmmodel` object
#' @param formula A `brmsformula` object
#' @param data A data.frame containing the data used in the model
#'
#' @noRd
#' @keywords internal developer
set_default_prior <- function(model, data, formula, ...) {
  if (isFALSE(getOption("bmm.default_priors", TRUE))) {
    return(brms::empty_prior())
  }

  default_priors <- validate_default_priors(model, formula)
  bterms <- brms::brmsterms(formula)
  pars <- intersect(lhs_vars(bterms), names(default_priors))

  priors <- lapply(pars, function(par) {
    construct_default_priors_list(par, bterms, default_priors, data, formula, ...)
  })
  priors <- c(unnest_list(priors), list(.construct_cor_prior(formula, data, ...)))
  Reduce(combine_prior, priors, init = brms::empty_prior())
}

#' Removes default priors for parameters that are predicted by a non-linear formula.
#' @param model A `bmmodel` object
#' @param formula A `brmsformula` object
#' @return A list of valid default priors
#' @noRd
validate_default_priors <- function(model, formula) {
  default_priors <- model$default_priors
  stopif(
    !is.list(default_priors) || !all(sapply(default_priors, is.list)),
    "The default_priors should be a list of lists"
  )
  dropped <- intersect(
    names(which(vapply(formula$pforms, is_nl, logical(1)))), names(default_priors)
  )
  default_priors[dropped] <- NULL
  default_priors
}

#' Determine priors for a single model parameter based on formula structure
#'
#' This function evaluates the model terms and determines the appropriate priors based on
#' whether an intercept is present, whether predictors are involved in interactions, and
#' whether priors should be assigned to levels of categorical predictors.
#'
#' @param par The model parameter name
#' @param bterms The parsed `brms` model terms
#' @param default_priors The prior descriptions for the parameter
#' @param data The data frame used in the model
#' @param formula The `brmsformula` of the model
#' @param ... The frame arguments of brm(), such as `data2`
#' @return A list of prior objects
#' @noRd
construct_default_priors_list <- function(par, bterms, default_priors, data, formula, ...) {
  bterms$allpars <- c(bterms$dpars, bterms$nlpars)
  terms <- stats::terms(bterms$allpars[[par]]$fe)
  prior_desc <- default_priors[[par]]
  has_effects_prior <- !is.null(prior_desc$effects)
  fixed_effects_count <- sum(attr(terms, "order") == 1)
  interactions_count <- sum(attr(terms, "order") > 1)
  # several interactions without an intercept follow the rule for several
  # predictors: the first holds the cells (0 + a:b + a:b:c). With brms's
  # Intercept keyword among them (brms still reads the lowercase spelling) its
  # columns cannot be told apart from the rest
  first_interaction_holds_cells <- fixed_effects_count == 0 && interactions_count > 1 &&
    !has_intercept(terms) && !any(c("Intercept", "intercept") %in% all.vars(terms))

  priors <- .construct_sd_priors(par, bterms, prior_desc)

  if (has_effects_prior && (fixed_effects_count > 0 || first_interaction_holds_cells)) {
    fixed_effects_prior <- .build_prior(prior_desc$effects, "b", par = par, bterms = bterms)
    priors <- c(priors, list(fixed_effects_prior))
  }

  # priors on intercept; unfortunately too convoluted to use the create_prior function
  if (has_intercept(terms)) {
    intercept_prior <- .build_prior(prior_desc$main, "Intercept", par = par, bterms = bterms)
    priors <- c(priors, list(intercept_prior))
    return(priors)
  }

  # the main prior belongs to an intercept or to the levels of a fixed-effect
  # predictor; with neither it has no coefficient to attach to, and brms
  # rejects a prior on a coefficient the model lacks (#689)
  if (fixed_effects_count == 0 && interactions_count == 0) {
    return(priors)
  }

  # the main prior goes on all coefficients where the levels are explicit
  if ((fixed_effects_count == 1 && interactions_count == 0) ||
      (fixed_effects_count == 0 && !first_interaction_holds_cells)) {
    levels_only_prior <- .build_prior(prior_desc[[1]], "b", par = par, bterms = bterms)
    priors <- c(priors, list(levels_only_prior))
    return(priors)
  }

  # with several terms and no intercept the main prior goes on the first
  # term's coefficients; brms names them after the values that occur and
  # renames special characters, so they come from its own X (just X for mu)
  X <- brms::standata(formula, data = data, ...)[[paste0("X", if (par != "mu") paste0("_", par))]]
  # brms's Intercept keyword strips the assign attribute; then the first term's
  # column is known only when brms names it like the term (a numeric or a call
  # such as I(x^2)), and otherwise the Intercept column takes the main prior.
  # Any later term could match too, and the main prior would land there.
  # Neither matches only where Intercept sits inside interactions or calls
  # alone; split() stops on a missing X
  coefs <- split(colnames(X), attr(X, "assign") %||%
                   match(colnames(X), c(rename(attr(terms, "term.labels")[1]), "Intercept")))
  stopif(length(coefs) == 0,
         "bmm cannot tell which coefficients of {par} belong to its first predictor: brms's \\
         `Intercept` appears in the formula of {par} only inside an interaction. Write \\
         `Intercept` as a term of its own ({par} ~ 0 + Intercept + ...), or set all priors \\
         yourself after bmm_options(default_priors = FALSE).")
  for (coef in coefs[[1]]) {
    first_predictor_prior <- .build_prior(prior_desc[[1]], "b", par, coef = coef, bterms = bterms)
    priors <- c(priors, list(first_predictor_prior))
  }
  priors
}

# A blanket prior on all random-effects SDs of one model parameter (no coef, no
# group). Emitted only when the parameter carries random effects: brms rejects a
# prior for a parameter that does not exist in the model. Without random effects
# brmsterms() stores "" rather than a data frame in $re.
.construct_sd_priors <- function(par, bterms, prior_desc) {
  re <- bterms$allpars[[par]]$re
  if (is.null(prior_desc$sd) || !is.data.frame(re) || nrow(re) == 0) {
    return(list())
  }
  list(.build_prior(prior_desc$sd, "sd", par = par, bterms = bterms))
}

# One prior on all group-level correlation matrices (no group, and no dpar/nlpar:
# a correlation matrix belongs to a grouping factor, not to a model parameter).
# brms rejects the row unless some correlated term estimates more than one
# coefficient per group -- (1 | g), (x || g) and single-column terms have no
# matrix, an ID shared across parameters has one -- so brms is asked whether the
# model has one rather than re-deriving that rule here. `...` carries the frame
# arguments of brm(), such as the data2 a gr(cov = ) term needs.
.construct_cor_prior <- function(formula, data, ...) {
  if (!"cor" %in% brms::default_prior(formula, data = data, ...)$class) {
    return(brms::empty_prior())
  }
  brms::prior_("lkj(2)", class = "cor")
}

# Helper function to create a prior object conditional on parameter type
.build_prior <- function(prior_desc, class, par, bterms, ...) {
  args <- c(list(prior = prior_desc, class = class), list(...))
  if (class == "Intercept" && .intercept_is_coef(par, bterms)) {
    args$class <- "b"
    args$coef <- "Intercept"
  }
  if (par %in% names(bterms$nlpars)) {
    args$nlpar <- par
  } else {
    args$dpar <- par
  }
  do.call(brms::prior_, args)
}

# brms stores the intercept as the coefficient "Intercept" of class "b" for an
# nlpar and for a dpar formula with center = FALSE (see centre_dpar_intercepts()),
# and as a class "Intercept" of its own for a centred dpar
.intercept_is_coef <- function(par, bterms) {
  par %in% names(bterms$nlpars) || isFALSE(attr(bterms$dpars[[par]]$fe, "center"))
}

# A prior written for one layout of a model whose parameters are nlpars in one
# layout and dpars in the other (sdt_rating()) names the parameter in the
# column the formula does not use. Such a row moves to the other column. An
# intercept stated as class "Intercept" becomes the coefficient on every
# parameter where brms keeps it there, moved or not, as brms has no class
# "Intercept" for such a parameter. A parameter that is a dpar and an nlpar at
# once, or neither, is left for brms to report
.align_prior_parameters <- function(prior, formula) {
  if (NROW(prior) == 0) {
    return(prior)
  }
  bterms <- brms::brmsterms(formula)
  dpars <- names(bterms$dpars)
  nlpars <- names(bterms$nlpars)
  to_dpar <- prior$nlpar %in% setdiff(dpars, nlpars)
  to_nlpar <- prior$dpar %in% setdiff(nlpars, dpars)
  prior$dpar[to_dpar] <- prior$nlpar[to_dpar]
  prior$nlpar[to_dpar] <- ""
  prior$nlpar[to_nlpar] <- prior$dpar[to_nlpar]
  prior$dpar[to_nlpar] <- ""
  par <- ifelse(nzchar(prior$nlpar), prior$nlpar, prior$dpar)
  as_coef <- prior$class == "Intercept" &
    vapply(par, .intercept_is_coef, logical(1), bterms = bterms)
  prior$class[as_coef] <- "b"
  prior$coef[as_coef] <- "Intercept"
  prior
}

# internal function to combine two priors (e.g. the default prior with the user
# given prior) parts present in prior2 will overwrite the corresponding parts in
# prior1
combine_prior <- function(prior1, prior2) {
  if (is.null(prior1)) {
    return(prior2)
  }
  if (is.null(prior2)) {
    return(prior1)
  }
  prior <- prior1[is.na(replacing_row(prior1, prior2)), ] + prior2
  row.names(prior) <- seq_len(nrow(prior))
  prior
}

# for each row of prior1, the row of prior2 that replaces it in combine_prior(),
# or NA; message_displaced_priors() reads the same match
replacing_row <- function(prior1, prior2) {
  # update() feeds a fit's prior back in, and brms rejects a stored "L" row next
  # to a "cor" row as a duplicated prior
  prior_types <- function(prior) {
    do.call(paste, as_prior_table(prior)[, c("class", "dpar", "nlpar", "coef", "group", "resp")])
  }
  # brms stores the intercept of a non-linear parameter, and of an uncentred
  # dpar, as the coefficient "Intercept" of class "b", so a prior on the whole
  # parameter (no coef) must replace that row too, or the more specific row
  # wins in brms (#526)
  as_nlpar_wide <- prior1
  as_nlpar_wide$coef[prior1$coef == "Intercept" &
                       (nzchar(prior1$nlpar) | nzchar(prior1$dpar) & prior1$class == "b")] <- ""
  types2 <- prior_types(prior2)
  by_type <- match(prior_types(prior1), types2)
  ifelse(is.na(by_type), match(prior_types(as_nlpar_wide), types2), by_type)
}

# Until bmm 1.5.0, the parameters of mixture2p, mixture3p and imm were
# non-linear parameters of a brms mixture, and their location was mu1. A model
# that declares `dpar_since` still takes priors written that way, passes them
# on as the distributional parameters they are now, and warns once per call.
translate_deprecated_priors <- function(model, formula, prior) {
  translated <- translate_nlpar_priors(model, formula, prior)
  warn_deprecated(translated$what, translated$with, since = model$dpar_since,
                  details = translated$details)
  translated$prior
}

# One old row can become two: in 1.4 a class "b" prior on an nlpar covered its
# intercept too (#526), while a dpar keeps the intercept in a class of its own.
# brms centres the predictors of a dpar under an intercept, so an intercept
# prior under `1 + x` moves from the reference level to the predictor means;
# `details` says so for those parameters
translate_nlpar_priors <- function(model, formula, prior) {
  unchanged <- list(prior = prior, what = character(0), with = character(0))
  if (is.null(model$dpar_since) || NROW(prior) == 0) {
    return(unchanged)
  }
  bterms <- brms::brmsterms(formula)
  renames <- model$deprecated_parameters
  is_old <- (nzchar(prior$nlpar) & not_in(prior$nlpar, names(bterms$nlpars))) |
    prior$dpar %in% names(renames)
  if (!any(is_old)) {
    return(unchanged)
  }

  old_par <- ifelse(nzchar(prior$nlpar), prior$nlpar, prior$dpar)
  new_par <- old_par
  renamed <- old_par %in% names(renames)
  new_par[renamed] <- unlist(renames[old_par[renamed]], use.names = FALSE)
  was_nlpar <- is_old & nzchar(prior$nlpar)
  # a non-linear dpar has no linear terms to put an intercept or slope prior on
  linear <- vapply(new_par, function(p) !is.null(bterms$dpars[[p]]$fe), logical(1))
  unknown <- is_old & (not_in(new_par, names(bterms$dpars)) | (was_nlpar & !linear))
  main <- names(bterms$dpars)[1]
  model_name <- c(intersect(class(model), model_names()), class(model)[2])[1]
  stopif(
    any(unknown),
    "{paste0('`', prior_code(prior[unknown, ]), '`', collapse = ', ')} names no parameter of \\
    {model_name}(). Since bmm {model$dpar_since}, the parameters of {model_name}() \\
    are distributional: give their priors with `dpar =` and one of \\
    {collapse_comma(names(bterms$dpars))}."
  )

  rows <- list()
  source <- integer(0)
  generated <- logical(0)
  shifts <- rep(FALSE, nrow(prior))
  for (i in seq_len(nrow(prior))) {
    row <- prior[i, ]
    new_rows <- list(row)
    gen <- FALSE
    if (is_old[i]) {
      row$nlpar <- ""
      # brms stores the main dpar without a label, as set_prior() does
      row$dpar <- if (new_par[i] == main) "" else new_par[i]
      new_rows <- list(row)
    }
    # mu1 was a dpar in 1.4 already, so only a former nlpar changes its classes
    if (was_nlpar[i]) {
      terms <- stats::terms(bterms$dpars[[new_par[i]]]$fe)
      intercept <- has_intercept(terms)
      predictors <- length(attr(terms, "term.labels")) > 0
      shifts[i] <- intercept && predictors
      as_intercept <- row
      as_intercept$class <- "Intercept"
      as_intercept$coef <- ""
      if (row$class == "b" && row$coef == "") {
        keep <- c(intercept, predictors || !intercept)
        new_rows <- list(as_intercept, row)[keep]
        gen <- c(TRUE, FALSE)[keep]
      } else if (row$class == "Intercept" || (row$class == "b" && row$coef == "Intercept")) {
        new_rows <- list(as_intercept)
      }
    }
    rows <- c(rows, new_rows)
    source <- c(source, rep(i, length(new_rows)))
    generated <- c(generated, rep_len(gen, length(new_rows)))
  }
  out <- do.call(rbind, rows)
  # in 1.4 an intercept prior of its own was more specific than the class
  # prior that otherwise covered the intercept, so it still wins
  keys <- do.call(paste, out[, c("class", "dpar", "nlpar", "coef", "group", "resp")])
  survives <- !(generated & keys %in% keys[!generated])
  out <- out[survives, ]
  source <- source[survives]
  row.names(out) <- NULL

  old_rows <- which(is_old)
  what <- prior_code(prior[old_rows, ])
  with <- vapply(old_rows, function(i) paste(prior_code(out[source == i, ], main), collapse = " + "),
                 character(1))
  n_new <- vapply(old_rows, function(i) sum(source == i), integer(1))
  to_intercept <- vapply(old_rows, function(i) any(out$class[source == i] == "Intercept"), logical(1))
  split <- new_par[old_rows][n_new == 2]
  dropped <- what[n_new == 0]
  moved <- new_par[old_rows][shifts[old_rows] & to_intercept]

  details <- c(
    if (length(dropped) > 0) {
      glue("`{dropped}` is now covered by the intercept prior given with it, so it is dropped.")
    },
    if (length(split) > 0) {
      glue(
        "In bmm 1.4 a class \"b\" prior also covered the intercept, so it is now \\
        given twice, for {collapse_comma(unique(split))}."
      )
    },
    if (length(moved) > 0) {
      glue(
        "brms centres the predictors of distributional parameters, so the intercept \\
        prior of {collapse_comma(unique(moved))} now applies at the mean of its \\
        predictors (for a factor, the average over its levels weighted by their \\
        number of trials), not at their reference level. The slopes keep their meaning. If \\
        the intercept prior was meant for the reference level, give it for the \\
        average over the predictors instead."
      )
    }
  )
  list(prior = out, what = what, with = with, details = details)
}

# set_prior() code for each row, as users would type it. With `main`, a row of
# the main dpar names it, because users know it by that name
prior_code <- function(prior, main = NULL) {
  vapply(seq_len(nrow(prior)), function(i) {
    row <- prior[i, ]
    if (!is.null(main) && !nzchar(row$dpar) && !nzchar(row$nlpar)) {
      row$dpar <- main
    }
    args <- glue('"{row$prior}"')
    for (col in c("class", "coef", "group", "resp", "dpar", "nlpar")) {
      if (nzchar(row[[col]])) {
        args <- c(args, glue('{col} = "{row[[col]]}"'))
      }
    }
    for (col in c("lb", "ub")) {
      if (!is.na(row[[col]]) && nzchar(row[[col]])) {
        args <- c(args, glue("{col} = {row[[col]]}"))
      }
    }
    paste0("set_prior(", paste(args, collapse = ", "), ")")
  }, character(1))
}

summarise_default_prior <- function(prior_list) {
  pars <- names(prior_list)
  out <- ""
  for (par in pars) {
    out <- paste0(out, "   - `", par, "`:\n")
    types <- names(prior_list[[par]])
    for (type in types) {
      prior <- prior_list[[par]][[type]]
      out <- paste0(out, "      - `", type, "`: ", prior, "\n")
    }
  }
  out
}
