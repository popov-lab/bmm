#' report and performance support for bmmfit objects
#'
#' @description
#' These S3 methods let [report::report()] describe a bmm fit as the model you
#' specified with [bmm()], and let [performance::model_performance()] return
#' only the indices that are defined for bmm models. They build on the
#' \pkg{insight} methods described in [easystats-bmmfit].
#'
#' @details
#' \itemize{
#'   \item `format_model()` names the model and its version, e.g. "Bayesian
#'     Signal Discrimination Model (SDM) (simple)".
#'   \item `report_model()` describes the model in one sentence, with all
#'     response variables of models such as [ezdm()] or [m3()] in one list,
#'     the formula of each model parameter as `summary()` prints it, and the
#'     grouping factors of the random effects.
#'   \item `report_priors()` gives the text of `prior_info(fit, format =
#'     "text")`: the priors in the names of the model parameters, with a note
#'     that they apply on the sampling (link) scale. The short version of the
#'     report, `summary(report(fit))`, leaves the priors out.
#'   \item `report_parameters()` keeps the sentences of \pkg{report} on the
#'     estimates and ends each with the R-hat of its own parameter. A parameter
#'     fixed to a constant is described as fixed, e.g. "b zr Intercept was
#'     fixed to 0.00 and not estimated", with the constant on the sampling
#'     (link) scale.
#'   \item `report_info()` keeps the paragraph of \pkg{report} that explains
#'     the parameter summaries, and replaces its sentence on convergence (the
#'     thresholds for R-hat and ESS) with the sentence of
#'     `report_convergence(fit, format = "text")`: the largest R-hat, the
#'     smallest bulk and tail ESS and the number of divergent transitions,
#'     without verdicts.
#'   \item `model_performance()` returns LOOIC and WAIC (with ELPD and the
#'     standard errors). R2, RMSE and the other indices of
#'     \pkg{performance} need the expected response or residuals, which bmm
#'     models do not define; requested ones are left out with a message, and
#'     when none of the requested indices is defined, LOOIC and WAIC are
#'     returned.
#' }
#'
#' `report::report_table()`, with the estimates, R-hat and ESS of all
#' parameters, comes from \pkg{report} unchanged. \pkg{report} lists no
#' parameter estimates for a model without predictors, such as an [mpt()] or
#' [ezdm()] fit with intercepts only; use `summary()` for those.
#' [report_methods()] drafts a methods paragraph from the same facts in bmm's
#' own words.
#'
#' @param x,model A `bmmfit` object (created by [bmm()]).
#' @param table Ignored, for consistency with the generic.
#' @param parameters The result of [report::report_parameters()] for `x`, or
#'   `NULL` to compute it.
#' @param include_intercept Ignored, for consistency with the generic: the
#'   intercepts of the model parameters are always listed.
#' @param include_diagnostic Should the R-hat of each parameter and the
#'   sentence on convergence be included?
#' @param metrics The indices to return: `"LOOIC"`, `"WAIC"`, or `"all"` and
#'   `"common"` for both.
#' @param verbose Should a message name the requested indices that are left
#'   out?
#' @param ... Passed on to the methods of \pkg{report} and \pkg{performance}
#'   for \pkg{brms} fits.
#'
#' @return See the generics, e.g. [report::report_model()] and
#'   [performance::model_performance()].
#'
#' @seealso [prior_info()], [report_methods()], [report_convergence()],
#'   [easystats-bmmfit]
#'
#' @examples
#' \dontrun{
#' report::report(fit)
#' performance::model_performance(fit)
#' }
#'
#' @name easystats-report-bmmfit
NULL


#' @rdname easystats-report-bmmfit
#' @exportS3Method report::format_model
format_model.bmmfit <- function(x) {
  model <- x$bmm$model
  version <- if (is.null(model$version) || model$version %in% c(NA, "NA", "")) {
    ""
  } else {
    glue(" ({model$version})")
  }
  # the name follows "a" in the report; fits saved with older bmm versions
  # store names that open with "The" or end with the period of their reference
  # ("Zhang and Luck (2008).")
  paste0("Bayesian ", sub("\\.$", "", sub("^The ", "", model$name)), version)
}


# the method for brms fits writes one sentence per response variable, as it
# pastes the vector of find_response() into its text, and gives the formula of
# the responses on all predictors ("dev_rad ~ set_size" for an sdm with
# c ~ 0 + set_size), not the model's; the bootstrap flag it reads from
# report_table() is never set for a bmm fit, so the table is not computed
#' @rdname easystats-report-bmmfit
#' @exportS3Method report::report_model
report_model.bmmfit <- function(x, table = NULL, ...) {
  model_text <- report::format_model(x)
  algorithm <- report::format_algorithm(x)
  text_full <- if (nzchar(algorithm)) {
    paste0(model_text, " (estimated using ", algorithm, ")")
  } else {
    model_text
  }
  predict_text <- paste0(" to predict ", collapse_and(insight::find_response(x)))
  if (!suppressWarnings(insight::is_nullmodel(x))) {
    predict_text <- paste0(
      predict_text, " with ",
      collapse_and(insight::find_predictors(x, effects = "fixed", flatten = TRUE))
    )
  }
  text_full <- paste0(
    text_full, predict_text, " (formula: ",
    paste(summarise_formula(x$bmm$user_formula, x$bmm$model), collapse = "; "), ")"
  )
  model_text <- paste0(model_text, predict_text)
  if (insight::model_info(x)$is_mixed) {
    random <- report::report_random(x)
    text_full <- paste0(text_full, ". ", random)
    model_text <- paste0(model_text, ". ", summary(random))
  }
  # report_text() appends the period after the model sentence
  text_full <- paste0(text_full, ". ", sub("\\.$", "", report::report_priors(x)))
  report::as.report_model(text_full, summary = model_text, ...)
}


# the method for brms fits reads the random terms from insight::find_terms(),
# which has none for a bmm fit, and then fails on an undefined variable
#' @rdname easystats-report-bmmfit
#' @exportS3Method report::report_random
report_random.bmmfit <- function(x, ...) {
  groups <- unique(insight::find_random(x, flatten = TRUE))
  text <- paste0(
    "The model included ", collapse_and(groups), " as random effect", if (length(groups) > 1) "s"
  )
  report::as.report_random(text, summary = text, ...)
}


#' @rdname easystats-report-bmmfit
#' @exportS3Method report::report_priors
report_priors.bmmfit <- function(x, ...) {
  text <- prior_report_text(prior_info(x))
  report::as.report_priors(text, summary = sub("(?<=\\.)\\s.*$", "", text, perl = TRUE))
}


# report 0.6.4 pairs the sentences with the R-hat values by position, but the
# values come sorted by name, so they land on the wrong parameter; here they
# are matched by name. A constant prior alone does not make a coefficient fixed:
# brms shifts a constant intercept by the predictor means, so the draws decide
#' @rdname easystats-report-bmmfit
#' @exportS3Method report::report_parameters
report_parameters.bmmfit <- function(x, include_intercept = TRUE, include_diagnostic = TRUE, ...) {
  # NextMethod() would pass a positional include_diagnostic on a second time
  brms_method <- utils::getS3method("report_parameters", "brmsfit", envir = asNamespace("report"))
  out <- brms_method(x, include_diagnostic = FALSE, ...)
  estimates <- as.data.frame(attr(out, "parameters"))
  priors <- insight::get_priors(x)
  fixed <- estimates$Parameter %in% priors$Parameter[priors$Distribution == "constant"] &
    estimates$CI_low == estimates$CI_high
  rhat <- brms::rhat(x)[estimates$Parameter]
  convergence <- ifelse(
    rhat <= 1.01,
    "The estimation successfully converged",
    "However, the estimation might not have successfully converged"
  )
  convergence <- ifelse(
    is.na(rhat),
    ". R-hat could not be computed",
    paste0(". ", convergence, " (Rhat = ", format_rhat(rhat), ")")
  )
  describe <- function(text) {
    name <- sub("^The effect of ", "", sub(" \\(Median = .*$", "", text))
    text[] <- ifelse(
      fixed,
      paste0(name, " was fixed to ", insight::format_value(estimates$Median), " and not estimated"),
      if (include_diagnostic) paste0(text, convergence) else text
    )
    text
  }
  attr(out, "summary") <- describe(attr(out, "summary"))
  describe(out)
}


# the info attribute of report's parameter method holds the SEXIT explanation;
# the sentence report adds to it gives thresholds for R-hat and ESS with their
# references, while bmm reports the fit's own numbers and leaves the verdict to
# the reader (#432)
#' @rdname easystats-report-bmmfit
#' @exportS3Method report::report_info
report_info.bmmfit <- function(x, parameters = NULL, include_diagnostic = TRUE, ...) {
  if (is.null(parameters)) {
    parameters <- report::report_parameters(x, ...)
  }
  info <- attr(parameters, "info")
  if (include_diagnostic) {
    info <- paste(info, report_convergence(x, format = "text"))
  }
  report::as.report_info(info)
}


# ELPD comes with LOOIC; "all" and "common" ask for no index by name
#' @rdname easystats-report-bmmfit
#' @exportS3Method performance::model_performance
model_performance.bmmfit <- function(model, metrics = c("LOOIC", "WAIC"), verbose = TRUE, ...) {
  metrics_given <- !missing(metrics)
  defined <- c("LOOIC", "WAIC")
  requested <- sub("^ELPD$", "LOOIC", toupper(metrics))
  undefined <- unique(metrics[!requested %in% c(defined, "ALL", "COMMON")])
  if (length(undefined) && verbose) {
    message2(
      "{collapse_and(undefined)} {if (length(undefined) > 1) 'are' else 'is'} \\
      not defined for bmm models and left out."
    )
  }
  kept <- intersect(requested, defined)
  # NextMethod() forwards the arguments of the call with the current values of
  # the formals: a metrics that was given keeps its position, while adding it by
  # name would shift a positional metrics into verbose; a metrics that was not
  # given is not forwarded at all, and the method for brms fits would use its
  # own default ("all"), so it is added by name
  metrics <- if (length(kept)) kept else defined
  if (metrics_given) NextMethod() else NextMethod(metrics = metrics)
}
