#' The specification of a measurement model
#'
#' @description `model_spec()` returns everything bmm states about a model in
#'   one list of plain R data: its name and version, its parameters with their
#'   links and fixed values, the default priors, the ranges initial values are
#'   drawn from, the data columns it reads, and the names of its density and
#'   generator functions. Packages that build on bmm read a model here, not
#'   from the fields of the model object.
#'
#' @param x A `bmmodel` object, such as `sdm(resp_error = "y")`, or a `bmmfit`
#'   object returned by [bmm()].
#' @param ... Unused.
#'
#' @return A list of class `bmm_model_spec` with these elements, in this order:
#'   \describe{
#'     \item{`name`}{The model's name, for display.}
#'     \item{`model`}{The name of the model's constructor, as [bmm_models()]
#'       lists it, such as `"mixture2p"`. With `package` and `version` it
#'       identifies the model. `NA` for a model that no loaded package has
#'       registered (see [register_bmm_model()]).}
#'     \item{`package`}{The package that defines the model: `"bmm"` for the
#'       models bmm ships, else the package that registered it. A fit keeps
#'       the package it was made with, also when that package is not loaded.
#'       `NA` for a model that no loaded package has registered.}
#'     \item{`version`}{The model's version, such as `"3par"` for [ezdm()], or
#'       `NA` for a model without versions. This is not the version of bmm.}
#'     \item{`domain`, `task`}{The research domains and the tasks the model is
#'       for, as listed by [bmm_models()].}
#'     \item{`citation`}{The references for the model, one per element.}
#'     \item{`parameters`}{A data frame with one row per parameter and the
#'       columns `parameter`, `description`, `link` (the link function, see
#'       [link_transform()]), `fixed` (logical), `value` (the value of a fixed
#'       parameter on the link scale, else `NA`), `alternative_group` (the
#'       parameters of which a formula may use only one, joined by `"|"`, such
#'       as `"criterion|bias"`, else `NA`) and `softmax` (`TRUE` for mixture
#'       weights that are transformed together through a softmax, whose
#'       `link` then does not apply on its own). For [m3()] with
#'       `version = "custom"` the formula defines the parameters, and each
#'       needs a link: the specification of the constructor lists `b` and the
#'       parameters named in `links`, with `description` `NA`, and the
#'       specification of a fit lists every parameter of its formula. A model with variable
#'       precision ([mixture2p()], [mixture3p()] or [imm()] with
#'       `variable_precision = TRUE`) is recognised by `tau` among its
#'       parameters; `variable_precision` and `vp_nodes` are not items of the
#'       specification.}
#'     \item{`default_priors`}{A data frame with the columns `parameter`,
#'       `main`, `effects` and `sd`: the default prior on a parameter's
#'       intercept, on its other regression coefficients, and on its random
#'       effect standard deviations, as Stan strings.}
#'     \item{`init_ranges`}{A data frame with the columns `parameter`, `lower`
#'       and `upper`: the range initial values are drawn from, on the native
#'       scale (softmax weights on the sampling scale). It has no rows for
#'       models that build their initial values otherwise ([m3()], [mpt()]).}
#'     \item{`resp_vars`, `other_vars`}{Named lists of the arguments of the
#'       model's constructor, as the model was created with them: the
#'       response variables, and the other variables and settings. Values the
#'       constructor stores beyond its arguments are not listed. Expressions
#'       in them, such as the branches of [mpt()] trees, are given as
#'       strings.}
#'     \item{`data_columns`}{A data frame with the columns `argument`,
#'       `role` and `regex`: what the data column named by each argument of the
#'       constructor must hold, and whether the argument holds a regular
#'       expression for the names of several columns rather than the names
#'       themselves (`regex = TRUE` in [mixture3p()] or [imm()]). In the
#'       specification of a fit `regex` is always `FALSE`: `other_vars` then
#'       holds the names of the matched columns.}
#'     \item{`trial_level`}{`TRUE` when each row of the data is one trial,
#'       `FALSE` when a row holds counts or summaries of several trials, as in
#'       [m3()], [ezdm()], or [sdt_yn()] with `n_trials`. `NA` where bmm cannot
#'       know: a model of another package that does not state it, and a fit
#'       whose model no installed constructor of bmm has any more.}
#'     \item{`functions`}{A list with the names of the model's exported
#'       `density` and `generator` (random generation) functions, such as
#'       `"dsdm"` and `"rsdm"`; `NA` where a model has none.}
#'     \item{`contract_version`}{The version of this specification, `"0.9"`
#'       until bmm 1.6.0 fixes it as `"1.0"`.}
#'   }
#'   For a `bmmfit` the list ends with one more element, `bmm_version`: the
#'   version of bmm the model was fitted with. Its `name`, `domain` and `task`
#'   are those of the installed bmm (the vocabulary of [bmm_models()]); the
#'   rest is what the fit was built with.
#'
#'   Every element is a character, logical or numeric vector, a data frame, or
#'   a list of these, so the list converts to JSON as it is. `citation`,
#'   `domain`, `task` and the entries of `resp_vars` and `other_vars` are
#'   vectors, which `auto_unbox = TRUE` writes as a single value when they
#'   have one element and as an array otherwise. An `NA` in a data frame row
#'   drops the key unless `na = "null"` is given. Use
#'   `jsonlite::toJSON(spec, auto_unbox = TRUE, na = "null")`.
#'
#' @section Stability: The specification is the stable surface of a bmm model
#'   for other packages (decision record 0005, "The model contract for
#'   companion and extension packages"): "The contract is exactly what
#'   `model_spec()` returns." and "The lifecycle rules apply to these items as
#'   they apply to exported functions. Reading the model object with `$`, its
#'   attributes, and internal functions stay outside the contract." A change
#'   to an element is announced in the NEWS under "Companion packages" before
#'   the release that makes it. Fields of a `bmmodel` object that
#'   `model_spec()` does not return can change in any release.
#'
#'   A prior names a parameter listed in `parameters` with
#'   `dpar = "<parameter>"`, as in `brms::set_prior("normal(2, 1)", class =
#'   "Intercept", dpar = "kappa")`, in every model. brms makes some parameters
#'   distributional and others non-linear, depending on the model and its
#'   data layout; [bmm()] moves the prior to the parameter either way, so a
#'   package that writes priors needs no table of which is which. The one
#'   exception is a member of a `simplex` group of [mpt()]: its prior goes on
#'   its `<member>raw` parameter, which `parameters` also lists, and the last
#'   member of a group, which is derived as 1 minus the others, takes no prior.
#'   An intercept is named with `class = "Intercept"`, which [bmm()] moves to
#'   the coefficient where brms keeps the intercept there; `class = "b"` names
#'   the coefficients of predictors, and with them the intercept where brms
#'   keeps it as a coefficient, unless the intercept has a prior of its own.
#'   [bmm()], [stancode()] and [update()] move the prior; [standata()] does
#'   not, and can stop on it. The promise covers
#'   `dpar =`; `nlpar =` warns as deprecated for [mixture2p()], [mixture3p()]
#'   and [imm()], whose parameters have been distributional since bmm 1.5.0.
#'
#' @family model information
#' @export
#'
#' @examples
#' spec <- model_spec(sdt_yn(response = "n_old", stimulus = "stimulus", n_trials = "n_trials"))
#' spec
#' spec$default_priors
#' spec$functions
#'
#' # mixture weights transformed together through a softmax
#' model_spec(mixture3p(resp_error = "y", nt_features = "nt", set_size = 4))$parameters
model_spec <- function(x, ...) {
  UseMethod("model_spec")
}

#' @rdname model_spec
#' @export
model_spec.bmmodel <- function(x, ...) {
  # bmm's constructors state "NA" for a model without versions; a constructor of
  # another package may leave the field out, and need not take `version`
  if (all(x$version %in% c("NA", ""))) x$version <- NA_character_
  structure(
    list(
      name = x$name,
      model = model_name(x),
      package = model_package(model_name(x)),
      version = x$version,
      domain = x$domain,
      task = x$task,
      citation = as.character(x$citation),
      parameters = spec_parameters(x),
      default_priors = spec_default_priors(x$default_priors),
      init_ranges = spec_init_ranges(x$init_ranges, names(x$parameters)),
      resp_vars = plain_data(named_list(x$resp_vars)),
      other_vars = plain_data(named_list(spec_other_vars(x))),
      data_columns = spec_data_columns(x),
      # models that take both layouts keep the choice in other_vars; NA where a
      # model states neither
      trial_level = x$trial_level %||% x$other_vars$trial_level %||% NA,
      functions = list(
        density = x$functions$density %||% NA_character_,
        generator = x$functions$generator %||% NA_character_
      ),
      contract_version = "0.9"
    ),
    class = c("bmm_model_spec", "list")
  )
}

#' @rdname model_spec
#' @export
model_spec.bmmfit <- function(x, ...) {
  model <- restructure(x)$bmm$model
  current <- current_constructor(model)
  # name, domain and task are bmm's vocabulary (#554), not a property of the
  # fit; fits made before bmm 1.5.0 carry a model object without `functions`
  # and `trial_level`. A current constructor without the field is a model that
  # takes counts and trial rows, and a fit without the marker was made before
  # trial rows existed; without a current constructor the layout is unknown.
  if (!is.null(current)) {
    model[c("name", "domain", "task")] <- current[c("name", "domain", "task")]
  }
  model$functions <- model$functions %||% current$functions
  model$trial_level <- model$trial_level %||% model$other_vars$trial_level %||%
    (if (is.null(current)) NA else current$trial_level %||% FALSE)
  # the links of a custom m3 may name a parameter its formula does not use;
  # check_model() has settled the parameters of a fit
  model$links <- model$links[intersect(names(model$links), names(model$parameters))]
  spec <- model_spec(model)
  # fits made before bmm 1.6.0 store no package
  spec$package <- x$bmm$package %||% spec$package
  spec$bmm_version <- as.character(x$version$bmm)
  spec
}

#' @export
print.bmm_model_spec <- function(x, ...) {
  cat(
    x$name, "\n",
    "Package: ", x$package, "\n",
    "Version: ", if (is.na(x$version)) "none" else x$version, "\n",
    "Parameters:\n",
    sep = ""
  )
  print(x$parameters[c("parameter", "link", "fixed", "value", "alternative_group")], row.names = FALSE)
  cat("Use `$` for the default priors, initial value ranges, data columns and functions.\n")
  invisible(x)
}

spec_parameters <- function(model) {
  pars <- names(model$parameters) %||% character(0)
  # a custom m3 takes its parameters from the formula, and check_model() refuses
  # one without a link, so before a fit its links name them
  if (inherits(model, "m3_custom")) pars <- union(pars, names(model$links))
  fixed <- pars %in% names(model$fixed_parameters)
  value <- rep(NA_real_, length(pars))
  value[fixed] <- vapply(model$fixed_parameters[pars[fixed]], as.numeric, numeric(1))
  groups <- vapply(model$alternative_parameters, paste, "", collapse = "|")
  data.frame(
    parameter = pars,
    description = vapply(pars, function(par) model$parameters[[par]] %||% NA_character_, "",
                         USE.NAMES = FALSE),
    link = vapply(pars, function(par) model$links[[par]] %||% "identity", "", USE.NAMES = FALSE),
    fixed = fixed,
    value = value,
    alternative_group = vapply(pars, function(par) {
      groups[vapply(model$alternative_parameters, function(group) par %in% group, TRUE)][1]
    }, "", USE.NAMES = FALSE),
    softmax = vapply(pars, .is_softmax_param, TRUE, model = model, USE.NAMES = FALSE)
  )
}

spec_default_priors <- function(priors) {
  component <- function(name) {
    vapply(priors, function(prior) prior[[name]] %||% NA_character_, "", USE.NAMES = FALSE)
  }
  data.frame(
    parameter = names(priors) %||% character(0),
    main = component("main"),
    effects = component("effects"),
    sd = component("sd")
  )
}

# `mu` of the response-time models has an init range but is brms plumbing,
# not a declared parameter
spec_init_ranges <- function(ranges, pars) {
  ranges <- ranges[intersect(names(ranges), pars)]
  data.frame(
    parameter = names(ranges) %||% character(0),
    lower = vapply(ranges, `[`, 0, 1, USE.NAMES = FALSE),
    upper = vapply(ranges, `[`, 0, 2, USE.NAMES = FALSE)
  )
}

# constructors store bookkeeping next to their arguments (mpt() its indicators,
# sdt_cdp() integer codes); only the arguments are contract items. A model that
# is not registered has no constructor here, so its entries are kept as stored.
spec_other_vars <- function(model) {
  name <- model_name(model)
  if (is.na(name)) {
    model$other_vars
  } else {
    model$other_vars[intersect(names(model$other_vars), names(formals(get_model2(name))))]
  }
}

# a model registered by another package has no row in data_column_roles
spec_data_columns <- function(model) {
  name <- model_name(model)
  roles <- if (is.na(name)) NULL else column_roles(name, model$version)
  roles <- roles[!is.na(roles)]
  data.frame(
    argument = names(roles) %||% character(0),
    role = unname(roles) %||% character(0),
    # check_data() replaces the patterns by the names of the matched columns, so
    # the model of a fit has none left
    regex = isTRUE(attr(model, "regex")) & !isTRUE(attr(model, "regex_applied")) &
      names(roles) %in% attr(model, "regex_vars")
  )
}

# an empty named list is a JSON object, as a filled one is; list() would be an
# array
named_list <- function(x) {
  if (length(x) == 0) setNames(list(), character(0)) else x
}

# the arguments of a model can hold classed lists and expressions, such as the
# branches of mpt() trees; jsonlite refuses the one and deparses neither
plain_data <- function(x) {
  if (is.list(x)) return(lapply(unclass(x), plain_data))
  if (is.language(x)) return(deparse1(x))
  x
}
