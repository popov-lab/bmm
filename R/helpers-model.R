#' @title Generic S3 method for configuring the model to be fit by brms
#' @description Called by bmm() to automatically construct the model
#'   formula, with its family, and any stanvars for the model specified by the
#'   user. Default priors are not built here but by [configure_prior()] from the
#'   model's `default_priors`; a model that needs priors beyond those defines
#'   its own `configure_prior.<model>()` method (e.g. `mpt`). It
#'   will call the appropriate configure_model.* functions based on the list of
#'   classes defined in the .model_* functions. Each model has one method, for
#'   its model class, or one per version class when the versions are configured
#'   differently (e.g. `imm`, `ezdm`, `cswald`).
#' @param model A model list object returned from check_model()
#' @param data The user supplied data.frame containing the data to be checked
#' @param formula The user supplied formula
#' @return A named list built with `nlist()`, containing:
#'
#'  - formula: An object of class `brmsformula`, the constructed model formula
#'   with the brms family attached as `formula$family`
#'  - data: the user supplied data.frame, preprocessed by check_data
#'  - stanvars: (optional) An object of class `stanvars`, when the model adds
#'   Stan code (a custom family, or Stan functions called from the formula).
#'   See [brms::custom_family()] and [brms::stanvar()] for more details.
#'
#' @details A bare bones configure_model.* method should look like this:
#'
#'  ``` r
#'  configure_model.newmodel <- function(model, data, formula) {
#'
#'     # preprocessing - e.g. extract arguments from data check, construct new variables
#'     <preprocessing code>
#'
#'     # construct the formula
#'     formula <- bmf2bf(model, formula)
#'
#'     # attach the family to the formula
#'     formula$family <- <code for new family>
#'
#'     # return the list (add stanvars when the model adds Stan code: a custom
#'     # family, or Stan functions called from the formula)
#'     nlist(formula, data)
#'  }
#'  ```
#' @examplesIf identical(Sys.getenv("BMM_EXAMPLES"), "true")
#' configure_model.mixture3p <- function(model, data, formula) {
#'   # the number of non-target covariates the family needs is fixed by the data
#'   n_nt <- attr(data, "max_set_size") - 1
#'
#'   formula <- bmf2bf(model, formula)
#'   formula$family <- .circmix_custom_family(
#'     model,
#'     family = "mixture3p_simple",
#'     weight_parameters = c("thetat", "thetant"),
#'     vint = TRUE, n_vreal = n_nt,
#'     log_lik = log_lik_mixture3p_simple,
#'     posterior_predict = posterior_predict_mixture3p_simple,
#'     posterior_epred = posterior_epred_mixture3p_simple
#'   )
#'
#'   nlist(
#'     formula, data,
#'     stanvars = .circmix_model_stanvars(
#'       model, formula$family, "mixture3p_functions.stan",
#'       vint = "ss", vreal = list(nt = n_nt)
#'     )
#'   )
#' }
#' @keywords internal developer
#' @export
configure_model <- function(model, data, formula) {
  UseMethod("configure_model")
}

############################################################################# !
# CHECK_MODEL methods                                                    ####
############################################################################# !

#' Generic S3 method for checking if the model is supported and model preprocessing
#'
#' In addition for validating the model, specific methods might add information
#' to the model object based on the provided data and formula
#'
#' @param model the model argument supplied by the user
#' @param data the data argument supplied by the user
#' @param formula the formula argument supplied by the user
#'
#' @return An object of type 'bmmodel'
#' @keywords internal developer
check_model <- function(model, data = NULL, formula = NULL) {
  UseMethod("check_model")
}

#' @export
check_model.default <- function(model, data = NULL, formula = NULL) {
  if (is.function(model)) {
    fun_name <- as.character(substitute(model))
    stopif(
      fun_name %in% model_names(),
      "Did you forget to provide the required arguments to the model function?
      See ?{fun_name} for details on properly specifying the model argument"
    )
  }

  stopif(
    is_bmmodel(model) && !is_supported_bmmodel(model),
    "The model of class {collapse_comma(class(model))} is not known to bmm. \\
    Load the package that defines it, e.g. with library(). A package that \\
    defines a model must register it with `register_bmm_model()` when it loads.

    {models_text()}"
  )
  stopif(
    !is_supported_bmmodel(model),
    "You provided an object of class {collapse_comma(class(model))} to the model argument.
    The model argument should be a `bmmodel` function.
    You can see the list of supported models by running `bmm_models()`

    {models_text()}"
  )
  model
}

#' @export
check_model.bmmodel <- function(model, data = NULL, formula = NULL) {
  model <- check_links(model)
  model <- replace_regex_variables(model, data)
  model <- update_model_fixed_parameters(model, formula)
  NextMethod("check_model")
}

# The model constructors forward `...` to their .model_*() internal, whose own
# `...` drops whatever matches none of its formals. `known` are the internal's
# formals the constructor leaves to `...`; R matches them there by unique
# prefix among those no exact name took, so `link =` reaches `links` and is not
# reported. Unnamed extras are reported because they land in whichever internal
# formal is next by position.
.check_constructor_dots <- function(dots, known = character()) {
  dot_names <- names(dots) %||% rep("", length(dots))
  named <- nzchar(dot_names)
  free <- setdiff(known, dot_names)
  prefix <- pmatch(dot_names, free, duplicates.ok = TRUE)
  unknown <- unique(dot_names[named & !dot_names %in% known & is.na(prefix)])
  if (length(unknown) == 0 && all(named)) {
    return(invisible())
  }
  constructor_fn <- sys.function(-1)
  call_head <- sys.call(-1)[[1]]
  head_name <- if (is.call(call_head) && deparse1(call_head[[1]]) %in% c("::", ":::")) call_head[[3]] else call_head
  is_named_head <- is.name(head_name) &&
    identical(get0(as.character(head_name), environment(constructor_fn), inherits = FALSE), constructor_fn)
  help_topic <- deparse1(call_head)
  constructor <- if (is_named_head) glue("{help_topic}()") else "this model constructor"
  env <- parent.frame()
  formal_names <- setdiff(names(formals(constructor_fn)), "...")
  supplied <- formal_names[!vapply(formal_names, function(name) {
    eval(call("missing", as.name(name)), env)
  }, logical(1))]
  candidates <- setdiff(c(formal_names, known), c(supplied, dot_names, free[prefix[!is.na(prefix)]]))
  suggestions <- vapply(unknown, function(name) {
    close <- candidates[utils::adist(name, candidates)[1, ] <= min(2, nchar(name) %/% 2)]
    if (length(close) == 1) glue(" Did you mean `{close}`?", .trim = FALSE) else ""
  }, character(1))
  n_unnamed <- sum(!named)
  msg <- c(
    glue("`{unknown}` is not an argument of {constructor}.{suggestions}"),
    if (n_unnamed > 0) glue(
      "{if (is_named_head) constructor else 'This model constructor'} takes further ",
      "arguments by name only; it was given ",
      "{n_unnamed} unnamed argument{if (n_unnamed > 1) 's' else ''}."
    ),
    if (is_named_head) paste0("See ?", help_topic, " for its arguments.")
  )
  stop2("{paste(msg, collapse = '\n')}")
}

# check if the user has provided a regular expression for any model variables and
# replace the regular expression with the actual variables
replace_regex_variables <- function(model, data) {
  regex <- isTRUE(attr(model, "regex"))
  regex_vars <- attr(model, "regex_vars")

  # check if the regex transformation has already been applied (e.g., if
  # updating a previously fit model)
  regex_applied <- isTRUE(attr(model, "regex_applied"))
  if (regex_applied || !regex || length(regex_vars) == 0) {
    return(model)
  }

  data_cols <- names(data)
  # save original user-provided variables
  user_vars <- c(model$resp_vars, model$other_vars)
  attr(model, "user_vars") <- user_vars

  for (var in regex_vars) {
    var_type <- if (var %in% names(model$other_vars)) "other_vars" else "resp_vars"
    model[[var_type]][[var]] <- get_variables(model[[var_type]][[var]], data_cols, regex)
  }

  attr(model, "regex_applied") <- regex
  model
}

# if the user has provided a constant in the bmmformula, add that info to the
# model object; if they have predicted a parameter that is constant by default,
# remove it from the model object
update_model_fixed_parameters <- function(model, formula) {
  # check_formula() renames deprecated parameters only after this step, so a
  # formula for the old name has to free or fix the new one here
  pars <- names(formula)
  old <- pars %in% names(model$deprecated_parameters)
  pars[old] <- unlist(model$deprecated_parameters[pars[old]], use.names = FALSE)
  constants <- pars[is_constant(formula)]
  free <- pars[!is_constant(formula)]
  # add new constants to the model object
  if (length(constants) > 0) {
    model$fixed_parameters[constants] <- strip_attributes(
      formula[is_constant(formula)],
      protect = "names",
      recursive = TRUE
    )
  }
  overwrite <- intersect(names(model$fixed_parameters), free)
  if (length(overwrite) > 0) {
    model$fixed_parameters[overwrite] <- NULL
  }
  model
}

############################################################################# !
# LINKS                                                                  ####
############################################################################# !

# The links bmm can apply, with the range each one confines its parameter to on
# the native scale. A link is the model's statement about where the parameter
# lives, which is why widening that range is worth a warning: the sampler is
# then free to propose values the likelihood is not defined for, and the
# default priors, which are written on the link scale, no longer imply the same
# range. Keep in sync with link_transform().
.link_ranges <- list(
  identity = c(-Inf, Inf),
  log = c(0, Inf),
  softplus = c(0, Inf),
  # sqrt admits exactly 0, which log does not (link_transform(0, "sqrt",
  # inverse = TRUE) is 0). The bound below is the closure of that range, so a
  # log -> sqrt swap does not warn; a single point is not a sampling hazard.
  sqrt = c(0, Inf),
  # 1/eta on an unbounded linear predictor is negative for every eta < 0
  inverse = c(-Inf, Inf),
  log1p = c(-1, Inf),
  logm1 = c(1, Inf),
  logit = c(0, 1),
  probit = c(0, 1),
  cloglog = c(0, 1),
  loglog = c(0, 1),
  softmax = c(0, 1),
  tan_half = c(-pi, pi)
)

# The parameters whose link a model passes on to the fit. Models that build
# their family from fixed links override this with character(0), so that
# setting one is refused rather than silently applied to print(), the initial
# values and the prior scale while the sampler keeps the default. NULL means
# the model has no closed set of parameters (m3), so no name can be refused.
# The methods are named for the model rather than for `bmmodel`, which comes
# first in every class vector and would shadow them.
settable_links <- function(model) {
  UseMethod("settable_links")
}

#' @exportS3Method
settable_links.default <- function(model) {
  names(model$links)
}

# The link functions a model can carry through to its likelihood. .link_ranges
# is the wider vocabulary of links bmm knows a range for, including the ones a
# model may declare as its own default but a user cannot ask for: brms writes
# no inverse-link code for loglog or softmax, so a custom family built with
# either dies in stancode() with "argument is of length zero". Models that
# apply their links themselves rather than through a brms family override this.
settable_link_functions <- function(model) {
  UseMethod("settable_link_functions")
}

#' @exportS3Method
settable_link_functions.default <- function(model) {
  setdiff(names(.link_ranges), c("loglog", "softmax"))
}

# Assign user-supplied links onto the model's defaults. A name-indexed
# assignment appends an unrecognized name instead of refusing it, so a typo
# used to advertise a parameter the model does not have while the link the user
# meant was never applied (#420). Every constructor assigns through here.
set_links <- function(out, links) {
  attr(out, "links_default") <- out$links
  attr(out, "links_checked") <- out$links
  if (length(links) == 0) {
    return(out)
  }
  links <- validate_links(links, out)
  out$links[names(links)] <- links
  attr(out, "links_checked") <- out$links
  out
}

# Links can also reach a model after construction -- `model$links <- list(...)`
# is the documented idiom for m3 -- so the pipeline re-checks whatever differs
# from the state set_links() last signed off on. Diffing against `links_default`
# instead would re-validate the user's constructor argument and warn a second
# time. Parameters in `links_fixed` are excluded because the pipeline sets those
# itself (see resolve_fixed_links). A model that never went through set_links()
# -- a custom m3, a fit from an older bmm -- carries no attribute and is left
# alone; for a custom m3 the missing-links check in check_model.m3_custom is
# what catches a garbage list.
check_links <- function(model) {
  default <- attr(model, "links_default")
  if (is.null(default)) {
    return(model)
  }
  checked <- attr(model, "links_checked") %||% default
  pars <- setdiff(names(model$links), names(model$links_fixed))
  changed <- pars[!vapply(pars, function(p) {
    identical(model$links[[p]], checked[[p]])
  }, logical(1))]
  if (length(changed) == 0) {
    return(model)
  }
  # validated against the links the model declared, so that a target the user
  # just added is not offered back as settable
  declared <- model
  declared$links <- default
  links <- validate_links(model$links[changed], declared)
  model$links[setdiff(changed, names(links))] <- NULL
  model$links[names(links)] <- links
  model
}

# One set of rules for every path by which a link reaches a model: the name
# identifies a parameter (a single typo is repaired, with a warning), the model
# can pass the link on to the fit, the link is one bmm implements, and a link
# whose range is wider than the declared one is a sampling hazard rather than
# an error.
validate_links <- function(links, model) {
  stopif(
    !is_namedlist(links) ||
      !all(vapply(links, function(l) is.character(l) && length(l) == 1, logical(1))),
    'The `links` argument must be a named list of link functions, \\
     e.g. links = list(kappa = "log")'
  )
  defaults <- attr(model, "links_default") %||% model$links
  settable <- settable_links(model)
  # a model built by use_model_template() is not in bmm_models() yet
  model_name <- c(
    intersect(class(model), model_names()),
    class(model)[2]
  )[1]
  given <- names(links)
  # a link named after a parameter's old name goes to the new one
  renames <- model$deprecated_parameters
  old <- given %in% names(renames)
  if (any(old)) {
    new_names <- unlist(renames[given[old]], use.names = FALSE)
    link_values <- unlist(links[old], use.names = FALSE)
    warn_deprecated(
      what = glue('links = list({given[old]} = "{link_values}")'),
      with = glue('links = list({new_names} = "{link_values}")'),
      since = model$dpar_since
    )
    given[old] <- new_names
    names(links) <- given
  }

  if (!is.null(settable)) {
    known <- unique(c(names(model$parameters), names(defaults)))
    names(links) <- vapply(given, match_link_target, character(1), known = known)
    unmatched <- given[is.na(names(links))]
    stopif(
      length(unmatched) > 0,
      "Unrecognized link target(s): {collapse_comma(unmatched)}. \\
       {model_name}() takes links for {collapse_comma(known)}"
    )
    duplicates <- given[names(links) %in% names(links)[duplicated(names(links))]]
    stopif(
      anyDuplicated(names(links)) > 0,
      "Several entries of `links` name the same parameter: \\
       {collapse_comma(duplicates)}"
    )
  }

  # a repair is reported before anything is refused, so that a user whose typo
  # resolved to a parameter they cannot set learns both halves of what happened
  repaired <- names(links) != given
  warnif(
    any(repaired),
    "Link target(s) {collapse_comma(given[repaired])} read as \\
     {collapse_comma(names(links)[repaired])}. Check the spelling of your \\
     `links` argument"
  )

  # naming the link the model already uses asks for no change, so it is a no-op
  # and neither the refusals below nor the allow-list applies to it
  asked <- names(links)[!vapply(names(links), function(p) {
    identical(links[[p]], defaults[[p]])
  }, logical(1))]

  if (!is.null(settable)) {
    settable_str <- if (length(settable) > 0) {
      glue("Links can be set for {collapse_comma(settable)}")
    } else {
      glue("No link of {model_name}() can be set")
    }
    scaling <- setdiff(asked, names(defaults))
    stopif(
      length(scaling) > 0,
      "{collapse_comma(scaling)} has no link in {model_name}(): the parameter \\
       is fixed for scaling. {settable_str}"
    )
    fixed <- setdiff(setdiff(asked, settable), scaling)
    stopif(
      length(fixed) > 0,
      "The link of {collapse_comma(fixed)} cannot be changed in {model_name}(): \\
       the model is written around {summarise_links(defaults[fixed])} -- its \\
       likelihood, the values it fixes, or both are expressed on that scale -- \\
       so another link would not give the parameter the meaning \\
       {model_name}() documents for it. {settable_str}"
    )
  }

  offered <- settable_link_functions(model)
  unsupported <- setdiff(unlist(links[asked]), offered)
  stopif(
    length(unsupported) > 0,
    "Unknown link function(s): {collapse_comma(unsupported)}. \\
     {model_name}() takes {collapse_comma(offered)}"
  )

  warn_link_range(links, defaults)
  links
}

# "kapa" is not a prefix of "kappa", so R's partial matching does not see it,
# but a single edit does. A repair must be unique: imm's a, c and s are each
# one edit apart, so a typo among them identifies no parameter.
match_link_target <- function(name, known) {
  if (name %in% known) {
    return(name)
  }
  hit <- known[startsWith(known, name)]
  if (length(hit) != 1) {
    distance <- utils::adist(name, known, ignore.case = TRUE)[1, ]
    hit <- known[distance == min(distance) & distance <= 1]
  }
  if (length(hit) == 1) hit else NA_character_
}

# A link that admits values the default one excludes (log -> identity for a
# positive parameter) is legal -- it is how a parameter is freed from a bound
# the model assumes by default -- but the likelihood is written for the default
# range, so it is flagged.
warn_link_range <- function(links, defaults) {
  pars <- intersect(names(links), names(defaults))
  wider <- vapply(pars, function(p) {
    given <- .link_ranges[[links[[p]]]]
    default <- .link_ranges[[defaults[[p]]]]
    if (is.null(given) || is.null(default)) {
      return(FALSE)
    }
    given[1] < default[1] || given[2] > default[2]
  }, logical(1))
  warnif(
    any(wider),
    "The link(s) {summarise_links(links[pars[wider]])} allow values that the \\
     model's default {summarise_links(defaults[pars[wider]])} exclude. \\
     Sampling a bounded parameter on a wider scale can push the likelihood out \\
     of its domain, so check that your priors keep \\
     {collapse_comma(pars[wider])} in range"
  )
}

# kept central rather than as a field in each model constructor so the console
# annotations stay short, uniform and reviewable in one place. A model added
# since declares its own with a response_annotations.<model> method in its
# file, so that adding it touches no shared file
response_annotations <- function(model) {
  UseMethod("response_annotations")
}

#' @exportS3Method
response_annotations.default <- function(model) {
  if (inherits(model, "circular")) {
    return(list(resp_error = "radians in [-pi, pi]"))
  }
  if (inherits(model, "ddm") || inherits(model, "cswald")) {
    return(list(
      rt = "seconds",
      response = "0/1 or logical; 1 = upper boundary"
    ))
  }
  if (inherits(model, "ezdm")) {
    return(list(
      mean_rt = "seconds",
      var_rt = "seconds^2",
      n_upper = "count of upper-boundary responses"
    ))
  }
  if (inherits(model, "mpt") && is_trial_level(model)) {
    return(list(
      resp_cats = glue("one per trial, named in column '{model$other_vars$response}'"),
      response = "the response category of each trial"
    ))
  }
  if (inherits(model, "m3") || inherits(model, "mpt")) {
    return(list(resp_cats = "counts per response category"))
  }
  if (inherits(model, "sdt_yn") && is_trial_level(model)) {
    return(list(response = "0/1 per trial; 1 = 'old'/'signal'"))
  }
  if (inherits(model, "sdt_yn")) {
    return(list(response = "count of 'old'/'signal' responses per cell"))
  }
  if (inherits(model, "sdt_mafc") && is_trial_level(model)) {
    return(list(response = "0/1 per trial; 1 = correct"))
  }
  if (inherits(model, "sdt_rating") && is_trial_level(model)) {
    return(list(response = glue("rating per trial, 1 to {model$other_vars$n_ratings}")))
  }
  if (inherits(model, "sdt_ranking") && is_trial_level(model)) {
    return(list(response = "rank of the target per trial; 1 = ranked first"))
  }
  if (inherits(model, "sdt_cdp") && is_trial_level(model)) {
    return(list(judgment = "'new', 'know', 'remember' or 'guess' per trial",
                confidence = "confidence per trial, on the unified scale"))
  }
  if (inherits(model, "psychometric_function")) {
    response <- if (is.null(model$other_vars$n_trials)) {
      "0/1 or logical per trial"
    } else {
      "count of positive responses per row"
    }
    return(list(response = response))
  }
  list()
}

#' @export
print.bmmodel <- function(x, ...) {
  cat(construct_model_call(x), "\n")
  annotations <- response_annotations(x)
  resp_str <- sapply(names(x$resp_vars), function(var) {
    annot <- annotations[[var]]
    paste0(
      var, " = ", paste(x$resp_vars[[var]], collapse = ", "),
      if (!is.null(annot)) paste0(" (", annot, ")")
    )
  })
  cat("Response:  ", paste(resp_str, collapse = "\n            "), "\n")
  cat("Parameters:", paste(names(x$parameters), collapse = ", "), "\n")
  if (length(x$links) > 0) {
    cat("Links:     ", summarise_links(x$links), "\n")
  }
  if (length(x$fixed_parameters) > 0) {
    fixed_str <- paste(
      names(x$fixed_parameters), "=", x$fixed_parameters,
      collapse = ", "
    )
    cat("Fixed:     ", fixed_str, "\n")
  }
  print_model_details(x)
  cat("Use parameter_info() for parameter descriptions, links and fixed values.\n")
  invisible(x)
}

# print.bmmodel dispatches before any model-specific print method (classes
# are ordered general to specific), so model-specific lines are added here

#' Generic S3 method for model-specific lines in `print()` of a model
#'
#' Called by `print()` on a `bmmodel` after the lines all models share and
#' before the closing pointer to [parameter_info()]. The default method prints
#' nothing.
#'
#' @param model A `bmmodel` object
#' @param ... Unused
#'
#' @return Called for its printed output; returns `NULL` invisibly
#' @keywords internal developer
#' @export
print_model_details <- function(model, ...) {
  UseMethod("print_model_details")
}

#' @export
print_model_details.default <- function(model, ...) {
  invisible(NULL)
}


############################################################################# !
# HELPER FUNCTIONS                                                       ####
############################################################################# !

# the vocabularies of the `task` and `domain` fields of the model constructors;
# both fields take one or more of these values. A model is listed under each of
# its tasks, in this order. A task outside the vocabulary (a model registered by
# another package) prints as its own group after these, so a model never
# disappears from the list
model_tasks <- c(
  "Continuous reproduction",
  "Categorical recall and n-AFC decisions",
  "Detection, recognition and confidence judgments",
  "Choices and response times"
)

model_domains <- c(
  "Working memory", "Long-term memory", "Perception", "Decision making", "Reasoning"
)

model_registry <- function(models = model_names(),
                           specs = lapply(models, function(m) get_model(m)())) {
  tasks <- lapply(specs, function(spec) if (length(spec$task) == 0) "" else spec$task)
  registry <- data.frame(
    model = rep(models, lengths(tasks)),
    name = rep(vapply(specs, `[[`, "", "name"), lengths(tasks)),
    group = sub("^$", "Other models", unlist(tasks)),
    package = rep(vapply(models, model_package, "", USE.NAMES = FALSE), lengths(tasks)),
    url = rep(vapply(models, model_url, "", USE.NAMES = FALSE), lengths(tasks))
  )
  group_levels <- c(model_tasks, setdiff(registry$group, model_tasks))
  registry[order(match(registry$group, group_levels), registry$model), ]
}

reference_url <- "https://venpopov.com/bmm/reference/"

# NA for a registered model without a url, which is then listed without a link
model_url <- function(name) {
  entry <- registry_entry(name)
  if (is.null(entry)) paste0(reference_url, name, ".html") else entry$url %||% NA_character_
}

model_link <- function(model, url) {
  ifelse(is.na(url), glue("`{model}()`"), glue("[`{model}()`]({url})"))
}

format_model_list <- function(registry, style = "text", headers = TRUE) {
  blocks <- lapply(unique(registry$group), function(group) {
    rows <- registry[registry$group == group, ]
    header <- if (!headers) NULL else if (style == "md") glue("**{group}**") else group
    pkg <- ifelse(rows$package == "bmm", "", paste0(" (", rows$package, ")"))
    items <- if (style == "md") {
      glue("- {model_link(rows$model, rows$url)}{pkg}: {rows$name}")
    } else {
      glue("- {rows$model}(){pkg}: {rows$name}")
    }
    c(header, if (headers) "", items, "")
  })
  unlist(blocks)
}

# what each data argument of a constructor holds, for the model overview in the
# Get started article. Kept central for the same reason as
# response_annotations(); the `@param` text is too long for a table cell. A
# `<model>_<version>` entry replaces the model's entry for that version, and NA
# marks an argument that names no data column. A test requires an entry for
# every argument without a default; a model added since gives its labels with a
# model_column_roles.<model> method in its own file instead
data_column_roles <- list(
  cswald = c(
    rt = "response time in seconds",
    response = "choice, 0 = lower and 1 = upper boundary"
  ),
  ddm = c(
    rt = "response time in seconds",
    response = "choice, 0 = lower and 1 = upper boundary"
  ),
  ezdm = c(
    mean_rt = "mean response time in seconds",
    var_rt = "variance of the response times in seconds\u00b2",
    n_upper = "number of upper-boundary responses",
    n_trials = "number of trials"
  ),
  ezdm_4par = c(
    mean_rt = "mean response time in seconds, one column per boundary (upper, lower)",
    var_rt = "variance of the response times in seconds\u00b2, one column per boundary (upper, lower)",
    n_upper = "number of upper-boundary responses",
    n_trials = "number of trials"
  ),
  imm = c(
    resp_error = "response error relative to the target, in radians",
    nt_features = "non-target features relative to the target, in radians, one column per non-target",
    nt_distances = "distance of each non-target to the target, one column per non-target",
    set_size = "set size (a column, or one number)"
  ),
  imm_abc = c(
    resp_error = "response error relative to the target, in radians",
    nt_features = "non-target features relative to the target, in radians, one column per non-target",
    nt_distances = NA,
    set_size = "set size (a column, or one number)"
  ),
  m3 = c(
    resp_cats = "number of responses in each response category, one column per category",
    num_options = "number of candidates in each category (columns, or one number per category)"
  ),
  m3_ss = c(
    resp_cats = "number of responses in each of 3 categories, in the order correct, other list item, not-presented lure (one column each)",
    num_options = "number of candidates in each category (columns, or one number per category)"
  ),
  m3_cs = c(
    resp_cats = "number of responses in each of 5 categories, in the order correct, distractor close in context, other list item, other distractor, not-presented lure (one column each)",
    num_options = "number of candidates in each category (columns, or one number per category)"
  ),
  mixture2p = c(
    resp_error = "response error relative to the target, in radians"
  ),
  mixture2p_slot = c(
    resp_error = "response error relative to the target, in radians",
    set_size = "set size (a column, or one number)"
  ),
  mixture2p_slot_averaging = c(
    resp_error = "response error relative to the target, in radians",
    set_size = "set size (a column, or one number)"
  ),
  mixture3p = c(
    resp_error = "response error relative to the target, in radians",
    nt_features = "non-target features relative to the target, in radians, one column per non-target",
    set_size = "set size (a column, or one number)"
  ),
  mpt = c(
    trees = "number of responses in each response category, one column per category, named after the branches of the trees",
    tree_id = "the tree each row belongs to (models with several trees)",
    covariates = "numeric columns used in branch expressions, e.g. design-fixed guessing rates (optional)"
  ),
  sdm = c(
    resp_error = "response error relative to the target, in radians"
  ),
  psychometric_function = c(
    response = "0/1 response per trial, or the number of positive responses out of `n_trials`",
    intensity = "stimulus intensity",
    n_trials = "number of trials (optional; omit for one binary response per row)",
    guess = "guess rate per row, e.g. 1 / m in m-AFC (optional; or one number, or estimated)",
    lapse = "lapse rate per row (optional; or one number, or estimated)"
  ),
  sdt_cdp = c(
    response = "prefix of the count columns `new<k>`, `know<k>`, `remember<k>` and optionally `guess<k>`, one per confidence level (default: no prefix)",
    stimulus = "stimulus type, 0 = new and 1 = old",
    n_new = NA,
    n_old = NA
  ),
  sdt_mafc = c(
    response = "number of correct responses, or 1/0 for a correct/incorrect response on one trial",
    n_trials = "number of trials (left out for one row per trial)",
    m = "number of alternatives (a column, or one number)"
  ),
  sdt_ranking = c(
    response = "number of trials with the target at each rank, one column per rank, from rank 1 (most likely target) to rank `m`",
    m = "number of ranked items (a column, or one number)"
  ),
  sdt_rating = c(
    response = "number of responses in each rating category, one column per category, ordered from 'definitely noise' to 'definitely signal'",
    stimulus = "stimulus type, 0 = noise/new and 1 = signal/old"
  ),
  sdt_yn = c(
    response = "number of 'old'/'signal' responses, or 1/0 for an 'old'/'new' response on one trial",
    stimulus = "stimulus type, 0 = noise/new and 1 = signal/old",
    n_trials = "number of trials (left out for one row per trial)"
  )
)

model_versions <- function(model) {
  version <- formals(get_model2(model))$version
  if (is.null(version)) NA_character_ else eval(version)
}

column_roles <- function(model, version) {
  spec <- if (is.na(version)) get_model(model)() else get_model(model)(version = version)
  model_column_roles(spec) %||%
    data_column_roles[[paste0(model, "_", version)]] %||%
    data_column_roles[[model]]
}

# the column roles of one model version, as a data_column_roles entry; NULL
# defers to data_column_roles
model_column_roles <- function(model) {
  UseMethod("model_column_roles")
}

#' @exportS3Method
model_column_roles.default <- function(model) {
  NULL
}

format_data_columns <- function(roles) {
  roles <- roles[!is.na(roles)]
  paste0("`", names(roles), "`: ", roles, collapse = "<br>")
}

# the part of a parameter description before its first ": ", " = " or ". ",
# e.g. "Drift rate" from "Drift rate = Average rate of evidence accumulation"
parameter_label <- function(description) {
  sub("(: | = |\\. ).*$", "", description)
}

format_key_parameters <- function(spec) {
  estimated <- setdiff(names(spec$parameters), names(spec$fixed_parameters))
  fixed <- intersect(names(spec$fixed_parameters), names(spec$parameters))
  lines <- if (length(estimated) == 0) {
    "None by default: your formula defines them"
  } else {
    descriptions <- vapply(spec$parameters[estimated], as.character, "")
    c(
      # a custom version takes one parameter per response category from the
      # formula, next to the ones it always estimates
      if (identical(spec$version, "custom")) "One per response category: your formula defines them",
      paste0("`", estimated, "`: ", parameter_label(descriptions))
    )
  }
  if (length(fixed) > 0) {
    lines <- c(lines, paste0("Fixed by default: ", paste0("`", fixed, "`", collapse = ", ")))
  }
  paste(lines, collapse = "<br>")
}

# one row per model version, with the data columns it needs and the parameters
# it estimates; used for the tables of the Get started article
model_overview <- function(group = NULL) {
  registry <- model_registry()
  registry <- if (is.null(group)) {
    registry[!duplicated(registry$model), ]
  } else {
    registry[registry$group %in% group, ]
  }
  rows <- lapply(seq_len(nrow(registry)), function(i) {
    model <- registry$model[i]
    versions <- model_versions(model)
    specs <- lapply(versions, function(version) {
      if (is.na(version)) get_model(model)() else get_model(model)(version = version)
    })
    label <- model_link(model, registry$url[i])
    if (length(versions) > 1) {
      label <- glue("{label}, version `{versions}`")
    }
    data.frame(
      Model = paste0(label, "<br>", registry$name[i]),
      `Data columns` = vapply(versions, function(version) {
        format_data_columns(column_roles(model, version))
      }, "", USE.NAMES = FALSE),
      `Key parameters` = vapply(specs, format_key_parameters, ""),
      check.names = FALSE
    )
  })
  do.call(rbind, rows)
}

#' Measurement models available in `bmm`
#'
#' @details Printed, the result lists the models grouped by the task they are
#'   meant for, one line per model with its constructor and name. The
#'   groups are: continuous reproduction; categorical recall and n-AFC
#'   decisions; detection, recognition and confidence judgments; choices and
#'   response times. A model that fits several tasks, such as `mpt()`, is
#'   listed under each. Type `?modelname` (for example `?imm`) for the
#'   arguments of a model.
#'
#'   The list includes the models that other packages have registered in this
#'   session with [register_bmm_model()], each with the name of its package in
#'   parentheses. A registered model whose task is none of the four above is
#'   listed under its own task, after them.
#' @family model information
#' @return A character vector of model names with class `bmm_models`, which
#'   prints as the grouped list. Use it as a character vector in base R or
#'   dplyr, e.g. `"imm" %in% bmm_models()`; `as.character()` gives a plain one
#'   where a function refuses the class.
#' @export
#'
#' @examples
#' bmm_models()
#' "imm" %in% bmm_models()
bmm_models <- function() {
  structure(model_names(), class = "bmm_models")
}

#' @export
print.bmm_models <- function(x, ...) {
  # base functions such as sub() keep the class on vectors that are no longer
  # model names, so those print as what they are
  if (!all(x %in% model_names())) {
    print(unclass(x), ...)
    return(invisible(x))
  }
  cat(models_text(unclass(x)))
  invisible(x)
}

# vctrs refuses to combine an unknown class with character, so without these
# dplyr joins, binds, if_else() and assignment fail on a bmm_models() column
#' @exportS3Method vctrs::vec_ptype2 bmm_models.bmm_models
vec_ptype2.bmm_models.bmm_models <- function(x, y, ...) character()

#' @exportS3Method vctrs::vec_ptype2 bmm_models.character
vec_ptype2.bmm_models.character <- function(x, y, ...) character()

#' @exportS3Method vctrs::vec_ptype2 character.bmm_models
vec_ptype2.character.bmm_models <- function(x, y, ...) character()

#' @exportS3Method vctrs::vec_cast character.bmm_models
vec_cast.character.bmm_models <- function(x, to, ...) unclass(x)

#' @exportS3Method vctrs::vec_cast bmm_models.character
vec_cast.bmm_models.character <- function(x, to, ...) structure(x, class = "bmm_models")

#' @exportS3Method vctrs::vec_ptype2 bmm_models.factor
vec_ptype2.bmm_models.factor <- function(x, y, ...) character()

#' @exportS3Method vctrs::vec_ptype2 factor.bmm_models
vec_ptype2.factor.bmm_models <- function(x, y, ...) character()

#' @exportS3Method vctrs::vec_ptype2 bmm_models.ordered
vec_ptype2.bmm_models.ordered <- function(x, y, ...) character()

#' @exportS3Method vctrs::vec_ptype2 ordered.bmm_models
vec_ptype2.ordered.bmm_models <- function(x, y, ...) character()

# one string, not one per model, so it is not a format() method: tibble and
# print.data.frame call format() on columns and expect one string per element
models_text <- function(models = model_names()) {
  out <- paste(
    c(
      "The following models are supported:", "",
      format_model_list(model_registry(models), "text"),
      "Type `?modelname` to get information about a specific model, e.g. `?imm`", ""
    ),
    collapse = "\n"
  )
  gsub("`", " ", out)
}

# the registry behind bmm_models(), as plain names for internal lookups: the
# models bmm defines, then those other packages registered
model_names <- function() {
  c(bmm_builtin_models(), ls(.bmm_registry))
}

# bmm's own models are the `.model_*` constructors in its namespace. Code that
# reads a list kept in bmm's source per model (data_column_roles, the test
# providers) enumerates these, because a registered model has no entry there
bmm_builtin_models <- function() {
  sub("^\\.model_", "", lsp("bmm", pattern = "^\\.model_"))
}

# one entry per model another package registered, filled by
# register_bmm_model() when that package loads
.bmm_registry <- new.env(parent = emptyenv())

# NULL for bmm's own models, and for a name model_name() could not find, which
# update() can pass after sampling, when an error would lose the fit
registry_entry <- function(name) {
  if (!is.na(name)) get0(name, envir = .bmm_registry, inherits = FALSE)
}

# the package that defines a model: "bmm" for bmm's own models, NA for a name
# model_name() could not find, whose package is unknown
model_package <- function(name) {
  if (is.na(name)) NA_character_ else registry_entry(name)$package %||% "bmm"
}

# the name under which a model object is listed in bmm_models(), NA when it is
# not listed; the most specific class wins, so a versioned class such as
# "imm_full" never shadows it
model_name <- function(model) {
  intersect(rev(class(model)), model_names())[1]
}

#' Register a model defined in another package
#'
#' @description A package that defines a measurement model for `bmm` calls
#'   `register_bmm_model()` in its `.onLoad()` function. Once registered, the
#'   model appears in [bmm_models()], and [bmm()], [default_prior()],
#'   [stancode()], [standata()] and [bmm_data_check()] accept it. Every fit of
#'   the model records the package and its version.
#'
#'   The model's S3 methods (at least `configure_model()`) are registered in
#'   the package's own NAMESPACE file, e.g. `S3method(bmm::configure_model,
#'   mymodel)`.
#'
#'   A registration lasts until the R session ends, also when the package is
#'   unloaded. When a second package registers a name that is taken, the call
#'   stops, and with it the loading of that package.
#'
#' @param name The model name as [bmm_models()] lists it. The class vector of
#'   the model object must end in `name`, or in `name` followed by `_` and the
#'   model's version. The names and classes of bmm's own models, such as
#'   `"imm"`, `"imm_full"` or `"circular"`, cannot be registered.
#' @param constructor The internal constructor, by convention `.model_<name>()`.
#'   It must run without arguments and return a `bmmodel` object; `bmm` calls
#'   it that way to list the model. For a model with versions, `bmm` also calls
#'   it with `version = ` set to each of them.
#' @param alias The user-facing constructor, e.g. `mymodel()`. `bmm` reads its
#'   arguments: the default of `version`, a vector of strings written out as in
#'   `version = c("full", "simple")`, names the versions of the model, and
#'   [model_spec()] reports those `other_vars` of the model that are arguments
#'   here.
#' @param package The name of the package that defines the model.
#' @param version The package version recorded on every fit of the model, as
#'   `fit$version$<package>`. Defaults to the installed version of `package`;
#'   otherwise a version with at least two parts, such as `"0.1"`.
#' @param url Optional URL of the model's documentation, used for links in
#'   model listings.
#' @param overwrite Logical. A name that another package already registered is
#'   an error unless `overwrite = TRUE`.
#'
#' @section The model object: The object `constructor` returns is a list of
#'   class `c("bmmodel", ..., name)`. It needs these elements:
#'   \describe{
#'     \item{`name`}{The display name of the model, a string.}
#'     \item{`resp_vars`}{A named list of the response variables, each holding
#'       the name of a data column.}
#'     \item{`parameters`}{A named list with a description of each parameter.}
#'     \item{`default_priors`}{A named list with one list per parameter, which
#'       holds its `main`, `effects` and `sd` priors as Stan strings, as far as
#'       the model sets them. `list()` for a model without default priors.}
#'   }
#'   The elements `links`, `fixed_parameters`, `other_vars`, `init_ranges`,
#'   `version`, `domain`, `task`, `citation`, `requirements`, `functions` and
#'   `trial_level` are optional. `task` decides under which heading
#'   [bmm_models()] lists the model. [model_spec()] describes most of them.
#'
#' @section Stability: This function and what it asks of a model can change
#'   until bmm declares the model contract stable, as version `"1.0"`.
#'   `model_spec()` returns the current version as `contract_version`.
#'
#' @return The model name, invisibly.
#' @export
#' @keywords developer
#'
#' @examples
#' \dontrun{
#' # in R/zzz.R of the package that defines the model
#' .onLoad <- function(libname, pkgname) {
#'   bmm::register_bmm_model("mymodel", .model_mymodel, mymodel, package = pkgname)
#' }
#' }
register_bmm_model <- function(name, constructor, alias, package,
                               version = utils::packageVersion(package), url = NULL,
                               overwrite = FALSE) {
  is_string <- function(x) is.character(x) && length(x) == 1 && !is.na(x) && nzchar(x)
  stopif(!is_string(name), "`name` must be a single, non-empty string.")
  # not only the model names: with "imm_full" registered, model_name() gives
  # that name for bmm's own imm(), and with "circular" registered, messages about
  # bmm's circular models call them circular()
  stopif(
    name %in% unlist(lapply(bmm_builtin_models(), function(model) {
      # recycle0, so that a model without versions adds no "<model>_"
      c(class(get_model(model)()),
        paste0(model, "_", stats::na.omit(model_versions(model)), recycle0 = TRUE))
    })),
    "'{name}' is a name or class of the models bmm defines itself; choose another name."
  )
  stopif(
    !is_string(package) || !grepl("^[a-zA-Z][a-zA-Z0-9.]*[a-zA-Z0-9]$", package),
    "`package` must be the name of the package that defines '{name}', a single string."
  )
  # a fit stores the model's package in fit$version, next to what brms and bmm
  # store there under these names
  stopif(
    package %in% c("bmm", "brms", brms_backends, "stanHeaders", "cmdstan", "restructure"),
    "`package` must be the name of the package that defines '{name}', not '{package}': \\
    a fit stores another version under that name."
  )
  stopif(!is.null(url) && !is_string(url), "`url` must be a single, non-empty string.")
  stopif(!is.function(alias), "`alias` must be the user-facing constructor function.")
  version <- as.package_version(version)
  spec <- tryCatch(
    constructor(),
    error = function(e) {
      stop2("`constructor()` must run without arguments; it failed with: {conditionMessage(e)}")
    }
  )
  last_class <- utils::tail(class(spec), 1)
  stopif(
    !is_bmmodel(spec) || !last_class %in% c(name, paste0(name, "_", spec$version)),
    "`constructor()` must return a `bmmodel` whose class vector ends in '{name}' \\
    (or '{name}_<version>'); it ends in '{last_class}'."
  )
  stopif(
    !is_string(spec$name),
    "The model returned by `constructor()` needs a `name`, a single string that \\
    bmm_models() prints next to '{name}()'."
  )
  registered_by <- registry_entry(name)$package
  stopif(
    isTRUE(registered_by != package) && !isTRUE(overwrite),
    "The model name '{name}' is already registered by package '{registered_by}'. \\
    Use `overwrite = TRUE` to replace it."
  )
  assign(name, nlist(constructor, alias, package, version, url), envir = .bmm_registry)
  invisible(name)
}

#' @title Generate a markdown list of the measurement models available in `bmm`
#' @description Used internally to populate the README and the "Get started"
#'   article. Models are grouped as in [bmm_models()], and every model
#'   links to its reference page on the website.
#' @param group Optional character vector of group labels as printed by
#'   [bmm_models()]. Only those groups are listed and the group headers
#'   are omitted, so a document can add its own text per group.
#' @return Markdown code for printing the list of measurement models available
#'   in `bmm`
#' @export
#'
#' @examples
#' print_pretty_models_md()
#' print_pretty_models_md(group = "Continuous reproduction")
#'
#' @keywords internal
print_pretty_models_md <- function(group = NULL) {
  registry <- model_registry()
  stopif(
    !is.null(group) && length(group) == 0,
    "`group` must not be empty; omit it to print all groups."
  )
  stopif(
    !all(group %in% registry$group),
    "Unknown model group(s): {collapse_comma(setdiff(group, registry$group))}"
  )
  if (!is.null(group)) {
    registry <- registry[registry$group %in% group, ]
  }
  cat(format_model_list(registry, "md", headers = is.null(group)), sep = "\n")
}

# used to extract well formatted information from the model object to print
# in the @details section for the documentation of each model
model_docs <- function(model, components = "all") {
  UseMethod("model_docs")
}


#' @export
model_docs.bmmodel <- function(model, components = "all") {
  pars <- model$parameters
  par_info <- ""
  if (length(pars) > 0) {
    for (par in names(pars)) {
      par_info <- paste0(par_info, "   - `", par, "`: ", pars[[par]], "\n")
    }
  }

  fixed_pars <- model$fixed_parameters
  fixed_par_info <- ""
  if (length(fixed_pars) > 0) {
    for (fixed_par in names(fixed_pars)) {
      fixed_par_info <- paste0(
        fixed_par_info, "   - `", fixed_par,
        "` = ", fixed_pars[[fixed_par]], "\n"
      )
    }
  }

  links <- model$links
  links_info <- summarise_links(links)

  priors <- model$default_priors
  priors_info <- summarise_default_prior(priors)

  # the tasks contain commas, so they are joined with a semicolon
  info_all <- list(
    domain = paste0("* **Domain:** ", paste(model$domain, collapse = ", "), "\n\n"),
    task = paste0("* **Task:** ", paste(model$task, collapse = "; "), "\n\n"),
    name = paste0("* **Name:** ", model$name, "\n\n"),
    citation = paste0("* **Citation:** \n\n", collapse(paste0("   - ", model$citation, "\n")), "\n"),
    version = paste0("* **Version:** ", model$version, "\n\n"),
    requirements = paste0("* **Requirements:** \n\n  ", model$requirements, "\n\n"),
    parameters = paste0("* **Parameters:** \n\n  ", par_info, "\n"),
    fixed_parameters = paste0("* **Fixed parameters:** \n\n  ", fixed_par_info, "\n"),
    links = paste0("* **Default parameter links:** \n\n     - ", links_info, "\n\n"),
    prior = paste0("* **Default priors:** \n\n", priors_info, "\n"),
    trial_level = paste0(
      "* **Requirements for one row per trial:** \n\n  ", model$requirements, "\n\n",
      "* **Trial-level data:** ", trial_level_docs,
      if ("bias" %in% names(model$parameters)) trial_level_stimulus_docs,
      trial_level_notes_docs, "\n"
    )
  )

  # the trial-level part needs an instance constructed for trial rows, whose
  # requirements it shows; a help page asks for it in a second call
  if (length(components) == 1 && components == "all") {
    components <- setdiff(names(info_all), "trial_level")
  }

  if (model$version == "NA" || model$version == "") {
    components <- components[components != "version"]
  }

  # return only the specified components
  collapse(info_all[components])
}



# left to check_data(), a fractional set_size surfaced as a wrong count of
# nt_features columns (#722); whole up to rounding error and returned rounded,
# as check_data() truncates 1.2 / 0.4 to 2 (round(), as %% 1 warns when large)
.check_set_size_regex <- function(set_size, regex) {
  stopif(
    !(is.character(set_size) || is.numeric(set_size)) || length(set_size) != 1 || is.na(set_size) ||
      (is.numeric(set_size) && (!is.finite(set_size) || round(set_size) < 1 ||
        abs(set_size - round(set_size)) > sqrt(.Machine$double.eps))),
    "`set_size` must be the name of one data column or one whole number of at least 1, \\
    not {.shown_value(set_size)}."
  )
  stopif(!isTRUE(regex) && !isFALSE(regex), "`regex` must be TRUE or FALSE, not {.shown_value(regex)}.")
  if (is.numeric(set_size)) round(set_size) else set_size
}

# an argument value as a message shows it: a data column passed by mistake, as
# a vector or a one-column data frame, by its class and size, not its every value
.shown_value <- function(x) {
  shown <- deparse1(x)
  if (nchar(shown) <= 60) {
    shown
  } else if (is.null(dim(x))) {
    glue("an object of class {class(x)[1]} and length {length(x)}")
  } else {
    glue("an object of class {class(x)[1]} and dimensions {paste(dim(x), collapse = ' x ')}")
  }
}

#' @param model A string with the name of the model supplied by the user
#' @return A function of type .model_*
#' @details the returned object is a function. To get the model object, call the
#'   returned function, e.g. `get_model("mixture2p")()`
#' @noRd
get_model <- function(model) {
  registry_entry(model)$constructor %||% get(paste0(".model_", model), mode = "function")
}

# same as get_model2, but with the new model structure for the user facing alias
get_model2 <- function(model) {
  registry_entry(model)$alias %||% get(model, mode = "function")
}

#' Create a file with a template for adding a new model (for developers)
#'
#' @param model_name A string with the name of the model. The file will be named
#'  `model_model_name.R` and all necessary functions will be created with
#'  the appropriate names and structure. The file will be saved in the `R/`
#'  directory
#' @param versions An optional character vector naming the model versions. If
#'  `NULL` (default), the template generates a single flat `.{model_name}_defaults`
#'  specification (like `ddm`). If supplied, it generates a
#'  `.{model_name}_version_table` with one entry per version and a versioned
#'  user-facing alias validated with `match.arg()` (like `cswald`).
#' @param testing Logical; If TRUE, the function will return the file content but
#'  will not save the file. If FALSE (default), the function will save the file
#' @param custom_family Logical; Do you plan to define a brms::custom_family()?
#'  If TRUE the function will add a section for the custom family, placeholders
#'  for the stan_vars and corresponding empty .stan files in
#'  `inst/stan_chunks/`, that you can fill For an example, see the sdm
#'  model in `/R/model_sdm.R`. If FALSE (default) the function will
#'  not add the custom family section nor stan files.
#' @param stanvar_blocks A character vector with the names of the blocks that
#'  will be added to the custom family section. See [brms::stanvar()] for more
#'  details. The default lists all the possible blocks, but it is unlikely that
#'  you will need all of them. You can specify a vector of only those that you
#'  need. The function will add a section for each block in the list
#' @param open_files Logical; If TRUE (default), the function will open the
#'  template files that were created in RStudio
#'
#' @return If `testing` is TRUE, the function will return the file content as a
#'  string. If `testing` is FALSE, the function will return NULL
#'
#' @details If you get a warning during check() about non-ASCII characters, this
#'  is often due to the citation field. You can find what the problem is by
#'  running
#'  ```r
#'  remotes::install_github("eddelbuettel/dang")
#'  dang::checkPackageAsciiCode(dir = ".")
#'  ```
#'  usually rewriting the numbers (issue, page numbers) manually fixes it
#' @keywords internal developer
#' @export
#'
#' @examplesIf identical(Sys.getenv("BMM_EXAMPLES"), "true")
#' library(usethis)
#'
#'
#' # create a new model file with a brms::custom_family, three .stan files in
#' # inst/stan_chunks/ and open the files
#' use_model_template("abc",
#'   custom_family = TRUE,
#'   stanvar_blocks = c("functions", "likelihood", "tdata")
#' )
#'
use_model_template <- function(model_name,
                               versions = NULL,
                               custom_family = FALSE,
                               stanvar_blocks = c(
                                 "data", "tdata", "parameters",
                                 "tparameters", "model", "likelihood",
                                 "genquant", "functions"
                               ),
                               open_files = TRUE,
                               testing = FALSE) {
  file_name <- paste0("model_", model_name, ".R")

  # check if model exists
  if (model_name %in% model_names()) {
    stop2("Model {model_name} already exists")
  }
  if (file.exists(paste0("R/", file_name))) {
    stop2("File {file_name} already exists")
  }

  versioned <- !is.null(versions)

  model_header <- glue(
    "#############################################################################!
     # MODELS                                                                 ####
     #############################################################################!
     # see 'R/model_ddm.R' (flat defaults) or 'R/model_cswald.R' (versioned) for examples
     #
     # Keep everything the model needs in its own files, so that adding it touches
     # no shared file. Besides this file, a new model needs:
     # - a `model_column_roles.<model>()` method saying what each data argument
     #   holds (a test requires it); see R/helpers-model.R
     # - tests/testthat/test-model_{model_name}.R with the model's own contract
     #   tests; Stan-compiling tests open with `skip_unless_stan_tests()` and
     #   their sites are registered in test-conventions.R (a test requires it)
     # - `model_cases_{model_name}()` in tests/testthat/helper-model-{model_name}.R
     #   with a `stored_frame`, `sd_default`, `init`, `links` and `simulate` case
     #   (a test requires them; the case kinds are listed in helper-model-cases.R)
     # - the `simulate_data.{model_name}()` method below, after `configure_model()`,
     #   drawing the responses with `r{model_name}()`; a test requires it and a
     #   `simulate` case for every version
     # - a `revert_check_data.<model>()` method in R/update.R if `check_data()`
     #   consumes or creates columns
     # - a `built_data_columns()` method next to `check_data()` naming every
     #   column it creates except the `Y` response matrix, so pp_check(),
     #   conditional_effects() and the formula checks treat them as bmm's own
     #   (a test requires it)
     # - a `response_annotations.<model>()` method, if the response columns
     #   need a unit or a coding note in the console output
     # - the exported density and generator, d{model_name}() and r{model_name}(),
     #   that the `functions` field of the constructor below names (a test
     #   requires them)
     #
     # `model_spec()` (R/model-spec.R) returns what companion packages may rely
     # on: every field it reads must be filled in the constructor, and a
     # `data_column_roles` entry gives its `data_columns` (a test checks every
     # model and version). `trial_level` is TRUE when a data row is one trial and
     # FALSE when it holds counts or summaries; a model that takes both layouts
     # stores the choice in `other_vars$trial_level` instead
     #
     # In this file, `domain` and `task` take one or more values of `model_domains`
     # and `model_tasks` in R/helpers-model.R, and `task` decides the group
     # `bmm_models()` lists the model under. `name` holds the model's name only,
     # in title case, and the reference goes in `citation`; a test checks the
     # vocabularies and that `name` has no year, no \"by\" and no final period
     #
     # `citation` needs at least one reference, one per element, each
     # on a single line without a \"- \" bullet and ending in \".\" or a
     # https://doi.org/ URL (a test requires it)\n\n\n"
  )


  check_data_header <- glue(
    "#############################################################################!
     # CHECK_DATA S3 methods                                                  ####
     #############################################################################!
     # A check_data.* function should be defined for each class of the model.
     # If a model shares methods with other models, the shared methods should be
     # defined in helpers-data.R. Put here only the methods that are specific to
     # the model. See ?check_data for details.
     # (YOU CAN DELETE THIS SECTION IF YOU DO NOT REQUIRE ADDITIONAL DATA CHECKS)\n\n\n"
  )

  bmf2bf_header <- glue(
    "#############################################################################!
     # Convert bmmformula to brmsformla methods                               ####
     #############################################################################!
     # A bmf2bf.* function should be defined if the default method for constructing
     # the brmsformula from the bmmformula does not apply (e.g if aterms are required).
     # The shared method for all `bmmodels` is defined in bmmformula.R.
     # See ?bmf2bf for details.
     # (YOU CAN DELETE THIS SECTION IF YOUR MODEL USES A STANDARD FORMULA WITH 1 RESPONSE VARIABLE)\n\n\n"
  )

  configure_model_header <- glue(
    "#############################################################################!
     # CONFIGURE_MODEL S3 METHODS                                             ####
     #############################################################################!
     # Each model should have a corresponding configure_model.* function. See
     # ?configure_model for more information.\n\n\n"
  )

  postprocess_brm_header <- glue(
    "#############################################################################!
     # POSTPROCESS METHODS                                                    ####
     #############################################################################!
     # A postprocess_brm.* function should be defined for the model class. See
     # ?postprocess_brm for details\n\n\n"
  )


  # the parameter specification block. paste0 (not glue) because the nested
  # list() calls are full of parentheses and commas that glue mishandles.
  spec_body <- paste(
    "  parameters = list(",
    '    par1 = "Parameter 1 = description of parameter 1",',
    '    par2 = "Parameter 2 = description of parameter 2"',
    "  ),",
    "  links = list(",
    '    par1 = "identity",',
    '    par2 = "log"',
    "  ),",
    "  fixed_parameters = list(",
    "    mu = 0",
    "  ),",
    "  # pick the sd rate by meaning: 1 for sensitivity, strength, concentration",
    "  # (kappa), mixing weights and identity-linked drift; 2 for criteria,",
    "  # thresholds, boundary, ndt, start point, log-linked drift, diffusion",
    "  # constant, log ratios, log SDs and correlations; 4 for circular bias",
    "  priors = list(",
    '    par1 = list(main = "normal(0, 1)", effects = "normal(0, 0.5)", sd = "exponential(1)"),',
    '    par2 = list(main = "normal(0, 0.5)", effects = "normal(0, 0.5)", sd = "exponential(2)")',
    "  ),",
    "  init_ranges = list(",
    "    par1 = c(-1, 1),",
    "    par2 = c(0.5, 1.5)",
    "  )",
    sep = "\n"
  )

  if (versioned) {
    indented_body <- gsub("(^|\n)", "\\1  ", spec_body)
    version_entries <- vapply(versions, function(v) {
      paste0("  ", v, " = list(\n", indented_body, "\n  )")
    }, character(1))
    defaults_block <- paste0(
      ".", model_name, "_version_table <- list(\n",
      paste(version_entries, collapse = ",\n"), "\n)\n\n\n"
    )
  } else {
    defaults_block <- paste0(
      ".", model_name, "_defaults <- list(\n", spec_body, "\n)\n\n\n"
    )
  }

  if (versioned) {
    model_object <- glue('
      .model_<<model_name>> <- function(resp_var1 = NULL, required_arg1 = NULL, required_arg2 = NULL,
                                        links = NULL, version = "<<versions[1]>>", call = NULL, ...) {
        out <- structure(
          list(
            resp_vars = nlist(resp_var1),
            other_vars = nlist(required_arg1, required_arg2),
            domain = "",
            task = "",
            name = "",
            citation = character(),
            version = version,
            requirements = "",
            parameters = .<<model_name>>_version_table[[version]][["parameters"]],
            links = .<<model_name>>_version_table[[version]][["links"]],
            fixed_parameters = .<<model_name>>_version_table[[version]][["fixed_parameters"]],
            default_priors = .<<model_name>>_version_table[[version]][["priors"]],
            init_ranges = .<<model_name>>_version_table[[version]][["init_ranges"]],
            trial_level = TRUE,
            functions = list(density = "d<<model_name>>", generator = "r<<model_name>>")
          ),
          class = c("bmmodel", "<<model_name>>", paste0("<<model_name>>_", version)),
          call = call
        )
        out <- set_links(out, links)
        out
      }

      # uncomment if configure_model() builds the links into the family or into
      # the non-linear formulas rather than reading them from the list above,
      # so that a link set by the user is refused instead of silently ignored:
      # #\' @exportS3Method
      # settable_links.<<model_name>> <- function(model) character(0)',
      .open = "<<", .close = ">>"
    )
  } else {
    model_object <- glue('
      .model_<<model_name>> <- function(resp_var1 = NULL, required_arg1 = NULL, required_arg2 = NULL,
                                        links = NULL, call = NULL, ...) {
        out <- structure(
          list(
            resp_vars = nlist(resp_var1),
            other_vars = nlist(required_arg1, required_arg2),
            domain = "",
            task = "",
            name = "",
            citation = character(),
            version = "NA",
            requirements = "",
            parameters = .<<model_name>>_defaults[["parameters"]],
            links = .<<model_name>>_defaults[["links"]],
            fixed_parameters = .<<model_name>>_defaults[["fixed_parameters"]],
            default_priors = .<<model_name>>_defaults[["priors"]],
            init_ranges = .<<model_name>>_defaults[["init_ranges"]],
            trial_level = TRUE,
            functions = list(density = "d<<model_name>>", generator = "r<<model_name>>")
          ),
          class = c("bmmodel", "<<model_name>>"),
          call = call
        )
        out <- set_links(out, links)
        out
      }

      # uncomment if configure_model() builds the links into the family or into
      # the non-linear formulas rather than reading them from the list above,
      # so that a link set by the user is refused instead of silently ignored:
      # #\' @exportS3Method
      # settable_links.<<model_name>> <- function(model) character(0)',
      .open = "<<", .close = ">>"
    )
  }

  # the dependency check is commented out; uncomment and adapt if the model
  # requires a specific backend (see e.g. 'R/model_ddm.R', which needs cmdstanr)
  dependency_check <- paste(
    "   # uncomment if your model requires a specific backend:",
    '   # stopif(!requireNamespace("cmdstanr", quietly = TRUE),',
    "   #        'The \"cmdstanr\" package is required for this model.')",
    sep = "\n"
  )

  param_docs <- c(
    "#' @param resp_var1 A description of the response variable",
    "#' @param required_arg1 A description of the required argument",
    "#' @param required_arg2 A description of the required argument",
    "#' @param links A list of links for the model parameters."
  )

  if (versioned) {
    param_docs <- c(param_docs, glue(
      "#' @param version A character string selecting the model version. \\
       One of <<collapse_comma(versions)>>.",
      .open = "<<", .close = ">>"
    ))
    version_formal <- glue(", version = c(<<collapse_comma(versions)>>)",
      .open = "<<", .close = ">>"
    )
    version_validation <- "   version <- match.arg(version)\n"
    version_pass <- "version = version, "
    alias_example_ref <- "R/model_cswald.R"
  } else {
    version_formal <- ""
    version_validation <- ""
    version_pass <- ""
    alias_example_ref <- "R/model_ddm.R"
  }

  # assemble the @param block as one contiguous chunk so an absent version
  # parameter never leaves a blank line that would split the roxygen block
  params_doc <- paste(
    c(param_docs, "#' @param ... used internally for testing, ignore it"),
    collapse = "\n"
  )

  user_facing_alias <- glue("
    # user facing alias
    # information in the title and details sections will be filled in
    # automatically based on the information in the .model_<<model_name>>()$info\n
    #\' @title `r .model_<<model_name>>()$name`
    #\' @name <<model_name>>
    #\' @details `r model_docs(.model_<<model_name>>())`
    <<params_doc>>
    #\' @return An object of class `bmmodel`
    #\' @keywords bmmodel
    #\' @export
    #\' @examples
    #\' \\dontrun{
    #\' # put a full example here (see '<<alias_example_ref>>' for an example)
    #\' }
    <<model_name>> <- function(resp_var1, required_arg1, required_arg2, links = NULL<<version_formal>>, ...) {
       call <- match.call()
       stop_missing_args()
    <<version_validation>><<dependency_check>>
       .model_<<model_name>>(resp_var1 = resp_var1, required_arg1 = required_arg1, required_arg2 = required_arg2,
                    links = links, <<version_pass>>call = call, ...)
    }\n\n\n",
    .open = "<<", .close = ">>"
  )

  check_data_method <- glue(
    "#' @export
    check_data.<<model_name>> <- function(model, data, formula) {
       # retrieve required arguments
       required_arg1 <- model$other_vars$required_arg1
       required_arg2 <- model$other_vars$required_arg2\n
       # check the data (required)\n
       # compute any necessary transformations (optional)\n
       # save some variables as attributes of the data for later use (optional)\n
       NextMethod('check_data')
    }\n\n\n",
    .open = "<<", .close = ">>"
  )

  # add bmf2bf method if necessary
  bmf2bf_method <- glue("#' @export
    bmf2bf.<<model_name>> <- function(model, formula) {
       # retrieve the variables the formula needs
       resp_var1 <- model$resp_vars$resp_var1
       required_arg1 <- model$other_vars$required_arg1\n
       # set the base brmsformula with the response and its addition terms
       brms_formula <- brms::bf(paste0(resp_var1, \" | vreal(\", required_arg1, \") ~ 1\"))\n
       # return the brms_formula to add the remaining bmmformulas to it.
       brms_formula
    }\n\n\n",
    .open = "<<", .close = ">>"
  )


  # add custom family section if custom_family is TRUE
  # PS: do not try to replace with glue - already wasted enough time, it doesn't work well
  if (custom_family) {
    family_template <- paste0(
      "   <<model_name>>_family <- brms::custom_family(\n",
      "     '<<model_name>>',\n",
      "     dpars = c(),\n",
      "     links = c(),\n",
      "     lb = c(), # lower bounds for parameters\n",
      "     ub = c(), # upper bounds for parameters\n",
      "     type = '', # real for continuous dv, int for discrete dv\n",
      "     loop = TRUE, # FALSE if the Stan likelihood is vectorized over observations\n",
      "     log_lik = log_lik_<<model_name>>,\n",
      "     posterior_predict = posterior_predict_<<model_name>>,\n",
      "     posterior_epred = posterior_epred_<<model_name>>\n",
      "   )\n   formula$family <- <<model_name>>_family\n\n"
    )

    stan_vars_template <- paste0(
      "   # prepare initial stanvars to pass to brms, model formula and priors\n",
      "   sc_path <- system.file('stan_chunks', package='bmm')\n"
    )

    for (stanvar_block in stanvar_blocks) {
      stan_vars_file <- glue("inst/stan_chunks/{model_name}_{stanvar_block}.stan")
      if (!testing) {
        file.create(stan_vars_file)
        if (open_files) {
          usethis::edit_file(stan_vars_file)
        }
      }
      # PS: do not try to replace with glue - already wasted enough time, it doesn't work well
      stan_vars_template <- paste0(
        stan_vars_template,
        "   stan_", stanvar_block, " <- read_lines2(paste0(sc_path, '/", model_name, "_", stanvar_block, ".stan'))\n"
      )
    }
    stan_vars_template <- paste0(stan_vars_template, "\n   stanvars <- ")
    i <- 1
    for (stanvar_block in stanvar_blocks) {
      if (i < length(stanvar_blocks)) {
        stan_vars_template <- paste0(stan_vars_template, "brms::stanvar(scode = stan_", stanvar_block, ", block = '", stanvar_block, "') +\n      ")
        i <- i + 1
      } else {
        stan_vars_template <- paste0(stan_vars_template, "brms::stanvar(scode = stan_", stanvar_block, ", block = '", stanvar_block, "')\n\n")
      }
    }
    out_template <- "   nlist(formula, data, stanvars)\n"

    family_functions <- paste0(
      "\n\n#############################################################################!\n",
      "# LOG_LIK, POSTERIOR_PREDICT & POSTERIOR_EPRED                           ####\n",
      "#############################################################################!\n",
      "# see posterior_epred_sdt_yn() in 'R/model_sdt_yn.R' and posterior_epred_ddm()\n",
      "# in 'R/model_ddm.R' for examples\n\n",
      "# returns one log-likelihood value per posterior draw for observation i\n",
      "log_lik_", model_name, " <- function(i, prep) {\n}\n\n",
      "# returns one simulated response per posterior draw for observation i\n",
      "posterior_predict_", model_name, " <- function(i, prep, ...) {\n}\n\n",
      "# returns a draws x observations matrix: build it with .epred_matrix() and\n",
      "# line up data columns with the draws using .epred_data()\n",
      "posterior_epred_", model_name, " <- function(prep) {\n}\n",
      "# if the model's expected response is not meaningful, use instead:\n",
      "# posterior_epred_", model_name, " <- posterior_epred_undefined(\"", model_name, "\")\n\n\n"
    )
  } else {
    family_functions <- ""
    stan_vars_template <- ""
    family_template <- "   formula$family <- NULL\n\n"
    out_template <- "   nlist(formula, data)\n"
  }


  family_comment <- ifelse(custom_family,
    "   # construct the family & add to formula object\n",
    "   # add family to formula object\n"
  )

  # PS: do not try to replace with glue - already wasted enough time, it doesn't work well
  configure_model_method <- glue::glue("#' @export\n",
    "configure_model.<<model_name>> <- function(model, data, formula) {\n",
    "   # retrieve required arguments\n",
    "   required_arg1 <- model$other_vars$required_arg1\n",
    "   required_arg2 <- model$other_vars$required_arg2\n\n",
    "   # retrieve arguments from the data check\n",
    "   my_precomputed_var <- attr(data, 'my_precomputed_var')\n\n",
    "   # construct brms formula from the bmm formula\n",
    "   formula <- bmf2bf(model, formula)\n\n",
    family_comment,
    family_template,
    stan_vars_template,
    "   # return the list\n",
    out_template,
    "}\n\n",
    .open = "<<", .close = ">>"
  )

  simulate_data_header <- glue(
    "#############################################################################!
     # SIMULATE_DATA S3 METHODS                                               ####
     #############################################################################!
     # Draws data from the model given its parameters and a design. See
     # ?simulate_data and simulate_data.ddm() in 'R/model_ddm.R'.\n\n\n"
  )

  simulate_data_method <- glue(
    "#' @export
    simulate_data.<<model_name>> <- function(model, pars, design = NULL, scale = c('link', 'native'), ...) {
       # the design columns the model reads; add them to the Design section of ?simulate_data
       design <- .design_or_n(model, design, character(0), ...)
       sim <- .simulate_pars(model, pars, design, scale)
       # draw one response per row of the design with r<<model_name>>() from the
       # native values in sim$native and return them under the response names:
       # .simulate_result(design, stats::setNames(list(y), model$resp_vars$resp_var1), sim)
       stop2('simulate_data() is not yet implemented for <<model_name>>.')
    }\n\n\n",
    .open = "<<", .close = ">>"
  )

  postprocess_brm_method <- glue(
    "#' @export
    postprocess_brm.<<model_name>> <- function(model, fit, ...) {
       # any required postprocessing (if none, delete this section)
       fit
    }\n",
    .open = "<<", .close = ">>"
  )

  file_content <- paste0(
    model_header,
    defaults_block,
    model_object,
    "\n\n",
    user_facing_alias,
    check_data_header,
    check_data_method,
    bmf2bf_header,
    bmf2bf_method,
    configure_model_header,
    configure_model_method,
    simulate_data_header,
    simulate_data_method,
    family_functions,
    postprocess_brm_header,
    postprocess_brm_method
  )

  if (!testing) {
    writeLines(file_content, paste0("R/", file_name))
    if (open_files) {
      usethis::edit_file(paste0("R/", file_name))
    }
  } else {
    cat(file_content)
  }
}


#' @title Generate Stan code for bmm models
#' @description Given the `model`, the `data` and the `formula` for the model,
#'   this function will return the combined stan code generated by `bmm` and
#'   `brms`
#'
#' @inheritParams bmm
#' @aliases stancode
#' @param object A `bmmformula` object
#' @param ... Further arguments passed to [brms::stancode()]. See the
#'   description of [brms::stancode()] for more details
#'
#' @return A character string containing the fully commented Stan code to fit a
#'   bmm model.
#'
#' @seealso [bmm_models()], [brms::stancode()]
#' @keywords extract_info
#' @examples
#' scode1 <- stancode(bmf(c ~ 1, kappa ~ 1),
#'   data = oberauer_lin_2017,
#'   model = sdm(resp_error = "dev_rad")
#' )
#' cat(scode1)
#' @importFrom brms stancode
#' @export
stancode.bmmformula <- function(object, data, model, prior = NULL, ...) {
  withr::local_options(bmm.sort_data = FALSE)
  dots <- list(...)
  local_brms_threads(dots)
  cfg <- configure_fit(object, data, model, prior, until = "prior", frame_args = brms_frame_args(dots))
  add_bmm_version_to_stancode(
    call_brms_extractor(brms::stancode, cfg, dots),
    model_name(cfg$model)
  )
}

# Everything brm() needs to fit a specification: the checked model, the brms
# formula with its stanvars, the prior, and the initial values, plus the model
# and user formula that postprocess_brm() stores in the fit. Shared by bmm()
# and the stancode/standata/default_prior extractors. `until` says how far to
# go, because each step costs a brms frame build: "init" for bmm(), "prior"
# for stancode() and default_prior(), "model" for standata(), whose Stan data
# depends on neither. `frame_args` are the brm() arguments besides the formula
# and data that shape the model frame (see brms_frame_args())
configure_fit <- function(formula, data = NULL, model = NULL, prior = NULL, until = "init",
                          frame_args = list()) {
  UseMethod("configure_fit")
}

#' @export
configure_fit.bmmformula <- function(formula, data = NULL, model = NULL, prior = NULL,
                                     until = "init", frame_args = list()) {
  user_formula <- formula
  # the user's expression for the data lives in the caller of the generic
  # (bmm() or an extractor). It is set before check_data(), whose methods print
  # it (order_data_query()), and again after, because some methods rebuild the
  # data frame without it
  data_name <- substitute_name(data, envir = parent.frame())
  if (!missing(data) && !is.null(data) && (is.list(data) || is.atomic(data))) {
    attr(data, "data_name") <- data_name
  }
  model <- check_model(model, data, formula)
  data <- check_data(model, data, formula)
  attr(data, "data_name") <- data_name
  formula <- check_formula(model, data, formula)
  config_args <- configure_model(model, data, formula)
  if (until == "model") {
    return(nlist(config_args, model, user_formula))
  }
  # a prior written for the parameters of bmm 1.4 is translated once, here, and
  # bmm() stores the translation, so update() neither translates nor warns again
  user_prior <- translate_deprecated_priors(model, config_args$formula, prior)
  prior <- brms::do_call(
    configure_prior, c(list(model, data, config_args$formula, user_prior), frame_args)
  )
  # the prior decides which parameters exist, so the inits are built from it
  if (until == "init") {
    config_args$init <- brms::do_call(
      create_initfun, c(list(model, data, config_args$formula, prior), frame_args)
    )
  }
  nlist(config_args, prior, model, user_formula, user_prior)
}

#' @export
configure_fit.default <- function(formula, data = NULL, model = NULL, ...) {
  model <- check_model(model, data, formula)
  data <- check_data(model, data, formula)
  check_formula(model, data, formula)
}

# The brms extractors take the formula as `object`
call_brms_extractor <- function(fun, cfg, dots) {
  args <- combine_args(nlist(config_args = cfg$config_args, dots, prior = cfg$prior))
  args$object <- args$formula
  args$formula <- NULL
  brms::do_call(fun, args)
}

# update() runs postprocess_brm() again on code that may already carry a bmm
# version, so any existing ones are replaced by the version doing the update.
# A model from another package adds that package and its registered version
add_bmm_version_to_stancode <- function(stancode, model_name = NA_character_) {
  stamp <- paste0("\\1 and bmm ", utils::packageVersion("bmm"))
  entry <- registry_entry(model_name)
  if (!is.null(entry)) {
    stamp <- paste0(stamp, " and ", entry$package, " ", entry$version)
  }
  new_stancode <- sub(
    "^([^\\r\\n]*?brms[^\\r\\n]*?)(?: and bmm [^ \\r\\n]+(?: and [[:alnum:].]+ [^ \\r\\n]+)?)*(?=\\r?\\n)",
    stamp,
    stancode,
    perl = TRUE
  )
  class(new_stancode) <- class(stancode)
  new_stancode
}
