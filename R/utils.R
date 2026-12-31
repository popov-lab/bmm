#' Softmax function and its inverse
#'
#' `softmax` returns the value of the softmax function
#' `softmaxinv` returns the value of the inverse-softmax function
#'
#' The softmax function is a bijective function that maps a real vector with length `m` to a probability vector
#' with length `m` with all non-zero probabilities.  The present functions define the softmax function and its inverse, both with a tuning
#' parameter.
#'
#' The current functions define the softmax as:
#'
#' \deqn{\Large P(\eta_i) = \frac{e^{\lambda \eta_i}}{\sum_{j=1}^m e^{\lambda \eta_j}}}
#'
#' @param eta A numeric vector input
#' @param lambda Tuning parameter (a single positive value)
#' @param p A probability vector (i.e., numeric vector of non-negative values that sum to one)
#' @param eta A numeric vector input
#' @param ref_position The reference position that should be used to calculate the inverse softmax function. The default is the last position.
#' @param ref_value The value the reference position will be set to. The default is 0.
#' @return Value of the softmax function or its inverse
#' @keywords transform
#'
#' @export
#' @examples
#' softmax(5:7)
#' softmaxinv(softmax(5:7), ref_position = 1, ref_value = 5)
softmax <- function(eta, lambda = 1) {
  denom <- matrixStats::logSumExp(lambda * eta)
  exp(c(lambda * eta) - denom)
}

#' @rdname softmax
#' @export
softmaxinv <- function(p, lambda = 1, ref_position = length(p), ref_value = 0) {
  len <- length(p)
  if (len <= 1) {
    return(numeric(0))
  }

  stopif(length(ref_position) > 1, "Please provide a single reference value.")
  stopif(ref_position > len, "The reference value must be less or equal than the length of the probability vector.")

  weights <- (log(p) - log(p[len])) / lambda
  weights + (ref_value - weights[ref_position])
}

#' @title Configure local options during model fitting
#' @description Currently it serves to set local options for parallel processing
#'   and update number of chains if the number of chains is greater than the
#'   number of cores.
#'
#' @param opts A list of options
#' @param env The environment in which to set the options - when set to
#'   parent.frame() the changes would apply to the environment of the function
#'   that called it. In our case, this is the environment of the bmm()
#'   function. Changes will not be propagated to the user environment.
#' @keywords internal developer
#' @noRd
#' @return A list of options to pass to brm()
configure_options <- function(opts, env = parent.frame()) {
  if (isTRUE(opts$parallel)) {
    # for backward compatibility - we depricated the parallel argument
    cores <- parallel::detectCores()
    chains <- opts$chains %||% 4
  } else {
    cores <- opts$cores %||% getOption("mc.cores", 1)
  }
  if (not_in_list("silent", opts)) {
    opts$silent <- getOption("bmm.silent", 1)
  }
  if (is.null(opts$backend) && requireNamespace("cmdstanr", quietly = TRUE)) {
    opts$backend <- "cmdstanr"
  }
  withr::local_options(
    list(
      mc.cores = cores,
      bmm.silent = opts$silent,
      bmm.sort_data = opts$sort_data %||% getOption("bmm.sort_data", "check")
    ),
    .local_envir = env
  )

  # return only options that can be passed to brms/rstan/cmdstanr
  exclude_args <- c("parallel", "sort_data", "cores")
  opts[not_in(names(opts), exclude_args)]
}

# Stan starts its step-size search at 1; the hierarchical models bmm fits adapt
# to step sizes near 0.01 or below, and the oversized trial steps of that search
# saturate the correlation transform and overflow exp(kappa), printing the
# exceptions users read as failures. Starting lower removes those steps without
# changing where adaptation ends. cmdstanr spells the argument step_size, rstan
# stepsize; brms reads rstan's spelling for stanli too, although stanli's own
# argument is step_size, and drops any other key with a warning. A user value
# under either spelling wins and is renamed to the backend's. Only the sampler
# has a step size, and brms hands cmdstanr's variational(), pathfinder() and
# laplace() the whole control list, which they reject when it names an argument
# they lack
configure_control <- function(control, backend, algorithm = "sampling") {
  if (!identical(algorithm, "sampling")) {
    return(control)
  }
  key <- if (backend %in% c("rstan", "stanli")) "stepsize" else "step_size"
  is_user_step <- names(control) %in% c("step_size", "stepsize")
  if (any(is_user_step)) {
    names(control)[is_user_step] <- key
    return(control[!duplicated(names(control))])
  }
  step_size <- getOption("bmm.step_size", 0.01)
  if (isFALSE(step_size)) {
    return(control)
  }
  c(control, stats::setNames(list(step_size), key))
}

# in the order of brms's internal backend_choices(), whose first entry brms uses
# for backend = NULL
brms_backends <- c("rstan", "cmdstanr", "stanli", "mock")

# stanli 0.46.0 stops with an index error in the likelihood of the simple cswald;
# remove this once https://github.com/seantalts/stanli/issues/1010 is fixed.
# Callers pass the full name of the backend
stop_unsupported_backend <- function(model, backend) {
  stopif(
    inherits(model, "cswald_simple") && backend == "stanli",
    "cswald(version = \"simple\") cannot be fitted with the stanli backend: stanli \\
    cannot evaluate the likelihood of this model yet \\
    (https://github.com/seantalts/stanli/issues/1010). Use backend = \"cmdstanr\" or \\
    backend = \"rstan\" instead."
  )
}

# The arguments of brm() besides formula, data and prior that shape the model
# frame. Without them, asking brms about the model before the fit (its default
# priors, its Stan code) fails or describes a different model
brms_frame_args <- function(args) {
  args[intersect(names(args), c("data2", "knots", "drop_unused_levels"))]
}

# brms::update.brmsfit() keeps the fit's own frame arguments unless the call
# replaces them
fit_frame_args <- function(fit, dots = list()) {
  args <- list(
    data2 = fit$data2,
    knots = attr(fit$data, "knots", exact = TRUE),
    drop_unused_levels = attr(fit$data, "drop_unused_levels", exact = TRUE) %||% TRUE
  )
  replaced <- brms_frame_args(dots)
  args[names(replaced)] <- replaced
  args
}

# check if a value is not in a vector
not_in <- function(value, vector) {
  !(value %in% vector)
}

# check if a key is not in a list
not_in_list <- function(key, list) {
  !(key %in% names(list))
}

#' wrappers to construct a brms nlf and lf formulas from multiple string
#' arguments
#' @param ... string parts of the formula separated by commas
#' @examples
#' kappa_nts <- paste0("kappa_nt", 1:4)
#' glue_nlf(kappa_nts[i], " ~ kappa") ## same as brms::nlf(kappa_nt1 ~ kappa)
#' @noRd
glue_nlf <- function(..., env.frame = -1) {
  brms::nlf(stats::as.formula(glue(..., .envir = sys.frame(env.frame))))
}

# A non-linear formula that calls a function of bmm. brms evaluates it in R for
# every prediction method, looking the function up from the formula's
# environment; the namespace finds it whether or not the user attached bmm
bmm_nl_formula <- function(x) {
  stats::as.formula(x, env = asNamespace("bmm"))
}

# args$prior is NULL by default or is the combined default and user-provided
# prior; args$dots holds whatever the user passed to bmm() and so overwrites the
# configured default for any argument (such as init) they named themselves.
# stanvars are the exception: the model's carry part of its likelihood, so the
# user's are added to them (#688), and an explicit stanvars = NULL must not
# erase them either
combine_args <- function(args) {
  config_args <- args$config_args
  dots <- args$dots
  stopif("family" %in% names(dots), "Unsupported argument 'family'. Use the model argument instead.")
  config_args$prior <- args$prior %||% config_args$prior
  if ("stanvars" %in% names(dots)) {
    dots$stanvars <- combine_stanvars(config_args$stanvars, dots$stanvars)
  }
  config_args[names(dots)] <- dots
  c(config_args, args$opts)
}

# A fit's stanvars passed back (the brms idiom stanvars = fit$stanvars) repeat
# the model's. They are refused, not deduplicated: after update(newdata =) the
# named ones carry the old data, and repeated code-only stanvars would declare
# the model's Stan functions twice
combine_stanvars <- function(model_stanvars, user_stanvars) {
  if (is.null(model_stanvars)) {
    return(user_stanvars)
  }
  clash <- intersect(setdiff(names(model_stanvars), ""), names(user_stanvars))
  stopif(
    length(clash) > 0,
    "The model already defines stanvars named {collapse_comma(clash)}. bmm adds \\
    the model's own stanvars itself, so pass only yours (not those of a fit, \\
    `fit$stanvars`), and rename any that share a name."
  )
  model_code <- model_stanvars[names(model_stanvars) == ""]
  stopif(
    any(vapply(
      user_stanvars[names(user_stanvars) == ""],
      function(sv) any(vapply(model_code, identical, logical(1), sv)),
      logical(1)
    )),
    "The stanvars passed include Stan code the model adds itself, such as those \\
    of a fit (`fit$stanvars`). Pass only your own."
  )
  model_stanvars + user_stanvars
}

local_brms_threads <- function(dots) {
  # brms reads an explicit threads = NULL as "threading off", so it has to
  # override a global brms.threads here too, the way update.bmmfit() does it.
  # Testing only for a non-NULL value left the option standing while brms
  # generated serial code ("Identifier 'start' not in scope")
  if ("threads" %in% names(dots)) {
    threads <- dots$threads %||% brms::threading(NULL)
    if (is.numeric(threads)) {
      threads <- brms::threading(threads)
    }
    withr::local_options(
      brms.threads = threads,
      .local_envir = parent.frame()
    )
  }
  invisible(NULL)
}

# brms slices the response per thread but pastes a custom family's `vars` in
# unsliced, and it emits sliced Stan code only when it will really thread:
# threading(force = TRUE) compiles with threads but keeps the serial likelihood.
# A model that slices its own likelihood chunk or `vars` therefore has to apply
# the same test brms does in use_threading(threads, force = FALSE)
brms_slices_likelihood <- function() {
  threads <- getOption("brms.threads", NULL)
  # brms also accepts a bare number for this option
  if (is.numeric(threads)) {
    threads <- brms::threading(threads)
  }
  is.list(threads) && isTRUE(threads$threads > 0) && !isTRUE(threads$force)
}

############################
#' @description
#'  stop2, warning2, and message2 are wrappers to the builting functions stop, warning and message.
#'  They automatically suppress the call stack and allow you to use glue syntax for the message.
#' @param ... arguments to pass to glue() - these will form the message to the user
#' @param env.frame the frame in which variables passed to glue will be evaluated. Default is the environment
#'  of the function that calls stop2, message2, warning2
#' @examples
#' name <- "John"
#'
#' stop2("Hi {name}, this is an error")
#'
#' warning2("Hi {name}, this is a long warning \\
#'  that is split on multiple rows \\
#'  but no new lines are added in the output message \\
#'  because of the double slashes at the end of each row.")
#'
#' message2("Hi {name}, this is a long message
#'      that is split on multiple rows
#'      and the printed message shows every new line
#'      because there are not back slashes on any line.
#'
#'      You don't have to worry about identation or adding quotes
#'      or commas to any row. Makes typing long messages a breeze!")
#' @noRd
stop2 <- function(..., env.frame = -1) {
  msg <- glue(..., .envir = sys.frame(env.frame))
  stop(msg, call. = FALSE)
}

warning2 <- function(..., env.frame = -1) {
  msg <- glue(..., .envir = sys.frame(env.frame))
  warning(msg, call. = FALSE)
}

message2 <- function(..., env.frame = -1) {
  silent <- getOption("bmm.silent", 1)
  msg <- glue(..., .envir = sys.frame(env.frame))
  if (silent < 2) {
    message(msg)
  }
  invisible()
}

# stopif and warnif work like the builtin stopifnot except that
# the stoping condition is a single boolean expression,
# and you can provide a custom message
stopif <- function(condition, message) {
  if (condition) {
    stop2(message, env.frame = -2)
  }
}

warnif <- function(condition, message) {
  if (condition) {
    warning2(message, env.frame = -2)
  }
}

# function to ensure proper reading of stan files
read_lines2 <- function(con) {
  lines <- readLines(con, n = -1L, warn = FALSE)
  paste(lines, collapse = "\n")
}

#' Extract information from a brmsfit object
#' @param fit A brmsfit object, or a list of brmsfit objects
#' @param what String. What to return:
#'  - "time" for the sampling time per chain
#'  - "time_mean" for the mean sampling time
#'  - "inv_metric" for the adapted inverse metric per chain
#'  - "step_size" for the adapted step size per chain
#' @return Depends on `what` and the class of `fit`. For `brmsfit` objects,
#'   information about the single fit is returned. For `brmsfit_list` objects, a
#'   list or data.frame with the information for each fit is returned.
#'  - "time": A data.frame with the warmup, sampling and total time per chain
#'  - "time_mean": A named numeric vector with the mean warmup, sampling and
#'    total time across chains
#'  - "inv_metric": A list with one numeric vector per chain (the diagonal), or
#'    one matrix per chain for `metric = "dense_e"`
#'  - "step_size": A list with one number per chain
#'
#'   Every chain of the fit is reported, also in a fit combined from several
#'   fits with [brms::combine_models()] or extended with [add_chains()]. `NULL`
#'   is returned for what the sampler
#'   did not record: anything for a fit without a stanfit or without chains,
#'   "time" and "time_mean" for variational and Laplace runs, "inv_metric" and
#'   "step_size" for any algorithm other than NUTS, and "inv_metric" for
#'   `metric = "unit_e"`. In a fit combined from several fits, a unit_e chain
#'   next to chains with a metric has a `NULL` element in the "inv_metric"
#'   list. Values read from Stan's printed adaptation output (rstan fits, and
#'   fits combined from several fits) have six significant digits by default.
#'   A cmdstanr unit_e chain carries no printed step size, so in a fit combined
#'   from several fits its step size is that of its last draw.
#' @keywords extract_info
#' @export
#' @examplesIf identical(Sys.getenv("BMM_EXAMPLES"), "true")
#' fit <- bmm(
#'   formula = bmmformula(c ~ 1, kappa ~ 1),
#'   data = data.frame(y = rsdm(1000)),
#'   model = sdm(resp_error = "y")
#' )
#'
#' fit_info(fit, "time")
fit_info <- function(fit, what) {
  UseMethod("fit_info")
}

#' @export
fit_info.brmsfit <- function(fit, what) {
  what <- match.arg(what, c("time", "time_mean", "inv_metric", "step_size"))
  stanfit <- fit$fit
  if (!inherits(stanfit, "stanfit")) {
    return(NULL)
  }
  switch(what,
    time = chain_times(stanfit),
    time_mean = if (!is.null(times <- chain_times(stanfit))) {
      colMeans(times[c("warmup", "sampling", "total")])
    },
    inv_metric = chain_adaptation(stanfit, "inv_metric"),
    step_size = chain_adaptation(stanfit, "step_size")
  )
}

# brms::combine_models() keeps the cmdstanr metadata of the first fit only, and
# a fit trimmed or refitted with chains = 0 keeps metadata of chains it no
# longer has, so the metadata is used only when it describes exactly the
# stanfit's chains. Each chain of the stanfit carries its own timing and
# adaptation output whatever the backend, and combine_models() concatenates the
# chains.
stored_metadata <- function(stanfit) {
  metadata <- attr(stanfit, "metadata")
  if (NROW(metadata$time$chains) == length(stanfit@sim$samples)) metadata
}

chain_times <- function(stanfit) {
  stored <- stored_metadata(stanfit)$time$chains
  if (!is.null(stored)) {
    return(stored)
  }
  elapsed <- lapply(stanfit@sim$samples, attr, "elapsed_time")
  if (length(elapsed) == 0 || any(lengths(elapsed) == 0)) {
    return(NULL)
  }
  elapsed <- do.call(rbind, elapsed)
  data.frame(
    chain_id = as.numeric(seq_len(nrow(elapsed))),
    warmup = unname(elapsed[, "warmup"]),
    sampling = unname(elapsed[, "sample"]),
    total = unname(rowSums(elapsed))
  )
}

chain_adaptation <- function(stanfit, what) {
  stored <- stored_metadata(stanfit)
  # cmdstanr stores an empty list for metric = "unit_e"
  if (!is.null(stored)) {
    return(if (length(stored[[what]])) stored[[what]])
  }
  parsed <- lapply(stanfit@sim$samples, function(chain) {
    info <- parse_adaptation_info(attr(chain, "adaptation_info"))
    info$step_size <- info$step_size %||% last_step_size(chain)
    info[[what]]
  })
  if (all(lengths(parsed) == 0)) {
    return(NULL)
  }
  stats::setNames(parsed, seq_along(parsed))
}

# the step size of the last draw, as adaptation_info holds none for a
# unit_e metric
last_step_size <- function(chain) {
  utils::tail(attr(chain, "sampler_params")$stepsize__, 1)
}

# the "# "-prefixed text Stan writes after warmup:
#   # Step size = 0.0981616
#   # Diagonal elements of inverse mass matrix:
#   # 0.0298361, 0.0410393
# and, for metric = "dense_e", "Elements of inverse mass matrix:" and a row per
# line. A non-finite element is printed as C++ writes it (nan, -nan, inf, and
# -nan(ind) with MSVC), and lines after the metric, such as "Elapsed Time", are
# not numbers.
parse_adaptation_info <- function(info) {
  lines <- unlist(strsplit(paste(info, collapse = "\n"), "\n"))
  lines <- trimws(sub("^#", "", lines))
  step_size <- grep("^Step size = ", lines, value = TRUE)
  header <- grep(
    "^(Diagonal elements|Elements) of inverse mass matrix:$", lines
  )
  inv_metric <- NULL
  if (length(header) == 1) {
    num <- paste0(
      "[-+]?(([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?",
      "|nan(\\(ind\\))?|inf(inity)?)"
    )
    rows <- utils::tail(lines, -header)
    rows <- rows[grepl(paste0("^", num, "(, *", num, ")*$"), rows,
      ignore.case = TRUE
    )]
    # MSVC prints NaN as -nan(ind), which as.numeric() does not read
    rows <- gsub("\\(ind\\)", "", rows, ignore.case = TRUE)
    rows <- lapply(strsplit(rows, ",", fixed = TRUE), as.numeric)
    if (length(rows)) {
      inv_metric <- if (grepl("^Diagonal", lines[header])) {
        rows[[1]]
      } else {
        do.call(rbind, rows)
      }
    }
  }
  list(
    step_size = if (length(step_size) == 1) {
      as.numeric(sub("^Step size = ", "", step_size))
    },
    inv_metric = inv_metric
  )
}

#' @export
fit_info.brmsfit_list <- function(fit, what) {
  .NotYetImplemented()
}

is_data_var <- function(x, data) {
  is.character(x) && length(x) == 1 && x %in% names(data)
}

is_try_warning <- function(x) {
  inherits(x, "warning")
}

is_bmmodel <- function(x) {
  inherits(x, "bmmodel")
}

is_supported_bmmodel <- function(x) {
  is_bmmodel(x) && inherits(x, model_names())
}

is_bmmfit <- function(x) {
  inherits(x, "bmmfit")
}

is_namedlist <- function(x) {
  nms <- names(x)
  is.list(x) && !is.null(nms) && all(nzchar(nms))
}

as_numeric_vector <- function(x) {
  out <- tryCatch(as.numeric(as.character(x)), warning = function(w) w)
  if (is_try_warning(out)) {
    stop2("Cannot coerce '{x}' to a numeric vector")
  }
  out
}

stop_quietly <- function() {
  opt <- options(show.error.messages = FALSE)
  on.exit(options(opt))
  stop()
}

# for some models it is faster to sample if the normalizing constant is calculated
# only once for all trials that have the same value for the predictors. Currently
# this is only used in the sdm model, and to work it requires that the
# data is ordered by the predictor variables. This function checks if the data is
# ordered by the predictors, and if not, it suggests to the user to sort the data
order_data_query <- function(model, data, formula) {
  sort_data <- getOption("bmm.sort_data", "check")
  predictors <- data_predictor_vars(data, formula)

  if (length(predictors) == 0) {
    return(data)
  }

  if (sort_data == "check" && !is_data_ordered(data, formula)) {
    message2(
      "\n\nData is not ordered by predictors.
      You can speed up the model estimation up to several times (!) by ordering \\
      the data by all your predictor columns.\n\n"
    )
    caution_msg <- paste(strwrap("* caution: if you chose Option 2, you need to be careful
      when using brms postprocessing methods that rely on the data order, such as
      generating predictions. Assuming you assigned the result of bmm() to a
      variable called `fit`, you can extract the sorted data from the fitted object
      with:\n\n   data_sorted <- fit$data", width = 80), collapse = "\n")
    caution_msg <- crayon::red(caution_msg)
    disable_msg <- glue("To disable this check and query, use options('bmm.sort_data' \\
      = TRUE) to always sort or options('bmm.sort_data' = FALSE) to never check nor \\
      prompt this question.")

    if (interactive()) {
      var <- utils::menu(
        c(
          "Yes (note: you will receive code to sort your data)",
          paste0(
            "Let bmm sort the data for you and continue with the faster model fitting ",
            crayon::red("(*)")
          ),
          paste0("No, I want to continue with the slower estimation\n\n",
            caution_msg,
            collapse = "\n"
          )
        ),
        title = "Do you want to stop and sort your data? (y/n): "
      )
      if (var == 1) {
        message2("Please sort your data by all predictors and then re-run the model.")
        data_name <- attr(data, "data_name")
        if (is.null(data_name)) {
          data_name <- deparse(substitute(data))
        }
        message2("To sort your data, use the following code:\n\n")
        message(crayon::green("library(dplyr)"))
        message(crayon::green(data_name, "_sorted <- ", data_name, " |> arrange(",
          paste(predictors, collapse = ", "),
          ")\n\n",
          sep = ""
        ))
        message2("Then re-run the model with the newly sorted data.\n\n{disable_msg}")
        stop_quietly()
      } else if (var == 2) {
        message(
          "Your data has been sorted by the following predictors: ",
          paste(predictors, collapse = ", "), "\n"
        )
        data <- data[do.call(order, data[predictors]), ]
      }
    }
    message2("\n\n{disable_msg}")
  } else if (isTRUE(sort_data)) {
    data <- data[do.call(order, data[predictors]), ]
    message(
      "\nYour data has been sorted by the following predictors: ",
      paste(predictors, collapse = ", "), "\n"
    )
    caution_msg <- paste(strwrap("* caution: you have set `sort_data=TRUE`. You need to be careful
        when using brms postprocessing methods that rely on the data order, such as
        generating predictions. Assuming you assigned the result of bmm() to a
        variable called `fit`, you can extract the sorted data from the fitted object
        with:\n\n   data_sorted <- fit$data", width = 80), collapse = "\n")
    caution_msg <- crayon::red(caution_msg)
    message(caution_msg)
  }
  data
}

data_predictor_vars <- function(data, formula) {
  dpars <- names(formula)
  predictors <- rhs_vars(formula)
  predictors <- predictors[not_in(predictors, dpars)]
  predictors[predictors %in% colnames(data)]
}

# when called from another function, it will return a vector of arguments that are
# missing from the call
missing_args <- function(which = -1) {
  parent_objects <- as.list(sys.frame(which))
  parent_args <- names(as.list(args(as.character(sys.call(which)[[1]]))))
  parent_args <- parent_args[!parent_args %in% c("...", "")]
  symbols <- names(parent_objects)[sapply(parent_objects, is.symbol)]
  missing <- symbols[symbols %in% parent_args]
  missing
}

# when called from another function, it will stop the execution if any of the
# required arguments are missing
stop_missing_args <- function() {
  missing <- missing_args(-2)
  fun <- as.character(sys.call(-1)[[1]])
  stopif(
    length(missing) > 0,
    "The following required arguments are missing in {fun}(): \\
          {paste(missing, collapse = ', ')}"
  )
}

# returns either x, or all variables that match the regular expression x
# @param x character vector or regular expression
# @param all_variables character vector of all variables within which to search
# @param regex logical. If TRUE, x is treated as a regular expression
get_variables <- function(x, all_variables, regex = FALSE) {
  if (!regex) {
    return(x)
  }

  variables <- all_variables[grep(x, all_variables)]
  stopif(
    length(variables) == 0,
    "No variables found that match the regular expression '{x}'"
  )
  variables
}

#' View or change global bmm options
#' @param sort_data logical. If TRUE, the data will be sorted by the predictors.
#'   If FALSE, the data will not be sorted, but sampling will be slower. If
#'   "check" (the default), `bmm()` will check if the data is sorted, and
#'   ask you via a console prompt if it should be sorted. **Default: "check"**
#' @param parallel logical. If TRUE, chains will be run in parallel. If FALSE,
#'   chains will be run sequentially. You can also set these value for each
#'   model separately via the argument `parallel` in `bmm()`. **Default:
#'   FALSE**
#' @param default_priors logical. If TRUE (default), the default bmm priors will
#'   be used. If FALSE, only the basic `brms` priors will be used. **Default:
#'   TRUE**
#' @param silent numeric. Verbosity level between 0 and 2. If 1 ( the default),
#'   most of the informational messages of compiler and sampler are suppressed.
#'   If 2, even more messages are suppressed. The actual sampling progress is
#'   still printed. **Default: 1**
#' @param color_summary logical. If TRUE, the summary of the model will be
#'  printed in color. **Default: TRUE**
#' @param reset_options logical. If TRUE, the options will be reset to their
#'   default values **Default: FALSE**
#' @param file_refit logical or character. Controls when `bmm()` re-uses a fit
#'  saved via its `file` argument. `TRUE` or "always" always refits, `FALSE` or
#'  "never" always re-uses the saved fit, and "on_change" re-uses it only while
#'  the Stan code and data are unchanged. See [bmm()] for details. **Default:
#'  FALSE**
#' @param step_size numeric or `FALSE`. The step size at which `bmm()` and
#'  `update()` start Stan's step-size search, passed as
#'  `control = list(step_size = )` (`stepsize` for the rstan and stanli
#'  backends). Stan's own starting value of 1 is far above the step sizes the hierarchical
#'  models in bmm adapt to, and the oversized trial steps of the search print
#'  `lkj_corr_cholesky_lpdf` and `von_mises_lpdf` exceptions at the start of
#'  warmup. The adapted step size and the posterior do not depend on the
#'  starting value. `FALSE` leaves the starting step size to Stan; a
#'  `step_size` (or `stepsize`) in the `control` list of `bmm()` always wins.
#'  **Default: 0.01**
#' @details The `bmm_options` function is used to view or change the current bmm
#'   options. If no arguments are provided, the function will return the current
#'   options. If arguments are provided, the function will change the options
#'   and return the old options invisibly. If you provide only some of the
#'   arguments, the other options will not be changed. The options are stored in
#'   the global options list and will be used by `bmm()` and other
#'   functions in the `bmm` package. Each of these options can also be set
#'   manually using the built-in `options()` function, by setting the
#'   `bmm.sort_data`,  `bmm.default_priors`, and `bmm.silent` options.
#'
#' @return A message with the current bmm options and their values, and
#'   invisibly returns the old options for use with on.exit() and friends.
#' @examples
#'
#' # view the current options
#' bmm_options()
#'
#' # change the options to always sort the data and to use parallel sampling
#' bmm_options(sort_data = TRUE, parallel = TRUE)
#'
#' # restore the default options
#' bmm_options(reset_options = TRUE)
#'
#' # you can change the options using the options() function as well
#' options(bmm.sort_data = TRUE, bmm.parallel = TRUE)
#' bmm_options()
#'
#' # reset the options to their default values
#' bmm_options(reset_options = TRUE)
#'
#' # bmm_options(sort_data = TRUE, parallel = TRUE) will also return the old options
#' # so you can use it with on.exit()
#' old_op <- bmm_options(sort_data = TRUE, parallel = TRUE)
#' on.exit(bmm_options(old_op))
#'
#' bmm_options(reset_options = TRUE)
#' @export
bmm_options <- function(sort_data, parallel, default_priors, silent,
                        color_summary, file_refit, step_size, reset_options = FALSE) {
  opts <- ls()
  stopif(
    !missing(step_size) && !isFALSE(step_size) &&
      !(is.numeric(step_size) && length(step_size) == 1 && is.finite(step_size) && step_size > 0),
    "step_size must be a single positive number, or FALSE to leave the starting \\
    step size to Stan"
  )
  stopif(
    !missing(sort_data) && sort_data != "check" && !is.logical(sort_data),
    "sort_data must be one of TRUE, FALSE, or 'check'"
  )
  stopif(
    !missing(parallel) && !is.logical(parallel),
    "parallel must either TRUE or FALSE"
  )
  stopif(
    !missing(default_priors) && !is.logical(default_priors),
    "default_priors must be either TRUE or FALSE"
  )
  stopif(
    !missing(silent) && (!is.numeric(silent) || silent < 0 || silent > 2),
    "silent must be one of 0, 1, or 2"
  )
  stopif(
    !missing(color_summary) && !is.logical(color_summary),
    "color_summary must be either TRUE or FALSE"
  )
  if (!missing(file_refit)) {
    validate_file_refit(file_refit)
  }

  # set default options if function is called for the first time or if reset_options is TRUE
  if (reset_options) {
    options(
      bmm.sort_data = "check",
      bmm.parallel = FALSE,
      bmm.default_priors = TRUE,
      bmm.silent = 1,
      bmm.color_summary = TRUE,
      bmm.file_refit = FALSE,
      bmm.step_size = 0.01
    )
  }

  # change options if arguments are provided. get argument name and loop over non-missing arguments
  op <- list()
  non_missing_args <- names(match.call())[-1]
  non_missing_args <- non_missing_args[!non_missing_args %in% "reset_options"]
  for (i in non_missing_args) {
    op[[paste0("bmm.", i)]] <- get(i)
  }

  old_op <- options(op)
  message2(
    "\nCurrent bmm options:\n",
    crayon::green(paste0(
      "  sort_data = ", getOption("bmm.sort_data"), "",
      "\n  parallel = ", getOption("bmm.parallel"),
      "\n  default_priors = ", getOption("bmm.default_priors"),
      "\n  silent = ", getOption("bmm.silent"),
      "\n  file_refit = ", getOption("bmm.file_refit"),
      "\n  step_size = ", getOption("bmm.step_size"),
      "\n  color_summary = ", getOption("bmm.color_summary"), "\n"
    )),
    "For more information on these options or how to change them, see help(bmm_options).\n"
  )
  invisible(old_op)
}

# an improved version of tryCatch that captures messages as well
# modified version of https://github.com/cran/admisc/blob/master/R/tryCatchWEM.R
tryCatch2 <- function(expr, capture = FALSE) {
  toreturn <- list()
  output <- withVisible(withCallingHandlers(
    tryCatch(expr, error = function(e) {
      toreturn$error <<- e$message
      NULL
    }),
    warning = function(w) {
      toreturn$warning <<- c(toreturn$warning, w$message)
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      toreturn$message <<- paste(toreturn$message, m$message, sep = "")
      invokeRestart("muffleMessage")
    }
  ))
  if (capture && output$visible && !is.null(output$value)) {
    toreturn$output <- utils::capture.output(output$value)
    toreturn$value <- output$value
  }
  if (length(toreturn) > 0) {
    return(toreturn)
  }
}

# resets the environments stored within an objects
reset_env <- function(object, env = NULL, ...) {
  UseMethod("reset_env")
}

#' @export
reset_env.bmmfit <- function(object, env = globalenv(), ...) {
  object$formula <- reset_env(object$formula, env)
  object$family <- reset_env(object$family, env)
  object$bmm$user_formula <- reset_env(object$bmm$user_formula, env)
  object
}

#' @export
reset_env.bmmformula <- function(object, env = globalenv(), ...) {
  # we loop this way instead of lapply or map because the latter
  # will drop the attributes and class of a bmmformula
  for (par in names(object)) {
    object[[par]] <- reset_env(object[[par]], env)
  }
  object
}

#' @export
reset_env.brmsformula <- function(object, env = globalenv(), ...) {
  object$formula <- reset_env(object$formula, env)
  for (par in names(object$pforms)) {
    object$pforms[[par]] <- reset_env(object$pforms[[par]], env)
  }
  if (!is.null(object$family)) {
    object$family <- reset_env(object$family, env)
  }
  object
}

#' @export
reset_env.formula <- function(object, env = globalenv(), ...) {
  # a bmm_nl_formula() needs the namespace to find its function
  if (!identical(environment(object), asNamespace("bmm"))) {
    environment(object) <- env
  }
  object
}

#' @export
reset_env.brmsfamily <- function(object, env = globalenv(), ...) {
  if (!is.null(object$env)) {
    object$env <- env
  }
  object
}

#' @export
reset_env.default <- function(object, env = NULL, ...) {
  object
}

# Remove all attributes of an object except those specified as protected
# @param x an R object
# @param protect a character vector of attribute names to keep. Default is
#   `c("names", "row.names", "class")`, which are the attributes that a
#   data.frame has by default.
# @return An R object with all attributes removed except those specified in
#   `protect`.
strip_attributes <- function(x, protect = c("names", "row.names", "class"),
                             recursive = FALSE) {
  to_remove <- names(attributes(x))
  to_remove <- to_remove[!to_remove %in% protect]
  attributes(x)[to_remove] <- NULL
  if (recursive && is.list(x)) {
    for (i in seq_along(x)) {
      x[[i]] <- strip_attributes(x[[i]], protect, recursive)
    }
  }
  x
}

# One warning for the old forms a call of bmm() can meet, fit_model() among
# them, as CONTRIBUTING.md asks one warning per user call
deprecated_args <- function(..., fit_model = FALSE) {
  dots <- list(...)
  stopif(
    "model_type" %in% names(dots),
    'The "model_type" argument was deprecated on Feb 3, 2024. Either:
         - See ?bmm for the new usage;
         - or install the old version of the package with:
           devtools::install_github("popov-lab/bmm@v0.0.1")'
  )
  parallel <- "parallel" %in% names(dots)
  old <- c(fit_model, parallel)
  warn_deprecated(
    c("fit_model()", "parallel")[old], c("bmm()", "cores")[old],
    since = "0.5.0", removed_in = "1.6.0",
    details = if (parallel) "`parallel = TRUE` is `cores = parallel::detectCores()`."
  )
}

# normalize the user-facing file_refit values to the three strings the rest of
# the package branches on. Called from the exported surfaces bmm() and
# bmm_options()
validate_file_refit <- function(file_refit) {
  # only a scalar non-NA logical is the TRUE/FALSE shorthand; NA, logical(0) and
  # multi-element logicals fall through to the character branch, where tolower()
  # keeps them out of the valid set and stopif() reports them
  if (is.logical(file_refit) && length(file_refit) == 1L && !is.na(file_refit)) {
    return(if (file_refit) "always" else "never")
  }
  file_refit <- tolower(file_refit)
  stopif(
    !isTRUE(file_refit %in% c("never", "always", "on_change")),
    'You have provided an invalid option for the file_refit argument.
    Valid options are: TRUE, FALSE, "never", "always" or "on_change"'
  )
  file_refit
}

try_read_bmmfit <- function(file) {
  if (is.null(file)) {
    return(NULL)
  }
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  stopif(!dir.exists(dirname(file)), "Cannot create directory for file.")

  out <- suppressWarnings(try(readRDS(file), silent = TRUE))
  if (is_try_error(out)) {
    return(NULL)
  }

  stopif(!is_bmmfit(out), "Object loaded via 'file' is not of class 'bmmfit'.")
  out$file <- file
  out
}

# the cached fit is compared against the Stan code and data that the current
# call would compile, which is why this can only run once fit_args exist. The
# `object`/`formula` swap is the same one standata.bmmformula() uses to turn
# bmm's fit_args into a brms call
bmmfit_needs_refit <- function(fit, fit_args, silent) {
  fit_args$object <- fit_args$formula
  fit_args$formula <- NULL
  brms::brmsfit_needs_refit(
    fit,
    sdata = brms::do_call(brms::standata, fit_args),
    scode = brms::do_call(brms::stancode, fit_args),
    data = fit_args$data,
    # a NULL algorithm skips the channel; brms compares it against the cached
    # fit's own field under a bare stopifnot(), so a fit saved without one would
    # otherwise abort with a raw error instead of falling back to the other
    # three channels
    algorithm = if (is.null(fit$algorithm)) {
      NULL
    } else {
      fit_args$algorithm %||% getOption("brms.algorithm", "sampling")
    },
    silent = silent
  )
}

try_save_bmmfit <- function(object, file, compress) {
  file <- check_rds_file(file)
  object$file <- file
  if (!is.null(file)) {
    saveRDS(object, file, compress = compress)
  }
  object
}

check_rds_file <- function(file) {
  if (is.null(file)) {
    return(NULL)
  }
  # tools::file_ext() gives NA for NA before R 4.6 and "" from R 4.6 on; the
  # second would save the fit as "NA.rds", so NA must stop here
  stopif(!is.character(file) || length(file) != 1 || is.na(file), "'file' must be a single string.")
  if (tools::file_ext(file) != "rds") {
    file <- paste0(file, ".rds")
  }
  file
}

# Identifiers a model cannot use for a parameter of a generated Stan program.
# The list was measured, not copied: each candidate was made a response
# category of an lnr_custom model and the generated program handed to
# rstan::stanc() (stanc 2.32.2, no threading) with the guard switched off; the
# threading names were found with stanc 2.40 on a threaded program. Stan's
# keywords are there, and so are the three names the surrounding code
# declares -- brms calls the response Y and writes a `lprior` accumulator, and
# bmm's per-row likelihood declares N.
# Several C++ keywords that Stan documents as reserved (class, new, template,
# ...) are accepted by stanc and are deliberately absent. Stan is
# case-sensitive, so the comparison against this list has to be too. The
# identifiers a model's own likelihood declares (rt, t, lp, ...) collide as
# well; each race model passes those to race_category_names().
.stan_reserved <- c(
  "array", "auto", "break", "cholesky_factor_corr", "cholesky_factor_cov",
  "complex", "continue", "corr_matrix", "cov_matrix", "data", "else",
  "false", "fatal_error", "for", "functions", "generated", "if", "in", "int",
  "lower", "matrix", "model", "multiplier", "offset", "ordered",
  "parameters", "positive_ordered", "print", "profile", "quantities", "real",
  "reject", "repeat", "return", "row_vector", "simplex", "static", "struct",
  "target", "then", "transformed", "true", "tuple", "typedef", "unit_vector",
  "until", "upper", "vector", "void", "while",
  "N", "Y", "lprior",
  # brms adds group-level effects to a parameter in a `for (n in 1:N)` loop
  "n",
  # brms declares these only under threading: the index sequence, the slice
  # bounds of partial_log_lik, its parameter pointer and the group-level loop
  # index
  "seq", "start", "end", "ptarget", "nn"
)

# like unlist, but keeps the final outcome a list of all
# elements of nested lists. Only works 1-level deep
unnest_list <- function(list_of_lists) {
  do.call(c, list_of_lists)
}
