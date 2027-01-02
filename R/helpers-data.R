############################################################################# !
# CHECK_DATA METHODS                                                     ####
############################################################################# !

#' @title Generic S3 method for checking data based on model type
#' @description Called by [bmm()] to automatically perform checks on the
#'   data depending on the model type. It will call the appropriate check_data
#'   methods based on the list of classes defined in the .model_* functions. For
#'   models with several classes listed, it will call the functions in the order
#'   they are listed. Thus, any operations that are common to a group of models
#'   should be defined in the appropriate check_data.* function, where \*
#'   corresponds to the shared class. For example, for the .model_imm_abc model,
#'   this corresponds to the following order of check_data.* functions:
#'   check_data() -> check_data.circular(), check_data.non_targets() the output of the
#'   final function is returned to bmm().
#' @param model A model list object returned from check_model()
#' @param data The user supplied data.frame containing the data to be checked
#' @param formula The user supplied formula
#' @return A data.frame with the same number of rows as the input data, but with
#'   additional columns added as necessary, any necessary transformations
#'   applied, and attributes added to the data.frame for later use. If you need
#'   to reuse variables created by the check_data.* functions in subsequent
#'   stages (e.g. in configure_model()), you can store and access them using the
#'   attr() function.
#' @export
#'
#' @keywords internal developer
#'
#' @examples
#' data <- oberauer_lin_2017
#' model <- sdm(resp_error = "dev_rad")
#' formula <- bmf(c ~ 1, kappa ~ 1)
#' checked_data <- check_data(model, data, formula)
check_data <- function(model, data, formula) {
  UseMethod("check_data")
}

#' @export
check_data.default <- function(model, data, formula) {
  data
}

# Formulas may use the columns check_data() adds as predictors, so the formula
# checks and bmm_data_check() must not call them unknown although the user's
# data lacks them. Methods chain with NextMethod(), as for revert_check_data()
built_data_columns <- function(model) {
  UseMethod("built_data_columns")
}

#' @exportS3Method
built_data_columns.default <- function(model) {
  character(0)
}

#' @exportS3Method
built_data_columns.non_targets <- function(model) {
  c("ss_numeric", NextMethod("built_data_columns"))
}

#' @export
check_data.bmmodel <- function(model, data, formula) {
  stopif(missing(data), "Data must be specified using the 'data' argument.")
  data_name <- attr(data, "data_name") %||% substitute_name(data, envir = eval(parent.frame()))
  # plyr registers as.data.frame.function, so with its namespace loaded (a
  # pp_check() loads it through bayesplot) a function coerces to a function
  # instead of failing; only a data frame counts as coerced
  data <- try(as.data.frame(data), silent = TRUE)
  stopif(is_try_error(data) || !is.data.frame(data),
         "Argument 'data' must be coercible to a data.frame.")
  stopif(!isTRUE(nrow(data) > 0L), "Argument 'data' does not contain observations.")

  attr(data, "data_name") <- data_name
  attr(data, "checked") <- TRUE
  NextMethod("check_data")
}

#' @export
check_data.circular <- function(model, data, formula) {
  resp_name <- model$resp_vars[[1]]
  stopif(
    not_in(resp_name, colnames(data)),
    "The response variable '{resp_name}' is not present in the data."
  )
  # newdata for a prediction can be NA in every row of the response, which leaves
  # no largest value to compare
  warnif(
    any(abs(data[[resp_name]]) > 2 * pi, na.rm = TRUE),
    "It appears your response variable is in degrees.
    The model requires the response variable to be in radians.
    The model will continue to run, but the results may be compromised."
  )

  NextMethod("check_data")
}

#' @export
check_data.non_targets <- function(model, data, formula) {
  nt_features <- model$other_vars$nt_features
  # rows at set size 1 hold NA in every non-target column
  warnif(
    any(abs(data[, nt_features]) > 2 * pi, na.rm = TRUE),
    "It appears at least one of your non_target variables are in degrees.
    The model requires these variable to be in radians.
    The model will continue to run, but the results may be compromised."
  )

  ss <- check_var_set_size(model$other_vars$set_size, data)
  # brms drops NA-response rows from a fit's stored frame, so the frame's maximum
  # set size can be below the fit's (#459), and newdata for a prediction can
  # stop at any set size; carry_fit_bounds() hands over the fit's bound. Only
  # revert_check_data() and check_newdata() set it, so data from bmm() and
  # update(newdata = ) is still checked against its own maximum
  max_set_size <- attr(data, "fit_max_set_size") %||% ss$max_set_size
  attr(data, "fit_max_set_size") <- NULL
  ss_numeric <- ss$ss_numeric

  stopif(
    ss$max_set_size > max_set_size,
    "The data hold a set size of {ss$max_set_size}, above the {max_set_size} \\
    the model was fitted with."
  )
  stopif(
    !isTRUE(all.equal(length(nt_features), max_set_size - 1)),
    "The number of columns for non-target values in the argument \\
    'nt_features' should equal max(set_size)-1"
  )

  .check_nt_na(data, nt_features, ss_numeric, "data")

  data$ss_numeric <- ss_numeric
  # what is left is NA past a trial's set size, the padding of displays of
  # different sizes. The likelihood reads only as many non-target columns as
  # a trial's set size has, so the padding value never enters it; it only has
  # to not be missing
  data[, nt_features][is.na(data[, nt_features])] <- 0

  attr(data, "max_set_size") <- max_set_size

  NextMethod("check_data")
}

# A trial's first set_size - 1 non-target columns hold the items it showed, so
# a value missing there cannot be filled in without inventing an item (#721).
# The columns past them may be NA. A trial whose set size is missing is left
# to the checks of the set size; brms drops it from a fit
.check_nt_na <- function(data, columns, set_size, what) {
  nt <- as.matrix(data[columns])
  shown_na <- is.na(nt) & col(nt) < set_size
  shown_na[is.na(shown_na)] <- FALSE
  bad <- columns[colSums(shown_na) > 0]
  rows <- which(rowSums(shown_na) > 0)
  listed <- paste(utils::head(rows, 5), collapse = ", ")
  if (length(rows) > 5) listed <- paste0(listed, ", ...")
  stopif(length(bad) > 0,
         "The {what}'s column(s) {collapse_comma(bad)} contain NA within the set size \\
         in {length(rows)} trial(s), row(s) {listed}: a trial's first set_size - 1 \\
         non-target columns need values, and NA may stand only past them. Fill in the \\
         missing values or drop those trials.")
}

# Shared by the EZ models, whose aggregated RT summaries obey the same rules.
# `used` marks the summaries the likelihood reads (ezdm 4par leaves a boundary
# without responses unused), so placeholders there are not rejected.
# `counts_only` says that the model keeps a row whose summaries are NA, through
# its response counts; the others drop such a row, so they offer no way out.
check_rt_summary_vars <- function(data, mean_rt, var_rt, used = TRUE,
                                  counts_only = FALSE) {
  mean_rt_values <- as.matrix(data[mean_rt])[used %in% TRUE]
  # typical RTs in seconds are 0.2-3s; values > 10 suggest milliseconds
  warnif(
    any(mean_rt_values > 10, na.rm = TRUE),
    "Some mean RT values are greater than 10. If your reaction times are in
    milliseconds, please convert them to seconds before fitting the model.
    The model assumes reaction times are measured in seconds."
  )
  stopif(
    any(mean_rt_values <= 0, na.rm = TRUE),
    "Mean RT values must be positive. Found non-positive values in the data."
  )
  non_positive <- as.matrix(data[var_rt]) <= 0 & used %in% TRUE
  rows <- which(rowSums(non_positive, na.rm = TRUE) > 0)
  bad <- which(colSums(non_positive, na.rm = TRUE) > 0)
  listed <- paste(utils::head(rows, 5), collapse = ", ")
  if (length(rows) > 5) listed <- paste0(listed, ", ...")
  way_out <- if (counts_only) {
    paste0(
      " To fit such a row, set that boundary's mean and variance of RT to NA (",
      paste0("'", mean_rt[bad], "' and '", var_rt[bad], "'", collapse = ", or "),
      "); it then enters the model through the response counts only."
    )
  } else {
    ""
  }
  stopif(
    length(rows) > 0,
    "Variance of RT must be positive. Found non-positive values in row(s) \\
    {listed} of {collapse_comma(var_rt[bad])}.{way_out}"
  )
}

# A summary whose SD is a few percent of its mean implies decisions of a few
# milliseconds, so its mean RT fixes its ndt; with ndt as intercept plus
# subject offset the two then move only along a narrow ridge. The mean of more
# trials fixes ndt more tightly, so the limit grows with sqrt(n). It stops at
# 8%: a cap of 10% flagged almost a quarter of 20-row data sets simulated from
# ordinary parameter values at 800+ trials. Below 30 trials, where the limit
# was not measured, the sample variance is too noisy to tell such a summary
# from chance, as at an ezdm 4par error boundary of a few responses. `n` is the
# number of trials behind each summary, `help` the model's help topic. Unused
# ezdm 4par boundaries may already hold the -1 placeholder, hence pmax().
check_near_constant_rt <- function(data, mean_rt, var_rt, n, help, used = TRUE) {
  near_constant <- which(rowSums(
    sqrt(pmax(as.matrix(data[var_rt]), 0)) / as.matrix(data[mean_rt]) <
      pmin(0.08, pmax(0.05, 0.05 * sqrt(n / 200))) & n >= 30 & used %in% TRUE,
    na.rm = TRUE
  ) > 0)
  warnif(
    length(near_constant) > 0,
    "In {length(near_constant)} row(s) ({toString(utils::head(near_constant, 10))}\\
    {if (length(near_constant) > 10) ', ...' else ''}), the standard deviation of the \\
    reaction times is very small relative to their mean (below 5% of the mean, \\
    more beyond 200 trials, up to 8% from 512; summaries of fewer than 30 trials \\
    are not checked). The model reads such a row \\
    as decisions of a few milliseconds and fixes its non-decision time almost \\
    exactly. With a random effect on ndt, e.g. ndt ~ 1 + (1 | id), the sampler may \\
    then run at the maximum treedepth and not converge. Check these rows for errors \\
    in the reaction time summaries; see 'Nearly constant reaction times' in ?{help}."
  )
}

# Non-integer n_trials is an error rather than a warning because brms's
# trials() term rejects it one step later with a message that names no column.
check_n_trials_var <- function(data, n_trials) {
  n_trials_values <- data[[n_trials]]
  stopif(
    any(n_trials_values <= 2, na.rm = TRUE),
    "Number of trials ('{n_trials}') must be larger than two."
  )
  stopif(
    any(n_trials_values %% 1 != 0, na.rm = TRUE),
    "Number of trials ('{n_trials}') must be whole numbers. Found non-integer values."
  )
}

check_var_set_size <- function(set_size, data) {
  stopif(
    length(set_size) > 1,
    "The set_size variable '{set_size}' must be a single numeric value or \\
    a single variable in your data. You provided a vector of length \\
    {length(set_size)}"
  )

  if (is_data_var(set_size, data)) {
    ss_numeric <- try(as_numeric_vector(data[[set_size]]), silent = TRUE)

    stopif(
      is_try_error(ss_numeric),
      "The set_size variable '{set_size}' must be coercible to a numeric \\
      vector. Did you code your set size as a character vector?"
    )

    max_set_size <- max(ss_numeric, na.rm = TRUE)
  } else {
    max_set_size <- try(as_one_integer(set_size), silent = TRUE)

    stopif(
      is_try_error(max_set_size) | is.logical(set_size),
      "The set_size variable '{set_size}' must be either a variable in your \\
       data or a single numeric value"
    )

    ss_numeric <- rep(max_set_size, nrow(data))
  }

  stopif(
    any(ss_numeric < 1 | ss_numeric %% 1 != 0, na.rm = TRUE),
    "Values of the set_size variable '{set_size}' must be positive whole numbers"
  )

  list(max_set_size = max_set_size, ss_numeric = ss_numeric)
}

# The checks on trial-level response times that models with a decision share.
# Rows with a missing RT or response are dropped; fast_rt_hint is the model's
# advice after the 0.100 s warning.
check_rt_data <- function(data, rt, response, fast_rt_hint) {
  stopif(
    not_in(rt, colnames(data)),
    "The RT variable '{rt}' is not present in the data."
  )
  stopif(
    not_in(response, colnames(data)),
    "The response variable '{response}' is not present in the data."
  )

  for (var in c(rt, response)) {
    is_missing <- is.na(data[[var]])
    if (any(is_missing)) {
      data <- data[!is_missing, , drop = FALSE]
      warning2("Some values in {var} were NA. These were removed from the analysis.")
    }
  }
  stopif(
    nrow(data) == 0L,
    "Every row has a missing value in '{rt}' or '{response}', so no \\
    observations are left."
  )

  stopif(
    !is.numeric(data[[rt]]),
    "The RT variable '{rt}' needs to be of type double or integer."
  )
  stopif(
    any(data[[rt]] <= 0),
    "Some reaction times are zero or negative, please check your data. \\
    The likelihood is zero for a response time that is not strictly \\
    greater than the non-decision time."
  )
  warnif(
    any(data[[rt]] > 10),
    "Your data contains reaction times larger than 10 seconds.\n
    Either you have passed reaction times in milliseconds, then please \\
    recode them to seconds and rerun the model.\n
    Or you have very long RTs in your data in which case you might want \\
    to consider outlier filtering."
  )
  warnif(
    any(data[[rt]] < 0.100),
    "Your data contains reaction times smaller than 0.100 seconds.\n
    {fast_rt_hint}"
  )

  data
}

# The decision as integer 0 (lower boundary) and 1 (upper boundary); a factor
# is read by its labels
code_dec_response <- function(x, response) {
  if (is.factor(x)) {
    x <- as.character(x)
  }

  if (is.numeric(x)) {
    stopif(
      any(!x %in% c(0, 1)),
      "The response variable '{response}' contains values other than 0 and 1.\n
      Please pass responses coded as 0 (lower boundary) and 1 (upper boundary)."
    )
    as.integer(x)
  } else if (is.logical(x)) {
    warning2(
      "The response variable is boolean and will be internally transformed ",
      "to an integer variable with values 0 for FALSE and 1 for TRUE."
    )
    as.integer(x)
  } else if (is.character(x)) {
    x <- tolower(x)
    stopif(
      any(!x %in% c("upper", "lower")),
      "The response variable '{response}' contains invalid character values.\n
      Please pass only 'upper' or 'lower' as response values, or use \\
      numeric coding (0 = lower, 1 = upper)."
    )
    warning2(
      "The response variable is a character variable and will be internally ",
      "transformed to an integer variable with 0 for 'lower' and 1 for 'upper'."
    )
    as.integer(x == "upper")
  } else {
    stop2(
      "The response variable '{response}' is of type '{typeof(x)}'.\n
      Please provide responses as integer (0/1), logical, character \\
      ('upper'/'lower'), or factor."
    )
  }
}

############################################################################# !
# HELPER FUNCTIONS                                                       ####
############################################################################# !
#' Calculate response error relative to non-target values
#'
#' @description Given a vector of responses, and the values of non-targets, this
#'   function computes the error relative to each of the non-targets.
#' @param data A `data.frame` object where each row is a single observation
#' @param response Character. The name of the column in `data` which contains
#'   the response
#' @param nt_features Character vector. The names of the columns in `data` which
#'   contain the values of the non-targets
#' @keywords transform
#' @return A `data.frame` with n*m rows, where n is the number of rows of `data`
#'   and m is the number of non-target variables. It preserves all other columns
#'   of `data`, except for the non-target locations, and adds a column `y_nt`,
#'   which contains the transformed response error relative to the non-targets
#'
#' @export
#'
#' @examples
#' data <- oberauer_lin_2017
#' data <- calc_error_relative_to_nontargets(data, "dev_rad", paste0("col_nt", 1:7))
#' hist(data$y_nt, breaks = 100)
#'
calc_error_relative_to_nontargets <- function(data, response, nt_features) {
  y <- y_nt <- non_target_name <- non_target_value <- NULL
  stopif(
    !requireNamespace("tidyr", quietly = TRUE),
    'The "tidyr" package is required for this functionality'
  )
  data <- tidyr::gather(data, non_target_name, non_target_value, eval(nt_features))
  data$y_nt <- wrap(data[[response]] - data[["non_target_value"]])
  data
}

#' @title Wrap angles that extend beyond (-pi;pi)
#' @description On the circular space, angles can be only in the range (-pi;pi
#'   or -180;180). When subtracting angles, this can result in values outside of
#'   this range. For example, when calculating the difference between a value of
#'   10 degrees minus 340 degrees, this results in a difference of 330 degrees.
#'   However, the true difference between these two values is -30 degrees. This
#'   function wraps such values, so that they occur in the circle
#' @param x A numeric vector, matrix or data.frame of angles to be wrapped. In
#'   radians (default) or degrees.
#' @param radians Logical. Is x in radians (default=TRUE) or degrees (FALSE)
#' @return An object of the same type as x
#' @keywords transform
#' @export
#' @examples
#' x <- runif(1000, -pi, pi)
#' y <- runif(1000, -pi, pi)
#' diff <- x - y
#' hist(diff)
#' wrapped_diff <- wrap(x - y)
#' hist(wrapped_diff)
#'
wrap <- function(x, radians = TRUE) {
  stopif(!isTRUE(radians) && !isFALSE(radians), "Argument 'radians' must be TRUE or FALSE.")
  if (radians) {
    return(((x + pi) %% (2 * pi)) - pi)
  }
  ((x + 180) %% (2 * 180)) - 180
}

#' @title Convert degrees to radians or radians to degrees.
#' @description The helper functions `deg2rad` and `rad2deg` should add
#' convenience in transforming data from degrees to radians and from radians to
#' degrees.
#'
#' @name circle_transform
#' @param deg A numeric vector of values in degrees.
#' @param rad A numeric vector of values in radians.
#' @return A numeric vector of the same length as `deg` or `rad`.
#' @keywords transform
#' @export
#' @examples
#' degrees <- runif(100, min = 0, max = 360)
#' radians <- deg2rad(degrees)
#' degrees_again <- rad2deg(radians)
deg2rad <- function(deg) {
  deg * pi / 180
}

#' @rdname circle_transform
#' @export
rad2deg <- function(rad) {
  rad * 180 / pi
}

#' @title Stan data for `bmm` models
#' @description Given the `model`, the `data` and the `formula` for the model,
#'   this function will return the combined stan data generated by `bmm` and
#'   `brms`
#' @inheritParams bmm
#' @aliases standata
#' @param object A `bmmformula` object
#' @param ... Further arguments passed to [brms::standata()]. See the
#'   description of [brms::standata()] for more details
#' @return A named list of objects containing the required data to fit a bmm
#'   model with Stan.
#' @seealso [bmm_models()], [brms::standata()]
#' @keywords extract_info
#' @examples
#' sdata1 <- standata(bmf(c ~ 1, kappa ~ 1),
#'   data = oberauer_lin_2017,
#'   model = sdm(resp_error = "dev_rad")
#' )
#' str(sdata1)
#' @importFrom brms standata
#' @export
standata.bmmformula <- function(object, data, model, ...) {
  dots <- list(...)
  local_brms_threads(dots)
  configure_options(dots)
  cfg <- configure_fit(object, data, model, until = "model")
  # the prior skips configure_prior() here, so priors written for an older
  # parameterisation are translated before brms checks them
  if (!is.null(dots$prior)) {
    dots$prior <- translate_deprecated_priors(cfg$model, cfg$config_args$formula, dots$prior)
  }
  call_brms_extractor(brms::standata, cfg, dots)
}

#' @title Stan data of a fitted `bmm` model
#' @description The prediction methods of `brms`, such as [brms::log_lik()],
#'   [brms::posterior_predict()], [brms::posterior_epred()],
#'   [brms::predict.brmsfit()], [brms::fitted.brmsfit()] and [brms::loo()],
#'   turn `newdata` into Stan data through `standata()`. For a `bmmfit`,
#'   `newdata` can be in the layout of the data you gave to [bmm()]: the
#'   columns `bmm` built from those data when it fitted the model are built
#'   again. Rows of the fit's model frame,
#'   `fit$data`, are used as they are.
#' @param object A `bmmfit` object
#' @param newdata An optional data frame, in the layout of the data given to
#'   [bmm()] or a subset of the rows of `object$data`. Its rows keep their
#'   order. When `newdata` is in the layout given to [bmm()], the columns
#'   `bmm` builds itself are built again, and a column of `newdata` with one
#'   of those names is replaced.
#' @param ... Further arguments passed to [brms::standata()]
#' @return A named list of objects containing the data to evaluate the model
#'   with Stan.
#' @seealso [brms::standata()], [bmm()]
#' @keywords extract_info
#' @export
standata.bmmfit <- function(object, newdata = NULL, ...) {
  if (!is.null(newdata)) {
    newdata <- prepare_newdata(object$bmm$model, newdata, object)
  }
  NextMethod()
}

# newdata in the layout the fit's model frame has, which is what brms reads
prepare_newdata <- function(model, newdata, fit) {
  UseMethod("prepare_newdata")
}

#' @exportS3Method
prepare_newdata.default <- function(model, newdata, fit) {
  if (lacks_built_columns(fit, newdata)) check_newdata(fit, newdata) else newdata
}

# The model frame holds the columns check_data() built, and data in the layout
# given to bmm() lack some of them. Slices of the frame carry them all: those
# of kfold() and reloo(), and the grids that conditional_effects() and
# native_parameters() cut from it. So does any newdata for a model that
# builds no columns, which brms then checks as it always did
lacks_built_columns <- function(object, newdata) {
  !is.null(newdata) && any(not_in(
    intersect(built_data_columns(object$bmm$model), names(object$data)),
    names(newdata)
  ))
}

# brms returns predictions in the rows of newdata, so the data are not sorted,
# and a check_data() method that dropped or reordered rows would misalign them
# without an error. The `prediction_newdata` mark tells the checks of what the
# data can estimate (both stimuli for the SDT models, one set size for a
# capacity rule) that nothing is estimated from these data; it lives only for
# this check_data() call
check_newdata <- function(object, newdata) {
  withr::local_options(bmm.sort_data = FALSE)
  newdata <- carry_fit_bounds(object$bmm$model, as.data.frame(newdata), object$data)
  attr(newdata, "prediction_newdata") <- TRUE
  checked <- check_data(object$bmm$model, newdata, object$bmm$user_formula)
  attr(checked, "prediction_newdata") <- NULL
  stopif(
    !identical(row.names(checked), row.names(newdata)),
    "Preparing 'newdata' for this model changed its rows. Please report this \\
    as a bug of bmm."
  )
  checked
}

# Data checked against a fit rather than on its own: the fit's stored frame in
# update() and newdata for a prediction. Both can lack the largest set size
# the fit was made with, which check_data() would then take from the data.
# `frame` is the fit's model frame, which is `data` itself on the stored-frame
# path
carry_fit_bounds <- function(model, data, frame = data) {
  UseMethod("carry_fit_bounds")
}

#' @exportS3Method
carry_fit_bounds.default <- function(model, data, frame = data) {
  data
}

# nt_features passed the check when the fit was made, so the fit's largest set
# size is one more than their number. Derived rather than stored on the fit, so
# fits saved before #459 was fixed are covered too
#' @exportS3Method
carry_fit_bounds.non_targets <- function(model, data, frame = data) {
  attr(data, "fit_max_set_size") <- length(model$other_vars$nt_features) + 1
  data
}

# Trial rows of sdt_ranking() with a set-size column learn the number of ranks
# from the data, and those of sdt_cdp() learn from them whether there are guess
# categories. A subset without the largest set size or without a 'guess'
# judgment would then give Y fewer columns than the fit has, which brms refuses.
# Read from the fit's Y rather than stored on the model, so every fit made with
# trial rows is covered
#' @exportS3Method
carry_fit_bounds.sdt_ranking <- function(model, data, frame = data) {
  if (is_trial_level(model)) {
    attr(data, "fit_n_ranks") <- ncol(frame$Y)
  }
  data
}

#' @exportS3Method
carry_fit_bounds.sdt_cdp <- function(model, data, frame = data) {
  if (is_trial_level(model)) {
    attr(data, "fit_has_guess") <- .sdt_cdp_has_guess_cols(model, frame$Y)
  }
  data
}

# check if the data is sorted by the predictors
is_data_ordered <- function(data, formula) {
  predictors <- data_predictor_vars(data, formula)
  if (length(predictors) == 0) {
    return(TRUE)
  }
  data <- data[predictors]
  if (length(predictors) > 1) {
    gr_idx <- do.call(paste, c(data, list(sep = "_")))
  } else {
    gr_idx <- unlist(data)
  }
  !has_nonconsecutive_duplicates(gr_idx)
}

# checks if all repetitions of a given value are consecutive in a vector
# by iterating over unique values and checking if all their positions are
# consecutive
has_nonconsecutive_duplicates <- function(vec) {
  unique_vals <- unique(vec)
  cond <- TRUE
  for (val in unique_vals) {
    positions <- which(vec == val)
    cond <- cond & all(diff(positions) == 1)
  }
  !cond
}
