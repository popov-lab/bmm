############################################################################# !
# MODELS                                                                 ####
############################################################################# !

# The response categories as judgment and confidence pairs, in the order the
# multinomial likelihood expects: new(1..n_new), [guess], know, remember, with
# the old blocks on the unified confidence scale n_new+1..K. Single source of
# truth for the count columns (check_data, aggregate_sdt_cdp_data(),
# rsdt_cdp()) and for the category of each trial row
.sdt_cdp_category_table <- function(n_new, n_old, has_guess) {
  blocks <- c(if (has_guess) "guess", "know", "remember")
  data.frame(
    judgment = c(rep("new", n_new), rep(blocks, each = n_old)),
    confidence = c(seq_len(n_new), rep(n_new + seq_len(n_old), length(blocks)))
  )
}

.sdt_cdp_response_cols <- function(n_new, n_old, has_guess, response = "") {
  cats <- .sdt_cdp_category_table(n_new, n_old, has_guess)
  paste0(response, cats$judgment, cats$confidence)
}

.sdt_cdp_judgments <- c("new", "remember", "know", "guess")

.sdt_cdp_check_judgments <- function(judg) {
  bad <- setdiff(unique(judg), .sdt_cdp_judgments)
  stopif(length(bad) > 0,
         "Judgment values {collapse_comma(bad)} not allowed; use \\
         {collapse_comma(.sdt_cdp_judgments)}")
}

# the category of each trial, the row of its judgment and confidence in the
# category table; NA for a pair off the scale
.sdt_cdp_category_index <- function(judg, conf, n_new, n_old, has_guess) {
  cats <- .sdt_cdp_category_table(n_new, n_old, has_guess)
  match(paste(judg, conf), paste(cats$judgment, cats$confidence))
}

.model_sdt_cdp <- function(response = NULL, stimulus = NULL,
                           n_new = NULL, n_old = NULL, dist = "normal",
                           threshold_type = "parsimonious",
                           judgment = NULL, confidence = NULL,
                           links = NULL, call = NULL, ...) {
  dist_int <- .sdt_dist_id(dist)
  thresh_type_int <- match(threshold_type, .sdt_threshold_types)

  # Threshold parameters are either a single `spacing` (parsimonious/equidistant)
  # or the K - 2 interval widths `deltaN` (log_distance), named in interval
  # order as in sdt_rating. They must be declared here so
  # configure_prior/create_initfun see them.
  thr_parts <- .sdt_threshold_parameter_parts(n_new + n_old, threshold_type)

  parameters <- c(
    list(
      dfam = paste0(
        "Familiarity sensitivity: target mean on the familiarity axis, in ",
        "lure-SD units (d' on that axis, where targets and lures share SD 1)"
      ),
      drec = paste0(
        "Recollection sensitivity: target mean on the recollection axis, in ",
        "lure-SD units. The target SD is exp(sigmar), so once sigmar is ",
        "estimated drec is not the d_a the other SDT models report as d"
      ),
      criterion = "Response bias: old/new boundary on the strength (F+R) axis"
    ),
    thr_parts$parameters,
    list(
      rcrit = "Remember criterion: threshold on the recollection axis",
      sigmar = paste0(
        "Log SD of the recollection target distribution, so exp(sigmar) is the ",
        "SD and 0 means SD = 1"
      ),
      rho = paste0(
        "Familiarity-recollection correlation on an unconstrained scale; ",
        "tanh(rho) is the correlation and 0 means independent processes"
      ),
      kcrit = paste0(
        "Know criterion: threshold on the familiarity axis that splits Know from ",
        "Guess. Active only when the data include 'guess' counts"
      )
    )
  )
  # sd rates as elsewhere in the SDT family, one per parameter meaning: rate 1
  # for the two sensitivities, as for d, and rate 2 for the criteria and for
  # the parameters Stan reads through a transformation (exp(sigmar), tanh(rho)),
  # as for criterion and sdratio.
  default_priors <- c(
    list(
      dfam = list(main = "normal(1, 1)", effects = "normal(0, 0.5)", sd = "exponential(1)"),
      drec = list(main = "normal(1, 1)", effects = "normal(0, 0.5)", sd = "exponential(1)"),
      criterion = list(main = "normal(0, 1.5)", effects = "normal(0, 0.5)", sd = "exponential(2)")
    ),
    thr_parts$default_priors,
    list(
      rcrit = list(main = "normal(0, 1)", effects = "normal(0, 0.5)", sd = "exponential(2)"),
      sigmar = list(main = "normal(0, 0.5)", effects = "normal(0, 0.3)", sd = "exponential(2)"),
      rho = list(main = "normal(0, 0.5)", effects = "normal(0, 0.3)", sd = "exponential(2)"),
      kcrit = list(main = "normal(0, 1)", effects = "normal(0, 0.5)", sd = "exponential(2)")
    )
  )
  param_links <- c(
    list(dfam = "identity", drec = "identity", criterion = "identity"),
    thr_parts$param_links,
    list(rcrit = "identity", sigmar = "identity", rho = "identity",
         kcrit = "identity")
  )
  # sigmar, rho, and kcrit are fixed off by default (equal recollection variance,
  # independent processes, no Know/Guess split) and freed through the formula.
  fixed_parameters <- list(sigmar = 0, rho = 0, kcrit = -100)

  trial_level <- !is.null(judgment)
  requirements <- if (trial_level) {
    paste0(
      "Provide one row per trial with the following columns:", "\n\n",
      "  - judgment: 'new', 'know' or 'remember', and optionally 'guess'", "\n",
      "  - confidence: a whole number on the unified confidence scale, ",
      "1 ... n_new for 'new' judgments and n_new+1 ... n_new+n_old for the ",
      "others", "\n",
      "  - stimulus: 0 = new/lure, 1 = old/target", "\n\n",
      "'guess' judgments in the data switch on the Know/Guess split, as ",
      "`guess<k>` count columns do for aggregated data"
    )
  } else {
    paste0(
      "Provide aggregated data with one row per cell (unique combination of ",
      "predictors and stimulus class) and one integer count column per response ",
      "category:", "\n\n",
      "  - `new1` ... `new<n_new>` for 'new' judgments", "\n",
      "  - `know<k>` and `remember<k>` (and optionally `guess<k>`) for 'old' ",
      "judgments, with k on the unified confidence scale n_new+1 ... ",
      "n_new+n_old", "\n",
      "  - an optional common column prefix is set via `response`", "\n",
      "  - stimulus: 0 = new/lure, 1 = old/target", "\n\n",
      "Use aggregate_sdt_cdp_data() to build these columns from long-format ",
      "(trial-level) data"
    )
  }

  init_ranges <- list(
    dfam = c(0.3, 1.0), drec = c(0.3, 1.0), criterion = c(-0.3, 0.3),
    rcrit = c(-0.5, 0.5), sigmar = c(-0.1, 0.1), rho = c(-0.2, 0.2),
    kcrit = c(-1.0, 0.0)
  )
  for (p in names(thr_parts$parameters)) {
    init_ranges[[p]] <- if (p == "spacing") c(-0.7, -0.2) else c(-0.5, 0.2)
  }

  out <- structure(
    list(
      resp_vars = if (trial_level) nlist(judgment, confidence) else nlist(response),
      other_vars = nlist(stimulus, dist, dist_int, threshold_type,
                         thresh_type_int, n_new, n_old, trial_level),
      domain = "Long-term memory",
      task = "Detection, recognition and confidence judgments",
      name = "Continuous Dual-Process Signal Detection Theory Model",
      citation = glue(
        "Wixted, J. T., & Mickes, L. (2010). A continuous dual-process model ",
        "of remember/know judgments. Psychological Review, 117(4), 1025-1054. ",
        "https://doi.org/10.1037/a0020874"
      ),
      version = "NA",
      requirements = requirements,
      parameters = parameters,
      links = param_links,
      fixed_parameters = fixed_parameters,
      default_priors = default_priors,
      init_ranges = init_ranges,
      functions = list(density = "dsdt_cdp", generator = "rsdt_cdp")
    ),
    class = c("bmmodel", "sdt", "sdt_cdp"),
    call = call
  )
  set_links(out, links)
}

# `sigmar`, `rho` and `kcrit` are fixed off by default, and their fixed values
# mean what they mean only on the identity link: exp(0) = 1 is equal
# recollection variance, tanh(0) = 0 is independence, and inv_logit(-100) is
# the switched-off Know/Guess split. The threshold parameters are read through
# exp() in the same way as in sdt_rating. The two sensitivities, the old/new
# criterion and the Remember criterion fix nothing and stay settable.
#' @exportS3Method
settable_links.sdt_cdp <- function(model) {
  c("dfam", "drec", "criterion", "rcrit")
}

# the links are applied by substituting the inverse link into the multinomial
# formula (.sdt_cdp_logmu_args), so the model can honour inv_link()'s links,
# not every link a brms family can emit
#' @exportS3Method
settable_link_functions.sdt_cdp <- function(model) {
  eval(formals(inv_link)$link)
}


#' @title Continuous Dual-Process Signal Detection Theory Model
#' @name sdt_cdp
#' @details `r model_docs(.model_sdt_cdp())`
#'
#' The continuous dual-process model (Wixted & Mickes, 2010) assumes two
#' continuous memory signals per item, Familiarity (F) and Recollection (R),
#' with correlation `tanh(rho)`. Old/new confidence is read off the aggregate
#' strength S = F + R; the Remember/Know judgment splits "old" responses on R
#' (against `rcrit`); an optional Know/Guess split uses F (against `kcrit`).
#'
#' **Response format.** The model is fit to aggregated counts, like
#' [sdt_rating()]: one row per cell (e.g. participant x stimulus class x
#' condition) and one integer count column per response category. The columns
#' follow a fixed naming scheme -- `new1 ... new<n_new>` for "new" judgments,
#' and `know<k>` / `remember<k>` (optionally `guess<k>`) for "old" judgments,
#' where `k` runs over the unified confidence scale `n_new + 1 ...
#' n_new + n_old` (1 = most confident "new", K = most confident "old") -- so
#' the constructor only needs the numbers of confidence levels, not a long
#' vector of column names. An optional common prefix is set via `response`
#' (e.g. `response = "cdp_"` for columns `cdp_new1`, `cdp_know2`, ...). Use
#' [aggregate_sdt_cdp_data()] to build these columns from long-format
#' (trial-level or count) data; [rsdt_cdp()] generates them directly. The
#' numbers of "new" and "old" confidence levels need not be equal (e.g. the
#' 1-new / 5-old scale of Rotello et al., 2005). Whether the Know/Guess split
#' is modelled is **driven by the data**: include `guess<k>` columns to fit
#' the three-way Remember/Know/Guess model.
#'
#' **One row per trial.** Name the columns holding each trial's judgment
#' (`"new"`, `"know"`, `"remember"`, optionally `"guess"`) and its confidence
#' on the unified scale in `judgment` and `confidence`; the model then needs no
#' count columns, and `guess` judgments in the data switch on the Know/Guess
#' split.
#' `r model_docs(.model_sdt_cdp(n_new = 3, n_old = 3, judgment = "judgment", confidence = "confidence"), components = "trial_level")`
#'
#' **Validation.** bmm 1.5.0 has no simulation-based calibration or
#' parameter-recovery study of `sdt_cdp()`, for one row per trial or for count
#' columns. What has been checked: the category probabilities of the Stan code
#' against an R implementation, and that implementation against numerical
#' integration, for all judgment categories down to probabilities of about
#' 1e-13.
#'
#' **Variants via the formula.** By default `sigmar`, `rho`, and `kcrit` are
#' fixed (equal recollection variance, independent F and R, no Know/Guess
#' split), recovering the classic independent-process CDP. Free them through the
#' formula:
#' \itemize{
#'   \item `sigmar ~ 1` estimates unequal recollection variance.
#'   \item `rho ~ 1` estimates the within-item F-R correlation; `rho` also
#'     accepts predictors (e.g. `rho ~ condition`), bounded to (-1, 1) via an
#'     internal `tanh`. This structural, within-item correlation is distinct
#'     from a between-subject correlation of random effects, which is available
#'     separately through brms syntax such as `(1 |p| id)` on any parameter.
#'   \item `kcrit ~ 1` estimates the Know/Guess criterion. The data must then
#'     contain the `guess<k>` count columns, and data with those columns must
#'     free `kcrit`: with `kcrit` at its fixed value every Guess response has
#'     probability 0, so [bmm()] refuses that combination. The fixed value
#'     -100 is a sentinel that switches the split off; [dsdt_cdp()] and
#'     [rsdt_cdp()] use `kcrit = NULL` for the same purpose.
#' }
#'
#' In the three-way model a Guess response in confidence bin k is possible
#' only while `rcrit + kcrit` exceeds the lower threshold of that bin,
#' because Guess needs R below `rcrit` and F below `kcrit`, so S = F + R below
#' their sum. Below that boundary the Guess category has probability 0, and
#' when `rcrit` (or `kcrit`) varies across participants the posterior explores
#' it: hierarchical Remember/Know/Guess fits can report divergent transitions
#' near this boundary without biased estimates. If they do, raise
#' `adapt_delta` (0.95 or 0.99), give `rcrit` a tighter group-level prior, or
#' check which participants' Guess counts in the top bins drive it. The
#' Remember/Know model has no such boundary.
#'
#' The kernel's gradient is wrong, with the value right, on two measure-zero
#' sets that `init = 0` starts on (a threshold exactly on the strength mean,
#' and `rcrit == kcrit`); bmm's own initial values avoid them, and a fit
#' started on them walks off in its first step.
#'
#' @section Sensitivity scales:
#' `dfam` and `drec` are the target means \eqn{\mu_F} and \eqn{\mu_R} of
#' Wixted and Mickes (2010), each in units of the lure SD on its own axis, so
#' estimates can be compared with the values they report. On the familiarity
#' axis targets and lures both have SD 1, and `dfam` is \eqn{d'} there.
#' On the recollection axis the target SD is `exp(sigmar)`, so `drec` is
#' standardized by the lure SD alone. With `sigmar` fixed at 0 it is
#' \eqn{d'} as well; with `sigmar` estimated it is not the balanced index
#' \eqn{d_a} that [sdt_yn()] and [sdt_rating()] report as `d`.
#'
#' This matters when `drec` is compared across conditions whose `sigmar`
#' differs: a difference in the recollection SD alone can then appear as a
#' credible difference in `drec`, the problem the sensitivity section of
#' [sdt_yn()] describes for \eqn{d'}. To compare such conditions, compute the
#' balanced recollection sensitivity from the posterior draws as
#' `drec / sqrt((1 + exp(2 * sigmar)) / 2)`, or give `sigmar` the same formula
#' in every condition being compared.
#'
#' Neither `dfam` nor `drec` is the discriminability of the old/new decision,
#' which is read off the aggregate strength \eqn{F + R} and depends on both
#' sensitivities, on `sigmar` and on `rho`.
#'
#' When no Remember/Know split is available (confidence ratings only), use
#' [sdt_rating()] instead.
#'
#' @param response An optional common prefix for the response count columns
#'   (default `""`, i.e. the bare canonical names `new1`, `know2`, ... that
#'   [aggregate_sdt_cdp_data()] and [rsdt_cdp()] produce).
#' @param stimulus The name of the variable coding the stimulus type.
#'   Must be coded as 0 (new/lure) and 1 (old/target).
#' @param n_new,n_old Integer numbers of "new" and "old" confidence levels.
#'   Together with `response` they determine the response count columns and
#'   the threshold parameters.
#' @param dist The noise distribution. Only `"normal"` is currently supported
#'   (the CDP model is inherently Gaussian).
#' @param threshold_type Character. Threshold parameterization on the strength
#'   axis: `"parsimonious"` (default) and `"equidistant"` use a single `spacing`
#'   parameter; `"log_distance"` (Paulewicz & Blaut, 2022) estimates the
#'   `n_new + n_old - 2` distances between adjacent thresholds freely, each as a
#'   `deltaN` parameter on the log scale (the log width of the interval between
#'   thresholds `N` and `N + 1`, as in [sdt_rating()]). `criterion` stays on the
#'   old/new boundary, threshold `n_new`.
#' @param links A named list of link functions for the parameters, e.g.
#'   `links = list(drec = "log")`. Only `dfam`, `drec`, `criterion` and `rcrit`
#'   can be set, to `"log"`, `"softplus"`, `"logit"`, `"probit"` or
#'   `"identity"`, the links the model can invert inside its formula. `sigmar`, `rho`,
#'   `kcrit` and the threshold parameters keep their identity links, because
#'   their fixed values and the model's own transformations (`exp()`, `tanh()`)
#'   assume it. A positive-range link (`"log"`, `"softplus"`) on `criterion` or
#'   `rcrit` states that the criterion is positive: the sampler then starts
#'   next to 0 on the native scale and cannot reach negative values.
#' @param judgment,confidence For one row per trial, the names of the columns
#'   holding each trial's judgment (`"new"`, `"know"`, `"remember"`, or
#'   `"guess"`) and its confidence on the unified scale (1 to `n_new` for
#'   "new" judgments, `n_new + 1` to `n_new + n_old` for the others). Leave
#'   both `NULL` for aggregated count columns.
#' @param ... used internally for testing, ignore it
#' @return An object of class `bmmodel`
#' @references
#' Wixted, J. T., & Mickes, L. (2010). A continuous dual-process model of
#'   remember/know judgments. \emph{Psychological Review}, \emph{117}(4),
#'   1025--1054. \doi{10.1037/a0020874}
#'
#' Paulewicz, B., & Blaut, A. (2022). The general causal cumulative model of
#'   ordinal response. \emph{PsyArXiv}. \doi{10.31234/osf.io/e7a3x}
#'
#' Rotello, C. M., Macmillan, N. A., Reeder, J. A., & Wong, M. (2005). The
#'   remember response: Subject to bias, graded, and not a process-pure
#'   indicator of recollection. \emph{Psychonomic Bulletin & Review},
#'   \emph{12}(5), 865--873. \doi{10.3758/BF03196778}
#' @keywords bmmodel
#' @export
#' @examples
#' \dontrun{
#' # Simulate a Remember/Know data set (3 new + 3 old confidence levels) for
#' # 20 subjects: rsdt_cdp() returns the count columns sdt_cdp() expects
#' dat <- expand.grid(id = 1:20, stimulus = c(0L, 1L))
#' thresholds <- c(-1.1, -0.5, 0, 0.6, 1.3)
#' dat <- cbind(dat, rsdt_cdp(nrow(dat), 200, dat$stimulus,
#'                            dfam = 0.8, drec = 1.0,
#'                            thresholds = thresholds, rcrit = 0.7,
#'                            n_new = 3))
#'
#' model <- sdt_cdp(stimulus = "stimulus", n_new = 3, n_old = 3)
#'
#' fit <- bmm(
#'   formula = bmf(dfam ~ 1, drec ~ 1, criterion ~ 1,
#'                 spacing ~ 1, rcrit ~ 1),
#'   data = dat, model = model, backend = "cmdstanr"
#' )
#'
#' # Estimate unequal recollection variance and the F-R correlation
#' fit_uv <- bmm(
#'   formula = bmf(dfam ~ 1, drec ~ 1, criterion ~ 1,
#'                 spacing ~ 1, rcrit ~ 1, sigmar ~ 1, rho ~ 1),
#'   data = dat, model = model, backend = "cmdstanr"
#' )
#' }
sdt_cdp <- function(response = "", stimulus, n_new, n_old, dist = "normal",
                    threshold_type = c("parsimonious", "equidistant",
                                       "log_distance"),
                    links = NULL, judgment = NULL, confidence = NULL, ...) {
  call <- match.call()
  .check_constructor_dots(list(...))
  stop_missing_args()
  threshold_type <- match.arg(threshold_type)
  stopif(!identical(dist, "normal"),
         "sdt_cdp currently supports only dist = 'normal'; other noise \\
         distributions are deferred to a future release")
  stopif(!is.character(response) || length(response) != 1,
         "response is a single prefix shared by the count columns (default \\
         ''), not a vector of column names: sdt_cdp() builds the names new1, \\
         know2, remember2, ... from n_new and n_old")
  stopif(is.null(judgment) != is.null(confidence),
         "judgment and confidence go together: name both columns for one row \\
         per trial, or neither for count columns")
  if (!is.null(judgment)) {
    stopif(!is.character(judgment) || length(judgment) != 1 ||
             !is.character(confidence) || length(confidence) != 1,
           "judgment and confidence must each name one column of the data")
    stopif(identical(judgment, confidence),
           "judgment and confidence must name two different columns; both name \\
           '{judgment}'")
    stopif(!identical(response, ""),
           "judgment and confidence declare one row per trial, which has no \\
           count columns for the prefix response = '{response}' to name. Drop \\
           response, or drop judgment and confidence for aggregated counts")
  }
  stopif(!is.numeric(n_new) || length(n_new) != 1 || !is.finite(n_new) || n_new < 1,
         "n_new must be a single integer >= 1")
  stopif(!is.numeric(n_old) || length(n_old) != 1 || !is.finite(n_old) || n_old < 1,
         "n_old must be a single integer >= 1")
  warnif(n_new != trunc(n_new),
         "n_new should be an integer value; {n_new} was truncated to {as.integer(n_new)}")
  warnif(n_old != trunc(n_old),
         "n_old should be an integer value; {n_old} was truncated to {as.integer(n_old)}")
  n_new <- as.integer(n_new)
  n_old <- as.integer(n_old)
  stopif(n_new + n_old < 3,
         "n_new + n_old must be at least 3: with two confidence levels the \\
         only threshold is the criterion, and nothing identifies the spacing")

  .model_sdt_cdp(response = response, stimulus = stimulus, n_new = n_new,
                 n_old = n_old, dist = dist, threshold_type = threshold_type,
                 judgment = judgment, confidence = confidence,
                 links = links, call = call, ...)
}


############################################################################# !
# DATA PREPARATION                                                       ####
############################################################################# !

#' @title Aggregate long-format Remember/Know data for [sdt_cdp()]
#' @description Reshapes long-format Remember/Know recognition data -- one row
#'   per trial, or one row per response category with a count column -- into
#'   the aggregated wide format [sdt_cdp()] is fit to: one row per cell and
#'   one count column per response category, named `new1 ... new<n_new>`,
#'   `know<k>` / `remember<k>` (and `guess<k>` when the data contain "guess"
#'   judgments), with `k` on the unified confidence scale
#'   `n_new + 1 ... n_new + n_old`.
#' @param data A data frame in long format. Cells are defined by all columns
#'   other than `judgment`, `confidence`, and `count` (e.g. participant,
#'   stimulus class, and any condition variables), which are carried over to
#'   the output unchanged.
#' @param judgment The name of the column coding the memory judgment, with
#'   values `"new"`, `"remember"`, `"know"`, and optionally `"guess"`.
#' @param confidence The name of the column coding confidence on the unified
#'   old/new scale (integer, 1 = most confident "new" to K = most confident
#'   "old"; "new" judgments occupy the low levels, "old" judgments the high
#'   levels).
#' @param count Optional name of a column of response counts. If `NULL`
#'   (default), each row is treated as a single trial. Non-integer counts are
#'   rounded with a warning; `NA` counts and `NA` confidences are refused.
#' @param response Optional common prefix for the generated count columns
#'   (default `""`). Pass the same value to the `response` argument of
#'   [sdt_cdp()].
#' @return A data frame with one row per cell: the cell-defining columns
#'   followed by the response count columns, ready to pass to [bmm()] with an
#'   [sdt_cdp()] model. The numbers of "new" and "old" confidence levels are
#'   inferred from the data.
#' @examples
#' dat <- data.frame(
#'   stimulus = c(1L, 1L, 1L, 0L, 0L, 0L),
#'   judgment = c("remember", "know", "new", "new", "know", "new"),
#'   confidence = c(3L, 2L, 1L, 1L, 3L, 1L),
#'   count = c(40L, 25L, 15L, 55L, 10L, 20L)
#' )
#' aggregate_sdt_cdp_data(dat, "judgment", "confidence", "count")
#' @keywords transform
#' @export
aggregate_sdt_cdp_data <- function(data, judgment, confidence, count = NULL,
                                   response = "") {
  stop_missing_args()
  stopif(!judgment %in% colnames(data),
         "Judgment variable '{judgment}' missing in the data")
  stopif(!confidence %in% colnames(data),
         "Confidence variable '{confidence}' missing in the data")
  stopif(!is.null(count) && !count %in% colnames(data),
         "Count variable '{count}' missing in the data")

  judg <- as.character(data[[judgment]])
  .sdt_cdp_check_judgments(judg)
  stopif(!all(c("new", "remember", "know") %in% judg),
         "Judgment column must contain 'new', 'remember', and 'know' values")
  has_guess <- "guess" %in% judg

  conf <- data[[confidence]]
  stopif(anyNA(conf), "Confidence values must not contain NA")
  warnif(any(conf != round(conf)), "Confidence values should be integers")
  conf <- as.integer(round(conf))
  stopif(any(conf < 1), "Confidence values must be >= 1")

  is_new <- judg == "new"
  n_new <- max(conf[is_new])
  K_full <- max(conf)
  n_old <- K_full - n_new
  stopif(n_old < 1,
         "Data must contain 'old' confidence levels above the 'new' levels")
  stopif(!all(conf[is_new] %in% seq_len(n_new)),
         "'new' confidence values must occupy levels 1..{n_new}")
  stopif(!all(conf[!is_new] %in% (n_new + 1L):K_full),
         "old (remember/know/guess) confidence values must occupy levels {n_new + 1L}..{K_full}")

  counts_in <- if (!is.null(count)) {
    vals <- data[[count]]
    stopif(anyNA(vals), "Count values must not contain NA")
    stopif(any(vals < 0), "Count values must be non-negative")
    warnif(any(vals != round(vals)),
           "Count values should be integers; non-integer counts were rounded")
    as.integer(round(vals))
  } else {
    rep(1L, nrow(data))
  }

  col_idx <- .sdt_cdp_category_index(judg, conf, n_new, n_old, has_guess)

  cell_cols <- setdiff(colnames(data), c(judgment, confidence, count))
  cell_key <- do.call(paste, c(data[cell_cols], sep = "\r"))
  first_idx <- which(!duplicated(cell_key))
  cells <- data[first_idx, cell_cols, drop = FALSE]
  rownames(cells) <- NULL

  Y <- matrix(0L, nrow = length(first_idx),
              ncol = n_new + (if (has_guess) 3L else 2L) * n_old)
  summed <- tapply(counts_in,
                   (col_idx - 1L) * nrow(Y) + match(cell_key, cell_key[first_idx]),
                   sum)
  Y[as.integer(names(summed))] <- as.integer(summed)
  colnames(Y) <- .sdt_cdp_response_cols(n_new, n_old, has_guess, response)
  cbind(cells, as.data.frame(Y))
}


############################################################################# !
# CHECK_DATA S3 METHODS                                                  ####
############################################################################# !

#' @exportS3Method
built_data_columns.sdt_cdp <- function(model) {
  c("nTrials", NextMethod("built_data_columns"))
}

# the guess columns count only when all are there, as in check_data()
#' @exportS3Method
data_trials.sdt_cdp <- function(model, data) {
  if (is_trial_level(model)) {
    return(NULL)
  }
  n_new <- model$other_vars$n_new
  n_old <- model$other_vars$n_old
  prefix <- model$resp_vars$response
  guess_cols <- paste0(prefix, "guess", n_new + seq_len(n_old))
  has_guess <- all(guess_cols %in% colnames(data))
  .row_trials(data, .sdt_cdp_response_cols(n_new, n_old, has_guess, prefix))
}

#' @export
check_data.sdt_cdp <- function(model, data, formula) {
  stim_var <- model$other_vars$stimulus
  data[[stim_var]] <- .validate_sdt_stimulus(data, stim_var)

  n_new <- model$other_vars$n_new
  n_old <- model$other_vars$n_old
  if (is_trial_level(model)) {
    resp_cols <- unlist(model$resp_vars, use.names = FALSE)
    trials <- .sdt_cdp_trial_counts(data, model$resp_vars$judgment,
                                    model$resp_vars$confidence, n_new, n_old,
                                    attr(data, "fit_has_guess"))
    Y <- trials$Y
    has_guess <- trials$has_guess
  } else {
    prefix <- model$resp_vars$response
    guess_cols <- paste0(prefix, "guess", n_new + seq_len(n_old))
    n_guess_found <- sum(guess_cols %in% colnames(data))
    stopif(n_guess_found > 0 && n_guess_found < n_old,
           "Found only some of the 'guess' count columns \\
           ({collapse_comma(guess_cols)}); provide all of them or none")
    has_guess <- n_guess_found == n_old

    resp_cols <- .sdt_cdp_response_cols(n_new, n_old, has_guess, prefix)
    missing <- setdiff(resp_cols, colnames(data))
    stopif(length(missing) > 0,
           "Response columns {collapse_comma(missing)} missing in the data. \\
           Use aggregate_sdt_cdp_data() to build them from long-format data")
    # columns are derived from n_new/n_old, so a count column above the declared
    # scale was never looked at and its trials silently left the fit
    extra <- setdiff(
      grep(paste0("^", prefix, "(new|guess|know|remember)[0-9]+$"),
           colnames(data), value = TRUE),
      resp_cols
    )
    stopif(length(extra) > 0,
           "Column(s) {collapse_comma(extra)} look like response counts beyond \\
           the n_new = {n_new} / n_old = {n_old} scale declared in sdt_cdp(): \\
           raise n_new/n_old to match the data, or drop the columns")

    .validate_sdt_count_cols(data, resp_cols)

    Y <- as.matrix(data[resp_cols])
    stopif(anyNA(Y), "Response columns must not contain NA counts")
  }
  colnames(Y) <- paste0("cdp", seq_len(ncol(Y)))
  stopif(any(rowSums(Y) <= 0),
         "Row sums of response columns must be positive (no empty rows)")

  # a judgment or confidence column that is itself called Y or nTrials is
  # replaced, not overwritten
  reserved <- intersect(c("Y", "nTrials"),
                        if (is_trial_level(model)) setdiff(colnames(data), resp_cols) else colnames(data))
  warnif(length(reserved) > 0,
         "Column(s) {collapse_comma(reserved)} in your data are reserved by \\
         {model$name} and will be overwritten")
  data <- data[!colnames(data) %in% resp_cols]
  data$Y <- Y
  data$nTrials <- if (is_trial_level(model)) 1L else rowSums(Y)
  attr(data, "has_guess") <- has_guess
  attr(data, "fit_has_guess") <- NULL

  NextMethod("check_data")
}

# One row per trial: the judgment and confidence of each trial pick its
# category in the table that also names the count columns. 'guess' judgments
# switch the Know/Guess split on, as the guess count columns do. Data checked
# against a fit take the split from the fit (carry_fit_bounds()), so a subset
# without 'guess' judgments keeps the fit's categories
.sdt_cdp_trial_counts <- function(data, judgment, confidence, n_new, n_old,
                                  fit_has_guess = NULL) {
  missing <- setdiff(c(judgment, confidence), colnames(data))
  stopif(length(missing) > 0, "Variables {collapse_comma(missing)} missing in the data")
  judg <- as.character(data[[judgment]])
  conf <- data[[confidence]]
  stopif(anyNA(judg) || anyNA(conf),
         "The judgment column '{judgment}' and the confidence column \\
         '{confidence}' must not contain NA")
  .sdt_cdp_check_judgments(judg)
  has_guess <- fit_has_guess %||% any(judg == "guess")
  stopif(!has_guess && any(judg == "guess"),
         "The data hold 'guess' judgments, but the model was fitted without \\
         them, so it has no Guess categories to predict them with")
  idx <- .sdt_cdp_category_index(judg, conf, n_new, n_old, has_guess)
  bad <- unique(paste0("'", judg, "' with confidence ", conf)[is.na(idx)])
  stopif(
    length(bad) > 0,
    "With one row per trial, '{judgment}' and '{confidence}' must name a \\
    category of the scale declared in sdt_cdp(): 'new' with confidence 1 to \\
    {n_new}, the other judgments with {n_new + 1} to {n_new + n_old}. Found: \\
    {paste(utils::head(bad, 5), collapse = ', ')}{if (length(bad) > 5) ', ...' else ''}. \\
    For counts aggregated over trials, construct the model without judgment and \\
    confidence"
  )
  list(Y = .trial_rows_to_counts(idx, seq_len(n_new + (2L + has_guess) * n_old),
                                 "the category of each trial"),
       has_guess = has_guess)
}


############################################################################# !
# CHECK_FORMULA S3 METHODS                                               ####
############################################################################# !

# The guess columns switch the Know/Guess split on, but only the formula frees
# the criterion that split needs: with kcrit at its fixed -100 every Guess
# category sits at the probability floor and the fit converges, cleanly, to
# wrong estimates (rcrit 0.538 for a true 0.7 in the #372 review). The mirror
# case has nothing to identify kcrit, so it returns its prior; that is a
# warning, as for sdratio on a flat design in check_formula.sdt_yn.
# update() runs check_data() then check_formula() too, so both paths pass here.
#' @export
check_formula.sdt_cdp <- function(model, data, formula) {
  has_guess <- isTRUE(attr(data, "has_guess"))
  kcrit_free <- "kcrit" %in% names(formula) && !is_constant(formula)[["kcrit"]]
  guess_data <- if (is_trial_level(model)) "'guess' judgments" else "guess count columns"
  add_guess <- if (is_trial_level(model)) "trials judged 'guess'" else "the guess<k> columns"
  stopif(
    has_guess && !kcrit_free,
    "The data contain {guess_data}, so the Know/Guess criterion kcrit \\
    must be estimated: add `kcrit ~ 1` (or `kcrit ~ <predictors>`) to the \\
    formula. With kcrit fixed, every Guess response has probability 0 and the \\
    fit converges to wrong estimates."
  )
  warnif(
    !has_guess && kcrit_free,
    "kcrit is in the formula but the data have no {guess_data}, so \\
    nothing identifies it: its posterior will equal its prior. Drop kcrit from \\
    the formula, or add {add_guess} for the Remember/Know/Guess model."
  )
  NextMethod("check_formula")
}


############################################################################# !
# MULTINOMIAL FORMULA & FAMILY CONSTRUCTION                              ####
############################################################################# !

# Like sdt_rating, CDP uses brms' native multinomial family: each category's
# logit is set to log(p_cat) so softmax recovers the CDP probabilities. n_new,
# n_old, threshold type, and has_guess travel as integer literals; the
# parameters and the stimulus covariate travel by name. kcrit is always passed
# (a fixed -100 sentinel when no Know/Guess split is active). spacing is the
# parameter for parsimonious/equidistant and the literal 0 for log_distance
# (which estimates per-distance deltas appended at the end instead).
.sdt_cdp_logmu_args <- function(model) {
  ov <- model$other_vars
  # the multinomial family has no link of its own for these parameters, so a
  # non-identity link reaches the kernel only by being inverted here
  linked <- vapply(settable_links(model), function(par) {
    deparse(inv_link(par, model$links[[par]]))
  }, character(1))
  c(ov$n_new, ov$n_old, ov$thresh_type_int, as.integer(isTRUE(ov$has_guess)),
    linked[c("dfam", "drec", "criterion")],
    if ("spacing" %in% names(model$parameters)) "spacing" else "0",
    linked[["rcrit"]], "sigmar", "rho", "kcrit", ov$stimulus,
    .sdt_threshold_delta_names(model))
}

# the number of response categories; has_guess is bridged onto the model in
# configure_model(), and before that (bmf2bf() is exported) it is absent
.sdt_cdp_n_cat <- function(model) {
  model$other_vars$n_new +
    (if (isTRUE(model$other_vars$has_guess)) 3L else 2L) * model$other_vars$n_old
}

# a fit's response matrix records whether the Know/Guess split was active only
# in how many columns it has
.sdt_cdp_has_guess_cols <- function(model, Y) {
  ncol(Y) == model$other_vars$n_new + 3L * model$other_vars$n_old
}

#' @export
bmf2bf.sdt_cdp <- function(model, formula) {
  resp_cats <- .sdt_categories(model)
  args <- paste(.sdt_cdp_logmu_args(model), collapse = ", ")

  bform <- brms::bf(
    bmm_nl_formula(glue("Y | trials(nTrials) ~ sdt_cdp_logmu(1, {args})")),
    nl = TRUE
  )
  for (k in seq_along(resp_cats)[-1]) {
    bform <- bform + brms::nlf(bmm_nl_formula(
      glue("mu{resp_cats[k]} ~ sdt_cdp_logmu({k}, {args})")
    ))
  }
  bform
}


############################################################################# !
# CONFIGURE_MODEL S3 METHODS                                             ####
############################################################################# !

#' @export
configure_model.sdt_cdp <- function(model, data, formula) {
  # whether the Know/Guess split is active is detected from the data in
  # check_data; bridge it onto the model so bmf2bf can emit the right number
  # of categories.
  model$other_vars$has_guess <- attr(data, "has_guess")
  resp_cats <- .sdt_categories(model)

  formula <- bmf2bf(model, formula)
  formula$family <- brms::multinomial(refcat = NA)
  formula$family$cats <- resp_cats
  formula$family$dpars <- paste0("mu", resp_cats)

  stan_funs <- paste(
    read_lines2(system.file("stan_chunks", "sdt_cdp_functions.stan", package = "bmm")),
    .sdt_cdp_logmu_stan(model), sep = "\n"
  )
  stanvars <- brms::stanvar(scode = stan_funs, block = "functions")

  nlist(formula, data, stanvars)
}

############################################################################# !
# SIMULATE_DATA S3 METHODS                                               ####
############################################################################# !

# kcrit at its fixed -100 leaves out the guess categories (R/K); any other
# value adds them (R/K/G). sigmar and rho reach the generator on the model's
# own scale, as the log SD and the unconstrained correlation
#' @export
simulate_data.sdt_cdp <- function(model, pars, design = NULL, scale = c("link", "native"), ...) {
  vars <- model$other_vars
  trial_level <- is_trial_level(model)
  design <- .design_or_n(model, design, vars$stimulus, trials = if (!trial_level) "n_trials")
  sim <- .simulate_pars(model, pars, design, scale)
  p <- sim$native
  deltas <- p[grep("^delta[0-9]+$", names(p))]
  thresholds <- .cdp_make_thresholds(p$criterion, p$spacing, vars$n_new, vars$n_old, vars$threshold_type,
                                     if (length(deltas)) do.call(cbind, deltas))
  kcrit <- if (!all(p$kcrit == model$fixed_parameters$kcrit)) p$kcrit
  counts <- rsdt_cdp(nrow(design), if (trial_level) 1L else design$n_trials,
                     .coerce_sdt_stimulus(design[[vars$stimulus]]),
                     dfam = p$dfam, drec = p$drec, thresholds = thresholds, rcrit = p$rcrit,
                     kcrit = kcrit, sigmar = p$sigmar, rho = p$rho, n_new = vars$n_new, dist = vars$dist)
  if (trial_level) {
    has_guess <- .sdt_cdp_has_guess_cols(model, counts)
    cats <- .sdt_cdp_category_table(vars$n_new, vars$n_old, has_guess)[.sdt_trial_category(counts), ]
    responses <- stats::setNames(list(cats$judgment, cats$confidence),
                                 c(model$resp_vars$judgment, model$resp_vars$confidence))
    return(.simulate_result(design, responses, sim))
  }
  colnames(counts) <- paste0(model$resp_vars$response, colnames(counts))
  # guess columns of an earlier result would switch on the Know/Guess split
  # in check_data() and add their counts to the row's trials
  stale <- setdiff(.sdt_cdp_response_cols(vars$n_new, vars$n_old, TRUE, model$resp_vars$response),
                   colnames(counts))
  design[intersect(stale, names(design))] <- NULL
  .simulate_result(design, as.data.frame(counts), sim)
}

# Code-generate the Stan `sdt_cdp_logmu` category logit. The per-distance
# log_distance deltas arrive as fixed-arity `real deltaN` args (matching the
# order in .sdt_cdp_logmu_args) and are packed into a contiguous `deltas` array
# for cdp_make_thresholds. Mirrors .sdt_rating_logmu_stan.
.sdt_cdp_logmu_stan <- function(model) {
  delta_names <- .sdt_threshold_delta_names(model)
  nd <- length(delta_names)

  signature <- paste(
    c("int cat", "int n_new", "int n_old", "int thresh_type", "int has_guess",
      "real dfam", "real drec", "real criterion", "real spacing",
      "real rcrit", "real sigmar", "real rho", "real kcrit", "real stimulus",
      if (nd) paste("real", delta_names)),
    collapse = ", "
  )
  delta_decl <- if (nd == 0L) {
    "  array[0] real deltas;\n"
  } else {
    paste0("  array[", nd, "] real deltas;\n",
           paste(sprintf("  deltas[%d] = %s;", seq_len(nd), delta_names),
                 collapse = "\n"), "\n")
  }

  paste0(
    "// log probability of response category cat under the continuous dual-process model\n",
    "real sdt_cdp_logmu(", signature, ") {\n",
    delta_decl,
    "  vector[n_new + n_old - 1] thr = cdp_make_thresholds(criterion, spacing, ",
    "deltas, n_new, n_old, thresh_type);\n",
    "  return log(cdp_category_prob(cat, thr, dfam, drec, sigmar, rho, ",
    "rcrit, kcrit, stimulus, n_new, n_old, has_guess));\n",
    "}\n"
  )
}


#' @title CDP category log-probability (multinomial logit)
#' @description R companion to the Stan `sdt_cdp_logmu` function. It returns
#'   `log(p_cat)` for response category `cat` (unnormalized, exactly like the
#'   Stan function -- the category probabilities sum to 1 analytically and
#'   `softmax` absorbs the shared constant), which the [sdt_cdp()] multinomial
#'   formula uses as the category logit. `brms` evaluates the non-linear
#'   formula in R for `log_lik()`, `posterior_predict()` and `posterior_epred()`
#'   and finds this function in the bmm namespace, attached or not. It is
#'   exported for fits saved before bmm 1.5.0, which find it only after
#'   `library(bmm)`, and is not called directly. Vectorized over the draws-by-observations matrices
#'   brms supplies.
#' @param cat Integer response-category index (canonical order: new, then
#'   guess/know/remember blocks).
#' @param n_new,n_old Integer numbers of "new" and "old" confidence levels.
#' @param thresh Integer threshold-parameterization id (1 parsimonious,
#'   2 equidistant, 3 log_distance).
#' @param has_guess Integer flag (1 if the Know/Guess split is active).
#' @param dfam,drec,criterion,spacing,rcrit,sigmar,rho,kcrit Model
#'   parameters (draws-by-observation matrices supplied by brms). `kcrit` is
#'   ignored when `has_guess` is 0. `spacing` is the fixed literal 0 for
#'   log_distance, which uses the per-distance deltas in `...` instead.
#' @param stimulus Stimulus covariate (0 = new/lure, 1 = old/target).
#' @param ... For `log_distance`, the per-distance threshold parameters
#'   (`delta1`, ...) supplied by brms in contiguous order; otherwise unused.
#' @return `log(p_cat)`, matching the shape of `dfam`.
#' @keywords internal
#' @export
sdt_cdp_logmu <- function(cat, n_new, n_old, thresh, has_guess,
                          dfam, drec, criterion, spacing, rcrit,
                          sigmar, rho, kcrit, stimulus, ...) {
  thresh_name <- .sdt_threshold_types[thresh]
  shape <- dim(dfam)
  n <- length(dfam)

  # log_distance passes its per-distance deltas as the trailing formula args,
  # so they arrive through `...` in the same contiguous order as the parameters.
  deltas <- if (thresh_name == "log_distance") {
    do.call(cbind, lapply(list(...)[seq_len(n_new + n_old - 2L)],
                          function(d) rep_len(as.vector(d), n)))
  }
  thr <- rbind(.cdp_make_thresholds(as.vector(criterion),
                                    rep_len(as.vector(spacing), n),
                                    n_new, n_old, thresh_name, deltas))

  out <- log(.sdt_cdp_category_prob(
    cat, thr, as.vector(dfam), as.vector(drec), as.vector(sigmar),
    as.vector(rho), as.vector(rcrit), as.vector(kcrit), as.vector(stimulus),
    n_new, n_old, has_guess == 1L
  ))
  if (!is.null(shape)) dim(out) <- shape
  out
}
