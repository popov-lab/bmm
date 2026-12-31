#' @title Fit Bayesian Measurement Models
#' @description Fit a Bayesian measurement model using **brms** as a
#'  backend interface to Stan.
#'
#' @name bmm
#'
#' @param formula An object of class `bmmformula`. A symbolic description of the
#'   model to be fitted.
#' @param data An object of class data.frame, containing data of all variables
#'   used in the model. The names of the variables must match the variable names
#'   passed to the `bmmodel` object for required argurments.
#' @param model A description of the model to be fitted. This is a call to a
#'   `bmmodel` such as `mixture3p()` function. Every model function has a
#'   number of required arguments which need to be specified within the function
#'   call. Call [bmm_models()] to see the list of supported models, and
#'   `?modelname` (for example `?imm`) for their required arguments.
#' @param prior One or more `brmsprior` objects created by [brms::set_prior()]
#'   or related functions and combined using the c method or the + operator. See
#'   also [default_prior()] for more help. Not necessary for the default model
#'   fitting, but you can provide prior constraints to model parameters
#' @param sort_data Logical. If TRUE, the data will be sorted by the predictor
#'   variables for faster sampling. If FALSE, the data will not be sorted, but
#'   sampling will be slower. If "check" (the default), [bmm()] will check if
#'   the data is sorted, and ask you via a console prompt if it should be
#'   sorted. You can set the default value for this option using global
#'   `options(bmm.sort_data = TRUE/FALSE/"check"))` or via `bmm_options(sort_data)`
#' @param silent Verbosity level between 0 and 2. If 1 (the default), most of the
#'   informational messages of compiler and sampler are suppressed. If 2, even
#'   more messages are suppressed. The actual sampling progress is still
#'   printed. Set refresh = 0 to turn this off as well. If using backend =
#'   "rstan" you can also set open_progress = FALSE to prevent opening
#'   additional progress bars.
#' @param backend Character. The backend to use for fitting the model. Can be
#'  "rstan", "cmdstanr" or "stanli". If NULL (the default), "cmdstanr" will be
#'  used if the cmdstanr package is installed, otherwise "rstan" will be used.
#'  You can set the default backend using global
#'  `options(brms.backend = "rstan"/"cmdstanr")`.
#'  "stanli" is experimental: it fits without a C++ toolchain and is used only
#'  when you ask for it, so the default does not change. It needs brms 2.24.0
#'  or later and the stanli package, which is not on CRAN:
#'  `install.packages("stanli", repos = c("https://seantalts.r-universe.dev", getOption("repos")))`.
#'  This installs a binary on Windows and macOS with a current version of R; on
#'  Linux and older versions of R it builds stanli from source, which needs a
#'  C++ toolchain. Run `bmm_setup(backend = "stanli")` to check it. `cswald()`
#'  with `version = "simple"` cannot be fitted with it yet; use "cmdstanr" or
#'  "rstan" for that model.
#' @param file Either `NULL` or a character string. If a string, the fitted
#'   model object is saved via [saveRDS] in a file named after the string. The
#'   .rds extension is added automatically. If the file already exists, `bmm`
#'   will load and return the saved model object. Unless you specify the
#'   `file_refit` argument as well, the existing files won't be overwritten, you
#'   have to manually remove the file in order to refit and save the model under
#'   an existing file name. The file name is stored in the `bmmfit` object for
#'   later usage. If the directory of the file does not exist, it will be created.
#' @param file_compress Logical or a character string, specifying one of the
#'   compression algorithms supported by [saveRDS] when saving
#'   the fitted model object.
#' @param file_refit Logical or character string. Modifies when the fit stored
#'   via the `file` argument is re-used. Can be set globally for the current R
#'   session via the `"bmm.file_refit"` option (see [options]). If `TRUE` or
#'   "always", the model is fitted again. If `FALSE` or "never" (the default),
#'   the model saved under the name specified in `file` will be re-used. If
#'   "on_change", the saved model is re-used only if the Stan code, the Stan
#'   data, the factor levels of the model variables and the algorithm are
#'   unchanged; otherwise the model is fitted again. Because that comparison
#'   needs the Stan code and data of the current call, "on_change" runs the
#'   full bmm configuration pipeline, [standata()][standata.bmmformula()] and
#'   [stancode()][stancode.bmmformula()] even when the cached fit is returned:
#'   about 0.4 s rather than 0.02 s for an **sdm** model of `oberauer_lin_2017`,
#'   much cheaper than compiling and sampling, but not free. Only the four
#'   things listed above are compared, so sampler settings do **not** force a
#'   refit -- in particular `control = list(adapt_delta = )`, `iter`, `warmup`,
#'   `chains`, `seed`, `init` and `save_pars`. Raising `adapt_delta` after
#'   divergent transitions, or rerunning with `save_pars(all = TRUE)` for
#'   `loo()`, therefore returns the cached fit unchanged; delete the file or
#'   pass `file_refit = "always"` for those. Because the row order of the data
#'   reaches the Stan data, `"on_change"` is most predictable with
#'   `sort_data` fixed to `TRUE` or `FALSE` (globally via
#'   `options(bmm.sort_data = )`): under the default `"check"`, answering the
#'   interactive prompt differently than last time forces a refit.
#' @param ... Further arguments passed to [brms::brm()] or Stan. See the
#'   description of [brms::brm()] for more details. Unless `control` names a
#'   `step_size` (or `stepsize`), bmm adds the starting step size set in
#'   [bmm_options()] to it; the other entries of `control` are kept.
#'   `stanvars` are added to the ones the model sets up, so pass only your own;
#'   the fit keeps them for [update()].
#'
#' @details # Supported Models
#'
#'   `r models_text()`
#'
#'   # bmmformula syntax
#'
#'   see [this online article](https://venpopov.com/bmm/articles/bmm_bmmformula.html) for a detailed description of the syntax and how
#'   it differs from the syntax for **brmsformula**
#'
#'   # Default priors, Stan code and Stan data
#'
#'   For more information about the default priors in **bmm** and about who to extract the Stan code and data generated by bmm and
#'   brms, see [the online article](https://venpopov.com/bmm/articles/bmm_extract_info.html).
#'
#'   # Miscellaneous
#'
#'   Type `help(package=bmm)` for a full list of available help topics.
#'
#'   **fit_model()** is a deprecated alias for **bmm()**.
#'
#' @return An object of class brmsfit which contains the posterior draws along
#'   with many other useful information about the model. Use methods(class =
#'   "brmsfit") for an overview on available methods. Their `newdata` argument
#'   takes data in the layout you gave to `bmm()` (see [standata.bmmfit()]).
#'
#' @references Frischkorn, G. T., & Popov, V. (2025). A tutorial for estimating
#'   Bayesian hierarchical mixture models for visual working memory tasks:
#'   Introducing the Bayesian Measurement Modeling (bmm) package for R.
#'   *Behavior Research Methods*, *57*(5), Article 144.
#'   https://doi.org/10.3758/s13428-025-02643-0
#'
#' @seealso [bmm_models()], [brms::brm()], [default_prior()][default_prior.bmmformula()], [bmmformula()], [stancode()][stancode.bmmformula()], [standata()][standata.bmmformula()]
#'
#' @export
#'
#' @examplesIf identical(Sys.getenv("BMM_EXAMPLES"), "true")
#' # generate artificial data from the Signal Discrimination Model
#' dat <- data.frame(y = rsdm(2000))
#'
#' # define formula
#' ff <- bmmformula(c ~ 1, kappa ~ 1)
#'
#' # fit the model
#' fit <- bmm(
#'   formula = ff,
#'   data = dat,
#'   model = sdm(resp_error = "y"),
#'   cores = 4,
#'   backend = "cmdstanr"
#' )
bmm <- function(formula, data, model,
                prior = NULL,
                sort_data = getOption("bmm.sort_data", "check"),
                silent = getOption("bmm.silent", 1),
                backend = getOption("brms.backend", NULL),
                file = NULL, file_compress = TRUE,
                file_refit = getOption("bmm.file_refit", FALSE), ...) {
  # fit_model() passes its call on to bmm(), whose one warning names both
  deprecated_args(..., fit_model = identical(sys.function(sys.parent()), fit_model))
  dots <- list(...)
  local_brms_threads(dots)
  file <- check_rds_file(file)
  file_refit <- validate_file_refit(file_refit)

  # check if the model has been previously fit and return it if requested.
  # "on_change" cannot be answered here -- it needs the Stan code and data that
  # only exist further down -- so it is checked where brms checks it, after
  # code and data generation and before compilation
  if (file_refit == "never") {
    x <- try_read_bmmfit(file)
    if (!is.null(x)) {
      return(x)
    }
  }

  # set temporary global options and return modified arguments for brms
  configure_opts <- nlist(
    sort_data, silent, backend,
    parallel = dots$parallel,
    cores = dots$cores
  )
  opts <- configure_options(configure_opts)
  dots$parallel <- NULL
  # brms completes an abbreviated name and reads NULL as rstan; the refusal and
  # the control key below depend on the backend that will run
  opts$backend <- match.arg(opts$backend, brms_backends)
  stop_unsupported_backend(model, opts$backend)

  cfg <- configure_fit(formula, data, model, prior, frame_args = brms_frame_args(dots))

  fit_args <- combine_args(nlist(config_args = cfg$config_args, opts, dots, prior = cfg$prior))
  fit_args$control <- configure_control(
    fit_args$control,
    opts$backend,
    fit_args$algorithm %||% getOption("brms.algorithm", "sampling")
  )

  if (file_refit == "on_change") {
    x <- try_read_bmmfit(file)
    if (!is.null(x)) {
      # a cached fit too old for restructure() to bring forward is precisely one
      # "on_change" should replace, so its error refits rather than aborting
      x <- try(restructure(x), silent = TRUE)
      if (!is_try_error(x) && !bmmfit_needs_refit(x, fit_args, silent)) {
        return(x)
      }
    }
  }

  fit <- withCallingHandlers(
    brms::do_call(brms::brm, fit_args),
    error = add_setup_hint
  )

  fit <- postprocess_brm(
    cfg$model, fit,
    fit_args = fit_args,
    user_formula = cfg$user_formula,
    # empty rather than NULL: update() reads a fit without a stored user prior as
    # one saved before bmm stored it, whose prior mixes the user's rows with
    # bmm's defaults (#538)
    user_prior = cfg$user_prior %||% brms::empty_prior(),
    user_stanvars = dots$stanvars,
    configure_opts = configure_opts
  )

  # save the fitted model object if file argument provided and return the object
  try_save_bmmfit(fit, file, compress = file_compress)
}


#' @rdname bmm
#' @keywords deprecated
#' @export
fit_model <- function(formula, data, model,
                      prior = NULL,
                      sort_data = getOption("bmm.sort_data", "check"),
                      silent = getOption("bmm.silent", 1),
                      backend = getOption("brms.backend", NULL),
                      ...) {
  bmm(
    formula = formula, data = data, model = model, prior = prior,
    sort_data = sort_data, silent = silent, backend = backend, ...
  )
}
