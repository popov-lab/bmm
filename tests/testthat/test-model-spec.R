# model_spec() is the contract companion packages read (ADR 0005). The names
# and column sets below are written out on purpose: reading them from a
# constant in R/ would make these tests agree with whatever that constant says.

spec_fields <- c(
  "name", "model", "package", "version", "domain", "task", "citation", "parameters",
  "default_priors", "init_ranges", "resp_vars", "other_vars", "data_columns",
  "trial_level", "functions", "contract_version"
)
parameter_columns <- c(
  "parameter", "description", "link", "fixed", "value", "alternative_group", "softmax"
)

# every constructor, once per version, plus an mpt() with trees, which is the
# only way an mpt has parameters
spec_test_models <- function() {
  ns <- asNamespace("bmm")
  models <- list()
  for (constructor in ls(ns, pattern = "^\\.model_", all.names = TRUE)) {
    for (version in model_versions(sub("^\\.model_", "", constructor))) {
      label <- if (is.na(version)) constructor else paste0(constructor, "(version = '", version, "')")
      models[[label]] <- if (is.na(version)) {
        get(constructor, envir = ns)()
      } else {
        get(constructor, envir = ns)(version = version)
      }
    }
  }
  models[["mpt() with trees"]] <- mpt(mpt_2htm_trees(), tree_id = "item_type")
  models
}

# jsonlite writes a function as its source and an environment as {}, so the
# round trip alone would not catch them
is_plain_data <- function(x) {
  if (is.list(x)) all(vapply(x, is_plain_data, TRUE)) else is.atomic(x) || is.null(x)
}

test_that("model_spec() returns the contract fields for every model and version", {
  # 0.7 s over all models and versions, past the CRAN-tier limit of R10
  skip_on_cran()
  for (label in names(models <- spec_test_models())) {
    model <- models[[label]]
    spec <- model_spec(model)

    expect_identical(names(spec), spec_fields, label = label)
    expect_identical(spec$package, "bmm", label = label)
    expect_identical(spec$contract_version, "0.9", label = label)
    expect_identical(names(spec$parameters), parameter_columns, label = label)
    expect_identical(names(spec$default_priors), c("parameter", "main", "effects", "sd"), label = label)
    expect_identical(names(spec$init_ranges), c("parameter", "lower", "upper"), label = label)
    expect_identical(names(spec$data_columns), c("argument", "role", "regex"), label = label)
    expect_identical(names(spec$functions), c("density", "generator"), label = label)

    pars <- spec$parameters
    # `link` is what bmmtools hands to link_transform(); a name-only check let
    # a wrong link pass
    for (par in names(model$links)) {
      expect_identical(sum(pars$parameter == par), 1L, label = paste(label, par))
      expect_identical(pars$link[pars$parameter == par], model$links[[par]],
                       label = paste(label, par, "link"))
    }
    expect_identical(pars$parameter, names(model$parameters) %||% character(0), label = label)
    for (par in intersect(names(model$fixed_parameters), pars$parameter)) {
      expect_true(pars$fixed[pars$parameter == par], label = paste(label, par, "fixed"))
      expect_identical(pars$value[pars$parameter == par], model$fixed_parameters[[par]],
                       label = paste(label, par, "value"))
    }
    expect_true(all(is.na(pars$value[!pars$fixed])), label = label)
    expect_identical(spec$default_priors$parameter, names(model$default_priors) %||% character(0),
                     label = label)
    # a reader joins init_ranges to parameters, so brms plumbing such as `mu`
    # must not appear in one and not the other
    expect_true(all(spec$init_ranges$parameter %in% pars$parameter),
                label = paste(label, "init_ranges within parameters"))
    # other_vars is "the arguments the model was created with"; constructor
    # bookkeeping would become a contract item under ADR 0005
    alias <- sub("^\\.model_", "", sub("\\(.*$", "", label))
    expect_identical(spec$model, alias, label = paste(label, "model"))
    # a model stating neither would be read as aggregated without a word
    expect_false(is.null(model$trial_level %||% model$other_vars$trial_level),
                 label = paste(label, "states trial_level in the constructor or other_vars"))
    expect_true(isTRUE(spec$trial_level) || isFALSE(spec$trial_level), label = paste(label, "trial_level"))
    expect_true(all(names(spec$other_vars) %in% names(formals(get(alias, envir = asNamespace("bmm"))))),
                label = paste(label, "other_vars within the arguments of", alias))

    exports <- getNamespaceExports("bmm")
    for (fun in Filter(Negate(is.na), spec$functions)) {
      expect_in(fun, exports)
    }
    expect_true(is_plain_data(spec), label = paste(label, "holds only atomic vectors"))
  }
})

test_that("model_spec() states each model's density and generator", {
  functions <- function(model) unlist(model_spec(model)$functions)
  ratings <- paste0("r", 1:4)
  expect_identical(functions(sdt_rating(ratings, "s", version = "dpsdt")),
                   c(density = "dsdt_dpsdt", generator = "rsdt_dpsdt"))
  expect_identical(functions(sdt_rating(ratings, "s", version = "metad")),
                   c(density = "dsdt_metad", generator = "rsdt_metad"))
  expect_identical(functions(sdt_rating(ratings, "s")),
                   c(density = "dsdt_rating", generator = "rsdt_rating"))
  expect_identical(functions(ezdm("m", "v", "u", "n", version = "4par")),
                   c(density = "dezdm", generator = "rezdm"))
  expect_identical(functions(imm("y", "nt", "d", 4, version = "abc")),
                   c(density = "dimm", generator = "rimm"))
  expect_identical(functions(mixture3p("y", "nt", 4, version = "slot_averaging")),
                   c(density = "dmixture3p", generator = "rmixture3p"))
  expect_identical(functions(psychometric_function("r", "x", n_trials = "n")),
                   c(density = "dpsychometric_function", generator = "rpsychometric_function"))
  expect_identical(functions(tcc("y", similarity = tcc_similarity("vonmises", 2))),
                   c(density = "dtcc", generator = "rtcc"))
  expect_identical(functions(tcc_cd("y", "x", similarity = tcc_similarity("vonmises", 2))),
                   c(density = "dtcc_cd", generator = "rtcc_cd"))
})

test_that("model_spec() follows the capacity versions and variable precision", {
  pars <- function(spec) spec$parameters[c("parameter", "link", "fixed", "softmax")]

  slot <- model_spec(mixture2p("y", set_size = "ss", version = "slot"))
  expect_identical(slot$version, "slot")
  expect_identical(pars(slot), data.frame(
    parameter = c("mu", "kappa", "K"),
    link = c("tan_half", "log", "log"),
    fixed = c(TRUE, FALSE, FALSE),
    softmax = FALSE
  ))
  expect_identical(slot$init_ranges, data.frame(
    parameter = c("mu", "kappa", "K"),
    lower = c(-0.65, 3.8, 1.9),
    upper = c(0.65, 15, 3.8)
  ))
  expect_identical(slot$data_columns$argument, c("resp_error", "set_size"))

  vp <- model_spec(mixture2p("y", set_size = "ss", version = "slot_averaging", variable_precision = TRUE))
  expect_identical(pars(vp)$parameter, c("mu", "kappa", "tau", "K"))
  expect_identical(pars(vp)$link, c("tan_half", "log", "log", "log"))
  expect_identical(vp$init_ranges$lower[vp$init_ranges$parameter == "tau"], 0.2)
  expect_identical(vp$init_ranges$upper[vp$init_ranges$parameter == "tau"], 1)
  expect_identical(vp$default_priors$main[vp$default_priors$parameter == "tau"], "normal(0, 1)")

  # the capacity versions replace the softmax pair by K and a logit ptarget
  m3_slot <- model_spec(mixture3p("y", "nt", "ss", version = "slot"))
  expect_identical(pars(m3_slot), data.frame(
    parameter = c("mu", "kappa", "K", "ptarget"),
    link = c("tan_half", "log", "log", "logit"),
    fixed = c(TRUE, FALSE, FALSE, FALSE),
    softmax = FALSE
  ))
  expect_identical(m3_slot$data_columns$argument, c("resp_error", "nt_features", "set_size"))

  imm_vp <- model_spec(imm("y", "nt", "d", 4, version = "bsc", variable_precision = TRUE))
  expect_identical(pars(imm_vp)$parameter, c("mu", "kappa", "tau", "c", "s", "b"))
  expect_identical(imm_vp$parameters$value, c(0, NA, NA, NA, NA, 0))
})

test_that("model_spec() gives the data columns of the version, not of the model", {
  columns <- function(model) model_spec(model)$data_columns
  expect_identical(columns(imm("y", "nt", "d", 4, version = "abc"))$argument,
                   c("resp_error", "nt_features", "set_size"))
  expect_identical(columns(imm("y", "nt", "d", 4, version = "full"))$argument,
                   c("resp_error", "nt_features", "nt_distances", "set_size"))
  ezdm_columns <- columns(ezdm("m", "v", "u", "n", version = "4par"))
  expect_identical(ezdm_columns$argument, c("mean_rt", "var_rt", "n_upper", "n_trials"))
  expect_identical(ezdm_columns$role[ezdm_columns$argument == "mean_rt"],
                   "mean response time in seconds, one column per boundary (upper, lower)")
})

test_that("model_spec() round-trips through JSON", {
  skip_if_not_installed("jsonlite")
  for (label in names(models <- spec_test_models())) {
    spec <- model_spec(models[[label]])
    json <- expect_no_error(jsonlite::toJSON(spec, auto_unbox = TRUE))
    back <- jsonlite::fromJSON(json)
    expect_identical(names(back), spec_fields, label = label)
    if (nrow(spec$parameters) > 0) {
      expect_identical(back$parameters$parameter, spec$parameters$parameter, label = label)
      expect_identical(back$parameters$link, spec$parameters$link, label = label)
    }
  }
})

test_that("model_spec() of mixture2p() is the documented specification", {
  spec <- model_spec(mixture2p(resp_error = "y"))
  expect_s3_class(spec, "bmm_model_spec")
  expect_identical(unclass(spec), list(
    name = "Two-Parameter Mixture Model",
    model = "mixture2p",
    package = "bmm",
    version = "simple",
    domain = "Working memory",
    task = "Continuous reproduction",
    citation = paste(
      "Zhang, W., & Luck, S. J. (2008). Discrete fixed-resolution representations",
      "in visual working memory. Nature, 453(7192), 233-235.",
      "https://doi.org/10.1038/nature06860"
    ),
    parameters = data.frame(
      parameter = c("mu", "kappa", "thetat"),
      description = c(
        paste(
          "Location of the von Mises distribution of memory responses",
          "(in radians). Fixed internally to 0 by default."
        ),
        "Concentration of the von Mises distribution of memory responses",
        paste(
          "Mixture weight for target responses, i.e. the probability that a",
          "response comes from memory rather than from guessing."
        )
      ),
      link = c("tan_half", "log", "logit"),
      fixed = c(TRUE, FALSE, FALSE),
      value = c(0, NA, NA),
      alternative_group = NA_character_,
      softmax = FALSE
    ),
    default_priors = data.frame(
      parameter = c("mu", "kappa", "thetat"),
      main = c("normal(0, 0.5)", "normal(2, 1)", "logistic(0, 1)"),
      effects = c("normal(0, 0.25)", "normal(0, 1)", "normal(0, 2.5)"),
      sd = c("exponential(4)", "exponential(1)", "exponential(1)")
    ),
    init_ranges = data.frame(
      parameter = c("mu", "kappa", "thetat"),
      lower = c(-0.65, 3.8, 0.25),
      upper = c(0.65, 15, 0.75)
    ),
    resp_vars = list(resp_error = "y"),
    # set_size is an argument since the capacity versions; NULL when not given
    other_vars = list(set_size = NULL),
    data_columns = data.frame(
      argument = "resp_error",
      role = "response error relative to the target, in radians",
      regex = FALSE
    ),
    trial_level = TRUE,
    functions = list(density = "dmixture2p", generator = "rmixture2p"),
    contract_version = "0.9"
  ))
})

test_that("model_spec() marks alternative groups and softmax parameters", {
  pars <- model_spec(sdt_yn("r", "s", "n"))$parameters
  expect_identical(pars$parameter, c("d", "criterion", "bias", "sdratio"))
  expect_identical(pars$alternative_group, c(NA, "criterion|bias", "criterion|bias", NA))

  pars <- model_spec(mixture3p("y", nt_features = "nt", set_size = 4))$parameters
  expect_identical(pars$softmax, c(FALSE, FALSE, TRUE, TRUE))
})

test_that("model_spec() returns empty tables where a model declares nothing", {
  # m3 builds its inits in create_initfun.m3(), and an mpt() without trees has
  # no parameters
  m3_spec <- model_spec(m3(c("corr", "other", "npl"), num_options = c(1, 4, 5), version = "ss"))
  expect_identical(m3_spec$init_ranges,
                   data.frame(parameter = character(0), lower = numeric(0), upper = numeric(0)))
  mpt_spec <- model_spec(.model_mpt())
  expect_identical(nrow(mpt_spec$parameters), 0L)
  expect_identical(nrow(mpt_spec$init_ranges), 0L)
})

test_that("model_spec() of a fit adds the bmm version the fit was made with", {
  # the fixture predates the `functions` field and the #554 vocabulary; both
  # are bmm's, not the fit's, so they come from the installed constructor,
  # while the parameters stay what the fit was made with
  fit <- load_fixture_fit("bmmfit_mixture3p.rds")
  spec <- model_spec(fit)
  expect_identical(names(spec), c(spec_fields, "bmm_version"))
  expect_identical(spec$bmm_version, "1.4.1.9000")
  expect_identical(spec$name, "Three-Parameter Mixture Model")
  expect_identical(spec$domain, "Working memory")
  expect_identical(spec$task, "Continuous reproduction")
  expect_identical(spec$functions, list(density = "dmixture3p", generator = "rmixture3p"))
  expect_identical(spec$parameters$parameter, c("mu1", "kappa", "thetat", "thetant"))
  expect_identical(spec$model, "mixture3p")
  expect_true(spec$trial_level)
})

test_that("model_spec() lists only the constructor's arguments in other_vars", {
  # mpt() stores its indicator matrices and the raw simplex next to its
  # arguments; sdt_yn() a trial_level flag; sdt_cdp() integer codes of dist
  # and threshold_type
  expect_identical(names(model_spec(.model_mpt())$other_vars),
                   c("tree_id", "covariates", "trees", "response", "simplex", "restrictions"))
  expect_identical(names(model_spec(sdt_yn("r", "s"))$other_vars), c("stimulus", "n_trials", "dist"))
  expect_false(any(c("dist_int", "thresh_type_int") %in% names(model_spec(.model_sdt_cdp())$other_vars)))
})

test_that("model_spec() lists init ranges only for the parameters it declares", {
  # ddm() draws an initial value for `mu` too, which parameters leaves out
  # as brms plumbing
  expect_identical(model_spec(ddm("rt", "resp"))$init_ranges$parameter, c("drift", "bound", "ndt", "zr"))
})

test_that("model_spec() gives the expressions of mpt() trees as strings", {
  spec <- model_spec(mpt(mpt_2htm_trees(), tree_id = "item_type"))
  expect_identical(spec$other_vars$trees$old$branches,
                   list(old = "D + (1 - D) * g", new = "(1 - D) * (1 - g)"))
})

test_that("printing a model specification shows the model and its parameters", {
  out <- capture.output(print(model_spec(sdt_yn("r", "s", "n"))))
  expect_match(out[1], "Signal Detection", fixed = TRUE)
  expect_true(any(grepl("^Package: +bmm$", out)))
  expect_true(any(grepl("^Version: +none$", out)))
  expect_true(any(grepl("criterion\\|bias", out)))
})

test_that("model_spec() tells a column pattern from a column name", {
  columns <- function(model) {
    spec <- model_spec(model)$data_columns
    setNames(spec$regex, spec$argument)
  }
  expect_identical(columns(mixture3p("y", nt_features = "nt", set_size = "ss", regex = TRUE)),
                   c(resp_error = FALSE, nt_features = TRUE, set_size = FALSE))
  expect_identical(columns(mixture3p("y", nt_features = "nt", set_size = "ss")),
                   c(resp_error = FALSE, nt_features = FALSE, set_size = FALSE))
  expect_identical(columns(imm("y", "nt", "d", "ss", regex = TRUE)),
                   c(resp_error = FALSE, nt_features = TRUE, nt_distances = TRUE, set_size = FALSE))
  expect_identical(columns(imm("y", nt_features = "nt", set_size = "ss", version = "abc", regex = TRUE)),
                   c(resp_error = FALSE, nt_features = TRUE, set_size = FALSE))
})

test_that("model_spec() of a fit gives the columns a pattern matched", {
  # one mock fit: the patterns are replaced only inside bmm()
  skip_on_cran()
  data <- withr::with_seed(1, data.frame(
    y = runif(30, -pi, pi), nt1 = runif(30, -pi, pi), nt2 = runif(30, -pi, pi), ss = 3
  ))
  fit <- suppressWarnings(suppressMessages(bmm(
    bmf(thetat ~ 1, thetant ~ 1, kappa ~ 1), data,
    mixture3p("y", nt_features = "nt", set_size = "ss", regex = TRUE),
    backend = "mock", mock_fit = 1, rename = FALSE
  )))
  spec <- model_spec(fit)
  expect_identical(spec$other_vars$nt_features, c("nt1", "nt2"))
  expect_false(any(spec$data_columns$regex))
})

test_that("model_spec() of a custom m3 lists the parameters its links name", {
  pars <- model_spec(m3(
    resp_cats = c("corr", "other", "npl"), num_options = c("n_corr", "n_other", "n_npl"),
    choice_rule = "simple", version = "custom", links = list(c = "log", a = "log")
  ))$parameters
  expect_identical(pars$parameter, c("b", "c", "a"))
  expect_identical(pars$link, c("identity", "log", "log"))
  expect_identical(pars$fixed, c(TRUE, FALSE, FALSE))
  expect_identical(pars$value, c(0.1, NA, NA))
  expect_identical(pars$description[2:3], c(NA_character_, NA_character_))
})

test_that("model_spec() of a custom m3 fit lists the parameters its formula uses", {
  # a model object that names a link the formula does not use is an ordinary
  # way to compare nested formulas; the mock fit takes 0.4 s, past the CRAN-tier
  # limit of R10
  skip_on_cran()
  model <- m3(
    resp_cats = c("corr", "other", "npl"), num_options = c(1, 4, 5),
    choice_rule = "simple", version = "custom", links = list(a = "log", c = "log", d = "log")
  )
  data <- withr::with_seed(3, data.frame(corr = rpois(20, 30), other = rpois(20, 10), npl = rpois(20, 5)))
  fit <- suppressWarnings(suppressMessages(bmm(
    bmf(corr ~ b + a + c, other ~ b + a, npl ~ b, a ~ 1, c ~ 1), data, model,
    backend = "mock", mock_fit = 1, rename = FALSE
  )))
  expect_identical(model_spec(fit)$parameters$parameter, c("b", "a", "c"))
  expect_identical(model_spec(model)$parameters$parameter, c("b", "a", "c", "d"))
})

test_that("model_spec() says whether a data row is one trial", {
  trial_level <- function(model) model_spec(model)$trial_level
  expect_true(trial_level(ddm("rt", "resp")))
  expect_true(trial_level(mixture2p("y")))
  expect_false(trial_level(ezdm("m", "v", "u", "n")))
  expect_false(trial_level(m3(c("corr", "other", "npl"), num_options = c(1, 4, 5), version = "ss")))
  expect_true(trial_level(sdt_yn("r", "s")))
  expect_false(trial_level(sdt_yn("r", "s", "n")))
  expect_true(trial_level(psychometric_function("r", "x")))
  expect_false(trial_level(psychometric_function("r", "x", n_trials = "n")))
  expect_true(trial_level(mpt(mpt_2htm_trees(), tree_id = "item_type", response = "resp")))
  expect_false(trial_level(mpt(mpt_2htm_trees(), tree_id = "item_type")))
})

test_that("a prior names any model parameter with dpar =, as model_spec() documents", {
  # one mock fit for every simulate case of the registry, the trial-row cases of
  # sdt_rating() included, whose parameters are non-linear for counts and
  # distributional for trial rows: a new model must keep this promise too;
  # 55 fits take about 19 s
  skip_on_cran()
  for (name in names(cases <- model_test_cases("simulate"))) {
    case <- cases[[name]]
    data <- withr::with_seed(1, simulate_data(case$model, case$pars, case$design, formula = case$formula))
    data$grp <- factor(rep_len(c("a", "b"), nrow(data)))
    # the specification, not the model's fields: a custom m3 lists its free
    # parameters only through its links before a fit
    spec_pars <- model_spec(case$model)$parameters
    free <- intersect(spec_pars$parameter[!spec_pars$fixed], names(case$formula))
    # class = "b" on a formula with coefficients for the first parameter,
    # class = "Intercept" on `~ 1` for the others: brms keeps an intercept as
    # a coefficient in some parameters and apart in others
    formula <- unclass(case$formula)
    formula[free] <- lapply(seq_along(free), function(i) {
      stats::as.formula(paste(free[i], if (i == 1) "~ 0 + grp" else "~ 1"))
    })
    # a member of a simplex group has no parameter of its own: its formula
    # goes to `<member>raw`, which the prior must name
    members <- unlist(model_spec(case$model)$other_vars$simplex)
    named <- ifelse(free %in% members, paste0(free, "raw"), free)
    strings <- paste0("normal(", -2 - seq_along(free), ", 1)")
    prior <- Reduce(`+`, lapply(seq_along(free), function(i) {
      brms::set_prior(strings[i], class = if (i == 1) "b" else "Intercept", dpar = named[i])
    }))
    # other warnings, such as the note on default priors, are not this test's
    expect_no_warning(
      fit <- suppressMessages(withCallingHandlers(
        bmm(do.call(bmf, unname(formula)), data, case$model, prior = prior,
            backend = "mock", mock_fit = 1, rename = FALSE),
        warning = function(w) if (!grepl("deprecated", conditionMessage(w))) invokeRestart("muffleWarning")
      )),
      message = "deprecated"
    )
    main <- names(brms::brmsterms(fit$formula)$dpars)[1]
    for (i in seq_along(free)) {
      rows <- fit$prior[fit$prior$prior == strings[i] & fit$prior$class %in% c("b", "Intercept"), ]
      on <- ifelse(nzchar(rows$nlpar), rows$nlpar, ifelse(nzchar(rows$dpar), rows$dpar, main))
      expect_identical(on, named[i], label = paste(name, named[i]))
    }
  }
})

test_that("model_spec() gives NA for trial_level where bmm cannot know it", {
  # a model of another package that states nothing: the class chain names no
  # bmm model
  foreign <- mixture2p("y")
  class(foreign) <- c("other_model", "bmmodel")
  foreign$trial_level <- NULL
  foreign$other_vars$trial_level <- NULL
  expect_identical(model_spec(foreign)$model, NA_character_)
  expect_identical(model_spec(foreign)$trial_level, NA)

  # a stored fit whose model version no current constructor has
  fit <- load_fixture_fit("bmmfit_mixture3p.rds")
  fit$bmm$model$version <- "no_such_version"
  expect_identical(model_spec(fit)$trial_level, NA)

  # a count model's fit made before trial rows existed carries no marker, and
  # its constructor has none at the top level
  expect_false(model_spec(load_fixture_fit("bmmfit_mpt_ppcheck.rds"))$trial_level)
})

test_that("model_spec() of a trial-row fit says one row is one trial", {
  # the marker sits in other_vars for the models that take both layouts
  data <- withr::with_seed(1, data.frame(r = rbinom(40, 1, 0.5), s = rep(0:1, 20)))
  fit <- suppressWarnings(suppressMessages(bmm(
    bmf(d ~ 1, criterion ~ 1), data, sdt_yn("r", "s"),
    backend = "mock", mock_fit = 1, rename = FALSE
  )))
  expect_true(model_spec(fit)$trial_level)
})
