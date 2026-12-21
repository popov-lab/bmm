test_that("bmm_models() returns the model names as a character vector", {
  models <- bmm_models()
  expect_s3_class(models, "bmm_models")
  expect_type(models, "character")
  expect_setequal(unclass(models), model_names())
  expect_true("imm" %in% models)
})

test_that("supported_models() is deprecated and returns bmm_models() or the plain names", {
  deprecation <- paste(
    "`supported_models()` is deprecated since bmm 1.4.0 and will be removed in bmm 1.6.0 at the earliest.",
    "Use `bmm_models()` instead."
  )
  expect_identical(collect_warnings(out <- supported_models())$warnings, deprecation)
  expect_identical(out, bmm_models())
  expect_identical(collect_warnings(out <- supported_models(print_call = FALSE))$warnings, deprecation)
  expect_identical(out, model_names())
})

test_that("model_registry() lists each model once per task it names, in the order of the tasks", {
  registry <- model_registry()
  expect_setequal(registry$model, model_names())
  expect_false(any(duplicated(registry[c("model", "group")])))
  expect_false(any(grepl("\\.$", registry$name)))
  expect_equal(
    unique(registry$group),
    c(
      "Continuous reproduction",
      "Categorical recall and n-AFC decisions",
      "Detection, recognition and confidence judgments",
      "Choices and response times"
    )
  )
  groups_of <- function(model) registry$group[registry$model == model]
  expect_equal(groups_of("imm"), "Continuous reproduction")
  expect_equal(groups_of("m3"), "Categorical recall and n-AFC decisions")
  expect_equal(groups_of("sdt_yn"), "Detection, recognition and confidence judgments")
  expect_equal(groups_of("psychometric_function"), "Detection, recognition and confidence judgments")
  expect_equal(groups_of("ddm"), "Choices and response times")
  expect_equal(
    groups_of("mpt"),
    c("Categorical recall and n-AFC decisions", "Detection, recognition and confidence judgments")
  )
  expect_equal(registry$name[registry$model == "imm"], "Interference Measurement Model")
})

test_that("model_registry() lists a model with an unknown or empty task after the known groups", {
  specs <- list(
    .model_imm(),
    list(name = "Foo Model", task = "Brand new task"),
    list(name = "Bar Model", task = c("Brand new task", "Continuous reproduction")),
    list(name = "Baz Model", task = "")
  )
  registry <- model_registry(c("imm", "foo", "bar", "baz"), specs = specs)
  expect_equal(unique(registry$group), c("Continuous reproduction", "Brand new task", "Other models"))
  expect_equal(registry$model[registry$group == "Continuous reproduction"], c("bar", "imm"))
  expect_equal(registry$model[registry$group == "Brand new task"], c("bar", "foo"))
  expect_equal(registry$model[registry$group == "Other models"], "baz")
})

test_that("the vocabularies list the tasks and domains in their documented order", {
  expect_identical(
    model_tasks,
    c(
      "Continuous reproduction",
      "Categorical recall and n-AFC decisions",
      "Detection, recognition and confidence judgments",
      "Choices and response times"
    )
  )
  expect_identical(
    model_domains,
    c("Working memory", "Long-term memory", "Perception", "Decision making", "Reasoning")
  )
})

test_that("format_model_list() appends unknown groups after the known ones", {
  extra <- data.frame(model = "foo", name = "Foo model", group = "Foo tasks")
  registry <- rbind(model_registry(), extra)
  txt <- format_model_list(registry, "text")
  expect_gt(which(txt == "Foo tasks"), which(txt == "Choices and response times"))
  expect_true("- foo(): Foo model" %in% txt)
  md <- format_model_list(registry, "md", headers = FALSE)
  expect_false(any(grepl("^\\*\\*", md)))
  expect_true(any(grepl("^- \\[`imm\\(\\)`\\]\\(https://venpopov.com/bmm/reference/imm.html\\)", md)))
})

test_that("bmm_models() prints every model once per task it names, without arguments", {
  expect_output(printed <- print(bmm_models()), "Continuous reproduction")
  expect_s3_class(printed, "bmm_models")
  out <- paste(capture.output(print(bmm_models())), collapse = "\n")
  count <- function(model) {
    hits <- gregexpr(glue::glue("- {model}\\(\\): "), out)[[1]]
    length(hits[hits > 0])
  }
  for (m in model_names()) {
    expect_equal(count(m), length(get_model(m)()$task), label = m)
  }
  expect_equal(count("mpt"), 2)
  expect_equal(count("imm"), 1)
  expect_match(out, "Continuous reproduction")
  expect_match(out, "Type  \\?modelname")
  expect_no_match(out, "resp_error")
})

test_that("bmm_models() formats per element and prints modified vectors as plain names", {
  models <- bmm_models()
  expect_equal(format(models), format(unclass(models)))
  expect_output(print(toupper(models)), "\"CSWALD\"")
})

test_that("bmm_models() combines with and takes plain character values in vctrs and dplyr", {
  skip_if_not_installed("vctrs")
  skip_if_not_installed("dplyr")
  expect_identical(vctrs::vec_c(bmm_models(), "x"), c(model_names(), "x"))
  expect_identical(vctrs::vec_c("x", bmm_models()), c("x", model_names()))
  expect_identical(vctrs::vec_c(bmm_models(), bmm_models()), rep(model_names(), 2))
  joined <- dplyr::left_join(
    dplyr::tibble(model = bmm_models()),
    dplyr::tibble(model = "imm", k = 1),
    by = "model"
  )
  expect_identical(joined$model, model_names())
  expect_equal(joined$k[joined$model == "imm"], 1)
  expect_equal(sum(!is.na(joined$k)), 1)
  expect_identical(vctrs::vec_c(bmm_models(), factor("x")), c(model_names(), "x"))
  expect_identical(vctrs::vec_c(factor("x"), bmm_models()), c("x", model_names()))
  expect_identical(vctrs::vec_c(bmm_models(), ordered("x")), c(model_names(), "x"))
  expect_identical(vctrs::vec_c(ordered("x"), bmm_models()), c("x", model_names()))
  expect_s3_class(vctrs::vec_cast("x", bmm_models()), "bmm_models")

  models <- dplyr::tibble(model = bmm_models())
  models[models$model == "imm", "model"] <- "IMM"
  expect_identical(as.character(models$model), sub("^imm$", "IMM", model_names()))
  appended <- dplyr::rows_append(models, dplyr::tibble(model = "x"))
  expect_identical(as.character(appended$model), c(models$model, "x"))
})

test_that("print_pretty_models_md(group = ) lists one group without headers", {
  out <- capture.output(print_pretty_models_md(group = "Continuous reproduction"))
  expect_true(any(grepl("`imm()`", out, fixed = TRUE)))
  expect_false(any(grepl("`ddm()`", out, fixed = TRUE)))
  expect_false(any(grepl("**", out, fixed = TRUE)))
  all_groups <- capture.output(print_pretty_models_md())
  expect_true(any(grepl("**Choices and response times**", all_groups, fixed = TRUE)))
  expect_error(print_pretty_models_md(group = "nope"), "Unknown model group")
  expect_error(print_pretty_models_md(group = character(0)), "must not be empty")
})

test_that("every data argument of every model version has a column role", {
  for (model in model_names()) {
    args <- formals(get_model2(model))
    no_default <- vapply(args, function(arg) is.symbol(arg) && as.character(arg) == "", TRUE)
    required <- setdiff(names(args)[no_default], "...")
    for (version in model_versions(model)) {
      roles <- column_roles(model, version)
      unlabeled <- setdiff(required, names(roles))
      stale <- setdiff(names(roles), names(args))
      expect(
        length(unlabeled) == 0,
        glue::glue("{model} {version}: no column role for {collapse_comma(unlabeled)}; add a model_column_roles.{model}() method in the model's file (see R/helpers-model.R)")
      )
      expect(
        length(stale) == 0,
        glue::glue("{model} {version}: column roles name arguments the constructor does not have: {collapse_comma(stale)}")
      )
    }
  }
})

test_that("data_column_roles keys name a model or one of its versions", {
  valid <- unlist(lapply(model_names(), function(model) {
    versions <- model_versions(model)
    c(model, if (!anyNA(versions)) paste0(model, "_", versions))
  }))
  expect_equal(setdiff(names(data_column_roles), valid), character(0))
})

test_that("model_versions() lists the versions a constructor accepts", {
  expect_equal(model_versions("imm"), c("full", "bsc", "abc"))
  expect_equal(model_versions("m3"), c("custom", "ss", "cs"))
  expect_equal(model_versions("ezdm"), c("3par", "4par"))
  expect_equal(model_versions("mixture2p"), c("simple", "slot", "slot_averaging"))
  expect_equal(model_versions("mixture3p"), c("simple", "slot", "slot_averaging"))
})

test_that("imm(), m3(), ezdm() and sdm() refuse an unknown version", {
  expect_error(sdm("y", version = "xyz"), "should be \"simple\"")
  expect_error(imm("y", "x", "d", "s", version = "xyz"), "should be one of")
  expect_error(m3(c("corr", "other"), c(1, 4), version = "xyz"), "should be one of")
  expect_error(ezdm("m", "v", "n", "t", version = "xyz"), "should be one of")
  expect_error(mixture3p("y", "x", "s", version = "xyz"), "should be one of")
})

test_that("parameter_label() keeps the name before the first separator", {
  expect_equal(parameter_label("Drift rate = Average rate of evidence accumulation"), "Drift rate")
  expect_equal(parameter_label("Sensitivity: d' under equal variance (the default)."), "Sensitivity")
  expect_equal(parameter_label("Context activation. Added to the cued item."), "Context activation")
  expect_equal(
    parameter_label("d_a sensitivity (= d' when sdratio is fixed): the distance"),
    "d_a sensitivity (= d' when sdratio is fixed)"
  )
  expect_equal(parameter_label("Spatial similarity gradient"), "Spatial similarity gradient")
})

test_that("estimated parameter labels have balanced parentheses", {
  for (model in model_names()) {
    for (version in model_versions(model)) {
      spec <- model_specimen(model, version)
      estimated <- setdiff(names(spec$parameters), names(spec$fixed_parameters))
      labels <- parameter_label(vapply(spec$parameters[estimated], as.character, ""))
      open <- lengths(regmatches(labels, gregexpr("(", labels, fixed = TRUE)))
      close <- lengths(regmatches(labels, gregexpr(")", labels, fixed = TRUE)))
      expect_equal(open, close, ignore_attr = TRUE)
    }
  }
})

test_that("model_overview() has one row per version with its own columns and parameters", {
  overview <- model_overview()
  n_versions <- sum(lengths(lapply(model_names(), model_versions)))
  expect_equal(nrow(overview), n_versions)

  imm_rows <- overview[grepl("`imm()`", overview$Model, fixed = TRUE), ]
  expect_equal(nrow(imm_rows), 3)
  abc <- grepl("version `abc`", imm_rows$Model, fixed = TRUE)
  expect_false(grepl("nt_distances", imm_rows$`Data columns`[abc]))
  expect_true(all(grepl("nt_distances", imm_rows$`Data columns`[!abc])))
  expect_false(grepl("`s`", imm_rows$`Key parameters`[abc]))

  custom <- overview[grepl("version `custom`", overview$Model, fixed = TRUE), ]
  expect_match(custom$`Key parameters`, "your formula defines them")

  dpsdt <- overview[grepl("version `dpsdt`", overview$Model, fixed = TRUE), ]
  expect_match(dpsdt$`Key parameters`, "Fixed by default: `sdratio`, `Ro`, `Rn`", fixed = TRUE)
  expect_false(grepl("`Ro`:", dpsdt$`Key parameters`, fixed = TRUE))

  cdp <- overview[grepl("`sdt_cdp()`", overview$Model, fixed = TRUE), ]
  expect_false(grepl("n_new", cdp$`Data columns`, fixed = TRUE))
  expect_match(cdp$`Data columns`, "`response`:", fixed = TRUE)

  imm_full <- overview[grepl("imm.html), version `full`", overview$Model, fixed = TRUE), ]
  expect_false(grepl("mu2|kappa2", imm_full$`Key parameters`))

  m3_ss <- overview[grepl("m3.html), version `ss`", overview$Model, fixed = TRUE), ]
  expect_match(m3_ss$`Data columns`, "correct, other list item, not-presented lure", fixed = TRUE)
  m3_cs <- overview[grepl("m3.html), version `cs`", overview$Model, fixed = TRUE), ]
  expect_match(m3_cs$`Data columns`, "each of 5 categories", fixed = TRUE)

  mpt_row <- overview[grepl("`mpt()`", overview$Model, fixed = TRUE), ]
  expect_match(mpt_row$`Data columns`, "`trees`: number of responses in each response category", fixed = TRUE)
  expect_match(mpt_row$`Data columns`, "`covariates`:", fixed = TRUE)

  mixture2p <- overview[grepl("`mixture2p()`", overview$Model, fixed = TRUE), ]
  expect_equal(nrow(mixture2p), 3)
  slot <- grepl("version `slot", mixture2p$Model, fixed = TRUE)
  expect_true(all(grepl("set_size", mixture2p$`Data columns`[slot])))
  expect_false(grepl("set_size", mixture2p$`Data columns`[!slot]))

  rt_models <- model_overview(group = "Choices and response times")
  registry <- model_registry()
  in_group <- registry$model[registry$group == "Choices and response times"]
  expect_setequal(unique(sub("^\\[`([a-z0-9_]+)\\(\\)`.*$", "\\1", rt_models$Model)), in_group)
})

test_that("check_model() refuses invalid models and accepts valid models", {
  expect_error(check_model("invalid_model"))
  expect_error(check_model(structure(list(), class = "invalid")))
  expect_error(check_model(sdm), "Did you forget")
  okmodels <- model_names()
  for (model in okmodels) {
    if (model == "m3") next
    model <- model_specimen(model)
    expect_silent(check_model(model))
    expect_type(check_model(model), "list")
  }
})

test_that("check_model() works with regular expressions", {
  dat <- small_data()
  models1 <- list(
    mixture3p("dev_rad",
      nt_features = paste0("col_nt", 1:7),
      set_size = "set_size"
    ),
    imm("dev_rad",
      nt_features = paste0("col_nt", 1:7),
      nt_distances = paste0("dist_nt", 1:7),
      set_size = "set_size"
    ),
    imm("dev_rad",
      nt_features = paste0("col_nt", 1:7),
      nt_distances = paste0("dist_nt", 1:7),
      set_size = "set_size",
      version = "bsc"
    ),
    imm("dev_rad",
      nt_features = paste0("col_nt", 1:7),
      set_size = "set_size",
      version = "abc"
    )
  )
  models2 <- list(
    mixture3p("dev_rad",
      nt_features = "col_nt",
      set_size = "set_size",
      regex = TRUE
    ),
    imm("dev_rad",
      nt_features = "col_nt",
      nt_distances = "dist_nt",
      set_size = "set_size",
      regex = TRUE
    ),
    imm("dev_rad",
      nt_features = "col_nt",
      nt_distances = "dist_nt",
      set_size = "set_size",
      regex = TRUE,
      version = "bsc"
    ),
    imm("dev_rad",
      nt_features = "col_nt",
      set_size = "set_size",
      regex = TRUE,
      version = "abc"
    )
  )

  for (i in 1:length(models1)) {
    check1 <- check_model(models1[[i]], dat)
    check2 <- check_model(models2[[i]], dat)
    attributes(check1) <- NULL
    attributes(check2) <- NULL
    expect_equal(check1, check2)
  }
})

test_that("check_model() leaves an already checked model unchanged and silent", {
  # update() checks the stored model again whenever the formula changes
  m3_custom <- m3(
    resp_cats = c("corr", "other", "dist", "npl"),
    num_options = c("n_corr", "n_other", "n_dist", "n_npl"),
    choice_rule = "simple"
  )
  m3_custom$links <- list(c = "log", a = "log", d = "log")
  rt_data <- data.frame(rt = c(0.5, 0.7), response = c(1, 0))
  cases <- list(
    m3_custom = list(
      model = m3_custom, data = oberauer_lewandowsky_2019_e1,
      formula = bmf(
        corr ~ b + a + c, other ~ b + a, dist ~ b + d, npl ~ b,
        c ~ 1, a ~ 1, d ~ 1
      )
    ),
    sdm = list(model = sdm("dev_rad"), data = small_data(), formula = bmf(c ~ 1, kappa ~ 1)),
    imm = list(
      model = imm("dev_rad", "col_nt", "dist_nt", "set_size", regex = TRUE),
      data = small_data(), formula = bmf(kappa ~ 1, c ~ 1, a ~ 1, s ~ 1)
    ),
    ddm = list(model = ddm("rt", "response"), data = rt_data, formula = bmf(drift ~ 1, bound ~ 1, ndt ~ 1)),
    cswald = list(
      model = cswald("rt", "response", version = "simple"), data = rt_data,
      formula = bmf(drift ~ 1, bound ~ 1, ndt ~ 1)
    ),
    sdt_rating = list(
      model = sdt_rating(c("r1", "r2", "r3", "r4"), "stimulus"),
      data = data.frame(stimulus = 0:1, r1 = 1, r2 = 1, r3 = 1, r4 = 1),
      formula = bmf(d ~ 1, criterion ~ 1, spacing ~ 1)
    )
  )

  for (case in cases) {
    checked <- suppressWarnings(suppressMessages(check_model(case$model, case$data, case$formula)))
    expect_silent(rechecked <- check_model(checked, case$data, case$formula))
    expect_identical(rechecked, checked)
  }
})

test_that("use_model_template() prevents duplicate models", {
  skip_on_cran()
  okmodels <- model_names()
  for (model in okmodels) {
    expect_error(use_model_template(model))
  }

  model_files <- list.files(path = "R/", pattern = "^model_.*\\.R$")
  model_files_names <- gsub("^model_", "", model_files)
  model_files_names <- gsub("\\.R$", "", model_files_names)
  for (model in model_files_names) {
    expect_error(use_model_template(model))
  }
})

test_that("use_model_template() generates a flat-defaults unversioned scaffold", {
  skip_on_cran()
  out <- paste(
    capture.output(use_model_template("tmpl_unver", testing = TRUE)),
    collapse = "\n"
  )
  expect_match(out, ".tmpl_unver_defaults <- list(", fixed = TRUE)
  expect_match(out, 'parameters = .tmpl_unver_defaults[["parameters"]]', fixed = TRUE)
  expect_match(out, 'init_ranges = .tmpl_unver_defaults[["init_ranges"]]', fixed = TRUE)
  expect_match(out, 'main = "normal(0, 1)", effects = "normal(0, 0.5)", sd = "exponential(1)"', fixed = TRUE)
  expect_match(out, 'main = "normal(0, 0.5)", effects = "normal(0, 0.5)", sd = "exponential(2)"', fixed = TRUE)
  expect_false(grepl("_version_table", out, fixed = TRUE))
  expect_false(grepl("match.arg", out, fixed = TRUE))
  expect_false(grepl("void_mu", out, fixed = TRUE))
  expect_match(out, "simulate_data.tmpl_unver <- function(model, pars, design = NULL", fixed = TRUE)
  expect_match(out, "sim <- .simulate_pars(model, pars, design, scale)", fixed = TRUE)
  expect_match(out, "`simulate` case for every version", fixed = TRUE)
  expect_no_error(parse(text = out))
})

test_that("use_model_template() generates a version-table versioned scaffold", {
  skip_on_cran()
  out <- paste(
    capture.output(
      use_model_template("tmpl_ver", versions = c("simple", "full"), testing = TRUE)
    ),
    collapse = "\n"
  )
  expect_match(out, ".tmpl_ver_version_table <- list(", fixed = TRUE)
  expect_match(out, "simple = list(", fixed = TRUE)
  expect_match(out, "full = list(", fixed = TRUE)
  expect_match(out, "version = c('simple', 'full')", fixed = TRUE)
  expect_match(out, "version <- match.arg(version)", fixed = TRUE)
  expect_match(out, 'parameters = .tmpl_ver_version_table[[version]][["parameters"]]', fixed = TRUE)
  expect_match(out, 'paste0("tmpl_ver_", version)', fixed = TRUE)
  expect_false(grepl("void_mu", out, fixed = TRUE))
  expect_no_error(parse(text = out))
})

test_that("use_model_template() composes a custom family with versions", {
  skip_on_cran()
  out <- paste(
    capture.output(
      use_model_template(
        "tmpl_cf",
        versions = c("a", "b"),
        custom_family = TRUE,
        stanvar_blocks = c("functions", "likelihood"),
        testing = TRUE
      )
    ),
    collapse = "\n"
  )
  expect_match(out, "custom_family(", fixed = TRUE)
  expect_match(out, "_version_table", fixed = TRUE)
  expect_match(out, "match.arg", fixed = TRUE)
  expect_match(out, "brms::stanvar(scode = stan_functions", fixed = TRUE)
  expect_match(out, "log_lik = log_lik_tmpl_cf,\n", fixed = TRUE)
  expect_match(out, "posterior_predict = posterior_predict_tmpl_cf,\n", fixed = TRUE)
  expect_match(out, "posterior_epred = posterior_epred_tmpl_cf\n", fixed = TRUE)
  expect_match(out, "posterior_epred_tmpl_cf <- function(prep)", fixed = TRUE)
  expect_match(out, "log_lik_tmpl_cf <- function(i, prep)", fixed = TRUE)
  expect_match(out, "posterior_predict_tmpl_cf <- function(i, prep, ...)", fixed = TRUE)
  expect_no_error(parse(text = out))
})

test_that("use_model_template() gives the alias a roxygen block of its own", {
  skip_on_cran()
  skip_if_not_installed("roxygen2")
  for (versions in list(NULL, c("simple", "full"))) {
    out <- paste(
      capture.output(
        use_model_template("tmpl_rox", versions, custom_family = TRUE,
                           stanvar_blocks = "functions", testing = TRUE)
      ),
      collapse = "\n"
    )
    blocks <- roxygen2::parse_text(out, env = NULL)
    alias <- Filter(
      function(block) identical(roxygen2::block_get_tag_value(block, "name"), "tmpl_rox"),
      blocks
    )
    expect_length(alias, 1)
    expect_in("bmmodel", roxygen2::block_get_tag_value(alias[[1]], "keywords"))
    expect_false(roxygen2::block_has_tags(alias[[1]], "exportS3Method"))
  }
})

test_that("generated template code constructs a valid bmmodel", {
  skip_on_cran()
  gen_env <- function(name, ...) {
    txt <- paste(
      capture.output(use_model_template(name, testing = TRUE, ...)),
      collapse = "\n"
    )
    env <- new.env(parent = asNamespace("bmm"))
    eval(parse(text = txt), envir = env)
    env
  }

  unver <- gen_env("tmpl_build_unver")
  model_u <- unver$.model_tmpl_build_unver(resp_var1 = "y", links = list(par1 = "log"))
  expect_equal(class(model_u), c("bmmodel", "tmpl_build_unver"))
  expect_equal(model_u$version, "NA")
  expect_equal(model_u$links$par1, "log")
  expect_false("void_mu" %in% names(model_u))
  expect_equal(model_u$default_priors$par2$sd, "exponential(2)")

  model_vars <- unver$.model_tmpl_build_unver(resp_var1 = "y", required_arg1 = "v", required_arg2 = "w")
  expect_identical(
    deparse1(unver$bmf2bf.tmpl_build_unver(model_vars, bmf(par1 ~ 1))$formula),
    "y | vreal(v) ~ 1"
  )
  # bmm() passes fit_args and other pipeline arguments through ...
  expect_identical(unver$postprocess_brm.tmpl_build_unver(model_vars, fit = 1, fit_args = list()), 1)

  ver <- gen_env("tmpl_build_ver", versions = c("simple", "full"))
  model_v <- ver$.model_tmpl_build_ver(resp_var1 = "y", version = "full")
  expect_equal(class(model_v), c("bmmodel", "tmpl_build_ver", "tmpl_build_ver_full"))
  expect_equal(model_v$version, "full")
  expect_equal(
    lapply(model_v$default_priors, `[[`, "sd"),
    list(par1 = "exponential(1)", par2 = "exponential(2)")
  )
  expect_error(
    ver$tmpl_build_ver("y", "a", "b", version = "nope"),
    "should be one of"
  )
})

test_that("model constructors and the template list their fields in the canonical order", {
  skip_on_cran()
  canonical <- c(
    "resp_vars", "other_vars", "domain", "task", "name", "citation", "version",
    "requirements", "parameters", "links", "links_fixed", "fixed_parameters",
    "alternative_parameters", "default_priors", "init_ranges", "trial_level", "functions",
    "deprecated_parameters", "dpar_since", "variable_precision", "vp_nodes"
  )
  # m3 builds its inits in create_initfun.m3() and drops an empty
  # default_priors; only models with interchangeable parameters declare
  # alternative_parameters; links_fixed lists the parameters whose links the
  # model sets itself, which check_links() leaves alone (mpt simplex groups);
  # models that take counts and trial rows keep trial_level in other_vars; the
  # last four belong to the circular mixture models only
  optional <- c(
    "links_fixed", "alternative_parameters", "default_priors", "init_ranges", "trial_level",
    "deprecated_parameters", "dpar_since", "variable_precision", "vp_nodes"
  )
  expect_canonical <- function(model, label) {
    fields <- names(model)
    # the deprecation warnings of renamed parameters take their release from it
    if ("deprecated_parameters" %in% fields) expect_true("dpar_since" %in% fields, label = label)
    expect_identical(fields, intersect(canonical, fields), label = label)
    expect_in(setdiff(canonical, fields), optional)
  }

  ns <- asNamespace("bmm")
  for (constructor in ls(ns, pattern = "^\\.model_", all.names = TRUE)) {
    expect_canonical(get(constructor, envir = ns)(), constructor)
  }
  # user priors on an m3 version without defaults are appended after construction
  expect_canonical(
    .model_m3(resp_cats = "a", default_priors = list(a = list(main = "normal(0, 1)"))),
    ".model_m3 with default_priors"
  )

  for (versions in list(NULL, c("simple", "full"))) {
    env <- new.env(parent = ns)
    eval(
      parse(text = capture.output(use_model_template("tmpl_order", versions, testing = TRUE))),
      envir = env
    )
    expect_canonical(env$.model_tmpl_order(), "use_model_template() scaffold")
  }
})

test_that("every model and version takes its domain, task and name from the vocabulary", {
  skip_on_cran()
  for (model in model_names()) {
    for (version in model_versions(model)) {
      spec <- if (is.na(version)) get_model(model)() else get_model(model)(version = version)
      label <- paste(model, version)
      for (field in c("domain", "task")) {
        values <- spec[[field]]
        vocabulary <- if (field == "domain") model_domains else model_tasks
        expect(
          is.character(values) && length(values) > 0 && all(values %in% vocabulary),
          glue::glue("{label}: `{field}` must be one or more of the vocabulary, not {collapse_comma(values)}")
        )
      }
      name <- spec$name
      expect(
        is.character(name) && length(name) == 1 && nzchar(name),
        glue::glue("{label}: `name` must be one non-empty string")
      )
      expect(
        !grepl("\\.$|\\b(19|20)[0-9]{2}\\b| by ", name),
        glue::glue("{label}: `name` holds the model's name only, not a citation: '{name}'")
      )
    }
  }
})

test_that("use_model_template() points authors to the vocabularies for domain, task and name", {
  scaffold <- paste(capture.output(use_model_template("tmpl_vocab", testing = TRUE)), collapse = "\n")
  expect_match(scaffold, "model_domains", fixed = TRUE)
  expect_match(scaffold, "model_tasks", fixed = TRUE)
  expect_match(scaffold, "`name` holds the model's name only", fixed = TRUE)
})

test_that("stancode() works with bmmformula", {
  skip_on_cran() # over 0.4 s in CRAN mode (ADR 0004, R10)
  ff <- bmmformula(kappa ~ 1, thetat ~ 1, thetant ~ 1)
  model <- mixture3p("dev_rad", "col_nt", set_size = "set_size", regex = TRUE)
  sc <- stancode(ff, small_data(), model = model)
  expect_equal(class(sc)[1], "character")
})

test_that("no check for with stancode function", {
  withr::local_options("bmm.sort_data" = "check")
  expect_no_message(stancode(
    bmf(kappa ~ set_size, c ~ set_size),
    small_data(),
    sdm("dev_rad")
  ))
})

test_that("add_bmm_version_to_stancode() names bmm once, with the current version", {
  version <- utils::packageVersion("bmm")
  body <- "\nfunctions {\n}\n"
  expected <- paste0("// generated with brms 2.23.0 and bmm ", version, body)
  once <- add_bmm_version_to_stancode(paste0("// generated with brms 2.23.0", body))
  expect_identical(once, expected)
  expect_identical(add_bmm_version_to_stancode(once), expected)
  expect_identical(
    add_bmm_version_to_stancode(paste0("// generated with brms 2.23.0 and bmm 0.9.0", body)),
    expected
  )
  expect_identical(
    add_bmm_version_to_stancode(
      paste0("// generated with brms 2.23.0 and bmm 1.3.2.9000 and bmm 1.3.2.9000", body)
    ),
    expected
  )
})

test_that("add_bmm_version_to_stancode() keeps the class and leaves code without a brms header alone", {
  code <- structure("// generated with brms 2.23.0\nfunctions {\n}\n", class = c("character", "brmsmodel"))
  expect_s3_class(add_bmm_version_to_stancode(add_bmm_version_to_stancode(code)), "brmsmodel")
  expect_identical(add_bmm_version_to_stancode("functions {\n}\n"), "functions {\n}\n")
  expect_identical(
    add_bmm_version_to_stancode("functions {\n  // brms-style helper\n}\n"),
    "functions {\n  // brms-style helper\n}\n"
  )
})

test_that("update_model_fixed_parameters() works", {
  model1 <- sdm("y")
  formula <- bmf(mu ~ set_size, kappa = 3, c ~ 1)
  model2 <- update_model_fixed_parameters(model1, formula)
  expect_equal(model1$fixed_parameters, list(mu = 0))
  expect_equal(model2$fixed_parameters, list(kappa = 3))
})

test_that("model_docs() keeps the trial-level part out of 'all' and the stimulus bullet off sdt_mafc", {
  docs <- function(model, ...) paste(model_docs(model, ...), collapse = "\n")
  expect_no_match(docs(sdt_yn("r", "s")), "Requirements for one row per trial", fixed = TRUE)
  expect_match(docs(sdt_yn("r", "s"), components = "trial_level"), "With `bias`", fixed = TRUE)
  mafc <- docs(sdt_mafc("c", m = 4), components = "trial_level")
  expect_match(mafc, "Requirements for one row per trial", fixed = TRUE)
  expect_no_match(mafc, "criterion", fixed = TRUE)
})

test_that("resolve_fixed_links switches a parameter's link while it is fixed", {
  model <- structure(
    list(
      parameters = list(a = "a", b = "b"),
      links = list(a = "log", b = "log"),
      links_fixed = list(b = "identity"),
      fixed_parameters = list(b = 0)
    ),
    class = "bmmodel"
  )

  fixed <- resolve_fixed_links(model)
  expect_equal(fixed$links$b, "identity")
  expect_equal(fixed$links$a, "log")

  freed <- update_model_fixed_parameters(fixed, bmf(a ~ 1, b ~ 1))
  expect_null(freed$fixed_parameters$b)
  expect_equal(freed$links$b, "log")

  refixed <- update_model_fixed_parameters(freed, bmf(a ~ 1, b = 0))
  expect_equal(refixed$fixed_parameters$b, 0)
  expect_equal(refixed$links$b, "identity")
})
