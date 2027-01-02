# Changelog

## bmm (development version)

#### New models

- Add the **psychometric function**
  ([`psychometric_function()`](https://venpopov.com/bmm/dev/reference/psychometric_function.md))
  for detection and discrimination at varying stimulus intensity, from
  0/1 responses per trial or counts per level. It estimates the
  `midpoint` and `width` of a normal, logistic, Gumbel, Weibull,
  log-normal or log-logistic sigmoid, and a guess and lapse rate; either
  rate can instead be fixed in the call, e.g. `guess = 0.5` for 2AFC.
  [`psychometric_threshold()`](https://venpopov.com/bmm/dev/reference/psychometric_threshold.md)
  returns thresholds and slopes at any target performance. Also adds
  [`dpsychometric_function()`](https://venpopov.com/bmm/dev/reference/psychometric_function_dist.md)
  and
  [`rpsychometric_function()`](https://venpopov.com/bmm/dev/reference/psychometric_function_dist.md).
  See
  [`?psychometric_function`](https://venpopov.com/bmm/dev/reference/psychometric_function.md)
  ([\#507](https://github.com/popov-lab/bmm/issues/507)). Thanks to
  [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- Add the **EZ Circular Diffusion Model** (`ezcdm`) for
  continuous-report tasks with response times (Qarehdaghi & Amani Rad,
  2024). It estimates drift rate, boundary and non-decision time, and in
  `version = "4par"` the drift angle, from the circular mean and
  variance of the response angles and the mean and variance of the
  response times per participant and condition.
  [`ezcdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezcdm_summary_stats.md)
  computes these statistics from trial data and by default corrects them
  for contaminant trials. Also adds
  [`dezcdm()`](https://venpopov.com/bmm/dev/reference/ezcdm_dist.md) and
  [`rezcdm()`](https://venpopov.com/bmm/dev/reference/ezcdm_dist.md).
  See [`?ezcdm`](https://venpopov.com/bmm/dev/reference/ezcdm.md) and
  the EZ circular diffusion article
  ([\#150](https://github.com/popov-lab/bmm/issues/150)). Thanks to
  [@GidonFrischkorn](https://github.com/GidonFrischkorn)

#### New features

- bmm fits now work with the easystats packages
  ([\#477](https://github.com/popov-lab/bmm/issues/477)).
  `parameters::model_parameters()` and
  `bayestestR::describe_posterior()` summarise each model parameter on
  its own, without the fixed `mu` of the response-time models, and
  `modelbased::estimate_means(fit, by = "set_size", predict = "c")`
  returns a parameter on its native scale. insight now finds the
  predictors, response variables, data and priors you gave to
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md); these
  functions failed on
  [`m3()`](https://venpopov.com/bmm/dev/reference/m3.md) and
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) fits.
- `modelbased::estimate_means()`, `estimate_contrasts()` and
  `estimate_relation()` with `predict = "<parameter>"` now return that
  model parameter on its native scale, as
  [`native_parameters()`](https://venpopov.com/bmm/dev/reference/native_parameters.md)
  does ([\#479](https://github.com/popov-lab/bmm/issues/479)). The
  mixture weights are probabilities: `predict = "thetat"` gives the
  probability of a target response. These calls failed on
  [`mixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p.md),
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) and
  [`m3()`](https://venpopov.com/bmm/dev/reference/m3.md) fits.
  `insight::get_predicted()` without `predict` now predicts the first
  estimated parameter and says which.
- `report::report(fit)` now describes a bmm fit by the model’s name, its
  formula and the priors in bmm’s parameter names, with all response
  variables in one sentence
  ([\#478](https://github.com/popov-lab/bmm/issues/478)). It failed on
  [`m3()`](https://venpopov.com/bmm/dev/reference/m3.md) and
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) fits. Its
  closing paragraph now gives the fit’s largest R-hat, smallest ESS and
  divergent transitions, as
  [`report_convergence()`](https://venpopov.com/bmm/dev/reference/report_convergence.md)
  does, instead of thresholds. `performance::model_performance()`
  returns LOOIC and WAIC only; R2 and RMSE are not defined for bmm
  models.
- `report_methods(fit)` drafts the methods paragraph for a fitted model:
  the model, the versions of bmm, brms, Stan and R, the sampler
  settings, the formula, the priors and the convergence diagnostics,
  followed by a reference list from the model and the installed
  packages. Edit the draft before you use it; `sections` selects and
  orders its parts. `report_convergence(fit)` gives the R-hat, effective
  sample sizes and divergent transitions as a table or a sentence. Fits
  now store the R version they ran in
  ([\#432](https://github.com/popov-lab/bmm/issues/432)).
- New
  [`add_chains()`](https://venpopov.com/bmm/dev/reference/add_chains.md)
  samples more chains for a fitted model and returns one fit with all
  chains;
  [`fit_info()`](https://venpopov.com/bmm/dev/reference/fit_info.md)
  reports each of them. Criteria added with
  [`brms::add_criterion()`](https://paulbuerkner.com/brms/reference/add_criterion.html),
  such as `loo`, are removed from the result, because they describe the
  old chains only; add them again
  ([\#555](https://github.com/popov-lab/bmm/issues/555)).
- [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) now works
  with `backend = "stanli"`, an experimental backend that fits without a
  C++ toolchain. Before, every such fit warned that the control setting
  `step_size` is ignored, and
  [`update()`](https://rdrr.io/r/stats/update.html) stopped.
  [`add_chains()`](https://venpopov.com/bmm/dev/reference/add_chains.md)
  takes these fits too, and `bmm_setup(backend = "stanli")` checks your
  machine. `cswald(version = "simple")` cannot be fitted with stanli
  yet; use `cmdstanr` or `rstan` for it. The backend needs brms 2.24.0
  or later and the stanli package, which is not on CRAN:
  `install.packages("stanli", repos = c("https://seantalts.r-universe.dev", getOption("repos")))`.
  `cmdstanr` stays the default
  ([\#776](https://github.com/popov-lab/bmm/issues/776)).
- [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md) takes
  `activation = "laplace"` for the SDM with a Laplace activation kernel
  (Oberauer, 2023, eq. 2 and Table 2), and `scaling = "density"`,
  `"peak"` or `"range"` for what `c` measures: the weight of a unit-area
  activation, the activation of the target, or the target-opposite
  contrast. `sdm("y")` fits what it fitted before.
  [`dsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md),
  [`psdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md),
  [`qsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md) and
  [`rsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md) take
  both arguments; see
  [`?sdm`](https://venpopov.com/bmm/dev/reference/sdm.md) for the
  formulas and the priors. The Laplace activation has its own default
  priors per scaling.
  [`c_laplace_circle2line()`](https://venpopov.com/bmm/dev/reference/c_parametrizations.md)
  converts the Laplace `c` with `scaling = "density"` to that of
  Oberauer’s eq. 2
  ([\#558](https://github.com/popov-lab/bmm/issues/558)).
- [`link_transform()`](https://venpopov.com/bmm/dev/reference/link_transform.md)
  is now exported. It converts values between the native scale of a
  model parameter and the scale of its link (`log`, `logit`, `tan_half`
  and nine others), so packages that transform bmm parameters can use
  bmm’s table and need no copy. The `softmax` link of mixture weights is
  not part of it;
  [`native_parameters()`](https://venpopov.com/bmm/dev/reference/native_parameters.md)
  returns the weights
  ([\#635](https://github.com/popov-lab/bmm/issues/635)).
- New
  [`simulate_data()`](https://venpopov.com/bmm/dev/reference/simulate_data.md)
  simulates data from any bmm model, given its parameters on the model’s
  own scale (the link scale, or the native scale with
  `scale = "native"`) and a design, in the layout
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) expects: pass
  the result to [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md)
  as it is. The true values come back on the link scale in
  `attr(, "simulate_pars")`. Packages that validate bmm models no longer
  need an adapter for each model
  ([\#634](https://github.com/popov-lab/bmm/issues/634)).
- New
  [`model_spec()`](https://venpopov.com/bmm/dev/reference/model_spec.md)
  returns a model’s specification in one documented list: its parameters
  with their links and fixed values, the default priors, the initial
  value ranges, the data columns it reads and the names of its density
  and generator functions. It also takes a fitted model. Packages that
  build on bmm should read this list instead of the fields of the model
  object, which can change in any release
  ([\#633](https://github.com/popov-lab/bmm/issues/633)).
- [`sdt_yn()`](https://venpopov.com/bmm/dev/reference/sdt_yn.md) and
  [`sdt_mafc()`](https://venpopov.com/bmm/dev/reference/sdt_mafc.md) now
  take one row per trial: leave out `n_trials` and code `response` as 0
  or 1. Trial rows allow item random effects, such as
  `bmf(d ~ 1 + (1 | id) + (1 | item), criterion ~ 1 + (1 | id) + (1 | item))`,
  which counts aggregated over items cannot carry.
  [`bmm_data_check()`](https://venpopov.com/bmm/dev/reference/bmm_data_check.md)
  then reports observations per participant and per item instead of one
  cell per trial; it takes the first grouping variable of the formula,
  such as `id` in `(1 | id)`, as the participant. Aggregated counts with
  `n_trials` work as before
  ([\#646](https://github.com/popov-lab/bmm/issues/646)).
- [`sdt_rating()`](https://venpopov.com/bmm/dev/reference/sdt_rating.md),
  [`sdt_ranking()`](https://venpopov.com/bmm/dev/reference/sdt_ranking.md)
  and [`sdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp.md)
  now take one row per trial, so they also allow item random effects.
  [`sdt_rating()`](https://venpopov.com/bmm/dev/reference/sdt_rating.md)
  reads the rating from one column given in `response`, with the number
  of categories in the new argument `n_ratings`.
  [`sdt_ranking()`](https://venpopov.com/bmm/dev/reference/sdt_ranking.md)
  reads the target’s rank from one column.
  [`sdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp.md) reads
  each trial’s judgment and confidence from the columns named in the new
  arguments `judgment` and `confidence`. Count columns work as before
  ([\#646](https://github.com/popov-lab/bmm/issues/646)).
- [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) now takes one
  row per trial: name the column that holds each trial’s response
  category in `response`, such as
  `mpt(trees, tree_id = "tree", response = "resp")` with `resp` holding
  `"old"` or `"new"`;
  [`mpt_from_string()`](https://venpopov.com/bmm/dev/reference/mpt_from_string.md)
  and
  [`mpt_from_eqn()`](https://venpopov.com/bmm/dev/reference/mpt_from_eqn.md)
  take `response` too. Trial rows allow item random effects, such as
  `bmf(D ~ 1 + (1 | id) + (1 | item), g ~ 1 + (1 | id))`, and covariates
  that change from trial to trial. A missing or unknown response
  category stops with a message. Aggregated counts work as before
  ([\#646](https://github.com/popov-lab/bmm/issues/646)).
- [`native_parameters()`](https://venpopov.com/bmm/dev/reference/native_parameters.md)
  gained `population_summary`. With `"mean"` it returns the mean and SD
  of each parameter across participants, with `"median"` the median and
  quartiles. Use it to report group-level results on the native scale.
  `re_formula = NA` gives the median participant, and predicting for a
  new level gives one new participant, whose interval is not a credible
  interval for the population mean
  ([\#531](https://github.com/popov-lab/bmm/issues/531)).
- mixture2p:
  [`mixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p.md)
  gains `version = "slot"` and `version = "slot_averaging"`, the
  capacity models of Zhang and Luck (2008). In the slot model an item is
  held at full precision or not at all; in slot averaging `K` slots are
  shared out over the items, and an item holding more slots is more
  precise. Both need `set_size`, which should vary: with a single set
  size, `K` is estimated only below it.
  [`dmixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p_dist.md)
  and
  [`rmixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p_dist.md)
  gain `K`, `set_size` and `version`; their capacity versions stop
  without `set_size`
  ([\#398](https://github.com/popov-lab/bmm/issues/398)).
- mixture3p:
  [`mixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p.md)
  gains `version = "slot"` and `version = "slot_averaging"`, which
  replace the target and non-target weights by a capacity `K` (how often
  a response comes from memory) and `ptarget`, the probability that a
  response from memory reports the target rather than a non-target. They
  cannot be fitted with `threads`:
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md),
  [`stancode()`](https://venpopov.com/bmm/dev/reference/stancode.bmmformula.md)
  and [`update()`](https://rdrr.io/r/stats/update.html) stop with a
  message that says so, so fit them without; the `simple` version still
  takes `threads`. See
  [`?mixture3p`](https://venpopov.com/bmm/dev/reference/mixture3p.md)
  ([\#398](https://github.com/popov-lab/bmm/issues/398),
  [\#720](https://github.com/popov-lab/bmm/issues/720)).
- [`dmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md)
  and
  [`rmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md)
  gain `K`, `ptarget` and `version` and cover every version of
  [`mixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p.md).
  With `version = "slot"` or `"slot_averaging"` they take the capacity
  `K` and `ptarget`, read each trial’s set size as the number of
  locations in its item set in `mu` (a row of a matrix, or the vector),
  and ignore `p_mem` and `p_nt` with a warning
  ([\#711](https://github.com/popov-lab/bmm/issues/711)).
- mixture2p, mixture3p and imm: the new argument
  `variable_precision = TRUE` lets memory precision vary from trial to
  trial (van den Berg et al., 2012) and adds the parameter `tau`; `tau`
  near 0 is the constant-precision model, and `kappa` then describes the
  average trial (under slot averaging, the average slot). It works with
  every version, also when precision varies strongly between trials.
  Fits take much longer, and `tau` needs a lot of data. `vp_nodes`
  trades accuracy against speed; keep the default of 81 for fitting.
  [`dmixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p_dist.md),
  [`rmixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p_dist.md),
  [`dmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md),
  [`rmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md),
  [`dimm()`](https://venpopov.com/bmm/dev/reference/IMMdist.md) and
  [`rimm()`](https://venpopov.com/bmm/dev/reference/IMMdist.md) gain
  `tau` ([\#398](https://github.com/popov-lab/bmm/issues/398),
  [\#695](https://github.com/popov-lab/bmm/issues/695)).
- mixture2p, mixture3p and imm: the `links` argument is now applied,
  e.g. `imm(..., links = list(c = "softplus"))`. Before, these models
  refused any link change. mixture3p still refuses links on its mixture
  weights `thetat` and `thetant`. The imm background activation `b` now
  appears in the parameter list, fixed to 0 on its log scale, which is
  an activation of 1
  ([\#398](https://github.com/popov-lab/bmm/issues/398)).
- [`dmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md),
  [`rmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md),
  [`dimm()`](https://venpopov.com/bmm/dev/reference/IMMdist.md) and
  [`rimm()`](https://venpopov.com/bmm/dev/reference/IMMdist.md) now take
  item locations per trial: a matrix or data frame `mu` with one row per
  trial (target, non-targets, then `NA` past the trial’s set size), as
  in `rmixture3p(2, mu = rbind(c(0, 2, -1.5), c(1, -2, NA)))`. `dist`
  takes the same shape, or one vector for all rows. A vector `mu` is one
  set for all trials; a trailing `NA` now shortens the set (the `d*()`
  functions gave `NA`, the `r*()` functions stopped), and an empty one
  stops. A matrix `mu` was read as one long item set; rerun those calls
  ([\#444](https://github.com/popov-lab/bmm/issues/444)).
- [`ezdm()`](https://venpopov.com/bmm/dev/reference/ezdm.md) now warns
  about rows whose reaction times barely vary: a standard deviation
  below 5% of the mean RT (up to 8% for rows of many trials). With a
  random effect on `ndt` such a row can keep the sampler at the maximum
  treedepth and the fit from converging. Check these rows for errors in
  the RT summaries; see ‘Nearly constant reaction times’ in
  [`?ezdm`](https://venpopov.com/bmm/dev/reference/ezdm.md)
  ([\#524](https://github.com/popov-lab/bmm/issues/524)).

#### Bug fixes

- [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) stopped with
  “The following priors do not correspond to any model parameter” when a
  parameter’s formula had no intercept and more than one predictor, as
  in `c ~ 0 + cond + session`, and the first predictor was a character
  or logical column, a factor with a level that does not occur in the
  data or with spaces or punctuation in its levels, or a call such as
  `factor(set_size)`. These models now fit, and the parameter’s default
  prior sits on every coefficient of the first predictor, as it does for
  a factor ([\#760](https://github.com/popov-lab/bmm/issues/760)).
- [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) and
  [`default_prior()`](https://venpopov.com/bmm/dev/reference/default_prior.bmmformula.md)
  stop with a message when a formula without an intercept has brms’s
  `Intercept` only inside an interaction and a first predictor that is
  not numeric, such as a factor, as in
  `c ~ 0 + cond + Intercept:session`. Write `Intercept` as a term of its
  own instead: `c ~ 0 + Intercept + cond + Intercept:session`. Before,
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) stopped with
  brms’s “The following priors do not correspond to any model parameter”
  and
  [`default_prior()`](https://venpopov.com/bmm/dev/reference/default_prior.bmmformula.md)
  returned priors for coefficients the model lacks
  ([\#760](https://github.com/popov-lab/bmm/issues/760)).
- In a formula without an intercept whose first term is a call, as in
  `c ~ 0 + I(x^2) + x + cond`, the parameter’s default prior went to a
  later numeric predictor (here `x`). It now sits on the first term, or
  on `Intercept` where brms’s `Intercept` keyword is a term and the
  first predictor is not numeric. Check
  [`default_prior()`](https://venpopov.com/bmm/dev/reference/default_prior.bmmformula.md)
  before refitting such a model
  ([\#760](https://github.com/popov-lab/bmm/issues/760)).
- **mixture3p** and **imm**: a non-target feature or distance missing
  inside a trial’s set size (one of its first `set_size - 1` columns)
  was replaced by 0 or 999 without a message, so those trials were
  fitted with an item that was not shown.
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) and
  predictions with `newdata` now stop and name the columns; fill in the
  values or drop those trials. `NA` past a trial’s set size is padding
  and is fine ([\#721](https://github.com/popov-lab/bmm/issues/721)).
- **mixture3p** and **imm**:
  [`mixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p.md),
  [`imm()`](https://venpopov.com/bmm/dev/reference/imm.md),
  [`IMMfull()`](https://venpopov.com/bmm/dev/reference/imm.md),
  [`IMMbsc()`](https://venpopov.com/bmm/dev/reference/imm.md) and
  [`IMMabc()`](https://venpopov.com/bmm/dev/reference/imm.md) now stop
  at once, naming the argument, when `set_size` is not one column name
  or one whole number of at least 1, or `regex` is not `TRUE` or `FALSE`
  ([\#722](https://github.com/popov-lab/bmm/issues/722)). Before,
  `set_size = 2.5` stopped in
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) with a
  message about the number of `nt_features` columns,
  `set_size = c(2, 3)` with two messages run together, and `regex = NA`,
  `c(TRUE, FALSE)` or `"yes"` were accepted and read as `FALSE`. When
  the number of `nt_features` columns matched, a fractional set size was
  fitted rounded down without a message; refit those.
- [`dmixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p_dist.md)
  now returns one density per value when a parameter is a vector longer
  than `x`, as in `dmixture2p(0.3, kappa = c(1, 5, 20))`
  ([\#584](https://github.com/popov-lab/bmm/issues/584)). It stopped
  with “number of items to replace is not a multiple of replacement
  length”.
- Fits made with bmm versions before 0.4.5 work again with
  [`update()`](https://rdrr.io/r/stats/update.html),
  [`prior_info()`](https://venpopov.com/bmm/dev/reference/prior_info.md),
  [`native_parameters()`](https://venpopov.com/bmm/dev/reference/native_parameters.md)
  and
  [`conditional_effects()`](https://venpopov.com/bmm/dev/reference/conditional_effects.bmmfit.md).
  For
  [`mixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p.md),
  [`mixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p.md)
  and [`imm()`](https://venpopov.com/bmm/dev/reference/imm.md) fits,
  [`update()`](https://rdrr.io/r/stats/update.html) stopped with an
  empty error message and the other functions failed;
  [`imm()`](https://venpopov.com/bmm/dev/reference/imm.md) fits of the
  `bsc` and `abc` versions were read as `full`
  ([\#458](https://github.com/popov-lab/bmm/issues/458)).
- [`dmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md)
  now returns one density per value when a parameter is a vector longer
  than `x`, as in `dmixture3p(0.3, kappa = c(1, 5, 20))`
  ([\#585](https://github.com/popov-lab/bmm/issues/585)). It stopped
  with “number of items to replace is not a multiple of replacement
  length”.
- [`dimm()`](https://venpopov.com/bmm/dev/reference/IMMdist.md) now
  returns one density per value when a parameter is a vector longer than
  `x`, as in `dimm(0.3, c = c(1, 5, 20))`
  ([\#586](https://github.com/popov-lab/bmm/issues/586)). It returned a
  single density, for the first value.
- [`rmixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p_dist.md),
  [`rmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md)
  and [`rimm()`](https://venpopov.com/bmm/dev/reference/IMMdist.md) now
  return `NA` for a draw whose parameters include an `NA` or `NaN`, and
  warn “NAs produced”, as
  [`rnorm()`](https://rdrr.io/r/stats/Normal.html) does;
  [`dmixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p_dist.md),
  [`dmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md)
  and [`dimm()`](https://venpopov.com/bmm/dev/reference/IMMdist.md)
  return `NA` there
  ([\#710](https://github.com/popov-lab/bmm/issues/710)). In bmm 1.4.2
  they stopped with an error beginning “max_f must be finite and
  positive”.
- The `d*()` and `r*()` functions of the sdm, ddm, ezdm, mixture2p,
  mixture3p, imm and signal detection models now follow one recycling
  rule, as [`dnorm()`](https://rdrr.io/r/stats/Normal.html) and
  [`rnorm()`](https://rdrr.io/r/stats/Normal.html) do; see
  [`?bmm_distributions`](https://venpopov.com/bmm/dev/reference/bmm_distributions.md)
  ([\#444](https://github.com/popov-lab/bmm/issues/444)).
  [`dddm()`](https://venpopov.com/bmm/dev/reference/ddm_dist.md),
  [`dsdt_ranking()`](https://venpopov.com/bmm/dev/reference/sdt_ranking_dist.md)
  and
  [`dsdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp_dist.md)
  returned too few values for a parameter longer than the data, as did
  `dezdm(version = "4par")` for a longer `var_rt`:
  `dddm(c(0.5, 0.6), c(1, 1), drift = 1:3, bound = 1, ndt = 0.2)`
  gave 2.
  [`dsdt_rating()`](https://venpopov.com/bmm/dev/reference/sdt_rating_dist.md),
  [`dsdt_dpsdt()`](https://venpopov.com/bmm/dev/reference/sdt_dpsdt_dist.md),
  [`dsdt_metad()`](https://venpopov.com/bmm/dev/reference/sdt_metad_dist.md)
  and
  [`dsdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp_dist.md)
  stopped with “non-conformable arrays” for more `thresholds` rows than
  `counts`.
  [`dcswald()`](https://venpopov.com/bmm/dev/reference/cswald_dist.md)
  still warns for non-multiples.
- [`dsdt_ranking()`](https://venpopov.com/bmm/dev/reference/sdt_ranking_dist.md)
  now stops when a longer `m` gives a row of counts more ranks than its
  set size: `dsdt_ranking(c(30, 40, 20, 10), m = c(4, 2), d = 1)`
  ignored `m = 2` and returned one value. Give one row of counts per set
  size, with 0 beyond `m`
  ([\#444](https://github.com/popov-lab/bmm/issues/444)).
- [`dsdt_ranking()`](https://venpopov.com/bmm/dev/reference/sdt_ranking_dist.md)
  and
  [`rsdt_ranking()`](https://venpopov.com/bmm/dev/reference/sdt_ranking_dist.md)
  now stop when `sdratio` is not 1 with `dist = "gumbel_min"` (the
  default); before, the value was ignored and the result was that of
  equal variance. Use `dist = "normal"` for an unequal-variance ranking
  ([\#697](https://github.com/popov-lab/bmm/issues/697)).
- [`rsdt_yn()`](https://venpopov.com/bmm/dev/reference/sdt_yn_dist.md),
  [`rddm()`](https://venpopov.com/bmm/dev/reference/ddm_dist.md),
  [`dsdt_yn()`](https://venpopov.com/bmm/dev/reference/sdt_yn_dist.md),
  [`dsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md),
  [`dddm()`](https://venpopov.com/bmm/dev/reference/ddm_dist.md) and
  `dezdm(version = "4par")` could return wrong values, taken from
  another observation, when three or more arguments (`n` included) had
  different lengths, two of them not multiples of each other. For
  example,
  `rsdt_yn(7, c(10, 20, 30, 40), c(1, 1, 0), d = 10, criterion = c(5, -5))`
  gave `10 20 0 40 10 0 30` instead of `10 20 0 40 10 20 30`. Most of
  these calls warned; some now stop because a count exceeds its number
  of trials. Rerun simulations and densities computed with such vectors
  ([\#444](https://github.com/popov-lab/bmm/issues/444)).
- [`dsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md) with a
  data frame `x` that holds a matrix column now pairs a vector parameter
  with the cells column by column, as it does for every other data
  frame; it paired them by the matrix’s rows
  ([\#444](https://github.com/popov-lab/bmm/issues/444)).
- [`dddm()`](https://venpopov.com/bmm/dev/reference/ddm_dist.md) now
  accepts `rt` and `response` of different lengths and recycles them
  like its other arguments; it stopped with “Different number of RTs and
  responses” ([\#444](https://github.com/popov-lab/bmm/issues/444)).
- [`dsdt_rating()`](https://venpopov.com/bmm/dev/reference/sdt_rating_dist.md),
  [`dsdt_dpsdt()`](https://venpopov.com/bmm/dev/reference/sdt_dpsdt_dist.md),
  [`dsdt_metad()`](https://venpopov.com/bmm/dev/reference/sdt_metad_dist.md)
  and
  [`dsdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp_dist.md)
  now accept `counts` as a data frame, as
  [`dsdt_ranking()`](https://venpopov.com/bmm/dev/reference/sdt_ranking_dist.md)
  does, and read it like the matrix of its rows; they stopped with
  “invalid ‘dimnames’ given for data frame”
  ([\#444](https://github.com/popov-lab/bmm/issues/444)).
- [`dsdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp_dist.md)
  and
  [`rsdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp_dist.md)
  now warn when an observation’s `kcrit` is finite but another `kcrit`
  value is not: the Know/Guess split is then off for the whole call, as
  before, and that observation uses the R/K model. Give a finite `kcrit`
  for every observation for the R/K/G model, or `kcrit = NULL` for the
  R/K model ([\#444](https://github.com/popov-lab/bmm/issues/444)).
- `dezdm(version = "4par")` now accepts a length-2 vector in `mean_rt`
  or `var_rt` beside a 2-column matrix in the other, and reads the
  vector as one observation for every row of the matrix; it stopped. A
  data frame in `mean_rt` is now read as the matrix of its rows, as one
  in `var_rt` was
  ([\#444](https://github.com/popov-lab/bmm/issues/444)).
- [`rddm()`](https://venpopov.com/bmm/dev/reference/ddm_dist.md),
  [`rezdm()`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md),
  [`rsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md),
  [`rmixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p_dist.md),
  [`rmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md),
  [`rimm()`](https://venpopov.com/bmm/dev/reference/IMMdist.md) and the
  `rsdt_*()` samplers now read a single `n` as
  [`rnorm()`](https://rdrr.io/r/stats/Normal.html) does: a number of at
  least 0, with a fraction truncated. `n = 0` gives an empty vector,
  matrix or data frame with the usual columns; all but
  [`rezdm()`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md)
  stopped on it. An `n` that is `NA`, negative or not a number, such as
  `n = "a"`, stops with one clear message instead of messages such as
  “missing value where TRUE/FALSE needed”. Unlike
  [`rnorm()`](https://rdrr.io/r/stats/Normal.html), a vector `n` still
  stops, except in
  [`rddm()`](https://venpopov.com/bmm/dev/reference/ddm_dist.md)
  ([\#444](https://github.com/popov-lab/bmm/issues/444)).
- The `d*()` functions of the sdm, ddm, ezdm, mixture2p, mixture3p, imm
  and signal detection models now return `numeric(0)` when the data or
  any per-observation argument is empty or `NULL`, such as `counts` with
  zero rows, `d = numeric(0)` or a misspelt data column, as
  [`dnorm()`](https://rdrr.io/r/stats/Normal.html) does for an empty
  one. Most of them returned `NA` or stopped; `dezdm(version = "4par")`
  returned a number for zero rows. An empty `kcrit`, and an empty
  `mean_rt` or `var_rt` vector in `dezdm(version = "4par")`, stop: pass
  `kcrit = NULL`, or matrices with zero rows and 2 columns
  ([\#444](https://github.com/popov-lab/bmm/issues/444)).
- A `stanvars` argument of your own to
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md),
  [`update()`](https://rdrr.io/r/stats/update.html),
  [`stancode()`](https://venpopov.com/bmm/dev/reference/stancode.bmmformula.md),
  [`standata()`](https://venpopov.com/bmm/dev/reference/standata.bmmformula.md)
  or
  [`default_prior()`](https://venpopov.com/bmm/dev/reference/default_prior.bmmformula.md)
  now works alongside the stanvars of the model
  ([\#688](https://github.com/popov-lab/bmm/issues/688)). Before, any
  stanvar of your own, a data one included, could make the Stan program
  fail to compile, as with
  `A returning function was expected but an undeclared identifier "sdm_simple_lpdf" was supplied`
  on an [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md) fit. A
  stanvar that repeats one of the model’s now stops with a message: pass
  only your own, not `fit$stanvars`, and rename any that share a name.
- [`update()`](https://rdrr.io/r/stats/update.html) now keeps the
  `stanvars` you gave
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md), and so do
  [`brms::kfold()`](https://mc-stan.org/loo/reference/kfold-generic.html)
  and
  [`brms::reloo()`](https://paulbuerkner.com/brms/reference/reloo.brmsfit.html),
  which refit through it
  ([\#693](https://github.com/popov-lab/bmm/issues/693)). Before, they
  were left out of the refitted model unless you passed them again in
  each call. A data stanvar keeps its value when you update with
  `newdata`. `stanvars` given to
  [`update()`](https://rdrr.io/r/stats/update.html) replace yours. For a
  fit saved with an earlier version, pass them once with
  `update(fit, stanvars = )`.
- A parameter whose formula has no population-level coefficients (no
  intercept and no predictor), such as `kappa ~ 0 + offset(lkappa)` or
  `thetat ~ 0`, no longer stops
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) and
  [`stancode()`](https://venpopov.com/bmm/dev/reference/stancode.bmmformula.md)
  with “The following priors do not correspond to any model parameter”
  ([\#689](https://github.com/popov-lab/bmm/issues/689)). An offset can
  now fix a parameter per observation, and
  [`update()`](https://rdrr.io/r/stats/update.html) with `newdata`
  holding new offset values reuses the compiled model.
- A model with a bound on its regression coefficients, such as
  `prior(normal(0, 1), class = b, dpar = kappa, lb = 0)` for a monotonic
  effect, now starts sampling
  ([\#694](https://github.com/popov-lab/bmm/issues/694)). Before, chains
  stopped with “Rejecting initial value” and “Lower bounded variable …
  must be greater than or equal to 0”, and passing your own `init` was
  the only way around it. Bounds on an intercept or on a group-level
  standard deviation (`class = sd`) are respected too.
- [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) with a
  shortened name for the rstan backend, such as `backend = "rs"`,
  returned a fit without posterior draws, after the message “‘control’
  list contains unknown members of names: step_size”. It now samples as
  with `backend = "rstan"`
  ([\#777](https://github.com/popov-lab/bmm/issues/777)).
- A prior with `class = "Intercept"` on a parameter named by `nlpar`,
  such as
  `set_prior("normal(2, 0.5)", nlpar = "c", class = "Intercept")` on an
  [`m3()`](https://venpopov.com/bmm/dev/reference/m3.md) fit, now
  applies to that parameter’s intercept. It stopped with “The following
  priors do not correspond to any model parameter”.
- [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html),
  [`posterior_epred()`](https://mc-stan.org/rstantools/reference/posterior_epred.html)
  and the other prediction methods now take `newdata` with one stimulus,
  such as the signal rows alone, for
  [`sdt_yn()`](https://venpopov.com/bmm/dev/reference/sdt_yn.md),
  [`sdt_rating()`](https://venpopov.com/bmm/dev/reference/sdt_rating.md)
  and [`sdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp.md)
  fits. They stopped with “Stimulus variable ‘stimulus’ is 1 in every
  row”. Fitting a model still needs both stimuli.
- [`dsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md), and so
  [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html)
  and [`loo()`](https://mc-stan.org/loo/reference/loo.html) on
  [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md) fits, stopped
  with “non-finite function value” for large `c` and `kappa`
  (`dsdm(0, 0, 150, 200)`). It now returns the density there
  ([\#558](https://github.com/popov-lab/bmm/issues/558)).
- [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md) fits,
  [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html)
  and [`loo()`](https://mc-stan.org/loo/reference/loo.html) lost
  precision in the likelihood where `c` is very large and `kappa` small,
  a region where a larger `c` with a smaller `kappa` fits the data about
  as well. Chains that wandered there could get stuck. The likelihood is
  now accurate there too. Refit
  [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md) models whose
  chains got stuck at very large `c`
  ([\#751](https://github.com/popov-lab/bmm/issues/751)).
- [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
  and [`predict()`](https://rdrr.io/r/stats/predict.html) of
  [`mixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p.md)
  and [`imm()`](https://venpopov.com/bmm/dev/reference/imm.md) fits no
  longer warn “no non-missing arguments to max; returning -Inf” when the
  response column of `newdata` is `NA` in every row, as for trials that
  have not been answered yet. The predictions themselves were right and
  do not change.
- [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html),
  [`posterior_epred()`](https://mc-stan.org/rstantools/reference/posterior_epred.html),
  [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html),
  [`loo()`](https://mc-stan.org/loo/reference/loo.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md)
  now work on
  [`sdt_ranking()`](https://venpopov.com/bmm/dev/reference/sdt_ranking.md),
  [`sdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp.md),
  [`sdt_rating()`](https://venpopov.com/bmm/dev/reference/sdt_rating.md)
  (count data) and `m3(choice_rule = "gaussian")` fits when bmm is
  loaded but not attached, as after
  [`bmm::bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) without
  [`library(bmm)`](https://github.com/popov-lab/bmm). They stopped with
  `could not find function "sdt_ranking_logmu"` (or `sdt_cdp_logmu`,
  `sdt_rating_logmu`, `m3_gauss_logp`). Fits of these models saved with
  an earlier version now predict without
  [`library(bmm)`](https://github.com/popov-lab/bmm) too
  ([\#733](https://github.com/popov-lab/bmm/issues/733)).
- A model parameter with a non-linear formula, such as
  `kappa ~ a - b * log(ss)`, made
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) and
  [`stancode()`](https://venpopov.com/bmm/dev/reference/stancode.bmmformula.md)
  warn that flat priors would be used, even when the `prior` you passed
  covered every non-linear parameter. They now warn only when some
  coefficients of these parameters have no prior, and name the
  parameters.
  [`default_prior()`](https://venpopov.com/bmm/dev/reference/default_prior.bmmformula.md),
  which takes no priors, still warns for such a formula and now names
  the parameters too
  ([\#761](https://github.com/popov-lab/bmm/issues/761)).
- `ezdm` now stops with an error naming the column when `n_trials` holds
  non-integer values. It used to warn that the counts “should be whole
  numbers” and continue, after which brms stopped with a message that
  names no column: “Number of trials must be non-negative integers”, or
  “‘vint’ requires whole numbers as input” with `version = "4par"`
  ([\#524](https://github.com/popov-lab/bmm/issues/524)).
- [`ezdm()`](https://venpopov.com/bmm/dev/reference/ezdm.md) stopped
  with “Variance of RT must be positive” without saying where. The error
  now names the rows and columns. With `version = "4par"` it also says
  how to keep such a row: set that boundary’s mean and variance of RT to
  `NA`, and it enters the model through the response counts only.

#### Deprecated functions and arguments

- mixture2p, mixture3p and imm: the location parameter `mu1` is now
  called `mu`. Formulas and `links` that name `mu1` still work, with a
  warning, until bmm 1.6.0 at the earliest; rename it to `mu`. The draws
  of the location lose the name as well: `b_mu1_Intercept` is now
  `b_Intercept` ([\#434](https://github.com/popov-lab/bmm/issues/434)).
- mixture2p, mixture3p and imm: their parameters are now distributional,
  so priors take `dpar =` instead of `nlpar =`, and an intercept prior
  takes `class = "Intercept"`,
  e.g. `set_prior("normal(2, 1)", class = "Intercept", dpar = "kappa")`.
  Priors written for bmm 1.4 still work until bmm 1.6.0 at the earliest,
  and the warning prints the new code. Under an intercept and
  predictors, an intercept prior now applies at the mean of the
  predictors. See “Priors from bmm 1.4” in
  [`?mixture2p`](https://venpopov.com/bmm/dev/reference/mixture2p.md)
  ([\#434](https://github.com/popov-lab/bmm/issues/434)).
- `emmeans()` on mixture2p, mixture3p and imm fits: `nlpar = "kappa"`
  and `dpar = "mu1"` still work, with a warning, until bmm 1.6.0 at the
  earliest; write `dpar = "kappa"` and `dpar = "mu"`. Calls that go
  straight to brms, such as `posterior_linpred(fit, nlpar = "kappa")`,
  are not translated and need `dpar =`
  ([\#434](https://github.com/popov-lab/bmm/issues/434)).
- `rddm(n, ...)` now returns `n` draws with the parameters recycled to
  `n`, as [`rnorm()`](https://rdrr.io/r/stats/Normal.html) does; before,
  with parameter vectors `n` had to be 1 or the length of the longest
  one. Until bmm 1.6.0 at the earliest, `rddm(1, <vectors>)` still gives
  one draw per element and an `n` of length above 1 still gives
  `length(n)` draws, each with a warning: pass the number of draws
  ([\#444](https://github.com/popov-lab/bmm/issues/444)).
- [`rejection_sampling()`](https://venpopov.com/bmm/dev/reference/rejection_sampling.md)
  is deprecated and will be removed in bmm 1.6.0 at the earliest. It was
  the sampler behind
  [`rsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md), which
  no longer needs it; it still works, with a warning
  ([\#444](https://github.com/popov-lab/bmm/issues/444)).
- [`dmixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p_dist.md),
  [`dmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md)
  and [`dimm()`](https://venpopov.com/bmm/dev/reference/IMMdist.md):
  passing `log` by position is deprecated, because `tau` now takes that
  position. Until bmm 1.6.0 a logical value there is still read as
  `log`, with a warning; write `log = TRUE` instead
  ([\#398](https://github.com/popov-lab/bmm/issues/398)).
- `pmixture2p()`, `qmixture2p()`, `pmixture3p()`, `qmixture3p()`,
  `pimm()` and `qimm()` are removed. They were never implemented and
  always stopped with an error
  ([\#556](https://github.com/popov-lab/bmm/issues/556)).
- `parametrization` of
  [`dsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md),
  [`psdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md),
  [`qsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md) and
  [`rsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md) is
  deprecated and will be removed in bmm 1.6.0 at the earliest. Replace
  `parametrization = "sqrtexp"` with `scaling = "density"`, or drop it,
  as it is the default. For `parametrization = "bessel"`, convert `c`
  with `c_bessel2sqrtexp(c, kappa)`
  ([\#558](https://github.com/popov-lab/bmm/issues/558)).
- The forms deprecated in bmm 0.5.0
  ([`fit_model()`](https://venpopov.com/bmm/dev/reference/bmm.md),
  [`IMMfull()`](https://venpopov.com/bmm/dev/reference/imm.md),
  [`IMMabc()`](https://venpopov.com/bmm/dev/reference/imm.md),
  [`IMMbsc()`](https://venpopov.com/bmm/dev/reference/imm.md),
  [`sdmSimple()`](https://venpopov.com/bmm/dev/reference/sdm.md), the
  `setsize` argument of
  [`mixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p.md)
  and [`imm()`](https://venpopov.com/bmm/dev/reference/imm.md), and the
  `parallel` argument of
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md)) will be
  removed in bmm 1.6.0. They keep working in every 1.5.x release; their
  warning now names that release, and a call that uses two of them gets
  one warning. Use
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md),
  [`imm()`](https://venpopov.com/bmm/dev/reference/imm.md),
  `imm(version = "abc")`, `imm(version = "bsc")`,
  [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md), `set_size`
  and `cores` instead.

#### Changes to default priors

- bmm now states its policy on default priors: a default prior changes
  only in a minor release (1.5.0, 1.6.0) and is listed under this
  heading; no default changes in a patch release (1.5.x).
- In a formula without an intercept that consists of two or more
  interaction terms, as in `ndt ~ 0 + group:domain + group:domain:cue`,
  every coefficient got the parameter’s `main` default prior, also the
  `...:cue` differences between cells. Now the first term takes `main`
  and the later terms take `effects`, as in `0 + group + group:cue`.
  Fits of such formulas change under the default priors, also when an
  earlier fit goes through
  [`update()`](https://rdrr.io/r/stats/update.html): check
  [`default_prior()`](https://venpopov.com/bmm/dev/reference/default_prior.bmmformula.md),
  and pass
  `brms::set_prior("normal(-1.5, 0.5)", class = "b", dpar = "ndt")` (the
  `main` prior of
  [`ezdm()`](https://venpopov.com/bmm/dev/reference/ezdm.md)’s `ndt`) as
  `prior` to keep the earlier one
  ([\#772](https://github.com/popov-lab/bmm/issues/772)).
- [`ezdm()`](https://venpopov.com/bmm/dev/reference/ezdm.md) now uses
  normal(0, 2) as the default prior on `drift` and normal(0.25, 0.4) on
  `bound` (log scale), instead of cauchy(0, 1) and normal(0, 0.5)
  ([\#759](https://github.com/popov-lab/bmm/issues/759)). This applies
  to the intercept, or to condition levels in a formula without one
  (`drift ~ 0 + condition`). The old priors gave about one simulated
  participant in five a mean decision time under 50 ms, which published
  diffusion model fits reach only at their extremes. With few trials per
  participant, estimates can differ from earlier versions.
  [`update()`](https://rdrr.io/r/stats/update.html) keeps a fit’s `main`
  priors. To keep the old defaults, pass them with `prior =`.

#### Companion packages

- [`model_spec()`](https://venpopov.com/bmm/dev/reference/model_spec.md)
  is the model contract for packages that build on bmm, at contract
  version 0.9 (`"1.0"` in bmm 1.6.0). bmmtools and bmm-explorer read it
  from this release on. A later change to a field it returns is
  announced under this heading
  ([\#633](https://github.com/popov-lab/bmm/issues/633)).
- `model_spec()$functions` of
  [`mixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p.md)
  names
  [`dmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md)
  and
  [`rmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md),
  which take the parameters of every version, `K` and `ptarget`
  included; select the version with their `version` argument
  ([\#711](https://github.com/popov-lab/bmm/issues/711)).
- [`model_spec()`](https://venpopov.com/bmm/dev/reference/model_spec.md)
  gains `model`, the constructor’s name as
  [`bmm_models()`](https://venpopov.com/bmm/dev/reference/bmm_models.md)
  lists it, `trial_level`, `TRUE` when a data row is one trial and `NA`
  where bmm cannot know, and the column `regex` of `data_columns`,
  `TRUE` for an argument that holds a pattern for column names. For
  `m3(version = "custom")` it lists the parameters named in `links`. A
  prior names a parameter with `dpar =` in every model
  (`class = "Intercept"` for an intercept), part of the contract now;
  for a member of an
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) simplex group
  it names the `<member>raw` parameter, and the last member has none
  ([\#756](https://github.com/popov-lab/bmm/issues/756)).
- [`model_spec()`](https://venpopov.com/bmm/dev/reference/model_spec.md)
  of [`ezdm()`](https://venpopov.com/bmm/dev/reference/ezdm.md) returns
  new default priors, in both versions: `main` of `drift` is normal(0,2)
  (before: cauchy(0,1)) and `main` of `bound` is normal(0.25,0.4)
  (before: normal(0,0.5))
  ([\#759](https://github.com/popov-lab/bmm/issues/759)).

#### Other changes

- **mixture3p** and **imm** with constant precision (the default) take
  less time than with the brms mixture families of bmm 1.4: on
  `oberauer_lin_2017` without set size 1, each sampling step is 1.26
  times as fast. **mixture2p** takes more time: each sampling step takes
  1.84 times as long. Values of the likelihood are unchanged
  ([\#434](https://github.com/popov-lab/bmm/issues/434)).
- mixture2p, mixture3p and imm fits saved with bmm 1.4 or earlier still
  work with [`summary()`](https://rdrr.io/r/base/summary.html) and the
  other extractors. To sample one again, use
  [`update()`](https://rdrr.io/r/stats/update.html): it translates the
  priors and says so in a message. The constant priors that bmm 1.4 set
  on the set-size-1 level of mixture3p and imm are dropped, so bmm no
  longer fixes that level
  ([\#434](https://github.com/popov-lab/bmm/issues/434)).
- **mixture3p** no longer fixes the non-target weight `thetant` to zero
  at set size 1 when a formula estimates one value per set size, and the
  capacity versions leave `ptarget` free there too. With one item there
  is nothing to swap to, so that value is not informed by the data and
  only reflects its prior.
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) now warns and
  names every coefficient the other trials leave undetermined, including
  those of a formula with an intercept or a predictor that varies only
  at set size 1. Read the set-size-1 coefficient as prior-only
  ([\#398](https://github.com/popov-lab/bmm/issues/398)).
- **imm** no longer fixes the set-size-1 levels of `a` and `s` when a
  formula estimates one value per set size. With one item there is no
  non-target, so set size 1 says nothing about `s`, and about `a` only
  through its sum with `c`;
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) now warns and
  names the coefficients that depend on their priors. Give set size 1 a
  level of its own in a factor, so that only its coefficients depend on
  their priors, or let `c` take one value across set sizes
  ([\#398](https://github.com/popov-lab/bmm/issues/398)).
- **mixture3p** and **imm** now accept an intercept together with
  `set_size` as a predictor, e.g. `kappa ~ 1 + set_size`; they used to
  require `0 + set_size`
  ([\#398](https://github.com/popov-lab/bmm/issues/398)).
- [`rmixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p_dist.md),
  [`rmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md)
  and [`rimm()`](https://venpopov.com/bmm/dev/reference/IMMdist.md) now
  use the exact sampler that
  [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
  uses, so the same seed gives different draws than in bmm 1.4.2 and
  earlier.
  [`rmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md)
  spread the draws too widely at high precision. Rerun simulations that
  rely on particular draws
  ([\#398](https://github.com/popov-lab/bmm/issues/398)).
- For developers:
  [`check_data()`](https://venpopov.com/bmm/dev/reference/check_data.md)
  no longer adds the `LureIdx*` and `inv_ss` columns for **mixture3p**
  and **imm**, whose likelihoods read the set size directly
  ([\#398](https://github.com/popov-lab/bmm/issues/398)).
- [`bmm_models()`](https://venpopov.com/bmm/dev/reference/bmm_models.md)
  and the help pages now show each model by its name only, such as
  “Two-Parameter Mixture Model”, without the citation, which stays in
  the `Citation` field of the help page. A model that fits several
  tasks, such as
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md), is listed
  under each of them
  ([\#554](https://github.com/popov-lab/bmm/issues/554)).
- [`ezdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezdm_summary_stats.md)
  with `method = "mixture"` (the default) now counts a reaction time
  outside numeric `contaminant_bound` as a contaminant: it is left out
  of `n_upper` and `n_trials` and included in `contaminant_prop`.
  Before, it was left out of `mean_rt` and `var_rt` but still counted;
  if the mixture model could not be fitted, it stayed in those too, and
  is now left out. A cell, or with `version = "4par"` a boundary, with
  fewer than `min_trials` reaction times inside the bounds now gets `NA`
  for the mean and variance. Recompute the summaries and refit if your
  bounds did not cover your data.
- bmm no longer imports the fs package; `bmm(file = )` still creates a
  missing directory for the file. A `file` of `NA` or `character(0)` now
  stops with “‘file’ must be a single string.”
  ([\#699](https://github.com/popov-lab/bmm/issues/699)).

#### Documentation

- The article “From brms to bmm” now describes
  [`mixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p.md)
  as a bmm family: it has the same likelihood and the same priors as the
  brms mixture it is compared with, but its own Stan code, so the two
  fits agree up to sampling noise. It also explains that under
  `1 + setsize` the default intercept prior applies at the mean of the
  predictors, not to the reference cell
  ([\#681](https://github.com/popov-lab/bmm/issues/681)).
- bmm now follows a written lifecycle policy. A deprecated function or
  argument keeps working, with a warning that names its replacement and
  the earliest release that may remove it, for at least one minor
  release: something deprecated in 1.5.0 works in every 1.5.x release
  and is removed in 1.6.0 at the earliest. Every deprecation and removal
  is listed under “Deprecated functions and arguments” in this file, and
  breaking changes are announced in a GitHub issue before the release
  that contains them. See the contributing guide
  ([\#441](https://github.com/popov-lab/bmm/issues/441)).
- For developers: the header of the file
  [`use_model_template()`](https://venpopov.com/bmm/dev/reference/use_model_template.md)
  writes named an outdated place for a new model’s test cases. It now
  points to `model_cases_<name>()` in
  `tests/testthat/helper-model-<name>.R`, which needs a `stored_frame`,
  `sd_default`, `init` and `links` case, and it lists
  `tests/testthat/test-model_<name>.R` for the model’s own tests
  ([\#580](https://github.com/popov-lab/bmm/issues/580)).
- New article “Coming from TreeBUGS or MPTinR”: it fits the `arnold2013`
  source-monitoring data of TreeBUGS in TreeBUGS, MPTinR and bmm, shows
  the three sets of estimates side by side and where the priors make
  them differ, and maps the functions of both packages onto bmm. The
  mapping table moved there from the MPT article.

## bmm 1.4.2

CRAN release: 2026-11-06

#### New features

- [`qsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md), the
  quantile function of the SDM distribution, now works; it stopped with
  “‘qsdm’ is not implemented yet”. It takes `lower.tail`, `log.p` and
  `lower.bound` as
  [`psdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md) does and
  returns values between `lower.bound` and `lower.bound + 2 * pi`
  ([\#556](https://github.com/popov-lab/bmm/issues/556)).

#### Bug fixes

- [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md) fits with two
  or more predictors could evaluate some design cells with the
  parameters of another cell, when the two cells read alike once their
  values are joined with a dot: `1` and `5.2` against `1.5` and `2`, or
  factor levels `"a.b"` and `"c"` against `"a"` and `"b.c"`. Estimates
  for these cells were wrong, with no warning, most of all when the data
  were sorted by the predictors.
  [`ppp()`](https://venpopov.com/bmm/dev/reference/ppp.md) pooled such
  cells into one. Refit affected
  [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md) models and
  rerun [`ppp()`](https://venpopov.com/bmm/dev/reference/ppp.md)
  ([\#657](https://github.com/popov-lab/bmm/issues/657)).
- [`bmm_data_check()`](https://venpopov.com/bmm/dev/reference/bmm_data_check.md)
  now counts trials, not rows, per design cell, and flags cells with
  fewer than `min_trials` (default 10) trials in total. Aggregated
  [`sdt_yn()`](https://venpopov.com/bmm/dev/reference/sdt_yn.md),
  [`sdt_mafc()`](https://venpopov.com/bmm/dev/reference/sdt_mafc.md),
  [`sdt_rating()`](https://venpopov.com/bmm/dev/reference/sdt_rating.md),
  [`sdt_ranking()`](https://venpopov.com/bmm/dev/reference/sdt_ranking.md)
  and [`sdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp.md)
  data were flagged as sparse when each row held many trials;
  [`m3()`](https://venpopov.com/bmm/dev/reference/m3.md),
  [`ezdm()`](https://venpopov.com/bmm/dev/reference/ezdm.md) and
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) data were
  never checked and may now show notes about sparse cells. For
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) a cell counts
  the trials of all its trees unless a formula uses the tree column, so
  check trees of very different sizes yourself
  ([\#647](https://github.com/popov-lab/bmm/issues/647)).
- [`psdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md) returned
  0 instead of 1 at the upper end of the circle (`psdm(pi, 0, 3, 5)`).
  With a `lower.bound` other than `-pi`, such as `mu - pi`, it also
  returned negative or wrong values for many `q`
  (`psdm(-2, lower.bound = 0)` gave -0.42). It now returns 1 at
  `lower.bound + 2 * pi` and counts probability from `lower.bound`
  around the circle
  ([\#556](https://github.com/popov-lab/bmm/issues/556)).
- [`psdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md) could be
  wrong with the default `lower.bound` as well. Narrow distributions,
  with large `c` and `kappa`, were hit hardest:
  `psdm(0.6, mu = 0, c = 20, kappa = 100)` gave 0.000009 instead of 1.
  With ordinary values (`c` up to 10, `kappa` up to 30) it could be off
  by up to 1 at some `q`, though rarely by more than 0.001. Recompute
  any values you got from
  [`psdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md)
  ([\#556](https://github.com/popov-lab/bmm/issues/556)).
- A fit updated without recompiling the Stan model (`rstan`, or
  `cmdstanr` while its compiled model file exists) now stores the
  initial values and sampler settings it ran with. It kept those of the
  fit you started from: after `update(newdata = )` the initial values
  described the old data, and a chained
  [`update()`](https://rdrr.io/r/stats/update.html) sampled with the
  `adapt_delta` and step size from before the previous
  [`update()`](https://rdrr.io/r/stats/update.html). A fit saved before
  the oversized-file fix
  ([\#518](https://github.com/popov-lab/bmm/issues/518)) now shrinks
  through such an [`update()`](https://rdrr.io/r/stats/update.html)
  ([\#520](https://github.com/popov-lab/bmm/issues/520)).
- [`cswald()`](https://venpopov.com/bmm/dev/reference/cswald.md) fits
  with very fast responses no longer fail to start (cmdstanr: “Unable to
  retrieve the metadata”; rstan: “sampling not done”). The initial value
  of `ndt` now stays below your fastest response time
  ([\#548](https://github.com/popov-lab/bmm/issues/548)).
- A prior you set on a coefficient the model constrains, such as the
  intercept of a parameter fixed in an
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) formula
  (`bmf(g = 0.5)`), was replaced by the constraint without notice. The
  fit still uses the constraint, but bmm now prints a message naming
  each such coefficient, your prior and the constant used instead.
  `update(fit, prior = )` now behaves the same; before, a prior given
  there replaced the constraint, so the refit sampled a coefficient the
  model fixes. Your prior on that coefficient has no effect, so you can
  remove it from `prior`
  ([\#549](https://github.com/popov-lab/bmm/issues/549)).
- A prior set on the intercept of a fixed parameter, one fixed in the
  formula (`bmf(kappa = 3)`) or by the model (such as `mu` in
  [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md)), freed that
  parameter without notice: the fit sampled it under your prior instead
  of keeping the constant. The parameter now keeps its constant and bmm
  prints a message naming your prior;
  [`update()`](https://rdrr.io/r/stats/update.html) of a fit made before
  this fix restores the constant too. To estimate the parameter, give it
  a formula (`kappa ~ 1`); otherwise remove that prior from `prior`
  ([\#549](https://github.com/popov-lab/bmm/issues/549)).
- After [`update()`](https://rdrr.io/r/stats/update.html) with a new
  formula, a parameter that gains or loses its intercept, such as
  `kappa ~ 0 + cond` updated to `kappa ~ 1 + cond`, now gets the priors
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) gives that
  formula. It kept bmm’s default priors for the old formula, so the
  effect of `cond` got the prior meant for its levels. Your own priors
  from [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) and from
  earlier [`update()`](https://rdrr.io/r/stats/update.html) calls are
  kept. Fits saved with earlier versions keep the previous behaviour;
  refit them with
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) for the new
  one ([\#538](https://github.com/popov-lab/bmm/issues/538)).
- `update(formula. = )` with a formula that uses a column the fit did
  not keep now stops with a message that names the column and says to
  pass your data as `newdata`. It failed with brms’s “can neither be
  found in ‘data’ nor in ‘data2’”, which does not say so
  ([\#552](https://github.com/popov-lab/bmm/issues/552)).
- A custom [`m3()`](https://venpopov.com/bmm/dev/reference/m3.md) fit
  can now be updated to a formula with other activation parameters, for
  example `dist ~ b + e` after `dist ~ b + d`, also when `d` was fixed
  to a constant. It stopped with “The parameter ‘d’ is not a valid
  distributional or non-linear parameter”
  ([\#552](https://github.com/popov-lab/bmm/issues/552)).
- [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html),
  [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`loo()`](https://mc-stan.org/loo/reference/loo.html) now take
  `newdata` in the layout you gave to
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) for every
  model. Before, models such as
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md),
  [`m3()`](https://venpopov.com/bmm/dev/reference/m3.md), the SDT
  models,
  [`mixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p.md)
  and [`imm()`](https://venpopov.com/bmm/dev/reference/imm.md) stopped
  with “Missing variables” or “can neither be found in ‘data’ nor in
  ‘data2’”. For these models, `newdata` needs the columns
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) needs,
  including the response for
  [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
  ([\#552](https://github.com/popov-lab/bmm/issues/552)).
- Clearer errors from
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) and its
  helpers ([\#559](https://github.com/popov-lab/bmm/issues/559)). A
  malformed `links` list, a link on a simplex parameter, and a
  misspelled link name in a model with `restrictions` (which could
  silently set another parameter’s link) now say what is wrong.
  [`mpt_tree()`](https://venpopov.com/bmm/dev/reference/mpt_tree.md)
  refuses a formula inside a branch.
  [`mpt_data_reshape()`](https://venpopov.com/bmm/dev/reference/mpt_data_reshape.md)
  and [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) report
  counts above 2,147,483,647, and an `id` that is a count column,
  instead of producing `NA`.
  [`ppp()`](https://venpopov.com/bmm/dev/reference/ppp.md) checks `by`
  before computing anything.
  [`native_parameters()`](https://venpopov.com/bmm/dev/reference/native_parameters.md)
  no longer returns the stick-breaking components (`gAraw`) of a simplex
  group unless `pars` names them.
- [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) and
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) now refuse a
  tree whose branches leave (0, 1\] between the old test points, such as
  `7 * u * (1 - u)^2` or a product of three members of a four-member
  simplex group, and a message names any branch whose range they can
  only search. When your covariate values leave the model unidentified,
  for example with one value per tree,
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) and
  [`bmm_data_check()`](https://venpopov.com/bmm/dev/reference/bmm_data_check.md)
  now warn and name the covariate; give such trees rows with different
  covariate values
  ([\#560](https://github.com/popov-lab/bmm/issues/560)).
- `pp_check(group = )` on a multinomial fit and
  [`conditional_effects()`](https://venpopov.com/bmm/dev/reference/conditional_effects.bmmfit.md)
  no longer ignore your predictors whose names start with `Idx_`, `n_`,
  `LureIdx` or `Item<number>_`, or are named `inv_ss` or `expS`.
  [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md)
  warned that the column was not a predictor and pooled the plot;
  [`conditional_effects()`](https://venpopov.com/bmm/dev/reference/conditional_effects.bmmfit.md)
  dropped the panel, and those of its interactions, without a message.
  bmm now hides only the columns it creates itself
  ([\#550](https://github.com/popov-lab/bmm/issues/550)).
- [`fit_info()`](https://venpopov.com/bmm/dev/reference/fit_info.md)
  reports every chain of a fit combined with
  [`brms::combine_models()`](https://paulbuerkner.com/brms/reference/combine_models.html).
  It listed the first fit’s chains only: for
  `combine_models(fit, update(fit, seed = 2))`, `fit_info("time")` had
  one row for two chains. It also works for `rstan` fits now, where it
  returned `NULL`, and `what = "step_size"` returns the adapted step
  size per chain. `fit_info("time_mean")` no longer returns a mean
  `chain_id` ([\#555](https://github.com/popov-lab/bmm/issues/555)).
- [`rezdm()`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md) now
  accepts a vector `n_trials`, one value per draw, as
  [`dezdm()`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md) does.
  It stopped with “the condition has length \> 1”
  ([\#564](https://github.com/popov-lab/bmm/issues/564)).
- [`ddm()`](https://venpopov.com/bmm/dev/reference/ddm.md) and
  [`cswald()`](https://venpopov.com/bmm/dev/reference/cswald.md) now
  check response times and responses alike
  ([\#557](https://github.com/popov-lab/bmm/issues/557)). A factor or
  date-time response time now stops with a message asking for a number.
  Before, a factor stopped
  [`cswald()`](https://venpopov.com/bmm/dev/reference/cswald.md) with
  “missing value where TRUE/FALSE needed”; a date-time, and a factor in
  [`ddm()`](https://venpopov.com/bmm/dev/reference/ddm.md), failed later
  in brms. A response time of 0 now stops too. In
  [`ddm()`](https://venpopov.com/bmm/dev/reference/ddm.md),
  `cswald(version = "crisk")` and for correct responses in
  [`cswald()`](https://venpopov.com/bmm/dev/reference/cswald.md), such a
  fit failed as sampling started; an error response at 0 in
  [`cswald()`](https://venpopov.com/bmm/dev/reference/cswald.md) was
  ignored. Remove these rows.
  [`ddm()`](https://venpopov.com/bmm/dev/reference/ddm.md) accepts a
  factor response labelled “upper” and “lower”.
- [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md) fits
  overestimated the likelihood when `c` and `kappa` were both large,
  without a warning, and pulled the estimates there toward larger `c`
  and `kappa`. On simulated data the estimates drifted far above the
  true values. The likelihood is now accurate across the parameter
  range, and fits take about as long as before. Refit
  [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md) models whose
  estimates reach large `c` and `kappa`. Fits such as the one in the SDM
  article change no more than sampling noise
  ([\#615](https://github.com/popov-lab/bmm/issues/615)).
- Fits with a random slope on a predictor such as a trial number, an
  identity link with random effects, or
  [`mo()`](https://paulbuerkner.com/brms/reference/mo.html) or
  [`s()`](https://paulbuerkner.com/brms/reference/s.html) terms no
  longer stop with “Rejecting initial value” when your data bound a
  parameter, such as `ndt`, which must stay below your fastest response
  time. [`ddm()`](https://venpopov.com/bmm/dev/reference/ddm.md) now
  starts `ndt` below your fastest response time, as
  [`cswald()`](https://venpopov.com/bmm/dev/reference/cswald.md) does
  ([\#621](https://github.com/popov-lab/bmm/issues/621)).

#### Other changes

- [`cswald()`](https://venpopov.com/bmm/dev/reference/cswald.md) now
  warns when the prior for `ndt` puts most of its mass at or above your
  fastest response time, which `ndt` must stay below. Such a fit can
  fail to start. The warning suggests a prior with a lower location;
  filtering out anticipations helps too
  ([\#548](https://github.com/popov-lab/bmm/issues/548)).
- Model constructors such as
  [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md) and
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) now warn
  about an argument they do not use, such as `mpt(trees, foo = 1)` or a
  misspelt `lnks =`, which they ignored without a message. They also
  warn about an extra argument given by position; give it by name. The
  warning names the argument and, for a misspelling, the one you
  probably meant. In bmm 1.6.0 this becomes an error; remove such
  arguments from your calls
  ([\#552](https://github.com/popov-lab/bmm/issues/552)).
- [`cswald()`](https://venpopov.com/bmm/dev/reference/cswald.md) now
  drops rows with a missing response time or response and warns, as
  [`ddm()`](https://venpopov.com/bmm/dev/reference/ddm.md) does. It
  stopped and asked you to remove them
  ([\#557](https://github.com/popov-lab/bmm/issues/557)).
- In bmm 1.6.0 the default of `log` in
  [`dm3()`](https://venpopov.com/bmm/dev/reference/m3dist.md),
  [`dmpt()`](https://venpopov.com/bmm/dev/reference/mptdist.md),
  [`dddm()`](https://venpopov.com/bmm/dev/reference/ddm_dist.md),
  [`dcswald()`](https://venpopov.com/bmm/dev/reference/cswald_dist.md)
  and [`dezdm()`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md)
  changes from `TRUE` to `FALSE`, as in base R and the other density
  functions of bmm. A call without `log` then returns the density, not
  the log density. Nothing changes in 1.4.2 or 1.5.0. Pass `log = TRUE`
  to keep the log density
  ([\#553](https://github.com/popov-lab/bmm/issues/553)).
- bmm works with CmdStanR 1.0. With CmdStanR 1.0 and brms 2.23.0 or
  older, [`update()`](https://rdrr.io/r/stats/update.html) can fail on a
  fit saved with an older CmdStanR, with
  `argument "show_progress_bar" is missing`. Install brms from GitHub
  with `remotes::install_github("paul-buerkner/brms")` until a newer
  brms is on CRAN, or call `update(fit, recompile = TRUE)`.
  [`bmm_setup()`](https://venpopov.com/bmm/dev/reference/bmm_setup.md)
  now warns about this combination.

#### Documentation

- `citation("bmm")` and
  [`?bmm`](https://venpopov.com/bmm/dev/reference/bmm.md) now cite the
  bmm tutorial as published in Behavior Research Methods, with its
  volume, issue and article number;
  [`?bmm`](https://venpopov.com/bmm/dev/reference/bmm.md) cited the 2023
  preprint ([\#432](https://github.com/popov-lab/bmm/issues/432)).

## bmm 1.4.1

CRAN release: 2026-10-16

This is the 1.4.0 release resubmitted: 1.4.0 was sent to CRAN on
2026-10-15 and returned by the incoming checks because its check took
too long on Windows. 1.4.1 runs fewer tests on CRAN and is otherwise the
same package.

#### New models

- Add **Yes/No Signal Detection Theory** (`sdt_yn`) for detection and
  old/new recognition tasks with aggregated response counts. It
  estimates sensitivity (`d`), the decision criterion and optionally the
  unequal-variance ratio (`sdratio`). The criterion is estimated as
  `criterion`, measured from the noise mean, or as `bias`, measured from
  the midpoint between the means: write the one your design holds
  constant, e.g. `criterion` for weak and strong targets tested against
  shared lures ([\#543](https://github.com/popov-lab/bmm/issues/543)).
  Also adds
  [`dsdt_yn()`](https://venpopov.com/bmm/dev/reference/sdt_yn_dist.md),
  [`rsdt_yn()`](https://venpopov.com/bmm/dev/reference/sdt_yn_dist.md),
  [`sdt_d()`](https://venpopov.com/bmm/dev/reference/SDTdist.md),
  [`sdt_criterion()`](https://venpopov.com/bmm/dev/reference/SDTdist.md)
  and [`sdt_bias()`](https://venpopov.com/bmm/dev/reference/SDTdist.md).
  See [`?sdt_yn`](https://venpopov.com/bmm/dev/reference/sdt_yn.md) for
  the parameters, links, default priors and the designs that identify
  `sdratio`. Thanks to
  [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- Add **m-Alternative Forced Choice Signal Detection Theory**
  (`sdt_mafc`) for accuracy-only m-AFC tasks, where one of `m`
  alternatives carries the signal (DeCarlo, 2012). It estimates
  sensitivity (`d`) from response counts and has no bias parameter. `m`
  may be a constant or the name of a data column, so trials with
  different numbers of alternatives can be fit jointly. Also adds
  [`dsdt_mafc()`](https://venpopov.com/bmm/dev/reference/sdt_mafc_dist.md)
  and
  [`rsdt_mafc()`](https://venpopov.com/bmm/dev/reference/sdt_mafc_dist.md).
  See [`?sdt_mafc`](https://venpopov.com/bmm/dev/reference/sdt_mafc.md)
  for the parameters, the noise distributions, the default priors and
  how `d` relates to the sensitivity
  [`sdt_yn()`](https://venpopov.com/bmm/dev/reference/sdt_yn.md)
  reports. Thanks to
  [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- Add **Ranking Signal Detection Theory** (`sdt_ranking`) for tasks
  where observers rank `m` items, one of them a studied target, by how
  strongly they recognise them (Meyer-Grant et al., 2026). It estimates
  sensitivity (`d`) from the target’s rank counts, with Gumbel
  (`"gumbel_min"`) or Gaussian (`"normal"`) noise. `m` may be a constant
  or the name of a data column, so trials with different set sizes can
  be fit jointly. Also adds
  [`dsdt_ranking()`](https://venpopov.com/bmm/dev/reference/sdt_ranking_dist.md)
  and
  [`rsdt_ranking()`](https://venpopov.com/bmm/dev/reference/sdt_ranking_dist.md).
  See
  [`?sdt_ranking`](https://venpopov.com/bmm/dev/reference/sdt_ranking.md)
  for the parameters, the response format and the default priors. Thanks
  to [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- Add **Confidence Rating Signal Detection Theory** (`sdt_rating`) for
  old/new recognition and detection tasks with ordered confidence
  ratings, aggregated to counts per rating category. It estimates
  sensitivity (`d`), the criterion (as `criterion` or `bias`, as in
  [`sdt_yn()`](https://venpopov.com/bmm/dev/reference/sdt_yn.md)) and
  the confidence thresholds, and optionally the unequal-variance ratio
  (`sdratio`); `threshold_type` chooses how the thresholds are
  parameterized. Also adds
  [`dsdt_rating()`](https://venpopov.com/bmm/dev/reference/sdt_rating_dist.md)
  and
  [`rsdt_rating()`](https://venpopov.com/bmm/dev/reference/sdt_rating_dist.md).
  See
  [`?sdt_rating`](https://venpopov.com/bmm/dev/reference/sdt_rating.md)
  for the parameters, the threshold types, the default priors and how
  `d` relates to the sensitivity
  [`sdt_yn()`](https://venpopov.com/bmm/dev/reference/sdt_yn.md)
  reports. Thanks to
  [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- Add two versions of
  [`sdt_rating()`](https://venpopov.com/bmm/dev/reference/sdt_rating.md),
  selected with `version`: `"dpsdt"`, the dual-process model
  (Yonelinas, 1994) with recollection of old items (`Ro`) and
  recall-to-reject of new items (`Rn`; as in Yonelinas, 2024), and
  `"metad"`, the meta-d’ model, which estimates metacognitive efficiency
  as the log M-ratio `logmratio` (Maniscalco & Lau, 2012). Both reduce
  to the standard model while their extra parameters are off. Also adds
  [`mratio()`](https://venpopov.com/bmm/dev/reference/mratio.md),
  [`dsdt_dpsdt()`](https://venpopov.com/bmm/dev/reference/sdt_dpsdt_dist.md),
  [`rsdt_dpsdt()`](https://venpopov.com/bmm/dev/reference/sdt_dpsdt_dist.md),
  [`dsdt_metad()`](https://venpopov.com/bmm/dev/reference/sdt_metad_dist.md)
  and
  [`rsdt_metad()`](https://venpopov.com/bmm/dev/reference/sdt_metad_dist.md).
  See
  [`?sdt_rating`](https://venpopov.com/bmm/dev/reference/sdt_rating.md).
  Thanks to [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- Add **Continuous Dual-Process Signal Detection Theory** (`sdt_cdp`)
  for old/new recognition with Remember/Know judgments (Wixted & Mickes,
  2010). It estimates familiarity (`dfam`) and recollection (`drec`)
  sensitivity, the old/new `criterion`, the confidence thresholds and
  the Remember criterion (`rcrit`) from aggregated response counts; the
  recollection SD (`sigmar`), the familiarity-recollection correlation
  (`rho`) and a Know/Guess criterion (`kcrit`) can be freed through the
  formula. Also adds
  [`aggregate_sdt_cdp_data()`](https://venpopov.com/bmm/dev/reference/aggregate_sdt_cdp_data.md),
  [`dsdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp_dist.md)
  and
  [`rsdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp_dist.md).
  See [`?sdt_cdp`](https://venpopov.com/bmm/dev/reference/sdt_cdp.md)
  for the parameters, the response format and how `drec` relates to the
  sensitivity
  [`sdt_yn()`](https://venpopov.com/bmm/dev/reference/sdt_yn.md)
  reports. Thanks to
  [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- Add **Multinomial Processing Tree models** (`mpt`) for categorical
  responses from discrete processing states, such as the
  two-high-threshold model of recognition. Write each tree’s branches
  with
  [`mpt_tree()`](https://venpopov.com/bmm/dev/reference/mpt_tree.md), as
  formulas or as a named list of strings, name a shared parameter alike
  in every tree, and fit the model to response counts, one row per
  participant and tree, with `tree_id` naming each row’s tree. `links`
  sets a logit or probit link for all or single parameters; parameters
  can be fixed in the formula (`bmf(g = 0.5)`) or given non-linear
  formulas. Also adds
  [`dmpt()`](https://venpopov.com/bmm/dev/reference/mptdist.md) and
  [`rmpt()`](https://venpopov.com/bmm/dev/reference/mptdist.md). See
  [`?mpt`](https://venpopov.com/bmm/dev/reference/mpt.md)
  ([\#255](https://github.com/popov-lab/bmm/issues/255)). Thanks to
  [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) takes
  `restrictions` that equate parameters or fix them to constants, in
  MPTinR and TreeBUGS syntax (`c("Dn = Do", "g = 0.5")`, or
  [`readLines()`](https://rdrr.io/r/base/readLines.html) of such a
  restrictions file), and `simplex` for parameters that sum to 1, such
  as guessing rates. A simplex group’s default uniform prior gives each
  of K members prior mean 1/K whatever their order;
  [`?mpt`](https://venpopov.com/bmm/dev/reference/mpt.md) shows how to
  get the per-branch uniform priors of TreeBUGS, which give the first
  member prior mean 0.5. Printing the model lists the restrictions, the
  simplex groups with their prior and an identifiability check
  ([\#255](https://github.com/popov-lab/bmm/issues/255)). Thanks to
  [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- Branch expressions can use data columns declared in `covariates`, for
  probabilities the design fixes, such as guessing rates that depend on
  the number of response options;
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) stops when a
  row’s values make the branches of a tree not sum to 1. Response
  categories a tree cannot produce, such as distractor responses on
  trials without distractors, are declared with `impossible` in
  [`mpt_tree()`](https://venpopov.com/bmm/dev/reference/mpt_tree.md) and
  in the importers.
  [`dmpt()`](https://venpopov.com/bmm/dev/reference/mptdist.md) and
  [`rmpt()`](https://venpopov.com/bmm/dev/reference/mptdist.md) take
  covariate values too. See
  [`?mpt_tree`](https://venpopov.com/bmm/dev/reference/mpt_tree.md)
  ([\#255](https://github.com/popov-lab/bmm/issues/255)). Thanks to
  [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- New functions
  [`mpt_from_string()`](https://venpopov.com/bmm/dev/reference/mpt_from_string.md)
  and
  [`mpt_from_eqn()`](https://venpopov.com/bmm/dev/reference/mpt_from_eqn.md)
  build an [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md)
  model from MPTinR-style model text (a string or
  [`readLines()`](https://rdrr.io/r/base/readLines.html) output) or from
  an EQN file (multiTree, MPTinR, TreeBUGS); both take `restrictions` as
  their second argument.
  [`mpt_from_eqn()`](https://venpopov.com/bmm/dev/reference/mpt_from_eqn.md)
  renames and reports names
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) cannot use,
  such as `D_o`; it takes restrictions in the file’s names, maps
  per-tree category labels onto shared categories with `categories`, and
  numeric tree labels with `tree_names`. Unlike MPTinR and TreeBUGS, bmm
  reads an EQN file’s first line unless it is the equation count, so
  start a title line with `#` or delete it. See
  [`?mpt_from_eqn`](https://venpopov.com/bmm/dev/reference/mpt_from_eqn.md)
  ([\#255](https://github.com/popov-lab/bmm/issues/255)). Thanks to
  [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- New function
  [`mpt_data_reshape()`](https://venpopov.com/bmm/dev/reference/mpt_data_reshape.md)
  reshapes the wide frequency tables of MPTinR and TreeBUGS, one row per
  participant and one column per category, into the
  one-row-per-participant-and-tree layout
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) expects, with
  0 for the categories a tree cannot produce. Columns that are no
  counts, such as a group factor, are carried to every row;
  `columns = "mptinr"` reads the unnamed, sorted columns of MPTinR data.
  See
  [`?mpt_data_reshape`](https://venpopov.com/bmm/dev/reference/mpt_data_reshape.md).
  Thanks to [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  processing-tree diagram of an
  [`mpt_tree()`](https://venpopov.com/bmm/dev/reference/mpt_tree.md), or
  of every tree of an
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) model, from
  the branch expressions, and marks restricted parameters on their
  edges. See
  [`?plot.mpt_tree`](https://venpopov.com/bmm/dev/reference/plot.mpt_tree.md)
  ([\#255](https://github.com/popov-lab/bmm/issues/255)). Thanks to
  [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- New article *Multinomial Processing Tree (MPT) models* walks through
  specifying, fitting and interpreting
  [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md) models,
  constraining parameters, design-fixed covariates, a fit to real data,
  non-linear parameters, importing model files and migrating from MPTinR
  or TreeBUGS ([\#255](https://github.com/popov-lab/bmm/issues/255)).
  Thanks to [@GidonFrischkorn](https://github.com/GidonFrischkorn)

#### New datasets

- Add **`broeder_schuetz_2009_e3`**, binary old/new recognition data
  from Broeder & Schuetz (2009, Exp. 3), with five base-rate conditions
  from 40 subjects. See
  [`?broeder_schuetz_2009_e3`](https://venpopov.com/bmm/dev/reference/broeder_schuetz_2009_e3.md).
- Add **`meyer_grant_jakob_2025`**, ranking data from Meyer-Grant &
  Jakob (2025): 60 subjects ranking 3, 4 or 5 faces, aggregated to the
  target’s rank counts per subject and set size. See
  [`?meyer_grant_jakob_2025`](https://venpopov.com/bmm/dev/reference/meyer_grant_jakob_2025.md).

#### New features

- New function [`ppp()`](https://venpopov.com/bmm/dev/reference/ppp.md)
  computes the goodness-of-fit statistics T1 (category frequencies) and
  T2 (their covariances across participants) of Klauer (2010) with their
  posterior predictive p-values, the checks TreeBUGS’ `PPP()` reports,
  for [`mpt()`](https://venpopov.com/bmm/dev/reference/mpt.md),
  [`m3()`](https://venpopov.com/bmm/dev/reference/m3.md) and the SDT
  count models. `level = "participant"` gives one T1 per participant.
  See [`?ppp`](https://venpopov.com/bmm/dev/reference/ppp.md)
  ([\#497](https://github.com/popov-lab/bmm/issues/497)).
- [`m3()`](https://venpopov.com/bmm/dev/reference/m3.md) accepts
  `choice_rule = "gaussian"`, a Thurstonian rule: every candidate gets
  independent normal noise and the strongest one is chosen (`"softmax"`
  is the same with Gumbel noise). Activation estimates are on a smaller
  scale than under `"softmax"`, and conclusions about `c` against `a`,
  or about conditions that change the number of candidates such as set
  size, can differ between the rules. Fits take much longer than with
  `"softmax"`. The Gaussian rule requires whole numbers of options. See
  `choice_rule` in
  [`?m3`](https://venpopov.com/bmm/dev/reference/m3.md). Thanks to
  [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- New function
  [`bmm_setup()`](https://venpopov.com/bmm/dev/reference/bmm_setup.md)
  checks whether your machine can fit models: the C++ toolchain,
  `cmdstanr` with CmdStan, `rstan`, and the backend
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) will use. It
  then compiles and samples a small test model and gives one fix for
  every check that failed. When
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) fails because
  the compiler or the Stan backend is missing or broken, the error now
  points to
  [`bmm_setup()`](https://venpopov.com/bmm/dev/reference/bmm_setup.md)
  ([\#431](https://github.com/popov-lab/bmm/issues/431)).
- New post-processing functions for the signal detection models:
  [`roc_sdt()`](https://venpopov.com/bmm/dev/reference/roc_sdt.md),
  [`roc_observed()`](https://venpopov.com/bmm/dev/reference/roc_observed.md)
  and [`auc_sdt()`](https://venpopov.com/bmm/dev/reference/auc_sdt.md)
  return the model-implied and observed ROC and the area under it for
  `sdt_yn` and `sdt_rating`;
  [`latent_sdt()`](https://venpopov.com/bmm/dev/reference/latent_sdt.md)
  the latent evidence distributions of all four models;
  [`sdt_thresholds()`](https://venpopov.com/bmm/dev/reference/sdt_thresholds.md)
  the confidence thresholds of `sdt_rating`; and
  [`sdt_sensitivity()`](https://venpopov.com/bmm/dev/reference/sdt_sensitivity.md)
  the sensitivity on the noise, signal or root-mean-square SD scale. All
  but
  [`roc_observed()`](https://venpopov.com/bmm/dev/reference/roc_observed.md)
  print a summary;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the ROC
  with the observed points, the AUC and the latent distributions;
  [`summary()`](https://rdrr.io/r/base/summary.html) says when `d` is
  *d_a*. The new article *Signal Detection Theory models* walks through
  all four models and these functions
  ([\#370](https://github.com/popov-lab/bmm/issues/370)). Thanks to
  [@GidonFrischkorn](https://github.com/GidonFrischkorn)
- `bmm(file_refit = "on_change")` now works instead of warning and
  falling back to `"never"`. The cached fit is returned only while the
  Stan code, the Stan data, the factor levels of the model variables and
  the algorithm are unchanged; any change refits. As in `brms`, sampler
  settings are not compared: rerunning with a higher `adapt_delta`, more
  `iter`, another `seed` or `save_pars(all = TRUE)` returns the cached
  fit unchanged. Use `file_refit = "always"` in those cases
  ([\#411](https://github.com/popov-lab/bmm/issues/411)).
- `bmm_options(file_refit = )` accepts the same values as
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md). It
  previously required a logical, so the string forms could be set only
  through `options(bmm.file_refit = )`
  ([\#411](https://github.com/popov-lab/bmm/issues/411)).
- [`update()`](https://rdrr.io/r/stats/update.html) gained the `file`
  and `file_compress` arguments. `file` writes the updated fit in the
  same order [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md)
  does, i.e. after the bmm postprocessing
  ([\#411](https://github.com/popov-lab/bmm/issues/411)).
- New function
  [`prior_info()`](https://venpopov.com/bmm/dev/reference/prior_info.md)
  reports, for each parameter of a fitted model, its link function, the
  prior actually used on the sampling scale, and whether it was a bmm
  default, a brms default, or user-specified; parameters left with
  improper flat priors are flagged. `format = "text"` produces
  methods-section-ready sentences. Parameters that exist only because
  the family machinery requires them are omitted, so the report lists
  the model’s own vocabulary: the `mu` brms forces on the response-time
  custom families, the `mu2`/`kappa2` second component of a
  [`brms::mixture()`](https://paulbuerkner.com/brms/reference/mixture.html)
  family, and the `theta2` mixture-weight reference the sampler holds at
  zero ([\#391](https://github.com/popov-lab/bmm/issues/391)).
- New function
  [`model_citation()`](https://venpopov.com/bmm/dev/reference/model_citation.md)
  returns the references of a model or a fitted model, one per element,
  for your reference list. Fits saved with an older version of bmm get
  the current references. The model references now include their DOIs,
  and several were corrected, e.g. the year of Miller et al. for
  [`cswald()`](https://venpopov.com/bmm/dev/reference/cswald.md) is
  2018, not 2017. If you copied a reference from a help page, check it
  again. The help pages of
  [`ezdm()`](https://venpopov.com/bmm/dev/reference/ezdm.md) and
  [`sdt_mafc()`](https://venpopov.com/bmm/dev/reference/sdt_mafc.md)
  list their two references as separate items
  ([\#476](https://github.com/popov-lab/bmm/issues/476)).
- New function **native_parameters()** returns posterior draws of the
  model parameters on their native scale, evaluated over a grid of
  predictor values. Because draws are returned rather than summaries,
  contrasts between conditions are ordinary arithmetic on the draws. The
  inverse link transformation is applied to the draws before any summary
  is computed, so quantiles and credible intervals are exact. Mixture
  weights are transformed jointly through their softmax
  ([\#388](https://github.com/popov-lab/bmm/issues/388)).
- New developer generic **native_transform()** defines how a model maps
  its parameters from the sampling scale to the native scale. The
  default method covers every transformation that can be expressed
  through an elementwise `links` declaration in a `.model_*()`
  constructor, or through a single softmax group that is active on every
  row of the data, so most new models are supported without writing a
  method.
  [`native_transform.non_targets()`](https://venpopov.com/bmm/dev/reference/native_transform.md)
  ships as the worked example of a design-dependent method
  ([\#388](https://github.com/popov-lab/bmm/issues/388)).
- New function
  [`bmm_data_check()`](https://venpopov.com/bmm/dev/reference/bmm_data_check.md)
  prints a report on your data before fitting, without compiling the
  model. It runs the same checks as
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md), collects all
  errors, warnings and messages, and summarizes the response variables
  with the coding the model expects, the data columns each parameter
  formula uses, the number of observations per design cell, and common
  data mistakes, such as circular responses in degrees or misplaced `NA`
  values in `nt_features`. Developers can add model-specific checks with
  [`data_check_findings()`](https://venpopov.com/bmm/dev/reference/data_check_findings.md)
  methods and
  [`data_check_finding()`](https://venpopov.com/bmm/dev/reference/data_check_finding.md)
  ([\#389](https://github.com/popov-lab/bmm/issues/389)).
- Random-effects standard deviations now get default priors suited to
  each parameter instead of the `student_t(3, 0, 2.5)` default of
  `brms`, which on a log link lets individual parameters vary by a
  factor of 12 around the group value. The priors are
  [`exponential()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  on the link scale, with rates from 1 to 4 depending on the parameter;
  [`prior_info()`](https://venpopov.com/bmm/dev/reference/prior_info.md)
  shows them for a fit. Estimates from models with random effects can
  differ from earlier versions. To change a prior, address the parameter
  with `dpar` or `nlpar`,
  e.g. `set_prior("exponential(2)", class = "sd", nlpar = "kappa")`
  ([\#342](https://github.com/popov-lab/bmm/issues/342)).
- Correlations among random effects now get an `lkj(2)` default prior
  instead of the uniform `lkj(1)` of `brms`. For two correlated effects
  this lowers the prior probability of a correlation beyond ±.9 from 10%
  to 1.45%, so estimated correlations shrink slightly towards zero. The
  default applies only to models that estimate a correlation matrix, not
  to `(1 | ID)` or `(x || ID)`. To return to the previous behaviour,
  pass `prior = set_prior("lkj(1)", class = "cor")`.
  [`prior_info()`](https://venpopov.com/bmm/dev/reference/prior_info.md)
  shows the prior as `lkj(2)`, class `cor`, as written in
  [`set_prior()`](https://paulbuerkner.com/brms/reference/set_prior.html)
  ([\#417](https://github.com/popov-lab/bmm/issues/417)).
- [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) now starts
  every model from tight initial values for its random effects, and
  **mixture2p**, **mixture3p** and **imm** start their population-level
  parameters near the centre of their default priors; these models and
  **m3** previously used `init = 1`. This reduces the
  `lkj_corr_cholesky_lpdf: Random variable[k] is 0`,
  `von_mises_lpdf: Scale parameter is inf` and `Rejecting initial value`
  messages at the start of warmup. Posteriors are unaffected. A
  user-supplied `init` still replaces the bmm default.
- [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) and
  [`update()`](https://rdrr.io/r/stats/update.html) now start Stan’s
  step-size search at 0.01 instead of 1, which further reduces the
  `lkj_corr_cholesky_lpdf: Random variable[k] is 0` and
  `von_mises_lpdf: Scale parameter is inf` messages at the start of
  warmup. The adapted step size and the posterior do not change. A
  `step_size` (or `stepsize`) in your own `control` list wins, and
  `bmm_options(step_size = FALSE)` restores Stan’s default for new fits;
  [`update()`](https://rdrr.io/r/stats/update.html) keeps the step size
  a fit was run with.
- [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md)
  can now check every observable of a model’s likelihood, not just the
  primary response. brms’s
  [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md)
  only plots the brms `Y` variable, so the **ddm** and **cswald**
  responses and the **ezdm** RT variance and accuracy went unchecked.
  The new `resp_var` argument selects the observable
  (e.g. `pp_check(fit, resp_var = "response")`), including derived ones
  (`"signed_rt"` for the RT models; `"mean_pc"`, the proportion of
  upper-boundary responses, for `ezdm`), and `resp_var = "all"` returns
  a panel of all checks drawn from one shared joint simulation.
  `pp_check_vars(fit)` lists the available checks, the plot type each
  uses by default, and the brms standata slots it reads; model authors
  declare observables via the
  [`pp_observables()`](https://venpopov.com/bmm/dev/reference/pp_observables.md)/[`pp_simulate()`](https://venpopov.com/bmm/dev/reference/pp_observables.md)
  S3 generics. The **ezdm** checks show how each statistic is
  distributed across design cells: density overlays for the RT
  statistics and a histogram for the proportion of upper responses (the
  new `type = "bars_binned"`); `type = "intervals"` compares each cell
  with its own predictive interval instead. Where an observable is
  undefined for some cells (an **ezdm** boundary reached by fewer than
  two responses), observations are dropped only when the *observed*
  value is undefined; undefined *simulated* values are absorbed by
  dropping those posterior draws, so the number of observations checked
  does not depend on `ndraws`
  ([\#401](https://github.com/popov-lab/bmm/issues/401)).

#### Bug fixes

- [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) says that a
  function passed as `data` is not coercible to a data frame also while
  the plyr namespace is loaded (a
  [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md)
  loads it); it used to say the data has no observations.
- [`brms::kfold()`](https://mc-stan.org/loo/reference/kfold-generic.html)
  and
  [`reloo()`](https://paulbuerkner.com/brms/reference/reloo.brmsfit.html)
  now run on **m3**, **sdt_rating**, **sdt_ranking**, **sdt_cdp**,
  **sdt_mafc** (with `m` a column), **mixture3p** and **imm** fits, and
  so does `update(fit, newdata = fit$data[rows, ])`. They stopped before
  the first refit with `Response columns ... missing in the data`,
  `The response variable(s) ... missing in the data` or a complaint
  about `set_size`, because
  [`update()`](https://rdrr.io/r/stats/update.html) checked the fit’s
  stored data as if you had passed them. No refit and no change to your
  calls is needed.
- A prior set on a whole non-linear parameter,
  e.g. `set_prior("normal(0, 2)", class = "b", nlpar = "kappa")`, did
  not reach its intercept in **mixture2p**, **mixture3p**, **imm** and
  **m3**: the intercept kept the bmm default, and `brms` warned that
  your prior would not be used. Your prior now applies to the intercept
  too. A prior with `coef = "Intercept"` still sets the intercept alone.
  Refit models that used such a prior
  ([\#526](https://github.com/popov-lab/bmm/issues/526)).
- [`update()`](https://rdrr.io/r/stats/update.html) with a `formula.`
  that adds predictors to a parameter fitted with an intercept only gave
  the new coefficients a flat prior instead of the bmm default, in
  models such as **mixture2p**, **mixture3p**, **imm** and **m3**. With
  `0 + predictor`, the whole parameter was left without a prior. They
  now get the priors
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) gives them.
  Rerun such updates.
- A saved fit, whether through `file =` in
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) or
  [`update()`](https://rdrr.io/r/stats/update.html) or with
  [`saveRDS()`](https://rdrr.io/r/base/readRDS.html), held extra copies
  of the data and of the fitted model. The file could be several times
  larger than needed, and more so for a data frame with many columns the
  model does not use. New fits are saved at their own size. A fit saved
  by an earlier version keeps its size until you refit it with
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) or with
  `update(recompile = TRUE)`;
  [`update()`](https://rdrr.io/r/stats/update.html) alone may carry the
  copies over ([\#518](https://github.com/popov-lab/bmm/issues/518)).
- [`conditional_effects()`](https://venpopov.com/bmm/dev/reference/conditional_effects.bmmfit.md)
  no longer fails with `Number of trials must be non-negative integers`
  on **m3** fits whose rows differ in their number of trials
  ([\#510](https://github.com/popov-lab/bmm/issues/510)).
- [`conditional_effects()`](https://venpopov.com/bmm/dev/reference/conditional_effects.bmmfit.md)
  on **m3** fits ignored `conditions`, `int_conditions`, `surface`,
  `spaghetti`, `draw_ids` and `re_formula = NULL` without a warning, and
  returned a wrong interval for `probs`. They now apply, as they do for
  **sdt_rating**, **sdt_cdp** and **sdt_ranking**. The estimate is the
  posterior median and `se__` its MAD, as in `brms`; **m3** used to
  report the mean and standard deviation, and `robust = FALSE` returns
  them ([\#512](https://github.com/popov-lab/bmm/issues/512)).
- `conditional_effects(spaghetti = TRUE)` drew its lines on a different
  scale than the curve for some parameters: on the sampling scale at the
  default `scale = "native"` (e.g. `kappa` and `thetat` of
  **mixture3p**) and on the native scale at `scale = "sampling"`
  (e.g. `kappa` and `c` of **sdm**). The lines now follow `scale`.
  Redraw plots made with `spaghetti = TRUE`
  ([\#512](https://github.com/popov-lab/bmm/issues/512)).
- On **m3**, **sdt_rating**, **sdt_cdp** and **sdt_ranking** fits,
  [`conditional_effects()`](https://venpopov.com/bmm/dev/reference/conditional_effects.bmmfit.md)
  now stops with a message naming the argument if you pass
  `categorical`, `ordinal`, `select_points`, `transform` or
  `method = "posterior_predict"`, which do not apply to their latent
  parameters. **m3** used to ignore them. `plot(points = TRUE)` on
  **m3** failed with `Column resp__ not found` and now works
  ([\#512](https://github.com/popov-lab/bmm/issues/512)).
- [`conditional_effects()`](https://venpopov.com/bmm/dev/reference/conditional_effects.bmmfit.md)
  on the **mixture3p** parameters `thetat` and `thetant` at the default
  `scale = "native"` returned `probs` with lower above upper, ignored
  `draw_ids` and `re_formula = NULL`, and with `ndraws` combined draws
  that did not belong together. All four now work. Default output is
  unchanged ([\#512](https://github.com/popov-lab/bmm/issues/512)).
- [`summary()`](https://rdrr.io/r/base/summary.html) of **m3**,
  **sdt_rating**, **sdt_ranking** and **sdt_cdp** fits left the name of
  the data blank (`Data: (Number of observations: 120)`). It now names
  the data passed to
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md). Refit to get
  the name into the summary; fits saved earlier keep the blank.
- [`native_parameters()`](https://venpopov.com/bmm/dev/reference/native_parameters.md)
  failed with
  `Cannot build a prediction grid: variable(s) ... are not columns of the model data`
  whenever a parameter had a non-linear formula,
  e.g. `bmf(c ~ exp(nlc), nlc ~ 1 + set_size)`. It now returns the grid
  over the predictors of every formula involved, as it does for linear
  formulas.
- [`native_parameters()`](https://venpopov.com/bmm/dev/reference/native_parameters.md)
  failed with
  `Cannot build a prediction grid: variable(s) 'p' are not columns of the model data`
  for a fit whose formula links random effects across parameters,
  e.g. `(1 |p| id)`, and for a nested grouping such as `(1 | g1/g2)`.
  For **m3** fits,
  [`conditional_effects()`](https://venpopov.com/bmm/dev/reference/conditional_effects.bmmfit.md)
  also listed the variables of a nested grouping as effects.
  [`bmm_data_check()`](https://venpopov.com/bmm/dev/reference/bmm_data_check.md)
  reported the ID `p` as a missing data column. All three work now.
- [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) and
  [`default_prior()`](https://venpopov.com/bmm/dev/reference/default_prior.bmmformula.md)
  no longer warn that flat priors will be used when a parameter that has
  no bmm default prior gets a non-linear formula. The warning now
  appears only when a formula replaces a default prior. The parameters
  inside such a formula still get flat priors unless you set them: in
  **m3** with `version = "ss"`, `b ~ exp(nlb)` leaves `nlb` flat.
- [`posterior_epred()`](https://mc-stan.org/rstantools/reference/posterior_epred.html)
  failed with `object 'posterior_epred_ddm' not found` (or the name of
  another model) on **ddm**, **cswald**, **ezdm**, **sdt_yn**,
  **sdt_mafc** and **sdm** fits, and printed the same message inside
  `performance::model_performance()` and `report::report()`. It now
  returns the expected response of these models, also for fits saved by
  earlier versions;
  [`?posterior_epred.bmmfit`](https://venpopov.com/bmm/dev/reference/posterior_epred.bmmfit.md)
  says what that is for each model. For **sdm**, **mixture2p**,
  **mixture3p** and **imm** it and
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) stop with an
  error pointing to
  [`native_parameters()`](https://venpopov.com/bmm/dev/reference/native_parameters.md),
  because the mean of a circular response error is not useful
  ([\#475](https://github.com/popov-lab/bmm/issues/475)).
- A name in a model’s `links` argument that names no parameter of that
  model is now an error instead of being added:
  `sdm(resp_error = "y", links = list(kapa = "identity"))` reported a
  parameter `kapa` while `kappa` kept its default link. A name one edit
  from a parameter is read as that parameter, with a warning; a link
  allowing values the default excludes warns once. A link the model
  cannot apply is refused too, naming those it can:
  `links = list(bound = "loglog")` used to fail with
  `argument is of length zero`. **sdm**, **mixture2p**, **mixture3p**
  and **imm** take none
  ([\#420](https://github.com/popov-lab/bmm/issues/420)).
- **sdm** no longer fails before sampling when `mu` is predicted without
  an intercept
  (`Initial values for vectors are only specified for b-coefficients, sd and z parameters`).
  **sdm**, **ddm**, **ezdm** and **cswald** no longer fail with the
  rstan backend when a parameter has exactly one slope
  (`no more scalars to read`), nor when their random effects use
  `gr(..., by = )`.
- [`prior_info()`](https://venpopov.com/bmm/dev/reference/prior_info.md)
  no longer fails for a fit whose formula needs `data2`,
  e.g. `(1 | gr(ID, cov = A))` (`Object 'A' was not found in 'data2'`).
- [`prior_info()`](https://venpopov.com/bmm/dev/reference/prior_info.md)
  now names every kind of correlation prior the way
  [`set_prior()`](https://paulbuerkner.com/brms/reference/set_prior.html)
  documents it, not only the one on group-level effects. A fit with two
  or more [`me()`](https://paulbuerkner.com/brms/reference/me.html)
  terms was reported as class `Lme` with `lkj_corr_cholesky(1)`, brms’s
  internal spelling, instead of `corme` with `lkj(1)`. The same applied
  to `rescor`, `lncor` and `cortime`.
- [`update()`](https://rdrr.io/r/stats/update.html) with `newdata` or a
  new `formula.` no longer fails before sampling for a model that starts
  from bmm’s initial values (`no more scalars to read` on rstan,
  `Fitting failed` on cmdstanr). The initial values are now built for
  the data and formula the update fits; an `init` passed to
  [`update()`](https://rdrr.io/r/stats/update.html) still wins
  ([\#415](https://github.com/popov-lab/bmm/issues/415)).
- Formulas with
  [`mo()`](https://paulbuerkner.com/brms/reference/mo.html) or
  [`s()`](https://paulbuerkner.com/brms/reference/s.html) terms no
  longer start with a partial init list, which made cmdstanr print
  `Init values were only set for a subset of parameters`.
  [`extract_parameter_dimensions()`](https://venpopov.com/bmm/dev/reference/extract_parameter_dimensions.md)
  now reads a declaration sized by an element of a data array, such as
  `simplex[Jmo_c[1]]`, and simplex parameters get an initial value.
- `file_refit` no longer accepts a logical that is not a single
  `TRUE`/`FALSE`. `NA`, `logical(0)` and multi-element logicals were
  coerced to `"never"`, so `file_refit = cfg$refit` with a missing or
  `NA` config key silently returned the cached fit instead of erroring
  as it did before `"on_change"` was added
  ([\#411](https://github.com/popov-lab/bmm/issues/411)).
- Under `file_refit = "on_change"`, a cached fit that
  [`restructure()`](https://venpopov.com/bmm/dev/reference/restructure.bmmfit.md)
  cannot bring forward to the current bmm version is now refitted rather
  than aborting [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md)
  with *“Unable to restructure the object… Please refit”* — that is the
  one thing `"on_change"` exists to do. A cached fit with no `algorithm`
  field also no longer aborts on `brms`’s bare
  [`stopifnot()`](https://rdrr.io/r/base/stopifnot.html); the comparison
  falls back to the Stan code, Stan data and factor levels
  ([\#411](https://github.com/popov-lab/bmm/issues/411)).
- Fix `file_refit` silently falling back to `"never"` for any
  capitalisation other than all-lowercase. `"Always"` passed validation,
  which lowercases, but the coercion that followed it did not, so
  `bmm(..., file = , file_refit = "Always")` returned the cached fit
  instead of refitting
  ([\#411](https://github.com/popov-lab/bmm/issues/411)).
- `update(fit, file = )` now saves a `bmmfit`. It used to save a plain
  `brmsfit` that
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) refused to
  read back (`Object loaded via 'file' is not of class 'bmmfit'`). When
  the file already existed, `update(fit, newdata = , file = )`, as in a
  script that caches its fits, silently returned the old fit instead of
  the updated one. Refit anything produced this way
  ([\#411](https://github.com/popov-lab/bmm/issues/411)).
- Fix `options(bmm.default_priors = FALSE)` making
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) fail for
  every model instead of fitting with flat priors. `set_default_prior()`
  returned `NULL`, which `combine_prior()` indexed unconditionally
  (`second argument must be a list`); `set_default_prior()` now returns
  an empty prior, and `combine_prior()` passes a `NULL` argument through
  ([\#391](https://github.com/popov-lab/bmm/issues/391)).
- [`update()`](https://rdrr.io/r/stats/update.html) now configures the
  likelihood for the threading spec that will actually be used.
  [`brms::update.brmsfit`](https://paulbuerkner.com/brms/reference/update.brmsfit.html)
  falls back to the original fit’s `threads` when the argument is not
  passed, but bmm only inspected the new request, so updating a threaded
  fit without repeating `threads` emitted the serial likelihood chunk
  into threaded Stan code — for the **sdm** model a compile error
  (`Identifier 'COSN' not in scope`), and for any `loop = FALSE` custom
  family a silently mis-sliced likelihood. The fallback follows brms in
  distinguishing an absent `threads` argument from an explicit
  `threads = NULL`, which turns threading off.
- [`update()`](https://rdrr.io/r/stats/update.html) no longer lets a
  global `options(brms.threads = )` reach the likelihood configuration.
  Updating an unthreaded fit under a session-wide threading option
  emitted the sliced likelihood chunk while brms generated serial Stan
  code (`Identifier 'start' not in scope`); the spec of the fit being
  updated now always wins, as it does in brms.
- [`update()`](https://rdrr.io/r/stats/update.html) now re-resolves
  every parameter whose constant the new formula changes.
  [`update()`](https://rdrr.io/r/stats/update.html) never called
  [`check_model()`](https://venpopov.com/bmm/dev/reference/check_model.md),
  so the constant was never resolved again and the original fit’s prior
  overrode the freshly configured one: `update(fit, bmf(..., mu ~ 1))`
  returned a model in which `mu` was still pinned,
  `update(fit, bmf(..., kappa = 5))` one that reported `kappa = 5` while
  Stan estimated `kappa` freely, and `update(fit, bmf(..., mu = 0.5))`
  one that reported `mu = 0.5` while Stan kept `mu` at the original
  value — all three with no error or warning.
- `ezdm(version = "4par")` no longer drops cells in which a boundary was
  reached fewer than twice or has no RT summaries. `brms` excluded the
  whole row, response counts included, so the cells with the most
  extreme accuracy were missing.
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) now keeps
  them and warns how many there are; refit such models. `newdata` for
  [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html)
  or [`predict()`](https://rdrr.io/r/stats/predict.html) now needs the
  columns `rt_used_upper` and `rt_used_lower`, as in `fit$data`. Where
  some cells have no usable RT summaries at the upper boundary,
  [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md)
  without `resp_var` leaves those cells out and no longer accepts
  `newdata` or the `loo_*` types
  ([\#430](https://github.com/popov-lab/bmm/issues/430)).
- `dezdm(version = "4par")` now returns the density without a boundary’s
  response-time terms where that boundary’s summaries are `NA`, instead
  of `NA` ([\#430](https://github.com/popov-lab/bmm/issues/430)).
- `ezdm_summary_stats(method = "mixture")` now returns `n_upper` and
  `n_trials` for the responses its `mean_rt`/`var_rt` are based on. It
  previously returned the raw counts beside cleaned moments, so every
  cell told **ezdm** it rested on more responses than it had and its
  posterior came out too narrow. Summary statistics change and fits are
  not reproduced; recompute them and refit. Use `guess_rate` to set the
  accuracy expected of a contaminant response (`version = "3par"` only).
  A cell whose accuracy `guess_rate` cannot explain is corrected without
  it, and warns.
  [`adjust_ezdm_accuracy()`](https://venpopov.com/bmm/dev/reference/adjust_ezdm_accuracy.md)
  is deprecated — applying it now removes the same contaminants twice
  ([\#423](https://github.com/popov-lab/bmm/issues/423)).
- The **ezdm** likelihood no longer assumes that reaction times are
  normally distributed. Because response times are right-skewed, it
  treated each cell as more informative than it is, and posteriors,
  especially for `bound`, came out too narrow. Existing **ezdm** fits
  are not reproduced: in our simulations, credible intervals for
  subject-level `bound` estimates widen by 20% to 75%, and fitting takes
  longer (see
  [`?ezdm_dist`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md)).
  A fit cached with `bmm(file = )` is reused unless
  `file_refit = "on_change"`.
  [`rezdm()`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md) no
  longer truncates `mean_rt` at `ndt`, so with very few trials it can
  return `mean_rt <= 0`, which
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) rejects
  ([\#407](https://github.com/popov-lab/bmm/issues/407)).
- Fix numerical failures in **ezdm**. With large drift rates, the
  4-parameter model returned `NaN` in
  [`dezdm()`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md),
  [`rezdm()`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md),
  [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html)
  and
  [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md),
  and both models could return a log-likelihood of `-Inf` when the
  predicted accuracy was very close to 1 but a cell contained errors.
  Near zero drift, the likelihood jumped where the code switched between
  formulas, and the response counts said nothing about the direction of
  drift.
  [`dezdm()`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md) now
  rejects counts that are not whole numbers
  ([\#407](https://github.com/popov-lab/bmm/issues/407)).
- The mixing weights `thetat` (**mixture2p**) and `thetat`/`thetant`
  (**mixture3p**) had no `effects` prior, so any regression coefficient
  on them was flat. They now get `normal(0, 2.5)` on the logit/softmax
  scale ([\#305](https://github.com/popov-lab/bmm/issues/305),
  [\#466](https://github.com/popov-lab/bmm/issues/466)).
- The circular bias parameters `mu` (**sdm**) and `mu1` (**mixture2p**,
  **mixture3p**, **imm**) had a `student_t(1, 0, 1)` intercept prior,
  uniform over the circle under the `tan_half` link, and no `effects`
  prior, which gave non-reference levels a bimodal prior on the native
  scale. They now get `normal(0, 0.5)` on the intercept (95% of the
  prior bias within 89 degrees of the target), `normal(0, 0.25)` on
  effects (a condition difference with SD 24 degrees) and
  `exponential(4)` on random-effects SDs. `mu`/`mu1` stay fixed at 0 by
  default, so this only affects models that free them
  ([\#306](https://github.com/popov-lab/bmm/issues/306)).
- The **cswald** model no longer rejects extreme response times at high
  drift rates. Its likelihood returned `NaN` there, which the sampler
  reported as *“Log probability evaluates to log(0)”* or as divergent
  transitions, and could bias the posterior for data with long tails.
  Fits of such data change; refit to benefit
  ([\#387](https://github.com/popov-lab/bmm/issues/387)).
- Passing `threads = NULL` while `options(brms.threads = )` is set no
  longer produces Stan code that fails to compile
  (`Identifier 'start' not in scope`) for the **sdm** and **cswald**
  models. `threads = NULL` now turns parallelization off, as it does in
  `brms`.
- [`rsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md) and
  [`rmixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p_dist.md)
  now draw each value from its own parameter values when a parameter has
  one value per draw. Before, every value came from the mix of all
  parameter values, so
  [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
  and
  [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md)
  for **sdm** fits were too wide. Fits are unaffected; rerun
  [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
  or
  [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md).
  [`rsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md) no
  longer fails for large `c` and `kappa`, and
  [`rmixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p_dist.md)
  accepts vectors of `kappa` and `p_mem`.
  [`rejection_sampling()`](https://venpopov.com/bmm/dev/reference/rejection_sampling.md)
  takes arguments of length `n` in `...` per draw and requires a
  whole-number `n`. The same seed now gives different draws from
  [`rsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md),
  [`rmixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p_dist.md),
  [`rmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md)
  and [`rimm()`](https://venpopov.com/bmm/dev/reference/IMMdist.md)
  ([\#445](https://github.com/popov-lab/bmm/issues/445)).
- [`update()`](https://rdrr.io/r/stats/update.html) without `newdata` no
  longer fails for **m3** fits (*The response variable(s) corr, other,
  dist, npl missing in the data*) or for **mixture3p** and **imm** fits
  whose formulas do not use `set_size` (*The set_size variable
  ‘set_size’ must be either a variable in your data or a single numeric
  value*), and no longer warns for **sdt_yn** fits that the reserved
  column `dist_type` will be overwritten
  ([\#429](https://github.com/popov-lab/bmm/issues/429)).
- [`update()`](https://rdrr.io/r/stats/update.html) without `newdata` no
  longer fails for **mixture3p** and **imm** fits in which every
  response at the largest set size is `NA` (*The number of columns for
  non-target values in the argument ‘nt_features’ should equal
  max(set_size)-1*). Fits saved before this fix can be updated as they
  are; the workaround of passing the original data as `newdata` is no
  longer needed ([\#459](https://github.com/popov-lab/bmm/issues/459)).
- **m3** no longer ignores `num_options` when its numbers are named
  after the response categories, as in
  `num_options = c(corr = 1, other = 4, dist = 5, npl = 5)`. Each
  category’s activation was combined with itself instead of its number
  of options, with no error or warning. Such names are now matched to
  the categories, in any order; names already used by a data column or a
  parameter are an error. If `fit$formula$formula` shows a category
  twice, as in `log(corr * corr)`, refit the model, e.g. with
  `update(fit)` ([\#449](https://github.com/popov-lab/bmm/issues/449)).
- **m3** no longer pairs column names in `num_options` with the wrong
  response categories when they are named after the categories in
  another order than `resp_cats`, as in
  `num_options = c(other = "n_other", corr = "n_corr", dist = "n_dist", npl = "n_npl")`.
  Each category silently got another category’s column. Such names are
  now matched by name;
  [`m3()`](https://venpopov.com/bmm/dev/reference/m3.md) refuses partly
  or repeatedly named column names and `NA` among numeric counts. If
  `fit$formula$formula` shows the wrong column,
  e.g. `log(other * n_corr)`, refit with
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) on your
  original data; `update(fit)` without `newdata` stops when it cannot
  rebuild such a fit
  ([\#457](https://github.com/popov-lab/bmm/issues/457)).
- [`dm3()`](https://venpopov.com/bmm/dev/reference/m3dist.md) and
  [`rm3()`](https://venpopov.com/bmm/dev/reference/m3dist.md) no longer
  mix up the response categories when the activation formulas are not
  listed in the order of `resp_cats`. Each number of options was applied
  to whichever activation stood at its position, so densities and
  simulated counts were wrong; rerun such calls. Fitting with
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) was not
  affected. The columns of
  [`rm3()`](https://venpopov.com/bmm/dev/reference/m3dist.md) and the
  order of `x` in
  [`dm3()`](https://venpopov.com/bmm/dev/reference/m3dist.md) now follow
  `resp_cats`.
- **m3** with `version = "custom"` now stops when a parameter in an
  activation formula has no formula of its own, such as `c` in
  `corr ~ b + a + c` without `c ~ 1`. Before, such a parameter was
  fitted with only an intercept, announced only by the message *“No
  formula for parameter c provided”*. Scripts that relied on this now
  fail; add the missing formula, e.g. `c ~ 1`. Numeric `num_options` can
  be used by name, `n_opt_<category>` unless you named them, and
  `nTrials` and `Idx_<category>` work in non-linear activations. Earlier
  fits are unaffected
  ([\#495](https://github.com/popov-lab/bmm/issues/495)).
- **m3** now warns when a response count is missing (`NA`) in a row
  where its category has options, and says how many were counted as 0.
  Missing counts where the category has no options, as for `dist` in
  `oberauer_lewandowsky_2019_e1`, are still read as 0 without a warning.
  Data columns named `Y`, `nTrials` or `Idx_<category>` are now refused,
  not silently replaced; rename them. Response categories may still be
  called `Y` or `nTrials`. Missing values in `num_options` columns now
  give an error naming those columns instead of *“missing value where
  TRUE/FALSE needed”*; enter 0 where there were no options
  ([\#496](https://github.com/popov-lab/bmm/issues/496)).
- [`log_lik()`](https://mc-stan.org/rstantools/reference/log_lik.html)
  for **cswald** fits no longer returns `NaN` for a posterior draw whose
  `ndt` is at or above an observation’s RT, which happens with `newdata`
  such as held-out folds. Such draws now give `-Inf`, or `0` for errors
  in the `"simple"` version, matching the likelihood the model was
  fitted with.
  [`kfold()`](https://mc-stan.org/loo/reference/kfold-generic.html) and
  [`loo::elpd()`](https://mc-stan.org/loo/reference/elpd.html) no longer
  break on the common case of a few such draws; an observation whose RT
  is below every posterior draw of `ndt` can still return a non-finite
  estimate, which reports a real mismatch with the data, not this bug.
  Rerun affected computations
  ([\#453](https://github.com/popov-lab/bmm/issues/453)).
- **ddm**, **ezdm** and **cswald** no longer fail before sampling when a
  parameter gets a link that excludes values its default link allows,
  such as a `log` or `softplus` link on `drift`
  (`Variable 'Intercept_drift' has NA values`)
  ([\#460](https://github.com/popov-lab/bmm/issues/460)).
- [`imm()`](https://venpopov.com/bmm/dev/reference/imm.md),
  [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md) and
  [`ezdm()`](https://venpopov.com/bmm/dev/reference/ezdm.md) now refuse
  an unknown `version` when the model is created, with an error that
  lists the valid ones. Before,
  [`imm()`](https://venpopov.com/bmm/dev/reference/imm.md) accepted it
  and [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) then
  failed with `no applicable method for 'configure_model'`,
  [`ezdm()`](https://venpopov.com/bmm/dev/reference/ezdm.md) failed only
  inside [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md), and
  [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md) silently
  fitted the `"simple"` version, so such
  [`sdm()`](https://venpopov.com/bmm/dev/reference/sdm.md) fits need no
  rerun. These three and
  [`m3()`](https://venpopov.com/bmm/dev/reference/m3.md) also accept an
  unambiguous abbreviation, such as `version = "f"` for `"full"`
  ([\#467](https://github.com/popov-lab/bmm/issues/467)).
- [`brms::combine_models()`](https://paulbuerkner.com/brms/reference/combine_models.html)
  now merges a fit with a refit made by
  [`update()`](https://rdrr.io/r/stats/update.html),
  e.g. `update(fit, seed = 2)` to rerun chains that failed. Before, it
  stopped with *“Models 1 and 2 have different formulas”*. Both fits
  must come from the same bmm version, so rerun
  [`update()`](https://rdrr.io/r/stats/update.html) refits made with an
  earlier version
  ([\#464](https://github.com/popov-lab/bmm/issues/464)).
- Loading bmm no longer breaks printing a message condition, such as one
  caught with `tryCatch(message("hi"), message = identity)`. Printing it
  failed with *argument 1 (type ‘list’) cannot be handled by ‘cat’*
  ([\#481](https://github.com/popov-lab/bmm/issues/481)).
- [`adjust_ezdm_accuracy()`](https://venpopov.com/bmm/dev/reference/adjust_ezdm_accuracy.md)
  adjusts one cell at a time. Passing vectors failed with an unrelated R
  error; it now stops with a message that points to
  [`ezdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezdm_summary_stats.md),
  which handles grouped data. The function remains deprecated
  ([\#409](https://github.com/popov-lab/bmm/issues/409)).
- Fix
  [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md)
  for the RT models silently producing a misleading plot with
  `negative_rt = TRUE`: brms forwarded the argument to
  [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
  (signed predicted RTs) while the observed response times stayed
  unsigned, so the plot looked like severe misfit.
  [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md)
  now checks the `"signed_rt"` observable (with a message) so both
  halves are signed, and errors for models without signed RTs
  ([\#401](https://github.com/popov-lab/bmm/issues/401)).
- Remove the unreachable `dv` argument of the internal **ezdm**
  `posterior_predict` functions and its documentation.
  `posterior_predict(fit, dv = "var_rt")` silently returned `mean_rt`:
  brms forwards
  [`posterior_predict()`](https://mc-stan.org/rstantools/reference/posterior_predict.html)
  dots to
  [`prepare_predictions()`](https://paulbuerkner.com/brms/reference/prepare_predictions.html)
  only, never to the family’s prediction function, so `dv` was dropped
  without a warning and has never worked. Use
  `pp_check(fit, resp_var = ...)` instead
  ([\#401](https://github.com/popov-lab/bmm/issues/401)).
- Fix `rezdm(version = "4par")` crashing (recycling errors) when some
  but not all simulated cells produced fewer than 2 responses at the
  upper boundary — the upper-boundary branch did not subset its moments
  and non-decision time by the affected cells, while the lower-boundary
  branch did. The bug was invisible whenever every cell shared the same
  parameters (the unindexed vectors are then constant), and is reachable
  through
  [`rezdm()`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md)
  directly; fixing it is a prerequisite for the multi-observable
  [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md),
  which calls
  [`rezdm()`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md) with
  per-draw posterior parameters
  ([\#401](https://github.com/popov-lab/bmm/issues/401)).
- Fix the grouped plot type auto-selected by `pp_check(group = )`
  (e.g. `dens_overlay_grouped`) being silently dropped when `type` was
  not supplied, so that brms fell back to the ungrouped type and
  bayesplot warned about an unrecognized `group` argument.

#### Deprecated functions and arguments

- [`parameters()`](https://venpopov.com/bmm/dev/reference/parameters.md)
  is deprecated and will be removed in bmm 1.6.0. Use
  [`parameter_info()`](https://venpopov.com/bmm/dev/reference/parameter_info.md)
  instead: it takes the same arguments and returns the same table. Until
  then
  [`parameters()`](https://venpopov.com/bmm/dev/reference/parameters.md)
  keeps working and warns. The **parameters** package exports a function
  of the same name, so with both packages attached,
  [`parameters()`](https://venpopov.com/bmm/dev/reference/parameters.md)
  calls the function from whichever package is attached last
  ([\#474](https://github.com/popov-lab/bmm/issues/474)).
- [`supported_models()`](https://venpopov.com/bmm/dev/reference/supported_models.md)
  is deprecated and will be removed in bmm 1.6.0. Use
  [`bmm_models()`](https://venpopov.com/bmm/dev/reference/bmm_models.md)
  instead. It takes no arguments and returns the model names, which
  print as the grouped list. `supported_models(print_call = FALSE)`
  becomes
  [`bmm_models()`](https://venpopov.com/bmm/dev/reference/bmm_models.md).
  Until then
  [`supported_models()`](https://venpopov.com/bmm/dev/reference/supported_models.md)
  keeps working and warns. The **insight** and **parameters** packages
  export a function of the same name, so with bmm and either of them
  attached,
  [`supported_models()`](https://venpopov.com/bmm/dev/reference/supported_models.md)
  calls the one attached last
  ([\#481](https://github.com/popov-lab/bmm/issues/481)).

#### Documentation

- [`?conditional_effects.bmmfit`](https://venpopov.com/bmm/dev/reference/conditional_effects.bmmfit.md)
  now says that `se__` is the spread of the draws on the scale `brms` or
  bmm summarises them on, so with a link other than identity it can sit
  on a different scale than `estimate__`. Use `lower__` and `upper__`
  for uncertainty on the scale you asked for. A new section covers
  models with a multinomial family
  ([\#512](https://github.com/popov-lab/bmm/issues/512)).
- New online
  [article](https://venpopov.com/bmm/dev/articles/bmm_hypothesis_testing.html)
  on testing hypotheses and comparing models: testing effects on a
  parameter with
  [`hypothesis()`](https://paulbuerkner.com/brms/reference/hypothesis.brmsfit.html),
  comparing a model with and without a predictor, and comparing
  different models fitted to the same data, with leave-one-out
  cross-validation and Bayes factors
  ([\#308](https://github.com/popov-lab/bmm/issues/308)).
- [`?ddm`](https://venpopov.com/bmm/dev/reference/ddm.md),
  [`?ezdm`](https://venpopov.com/bmm/dev/reference/ezdm.md) and
  [`?cswald`](https://venpopov.com/bmm/dev/reference/cswald.md) now give
  the scale of `zr`:
  [`ddm()`](https://venpopov.com/bmm/dev/reference/ddm.md) and
  `cswald(version = "crisk")` fix it at 0 on its logit scale, an
  unbiased 0.5, and
  [`?ddm`](https://venpopov.com/bmm/dev/reference/ddm.md) explains why
  response-coded data need `zr` estimated.
  [`?cswald`](https://venpopov.com/bmm/dev/reference/cswald.md) says
  that `drift` has a log link in `"simple"` and an identity link in
  `"crisk"`, and that the `"simple"` `bound` is half the boundary
  separation.
  [`?ezdm_summary_stats`](https://venpopov.com/bmm/dev/reference/ezdm_summary_stats.md)
  says that `method = "robust"` gives larger drift and smaller boundary
  estimates than `"mixture"`
  ([\#540](https://github.com/popov-lab/bmm/issues/540)).

#### Other changes

- [`ezdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezdm_summary_stats.md)
  and
  [`flag_contaminant_rts()`](https://venpopov.com/bmm/dev/reference/flag_contaminant_rts.md)
  now run up to 500 EM iterations (`maxit`) instead of 100. Cells with
  almost no contaminants can need more than 100; they fell back to
  robust moments in
  [`ezdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezdm_summary_stats.md)
  and to `NA` probabilities in
  [`flag_contaminant_rts()`](https://venpopov.com/bmm/dev/reference/flag_contaminant_rts.md),
  which a filter such as `contam_prob <= 0.5` drops entirely. Such cells
  now get mixture-based values, so summary statistics and flags from
  earlier runs can differ for them. The warning now says when the EM
  stopped at `maxit`. Pass `maxit = 100` to reproduce earlier results
  ([\#540](https://github.com/popov-lab/bmm/issues/540)).
- [`bmm_models()`](https://venpopov.com/bmm/dev/reference/bmm_models.md)
  (formerly
  [`supported_models()`](https://venpopov.com/bmm/dev/reference/supported_models.md))
  now lists the models under four task groups (continuous reproduction;
  categorical recall and n-AFC decisions; detection, recognition and
  confidence judgments; choices and response times), one line per model
  with its constructor and full name. The argument lists are gone from
  the printout; `?modelname` has them
  ([\#440](https://github.com/popov-lab/bmm/issues/440)).
- The home page of the website and the README now start from your task
  and list the models for each one, with links to the matching articles.
  The lists are generated from the package, so they stay current as
  models are added
  ([\#440](https://github.com/popov-lab/bmm/issues/440)).
- New [Get started](https://venpopov.com/bmm/articles/bmm.html) page on
  the website: install and check your machine with
  [`bmm_setup()`](https://venpopov.com/bmm/dev/reference/bmm_setup.md),
  find the model for your task, including a table of the signal
  detection models by response format and noise distribution, and fit a
  first model to `broeder_schuetz_2009_e3` step by step
  ([\#440](https://github.com/popov-lab/bmm/issues/440)).
- The model lists on the Get started page are now tables with one row
  per model version: the data columns each version needs, by argument,
  and the parameters it estimates
  ([\#467](https://github.com/popov-lab/bmm/issues/467)).
- For developers: the model file written by
  [`use_model_template()`](https://venpopov.com/bmm/dev/reference/use_model_template.md)
  now follows the package’s current conventions. `document()` runs on it
  without warnings, the new model passes the website reference check,
  its default priors include `sd`, and with `custom_family = TRUE`
  [`posterior_epred()`](https://mc-stan.org/rstantools/reference/posterior_epred.html)
  works once the generated stubs are filled in. The file header lists
  the registries and test fixtures a new model must also update
  ([\#490](https://github.com/popov-lab/bmm/issues/490)).
- The **cswald** likelihood now evaluates all observations in one call
  instead of one at a time. This makes fitting faster, improves the
  accuracy of the gradients the sampler uses, and adds support for
  within-chain parallelization: `bmm(..., threads = 2)` now works for
  **cswald** as it does for **sdm**. The posterior is unchanged
  ([\#387](https://github.com/popov-lab/bmm/issues/387)).

## bmm 1.3.2

CRAN release: 2026-09-16

#### Changes to default priors

- Recalibrated the default priors for the **m3** activation parameters
  (`a`, `c`) so that the `simple` and `softmax` choice rules imply a
  comparable, broad prior-predictive range of average performance, and
  so that the `softmax` defaults place equal prior means on general
  (`a`) and context (`c`) activation — centering the implied `c - a`
  prior at zero for fair comparisons under cell-means coding. The
  mis-scaled `normal(0, 2)` effect prior on `c` is replaced by the
  shared `normal(0, 0.5)`. Because the `simple` rule requires `c > a` to
  predict accurate recall, its defaults remain asymmetric; direct
  comparisons of context and general activation should use the `softmax`
  choice rule ([\#364](https://github.com/popov-lab/bmm/issues/364)).

#### New features

- The **sdm** model now supports within-chain parallelization via the
  `threads` argument (e.g. `bmm(..., threads = 2)`), reducing fitting
  time by up to ~45% in benchmarks
  ([\#374](https://github.com/popov-lab/bmm/issues/374)).
- Add `softplus` as an opt-in link function for positively-bounded
  parameters, as an alternative to the default `log` link.
  `softplus(x) = log(1 + exp(x))` keeps parameters positive while
  growing linearly for large values, avoiding the numerical blow-up of
  [`exp()`](https://rdrr.io/r/base/Log.html) and giving predictor
  effects an additive (rather than multiplicative) interpretation on the
  natural scale. Enable it per parameter via the model’s `links` list,
  e.g. `m3(...)$links <- list(c = "softplus", a = "softplus")` or
  `ddm(rt, response, links = list(bound = "softplus"))`
  ([\#363](https://github.com/popov-lab/bmm/issues/363)).

#### Bug fixes

- Fix initial values being set in two places, where the `init` returned
  by
  [`configure_model()`](https://venpopov.com/bmm/dev/reference/configure_model.md)
  was silently overwritten by
  [`create_initfun()`](https://venpopov.com/bmm/dev/reference/create_initfun.md).
  This caused the **m3** model’s intended `init = 0` (needed for stable
  sampling with the `simple` choice rule and an `identity` link) to be
  lost, and left dead `init` code in the **sdm** model.
  [`create_initfun()`](https://venpopov.com/bmm/dev/reference/create_initfun.md)
  is now the single source of truth for initial values, with
  model-specific behaviour expressed through S3 methods
  ([\#375](https://github.com/popov-lab/bmm/issues/375)).
- Fix `.pwald()` returning `NaN`/`-Inf` in the upper tail of the
  shifted-Wald survival function, which propagated to
  [`dcswald()`](https://venpopov.com/bmm/dev/reference/cswald_dist.md)
  (and therefore `log_lik`/`posterior_predict`) for the **cswald** model
  at extreme reaction times. The R-side survival now uses the stable
  `log_diff_exp` form already used by the Stan likelihood
  (`swald_lccdf`)
  ([\#376](https://github.com/popov-lab/bmm/issues/376)).
- Fix [`print()`](https://rdrr.io/r/base/print.html) for model summaries
  selecting regression-coefficient rows by an unanchored substring
  match, so a parameter such as `a` could pull in rows of another
  parameter like `kappa` (e.g. in the **imm** model). Rows are now
  matched on the exact parameter prefix. This also fixes a crash when
  only a single coefficient row is shown
  ([\#379](https://github.com/popov-lab/bmm/issues/379),
  [\#369](https://github.com/popov-lab/bmm/issues/369)).
- [`create_initfun()`](https://venpopov.com/bmm/dev/reference/create_initfun.md)
  now matches Stan parameters to model parameters with a word-boundary
  regex (`(^|_)param(_|$)`) instead of a substring match, preventing
  collisions in models with short parameter names (e.g. `s`, `c`, `a`)
  that are substrings of longer ones (`sim`, `correct`, `activation`);
  the longest (most specific) match is selected when several apply
  ([\#354](https://github.com/popov-lab/bmm/issues/354),
  [\#355](https://github.com/popov-lab/bmm/issues/355)).
- [`create_initfun()`](https://venpopov.com/bmm/dev/reference/create_initfun.md)
  now resolves initialization terms from `nlpars` when a model parameter
  is not a distributional parameter, so models built as non-linear brms
  formulas (e.g. native-multinomial models whose parameters live in
  `bterms$nlpars`) no longer error with
  `no applicable method for 'has_intercept' applied to an object of class "NULL"`
  ([\#362](https://github.com/popov-lab/bmm/issues/362)).
- The **sdm** model now emits its serial likelihood under
  `threading(n, force = TRUE)`, matching the unsliced Stan code brms
  generates in that case. Previously the threaded chunk was emitted and
  the model failed to compile.
- [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) now warns
  when a predictor in the formula shares its name with both a predicted
  parameter and a column in the data. Such a predictor was silently
  treated as a non-linear term (emitted via
  [`nlf()`](https://paulbuerkner.com/brms/reference/brmsformula-helpers.html)
  instead of
  [`lf()`](https://paulbuerkner.com/brms/reference/brmsformula-helpers.html)),
  changing the likelihood without any error. Short parameter names (`c`,
  `a`, `s`, `b`) collide naturally with condition codes or columns like
  `accuracy`/`stimulus`
  ([\#378](https://github.com/popov-lab/bmm/issues/378)).

#### Other changes

- Added an internal consistency check in
  [`configure_prior()`](https://venpopov.com/bmm/dev/reference/configure_prior.md):
  if a model’s `fixed_parameters` includes a parameter that its
  [`configure_model()`](https://venpopov.com/bmm/dev/reference/configure_model.md)
  never wires into the formula (neither a dpar nor an nlpar), bmm now
  fails with a clear model-definition error instead of letting a
  malformed `b_Intercept ~ constant()` prior reach
  [`brm()`](https://paulbuerkner.com/brms/reference/brm.html). This is a
  safety net for model development; it cannot be reached through the
  normal [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md)
  interface, where an unrecognized parameter is already caught earlier
  by
  [`check_formula()`](https://venpopov.com/bmm/dev/reference/check_formula.md)
  ([\#377](https://github.com/popov-lab/bmm/issues/377)).
- `print.bmmodel()` now also displays the required response variables
  (one per line, annotated with the expected coding — e.g. radians in
  \[-pi, pi\] for the circular models, seconds and 0/1 responses for the
  trial-wise RT models) and the default parameter links, answering “what
  does my data frame need to look like?” directly at the console
  ([\#392](https://github.com/popov-lab/bmm/issues/392)).
- The package maintainer contact is now Gidon T. Frischkorn, and the
  repository URLs point to `https://github.com/popov-lab/bmm`.

#### Developer-facing changes

- **[`use_model_template()`](https://venpopov.com/bmm/dev/reference/use_model_template.md)
  now scaffolds the current model-specification patterns.** It generates
  a flat `.{model}_defaults` block for unversioned models (like `ddm`)
  or, with the new `versions` argument, a `.{model}_version_table` block
  for versioned models (like `cswald`). The generated constructor spells
  out every field of the model object inline (referencing the
  defaults/version table for `parameters`, `links`, `fixed_parameters`,
  `default_priors`, and `init_ranges`), and versioned aliases validate
  `version` with [`match.arg()`](https://rdrr.io/r/base/match.arg.html)
  ([\#350](https://github.com/popov-lab/bmm/issues/350)).
- **Removed the unused `void_mu` field** from all model definitions and
  the template. It was assigned but never read anywhere — response-mean
  suppression is already handled via `fixed_parameters` and the family’s
  `dpars` ([\#350](https://github.com/popov-lab/bmm/issues/350)).

## bmm 1.3.1

CRAN release: 2026-06-05

#### Bug fixes

- Fix `swald_lccdf()` returning incorrect log-survival probability when
  response time equals non-decision time in the **cswald** model.
  Previously returned `-Inf` instead of `0` (log of survival = 1)
  ([\#348](https://github.com/popov-lab/bmm/issues/348)).

#### Other changes

- The **ddm** model supports both `cmdstanr` and `rstan` backends.
  Previously, `cmdstanr` was required.

## bmm 1.3.0

CRAN release: 2026-03-30

#### New models

- Add the **Diffusion Decision Model** (`ddm`) for speeded
  decision-making tasks with trial-level RT and response data. The model
  estimates drift rate, boundary separation, non-decision time, and
  (optionally) relative starting point. Includes distribution functions
  [`dddm()`](https://venpopov.com/bmm/dev/reference/ddm_dist.md) and
  [`rddm()`](https://venpopov.com/bmm/dev/reference/ddm_dist.md)
  ([\#280](https://github.com/popov-lab/bmm/issues/280)).
- Add the **EZ-Diffusion Model** (`ezdm`) for speeded decision-making
  tasks. The model estimates drift rate, boundary separation, and
  non-decision time from aggregated summary statistics (mean RT,
  variance of RT, accuracy) using the closed-form equations derived by
  Wagenmakers et al. (2007). Supports both 3-parameter (symmetric
  starting point) and 4-parameter (asymmetric starting point) versions
  based on Srivastava et al. (2016). Implements Bayesian hierarchical
  estimation following Chavez & Vandekerckhove (2025). Includes
  distribution functions
  [`dezdm()`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md) and
  [`rezdm()`](https://venpopov.com/bmm/dev/reference/ezdm_dist.md)
  ([\#281](https://github.com/popov-lab/bmm/issues/281)).
- Add the **Censored Shifted Wald Model** (`cswald`) for choice reaction
  time tasks with two response boundaries. The model estimates drift
  rate, boundary separation, and non-decision time from trial-level RT
  and response data. Implements two versions: **simple** (treats errors
  as censored correct responses, appropriate for high-accuracy tasks)
  and **crisk** (competing risks version with separate accumulators for
  each response, suitable for balanced accuracy). Includes distribution
  functions
  [`dcswald()`](https://venpopov.com/bmm/dev/reference/cswald_dist.md),
  [`pcswald()`](https://venpopov.com/bmm/dev/reference/cswald_dist.md),
  [`qcswald()`](https://venpopov.com/bmm/dev/reference/cswald_dist.md),
  and
  [`rcswald()`](https://venpopov.com/bmm/dev/reference/cswald_dist.md).
  Thanks to [@GidonFrischkorn](https://github.com/GidonFrischkorn)

#### New features

- New S3 method **conditional_effects()** for `bmmfit` objects. Provides
  an intuitive interface for visualizing predictor effects on model
  parameters, with automatic routing between distributional and
  non-linear parameters, inverse link transformations to show parameters
  on their natural scale (`scale = "native"`), softmax handling for
  mixture3p weight parameters, and filtering of internal model variables
  ([\#203](https://github.com/popov-lab/bmm/issues/203)).
- New S3 methods for **emmeans** support on `bmmfit` objects. Users can
  now call `emmeans(fit, ~ condition, dpar = "kappa")` for any bmmodel
  ([\#323](https://github.com/popov-lab/bmm/issues/323)).
- New **pp_check()** method for multinomial models (e.g., `m3`). Since
  [`brms::pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html)
  does not support the multinomial family, `bmm` now provides a custom
  method that compares observed and predicted response proportions in
  the `ppc_bars` style from `bayesplot`. The method supports faceting by
  experimental conditions via `group`, configurable credible intervals
  via `probs`, and population-level predictions via `re_formula = NA`.
  For non-multinomial models,
  [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md)
  delegates to
  [`brms::pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html)
  and auto-selects the grouped plot variant when `group` is specified
  ([\#324](https://github.com/popov-lab/bmm/issues/324)).
- New function **parameters()** lists all parameters of a `bmmodel` or
  `bmmfit` object with descriptions, link functions, and fixed values
  ([\#329](https://github.com/popov-lab/bmm/issues/329)).
- New function **extract_stan_blocks()** extracts individual program
  blocks (functions, data, parameters, etc.) from compiled Stan code
  ([\#286](https://github.com/popov-lab/bmm/issues/286)).
- New function **extract_parameter_dimensions()** extracts parameter
  names, dimensions, and types from a Stan parameters block.
- New functions **ezdm_summary_stats()** and **adjust_ezdm_accuracy()**
  to compute and pre-process summary statistics from trial-level RT data
  for the EZ-Diffusion Model
  ([\#291](https://github.com/popov-lab/bmm/issues/291)).
- New functions **flag_contaminant_rts()** and
  **validate_fast_guesses()** for trial-level contamination detection in
  RT data. Identifies fast guesses and attention lapses using mixture
  modeling and provides Bayesian validation of fast guess assumptions
  ([\#307](https://github.com/popov-lab/bmm/issues/307)).
- New function **create_initfun()** creates initialization functions for
  models that benefit from or require initial values for MCMC sampling
  ([\#285](https://github.com/popov-lab/bmm/issues/285)).

#### Documentation

- New online
  [article](https://venpopov.com/bmm/dev/articles/bmm_ddm.html) to
  accompany the **ddm** model
- New online
  [article](https://venpopov.com/bmm/dev/articles/bmm_ezdm.html) to
  accompany the **ezdm** model
- New online
  [article](https://venpopov.com/bmm/dev/articles/bmm_cswald.html) to
  accompany the **cswald** model
- New online
  [article](https://venpopov.com/bmm/dev/articles/bmm_rt_contamination.html)
  on pre-processing and contamination detection for reaction time data

#### Other changes

- Improved **rm3()** random generation function for the M3 model
  ([\#279](https://github.com/popov-lab/bmm/issues/279)).
- Removed magrittr dependency; replaced `%>%` with the native pipe `|>`
  ([\#341](https://github.com/popov-lab/bmm/issues/341)).
- Minimum R version is now 4.1.0.

## bmm 1.2.0

CRAN release: 2025-07-24

#### New models

- Add the Memory Measurement Model (Oberauer & Lewandowsky, 2019) and
  its generalization as the Multinomial Measurement Model for
  categorical decision tasks as new model class **m3** with three
  versions: simple span (**ss**), complex span (**cs**), and **custom**.
  For details, see the
  [article](https://venpopov.com/bmm/articles/bmm_m3.html) on the `bmm`
  website ([\#237](https://github.com/popov-lab/bmm/issues/237)). Thanks
  to [@GidonFrischkorn](https://github.com/GidonFrischkorn) and
  [@chenyu-psy](https://github.com/chenyu-psy)

#### New features

- Updates to the `bmf2bf` S3 methods for more flexible translation of
  `bmmformulas` into `brmsformulas`
  ([\#227](https://github.com/popov-lab/bmm/issues/227)).
- New function **apply_links** adds link functions to all non-linear
  formulas in a **bmmformula** object.
- New example data set **oberauer_lewandowsky_2019_e1** for exploring
  the **m3** model.
- The `file_refit` argument of the `bmm` function now accepts character
  strings like `brms`. A warning is given when “on_change” is specified,
  as this is not currently implemented for `bmmodels`
  ([\#228](https://github.com/popov-lab/bmm/issues/228)). (The warning
  was removed and “on_change” implemented in the development version,
  see [\#411](https://github.com/popov-lab/bmm/issues/411).)
- New function **rejection_sampling**

#### Bug fixes

- Fix conflict in setting default priors when model parameters were
  transformed in a non-linear formula
  ([\#232](https://github.com/popov-lab/bmm/issues/232)).
- Allow a NULL formula (`formula(NULL)`) to be added to a bmmformula for
  consistentcy with brms
  ([\#264](https://github.com/popov-lab/bmm/issues/264))
- Improve error messages when attempting to construct bmmformulas
  without a left-hand-side variable

#### Documentation

- Add documentation to the [continuous reproduction
  task](https://venpopov.com/bmm/articles/bmm_vwm_crt.html) article for
  pre-processing half-circular stimulus spaces when using `bmmodels` of
  the `circular` model class
  ([\#229](https://github.com/popov-lab/bmm/issues/229),
  [\#233](https://github.com/popov-lab/bmm/issues/233)).
- New online [article](https://venpopov.com/bmm/articles/bmm_m3.html) to
  accompany the m3 model

#### Other changes

- vectorize [`k2sd()`](https://venpopov.com/bmm/dev/reference/k2sd.md)
  function for improved performance
- various internal refactorings
  ([\#246](https://github.com/popov-lab/bmm/issues/246),
  [\#242](https://github.com/popov-lab/bmm/issues/242))
- dplyr, magrittr and tidyr dependencies are now optional
  ([\#240](https://github.com/popov-lab/bmm/issues/240))
- new contributor - Chenyun Li (chenyu-psy) for his work on the m3 model

## bmm 1.0.0

First version of the package on published on CRAN!

#### New features

- you can now specify to save the **bmmfit** object generated by
  **bmm()** to a file with the **file** argument, similarly to
  **brms::brm()** ([\#190](https://github.com/popov-lab/bmm/issues/190))
- the parameterization of the **imm** was adapted to accurately reflect
  the model as implemented by Oberauer et al. (2017)
- prepare package for CRAN submission

#### Bug fixes

- fix incorrect specification of default priors when only an interaction
  is specified ([\#201](https://github.com/popov-lab/bmm/issues/201))
- the random generation function for the **mixture3p** and **imm**
  returned incorrect samples for some rare parameter combinations, this
  has now been fixed, so that the functions now return correct samples
  for all parameter combinations.

#### Deprecated functions and arguments

- BREAKING CHANGE: the arguments for the distribution functions of the
  **mixture2p** and **mixture3p** model have been change to match the
  snake_case coding scheme. Instead of **pMem** and **pNT** these are
  now **p_mem** and **p_nt**. The old names are deprecated and are no
  longer supported

## bmm 0.5.1

#### Bug fixes

- fix the display of the model call in the summary method for bmm models

## bmm 0.5.0

#### New features

- add a **summary()** method for **bmmfit** objects
  ([\#144](https://github.com/popov-lab/bmm/issues/144))
- add a global option **bmm.summary_backend** to control the backend
  used for the **summary()** method (choices are *“bmm”* and *“brms”*)
- function **restructure()** now allows to apply methods introduced in
  newer **bmm** versions to **bmmfit** objects created by older **bmm**
  versions
- you can now specify any model parameter to be a constant by using an
  equal sign in the **bmmformula**
  ([\#142](https://github.com/popov-lab/bmm/issues/142))
- you can now choose to estimate parameters that are fixed to a constant
  by default for all models
  ([\#145](https://github.com/popov-lab/bmm/issues/145))
- default priors for all models are now specified via the
  **configure_prior()** S3 method
  ([\#145](https://github.com/popov-lab/bmm/issues/145))
- **cmdstanr** will be used as the default backend for **brms** if the
  user has it installed
  ([\#145](https://github.com/popov-lab/bmm/issues/145))
- various updates to the documentation and data sets

#### Documentation

- two new online articles that [introduce the **bmmformula**
  syntax](https://venpopov.com/bmm/articles/bmm_bmmformula.html) and
  explain [how to extract information from
  **bmmodels**](https://venpopov.com/bmm/articles/bmm_extract_info.html)
  such as the generated Stan code and Stan data for each model

#### Bug fixes

- fix a bug preventing the **sort_data** check from being executed
  ([\#72](https://github.com/popov-lab/bmm/issues/72))
- fix bugs with the **summary()** function not displaying implicit
  parameters ([\#152](https://github.com/popov-lab/bmm/issues/152)) and
  not working properly with some hierarchical designs
  ([\#173](https://github.com/popov-lab/bmm/issues/173))
- fix a bug in which the **sort_data** check occurred in cases where it
  shouldn’t ([\#158](https://github.com/popov-lab/bmm/issues/158))

#### Deprecated functions and arguments

- BREAKING CHANGE: remove **get_model_prior(), get_stancode() and
  get_standata()**. Due to [recent
  changes](https://github.com/paul-buerkner/brms/pull/1604) in *brms*
  version 2.21.0, you can now use the *brms* functions
  **default_prior**, **stancode** and **standata** directly with *bmm*
  models.
- the function **fit_model()** is deprecated in favor of **bmm()** and
  will be removed in a future version
  ([\#163](https://github.com/popov-lab/bmm/issues/163))
- the argument **setsize** for the **mixture3p** and **IMM** models is
  now called **set_size** for consistency. The old argument name is
  deprecated and will be removed in a future version
  ([\#163](https://github.com/popov-lab/bmm/issues/163))
- the distributions functions for the imm model are renamed from
  **dIMM**, **pIMM**, **rIMM** and **qIMM** to **dimm**, **pimm**,
  **rimm** and **qimm**
  ([\#163](https://github.com/popov-lab/bmm/issues/163))
- the argument parallel for the **bmm()** function is deprecated and
  will be removed in a future version. Use **cores** instead, as for
  **brms::brm()** ([\#163](https://github.com/popov-lab/bmm/issues/163))
- the models **IMMfull()**, **IMMabc()** and **IMMbsc()** are now called
  via **imm()**, **imm(version = “abc”)** or **imm(version = “bsc”)**.
  The old names are deprecated and will be removed in a future version
  ([\#163](https://github.com/popov-lab/bmm/issues/163))
- the **sdmSimple()** model is now called **sdm()**. The old name is
  deprecated and will be removed in a future version
  ([\#163](https://github.com/popov-lab/bmm/issues/163))

#### Other changes

- **bmm** now requires the at least version 2.21.0 of **brms**.

## bmm 0.4.0

#### New features

- add a check for the **sdmSimple** model if the data is sorted by
  predictors. This leads to much faster sampling. The user can control
  the default behavior with the **sort_data** argument
  ([\#72](https://github.com/popov-lab/bmm/issues/72))
- the **mixture3p** and **IMM** models now require that the intercept
  must be suppressed when set size is used as a predictor
  ([\#96](https://github.com/popov-lab/bmm/issues/96)).
- add postprocessing methods for **sdmSimple** to allow the use of
  **pp_check()**, **conditional_effects** and **bridgesampling** with
  the model ([\#30](https://github.com/popov-lab/bmm/issues/30))
- add informed default priors for all models. You can always use the
  **get_model_prior()** function to see the default priors for a model
- add a new function **set_default_prior** for developers, which allows
  them to more easily set default priors on new models regardless of the
  user-specified formula
- you can now specify variables for models via regular expressions
  rather than character vectors
  ([\#102](https://github.com/popov-lab/bmm/issues/102))
- you can now view and set all **bmm** global options via
  **bmm_options()**. See **?bmm_options** for more information
- add a start-up message upon loading the package

#### Bug fixes

- fix a bug in the **mixture3p** and **IMM** models which caused an
  error when intercept was not suppressed and set size was used as
  predictor
- **update()** now works properly with **bmmfit** objects
  ([\#95](https://github.com/popov-lab/bmm/issues/95))
- fix a bug in the **sort_data** check which caused an error when using
  grouped covariance structure in random effects across different
  parameters

#### Other changes

- **brms** is now loaded automatically when loading **bmm** with
  **library(bmm)**

## bmm 0.3.0

#### New features

- BREAKING CHANGE: The **fit_model** function now requires a
  **bmmformula** to be passed. The syntax of the **bmmformula** or its
  short form **bmf** is equal to specifying a **brmsformula**. However,
  as of this version the **bmmformula** only specifies how parameters of
  a **bmmodel** change across experimental conditions or continuous
  predictors. The response variables that the model is fit to now have
  to be specified when the model is defined using **model = bmmodel()**.
  ([\#79](https://github.com/popov-lab/bmm/issues/79))
- BREAKING CHANGE: The **non_target** and **spaPos** variables for the
  **mixture3p** and **IMM** models were relabeled to **nt_features** and
  **nt_distances** for consistency. This is also to communicate that
  distance is not limited to spatial distance but distances on any
  feature dimensions of the retrieval cues. Currently, still only a
  single generalization gradient for the cue features is possible.
- This release includes reference fits for all implemented models to
  ensure that future changes to the package do not compromise the
  included models and change the results that their implementations
  produce.
- The **check_formula** methods have been adapted to match the new
  **bmmformula** syntax. It now evaluates if formulas have been
  specified using the **bmmformula** function, if formulas for all
  parameters of a **bmmodel** have been specified and warns the user
  that only a fixed intercept will be estimated if no formula for one of
  the parameters was provided. Additionally, **check_formula** throws an
  error should formulas be provided that do not match a parameter of the
  called **bmmodel** unless they are part of a non-linear
  transformation.
- You can now specify formulas for internally fixed parameters such as
  **mu** in all visual working memory models. This allows you to predict
  if there is response bias in the data. If a formula is not provided
  for **mu**, the model will assume that the mean of the response
  distribution is fixed to zero.
- there is now an option **bmm.silent** that allows to suppress messages
- the baseline activation **b** was removed from the **IMM** models, as
  this is internally fixed to zero for scaling and as of now cannot be
  predicted by independent variables because the model would be
  unidentifiable.
- the arguments used to fit the **bmmodel** are now accessible in the
  **bmmfit** object via the `fit$bmm$fit_args` list.
- add class(‘bmmfit’) to the object returned from fit_model() allowing
  for more flexible postprocessing of the underlying **brmsfit** object.
  The object is now of class(‘bmmfit’, ‘brmsfit’)
- changes to column names of datasets **zhang_luck_2008** and
  **oberauer_lin_2017** to make them more consistent

#### Bug Fixes

- an error with the treatment of distances in the **IMMfull** and the
  **IMMbsc** has been corrected. This versions ensures that only
  positive distances can be passed to any of the two models.
- removed a warning regarding the scaling of the distances in the
  **IMMfull** and the **IMMbsc** that was specific only for circular
  distances.

#### Documentation

- All articles have been update to the new **bmmformula** syntax.

## bmm 0.2.2

#### Bug Fixes

- fixed a bug where passing a character vector or negative values to
  set_size argument of visual working memory models caused an error or
  incorrect behavior
  ([\#97](https://github.com/popov-lab/bmm/issues/97))

## bmm 0.2.1

#### Bug Fixes

- Minor change to sdmSimple Stan helper functions to avoid a harmless
  warning message in the Stan output

## bmm 0.2.0

#### New features

- New model available - The Signal Discrimination Model by
  Oberauer (2023) for visual working memory continuous reproduction
  tasks. See ?sdmSimple. The current version does not take into account
  non-target activation
- Add ability to extract information about the default priors in **bmm**
  models with **get_model_prior()**
  ([\#53](https://github.com/popov-lab/bmm/issues/53))
- Add ability to generate stan code and stan data for each model with
  **get_model_stancode()** and **get_model_standata()**
  ([\#81](https://github.com/popov-lab/bmm/issues/81))
- BREAKING CHANGE: Add distribution functions for likelihood
  (e.g. **dIMM()**) and random variate generation **rIMM()**) for all
  models in the package. Remove deprecated **gen_3p_data()** and
  **gen_imm_data()** functions
  ([\#69](https://github.com/popov-lab/bmm/issues/69))
- Two new data sets are available: **zhang_luck_2008** and
  **oberauer_lin_2017**
  ([\#22](https://github.com/popov-lab/bmm/issues/22))

#### Documentation

- Website for the development version of the package is now available at
  <https://venpopov.com/bmm/dev/>
  ([\#18](https://github.com/popov-lab/bmm/issues/18))
- Add articles for each model to the website at
  <https://venpopov.com/bmm/dev/articles/>
- Add a detailed developer’s guide to the website at
  <https://venpopov.com/bmm/dev/dev-notes>
  ([\#21](https://github.com/popov-lab/bmm/issues/21))
- Improve README with more detailed information about the package’s
  goals and its models
  ([\#21](https://github.com/popov-lab/bmm/issues/21))

#### Other changes

- Save **bmm** package version in the **brmsfit** object for
  reproducibility - e.g. `fit$version$bmm`
  ([\#88](https://github.com/popov-lab/bmm/issues/88))

## bmm 0.1.1

#### New features

- BREAKING CHANGE: Improve user interface to fit_model() ensures package
  stability and future development. Model specific arguments are now
  passed to the model functions as named arguments
  (e.g. **mixture3p(non_targets, setsize)**). This allows for a more
  flexible and intuitive way to specify model arguments. Passing model
  specific arguments directly to the **fit_model()** function is now
  deprecated ([\#43](https://github.com/popov-lab/bmm/issues/43)).
- Add information about each model such as domain, task, name, version,
  citation, requirements and parameters
  ([\#42](https://github.com/popov-lab/bmm/issues/42))
- Add ability to generate a template file for adding new models to the
  package with **use_model_template()** (for developers)
  ([\#39](https://github.com/popov-lab/bmm/issues/39))

#### Other changes

- Improve documentation of model functions. You can now get help on each
  model by typing **?model_name** into your console. For example,
  calling the information on the full version of the Interference
  Measurement Model would look like this: **?IMMfull**

## bmm 0.1.0

A major restructuring of the package to support stable and generalizable
development of future models
([\#41](https://github.com/popov-lab/bmm/issues/41)).

#### New Features

- Refactor the **fit_model()** function to be generic and independent of
  the model being fit
  ([\#20](https://github.com/popov-lab/bmm/issues/20))
- Transform models to be S3 objects.
  ([\#41](https://github.com/popov-lab/bmm/issues/41)).
- View currently supported models with new function
  **supported_models()**. Currently supported models are:
  **mixture2p()**, **mixture3p()**, **IMMabc()**, **IMMbsc()**,
  **IMMfull()**
- Add S3 methods for checking the data, formula, model and priors
  ([\#41](https://github.com/popov-lab/bmm/issues/41))
- Add distribution functions for the Signal Discrimination Model. See
  **?SDM** for usage
  ([\#27](https://github.com/popov-lab/bmm/issues/27))
- Add **softmax** and **softmaxinv** functions

#### Bug Fixes

- Change default prior on log(kappa) to Normal(2,1) for the
  **mixture3p()** model
  ([\#15](https://github.com/popov-lab/bmm/issues/15))

#### Other changes

- BREAKING CHANGE: deprecate **model_type** argument in **fit_model()**.
  Models must now be specified with S3 functions passed to argument
  **model** rather than model names as strings passed to argument
  **model_type** ([\#41](https://github.com/popov-lab/bmm/issues/41))
- Add extensive unit testing

## bmm 0.0.1

- Initial release version
