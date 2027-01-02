# EZ-Diffusion Model

EZ-Diffusion Model

## Usage

``` r
ezdm(
  mean_rt,
  var_rt,
  n_upper,
  n_trials,
  links = NULL,
  version = c("3par", "4par"),
  ...
)
```

## Arguments

- mean_rt:

  The names of the variable or variables (for 4par version) coding the
  mean reaction time in seconds in the data.

- var_rt:

  The names of the variable or variables (for 4par version) coding the
  variance of the reaction time in seconds in the data

- n_upper:

  The name of the variable coding the number of responses that hit the
  upper response threshold (typically the number of correct responses)
  in the data.

- n_trials:

  The name of the variable coding the number of trials that was used to
  calculated the aggregated statistics.

- links:

  A named list of links for the parameters, e.g.
  `links = list(bound = "softplus")`. For positive parameters (e.g.
  `bound`, `ndt`), "softplus" is available as an alternative to the
  default "log" link that grows linearly for large values and avoids the
  numerical blow-up of [`exp()`](https://rdrr.io/r/base/Log.html). A
  name that is not a parameter of the model is an error, and a link that
  allows values the default link excludes (e.g. "identity" for a
  positive parameter) is a warning.

- version:

  A character label for the version of the model. There is a
  three-parameter version (version = "3par") of the `ezdm` that fixes
  the relative starting point `zr` to 0.5, and a four parameter version
  (version = "4par"), that allows to freely estimate the starting point.

- ...:

  used internally for testing, ignore it

## Value

An object of class `bmmodel`

## Details

- **Domain:** Decision making

- **Task:** Choices and response times

- **Name:** EZ-Diffusion Model

- **Citation:**

  - Wagenmakers, E.-J., Van Der Maas, H. L. J., & Grasman, R. P. P. P.
    (2007). An EZ-diffusion model for response time and accuracy.
    Psychonomic Bulletin & Review, 14(1), 3-22.
    https://doi.org/10.3758/BF03194023

  - Chávez De la Peña, A. F., & Vandekerckhove, J. (2025). An EZ
    Bayesian hierarchical drift diffusion model for response time and
    accuracy. Psychonomic Bulletin & Review, 32(6), 3067-3087.
    https://doi.org/10.3758/s13423-025-02729-y

- **Version:** 4par

- **Requirements:**

  Provide aggregated statistics for each subject and condition that
  model parameters should vary over:

&nbsp;

- Mean reaction times (mean_rt) in seconds

- Variance of reaction times (var_rt) in seconds

- Number of responses to the upper decision threshold (n_upper)

- Total number of trials used to calculate aggregated statistics
  (n_trials)

&nbsp;

- **Parameters:**

  - `drift`: Drift rate = Average rate of evidence accumulation of the
    decision processes

  - `bound`: Boundary separation = Distance between the decision
    boundaries that need to be reached

  - `ndt`: Non-decision time = Additional time required beyond the
    evidence accumulation process

  - `zr`: Relative starting point = Starting point as a proportion of
    the boundary separation, measured from the lower boundary (0.5 =
    unbiased, \> 0.5 = biased towards the upper response).

  - `s`: The diffusion constant, that is the standard deviation of the
    Gaussian noise during sampling

- **Fixed parameters:**

  - `s` = 0

  - `mu` = 0

- **Default parameter links:**

  - drift = identity; bound = log; ndt = log; zr = logit; s = log

- **Default priors:**

  - `drift`:

    - `main`: normal(0,2)

    - `effects`: normal(0,0.5)

    - `sd`: exponential(1)

  - `bound`:

    - `main`: normal(0.25,0.4)

    - `effects`: normal(0,0.5)

    - `sd`: exponential(2)

  - `ndt`:

    - `main`: normal(-1.5,0.5)

    - `effects`: normal(0,0.3)

    - `sd`: exponential(2)

  - `zr`:

    - `main`: normal(0,0.5)

    - `effects`: normal(0,0.3)

    - `sd`: exponential(2)

  - `s`:

    - `main`: normal(0,1)

    - `effects`: normal(0,0.3)

    - `sd`: exponential(2)

  The `main` priors of `drift` and `bound` changed in bmm 1.5.0. To keep
  the earlier ones, pass
  `brms::set_prior("cauchy(0,1)", class = "Intercept", dpar = "drift") + brms::set_prior("normal(0,0.5)", class = "Intercept", dpar = "bound")`
  as `prior` to
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md), with
  `class = "b"` for a parameter that has one predictor and no intercept
  (`drift ~ 0 + condition`). With further predictors and no intercept
  (`drift ~ 0 + condition + session`), call
  [`default_prior()`](https://venpopov.com/bmm/dev/reference/default_prior.bmmformula.md)
  with your formula, data and model, and give each row of `drift` and
  `bound` that shows the new prior the earlier one, as in
  `brms::set_prior("cauchy(0,1)", class = "b", coef = "conditionA", dpar = "drift")`.
  A fit made with an earlier version keeps these `main` priors, also
  when it is passed to [`update()`](https://rdrr.io/r/stats/update.html)
  or when its `fit$bmm$model` is reused in a new call to
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md); which
  coefficients take them follows the installed version, see
  [`default_prior()`](https://venpopov.com/bmm/dev/reference/default_prior.bmmformula.md).

  In version "4par", a boundary reached fewer than twice, or without RT
  summaries (`NA`), enters the model through the response counts only.
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) adds two
  columns to the data, `rt_used_upper` and `rt_used_lower`, which it
  sets to 0 for such a boundary and to 1 otherwise, and replaces the
  summaries of such a boundary with a placeholder the likelihood never
  reads. A 0 already in these columns is kept, so that
  [`update()`](https://rdrr.io/r/stats/update.html) does not read the
  placeholders in `fit$data` as data.

  `newdata` passed to `log_lik()`,
  [`predict()`](https://rdrr.io/r/stats/predict.html) or
  `posterior_predict()` needs these columns too. Rows of `fit$data` have
  them. For raw data, set both to 1: a boundary reached fewer than twice
  or with `NA` summaries is then still left out of the likelihood. brms
  functions that compare the response with predictions,
  `predictive_error()` and `residuals(method = "posterior_predict")`,
  read the placeholders as data in cells whose `rt_used_upper` is 0, so
  leave those cells out first, for example with
  `newdata = subset(fit$data, rt_used_upper == 1)`.

## Nearly constant reaction times

A row whose reaction times barely vary is read by the model as decisions
of a few milliseconds, so its mean reaction time fixes that row's
non-decision time almost exactly. With a random effect on `ndt`, the
sampler can then run at the maximum treedepth and fail to converge; at a
standard deviation of about 1% of the mean it ran at the maximum
treedepth in every fit we simulated.
[`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) warns when the
standard deviation of the reaction times is below 5% of their mean, a
limit that grows beyond 200 trials to 8% at 512 trials, because more
trials fix the non-decision time more tightly; summaries of fewer than
30 trials, or in version "4par" of fewer than 30 responses at a
boundary, are not checked. Check such rows for errors in the summaries
first.

## Examples

``` r
if (FALSE) { # \dontrun{
# Minimal parameter recovery example with 3-parameter EZDM

# Simulate data from known parameters
set.seed(123)
sim_data <- rezdm(
  n = 10,
  n_trials = 100,
  drift = 2,
  bound = 1.5,
  ndt = 0.3,
  version = "3par"
)

# Add subject ID
sim_data$id <- 1:10

# Specify model
model <- ezdm(
  mean_rt = "mean_rt",
  var_rt = "var_rt",
  n_upper = "n_upper",
  n_trials = "n_trials",
  version = "3par"
)

# Specify formula with random effects
formula <- bmf(
  drift ~ 1 + (1 | id),
  bound ~ 1 + (1 | id),
  ndt ~ 1
)

# Fit model (using cmdstanr backend)
fit <- bmm(
  formula = formula,
  data = sim_data,
  model = model,
  backend = "cmdstanr",
  cores = 4,
  chains = 4,
  iter = 2000,
  warmup = 1000
)

# Check parameter recovery
summary(fit)

# Extract population-level effects
# True values: drift = 2, bound = 1.5, ndt = 0.3
# drift has an identity link; bound and ndt have log links
fixed_effects <- brms::fixef(fit)
fixed_effects["drift_Intercept", "Estimate"]
exp(fixed_effects[c("bound_Intercept", "ndt_Intercept"), "Estimate"])
} # }
```
