# EZ Circular Diffusion Model

EZ Circular Diffusion Model

## Usage

``` r
ezcdm(
  mean_angle,
  var_angle,
  mean_rt,
  var_rt,
  n_trials,
  links = NULL,
  version = c("3par", "4par"),
  ...
)
```

## Arguments

- mean_angle:

  The name of the variable coding the circular mean of the response
  angles (in radians) in the data. Circular means coded on \[0,
  \\2\pi\\) are wrapped to \\(-\pi, \pi\]\\, the range of the circular
  means that `posterior_predict()` and
  [`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md)
  simulate.

- var_angle:

  The name of the variable coding the circular variance of the response
  angles (one minus the mean resultant length, in \[0, 1\]) in the data.

- mean_rt:

  The name of the variable coding the mean reaction time in seconds in
  the data.

- var_rt:

  The name of the variable coding the variance of the reaction times in
  seconds^2 in the data.

- n_trials:

  The name of the variable coding the number of trials that was used to
  calculate the aggregated statistics: whole numbers, at least 3.

- links:

  A named list of links for the parameters, e.g.
  `links = list(bound = "softplus")`. For the positive parameters
  (`drift`, `bound`, `ndt`), "softplus" is available as an alternative
  to the default "log" link that grows linearly for large values and
  avoids the numerical blow-up of
  [`exp()`](https://rdrr.io/r/base/Log.html). The drift angle
  `driftangle` has an identity link on the radian scale. Coding the
  responses as deviations from the target keeps it near 0, far from the
  wrap-around at \\\pm\pi\\; for data centered near \\\pm\pi\\,
  `links = list(driftangle = "tan_half")` keeps the angle in \\(-\pi,
  \pi\]\\. A name that is not a parameter of the model is an error (a
  close misspelling is read as the parameter, with a warning), and a
  link that allows values the default link excludes (e.g. "identity" for
  a positive parameter) is a warning.

- version:

  A character label for the version of the model. The three-parameter
  version (`version = "3par"`, default) fixes the drift angle
  `driftangle` to 0, i.e. responses centered on the target; the
  four-parameter version (`version = "4par"`) estimates it. A formula
  for `driftangle` (e.g. `driftangle ~ 1`) with version "3par" switches
  the model to version "4par", with a message, so that the fit, its
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`update()`](https://rdrr.io/r/stats/update.html) carry the version
  that was estimated.

- ...:

  used internally for testing, ignore it

## Value

An object of class `bmmodel`

## Details

- **Domain:** Decision making

- **Task:** Choices and response times

- **Name:** EZ Circular Diffusion Model

- **Citation:**

  - Qarehdaghi, H., & Amani Rad, J. (2024). EZ-CDM: Fast, simple,
    robust, and accurate estimation of circular diffusion model
    parameters. Psychonomic Bulletin & Review, 31(5), 2058-2091.
    https://doi.org/10.3758/s13423-024-02483-7

  - Smith, P. L. (2016). Diffusion theory of decision making in
    continuous report. Psychological Review, 123(4), 425-451.
    https://doi.org/10.1037/rev0000023

- **Version:** 3par

- **Requirements:**

  Provide aggregated statistics for each subject and condition that
  model parameters should vary over:

&nbsp;

- Circular mean of the response angles (mean_angle) in radians

- Circular variance of the response angles (var_angle), one minus the
  mean resultant length

- Mean reaction time (mean_rt) in seconds

- Variance of the reaction times (var_rt) in seconds^2

- Total number of trials used to calculate the aggregated statistics
  (n_trials), at least 3

&nbsp;

- **Parameters:**

  - `drift`: Drift rate = Length of the drift vector, the average speed
    of evidence accumulation

  - `driftangle`: Drift angle = Direction of the drift vector in
    radians, the average response bias relative to the target

  - `bound`: Boundary = Radius of the circular decision boundary that
    the accumulated evidence has to reach

  - `ndt`: Non-decision time = Additional time required beyond the
    evidence accumulation process

- **Fixed parameters:**

  - `mu` = 0

  - `driftangle` = 0

- **Default parameter links:**

  - drift = log; driftangle = identity; bound = log; ndt = log

- **Default priors:**

  - `drift`:

    - `main`: normal(0.5, 1)

    - `effects`: normal(0, 0.5)

    - `sd`: exponential(2)

  - `driftangle`:

    - `main`: normal(0, 1)

    - `effects`: normal(0, 0.5)

    - `sd`: exponential(2)

  - `bound`:

    - `main`: normal(0.5, 1)

    - `effects`: normal(0, 0.5)

    - `sd`: exponential(2)

  - `ndt`:

    - `main`: normal(-1.5, 0.5)

    - `effects`: normal(0, 0.3)

    - `sd`: exponential(2)

  The default version "3par" fixes the drift angle `driftangle` to 0;
  version "4par" estimates it.

  The within-trial noise of the two-dimensional diffusion is fixed to
  \\\sigma = 1\\, which sets the scale of the model. Unlike
  [`ezdm()`](https://venpopov.com/bmm/dev/reference/ezdm.md), `ezcdm()`
  therefore has no diffusion constant `s`. With time in seconds, `bound`
  is in evidence units, that is in units of the noise, and `drift` in
  evidence units per second. `bound` is the radius of the circular
  decision boundary, not a separation between two boundaries as in
  [`ezdm()`](https://venpopov.com/bmm/dev/reference/ezdm.md), so the
  `bound` estimates of the two models are not comparable.

  The response angle of the circular diffusion model follows a von Mises
  distribution with mean `driftangle` and concentration `bound * drift`,
  independent of the decision time. The likelihood of the angle
  summaries is therefore exact for any number of trials, while the
  variance of the reaction times enters through a Gamma approximation
  matched to the first two moments of the sample variance of the
  right-skewed decision times, and the mean reaction time through a
  normal approximation conditional on the variance that keeps the exact
  covariance of the two statistics (see
  [ezcdm_dist](https://venpopov.com/bmm/dev/reference/ezcdm_dist.md)).
  Angles should be coded relative to the target, so that a drift angle
  of 0 means responses centered on the target;
  [`ezcdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezcdm_summary_stats.md)
  computes all five summaries from trial-level data and does this with
  its `target` argument.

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
30 trials are not checked. With drift rate and boundary between 0.5 and
4.5, the range that Qarehdaghi and Amani Rad (2024, p. 2066) simulated,
the model implies a standard deviation of at least 12.8% of the mean for
a non-decision time of 0.3 s and of at least 8.4% for 0.5 s, so check
such rows for errors in the summaries first.

## Examples

``` r
if (FALSE) { # \dontrun{
# simulate summary statistics for 20 subjects whose drift rate and boundary
# vary around known population values (drift = 2, bound = 1.5)
set.seed(123)
n_subjects <- 20
sim_data <- rezcdm(
  n = n_subjects, n_trials = 100,
  drift = exp(rnorm(n_subjects, log(2), 0.2)),
  bound = exp(rnorm(n_subjects, log(1.5), 0.2)),
  ndt = 0.3
)
sim_data$id <- seq_len(n_subjects)

model <- ezcdm(
  mean_angle = "mean_angle", var_angle = "var_angle",
  mean_rt = "mean_rt", var_rt = "var_rt", n_trials = "n_trials"
)

formula <- bmf(
  drift ~ 1 + (1 | id),
  bound ~ 1 + (1 | id),
  ndt ~ 1
)

fit <- bmm(
  formula = formula,
  data = sim_data,
  model = model,
  backend = "cmdstanr",
  cores = 4,
  chains = 4
)

summary(fit)

# drift, bound and ndt have log links
exp(brms::fixef(fit)[c("drift_Intercept", "bound_Intercept", "ndt_Intercept"), "Estimate"])
} # }
```
