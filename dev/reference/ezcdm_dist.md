# Distribution functions for the EZ Circular Diffusion Model (ezcdm)

Density and random generation functions for the EZ circular diffusion
model. The model operates on aggregated continuous-report data: the
circular mean and circular variance of the response angles, and the mean
and variance of the reaction times, computed over `n_trials` trials (see
[`ezcdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezcdm_summary_stats.md)).

## Usage

``` r
dezcdm(
  mean_angle,
  var_angle,
  mean_rt,
  var_rt,
  n_trials,
  drift,
  bound,
  ndt,
  driftangle = 0,
  log = FALSE
)

rezcdm(n, n_trials, drift, bound, ndt, driftangle = 0)
```

## Arguments

- mean_angle:

  Observed circular mean of the response angles, in radians.

- var_angle:

  Observed circular variance of the response angles (one minus the mean
  resultant length), in \\\[0, 1\]\\.

- mean_rt:

  Observed mean reaction time in seconds.

- var_rt:

  Observed variance of the reaction times in seconds^2 (denominator
  `n_trials - 1`).

- n_trials:

  Number of trials the summary statistics were computed from, a whole
  number larger than 2.

- drift:

  Drift rate, the length of the drift vector (positive).

- bound:

  Boundary, the radius of the circular decision boundary (positive).

- ndt:

  Non-decision time in seconds (positive).

- driftangle:

  Drift angle, the direction of the drift vector in radians (default 0).

- log:

  Logical; if `TRUE`, values are returned on the log scale.
  `log = FALSE` can overflow to `Inf` for cells with many trials or
  concentrated angles, because the angle term is an unnormalised
  likelihood (see Details); use `log = TRUE` for those.

- n:

  Number of sets of summary statistics to generate.

## Value

`dezcdm` gives the likelihood (or, with `log = TRUE`, the
log-likelihood) of the observed summary statistics, and `rezcdm` returns
a `data.frame` with `n` rows and columns `mean_angle`, `var_angle`,
`mean_rt`, `var_rt` and `n_trials`.

## Details

The model is the circular diffusion model of Smith (2016) without
across-trial variability, with the within-trial noise fixed at \\\sigma
= 1\\, as in Qarehdaghi and Amani Rad (2024); `drift` and `bound` are in
units of that noise. In their notation, \\v\\ is `drift`, \\a\\ is
`bound`, \\\theta_v\\ is `driftangle` and \\t_0\\ is `ndt`.

The response angle is independent of the decision time and follows a von
Mises distribution with mean \\\theta_v\\ and concentration \\\kappa = a
v\\. The mean cosine and mean sine of the angles are therefore
sufficient statistics, and the angle term of `dezcdm()` is the exact
log-likelihood of the `n_trials` angles expressed through them, \$\$n
\kappa (1 - \mathrm{var\\angle}) \cos(\mathrm{mean\\angle} - \theta_v) -
n \log I_0(\kappa),\$\$ up to the parameter-free constant \\-n
\log(2\pi)\\. This holds for unweighted angle summaries, as
[`ezcdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezcdm_summary_stats.md)
computes them with `method = "simple"` or `"robust"`. With
`method = "mixture"`, the angle summaries are weighted by the mixture
responsibilities and `n_trials` is an effective count, so the term is a
weighted pseudo-likelihood. It is the likelihood at the sufficient
statistic, not a normalised density of `(mean_angle, var_angle)`: it is
valid for posterior inference and for comparing `ezcdm` fits to the same
data, but not for comparisons with models of other data.

The reaction-time terms use the closed-form moments of the EZ approach:
with \\R = I_1(\kappa) / I_0(\kappa)\\, the mean decision time is \\(a /
v) R\\ and the variance is \\(a / v)^2 (R^2 - 1 + 2R/\kappa)\\; MRT is
`ndt` plus the mean decision time. The observed variance follows a Gamma
distribution matched to the exact mean and variance of the sample
variance of `n_trials` decision times, VRT and \\W = \kappa_4 / n +
2\\\mathrm{VRT}^2 / (n - 1)\\, that is \\\mathrm{Gamma}(\mathrm{VRT}^2 /
W, \mathrm{VRT} / W)\\. Given the observed variance, the observed mean
reaction time is normal, \$\$\mathrm{mean\\rt} \mid \mathrm{var\\rt}
\sim N\left(\mathrm{MRT} + \frac{\kappa_3 / n}{W} (\mathrm{var\\rt} -
\mathrm{VRT}), \sqrt{\mathrm{VRT} / n - (\kappa_3 / n)^2 /
W}\right),\$\$ so that the variance VRT / `n_trials` of the mean and its
covariance \\\kappa_3 / n\\ with the sample variance are exact.
\\\kappa_3\\ and \\\kappa_4\\ are the third and fourth cumulants of the
decision time, \$\$\kappa_3 = (a / v)^3 \left(2R^3 +
\frac{6R^2}{\kappa} + R\left(\frac{8}{\kappa^2} - 2\right) -
\frac{4}{\kappa}\right),\$\$ \$\$\kappa_4 = (a / v)^4 \left(6R^4 +
\frac{24R^3}{\kappa} + R^2\left(\frac{44}{\kappa^2} - 8\right) +
R\left(\frac{48}{\kappa^3} - \frac{20}{\kappa}\right) + 2 -
\frac{24}{\kappa^2}\right).\$\$ Decision times are right-skewed
(kurtosis 3 + \\\kappa_4 / \mathrm{VRT}^2\\ lies between 3 and 8.5), so
the EZ form that assumes normal reaction times (Chávez De la Peña &
Vandekerckhove, 2025), independent normal and scaled chi-square
\\\mathrm{Gamma}((n - 1)/2, (n - 1)/(2\\\mathrm{VRT}))\\ terms,
understates the sampling variance of `var_rt` by a factor of up to 3.75
and ignores the correlation of the two statistics (up to about 0.69);
the terms above reduce to it when \\\kappa_3 = \kappa_4 = 0\\.

`rezcdm()` draws `n_trials` exact von Mises angles per replicate and
summarises them, draws `var_rt` from the moment-matched Gamma
distribution and then `mean_rt` from the conditional normal, so it
simulates the same distribution that `dezcdm()` evaluates. Simulated
`mean_rt` is not truncated at `ndt`; values below it occur only at the
smallest trial counts, in at most about 0.2% of replicates at
`n_trials = 3`. That share is largest at small \\\kappa\\ and falls to
zero by \\\kappa = 5\\.

## Vector arguments

- `r*(n, ...)` returns exactly `n` draws: a vector, or a data frame or
  matrix with `n` rows. Every per-observation argument (a parameter, a
  stimulus, a number of trials) is recycled to length `n` with
  [`rep_len()`](https://rdrr.io/r/base/rep.html), as in
  [`stats::rnorm()`](https://rdrr.io/r/stats/Normal.html): draw `i` uses
  element `i`, and a matrix is read element by element; only a set of
  values per draw, such as `thresholds`, takes row `i` of a matrix (see
  below). A shorter vector is repeated, also when `n` is not a multiple
  of its length. Until bmm 1.6.0 at the earliest,
  [`rddm()`](https://venpopov.com/bmm/dev/reference/ddm_dist.md) with
  `n = 1` and parameter vectors still returns one draw per element, with
  a deprecation warning.

- `n` is a single number of at least 0. A fraction is truncated, as in
  [`stats::rnorm()`](https://rdrr.io/r/stats/Normal.html), and `n = 0`
  gives an empty vector, or a matrix or data frame with zero rows and
  the usual columns. Unlike
  [`stats::rnorm()`](https://rdrr.io/r/stats/Normal.html), which takes
  the length of a vector `n`, these functions stop on one;
  [`rddm()`](https://venpopov.com/bmm/dev/reference/ddm_dist.md) still
  takes its length, with a deprecation warning.

- `d*(x, ...)` returns one value per observation: as many as the longest
  of `x` (its rows, when the observations are rows of counts) and the
  per-observation arguments, the others recycled to that length. Value
  `i` is what the call on the `i`-th elements alone returns. A matrix in
  an argument that takes one number per observation, such as `x` or `d`,
  holds one observation per element, as in
  [`stats::dnorm()`](https://rdrr.io/r/stats/Normal.html). When `x` or
  any per-observation argument is empty, the result is empty, as in
  [`stats::dnorm()`](https://rdrr.io/r/stats/Normal.html). A `NULL`
  argument, such as a misspelt column of a data frame, counts as empty,
  except where the default is `NULL`, as for `criterion` or `kcrit`:
  there it means that the argument is not given. Where an observation is
  a vector of counts
  ([`dsdt_rating()`](https://venpopov.com/bmm/dev/reference/sdt_rating_dist.md),
  [`dsdt_dpsdt()`](https://venpopov.com/bmm/dev/reference/sdt_dpsdt_dist.md),
  [`dsdt_metad()`](https://venpopov.com/bmm/dev/reference/sdt_metad_dist.md),
  [`dsdt_ranking()`](https://venpopov.com/bmm/dev/reference/sdt_ranking_dist.md)
  and
  [`dsdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp_dist.md)),
  or the pair of `mean_rt` or `var_rt` values of
  `dezdm(version = "4par")`, a vector is always one observation: pass a
  matrix with zero rows for none, as an empty vector stops. An empty
  `kcrit` of
  [`dsdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp_dist.md)
  and
  [`rsdt_cdp()`](https://venpopov.com/bmm/dev/reference/sdt_cdp_dist.md)
  stops as well; `kcrit = NULL` gives the R/K model. Counts in a data
  frame, a tibble included, are read as the matrix of its rows, and so
  are `mean_rt` and `var_rt` of `dezdm(version = "4par")`.
  [`dsdm()`](https://venpopov.com/bmm/dev/reference/SDMdist.md) with a
  data frame `x` is the exception: it returns a data frame of the same
  shape, one density per cell, and cuts longer parameters to the number
  of cells.

- A set of values that describes one observation, such as the
  `thresholds` of the rating models or the item locations `mu` (and
  `dist`) of
  [`dmixture3p()`](https://venpopov.com/bmm/dev/reference/mixture3p_dist.md)
  and [`dimm()`](https://venpopov.com/bmm/dev/reference/IMMdist.md), is
  a vector when every observation shares it and a matrix with one row
  per observation otherwise: row `i` belongs to observation `i`, or to
  draw `i`. Item locations are padded with `NA` past each row's set
  size, and a data frame of them is read as the matrix of its rows. As
  for counts, an empty vector of them stops: pass a matrix with zero
  rows for no observations.

- Configuration arguments such as `version`, `dist` of the ranking
  models, `log`, `parametrization` and `n_new` are single values and are
  never recycled. An argument that a version does not use, such as `zr`
  of `dezdm(version = "3par")`, is ignored.

## References

Chávez De la Peña, A. F., & Vandekerckhove, J. (2025). An EZ Bayesian
hierarchical drift diffusion model for response time and accuracy.
Psychonomic Bulletin & Review, 32(6), 3067-3087.
https://doi.org/10.3758/s13423-025-02729-y

Qarehdaghi, H., & Amani Rad, J. (2024). EZ-CDM: Fast, simple, robust,
and accurate estimation of circular diffusion model parameters.
Psychonomic Bulletin & Review, 31(5), 2058-2091.
https://doi.org/10.3758/s13423-024-02483-7

Smith, P. L. (2016). Diffusion theory of decision making in continuous
report. Psychological Review, 123(4), 425-451.
https://doi.org/10.1037/rev0000023

## Examples

``` r
dezcdm(
  mean_angle = 0.1, var_angle = 0.2, mean_rt = 0.9, var_rt = 0.1,
  n_trials = 100, drift = 2, bound = 1.5, ndt = 0.3, log = TRUE
)
#> [1] 85.71223

# vectorised over observations
dezcdm(
  mean_angle = c(0.1, -0.2), var_angle = c(0.2, 0.3),
  mean_rt = c(0.9, 1), var_rt = c(0.1, 0.12), n_trials = 100,
  drift = 2, bound = 1.5, ndt = 0.3, driftangle = 0.1, log = TRUE
)
#> [1] 86.91123 41.72199

# generate random summary statistics
rezcdm(n = 5, n_trials = 100, drift = 2, bound = 1.5, ndt = 0.3)
#>     mean_angle var_angle   mean_rt     var_rt n_trials
#> 1  0.034539981 0.2123550 0.8793107 0.09648204      100
#> 2  0.056292976 0.1965001 0.9197126 0.13594476      100
#> 3 -0.110000250 0.1629807 0.8643642 0.08763276      100
#> 4  0.058272131 0.1597094 0.9261620 0.10560305      100
#> 5  0.008316639 0.2036874 0.9053997 0.12532282      100
```
