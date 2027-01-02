# The EZ Circular Diffusion Model (EZ-CDM)

## 1 Introduction to the model

In continuous report tasks, participants reproduce a feature of a
stimulus on a circular scale, for example the orientation of a bar or
the color of a probed item on a color wheel. Most analyses of these
tasks use only the response error, the angular distance between the
reported and the true feature. Yet, a response always takes time, and
the time to respond carries information about the decision process that
produced the response. The EZ circular diffusion model (EZ-CDM)
implemented in `bmm` uses both: the distribution of response errors and
the distribution of response times.

### 1.1 The circular diffusion model

Smith (2016) proposed a diffusion model for continuous report that is
the two-dimensional counterpart of the diffusion model for two-choice
decisions. Evidence accumulates as a two-dimensional Wiener process that
starts at the center of a disk. The drift vector has a direction and a
length: its direction (the *drift angle*, \\\theta_v\\) reflects the
identity of the stimulus in memory, and its length (the *drift rate*,
\\v\\) the quality of that representation. The process moves in the
average direction of the drift vector but is perturbed by noise in both
dimensions. A response is made as soon as the process reaches the circle
bounding the disk. The radius of this circle (the *boundary*, \\a\\) is
the amount of evidence required for a response, and the angle at which
the process exits the disk is the reported feature. The response time is
the time to reach the boundary plus a *non-decision time*, \\t_0\\, for
encoding and motor processes (Smith 2016, 425–28; Qarehdaghi and Amani
Rad 2024, 2062–63). As in the two-choice diffusion model, the
within-trial noise is fixed to \\\sigma = 1\\ to identify the model
(Qarehdaghi and Amani Rad 2024, 2063). This sets the scale: with time in
seconds, the boundary is measured in units of the within-trial noise,
and the drift rate in these units per second.

Figure [1.1](#fig:cdm-illustration) shows a few simulated evidence
paths. Each path wanders from the center toward the boundary; the point
where it exits determines the response, and the length of the path in
time determines the decision time.

![Six simulated evidence paths of the circular diffusion model with
drift rate \$v = 1.5\$, drift angle \$\theta_v = 0\$ and boundary \$a =
1.8\$. The dashed circle is the decision boundary, filled points mark
where each path reached it (the response), and the arrow shows the
direction of the drift
vector.](bmm_ezcdm_files/figure-html/cdm-illustration-1.jpeg)

Figure 1.1: Six simulated evidence paths of the circular diffusion model
with drift rate \\v = 1.5\\, drift angle \\\theta_v = 0\\ and boundary
\\a = 1.8\\. The dashed circle is the decision boundary, filled points
mark where each path reached it (the response), and the arrow shows the
direction of the drift vector.

Two properties of this model make it attractive for continuous report.
First, the response angle follows a von Mises distribution centered on
the drift angle, with concentration equal to the product of boundary and
drift rate, \\\kappa = a \cdot v\\. The circular diffusion model thus
provides a process account of the von Mises distribution that
measurement models of continuous report typically assume, and it
decomposes precision into the quality of the evidence (\\v\\) and the
amount of evidence required (\\a\\) (Smith 2016, 427). Second, if the
only source of variability is the moment-to-moment noise within a trial,
decision times are independent of the reported angle (Smith 2016, 427).
Response times therefore carry the information that separates \\v\\ from
\\a\\: a precise report can come from high-quality evidence, which is
also fast, or from a cautious boundary, which is slow.

## 2 The EZ idea

Fitting the circular diffusion model to trial-level data requires
evaluating its joint density of angles and response times, an infinite
series that converges slowly for short decision times (Qarehdaghi and
Amani Rad 2024, 2067). Qarehdaghi and Amani Rad (2024) proposed an EZ
approach, analogous to the EZ-diffusion model for two-choice tasks
(Wagenmakers et al. 2007). It uses four summary statistics per
participant and condition: the circular mean and circular variance of
the response angles, and the mean and variance of the response times
(Qarehdaghi and Amani Rad 2024, Eq. 3). With \\\bar{C}\\ and \\\bar{S}\\
the mean cosine and mean sine of the \\n\\ response angles \\\theta_i\\
and \\t_i\\ the response times,

\\ \begin{aligned} MCA &= \operatorname{atan2}(\bar{S}, \bar{C}), & VCA
&= 1 - \sqrt{\bar{C}^2 + \bar{S}^2}, \\ MRT &=
\frac{1}{n}\sum\_{i=1}^{n} t_i, & VRT &= \text{variance of the } t_i.
\end{aligned} \\

The model predicts each of these statistics in closed form (Qarehdaghi
and Amani Rad 2024, 2065). With \\\kappa = a v\\ and \\I_0\\ and \\I_1\\
the modified Bessel functions of the first kind,

\\ \begin{aligned} MCA &= \theta_v, \\ 1 - VCA &=
\frac{I_1(\kappa)}{I_0(\kappa)} = R, \\ MRT &= t_0 + \frac{a}{v} R, \\
VRT &= \frac{a^2}{v^2}\left(R^2 - 1 + \frac{2R}{\kappa}\right).
\end{aligned} \\

The first equation says that the drift angle determines the average
response, and the second that the mean resultant length \\R\\, one minus
the circular variance, depends only on the product \\\kappa = av\\.
Response times add the ratio \\a/v\\: the mean decision time is \\(a/v)
R\\ and its variance is the square of \\a/v\\ times a function of
\\\kappa\\. Non-decision time shifts the mean response time but leaves
its variance unchanged. Because the four equations contain four
unknowns, they can be solved one after the other (Qarehdaghi and Amani
Rad 2024, Eq. 4): \\\theta_v\\ is the observed circular mean; \\\kappa\\
is the value for which \\I_1(\kappa)/I_0(\kappa)\\ equals the observed
\\R = 1 - VCA\\ (the paper uses an approximation followed by one
Newton-Raphson step); then

\\ v = \sqrt\[4\]{\frac{\kappa^2 R^2 + 2\kappa R - \kappa^2}{VRT}},
\qquad a = \frac{\kappa}{v}, \qquad t_0 = MRT - \frac{a}{v} R. \\

## 3 Bayesian EZ-CDM in `bmm`

The closed-form solution gives one set of point estimates per
participant and condition, and it ignores that the four statistics are
themselves noisy. Chávez De la Peña and Vandekerckhove (2025) addressed
this for the EZ-diffusion model: they treat the summary statistics as
data with known sampling distributions, which turns the EZ equations
into a likelihood that can be used in a hierarchical Bayesian model (see
the [EZ-diffusion
article](https://venpopov.com/bmm/articles/bmm_ezdm.html)). `bmm` takes
the same approach for the circular model. Parameters then get posterior
distributions, conditions and participants can share information through
a hierarchical model, and effects of experimental conditions can be
estimated with the `bmmformula` syntax.

The circular mean and circular variance of the angles enter the
likelihood exactly: under the model, they carry all the information that
the individual response angles contain about the drift angle and the
concentration \\\kappa = a \cdot v\\. For the mean and variance of the
response times, `bmm` uses sampling distributions whose expected values,
sampling variances and covariance are derived from the circular
diffusion model itself. These distributions take into account that
decision times are right-skewed, so the posterior uncertainty about
boundary and drift rate reflects how informative the response times
actually are. The technical details are documented in
[`?ezcdm_dist`](https://venpopov.com/bmm/dev/reference/ezcdm_dist.md).

## 4 Parametrization in `bmm`

### 4.1 Parameters and versions

The `ezcdm` model has four parameters, of which the three-parameter
version estimates three:

| Parameter | Description | Default link | `3par` | `4par` |
|----|----|----|----|----|
| `drift` | Drift rate (\\v\\), the length of the drift vector | log | estimated | estimated |
| `bound` | Boundary (\\a\\), the radius of the decision circle | log | estimated | estimated |
| `ndt` | Non-decision time (\\t_0\\) in seconds | log | estimated | estimated |
| `driftangle` | Drift angle (\\\theta_v\\) in radians, relative to the target | identity | fixed to 0 | estimated |

The three-parameter version (`version = "3par"`, the default) assumes
that responses are centered on the target. This fits data in which
responses scatter symmetrically around the true feature. The
four-parameter version (`version = "4par"`) estimates the drift angle,
for example to measure a systematic bias of responses toward a reference
orientation. If the formula contains a term for `driftangle`
(e.g. `driftangle ~ 1`) while the version is `"3par"`,
[`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) fits the
four-parameter version and says so in a message.

Note that `bound` is the radius of the circle, the distance from the
starting point to the boundary in every direction. In `ezdm`, `bound` is
the separation between two boundaries, so the boundary estimates of the
two models are not on the same scale.

### 4.2 Link functions

Drift rate, boundary and non-decision time are positive and use a log
link by default. The log link has a second advantage for this model. The
likelihood depends on drift rate and boundary only through their product
\\\kappa = av\\, identified by the angles, and their ratio \\a/v\\,
identified by the response times. On the log scale, both are sums and
differences of the linear predictors, \\\log\kappa = \log a + \log v\\
and \\\log(a/v) = \log a - \log v\\, so both identified combinations are
linear in the parameters the sampler works with. Effects on the log
scale are multiplicative on the natural scale. For each positive
parameter, a `softplus` link is available as an alternative, which grows
linearly for large values:

``` r

ezcdm(
  mean_angle = "mean_angle", var_angle = "var_angle",
  mean_rt = "mean_rt", var_rt = "var_rt", n_trials = "n_trials",
  links = list(drift = "softplus")
)
```

The drift angle uses the identity link. The likelihood is periodic in
\\\theta_v\\, so there is no range to constrain. The identity link keeps
effects additive in radians around 0 and keeps the gradient constant,
whereas the `tan_half` link that `brms` uses for the von Mises family
compresses the scale away from 0. Because the default prior for the
drift angle is centered on 0 with a standard deviation of 1 radian, the
prior density at \\\pm 2\pi\\ is \\2.7 \times 10^{-9}\\ times the
density at 0, which suppresses the additional modes of the likelihood at
these values. This works as long as the drift angle is near 0, which is
the case when angles are coded relative to the target. If responses are
biased far away from 0, recode the angles relative to a reference that
is close to the average response. Alternatively,
`links = list(driftangle = "tan_half")` keeps the drift angle within
\\(-\pi, \pi\]\\, at the cost of effects that are no longer additive in
radians.

### 4.3 Priors

The default priors are set on the link scale. For drift rate and
boundary, the `normal(0.5, 1)` intercept prior places 95% of the prior
mass between 0.23 and 11.7 on the natural scale; the non-decision time
prior `normal(-1.5, 0.5)` is the same as in `ezdm`. You can inspect the
priors for a given formula and dataset with
[`default_prior()`](https://venpopov.com/bmm/dev/reference/default_prior.bmmformula.md),
as shown in the worked example below, and replace them with the `prior`
argument of [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md).

## 5 Preparing data with `ezcdm_summary_stats()`

The `ezcdm` model works with aggregated data: one row per participant
and condition, containing the circular mean and circular variance of the
response angles (in radians), the mean and variance of the response
times (in seconds), and the number of trials. The function
[`ezcdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezcdm_summary_stats.md)
computes these statistics from trial-level data. It takes the response
angles, the response times and optionally the target angles. If targets
are provided, the statistics are computed on the response error,
`response - target`, so that a drift angle of 0 means responses centered
on the target. The argument `radians = FALSE` handles data coded in
degrees. The response-time variance uses the denominator \\n - 1\\,
which is what the likelihood assumes.

By default the function also handles contaminant trials
(`method = "mixture"`). This builds on the treatment of guesses by
Qarehdaghi and Amani Rad (2024, 2081–87): they separate guesses from the
decision process with a mixture of a uniform and a von Mises
distribution over the response angles, and then recover the
response-time moments of the decision process without a model for the
response times of guesses.
[`ezcdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezcdm_summary_stats.md)
instead fits one mixture jointly over response times and angles, in
which contaminant trials are uniform in time and uniform on the circle,
and computes all four statistics with each trial weighted by its
probability of being a clean trial. The mixture is used only if it
improves the BIC over a model without contaminants; otherwise the
function returns the plain statistics. Two alternatives are available.
`method = "robust"` replaces the mean and variance of the response times
by the median and \\(\mathrm{IQR}/1.349)^2\\, the robust EZ-CDM of
Qarehdaghi and Amani Rad (2024, Eq. 5); on clean data it overestimates
drift rate and underestimates boundary (Qarehdaghi and Amani Rad 2024,
2074). `method = "simple"` returns the plain statistics. The section on
limitations below says why contaminants matter for the circular
diffusion model in particular, and the [response time contamination
article](https://venpopov.com/bmm/articles/bmm_rt_contamination.html)
covers the options in more detail.

To illustrate, we simulate trial-level data from the circular diffusion
model for 24 participants, each completing 150 trials in each of two
conditions that differ in stimulus quality. Stimulus quality affects the
drift rate, while each participant has their own drift rate, boundary
and non-decision time. Response angles are drawn from the von Mises
distribution with concentration \\a \cdot v\\, and response times by
inverse-transform sampling from the response-time factor of the joint
density of angles and times (Qarehdaghi and Amani Rad 2024, Eq. 2 and
p. 2064), using the independence of angles and times. The response-time
sampler does not use `bmm`; click below to see its code.

Response-time sampler

``` r

# Decision times: inverse-transform sampling from the first-passage density
# g(t) = I0(a v) / a^2 * exp(-v^2 t / 2) * sum_i j_i / J1(j_i) * exp(-j_i^2 t / (2 a^2)),
# with j_i the zeros of the Bessel function J0, tabulated on a grid.
bessel_j0_zeros <- local({
  z <- (seq_len(200) - 0.25) * pi
  for (k in 1:5) z <- z + besselJ(z, 0) / besselJ(z, 1)
  z
})

rcdm_rt <- function(n, drift, bound, ndt, n_grid = 4000) {
  j <- bessel_j0_zeros
  v <- drift
  a <- bound
  # below t_min the density is < 1e-10 and the truncated series is unreliable
  s_min <- (-7 + sqrt(49 + 4 * v * a / sqrt(2))) / (2 * v)
  t_min <- s_min^2
  rate1 <- v^2 / 2 + j[1]^2 / (2 * a^2)
  log_I0 <- a * v + log(besselI(a * v, 0, expon.scaled = TRUE))
  t_max <- t_min + (log_I0 + log(j[1] / (a^2 * besselJ(j[1], 1) * rate1)) + 23) / rate1
  t <- seq(t_min, t_max, length.out = n_grid)
  terms <- exp(-outer(t, j^2 / (2 * a^2) + v^2 / 2) + log_I0)
  dens <- pmax(as.vector(terms %*% (j / besselJ(j, 1))) / a^2, 0)
  cdf <- c(0, cumsum((dens[-1] + dens[-n_grid]) / 2 * diff(t)))
  if (abs(cdf[n_grid] - 1) > 1e-3) stop("RT density does not integrate to 1")
  keep <- c(TRUE, diff(cdf) > 0)
  ndt + stats::approx(cdf[keep] / cdf[n_grid], t[keep], xout = stats::runif(n))$y
}
```

``` r

library(bmm)
library(dplyr)

set.seed(150)
n_subjects <- 24
n_trials <- 150

# population values on the log scale; subjects vary around them
pop <- list(drift = log(2), quality_effect = 0.4,
            bound = log(1.5), ndt = log(0.3))

subjects <- data.frame(
  id = factor(seq_len(n_subjects)),
  log_drift = rnorm(n_subjects, pop$drift, 0.3),
  log_bound = rnorm(n_subjects, pop$bound, 0.3),
  log_ndt = rnorm(n_subjects, pop$ndt, 0.2)
)

cells <- tidyr::expand_grid(subjects, quality = factor(c("low", "high"), levels = c("low", "high"))) |>
  mutate(
    drift = exp(log_drift + ifelse(quality == "high", pop$quality_effect, 0)),
    bound = exp(log_bound),
    ndt = exp(log_ndt)
  )

trials <- cells |>
  reframe(
    target = runif(n_trials, -180, 180),
    error = rad2deg(brms::rvon_mises(n_trials, mu = 0, kappa = bound * drift)),
    rt = rcdm_rt(n_trials, drift, bound, ndt),
    .by = c(id, quality)
  ) |>
  mutate(response = (target + error + 180) %% 360 - 180) |>
  select(id, quality, target, response, rt)

head(trials)
```

``` fansi
#> # A tibble: 6 × 5
#>   id    quality target response    rt
#>   <fct> <fct>    <dbl>    <dbl> <dbl>
#> 1 1     low       16.2     26.0  2.16
#> 2 1     low       26.4    -25.4  1.05
#> 3 1     low      -57.5    -36.6  3.31
#> 4 1     low      151.     154.   2.55
#> 5 1     low       58.3     54.8  2.62
#> 6 1     low     -123.     -80.2  3.80
```

The simulated responses and targets are in degrees on \\\[-180, 180)\\,
as they often come out of an experiment.
[`ezcdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezcdm_summary_stats.md)
aggregates them per participant and condition:

``` r

summary_data <- trials |>
  reframe(
    ezcdm_summary_stats(response, rt, target = target, radians = FALSE),
    .by = c(id, quality)
  )

head(summary_data)
```

``` fansi
#> # A tibble: 6 × 8
#>   id    quality mean_angle var_angle mean_rt var_rt n_trials contaminant_prop
#>   <fct> <fct>        <dbl>     <dbl>   <dbl>  <dbl>    <int>            <dbl>
#> 1 1     low         0.0986    0.144    2.56  1.11        150                0
#> 2 1     high       -0.0282    0.0701   1.83  0.380       150                0
#> 3 2     low        -0.0350    0.136    1.14  0.181       150                0
#> 4 2     high        0.0353    0.0896   0.896 0.0650      150                0
#> 5 3     low        -0.0690    0.163    1.46  0.285       150                0
#> 6 3     high        0.0587    0.0719   1.11  0.0913      150                0
```

Besides the four statistics and `n_trials`, the default
`method = "mixture"` returns a column `contaminant_prop` with the
estimated proportion of contaminant trials. When the mixture is applied,
`n_trials` is the effective number of clean trials, that is the sum of
the trial weights, rounded, and the model uses this count. When the
mixture does not clear the BIC gate, `contaminant_prop` is 0 and
`n_trials` is the number of trials. In the simulated data, which contain
no contaminants, the mixture was applied in 0 of the 48 cells.

## 6 Fitting the model with `bmm`

### 6.1 Specifying the model and formula

The model object links the columns of the aggregated data to the
statistics of the model:

``` r

model <- ezcdm(
  mean_angle = "mean_angle",
  var_angle = "var_angle",
  mean_rt = "mean_rt",
  var_rt = "var_rt",
  n_trials = "n_trials",
  version = "3par"
)
```

In the formula, drift rate varies with stimulus quality, and all three
parameters vary over participants:

``` r

model_formula <- bmf(
  drift ~ 1 + quality + (1 | id),
  bound ~ 1 + (1 | id),
  ndt ~ 1 + (1 | id)
)
```

The default priors for this formula are:

``` r

default_prior(model_formula, data = summary_data, model = model)
#>              prior     class        coef group resp       dpar nlpar   lb   ub
#>     exponential(2)        sd                id           bound       <NA> <NA>
#>     exponential(2)        sd   Intercept    id           bound       <NA> <NA>
#>     normal(0, 0.5)         b qualityhigh                 drift       <NA> <NA>
#>     exponential(2)        sd                id           drift       <NA> <NA>
#>     exponential(2)        sd   Intercept    id           drift       <NA> <NA>
#>     exponential(2)        sd                id             ndt       <NA> <NA>
#>     exponential(2)        sd   Intercept    id             ndt       <NA> <NA>
#>     exponential(2)        sd                             drift       <NA> <NA>
#>     normal(0, 0.5)         b                             drift       <NA> <NA>
#>     normal(0.5, 1) Intercept                             drift       <NA> <NA>
#>     exponential(2)        sd                             bound       <NA> <NA>
#>     normal(0.5, 1) Intercept                             bound       <NA> <NA>
#>     exponential(2)        sd                               ndt       <NA> <NA>
#>  normal(-1.5, 0.5) Intercept                               ndt       <NA> <NA>
#>        constant(0) Intercept                                         <NA> <NA>
#>        constant(0) Intercept                        driftangle       <NA> <NA>
#>  tag       source
#>      (vectorized)
#>      (vectorized)
#>      (vectorized)
#>      (vectorized)
#>      (vectorized)
#>      (vectorized)
#>      (vectorized)
#>              user
#>              user
#>              user
#>              user
#>              user
#>              user
#>              user
#>              user
#>              user
```

The two rows with the prior `constant(0)` are not estimated. The row
with an empty `dpar` fixes `mu`, a placeholder that `brms` needs for the
response, and the `driftangle` row fixes the drift angle to 0 in the
three-parameter version.

### 6.2 Fitting the model

``` r

fit <- bmm(
  formula = model_formula,
  data = summary_data,
  model = model,
  chains = 4,
  cores = 4,
  warmup = 1000,
  iter = 5000,
  thin = 4,
  control = list(adapt_delta = 0.95),
  seed = 2026,
  backend = "cmdstanr",
  file = "fits/bmmfit_ezcdm_vignette"
)
```

We run 4000 post-warmup iterations per chain, instead of the default
1000, and keep every fourth draw so that the saved fit stays small. When
participants contribute many trials, the chains for the group-level
intercepts are strongly autocorrelated, and we also increase
`adapt_delta` to 0.95. We checked these settings in a parameter recovery
study with trial-level data from a generator that does not use code from
`bmm`: response angles from `rvm()` and response times by inverse-CDF
sampling from the density `dcddm()`, both from the R package
[CircularDDM](https://CRAN.R-project.org/package=CircularDDM) (version
0.1.0). The study had 4 scenarios with 30 simulated participants each:
the three-parameter version with 200 trials, with two conditions of 150
trials and with 50 trials per participant, and the four-parameter
version with 200 trials. Each fit used 4 chains of 4000 draws and an
`adapt_delta` of 0.95. The study is described in the pull request that
added the model (popov-lab/bmm#524). Across its 4 scenarios, the fits
had a maximum \\\hat{R}\\ of 1.004, a minimum bulk effective sample size
of 1070 and 0 divergent transitions. Before interpreting the fit, we
check the convergence diagnostics across all parameters:

``` r

draws_summary <- posterior::summarise_draws(
  posterior::as_draws_array(fit), "rhat", "ess_bulk", "ess_tail"
)
#> Loading required namespace: rstan
draws_summary <- draws_summary[is.finite(draws_summary$rhat), ]
nuts <- brms::nuts_params(fit)

data.frame(
  max_rhat = max(draws_summary$rhat),
  min_ess_bulk = min(draws_summary$ess_bulk),
  min_ess_tail = min(draws_summary$ess_tail),
  divergences = sum(nuts$Value[nuts$Parameter == "divergent__"])
)
#>   max_rhat min_ess_bulk min_ess_tail divergences
#> 1  1.00277     2151.756     2763.289           0
```

### 6.3 Inspecting results

``` r

summary(fit)
```

``` fansi
  Model: ezcdm(mean_angle = "mean_angle",
               var_angle = "var_angle",
               mean_rt = "mean_rt",
               var_rt = "var_rt",
               n_trials = "n_trials",
               version = "3par") 
  Links: drift = log; driftangle = identity; bound = log; ndt = log 
Formula: drift ~ 1 + quality + (1 | id)
         driftangle = 0
         bound ~ 1 + (1 | id)
         ndt ~ 1 + (1 | id) 
   Data: summary_data (Number of observations: 48)
  Draws: 4 chains, each with iter = 5000; warmup = 1000; thin = 4;
         total post-warmup draws = 4000

Multilevel Hyperparameters:
~id (Number of levels: 24) 
                    Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
sd(drift_Intercept)     0.30      0.05     0.22     0.41 1.00     2600     3482
sd(bound_Intercept)     0.37      0.06     0.28     0.50 1.00     2954     3330
sd(ndt_Intercept)       0.20      0.04     0.14     0.29 1.00     3682     3728

Regression Coefficients:
                  Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
drift_Intercept       0.67      0.06     0.55     0.80 1.00     2152     2763
bound_Intercept       0.47      0.08     0.32     0.62 1.00     2348     2828
ndt_Intercept        -1.23      0.05    -1.33    -1.13 1.00     3261     3712
drift_qualityhigh     0.41      0.01     0.39     0.44 1.00     3774     3646

Constant Parameters:
                         Value
driftangle_Intercept      0.00

Draws were sampled using sample(hmc). For each parameter, Bulk_ESS
and Tail_ESS are effective sample size measures, and Rhat is the potential
scale reduction factor on split chains (at convergence, Rhat = 1).
```

All parameters are estimated on the log scale. The effect of stimulus
quality on the log drift rate is 0.41, 95% CrI \[0.39, 0.44\]
(generating value 0.4), which means that drift rates in the high-quality
condition are 1.51 times those in the low-quality condition.
Back-transformed to the natural scale, the group-level boundary is 1.60,
95% CrI \[1.37, 1.87\] (generating value 1.5) and the group-level
non-decision time is 0.292, 95% CrI \[0.264, 0.322\] s (generating value
0.3 s). Figure [6.1](#fig:condition-plot) shows the posterior
distributions of the group-level drift rate in both conditions on the
natural scale.

``` r

library(ggplot2)
library(tidybayes)

draws <- posterior::as_draws_df(fit)
drift_draws <- data.frame(
  quality = rep(c("low", "high"), each = nrow(draws)),
  drift = c(
    exp(draws$b_drift_Intercept),
    exp(draws$b_drift_Intercept + draws$b_drift_qualityhigh)
  )
)
true_drift <- data.frame(
  quality = c("low", "high"),
  drift = exp(pop$drift + c(0, pop$quality_effect))
)

ggplot(drift_draws, aes(x = drift, y = quality)) +
  stat_halfeye(fill = "steelblue", alpha = 0.7) +
  geom_point(data = true_drift, color = "red", shape = 18, size = 4) +
  labs(x = "Drift rate (v)", y = "Stimulus quality") +
  theme_minimal()
```

![Posterior distributions of the group-level drift rate in the two
stimulus-quality conditions, back-transformed to the natural scale. Red
diamonds mark the generating population
values.](bmm_ezcdm_files/figure-html/condition-plot-1.jpeg)

Figure 6.1: Posterior distributions of the group-level drift rate in the
two stimulus-quality conditions, back-transformed to the natural scale.
Red diamonds mark the generating population values.

The condition effect can also be tested with
[`brms::hypothesis()`](https://paulbuerkner.com/brms/reference/hypothesis.brmsfit.html):

``` r

brms::hypothesis(fit, "drift_qualityhigh > 0")
#> Hypothesis Tests for class b:
#>                Hypothesis Estimate Est.Error CI.Lower CI.Upper Evid.Ratio
#> 1 (drift_qualityhigh) > 0     0.41      0.01     0.39     0.44        Inf
#>   Post.Prob Star
#> 1         1    *
#> ---
#> 'CI': 90%-CI for one-sided and 95%-CI for two-sided hypotheses.
#> '*': For one-sided hypotheses, the posterior probability exceeds 95%;
#> for two-sided hypotheses, the value tested against lies outside the 95%-CI.
#> Posterior probabilities of point hypotheses assume equal prior probabilities.
```

### 6.4 Posterior predictive check

A posterior predictive check compares the observed summary statistics
with statistics generated from the fitted model. The `resp_var` argument
of
[`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md)
selects the statistic, and `resp_var = "all"` shows all four in one
figure, drawn from the same simulations (`pp_check_vars(fit)` lists the
available checks):

``` r

pp_check(fit, resp_var = "all", ndraws = 100)
```

![Posterior predictive checks of the four summary statistics. Each panel
shows the distribution of the observed statistic across
participant-by-condition cells (dark line) and of 100 simulated
replications (light lines).](bmm_ezcdm_files/figure-html/ppc-1.jpeg)

Figure 6.2: Posterior predictive checks of the four summary statistics.
Each panel shows the distribution of the observed statistic across
participant-by-condition cells (dark line) and of 100 simulated
replications (light lines).

The density overlays pool the cells. To check each cell against its own
prediction, we call
[`pp_simulate()`](https://venpopov.com/bmm/dev/reference/pp_observables.md),
the simulator that
[`pp_check()`](https://venpopov.com/bmm/dev/reference/pp_check.bmmfit.md)
uses internally. It is a function for model developers rather than a
user-level interface, and it returns the simulated statistics as
matrices with one row per posterior draw and one column per cell:

``` r

prep <- brms::prepare_predictions(fit, ndraws = 1000)
simulated <- pp_simulate(fit$bmm$model, prep)
statistics <- c("mean_angle", "var_angle", "mean_rt", "var_rt")

ppc_coverage <- vapply(statistics, function(stat) {
  interval <- apply(simulated[[stat]], 2, quantile, probs = c(0.025, 0.975))
  mean(fit$data[[stat]] >= interval[1, ] & fit$data[[stat]] <= interval[2, ])
}, numeric(1))
ppc_coverage
#> mean_angle  var_angle    mean_rt     var_rt 
#>  0.9166667  1.0000000  1.0000000  1.0000000
```

The observed statistics fall within their 95% posterior predictive
intervals for between 92% and 100% of the 48 participant-by-condition
cells. Because the data were simulated from the model, this check is
expected to pass; with real data, systematic misses in one statistic
point to aspects of the data that the model does not capture, for
example contaminant response times that inflate the RT variance.

## 7 Limitations and relation to other models

**No across-trial variability.** The model assumes that drift rate,
drift angle and boundary are constant across trials. With trial-to-trial
variability in drift rate, inaccurate responses become slow, and with
variability in the boundary, inaccurate responses become fast (Smith
2016, 427). Angle and response time are then no longer independent, and
the von Mises distribution of responses turns into a mixture of von
Mises distributions. `ezcdm` cannot represent these patterns, and
neither can the closed-form EZ-CDM estimator it builds on. Qarehdaghi
and Amani Rad (2024, 2075–81) applied the closed-form estimator to data
generated with across-trial variability. It underestimated drift rate
and boundary, but the authors conclude that it still measures the main
parameters reliably (2024, 2058). The model itself still cannot describe
a dependence of response time on accuracy.

**Aggregation discards information.** Four statistics per participant
and condition summarize the trial-level data only partly. The angle
summaries are sufficient under the model, but the mean and variance of
the response times are not sufficient for their distribution, and a
relation between response angle and response time within a condition,
which the model rules out, would go unnoticed.

**Contaminant trials distort all four statistics.** A fast guess or a
lapse of attention produces a response time from some other process and
a response angle unrelated to the target, so it inflates the
response-time variance and deflates the mean resultant length at the
same time. Because \\\kappa = a v\\ is identified by the mean resultant
length alone, and the non-decision time is a residual, \\MRT - (a/v)R\\,
the distortion accumulates in the non-decision time. Take drift rate 2,
boundary 1.5 and non-decision time 0.3 s, with lapse response times
uniform on \\\[0.1, 4\]\\ s and lapse angles uniform on the circle.
Applied to the population values of the four statistics, that is without
sampling noise, the closed-form solution gives a non-decision time of
0.13 s at 5% contamination (-55%) and 0.05 s at 10% contamination
(-84%).
[`ezcdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezcdm_summary_stats.md)
therefore corrects both channels by default, with a mixture that is
joint over response times and angles; see the [response time
contamination
article](https://venpopov.com/bmm/articles/bmm_rt_contamination.html).

**Few trials per participant.** The response-time terms rest on
large-sample approximations for the shapes of the two distributions, and
non-decision time is the least precisely estimated parameter. In the
recovery scenario with 50 trials per participant, which is one simulated
data set of 30 participants, the posterior median of the population
standard deviation of the log non-decision time was 0.37, about twice
the standard deviation of 0.18 among the simulated participants, which
lay at the lower end of the 95% CrI \[0.18, 0.65\]. One data set cannot
show whether this is a systematic overestimate. With few trials,
interpret individual differences in non-decision time with caution.

**Relation to other models.** The mixture models (`mixture2p`,
`mixture3p`) and the signal discrimination model (`sdm`) describe the
distribution of response errors in continuous report without response
times, at the level of single trials. They separate components of the
response distribution, such as guessing, that the circular diffusion
model without variability does not include. `ezcdm` instead explains the
precision of responses by the decision process, at the price of
aggregation. A trial-level implementation of the circular diffusion
model, which would use the full joint distribution of angles and
response times, is not yet available in `bmm`.

## References

Chávez De la Peña, Adriana F., and Joachim Vandekerckhove. 2025. “An EZ
Bayesian Hierarchical Drift Diffusion Model for Response Time and
Accuracy.” *Psychonomic Bulletin & Review* 32 (6): 3067–87.
<https://doi.org/10.3758/s13423-025-02729-y>.

Qarehdaghi, Hasan, and Jamal Amani Rad. 2024. “EZ-CDM: Fast, Simple,
Robust, and Accurate Estimation of Circular Diffusion Model Parameters.”
*Psychonomic Bulletin & Review* 31 (5): 2058–91.
<https://doi.org/10.3758/s13423-024-02483-7>.

Smith, Philip L. 2016. “Diffusion Theory of Decision Making in
Continuous Report.” *Psychological Review* 123 (4): 425–51.
<https://doi.org/10.1037/rev0000023>.

Wagenmakers, Eric-Jan, Han L. J. Van Der Maas, and Raoul P. P. P.
Grasman. 2007. “An EZ-diffusion Model for Response Time and Accuracy.”
*Psychonomic Bulletin & Review* 14 (1): 3–22.
<https://doi.org/10.3758/BF03194023>.
