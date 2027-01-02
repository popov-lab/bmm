# Compute Summary Statistics for the EZ Circular Diffusion Model

Computes the four summary statistics required by
[`ezcdm()`](https://venpopov.com/bmm/dev/reference/ezcdm.md) from
trial-level continuous-report data: the circular mean and circular
variance of the response angles, and the mean and variance of the
reaction times.

## Usage

``` r
ezcdm_summary_stats(
  angle,
  rt,
  target = NULL,
  radians = TRUE,
  distribution = c("exgaussian", "lognormal", "invgaussian"),
  method = c("mixture", "simple", "robust"),
  robust_scale = c("iqr", "mad"),
  contaminant_bound = c("min", "max"),
  min_trials = 10,
  init_contaminant = 0.05,
  max_contaminant = 0.5,
  maxit = 500,
  tol = 1e-06
)
```

## Arguments

- angle:

  Numeric vector of response angles, in radians (default) or degrees
  (see `radians`).

- rt:

  Numeric vector of reaction times in seconds, of the same length as
  `angle`.

- target:

  Optional numeric vector of target angles, either of length one or of
  the same length as `angle`, in the same unit as `angle`. If provided,
  the statistics are computed on the response deviation
  `angle - target`, so that a drift angle of 0 means responses centred
  on the target. If `NULL` (default), `angle` is used as is.

- radians:

  Logical. Are `angle` and `target` in radians (`TRUE`, default) or
  degrees (`FALSE`)?

- distribution:

  Character. The parametric distribution for the reaction times of the
  cognitive component. One of "exgaussian" (default), "lognormal", or
  "invgaussian". Only used when `method = "mixture"`.

- method:

  Character. How contaminant trials are handled. One of "mixture"
  (default), "robust", or "simple". See Details.

- robust_scale:

  Character. Scale estimator for the robust method. Either "iqr"
  (default), giving `(IQR/1.349)^2`, or "mad", giving `mad()^2`. Only
  used when `method = "robust"`.

- contaminant_bound:

  Vector of length 2 specifying the bounds (in seconds) of the uniform
  contaminant distribution over reaction times. Can be numeric values or
  the strings "min" and "max" for data-driven bounds (default), which
  are extended by half the data range on each side (at least 0.1 s), as
  in
  [`ezdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezdm_summary_stats.md).
  A trial with a reaction time outside numeric bounds is left out of all
  four statistics and of `n_trials`, and counts as a contaminant in
  `contaminant_prop`, with a warning. Only used when
  `method = "mixture"`: "simple" and "robust" keep every trial. See
  Details for what the buffer costs.

- min_trials:

  Integer. Minimum number of complete trials, inside
  `contaminant_bound`, required to fit the mixture. Cells with fewer
  trials fall back to `method = "simple"` with a warning, rather than
  returning `NA`, so that small cells still yield usable statistics.
  Default is 10. This differs from
  [`ezdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezdm_summary_stats.md),
  where a cell below `min_trials` gets `NA` reaction-time statistics
  under every method.

- init_contaminant:

  Numeric. Initial contaminant proportion for the EM algorithm. Default
  is 0.05.

- max_contaminant:

  Numeric. Maximum allowed contaminant proportion (0 \< max \<= 1).
  Estimates are clipped to this value. Default is 0.5. Trials outside
  `contaminant_bound` come on top of it.

- maxit:

  Integer. Maximum number of EM iterations. Default is 500.

- tol:

  Numeric. Convergence tolerance for the EM algorithm. Default is 1e-6.

## Value

A 1-row `data.frame` with columns

- `mean_angle`: circular mean of the (deviation) angles in radians, in
  \\(-\pi, \pi\]\\

- `var_angle`: circular variance, one minus the mean resultant length,
  in \\\[0, 1\]\\

- `mean_rt`: mean reaction time

- `var_rt`: variance of the reaction times (denominator `n - 1`)

- `n_trials`: integer, the number of complete trials used. For
  `method = "mixture"` this is the *effective* number of non-contaminant
  trials, `round(sum(w))` over the mixture responsibilities `w` of the
  trials inside `contaminant_bound`, because that is the count the
  corrected statistics actually rest on; it is the number of trials
  inside the bounds when the mixture fails the BIC gate

- `contaminant_prop`: for `method = "mixture"`, the share of all
  complete trials that are contaminants, `1 - sum(w) / n`: those outside
  the bounds and those the mixture assigns to the contaminant component.
  When the mixture fails the BIC gate or is not fitted for lack of
  trials, it is the share outside the bounds (0, or `NA` for too few
  trials, if none is outside). It can lie above `max_contaminant`, which
  bounds the mixing proportion among the trials inside, not the
  responsibilities or the trials outside. `NA` for the "simple" and
  "robust" methods

If no trial is complete, including for empty input, all statistics are
`NA` and `n_trials` is 0.

## Details

With \\\bar{C}\\ and \\\bar{S}\\ the means of the cosines and sines of
the angles, the circular mean is \\\mathrm{atan2}(\bar{S}, \bar{C})\\
and the circular variance is \\1 - \sqrt{\bar{C}^2 + \bar{S}^2}\\.
Trials with a missing angle, reaction time or target are dropped before
the statistics are computed.

The function is designed for grouped operations with
[`dplyr::reframe()`](https://dplyr.tidyverse.org/reference/reframe.html),
e.g.
`reframe(ezcdm_summary_stats(angle, rt, target), .by = c(id, cond))`.

### Contaminant trials

Fast guesses and lapses of attention distort all four statistics, and
they do so in both channels: a lapse produces a reaction time from some
other process *and* a response angle that is unrelated to the target.
The unrelated angles deflate the mean resultant length, which biases
\\\kappa = a v\\ downward, while the stray reaction times inflate
`var_rt`. Because the non-decision time is a residual (\\MRT - (a/v)
R\\), it absorbs most of the resulting distortion and is driven toward
zero.

- `"simple"`:

  The plain moments. Appropriate when the data are already cleaned.

- `"robust"`:

  Median and an IQR- or MAD-based variance for the reaction times; with
  `robust_scale = "iqr"` this is the robust EZ-CDM of Qarehdaghi and
  Amani Rad (2024, Eq. 5). The angle statistics are left untouched:
  `var_angle` is a sufficient statistic for \\\kappa\\, so
  down-weighting angles far from the mean direction would not remove
  contaminants but bias \\\kappa\\ upward. The likelihood reads the
  robust statistics as the mean and the variance, and for right-skewed
  reaction times both lie lower even without contaminants. In
  simulations from the model (three parameter sets, 100 trials per cell)
  the median was 9-12% below the mean and \\(IQR/1.349)^2\\ 27-32% below
  the variance; with 200,000 trials this raised drift rate by 8-10% and
  lowered boundary by 7-9%. Qarehdaghi and Amani Rad (2024, p. 2074)
  report the same direction of bias for the robust EZ-CDM.

- `"mixture"`:

  A joint EM over reaction times and angles. Contaminant trials are
  uniform on `contaminant_bound` *and* uniform on the circle; cognitive
  trials follow `distribution` in time and a von Mises in angle. All
  four statistics are then computed as responsibility-weighted moments,
  and `n_trials` is the effective number of clean trials. Qarehdaghi and
  Amani Rad (2024, pp. 2081-2087) estimate the proportion of guesses
  from a uniform and von Mises mixture over the angles and then recover
  the decision-time moments from a split of the trials by accuracy; the
  mixture here puts both channels into one likelihood instead. The angle
  channel identifies the contaminant proportion far more sharply than
  the reaction times alone.

Weighted moments, rather than the moments of the fitted parametric
component, are used deliberately: they are distribution-free, they make
both channels use the same weights, and they equal the `"simple"`
statistics up to rounding when every weight is one. The cost is that a
contaminant hidden under the cognitive reaction-time distribution keeps
part of its weight, so `var_rt` is corrected conservatively.

The mixture is applied only if it improves BIC over the one-component
model. Decision times are right-skewed, so a handful of genuinely slow
trials look like contaminants to any parametric reaction-time component,
and because `var_rt` is dominated by its tail, down-weighting even one
of them can cut the variance substantially. Gating on BIC makes
`method = "mixture"` return the plain statistics of the trials inside
`contaminant_bound`, with `contaminant_prop = 0` if no trial is outside,
when there is no evidence of contamination among them: in 200 simulated
contaminant-free cells of 150 trials, every row equalled the `"simple"`
one. The gate can still pass by chance: in a second simulation it did so
in 3, 1 and 1 of 300 contaminant-free cells of 50, 150 and 300 trials.
Such a cell can change a lot: in the three cells of 50 trials, `var_rt`
fell by 9%, 46% and 69%. If the EM stops at `maxit` without converging,
the gate judges its last iterate, which is returned if it passes;
otherwise the plain statistics are returned. Both cases warn.

The data-driven bounds are widened by half the data range on each side,
as in
[`ezdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezdm_summary_stats.md).
The wider uniform has a lower density, so the mixture detects less
contamination than there is. In simulations with contaminants uniform on
0.1-4 s and 150 trials per cell, the estimated proportion averaged 0.034
at a true 0.050 and 0.147 at 0.200, and the non-decision time implied by
the statistics stayed 5% and 13% too low (median over cells; 52% and
104% too low with `"simple"`). With the true range as
`contaminant_bound = c(0.1, 4)` the proportions were 0.042 and 0.192 and
the non-decision time 2.5% and 7% too low. If you know the range
contaminant reaction times can take, for example the response window,
pass it as numeric bounds.

## References

Qarehdaghi, H., & Amani Rad, J. (2024). EZ-CDM: Fast, simple, robust,
and accurate estimation of circular diffusion model parameters.
*Psychonomic Bulletin & Review*, 31(5), 2058-2091.
https://doi.org/10.3758/s13423-024-02483-7

Ratcliff, R., & Tuerlinckx, F. (2002). Estimating parameters of the
diffusion model: Approaches to dealing with contaminant reaction times
and parameter variability. *Psychonomic Bulletin & Review*, 9(3),
438-481. https://doi.org/10.3758/BF03196302

## See also

[`ezcdm()`](https://venpopov.com/bmm/dev/reference/ezcdm.md) for fitting
the EZ circular diffusion model,
[`ezdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezdm_summary_stats.md)
for the two-choice counterpart,
[`flag_contaminant_rts()`](https://venpopov.com/bmm/dev/reference/flag_contaminant_rts.md)
for trial-level contamination probabilities

## Examples

``` r
set.seed(123)
angle <- brms::rvon_mises(100, mu = 0.2, kappa = 5)
rt <- rgamma(100, shape = 5, rate = 10) + 0.3
ezcdm_summary_stats(angle, rt)
#>   mean_angle var_angle   mean_rt    var_rt n_trials contaminant_prop
#> 1  0.1926513 0.0976219 0.7777649 0.0472193      100                0

# without contaminant handling
ezcdm_summary_stats(angle, rt, method = "simple")
#>   mean_angle var_angle   mean_rt    var_rt n_trials contaminant_prop
#> 1  0.1926513 0.0976219 0.7777649 0.0472193      100               NA

# median and IQR for the reaction times only
ezcdm_summary_stats(angle, rt, method = "robust")
#>   mean_angle var_angle   mean_rt     var_rt n_trials contaminant_prop
#> 1  0.1926513 0.0976219 0.7312264 0.04333736      100               NA

# responses and targets in degrees
target <- runif(100, -180, 180)
response <- target + rad2deg(angle)
ezcdm_summary_stats(response, rt, target = target, radians = FALSE)
#>   mean_angle var_angle   mean_rt    var_rt n_trials contaminant_prop
#> 1  0.1926513 0.0976219 0.7777649 0.0472193      100                0

# With dplyr for grouped operations
# library(dplyr)
# mydata |>
#   reframe(ezcdm_summary_stats(angle, rt, target), .by = c(id, cond))
```
