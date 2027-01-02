# Compute Robust Summary Statistics for EZ-Diffusion Model

Computes robust summary statistics for the EZ-Diffusion Model by fitting
mixture models to raw trial-level RT data, separating contaminant
responses from true responses.

## Usage

``` r
ezdm_summary_stats(
  rt,
  response,
  version = c("3par", "4par"),
  distribution = c("exgaussian", "lognormal", "invgaussian"),
  method = c("mixture", "simple", "robust"),
  robust_scale = c("iqr", "mad"),
  contaminant_bound = c("min", "max"),
  min_trials = 10,
  init_contaminant = 0.05,
  max_contaminant = 0.5,
  maxit = 500,
  tol = 1e-06,
  guess_rate = 0.5
)
```

## Arguments

- rt:

  Numeric vector of reaction times in seconds.

- response:

  Vector of response indicators. Accepts multiple formats:

  - Numeric: 1 = upper/correct, 0 = lower/error

  - Logical: TRUE = upper/correct, FALSE = lower/error

  - Character/Factor: "upper"/"lower", "correct"/"error", "acc"/"err",
    "hit"/"miss", "yes"/"no" (case-insensitive)

- version:

  Character. Either "3par" (default) for pooled RTs or "4par" for
  separate upper/lower boundary RTs. Controls the output columns.

- distribution:

  Character. The parametric distribution for the RT component. One of
  "exgaussian" (default), "lognormal", or "invgaussian"

- method:

  Character. One of "mixture" (default) for robust estimation via
  mixture modeling, "robust" for non-parametric robust estimation using
  median and IQR/MAD-based variance, or "simple" for standard moment
  calculation. The "robust" method is faster and requires no
  distributional assumptions, but its moments are not the mean and
  variance the EZ equations were derived for. For right-skewed RTs the
  median lies below the mean and (IQR/1.349)^2 below the variance, so
  the EZ estimates are offset systematically, not just noisier: a larger
  drift rate and a smaller boundary separation than the same data give
  with "mixture".

- robust_scale:

  Character. Scale estimator for robust method. Either "iqr" (default)
  for IQR-based variance estimation (variance = (IQR/1.349)^2) or "mad"
  for MAD-based estimation (variance = MAD^2, where MAD is scaled to be
  consistent with SD for normal data). Only used when method = "robust".

- contaminant_bound:

  Vector of length 2 specifying the bounds (in seconds) for the uniform
  contaminant distribution. Can be numeric values or the special strings
  "min" and "max" to use data-driven bounds (default):

  - "min": Use the minimum RT in each group, minus a 50\\

  - "max": Use the maximum RT in each group, plus a 50\\

  - Numeric: Fixed bounds, e.g., c(0.1, 3.0)

  The buffer extends data-driven bounds to ensure conservative
  estimates. Examples: c(0.1, 3.0), c("min", "max"), c(0.1, "max"),
  c("min", 3.0)

  With `method = "mixture"`, a reaction time outside numeric bounds is
  left out of `mean_rt` and `var_rt` and of `n_upper` and `n_trials`,
  and counts as a contaminant in `contaminant_prop`, with a warning. The
  methods "simple" and "robust" do not use the bounds: every reaction
  time stays in, and the warning only says that the bounds do not cover
  the data.

- min_trials:

  Integer. Minimum number of trials required for the RT summaries, which
  are NA with fewer. Compared against the total number of trials for
  `version = "3par"` and against each boundary's own count for
  `version = "4par"`, so the two versions can disagree about whether the
  same cell is corrected. With `method = "mixture"`, both counts are
  without the trials outside numeric `contaminant_bound`. For
  `version = "4par"`,
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) still fits a
  cell whose summaries at one or both boundaries are NA, through its
  response counts. Default is 10. In
  [`ezcdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezcdm_summary_stats.md),
  `min_trials` only decides whether the mixture is fitted, and smaller
  cells get the simple statistics instead of `NA`

- init_contaminant:

  Numeric. Initial proportion of contaminants for EM algorithm. Default
  is 0.05

- max_contaminant:

  Numeric. Maximum allowed contaminant proportion (0 \< max \<= 1).
  Estimates are clipped to this value to prevent inflated contaminant
  proportions. Default is 0.5. It limits the share the mixture finds
  inside `contaminant_bound`; trials outside come on top, so
  `contaminant_prop` can exceed it.

- maxit:

  Integer. Maximum number of EM iterations. Default is 500. The EM
  converges slowly when the contaminant proportion is close to zero, and
  a cell that reaches `maxit` without converging falls back to robust
  moments with a warning.

- tol:

  Numeric. Convergence tolerance for EM algorithm. Default is 1e-6

- guess_rate:

  Numeric. Accuracy expected of a contaminant response, used to split
  the estimated contaminants of `version = "3par"` across the two
  boundaries. Default is 0.5, appropriate for a two-choice task; use
  0.25 for a 4AFC task, or 0 if contaminants are never correct. Ignored
  for `version = "4par"`, which estimates contamination separately per
  boundary and needs no such assumption.

## Value

A 1-row `data.frame`. For version = "3par": `mean_rt`, `var_rt`,
`n_upper`, `n_trials`, `contaminant_prop`. For version = "4par":
`mean_rt_upper`, `mean_rt_lower`, `var_rt_upper`, `var_rt_lower`,
`n_upper`, `n_trials`, `contaminant_prop_upper`,
`contaminant_prop_lower`.

`n_upper` and `n_trials` count the responses the reported moments rest
on. With `method = "mixture"`, trials outside `contaminant_bound` are
not counted. Whenever the mixture estimated a contaminant proportion,
the expected number of contaminants among the other trials is also
removed from both counts and the result is rounded. With
`method = "simple"` or `method = "robust"` they are the raw counts.

`contaminant_prop` is the share of all trials of the cell (of the
boundary for `version = "4par"`) that are contaminants: those outside
the bounds plus those the mixture finds inside them. Without an estimate
from the mixture (too few trials, or an EM that did not converge) it is
the share outside the bounds, and `NA` if no trial is outside.

## Details

RT outliers and contaminant responses (fast guesses, lapses of
attention) can distort the mean and variance estimates used as input to
the EZ-Diffusion equations. This function addresses this by fitting a
mixture model with two components: a uniform distribution for
contaminants and a parametric RT distribution for true responses. Robust
moments are then extracted from the fitted parametric component.

The returned counts describe the same responses as the returned moments.
The response of a trial outside the bounds is known, so it is removed
from its own boundary. For `version = "3par"` the contaminants the
mixture estimates inside the bounds are shared between the boundaries at
`guess_rate`; a cell whose observed accuracy among the trials inside
lies outside `[guess_rate * p, 1 - p * (1 - guess_rate)]` for an
estimated proportion `p` cannot have arisen that way, so the
contaminants are removed proportionally from both boundaries instead,
leaving the observed accuracy unchanged apart from rounding, and a
warning is issued. For `version = "4par"` each boundary is corrected by
its own estimate.

This function is designed to work with
[`dplyr::group_by()`](https://dplyr.tidyverse.org/reference/group_by.html)
and
[`dplyr::reframe()`](https://dplyr.tidyverse.org/reference/reframe.html)
for grouped operations.

## See also

[`flag_contaminant_rts()`](https://venpopov.com/bmm/dev/reference/flag_contaminant_rts.md)
for trial-level contamination probabilities,
[`ezdm()`](https://venpopov.com/bmm/dev/reference/ezdm.md) for fitting
the EZ-Diffusion Model

## Examples

``` r
# Generate example data
set.seed(123)
rt <- rgamma(100, shape = 5, rate = 10) + 0.3
response <- rbinom(100, 1, 0.8)

# 3par summary stats
ezdm_summary_stats(rt, response)
#>      mean_rt     var_rt n_upper n_trials contaminant_prop
#> mu 0.7751987 0.03617631      82      100      4.68105e-08

# With dplyr for grouped operations
# library(dplyr)
# mydata |>
#   group_by(subject) |>
#   reframe(ezdm_summary_stats(rt, response))

# 4par version with separate upper/lower moments
ezdm_summary_stats(rt, response, version = "4par")
#>    mean_rt_upper mean_rt_lower var_rt_upper var_rt_lower n_upper n_trials
#> mu     0.7751185     0.7755742   0.04176804   0.01614321      82      100
#>    contaminant_prop_upper contaminant_prop_lower
#> mu           5.349368e-08           4.963068e-08
```
