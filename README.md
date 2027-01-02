
<!-- README.md is generated from README.Rmd. Please edit that file -->

# bmm <img src="man/figures/logo.png" align="right" height="139" alt="bmm logo" />

<!-- badges: start -->

[![Documentation](https://img.shields.io/badge/documentation-bmm-blue.svg)](https://venpopov.com/bmm/)
[![CRAN
status](https://www.r-pkg.org/badges/version/bmm)](https://CRAN.R-project.org/package=bmm)
[![bmm status
badge](https://popov-lab.r-universe.dev/badges/bmm)](https://popov-lab.r-universe.dev/bmm)
[![R-CMD-check](https://github.com/popov-lab/bmm/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/popov-lab/bmm/actions/workflows/R-CMD-check.yaml)
[![test-coverage](https://github.com/popov-lab/bmm/actions/workflows/test-coverage.yaml/badge.svg)](https://github.com/popov-lab/bmm/actions/workflows/test-coverage.yaml)
[![Coverage](https://img.shields.io/endpoint?url=https%3A%2F%2Fraw.githubusercontent.com%2Fpopov-lab%2Fbmm%2Fbadges%2Fcoverage.json)](https://github.com/popov-lab/bmm/actions/workflows/test-coverage.yaml)
[![downloads](https://cranlogs.r-pkg.org/badges/bmm)](https://cran.r-project.org/package=bmm)
[![Dependencies](https://img.shields.io/badge/dependencies-15/34-orange?style=flat)](#)
<!-- badges: end -->

*Bayesian Measurement Models for behavioral research in R*

`bmm` fits cognitive measurement models to behavioral data. You write a
`brms` formula for each parameter of the model, and `bmm` translates the
measurement model into a distribution that `brms` can pass to Stan, the
sampler behind it. The result is a hierarchical Bayesian estimate of the
parameters that describe the cognitive processes behind the data, such
as memory precision, the rate of guessing, or the sensitivity in a
recognition task, in the same formula interface you already use for
regression.

The [documentation website](https://venpopov.com/bmm/) has a [Get
started](https://venpopov.com/bmm/articles/bmm.html) page and one
article per model family. This page gives you the short version.

## Which model for your task

You arrive with data from a task, so this is how the models are
organized. The lists below are generated from the package, so they show
the models of the version this page was built from.

**Continuous reproduction.** Participants reproduce a color, an
orientation or another continuous feature, and the response error is the
dependent variable. See the [continuous reproduction
article](https://venpopov.com/bmm/articles/bmm_vwm_crt.html). If you
also recorded response times, see the [EZ circular diffusion
article](https://venpopov.com/bmm/articles/bmm_ezcdm.html).

- [`imm()`](https://venpopov.com/bmm/reference/imm.html): Interference
  Measurement Model
- [`mixture2p()`](https://venpopov.com/bmm/reference/mixture2p.html):
  Two-Parameter Mixture Model
- [`mixture3p()`](https://venpopov.com/bmm/reference/mixture3p.html):
  Three-Parameter Mixture Model
- [`sdm()`](https://venpopov.com/bmm/reference/sdm.html): Signal
  Discrimination Model (SDM)
- [`tcc()`](https://venpopov.com/bmm/reference/tcc.html): Target
  Confusability Competition (TCC) model

**Categorical recall and n-AFC decisions.** Participants choose one
response from a set of categories (n-alternative forced choice), for
example the correct item, an item from another position, or an item that
was not studied. See the [M3
article](https://venpopov.com/bmm/articles/bmm_m3.html).

- [`m3()`](https://venpopov.com/bmm/reference/m3.html): Memory
  Measurement Model
- [`mpt()`](https://venpopov.com/bmm/reference/mpt.html): Multinomial
  Processing Tree (MPT) Model

**Detection, recognition and confidence judgments.** Participants decide
whether a signal was present or an item was studied, rate their
confidence, give Remember/Know judgments, pick the target among several
alternatives, or rank the alternatives. One signal detection model per
response format, each fit to response counts per participant and
condition or to one row per trial. See the [signal detection
article](https://venpopov.com/bmm/articles/bmm_sdt.html) and, for the
dual-process and meta-d′ versions of `sdt_rating()` and the
Remember/Know model `sdt_cdp()`, the [dual-process and meta-d′
article](https://venpopov.com/bmm/articles/bmm_sdt_dualprocess_metad.html).
The [Get
started](https://venpopov.com/bmm/articles/bmm.html#detection-recognition-and-confidence-judgments)
page has a table of the response formats and the noise distributions
each model offers.

- [`mpt()`](https://venpopov.com/bmm/reference/mpt.html): Multinomial
  Processing Tree (MPT) Model
- [`psychometric_function()`](https://venpopov.com/bmm/reference/psychometric_function.html):
  Psychometric Function
- [`sdt_cdp()`](https://venpopov.com/bmm/reference/sdt_cdp.html):
  Continuous Dual-Process Signal Detection Theory Model
- [`sdt_mafc()`](https://venpopov.com/bmm/reference/sdt_mafc.html):
  m-Alternative Forced Choice Signal Detection Theory Model
- [`sdt_ranking()`](https://venpopov.com/bmm/reference/sdt_ranking.html):
  Ranking Signal Detection Theory Model
- [`sdt_rating()`](https://venpopov.com/bmm/reference/sdt_rating.html):
  Confidence Rating Signal Detection Theory Model
- [`sdt_yn()`](https://venpopov.com/bmm/reference/sdt_yn.html): Yes/No
  Signal Detection Theory Model

**Choices and response times.** Participants choose between two options,
or report a feature on a circle, such as an orientation or a color, and
the response time is recorded, either on every trial or as means and
variances per condition. See the
[DDM](https://venpopov.com/bmm/articles/bmm_ddm.html), [censored shifted
Wald](https://venpopov.com/bmm/articles/bmm_cswald.html),
[EZ-diffusion](https://venpopov.com/bmm/articles/bmm_ezdm.html), [EZ
circular diffusion](https://venpopov.com/bmm/articles/bmm_ezcdm.html)
and [response time
contamination](https://venpopov.com/bmm/articles/bmm_rt_contamination.html)
articles.

- [`cswald()`](https://venpopov.com/bmm/reference/cswald.html):
  Censored-Shifted Wald Model
- [`ddm()`](https://venpopov.com/bmm/reference/ddm.html): Diffusion
  Decision Model
- [`ezcdm()`](https://venpopov.com/bmm/reference/ezcdm.html): EZ
  Circular Diffusion Model
- [`ezdm()`](https://venpopov.com/bmm/reference/ezdm.html): EZ-Diffusion
  Model

**Processing-tree models.** Participants give categorical responses, and
you describe the discrete processes that lead to each response as a
multinomial processing tree: the two-high-threshold model of
recognition, the pair-clustering model of free recall, or a tree of your
own. The model is fit to response counts per participant and condition
or to one row per trial. See the [MPT
article](https://venpopov.com/bmm/articles/bmm_mpt.html). The model,
[`mpt()`](https://venpopov.com/bmm/reference/mpt.html), is listed above
under categorical recall and under detection and recognition.

<img src="man/figures/README-task-map.png" alt="The tasks bmm covers and the models for each" width="100%" />

`bmm_models()` prints the same list in R, and `?modelname` (for example
`?imm`) documents what data a model expects and what its parameters
mean.

## Install

The released version is on CRAN:

``` r
install.packages("bmm")
```

Fitting a model needs a C++ compiler and a Stan backend, `cmdstanr` or
`rstan`; we recommend `cmdstanr`. Run `bmm_setup()` to check both. It
prints one fix for every check that failed and installs nothing itself:

``` r
bmm::bmm_setup()
```

<details>
<summary>
<b>Install the development version</b>
</summary>

</br>

``` r
if (!requireNamespace("remotes")) {
  install.packages("remotes")
}
remotes::install_github("popov-lab/bmm", upgrade = "never")
```

`upgrade = "never"` keeps `remotes` from updating the packages `bmm`
depends on. Updating `Rcpp`, `StanHeaders` or `RcppParallel` underneath
an installed `rstan` can leave `rstan` unable to load, in particular on
Windows, and `brms` needs `rstan` to store the results of every fit,
also with the `cmdstanr` backend.

</details>
<details>
<summary>
<b>Install the 0.0.1 version of bmm (if following version 6 of the
tutorial paper on the Open Science Framework)</b>
</summary>

</br>

The package was significantly updated on Feb 03, 2024. If you are
following older versions (earlier than Version 6) of the [Tutorial
preprint](https://osf.io/preprints/psyarxiv/umt57), you need to install
the 0.0.1 version of the bmm package with:

``` r
if (!requireNamespace("remotes")) {
  install.packages("remotes")
}
remotes::install_github("popov-lab/bmm@v0.0.1", upgrade = "never")
```

</details>

## Fit your first model

A fit takes three things: a model object that names the columns of your
data, a formula for each parameter written with `bmf()` (short for
`bmmformula()`), and the data. Here we fit a yes/no signal detection
model to the recognition data of Broeder and Schuetz (2009) that ships
with the package. Its two parameters are the sensitivity `d` and the
response `criterion`. The data has five conditions that varied the
proportion of old items, so we estimate one criterion per condition
(`0 + condition`), and we let both parameters vary between participants
(`(1 | id)`):

``` r
library(bmm)

# one row per participant, condition and stimulus type: n_old counts the
# "old" responses in that cell, n_trials the items shown, and stimulus is 1
# for old items and 0 for new items
model <- sdt_yn(
  response = "n_old",
  stimulus = "stimulus",
  n_trials = "n_trials"
)

formula <- bmf(
  d ~ 1 + (1 | id),
  criterion ~ 0 + condition + (1 | id)
)

fit <- bmm(formula, data = broeder_schuetz_2009_e3, model = model)

summary(fit)
```

The fit is a `brms` fit with extras, so `summary()`, posterior
predictive checks with `pp_check()` and the rest of the `brms` toolbox
work as usual. The [Get
started](https://venpopov.com/bmm/articles/bmm.html) page walks through
this example line by line, including how to read the summary.

## Learn more

- [Articles](https://venpopov.com/bmm/articles/index.html): one per
  model family, plus the [bmmformula
  syntax](https://venpopov.com/bmm/articles/bmm_bmmformula.html) and how
  to [extract priors, Stan code and Stan
  data](https://venpopov.com/bmm/articles/bmm_extract_info.html) from a
  model.
- [Function reference](https://venpopov.com/bmm/reference/index.html)
- [Changelog](https://venpopov.com/bmm/news/index.html)
- Something missing or broken? Open an
  [issue](https://github.com/popov-lab/bmm/issues). For a new model,
  describe it, point to the literature, and link code that already
  implements it if there is any.
- Want to add a model yourself? Start with the [Developer
  Notes](https://venpopov.com/bmm/dev-notes/index.html) and the
  [Contributor
  Guidelines](https://github.com/popov-lab/bmm/blob/develop/.github/CONTRIBUTING.md).
