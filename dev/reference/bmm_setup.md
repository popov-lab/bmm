# Check whether this machine can fit bmm models

Fitting a model with
[`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) needs a C++
toolchain (a compiler and `make`) and a Stan backend, the software that
turns the model into a program and samples from it. The two standard
backends are the R package `cmdstanr`, which runs CmdStan, a separate
program installed with
[`cmdstanr::install_cmdstan()`](https://mc-stan.org/cmdstanr/reference/install_cmdstan.html);
and the R package `rstan`. `rstan` must load with every backend, because
`brms` uses it to store every fit. `bmm_setup()` checks each of these,
prints whether it passed, and gives one fix for every check that failed.
It does not install or change anything.

A third backend, the R package `stanli`, is experimental. It fits
without a C++ toolchain and needs `brms` 2.24.0 or later. It is not on
CRAN; install it with
`install.packages("stanli", repos = c("https://seantalts.r-universe.dev", getOption("repos")))`.
This installs a binary on Windows and macOS with a current version of R;
on Linux and older versions of R it builds `stanli` from source, which
needs a C++ toolchain. `bmm_setup(backend = "stanli")` checks only what
this backend needs: `stanli`, `brms` and `rstan`.

Two checks concern the toolchain. "C++ toolchain" lets R compile a small
test file; "CmdStan toolchain" is `cmdstanr`'s own check, which only
looks for `make` and a compiler on the `PATH`. The second can pass while
the first fails, e.g. on a Mac whose command line tools are missing, and
the first is the one that decides.

With `cmdstanr` 1.0 or later, a "brms" row warns when the installed
`brms` was released before it. New fits still work, but
[`update()`](https://rdrr.io/r/stats/update.html) can fail on a fit
saved with an older `cmdstanr`.

With `smoke_test = TRUE`, it finally compiles and samples a small
two-parameter mixture model
([`mixture2p()`](https://venpopov.com/bmm/dev/reference/mixture2p.md))
through [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md), on the
backend [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) will
use. This is the only check that shows the whole chain works. On an
Apple Silicon Mac it takes about 10 seconds with `cmdstanr`, 45 seconds
with `rstan` and 2 seconds with `stanli`, and it is skipped when a check
it needs has failed. Once every check passes, rerun the
[`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) call that
failed.

## Usage

``` r
bmm_setup(smoke_test = TRUE, backend = getOption("brms.backend", NULL))
```

## Arguments

- smoke_test:

  Logical. Compile and sample a small test model? Defaults to `TRUE`.

- backend:

  The backend to check, `"cmdstanr"`, `"rstan"` or the experimental
  `"stanli"`. The default checks the backend
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) would choose:
  the `brms.backend` option if it is set, otherwise `cmdstanr` whenever
  the `cmdstanr` package is installed, even when CmdStan is not, and
  `rstan` otherwise. `stanli` is never chosen by default.

## Value

A data frame of class `bmm_setup` with one row per check and the columns
`check`, `status` (`"pass"`, `"warn"`, `"fail"` or `"skip"`), `detail`
and `fix` (`NA` unless the check failed or warned). It prints as a
report.

## See also

[`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md),
[`bmm_data_check()`](https://venpopov.com/bmm/dev/reference/bmm_data_check.md)

## Examples

``` r
if (FALSE) { # interactive()
# checks without compiling anything
bmm_setup(smoke_test = FALSE)

# compiles and samples a small model as well
bmm_setup()
}
```
