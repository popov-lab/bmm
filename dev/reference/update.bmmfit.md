# Update a bmm model

Update an existing bmm mode. This function calls
[`brms::update.brmsfit()`](https://paulbuerkner.com/brms/reference/update.brmsfit.html),
but it applies the necessary bmm postprocessing to the model object
before and after the update.

## Usage

``` r
# S3 method for class 'bmmfit'
update(
  object,
  formula.,
  newdata = NULL,
  recompile = NULL,
  file = NULL,
  file_compress = TRUE,
  ...
)
```

## Arguments

- object:

  An object of class `bmmfit`

- formula.:

  A
  [`bmmformula()`](https://venpopov.com/bmm/dev/reference/bmmformula.md).
  If missing, the original formula is used. Currently you have to
  specify a full `bmmformula`

- newdata:

  An optional data frame containing the variables in the model. Rows of
  `fit$data` are accepted as they are, which is how
  [`brms::kfold()`](https://mc-stan.org/loo/reference/kfold-generic.html)
  and
  [`brms::reloo()`](https://paulbuerkner.com/brms/reference/reloo.brmsfit.html)
  pass them.

- recompile:

  Logical, indicating whether the Stan model should be recompiled. If
  NULL (the default), update tries to figure out internally, if
  recompilation is necessary. Setting it to FALSE will cause all Stan
  code changing arguments to be ignored.

- file:

  Either `NULL` or a character string. If a string, the updated model is
  saved via [saveRDS](https://rdrr.io/r/base/readRDS.html) in a file
  named after the string, as in
  [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md).
  [`update()`](https://rdrr.io/r/stats/update.html) never writes to the
  file the original fit was read from: pass `file` explicitly to save
  the updated fit.

- file_compress:

  Logical or a character string, specifying one of the compression
  algorithms supported by [saveRDS](https://rdrr.io/r/base/readRDS.html)
  when saving the updated model object.

- ...:

  Further arguments passed to
  [`brms::update.brmsfit()`](https://paulbuerkner.com/brms/reference/update.brmsfit.html).
  `stanvars` are added to the ones the model sets up. The `stanvars` you
  gave [`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) are
  carried over, here and in the refits that call
  [`update()`](https://rdrr.io/r/stats/update.html), such as
  [`add_chains()`](https://venpopov.com/bmm/dev/reference/add_chains.md),
  [`brms::kfold()`](https://mc-stan.org/loo/reference/kfold-generic.html)
  and
  [`brms::reloo()`](https://paulbuerkner.com/brms/reference/reloo.brmsfit.html).
  A data stanvar keeps the value you gave it, also with `newdata`, so
  data that vary with the observations belong in the data, not in
  `stanvars`. `stanvars` given here replace the carried ones and are
  carried by later updates in their place; `stanvars = NULL` drops them.
  A fit saved by a version of bmm before 1.5.0 does not know which of
  its stanvars are yours: pass them once, as in
  `update(fit, stanvars = sv)`, and later updates carry them over.

## Value

An updated `bmmfit` object refit to the new data and/or formula. If
`file` is given, it names the newly written file. If not, the `file`
field is carried over from the original fit, so the updated object still
points at the file it came from – but that file is *not* rewritten: it
still holds the fit as it was before this update. Pass `file` to save
the updated fit.

## Details

When updating a brmsfit created with the cmdstanr backend in a different
R session, a recompilation will be triggered because by default,
cmdstanr writes the model executable to a temporary directory. To avoid
that, set option "cmdstanr_write_stan_file_dir" to a nontemporary path
of your choice before creating the original bmmfit.

For more information and examples, see
[`brms::update.brmsfit()`](https://paulbuerkner.com/brms/reference/update.brmsfit.html)

## Examples

``` r
if (FALSE) { # identical(Sys.getenv("BMM_EXAMPLES"), "true")
# generate artificial data from the Signal Discrimination Model
# generate artificial data from the Signal Discrimination Model
dat <- data.frame(y = rsdm(2000))

# define formula
ff <- bmf(c ~ 1, kappa ~ 1)

# fit the model
fit <- bmm(
  formula = ff,
  data = dat,
  model = sdm(resp_error = "y"),
  cores = 4,
  backend = "cmdstanr"
)

# update the model
fit <- update(fit, newdata = data.frame(y = rsdm(2000, kappa = 5)))
}
```
