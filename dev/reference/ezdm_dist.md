# Distribution functions for the EZ-Diffusion Model (ezdm)

Density and random generation functions for the EZ-Diffusion Model. The
model operates on aggregated data: mean reaction time, variance of
reaction time, and number of responses to the upper boundary.

## Usage

``` r
dezdm(
  mean_rt,
  var_rt,
  n_upper,
  n_trials,
  drift,
  bound,
  ndt,
  zr = 0.5,
  s = 1,
  version = c("3par", "4par"),
  log = TRUE
)

rezdm(
  n,
  n_trials,
  drift,
  bound,
  ndt,
  zr = 0.5,
  s = 1,
  version = c("3par", "4par")
)
```

## Arguments

- mean_rt:

  Observed mean reaction time(s) in seconds. For version "3par", a
  numeric vector or single value. For version "4par", either a vector of
  length 2, `c(mean_rt_upper, mean_rt_lower)`, for one observation, or a
  matrix with 2 columns and one row per observation. A vector is
  recycled as one observation, also when `var_rt` is a matrix. A data
  frame is read as the matrix of its rows. For no observations, pass a
  matrix with zero rows and 2 columns; an empty vector stops.

- var_rt:

  Observed variance of reaction times in seconds^2. For version "3par",
  a numeric vector or single value. For version "4par", either a vector
  of length 2, `c(var_rt_upper, var_rt_lower)`, for one observation, or
  a matrix with 2 columns and one row per observation. A vector is
  recycled as one observation, also when `mean_rt` is a matrix. A data
  frame is read as the matrix of its rows. For no observations, pass a
  matrix with zero rows and 2 columns; an empty vector stops.

- n_upper:

  Number of responses to the upper boundary

- n_trials:

  Total number of trials

- drift:

  Drift rate (evidence accumulation rate; can be positive or negative
  for below-chance performance).

- bound:

  Boundary separation (distance between decision thresholds).

- ndt:

  Non-decision time (seconds).

- zr:

  Relative starting point (0 to 1). Only used for version "4par".

- s:

  Diffusion constant (standard deviation of noise), default = 1.

- version:

  Character; either "3par" (default) or "4par"

- log:

  Logical; if `TRUE` (default until bmm 1.6.0), values are returned on
  the log scale. From bmm 1.6.0 on the default is `FALSE`, as in base R
  and the other density functions of bmm. Pass `log` to get the same
  result in every version.

- n:

  Number of samples to generate

## Value

`dezdm` gives the log-density of the observed summary statistics under
the EZDM, and `rezdm` generates random summary statistics from the
implied sampling distributions.

## Details

The number of upper-boundary responses is binomial. The two RT summaries
follow the joint sampling distribution of the mean and the variance of
`n` independent decision times, matched to the exact first four
cumulants of the first-passage time. Writing \\\mathrm{MDT}\\ and
\\\mathrm{VRT}\\ for its mean and variance and \\\kappa_3\\,
\\\kappa_4\\ for its third and fourth cumulants, and \\W = \kappa_4 /
n + 2\\\mathrm{VRT}^2 / (n - 1)\\ for the exact variance of the sample
variance, \$\$\mathrm{var\\rt} \sim \mathrm{Gamma}(\mathrm{VRT}^2 / W,
\mathrm{VRT} / W),\$\$ \$\$\mathrm{mean\\rt} \mid \mathrm{var\\rt} \sim
N\left(\mathrm{ndt} + \mathrm{MDT} + \frac{\kappa_3 /
n}{W}(\mathrm{var\\rt} - \mathrm{VRT}),\\ \sqrt{\mathrm{VRT} / n -
(\kappa_3 / n)^2 / W}\right),\$\$ so that
\\\mathrm{Var}(\mathrm{mean\\rt}) = \mathrm{VRT} / n\\ and
\\\mathrm{Cov}(\mathrm{mean\\rt}, \mathrm{var\\rt}) = \kappa_3 / n\\ are
exact. Decision times are right-skewed (with a symmetric start point
their kurtosis is 8.8 at zero drift and falls towards 3 as drift grows),
so the older form that assumes normal reaction times — independent
normal and scaled chi-square \\\mathrm{Gamma}((n - 1)/2, (n -
1)/(2\\\mathrm{VRT}))\\ terms — understates the sampling variance of
`var_rt` by a factor of \\1 + (\mathrm{kurtosis} - 3)(n - 1)/(2n)\\:
about 3.8 with 100 trials per cell and 3.5 to 3.6 with 10, less at
accuracies above .95. With an asymmetric start point in version `"4par"`
it is more at the boundary nearer the start point (up to 5.7 for `zr`
between .3 and .7) and less at the other. It also ignores a correlation
of about 0.7 between the two statistics, making posteriors too narrow.
The terms above reduce to it when \\\kappa_3 = \kappa_4 = 0\\.

For version `"3par"` the start point is symmetric, so the decision time
is independent of which boundary is hit and all `n_trials` responses
inform one set of cumulants. For version `"4par"` the two boundaries
have different decision-time distributions, so each is given its own
summaries and its own response count. A boundary reached fewer than
twice has no sample variance, and one whose summaries are `NA` has
nothing to evaluate; `dezdm()` lets either contribute only through the
binomial term. `rezdm()` and
[`ezdm_summary_stats()`](https://venpopov.com/bmm/dev/reference/ezdm_summary_stats.md)
code such summaries as `NA`, and
[`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) keeps these
cells: it replaces the summaries of such a boundary with a placeholder
that the likelihood never reads, so the response counts still inform the
fit. The per-boundary formulas condition on the realised counts, which
are themselves random.

The two additional cumulants cost sampling time. In two simulated
designs (30 subjects with 200 or 250 trials, 3 seeds each, one machine)
a gradient of the whole model took 1.3 times as long as with the older
form for version `"3par"` and 1.9 times for version `"4par"`. The
likelihood alone took 1.5 to 2.0 and 1.7 to 2.5 times as long, most
where accuracy is near chance, so the ratio grows with the number of
cells.

Simulated `mean_rt` is not truncated at `ndt`. When a summary rests on
few responses (a handful of trials in version `"3par"`, or a rarely
reached boundary in version `"4par"`, whatever `n_trials` is), `rezdm()`
can return `mean_rt` below `ndt` or even `mean_rt <= 0`.
[`bmm()`](https://venpopov.com/bmm/dev/reference/bmm.md) rejects only
the non-positive mean RTs; drop those rows before fitting. Values below
`ndt` are valid draws.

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

Wagenmakers, E.-J., Van Der Maas, H. L. J., & Grasman, R. P. P. P.
(2007). An EZ-diffusion model for response time and accuracy.
Psychonomic Bulletin & Review, 14(1), 3-22.

Chávez De la Peña, A. F., & Vandekerckhove, J. (2025). An EZ Bayesian
hierarchical drift diffusion model for response time and accuracy.
Psychonomic Bulletin & Review.

## Examples

``` r
# 3-parameter version (single observation)
dezdm(
  mean_rt = 0.5, var_rt = 0.02, n_upper = 80, n_trials = 100,
  drift = 2, bound = 1.5, ndt = 0.3, log = TRUE
)
#> [1] -30.99022

# 3-parameter version (vectorized)
dezdm(
  mean_rt = c(0.5, 0.55), var_rt = c(0.02, 0.025),
  n_upper = c(80, 75), n_trials = c(100, 100),
  drift = 2, bound = 1.5, ndt = 0.3, log = TRUE
)
#> [1] -30.99022 -27.30733

# 4-parameter version (single observation)
dezdm(
  mean_rt = c(0.45, 0.55), var_rt = c(0.018, 0.025),
  n_upper = 80, n_trials = 100,
  drift = 2, bound = 1.5, ndt = 0.3, zr = 0.55, version = "4par", log = TRUE
)
#> [1] -37.10626

# generate random summary statistics
rezdm(n = 100, n_trials = 100, drift = 2, bound = 1.5, ndt = 0.3)
#>       mean_rt     var_rt n_upper n_trials
#> 1   0.6516148 0.07834508      88      100
#> 2   0.6246054 0.04473103      97      100
#> 3   0.6535961 0.06029329      95      100
#> 4   0.6464550 0.06003903      98      100
#> 5   0.6106993 0.04158289      93      100
#> 6   0.6582442 0.06369497      96      100
#> 7   0.6479465 0.07231837      94      100
#> 8   0.6439392 0.07194649      97      100
#> 9   0.6246171 0.04696822      92      100
#> 10  0.6454184 0.06287942      96      100
#> 11  0.6288914 0.04733111      95      100
#> 12  0.6239335 0.06373948      98      100
#> 13  0.6376817 0.05567024      93      100
#> 14  0.6307269 0.04840604      91      100
#> 15  0.6365759 0.05893161      99      100
#> 16  0.6469913 0.05678765      95      100
#> 17  0.6191651 0.03882615      97      100
#> 18  0.6016167 0.04735105      93      100
#> 19  0.5801300 0.04004805      95      100
#> 20  0.7148826 0.09084575     100      100
#> 21  0.6528811 0.05632469      97      100
#> 22  0.6148643 0.03385988      96      100
#> 23  0.6479431 0.07793380      95      100
#> 24  0.6083456 0.04118998      97      100
#> 25  0.6510253 0.06090326      99      100
#> 26  0.6288294 0.06535313      98      100
#> 27  0.6357414 0.06157406      94      100
#> 28  0.6583263 0.06813442      92      100
#> 29  0.6156761 0.05526519      96      100
#> 30  0.6506184 0.06763886      98      100
#> 31  0.6682902 0.06974756      96      100
#> 32  0.6620811 0.06695428      95      100
#> 33  0.6459814 0.06015261      96      100
#> 34  0.6106736 0.06386887      94      100
#> 35  0.6111632 0.03834338      97      100
#> 36  0.6251832 0.06188285      95      100
#> 37  0.6353618 0.05924856      99      100
#> 38  0.6491741 0.07936555      97      100
#> 39  0.5924415 0.04629795      94      100
#> 40  0.6465678 0.06724208      93      100
#> 41  0.6218641 0.06666231      95      100
#> 42  0.6145265 0.05466502      95      100
#> 43  0.6281851 0.03651881     100      100
#> 44  0.6178097 0.03296314      97      100
#> 45  0.6272678 0.06210949      93      100
#> 46  0.6324796 0.04225887      98      100
#> 47  0.6507534 0.05915707      97      100
#> 48  0.6237756 0.04295660      90      100
#> 49  0.6835018 0.07587334      95      100
#> 50  0.6135493 0.02716142      97      100
#> 51  0.6594357 0.06272283      95      100
#> 52  0.6577678 0.08202454      99      100
#> 53  0.6089749 0.04175394      97      100
#> 54  0.6610831 0.05405875      94      100
#> 55  0.6283148 0.04566667      98      100
#> 56  0.6292142 0.06444343      95      100
#> 57  0.6439574 0.07220830      92      100
#> 58  0.6514297 0.09815443      98      100
#> 59  0.6419516 0.05893434      91      100
#> 60  0.6435414 0.06063502      99      100
#> 61  0.6537801 0.05766522      94      100
#> 62  0.6634973 0.07990674      96      100
#> 63  0.6847517 0.09176705      95      100
#> 64  0.6224784 0.05258794      93      100
#> 65  0.6007223 0.03290359      95      100
#> 66  0.6417306 0.06580300      94      100
#> 67  0.6606606 0.05113350      95      100
#> 68  0.6465978 0.07052323      96      100
#> 69  0.6301123 0.04474861      96      100
#> 70  0.6497029 0.08810741      97      100
#> 71  0.6426521 0.05825738      93      100
#> 72  0.6818386 0.07661600      95      100
#> 73  0.6683302 0.09316229      94      100
#> 74  0.6512729 0.05279782      95      100
#> 75  0.6077411 0.04251472      97      100
#> 76  0.6192270 0.05383898      94      100
#> 77  0.6092519 0.04217748      95      100
#> 78  0.6060880 0.05211393      96      100
#> 79  0.6045180 0.03518012      95      100
#> 80  0.6714145 0.05753822      93      100
#> 81  0.6380097 0.06234330      95      100
#> 82  0.6854458 0.08042285      97      100
#> 83  0.6412789 0.05916726      93      100
#> 84  0.6448308 0.06917826      96      100
#> 85  0.6567446 0.07034406      96      100
#> 86  0.6388989 0.07277481      94      100
#> 87  0.6476844 0.04839377      94      100
#> 88  0.5841263 0.02466147      93      100
#> 89  0.6495848 0.05553152      95      100
#> 90  0.6468079 0.06251291      99      100
#> 91  0.6516200 0.06891289      95      100
#> 92  0.6343685 0.04202641      95      100
#> 93  0.6017076 0.03755364      93      100
#> 94  0.6113161 0.05323770      94      100
#> 95  0.6381074 0.06318174      95      100
#> 96  0.6680307 0.06638145      98      100
#> 97  0.6378637 0.04799017      98      100
#> 98  0.6960591 0.07525735      94      100
#> 99  0.6184496 0.05632727      98      100
#> 100 0.6168003 0.03562159      97      100
rezdm(
  n = 100, n_trials = 100, drift = 2, bound = 1.5, ndt = 0.3,
  zr = 0.55, version = "4par"
)
#>     mean_rt_upper mean_rt_lower var_rt_upper var_rt_lower n_upper n_trials
#> 1       0.6355295     0.6769951   0.07842956 1.373605e-01      97      100
#> 2       0.6033455     0.7195183   0.03889203 3.464806e-02      95      100
#> 3       0.6178721     0.7963538   0.05726111 2.680721e-01      98      100
#> 4       0.6261145     0.6215549   0.06615313 1.305066e-01      96      100
#> 5       0.6162320            NA   0.07158740           NA      99      100
#> 6       0.6053697     0.6799414   0.05021219 2.786894e-02      95      100
#> 7       0.5806117     1.0043184   0.03529503 5.762264e-03      98      100
#> 8       0.6023914     1.2644573   0.07898100 4.645821e-01      96      100
#> 9       0.6312532            NA   0.07275081           NA      99      100
#> 10      0.6508829     0.5993146   0.06773871 4.801238e-03      95      100
#> 11      0.5788464     0.6213603   0.04915825 2.663809e-02      97      100
#> 12      0.6468124     0.6035463   0.07245178 1.072337e-02      94      100
#> 13      0.6251446     0.4807212   0.05426184 5.787292e-02      97      100
#> 14      0.6188912     0.6817624   0.05824064 4.004079e-03      93      100
#> 15      0.5919338     0.7614529   0.05354657 6.595587e-02      97      100
#> 16      0.5613507     0.6583231   0.03213000 2.457689e-04      97      100
#> 17      0.6236849     0.7305861   0.04435761 1.434277e-01      97      100
#> 18      0.6264511            NA   0.06284179           NA     100      100
#> 19      0.6144927     0.5261764   0.05664412 1.052463e-01      96      100
#> 20      0.6008319     0.6859677   0.04263508 2.182253e-04      97      100
#> 21      0.5635554     0.7191402   0.03664305 9.461018e-03      98      100
#> 22      0.6424141     0.5197545   0.06852739 2.995507e-04      96      100
#> 23      0.6073332     0.7546705   0.02711999 4.942132e-03      96      100
#> 24      0.5912428     0.7058357   0.03772715 8.404257e-03      97      100
#> 25      0.5952038     0.7022444   0.06222561 6.477644e-02      98      100
#> 26      0.6125505     0.6129899   0.06394321 1.193978e-01      96      100
#> 27      0.5971517     0.6725962   0.05202712 1.684229e-02      95      100
#> 28      0.6889898     0.5148882   0.11944666 8.710532e-02      95      100
#> 29      0.6307461     0.6681549   0.06965771 3.180934e-02      97      100
#> 30      0.5745665     0.6952524   0.03619395 8.675283e-05      98      100
#> 31      0.6510133     0.5635268   0.09798418 1.754955e-02      97      100
#> 32      0.6449218     0.6702390   0.06464873 9.519850e-03      97      100
#> 33      0.6150545     0.6997487   0.05695311 3.221641e-01      98      100
#> 34      0.5917212     0.4977789   0.02418171 9.103891e-03      96      100
#> 35      0.6382444     0.7079595   0.06586112 7.772585e-02      93      100
#> 36      0.6544893     0.5461159   0.06849300 6.347112e-05      98      100
#> 37      0.5501748     0.8870409   0.04106861 2.629934e-01      96      100
#> 38      0.5921413     0.5277438   0.08073973 1.092765e-01      97      100
#> 39      0.6188209     0.4917419   0.05185559 7.896564e-02      96      100
#> 40      0.6039450            NA   0.05592776           NA     100      100
#> 41      0.6203064            NA   0.05110552           NA     100      100
#> 42      0.6106214            NA   0.05178781           NA      99      100
#> 43      0.5955880            NA   0.04243729           NA     100      100
#> 44      0.5747370            NA   0.02646365           NA      99      100
#> 45      0.6583921     0.5823895   0.07777635 2.231661e-02      97      100
#> 46      0.5820562     0.5007258   0.06379088 1.241253e-02      98      100
#> 47      0.5824043     0.8174639   0.02991787 1.243261e-01      95      100
#> 48      0.6364452     0.6718347   0.04214842 6.738654e-06      98      100
#> 49      0.6233809     0.6205987   0.07573150 2.036134e-02      97      100
#> 50      0.6265057     0.5771976   0.05006710 3.564140e-02      96      100
#> 51      0.6019549     1.0322577   0.04271269 1.935636e-01      98      100
#> 52      0.5873284     1.0206650   0.03020752 3.974621e-01      95      100
#> 53      0.6075966     0.9190387   0.05573730 1.104493e-01      97      100
#> 54      0.5867269     0.7837205   0.04473057 9.549612e-03      98      100
#> 55      0.6107018     0.7542745   0.05813222 3.334544e-02      98      100
#> 56      0.6318645     0.5661120   0.08730630 3.344525e-02      98      100
#> 57      0.6120786     0.8299360   0.05352266 9.274017e-03      96      100
#> 58      0.5745840     1.0405691   0.04645757 4.041211e-01      98      100
#> 59      0.5970109     0.5164886   0.04932837 1.484567e-04      98      100
#> 60      0.6169319     0.7540305   0.04614742 2.101746e-01      97      100
#> 61      0.5763828     0.9146900   0.05367803 2.719562e-04      98      100
#> 62      0.6063179     0.7337469   0.03659796 4.423653e-04      97      100
#> 63      0.6194347     0.5034732   0.07258352 3.163319e-03      96      100
#> 64      0.6098442     0.4871387   0.02736219 7.835141e-02      96      100
#> 65      0.6549824     0.8202976   0.09916592 1.111145e-01      95      100
#> 66      0.6042767     0.5396918   0.03397521 1.072744e-06      97      100
#> 67      0.6306827     0.5941854   0.06879746 2.260482e-02      93      100
#> 68      0.5850243            NA   0.05901032           NA     100      100
#> 69      0.6079866     0.6425677   0.05090617 2.263763e-01      96      100
#> 70      0.6296933     1.0052527   0.07449102 2.225391e-01      97      100
#> 71      0.6153656     0.6168333   0.05739607 2.018176e-02      97      100
#> 72      0.5943507     0.4879466   0.03295818 6.743633e-03      94      100
#> 73      0.6168506            NA   0.06429271           NA      99      100
#> 74      0.6110138     1.0166520   0.05941725 3.233560e-01      94      100
#> 75      0.5525364     0.6208838   0.04376836 2.152457e-03      98      100
#> 76      0.6319560     0.4845695   0.08131941 1.750319e-03      98      100
#> 77      0.6291503     0.5147194   0.05587838 1.190153e-03      94      100
#> 78      0.6261146            NA   0.05247976           NA      99      100
#> 79      0.6230590     0.6339901   0.04945394 1.994300e-06      98      100
#> 80      0.6174667     0.7084393   0.05090396 2.250679e-02      91      100
#> 81      0.5792887     0.5958539   0.02671507 5.532012e-03      96      100
#> 82      0.5919843     0.6201657   0.05238880 9.800830e-02      97      100
#> 83      0.5853050     0.7440035   0.04045284 3.563879e-03      97      100
#> 84      0.6132616     0.7309189   0.06740916 1.109318e-05      97      100
#> 85      0.6172983     0.8220558   0.05050212 1.137295e-01      95      100
#> 86      0.6287234     0.6838925   0.07508635 4.835519e-02      96      100
#> 87      0.6100414     0.5296710   0.04379785 1.739903e-02      97      100
#> 88      0.5523104            NA   0.03611816           NA      99      100
#> 89      0.6238922     0.6808954   0.08154750 7.363515e-05      98      100
#> 90      0.6264018     0.5775609   0.08090841 2.956213e-02      98      100
#> 91      0.6455518     0.2694108   0.07325816 1.995317e-02      98      100
#> 92      0.5634137            NA   0.03542321           NA      99      100
#> 93      0.6047526     0.6532315   0.04793755 2.386295e-03      97      100
#> 94      0.6008524     0.7465799   0.05448639 5.067027e-07      98      100
#> 95      0.6556489     0.6475469   0.07449865 3.979689e-03      95      100
#> 96      0.6295776     0.6555077   0.06683509 2.698785e-02      96      100
#> 97      0.6006234     0.6728882   0.02856290 6.259360e-02      93      100
#> 98      0.6079324            NA   0.06675217           NA      99      100
#> 99      0.6566198     0.8364679   0.08081833 1.977806e-01      93      100
#> 100     0.6117695     0.5440552   0.05057888 4.949205e-03      96      100
```
