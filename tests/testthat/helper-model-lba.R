# the cases the shared tests run for lba; see helper-model-cases.R
model_cases_lba <- function() {
  lba_data <- data.frame(
    rt = c(0.6, 0.8, 1.1, 0.7, 0.9, 0.65), response = c(1, 3, 1, 2, 1, 1),
    choice = c("left", "right", "left", "right", "right", "left"),
    n_left = c(1L, 1L, 2L, 2L, 1L, 2L), n_right = c(2L, 1L, 1L, 2L, 1L, 1L),
    cond = factor(rep(c("a", "b"), 3))
  )
  custom_formula <- bmf(left ~ 1, right ~ 1 + cond, gap ~ 1, sp ~ 1, ndt ~ 1)
  sim <- withr::with_seed(1, rlba(20, drift = c(2, 1), gap = 0.5, sp = 0.5, ndt = 0.2))
  sim$label <- c("a", "z")[sim$response]
  observables_custom <- bmf(a ~ 1, z ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
  re_data <- transform(sim, id = rep(1:2, each = 10))
  re_shared <- bmf(gap ~ 1 + (1 | id), sp ~ 1 + (1 | id), ndt ~ 1 + (1 | id))
  re_formula <- bmf(driftc ~ 1 + (1 | id), drifte ~ 1 + (1 | id)) + re_shared
  re_custom <- bmf(a ~ 1 + (1 | id), z ~ 1 + (1 | id)) + re_shared
  simple <- lba("rt", "response", n_choices = 2)
  custom <- lba("rt", "label", version = "custom")
  # the normal drift is the default; a lognormal drift needs gap or sp fixed
  gamma <- lba("rt", "response", n_choices = 2, distribution = "gamma")
  frechet <- lba("rt", "response", n_choices = 2, distribution = "frechet")
  lognormal <- lba("rt", "response", n_choices = 2, distribution = "lognormal")
  re_lognormal <- bmf(driftc ~ 1 + (1 | id), drifte ~ 1 + (1 | id), gap = -0.5, sp ~ 1 + (1 | id),
                      ndt ~ 1 + (1 | id))
  sd_log <- c(driftc = "exponential(2)", drifte = "exponential(2)", gap = "exponential(2)",
              sp = "exponential(2)", ndt = "exponential(2)")

  list(
    # the frame keeps only the vint() columns: the response and the
    # accumulator columns come back from them
    stored_frame = list(
      lba = list(
        model = lba("rt", "response", n_choices = 3),
        formula = bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1),
        data = lba_data
      ),
      # update() works on the fit's model, which check_model() has given the
      # category names of the formula
      lba_custom = list(
        model = check_model(
          lba("rt", "choice", version = "custom",
              accumulators = c(left = "n_left", right = "n_right")),
          lba_data, custom_formula
        ),
        formula = custom_formula, data = lba_data
      )
    ),
    sd_default = list(
      lba = list(
        model = simple, formula = re_formula, data = re_data,
        sd = c(driftc = "exponential(1)", drifte = "exponential(1)", gap = "exponential(2)",
               sp = "exponential(2)", ndt = "exponential(2)")
      ),
      lba_custom = list(
        model = custom, formula = re_custom, data = re_data,
        sd = c(a = "exponential(1)", z = "exponential(1)", gap = "exponential(2)",
               sp = "exponential(2)", ndt = "exponential(2)")
      ),
      lba_gamma = list(model = gamma, formula = re_formula, data = re_data, sd = sd_log),
      lba_frechet = list(model = frechet, formula = re_formula, data = re_data, sd = sd_log),
      lba_lognormal = list(model = lognormal, formula = re_lognormal, data = re_data,
                           sd = sd_log[names(sd_log) != "gap"])
    ),
    init = list(
      lba = list(model = simple, formula = re_formula, data = re_data),
      lba_custom = list(model = custom, formula = re_custom, data = re_data),
      lba_gamma = list(model = gamma, formula = re_formula, data = re_data),
      lba_frechet = list(model = frechet, formula = re_formula, data = re_data),
      lba_lognormal = list(model = lognormal, formula = re_lognormal, data = re_data)
    ),
    # the custom version learns its accumulators from the formula, so it has no
    # closed set of names to refuse
    links = list(
      lba = list(model = simple, settable = c("driftc", "drifte", "gap", "sp", "ndt", "s")),
      lba_custom = list(model = custom, settable = NULL)
    ),
    check_data = list(
      lba = list(
        model = lba("rt", "response", n_choices = 2),
        data = data.frame(rt = rep(c(0.6, 0.8), 25), response = rep(1:2, 25))
      )
    ),
    simulate = list(
      lba_simple = list(
        model = lba("rt", "response", n_choices = 3),
        pars = list(driftc = 1.5, drifte = 0.5, gap = -0.7, sp = -0.7, ndt = -1.6),
        design = data.frame(id = rep(1:2, 25)),
        formula = bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1),
        simulate_pars = list(driftc = 1.5, drifte = 0.5, gap = -0.7, sp = -0.7, ndt = -1.6, s = 0)
      ),
      # the custom model is checked against its formula, which names its categories;
      # one accumulator more for the first category on every other trial
      lba_custom = list(
        model = check_model(
          lba("rt", "choice", version = "custom", accumulators = c(left = "n_left", right = "n_right")),
          NULL, bmf(left ~ 1, right ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
        ),
        pars = list(left = 1.5, right = 0.5, gap = -0.7, sp = -0.7, ndt = -1.6),
        design = data.frame(n_left = rep(1:2, 25), n_right = 1L),
        formula = bmf(left ~ 1, right ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1),
        simulate_pars = list(left = 1.5, right = 0.5, gap = -0.7, sp = -0.7, ndt = -1.6, s = 0)
      ),
      lba_gamma = list(
        model = gamma, design = data.frame(id = rep(1:2, 25)),
        pars = list(driftc = 1, drifte = 0.5, gap = -0.7, sp = -0.7, ndt = -1.6),
        formula = bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1),
        simulate_pars = list(driftc = 1, drifte = 0.5, gap = -0.7, sp = -0.7, ndt = -1.6, s = 0)
      ),
      lba_frechet = list(
        model = frechet, design = data.frame(id = rep(1:2, 25)),
        pars = list(driftc = 0.5, drifte = 1, gap = -0.7, sp = -0.7, ndt = -1.6),
        formula = bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1),
        simulate_pars = list(driftc = 0.5, drifte = 1, gap = -0.7, sp = -0.7, ndt = -1.6, s = 0)
      ),
      lba_lognormal = list(
        model = lognormal, design = data.frame(id = rep(1:2, 25)),
        pars = list(driftc = 0.5, drifte = -0.2, gap = -0.5, sp = -0.7, ndt = -1.6),
        formula = bmf(driftc ~ 1, drifte ~ 1, gap = -0.5, sp ~ 1, ndt ~ 1),
        simulate_pars = list(driftc = 0.5, drifte = -0.2, gap = -0.5, sp = -0.7, ndt = -1.6, s = 0)
      )
    ),
    observables = list(
      lba = list(
        model = lba(rt = "rt", response = "response", n_choices = 2),
        data = sim, formula = bmf(driftc ~ 1, drifte ~ 1, gap ~ 1, sp ~ 1, ndt ~ 1)
      ),
      lba_custom = list(
        model = check_model(lba(rt = "rt", response = "label", version = "custom"),
                            NULL, observables_custom),
        data = sim, formula = observables_custom
      )
    )
  )
}

# One point per branch of the normal-drift lpdf (Stan lba_normal_single_lpdf,
# R .lba_normal_lpdf()), with s = 1 and b = A + gap, its log density from the
# closed form at 600 digits (mpmath), and an absolute tolerance. The linear
# point's own error is 2.6e-10 in Stan (its rounding envelope there is
# 8.7e-10), hence 1e-9 there; the two series points failed 1e-10 before the
# series (errors 6.9e-7 and 5.9e-9). At the second five-term point the fourth
# term of the series is 4.6e-10.
.lba_normal_branch_points <- data.frame(
  branch = c("three-term series", "five-term series", "midpoint rule", "linear", "log space",
             "five-term series, fourth term"),
  t = c(20, 10, 5, 2, 0.001, 1),
  v = c(6, 6, 6, 6, 8, 22.50525),
  A = c(0.003, 0.01, 3e-4, 0.01, 0.001, 0.0105),
  gap = c(1e-4, 1e-4, 1e-4, 0.001, 0.05, 0.5),
  ref_lpdf = c(-31.347534086214377, -28.798582301415711, -30.431527994136459,
               -25.399040912705197, -875.83692042030439, -243.59902305782229),
  tol = c(1e-10, 1e-10, 1e-10, 1e-9, 1e-10, 1e-10)
)
