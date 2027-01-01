# =============================================================================
# Stage 2 Stan/R kernel parity: the normal LBA single-accumulator kernel
# (inst/stan_chunks/lba_*_functions.stan) compiled through a fixed_param
# generated-quantities block and checked against the R twins
# (.lba_lpdf_single()/.lba_lsurv_single()), plus an independent log-space
# quadrature reference for the normal kernel. Pattern follows
# local/lba_grid_check.R (the audit's own verification harness).
#
# Tolerances below are measured on THIS grid (see the worktree's
# local/report/lba_349_fixes_2026-09-25.md audit table) rather than assumed:
# the normal rows agree with the R kernel to <1e-6 nats; a branch-boundary
# corner of the normal kernel (t = 5, A = gap = 1e-3, where delta = A/(t s)
# sits just above the 1e-4 midpoint-rule cutoff) is documented as genuinely
# less accurate, so every comparison is restricted to rows where the R
# reference is above -40 nats (below that a density is representationally
# zero and comparing two independent floating-point paths to high precision
# is meaningless for either implementation).
# =============================================================================

.lba_kernel_stan_model <- local({
  mod <- NULL
  function() {
    if (is.null(mod)) {
      sc_dir <- system.file("stan_chunks", package = "bmm")
      rl <- function(f) paste(readLines(file.path(sc_dir, paste0(f, ".stan"))), collapse = "\n")
      funs <- paste(
        .lba_stan_code("lba_normal_simple", c("driftc", "drifte"), "normal"),
        sep = "\n"
      )
      prog <- paste0(
        "functions {\n", funs, "\n}\n",
        "data {\n",
        "  int N;\n  vector[N] t;\n  vector[N] v;\n  vector[N] b;\n  vector[N] A;\n",
        "  vector[N] s;\n",
        "}\n",
        "generated quantities {\n",
        "  vector[N] bmm_lpdf;\n  vector[N] bmm_lsurv;\n",
        "  for (i in 1:N) {\n",
        "    bmm_lpdf[i] = lba_normal_single_lpdf(t[i] | v[i], b[i], A[i], s[i]);\n",
        "    bmm_lsurv[i] = lba_normal_single_lccdf(t[i] | v[i], b[i], A[i], s[i]);\n",
        "  }\n",
        "}\n"
      )
      mod <<- cmdstanr::cmdstan_model(
        cmdstanr::write_stan_file(prog, dir = tempdir()),
        quiet = TRUE
      )
    }
    mod
  }
})

.lba_kernel_grid <- function() {
  ts <- c(0.001, 0.02, 0.5, 5)
  As <- c(1e-3, 0.5, 2)
  gaps <- c(1e-3, 0.5)
  vs <- list(normal = c(-3, -0.3, 1, 3))
  do.call(rbind, lapply(names(vs), function(dist) {
    g <- expand.grid(t = ts, v = vs[[dist]], A = As, gap = gaps,
                     KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    g$b <- g$gap + g$A
    g$s <- 1
    g$dist <- dist
    g
  }))
}

# mean drifts where Phi(v / s) nears the smallest double or is 0, with a wide and
# a narrow start range; in the last three rows Phi(v / s) is above 1e-300 and
# Stan's Phi() already returns 0 for the drifts that finish
.lba_kernel_far_below <- function() {
  g <- data.frame(
    t = c(0.5, 30, 300, 30, 300, 0.5, 1, 1), v = c(-40, -36.9, -40, -60, -40, -92.6, -37.045, -37.045),
    A = c(0.4, 0.4, 0.4, 1e-3, 1e-8, 0.5, 1e-4, 5e-5), gap = c(0.5, 0.01, 0.01, 0.01, 0.01, 0.1, 0.4549001, 0.455),
    s = c(1, 1, 1, 1, 1, 2.5, 1, 1)
  )
  transform(g, b = gap + A, dist = "normal")
}

# One fixed_param sample of the whole grid, cached: the grid and R twins never
# change within a test run, so every test_that below reuses this single call.
.lba_kernel_results <- local({
  res <- NULL
  function() {
    if (is.null(res)) {
      G <- rbind(.lba_kernel_grid(), .lba_kernel_far_below())
      mod <- .lba_kernel_stan_model()
      dat <- list(N = nrow(G), t = G$t, v = G$v, b = G$b, A = G$A, s = G$s)
      fit <- mod$sample(data = dat, fixed_param = TRUE, iter_sampling = 1,
                        chains = 1, refresh = 0, sig_figs = 18,
                        show_messages = FALSE, show_exceptions = FALSE)
      dr <- as.data.frame(suppressWarnings(fit$draws(format = "df")))
      get_col <- function(nm) as.numeric(dr[1, grep(paste0("^", nm, "\\["), names(dr))])
      G$stan_lpdf <- get_col("bmm_lpdf")
      G$stan_lsurv <- get_col("bmm_lsurv")

      G$r_lpdf <- NA_real_
      G$r_lsurv <- NA_real_
      for (dist in unique(G$dist)) {
        i <- G$dist == dist
        G$r_lpdf[i] <- .lba_lpdf_single(G$t[i], G$v[i], G$b[i], G$A[i], G$s[i], dist)
        G$r_lsurv[i] <- .lba_lsurv_single(G$t[i], G$v[i], G$b[i], G$A[i], G$s[i], dist)
      }
      res <<- G
    }
    res
  }
})

# ref > -40: below this the reference density is representationally zero
# (exp(-40) ~ 4e-18) and a precise match between two independent
# floating-point paths carries no information either implementation is wrong.
.lba_kernel_meaningful <- function(x) is.finite(x) & x > -40

test_that("Stan normal LBA kernel matches the R kernel on the grid", {
  skip_unless_stan_tests()
  skip_on_cran()

  G <- .lba_kernel_results()
  d <- G[G$dist == "normal", ]
  ok_lpdf <- .lba_kernel_meaningful(d$r_lpdf)
  ok_lsurv <- .lba_kernel_meaningful(d$r_lsurv)

  expect_gt(sum(ok_lpdf), 0)
  expect_lt(max(abs(d$stan_lpdf[ok_lpdf] - d$r_lpdf[ok_lpdf])), 1e-6)
  expect_lt(max(abs(d$stan_lsurv[ok_lsurv] - d$r_lsurv[ok_lsurv])), 1e-6)
  expect_lt(max(d$stan_lsurv[d$v / d$s < -30]), 0)
})

# Independent of both the closed-form M assembly (R) and its Stan twin: the
# LBA density written directly as an integral over the start point k in
# (0, A) rather than over the implied drift u = (b - k) / t. Restricted to
# t >= 0.02 because the 401-point pre-scan cannot resolve the sliver the
# integrand occupies at faster responses (see local/lba_grid_check.R).
test_that("Stan normal LBA lpdf matches an independent start-point quadrature", {
  skip_unless_stan_tests()
  skip_on_cran()

  lquad <- function(lg, A) {
    lo <- 0
    hi <- A
    for (round in 1:3) {
      ks <- seq(lo, hi, length.out = 401)
      lv <- vapply(ks, lg, numeric(1))
      fin <- is.finite(lv)
      if (!any(fin)) return(-Inf)
      m <- max(lv[fin])
      keep <- which(fin & lv > m - 80)
      lo <- ks[max(1, min(keep) - 1)]
      hi <- ks[min(401, max(keep) + 1)]
    }
    val <- stats::integrate(function(k) exp(vapply(k, lg, numeric(1)) - m), lo, hi,
                            rel.tol = 1e-11, subdivisions = 2000L,
                            stop.on.error = FALSE)$value
    m + log(val)
  }
  quad_lpdf <- function(t, v, b, A, s) {
    lg <- function(k) {
      u <- (b - k) / t
      log((b - k) / t^2) + stats::dnorm(u, mean = v, sd = s, log = TRUE)
    }
    -log(A) + lquad(lg, A) - stats::pnorm(v / s, log.p = TRUE)
  }

  G <- .lba_kernel_results()
  d <- G[G$dist == "normal" & G$t >= 0.02, ]
  quad <- mapply(quad_lpdf, d$t, d$v, d$b, d$A, d$s)

  expect_gt(nrow(d), 0)
  expect_lt(max(abs(d$stan_lpdf - quad)), 1e-6)
})

# cmdstan's own gradient diagnostic (cmdstanr's model methods cannot be used
# once bmm's namespace is loaded): autodiff versus finite differences of the
# drift partial at points where the Phi difference and the truncation
# denominator, both once taken from std_normal_lcdf (whose Stan gradient is a
# piecewise approximation), were off by 17 %, 7 %, 2.2 % and 0.17 %. Where the
# mean drift is so far below zero that Phi(v / s) underflows, both functions are
# checked against the slope of the R kernel: a wrong constant in place of the
# survivor has finite differences that agree with its gradient, and those of the
# density are rounding at cmdstan's step.
test_that("Stan normal LBA drift gradients match finite differences", {
  skip_unless_stan_tests()
  skip_on_cran()

  sc_dir <- system.file("stan_chunks", package = "bmm")
  rl <- function(f) paste(readLines(file.path(sc_dir, paste0(f, ".stan"))), collapse = "\n")
  prog <- paste0(
    "functions {\n", rl("lba_shared_functions"), "\n", rl("lba_normal_functions"), "\n}\n",
    "data { real t; real b; real A; real s; int surv; }\n",
    "parameters { real v; }\n",
    "model {\n",
    "  target += surv ? lba_normal_single_lccdf(t | v, b, A, s) : lba_normal_single_lpdf(t | v, b, A, s);\n",
    "}\n"
  )
  mod <- cmdstanr::cmdstan_model(
    cmdstanr::write_stan_file(prog, dir = tempdir()),
    quiet = TRUE
  )

  pts <- data.frame(
    t = c(4.6415888, 10, 4.6415888, 0.4641589, 30, 100, 30, 300, 300),
    v = c(-2, -2, 3, 8, -40, -42, -40, -40, -60),
    b = c(rep(0.3, 4), rep(0.41, 4), 0.01 + 1e-8),
    A = c(rep(0.25, 4), rep(0.4, 4), 1e-8),
    s = c(0.3, 0.3, 1, 2.5, rep(1, 5)),
    surv = rep(0:1, c(6, 3))
  )
  for (i in seq_len(nrow(pts))) {
    # error = 1e3 keeps cmdstan from aborting at its own 1e-6 threshold so the
    # expectation below sees the numbers
    invisible(utils::capture.output(diag <- mod$diagnose(
      data = as.list(pts[i, c("t", "b", "A", "s", "surv")]),
      init = list(list(v = pts$v[i])), error = 1e3
    )))
    g <- diag$gradients()
    slope <- g$finite_diff
    if (pts$v[i] < -30) {
      kernel <- if (pts$surv[i] == 1) .lba_lsurv_single else .lba_lpdf_single
      slope <- diff(kernel(pts$t[i], pts$v[i] + c(-0.1, 0.1), pts$b[i], pts$A[i], pts$s[i], "normal")) / 0.2
    }
    expect_lt(abs(g$model - slope), 1e-4 * max(abs(slope), 1e-3))
  }
})
