# =============================================================================
# Stan/R kernel parity for the four LBA single-accumulator kernels
# (inst/stan_chunks/lba_*_functions.stan), compiled once into a fixed_param
# generated-quantities program and checked against the R twins
# (.lba_lpdf_single()/.lba_lsurv_single()). The same program evaluates the
# normal lpdf at one point per branch (.lba_normal_branch_points, closed-form
# references) and the generated race families on simulated data; an
# independent start-point quadrature and a finite-difference gradient check
# follow.
#
# Grid tolerances, measured on this grid rather than assumed:
#  * comparisons are restricted to rows where the R reference is above -40
#    nats: below that a density is representationally zero and a precise
#    match between two floating-point paths says nothing about either (the
#    branch points carry their own absolute tolerances instead);
#  * normal, gamma, lognormal and Frechet with A/gap <= 6 at 1e-6 nats (the
#    normal survivor differs from its twin by up to 7.5e-7);
#  * Frechet with A/gap > 6 at 5 nats: its 16-point rule drifts by up to
#    about 3 nats there, and 5 still catches a regression ten times worse.
# =============================================================================

.lba_kernel_stan_model <- local({
  mod <- NULL
  function(family_calls) {
    if (is.null(mod)) {
      sc_dir <- system.file("stan_chunks", package = "bmm")
      rl <- function(f) paste(readLines(file.path(sc_dir, paste0(f, ".stan"))), collapse = "\n")
      families <- unlist(lapply(names(.lba_family_drifts), function(dist) {
        c(if (dist != "normal") .lba_family_function(dist, "simple", .lba_family_cat_names$simple),
          .lba_family_function(dist, "custom", .lba_family_cat_names$custom))
      }))
      funs <- paste(
        c(.lba_stan_code("lba_normal_simple", .lba_family_cat_names$simple, "normal"),
          rl("lba_lognormal_functions"), rl("lba_gamma_functions"), rl("lba_frechet_functions"),
          families),
        collapse = "\n"
      )
      prog <- paste0(
        "functions {\n", funs, "\n}\n",
        "data {\n",
        "  int N;\n  vector[N] t;\n  vector[N] v;\n  vector[N] b;\n  vector[N] A;\n",
        "  vector[N] s;\n  array[N] int dist;\n",
        "  int NF;\n  int NC;\n",
        paste0("  vector[NF] f_", c("rt", "mu", "d1", "d2", "d3", "gap", "sp", "ndt", "s"), ";\n",
               collapse = ""),
        paste0("  array[NF] int f_", c("resp", "n1", "n2", "n3"), ";\n", collapse = ""),
        "}\n",
        "generated quantities {\n",
        "  vector[N] bmm_lpdf;\n  vector[N] bmm_lsurv;\n  vector[NC] bmm_family;\n",
        paste0("  ", family_calls, "\n", collapse = ""),
        "  for (i in 1:N) {\n",
        "    if (dist[i] == 1) {\n",
        "      bmm_lpdf[i] = lba_normal_single_lpdf(t[i] | v[i], b[i], A[i], s[i]);\n",
        "      bmm_lsurv[i] = lba_normal_single_lccdf(t[i] | v[i], b[i], A[i], s[i]);\n",
        "    } else if (dist[i] == 2) {\n",
        "      bmm_lpdf[i] = lba_gamma_single_lpdf(t[i] | v[i], b[i], A[i], s[i]);\n",
        "      bmm_lsurv[i] = lba_gamma_single_lccdf(t[i] | v[i], b[i], A[i], s[i]);\n",
        "    } else if (dist[i] == 3) {\n",
        "      bmm_lpdf[i] = lba_lognormal_single_lpdf(t[i] | v[i], b[i], A[i], s[i]);\n",
        "      bmm_lsurv[i] = lba_lognormal_single_lccdf(t[i] | v[i], b[i], A[i], s[i]);\n",
        "    } else {\n",
        "      bmm_lpdf[i] = lba_frechet_single_lpdf(t[i] | v[i], b[i], A[i], s[i]);\n",
        "      bmm_lsurv[i] = lba_frechet_single_lccdf(t[i] | v[i], b[i], A[i], s[i]);\n",
        "    }\n",
        "  }\n",
        "}\n"
      )
      mod <<- cmdstanr::cmdstan_model(
        cmdstanr::write_stan_file(prog, dir = tempdir()),
        compile = TRUE, quiet = TRUE
      )
    }
    mod
  }
})

.lba_kernel_grid <- function() {
  ts <- c(0.001, 0.02, 0.5, 5)
  As <- c(1e-3, 0.5, 2)
  gaps <- c(1e-3, 0.5)
  vs <- list(
    normal = c(-3, -0.3, 1, 3), gamma = c(0.5, 2, 4),
    lognormal = c(-1, 0.5), frechet = c(0.8, 3)
  )
  grid <- do.call(rbind, lapply(names(vs), function(dist) {
    g <- expand.grid(t = ts, v = vs[[dist]], A = As, gap = gaps,
                     KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    g$branch <- NA_character_
    g$ref_lpdf <- NA_real_
    g$dist <- dist
    g
  }))
  points <- .lba_normal_branch_points
  points$dist <- "normal"
  grid <- rbind(grid, points[names(grid)])
  grid$b <- grid$gap + grid$A
  grid$s <- 1
  grid
}

# Race families as .lba_stan_code() generates them, each case a data set drawn
# from the LBA with one accumulator per count. simple_11 is September's design:
# two categories, counts (1, 1), gap = sp = 0.5, ndt = 0.2, 300 trials. The
# other two are two halves of 150 trials that differ in drifts, counts, gap,
# sp and ndt, with gap != sp, so that exchanged counts or parameters, or a
# column read at [1] instead of per trial, change the lp: simple_12 has counts
# (1, 2) then (2, 1), custom (2, 3, 4) then (3, 2, 2). One seed for all
# distributions; their drifts keep the sets apart.
.lba_family_cat_names <- list(simple = c("driftc", "drifte"), custom = c("left", "centre", "right"))

.lba_family_drifts <- list(
  normal = c(3, 1.5, 1), gamma = c(3, 1.5, 1),
  lognormal = c(1, 0.4, 0.2), frechet = c(3, 2, 1.5)
)

.lba_family_cases <- function() {
  draw <- function(n, drift, counts, par, dist) {
    d <- rlba(n, drift = rep(drift, counts), gap = par$gap, sp = par$sp,
              ndt = par$ndt, distribution = dist)
    d$category <- rep(seq_along(counts), counts)[d$response]
    list(data = d, drift = drift, counts = counts, par = par)
  }
  first <- list(gap = 0.5, sp = 0.3, ndt = 0.2)
  second <- list(gap = 0.6, sp = 0.45, ndt = 0.25)
  cases <- lapply(names(.lba_family_drifts), function(dist) {
    dr <- .lba_family_drifts[[dist]]
    dr2 <- if (dist == "lognormal") dr - 0.2 else 0.8 * dr
    withr::with_seed(7, list(
      simple_11 = list(draw(300, dr[1:2], c(1, 1), list(gap = 0.5, sp = 0.5, ndt = 0.2), dist)),
      simple_12 = list(draw(150, dr[1:2], c(1, 2), first, dist),
                       draw(150, dr2[1:2], c(2, 1), second, dist)),
      custom = list(draw(150, dr, c(2, 3, 4), first, dist),
                    draw(150, dr2, c(3, 2, 2), second, dist))
    ))
  })
  names(cases) <- names(.lba_family_drifts)
  cases
}

# the family function of .lba_stan_code()'s output, which ends with it, so
# that the four distributions share one copy of the helper chunks
.lba_family_function <- function(dist, version, cat_names) {
  family_name <- paste0("lba_", dist, "_", version)
  code <- .lba_stan_code(family_name, cat_names, dist)
  substring(code, regexpr(paste0("real ", family_name, "_lpdf("), code, fixed = TRUE))
}

# the cases stacked into one data set, with one family call per case
.lba_family_stack <- function(cases) {
  flat <- unlist(cases, recursive = FALSE)
  halves <- unlist(flat, recursive = FALSE)
  len <- vapply(flat, function(x) sum(vapply(x, function(h) nrow(h$data), integer(1))), integer(1))
  last <- cumsum(len)
  first <- last - len + 1L
  col <- function(f) unlist(lapply(halves, function(h) f(h, nrow(h$data))), use.names = FALSE)
  data <- list(
    NF = sum(len), NC = length(flat),
    f_rt = col(function(h, n) h$data$rt),
    f_mu = rep(0, sum(len)),
    f_resp = col(function(h, n) h$data$category)
  )
  for (k in 1:3) {
    data[[paste0("f_d", k)]] <- col(function(h, n) rep(c(h$drift, 0)[k], n))
    data[[paste0("f_n", k)]] <- col(function(h, n) rep(as.integer(c(h$counts, 0)[k]), n))
  }
  for (p in c("gap", "sp", "ndt")) {
    data[[paste0("f_", p)]] <- col(function(h, n) rep(h$par[[p]], n))
  }
  data$f_s <- rep(1, sum(len))
  calls <- vapply(seq_along(flat), function(i) {
    n_cats <- length(flat[[i]][[1]]$counts)
    version <- if (n_cats == 2) "simple" else "custom"
    dist <- sub("\\..*", "", names(flat)[i])
    rows <- paste0("[", first[i], ":", last[i], "]")
    args <- paste0("f_", c("mu", paste0("d", seq_len(n_cats)), "gap", "sp", "ndt", "s", "resp",
                           paste0("n", seq_len(n_cats))), rows)
    paste0("bmm_family[", i, "] = lba_", dist, "_", version, "_lpdf(f_rt", rows, " | ",
           paste(args, collapse = ", "), ");")
  }, character(1))
  list(data = data, calls = calls, names = names(flat))
}

# One fixed_param sample of the whole grid, cached: the grid and R twins never
# change within a test run, so every test_that below reuses this single call.
.lba_kernel_results <- local({
  res <- NULL
  function() {
    if (is.null(res)) {
      G <- .lba_kernel_grid()
      dist_code <- c(normal = 1L, gamma = 2L, lognormal = 3L, frechet = 4L)
      fam <- .lba_family_stack(.lba_family_cases())
      mod <- .lba_kernel_stan_model(fam$calls)
      dat <- c(list(N = nrow(G), t = G$t, v = G$v, b = G$b, A = G$A, s = G$s,
                    dist = unname(dist_code[G$dist])), fam$data)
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
      attr(G, "family") <- stats::setNames(get_col("bmm_family"), fam$names)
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
})

test_that("Stan gamma LBA kernel matches the R kernel on the grid", {
  skip_unless_stan_tests()
  skip_on_cran()

  G <- .lba_kernel_results()
  d <- G[G$dist == "gamma", ]
  ok_lpdf <- .lba_kernel_meaningful(d$r_lpdf)
  ok_lsurv <- .lba_kernel_meaningful(d$r_lsurv)

  expect_gt(sum(ok_lpdf), 0)
  expect_lt(max(abs(d$stan_lpdf[ok_lpdf] - d$r_lpdf[ok_lpdf])), 1e-6)
  expect_lt(max(abs(d$stan_lsurv[ok_lsurv] - d$r_lsurv[ok_lsurv])), 1e-6)
})

test_that("Stan lognormal LBA kernel matches the R kernel on the grid", {
  skip_unless_stan_tests()
  skip_on_cran()

  G <- .lba_kernel_results()
  d <- G[G$dist == "lognormal", ]
  ok_lpdf <- .lba_kernel_meaningful(d$r_lpdf)
  ok_lsurv <- .lba_kernel_meaningful(d$r_lsurv)

  expect_gt(sum(ok_lpdf), 0)
  expect_lt(max(abs(d$stan_lpdf[ok_lpdf] - d$r_lpdf[ok_lpdf])), 1e-6)
  expect_lt(max(abs(d$stan_lsurv[ok_lsurv] - d$r_lsurv[ok_lsurv])), 1e-6)
})

test_that("Stan frechet LBA kernel matches the R kernel where A/gap <= 6", {
  skip_unless_stan_tests()
  skip_on_cran()

  G <- .lba_kernel_results()
  d <- G[G$dist == "frechet" & (G$A / G$gap) <= 6, ]
  ok_lpdf <- .lba_kernel_meaningful(d$r_lpdf)
  ok_lsurv <- .lba_kernel_meaningful(d$r_lsurv)

  expect_gt(sum(ok_lpdf), 0)
  expect_lt(max(abs(d$stan_lpdf[ok_lpdf] - d$r_lpdf[ok_lpdf])), 1e-6)
  expect_lt(max(abs(d$stan_lsurv[ok_lsurv] - d$r_lsurv[ok_lsurv])), 1e-6)
})

test_that("Stan frechet LBA kernel stays within its documented envelope where A/gap > 6", {
  skip_unless_stan_tests()
  skip_on_cran()

  G <- .lba_kernel_results()
  d <- G[G$dist == "frechet" & (G$A / G$gap) > 6, ]
  ok_lpdf <- .lba_kernel_meaningful(d$r_lpdf)
  ok_lsurv <- .lba_kernel_meaningful(d$r_lsurv)

  expect_gt(sum(ok_lpdf), 0)
  expect_lt(max(abs(d$stan_lpdf[ok_lpdf] - d$r_lpdf[ok_lpdf])), 5)
  expect_lt(max(abs(d$stan_lsurv[ok_lsurv] - d$r_lsurv[ok_lsurv])), 5)
})

# Absolute tolerances per point (.lba_normal_branch_points); before the series
# the two series points were off by 6.9e-7 and 5.9e-9
test_that("Stan normal LBA lpdf matches a closed form on every branch", {
  skip_unless_stan_tests()
  skip_on_cran()

  d <- .lba_kernel_results()
  d <- d[!is.na(d$branch), ]
  expect_identical(d$branch, .lba_normal_branch_points$branch)
  for (i in seq_len(nrow(d))) {
    expect_lt(abs(d$stan_lpdf[i] - d$ref_lpdf[i]), .lba_normal_branch_points$tol[i], label = d$branch[i])
  }
})

# Expected: sum(dlba(log = TRUE)) over the race of all accumulators of a case,
# plus log(n) of the winner's category per trial, on the draws of
# .lba_family_cases(). The R and Stan kernels agree on these sets to 1.6e-13
# relative (gamma) and 4.8e-15 (the others); a family that counts a category
# wrongly is off by about log(2) per trial.
test_that("generated LBA families equal the race density of their accumulators", {
  skip_unless_stan_tests()
  skip_on_cran()

  expected <- c(
    normal.simple_11 = 184.377755400365, normal.simple_12 = 224.388338751899,
    normal.custom = 320.303798671168,
    gamma.simple_11 = 20.5433214490832, gamma.simple_12 = 112.55543143727,
    gamma.custom = 164.739857185403,
    lognormal.simple_11 = -77.6012065227148, lognormal.simple_12 = 26.7895300280186,
    lognormal.custom = 95.1534987497443,
    frechet.simple_11 = -174.049506150915, frechet.simple_12 = -113.477685157956,
    frechet.custom = -66.0360483145746
  )
  family_lp <- attr(.lba_kernel_results(), "family")
  expect_named(family_lp, names(expected))
  for (nm in names(expected)) {
    expect_lt(abs(family_lp[[nm]] / expected[[nm]] - 1), 1e-11, label = nm)
  }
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
# piecewise approximation), were off by 17 %, 7 %, 2.2 % and 0.17 %.
test_that("Stan normal LBA lpdf drift gradient matches finite differences", {
  skip_unless_stan_tests()
  skip_on_cran()

  sc_dir <- system.file("stan_chunks", package = "bmm")
  rl <- function(f) paste(readLines(file.path(sc_dir, paste0(f, ".stan"))), collapse = "\n")
  prog <- paste0(
    "functions {\n", rl("lba_shared_functions"), "\n", rl("lba_normal_functions"), "\n}\n",
    "data { real t; real b; real A; real s; }\n",
    "parameters { real v; }\n",
    "model { target += lba_normal_single_lpdf(t | v, b, A, s); }\n"
  )
  mod <- cmdstanr::cmdstan_model(
    cmdstanr::write_stan_file(prog, dir = tempdir()),
    compile = TRUE, quiet = TRUE
  )

  pts <- data.frame(
    t = c(4.6415888, 10, 4.6415888, 0.4641589),
    v = c(-2, -2, 3, 8),
    b = 0.3, A = 0.25,
    s = c(0.3, 0.3, 1, 2.5)
  )
  for (i in seq_len(nrow(pts))) {
    # error = 1 keeps cmdstan from aborting at its own 1e-6 threshold so the
    # expectation below sees the numbers
    invisible(utils::capture.output(diag <- mod$diagnose(
      data = as.list(pts[i, c("t", "b", "A", "s")]),
      init = list(list(v = pts$v[i])), error = 1
    )))
    g <- diag$gradients()
    expect_lt(abs(g$error), 1e-4 * max(abs(g$finite_diff), 1e-3))
  }
})
