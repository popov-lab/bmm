# 0004: Test tiers, a time budget, and rules for the test suite

- **Status:** accepted
- **Date:** 2026-10-13
- **Issues:** #422, #123

## Context

R CMD check on GitHub Actions has a 30-minute limit on the check step. On
the develop run of 2026-10-12 (commit 8e772d9c6) the tests alone took
26 min on Windows, 15 on Ubuntu and 15 on macOS; the rest of the check took
about 2 min. The MPT pull requests #486–#489 timed out on Windows. The
suite grew from 2,284 lines in 16 files (v1.2.0) to 24,617 lines in 42
files on develop (8e772d9c6), and the open pull requests for 1.4.0 add
thousands more.

Measured on 2026-10-13, on develop (8e772d9c6, or 42fb3e92 after #544)
unless stated:

- On a developer machine the suite ran sequentially in 458 s on 8e772d9c6
  and in 450 s on 42fb3e92. With four testthat workers it ran in 181 s on
  42fb3e92, which sets no start order, and in 126 to 129 s (three runs) on
  this record's pull request, which adds `Config/testthat/start-first` to
  start the long files first. No run had a failure.
- Twenty-one tests need CmdStan on every run (#545 added two more on
  2026-10-13): eighteen tests at the
  fourteen `cmdstanr::cmdstan_model()` sites (R-against-Stan parity and
  gradient checks), two `bmm_setup()` tests (one of them the smoke test),
  and one sampled fit with its refit in `test-update.R`. They skip on CRAN
  and where CmdStan is not installed. R CMD check installed CmdStan on all
  three OS for every event, so they ran everywhere; a compile is cheap on
  Linux and slow on the Windows runner.
- A mock-backend fit (`backend = "mock", mock_fit = 1`) costs 0.2 to 1.1 s
  on 50 rows and 0.2 to 1.3 s on all 15,200 rows of `oberauer_lin_2017`,
  depending on the model (`sdm()` fastest, `imm()` slowest of the four
  timed; measured on this record's pull request, which does not change the
  fit path). The data size adds at most about 0.3 s. Several files fit the
  full dataset.
- The fixture-based tests (`tests/testthat/assets/`) never run on CI: the
  folder is build-ignored and R CMD check tests the built tarball, so 141 of
  the 153 skips of the 2026-10-12 develop run are those tests.
- `tests/internal/` holds 34 MB of tracked reference fits from February
  2024 (bmm 0.2.1–0.4.8), compared by eye in an Rmd; ADR 0003 left its fate
  to #422. No test in `tests/testthat` reads them (the `restructure()` test
  that would read one always skips); `tests/local/test-summary-fits.R`
  reads one.

Issue #123 asks for tests that run like testthat but only locally, in the
way brms keeps `tests/local/`. Issue #422 schedules a consolidation of the
suite after the 1.4.0 feature freeze, because it touches the files the open
pull requests edit.

## Decision

Tests are placed in four tiers, each with a mechanism that decides where it
runs:

| Tier | Content | Runs | Mechanism |
| --- | --- | --- | --- |
| Unit and mock pipeline | pure R, mock-backend fits on small data, `stancode()` and `standata()` content, priors, inits | every pull request and push, three OS, inside R CMD check, four workers | `Config/testthat/parallel: true`, `TESTTHAT_CPUS=4` |
| Fixture post-processing | tests on the stored fits in `tests/testthat/assets/` | every pull request and push, Ubuntu, from the source tree | the `tests-source` workflow |
| Stan compile | parity and gradient checks, the two `bmm_setup()` tests that need CmdStan | every pull request on Ubuntu; every push on three OS | `skip_unless_stan_tests()` reads `BMM_TEST_STAN`; the Windows and macOS pull-request jobs set it to `false` and install no CmdStan |
| Sampling | recovery, `posterior_predict()` and `conditional_effects()` on real fits, refits, reference comparisons | a developer machine; the weekly `local-tests` workflow, not required | `tests/local/`, build-ignored |
| CRAN | the unit and mock pipeline tier minus the three cross-model contract files and the tests over 0.4 s in CRAN mode (added 2026-10-15, R10) | CRAN's incoming pretest and daily checks: the built tarball, one worker on Windows, no CmdStan, no fixtures | a file-level `skip_on_cran()` in the contract files, `skip_on_cran()` on the slow tests; `cran-budget.R` caps the subset |

The Stan compile tier stays automated because its tests are the only ones
that execute `inst/stan_chunks/*.stan`; running them on Windows and macOS
for every pull request bought only toolchain-specific breakage detection,
which the push-time run keeps. The gate is opt-out so a local
`devtools::test()` still runs them.

A time budget is enforced by the `tests-source` job
(`.github/scripts/test-budget.R`): the job fails when the suite, a file or a
test exceeds its cap. The caps are 1.5 times the maxima of four-worker
runs on the runner, rounded. A test and a file are capped by their share
of the summed time of all tests, which does not move with the speed of the
runner; the suite is capped in seconds of wall time. The first caps, from
this record's pull request, and the caps in seconds that came before the
shares are in § Changes (2026-10-20, 2026-11-03):

| Applies to | Measured maximum | Cap |
| --- | --- | --- |
| a test | share 0.022 (39 runs, 2026-10-30 to 2026-11-03) | share 0.033 |
| a file | share 0.156 (`test-conditional_effects.R`, same runs) | share 0.23 |
| the suite | 1175 s (15 runs, 2026-11-16 to 2026-11-25, slowest runner) | 1500 s |

No test has a cap of its own: `allowed` in the script has been empty since
the #422 consolidation, and an entry there gives its cap as a share and
needs one here. A share is of contended time: a file run while the other
workers are busy takes longer than the same file run alone at the end, so
a change to `Config/testthat/start-first` can move shares by itself.

History. The pull request's first CI run had one worker:
`r-lib/actions/setup-r` sets `options(Ncpus = 1)` by default, and testthat
reads `Ncpus` before `TESTTHAT_CPUS`; the script now clears `Ncpus`. Caps
taken from that run (35 s per test, 330 s per file, 600 s for the suite)
were breached by the first four-worker run: four workers on the 4-vCPU
runner cut the wall time from 978 s to 532 s but doubled each file's and
test's own time (the test times summed to 971 s on one worker and 2,032 s
on four). Every later change is recorded here.

The check step's `timeout-minutes` stays at 30 until the first push run on
develop is measured. Push runs compile Stan on Windows; on the develop run
of 2026-10-12 the check step took 28.7 min on one worker. Once a push run
is measured, the timeout becomes 1.5 times the larger of the pull-request
and push measurements.

Rules. `tests/testthat/test-conventions.R` checks R1, R2, R4, R7, R8, the
file-level part of R10 and part of R5 (size, draws, and that
`make-fixtures.R` lists the fixture); it pins counts per file as literals,
so a new occurrence fails loudly and names the rule. The budget job checks
R6, and R3 only indirectly; the CRAN budget checks the cap of R10. R9 and
the rest of R5 are checked in review.

- **R1 Tier placement.** `cmdstan_model()`, `backend = "cmdstanr"` and
  `$sample()` appear in `tests/testthat` only at the registered sites, each
  opening with `skip_unless_stan_tests()` (new sites now, the existing ones
  in #422); nothing in `tests/testthat` samples (that belongs in
  `tests/local`). `backend = "stanli"`, which samples without a compiled
  Stan program, also appears only at registered sites; none of them may
  reach the sampler (brms or the machine probes are mocked, bmm refuses
  the model first, or the line is an expected value or message text), so
  they open with no gate. Checker: four counts per file, of
  `cmdstan_model(`, of `backend = "cmdstanr"` in any spacing and either
  quote, of `$sample(`, and of `backend = "stanli"` in any spacing and
  either quote, abbreviations included. A `bmm()` call that samples with
  the default backend passes the checker; only the budget catches it,
  through its time. So do `backend = c("cmdstanr")`, an argument split
  over two lines, `$sample (` with a space, and a backend held in a
  variable or set by assignment (`fit$backend <- "stanli"`); review
  catches those.
- **R2 Gates are named.** `skip_unless_stan_tests()` and
  `skip_unless_fixtures()` are the tier gates, `skip_on_cran()` is the CRAN
  gate; `skip_on_ci()` is not a gate.
- **R3 Small data.** A mock fit uses at most two participants or 200 rows
  unless the test is about data size. Small data keeps the tests
  readable. It saves little time (see Context), so the file caps catch a
  breach only indirectly.
- **R4 Contract tests loop over the registry.** Cross-model behaviours
  (default priors, inits, stored frame and `update()`, `pp_check()`,
  `pp_observables()`, `conditional_effects()`, report extraction, links)
  read their cases from the model-cases registry (`model_test_cases()`,
  one `helper-model-<name>.R` provider per model); no hand-typed model
  vector. Checker: every model in `bmm_models()` has a provider, with a
  `stored_frame`, `sd_default`, `init` and `links` case. Landed with #422
  (see Changes).
- **R5 Fixtures.** One chain, at most 300 KB and 200 draws, generated by
  `tests/local/make-fixtures.R` with the seed and the bmm and brms versions
  in the object. A new test loads a fixture through `load_fixture_fit()`;
  `skip_unless_fixtures()` is for a test that needs the assets folder
  without loading a fit. Most existing tests read their fixtures directly
  with `readRDS()`; seven files already use `load_fixture_fit()`.
- **R6 Budget.** The caps above.
- **R7 One behaviour, one home.** A `test-model_<name>.R` file tests the
  model's own contract: constructor validation, `check_data()`,
  `configure_model()`, `stancode()` content (never that the code is
  non-empty), its d/r functions, Stan parity under the gate. Cross-model
  behaviours live in their contract file only.
- **R8 Seeds.** A test seeds through `withr::local_seed()` only. The
  checker counts lines that start with `set.seed(`, so `base::set.seed()`
  or a call after other code on the line passes it. It scans
  `tests/testthat`; a script such as
  `tests/local/make-fixtures.R` may use `set.seed()`.
- **R9 New model checklist.** A model pull request adds a recovery plan
  `tests/recovery/<model>.R` (a bmmtools `validation_plan()`;
  `.github/CONTRIBUTING.md`), `test-model_<name>.R`, a
  `helper-model-<name>.R` provider (R4), a fixture only when
  post-processing needs one, and stays inside the budget.
- **R10 CRAN tier.** CRAN returns a package whose check takes more than
  10 min, and its Windows machine runs the tests on one worker, several
  times slower than a developer machine. The three cross-model contract
  files that fit every model (`test-conditional_effects.R`,
  `test-default-priors.R`, `test-helpers-init.R`) open with a file-level
  `skip_on_cran()`; a test that takes more than 0.4 s in CRAN mode on a
  developer machine (the tarball's tests against the installed tarball,
  `NOT_CRAN` unset, one worker; about 2 s on CRAN's Windows machine) opens
  with `skip_on_cran()`. CRAN still runs each model's own contract file,
  its constructor, `check_data()` and `stancode()` content tests, and the
  smoke test of `test-bmm.R`. Checker: the count of lines that are exactly
  `skip_on_cran()` at column one, pinned to the three files; the per-test
  gates are checked by the CRAN budget (`.github/scripts/cran-budget.R`),
  which runs the CRAN subset the way CRAN does and fails the `tests-source`
  job when its wall time exceeds the cap. To find the sites after a change,
  run that script locally and read `cran-test-timings.csv`.

`tests/internal/`: the reference fits and the Rmd are to be deleted and
replaced by reference summaries (posterior mean and SD per parameter per
model, a few KB, written by `tests/local/make-references.R` and compared
with `expect_range()` in `tests/local/`). The deletion waits for the
maintainer's confirmation and first replaces the two references to the
fits, in `tests/local/test-summary-fits.R` and in the skipped
`restructure()` test; the record notes the last commit holding the blobs
when it happens. The manual test files, including
`test-kfold-update.R`, moved to `tests/local/` on 2026-10-13.

2026-11-11, #674: `tests/internal/` is deleted. The last commit that holds the files is 5491fdc25f0d2c54051bd15860c7afd302936ac3; `tests/local/test-summary-fits.R` now reads `tests/testthat/assets/bmmfit_mixture3p.rds`.

## Consequences

- Pull-request checks on Windows and macOS no longer compile Stan; a
  toolchain-specific Stan problem surfaces on the push to develop or a
  `dev-*` branch, after the merge.
- Ubuntu runs the suite three times per pull request: R CMD check,
  `tests-source`, and `test-coverage` (covr, without CmdStan). R CMD check
  and `tests-source` run concurrently.
- The fixture-based tests run on CI for the first time, in `tests-source`.
- The literal counts in `test-conventions.R` register the open pull
  requests' files ahead (MPT, rdm, circmix); any other new occurrence of a
  gated or forbidden pattern fails the suite until it is registered or
  removed. Registering ahead works only for a file that does not exist on
  develop yet, because a present file must match its count.
  `test-model_mixture2p.R` is not on develop and is registered ahead (one
  compile site, one `$sample()`); the circmix sites in the existing
  `test-model_imm.R` and `test-model_mixture3p.R` are registered by the
  circmix merge itself.
- A push to `master`, `develop` or a `dev-*` branch is no longer cancelled
  by a later push: `cancel-in-progress` applies to pull requests only, so
  every merge gets its R CMD check and `tests-source` results.
- The #422 session inserts `skip_unless_stan_tests()` at the registered
  sites, moves the five `skip_on_ci()` sampling tests and the sampled
  `update()` test to `tests/local/`, lifts `stored_frame_cases()` into the
  model-cases registry, regenerates the two oversized fixtures, shrinks the
  full-dataset mock fits, consolidates the duplicated per-model templates,
  and lowers the ratchets and caps.
- Open: whether `create_initfun.default` should reuse the configured
  standata and stancode instead of rebuilding them (40 % of a mock fit); a
  package change, decided separately.

## Changes

Each change to a tier, cap, ratchet or rule after the decision above, newest
last.

- 2026-10-15, release 1.4.0. CRAN's incoming pretest returned the first
  submission: the whole check took 16 min on r-devel-windows-x86_64 (the
  limit is 10 min), 12 of them `testthat.R`; Debian ran the tests in 302 s
  wall on two workers (597 s CPU). The 1.3.2 check took 5 min on the same
  flavour. Measured on a developer machine as CRAN runs the suite (the
  tarball's tests against the installed tarball, `NOT_CRAN` unset, one
  worker): 172 s, so the Windows machine ran them 4.2 times slower.
  `devtools::test()` cannot measure this: devtools sets `NOT_CRAN=true`,
  and the source tree has the fixtures. New tier and rule R10: the three
  cross-model contract files (88 s of the 172) skip on CRAN as whole files,
  and the tests over a second (14 tests, 28 s; the cdp kernel reference
  comparison alone 8.5 s) open with `skip_on_cran()`. That left 57 s on
  the developer machine, and win-builder R-devel then ran the tests in
  262 s and the whole check in 553 s: Status OK, but 47 s under the limit,
  with the non-test steps alone varying by 50 s between runs (240 s in the
  pretest, 291 s here). So the threshold went to 0.4 s, which gated 43
  more tests (25 s): the CRAN subset takes 35 s on the developer machine,
  1,681 tests, 379 skips, which projects to about 2.5 min of tests and a
  7.5-min check on CRAN's Windows. Examples are not a lever (1.8 s
  locally, 36 s there, mostly start-up). New job step `cran-budget.R` in
  `tests-source` with a provisional cap of 120 s (the runner's one-worker
  time is about twice the developer machine's; 1.5 times that), to be
  replaced by 1.5 times the first measured run.

- 2026-10-14, #422. The Stan gate `skip_unless_stan_tests()` opens all 22
  tests that compile a Stan program (directly or through a builder
  function); the four ezdm tests that checked R first and gated Stan
  mid-test were split. The six sampling tests moved to `tests/local/`
  (`test-conditional_effects-fits.R`, `test-sdt-fits.R`,
  `test-update-fits.R`); R2 now allows no `skip_on_ci()`, and the R1
  `backend = "cmdstanr"` counts are the mocked `bmm_setup()` calls (18) and
  two `carried_control()` inputs in `test-update.R`.
- 2026-10-14, #422. The model-cases registry landed with #422, not with the
  rdm model: #502 is not merging before 1.4.0, so
  `tests/testthat/helper-model-cases.R` was ported from `race-model-core`
  with `model_test_cases()` and `stored_frame_fit()` unchanged, and develop
  got one provider per model. Kinds: `stored_frame` (from
  `stored_frame_cases()` in `test-update.R`), `check_data`, `observables`
  (as on `race-model-core`), and `sd_default`, `init`, `links`, `fixture`
  (new; read by `test-default-priors.R`, `test-helpers-init.R`,
  `test-links.R`, `test-pp_check.R`, `test-report-extract.R`). Small data
  sets the providers share live in `helper-model-data.R`. R4's checker is
  in `test-conventions.R`.
  Merge note for `race-model-core` and the race branches: their
  `helper-model-cases.R` is an add/add conflict; take develop's (same code,
  longer header). In `test-update.R`, `stored_frame_cases()` is now
  `model_test_cases("stored_frame")`: drop the branch's hand-typed list and
  keep its rdm/lba/lnr cases in their providers. `test-pp_observables.R`
  reads every model from the registry, so the branch's hand list goes.
  `test-pp_check.R` conflicts on one blank line where both sides removed
  `load_ppcheck_fit()`; take either side.
  `test-helpers-data.R` keeps the branch's `check_data` override loop.
- 2026-10-14, #422. R5: `tests/local/make-fixtures.R` now generates all
  eight fixtures and records the seed and versions in `attr(fit,
  "fixture")`. `bmmfit_m3_ppcheck.rds` was regenerated with 200 draws on
  ten participants (209 KB, was 4,000 draws), `bmmfit_example1.rds` as an
  rstan fit without its compiled model (169 KB, was 1.2 MB), and the two
  mock fixtures from mock fits. Every test loads a fixture through
  `load_fixture_fit()`; the R5 allowlists in `test-conventions.R` are
  empty. Tests that relied on `bmmfit_example1.rds` being a 2024 fit now
  set the old property they handle (no step-size control, the pre-1.0.1
  class, no `posterior_epred` in the family, an older citation).
- 2026-10-14, #422. R3: the 101 uses of the full `oberauer_lin_2017`
  (15,200 rows) in mock fits and pipeline calls read `small_data()` (two
  participants, all eight set sizes; `helper-model-data.R`). The one test
  about data size keeps the full set. As measured before, this barely
  changes the suite's time (four-worker wall time 129 s before, 134 s
  after, within run-to-run noise).
- 2026-10-14, #422. A ninth fixture, `bmmfit_legacy_sdm_v0.2.1.rds`
  (139 KB, one chain, 200 draws), is a fit saved by bmm 0.2.1, cut by
  `make-fixtures.R` from the reference fit in `tests/internal` as it is at
  commit 6870f5d6, so it can be rebuilt after that folder is deleted. It
  replaces the always-skipped `restructure()` test that read
  `tests/internal` directly.
- 2026-10-14, #422. R6: the budget allowlist is empty. The two
  `test-update.R` tests it held were at 87.6 s and 55.5 s on the runner;
  the first is now two tests (a slice of the model frame as newdata; the
  whole frame equals no newdata) sharing one stub fit per case, and the file
  builds its stored-frame cases once instead of once per iteration. On one
  local worker the longest test in the file went from 17.6 s to 11.3 s;
  the runner-to-local ratio of the old run (about 5) puts it near 57 s,
  under the 66 s cap but not far, so the three loops in `test-update.R` and
  the registry loop over init functions became one test per case (the
  longest test in either file is now 6.0 s on four local workers). The caps
  themselves are unchanged: they
  are lowered from a measured `tests-source` run of this branch (1.5 times
  its maxima), not from a local run.
- 2026-10-14, #422 and #123. The reference summaries exist:
  `tests/local/make-references.R` fits one case per model
  (`tests/local/helper-reference-fits.R`) and writes the fixed effects'
  posterior mean and SD to `tests/local/references.rds` (1.7 KB);
  `tests/local/test-references.R` refits and checks each estimate within
  0.5 reference SDs and each SD within 0.7 to 1.4 times the reference
  (refits with three other seeds moved estimates by at most 0.16 SDs).
  `tests/local/conditional_effects_comprehensive.R` became
  `tests/local/test-conditional_effects-models.R`, on the same fits.
- 2026-10-16, #580. Three corrections to this record, no rule changed: the
  CRAN row of the tier table said "over a second", left from the first
  round; the threshold is 0.4 s (R10). The rules summary listed R4's checker
  as still to come; it landed with #422 (the registry entry above), and R4
  is now listed among the rules `test-conventions.R` checks. R9 named the
  provider as conditional on the registry; it is now unconditional.
- 2026-10-20. R6 and R10 caps raised; they failed pull requests on runner
  load, not on code. The first caps (test 66 s, file 680 s, suite 800 s)
  came from one run on 2026-10-13. "the Stan rating kernel matches its R
  counterpart in both tails" took 51 s on develop and 75.6 to 76.1 s on
  two branches that do not touch it, and failed both. The provisional CRAN
  cap of 120 s failed a branch at 126 s while develop ran it in 112 s and
  other branches on the same base in 104 to 119 s. New caps are 1.5 times
  the maxima of twelve `tests-source` runs from 2026-10-19 and 2026-10-20
  (develop and eleven branches): test 76.1 s to 115 s, file 561 s
  (`test-update.R`) to 840 s, suite 668 s to 1000 s, CRAN tier 126 s to
  190 s. The CRAN cap now guards less: projected from the 2026-10-15
  ratios, 190 s on the runner is about 250 s of tests on CRAN's Windows,
  near the 262 s with which win-builder passed at 553 s. Keep the CRAN
  subset near its current size and do not read the cap as room. The same
  change seeds every test that draws random numbers
  (`withr::local_seed()`, R8) and sets `rel.tol` in the circular
  integrate-to-1 tests, whose default tolerance failed a check of 1e-6.
- 2026-10-30, #409. R9 gains one item, no other rule changed (the body of
  R9 is updated to match): a model pull request also adds a recovery plan
  `tests/recovery/<model>.R` (a bmmtools `validation_plan()`;
  `.github/CONTRIBUTING.md`). `AGENTS.md` lists it in R9. Review checks it;
  no test reads it.
- 2026-11-03. R6 file and test caps become shares. Pull requests #591,
  #649 and #652 failed on `test-update.R` alone (851 to 854 s, cap 840 s)
  with every test passing. The `test-timings` artifacts of 39 runs from
  2026-10-30 to 2026-11-03 show runners of different speeds on the same
  image and cache keys: the suite's wall time fell in four bands (426 to
  476 s, 574 to 591 s, 702 to 769 s, 804 to 862 s; develop alone 426 to
  458 s and 740 to 822 s), the summed test time ran from 1575 to 3203 s,
  and between a fast and a slow run every file slowed by about the same
  factor (on three develop pairs the median file was 1.60, 1.77 and 1.88
  times slower, as the suite was). The 840 s cap held on the fast runners
  and failed about half the slowest ones once `test-update.R` grew to 172
  tests or more. That file
  was 27% of the summed test time and set the suite's wall time, so it is
  split into `test-update.R` (formula, prior, control and init handling),
  `test-update-stored-frame.R` (update without newdata, #429) and
  `test-update-newdata.R` (the stored frame as newdata, `kfold()` and
  `reloo()`), with the helpers they share in `helper-update.R`. Counted that
  way, the largest file's share of the summed test time was 0.144 to 0.156
  and the slowest test's 0.017 to 0.022 at every speed; the caps are 1.5
  times the maxima, rounded: file 0.23, test 0.033. The suite cap stays at
  1000 s of wall time, the one guard on the whole suite slowing down, which
  a share cannot see; the slowest runners reached 862 s. The job now writes
  the runner's CPU to its summary and keeps `lscpu` in the timings
  artifact, so a suite breach can be read against the hardware, and so a
  later change can calibrate the suite cap by runner.
  The two new files join `update` in `Config/testthat/start-first`
  (DESCRIPTION), which matches whole names: unlisted, they started last and
  the first run of the split took 906 s of wall time for 3046 s of tests on
  a slow runner (AMD EPYC 7763). Listed, the next run on the same CPU took
  821 s for 3111 s; the wall time is now near a quarter of the summed time,
  the floor for four workers. `newdata` joined the list afterwards: it
  took 110 s on that run, among the eight largest files.
- 2026-11-25. The suite cap rises from 1000 s to 1500 s (25 minutes); the
  file and test shares stay. Of 15 `tests-source` runs from 2026-11-16 to
  2026-11-25, four breached 1000 s (1037 to 1175 s) with every test
  passing: three on an AMD EPYC 7763, one on a Xeon Platinum 8370C, and no
  run on either CPU passed. The passes took 672 to 894 s. Two develop
  commits that differ by one test comment took 894 s and 1173 s, and every
  file over 10 s was 1.18 to 1.43 times slower on the EPYC 7763, so the cap
  measured which runner the job drew. Moving the slowest files to the
  local tier instead would have taken the cross-model contract tests
  (`update()`, the stored frame, `conditional_effects()`) out of pull
  request CI. The share caps still catch one slow file or test on any
  runner; on a fast runner the whole suite can now slow by about two thirds
  before the cap sees it. The step's timeout rises from 30 to 40 minutes,
  so a breach is reported with its timings rather than cut off.
- 2027-01-01, #776. R1 gains a fourth count per file, of
  `backend = "stanli"` in any spacing and either quote, abbreviations
  included, because `bmm()` completes them; the three earlier counts stay
  (the body of R1 is updated to match). Since #777 bmm fits with brms's
  experimental stanli backend, which samples without a compiled Stan
  program, so a fit with it would pass the three counts. The counts are
  registered in `test-conventions.R` (`test-bmm.R` 5, `test-bmm_setup.R` 9,
  `test-model_cswald.R` 5); none of these lines reaches the sampler, so
  none opens with `skip_unless_stan_tests()`. The fits on stanli are in
  `tests/local/test-stanli-fits.R`.
