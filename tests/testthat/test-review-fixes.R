test_that("a likelihood ratio tied with all null draws gives p = 1", {
  expect_equal(PBD:::pbd_lr_pvalue(0, rep(0, 1000)), 1)
  expect_equal(PBD:::pbd_lr_pvalue(2, c(0, 1, 2, 2, 3)), 4 / 6)
})

test_that("species-count conditioning stays on the log scale", {
  log_prob <- PBD:::pbd_count_log_probability

  for (soc in 1:2) {
    for (prob in c(0.1, 0.9)) {
      masses <- stats::dnbinom(12001:12004 - soc, size = soc, prob = prob, log = TRUE)
      largest <- max(masses)
      expected <- largest + log(sum(exp(masses - largest)))
      expect_equal(log_prob(prob, soc, 12001, 12004), expected)
      expect_equal(log_prob(prob, soc, 12001, Inf),
                   stats::pnbinom(12000 - soc, size = soc, prob = prob,
                                  lower.tail = FALSE, log.p = TRUE))
      expect_equal(log_prob(prob, soc, 12001, 12001), masses[1])
      expect_equal(log_prob(prob, soc, 0, Inf), 0)
    }
  }
})

test_that("bootstrap trees respect exact, bounded and lower-only tip counts", {
  rates <- c(0.6, 0.1, Inf, 0.1)
  funcs <- eval(formals(pbd_sim_cpp)$parsf)
  count <- function(lower, upper, observed = 7) {
    brts <- PBD:::pbd_bootstrap_tree(rates, funcs, 2, 2, 2, lower, upper,
                                    observed, 0, "lsoda")
    length(brts) + 1
  }
  set.seed(347)
  expect_equal(count(0, 0), 7)
  expect_equal(count(5, 5), 5)
  counts <- replicate(12, count(5, 7))
  expect_true(all(counts >= 5 & counts <= 7))
  expect_gt(length(unique(counts)), 1)
  expect_true(all(replicate(6, count(5, Inf)) >= 5))
})

test_that("the exact simulator rejects impossible or exhausted attempts", {
  expect_error(pbd_sim(c(0.4, 0, 0.4, 0.1, 0.1), age = 5, soc = 2),
               "crown conditioning requires a positive")
  expect_error(pbd_sim(c(0, 1, 0, 0, 0), age = 0), "age must")
  set.seed(39)
  expect_error(pbd_sim(c(100, 1, 1, 0, 0), age = 1, soc = 1,
                       limitsize = 1, maxtries = 2), "within 2 attempts")
  expect_length(pbd_sim(c(0, 1, 0, 0, 0), age = 1, soc = 1, maxtries = 1)$tree$tip.label, 1)
})

test_that("fast but finite completions retain their duration quantiles", {
  pars <- c(0, 1e8, 0)
  expect_identical(pbd_durspec_quantile(pars, c(0, 1)), c(0, Inf))
  med <- pbd_durspec_quantile(pars, 0.5)
  expect_gt(med, 0)
  expect_equal(med * 1e8, log(2))
  expect_equal(pbd_durspec_cumdensity(pars, med), 0.5)
  expect_equal(pbd_durspec_quantile(c(0, Inf, 0), c(0, 0.5, 1)), c(0, 0, 0))
})

test_that("the expected-count solver handles zero orphaned-state bins", {
  out <- pbd_numspec_vec2(pars = rep(0, 5), age = 1, initvec = 1)
  expect_equal(out$good, 1)
  expect_length(out$orphaned, 0)
  expect_equal(out$numspec_tot, 1)
  expect_equal(out$numspec_rep, 1)
})
